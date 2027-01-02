"""Reconcile crystal deposits for #36, #429 and #469, 2027-01-02 UTC.

Given a pinned X-ray deposit and its reviewed chain layout, return per-copy
coverage in label coordinates. All have a single model. 1DFU has two RNA entities.
Alternate sites require an explicit atom and occupancy list.
"""

import math
from dataclasses import dataclass

from Bio.Data.IUPACData import protein_letters_1to3

from scripts.adhoc.verify_atlas_loop import rows


@dataclass(frozen=True)
class Layout:
    """Labels and author IDs follow assembly order. Partner positions are one-based."""

    rna_labels: str
    rna_authors: str
    protein_labels: str
    protein_authors: str
    protein_offset: int
    # Map each nonpolymer entity to its component and archive labels.
    nonpolymers: dict[str, tuple[str, tuple[str, ...]]]
    extras: tuple[str, ...]
    rna_offset: int = 0
    rna_entity: str = "1"
    protein_entity: str = "2"
    assembly_details: str = "author_defined_assembly"


@dataclass(frozen=True)
class SecondStrand:
    """A second, distinct RNA polymer in the same complex (1DFU)."""

    entity: str
    label: str
    author: str
    offset: int
    sequence: str


def expect(cif: dict, category: str, fields: str, expected) -> None:
    """Compare complete rows with multiplicity, independent of loop order."""
    if sorted(rows(cif, category, fields)) != sorted(expected):
        raise ValueError(f"Recheck archive {category}")


def ranges(positions: set[int]) -> list[list[int]]:
    result = []
    for pos in sorted(positions):
        if result and result[-1][1] == pos - 1:
            result[-1][1] = pos
        else:
            result.append([pos, pos])
    return result


def coverage(cif: dict, rna: str, protein: str, layout: Layout, *,
             second_rna: SecondStrand | None = None,
             rna_modifications: dict[int, str] | None = None,
             selenomethionines: tuple[int, ...] = (),
             scheme_names: dict[tuple[str, int, str], str] | None = None,
             alternate_sites: dict[tuple[str, int, str], dict[str, str]] | None = None,
             zero_alternate: tuple[str, int, str, str] | None = None,
             residue_table_absent: bool = False,
             atom_table_absent: bool = False) -> dict:
    """Join by chain and position, never by searching for a run of identical bases."""
    # Only explicit RNA positions can require polymer HETATM records (1RLG).
    modified = rna_modifications or {}
    if any(type(i) is not int or not 1 <= i <= len(rna) for i in modified):
        raise ValueError("Invalid modified RNA position")
    if any(not isinstance(mon, str) or not mon.isascii() or not mon.isalnum()
           or mon.upper() in {"A", "C", "G", "U"} for mon in modified.values()):
        raise ValueError("Invalid modified RNA component")
    # 1I6U deposits MSE in place of canonical protein methionine.
    if (any(type(i) is not int or not 1 <= i <= len(protein) or protein[i - 1] != "M"
            for i in selenomethionines) or len(set(selenomethionines)) != len(selenomethionines)):
        raise ValueError("Invalid selenomethionine position")
    # Overrides apply only to the scheme's author monomer field. Check and
    # consume each exact (label chain, label position, deposited component).
    overrides = dict(scheme_names or {})
    # Key by polymer atom. Keep a separate checklist so an ordinary site
    # cannot replace an alternate or coexist with a completed pair.
    required = alternate_sites or {}
    remaining = {key: dict(sites) for key, sites in required.items()}
    chains = {}
    residues = []
    for entity, labels, authors, sequence in (
        (layout.rna_entity, layout.rna_labels, layout.rna_authors, rna),
        (layout.protein_entity, layout.protein_labels, layout.protein_authors, protein)
    ):
        if entity == layout.rna_entity:
            names = [modified.get(i, base) for i, base in enumerate(sequence, 1)]
        else:
            names = [protein_letters_1to3[aa].upper() for aa in sequence]
            for i in selenomethionines:
                names[i - 1] = "MSE"
        residues.extend((entity, str(i), name) for i, name in enumerate(names, 1))
        for label, author in zip(labels, authors, strict=True):
            offset = layout.protein_offset if entity == layout.protein_entity else layout.rna_offset
            chains[label] = (entity, author, dict(enumerate(names, 1)), offset)
    if second_rna is not None:
        strand = second_rna
        if (strand.entity in {layout.rna_entity, layout.protein_entity, *layout.nonpolymers}
                or strand.label in chains
                or any(strand.label in labels for _, labels in layout.nonpolymers.values())
                or not strand.sequence or set(strand.sequence) - set("ACGU")):
            raise ValueError("Recheck the second RNA entity, chain and monomers")
        other = dict(enumerate(strand.sequence, 1))
        residues.extend((strand.entity, str(i), base) for i, base in other.items())
        chains[strand.label] = (strand.entity, strand.author, other, strand.offset)
    expect(cif, "entity_poly_seq", "entity_id num mon_id", residues)
    entity_ids = {label: chain[0] for label, chain in chains.items()}
    components = {}
    for entity, (component, labels) in layout.nonpolymers.items():
        components[entity] = component
        entity_ids.update(dict.fromkeys(labels, entity))
    expect(cif, "struct_asym", "id entity_id", entity_ids.items())
    if components:
        expect(cif, "pdbx_entity_nonpoly", "entity_id comp_id", components.items())
    elif any(k.startswith("_pdbx_entity_nonpoly.") for k in cif):
        raise ValueError("Unexpected nonpolymer annotation")
    sites = rows(cif, "atom_site", "pdbx_PDB_model_num label_entity_id label_asym_id auth_asym_id "
                 "label_seq_id auth_seq_id pdbx_PDB_ins_code label_comp_id auth_comp_id "
                 "label_atom_id auth_atom_id occupancy group_PDB label_alt_id Cartn_x Cartn_y Cartn_z")
    present = {label: set() for label in chains}
    positive = {label: set() for label in chains}
    zero = {label: set() for label in chains}
    modeled, zero_atoms, nonpoly = set(), set(), set()
    for site in sites:
        (model, entity, label, author, pos, number, ins, mon, comp, atom, name,
         occupancy, group, alt, *xyz) = site
        if model != "1" or entity_ids.get(label) != entity:
            raise ValueError("Recheck model and atom entity")
        value = float(occupancy)
        if ((alt != "." and (entity in components or not required))
                or not all(math.isfinite(float(v)) for v in xyz)
                or not math.isfinite(value) or not 0 <= value <= 1):
            raise ValueError("Recheck alternate sites, coordinates or occupancy")
        if entity in components:
            if group != "HETATM" or mon != comp or mon != components[entity]:
                raise ValueError("Recheck nonpolymer identity")
            nonpoly.add(label)
            continue
        _, strand, names, offset = chains[label]
        index = int(pos)
        modified_site = ((entity == layout.rna_entity and index in modified)
                         or (entity == layout.protein_entity and index in selenomethionines))
        expected_group = "HETATM" if modified_site else "ATOM"
        if (group != expected_group or author != strand or str(index + offset) != number or ins != "?"
                or mon != comp or names.get(index) != mon or atom != name):
            raise ValueError("Recheck polymer atom type and residue identifiers")
        key = (label, index, atom)
        if key in required:
            # 3MDI models one zero-occupancy alternate alongside a positive one.
            # Require both an explicit exception and the exact occupancy string.
            if (alt == "." or (value == 0) != ((*key, alt) == zero_alternate)
                    or remaining[key].pop(alt, None) != occupancy):
                raise ValueError("Recheck alternate atom positions and occupancies")
            if value == 0:
                zero_alternate = None
        elif key in modeled or alt != ".":
            raise ValueError("Duplicate or unexpected alternate polymer atom")
        modeled.add(key)
        present[label].add(index)
        if value > 0:
            positive[label].add(index)
        else:
            zero[label].add(index)
            zero_atoms.add(key)
    if any(remaining.values()) or zero_alternate is not None:
        raise ValueError("Missing alternate atom position")
    if nonpoly != entity_ids.keys() - chains.keys():
        raise ValueError("Recheck nonpolymer labels")

    if atom_table_absent:
        # An absent atom-level table is distinct from a checked empty list.
        if zero_atoms or any(k.startswith("_pdbx_unobs_or_zero_occ_atoms.") for k in cif):
            raise ValueError("Recheck atom exceptions for this deposit")
        partial = None
    else:
        partial = atom_exceptions(cif, chains, positive, modeled, zero_atoms)
    scheme, missing, result = [], [], {}
    for label, (entity, author, names, offset) in chains.items():
        if not positive[label]:
            raise ValueError("Expected positive occupancy in each partner")
        for i, mon in names.items():
            pos, number = str(i), str(i + offset)
            if i in present[label]:
                auth = (number, mon, overrides.pop((label, i, mon), mon))
            else:
                auth = ("?", "?", "?")
            scheme.append((label, entity, pos, mon, number, *auth, author, "."))
            if i not in positive[label]:
                flag = "0" if i in present[label] else "1"
                missing.append(("1", "Y", flag, author, mon, number, "?", label, mon, pos))
        result[label] = {
            "label_chain": label, "author_chain": author,
            "with_coordinates": ranges(present[label]),
            "any_positive_occupancy": ranges(positive[label]),
            "mixed_occupancy": ranges(zero[label] & positive[label]),
            "zero_only": ranges(present[label] - positive[label]),
            "missing": ranges(names.keys() - present[label]),
            "with_unobserved_atoms": None if partial is None else ranges(partial[label]),
        }
    if overrides:
        raise ValueError("Unmatched author component in the polymer scheme")
    expect(cif, "pdbx_poly_seq_scheme", "asym_id entity_id seq_id mon_id pdb_seq_num auth_seq_num "
           "pdb_mon_id auth_mon_id pdb_strand_id pdb_ins_code", scheme)
    if residue_table_absent:
        if missing or any(k.startswith("_pdbx_unobs_or_zero_occ_residues.") for k in cif):
            raise ValueError("Recheck residue coverage and missing-residue annotations")
    else:
        expect(cif, "pdbx_unobs_or_zero_occ_residues", EXCEPTION_FIELDS, missing)
    return result


EXCEPTION_FIELDS = ("PDB_model_num polymer_flag occupancy_flag auth_asym_id auth_comp_id auth_seq_id "
                    "PDB_ins_code label_asym_id label_comp_id label_seq_id")


def atom_exceptions(cif, chains, positive, modeled, zero_atoms):
    """Reconcile individual atoms only in residues with some positive occupancy."""
    exceptions = rows(cif, "pdbx_unobs_or_zero_occ_atoms", EXCEPTION_FIELDS + " auth_atom_id label_atom_id")
    partial = {label: set() for label in chains}
    seen, annotated_zero = set(), set()
    for model, polymer, flag, author, comp, number, ins, label, mon, pos, name, atom in exceptions:
        if label not in chains and polymer == "N":
            continue
        _, strand, names, offset = chains[label]
        index = int(pos)
        key = (label, index, atom)
        if (model != "1" or polymer != "Y" or flag not in ("0", "1") or ins != "?" or author != strand
                or number != str(index + offset) or names.get(index) != mon or comp != mon
                or atom != name or key in seen
                or index not in positive[label]):
            raise ValueError("Recheck polymer atom exception")
        seen.add(key)
        if flag == "0":
            annotated_zero.add(key)
        elif key in modeled:
            raise ValueError("Unobserved atom has coordinates")
        else:
            partial[label].add(index)
    # Whole zero-only residues are accounted for by the residue table instead.
    if annotated_zero != {key for key in zero_atoms if key[1] in positive[key[0]]}:
        raise ValueError("Recheck zero-occupancy atom annotations")
    return partial


def assemblies(cif: dict, chains: dict, layout: Layout) -> list[dict]:
    expect(cif, "pdbx_struct_oper_list", "id type", [("1", "identity operation")])
    expect(cif, "pdbx_struct_assembly", "id details oligomeric_count",
           [(str(i), layout.assembly_details, "2") for i in range(1, len(layout.extras) + 1)])
    groups = rows(cif, "pdbx_struct_assembly_gen", "assembly_id oper_expression asym_id_list")
    # Nonpolymer labels are assembly-specific even where author IDs overlap.
    pairs = zip(layout.rna_labels, layout.protein_labels, layout.extras, strict=True)
    result = []
    paired = zip(pairs, sorted(groups), strict=True)
    for i, ((rna, protein, extras), (key, operation, members)) in enumerate(paired, 1):
        labels = [rna, protein, *(extras.split(",") if extras else [])]
        if key != str(i) or operation != "1" or sorted(members.split(",")) != sorted(labels):
            raise ValueError("Recheck the partners in each assembly")
        result.append({"assembly": key, "rna": chains[rna], "protein": chains[protein]})
    return result
