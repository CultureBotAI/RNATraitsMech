"""Reconcile modeled and missing residues in 6DNH and 8E3I, #434 and #452, 2027-01-02 UTC.

Input is the pinned mmCIF dictionary. Report polymer ranges in label numbering.
The separate paper evidence describes density. These checks never infer it from atoms.
"""

import math

from Bio.Data.IUPACData import protein_letters_1to3

from scripts.adhoc.partner_crystal import EXCEPTION_FIELDS, expect, ranges
from scripts.adhoc.screen_partner_candidates import CANDIDATES
from scripts.adhoc.verify_atlas_loop import rows

TITLE = "Molecular basis for the recognition of the human AAUAAA polyadenylation signal."
DOI = "10.1073/pnas.1718723115"
PMID = "29208711"


VARIANT_TITLE = "Molecular basis for the recognition of the AUUAAA polyadenylation signal by mPSF."
VARIANT_DOI = "10.1261/rna.079322.122"
VARIANT_PMID = "36130077"
# Each row is resolution, primary citation, RNA label and positions with any coordinates.
MODELS = {
    "6DNH": ("3.4", PMID, DOI, TITLE, "D", range(8, 15)),
    "8E3I": ("2.53", VARIANT_PMID, VARIANT_DOI, VARIANT_TITLE, "C", range(2, 9)),
}


def assembly(cif: dict, pdb: str) -> None:
    resolution, pmid, doi, title, _, _ = MODELS[pdb]
    expect(cif, "exptl", "method", [("ELECTRON MICROSCOPY",)])
    expect(cif, "em_3d_reconstruction", "resolution", [(resolution,)])
    expect(cif, "citation", "id pdbx_database_id_PubMed pdbx_database_id_DOI title",
           [("primary", pmid, doi, title)])
    expect(cif, "pdbx_struct_oper_list", "id type", [("1", "identity operation")])
    expect(cif, "pdbx_struct_assembly", "id details oligomeric_details oligomeric_count",
           [("1", "author_defined_assembly", "tetrameric", "4")])
    expect(cif, "pdbx_struct_assembly_gen", "assembly_id oper_expression asym_id_list",
           [("1", "1", "A,B,C,D,E,F,G")])
    expect(cif, "struct_asym", "id entity_id", zip("ABCDEFG", "1234555", strict=True))
    expect(cif, "pdbx_entity_nonpoly", "entity_id comp_id", [("5", "ZN")])


def partial_nucleotide(cif: dict) -> None:
    """Only four phosphate-associated atoms were modeled at 8E3I label C8 (author E7)."""
    atoms = rows(cif, "atom_site", "label_asym_id label_seq_id label_atom_id auth_atom_id")
    observed = sorted((name, auth) for label, pos, name, auth in atoms if (label, pos) == ("C", "8"))
    if observed != sorted((name, name) for name in ("P", "OP1", "OP2", "O5'")):
        raise ValueError("Recheck the partial nucleotide at 8E3I C8")
    missing = ["C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "O2'", "C1'",
               "N1", "C2", "O2", "N3", "C4", "N4", "C5", "C6"]
    expect(cif, "pdbx_unobs_or_zero_occ_atoms", EXCEPTION_FIELDS + " label_atom_id auth_atom_id label_alt_id",
           [("1", "Y", "1", "E", "C", "7", "?", "C", "C", "8", atom, atom, "?") for atom in missing])


def coverage(cif: dict, *, pdb: str = "6DNH") -> dict:
    """Apply only to the polymer layout already verified by the candidate screen."""
    assembly(cif, pdb)
    rna, modeled = MODELS[pdb][-2:]
    sequences = {k: "".join(seq.split()) for k, seq in rows(cif, "entity_poly", "entity_id "
                                                            "pdbx_seq_one_letter_code")}
    # Discrepancies point to align_id. The identity with ref_id is specific to this revision.
    expect(cif, "struct_ref_seq", "align_id ref_id pdbx_auth_seq_align_beg pdbx_auth_seq_align_end", [
        (p.entity, p.entity, str(p.db_first), str(p.db_first + p.last - p.first))
        for p in CANDIDATES[pdb][1]
    ])
    names, tags, chains = {}, [], {}
    for p in CANDIDATES[pdb][1]:
        sequence = sequences[p.entity]
        monomers = (list(sequence) if p.labels == rna
                    else [protein_letters_1to3[aa].upper() for aa in sequence])
        names[p.entity] = dict(enumerate(monomers, 1))
        offset = p.db_first - p.first
        chains[p.labels] = p.entity, p.authors, offset
        if p.labels != rna:
            for i in range(1, p.first):
                tags.append((p.entity, pdb, monomers[i - 1], p.authors, str(i), "UNP",
                             p.accession, "?", "?", "expression tag", str(i + offset)))
    expect(cif, "struct_ref_seq_dif", "align_id pdbx_pdb_id_code mon_id pdbx_pdb_strand_id seq_num "
           "pdbx_seq_db_name pdbx_seq_db_accession_code db_mon_id pdbx_seq_db_seq_num details "
           "pdbx_auth_seq_num", tags)
    expect(cif, "entity_poly_seq", "entity_id num mon_id", [
        (entity, str(i), mon) for entity, values in names.items() for i, mon in values.items()
    ])
    if pdb == "8E3I":
        if chains["C"] != ("3", "E", -1) or names["3"][8] != "C":
            raise ValueError("Recheck the C8 / E7 assignment")
        partial_nucleotide(cif)
    elif any(key.startswith("_pdbx_unobs_or_zero_occ_atoms.") for key in cif):
        raise ValueError("Reassess the 6DNH atom exception table")
    present = {label: set() for label in chains}
    zinc = []
    sites = rows(cif, "atom_site", "pdbx_PDB_model_num group_PDB label_entity_id label_asym_id "
                 "auth_asym_id label_seq_id auth_seq_id pdbx_PDB_ins_code label_comp_id auth_comp_id "
                 "label_alt_id occupancy Cartn_x Cartn_y Cartn_z")
    for model, group, entity, label, author, pos, number, ins, mon, comp, alt, occ, *xyz in sites:
        if (model != "1" or alt != "." or float(occ) != 1.0 or mon != comp
                or not all(math.isfinite(float(v)) for v in xyz)):
            raise ValueError("Recheck EM model, components, occupancy and coordinates")
        if entity == "5":
            if group != "HETATM" or mon != "ZN":
                raise ValueError("Recheck bound zinc")
            zinc.append(label)
            continue
        if label not in chains or group != "ATOM" or ins != "?":
            raise ValueError("Unexpected polymer site")
        expected, strand, offset = chains[label]
        i = int(pos)
        if (pos != str(i) or entity != expected or author != strand or number != str(i + offset)
                or names[entity].get(i) != mon):
            raise ValueError("Recheck polymer chain and numbering")
        present[label].add(i)
    if sorted(zinc) != list("EFG"):
        raise ValueError("Recheck three zinc sites")
    if present[rna] != set(modeled):
        raise ValueError(f"Recheck {pdb} RNA coordinates")
    missing, result = [], {}
    for label, (entity, author, offset) in chains.items():
        if not present[label]:
            raise ValueError("Expected coordinates for every polymer")
        absent = names[entity].keys() - present[label]
        for i in absent:
            mon = names[entity][i]
            missing.append(("1", "Y", "1", author, mon, str(i + offset), "?", label, mon, str(i)))
        partial = None if pdb == "6DNH" else ([[8, 8]] if label == rna else [])
        result[label] = {"author": author, "modeled": ranges(present[label]),
                         "missing": ranges(absent), "with_unobserved_atoms": partial}
    expect(cif, "pdbx_unobs_or_zero_occ_residues", EXCEPTION_FIELDS, missing)
    return result
