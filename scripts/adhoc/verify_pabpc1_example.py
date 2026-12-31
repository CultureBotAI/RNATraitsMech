"""Audit 1CVJ against UniProt and a primary abstract for #328, 2026-12-31 UTC.

Read three private snapshots and a header sidecar. Emit one sequence-free
observation. Resolve author chains and archive labels in pairs.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path

import yaml
from Bio.Data.IUPACData import protein_letters_1to3

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc.pilot_io import save_once
from scripts.adhoc.verify_atlas_loop import rows
from scripts.adhoc.verify_catalogue_sources import read_cif
from scripts.adhoc.verify_partner_example import encoded
from scripts.adhoc.verify_sam_ii_family import check_file, check_workspace
from scripts.adhoc.verify_uniprot_example import unique_keys

DIRECTORY = REPO_ROOT / ".temp/partner328"
UNIPROT, PDB, ARTICLE = "P11940.json", "1cvj-v2-0.cif.gz", "PMID_10499800.md"
DIGESTS = {
    UNIPROT: "d31e4a5c11cb2403aa10179e94f5a2046807c000a42b8cfc6cd00dc7a6b0e89e",
    PDB: "b03cd05ba12a194bfab9bb52db161e29152b53d491938f2b18b3acea229a0d3c",
    ARTICLE: "2dbed4c06a5395680412745c430362b60bf5e8cb06edbb3e0cfec0375ba730ad",
}
HEADER = "P11940.json.headers"
HEADER_SHA256 = "519de91ecac4e73807ec899ce2824c0143ec4e377b219d576a20511215e35aa7"
# Selected response line including its original CRLF followed by the exact JSON.
RELEASE_AND_BODY = "a64e5ff69d7bc097374664c50dc74c833dab85e10640852b4d4247627882c739"
RNA_MONOMER = "A"
PMID, DOI = "10499800", "10.1016/s0092-8674(00)81517-2"
TITLE = "Recognition of polyadenylate RNA by the poly(A)-binding protein."
RNA_LABELS, RNA_AUTHORS = "ABCDEFGH", "MNOPQRST"
PROTEIN_LABELS, PROTEIN_AUTHORS = "IJKLMNOP", "ABCDEFGH"
AMP_LABELS = "UQRVSWTX"
WATER_LABELS = ("DA", "Y,EA", "Z,FA", "AA,GA", "BA,HA", "IA", "JA", "CA,KA")


def check_article(data: bytes) -> None:
    start, header, body = data.decode().split("---", 2)
    meta = yaml.safe_load(header)
    if (start or meta["extractor_version"] != 1
            or meta["reference_id"] != "PMID:" + PMID or meta["doi"].lower() != DOI
            or meta["title"] != TITLE or meta["content_type"] != "abstract_only"):
        raise ValueError("Recheck the primary abstract")
    content = body.partition("## Content\n")[2]
    for phrase in ("cocrystal structure of human poly(A)-binding protein", "RRM1/2", "polyadenylate RNA"):
        if phrase not in content:
            raise ValueError("Recheck the experimental complex")


def release(directory: Path, body: bytes) -> str:
    path = directory / HEADER
    check_file(path)
    block = path.read_bytes()
    if hashlib.sha256(block).hexdigest() != HEADER_SHA256:
        raise ValueError("Recheck the UniProtKB header block")
    lines = [line for line in block.splitlines(keepends=True)
             if line.partition(b":")[0].lower() == b"x-uniprot-release"]
    if len(lines) != 1 or hashlib.sha256(lines[0] + body).hexdigest() != RELEASE_AND_BODY:
        raise ValueError("Recheck UniProtKB release header and response")
    return lines[0].partition(b":")[2].strip().decode("ascii")


def reference(entry: dict) -> str:
    audit = entry["entryAudit"]
    sequence = entry["sequence"]["value"]
    displayed = [iso["isoformIds"] for note in entry["comments"]
                 if note["commentType"] == "ALTERNATIVE PRODUCTS"
                 for iso in note["isoforms"] if iso["isoformSequenceStatus"] == "Displayed"]
    if (entry["primaryAccession"] != "P11940" or entry["entryType"] != "UniProtKB reviewed (Swiss-Prot)"
            or entry["organism"]["taxonId"] != 9606 or entry["genes"][0]["geneName"]["value"] != "PABPC1"
            or (audit["entryVersion"], audit["sequenceVersion"]) != (274, 2)
            or len(sequence) != 636 or entry["sequence"]["length"] != 636 or displayed != [["P11940-1"]]):
        raise ValueError("Recheck the displayed PABPC1 reference")
    links = [r for r in entry["uniProtKBCrossReferences"] if (r["database"], r["id"]) == ("PDB", "1CVJ")]
    properties = [("Chains", "A/B/C/D/E/F/G/H=1-190"), ("Method", "X-ray"), ("Resolution", "2.60 A")]
    if len(links) != 1 or sorted((p["key"], p["value"]) for p in links[0]["properties"]) != properties:
        raise ValueError("Recheck the UniProtKB structure link")
    studies = []
    for item in entry["references"]:
        paper = item["citation"]
        ids = paper.get("citationCrossReferences", [])
        if any(r["database"] == "PubMed" and r["id"] == PMID for r in ids):
            studies.append((paper["title"], item["referencePositions"],
                            [r["id"].lower() for r in ids if r["database"] == "DOI"]))
    if studies != [(TITLE, ["X-RAY CRYSTALLOGRAPHY"], [DOI])]:
        raise ValueError("Recheck the UniProtKB primary citation")
    return sequence


def expect(cif: dict, category: str, fields: str, expected) -> None:
    """Compare complete rows with multiplicity, independent of loop order."""
    if sorted(rows(cif, category, fields)) != sorted(expected):
        raise ValueError(f"Recheck 1CVJ {category}")


def polymers(cif: dict, sequence: str) -> tuple[str, str]:
    versions = rows(cif, "pdbx_audit_revision_history",
                    "data_content_type major_revision minor_revision revision_date")
    released = [(int(a), int(b), date) for kind, a, b, date in versions if kind == "Structure model"]
    if (cif["_entry.id"] != ["1CVJ"] or not released or max(released) != (2, 0, "2024-05-29")
            or cif["_exptl.method"] != ["X-RAY DIFFRACTION"] or cif["_refine.ls_d_res_high"] != ["2.6"]):
        raise ValueError("Expected 1CVJ revision 2.0 at 2.6 angstroms")
    citations = rows(cif, "citation", "id pdbx_database_id_PubMed pdbx_database_id_DOI title")
    if [(p, d.lower(), t) for key, p, d, t in citations if key == "primary"] != [(PMID, DOI, TITLE)]:
        raise ValueError("Recheck the structure's primary article")
    expect(cif, "entity", "id type src_method", [
        ("1", "polymer", "syn"), ("2", "polymer", "man"), ("3", "non-polymer", "syn"), ("4", "water", "nat")
    ])
    expect(cif, "entity_src_gen", "entity_id pdbx_gene_src_ncbi_taxonomy_id", [("2", "9606")])
    expect(cif, "struct_ref", "id db_name pdbx_db_accession entity_id pdbx_db_isoform",
           [("1", "UNP", "P11940", "2", "?"), ("2", "PDB", "1CVJ", "1", "?")])
    if any(key.startswith("_struct_ref_seq_dif.") for key in cif):
        raise ValueError("Reassess sequence differences")
    chains = rows(cif, "entity_poly", "entity_id type pdbx_strand_id pdbx_seq_one_letter_code "
                  "pdbx_seq_one_letter_code_can pdbx_target_identifier")
    sequences = []
    for entity, kind, authors, raw, canonical, target in sorted(chains):
        seq = "".join(raw.split())
        if target != "?" or seq != "".join(canonical.split()):
            raise ValueError("Reassess the target and modifications")
        sequences.append((entity, kind, authors, seq))
    if (len(sequences) != 2
            or sequences[0][:3] != ("1", "polyribonucleotide", ",".join(RNA_AUTHORS))
            or len(sequences[0][3]) != 11 or set(sequences[0][3]) != {RNA_MONOMER}
            or sequences[1] != ("2", "polypeptide(L)", ",".join(PROTEIN_AUTHORS), sequence[:190])):
        raise ValueError("Recheck the deposited RNA and P11940 residues 1–190")
    alignments = []
    for ref, authors, accession, end in (
        ("1", PROTEIN_AUTHORS, "P11940", "190"), ("2", RNA_AUTHORS, "1CVJ", "11")
    ):
        for author in authors:
            alignments.append((ref, "1CVJ", author, "1", end, accession, "1", end, "1", end))
    expect(cif, "struct_ref_seq", "ref_id pdbx_PDB_id_code pdbx_strand_id seq_align_beg seq_align_end "
           "pdbx_db_accession db_align_beg db_align_end pdbx_auth_seq_align_beg pdbx_auth_seq_align_end",
           alignments)
    return sequences[0][-1], sequences[1][-1]


def ranges(positions: set[int]) -> list[list[int]]:
    result = []
    for pos in sorted(positions):
        if result and result[-1][1] == pos - 1:
            result[-1][1] = pos
        else:
            result.append([pos, pos])
    return result


def coverage(cif: dict, rna: str, protein: str) -> dict:
    """Join by chain and position, never by searching for a run of identical bases."""
    chains = {}
    residues = []
    for entity, labels, authors, sequence in (
        ("1", RNA_LABELS, RNA_AUTHORS, rna), ("2", PROTEIN_LABELS, PROTEIN_AUTHORS, protein)
    ):
        names = [aa if entity == "1" else protein_letters_1to3[aa].upper() for aa in sequence]
        residues.extend((entity, str(i), name) for i, name in enumerate(names, 1))
        for label, author in zip(labels, authors, strict=True):
            chains[label] = (entity, author, dict(enumerate(names, 1)))
    expect(cif, "entity_poly_seq", "entity_id num mon_id", residues)
    entity_ids = {label: chain[0] for label, chain in chains.items()}
    entity_ids.update(dict.fromkeys(AMP_LABELS, "3"))
    entity_ids.update(dict.fromkeys(",".join(WATER_LABELS).split(","), "4"))
    expect(cif, "struct_asym", "id entity_id", entity_ids.items())
    expect(cif, "pdbx_entity_nonpoly", "entity_id comp_id", [("3", "AMP"), ("4", "HOH")])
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
        if entity in ("3", "4"):
            if group != "HETATM" or mon != comp or mon != {"3": "AMP", "4": "HOH"}[entity]:
                raise ValueError("Recheck nonpolymer identity")
            nonpoly.add(label)
            continue
        if group != "ATOM" or alt != "." or not all(math.isfinite(float(v)) for v in xyz):
            raise ValueError("Recheck atom type, alternate sites and coordinates")
        _, strand, names = chains[label]
        index, value = int(pos), float(occupancy)
        if (author != strand or pos != number or ins != "?" or mon != comp or names.get(index) != mon
                or atom != name or not math.isfinite(value) or not 0 <= value <= 1):
            raise ValueError("Recheck residue coordinates and occupancy")
        key = (label, index, atom)
        if key in modeled:
            raise ValueError("Duplicate polymer atom")
        modeled.add(key)
        present[label].add(index)
        if value > 0:
            positive[label].add(index)
        else:
            zero[label].add(index)
            zero_atoms.add(key)
    if nonpoly != entity_ids.keys() - chains.keys():
        raise ValueError("Recheck nonpolymer labels")

    partial = atom_exceptions(cif, chains, positive, modeled, zero_atoms)
    scheme, missing, result = [], [], {}
    for label, (entity, author, names) in chains.items():
        if not positive[label]:
            raise ValueError("Expected positive occupancy in each partner")
        for i, mon in names.items():
            pos = str(i)
            auth = (pos, mon, mon) if i in present[label] else ("?", "?", "?")
            scheme.append((label, entity, pos, mon, pos, *auth, author, "."))
            if i not in positive[label]:
                flag = "0" if i in present[label] else "1"
                missing.append(("1", "Y", flag, author, mon, pos, "?", label, mon, pos))
        result[label] = {
            "label_chain": label, "author_chain": author,
            "with_coordinates": ranges(present[label]),
            "any_positive_occupancy": ranges(positive[label]),
            "mixed_occupancy": ranges(zero[label] & positive[label]),
            "zero_only": ranges(present[label] - positive[label]),
            "missing": ranges(names.keys() - present[label]),
            "with_unobserved_atoms": ranges(partial[label]),
        }
    expect(cif, "pdbx_poly_seq_scheme", "asym_id entity_id seq_id mon_id pdb_seq_num auth_seq_num "
           "pdb_mon_id auth_mon_id pdb_strand_id pdb_ins_code", scheme)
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
        _, strand, names = chains[label]
        index = int(pos)
        key = (label, index, atom)
        if (model != "1" or polymer != "Y" or flag not in ("0", "1") or ins != "?" or author != strand
                or number != pos or names.get(index) != mon or comp != mon or atom != name or key in seen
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


def assemblies(cif: dict, chains: dict) -> list[dict]:
    expect(cif, "pdbx_struct_oper_list", "id type", [("1", "identity operation")])
    expect(cif, "pdbx_struct_assembly", "id details oligomeric_count",
           [(str(i), "author_defined_assembly", "2") for i in range(1, 9)])
    groups = rows(cif, "pdbx_struct_assembly_gen", "assembly_id oper_expression asym_id_list")
    # Nonpolymer labels are assembly-specific even where author IDs overlap.
    pairs = zip(RNA_LABELS, PROTEIN_LABELS, AMP_LABELS, WATER_LABELS, strict=True)
    result = []
    paired = zip(pairs, sorted(groups), strict=True)
    for i, ((rna, protein, ligand, water), (key, operation, members)) in enumerate(paired, 1):
        labels = [rna, protein, ligand, *water.split(",")]
        if key != str(i) or operation != "1" or sorted(members.split(",")) != sorted(labels):
            raise ValueError("Recheck the partners in each assembly")
        result.append({"assembly": key, "rna": chains[rna], "protein": chains[protein]})
    return result


def run(directory: Path, *, apply: bool = False) -> dict:
    check_workspace(directory)
    inputs = {}
    for name, expected in DIGESTS.items():
        path = directory / name
        check_file(path)
        inputs[name] = path.read_bytes()
        if hashlib.sha256(inputs[name]).hexdigest() != expected:
            raise ValueError(f"Check SHA-256 of {name}")
    version = release(directory, inputs[UNIPROT])
    check_article(inputs[ARTICLE])
    sequence = reference(json.loads(inputs[UNIPROT], object_pairs_hook=unique_keys))
    cif = read_cif(inputs[PDB])
    rna, segment = polymers(cif, sequence)
    copies = assemblies(cif, coverage(cif, rna, segment))
    if any(pair["protein"]["mixed_occupancy"] or pair["rna"]["with_unobserved_atoms"] for pair in copies):
        raise ValueError("Reassess mixed protein occupancy or missing RNA atoms")
    example = {
        "study": {"pmid": PMID, "doi": DOI, "pdb": "1CVJ", "revision": "2.0",
                  "method": "X-RAY DIFFRACTION", "resolution_angstrom": 2.6},
        "observation": "Synthetic polyadenylate in complex with a PABPC1 fragment",
        "coordinates": "one-based inclusive", "assemblies": copies,
        "rna": {"entity": "1", "label_span": [1, 11], "synthetic": True, "taxon": None,
                "transcript": None, "sequence_sha256": hashlib.sha256(rna.encode()).hexdigest()},
        "assayed_protein": {"entity": "2", "label_span": [1, 190], "reference_span": [1, 190],
                            "assayed_isoform": None, "matched_residues": len(segment),
                            "segment_sha256": hashlib.sha256(segment.encode()).hexdigest()},
        "protein_reference": {
            "accession": "UniProtKB:P11940", "displayed": "P11940-1", "taxon": "NCBITaxon:9606",
            "release": version, "entry_version": 274,
            "sequence_version": 2, "length": len(sequence),
            "sequence_sha256": hashlib.sha256(sequence.encode()).hexdigest(),
        },
        "source_sha256": DIGESTS.copy(),
    }
    result = {"format_version": 2, "example": example}
    if apply:
        output = directory / "assessment.json"
        check_file(output, optional=True)
        save_once(output, encoded(result))
    return result


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--apply", action="store_true", help="save one private assessment")
    args = parser.parse_args(argv)
    payload = encoded(run(DIRECTORY, apply=args.apply))
    print(f"Verified one 1CVJ example, {len(payload)} bytes, SHA-256 {hashlib.sha256(payload).hexdigest()}")


if __name__ == "__main__":
    main()
