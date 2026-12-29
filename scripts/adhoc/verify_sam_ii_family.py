"""Audit the SAM-II assignment for 2QWY (#101), 2026-12-29 UTC.

Check six private inputs. Report residue identifiers and counts, with no sequence
output, inferred family interval, new observation or family-wide trait assignment.
"""

import argparse
import gzip
import hashlib
import json
import os
import re
import stat
from collections import Counter
from pathlib import Path

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc import verify_catalogue_sources as catalogue
from scripts.adhoc import verify_rna3db as db
from scripts.adhoc.pilot_io import save_once
from scripts.adhoc.verify_atlas_loop import rows

PILOT = REPO_ROOT / ".temp/family101"
OLDER = "pdb_full_region-15.0.txt.gz"
HUB = "pdb_chain_to_best_rfam.txt"
DIGESTS = {
    catalogue.MODEL: catalogue.DIGESTS[catalogue.MODEL],
    catalogue.REGIONS: catalogue.DIGESTS[catalogue.REGIONS],
    catalogue.SYMBOLS: catalogue.DIGESTS[catalogue.SYMBOLS],
    db.BUNDLE: db.DIGESTS[db.BUNDLE],
    OLDER: "24aa6a4e3c100d74521f7a01a6c6b08d53a5d445d7e8677795c3f385f106dc3b",
    HUB: "b87b633a0d1309c428fa849310cbb518c5999a726cb99e7623965c9c3c2f83fb",
}
HEADER = "rfam_acc pdb_id chain pdb_start pdb_end bit_score evalue_score cm_start cm_end mapped_by"
OFFSETS = {"A": 0, "B": 200, "C": 400}
OUTPUT = "assessment-v2.json"


def check_numbering(cif: dict) -> dict:
    """Compare every model 1 RNA identifier with the polymer scheme for this revision."""
    scheme = list(rows(
        cif, "pdbx_poly_seq_scheme",
        "asym_id entity_id seq_id pdb_strand_id pdb_seq_num auth_seq_num pdb_ins_code",
    ))
    expected = [
        (chain, "1", str(i), chain, str(i), str(i + offset), ".")
        for chain, offset in OFFSETS.items() for i in range(1, 53)
    ]
    if sorted(scheme) != sorted(expected):
        raise ValueError("Unexpected polymer numbering or insertion code")

    sites = rows(
        cif, "atom_site",
        "pdbx_PDB_model_num label_asym_id label_entity_id label_seq_id "
        "auth_asym_id auth_seq_id pdbx_PDB_ins_code label_comp_id auth_comp_id",
    )
    observed = set()
    ligands = set()
    rna_ids = {(author, number) for _, _, _, author, number, _, _ in scheme}
    for model, label, entity, seq, author, number, insertion, component, auth_component in sites:
        if model != "1":
            raise ValueError("Expected only model 1 in 2QWY 1.2")
        if entity == "1" or label in OFFSETS:
            observed.add((label, entity, seq, author, number, insertion))
        elif (author, number) in rna_ids:
            raise ValueError("Another entity shares an RNA coordinate identifier")
        if entity == "5" or label in {"H", "K", "O"} or "SAM" in (component, auth_component):
            if (entity, seq, insertion, component, auth_component) != ("5", ".", "?", "SAM", "SAM"):
                raise ValueError("Unexpected SAM identifiers")
            ligands.add((label, author, number))
    if ligands != {("H", "A", "100"), ("K", "B", "300"), ("O", "C", "500")}:
        raise ValueError("Check SAM chain pairs and residue numbers")
    # In this entry atom_site.auth_seq_id matches pdb_seq_num, even on B and C.
    if observed != {(a, e, i, b, pdb, "?") for a, e, i, b, pdb, _, _ in scheme}:
        raise ValueError("Coordinate identifiers disagree with the polymer scheme")
    return {
        chain: {
            "auth_asym_id": chain, "label_seq_id": [1, 52], "atom_site.auth_seq_id": [1, 52],
            "pdbx_poly_seq_scheme.auth_seq_num": [1 + offset, 52 + offset],
        }
        for chain, offset in OFFSETS.items()
    }


def check_cluster(components: dict) -> dict:
    """Inspect only the metadata keys and release identifiers for this entry."""
    names = {f"2qwy_{chain}" for chain in OFFSETS}
    key = ("component_1", "2qwy_B")
    found = False
    for component, groups in db.require_object(components).items():
        for representative, members in db.require_object(groups).items():
            group = db.require_object(members)
            if (component, representative) != key:
                if any(k.lower().startswith("2qwy_") for k in (representative, *group)):
                    raise ValueError("Unexpected 2QWY cluster")
                continue
            if set(group) != names:
                raise ValueError("Check the three RNA3DB member keys")
            for member in group.values():
                if (set(db.require_object(member)) != {
                    "length", "release_date", "resolution", "sequence", "structure_method"
                } or member["length"] != 52 or member["release_date"] != "2008-01-22"):
                    raise ValueError("Review RNA3DB metadata for new or changed fields")
            found = True
    if not found:
        raise ValueError("Expected RNA3DB cluster")
    return {
        "release": db.RELEASE, "component": key[0], "representative": key[1],
        "members": sorted(names), "family_interval_in_member_metadata": False,
    }


def check_hub(table: str) -> dict:
    lines = table.splitlines()
    if not lines or lines[0].split("\t") != HEADER.split():
        raise ValueError("Check RNA 3D Hub header")
    counts = Counter()
    control = Counter()
    for line in lines[1:]:
        fields = line.split("\t")
        if (len(fields) != 10 or not all(fields) or not re.fullmatch(r"RF[0-9]{5}", fields[0])
                or not re.fullmatch(r"[A-Za-z0-9]{4}", fields[1])
                or fields[-1] not in {"rna3dhub", "rfam"}):
            raise ValueError("Malformed RNA 3D Hub assignment")
        family, entry, source = fields[0], fields[1].upper(), fields[-1]
        if family == "RF00521" or entry == "2QWY":
            raise ValueError("Review the new family or entry in RNA 3D Hub")
        counts[source] += 1
        if family == "RF00162":
            control[source] += 1
    if counts != {"rfam": 14526, "rna3dhub": 2313} or control != {"rfam": 31}:
        raise ValueError("Check RNA 3D Hub coverage and control attribution")
    return {
        # HTTP response metadata for the pinned Hub digest, independent of the Rfam releases.
        "retrieved_utc": "2026-12-29", "last_modified_utc": "2026-12-23T11:55:52Z",
        "rows_by_provider": dict(counts),
        "RF00162_by_provider": dict(control), "RF00521_rows": 0, "2QWY_rows": 0,
    }


def check_tables(inputs: dict[str, bytes]) -> dict:
    catalogue.check_symbols(inputs[catalogue.SYMBOLS].decode())
    result = {}
    for release, name, expected in [("15.0", OLDER, 18956), ("15.2", catalogue.REGIONS, 21219)]:
        total, control, significant = catalogue.region_counts(gzip.decompress(inputs[name]).decode())
        if (total, control, significant) != (expected, 29, 29):
            raise ValueError(f"Check Rfam {release} coverage or SAM-I control")
        result[release] = {
            "region_rows": total, "RF00162_rows": control, "RF00162_significant": significant,
            "RF00521_rows": 0, "2QWY_rows": 0,
        }
    return result


def check_workspace(directory: Path) -> None:
    """Use a trusted checkout and refuse redirected or writable-by-others staging paths."""
    workspace = directory.parent
    if ".." in directory.parts or directory.resolve() != directory.absolute():
        raise ValueError("Expected a workspace without redirected paths")
    parent = workspace.lstat()
    if parent.st_uid != os.getuid() or not parent.st_mode & 0o200 or parent.st_mode & 0o022:
        raise ValueError("Use a workspace owned by you with owner-only write access")
    folder = directory.lstat()
    if not stat.S_ISDIR(folder.st_mode) or folder.st_uid != os.getuid() or folder.st_mode & 0o077:
        raise ValueError("Expected a private staging directory")


def check_file(path: Path, *, optional: bool = False) -> None:
    try:
        info = path.lstat()
    except FileNotFoundError:
        if optional:
            return
        raise
    if (not stat.S_ISREG(info.st_mode) or info.st_uid != os.getuid()
            or info.st_mode & 0o077 or info.st_nlink != 1):
        raise ValueError(f"Expected a private regular file you own with one link at {path}")


def run(directory: Path, *, apply: bool = False) -> dict:
    check_workspace(directory)
    inputs = {}
    for name, digest in DIGESTS.items():
        path = directory / name
        check_file(path)
        data = path.read_bytes()
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError(f"Check SHA-256 for {name}")
        inputs[name] = data
    cif = catalogue.read_cif(inputs[catalogue.MODEL])
    complex_check = catalogue.sam_structure(cif)
    result = {
        "structure": complex_check["structure"], "model": 1, "rna_entity": "1",
        "reused_pmid": complex_check["pmid"], "new_studies": 0,
        "rna_by_label_chain": check_numbering(cif),
        "rna3db": check_cluster(db.read_clusters(inputs[db.BUNDLE])),
        "rfam_pdb_full_region": check_tables(inputs), "rna_3d_hub": check_hub(inputs[HUB].decode()),
        "RF00521_assignment": "unresolved", "family_interval": None, "sha256": DIGESTS.copy(),
    }
    if apply:
        payload = json.dumps(result, indent=2, sort_keys=True) + "\n"
        output = directory / OUTPUT
        check_file(output, optional=True)
        save_once(output, payload.encode())
    return result


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--apply", action="store_true", help="save the private assessment once")
    args = parser.parse_args(argv)
    print(json.dumps(run(PILOT, apply=args.apply), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
