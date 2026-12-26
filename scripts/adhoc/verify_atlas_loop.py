"""Verify one Atlas hairpin against a pinned mmCIF for issue #42, 2026-12-26.

Read private files and the GNRA class offline. Print one research observation.
Only --apply stores it in .temp. No import into the trait corpus.
"""

import argparse
import gzip
import hashlib
import io
import json
import re
from pathlib import Path
from tempfile import TemporaryDirectory

from Bio.PDB.MMCIF2Dict import MMCIF2Dict

from rnatraitsmech.paths import RECORDS_DIR, REPO_ROOT
from rnatraitsmech.validate import load

PILOT = REPO_ROOT / ".temp/atlas42"
ATLAS = "HL-4.17.json"
CIF = "2r8s-v1-3.cif.gz"
DIGESTS = {
    ATLAS: "4be19b60aee37b1d30eddba853fdcf8e4354c1bc905f6f6e93242e1480b01975",
    CIF: "5f18eceb2260479df1b8335ae8a490c7ccffc5c5e9f23c44561d266d0729f56d",
}
GROUP, LOOP = "HL_34789.7", "HL_2R8S_001"
TRAIT = "rnatraitsmech:c1efd214-e0c4-4b3b-9fef-cae1a669e76f"


def verified_bytes(directory: Path, name: str) -> bytes:
    data = (directory / name).read_bytes()
    if hashlib.sha256(data).hexdigest() != DIGESTS[name]:
        raise ValueError(f"SHA-256 mismatch for {name}")
    return data


def unique_keys(pairs: list[tuple]) -> dict:
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError("duplicate Atlas JSON key")
    return result


def atlas_units(data: bytes) -> list[str]:
    groups = json.loads(data, object_pairs_hook=unique_keys)
    hits = [g for g in groups if LOOP in g["alignment"]]
    if len(hits) != 1 or hits[0]["motif_id"] != GROUP:
        raise ValueError(f"expected {LOOP} in exactly one group, {GROUP}")
    positions = hits[0]["alignment"][LOOP]
    if set(positions) != set("123456"):
        raise ValueError("expected six numbered Atlas positions")
    units = [positions[str(i)] for i in range(1, 7)]
    for number, unit in enumerate(units, 149):
        # This pilot does not support alternate locations, insertions or symmetry copies.
        if not re.fullmatch(rf"2R8S\|1\|R\|[ACGU]\|{number}", unit):
            raise ValueError(f"unexpected Atlas unit at author position {number}")
    return units


def rows(cif: dict, category: str, fields: str):
    columns = [cif[f"_{category}.{field}"] for field in fields.split()]
    return zip(*columns, strict=True)


def map_loop(cif: dict, units: list[str]) -> tuple[list[dict], int]:
    revisions = rows(
        cif, "pdbx_audit_revision_history", "data_content_type major_revision minor_revision revision_date"
    )
    models = [(major, minor, date) for kind, major, minor, date in revisions if kind == "Structure model"]
    if cif["_entry.id"] != ["2R8S"] or not models or models[-1] != ("1", "3", "2024-10-30"):
        raise ValueError("expected 2R8S structure model 1.3")
    polymers = rows(cif, "entity_poly", "entity_id type")
    if [kind for entity, kind in polymers if entity == "1"] != ["polyribonucleotide"]:
        raise ValueError("expected RNA entity 1")
    sequence = rows(cif, "entity_poly_seq", "entity_id num mon_id")
    polymer = [(int(num), base) for entity, num, base in sequence if entity == "1"]
    if [num for num, _ in polymer] != list(range(1, 160)):
        raise ValueError("expected 159 ordered RNA residues")

    # Collapse atoms only if their author position has one unambiguous label mapping.
    targets = {unit.split("|")[4]: set() for unit in units}
    atoms = rows(
        cif, "atom_site",
        "pdbx_PDB_model_num auth_asym_id auth_seq_id label_comp_id label_asym_id "
        "label_entity_id label_seq_id pdbx_PDB_ins_code label_alt_id",
    )
    for model, chain, author, base, label, entity, number, insertion, alt in atoms:
        if model == "1" and chain == "R" and author in targets:
            if insertion not in {".", "?"} or alt != ".":
                raise ValueError(f"unsupported insertion or alternate at R {author}")
            targets[author].add((base, label, entity, number))

    mapped = []
    for unit in units:
        _, _, _, base, author = unit.split("|")
        matches = targets[author]
        if len(matches) != 1:
            raise ValueError(f"missing or ambiguous atom sites for R {author}")
        observed, label, entity, number = next(iter(matches))
        if (observed, label, entity) != (base, "A", "1") or (int(number), base) not in polymer:
            raise ValueError(f"inconsistent residue mapping for R {author}")
        mapped.append({
            "unit_id": unit, "auth_seq_id": int(author), "label_seq_id": int(number), "base": base
        })
    if [r["label_seq_id"] for r in mapped] != list(range(48, 54)):
        raise ValueError("expected ordered labels A 48 through 53")
    return mapped, len(polymer)


def observation(directory: Path) -> dict:
    atlas = verified_bytes(directory, ATLAS)
    structure = verified_bytes(directory, CIF)
    units = atlas_units(atlas)
    cif = MMCIF2Dict(io.StringIO(gzip.decompress(structure).decode("utf-8")))
    mapped, length = map_loop(cif, units)
    interior = "".join(row["base"] for row in mapped[1:-1])
    if not re.fullmatch("G[ACGU][AG]A", interior):
        raise ValueError("the four hairpin residues do not match GNRA")
    trait = load(RECORDS_DIR / "gnra_tetraloop.yaml")
    if (trait["id"], trait["name"], trait["trait_axis"]) != (TRAIT, "GNRA tetraloop", "SEQUENCE_STRUCTURE"):
        raise ValueError("wrong GNRA class")
    if trait["status"] not in {"PROPOSED", "REVIEWED"}:
        raise ValueError("inactive GNRA class")

    # Survey metadata only. A domain name and an offset do not supply an alignment.
    control = {"accession": "TRP4P6_R1J_0000", "version": 2, "length": 240, "offset": 71, "loop": "GGAA"}
    if length == control["length"] or interior == control["loop"]:
        raise ValueError("expected both RMDB construct length and interior to differ")
    return {
        "observation_key": "2R8S/1.3/model-1/entity-1/A/48-53",
        "candidate_trait": TRAIT,
        "atlas": {
            "release": "HL 4.17", "group": GROUP, "loop": LOOP, "sha256": DIGESTS[ATLAS],
            "url": "https://rna.bgsu.edu/rna3dhub/motifs/release/HL/4.17/json",
            "credit": "BGSU RNA group (2026), CC BY 4.0, https://creativecommons.org/licenses/by/4.0/",
            "changes": "Selected one alignment, mapped label positions and extracted the interior.",
        },
        "wwpdb": {
            "entry": "2R8S", "revision": "1.3", "sha256": DIGESTS[CIF], "license": "CC0-1.0",
            "url": "https://www.rcsb.org/versions/2R8S",
            "model": 1, "entity": "1", "auth_asym_id": "R", "label_asym_id": "A",
            "polymer_length": length, "taxon": None,
        },
        "residues": mapped,
        "interior": interior,
        "rejected_name_join": control,
    }


def save_once(path: Path, payload: bytes) -> None:
    # A same-filesystem hard link publishes complete bytes without replacing a competing writer.
    with TemporaryDirectory(dir=path.parent, prefix=".atlas-") as staging:
        candidate = Path(staging) / path.name
        candidate.write_bytes(payload)
        candidate.chmod(0o600)
        try:
            path.hardlink_to(candidate)
        except FileExistsError:
            if path.read_bytes() != payload:
                raise ValueError(f"conflicting observation at {path}") from None


def run(directory: Path, *, apply: bool = False) -> str:
    payload = json.dumps(observation(directory), indent=2, sort_keys=True) + "\n"
    if apply:
        save_once(directory / "observation.json", payload.encode())
    return payload


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--apply", action="store_true", help="save the verified private observation once")
    args = parser.parse_args()
    try:
        print(run(PILOT, apply=args.apply), end="")
    except (OSError, KeyError, TypeError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
