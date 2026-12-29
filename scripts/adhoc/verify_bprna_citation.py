"""Compare private bpRNA_PDB_9 citation metadata for #124, 2026-12-29 UTC.

Check the original #122 sources, one Perl input row and the pinned loader
as text. No Perl, SQL or website execution. Output is private metadata.
"""

import argparse
import hashlib
import json
import re
from pathlib import Path

from scripts.adhoc import verify_bprna as pilot
from scripts.adhoc.extract_bprna_citation import DIRECTORY
from scripts.adhoc.pilot_io import save_once
from scripts.adhoc.verify_bprna_length import check_private

DIGESTS = {
    "loader.pl.txt": "302e3e6cc278d93d7a7bd3f5ceccc957235ef104528bc29ec2f796ab58d2bb46",
    "perl-row.tsv": "02b1435db9d8b94339ac1bbe69332a2c2e9750c13301f44e805900d63f2b29d1",
}
CITATION = ("rna_OriginPubMedID", "rna_OriginPubMedCentralID")


def loader_fields(text: str) -> list[str]:
    """Check the declarations at fixed lines in this revision, without interpreting the program."""
    lines = text.splitlines()
    if len(lines) < 70:
        raise ValueError("Incomplete loader")
    insert = re.fullmatch(
        r'my \$c1 = \$db->prepare\("INSERT INTO RNA \(([\w,]+)\) VALUES \((.+)\)"\);',
        lines[58].strip(),
    )
    split = re.fullmatch(r"my\(([\w$,]+)\)=split/\\t/;", lines[60].strip())
    execute = re.fullmatch(r"\$c1->execute\(([\w$,]+)\);", lines[69].strip())
    if not insert or not split or not execute:
        raise ValueError("Check the archived loader statements")
    fields = insert[1].split(",")
    names = ["$" + name for name in fields]
    if (
        len(fields) != len(set(fields))
        or len(fields) != 27
        or fields[:2] != ["rna_ID", "rna_Name"]
        or (fields[12], fields[14]) != ("rna_OriginName", "rna_OriginURL")
        or (fields[13], fields[15]) != CITATION
        or fields[20] != "rna_CreationDate"
        or split[1].split(",") != names
        or execute[1].split(",") != names[:20] + names[21:]
        or insert[2].replace(" ", "").split(",") != ["?"] * 20 + ["NOW()"] + ["?"] * 4
    ):
        raise ValueError("Recheck input order, destination columns, arguments and placeholder mismatch")
    return fields


def assess(sql: str, entry: dict, loader: str, row: str) -> dict:
    """Compare only this input with the two named SQL fields. Never relabel identifiers."""
    prior = pilot.assess(sql, entry)
    original = pilot.parse_row(sql)
    fields = loader_fields(loader)
    parts = row.splitlines()
    if len(parts) != 1 or parts[0].startswith("#"):
        raise ValueError("Expected one uncommented input row")
    values = parts[0].split("\t")
    if len(values) != len(fields):
        raise ValueError("Recheck the Perl table width")
    by_name = dict(zip(fields, values, strict=True))
    keys = ("rna_ID", "rna_Name", "rna_OriginName", "rna_OriginURL")
    if any(original.get(key) != by_name[key] for key in keys):
        raise ValueError("Check the Perl input identity")
    pair = {key: by_name[key] for key in CITATION}
    if tuple(pair.values()) != ("NA", "8700212"):
        raise ValueError("Recheck both literal Perl input fields")
    return {
        "annotation": prior["annotation"],
        "archive": prior["archive"],
        "sql_fields": {key: original[key] for key in CITATION},
        "perl_input_by_declared_order": pair,
        "loader": "static only, 27 columns but 25 value expressions",
        "web_field_binding": "unverified",
        "catalogue_publication_fields": prior["catalogue_publication_fields"],
        "position_mapping": prior["position_mapping"],
        "rcsb_primary_pmid": prior["rcsb_primary_pmid"],
        "rcsb_primary_doi": prior["rcsb_primary_doi"],
        "independent_studies": prior["independent_studies"],
    }


def run(original: Path, directory: Path, *, apply: bool = False) -> dict:
    check_private(directory, directory=True)
    inputs = {}
    for name, digest in DIGESTS.items():
        path = directory / name
        check_private(path)
        data = path.read_bytes()
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError(f"Check SHA-256 for {name}")
        inputs[name] = data.decode("ascii")
    sql, entry = pilot.read_inputs(original)
    result = assess(sql, entry, inputs["loader.pl.txt"], inputs["perl-row.tsv"])
    result["sha256"] = {**pilot.DIGESTS, **DIGESTS}
    if apply:
        path = directory / "assessment.json"
        check_private(path)
        payload = json.dumps(result, indent=2, sort_keys=True) + "\n"
        save_once(path, payload.encode())
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--apply", action="store_true", help="save the private assessment")
    args = parser.parse_args()
    result = run(pilot.PILOT, DIRECTORY, apply=args.apply)
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
