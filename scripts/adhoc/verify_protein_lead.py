"""Check the #1 test link against one pinned ProteinTraitsMech Git blob, 2026-12-25.

Input is a local Git checkout. Print the verified identifier and revision.
No network, worktree reads of the target record, or record writes.
"""

import argparse
import hashlib
import os
import re
import subprocess
from pathlib import Path

from rnatraitsmech.paths import RECORDS_DIR, REPO_ROOT
from rnatraitsmech.validate import load, loads, schema_errors

FIXTURES = REPO_ROOT / "tests/data"
LEAD = FIXTURES / "protein_lead.yaml"
SCHEMA = FIXTURES / "protein_lead_schema.yaml"
REVISION = "3f829ae397431b4c7fdf92f5606a72ae82527e51"
TARGET = "data/traits/function/molecular_function/go/rna-stem-loop-binding-go0035613.yaml"
SHA256 = "1db490cb4865ce5540bda3b608716b6952776e862d24aee698efb36e9cb80b08"


def check_lead(fixture: dict, target: dict) -> None:
    link = fixture["link"]
    errors = schema_errors(link, "ProteinTraitLead", SCHEMA)
    if errors:
        raise ValueError("; ".join(errors))
    if link["source_version"] != REVISION:
        raise ValueError("stale ProteinTraitsMech pin")
    source = load(RECORDS_DIR / "rna_tetraloop.yaml")
    if fixture["source_id"] != source["id"] or source["status"] not in ("PROPOSED", "REVIEWED"):
        raise ValueError("missing or inactive RNA source")
    if target.get("identifier") != link["identifier"]:
        raise ValueError("missing target identifier at the pinned revision")
    aliases = [s["synonym_text"] for s in target.get("synonyms", [])
               if s.get("synonym_type") == "EXACT_SYNONYM"]
    if not re.search(r"\bhairpin\b", source["description"], re.I) or not any(
        re.search(r"\bhairpin\b", alias, re.I) for alias in aliases
    ):
        raise ValueError("the shared hairpin terminology is missing")


def pinned_target(repo: Path) -> dict:
    # Git hooks can export GIT_DIR and redirect even an explicit git -C.
    env = {key: value for key, value in os.environ.items() if not key.upper().startswith("GIT_")}
    env["GIT_NO_LAZY_FETCH"] = "1"
    result = subprocess.run(
        ["git", "--no-replace-objects", "-C", str(repo), "cat-file", "blob", f"{REVISION}:{TARGET}"],
        env=env, capture_output=True, timeout=30,
    )
    if result.returncode:
        raise ValueError(f"missing ProteinTraitsMech commit or record: {REVISION}:{TARGET}")
    if hashlib.sha256(result.stdout).hexdigest() != SHA256:
        raise ValueError("target bytes differ from the verified ProteinTraitsMech record")
    return loads(result.stdout.decode("utf-8"))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("proteintraitsmech", type=Path)
    args = parser.parse_args()
    try:
        target = pinned_target(args.proteintraitsmech)
        check_lead(load(LEAD), target)
    except (ValueError, KeyError, OSError, subprocess.TimeoutExpired) as exc:
        parser.error(str(exc))
    print(f"Verified curation lead to {target['identifier']} ({target['label']}) at {REVISION}")


if __name__ == "__main__":
    main()
