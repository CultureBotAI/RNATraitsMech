"""Check two private MODOMICS JSON snapshots for #140, 2026-12-29 UTC.

Report a chemical form per source ID and whether the abbreviations collide.
The optional output is a private assessment, never a trait or site annotation.
"""

import argparse
import hashlib
import json
from pathlib import Path

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc.pilot_io import save_once

PILOT = REPO_ROOT / ".temp/modomics140"
DIGESTS = {
    "118": "49840e4f483929d11dc049751cc7147cd9ab427a8fb50d994dc9b8ba18ca7c3e",
    "185": "26b33d808039951621cbdeb586355808fbae48e1ddeea02ac84cd31e3524cf1d",
}
# Form is the curator's interpretation of the names and reciprocal detail-page links.
# The single-record API has neither a form field nor a related-record field.
FORMS = {"118": "nucleoside", "185": "nucleotide"}
NAMES = {"118": "pseudouridine", "185": "pseudouridine-5'-monophosphate"}


def unique_keys(pairs: list[tuple]) -> dict:
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError("Repeated MODOMICS JSON key")
    return result


def abbreviation(data: bytes, identifier: str) -> str:
    """Require exactly one matching record, never join records on the abbreviation."""
    response = json.loads(data, object_pairs_hook=unique_keys)
    if not isinstance(response, dict) or list(response) != [identifier]:
        raise ValueError(f"Expected only MODOMICS ID {identifier}")
    row = response[identifier]
    if not isinstance(row, dict) or row.get("name") != NAMES[identifier]:
        raise ValueError(f"Check chemical name for {identifier}")
    if row.get("reference_moiety") != ["U"]:
        raise ValueError(f"Check reference moiety for {identifier}")
    value = row.get("abbrev")
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"Check abbreviation for {identifier}")
    return value


def run(directory: Path, *, apply: bool = False) -> dict:
    abbreviations = {}
    for identifier, digest in DIGESTS.items():
        path = directory / f"modification-{identifier}.json"
        data = path.read_bytes()
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError(f"Check SHA-256 for {path.name}")
        abbreviations[identifier] = abbreviation(data, identifier)

    if abbreviations["118"] != abbreviations["185"]:
        raise ValueError("Recheck the shared abbreviation")
    result = {
        "source": "MODOMICS",
        "retrieved_utc_date": "2026-12-29",
        "release": None,
        "forms_by_id": FORMS.copy(),
        "shared_abbreviation": True,
        "sha256_by_id": DIGESTS.copy(),
    }
    if apply:
        save_once(directory / "assessment.json", render(result).encode())
    return result


def render(result: dict) -> str:
    return json.dumps(result, indent=2, sort_keys=True) + "\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--apply", action="store_true", help="save the private assessment once")
    args = parser.parse_args()
    print(render(run(PILOT, apply=args.apply)), end="")
