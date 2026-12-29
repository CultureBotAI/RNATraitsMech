"""Check private MODOMICS JSON and HTML snapshots for #140, 2026-12-29 UTC.

Report API chemical names and curator-assigned forms. Save only on explicit request.
"""

import argparse
import hashlib
import json
from pathlib import Path

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc.pilot_io import save_once

PILOT = REPO_ROOT / ".temp/modomics140"
SNAPSHOTS = {
    "modification-118.json": {
        "retrieved_at": "2026-12-29T03:37:10Z",
        "sha256": "49840e4f483929d11dc049751cc7147cd9ab427a8fb50d994dc9b8ba18ca7c3e",
    },
    "modification-118.html": {
        "retrieved_at": "2026-12-29T03:45:06Z",
        "sha256": "ec88133cfb0aa50d5e05352867da7b34e10eac43c3c5da9e7df7ef794f314fb4",
    },
    "modification-185.json": {
        "retrieved_at": "2026-12-29T03:33:34Z",
        "sha256": "26b33d808039951621cbdeb586355808fbae48e1ddeea02ac84cd31e3524cf1d",
    },
    "modification-185.html": {
        "retrieved_at": "2026-12-29T03:45:42Z",
        "sha256": "c41655caefeab85d38764a321f29dc0aaefbfe5e07911f2c9cf6701be422409a",
    },
}
# The curator checked the reciprocal links on the two HTML pages. The API lacks those links.
FORMS = {"118": "nucleoside", "185": "nucleotide"}
NAMES = {"118": "pseudouridine", "185": "pseudouridine-5'-monophosphate"}
SHORT_NAMES = {"118": "Y", "185": "pY"}


def unique_keys(pairs: list[tuple]) -> dict:
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError("Repeated MODOMICS JSON key")
    return result


def check_name(data: bytes, identifier: str) -> str:
    """Require the single expected record and check each identity field independently."""
    response = json.loads(data, object_pairs_hook=unique_keys)
    if not isinstance(response, dict) or list(response) != [identifier]:
        raise ValueError(f"Expected only MODOMICS ID {identifier}")
    row = response[identifier]
    if not isinstance(row, dict) or row.get("name") != NAMES[identifier]:
        raise ValueError(f"Check chemical name for {identifier}")
    if row.get("reference_moiety") != ["U"]:
        raise ValueError(f"Check reference moiety for {identifier}")
    if row.get("abbrev") != "P":
        raise ValueError(f"Check abbreviation for {identifier}")
    if row.get("short_name") != SHORT_NAMES[identifier]:
        raise ValueError(f"Check short name for {identifier}")
    return row["name"]


def run(directory: Path, *, apply: bool = False) -> dict:
    names = {}
    for identifier in ("118", "185"):
        for extension in ("html", "json"):
            filename = f"modification-{identifier}.{extension}"
            data = (directory / filename).read_bytes()
            if hashlib.sha256(data).hexdigest() != SNAPSHOTS[filename]["sha256"]:
                raise ValueError(f"Check SHA-256 for {filename}")
            if extension == "json":
                names[identifier] = check_name(data, identifier)

    result = {
        "source": "MODOMICS",
        "release": None,
        "names_by_id": names,
        "forms_by_id": FORMS.copy(),
        "form_basis": "Curator review of full names and reciprocal links on the pinned HTML pages",
        "shared_abbreviation": True,
        "snapshots": {name: pin.copy() for name, pin in SNAPSHOTS.items()},
    }
    if apply:
        save_once(directory / "assessment.json", render(result).encode())
    return result


def render(result: dict) -> str:
    return json.dumps(result, indent=2, sort_keys=True) + "\n"


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--apply", action="store_true", help="save the private assessment once")
    args = parser.parse_args(argv)
    print(render(run(PILOT, apply=args.apply)), end="")


if __name__ == "__main__":
    main()
