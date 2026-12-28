"""Compare private R1J and C72 RDATs with the article table for #87, 2026-12-28 UTC.

Read three pinned inputs. Print only accession, loop and conflict metadata.
"""

import hashlib
import json
from pathlib import Path

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc import verify_rmdb_measurement as pilot

COMPARISON = REPO_ROOT / ".temp/rmdb87"
C72 = "TRP4P6_C72_0000"
C72_SHA256 = "24f538e53fbf2bcfd9058ee2010f892501cd044cba1e0572d051df7730843e60"


def compare(directory: Path, comparison: Path) -> dict:
    citation = pilot.paper_conflict(pilot.pinned(directory, pilot.TABLE))
    primary = pilot.pinned(directory, pilot.RDAT)
    other = (comparison / f"{C72}.rdat").read_bytes()
    if hashlib.sha256(other).hexdigest() != C72_SHA256:
        raise ValueError("Changed C72 input")

    # The accession comes from the release asset and digest, never the shared NAME.
    loops = {}
    for accession, data in ((pilot.ACCESSION, primary), (C72, other)):
        rows = pilot.fields(data.decode("utf-8"))
        _, _, _, loops[accession] = pilot.construct(rows)
    if loops != {pilot.ACCESSION: "GGAA", C72: "GAAA"} or citation["same_description_as"] != C72:
        raise ValueError("Reassess the deposit comparison")
    return {"loops_at_150_153": loops, "citation": citation}


if __name__ == "__main__":
    print(json.dumps(compare(pilot.PILOT, COMPARISON), indent=2))
