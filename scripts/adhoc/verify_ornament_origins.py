"""Check the full oRNAment V1 overview for #112, 2026-12-29 UTC.

Inputs: #111 files, a private nine-row transcription and a GENCODE 31
reference for a prospective control. Output: counts and origin pairs only.
No site mapping or imputation of a missing plus-strand observation.
"""

import argparse
import hashlib
import json
import os
import re
from pathlib import Path

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc import verify_ornament as pilot
from scripts.adhoc.pilot_io import save_once
from scripts.adhoc.verify_bprna_length import check_private
from scripts.adhoc.verify_gencode import read_ucsc

DIRECTORY = REPO_ROOT / ".temp/origins112"
OVERVIEW = "overview.tsv"
HEADER = "transcript\tposition\tchrom\tstart\tend"
OVERVIEW_SHA256 = "530cb21e21f9ac8d5185fda0728385dc3da34e94f1486654472044858eb37439"
CONTROL = "gapdh31.json"
CONTROL_QUERY = (pilot.TRACK, "chr12", 6534516, 6538371)
CONTROL_SHA256 = "bb65ef00c66b61d5067548671a4623bcea68713ef40311373d2715b399b88032"
CONTROL_ID = "ENST00000229239"


def prospective_control(rows: list[dict]) -> str:
    """Reject duplicate and alternate versions of the selected stable ID."""
    matches = [row for row in rows if row["name"].partition(".")[0] == CONTROL_ID]
    if len(matches) != 1:
        raise ValueError("Expected a unique GAPDH reference model")
    row = matches[0]
    if (
        (row["name"], row["name2"], row["chrom"], row["strand"])
        != (CONTROL_ID + ".10", "GAPDH", "chr12", "+")
        or (row["txStart"], row["txEnd"]) != CONTROL_QUERY[2:]
    ):
        raise ValueError("Check the GAPDH transcript version, strand and locus")
    return row["name"]


def overview_rows(text: str, anchor: tuple[dict[str, int], int, int]) -> list[tuple[str, int, int, int]]:
    lines = text.splitlines()
    if len(lines) != 10 or lines[0] != HEADER:
        raise ValueError("Expected nine V1 display rows and the coordinate header")
    rows = []
    for line in lines[1:]:
        transcript, position, chrom, left, right = line.split("\t")
        if (
            transcript not in pilot.VERSIONS
            or chrom != "chrX"
            or not all(re.fullmatch(r"0|[1-9][0-9]*", x) for x in (position, left, right))
            or int(right) - int(left) + 1 != 7
        ):
            raise ValueError("Check V1 overview identifier, coordinates and inclusive width")
        rows.append((transcript, int(position), int(left), int(right)))
    positions, left, right = anchor
    # read_pair preserves the two lines in the digest-verified original file.
    expected = [(name, position, left, right) for name, position in positions.items()]
    if [rows[0], rows[7]] != expected:
        raise ValueError("Rows 1 and 8 disagree with the original transcription")
    if len(set(rows)) != len(rows):
        raise ValueError("Repeated coordinate row in the overview")
    return rows


def fits(blocks: list[tuple[int, int]], cds_start: int, position: int, left: int, right: int) -> set:
    """Only for the confirmed minus-strand terminal exon and downstream region."""
    start, end = blocks[0]
    prior = sum(b - a for a, b in blocks[1:])
    pairs = set()
    for genomic in (0, 1):
        lo, hi = left - genomic, right - genomic + 1
        if start <= lo < hi <= min(end, cds_start):
            offset = prior + end - hi
            for transcript in (0, 1):
                if offset + transcript == position:
                    pairs.add((genomic, transcript))
    return pairs


def compare(rows: list[tuple[str, int, int, int]], models: list[dict]) -> dict:
    by_id = {}
    for row in models:
        name, _, version = row["name"].partition(".")
        if name in by_id or pilot.VERSIONS.get(name) != version:
            raise ValueError("Recheck TSPAN6 versions and uniqueness")
        by_id[name] = pilot.exons(row), row["cdsStart"]
    if set(by_id) != set(pilot.VERSIONS):
        raise ValueError("Missing TSPAN6 model")
    possible = {(g, t) for g in (0, 1) for t in (0, 1)}
    intervals = set()
    for name, position, left, right in rows:
        possible &= fits(*by_id[name], position, left, right)
        intervals.add((left, right))
    if possible != {(0, 1), (1, 0)}:
        raise ValueError("Reassess the #111 ambiguity against the complete display")
    return {
        "display_rows": len(rows),
        "distinct_displayed_intervals": len(intervals),
        "minus_strand_transcripts": len(by_id),
        "compatible_origins_genomic_then_transcript": [list(pair) for pair in sorted(possible)],
        "coordinate_origin": "unresolved",
        "site_mapping": False,
    }


def run(original: Path, directory: Path, *, apply: bool = False) -> dict:
    for folder in (original, directory):
        workspace = folder.parent
        if (
            ".." in folder.parts or workspace.is_symlink()
            or workspace.resolve(strict=True) != workspace.absolute()
        ):
            raise ValueError("Use a workspace without redirected ancestors")
        info = workspace.lstat()
        if info.st_uid != os.getuid() or not info.st_mode & 0o200 or info.st_mode & 0o022:
            raise ValueError("Use a workspace owned by you with owner-only write access")
        check_private(folder, directory=True)
    for name in (pilot.FIGURE, pilot.PAIR, pilot.REFERENCE):
        check_private(original / name)
    for name in (OVERVIEW, CONTROL):
        check_private(directory / name)

    # Leave the #111 assessment alone. Its checker verifies the figure,
    # paired transcription, source annotations, strand and two original rows.
    baseline = pilot.run(original)
    pair = (original / pilot.PAIR).read_bytes()
    if hashlib.sha256(pair).hexdigest() != baseline["sha256"][pilot.PAIR]:
        raise ValueError("Changed original transcription")
    anchor = pilot.read_pair(pair.decode("utf-8"))
    reference = (original / pilot.REFERENCE).read_bytes()
    if hashlib.sha256(reference).hexdigest() != baseline["sha256"][pilot.REFERENCE]:
        raise ValueError("Changed TSPAN6 annotation")
    models = json.loads(reference, object_pairs_hook=pilot.unique_keys)
    raw = (directory / OVERVIEW).read_bytes()
    if hashlib.sha256(raw).hexdigest() != OVERVIEW_SHA256:
        raise ValueError("Unexpected overview SHA-256")
    result = compare(overview_rows(raw.decode("ascii"), anchor), models[pilot.TRACK])
    control, info = read_ucsc(directory / CONTROL, "GAPDH", CONTROL_QUERY, CONTROL_SHA256)
    result.update({
        "source": baseline["source"],
        "assumptions": baseline["assumptions"],
        "reference_track": pilot.TRACK,
        "prospective_plus_reference_only": prospective_control(control),
        "plus_strand_display_rows_used": 0,
        "sha256": {**baseline["sha256"], OVERVIEW: OVERVIEW_SHA256, CONTROL: info["sha256"]},
    })
    if apply:
        output = directory / "assessment.json"
        check_private(output)
        save_once(output, (json.dumps(result, indent=2, sort_keys=True) + "\n").encode())
    return result


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--apply", action="store_true", help="save the private comparison once")
    args = parser.parse_args(argv)
    print(json.dumps(run(pilot.PILOT, DIRECTORY, apply=args.apply), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
