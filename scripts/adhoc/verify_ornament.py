"""Check two oRNAment tutorial rows against GENCODE 31 for #111, 2026-12-28 UTC.

Inputs are a private V1 screenshot, a manual transcription and UCSC genePred JSON.
Report only counts, provenance and coordinate ambiguity. Never emit a site.
"""

import argparse
import hashlib
import json
import re
from datetime import UTC, datetime
from pathlib import Path

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc.pilot_io import save_once

PILOT = REPO_ROOT / ".temp/ornament111"
FIGURE = "Results_overview.png"
PAIR = "tutorial-pair.tsv"
REFERENCE = "tspan6-gencode31.json"
DIGESTS = {
    FIGURE: "deb442661afe3404fd1d9b4ee613b06784cdbcf2b6510ccfdc2ad2e87be72711",
    PAIR: "006aff1958580855d091db66ebd107a1505474610bf4e3a3a1d6b215b281e3cc",
}
ANNOTATION_SHA256 = "cf7baa0c10eb2e785b372192c9a8578352756e6b2fdb0e7635d5645b91a4fb80"
TRACK = "wgEncodeGencodeCompV31"
VERSIONS = {"ENST00000373020": "8", "ENST00000612152": "4"}
HEADER = "transcript\tmotif\tposition\tscore\tunpaired_probability\tchrom\tstart\tend"


def read_pair(text: str) -> tuple[dict[str, int], int, int]:
    """Read exactly the two manually selected rows, preserving transcript identity."""
    lines = text.splitlines()
    if len(lines) != 3 or lines[0] != HEADER:
        raise ValueError("Expected the tutorial header and two rows")
    positions = {}
    intervals = set()
    for line in lines[1:]:
        transcript, motif, position, score, unpaired, chrom, left, right = line.split("\t")
        if transcript not in VERSIONS or transcript in positions or (motif, chrom) != ("A1CF (2)", "chrX"):
            raise ValueError("Recheck tutorial transcript, motif and chromosome")
        if not all(re.fullmatch(r"0\.[0-9]{3}|1\.000", x) for x in (score, unpaired)) or score == unpaired:
            raise ValueError("Check the two distinct displayed score fields")
        if not all(re.fullmatch(r"[1-9][0-9]*", x) for x in (position, left, right)):
            raise ValueError("Invalid tutorial position")
        positions[transcript] = int(position)
        intervals.add((int(left), int(right), score, unpaired))
    if len(intervals) != 1:
        raise ValueError("Different intervals or annotations in the selected pair")
    left, right, _, _ = intervals.pop()
    if right - left + 1 != 7:
        raise ValueError("Recheck the inclusive width in this example")
    return positions, left, right


def annotation_digest(data: dict) -> str:
    # The API stamps each response. Pin the query, data time, complete rows and row order.
    stable = {k: v for k, v in data.items() if k not in {"downloadTime", "downloadTimeStamp"}}
    encoded = json.dumps(stable, sort_keys=True, separators=(",", ":")) + "\n"
    return hashlib.sha256(encoded.encode()).hexdigest()


def exons(row: dict) -> list[tuple[int, int]]:
    """Check the two selected minus-strand models in ascending genomic order."""
    if (row["chrom"], row["strand"], row["name2"]) != ("chrX", "-", "TSPAN6"):
        raise ValueError("Unexpected chromosome, strand or gene")

    def numbers(key: str) -> list[int]:
        value = row[key]
        if not re.fullmatch(r"(?:[0-9]+,)+", value):
            raise ValueError("Malformed genePred coordinates")
        return [int(x) for x in value[:-1].split(",")]

    blocks = list(zip(numbers("exonStarts"), numbers("exonEnds"), strict=True))
    if (
        len(blocks) != row["exonCount"]
        or (blocks[0][0], blocks[-1][1]) != (row["txStart"], row["txEnd"])
        or any(start >= end for start, end in blocks)
        or any(blocks[i - 1][1] > blocks[i][0] for i in range(1, len(blocks)))
        or not row["txStart"] <= row["cdsStart"] < row["cdsEnd"] <= row["txEnd"]
    ):
        raise ValueError("Check coding transcript boundaries and exon order")
    return blocks


def check_origins(data: dict, positions: dict[str, int], left: int, right: int) -> list[list[int]]:
    """Try both origins independently, assuming an inclusive genomic span and transcript start."""
    source = data["genome"], data["track"], data["trackType"], data["chrom"]
    if (
        source != ("hg38", TRACK, "genePred", "chrX")
        or (data["start"], data["end"]) != (left - 1, right)
        or data["itemsReturned"] != 2
        or len(data[TRACK]) != 2
    ):
        raise ValueError("Unexpected UCSC query or row count")
    seen = set()
    possible = {(g, t) for g in (0, 1) for t in (0, 1)}
    for row in data[TRACK]:
        transcript, _, version = row["name"].partition(".")
        if transcript in seen or VERSIONS.get(transcript) != version:
            raise ValueError("Ambiguous or unexpected GENCODE 31 identifier")
        seen.add(transcript)
        blocks = exons(row)
        # Both tutorial rows fall in the lowest genomic exon, downstream of the CDS.
        # On the minus strand higher exons come first in the mature transcript.
        start, end = blocks[0]
        preceding = sum(b - a for a, b in blocks[1:])
        matches = set()
        for genomic in (0, 1):
            lo, hi = left - genomic, right - genomic + 1
            if not start <= lo < hi <= min(end, row["cdsStart"]):
                continue
            offset = preceding + (end - hi)
            for transcript_origin in (0, 1):
                if offset + transcript_origin == positions[transcript]:
                    matches.add((genomic, transcript_origin))
        possible &= matches
    if seen != set(positions) or possible != {(0, 1), (1, 0)}:
        raise ValueError("Reassess the coordinate ambiguity before drawing a conclusion")
    return [list(pair) for pair in sorted(possible)]


def unique_keys(pairs: list[tuple]) -> dict:
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError("Duplicate UCSC response key")
    return result


def run(directory: Path, *, apply: bool = False) -> dict:
    inputs = {}
    for name, digest in DIGESTS.items():
        raw = (directory / name).read_bytes()
        if hashlib.sha256(raw).hexdigest() != digest:
            raise ValueError(f"Unexpected SHA-256 for {name}")
        inputs[name] = raw
    reference = (directory / REFERENCE).read_bytes()
    data = json.loads(reference, object_pairs_hook=unique_keys)
    clock = data.get("downloadTime")
    epoch = data.get("downloadTimeStamp")
    if not isinstance(clock, str) or type(epoch) is not int:
        raise ValueError("Missing or invalid UCSC retrieval timestamps")
    pattern = "%Y:%m:%dT%H:%M:%SZ"
    stamp = datetime.strptime(clock, pattern).replace(tzinfo=UTC)
    if stamp.strftime(pattern) != clock or stamp.timestamp() != epoch:
        raise ValueError("Inconsistent UCSC retrieval timestamps")
    if annotation_digest(data) != ANNOTATION_SHA256:
        raise ValueError("Unexpected GENCODE annotation digest")
    origins = check_origins(data, *read_pair(inputs[PAIR].decode()))
    result = {
        "source": "oRNAment V1 tutorial, human, Ensembl 97",
        "reference_track": TRACK,
        "matched_transcripts": len(VERSIONS),
        "version_source": "GENCODE 31 cross-check only",
        "distinct_displayed_intervals": 1,
        "assumptions": {
            "genomic_endpoints": "inclusive",
            "span_nt": 7,
            "transcript_position": "first base in transcript order",
        },
        "compatible_origins_genomic_then_transcript": origins,
        "coordinate_origin": "unresolved",
        "evidence": "prediction only",
        "experimental_binding": "unresolved",
        "sha256": {**DIGESTS, REFERENCE: hashlib.sha256(reference).hexdigest()},
    }
    if apply:
        payload = json.dumps(result, indent=2, sort_keys=True) + "\n"
        save_once(directory / "assessment.json", payload.encode())
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--apply", action="store_true", help="save one private assessment")
    args = parser.parse_args()
    print(json.dumps(run(PILOT, apply=args.apply), indent=2, sort_keys=True))
