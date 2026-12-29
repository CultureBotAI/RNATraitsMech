"""Compare four private UCSC GENCODE JSON responses for #147, 2026-12-29 UTC.

Report two transcript models by release and the scope of a separate PolyA query.
Save the private metadata assessment only with an explicit --apply.
"""

import argparse
import hashlib
import json
from datetime import UTC, datetime
from pathlib import Path

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc.pilot_io import save_once
from scripts.adhoc.verify_ornament import annotation_digest, exons, unique_keys

PILOT = REPO_ROOT / ".temp/gencode147"
POLYA = "wgEncodeGencodePolyaV50"
WINDOW = ("chrX", 100626000, 100638000)
QUERIES = {
    "comp31": ("wgEncodeGencodeCompV31", "chrX", 100629803, 100629810),
    "comp50": ("wgEncodeGencodeCompV50", *WINDOW),
    "polya50": (POLYA, *WINDOW),
    "control50": (POLYA, "chr1", 134956, 141482),
}
# Bind the full response except the two download clock fields, as in the release 31 pilot.
DIGESTS = {
    "comp31": "cf7baa0c10eb2e785b372192c9a8578352756e6b2fdb0e7635d5645b91a4fb80",
    "comp50": "c7148e025d2110930158b247c203b7410577fb84653093fbf75189058ce184a8",
    "polya50": "00917d66946654184369af3a0fe36ee066268c0cac3afa51f60f345e66131451",
    "control50": "e9d26a9186a8d13dae6334fa0e2f14a9c1207aba0dbd2c4576f86bebf1e82be9",
}
VERSIONS = {
    "comp31": ("ENST00000373020.8", "ENST00000612152.4"),
    "comp50": ("ENST00000373020.9", "ENST00000612152.4"),
}
# The first three sample rows of the UCSC PolyA V50 schema, in genomic order.
CONTROL = [
    ("383460", "pseudo_polyA", 134956, 134962),
    ("383461", "polyA_site", 141473, 141475),
    ("383462", "polyA_signal", 141476, 141482),
]


def read_track(path: Path, key: str) -> tuple[list[dict], dict]:
    return read_ucsc(path, key, QUERIES[key], DIGESTS[key])


def read_ucsc(path: Path, key: str, query: tuple[str, str, int, int], digest: str) -> tuple[list[dict], dict]:
    """Check one UCSC genePred response against its query and normalized digest."""
    raw = path.read_bytes()
    data = json.loads(raw, object_pairs_hook=unique_keys)
    if not isinstance(data, dict):
        raise ValueError("Expected one UCSC response object")
    clock, epoch = data.get("downloadTime"), data.get("downloadTimeStamp")
    if not isinstance(clock, str) or type(epoch) is not int:
        raise ValueError("Missing or invalid UCSC download time")
    pattern = "%Y:%m:%dT%H:%M:%SZ"
    stamp = datetime.strptime(clock, pattern).replace(tzinfo=UTC)
    if stamp.strftime(pattern) != clock or stamp.timestamp() != epoch:
        raise ValueError("Inconsistent UCSC download time")
    if annotation_digest(data) != digest:
        raise ValueError(f"Unexpected annotation digest for {key}")

    if type(data.get("dataTimeStamp")) is not int:
        raise ValueError(f"Invalid UCSC data timestamp for {key}")
    if epoch < data["dataTimeStamp"]:
        raise ValueError(f"Download predates track data for {key}")

    track, chrom, start, end = query
    if (
        data.get("genome") != "hg38"
        or data.get("trackType") != "genePred"
        or (data.get("track"), data.get("chrom")) != (track, chrom)
        or type(data.get("start")) is not int
        or type(data.get("end")) is not int
        or (data["start"], data["end"]) != (start, end)
    ):
        raise ValueError(f"Check UCSC query for {key}")
    rows = data.get(track)
    if not isinstance(rows, list) or not all(isinstance(row, dict) for row in rows):
        raise ValueError(f"Missing or invalid track array for {key}")
    # The empty response omits itemsReturned, but still has an explicit empty track array.
    count = data.get("itemsReturned", 0)
    if type(count) is not int or count != len(rows):
        raise ValueError(f"Check item count for {key}")
    return rows, {
        "track": track,
        "downloaded_utc": stamp.strftime("%Y-%m-%dT%H:%M:%SZ"),
        "sha256": hashlib.sha256(raw).hexdigest(),
        "annotation_sha256": digest,
    }


def check_polya(target: list[dict], control: list[dict]) -> None:
    if target:
        raise ValueError("Review new PolyA rows in the chrX window")
    check_control(control)


def check_control(control: list[dict]) -> None:
    """Verify the three chr1 PolyA schema examples shared with the attribution check."""
    seen = []
    for row in control:
        start, end = row.get("txStart"), row.get("txEnd")
        if (
            row.get("chrom") != "chr1"
            or row.get("strand") != "-"
            or type(start) is not int
            or type(end) is not int
            or type(row.get("exonCount")) is not int
            or row["exonCount"] != 1
            or row.get("exonStarts") != f"{start},"
            or row.get("exonEnds") != f"{end},"
        ):
            raise ValueError("Check PolyA control coordinates")
        seen.append((row.get("name"), row.get("name2"), start, end))
    if seen != CONTROL:
        raise ValueError("Check PolyA sample IDs, labels and intervals")


def models(rows: list[dict], key: str) -> dict[str, list[tuple[int, int]]]:
    """Select by stable stem, require the observed release suffix and validate complete exon chains."""
    expected = {name.split(".")[0]: name for name in VERSIONS[key]}
    selected = {}
    for row in rows:
        name = row.get("name")
        if not isinstance(name, str):
            raise ValueError("Missing transcript identifier")
        stem = name.partition(".")[0]
        if stem not in expected:
            continue
        if name != expected[stem] or name in selected:
            raise ValueError(f"Duplicate or unexpected version for {stem}")
        numeric = ("txStart", "txEnd", "cdsStart", "cdsEnd", "exonCount")
        strings = ("chrom", "strand", "name2", "exonStarts", "exonEnds")
        if any(type(row.get(k)) is not int for k in numeric) or any(
            not isinstance(row.get(k), str) for k in strings
        ):
            raise ValueError(f"Malformed genePred fields for {name}")
        blocks = exons(row)
        _, _, start, end = QUERIES[key]
        if row["txEnd"] <= start or row["txStart"] >= end:
            raise ValueError(f"Model outside the lookup for {name}")
        if key == "comp50" and not (start <= row["txStart"] < row["txEnd"] <= end):
            raise ValueError("Reassess coverage of the PolyA window")
        selected[name] = blocks
    if set(selected) != set(VERSIONS[key]):
        raise ValueError(f"Missing selected isoform in {key}")
    return selected


def describe(name: str, blocks: list[tuple[int, int]]) -> dict:
    # UCSC blocks are half-open, in ascending genomic order. Both selected models are minus strand.
    return {
        "transcript": name,
        "exons": len(blocks),
        "spliced_length": sum(end - start for start, end in blocks),
        "five_prime_base_1based": blocks[-1][1],
        "three_prime_base_1based": blocks[0][0] + 1,
    }


def run(directory: Path, *, apply: bool = False) -> dict:
    tracks, sources = {}, {}
    for key in QUERIES:
        tracks[key], sources[key] = read_track(directory / f"{key}.json", key)
    check_polya(tracks["polya50"], tracks["control50"])
    old = models(tracks["comp31"], "comp31")
    current = models(tracks["comp50"], "comp50")
    comparisons = []
    for first in VERSIONS["comp31"]:
        stem = first.partition(".")[0]
        second = next(name for name in current if name.partition(".")[0] == stem)
        before, after = old[first], current[second]
        left, right = describe(first, before), describe(second, after)
        comparisons.append(
            {
                "release_31": left,
                "release_50": right,
                "same_exon_intervals": before == after,
                "only_three_prime_exon_boundary_changed": (
                    before[0][0] != after[0][0] and before[0][1] == after[0][1] and before[1:] == after[1:]
                ),
                "spliced_length_change": right["spliced_length"] - left["spliced_length"],
            }
        )
    result = {
        "source": "UCSC hg38 GENCODE Comprehensive and PolyA",
        "assemblies": {"31": "GRCh38.p12", "50": "GRCh38.p14"},
        "gene": "TSPAN6",
        "strand": "-",
        "chrom": "chrX",
        "comparisons": comparisons,
        "polya_v50": {
            "window_0based_half_open": list(WINDOW),
            "rows_returned": len(tracks["polya50"]),
            "control_labels": [row["name2"] for row in tracks["control50"]],
            "transcript_attribution": "unresolved",
        },
        "sources": sources,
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
