"""Check one GENCODE 50 transcript and its two polyA metadata rows for #148, 2026-12-29 UTC.

Read the private release README, compressed association table and two UCSC JSON responses.
Report only catalogue overlap and coordinate agreement. Never emit a trait or a functional claim.
"""

import argparse
import gzip
import hashlib
import io
import re
from pathlib import Path

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc.pilot_io import save_once
from scripts.adhoc.verify_gencode import check_control, read_track, read_ucsc, render

PILOT = REPO_ROOT / ".temp/polya148"
TARGET = "ENST00000484859.1"
QUERY = ("wgEncodeGencodeCompV50", "chr1", 141473, 141482)
MODEL_DIGEST = "c00a2b9e03c64417eccb485e09fdeeae280f73765d0d575ccb4d636e2bfd67e6"
TABLE = "gencode.v50.metadata.PolyA_feature.gz"
PINS = {
    "_README.TXT": (
        "2026-12-29T05:32:25Z",
        "ea687e13394011dfa5734e89047513b4b6120ca9d4914c695045a5af605d4ae6",
    ),
    TABLE: ("2026-12-29T05:32:59Z", "8e85b4c42641e969217f5cb92ba668fc101c26c5b8bf4d5f3b8a1d823fbe5199"),
}
# Check the spelling separately in the feature track and in the metadata file.
LABELS = {"polyA_site": "polya_site", "polyA_signal": "polya_signal"}


def exon_blocks(row: dict) -> list[tuple[int, int]]:
    """Require the observed minus-strand chr1 models, in ascending genomic order."""
    if (row.get("chrom"), row.get("strand")) != ("chr1", "-"):
        raise ValueError("Check model chromosome and strand")
    for key in ("exonCount", "txStart", "txEnd"):
        if type(row.get(key)) is not int:
            raise ValueError("Invalid transcript bounds or count")

    def coordinates(field: str) -> list[int]:
        raw = row.get(field)
        if not isinstance(raw, str) or not re.fullmatch(r"(?:[0-9]+,)+", raw):
            raise ValueError("Malformed exon coordinates")
        return [int(value) for value in raw[:-1].split(",")]

    starts, ends = coordinates("exonStarts"), coordinates("exonEnds")
    if len(starts) != row["exonCount"] or len(ends) != len(starts):
        raise ValueError("Check exon count")
    blocks = list(zip(starts, ends, strict=True))
    if (
        starts[0] != row["txStart"]
        or ends[-1] != row["txEnd"]
        or any(a >= b for a, b in blocks)
        or any(a <= previous for a, previous in zip(starts[1:], ends[:-1], strict=True))
        or starts[0] >= QUERY[3]
        or ends[-1] <= QUERY[2]
    ):
        raise ValueError("Check exon boundaries and query overlap")
    return blocks


def select_model(rows: list[dict]) -> list[tuple[int, int]]:
    by_id = {}
    for row in rows:
        name = row.get("name")
        if not isinstance(name, str) or not re.fullmatch(r"ENST[0-9]{11}\.[1-9][0-9]*", name):
            raise ValueError("Require a versioned transcript")
        stem = name.split(".")[0]
        if stem in by_id:
            raise ValueError("Repeated transcript stem")
        by_id[stem] = (name, exon_blocks(row))

    # Test exact 3′ boundary sharing only. Other spans may include the same bases.
    end_models = [(name, blocks) for name, blocks in by_id.values() if blocks[0][0] == QUERY[2]]
    if len(end_models) != 1 or end_models[0][0] != TARGET:
        raise ValueError("Missing, changed or ambiguous terminal model")
    return end_models[0][1]


def check_links(archive: bytes, features: list[dict], blocks: list[tuple[int, int]]) -> list[dict]:
    """Verify both directions of the selected metadata relation across the entire file."""
    check_control(features)
    preceding = sum(end - start for start, end in blocks[1:])
    low, high = blocks[0]
    expected = {}
    for row in features:
        label = row["name2"]
        if label not in LABELS:  # The pseudo feature belongs to the control only.
            continue
        start, end = row["txStart"], row["txEnd"]
        if not low <= start < end <= high:
            raise ValueError("Feature outside the terminal exon")
        # Both metadata intervals are one-based and closed for this example.
        locus = ("chr1", str(start + 1), str(end), "-", LABELS[label])
        interval = (str(preceding + high - end + 1), str(preceding + high - start))
        expected[locus] = (interval, row["name"])

    seen = set()
    with gzip.open(io.BytesIO(archive), "rt", encoding="utf-8") as stream:
        for line in stream:
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 8:
                raise ValueError("Expected eight GENCODE metadata columns")
            transcript = fields[0]
            locus = tuple(fields[3:])
            if locus in expected and transcript != TARGET:
                raise ValueError("Feature linked to another transcript")
            if transcript.partition(".")[0] != TARGET.partition(".")[0]:
                continue
            if transcript != TARGET or locus not in expected or locus in seen:
                raise ValueError("Unexpected or duplicate transcript association")
            if tuple(fields[1:3]) != expected[locus][0]:
                raise ValueError("Transcript coordinates disagree with exon projection")
            seen.add(locus)
    if seen != set(expected):
        raise ValueError("Missing GENCODE feature association")
    return [
        {
            "ucsc_feature": feature_id,
            "type": locus[4],
            "genomic_1based_closed": [int(locus[1]), int(locus[2])],
            "transcript_1based_closed": [int(a) for a in interval],
        }
        for locus, (interval, feature_id) in expected.items()
    ]


def run(directory: Path, *, apply: bool = False) -> dict:
    sources = {}

    def pinned(filename: str) -> bytes:
        retrieved, digest = PINS[filename]
        data = (directory / filename).read_bytes()
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError(f"Check SHA-256 for {filename}")
        sources[filename] = {"downloaded_utc": retrieved, "sha256": digest}
        return data

    pinned("_README.TXT")
    archive = pinned(TABLE)
    features, sources["control50.json"] = read_track(directory / "control50.json", "control50")
    rows, sources["transcripts.json"] = read_ucsc(
        directory / "transcripts.json", "models", QUERY, MODEL_DIGEST
    )
    blocks = select_model(rows)
    result = {
        "reference": "GENCODE human 50, GRCh38.p14, UCSC hg38",
        "chromosome": "chr1",
        "strand": "-",
        "transcript": TARGET,
        "models_in_window": len(rows),
        "exons_genomic_0based_half_open": [[a, b] for a, b in blocks],
        "spliced_bases": sum(b - a for a, b in blocks),
        "features": check_links(archive, features, blocks),
        "attribution": "GENCODE metadata overlap with the annotated transcript end",
        "sequence_match": "unassessed",
        "isoform_specific_cleavage": "unresolved",
        "sources": sources,
    }
    if apply:
        save_once(directory / "assessment.json", render(result).encode())
    return result


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--apply", action="store_true", help="save the private assessment once")
    args = parser.parse_args(argv)
    print(render(run(PILOT, apply=args.apply)), end="")


if __name__ == "__main__":
    main()
