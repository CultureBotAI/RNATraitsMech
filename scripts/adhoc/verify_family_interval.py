"""Check the human SRP example in #51 against five local files, 2026-12-27 UTC.

Read pinned Rfam, ENA and RNAcentral records. Print a metadata-only comparison.
Only --apply saves the private report. Never create a trait or a locus mapping.
"""

import argparse
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path

from Bio import SeqIO

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc.pilot_io import save_once

PILOT = REPO_ROOT / ".temp/family51"
FAMILY = "RF00017-15.2.fa.gz"
CLANS = "Rfam-15.2.clanin"
SOURCE = "X01037.1.embl"
MAPPING = "srpdb-28.0.tsv"
SEQUENCES = "srpdb-28.0.fasta.gz"
DIGESTS = {
    FAMILY: "0e6ff9800ad2d842d45bb0ffa91c38db59439db3955cb6deaab4a79c7e034a71",
    CLANS: "be8b6615f39498640eeda1c2436f45d1651216110dcb5714a74722ae8fdff11f",
    SOURCE: "758cf3669f7dcf5c1141d522e5727deb3666769de2c94183ba26af692dfe5556",
    MAPPING: "7bd553d5dfdb8bb78c581da51190a309226dbaaeab9cf651993a85001afbe51b",
    SEQUENCES: "7c6bded81aacd1978cb9bc491b2fd75d46eef4c88558762bcf9f74394934f922",
}
ACCESSION = "X01037.1"
URS = "URS00000478B7"
TAXON = "9606"
EXPERT = "Homo.sapi._X01037"
# The RF00017 name was checked manually. Rfam.clanin lists family names.
FAMILY_NAME = "Metazoa_SRP"


def pinned_files(directory: Path) -> dict[str, bytes]:
    files = {}
    for name, digest in DIGESTS.items():
        data = (directory / name).read_bytes()
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError(f"SHA-256 mismatch for {name}")
        files[name] = data
    return files


def bases(record) -> str:
    # Only compare unambiguous strings in the stored orientation.
    value = str(record.seq).upper().replace("T", "U")
    if not value or set(value) - set("ACGU"):
        raise ValueError("missing or ambiguous content")
    return value


def fasta_record(data: bytes, identifier: str):
    stream = io.StringIO(gzip.decompress(data).decode("utf-8"))
    hits = [record for record in SeqIO.parse(stream, "fasta") if record.id == identifier]
    if len(hits) != 1:
        raise ValueError(f"expected exactly one FASTA entry for {identifier}")
    return hits[0]


def source_bases(data: bytes) -> str:
    record = SeqIO.read(io.StringIO(data.decode("utf-8")), "embl")
    if record.id != ACCESSION or len(record) != 303:
        raise ValueError("expected ENA X01037.1 with 303 residues")
    sources = [f for f in record.features if f.type == "source"]
    if len(sources) != 1:
        raise ValueError("expected exactly one source feature")
    source = sources[0]
    taxa = [x for x in source.qualifiers.get("db_xref", []) if x.startswith("taxon:")]
    if taxa != [f"taxon:{TAXON}"] or list(source.location) != list(range(len(record))):
        raise ValueError("expected full-length ENA source with taxon 9606")
    return bases(record)


def unique_span(container: str, part: str) -> tuple[int, int]:
    """Return the sole exact span in one-based inclusive coordinates, including overlapping hits."""
    start = container.find(part)
    if start < 0 or container.find(part, start + 1) >= 0:
        raise ValueError("missing or ambiguous sequence placement")
    return start + 1, start + len(part)


def compare_with_digests(files: dict[str, bytes]) -> tuple[dict, dict[str, str]]:
    """Return the original report and separate digests of the three verified base strings."""
    native = source_bases(files[SOURCE])
    clans = csv.reader(io.StringIO(files[CLANS].decode()), delimiter="\t")
    if [row[0] for row in clans if FAMILY_NAME in row[1:]] != ["CL00003"]:
        raise ValueError("unexpected or ambiguous SRP clan")

    # The accession, version and oriented interval together identify this hit.
    member = fasta_record(files[FAMILY], f"{ACCESSION}/5-292")
    first, last = map(int, member.id.split("/")[1].split("-"))
    interval = bases(member)
    if interval != native[first - 1:last]:
        raise ValueError("Rfam interval differs from ENA at one-based inclusive positions 5..292")

    rows = csv.reader(io.StringIO(files[MAPPING].decode()), delimiter="\t")
    links = [row for row in rows if len(row) >= 3 and row[1:3] == ["SRPDB", EXPERT]]
    if len(links) != 1 or len(links[0]) != 6 or links[0][:4] != [URS, "SRPDB", EXPERT, TAXON]:
        raise ValueError("expected one SRPDB mapping to the human URS and taxon")
    rna_type, gene = links[0][4:]
    human = fasta_record(files[SEQUENCES], f"{URS}_{TAXON}")
    name = human.description.removeprefix(human.id).strip()
    if not name:
        raise ValueError("missing species-specific RNAcentral description")
    central = bases(human)
    # The expert ID lacks a version. Verify the complete entry against the selected ENA
    # version and independently check that the family hit has the same coordinates.
    begin, end = unique_span(native, central)
    left, right = unique_span(central, interval)
    if (begin, end) != (5, 303) or (begin + left - 1, begin + right - 1) != (first, last):
        raise ValueError("unexpected RNAcentral boundaries or inconsistent coordinate projection")
    report = {
        "rfam": {
            "release": "15.2", "family": "RF00017", "clan": "CL00003", "member": member.id,
            "coordinates": "one-based inclusive", "start": first, "end": last,
            "strand": "+", "length": len(interval),
        },
        "ena": {"accession": ACCESSION, "length": len(native), "taxon": TAXON},
        "rnacentral": {
            "release": "28.0", "urs": URS, "taxon": TAXON, "species_id": human.id,
            "srpdb_accession": EXPERT, "length": len(central), "rna_type_field": rna_type,
            "gene_name_field": gene, "fasta_description": name,
        },
        "placement": {
            "coordinates": "one-based inclusive", "orientation": "as deposited",
            "rnacentral_on_ena": [begin, end], "rfam_on_rnacentral": [left, right],
            "same_extent": interval == central, "uncovered_3prime": len(central) - right,
        },
        "type_resolution": "unresolved",
        "sha256": DIGESTS.copy(),
    }
    sequences = {SOURCE: native, SEQUENCES: central, FAMILY: interval}
    return report, {name: hashlib.sha256(seq.encode("ascii")).hexdigest() for name, seq in sequences.items()}


def compare(files: dict[str, bytes]) -> dict:
    report, _ = compare_with_digests(files)
    return report


def run(directory: Path, *, apply: bool = False) -> str:
    result = compare(pinned_files(directory))
    payload = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if apply:
        save_once(directory / "comparison.json", payload.encode())
    return payload


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--apply", action="store_true", help="save the private comparison once")
    args = parser.parse_args()
    try:
        print(run(PILOT, apply=args.apply), end="")
    except (OSError, EOFError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
