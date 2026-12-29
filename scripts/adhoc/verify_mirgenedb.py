"""Check MirGeneDB 3.0 MIR-1 feature identities for #117, 2026-12-28 UTC.

Read two private GFF snapshots and report counts and provenance only.
This is a check of four catalogue loci, with no sequence or trait import.
"""

import argparse
import hashlib
import json
import re
from pathlib import Path
from typing import NamedTuple

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc.pilot_io import save_once

PILOT = REPO_ROOT / ".temp/mirgene117"
DIGESTS = {
    "hsa.gff": "ac63d3d39f14ae5de0cf1ceaa66fe8c80b7235ae93fb00fad19da36012b1ea62",
    "mmu.gff": "2a8b09ad296d989e7a9da39f4a19a707297e07ed2d800ccc361d725531e1d204",
}
BUILDS = {"hsa": "hg38", "mmu": "mm10"}


class Locus(NamedTuple):
    chromosome: str
    strand: str
    precursor: str
    star: str | None
    mature: str


# Cross-checked with the selected MirGeneDB and miRBase entries in MIRGENEDB.md.
LOCI = {
    "Hsa-Mir-1-P1": Locus("chr18", "-", "MI0000437", None, "MIMAT0000416"),
    "Hsa-Mir-1-P3": Locus("chr20", "+", "MI0000651", "MIMAT0031892", "MIMAT0000416"),
    "Mmu-Mir-1-P1": Locus("chr18", "-", "MI0000652", "MIMAT0017047", "MIMAT0000123"),
    "Mmu-Mir-1-P3": Locus("chr2", "+", "MI0000139", "MIMAT0016979", "MIMAT0000123"),
}
ALIASES = {value for locus in LOCI.values() for value in (locus.precursor, locus.star, locus.mature) if value}
ATTRIBUTES = re.compile(r"ID=([^;]+)_(pre|[35]p\*?)(?:;Alias=(MI(?:MAT)?[0-9]{7}))?")


class Feature(NamedTuple):
    start: int
    end: int
    alias: str | None


def selected_rows(text: str, species: str) -> dict[str, dict[str, Feature]]:
    """Read the exact provider dialect. Use the locus and suffix, never row order or Alias."""
    lines = text.splitlines()
    if lines[:3] != [
        "##gff-version 3",
        "# microRNAs:    MirGeneDB v3.0",
        f"# genome-build-id:  {BUILDS[species]}",
    ]:
        raise ValueError("Unexpected GFF release or assembly")
    prefix = species.capitalize() + "-"
    selected = {name: {} for name in LOCI if name.startswith(prefix)}
    for line in lines[3:]:
        chrom, source, kind, left, right, score, strand, phase, attributes = line.split("\t")
        match = ATTRIBUTES.fullmatch(attributes)
        if not match or not match[1].startswith(prefix):
            raise ValueError("Unexpected GFF identifier or species")
        name, suffix, alias = match.groups()
        if name not in selected:
            if alias in ALIASES:
                raise ValueError("Selected accession assigned to an unexpected locus")
            continue
        locus = LOCI[name]
        expected_kind = "pre_miRNA" if suffix == "pre" else "miRNA"
        if (
            (chrom, strand, kind) != (locus.chromosome, locus.strand, expected_kind)
            or (source, score, phase) != (".", ".", ".")
            or suffix in selected[name]
            or not all(re.fullmatch(r"[1-9][0-9]*", field) for field in (left, right))
            or int(left) > int(right)
        ):
            raise ValueError("Recheck feature identity, uniqueness or genomic coordinates")
        selected[name][suffix] = Feature(int(left), int(right), alias)
    return selected


def check_locus(name: str, rows: dict[str, Feature]) -> None:
    """Verify both arms within this particular precursor on its annotated strand."""
    if set(rows) != {"pre", "5p*", "3p"}:
        raise ValueError("Missing or unexpected precursor, star or mature annotation")
    pre, star, mature = rows["pre"], rows["5p*"], rows["3p"]
    locus = LOCI[name]
    if (pre.alias, star.alias, mature.alias) != (locus.precursor, locus.star, locus.mature):
        raise ValueError("Recheck arm and precursor accessions")
    low, high = (star, mature) if locus.strand == "+" else (mature, star)
    if not (pre.start == low.start <= low.end < high.start <= high.end == pre.end):
        raise ValueError("Check strand, arm order and precursor boundaries")


def summarize(text: str, species: str) -> dict:
    selected = selected_rows(text, species)
    for name, rows in selected.items():
        check_locus(name, rows)
    precursors = {rows["pre"].alias for rows in selected.values()}
    products = {rows["3p"].alias for rows in selected.values()}
    if (len(selected), len(precursors), len(products)) != (2, 2, 1):
        raise ValueError("Reassess the many-to-one relationship")
    return {
        "assembly": BUILDS[species],
        "loci": len(selected),
        "precursor_accessions": len(precursors),
        "distinct_mature_3p_accessions": len(products),
        "star_5p_annotations": len(selected),
        "star_5p_without_alias": sum(rows["5p*"].alias is None for rows in selected.values()),
    }


def run(directory: Path, *, apply: bool = False) -> dict:
    summaries = {}
    for species in BUILDS:
        filename = f"{species}.gff"
        data = (directory / filename).read_bytes()
        if hashlib.sha256(data).hexdigest() != DIGESTS[filename]:
            raise ValueError(f"Unexpected SHA-256 for {filename}")
        summaries[species] = summarize(data.decode("ascii"), species)
    result = {
        "source": "MirGeneDB 3.0",
        "selection": "MIR-1 P1 and P3 only",
        "species": summaries,
        "unique_locus_from_mature_accession": False,
        "evidence": "catalogue annotations only",
        "sha256": DIGESTS.copy(),
    }
    if apply:
        payload = json.dumps(result, indent=2, sort_keys=True) + "\n"
        save_once(directory / "assessment.json", payload.encode())
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--apply", action="store_true", help="save the private assessment once")
    args = parser.parse_args()
    print(json.dumps(run(PILOT, apply=args.apply), indent=2, sort_keys=True))
