"""Compare human MIR-1 5p catalogue boundaries for #118, 2026-12-29 UTC.

Use the private #117 human GFF and two miRBase human GFF3 downloads.
Report release-specific metadata only. Never assign or repair an Alias.
"""

import argparse
import hashlib
import json
import re
from pathlib import Path

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc import verify_mirgenedb as pilot
from scripts.adhoc.pilot_io import save_once
from scripts.adhoc.verify_bprna_length import check_private

DIRECTORY = REPO_ROOT / ".temp/mir1-118"
LOCUS = "Hsa-Mir-1-P1"
HAIRPIN = "MI0000437"
CANDIDATE = "MIMAT0060794"
SHARED = "MIMAT0000416"
DIGESTS = {
    "hsa.gff": pilot.DIGESTS["hsa.gff"],
    "v22.gff3": "d02c0b4e9a401e66240418a572a10732b103dd64acfd10f59df171bcbbd40f59",
    "v23.gff3": "45b2aa4f8306dc6b86831f652acb166567efe9e59c599d1b6f009f15d3424d07",
}


def mirbase(text: str, release: str) -> dict[str, tuple[int, int]]:
    """Select by parent accession, not by product name or shared 3p ID."""
    lines = text.splitlines()
    date, assembly, name_3p = {
        "22": ("2018-3-5", "NCBI_Assembly:GCA_000001405.15", "hsa-miR-1-3p"),
        "23.1": ("2026-9-16", "NCBI_Assembly:NCBI_Assembly:GCA_000001405.15", "hsa-miR-1-2-3p"),
    }[release]
    if lines[:7] != [
        "##gff-version 3",
        f"##date {date}",
        "#",
        "# Chromosomal coordinates of Homo sapiens microRNAs",
        f"# microRNAs:               miRBase v{release}",
        "# genome-build-id:         GRCh38",
        f"# genome-build-accession:  {assembly}",
    ]:
        raise ValueError("Check the miRBase release and assembly")
    names = {HAIRPIN: "hsa-mir-1-2", SHARED: name_3p}
    if release == "23.1":
        names[CANDIDATE] = "hsa-miR-1-2-5p"
    selected = {}
    for line in lines:
        if line.startswith("#"):
            continue
        chrom, source, kind, lo, hi, score, strand, phase, fields = line.split("\t")
        if HAIRPIN not in fields and CANDIDATE not in fields:
            continue
        pairs = [field.split("=", 1) for field in fields.split(";")]
        attrs = dict(pairs)
        identifier = attrs.get("ID")
        primary = identifier == HAIRPIN
        expected = {"ID", "Alias", "Name"} if primary else {"ID", "Alias", "Name", "Derives_from"}
        if (
            len(pairs) != len(attrs)
            or set(attrs) != expected
            or identifier not in names
            or attrs["Name"] != names[identifier]
            or attrs["Alias"] != identifier
            or (not primary and attrs["Derives_from"] != HAIRPIN)
            or (chrom, source, strand, score, phase) != ("chr18", ".", "-", ".", ".")
            or kind != ("miRNA_primary_transcript" if primary else "miRNA")
            or identifier in selected
            or not all(re.fullmatch(r"[1-9][0-9]*", value) for value in (lo, hi))
            or int(lo) > int(hi)
        ):
            raise ValueError("Check the miRBase locus, parent, strand and boundaries")
        selected[identifier] = (int(lo), int(hi))
    if selected.keys() != names.keys():
        raise ValueError("Missing or unexpected miRBase annotation")
    left, right = selected[HAIRPIN]
    low, high = selected[SHARED]
    if not left <= low <= high <= right:
        raise ValueError("Check 3p placement in the hairpin")
    if CANDIDATE in selected:
        start, end = selected[CANDIDATE]
        if not high < start <= end <= right:
            raise ValueError("Check minus-strand 5p placement in the hairpin")
    return selected


def compare(human: str, older: str, newer: str) -> dict:
    rows = pilot.selected_rows(human, "hsa")
    for name, features in rows.items():
        pilot.check_locus(name, features)
    star = rows[LOCUS]["5p*"]
    old = mirbase(older, "22")
    new = mirbase(newer, "23.1")
    start, end = new[CANDIDATE]
    if old[HAIRPIN] != new[HAIRPIN] or old[SHARED] != new[SHARED]:
        raise ValueError("Reassess changes to the parent or its 3p product")
    for arm, accession in (("3p", SHARED), ("5p*", CANDIDATE)):
        feature = rows[LOCUS][arm]
        left, right = new[accession]
        if max(left, feature.start) > min(right, feature.end):
            raise ValueError(f"Disjoint {arm} intervals across catalogues")
    # On chr18 minus the high genomic coordinate is the biological 5' end.
    return {
        "locus": LOCUS,
        "hairpin": HAIRPIN,
        "mirgenedb_release": "3.0",
        "mirgenedb_5p_role": "star",
        "mirgenedb_5p_alias": star.alias,
        "mirbase_candidate": CANDIDATE,
        "mirbase_5p_role": "mature",
        "candidate_under_hairpin": {"22": CANDIDATE in old, "23.1": CANDIDATE in new},
        "mirgenedb_length_nt": star.end - star.start + 1,
        "mirbase_23_1_length_nt": end - start + 1,
        "mirgenedb_3prime_extension_nt": start - star.start,
        "same_5prime_boundary": end == star.end,
        "same_3prime_boundary": start == star.start,
        "same_product_interval": (start, end) == (star.start, star.end),
        "transfer_alias": False,
        "scope": "annotation coordinates only",
    }


def run(original: Path, directory: Path, *, apply: bool = False) -> dict:
    for folder in (original, directory):
        workspace = folder.parent
        if workspace.resolve(strict=True) != workspace.absolute():
            raise ValueError("Expected a private workspace without redirection")
        if workspace.stat().st_mode & 0o022:
            raise ValueError("Expected a workspace writable only by its owner")
        check_private(folder, directory=True)
    texts = {}
    for filename, digest in DIGESTS.items():
        parent = original if filename == "hsa.gff" else directory
        path = parent / filename
        check_private(path)
        data = path.read_bytes()
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError(f"Unexpected SHA-256 for {filename}")
        texts[filename] = data.decode("ascii")
    result = compare(texts["hsa.gff"], texts["v22.gff3"], texts["v23.gff3"])
    result["sha256"] = DIGESTS.copy()
    if apply:
        output = directory / "assessment.json"
        check_private(output)
        payload = json.dumps(result, indent=2, sort_keys=True) + "\n"
        save_once(output, payload.encode())
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--apply", action="store_true", help="save a private comparison once")
    args = parser.parse_args()
    print(json.dumps(run(pilot.PILOT, DIRECTORY, apply=args.apply), indent=2, sort_keys=True))
