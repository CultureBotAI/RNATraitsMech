"""Replay five pinned RNA–protein studies for #359, #362 and #368, 2026-12-31 UTC.

Read private sources and saved assessments under .temp. Report only the
number of independent observations. The individual checks own chain mapping,
construct differences, copies, conformers and source-specific evidence.
"""

import argparse
import json
import re
from pathlib import Path

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc import (
    verify_nova2_example,
    verify_pabpc1_example,
    verify_partner_example,
    verify_pum1_example,
    verify_u1a_example,
)
from scripts.adhoc.partner_sources import snapshots
from scripts.adhoc.verify_partner_example import encoded
from scripts.adhoc.verify_sam_ii_family import check_file, check_workspace
from scripts.adhoc.verify_uniprot_example import unique_keys

DIRECTORY = REPO_ROOT / ".temp"
# Keep the checker, assessment format, PDB revision and study identifiers together.
# The 2ERR checker includes its RNAcompete negative control.
STUDIES = {
    "partner226": (
        verify_partner_example, 1, "1.4",
        ("16362037", "10.1038/sj.emboj.7600918", "2ERR", "UniProtKB:Q9NWB1"),
    ),
    "partner328": (
        verify_pabpc1_example, 2, "2.0",
        ("10499800", "10.1016/s0092-8674(00)81517-2", "1CVJ", "UniProtKB:P11940"),
    ),
    "partner359": (
        verify_u1a_example, 1, "1.4",
        ("7984237", "10.1038/372432a0", "1URN", "UniProtKB:P09012"),
    ),
    "partner362": (
        verify_nova2_example, 1, "1.4",
        ("10676814", "10.1016/s0092-8674(00)80668-6", "1EC6", "UniProtKB:Q9UNW9"),
    ),
    "partner368": (
        verify_pum1_example, 1, "1.3",
        ("12202039", "10.1016/s0092-8674(02)00873-5", "1M8Y", "UniProtKB:Q14671"),
    ),
}

# Only domains overlapping the assayed segment of each reference belong here.
DOMAINS = {
    "UniProtKB:Q9NWB1": [("RRM", 117, 193)],
    "UniProtKB:P11940": [("RRM 1", 11, 89), ("RRM 2", 99, 175)],
    "UniProtKB:P09012": [("RRM 1", 10, 89)],
    "UniProtKB:Q9UNW9": [("KH 3", 406, 473)],
    "UniProtKB:Q14671": [("PUM-HD", 828, 1168)],
}


def check_features(folder: Path, example: dict) -> None:
    """Recheck UniProtKB annotations for the aligned span against the pinned source."""
    accession = example["protein_reference"]["accession"]
    identifier = accession.removeprefix("UniProtKB:")
    filename = identifier + ".json"
    inputs = snapshots(folder, {filename: example["source_sha256"][filename]})
    entry = json.loads(inputs[filename], object_pairs_hook=unique_keys)
    if entry["primaryAccession"] != identifier:
        raise ValueError("Wrong UniProtKB entry for domain comparison")
    span = example["assayed_protein"]["reference_span"]
    first, last = span
    observed = []
    for feature in entry["features"]:
        if feature["type"] != "Domain":
            continue
        location = feature["location"]
        start, end = location["start"], location["end"]
        if start["modifier"] != "EXACT" or end["modifier"] != "EXACT":
            raise ValueError("Reassess uncertain UniProtKB domain coordinates")
        left, right = start["value"], end["value"]
        width([left, right])
        if right > example["protein_reference"]["length"]:
            raise ValueError("Domain exceeds the protein reference")
        if left <= last and right >= first:
            observed.append((feature["description"], left, right))
    if sorted(observed) != sorted(DOMAINS[accession]):
        raise ValueError("Reassess domains overlapping the aligned protein segment")
    if accession == "UniProtKB:Q14671":
        features = verify_pum1_example.check_repeats(entry, span)
        saved = example["protein_reference"].get("features")
        if encoded({"features": saved}) != encoded({"features": features}):
            raise ValueError("PUM1 domain and repeat evidence differs from the pinned reference")


def positive(value) -> bool:
    return type(value) is int and value > 0


def width(span: list[int]) -> int:
    if (not isinstance(span, list) or len(span) != 2 or not all(map(positive, span))
            or span[0] > span[1]):
        raise ValueError("Invalid one-based inclusive span")
    return span[1] - span[0] + 1


def identity(example: dict) -> tuple[str, str, str, str]:
    """Check the common fields without imposing one deposit's chain layout on the others."""
    study, ref = example["study"], example["protein_reference"]
    rna, protein = example["rna"], example["assayed_protein"]
    if (example["coordinates"] != "one-based inclusive" or not study["method"]
            or not ref["release"] or not positive(ref["entry_version"])
            or not positive(ref["sequence_version"]) or not positive(ref["length"])):
        raise ValueError("Check study, reference versions and coordinate convention")
    if rna["taxon"] is not None or rna["transcript"] is not None or protein["assayed_isoform"] is not None:
        raise ValueError("Reassess previously unresolved RNA or protein qualifiers")
    width(rna["label_span"])
    length = width(protein["reference_span"])
    changes = protein.get("differences", [])
    if (width(protein["label_span"]) != length or protein["reference_span"][1] > ref["length"]
            or not positive(protein["matched_residues"]) or not isinstance(changes, list)
            or protein["matched_residues"] + len(changes) != length):
        raise ValueError("Check aligned span and identity count")
    sources = example["source_sha256"]
    digests = (rna["sequence_sha256"], protein["segment_sha256"], ref["sequence_sha256"])
    if len(sources) < 3 or any(not re.fullmatch("[0-9a-f]{64}", d) for d in (*digests, *sources.values())):
        raise ValueError("Check sequence and source digests")
    return study["pmid"], study["doi"].casefold(), study["pdb"], ref["accession"]


def run(directory: Path) -> int:
    observed, expected, examples = [], [], []
    for name, (checker, version, revision, key) in STUDIES.items():
        folder = directory / name
        check_workspace(folder)
        saved = folder / "assessment.json"
        check_file(saved)
        result = checker.run(folder, apply=False)
        if saved.read_bytes() != encoded(result):
            raise ValueError(f"Saved assessment differs from fresh replay for {name}")
        if (type(result["format_version"]) is not int or result["format_version"] != version
                or result["example"]["study"]["revision"] != revision):
            raise ValueError(f"Reassess format or revision for {name}")
        if name == "partner226" and result["negative_control"]["pair_supported"] is not False:
            raise ValueError("RNAcompete preference cannot support a specific RNA partner")
        observed.append(identity(result["example"]))
        examples.append((folder, result["example"]))
        expected.append(key)
    # Each identifier must be distinct for this pilot, even when the other three differ.
    if any(len(set(column)) != len(observed) for column in zip(*observed, strict=True)):
        raise ValueError("Repeated study, structure or protein accession")
    if observed != expected:
        raise ValueError("Replayed study does not match its pinned identity")
    for folder, example in examples:
        check_features(folder, example)
    return len(observed)


def main(argv: list[str] | None = None) -> None:
    argparse.ArgumentParser(description=__doc__, allow_abbrev=False).parse_args(argv)
    count = run(DIRECTORY)
    print(f"Verified {count} independent private RNA–protein observations.")


if __name__ == "__main__":
    main()
