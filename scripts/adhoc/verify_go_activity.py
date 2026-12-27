"""Verify #63 from a GO basic OBO, an abstract and one Results paragraph, 2026-12-27.

Read pinned local inputs. Print the scoped assessment and only save with --apply.
The observations are manual readings, never inferred from a family or a term.
"""

import argparse
import hashlib
import json
from dataclasses import asdict, dataclass
from pathlib import Path

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc.pilot_io import save_once

PILOT = REPO_ROOT / ".temp/go63"
ABSTRACT = REPO_ROOT / "references_cache/PMID_6197186.md"
DIGESTS = {
    "go-basic.obo": "b08d45b268b8c24ccb2513dbbbc7d4df9f6521c099b413f79eb31e06e0fa3bcc",
    ABSTRACT.name: "c1747d5846748cf388fa56e43922532cc4972de2e9c2f4fc64be7bd2b458b311",
    "PMC1074746-sites.xml": "d97fa552a16ec6f0a6baca4d6a625cc344e6766ee6a192e51cd1df6d0b52af97",
}
VERSION = "releases/2026-07-26"
LABEL = "ribonuclease P activity"
# One witness path in this exact release. Other is_a parents are allowed.
LINEAGE = (
    "GO:0004526", "GO:0004549", "GO:0140101", "GO:0140098",
    "GO:0140640", "GO:0003824", "GO:0003674",
)


def check_lineage(obo: str) -> None:
    """Read only the seven relevant Term stanzas in this pinned OBO 1.2 file."""
    header, *blocks = obo.split("\n\n")
    if f"data-version: {VERSION}" not in header.splitlines():
        raise ValueError("Unexpected GO data-version")
    seen = set()
    for block in blocks:
        if not block.startswith("[Term]\n"):
            continue
        lines = block.splitlines()
        if len(lines) < 2 or not lines[1].startswith("id: "):
            raise ValueError("Missing primary id tag in GO Term stanza")
        term = lines[1].removeprefix("id: ")
        if term not in LINEAGE:
            continue
        if term in seen or "namespace: molecular_function" not in lines or "is_obsolete: true" in lines:
            raise ValueError(f"Duplicate, out-of-scope or obsolete term {term}")
        seen.add(term)
        if term == LINEAGE[0] and f"name: {LABEL}" not in lines:
            raise ValueError("Unexpected activity label")
        if term == LINEAGE[-1]:
            if "name: molecular_function" not in lines:
                raise ValueError("Unexpected root label")
            continue
        parent = LINEAGE[LINEAGE.index(term) + 1]
        if not any(line.split()[:2] == ["is_a:", parent] for line in lines):
            raise ValueError(f"Missing is_a edge from {term} to {parent}")
    if seen != set(LINEAGE):
        raise ValueError(f"Missing active primary GO IDs {sorted(set(LINEAGE) - seen)}")


@dataclass(frozen=True)
class Assay:
    pmid: str
    component: str
    substrate: str
    context: str


# Positive RNA-alone observations only. None means cleavage was reported
# without positions in the selected passage. The site set is construct-specific.
RNA_CLEAVAGE = {
    Assay("6197186", "E. coli M1 RNA", "pre-tRNA", "permissive"): None,
    Assay("6197186", "B. subtilis P-RNA", "pre-tRNA", "permissive"): None,
    Assay("15817565", "E. coli M1 RNA", "pGln U/A", "Fig. 2A"): (-1, 1, 2),
}


def assess(assay: Assay) -> str:
    """Classify support for RNA alone in this pilot. A miss is not a negative experiment."""
    if assay not in RNA_CLEAVAGE:
        return "unsupported"
    positions = RNA_CLEAVAGE[assay]
    if positions is None:
        return "cleavage only"
    return "canonical cut observed" if 1 in positions else "no canonical cut reported"


def verify(directory: Path, abstract: Path) -> dict:
    for name, expected in DIGESTS.items():
        path = abstract if name == ABSTRACT.name else directory / name
        data = path.read_bytes()
        if hashlib.sha256(data).hexdigest() != expected:
            raise ValueError(f"Changed source {name}")
        if name == "go-basic.obo":
            check_lineage(data.decode("utf-8"))
    controls = (
        Assay("6197186", "protein alone", "pre-tRNA", "permissive"),
        Assay("6197186", "E. coli M1 RNA", "pre-tRNA", "both subunits required"),
        Assay("6197186", "E. coli M1 RNA", "4.5S precursor", "alternative substrate"),
        Assay("6197186", "Rfam member", "pre-tRNA", "permissive"),
    )
    if any(assess(control) != "unsupported" for control in controls):
        raise ValueError("An unsupported RNA-alone attribution passed")
    return {
        "candidate": LINEAGE[0], "label": LABEL, "is_a_path": LINEAGE, "data_version": VERSION,
        "sha256": DIGESTS,
        "observations": [
            {**asdict(assay), "positions": positions, "support": assess(assay)}
            for assay, positions in RNA_CLEAVAGE.items()
        ],
        "unsupported_rna_alone_claims": [asdict(control) for control in controls],
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--apply", action="store_true", help="save one private assessment")
    args = parser.parse_args()
    result = json.dumps(verify(PILOT, ABSTRACT), sort_keys=True, indent=2) + "\n"
    if args.apply:
        save_once(PILOT / "assessment.json", result.encode())
    print(result, end="")


if __name__ == "__main__":
    main()
