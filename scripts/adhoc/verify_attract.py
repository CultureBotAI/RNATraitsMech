"""Check a single ATtRACT citation for #106, 2026-12-28 UTC.

Read a private archive and RNAcompete report. Emit only identifiers, counts,
scope and input digests. The study cross-reference is reviewed in ATTRACT.md.
"""

import argparse
import hashlib
import io
import json
import math
import re
from html.parser import HTMLParser
from pathlib import Path
from zipfile import ZipFile

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc.pilot_io import save_once

PILOT = REPO_ROOT / ".temp/attract106"
ARCHIVE = "ATtRACT.zip"
EXPERIMENT = "RNCMPT00168"
REPORT = f"{EXPERIMENT}_report.html"
DIGESTS = {
    ARCHIVE: "adf73651e8e4d75c0fea86a5fb10926c93b7b04628d065789c1196b9ee0a3a76",
    REPORT: "cb0cf9131bc645949984a1b7312522b53012bd5d8dc59abcc0f410137940036d",
}
MATRIX = "M159_0.6"
PMID = "23846655"
GENE = "ENSG00000078328"
HEADER = [
    "Gene_name", "Gene_id", "Mutated", "Organism", "Motif", "Len", "Experiment_description",
    "Database", "Pubmed", "Experiment_description", "Family", "Matrix_id", "Score",
]


def check_table(table: str) -> int:
    """Select by matrix and independently check the human RBFOX1 study key."""
    rows = iter(table.splitlines())
    if next(rows, "").split("\t") != HEADER:
        raise ValueError("Unexpected ATtRACT header")
    motifs = set()
    for row in rows:
        fields = row.split("\t")
        if len(fields) != len(HEADER):
            raise ValueError("Unexpected ATtRACT row width")
        # Columns 7 and 10 have the same heading. A dict would drop the description.
        name, gene, mutant, species, motif, width, description, db, pmid, assay, domain, matrix, _ = fields
        # An alternate ID, database or second PMID must not hide a competing attribution.
        same_protein = gene == GENE or (name, species) == ("RBFOX1", "Homo_sapiens")
        if matrix != MATRIX and not (same_protein and PMID in re.findall(r"[0-9]+", pmid)):
            continue
        if (
            (name, gene, mutant, species) != ("RBFOX1", GENE, "no", "Homo_sapiens")
            or (description, db, pmid, assay, domain) != ("RNAcompete", "C", PMID, "RNAcompete", "RRM")
            or matrix != MATRIX
            or width != "7"
            or len(motif) != 7
            or motif in motifs
        ):
            raise ValueError("Recheck ATtRACT matrix attribution or motif rows")
        motifs.add(motif)
    if len(motifs) != 4:
        raise ValueError("Expected four distinct motif rows for this matrix")
    return len(motifs)


def check_matrix(pwm: str) -> None:
    """Check the selected entry's identity and dimensions without interpreting its weights."""
    lines = pwm.splitlines()
    headers = [i for i, line in enumerate(lines) if line.split()[:1] == [f">{MATRIX}"]]
    if len(headers) != 1 or lines[headers[0]] != f">{MATRIX}\t7":
        raise ValueError("Missing, repeated or unexpected matrix header")
    start = headers[0] + 1
    end = next((i for i in range(start, len(lines)) if lines[i].startswith(">")), len(lines))
    if end - start != 7:
        raise ValueError("Expected seven matrix positions")
    for line in lines[start:end]:
        weights = line.split("\t")
        if len(weights) != 4 or not all(math.isfinite(float(w)) for w in weights):
            raise ValueError("Expected four finite values per position")


class ReportLabels(HTMLParser):
    """Read the title and main heading, rejecting duplicate or incomplete labels."""

    def __init__(self):
        super().__init__()
        self.labels: dict[str, str] = {}
        self.active: str | None = None

    def handle_starttag(self, tag, attrs):
        if tag in {"title", "h1"}:
            if self.active or tag in self.labels:
                raise ValueError("Ambiguous RNAcompete report label")
            self.labels[tag] = ""
            self.active = tag

    def handle_data(self, data):
        if self.active:
            self.labels[self.active] += data

    def handle_endtag(self, tag):
        if tag in {"title", "h1"}:
            if self.active != tag:
                raise ValueError("Unexpected end of RNAcompete report label")
            self.active = None


def check_report(html: str) -> None:
    """Check the authors' experiment label for this snapshot only."""
    parser = ReportLabels()
    parser.feed(html)
    parser.close()
    label = f"{EXPERIMENT} / RBFOX1 (Species:Hs)"
    expected = {"title": label, "h1": f"RNAcompete results for {label}"}
    if parser.active or parser.labels != expected:
        raise ValueError("Recheck the RNAcompete experiment, protein and species")


def run(directory: Path, *, apply: bool = False) -> dict:
    inputs = {}
    for name, expected in DIGESTS.items():
        data = (directory / name).read_bytes()
        if hashlib.sha256(data).hexdigest() != expected:
            raise ValueError(f"Unexpected SHA-256 for {name}")
        inputs[name] = data
    check_report(inputs[REPORT].decode())
    with ZipFile(io.BytesIO(inputs[ARCHIVE])) as archive:
        if sorted(archive.namelist()) != ["ATtRACT_db.txt", "README.txt", "pwm.txt"]:
            raise ValueError("Unexpected ATtRACT archive members")
        count = check_table(archive.read("ATtRACT_db.txt").decode())
        check_matrix(archive.read("pwm.txt").decode())

    result = {
        "attract_matrix": MATRIX,
        "motif_rows": count,
        "gene": GENE,
        "organism": "Homo sapiens",
        "protein": "RBFOX1",
        "assay": "RNAcompete",
        "primary_pmids": [PMID],
        "experiment_checked_by_study_and_protein": EXPERIMENT,
        "evidence_scope": "in vitro preference",
        "transcript_binding": "unresolved",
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
