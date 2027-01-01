"""Verify private source files for RNA–protein studies, #359, #362, #368, #373 and #377, 2027-01-01 UTC.

Read the pinned bytes from one owner-controlled directory. Return the verified
inputs and, where recorded, the release from the matching UniProt response.
"""

import hashlib
import xml.etree.ElementTree as ET
from pathlib import Path

from scripts.adhoc.verify_sam_ii_family import check_file, check_workspace


def snapshots(directory: Path, digests: dict[str, str]) -> dict[str, bytes]:
    check_workspace(directory)
    inputs = {}
    for name, expected in digests.items():
        path = directory / name
        check_file(path)
        inputs[name] = path.read_bytes()
        if hashlib.sha256(inputs[name]).hexdigest() != expected:
            raise ValueError(f"Check SHA-256 of {name}")
    return inputs


def release(path: Path, body: bytes, header_digest: str, combined_digest: str) -> str:
    check_file(path)
    block = path.read_bytes()
    if hashlib.sha256(block).hexdigest() != header_digest:
        raise ValueError("Recheck the UniProtKB header block")
    lines = [line for line in block.splitlines(keepends=True)
             if line.partition(b":")[0].lower() == b"x-uniprot-release"]
    if len(lines) != 1 or hashlib.sha256(lines[0] + body).hexdigest() != combined_digest:
        raise ValueError("Recheck UniProtKB release header and response")
    return lines[0].partition(b":")[2].strip().decode("ascii")


def primary_abstract(data: bytes, pmid: str, doi: str, title: str) -> str:
    """Return the abstract only after the two PubMed identifiers and title agree."""
    papers = ET.fromstring(data).findall("PubmedArticle")
    if len(papers) != 1 or papers[0].findtext("MedlineCitation/PMID") != pmid:
        raise ValueError("Expected the primary PMID")
    ids = papers[0].findall("PubmedData/ArticleIdList/ArticleId")
    for kind, value in (("doi", doi), ("pubmed", pmid)):
        if [i.text for i in ids if i.get("IdType") == kind] != [value]:
            raise ValueError("Recheck the primary article identifiers")
    article = papers[0].find("MedlineCitation/Article")
    if article is None or article.findtext("ArticleTitle") != title:
        raise ValueError("Recheck the article title")
    abstract = " ".join("".join(node.itertext()) for node in article.findall("Abstract/AbstractText"))
    return abstract


def pumilio_features(entry: dict, span: list[int], length: int, expected: tuple) -> list[dict]:
    """Keep entire reference features overlapping a deposit and their own evidence."""
    observed = []
    for feature in entry["features"]:
        if feature["type"] not in ("Domain", "Repeat"):
            continue
        start, end = (feature["location"][key] for key in ("start", "end"))
        left, right = start["value"], end["value"]
        if (start["modifier"] != "EXACT" or end["modifier"] != "EXACT"
                or type(left) is not int or type(right) is not int or not 1 <= left <= right <= length):
            raise ValueError("Recheck the domain or repeat interval")
        if left <= span[1] and right >= span[0]:
            items = feature.get("evidences", [])
            fields = ("evidenceCode", "source", "id")
            if not isinstance(items, list) or any(
                not isinstance(e, dict) or not all(isinstance(e.get(k), str) and e[k] for k in fields)
                for e in items
            ):
                raise ValueError("Reassess Pumilio feature evidence attribution")
            evidence = tuple(sorted((e["evidenceCode"], e["source"], e["id"]) for e in items))
            observed.append((feature["type"], feature["description"], left, right, evidence))
    observed.sort(key=lambda row: row[2])
    if tuple(observed) != expected:
        raise ValueError("Reassess Pumilio domain, repeats or evidence sources")
    return [{"type": kind, "description": name, "reference_span": [left, right],
             "evidences": [{"evidenceCode": code, "source": source, "id": identifier}
                           for code, source, identifier in evidence]}
            for kind, name, left, right, evidence in observed]


def check_study(entry: dict, pmid: str, doi: str, title: str, position: str, *others: str) -> None:
    """Require the reviewed structure study, including its evidence category."""
    studies = []
    for item in entry["references"]:
        citation = item["citation"]
        ids = citation.get("citationCrossReferences", [])
        if any(r["database"] == "PubMed" and r["id"] == pmid for r in ids):
            studies.append((citation["title"], item["referencePositions"],
                            [r["id"] for r in ids if r["database"] == "DOI"]))
    if studies != [(title, [position, *others], [doi])]:
        raise ValueError("Recheck UniProtKB study")
