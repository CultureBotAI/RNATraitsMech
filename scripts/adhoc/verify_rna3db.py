"""Check RNA3DB cluster membership against PDB chain and citation metadata for #135, 2026-12-29 UTC.

Read three pinned private artifacts. Report identifier and citation counts only.
No sequence comparisons, structure alignment, trait records or evidence assignments.
"""

import argparse
import gzip
import hashlib
import io
import json
import tarfile
from pathlib import Path
from typing import NamedTuple

from Bio.PDB.MMCIF2Dict import MMCIF2Dict

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc.pilot_io import save_once
from scripts.adhoc.verify_atlas_loop import rows

PILOT = REPO_ROOT / ".temp/rna3db135"
BUNDLE = "rna3db-jsons.tar.gz"
MEMBER = "rna3db-jsons/cluster.json"
RELEASE = "2026-01-05-full-release"
SNAPSHOT = "2026-01-05"
COMPONENT = "component_4"
REPRESENTATIVE = "2r8s_R"
DIGESTS = {
    BUNDLE: "820ba611042ef3e4ec1de7d00e739eefcbf1f78df1452252cc002e369babae8b",
    "1hr2-v1-3.cif.gz": "744b1050e96fc3ed68ee57907373f9dd1953a8b7979e8bf19474cb2c60b748b7",
    "2r8s-v1-3.cif.gz": "5f18eceb2260479df1b8335ae8a490c7ccffc5c5e9f23c44561d266d0729f56d",
}


class Reference(NamedTuple):
    first_release: str
    revision_date: str
    chains: dict[str, str]  # author ID to label ID, RNA entity 1 only
    pmid: str
    doi: str


REFERENCES = {
    "1HR2": Reference(
        "2001-04-12", "2023-08-09", {"A": "A", "B": "B"}, "11286889", "10.1016/s0969-2126(01)00579-2"
    ),
    "2R8S": Reference("2007-12-04", "2024-10-30", {"R": "A"}, "18162543", "10.1073/pnas.0709082105"),
}


def unique_keys(pairs: list[tuple]) -> dict:
    result = dict(pairs)
    if len(pairs) != len(result):
        raise ValueError("Repeated RNA3DB JSON key")
    return result


def read_clusters(data: bytes) -> dict:
    """Read the pinned metadata member in memory. Never unpack archive paths to disk."""
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as archive:
        matches = [item for item in archive if item.name == MEMBER]
        if len(matches) != 1 or not matches[0].isfile():
            raise ValueError("Expected one regular cluster.json")
        with archive.extractfile(matches[0]) as stream:
            return json.load(stream, object_pairs_hook=unique_keys)


def require_object(value: object) -> dict:
    if not isinstance(value, dict):
        raise ValueError("Expected an RNA3DB JSON object")
    return value


def check_members(components: dict) -> dict[str, str]:
    """A representative is already a member. Check each selected chain has one home."""
    expected = {
        f"{pdb.lower()}_{author}": pdb for pdb, ref in REFERENCES.items() for author in ref.chains
    }
    selected = require_object(require_object(components).get(COMPONENT))
    members = require_object(selected.get(REPRESENTATIVE))
    if set(members) != set(expected) or REPRESENTATIVE not in members:
        raise ValueError("Recheck the pinned representative and its three member keys")
    for component, clusters in components.items():
        for key, group in require_object(clusters).items():
            if (component, key) == (COMPONENT, REPRESENTATIVE):
                continue
            if key in expected or expected.keys() & require_object(group).keys():
                raise ValueError("A selected chain also appears in a different cluster")
    for chain, pdb in expected.items():
        if require_object(members[chain]).get("release_date") != REFERENCES[pdb].first_release:
            raise ValueError("Unexpected initial PDB release date")
    return expected


def check_entry(pdb: str, cif: dict) -> tuple[str, str]:
    ref = REFERENCES[pdb]
    history = rows(
        cif, "pdbx_audit_revision_history", "data_content_type major_revision minor_revision revision_date"
    )
    revisions = [(major, minor, date) for kind, major, minor, date in history if kind == "Structure model"]
    if (
        cif["_entry.id"] != [pdb]
        or not revisions
        or revisions[0] != ("1", "0", ref.first_release)
        or revisions[-1] != ("1", "3", ref.revision_date)
    ):
        raise ValueError(f"Check {pdb} identity and release history")
    if revisions[-1][2] > SNAPSHOT:
        raise ValueError(f"{pdb} revision postdates the RNA3DB snapshot")

    polymers = rows(cif, "entity_poly", "entity_id type pdbx_strand_id")
    rna = [(entity, chains) for entity, kind, chains in polymers if kind == "polyribonucleotide"]
    if len(rna) != 1 or rna[0][0] != "1" or sorted(rna[0][1].split(",")) != sorted(ref.chains):
        raise ValueError(f"Unexpected {pdb} RNA entity or author chains")
    identifiers = rows(cif, "atom_site", "label_entity_id auth_asym_id label_asym_id")
    if {(author, label) for entity, author, label in identifiers if entity == "1"} != set(ref.chains.items()):
        raise ValueError(f"Check {pdb} author and label chain mapping")

    citations = rows(cif, "citation", "id pdbx_database_id_PubMed pdbx_database_id_DOI")
    primary = [(pmid, doi.lower()) for key, pmid, doi in citations if key == "primary"]
    if primary != [(ref.pmid, ref.doi)]:
        raise ValueError(f"Expected one matching {pdb} primary citation")
    return primary[0]


def run(directory: Path, *, apply: bool = False) -> dict:
    inputs = {}
    for filename, digest in DIGESTS.items():
        data = (directory / filename).read_bytes()
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError(f"Check SHA-256 for {filename}")
        inputs[filename] = data

    members = check_members(read_clusters(inputs[BUNDLE]))
    entries = sorted(set(members.values()))
    citations = set()
    for pdb in entries:
        raw = gzip.decompress(inputs[f"{pdb.lower()}-v1-3.cif.gz"])
        cif = MMCIF2Dict(io.StringIO(raw.decode("utf-8")))
        citations.add(check_entry(pdb, cif))

    result = {
        "release": RELEASE,
        "pdb_snapshot": SNAPSHOT,
        "rfam_release_per_release_notes": "15.0",
        "component": COMPONENT,
        "representative": REPRESENTATIVE,
        "member_chains": len(members),
        "distinct_pdb_entries": len(entries),
        "distinct_primary_citations": len(citations),
        "experimental_independence": "not assessed",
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
