"""Screen three pinned wwPDB deposits for #432, 2027-01-02 UTC.

Read private mmCIF files and print only motif positions and comparisons of
deposited segments. This does not test binding, assign isoforms or save examples.
"""

import argparse
from pathlib import Path
from typing import NamedTuple

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc.partner_crystal import expect
from scripts.adhoc.partner_sources import snapshots
from scripts.adhoc.verify_atlas_loop import rows
from scripts.adhoc.verify_catalogue_sources import read_cif

DIRECTORY = REPO_ROOT / ".temp/partner432"
DIGESTS = {
    "6dnh-v1-2.cif.gz": "9b5fd3e3eb9f3ac37cd4a118f1d8f8afc4b160875947050a84449dcc4d3df745",
    "8e3i-v1-1.cif.gz": "b0bd100e9eeb81f6dd36d801a1f7853bfe8c64bcac5bce107b6dced9c60582a1",
    "3mdi-v1-2.cif.gz": "1440d15a516daba08ddb56a13a1ba21bbebd35f86ad5938af6712bf527f2cf00",
}


class Polymer(NamedTuple):
    # Each polymer entity and its struct_ref row share the same ID in these three entries.
    entity: str
    labels: str
    authors: str
    accession: str
    isoform: str
    first: int
    last: int
    db_first: int


def cfim_polymers(pdb: str) -> list[Polymer]:
    """Both CFIm25 deposits use a self-reference for RNA and two O43809 chains."""
    return [
        Polymer("1", "AB", "AB", "O43809", "?", 1, 227, 1),
        Polymer("2", "C", "C", pdb, "?", 1, 6, 1),
    ]


# For the RNA, the reference is local to the deposit. A negative start is valid.
CANDIDATES = {
    "6DNH": ("29208711", [
        Polymer("1", "A", "A", "Q10570", "?", 1, 1443, 1),
        Polymer("2", "B", "B", "Q9C0J8", "?", 16, 587, 1),
        Polymer("3", "C", "C", "O95639", "O95639-2", 2, 245, 1),
        Polymer("4", "D", "E", "6DNH", "?", 1, 17, -6),
    ]),
    "8E3I": ("36130077", [
        Polymer("1", "A", "A", "Q10570", "?", 1, 1443, 1),
        Polymer("4", "D", "B", "Q9C0J8", "?", 1, 572, 1),
        Polymer("2", "B", "C", "O95639", "O95639-2", 2, 245, 1),
        Polymer("3", "C", "E", "8E3I", "?", 1, 11, 0),
    ]),
    "3MDI": ("20479262", cfim_polymers("3MDI")),
}


def screen(cif: dict, pdb: str) -> tuple[dict, dict]:
    """Extract one-based motif starts and compare proteins only over aligned spans."""
    return screen_polymers(cif, pdb, *CANDIDATES[pdb])


def screen_polymers(cif: dict, pdb: str, pmid: str, polymers: list[Polymer]) -> tuple[dict, dict]:
    """Also used by the paired CFIm25 verification, outside the three-candidate screen."""
    expect(cif, "entry", "id", [(pdb,)])
    expect(cif, "citation", "id pdbx_database_id_PubMed", [("primary", pmid)])
    refs, spans, types, labels = [], [], [], set()
    for p in polymers:
        rna = p.accession == pdb
        refs.append((p.entity, "PDB" if rna else "UNP", p.accession, p.isoform, p.entity))
        types.append((p.entity, "polyribonucleotide" if rna else "polypeptide(L)", ",".join(p.authors)))
        for label, author in zip(p.labels, p.authors, strict=True):
            labels.add((p.entity, label, author))
            spans.append((p.entity, pdb, author, str(p.first), str(p.last), p.accession,
                          str(p.db_first), str(p.db_first + p.last - p.first)))
    expect(cif, "struct_ref", "id db_name pdbx_db_accession pdbx_db_isoform entity_id", refs)
    expect(cif, "struct_ref_seq", "ref_id pdbx_PDB_id_code pdbx_strand_id seq_align_beg seq_align_end "
           "pdbx_db_accession db_align_beg db_align_end", spans)
    expect(cif, "entity_poly", "entity_id type pdbx_strand_id", types)
    ids = {p.entity for p in polymers}
    atoms = rows(cif, "atom_site", "label_entity_id label_asym_id auth_asym_id")
    if {item for item in atoms if item[0] in ids} != labels:
        raise ValueError("Recheck polymer chain identifiers")

    sequences = {}
    for key, raw, canonical in rows(cif, "entity_poly", "entity_id pdbx_seq_one_letter_code "
                                    "pdbx_seq_one_letter_code_can"):
        sequences[key] = "".join(raw.split())
        if sequences[key] != "".join(canonical.split()):
            raise ValueError("Recheck deposited and canonical monomers")
    proteins, starts = {}, {}
    for p in polymers:
        sequence = sequences[p.entity]
        if len(sequence) != p.last:
            raise ValueError("Recheck polymer extent")
        if p.accession == pdb:
            for motif in ("AAUAAA", "AUUAAA", "UGUA"):
                starts[motif] = [i + 1 for i in range(len(sequence)) if sequence.startswith(motif, i)]
        else:
            key = p.accession, p.isoform, p.db_first, p.db_first + p.last - p.first
            proteins[key] = sequence[p.first - 1:p.last]
    return starts, proteins


def run(directory: Path) -> dict:
    inputs = snapshots(directory, DIGESTS)
    starts, segments = {}, {}
    for name, data in inputs.items():
        pdb = name[:4].upper()
        starts[pdb], segments[pdb] = screen(read_cif(data), pdb)
    left, right = segments["6DNH"], segments["8E3I"]
    if len(left) != 3 or left.keys() != right.keys():
        raise ValueError("Recheck shared reference spans")
    matches = {}
    for key, segment in left.items():
        accession, isoform, _, _ = key
        matches[isoform if isoform != "?" else accession] = segment == right[key]
    return {"motif_starts": starts, "identical_aligned_segments": matches}


def main(argv: list[str] | None = None) -> None:
    argparse.ArgumentParser(description=__doc__, allow_abbrev=False).parse_args(argv)
    print(run(DIRECTORY))


if __name__ == "__main__":
    main()
