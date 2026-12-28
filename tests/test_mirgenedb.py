"""Synthetic MirGeneDB GFF examples and private output checks for #117, 2026-12-28 UTC."""

import hashlib
import json

import pytest

from scripts.adhoc import verify_mirgenedb as pilot


def snapshot(species="hsa"):
    """Use public identifier labels on artificial intervals, without any provider rows."""
    if species == "hsa":
        build, prefix, product = "hg38", "Hsa", "MIMAT0000416"
        p1, star1, p3, star3, chrom = "MI0000437", None, "MI0000651", "MIMAT0031892", "chr20"
    else:
        build, prefix, product = "mm10", "Mmu", "MIMAT0000123"
        p1, star1, p3, star3, chrom = "MI0000652", "MIMAT0017047", "MI0000139", "MIMAT0016979", "chr2"

    def feature(locus, suffix, alias, start, end):
        seq, strand = ("chr18", "-") if locus == "P1" else (chrom, "+")
        kind = "pre_miRNA" if suffix == "pre" else "miRNA"
        attributes = f"ID={prefix}-Mir-1-{locus}_{suffix}"
        if alias:
            attributes += f";Alias={alias}"
        return f"{seq}\t.\t{kind}\t{start}\t{end}\t.\t{strand}\t.\t{attributes}\n"

    return (
        "##gff-version 3\n# microRNAs:    MirGeneDB v3.0\n"
        f"# genome-build-id:  {build}\n"
        + feature("P1", "pre", p1, 10, 90)
        + feature("P3", "3p", product, 150, 180)
        + feature("P1", "3p", product, 10, 30)
        + feature("P3", "pre", p3, 100, 180)
        + feature("P3", "5p*", star3, 100, 125)
        + feature("P1", "5p*", star1, 70, 90)
    )


@pytest.mark.parametrize(("species", "missing"), [("hsa", 1), ("mmu", 0)])
def test_row_order_and_accession_sharing(species, missing):
    result = pilot.summarize(snapshot(species), species)
    assert result == {
        "assembly": "hg38" if species == "hsa" else "mm10",
        "loci": 2,
        "precursor_accessions": 2,
        "distinct_mature_3p_accessions": 1,
        "star_5p_annotations": 2,
        "star_5p_without_alias": missing,
    }


@pytest.mark.parametrize(("old", "new"), [
    ("gff-version 3", "gff-version 2"), ("v3.0", "v2.1"), ("hg38", "mm10"),
    ("ID=Hsa", "ID=Mmu"), ("chr18", "chr20"), ("chr20", "chr18"),
    ("\t-\t", "\t+\t"), ("\t+\t", "\t-\t"), ("pre_miRNA", "miRNA"),
    ("\tmiRNA\t", "\tpre_miRNA\t"), ("_5p*", "_5p"), ("_3p", "_3p*"),
    ("P1_5p*", "P1_3p"), ("P3_3p", "P1_3p"), ("P3_pre", "P1_pre"),
    ("P1_5p*", "P1_5p*;Alias=MIMAT0060794"), (";Alias=MIMAT0031892", ""),
    ("MI0000437", "MI0000651"), ("MI0000437", "MIMAT0000416"),
    ("MIMAT0031892", "MIMAT0000416"), ("MIMAT0000416", "MIMAT0000123"),
    ("MIMAT0000416", "MIMAT0000416;Alias=MIMAT0000416"),
    ("ID=Hsa", "Name=Hsa"), ("\t10\t90\t", "\t0\t90\t"),
    ("\t10\t90\t", "\t11\t90\t"), ("\t10\t30\t", "\t10\t70\t"),
    ("\t70\t90\t", "\t90\t70\t"), ("\t70\t90\t", "\t70\t89\t"),
    ("\t150\t180\t", "\t125\t180\t"), ("\t100\t125\t", "\t99\t125\t"),
    ("\t150\t180\t", "\t150\t181\t"), ("\t10\t90\t", "\t10\t"),
])
def test_reject_mismatched_annotation(old, new):
    source = snapshot()
    assert old in source
    with pytest.raises(ValueError):
        pilot.summarize(source.replace(old, new, 1), "hsa")


@pytest.mark.parametrize("index", range(3, 9))
def test_duplicate_and_missing_rows(index):
    rows = snapshot().splitlines(keepends=True)
    with pytest.raises(ValueError):
        pilot.summarize("".join([*rows, rows[index]]), "hsa")
    del rows[index]
    with pytest.raises(ValueError):
        pilot.summarize("".join(rows), "hsa")


@pytest.mark.parametrize("species", ["hsa", "mmu"])
def test_unrelated_star_without_alias_is_not_an_accession_collision(species):
    extra = f"chr1\t.\tmiRNA\t1\t20\t.\t+\t.\tID={species.capitalize()}-Mir-99999-P9_5p*\n"
    source = snapshot(species)
    assert pilot.summarize(source + extra, species) == pilot.summarize(source, species)


@pytest.mark.parametrize("alias", ["MIMAT0000416", "MIMAT0000123", "MI0000437", "MIMAT0031892"])
def test_reused_alias_outside_selection(alias):
    extra = "chr1\t.\tmiRNA\t1\t20\t.\t+\t.\tID=Hsa-Mir-1-P2_3p;Alias="
    assert pilot.summarize(snapshot() + extra + "MIMAT9999999\n", "hsa")["loci"] == 2
    with pytest.raises(ValueError, match="unexpected locus"):
        pilot.summarize(snapshot() + extra + alias + "\n", "hsa")


@pytest.fixture
def inputs(tmp_path, monkeypatch):
    for species in ("hsa", "mmu"):
        data = snapshot(species).encode()
        name = f"{species}.gff"
        (tmp_path / name).write_bytes(data)
        monkeypatch.setitem(pilot.DIGESTS, name, hashlib.sha256(data).hexdigest())
    return tmp_path


@pytest.mark.parametrize("name", ["hsa.gff", "mmu.gff"])
@pytest.mark.parametrize("missing", [True, False])
def test_fail_before_save(inputs, name, missing):
    path = inputs / name
    if missing:
        path.unlink()
    else:
        path.write_bytes(path.read_bytes() + b"\n")
    with pytest.raises(FileNotFoundError if missing else ValueError):
        pilot.run(inputs, apply=True)
    assert not (inputs / "assessment.json").exists()


def test_private_summary_is_idempotent(inputs):
    output = inputs / "assessment.json"
    summary = pilot.run(inputs)
    assert not output.exists()
    assert summary == {
        "source": "MirGeneDB 3.0",
        "selection": "MIR-1 P1 and P3 only",
        "species": {sp: pilot.summarize(snapshot(sp), sp) for sp in ("hsa", "mmu")},
        "unique_locus_from_mature_accession": False,
        "evidence": "catalogue annotations only",
        "sha256": pilot.DIGESTS,
    }
    assert pilot.run(inputs, apply=True) == summary
    assert output.stat().st_mode & 0o777 == 0o600
    inode = output.stat().st_ino
    assert pilot.run(inputs, apply=True) == summary
    assert output.stat().st_ino == inode
    assert json.loads(output.read_bytes()) == summary
    output.write_bytes(b"previous decision")
    with pytest.raises(ValueError, match="conflicting"):
        pilot.run(inputs, apply=True)
    assert output.read_bytes() == b"previous decision"
