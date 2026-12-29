"""Synthetic MirGeneDB GFF examples and private output checks for #117 and #118, 2026-12-29 UTC."""

import hashlib
import json

import pytest

from scripts.adhoc import verify_mir1_5p as mir1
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


def mirbase_snapshot(release):
    """Synthetic #118 parent and products, with the shared 3p accession on chr20."""
    old = release == "22"
    date = "2018-3-5" if old else "2026-9-16"
    prefix = "NCBI_Assembly:" if old else "NCBI_Assembly:NCBI_Assembly:"
    name = "hsa-miR-1-3p" if old else "hsa-miR-1-2-3p"
    other_id = "MIMAT0000416_1" if old else "MIMAT0000416"
    header = (
        f"##gff-version 3\n##date {date}\n#\n# Chromosomal coordinates of Homo sapiens microRNAs\n"
        f"# microRNAs:               miRBase v{release}\n"
        "# genome-build-id:         GRCh38\n"
        f"# genome-build-accession:  {prefix}GCA_000001405.15\n"
    )
    other = (
        f"chr20\t.\tmiRNA\t150\t180\t.\t+\t.\tID={other_id};Alias=MIMAT0000416;"
        f"Name={name};Derives_from=MI0000651\n"
    )
    parent = (
        "chr18\t.\tmiRNA_primary_transcript\t5\t99\t.\t-\t.\t"
        "ID=MI0000437;Alias=MI0000437;Name=hsa-mir-1-2\n"
    )
    arm3 = (
        "chr18\t.\tmiRNA\t10\t30\t.\t-\t.\tID=MIMAT0000416;Alias=MIMAT0000416;"
        f"Name={name};Derives_from=MI0000437\n"
    )
    arm5 = (
        "chr18\t.\tmiRNA\t71\t90\t.\t-\t.\tID=MIMAT0060794;Alias=MIMAT0060794;"
        "Name=hsa-miR-1-2-5p;Derives_from=MI0000437\n"
    )
    return header + other + arm3 + parent + ("" if old else arm5)


@pytest.mark.parametrize(("interval", "same5", "extension"), [
    ("71\t90", True, 1), ("70\t89", False, 0), ("69\t89", False, -1), ("70\t90", True, 0),
])
def test_mir1_minus_strand_ends(interval, same5, extension):
    newer = mirbase_snapshot("23.1").replace("71\t90", interval)
    result = mir1.compare(snapshot(), mirbase_snapshot("22"), newer)
    assert result["candidate_under_hairpin"] == {"22": False, "23.1": True}
    assert result["mirgenedb_5p_alias"] is None and result["transfer_alias"] is False
    assert result["mirgenedb_5p_role"] == "star" and result["mirbase_5p_role"] == "mature"
    assert result["same_5prime_boundary"] is same5
    assert result["same_3prime_boundary"] == (extension == 0)
    assert result["same_product_interval"] == (same5 and extension == 0)
    assert result["mirgenedb_3prime_extension_nt"] == extension
    assert result["mirgenedb_length_nt"] == 21
    assert result["mirbase_23_1_length_nt"] == 21 - extension - int(not same5)


@pytest.mark.parametrize("release", ["22", "23.1"])
@pytest.mark.parametrize(("old", "new", "reason"), [
    ("GRCh38", "GRCh37", "release and assembly"),
    ("miRBase v", "miRBase v0", "release and assembly"),
    ("##date ", "##date 0", "release and assembly"),
    ("GCA_000001405.15", "GCA_000001405.14", "release and assembly"),
    ("Homo sapiens", "Mus musculus", "release and assembly"),
    ("chr18\t.\tmiRNA\t", "chr20\t.\tmiRNA\t", "miRBase locus"),
    ("10\t30\t.\t-", "10\t30\t.\t+", "miRBase locus"),
    ("miRNA_primary_transcript", "miRNA", "miRBase locus"),
    ("10\t30", "1\t30", "3p placement"),
    ("10\t30", "10\t100", "3p placement"),
    ("3p;Derives_from=MI0000437", "3p;Derives_from=MI0000651", "Missing or unexpected"),
])
def test_mir1_release_and_parent(release, old, new, reason):
    text = mirbase_snapshot(release)
    assert old in text
    with pytest.raises(ValueError, match=reason):
        mir1.mirbase(text.replace(old, new, 1), release)


@pytest.mark.parametrize(("old", "new", "reason"), [
    ("71\t90\t.\t-", "71\t90\t.\t+", "miRBase locus"),
    ("71\t90", "71\t100", "5p placement"), ("71\t90", "30\t90", "5p placement"),
    ("71\t90", "90\t71", "miRBase locus"), ("71\t90", "07\t90", "miRBase locus"),
    ("hsa-miR-1-2-5p", "hsa-miR-1-2-3p", "miRBase locus"),
    ("Alias=MIMAT0060794", "Alias=MIMAT0000416", "miRBase locus"),
    ("ID=MIMAT0060794", "ID=MIMAT0060794;ID=MIMAT0060794", "miRBase locus"),
    ("5p;Derives_from=MI0000437", "5p;Derives_from=MI0000651", "miRBase locus"),
])
def test_mir1_candidate_context(old, new, reason):
    text = mirbase_snapshot("23.1")
    assert text.count(old) == 1
    with pytest.raises(ValueError, match=reason):
        mir1.mirbase(text.replace(old, new), "23.1")


@pytest.mark.parametrize(("old", "new"), [("10\t30", "10\t31"), ("5\t99", "6\t99")])
def test_mir1_release_drift(old, new):
    with pytest.raises(ValueError, match="Reassess changes"):
        mir1.compare(snapshot(), mirbase_snapshot("22"), mirbase_snapshot("23.1").replace(old, new))


@pytest.mark.parametrize(("old", "new", "arm"), [
    ("71\t90", "31\t69", "5p"), ("71\t90", "91\t99", "5p"), ("10\t30", "31\t50", "3p"),
])
def test_mir1_disjoint_products(old, new, arm):
    older = mirbase_snapshot("22").replace(old, new)
    newer = mirbase_snapshot("23.1").replace(old, new)
    with pytest.raises(ValueError, match=f"Disjoint {arm}"):
        mir1.compare(snapshot(), older, newer)


def test_mir1_single_shared_base_is_overlap():
    text = mirbase_snapshot("23.1")
    assert text.count("71\t90") == 1
    newer = text.replace("71\t90", "31\t70")
    result = mir1.compare(snapshot(), mirbase_snapshot("22"), newer)
    assert result["mirbase_23_1_length_nt"] == 40
    assert result["mirgenedb_3prime_extension_nt"] == -39
    assert not result["same_5prime_boundary"]


def test_mir1_requires_distinct_release_annotations():
    older, newer = mirbase_snapshot("22"), mirbase_snapshot("23.1")
    arm = newer.splitlines(keepends=True)[-1]
    with pytest.raises(ValueError, match="miRBase locus"):
        mir1.mirbase(older + arm, "22")
    with pytest.raises(ValueError, match="miRBase locus"):
        mir1.mirbase(newer + arm, "23.1")
    with pytest.raises(ValueError, match="Missing or unexpected"):
        mir1.mirbase(newer.removesuffix(arm), "23.1")
    with pytest.raises(ValueError, match="arm and precursor accessions"):
        mir1.compare(snapshot().replace("P1_5p*", "P1_5p*;Alias=MIMAT0060794"), older, newer)


@pytest.fixture
def mir1_inputs(tmp_path, monkeypatch):
    original, current = tmp_path / "117", tmp_path / "118"
    original.mkdir(mode=0o700)
    current.mkdir(mode=0o700)
    paths = {
        original / "hsa.gff": snapshot(),
        current / "v22.gff3": mirbase_snapshot("22"),
        current / "v23.gff3": mirbase_snapshot("23.1"),
    }
    for path, data in paths.items():
        path.write_text(data)
        path.chmod(0o600)
        monkeypatch.setitem(mir1.DIGESTS, path.name, hashlib.sha256(data.encode()).hexdigest())
    return original, current, paths


@pytest.mark.parametrize("path", ["117", "118", "117/hsa.gff", "118/v22.gff3", "118/assessment.json"])
@pytest.mark.parametrize("redirect", [False, True])
def test_mir1_refuses_nonprivate_paths(tmp_path, mir1_inputs, path, redirect):
    original, current, _ = mir1_inputs
    mir1.run(original, current, apply=True)
    target = tmp_path / path
    if redirect:
        saved = target.rename(tmp_path / "saved")
        target.symlink_to(saved, target_is_directory=saved.is_dir())
    else:
        target.chmod(0o755 if target.is_dir() else 0o644)
    before = target.lstat()
    with pytest.raises(ValueError, match="Expected a private"):
        mir1.run(original, current, apply=True)
    assert target.lstat().st_mode == before.st_mode and target.lstat().st_ino == before.st_ino


def test_mir1_redirected_workspace(tmp_path, mir1_inputs):
    original, current, _ = mir1_inputs
    workspace = tmp_path / "redirected"
    workspace.symlink_to(tmp_path, target_is_directory=True)
    with pytest.raises(ValueError, match="without redirection"):
        mir1.run(original, workspace / current.name, apply=True)
    assert not (current / "assessment.json").exists()


def test_mir1_redirected_ancestor(tmp_path, mir1_inputs):
    original, current, _ = mir1_inputs
    real = tmp_path / "real"
    redirected = tmp_path / "link"
    real.mkdir(mode=0o700)
    redirected.symlink_to(real, target_is_directory=True)
    workspace = real / "work"
    workspace.mkdir(mode=0o700)
    current.rename(workspace / current.name)
    with pytest.raises(ValueError, match="without redirection"):
        mir1.run(original, redirected / "work" / current.name, apply=True)
    assert not (workspace / current.name / "assessment.json").exists()


@pytest.mark.parametrize("mode", [0o720, 0o702])
def test_mir1_writable_workspace(tmp_path, mir1_inputs, mode):
    original, current, _ = mir1_inputs
    workspace = tmp_path / "work"
    workspace.mkdir(mode=0o700)
    target = current.rename(workspace / current.name)
    workspace.chmod(mode)
    with pytest.raises(ValueError, match="writable only by its owner"):
        mir1.run(original, target, apply=True)
    assert not (target / "assessment.json").exists()


def test_mir1_private_assessment(mir1_inputs):
    original, current, paths = mir1_inputs
    report = current / "assessment.json"
    result = mir1.run(original, current)
    assert not report.exists()
    assert mir1.run(original, current, apply=True) == result
    assert json.loads(report.read_text()) == result and report.stat().st_mode & 0o777 == 0o600
    inode = report.stat().st_ino
    mir1.run(original, current, apply=True)
    assert report.stat().st_ino == inode
    for path, data in paths.items():
        path.write_text(data + "\n")
        with pytest.raises(ValueError, match="SHA-256"):
            mir1.run(original, current, apply=True)
        path.write_text(data)
    report.write_text("preserve")
    with pytest.raises(ValueError, match="conflicting observation"):
        mir1.run(original, current, apply=True)
    assert report.read_text() == "preserve"
