"""Synthetic controls for one RMDB release and the paper mismatch, #80, 2026-12-27."""

import hashlib
import json

import pytest

from scripts.adhoc import verify_rmdb_attribution as attribution
from scripts.adhoc import verify_rmdb_measurement as pilot


def rdat():
    # Fictional sequence, assay values and errors with the target coordinate layout.
    sequence = "U" * 78 + "GGAA" + "C" * 158
    structure = "." * 77 + "(....)" + "." * 157
    rows = [
        "RDAT_VERSION\t0.34",
        "NAME\tP4P6 domain of Tetrahymena",
        f"SEQUENCE\t{sequence}",
        f"STRUCTURE\t{structure}",
        "OFFSET\t71",
        "COMMENT\tsynthetic loop",
        "COMMENT\tsecond observation",
        "ANNOTATION\ttemperature:synthetic\tnormalization:synthetic",
        "SEQPOS\t" + "\t".join(f"{base}{i}" for i, base in enumerate(sequence[:220], start=72)),
    ]
    for i, modifier in enumerate(("DMS", "CMCT", "1M7"), start=1):
        rows.append(f"ANNOTATION_DATA:{i}    \tmodifier:{modifier}")
        rows.append(f"REACTIVITY:{i}\t" + "\t".join(f"{i}.{k:03d}" for k in range(220)))
        rows.append(f"REACTIVITY_ERROR:{i}\t" + "\t".join(f"0.{i}{k:03d}" for k in range(220)))
    return "\n".join(rows)


def test_measurements_use_sequence_offset_and_matching_error_row():
    result = pilot.assay(rdat().replace("3.078", "0.0000", 1))
    assert result["modifier"] == "1M7"
    values = result["measurements"]
    assert [item["seqpos"] for item in values] == ["G150", "G151", "A152", "A153"]
    assert [item["construct_position"] for item in values] == [79, 80, 81, 82]
    assert [(item["reactivity"], item["reported_error"]) for item in values] == [
        ("0.0000", "0.3078"),
        ("3.079", "0.3079"),
        ("3.080", "0.3080"),
        ("3.081", "0.3081"),
    ]
    assert result["comments"] == ["synthetic loop", "second observation"]


@pytest.mark.parametrize(
    ("old", "new"),
    [
        ("RDAT_VERSION\t0.34", "RDAT_VERSION\t2"),
        ("OFFSET\t71", "OFFSET\t70"),
        ("COMMENT\tsynthetic loop", "\tvalue"),
        ("COMMENT\tsynthetic loop", "   \tvalue"),
        ("COMMENT\tsynthetic loop", "COMMENT\t "),
        ("COMMENT\tsynthetic loop", "COMMENT\tfirst\tsecond"),
        ("G151", "A151"),
        ("G151\t", ""),
        ("G151", "G150"),
        ("(....)", "......"),
        ("modifier:1M7", "modifier:DMS"),
        ("3.078\t", ""),
        ("0.3081\t", ""),
        ("3.078", "NaN"),
        ("0.3081", "-0.1"),
        ("REACTIVITY:3", "REACTIVITY:2"),
        ("REACTIVITY_ERROR:3", "REACTIVITY_ERROR:4"),
    ],
)
def test_reject_inconsistent_rows(old, new):
    with pytest.raises(ValueError):
        pilot.assay(rdat().replace(old, new, 1))


TABLE = b"""<table-wrap id="Ta"><table><tbody>
<tr><td>TRP4P6_C72_0000</td><td>GAAA/C7.2</td></tr>
<tr><td>TRP4P6_R1J_0000</td><td>GAAA/C7.2</td></tr>
</tbody></table></table-wrap>"""


def test_recheck_if_table_changes():
    with pytest.raises(ValueError, match="Reassess"):
        pilot.paper_conflict(TABLE.replace(b"GAAA/C7.2", b"GGAA/R1", 1))


def test_missing_deposit_comments():
    stripped = "\n".join(line for line in rdat().splitlines() if not line.startswith("COMMENT"))
    with pytest.raises(ValueError, match="Missing deposit comments"):
        pilot.assay(stripped)


def test_inline_table_text_is_preserved():
    marked = TABLE.replace(b"GAAA/C7.2", b"<italic>GAAA</italic>/C7.2")
    assert pilot.paper_conflict(marked) == pilot.paper_conflict(TABLE)


@pytest.mark.parametrize("suffix", [b"<italic>A</italic>", b"<italic/>tail"])
def test_distinct_inline_text_or_tail_changes_attribution(suffix):
    left = TABLE.replace(b"GAAA/C7.2", b"GAAA/C7.2 " + suffix, 1)
    different = left.replace(b"GAAA/C7.2</td>", b"GAAA/C7.2 <italic>B</italic></td>")
    with pytest.raises(ValueError, match="Reassess"):
        pilot.paper_conflict(different)


@pytest.mark.parametrize(
    ("old", "new"),
    [
        (b"TRP4P6_R1J_0000", b"absent"),
        (b"TRP4P6_C72_0000", b"absent"),
        (b"TRP4P6_C72_0000", b" TRP4P6_R1J_0000 "),
        (b"TRP4P6_R1J_0000", b" "),
        (b"GAAA/C7.2", b""),
        (b"<td>GAAA/C7.2</td>", b""),
        (b"</tbody>", b""),
    ],
)
def test_bad_article_rows(old, new):
    with pytest.raises(ValueError):
        pilot.paper_conflict(TABLE.replace(old, new, 1))


def test_missing_table_body():
    with pytest.raises(ValueError):
        pilot.paper_conflict(TABLE.replace(b"<tbody>", b"").replace(b"</tbody>", b""))


@pytest.fixture
def staged(tmp_path, monkeypatch):
    for name, data in ((pilot.RDAT, rdat().encode()), (pilot.TABLE, TABLE)):
        (tmp_path / name).write_bytes(data)
        monkeypatch.setitem(pilot.DIGESTS, name, hashlib.sha256(data).hexdigest())
    control = {"wwpdb": {"polymer_length": 159}, "interior": "GAAA", "observation_key": "structure"}
    monkeypatch.setattr(pilot.atlas, "observation", lambda _: control)
    return control


def test_private_repeat_and_conflict(tmp_path, staged):
    path = tmp_path / "measurement.json"
    summary = pilot.run(tmp_path, tmp_path)
    assert not path.exists()
    assert "deposit" not in summary
    assert "synthetic loop" not in json.dumps(summary)
    assert summary["citation"]["identity"] == "unresolved"
    assert summary["rejected_name_join"] == "structure"
    assert pilot.run(tmp_path, tmp_path, apply=True) == summary
    original = path.read_bytes()
    deposit = json.loads(original)["deposit"]
    assert deposit["interior"] == "GGAA"
    assert deposit["comments"] == ["synthetic loop", "second observation"]
    assert deposit["catalogue_url"].endswith("/_entries/TRP4P6_R1J_0000.md")
    assert path.stat().st_mode & 0o077 == 0
    pilot.run(tmp_path, tmp_path, apply=True)
    assert path.read_bytes() == original
    path.write_text("preserve")
    with pytest.raises(ValueError, match="conflicting"):
        pilot.run(tmp_path, tmp_path, apply=True)
    assert path.read_text() == "preserve"


@pytest.mark.parametrize("name", [pilot.RDAT, pilot.TABLE])
def test_fail_before_write_on_changed_or_missing_source(tmp_path, staged, name):
    path = tmp_path / name
    path.write_bytes(path.read_bytes() + b"\n")
    with pytest.raises(ValueError, match="Changed input"):
        pilot.run(tmp_path, tmp_path, apply=True)
    path.unlink()
    with pytest.raises(FileNotFoundError):
        pilot.run(tmp_path, tmp_path, apply=True)
    assert not (tmp_path / "measurement.json").exists()


def test_no_join_even_if_loop_matches(tmp_path, staged):
    staged["interior"] = "GGAA"
    with pytest.raises(ValueError, match="2R8S"):
        pilot.run(tmp_path, tmp_path, apply=True)
    assert not (tmp_path / "measurement.json").exists()


@pytest.fixture
def comparison(tmp_path, monkeypatch):
    data = rdat().replace("GGAA", "GAAA").replace("G151", "A151").encode()
    path = tmp_path / "TRP4P6_C72_0000.rdat"
    path.write_bytes(data)
    monkeypatch.setattr(attribution, "C72_SHA256", hashlib.sha256(data).hexdigest())
    return path


def test_different_deposits_keep_duplicate_paper_label_unresolved(tmp_path, staged, comparison):
    assert attribution.compare(tmp_path, tmp_path) == {
        "loops_at_150_153": {"TRP4P6_R1J_0000": "GGAA", "TRP4P6_C72_0000": "GAAA"},
        "citation": {
            "pmid": "29806027", "table": "Ta",
            "same_description_as": "TRP4P6_C72_0000", "identity": "unresolved",
        },
    }
    assert not (tmp_path / "measurement.json").exists()


def test_reject_swapped_or_missing_comparison(tmp_path, staged, comparison):
    comparison.write_bytes((tmp_path / pilot.RDAT).read_bytes())
    with pytest.raises(ValueError, match="Changed C72"):
        attribution.compare(tmp_path, tmp_path)
    comparison.unlink()
    with pytest.raises(FileNotFoundError):
        attribution.compare(tmp_path, tmp_path)


def test_reassess_if_revised_deposit_has_same_loop(tmp_path, staged, comparison, monkeypatch):
    data = rdat().encode()
    comparison.write_bytes(data)
    monkeypatch.setattr(attribution, "C72_SHA256", hashlib.sha256(data).hexdigest())
    with pytest.raises(ValueError, match="Reassess"):
        attribution.compare(tmp_path, tmp_path)
