"""RNA record rules, independent of schema validation and source caches."""

import pytest

from rnatraitsmech.records import append_curation_event
from rnatraitsmech.validate import rule_errors

SUPPORT = {"supports": "SUPPORT", "reference": "test:source", "snippet": "Test quote"}
PROPOSED = {"status": "PROPOSED", "description": "A trait", "description_evidence": [SUPPORT]}
REVIEW = {"action": "REVIEW", "curator": "reviewer", "llm_assisted": False,
          "timestamp": "2020-01-01T00:00:00Z"}


@pytest.mark.parametrize(("axis", "prefix"), [
    ("SEQUENCE", "SEQ_"),
    ("STRUCTURE", "STRUCT_"),
    ("SEQUENCE_STRUCTURE", "MIXED_"),
    ("FUNCTION", "FUNC_"),
    ("EVOLUTION", "EVO_"),
])
def test_category_matches_axis_even_in_drafts(axis, prefix):
    record = {"status": "DRAFT", "trait_axis": axis, "trait_category": prefix + "EXAMPLE"}
    assert rule_errors(record) == []
    record["trait_category"] = "STRUCT_EXAMPLE" if axis == "SEQUENCE" else "SEQ_EXAMPLE"
    assert any("trait_category" in e and prefix in e for e in rule_errors(record))


def test_draft_can_scaffold_claims_without_support():
    assert rule_errors({"status": "DRAFT", "description": "", "sequence_features": [{}],
                        "molecular_functions": [{}], "mappings": [{}]}) == []


@pytest.mark.parametrize("status", ["PROPOSED", "REVIEWED"])
def test_description_and_each_claim_need_direct_support(status):
    record = {"status": status, "curation_history": [REVIEW], "description": "  ",
              "evidence": [SUPPORT]}
    fields = ("sequence_features", "molecular_functions", "mappings")
    for field in fields:
        record[field] = [{"evidence": [SUPPORT]}, {"nested": {"evidence": [SUPPORT]}}]
    errors = rule_errors(record)
    assert any(e.startswith("description ") for e in errors)
    assert any("description_evidence" in e for e in errors)
    for field in fields:
        assert any(f"{field}[1].evidence" in e for e in errors)
        record[field][1] = {"evidence": [SUPPORT]}
    record.update(description="A trait", description_evidence=[SUPPORT])
    assert rule_errors(record) == []


@pytest.mark.parametrize("evidence", [
    SUPPORT, [None, 1], [{**SUPPORT, "supports": "REFUTE"}],
    [{**SUPPORT, "reference": " "}, {**SUPPORT, "snippet": "\t"}],
    [{**SUPPORT, "reference": 42}], [{**SUPPORT, "snippet": ["quote"]}],
])
def test_one_item_must_supply_all_support_fields(evidence):
    errors = rule_errors({**PROPOSED, "description_evidence": evidence})
    assert any("description_evidence" in e and "SUPPORT" in e for e in errors)


def test_each_edge_needs_its_own_support_even_in_drafts():
    edge = {"target": "B", "evidence": [{**SUPPORT, "snippet": ""}]}
    record = {"status": "DRAFT", "mechanisms": [
        {"name": "A", "evidence": [SUPPORT], "downstream": [edge]}, {"name": "B"},
    ]}
    assert any("mechanisms[0].downstream[0].evidence" in e for e in rule_errors(record))
    edge["evidence"].append(SUPPORT)
    assert rule_errors(record) == []
    edge["target"] = "A"
    assert any("cannot target itself" in e for e in rule_errors(record))


def test_review_applies_only_to_the_current_revision():
    record = {**PROPOSED, "status": "REVIEWED", "curation_history": [REVIEW]}
    assert rule_errors(record) == []
    append_curation_event(record, action="EDIT", curator="test", description="Edit claim", llm_assisted=True)
    assert record["status"] == "PROPOSED"
    assert rule_errors(record) == []
    record["status"] = "REVIEWED"
    assert any("human REVIEW" in e for e in rule_errors(record))
    edit = record["curation_history"][-1]
    record["curation_history"].append({**REVIEW, "timestamp": edit["timestamp"]})
    record["updated_date"] = edit["timestamp"][:10]
    assert rule_errors(record) == []


@pytest.mark.parametrize("field", ["discussions", "datasets"])
@pytest.mark.parametrize("locator", [
    None, "", "Table S1",
    {"kind": "supplement", "asset_id": "fixture", "version": "v1", "table": 1, "row": 2, "cell": 2},
])
def test_source_locator_is_rejected_by_presence(field, locator):
    ref = {"reference": "test:source"}
    record = {"status": "DRAFT", field: [{"evidence": [ref]}]}
    assert rule_errors(record) == []
    ref["source_locator"] = locator
    assert any(f"{field}[0].evidence[0].source_locator" in e for e in rule_errors(record))


@pytest.mark.parametrize("event", [
    {k: v for k, v in REVIEW.items() if k != "llm_assisted"},
    {**REVIEW, "llm_assisted": None}, {**REVIEW, "llm_assisted": 0},
    {**REVIEW, "llm_assisted": True}, {**REVIEW, "action": "CREATE"},
])
def test_human_review_requires_explicit_false(event):
    record = {**PROPOSED, "status": "REVIEWED", "curation_history": [event]}
    assert any("human REVIEW" in e for e in rule_errors(record))
    record["curation_history"].append(REVIEW)
    assert rule_errors(record) == []


@pytest.mark.parametrize("change", [
    {"curator": "  "}, {"model": "model-id"}, {"timestamp": "2020-01-01T00:00:00"},
    {"timestamp": []}, {"timestamp": "invalid"},
])
def test_review_requires_named_human_and_unambiguous_time(change):
    record = {**PROPOSED, "status": "REVIEWED", "curation_history": [{**REVIEW, **change}]}
    assert any("human REVIEW" in e for e in rule_errors(record))


def test_review_follows_all_edits_in_utc():
    edit = {"action": "EDIT", "timestamp": "2019-12-31T16:00:01-08:00"}
    record = {**PROPOSED, "status": "REVIEWED", "curation_history": [edit, REVIEW]}
    assert any("precedes" in e for e in rule_errors(record))
    edit["timestamp"] = "2020-01-01T01:59:59+02:00"
    assert rule_errors(record) == []
    record["updated_date"] = "2020-01-02"
    assert any("updated_date" in e for e in rule_errors(record))


def test_malformed_types_do_not_mask_rule_errors():
    errors = rule_errors({
        "status": "REVIEWED", "trait_axis": [], "trait_category": {}, "description": 1,
        "description_evidence": True, "sequence_features": 1, "mappings": [None],
        "discussions": [None, {"evidence": 1}], "datasets": False, "curation_history": 1,
        "mechanisms": [{"name": [], "downstream": 1}, {"downstream": [{"target": {}}]}],
    })
    assert any("description_evidence" in e for e in errors)
    assert any("human REVIEW" in e for e in errors)
    assert any("downstream[0].evidence" in e for e in errors)
