"""Check synthetic replay and read-only receipts for #36 and #433, 2027-01-02 UTC."""

import hashlib
import json
from copy import deepcopy

import pytest
from test_aauaaa_example import prepare_complex
from test_auuaaa_example import prepare_variant
from test_cfim25_example import prepare_cfim25

from scripts.adhoc import verify_partner_series as series


def domain(description, first, last):
    return {"type": "Domain", "description": description, "location": {
        "start": {"value": first, "modifier": "EXACT"}, "end": {"value": last, "modifier": "EXACT"},
    }}


def puf_features(annotations):
    """Use the pinned annotation metadata with synthetic study and assessment files."""
    features = []
    for kind, name, start, end, evidence in annotations:
        feature = domain(name, start, end)
        feature["type"] = kind
        if evidence:
            feature["evidences"] = [
                {"evidenceCode": code, "source": source, "id": identifier}
                for code, source, identifier in evidence
            ]
        features.append(feature)
    return features


@pytest.mark.parametrize(("checker", "span"), [
    (series.verify_puf4_example, [554, 888]), (series.verify_pum1_example, [828, 1176]),
])
def test_reassess_unsourced_repeat_evidence(checker, span):
    features = puf_features(checker.FEATURES)
    features[1]["evidences"] = [{"evidenceCode": "ECO:0000305"}]
    with pytest.raises(ValueError, match="Reassess Pumilio"):
        checker.check_repeats({"features": features}, span)


def complete_chain(label, author, end):
    return {
        "label_chain": label, "author_chain": author,
        "with_coordinates": [[1, end]], "any_positive_occupancy": [[1, end]],
        "missing": [], "mixed_occupancy": [], "zero_only": [], "with_unobserved_atoms": None,
    }


@pytest.fixture
def workspace(tmp_path, monkeypatch):
    root = tmp_path.resolve()
    results = {}
    calls = []

    def reader(name):
        def replay(directory, *, apply):
            assert directory == root / name and apply is False
            calls.append(name)
            return deepcopy(results[name])
        return replay

    for name, (_, version, revision, (pmid, doi, pdb, accession)) in series.STUDIES.items():
        (root / name).mkdir(mode=0o700)
        identifier = accession.removeprefix("UniProtKB:")
        filename = identifier + ".json"
        if name in ("partner368", "partner373"):
            features = puf_features(series.verify_pum1_example.FEATURES)
        elif name == "partner377":
            features = puf_features(series.verify_puf4_example.FEATURES)
        elif name in ("partner421", "partner427"):
            chain, end = ("PRO_0000136789", 119) if name == "partner421" else ("PRO_0000126540", 130)
            features = [{"type": "Chain", "featureId": chain,
                         "location": domain("Chain", 1, end)["location"]}]
        elif name == "partner429":
            checker = series.verify_l25_example
            monkeypatch.setattr(checker, "ALTERNATIVE_SHA256", checker.digest("K" * 11))
            features = [
                {"type": "Chain", "featureId": "PRO_0000181478", "location": domain("", 1, 94)["location"]},
                {"type": "Sequence conflict", "description": "in Ref. 6; AAA16413",
                 "location": domain("", 86, 94)["location"], "evidences": [{"evidenceCode": "ECO:0000305"}],
                 "alternativeSequence": {"originalSequence": "L" * 9, "alternativeSequences": ["K" * 11]}},
            ]
        elif name == "partner362":
            features = [domain("KH 3", 406, 473)]
        else:
            monkeypatch.setitem(series.DOMAINS, accession, [("RRM", 11, 13)])
            features = [domain("RRM", 11, 13)]
        entry = {"primaryAccession": identifier, "features": [
            *features, domain("Other", 15, 19), {"type": "Region"},
        ]}
        if name == "partner377":
            entry["organism"] = {"taxonId": 559292}
        elif name == "partner421":
            entry.update(organism={"taxonId": 224325}, features=features)
        elif name == "partner427":
            entry.update(organism={"taxonId": 243232}, features=features)
        elif name == "partner429":
            entry.update(organism={"taxonId": 83333}, features=features)
        example = {
            "study": {"pmid": pmid, "doi": doi, "pdb": pdb, "revision": revision, "method": "test"},
            "coordinates": "one-based inclusive",
            "rna": {"label_span": [1, 3], "sequence_sha256": "1" * 64, "taxon": None, "transcript": None},
            "assayed_protein": {
                "label_span": [2, 6], "reference_span": [10, 14], "segment_sha256": "2" * 64,
                "assayed_isoform": None, "matched_residues": 3 if name == "partner359" else 5,
            },
            "protein_reference": {
                "accession": accession, "entry_version": 3, "sequence_version": 1, "release": "test",
                "length": 60,
                "displayed": identifier + "-1" if name in {"partner226", "partner328"} else None,
            },
            "source_sha256": {"deposit": "5" * 64, "paper": "6" * 64},
        }
        if name in ("partner368", "partner373"):
            example["study"]["method"] = "X-RAY DIFFRACTION"
            example["rna"]["synthetic"] = True
            if name == "partner368":
                example["rna"].update(label_span=[1, 10], author_span=[11, 20])
                deposit, paper = "1m8y-v1-3.cif.gz", "PMID_12202039.xml"
            else:
                example["study"].update(search_model_pdb="1M8Y", search_model_source="PMC3063405")
                example["rna"].update(label_span=[1, 8], sequence_sha256="7" * 64)
                deposit, paper = "3q0n-v1-3.cif.gz", "PMID_21397187.xml"
            example["source_sha256"] = {
                filename + ".headers": "4" * 64,
                deposit: "5" * 64 if name == "partner368" else "8" * 64,
                paper: "6" * 64 if name == "partner368" else "9" * 64,
            }
            if name == "partner373":
                example["source_sha256"]["PMC3063405.bioc.xml"] = "c" * 64
            span = [828, 1176]
            example["assayed_protein"].update(
                label_span=[1, 349], author_span=span, reference_span=span, matched_residues=349,
            )
            example["protein_reference"].update(
                length=1186, entry_version=213, sequence_version=3, release="2026_04", displayed="Q14671-1",
                features=series.verify_pum1_example.check_repeats(entry, span),
            )
        elif name == "partner377":
            span = [554, 888]
            example["study"].update(method="X-RAY DIFFRACTION", search_model_pdb="3BWT")
            example["rna"].update(label_span=[1, 9])
            example["assayed_protein"].update(
                label_span=[1, 335], reference_span=span, matched_residues=335,
                source_taxon="NCBITaxon:4932", expression_host="NCBITaxon:562",
            )
            example["protein_reference"].update(
                length=888, entry_version=207, sequence_version=2, taxon="NCBITaxon:559292",
                features=series.verify_puf4_example.check_repeats(entry, span),
            )
        elif name == "partner421":
            example["rna"].update(
                label_span=[1, 25], author_span=[1, 25], synthetic=True, canonical_sequence_sha256="8" * 64,
                modified_residues=[
                    {"label_position": i, "component": "5BU", "parent": "U"} for i in (3, 5, 21)
                ],
                reported_fold={"name": "classical kink-turn", "source": "PMID:15130473", "scope": "bound"},
            )
            example["assayed_protein"].update(
                label_span=[1, 119], reference_span=[1, 119], matched_residues=119,
                source_taxon="NCBITaxon:2234", expression_host="NCBITaxon:511693",
            )
            example["protein_reference"].update(
                length=119, taxon="NCBITaxon:224325", chain_id="PRO_0000136789",
            )
        elif name == "partner427":
            example["rna"].update(
                label_span=[1, 37], author_span=[1, 37], synthetic=True,
                reported_interaction={"site": "H21 minor groove", "source": "PMID:11478863"},
            )
            example["assayed_protein"].update(
                label_span=[1, 130], author_span=[1, 130], reference_span=[1, 130],
                matched_residues=128, canonical_matched_residues=130,
                source_taxon="NCBITaxon:2190", expression_host="NCBITaxon:562",
                differences=[{"label_position": i, "author_position": i, "reference_position": i,
                              "reference_monomer": "MET", "deposited_monomer": "MSE",
                              "reason": "modified residue"}
                             for i in (41, 111)],
            )
            example["protein_reference"].update(
                length=130, taxon="NCBITaxon:243232", chain_id="PRO_0000126540",
            )
        elif name == "partner429":
            example["source_sha256"] = {**checker.DIGESTS, checker.HEADER: checker.HEADER_SHA256}
            example["rna"] = {
                "taxon": None, "transcript": None, "synthetic": True,
                "strands": [
                    {"entity": "1", "label_chain": "A", "author_chain": "M", "label_span": [1, 19],
                     "author_span": [91, 109], "sequence_sha256": checker.RNA_SHA256["1"]},
                    {"entity": "2", "label_chain": "B", "author_chain": "N", "label_span": [1, 19],
                     "author_span": [68, 86], "sequence_sha256": checker.RNA_SHA256["2"]},
                ],
                "reported_duplex": {"motif": "loop E", "base_pairs": 18, "unpaired_3prime_per_strand": 1,
                                    "scope": "crystal", "abstract": "PMID:10696113", "results": "PMC15747"},
            }
            example["assemblies"] = [{
                "assembly": "1",
                "rna_strands": [complete_chain("A", "M", 19), complete_chain("B", "N", 19)],
                "protein": complete_chain("C", "P", 94),
            }]
            example["assayed_protein"].update(
                entity="3", label_span=[1, 94], reference_span=[1, 94], author_span=[1, 94],
                matched_residues=94, segment_sha256=checker.digest("L" * 94),
                source_taxon="NCBITaxon:562", expression_host="NCBITaxon:562",
            )
            example["protein_reference"].update(
                length=94, taxon="NCBITaxon:83333", chain_id="PRO_0000181478",
                reported_conflict={"reference_span": [86, 94], "other_sequence": "AAA16413",
                                   "evidence": "ECO:0000305"},
            )
        elif name == "partner362":
            example["protein_reference"].update(length=492, entry_version=174, release="2026_04")

        ref = example["protein_reference"]
        value = "L" * ref["length"]
        ref["sequence_sha256"] = hashlib.sha256(value.encode("ascii")).hexdigest()
        if name == "partner421":
            example["assayed_protein"]["segment_sha256"] = ref["sequence_sha256"]
        elif name == "partner427":
            example["assayed_protein"]["canonical_segment_sha256"] = ref["sequence_sha256"]
        entry["entryAudit"] = {
            "entryVersion": ref["entry_version"], "sequenceVersion": ref["sequence_version"],
        }
        entry["sequence"] = {"length": len(value), "value": value}
        entry["comments"] = []
        if ref["displayed"]:
            entry["comments"].append({"commentType": "ALTERNATIVE PRODUCTS", "isoforms": [
                {"isoformSequenceStatus": "Displayed", "isoformIds": [ref["displayed"]]},
            ]})
        source = root / name / filename
        source.write_bytes(json.dumps(entry).encode())
        source.chmod(0o600)
        digest = hashlib.sha256(source.read_bytes()).hexdigest()
        example["source_sha256"][filename] = digest
        if name == "partner429":
            monkeypatch.setitem(checker.DIGESTS, filename, digest)
        results[name] = {"format_version": version, "example": example}
    results["partner359"]["example"]["assayed_protein"]["differences"] = [
        {"label_position": 3}, {"label_position": 5}
    ]
    nova = results["partner362"]["example"]
    nova["assayed_protein"].update(label_span=[2, 87], reference_span=[406, 491], matched_residues=86)
    nova["assemblies"] = [{"assembly": "1"}, {"assembly": "2"}]
    results["partner226"]["negative_control"] = {"pair_supported": False}
    results["partner226"]["example"]["study"]["nmr_models"] = 30
    results["partner328"]["example"]["assemblies"] = [{"assembly": str(i)} for i in range(1, 9)]
    monkeypatch.setattr(series, "DIRECTORY", root)
    monkeypatch.setattr(series.verify_partner_example, "run", reader("partner226"))
    monkeypatch.setattr(series.verify_pabpc1_example, "run", reader("partner328"))
    monkeypatch.setattr(series.verify_u1a_example, "run", reader("partner359"))
    monkeypatch.setattr(series.verify_nova2_example, "run", reader("partner362"))
    monkeypatch.setattr(series.verify_pum1_example, "run", reader("partner368"))
    monkeypatch.setattr(series.verify_pum1_erk2_example, "run", reader("partner373"))
    monkeypatch.setattr(series.verify_puf4_example, "run", reader("partner377"))
    monkeypatch.setattr(series.verify_l7ae_example, "run", reader("partner421"))
    monkeypatch.setattr(series.verify_s8_example, "run", reader("partner427"))
    monkeypatch.setattr(series.verify_l25_example, "run", reader("partner429"))

    def stage():
        for name, result in results.items():
            path = root / name / "assessment.json"
            path.write_bytes(series.encoded(result))
            path.chmod(0o600)
    stage()
    prepare_complex(root, monkeypatch)
    prepare_variant(root, monkeypatch)
    prepare_cfim25(root, monkeypatch)
    return root, results, calls, stage


def test_single_receipt_and_no_writes(workspace, capsys):
    root, results, calls, _ = workspace

    def snapshot():
        return {p: (p.read_bytes(), p.stat().st_ino, p.stat().st_mtime_ns)
                for p in root.rglob("*") if p.is_file()}

    before = snapshot()
    series.main([])
    assert capsys.readouterr().out == "Verified 13 private RNA–protein studies.\n"
    assert series.run(root) == 13
    with pytest.raises(SystemExit):
        series.main(["--apply"])
    assert calls == list(results) * 2
    assert snapshot() == before


@pytest.mark.parametrize("name", [
    "partner359", "partner362", "partner368", "partner373", "partner377", "partner421",
    "partner427", "partner429",
])
@pytest.mark.parametrize(("section", "field"), [
    ("study", "pmid"), ("study", "doi"), ("study", "pdb"), ("protein_reference", "accession"),
])
def test_repeated_identity_even_with_different_other_fields(workspace, name, section, field):
    root, results, _, stage = workspace
    value = results["partner328"]["example"][section][field]
    results[name]["example"][section][field] = value.upper() if field == "doi" else value
    stage()
    with pytest.raises(ValueError, match="Repeated"):
        series.run(root)


@pytest.mark.parametrize(("section", "field", "wrong"), [
    ("study", "pmid", "1234"), ("study", "revision", "0.1"), ("rna", "transcript", "assumed"),
    ("rna", "label_span", [True, 4]), ("rna", "taxon", "assumed"), ("rna", "sequence_sha256", ""),
    ("assayed_protein", "assayed_isoform", "assumed"), ("assayed_protein", "matched_residues", 6),
    ("assayed_protein", "matched_residues", 5), ("assayed_protein", "differences", []),
    ("assayed_protein", "reference_span", [59, 63]), ("assayed_protein", "label_span", [1, 4]),
    ("protein_reference", "sequence_version", True), ("source_sha256", "paper", "unknown"),
])
def test_invalid_fresh_and_saved_pair(workspace, section, field, wrong):
    root, results, _, stage = workspace
    results["partner359"]["example"][section][field] = wrong
    stage()
    with pytest.raises(ValueError):
        series.run(root)


def test_preference_cannot_count_as_pair(workspace):
    root, results, _, stage = workspace
    results["partner226"]["negative_control"]["pair_supported"] = True
    stage()
    with pytest.raises(ValueError, match="preference"):
        series.run(root)


@pytest.mark.parametrize("name", list(series.STUDIES))
def test_missing_swapped_or_changed_assessment(workspace, name):
    root, results, _, _ = workspace
    path = root / name / "assessment.json"
    path.unlink()
    with pytest.raises(FileNotFoundError):
        series.run(root)
    other = next(key for key in results if key != name)
    for payload in (series.encoded(results[other]), series.encoded(results[name]) + b"\n"):
        path.write_bytes(payload)
        path.chmod(0o600)
        with pytest.raises(ValueError, match="fresh replay"):
            series.run(root)
        assert path.read_bytes() == payload


def test_assessment_must_be_private(workspace):
    root, _, _, _ = workspace
    path = root / "partner359" / "assessment.json"
    path.chmod(0o644)
    with pytest.raises(ValueError, match="private regular"):
        series.run(root)
    path.unlink()
    path.symlink_to(root / "partner328" / "assessment.json")
    with pytest.raises(ValueError, match="private regular"):
        series.run(root)


@pytest.mark.parametrize("change", [
    "missing", "wrong_name", "shifted", "uncertain", "boundary", "duplicate", "swapped", "digest",
])
def test_domain_annotations(workspace, change):
    root, results, _, stage = workspace
    path = root / "partner359" / "P09012.json"
    entry = json.loads(path.read_bytes())
    features = entry["features"]
    if change == "missing":
        features.pop(0)
    elif change == "wrong_name":
        features[0]["description"] = "Different"
    elif change == "shifted":
        features[0]["location"]["start"]["value"] = 12
    elif change == "uncertain":
        features[0]["location"]["end"]["modifier"] = "OUTSIDE"
    elif change == "boundary":
        # An additional domain beginning at the last aligned residue overlaps.
        features[1]["location"]["start"]["value"] = 14
    elif change == "duplicate":
        features.append(features[0])
    elif change == "swapped":
        entry["primaryAccession"] = "Q9NWB1"
    path.write_bytes(json.dumps(entry, indent=1).encode())
    if change != "digest":
        hashes = results["partner359"]["example"]["source_sha256"]
        hashes[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
        stage()
    with pytest.raises(ValueError, match="domain|SHA-256"):
        series.run(root)


@pytest.mark.parametrize("change", ["swapped", "rrm", "extra_domain", "disjoint", "shifted"])
def test_nova2_domain_must_match_the_reference(workspace, change):
    root, results, _, stage = workspace
    example = results["partner362"]["example"]
    path = root / "partner362" / "Q9UNW9.json"
    entry = json.loads(path.read_bytes())
    if change == "swapped":
        entry = json.loads((root / "partner359" / "P09012.json").read_bytes())
    elif change == "rrm":
        entry["features"][0]["description"] = "RRM"
    elif change == "extra_domain":
        entry["features"].append(domain("RRM", 475, 487))
    elif change == "disjoint":
        example["assayed_protein"]["reference_span"] = [90, 175]
    else:
        entry["features"][0]["location"]["start"]["value"] += 1
    path.write_bytes(json.dumps(entry).encode())
    example["source_sha256"][path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
    stage()
    reason = "Wrong UniProtKB entry" if change == "swapped" else "Reassess domains overlapping"
    with pytest.raises(ValueError, match=reason):
        series.run(root)


@pytest.mark.parametrize("change", [
    "missing", "duplicate", "type", "name", "start", "end", "id", "source", "evidenceCode",
])
@pytest.mark.parametrize("name", ["partner368", "partner373"])
def test_recheck_pum1_repeat_evidence_against_source(workspace, change, name):
    root, results, _, stage = workspace
    path = root / name / "Q14671.json"
    entry = json.loads(path.read_bytes())
    features = entry["features"]
    repeat = next(f for f in features if f["type"] == "Repeat")
    if change == "missing":
        features.remove(repeat)
    elif change == "duplicate":
        features.append(repeat)
    elif change == "type":
        repeat["type"] = "Region"
    elif change == "name":
        repeat["description"] = "Different"
    elif change in ("start", "end"):
        repeat["location"][change]["value"] += 1
    else:
        repeat["evidences"][0][change] = "changed"
    path.write_bytes(json.dumps(entry).encode())
    hashes = results[name]["example"]["source_sha256"]
    hashes[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
    stage()
    with pytest.raises(ValueError, match="Reassess Pumilio domain, repeats or evidence sources"):
        series.run(root)


@pytest.mark.parametrize("change", ["missing", "extra", "evidence"])
@pytest.mark.parametrize("name", ["partner368", "partner373"])
def test_pum1_summary_must_match_even_when_saved_and_reader_agree(workspace, change, name):
    root, results, _, stage = workspace
    ref = results[name]["example"]["protein_reference"]
    if change == "missing":
        del ref["features"]
    elif change == "extra":
        ref["features"].append(ref["features"][0])
    else:
        repeat = next(f for f in ref["features"] if f["type"] == "Repeat")
        repeat["evidences"] = []
    stage()
    with pytest.raises(ValueError, match="PUM1 domain and repeat evidence"):
        series.run(root)


@pytest.mark.parametrize("name", ["partner368", "partner373"])
def test_domain_overlap_alone_does_not_preserve_pum1_repeats(workspace, name):
    root, results, _, stage = workspace
    protein = results[name]["example"]["assayed_protein"]
    # Retain the length and touch the PUM-HD boundary, but lose the eight repeats.
    protein["reference_span"] = [480, 828]
    stage()
    with pytest.raises(ValueError, match="Reassess PUM1 reference span"):
        series.run(root)


def test_same_paper_with_different_structure_is_not_independent(workspace):
    root, results, _, stage = workspace
    paper = results["partner368"]["example"]["study"]
    other = results["partner362"]["example"]["study"]
    assert other["pdb"] != paper["pdb"]
    other.update(pmid=paper["pmid"], doi=paper["doi"].upper())
    stage()
    with pytest.raises(ValueError, match="Repeated"):
        series.run(root)


@pytest.mark.parametrize("name", ["partner368", "partner373"])
def test_missing_pum1_pair_has_its_own_diagnostic(workspace, name):
    root, results, _, stage = workspace
    results[name]["example"]["protein_reference"]["accession"] = "UniProtKB:other"
    stage()
    with pytest.raises(ValueError, match="Missing expected PUM1"):
        series.run(root)


@pytest.mark.parametrize(("name", "accession"), [
    ("partner362", "UniProtKB:Q14671"), ("partner377", "UniProtKB:Q14671"),
    ("partner362", "UniProtKB:P25339"),
])
def test_only_the_pum1_pair_can_reuse_an_accession(workspace, name, accession):
    root, results, _, stage = workspace
    results[name]["example"]["protein_reference"]["accession"] = accession
    stage()
    with pytest.raises(ValueError, match="Repeated protein accession"):
        series.run(root)


@pytest.mark.parametrize("field", ["pmid", "doi", "pdb"])
def test_pum1_studies_must_have_distinct_identifiers(workspace, field):
    root, results, _, stage = workspace
    study = results["partner373"]["example"]["study"]
    study[field] = results["partner368"]["example"]["study"][field]
    if field == "doi":
        study[field] = study[field].upper()
    stage()
    with pytest.raises(ValueError, match="Repeated study"):
        series.run(root)


@pytest.mark.parametrize(("field", "wrong"), [
    ("pmid", "1234"), ("doi", "10.1000/other"), ("pdb", "3Q0M"), ("pdb", "1M8X"),
])
def test_unexpected_pum1_paper_or_sibling_deposit(workspace, field, wrong):
    root, results, _, stage = workspace
    results["partner373"]["example"]["study"][field] = wrong
    stage()
    with pytest.raises(ValueError, match="pinned identity"):
        series.run(root)


@pytest.mark.parametrize("change", ["missing", "self", "reversed", "wrong_source", "missing_source"])
def test_search_model_dependency(workspace, change):
    root, results, _, stage = workspace
    study = results["partner373"]["example"]["study"]
    if change == "missing":
        del study["search_model_pdb"]
    elif change == "self":
        study["search_model_pdb"] = "3Q0N"
    elif change == "wrong_source":
        study["search_model_source"] = "unknown"
    elif change == "missing_source":
        del study["search_model_source"]
    else:
        results["partner368"]["example"]["study"]["search_model_pdb"] = "3Q0N"
    stage()
    with pytest.raises(ValueError, match="search model"):
        series.run(root)


@pytest.mark.parametrize(("first", "second"), [
    ("1m8y-v1-3.cif.gz", "3q0n-v1-3.cif.gz"), ("PMID_12202039.xml", "PMID_21397187.xml"),
])
def test_renaming_study_sources_does_not_create_a_second_experiment(workspace, first, second):
    root, results, _, stage = workspace
    old = results["partner368"]["example"]["source_sha256"]
    new = results["partner373"]["example"]["source_sha256"]
    new[second] = old[first]
    stage()
    with pytest.raises(ValueError, match="Repeated PUM1"):
        series.run(root)


@pytest.mark.parametrize("source", [
    "Q14671.json", "Q14671.json.headers", "3q0n-v1-3.cif.gz", "PMID_21397187.xml", "PMC3063405.bioc.xml",
])
def test_missing_pum1_source(workspace, source):
    root, results, _, stage = workspace
    del results["partner373"]["example"]["source_sha256"][source]
    stage()
    with pytest.raises(ValueError, match="UniProtKB|primary source"):
        series.run(root)


@pytest.mark.parametrize("change", ["json", "header"])
def test_pum1_requires_the_same_uniprot_snapshot(workspace, change):
    root, results, _, stage = workspace
    hashes = results["partner373"]["example"]["source_sha256"]
    if change == "json":
        path = root / "partner373" / "Q14671.json"
        # Different bytes, identical features and accession on re-reading.
        path.write_bytes(path.read_bytes() + b"\n")
        hashes[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
    else:
        hashes["Q14671.json.headers"] = "a" * 64
    stage()
    with pytest.raises(ValueError, match="same UniProtKB"):
        series.run(root)


@pytest.mark.parametrize(("field", "wrong"), [
    ("release", "2026_03"), ("entry_version", 212), ("sequence_version", 4),
    ("sequence_sha256", "b" * 64), ("length", 1187), ("displayed", "Q14671-2"),
])
def test_different_pum1_reference_metadata(workspace, field, wrong):
    root, results, _, stage = workspace
    results["partner373"]["example"]["protein_reference"][field] = wrong
    stage()
    with pytest.raises(ValueError, match="PUM1 reference metadata"):
        series.check_pum1_studies(results["partner368"]["example"], results["partner373"]["example"])
    with pytest.raises(ValueError, match="reference metadata"):
        series.run(root)


@pytest.mark.parametrize("change", ["segment", "substitution", "rna"])
def test_same_pum1_segment_and_distinct_rna(workspace, change):
    root, results, _, stage = workspace
    example = results["partner373"]["example"]
    protein = example["assayed_protein"]
    if change == "segment":
        protein["segment_sha256"] = "a" * 64
    elif change == "substitution":
        protein.update(matched_residues=348, differences=[{"label_position": 4}])
    else:
        example["rna"] = deepcopy(results["partner368"]["example"]["rna"])
    stage()
    with pytest.raises(ValueError, match="protein segment|different deposited RNAs"):
        series.run(root)


@pytest.mark.parametrize(("section", "field", "wrong", "reason"), [
    ("protein_reference", "taxon", "NCBITaxon:4932", "reference strain"),
    ("assayed_protein", "source_taxon", "NCBITaxon:559292", "protein source"),
    ("assayed_protein", "source_taxon", "NCBITaxon:562", "protein source"),
    ("assayed_protein", "expression_host", "NCBITaxon:4932", "expression host"),
    ("rna", "taxon", "NCBITaxon:4932", "unresolved"),
    ("rna", "transcript", "assumed", "unresolved"),
    ("study", "search_model_pdb", "1M8Y", "search model"),
    ("assayed_protein", "label_span", [2, 336], "protein segment"),
    ("assayed_protein", "reference_span", [553, 887], "protein segment"),
    ("study", "pdb", "3BX3", "pinned identity"),
])
def test_puf4_qualifiers_require_their_own_sources(workspace, section, field, wrong, reason):
    root, results, _, stage = workspace
    results["partner377"]["example"][section][field] = wrong
    stage()
    with pytest.raises(ValueError, match=reason):
        series.run(root)


@pytest.mark.parametrize(("change", "reason"), [
    ("strain", "reference strain"), ("domain", "Reassess domains overlapping"),
    ("repeat", "Pumilio domain, repeats"), ("evidence", "Pumilio domain, repeats"),
])
def test_recheck_puf4_source_even_with_updated_digest(workspace, change, reason):
    root, results, _, stage = workspace
    path = root / "partner377" / "P25339.json"
    entry = json.loads(path.read_bytes())
    repeat = next(f for f in entry["features"] if f["type"] == "Repeat")
    if change == "strain":
        entry["organism"]["taxonId"] = 4932
    elif change == "domain":
        # The original domain extends beyond the deposited segment at its N terminus.
        entry["features"][0]["location"]["start"]["value"] = 554
    elif change == "repeat":
        repeat["location"]["end"]["value"] += 1
    else:
        # The attribution on human PUM1 repeats does not belong to yeast Puf4.
        repeat["evidences"] = [{"evidenceCode": "ECO:0000269", "source": "PubMed", "id": "21397187"}]
    path.write_bytes(json.dumps(entry).encode())
    hashes = results["partner377"]["example"]["source_sha256"]
    hashes[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
    stage()
    with pytest.raises(ValueError, match=reason):
        series.run(root)


def test_puf4_repeats_have_no_copied_evidence_even_when_reader_and_saved_agree(workspace):
    root, results, _, stage = workspace
    features = results["partner377"]["example"]["protein_reference"]["features"]
    repeat = next(f for f in features if f["type"] == "Repeat")
    repeat["evidences"] = features[0]["evidences"]
    stage()
    with pytest.raises(ValueError, match="Puf4 domain and repeat evidence"):
        series.run(root)


@pytest.mark.parametrize(("section", "field", "wrong"), [
    ("protein_reference", "chain_id", "other"), ("protein_reference", "taxon", "NCBITaxon:2234"),
    ("assayed_protein", "source_taxon", "NCBITaxon:224325"),
    ("assayed_protein", "expression_host", "NCBITaxon:2234"),
    ("assayed_protein", "segment_sha256", "a" * 64),
])
def test_l7ae_reference_must_describe_the_deposited_chain(workspace, section, field, wrong):
    root, results, _, stage = workspace
    results["partner421"]["example"][section][field] = wrong
    stage()
    with pytest.raises(ValueError, match="L7Ae"):
        series.run(root)


def test_reassess_new_l7ae_domain(workspace):
    root, results, _, stage = workspace
    path = root / "partner421" / "O29494.json"
    entry = json.loads(path.read_bytes())
    entry["features"].append(domain("Other", 1, 119))
    path.write_bytes(json.dumps(entry).encode())
    hashes = results["partner421"]["example"]["source_sha256"]
    hashes[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
    stage()
    with pytest.raises(ValueError, match="Reassess domains overlapping"):
        series.run(root)


@pytest.mark.parametrize(("field", "wrong"), [
    ("synthetic", 1), ("label_span", [1, 24]), ("author_span", [2, 26]),
    ("canonical_sequence_sha256", "1" * 64), ("canonical_sequence_sha256", "invalid"),
    ("modified_residues", []), ("reported_fold", {"name": "classical kink-turn", "source": "sequence"}),
    ("synthetic", None), ("canonical_sequence_sha256", None), ("modified_residues", None),
    ("reported_fold", None),
])
def test_l7ae_rna_even_when_fresh_and_saved_agree(workspace, field, wrong):
    root, results, _, stage = workspace
    rna = results["partner421"]["example"]["rna"]
    if wrong is None:
        del rna[field]
    else:
        rna[field] = wrong
    stage()
    with pytest.raises(ValueError, match="L7Ae RNA"):
        series.run(root)


@pytest.mark.parametrize(("field", "wrong"), [
    ("component", "U"), ("parent", "A"), ("label_position", 18), ("label_position", 3.0),
    ("scope", "unbound"), ("source", "sequence"), ("name", "other"),
])
def test_l7ae_modified_sites_and_fold(workspace, field, wrong):
    root, results, _, stage = workspace
    rna = results["partner421"]["example"]["rna"]
    target = rna["reported_fold"] if field in rna["reported_fold"] else rna["modified_residues"][0]
    target[field] = wrong
    stage()
    with pytest.raises(ValueError, match="L7Ae RNA"):
        series.run(root)


@pytest.mark.parametrize(("section", "field", "wrong"), [
    ("rna", "synthetic", False), ("rna", "author_span", [1, 36]), ("rna", "label_span", [2, 38]),
    ("rna", "reported_interaction", {"site": "H21 minor groove", "source": "PDB:1I6U"}),
    ("protein_reference", "taxon", "NCBITaxon:2190"), ("protein_reference", "chain_id", "other"),
    ("assayed_protein", "source_taxon", "NCBITaxon:243232"),
    ("assayed_protein", "expression_host", "NCBITaxon:2190"),
    ("assayed_protein", "canonical_matched_residues", 128), ("assayed_protein", "author_span", [2, 131]),
    ("assayed_protein", "canonical_segment_sha256", "8" * 64),
    ("assayed_protein", "segment_sha256", hashlib.sha256(b"L" * 130).hexdigest()),
])
def test_s8_evidence_even_when_fresh_and_saved_agree(workspace, section, field, wrong):
    root, results, _, stage = workspace
    results["partner427"]["example"][section][field] = wrong
    stage()
    with pytest.raises(ValueError, match="S8"):
        series.run(root)


@pytest.mark.parametrize(("field", "wrong"), [
    ("label_position", 111), ("reference_position", 40), ("author_position", 41.0),
    ("reason", "engineered mutation"), ("reference_monomer", "LEU"), ("deposited_monomer", "MET"),
])
def test_s8_chemical_differences_cannot_be_reassigned(workspace, field, wrong):
    root, results, _, stage = workspace
    results["partner427"]["example"]["assayed_protein"]["differences"][0][field] = wrong
    stage()
    with pytest.raises(ValueError, match="S8 modified"):
        series.run(root)


@pytest.mark.parametrize("change", [
    "missing", "duplicate", "swap", "span", "count", "overhang", "citation", "conflict", "protein",
    "copies", "chains", "coverage", "evidence", "flatten",
])
def test_l25_duplex_even_when_saved_and_fresh_agree(workspace, change):
    root, results, _, stage = workspace
    example = results["partner429"]["example"]
    strands = example["rna"]["strands"]
    duplex = example["rna"]["reported_duplex"]
    assembly = example["assemblies"][0]
    if change == "missing":
        strands.pop()
    elif change == "duplicate":
        strands[1] = deepcopy(strands[0])
    elif change == "swap":
        first, second = strands
        key = "sequence_sha256"
        first[key], second[key] = second[key], first[key]
    elif change == "span":
        strands[1]["author_span"] = [91, 109]
    elif change == "count":
        duplex["base_pairs"] = 19
    elif change == "overhang":
        duplex["unpaired_3prime_per_strand"] = True
    elif change == "citation":
        duplex["results"] = "PMID:10696113"
    elif change == "conflict":
        del example["protein_reference"]["reported_conflict"]
    elif change == "protein":
        example["assayed_protein"]["segment_sha256"] = "c" * 64
    elif change == "copies":
        example["assemblies"].append(deepcopy(assembly))
    elif change == "chains":
        assembly["rna_strands"].reverse()
    elif change == "coverage":
        assembly["rna_strands"][0]["any_positive_occupancy"] = [[1, 18]]
    elif change == "evidence":
        del example["source_sha256"][series.verify_l25_example.RESULTS]
    else:
        example["rna"].update(sequence_sha256="b" * 64, label_span=[1, 38])
    stage()
    with pytest.raises(ValueError, match="L25|number of RNA strands"):
        series.run(root)


@pytest.mark.parametrize("index", [0, 1, 2], ids=["A", "B", "C"])
@pytest.mark.parametrize("field", [
    "with_coordinates", "missing", "mixed_occupancy", "zero_only", "with_unobserved_atoms", "absent",
])
def test_l25_contradictory_coverage(workspace, index, field):
    """A shared reporting error must fail even when both copies agree (#431)."""
    root, results, _, stage = workspace
    assembly = results["partner429"]["example"]["assemblies"][0]
    chain = [*assembly["rna_strands"], assembly["protein"]][index]
    end = 94 if index == 2 else 19
    if field == "with_coordinates":
        chain[field] = [[1, end - 1]]
    elif field == "with_unobserved_atoms":
        chain[field] = []
    elif field == "absent":
        del chain["with_unobserved_atoms"]
    else:
        chain[field] = [[end, end]]
    stage()
    with pytest.raises(ValueError, match="L25 assembly"):
        series.run(root)


@pytest.mark.parametrize("field,wrong", [
    ("entry_version", 4), ("sequence_version", 2), ("length", 61),
    ("sequence_sha256", "b" * 64), ("displayed", "P11940-2"),
])
def test_shared_reference_error(workspace, field, wrong):
    """Saved and freshly generated 1CVJ metadata agree on the same error (#433)."""
    root, results, _, stage = workspace
    reference = results["partner328"]["example"]["protein_reference"]
    assert reference.get(field) != wrong
    reference[field] = wrong
    stage()
    with pytest.raises(ValueError, match="reference metadata"):
        series.run(root)


@pytest.mark.parametrize("change", [
    "entry_version", "sequence_version", "length", "same_length", "truncated", "non_ascii",
    "ambiguous", "no_displayed", "other_accession", "other_isoform",
])
def test_reference_file_even_after_repinning(workspace, change):
    root, results, _, stage = workspace
    path = root / "partner328" / "P11940.json"
    data = json.loads(path.read_bytes())
    sequence = data["sequence"]
    product = data["comments"][0]["isoforms"][0]
    if change == "entry_version":
        data["entryAudit"]["entryVersion"] = 3.0
    elif change == "sequence_version":
        data["entryAudit"]["sequenceVersion"] = True
    elif change == "length":
        sequence["length"] = 60.0
    elif change == "same_length":
        sequence["value"] = "A" + sequence["value"][1:]
    elif change == "truncated":
        sequence["value"] = sequence["value"][:-1]
    elif change == "non_ascii":
        sequence["value"] = "Å" * 60
    elif change == "ambiguous":
        product["isoformIds"].append("P11940-3")
    elif change == "no_displayed":
        product["isoformSequenceStatus"] = "Described"
    elif change == "other_accession":
        product["isoformIds"] = ["Q14671-1"]
        # Both copies must agree with the wrong ID to isolate the accession check (#437).
        results["partner328"]["example"]["protein_reference"]["displayed"] = "Q14671-1"
    else:
        product["isoformIds"] = ["P11940-2"]
    path.write_bytes(json.dumps(data).encode())
    hashes = results["partner328"]["example"]["source_sha256"]
    hashes[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
    stage()
    reason = "displayed reference metadata" if change == "other_accession" else "reference metadata"
    with pytest.raises(ValueError, match=reason):
        series.run(root)


@pytest.mark.parametrize("change", ["missing", "explicit_isoform"])
def test_displayed_null_is_required_and_does_not_resolve_an_isoform(workspace, change):
    root, results, _, stage = workspace
    ref = results["partner359"]["example"]["protein_reference"]
    assert ref["displayed"] is None
    if change == "missing":
        del ref["displayed"]
    else:
        ref["reference_isoform"] = "P09012-2"
    stage()
    with pytest.raises(ValueError, match="reference metadata"):
        series.run(root)


@pytest.mark.parametrize("change", ["pmid", "doi", "pdb", "missing", "extra", "contacts", "duplicate"])
def test_bad_cfim25_even_when_saved_and_fresh_agree(workspace, monkeypatch, change):
    root, _, _, _ = workspace
    path = root / "partner469/assessment.json"
    result = json.loads(path.read_bytes())
    example = result["example"]
    deposits = example["deposits"]
    reason = "Repeated study or structure"
    if change == "pmid":
        example["study"]["pmid"] = "29208711"
    elif change == "doi":
        example["study"]["doi"] = "10.1261/RNA.079322.122"
    elif change == "pdb":
        deposits["1DFU"] = deposits.pop("3MDG")
    elif change in {"missing", "extra"}:
        reason = "both CFIm25"
        if change == "extra":
            deposits["TEST"] = deposits["3MDI"]
        else:
            deposits.pop("3MDI")
    else:
        reason = "reviewed CFIm25"
        if change == "duplicate":
            deposits["3MDG"] = deposits["3MDI"]
        else:
            deposits["3MDG"]["reported_crystal_contacts"]["adjacent_dimer_B_s_pocket"] = []
    path.write_bytes(series.encoded(result))
    monkeypatch.setattr(series.verify_cfim25_example, "run", lambda directory, apply: result)
    with pytest.raises(ValueError, match=reason):
        series.run(root)
