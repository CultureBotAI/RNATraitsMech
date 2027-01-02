"""Replay thirteen pinned RNA–protein studies for #36 and #469, 2027-01-02 UTC.

Read private sources and saved assessments under .temp. Report only the
number of primary studies. The individual checks own chain mapping,
construct differences, copies, conformers and source-specific evidence.
"""

import argparse
import hashlib
import json
import re
from pathlib import Path

from rnatraitsmech.paths import REPO_ROOT
from scripts.adhoc import (
    verify_aauaaa_example,
    verify_auuaaa_example,
    verify_cfim25_example,
    verify_l7ae_example,
    verify_l25_example,
    verify_nova2_example,
    verify_pabpc1_example,
    verify_partner_example,
    verify_puf4_example,
    verify_pum1_erk2_example,
    verify_pum1_example,
    verify_s8_example,
    verify_u1a_example,
)
from scripts.adhoc.partner_sources import snapshots
from scripts.adhoc.verify_partner_example import encoded
from scripts.adhoc.verify_sam_ii_family import check_file, check_workspace
from scripts.adhoc.verify_uniprot_example import unique_keys

DIRECTORY = REPO_ROOT / ".temp"
# Keep the checker, assessment format, PDB revision and study identifiers together.
# The 2ERR checker includes its RNAcompete negative control.
STUDIES = {
    "partner226": (
        verify_partner_example, 1, "1.4",
        ("16362037", "10.1038/sj.emboj.7600918", "2ERR", "UniProtKB:Q9NWB1"),
    ),
    "partner328": (
        verify_pabpc1_example, 2, "2.0",
        ("10499800", "10.1016/s0092-8674(00)81517-2", "1CVJ", "UniProtKB:P11940"),
    ),
    "partner359": (
        verify_u1a_example, 1, "1.4",
        ("7984237", "10.1038/372432a0", "1URN", "UniProtKB:P09012"),
    ),
    "partner362": (
        verify_nova2_example, 1, "1.4",
        ("10676814", "10.1016/s0092-8674(00)80668-6", "1EC6", "UniProtKB:Q9UNW9"),
    ),
    "partner368": (
        verify_pum1_example, 1, "1.3",
        ("12202039", "10.1016/s0092-8674(02)00873-5", "1M8Y", "UniProtKB:Q14671"),
    ),
    "partner373": (
        verify_pum1_erk2_example, 1, "1.3",
        ("21397187", "10.1016/j.str.2010.12.019", "3Q0N", "UniProtKB:Q14671"),
    ),
    "partner377": (
        verify_puf4_example, 1, "1.2",
        ("18327269", "10.1038/nsmb.1390", "3BX2", "UniProtKB:P25339"),
    ),
    "partner421": (
        verify_l7ae_example, 1, "1.4",
        ("15130473", "10.1016/j.str.2004.02.033", "1RLG", "UniProtKB:O29494"),
    ),
    "partner427": (
        verify_s8_example, 1, "1.3",
        ("11478863", "10.1006/jmbi.2001.4877", "1I6U", "UniProtKB:P54041"),
    ),
    "partner429": (
        verify_l25_example, 1, "1.3",
        ("10696113", "10.1073/pnas.97.5.2023", "1DFU", "UniProtKB:P68919"),
    ),
}

# Only domains overlapping the assayed segment of each reference belong here.
DOMAINS = {
    "UniProtKB:Q9NWB1": [("RRM", 117, 193)],
    "UniProtKB:P11940": [("RRM 1", 11, 89), ("RRM 2", 99, 175)],
    "UniProtKB:P09012": [("RRM 1", 10, 89)],
    "UniProtKB:Q9UNW9": [("KH 3", 406, 473)],
    "UniProtKB:Q14671": [("PUM-HD", 828, 1168)],
    # The Puf4 domain starts before the deposited segment. Preserve the full domain interval.
    "UniProtKB:P25339": [("PUM-HD", 539, 888)],
    # The two archaeal entries and bacterial L25 annotate a Chain, with no Domain feature.
    "UniProtKB:O29494": [],
    "UniProtKB:P54041": [],
    "UniProtKB:P68919": [],
}


def check_puf4_study(example: dict, entry: dict) -> None:
    """Distinguish the reference strain, assayed source and expression host."""
    taxon = entry.get("organism", {}).get("taxonId")
    protein = example["assayed_protein"]
    if (not positive(taxon) or taxon != 559292
            or example["protein_reference"].get("taxon") != f"NCBITaxon:{taxon}"
            or protein.get("source_taxon") != "NCBITaxon:4932"
            or protein.get("expression_host") != "NCBITaxon:562"):
        raise ValueError("Recheck Puf4 reference strain, protein source and expression host")
    if example["study"].get("search_model_pdb") != "3BWT":
        raise ValueError("Recheck the Puf4 molecular replacement search model")
    if (protein["label_span"] != [1, 335] or protein["reference_span"] != [554, 888]
            or protein["matched_residues"] != 335):
        raise ValueError("Recheck the deposited Puf4 protein segment")


def check_l7ae_study(example: dict, entry: dict) -> None:
    """Recheck the deposited chain and the RNA evidence even when replay matches the saved bytes."""
    verify_l7ae_example.check_chain(entry)
    protein = example["assayed_protein"]
    span = protein["reference_span"]
    ref = example["protein_reference"]
    if (entry["organism"]["taxonId"] != 224325 or ref.get("taxon") != "NCBITaxon:224325"
            or protein.get("source_taxon") != "NCBITaxon:2234"
            or protein.get("expression_host") != "NCBITaxon:511693"
            or ref.get("chain_id") != "PRO_0000136789" or span != [1, 119]
            or protein["label_span"] != span or protein["matched_residues"] != 119 or ref["length"] != 119
            or protein["segment_sha256"] != ref["sequence_sha256"]):
        raise ValueError("Recheck L7Ae chain, reference strain, source and host")

    rna = example["rna"]
    canonical = rna.get("canonical_sequence_sha256")
    # The individual verifier checks the exact sequence digests against the pinned polymers.
    # This comparison also distinguishes JSON booleans, integers and floats in the annotations.
    expected = {
        "synthetic": True, "label_span": [1, 25], "author_span": [1, 25],
        "modified_residues": [{"label_position": i, "component": "5BU", "parent": "U"} for i in (3, 5, 21)],
        "reported_fold": {"name": "classical kink-turn", "source": "PMID:15130473", "scope": "bound"},
    }
    if (not isinstance(canonical, str) or not re.fullmatch("[0-9a-f]{64}", canonical)
            or canonical == rna["sequence_sha256"]
            or encoded({key: rna.get(key) for key in expected}) != encoded(expected)):
        raise ValueError("Recheck L7Ae RNA digests, modified residues and reported fold")


def check_s8_study(example: dict, entry: dict) -> None:
    """Keep S8 chemical differences separate from the canonical reference match."""
    verify_s8_example.check_chain(entry)
    protein, ref = example["assayed_protein"], example["protein_reference"]
    if (entry["organism"]["taxonId"] != 243232 or ref.get("taxon") != "NCBITaxon:243232"
            or ref.get("chain_id") != "PRO_0000126540" or ref["length"] != 130
            or protein.get("source_taxon") != "NCBITaxon:2190"
            or protein.get("expression_host") != "NCBITaxon:562"
            or protein.get("canonical_segment_sha256") != ref["sequence_sha256"]
            or protein["segment_sha256"] == ref["sequence_sha256"]):
        raise ValueError("Recheck S8 reference, deposit and source taxa")
    expected = {
        "label_span": [1, 130], "author_span": [1, 130], "reference_span": [1, 130],
        "matched_residues": 128, "canonical_matched_residues": 130,
        "differences": [{"label_position": i, "author_position": i, "reference_position": i,
                         "deposited_monomer": "MSE", "reference_monomer": "MET", "reason": "modified residue"}
                        for i in (41, 111)],
    }
    if encoded({k: protein.get(k) for k in expected}) != encoded(expected):
        raise ValueError("Recheck S8 modified positions and matched counts")
    rna = example["rna"]
    interaction = {"site": "H21 minor groove", "source": "PMID:11478863"}
    if (rna.get("synthetic") is not True or rna["label_span"] != [1, 37]
            or encoded({"author_span": rna.get("author_span")}) != encoded({"author_span": [1, 37]})
            or rna.get("reported_interaction") != interaction):
        raise ValueError("Recheck the S8 partner and reported H21 interaction")


def check_l25_study(example: dict, entry: dict) -> None:
    """Bind each digest to one strand, separate from the paper's base-pair count."""
    checker = verify_l25_example
    protein, ref = example["assayed_protein"], example["protein_reference"]
    checker.check_features(entry, entry["sequence"]["value"])
    conflict = {"reference_span": [86, 94], "other_sequence": "AAA16413", "evidence": "ECO:0000305"}
    if (entry["organism"]["taxonId"] != 83333 or ref.get("taxon") != "NCBITaxon:83333"
            or ref.get("chain_id") != "PRO_0000181478" or ref["length"] != 94
            or encoded(ref.get("reported_conflict")) != encoded(conflict)
            or protein.get("source_taxon") != "NCBITaxon:562"
            or protein.get("expression_host") != "NCBITaxon:562"
            or protein["matched_residues"] != 94 or protein.get("entity") != "3"
            or any(encoded(protein.get(key)) != encoded([1, 94])
                   for key in ("label_span", "author_span", "reference_span"))
            or protein["segment_sha256"] != ref["sequence_sha256"]
            or ref["sequence_sha256"] != checker.digest(entry["sequence"]["value"])):
        raise ValueError("Recheck L25 match, sources and separate reference conflict")
    expected = {
        "taxon": None, "transcript": None, "synthetic": True,
        "strands": [
            {"entity": key, "label_chain": label, "author_chain": author, "label_span": [1, 19],
             "author_span": [start, start + 18], "sequence_sha256": checker.RNA_SHA256[key]}
            for key, label, author, start in [("1", "A", "M", 91), ("2", "B", "N", 68)]
        ],
        "reported_duplex": {"motif": "loop E", "base_pairs": 18, "unpaired_3prime_per_strand": 1,
                            "scope": "crystal", "abstract": "PMID:10696113", "results": "PMC15747"},
    }
    if encoded(example["rna"]) != encoded(expected) or example["source_sha256"] != {
        **checker.DIGESTS, checker.HEADER: checker.HEADER_SHA256,
    }:
        raise ValueError("Recheck L25 strand identities, duplex evidence and sources")
    copies = example.get("assemblies", [])
    if len(copies) != 1 or copies[0].get("assembly") != "1":
        raise ValueError("Expected one L25 assembly")
    strands = copies[0].get("rna_strands", [])
    if len(strands) != 2:
        raise ValueError("Expected two L25 RNA strands")
    chains = [*strands, copies[0]["protein"]]
    for chain, label, author, end in zip(chains, "ABC", "MNP", [19, 19, 94], strict=True):
        # The absent atom exception table must remain explicitly unknown (#431).
        expected_chain = {
            "label_chain": label, "author_chain": author,
            "with_coordinates": [[1, end]], "any_positive_occupancy": [[1, end]],
            "missing": [], "mixed_occupancy": [], "zero_only": [], "with_unobserved_atoms": None,
        }
        if encoded(chain) != encoded(expected_chain):
            raise ValueError("Recheck L25 assembly identity and coverage")


def check_reference(entry: dict, ref: dict) -> None:
    """Verify the full UniProtKB reference independently of any aligned segment."""
    identifier = entry["primaryAccession"]
    if ref["accession"] != f"UniProtKB:{identifier}":
        raise ValueError("Wrong UniProtKB entry for domain comparison")
    audit, sequence = entry["entryAudit"], entry["sequence"]
    value = sequence["value"]
    products = [note for note in entry["comments"] if note["commentType"] == "ALTERNATIVE PRODUCTS"]
    displayed = None
    if products:
        groups = [iso["isoformIds"] for note in products for iso in note["isoforms"]
                  if iso["isoformSequenceStatus"] == "Displayed"]
        if len(products) != 1 or len(groups) != 1 or not isinstance(groups[0], list) or len(groups[0]) != 1:
            raise ValueError("Recheck displayed reference metadata")
        displayed = groups[0][0]
        pattern = re.escape(identifier) + r"-[1-9][0-9]*"
        if not isinstance(displayed, str) or not re.fullmatch(pattern, displayed):
            raise ValueError("Recheck displayed reference metadata")
    if (not isinstance(value, str) or not value.isascii() or not value.isalpha() or not value.isupper()
            or not positive(sequence["length"]) or len(value) != sequence["length"]
            or not positive(audit["entryVersion"]) or not positive(audit["sequenceVersion"])):
        raise ValueError("Recheck UniProtKB reference metadata")
    expected = {
        "entry_version": audit["entryVersion"], "sequence_version": audit["sequenceVersion"],
        "length": len(value), "sequence_sha256": hashlib.sha256(value.encode("ascii")).hexdigest(),
        "displayed": displayed,
    }
    if ("reference_isoform" in ref
            or encoded({k: ref[k] for k in expected if k in ref}) != encoded(expected)):
        raise ValueError("Recheck full reference metadata against the pinned UniProtKB entry")


def check_features(folder: Path, example: dict) -> None:
    """Recheck UniProtKB annotations for the aligned span against the pinned source."""
    accession = example["protein_reference"]["accession"]
    identifier = accession.removeprefix("UniProtKB:")
    filename = identifier + ".json"
    if filename not in example["source_sha256"]:
        raise ValueError("Missing UniProtKB source digest")
    inputs = snapshots(folder, {filename: example["source_sha256"][filename]})
    entry = json.loads(inputs[filename], object_pairs_hook=unique_keys)
    check_reference(entry, example["protein_reference"])
    span = example["assayed_protein"]["reference_span"]
    first, last = span
    observed = []
    for feature in entry["features"]:
        if feature["type"] != "Domain":
            continue
        location = feature["location"]
        start, end = location["start"], location["end"]
        if start["modifier"] != "EXACT" or end["modifier"] != "EXACT":
            raise ValueError("Reassess uncertain UniProtKB domain coordinates")
        left, right = start["value"], end["value"]
        width([left, right])
        if right > example["protein_reference"]["length"]:
            raise ValueError("Domain exceeds the protein reference")
        if left <= last and right >= first:
            observed.append((feature["description"], left, right))
    if sorted(observed) != sorted(DOMAINS[accession]):
        raise ValueError("Reassess domains overlapping the aligned protein segment")
    if accession == "UniProtKB:P68919":
        check_l25_study(example, entry)
        return
    if accession == "UniProtKB:P54041":
        check_s8_study(example, entry)
        return
    if accession == "UniProtKB:O29494":
        check_l7ae_study(example, entry)
        return
    if accession == "UniProtKB:Q14671":
        name = "PUM1"
        features = verify_pum1_example.check_repeats(entry, span)
    elif accession == "UniProtKB:P25339":
        name = "Puf4"
        check_puf4_study(example, entry)
        features = verify_puf4_example.check_repeats(entry, span)
    else:
        return
    saved = example["protein_reference"].get("features")
    if encoded({"features": saved}) != encoded({"features": features}):
        raise ValueError(f"{name} domain and repeat evidence differs from the pinned reference")


def positive(value) -> bool:
    return type(value) is int and value > 0


def width(span: list[int]) -> int:
    if (not isinstance(span, list) or len(span) != 2 or not all(map(positive, span))
            or span[0] > span[1]):
        raise ValueError("Invalid one-based inclusive span")
    return span[1] - span[0] + 1


def identity(example: dict, *, duplex: bool = False) -> tuple[str, str, str, str]:
    """Check the common fields without imposing one deposit's chain layout on the others."""
    study, ref = example["study"], example["protein_reference"]
    rna, protein = example["rna"], example["assayed_protein"]
    if (example["coordinates"] != "one-based inclusive" or not study["method"]
            or not ref["release"] or not positive(ref["entry_version"])
            or not positive(ref["sequence_version"]) or not positive(ref["length"])):
        raise ValueError("Check study, reference versions and coordinate convention")
    if rna["taxon"] is not None or rna["transcript"] is not None or protein["assayed_isoform"] is not None:
        raise ValueError("Reassess previously unresolved RNA or protein qualifiers")
    strands = rna.get("strands") if duplex else [rna]
    if (not isinstance(strands, list) or len(strands) != (2 if duplex else 1)
            or (not duplex and "strands" in rna)):
        raise ValueError("Recheck the number of RNA strands")
    for strand in strands:
        width(strand["label_span"])
    length = width(protein["reference_span"])
    changes = protein.get("differences", [])
    if (width(protein["label_span"]) != length or protein["reference_span"][1] > ref["length"]
            or not positive(protein["matched_residues"]) or not isinstance(changes, list)
            or protein["matched_residues"] + len(changes) != length):
        raise ValueError("Check aligned span and identity count")
    sources = example["source_sha256"]
    digests = [protein["segment_sha256"], ref["sequence_sha256"], *(s["sequence_sha256"] for s in strands)]
    if len(sources) < 3 or any(not re.fullmatch("[0-9a-f]{64}", d) for d in (*digests, *sources.values())):
        raise ValueError("Check sequence and source digests")
    return study["pmid"], study["doi"].casefold(), study["pdb"], ref["accession"]


def check_pum1_studies(first: dict, second: dict) -> None:
    """Compare these experiments while retaining the 1M8Y search-model dependency."""
    if ("search_model_pdb" in first["study"] or "search_model_source" in first["study"]
            or second["study"].get("search_model_pdb") != first["study"]["pdb"]
            or second["study"].get("search_model_source") != "PMC3063405"):
        raise ValueError("Recheck the molecular replacement search model")

    earlier, later = first["source_sha256"], second["source_sha256"]
    for shared in (verify_pum1_example.UNIPROT, verify_pum1_example.HEADER):
        if shared not in earlier or earlier[shared] != later.get(shared):
            raise ValueError("The PUM1 studies require the same UniProtKB source and header")
    for sources, checker in ((earlier, verify_pum1_example), (later, verify_pum1_erk2_example)):
        if checker.ARTICLE not in sources or checker.PDB not in sources:
            raise ValueError("Missing primary source for a PUM1 study")
    if verify_pum1_erk2_example.MANUSCRIPT not in later:
        raise ValueError("Missing primary source for the search model")
    if (earlier[verify_pum1_example.ARTICLE] == later[verify_pum1_erk2_example.ARTICLE]
            or earlier[verify_pum1_example.PDB] == later[verify_pum1_erk2_example.PDB]):
        raise ValueError("Repeated PUM1 paper or deposit")

    if encoded(first["protein_reference"]) != encoded(second["protein_reference"]):
        raise ValueError("PUM1 reference metadata differs between the two studies")
    for experiment in (first, second):
        protein = experiment["assayed_protein"]
        if (protein["reference_span"] != [828, 1176] or protein["matched_residues"] != 349
                or protein["segment_sha256"] != first["assayed_protein"]["segment_sha256"]):
            raise ValueError("Both PUM1 studies require the same matched protein segment")
    if first["rna"]["sequence_sha256"] == second["rna"]["sequence_sha256"]:
        raise ValueError("These PUM1 studies require different deposited RNAs")


# Freeze the reviewed multi-protein result independently of its source pins.
AAUAAA_SHA256 = "da68aaff6fd037193912c16a679ca354b1930854fa61d496160d9bc237bac184"


def distinct_study(study: dict, observed: dict) -> None:
    if any(study["pmid"] == pmid or study["doi"].casefold() == doi.casefold() or study["pdb"] == pdb
           for pmid, doi, pdb, _ in observed.values()):
        raise ValueError("Repeated study or structure")


def check_6dnh_assay(result: dict) -> None:
    """Keep the earlier experiment's evidence independent of the 8E3I assignment."""
    example = result["example"]
    name = verify_aauaaa_example.ASSAY
    if (encoded(result["format_version"]) != encoded(3)
            or example["study"]["pmid"] != "29208711" or example["study"]["pdb"] != "6DNH"
            or example["study"]["doi"] != "10.1073/pnas.1718723115"
            or example["source_sha256"].get(name) != verify_aauaaa_example.DIGESTS[name]):
        raise ValueError("Recheck 6DNH assay version and source")
    iso = verify_aauaaa_example.ISOFORM
    if example["source_sha256"].get(iso) != verify_aauaaa_example.DIGESTS[iso]:
        raise ValueError("Recheck 6DNH isoform FASTA pin")
    accessions = [p["protein_reference"]["accession"] for p in example["partners"]]
    if accessions != ["UniProtKB:Q10570", "UniProtKB:Q9C0J8", "UniProtKB:O95639"]:
        raise ValueError("Recheck 6DNH partner identities")
    for protein in example["partners"]:
        if protein["protein_reference"]["accession"] != "UniProtKB:O95639":
            if protein["assayed_isoform"] is not None or "isoform_evidence" in protein:
                raise ValueError("Recheck unresolved 6DNH partner isoforms")
            continue
        alignment = protein["alignment"]
        expected = {
            "source": "PMC5816196", "file": "PMC5816196.isoform.json",
            "results": "Results, Structure Determination",
            "methods": "Methods, Protein Expression and Purification", "absent_parent_span": [191, 215],
        }
        if (protein["chain"] != "C" or protein["gene"] != "CPSF4"
                or protein["assayed_isoform"] != "O95639-2"
                or encoded(protein.get("isoform_evidence")) != encoded(expected)
                or alignment["reference_isoform"] != "O95639-2"
                or alignment["isoform_source"] != "O95639-2.fasta"
                or encoded(alignment["reference_span"]) != encoded([1, 244])
                or encoded(alignment["label_span"]) != encoded([2, 245])
                or encoded(alignment["matched_residues"]) != encoded(244)
                or encoded(alignment["reference_length"]) != encoded(244)):
            raise ValueError("Recheck earlier assayed isoform against 6DNH evidence and alignment")
        digest = alignment.get("reference_sha256")
        if (not isinstance(digest, str) or not re.fullmatch(r"[0-9a-f]{64}", digest)
                or alignment.get("segment_sha256") != digest):
            raise ValueError("Recheck 6DNH isoform sequence digests")


def check_complex(folder: Path, observed: dict) -> dict:
    """Count 6DNH once. Its three references and the bound control are not studies."""
    check_workspace(folder)
    saved = folder / "assessment.json"
    check_file(saved)
    result = verify_aauaaa_example.run(folder, apply=False)
    payload = encoded(result)
    if saved.read_bytes() != payload:
        raise ValueError("Saved assessment differs from fresh replay for partner434")
    example = result["example"]
    study = example["study"]
    distinct_study(study, observed)
    partners = example["partners"]
    check_6dnh_assay(result)
    accessions = {p["protein_reference"]["accession"] for p in partners}
    if accessions.intersection(key[3] for key in observed.values()):
        raise ValueError("Recheck 6DNH partner identities")
    rna = example["rna"]
    if rna["synthetic"] is not True or rna["taxon"] is not None or rna["transcript"] is not None:
        raise ValueError("Reassess previously unresolved RNA qualifiers")
    assay, iso = verify_aauaaa_example.ASSAY, verify_aauaaa_example.ISOFORM
    source = snapshots(folder, {name: example["source_sha256"][name] for name in (assay, iso)})
    verify_aauaaa_example.assay_evidence(source[assay])
    for partner in partners:
        ref = partner["protein_reference"]
        name = ref["accession"].removeprefix("UniProtKB:") + ".json"
        if name not in example["source_sha256"]:
            raise ValueError("Missing 6DNH parent source digest")
        data = snapshots(folder, {name: example["source_sha256"][name]})
        entry = json.loads(data[name], object_pairs_hook=unique_keys)
        check_reference(entry, ref)
        if ref["accession"] == "UniProtKB:O95639":
            sequence = verify_aauaaa_example.isoform_sequence(entry, source[iso])
            expected = verify_aauaaa_example.digest(sequence)
            alignment = partner["alignment"]
            if alignment.get("reference_sha256") != expected or alignment.get("segment_sha256") != expected:
                raise ValueError("Recheck 6DNH isoform sequence digest against the FASTA")
    if hashlib.sha256(payload).hexdigest() != AAUAAA_SHA256:
        raise ValueError("Recheck the reviewed 6DNH assessment and control")
    return result


AUUAAA_SHA256 = "bfe10cdcc067f796457f73fe28a2f5ec4750f02c640efabd904e17e4fb5e23d4"


def check_variant(folder: Path, observed: dict, earlier: dict) -> dict:
    """Require a distinct experiment, even though the earlier control used the same deposit."""
    check_workspace(folder)
    path = folder / "assessment.json"
    check_file(path)
    result = verify_auuaaa_example.run(folder, apply=False)
    payload = encoded(result)
    if path.read_bytes() != payload:
        raise ValueError("Saved assessment differs from fresh replay for partner452")
    first, current = earlier["example"], result["example"]
    previous, study = first["study"], current["study"]
    distinct_study(study, observed)
    distinct_study(study, {"partner434": (previous["pmid"], previous["doi"], previous["pdb"], None)})
    rna = current["rna"]
    control = {k: study[k] for k in ("pdb", "revision", "pmid")}
    control.update({k: rna[k] for k in ("bound", "motif", "motif_span", "exact_aauaaa_match")})
    if (encoded(control) != encoded(earlier["control"]) or rna["bound"] is not True
            or rna["exact_aauaaa_match"] is not False or rna["motif"] != "AUUAAA"
            or rna["sequence_sha256"] == first["rna"]["sequence_sha256"]):
        raise ValueError("Recheck the bound variant against the original control")
    if (study["starting_model_pdb"] != previous["pdb"] or study["emdb"] != "EMD-27866"
            or rna["taxon"] is not None or rna["transcript"] is not None or rna["synthetic"] is not True):
        raise ValueError("Recheck 8E3I source and model provenance")
    sources = current["source_sha256"]
    for name in (verify_auuaaa_example.PDB, verify_auuaaa_example.ARTICLE, *verify_auuaaa_example.HEADERS):
        for key in (name, name + ".headers") if name in verify_auuaaa_example.HEADERS else (name,):
            if key not in sources or sources[key] != first["source_sha256"].get(key):
                raise ValueError("Different source versions for a shared input")
    check_6dnh_assay(earlier)
    # Match by accession. Label B in 6DNH and label B in 8E3I refer to different proteins.
    by_id = {p["protein_reference"]["accession"]: p for p in first["partners"]}
    partners = current["partners"]
    ids = [p["protein_reference"]["accession"] for p in partners]
    if len(ids) != 3 or set(ids) != by_id.keys() or set(ids).intersection(k[3] for k in observed.values()):
        raise ValueError("Recheck the three shared partner identities")
    expected = {
        "UniProtKB:Q10570": ("A", "A", "complex member", None),
        "UniProtKB:Q9C0J8": ("D", "B", "direct recognition", None),
        "UniProtKB:O95639": ("B", "C", "direct recognition", "O95639-2"),
    }
    for protein, key in zip(partners, ids, strict=True):
        old = by_id[key]
        if ((protein["chain"], protein["author_chain"], protein["role"], protein["assayed_isoform"])
                != expected[key] or protein["role_source"] != "PMID:" + study["pmid"]):
            raise ValueError("Recheck variant chains, roles and assayed isoform")
        if key == "UniProtKB:O95639":
            evidence = {"source": "PMC9745836", "figure": "1A", "absent_parent_span": [191, 215]}
            if encoded(protein.get("isoform_evidence")) != encoded(evidence):
                raise ValueError("Recheck independent 8E3I isoform evidence")
        elif "isoform_evidence" in protein:
            raise ValueError("Recheck unresolved 8E3I partner isoforms")
        ref = protein["protein_reference"]
        name = key.removeprefix("UniProtKB:") + ".json"
        entry = snapshots(folder, {name: sources[name]})
        check_reference(json.loads(entry[name], object_pairs_hook=unique_keys), ref)
        fields = ("reference_isoform", "reference_span", "reference_length", "reference_sha256",
                  "matched_residues", "segment_sha256", "isoform_source")
        if (encoded(ref) != encoded(old["protein_reference"])
                or any(encoded(protein["alignment"][k]) != encoded(old["alignment"][k]) for k in fields)):
            raise ValueError("Recheck repeated reference and aligned segment")
    if hashlib.sha256(payload).hexdigest() != AUUAAA_SHA256:
        raise ValueError("Recheck the reviewed 8E3I assessment")
    return result


CFIM25_SHA256 = "967d516d52095378acbb66ee01b890348b535a1e0b4a5de124fd9f9d6f156c82"


def check_cfim25(folder: Path, observed: dict, earlier: dict, variant: dict) -> None:
    """Two distinct deposit IDs share one citation and one protein reference."""
    check_workspace(folder)
    path = folder / "assessment.json"
    check_file(path)
    result = verify_cfim25_example.run(folder, apply=False)
    payload = encoded(result)
    if path.read_bytes() != payload:
        raise ValueError("Saved assessment differs from fresh replay for partner469")
    example = result["example"]
    study, deposits = example["study"], example["deposits"]
    previous = dict(observed)
    for complex_result in (earlier, variant):
        old = complex_result["example"]["study"]
        previous[old["pdb"]] = (old["pmid"], old["doi"], old["pdb"], None)
    for pdb in deposits:
        distinct_study({**study, "pdb": pdb}, previous)
    if ((study["pmid"], study["doi"]) != ("20479262", "10.1073/pnas.1000848107")
            or set(deposits) != {"3MDI", "3MDG"}):
        raise ValueError("Expected both CFIm25 deposits under one primary study")
    ref = example["protein_reference"]
    name = verify_cfim25_example.UNIPROT
    data = snapshots(folder, {name: example["source_sha256"][name]})
    check_reference(json.loads(data[name], object_pairs_hook=unique_keys), ref)
    if hashlib.sha256(payload).hexdigest() != CFIM25_SHA256:
        raise ValueError("Recheck the reviewed CFIm25 assessment")


def run(directory: Path) -> int:
    observed, examples, accessions = {}, {}, {}
    for name, (checker, version, revision, _) in STUDIES.items():
        folder = directory / name
        check_workspace(folder)
        saved = folder / "assessment.json"
        check_file(saved)
        result = checker.run(folder, apply=False)
        if saved.read_bytes() != encoded(result):
            raise ValueError(f"Saved assessment differs from fresh replay for {name}")
        if (type(result["format_version"]) is not int or result["format_version"] != version
                or result["example"]["study"]["revision"] != revision):
            raise ValueError(f"Reassess format or revision for {name}")
        if name == "partner226" and result["negative_control"]["pair_supported"] is not False:
            raise ValueError("RNAcompete preference cannot support a specific RNA partner")
        examples[name] = result["example"]
        observed[name] = identity(examples[name], duplex=name == "partner429")
        accessions.setdefault(observed[name][3], set()).add(name)
    # A paper, a sibling deposit or an assembly cannot add a second observation.
    if any(len({key[i] for key in observed.values()}) != len(observed) for i in range(3)):
        raise ValueError("Repeated study or structure")
    shared = {accession: names for accession, names in accessions.items() if len(names) > 1}
    if not shared:
        raise ValueError("Missing expected PUM1 accession match between 1M8Y and 3Q0N")
    if shared != {"UniProtKB:Q14671": {"partner368", "partner373"}}:
        raise ValueError("Repeated protein accession outside the reviewed PUM1 pair")
    if any(key != STUDIES[name][3] for name, key in observed.items()):
        raise ValueError("Replayed study does not match its pinned identity")
    for name, example in examples.items():
        check_features(directory / name, example)
    check_pum1_studies(examples["partner368"], examples["partner373"])
    earlier = check_complex(directory / "partner434", observed)
    variant = check_variant(directory / "partner452", observed, earlier)
    check_cfim25(directory / "partner469", observed, earlier, variant)
    return len(observed) + 3


def main(argv: list[str] | None = None) -> None:
    argparse.ArgumentParser(description=__doc__, allow_abbrev=False).parse_args(argv)
    count = run(DIRECTORY)
    print(f"Verified {count} private RNA–protein studies.")


if __name__ == "__main__":
    main()
