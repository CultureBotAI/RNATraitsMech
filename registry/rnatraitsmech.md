---
# Draft MechRegistry entry. Copy to mech/rnatraitsmech/rnatraitsmech.md in
# https://github.com/monarch-initiative/mechregistry, update the counts, run
# `uv run mechregistry validate`, and open a pull request. The `register-mech`
# skill in mechmaker does this.
id: rnatraitsmech
category: Mech
layout: mech_detail
name: RNATraitsMech
synonyms:
  - RNA traits and their evidence
description: >-
  RNATraitsMech describes reusable RNA sequence, structure and function traits. Each record explains how to recognize the trait and cites evidence for its definition.
activity_status: active
maturity: seeded
homepage_url: https://github.com/CultureBotAI/RNATraitsMech
repository: https://github.com/CultureBotAI/RNATraitsMech
schema_url: https://github.com/CultureBotAI/RNATraitsMech/blob/main/src/rnatraitsmech/schema/rnatraitsmech.yaml
collection:
  - x-mech-suite
domains:
  - biomedical
  - genomics
record_type: a reusable RNA trait class
record_count: 3
record_count_date: 2026-12-25
record_count_source:
  path: data/traits
  pattern: "*.yaml"
record_identifier_policy: >-
  Each class has a stable rnatraitsmech UUID. External identifiers
  belong to descriptive terms or evidenced mappings.
identifier_prefix: rnatraitsmech
ontologies:
  - SO
data_sources:
  - name: PubMed
    url: https://pubmed.ncbi.nlm.nih.gov/
    relation_type: prov:hadPrimarySource
    description: Evidence snippets are verbatim quotes, checked against the cached source.
  - name: Sequence Ontology
    url: https://www.sequenceontology.org/
    relation_type: prov:hadPrimarySource
    description: Sequence feature descriptors bind terms checked through OLS.
license:
  id: https://creativecommons.org/licenses/by/4.0/
  label: CC BY 4.0
  spdx_id: CC-BY-4.0
code_license:
  id: https://opensource.org/license/bsd-3-clause
  label: BSD-3-Clause
  spdx_id: BSD-3-Clause
curation:
  agent_curated: true
  human_review: pull_request
  agents:
    - Codex
  evidence_policy: >-
    Every claim cites a source with a verbatim quote. linkml-reference-validator
    fetches the source and checks that the quote appears in it.
  validation:
    - schema
    - ontology_terms
    - references
  curation_history: true
features:
  - evidence_snippets
  - ontology_grounding
  - append_only_history
  - knowledge_gaps
disclaimer: >-
  RNATraitsMech is AI-curated. Automated validation checks that citations
  exist, quoted snippets are exact, and ontology terms are real. It does not
  check scientific correctness.
contacts:
  - category: Organization
    label: CultureBotAI
    contact_details:
      - contact_type: github
        value: CultureBotAI
products:
  - id: rnatraitsmech.records
    category: RecordCorpus
    name: RNA trait records
    description: One YAML file per RNA trait in data/traits, validated against the RNATraitsMech LinkML schema.
    product_url: https://github.com/CultureBotAI/RNATraitsMech/tree/main/data/traits
    format: yaml
  - id: rnatraitsmech.schema
    category: DataModelProduct
    name: RNATraitsMech LinkML schema
    product_url: https://github.com/CultureBotAI/RNATraitsMech/blob/main/src/rnatraitsmech/schema/rnatraitsmech.yaml
    format: linkml
    compatibility:
      - linkml
      - mech_shared
cross_references:
  - target: dismech
    relation: follows_pattern_of
  - target: proteintraitsmech
    relation: sibling_of
    description: The two projects use the same five representation axes for trait classes.
creation_date: 2026-12-25
last_modified_date: 2026-12-25
---
The December 2026 pilot separates loop topology, a sequence pattern in
that context and a three-dimensional conformation. All three records await
human review.
