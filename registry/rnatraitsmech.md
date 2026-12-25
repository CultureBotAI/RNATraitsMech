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
record_type: a RNA trait
record_count: 0
record_count_date: 2026-12-25
record_identifier_policy: >-
  Records take a stable identifier from a source when one names them
  uniquely, otherwise a minted rnatraitsmech:<uuid> CURIE.
identifier_prefix: rnatraitsmech
ontologies:
  - GO
  - SO
data_sources:
  - name: PubMed
    url: https://pubmed.ncbi.nlm.nih.gov/
    relation_type: prov:hadPrimarySource
    description: Evidence snippets are verbatim quotes, checked against the cached source.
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
    - Claude Code
  evidence_policy: >-
    Every claim cites a source with a verbatim quote. linkml-reference-validator
    fetches the source and checks that the quote appears in it.
  validation:
    - schema
    - ontology_terms
    - references
  curation_history: true
features:
  - causal_mechanism_graphs
  - evidence_snippets
  - ontology_grounding
  - append_only_history
  - knowledge_gaps
  - static_browser
disclaimer: >-
  RNATraitsMech is AI-curated. Automated validation checks that citations
  exist, quoted snippets are exact, and ontology terms are real. It does not
  check scientific correctness.
contacts:
  - category: Individual
    label: RNATraitsMech contributors
    contact_details:
      - contact_type: github
        value: CultureBotAI
products:
  - id: rnatraitsmech.records
    category: RecordCorpus
    name: Rna trait records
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
creation_date: 2026-12-25
last_modified_date: 2026-12-25
---
RNATraitsMech was created with mechmaker. It holds no records yet.
