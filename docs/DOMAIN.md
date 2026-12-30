# What counts as an RNA trait?

One record describes a reusable property of RNA. A curator should be able to
decide whether two independent observations illustrate the same trait by
reading its definition. Merge synonyms when the membership test is the same.
Split a subtype when a distinct, supported criterion changes membership.

Consider a four-nucleotide hairpin loop. Counting its residues establishes a
tetraloop. Reading the residues also lets us ask whether the loop matches the
GNRA pattern. Determining the three-dimensional turn requires a structural
observation. A sequence alone cannot settle all three questions
([Bottaro and Lindorff-Larsen](https://pubmed.ncbi.nlm.nih.gov/28673616/),
[loop conformations](https://pubmed.ncbi.nlm.nih.gov/27999116/)).

A particular transcript, its coordinates in one assembly and an RNA family
accession each describe something different. Keep these as research leads
until the occurrence and release model in the [roadmap](ROADMAP.md) is ready.
Protein traits belong in [ProteinTraitsMech](https://github.com/CultureBotAI/proteintraitsmech).
A disease mechanism involving an RNA belongs in [DisMech](https://github.com/monarch-initiative/dismech).

## Curation dates

Each record-level curation event needs an ISO-8601 timestamp. The year must
be between 2000 and 2099 so that a typo such as 2206 fails validation.
The limit applies to the time of curation. It leaves publication dates and
the shared session history schema unchanged.

## Tetraloop terminology

[Sequence Ontology’s tetraloop term (SO:0001008)](https://sequenceontology.org/browser/current_release/term/SO%3A0001008/)
specifies four loop nucleotides without hydrogen bonds. RNATraitsMech
counts the four positions in the hairpin loop even when its nucleotides
form hydrogen bonds with one another. We use SO:0001008 as a related
feature and leave exact and hierarchical mappings unset in both directions.

GNRA and UNCG describe sequences. A sequence match alone cannot establish
a U-turn or a Z-turn. [D’Ascenzo et al. (2017), Figure 1A and 1C](https://pmc.ncbi.nlm.nih.gov/articles/PMC5311481/#DASCENZORNA059097F1)
show a GAAA loop with a U-turn and a UCCG loop with a Z-turn. The first
and fourth residues form a base pair in each example. A [survey of
experimental structures](https://pubmed.ncbi.nlm.nih.gov/28673616/)
found GNRA and UNCG sequences in other folds.

## Identity and representation

Use one file per class under `data/traits/`. The template writer derives
the filename from the name and assigns a stable `rnatraitsmech:<uuid>`.
Preserve the ID across renames. SO describes sequence features and GO
describes activities. Neither serves as a universal identity system here.
Describe each external term in its own role. Even a close label match
requires review before asserting equivalence.

The five axes follow the representation rule in
[ProteinTraitsMech](https://github.com/CultureBotAI/proteintraitsmech/blob/43bcadc0d42e1f1b1f6c8e33c3294fe9cd528072/README.md).
Curators select one axis and one category from the defining criterion.

| Question | Axis | Categories |
|---|---|---|
| Can the pattern be recognized from sequence alone? | SEQUENCE | SEQ_MOTIF |
| Is a conformation, arrangement or contact required? | STRUCTURE | STRUCT_SECONDARY, STRUCT_TERTIARY |
| Are both sequence and structural context required? | SEQUENCE_STRUCTURE | MIXED_MOTIF |
| Does membership require evidence of an activity? | FUNCTION | FUNC_CATALYSIS, FUNC_BINDING |
| Does the definition require comparison across lineages? | EVOLUTION | EVO_CONSERVATION |

A sequence motif found in a structured molecule still belongs on SEQUENCE
if its definition only requires the sequence. The GNRA tetraloop belongs on
SEQUENCE_STRUCTURE because a matching string outside a loop fails its definition.

## What a curator supplies

| Field | How to use it |
|---|---|
| `id`, `name`, `description` | Give one stable local identifier, a unique display name and a testable definition. The corresponding ProteinTraitsMech fields are `identifier`, `label` and `definition`. |
| `description_evidence` | For a proposal, include at least one supporting reference with a short exact excerpt. Explain what the observation establishes and what remains uncertain. |
| `sequence_features` | Record zero or more features under SO:0000110. Keep the local criterion in `preferred_term`. Explain differences from the ontology definition in `notes`. |
| `molecular_functions` | Record zero or more experimentally supported activities under GO:0003674, such as binding (GO:0005488). A feature name alone cannot establish activity. |
| `mappings` | Use an explicit SKOS predicate, target CURIE, SEMAPV justification and supporting evidence for each correspondence. For example, use `skos:broadMatch` when the target is broader. A descriptor does not itself assert a mapping. |
| `mechanisms` | Optional named steps. Every directed downstream edge must point to a node in the same record and carry supporting evidence for that causal step. Co-occurrence alone is insufficient. |
| `discussions` and `datasets` | Use the shared classes for unresolved questions and public dataset provenance. A contextual citation can omit its support direction. Supplementary cell locators remain blocked pending a reviewed extraction catalog. |
| `status` and `curation_history` | Start at DRAFT. Attach claim evidence before PROPOSED. Only a person may set REVIEWED with a human REVIEW event. Preserve retired IDs as DEPRECATED. Log each session separately in `history/`. |

For each feature, activity or mapping on a proposal, attach evidence to
the item itself. The reference validator checks quoted words. Reviewers
judge whether the words support the claim and how far it generalizes.

Record events in chronological order with a named curator and a time
zone on each timestamp. The final event on a reviewed record must be a
human `REVIEW` with `llm_assisted: false` and no model field. Its UTC date
must cover the last update. A later edit returns the record to `PROPOSED`.
These checks establish consistency of the recorded history. A person still
needs to verify who performed the review.

## Sources and exchange

Read the [curation guide](CURATION.md) and the ranked
[source queue](https://github.com/CultureBotAI/RNATraitsMech/blob/main/curation/source_queue.tsv).
Start with a primary paper, check the abstract and verify ontology labels
and ancestry. Keep research files outside Git. Unknown reuse terms preclude
bulk redistribution. A sibling's record is a lead, never proof of an RNA trait.

The canonical record is YAML. JSON and RDF preserve the complete record.
The default KGX projection retains the status of each trait. Only proposed
and reviewed records contribute `biolink:related_to` edges to bound descriptor
terms. Each edge carries the record status. The same status rule applies to
explicit mappings in SSSOM, which carry the status in the comment column.
KGX association evidence and SSSOM citation links include only `SUPPORT`
and `PARTIAL` citations. The canonical record keeps contrary evidence too.
Neither projection asserts that a protein binds a particular RNA.
