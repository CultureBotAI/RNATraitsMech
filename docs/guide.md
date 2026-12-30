# A guide to RNA traits

RNATraitsMech describes reusable RNA sequence, structure and function traits. Each record explains how to recognize the trait and cites evidence for its definition.

[Browse the RNA traits](records/index.html) · [See current counts and review status](corpus.md)

**Proposed records await human review.** Follow the
[scientific review](https://github.com/CultureBotAI/RNATraitsMech/issues/3)
or [read the publication roadmap](ROADMAP.md).

## How to read a loop record

An RNA tetraloop is a hairpin loop with four nucleotides. The GNRA and UNCG
records each add a sequence requirement. A separate question is whether someone observed a
specific three-dimensional turn. The RNA Z-turn record describes the evidence
for that claim. A sequence match alone leaves the fold unresolved.

## Explore

| | |
|---|---|
| [Records](records/index.html) | Browse every RNA trait record |
| [The domain](DOMAIN.md) | What a record is, how records are keyed, what they contain |
| [Curation](CURATION.md) | How records are written and checked |
| [Roadmap](ROADMAP.md) | Decisions about scientific review, source rights and fleet enrollment |
| [Schema](elements/index.md) | Every class, slot and enum, with diagrams |
| [Record structure](structure.md) | Everything a record can contain, in one diagram |
| [Corpus](corpus.md) | How many records there are, and in what state |
| [Export formats](downloads.md) | How to generate the files locally |
| [Workflows](WORKFLOWS.md) | The automation that checks and curates the records |

## Download

The repository contains the [original YAML records](https://github.com/CultureBotAI/RNATraitsMech/tree/main/data/traits).
Run `just export` in a checkout to generate the [other formats](downloads.md).
Download the [merged LinkML schema](schema/rnatraitsmech.yaml) or [JSON Schema](schema/rnatraitsmech.schema.json) directly.

## Evidence and review

The validators check identifiers, citations and quoted passages.
People assess whether the evidence supports each definition. This site
links to the cited publications and shows the curators' explanations.
Source excerpts, pilot observations and data bundles stay outside the
published site while [source review](https://github.com/CultureBotAI/RNATraitsMech/issues/4) continues.

## Source credits

The [Sequence Ontology project](https://obofoundry.org/ontology/so.html)
provides the term [tetraloop (SO:0001008)](https://bioregistry.io/SO:0001008)
under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
The [SO definition](https://sequenceontology.org/browser/current_release/term/SO%3A0001008/)
includes a hydrogen-bonding restriction. Our criterion counts four
nucleotides in the hairpin loop even when they form hydrogen bonds with
one another. We use the SO term as a related feature and
[explain the difference](DOMAIN.md#tetraloop-terminology).

Two other Sequence Ontology terms describe broader features.
The [AAUAAA hexamer](records/records/aauaaa_hexamer.html) uses
[`nucleotide_motif` (SO:0000714)](https://bioregistry.io/SO:0000714).
The [small-subunit rRNA proposal](records/records/invariant_small_subunit_rrna_nucleotide.html)
uses [`nc_conserved_region` (SO:0000334)](https://bioregistry.io/SO:0000334)
and requires the same nucleotide in one column of a specified alignment.

The [Gene Ontology Consortium](https://geneontology.org/docs/go-citation-policy/)
provides [ribonuclease P activity (GO:0004526)](https://bioregistry.io/GO:0004526)
under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
The term describes the reaction. The [RNA activity proposal](records/records/rna_catalyzed_ribonuclease_p_activity.html)
also requires experimental evidence that RNA alone catalyzes the reaction
under a tested condition in vitro.
The term [comparison](https://github.com/CultureBotAI/RNATraitsMech/blob/main/curation/GO_ACTIVITY.md#check-the-ontology)
used the 2026-08-05 GO release. The record’s cached label check used
OLS, which did not record a release identifier in the cache.

[Rfam 15.2](https://rfam.org/downloads) supplied the candidate motif
[RM00029](https://rfam.org/motif/RM00029) under
[CC0](https://creativecommons.org/publicdomain/zero/1.0/).
The [UNCG definition](records/records/uncg_tetraloop.html) cites the
primary paper. The accession identifies the candidate without claiming
an observed occurrence.

The [source credits and release checks](https://github.com/CultureBotAI/RNATraitsMech/blob/main/curation/SOURCE_RIGHTS.md)
list the authors and publications behind the proposed definitions.

## Contribute and cite

Issues and reviews are welcome on
[GitHub](https://github.com/CultureBotAI/RNATraitsMech). See
[CONTRIBUTING.md](https://github.com/CultureBotAI/RNATraitsMech/blob/main/CONTRIBUTING.md).

Original curation uses CC BY 4.0 and project code uses BSD-3-Clause.
Quoted passages, imported terms and shared modules retain their own terms.
See the [data license](https://github.com/CultureBotAI/RNATraitsMech/blob/main/LICENSE-data.md).
