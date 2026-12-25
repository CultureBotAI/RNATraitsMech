# RNATraitsMech

RNATraitsMech describes reusable RNA sequence, structure and function traits. Each record explains how to recognize the trait and cites evidence for its definition.

Start with the [records](records/index.html). The three pilot proposals
show why identifying a tetraloop, recognizing a sequence in that loop and
observing its fold are separate claims. A curator can support one of these
claims while leaving the others open.

- **One file per RNA trait**, validated against a
  [LinkML schema](elements/index.md).
- **Standard vocabulary.** Records bind terms from established ontologies,
  and each term's identifier and label are checked against the ontology.
- **Every claim has a source.** Each claim cites a paper and quotes it word
  for word, and a program checks that the quote is really in the paper.
- **A full history.** Every change records who made it, human or AI, and why.
- **People review.** Changes arrive as pull requests, and people accept them.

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
| [Downloads](downloads.md) | The records in every format this Mech exports |
| [Workflows](WORKFLOWS.md) | The automation that checks and curates the records |

## Download

- Records: the [repository](https://github.com/CultureBotAI/RNATraitsMech/tree/main/data/traits), or [downloads](downloads.md) in every format RNATraitsMech exports.
- Schema: [rnatraitsmech.yaml](schema/rnatraitsmech.yaml) with its imports merged, and [JSON Schema](schema/rnatraitsmech.schema.json).

## What the checks do not check

Validation checks that citations exist, quotes are exact, and ontology
terms are real. It does not check that the science is right. Treat
RNATraitsMech as a curated draft reviewed by people, not as an authority.

## Contribute and cite

Issues and reviews are welcome on
[GitHub](https://github.com/CultureBotAI/RNATraitsMech). See
[CONTRIBUTING.md](https://github.com/CultureBotAI/RNATraitsMech/blob/main/CONTRIBUTING.md).

Records are released under CC-BY-4.0. Code is released under
BSD-3-Clause.
