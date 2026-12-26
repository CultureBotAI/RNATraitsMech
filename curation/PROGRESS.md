# Source integration progress

Use the [ranked queue](source_queue.tsv) to choose the next source and
[tracker #36](https://github.com/CultureBotAI/RNATraitsMech/issues/36)
to follow work across pull requests. The [source survey](../research/rna-trait-sources-round1.md)
explains the priorities. Update the log below at each checkpoint. Keep
earlier results when a source changes.

**Next step** — [Check one Atlas loop against the wwPDB archive](https://github.com/CultureBotAI/RNATraitsMech/issues/42).
Review the proposed UNCG class before adding more Rfam motifs.
Follow [PR #39](https://github.com/CultureBotAI/RNATraitsMech/pull/39) for the first pilot.

## Priorities in queue order

| Rank | Sources | Current use or next check |
|---|---|---|
| 1–2 | PubMed, Sequence Ontology (SO) | In use. Check quotes against the primary source and check feature labels and ancestry. |
| 3 | Rfam motifs | [Manual lookup](RFAM_MOTIFS.md) for candidate classes. One proposal awaits human review. |
| 4–5 | RNA 3D Motif Atlas, wwPDB archive | Trace loop `HL_2R8S_001` to 2R8S residues. Preserve author and label chain IDs. Count the observation once. |
| 6–7 | Rfam families and clans, RNAcentral | Pin a comparative alignment. Distinguish family membership, sequence identity and taxon. |
| 8–9 | Gene Ontology, RNA Mapping Database | Check which RNA was assayed. Reject joins based on a shared construct name alone. |
| 10–12 | NAKB RNA Basepair Catalog, Ribocentre, Ribocentre-switch | Check reuse terms and trace geometry, catalysis and ligand recognition to direct evidence. |
| 13–15 | ATtRACT, oRNAment, MirGeneDB | Distinguish binding preferences, predicted sites and mature RNA products. Resolve transcript or locus identity. |
| 16–19 | bpRNA-1m, RNA3DB, MODOMICS, GENCODE human | Trace reused observations, settle how to represent modifications and verify transcript coordinates. |
| 20 | RNA Ontology | Retired from selection. Retain inactive identifiers for historical lookup only. |

## Integration log

| Date (UTC) | Work | Result | Still open |
|---|---|---|---|
| 2026-12-26 | [Rfam 15.2 pilot #38](https://github.com/CultureBotAI/RNATraitsMech/issues/38) | Checked two of 34 motif accessions. Kept the existing [GNRA](../data/traits/gnra_tetraloop.yaml) UUID and proposed [UNCG](../data/traits/uncg_tetraloop.yaml). [Procedure and checks](RFAM_MOTIFS.md) | [Human review of class boundaries](https://github.com/CultureBotAI/RNATraitsMech/issues/3). The other 32 models remain outside this pilot. |

For each new row, link the issue, source version, procedure and validation
results. Name the next decision. A procedure becomes active on merge.
Each proposed class needs its own scientific review.

## Before scaling

For each file, [verify the source and reuse terms](https://github.com/CultureBotAI/RNATraitsMech/issues/4)
for the intended use. Record the release, resolved URL, retrieval time,
file media type, size, SHA-256 and extraction rule. Capture the HTTP
Content-Type separately when available. Stop if reuse terms are unclear.

Before a larger download, test a missing file, changed bytes and an
unexpected record ID. Verify that each failure stops the import before
any record is written. Record the outcomes with the source version, as
in the [Rfam pilot](RFAM_MOTIFS.md#test-the-inputs-before-scaling).

Before importing individual examples, test the
[occurrence model](https://github.com/CultureBotAI/RNATraitsMech/issues/2)
with ranks 4–5. Reproduce the residue mapping and reject a match to the
rank 9 RNA Mapping Database construct `TRP4P6_R1J_0000` based on name
alone. A repeat run should add no duplicate.
