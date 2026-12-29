# Does pseudouridine define an RNA trait?

**Keep pseudouridine as an external chemical reference.** This is the
recommendation for [curator review under #141](https://github.com/CultureBotAI/RNATraitsMech/issues/141). The current
model has no category for chemical state alone. Keep the distinction
between a chemical entity, a property of RNA and a measurement on a
particular sample. This assessment adds no class, mapping or site.

## What would count as a member?

Consider the candidate property **an RNA molecule contains at least one
pseudouridine residue (Ψ)**. The residue must be part of the chain. The ordinary reference sequence alone cannot
establish that chemical state. Require primary evidence that distinguishes
Ψ from uridine and assigns it to the RNA in question. Record the sample
and the level at which the measurement was made.

| Evidence | Decision |
|---|---|
| [MODOMICS 118](https://modomics.genesilico.pl/modomics/modifications/118/) names the free nucleoside pseudouridine. | Use it to identify the chemical form. It cannot establish incorporation into RNA. |
| [MODOMICS 185](https://modomics.genesilico.pl/modomics/modifications/185/) names the nucleotide pseudouridine 5′-monophosphate. | Keep its ID separate from 118 despite their [shared abbreviation](MODOMICS.md). Neither ID identifies a polymer residue at a position. |
| A sample contains Ψ but the measurement does not distinguish the RNAs in it. | Leave membership of each particular RNA unresolved. |
| A study assigns Ψ to a residue of a named RNA in a sample. | This supports the presence of modified RNA in that sample. Preserve the study’s scope and uncertainty. |
| A modifying enzyme has a known activity. | Keep the activity with the enzyme. Its annotation alone establishes neither modification of a particular substrate nor catalytic activity of that RNA. |

## Primary evidence from human 5.8S rRNA

[Taoka et al. (2018)](https://doi.org/10.1093/nar/gky811) report
quantitative mass spectrometry of human ribosomal RNAs from TK6 cells.
In [Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC6182160/#tbl1),
read the **first group of four columns** and footnote a. The authors use
Ψ for pseudouridine. They report **60% at position 55** and **61% at
position 69** of 5.8S rRNA, using the paper’s numbering.

The second table note gives an expected standard deviation of about
2% based on prior measurements. It supplies no separate error estimate
for either site. The gap of one percentage point alone does not establish
a biological difference.

The two site estimates come from a single study. They establish that
the sample included 5.8S rRNA bearing Ψ. They do not identify
which molecules carried both residues or give the
fraction carrying at least one. Neither percentage describes all human
5.8S rRNA. A biological effect would require separate evidence.

Keep the two positions in the literature review. Before proposing a
[versioned occurrence](https://github.com/CultureBotAI/RNATraitsMech/issues/2),
document the RNA accession and version, organism, sample, coordinate
convention and correspondence to the paper’s positions. Retain the
measurement and its uncertainty per site. The review does not assign
an accession or create a supplementary evidence locator.

## Fit with the current model

The [domain model](../docs/DOMAIN.md) shares five representation axes
with ProteinTraitsMech. The [RNA schema](../src/rnatraitsmech/schema/rnatraitsmech.yaml)
has seven categories. A modified residue alone establishes no recurring
sequence pattern, structural arrangement, mixed motif, RNA activity
or comparison across lineages. Calling it a motif or catalytic
activity would change the membership test.

Keep the chemical references in this guidance. The current record uses
a local UUID for identity and supports sequence features bound to SO
and molecular functions bound to GO. A MODOMICS ID cannot substitute
for any of those identifiers. The lookup alone warrants no equivalence
claim. Leave the [shared X-Mech files](../docs/XMECH.md) unchanged.

## Checks for a future extension

Revisit the candidate under [class review](https://github.com/CultureBotAI/RNATraitsMech/issues/3)
if a curator needs to classify RNAs by measured residue state. Decide
whether to describe that state on an occurrence or add a reusable
property before changing the schema.

| Area | Tests to require before accepting an extension |
|---|---|
| Identity and membership | Preserve UUID and axis/category checks. Reject either chemical ID as a class ID. Distinguish an RNA with a measured residue from free compounds, a sequence alone and an unassigned pooled signal. |
| [Claim validation](../src/rnatraitsmech/validate.py) | Test direct `SUPPORT` on the definition and each new chemical claim for proposed or reviewed records. A new slot needs its own check. Reject missing support and a transfer of enzyme activity to the substrate. Validate any quote against its cited source. |
| [KGX](../conf/kgx.yaml) and [SSSOM](../src/rnatraitsmech/mappings.py) | Check that a chemical lookup produces no implicit edge or mapping. Exercise any agreed projection with active and inactive records. Require explicit, justified mappings and check evidence references on export. |
| [Exports](../tests/test_export.py) and [release](../tests/test_release_check.py) | Check prefix declarations, round trips and preservation of evidence and uncertainty. Test that raw files and private assessments stay out of public outputs. Recheck the [rights hold](SOURCE_RIGHTS.md) before distribution. |

## Recheck the sources

The [MODOMICS lookup](MODOMICS.md) reproduced the saved assessment
on M5. The PubMed cache contains the abstract. The site values come
from the versioned article XML, table ID `tbl1`, read alongside the
Results. This is a manual reading of the article. The reference
validator did not validate table cells.

| Private source and library key | Retrieved on 2026-12-29 UTC | Bytes | SHA-256 |
|---|---|---:|---|
| [PubMed](https://pubmed.ncbi.nlm.nih.gov/30202881/), `pmid:30202881` (abstract) via `just fetch-reference PMID:30202881` | 07:13:47 | 2,494 | `225a52543e916f6ede44fc9e65c7ae86d205e0dbe29950ec2559aeec8536c4ce` |
| [PMC6182160.1 XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC6182160.1/PMC6182160.1.xml), `doi:10.1093/nar/gky811` (fulltext) | 07:14:37 | 157,992 | `18d6d856fe66dec307594f5d867cb1fa83824378ff0ce2c41ca03dd5550723d6` |

The saved abstract matched its library object before the XML retrieval.
The XML also matched its library object. The [credits and source
rights](SOURCE_RIGHTS.md) distinguish the paper from the database.
