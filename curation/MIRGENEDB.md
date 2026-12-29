# MirGeneDB and the identity of a mature microRNA

[Issue #117](https://github.com/CultureBotAI/RNATraitsMech/issues/117)
covers rank 15. In this [MirGeneDB 3.0](https://mirgenedb.org/) example,
**a mature accession cannot identify the locus that produced the RNA**.
Two human MIR-1 loci share a 3p accession. The same pattern occurs
in mouse with a different accession. Each locus has its own precursor.

This procedure uses catalogue annotations for manual discovery. It adds
no trait or mapping. A catalogue cross-reference supplies no independent
experiment, expression measurement or evidence of a shared function.

## Follow one family across two species

1. Use the [human](https://www.mirgenedb.org/browse/hsa) and
   [mouse](https://www.mirgenedb.org/browse/mmu) tables. Find MIR-1
   and select P1 and P3 in each. Keep the assembly, chromosome, interval,
   strand and MirGeneDB ID together. The sample excludes P2 and does
   not estimate family size.
2. Open the four catalogue entries below and check their precursor
   aliases against the linked miRBase hairpins. The P numbers and the
   miRBase suffixes follow different naming systems. Verify the
   chromosome, strand and 5p alias on each MirGeneDB page. The
   star designation follows MirGeneDB. “No alias” describes the
   missing field in its GFF, even if miRBase lists a candidate.
3. Follow the miRBase mature record to its hairpins. In this sample
   the same mature record links to two distinct hairpins within each
   species. Count those links separately while retaining one mature
   accession per species. Avoid assigning a read or a functional claim
   to a particular locus from that accession alone.

| Assembly | MirGeneDB locus | Chromosome and strand | miRBase hairpin | MirGeneDB 5p star alias | miRBase mature 3p |
|---|---|---|---|---|---|
| Human hg38 | [Hsa-Mir-1-P1](https://www.mirgenedb.org/show/hsa/Mir-1-P1) | chr18 − | [MI0000437](https://www.mirbase.org/hairpin/MI0000437) | No alias | [MIMAT0000416](https://mirbase.org/mature/MIMAT0000416?acc=MIMAT0000416) |
| Human hg38 | [Hsa-Mir-1-P3](https://www.mirgenedb.org/show/hsa/Mir-1-P3) | chr20 + | [MI0000651](https://www.mirbase.org/hairpin/MI0000651) | [MIMAT0031892](https://www.mirbase.org/mature/MIMAT0031892) | [MIMAT0000416](https://mirbase.org/mature/MIMAT0000416?acc=MIMAT0000416) |
| Mouse mm10 | [Mmu-Mir-1-P1](https://www.mirgenedb.org/show/mmu/Mir-1-P1) | chr18 − | [MI0000652](https://www.mirbase.org/hairpin/MI0000652) | [MIMAT0017047](https://www.mirbase.org/mature/MIMAT0017047) | [MIMAT0000123](https://mirbase.org/mature/MIMAT0000123?acc=MIMAT0000123) |
| Mouse mm10 | [Mmu-Mir-1-P3](https://www.mirgenedb.org/show/mmu/Mir-1-P3) | chr2 + | [MI0000139](https://www.mirbase.org/hairpin/MI0000139) | [MIMAT0016979](https://www.mirbase.org/mature/MIMAT0016979) | [MIMAT0000123](https://mirbase.org/mature/MIMAT0000123?acc=MIMAT0000123) |

### Keep the provider's arm and role labels

The [download page](https://mirgenedb.org/download) separates arm,
mature and star products, and offers precursors with and without
flanks. Here the 5p feature carries a star and the 3p feature is
the mature product in all four entries. Other microRNAs can have
different roles on those arms. A shared alias does not establish
identical precursor boundaries, sequence identity or orthology.

The human P1 record illustrates a second distinction. Its GFF includes
a 5p star feature without an `Alias`. Its MirGeneDB entry displays
`None` for the accession. The miRBase hairpin lists
[MIMAT0060794](https://www.mirbase.org/mature/MIMAT0060794) on the 5p
arm. Preserve the missing MirGeneDB cross-reference. Before attaching
the miRBase ID, compare release history, product boundaries and annotation
criteria in [#118](https://github.com/CultureBotAI/RNATraitsMech/issues/118).
The two resources can use different product labels.

## Check the coordinates privately

On 2026-12-28 UTC we obtained the two genomic coordinate files linked
by the download page. We checked the human file first, including its
byte size, release header, assembly and selected feature identifiers.
Only then did we retrieve the mouse file. Keep both files and the
assessment under `.temp/mirgene117/` outside Git and public outputs.
Review the [source terms](SOURCE_RIGHTS.md) before wider use.

| File and resolved URL | Retrieved UTC | HTTP type | File type | Bytes | SHA-256 |
|---|---|---|---|---:|---|
| [hsa.gff](https://mirgenedb.org/gff/hsa?all=1&sort=pos) | 22:06:58 | text/plain, UTF-8 | text/plain, ASCII | 119486 | `ac63d3d39f14ae5de0cf1ceaa66fe8c80b7235ae93fb00fad19da36012b1ea62` |
| [mmu.gff](https://mirgenedb.org/gff/mmu?all=1&sort=pos) | 22:07:31 | text/plain, UTF-8 | text/plain, ASCII | 94823 | `2a8b09ad296d989e7a9da39f4a19a707297e07ed2d800ccc361d725531e1d204` |

The private library identifiers are `source:mirgenedb:v3-hsa-all-pos-gff`
and `source:mirgenedb:v3-mmu-all-pos-gff`. The URLs can change in place.
Review any new bytes as a separate snapshot.

After `just install`, run from the repository root.

```bash
just verify-mirgenedb
just verify-mirgenedb --apply
just test -q tests/test_mirgenedb.py
```

The [offline checker](../scripts/adhoc/verify_mirgenedb.py) verifies
each digest, the GFF3 and release headers and the species-specific
assembly. Interpret the [GFF3 coordinates](https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md)
as one-based and inclusive. Select the full locus prefix and the
`_pre`, `_5p*` and `_3p` suffixes. Require one of each and check the
feature types, aliases and strand. A selected alias at an unexpected
locus stops the check for review.

Both arms lie inside each selected precursor and meet its outer
ends. The 5p arm occupies the lower genomic coordinates on the plus
strand and the higher ones on the minus strand. These boundary checks
apply only to the selected examples. The checker reads no sequences
and does not fetch or validate the live catalogue pages. Repeat the
miRBase and MirGeneDB page checks manually when the sources change.

The first command prints a summary. Only `--apply` saves
`assessment.json`. It contains counts, assembly names, digests and
the scope of the decision. A second run preserved the file's checksum
and inode. A conflicting result stops the run.
