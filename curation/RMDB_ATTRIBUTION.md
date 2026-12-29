# Which sample does the R1J accession identify?

**Decision, 2026-12-28 UTC.** Keep [the measurement](RMDB_MEASUREMENT.md)
with `TRP4P6_R1J_0000` version 2. The two deposits differ at the second
loop base. The published table gives both the same description.
[Issue #87](https://github.com/CultureBotAI/RNATraitsMech/issues/87)
remains open because the intended publication sample is unresolved.
Do not treat the accessions as aliases, transfer values to C72 or
[2R8S](ATLAS_2R8S.md), or cite the paper as confirmation of R1J identity.

## Evidence for each label

[Watkins et al. (2018)](https://www.science.org/doi/10.1126/sciadv.aar5316)
list the accessions under **Chemical mapping**. The publisher and
[PMC table Ta](https://pmc.ncbi.nlm.nih.gov/articles/PMC5969821/#Ta)
agree. At 07:47:58 UTC on the review date we recorded a field selection
from the publisher HTML. Both rows refer to DMS, CMCT and 1M7.

| RMDB entry and version | Published label | Deposit comment and collection month | RDAT loop at labels 150–153 |
|---|---|---|---|
| [TRP4P6_R1J_0000 v2](https://github.com/DasLab/rmdb.github.io/blob/0a267edb82a30119a0af3b3dfc8fcbf6dbf07357/_entries/TRP4P6_R1J_0000.md) | GAAA/C7.2 | GGAA loop, R1 receptor, January 2017 | G**G**AA |
| [TRP4P6_C72_0000 v1](https://github.com/DasLab/rmdb.github.io/blob/0a267edb82a30119a0af3b3dfc8fcbf6dbf07357/_entries/TRP4P6_C72_0000.md) | GAAA/C7.2 | C7.2 receptor, October 2016 | G**A**AA |

Each file has a 240-base sequence, offset 71 and a closing pair
around construct positions 79–82. Comparing all 240 positions in file order
gives 22 mismatches, including label 151. This counts substitutions
between equal-length strings without inferring a structural alignment
or a receptor from the other differences. The receptor names and dates come
from the comments. The loop bases come from the sequence. The common
construct name, owner, collector and DOI cannot distinguish samples.

## What the records establish

[RMDB](https://rmdb.stanford.edu/about/) retired its dynamic site and
History tabs in 2026. Stanford now serves the GitHub Pages mirror. Both
views therefore reflect the same catalogue. The
[R1J](https://github.com/DasLab/rmdb.github.io/commits/0a267edb82a30119a0af3b3dfc8fcbf6dbf07357/_entries/TRP4P6_R1J_0000.md)
and [C72](https://github.com/DasLab/rmdb.github.io/commits/0a267edb82a30119a0af3b3dfc8fcbf6dbf07357/_entries/TRP4P6_C72_0000.md)
paths each trace to one [import on 2026-05-16](https://github.com/DasLab/rmdb.github.io/commit/d71d00f90e5e43201ba4bbc8b3e31617bc89c940).
Both entries display 2024-07-28. The [release](https://github.com/DasLab/rmdb.github.io/releases/tag/data-rna-structures)
has one RDAT per exact accession. This public history cannot establish
what R1J version 1 contained or which revision the authors used in 2018.
We did not access the legacy database backup.

GitHub code searches of `DasLab/rmdb.github.io` under `_entries` for
`aar5316` and `29806027` each returned the five entries in Ta. The full
article XML contains five occurrences of `TRP4P6`, all in those rows.
The other three rows provide context for the disputed pair.

| Other accession | Paper label or role | RMDB version |
|---|---|---|
| [TRP4P6_WT2_0000](https://github.com/DasLab/rmdb.github.io/blob/0a267edb82a30119a0af3b3dfc8fcbf6dbf07357/_entries/TRP4P6_WT2_0000.md) | GAAA with the wild-type 11-nt receptor | 1 |
| [TRP4P6_C7X_0000](https://github.com/DasLab/rmdb.github.io/blob/0a267edb82a30119a0af3b3dfc8fcbf6dbf07357/_entries/TRP4P6_C7X_0000.md) | GAAA/C7.10 | 1 |
| [TRP4P6_R1J_0001](https://github.com/DasLab/rmdb.github.io/blob/0a267edb82a30119a0af3b3dfc8fcbf6dbf07357/_entries/TRP4P6_R1J_0001.md) | R(1) compensatory mutants | 3 |

The last entry also credits January 2017. That month cannot identify
R1J_0000 uniquely. We checked both [article supplements](https://pmc.ncbi.nlm.nih.gov/articles/PMC5969821/)
privately on 2026-12-28 UTC under the article's CC BY-NC 4.0 terms.

- [Supplementary PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC5969821.1/aar5316_SM.pdf), 07:49:50 UTC,
  SHA-256 `009901122b5089402f7ceb77fbc7c8f4fe9193f31457f920a798a94844660bf7`.
  Searching whitespace-stripped `pdftotext -layout` output for `TRP4P6`
  or `RMDB` yielded one hit. Figure S5 cites **TRP4P6_R1J_0001** for
  mutants. Image-only labels fall outside this text search.
- [Data file S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC5969821.1/aar5316_DatafileS1.zip), 07:48:39 UTC,
  SHA-256 `93c2129d5d12b3bbfaba79a12b96da19b9130830507bd797a84becc282044924`.
  The ZIP passed its integrity test. The five PDB model filenames and
  decompressed file contents had no case-insensitive `TRP4P6` or `RMDB`
  match. Model names alone cannot identify the sample.

## Check the panel labels

On 2026-12-29 UTC we repeated `just verify-rmdb-attribution` and
manually checked a lead from PDF page 7 of the supplement above.
It points to main-text Fig. 4D for the chemical probing comparison.
In the [journal article](https://pmc.ncbi.nlm.nih.gov/articles/PMC5969821/),
the caption for [Figure 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC5969821/#F4)
describes RNA-Puzzle 18. The relevant panel is **Figure 3C**.

Read the [Figure 3 caption](https://pmc.ncbi.nlm.nih.gov/articles/PMC5969821/#F3)
alongside the panel itself. The mapping rows distinguish C7.2 and R(1).
Neither the visible labels in panel C nor its caption identify the
two RMDB accessions and revisions. Panel D concerns a separate test.
The comparison supports keeping the receptor labels distinct. It does
not explain why the accession table repeats one label.

We retrieved the [bioRxiv metadata](https://api.biorxiv.org/details/biorxiv/10.1101/223305)
again on 2026-12-29 at 21:56:53 UTC. The archived JSON contains two
entries for the same preprint DOI. Both give the published DOI
`10.1126/sciadv.aar5316`. The file has 3,643 bytes and SHA-256
`53d6100fa8e8f97d75953cdbfe1dd8a8c584efa816f324cd653ea50457ee9885`.
Use the private library key `source:biorxiv:223305-details-json`.
The response dates [version 1](https://www.biorxiv.org/content/10.1101/223305v1)
(2017-11-22) and [version 2](https://www.biorxiv.org/content/10.1101/223305v2)
(2018-02-06). Both PDF requests returned HTTP 429.
Their contents remain unchecked. A preprint label alone would still
need a dated connection to a deposited revision.

The panel review is manual. The offline command checks the deposits
and publication table only. Use the [pinned article XML](RMDB_MEASUREMENT.md#private-reproduction),
the supplementary PDF above and the following private PMC5969821.1 assets retrieved on 2026-12-29.
The library keys are `source:pmc:PMC5969821-F3-jpg` and
`source:pmc:PMC5969821-F4-jpg`. For Figure 4 the decision rests on its XML caption.

| Asset | UTC | Bytes | SHA-256 |
|---|---|---:|---|
| [Figure 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC5969821.1/aar5316-F3.jpg) | 21:42:45 | 55,976 | `57664ad88b24f510cf38a379c449410f65e7d47eec2e0f1ac62a60e4a3d2aa7a` |
| [Figure 4](https://pmc-oa-opendata.s3.amazonaws.com/PMC5969821.1/aar5316-F4.jpg) | 21:42:09 | 78,563 | `1fe1f78f83d1fc95ddda69c86650f6c423b5bae027186056cc0b47a2426dede1` |

## Correction checks

The private folder `.temp/rmdb87/` retains the three replies below and
the publisher field selection `.temp/rmdb87/publisher-check.json`.
The selection's SHA-256 is
`e029b39f9a60a80424caeb498447b451b9f8003d0489e9b054820b71b0d8f2c9`.
Times are request starts on 2026-12-28 UTC. The live indexes can change.

| Index | UTC | Result | SHA-256 of private response |
|---|---|---|---|
| [Crossref](https://api.crossref.org/works?filter=updates:10.1126%2Fsciadv.aar5316) | 07:47:50 | Zero works indexed as updates | `6ec0a900b362c5149fd8a58cf16525b414923941dd1284fb1f8083a4e7d54c97` |
| [PubMed](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=29806027&retmode=xml) | 07:47:58 | Zero `CommentsCorrections` entries | `736cd9abd5fa10d008a33dce9e639d253e0ba2f99d47dfc2b7e2890ff0b2267b` |
| [Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:29806027%20AND%20SRC:MED&format=json&resultType=core) | 07:47:58 | Only preprint PPR9251 in `commentCorrectionList` | `300a1d630c35203b050082dade4350cf780bb4fbe005febf85693875651b6f94` |

These searches cannot exclude unindexed corrections, including notices
outside Crossmark.

Reassess if a published correction explicitly distinguishes the rows,
or if a dated primary sample record connects the accession and revision
to the experiment and explains the duplicate label. Preserve both
descriptions and the new evidence before changing the attribution.

## Repeat the comparison privately

Use the [pinned R1J RDAT, full article XML and table excerpt](RMDB_MEASUREMENT.md#private-reproduction)
in `.temp/rmdb80/`. Place the original [C72 RDAT](https://github.com/DasLab/rmdb.github.io/releases/download/data-rna-structures/TRP4P6_C72_0000.rdat)
in `.temp/rmdb87/TRP4P6_C72_0000.rdat`. The private library ID is
`source:rmdb:TRP4P6_C72_0000-v1-rdat`. [Asset 421587604](https://api.github.com/repos/DasLab/rmdb.github.io/releases/assets/421587604)
was retrieved 2026-12-28T07:37:08Z as application/octet-stream, 15,441
bytes of plain text. Its SHA-256 is
`24f538e53fbf2bcfd9058ee2010f892501cd044cba1e0572d051df7730843e60`.

```bash
just verify-rmdb-attribution
just test -q tests/test_rmdb_measurement.py
```

The [offline check](../scripts/adhoc/verify_rmdb_attribution.py) verifies
the four digests, matches Ta to the full XML, scans joined text and
attribute values across the article, and checks the five row identifiers
and both disputed reagent descriptions. It checks each deposit's labels
and loop boundaries, counts sequence differences and requires unresolved
attribution. Output contains only loops, the count and citation metadata.
Catalogue fields, supplements and correction indexes were checked separately. No C72 measurements
are imported. Credit RMDB, Rhiju Das, Wipapat Kladwang and Watkins et al.
under the [source and reuse terms](RMDB_MEASUREMENT.md#credit-and-reuse).
