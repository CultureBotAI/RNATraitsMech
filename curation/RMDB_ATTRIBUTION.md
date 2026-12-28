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
agree. Both rows refer to DMS, CMCT and 1M7.

| RMDB entry and version | Published label | Deposit comment and collection month | RDAT loop at labels 150–153 |
|---|---|---|---|
| [TRP4P6_R1J_0000 v2](https://github.com/DasLab/rmdb.github.io/blob/0a267edb82a30119a0af3b3dfc8fcbf6dbf07357/_entries/TRP4P6_R1J_0000.md) | GAAA/C7.2 | GGAA loop, R1 receptor, January 2017 | G**G**AA |
| [TRP4P6_C72_0000 v1](https://github.com/DasLab/rmdb.github.io/blob/0a267edb82a30119a0af3b3dfc8fcbf6dbf07357/_entries/TRP4P6_C72_0000.md) | GAAA/C7.2 | C7.2 receptor, October 2016 | G**A**AA |

Each file has a 240-base sequence, offset 71 and a closing pair
around construct positions 79–82. The receptor names and dates come
from the comments. The loop bases come from the sequence. The common
construct name, owner, collector and DOI cannot distinguish samples.

## What the records establish

- **Version history.** The [R1J](https://github.com/DasLab/rmdb.github.io/commits/0a267edb82a30119a0af3b3dfc8fcbf6dbf07357/_entries/TRP4P6_R1J_0000.md)
  and [C72](https://github.com/DasLab/rmdb.github.io/commits/0a267edb82a30119a0af3b3dfc8fcbf6dbf07357/_entries/TRP4P6_C72_0000.md)
  catalogue paths each trace to one [mirror import on 2026-05-16](https://github.com/DasLab/rmdb.github.io/commit/d71d00f90e5e43201ba4bbc8b3e31617bc89c940).
  Both entries carry a 2024-07-28 creation date. The
  [release](https://github.com/DasLab/rmdb.github.io/releases/tag/data-rna-structures)
  has one RDAT asset for each of these exact accessions. Neither the
  catalogue history nor the file format number 0.34 tells us what
  R1J version 1 contained or which revision the authors used in 2018.
- **Sample identifiers.** In the [article XML](RMDB_MEASUREMENT.md#private-reproduction)
  all five body text nodes containing `TRP4P6` occur in Ta. The distinct
  [TRP4P6_R1J_0001](https://github.com/DasLab/rmdb.github.io/blob/0a267edb82a30119a0af3b3dfc8fcbf6dbf07357/_entries/TRP4P6_R1J_0001.md)
  row concerns compensatory mutants. Its catalogue entry also credits
  January 2017, so that month cannot uniquely identify R1J_0000.
  The Results and the description of data file S1 distinguish GGAA/R(1)
  and GAAA/C7.2. The S1 description lists structural models. It supplies
  no accession-to-sample key. This review checked the description only.
- **Corrections.** On the review date, the [Crossref updates query](https://api.crossref.org/works?filter=updates:10.1126%2Fsciadv.aar5316)
  returned zero works. [PubMed XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=29806027&retmode=xml)
  had zero `CommentsCorrections` entries. [Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:29806027%20AND%20SRC:MED&format=json&resultType=core)
  listed only a preprint in `commentCorrectionList`. These checks cannot
  exclude an unindexed correction.

Reassess if a published correction explicitly distinguishes the rows,
or if a dated primary sample record connects the accession and revision
to the experiment and explains the duplicate label. Preserve both
descriptions and the new evidence before changing the attribution.

## Repeat the comparison privately

Use the [pinned R1J RDAT and table excerpt](RMDB_MEASUREMENT.md#private-reproduction)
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
the three digests, compares the accession rows and checks the sequence,
position labels and loop boundaries in each file. It prints only the two
loop strings and citation metadata. Catalogue versions, comments, article
context and correction indexes were checked manually. No C72 measurements
are imported. Credit RMDB, Rhiju Das, Wipapat Kladwang and Watkins et al.
under the [source and reuse terms](RMDB_MEASUREMENT.md#credit-and-reuse).
