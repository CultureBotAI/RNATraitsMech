# ATtRACT and the human RBFOX1 binding preference

[Issue #106](https://github.com/CultureBotAI/RNATraitsMech/issues/106)
covers rank 13. Four motif rows for one human RBFOX1 matrix cite one
primary study. The experiment supports an **in vitro RNA sequence
preference**. Binding to a particular transcript remains unresolved.
This lookup adds no trait, binding site, interaction or class mapping.

## Trace one citation

1. Read the [ATtRACT documentation](https://attract.cnic.es/documentation)
   and the README in the [download](https://attract.cnic.es/download).
   Select `Matrix_id` **M159_0.6** in `ATtRACT_db.txt`. Check RBFOX1,
   `ENSG00000078328`, human, the negative mutation flag and the RRM
   domain. The source code `C` identifies CISBP-RNA. Read both columns
   headed `Experiment_description` by position. Column 7 holds the
   description and column 10 the experiment type. Both say RNAcompete
   here. Ignore the score and any suffix. Check for another matrix
   citing the same PMID under this gene ID or human RBFOX1 name,
   including lists of citations and entries from other databases.
   Stop for review if the attribution is ambiguous.
2. Follow the four rows to the same entry in `pwm.txt`. Check seven
   positions and four finite values per position. Each row describes
   a different motif of length seven. Count the shared citation once.
   The number of rows does not tell us how many replicates were run.
3. Read [Ray et al. (2013), PMID:23846655](https://pmc.ncbi.nlm.nih.gov/articles/PMC3929597/)
   around Figure 1 for the assay and the separate comparisons with
   in vivo evidence. In the [human CISBP-RNA entry](https://cisbp-rna.ccbr.utoronto.ca/TFreport.php?orderby=M&searchTF=T080387_2.00),
   match the gene ID, species, RNAcompete and Ray et al. The direct
   entry lists experiment **RNCMPT00168**. Follow the
   [study supplements](https://hugheslab.ccbr.utoronto.ca/supplementary-data/RNAcompete_eukarya/)
   to the [authors' report](https://hugheslab.ccbr.utoronto.ca/supplementary-data/RNAcompete_eukarya/Experiment_reports/RNCMPT00168/RNCMPT00168_report.html)
   and check RBFOX1 and the human species code `Hs`.
4. Keep the identifiers local to their sources. In this ATtRACT archive
   `M168_0.6` belongs to SFPQ. Matching a number from the experiment ID
   would select a different protein. The evidence links RBFOX1 to this
   assay and study. Equivalence of matrix values across databases remains
   unverified.

Use this procedure for manual discovery only. Before proposing a site,
obtain separate primary evidence identifying the transcript version,
position and experimental context. A computational prediction alone
cannot establish binding.

The [2ERR structural example](UNIPROT_EXAMPLE.md) identifies an RBFOX1
reference segment for a different experiment. The [RNAcompete workbook
check](RNACOMPETE_PROTEIN.md) independently matches the 169-residue
insert to Q9NWB1 positions 69–237. The assayed isoform remains unresolved.

## Reproduce the private check

On 2026-12-28 UTC we checked these unversioned inputs. Retain the exact
bytes in `.temp/attract106/` under the filenames below. Recheck the
[reuse limits](SOURCE_RIGHTS.md) before obtaining or distributing data.
A changed file requires a new review.

| File and resolved URL | Retrieved UTC | HTTP type | File type | Bytes | SHA-256 |
|---|---|---|---|---:|---|
| [ATtRACT.zip](https://attract.cnic.es/attract/static/ATtRACT.zip) | 20:21:33 | application/zip | application/zip | 115726 | `adf73651e8e4d75c0fea86a5fb10926c93b7b04628d065789c1196b9ee0a3a76` |
| [RNCMPT00168_report.html](https://hugheslab.ccbr.utoronto.ca/supplementary-data/RNAcompete_eukarya/Experiment_reports/RNCMPT00168/RNCMPT00168_report.html) | 20:22:59 | text/html | text/html | 4657 | `cb0cf9131bc645949984a1b7312522b53012bd5d8dc59abcc0f410137940036d` |

The report time comes from local file creation and its HTTP type from
a follow-up HEAD request. Private library identifiers are
`source:attract:ATtRACT-pwm-zip` and
`source:rnacompete:RNCMPT00168-report-html`. Check the digests after retrieval.

After `just install`, run from the repository root.

```bash
just verify-attract
just verify-attract --apply
just test -q tests/test_attract.py
```

The [offline checker](../scripts/adhoc/verify_attract.py) verifies both
digests before parsing. It reads the ZIP in memory, checks the file list,
table layout, selected rows and matrix dimensions, and checks the report
title and main heading as HTML elements. Review the paper, CISBP-RNA
cross-reference and interpretation manually whenever the sources change.

The first command prints a summary. Only `--apply` saves
`.temp/attract106/assessment.json`. Repeating it preserved one private
file with the same checksum and inode. A conflicting file stops the run.
The output omits sequences, weights, scores and article text. Keep the
archive, HTML and result out of the browser, data exports and Git.
