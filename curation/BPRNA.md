# Trace a bpRNA annotation to one study

Use [bpRNA-1m 1.0](https://bprna.cgrb.oregonstate.edu/about.php) to
find candidate secondary structure annotations. In this example the
catalogue leads to one PDB entry and one primary study. Counting the
catalogue as a second experiment would double-count the same evidence.

## What a curator can verify

1. Look up [bpRNA_PDB_9](https://bprna.cgrb.oregonstate.edu/search.php?query=bpRNA_PDB_9).
   Keep the full identifier with the release. The [final number](https://bprna.cgrb.oregonstate.edu/help.php)
   is local to the source. The indexed page reports a pseudoknot and names PDB
   entry 1AM0. We checked the flag and attribution against the [authors' archived table](https://github.com/hendrixlab/bpRNA/tree/e775a612b72894b912b8cfa7c8ab191d86922b44/bpRNA_1m).
2. Check how the database got its annotations. [Danaee et al.](https://academic.oup.com/nar/article/46/11/5381/4994207)
   describe automated annotation of PDB inputs collected on 12 June
   2017. Treat the flag as a computational label. This check cannot
   establish that the primary paper reported a pseudoknot.
3. Follow the archive row's origin name and URL to [PDB 1AM0](https://www.rcsb.org/structure/1AM0).
   Check the sole primary citation against [PubMed](https://pubmed.ncbi.nlm.nih.gov/8700212/)
   and [the paper](https://doi.org/10.1038/382183a0). The accession,
   PMID and DOI identify one study. Revision 1.4 is a comparison
   point from 2024. The exact input revision used by bpRNA remains
   unverified.

| Question | bpRNA source | Independent check | Decision |
|---|---|---|---|
| Can we map positions? | The archive and indexed page give length 41. | RCSB reports 40 deposited residues. The paper describes a 40-mer. | The [January 2017 archive check](BPRNA_LENGTH.md) also gives 40 polymer residues. Keep [#123](https://github.com/CultureBotAI/RNATraitsMech/issues/123) open. Withhold positions, offsets and a causal explanation. |
| Which publication is linked? | The row has `NA` in `rna_OriginPubMedID` and `8700212` in `rna_OriginPubMedCentralID`. The indexed page calls the number a PubMed ID. | RCSB and PubMed establish PMID 8700212 and DOI 10.1038/382183a0. | The [Perl input](BPRNA_CITATION.md) agrees with the SQL row. Use the RCSB primary citation. Keep the original columns intact under [#124](https://github.com/CultureBotAI/RNATraitsMech/issues/124). Never construct a PMCID from this value. |

This [rank 16 pilot](https://github.com/CultureBotAI/RNATraitsMech/issues/122)
covers one annotation. Keep this lookup separate from trait records,
mappings and ontology identifiers. Recheck Rfam-derived annotations
against their own family releases. This PDB example cannot assess them.

## Which sources were available

On 2026-12-29 UTC, the provider's search and download pages both
returned HTTP 503. We consulted the provider pages through OpenAI web
search that day. Searching for `site:bprna.cgrb.oregonstate.edu
"bpRNA_PDB_9"` returned the record under the linked search URL.
The index reported a crawl about two months earlier. The
[download description](https://bprna.cgrb.oregonstate.edu/download.php)
was indexed about a week earlier. These relative dates are approximate.
We have no immutable snapshot of the web display. Use it only to flag
the discrepancy. The offline result relies on the two pinned files.

## Reproduce the private check

This is the original two-input check for #122. The separate
[length check](BPRNA_LENGTH.md) reuses these two inputs and preserves
this assessment.

We retrieved the two inputs on 2026-12-29 UTC. The provider describes
version 1.0 on its [about page](https://bprna.cgrb.oregonstate.edu/about.php).
The [database README](https://github.com/hendrixlab/bpRNA/blob/e775a612b72894b912b8cfa7c8ab191d86922b44/bpRNA_1m/bpRNA_1m_README)
identifies the collection. Pin the Git revision separately. The row
itself has no release field, and the indexed page may have changed.

| Source and resolved URL | Retrieved UTC | HTTP type | Bytes | SHA-256 |
|---|---|---|---:|---|
| [MySQL Part 1 ZIP range](https://raw.githubusercontent.com/hendrixlab/bpRNA/e775a612b72894b912b8cfa7c8ab191d86922b44/bpRNA_1m/Load_bpRNA_1m_Mysql_Part1.zip) | 01:13:54 | application/zip, HTTP 206 | 8,156,521 | `2e16ab3543bd257f61455cae09331b93773c3f3763d9fbb4c85b353d1f6128a5` |
| Selected line in `catalogue.txt` | same request | local text/plain, ASCII | 724 | `e5b22e234c57d14d8eca83470c5461bd60470c2eb93d8a43e99d6c1870c92c2e` |
| [RCSB entry.json](https://data.rcsb.org/rest/v1/core/entry/1AM0) | 01:16:14 | application/json, HTTP 200 | 9,895 | `37922fb39438d79e63bfd3fade292e96875c30f3cb0779b0647a054a751b303d` |

Prefer the registered private inputs `source:bprna:bpRNA_PDB_9-rna-row`
and `source:rcsb:1AM0-entry-json` at the listed digests. Place
`catalogue.txt` and `entry.json` under `.temp/bprna122/` in the
repository. Keep these files and the result private under the
[source terms](SOURCE_RIGHTS.md).

The [extractor](../scripts/adhoc/extract_bprna_row.py) reads the
inclusive byte range 23629–8180149 of the ZIP at the linked revision.
That range covers the local ZIP header, compressed
`Load_bpRNA_1m_Mysql_Part1/5_RNATable_Load.sql` member and data
descriptor. The digest covers the range alone. The extractor checks
it before decompressing in memory. It requires exactly one line
containing both identifiers and verifies the full line's digest.
It never runs SQL. Only the selected line persists.

For a fresh private check after `just install`, start with an empty
directory. Check the library first. Use the following only when
re-acquisition is needed. Run in Bash from the project root.

```bash
set -eo pipefail
umask 077
mkdir -p .temp/bprna122
archive='https://raw.githubusercontent.com/hendrixlab/bpRNA/e775a612b72894b912b8cfa7c8ab191d86922b44/bpRNA_1m/Load_bpRNA_1m_Mysql_Part1.zip'
curl -fsS --range 23629-8180149 --max-filesize 8156521 "$archive" |
  just extract-bprna-row --apply
echo 'e5b22e234c57d14d8eca83470c5461bd60470c2eb93d8a43e99d6c1870c92c2e  .temp/bprna122/catalogue.txt' | shasum -a 256 -c -
curl -fsS --max-filesize 250000 'https://data.rcsb.org/rest/v1/core/entry/1AM0' |
  just verify-bprna --entry-stdin --apply
```

With `--entry-stdin`, the checker validates the streamed response
and the saved row before installing either the entry or assessment.
Empty or partial responses leave the destination available for retry.
The commands use the project's shared environment in linked worktrees.

We checked the selected line's size and digest on disk before retrieving
the RCSB response. If either digest changes, review the new version
separately. The [checker](../scripts/adhoc/verify_bprna.py) reads the
column names and quoted fields as text. It checks the source flag,
accession, publication fields, RCSB revision, single RNA polymer and
instance, deposited count and both representations of the primary
citation. The deposited count includes unmodeled residues. The checker
does not inspect the live pages or validate the biological label.

```bash
just verify-bprna
just verify-bprna --apply
just test -q tests/test_bprna.py
```

The first offline command prints the assessment. Only `--apply` saves
`assessment.json`. Repeating the check preserved the private file's
digest and inode. A conflicting output stops the check. Synthetic
tests also reject a changed input, a missing file, another accession,
a secondary citation in place of the primary and apparent agreement
caused by changing either length.
