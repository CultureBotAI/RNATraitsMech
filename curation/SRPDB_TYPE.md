# Why the SRPDB row says circRNA

RNAcentral 28.0 reports **one type for the human sequence** `URS00000478B7_9606`.
The export repeats that value on each of the four links checked below.
It gives no basis for attributing a circularity claim to SRPDB or counting
four independent observations. Keep the [private occurrence](FAMILY_OCCURRENCE.md)
unresolved for RNA type and topology.

## Four links to the same sequence and taxon

All four rows have `URS00000478B7` in column 1 and `9606` in column 4.
The [mapping layout](https://github.com/RNAcentral/rnacentral-import-pipeline/blob/8761cee1cadbc0be9df92d66b3da9e8c95241fe7/files/ftp-export/id-mapping/readme.txt)
distinguishes the two fields at the right.

| Database | Accession in column 3 | Type in column 5 | Gene field in column 6 |
|---|---|---|---|
| [SRPDB](https://ftp.ebi.ac.uk/pub/databases/RNAcentral/releases/28.0/id_mapping/database_mappings/srpdb.tsv) | `Homo.sapi._X01037` | `circRNA` | `SRP RNA` |
| [HGNC](https://ftp.ebi.ac.uk/pub/databases/RNAcentral/releases/28.0/id_mapping/database_mappings/hgnc.tsv) | `HGNC:10038` | `circRNA` | `RN7SL1` |
| [CircAtlas](https://ftp.ebi.ac.uk/pub/databases/RNAcentral/releases/28.0/id_mapping/database_mappings/circatlas.tsv) | `hsa-RN7SL1_0001` | `circRNA` | `ENSG00000276168.1` |
| [CIRCpedia](https://ftp.ebi.ac.uk/pub/databases/RNAcentral/releases/28.0/id_mapping/database_mappings/circpedia.tsv) | `CIRCHSA_RN7SL1_1` | `circRNA` | `ENSG00000276168.1` |

The SRPDB FASTA header for this species entry ends in `(RN7SL1)`.
That agrees with the HGNC gene field. Preserve each field as printed.
This comparison does not resolve the gene identifiers to a common locus.

## How release 28.0 assembled these fields

We checked the [release_28.0 tag](https://github.com/RNAcentral/rnacentral-import-pipeline/tree/release_28.0)
at commit `8761cee1cadbc0be9df92d66b3da9e8c95241fe7`.

1. The [mapping query](https://github.com/RNAcentral/rnacentral-import-pipeline/blob/8761cee1cadbc0be9df92d66b3da9e8c95241fe7/files/ftp-export/id-mapping/id_mapping.sql#L8-L23)
   reads `pre.rna_type` from the precomputed record joined by `urs_taxid`.
   It reads `acc.gene` from the accession joined by `xref.ac`.
2. The [TSV writer](https://github.com/RNAcentral/rnacentral-import-pipeline/blob/8761cee1cadbc0be9df92d66b3da9e8c95241fe7/rnacentral_pipeline/rnacentral/ftp_export/id_mapping.py#L35-L69)
   puts those values in columns 5 and 6 for the four databases here.
   The [export workflow](https://github.com/RNAcentral/rnacentral-import-pipeline/blob/8761cee1cadbc0be9df92d66b3da9e8c95241fe7/workflows/export/ftp/id-mapping.nf#L39-L74)
   splits the combined mapping by database name. The filename identifies
   which links to include. It does not identify who assigned the type.
3. The [database FASTA query](https://github.com/RNAcentral/rnacentral-import-pipeline/blob/8761cee1cadbc0be9df92d66b3da9e8c95241fe7/files/ftp-export/sequences/database-specific.sql#L1-L14)
   selects the species description from `pre.description`. A description
   containing a gene symbol can coexist with a different RNA type label.

The [precomputation](https://github.com/RNAcentral/rnacentral-import-pipeline/blob/8761cee1cadbc0be9df92d66b3da9e8c95241fe7/rnacentral_pipeline/rnacentral/precompute/data/update.py#L56-L67)
converts a selected ontology term into an RNA type label. The
[selection code](https://github.com/RNAcentral/rnacentral-import-pipeline/blob/8761cee1cadbc0be9df92d66b3da9e8c95241fe7/rnacentral_pipeline/rnacentral/precompute/rna_type/so_term.py#L261-L319)
considers annotations from accessions and eligible Rfam and R2DT hits.
[CircAtlas and CIRCpedia](https://github.com/RNAcentral/rnacentral-import-pipeline/blob/8761cee1cadbc0be9df92d66b3da9e8c95241fe7/rnacentral_pipeline/rnacentral/precompute/rna_type/so_term.py#L29-L55)
are among the databases whose annotations receive
[special handling](https://github.com/RNAcentral/rnacentral-import-pipeline/blob/8761cee1cadbc0be9df92d66b3da9e8c95241fe7/rnacentral_pipeline/rnacentral/precompute/rna_type/so_term.py#L142-L146).
For example, the [CIRCpedia importer](https://github.com/RNAcentral/rnacentral-import-pipeline/blob/8761cee1cadbc0be9df92d66b3da9e8c95241fe7/rnacentral_pipeline/databases/circpedia/parser.py#L132-L141)
sets a [fixed circular RNA term](https://github.com/RNAcentral/rnacentral-import-pipeline/blob/8761cee1cadbc0be9df92d66b3da9e8c95241fe7/rnacentral_pipeline/databases/circpedia/parser.py#L35-L37)
that RNAcentral [maps to circRNA](https://github.com/RNAcentral/rnacentral-import-pipeline/blob/8761cee1cadbc0be9df92d66b3da9e8c95241fe7/rnacentral_pipeline/databases/data/utils.py#L22-L63).
This is a plausible source of the annotation. The reviewed files do not
show which input determined the stored value for this entry.

[Issue #62](https://github.com/CultureBotAI/RNATraitsMech/issues/62) concerns the export. To identify the deciding inputs,
[follow-up #252](https://github.com/CultureBotAI/RNATraitsMech/issues/252) needs a release-specific decision trace or a
replay with the active accession annotations and model hits. Evidence
for physical circularity would separately need to establish topology
for the relevant molecule. Neither the shared label nor the
[sequence interval](RFAM_RNACENTRAL.md) establishes that property.

## Reproduce the field check

Use a private, owner-controlled checkout. Run `just install` in the
primary checkout. In the worktree, set `umask 077` and stage five files
in `.temp/srpdb62/` (directory mode 0700, files mode 0600, no links).
Reuse the [two pinned SRPDB inputs](RFAM_RNACENTRAL.md#archive-acquisition)
`srpdb-28.0.tsv` and `srpdb-28.0.fasta.gz`. The three additional inputs
come from the linked release tables above.

| Local file | Bytes selected | SHA-256 |
|---|---|---|
| `hgnc-28.0.tsv` | Entire file, 517,603 bytes | `1a9d628d7b76e1585220838ed3c4a95a41faacb58ff8b79c4d021d5520bc590b` |
| `circatlas-28.0-row.tsv` | 0–71 of 200,774,790 | `a7334c0399030e4c491e042e0993ed7da0ed6f86800e1290b4f1056c63af323d` |
| `circpedia-28.0-row.tsv` | 508–580 of 188,703,857 | `871351d93a6fc35fb5f6d76e40ca4fee8d76bae354a47a606ac30643c6c140c5` |

For each single row, request the zero-based inclusive HTTP byte range
from that table. Require status 206, the exact `Content-Range` and the
listed digest, including the final CRLF. These hashes cover the selected
rows only. They cannot establish uniqueness across the two large tables.
The [checker](../scripts/adhoc/verify_srpdb_type.py) verifies the five
digests and the selected fields. All four TSV inputs use unquoted fields.
The checker stops on a double quote or bare carriage return. Revisit
that assumption and the source code links when the release changes.

```sh
just test -q tests/test_family_interval.py tests/test_srpdb_type.py
just verify-srpdb-type
```

On 2026-12-30 UTC the M5 read-only runs printed identical 1,316-byte
reports. The previous occurrence reproduced unchanged. Keep the inputs
and reports private under [#4](https://github.com/CultureBotAI/RNATraitsMech/issues/4).
