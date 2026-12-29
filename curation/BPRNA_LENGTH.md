# What do the two lengths count?

**Keep the link to 1AM0 and withhold position mappings.** The
[archived bpRNA-1m 1.0 row](BPRNA.md) has 41 characters in
`rna_Sequence`, consistent with its `rna_Length` field.
[wwPDB's January 2017 snapshot](https://pdbsnapshots.s3.amazonaws.com/20170101/pub/pdb/data/structures/divided/pdb/am/pdb1am0.ent.gz) lists
40 residues in the RNA polymer. That count was already present
before bpRNA's collection date and agrees with both the deposited
count in [RCSB revision 1.4](https://www.rcsb.org/structure/1AM0)
and the 40-mer described by [Jiang et al.](https://pubmed.ncbi.nlm.nih.gov/8700212/).

## What the comparison establishes

- Count all characters in the archived field, preserving case. Count
  the polymer separately using the snapshot's
  [SEQRES records](https://www.wwpdb.org/documentation/file-format-content/format33/sect3.html#SEQRES).
  The checker also compares the uppercase characters in order with
  the polymer. Keep that result private. A successful run checks the
  counts and provenance regardless of the comparison outcome.
- The catalogue flags a ligand and reports no modified residues.
  The snapshot lists AMP separately in a
  [HET record](https://www.wwpdb.org/documentation/file-format-content/format33/sect4.html#HET).
  Neither the flags nor letter case establishes that the ligand
  accounts for the difference. Counting modeled residues, atoms or NMR models
  would answer a different question.
- [Danaee et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC6009582/)
  describe a 12 June 2017 PDB collection, RNAView processing and a
  custom Perl conversion to BPSEQ. The [snapshot](https://www.wwpdb.org/news/news?year=2017)
  is a historical comparison. The [database README](https://github.com/hendrixlab/bpRNA/blob/e775a612b72894b912b8cfa7c8ab191d86922b44/bpRNA_1m/bpRNA_1m_README)
  describes loading the database. None of these sources documents a
  correspondence between this row and the exact June input.

Keep [#123](https://github.com/CultureBotAI/RNATraitsMech/issues/123)
open until a provider correction or a documented correspondence for
that input explains the discrepancy. Assign no cause or offset. Leave
the pseudoknot flag computational and count the primary study once.
Review [the citation fields](https://github.com/CultureBotAI/RNATraitsMech/issues/124)
separately. No trait, occurrence or mapping follows from this check.

## Reproduce the private comparison

First follow the [two-input procedure](BPRNA.md#reproduce-the-private-check)
for `catalogue.txt` and `entry.json` in `.temp/bprna122/`. Use its pinned
hashes. The [length checker](../scripts/adhoc/verify_bprna_length.py)
reads both originals and checks their digests again. It neither uses nor
changes the earlier `assessment.json`.

Follow the [source terms](SOURCE_RIGHTS.md) and keep all inputs,
assessments and any alignment private. Use the January 2017 wwPDB
snapshot as the third input.

| Field | Value |
|---|---|
| Source | [wwPDB archive on AWS](https://www.wwpdb.org/ftp/pdb-ftp-sites), snapshot `20170101`, entry 1AM0 |
| Resolved URL | [pdb1am0.ent.gz](https://pdbsnapshots.s3.amazonaws.com/20170101/pub/pdb/data/structures/divided/pdb/am/pdb1am0.ent.gz) |
| Retrieved | 2026-12-29 07:47:11 UTC, HTTP 200 |
| Representation | gzip (`application/gzip`) containing ASCII PDB text. HTTP Content-Type `chemical/x-pdb` |
| Compressed bytes | 80,042 |
| SHA-256 | `0f50a296212d478184f304af11f0ab0979ef85e02b381c8aacbec3f50c8db799` |

The HTTP Last-Modified timestamp (2022-03-17 22:54:09 UTC) dates
the hosted object. The file's latest `REVDAT` is 24 February 2009.
Neither date establishes the input revision used in June 2017.
The checker pins the compressed bytes before decompression, then
checks the accession, revision records and separate AMP entry.
It counts the listed residues across four ordered `SEQRES` records
for one chain and checks their declared count. It reads no atom
coordinates for this comparison.

After `just install`, run from the repository root in Bash. Before
either retrieval path, prepare a fresh private directory. If it
already contains the verified file, skip to the offline check.

```bash
set -eo pipefail
umask 077
mkdir -p .temp
mkdir -m 700 .temp/length123
```

Prefer the registered file. With the shared library and `jq` available,
stream the selected object through the checker so it validates the
bytes before saving private files.

```bash
snapshot=$(literature get --id source:wwpdb:1AM0-20170101-pdb-gz \
  --kind artifact --sha256 0f50a296212d478184f304af11f0ab0979ef85e02b381c8aacbec3f50c8db799 |
  jq -er '.local_path')
just verify-bprna-length --snapshot-stdin --apply < "$snapshot"
```

If the library cannot supply the file after checking the catalogue
and transfer status, retrieve just this one object instead.

```bash
url='https://pdbsnapshots.s3.amazonaws.com/20170101/pub/pdb/data/structures/divided/pdb/am/pdb1am0.ent.gz'
curl -fsS --max-filesize 80042 "$url" |
  just verify-bprna-length --snapshot-stdin --apply
```

With the file already in place, run offline.

```bash
just verify-bprna-length
just verify-bprna-length --apply
just test -q tests/test_bprna.py
```

The first offline command prints counts and provenance. Only
`--apply` writes the new assessment to `.temp/length123/assessment.json`.
A repeat run preserved the saved snapshot and both assessments
byte for byte. This check requires a private directory and private
regular files. It refuses symlinks and group or other permissions on
the comparison directory and snapshot, and on the assessment when
saving. It leaves existing permissions unchanged. Both destinations
are checked for conflicting content before either file is created.
Each save protects one file. Run one writer at a time.

Synthetic tests cover changed inputs, ambiguous chains, inconsistent
counts, symbol order, permissions, conflicts and repeat runs.
