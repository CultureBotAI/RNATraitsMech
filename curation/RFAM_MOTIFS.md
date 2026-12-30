# Rfam motif lookup for RNA trait classes

Use the Rfam motif table to find a candidate. Decide what qualifies for
the class from primary evidence. Keep the model accession in `datasets`.
The class keeps its own UUID. This procedure covers manual selection only.

## Reproduce the 15.2 lookup

[Rfam](https://rfam.org/downloads) releases its data under CC0. This
lookup uses the motif table and column definitions only. Exclude imported
Wikipedia text, seed alignments and full papers from the lookup.
Check article rights separately and keep the reference cache private.

| EMBL-EBI file | Retrieved UTC | File media type | Bytes | SHA-256 |
|---|---|---|---:|---|
| [motif.txt.gz](https://ftp.ebi.ac.uk/pub/databases/Rfam/15.2/database_files/motif.txt.gz) | 2026-12-26T09:29:31Z | `application/gzip` | 3000 | `5964cfe0717179d7e9d7dc6bbaacba5dd91f58cadbf6e8c4c3ad8ea218b2b686` |
| [motif.sql](https://ftp.ebi.ac.uk/pub/databases/Rfam/15.2/database_files/motif.sql) | 2026-12-26T09:34:09Z | `text/plain` | 2663 | `6fc7bfe48922ba0373d4e26d9fa4bc64ecc10e38392f58a21401a456b8fa57c5` |

The media types describe the saved bytes. Local inspection agreed with
the library metadata for both files. The pilot did not retain the HTTP
Content-Type headers.

From the repository root, place verified copies of these two files at
the paths below in the ignored staging directory. Use the shared library
if available or the numbered archive links above. Check the sizes and
both digests against this table before continuing. Stop on any mismatch,
decompression error, changed column order or unexpected row count.
Read the SQL as text.

```sh
file --mime-type .temp/rfam-pilot/motif-15.2.txt.gz .temp/rfam-pilot/motif-15.2.sql
wc -c .temp/rfam-pilot/motif-15.2.txt.gz .temp/rfam-pilot/motif-15.2.sql
shasum -a 256 .temp/rfam-pilot/motif-15.2.txt.gz .temp/rfam-pilot/motif-15.2.sql
grep -A3 'CREATE TABLE' .temp/rfam-pilot/motif-15.2.sql
gzip -t .temp/rfam-pilot/motif-15.2.txt.gz
gzip -dc .temp/rfam-pilot/motif-15.2.txt.gz | wc -l
gzip -dc .temp/rfam-pilot/motif-15.2.txt.gz | cut -f1 | sort -u | wc -l
gzip -dc .temp/rfam-pilot/motif-15.2.txt.gz | cut -f1-3 | grep -E '^RM000(08|29)[[:space:]]'
```

The first three columns are `motif_acc`, `motif_id` and `description`.
The table has 34 rows with 34 distinct accessions. Expect exactly one
row per selected accession.

| Accession | ID | Description | Decision in [pilot #38](https://github.com/CultureBotAI/RNATraitsMech/issues/38) |
|---|---|---|---|
| [RM00008](https://rfam.org/motif/RM00008) | GNRA | GNRA tetraloop | Retain the [existing proposal](../data/traits/gnra_tetraloop.yaml). Its [definition](https://pubmed.ncbi.nlm.nih.gov/28965269/) already covers a four-base hairpin loop with G first, a purine third and A last. |
| [RM00029](https://rfam.org/motif/RM00029) | UNCG | UNCG tetraloop | Propose [one distinct class](../data/traits/uncg_tetraloop.yaml). [Stancik and Brauns](https://pubmed.ncbi.nlm.nih.gov/24079463/) specify the hairpin context and all four choices for the second nucleotide. |

## Test the inputs before scaling

Use Bash or Zsh from the repository root. Run each command separately
and check its exit status with `echo $?` immediately afterward. In
each pair the first command must exit 0 and the second must exit 1.
The negative controls deliberately produce errors or empty output.
Stop before writing if either result differs. Keep the missing test path
absent and the original files intact.

**Missing input.** Compare the real archive with a missing path using the
same expected digest.

```bash
printf '%s  %s\n' '5964cfe0717179d7e9d7dc6bbaacba5dd91f58cadbf6e8c4c3ad8ea218b2b686' \
  '.temp/rfam-pilot/motif-15.2.txt.gz' | shasum -a 256 -c -
printf '%s  %s\n' '5964cfe0717179d7e9d7dc6bbaacba5dd91f58cadbf6e8c4c3ad8ea218b2b686' \
  '.temp/rfam-pilot/missing-input-test-39.txt.gz' | shasum -a 256 -c -
```

**Changed bytes.** Check the whole 3000-byte stream and then omit its
last byte. The second check must report a checksum mismatch.

```bash
head -c 3000 .temp/rfam-pilot/motif-15.2.txt.gz | \
  shasum -a 256 -c <(printf '%s  -\n' '5964cfe0717179d7e9d7dc6bbaacba5dd91f58cadbf6e8c4c3ad8ea218b2b686')
head -c 2999 .temp/rfam-pilot/motif-15.2.txt.gz | \
  shasum -a 256 -c <(printf '%s  -\n' '5964cfe0717179d7e9d7dc6bbaacba5dd91f58cadbf6e8c4c3ad8ea218b2b686')
```

**Unexpected accession.** Match the complete three-field UNCG row,
including its tabs. Supply the GNRA row to the same comparison. A search
for either accession in the discovery step cannot perform this test.

```bash
gzip -dc .temp/rfam-pilot/motif-15.2.txt.gz | cut -f1-3 | \
  grep $'^RM00029\t' | grep -Fx $'RM00029\tUNCG\tUNCG tetraloop'
gzip -dc .temp/rfam-pilot/motif-15.2.txt.gz | cut -f1-3 | \
  grep $'^RM00008\t' | grep -Fx $'RM00029\tUNCG\tUNCG tetraloop'
```

On 2026-12-26 all three pairs returned 0 then 1 on the M5. Both source
files still matched their original digests after the checks.

Repeat these tests through any future importer before increasing the batch
size. The pilot exercised only the manual procedure.

## Decide whether to write

1. Search records and history, including ignored files, with the accession,
   name, aliases and sequence variants. For this pair run
   `rg --hidden --no-ignore -in 'RM00008|RM00029|GNRA|UNCG|G[UACG][AG]A|U[UACG]CG' data/traits history/records`.
   Check that the search catches literal examples such as `GAAA` and `UUCG`.
   Compare definitions even if the accession is missing. Reuse a matching
   class and stop for review if identities conflict. A matching label alone
   cannot justify an exact mapping.
2. Test the membership rule by hand. A four-residue hairpin loop with
   interior `UUCG` qualifies. The same four letters in a stem fail the
   context test. A `GAAA` loop fails the UNCG sequence test. These are
   illustrative cases. A [Z-turn](../data/traits/rna_z_turn.yaml) needs
   independent evidence of the fold.
3. For a new class follow the [curation guide](../docs/CURATION.md).
   Preview `just new-record` before applying. Record the model accession,
   title, URL and release under `datasets`. Check the [scope of the related tetraloop
   feature](#tetraloop-criteria) before using `SO:0001008`. Use `just add-evidence` for both the definition
   and descriptor. Two uses of one passage count as one source. Keep a
   separate history entry with `just new-history`. Validate before proposing the class.
4. Repeat the search before any further write. For this pair both classes
   should now resolve to one record each. If either exists twice, stop
   and reconcile IDs. Keep occurrence imports and model hits out of this
   procedure.

## Tetraloop criteria

A hairpin with a four-nucleotide loop can meet the [GNRA](../data/traits/gnra_tetraloop.yaml)
or [UNCG](../data/traits/uncg_tetraloop.yaml) criterion even when its fold
differs from the usual one. [Correll and Swinger](https://pubmed.ncbi.nlm.nih.gov/12592009/)
specify the bases in GNRA in a crystallographic study. N can be any
of A, C, G or U, and R can be A or G.
[Bottaro and Lindorff-Larsen](https://pmc.ncbi.nlm.nih.gov/articles/PMC5529312/)
compared experimental structures and found both patterns in other folds.
Require [structural evidence](https://pubmed.ncbi.nlm.nih.gov/27999116/)
to identify a U-turn or Z-turn.

The [Sequence Ontology definition of SO:0001008](https://sequenceontology.org/browser/current_release/term/SO%3A0001008/)
specifies four loop nucleotides without hydrogen bonds. The [RNA tetraloop](../data/traits/rna_tetraloop.yaml)
proposal counts all four loop positions even when the first and last bases
form hydrogen bonds with one another. [D’Ascenzo et al., Figure 1A and 1C](https://pmc.ncbi.nlm.nih.gov/articles/PMC5311481/#DASCENZORNA059097F1)
show a G•A pair in a GAAA loop and a U•G pair in a UCCG loop.
Neither pair is required for sequence membership. Retain the SO label
as a related feature. Leave exact and hierarchical mappings unset.
All three proposals await [human review](https://github.com/CultureBotAI/RNATraitsMech/issues/3).

## Pilot verification

```sh
just validate data/traits/uncg_tetraloop.yaml
just validate-changed data/traits/uncg_tetraloop.yaml
just qc
jq -c --stream . build/export/rnatraitsmech-records.json | rg '^\[\[[0-9]+,("id"|"datasets",[0-9]+,"accession")\],'
```

The last command uses `jq` and ripgrep to list record IDs and dataset
accessions from the JSON array. Compare the first number in each path.
It identifies the parent record within this export and can change on
the next run. Require exactly one `RM00029` accession in the entire
output and exactly one UNCG UUID. They must share the same parent index.
Stop if an accession is missing, duplicated or attached to another
record. Free text does not count.

On 2026-12-26, the validator verified both uses of one abstract passage.
The term, schema and export checks passed. Repeating the lookup retained
both UUIDs. The export showed the following paths for the pilot.

```text
[[0,"id"],"rnatraitsmech:c1efd214-e0c4-4b3b-9fef-cae1a669e76f"]
[[3,"id"],"rnatraitsmech:8e8add65-311f-4ad5-9a32-8e19150bcdd0"]
[[3,"datasets",0,"accession"],"RM00029"]
```

The [progress log](PROGRESS.md) tracks human review and the next source.
