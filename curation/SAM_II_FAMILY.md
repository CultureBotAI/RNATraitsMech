# Does a family assignment cover 2QWY?

**Keep [#101](https://github.com/CultureBotAI/RNATraitsMech/issues/101) open.**
The three mapping tables below contain no row for either 2QWY or
[RF00521](https://rfam.org/family/RF00521). The search leaves membership
unresolved. Keep the [Ribocentre-switch SAM-II category](https://riboswitch.ribocentre.org/docs/SAM-II_clan/)
and the [ligand-bound complex](CATALOGUE_SOURCES.md#12-check-the-ligand-and-family-independently)
separate. Count [Gilbert et al.](https://doi.org/10.1038/nsmb.1371) and
[2QWY](https://doi.org/10.2210/pdb2QWY/pdb) once. The three copies add
no studies. Withhold family-wide binding claims.

## Search both identifiers separately

The Rfam 15.2 dictionary distinguishes SAM-II (`RF00521`, `SAM_alpha`)
from the SAM-I control (`RF00162`, `SAM`). The control checks that
the search can recover a known accession. It cannot establish coverage
for SAM-II.

| Mapping table | Rows checked | RF00162 | RF00521 | 2QWY |
|---|---:|---:|---:|---:|
| [Rfam 15.0](https://ftp.ebi.ac.uk/pub/databases/Rfam/15.0/database_files/pdb_full_region.txt.gz) | 18,956 | 29 significant | 0 | 0 |
| [Rfam 15.2](https://ftp.ebi.ac.uk/pub/databases/Rfam/15.2/database_files/pdb_full_region.txt.gz) | 21,219 | 29 significant | 0 | 0 |
| [RNA 3D Hub](https://rna.bgsu.edu/data/alignments/rfam/), retrieved 2026-12-29 UTC | 16,839 | 31 credited to Rfam | 0 | 0 |

Search columns 1 and 2 of each table. Ignore case for PDB IDs and
include both values of `is_significant` in column 11 as defined in the
[Rfam 15.0 schema](https://ftp.ebi.ac.uk/pub/databases/Rfam/15.0/database_files/pdb_full_region.sql)
and [15.2 schema](https://ftp.ebi.ac.uk/pub/databases/Rfam/15.2/database_files/pdb_full_region.sql).
Count rows, including repeated entries. A match on either identifier,
even an insignificant hit, calls for inspection.

The Hub reports best matches by range. Its `mapped_by` column credits
14,526 rows to Rfam and 2,313 to RNA 3D Hub. All 31 control rows
therefore trace to Rfam. Do not count those rows as independent
confirmation or assume the same release as either Rfam file. The Hub
file gives no Rfam version. A best-match table can omit other hits.

## Which residues would a range refer to?

In [2QWY revision 1.2](https://files-versioned.rcsb.org/pdb_versioned/data/entries/qw/pdb_00002qwy/pdb_00002qwy_xyz_v1-2.cif.gz)
(2024-02-21), model 1, RNA entity 1, the author and label chain IDs
agree. The [author numbers in the polymer scheme](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_pdbx_poly_seq_scheme.auth_seq_num.html)
can differ from [coordinate identifiers](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_atom_site.auth_seq_id.html).
These are inclusive **RNA chain spans**. The family interval stays empty.

| RNA chain | `atom_site.label_seq_id` | `atom_site.auth_seq_id` and scheme `pdb_seq_num` | Scheme `auth_seq_num` | Exclude SAM label chain |
|---|---|---|---|---|
| A | 1–52 | 1–52 | 1–52 | H |
| B | 1–52 | 1–52 | 201–252 | K |
| C | 1–52 | 1–52 | 401–452 | O |

Check every position in `pdbx_poly_seq_scheme` against `atom_site`.
All 156 positions have coordinate records. The scheme marks insertion
codes with `.` and the atom table uses `?`. Exclude entity 5 even when
its author chain matches the RNA. Verify the single model and the SAM
component on H, K and O at `atom_site.auth_seq_id` 100, 300 and 500,
respectively. The original contact check covers A/H only.

The [RNA3DB release](https://github.com/marcellszi/rna3db/releases/tag/2026-01-05-full-release)
names the 2026-01-05 PDB snapshot and Rfam 15.0. This motivated
checking 15.0 alongside 15.2. It does not establish that RNA3DB used
the archived region file. In `cluster.json`, follow `component_1` to
representative `2qwy_B`. Count its members `2qwy_A`, `2qwy_B` and
`2qwy_C` once each. For each [author-chain key](RNA3DB.md#follow-an-existing-observation),
the metadata give a chain length of 52 and release date 2008-01-22.
Those fields identify no family or interval. Component numbers are
local to the release.

## What would change the decision?

[Ontiveros-Palacios et al.](https://doi.org/10.1093/nar/gkae1023)
describe weekly PDB chain assignments with Infernal `cmscan` using
the experimental sequence, which can include unresolved residues.
We searched published assignments only. The archived tables capture
two snapshots of that resource. The [FURNA RNA table specification](https://github.com/kad-ecoli/furna/wiki/download-readme.md)
lists families per author chain without per-family endpoints. It can
supply leads. We did not use it to assign an interval.

For a new release, retain the provider, version, file digest, method
and significance decision. Look for an explicit RF00521 assignment to
a named 2QWY RNA chain with PDB start and end, distinct from model
alignment coordinates. Check the structure revision, chain namespace,
numbering system, insertion codes and all covered positions. Review
a significant assignment or a documented curator decision before
recording a mapping. Limit it to the supported chain and interval.
Revisit the pinned checks on a separate branch if evidence changes.

## Repeat privately

After `just install`, use a trusted checkout and `umask 077`. Use
real directories with no redirected ancestors. You must own `.temp/`
and have sole write access there. Stage six files in your private
`.temp/family101/` directory (0700). Use regular files you own (0600)
with one link each. Do not modify existing assessments. Use a separate
worktree for changed inputs.
Reuse `2qwy-v1-2.cif.gz`, `pdb_full_region-15.2.txt.gz` and
`sam-15.2.tsv` from [#100](CATALOGUE_SOURCES.md#repeat-privately-on-m5-or-another-checkout)
and `rna3db-jsons.tar.gz` from [#135](RNA3DB.md#pin-the-inputs).
The two additional files were retrieved on 2026-12-29 UTC.

| File | Retrieval UTC | HTTP type | Bytes | SHA-256 |
|---|---|---|---:|---|
| [pdb_full_region-15.0.txt.gz](https://ftp.ebi.ac.uk/pub/databases/Rfam/15.0/database_files/pdb_full_region.txt.gz) | 20:44:32 | application/x-gzip | 163,833 | `24aa6a4e3c100d74521f7a01a6c6b08d53a5d445d7e8677795c3f385f106dc3b` |
| [pdb_chain_to_best_rfam.txt](https://rna.bgsu.edu/data/pdb_chain_to_best_rfam.txt) | 20:41:05 | text/plain | 771,343 | `b87b633a0d1309c428fa849310cbb518c5999a726cb99e7623965c9c3c2f83fb` |

Use library IDs `source:rfam:15.0-pdb-full-region-tsv-gz` and
`source:rna3dhub:pdb-chain-to-best-rfam-tsv` with the hashes above.
The Hub URL changes in place. Its Last-Modified header gave
2026-12-23 11:55:52 UTC. Use the matching archived bytes for replay.

```bash
just verify-sam-ii-family
just verify-sam-ii-family --apply
just test -q tests/test_sam_ii_family.py tests/test_catalogue_sources.py tests/test_rna3db.py
```

The [offline checker](../scripts/adhoc/verify_sam_ii_family.py) verifies
all six hashes before parsing. The first command prints the result.
Only the full `--apply` option saves `.temp/family101/assessment-v2.json`.
It rejects conflicting content. On M5, the 2,396-byte result adds the
Hub Last-Modified value to the original 2,347-byte assessment from
[PR #202](https://github.com/CultureBotAI/RNATraitsMech/pull/202).
Repetition preserved both files and the 1,333-byte [#100 assessment](CATALOGUE_SOURCES.md).
Replaying #100 separately reproduced its reported values.
Keep the inputs and results private under the [release hold](SOURCE_RIGHTS.md).
