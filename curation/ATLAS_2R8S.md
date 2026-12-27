# Trace one RNA 3D Motif Atlas hairpin to 2R8S

**Single-loop pilot for [issue #42](https://github.com/CultureBotAI/RNATraitsMech/issues/42).**
Human review is pending. The Atlas derives its annotation from the PDB
structure, so count the loop and its coordinates as one observation.
This check covers one loop and makes no estimate of prevalence.

## Pin the two inputs

Install the locked project environment with `just install` before going
offline. Obtain the original bytes by HTTPS from the linked
files or by shared library ID. Save both under `.temp/atlas42/` at the
repository root. Keep the mmCIF file compressed.

| Field | BGSU RNA 3D Motif Atlas | wwPDB archive |
|---|---|---|
| Version | [Hairpin release 4.17](https://rna.bgsu.edu/rna3dhub/motifs/release/HL/4.17) | [2R8S revision 1.3](https://www.rcsb.org/versions/2R8S) |
| Local filename and source URL | [HL-4.17.json](https://rna.bgsu.edu/rna3dhub/motifs/release/HL/4.17/json) | [2r8s-v1-3.cif.gz](https://files-versioned.rcsb.org/pdb_versioned/data/entries/r8/pdb_00002r8s/pdb_00002r8s_xyz_v1-3.cif.gz) |
| Shared library ID | `source:bgsu:hl-4.17-json` | `source:wwpdb:2r8s-1.3-cif-gz` |
| Retrieved UTC | `2026-12-26T21:19:48Z` | `2026-12-26T21:20:39Z` |
| HTTP Content-Type | `application/json; charset=UTF-8` | `application/octet-stream` |
| File media type | `application/json` | `application/gzip` |
| Bytes | 449137 | 203405 |
| SHA-256 | `4be19b60aee37b1d30eddba853fdcf8e4354c1bc905f6f6e93242e1480b01975` | `5f18eceb2260479df1b8335ae8a490c7ccffc5c5e9f23c44561d266d0729f56d` |

In `.temp/atlas42/`, run `wc -c HL-4.17.json 2r8s-v1-3.cif.gz` and
`shasum -a 256 HL-4.17.json 2r8s-v1-3.cif.gz`. Compare both sizes and
digests with the table before parsing or decompressing either file.

The [BGSU RNA group](https://rna.bgsu.edu/rna3dhub/motifs) (2026) permits
sharing and adaptation under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
Retain this credit, the release link and the license link. Identify the
changes made here by selecting one loop, splitting unit IDs into fields
and adding label coordinates and interior sequence. Cite
[Petrov, Zirbel and Leontis](https://doi.org/10.1261/rna.039438.113).
The [wwPDB archive policy](https://www.wwpdb.org/about/usage-policies)
permits reuse and redistribution of the coordinate file under CC0.
Check separate terms for [RCSB website annotations](https://www.rcsb.org/pages/policies).

## Resolve the six positions

1. In the release JSON, select geometry group `HL_34789.7` and exactly one
   [HL_2R8S_001](https://rna.bgsu.edu/rna3dhub/loops/view/HL_2R8S_001).
   Preserve the [full unit IDs](https://www.bgsu.edu/research/rna/help/rna-3d-hub-help/unit-ids.html)
   in numerical Atlas position order. This check accepts only the simple
   five-field IDs in this loop. It stops on extra fields, alternate
   positions or insertion codes.
2. Decompress the pinned [2R8S](https://www.rcsb.org/structure/2R8S) file.
   Match each unit to `_atom_site` by entry, model, author chain, author
   residue number, insertion code and base. Require all matching atom rows
   for each unit to resolve to one residue. Read `label_asym_id`,
   `label_seq_id` and `label_entity_id` from those rows. Never use author
   numbers as array offsets. Check the entity length against `_entity_poly_seq`.
3. Require model 1, author chain R, label chain A and RNA entity 1
   (159 nucleotides). Compare each position with this reference mapping.

```text
Atlas  Full unit ID    Author  Label  Role
    1  2R8S|1|R|G|149  R 149   A 48   closing flank
    2  2R8S|1|R|G|150  R 150   A 49   interior
    3  2R8S|1|R|A|151  R 151   A 50   interior
    4  2R8S|1|R|A|152  R 152   A 51   interior
    5  2R8S|1|R|A|153  R 153   A 52   interior
    6  2R8S|1|R|C|154  R 154   A 53   closing flank
```

Keep both flanks in the observation. Only positions 2–5 spell the
four-base hairpin interior `GAAA`. That context and sequence meet the
[GNRA tetraloop definition](../data/traits/gnra_tetraloop.yaml).
Keep the [class](../docs/DOMAIN.md) ID `rnatraitsmech:c1efd214-e0c4-4b3b-9fef-cae1a669e76f`
distinct from the Atlas group, loop ID and versioned structure location.

The entry lists the RNA as a synthetic entity. Its
`_pdbx_entity_src_syn.ncbi_taxonomy_id` value is unknown. Keep the
observation's taxon null. The source organisms for the protein chains
do not establish an RNA taxon here.

## Reject the P4–P6 name match

The [survey](../research/rna-trait-sources-round1.md#one-worked-occurrence-and-one-rejected-join)
reports a 240-nucleotide construct, offset 71 and a `GGAA` loop for
[RMDB TRP4P6_R1J_0000 version 2](https://rmdb.stanford.edu/detail/TRP4P6_R1J_0000/).
Both loops fit GNRA. Neither the shared domain name nor the offset
establishes residue correspondence between constructs. Use this metadata
only as a negative control. Reject the join, assume no alignment and
import no RDAT data into the Atlas observation. The separate
[RMDB check](RMDB_MEASUREMENT.md) verifies the deposited sequence,
the positions and a discrepancy in the paper's accession table.

## Run the single example

From the repository root, run `just verify-atlas-loop` for a dry run.
Require the mapping above and no observation write. Neither mode changes a database
or trait record.

- Stop if reuse terms are unclear, parsing fails, an identifier differs
  or a residue is missing, ambiguous, out of order or inconsistent.
- Follow the [input checks](PROGRESS.md#before-scaling) with isolated test
  copies. Run `just test tests/test_atlas_loop.py -q`. The tests use
  small fixture files, including missing input, changed bytes and an
  unexpected loop ID. The ID check runs after checksum validation. Require
  each failure to leave any existing observation untouched and create none.
- Only after the checks pass, run `just verify-atlas-loop --apply` to write
  one private observation to `.temp/atlas42/observation.json`. Repeat with
  the same inputs and require the same observation with no duplicate.

## What the M5 run established

On 2026-12-26 the dry run and both applications emitted identical JSON.
The second application preserved the same file, modification time and
digest. The observation key is `2R8S/1.3/model-1/entity-1/A/48-53`.
Check `shasum -a 256 .temp/atlas42/observation.json` against
`53e12cc7bd8df0ac855b1a9c7a62c1c7c9232f5678d56376ca20d9eade559163`.
The writer stages a complete file and uses a hard link to publish it.
Use a filesystem that supports hard links. An interrupted staging write
leaves the destination free for a retry. If a different observation
already exists, the writer refuses to replace it.

The six identifiers agree. The Atlas supplies the hairpin annotation.
The check confirms the deposited identities and positions without
recalculating base-pair geometry. This private result remains outside
the trait exports. [Issue #2](https://github.com/CultureBotAI/RNATraitsMech/issues/2)
tracks review of the occurrence model before any broader import.
