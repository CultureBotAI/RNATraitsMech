# Use RNA3DB to check for repeated evidence

[Rank 17, issue #135](https://github.com/CultureBotAI/RNATraitsMech/issues/135)
uses one cluster from [RNA3DB 2026-01-05-full-release](https://github.com/marcellszi/rna3db/releases/tag/2026-01-05-full-release).
It has **three chain keys, two PDB entries and two primary citations**.
The cluster helps a curator find related entries. It cannot settle
whether their experiments independently support a particular trait.

## Follow an existing observation

Start with [the Atlas hairpin](ATLAS_2R8S.md) in 2R8S. The earlier
private pilot already counted that observation. Finding the same
chain through RNA3DB adds a catalogue link. Count the observation once.

1. In `rna3db-jsons/cluster.json`, find the exact member `2r8s_R`.
   Follow the [nested keys](https://github.com/marcellszi/rna3db/wiki/Understanding-the-JSON-files)
   to component `component_4` and representative `2r8s_R`. Count the
   innermost chain keys only. The representative also occurs there.
   Counting the outer key would give a spurious fourth member.
2. The [tagged parser](https://github.com/marcellszi/rna3db/blob/2026-01-05-full-release/rna3db/parser.py#L37-L44)
   uses the author chain ID. Preserve its case. Check each author ID
   against the PDB polymer entity and the corresponding archive label.
   Both entries use RNA entity 1. Entity numbers are local to an entry.
3. Group members by entry, then read the unique primary citation for
   each entry. Check both the PMID and DOI. Preserve the two references
   below. A curator still needs to examine each original claim, sample
   and experiment before assigning support.

| RNA3DB member | PDB entry and first release | Author → label | Primary citation |
|---|---|---|---|
| `1hr2_A` | [1HR2](https://www.rcsb.org/structure/1HR2), 2001-04-12 | A → A | [Juneau et al.](https://doi.org/10.1016/S0969-2126(01)00579-2), [PMID 11286889](https://pubmed.ncbi.nlm.nih.gov/11286889/) |
| `1hr2_B` | [1HR2](https://www.rcsb.org/structure/1HR2), 2001-04-12 | B → B | Same primary citation as `1hr2_A` |
| `2r8s_R` | [2R8S](https://www.rcsb.org/structure/2R8S), 2007-12-04 | R → A | [Ye et al.](https://doi.org/10.1073/pnas.0709082105), [PMID 18162543](https://pubmed.ncbi.nlm.nih.gov/18162543/) |

The letter A appears in both entries. Joining on that letter alone
would conflate different chains. Retain the entry, revision and chain
namespace together. The [component numbers](https://github.com/marcellszi/rna3db/blob/2026-01-05-full-release/rna3db/cluster.py#L104-L124)
are local to the release. A component can connect clusters indirectly.
It supplies neither a stable family identifier nor evidence of shared
function. Keep this comparison separate from trait records, mappings
and the [occurrence model](https://github.com/CultureBotAI/RNATraitsMech/issues/2).

## Pin the inputs

The [release notes](https://github.com/marcellszi/rna3db/releases/tag/2026-01-05-full-release)
specify the PDB snapshot of **2026-01-05** and **Rfam 15.0**. Use those
versions even though the [tagged README](https://github.com/marcellszi/rna3db/blob/2026-01-05-full-release/README.md)
points to an October 2025 release. The [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11377173/)
describes the earlier 2024-01-10 snapshot and Rfam 14.10. The checker
binds the release notes to the [published asset digest](https://github.com/marcellszi/rna3db/releases/expanded_assets/2026-01-05-full-release)
through the constants in the code. It cannot infer the Rfam version
from a cluster key or establish which exact PDB file bytes the authors
used. The two versioned entries serve as independent metadata checks.
Both revisions predate the snapshot.

| Input and source URL | Retrieval UTC | HTTP type | File type | Bytes | SHA-256 |
|---|---|---|---|---:|---|
| [rna3db-jsons.tar.gz](https://github.com/marcellszi/rna3db/releases/download/2026-01-05-full-release/rna3db-jsons.tar.gz) | 2026-12-29 02:04:47 | application/octet-stream | application/gzip | 6,851,100 | `820ba611042ef3e4ec1de7d00e739eefcbf1f78df1452252cc002e369babae8b` |
| [1hr2-v1-3.cif.gz](https://files-versioned.rcsb.org/pdb_versioned/data/entries/hr/pdb_00001hr2/pdb_00001hr2_xyz_v1-3.cif.gz) | 2026-12-29 02:06:22 | application/octet-stream | application/gzip | 199,425 | `744b1050e96fc3ed68ee57907373f9dd1953a8b7979e8bf19474cb2c60b748b7` |
| [2r8s-v1-3.cif.gz](https://files-versioned.rcsb.org/pdb_versioned/data/entries/r8/pdb_00002r8s/pdb_00002r8s_xyz_v1-3.cif.gz) | 2026-12-26 21:20:39 | application/octet-stream | application/gzip | 203,405 | `5f18eceb2260479df1b8335ae8a490c7ccffc5c5e9f23c44561d266d0729f56d` |

The first URL is the permanent release asset link. GitHub redirects
it to a temporary download URL. We verified the archive size, digest,
member names and selected chain keys before retrieving 1HR2. We reused
the verified 2R8S file from [#42](ATLAS_2R8S.md). The private library
identifiers in table order are `source:rna3db:2026-01-05-full-release-jsons-tar-gz`,
`source:wwpdb:1hr2-1.3-cif-gz` and `source:wwpdb:2r8s-1.3-cif-gz`.

## Repeat the offline check

After `just install`, use the exact local names in the first column
of the input table. Put all three files in `.temp/rna3db135/` in the
repository. Keep `rna3db-jsons.tar.gz` compressed. Save the two
compressed PDB downloads under these shorter names.

| Download basename | Required local name |
|---|---|
| `pdb_00001hr2_xyz_v1-3.cif.gz` | `1hr2-v1-3.cif.gz` |
| `pdb_00002r8s_xyz_v1-3.cif.gz` | `2r8s-v1-3.cif.gz` |

Verify the listed digests. Keep the inputs and assessment private
under the [source terms](SOURCE_RIGHTS.md).

```bash
just verify-rna3db
just verify-rna3db --apply
just test -q tests/test_rna3db.py
```

The [checker](../scripts/adhoc/verify_rna3db.py) verifies all three
digests before parsing. It reads one regular archive member in memory,
rejects duplicate keys and checks that no other cluster claims these
chains. For each entry it checks the initial release and last revision
against the structure model history. Revision 1.3 dates to 2023-08-09
for 1HR2 and 2024-10-30 for 2R8S. It checks the RNA author chains in
`entity_poly` and the author-to-label pairs for entity 1 in `atom_site`.
Only the `primary` row of `citation` contributes to the citation count.

The first command prints the decision. Only `--apply` saves
`assessment.json`. Repetition preserved its checksum and inode.
A conflicting result requires review. The tests use synthetic metadata
for missing and changed inputs, ambiguous membership, incorrect chain
namespaces and conflicting citations. Review each new release separately.
