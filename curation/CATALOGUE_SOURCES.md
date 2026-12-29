# Three catalogue lookups and their primary evidence

[Issue #100](https://github.com/CultureBotAI/RNATraitsMech/issues/100)
covers ranks 10–12. On 2026-12-28 UTC we read the three live catalogues
manually. The [offline checker](../scripts/adhoc/verify_catalogue_sources.py)
tests the corresponding questions against pinned evidence. It does not
fetch the sites, detect later page edits or write a trait record.
Repeat the manual steps on each new review. If a label, accession or
citation differs, record the discrepancy before changing a check.

| Catalogue | What to look up | Decision for this example |
|---|---|---|
| [NAKB](https://www.nakb.org/ndbmodule/bp-catalog/) | Family 1, cWW, and its CG combination | Check both edges and orientation on the existing 2R8S loop. |
| [Ribocentre](https://www.ribocentre.org/docs/RNaseP.html) | Bacterial RNase P timeline, 1983, reference 3 | Reuse the 1983 study from the GO pilot once. |
| [Ribocentre-switch](https://riboswitch.ribocentre.org/sequences/) | SAM-I and SAM-II rows, then the SAM-II structure | Keep the ligand-bound example separate from the unresolved family-to-chain mapping. |

## 10. Check a base pair using the original structure

In the [NAKB standards](https://www.nakb.org/basics/basepairs.html),
cWW means that the glycosidic bonds are cis and both bases use their
Watson–Crick edges. See [Leontis and Westhof](https://pubmed.ncbi.nlm.nih.gov/11345429/).
The catalogue includes observed and predicted examples. Table 4 gives
the fraction of each base combination assigned to each family. The CG
column includes other families, so a G and a C alone do not establish
cWW. The counts describe RNAEQ release 1.59, 2014-04-26, at 4 Å or
better. Do not use them as current frequencies.

Use [the previously mapped 2R8S hairpin](ATLAS_2R8S.md) as a separate
coordinate check. We selected its flanks ourselves. We make no claim that
NAKB selected this structure as an exemplar or included it in RNAEQ 1.59.

1. Verify both Atlas and archive digests and the six-position mapping.
   Select model 1, author chain R G149 and C154, label chain A positions
   48 and 53. Keep the Atlas observation key.
2. Measure the G-to-C heavy-atom separations in the deposited coordinates.
   O6–N4 is 2.837 Å, N1–N3 is 2.748 Å and N2–O2 is 2.537 Å.
   The checker requires these three rounded values for this model.
3. Following the orientation test of [Yang et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC168936/),
   draw an axis from the G ring centroid to the C ring centroid.
   Cross that axis with each C1′-to-base vector (G N9, C N1).
   The normalized dot product of the two cross products is +0.9858,
   consistent with cis. Together these checks support a cWW interpretation
   for this pair. They do not locate hydrogens, implement the full RNAView
   classifier or add a second independent observation.

## 11. Check what the cited RNA did

Follow the 1983 link and verify the authors, title and PMID against
[Guerrier-Takada et al.](https://pubmed.ncbi.nlm.nih.gov/6197186/).
Read the [existing assessment](GO_ACTIVITY.md) before counting any evidence.
The isolated *E. coli* M1 RNA cleaved pre-tRNA in permissive conditions.
The tested 4.5S precursor required a protein-containing complex. Keep
that distinction and the uncertainty about the exact cleavage site.
The checker verifies the abstract digest and reuses both decisions from
the GO pilot. The substrate interpretation comes from reading the abstract.
The catalogue adds a way to find the study and zero additional studies.

## 12. Check the ligand and family independently

1. Match each sequence-table row to the accession and symbol in Rfam
   15.2. [SAM-I](https://rfam.org/family/RF00162) is RF00162 (`SAM`).
   [SAM-II](https://rfam.org/family/RF00521) is RF00521 (`SAM_alpha`).
   Keep the keys separate even though both labels mention SAM.
2. On the [SAM-II page](https://riboswitch.ribocentre.org/docs/SAM-II_clan/)
   follow the 2008 citation to [Gilbert et al.](https://pubmed.ncbi.nlm.nih.gov/18204466/)
   and [2QWY](https://www.rcsb.org/structure/2QWY). Verify the primary
   DOI and PMID in revision 1.2. Check the three RNA and SAM label
   chain pairs A/H, B/K and C/O against author chains A, B and C in
   model 1. Measure just the A/H copy. The RNA (entity 1) and SAM
   (entity 5) share author chain A. The smallest
   heavy-atom distance is 2.580 Å. This is a check on that copy of the
   published complex. The paper and structure count as one study.
   The distance alone supplies neither a binding threshold nor an affinity.
3. Scan every row of Rfam 15.2 `pdb_full_region`, including insignificant
   hits. Use columns 1, 2 and 11 from the [table schema](https://ftp.ebi.ac.uk/pub/databases/Rfam/15.2/database_files/pdb_full_region.sql).
   Match PDB IDs without case sensitivity. Of 21,219 rows, 29 match
   the SAM-I control RF00162. All 29 have significance flag 1.
   Require at least one significant control. Zero match RF00521 and
   zero match 2QWY across both flags.
   One structure can contribute multiple rows. A missing row cannot
   exclude membership. [Issue #101](https://github.com/CultureBotAI/RNATraitsMech/issues/101)
   tracks the missing chain evidence. Leave the assignment unresolved
   and do not transfer binding to an entire family. The [follow-up
   check](SAM_II_FAMILY.md) compares two releases, RNA 3D Hub and
   RNA3DB and verifies the numbering of all three RNA chains.

## Repeat privately on M5 or another checkout

Use the [two Atlas inputs](ATLAS_2R8S.md#pin-the-two-inputs) and the
[PMID 6197186 abstract](GO_ACTIVITY.md) at `references_cache/PMID_6197186.md`.
Use the URLs below or matching library objects to stage the remaining
files in `.temp/sources100/`. Keep all inputs and results private.

| Local file or selection | Retrieved or selected UTC on 2026-12-28 | HTTP type | File type | Bytes | SHA-256 |
|---|---|---|---|---:|---|
| [2qwy-v1-2.cif.gz](https://files-versioned.rcsb.org/pdb_versioned/data/entries/qw/pdb_00002qwy/pdb_00002qwy_xyz_v1-2.cif.gz) | 19:39:36 | application/octet-stream | application/gzip | 103542 | `320bdd438fcfd34eab8c621da72629df942d0431aadb6024f0555ffe1ccd521d` |
| [pdb_full_region-15.2.txt.gz](https://ftp.ebi.ac.uk/pub/databases/Rfam/15.2/database_files/pdb_full_region.txt.gz) | 19:39:47 | application/x-gzip | application/gzip | 187967 | `bbd7605b7ec7766c7e354cb97fe7fe47b622d35230ec3090de6021145f54c1a2` |
| [family-15.2.txt.gz](https://ftp.ebi.ac.uk/pub/databases/Rfam/15.2/database_files/family.txt.gz) | 19:41:00 | application/x-gzip | application/gzip | 406386 | `e38f47279ab8dcbafe405f58b197c8068c13cdbdaedd9451afefeb37bc692423` |
| sam-15.2.tsv | 19:41:26 | local selection | text/tab-separated-values | 30 | `82022db6f5722d83bcf55e3492169cf65a9b6be5804d28685e1991b564fc1254` |

Library identifiers are `source:wwpdb:2qwy-1.2-cif-gz`,
`source:rfam:15.2-pdb-full-region-tsv-gz` and `source:rfam:15.2-sam-symbols-tsv`.
Keep the original family table local. To regenerate the two-line
selection from the verified original, run this from the repository root
only when the selection is absent.

```bash
(
  set -C -o pipefail
  cd .temp/sources100 || exit 1
  echo 'e38f47279ab8dcbafe405f58b197c8068c13cdbdaedd9451afefeb37bc692423  family-15.2.txt.gz' | shasum -a 256 -c - &&
    gzip -dc family-15.2.txt.gz | cut -f1,2 | grep -E '^RF00(162|521)[[:space:]]' > sam-15.2.tsv
)
```

After `just install`, run the offline checks from the repository root.

```bash
just verify-catalogue-sources
just verify-catalogue-sources --apply
just test -q tests/test_catalogue_sources.py tests/test_atlas_loop.py tests/test_go_activity.py
```

Only `--apply` saves `.temp/sources100/assessment.json` with the six
input digests. Repeating the check leaves identical bytes untouched and
refuses a conflicting file. Follow the [credits and release hold](SOURCE_RIGHTS.md)
before considering any reuse outside the private assessment.
