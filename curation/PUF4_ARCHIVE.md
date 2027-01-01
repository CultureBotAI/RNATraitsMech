# Did a later revision remove Puf4 residue B885?

**The earliest file we checked already marks B885 missing.** Both the
[January 2009](https://snapshots.pdbj.org/20090105/pub/pdb/data/structures/divided/mmCIF/bx/)
and [January 2012](https://snapshots.pdbj.org/20120102/pub/pdb/data/structures/divided/mmCIF/bx/)
wwPDB snapshots agree with [3BX2 revision 1.2](https://www.rcsb.org/structure/3BX2)
on the last modeled residue of chain B. [Miller et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC2802072/#P28)
report one more residue. Keep both accounts in the [original assessment](PUF4_EXAMPLE.md).
The snapshots describe the same experiment and add no observations.

## What the snapshots establish

| File | Last date in the file's revision history | Protein author A (label C) | Protein author B (label D) | Status of B885 |
|---|---|---|---|---|
| 2009-01-05 snapshot | 2008-07-22 | 560–887 | 562–884 | Missing |
| 2012-01-02 snapshot | 2009-02-24 | 560–887 | 562–884 | Missing |
| 3BX2 v1.2 | 2024-02-21 | 560–887 | 562–884 | Missing |

Positions are one-based inclusive author numbers. In all three files
the numbering table maps label D331 to author B884. Label D332 has
PDB number 885, lacks a modeled author position and corresponds to B885
in the missing-residue table. The two older missing-residue tables
use author identifiers. The current file also gives the label position.
RNA label A maps to author C, and RNA label B maps to author D.
Both RNA copies have coordinates for all nine deposited positions.

The older files use `database_PDB_rev`. The 2009 snapshot lists
2008-03-11 and 2008-07-22. The 2012 file adds 2009-02-24.
The current revision history instead lists 2008-03-11, 2011-07-13
and 2024-02-21. It describes a format update in 2011 and changes to
data collection, database references and derived calculations in 2024.
The [versioned archive](https://www.wwpdb.org/ftp/pdb-versioned-ftp-site)
began in 2017. We identify earlier snapshots by date and keep their
original revision histories separate from the modern version labels.

These observations do not rule out a change before January 2009 or
between snapshots. On 2027-01-01 UTC the [PubMed record](https://pubmed.ncbi.nlm.nih.gov/18327269/)
had no linked correction in its XML. A search of the [publisher record](https://www.nature.com/articles/nsmb.1390)
and PubMed by title and DOI did not locate a correction explaining B885.
[Issue #383](https://github.com/CultureBotAI/RNATraitsMech/issues/383) remains open for a dated
earlier model or a primary correction that explains the difference.

## Can the supplement establish the complete molecules?

We checked all six pages of the [publisher supplement](https://static-content.springer.com/esm/art%3A10.1038%2Fnsmb.1390/MediaObjects/41594_2008_BFnsmb1390_MOESM1_ESM.pdf),
including figure labels and captions, against the [manuscript accession list](https://pmc.ncbi.nlm.nih.gov/articles/PMC2802072/#P31).
Only the wild-type complex corresponds to 3BX2. The apo entry is 3BWT
and the mutant complex is 3BX3.

| Supplementary figures | Scope of the evidence |
|---|---|
| 1 | The apo and RNA-bound protein traces show the modeled structures. They do not specify the intact sample ends. |
| 2 and 3 | The human PUM1 comparison and selected Puf4 interactions describe recognition within the modeled RNA. |
| 4 | Binding measurements concern separate samples. Their RNA labels cannot establish the complete RNA used for the crystal. |
| 5 and 6 | The mutant structure and the comparison of modeled RNAs distinguish the complexes. The alignment shows the nine-position HO segment. |

The [protein description](https://pmc.ncbi.nlm.nih.gov/articles/PMC2802072/#P25)
reports residues 536–888 and four extra N-terminal residues. The
deposited protein starts at 554. The extra residues and preceding 18
reference positions remain outside the verified match. The
[crystal description](https://pmc.ncbi.nlm.nih.gov/articles/PMC2802072/#P27)
identifies the nine-base HO segment. The following paragraph also
reports disordered positions −2 and −1. The supplement does not assign
those two bases to specific identities in this crystal. [Issue #384](https://github.com/CultureBotAI/RNATraitsMech/issues/384)
remains open for evidence tied to the complete molecules in 3BX2.

## Repeat the comparison privately

Keep the [original inputs and assessment](PUF4_EXAMPLE.md#repeat-privately)
in `.temp/partner377/`. Place the three files below in
`.temp/evidence383/` at mode 0700 with single-link files at mode 0600.
M5 verified all three local literature records. Publication was pending
at this checkpoint. Keep the evidence private under [#4](SOURCE_RIGHTS.md).

| File | Source and retrieval time on 2027-01-01 UTC | HTTP type and size |
|---|---|---|
| `3bx2-20090105.cif.gz` | [PDBj snapshot](https://snapshots.pdbj.org/20090105/pub/pdb/data/structures/divided/mmCIF/bx/3bx2.cif.gz), 04:19:23 | `application/x-gzip`, 148,796 bytes |
| `3bx2-20120102.cif.gz` | [PDBj snapshot](https://snapshots.pdbj.org/20120102/pub/pdb/data/structures/divided/mmCIF/bx/3bx2.cif.gz), 04:18:22 | `application/x-gzip`, 151,823 bytes |
| `41594_2008_BFnsmb1390_MOESM1_ESM.pdf` | [Miller et al., supplementary figures](https://static-content.springer.com/esm/art%3A10.1038%2Fnsmb.1390/MediaObjects/41594_2008_BFnsmb1390_MOESM1_ESM.pdf), 04:19:13 | `application/pdf`, 3,506,562 bytes |

```bash
just test -q tests/test_puf4_archive.py
just verify-puf4-archive
```

The [checker](../scripts/adhoc/verify_puf4_archive.py) pins SHA-256
digests and reproduces the saved assessment before comparing the
historical files with revision 1.2. It verifies each citation and
legacy revision list. It then compares the polymer sequence, numbering,
missing residues and 5,553 polymer atom rows per file using the shared
fields listed in `FIELDS`. These include the coordinates, occupancies
and B factors. Row order can change. Duplicate rows still count.
The checker excludes fields specific to one archive format. Before
excluding nonpolymer atoms from the comparison, it checks the entity,
label chain and component against the known water and ion assignments
and requires an inapplicable polymer position. The checker verifies the
PDF digest only. Reading the figures and judging whether they address
the missing ends are separate review steps.

For the optional [seven-study replay](PARTNER_SERIES.md#replay-without-writing),
stage the six earlier private partner directories in addition to
`partner377/` before running `just verify-partner-series`. The two
directories above suffice for the archive check.
