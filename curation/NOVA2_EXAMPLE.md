# Which Nova-2 residues match the protein in 1EC6?

**The aligned 86 residues match human Nova-2 positions 406–491.** The
deposited protein has one extra residue. Its reference position remains
unresolved. Both crystal assemblies represent a single experiment.

[Lewis et al. (2000)](https://pubmed.ncbi.nlm.nih.gov/10676814/) report
a structure of the third KH domain of Nova-2 bound to a stem-loop RNA at
2.4 Å resolution. We chose this study for
[#362](https://github.com/CultureBotAI/RNATraitsMech/issues/362) because
the first three [examples](PARTNER_SERIES.md) all involved RNA recognition
motifs. This study tests a KH domain while retaining a hairpin as in
[the U1A study](U1A_EXAMPLE.md).

## Which source establishes each fact?

- The paper identifies the experimental pair. The
  [checker](../scripts/adhoc/verify_nova2_example.py) verifies the title,
  PMID 10676814 and [DOI](https://doi.org/10.1016/S0092-8674%2800%2980668-6)
  across PubMed, the archive and UniProtKB.
- [1EC6 revision 1.4](https://www.rcsb.org/structure/1EC6) identifies a
  20-nucleotide synthetic RNA, the deposited protein and the two assemblies.
  Use the polymer entities for sequence identity and the atom records for
  observed coverage. Water contributes to neither polymer.
- [UniProtKB Q9UNW9](https://www.uniprot.org/uniprotkb/Q9UNW9/entry) in
  release 2026_04 gives the reviewed human NOVA2 reference, entry version
  174 and sequence version 1, length 492. The structure link assigns
  author chains A and B to 406–491. The [series replay](PARTNER_SERIES.md)
  verifies that the only overlapping Domain feature is KH 3 at 406–473.
  The fragment includes 18 more reference residues after that domain.

Leave the assayed isoform, displayed isoform identifier, RNA taxon and
natural transcript unknown. A domain overlap cannot establish individual
contacts or occupancy in cells.

## Why exclude the first residue?

Use one-based inclusive coordinates. In each protein copy the archive
alignment spans 87 deposited positions but only 86 reference positions.
Both `struct_ref_seq_dif` rows mark label position 1 as a cloning artifact.
They cite alanine at reference position 377. That position lies outside
406–491 and Q9UNW9 version 1 has glycine there. The checker verifies
both facts and preserves the reported annotation separately. It leaves
the extra residue unmapped pending [#367](https://github.com/CultureBotAI/RNATraitsMech/issues/367).

| Portion | Archive label | Author | Q9UNW9 |
|---|---|---|---|
| Extra protein residue | 1 | 4 | Unknown |
| Aligned protein segment | 2–87 | 5–90 | 406–491 |
| RNA | 1–20 | 1–20 | Outside the protein reference |

Compare the full aligned segment with the reference. Include the three
residues without coordinates in protein label chain D (author chain B)
of assembly 2. Keep separate SHA-256 digests for the RNA, the deposited
protein, the aligned segment and the full reference. The cloning artifact
remains in the deposited protein digest and coordinate coverage.

## How do the assemblies differ?

Both assemblies share a single coordinate model. Use the archive assembly
membership to pair chains. The RNA chains occur in reverse label order.
Each chain column lists the **label / author** IDs. The positions below
use archive labels.

| Assembly | RNA | RNA with coordinates | Protein | Protein with coordinates | Protein lacking individual atoms |
|---|---|---|---|---|---|
| 1 | B / D | 1–20 | C / A | 1–87 | None reported |
| 2 | A / C | 1–20 | D / B | 1–84 | 1–3, 83 |

In assembly 2 the protein lacks coordinates for label positions 85–87.
The [crystal checks](../scripts/adhoc/partner_crystal.py) distinguish these
missing residues from the four positions with only some atoms absent.
Both polymers in each copy have positive occupancy at every modeled position.

## Repeat privately

Use a trusted checkout with `just install` and `umask 077`. Stage the files
below in `.temp/partner362/` with directory mode 0700 and single-link
regular files at mode 0600. The checker pins the original file digests,
including the UniProtKB header block and its release line paired with
the response body. Recover the original bytes if a live URL changes.
Review a new revision separately.

| File | Source and retrieval time (UTC) | Original format and size |
|---|---|---|
| `PMID_10676814.xml` | [PubMed EFetch](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=10676814&retmode=xml), 2026-12-31T06:13:47Z | HTTP `text/xml`, 7,915 bytes |
| `Q9UNW9.json` | [UniProtKB](https://rest.uniprot.org/uniprotkb/Q9UNW9.json), 2026-12-31T06:14:15Z | HTTP `application/json`, 27,557 bytes |
| `Q9UNW9.json.headers` | Same response | Original HTTP header block, 866 bytes |
| `1ec6-v1-4.cif.gz` | [wwPDB archive](https://files-versioned.rcsb.org/pdb_versioned/data/entries/ec/pdb_00001ec6/pdb_00001ec6_xyz_v1-4.cif.gz), 2026-12-31T06:14:17Z. Revision dated 2024-02-07. | Gzipped mmCIF, HTTP `application/octet-stream`, 71,099 bytes |

```bash
just test -q tests/test_nova2_example.py tests/test_partner_series.py
just verify-nova2-example
just verify-nova2-example --apply
just verify-nova2-example --apply
```

The preview printed a receipt without writing an assessment. On M5 the
first write matched that receipt at 4,409 bytes. Repeating the write
preserved the file's inode and SHA-256. A conflicting saved result stops
the run. Follow the [series procedure](PARTNER_SERIES.md) with all input
directories present. Keep the files and results private under the
[source review](SOURCE_RIGHTS.md) in
[#4](https://github.com/CultureBotAI/RNATraitsMech/issues/4).
