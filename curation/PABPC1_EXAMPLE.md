# Which PABPC1 residues match the protein in 1CVJ?

[Deo et al. (1999)](https://pubmed.ncbi.nlm.nih.gov/10499800/) describe
a cocrystal of polyadenylate with the first two RNA recognition domains
of human poly(A)-binding protein. [1CVJ](https://www.rcsb.org/structure/1CVJ)
revision 2.0 supplies the deposited sequences and chain assignments.
All 190 residues of the deposited protein match positions 1–190 of
[UniProtKB P11940](https://www.uniprot.org/uniprotkb/P11940/entry).
The displayed reference P11940-1 has 636 residues in release 2026_04,
entry version 274, sequence version 2.

This is the second private example under
[#328](https://github.com/CultureBotAI/RNATraitsMech/issues/328).
The [first example](PARTNER_EXAMPLE.md) used a different study,
structure and protein. The eight assemblies in 1CVJ count as **one**
observation. The UniProtKB record and the PDB entry cite the same
experiment, [DOI 10.1016/S0092-8674(00)81517-2](https://doi.org/10.1016/S0092-8674%2800%2981517-2).
The primary abstract identifies both partners. The archive provides
the exact boundaries and 2.6 Å X-ray model.

## What has coordinates?

Entity 1 is an 11-residue synthetic RNA. Entity 2 is the expressed
protein fragment. The separate AMP molecules and water are outside
both sequences. The [checker](../scripts/adhoc/verify_pabpc1_example.py)
uses the author-defined assemblies and the identity operation. It
verifies AMP and water labels for every assembly, then compares the
polymer sequence scheme, reference alignments and atom identifiers.
Every polymer atom row must have finite Cartesian coordinates.

Chain pairs below give the archive label first and author identifier
second. For example, label A denotes RNA in assembly 1, while author
chain A denotes its protein. Positions are one-based and inclusive.
Where atoms are present, author and label residue numbers agree. The
protein also uses the same numbering in the reference. The tabulated
intervals use label positions. Missing positions follow from the
deposited spans and the archive's missing-residue rows. Searching for
a run of adenines would leave the placement ambiguous.

| Assembly | RNA chains | RNA with coordinates | RNA with mixed occupancy | Protein chains | Protein with coordinates |
|---|---|---|---|---|---|
| 1 | A / M | 1–9 | 1, 9 | I / A | 11–179 |
| 2 | B / N | 1–7 | 7 | J / B | 11–132, 137–159, 170–175 |
| 3 | C / O | 1–7 | 7 | K / C | 11–178 |
| 4 | D / P | 1–7 | 7 | L / D | 11–132, 137–175 |
| 5 | E / Q | 1–8 | 8 | M / E | 11–178 |
| 6 | F / R | 1–7 | 1, 7 | N / F | 11–101, 112–132, 137–149, 168–173 |
| 7 | G / S | 1–7 | 7 | O / G | 11–175 |
| 8 | H / T | 1–7 | 7 | P / H | 11–103, 113–132, 137–152, 173–175 |

Every position with coordinates here has at least one atom with
positive occupancy. Mixed positions also have atoms with zero occupancy.
Even positive occupancy for one atom cannot establish that a whole
base was resolved or that it contacted a particular residue.

The archive tracks [whole residues](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_pdbx_unobs_or_zero_occ_residues.occupancy_flag.html)
and [individual atoms](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_pdbx_unobs_or_zero_occ_atoms.occupancy_flag.html)
separately. Flag 1 means unobserved and flag 0 means zero occupancy.
No protein position has mixed occupancy here. All eight protein copies
have partial residues. For instance, the archive lists unobserved atoms
in protein positions 107–108 of assembly 1, although both positions
have coordinates. The private field `with_unobserved_atoms` records
these intervals by chain. It is empty for the RNA. This check reconciles
the listed exceptions and does not infer atom completeness from chemistry.

The result keeps the RNA taxon, natural transcript and assayed protein
isoform unknown. The human taxon belongs to the protein reference.
This experiment cannot establish cellular binding, a processing role
for AAUAAA or membership in a reusable trait class.

## Reproduce privately

Use a trusted checkout with `just install` and `umask 077`. Under an
owner-controlled `.temp/`, create `.temp/partner328/` with mode 0700.
Stage three source files and the accompanying private UniProtKB HTTP
headers. Use single-link regular files with mode 0600. Retrieve the
exact snapshots by the SHA-256 values in the checker. An updated
response or a different abstract serialization needs a fresh review.
The live UniProtKB URL can change. Use the stored object matching
`DIGESTS[UNIPROT]`. Use the original `P11940.json.headers` (889 bytes)
retained alongside that response. The checker verifies the entire
header file, then binds its single release line (including CRLF) to the
JSON bytes. A new request will have different headers. The original
block has SHA-256 `519de91ecac4e73807ec899ce2824c0143ec4e377b219d576a20511215e35aa7`.
The [source terms](SOURCE_RIGHTS.md) cover attribution.

| Private filename | Source and date (UTC) | Format and size |
|---|---|---|
| `P11940.json` | [UniProtKB entry](https://rest.uniprot.org/uniprotkb/P11940.json) retrieved 2026-12-31T02:02:37Z. The response header identifies release 2026_04. | HTTP `application/json`, 109,108 bytes |
| `1cvj-v2-0.cif.gz` | [Versioned wwPDB file](https://files-versioned.rcsb.org/pdb_versioned/data/entries/cv/pdb_00001cvj/pdb_00001cvj_xyz_v2-0.cif.gz) retrieved 2026-12-31T02:03:04Z. Revision dated 2024-05-29. | Gzipped mmCIF, HTTP `application/octet-stream`, 295,359 bytes |
| `PMID_10499800.md` | [Primary abstract](https://pubmed.ncbi.nlm.nih.gov/10499800/) retrieved from the private cache 2026-12-31T02:02:12Z. Extractor version 1, abstract only. | Markdown, 1,953 bytes. Original HTTP type unverified. |

Preview and write modes print a short receipt with the size and SHA-256.
Keep it private. The full `--apply` flag writes `assessment.json` once
and rejects conflicting content. Preserve any earlier assessment separately
before running in a fresh directory. Format 2 adds partial-residue intervals
to each chain in the `assemblies` list. One `example` retains separate
SHA-256 values for the RNA, protein fragment and full reference.

```bash
just test -q tests/test_pabpc1_example.py tests/test_partner_example.py tests/test_uniprot_example.py tests/test_rnacompete_protein.py tests/test_attract.py
just verify-pabpc1-example
just verify-pabpc1-example --apply
just verify-pabpc1-example --apply
```

On M5 the revised private result matched the preview receipt at 15,477
bytes and the same SHA-256. Repetition preserved the inode and checksum.
We kept the original 12,463-byte result separately. With the [previous inputs](PARTNER_EXAMPLE.md#reproduce-privately),
`just verify-partner-example` reproduced all 2,970 saved bytes. That check
rejects RNCMPT00168 as evidence for a specific RNA paired with RBFOX1.
It supplies no evidence about PABPC1.

Keep the source files, sequences and both assessments outside Git,
the browser and exports under [the reuse review](SOURCE_RIGHTS.md).
Before expanding toward ten observations, select a third independent
study and check whether the same fields can describe its constructs.
