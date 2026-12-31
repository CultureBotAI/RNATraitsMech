# Which PUM1 repeats fall within the protein in 1M8Y?

**All eight repeats fall inside the deposited fragment.** Its 349
residues match positions 828–1176 of the reviewed human PUM1 reference.
The two crystal assemblies give one observation for the
[study comparison](PARTNER_SERIES.md).

[Wang et al. (2002)](https://pubmed.ncbi.nlm.nih.gov/12202039/) report a
complex of human PUM1 with RNA. We chose [1M8Y](https://www.rcsb.org/structure/1M8Y)
for [#368](https://github.com/CultureBotAI/RNATraitsMech/issues/368) to
test whether the comparison preserves individual repeats within a domain.
RCSB also lists 1M8W and 1M8X for the same paper. We checked only 1M8Y
and counted the study once.

## Which evidence supports each claim?

- The [checker](../scripts/adhoc/verify_pum1_example.py) matches the
  title, PMID 12202039 and [DOI](https://doi.org/10.1016/S0092-8674%2802%2900873-5)
  across PubMed, the structure and UniProtKB. The paper identifies the
  experimental pair. Its mutagenesis work alone cannot establish a
  sequence change in this deposit.
- The X-ray structure, revision 1.3 at 2.60 Å, supplies the synthetic
  ten-nucleotide RNA and deposited protein. Their sequences and the full
  reference have separate checksums. The RNA taxon, natural transcript
  and assayed protein isoform remain unknown.
- [UniProtKB Q14671](https://www.uniprot.org/uniprotkb/Q14671/entry),
  release 2026_04, entry version 213 and sequence version 3, supplies
  the 1,186-residue reference. Q14671-1 is the displayed isoform. The
  structure link assigns author chains A and B to 828–1176. The archive
  reference field extends through 1186. We checked that field separately
  and excluded its last ten residues from the deposited fragment.

## Which intervals did UniProtKB annotate?

The `Domain` feature PUM-HD spans 828–1168. UniProtKB attributes it to
PROSITE-ProRule PRU00318 (ECO:0000255). The eight `Repeat` features
each cite PRU00317 (ECO:0000255) and
[PMID 21397187](https://pubmed.ncbi.nlm.nih.gov/21397187/) (ECO:0000269).
These are UniProtKB's attributions. The [second PUM1 observation](PUM1_ERK2_EXAMPLE.md)
rests on a separate experiment verified against the paper and 3Q0N. The intervals alone cannot identify residue contacts.

| Repeat | Q14671 positions | Repeat | Q14671 positions |
|---|---|---|---|
| Pumilio 1 | 848–883 | Pumilio 5 | 992–1027 |
| Pumilio 2 | 884–919 | Pumilio 6 | 1028–1063 |
| Pumilio 3 | 920–955 | Pumilio 7 | 1064–1099 |
| Pumilio 4 | 956–991 | Pumilio 8 | 1103–1142 |

All positions are one-based and inclusive. Positions 1100–1102 fall
between repeats 7 and 8. The eighth repeat spans 40 residues. Each of
the first seven spans 36.

## How much of each partner has coordinates?

The table gives **label / author** chain IDs and label positions within
one model. RNA positions 1–10 have author numbers 11–20. Protein
positions 1–349 have author numbers 828–1176. Both copies include
all deposited residues in the sequence comparison.

| Assembly | RNA | RNA with coordinates | Protein | Protein with coordinates | Protein missing entirely | Partial protein residues |
|---|---|---|---|---|---|---|
| 1 | A / C | 1–10 | C / A | 1–341 | 342–349 | 341 |
| 2 | B / D | 1–10 | D / B | 1–342 | 343–349 | 341–342 |

Every modeled polymer position has positive occupancy. The
[crystal checks](../scripts/adhoc/partner_crystal.py) distinguish two
kinds of names in the polymer scheme's `auth_mon_id` field.

- RNA uses ADE, URI, GUA and CYT where the atom records use single letters.
- The three partial protein residues have the name ALA in that field.
  The deposited sequence and atom records agree on TYR at position 341
  of chains C and D and MET at position 342 of D. Only backbone atoms
  and CB have coordinates at these positions. The checker verifies the
  exact modeled and missing atom sets. All three positions lie outside
  the repeats. The reason for the name differences remains unresolved
  under [#372](https://github.com/CultureBotAI/RNATraitsMech/issues/372).

## Repeat privately

Use a trusted checkout with `just install` and `umask 077`. Stage the
following files under `.temp/partner368/` with directory mode 0700 and
single-link regular files at mode 0600. The checker verifies digests of
the original files and pairs the UniProtKB release header with the JSON.
If live responses change, recover the original bytes or review a new
revision separately.

| File | Source and retrieval time (UTC) | Original format and size |
|---|---|---|
| `PMID_12202039.xml` | [PubMed EFetch](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=12202039&retmode=xml), 2026-12-31T09:06:20Z | HTTP `text/xml`, 7,147 bytes |
| `Q14671.json` | [UniProtKB](https://rest.uniprot.org/uniprotkb/Q14671.json), 2026-12-31T09:06:37Z | HTTP `application/json`, 94,841 bytes |
| `Q14671.json.headers` | Same response | Original HTTP header block, 866 bytes |
| `1m8y-v1-3.cif.gz` | [wwPDB archive](https://files-versioned.rcsb.org/pdb_versioned/data/entries/m8/pdb_00001m8y/pdb_00001m8y_xyz_v1-3.cif.gz), 2026-12-31T09:06:53Z. Revision dated 2024-02-14. | Gzipped mmCIF, HTTP `application/octet-stream`, 169,433 bytes |

```bash
just test -q tests/test_pum1_example.py tests/test_partner_series.py
just verify-pum1-example
just verify-pum1-example --apply
just verify-pum1-example --apply
```

On M5 the preview printed a receipt without writing. The first write
matched the receipt at 9,003 bytes. The second preserved the inode and
SHA-256. A conflicting result stops the run. Use the
[series procedure](PARTNER_SERIES.md) to check all saved observations.
Keep inputs and assessments private under the [source terms](SOURCE_RIGHTS.md)
and [#4](https://github.com/CultureBotAI/RNATraitsMech/issues/4).
