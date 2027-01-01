# Can two studies of the same PUM1 fragment count separately?

**Yes for the diffraction experiments. The 3Q0N analysis relied on
1M8Y.** [Lu and Hall (2011)](https://pmc.ncbi.nlm.nih.gov/articles/PMC3063405/)
collected new data for a different RNA. They used the PUM1 structure
from [1M8Y](PUM1_EXAMPLE.md) as the search model for molecular
replacement. We count one observation per study and retain that link.
The two models cannot serve as independent confirmations of a contact.

## What distinguishes the experiments?

The [2011 paper, Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC3063405/#T1)
groups five deposits under PUM1 and three under PUM2. It lists **two**
PUM1 complexes with an erk2 NRE. We chose [3Q0N](https://www.rcsb.org/structure/3Q0N)
because its column reports the higher resolution of the two, 2.4 Å.
The [checker](../scripts/adhoc/verify_pum1_erk2_example.py) verifies the
protein heading, RNA, deposit and resolution in the same column.
[PubMed](https://pubmed.ncbi.nlm.nih.gov/21397187/) lists all eight
deposits, 3Q0L through 3Q0S, under the same article. We checked the
coordinate file for 3Q0N only. The other seven add no observations here.

| Evidence | [Wang et al.](https://pubmed.ncbi.nlm.nih.gov/12202039/) | [Lu and Hall](https://doi.org/10.1016/j.str.2010.12.019) |
|---|---|---|
| Archive entry | [1M8Y](https://www.rcsb.org/structure/1M8Y) v1.3 | [3Q0N](https://www.rcsb.org/structure/3Q0N) v1.3 |
| Data collection date | 2001-03-07 | 2008-07-05 |
| Crystal space group | P 21 21 21 | C 1 2 1 |
| Resolution | 2.60 Å | 2.40 Å |
| Deposited synthetic RNA | 10 nucleotides | 8 nucleotides |
| Human PUM1 reference positions | 828–1176 | 828–1176 |

The collection dates and space groups come from the two versioned
archive files. The 3Q0N file reports 31,306 observed reflections.
It records molecular replacement and leaves the starting model ID
unknown. The authors name 1M8Y in *Crystallization and Structure
Determination*. The checker verifies the complete model attribution
sentence by digest after normalizing whitespace. This keeps any qualifier
about which protein the model applies to. That matters when deciding what to count
under [#373](https://github.com/CultureBotAI/RNATraitsMech/issues/373).

The [series replay](PARTNER_SERIES.md) permits exactly this pair to
share [UniProtKB Q14671](https://www.uniprot.org/uniprotkb/Q14671/entry).
Both deposits match all 349 residues in the same segment. We reused
the pinned response from release 2026_04, entry version 213, sequence
version 3, including the PUM-HD domain and eight [repeat annotations](PUM1_EXAMPLE.md).
The replay compares the full protein reference, segment and source
digests and requires different deposited RNA checksums. The earlier
UniProtKB citation of the second paper for repeat annotations supplies
no extra binding evidence.

## How are the chains paired?

The archive assigns protein entity 1 and RNA entity 2 in 3Q0N.
The label and author chain letters agree. The authors and PISA assign
two assemblies in one model. Protein labels 1–349 correspond to author
numbers 828–1176. RNA labels and author numbers both run from 1 to 8.
All intervals below use one-based inclusive labels.

| Assembly | RNA chain and positions with coordinates | Protein chain and positions with coordinates | Protein positions missing individual atoms |
|---|---|---|---|
| 1 | C, 1–8 | A, 1–341 | 20, 45 |
| 2 | D, 1–7 | B, 1–340 | 4, 45, 318, 325–326, 338–339 |

The sequence comparison includes the last nucleotide of chain D and
the protein tails without coordinates. The RNA is synthetic. The
archive says the sequence occurs in humans but leaves its taxonomy
field empty. The RNA taxon, natural transcript and assayed protein
isoform remain unknown.

At methionine 932 (chain A, label 105), each of five atoms has two
locations. The [crystal checker](../scripts/adhoc/partner_crystal.py)
requires both A (0.44) and B (0.56) for CA, CB, CG, SD and CE at
that position. Both locations contribute to one residue. The exception
applies only to these atoms in this deposit.

## Repeat privately

Use a trusted checkout with `just install` and `umask 077`. Stage the
original files in `.temp/partner373/` with directory mode 0700 and
single-link regular files at mode 0600. Use private copies of the
original UniProtKB response and header from `.temp/partner368/`.
Keep the pinned bytes if a live endpoint changes and review a new
version separately.

| Input | Source and retrieval time (UTC) | Format and original size |
|---|---|---|
| `PMID_21397187.xml` | [PubMed EFetch](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=21397187&retmode=xml), 2026-12-31T21:02:33Z | HTTP `text/xml`, 21,360 bytes |
| `PMC3063405.bioc.xml` | [NCBI BioC](https://www.ncbi.nlm.nih.gov/research/bionlp/RESTful/pmcoa.cgi/BioC_xml/PMC3063405/unicode), 2026-12-31T21:03:28Z | Author manuscript, HTTP `text/xml`, 73,744 bytes |
| `3q0n-v1-3.cif.gz` | [wwPDB archive](https://files-versioned.rcsb.org/pdb_versioned/data/entries/q0/pdb_00003q0n/pdb_00003q0n_xyz_v1-3.cif.gz), 2026-12-31T21:02:43Z. Revision dated 2024-02-21. | Gzipped mmCIF, HTTP `application/octet-stream`, 162,766 bytes |
| `Q14671.json` and `Q14671.json.headers` | [UniProtKB](https://rest.uniprot.org/uniprotkb/Q14671.json), 2026-12-31T09:06:37Z | HTTP `application/json`, 94,841 bytes and original 866-byte header block |

```bash
just test -q tests/test_pum1_erk2_example.py tests/test_partner_series.py
just verify-pum1-erk2-example
just verify-pum1-erk2-example --apply
just verify-pum1-erk2-example --apply
just verify-partner-series
```

The preview printed a receipt without saving an assessment. The first
M5 write matched it at 10,057 bytes. A repeat preserved the checksum
and inode. A conflicting saved file stops the run. The six-study replay at this checkpoint preserved all checksums and
inodes. See the [current series](PARTNER_SERIES.md) for all required
directories. Keep inputs and assessments private
under [the release review](SOURCE_RIGHTS.md).
