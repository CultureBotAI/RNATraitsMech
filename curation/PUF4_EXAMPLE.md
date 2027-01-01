# Which parts of the yeast Puf4 complex can we verify?

**All 335 deposited protein residues match [UniProtKB P25339](https://www.uniprot.org/uniprotkb/P25339/entry)
positions 554–888.** The synthetic RNA in [3BX2](https://www.rcsb.org/structure/3BX2)
matches the nine-base recognition sequence that [Miller et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC2802072/#P9)
identify in the HO 3′ UTR. The paper describes additional material at
both ends of the comparison. We count one observation of the deposited
pair and leave the complete assayed sequences unresolved.

## Which organism does each identifier describe?

| Evidence | What it identifies | What remains unknown |
|---|---|---|
| UniProtKB P25339, release 2026_04, entry 207, sequence version 2 | *Saccharomyces cerevisiae* S288c reference, NCBITaxon:559292, 888 residues | Identity of the assayed isoform |
| 3BX2 protein source | *S. cerevisiae*, NCBITaxon:4932 | Source strain in the archive |
| 3BX2 expression host | *Escherichia coli*, NCBITaxon:562 | Host strain in the archive |
| 3BX2 synthetic RNA | The experimental recognition segment | RNA taxon and exact natural transcript |

The [checker](../scripts/adhoc/verify_puf4_example.py) joins P25339 to
3BX2 through the structure link for author chains A and B. The pinned
entry omits the primary study from its references. [PubMed](https://pubmed.ncbi.nlm.nih.gov/18327269/),
the archive citation and [the authors' accession list](https://pmc.ncbi.nlm.nih.gov/articles/PMC2802072/#P31)
identify the same study. Its apo structure 3BWT, wild-type complex 3BX2
and mutant complex 3BX3 count together. We checked the coordinate file
for 3BX2 only.

## Where do the sources differ?

- **Protein length.** The [methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC2802072/#P25)
  describe residues 536–888 and four extra N-terminal residues. The
  deposited sequence excludes those four and the 18 positions 536–553.
  The checker compares every deposited residue, including those without
  coordinates. It does not fill the gap from the reference.
- **RNA length.** Both deposited RNA copies have coordinates for
  positions 1–9. The [structure description](https://pmc.ncbi.nlm.nih.gov/articles/PMC2802072/#P28)
  mentions two disordered 5′ bases beyond that segment.
  [Issue #384](https://github.com/CultureBotAI/RNATraitsMech/issues/384)
  tracks the full lengths of both molecules.
- **Protein coordinates.** The paper gives B885 as the last modeled
  residue. Revision 1.2 explicitly marks it missing at label D332.
  [Issue #383](https://github.com/CultureBotAI/RNATraitsMech/issues/383)
  tracks that one-position discrepancy. Both accounts remain in the assessment.

| Assembly | RNA label / author | Protein label / author | Protein label positions with coordinates | Archive author positions | Paper author positions |
|---|---|---|---|---|---|
| 1 | A / C | C / A | 7–334 | 560–887 | 560–887 |
| 2 | B / D | D / B | 9–331 | 562–884 | 562–885 |

All positions use one-based inclusive numbering. The archive supplies a
missing-residue list and omits the atom-level exception table. Each
chain therefore has `null` for `with_unobserved_atoms`. A checked
table with no such exceptions for a chain gives an empty list.
Residue coverage alone cannot establish that every atom was present.

The [historical comparison](PUF4_ARCHIVE.md) finds the same endpoints
in January 2009 and January 2012. The six supplementary figures leave
the complete assayed molecules unresolved.

## What evidence carries over?

The UniProt Consortium annotates PUM-HD at 539–888 with PROSITE-ProRule
PRU00318 (ECO:0000255). Its first 15 positions precede the deposit.
All eight Pumilio repeats fall within the deposit. Their individual
evidence lists are empty in this release. The [series comparison](PARTNER_SERIES.md)
keeps the domain evidence and the human PUM1 repeat citations separate
from the yeast repeats. At reference position 595 the entry records
a sequence conflict (ECO:0000305). The deposited residue at label
position 42 agrees with the reference. The conflict concerns earlier
reports and supplies no evidence of an engineered change in this sample.

The archive reports X-ray diffraction data collected on 2007-07-10,
32,060 observed reflections and a resolution of 2.84 Å. Its starting
model field is unknown. [The authors](https://pmc.ncbi.nlm.nih.gov/articles/PMC2802072/#P28)
used apo Puf4 for molecular replacement. They had solved that model
using part of human PUM1 from 1M8Z. The paper compares the complex
with 1M8Y. The collection date, sample and publication distinguish
this observation from the two human PUM1 studies. The model lineage
limits claims of independent structural confirmation. We have not
compared the raw diffraction images.

## Repeat privately

Use a trusted checkout with `just install` and `umask 077`. Keep the
original inputs as single-link files at mode 0600 under
`.temp/partner377/` at mode 0700. The verifier pins the complete input
digests and the normalized text of manuscript paragraphs P9, P25, P27,
P28 and P31. A different rendering or release requires a new review.

| Input | Source and retrieval time on 2027-01-01 UTC | Format and original size |
|---|---|---|
| `PMID_18327269.xml` | [PubMed EFetch](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=18327269&retmode=xml), 03:39:57 | HTTP `text/xml`, 17,096 bytes |
| `P25339.json` and `P25339.json.headers` | [UniProtKB](https://rest.uniprot.org/uniprotkb/P25339.json), 03:40:13 | HTTP `application/json`, 28,266 bytes and original 866-byte header block |
| `3bx2-v1-2.cif.gz` | [wwPDB revision 1.2](https://files-versioned.rcsb.org/pdb_versioned/data/entries/bx/pdb_00003bx2/pdb_00003bx2_xyz_v1-2.cif.gz), local file timestamp 03:40:14. Revision dated 2024-02-21. | Gzipped mmCIF, HTTP `application/octet-stream`, 152,773 bytes |
| `PMC2802072.html` | [PMC author manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC2802072/), 03:41:30 | HTTP `text/html`, 183,596 bytes |

```bash
just test -q tests/test_puf4_example.py tests/test_puf4_manuscript.py tests/test_partner_series.py
just verify-puf4-example
just verify-puf4-example --apply
just verify-puf4-example --apply
# With all current series directories staged
just verify-partner-series
```

The M5 preview left the output path empty. The first write matched
the revised preview at 7,071 bytes. A second write kept the checksum
and inode. The earlier 7,063-byte assessment from commit `82ec574`
remains archived separately. Only the four atom exception fields changed.
A conflicting file stops the run. At this checkpoint the replay
reproduced all seven assessments unchanged. The [current replay](PARTNER_SERIES.md#replay-without-writing)
lists every required directory.
M5 holds verified copies of the four original inputs in the local
literature catalog. All four publication receipts were pending at
this checkpoint. Keep the files and assessment private under
[the release review](SOURCE_RIGHTS.md).
