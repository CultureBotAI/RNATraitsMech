# Which RNA–protein study should come next?

Next, evaluate 8E3I against [6DNH](AAUAAA_EXAMPLE.md).
6DNH connects a [proposed RNA trait](../data/traits/aauaaa_hexamer.yaml) to
two proteins that recognize the motif. Its closest comparison, 8E3I,
binds a different sequence. The two structures let us test whether we
can distinguish binding from membership in the exact sequence class.

**Eleven studies are verified.** Of the three candidates below, two remain.
The order is local to [UniProtKB at source rank 20](source_queue.tsv).
It weighs a direct test of an existing definition first, reuse of the
same protein comparisons second, and the extra work for each assembly.

| Priority | Primary evidence | Why here and what to check |
|---|---|---|
| 11 · [6DNH](https://www.rcsb.org/structure/6DNH) | [PMID 29208711](https://pmc.ncbi.nlm.nih.gov/articles/PMC5816196/) reports human CPSF30 and WDR33 recognizing AAUAAA. CPSF160 serves as a scaffold. | This tests the exact motif and the distinction between direct recognition and membership in the complex. Verified as [one study with three proteins](AAUAAA_EXAMPLE.md). The assayed isoform remains unresolved. |
| 12 · [8E3I](https://www.rcsb.org/structure/8E3I) | [PMID 36130077](https://pubmed.ncbi.nlm.nih.gov/36130077/) reports recognition of AUUAAA. | Reuse the three aligned protein comparisons. The variant supports binding but fails the exact AAUAAA criterion. Currently a bound control only. Verify independently before adding a study. Check the change in chain labels before comparing partners. |
| 13 · [3MDI](https://www.rcsb.org/structure/3MDI) | [PMID 20479262](https://pubmed.ncbi.nlm.nih.gov/20479262/) reports UGUA recognition by a CFIm25 homodimer. | This adds a different reference and reuses X-ray coverage checks. It needs a two-protein-copy assembly check and addresses a different motif. Count [3MDG](https://www.rcsb.org/structure/3MDG) from the same paper with this study. |

Before counting 8E3I, check the assembly, coverage and evidence for
each partner. Compare repeated accessions explicitly across the two studies.

## What the deposited sequences show

The [screen](../scripts/adhoc/screen_partner_candidates.py) uses complete
deposited RNA polymers. Positions are one-based and inclusive. Label
chain IDs precede author chain IDs.

| Deposit | RNA label / author | Length | Motif span in the deposited polymer | Exact AAUAAA |
|---|---|---:|---|---|
| 6DNH | D / E | 17 | AAUAAA at 8–13 | Yes |
| 8E3I | C / E | 11 | AUUAAA at 2–7 | No |
| 3MDI | C / C | 6 | UGUA at 1–4 | No |

[Figure 4A and the accompanying Results](https://pmc.ncbi.nlm.nih.gov/articles/PMC5816196/)
describe density for seven of the 17 residues in the first study.
The six motif residues are ordered. The following nucleotide has weak
density. Keep this observation separate from the full polymer length.
The archive lists 6DNH as the replacement for 6BLL.

### Compare proteins by reference interval

The archive assigns the same reference intervals to the following
proteins in 6DNH and 8E3I. Each pair of aligned **deposited** segments
matches exactly. The screen compares those strings to each other.
[The separate 6DNH replay](AAUAAA_EXAMPLE.md) also compares each segment
to a selected UniProtKB reference.

| Protein and archive reference | Reference span | 6DNH label / author and polymer span | 8E3I label / author and polymer span |
|---|---:|---|---|
| CPSF160 · [Q10570](https://www.uniprot.org/uniprotkb/Q10570/entry) | 1–1443 | A / A 1–1443 | A / A 1–1443 |
| WDR33 · [Q9C0J8](https://www.uniprot.org/uniprotkb/Q9C0J8/entry) | 1–572 | B / B 16–587 | D / B 1–572 |
| CPSF30 · [O95639](https://www.uniprot.org/uniprotkb/O95639/entry), isoform O95639-2 | 1–244 | C / C 2–245 | B / C 2–245 |

A join on label B alone would pair WDR33 with CPSF30. The alignment
also excludes the first 15 WDR33 positions in 6DNH and the first
CPSF30 position in each deposit. Preserve those positions outside the
reference spans. In 3MDI, chains A and B map to the same protein entity
and reference interval, [O43809](https://www.uniprot.org/uniprotkb/O43809/entry)
1–227. One RNA chain accompanies the two copies.

## What would qualify the next example?

1. Pin the primary publication, archive revision and current reviewed
   UniProtKB response for each reference. Check entry and sequence
   versions, individual aligned residues, unaligned ends and differences.
   For O95639-2 obtain the specific isoform sequence. A deposit's
   isoform field alone cannot identify the assayed isoform.
2. Verify assembly membership and coordinate coverage for each polymer
   with the appropriate experimental method. Use the paper to assign
   direct recognition or scaffold roles. Density, co-occurrence and
   sequence matching answer different questions.
3. Test a wrong chain join, missing copy, shifted alignment and lost
   isoform. Include a saved and fresh report with the same error.
   The bound variant must still fail exact motif membership.
4. Count one study across its deposits and partners. Check a preview,
   a private save and a repeat against the [eleven-study baseline](PARTNER_SERIES.md).
   Leave transcript identity, cleavage, class review and cross-repository
   mappings as separate decisions. Keep [source restrictions](SOURCE_RIGHTS.md)
   in force.

## Repeat the archive screen

Use `just install` in a trusted checkout and `umask 077`. Put these
original, single-link gzip files at mode 0600 in `.temp/partner432/`
at mode 0700. Each HTTP response was `application/octet-stream`.
Times are UTC on 2027-01-02. All three files matched the M5 literature
catalog locally. Drive lookup failed and publication remained deferred.

| Private file and exact source | Retrieved | Bytes | Catalog identifier |
|---|---|---:|---|
| [6dnh-v1-2.cif.gz](https://files-versioned.rcsb.org/pdb_versioned/data/entries/dn/pdb_00006dnh/pdb_00006dnh_xyz_v1-2.cif.gz) | 01:56:02 | 336,293 | `source:wwpdb:6dnh-1.2-cif-gz` |
| [8e3i-v1-1.cif.gz](https://files-versioned.rcsb.org/pdb_versioned/data/entries/e3/pdb_00008e3i/pdb_00008e3i_xyz_v1-1.cif.gz) | 01:56:41 | 332,286 | `source:wwpdb:8e3i-1.1-cif-gz` |
| [3mdi-v1-2.cif.gz](https://files-versioned.rcsb.org/pdb_versioned/data/entries/md/pdb_00003mdi/pdb_00003mdi_xyz_v1-2.cif.gz) | 01:57:13 | 110,161 | `source:wwpdb:3mdi-1.2-cif-gz` |

```bash
just test -q tests/test_screen_partner_candidates.py tests/test_partner_series.py
just screen-partner-candidates
```

The script checks the SHA-256 pins in `DIGESTS`, primary PMIDs, polymer
and alignment rows, and the label and author IDs seen in atom rows.
It strips whitespace and requires agreement between deposited and canonical
polymer strings. It reports motif starts and whether aligned protein
segments agree. It reads no UniProtKB or article files, infers no
contacts and writes no assessment. Any source refresh needs a new review.
