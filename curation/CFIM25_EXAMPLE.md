# How does CFIm25 recognize UGUA in two crystals?

[Yang et al. (2010)](https://doi.org/10.1073/pnas.1000848107) report one
study of the human CFIm25 homodimer with two different synthetic RNAs.
Each asymmetric unit contains two copies of CFIm25 (A and B) and one
six-residue RNA (C). The archive lists the same three polymers in
assembly 1 under the identity operation. The authors also describe
RNA contacts with a symmetry mate from **another dimer**, called Bₛ.
Those contacts do not establish binding of a second RNA to the local dimer.

## Where does the RNA bind?

Positions below are one-based, inclusive archive coordinates. Label and
author positions agree. The contact assignments and interpretation of
electron density come from the [Results and Figure 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC2890493/#F1).
The checker verifies the source passages, sequences and occupancy records.
It does not recalculate contacts or fit electron density.

| X-ray deposit | UGUA in C | Pocket of molecule A | Pocket of adjacent Bₛ | Reported G–A interaction |
|---|---|---|---|---|
| [3MDI](https://www.rcsb.org/structure/3MDI) · 2.07 Å | 1–4 | 1–3 | 4–5 | 2 and 6 |
| [3MDG](https://www.rcsb.org/structure/3MDG) · 2.22 Å | 2–5 | 2–5 | 6 | 3 and 5 |

In **3MDI**, the authors report density for all six nucleotides. After
position 5 the RNA folds back. The last base interacts with G2.
A scan for the four-letter motif alone would miss this difference.

In **3MDG**, add one to each paper position. The authors call the first
residue U0 and report weak evidence for its base. The archive gives
zero occupancy to all eight base atoms and to O5′ and C5′. Seven sugar
atoms have positive occupancy. The RNA therefore has coordinates at
all six positions even though its first base lacks convincing density.

Figure 1A names the 3MDG complex with a terminal U but gives a terminal
A in its description of the asymmetric unit. We used the terminal U.
The Results, Figure 1B, [primary abstract](https://pubmed.ncbi.nlm.nih.gov/20479262/),
UniProtKB study annotation and deposited RNA agree. Independent review
of the primary evidence identified the discrepancy and confirmed the
position conversion and the distinction between B and Bₛ.

The [longer RNA assays](https://pmc.ncbi.nlm.nih.gov/articles/PMC2890493/#F4)
support the authors' model for recognition of two sites. Neither crystal
shows simultaneous occupancy of two sites on a single longer RNA.
Leave the native RNA taxon, transcript and cleavage outcome unresolved.
Neither hexamer has an exact AAUAAA match. This comparison adds no trait
class, mapping or publication approval.

## Which protein sequence matches?

Both copies in both deposits match residues 1–227 of the UniProt
Consortium's reviewed [O43809](https://www.uniprot.org/uniprotkb/O43809/entry)
(NUDT21, release 2026_04, entry 213, sequence 1). The human source
(taxon 9606) and expression host (562) have different roles. The
assayed isoform remains unspecified. The mature chain annotation
PRO_0000057150 starts at residue 2. Sequence conflicts at 57
(CAG33200) and 112 and 218 (CAD97606) concern other references.
The Nudix domain annotation at 76–201 comes from PROSITE-ProRule
PRU00794 (ECO:0000255). The paper supplies the recognition evidence.

| Deposit | A with coordinates | B with coordinates | C with coordinates |
|---|---|---|---|
| 3MDI | 29–227 | 21–227 | 1–6 |
| 3MDG | 28–227 | 18–227 | 1–6 |

Every listed residue has at least one atom with positive occupancy.
In 3MDI, chain A residue 218 has a CD1 atom with zero occupancy in
alternate A and 0.50 in alternate B. The verifier requires that exact
exception and checks the archive's alternate label. Unmodeled
N-terminal residues remain part of the deposited sequence comparison.

## Repeat privately

Use the development environment and a private `.temp/partner469/`
directory (0700) with single-link files (0600). The table gives the
retrieval times on 2027-01-02 UTC. The [verifier](../scripts/adhoc/verify_cfim25_example.py)
pins SHA-256 for each file, including the UniProtKB headers, and checks
the release line together with the response body.

| Private input and source | UTC | Bytes | Media type |
|---|---|---:|---|
| [3mdi-v1-2.cif.gz](https://files-versioned.rcsb.org/pdb_versioned/data/entries/md/pdb_00003mdi/pdb_00003mdi_xyz_v1-2.cif.gz) · reused from the [screen](PARTNER_PRIORITIES.md) | 01:57:13 | 110,161 | application/octet-stream |
| [3mdg-v1-2.cif.gz](https://files-versioned.rcsb.org/pdb_versioned/data/entries/md/pdb_00003mdg/pdb_00003mdg_xyz_v1-2.cif.gz) | 20:04:47 | 110,017 | application/octet-stream |
| [O43809.json](https://rest.uniprot.org/uniprotkb/O43809.json) and `O43809.json.headers` | 20:05:39 | 67,986 and 866 | application/json and HTTP headers |
| [PMID_20479262.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=20479262&retmode=xml) | 20:05:54 | 23,670 | text/xml |
| [PMC2890493.html](https://pmc.ncbi.nlm.nih.gov/articles/PMC2890493/) | 20:08:01 | 193,837 | text/html |

Both archive files are revision 1.2 dated 2023-09-06. Require one primary
citation per file and agreement on PMID, DOI and title. Match the abstract
and UniProtKB study to both RNAs. Under Results (`SEC1`), the checker
selects the paragraph in `sec2` describing the asymmetric unit and A6,
and the caption in `F1`. It hashes the text of each after collapsing
whitespace. A change to either requires fresh review.

```bash
just test -q tests/test_cfim25_example.py tests/test_partner_series.py
just verify-cfim25-example
just verify-cfim25-example --apply
just verify-partner-series
```

Preview before the first save. The save refuses to replace an existing
assessment. With the [earlier studies](PARTNER_SERIES.md) present, M5
replayed thirteen studies without changing any assessment. The new
`assessment.json` was 10,523 bytes, SHA-256
`967d516d52095378acbb66ee01b890348b535a1e0b4a5de124fd9f9d6f156c82`.

M5 reused the local 3MDI copy. After catalog retrieval failed for the
new inputs, we retrieved them from the providers and verified the
locally registered copies. Publication remains deferred. Keep all
source files, headers, sequences and assessments private under
[the source policy](SOURCE_RIGHTS.md) and [#4](https://github.com/CultureBotAI/RNATraitsMech/issues/4).
