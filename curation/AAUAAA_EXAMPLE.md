# Which proteins recognize AAUAAA in 6DNH?

[Sun and colleagues](https://pubmed.ncbi.nlm.nih.gov/29208711/) assign
direct recognition to human WDR33 and CPSF30. CPSF160 provides the
scaffold. Count **one study** in the [partner series](PARTNER_SERIES.md),
with three protein references and one synthetic RNA. This tests the
[proposed AAUAAA definition](../data/traits/aauaaa_hexamer.yaml).
The authors used CPSF30 isoform 2. Leave the CPSF160 and WDR33 assay
isoforms, transcript, biological source of the RNA, cleavage, class
review and cross-repository mappings open.

## What the model covers

[6DNH revision 1.2](https://www.rcsb.org/structure/6DNH) supersedes 6BLL.
The 3.4 Å cryo-EM model contains one author-defined assembly with the
identity operation. It includes protein chains A, B and C, RNA chain D
(author E) and three zinc ions on labels E, F and G. Positions below
use one-based inclusive label numbering.

- The deposited RNA has 17 positions. The exact motif occupies 8–13.
  The model has coordinates at 8–14. The archive lists 1–7 and 15–17
  as missing. Labels 1–17 correspond to author positions −6 through 10.
  The motif uses author positions 1–6 and the following base is 7.
- The synthetic source row for entity 4 covers all 17 positions and
  lists NCBITaxon:10633. Preserve that deposited annotation separately.
  The native taxon and transcript remain unknown.
- [Results and Figure 4A](https://pmc.ncbi.nlm.nih.gov/articles/PMC5816196/)
  describe the ordered motif and weak density for the following nucleotide.
  The checker verifies this attribution separately from coordinate coverage.
  It does not recalculate density or infer contacts.
- [8E3I revision 1.1](https://www.rcsb.org/structure/8E3I) has AUUAAA
  at 2–7 on label C (author E) and lacks AAUAAA. The [variant paper](https://pubmed.ncbi.nlm.nih.gov/36130077/)
  reports a bound complex. It is a negative control for exact motif membership
  only. [The separate 8E3I procedure](AUUAAA_EXAMPLE.md) verifies the
  variant study and reuses this control without counting it twice.

## How much of each protein matches?

All three comparisons use reviewed human UniProtKB release 2026_04.
Version numbers below refer to the parent entry and its sequence.
The deposited and reference spans exclude expression tags. Modeled
positions include any tag residues with coordinates.

| Protein and parent | Entry / sequence version | Deposited labels | Matches on selected reference | Modeled labels |
|---|---|---|---|---|
| CPSF160 · [Q10570](https://www.uniprot.org/uniprotkb/Q10570/entry) | 209 / 2 | A 1–1443 | 1–1443 of 1443 | 1–1443 with 12 gaps |
| WDR33 · [Q9C0J8](https://www.uniprot.org/uniprotkb/Q9C0J8/entry) | 198 / 2 | B 16–587 | 1–572 of 1336 | 57–432 |
| CPSF30 · [O95639](https://www.uniprot.org/uniprotkb/O95639/entry) | 204 / 1 | C 2–245 | 1–244 of 244 on O95639-2 | 1–117 |

The reader verifies each gene and its reviewed names before linking the
paper's roles to CPSF1 (CPSF160), WDR33 and CPSF4 (CPSF30). It takes
the chain and aligned interval from the checked archive layout.

The [coverage check](../scripts/adhoc/aauaaa_coverage.py) reconciles
expression tags at B 1–15 and C 1 with the archive discrepancy table.
The reader links each discrepancy to its alignment ID and reference.
It checks every modeled and missing polymer position, including the
unresolved C terminus of each recognizer. Coordinates for C 1 belong
to the tag. All 13,442 atom rows have occupancy 1.00. The archive
has no atom exception table, so `with_unobserved_atoms` is null.
Modeled means at least one atom has coordinates. This does not
establish that every expected atom is present.

The parent O95639 cross-reference gives C 1–269. The deposit identifies
O95639-2. Its [FASTA](https://rest.uniprot.org/uniprotkb/O95639-2.fasta)
matches all 244 aligned residues and independently agrees with removal
of parent positions 191–215 in annotation VSP_008601. Keep the parent
and selected sequence lengths and digests separate. The isoform FASTA
has a pinned release and digest. Do not transfer the parent's numeric
sequence version to it or infer the experimental isoform from this match.

## Which CPSF30 isoform did the authors use?

[Sun et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC5816196/) identify
full-length human CPSF30 in the Results subsection on structure
determination. The protein subsection of Methods mentions both a full-length
protein and a fragment. Its separate statement identifies isoform 2 and
the missing interval 191–215. Read the two passages together to establish
which protein the authors used for the structure.

This assignment agrees with the independently checked O95639-2 reference
and chain C alignment. The modeled residues end before the interval that
distinguishes the isoforms. The [8E3I study](AUUAAA_EXAMPLE.md) supplies
evidence for its own assay only.

## Repeat privately

Use `just install` and `umask 077` in a trusted checkout. Keep originals
as private, single-link files at mode 0600 in `.temp/partner434/` at
mode 0700. Copy the 6DNH and 8E3I gzip files from the
[archive screen](PARTNER_PRIORITIES.md#repeat-the-archive-screen).
The [reader](../scripts/adhoc/verify_aauaaa_example.py) pins the input
bytes in `DIGESTS`. For each UniProtKB response also save the original
header block beside it with `.headers` appended. The reader checks
the block and the release line paired with the body using `HEADERS`.
A new response requires review even if only the header changed.

| Input | UTC on 2027-01-02 | Body bytes | Header bytes checked |
|---|---|---:|---:|
| [Q10570.json](https://rest.uniprot.org/uniprotkb/Q10570.json) | 02:57:22 | 59,698 | 866 |
| [Q9C0J8.json](https://rest.uniprot.org/uniprotkb/Q9C0J8.json) | 02:58:58 | 63,535 | 866 |
| [O95639.json](https://rest.uniprot.org/uniprotkb/O95639.json) | 02:58:07 | 42,579 | 866 |
| [O95639-2.fasta](https://rest.uniprot.org/uniprotkb/O95639-2.fasta) | 02:59:40 | 378 | 894 |
| [PMID_29208711.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=29208711&retmode=xml) | 02:57:37 | 32,522 | — |
| [PMID_36130077.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=36130077&retmode=xml) | 03:00:39 | 21,687 | — |
| `PMC5816196.density.json` · selected Results clause | 02:57:55 | 333 | — |
| `PMC5816196.isoform.json` · two selected passages | Date only | 436 | — |

The density file is a local extract from the rendered article. In the
Results paragraph citing Figure 4A, select from the word “density”
after “revealed” through the next “density” before the parenthesis.
Keep the 17 words private. Use the exact metadata in `publications`
and keys in order `pmcid`, `pmid`, `doi`, `location`, `representation`,
`excerpt`. Save UTF-8 JSON with two-space indentation and a final
newline. Check the clause digest against `EXCERPT` and the file digest
against `DIGESTS`. Preserve the original files. The M5 catalog holds
local imports. Drive publication remains pending.

For [#453](https://github.com/CultureBotAI/RNATraitsMech/issues/453),
the indexed PMC article supplied the two CPSF30 passages on 2027-01-02
UTC. The catalog identifier for the private JSON extract is
`source:pmc:PMC5816196-isoform-json`. Its SHA-256 is
`77b8e3f7c6f098656407d16947735d8a2185a149f4b80f24f69484e624d6dfd9`.

- Use the metadata in `assay_evidence`. In order, save `pmcid`, `pmid`,
  `doi`, `representation`, `results_location`, `results_excerpt`,
  `methods_location` and `methods_excerpt`.
- For Results, take the first five words of the sentence identifying
  full-length human CPSF30. For Methods, take the complete sentence
  identifying the isoform and absent residues, including the final
  period. Preserve the original punctuation, including the en dash.
- Save as UTF-8 JSON with two-space indentation and a final newline.
  Check both passage digests as well as the file digest. Keep the text
  private. The catalog has a local copy, pending publication.

```bash
just test -q tests/test_aauaaa_example.py tests/test_auuaaa_example.py tests/test_partner_series.py tests/test_screen_partner_candidates.py
just verify-aauaaa-example
# Before applying, verify and preserve any earlier assessment as described below.
just verify-aauaaa-example --apply
just verify-partner-series
```

The preview prints the size and digest. The reader refuses to replace
an existing assessment with different contents. Work in a private copy
when migrating. Verify the existing format 2 file against SHA-256
`2ebb830c56a999efe836da8f621e2af684e66bdc4e5fa3a0c37e3e4ae3fbef58`.
Preserve that 9,061-byte file as `assessment-v2-2612e85.json` before
saving format 3 to `assessment.json`. Keep any format 1 pilot separately.

M5 preserved both earlier files and saved a 9,493-byte assessment
with SHA-256 `da68aaff6fd037193912c16a679ca354b1930854fa61d496160d9bc237bac184`.
Only the format version, CPSF30 assay assignment, evidence and input
digest changed. A repeat preserved the file. The twelve-study replay
preserved all checksums and inodes. Keep inputs and assessments out of
Git, Pages and exports under [the source review](SOURCE_RIGHTS.md).
