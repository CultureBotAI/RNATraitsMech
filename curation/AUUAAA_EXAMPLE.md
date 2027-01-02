# Does the bound variant in 8E3I qualify as AAUAAA?

No. [Gutierrez et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC9745836/)
report a bound **AUUAAA** variant. The complete 11-position RNA in
[8E3I revision 1.1](https://www.rcsb.org/structure/8E3I) matches the
RNA reported in Results and has no exact [AAUAAA](../data/traits/aauaaa_hexamer.yaml).
This is a counterexample for exact sequence membership. Treating it as
an unbound RNA would reverse the experimental finding.

Count the study once in the [partner series](PARTNER_SERIES.md).
The [6DNH reader](AAUAAA_EXAMPLE.md) still uses this same archive and
abstract as a control. That use adds no extra observation. The two
papers report different RNAs and separate cryo-EM maps. The 8E3I
deposit links [EMD-27866](https://www.ebi.ac.uk/emdb/EMD-27866) at
2.53 Å. Its fitting record and the paper's model-building section
identify 6DNH as the starting model. Keep that dependence explicit.

## Which positions have coordinates?

Use one-based inclusive label numbering. RNA label C (author E)
spans 1–11, corresponding to author positions 0–10. The synthetic
source record lists NCBITaxon:9606. Leave the native taxon and
transcript unknown.

- AUUAAA occupies labels 2–7, author positions 1–6. The paper reports
  density for the six motif residues and the following phosphate
  (Figure 2A and Results).
- Label 8 (author 7) has only four modeled atoms associated with that
  phosphate. The atom exception table lists 16 missing atoms at this
  position. The checker reconciles the two sets separately. Do not count
  seven complete RNA residues.
- The residue exception table accounts for labels 1 and 9–11. The
  author-defined assembly has one identity operation, four polymer
  chains and three zinc ions on labels E, F and G.

## Which proteins support the interpretation?

The three aligned sequences match the same reviewed human UniProtKB
references used for 6DNH. Compare by accession and interval. For
example, the WDR33 label changed from B to D while its author ID
remained B. The parent entry and sequence versions below are for
release 2026_04.

| Partner | Label / author | Label interval aligned | Reference interval | Entry / sequence version | Labels with coordinates |
|---|---|---|---|---|---|
| CPSF160 · [Q10570](https://www.uniprot.org/uniprotkb/Q10570/entry) | A / A | 1–1443 | 1–1443 | 209 / 2 | 1–1443 with 12 gaps |
| WDR33 · [Q9C0J8](https://www.uniprot.org/uniprotkb/Q9C0J8/entry) | D / B | 1–572 | 1–572 | 198 / 2 | 42–417 |
| CPSF30 · [O95639](https://www.uniprot.org/uniprotkb/O95639/entry) | B / C | 2–245 | 1–244 of [O95639-2](https://rest.uniprot.org/uniprotkb/O95639-2.fasta) | 204 / 1 | 1–117 |

Figure 2C and the accompanying Results support direct recognition by
CPSF30 and WDR33. Record CPSF160 as a complex member here. The paper
discusses its scaffold role in the context of earlier AAUAAA work.
Fip1 was in the sample but absent from the reported density. It has
no modeled chain in this assembly.

Figure 1A identifies CPSF30 isoform 2 and the missing parent interval
191–215. The authors also identify this isoform in Methods. The
244-residue FASTA agrees with annotation VSP_008601 on the 269-residue
parent and with all 244 aligned residues. The parent PDB link gives
C 1–269. Keep this cross-reference separate from the aligned span.
The deposit marks label B1 as an expression tag. The reported
C-terminal His tag is separate and has no aligned span here. The
assayed isoforms of CPSF160 and WDR33 remain unresolved.
The [6DNH assay](AAUAAA_EXAMPLE.md#which-cpsf30-isoform-did-the-authors-use)
has its own evidence for the same isoform in the earlier paper.

## Repeat privately

Use `just install` in a trusted checkout and `umask 077`. Create
`.temp/partner452/` at mode 0700. Use single-link files at mode 0600.
The [reader](../scripts/adhoc/verify_auuaaa_example.py) verifies all
source digests before parsing and checks each original UniProtKB header
block and the release line paired with its body.

1. Copy the [8E3I archive](PARTNER_PRIORITIES.md#repeat-the-archive-screen)
   and the original [PubMed and UniProtKB inputs](AAUAAA_EXAMPLE.md#repeat-privately)
   from the 6DNH staging directory. Use only `8e3i-v1-1.cif.gz`,
   `PMID_36130077.xml`, `Q10570.json`, `Q9C0J8.json`, `O95639.json`,
   `O95639-2.fasta` and the four matching `.headers` files.
2. Add `PMC9745836.xml` from [Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC9745836/fullTextXML).
   The 75,796-byte JATS XML was retrieved at 05:37:41 UTC on 2027-01-02.
   Its SHA-256 is `7e83f053b740925bf07c8b2fb911694f3274e84cddb584d68d18b64294150ebe`.
   M5 registered the verified file locally. Catalog publication remains
   pending. Review any refreshed source before changing the pins.
   The reader also checks the combined SHA-256 of six passages in order.
   These are the Figure 1 caption, the methods for the proteins and the
   model, the overall structure paragraph and both binding paragraphs.
   It collapses whitespace within each passage and joins them with a
   newline. Recheck the actual claims if this fingerprint changes.
3. Run the tests and compare the preview and saved receipts. The final
   command also needs the eleven earlier private assessments and inputs.

```bash
just test -q tests/test_auuaaa_example.py tests/test_aauaaa_example.py tests/test_partner_series.py
just verify-auuaaa-example
just verify-auuaaa-example --apply
just verify-partner-series
```

M5 saved one 9,228-byte assessment with SHA-256
`bfe10cdcc067f796457f73fe28a2f5ec4750f02c640efabd904e17e4fb5e23d4`.
A repeat preserved the saved file. The series verified twelve studies
across twelve protein accessions without changing any assessment's
checksum or inode. Keep inputs, sequences and assessments private
under [the source review](SOURCE_RIGHTS.md). No native transcript,
cleavage event, class decision or cross-repository mapping follows.
