# Which RBFOX1 segment did RNAcompete test?

**All 169 residues of the insert reported for RNCMPT00168 match positions
69–237 of the displayed human RBFOX1 reference.** The match is exact and
occurs once in [UniProtKB Q9NWB1-1](https://www.uniprot.org/uniprotkb/Q9NWB1/entry),
sequence version 2. Coordinates are one-based and inclusive. The experiment
supports an in vitro RNA sequence preference. It does not identify a bound
transcript, a site or the full-length isoform of origin.

## Evidence for the connection

1. Follow the [ATtRACT check](ATTRACT.md) from M159_0.6 to
   [Ray et al. (2013), PMID 23846655](https://doi.org/10.1038/nature12311).
   Check the [authors’ report](https://hugheslab.ccbr.utoronto.ca/supplementary-data/RNAcompete_eukarya/Experiment_reports/RNCMPT00168/RNCMPT00168_report.html)
   for RNCMPT00168, human RBFOX1. The four motif rows, report and supplement
   describe one study. The matrix number and experiment number belong to
   separate databases.
2. Open the RBP library workbook from the [study supplement](https://hugheslab.ccbr.utoronto.ca/supplementary-data/RNAcompete_eukarya/).
   Its Legend defines `Motif_ID` as the experiment key. The second sheet,
   `Master List--Plasmid Info`, contains exactly one such row for RNCMPT00168.
   Row 145 gives ENSG00000078328, RBFOX1, Homo sapiens, plasmid pTH8136
   and hybridization 638. Cell H145 labels the material RBR, a region
   containing an RNA-binding domain and flanking residues. The authors
   report the amino acids of the insert in G145 (`Construct_AA_seq`).
   They supply no versioned UniProt accession in this row.
3. Compare the entire field, without trimming, to the 397-residue displayed
   sequence in UniProtKB release 2026_04, entry version 200, taxon 9606.
   The reference interval comes from this comparison. The supplement
   describes GST tagging at study level. The insert excludes any additional
   tag or linker. Their sequence and boundaries in the assayed protein
   remain unresolved. This check concerns the reported material. It cannot
   confirm the composition of the experimental preparation.
4. Check alternative product annotations in that same entry. All annotated
   changes for Q9NWB1-2, -4 and -5 lie outside the matched interval. The
   change for Q9NWB1-3 spans 226–253 and overlaps it. The checker verifies
   and records each alternative product’s change intervals in displayed
   coordinates. The insert cannot distinguish several
   isoforms. We did not assess specificity across paralogs.

The [2ERR complex](UNIPROT_EXAMPLE.md) covers a different segment
(109–196) in a separate study. Its synthetic RNA, tag and chain coordinates
provide no evidence about RNAcompete. [#226](https://github.com/CultureBotAI/RNATraitsMech/issues/226)
checks the distinction in a [private example](PARTNER_EXAMPLE.md) under #2. Keep #4 open
for release review. No trait record or public sequence is added.

## Reproduce the comparison privately

Start with a fresh `.temp/rnacompete214/` with mode 0700 under an owner-controlled
`.temp/` in a trusted checkout. Place four regular files there with mode
0600, each with one link. Keep the exact names and digests. Reuse the
[archive and experiment report](ATTRACT.md#reproduce-the-private-check)
and [Q9NWB1.json](UNIPROT_EXAMPLE.md#repeat-privately) from the earlier
checks. Only the reference JSON is needed from the structural example.

The fourth file is [SupplementaryData1_RNAcompete_master_file.xlsx](https://hugheslab.ccbr.utoronto.ca/supplementary-data/RNAcompete_eukarya/SupplementaryData1_RNAcompete_master_file.xlsx).
The unversioned XLSX response on 2026-12-29 at 22:35:34 UTC contained
2,677,507 bytes. Its HTTP Last-Modified value was 2026-10-07 15:08:52 UTC.
Use private library key `source:rnacompete:Ray2013-RBP-library-xlsx` and SHA-256
`3da82ac06deae33264ff2d49f83cd5302dc9d12ccb559032b84d93fdaf42f261`.
Review changed bytes and [source rights](SOURCE_RIGHTS.md) before reuse.

After `just install`, run from the repository root.

```bash
just verify-rnacompete-protein
just verify-rnacompete-protein --apply
just test -q tests/test_rnacompete_protein.py tests/test_attract.py tests/test_uniprot_example.py
```

The [offline checker](../scripts/adhoc/verify_rnacompete_protein.py)
checks the pinned files, reuses the ATtRACT checks and reads only static
cells from the master list. Review the legend, sheet name, study attribution
and tag context manually. The first command prints a summary. Only the
full `--apply` flag saves `assessment.json` in the private directory. On
M5 the preview matched all 2,476 saved bytes and a repeat preserved the same
file. If you ran the initial PR version, preserve its result separately
before replaying. A conflicting output stops the run. Keep inputs, raw sequences
and the assessment out of Git, Pages and exports.
