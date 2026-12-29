# Which protein sequence was in the RNA complex?

**The seven-base synthetic RNA in [2ERR](https://doi.org/10.2210/pdb2ERR/pdb)
was studied with an RNA-binding domain of human RBFOX1.** All 88
residues in the aligned protein segment match positions 109–196 of
the displayed [UniProtKB Q9NWB1](https://www.uniprot.org/uniprotkb/Q9NWB1/entry)
sequence, version 2. This is one structural example for
[#213](https://github.com/CultureBotAI/RNATraitsMech/issues/213).

## Follow the annotation to the experiment

1. In UniProtKB release **2026_04**, check the reviewed human record,
   gene RBFOX1 and taxon 9606. The entry version is **200**. The
   displayed protein Q9NWB1-1 has 397 amino acids. Find the PDB
   reference for **2ERR**, method NMR, chain A, residues 109–196.
2. Within that entry, follow the reference describing the NMR structure
   of residues 109–196 with RNA. Match its PMID and DOI to the primary
   citation in 2ERR revision 1.4 (2024-05-22) and to
   [Auweter et al., PMID 16362037](https://pubmed.ncbi.nlm.nih.gov/16362037/).
   The abstract identifies the RNA in the complex. Check its exact
   sequence against the RNA polymer. Count the study once across the
   three sources and 30 conformers.
3. Use the structure-specific citation. The UniProt function note cites
   [a separate paper](https://pubmed.ncbi.nlm.nih.gov/16537540/).
   A general RNA-binding annotation cannot establish this pair.
4. Read the two polymers and their identifiers together. The UniProt
   chain letter refers to the author chain. Substituting the archive
   label would reverse the partners.

| 2ERR polymer | Entity | Author chain and positions | Archive label chain and positions | Sequence provenance |
|---|---|---|---|---|
| RNA | 1 | B, 197–203 | A, 1–7 | Synthetic RNA with a PDB self-reference. No transcript accession or structured source taxon. |
| Protein segment | 2 | A, 109–196 | B, 22–109 | Q9NWB1 sequence version 2, 109–196. The isoform used in the experiment is unresolved. |

The depositor notes that the RNA sequence occurs naturally in humans.
The synthetic-source taxonomy field is unknown (`?`). Entity 1 refers
back to 2ERR itself. Neither the note nor this self-reference identifies
an endogenous transcript. Keep the human protein taxon on entity 2.

All ranges are one-based and inclusive. The protein polymer has 109
positions. The first 21 are annotated as an expression tag. Exclude
them before comparing the remaining positions to the reference. Verify
the author and label identifiers and both residue names in every model.
Check both reference rows, both alignments and the highest structure
revision, regardless of revision row order. A shared segment
does not uniquely identify an isoform. Leave full-length behavior,
endogenous occupancy and residue-level contacts unassigned.

## How this fits the two projects

[ProteinTraitsMech](https://github.com/CultureBotAI/proteintraitsmech/blob/b6c9489690908a90dddf270969a2fb7cfccb4301/data/grounding/README.md)
separates a versioned protein reference from the evidence for each
occurrence. Here the protein reference identifies a partner of the RNA.
The observation is specific to the two polymers and the experiment.
A reusable RNA trait definition would need separate review under
[#2](https://github.com/CultureBotAI/RNATraitsMech/issues/2).

Keep [RNAcompete RNCMPT00168](ATTRACT.md) separate. That study supports
an in vitro preference. The shared RBFOX1 gene label cannot identify
its experimental material. The [independent workbook check](RNACOMPETE_PROTEIN.md)
matches the authors’ complete RNAcompete insert to positions 69–237.

The [private example check](PARTNER_EXAMPLE.md) validates the saved
assessment against the original sources and tests the preference as a
negative control.

## Repeat privately

Use a trusted checkout, `just install` and `umask 077`. Stage the three
pinned files in `.temp/uniprot/` (0700), with no redirected directories.
Own the parent `.temp/` with sole write access. Use private regular files
(0600) with one link each. Retrieval times below are UTC on 2026-12-29.

| Input | UTC | HTTP type | Bytes | SHA-256 |
|---|---|---|---:|---|
| [Q9NWB1.json](https://rest.uniprot.org/uniprotkb/Q9NWB1.json) | 21:38:51 | application/json | 53,943 | `894197503aec73f84ee8cdfcd42a37bd36454b291631f6a84ad2154d558b8167` |
| [2err-v1-4.cif.gz](https://files-versioned.rcsb.org/pdb_versioned/data/entries/er/pdb_00002err/pdb_00002err_xyz_v1-4.cif.gz) | 21:39:42 | application/octet-stream | 989,448 | `bc4ffe8133fb387ffe98ba4e4d0a88ff3a88e6eb6017f2becee92db4d1b58139` |
| [PMID_16362037.xml](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=16362037&retmode=xml) | 21:41:13 | text/xml | 23,371 | `0a24c57afdefb6eca4cd64e20d64b944ef43a600bd37fc7c5e3415f68a446bcf` |

The private library keys in order are `source:uniprot:Q9NWB1-json`,
`source:wwpdb:2err-1.4-cif-gz` and `pmid:16362037` (abstract).
Use the matching digest. UniProt and PubMed responses can change.
The release comes from the original `X-UniProt-Release` header.
Review any update in a separate checkout.

```bash
just verify-uniprot-example
just verify-uniprot-example --apply
just test -q tests/test_uniprot_example.py tests/test_sam_ii_family.py tests/test_attract.py
```

The [checker](../scripts/adhoc/verify_uniprot_example.py) validates
all three digests before parsing. It uses the sequence letters in the
source files to compute distinct SHA-256 values for the complete
reference, aligned segment and RNA. The result retains identifiers,
intervals and those checksums. Only the full `--apply` option saves
`.temp/uniprot/assessment.json`. The first M5 write matched the preview
and repetition preserved the same 1,612-byte file. A conflict stops
the run. No class, public example or interaction export is added.
See [credits and the release hold](SOURCE_RIGHTS.md).
