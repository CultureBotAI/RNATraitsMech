# Which evidence identifies both partners?

[Issue #226](https://github.com/CultureBotAI/RNATraitsMech/issues/226)
tests one private observation. The deposited RNA and protein in
[2ERR](https://www.rcsb.org/structure/2ERR) share structural evidence
from [Auweter et al.](https://pubmed.ncbi.nlm.nih.gov/16362037/).
[RNAcompete RNCMPT00168](RNACOMPETE_PROTEIN.md) also matches the
displayed RBFOX1 reference. Its preference measurements cannot establish
the identity of the bound RNA in 2ERR or a site on a transcript.

## What the validator accepts

The [checker](../scripts/adhoc/verify_partner_example.py) compares a
previously saved [structural assessment](UNIPROT_EXAMPLE.md) with a
fresh reading of the versioned structure, UniProt entry and primary
abstract. It requires equality of every field, including the checksums
and JSON types. Duplicate fields are invalid. Two SHA-256 values pin the
reviewed summaries from #213 and #214 independently of the new read.
If a summary changes, review the evidence before updating the pin.

The private result has format version 1. It contains one `example` and
one `negative_control`. Only the example counts as an observation.

| Field in the example | Interpretation |
|---|---|
| `study` | 2ERR revision 1.4, solution NMR, primary PMID and DOI. All 30 conformers describe one complex. |
| `observation` | Describes the RNA in the deposited complex with the protein domain. |
| `coordinates` | One-based inclusive positions within the named author, archive label and protein reference frames. |
| `rna` | Synthetic entity 1, its sequence SHA-256 and both chain identifiers. The RNA taxon and natural transcript are unknown. |
| `assayed_protein` | Entity 2, the aligned segment checksum, tag exclusion and alignment to the reference. The assayed isoform is unknown. |
| `protein_reference` | Reviewed human Q9NWB1, displayed Q9NWB1-1, release 2026_04, entry version 200, sequence version 2 and full reference checksum. |
| `source_sha256` and `assessment_sha256` | Digests of the three input files and the reviewed structural summary. |

Ranges are one-based and inclusive. The RNA uses author chain B,
197–203, and archive label chain A, 1–7. The protein uses author chain A,
109–196, and label chain B, 22–109. Label positions 1–21 in the protein
are an expression tag. The remaining 88 residues match positions 109–196
of the displayed reference. Keep the taxon of the protein separate from
the source of the RNA.

The control must pass the [RNAcompete checks](RNACOMPETE_PROTEIN.md)
and share the entire versioned protein reference. Its reported insert
matches positions 69–237. The same validator then tests the proposed pair
against this evidence. The control carries its own displayed reference ID,
sequence version and one-based inclusive coordinate convention. Only the absence of an identified RNA partner in
the preference evidence counts as the expected rejection. Missing or
changed input files stop the run. The control retains its four source
digests, including both [ATtRACT study files](ATTRACT.md), separately
from the evidence supporting the pair.

This check validates a single reviewed observation. It cannot establish
individual residue contacts, occupancy in cells, family membership or
a reusable trait. Keep natural occurrences and family identity under
[#2](https://github.com/CultureBotAI/RNATraitsMech/issues/2). The
[reuse limits](SOURCE_RIGHTS.md) and release review under
[#4](https://github.com/CultureBotAI/RNATraitsMech/issues/4) still apply.

## Reproduce privately

Use a trusted checkout with `just install` and `umask 077`. Under an
owner-controlled `.temp/`, create `.temp/partner226/` with mode 0700.
Use private regular files with mode 0600, one link each and no redirected
paths. Keep console output private.

1. Copy the three [#213 inputs](UNIPROT_EXAMPLE.md#repeat-privately) and
   four [#214 inputs](RNACOMPETE_PROTEIN.md#reproduce-the-comparison-privately)
   into this directory with their original filenames. Both sets require
   the same Q9NWB1.json. Verify equality before keeping one copy. This
   leaves six source files.
2. Copy the saved #213 assessment here as `candidate.json`. To reproduce
   that input from scratch, follow the #213 procedure in its separate
   directory. Keep the original. The expected SHA-256 for its standard
   serialization begins with `7d93023017ca40fc`. The checker stores both
   full pins. It recomputes the control from source without saving a
   second observation.
3. Run the commands below from the repository root.

```bash
just test -q tests/test_partner_example.py tests/test_uniprot_example.py tests/test_rnacompete_protein.py tests/test_attract.py
just verify-partner-example
just verify-partner-example --apply
just verify-partner-example --apply
```

Preview prints the result without creating an assessment. Only the full
`--apply` flag writes `.temp/partner226/assessment.json`. A conflicting
file stops the run. Preserve any earlier PR result separately before a
fresh run. On M5 the reviewed write matched all 2,970 preview bytes.
A repeat preserved the inode and checksum. Keep candidates, sources,
sequences and results outside Git, the browser and data exports.
