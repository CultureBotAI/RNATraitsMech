# Which evidence can we reuse across three RNA–protein studies?

Count one observation per primary experiment in this pilot. Each paper
identifies both partners, the deposit supplies their experimental
sequences and UniProtKB identifies the reference protein. The same
experiment appears in all three sources. Extra database records, crystal
copies and NMR conformers do not add independent observations.

| Study and procedure | Protein reference | Aligned segment | What the checker must preserve |
|---|---|---|---|
| [2ERR](PARTNER_EXAMPLE.md) · [PMID 16362037](https://pubmed.ncbi.nlm.nih.gov/16362037/) | [Q9NWB1](https://www.uniprot.org/uniprotkb/Q9NWB1/entry), sequence version 2 | 109–196, 88 of 88 identical | Exclude the expression tag from the aligned span. Count 30 NMR conformers once. Reject preference-only evidence for an individual RNA. |
| [1CVJ](PABPC1_EXAMPLE.md) · [PMID 10499800](https://pubmed.ncbi.nlm.nih.gov/10499800/) | [P11940](https://www.uniprot.org/uniprotkb/P11940/entry), sequence version 2 | 1–190, 190 of 190 identical | Keep the 11-residue polyadenylate separate from AMP. Check missing residues and atom occupancy for eight assemblies. |
| [1URN](U1A_EXAMPLE.md) · [PMID 7984237](https://pubmed.ncbi.nlm.nih.gov/7984237/) | [P09012](https://www.uniprot.org/uniprotkb/P09012/entry), sequence version 3 | 2–98, 95 of 97 identical | Preserve two engineered differences and the one-position numbering offset. Check the RNA hairpin in three assemblies. |

## Shared checks

- [Source verification](../scripts/adhoc/partner_sources.py) checks private
  staging paths and pinned file digests before parsing. The two X-ray
  cases also verify the saved UniProtKB header block against the exact
  JSON response. The earlier 2ERR procedure retains its original release pin.
- [Crystal coverage](../scripts/adhoc/partner_crystal.py) reconciles label
  and author chains, residue numbering, component names, atom coordinates,
  missing positions and assembly members. This covers the two selected
  single-model deposits with an identity operation. Every atom row,
  including water and other nonpolymers, must have finite coordinates,
  occupancy between zero and one inclusive and no alternate site.
  Only polymer atoms contribute to residue coverage. The 2ERR checker
  handles the NMR ensemble separately.
- [Series replay](../scripts/adhoc/verify_partner_series.py) runs each
  checker on its own sources, compares the saved assessment byte for byte
  and verifies a common set of fields. It checks experiment and reference
  identifiers, format and archive revisions, versions, one-based inclusive
  spans, residue counts, digests and explicit unknowns. Each aligned
  residue must either match the reference or have a documented difference.
  The individual checker validates the actual difference.
- For these three selected cases, each PMID, DOI, PDB entry and reviewed
  protein accession must be distinct and agree with the expected study.
  This tests independence in a small, curated set. Other studies can
  legitimately share a protein accession. Assess that situation separately
  before extending the check.

## Replay without writing

Use the private input and assessment directories from the three
procedures in the same checkout. Keep the original files and use
`umask 077`. Each directory contains its own `assessment.json`.

| Directory under `.temp/` | Local format | Procedure |
|---|---|---|
| `partner226/` | 1 with a negative control | [2ERR](PARTNER_EXAMPLE.md#reproduce-privately) |
| `partner328/` | 2 with assembly coverage | [1CVJ](PABPC1_EXAMPLE.md#reproduce-privately) |
| `partner359/` | 1 with construct differences | [1URN](U1A_EXAMPLE.md#repeat-privately) |

```bash
just verify-partner-series
```

The command has no write mode. It reports the count only after all three
checks pass. On M5 the result was three. The original files retained their
checksums and inodes. The 2ERR control still rejected RNAcompete
RNCMPT00168 as evidence for the identity of an individual RNA.

## What to test next

The replay reads the `Domain` annotations from each pinned UniProtKB
2026_04 entry and checks which intervals overlap the aligned fragment.
It requires exact endpoints and checks the domain names. The overlapping
RNA recognition motifs (RRMs) span Q9NWB1 positions 117–193,
P11940 positions 11–89 and 99–175, and P09012 positions 10–89.
These annotations describe the reference protein. The primary studies
supply the binding evidence. The three cases therefore leave other protein
domain families untested. [Issue #362](https://github.com/CultureBotAI/RNATraitsMech/issues/362)
tracks a fourth independent example outside that family.

The replay does not import new accessions, infer a natural transcript,
authorize a cross-repository assertion or promote a class. Keep all
experimental inputs and assessments out of Git, Pages and exports
under [the release review](SOURCE_RIGHTS.md).
