# Why does an 18-base-pair RNA have two 19-residue strands?

[Lu and Steitz](https://pmc.ncbi.nlm.nih.gov/articles/PMC15747/) report
that L25 binds a 5S rRNA fragment containing loop E. Each strand has
one extra nucleotide at its 3′ end. The authors observed that these
ends remained unpaired in the crystal. [1DFU](https://www.rcsb.org/structure/1DFU)
contains both complete strands in one assembly with L25.

The [checker](../scripts/adhoc/verify_l25_example.py) counts one study.
It keeps a separate sequence digest and coordinate record for each
strand. The [abstract](https://pubmed.ncbi.nlm.nih.gov/10696113/)
supports the 18-base-pair description. The overhangs and their pairing
state come from the Results. Coordinate coverage alone cannot establish
pairing. We do not assign individual base pairs or infer native positions.

## What the archive establishes

Revision 1.3, dated 2024-02-07, contains a 1.8 Å X-ray model.
All spans are one-based and inclusive. Each position has at least
one atom with positive occupancy.

| Polymer | Entity | Label chain and span | Author chain and span |
|---|---|---|---|
| Synthetic RNA | 1 | A 1–19 | M 91–109 |
| Synthetic RNA | 2 | B 1–19 | N 68–86 |
| Ribosomal protein bL25 | 3 | C 1–94 | P 1–94 |

The checker verifies membership and numbering for all three chains
and accounts separately for five magnesium ions and water. The deposit
has neither a residue nor an atom exception table. Missing residue
coordinates stop the check. Atom-level exceptions remain unknown.
The two synthetic RNA source fields supply no organism identifier.
Their taxon and transcript remain unresolved.

## Which protein sequence matches?

[UniProtKB P68919](https://www.uniprot.org/uniprotkb/P68919/entry),
release 2026_04, entry version 182, sequence version 1, matches the
deposited protein at all 94 positions. Its reviewed chain PRO_0000181478
covers the full sequence. This release lists no `Domain` feature.
The sequence conflict at positions 86–94 concerns AAA16413 in
reference 6. We check it separately and retain the match to 1DFU.
The reference strain (NCBITaxon:83333), protein source and expression
host (each NCBITaxon:562) have separate fields. The primary citation,
PubMed and the UniProtKB structure reference agree on
[the study](https://doi.org/10.1073/pnas.97.5.2023).

## Repeat privately

Use a trusted checkout with `just install` and `umask 077`. Keep
single-link files at mode 0600 under `.temp/partner429/` at mode 0700.
The checker pins each input by SHA-256 and binds the UniProtKB release
header to its response. Review changes to any input before updating pins.

| Input | Source and time on 2027-01-02 UTC | Format and size |
|---|---|---|
| `PMID_10696113.xml` | [PubMed EFetch](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=10696113&retmode=xml), 00:41:38 | HTTP `text/xml`, 12,390 bytes |
| `P68919.json` and `P68919.json.headers` | [UniProtKB](https://rest.uniprot.org/uniprotkb/P68919.json), 00:41:53 | HTTP `application/json`, 153,852 bytes and original 866-byte header block |
| `1dfu-v1-3.cif.gz` | [wwPDB revision 1.3](https://files-versioned.rcsb.org/pdb_versioned/data/entries/df/pdb_00001dfu/pdb_00001dfu_xyz_v1-3.cif.gz), 00:41:56 | Gzipped mmCIF, HTTP `application/octet-stream`, 63,386 bytes |
| `PMC15747.results.json` | [Rendered Results](https://pmc.ncbi.nlm.nih.gov/articles/PMC15747/), saved 00:43:29 | Local JSON extract, 465 bytes |

The direct PMC download returned a browser check. We selected two
excerpts manually from the rendered article under “Overall Structure
of the L25-RNA Complex.” In the first paragraph, take the noun phrase
from the start of the sentence giving the duplex length up to the
space before the Figure 1A citation. In the next paragraph, take the
clause between the first two commas, excluding surrounding spaces.
Preserve the prime character. Save the excerpts in this order.

The local extract uses the exact metadata in `check_article`, with keys
`pmcid`, `pmid`, `doi`, `url`, `section`, `representation`, `excerpts`.
Use UTF-8, literal Unicode, two-space JSON indentation and one final
newline. The checker compares the metadata and both excerpt hashes.
This replays a curated selection. It does not fetch or parse full text.

```bash
just test -q tests/test_l25_example.py tests/test_partner_series.py
just verify-l25-example
just verify-l25-example --apply
just verify-l25-example --apply
```

The M5 preview left no assessment. The first save matched the
4,370-byte preview. Repeating it preserved the digest and inode.
A conflicting assessment stops the run. The [ten-study replay](PARTNER_SERIES.md#replay-without-writing)
left all ten files unchanged.

The M5 literature catalog verified three source files and the separate
extract locally. Publication remained deferred. Keep inputs, headers,
sequences and assessments private under [the release review](SOURCE_RIGHTS.md).
This pilot adds no class or cross-repository mapping.
