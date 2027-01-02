# What do the two S8 differences in 1I6U mean?

[1I6U](https://www.rcsb.org/structure/1I6U) flags two mutations. Both are
**selenomethionine at reference methionine positions**. The archive
records them as modified residues. Its canonical S8 sequence matches
[UniProtKB P54041](https://www.uniprot.org/uniprotkb/P54041/entry) at all
130 positions. The deposit does not establish two genetic substitutions.

[Tishchenko and colleagues](https://pubmed.ncbi.nlm.nih.gov/11478863/)
report S8 binding in the minor groove of helix H21 of 16S rRNA. The
2.6 Å X-ray deposit contains a synthetic 37-residue RNA fragment. The
[checker](../scripts/adhoc/verify_s8_example.py) attributes H21 to the
primary report. It does not transfer native rRNA numbering to the
fragment, infer individual contacts or assign a natural transcript.
The synthetic RNA source has no taxon in the deposit.

## How the protein comparison works

1. Check that PubMed, the primary archive citation and the UniProtKB
   structure reference identify [the same experiment](https://doi.org/10.1006/jmbi.2001.4877).
   The other archive citations add no observations.
2. Compare the full canonical protein, the archive reference and
   UniProtKB release 2026_04, entry version 130, sequence version 1.
   The reviewed `Chain` PRO_0000126540 spans positions 1–130. This
   release supplies no `Domain` annotation. Preserve distinct fields
   for the reference strain (NCBITaxon:243232), the deposited protein
   source (NCBITaxon:2190) and the expression host (NCBITaxon:562).
3. Check both chains for [MSE](https://www.rcsb.org/ligand/MSE) at 41 and
   111. Require MET as the parent in the modification table, matching
   alignment differences, polymer `HETATM` rows and a positive-occupancy
   selenium atom at each site. Count the two positions once across the
   copies. The other 128 deposited residues match directly.
4. Keep the SHA-256 of the deposited protein string with parenthesized
   MSE components in `segment_sha256` and the canonical digest in
   `canonical_segment_sha256`. Strip whitespace from each string.
   The canonical digest matches the reference. The deposited digest
   differs. The assessment retains both counts and each difference.

## Which positions have coordinates?

All spans are one-based and inclusive. Each covered position has at
least one atom with positive occupancy. Revision 1.3, dated 2024-10-09,
reports missing whole residues but has no atom-level exception table.
The checker keeps atom-level exceptions unknown and checks sulfate
and water separately from the polymer coverage.

| Assembly | RNA label / author | RNA coverage | Protein label / author | Protein coverage | Missing protein positions |
|---|---|---|---|---|---|
| 1 | A / C | 1–37 | C / A | 2–130 | 1 |
| 2 | B / D | 1–37 | D / B | 4–130 | 1–3 |

## Repeat privately

Use a trusted checkout with `just install` and `umask 077`. Keep
original single-link files at mode 0600 in `.temp/partner427/` at
mode 0700. The checker pins SHA-256 for every input and binds the
release header to the response. Changed inputs require fresh review.

| Input | Source and retrieval time on 2027-01-01 UTC | Format and original size |
|---|---|---|
| `PMID_11478863.xml` | [PubMed EFetch](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=11478863&retmode=xml), 22:27:01 | HTTP `text/xml`, 10,583 bytes |
| `P54041.json` and `P54041.json.headers` | [UniProtKB](https://rest.uniprot.org/uniprotkb/P54041.json), 22:27:12 | HTTP `application/json`, 11,162 bytes and original 866-byte header block |
| `1i6u-v1-3.cif.gz` | [wwPDB revision 1.3](https://files-versioned.rcsb.org/pdb_versioned/data/entries/i6/pdb_00001i6u/pdb_00001i6u_xyz_v1-3.cif.gz), 22:27:18 | Gzipped mmCIF, HTTP `application/octet-stream`, 112,760 bytes |

```bash
just test -q tests/test_s8_example.py tests/test_partner_series.py
just verify-s8-example
just verify-s8-example --apply
just verify-s8-example --apply
```

On M5, the preview wrote no assessment. The first save matched the
4,653-byte preview and the repeat preserved the digest and inode.
A conflicting file stops the run. At this checkpoint the replay
verified nine observations unchanged. See the [current replay](PARTNER_SERIES.md#replay-without-writing)
for the directories required today.

The three source objects matched the local literature catalog.
Publication remained deferred. Keep the inputs, header, sequences
and assessment private under [the release review](SOURCE_RIGHTS.md).
No class promotion or cross-repository mapping follows from this pilot.
