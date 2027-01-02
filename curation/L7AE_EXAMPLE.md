# Which RNA did L7Ae bind in 1RLG?

[Moore and colleagues](https://pubmed.ncbi.nlm.nih.gov/15130473/) report
a classical kink-turn in box C/D RNA bound to *Archaeoglobus fulgidus*
L7Ae. The [1RLG deposit](https://www.rcsb.org/structure/1RLG) identifies
a **synthetic 25-residue RNA** with three modified uridines. The protein
matches all 119 residues of [UniProtKB O29494](https://www.uniprot.org/uniprotkb/O29494/entry).
The [series](PARTNER_SERIES.md) counts this X-ray experiment once, across
two copies of the complex.

The authors assign the fold in the bound complex. The checker verifies
the reported assignment in the primary abstract and reconciles the
deposited molecules. It does not derive the fold from sequence, infer
a natural transcript, assign an RNA taxon or predict individual contacts.
A canonical sequence alone cannot identify this construct.

## Priorities for the next studies

Each candidate adds a different protein family and a specific check
on what the primary study supports. All three passed private verification.
Review the [ten studies](PARTNER_SERIES.md) before ranking additional
candidates in [the source tracker](https://github.com/CultureBotAI/RNATraitsMech/issues/36).

| Order and status | Primary report and deposit | Reason for this order |
|---|---|---|
| 8 · Verified on M5 | [L7Ae and box C/D RNA](https://pubmed.ncbi.nlm.nih.gov/15130473/) · [1RLG](https://www.rcsb.org/structure/1RLG) | A new archaeal reference with an exact protein match lets us test whether canonicalization hides modified RNA. |
| 9 · [Verified on M5](S8_EXAMPLE.md) | [S8 and 16S rRNA helix H21](https://pubmed.ncbi.nlm.nih.gov/11478863/) · [1I6U](https://www.rcsb.org/structure/1I6U) | The two flags resolve to selenomethionine at 41 and 111. The canonical sequence matches [P54041](https://www.uniprot.org/uniprotkb/P54041/entry) across 1–130. |
| 10 · [Verified on M5](L25_EXAMPLE.md) | [L25 and 5S rRNA loop E](https://pubmed.ncbi.nlm.nih.gov/10696113/) · [1DFU](https://www.rcsb.org/structure/1DFU) | [P68919](https://www.uniprot.org/uniprotkb/P68919/entry) matches all 94 protein residues. Each 19-residue strand contributes one unpaired 3′ end beyond the reported 18-base-pair region. |

## What the records establish

The paper, UniProtKB entry and deposit agree on the primary study
([DOI 10.1016/j.str.2004.02.033](https://doi.org/10.1016/j.str.2004.02.033)).
The [checker](../scripts/adhoc/verify_l7ae_example.py) uses the
2.7 Å model in revision 1.4, dated 2024-02-14. All spans are one-based
and inclusive.

- **Protein identity.** UniProtKB release 2026_04, entry version 145,
  sequence version 1, names the protein eL8 and lists L7Ae as an
  alternative. Its `Chain` feature PRO_0000136789 spans 1–119. This
  entry has no `Domain` feature. The lack of an annotation says
  nothing about the presence of a structural domain. The reference
  strain (NCBITaxon:224325), deposited protein source (NCBITaxon:2234)
  and expression host (NCBITaxon:511693) have separate fields.
- **RNA chemistry.** The deposit gives 5BU at positions 3, 5 and 21
  of entity 1 in each copy. Position 18 is ordinary U. The author
  name `URI` covers both, so the checker also compares monomer
  identifiers, parent U assignments and a positive-occupancy bromine
  atom at each modified site. Only those sites use polymer `HETATM`
  rows. The assessment hashes the whitespace-stripped deposited
  string with parenthesized component codes in `sequence_sha256`
  and the canonical string in `canonical_sequence_sha256`.
- **Coordinates.** Both protein chains have the complete sequence in
  entity 2. The modeled spans differ. The archive lists missing residues
  and supplies no atom-level exception table, so atom-level exceptions
  remain unknown. Residue coverage means at least one atom with positive
  occupancy at each position.

| Assembly | RNA label / author | RNA coverage | Protein label / author | Protein coverage | Missing protein positions |
|---|---|---|---|---|---|
| 1 | A / C | 1–25 | C / A | 7–119 | 1–6 |
| 2 | B / D | 1–25 | D / B | 2–118 | 1 and 119 |

## Repeat privately

Use a trusted checkout with `just install` and `umask 077`. Stage the
originals as single-link files at mode 0600 under `.temp/partner421/`
at mode 0700. The checker pins each SHA-256 and checks the release
header against the exact JSON response. A changed source needs review.

| Input | Source and retrieval time on 2027-01-01 UTC | Format and original size |
|---|---|---|
| `PMID_15130473.xml` | [PubMed EFetch](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=15130473&retmode=xml), 21:40:40 | HTTP `text/xml`, 6,475 bytes |
| `O29494.json` and `O29494.json.headers` | [UniProtKB](https://rest.uniprot.org/uniprotkb/O29494.json), 21:40:56 | HTTP `application/json`, 15,302 bytes and original 866-byte header block |
| `1rlg-v1-4.cif.gz` | [wwPDB revision 1.4](https://files-versioned.rcsb.org/pdb_versioned/data/entries/rl/pdb_00001rlg/pdb_00001rlg_xyz_v1-4.cif.gz), 21:41:00 | Gzipped mmCIF, HTTP `application/octet-stream`, 87,264 bytes |

```bash
just test -q tests/test_l7ae_example.py tests/test_partner_series.py
just verify-l7ae-example
just verify-l7ae-example --apply
just verify-l7ae-example --apply
```

The M5 preview wrote no assessment. The first write produced a
4,559-byte private file matching the preview. The repeat preserved
its digest and inode. A conflicting file stops the run.
At this checkpoint `just verify-partner-series` reproduced all eight
assessments unchanged. See the [current replay](PARTNER_SERIES.md#replay-without-writing)
for the directories required today.

M5 verified the paper record, JSON body and structure against the
local literature catalog. All three publication receipts were pending
at this checkpoint. Keep the source files, headers, sequences and
assessment private under [the release review](SOURCE_RIGHTS.md).
This observation does not add a class or authorize a cross-repository
mapping.
