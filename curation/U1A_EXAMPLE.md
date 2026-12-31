# How does the U1A hairpin complex map to UniProtKB?

**95 of the 97 deposited protein residues match the reference.**
[Oubridge et al. (1994)](https://pubmed.ncbi.nlm.nih.gov/7984237/)
report a crystal structure of a U1A domain bound to a 21-nucleotide RNA
hairpin. [1URN](https://www.rcsb.org/structure/1URN) revision 1.4 identifies
the synthetic RNA and the engineered protein fragment. Its two documented
substitutions account for the difference from the reviewed human
[SNRPA entry P09012](https://www.uniprot.org/uniprotkb/P09012/entry).

We chose this study for [#359](https://github.com/CultureBotAI/RNATraitsMech/issues/359)
because it tests both a hairpin and a protein that differs from its reference.
It supports an observation about the deposited construct. Binding by an
unmodified protein, occupancy of a natural transcript and individual contacts
would each need their own evidence.

## Check the identity of both partners

1. Match PMID 7984237 and [DOI 10.1038/372432a0](https://doi.org/10.1038/372432a0)
   across PubMed, PDB and UniProtKB. The abstract identifies both partners
   and the 1.92 Å experiment. Use the deposited polymers for exact sequences.
2. Check the UniProtKB release 2026_04 response for entry version 261,
   sequence version 3, length 282 and taxon 9606. The 1URN cross-reference
   assigns residues 2–98 to each protein author chain. The entry has no
   displayed isoform identifier in its alternative products annotations.
   Leave both that identifier and the assayed isoform unknown.
3. Compare the deposited 97-residue fragment with the corresponding reference
   slice. The [checker](../scripts/adhoc/verify_u1a_example.py) verifies both
   differences against the archive for **each** protein chain. It retains
   separate digests for the deposited fragment, full protein reference and RNA.
   Each discrepancy must agree in position, component and reason.
4. Check the RNA entity and its digest independently. Keep the RNA taxon
   and natural transcript unknown. The protein's taxon does not establish
   either one.

## Which positions have coordinates?

In 1URN, RNA label and author positions both run from 1 to 21. Protein
label positions 1–97 map to author and reference positions 2–98. Adding
one converts a protein label position to the corresponding reference
position here. The archive records differences at label positions 30
and 35, corresponding to reference positions 31 and 36.

The table gives **label / author** chains and one-based inclusive label
ranges. A position counts as present if at least one polymer atom has
finite coordinates. Here each present position has positive occupancy
for at least one atom. The two intervals in the first and third rows
preserve an internal RNA gap.

| Assembly | RNA chains | RNA positions present | Protein chains | Protein positions present |
|---|---|---|---|---|
| 1 | A / P | 1–13, 15–21 | D / A | 1–96 |
| 2 | B / Q | 1–21 | E / B | 1–96 |
| 3 | C / R | 1–13, 15–21 | F / C | 1–96 |

All three copies lack coordinates for protein label position 97. That
residue still belongs in the deposited sequence comparison. A residue
can also lack individual atoms despite having coordinates. For example,
RNA label positions 13, 15 and 21 have unobserved atoms in assemblies
1 and 3. The result records those positions separately. Chloride,
glycerol and water are outside both polymer sequences.

## Repeat privately

Use a trusted checkout with `just install` and `umask 077`. Stage the
four files below in an owner-only `.temp/partner359/` directory with
mode 0700. Use single-link regular files with mode 0600. Match the full
SHA-256 values in the checker. Keep inputs, outputs and receipts private.

| File | Source and time (UTC) | Format and bytes |
|---|---|---|
| `PMID_7984237.xml` | [PubMed](https://pubmed.ncbi.nlm.nih.gov/7984237/) via [EFetch](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=7984237&retmode=xml), 2026-12-31T05:31:09Z | Article metadata and abstract, HTTP `text/xml`, 6,014 |
| `P09012.json` | [UniProtKB](https://rest.uniprot.org/uniprotkb/P09012.json), 2026-12-31T05:31:49Z | HTTP `application/json`, 67,567 |
| `P09012.json.headers` | Original HTTP header block from the same request | 866 |
| `1urn-v1-4.cif.gz` | [Versioned wwPDB archive](https://files-versioned.rcsb.org/pdb_versioned/data/entries/ur/pdb_00001urn/pdb_00001urn_xyz_v1-4.cif.gz), 2026-12-31T05:31:59Z. Revision dated 2024-02-14. | Gzipped mmCIF, HTTP `application/octet-stream`, 114,507 |

The UniProtKB URL changes over time. Use the saved response and original
header block. The checker binds the single release line, including its
line ending, to the JSON bytes. Review any changed input before accepting
a new digest.

```bash
just test -q tests/test_u1a_example.py tests/test_partner_series.py
just verify-u1a-example
just verify-u1a-example --apply
just verify-u1a-example --apply
```

Preview prints a size and digest without saving a result. The first
write on M5 saved a 6,552-byte `assessment.json` matching the receipt.
A repeat kept the inode and SHA-256. A conflicting file stops the run.
Follow the [three-study procedure](PARTNER_SERIES.md) to recheck all
three examples together. The [source terms](SOURCE_RIGHTS.md) and
release review under [#4](https://github.com/CultureBotAI/RNATraitsMech/issues/4)
apply throughout.
