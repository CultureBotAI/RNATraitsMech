# Distinguish two MODOMICS chemical forms

[Rank 18, issue #140](https://github.com/CultureBotAI/RNATraitsMech/issues/140)
covers a single manual lookup. **The same abbreviation leads to two
different chemical forms.** Use the MODOMICS ID and the full chemical
name together. Retain the source snapshot for each ID.

## Check the pair

1. Open [118](https://modomics.genesilico.pl/modomics/modifications/118/).
   The entry identifies pseudouridine. Follow its related nucleotide
   link to [185](https://modomics.genesilico.pl/modomics/modifications/185/).
   The second name specifies a 5′-monophosphate. Follow the related
   nucleoside link back to 118. These reciprocal links distinguish the
   nucleoside from the nucleotide.
2. Request each ID separately from the [single modification API](https://modomics.genesilico.pl/modomics/api/).
   Check the sole top-level key against the requested ID, then verify
   the full name and the single `reference_moiety` value `U`.
   Both rows have `P` in `abbrev`. A join on that field would collapse the pair.
   The `short_name` field differs between the two records.
3. Preserve the IDs and forms as a private lookup. The curator assigns
   the forms from the names and page links. The JSON responses alone
   cannot verify the reciprocal links. Check the pages again if the
   database changes. Neither the stability of these IDs across releases
   nor a request rate limit has been established for this pilot.

## Decide what the lookup supports

A curator can check which chemical form a citation names. A shared
abbreviation cannot establish equivalence. The comparison supplies
no cross-database mapping, charge assignment or position in an RNA.

- **Modification type.** A chemical entity does not satisfy the current
  [sequence motif or catalytic activity criteria](../docs/DOMAIN.md).
  Resolve [the class decision](https://github.com/CultureBotAI/RNATraitsMech/issues/141)
  before proposing a category or mapping.
- **Modified site.** Require primary evidence for a specified RNA,
  organism, coordinate system, position and measurement context.
  Keep the RNA accession and version for review under the proposed
  [occurrence model](https://github.com/CultureBotAI/RNATraitsMech/issues/2).
- **Enzyme.** A link to an enzyme is a lead for further reading.
  Check the enzyme and substrate relationship in the primary study.
  An enzyme's activity cannot be assigned to the RNA it modifies.

## Reproduce the private check

The [2025 update](https://doi.org/10.1093/nar/gkaf1284) describes
the database. The two responses give no dataset release. Use their
retrieval times and SHA-256 digests to select the exact bytes.
The [rights register](SOURCE_RIGHTS.md) limits this use to manual
research. Keep the responses and assessment out of Git and exports.

| Local file and GET URL | Retrieved UTC | HTTP type | File type | Bytes | SHA-256 |
|---|---|---|---|---:|---|
| [modification-185.json](https://modomics.genesilico.pl/modomics/api/modification?id=185) | 2026-12-29 03:33:34 | application/json | application/json | 516 | `26b33d808039951621cbdeb586355808fbae48e1ddeea02ac84cd31e3524cf1d` |
| [modification-118.json](https://modomics.genesilico.pl/modomics/api/modification?id=118) | 2026-12-29 03:37:10 | application/json | application/json | 559 | `49840e4f483929d11dc049751cc7147cd9ab427a8fb50d994dc9b8ba18ca7c3e` |

We checked 185 first and verified its private library copy byte for
byte before acquiring 118. The private library identifiers are
`source:modomics:modification-185-json` and
`source:modomics:modification-118-json`. After `just install`, place
both unmodified responses in `.temp/modomics140/` with the filenames
above. Run these commands from the repository root.

```bash
just verify-modomics
just verify-modomics --apply
just test -q tests/test_modomics.py
```

The [checker](../scripts/adhoc/verify_modomics.py) checks each digest
before parsing that file. A missing file, changed bytes, duplicate
JSON key, wrong ID or inconsistent identity stops the comparison.
Review changed snapshots separately. The default command prints the
assessment. Only `--apply` saves `assessment.json`. A repeat preserved
its contents and inode. A conflicting file stops the write.
