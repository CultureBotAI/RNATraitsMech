# One RNA sequence and its family interval

[Issue #2](https://github.com/CultureBotAI/RNATraitsMech/issues/2)
tests a private, versioned occurrence outside the trait classes.
**The Rfam hit covers the first 288 of 299 RNAcentral bases.**
The other 11 bases belong to the RNAcentral sequence and fall outside
that hit. The two records answer different questions.

## Identity and evidence

| Record | What identifies it | What the files support |
|---|---|---|
| ENA | [X01037.1](https://www.ebi.ac.uk/ena/browser/view/X01037.1), 303 bases | Deposited strand and source taxon 9606. The ID line gives sequence version 1. The update line gives record version 2. |
| RNAcentral | Release 28.0, `URS00000478B7`, species entry `URS00000478B7_9606` | Species FASTA sequence and one SRPDB mapping for `Homo.sapi._X01037`. The expert accession omits a sequence version. |
| Rfam | Release 15.2, [RF00017](https://rfam.org/family/RF00017), member `X01037.1/5-292` | A forward interval in the numbered family FASTA. The archive identifies the family and the header identifies the member. |
| Rfam clan | Release 15.2, [CL00003](https://rfam.org/clan/CL00003) | The clan table lists the family name `Metazoa_SRP`. This relates a family to a clan. |

For this check, the two release numbers, species entry, family and
versioned member together identify the occurrence. The RNAcentral
[identifier rules](https://docs.rnacentral.org/identifiers.html) separate
sequence identity from species context. Neither the family name nor
the taxon alone identifies the sequence.

The checker reads the source taxon independently from ENA and RNAcentral.
It compares the Rfam member directly with ENA positions 5–292. It locates
the complete RNAcentral sequence exactly once at ENA positions 5–303,
then requires a unique family interval at RNAcentral positions 1–288.
Projecting that interval back to ENA must recover 5–292. All positions
are one-based and inclusive in the deposited orientation. No assembly
or structure chain is assigned to this sequence-only record.

The record uses format version 1. The `ena`, `rnacentral`, `family_hit`
and `clan` sections each carry their own evidence type and source file
SHA-256 values. The first three also identify the selected sequence by
length and SHA-256 of uppercase ASCII bases after converting T to U.
Ambiguous characters stop the check. The `placement` section records
the three intervals and the uncovered suffix. A separate digest binds
the complete [earlier comparison](RFAM_RNACENTRAL.md) to this check.

## Limits

- The [Rfam family page](https://rfam.org/family/RF00017) associates
  RF00017 with `Metazoa_SRP`. We rechecked that manual lookup from #51
  on 2026-12-30 UTC. The page is outside the five pinned files. The
  offline check verifies the member in the numbered FASTA and the
  name in the clan table. It cannot independently establish the link
  between that accession and name. Recheck it before changing releases.
- A family hit is a database assignment. The input files do not measure
  a fold or establish that a particular structure was predicted for this
  entry. `fold_evidence.prediction` and
  `fold_evidence.experimental_observation` are separate, both null.
- The [2ERR example](PARTNER_EXAMPLE.md) shows how to retain experimental
  evidence, structure revision and author and archive chain identifiers
  for a different RNA. The [RMDB check](RMDB_MEASUREMENT.md) keeps
  measurements on the assayed construct. Neither can supply experimental
  evidence for this occurrence.
- The [RNAcentral type field](SRPDB_TYPE.md) is shared across the four
  checked accession links. Its determining inputs remain open under
  [#252](https://github.com/CultureBotAI/RNATraitsMech/issues/252).
  The occurrence assigns no topology, function, locus or trait class.

## Reproduce the private check

Use `just install`, a trusted checkout and `umask 077`. Create
`.temp/occurrence2/` with mode 0700 under an owner-controlled `.temp/`.
Copy the five [pinned files](RFAM_RNACENTRAL.md#archive-acquisition)
under their original names. Use mode 0600 and one link per file.
Avoid redirected paths. The private library keys are below.

| File | Library key |
|---|---|
| `X01037.1.embl` | `source:ena:X01037.1-embl` |
| `Rfam-15.2.clanin` | `source:rfam:15.2-clanin` |
| `RF00017-15.2.fa.gz` | `source:rfam:15.2-rf00017-fa-gz` |
| `srpdb-28.0.fasta.gz` | `source:rnacentral:28.0-srpdb-fasta-gz` |
| `srpdb-28.0.tsv` | `source:rnacentral:28.0-srpdb-tsv` |

Run these commands separately at the repository root. Check the identities
and coordinates in the preview before the first write.

```bash
just test -q tests/test_family_interval.py tests/test_partner_example.py tests/test_atlas_loop.py tests/test_rmdb_measurement.py
just verify-family-occurrence
just verify-family-occurrence --apply
just verify-family-occurrence --check
just verify-family-occurrence --apply
```

The [checker](../scripts/adhoc/verify_family_occurrence.py) rechecks all
five files and the prior comparison on every run. The default prints a
preview. Only `--apply` saves and reads back `occurrence.json` in the
private directory. A conflicting file stops the write. The read-only
`--check` requires exact saved bytes, including JSON types, formatting
and field order. It cannot repair or create a record.

On 2026-12-30 UTC the M5 preview, write, verification and repeat agreed
on all 2,272 bytes. The repeat preserved the inode and modification time.
Keep input files, preview and occurrence out of Git, Pages and exports.
The [source credits and reuse review](SOURCE_RIGHTS.md) apply. A wider
import and publication remain separate decisions.
