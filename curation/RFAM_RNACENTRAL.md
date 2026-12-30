# Compare one Rfam interval with RNAcentral

The Rfam hit covers the first **288 of 299 bases** in the human
RNAcentral entry. Both map to [ENA X01037.1](https://www.ebi.ac.uk/ena/browser/view/X01037.1),
but all three have different boundaries. This [pilot](https://github.com/CultureBotAI/RNATraitsMech/issues/51)
records an interval relation. It makes no claim about a genomic locus,
RNA topology, evolutionary conservation or activity.

| Source | Positions on ENA X01037.1 | Length |
|---|---:|---:|
| ENA source record | 1–303 | 303 |
| RNAcentral `URS00000478B7_9606` | 5–303 | 299 |
| Rfam `RF00017` family hit | 5–292 | 288 |

Coordinates are one-based and inclusive on the deposited strand.
RNAcentral excludes four leading bases of the ENA record. Its final
11 bases extend beyond the Rfam interval.

## Archive acquisition

Use the numbered archives below or verified library copies. Place the five inputs in the ignored project directory `.temp/family51/`.
Each filename links to its resolved download URL. Sizes and SHA-256 digests
describe the files as retrieved, before decompression.

| Filename | Version | Retrieved UTC | HTTP media | File media | Bytes | SHA-256 |
|---|---|---|---|---|---|---|
| [RF00017-15.2.fa.gz](https://ftp.ebi.ac.uk/pub/databases/Rfam/15.2/fasta_files/RF00017.fa.gz) | 15.2 | 2026-12-27T02:59:53Z | application/x-gzip | application/gzip | 1655749 | `0e6ff9800ad2d842d45bb0ffa91c38db59439db3955cb6deaab4a79c7e034a71` |
| [Rfam-15.2.clanin](https://ftp.ebi.ac.uk/pub/databases/Rfam/15.2/Rfam.clanin) | 15.2 | 2026-12-27T03:02:32Z | not supplied | text/plain | 6260 | `be8b6615f39498640eeda1c2436f45d1651216110dcb5714a74722ae8fdff11f` |
| [X01037.1.embl](https://www.ebi.ac.uk/ena/browser/api/embl/X01037.1) | X01037.1 | 2026-12-27T03:00:43Z | text/plain;charset=UTF-8 | text/plain | 2240 | `758cf3669f7dcf5c1141d522e5727deb3666769de2c94183ba26af692dfe5556` |
| [srpdb-28.0.tsv](https://ftp.ebi.ac.uk/pub/databases/RNAcentral/releases/28.0/id_mapping/database_mappings/srpdb.tsv) | 28.0 | 2026-12-27T02:58:55Z | text/tab-separated-values | text/plain | 54069 | `7bd553d5dfdb8bb78c581da51190a309226dbaaeab9cf651993a85001afbe51b` |
| [srpdb-28.0.fasta.gz](https://ftp.ebi.ac.uk/pub/databases/RNAcentral/releases/28.0/sequences/by-database/srpdb.fasta.gz) | 28.0 | 2026-12-27T02:59:30Z | application/x-gzip | application/gzip | 47902 | `7c6bded81aacd1978cb9bc491b2fd75d46eef4c88558762bcf9f74394934f922` |

## Source rights

- [Rfam](https://rfam.org/downloads) applies CC0 only to its public data. Exclude imported third-party text.
- [RNAcentral release 28.0](https://docs.rnacentral.org/license.html) is available under CC0.
- Credit ENA record `X01037.1` under the [INSDC open access policy](https://www.insdc.org/nucleotide-sequence-database-policies-2002/). Do not relicense it.

## How to verify the cross-reference

1. Check ENA sequence version `SV 1`, length and taxon `9606` on the
   full source feature. The record update number and sequence version
   are distinct.
2. Select the exact hit `X01037.1/5-292` in the numbered
   [RF00017 family](https://rfam.org/family/RF00017) FASTA. Compare it to
   the corresponding forward interval on the ENA source. The
   `Rfam.clanin` file lists the family name `Metazoa_SRP` under
   [CL00003](https://rfam.org/clan/CL00003). Family and clan identifiers
   remain separate. This check does not assign a motif or evaluate a
   comparative alignment.
3. Resolve one SRPDB mapping for `Homo.sapi._X01037`. Require both
   [sequence ID](https://docs.rnacentral.org/identifiers.html)
   `URS00000478B7` and taxon `9606`. Select that species-specific
   FASTA entry. The expert accession omits a sequence version, so
   verify the bases against the independently pinned ENA record.
4. Compare uppercase strings with T and U treated as equivalent. Require
   exactly one placement of the complete RNAcentral entry on ENA and one
   placement of the Rfam interval in RNAcentral. Check that projecting
   the latter onto ENA recovers positions 5–292. Reject substitutions,
   gaps, ambiguous placements and shifted coordinates.

The snapshots were released independently. RNAcentral 28.0 predates
Rfam 15.2. This result compares those files directly.

## Unresolved annotation

The [mapping format](https://ftp.ebi.ac.uk/pub/databases/RNAcentral/releases/28.0/id_mapping/readme.txt)
distinguishes RNA type from gene name. The selected row gives `circRNA`
and `SRP RNA` in those fields respectively. The FASTA description uses
`RN7SL1`. The [release code and four mapping rows](SRPDB_TYPE.md)
show that RNAcentral repeats the species-level type on each accession
link. Preserve the labels separately. Which inputs determined the type
remains open under [#252](https://github.com/CultureBotAI/RNATraitsMech/issues/252).

## Reproduce the M5 pilot

Run `just install` from the repository root and stage the five exact
files privately. The verifier reads only local inputs, checks all five
digests before parsing and prints metadata without nucleotide strings.

```sh
just test tests/test_family_interval.py -q
just verify-family-interval
just verify-family-interval --apply
just verify-family-interval --apply
shasum -a 256 .temp/family51/comparison.json
```

Run each step separately. Stop on a failed test, unclear rights, missing
file, digest mismatch or failed identity check. The tests use synthetic
fixtures to exercise wrong versions, taxa, sequence changes, ambiguous
placements and existing output. Check the dry run against the table
above before using `--apply`. The writer requires a filesystem with
hard links. It preserves conflicting output and refuses to overwrite it.

On 2026-12-27 UTC the preview and both applications produced identical
bytes on the M5. Repeating the write preserved the same file and
modification time. Its SHA-256 was
`0660cb13bc220a64e8004bc155f2aa5e7c3f4e48911ece13d6b6b3b2aa39b34c`.
The comparison stays outside the class corpus and exports. The
[private occurrence](FAMILY_OCCURRENCE.md) replays this check and adds
separate sequence digests and evidence for each placement.
