# Which identifier can a curator cite?

Use the primary citation for [PDB 1AM0](https://www.rcsb.org/structure/1AM0).
[PubMed](https://pubmed.ncbi.nlm.nih.gov/8700212/) identifies
[the Jiang et al. study](https://doi.org/10.1038/382183a0) as PMID
8700212. The January 2017 [archive file](BPRNA_LENGTH.md) also
lists that PMID and the same DOI under `JRNL`, with an uppercase
`A` in the DOI suffix. Count the study once. Keep both original
catalogue fields intact. Never derive a PMCID from the number.

## What changed between representations?

This comparison covers only bpRNA_PDB_9 in the [bpRNA-1m pilot](BPRNA.md).
The [database README](https://github.com/hendrixlab/bpRNA/blob/e775a612b72894b912b8cfa7c8ab191d86922b44/bpRNA_1m/bpRNA_1m_README)
describes two ways to load the collection. Compare the named MySQL
fields with the Perl input and its destination fields before checking
the indexed display.

| Representation | PubMed ID | PubMed Central ID |
|---|---|---|
| MySQL Part 1, named columns | `NA` | `8700212` |
| Perl package, named input columns 14 and 16 (one-based) | `NA` | `8700212` |
| Indexed website, labels only | `8700212` | `NA` |

The value is already in the Central field of the tab-separated input.
The two archived representations agree. They provide no evidence
that the loader transposed this pair.

The provider's [help page](https://bprna.cgrb.oregonstate.edu/help.php)
describes separate identifiers for PubMed and PubMed Central. The
[indexed record](https://bprna.cgrb.oregonstate.edu/search.php?query=bpRNA_PDB_9)
uses the spelling `PubMed Centeral ID`. On 2026-12-29 UTC a direct
GET returned HTTP 503. We inspected the record and help page through
OpenAI web search that day using the provider domain, the annotation
ID and `8700212` for the record, and the two field labels for help.
Both results indicated a crawl about two months earlier. Those are
approximate dates. Treat them as observations of labels. The live
values, hyperlink targets, database version and server-side field
bindings remain unverified.

### What the packaged loader can establish

Read `loadbpRNA_1m_Data.pl` as text. Line numbers start at 1.
The loader takes a file argument (lines 14 and 36). Compare it with
the bundled `bpRNATable.txt` as a candidate input. We cannot establish
which file the server used.

- The commented table header places `rna_OriginPubMedID` in column 14
  and `rna_OriginPubMedCentralID` in column 16, separated by the origin
  URL. The declaration at line 61 assigns the corresponding variables
  in that order. Lines 62–68 can change a flag.
- The SQL target list at line 59 and the argument list at line 70
  preserve that order. The creation date at column 21 uses `NOW()`,
  after both fields.
- The statement is internally inconsistent. There are 27 target columns,
  24 placeholders and one `NOW()` expression, hence only 25 values.
  The call passes 26 arguments. Also, lines 41–43 redeclare the
  database handle as an empty string before returning it. These are
  observations about the packaged code. We cannot infer a successful
  import or attribute the displayed values to either defect.

Keep [#124](https://github.com/CultureBotAI/RNATraitsMech/issues/124)
open. Establish which release supplied the web record and how the
display query and template bound the two fields, or obtain a provider
correction. Until then, withhold automated publication links from
bpRNA. Do not swap columns, infer that a PMCID exists or is missing,
or extend this observation to another row. The [length check](BPRNA_LENGTH.md)
leaves [#123](https://github.com/CultureBotAI/RNATraitsMech/issues/123) open.

## Reproduce the check privately

Use the [original two inputs](BPRNA.md#reproduce-the-private-check)
and verify them with `just verify-bprna`. The original assessment
retains its unresolved status for [#123](https://github.com/CultureBotAI/RNATraitsMech/issues/123)
and [#124](https://github.com/CultureBotAI/RNATraitsMech/issues/124).
Keep source files and derived assessments private under the
[source terms](SOURCE_RIGHTS.md). Never execute the downloaded script
or SQL.

### Read the loader as text

In the [Perl ZIP](https://raw.githubusercontent.com/hendrixlab/bpRNA/e775a612b72894b912b8cfa7c8ab191d86922b44/bpRNA_1m/Load_bpRNA_1m_Perl%20.zip),
the member names start with `Load_bpRNA_1m_Perl /` including the space.
The Git revision is the same as for the MySQL input. We inspected
the central directory using the last 4,096 bytes of the 81,611,504-byte
archive. The two inclusive ranges below each span a local header,
compressed bytes and a 16-byte descriptor. Hash the ranges separately.
They are partial ZIP data, with HTTP Content-Type `application/zip`
and status 206. The [extractor](../scripts/adhoc/extract_bprna_citation.py)
checks the byte count and digest before inflating a member. It verifies
the name, sizes and CRC. Keep the full table in memory only.

| Member or selected file | Byte range or selection | Bytes | SHA-256 |
|---|---|---:|---|
| `loadbpRNA_1m_Data.pl` | 80917617–80921540 | 3,924 | `3570ca9ee6d86aaf3793ac6d6f0411eaa65277fc3c9044fcd2aed23c8fc8e359` |
| `loader.pl.txt` | Complete loader as inert text | 21,675 | `302e3e6cc278d93d7a7bd3f5ceccc957235ef104528bc29ec2f796ab58d2bb46` |
| `bpRNATable.txt` | 73430831–80917616 | 7,486,786 | `494ed5cca16f92fea75f7b04be25d7fc213ee079144159b124bee25dda41f827` |
| `perl-row.tsv` | One exact annotation ID, retaining the line ending | 277 | `02b1435db9d8b94339ac1bbe69332a2c2e9750c13301f44e805900d63f2b29d1` |

Retrieved on 2026-12-29 UTC. The loader range arrived at 08:19:33
and the table range at 08:24:50. Record the loader range as
`application/octet-stream` and the input row as `text/plain`.
Prefer the private library objects `source:bprna:bpRNA-1m-perl-loader-zip-range`
and `source:bprna:bpRNA_PDB_9-perl-table-row` at the respective
range and row digests. Keep the loader range separate from the
extracted text.

After `just install`, work from the repository root. Start with
a fresh private directory in Bash.

```bash
set -eo pipefail
umask 077
mkdir -p .temp
mkdir -m 700 .temp/citation124
```

With library copies, place the selected row in
`.temp/citation124/perl-row.tsv` with mode 0600. Feed the loader
range to `just extract-bprna-citation loader --apply` on stdin.
Use the checksum lines below for either retrieval path. If a file
cannot be retrieved after checking the catalogue and transfer status,
run the corresponding download pipeline. Check the saved loader
before retrieving the table. Stop on a missing file or digest mismatch.

```bash
(
  set -o pipefail
  umask 077
  url='https://raw.githubusercontent.com/hendrixlab/bpRNA/e775a612b72894b912b8cfa7c8ab191d86922b44/bpRNA_1m/Load_bpRNA_1m_Perl%20.zip'
  curl -fsS --max-filesize 3924 --range 80917617-80921540 "$url" |
    just extract-bprna-citation loader --apply &&
  echo '302e3e6cc278d93d7a7bd3f5ceccc957235ef104528bc29ec2f796ab58d2bb46  .temp/citation124/loader.pl.txt' | shasum -a 256 -c - &&
  curl -fsS --max-filesize 7486786 --range 73430831-80917616 "$url" |
    just extract-bprna-citation table --apply &&
  echo '02b1435db9d8b94339ac1bbe69332a2c2e9750c13301f44e805900d63f2b29d1  .temp/citation124/perl-row.tsv' | shasum -a 256 -c -
)
```

Run the [citation check](../scripts/adhoc/verify_bprna_citation.py)
offline. Keep its terminal output private. A dry run prints the
assessment. Only `--apply` saves `.temp/citation124/assessment.json`.
The check reads the original SQL row and RCSB entry directly.
It never writes the earlier pilot results.

```bash
just verify-bprna-citation
just verify-bprna-citation --apply
just test -q tests/test_bprna.py tests/test_bprna_citation.py
```

The offline check verifies the four file digests, prior citation,
row identity, loader statements at 59, 61 and 70 and both literal
field pairs. Header validation runs during extraction from the table
range. The library's single row has no header. The connection code,
flag handling, indexed labels and January PDB citation are manual
checks. The selected inputs and both assessments remained byte-identical
on repeat. Test cases include the wrong record, transposed citation field names,
changed argument counts, an apparent field repair and a conflicting
output.
