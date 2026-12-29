# Compare GENCODE transcript ends across releases

[Rank 19, issue #147](https://github.com/CultureBotAI/RNATraitsMech/issues/147)
revisits the two human TSPAN6 identifiers in the [oRNAment V1 example](ORNAMENT.md).
**One model gained 1,562 bases at its 3′ end.** The other retained all
seven exon intervals. A curator needs the transcript version and the
annotation release to interpret a position near the transcript end.

| Transcript in GENCODE 31 | Transcript in GENCODE 50 | Exons in each | Spliced bases in 31 | Spliced bases in 50 | Change in exon boundaries |
|---|---|---:|---:|---:|---|
| ENST00000373020.8 | ENST00000373020.9 | 8 | 2,206 | 3,768 | Only the low-coordinate boundary of the last exon in transcript order moved. |
| ENST00000612152.4 | ENST00000612152.4 | 7 | 3,796 | 3,796 | All intervals match. |

## Verify a model

1. Use the [release table](https://www.gencodegenes.org/human/releases.html)
   to pair GENCODE 31 with GRCh38.p12 and Ensembl 97, and GENCODE 50
   with GRCh38.p14 and Ensembl 116. UCSC uses `hg38` for both.
   Compare the chrX reference chromosome only. Keep patch sequences
   and alternate loci outside the comparison.
2. Look up each [stable transcript ID](https://www.ensembl.org/info/genome/stable_ids/index.html)
   in the UCSC Comprehensive track for [31](https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=wgEncodeGencodeV31)
   and [50](https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=wgEncodeGencodeV50). Use the stem to locate a candidate.
   Require one row per stem with the exact version shown above.
   The earlier query returned two rows. The wider release 50 query
   returned 23. These counts come from different windows and cannot
   measure the change in isoform count.
3. Check gene, chromosome, strand and exon blocks. Both models are on
   the minus strand. UCSC stores [zero-based, half-open intervals](https://genome-blog.gi.ucsc.edu/blog/2016/12/12/the-ucsc-genome-browser-coordinate-counting-systems/)
   in ascending genomic order. Sum each exon end minus its start.
   For a one-based genomic base number, the 5′ end is `txEnd` and
   the 3′ end is `txStart + 1`. The lowest-coordinate exon comes last
   in transcript order. Compare all blocks before attributing a length
   difference to a single boundary.

The private flag `only_three_prime_exon_boundary_changed` describes
the exon intervals alone. It says nothing about changes to coding
boundaries or other annotations. The selected release 50 models have
3′ boundaries one base apart.
These are annotation coordinates. This check compares no nucleotide
strings and makes no claim about measured RNA ends. The suffixes
belong to the GENCODE references. They cannot establish which sequences
oRNAment used or determine its coordinate origins. Leave [#112](https://github.com/CultureBotAI/RNATraitsMech/issues/112)
open.

## Check what the PolyA query returned

The [release page](https://www.gencodegenes.org/human/release_50.html)
lists polyA features separately from transcript models. We queried
the UCSC `wgEncodeGencodePolyaV50` track for the same chrX window as
the release 50 transcript lookup. The result has an explicit empty
track array. UCSC omitted `itemsReturned` for this response.
A missing array or an error response would leave the question open.

As a positive control, we queried the first three examples in the
[UCSC PolyA V50 table schema](https://genome.ucsc.edu/cgi-bin/hgTables?db=hg38&hgta_doSchema=describe+table+schema&hgta_group=genes&hgta_table=wgEncodeGencodePolyaV50&hgta_track=wgEncodeGencodeV50).
For these records `name` is a feature identifier and `name2` describes
the feature type. The control reproduced all three IDs, labels, strands
and intervals on chr1. Keep the labels distinct. In particular, a
`polyA_signal` and a `polyA_site` describe different intervals.

The control confirms that the track returned known features on chr1.
It cannot establish coverage on chrX. The empty chrX array tells us
only what UCSC returned in this window. It leaves cleavage, transcript
usage and the presence of any particular sequence pattern unassessed.
The [chr1 follow-up](POLYA.md) verifies a provider-listed overlap
with one versioned transcript. Review [primary evidence](https://github.com/CultureBotAI/RNATraitsMech/issues/154)
before asserting cleavage.
Keep observations separate from classes under [#2](https://github.com/CultureBotAI/RNATraitsMech/issues/2).

## Reproduce the lookup

Use the [UCSC track endpoint](https://api.genome.ucsc.edu/getData/track) with the
[documented GET format](https://genome.ucsc.edu/goldenPath/help/api.html).
Space requests at least one second apart. These links specify the
complete queries. The timestamps are UTC. All four responses had
HTTP type `application/json`. The file type column reports local
content detection. The short empty response still parsed as JSON.

| Filename and GET URL | Retrieved UTC | File type | Bytes | Raw SHA-256 |
|---|---|---|---:|---|
| [comp31.json](https://api.genome.ucsc.edu/getData/track?genome=hg38;track=wgEncodeGencodeCompV31;chrom=chrX;start=100629803;end=100629810) | 2026-12-28 21:24:58 | application/json | 1,273 | `27fd4391f1da28fb3190ff09ba5d47cd9e03479b305a3249c91f51258b848ceb` |
| [polya50.json](https://api.genome.ucsc.edu/getData/track?genome=hg38;track=wgEncodeGencodePolyaV50;chrom=chrX;start=100626000;end=100638000) | 2026-12-29 04:46:43 | text/plain | 306 | `c5508d50e04cab44c66fb0be92a2358cbd6425f7c2b7c9d27664109f4af6adc9` |
| [control50.json](https://api.genome.ucsc.edu/getData/track?genome=hg38;track=wgEncodeGencodePolyaV50;chrom=chr1;start=134956;end=141482) | 2026-12-29 04:47:39 | application/json | 1,240 | `84c1a931dfce7ad33a2399cb36a18e52bd5cb66a3e6e115901cf4cd287a73e05` |
| [comp50.json](https://api.genome.ucsc.edu/getData/track?genome=hg38;track=wgEncodeGencodeCompV50;chrom=chrX;start=100626000;end=100638000) | 2026-12-29 04:50:48 | application/json | 11,139 | `42d3a35ca0a63124f3e4e209b545ff470a4382c798908cfe91ab1413681decc0` |

We reused the original release 31 file from [#111](ORNAMENT.md).
We checked the first release 50 response against the persisted
library copy before requesting the control. The private library
identifiers in table order are

- `source:ucsc:hg38-gencodecompv31-tspan6-example-json`
- `source:ucsc:hg38-gencodepolyav50-tspan6-window-json`
- `source:ucsc:hg38-gencodepolyav50-chr1-schema-example-json`
- `source:ucsc:hg38-gencodecompv50-tspan6-window-json`

Place the four JSON files under `.temp/gencode147/` using the table
filenames. Keep inputs and results private under the [rights decision](SOURCE_RIGHTS.md).
After `just install`, run these commands from the repository root.

```bash
just verify-gencode
just verify-gencode --apply
just test -q tests/test_gencode.py
```

The [checker](../scripts/adhoc/verify_gencode.py) records each raw
digest. For a fresh download it requires consistent `downloadTime`
and `downloadTimeStamp` fields. The download time must be at or after
the track's `dataTimeStamp`. The checker excludes only the download fields
from the annotation digest, using the [same normalization as #111](ORNAMENT.md).
The code pins the resulting hashes, including query bounds, track
metadata and row order. A missing file, changed annotation, duplicate
JSON key, unexpected version or repeated selected ID stops the check.

The first command prints a preview. Only the full `--apply` flag saves
`assessment.json`. An identical repeat preserved its contents and inode.
Preserve the original assessment before testing a fresh response.
A changed timestamp or raw digest produces a different assessment
and the checker refuses to overwrite the first one.
