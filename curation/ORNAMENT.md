# oRNAment V1 and two TSPAN6 isoforms

[Issue #111](https://github.com/CultureBotAI/RNATraitsMech/issues/111)
covers rank 14. The [V1 tutorial](https://rnabiology.ircm.qc.ca/oRNAment/tutorial/)
shows one predicted interval on two human TSPAN6 transcripts. The
transcript positions differ because the spliced transcripts differ.
With inclusive endpoints, both positions fit two ways of numbering
bases. Keep the coordinates unresolved under [#112](https://github.com/CultureBotAI/RNATraitsMech/issues/112).

The [full overview check](ORNAMENT_ORIGINS.md) covers all nine
visible rows. Both origin pairs still fit. A separate plus-strand
reference lacks a matching V1 observation in this review.

Use the tutorial for **manual discovery only**. The display supplies
neither experimental evidence of binding nor two independent studies.
Keep the two isoforms distinct. Add no site, trait or ProteinTraitsMech
edge from this lookup.

## Read one example

1. Open the [original results overview](https://rnabiology.ircm.qc.ca/BIF/oRNAment/static/tutorial/Results_overview.png)
   from the tutorial. In the bottom table, compare data rows **1 and 8**.
   Verify the same TSPAN6 gene, protein-coding transcript biotypes,
   A1CF motif label, chromosome, genomic endpoints and 3′ UTR.
   Preserve each unsuffixed transcript ID and its displayed position.
2. Check [Benoit Bouvrette et al.](https://academic.oup.com/nar/article/48/D1/D166/5625539)
   for the meaning of the columns. The matrix similarity score describes
   a match to a motif. The unpaired probability is a separate structural
   prediction. Neither measures the probability of binding. Copy both
   fields exactly, including three decimal places. The figure check is
   manual. The script verifies the image and transcription digests
   independently and does no optical character recognition.
3. The tutorial uses Ensembl 97 and human GRCh38. The
   [release table](https://www.gencodegenes.org/human/releases.html)
   pairs Ensembl 97 with [GENCODE 31](https://www.gencodegenes.org/human/release_31.html)
   on GRCh38.p12. Check the stable transcript IDs against the UCSC
   `hg38` table `wgEncodeGencodeCompV31`. The matching reference models
   are `ENST00000373020.8` and `ENST00000612152.4`. Only the reference
   supplies these suffixes. This comparison leaves the actual oRNAment
   input sequences and their versions unverified.
4. Keep [oRNAment V2](https://doi.org/10.1093/nar/gkag1165) separate.
   It uses Ensembl 115 and includes flanking introns. Recheck its terms,
   coordinates and fields before use. This pilot tests the V1 figure
   only. It leaves the [bulk CSV and BED files](https://rnabiology.ircm.qc.ca/oRNAment/downloads/)
   and their coordinate conventions untested.

## Why both interpretations fit

The [V1 tutorial](https://rnabiology.ircm.qc.ca/oRNAment/tutorial/)
specifies seven bases for every motif, including the A1CF example.
For these rows, counting both genomic endpoints gives seven bases.
Reading the same numbers as a half-open interval would give six.
That shorter span could fit two zero-based origins but would violate
the V1 width requirement. This says nothing about the separate BED files.

Assume also that the displayed transcript position identifies the
first base in transcript order. The checker records those assumptions
and tests both origins for each coordinate system independently. UCSC stores
[zero-based, half-open intervals](https://genome-blog.gi.ucsc.edu/blog/2016/12/12/the-ucsc-genome-browser-coordinate-counting-systems/).
Both transcripts are on the minus strand. The span lies in the exon
with the lowest genomic coordinates, downstream of the coding sequence.

For displayed endpoints `a` and `b`, subtract the candidate genomic origin
`g` to obtain the half-open interval `[a − g, b − g + 1)`. Add the lengths
of all higher exons to the distance between that interval's exclusive
end and the exon end. Add the candidate transcript origin to compare
the resulting offset with the figure.

| Genomic origin | Transcript origin | Fits both displayed positions |
|---|---|---|
| 0 | 0 | No |
| 0 | 1 | Yes |
| 1 | 0 | Yes |
| 1 | 1 | No |

A one-base change in the genomic origin cancels a one-base change in
the opposite direction in the transcript origin. A second isoform on
the same strand does not break the tie. Seek a V1 field definition or
an independent control such as a documented plus-strand example before
mapping either row. The interval query below selects overlapping models.
Its bounds do not determine which convention the figure uses.

## Reproduce the private check

Keep the inputs in `.temp/ornament111/`. The table records UTC times
on 2026-12-28. Review [reuse limits](SOURCE_RIGHTS.md) before obtaining
a new copy. Keep the source files, selected rows and assessment private.

| Local filename | Retrieved or transcribed UTC | HTTP type | File type | Bytes | SHA-256 |
|---|---|---|---|---:|---|
| [Results_overview.png](https://rnabiology.ircm.qc.ca/BIF/oRNAment/static/tutorial/Results_overview.png) | 21:23:52 | image/png | image/png | 236284 | `deb442661afe3404fd1d9b4ee613b06784cdbcf2b6510ccfdc2ad2e87be72711` |
| tutorial-pair.tsv | 21:26:10 | Local | text/tab-separated-values | 203 | `006aff1958580855d091db66ebd107a1505474610bf4e3a3a1d6b215b281e3cc` |
| [tspan6-gencode31.json](https://api.genome.ucsc.edu/getData/track) | 21:24:58 | application/json | application/json | 1273 | `27fd4391f1da28fb3190ff09ba5d47cd9e03479b305a3249c91f51258b848ceb` |

For the TSV use UTF-8, tabs, LF line endings and a final newline. Use
these eight column names in order and the display rows in the order
above. Copy `ensembl_transcript_id`, `motif`, `transcript_position`,
`score`, `unpaired_probability`, `chr`, `exon_start` and `exon_end`.
Keep the space before the motif index in parentheses.

```text
transcript	motif	position	score	unpaired_probability	chrom	start	end
```

For the [UCSC API](https://genome.ucsc.edu/goldenPath/help/api.html)
use GET on the linked track endpoint with the following query. Replace
the two arithmetic expressions with decimal integers from the figure.

```text
genome=hg38;track=wgEncodeGencodeCompV31;chrom=chrX;start={a-1};end={b}
```

The private library identifiers are `source:ornament:v1-tutorial-results-overview-png`
and `source:ucsc:hg38-gencodecompv31-tspan6-example-json`. A fresh API response carries a
new retrieval time. The checker verifies that both clock fields agree,
then excludes only `downloadTime` and `downloadTimeStamp` from the
annotation digest. Sort JSON keys, use compact separators, retain array
order and append LF. The expected SHA-256 is
`cf7baa0c10eb2e785b372192c9a8578352756e6b2fdb0e7635d5645b91a4fb80`.
The private result still records the full raw digests. Both UCSC clock
fields are required. The UTC timestamp uses zero-padded components in
`YYYY:MM:DDThh:mm:ssZ` and the Unix timestamp is an integer.

After `just install`, run the [offline checker](../scripts/adhoc/verify_ornament.py)
from the repository root.

```bash
just verify-ornament
just verify-ornament --apply
just test -q tests/test_ornament.py
```

The first command prints only a summary. The second saves one private
`assessment.json`. Repeating it preserved the original file and checksum.
A conflict stops the run. The checks cover the two named isoforms only.

### Check a new response without replacing a decision

Before fetching a fresh response, move the whole private directory
to an unused sibling in the same checkout. The following commands
preserve the first assessment. Choose a new archive name each time.
Run them from the repository root with the checker stopped.

```bash
(
    set -eu
    umask 077
    test -s .temp/ornament111/assessment.json
    test ! -e .temp/ornament111-initial-295b112
    mv .temp/ornament111 .temp/ornament111-initial-295b112
    mkdir -m 700 .temp/ornament111
    cp -p .temp/ornament111-initial-295b112/Results_overview.png \
          .temp/ornament111-initial-295b112/tutorial-pair.tsv .temp/ornament111/
)
```

Save the new response under the original JSON filename in the new
directory. Repeat the dry run and apply commands. Compare the annotation
digest and coordinate decision. Leave the original archive intact.

We tested this on M5 on 2026-12-28 UTC. The repeat query at 21:43:26
returned 1273 bytes of application/json with raw SHA-256
`c9f7d2ed64124416837d4453c04759c80e9aa02931c3396a339e699737a7da96`.
The annotation digest and both origin pairs stayed the same. The
earlier private assessment retained its original checksum.
