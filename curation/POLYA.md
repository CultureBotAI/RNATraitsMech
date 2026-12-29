# When a polyA feature overlaps a transcript end

[Issue #148](https://github.com/CultureBotAI/RNATraitsMech/issues/148)
checks **ENST00000484859.1** in GENCODE human release 50 on GRCh38.p14.
GENCODE lists a site and a signal for this transcript. Both intervals
agree with the UCSC minus-strand model. Record this as a **catalogue
overlap**. The evidence leaves cleavage and isoform use unresolved.

## Decide which claim is supported

| Question | What to check | Decision for this example |
|---|---|---|
| Does a sequence contain a particular pattern? | Identify the exact sequence version and check the pattern independently. | Unassessed. A signal label alone cannot answer this. |
| What did the provider annotate? | Verify release, feature type, strand, chromosome and both bounds. | Two distinct features, one site and one signal. Exclude the separate pseudo feature. |
| Does the provider link it to this transcript? | Require a versioned transcript in the association table and check both coordinate systems. Check whether another model shares the exact 3′ boundary. | Yes, as a reported 3′ overlap. |
| Was cleavage observed in this isoform? | Require a primary study identifying the endpoint, sample and transcript, with evidence distinguishing compatible isoforms. | Unresolved. Keep a functional effect as a further claim requiring its own support. |

A feature file alone cannot establish transcript identity. The
[release README](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/_README.TXT) explains in item 8 that
the standalone polyA file uses placeholder identifiers. Item 23 defines
the transcript association table. Its first column supplies the full
transcript ID. Columns 2–3 give transcript positions and columns 4–8
give chromosome, genomic bounds, strand and feature type. The
[release page](https://www.gencodegenes.org/human/release_50.html)
describes the relation as overlap with a transcript end.

## Verify one association

Start with the [chr1 control from rank 19](GENCODE.md).
The [UCSC PolyA schema](https://genome.ucsc.edu/cgi-bin/hgTables?db=hg38&hgta_doSchema=describe+table+schema&hgta_group=genes&hgta_table=wgEncodeGencodePolyaV50&hgta_track=wgEncodeGencodeV50)
uses numeric feature IDs. Keep them separate from the transcript ID.
Use the explicit label pairs below to account for capitalization.

| UCSC ID | UCSC label | GENCODE metadata type | UCSC genomic interval | Metadata genomic bases | Transcript bases |
|---|---|---|---|---|---|
| 383461 | `polyA_site` | `polya_site` | [141473, 141475) | 141474–141475 | 4859–4860 |
| 383462 | `polyA_signal` | `polya_signal` | [141476, 141482) | 141477–141482 | 4852–4857 |

1. Check the [Comprehensive V50 track](https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=wgEncodeGencodeV50)
   for chr1 [141473, 141482). The query returns 16 transcript spans.
   Only ENST00000484859.1 has its minus-strand 3′ boundary at 141473.
   Its terminal exon contains both features. On this strand the lower
   genomic boundary of the terminal exon determines an exact match.
   A model ending at 141474 would fall inside the site and miss the
   match. Changing only the upper boundary would preserve the match.
   A transcript span can also cross the window through an intron.
2. Read the [UCSC intervals](https://genome-blog.gi.ucsc.edu/blog/2016/12/12/the-ucsc-genome-browser-coordinate-counting-systems/)
   as zero-based, half-open. The first exon in transcript order is
   [146385, 149707), spanning 3,322 bases. The last is [141473, 143011),
   spanning 1,538 bases. The total is 4,860 bases. The private assessment
   lists the exons in ascending genomic order, the reverse of transcript
   order on this strand. For this example require a gap between blocks.
3. For a feature [a, b) wholly inside that last exon, the one-based
   closed genomic interval is [a + 1, b]. Its first transcript base is
   `3322 + 143011 − b + 1` and its last is `3322 + 143011 − a`.
   These conversions reproduce both pairs of metadata coordinates.
   This checks the convention for these rows only. The README names
   the columns without specifying the origin or a general distance rule.
4. Scan the entire metadata table for the selected transcript stem
   and for each exact feature tuple. Require the full version, both
   projected positions and one occurrence of each association. Stop
   if either feature links to another transcript, if a second model
   shares the endpoint or if the records disagree. Never assign a
   unique biological isoform from the number of catalogue matches.

This lookup preserves the [TSPAN6 result](GENCODE.md) and the open
[oRNAment coordinate question](https://github.com/CultureBotAI/RNATraitsMech/issues/112).
Review [primary evidence](https://github.com/CultureBotAI/RNATraitsMech/issues/154)
before considering measured cleavage. Keep the result private under
the [occurrence](https://github.com/CultureBotAI/RNATraitsMech/issues/2),
[class](https://github.com/CultureBotAI/RNATraitsMech/issues/3) and
[publication](SOURCE_RIGHTS.md) decisions.

## Reproduce the private check

Use these filenames under `.temp/polya148/`. Times are UTC on
2026-12-29. The first file checked on M5 was the README. Its library
copy matched before we downloaded the metadata archive. We reused
the exact chr1 control from [#147](GENCODE.md).

| Local file and GET URL | Time | HTTP type | File type | Bytes | SHA-256 |
|---|---|---|---|---:|---|
| [_README.TXT](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/_README.TXT) | 05:32:25 | text/plain | text/plain | 69,086 | `ea687e13394011dfa5734e89047513b4b6120ca9d4914c695045a5af605d4ae6` |
| [gencode.v50.metadata.PolyA_feature.gz](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/gencode.v50.metadata.PolyA_feature.gz) | 05:32:59 | application/x-gzip | application/gzip | 2,798,397 | `8e85b4c42641e969217f5cb92ba668fc101c26c5b8bf4d5f3b8a1d823fbe5199` |
| [control50.json](https://api.genome.ucsc.edu/getData/track?genome=hg38;track=wgEncodeGencodePolyaV50;chrom=chr1;start=134956;end=141482) | 04:47:39 | application/json | application/json | 1,240 | `84c1a931dfce7ad33a2399cb36a18e52bd5cb66a3e6e115901cf4cd287a73e05` |
| [transcripts.json](https://api.genome.ucsc.edu/getData/track?genome=hg38;track=wgEncodeGencodeCompV50;chrom=chr1;start=141473;end=141482) | 05:34:02 | application/json | application/json | 7,011 | `4a2712be855a1556eccecbe1b15428e115fcf716938d736bcf62c799375f58b6` |

The private library identifiers in table order are

- `source:gencode:human-v50-readme-txt`
- `source:gencode:human-v50-metadata-polya-feature-gz`
- `source:ucsc:hg38-gencodepolyav50-chr1-schema-example-json`
- `source:ucsc:hg38-gencodecompv50-chr1-141473-141482-json`

After `just install`, run the commands below. Keep the archive compressed.
The [checker](../scripts/adhoc/verify_polya.py) verifies the README and
archive digests. For the UCSC responses it verifies the query, clocks
and [normalized annotation digests](GENCODE.md) and records the raw
hashes. A later response with unchanged annotations can still produce
a different private assessment.

```bash
just verify-polya
just verify-polya --apply
just test -q tests/test_polya.py tests/test_gencode.py
```

The first command prints the decision. Only the exact `--apply`
flag saves `assessment.json`. Repetition preserved its contents and
inode. The checker refuses to replace a different assessment.
