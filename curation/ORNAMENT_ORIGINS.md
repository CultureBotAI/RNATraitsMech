# Which oRNAment V1 coordinate system fits the displayed rows?

**Both candidates still fit.** The nine rows visible in the
[V1 overview](https://rnabiology.ircm.qc.ca/BIF/oRNAment/static/tutorial/Results_overview.png)
cover eight distinct genomic intervals on two minus-strand TSPAN6
transcripts. Each row fits both origin pairs from the
[first comparison](ORNAMENT.md). Leave [#112](https://github.com/CultureBotAI/RNATraitsMech/issues/112)
open. Keep site mapping on hold.

The [V1 paper](https://doi.org/10.1093/nar/gkz986) describes the results
table and the [tutorial](https://rnabiology.ircm.qc.ca/oRNAment/tutorial/)
specifies seven-base motifs. Neither description checked here defines
the origins of both displayed fields. The tutorial and
[download index](https://rnabiology.ircm.qc.ca/oRNAment/downloads/)
identify different representations. This check covers the illustrated
table only. Keep bulk CSV, BED, IGV and
[V2](https://doi.org/10.1093/nar/gkag1165) conventions separate.
These are predictions. The display supplies no experimental binding
evidence.

## What the other seven rows add

We transcribed the transcript ID, transcript position, chromosome and
two genomic endpoints from every visible row. A second visual read
confirmed those fields. Rows 1 and 8 reproduce the original pair.
The other rows test whether an exon boundary or a conflicting offset
eliminates a candidate. All eight intervals fit within the lowest
genomic exon downstream of the coding sequence under either origin.
None supplies an independent orientation.

Assume inclusive endpoints, seven bases, a transcript position at the
first base in transcript order and consistent origins within the table.
Use the two [GENCODE 31](https://www.gencodegenes.org/human/releases.html)
models from #111 with [zero-based, half-open UCSC intervals](https://genome-blog.gi.ucsc.edu/blog/2016/12/12/the-ucsc-genome-browser-coordinate-counting-systems/).
For a displayed genomic end `b`, genomic origin `g` and transcript
origin `t`, the predicted position on this minus strand is

```text
bases in higher exons + exon end − (b − g + 1) + t
```

Only the sum `g + t` varies when both interpretations keep the
interval within that exon. For the visible rows this sum is one.

| Genomic origin | Transcript origin | Fits all nine rows |
|---|---|---|
| 0 | 0 | No |
| 0 | 1 | Yes |
| 1 | 0 | Yes |
| 1 | 1 | No |

## What could separate the two candidates

An explicit V1 definition of either origin could break the tie under
the stated assumptions. Another option is an independent plus-strand
row from the same V1 display. Verify the release, transcript identity,
first-base meaning and exon containment before interpreting it. For
a displayed genomic start `a` inside the same plus-strand exon under
both choices, define `p = bases in preceding exons + a − exon start`.
The predicted position is `p − g + t`. The candidates then predict
`p + 1` and `p − 1` respectively. A row matching neither calls for
rechecking the assumptions. Do not choose the closer number.

We selected human GAPDH as a prospective reference. A
[UCSC GENCODE 31 query](https://api.genome.ucsc.edu/getData/track?genome=hg38;track=wgEncodeGencodeCompV31;chrom=chr12;start=6534516;end=6538371)
returned twelve models. Exactly one matched the stable ID
`ENST00000229239` and it was the plus-strand model
`ENST00000229239.10`. This version suffix comes from GENCODE alone.
The [release table](https://www.gencodegenes.org/human/releases.html)
pairs release 31 with Ensembl 97. Query bounds only select records.

On 2026-12-29 UTC the [transcript search linked by the V1 tutorial](https://rnabiology.ircm.qc.ca/oRNAment/search_by_transcripts/)
loaded with the expected fields. These fields alone cannot verify
the release of a live result. The human transcript lookup using the
unsuffixed ID and the species-specific option returned HTTP 403. No results page was saved.
This response is inconclusive about coverage. We obtained **zero
plus-strand display rows** for the comparison. The reference model
by itself cannot resolve the origins.

## Repeat the private comparison

Keep all inputs and the assessment outside Git and public outputs.
Follow the [source terms](SOURCE_RIGHTS.md). Use a trusted checkout,
`umask 077`, real directories with no redirected ancestors and an
owner-writable `.temp/` that you own, with no group or other write bits. Use mode
0700 for the two working directories and 0600 for their files. Preserve
existing files. Review changed inputs in a separate worktree.

1. Reuse the three pinned inputs under `.temp/ornament111/` from the
   [original procedure](ORNAMENT.md). Confirm `just verify-ornament`
   before adding the control. The original assessment is never an input.
2. In `.temp/origins112/overview.tsv`, copy the five fields from the
   nine visible rows in top-to-bottom order. Use unsuffixed IDs, decimal
   integers and the displayed chromosome. Use the tab-separated header
   below, ASCII, LF and a final newline. Verify the saved size and
   SHA-256 before proceeding.
3. Save the linked UCSC response as `.temp/origins112/gapdh31.json`.
   The raw digest below describes our response. On a fresh query, the
   [UCSC reader](../scripts/adhoc/verify_gencode.py) checks both retrieval
   clocks and tolerates only their variation under the
   [#111 normalization](ORNAMENT.md). The expected annotation SHA-256
   is `bb65ef00c66b61d5067548671a4623bcea68713ef40311373d2715b399b88032`.

```text
transcript	position	chrom	start	end
```

| File | Origin on 2026-12-29 UTC | Bytes | SHA-256 |
|---|---|---:|---|
| overview.tsv | Manual transcription at 20:06:24 | 450 | `530cb21e21f9ac8d5185fda0728385dc3da34e94f1486654472044858eb37439` |
| gapdh31.json | UCSC HTTP 200, application/json at 20:05:45 | 5421 | `8f0348e3064e086d48a73fa813e78f10aef5ff71bde98a5bcc2800dcc67f1c66` |

After `just install`, run these offline checks from the checkout root.

```bash
just verify-ornament-origins
just verify-ornament-origins --apply
just test -q tests/test_ornament.py
```

The [checker](../scripts/adhoc/verify_ornament_origins.py) verifies
the pinned files and the manual transcription. It performs no OCR.
Only `--apply` saves `.temp/origins112/assessment.json`. Repetition
preserved the inode and checksum. A conflict stops the run. The
original assessment matched the #111 dry run byte for byte.

The [optional lookup](../scripts/adhoc/query_ornament_v1.py) is separate
from the offline checks. `just query-ornament-v1` previews the fixed
query. Use the full option names. `--check-form` reads the public
form. `--fetch` submits the
single database lookup. The helper discards response pages. An ID
in HTML alone cannot establish a result. If access returns, verify
the actual V1 table and preserve a separately reviewed observation
before revisiting #112.
