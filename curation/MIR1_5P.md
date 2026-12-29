# Should the human MIR-1 P1 star inherit the miRBase 5p accession?

**Leave the MirGeneDB alias empty.** Both catalogues annotate the 5p arm
at this locus. Their 5p intervals overlap, but the MirGeneDB star
extends farther at the 3′ end.
Keep [MIMAT0060794](https://www.mirbase.org/mature/MIMAT0060794) as a
comparison candidate only. This resolves the curation decision in
[#118](https://github.com/CultureBotAI/RNATraitsMech/issues/118).
It adds no trait, occurrence, equivalence assertion or mapping.

## Follow the precursor across releases

Use the [human P1 entry](https://mirgenedb.org/show/hsa/Mir-1-P1) and
its precursor alias [MI0000437](https://www.mirbase.org/hairpin/MI0000437).
Compare the chromosome 18 minus strand on
[GRCh38 (hg38)](https://genome.ucsc.edu/cgi-bin/hgGateway?db=hg38).
The [earlier four-locus check](MIRGENEDB.md) shows why the shared 3p
accession MIMAT0000416 alone would also select P3 on chromosome 20.

| Catalogue | Date and its meaning | Observation at P1 |
|---|---|---|
| [miRBase 22](https://www.mirbase.org/download/PREVIOUS_RELEASES/22/genomes) | 2018-03-05 GFF date | Only a 3p child under this hairpin. No 5p product listed here. |
| [MirGeneDB 3.0](https://academic.oup.com/nar/article/53/D1/D116/7914206) | 2024-11-30 paper published online | The 5p star feature lacks `Alias` and the entry displays `None`. |
| [miRBase 23.1](https://www.mirbase.org/download/CURRENT/README/) | 2026-09-16 GFF date | A mature 5p product, MIMAT0060794, appears alongside the 3p product. |

These are two miRBase snapshots. They establish a change between the
files, without dating the first appearance of the 5p record. The
MirGeneDB paper date does not date the last edit of this entry.
An unlisted product or an empty accession says nothing about whether
the arm exists biologically.

Match `Derives_from` to the hairpin ID. Across the two miRBase releases
the precursor and its 3p product retain their respective intervals.
The 3p name changes from `hsa-miR-1-3p` to `hsa-miR-1-2-3p`.
Compare the 5p features directly, independently of precursor lengths.
[GFF3 coordinates](https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md)
are one-based and inclusive, so length is `end − start + 1`. On this
strand the higher coordinate gives the 5′ end. The lower coordinate
gives the 3′ end and is lower in MirGeneDB. Keep numerical results in
the private assessment. This check compares annotated intervals only.
It cannot establish sequence identity, expression, function or
experimental support.

### Why the labels can differ

The [MirGeneDB downloads](https://mirgenedb.org/download) distinguish arm
(5p or 3p) from role (mature or star). The [3.0 paper, Figure 4](https://doi.org/10.1093/nar/gkae1094)
analyzes mature arms separately and sets aside co-mature cases with
similar read counts. Use the star label in this record. We did not
measure arm abundance or infer a role from the suffix 5p.

The [miRBase release paper](https://doi.org/10.1093/nar/gkag1249) describes
adding second-arm products and refining mature ends using the most
abundant reads across datasets. Its term *mature* can apply to products
from both arms. We checked the [22 notes](https://www.mirbase.org/download_version_files/22/README)
and [23.1 notes](https://www.mirbase.org/download/CURRENT/README/) on
2026-12-29 UTC. The latter link follows the current release. Neither
these policies nor the chronology establishes why MirGeneDB lacks
this particular alias.
Recheck if a versioned cross-reference or a revised endpoint appears.
Keep any later assertion separate from the original observation.

## Repeat the check offline

Keep the three inputs and the assessment private under the
[source terms](SOURCE_RIGHTS.md). Reuse only the pinned human
`.temp/mirgene117/hsa.gff` from [the original procedure](MIRGENEDB.md).
We verified the 23.1 download first, including the saved bytes, header,
parent and products, before acquiring the archive. Both human downloads
returned HTTP 200 with type `gff3` and contained ASCII text.

| Local file and resolved URL | Retrieved UTC | Bytes | SHA-256 |
|---|---|---:|---|
| [v23.gff3](https://www.mirbase.org/download/hsa.gff3) | 2026-12-29 09:06:34 | 545505 | `45b2aa4f8306dc6b86831f652acb166567efe9e59c599d1b6f009f15d3424d07` |
| [v22.gff3](https://www.mirbase.org/download_version_genome_files/22/hsa.gff3) | 2026-12-29 09:11:53 | 534796 | `d02c0b4e9a401e66240418a572a10732b103dd64acfd10f59df171bcbbd40f59` |

For a public reproduction, use the download links in the table if the
pinned files are unavailable locally. Start with an empty private
workspace under the repository root. Use real directories for
`.temp/`, `.temp/mirgene117/` and `.temp/mir1-118/`. Start from a
trusted checkout, use a path without symlinked ancestors and ensure
only the owner can write to `.temp/`. Use owner-only
permissions for both comparison directories (0700) and files (0600).
Set `umask 077` before creating them. Leave existing files untouched.
Fetch [the human MirGeneDB file](https://mirgenedb.org/gff/hsa?all=1&sort=pos)
into `.temp/mirgene117/hsa.gff` if needed. Verify the original size
and digest in [MIRGENEDB.md](MIRGENEDB.md).

Save the first miRBase download under `.temp/mir1-118/` as `v23.gff3`
(**23.1**). Compare its byte count and SHA-256 with the table before
downloading the archived `v22.gff3`. Stop on a mismatch, a redirect to
an unexpected provider or a different release. The current link can
change in place. Review any different bytes separately.

```bash
wc -c .temp/mir1-118/v23.gff3
shasum -a 256 .temp/mir1-118/v23.gff3
```

Repeat those two checks for `.temp/mir1-118/v22.gff3` once saved.
The comparison itself requires no network access.

After `just install`, run from the repository root.

```bash
just verify-mir1-5p
just verify-mir1-5p --apply
just test -q tests/test_mirgenedb.py
```

The [checker](../scripts/adhoc/verify_mir1_5p.py) verifies all three
digests, headers, assemblies and selected features. It uses the
[original checks](../scripts/adhoc/verify_mirgenedb.py) for both human
loci and tests the miRBase parent and child identities, strand, order
and containment. Require overlap between catalogues on each arm before
comparing ends. Repeat the linked page and policy checks manually.
The first command prints a summary. Only `--apply` saves
`.temp/mir1-118/assessment.json`. A repeated run preserved its inode,
checksum and owner-only permissions. The checker refuses symlinked input or
output files, symlinked working directories and group or other access.
A conflicting result stops the run. The #117 assessment stayed
unchanged.
