# One RMDB measurement and a rejected structure match

Keep this measurement with [RMDB TRP4P6_R1J_0000, entry version 2](https://rmdb.stanford.edu/detail/TRP4P6_R1J_0000/).
The deposit describes a GGAA tetraloop and R1 receptor. Its sequence
and secondary structure place the four loop bases at construct positions
79–82. The [2R8S observation](ATLAS_2R8S.md) contains GAAA in a different
RNA. The name P4–P6 cannot establish correspondence.

The [rank 9 pilot](https://github.com/CultureBotAI/RNATraitsMech/issues/80)
checks one 1M7 reactivity profile. It neither assigns a class or activity
nor transfers values to another construct. The [private occurrence](FAMILY_OCCURRENCE.md)
keeps sequence evidence separate from measurements.
[Publication attribution](https://github.com/CultureBotAI/RNATraitsMech/issues/87)
remains open.

## Evidence and disagreement

The RMDB entry credits Rhiju Das as owner and Wipapat Kladwang for
the January 2017 data. Its RDAT file reports 50 mM Na-HEPES at pH 8.0,
10 mM MgCl₂ and 24 °C. It lists background subtraction, correction for
overmodification and normalization to flanking GAGUA loops. These are
conditions and processing annotations for the deposited values. The
reported error column has no further statistical interpretation here.

The entry cites [Watkins, Geniesse, Kladwang, Zakrevsky, Jaeger and Das (2018)](https://doi.org/10.1126/sciadv.aar5316),
*Science Advances* 4, eaar5316 ([PMID:29806027](https://pubmed.ncbi.nlm.nih.gov/29806027/)).
The [Chemical mapping table](https://pmc.ncbi.nlm.nih.gov/articles/PMC5969821/#Ta)
describes both `TRP4P6_R1J_0000` and `TRP4P6_C72_0000` as GAAA/C7.2.
The R1J deposit's comment and observed GGAA sequence disagree with that row.
The deposited secondary structure marks the loop. It cannot establish
which sample the authors intended to cite. Record the disagreement and
do not merge the accessions, silently correct the paper or use the
citation as independent confirmation of the construct.
The [attribution review](RMDB_ATTRIBUTION.md) compares the two deposits
and lists the evidence needed to resolve the conflict.

## Which positions were measured?

The [RDAT format](https://rmdb.stanford.edu/deposit/specs/) distinguishes
the file format version (0.34 here) from the entry version. The file
contains a name but no RMDB accession or entry version field. The
[release](https://github.com/DasLab/rmdb.github.io/releases/tag/data-rna-structures),
[asset 421587686](https://api.github.com/repos/DasLab/rmdb.github.io/releases/assets/421587686),
filename and SHA-256 identify the bytes. We manually checked the accession,
version, credits and paper reference in the
[archived catalogue entry](https://github.com/DasLab/rmdb.github.io/blob/0a267edb82a30119a0af3b3dfc8fcbf6dbf07357/_entries/TRP4P6_R1J_0000.md).
The offline check verifies the RDAT digest and preserves the deposit
comments in order. It does not fetch or validate the catalogue or release API.

1. Read the full 240-base sequence and deposited dot-bracket structure.
   Check all 220 `SEQPOS` labels in order. For this deposit the one-based
   construct position equals the numeric part of the label minus 71.
   Check each base against the sequence. Labels 72–291 cover positions
   1–220. The last 20 positions have no measurements in these vectors.
2. Match each indexed annotation to its reactivity and error vectors.
   Rows 1, 2 and 3 identify DMS, CMCT and 1M7 respectively. Each vector
   must contain 220 finite numbers. Three profiles give 660 reactivities.
3. Select row 3 and pair each value with the error at the same vector
   index. Preserve the original numeric strings, including reported zeros.
   Check the four unpaired bases between the flanks of the deposited loop.

| RDAT label | Construct position (one-based) | Vector index (zero-based) |
|---|---:|---:|
| G150 | 79 | 78 |
| G151 | 80 | 79 |
| A152 | 81 | 80 |
| A153 | 82 | 81 |

4. Independently reconstruct the [Atlas loop](ATLAS_2R8S.md#pin-the-two-inputs)
   from HL 4.17 and 2R8S revision 1.3. The 159-base structure entity has
   GAAA at author chain R positions 150–153, label chain A positions
   49–52. Its second base differs despite the similar numbers. Keep
   the observations separate. No alignment was computed.

## Private reproduction

Place the two [Atlas inputs](ATLAS_2R8S.md#pin-the-two-inputs) under
`.temp/atlas42/`. Keep the following sources under `.temp/rmdb80/`.
Use the original bytes or verified library copies. The last row describes
a local XML selection. Reproduce it from the verified original only when
the excerpt is absent.

| Source | Acquired or selected UTC | HTTP type | File type | Bytes | SHA-256 |
|---|---|---|---|---:|---|
| [TRP4P6_R1J_0000.rdat](https://github.com/DasLab/rmdb.github.io/releases/download/data-rna-structures/TRP4P6_R1J_0000.rdat) | 2026-12-27T16:31:41Z | application/octet-stream | text/plain | 15465 | `d7c24629da10eabf6dd3bf43953570bd7e416e517a906bb12963d6b9740e9438` |
| [PMC5969821.xml](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC5969821/fullTextXML) | 2026-12-27T16:30:30Z | application/xml | application/xml | 159509 | `955fae53fb2b4c9ba2616f33a6882bbc7787cc519105311aac268feb34b98a5d` |
| PMC5969821-Ta.xml | 2026-12-27T16:30:53Z | local | application/xml | 1116 | `6262f8ab758b63bcf9c03c7b731d0622765a57dcab79323898e88103ecbeff54` |

```bash
(set -C && xmllint --nonet --xpath '//body//table-wrap[@id="Ta"]' .temp/rmdb80/PMC5969821.xml \
  > .temp/rmdb80/PMC5969821-Ta.xml)
```

The private library identifiers are `source:rmdb:TRP4P6_R1J_0000-v2-rdat`
and `source:europepmc:PMC5969821-Ta-xml`. Keep the full XML local.
The [checker](../scripts/adhoc/verify_rmdb_measurement.py) uses the
RDAT and table excerpt after verifying their digests. Run from the
repository root after `just install`.

```bash
just verify-rmdb-measurement
just verify-rmdb-measurement --apply
just test -q tests/test_rmdb_measurement.py
```

The first command prints a summary. Only `--apply` saves the complete
sequence, structure, ordered deposit comments, catalogue link, annotations
and selected measurements to `.temp/rmdb80/measurement.json`. An existing
file with different content stops the write. To retain a result from
before the comments were included, archive it under a separate private
filename before running the updated check.

The [synthetic tests](../tests/test_rmdb_measurement.py) check all four
value and error pairs, including a reported zero. The table comparison
reads text inside and after inline tags and rejects empty cells, duplicate
or missing accessions and changed descriptions. Tests also cover changed
files, inconsistent positions, invalid modifiers and conflicting output.
Recheck the evidence if any input changes. This checker is specific to this release.

## Credit and reuse

Credit [Cordero, Lucks and Das (2012)](https://doi.org/10.1093/bioinformatics/bts554)
for RMDB. [RMDB terms](https://rmdb.stanford.edu/about/) place the data
and metadata under CC0 1.0. Site prose and code have separate CC BY-SA
terms. The table excerpt is a selection from Watkins et al., © 2018 the
authors, [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/).
Retain the [Atlas and wwPDB credits](ATLAS_2R8S.md#pin-the-two-inputs).
Keep the inputs and private results outside the site and exports under
[the source rights review](SOURCE_RIGHTS.md).
