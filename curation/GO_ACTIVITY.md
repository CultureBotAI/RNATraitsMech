# Which component carries ribonuclease P activity?

Keep [GO:0004526](https://amigo.geneontology.org/amigo/term/GO:0004526)
(`ribonuclease P activity`) as a candidate molecular function descriptor.
In vitro, *E. coli* M1 RNA can cleave a precursor tRNA at the junction
that removes its 5′ leader. The experiment also detected other cuts.
The evidence does not establish exclusive site selection, RNA sufficiency
in vivo or activity of every member of an RNA family.

This [rank 8 check](https://github.com/CultureBotAI/RNATraitsMech/issues/63)
qualifies a procedure. It adds no GO annotation, mapping, trait or observation
to the catalogue. [Class review](https://github.com/CultureBotAI/RNATraitsMech/issues/3)
remains open. A future record would need its own evidence and review.

## Read the experiments separately

[Guerrier-Takada, Gardiner, Marsh, Pace and Altman, Cell (1983)](https://pubmed.ncbi.nlm.nih.gov/6197186/)
([DOI](https://doi.org/10.1016/0092-8674(83)90117-4)) tested separate
subunits and reconstituted complexes. The abstract supports the following
distinctions. “Permissive” below groups the two reported conditions in
which isolated RNA was active. It does not describe all buffers.

| Material and substrate | Result in the abstract | Consequence for attribution |
|---|---|---|
| Purified *E. coli* M1 RNA or *B. subtilis* P-RNA with pre-tRNA | Both RNAs catalysed cleavage in permissive conditions. | Credit each RNA for conditional cleavage. The abstract does not specify the cut position. |
| The corresponding proteins tested alone | No catalysis detected. | Reject protein-alone activity under those conditions. |
| Pre-tRNA under the lower-magnesium condition without spermidine | Activity required both subunits. | Keep the result with the complex. Reject unconditional RNA sufficiency. |
| *E. coli* 4.5S precursor | Only complexes containing M1 RNA and a protein from either species were active. | Reject M1 alone for this substrate. This substrate also falls outside the pre-tRNA definition. |

The GO definition specifies endonucleolytic removal of a pre-tRNA 5′
extension. To check that detail, use a second primary study by
[Ema Kikovska, Mathias Brännvall, Joanna Kufel and Leif A. Kirsebom](https://doi.org/10.1093/nar/gki344),
*Nucleic Acids Research* 33(6), 2012–2021 (2005), Oxford University Press
([PMID:15817565](https://pubmed.ncbi.nlm.nih.gov/15817565/)).
Read the [Results paragraph citing Figure 2A](https://pmc.ncbi.nlm.nih.gov/articles/PMC1074746/#fig2)
with the panel caption and the authors’ numbering convention.

For the full-length pGln U/A precursor tested with *E. coli* M1 RNA,
the authors report cleavage immediately before +1 (the first mature
residue) and at −1 and +2. A canonical cut occurred, but the claim that
every cut was canonical fails. Use this evidence only for that RNA and
substrate. The data do not assign positions to the 1983 experiments or
to *B. subtilis* P-RNA. An Rfam hit alone supplies none of these assays.

## Check the ontology

Credit the [Gene Ontology Consortium](https://geneontology.org/docs/go-citation-policy/)
under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
We selected one term and one ancestry path from the **2026-08-05** GO
release and paraphrased the definition. The OBO header has its own
`data-version`, **releases/2026-07-26**. Keep both dates. See
[Ashburner et al. (2000)](https://doi.org/10.1038/75556) and
[the GO knowledgebase update](https://doi.org/10.1093/nar/gkaf1292).

The term is a primary, non-obsolete ID in `molecular_function`. Its
direct parents are GO:0004549 and GO:0016891. Follow these `is_a` edges
to the [schema's MolecularFunctionTerm root](../src/rnatraitsmech/schema/rnatraitsmech.yaml).

```text
GO:0004526 → GO:0004549 → GO:0140101 → GO:0140098 → GO:0140640 → GO:0003824 → GO:0003674
```

The configured OLS adapter agreed on label, parents and root. Live text
search timed out. The exact label search succeeded on the pinned file.

```bash
just search-term simpleobo:.temp/go63/go-basic.obo 'ribonuclease P activity'
just term-info GO GO:0004526
just term-parents GO:0004526
just term-under GO:0004526 GO:0003674
```

## Reproduce the check privately

Use the dated files or verified library copies. Keep the OBO and XML in
`.temp/go63/` and the validator's Markdown under `references_cache/`.
The SHA-256 values cover complete files, including metadata and line endings.

| File | UTC acquisition or selection | HTTP type | File type | Bytes | SHA-256 |
|---|---|---|---|---:|---|
| [go-basic.obo](https://release.geneontology.org/2026-08-05/ontology/go-basic.obo) | 2026-12-27T08:47:41Z | text/obo | text/obo | 32227785 | `b08d45b268b8c24ccb2513dbbbc7d4df9f6521c099b413f79eb31e06e0fa3bcc` |
| [PMID_6197186.md](https://pubmed.ncbi.nlm.nih.gov/6197186/) | 2026-12-27T08:47:08Z | unrecorded by validator | text/markdown | 1833 | `c1747d5846748cf388fa56e43922532cc4972de2e9c2f4fc64be7bd2b458b311` |
| [PMC1074746.xml](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC1074746/fullTextXML) | 2026-12-27T08:50:04Z | application/xml | application/xml | 127056 | `ad494753bb02cda8687a555ed8c416f0608bf788b9567492f7cea8ab2ffd7350` |
| PMC1074746-sites.xml | 2026-12-27T08:51:38Z | local selection | application/xml | 2299 | `d97fa552a16ec6f0a6baca4d6a625cc344e6766ee6a192e51cd1df6d0b52af97` |

The library keys are `source:go:2026-08-05-go-basic-obo` (artifact),
`pmid:6197186` (abstract) and `source:europepmc:PMC1074746-results-xml`
(local excerpt, artifact). The original XML stayed on M5. The validator
cache came from `just fetch-reference PMID:6197186` with extractor version 1.
To recreate the XML excerpt, verify the original digest first, then
select the single paragraph with the Figure 2A cross-reference using
libxml 2.15.4. Skip extraction if you already have the verified excerpt.

```bash
(set -C && xmllint --nonet --xpath '//body//p[xref[@rid="fig2" and .="Figure 2A"]]' .temp/go63/PMC1074746.xml \
  > .temp/go63/PMC1074746-sites.xml)
just verify-go-activity
just verify-go-activity --apply
```

The [offline check](../scripts/adhoc/verify_go_activity.py) verifies the
three input digests, the active primary IDs, label, namespace and the six
edges on the path through GO:0004549 shown above. The live parent lookup
also checks the second direct parent, GO:0016891.
The assay table encodes the readings above. A missing
match means **unsupported here**, even when no negative experiment was
performed. No text parser decides what an experiment proves.

The dry run prints metadata. Applying twice preserved the same private
`.temp/go63/assessment.json` byte for byte. The [synthetic tests](../tests/test_go_activity.py)
reject changed or absent files, incorrect labels, aliases, obsolete terms,
wrong ancestry, swapped evidence and conflicting output. Stop on changed
bytes and reassess the source before changing a pin. Keep source files,
excerpts and saved results out of the [public outputs](SOURCE_RIGHTS.md).
