# What the observed RNA ends establish

**Leave cleavage of ENST00000484859.1 unresolved.** The
[GENCODE 50 comparison](POLYA.md) places a polyA site and a signal at
the annotated end of this transcript. The [primary study](https://doi.org/10.1261/rna.078703.121)
reviewed for [#154](https://github.com/CultureBotAI/RNATraitsMech/issues/154)
reports a candidate *ADGRE1* isoform in human GM12878 cells and
compares it with cDNA reads from human peripheral blood mononuclear
cells. Both observations concern a different gene from the target.

## Check the transcript first

The [UCSC Comprehensive V50 transcript track](https://api.genome.ucsc.edu/getData/track?genome=hg38;track=wgEncodeGencodeCompV50;chrom=chr1;start=141473;end=141482)
pairs `name` ENST00000484859.1 with `name2` ENSG00000241860 on
chromosome 1. Of the 16 transcript spans returned, only this model has
a zero-based `txStart` of 141473 in the UCSC API response. On the minus
strand this is the 3′ boundary. The terminal base is chr1:141474 in
the [browser’s one-based display](https://genome-blog.gi.ucsc.edu/blog/2016/12/12/the-ucsc-genome-browser-coordinate-counting-systems/).

The separate [UCSC PolyA V50 feature track](https://api.genome.ucsc.edu/getData/track?genome=hg38;track=wgEncodeGencodePolyaV50;chrom=chr1;start=134956;end=141482)
lists site 383461 at the zero-based, half-open interval [141473, 141475).
On GRCh38.p14 these are bases 141474–141475, counting from one and
including both ends. The [catalogue overlap](POLYA.md) cannot tell
us which RNAs a sample contains.

On 2026-12-29 UTC a [targeted Europe PMC search](https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=%28%22ENST00000484859%22%20OR%20%22ENST00000484859.1%22%20OR%20%22ENSG00000241860%22%29%20AND%20%28polyadenylation%20OR%20%22cleavage%20site%22%20OR%20%22poly%28A%29%20site%22%29&format=json)
returned zero hits. It combined the versioned transcript, its stem or the
gene ID with terms for polyadenylation or cleavage sites. The search
could miss other names, figures and supplementary tables. It cannot
rule out an observation.

## Read the evidence in context

[NCBI Gene 2015](https://www.ncbi.nlm.nih.gov/gene/2015/)
places *ADGRE1* on chromosome 19. Use the example to assess the strength
of the evidence within that locus. [Mulroney et al. (2022)](https://pubmed.ncbi.nlm.nih.gov/34728536/)
provide no crosswalk from the candidate to the chromosome 1 transcript.

| Question | What the paper shows | What a curator can conclude |
|---|---|---|
| What RNA was observed? | [Figure 6A–B and Results](https://pmc.ncbi.nlm.nih.gov/articles/PMC8906549/#RNA078703MULF6) compare GENCODE v32 with nine RNA scaffolds from human GM12878 cells. The candidate has an internal start and six previously described exons. | The linked features support a candidate isoform in this sample. The authors describe it as unannotated. Keep its study label and figure location. |
| How precise is the 3′ evidence? | [Figure 5 and Results](https://pmc.ncbi.nlm.nih.gov/articles/PMC8906549/#RNA078703MULF5) describe selection of aligned ends within −60 to +10 nucleotides of an annotated site. Figure 6C shows Poly(A)Site 2.0 annotations near the observed ends. | Proximity was a selection criterion. Counting it again as independent confirmation would overstate the evidence. These panels leave the exact cleavage base and its unique use by this isoform unresolved. |
| What distinguishes the candidate? | Figure 6G and the accompanying text support the 5′ end and exon composition. Figure 6H compares cDNA reads from human peripheral blood mononuclear cells. | The authors found the candidate structure in a second sample context. Support for its start and exon chain cannot assign an exclusive 3′ end. |

## When to reconsider

For the chromosome 1 example, record the study, sample, assembly, strand
and coordinate convention. Require a measured end linked to the versioned
transcript or an explicit mapping to it. Identify the features that
distinguish the RNA from other compatible isoforms. If alternatives
remain, retain the reported endpoint precision and leave the isoform
unresolved. A functional effect needs separate evidence. Sequence
matching remains unassessed.

Keep possible [occurrences](https://github.com/CultureBotAI/RNATraitsMech/issues/2)
separate from [class decisions](https://github.com/CultureBotAI/RNATraitsMech/issues/3).
This review adds no record or mapping. The [release hold](SOURCE_RIGHTS.md)
continues.

## Recheck the sources

The reference validator cached only the abstract. Read the Results
paragraphs accompanying Figures 5 and 6 in the versioned full text
before assessing the panels. The table above paraphrases the article.
For the chromosome 1 inputs use the hashes in [POLYA.md](POLYA.md).

| Private copy | Acquisition on 2026-12-29 UTC | Bytes | SHA-256 |
|---|---|---:|---|
| [PMID 34728536](https://pubmed.ncbi.nlm.nih.gov/34728536/) via `just fetch-reference PMID:34728536`, Markdown | 06:08:07 | 2,398 | `49914a4e8d00905a4d463b75b63a90b5ad11aab410741ef58e9927f35a15b9b0` |
| [PMC8906549.1 XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC8906549.1/PMC8906549.1.xml) from the PMC open-access archive | 06:11:13 | 148,425 | `dbd9782a593089a702e22baf7935569b3a1757da0e7be6a1d2b5ed3c87c0d41d` |

The library keys are `pmid:34728536` (abstract) and
`doi:10.1261/rna.078703.121` (fulltext). The XML figure IDs are
`RNA078703MULF5` and `RNA078703MULF6`. The downloaded XML and the
Markdown cache each matched their local library object byte for byte.
