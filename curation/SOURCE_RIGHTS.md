# Source credits and release checks

**Hold public release of the data bundles and quotation-bearing pages.**
A public Git checkout already contains short evidence excerpts. Repackaging
them in a database, website or archive requires a separate decision for that
output. Keep source documents, caches, extracts and pilot results private.
The checks below run locally. They grant no publication permission.

## Current attribution review

Updated 2026-12-31 UTC for [issue #4](https://github.com/CultureBotAI/RNATraitsMech/issues/4).
Recheck this inventory against the candidate revision. The seven proposed
traits use 24 evidence items from 11 articles. [NLM's terms](https://www.nlm.nih.gov/databases/download/terms_and_conditions.html)
do not settle reuse of individual articles. Retain the title, authors,
identifier and source link for each quotation.

| Evidence in the records | Source and credit | Decision for a new distribution |
|---|---|---|
| GNRA definition and descriptor, PMID:12592009 | [Correll and Swinger (2003)](https://pubmed.ncbi.nlm.nih.gov/12592009/) | Credit the crystallographic study. Hold the excerpt pending a reuse decision. |
| GNRA definition, PMID:28965269 | [Mukherjee and Bhattacharyya (2017)](https://doi.org/10.1007/s00894-017-3470-1) | No redistribution grant verified for the excerpt. Hold it. |
| Tetraloop definition, descriptor and fold limits, PMID:28673616 | [Bottaro and Lindorff-Larsen (2017)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5529312/) | [Publisher terms](https://www.sciencedirect.com/science/article/pii/S0006349517306331) need review for this use. Hold excerpts and supporting PDFs. |
| RNA Z-turn and the limits of GNRA and UNCG fold assignments, PMID:27999116 | [D’Ascenzo, Leonarski, Vicens and Auffinger (2017)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5311481/) | Article marked [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Include credit, source, license and a note of omissions or edits. Check each separate asset. |
| UNCG definition and descriptor, PMID:24079463 | [Stancik and Brauns (2013)](https://doi.org/10.1021/jp408496z) | [American Chemical Society copyright notice](https://pubmed.ncbi.nlm.nih.gov/24079463/). Hold excerpts pending clearance. |
| AAUAAA sequence and descriptor, PMID:822353 | [Proudfoot and Brownlee (1976)](https://pubmed.ncbi.nlm.nih.gov/822353/) | Hold the excerpt pending reuse review. |
| AAUAAA and its variants, PMID:19032167 | [Kamasawa and Horiuchi (2008)](https://pubmed.ncbi.nlm.nih.gov/19032167/) | Hold the excerpt pending reuse review. |
| Invariant small-subunit rRNA positions, PMID:35115361 | [Noller, Donohue and Gutell (2022)](https://pubmed.ncbi.nlm.nih.gov/35115361/) | Hold the excerpts pending reuse review. |
| RNase P catalysis and descriptor, PMID:6197186 | [Guerrier-Takada, Gardiner, Marsh, Pace and Altman (1983)](https://pubmed.ncbi.nlm.nih.gov/6197186/) | Keep the abstract excerpt under the [existing hold](GO_ACTIVITY.md). |
| RNase P cleavage position and descriptor, PMID:12756331 | [Zahler, Christian and Harris (2003)](https://pubmed.ncbi.nlm.nih.gov/12756331/) | Hold the excerpts pending reuse review. |
| RNase P reaction background and descriptor, PMID:28694328 | [Niland, Anderson, Jankowsky and Harris (2017)](https://pubmed.ncbi.nlm.nih.gov/28694328/) | Hold the excerpts pending reuse review. |

Credit the [Sequence Ontology project](https://obofoundry.org/ontology/so.html)
for SO:0001008, SO:0000714 and SO:0000334 and their labels under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
RNATraitsMech uses SO:0001008 as a [related feature](RFAM_MOTIFS.md#tetraloop-criteria).
The local proposals allow hydrogen bonds within the loop.

Credit the [Gene Ontology Consortium](https://geneontology.org/docs/go-citation-policy/)
for GO:0004526 and its label under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
The RNase P proposal uses the term for the reaction. Its evidence for RNA
catalysis comes from the experiments cited in the record. The dated
[GO source pilot](GO_ACTIVITY.md#check-the-ontology) is a separate assessment.

[Rfam 15.2](https://rfam.org/downloads) supplied the [RM00029](https://rfam.org/motif/RM00029)
candidate accession under CC0. Exclude imported Wikipedia text. Cite the
paper for the class definition. [Project licensing](../LICENSE-data.md)
covers original contributions. Preserve the licenses of the shared modules.

The following checks produced private observations only. Exclude their
inputs and outputs from both the browser and the downloads.

| Pilot | Credit and scope |
|---|---|
| [Hairpin](ATLAS_2R8S.md) | Credit the [BGSU RNA group](https://rna.bgsu.edu/rna3dhub/motifs), Atlas HL 4.17, CC BY 4.0. Record the six-position selection and chain mapping as changes. Cite 2R8S revision 1.3 separately under the [wwPDB archive policy](https://www.wwpdb.org/about/usage-policies). CC0 covers the coordinate file. |
| [Family interval](RFAM_RNACENTRAL.md) | Credit Rfam 15.2 and [RNAcentral 28.0](https://docs.rnacentral.org/license.html) for their CC0 data. Keep the SRPDB source link and [ENA X01037.1](https://www.ebi.ac.uk/ena/browser/view/X01037.1) attribution under the [INSDC policy](https://www.insdc.org/nucleotide-sequence-database-policies-2002/). For the [private occurrence](FAMILY_OCCURRENCE.md) we checked the [Rfam data terms](https://rfam.org/downloads), RNAcentral licence and INSDC policy again on 2026-12-30 UTC. CC0 permits reuse of these Rfam and RNAcentral data. INSDC allows redistribution and calls for original source credit. We compared selected intervals and computed normalized digests. Exclude third-party text and keep the files and occurrence private under #4. The [type check](SRPDB_TYPE.md) also uses the RNAcentral 28.0 HGNC table and one row each from the CircAtlas and CIRCpedia mapping tables under the same RNAcentral terms. The public notes document identifiers, field values and checksums and link to the upstream software. Keep the downloaded files, byte ranges and generated reports private. |
| [Ribonuclease P](GO_ACTIVITY.md) | Credit the [Gene Ontology Consortium](https://geneontology.org/docs/go-citation-policy/), 2026-08-05 release, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We selected a term and ancestry path and summarized the definition. Hold the [1983 abstract](https://pubmed.ncbi.nlm.nih.gov/6197186/) pending permission. The [2005 article](https://pmc.ncbi.nlm.nih.gov/articles/PMC1074746/) permits non-commercial reuse with full credit and notice of partial reproduction. Keep the XML and selected Results paragraph private. |
| [RMDB profile](RMDB_MEASUREMENT.md) | Credit [RMDB](https://rmdb.stanford.edu/about/) for CC0 data and metadata, Wipapat Kladwang for data collection and Rhiju Das as entry owner. Site prose is separate. The [Watkins et al. (2018) table](https://pmc.ncbi.nlm.nih.gov/articles/PMC5969821/#Ta) is a private selection under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). Preserve the hairpin credits above. The [C72 comparison](RMDB_ATTRIBUTION.md) uses the same RMDB terms. The [panel assessment](RMDB_ATTRIBUTION.md#check-the-panel-labels) is public. Keep the original Watkins et al. images, private extracts and bioRxiv metadata response outside the site and exports. The paper's construct assignment remains unresolved in #87. |
| [NAKB geometry](CATALOGUE_SOURCES.md) | Credit [Lawson et al.](https://www.nakb.org/about.html) and [Leontis and Westhof](https://pubmed.ncbi.nlm.nih.gov/11345429/). Keep the Atlas and wwPDB credits above for our separate coordinate calculation. |
| [Ribocentre citation](CATALOGUE_SOURCES.md) | Credit [Deng et al.](https://doi.org/10.1093/nar/gkac840). The RNase P abstract remains under the existing hold. |
| [Ribocentre-switch lookup](CATALOGUE_SOURCES.md) | Credit [Bu et al.](https://doi.org/10.1093/nar/gkad891) and [Gilbert et al.](https://doi.org/10.1038/nsmb.1371). [Rfam](https://rfam.org/downloads) 15.2 and the [wwPDB archive](https://www.wwpdb.org/about/usage-policies) provide the independent data files under CC0. We selected two symbols, checked region identifiers and measured one structural contact. |
| [Private RNA example](PARTNER_EXAMPLE.md) | Reuses the credited UniProtKB, 2ERR, primary abstract, RNAcompete and ATtRACT inputs below. We checked one proposed pair against the original files. Keep both prior assessments, the candidate and the combined result private under #4. |
| [PABPC1 example](PABPC1_EXAMPLE.md) | Credit the [UniProt Consortium](https://www.uniprot.org/uniprotkb/P11940/entry) for P11940 release 2026_04 under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) per the [provider terms](https://www.uniprot.org/help/license). We compared the displayed sequence with the deposited fragment and calculated checksums. Credit [1CVJ](https://www.rcsb.org/structure/1CVJ) under [wwPDB CC0 terms](https://www.wwpdb.org/about/usage-policies) for the assemblies and coordinates and [Deo et al.](https://pubmed.ncbi.nlm.nih.gov/10499800/) for the experiment. Hold the abstract, source files, sequences and assessment under #4. |
| [U1A example](U1A_EXAMPLE.md) | Credit the [UniProt Consortium](https://www.uniprot.org/uniprotkb/P09012/entry) for P09012 release 2026_04 under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) per the [provider terms](https://www.uniprot.org/help/license). We compared a reference segment with the deposited fragment, checked domain annotations and calculated checksums. Credit [1URN](https://www.rcsb.org/structure/1URN) under [wwPDB CC0 terms](https://www.wwpdb.org/about/usage-policies) for the deposit and [Oubridge et al.](https://pubmed.ncbi.nlm.nih.gov/7984237/) for the experiment. The earlier two studies retain their own credits. Hold abstracts, source files, sequences and assessments under #4. |
| [Nova-2 example](NOVA2_EXAMPLE.md) | Credit the [UniProt Consortium](https://www.uniprot.org/uniprotkb/Q9UNW9/entry) for Q9UNW9 release 2026_04 under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) per the [provider terms](https://www.uniprot.org/help/license). We compared the aligned segment, checked overlapping domains and calculated sequence checksums. Credit [1EC6](https://www.rcsb.org/structure/1EC6) under [wwPDB CC0 terms](https://www.wwpdb.org/about/usage-policies) for deposited polymers and coverage and [Lewis et al.](https://pubmed.ncbi.nlm.nih.gov/10676814/) for the experiment. Hold abstracts, snapshots, sequences and assessments under #4. |
| [PUM1 example](PUM1_EXAMPLE.md) | Credit the [UniProt Consortium](https://www.uniprot.org/uniprotkb/Q14671/entry) for Q14671 release 2026_04 under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) per the [provider terms](https://www.uniprot.org/help/license). We compared a fragment, calculated checksums and summarized features with their evidence sources, including UniProtKB's citation of [PMID 21397187](https://pubmed.ncbi.nlm.nih.gov/21397187/). Credit [1M8Y](https://www.rcsb.org/structure/1M8Y) under [wwPDB CC0 terms](https://www.wwpdb.org/about/usage-policies) for deposited polymers and coverage and [Wang et al.](https://pubmed.ncbi.nlm.nih.gov/12202039/) for the experiment. Earlier examples retain their own credits. Hold abstracts, snapshots, sequences and assessments under #4. |
| [PUM1–erk2 example](PUM1_ERK2_EXAMPLE.md) | Credit the [UniProt Consortium](https://www.uniprot.org/uniprotkb/Q14671/entry) for the same Q14671 release 2026_04 under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) per the [provider terms](https://www.uniprot.org/help/license). We rechecked the segment and repeat evidence, compared checksums and summarized [3Q0N](https://www.rcsb.org/structure/3Q0N) under [wwPDB CC0 terms](https://www.wwpdb.org/about/usage-policies). Credit [Lu and Hall](https://pmc.ncbi.nlm.nih.gov/articles/PMC3063405/) for the data and search model in Table 1 and the methods. The NCBI BioC copy is an author manuscript for text mining. Keep that text, the PubMed record, provider snapshots, sequences and assessments private under #4. Earlier credits still apply. |
| [Yeast Puf4](PUF4_EXAMPLE.md) | Credit the [UniProt Consortium](https://www.uniprot.org/uniprotkb/P25339/entry) for P25339 release 2026_04 under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) per the [provider terms](https://www.uniprot.org/help/license). We compared one segment, summarized the feature evidence and checked both assemblies of [3BX2](https://www.rcsb.org/structure/3BX2) under [wwPDB CC0 terms](https://www.wwpdb.org/about/usage-policies). Credit [Miller et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC2802072/) for the experiment and model provenance. Keep the author manuscript, PubMed record, snapshots, sequences and assessment private under #4. Earlier credits still apply. |
| [Archaeal L7Ae](L7AE_EXAMPLE.md) | Credit the [UniProt Consortium](https://www.uniprot.org/uniprotkb/O29494/entry) for O29494 release 2026_04 under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) per the [provider terms](https://www.uniprot.org/help/license). We compared the reference chain with [1RLG](https://www.rcsb.org/structure/1RLG) and summarized modified sites and coordinate coverage under [wwPDB CC0 terms](https://www.wwpdb.org/about/usage-policies). Credit [Moore et al.](https://pubmed.ncbi.nlm.nih.gov/15130473/) for the experiment and fold assignment. Keep the PubMed record, JSON, headers, archive, sequences and assessment private under #4. |
| [Archaeal S8](S8_EXAMPLE.md) | Credit the [UniProt Consortium](https://www.uniprot.org/uniprotkb/P54041/entry) for P54041 release 2026_04 under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) per the [provider terms](https://www.uniprot.org/help/license). We compared canonical and modified protein residues and summarized coordinate coverage in [1I6U](https://www.rcsb.org/structure/1I6U) under [wwPDB CC0 terms](https://www.wwpdb.org/about/usage-policies). Credit [Tishchenko et al.](https://pubmed.ncbi.nlm.nih.gov/11478863/) for the experiment and H21 interaction. Keep sources, headers, sequences and assessment private under #4. |
| [Bacterial L25](L25_EXAMPLE.md) and [partner comparison](PARTNER_SERIES.md) | Credit the [UniProt Consortium](https://www.uniprot.org/uniprotkb/P68919/entry) for P68919 release 2026_04 under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) per the [provider terms](https://www.uniprot.org/help/license). We compared protein sequences and summarized both RNA strands and their coordinate coverage in [1DFU](https://www.rcsb.org/structure/1DFU) under [wwPDB CC0 terms](https://www.wwpdb.org/about/usage-policies). Credit [Lu and Steitz](https://pmc.ncbi.nlm.nih.gov/articles/PMC15747/) for loop E binding, duplex length and unpaired ends. The article has separate reuse terms. Keep the Results extract, source files, headers, sequences and assessment private under #4. |
| [AAUAAA recognition](AAUAAA_EXAMPLE.md) | Credit the UniProt Consortium for [Q10570](https://www.uniprot.org/uniprotkb/Q10570/entry), [Q9C0J8](https://www.uniprot.org/uniprotkb/Q9C0J8/entry), [O95639 and O95639-2](https://www.uniprot.org/uniprotkb/O95639/entry), release 2026_04 under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) per the [provider terms](https://www.uniprot.org/help/license). We compared segments and summarized coverage and motif positions using [6DNH](https://www.rcsb.org/structure/6DNH) and [8E3I](https://www.rcsb.org/structure/8E3I) under [wwPDB CC0 terms](https://www.wwpdb.org/about/usage-policies). Credit [Sun and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC5816196/) for roles, the Figure 4A interpretation and the CPSF30 assignment in Results and Methods, and the [variant study](https://pubmed.ncbi.nlm.nih.gov/36130077/) for binding. Article reuse requires separate review. Keep the sources, headers, both extracts, sequences and assessments private under #4. |
| [AUUAAA recognition](AUUAAA_EXAMPLE.md) | Credit [Gutierrez et al.](https://doi.org/10.1261/rna.079322.122) for binding, component roles, isoform and density evidence. The [Europe PMC full text](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC9745836/fullTextXML) states [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) after the first 12 months. We compared [8E3I](https://www.rcsb.org/structure/8E3I) under [wwPDB CC0 terms](https://www.wwpdb.org/about/usage-policies) with the same UniProt Consortium entries credited above (release 2026_04, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)). Keep article text, headers, sequences, files and assessments private under #4. |
| [CFIm25 and UGUA](CFIM25_EXAMPLE.md) | Credit [Yang et al.](https://doi.org/10.1073/pnas.1000848107) for the structural interpretation. Article redistribution remains unverified. We compared [3MDI](https://www.rcsb.org/structure/3MDI) and [3MDG](https://www.rcsb.org/structure/3MDG) under [wwPDB CC0 terms](https://www.wwpdb.org/about/usage-policies) with the UniProt Consortium's [O43809](https://www.uniprot.org/uniprotkb/O43809/entry), release 2026_04 ([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)). Keep source files, headers, sequences and assessment private under #4. Catalog publication remains on hold. |
| [Archive candidate screen](PARTNER_PRIORITIES.md) | We screened three [wwPDB](https://www.wwpdb.org/about/usage-policies) CC0 1.0 archive files for motifs and reference intervals. Credit the primary studies for [6DNH](https://pubmed.ncbi.nlm.nih.gov/29208711/), [8E3I](https://pubmed.ncbi.nlm.nih.gov/36130077/) and [3MDI](https://pubmed.ncbi.nlm.nih.gov/20479262/). The comparisons use deposited strings. UniProtKB links identify candidate references only. Article reuse requires separate review. Keep the original files and sequences private under #4. |
| [Puf4 archive comparison](PUF4_ARCHIVE.md) | Credit the [wwPDB](https://www.wwpdb.org/about/usage-policies) for the [PDBj snapshots](https://snapshots.pdbj.org/) under CC0. We compared selected coordinate, numbering and sequence fields. Credit [Miller et al.](https://www.nature.com/articles/nsmb.1390) for Supplementary Figures 1–6. We summarized the scope of the evidence. Redistribution rights for the supplement remain unverified. Keep the PDF, renderings, archive copies and assessment private under #4. |
| [UniProtKB protein partner](UNIPROT_EXAMPLE.md) | Credit the [UniProt Consortium](https://www.uniprot.org/api-documentation/) for Q9NWB1 release 2026_04 under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We selected the 2ERR annotation, compared one segment and calculated sequence checksums. Cite [2ERR](https://doi.org/10.2210/pdb2ERR/pdb) under [wwPDB terms](https://www.wwpdb.org/about/usage-policies) and [Auweter et al.](https://doi.org/10.1038/sj.emboj.7600918) for the experiment. Keep the PubMed abstract, source files and assessment private. |
| [2QWY family check](SAM_II_FAMILY.md) | Credit the [BGSU RNA group](https://rna.bgsu.edu/rna3dhub/) for [RNA 3D Hub mappings](https://rna.bgsu.edu/data/alignments/rfam/) under the database [CC BY 4.0 notice](https://creativecommons.org/licenses/by/4.0/). We counted rows by provider on 2026-12-29. Keep the unversioned download private and confirm coverage before redistribution. Credit Rfam 15.0 and 15.2 (CC0), [Ontiveros-Palacios et al.](https://doi.org/10.1093/nar/gkae1023) for the method and [2QWY](https://doi.org/10.2210/pdb2QWY/pdb) for chain numbering. Apply the RNA3DB restrictions below. |
| [RNAcompete insert](RNACOMPETE_PROTEIN.md) | Credit [Ray et al.](https://doi.org/10.1038/nature12311) for the [workbook](https://hugheslab.ccbr.utoronto.ca/supplementary-data/RNAcompete_eukarya/) and the UniProt Consortium for Q9NWB1 under the terms above. We compared one reported insert with the displayed reference and checked alternative product annotations. Workbook redistribution rights remain unverified as of 2026-12-29 UTC. Keep the workbook, sequences and assessment private along with the ATtRACT files below. |
| [ATtRACT](ATTRACT.md) | Credit [Giudice et al.](https://doi.org/10.1093/database/baw035) for the catalogue and [Ray et al.](https://doi.org/10.1038/nature12311) for RNAcompete. The catalogue article carries [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We could not verify redistribution terms for the [archive](https://attract.cnic.es/download) in its README or the [documentation](https://attract.cnic.es/documentation) on 2026-12-28 UTC. We also checked the [authors' report](https://hugheslab.ccbr.utoronto.ca/supplementary-data/RNAcompete_eukarya/Experiment_reports/RNCMPT00168/RNCMPT00168_report.html) and [supplements](https://hugheslab.ccbr.utoronto.ca/supplementary-data/RNAcompete_eukarya/) that day. Redistribution rights for the report remain unknown. Keep the archive, report and assessment private. |
| [oRNAment V1](ORNAMENT.md) | Credit [Benoit Bouvrette et al.](https://doi.org/10.1093/nar/gkz986) for oRNAment. The article carries [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). The [tutorial graphic](https://rnabiology.ircm.qc.ca/oRNAment/tutorial/) and [bulk files](https://rnabiology.ircm.qc.ca/oRNAment/downloads/) have separate, unverified redistribution terms as of 2026-12-28 UTC. Credit the [GENCODE project](https://www.gencodegenes.org/pages/data_access) for open-access release 31 and the [UCSC Genome Browser](https://genome.ucsc.edu/license/) for the interval query. Keep the graphic, transcriptions, JSON and assessments private. The [full overview check](ORNAMENT_ORIGINS.md) uses the same V1 figure and credits GENCODE and UCSC for the additional release 31 GAPDH reference. No live V1 result was acquired. |
| [MirGeneDB 3.0](MIRGENEDB.md) | Credit Clarke, Høye et al. for [MirGeneDB 3.0](https://doi.org/10.1093/nar/gkae1094) and [miRBase](https://www.mirbase.org/) for accession lookups. The 3.0 article carries [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). The [2.1 data availability statement](https://academic.oup.com/nar/article/50/D1/D204/6439665) identifies CC0 for the database at that time. On 2026-12-28 UTC we could not verify an explicit grant covering these [3.0 downloads](https://mirgenedb.org/download). Keep both GFF files and the assessment private. For the [P1 follow-up](MIR1_5P.md), credit [Kozomara et al.](https://doi.org/10.1093/nar/gky1141) for miRBase 22 and [Doran, Fan et al.](https://doi.org/10.1093/nar/gkag1249) for 23.1. The [22 licence](https://www.mirbase.org/download_version_files/22/LICENSE) and [current licence](https://www.mirbase.org/download/CURRENT/LICENSE/) both describe miRBase data as public domain, checked 2026-12-29 UTC when [CURRENT was 23.1](https://www.mirbase.org/download/CURRENT/README/). This covers miRBase data only. Keep the raw files and assessment private. Describe the boundary difference qualitatively in the guide. |
| [bpRNA-1m 1.0](BPRNA.md) | Credit [Danaee et al.](https://doi.org/10.1093/nar/gky285) for the annotation. The article carries [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). On 2026-12-29 UTC we could not verify a redistribution grant for the data in the [download description](https://bprna.cgrb.oregonstate.edu/download.php) or the [authors' database README](https://github.com/hendrixlab/bpRNA/blob/e775a612b72894b912b8cfa7c8ab191d86922b44/bpRNA_1m/bpRNA_1m_README). The download page returned HTTP 503. We checked its indexed text through OpenAI web search on that date. Assess the parser separately. Credit [RCSB PDB](https://www.rcsb.org/pages/usage-policy) for the CC0 archive fields of [1AM0](https://doi.org/10.2210/pdb1AM0/pdb) and [Jiang et al.](https://doi.org/10.1038/382183a0) for the primary study. The [length comparison](BPRNA_LENGTH.md) also uses the 2017-01-01 wwPDB archive under CC0. The [citation review](BPRNA_CITATION.md) adds the authors’ Perl loader and one table row. Redistribution terms for both remain unverified. Keep loader text, raw files, assessments and any alignment private. |
| [RNA3DB](RNA3DB.md) | Credit [Szikszai et al.](https://doi.org/10.1016/j.jmb.2024.168552) and cite [2026-01-05-full-release](https://github.com/marcellszi/rna3db/releases/tag/2026-01-05-full-release). The paper carries CC BY 4.0. The [MIT notice](https://github.com/marcellszi/rna3db/blob/2026-01-05-full-release/LICENSE) covers software and documentation. [wwPDB](https://www.wwpdb.org/about/usage-policies) and [Rfam](https://docs.rfam.org/en/latest/#license) provide upstream data under CC0. On 2026-12-29 UTC we could not verify an explicit redistribution grant for the generated JSON in the release, [README](https://github.com/marcellszi/rna3db/blob/2026-01-05-full-release/README.md) or archive. Keep the bundle and assessment private. Cite [1HR2](https://doi.org/10.2210/pdb1HR2/pdb) and [2R8S](https://doi.org/10.2210/pdb2R8S/pdb) for entry metadata. |
| [MODOMICS](MODOMICS.md) | Cite [Sordyl et al., 2025 update](https://doi.org/10.1093/nar/gkaf1284) as requested on the [download page](https://www.genesilico.pl/modomics/download). The [article](https://academic.oup.com/nar/article/54/D1/D219/8340980) carries CC BY 4.0 and describes free access for research. On 2026-12-29 UTC we could not verify permission to redistribute database rows in the article, [API documentation](https://modomics.genesilico.pl/modomics/api/) or download page. Database rights remain `UNKNOWN`. Keep both API responses, both detail pages and the assessment private. |
| [Pseudouridine in RNA](PSEUDOURIDINE.md) | Credit [Taoka et al. (2018)](https://doi.org/10.1093/nar/gky811), *Nucleic Acids Research* 46, 9289–9298, Oxford University Press. The [PMC6182160.1 article XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC6182160.1/PMC6182160.1.xml) identifies [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We summarized two Table 1 values and the authors’ uncertainty note and added our interpretation. Keep the article and PubMed cache private. The article license does not cover the separate MODOMICS responses. |
| [GENCODE human](GENCODE.md) | Credit [Mudge et al.](https://doi.org/10.1093/nar/gkae1078), the [GENCODE project](https://www.gencodegenes.org/pages/data_access) and the [UCSC REST API](https://doi.org/10.1093/nar/gkz1012). The UCSC GENCODE [V31](https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=wgEncodeGencodeV31) and [V50](https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=wgEncodeGencodeV50) track policies permit unrestricted use of GENCODE data, checked 2026-12-29 UTC. This decision covers the selected track data only. Apply [UCSC terms](https://genome.ucsc.edu/license/) and check separate rights for publications or third-party materials. Keep the raw responses and assessment private for this pilot. |
| [GENCODE polyA metadata](POLYA.md) | Credit [GENCODE](https://www.gencodegenes.org/pages/data_access) and [Mudge et al.](https://doi.org/10.1093/nar/gkae1078). The project provides open access to its data. Cite the [release 50 metadata and guide](https://www.gencodegenes.org/human/release_50.html) and the [UCSC V50 track](https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=wgEncodeGencodeV50) for the coordinate comparison. The UCSC policy permits unrestricted GENCODE data use. Keep the original files and assessment private. Check the README text and any primary publication separately before redistributing excerpts. |
| [PolyA primary evidence](POLYA_EVIDENCE.md) | Credit [Mulroney et al. (2022)](https://doi.org/10.1261/rna.078703.121), *RNA*, Cold Spring Harbor Laboratory Press for the RNA Society. The [PMC8906549.1 XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC8906549.1/PMC8906549.1.xml) identifies [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We paraphrased the Results and captions and added our assessment. Keep the XML and PubMed cache private. Check third-party material separately before reuse. |

On 2026-12-28 UTC the [NAKB catalogue](https://www.nakb.org/ndbmodule/bp-catalog/)
and its [credits](https://www.nakb.org/about.html) did not establish a
catalogue data license. The MIT notices for [Ribocentre](https://www.ribocentre.org/aboutwebsite.html)
and [Ribocentre-switch](https://riboswitch.ribocentre.org/aboutwebsite.html)
cover template code. Data reuse remains `UNKNOWN` for all three.
Use them for manual lookup only. Exclude their prose, tables, figures
and sequence downloads from imports and public outputs.

## Supplementary citations

The locked article validator stays in place. Only the following isolated
test uses the [locator-aware validator](https://github.com/realmarcin/linkml-reference-validator/commit/6b71e7f4b353b5b36000fda03da78b61734e3fc8).
It predates the installed article validator. Do not replace the project
dependency or enable `source_locator` in a trait.

1. Review [the synthetic catalog](../tests/data/synthetic-supplement.json)
   and [its generator](../scripts/adhoc/qualify_supplement.py). The all-zero
   parent is a fixture. No paper or publisher asset is represented.
2. Run `just qualify-supplement --preview-catalog` to inspect the generated
   catalog, then `just qualify-supplement`. The script compares it with
   the committed bytes before validation. A change needs independent
   review. Never refresh hashes merely to make a failure disappear.
3. The test counts header rows. Table 1, row 2, cell 2 must match. The
   header must fail even with a matching article. Missing cells, missing
   documents or extractions, a wrong version, merged cells and nested
   tables must fail. After editing and rehashing the projection, the test
   searches for the forged text itself. Replay from the original DOCX
   must reject it. Restoring the original bytes must pass.

**Before the first real locator**, retain the publisher asset and its
`docx-table-cells-v2` projection in the private library. Prepare a version 1
catalog beside them using contained relative paths. Bind the parent
PMID or DOI, publisher asset ID and immutable version to both SHA-256
digests. Record URL, retrieval time, media type, size, license, attribution
and extraction revision. A second reviewer must independently recover the
same files, replay the extraction and verify the exact selected cell and
claim. Record that review and pin the catalog digest separately in Git.
A revision needs a new version and review. Keep merged, nested, ambiguous
or unavailable cells blocked. Never substitute article text. A separate
adoption PR must enforce those pins in the record writer, validator and CI.

## Check a candidate revision

Start from a clean RNATraitsMech worktree on the exact commit to be
considered. Use a separate MechRegistry source checkout so its CLI can
locate the schema. Run the clone and checkout once.

```sh
git clone https://github.com/monarch-initiative/mechregistry.git .temp/mechregistry
git -C .temp/mechregistry checkout --detach e4b34c404f7c22e12f23ed10d6aa604e012f4109
just qualify-supplement
just check-release "$(git rev-parse HEAD)" .temp/mechregistry
```

The check requires clean, pinned revisions. It rejects symlinks at build
and documentation destinations before running `just qc`. Use a dedicated
worktree because QC replaces generated files. The check compares each
index name, link and detail page with its record and checks the Downloads
table against the local files in `build/export/`. Local preview badges
showing cached reference availability cause the release check to fail.
Use a clean worktree for release checks and retain caches in the review
checkout. The check compares ZIP members and
JSON with the original YAML, prints file digests, checks the registry
count and product URLs, and verifies the displayed license names, links
and SPDX identifiers. A product license override requires review.
The check validates a staged copy of the draft
entry with MechRegistry. Its counter reads the same local commit and
matches `*.yaml` against basenames anywhere under `data/traits/`.
It checks local products. Live URLs, registry-wide
cross-references and reuse rights need separate review.

For each proposed output, record the commit, reviewer, date, digest,
included sources, credit location and decision to publish or hold in
[issue #4](https://github.com/CultureBotAI/RNATraitsMech/issues/4). Check
the actual rendered pages for quotes, nested evidence and cache metadata.

### Citation-only Pages inspection

Before upload, `just docs-build` checks each HTML file and the decoded
search index ([#79](https://github.com/CultureBotAI/RNATraitsMech/issues/79)).
It compares nested evidence excerpts and full-text request notes and claims
with the rendered text, attributes and comments. The check also rejects
review badges, request blocks, record blockquotes and reference cache links.
Citation titles and the synthetic schema example remain public.

A clean checkout checks the records offline. A local build with cached
references also checks the Markdown article bodies under `references_cache/`.
The checker ignores markup, punctuation, whitespace and case. It looks for
40 consecutive letters or digits, or a complete shorter passage. It checks
individual spans separated by ellipses, cached paragraphs and review
instructions when they contain at least 16 letters or digits. A shorter
complete record excerpt must start and end at word boundaries. A match
wholly inside a credited title is allowed. The same words elsewhere
still receive the full check.

When an expression resembles an HTML tag, the same title can appear
complete in one reading and split in another. The checker credits a
passage across those readings only if it matches the same characters
at the same positions within a single complete title. It checks a
truncated title, another occurrence, each attribute, each comment and
each search field separately. If decoding or normalization makes the
positions uncertain, inspect the flagged text manually
([#304](https://github.com/CultureBotAI/RNATraitsMech/issues/304),
[#318](https://github.com/CultureBotAI/RNATraitsMech/issues/318)).

In search fields and decoded text, the checker also reads an unmatched
bare opening tag such as `<data>` as a possible word
([#282](https://github.com/CultureBotAI/RNATraitsMech/issues/282)).
It treats paired tags such as `<data>archive</data>` as formatting.
Common standalone tags in this site, including `<br>` and `<li>`,
stay markup. Inspect those names manually when they occur as words.
Other names such as `<base>` keep their literal reading in search and
decoded text, even if HTML allows them to stand alone.

Comparisons such as `0<p and q>1` and `0<i <= j>0` can look like opening
tags. The checker keeps that text without consuming the enclosing
element's closing tag. A comparison in a quoted attribute remains
part of the attribute and is checked separately
([#294](https://github.com/CultureBotAI/RNATraitsMech/issues/294)).

The checker also recognizes `0<i == j>0` and `0<i != j>0` when the
operator stands alone before one unquoted operand
([#298](https://github.com/CultureBotAI/RNATraitsMech/issues/298)).
A fragment such as `<i !=x>` can also be an element with an attribute
named `!`. For both operators the checker looks across inline formatting
for a complete number or an adjacent single-letter variable. A digit
in an identifier such as `U2` does not count as a separate number.
The check stops at a paragraph boundary even after decoding.
If a word such as “See” follows the apparent operator tag, the checker
also tests the reading in which the tag is a wrapper. A number or a
single letter after the tag still favors a comparison. Review ambiguous
cases, more complex expressions, nesting and mixed encodings manually.

When nested elements with attributes surround bare tags of the
same name, the checker retains those possible words until all the
surrounding elements close.

Shorter fragments, uncached passages, paraphrases and material in images
still need human inspection under
[#65](https://github.com/CultureBotAI/RNATraitsMech/issues/65).
Run `just test -q tests/test_pages_content.py tests/test_public_pages.py`
to exercise these boundaries with synthetic material.

Keep bundles containing unresolved text on hold. Review scientific status
separately under [#3](https://github.com/CultureBotAI/RNATraitsMech/issues/3).
Repeat the checks at the final release SHA after any change or merge.
