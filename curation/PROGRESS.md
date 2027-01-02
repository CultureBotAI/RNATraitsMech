# Source integration progress

Use the [ranked queue](source_queue.tsv) to choose the next source and
[tracker #36](https://github.com/CultureBotAI/RNATraitsMech/issues/36)
to follow work across pull requests. The [source survey](../research/rna-trait-sources-round1.md)
explains the priorities. Update the log below at each checkpoint. Keep
earlier results when a source changes.

**Next steps** — Review the [seven proposed definitions](#questions-for-the-curator)
under [#3](https://github.com/CultureBotAI/RNATraitsMech/issues/3).
[Thirteen primary studies](PARTNER_SERIES.md) support thirteen private observations
across thirteen protein references. The panel includes nine human proteins,
[yeast Puf4](PUF4_EXAMPLE.md), the archaeal proteins [L7Ae](L7AE_EXAMPLE.md)
and [S8](S8_EXAMPLE.md), and [bacterial L25](L25_EXAMPLE.md).
[6DNH](AAUAAA_EXAMPLE.md) links AAUAAA to two recognizers and one scaffold.
[8E3I](AUUAAA_EXAMPLE.md) binds a variant. Each paper independently
identifies CPSF30 isoform 2. [3MDI and 3MDG](CFIM25_EXAMPLE.md) show how
the same protein recognizes UGUA in two crystal environments.
In the [2009-01-05 and 2012-01-02 snapshots](PUF4_ARCHIVE.md) the
last modeled author chain B residue is B884, as in 3BX2 revision 1.2.
The paper reports B885. Revisit the discrepancy and the complete
molecules when new primary evidence becomes available.
Revisit the [RNAcentral type
decision](https://github.com/CultureBotAI/RNATraitsMech/issues/252) when the release inputs or a decision trace are available.

**RMDB follow-up** — Keep [#87](https://github.com/CultureBotAI/RNATraitsMech/issues/87) open. Compare the [two preprint versions](RMDB_ATTRIBUTION.md#check-the-panel-labels) when available. Require a dated accession and revision or a correction that explains the duplicate label before changing attribution.

Keep the [2QWY family assignment](SAM_II_FAMILY.md) open under [#101](https://github.com/CultureBotAI/RNATraitsMech/issues/101).
Keep [isoform-specific cleavage](POLYA_EVIDENCE.md) unresolved for ENST00000484859.1.
Keep the [bpRNA length discrepancy](BPRNA_LENGTH.md) open under [#123](https://github.com/CultureBotAI/RNATraitsMech/issues/123) and withhold position mappings.
Keep [bpRNA citation fields](BPRNA_CITATION.md) unresolved under [#124](https://github.com/CultureBotAI/RNATraitsMech/issues/124).
Keep [oRNAment V1 site mapping](ORNAMENT_ORIGINS.md) on hold under [#112](https://github.com/CultureBotAI/RNATraitsMech/issues/112).
Keep pilot results private under the [release review](https://github.com/CultureBotAI/RNATraitsMech/issues/4).
Review the proposed UNCG class before adding more Rfam motifs.

## Questions for the curator

These are proposed membership rules. Check each against the linked record
and decide whether the observations support that scope. Sequence patterns
use the usual 5′ to 3′ reading order. A repeated quotation from the same
article supplies one study, even when it supports multiple fields.

| Record | Decision and evidence to inspect |
|---|---|
| [RNA tetraloop](../data/traits/rna_tetraloop.yaml) | Count all four positions inside the closing pair? [Figures 1A and 1C](https://pmc.ncbi.nlm.nih.gov/articles/PMC5311481/#DASCENZORNA059097F1) illustrate why internal contacts matter for the distinction from SO:0001008. |
| [GNRA](../data/traits/gnra_tetraloop.yaml) | Do the four loop positions and the GNRA pattern suffice when the observed turn varies? Compare the base choices in PMID:12592009 with the structural survey in PMID:28673616. |
| [UNCG](../data/traits/uncg_tetraloop.yaml) | Should sequence in the loop suffice without a Z-turn observation? The [Rfam 15.2 table and hashes](RFAM_MOTIFS.md) document discovery of RM00029. The model supplies no evidence for a particular fold. |
| [RNA Z-turn](../data/traits/rna_z_turn.yaml) | Include turns embedded in longer hairpins? Check [Figure 3B](https://pmc.ncbi.nlm.nih.gov/articles/PMC5311481/#DASCENZORNA059097F3) and the open structural descriptor question. |
| [AAUAAA](../data/traits/aauaaa_hexamer.yaml) | Keep an exact sequence criterion? The cited observations concern mRNAs. Establishing a processing role would require separate evidence. |
| [RNase P](../data/traits/rna_catalyzed_ribonuclease_p_activity.yaml) | Require both RNA-alone catalysis and correct cleavage? Read the [assay limits](GO_ACTIVITY.md) alongside PMID:12756331. |
| [Invariant SSU rRNA nucleotide](../data/traits/invariant_small_subunit_rrna_nucleotide.yaml) | Is complete identity in a specified comparison the right scope? A new alignment needs its own assessment. |

[Issue #336](https://github.com/CultureBotAI/RNATraitsMech/issues/336) tracks evidence categories,
discovery provenance and mapping choices. Keep biological acceptance separate
from the [release decision](SOURCE_RIGHTS.md).

## Priorities in queue order

| Rank | Sources | Current use or next check |
|---|---|---|
| 1–2 | PubMed, Sequence Ontology (SO) | [Tetraloop criteria](RFAM_MOTIFS.md#tetraloop-criteria) distinguish sequence, fold and the hydrogen-bonding restriction in SO:0001008. |
| 3 | Rfam motifs | [Manual lookup](RFAM_MOTIFS.md) for candidate classes. One proposal awaits human review. |
| 4–5 | RNA 3D Motif Atlas, wwPDB archive | [One loop cross-check](ATLAS_2R8S.md) maps all six units between the two numbering systems. Count the observation once. |
| 6–7 | Rfam families and clans, RNAcentral | The [private occurrence](FAMILY_OCCURRENCE.md) retains separate evidence for the 299-base RNAcentral sequence and 288-base Rfam hit. The [type field](SRPDB_TYPE.md) applies to the sequence and taxon across four links. |
| 8 | Gene Ontology | [Ribonuclease P](GO_ACTIVITY.md) qualifies a descriptor using separate evidence for RNA catalysis and cleavage position. |
| 9 | RNA Mapping Database | [One RMDB profile](RMDB_MEASUREMENT.md) pairs four measurements with their reported errors. The [C72 comparison](RMDB_ATTRIBUTION.md) leaves the publication sample unresolved. Keep 2R8S separate. |
| 10–12 | NAKB RNA Basepair Catalog, Ribocentre, Ribocentre-switch | [Three manual lookups](CATALOGUE_SOURCES.md) check one base pair, reuse one RNase P study and separate a ligand-bound structure from the [unresolved SAM-II assignment](SAM_II_FAMILY.md). |
| 13 | ATtRACT | [RBFOX1](ATTRACT.md) has four rows for one matrix and one primary study. The [protein match](RNACOMPETE_PROTEIN.md) supports a manual preference lookup. Transcript binding remains unresolved. |
| 14 | oRNAment | [The V1 overview](ORNAMENT_ORIGINS.md) has nine visible rows on two minus-strand isoforms. Both coordinate interpretations fit. Manual lookup only. |
| 15 | MirGeneDB | [MIR-1 comparison](MIRGENEDB.md) finds two precursors per mature 3p accession in each of two species. The [human P1 5p intervals](MIR1_5P.md) differ at the 3′ end. Manual discovery only. |
| 16 | bpRNA-1m | [One annotation](BPRNA.md) traces to PDB 1AM0. Count the study once. The [January 2017 wwPDB snapshot](BPRNA_LENGTH.md) lists 40 polymer residues. Withhold positions and [automated attribution](BPRNA_CITATION.md). |
| 17 | RNA3DB | [One cluster](RNA3DB.md) has three chains, two PDB entries and two primary references. Use membership to check repeated evidence. |
| 18 | MODOMICS | [Pseudouridine lookup](MODOMICS.md) distinguishes two chemical forms with the same abbreviation. The [primary evidence review](PSEUDOURIDINE.md) distinguishes a residue in RNA from either free chemical form. |
| 19 | GENCODE human | [TSPAN6 transcript models](GENCODE.md) show a 1,562-base increase for one isoform and unchanged exon intervals for the other. The [chr1 example](POLYA.md) checks a provider-listed feature overlap. The [chromosome 19 *ADGRE1* study](POLYA_EVIDENCE.md) leaves cleavage of the chromosome 1 transcript ENST00000484859.1 unresolved. |
| 20 | UniProtKB | [Thirteen private examples](PARTNER_SERIES.md). [Partner priorities](PARTNER_PRIORITIES.md). [2ERR](PARTNER_EXAMPLE.md) matches Q9NWB1 positions 109–196 and excludes [RNAcompete](RNACOMPETE_PROTEIN.md) as evidence for the pair. [1CVJ](PABPC1_EXAMPLE.md) matches P11940 positions 1–190. Both references use sequence version 2. [1URN](U1A_EXAMPLE.md) differs at two positions from P09012 residues 2–98, sequence version 3. [1EC6](NOVA2_EXAMPLE.md) matches Q9UNW9 positions 406–491, sequence version 1, after excluding one cloning artifact. [1M8Y](PUM1_EXAMPLE.md) matches all 349 residues of Q14671 positions 828–1176, sequence version 3. [3Q0N](PUM1_ERK2_EXAMPLE.md) uses the same protein segment with a different RNA and reuses 1M8Y as a search model. [3BX2](PUF4_EXAMPLE.md) matches all 335 deposited residues of yeast P25339 positions 554–888, sequence version 2. [1RLG](L7AE_EXAMPLE.md) matches all 119 residues of O29494, sequence version 1, with three modified sites in the RNA. [1I6U](S8_EXAMPLE.md) matches P54041 sequence version 1 after accounting for selenomethionine at two positions. [1DFU](L25_EXAMPLE.md) matches P68919 sequence version 1 across 1–94 and preserves both RNA strands. [6DNH](AAUAAA_EXAMPLE.md) matches Q10570, Q9C0J8 and O95639-2 and separates binding from exact motif membership. [8E3I](AUUAAA_EXAMPLE.md) matches the same references. Both papers independently identify CPSF30 isoform 2. [CFIm25](CFIM25_EXAMPLE.md) adds 3MDI and 3MDG with both copies aligned to O43809. Other assay isoforms and native transcripts remain unresolved in the pilot. |
| 21 | RNA Ontology | Retired from selection. Retain inactive identifiers for historical lookup only. |

## Integration log

| Date (UTC) | Work | Result | Still open |
|---|---|---|---|
| 2026-12-26 | [Rfam 15.2 pilot #38](https://github.com/CultureBotAI/RNATraitsMech/issues/38) · [PR #39](https://github.com/CultureBotAI/RNATraitsMech/pull/39) | Checked two of 34 motif accessions. Kept the existing [GNRA](../data/traits/gnra_tetraloop.yaml) UUID and proposed [UNCG](../data/traits/uncg_tetraloop.yaml). [Procedure and checks](RFAM_MOTIFS.md) | [Human review of class boundaries](https://github.com/CultureBotAI/RNATraitsMech/issues/3). The other 32 models remain outside this pilot. |
| 2026-12-26 | [Atlas HL 4.17 and 2R8S revision 1.3 #42](https://github.com/CultureBotAI/RNATraitsMech/issues/42) | [Verified six positions](ATLAS_2R8S.md) and one GNRA match. A repeat write left one private observation unchanged. Rejected the RMDB name-only join. | Review the representation in [#2](https://github.com/CultureBotAI/RNATraitsMech/issues/2) before extending it beyond this loop. |
| 2026-12-27 | [Rfam 15.2 and RNAcentral 28.0 #51](https://github.com/CultureBotAI/RNATraitsMech/issues/51) | [Checked the boundaries](RFAM_RNACENTRAL.md) against ENA X01037.1. The interval covers RNAcentral positions 1–288. Repeating the lookup kept one private comparison. | [Trace the RNA type field](https://github.com/CultureBotAI/RNATraitsMech/issues/62). Family membership provides no activity evidence. |
| 2026-12-27 | [GO release 2026-08-05 #63](https://github.com/CultureBotAI/RNATraitsMech/issues/63) | [Verified GO:0004526](GO_ACTIVITY.md) under GO:0003674. PMID:6197186 supports conditional RNA catalysis and rules out M1 alone for the 4.5S precursor. PMID:15817565 reports canonical and alternative cuts on pGln. Repeating the check preserved one private assessment. | [Class review](https://github.com/CultureBotAI/RNATraitsMech/issues/3) remains open. Keep [RMDB measurements](https://github.com/CultureBotAI/RNATraitsMech/issues/80) separate. |
| 2026-12-27 | [RMDB entry version 2 #80](https://github.com/CultureBotAI/RNATraitsMech/issues/80) | [Verified TRP4P6_R1J_0000](RMDB_MEASUREMENT.md) against the release digest. RDAT 0.34 positions 150–153 map to construct positions 79–82. The GGAA loop differs from GAAA in 2R8S. Two runs preserved a single private result. | [Resolve the conflicting description in PMID:29806027](https://github.com/CultureBotAI/RNATraitsMech/issues/87) before attributing this measurement to a publication sample. |
| 2026-12-28 | [RMDB attribution #87](https://github.com/CultureBotAI/RNATraitsMech/issues/87) | [Compared R1J v2 and C72 v1](RMDB_ATTRIBUTION.md) from [mirror revision 0a267ed](https://github.com/DasLab/rmdb.github.io/tree/0a267edb82a30119a0af3b3dfc8fcbf6dbf07357). `just verify-rmdb-attribution` found 22 differences across 240 bases, including label 151. All 45 focused tests passed. | Keep the deposits separate. Reassess attribution if a correction or primary sample record explains the two rows. |
| 2026-12-28 | [NAKB, Ribocentre and Ribocentre-switch #100](https://github.com/CultureBotAI/RNATraitsMech/issues/100) | [Manual lookups and offline checks](CATALOGUE_SOURCES.md) used 2R8S 1.3, PMID:6197186, Rfam 15.2 and 2QWY 1.2. The G–C flanks support cWW. Count the RNase P study once. Repeating the run preserved one private assessment. All 82 focused tests passed. | Keep the three catalogues limited to manual lookup. Resolve [the missing chain mapping](https://github.com/CultureBotAI/RNATraitsMech/issues/101) before linking 2QWY to RF00521. |
| 2026-12-28 | [ATtRACT #106](https://github.com/CultureBotAI/RNATraitsMech/issues/106) | [Checked two unversioned snapshots by digest](ATTRACT.md). M159_0.6 cites PMID:23846655. The authors identify human RBFOX1 in RNCMPT00168. A repeat run preserved one private assessment. All 55 focused tests passed after [PR #107](https://github.com/CultureBotAI/RNATraitsMech/pull/107) review. | Reuse terms remain unknown. Require independent evidence for any transcript binding claim. Check oRNAment next. |
| 2026-12-28 | [oRNAment #111](https://github.com/CultureBotAI/RNATraitsMech/issues/111) | [V1 with Ensembl 97 and GENCODE 31](ORNAMENT.md) matched two TSPAN6 transcript IDs. A new UCSC response preserved the annotation digest and both origin pairs. All 60 focused tests passed after [PR #113](https://github.com/CultureBotAI/RNATraitsMech/pull/113) review. | Verify [coordinate origins](https://github.com/CultureBotAI/RNATraitsMech/issues/112) before mapping. Check V2 separately. |
| 2026-12-28 | [MirGeneDB #117](https://github.com/CultureBotAI/RNATraitsMech/issues/117) | [Checked 3.0 on hg38 and mm10](MIRGENEDB.md). Four precursor aliases map to two mature 3p accessions. One 5p star lacks a MirGeneDB alias. The private summary stayed unchanged on repeat. All 51 focused tests passed after [PR #119](https://github.com/CultureBotAI/RNATraitsMech/pull/119) review. | Review [the human P1 5p discrepancy](https://github.com/CultureBotAI/RNATraitsMech/issues/118) and confirm 3.0 redistribution terms before wider use. |
| 2026-12-29 | [bpRNA-1m #122](https://github.com/CultureBotAI/RNATraitsMech/issues/122) | [The archived row](BPRNA.md) links to 1AM0. RCSB revision 1.4 identifies PMID 8700212. A repeat run preserved one private assessment. All 49 focused tests passed after [PR #125](https://github.com/CultureBotAI/RNATraitsMech/pull/125) review. | Resolve [41 versus 40](https://github.com/CultureBotAI/RNATraitsMech/issues/123) and [publication fields](https://github.com/CultureBotAI/RNATraitsMech/issues/124) before mapping or automating attribution. |
| 2026-12-29 | [RNA3DB #135](https://github.com/CultureBotAI/RNATraitsMech/issues/135) | [2026-01-05-full-release](RNA3DB.md) used Rfam 15.0. Three chain identifiers in one cluster traced to 1HR2 and 2R8S, both revision 1.3. All 53 focused tests passed after [PR #136](https://github.com/CultureBotAI/RNATraitsMech/pull/136) review. Repetition preserved one private assessment. | Review experimental independence per claim. Keep the generated files private pending clarification of redistribution terms. |
| 2026-12-29 | [MODOMICS #140](https://github.com/CultureBotAI/RNATraitsMech/issues/140) | [API names and curator review of two detail pages](MODOMICS.md) distinguish nucleoside 118 from nucleotide 185. Release unknown. All 26 focused tests passed after [PR #142](https://github.com/CultureBotAI/RNATraitsMech/pull/142) review. Repetition preserved one private assessment. | Decide [class eligibility](https://github.com/CultureBotAI/RNATraitsMech/issues/141) before extending the schema. Keep site and enzyme evidence separate. |
| 2026-12-29 | [GENCODE #147](https://github.com/CultureBotAI/RNATraitsMech/issues/147) | [Releases 31 and 50](GENCODE.md) differ at one 3′ exon boundary among the two selected models. The release 50 PolyA track returned zero rows in the chrX window and all three expected chr1 controls. All 52 focused tests passed after the [duplicate fix](https://github.com/CultureBotAI/RNATraitsMech/issues/149) and [PR #150](https://github.com/CultureBotAI/RNATraitsMech/pull/150) review. Repetition preserved one private assessment. | Keep [feature attribution](https://github.com/CultureBotAI/RNATraitsMech/issues/148) and the [oRNAment origin](https://github.com/CultureBotAI/RNATraitsMech/issues/112) unresolved. |
| 2026-12-29 | [PolyA #148](https://github.com/CultureBotAI/RNATraitsMech/issues/148) | [GENCODE 50](POLYA.md) reports a site and signal overlapping ENST00000484859.1. Both projections agree. All 33 focused tests and 52 earlier GENCODE tests passed after [PR #155](https://github.com/CultureBotAI/RNATraitsMech/pull/155) review. A second save preserved the assessment. | Keep [isoform-specific cleavage](https://github.com/CultureBotAI/RNATraitsMech/issues/154) unresolved. |
| 2026-12-29 | [Primary evidence #154](https://github.com/CultureBotAI/RNATraitsMech/issues/154) | [Mulroney et al. (2022, PMC8906549.1)](POLYA_EVIDENCE.md) report a candidate *ADGRE1* isoform in GM12878 cells. The study selected reads near annotated sites. Both source files matched the local library copies. | Keep exact cleavage unresolved. The chromosome 19 example provides no evidence for the chromosome 1 transcript. |
| 2026-12-29 | [Modification criteria #141](https://github.com/CultureBotAI/RNATraitsMech/issues/141) | [Taoka et al. (2018, PMC6182160.1)](PSEUDOURIDINE.md) report site-specific percentages for Ψ in human 5.8S rRNA. Both source files matched the library copies. The MODOMICS assessment reproduced byte for byte. | The curator endorsed keeping pseudouridine as an external chemical reference. Keep versioned sites under [#2](https://github.com/CultureBotAI/RNATraitsMech/issues/2) and class review under [#3](https://github.com/CultureBotAI/RNATraitsMech/issues/3). |
| 2026-12-29 | [bpRNA length #123](https://github.com/CultureBotAI/RNATraitsMech/issues/123) | [Compared three pinned inputs](BPRNA_LENGTH.md). The archived field contains 41 symbols. The January 2017 wwPDB snapshot and RCSB 1.4 both give 40 polymer residues. The original assessment stayed byte-identical. All 77 focused tests passed. | Require documented correspondence for the June input or a provider correction. Review [citation fields](https://github.com/CultureBotAI/RNATraitsMech/issues/124) separately. |
| 2026-12-29 | [bpRNA citations #124](https://github.com/CultureBotAI/RNATraitsMech/issues/124) | [Compared the bpRNA-1m 1.0 Perl package with the SQL row](BPRNA_CITATION.md). Both put the number in the Central field. The indexed labels differ. The packaged loader has inconsistent argument counts. All 101 focused tests passed. | Use the RCSB primary citation. Require a documented display binding or a provider correction before automating attribution. |
| 2026-12-29 | [MIR-1 #118](https://github.com/CultureBotAI/RNATraitsMech/issues/118) | [Human 5p comparison](MIR1_5P.md) found the candidate under this hairpin in miRBase 23.1 only among the two miRBase releases checked. Its 3′ end differs from the MirGeneDB 3.0 star. All 108 focused tests passed after [PR #185](https://github.com/CultureBotAI/RNATraitsMech/pull/185) review. Repetition preserved both private assessments. | Leave the star alias empty. Recheck on a revised boundary or a versioned cross-reference. |
| 2026-12-29 | [oRNAment #112](https://github.com/CultureBotAI/RNATraitsMech/issues/112) | [All nine V1 display rows](ORNAMENT_ORIGINS.md) cover eight distinct intervals. Both origin pairs fit. GENCODE 31 confirmed a plus-strand reference, but the V1 search returned HTTP 403. All 101 focused tests passed after [PR #195](https://github.com/CultureBotAI/RNATraitsMech/pull/195) review. Both assessments stayed unchanged on repeat. | Keep #112 open pending a field definition or a matching V1 control. |
| 2026-12-29 | [2QWY family #101](https://github.com/CultureBotAI/RNATraitsMech/issues/101) | [Rfam 15.0 and 15.2 and RNA 3D Hub](SAM_II_FAMILY.md) had no row for either target. The RNA3DB 2026-01-05 cluster groups three chains. Verified 156 positions against 2QWY 1.2. All 164 focused tests passed after [PR #202](https://github.com/CultureBotAI/RNATraitsMech/pull/202) review. Repetition preserved all three assessments. | Keep #101 open pending an explicit, versioned chain interval. Count the primary study once. |
| 2026-12-29 | [RMDB #87](https://github.com/CultureBotAI/RNATraitsMech/issues/87) | [Published Figure 3C](RMDB_ATTRIBUTION.md#check-the-panel-labels) distinguishes receptor labels without identifying deposit revisions. Replayed the original comparison. Both preprint PDF requests returned HTTP 429. | Keep the publication attribution open. |
| 2026-12-29 | [UniProtKB #213](https://github.com/CultureBotAI/RNATraitsMech/issues/213) | [UniProtKB 2026_04 and 2ERR 1.4](UNIPROT_EXAMPLE.md) connect the synthetic RNA to Q9NWB1 positions 109–196. All 183 focused tests passed after [PR #215](https://github.com/CultureBotAI/RNATraitsMech/pull/215) review. Repetition preserved the same file. | Verify the protein tested in RNAcompete under #214. |
| 2026-12-29 | [RNAcompete #214](https://github.com/CultureBotAI/RNATraitsMech/issues/214) | [Ray workbook and UniProtKB 2026_04](RNACOMPETE_PROTEIN.md). RNCMPT00168 matches Q9NWB1 positions 69–237, sequence version 2. All 165 focused tests passed after [PR #227](https://github.com/CultureBotAI/RNATraitsMech/pull/227) review. A repeat preserved the private assessment. | Check a private example under #226 without assigning a transcript or isoform. |
| 2026-12-29 | [RNA partner #226](https://github.com/CultureBotAI/RNATraitsMech/issues/226) | [One private observation](PARTNER_EXAMPLE.md) passed against 2ERR revision 1.4 and UniProtKB 2026_04. RNCMPT00168 passed its study checks and failed the pair test as expected. All 218 focused tests passed after [PR #234](https://github.com/CultureBotAI/RNATraitsMech/pull/234) review. A repeat preserved all 2,970 bytes. | Keep family assignment and natural occurrences separate under #2. |
| 2026-12-30 | [Family occurrence #2](https://github.com/CultureBotAI/RNATraitsMech/issues/2) | [RNAcentral 28.0 and Rfam 15.2](FAMILY_OCCURRENCE.md) map to different extents on ENA X01037.1. All 420 focused tests passed after [PR #241](https://github.com/CultureBotAI/RNATraitsMech/pull/241) review. Verification and a repeat preserved one private 2,272-byte occurrence. | Trace the RNA type under #62. Keep release review open under #4. |
| 2026-12-30 | [SRPDB type #62](https://github.com/CultureBotAI/RNATraitsMech/issues/62) | [Release 28.0](SRPDB_TYPE.md) repeats one type across SRPDB, HGNC, CircAtlas and CIRCpedia links. All 399 focused tests passed after [PR #253](https://github.com/CultureBotAI/RNATraitsMech/pull/253) review. Two runs produced identical reports and the previous occurrence stayed unchanged. | Trace the deciding inputs under [#252](https://github.com/CultureBotAI/RNATraitsMech/issues/252). Keep topology unresolved. |
| 2026-12-30 | [Tetraloop evidence #84](https://github.com/CultureBotAI/RNATraitsMech/issues/84) | Validated three proposed records and all 11 of their excerpts. [Structural comparisons](RFAM_MOTIFS.md#tetraloop-criteria) support keeping the fold open for GNRA and UNCG. SO:0001008 remains a related feature. | Keep exact and hierarchical mappings unset and leave acceptance to [human review](https://github.com/CultureBotAI/RNATraitsMech/issues/3). |
| 2026-12-30 | [Citation-only Pages #79](https://github.com/CultureBotAI/RNATraitsMech/issues/79) | The [artifact check](SOURCE_RIGHTS.md#citation-only-pages-inspection) inspects HTML and the decoded search index. The clean and cache-backed builds retained five PubMed links, both schemas and the synthetic example. | Verify the deployed artifact under #4. Keep exports and quotation-bearing pages on hold. |
| 2026-12-30 | [Literal text #282](https://github.com/CultureBotAI/RNATraitsMech/issues/282) | All 214 files from the [#271 deployment](https://github.com/CultureBotAI/RNATraitsMech/actions/runs/52682795016) matched the uploaded artifact. Synthetic [inspection tests](SOURCE_RIGHTS.md#citation-only-pages-inspection) distinguish literal words from the same names in formatted credits. | Repeat the comparison under #4 at the next deployed revision. |
| 2026-12-30 | [Comparisons #294](https://github.com/CultureBotAI/RNATraitsMech/issues/294) | All 214 files from the [#283 deployment](https://github.com/CultureBotAI/RNATraitsMech/actions/runs/52696108393) matched the live site. Synthetic [inspection tests](SOURCE_RIGHTS.md#citation-only-pages-inspection) cover comparison operators in text and quoted attributes. | Repeat deployment checks under #4. Keep ambiguous nesting and custom attributes under #292, #293 and #295. |
| 2026-12-30 | [Equality comparisons #298](https://github.com/CultureBotAI/RNATraitsMech/issues/298) | All 214 files from the [#296 deployment](https://github.com/CultureBotAI/RNATraitsMech/actions/runs/52723148517) matched the live site. Synthetic [inspection tests](SOURCE_RIGHTS.md#citation-only-pages-inspection) cover `==` and `!=` in HTML and search, including complete titles and repeated excerpts. | Repeat the deployment comparison under #4. Track mixed encodings under #299. |
| 2026-12-30 | [Title positions #304](https://github.com/CultureBotAI/RNATraitsMech/issues/304) and [#318](https://github.com/CultureBotAI/RNATraitsMech/issues/318) | Checked the [#301 archive](https://github.com/CultureBotAI/RNATraitsMech/actions/runs/52828236082). All 217 files from the subsequent [seven-record deployment](https://github.com/CultureBotAI/RNATraitsMech/actions/runs/52828295595) matched the live site. [Synthetic examples](SOURCE_RIGHTS.md#citation-only-pages-inspection) distinguish the same title characters from separate occurrences. | Repeat the comparison after merge under #4. Keep exports and quotation-bearing pages on hold. |
| 2026-12-30 | [Attribution #321](https://github.com/CultureBotAI/RNATraitsMech/issues/321) | [PR #324](https://github.com/CultureBotAI/RNATraitsMech/pull/324) added the SO and GO credits. All 217 live files matched the [deployment](https://github.com/CultureBotAI/RNATraitsMech/actions/runs/52850407279). | Repeat the [citation-only inspection](SOURCE_RIGHTS.md#citation-only-pages-inspection) after changes under [#4](https://github.com/CultureBotAI/RNATraitsMech/issues/4). |
| 2026-12-31 | [Class review #3](https://github.com/CultureBotAI/RNATraitsMech/issues/3) | The [baseline](https://github.com/CultureBotAI/RNATraitsMech/commit/0e7cf07d11a81e0d5f7f6b2460c69caf26cbcbde) contained 23 evidence items. [PR #329](https://github.com/CultureBotAI/RNATraitsMech/pull/329) revises the excerpts and adds one RNase P descriptor item. Run `just validate` on all seven revised records to check 24 items from the same 11 papers. | [Human review](#questions-for-the-curator) remains open. The nonempty SSSOM test used a fixture. Each proposed mapping needs its own evidence. |

For each new row, link the issue, source version, procedure and validation
results. Name the next decision. A procedure becomes active on merge.
Each proposed class needs its own scientific review.

### Second private RNA–protein example · 2026-12-31 UTC

[Issue #328](https://github.com/CultureBotAI/RNATraitsMech/issues/328) checked
[1CVJ revision 2.0 and P11940 release 2026_04](PABPC1_EXAMPLE.md).
Eight assemblies count once. After [PR #347](https://github.com/CultureBotAI/RNATraitsMech/pull/347)
review, both examples reproduced on M5 and 261 focused tests passed.
The next study tested a protein fragment with documented substitutions.

### Third private RNA–protein example · 2026-12-31 UTC

[Issue #359](https://github.com/CultureBotAI/RNATraitsMech/issues/359) checked
[1URN revision 1.4 and P09012 release 2026_04](U1A_EXAMPLE.md).
The three assemblies support one observation about the engineered fragment.
The [shared procedure](PARTNER_SERIES.md) reproduced all three studies on M5
without changing any saved assessment. After [PR #363](https://github.com/CultureBotAI/RNATraitsMech/pull/363)
review, the replay also checks the overlapping UniProtKB domains. All 338
focused tests passed.
The next study tested a different protein domain family.

### Fourth private RNA–protein example · 2026-12-31 UTC

[Issue #362](https://github.com/CultureBotAI/RNATraitsMech/issues/362) checked
[1EC6 revision 1.4 and Q9UNW9 release 2026_04](NOVA2_EXAMPLE.md).
The aligned segment includes KH 3. Both assemblies count once. The
extra residue has an unresolved reference annotation under
[#367](https://github.com/CultureBotAI/RNATraitsMech/issues/367).
M5 reproduced all four private assessments without changing their
checksums or inodes. All 395 focused tests passed.

### Fifth private RNA–protein example · 2026-12-31 UTC

[Issue #368](https://github.com/CultureBotAI/RNATraitsMech/issues/368) checked
[1M8Y revision 1.3 against Q14671 release 2026_04](PUM1_EXAMPLE.md).
Both assemblies count once. The fragment includes PUM-HD and all eight
Pumilio repeats. Three partial residues have unresolved author names
under [#372](https://github.com/CultureBotAI/RNATraitsMech/issues/372).
A preview and two writes agreed on 9,003 bytes. M5 reproduced all five
assessments without changing their checksums or inodes. After [PR #374](https://github.com/CultureBotAI/RNATraitsMech/pull/374)
review, the partial atom checks also recognize zero-padded position
numbers. All 496 focused tests passed.

### Sixth private RNA–protein example · 2026-12-31 UTC

[Issue #373](https://github.com/CultureBotAI/RNATraitsMech/issues/373) checked
[3Q0N revision 1.3](PUM1_ERK2_EXAMPLE.md) against the authors' Table 1,
methods and the same Q14671 reference as 1M8Y. The new diffraction
data support a separate observation. The authors used 1M8Y as the
search model for 3Q0N. The checker records that dependency and counts
the eight related deposits once.
A preview and first write matched at 10,057 bytes. A repeat and the
six-study replay preserved the file checksums and inodes. After [PR #378](https://github.com/CultureBotAI/RNATraitsMech/pull/378)
review, all 611 focused tests passed, including checks for shifted
table columns and a model attribution limited to the wrong protein. [Issue #377](https://github.com/CultureBotAI/RNATraitsMech/issues/377)
extended the comparison to yeast.

### Seventh private RNA–protein example · 2027-01-01 UTC

[3BX2 revision 1.2](PUF4_EXAMPLE.md) links a synthetic nine-base
recognition segment to yeast Puf4. The protein source species, S288c
reference and expression host have distinct identifiers. UniProtKB
links the structure and provides domain evidence. The eight repeats
have no individual citations in this release. The authors used 3BWT
for molecular replacement. All three related deposits count once.
The protein endpoint in chain B differs by one residue from the paper
([#383](https://github.com/CultureBotAI/RNATraitsMech/issues/383)). The paper
also reports material beyond both deposited sequences
([#384](https://github.com/CultureBotAI/RNATraitsMech/issues/384)).
[PR #385](https://github.com/CultureBotAI/RNATraitsMech/pull/385) review
identified six issues (#386–#391). The checker now verifies the full
recognition paragraph, permits only balanced inline markup within the
reviewed paragraphs and rejects implicit paragraph endings. It flags incomplete
feature evidence for review. Unavailable atom annotations now have the
value `null` for each chain. M5 retained the original 7,063-byte assessment.
Only those four fields changed. The revised preview and save agreed at
7,071 bytes. The repeat and seven-study replay preserved checksums and
inodes. All 707 focused tests passed. The four local literature records
await publication.

### Puf4 archive and supplement · 2027-01-01 UTC

The [January 2009 and January 2012 snapshots](PUF4_ARCHIVE.md)
match 3BX2 revision 1.2 on the checked fields for all 5,553 polymer
atom rows. B885 is missing in all three files. The paper reports
B885 as modeled ([#383](https://github.com/CultureBotAI/RNATraitsMech/issues/383)).
The six supplementary figures leave the extra segments unresolved
([#384](https://github.com/CultureBotAI/RNATraitsMech/issues/384)). M5 verified
the three additional private sources and preserved the original
7,071-byte assessment. The series still counts seven studies.

### Eighth private RNA–protein example · 2027-01-01 UTC

[1RLG revision 1.4](L7AE_EXAMPLE.md) links a synthetic box C/D RNA to
archaeal L7Ae. The primary abstract reports a kink-turn in the complex.
Both copies retain 5BU at positions 3, 5 and 21. The deposited protein
matches O29494 across all 119 residues, including positions without
coordinates. M5 wrote one 4,559-byte assessment. The repeat and
[eight-study replay](PARTNER_SERIES.md) preserved checksums and inodes.
The [ranked follow-ups](L7AE_EXAMPLE.md#priorities-for-the-next-studies)
remain candidates until their own checks pass.

### Ninth private RNA–protein example · 2027-01-01 UTC

[1I6U revision 1.3](S8_EXAMPLE.md) links a synthetic 37-residue 16S
RNA fragment to S8. The primary paper reports binding at helix H21.
The two flagged differences are MSE at 41 and 111 in each protein
copy. The canonical sequence matches all 130 residues of P54041.
M5 wrote one 4,653-byte assessment. The repeat and [nine-study replay](PARTNER_SERIES.md)
preserved all checksums and inodes. The next candidate is [L25 with
two RNA strands](L7AE_EXAMPLE.md#priorities-for-the-next-studies).

### Tenth private RNA–protein example · 2027-01-02 UTC

[1DFU revision 1.3](L25_EXAMPLE.md) links L25 to a two-strand 5S RNA
fragment containing loop E. The protein matches all 94 residues of
P68919. The paper describes 18 base pairs and one unpaired 3′ end
per strand. The two deposited sequences each span 19 positions.
M5 saved one 4,370-byte assessment. A repeat and [ten-study replay](PARTNER_SERIES.md)
preserved file contents and inodes. The three source files and a
separate extract from the rendered Results matched the local catalog.
Review the pilot before choosing the next study.

### Partner pilot review · 2027-01-02 UTC

[The audit](PARTNER_SERIES.md#which-checks-transfer-to-the-next-study)
covers ten studies. Nine share X-ray coverage code. Eight use the
same assembly helper. The [three candidate deposits](PARTNER_PRIORITIES.md)
need other assembly checks. On M5 the three aligned protein segments
matched between 6DNH and 8E3I. Only 6DNH has an exact AAUAAA match.
The candidate screen wrote no assessment. All ten earlier observations
replayed unchanged. The two cryo-EM studies need isoform-specific
verification. Keep the CFIm25 homodimer as the X-ray alternative.

### Independent protein reference checks · 2027-01-02 UTC

[Series replay](PARTNER_SERIES.md#which-checks-transfer-to-the-next-study)
now verifies each reported full sequence digest and version against
the pinned reference. Five synthetic 1CVJ errors passed the old check.
The revised check rejected all five. All 242 focused tests passed on
M5. All ten real assessments retained their checksums and inodes.

### AAUAAA recognition · 2027-01-02 UTC

[6DNH revision 1.2](AAUAAA_EXAMPLE.md) adds one cryo-EM study. The
paper assigns recognition to WDR33 and CPSF30 and a scaffold role to
CPSF160. Seven of 17 RNA positions have coordinates. Six form the motif.
All three aligned protein segments match their selected references.
CPSF30 matches the 244-residue O95639-2 reference. The assayed isoform
remains unknown. 8E3I binds a variant and fails exact motif membership.
M5 preserved the 8,565-byte pilot before recording gene identities,
RNA source, author numbering and atom coverage limits in a 9,061-byte
format 2 assessment. A repeat and eleven-study replay preserved
checksums and inodes. The source imports are local pending
catalog publication. Review 8E3I independently before counting it.

### Bound AUUAAA variant · 2027-01-02 UTC

[8E3I revision 1.1](AUUAAA_EXAMPLE.md) adds a separate cryo-EM study.
It used 6DNH as its starting model. The full text agrees with the
deposited 11-position RNA and identifies CPSF30 isoform 2. The variant
fails the exact AAUAAA test. The original 6DNH control remains unchanged.
M5 saved one 9,228-byte assessment and replayed all twelve studies
without changing their checksums or inodes. The full text is registered
locally with publication pending. Next, assess 3MDI and the related
deposit from the same paper together.

### CPSF30 in the earlier study · 2027-01-02 UTC

[Sun et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC5816196/) identify
full-length CPSF30 in Results and isoform 2 in Methods. The reported
missing interval matches the O95639 annotation. This resolves the
[earlier assay question](https://github.com/CultureBotAI/RNATraitsMech/issues/453).
The [6DNH reader](AAUAAA_EXAMPLE.md) now checks the two passages
separately from the reference alignment. The catalog holds the selected
text locally with publication pending.

M5 preserved both earlier assessments and saved the 9,493-byte format 3
result in an isolated checkout. The replay still counts twelve studies.
The other eleven assessments, including 8E3I, retained their checksums
and file identities. The CPSF160 and WDR33 assay isoforms remain open.

### 2027-01-02 · CFIm25 recognizes UGUA

[3MDI and 3MDG](CFIM25_EXAMPLE.md) share a primary paper and one
reviewed protein reference. Independent evidence review distinguished
the neighboring dimer from chain B of the local assembly. The first
base in 3MDG lacks convincing density. The Results and archive agree
on its terminal nucleotide despite a conflict in the Figure 1A caption.

M5 saved one 10,523-byte assessment and replayed all thirteen studies.
The previous twelve retained their checksums and file identities.
The longer RNA model needs separate evidence. Publication remains on hold.

## Before scaling

For each file, [verify the source and reuse terms](https://github.com/CultureBotAI/RNATraitsMech/issues/4)
for the intended use. Record the release, resolved URL, retrieval time,
file media type, size, SHA-256 and extraction rule. Capture the HTTP
Content-Type separately when available. Stop if reuse terms are unclear.

Before a larger download, test a missing file, changed bytes and an
unexpected record ID. Verify that each failure stops the import before
any record is written. Record the outcomes with the source version, as
in the [Rfam pilot](RFAM_MOTIFS.md#test-the-inputs-before-scaling).

The [Atlas pilot](ATLAS_2R8S.md) tests one release-specific coordinate
mapping. The [family pilot](RFAM_RNACENTRAL.md) tests one interval
and its species-specific sequence link. Before importing observations,
check the identity and conditions of a measured construct separately. A repeated
lookup must preserve the original observation without creating a duplicate.
