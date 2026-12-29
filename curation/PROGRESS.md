# Source integration progress

Use the [ranked queue](source_queue.tsv) to choose the next source and
[tracker #36](https://github.com/CultureBotAI/RNATraitsMech/issues/36)
to follow work across pull requests. The [source survey](../research/rna-trait-sources-round1.md)
explains the priorities. Update the log below at each checkpoint. Keep
earlier results when a source changes.

**Next step** — Check the [protein material for RNAcompete RNCMPT00168](https://github.com/CultureBotAI/RNATraitsMech/issues/214) against a versioned reference. The [2ERR example](UNIPROT_EXAMPLE.md) establishes the protein segment for a separate study.

**RMDB follow-up** — Keep [#87](https://github.com/CultureBotAI/RNATraitsMech/issues/87) open. Compare the [two preprint versions](RMDB_ATTRIBUTION.md#check-the-panel-labels) when available. Require a dated accession and revision or a correction that explains the duplicate label before changing attribution.

Keep the [2QWY family assignment](SAM_II_FAMILY.md) open under [#101](https://github.com/CultureBotAI/RNATraitsMech/issues/101).
Keep [isoform-specific cleavage](POLYA_EVIDENCE.md) unresolved for ENST00000484859.1.
Keep the [bpRNA length discrepancy](BPRNA_LENGTH.md) open under [#123](https://github.com/CultureBotAI/RNATraitsMech/issues/123) and withhold position mappings.
Keep [bpRNA citation fields](BPRNA_CITATION.md) unresolved under [#124](https://github.com/CultureBotAI/RNATraitsMech/issues/124).
Keep [oRNAment V1 site mapping](ORNAMENT_ORIGINS.md) on hold under [#112](https://github.com/CultureBotAI/RNATraitsMech/issues/112).
Keep the pilot results private while the [occurrence model](https://github.com/CultureBotAI/RNATraitsMech/issues/2) is under review.
Review the proposed UNCG class before adding more Rfam motifs.

## Priorities in queue order

| Rank | Sources | Current use or next check |
|---|---|---|
| 1–2 | PubMed, Sequence Ontology (SO) | In use. Check quotes against the primary source and check feature labels and ancestry. |
| 3 | Rfam motifs | [Manual lookup](RFAM_MOTIFS.md) for candidate classes. One proposal awaits human review. |
| 4–5 | RNA 3D Motif Atlas, wwPDB archive | [One loop cross-check](ATLAS_2R8S.md) maps all six units between the two numbering systems. Count the observation once. |
| 6–7 | Rfam families and clans, RNAcentral | [SRP family comparison](RFAM_RNACENTRAL.md) verified a 288-base family interval within a 299-base RNAcentral entry. The type field needs review. |
| 8 | Gene Ontology | [Ribonuclease P](GO_ACTIVITY.md) qualifies a descriptor using separate evidence for RNA catalysis and cleavage position. |
| 9 | RNA Mapping Database | [One RMDB profile](RMDB_MEASUREMENT.md) pairs four measurements with their reported errors. The [C72 comparison](RMDB_ATTRIBUTION.md) leaves the publication sample unresolved. Keep 2R8S separate. |
| 10–12 | NAKB RNA Basepair Catalog, Ribocentre, Ribocentre-switch | [Three manual lookups](CATALOGUE_SOURCES.md) check one base pair, reuse one RNase P study and separate a ligand-bound structure from the [unresolved SAM-II assignment](SAM_II_FAMILY.md). |
| 13 | ATtRACT | [RBFOX1](ATTRACT.md) has four rows for one matrix and one primary study. Limit use to manual lookup of an in vitro preference. |
| 14 | oRNAment | [The V1 overview](ORNAMENT_ORIGINS.md) has nine visible rows on two minus-strand isoforms. Both coordinate interpretations fit. Manual lookup only. |
| 15 | MirGeneDB | [MIR-1 comparison](MIRGENEDB.md) finds two precursors per mature 3p accession in each of two species. The [human P1 5p intervals](MIR1_5P.md) differ at the 3′ end. Manual discovery only. |
| 16 | bpRNA-1m | [One annotation](BPRNA.md) traces to PDB 1AM0. Count the study once. The [January 2017 wwPDB snapshot](BPRNA_LENGTH.md) lists 40 polymer residues. Withhold positions and [automated attribution](BPRNA_CITATION.md). |
| 17 | RNA3DB | [One cluster](RNA3DB.md) has three chains, two PDB entries and two primary references. Use membership to check repeated evidence. |
| 18 | MODOMICS | [Pseudouridine lookup](MODOMICS.md) distinguishes two chemical forms with the same abbreviation. The [primary evidence review](PSEUDOURIDINE.md) distinguishes a residue in RNA from either free chemical form. |
| 19 | GENCODE human | [TSPAN6 transcript models](GENCODE.md) show a 1,562-base increase for one isoform and unchanged exon intervals for the other. The [chr1 example](POLYA.md) checks a provider-listed feature overlap. The [chromosome 19 *ADGRE1* study](POLYA_EVIDENCE.md) leaves cleavage of the chromosome 1 transcript ENST00000484859.1 unresolved. |
| 20 | UniProtKB | [Protein partner for 2ERR](UNIPROT_EXAMPLE.md). All 88 aligned residues match Q9NWB1 sequence version 2. Leave the assayed isoform and natural transcript unresolved. |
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

For each new row, link the issue, source version, procedure and validation
results. Name the next decision. A procedure becomes active on merge.
Each proposed class needs its own scientific review.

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
