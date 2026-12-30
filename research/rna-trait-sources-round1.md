# RNA trait sources, round 1

26 December 2026 UTC · [Ranked source queue](../curation/source_queue.tsv) · [Domain model](../docs/DOMAIN.md)

**Start with Rfam motifs for candidate definitions and the RNA 3D Motif Atlas
for examples.** The first new class worth reviewing is a UNCG tetraloop.
The first example worth resolving is an existing GNRA loop in PDB entry
2R8S. These two choices let us test class boundaries and coordinate
mapping independently.

This survey compares public records and documentation. The counts below
describe the pages inspected. No bulk files were qualified or imported.
The three existing proposals and their mappings are unchanged.

## What to carry over from ProteinTraitsMech

The [first protein survey](https://github.com/CultureBotAI/proteintraitsmech/blob/3f829ae397431b4c7fdf92f5606a72ae82527e51/research/protein-trait-sources-round1.md)
prioritized maintained, downloadable classifications with definitions a curator
can test. [Later rounds](https://github.com/CultureBotAI/proteintraitsmech/blob/3f829ae397431b4c7fdf92f5606a72ae82527e51/research/protein-trait-sources-round3.md)
targeted missing categories. Two implementation lessons change the RNA ranking.

* ProteinTraitsMech [retired per-protein trait records](https://github.com/CultureBotAI/proteintraitsmech/blob/3f829ae397431b4c7fdf92f5606a72ae82527e51/scripts/seed_uniprot.py#L4-L12).
  Its [grounding plan](https://github.com/CultureBotAI/proteintraitsmech/blob/3f829ae397431b4c7fdf92f5606a72ae82527e51/research/uniprot-organism-protein-grounding-plan.md#L10-L23)
  requires a particular sequence, organism, release and supporting location.
  Keep the RNA class UUID stable across sources. Attach each observation
  to a versioned sequence or structure in a future occurrence model.
* The [protein download manifest](https://github.com/CultureBotAI/proteintraitsmech/blob/3f829ae397431b4c7fdf92f5606a72ae82527e51/download.yaml#L285-L296)
  records a license review even for a seeded source. Track data access,
  scientific suitability and redistribution separately. A tool license or
  an open paper cannot establish rights to a database.

| Protein precedent | RNA counterpart | What a curator can infer |
|---|---|---|
| PROSITE signatures | [Rfam motifs](https://rfam.org/motifs) | A model suggests a recurring pattern. Read the defining evidence to determine which positions and structural context matter. |
| Pfam families and higher groupings | [Rfam families](https://rfam.org/families) and [clans](https://rfam.org/clans) | A family supplies a comparative alignment. A hit is a prediction about a sequence interval. Clan membership describes related families. |
| CATH, SCOP and PDB | [RNA 3D Motif Atlas](https://rna.bgsu.edu/rna3dhub/motifs), [NAKB](https://nakb.org/annotations.html) and the [wwPDB archive](https://www.wwpdb.org/ftp/pdb-ftp-sites) | Separate local geometry groups, annotation hierarchies and individual structures. A local loop cluster cannot stand in for a whole-domain classification. |
| UniProt sequence and feature grounding | [RNAcentral](https://rnacentral.org/) plus the original transcript or chain | A URS identifies sequence content. The same sequence can occur in several species or loci. Preserve the native accession and coordinate system. |
| GO and curated catalytic resources | [GO](https://geneontology.org/docs/go-annotations/), [Ribocentre](https://www.ribocentre.org/ribozyme/) and primary papers | Check whether activity was demonstrated for the RNA, a partner or the whole complex. |

## Five Rfam motif checks

This purposive sample tests three stem-loop and two internal-loop models.
Seed counts are alignment inputs. They do not count distinct traits or
independent experiments. Each page below links to a seed alignment.

| Motif | Seed sequences shown | Decision |
|---|---:|---|
| [RM00008 GNRA](https://rfam.org/motif/RM00008) | 112 | Compare with the [existing mixed motif](../data/traits/gnra_tetraloop.yaml). Retain its UUID. |
| [RM00029 UNCG](https://rfam.org/motif/RM00029) | 31 | Review next. [Stancik and Brauns](https://pubmed.ncbi.nlm.nih.gov/24079463/) describe four choices for the second base in a hairpin. Require both the pattern and the four-residue loop. |
| [RM00030 U-turn](https://rfam.org/motif/RM00030) | 19 | Check the geometry required by the definition. A sequence hit cannot establish the observed turn. |
| [RM00011 k-turn-2](https://rfam.org/motif/RM00011) | 14 | Check whether bulge orientation changes membership or only the way the model is oriented. |
| [RM00012 pK-turn](https://rfam.org/motif/RM00012) | 306 | Determine which criterion depends on RNase P context before proposing a general class. |

One model overlaps an existing proposal. The other four are leads, with
one ready for a focused literature review. The GNRA model reports hits in
[RF00010](https://rfam.org/family/RF00010), itself a member of clan
[CL00002](https://rfam.org/clan/CL00002). Keep these three accessions
distinct. No family-to-trait equivalence follows from this association.

## One worked occurrence and one rejected join

1. **Class.** The [GNRA definition](https://pubmed.ncbi.nlm.nih.gov/28965269/)
   requires four interior residues in a hairpin, with G first, a purine
   third and A last. **Scope correction, 2026-12-30.** The [current criteria](../curation/RFAM_MOTIFS.md#tetraloop-criteria)
   retain `SO:0001008` as a related feature. The SO definition adds a
   hydrogen-bonding restriction, so the earlier superclass interpretation
   does not apply. [Alternative folds](https://pubmed.ncbi.nlm.nih.gov/27999116/)
   are a separate question.
2. **Geometry.** In [BGSU hairpin release 4.17](https://rna.bgsu.edu/rna3dhub/motifs/release/HL/4.17),
   group `HL_34789.7` lists 456 instances and 247 GNRA annotations alongside
   variants. The Atlas groups loops by geometry. The local GNRA class
   requires the sequence pattern in a four-residue hairpin loop.
   The counts cannot establish prevalence.
3. **Location.** [Loop HL_2R8S_001](https://rna.bgsu.edu/rna3dhub/loops/view/HL_2R8S_001)
   lists six units in model 1 on author chain R. Closing residues G149 and
   C154 flank G150, A151, A152 and A153. The four interior residues spell
   `GAAA`, which passes the GNRA sequence test. Retain the six unit IDs
   alongside the four-residue interior. [PDB 2R8S](https://www.rcsb.org/structure/2R8S)
   maps author R to label A for RNA entity 1, length 159. Pin
   [revision 1.3](https://www.rcsb.org/versions/2R8S) and preserve both
   chain namespaces. Treat author residue numbering separately from array offsets.
4. **Negative control.** [RMDB TRP4P6_R1J_0000 version 2](https://rmdb.stanford.edu/detail/TRP4P6_R1J_0000/)
   also describes P4–P6. Its construct has 240 nucleotides, offset 71 and
   a reported `GGAA` loop. Both strings fit GNRA. The different constructs
   rule out a direct join by domain name. A separate alignment would be
   needed to compare homologous positions. Reactivity measures depend on
   the construct and conditions.

This checks one public display against another. The Atlas derives geometry
from PDB entries, so the two pages describe one observation. A production
check must read the pinned files, resolve each residue including insertion
codes and missing positions, and compare the original bytes to retained digests.

## Which gap to test next

| Axis and category | Candidate and evidence to check | Reject this inference |
|---|---|---|
| SEQUENCE · SEQ_MOTIF | The literal AAUAAA hexamer is a test of sequence alone. [Polyadenylation site selection](https://pubmed.ncbi.nlm.nih.gov/1712333/) discusses additional context. [GENCODE human 50](https://www.gencodegenes.org/human/release_50.html) supplies transcript sequences and separately annotated polyA features for GRCh38.p14. | A string match proves a functional cleavage site. |
| STRUCTURE · STRUCT_SECONDARY or STRUCT_TERTIARY | Compare a four-residue hairpin topology with the geometric constraints of a turn. [NAKB](https://www.nakb.org/ndbmodule/bp-catalog/) distinguishes 12 base-pair geometry families and separates base combinations within each. | A predicted pair or consensus diagram establishes a particular 3D conformation. |
| SEQUENCE_STRUCTURE · MIXED_MOTIF | Review RM00029 with a hairpin example and a counterexample where the pattern lies outside a hairpin. | Every UNCG loop has an observed Z-turn. |
| FUNCTION · FUNC_CATALYSIS or FUNC_BINDING | [RNA-specific RNase P evidence](https://pubmed.ncbi.nlm.nih.gov/6197186/) supports checking [GO:0004526](https://www.ebi.ac.uk/QuickGO/term/GO:0004526) for the tested RNA activity. For binding, [Ribocentre-switch](https://riboswitch.ribocentre.org/sequences/) connects SAM-I and SAM-II to different families, RF00162 and RF00521. Verify ligand recognition separately. | Every homolog or RNA component performs the entire complex's activity. |
| EVOLUTION · EVO_CONSERVATION | **Base-pair conservation supported by covariation across lineages.** In an alignment of homologous RNAs from multiple lineages, require pairing-compatible substitutions and [significant covariation beyond phylogenetic expectation](https://pubmed.ncbi.nlm.nih.gov/27819659/) at the proposed pair of positions. | Family membership proves conservation, or a weak signal in an underpowered alignment rules it out. |

Use the [RF00162 seed alignment](https://rfam.org/family/RF00162) as a test
case for the conservation criterion. Record the release, column pair,
sampled lineages, [R-scape](https://docs.rfam.org/en/latest/glossary.html)
result, significance threshold and [power to detect covariation](https://pubmed.ncbi.nlm.nih.gov/32031582/).
If the alignment lacks power, leave a negative result unresolved.
The same test can be applied to another family. This survey has not
evaluated a particular pair in RF00162.

The ontology adapter returned `ribonuclease P activity` for `GO:0004526`
and confirmed ancestry under `GO:0003674`. That check qualifies a descriptor
for consideration. A curator still needs to check the substrate, organism
and evidence scope. No new term binding was made.

## Access and reuse decisions

**First checks.** The following data products have published terms. Preserve
the provider, version, original URL, attribution and any transformations
with each selected asset.

| Product | What to retrieve and retain | Terms checked |
|---|---|---|
| Rfam | [Release 15.2](https://rfam.org/release-notes) is the target for family work. Use an archived directory, the Stockholm family alignment in `Rfam.seed.gz` and the interval and strand in `Rfam.full_region.gz`. Verify the RM seed separately against its motif page. | [CC0 for Rfam data](https://rfam.org/downloads). Exclude imported Wikipedia text such as the [RF00010 annotation](https://rfam.org/family/RF00010). |
| BGSU RNA 3D Motif Atlas | The [4.17 hairpin release](https://rna.bgsu.edu/rna3dhub/motifs/release/HL/4.17) offers CSV and JSON. Pin the loop type, release, group version, loop ID and ordered unit IDs. | [CC BY 4.0 for database contents](https://rna.bgsu.edu/rna3dhub/motifs). Credit the BGSU RNA group and identify changes. |
| wwPDB and RMDB | Retain the versioned PDBx/mmCIF file and, separately, any RDAT file with its entry version, release asset, construct and assay. | [wwPDB archive files](https://www.wwpdb.org/about/usage-policies) and [RMDB data](https://rmdb.stanford.edu/about/) are CC0. Check separate terms for [integrated annotations and website material](https://www.rcsb.org/pages/policies). |
| RNAcentral | [URS00000478B7 and URS00000478B7_9606](https://docs.rnacentral.org/identifiers.html) illustrate sequence versus species-specific identity. Use [archived mappings](https://docs.rnacentral.org/downloads) for many IDs. The [API](https://docs.rnacentral.org/api.html) caps RNA endpoints at 30 requests per minute per IP. | [CC0 from release 20](https://docs.rnacentral.org/license.html). Earlier releases have different terms. |
| SO, GO and papers | Keep the ontology release, identifier, label and ancestry. For literature, cite the primary study with its PMID and check short excerpts privately. | [SO](https://obofoundry.org/ontology/so.html) and [GO](https://geneontology.org/page/use-and-license) use CC BY 4.0. Publication rights vary by article. |

**Leads with unresolved data rights.** These remain `UNKNOWN` in the queue.
The links support discovery and manual inspection. Check the exact asset
before redistributing any source-derived content.

* [NAKB annotations](https://nakb.org/annotations.html) include automated
  assignments. Its [chain mappings](https://nakb.org/about.html) reuse Rfam
  and RNA 3D Hub. The base-pair catalog's counts use representative set
  1.59 from 2014. Preserve that date with the counts.
* [Ribocentre tables](https://www.ribocentre.org/Helps/) and
  [Ribocentre-switch sequences](https://riboswitch.ribocentre.org/sequences/)
  lead to functional literature and families. Keep the original paper as
  evidence for the activity.
* [ATtRACT](https://attract.cnic.es/download) offers motif matrices.
  [oRNAment](https://rnabiology.ircm.qc.ca/oRNAment/downloads/) offers scored
  transcript positions, BED files and computed structures.
  [GENCODE](https://www.gencodegenes.org/pages/data_access) supplies transcript
  references. Require a versioned transcript and coordinate conversion.
  A score alone cannot support a binding edge to ProteinTraitsMech.
* [MirGeneDB 3.0](https://mirgenedb.org/) provides curated microRNA families
  and [FASTA, GFF and BED downloads](https://mirgenedb.org/download).
  Distinguish the precursor, mature product and locus before comparing taxa.
* [bpRNA-1m](https://bprna.cgrb.oregonstate.edu/about.php) combines seven
  inputs into secondary structure files. Trace each example to its source.
  [RNA3DB](https://github.com/marcellszi/rna3db/releases/tag/2026-01-05-full-release)
  used the January 2026 PDB snapshot and Rfam 15.0. Use those clusters to
  check redundancy and retain the older family version.
* [MODOMICS](https://modomics.genesilico.pl/modomics/modifications) distinguishes
  nucleosides from nucleotides and provides exportable identifiers. A
  modification type, a modified position and a modifying enzyme need
  distinct representations. The [current categories](../src/rnatraitsmech/schema/rnatraitsmech.yaml)
  do not cover a modification as such.

[RNAO](https://obofoundry.org/ontology/rnao.html) has a CC0 license, but
OBO marks it inactive. Retain it for historical lookup only.

## Independent assessment and next decisions

Agy Gemini Neon xhigh independently ranked candidate sources before seeing
this survey. Its own web tool was unavailable, so Codex ran
its four searches and returned excerpts for Neon to assess. The searches
covered 3D catalogues, NAKB and RNAO, modification and catalytic resources,
and regulatory motifs and microRNAs. The ranking here reflects a separate
check against provider pages and the local schema.

Neon put Rfam families and RNAcentral first and highlighted NAKB, MODOMICS
and the gap in mRNA coverage. For defining classes, this survey gives
priority to Rfam's smaller motif units. RNAcentral is a higher priority
when qualifying observations. GENCODE addresses the transcript gap.
MODOMICS stays deferred until the representation and rights are clear.

* [Class review, issue 3](https://github.com/CultureBotAI/RNATraitsMech/issues/3).
  Check UNCG against the primary text and the existing turn proposal.
  Require human review of the boundary. Then test the three unrepresented
  axes above.
* [Occurrence model, issue 2](https://github.com/CultureBotAI/RNATraitsMech/issues/2).
  Reproduce the 2R8S result from release files, reject the RMDB name-only
  join and require a repeat run to produce no extra occurrence.
* [Source qualification, issue 4](https://github.com/CultureBotAI/RNATraitsMech/issues/4).
  Record a resolved URL, retrieval time, content type, size, SHA-256,
  release, terms and extraction rule. Test a missing file, changed bytes
  and an unexpected record ID. Only then consider a larger download.
