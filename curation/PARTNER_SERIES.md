# Which evidence can we reuse across thirteen RNA–protein studies?

[6DNH](AAUAAA_EXAMPLE.md) is the first study with three proteins.
[8E3I](AUUAAA_EXAMPLE.md) adds a different RNA and EM map with those
same proteins. [3MDI and 3MDG](CFIM25_EXAMPLE.md) add two X-ray
deposits from one study of the CFIm25 homodimer.

Count one observation per selected primary study in this pilot. Each paper
identifies the RNA and its protein partners. The deposit supplies sequences and UniProtKB
identifies the reference proteins. A deposited sequence can be shorter
than the construct in the paper. UniProtKB can link the structure
without citing the study. Extra database records, crystal copies and NMR
conformers do not add observations. The two PUM1 studies
collected separate diffraction data. The authors of the later study
used the earlier structure, 1M8Y, to solve 3Q0N.

| Study and procedure | Protein reference | Aligned segment | What the checker must preserve |
|---|---|---|---|
| [2ERR](PARTNER_EXAMPLE.md) · [PMID 16362037](https://pubmed.ncbi.nlm.nih.gov/16362037/) | [Q9NWB1](https://www.uniprot.org/uniprotkb/Q9NWB1/entry), sequence version 2 | 109–196, 88 of 88 identical | Exclude the expression tag from the aligned span. Count 30 NMR conformers once. Reject preference-only evidence for an individual RNA. |
| [1CVJ](PABPC1_EXAMPLE.md) · [PMID 10499800](https://pubmed.ncbi.nlm.nih.gov/10499800/) | [P11940](https://www.uniprot.org/uniprotkb/P11940/entry), sequence version 2 | 1–190, 190 of 190 identical | Keep the 11-residue polyadenylate separate from AMP. Check missing residues and atom occupancy for eight assemblies. |
| [1URN](U1A_EXAMPLE.md) · [PMID 7984237](https://pubmed.ncbi.nlm.nih.gov/7984237/) | [P09012](https://www.uniprot.org/uniprotkb/P09012/entry), sequence version 3 | 2–98, 95 of 97 identical | Preserve two engineered differences and the one-position numbering offset. Check the RNA hairpin in three assemblies. |
| [1EC6](NOVA2_EXAMPLE.md) · [PMID 10676814](https://pubmed.ncbi.nlm.nih.gov/10676814/) | [Q9UNW9](https://www.uniprot.org/uniprotkb/Q9UNW9/entry), sequence version 1 | 406–491, 86 of 86 identical | Exclude the cloning artifact from the aligned span. Identify the KH 3 domain. Check two assemblies with the RNA chains in reverse label order. |
| [1M8Y](PUM1_EXAMPLE.md) · [PMID 12202039](https://pubmed.ncbi.nlm.nih.gov/12202039/) | [Q14671](https://www.uniprot.org/uniprotkb/Q14671/entry), sequence version 3 | 828–1176, 349 of 349 identical | Check the PUM-HD domain and all eight repeats separately. Preserve the RNA numbering offset and three unresolved protein residue names. |
| [3Q0N](PUM1_ERK2_EXAMPLE.md) · [PMID 21397187](https://pubmed.ncbi.nlm.nih.gov/21397187/) | [Q14671](https://www.uniprot.org/uniprotkb/Q14671/entry), sequence version 3 | 828–1176, 349 of 349 identical | Count one study across eight related deposits. Check the new RNA and diffraction data. Preserve the earlier structure as the search model. |
| [3BX2](PUF4_EXAMPLE.md) · [PMID 18327269](https://pubmed.ncbi.nlm.nih.gov/18327269/) | [P25339](https://www.uniprot.org/uniprotkb/P25339/entry), sequence version 2 | 554–888, 335 of 335 identical | Distinguish the yeast reference strain, source species and expression host. Preserve the reported extra residues and the difference at B885. |
| [1RLG](L7AE_EXAMPLE.md) · [PMID 15130473](https://pubmed.ncbi.nlm.nih.gov/15130473/) | [O29494](https://www.uniprot.org/uniprotkb/O29494/entry), sequence version 1 | 1–119, 119 of 119 identical | Keep three 5BU sites distinct from canonical U. Attribute the bound kink-turn to the primary study. |
| [1I6U](S8_EXAMPLE.md) · [PMID 11478863](https://pubmed.ncbi.nlm.nih.gov/11478863/) | [P54041](https://www.uniprot.org/uniprotkb/P54041/entry), sequence version 1 | 1–130, 128 direct matches and two MSE sites | Check both modified sites against parent MET. Preserve the 130 canonical matches and the primary report of H21 binding. |
| [1DFU](L25_EXAMPLE.md) · [PMID 10696113](https://pubmed.ncbi.nlm.nih.gov/10696113/) | [P68919](https://www.uniprot.org/uniprotkb/P68919/entry), sequence version 1 | 1–94, 94 of 94 identical | Verify two distinct 19-residue RNA strands in one assembly. Attribute the 18-base-pair region and unpaired 3′ ends to the paper. Keep the conflict in another protein reference separate. |
| [6DNH](AAUAAA_EXAMPLE.md) · [PMID 29208711](https://pubmed.ncbi.nlm.nih.gov/29208711/) | Q10570 and Q9C0J8 sequence version 2, O95639 sequence version 1 with separate O95639-2 FASTA | 1–1443, 1–572 and 1–244 respectively, all identical | Preserve two direct recognizers, a scaffold, seven modeled RNA positions and the bound variant control. Check the paper's own CPSF30 isoform statement. |
| [8E3I](AUUAAA_EXAMPLE.md) · [PMID 36130077](https://pubmed.ncbi.nlm.nih.gov/36130077/) | Same three as 6DNH, including independent assay evidence for O95639-2 | 1–1443, 1–572 and 1–244 respectively | Keep the model dependency, changed chain labels, bound variant and partial nucleotide after the motif. |
| [3MDI and 3MDG](CFIM25_EXAMPLE.md) · [PMID 20479262](https://pubmed.ncbi.nlm.nih.gov/20479262/) | [O43809](https://www.uniprot.org/uniprotkb/O43809/entry), sequence version 1 | A and B each match 1–227 in both | Keep one RNA per deposit. Record contacts with the neighboring dimer separately from the local assembly. |

## Shared checks

- [Source verification](../scripts/adhoc/partner_sources.py) checks private
  staging paths and pinned file digests before parsing. The ten X-ray
  cases and both cryo-EM studies also verify the saved UniProtKB header block against the exact
  JSON response. The earlier 2ERR procedure retains its original release pin.
- [Crystal coverage](../scripts/adhoc/partner_crystal.py) reconciles label
  and author chains, residue numbering, component names, atom coordinates,
  missing positions and assembly members. This covers the eleven selected
  single-model deposits with an identity operation. Every atom row,
  including water and other nonpolymers, must have finite coordinates
  and occupancy between zero and one inclusive. 3Q0N, 3MDI and 3MDG permit
  specified alternate sites. Only 3MDI permits a zero-occupancy alternate
  at chain A residue 218, atom CD1, alternate A.
  3BX2, 1RLG, 1I6U and 1DFU lack the atom exception table. Each must account
  for every missing residue and cannot have zero-occupancy polymer atoms.
  1DFU also lacks the residue exception table. Every polymer position
  must have coordinates, including both unpaired 3′ ends.
  Their per-chain atom exception fields are `null`. The only polymer
  `HETATM` rows belong to the three modified RNA positions in 1RLG
  and the two selenomethionines in 1I6U.
  Only polymer atoms contribute to residue coverage. The 2ERR checker
  handles the NMR ensemble separately.
- [Series replay](../scripts/adhoc/verify_partner_series.py) runs each
  checker on its own sources, compares the saved assessment byte for byte
  and verifies a common set of fields. It checks experiment and reference
  identifiers, format and archive revisions, versions, one-based inclusive
  spans, residue counts, digests and explicit unknowns. Each aligned
  residue must either match the reference or have a documented difference.
  The individual checker validates the actual difference.
- [6DNH](AAUAAA_EXAMPLE.md) and [8E3I](AUUAAA_EXAMPLE.md) share
  assembly and cryo-EM coverage checks. The series repeats the parent reference checks for all three
  proteins and compares the complete assessment with its reviewed SHA-256.
  This includes the separate isoform alignment, roles and bound control.
  For 6DNH the replay also reads the pinned O95639-2 FASTA again and
  checks it against the parent annotation. It verifies both reported
  sequence hashes against the resulting 244-residue sequence.
- The thirteen PMIDs and DOIs must each be distinct across studies.
  All fourteen deposit IDs must be distinct. The CFIm25 replay verifies
  the two IDs together, rereads O43809 and checks an independent digest
  of the complete assessment. The two
  PUM1 studies, 1M8Y and 3Q0N, must use the same Q14671
  response, header, protein annotation and matched segment. The replay
  checks the different RNAs, different study and deposit sources and
  the 1M8Y search model reported for 3Q0N.
- The other shared references are Q10570, Q9C0J8 and O95639 across the
  cryo-EM pair. Verify their source files, headers, parent sequences,
  selected isoforms and aligned intervals independently of chain labels.
  8E3I used 6DNH as its starting model. Its bound AUUAAA result must
  agree with the earlier control. Each paper independently identifies
  CPSF30 isoform 2. Check the 6DNH Results and Methods against
  PMC5816196 and the 8E3I Figure 1A evidence against PMC9745836.
  Neither assignment can substitute for the other.

## Which checks transfer to the next study?

The review separates the evidence in each deposit from what
the [series checker](../scripts/adhoc/verify_partner_series.py) can
confirm a second time.

| Scope | Reuse | Boundary |
|---|---|---|
| First ten | Preserve input digests and private staging. Recompute the assessment, compare bytes, check pinned study IDs and archive revision, validate spans and counts, and reread domain intervals from UniProtKB. | The series rechecks the full reference sequence and versions. Individual readers still own aligned segments, experimental evidence and release pins. |
| Ten X-ray studies | Reuse the header and body check and the crystal coverage code for supported layouts. | Eight use the shared assembly helper, which expects one protein chain and one RNA chain per assembly. [1DFU](L25_EXAMPLE.md) verifies both RNA strands separately. [CFIm25](CFIM25_EXAMPLE.md) checks two copies of the same protein in each deposit. For [2ERR](PARTNER_EXAMPLE.md) keep the NMR ensemble and preference control together. |
| Two cryo-EM studies | Check each identity assembly and reconcile modeled residues and gaps. Check the complete saved result against a separate digest. | The role assignments and density interpretation depend on the paper. Check the isoform FASTA independently of the parent entry. |
| Repeated references | Check both PUM1 studies against their common reference and keep the later study's dependence on the earlier model. | For 6DNH and 8E3I, compare the same three accessions by reference interval and keep the two studies' evidence separate. |
| Individual claims | Preserve the evidence for tags, modifications, discrepancies, unpaired ends and reported contacts in each reader. | A valid alignment alone cannot establish the role of a protein or whether a specific nucleotide was modeled. |

The [series tests](../tests/test_partner_series.py) substitute synthetic
results for the study readers. They can put an identical error in both
copies, as in [the L25 coverage regression](https://github.com/CultureBotAI/RNATraitsMech/issues/431).
[Issue #433](https://github.com/CultureBotAI/RNATraitsMech/issues/433)
added a separate comparison against the same pinned UniProtKB file used
to check domains. For each of the ten studies, recompute SHA-256 over
the full sequence and check accession, entry version, sequence version,
length and displayed isoform identifier. Require explicit null when no
displayed isoform is given. The aligned construct has its own digest.
An alternative isoform requires its own sequence source.

The old check accepted five wrong fields in the synthetic 1CVJ
example when both reports agreed. The revised check rejects all five.
Further tests could remove one 1CVJ assembly or
duplicate a 1URN difference while keeping the reported count unchanged.
Keep the specific 1EC6 and 1M8Y discrepancies open under
[#367](https://github.com/CultureBotAI/RNATraitsMech/issues/367) and
[#372](https://github.com/CultureBotAI/RNATraitsMech/issues/372).

## Replay without writing

Use the private input and assessment directories from the thirteen
procedures in the same checkout. Keep the original files and use
`umask 077`. Each directory contains its own `assessment.json`.

| Directory under `.temp/` | Local format | Procedure |
|---|---|---|
| `partner226/` | 1 with a negative control | [2ERR](PARTNER_EXAMPLE.md#reproduce-privately) |
| `partner328/` | 2 with assembly coverage | [1CVJ](PABPC1_EXAMPLE.md#reproduce-privately) |
| `partner359/` | 1 with construct differences | [1URN](U1A_EXAMPLE.md#repeat-privately) |
| `partner362/` | 1 with an unmapped cloning artifact | [1EC6](NOVA2_EXAMPLE.md#repeat-privately) |
| `partner368/` | 1 with repeat evidence and residue name discrepancies | [1M8Y](PUM1_EXAMPLE.md#repeat-privately) |
| `partner373/` | 1 with manuscript evidence and search model | [3Q0N](PUM1_ERK2_EXAMPLE.md#repeat-privately) |
| `partner377/` | 1 with reported and deposited spans, source and host | [3BX2](PUF4_EXAMPLE.md#repeat-privately) |
| `partner421/` | 1 with deposited and canonical RNA digests and modified positions | [1RLG](L7AE_EXAMPLE.md#repeat-privately) |
| `partner427/` | 1 with modified S8 sites and canonical matches | [1I6U](S8_EXAMPLE.md#repeat-privately) |
| `partner429/` | 1 with two RNA strands and the reported duplex | [1DFU](L25_EXAMPLE.md#repeat-privately) |
| `partner434/` | 3 with three proteins, assayed CPSF30 isoform, synthetic RNA provenance and a bound control | [6DNH](AAUAAA_EXAMPLE.md#repeat-privately) |
| `partner452/` | 1 with assayed CPSF30 isoform, partial RNA position and starting model | [8E3I](AUUAAA_EXAMPLE.md#repeat-privately) |
| `partner469/` | 1 with two X-ray deposits, one homodimer and one RNA per assembly | [3MDI and 3MDG](CFIM25_EXAMPLE.md#repeat-privately) |

```bash
just verify-partner-series
```

The command has no write mode. It reports the count only after all thirteen
checks pass. M5 verified thirteen studies across thirteen protein references.
The original files retained their checksums and inodes. The 2ERR control still rejected RNAcompete
RNCMPT00168 as evidence for the identity of an individual RNA.

## Which annotations overlap the deposits?

O43809 annotates the Nudix domain at 76–201. Its PROSITE evidence
is separate from the primary evidence for UGUA recognition.

For the first ten studies, the replay reads the `Domain` annotations from each pinned UniProtKB
2026_04 entry and checks which intervals overlap the aligned fragment.
It requires exact endpoints and checks the domain names. The overlapping
RNA recognition motifs (RRMs) span Q9NWB1 positions 117–193,
P11940 positions 11–89 and 99–175, and P09012 positions 10–89.
[1EC6](NOVA2_EXAMPLE.md) includes KH 3 at Q9UNW9 positions 406–473.
[1M8Y](PUM1_EXAMPLE.md) and [3Q0N](PUM1_ERK2_EXAMPLE.md) both
include PUM-HD at Q14671 positions 828–1168.
For that fragment and yeast [Puf4](PUF4_EXAMPLE.md), the replay also
checks eight `Repeat` features and the evidence attached to each feature.
The P25339 domain spans 539–888, including 15 residues before the
deposited fragment. Its repeats lack individual evidence citations.
The [L7Ae](L7AE_EXAMPLE.md), [S8](S8_EXAMPLE.md) and [L25](L25_EXAMPLE.md)
references list chains spanning 1–119, 1–130 and 1–94 respectively.
None of these three entries has a `Domain` feature in this release.
The two cryo-EM comparisons check sequence identity without transferring
parent domain annotations to the alternate CPSF30 sequence.
The primary studies supply the experimental binding evidence.

[Issue #383](https://github.com/CultureBotAI/RNATraitsMech/issues/383)
tracks the endpoint of Puf4 chain B. [Issue #384](https://github.com/CultureBotAI/RNATraitsMech/issues/384)
tracks the extent of both assayed molecules beyond the deposit.

The replay does not import new accessions, infer a natural transcript,
authorize a cross-repository assertion or promote a class. Keep all
experimental inputs and assessments out of Git, Pages and exports
under [the release review](SOURCE_RIGHTS.md).
