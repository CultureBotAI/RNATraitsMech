# Decisions and next steps

The pilot tests how to distinguish the definition of an RNA feature from
the evidence for a particular fold. A reviewer can start with the
[proposed records](https://github.com/CultureBotAI/RNATraitsMech/tree/main/data/traits) and check the definitions against
the quoted passages. The [source integration log](https://github.com/CultureBotAI/RNATraitsMech/blob/main/curation/PROGRESS.md)
tracks the procedures tested so far and the next sources to check.

| Priority | Decision | What would settle it |
|---|---|---|
| First | [Review the trait boundaries](https://github.com/CultureBotAI/RNATraitsMech/issues/3) | A person checks the [seven proposals](#questions-for-the-curator) against their evidence. These include sequence-only, catalytic and comparative examples. |
| Next | [Check the Puf4 chain B endpoint](https://github.com/CultureBotAI/RNATraitsMech/issues/383) | The [seventh study](https://github.com/CultureBotAI/RNATraitsMech/issues/377) adds a yeast reference to five human proteins. The paper reports one more modeled residue in chain B than 3BX2 revision 1.2. Check earlier revisions and corrections. Track the [additional segments of the assayed molecules](https://github.com/CultureBotAI/RNATraitsMech/issues/384) separately. |
| In parallel | [Check a ProteinTraitsMech link](https://github.com/CultureBotAI/RNATraitsMech/issues/1) | [CLAW pull request 1529](https://github.com/CultureBotAI/culturebotai-claw/pull/1529) admitted [shared files only](XMECH.md). Each further capability needs its own decision. A link needs a verified target revision and evidence of the relationship. |
| Before ingestion | [Model a release-specific occurrence](https://github.com/CultureBotAI/RNATraitsMech/issues/2) | Private checks now separate sequence identity, family intervals, structural observations and measurements. A single-record replay does not qualify a source for bulk ingestion. Review each new source and coordinate system before expanding. |
| Before release | [Review rights and supplementary evidence](https://github.com/CultureBotAI/RNATraitsMech/issues/4) | Run the [release checks](https://github.com/CultureBotAI/RNATraitsMech/blob/main/curation/SOURCE_RIGHTS.md) at the candidate commit. The synthetic cell check leaves real assets subject to catalog review. Decide which outputs have clearance. |

## Questions for the curator

Compare the [current records](https://github.com/CultureBotAI/RNATraitsMech/tree/main/data/traits)
with the [proposed revisions](https://github.com/CultureBotAI/RNATraitsMech/pull/329)
and the [membership rules](DOMAIN.md). Only a named human reviewer can
accept a proposal under the [curation policy](CURATION.md#status).

| Proposal | What should qualify? |
|---|---|
| RNA tetraloop | Should all four loop positions count when some form hydrogen bonds? Would SO:0001008 then fit only as a related descriptor? |
| GNRA tetraloop | Do the loop boundaries and base choices establish membership even when the observed fold differs from a U-turn? |
| UNCG tetraloop | Does the pattern in a four-residue loop suffice when the turn is unknown? RM00029 records how the candidate was found. |
| RNA Z-turn | Should the class include a four-residue turn inside a longer hairpin loop, as in [Figure 3B](https://pmc.ncbi.nlm.nih.gov/articles/PMC5311481/#DASCENZORNA059097F3)? |
| AAUAAA hexamer | Does an exact sequence match qualify without evidence of RNA processing? |
| RNA-catalyzed ribonuclease P activity | Which experiments show catalysis by isolated RNA? Which establish cleavage at the correct 5′ leader boundary? |
| Invariant small-subunit rRNA nucleotide | Does the alignment establish identity across all sampled species at one homologous position? |

Use the decisions to guide expansion toward 25 proposed traits and ten
independent RNA–protein examples. Each example needs its own evidence.

## What stays compatible today

- [MechMaker 6fb92cb](https://github.com/monarch-initiative/mechmaker/tree/6fb92cb774b6c38cef8f3793a900775e22ad4723)
  supplies the LinkML record, validated writers, history, evidence checks,
  browser, exports and PR workflow. Copier records the X-Mech collection.
- The five axes follow [ProteinTraitsMech](https://github.com/CultureBotAI/proteintraitsmech/tree/43bcadc0d42e1f1b1f6c8e33c3294fe9cd528072).
  The [domain guide](DOMAIN.md) explains how the RNA categories and
  identifiers fit the shared model.
- The shared module in the template predates supplementary source locators.
  Both shared schemas match the [fleet manifest](https://github.com/CultureBotAI/culturebotai-claw/blob/1e99937d17560ce5e750aa01514573373af578d6/src/kg_microbe_governance/vendored_artifacts.json)
  at the revision recorded in `scripts/.vendored_canon_ref`. Tests check the
  SHA-256 digests offline. On template updates, compare those digests with
  the approved upstream revision before accepting regenerated files.
- [GitHub Pages](https://culturebotai.github.io/RNATraitsMech/) publishes
  trait summaries, citation links, guides and schemas. Source excerpts,
  pilot observations and data bundles stay outside the site.
- Fleet admission, submission of the draft registry entry and automatic
  curation remain separate decisions. The first export contains descriptor links.
  The SSSOM file stays empty until curators have evidence for a mapping.
