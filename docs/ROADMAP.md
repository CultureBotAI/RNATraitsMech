# Decisions and next steps

The pilot tests how to distinguish the definition of an RNA feature from
the evidence for a particular fold. A reviewer can start with the
[proposed records](https://github.com/CultureBotAI/RNATraitsMech/tree/main/data/traits) and check the definitions against
the quoted passages. The [source integration log](https://github.com/CultureBotAI/RNATraitsMech/blob/main/curation/PROGRESS.md)
tracks the procedures tested so far and the next sources to check.

| Priority | Decision | What would settle it |
|---|---|---|
| First | [Review the trait boundaries](https://github.com/CultureBotAI/RNATraitsMech/issues/3) | A person evaluates each definition, the scope of its evidence and the ontology binding. Next, test sequence-only, activity and comparative traits before expanding the categories. |
| First | [Prepare fleet enrollment](https://github.com/CultureBotAI/RNATraitsMech/issues/1) | The [shared files](XMECH.md) are installed, and [CLAW pull request 1529](https://github.com/CultureBotAI/culturebotai-claw/pull/1529) admits the project for those files only. Each further capability needs its own decision. |
| Before ingestion | [Model a release-specific occurrence](https://github.com/CultureBotAI/RNATraitsMech/issues/2) | Private checks now separate sequence identity, family intervals, structural observations and measurements. A single-record replay does not qualify a source for bulk ingestion. Review each new source and coordinate system before expanding. |
| Before release | [Review rights and supplementary evidence](https://github.com/CultureBotAI/RNATraitsMech/issues/4) | Run the [release checks](https://github.com/CultureBotAI/RNATraitsMech/blob/main/curation/SOURCE_RIGHTS.md) at the candidate commit. The synthetic cell check leaves real assets subject to catalog review. Decide which outputs have clearance. |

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
