# Decisions and next steps

The pilot tests how to distinguish the definition of an RNA feature from
the evidence for a particular fold. A reviewer can start with the three
[proposed records](https://github.com/CultureBotAI/RNATraitsMech/tree/main/data/traits) and check the definitions against
the quoted passages. The GitHub issues below track decisions beyond the pilot.

| Priority | Decision | What would settle it |
|---|---|---|
| First | [Review the trait boundaries](https://github.com/CultureBotAI/RNATraitsMech/issues/3) | A person evaluates each definition, the scope of its evidence and the ontology binding. Next, test sequence-only, activity and comparative traits before expanding the categories. |
| First | [Prepare fleet enrollment](https://github.com/CultureBotAI/RNATraitsMech/issues/1) | Check the merged revision against the coordinator baseline, declare consumer decisions and coordinate any fleet-wide change of pins. Test one directed link against a real identifier at a fixed sibling revision. |
| Before ingestion | [Model a release-specific occurrence](https://github.com/CultureBotAI/RNATraitsMech/issues/2) | Show that an individual RNA, its family membership and a measured feature retain distinct identifiers, coordinates, evidence and source versions. Prove one dry run and one repeatable write. |
| Before release | [Review rights and supplementary evidence](https://github.com/CultureBotAI/RNATraitsMech/issues/4) | Verify redistribution terms and a reproducible source catalog. Test that a changed or unavailable asset fails validation. Review publication and registry metadata. |

## What stays compatible today

- [MechMaker 6fb92cb](https://github.com/monarch-initiative/mechmaker/tree/6fb92cb774b6c38cef8f3793a900775e22ad4723)
  supplies the LinkML record, validated writers, history, evidence checks,
  browser, exports and PR workflow. Copier records the X-Mech collection.
- The five axes follow [ProteinTraitsMech](https://github.com/CultureBotAI/proteintraitsmech/tree/43bcadc0d42e1f1b1f6c8e33c3294fe9cd528072).
  The [domain guide](DOMAIN.md) explains how the RNA categories and
  identifiers fit the shared model.
- The shared module in the template predates supplementary source locators.
  Both shared schemas match the [fleet manifest](https://github.com/CultureBotAI/culturebotai-claw/blob/eebaea9bbd7b5afbe68ec3f179378ad8c1bbc38f/src/kg_microbe_governance/vendored_artifacts.json)
  at the revision recorded in `scripts/.vendored_canon_ref`. Tests check the
  SHA-256 digests offline. On template updates, compare those digests with
  the approved upstream revision before accepting regenerated files.
- The project has local checks and a draft registry entry. Fleet admission,
  a registry submission, public Pages deployment and automatic curation
  remain separate decisions. The first export contains descriptor links.
  The SSSOM file stays empty until curators have evidence for a mapping.
