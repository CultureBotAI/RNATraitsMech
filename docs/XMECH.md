# X-Mech preparation

CLAW, the coordinator of the X-Mech fleet, lists RNATraitsMech as a
[preparation candidate](https://github.com/CultureBotAI/culturebotai-claw/blob/1e99937d17560ce5e750aa01514573373af578d6/src/kg_microbe_governance/candidates.json).
RNATraitsMech remains outside the fleet. The entry names the repository by ID
1511142660 and keeps all 29 shared capabilities inactive, with a reason for
each. [Issue 1](https://github.com/CultureBotAI/RNATraitsMech/issues/1) and
[CLAW's tracker](https://github.com/CultureBotAI/culturebotai-claw/issues/1512)
follow the remaining decisions.

## Shared files

CLAW owns 19 files in this repository: two schemas, the ID and label
validator with its tests, the record review tools, the research contract, the
backlog prompt, three workflows with their scripts, and the checker itself.
Each is byte-identical to CLAW at the commit in
`scripts/.vendored_canon_ref`. To change one, change it in CLAW and move the
pin in a reviewed pull request.

```sh
just check-vendored-sync
```

This compares the files over the network. The `vendored-sync` workflow runs
the same check on every pull request. Lint and Dependabot skip these files.

The [local review profile](record-review-profile.md) connects the native
review skill and its rubrics to the shared review format. Fleet execution
remains disabled. [Workflows](WORKFLOWS.md#shared-with-the-fleet) describes
the shared workflows.

## Check against a local CLAW checkout

The [template proposal](https://github.com/CultureBotAI/RNATraitsMech/blob/main/registry/preparation/mech-template.json)
defers 15 of CLAW's template components and marks one inapplicable. To check
it, use an isolated, trusted checkout of
[CLAW at the pinned commit](https://github.com/CultureBotAI/culturebotai-claw/tree/1e99937d17560ce5e750aa01514573373af578d6)
and its Python environment. The checkout also needs CLAW's baseline source
commit, which a plain clone lacks:

```sh
git -C "$CLAW" fetch origin refs/pull/1513/head
just verify-preparation "$CLAW" "$CLAW/.venv/bin/python"
```

This confirms that the pin is on CLAW's main branch, runs CLAW's baseline
verifier, checks the template proposal, confirms that CLAW registers the
candidate and that the paths it names exist here, and compares the shared
files with the checkout's Git objects. Run it whenever the pin moves: the
hosted check cannot tell whether a pinned commit was merged. It uses the RNA checkout selected by
`RNATRAITSMECH_ROOT` when set, as `just verify-protein-lead` does. Clear it to
check the current worktree. The Git lookups ignore inherited repository
settings such as `GIT_DIR`.

These native behaviors still need a decision before CLAW enables the matching
capability:

| Decision | Native behavior and next check |
|---|---|
| Writers and history | Exercise `new-record`, `add-evidence`, `fill-titles` and `new-history` through the coordinator's writer audit. Preserve the dry runs, record events and session files. |
| Terms and evidence | `just qc` checks cached bindings. `just qc-full` also checks terms, excerpts and cached titles. Preserve the distinction between the broad SO label and the more specific GNRA name. |
| Review | Only a named human can approve a record. Saving a structured review leaves each proposal's status unchanged. |
| Licensing | Keep the code under BSD-3-Clause and original data under CC BY 4.0. Shared schemas retain their own licenses. [Issue 4](https://github.com/CultureBotAI/RNATraitsMech/issues/4) covers reuse decisions for other sources. |
| Exports | The local KGX projection carries proposal status. Test SSSOM with an evidenced mapping before activating fleet exports. |

## Check one directed lead

```sh
just verify-protein-lead "$PROTEINTRAITSMECH_ROOT"
```

The [RNA tetraloop](https://github.com/CultureBotAI/RNATraitsMech/blob/main/data/traits/rna_tetraloop.yaml)
definition and an exact synonym of
[RNA stem-loop binding](https://github.com/CultureBotAI/proteintraitsmech/blob/3f829ae397431b4c7fdf92f5606a72ae82527e51/data/traits/function/molecular_function/go/rna-stem-loop-binding-go0035613.yaml)
both use the word *hairpin*. This gives a curator a reason to inspect
`GO:0035613`. The shared terminology alone cannot establish a binding event,
an equivalence or a causal mechanism.

The fixture in `tests/data/protein_lead.yaml` uses a test-only subclass of
`CrossCorpusLink`. The check reads the blob at the specified full commit,
verifies its SHA-256 digest and checks the identifier and terminology.
It ignores edits in the sibling checkout. A new upstream commit leaves
the historical check reproducible. Changing the fixture to a different
commit requires reviewing the target bytes and updating the expected pin.
The normal test suite uses a minimal projection and exercises rejection of
missing targets, stale pins and unsupported relations. No lead enters a
trait record or an export.

## Next decision

Fleet admission is a separate decision in
[CLAW's tracker](https://github.com/CultureBotAI/culturebotai-claw/issues/1512).
It replaces the candidate entry with a fleet entry and enables a capability
only where the native check supports it. MechRegistry submission and
deployment each need their own decision.
