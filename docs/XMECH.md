# X-Mech preparation

On 2026-12-25 the [merged pilot](https://github.com/CultureBotAI/RNATraitsMech/tree/873e12a32849eeae15c01238328cab8fa481c2bb)
matched the coordinator's shared history and evidence schemas byte for byte.
RNATraitsMech remains outside the fleet. [Issue 1](https://github.com/CultureBotAI/RNATraitsMech/issues/1)
tracks the upstream decision.

## Compare the candidate with CLAW

The [candidate proposal](https://github.com/CultureBotAI/RNATraitsMech/blob/main/registry/preparation/candidates.json)
identifies the public repository by ID 1511142660 and the inspected main commit.
All 29 capabilities remain inactive. The
[template proposal](https://github.com/CultureBotAI/RNATraitsMech/blob/main/registry/preparation/mech-template.json)
defers 15 components and marks one inapplicable. Both files live outside the
active workflow configuration.

Use an isolated, trusted checkout of
[CLAW at eebaea9](https://github.com/CultureBotAI/culturebotai-claw/tree/eebaea9bbd7b5afbe68ec3f179378ad8c1bbc38f)
and its Python environment. The checkout needs the retained baseline source
commit `ac8669f11fdef49fc44f30c8dc48f87590a5340a`. The RNA checkout needs
the merged pilot commit above. Run from the RNATraitsMech root.

```sh
just verify-preparation "$CLAW" "$CLAW/.venv/bin/python"
```

Both commands use the RNA checkout selected by `RNATRAITSMECH_ROOT` when
set. Clear it to check the current worktree. The Git lookups ignore
inherited repository settings such as `GIT_DIR`.

The preparation check runs CLAW's baseline verifier, checks the component
list and reads both proposals as UTF-8 without a byte order mark. CLAW's
packaged loader checks the combined registry in memory for conflicts with
existing fleet members and reserved identities.
It compares the two local schema copies and their merged versions against
the governed digests. Baseline 1.1.0 covers 63 sources. Of the 19 universal
artifacts, two matched and 17 await preparation, including review tools,
validators and workflows with merge authority. The command lists a path
as pending only if it is absent from both the pilot and the selected checkout.
It stops if a new governed file appears locally before preparation.

| Decision | Native behavior and next check |
|---|---|
| Writers and history | Exercise `new-record`, `add-evidence`, `fill-titles` and `new-history` through the coordinator's writer audit. Preserve the dry runs, record events and session files. |
| Terms and evidence | `just qc` checks cached bindings. `just qc-full` also checks terms, excerpts and cached titles. Preserve the distinction between the broad SO label and the more specific GNRA name. |
| Review | Only a named human can approve a record. The three examples remain proposed. |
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

Follow the [coordinator preparation procedure](https://github.com/CultureBotAI/culturebotai-claw/blob/eebaea9bbd7b5afbe68ec3f179378ad8c1bbc38f/docs/guides/PREPARATION_CANDIDATES.md).
Recheck the repository identity and published heads. Submit the proposed
identity and tests to CLAW for review, then refresh its baseline. After
publication, preview candidate sync and inspect each new artifact before
changing any pin. A later admission, MechRegistry submission and deployment
each require a separate decision.
