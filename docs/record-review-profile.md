# Reviewing an RNA trait

The [review skill](https://github.com/CultureBotAI/RNATraitsMech/blob/main/.claude/skills/review-record/SKILL.md)
uses the [domain definitions](DOMAIN.md) and [curation rules](CURATION.md).
The reviewer reports findings to the requester by default. Leave the record,
its status and its history unchanged during review.

## What to inspect

Use the original YAML file under `data/traits/` as the review target. Use its
local class ID and repository-relative path. Include the record schema,
relevant source metadata and both rubrics as context when they inform a
judgment. Generated pages and exports reflect the record. Correct the YAML
or its renderer in a separate change if needed.

Run `just validate <file>` for each target. Record what ran and whether the
checks used cached evidence. Flag unavailable sources and unresolved terms.
Check that a quoted passage establishes the specific claim. In particular,
a sequence match cannot establish that someone observed a particular fold.
A molecular function and an organism phenotype require separate evidence.

## Retaining a review

Only when asked to save a review, follow the [shared review procedure](record-reviews.md).
Use the repository's Python environment. Prepare a target list as described
in that procedure, then capture the current inputs before assessing them.

```sh
uv run python scripts/record_review.py inspect --targets .temp/review-targets.yaml \
  --input docs/DOMAIN.md --input docs/CURATION.md \
  --input src/rnatraitsmech/schema/rnatraitsmech.yaml
```

Preserve the input hashes from the inspection. Use the helper's
`validate`, `save` and `check` commands to retain findings and evidence in
the structured review bundle. A saved review never changes scientific status.
Only a human can accept a proposal as `REVIEWED` under the
[status rules](CURATION.md#status).
