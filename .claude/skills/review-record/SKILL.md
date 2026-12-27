---
name: review-record
description: >-
  Audit one RNATraitsMech record, or a pull request that changes records,
  without editing anything. Use when asked to review, check, audit or assess
  an RNA trait record or a curation pull request. Return findings to the requester.
---

# Review a record

Read only. The output is a list of findings, each with a location and a
reason. Fixes belong to `curate-record`, in a separate step, when asked.

## Checks, in order

1. **Machine checks.** `just validate data/traits/<stem>.yaml`. Every
   error is a finding. A clean run proves the citations exist, the quotes are
   exact and the terms are real. It proves nothing else.
2. **Scope.** Is this one RNA trait by the rules in `docs/DOMAIN.md`?
   Is it a duplicate of another record?
3. **Quote fit.** For each evidence item, read the snippet against the claim
   it is attached to. A real quote under the wrong claim passes validation and
   is still wrong. This is the check machines cannot do.
4. **Term fit.** Is each bound term the most specific accurate one? Is a
   broad binding explained in `notes`?
5. **Direction.** Does `supports` match what the quote says?
6. **Description.** Take each fact the `description` states (a date, a
   place, a use, a number). Each needs a quote: in `description_evidence`,
   or in the section that states the same fact. A fact with neither is an
   `error`, even when it is true.
7. **Gaps.** What does the record claim with no evidence? What is missing
   that the sources would support?
8. **Graph.** Does each edge say something the evidence supports? Are
   there leaps where an intermediate step is known and omitted?

## Output

Report the location, finding, severity (`error`, `warning`, `note`) and evidence
in a table. Give a recommendation and identify any checks you could not run.
Only a human can accept a record as `REVIEWED`.

If explicitly asked to retain the review, use `docs/record-review-profile.md`
and `docs/record-reviews.md` in a separate save step. Capture the inputs
before assessing them. Do not append a curation event or change the record
merely because a review was saved.
