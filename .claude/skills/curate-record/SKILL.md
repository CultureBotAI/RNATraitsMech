---
name: curate-record
description: >-
  Create or improve one RNATraitsMech RNA trait record end to end:
  scaffold, research, bind terms, quote evidence, validate, record history.
  Use when asked to add, curate, fill in, expand or fix a RNA trait
  record in data/traits/. Not for read-only audits (use review-record)
  or for schema changes (use extend-schema).
---

# Curate one RNA trait record

A record is one RNA trait. Read `docs/DOMAIN.md` first if you have
not this session. It says what counts as a record and what does not.

## 1. Find or scaffold the record

```bash
ls data/traits/ | grep -i <word>
just new-record --name "<name>" --description "<definition>" --trait-axis STRUCTURE --trait-category STRUCT_SECONDARY --curator "<harness>" --model "<model-id>"
```

The record's other top-level slots are flags named for them, read from the
schema (`just new-record --help` lists them). Each slot the schema requires is
a required flag; an enum's flag takes only its values. A domain rule that
needs a value at the start (one slot that requires another) is checked when
the record is written, so pass every flag it needs.

Select the axis and category from the definition. Check the dry run before
adding `--apply`. Leave out `--id` to mint a stable `rnatraitsmech:<uuid>`.
Keep external identifiers in descriptors or evidenced mappings.

Check for duplicates by id and by synonym before creating anything.

## 2. Research

Gather sources before writing. For each source you intend to cite:

```bash
just fetch-reference PMID:<n>
```

Read what came back. If only the abstract is cached, you may quote only the
abstract. A claim you cannot tie to fetched text is not written. It becomes a
`KNOWLEDGE_GAP` discussion.

## 3. Write

Work section by section. For every descriptor:

- `preferred_term`: your words, as specific as the evidence allows.
- `term`: the ontology binding, found with the `ontology-terms` skill. Leave
  it out rather than guess.
- `evidence`: one or more items, added with `just add-evidence` (see the
  `evidence-references` skill). It fetches the source, checks the quote,
  fills the title and logs the change, so no one hand-writes evidence YAML.

For the mechanism graph: one node per causal step, named uniquely. Edges go
from cause to effect, and each `downstream.target` names a node in this
record. Put evidence on the edge when it supports the link and not just the
node.

Write the `description` last, from what the sections and sources say: two
or three sentences a newcomer can read. Every fact in it needs a quote.
Quote it at the description, where no section states the fact with
evidence already:

```bash
just add-evidence data/traits/<stem>.yaml --at description --ref PMID:<n> --snippet "..."
```

A fact you cannot quote does not go in the description.

Set `status: PROPOSED` when the record is complete and valid. Never
`REVIEWED`.

## 4. Validate

```bash
just fill-titles data/traits/<stem>.yaml --apply   # titles from the cache, for items written by hand
just validate data/traits/<stem>.yaml
```

`fill-titles` lists any reference that is not cached yet. Fetch it with
`just fetch-reference` and run it again.

Fix every error. Do not change a correct term to silence a lookup outage.
Do not weaken a quote to make it pass. Find the real text.

## 5. Record

Append one event to the record's `curation_history`:

```yaml
  - timestamp: "<ISO-8601 UTC>"
    curator: <harness or login>
    llm_assisted: true
    model: <model-id>
    action: EDIT
    description: <what changed, one or two sentences>
```

Then one history record for the session:

```bash
just new-history --kind record --slug <stem> --event EDIT --outcome changed \
  --summary "..." --details "..." --actor <harness> --agent-tool <harness> \
  --model <model-id> --apply
```

## 6. Hand off

Run `just qc`. Open a pull request with the record, the history record, and
any new term files under `cache/`. Keep `references_cache/` private. List in the pull
request what you could not source.
