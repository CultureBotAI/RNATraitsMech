# Curation inputs

The [source queue](source_queue.tsv) is the single authority for rank and
status, with one row per source. See [curation progress](PROGRESS.md) for
priority groups, the active pilot and what to check before moving on.

| Column | Meaning |
|---|---|
| `rank` | Lower numbers have higher priority. Read with `status` to choose the next source. |
| `source` | Name. |
| `url` | Landing page or API. |
| `kind` | `literature`, `database`, `knowledge_base`, `ontology`, `dataset`. |
| `license` | SPDX id or a short phrase. Unknown is written `UNKNOWN`, never guessed. |
| `status` | `CANDIDATE`, `EVALUATING`, `ADOPTED`, `REJECTED`. |
| `notes` | What it gives, what it costs, why the rank. |

Mark a source `ADOPTED` in the pull request that adds code or a documented
procedure using it. Adoption takes effect when that pull request merges.
The `source-queue` skill guides triage.

Read the [first source survey](../research/rna-trait-sources-round1.md)
for sample records, terms and the reason for each priority. A license
applies to the named data product. Check reuse rights separately for each
linked article or third-party file.
Rfam motifs and families have separate rows because they answer different
questions about a trait.
