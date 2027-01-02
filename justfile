# RNATraitsMech: RNA traits and their evidence
#
# These recipes are the repository's real interface. CI calls recipes, not
# inlined shell. `just qc` is the one executable definition of green.

set positional-arguments := true

slug := "rnatraitsmech"
schema := "src/rnatraitsmech/schema/rnatraitsmech.yaml"
history_schema := "src/rnatraitsmech/schema/history.yaml"
record_class := "RNATraitRecord"
records := "data/traits"
oak_config := "conf/oak_config.yaml"
ref_config := ".linkml-reference-validator.yaml"

# In a git worktree with no .venv of its own, recipes use the primary
# checkout's environment, so each worktree does not build its own. Only while
# pyproject.toml and uv.lock match the primary's: a branch that changes
# dependencies needs its own (`just install` there). The shared environment is
# never synced from here, and the worktree's own src/ is imported first.
shared_env := ```
    common="$(git rev-parse --path-format=absolute --git-common-dir 2>/dev/null)" || exit 0
    [ "$common" != "$(git rev-parse --path-format=absolute --git-dir)" ] || exit 0
    primary="$(dirname "$common")"
    same() { if [ -e "$1" ]; then cmp -s "$1" "$2"; else [ ! -e "$2" ]; fi; }
    if [ ! -d .venv ] && [ -d "$primary/.venv" ] \
        && same pyproject.toml "$primary/pyproject.toml" && same uv.lock "$primary/uv.lock"; then
        echo "$primary/.venv"
    fi
```
export UV_PROJECT_ENVIRONMENT := env("UV_PROJECT_ENVIRONMENT", if shared_env != "" { shared_env } else { ".venv" })
export UV_NO_SYNC := env("UV_NO_SYNC", if shared_env != "" { "1" } else { "false" })
export PYTHONPATH := if shared_env != "" { justfile_directory() / "src" + if env("PYTHONPATH", "") != "" { ":" + env("PYTHONPATH") } else { "" } } else { env("PYTHONPATH", "") }

default:
    @just --list --unsorted

# Install the package and dev tools. In a worktree that shares the primary
# checkout's environment, this does nothing: install there instead.
install:
    #!/usr/bin/env bash
    set -euo pipefail
    if [ -n "{{shared_env}}" ]; then
        echo "This worktree uses {{shared_env}}; run just install in the primary checkout."
        exit 0
    fi
    uv sync --extra dev

# ---------------------------------------------------------------- validation

# Full validation of one record: closed schema, ontology terms, identity,
# verbatim quotes. Network on first use of a term or reference; cached after.
validate file:
    uv run python -m {{slug}}.validate "$1"
    @just validate-terms "$1"
    @just check-identity "$1"
    @just validate-references "$1"

# Closed-schema validation of one record. Unknown fields are errors.
validate-schema file:
    uv run python -m {{slug}}.validate "$1"

# Every bound CURIE exists, sits under its enum root, and carries its real label.
validate-terms *files:
    uv run python -m {{slug}}.termcheck validate-data "$@" -s {{schema}} -t {{record_class}} --labels -c {{oak_config}}

# Same, from the term cache only. Never touches the network.
validate-terms-offline *files:
    uv run python -m {{slug}}.termcheck validate-data "$@" -s {{schema}} -t {{record_class}} --labels -c {{oak_config}} --offline

# Check the citations first so the title checks see even newly fetched sources.
validate-references *files:
    uv run linkml-reference-validator validate data "$@" --schema {{schema}} --target-class {{record_class}} --config {{ref_config}} --no-full-text
    uv run python -m {{slug}}.validate "$@"

# Closed-schema validation of every record.
validate-all:
    uv run python -m {{slug}}.validate

# Term validation of every record (network on first run).
validate-terms-all:
    find {{records}} -name '*.yaml' -exec just validate-terms {} +

# Check every record against committed labels and enum memberships.
validate-terms-offline-all:
    find {{records}} -name '*.yaml' -exec just validate-terms-offline {} +

# Record ids follow the identity enum's rule: direct children only, or not
# the root itself, when the schema says so. linkml-term-validator ignores
# is_direct, so this asks the ontology for each id's parents (network).
check-identity *files:
    uv run python -m {{slug}}.terms check-identity "$@"

# Reference validation of every record (network on first run).
validate-references-all:
    find {{records}} -name '*.yaml' -exec just validate-references {} +

# Terms and quotes for some records, for CI on the records a PR changed.
# Cache-first; does not download full text. If the ontology service does not
# answer (exit 2), the terms are checked against the committed cache instead.
validate-changed *files:
    #!/usr/bin/env bash
    set -uo pipefail
    uv run python -m {{slug}}.termcheck validate-data "$@" -s {{schema}} -t {{record_class}} --labels -c {{oak_config}}
    rc=$?
    if [ "$rc" -eq 2 ]; then
        echo "::warning title=Ontology service unreachable::Checking terms against the committed cache only."
        uv run python -m {{slug}}.termcheck validate-data "$@" -s {{schema}} -t {{record_class}} --labels -c {{oak_config}} --offline
        rc=$?
        if [ "$rc" -ne 0 ]; then
            echo "::error title=Terms not checked::The ontology service is down and some terms are not in cache/. Run 'just validate FILE' locally and commit cache/, or re-run this job later."
        fi
    fi
    [ "$rc" -eq 0 ] || exit "$rc"
    uv run python -m {{slug}}.terms check-identity "$@"
    rc=$?
    if [ "$rc" -eq 2 ]; then
        echo "::warning title=Identity not checked::The ontology service did not answer. Run 'just check-identity' locally."
    elif [ "$rc" -ne 0 ]; then
        exit "$rc"
    fi
    just validate-references "$@"

# Every full_text_request, triaged against references_cache/: resolved, read,
# refetch, needs access. Offline; --refetch retries the open-access fetch.
full-text-requests *args:
    uv run python -m {{slug}}.fulltext "$@"

# Fetch a reference into references_cache/ and print it. Read it before quoting it.
fetch-reference ref:
    uv run linkml-reference-validator lookup "$1" --config {{ref_config}}

# Search an ontology. Give an OAK adapter, or a prefix to use the one
# conf/oak_config.yaml gives it: `just search-term GO "cell wall organization"`
search-term adapter query:
    #!/usr/bin/env bash
    set -euo pipefail
    a="$1"; [[ "$a" == *:* ]] || a="$(uv run python -m {{slug}}.terms adapter "$a")"
    # A failed BioPortal request prints its URL, which holds the API key.
    uv run runoak -i "$a" search "$2" 2>&1 | sed -E 's/(apikey=)[^&[:space:]]+/\1***/g'

# Show one term: `just term-info GO GO:0071555` (a prefix or an OAK adapter)
term-info adapter curie:
    #!/usr/bin/env bash
    set -euo pipefail
    a="$1"; [[ "$a" == *:* ]] || a="$(uv run python -m {{slug}}.terms adapter "$a")"
    # A failed BioPortal request prints its URL, which holds the API key.
    uv run runoak -i "$a" info "$2" 2>&1 | sed -E 's/(apikey=)[^&[:space:]]+/\1***/g'

# is-a ancestors of a term, through its prefix's adapter: `just term-ancestors ENVO:00000051`
term-ancestors curie:
    uv run python -m {{slug}}.terms ancestors "$1"

# Direct is-a parents of a term: `just term-parents VBO:0009093`
term-parents curie:
    uv run python -m {{slug}}.terms parents "$1"

# Does a term sit under a root? `just term-under GO:0015979 GO:0008150`
term-under curie root:
    uv run python -m {{slug}}.terms check "$1" --root "$2"

# ---------------------------------------------------------------- curation

# Scaffold a record. Dry-run by default; --apply writes it. Without --id the
# id is minted, {{slug}}:<uuid>. The record's other slots are flags read from
# the schema, required where the schema requires them: `just new-record --help`.
# `just new-record --name "Example" --apply`
new-record *args:
    uv run python -m {{slug}}.records new "$@"

# Add an evidence item to a record: fetches the source, checks the quote,
# fills the title, logs the change. Dry run unless --apply.
# `just add-evidence data/.../x.yaml --at measurements[0] --ref PMID:123 --snippet "..." --apply`
add-evidence file *args:
    uv run python -m {{slug}}.evidence "$@"

# Fill missing reference_title values from references_cache/. No network.
# Dry run unless --apply. `just fill-titles` for every record, or name files.
fill-titles *args:
    uv run python -m {{slug}}.titles "$@"

# Start the schema from an existing one: a LinkML schema, or another format
# through schema-automator (--from json-schema, owl, xsd, ...). Copy mode by
# default; --mode reference imports it unchanged. Dry run unless --apply.
# `just import-schema https://.../schema.yaml --record-class Sample`
import-schema *args:
    uv run python -m {{slug}}.schema_import "$@"

# Run a conversion script, which reads an existing knowledge base and writes
# DRAFT records through validation. Dry run unless --apply; --limit 5 for a trial.
# `just convert scripts/convert_old_kb.py --limit 5`
convert script *args:
    uv run python "$@"

# Scaffold a repository-level history record under history/. Dry-run unless --apply.
# `just new-history --kind record --slug example --event CREATE --outcome changed --summary "..." --details "..."`
new-history *args:
    uv run python -m {{slug}}.history new "$@"

# Validate history records against the vendored history schema.
validate-history target="history":
    uv run python -m {{slug}}.history validate "$1"

# Corpus statistics.
report *args:
    uv run python -m {{slug}}.report "$@"

# Completeness score per record, lowest first; or what one record lacks.
compliance *files:
    uv run python -m {{slug}}.compliance "$@"

# Load the records into a running database named in conf/load.yaml, through
# linkml-store, and count them back. `just load mongodb`, `just load neo4j --replace`.
load *args:
    uv run python -m {{slug}}.load "$@"

# Export the records in the formats conf/export.yaml names, into build/export/,
# and read each file back. `just export --list` shows the formats.
export *args:
    uv run python -m {{slug}}.export "$@"

# Create or update the GitHub labels listed in .github/labels.yaml.
labels *args:
    uv run --no-project --with pyyaml python .github/scripts/sync_labels.py "$@"

# ---------------------------------------------------------------- docs

# Build the documentation site into site/ (strict: a broken link fails).
docs-build:
    uv run python -m {{slug}}.docs build

# Serve the documentation at http://127.0.0.1:8000 while you edit.
docs-serve:
    uv run python -m {{slug}}.docs serve

# Check conf/site.yaml and report the text contrast of the chosen colors.
site-check:
    uv run python -m {{slug}}.site check

# ---------------------------------------------------------------- site

# Render the record browser into pages/ to look at locally. Not committed:
# `just docs-build` renders it fresh into the site.
render:
    uv run python -m {{slug}}.render

# ---------------------------------------------------------------- code

# Run the test suite
test *args:
    uv run pytest "$@"

# Lint. Schema warnings print but do not fail; the vendored module carries some.
lint:
    uv run ruff check .
    uv run linkml-lint --config .linkmllint.yaml --ignore-warnings {{schema}}

# Auto-fix lint findings
lint-fix:
    uv run ruff check --fix .

# Generate Pydantic classes from the schema into build/
gen-python:
    mkdir -p build
    uv run gen-pydantic {{schema}} > build/{{slug}}_pydantic.py

# ---------------------------------------------------------------- gates

# The authoritative offline gate. CI runs the same script.
qc:
    uv run python -m {{slug}}.qc

# qc plus the network gates: terms and references for every record.
qc-full:
    uv run python -m {{slug}}.qc --network

# Rebuild and inspect one clean commit locally. Never publishes.
check-release revision registry:
    uv run python -m scripts.adhoc.check_release "$1" "$2"

# Exercise only the pinned, isolated supplement candidate on synthetic bytes.
qualify-supplement *args:
    UV_NO_SYNC=false uv run --script scripts/adhoc/qualify_supplement.py "$@"

# Verify a test-only curation lead against an immutable ProteinTraitsMech Git object.
verify-protein-lead checkout:
    uv run python -m scripts.adhoc.verify_protein_lead "$1"

# Resolve a single pinned hairpin from local Atlas and wwPDB files. Dry-run unless --apply.
verify-atlas-loop *args:
    uv run python -m scripts.adhoc.verify_atlas_loop "$@"

# Compare one Rfam interval to its ENA record and RNAcentral entry. Dry-run unless --apply.
verify-family-interval *args:
    uv run python -m scripts.adhoc.verify_family_interval "$@"

# Preview, verify or persist one private RNAcentral and Rfam occurrence.
verify-family-occurrence *args:
    uv run python -m scripts.adhoc.verify_family_occurrence "$@"

# Compare one species-level RNA type with accession fields across RNAcentral mappings.
verify-srpdb-type:
    uv run python -m scripts.adhoc.verify_srpdb_type

# Check one GO activity against pinned private primary evidence. Dry-run unless --apply.
verify-go-activity *args:
    uv run python -m scripts.adhoc.verify_go_activity "$@"

# Verify one RMDB measurement and reject a name-only join. Dry-run unless --apply.
verify-rmdb-measurement *args:
    uv run python -m scripts.adhoc.verify_rmdb_measurement "$@"

# Compare two pinned deposits with the duplicated article description. Read-only.
verify-rmdb-attribution:
    uv run python -m scripts.adhoc.verify_rmdb_attribution

# Check one GENCODE 50 transcript-to-feature association, offline.
verify-polya *args:
    uv run python -m scripts.adhoc.verify_polya "$@"

# Compare GENCODE transcript models and a separate PolyA track, offline.
verify-gencode *args:
    uv run python -m scripts.adhoc.verify_gencode "$@"

# Distinguish two pinned MODOMICS chemical forms in a private lookup.
verify-modomics *args:
    uv run python -m scripts.adhoc.verify_modomics "$@"

# Check a single RNA3DB cluster against two archived PDB entries.
verify-rna3db *args:
    uv run python -m scripts.adhoc.verify_rna3db "$@"

# Extract one private bpRNA catalogue row from the pinned archive range on stdin.
extract-bprna-row *args:
    uv run python -m scripts.adhoc.extract_bprna_row "$@"

# Check one bpRNA-1m annotation against the primary citation for PDB 1AM0.
verify-bprna *args:
    uv run python -m scripts.adhoc.verify_bprna "$@"

# Compare private bpRNA length metadata with the January 2017 PDB archive.
verify-bprna-length *args:
    uv run python -m scripts.adhoc.verify_bprna_length "$@"

# Extract one private bpRNA loader or input row from a verified ZIP range.
extract-bprna-citation *args:
    uv run python -m scripts.adhoc.extract_bprna_citation "$@"

# Check the bpRNA_PDB_9 citation fields without executing the archived loader.
verify-bprna-citation *args:
    uv run python -m scripts.adhoc.verify_bprna_citation "$@"

# Compare a mature accession with its precursor annotations in each species.
verify-mirgenedb *args:
    uv run python -m scripts.adhoc.verify_mirgenedb "$@"

# Compare the human MIR-1 P1 star with the miRBase 5p annotation.
verify-mir1-5p *args:
    uv run python -m scripts.adhoc.verify_mir1_5p "$@"

# Check one published oRNAment interval across two transcript isoforms.
verify-ornament *args:
    uv run python -m scripts.adhoc.verify_ornament "$@"

# Test all visible V1 display coordinates and verify the prospective reference only.
verify-ornament-origins *args:
    uv run python -m scripts.adhoc.verify_ornament_origins "$@"

# Preview the fixed V1 search. Network access requires an explicit flag.
query-ornament-v1 *args:
    uv run python -m scripts.adhoc.query_ornament_v1 "$@"

# Verify the ATtRACT pilot against the authors' RNAcompete report.
verify-attract *args:
    uv run python -m scripts.adhoc.verify_attract "$@"

# Cross-check three manual catalogue lookups against private primary sources.
verify-catalogue-sources *args:
    uv run python -m scripts.adhoc.verify_catalogue_sources "$@"

# Check the 2QWY chain identifiers and search published family assignments.
verify-sam-ii-family *args:
    uv run python -m scripts.adhoc.verify_sam_ii_family "$@"

# Verify the UniProt reference segment and both partners of a deposited RNA complex.
verify-uniprot-example *args:
    uv run python -m scripts.adhoc.verify_uniprot_example "$@"

# Compare the complete RNAcompete RBFOX1 insert with the displayed UniProtKB sequence.
verify-rnacompete-protein *args:
    uv run python -m scripts.adhoc.verify_rnacompete_protein "$@"

# Validate a private RNA–protein example and reject a preference as pair evidence.
verify-partner-example *args:
    uv run python -m scripts.adhoc.verify_partner_example "$@"

# Reconcile the deposited 1CVJ partners and coordinate coverage for one private example.
verify-pabpc1-example *args:
    uv run python -m scripts.adhoc.verify_pabpc1_example "$@"

# Check the U1A hairpin and the differences between the construct and its reference.
verify-u1a-example *args:
    uv run python -m scripts.adhoc.verify_u1a_example "$@"

# Reconcile Nova-2 KH3 with the deposited hairpin, keeping the extra residue separate.
verify-nova2-example *args:
    uv run python -m scripts.adhoc.verify_nova2_example "$@"

# Check PUM1 repeat boundaries, their annotation sources and one deposited RNA pair.
verify-pum1-example *args:
    uv run python -m scripts.adhoc.verify_pum1_example "$@"

# Check one new diffraction experiment and the earlier search model it used.
verify-pum1-erk2-example *args:
    uv run python -m scripts.adhoc.verify_pum1_erk2_example "$@"

# Compare the yeast Puf4 deposit with the primary report and its reference protein.
verify-puf4-example *args:
    uv run python -m scripts.adhoc.verify_puf4_example "$@"

# Compare the historical 3BX2 snapshots and verify the reviewed supplement digest.
verify-puf4-archive:
    uv run python -m scripts.adhoc.verify_puf4_archive

# Verify both copies of the modified box C/D RNA and its archaeal protein partner.
verify-l7ae-example *args:
    uv run python -m scripts.adhoc.verify_l7ae_example "$@"

# Reconcile two selenomethionines in the S8 complex with the 16S RNA fragment.
verify-s8-example *args:
    uv run python -m scripts.adhoc.verify_s8_example "$@"

# Check both synthetic 5S RNA strands, the reported duplex and L25.
verify-l25-example *args:
    uv run python -m scripts.adhoc.verify_l25_example "$@"

# Verify 6DNH and its bound motif counterexample without releasing source sequences.
verify-aauaaa-example *args:
    uv run python -m scripts.adhoc.verify_aauaaa_example "$@"

# Verify the bound 8E3I variant against its own full text and protein references.
verify-auuaaa-example *args:
    uv run python -m scripts.adhoc.verify_auuaaa_example "$@"

# Verify two CFIm25 crystals as one study with a shared reference.
verify-cfim25-example *args:
    uv run python -m scripts.adhoc.verify_cfim25_example "$@"

# Screen three candidate deposits without writing or counting a new example.
screen-partner-candidates:
    uv run python -m scripts.adhoc.screen_partner_candidates

# Replay thirteen studies and compare their saved observations without writing.
verify-partner-series:
    uv run python -m scripts.adhoc.verify_partner_series

# Compare the shared files with CLAW at the commit in scripts/.vendored_canon_ref (network).
check-vendored-sync:
    bash scripts/check_vendored_sync.sh

# Read an isolated CLAW source checkout with its own Python environment.
verify-preparation checkout interpreter:
    PYTHONPATH="$1/src:$1:$PWD/src" "$2" -B scripts/adhoc/verify_preparation.py

# ---------------------------------------------------------------- worktrees

# Start work on a new branch in its own worktree, made from origin's default
# branch, under ~/worktrees/<repository>/ (or $MECH_WORKTREES). The primary
# checkout stays on the default branch.
worktree branch:
    #!/usr/bin/env bash
    set -euo pipefail
    primary="$(dirname "$(git rev-parse --path-format=absolute --git-common-dir)")"
    base="$(git symbolic-ref --quiet --short refs/remotes/origin/HEAD || echo origin/main)"
    dest="${MECH_WORKTREES:-$HOME/worktrees}/$(basename "$primary")/${1//\//-}"
    git fetch --quiet origin "${base#origin/}"
    git worktree add --no-track -b "$1" "$dest" "$base"
    echo "Worktree for $1: $dest"

# Remove worktrees, and their branches, once pushed and then merged into
# origin's default branch or deleted on origin. Keeps any with uncommitted
# work, and any branch never pushed.
worktree-clean:
    #!/usr/bin/env bash
    set -euo pipefail
    primary="$(dirname "$(git rev-parse --path-format=absolute --git-common-dir)")"
    base="$(git symbolic-ref --quiet --short refs/remotes/origin/HEAD || echo origin/main)"
    git fetch --quiet --prune origin
    git worktree prune
    git worktree list --porcelain | awk '/^worktree /{p=substr($0,10)} /^branch /{print p "\t" substr($0,19)}' |
    while IFS=$'\t' read -r path branch; do
        [ "$path" = "$primary" ] || [ -d "$path/.git" ] && continue
        # Only branches that were pushed: a new one is an ancestor of the base too.
        upstream="$(git for-each-ref --format='%(upstream)' "refs/heads/$branch")"
        [ -n "$upstream" ] || continue
        gone="$(git for-each-ref --format='%(upstream:track)' "refs/heads/$branch")"
        if [ "$gone" = "[gone]" ] || git merge-base --is-ancestor "$branch" "$base"; then
            if [ -n "$(git -C "$path" status --porcelain)" ]; then
                echo "kept $path: uncommitted changes"
                continue
            fi
            git worktree remove "$path"
            git branch -D "$branch"
            echo "removed $path ($branch)"
        fi
    done

# Pull every template change from mechmaker into this repository at once.
# To see each change and choose, use mechmaker's sync-mech skill instead.
update-template:
    uvx copier update --skip-answered
