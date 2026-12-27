"""Issue #68, 2026-12-27. Run in the pinned MechRegistry environment.

Read the staged draft, count from the local candidate commit and print its
verified count. No updates or remote repository lookups.
"""

import argparse
from pathlib import Path

from mechregistry.cli import check_entry, count_records, load_entry


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("draft", type=Path)
    parser.add_argument("checkout", type=Path)
    parser.add_argument("revision")
    args = parser.parse_args()
    entry = load_entry(args.draft)
    errors = check_entry(args.draft, entry)
    if errors:
        raise SystemExit("\n".join(errors))
    # Count exactly the candidate's tree, even before its branch is pushed.
    count, commit = count_records(args.checkout.resolve().as_uri(), entry["record_count_source"])
    if (commit, count) != (args.revision, entry["record_count"]):
        raise SystemExit(f"MechRegistry counted {count} at {commit}, expected "
                         f"{entry['record_count']} at {args.revision}")
    print(f"MechRegistry validated the draft and counted {count} records at {commit}.")


if __name__ == "__main__":
    main()
