"""Install CLAW's governed files from a local CLAW checkout's Git objects, 2026-12-27 (#1).

Use this when raw.githubusercontent.com keeps failing. CLAW's own synchronizer
plans and writes the files, and checks every one against the SHA-256 digest in
the manifest at the pin. Only the download is replaced: the same URLs are
answered from Git objects.

Run from the RNA checkout with the trusted CLAW environment:
    PYTHONPATH="$CLAW/src" "$CLAW/.venv/bin/python" -B \
        scripts/adhoc/install_governed_files.py "$CLAW" <full commit> [--apply]
"""

import argparse
import subprocess
from pathlib import Path

import kg_microbe_governance as governance
from kg_microbe_governance.artifacts.scripts import check_vendored_sync as checker

KEY = "rnatraitsmech"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("claw", type=Path)
    parser.add_argument("ref", help="full published CLAW commit")
    parser.add_argument("--apply", action="store_true", help="write the files; omitted means a dry run")
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[2]
    base = checker.raw_url(args.ref, "x").removesuffix("x")

    def fetch(url: str) -> bytes:
        if not url.startswith(base):
            raise checker.GovernanceError(f"Not a canonical file at the pin: {url}")
        path = url.removeprefix(base)
        return subprocess.check_output(
            ["git", "--no-replace-objects", "-C", str(args.claw), "show", f"{args.ref}:{path}"]
        )

    governance.fetch_url = fetch
    for change in governance.sync_repository(KEY, root, args.ref, apply=args.apply):
        print(change)
    count, problems = checker.check_repository(root, KEY, fetch=fetch) if args.apply else (0, [])
    if problems:
        raise SystemExit("\n".join(problems))
    print(f"{count} shared files match" if args.apply else "Dry run only")


if __name__ == "__main__":
    main()
