"""Check the X-Mech preparation against a local CLAW checkout, 2026-12-26 (#1).

Run from the RNA checkout with the trusted CLAW environment on PYTHONPATH.
CLAW's own checker compares every shared file, reading the canonical copies
from the checkout's Git objects at the pin. Print the inventory. Never
install or register anything.
"""

import json
import os
import subprocess
from pathlib import Path
from unittest.mock import patch

from rnatraitsmech.paths import repo_root

KEY = "rnatraitsmech"
TEMPLATE = Path("registry/preparation/mech-template.json")


def read_proposal(path: Path, version_key: str) -> dict:
    """Reject ambiguous input before reading decisions."""
    def unique(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(f"{path.name}: duplicate JSON key {key}")
            result[key] = value
        return result

    data = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=unique)
    version = data.get(version_key) if isinstance(data, dict) else None
    if type(version) is not int or version != 1:
        raise ValueError(f"{path.name}: expected integer {version_key} 1")
    return data


def git(root: Path, *args: str) -> bytes:
    return subprocess.check_output(["git", "--no-replace-objects", "-C", str(root), *args], timeout=30)


def pinned_source(claw: Path, pin: str, raw_url):
    """Serve the checker's canonical URLs at the pin from local Git objects."""
    base = raw_url(pin, "x").removesuffix("x")

    def fetch(url: str) -> bytes:
        if not url.startswith(base):
            raise ValueError(f"Not a canonical file at the pin: {url}")
        return git(claw, "show", f"{pin}:{url.removeprefix(base)}")

    return fetch


def verify(root: Path, pin: str) -> None:
    from kg_microbe_governance import candidates
    from kg_microbe_governance.artifacts.scripts import check_vendored_sync as governance
    from kg_microbe_skills import template

    claw = Path(template.__file__).resolve().parents[2]
    if git(claw, "rev-parse", "HEAD").decode().strip() != pin:
        raise ValueError("Run with the coordinator checkout at scripts/.vendored_canon_ref")
    if git(claw, "status", "--porcelain", "--", "src", "plugins"):
        raise ValueError("Use a clean coordinator checkout")
    baseline = template.check_baseline(claw)
    config = read_proposal(root / TEMPLATE, "schema_version")
    names = template.component_names(baseline)
    template._validate_config(config, names)
    if config["source_ref"] != pin or config["repository"] != KEY or "native_identity" in config:
        raise ValueError("Wrong template identity or source pin")

    item = candidates.load_candidates().get(KEY)
    if item is None:
        raise ValueError(f"CLAW {pin} does not register {KEY} as a candidate")
    fetch = pinned_source(claw, pin, governance.raw_url)
    count, problems = governance.check_repository(root, KEY, fetch=fetch, candidate=True)
    if problems:
        raise ValueError("Shared files differ from CLAW:\n" + "\n".join(problems))

    print(f"CLAW {pin}, baseline {baseline['baseline_version']}, {len(baseline['sources'])} sources")
    print(f"{len(item['capabilities'])} inactive capabilities, {len(names)} template decisions")
    print(f"{count} shared files match")


def main() -> None:
    root = repo_root()
    pin = (root / "scripts/.vendored_canon_ref").read_text().strip()

    # CLAW's baseline verifier launches its own Git commands. Isolate them too.
    from kg_microbe_governance.artifacts.scripts import check_vendored_sync as governance

    with patch.dict(os.environ, governance._git_environment(), clear=True):
        verify(root, pin)


if __name__ == "__main__":
    main()
