"""Compare issue #1 proposals to pinned CLAW and merged RNA sources, 2026-12-25.

Run from the RNA checkout with the trusted CLAW environment on PYTHONPATH.
Print the component and artifact inventory. Never install or register anything.
"""

import hashlib
import json
import os
import subprocess
from pathlib import Path
from unittest.mock import patch

from rnatraitsmech.paths import repo_root

KEY = "rnatraitsmech"
PROPOSALS = Path("registry/preparation")


def read_proposal(path: Path, version_key: str) -> dict:
    """Reject ambiguous inputs before composing a registry or reading decisions."""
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


def check_artifact(root: Path, revision: str, paths: set[str], name: str, digest: str) -> bool:
    """Only report a pending artifact if it is absent from both trees."""
    local = root / name
    if name not in paths:
        if local.exists() or local.is_symlink():
            raise ValueError(f"Unexpected local governed artifact before preparation: {name}")
        return False
    original = git(root, "show", f"{revision}:{name}")
    if local.is_symlink() or hashlib.sha256(original).hexdigest() != digest or local.read_bytes() != original:
        raise ValueError(f"Governed artifact drift at {name}")
    return True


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
    config = read_proposal(root / PROPOSALS / "mech-template.json", "schema_version")
    names = template.component_names(baseline)
    template._validate_config(config, names)
    if config["source_ref"] != pin or config["repository"] != KEY or "native_identity" in config:
        raise ValueError("Wrong template identity or source pin")

    upstream = json.loads(candidates.registry_bytes())
    proposal = read_proposal(root / PROPOSALS / "candidates.json", "version")
    if set(proposal) != {"version", "candidates"} or proposal["version"] != upstream["version"]:
        raise ValueError("Unexpected proposal format")
    if set(proposal["candidates"]) != {KEY} or KEY in upstream["candidates"]:
        raise ValueError("Expected one new preparation identity")
    # CLAW's packaged loader also checks fleet and reserved identities. Supply
    # only its registry input in memory, as in CLAW's preparation tests.
    upstream["candidates"][KEY] = proposal["candidates"][KEY]
    composed = json.dumps(upstream).encode()
    with patch.object(candidates, "registry_bytes", return_value=composed):
        item = candidates.load_candidates()[KEY]
    manifest_path = claw / "src/kg_microbe_governance/vendored_artifacts.json"
    manifest = governance.parse_manifest(manifest_path.read_bytes())
    scope = governance.candidate_manifest(composed, manifest, KEY)
    revision = item["bootstrap_main_ref"]
    paths = set(git(root, "ls-tree", "-r", "--name-only", revision).decode().splitlines())
    evidence = {p for d in config["components"].values() for p in d["evidence"]}
    for name in sorted(evidence | set(config["extensions"]) | set(item["schema_paths"])):
        if name not in paths and not any(p.startswith(name + "/") for p in paths):
            raise ValueError(f"{name} missing from inspected main {revision}")

    print(f"CLAW {pin}, baseline {baseline['baseline_version']}, {len(baseline['sources'])} sources")
    print(f"{len(item['capabilities'])} inactive capabilities, {len(names)} template decisions")
    matched = set()
    for artifact in scope.artifacts:
        name = artifact.target.format(package_path=item["package_path"])
        if not check_artifact(root, revision, paths, name, artifact.sha256):
            print(f"Pending upstream preparation: {name}")
            continue
        matched.add(artifact.artifact_id)
        print(f"Byte match: {name}")
    if not {"shared_mech_schema", "curation_history_schema"} <= matched:
        raise ValueError("Both vendored schemas must be present and match")
    print(f"{revision}: {len(matched)} of {len(scope.artifacts)} universal artifacts matched")


def main() -> None:
    root = repo_root()
    pin = (root / "scripts/.vendored_canon_ref").read_text().strip()

    # CLAW's baseline verifier launches its own Git commands. Isolate them too.
    from kg_microbe_governance.artifacts.scripts import check_vendored_sync as governance

    with patch.dict(os.environ, governance._git_environment(), clear=True):
        verify(root, pin)


if __name__ == "__main__":
    main()
