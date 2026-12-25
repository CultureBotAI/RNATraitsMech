"""Compare issue #1 proposals to pinned CLAW and merged RNA sources, 2026-12-25.

Run from the RNA checkout with the trusted CLAW environment on PYTHONPATH.
Print the component and artifact inventory. Never install or register anything.
"""

import hashlib
import json
import subprocess
from pathlib import Path

from kg_microbe_fleet import load_fleet_manifest
from kg_microbe_governance import candidates
from kg_microbe_governance.artifacts.scripts import check_vendored_sync as governance
from kg_microbe_skills import template

KEY = "rnatraitsmech"
PROPOSALS = Path("registry/preparation")


def git(root: Path, *args: str) -> bytes:
    return subprocess.check_output(["git", "--no-replace-objects", "-C", str(root), *args], timeout=30)


def main() -> None:
    claw = Path(template.__file__).resolve().parents[2]
    pin = Path("scripts/.vendored_canon_ref").read_text().strip()
    if git(claw, "rev-parse", "HEAD").decode().strip() != pin:
        raise ValueError("Run with the coordinator checkout at scripts/.vendored_canon_ref")
    if git(claw, "status", "--porcelain", "--", "src", "plugins"):
        raise ValueError("Use a clean coordinator checkout")
    baseline = template.check_baseline(claw)
    config = json.loads((PROPOSALS / "mech-template.json").read_bytes())
    names = template.component_names(baseline)
    template._validate_config(config, names)
    if config["source_ref"] != pin or config["repository"] != KEY or "native_identity" in config:
        raise ValueError("Wrong template identity or source pin")

    upstream = json.loads(candidates.registry_bytes())
    proposal = json.loads((PROPOSALS / "candidates.json").read_bytes())
    if set(proposal) != {"version", "candidates"} or proposal["version"] != upstream["version"]:
        raise ValueError("Unexpected proposal format")
    if set(proposal["candidates"]) != {KEY} or KEY in upstream["candidates"]:
        raise ValueError("Expected one new preparation identity")
    item = proposal["candidates"][KEY]
    fleet = load_fleet_manifest()
    if KEY in fleet.mechs or set(item["capabilities"]) != set(fleet.capability_catalogue):
        raise ValueError("Check fleet membership and the current capability catalogue")
    if any(item["capabilities"][key]["status"] != "disabled" for key in ("kgx_export", "sssom_export")):
        raise ValueError("Both export capabilities must remain disabled during preparation")

    # Compose the proposed registry in memory. The public resolver cannot yet
    # select this identity. No downstream identity override or template lock.
    upstream["candidates"][KEY] = item
    manifest_path = claw / "src/kg_microbe_governance/vendored_artifacts.json"
    manifest = governance.parse_manifest(manifest_path.read_bytes())
    scope = governance.candidate_manifest(json.dumps(upstream).encode(), manifest, KEY)
    revision = item["bootstrap_main_ref"]
    paths = set(git(Path.cwd(), "ls-tree", "-r", "--name-only", revision).decode().splitlines())
    evidence = {p for d in config["components"].values() for p in d["evidence"]}
    for name in sorted(evidence | set(config["extensions"]) | set(item["schema_paths"])):
        if name not in paths and not any(p.startswith(name + "/") for p in paths):
            raise ValueError(f"{name} missing from inspected main {revision}")

    print(f"CLAW {pin}, baseline {baseline['baseline_version']}, {len(baseline['sources'])} sources")
    print(f"{len(item['capabilities'])} inactive capabilities, {len(names)} template decisions")
    matched = set()
    for artifact in scope.artifacts:
        name = artifact.target.format(package_path=item["package_path"])
        if name not in paths:
            print(f"Pending upstream preparation: {name}")
            continue
        original = git(Path.cwd(), "show", f"{revision}:{name}")
        if hashlib.sha256(original).hexdigest() != artifact.sha256 or Path(name).read_bytes() != original:
            raise ValueError(f"Governed artifact drift at {name}")
        matched.add(artifact.artifact_id)
        print(f"Byte match: {name}")
    if not {"shared_mech_schema", "curation_history_schema"} <= matched:
        raise ValueError("Both vendored schemas must be present and match")
    print(f"{revision}: {len(matched)} of {len(scope.artifacts)} universal artifacts matched")


if __name__ == "__main__":
    main()
