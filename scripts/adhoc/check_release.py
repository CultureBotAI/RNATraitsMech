"""Issue #4, 2026-12-27. Check one clean revision and a pinned MechRegistry checkout.

Build the local site and exports, verify the draft metadata, and print a
revision-bound inventory for human review. Never upload, tag or grant rights.
"""

import argparse
import json
import os
import shutil
import subprocess
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from bs4 import BeautifulSoup

from rnatraitsmech import croissant, export, validate
from rnatraitsmech.paths import REPO_ROOT, REPO_URL, SLUG

REGISTRY_REV = "e4b34c404f7c22e12f23ed10d6aa604e012f4109"
SCHEMA = f"{REPO_URL}/blob/main/src/{SLUG}/schema/{SLUG}.yaml"


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def git(root: Path, *args: str) -> str:
    return subprocess.check_output(["git", *args], cwd=root, text=True).rstrip("\n")


def check_checkout(root: Path, revision: str) -> None:
    require(git(root, "rev-parse", "HEAD") == revision, f"Unexpected revision in {root}")
    require(not git(root, "status", "--porcelain"), f"Dirty checkout in {root}")


def check_inputs(root: Path) -> None:
    tracked = set(git(root, "ls-files", "-z").split("\0"))
    for path in tracked - {"references_cache/.gitkeep"}:
        require(not path.startswith((".temp/", "references_cache/"))
                and not path.lower().endswith((".pdf", ".docx")), f"Private input in Git: {path}")
    for path in validate.iter_records(root / "data/traits"):
        require(path.relative_to(root).as_posix() in tracked and not path.is_symlink(),
                f"Record outside revision: {path}")


def rebuild(root: Path) -> None:
    """Reject redirected destinations before QC cleans or regenerates them."""
    outputs = (
        "build", "build/export", "build/doc-examples", "site", ".mkdocs.site.yml",
        "docs", "docs/elements", "docs/records", "docs/schema", "docs/index.html",
        "docs/structure.md", "docs/corpus.md", "docs/downloads.md",
    )
    for name in outputs:
        require(not (root / name).is_symlink(), f"Symlink in generated output path: {name}")
    subprocess.run(["just", "qc"], cwd=root, check=True)


def check_ontologies(entry: dict, records: dict[Path, dict]) -> None:
    """#321, 2026-12-30. Compare the draft to the validated records' descriptor bindings."""
    bound = {
        descriptor["term"]["id"].partition(":")[0]
        for record in records.values()
        for slot in ("sequence_features", "molecular_functions")
        for descriptor in record.get(slot) or []
        if descriptor.get("term")
    }
    declared = entry.get("ontologies", [])
    require(isinstance(declared, list) and all(isinstance(p, str) for p in declared)
            and sorted(declared) == sorted(bound),
            f"Registry ontology prefixes differ: expected {sorted(bound)}, found {declared}")


def check_registry(entry: dict, count: int) -> None:
    require(entry["record_count"] == count, "Registry record count differs")
    require(entry["record_count_source"] == {"path": "data/traits", "pattern": "*.yaml"},
            "Registry record selection differs")
    # MechRegistry displays the label and destination independently of the SPDX identifier.
    require(entry.get("license") == {
        "id": "https://creativecommons.org/licenses/by/4.0/",
        "label": "CC BY 4.0", "spdx_id": "CC-BY-4.0",
    }, "Registry data license differs")
    require(entry.get("code_license") == {
        "id": "https://opensource.org/license/bsd-3-clause",
        "label": "BSD-3-Clause", "spdx_id": "BSD-3-Clause",
    }, "Registry code license differs")
    require(all("license" not in item for item in entry["products"]),
            "Review product license overrides before release")
    require(entry["repository"] == REPO_URL and entry["schema_url"] == SCHEMA, "Wrong repository or schema")
    products = {product["id"]: product["product_url"] for product in entry["products"]}
    expected = {f"{SLUG}.records": f"{REPO_URL}/tree/main/data/traits", f"{SLUG}.schema": SCHEMA}
    homepage = REPO_URL
    if (REPO_ROOT / ".github/workflows/docs.yaml").is_file():
        homepage = "https://culturebotai.github.io/RNATraitsMech/"
        expected.update({f"{SLUG}.docs": homepage, f"{SLUG}.browser": homepage + "records/"})
    require(entry["homepage_url"] == homepage and products == expected
            and len(entry["products"]) == len(expected), "Review registry products and public URLs")


def html(path: Path) -> BeautifulSoup:
    return BeautifulSoup(path.read_text(encoding="utf-8"), "html.parser")


def check_pages(site: Path, records: dict[Path, dict]) -> None:
    browser = site / "records"
    index = html(browser / "index.html")
    require(index.select_one(".badge.access") is None, "Private cache metadata in record index")
    links = [(a["href"], a.get_text(strip=True)) for a in index.select('a[href^="records/"]')]
    expected = {f"records/{path.stem}.html": data["name"] for path, data in records.items()}
    require(sorted(links) == sorted(expected.items()) and len(records) == len(expected),
            "Record index names or links differ")
    require({p.name for p in (browser / "records").glob("*.html")} == {Path(p).name for p in expected},
            "Record page inventory differs")
    for path, record in records.items():
        page = html(browser / "records" / f"{path.stem}.html")
        require(page.select_one(".badge.access") is None, f"Private cache metadata in {path.name}")
        for selector, value in [("h1", record["name"]), (".id", record["id"]),
                                (".badge.status", record["status"].lower())]:
            node = page.select_one(selector)
            require(node is not None and node.get_text(strip=True) == value,
                    f"{path.name}: {selector} differs")


def check_exports(root: Path, records: dict[Path, dict], files: set[str]) -> None:
    out = root / "build/export"
    page = html(root / "site/downloads/index.html")
    require(not page.select("tbody tr td:first-child a"), "Unverified link to release downloads")
    rows = [node.get_text(strip=True) for node in page.select("tbody tr td:first-child code")]
    require(sorted(rows) == sorted(files), "Downloads page differs from configured exports")
    require({p.name for p in out.iterdir()} == files, "Unexpected or missing export")
    for name in sorted(files):
        path = out / name
        require(path.is_file() and not path.is_symlink() and path.stat().st_size > 0,
                f"Invalid export: {name}")
        print(sha256(path.read_bytes()).hexdigest(), name)
    with ZipFile(out / f"{SLUG}-records.zip") as zf:
        members = {p.relative_to(root / "data").as_posix(): p for p in records}
        require(sorted(zf.namelist()) == sorted(members), "Unexpected YAML archive contents")
        for member, path in members.items():
            require(zf.read(member) == path.read_bytes(), f"Changed YAML in archive: {member}")
    payload = json.loads((out / f"{SLUG}-records.json").read_text(encoding="utf-8"))
    require(payload == list(records.values()), "JSON differs from the record corpus")


def validate_draft(checkout: Path, revision: str) -> None:
    # MechRegistry checks that both the directory and filename match the Mech id.
    env = os.environ.copy()
    for name in ("UV_PROJECT_ENVIRONMENT", "UV_NO_SYNC", "VIRTUAL_ENV", "PYTHONPATH"):
        env.pop(name, None)
    with TemporaryDirectory() as tmp:
        folder = Path(tmp) / SLUG
        folder.mkdir()
        draft = shutil.copyfile(croissant.REGISTRY, folder / f"{SLUG}.md")
        checker = REPO_ROOT / "scripts/adhoc/check_registry_count.py"
        args = [str(checker), str(draft), str(REPO_ROOT), revision]
        subprocess.run(["uv", "run", "--frozen", "python", *args], cwd=checkout, env=env, check=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("revision", help="full commit SHA of the local release candidate")
    parser.add_argument("registry", type=Path, help="clean MechRegistry source checkout")
    args = parser.parse_args()
    check_checkout(REPO_ROOT, args.revision)
    check_checkout(args.registry, REGISTRY_REV)
    check_inputs(REPO_ROOT)
    require(not export.publishes_releases(), "Reassess attached products before enabling releases")
    rebuild(REPO_ROOT)
    records = {p: validate.load(p) for p in validate.iter_records()}
    require(bool(records), "Empty corpus")
    entry = croissant.registry_entry()
    check_registry(entry, len(records))
    check_ontologies(entry, records)
    validate_draft(args.registry, args.revision)
    check_pages(REPO_ROOT / "site", records)
    files = {item["file"] for item in export.downloads(export.settings())}
    check_exports(REPO_ROOT, records, files)
    check_checkout(REPO_ROOT, args.revision)
    check_checkout(args.registry, REGISTRY_REV)
    print(f"{args.revision}: {len(records)} record pages, {len(files)} exports, draft registry checked.")
    print("HOLD publication pending review of rights and attribution for each output.")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, subprocess.CalledProcessError) as error:
        raise SystemExit(f"Release check failed: {error}") from error
