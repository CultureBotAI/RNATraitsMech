"""Exercise PR record selection with simulated GitHub responses and no network.

Input is the checked-in workflow. Output is the invocation sent to a stub
validator, covering API failure, empty results and pagination for #8, 2026-12-25.
"""

import json
import os
import shutil
import subprocess
from pathlib import Path

import pytest
import yaml


@pytest.mark.skipif(not shutil.which("jq") or not shutil.which("bash"), reason="CI uses jq and Bash")
@pytest.mark.parametrize(("response", "exit_code", "selected"), [
    ("", 1, None),
    ("[]", 0, []),
    ('[{"status":"removed","filename":"data/traits/old.yaml"}]', 0, []),
    ('[{"status":"modified","filename":"data/traits/a.yaml"}]\n'
     '[{"status":"added","filename":"data/traits/group b/b.yaml"},'
     '{"status":"added","filename":"conf/site.yaml"}]', 0,
     ["validate-changed", "data/traits/a.yaml", "data/traits/group b/b.yaml"]),
])
def test_changed_record_step(tmp_path, response, exit_code, selected):
    # Probe the NUL delimiter too. Early Bash versions with mapfile lack -d.
    probe = subprocess.run(["bash", "-c", "mapfile -d '' -t files"], input=b"", capture_output=True)
    if probe.returncode:
        pytest.skip("Record selection requires Bash with mapfile -d (Bash 4.4 or newer)")
    workflow = Path(__file__).resolve().parents[1] / ".github/workflows/qc.yaml"
    job = yaml.safe_load(workflow.read_text())["jobs"]["qc"]
    command = next(s["run"] for s in job["steps"] if s.get("name") == "Terms and quotes in changed records")
    # Use only stubs for both service access and validation. Simulate a paginated
    # response by printing one complete JSON array per page.
    for page in response.splitlines():
        assert isinstance(json.loads(page), list)
    stubs = """
    gh() { printf '%s' "$RESPONSE"; return "$EXIT_CODE"; }
    just() { printf '%s\\n' "$@"; }
    """
    result = subprocess.run(
        ["bash"], input=stubs + command, text=True, cwd=tmp_path, capture_output=True,
        env={"PATH": os.environ["PATH"], "REPO": "example/fixture", "PR": "1",
             "RECORDS_DIR": "data/traits", "RUNNER_TEMP": str(tmp_path),
             "RESPONSE": response, "EXIT_CODE": str(exit_code)},
    )
    assert result.returncode == exit_code, result.stderr
    assert result.stdout.splitlines() == (selected or [])
