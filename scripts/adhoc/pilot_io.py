"""Save a completed private JSON file once for pilots #42 and #51, 2026-12-27 UTC.

Accept a destination and validated bytes. Preserve existing files on repeat or conflict.
"""

from pathlib import Path
from tempfile import TemporaryDirectory


def save_once(path: Path, payload: bytes) -> None:
    # A same-filesystem hard link publishes complete bytes without replacing a competing writer.
    with TemporaryDirectory(dir=path.parent, prefix=".pilot-") as staging:
        candidate = Path(staging) / path.name
        candidate.write_bytes(payload)
        candidate.chmod(0o600)
        try:
            path.hardlink_to(candidate)
        except FileExistsError:
            if path.read_bytes() != payload:
                raise ValueError(f"conflicting observation at {path}") from None
