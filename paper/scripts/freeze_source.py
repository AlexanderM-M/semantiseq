#!/usr/bin/env python3
"""Snapshot the exact development build and scripts used by submitted runs."""

import hashlib
import json
import shutil
import subprocess
import tarfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
destination = ROOT / "paper/results/v2/source"
destination.mkdir(exist_ok=False)
paths = sorted((ROOT / "src").rglob("*.py"))
paths += sorted((ROOT / "paper/scripts").glob("*"))
paths += sorted((ROOT / "paper/environments").glob("*"))
paths += [ROOT / "pyproject.toml", ROOT / "README.md", ROOT / "LICENSE"]
checksums = []
for path in paths:
    if not path.is_file():
        continue
    relative = path.relative_to(ROOT)
    target = destination / relative
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(path, target)
    checksums.append(f"{hashlib.sha256(target.read_bytes()).hexdigest()}  {relative}")
(destination / "SHA256SUMS").write_text("\n".join(checksums) + "\n")
metadata = dict(
    base_commit=subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True
    ).strip(),
    build="1.1.1.dev0",
    source="working tree snapshot, including uncommitted fixes",
    files=len(checksums),
    manifest_sha256=hashlib.sha256(
        (destination / "SHA256SUMS").read_bytes()
    ).hexdigest(),
)
(ROOT / "paper/results/v2/source-build.json").write_text(json.dumps(metadata, indent=2))
with tarfile.open(ROOT / "paper/results/v2/source.tar.gz", "w:gz") as archive:
    archive.add(destination, arcname="semantiseq-benchmark-source")
print(json.dumps(metadata, indent=2))
