#!/usr/bin/env python3
"""Hash exact benchmark inputs and mark completion only after validated outputs."""

import csv
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

from benchmark_v2 import load_cases

ROOT = Path(__file__).resolve().parents[2]
results = ROOT / "paper/results/v2"
snapshot = results / "source"
for line in (snapshot / "SHA256SUMS").read_text().splitlines():
    expected, relative = line.split("  ", 1)
    actual = hashlib.sha256((snapshot / relative).read_bytes()).hexdigest()
    if actual != expected:
        raise RuntimeError(f"Frozen source changed: {relative}")
validation = json.loads((results / "summary/validation.json").read_text())
if validation["measurements"] != 769 or validation["cases"] != 125:
    raise RuntimeError("Unexpected validated matrix")
for stem in ("figure1-task-coverage", "figure2-resources"):
    for suffix in ("pdf", "svg", "png"):
        if not (ROOT / "paper/figures/v2" / (stem + "." + suffix)).is_file():
            raise RuntimeError("Missing publication figure")
for scenario, divergence in (
    ("preserving", {}),
    ("regression", {"Example": "variants"}),
):
    workflow = json.loads((results / "workflow" / (scenario + ".json")).read_text())
    if workflow["earliest_divergence"] != divergence:
        raise RuntimeError("Invalid workflow result")
paths = set()
for case in load_cases(ROOT / "paper/work-v2"):
    paths.update(ROOT / case[key] for key in ("baseline", "candidate"))
    if case.get("reference"):
        paths.add(Path(case["reference"]))
target = results / "input-files.tsv"
temporary = target.with_suffix(".partial")
with temporary.open("w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t")
    writer.writerow(("path", "bytes", "sha256"))
    for path in sorted(paths):
        digest = hashlib.sha256()
        with path.open("rb") as source:
            for block in iter(lambda: source.read(8 * 1024 * 1024), b""):
                digest.update(block)
        label = str(path.relative_to(ROOT)) if path.is_relative_to(ROOT) else str(path)
        writer.writerow((label, path.stat().st_size, digest.hexdigest()))
        handle.flush()
        print("Checksummed", label, flush=True)
temporary.replace(target)
status_path = results / "run-status.json"
status = json.loads(status_path.read_text())
status.update(
    state="complete; matrix, figures, workflows and input hashes validated",
    validation=validation,
    input_files=len(paths),
    completed_utc=datetime.now(timezone.utc).isoformat(),
)
status_path.write_text(json.dumps(status, indent=2) + "\n")
print(status["state"])
