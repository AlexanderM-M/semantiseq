#!/usr/bin/env python3
"""Exercise passing and failing staged CI comparisons using real derived records."""

import csv
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
output = ROOT / "paper/results/v2/workflow"
output.mkdir(parents=True, exist_ok=True)
for scenario in ("preserving", "regression"):
    manifest = output / (scenario + ".tsv")
    rows = [
        (
            "Example",
            "alignment",
            ROOT / "paper/data/raw/Sample1/Sample1.merged.bam",
            ROOT / "paper/work-v2/Sample1/recompressed.bam",
        ),
        (
            "Example",
            "variants",
            ROOT / "paper/work-v2/Variant1/baseline.vcf",
            ROOT
            / "paper/work-v2/Variant1"
            / ("vcf_bcf.bcf" if scenario == "preserving" else "genotype.vcf"),
        ),
    ]
    with manifest.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(("sample", "stage", "before", "after"))
        # Relative paths keep exported manifests independent of this cluster path.
        import os

        writer.writerows(
            (a, b, os.path.relpath(c, output), os.path.relpath(d, output))
            for a, b, c, d in rows
        )
    command = [
        sys.executable,
        "-m",
        "semantiseq",
        "batch",
        str(manifest),
        "--threads",
        "2",
        "--json",
        str(output / (scenario + ".json")),
        "--html",
        str(output / (scenario + ".html")),
        "--junit",
        str(output / (scenario + ".xml")),
    ]
    result = subprocess.run(command, capture_output=True, text=True)
    (output / (scenario + ".command.json")).write_text(json.dumps(command, indent=2))
    (output / (scenario + ".stderr.txt")).write_text(result.stderr)
    if result.returncode != (0 if scenario == "preserving" else 1):
        raise RuntimeError(f"Unexpected workflow exit code: {result.stderr}")
    data = json.loads((output / (scenario + ".json")).read_text())
    expected = {} if scenario == "preserving" else {"Example": "variants"}
    if data["earliest_divergence"] != expected:
        raise RuntimeError("Wrong first divergent stage")
    print(scenario, "validated", "exit", result.returncode, "divergence", expected)
