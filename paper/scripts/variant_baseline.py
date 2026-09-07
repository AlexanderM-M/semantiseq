#!/usr/bin/env python3
"""bcftools-decoded record-text baseline; excludes header semantics."""

import argparse
import hashlib
import tempfile
from pathlib import Path

from pysam import bcftools

parser = argparse.ArgumentParser()
parser.add_argument("input")
parser.add_argument("--reference")
args = parser.parse_args()
with tempfile.TemporaryDirectory(prefix="semantiseq-bcftools-") as directory:
    source = args.input
    if args.reference:
        source = str(Path(directory) / "normalized.bcf")
        bcftools.norm(
            "-f",
            args.reference,
            "-m",
            "-any",
            "-Ob",
            "-o",
            source,
            args.input,
            catch_stdout=False,
        )
    output = Path(directory) / "records.vcf"
    bcftools.view("--no-version", "-Ov", "-o", str(output), source, catch_stdout=False)
    records = sorted(
        line
        for line in output.read_text().splitlines()
        if line and not line.startswith("#")
    )
    print(hashlib.sha256(("\n".join(records) + "\n").encode()).hexdigest())
