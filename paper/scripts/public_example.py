#!/usr/bin/env python3
"""Generate and check a small public example containing no biological records."""

from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
from pathlib import Path

import pysam


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    reference = out / "synthetic.fa"
    reference.write_text(">synthetic\n" + "ACGT" * 1000 + "\n")
    pysam.faidx(str(reference))
    bam, cram = out / "baseline.bam", out / "converted.cram"
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "synthetic", "LN": 4000}],
    }
    with pysam.AlignmentFile(bam, "wb", header=header) as handle:
        for index in range(100):
            record = pysam.AlignedSegment(handle.header)
            record.query_name = f"synthetic-read-{index:04d}"
            record.flag = 0
            record.reference_id = 0
            record.reference_start = 4 * index
            record.mapping_quality = 60
            record.cigarstring = "20M"
            record.query_sequence = "ACGT" * 5
            record.query_qualities = pysam.qualitystring_to_array("I" * 20)
            record.set_tag("MD", "20")
            record.set_tag("NM", 0)
            handle.write(record)
    pysam.view(
        "--no-PG",
        "-C",
        "-T",
        str(reference),
        "--output-fmt-option",
        "version=3.0",
        "--output-fmt-option",
        "store_md=1",
        "--output-fmt-option",
        "store_nm=1",
        "-o",
        str(cram),
        str(bam),
        catch_stdout=False,
    )
    vcf, bcf, altered = [
        out / name for name in ("baseline.vcf", "converted.bcf", "genotype-changed.vcf")
    ]
    vh = pysam.VariantHeader()
    vh.contigs.add("synthetic", length=4000)
    vh.add_line('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
    vh.add_sample("SyntheticSample")
    with pysam.VariantFile(vcf, "w", header=vh) as handle:
        for index in range(20):
            record = handle.new_record(
                contig="synthetic", start=4 * index, alleles=("A", "C"), qual=60
            )
            record.filter.add("PASS")
            record.samples["SyntheticSample"]["GT"] = (0, 1)
            handle.write(record)
    with pysam.VariantFile(vcf) as source:
        with pysam.VariantFile(bcf, "wb", header=source.header) as handle:
            for record in source:
                handle.write(record)
    with pysam.VariantFile(vcf) as source:
        with pysam.VariantFile(altered, "w", header=source.header) as handle:
            for index, record in enumerate(source):
                if index == 0:
                    record.samples["SyntheticSample"]["GT"] = (1, 1)
                handle.write(record)
    for scenario, candidate, expected_exit in [
        ("preserving", bcf, 0),
        ("regression", altered, 1),
    ]:
        manifest = out / (scenario + ".tsv")
        with manifest.open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(("sample", "stage", "before", "after"))
            writer.writerow(("Synthetic", "alignment", bam.name, cram.name))
            writer.writerow(("Synthetic", "variants", vcf.name, candidate.name))
        command = [
            sys.executable,
            "-m",
            "semantiseq",
            "batch",
            str(manifest),
            "--reference",
            str(reference),
            "--threads",
            "2",
            "--json",
            str(out / (scenario + ".json")),
            "--html",
            str(out / (scenario + ".html")),
            "--junit",
            str(out / (scenario + ".xml")),
        ]
        result = subprocess.run(command, capture_output=True, text=True)
        if result.returncode != expected_exit:
            raise RuntimeError(f"Unexpected {scenario} outcome: {result.stderr}")
        report = json.loads((out / (scenario + ".json")).read_text())
        expected = {} if expected_exit == 0 else {"Synthetic": "variants"}
        if report["earliest_divergence"] != expected:
            raise RuntimeError(f"Incorrect first divergent stage: {report}")
        print(scenario, "PASS", "exit", result.returncode, "divergence", expected)
    print("Synthetic example and reports:", out)


if __name__ == "__main__":
    main()
