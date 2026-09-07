#!/usr/bin/env python3
"""Create benchmark BAMs from real records without modifying source inputs."""

from __future__ import annotations

import argparse
import csv
import subprocess
from pathlib import Path

import pysam

ROOT = Path(__file__).resolve().parents[2]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("sample")
    parser.add_argument(
        "--manifest", type=Path, default=ROOT / "paper" / "data" / "manifest.tsv"
    )
    parser.add_argument("--output-dir", type=Path, default=ROOT / "paper" / "work-v2")
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--samtools", default="samtools")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument(
        "--perturbations",
        action="store_true",
        help="also create known non-equivalent copies from real records",
    )
    return parser.parse_args()


def run(command: list[str]) -> None:
    subprocess.run(command, check=True)


def load_sample(manifest: Path, sample: str) -> dict[str, str]:
    with manifest.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["sample"] == sample:
                return row
    raise SystemExit(f"sample not present in manifest: {sample}")


def atomic_command(output: Path, command: list[str], samtools: str) -> None:
    if output.is_file():
        return
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = output.with_suffix(output.suffix + ".partial")
    command = [str(temporary) if item == "{output}" else item for item in command]
    try:
        run(command)
        run([samtools, "quickcheck", "-v", str(temporary)])
        temporary.replace(output)
    finally:
        temporary.unlink(missing_ok=True)


def rewrite_records(source: Path, output: Path, operation: str) -> None:
    if output.is_file():
        return
    temporary = output.with_suffix(output.suffix + ".partial")
    changed = False
    try:
        with pysam.AlignmentFile(source, "rb", check_sq=False) as before:
            header = before.header.to_dict()
            if operation == "metadata_only":
                header.setdefault("CO", []).append(
                    "SemantiSeq benchmark: metadata-only rewrite"
                )
            with pysam.AlignmentFile(temporary, "wb", header=header) as after:
                for record in before.fetch(until_eof=True):
                    if not changed and operation != "metadata_only":
                        primary = (
                            not record.is_secondary and not record.is_supplementary
                        )
                        if operation == "drop_record" and primary:
                            changed = True
                            continue
                        if (
                            operation == "mapping_quality"
                            and primary
                            and not record.is_unmapped
                        ):
                            record.mapping_quality = (
                                record.mapping_quality + 1
                                if record.mapping_quality < 254
                                else record.mapping_quality - 1
                            )
                            changed = True
                        elif operation == "flag" and primary:
                            record.flag ^= 0x400
                            changed = True
                        elif operation == "aux_tag" and primary:
                            record.set_tag("ZZ", "semantiseq-benchmark", value_type="Z")
                            changed = True
                        elif (
                            operation == "position"
                            and primary
                            and not record.is_unmapped
                        ):
                            record.reference_start += 1
                            changed = True
                    after.write(record)
        if operation != "metadata_only" and not changed:
            raise RuntimeError(f"no suitable record found for {operation}")
        output.parent.mkdir(parents=True, exist_ok=True)
        temporary.replace(output)
    finally:
        temporary.unlink(missing_ok=True)


def main() -> None:
    args = parse_args()
    row = load_sample(args.manifest, args.sample)
    source = ROOT / row["merged_bam"]
    shards = sorted((ROOT / row["shards_dir"]).glob("shard-*.bam"), reverse=True)
    sample_dir = args.output_dir / args.sample
    sample_dir.mkdir(parents=True, exist_ok=True)

    recompressed = sample_dir / "recompressed.bam"
    atomic_command(
        recompressed,
        [
            args.samtools,
            "view",
            "--no-PG",
            "-@",
            str(args.threads),
            "-b",
            "-O",
            "BAM,level=0",
            "-o",
            "{output}",
            str(source),
        ],
        args.samtools,
    )
    name_sorted = sample_dir / "queryname-sorted.bam"
    atomic_command(
        name_sorted,
        [
            args.samtools,
            "sort",
            "-n",
            "-@",
            str(args.threads),
            "-O",
            "BAM",
            "-o",
            "{output}",
            str(source),
        ],
        args.samtools,
    )
    reverse_merged = sample_dir / "reverse-merged.bam"
    atomic_command(
        reverse_merged,
        [
            args.samtools,
            "merge",
            "-c",
            "-p",
            "-f",
            "-@",
            str(args.threads),
            "-O",
            "BAM",
            "{output}",
            *map(str, shards),
        ],
        args.samtools,
    )
    rewrite_records(source, sample_dir / "metadata-only.bam", "metadata_only")

    cases = [
        ("recompression", recompressed, True),
        ("queryname_sort", name_sorted, True),
        ("reverse_merge", reverse_merged, True),
        ("metadata_only", sample_dir / "metadata-only.bam", True),
    ]
    if args.perturbations:
        for operation in (
            "drop_record",
            "mapping_quality",
            "flag",
            "aux_tag",
            "position",
        ):
            output = sample_dir / f"{operation.replace('_', '-')}.bam"
            rewrite_records(source, output, operation)
            cases.append((operation, output, False))

    if args.reference:
        # CRAM 3.0 is readable by the pinned Picard/HTSJDK comparator. Keep any
        # earlier 3.1 pilot artifacts separate, rather than recording a codec
        # support limitation as an incorrect equivalence verdict.
        cram = sample_dir / "encoded-v3.0.cram"
        atomic_command(
            cram,
            [
                args.samtools,
                "view",
                "--no-PG",
                "-@",
                str(args.threads),
                "-C",
                "-T",
                str(args.reference),
                "--output-fmt-option",
                "version=3.0",
                "--output-fmt-option",
                "store_md=1",
                "--output-fmt-option",
                "store_nm=1",
                "-o",
                "{output}",
                str(source),
            ],
            args.samtools,
        )
        cases.append(("bam_cram", cram, True))

    for _, candidate, _ in cases:
        run([args.samtools, "quickcheck", "-v", str(candidate)])

    with (sample_dir / "cases.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(
            (
                "sample",
                "case",
                "baseline",
                "candidate",
                "expected_equal",
                "kind",
                "reference",
                "normalize",
                "performance",
            )
        )
        for name, candidate, expected in cases:
            writer.writerow(
                (
                    args.sample,
                    name,
                    source.relative_to(ROOT),
                    candidate.relative_to(ROOT),
                    str(expected).lower(),
                    "alignment",
                    str(args.reference or "") if name == "bam_cram" else "",
                    "false",
                    str(name in {"recompression", "bam_cram"}).lower(),
                )
            )


if __name__ == "__main__":
    main()
