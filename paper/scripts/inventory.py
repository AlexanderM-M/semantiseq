#!/usr/bin/env python3
"""Create the public, pseudonymized BAM inventory."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import pysam

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_DATA = ROOT / "paper" / "data" / "raw"
DEFAULT_OUTPUT = ROOT / "paper" / "data" / "manifest.tsv"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", type=Path, default=DEFAULT_DATA)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--threads", type=int, default=4)
    return parser.parse_args()


def count_records(path: Path, threads: int) -> int:
    with pysam.AlignmentFile(path, "rb", check_sq=False, threads=threads) as handle:
        return sum(1 for _ in handle.fetch(until_eof=True))


def main() -> None:
    args = parse_args()
    rows = []
    for sample_dir in sorted(args.data_dir.glob("Sample*")):
        if not sample_dir.is_dir():
            continue
        sample = sample_dir.name
        merged = sample_dir / f"{sample}.merged.bam"
        shards = sorted((sample_dir / "shards").glob("shard-*.bam"))
        if not merged.is_file() or not shards:
            raise SystemExit(f"incomplete sample directory: {sample_dir}")
        rows.append(
            {
                "sample": sample,
                "merged_bam": merged.relative_to(ROOT),
                "shards_dir": (sample_dir / "shards").relative_to(ROOT),
                "shard_count": len(shards),
                "records": count_records(merged, args.threads),
                "merged_bytes": merged.stat().st_size,
                "shard_bytes": sum(path.stat().st_size for path in shards),
                "merged_index": int(Path(f"{merged}.bai").is_file()),
            }
        )
    if not rows:
        raise SystemExit(f"no pseudonymized samples found under {args.data_dir}")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=rows[0], delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
