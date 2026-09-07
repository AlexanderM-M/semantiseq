#!/usr/bin/env python3
"""Produce compact publication tables from raw benchmark measurements."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--input",
        type=Path,
        default=ROOT / "paper" / "results" / "raw" / "benchmark.tsv",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=ROOT / "paper" / "results" / "summary",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    frame = pd.read_csv(args.input, sep="\t")
    frame["correct"] = frame["correct"].astype(str).str.lower().eq("true")
    args.output_dir.mkdir(parents=True, exist_ok=True)

    classifications = frame.drop_duplicates(["sample", "case", "tool"])
    accuracy = (
        classifications.groupby(["tool", "case", "expected_equal"], as_index=False)
        .agg(correct=("correct", "sum"), comparisons=("correct", "size"))
        .assign(accuracy=lambda value: value["correct"] / value["comparisons"])
    )
    accuracy.to_csv(args.output_dir / "accuracy.tsv", sep="\t", index=False)

    overall_accuracy = (
        classifications.groupby("tool", as_index=False)
        .agg(correct=("correct", "sum"), comparisons=("correct", "size"))
        .assign(accuracy=lambda value: value["correct"] / value["comparisons"])
        .sort_values(["accuracy", "tool"], ascending=[False, True])
    )
    overall_accuracy.to_csv(
        args.output_dir / "overall-accuracy.tsv", sep="\t", index=False
    )

    performance = (
        frame.groupby(["tool", "sample", "case"], as_index=False)
        .agg(
            seconds=("seconds", "median"),
            peak_rss_bytes=("peak_rss_bytes", "median"),
            baseline_bytes=("baseline_bytes", "first"),
            candidate_bytes=("candidate_bytes", "first"),
            correct=("correct", "all"),
        )
        .assign(
            total_input_bytes=lambda value: (
                value["baseline_bytes"] + value["candidate_bytes"]
            )
        )
        .sort_values(["tool", "total_input_bytes", "case"])
    )
    performance.to_csv(args.output_dir / "performance.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
