#!/usr/bin/env python3
"""Validate the complete run matrix before producing publication summaries."""

from __future__ import annotations

import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd
from benchmark_v2 import FIELDS, load_cases, tools_for

ROOT = Path(__file__).resolve().parents[2]


def validate(rows, cases, repeats):
    expected = set()
    truth = {}
    for case in cases:
        identity = (case["sample"], case["case"])
        if identity in truth:
            raise ValueError(f"Duplicate case definition: {identity}")
        truth[identity] = case
        count = repeats if case["performance"] == "true" else 1
        for tool in tools_for(case):
            for repeat in range(1, count + 1):
                expected.add((*identity, tool, str(repeat)))
    actual = Counter((r["sample"], r["case"], r["tool"], r["repeat"]) for r in rows)
    if set(actual) != expected or any(n != 1 for n in actual.values()):
        raise ValueError(
            f"Incomplete or duplicate matrix: missing={len(expected - set(actual))}, "
            f"extra={len(set(actual) - expected)}, duplicates="
            f"{sum(n != 1 for n in actual.values())}"
        )
    verdicts = defaultdict(set)
    for row in rows:
        case = truth[row["sample"], row["case"]]
        for key in ("kind", "expected_equal", "performance"):
            if row[key] != case[key]:
                raise ValueError(f"Case metadata differs: {key}")
        verdicts[row["sample"], row["case"], row["tool"]].add(
            (row["status"], row["observed_equal"])
        )
        if row["status"] == "error":
            raise ValueError(
                "Execution errors require review before publication summaries"
            )
        if row["status"] == "unsupported":
            if not (
                row["tool"].startswith("Picard") and row["case"] == "queryname_sort"
            ):
                raise ValueError("Unexpected unsupported comparison")
            if row["correct"] or row["observed_equal"]:
                raise ValueError("Unsupported cases must not carry an accuracy verdict")
            continue
        if row["status"] != "ok" or row["observed_equal"] not in {"true", "false"}:
            raise ValueError("Invalid verdict")
        if (
            float(row["kernel_peak_rss_bytes"]) <= 0
            or float(row["peak_rss_bytes"]) <= 0
        ):
            raise ValueError("Invalid peak RSS")
        correct = row["observed_equal"] == row["expected_equal"]
        if row["correct"] != str(correct).lower():
            raise ValueError("Incorrect derived classification")
        if row["tool"] == "SemantiSeq" and not correct:
            raise ValueError("SemantiSeq failed a known control")
    if any(len(values) != 1 for values in verdicts.values()):
        raise ValueError("Inconsistent repeat verdicts")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-dir", type=Path, default=ROOT / "paper/results/v2")
    parser.add_argument("--work-dir", type=Path, default=ROOT / "paper/work-v2")
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    rows = []
    for path in sorted(args.input_dir.glob("measurements-*.tsv")):
        with path.open(newline="") as handle:
            rows.extend(csv.DictReader(handle, delimiter="\t"))
    cases = load_cases(args.work_dir)
    if len(cases) != 125:
        raise ValueError(f"Expected 125 scientific cases, found {len(cases)}")
    validate(rows, cases, args.repeats)
    output = args.input_dir / "summary"
    output.mkdir(exist_ok=True)
    with (args.input_dir / "benchmark.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    frame = pd.DataFrame(rows)
    classifications = frame.drop_duplicates(["sample", "case", "tool"]).copy()
    classifications["outcome"] = classifications.apply(
        lambda row: (
            "unsupported"
            if row.status == "unsupported"
            else "matches_task"
            if row.correct == "true"
            else "differs_from_task"
        ),
        axis=1,
    )
    classifications.to_csv(output / "classifications.tsv", sep="\t", index=False)
    counts = classifications.groupby(["kind", "case", "tool", "outcome"]).size()
    counts.rename("comparisons").reset_index().to_csv(
        output / "outcomes.tsv", sep="\t", index=False
    )
    valid = frame[frame.status == "ok"].copy()
    for field in ("seconds", "peak_rss_bytes", "baseline_bytes", "candidate_bytes"):
        valid[field] = pd.to_numeric(valid[field])
    performance = valid.groupby(["sample", "kind", "case", "tool"], as_index=False).agg(
        repeats=("seconds", "size"),
        seconds=("seconds", "median"),
        seconds_min=("seconds", "min"),
        seconds_max=("seconds", "max"),
        seconds_q25=("seconds", lambda v: v.quantile(0.25)),
        seconds_q75=("seconds", lambda v: v.quantile(0.75)),
        peak_rss_bytes=("peak_rss_bytes", "median"),
        rss_min=("peak_rss_bytes", "min"),
        rss_max=("peak_rss_bytes", "max"),
        baseline_bytes=("baseline_bytes", "first"),
        candidate_bytes=("candidate_bytes", "first"),
    )
    performance.to_csv(output / "performance.tsv", sep="\t", index=False)
    (output / "validation.json").write_text(
        json.dumps(
            dict(
                cases=len(cases),
                measurements=len(rows),
                independent_method_decisions=len(classifications),
                unsupported=sum(r["status"] == "unsupported" for r in rows),
                execution_errors=0,
                inconsistent_verdicts=0,
                zero_rss=0,
            ),
            indent=2,
        )
        + "\n"
    )
    print(f"Validated {len(rows)} measurements across {len(cases)} cases")


if __name__ == "__main__":
    main()
