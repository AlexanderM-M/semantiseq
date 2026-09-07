#!/usr/bin/env python3
"""Resume an interrupted sample using the unchanged, frozen measurement code."""
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import os
import platform
import random
import sys
from dataclasses import asdict
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "paper/results/v2"
WORK = RESULTS / "continuation"
FROZEN = RESULTS / "source/paper/scripts/benchmark_v2.py"
os.environ["SEMANTISEQ_BENCHMARK_ROOT"] = str(ROOT)
spec = importlib.util.spec_from_file_location("benchmark_v2", FROZEN)
benchmark = importlib.util.module_from_spec(spec)
sys.modules["benchmark_v2"] = benchmark
spec.loader.exec_module(benchmark)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def key(row):
    return row["sample"], row["case"], row["tool"], str(row["repeat"])


def schedule():
    cases = [c for c in benchmark.load_cases(ROOT / "paper/work-v2")
             if c["sample"] == "Sample5"]
    runs = [dict(case=c, repeat=r, tool=t) for c in cases
            for r in range(1, (3 if c["performance"] == "true" else 1) + 1)
            for t in benchmark.tools_for(c)]
    random.Random(20260907).shuffle(runs)
    return cases, runs


def plan(dry_run):
    original = RESULTS / "measurements-Sample5.tsv"
    rows = read(original)
    _, runs = schedule()
    planned_keys = [(r["case"]["sample"], r["case"]["case"], r["tool"], str(r["repeat"]))
                    for r in runs]
    if [key(r) for r in rows] != planned_keys[:len(rows)]:
        raise RuntimeError("Original rows are not the exact completed schedule prefix")
    if any(r["status"] == "error" or
           (r["tool"] == "SemantiSeq" and r["correct"] != "true") for r in rows):
        raise RuntimeError("Existing errors require review; cannot resume as successful")
    shards, costs = [[], [], []], [0, 0, 0]
    for run in runs[len(rows):]:
        shard = min(range(3), key=lambda i: (costs[i], i))
        shards[shard].append(run)
        costs[shard] += 650 if run["tool"] == "SemantiSeq" else 40
    report = dict(completed=len(rows), remaining=len(runs)-len(rows),
                  shard_rows=[len(s) for s in shards], estimated_seconds=costs)
    if dry_run:
        print(json.dumps(report, indent=2))
        return
    WORK.mkdir(exist_ok=True)
    for name, path in [("original.tsv", original), ("original.provenance.json",
                       original.with_suffix(".provenance.json"))]:
        with (WORK / name).open("xb") as out:
            out.write(path.read_bytes())
    data = dict(report, shards=shards, original_sha256=sha(original),
                original_job="1042168_4", created_utc=datetime.now(timezone.utc).isoformat(),
                frozen_measurement_sha256=sha(FROZEN), runner_sha256=sha(Path(__file__)),
                reason="User requested shorter wall time; retained every completed row; "
                       "unfinished comparisons distributed over three separate nodes. "
                       "An interrupted invocation without a completed row is rerun in full.",
                conditions="Same frozen software, measurement functions, 8 CPUs, 32 GiB "
                           "allocation, comparator options, and three performance repeats. "
                           "Scheduling/node/cache differences must be reported.")
    with (WORK / "plan.json").open("x") as handle:
        json.dump(data, handle, indent=2)
    print(json.dumps(report, indent=2))


def load_plan():
    data = json.loads((WORK / "plan.json").read_text())
    for path, expected in [(FROZEN, data["frozen_measurement_sha256"]),
                           (Path(__file__), data["runner_sha256"]),
                           (WORK / "original.tsv", data["original_sha256"])]:
        if sha(path) != expected:
            raise RuntimeError(f"Changed continuation input: {path}")
    return data


def worker(index):
    data = load_plan()
    prefix = Path("/data/users/q228am/mambaforge/envs/semantiseq-paper-benchmark/bin")
    args = argparse.Namespace(threads=8, picard_heap="24g", time_binary=str(prefix/"time"),
                              samtools=str(prefix/"samtools"), picard=str(prefix/"picard"),
                              sha256sum=str(prefix/"sha256sum"))
    provenance = dict(host=platform.node(), platform=platform.platform(),
                      job=os.environ.get("SLURM_JOB_ID"), allocation=os.environ.get("SLURM_CPUS_PER_TASK"),
                      python=sys.version, plan_sha256=sha(WORK/"plan.json"))
    with (WORK/f"worker-{index}.provenance.json").open("x") as out:
        json.dump(provenance, out, indent=2)
    failures = 0
    with (WORK/f"worker-{index}.tsv").open("x", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=benchmark.FIELDS, delimiter="\t")
        writer.writeheader()
        for item in data["shards"][index]:
            case, repeat, tool = item["case"], item["repeat"], item["tool"]
            log = WORK / "logs" / f"{case['sample']}-{case['case']}-{tool}-{repeat}"
            log.mkdir(parents=True, exist_ok=False)
            status, observed, result, note = benchmark.run(tool, case, args, log)
            row = {k: case.get(k, "") for k in
                   ("sample", "kind", "case", "expected_equal", "performance")}
            row.update(tool=tool, repeat=repeat, status=status, note=note,
                       observed_equal="" if observed is None else str(observed).lower(),
                       correct="" if observed is None else
                       str(observed == (case["expected_equal"] == "true")).lower())
            for k in ("baseline", "candidate"):
                row[k+"_bytes"] = (ROOT/case[k]).stat().st_size
            if result:
                values = asdict(result)
                (log/"stdout.txt").write_text(values.pop("stdout"))
                (log/"stderr.txt").write_text(values.pop("stderr"))
                row.update(values)
            writer.writerow(row)
            out.flush()
            failures += status == "error" or (tool == "SemantiSeq" and row["correct"] == "false")
            print(case["sample"], case["case"], tool, repeat, status, row["correct"], flush=True)
    if failures:
        raise RuntimeError(f"{failures} errors/control failures; retained for investigation")


def merge():
    from summarize_v2 import validate
    data = load_plan()
    original = RESULTS / "measurements-Sample5.tsv"
    if sha(original) != data["original_sha256"]:
        raise RuntimeError("Original benchmark changed after continuation planning")
    rows = read(WORK/"original.tsv")
    for index in range(3):
        part = read(WORK/f"worker-{index}.tsv")
        expected = {(i["case"]["sample"], i["case"]["case"], i["tool"], str(i["repeat"]))
                    for i in data["shards"][index]}
        if {key(r) for r in part} != expected or len(part) != len(expected):
            raise RuntimeError(f"Incomplete/duplicate worker {index}")
        rows.extend(part)
    cases, _ = schedule()
    validate(rows, cases, 3)
    with (WORK/"merged.tsv").open("x", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=benchmark.FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    provenance = dict(initial=json.loads((WORK/"original.provenance.json").read_text()),
                      continuation_plan="paper/results/v2/continuation/plan.json",
                      workers=[json.loads((WORK/f"worker-{i}.provenance.json").read_text())
                               for i in range(3)],
                      merged_rows=len(rows), merged_sha256=sha(WORK/"merged.tsv"))
    (WORK/"merged.provenance.json").write_text(json.dumps(provenance, indent=2)+"\n")
    temporary = original.with_suffix(".merge-partial")
    temporary.write_bytes((WORK/"merged.tsv").read_bytes())
    temporary.replace(original)
    original.with_suffix(".provenance.json").write_text(json.dumps(provenance, indent=2)+"\n")
    print(f"Validated and merged {len(rows)} rows; all original rows preserved")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=["plan", "worker", "merge"])
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--index", type=int, choices=range(3))
    args = parser.parse_args()
    if args.mode == "plan":
        plan(args.dry_run)
    elif args.mode == "worker":
        if args.index is None:
            parser.error("worker requires --index")
        worker(args.index)
    else:
        merge()
