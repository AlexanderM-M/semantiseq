#!/usr/bin/env python3
"""Benchmark declared equivalence tasks; separate errors and unsupported cases."""

from __future__ import annotations

import argparse
import csv
import json
import os
import platform
import random
import subprocess
import sys
import tempfile
import time
from dataclasses import asdict, dataclass
from pathlib import Path

ROOT = Path(
    os.environ.get("SEMANTISEQ_BENCHMARK_ROOT", Path(__file__).resolve().parents[2])
)
FIELDS = (
    "sample",
    "kind",
    "case",
    "expected_equal",
    "tool",
    "repeat",
    "status",
    "observed_equal",
    "correct",
    "returncode",
    "seconds",
    "peak_rss_bytes",
    "kernel_peak_rss_bytes",
    "sampled_tree_rss_bytes",
    "baseline_bytes",
    "candidate_bytes",
    "performance",
    "note",
)


@dataclass
class Measurement:
    returncode: int
    stdout: str
    stderr: str
    seconds: float
    peak_rss_bytes: int
    kernel_peak_rss_bytes: int
    sampled_tree_rss_bytes: int


def measure(command: list[str], time_binary: str) -> Measurement:
    """Retain kernel process peak and sampled tree sum; neither is exact tree peak."""
    import psutil

    with tempfile.TemporaryDirectory(prefix="semantiseq-measure-") as directory:
        work = Path(directory)
        started, peak = time.perf_counter(), 0
        with (work / "stdout").open("wb") as out, (work / "stderr").open("wb") as err:
            process = subprocess.Popen(
                [time_binary, "-f", "%M", "-o", str(work / "rss"), "--", *command],
                stdout=out,
                stderr=err,
            )
            root = psutil.Process(process.pid)
            while process.poll() is None:
                try:
                    children = root.children(recursive=True)
                except (psutil.NoSuchProcess, psutil.AccessDenied):
                    children = []
                total = 0
                for child in children:
                    try:
                        total += child.memory_info().rss
                    except (psutil.NoSuchProcess, psutil.AccessDenied):
                        pass
                peak = max(peak, total)
                try:
                    process.wait(timeout=0.01)
                except subprocess.TimeoutExpired:
                    pass
        seconds = time.perf_counter() - started
        kernel = int((work / "rss").read_text().splitlines()[-1]) * 1024
        if kernel <= 0:
            raise RuntimeError(f"Invalid kernel RSS measurement for {command[0]}")
        return Measurement(
            process.returncode,
            (work / "stdout").read_text(errors="replace"),
            (work / "stderr").read_text(errors="replace"),
            seconds,
            max(kernel, peak),
            kernel,
            peak,
        )


def pair(commands, time_binary, sha=False):
    a, b = [measure(command, time_binary) for command in commands]
    combined = Measurement(
        a.returncode or b.returncode,
        a.stdout + "\n---RIGHT---\n" + b.stdout,
        a.stderr + "\n---RIGHT---\n" + b.stderr,
        a.seconds + b.seconds,
        max(a.peak_rss_bytes, b.peak_rss_bytes),
        max(a.kernel_peak_rss_bytes, b.kernel_peak_rss_bytes),
        max(a.sampled_tree_rss_bytes, b.sampled_tree_rss_bytes),
    )
    if a.returncode or b.returncode:
        return None, combined

    def canonical(value):
        if sha:
            return value.split()[0]
        return sorted(
            tuple(line.split())
            for line in value.splitlines()
            if line.strip() and not line.startswith("#")
        )

    return canonical(a.stdout) == canonical(b.stdout), combined


def tools_for(case):
    if case["kind"] == "alignment":
        return [
            "SemantiSeq",
            "SHA-256",
            "samtools-default",
            "samtools-all",
            "samtools-semantic",
            "Picard-default",
            "Picard-configured",
        ]
    return ["SemantiSeq", "SHA-256", "bcftools-records"]


def run(tool, case, args, log):
    left, right = [ROOT / case[key] for key in ("baseline", "candidate")]
    reference, normalize = case.get("reference", ""), case.get("normalize") == "true"
    if tool == "SemantiSeq":
        command = [
            sys.executable,
            "-m",
            "semantiseq",
            str(left),
            str(right),
            "--threads",
            str(args.threads),
            "--json",
        ]
        if reference:
            command += ["--reference", reference]
        if normalize:
            command += ["--normalize"]
        commands = [command]
    elif tool == "SHA-256":
        commands = [[args.sha256sum, str(path)] for path in (left, right)]
    elif tool.startswith("samtools"):
        options = ["checksum", "-@", str(max(0, args.threads - 1)), "-T"]
        if tool == "samtools-all":
            options += ["-a"]
        elif tool == "samtools-semantic":
            options += [
                "-P",
                "-C",
                "-M",
                "-c",
                "-b",
                "0xfff",
                "-f",
                "0",
                "-F",
                "0",
                "-t",
                "*",
            ]
        if reference:
            options += ["--input-fmt-option", f"reference={reference}"]
        commands = [[args.samtools, *options, str(path)] for path in (left, right)]
    elif tool.startswith("Picard"):
        if case["case"] == "queryname_sort":
            return (
                "unsupported",
                None,
                None,
                "CompareSAMs requires matching sort orders",
            )
        command = [
            args.picard,
            f"-Xmx{args.picard_heap}",
            "CompareSAMs",
            str(left),
            str(right),
            f"O={log / 'picard-metrics.tsv'}",
            "QUIET=true",
            "VALIDATION_STRINGENCY=SILENT",
        ]
        if tool == "Picard-configured":
            command += ["LENIENT_HEADER=true", "COMPARE_MQ=true"]
        if reference:
            command += [f"REFERENCE_SEQUENCE={reference}"]
        commands = [command]
    else:
        commands = []
        for path in (left, right):
            command = [
                sys.executable,
                str(Path(__file__).with_name("variant_baseline.py")),
                str(path),
            ]
            if normalize:
                command += ["--reference", reference]
            commands.append(command)
    (log / "commands.json").write_text(json.dumps(commands, indent=2) + "\n")
    if len(commands) == 2:
        observed, result = pair(commands, args.time_binary, tool == "SHA-256")
    else:
        result = measure(commands[0], args.time_binary)
        observed = None
        if tool == "SemantiSeq" and result.returncode in (0, 1):
            try:
                value = json.loads(result.stdout)["equivalent"]
                if isinstance(value, bool):
                    observed = value
            except (ValueError, KeyError):
                pass
        elif tool.startswith("Picard") and result.returncode in (0, 1):
            if (log / "picard-metrics.tsv").is_file():
                observed = result.returncode == 0
    return "ok" if observed is not None else "error", observed, result, ""


def load_cases(work_dir):
    result = []
    for path in sorted(work_dir.glob("*/cases.tsv")):
        with path.open(newline="") as handle:
            result.extend(csv.DictReader(handle, delimiter="\t"))
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--work-dir", type=Path, default=ROOT / "paper/work-v2")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--sample")
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--seed", type=int, default=20260907)
    parser.add_argument("--samtools", default="samtools")
    parser.add_argument("--sha256sum", default="sha256sum")
    parser.add_argument("--picard", default="picard")
    parser.add_argument("--picard-heap", default="24g")
    parser.add_argument("--time-binary", default="/usr/bin/time")
    parser.add_argument("--tools", nargs="+")
    args = parser.parse_args()
    cases = [
        case
        for case in load_cases(args.work_dir)
        if not args.sample or case["sample"] == args.sample
    ]
    if not cases:
        raise SystemExit("No prepared cases match this run")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    provenance = {
        "argv": sys.argv,
        "host": platform.node(),
        "platform": platform.platform(),
        "python": sys.version,
        "cpu": platform.processor(),
        "slurm_job_id": os.environ.get("SLURM_JOB_ID"),
        "cpu_allocation": os.environ.get("SLURM_CPUS_PER_TASK"),
        "measurement": "max(kernel individual-process peak RSS, 10ms sampled tree RSS)",
        "seed": args.seed,
        "repeats": args.repeats,
    }
    with args.output.open("x", newline="") as handle:
        args.output.with_suffix(".provenance.json").write_text(
            json.dumps(provenance, indent=2) + "\n"
        )
        writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t")
        writer.writeheader()
        runs = []
        for case in cases:
            repeats = args.repeats if case.get("performance") == "true" else 1
            for repeat in range(1, repeats + 1):
                for tool in tools_for(case):
                    if not args.tools or tool in args.tools:
                        runs.append((case, repeat, tool))
        random.Random(args.seed).shuffle(runs)
        failures = 0
        for case, repeat, tool in runs:
            log = (
                args.output.parent
                / "logs"
                / args.output.stem
                / (f"{case['sample']}-{case['case']}-{tool}-{repeat}")
            )
            log.mkdir(parents=True, exist_ok=True)
            status, observed, result, note = run(tool, case, args, log)
            row = {
                key: case.get(key, "")
                for key in ("sample", "kind", "case", "expected_equal", "performance")
            }
            row.update(
                tool=tool,
                repeat=repeat,
                status=status,
                note=note,
                observed_equal="" if observed is None else str(observed).lower(),
                correct=""
                if observed is None
                else str(observed == (case["expected_equal"] == "true")).lower(),
            )
            for key in ("baseline", "candidate"):
                row[key + "_bytes"] = (ROOT / case[key]).stat().st_size
            if result:
                values = asdict(result)
                (log / "stdout.txt").write_text(values.pop("stdout"))
                (log / "stderr.txt").write_text(values.pop("stderr"))
                row.update(values)
            writer.writerow(row)
            handle.flush()
            failures += status == "error" or (
                tool == "SemantiSeq" and row["correct"] == "false"
            )
            print(
                case["sample"],
                case["case"],
                tool,
                repeat,
                status,
                row["correct"],
                flush=True,
            )
        if failures:
            raise SystemExit(
                f"{failures} execution errors or SemantiSeq control failures"
            )


if __name__ == "__main__":
    main()
