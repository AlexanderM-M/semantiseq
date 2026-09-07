#!/usr/bin/env python3
"""Run correctness and resource benchmarks over prepared BAM pairs."""

from __future__ import annotations

import argparse
import csv
import json
import random
import subprocess
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

import psutil

ROOT = Path(__file__).resolve().parents[2]


@dataclass
class Measurement:
    returncode: int
    stdout: str
    stderr: str
    seconds: float
    peak_rss_bytes: int


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--work-dir", type=Path, default=ROOT / "paper" / "work")
    parser.add_argument(
        "--output",
        type=Path,
        default=ROOT / "paper" / "results" / "raw" / "benchmark.tsv",
    )
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--repeats", type=int, default=1)
    parser.add_argument("--seed", type=int, default=20260904)
    parser.add_argument("--semantiseq", default="semantiseq")
    parser.add_argument("--sha256sum", default="sha256sum")
    parser.add_argument("--samtools", default="samtools")
    parser.add_argument("--picard", default="picard")
    parser.add_argument("--picard-heap", default="24g")
    return parser.parse_args()


def measure(command: list[str]) -> Measurement:
    with tempfile.TemporaryDirectory(prefix="semantiseq-paper-command-") as directory:
        stdout_path = Path(directory) / "stdout"
        stderr_path = Path(directory) / "stderr"
        started = time.perf_counter()
        with stdout_path.open("wb") as stdout, stderr_path.open("wb") as stderr:
            process = subprocess.Popen(command, stdout=stdout, stderr=stderr)
            root = psutil.Process(process.pid)
            peak = 0
            while process.poll() is None:
                try:
                    descendants = root.children(recursive=True)
                    peak = max(
                        peak,
                        root.memory_info().rss
                        + sum(child.memory_info().rss for child in descendants),
                    )
                except (psutil.NoSuchProcess, psutil.AccessDenied):
                    pass
                time.sleep(0.02)
            returncode = process.wait()
        elapsed = time.perf_counter() - started
        return Measurement(
            returncode,
            stdout_path.read_text(errors="replace"),
            stderr_path.read_text(errors="replace"),
            elapsed,
            peak,
        )


def comparable_checksum_output(output: str) -> tuple[tuple[str, ...], ...]:
    return tuple(
        tuple(line.split())
        for line in output.splitlines()
        if line.strip() and not line.startswith("#")
    )


def sha256_digest(output: str) -> str:
    """Return only the digest, excluding the input filename."""
    fields = output.split()
    return fields[0] if fields else ""


def run_pair(
    left_command: list[str],
    right_command: list[str],
    normalize: Callable[[str], object] = comparable_checksum_output,
) -> tuple[bool | None, Measurement]:
    left = measure(left_command)
    right = measure(right_command)
    combined = Measurement(
        max(left.returncode, right.returncode),
        left.stdout + "\n---RIGHT---\n" + right.stdout,
        left.stderr + "\n---RIGHT---\n" + right.stderr,
        left.seconds + right.seconds,
        max(left.peak_rss_bytes, right.peak_rss_bytes),
    )
    if left.returncode != 0 or right.returncode != 0:
        return None, combined
    return normalize(left.stdout) == normalize(right.stdout), combined


def semantiseq_runner(
    args: argparse.Namespace, left: Path, right: Path, _: Path
) -> tuple[bool | None, Measurement]:
    result = measure(
        [
            args.semantiseq,
            str(left),
            str(right),
            "--threads",
            str(args.threads),
            "--json",
        ]
    )
    if result.returncode not in (0, 1):
        return None, result
    try:
        return bool(json.loads(result.stdout)["equivalent"]), result
    except (json.JSONDecodeError, KeyError):
        return None, result


def sha256_runner(
    args: argparse.Namespace, left: Path, right: Path, _: Path
) -> tuple[bool | None, Measurement]:
    return run_pair(
        [args.sha256sum, str(left)],
        [args.sha256sum, str(right)],
        normalize=sha256_digest,
    )


def samtools_default_runner(
    args: argparse.Namespace, left: Path, right: Path, _: Path
) -> tuple[bool | None, Measurement]:
    additional_threads = max(0, args.threads - 1)
    return run_pair(
        [args.samtools, "checksum", "-@", str(additional_threads), "-T", str(left)],
        [args.samtools, "checksum", "-@", str(additional_threads), "-T", str(right)],
    )


def samtools_all_runner(
    args: argparse.Namespace, left: Path, right: Path, _: Path
) -> tuple[bool | None, Measurement]:
    additional_threads = max(0, args.threads - 1)
    return run_pair(
        [
            args.samtools,
            "checksum",
            "-@",
            str(additional_threads),
            "-a",
            "-T",
            str(left),
        ],
        [
            args.samtools,
            "checksum",
            "-@",
            str(additional_threads),
            "-a",
            "-T",
            str(right),
        ],
    )


def picard_runner(
    args: argparse.Namespace, left: Path, right: Path, log_dir: Path
) -> tuple[bool | None, Measurement]:
    metrics = log_dir / "picard-metrics.tsv"
    metrics.unlink(missing_ok=True)
    result = measure(
        [
            args.picard,
            f"-Xmx{args.picard_heap}",
            "CompareSAMs",
            str(left),
            str(right),
            f"O={metrics}",
            "QUIET=true",
            "VALIDATION_STRINGENCY=SILENT",
        ]
    )
    if result.returncode in (0, 1) and metrics.is_file():
        return result.returncode == 0, result
    return None, result


RUNNERS: dict[
    str,
    Callable[[argparse.Namespace, Path, Path, Path], tuple[bool | None, Measurement]],
] = {
    "SemantiSeq": semantiseq_runner,
    "SHA-256": sha256_runner,
    "samtools-default": samtools_default_runner,
    "samtools-all": samtools_all_runner,
    "Picard-CompareSAMs": picard_runner,
}


def cases(work_dir: Path) -> list[dict[str, str]]:
    result = []
    for path in sorted(work_dir.glob("Sample*/cases.tsv")):
        with path.open(newline="") as handle:
            result.extend(csv.DictReader(handle, delimiter="\t"))
    if not result:
        raise SystemExit(f"no case manifests found under {work_dir}")
    return result


def main() -> None:
    args = parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    log_root = args.output.parent / "logs"
    log_root.mkdir(parents=True, exist_ok=True)
    fields = (
        "sample",
        "case",
        "expected_equal",
        "tool",
        "repeat",
        "observed_equal",
        "correct",
        "returncode",
        "seconds",
        "peak_rss_bytes",
        "baseline_bytes",
        "candidate_bytes",
    )
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for case_number, case in enumerate(cases(args.work_dir)):
            left = ROOT / case["baseline"]
            right = ROOT / case["candidate"]
            expected = case["expected_equal"] == "true"
            repeat_count = args.repeats if case["case"] == "recompression" else 1
            runs = [
                (tool, runner, repeat)
                for repeat in range(1, repeat_count + 1)
                for tool, runner in RUNNERS.items()
            ]
            random.Random(args.seed + case_number).shuffle(runs)
            for tool, runner, repeat in runs:
                slug = f"{case['sample']}-{case['case']}-{tool}-{repeat}".replace(
                    "/", "_"
                )
                log_dir = log_root / slug
                log_dir.mkdir(parents=True, exist_ok=True)
                observed, measurement = runner(args, left, right, log_dir)
                (log_dir / "stdout.txt").write_text(measurement.stdout)
                (log_dir / "stderr.txt").write_text(measurement.stderr)
                writer.writerow(
                    {
                        "sample": case["sample"],
                        "case": case["case"],
                        "expected_equal": str(expected).lower(),
                        "tool": tool,
                        "repeat": repeat,
                        "observed_equal": (
                            "error" if observed is None else str(observed).lower()
                        ),
                        "correct": (
                            "false"
                            if observed is None
                            else str(observed == expected).lower()
                        ),
                        "returncode": measurement.returncode,
                        "seconds": f"{measurement.seconds:.6f}",
                        "peak_rss_bytes": measurement.peak_rss_bytes,
                        "baseline_bytes": left.stat().st_size,
                        "candidate_bytes": right.stat().st_size,
                    }
                )
                handle.flush()


if __name__ == "__main__":
    main()
