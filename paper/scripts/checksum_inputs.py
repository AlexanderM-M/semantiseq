#!/usr/bin/env python3
"""Write checksums for every pseudonymized local BAM input and index."""

from __future__ import annotations

import argparse
import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--data-dir", type=Path, default=ROOT / "paper" / "data" / "raw"
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=ROOT / "paper" / "data" / "input-checksums.sha256",
    )
    return parser.parse_args()


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    args = parse_args()
    paths = sorted(
        path
        for path in args.data_dir.rglob("*")
        if path.is_file() and path.suffix in {".bam", ".bai"}
    )
    if not paths:
        raise SystemExit(f"no BAM inputs found under {args.data_dir}")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.output.with_suffix(args.output.suffix + ".partial")
    try:
        with temporary.open("w") as handle:
            for path in paths:
                handle.write(f"{sha256(path)}  {path.relative_to(ROOT)}\n")
                handle.flush()
        temporary.replace(args.output)
    finally:
        temporary.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
