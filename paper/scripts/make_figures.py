#!/usr/bin/env python3
"""Generate publication-ready benchmark figures."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

ROOT = Path(__file__).resolve().parents[2]
PALETTE = {
    "SemantiSeq": "#0072B2",
    "SHA-256": "#999999",
    "samtools-default": "#009E73",
    "samtools-all": "#E69F00",
    "Picard-CompareSAMs": "#CC79A7",
}
TOOL_LABELS = {
    "SemantiSeq": "SemantiSeq",
    "SHA-256": "SHA-256",
    "samtools-default": "samtools checksum",
    "samtools-all": "samtools checksum -a",
    "Picard-CompareSAMs": "Picard CompareSAMs",
}
CASE_LABELS = {
    "recompression": "Recompression",
    "queryname_sort": "Query-name sort",
    "reverse_merge": "Reverse shard merge",
    "metadata_only": "Metadata-only header",
    "drop_record": "Record removal",
    "mapping_quality": "Mapping quality",
    "flag": "Alignment flag",
    "aux_tag": "Auxiliary tag",
    "position": "Reference position",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--summary-dir",
        type=Path,
        default=ROOT / "paper" / "results" / "summary",
    )
    parser.add_argument("--output-dir", type=Path, default=ROOT / "paper" / "figures")
    return parser.parse_args()


def save(figure: plt.Figure, output_dir: Path, stem: str) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    figure.savefig(output_dir / f"{stem}.pdf", bbox_inches="tight")
    figure.savefig(output_dir / f"{stem}.svg", bbox_inches="tight")
    figure.savefig(output_dir / f"{stem}.png", bbox_inches="tight", dpi=350)
    plt.close(figure)


def correctness_figure(frame: pd.DataFrame, output_dir: Path) -> None:
    matrix = frame.pivot(index="case", columns="tool", values="accuracy")
    ordered_tools = [tool for tool in PALETTE if tool in matrix.columns]
    ordered_cases = [case for case in CASE_LABELS if case in matrix.index]
    matrix = matrix.reindex(index=ordered_cases, columns=ordered_tools)
    matrix = matrix.rename(index=CASE_LABELS, columns=TOOL_LABELS)
    figure, axis = plt.subplots(figsize=(8.0, 4.8))
    sns.heatmap(
        matrix,
        vmin=0,
        vmax=1,
        cmap=sns.color_palette("crest", as_cmap=True),
        annot=True,
        fmt=".2f",
        linewidths=0.5,
        cbar_kws={"label": "Fraction correctly classified"},
        ax=axis,
    )
    axis.set(xlabel="Method", ylabel="Controlled transformation")
    axis.tick_params(axis="x", rotation=25)
    axis.tick_params(axis="y", rotation=0)
    if len(ordered_cases) > 4:
        axis.axhline(4, color="white", linewidth=2.5)
    figure.tight_layout()
    save(figure, output_dir, "figure1-correctness")


def resource_figure(frame: pd.DataFrame, output_dir: Path) -> None:
    subset = frame[frame["case"] == "recompression"].copy()
    subset["input_gib"] = subset["total_input_bytes"] / 1024**3
    subset["peak_rss_mib"] = subset["peak_rss_bytes"] / 1024**2
    figure, axes = plt.subplots(1, 2, figsize=(9.0, 3.8))
    for tool in PALETTE:
        values = subset[subset["tool"] == tool].sort_values("input_gib")
        if values.empty:
            continue
        color = PALETTE.get(tool, "#333333")
        axes[0].plot(
            values["input_gib"],
            values["seconds"],
            marker="o",
            label=TOOL_LABELS[tool],
            color=color,
        )
        axes[1].plot(
            values["input_gib"],
            values["peak_rss_mib"],
            marker="o",
            label=tool,
            color=color,
        )
    for axis in axes:
        axis.set_xscale("log")
        axis.grid(alpha=0.25)
        axis.set_xlabel("Total paired input size (GiB)")
    axes[0].set_yscale("log")
    axes[0].set_ylabel("Wall time (s)")
    axes[1].set_ylabel("Peak resident memory (MiB)")
    handles, labels = axes[0].get_legend_handles_labels()
    figure.legend(handles, labels, loc="upper center", ncol=3, frameon=False)
    figure.tight_layout(rect=(0, 0, 1, 0.86))
    save(figure, output_dir, "figure2-resources")


def main() -> None:
    args = parse_args()
    sns.set_theme(style="whitegrid", context="paper", font_scale=1.1)
    accuracy = pd.read_csv(args.summary_dir / "accuracy.tsv", sep="\t")
    performance = pd.read_csv(args.summary_dir / "performance.tsv", sep="\t")
    correctness_figure(accuracy, args.output_dir)
    resource_figure(performance, args.output_dir)


if __name__ == "__main__":
    main()
