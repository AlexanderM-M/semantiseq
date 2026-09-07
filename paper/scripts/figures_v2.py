#!/usr/bin/env python3
"""Figures for the Application Note: task coverage and repeated resource costs."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap

ROOT = Path(__file__).resolve().parents[2]
INPUT = ROOT / "paper/results/v2"
OUTPUT = ROOT / "paper/figures/v2"
TOOLS = [
    "SemantiSeq",
    "samtools-semantic",
    "samtools-default",
    "samtools-all",
    "Picard-configured",
    "Picard-default",
    "SHA-256",
    "bcftools-records",
]
LABELS = {
    "samtools-semantic": "samtools, order independent",
    "samtools-default": "samtools, default",
    "samtools-all": "samtools -a",
    "Picard-configured": "Picard, configured",
    "Picard-default": "Picard, default",
    "bcftools-records": "bcftools record text",
}
CASES = {
    "recompression": "BAM recompression",
    "queryname_sort": "Query-name sorting",
    "reverse_merge": "Reverse shard merge",
    "metadata_only": "Provenance metadata",
    "bam_cram": "BAM–CRAM 3.0",
    "drop_record": "Record removal",
    "mapping_quality": "Mapping quality",
    "flag": "Duplicate flag",
    "aux_tag": "Auxiliary tag",
    "position": "Reference position",
    "vcf_bgzip": "VCF compression",
    "vcf_bcf": "VCF–BCF",
    "record_order": "Record ordering",
    "genotype": "Genotype",
    "quality": "Variant quality",
    "header_definition": "Structural header definition",
    "representation_raw": "Padded allele, raw",
    "normalization": "Padded allele, normalized",
    "normalization_drop": "Record removal, normalized",
}


def save(fig, stem):
    for suffix in ("pdf", "svg", "png"):
        fig.savefig(OUTPUT / f"{stem}.{suffix}", bbox_inches="tight", dpi=350)
    plt.close(fig)


def main():
    OUTPUT.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.size": 8, "svg.fonttype": "none"})
    frame = pd.read_csv(INPUT / "summary/classifications.tsv", sep="\t")
    fig, axes = plt.subplots(
        1, 2, figsize=(12, 5.8), gridspec_kw={"width_ratios": [7, 4]}
    )
    for ax, kind in zip(axes, ("alignment", "variant")):
        subset = frame[frame.kind == kind]
        cases = [c for c in CASES if c in set(subset.case)]
        methods = [t for t in TOOLS if t in set(subset.tool)]
        values = np.zeros((len(cases), len(methods)))
        annotations = {}
        for i, case in enumerate(cases):
            for j, tool in enumerate(methods):
                group = subset[(subset.case == case) & (subset.tool == tool)]
                supported = group[group.status == "ok"]
                if supported.empty:
                    values[i, j], annotations[i, j] = -1, "N/A"
                else:
                    correct = supported.correct.astype(str).str.lower().eq("true").sum()
                    values[i, j] = correct / len(supported)
                    annotations[i, j] = f"{correct}/{len(supported)}"
        # Gray denotes unsupported; blue intensity denotes agreement with the task.
        cmap = ListedColormap(["#dedede", "#fbe9d0", "#92c5de", "#2166ac"])
        colors = np.where(
            values < 0, 0, np.where(values == 0, 1, np.where(values == 1, 3, 2))
        )
        ax.imshow(colors, cmap=cmap, vmin=0, vmax=3, aspect="auto")
        for (i, j), label in annotations.items():
            ax.text(
                j,
                i,
                label,
                ha="center",
                va="center",
                color="white" if colors[i, j] == 3 else "black",
            )
        ax.set_xticks(
            range(len(methods)),
            [LABELS.get(t, t) for t in methods],
            rotation=45,
            ha="right",
        )
        ax.set_yticks(range(len(cases)), [CASES[c] for c in cases])
        ax.set_title(
            "A  Alignment tasks" if kind == "alignment" else "B  Variant tasks"
        )
    fig.suptitle(
        "Comparisons matching the declared task / supported comparisons", y=1.01
    )
    fig.tight_layout()
    save(fig, "figure1-task-coverage")

    performance = pd.read_csv(INPUT / "summary/performance.tsv", sep="\t")
    raw = pd.read_csv(INPUT / "benchmark.tsv", sep="\t")
    fig, axes = plt.subplots(2, 3, figsize=(12, 6))
    palette = dict(zip(TOOLS, plt.get_cmap("tab10").colors))
    for column, case in enumerate(("recompression", "bam_cram", "vcf_bcf")):
        subset = performance[performance.case == case]
        for tool in TOOLS:
            group = subset[subset.tool == tool].copy()
            if group.empty:
                continue
            group["gib"] = (group.baseline_bytes + group.candidate_bytes) / 2**30
            group = group.sort_values("gib")
            color = palette[tool]
            for row, value, low, high, scale in (
                (0, "seconds", "seconds_min", "seconds_max", 1),
                (1, "peak_rss_bytes", "rss_min", "rss_max", 2**20),
            ):
                ax = axes[row, column]
                ax.errorbar(
                    group.gib,
                    group[value] / scale,
                    yerr=[
                        (group[value] - group[low]) / scale,
                        (group[high] - group[value]) / scale,
                    ],
                    marker="o",
                    markersize=3,
                    linewidth=1,
                    capsize=2,
                    label=LABELS.get(tool, tool),
                    color=color,
                )
                reps = raw[
                    (raw.case == case) & (raw.tool == tool) & (raw.status == "ok")
                ]
                ax.scatter(
                    (reps.baseline_bytes + reps.candidate_bytes) / 2**30,
                    reps[value] / scale,
                    s=8,
                    alpha=0.35,
                    color=color,
                )
        axes[0, column].set_title(CASES[case])
        for row in range(2):
            ax = axes[row, column]
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.grid(alpha=0.2)
            ax.set_xlabel("Paired input size (GiB)")
        axes[0, column].set_ylabel("Wall time (s)")
        axes[1, column].set_ylabel("Estimated peak RSS (MiB)")
    handles, labels = [], []
    for ax in axes[0]:
        h, labels_here = ax.get_legend_handles_labels()
        for handle, label in zip(h, labels_here):
            if label not in labels:
                handles.append(handle)
                labels.append(label)
    fig.legend(handles, labels, loc="upper center", ncol=4, frameon=False)
    fig.tight_layout(rect=(0, 0, 1, 0.88))
    save(fig, "figure2-resources")


if __name__ == "__main__":
    main()
