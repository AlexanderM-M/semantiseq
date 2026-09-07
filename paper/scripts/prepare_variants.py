#!/usr/bin/env python3
"""Prepare pseudonymized real SV cases and reference-validated ClinVar controls."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path

import pysam
from pysam import bcftools

ROOT = Path(__file__).resolve().parents[2]
FIELDS = (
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


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def write_cases(directory, label, entries):
    with (directory / "cases.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t")
        writer.writeheader()
        for (
            name,
            baseline,
            candidate,
            equal,
            reference,
            normalize,
            performance,
        ) in entries:
            writer.writerow(
                dict(
                    sample=label,
                    case=name,
                    baseline=baseline.relative_to(ROOT),
                    candidate=candidate.relative_to(ROOT),
                    expected_equal=str(equal).lower(),
                    kind="variant",
                    reference=str(reference or ""),
                    normalize=str(normalize).lower(),
                    performance=str(performance).lower(),
                )
            )


def prepare_sv(source, directory, label):
    directory.mkdir(parents=True, exist_ok=True)
    baseline = directory / "baseline.vcf"
    # Keep source identifiers out of generated sample labels and tracked inventories.
    with pysam.VariantFile(str(source)) as handle:
        names = list(handle.header.samples)
        needs_end = "END" not in handle.header.info
    with gzip.open(source, "rt") as handle, baseline.open("w") as output:
        for line in handle:
            if line.startswith("#CHROM") and needs_end:
                output.write(
                    '##INFO=<ID=END,Number=1,Type=Integer,Description="End position">\n'
                )
            for number, name in enumerate(names, 1):
                line = line.replace(name, f"{label}_Sample{number}")
            output.write(line)
    with pysam.VariantFile(str(baseline)) as handle:
        records = list(handle)
        header = handle.header.copy()
    # Stabilize HTSlib's explicit END representation once, before deriving cases.
    canonical = directory / "canonical.vcf"
    with pysam.VariantFile(str(canonical), "w", header=header) as output:
        for record in records:
            output.write(record)
    canonical.replace(baseline)
    with pysam.VariantFile(str(baseline)) as handle:
        records = list(handle)
        header = handle.header.copy()
    if not records:
        raise ValueError(f"Empty VCF: {label}")
    entries = []
    for name in (
        "vcf_bgzip",
        "vcf_bcf",
        "record_order",
        "metadata_only",
        "drop_record",
        "genotype",
        "quality",
        "header_definition",
    ):
        suffix = (
            ".bcf"
            if name == "vcf_bcf"
            else ".vcf.gz"
            if name == "vcf_bgzip"
            else ".vcf"
        )
        candidate = directory / (name + suffix)
        changed_header = header.copy()
        if name == "metadata_only":
            changed_header.add_meta("source", value="SemantiSeq benchmark metadata")
        if name == "header_definition":
            changed_header.filters.add(
                "BenchmarkFilter", None, None, "New filter definition"
            )
        selected = list(reversed(records)) if name == "record_order" else records
        mode = "wb" if suffix == ".bcf" else "wz" if suffix == ".vcf.gz" else "w"
        with pysam.VariantFile(str(candidate), mode, header=changed_header) as output:
            for index, original in enumerate(selected):
                if index == 0 and name == "drop_record":
                    continue
                record = original.copy()
                record.translate(changed_header)
                if index == 0 and name == "genotype":
                    sample = next(iter(record.samples.values()))
                    old = sample.get("GT")
                    if old is None:
                        raise ValueError("Genotype control requires GT")
                    sample["GT"] = tuple(0 if value == 1 else 1 for value in old)
                if index == 0 and name == "quality":
                    record.qual = (record.qual or 0) + 1
                output.write(record)
        entries.append(
            (
                name,
                baseline,
                candidate,
                name in {"vcf_bgzip", "vcf_bcf", "record_order", "metadata_only"},
                None,
                False,
                name == "vcf_bcf",
            )
        )
    write_cases(directory, label, entries)
    return len(records)


def prepare_normalization(source, reference, directory):
    """Select explicit biallelic indels; construct an equivalent padded representation.

    Every REF and added padding base is checked against the supplied FASTA.
    No claim of clinical truth or independence from bcftools is made.
    """
    directory.mkdir(parents=True, exist_ok=True)
    header = pysam.VariantHeader()
    selected, inspected, mismatches = [], 0, 0
    with (
        pysam.FastaFile(str(reference)) as fasta,
        pysam.VariantFile(str(source)) as vcf,
    ):
        for record in vcf:
            if len(record.alts or []) != 1:
                continue
            alt = record.alts[0]
            if any(base not in "ACGT" for base in record.ref + alt):
                continue
            if len(record.ref) == len(alt) or max(len(record.ref), len(alt)) > 50:
                continue
            chrom = (
                record.contig
                if record.contig.startswith("chr")
                else "chr" + record.contig
            )
            if chrom not in fasta.references or record.start < 1:
                continue
            inspected += 1
            if (
                fasta.fetch(chrom, record.start, record.stop).upper()
                != record.ref.upper()
            ):
                mismatches += 1
                continue
            prefix = fasta.fetch(chrom, record.start - 1, record.start).upper()
            if prefix not in "ACGT":
                continue
            if chrom not in header.contigs:
                header.contigs.add(chrom, length=fasta.get_reference_length(chrom))
            selected.append((chrom, record.start, record.ref, alt, prefix))
            if len(selected) == 100:
                break
    if len(selected) < 20:
        raise ValueError("Too few reference-matching explicit ClinVar indels")
    baseline, padded, changed = [
        directory / name for name in ("baseline.vcf", "padded.vcf", "dropped.vcf")
    ]
    with (
        pysam.VariantFile(str(baseline), "w", header=header) as a,
        pysam.VariantFile(str(padded), "w", header=header) as b,
        pysam.VariantFile(str(changed), "w", header=header) as c,
    ):
        for index, (chrom, start, ref, alt, prefix) in enumerate(selected):
            a.write(a.new_record(contig=chrom, start=start, alleles=(ref, alt)))
            r = b.new_record(
                contig=chrom, start=start - 1, alleles=(prefix + ref, prefix + alt)
            )
            b.write(r)
            if index:
                c.write(r)
    # Verify the constructed positive independently by comparing bcftools output.
    normalized = []
    for path in (baseline, padded):
        output = directory / (path.stem + ".normalized.vcf")
        bcftools.norm(
            "-f",
            str(reference),
            "-m",
            "-any",
            "-Ov",
            "-o",
            str(output),
            str(path),
            catch_stdout=False,
        )
        normalized.append(
            sorted(
                line
                for line in output.read_text().splitlines()
                if not line.startswith("#")
            )
        )
    if normalized[0] != normalized[1]:
        raise ValueError("Constructed normalization truth did not validate")
    entries = [
        ("representation_raw", baseline, padded, False, None, False, False),
        ("normalization", baseline, padded, True, reference, True, False),
        ("normalization_drop", baseline, changed, False, reference, True, False),
    ]
    write_cases(directory, "ClinVar", entries)
    (directory / "selection.json").write_text(
        json.dumps(
            dict(
                selected=len(selected),
                inspected=inspected,
                excluded_ref_mismatch=mismatches,
                construction="prepend one reference-matching base to REF and ALT",
            ),
            indent=2,
        )
    )
    return len(selected)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--pipeline", type=Path, required=True)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "paper/work-v2")
    args = parser.parse_args()
    sources = sorted(
        args.pipeline.glob("results/*/sv/*/*.high_confidence.vcf.gz"),
        key=lambda p: (p.stat().st_size, str(p)),
    )
    if len(sources) != 9:
        raise SystemExit(f"Expected nine final SV VCFs, found {len(sources)}")
    inventory, local = [], []
    for number, source in enumerate(sources, 1):
        label = f"Variant{number}"
        count = prepare_sv(source, args.output_dir / label, label)
        inventory.append(
            (
                label,
                "pipeline structural variants",
                count,
                source.stat().st_size,
                digest(source),
            )
        )
        local.append((label, str(source)))
    source = args.pipeline / "reference/clinvar/clinvar.vcf.gz"
    count = prepare_normalization(source, args.reference, args.output_dir / "ClinVar")
    inventory.append(
        (
            "ClinVar",
            "reference-validated ClinVar indel subset",
            count,
            source.stat().st_size,
            digest(source),
        )
    )
    local.append(("ClinVar", str(source)))
    for path, fields, rows in (
        (
            ROOT / "paper/data/variants.tsv",
            ("sample", "description", "records", "source_bytes", "source_sha256"),
            inventory,
        ),
        (ROOT / "paper/data/variant-sources.local.tsv", ("sample", "source"), local),
    ):
        with path.open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(fields)
            writer.writerows(rows)


if __name__ == "__main__":
    main()
