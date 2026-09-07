# SemantiSeq publication benchmark

The active benchmark targets a **Bioinformatics Advances Application Note**.
See [METHODS-v2.md](METHODS-v2.md) for the design, comparator semantics,
resource-measurement limits, and manuscript scope.

The public package contains the evaluated source snapshot, benchmark scripts,
environment locks, pseudonymous inventories, and completed sample-group
measurement tables identified in `results/v2/public-snapshot.json`.
The [synthetic reproduction example](PUBLIC-REPRODUCTION.md) runs without
biological-data access. Manuscript drafts and individual-record reports are
maintained locally and are not part of this public package.

## Current and historical outputs

- The local `results/raw/benchmark.tsv`, `results/summary/`, and original figures
  are the historical v1 BAM-only run, preserved unchanged outside the public
  package. Their aggregate rankings
  and zero-RSS measurements must not be used as the revised publication result.
- `work-v2/` contains the new derived BAM, CRAM 3.0, VCF, and BCF cases.
- `data/variants.tsv` records pseudonymous source inventories and checksums.
- `results/v2/measurements-*.tsv` contains the new per-sample raw measurements.
  The initial public snapshot includes only complete sample groups; the
  remaining largest-sample results will be added after validation. A missing
  final summary is not evidence that the full experiment has finished.
- `results/v2/source.tar.gz` archives the exact development source and benchmark
  scripts; `source-build.json` records its identity. The measured build is
  **1.1.1.dev0**, not the published 1.1.0 release.
- `results/v2/summary/` and `figures/v2/` are generated only after the complete
  run matrix passes validation. The planned matrix has 769 rows for 125 cases,
  including ten unsupported Picard sorting entries.
- `results/v2/workflow/` contains passing and failing pipeline examples with
  JSON, HTML, and JUnit outputs.

## Environments and inputs

The existing readable Conda definitions and byte-pinned Linux locks remain in
`environments/`. The benchmark uses Python 3.11.11, pysam 0.23.0 (bundled
HTSlib/bcftools 1.21), samtools 1.24, Picard 3.3.0, and GNU time 1.9. The Python
method is loaded from the archived source via PYTHONPATH, overriding the
installed SemantiSeq 1.1.0 package. Variant record-text comparisons use bundled
bcftools through pysam; their Python startup and processing are included.

The local hg38 FASTA is `/data/users/q228am/references/hg38.fa`. Original BAMs
and indexes are identified by `data/manifest.tsv` and
`data/input-checksums.sha256`. Original VCF source paths are retained in the
ignored `data/variant-sources.local.tsv`. The nine final SV callsets and ClinVar
source reside under the local nanopore-brain-tumor-pipeline directory. Access
and redistribution arrangements still need to be documented for submission.

## Reproduction

Create environments from the explicit Conda locks, then restore the source
archive into `results/v2/source` (the archive top directory is
`semantiseq-benchmark-source`). On a different cluster, adapt environment paths
and Slurm resource directives. All generated data remain local and ignored.

Prepare all five samples with `prepare_cases.py --perturbations --reference
/path/to/hg38.fa`; `slurm_prepare.sh` runs this as an array. Prepare the VCF
suite with:

```bash
python paper/scripts/prepare_variants.py \
  --pipeline /path/to/nanopore-brain-tumor-pipeline \
  --reference /path/to/hg38.fa
```

`slurm_benchmark.sh` runs the five BAM/CRAM samples and `slurm_variants.sh` runs
nine SV samples plus ClinVar. Both run the archived measurement code and load
the archived SemantiSeq source. Submit `slurm_figures.sh` with an `afterok`
dependency on both benchmark arrays. The wrapper validates the full matrix,
builds summary tables and figures with repeat variability, and verifies the
pipeline example. Measurement files use exclusive creation: reruns require a
new output path rather than overwriting existing evidence.

Submit `slurm_finalize.sh` after the figure job succeeds. It verifies the frozen
source, final matrix, figures, and workflow outputs; hashes every distinct input
including the reference; and updates `results/v2/run-status.json` to complete.

The active Sample5 run was continued after 49 completed rows using three
separate eight-CPU jobs, preserving all prior measurements and the frozen
measurement code. Jobs 1042209, 1042210, and 1042211 feed merge job 1042212;
figure job 1042169 now depends on that merge. The existing final audit and
manuscript dependencies remain in place. See `results/v2/continuation/plan.json`
and the scheduling amendment in METHODS-v2.md. Do not rerun the original
sample command over its existing output.

For a new development run, use a separate results directory/source snapshot.
`freeze_source.py` intentionally refuses to overwrite the existing snapshot.
The legacy `run_benchmarks.py`, `summarize.py`, and `make_figures.py` remain only
for inspection of the original experiment; the revised workflow uses the
`*_v2.py` scripts.
