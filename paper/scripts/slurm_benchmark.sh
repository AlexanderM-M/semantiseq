#!/usr/bin/env bash
#SBATCH --job-name=semantiseq-benchmark
#SBATCH --partition=large_jobs
#SBATCH --array=0-4%2
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=2-00:00:00
#SBATCH --output=paper/results/v2/benchmark-%A_%a.out
#SBATCH --error=paper/results/v2/benchmark-%A_%a.err

set -euo pipefail

readonly ENV_PREFIX="/data/users/q228am/mambaforge/envs/semantiseq-paper-benchmark"
readonly SAMPLES=(Sample1 Sample2 Sample3 Sample4 Sample5)
readonly SAMPLE="${SAMPLES[SLURM_ARRAY_TASK_ID]}"
export PATH="${ENV_PREFIX}/bin:${PATH}"
export PYTHONPATH="${PWD}/paper/results/v2/source/src"
export SEMANTISEQ_BENCHMARK_ROOT="${PWD}"

"${ENV_PREFIX}/bin/python" paper/results/v2/source/paper/scripts/benchmark_v2.py \
    --sample "${SAMPLE}" \
    --output "paper/results/v2/measurements-${SAMPLE}.tsv" \
    --threads "${SLURM_CPUS_PER_TASK}" \
    --repeats 3 \
    --time-binary "${ENV_PREFIX}/bin/time" \
    --sha256sum "${ENV_PREFIX}/bin/sha256sum" \
    --samtools "${ENV_PREFIX}/bin/samtools" \
    --picard "${ENV_PREFIX}/bin/picard" \
    --picard-heap 24g
