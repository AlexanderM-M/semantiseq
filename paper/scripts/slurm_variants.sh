#!/usr/bin/env bash
#SBATCH --job-name=semantiseq-variants
#SBATCH --partition=large_jobs
#SBATCH --array=0-9%2
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=paper/results/v2/variants-%A_%a.out
#SBATCH --error=paper/results/v2/variants-%A_%a.err
set -euo pipefail
readonly ENV_PREFIX="/data/users/q228am/mambaforge/envs/semantiseq-paper-benchmark"
readonly SAMPLES=(Variant1 Variant2 Variant3 Variant4 Variant5 Variant6 Variant7 Variant8 Variant9 ClinVar)
readonly SAMPLE="${SAMPLES[SLURM_ARRAY_TASK_ID]}"
export PATH="${ENV_PREFIX}/bin:${PATH}"
export PYTHONPATH="${PWD}/paper/results/v2/source/src"
export SEMANTISEQ_BENCHMARK_ROOT="${PWD}"
"${ENV_PREFIX}/bin/python" paper/results/v2/source/paper/scripts/benchmark_v2.py \
    --sample "${SAMPLE}" --threads "${SLURM_CPUS_PER_TASK}" --repeats 3 \
    --output "paper/results/v2/measurements-${SAMPLE}.tsv" \
    --sha256sum "${ENV_PREFIX}/bin/sha256sum" --time-binary "${ENV_PREFIX}/bin/time"
