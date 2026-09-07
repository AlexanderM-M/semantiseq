#!/usr/bin/env bash
#SBATCH --job-name=semantiseq-prepare
#SBATCH --partition=large_jobs
#SBATCH --array=0-4%2
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=paper/results/v2/prepare-%A_%a.out
#SBATCH --error=paper/results/v2/prepare-%A_%a.err

set -euo pipefail

readonly ENV_PREFIX="/data/users/q228am/mambaforge/envs/semantiseq-paper-benchmark"
readonly SAMPLES=(Sample1 Sample2 Sample3 Sample4 Sample5)
readonly SAMPLE="${SAMPLES[SLURM_ARRAY_TASK_ID]}"

"${ENV_PREFIX}/bin/python" paper/scripts/prepare_cases.py \
    "${SAMPLE}" \
    --samtools "${ENV_PREFIX}/bin/samtools" \
    --threads "${SLURM_CPUS_PER_TASK}" \
    --perturbations \
    --reference /data/users/q228am/references/hg38.fa
