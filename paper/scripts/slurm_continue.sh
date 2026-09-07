#!/usr/bin/env bash
#SBATCH --job-name=semantiseq-continue
#SBATCH --partition=large_jobs
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=paper/results/v2/continuation/job-%j.out
#SBATCH --error=paper/results/v2/continuation/job-%j.err
set -euo pipefail
readonly ENV_PREFIX="/data/users/q228am/mambaforge/envs/semantiseq-paper-benchmark"
export PATH="${ENV_PREFIX}/bin:${PATH}"
export PYTHONPATH="${PWD}/paper/results/v2/source/src"
export SEMANTISEQ_BENCHMARK_ROOT="${PWD}"
"${ENV_PREFIX}/bin/python" paper/scripts/continue_benchmark.py worker --index "$1"
