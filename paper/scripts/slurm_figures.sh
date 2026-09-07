#!/usr/bin/env bash
#SBATCH --job-name=semantiseq-figures
#SBATCH --partition=large_jobs
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=paper/results/v2/figures-%j.out
#SBATCH --error=paper/results/v2/figures-%j.err

set -euo pipefail

readonly BENCHMARK_PREFIX="/data/users/q228am/mambaforge/envs/semantiseq-paper-benchmark"
readonly FIGURE_PREFIX="/data/users/q228am/mambaforge/envs/semantiseq-paper-figures"
export MPLCONFIGDIR="${SLURM_TMPDIR:-/tmp}/semantiseq-matplotlib"

mkdir -p "${MPLCONFIGDIR}"
export PYTHONPATH="${PWD}/paper/results/v2/source/src"
"${FIGURE_PREFIX}/bin/python" paper/scripts/summarize_v2.py
"${FIGURE_PREFIX}/bin/python" paper/scripts/figures_v2.py
"${BENCHMARK_PREFIX}/bin/python" paper/scripts/workflow_example.py
