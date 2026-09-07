#!/usr/bin/env bash
#SBATCH --job-name=semantiseq-finalize
#SBATCH --partition=large_jobs
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=04:00:00
#SBATCH --output=paper/results/v2/finalize-%j.out
#SBATCH --error=paper/results/v2/finalize-%j.err
set -euo pipefail
/data/users/q228am/mambaforge/envs/semantiseq-paper-benchmark/bin/python \
    paper/scripts/finalize_v2.py
