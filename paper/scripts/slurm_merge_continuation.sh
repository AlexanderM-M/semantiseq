#!/usr/bin/env bash
#SBATCH --job-name=semantiseq-merge
#SBATCH --partition=large_jobs
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:15:00
#SBATCH --output=paper/results/v2/continuation/merge-%j.out
#SBATCH --error=paper/results/v2/continuation/merge-%j.err
set -euo pipefail
/data/users/q228am/mambaforge/envs/semantiseq-paper-figures/bin/python \
  paper/scripts/continue_benchmark.py merge
