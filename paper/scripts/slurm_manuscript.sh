#!/usr/bin/env bash
#SBATCH --job-name=semantiseq-manuscript
#SBATCH --partition=large_jobs
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=paper/manuscript/refresh-%j.out
#SBATCH --error=paper/manuscript/refresh-%j.err
set -euo pipefail

/data/users/q228am/mambaforge/envs/semantiseq-paper-figures/bin/python \
    paper/scripts/refresh_manuscript.py --require-final
