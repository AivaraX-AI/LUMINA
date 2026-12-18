#!/usr/bin/env bash
# Submit from the repository root after activating your wsireg environment.
# Example for two cores: sbatch --array=0-1 examples/array.sh ihc data/ihc.csv results/ihc
set -euo pipefail
: "${SLURM_ARRAY_TASK_ID:?Submit as a zero-based Slurm job array}"
python -u registration/register.py "$@" --task-index "$SLURM_ARRAY_TASK_ID"
