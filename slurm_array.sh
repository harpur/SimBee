#!/bin/bash
# Full grid: 607 scenarios x 50 replicates. One array task = one scenario.
# Rough cost per replicate (1 core): ~1 min at N <= 250, ~2 min at N = 1000
# with the dynamic feral population; about half that with feralMode=static.
# Tasks resume where they stopped, so resubmitting after a timeout is safe.
#SBATCH --job-name=varroa-grid
#SBATCH --array=1-607
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x_%a.out

module load r 2>/dev/null || true   # adjust to your cluster's R module
mkdir -p logs results
Rscript run_scenario.R "$SLURM_ARRAY_TASK_ID" 50 results

# After all tasks finish:
#   Rscript aggregate.R results
