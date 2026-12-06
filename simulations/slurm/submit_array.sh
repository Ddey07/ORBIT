#!/bin/bash
## Generic Slurm array job: one manifest line per task. Adjust the partition, time and module lines to your cluster.
##   sbatch --array=1-$(wc -l < slurm/manifest_all.txt) slurm/submit_array.sh slurm/manifest_all.txt
#SBATCH --job-name=orbit_sim
#SBATCH --time=08:00:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/%x_%A_%a.out
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 FLEXIBLAS_NUM_THREADS=1   # one thread per task, as in the paper
MANIFEST=${1:-slurm/manifest_all.txt}
LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$MANIFEST")
set -- $LINE
Rscript run_one.R "$1" "$2" "$3" "${RESULTS_DIR:-results}"
