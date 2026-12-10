#!/bin/bash
#PBS -N part3
#PBS -l select=1:ncpus=1:mem=4gb
#PBS -l walltime=00:30:00

set -e

# Load the same R module used for Part 1
module load R/4.4.1-gfbf-2023b

# Move to the project directory on the HPC
cd "$HOME/Silmulation_EvoEco" || exit 1

# An array job uses its array index.
# A single test job runs task 11: the first 100 x 100 batch.
TASK_ID="${PBS_ARRAY_INDEX:-11}"

# Run the formal batch rather than the two-simulation local test
export PART3_TEST=0

# Use one computational thread
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

# Run the R batch script
Rscript code/part3/part3_hpc.R "$TASK_ID"

