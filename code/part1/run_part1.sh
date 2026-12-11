#!/bin/bash
#PBS -l select=1:ncpus=1:mem=2gb
#PBS -l walltime=01:00:00
#PBS -J 1-20

# Load R
module load R/4.4.1-gfbf-2023b

# Move to the project folder
cd "$HOME/Silmulation_EvoEco" || exit 1

# Run the simulation
Rscript code/part1/part1_hpc.R