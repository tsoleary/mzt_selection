#!/bin/bash

################################################################################
# Create conda env for qctools -------------------------------------------------
################################################################################

# Directions for running this script -------------------------------------------
# 0. Set up directories
# 1. In the command line, run the following command: bash path/to/this/file.sh

# Move to the base lockwood_lab dir for conda install
cd /netfiles02/lockwood_lab/

# Where to send log file
LOG="./output/logs/qc_env_setup.log"

# Redirect all subsequent output into that file
exec >"${LOG}" 2>&1

# Begin printing output in the log file
echo "Starting qc_env_setup at $(date)"

# Load conda
module load python3.11-anaconda/2023.09-0

# Create the env
conda create -y -n qc_tools -c bioconda -c conda-forge fastqc multiqc

# Activate it
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate qc_tools

# Print versions or error message
echo "--- fastqc version ---"
fastqc --version || echo "fastqc not found"
echo "--- multiqc version ---"
multiqc --version || echo "multiqc not found"

echo "Finished at $(date)"