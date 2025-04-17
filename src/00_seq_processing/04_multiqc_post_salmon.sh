#!/bin/bash

################################################################################
# Run multiqc on salmon after mapping ------------------------------------------
################################################################################

# Directions for running this script -------------------------------------------
# 0. Be sure the following things have happened before beginning
#   - Salmon quant
# 1. In the command line, run the following command: sbatch path/to/this/file.sh


# Slurm directives -------------------------------------------------------------
#SBATCH --partition=bluemoon
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --job-name=multiqc_map
#SBATCH --output=/netfiles02/lockwood_lab/mzt_selection/output/logs/%x_%j.out
#SBATCH --error=/netfiles02/lockwood_lab/mzt_selection/output/logs/%x_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=tsoleary@uvm.edu


# Fail early if any command fails
set -euo pipefail

# Load conda and its shell functions
module load python3.11-anaconda/2023.09-0
eval "$(conda shell.bash hook)"
conda activate qc_tools

# Set path variables for the script --------------------------------------------
salmon_dir="/netfiles02/lockwood_lab/mzt_selection/data/processed/seq/salmon"
out_dir="/netfiles02/lockwood_lab/mzt_selection/data/processed/seq/multiqc_salmon"

# Make output dir
mkdir -p "${out_dir}"

# Run multiqc ------------------------------------------------------------------
echo "[$(date +%T)] running MultiQC on Salmon outputs"
cd "${salmon_dir}"
multiqc . \
  --outdir "${out_dir}" \
  --filename "multiqc_salmon_report.html"

echo "[$(date +%T)] done—report is at ${out_dir}/multiqc_salmon_report.html"
