#!/bin/bash

################################################################################
# Create salmon quant ----------------------------------------------------------
################################################################################

# Directions for running this script -------------------------------------------
# 0. Be sure the following things have happened before beginning
#   - Set up the salmon index
# 1. In the command line, run the following command: sbatch path/to/this/file.sh

# Slurm directives -------------------------------------------------------------
#SBATCH --partition=bluemoon
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --job-name=salmon_quant
#SBATCH --output=/netfiles02/lockwood_lab/mzt_selection/output/logs/%x_%j.out
#SBATCH --error=/netfiles02/lockwood_lab/mzt_selection/output/logs/%x_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=tsoleary@uvm.edu

# Fail early if any command fails
set -euo pipefail

# Load conda and its shell functions
salmon_bin="$HOME/bin/salmon/bin/salmon"

echo "--- salmon version ---"
"${salmon_bin}" --version

# Set path variables for the script --------------------------------------------
raw_dir="/netfiles02/lockwood_lab/mzt_selection/data/raw/seq"
output_dir="/netfiles02/lockwood_lab/mzt_selection/data/processed/seq/salmon"
index_dir="/netfiles02/lockwood_lab/references/salmon_index"

# Make output dir
mkdir -p "${output_dir}"

# Run salmon -------------------------------------------------------------------

# loop over every R1 fastq
for fq1 in "${raw_dir}"/*_R1_001.fastq.gz; do
  fname=$(basename "$fq1")
  sample="${fname%%_*}"
  fq2="${raw_dir}/${fname/_R1_/_R2_}"

  echo "[$(date +%T)] quantifying sample ${sample}"
  "${salmon_bin}" quant \
    -i "${index_dir}" \
    -l A \
    -1 "${fq1}" \
    -2 "${fq2}" \
    --validateMappings \
    --seqBias \
    --gcBias \
    --threads "${SLURM_CPUS_PER_TASK}" \
    -o "${output_dir}/${sample}"

  echo "[$(date +%T)] finished ${sample}"
done

echo "[$(date +%T)] all samples quantified"
