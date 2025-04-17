#!/bin/bash

################################################################################
# Run fastqc and multiqc -------------------------------------------------------
################################################################################

# Directions for running this script -------------------------------------------
# 0. Be sure the following things have happened before beginning
#   - All samples are demultipexed
#   - Create appropriate directory structure
# 1. In the command line, run the following command: sbatch path/to/this/file.sh


# Slurm directives -------------------------------------------------------------
#SBATCH --partition=bluemoon
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --job-name=pilot_qc
#SBATCH --output=/netfiles02/lockwood_lab/mzt_selection/output/logs/pilot_qc_%j.out
#SBATCH --error=/netfiles02/lockwood_lab/mzt_selection/output/logs/pilot_qc_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=tsoleary@uvm.edu

# Fail early if any command fails
set -euo pipefail

# Load conda and its shell functions
module load python3.11-anaconda/2023.09-0
eval "$(conda shell.bash hook)"
conda activate qc_tools

# Set path variables for the script --------------------------------------------
raw_dir="/netfiles02/lockwood_lab/mzt_selection/data/raw/seq/"
out_dir="/netfiles02/lockwood_lab/mzt_selection/data/processed/seq/qc"

# Make sure specific output directories exist
mkdir -p "${out_dir}/fastqc" "${out_dir}/multiqc"

# Run fastqc and multiqc for all samples ---------------------------------------

# Run fastqc
echo "[$(date +%T)] running FastQC on all fastq.gz files"
fastqc \
  --threads ${SLURM_CPUS_PER_TASK} \
  --outdir "${out_dir}/fastqc" \
  "${raw_dir}"/*.fastq.gz

# Run multiqc
echo "[$(date +%T)] aggregating FastQC reports with MultiQC"
cd "${out_dir}/fastqc"
multiqc \
  . \
  --outdir "${out_dir}/multiqc" \
  --filename multiqc_report.html

echo "[$(date +%T)] done"
