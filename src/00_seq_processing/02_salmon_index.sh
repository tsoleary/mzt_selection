#!/bin/bash

################################################################################
# Create salmon index ----------------------------------------------------------
################################################################################

# Directions for running this script -------------------------------------------
# 0. Be sure the following things have happened before beginning
#   - Create appropriate directory structure
#   - References have been downloaded
# 1. In the command line, run the following command: sbatch path/to/this/file.sh

# Slurm directives -------------------------------------------------------------
#SBATCH --partition=bluemoon
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --job-name=salmon_index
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

# Print tool versions
echo "--- salmon version ---"
salmon --version

# Set path variables for the script --------------------------------------------
transcript_fa="/netfiles02/lockwood_lab/references/Drosophila_melanogaster.BDGP6.46.cdna.all.fa"
genome_fa="/netfiles02/lockwood_lab/references/Drosophila_melanogaster.BDGP6.46.dna.toplevel.fa"
index_dir="/netfiles02/lockwood_lab/references/salmon_index"

# Create Salmon index ----------------------------------------------------------

# Create index dir
mkdir -p "${index_dir}"

# Build salmon index 
echo "[$(date +%T)] building salmon index in ${index_dir}"
"${salmon_bin}" index \
  -t "${transcript_fa}" \
  -i "${index_dir}" \
  -k 31

echo "[$(date +%T)] salmon index complete"
