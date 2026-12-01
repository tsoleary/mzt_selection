#!/bin/bash

################################################################################
# Create STAR index ------------------------------------------------------------
################################################################################

# Directions for running this script -------------------------------------------
# 0. Be sure the following things have happened before beginning
#   - 00_setup_tetools.sh has been run so that env.sh exists
#   - The Ensembl genome fasta and gtf are downloaded
# 1. In the command line, run the following command: sbatch path/to/this/file.sh

# Slurm directives -------------------------------------------------------------
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=04:00:00
#SBATCH --job-name=star_index
#SBATCH --output=/netfiles02/lockwood_lab/mzt_selection/output/logs/%x_%j.out
#SBATCH --error=/netfiles02/lockwood_lab/mzt_selection/output/logs/%x_%j.err
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=tsoleary@uvm.edu

# Fail early if any command fails
set -euo pipefail

# Load tools
: "${PS1:=}"
env_file="/netfiles02/lockwood_lab/mzt_selection/src/03_te_seq_analysis/env.sh"
source "${env_file}"

echo "--- STAR version ---"
STAR --version

# Set path variables for the script --------------------------------------------
ref_dir="/netfiles02/lockwood_lab/references"
genome_fa="${ref_dir}/Drosophila_melanogaster.BDGP6.46.dna.toplevel.fa"
gene_gtf="${ref_dir}/Drosophila_melanogaster.BDGP6.46.113.gtf"
index_dir="${ref_dir}/star_index"

# Reads are 150 bp paired-end, so sjdbOverhang is read length - 1
sjdb_overhang=149

# Create STAR index ------------------------------------------------------------
mkdir -p "${index_dir}"

echo "[$(date +%T)] building STAR index in ${index_dir}"
STAR \
  --runMode genomeGenerate \
  --runThreadN "${SLURM_CPUS_PER_TASK}" \
  --genomeDir "${index_dir}" \
  --genomeFastaFiles "${genome_fa}" \
  --sjdbGTFfile "${gene_gtf}" \
  --sjdbOverhang "${sjdb_overhang}" \
  --genomeSAindexNbases 12

echo "[$(date +%T)] STAR index complete"
