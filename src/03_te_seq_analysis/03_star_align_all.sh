#!/bin/bash

################################################################################
# Align all samples with STAR --------------------------------------------------
################################################################################

# Directions for running this script -------------------------------------------
# 0. Be sure the following things have happened before beginning
#   - The STAR index is built
# 1. In the command line, run the following command: sbatch path/to/this/file.sh

# Slurm directives -------------------------------------------------------------
#SBATCH --partition=general
#SBATCH --array=1-36%8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=04:00:00
#SBATCH --job-name=star_all
#SBATCH --output=/netfiles02/lockwood_lab/mzt_selection/output/logs/%x_%A_%a.out
#SBATCH --error=/netfiles02/lockwood_lab/mzt_selection/output/logs/%x_%A_%a.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=tsoleary@uvm.edu

# Fail early if any command fails
set -euo pipefail

# Load tools
: "${PS1:=}"
env_file="/netfiles02/lockwood_lab/mzt_selection/src/03_te_seq_analysis/env.sh"
source "${env_file}"

# Set path variables for the script --------------------------------------------
raw_dir="/netfiles02/lockwood_lab/mzt_selection/data/raw/seq"
index_dir="/netfiles02/lockwood_lab/references/star_index"
out_dir="/netfiles02/lockwood_lab/mzt_selection/data/processed/seq/star"

mkdir -p "${out_dir}"

# Pick this task s sample ------------------------------------------------------
mapfile -t fq1_all < <(ls "${raw_dir}"/*_R1_001.fastq.gz | sort)
fq1="${fq1_all[$((SLURM_ARRAY_TASK_ID - 1))]}"
fq2="${fq1/_R1_/_R2_}"
sample=$(basename "${fq1}" | cut -d_ -f1)

echo "[$(date +%T)] task ${SLURM_ARRAY_TASK_ID}: ${sample}"

# Align ------------------------------------------------------------------------
# SAM to stdout converted by samtools
STAR \
  --runThreadN "${SLURM_CPUS_PER_TASK}" \
  --genomeDir "${index_dir}" \
  --readFilesIn "${fq1}" "${fq2}" \
  --readFilesCommand zcat \
  --outSAMtype SAM \
  --outStd SAM \
  --outFilterMultimapNmax 100 \
  --winAnchorMultimapNmax 200 \
  --outFileNamePrefix "${out_dir}/${sample}_" \
| samtools view -@ "${SLURM_CPUS_PER_TASK}" -b \
    -o "${out_dir}/${sample}_Aligned.out.bam" -

echo "[$(date +%T)] ${sample} done"
grep -E "Uniquely mapped reads %|% of reads mapped to multiple loci" \
  "${out_dir}/${sample}_Log.final.out"
