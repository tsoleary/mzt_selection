#!/bin/bash

################################################################################
# Count genes and TEs per sample with TEcount -- job array ---------------------
################################################################################

# Directions for running this script -------------------------------------------
# 0. Be sure the following things have happened before beginning
#   - All samples are aligned by 03_star_align_all.sh
# 1. In the command line, run the following command: sbatch path/to/this/file.sh
#
# TEcount runs one sample at a time. Tables hold gene rows and TE
# rows together -- TE rows are the ones named name:family:class

# Slurm directives -------------------------------------------------------------
#SBATCH --partition=general
#SBATCH --array=1-36%8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=04:00:00
#SBATCH --job-name=tecount
#SBATCH --output=/netfiles02/lockwood_lab/mzt_selection/output/logs/%x_%A_%a.out
#SBATCH --error=/netfiles02/lockwood_lab/mzt_selection/output/logs/%x_%A_%a.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=tsoleary@uvm.edu

# Fail early if any command fails
set -euo pipefail

# Load tools -- env.sh is written by 00_setup_tetools.sh
: "${PS1:=}"
env_file="/netfiles02/lockwood_lab/mzt_selection/src/03_te_seq_analysis/env.sh"
source "${env_file}"

# Let the container see the lab filesystem
export APPTAINER_BIND="/netfiles02,/gpfs1"

# Set path variables for the script --------------------------------------------
ref_dir="/netfiles02/lockwood_lab/references"
gene_gtf="${ref_dir}/Drosophila_melanogaster.BDGP6.46.113.gtf"
te_gtf="${ref_dir}/dm6_BDGP_rmsk_TE.gtf"
bam_dir="/netfiles02/lockwood_lab/mzt_selection/data/processed/seq/star"
out_dir="/netfiles02/lockwood_lab/mzt_selection/output/te_counts"

mkdir -p "${out_dir}"

# TEcount comes from the same container as TEtranscripts
TECOUNT="${TETRANSCRIPTS/TEtranscripts/TEcount}"

# Pick this task s sample ------------------------------------------------------
mapfile -t bams < <(ls "${bam_dir}"/*_Aligned.out.bam | sort)
bam="${bams[$((SLURM_ARRAY_TASK_ID - 1))]}"
sample=$(basename "${bam}" _Aligned.out.bam)

echo "[$(date +%T)] task ${SLURM_ARRAY_TASK_ID}: ${sample}"

# Count ------------------------------------------------------------------------
${TECOUNT} \
  --BAM "${bam}" \
  --GTF "${gene_gtf}" \
  --TE "${te_gtf}" \
  --mode multi \
  --sortByPos \
  --project "${out_dir}/${sample}"

echo "[$(date +%T)] ${sample} done"
