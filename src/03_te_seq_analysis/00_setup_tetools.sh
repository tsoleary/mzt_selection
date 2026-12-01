#!/bin/bash

################################################################################
# Set up STAR, samtools, and TEtranscripts on the VACC -------------------------
################################################################################

# Directions for running this script -------------------------------------------
# 0. Be sure the following things have happened before beginning
#   - Create appropriate directory structure
# 1. In the command line, run the following command: bash path/to/this/file.sh
#
# STAR and samtools are modules. TEtranscripts comes from a pinned biocontainer. 
# Writes env.sh which later scripts source.

# Fail early if any command fails
set -euo pipefail

# Set path variables for the script --------------------------------------------
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
env_file="${script_dir}/env.sh"
sif="${script_dir}/tetranscripts.sif"
log_dir="/netfiles02/lockwood_lab/mzt_selection/output/logs"
te_image="docker://quay.io/biocontainers/tetranscripts:2.2.4--pyh106432d_0"

mkdir -p "${log_dir}"

# Load modules -----------------------------------------------------------------
# PS1 must be defined before Lmod runs under `set -u`
: "${PS1:=}"
module load gcc/13.3.0-xp3epyt
module load star/2.7.11a-cp575va
module load samtools/1.19.2-pfmpoam
module load apptainer/1.3.4

echo "--- STAR version ---"
STAR --version
echo "--- samtools version ---"
samtools --version | head -1

# Pull the TEtranscripts container ---------------------------------------------
if [[ ! -f "${sif}" ]]; then
  echo "[$(date +%T)] pulling ${te_image}"
  apptainer pull "${sif}" "${te_image}"
fi

echo "--- TEtranscripts version ---"
apptainer exec "${sif}" TEtranscripts --version

# Write env.sh for the later scripts -------------------------------------------
cat > "${env_file}" <<ENVEOF
module load gcc/13.3.0-xp3epyt
module load star/2.7.11a-cp575va
module load samtools/1.19.2-pfmpoam
module load apptainer/1.3.4
TETRANSCRIPTS="apptainer exec ${sif} TEtranscripts"
ENVEOF

echo ""
echo "[$(date +%T)] wrote ${env_file}"
