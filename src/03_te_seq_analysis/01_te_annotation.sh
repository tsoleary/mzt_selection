#!/bin/bash

################################################################################
# Uncompress the TE annotation -------------------------------------------------
################################################################################

# Directions for running this script -------------------------------------------
# 0. Be sure the following things have happened before beginning
#   - dm6_BDGP_rmsk_TE.gtf.gz is downloaded into the references directory from
#     the TEtranscripts pre-generated annotations
# 1. In the command line, run the following command: bash path/to/this/file.sh

# Fail early if any command fails
set -euo pipefail

# Set path variables for the script --------------------------------------------
ref_dir="/netfiles02/lockwood_lab/references"
te_gtf_gz="${ref_dir}/dm6_BDGP_rmsk_TE.gtf.gz"
te_gtf="${ref_dir}/dm6_BDGP_rmsk_TE.gtf"

# Uncompress for TEcount -------------------------------------------------------
gunzip -kf "${te_gtf_gz}"

echo "[$(date +%T)] TE features: $(wc -l < "${te_gtf}")"
