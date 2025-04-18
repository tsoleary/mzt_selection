#!/bin/bash

################################################################################
# Run multiqc on salmon after mapping ------------------------------------------
################################################################################

# Directions for running this script -------------------------------------------
# 0. Be sure to have the reference files downloaded
# 1. In the command line, run the following command: bash path/to/this/file.sh

# Set path variables
gtf_file="/netfiles02/lockwood_lab/references/Drosophila_melanogaster.BDGP6.46.113.gtf"
txgene_file="/netfiles02/lockwood_lab/references/tx2gene.tsv"
genesym_file="/netfiles02/lockwood_lab/references/gene2symbol.tsv"

# Extract transcript → gene ID mapping
awk -F '\t' '
  # split the 9th column (attributes) on semicolons, 
  # then hunt for transcript_id and gene_id anywhere
  {
    tx=""; gene=""
    n = split($9, a, ";")
    for(i=1; i<=n; i++){
      # strip leading/trailing whitespace
      gsub(/^ +| +$/,"", a[i])
      if (a[i] ~ /transcript_id "/) {
        sub(/.*transcript_id "/,"", a[i])
        sub(/".*/,"", a[i])
        tx = a[i]
      }
      else if (a[i] ~ /gene_id "/) {
        sub(/.*gene_id "/,"", a[i])
        sub(/".*/,"", a[i])
        gene = a[i]
      }
    }
    if (tx != "" && gene != "") {
      print tx, gene
    }
  }
' OFS="\t" "${gtf_file}" | sort -u > "${txgene_file}"


# Extract gene ID  → gene symbol mapping
awk '
  BEGIN { FS=OFS="\t" }
  $3=="gene" {
    tx=""; gene=""; sym=""
    n = split($9, a, ";")
    for(i=1; i<=n; i++){
      gsub(/^ +| +$/,"",a[i])
      if(a[i] ~ /^gene_id /){
        sub(/gene_id "/,"",a[i])
        sub(/"$/,"",a[i])
        gene = a[i]
      }
      else if(a[i] ~ /^gene_name /){
        sub(/gene_name "/,"",a[i])
        sub(/"$/,"",a[i])
        sym = a[i]
      }
    }
    if(gene && sym) print gene, sym
  }
' "${gtf_file}" | sort -u > "${genesym_file}"



