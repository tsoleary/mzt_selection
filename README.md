# Modes of natural selection on maternal and zygotic gene expression in Drosophila melanogaster embryos

### Authors

Thomas S. O’Leary and Brent L. Lockwood

## Abstract

Early embryogenesis spans a major shift in gene regulatory control during the maternal-to-zygotic transition (MZT), yet the ways in which natural selection shapes gene expression across this developmental window remains unresolved. To infer modes of selection on embryonic gene expression, we used single-embryo RNA-sequencing and conducted variance tests of selection on transcriptomes of parents and F2 segregants of tropical and temperate Drosophila melanogaster embryos. We found that 10.2% of stage 2 transcripts and 6.1% of stage 5 transcripts showed signals of selection. Contrary to expectations, directional selection was more prevalent than stabilizing selection at both developmental stages. However, stage 5 expression of genes involved in core developmental functions, including canonical embryogenesis genes and transcription factors, were disproportionately represented among genes under stabilizing selection. In contrast, heat shock protein genes and piRNA-pathway genes exhibited patterns of directional selection consistent with local adaptation. Overall, while our data support the longstanding view that core developmental regulators are shaped by stabilizing selection, the greater abundance of directional selection signatures across the transcriptome highlights a substantial and previously underappreciated contribution of diversifying selection to the evolution of early developmental gene expression. 

### Project structure

This project is organized into the following directory structure:

- `data/` - all data used in code
  - `raw/` - all raw data
  - `processed/` - all processed data
- `src/` - source code used for analyses -- files saved with numerical prefix
  - `00_seq_rpocessing/` - `.sh` scripts for processing of raw sequencing data
  - `01_vtest/` - `.R` scripts for analyses related to the v-test
  - `02_shiny_results/` - dir for shiny visualization of results
  - `03_te_seq_analysis` - scripts for analyzing the TE transcripts
- `output/` - all output files 
  
    
