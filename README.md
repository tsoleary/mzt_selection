# Modes of natural selection on maternal and zygotic gene expression in Drosophila melanogaster embryos

### Authors

Thomas S. O’Leary and Brent L. Lockwood

## Abstract

Early embryonic development involves the coordination of gene expression from two distinct genomes, as mothers load eggs with gene products prior to the beginning of zygotic transcription. Because the maternal transcriptome is controlled by the mother’s regulatory genotype rather than that of the embryo, these two sequential developmental programs may experience distinct evolutionary constraints and selection pressures despite both existing within the embryo. To infer modes of selection on gene expression at maternal and zygotic developmental stages, we used single-embryo RNA-sequencing and conducted variance tests of selection on transcriptomes of parents and F2 segregants of tropical and temperate _Drosophila melanogaster_ embryos. We found that approximately 10% of maternal transcripts and 5% of zygotic transcripts showed signals of selection. Genome-wide, directional selection was more common than stabilizing selection. However, among core early developmental genes and transcription factors, maternal transcription showed patterns of both stabilizing and directional selection, whereas zygotic transcription was predominantly under stabilizing selection. Many heat shock genes showed patterns of directional selection between tropical and temperate embryos, consistent with local adaptation. Additionally, directional selection in piRNA-pathway genes suggests a role for germline defense during embryogenesis. Overall, while our data support the canonical view that core developmental networks are constrained by stabilizing selection, the genome-wide prevalence of directional selection highlights a substantial and previously underappreciated contribution of diversifying selection to the evolution of early development.	

### Project structure

This project is organized into the following directory structure:

- `data/` - all data used in code
  - `raw/` - all raw data
  - `processed/` - all processed data
- `src/` - source code used for analyses -- files saved with numerical prefix
  - `00_seq_rpocessing/` - `.sh` scripts for processing of raw sequencing data
  - `01_vtest/` - `.R` scripts for analyses related to the v-test
  - `02_shiny_results/` - dir for shiny visualization of results
- `output/` - all output files 
  
    
