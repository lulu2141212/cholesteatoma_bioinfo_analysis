# Integrated bioinformatics analysis of core differentially expressed genes and key molecular networks in two independent cohorts of middle ear cholesteatoma

This repository contains R‑analysis scripts and metadata supporting the manuscript:
> Integrated bioinformatics analysis of core differentially expressed genes and key molecular networks in two independent cohorts of middle ear cholesteatoma

## Data source
All transcriptomic raw data used in this study are publicly available from NCBI Gene Expression Omnibus (GEO):
- GSE42256 (GPL4133, Agilent 4×44K dual‑color microarray)
- GSE116142 (GPL16791, Illumina HiSeq 2500 mRNA‑enriched RNA‑seq).
Only pre‑computed FPKM matrices are deposited for GSE116142; raw sequencing read counts are not publicly available in the GEO repository.

## Software and package versions
R version: 4.0.x
- limma: 3.42.2
- clusterProfiler: 3.14.3
- org.Hs.eg.db: 3.1.0
- ggplot2: 3.3.x
- VennDiagram: 1.7.x
- ggExtra: 0.10.x

Third‑party standalone tools (not implemented within R):
1. Venny 2.1 web‑tool: Original graphic of manuscript Figure 2.
2. STRING v11.5 web‑portal: Construction of protein‑protein interaction (PPI) network.
3. Cytoscape 3.9.1 with Network‑Analyzer plugin: Calculation of node degree for hub‑gene ranking.
4. CIBERSORT v1.04 with LM22 immune signature matrix: Immune cell deconvolution analysis.

## Repository folder structure
cholesteatoma_bioinfo_analysis/
├─ code/                     # All R analysis scripts
├─ metadata/                 # GEO GSM sample accession metadata
├─ rawdata/                  # Place user‑downloaded GEO raw source files here
└─ README.md                 # This document
> The `output/` directory will be automatically generated after script execution and stores exported tables and vector figure PDFs. It does not need to be manually created.

## Execution order of R scripts
Scripts must be run in the following sequence to reproduce the analytical workflow:
1. `01_preprocess_GSE42256.R`       # Pre‑processing for GSE42256 dual‑color microarray dataset
2. `02_preprocess_GSE116142.R`      # Pre‑processing for GSE116142 FPKM‑based RNA‑seq dataset
3. `03_DE_analysis.R`               # Independent differential‑expression analysis for two cohorts
4. `04_overlap_coreDEG.R`           # Filter core DEGs retaining consistent expression change directions
5. `04b_plot_venn_fig2.R`           # Venn‑diagram statistics and alternative visualization
6. `05_enrichment_analysis.R`       # GO‑term and KEGG‑pathway enrichment plus bubble‑plot visualization
7. `06_prepare_PPI_input.R`         # Export core‑DEG gene‑symbol list as input for STRING web‑portal
8. `07_immunity_CIBERSORT.R`        # Generate expression‑matrix inputs for CIBERSORT deconvolution
9. `08_plot_correlation_fig1.R`     # Generate log₂FC correlation scatter plot for manuscript Figure 1

## Important manual analytical steps (cannot be fully reproduced by R code alone)
1. **STRING & Cytoscape workflow for PPI network**
`06_prepare_PPI_input.R` exports the core‑DEG gene list.
Upload gene symbols to STRING v11.5, species set to *Homo sapiens*, minimum interaction confidence score = 0.4.
Download the PPI interaction table from STRING website, import into Cytoscape 3.9.1.
Run the Network‑Analyzer plugin to compute node‑degree values for hub‑gene ranking (top‑10 hub genes reported in Table 1 of manuscript).

2. **Immune infiltration with CIBERSORT v1.04**
`07_immunity_CIBERSORT.R` exports formatted expression matrices.
Upload matrices to CIBERSORT software with LM22 signature matrix, permutations = 100.
Set `QN = TRUE` for GSE42256 microarray data; set `QN = FALSE` for GSE116142 FPKM data.
Export output result tables for downstream descriptive analysis and plotting.

3. **Venn‑diagram note for Figure 2**
The original Venn‑diagram graphic presented in manuscript Figure 2 was generated using the Venny 2.1 web‑tool.
Script `04b_plot_venn_fig2.R` reproduces overlapping‑DEG counting statistics and provides an alternative Venn plot for reproducibility purpose.

## Reproducibility notes
1. Relative file paths are adopted in all R scripts. Users should place downloaded GEO raw data under the `./rawdata/` folder.
2. `set.seed(1234)` is defined in scripts to stabilize stochastic computational steps.
3. Original transcriptomic datasets are hosted at NCBI GEO; users are required to download raw data independently.
4. This code repository documents the complete analytical workflow described in the manuscript; it does not contain large public omics raw‑data files.