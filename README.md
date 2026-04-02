# Microbiome analysis for Dynamic reorganization of the oral microbiome network in carcinogenesis: keystone and disruptor taxa as predictive biomarkers

This repository contains R scripts used for microbiome analysis including:

- Alpha diversity
- Beta diversity
- Differential abundance
- Co-occurrence network
- Functional analysis (PICRUSt2)

## Project structure

- `scripts/` : analysis scripts
- `data/` : input and processed data
- `fig/` : final figures
- `run_all.R` : full pipeline execution

## Reproducibility

```r
install.packages("renv")
renv::restore()
source("run_all.R")
```