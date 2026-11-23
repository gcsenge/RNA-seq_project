# RNA-seq Analysis

## Overview

### Background

This project is based on a published study investigating the molecular mechanisms underlying late-onset Alzheimer's disease (AD). The original study employed an integrated multi-omics approach, combining transcriptomic, proteomic, and epigenomic analyses of post-mortem human brain samples. The authors identified alterations in transcriptional and chromatin-related pathways, highlighting the potential role of histone acetylation marks, particularly H3K27ac and H3K9ac, in Alzheimer's disease progression.

### This project

Building on this study, I performed an RNA-seq analysis using a subset of six post-mortem brain samples: three Alzheimer's disease (AD) samples and three old control samples.
The aim of this analysis was to investigate differentially expressed genes between AD patients and old controls to explore disease-related expression changes.
This repository contains the scripts, analyses, and results generated during this RNA-seq project.

## Workflow

0. Download raw data
1. Quality control (FastQC) and preprocessing
3. Read alignment (HISAT2)
4. Gene quantification (featureCounts)
5. Differential expression analysis (DESeq2)
6. Functional enrichment analysis (ORA)

## Repository structure

- `scripts/` – Analysis scripts
- `data/metadata/` – Sample metadata
- `results/` – Analysis outputs and figures
- `notebooks/` – Exploratory analysis

## Data availability

Raw sequencing data are available at: [GEO / [https://www.ncbi.nlm.nih.gov/Traces/index.html?view=study&acc=SRP270338](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE153873)].

## Author

Csenge Gazsó
