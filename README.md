# HPA-Microbiome

## Overview

This repository contains the R scripts and supporting metadata used to analyze gut bacterial communities in six species of honeypot ants (*Myrmecocystus*). The study investigates variation in gut microbiome diversity and community composition across scales: host species, colonies, castes (repletes and workers), and digestive organs (crop and midgut).

The analyses/scripts include 16S rRNA gene sequence processing, microbial community diversity analyses, statistical comparisons, and relative abundance visualizations. 


This repository accompanies the manuscript:

**[Myrmecocystus honeypot ants have a species-specific resident gut microbiome]**

Authors: DiemQuynh V. Nguyen, Charlotte B. Francoeur, Bianca R. Nogueira, Indira Sawh, Michele Lanan, #Lily Khadempour 
Journal: *ASM mSystems*  
BioRxiv Preprint DOI: https://www.biorxiv.org/content/10.64898/2026.04.07.717087v3

## Study Data

The dataset consists of 321 crop and midgut samples collected from six *Myrmecocystus* species:

- *M. arenarius*
- *M. depilis*
- *M. flaviceps*
- *M. mexicanus*
- *M. mimicus*
- *M. wheeleri*

All raw sequencing data are available in the NCBI Sequence Read Archive (SRA) under the Bioproject PRJNA1449520: Myrmecocystus honeypot ants 16s rRNA. 

ITS raw sequences will be available in the NCBI Sequence Read Archive (SRA) under the Bioproject (will insert # here once uploaded)

## Repository Organization

### R Scripts

The `scripts/` directory contains R scripts used for sequence processing, statistical analyses, and data visualization.

| dada2 | Description |
|---|---|
| `dada2_microbiome.R` | Processes 16S rRNA gene sequences using DADA2. |
| `metadata.xlsx` | Information about each samples (the caste, organ, species, colony, collection time, and crop color if applicable). |
| `gg2_2024_09_toGenus_trainset.fa.gz` | Greengenes database was used for taxonomic assignments. The file was to large to upload, however database is accessible to download https://zenodo.org/records/14169078.  |


| Stats Analysis Scripts | Description |
|---|---|
| `Alpha_Diversity.R` | Calculates and compares microbial alpha diversity across groups. |
| `Beta_Diversity_Across_Scales.R` | Analyzes beta diversity across species, castes, organs, and colonies. |
| `Stats-wUnifrac.R` | Performs statistical analyses of weighted UniFrac distances. |
| `Stats-BrayCurtis.R` | Performs statistical analyses of Bray–Curtis dissimilarities. |
| `GLMM-DQ.R` | Fits mixed-effects models to examine differences in microbial diversity. |
| `ancombc2.R` | Performs differential abundance analyses using ANCOM-BC2. |
| `Bubble_plots_relative_abundance.R` | Generates visualizations of bacterial taxon relative abundance. |
| `Top3_ASV.R` | Analyzes selected amplicon sequence variants (ASVs). |
| `Stacked Barplots.R` | Top 10 relative abundance within each organ and caste for each species . |

Microbial diversity and community composition were examined using the following approaches:

- **Alpha diversity:** Shannon diversity index, Kruskal–Wallis tests, Wilcoxon rank-sum tests, and mixed-effects models.
- **Beta diversity:** Weighted UniFrac and Bray–Curtis dissimilarities.
- **Community composition:** PERMANOVA and ANOSIM.
- **Multivariate dispersion:** PERMDISP.
- **Differential abundance:** ANCOM-BC2.
- **Visualization:** NMDS ordinations, relative abundance plots, and other community composition figures.

### ASV phylogenetic tree

The ASV_phylogenetic_tree folder contains representative ASV sequences, aligned sequences, IQ-TREE output files, and the midpoint-rooted phylogenetic tree used for UniFrac-based community composition analyses.

The Data directory contains sample metadata, the ASV abundance table, and taxonomic assignments used for downstream microbiome analyses.

### Results

The `results/` directory contains selected statistical output tables generated from the analyses.
