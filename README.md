# Beta Diversity Analysis

This repository accompanies the manuscript:

**A framework for understanding beta-diversity distances in microbiome data**

Nicolás Harvey, Juan Francisco Lucero Cáceres, Andrés Farall and Ignacio Cassol.

Facultad de Ingeniería, Universidad Austral, LIDTUA (CIC), Argentina.

## Overview

The aim of this study is to provide a methodological framework for understanding the information captured by different beta-diversity coefficients in microbiome data.

Rather than focusing exclusively on dissimilarity values, the proposed framework characterizes the differences between pairs of microbial communities through 15 mathematical descriptors, considering both taxon abundance and presence–absence information.

The analysis comprises 13 publicly available human gut microbiome datasets, including a total of 4,821 samples. Twenty-five combinations of data transformations and dissimilarity coefficients were initially evaluated, from which eight representative combinations were selected for further analysis.

## Datasets and sample processing

This study uses previously processed 16S rRNA amplicon datasets. No raw sequencing data were processed as part of the present study.

The operational taxonomic unit (OTU) tables and sample manifests are available in the following directories:

- `data/files_tsv/`: microbial abundance tables.
- `data/manifest_consolidated/`: sample manifests.

The original publications, study characteristics and available sequencing accession information are documented in the manuscript and its Supplementary Information.

## Beta-diversity analysis

The computational analysis was performed in R and includes:

- Comparison and selection of dissimilarity coefficients.
- Mathematical characterization of pairwise differences between microbial communities.
- Analysis of associations between compositional descriptors and dissimilarity coefficients.
- Random-effects meta-analysis across independent datasets.
- Sensitivity analysis to sequencing depth through rarefaction.
- Assessment of pairwise sampling convergence.
- Practical applications to biological datasets.

The analysis code is in `codes/`, whose README lists the order in which the files are run and what each one produces. The figures of the manuscript are in `figures/`.

## Software requirements

The analysis was developed in [R](https://www.r-project.org/), primarily using the following packages:

- `vegan`
- `data.table`
- `edgeR`
- `metafor`

The package versions used and the instructions for reproducing the analyses are given in `codes/README.md`.

## Citation

If you use the datasets, methodological framework or analysis code provided in this repository, please cite the associated manuscript.

Harvey, N., Lucero Cáceres, J. F., Farall, A. & Cassol, I. *A framework for understanding beta-diversity distances in microbiome data.* Manuscript in preparation.

## Related work

This study extends our previous methodological analysis of microbial alpha-diversity metrics:

Cassol, I., Ibañez, M. & Bustamante, J. P. Key features and guidelines for the application of microbial alpha diversity metrics. *Scientific Reports* **15**, 622 (2025).

https://doi.org/10.1038/s41598-024-77864-y

## Contact

Ignacio Cassol — icassol@austral.edu.ar
