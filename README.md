# STEM-GTA

This repository contains code associated with the study "Single-cell resolution spatial mapping of genetic associations informs tissues, cell types, and local hotspots critical for human traits".

It includes the original analysis scripts used in the study to generate gene sets for MAGMA gene-set analysis from spatial transcriptomics data (MOSTA / Macaque Stereo-seq) and to visualize the resulting enrichment scores, as well as a redesigned, general-purpose implementation of the gene-set generation workflow for non-human datasets.

## Structure

### Original analysis scripts for reproducing the published study

- [`01_make_geneset/`](./01_make_geneset/README.md): Generates MAGMA gene sets from MOSTA (h5ad) and Macaque (TXT) data based on gene expression specificity in each spatial bin or cell.
- [`02_process_magma_output/`](./02_process_magma_output/README.md): Converts MAGMA gene-set analysis results into decile ranks and visualizes their spatial distribution within tissue sections.

### General-purpose implementation

- [`03_generic_make_geneset_nonhuman/`](./03_generic_make_geneset_nonhuman/README.md): Provides a redesigned and generalized implementation of the gene-set generation workflow for non-human datasets.

The implementation in `03_generic_make_geneset_nonhuman/` was developed separately from the original analysis scripts to facilitate application to other datasets. To reproduce the analyses reported in the study, use the original scripts in `01_make_geneset/` and `02_process_magma_output/`.

## Setup

Create and activate the Conda environment:

```bash
conda env create -f environment.yml
conda activate STEM-GTA
```

For environment details and known troubleshooting notes regarding Python interoperability during h5ad loading, see [`01_make_geneset/README.md`](./01_make_geneset/README.md).

For usage instructions and function-level documentation for the general-purpose implementation, see:

- [`03_generic_make_geneset_nonhuman/README.md`](./03_generic_make_geneset_nonhuman/README.md)
- [`03_generic_make_geneset_nonhuman/FUNCTIONS.md`](./03_generic_make_geneset_nonhuman/FUNCTIONS.md)
