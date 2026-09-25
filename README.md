# STEM-GTA

A collection of code used in "Single-cell resolution spatial mapping of genetic associations
informs tissues, cell types, and local hotspots critical for human traits" to build gene lists
for MAGMA gene-set analysis from spatial transcriptomics data (MOSTA / Macaque Stereo-seq),
and to visualize the resulting analysis output.

## Structure

- [`01_make_geneset/`](01_make_geneset/README.md): Builds MAGMA gene lists from MOSTA (h5ad)
  and Macaque (TXT) data, based on each bin/cell's expression specificity
- [`02_process_magma_output/`](02_process_magma_output/README.md): Classifies MAGMA analysis
  results into deciles and visualizes them spatially on the tissue section

## Setup

```bash
conda env create -f environment.yml
conda activate STEM-GTA
```

For environment details and known troubleshooting notes (regarding Python interop during
h5ad loading), see [`01_make_geneset/README.md`](01_make_geneset/README.md).
