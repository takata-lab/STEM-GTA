# 02_process_magma_output

Reads MAGMA gene-set analysis output (`.gsa.out`), classifies each bin's -log10(P) value
into deciles, and visualizes the spatial distribution on the tissue section.

## File structure
```text
02_process_magma_output/
├── README.md
├── STEM-GTA_50bin_process_magma_functions_en.R # Function definitions
├── main_process_magma_output.R # Main script
├── data/
│ ├── MOSTA_E165_E1S3_bin50_Anntation.tsv # Spatial coordinates and tissue annotation for each bin50
│ ├── MOSTA_bin50_Anntation_colors.tsv # Color settings for annotation categories
│ ├── MOSTA_E165_E1S3_bin50_MAGMA_SZ.gsa.out # MAGMA output (schizophrenia)
│ └── MOSTA_E165_E1S3_bin50_MAGMA_Height.gsa.out # MAGMA output (height)
└── output/
　├── E165_E1S3_bin50_annot.jpg
　└── E165_E1S3_bin50_decile.jpg
```

**About the target data**: The plotting functions in this script are designed for Stereo-seq
(MOSTA) spatial bins (e.g. bin50: a grid unit that may contain multiple cells, with coordinates
given by `annot$spatial_1`, `spatial_2`). They are not designed for single-cell-level bins.

## Setup

Uses the `environment.yml` in the repository root (shared with `01_make_geneset`).

```bash
conda env create -f environment.yml
conda activate STEM-GTA
```

## How to run

```bash
Rscript main_process_magma_output.R
```

## Processing steps

1. Load the spatial annotation file for each bin50.
2. Load the MAGMA `gsa.out` file, compute `-log10(P)`, and classify it into deciles.
   - If the decile breakpoints (quantile breakpoints) turn out to be duplicated
     (i.e. deciles cannot be computed due to too many tied values), the script stops with an error.
3. Plot the tissue annotation and the decile classification as tiles over the spatial coordinates,
   and save each as a JPEG file.

## Known notes

- `myGGtile()` issues a warning if there are `VARIABLE`s present only in the MAGMA result (`df`)
  but missing from the spatial annotation (`annodf`). This direction of mismatch is not expected
  to occur under normal use, but the check is included intentionally so that any data loss would
  be noticed.
- To save the intermediate decile-computed results to file, uncomment the corresponding
  `write.table()` lines in `main_process_magma_output.R`.
