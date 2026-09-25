# 01_make_geneset

A pipeline that extracts, for each bin/cell, the genes with high expression specificity
(ExprSpecificity) from spatial transcriptomics data of mouse (MOSTA, h5ad format) and
macaque (TXT format), and produces gene lists for MAGMA gene-set analysis.

## File structure
```text
01_make_geneset/
├── README.md
├── STEM-GTA_MakingGeneset_functions_en.R # Function definitions
├── main_make_geneset.R # Main script
├── data/
│ ├── mouse_human_homologs.txt # Mouse→Human 1:1 ortholog table (filtered to hg19/NCBI37)
│ ├── macaque_human_homologs.txt # Macaque→Human 1:1 ortholog table (same as above)
│ ├── E16.5_E1S1.MOSTA.h5ad # (excluded via .gitignore, see "Obtaining the data" below)
│ └── total_gene_T573.type20230619-macaque2-contour2.round.txt # (excluded via .gitignore, see "Obtaining the data" below)
└── output/
  ├── MOSTA_E165_E1S1_magmaGenelist.txt
  ├── MOSTA_E165_E1S1_geneCountSummary.txt
  ├── Macaque_T573_magmaGenelist.txt
  └── Macaque_T573_geneCountSummary.txt
```

## Obtaining the data

`data/` includes only the lightweight ortholog conversion tables. The large raw data files
should be obtained from the sources below and placed in `data/`.

- MOSTA h5ad: https://db.cngb.org/stomics/mosta/download/
- Macaque TXT: https://www.braindatacenter.cn/datacenter/web/#/dataSet/details?id=1663381185152036865

## Setup

Uses the `environment.yml` in the repository root.

```bash
conda env create -f environment.yml
conda activate STEM-GTA
```

### Known issue with h5ad loading

The R `anndata` package calls the Python anndata package via reticulate. Without the settings
below, reticulate may try to build its own Python environment when `library(anndata)` is run,
which can lead to build errors (e.g. insufficient GCC version) or unintended automatic package
upgrades, depending on the environment. Make sure to run the following at the start of the
script (already included in `main_make_geneset.R`):

```r
Sys.setenv(RETICULATE_AUTOCONFIGURE = "0")
if (Sys.getenv("CONDA_PREFIX") != "") {
    Sys.setenv(RETICULATE_PYTHON = file.path(Sys.getenv("CONDA_PREFIX"), "bin", "python"))
}
```

Verified working versions: `anndata` (Python) 0.13.3.post0, `pandas` 3.0.5

## Pipeline overview

| Step | Description |
|---|---|
| A | Load h5ad/TXT and reshape into long format with a common schema (`sample_id`, `gene`, `expr`) |
| B | Join with the ortholog table to assign human gene names (`human_gene`) |
| C | Compute expression specificity for each gene (ExprSpecificity = expression / total expression across the gene × 10^6) |
| D | For each sample_id (bin/cell), extract the top `Num_cap` genes by specificity (cap) |
| E | Export in MAGMA format and output a gene count summary |

### About the cap and floor

Two thresholds govern the number of genes obtained from each bin/cell: an upper limit
(`Num_cap`) and a lower limit (`Num_floor`).

- **Cap (upper limit)**: the maximum number of top-specificity genes to keep. If a bin/cell
  has fewer than `Num_cap` detected genes, all of them are output (not truncated).
- **Floor (lower limit)**: a threshold for excluding, after the fact, any bin/cell with fewer
  genes than this. Since the appropriate value can vary by use case, it is not applied within
  the pipeline itself (Step D); instead, apply it as needed using `filter_by_floor()`.

Values currently in use (for reference):

| Data | Num_cap | Num_floor |
|---|---|---|
| MOSTA | 910 | 819 |
| Macaque | 228 | 205 |

### Handling of ties

Top-N gene extraction selects genes at or above the specificity threshold (`>=`). As a result,
when tied specificity values occur, the number of genes selected can slightly exceed the
specified `Num_cap`.
Use `check_tie_excess()` to check the extent of any such excess.

### Handling multiple slides (`add_prefix`)

**When combining multiple slides into one, you can set `add_prefix = TRUE` to prepend a prefix
to `sample_id`/`cell_id`, preventing collisions between slides.**

## How to run

```bash
Rscript main_make_geneset.R
```
