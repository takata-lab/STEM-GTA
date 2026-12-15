# Creating human gene sets for MAGMA from expression data of non-human species

This is code for converting expression data of non-human species (e.g. the crab-eating macaque, *Macaca fascicularis*) to human Ensembl IDs via Ensembl Compara orthologs, linking it to the MAGMA gene location file `NCBI37.3.gene.loc`, and writing the top-N genes by expression specificity of each sample (bin/cell) as MAGMA gene sets.

It does three things:

1. Rewrite the gene IDs in `NCBI37.3.gene.loc` from Entrez IDs to Ensembl IDs (conversion of the human side).
2. Convert non-human data (gene symbols, Entrez IDs or Ensembl IDs — any of them will do; h5ad is also possible) to human orthologs via Compara, and align it to the Loc file from step 1.
3. Compute the expression specificity (ExprSpecificity) and write the top-N genes of each sample as a MAGMA gene set.

## Overview

```
[Human]  NCBI gene_info / gene2ensembl + HGNC + Ensembl GTF
          └─ Making_HS-Ens-Ent-ConvertMasterTable.R ─→ human Entrez-Ensembl conversion table (crosswalk)
                └─ LocEntrezConvertEnsID() ─→ Loc file with Ensembl IDs

[Non-human species]  NCBI gene_info / gene2ensembl + Ensembl GTF
          └─ MakingConvertIDMasterTable() ─→ gene name-Entrez-Ensembl conversion table

[Compara]  Ensembl Compara (orthologs with human)
          └─ SpeciesToHuman_OneToManyAndOneToOne() ─→ cleaned-up Compara

(h5ad) ─ adapter_h5ad() ─→ long-format table (sample_id, gene, expr)
                              │
Non-human data ───────────────┘
  ──(conversion table)──→ non-human Ensembl ID ──(Compara)──→ human Ensembl ID ──→ MergeLoc() ─→ linked to the Loc file
  ──→ calc_specificity() ─→ extract_topN_cap_dt() ─→ (filter_by_floor()) ─→ export_magma_genelist() ─→ MAGMA gene sets
```

## Files

| File | Contents |
|---|---|
| `Geneset-ConvertID-Compara-Loc_main.sh`        | Downloads and preprocesses the required files, and runs R (**a protocol to be executed line by line**) |
| `Making_HS-Ens-Ent-ConvertMasterTable.R`       | Builds the human Entrez-Ensembl conversion table (**includes manual steps**) |
| `R/ComparaMasterTable_function.R`              | Functions that tidy the non-human conversion table and Compara |
| `R/Input2Human_Compara_function.R`             | Functions for ID conversion and linking to the Loc file |
| `R/hd5aAdaptor_function.R`                     | Functions that build a long-format table from an h5ad file (only needed if your data is h5ad; Python is not needed otherwise) |
| `R/STEM-GTA_Making_GeneSet_4MAGMA_function.R`  | Functions for computing expression specificity, extracting the top-N genes and writing the MAGMA gene sets |
| `Geneset-ConvertID-Compara-Loc_main.R`         | Usage example for the above (synthetic macaque expression data) |
| `FUNCTIONS.md`                                 | Description of the functions |
| `data/`                                        | Input files go here (synthetic test data `macaq_test_*.txt` are included) |

## Requirements

- Shell: `wget`, `awk`, `zcat` (`gzip`)
- R: `tidyverse` (dplyr 1.1.1 or later; `pick()` and `relationship=` are used), `data.table`, `stringr`
- **Only if you read h5ad files (optional)**: the R packages `reticulate`, `Matrix` and `anndata`, and the Python package anndata, are required only when you use `R/hd5aAdaptor_function.R`.
  - Run `conda activate STEM-GTA` before starting R (`R/hd5aAdaptor_function.R` is set up to use the Python of `CONDA_PREFIX`).
  - If you do not use h5ad, you do not need to install Python.

## Usage

Work in this folder (the R scripts read `./data/` and `./R/` via relative paths).

### 1. Files you need to prepare (place them in `data/`)

- `NCBI37.3.gene.loc`: the gene location file for MAGMA
  - Columns: `EntrezID CHR ST EN STRAND genesymbol` (no header)
  - Only the IDs are converted to Ensembl IDs, so the IDs follow the version of the downloaded data, while all other information keeps the version of the Loc file you provide.
- Expression data of the non-human species (long format, with header, tab-separated). For h5ad, `adapter_h5ad()` can produce a table of the same form.

  | sample_id | ID        | expr |
  |-----------|-----------|------|
  | sample_1  | FRMPD4    | 2.62 |

  The name of the gene ID column is arbitrary (specify it with `ID_col` in the functions). In the examples, the columns are `gene` (gene symbol), `Other_GeneID` (Entrez ID) and `Other_Ensembl_gene_identifier` (Ensembl ID).
  **`expr` must be non-negative and must not contain NA** (0 is treated as "not expressed").

#### Synthetic test data

Three synthetic expression datasets are provided in the `data/` directory:

- `macaq_test_geneSymbol.txt` (gene symbols)
- `macaq_test_Entrez.txt` (Entrez Gene IDs)
- `macaq_test_Ensembl.txt` (Ensembl gene IDs)

The gene identifiers were obtained from publicly available NCBI and Ensembl annotations for *Macaca fascicularis*. A pool of 2,000 genes with unambiguous mappings between the three identifier types was randomly selected. For each of 20 synthetic samples, 500 genes were randomly selected from this pool, and artificial expression values were generated.

All three files contain the same 10,000 sample–gene observations and expression values, differing only in the gene identifier type.

Both gene detection patterns and expression values were artificially generated. No original RNA-seq data were used. These datasets are intended solely for testing and demonstrating the workflow, not for biological interpretation.

### 2. Download and preprocessing

Run `Geneset-ConvertID-Compara-Loc_main.sh` **from top to bottom, line by line (block by block)**. Running everything at once is not intended.

- Change `DATE`, `TAX1`, `TAX2`, `HGNC_DATE`, `RELEASE`, `RELEASE1`, `RELEASE2`, `Specie1` and `Specie2` at the top to match your non-human species and the versions you use.
- Also change the variables in `Making_HS-Ens-Ent-ConvertMasterTable.R` and `Geneset-ConvertID-Compara-Loc_main.R` to match the shell script.
- Here, Compara was obtained with "Method 1" (all species, about 10 GB). "Method 2" is only for confirming that it gives the same result as Method 1, and is optional.
- Compara is first arranged so that the human Ensembl ID is always in the first column (`human_master`), and then only the target species is extracted.

### 3. Build the human conversion table

```bash
Rscript Making_HS-Ens-Ent-ConvertMasterTable.R
```

This step cross-references NCBI, HGNC and the Ensembl GTF, and produced `260929_NCBI-HGNC-GTF116_ENSG_crosswalk.tsv`.
Because the same versions of the input files can no longer be downloaded, please obtain `260929_NCBI-HGNC-GTF116_ENSG_crosswalk.tsv` from Zenodo (link coming soon).

> **Note: this step includes manual curation.**
> Conflicts found in the combination of NCBI (obtained 2026-09-29), HGNC (obtained 2026-10-16) and Ensembl 116 were handled individually (e.g. `SLC41A3-AS1`, `HILPDA-AS1`, `LINC00595`, `DRD5P3`, `SLC2A9-AS3`, `GPAT2`).
> **If you run it with different versions, these steps will pass through without doing anything (no error is raised).** Be sure to check, using the checking code inside the script, whether the conflicts exist.

### 4. Conversion and linking

Run `Geneset-ConvertID-Compara-Loc_main.R` from top to bottom (the synthetic macaque expression data are used as an example).

```r
# Convert the human Loc file (Entrez IDs) to Ensembl IDs (once per human genome version and Loc file)
LocwithEns <- LocEntrezConvertEnsID(loc = Loc, MasterTable = HS_convert_MT, byLoc = "EntrezID", byMasterTable = "NCBI_entrezID")

# Build the conversion table of the non-human species (once per species and genome version)
MF_convert_MT <- MakingConvertIDMasterTable(G2E = g2e, geneInfo = GeneInfo, GTF = gtf)

# Clean up Compara (once per species and genome version). Thresholds are specified in the conversion functions with highConfidence / homologyIdentity.
compara_flt <- SpeciesToHuman_OneToManyAndOneToOne(compara)

# Convert the non-human data to human Ensembl IDs (the function depends on the ID type)
# "symbol" or "entrez"
res <- convert_to_human_ortholog(df = GS, ID_col = "gene", by = "symbol",
                                 Convert_MT = MF_convert_MT$MasterTable, comparaFlt = compara_flt)
# "ensembl"
res <- convert_ensembl_to_human_ortholog(df = ENS, ID_col = "Other_Ensembl_gene_identifier", comparaFlt = compara_flt)

# Link to the Loc file
converted <- MergeLoc(res = res, Loc_ENS = LocwithEns, sampleID_col = "sample_id", Expr_col = "expr",
                      filter_by_ThisInput = TRUE, many_to_one = "one2manyinMyGenes")
```

### 5. Creating the gene sets (for STEM-GTA)

Compute the expression specificity and write the top-N genes of each sample as MAGMA gene sets (section 7 of `Geneset-ConvertID-Compara-Loc_main.R`).

```r
# (If your data is h5ad) build a long-format table (this function only builds the table from the h5ad). Use this table instead of GS from here on
# source("./R/hd5aAdaptor_function.R")
# long_df <- adapter_h5ad("./data/xxx.h5ad", IDcolName = "gene", value_source = "X")

# Compute the expression specificity (the return value of MergeLoc can be passed as it is)
spec <- calc_specificity(long_df = converted, sampleID_col = "sample_id", Expr_col = "expr")

# Extract the top-N genes of each sample
top <- extract_topN_cap_dt(spec, Num_cap = 100)

# Filter by a lower bound on the number of genes (optional)
top <- filter_by_floor(top, Num_floor = 90)

# Write the MAGMA gene sets (sample ID<TAB>human Ensembl ID)
export_magma_genelist(top, "geneset_for_MAGMA.txt")

# Tally the number of genes per sample, and check for excess caused by ties
gene_count <- summarize_gene_count(top, output_path = "geneCountSummary.txt")
check_tie_excess(gene_count, Num_cap = 100)
```

## Functions

| Function | Role |
|---|---|
| `LocEntrezConvertEnsID`               | Using the prepared conversion table between human Entrez IDs and human Ensembl IDs, converts the Loc file from Entrez IDs to Ensembl IDs. Entries whose Ensembl ID corresponds to more than one Entrez ID are removed |
| `MakingConvertIDMasterTable`          | Builds a gene name (Symbol/Synonym) - Entrez - Ensembl conversion table for the non-human species, cross-checks it against the GTF, and judges the ambiguity of the IDs. Returns `MasterTable` and `to_check` |
| `SpeciesToHuman_OneToManyAndOneToOne` | Tidies Compara so that each gene of the target species (homology_gene_stable_id) appears only once. No thresholds are used, so low-confidence pairs are also taken into account in this judgement |
| `prepare_compara`                     | Filters Compara by the thresholds on is_high_confidence and homology_identity (called inside convert_to_human_ortholog and convert_ensembl_to_human_ortholog) |
| `convert_to_human_ortholog`           | Converts non-human gene symbols / Entrez IDs to human Ensembl IDs using the conversion table and Compara |
| `convert_ensembl_to_human_ortholog`   | Converts Ensembl IDs to human Ensembl IDs using Compara only (neither the NCBI table nor the GTF is used) |
| `MergeLoc`                            | Links the converted data to the Loc file. Can also write per-sample gene lists |
| `adapter_h5ad`                        | Turns the expression matrix of an h5ad file (`X`, a layer, or `raw`) into a long-format table (sample_id, gene, expr) |
| `adapter_mergeloc`                    | Turns the return value of MergeLoc into a three-column table (sample_id, human_gene, expr) (used automatically inside `calc_specificity`) |
| `calc_specificity`                    | Computes the expression specificity (ExprSpecificity) |
| `extract_topN_cap_dt`                 | Extracts the top-N genes by expression specificity of each sample |
| `filter_by_floor`                     | Removes samples whose number of genes is below a lower bound |
| `export_magma_genelist`               | Writes the MAGMA gene sets (sample ID, human Ensembl ID) |
| `summarize_gene_count`, `check_tie_excess` | Tally the number of genes per sample and check for excess caused by ties |

See [FUNCTIONS.md](FUNCTIONS.md) for details.

### Main options of `MergeLoc`

- `many_to_one`: how to handle the case where several genes of the non-human species correspond to one human gene
  - `one2manyinMyGenes` (default): if several genes within your gene set (`gene_pool`) correspond to the same human gene, they are discarded; if there is only one, it is kept
  - `drop`: discard if there are several in the whole Compara after threshold filtering
  - `sum`: add them up (adding TPM or log values changes their meaning, so if you sum, use raw counts)
  - `asif`: keep them as they are (see the notes below)
- `gene_pool`: the gene set of the non-human species (a vector of Ensembl IDs, or a data frame with a column of Ensembl IDs). If omitted, all the genes in the data you passed are used. Genes are counted by whether they are in the pool, not by whether they have a value.
- `filter_by_ThisInput`: `TRUE` keeps only genes present in the data. `FALSE` expands to all genes in the Loc file × all samples and keeps NA. When there are many samples, `FALSE` uses a large amount of memory. `TRUE` is sufficient for creating gene sets.
- `all_mapped_genes_fileName`: if a file name is given, writes two columns, `sample ID<TAB>human Ensembl ID` (no header; rows whose expression is NA are omitted). The expression values are not included, and no expression-specificity-based gene selection is applied. It is normally not needed (gene sets are created with the steps in section 5).

### Record of dropped genes

The `dropped` element returned by each function holds the input IDs that were dropped and the reason. The `summary` of `MergeLoc` holds the count per reason, `kept` (number of input IDs that remained), `total_input` and `kept_human_genes`.

| Stage | Reason |
|---|---|
| `convert_to_human_ortholog` | `multiple_ensembl_ids`, `multiple_entrez_ids`, `ambiguous_symbol`, `no_ensembl_id`, `not_in_GTF`, `gene_name_mismatch`, `not_in_table`, `excluded_by_filter` |
| Compara (common to both conversion functions) | `no_compara`, `filtered_by_compara_threshold` |
| `MergeLoc` | `not_in_pool`, `dropped_by_compara`, `dropped_by_pool`, `not_in_Loc` |

## Expression specificity (ExprSpecificity)

For each gene (`human_gene`), `calc_specificity()` computes the share of the expression in a sample (`sample_id`) relative to **the gene's total expression summed over all samples**.

```
ExprSpecificity = expr / GeneExprSum × 10^6     (GeneExprSum: the gene's total over all samples)
```

The value is expressed per million. The constant `10^6` does not affect the ranking within a sample.

### Input requirements

- `expr` must be **non-negative**. The function stops with an error if there is NA or a non-finite value (such as `Inf`). 0 is treated as "not expressed" and is excluded from the calculation.
- **Negative values stop the function with an error** (centered data, e.g. from `scanpy`'s `sc.pp.scale()`, cannot be used).
- The function stops with an error if the same (sample, gene) pair is duplicated (`many_to_one = "asif"` of `MergeLoc` can create duplicates).
- Which values to use (raw counts, normalized values, log-transformed values) is up to you. **The values are summed as they are.** If log-transformed values are passed, the result is the share of the *log values*, not of the expression levels.

### Choosing the values to pass

- **Raw counts are not recommended.** Differences in the total counts (depth) of each cell (bin) enter the share directly (in one dataset, the total counts per cell differed about 30-fold, from 277 to 8,251).
- Pass **depth-normalized values** (CP10K, CPM, etc.).
  - If they are summed on a linear scale, the weight of one count in a cell with a small depth becomes large, and for sparse data the noise is amplified (example: one count is about 36 in a cell with 277 total counts, and about 1.2 in a cell with 8,251).
  - Values transformed using `log1p` compress this difference (about 3.6 and about 0.8 in the same example). However, the share then becomes the "share of the log values".
- The values are summed as they are. The genes that are selected change depending on which values you use. To convert `log1p`-transformed values (such as `log1p(CP10K)`) back to a linear scale, use `mutate(expr = expm1(expr))`.
- To see how much the choice affects the result, extract the top-N genes with two kinds of values and compare the overlap per sample (e.g. with the Jaccard index).

### Extracting the top-N genes

For each sample, `extract_topN_cap_dt()` extracts the genes whose expression specificity is greater than or equal to the N-th highest value (`>=`). When there are ties, it may return slightly more than N genes (this can be checked with `check_tie_excess()`). For samples with fewer than N genes, only the detected genes are output.

## Design notes (please read before use)

- **How orthologs are selected**: Only correspondences classified as orthologs by Compara are intended to be handled. Among those, every case where "one gene of the target species corresponds to several human genes" is discarded (1,325 + 460 rows for the crab-eating macaque, Ensembl 116). What remains are the one2one pairs and the pairs where "several genes of the target species correspond to one human gene".
- **Meaning of `no_compara`**: "not present in the cleaned-up Compara". It also includes entries discarded by the cleaning described above.
- **How `drop` mode counts**: `homology_per_gene_stable_id` is counted in Compara after threshold filtering.
- **Threshold filtering and NA**: rows where `homology_identity` or `is_high_confidence` is NA are removed by the threshold filter (in the Ensembl files, these columns contain no NA).
- **`asif` mode**: the same (sample, human Ensembl ID) pair may appear in several rows. `calc_specificity` stops if there are duplicates.
- **Versioned Ensembl IDs** (such as `ENSMFAG00000003292.1`) are not supported. Remove the version suffix beforehand. `convert_ensembl_to_human_ortholog` warns if any are present.
- **Ensembl ID input**: only whether the ID is present in Compara is checked. Compara and the GTF are built from the same Ensembl release, so no check against the GTF is made. If many input IDs end up as `no_compara` (more than 50% by default), suspect a mismatch of the Ensembl release.
- **Loc coordinates** are GRCh37, whereas the IDs are Ensembl 116 (GRCh38). Because only the IDs are converted, the result is a mixture.
- **Symbol matching** is done in upper case. Both Symbol and Synonyms are used, and names that match more than one gene are not used.
- **h5ad input** (`adapter_h5ad`) requires a non-negative matrix without NA. The function stops if there is NA or a negative value. Zeros are removed as "not expressed".

## Record for reproducibility

| Item | Value used here |
|---|---|
| Date NCBI gene_info / gene2ensembl were obtained | 2026-09-29 |
| Date the HGNC complete set was obtained | 2026-10-16 |
| Ensembl release | 116 (human GRCh38.116, macaque Macaca_fascicularis_6.0.116) |
| Taxon ID | 9606 (human), 9541 (*Macaca fascicularis*) |
| Random seed for synthetic data | 1 |
| Synthetic gene pool size | 2,000 |
| Number of synthetic samples | 20 |
| Number of genes per sample | 500 |
| Synthetic expression values | Uniform distribution (0.01–3.07), rounded to two decimal places |

## Data sources

- NCBI Gene: https://ftp.ncbi.nlm.nih.gov/gene/DATA/
- HGNC: https://www.genenames.org/
- Ensembl / Ensembl Compara: https://www.ensembl.org/
- MAGMA: https://cncr.nl/research/magma/
