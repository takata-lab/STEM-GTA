# Function reference

This describes the functions in this folder.
The example objects (`g2e`, `GeneInfo`, `gtf`, `compara`, `Loc`, `GS`, etc.) are created in `Geneset-ConvertID-Compara-Loc_main.R`.

| Function | File | Role |
|---|---|---|
| [`LocEntrezConvertEnsID`](#locentrezconvertensid) | R/Input2Human_Compara_function.R | Converts the gene IDs of a Loc file from Entrez IDs to Ensembl IDs |
| [`MakingConvertIDMasterTable`](#makingconvertidmastertable) | R/ComparaMasterTable_function.R | Builds a gene name - Entrez - Ensembl conversion table for a non-human species |
| [`SpeciesToHuman_OneToManyAndOneToOne`](#speciestohuman_onetomanyandonetoone) | R/ComparaMasterTable_function.R | Tidies Compara so that each non-human gene appears only once |
| [`prepare_compara`](#prepare_compara) | R/Input2Human_Compara_function.R | Filters Compara by thresholds (used internally) |
| [`convert_to_human_ortholog`](#convert_to_human_ortholog) | R/Input2Human_Compara_function.R | Converts gene names / Entrez IDs to human Ensembl IDs |
| [`convert_ensembl_to_human_ortholog`](#convert_ensembl_to_human_ortholog) | R/Input2Human_Compara_function.R | Converts Ensembl IDs to human Ensembl IDs |
| [`MergeLoc`](#mergeloc) | R/Input2Human_Compara_function.R | Links the converted data to the Loc file. Can also write per-sample gene lists |
| [`adapter_h5ad`](#adapter_h5ad) | R/hd5aAdaptor_function.R | Turns the expression matrix of an h5ad file into a long-format table (sample_id, gene, expr) |
| [`adapter_mergeloc`](#adapter_mergeloc) | R/STEM-GTA_Making_GeneSet_4MAGMA_function.R | Turns the return value of MergeLoc into a three-column table |
| [`calc_specificity`](#calc_specificity) | R/STEM-GTA_Making_GeneSet_4MAGMA_function.R | Computes the expression specificity (ExprSpecificity) |
| [`extract_topN_cap_dt`](#extract_topn_cap_dt-extract_topn_cap), `extract_topN_cap` | R/STEM-GTA_Making_GeneSet_4MAGMA_function.R | Extracts the top-N genes of each sample |
| [`filter_by_floor`](#filter_by_floor) | R/STEM-GTA_Making_GeneSet_4MAGMA_function.R | Removes samples whose number of genes is below a lower bound |
| [`summarize_gene_count`](#summarize_gene_count) | R/STEM-GTA_Making_GeneSet_4MAGMA_function.R | Tallies the number of genes per sample |
| [`check_tie_excess`](#check_tie_excess) | R/STEM-GTA_Making_GeneSet_4MAGMA_function.R | Checks for excess over the cap caused by ties |
| [`export_magma_genelist`](#export_magma_genelist) | R/STEM-GTA_Making_GeneSet_4MAGMA_function.R | Writes the MAGMA gene sets |
| [`myVennNums`](#myvennnums-my3vennnums), `my3VennNums` | R/ComparaMasterTable_function.R | Counts the overlap between two (three) vectors |

---

## LocEntrezConvertEnsID

**Rewrites the gene IDs of a Loc file from Entrez IDs to Ensembl IDs**

### Description
Replaces the first column of the gene location file for MAGMA (`NCBI37.3.gene.loc`) from human Entrez IDs to Ensembl IDs. Everything else (position, strand, gene name) is left unchanged. Genes whose Ensembl ID cannot be determined one-to-one are removed.

### Usage
```r
LocEntrezConvertEnsID(loc, MasterTable,
                      byLoc         = "EntrezID",
                      byMasterTable = "NCBI_entrezID")
```

### Arguments
| Argument | Description |
|---|---|
| `loc` | The Loc data frame. Needs the columns `CHR`, `ST`, `EN`, `STRAND`, `genesymbol`, and the ID column specified by `byLoc`. |
| `MasterTable` | The human conversion table (the output of `Making_HS-Ens-Ent-ConvertMasterTable.R`). Needs the columns `agree_ensID`, `agree_ensID_dup_geneID`, and the column specified by `byMasterTable`. |
| `byLoc` | The name of the ID column in `loc`. |
| `byMasterTable` | The name of the column in `MasterTable` to be matched against `byLoc`. |

### Details
Only the rows of `MasterTable` where `agree_ensID` is not missing and `agree_ensID_dup_geneID == 1` (one Ensembl ID corresponds to only one gene ID) are used. The join keys are coerced to character.

### Value
A data frame with the columns `agree_ensID, CHR, ST, EN, STRAND, genesymbol`. Rows that did not receive an Ensembl ID are not included.

### Note
An error or warning is raised in the following cases:
- The ID column of `loc` contains missing values or duplicates: error
- `MasterTable` lacks `agree_ensID`, or the `byLoc` / `byMasterTable` column is missing: error
- The resulting `agree_ensID` contains duplicates: warning

### Example
```r
LocwithEns <- LocEntrezConvertEnsID(loc = Loc, MasterTable = HS_convert_MT,
                                    byLoc = "EntrezID", byMasterTable = "NCBI_entrezID")
```

---

## MakingConvertIDMasterTable

**Builds a gene name - Entrez ID - Ensembl ID conversion table for a non-human species**

### Description
Cross-references NCBI `gene2ensembl` and `gene_info` with the Ensembl GTF to build a correspondence table of gene names (Symbol and Synonyms), Entrez IDs and Ensembl IDs. The uniqueness of the correspondences and whether they are supported by the GTF are recorded as columns.

### Usage
```r
MakingConvertIDMasterTable(G2E, geneInfo, GTF)
```

### Arguments
| Argument | Description |
|---|---|
| `G2E` | `gene2ensembl` of the non-human species (restricted by Taxon ID). Needs the columns `GeneID`, `Ensembl_gene_identifier`. |
| `geneInfo` | `gene_info` of the non-human species. Needs the columns `GeneID`, `Symbol`, `Synonyms`, `Symbol_from_nomenclature_authority` (a `-` in `Synonyms` is treated as missing). |
| `GTF` | The `gene` rows of the Ensembl GTF as a table. Needs the columns `gene_stable_id`, `gene_name` (`chr`, `start`, `end`, `strand`, `gene_biotype` are carried over as they are). |

### Details
`Synonyms` is split on `|` and expanded to one row per gene name (the number of rows grows by the number of gene names + Synonyms). The columns used for judgement are as follows.

| Column | Values | Meaning |
|---|---|---|
| `EnsID_per_GeneID` | integer | Number of Ensembl IDs corresponding to one Entrez ID |
| `GeneID_per_EnsID` | integer | Number of Entrez IDs corresponding to one Ensembl ID |
| `SymbolAmbiguous` | `no_Symbol` / `DupSymbol` / `UniqueSymbol` | Whether the Symbol corresponds to more than one GeneID |
| `EnsIDinGTF` | `no_EnsID` / `NotinGTF` / `no_GTFgenename` / `GeneNameMatch` / `no_GeneNameMatch` / `Error` | No Ensembl ID / not in the GTF / no gene name in the GTF / the GTF gene name matches the Symbol or Synonyms / it does not match |
| `GeneNames`, `GeneNames_up` | character | The expanded gene names (`_up` is the gene name converted to upper case) |
| `GeneNamesAmbiguous` | `no_GeneNames` / `AmbiguousGeneNames` / `UniqueGeneNames` | Whether the same gene name (in upper case) corresponds to more than one GeneID |

All matching is done in upper case. This function does not delete rows; the decision on what to drop is made on the `convert_to_human_ortholog` side.

### Value
A list with the following two elements.
- `MasterTable`: a data frame with all of the columns above, expanded per gene name.
- `to_check`: the rows with `SymbolAmbiguous == "UniqueSymbol"` and `EnsIDinGTF == "no_GeneNameMatch"`. A table for visually checking entries whose ID is uniquely determined but is not supported by the gene name in the GTF.

### Example
```r
MF_convert_MT <- MakingConvertIDMasterTable(G2E = g2e, geneInfo = GeneInfo, GTF = gtf)
MF_convert_MT$MasterTable
MF_convert_MT$to_check
```

---

## SpeciesToHuman_OneToManyAndOneToOne

**Tidies Compara so that each non-human gene appears only once**

### Description
From a human-first Compara table, keeps only the rows in which the non-human gene (`homology_gene_stable_id`) appears exactly once. many2many pairs, and pairs in which one non-human gene corresponds to several human genes, are removed.

### Usage
```r
SpeciesToHuman_OneToManyAndOneToOne(Compara)
```

### Arguments
| Argument | Description |
|---|---|
| `Compara` | A Compara data frame in which the human gene comes first (`gene_stable_id` is human, `homology_gene_stable_id` is the non-human species). Needs the columns `gene_stable_id`, `identity`, `homology_type`, `homology_gene_stable_id`, `homology_identity`, `is_high_confidence`. |

### Details
Keeps only the six required columns, removes duplicated rows, and then keeps the rows in which `homology_gene_stable_id` appears only once. The number of input rows, the number of rows after removing duplicates and the number of remaining rows are shown with `message()`. The `gene_stable_id` (human) side may correspond to several non-human genes (one2many).

### Value
A data frame with six columns. `homology_gene_stable_id` is unique.

### Note
The Compara file is assumed to have been restricted to orthologs only and arranged human-first by the shell protocol (the part that extracts the species from `human_master`).

### Example
```r
compara_flt <- SpeciesToHuman_OneToManyAndOneToOne(compara)
```

---

## prepare_compara

**Filters Compara by thresholds**

### Description
Filters Compara by thresholds on `is_high_confidence` and `homology_identity`, and adds a column with the number of correspondences per human gene. It is called from inside `convert_to_human_ortholog` and `convert_ensembl_to_human_ortholog`, so it is normally not used directly.

### Usage
```r
prepare_compara(Compara_flt, HighConfidence = 1, HomologyIdentity = 0)
```

### Arguments
| Argument | Description |
|---|---|
| `Compara_flt` | The output of `SpeciesToHuman_OneToManyAndOneToOne`. |
| `HighConfidence` | Only rows where `is_high_confidence` is greater than or equal to this value are used. |
| `HomologyIdentity` | Only rows where `homology_identity` is greater than or equal to this value are used. |

### Details
`homology_per_gene_stable_id` is a column that counts the rows per human gene in Compara **after filtering by the thresholds**. Rows where `is_high_confidence` or `homology_identity` is missing are removed by the threshold filter (in the Ensembl files, these are never missing).

### Value
The filtered data frame (with the column `homology_per_gene_stable_id`). `attr(, "all_homology_ids")` holds the `homology_gene_stable_id` values before filtering by the thresholds (used to distinguish "dropped by the threshold" from "not there in the first place").

---

## convert_to_human_ortholog

**Converts gene names / Entrez IDs to human Ensembl IDs**

### Description
Converts the gene names (Symbols) or Entrez IDs in your data to Ensembl IDs with the conversion table, and attaches human Ensembl IDs via Compara. Genes that are dropped are recorded together with the reason.

### Usage
```r
convert_to_human_ortholog(df, ID_col = "gene",
                          by = c("symbol", "entrez"),
                          Convert_MT, comparaFlt,
                          highConfidence   = 1,
                          homologyIdentity = 0,
                          filteroutofGTF      = TRUE,
                          Match_GeneNameinGTF = TRUE)
```

### Arguments
| Argument | Description |
|---|---|
| `df` | Your data (long format, per sample). |
| `ID_col` | The name of the ID column in `df`. |
| `by` | The type of ID: `"symbol"` (gene name) or `"entrez"`. For Ensembl IDs, use `convert_ensembl_to_human_ortholog`. |
| `Convert_MT` | `MakingConvertIDMasterTable()$MasterTable`. |
| `comparaFlt` | The output of `SpeciesToHuman_OneToManyAndOneToOne`. |
| `highConfidence`, `homologyIdentity` | The thresholds of `prepare_compara`. |
| `filteroutofGTF` | If `TRUE`, removes Ensembl IDs that are not in the GTF (`NotinGTF`). |
| `Match_GeneNameinGTF` | If `TRUE`, removes entries whose GTF gene name does not match the Symbol/Synonyms (`no_GeneNameMatch`). |

### Details
The conversion table is filtered by the following conditions:
- An Ensembl ID exists (`EnsIDinGTF != "no_EnsID"`)
- One Entrez ID corresponds to only one Ensembl ID, and one Ensembl ID corresponds to only one Entrez ID
- The Symbol does not overlap with other GeneIDs (`UniqueSymbol`)
- If `filteroutofGTF` and `Match_GeneNameinGTF` are `TRUE`, the rows described above are removed
- For `by = "symbol"`, only `UniqueGeneNames` are used in addition (aliases that match several genes are not used)

Gene names are matched in upper case, against both the Symbol and the Synonyms.

### Value
A list with the following three elements.
- `data`: the columns of `df` + `MyID` (the original ID) + `homology_gene_stable_id` (the Ensembl ID of the non-human species) + `GeneID`, `Symbol`, `gene_name`, `EnsIDinGTF` from the conversion table + `gene_stable_id` (human), `identity`, `homology_type`, `homology_identity`, `is_high_confidence`, `homology_per_gene_stable_id` from Compara.
- `dropped`: the input IDs that were dropped, and the reason (`MyID`, `reason`). The first reason that applies is recorded.

  | reason | Meaning |
  |---|---|
  | `multiple_ensembl_ids` | One Entrez ID corresponds to several Ensembl IDs |
  | `multiple_entrez_ids` | One Ensembl ID corresponds to several Entrez IDs |
  | `ambiguous_symbol` | The gene name corresponds to several GeneIDs (only for `by = "symbol"`) |
  | `no_ensembl_id` | No Ensembl ID is attached |
  | `not_in_GTF` | Not in the GTF |
  | `gene_name_mismatch` | Does not match the gene name in the GTF |
  | `not_in_table` | Not in the conversion table |
  | `excluded_by_filter` | None of the above; removed by the filtering of the conversion table |
  | `filtered_by_compara_threshold` | Present in Compara, but dropped by the threshold |
  | `no_compara` | Not in the cleaned-up Compara (includes entries discarded by `SpeciesToHuman_OneToManyAndOneToOne`) |

- `compara_used`: Compara filtered by the thresholds. It is returned so that the same one can also be passed to `MergeLoc`.

### Example
```r
GSwithCompara  <- convert_to_human_ortholog(df = GS, ID_col = "gene", by = "symbol",
                      Convert_MT = MF_convert_MT$MasterTable, comparaFlt = compara_flt)
ENZwithCompara <- convert_to_human_ortholog(df = ENZ, ID_col = "Other_GeneID", by = "entrez",
                      Convert_MT = MF_convert_MT$MasterTable, comparaFlt = compara_flt)
```

---

## convert_ensembl_to_human_ortholog

**Converts Ensembl IDs to human Ensembl IDs**

### Description
Attaches human Ensembl IDs to the non-human Ensembl IDs in your data using Compara only. Neither the NCBI conversion table nor the GTF is used.

### Usage
```r
convert_ensembl_to_human_ortholog(df, ID_col = "gene", comparaFlt,
                                  highConfidence   = 1,
                                  homologyIdentity = 0,
                                  warn_rate        = 0.5)
```

### Arguments
| Argument | Description |
|---|---|
| `df` | Your data (long format, per sample). |
| `ID_col` | The name of the Ensembl ID column in `df`. |
| `comparaFlt` | The output of `SpeciesToHuman_OneToManyAndOneToOne`. |
| `highConfidence`, `homologyIdentity` | The thresholds of `prepare_compara`. |
| `warn_rate` | A warning is issued if the proportion of input IDs that are not in Compara (`no_compara`) exceeds this value. |

### Details
Compara and the GTF are built from the same Ensembl release, so no check against the GTF is made. There are two reasons for dropping: `no_compara` and `filtered_by_compara_threshold`. Versioned Ensembl IDs such as `.1` do not match Compara, so the version suffix must be removed beforehand (a warning is issued if there are any).

### Value
A list of the same form as `convert_to_human_ortholog` (`data`, `dropped`, `compara_used`). `data` consists of the columns of `df` + `MyID` + `homology_gene_stable_id` + the six Compara columns, and can be passed directly to `MergeLoc`.

### Warning
- When versioned Ensembl IDs are present
- When the proportion of `no_compara` exceeds `warn_rate` (suspect a difference in the Ensembl release or in the ID format)

### Example
```r
ENSwithCompara <- convert_ensembl_to_human_ortholog(df = ENS, ID_col = "Other_Ensembl_gene_identifier",
                                                    comparaFlt = compara_flt)
```

---

## MergeLoc

**Links the converted data to the Loc file (can also write per-sample gene lists)**

### Description
Joins the result of `convert_to_human_ortholog` or `convert_ensembl_to_human_ortholog` to the Loc file with human Ensembl IDs. You can choose how to handle the case where several genes of your species correspond to one human gene.

### Usage
```r
MergeLoc(res, Loc_ENS, sampleID_col = NULL, Expr_col = "expr",
         gene_pool = NULL, filter_by_ThisInput = TRUE,
         all_mapped_genes_fileName = NA,
         many_to_one = c("one2manyinMyGenes", "drop", "sum", "asif"))
```

### Arguments
| Argument | Description |
|---|---|
| `res` | The return value of `convert_to_human_ortholog` or `convert_ensembl_to_human_ortholog` (`data`, `dropped`, `compara_used`). |
| `Loc_ENS` | The output of `LocEntrezConvertEnsID` (the first column is `agree_ensID`). |
| `sampleID_col` | The name of the sample ID column. If `NULL`, the first column of `res$data`. A gene ID column (such as `MyID`) cannot be specified. |
| `Expr_col` | The name of the expression column. |
| `gene_pool` | The gene set of your species. A vector of Ensembl IDs, or a data frame with a `homology_gene_stable_id` / `Ensembl_gene_identifier` column. If `NULL`, all the genes in `res$data`. |
| `filter_by_ThisInput` | `TRUE`: only genes present in the data. `FALSE`: expands to all genes in the Loc file × all samples, and leaves `NA` where there is no data. |
| `all_mapped_genes_fileName` | If a file name is given, a per-sample gene list (two columns: sample ID and human Ensembl ID) is written. Normally not needed (gene sets are created from `calc_specificity` onward). |
| `many_to_one` | How to handle the case where several genes of your species correspond to one human gene (see below). |

### Details
Processing is done in the following order.

1. Decide `gene_pool`.
2. Remove genes outside the pool (`not_in_pool`).
3. Within the pool, count the genes of your species that correspond to the same human gene (`n_in_pool`; counted by whether they are in the pool, not by whether they have a value).
4. Remove human genes that are not in the Loc file (`not_in_Loc`).
5. Apply `many_to_one`.
6. Join to the Loc file.
7. Tally the number of dropped genes.
8. If a file name is given, write the per-sample gene list.

Options for `many_to_one`:

| Value | Behavior |
|---|---|
| `one2manyinMyGenes` (default) | If several genes within the pool correspond to the same human gene, they are discarded (`dropped_by_pool`); if there is only one, it is kept |
| `drop` | Discarded if there are several in the whole Compara filtered by the thresholds (`dropped_by_compara`) |
| `sum` | Adds up the expression per sample (`homology_gene_stable_id` is joined with `;`, and the count goes into `n_source_genes`). NA if all are NA. Adding TPM or log values changes their meaning, so use raw counts |
| `asif` | Kept as they are. The same (sample, human Ensembl ID) pair may appear in several rows |

### Value
A list with the following three elements.
- `data`: the result joined to the Loc file. When `filter_by_ThisInput = FALSE`, it has (number of rows of the Loc file) × (number of samples) rows.
- `dropped`: the input IDs that were dropped, and the reason. In addition to the reasons of `convert_*`, it includes `not_in_pool`, `dropped_by_compara`, `dropped_by_pool`, `not_in_Loc`.
- `summary`: the number of input IDs per reason. It includes the rows `kept` (number of input IDs that remained), `total_input` (number of input IDs) and `kept_human_genes` (number of human genes with a value).

When `all_mapped_genes_fileName` is specified, two columns, `sample ID<TAB>human Ensembl ID`, are written without a header, tab-separated (rows whose expression is NA are excluded; the expression values are not included in the file).

### Note
- `filter_by_ThisInput = FALSE` expands to all genes in the Loc file × all samples, so it uses a large amount of memory when there are many samples. `TRUE` is sufficient for creating gene sets.
- A warning is issued if the number of unique values of `sampleID_col` exceeds half the number of rows (a check that you have not specified a gene ID column).

### Example
```r
ENZconverted <- MergeLoc(res = ENZwithCompara, Loc_ENS = LocwithEns,
                      sampleID_col = "sample_id", Expr_col = "expr",
                      filter_by_ThisInput = TRUE,
                      all_mapped_genes_fileName = "macaq_test_Entrezconverted.txt",
                      many_to_one = "one2manyinMyGenes")
ENZconverted$summary
```

---

## adapter_h5ad

**Turns the expression matrix of an h5ad file into a long-format table (sample_id, gene, expr)**

### Description
Takes the non-zero entries from the expression matrix of an h5ad file (`X`, a layer, or `raw`) and turns them into a long-format table. It is used to prepare per-bin/per-cell expression values, e.g. from spatial transcriptomics, as input for `convert_to_human_ortholog` and the like.

### Usage
```r
source("./R/hd5aAdaptor_function.R")   # activate the conda environment before starting R
adapter_h5ad(h5ad_path, sample_prefix = NULL, add_prefix = FALSE,
             IDcolName = "gene", value_source = "X", layer_name = NULL)
```

### Arguments
| Argument | Description |
|---|---|
| `h5ad_path` | Path to the h5ad file. |
| `sample_prefix` | Prefix added to `sample_id` (prevents `sample_id` collisions when several slides are combined). |
| `add_prefix` | If `TRUE`, `sample_id` becomes `sample_prefix_sample_id`. The function stops if it is `TRUE` and `sample_prefix` is not specified. |
| `IDcolName` | Name of the gene ID column (`gene`, `EntrezID`, `EnsemblID`, etc.). |
| `value_source` | Where the expression matrix is taken from: `"X"` (default), `"layer"` (specify `layer_name`), or `"raw"` (uses `raw$X`, with gene names from `raw$var_names`). |
| `layer_name` | Name of the layer when `value_source = "layer"`. If it does not exist, the function stops after listing the available layers. |

### Details
The row names (`obs_names`) become `sample_id` and the column names (`var_names`) become the genes. If the matrix is not sparse, it is converted to a sparse matrix. **If there is even one NA or negative value, the function stops** (only non-negative expression matrices are supported). Zeros are removed as "not expressed".

Only when you use this function, the R packages `reticulate`, `Matrix` and `anndata`, and the Python package anndata, are required (they are not needed if you do not use h5ad). `hd5aAdaptor_function.R` is set up at its top to use the Python of `CONDA_PREFIX`, so run `conda activate STEM-GTA` before starting R.

### Value
A tibble with the columns `sample_id`, the name given by `IDcolName`, and `expr`.

### Example
```r
long_df <- adapter_h5ad("./data/xxx.h5ad", IDcolName = "gene", value_source = "X")
```

---

## adapter_mergeloc

**Turns the return value of MergeLoc into a three-column table (sample_id, human_gene, expr)**

### Description
Takes three columns from `$data` of the return value of `MergeLoc`: the sample, the human Ensembl ID (`agree_ensID`) and the expression. It is used automatically when the return value of `MergeLoc` is passed to `calc_specificity`, so it normally does not need to be called directly.

### Usage
```r
adapter_mergeloc(merge_res, sampleID_col = "sample_id", Expr_col = "expr")
```

### Arguments
| Argument | Description |
|---|---|
| `merge_res` | The return value of `MergeLoc` (a list with `$data`). |
| `sampleID_col` | Name of the sample ID column. |
| `Expr_col` | Name of the expression column. |

### Value
A tibble with the columns `sample_id`, `human_gene` and `expr`. Rows where the expression is NA (rows without data that appear when `filter_by_ThisInput = FALSE` expands the data to all genes of the Loc file) are removed as "not expressed".

---

## calc_specificity

**Computes the expression specificity (ExprSpecificity)**

### Description
For each gene, computes the share of the expression in the sample relative to the gene's total expression over all samples (`GeneExprSum`), per million.

```
ExprSpecificity = expr / GeneExprSum × 10^6
```

### Usage
```r
calc_specificity(long_df, sampleID_col = "sample_id", Expr_col = "expr")
```

### Arguments
| Argument | Description |
|---|---|
| `long_df` | Either (a) the return value of `MergeLoc` (a list with `$data`), or (b) a three-column table whose first column is the sample, second column the human gene and third column the expression. |
| `sampleID_col`, `Expr_col` | In case (a), the names of the sample ID and expression columns. |

### Details
In case (a), the three columns are taken with `adapter_mergeloc`. The input is handled by column **position** (1st column: sample, 2nd column: gene, 3rd column: expression). The function stops in the following cases:
- The number of columns is not three.
- The third column is not numeric.
- The second or third column contains NA.
- The third column contains non-finite values (such as `Inf`).
- The third column contains negative values.
- The same (sample, gene) pair is duplicated (this can happen with `many_to_one = "asif"` of `MergeLoc`).

After the checks, the names of columns 1 to 3 are unified to `sample_id`, `human_gene` and `expr` (the later functions use these names). Rows with zero expression are removed. **The values are summed as they are.** If log-transformed values are passed, the result is the share of the log values. See "Choosing the values to pass" in the README for which values to pass.

### Value
A table with the columns `sample_id`, `human_gene`, `expr`, `GeneExprSum` and `ExprSpecificity`.

### Example
```r
spec <- calc_specificity(long_df = converted, sampleID_col = "sample_id", Expr_col = "expr")
```

---

## extract_topN_cap_dt, extract_topN_cap

**Extracts the top-N genes by expression specificity of each sample**

### Description
From the output of `calc_specificity`, extracts for each `sample_id` the genes whose `ExprSpecificity` is greater than or equal to the N-th highest value (`>=`). `extract_topN_cap_dt` is the `data.table` version (fast, recommended); `extract_topN_cap` is the `group_split` version (kept for reference).

### Usage
```r
extract_topN_cap_dt(spec_df, Num_cap)
extract_topN_cap(spec_df, Num_cap)
```

### Arguments
| Argument | Description |
|---|---|
| `spec_df` | The output of `calc_specificity`. |
| `Num_cap` | Upper limit on the number of genes to extract (a positive integer). Otherwise the function stops (`extract_topN_cap_dt`). |

### Details
When there are ties (the same `ExprSpecificity`), the result may slightly exceed `Num_cap`. For samples with fewer than `Num_cap` genes, all detected genes are kept.

### Value
A table with the columns of `spec_df` (`extract_topN_cap_dt` returns a `data.table`, with `sample_id` first).

### Example
```r
top <- extract_topN_cap_dt(spec, Num_cap = 100)
```

---

## filter_by_floor

**Removes samples whose number of genes is below a lower bound**

### Usage
```r
filter_by_floor(top_df, Num_floor)
```

### Arguments
| Argument | Description |
|---|---|
| `top_df` | The output of `extract_topN_cap_dt` (with the upper limit already applied). |
| `Num_floor` | `sample_id` with fewer genes than this are removed. |

### Value
`top_df` without the samples that have fewer than `Num_floor` genes.

---

## summarize_gene_count

**Tallies the number of genes per sample**

### Usage
```r
summarize_gene_count(top_df, output_path = NULL)
```

### Arguments
| Argument | Description |
|---|---|
| `top_df` | The output of `extract_topN_cap_dt` or `filter_by_floor`. |
| `output_path` | If a file name is given, the tally is written with a header, tab-separated. |

### Value
A table of `sample_id` and `N_genes` (the number of genes per sample).

---

## check_tie_excess

**Checks for excess over the cap caused by ties**

### Description
Displays the number and proportion of samples that exceed `Num_cap`. A warning is issued if the proportion exceeds a threshold.

### Usage
```r
check_tie_excess(summary_df, Num_cap, warn_threshold = 0.05)
```

### Arguments
| Argument | Description |
|---|---|
| `summary_df` | The output of `summarize_gene_count` (`sample_id`, `N_genes`). **It is not the top-N table itself.** |
| `Num_cap` | The upper limit that was specified. |
| `warn_threshold` | A warning is issued if the proportion of samples exceeding `Num_cap` is above this value (default 5%). |

### Value
A list with `n_total`, `n_excess`, `pct_excess` and `max_excess`, returned invisibly.

### Example
```r
gene_count <- summarize_gene_count(top)
check_tie_excess(gene_count, Num_cap = 100)
```

---

## export_magma_genelist

**Writes the MAGMA gene sets**

### Description
Writes two columns, the sample (the name of the gene set) and its gene (human Ensembl ID), without a header, tab-separated.

### Usage
```r
export_magma_genelist(top_df, output_path)
```

### Arguments
| Argument | Description |
|---|---|
| `top_df` | The output of `extract_topN_cap_dt` or `filter_by_floor` (needs the columns `sample_id` and `human_gene`). |
| `output_path` | The file name to write. |

### Value
None (`invisible(NULL)`).

### Example
```r
export_magma_genelist(top, "geneset_for_MAGMA.txt")
```

---

## myVennNums, my3VennNums

**Counts the overlap between two (three) vectors**

### Usage
```r
myVennNums(A, B, names = c("A", "B"))
my3VennNums(A, B, C, names = c("A", "B", "C"))
```

### Arguments
| Argument | Description |
|---|---|
| `A`, `B`, `C` | The vectors to compare. |
| `names` | Names given to the first elements (the lengths of the vectors). |

### Value
A named numeric vector.
- `myVennNums`: `A`, `B` (total lengths), `uniqA`, `uniqB` (numbers of unique values), `A_only`, `B_only`, `overlap`, `union`.
- `my3VennNums`: the three-vector version of the above. `A_only`, `B_only`, `C_only`, the intersections of exactly two (`AB_only`, `AC_only`, `BC_only`), the intersection of all three (`overlap`), and `union`.

### Note
`NA` is also counted as one value. If you want to exclude `NA`, apply `na.omit()` before passing the vectors.

### Example
```r
myVennNums(compara_flt$gene_stable_id, LocwithEns$agree_ensID,
           names = c("ComparaEnsID", "LocEnsID"))
```
