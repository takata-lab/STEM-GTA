###############################################
## Environment setup (required for h5ad loading)
###############################################
## Run `conda activate STEM-GTA` before starting R

Sys.setenv(RETICULATE_AUTOCONFIGURE = "0")   ## Disable reticulate's automatic Python setup

if (Sys.getenv("CONDA_PREFIX") != "") {
    Sys.setenv(RETICULATE_PYTHON = file.path(Sys.getenv("CONDA_PREFIX"), "bin", "python"))
} else {
    warning("CONDA_PREFIX not set. Please run `conda activate <env_name>` before starting R, or h5ad loading may fail.")
}

###############################################
## Load required libraries
###############################################

library(reticulate)   # used internally by the anndata package (Python interop)
library(Matrix)       # handling sparse matrices (dgCMatrix etc.), triplet conversion via summary()
library(anndata)      # read_h5ad() - reading h5ad files
library(data.table)   # fread() - fast TXT file reading
library(tidyverse)    # dplyr (select, filter, mutate, transmute, etc.),
                       # tibble, stringr (str_c), all loaded together

###############################################
## Step A: Per-species data loading/formatting (adapters)
## Common output schema: sample_id, gene, expr
###############################################

## ---- h5ad adapter (for MOSTA / mouse) ----
## h5ad_path      : path to the h5ad file
## homolog_genes  : vector of gene names (the gene column of the homolog table) to filter on.
##                  If NULL, no filtering is applied (all genes are converted to long format)
## add_prefix     : whether to add a prefix to avoid sample_id collisions when combining multiple slides
## sample_prefix  : prefix to attach to sample_id (used when combining multiple slides)
adapter_h5ad <- function(h5ad_path, homolog_genes = NULL, sample_prefix = NULL, add_prefix = FALSE){

    H5AD <- read_h5ad(h5ad_path)
    sparse_X <- H5AD$X

    ## H5AD$X has no dimnames, so set them explicitly from var_names/obs_names.
    ## They arrive as a pandas.Index and are not converted correctly by as.character(),
    ## so retrieve them via $tolist() instead.
    rownames(sparse_X) <- H5AD$obs_names$tolist()
    colnames(sparse_X) <- H5AD$var_names$tolist()

    cat("Loaded:", h5ad_path, "\n")
    cat("  original dim:", paste(dim(sparse_X), collapse=" x "), "\n")

    if(!is.null(homolog_genes)){
        use_cols <- colnames(sparse_X) %in% homolog_genes
        cat("  matched genes:", sum(use_cols), "out of", length(homolog_genes), "homolog entries\n")
        sparse_X <- sparse_X[, use_cols]
        cat("  filtered to homolog genes:", paste(dim(sparse_X), collapse=" x "), "\n")
    }

    triplet <- summary(sparse_X)

    long_df <- tibble(
        sample_id = rownames(sparse_X)[triplet$i],
        gene      = colnames(sparse_X)[triplet$j],
        expr      = as.numeric(triplet$x)
    )

    long_df <- long_df %>% filter(expr > 0)

    if(add_prefix == TRUE){
        if(is.null(sample_prefix)){
        stop("add_prefix=TRUE but sample_prefix was not specified.")
         }
    long_df <- long_df %>% mutate(sample_id = str_c(sample_prefix, "_", sample_id))
    }

    cat("  long format rows:", nrow(long_df), "\n")
    return(long_df)
}
## NOTE1: Depending on the anndata (Python) version, H5AD$obs_names / H5AD$var_names
## may be passed to R still as a pandas.Index object and not converted correctly by as.character()
## (it collapses to a character vector of length 1, the printed representation of the object).
## In that case, going through $tolist() retrieves it as a proper character vector.
## Verified working version: anndata (Python) 0.13.3.post0, pandas 3.0.5
## NOTE2: When combining multiple slides into one, set add_prefix=TRUE
## to avoid sample_id/cell_id collisions.


## ---- TXT adapter (for macaque) ----
## txt_path      : path to a total_gene_*.round.txt file (long-format table containing
##                 chip, gene, cell_id, expr, etc.)
## homolog_genes : gene column of the homolog table. If NULL, no filtering is applied
## add_prefix    : whether to add a prefix to avoid sample_id collisions when combining multiple slides
## sample_prefix : if NULL, the chip column in the file is used automatically as the prefix
##                 (to avoid cell_id collisions when processing multiple slides
##                  together in the same script)
adapter_txt <- function(txt_path, homolog_genes = NULL, sample_prefix = NULL, add_prefix = FALSE){

    df <- fread(txt_path)
    cat("Loaded:", txt_path, "\n")
    cat("  original rows:", nrow(df), "\n")

    ## Keep only the needed columns and rename to the common schema
    ## Original columns: chip, gene, x, y, cell_id, gene_area, rx, ry, expr
    long_df <- df %>%
        transmute(
            sample_id = as.character(cell_id),
            gene      = gene,
            expr      = as.numeric(expr),
            .chip     = chip   ## kept temporarily for the prefix; dropped at the end
        ) %>%
        filter(expr > 0)   ## as with the h5ad adapter, explicitly exclude zero-expression rows just in case

    if(!is.null(homolog_genes)){
        long_df <- long_df %>% filter(gene %in% homolog_genes)
        cat("  filtered to homolog genes rows:", nrow(long_df), "\n")
    }

    ## Add a prefix to sample_id (uses the chip column if none is specified)
    if(add_prefix == TRUE){
        prefix_to_use <- if(!is.null(sample_prefix)) sample_prefix else unique(long_df$.chip)
        if(length(prefix_to_use) > 1){
            stop("Multiple chip values found in one file; specify sample_prefix explicitly or split the file per chip.")
        }
        long_df <- long_df %>% mutate(sample_id = str_c(prefix_to_use, "_", sample_id))
    }

    ## select the required columns
    long_df <- long_df %>% select(sample_id, gene, expr)

    cat("  long format rows:", nrow(long_df), "\n")
    return(long_df)
}
## NOTE: When combining multiple slides into one, set add_prefix=TRUE
## to avoid sample_id/cell_id collisions.

###############################################
## Step B: Join with the homolog table (assign human gene names)
###############################################
## long_df: table loaded/formatted in Step A
## homolog_table: table for conversion to human gene names
add_human_gene <- function(long_df, homolog_table){
    long_df <- long_df %>%
        left_join(homolog_table %>% select(gene, human_gene), by = "gene")
    return(long_df)
}


###############################################
## Step C: Compute expression specificity (ExprSpecificity)
###############################################
## long_df: table produced in Step B, with expr and human_gene columns
calc_specificity <- function(long_df){
    long_df <- long_df %>% filter(!is.na(expr), expr > 0) %>% ## just in case: exclude NA or expr<=0 rows
        group_by(human_gene) %>%
        mutate(GeneExprSum = sum(expr, na.rm = TRUE)) %>%
        ungroup() %>%
        mutate(ExprSpecificity = expr * 10^6 / GeneExprSum)
    return(long_df)
}

###############################################
## Step D: Extract the top-N genes for each sample_id (cap only)
###############################################
## spec_df: specificity table computed by calc_specificity
## df: data for a single sample_id (has an ExprSpecificity column)
## Num_cap: upper limit on the number of genes to extract (may exceed Num_cap slightly
##          in the presence of ties. If a sample_id has fewer than Num_cap genes,
##          all of them are kept as-is)
## data.table version (recommended: fast)
myTopN_cap_dt <- function(df, Num_cap){
    if(nrow(df) > Num_cap){
        Therhold_Exp_Level <- sort(df$ExprSpecificity, decreasing = TRUE)[Num_cap]
        df <- df[ExprSpecificity >= Therhold_Exp_Level]
    }
    return(df)
}
extract_topN_cap_dt <- function(spec_df, Num_cap){
    spec_dt <- as.data.table(spec_df)
    result <- spec_dt[, myTopN_cap_dt(.SD, Num_cap), by = sample_id]
    return(result)
}


## group_split version (kept for reference; the data.table version is recommended for large datasets)
myTopN_cap <- function(df, Num_cap){
    if(nrow(df) > Num_cap){
        Therhold_Exp_Level <- sort(df$ExprSpecificity, decreasing = TRUE)[Num_cap]
        df <- df %>% filter(ExprSpecificity >= Therhold_Exp_Level)
    }
    return(df)
}
extract_topN_cap <- function(spec_df, Num_cap){
    spec_df <- spec_df %>%
        group_split(sample_id) %>%
        map_dfr(myTopN_cap, Num_cap)
    return(spec_df)
}

###############################################
## Step E helper: check for tie-driven excess counts
###############################################

## summary_df: output of summarize_gene_count() (sample_id, N_genes)
## Num_cap: the specified upper limit on gene count
## warn_threshold: issue a warning if the fraction of bins/cells exceeding Num_cap is above this (default 5%)
check_tie_excess <- function(summary_df, Num_cap, warn_threshold = 0.05){

    n_total    <- nrow(summary_df)
    n_excess   <- summary_df %>% filter(N_genes > Num_cap) %>% nrow()
    pct_excess <- n_excess / n_total
    max_excess <- summary_df %>% filter(N_genes > Num_cap) %>% pull(N_genes) %>% max(0)

    cat("=== Tie excess check (Num_cap =", Num_cap, ") ===\n")
    cat("Total sample_id:", n_total, "\n")
    cat("Exceeding Num_cap due to ties:", n_excess,
        sprintf("(%.2f%%)", pct_excess * 100), "\n")
    if(n_excess > 0){
        cat("Max N_genes observed:", max_excess,
            "(", max_excess - Num_cap, "over the limit )\n")
    }

    if(pct_excess > warn_threshold){
        warning(sprintf(
            "%.1f%% of sample_id exceed the requested Num_cap (%d) due to tied ExprSpecificity values. Consider reviewing the threshold logic if this is unexpectedly high.",
            pct_excess * 100, Num_cap
        ))
    }

    invisible(list(n_total = n_total, n_excess = n_excess, pct_excess = pct_excess, max_excess = max_excess))
}

###############################################
## Step E: Export in MAGMA format + gene count summary
###############################################
## Just writes out the MAGMA-format file
export_magma_genelist <- function(top_df, output_path){
    top_df %>%
        select(sample_id, human_gene) %>%
        write.table(output_path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
    return(invisible(NULL))
}

## For each sample_id, tally the number of genes actually obtained and write it to file.
## If you want to check for tie-driven excess counts, call check_tie_excess(summary_df, Num_cap) separately.
#summarize_gene_count <- function(top_df, Num_cap, output_path = NULL, warn_threshold = 0.05){
summarize_gene_count <- function(top_df, output_path = NULL){
    summary_df <- top_df %>%
        count(sample_id, name = "N_genes")

#    check_tie_excess(summary_df, Num_cap, warn_threshold)
    if(!is.null(output_path)){
        summary_df %>%
            write.table(output_path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
    }
    return(summary_df)
}

###############################################
## Utility: optionally filter by a lower bound (floor)
###############################################
## top_df    : output of extract_topN_cap() (all sample_id, cap already applied)
## Num_floor : sample_id with fewer genes than this are excluded
filter_by_floor <- function(top_df, Num_floor){
    top_df <- top_df %>%
        group_by(sample_id) %>%
        filter(n() >= Num_floor) %>%
        ungroup()
    return(top_df)
}