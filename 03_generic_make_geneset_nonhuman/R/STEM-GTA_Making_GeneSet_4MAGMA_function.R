# Functions for computing expression specificity and writing the top-N genes of each sample as MAGMA gene sets.
# See FUNCTIONS.md for the description of each function.

#' Convert a MergeLoc return value to a three-column table
#'
#' @param merge_res Return value of `MergeLoc()`.
#' @param sampleID_col,Expr_col Names of the sample ID and expression columns.
#' @return A table with `sample_id`, `human_gene` and `expr`. Rows whose expression is `NA` are removed.
adapter_mergeloc <- function(merge_res, sampleID_col = "sample_id", Expr_col = "expr"){
    merge_res$data %>%
        filter(!is.na(.data[[Expr_col]])) %>%   # rows padded with NA (filter_by_ThisInput = FALSE) mean "not expressed"
        transmute(sample_id = .data[[sampleID_col]], human_gene = agree_ensID, expr = .data[[Expr_col]])
}

#' Compute expression specificity
#'
#' For each gene, computes the share of the expression in a sample relative to the gene's total over all samples,
#' per million: `ExprSpecificity = expr / GeneExprSum * 10^6`. Values are summed as they are (log-transformed values
#' give the share of the log values). Rows with zero expression are removed.
#'
#' @param long_df Either the return value of `MergeLoc()`, or a three-column table: sample, human gene, expression
#'   (columns are identified by position). The expression must be non-negative and must not contain `NA` or non-finite
#'   values, and (sample, gene) pairs must not be duplicated.
#' @param sampleID_col,Expr_col Names of the sample ID and expression columns (when `long_df` is a `MergeLoc()` return value).
#' @return A table with `sample_id`, `human_gene`, `expr`, `GeneExprSum` and `ExprSpecificity`.
calc_specificity <- function(long_df, sampleID_col= "sample_id", Expr_col = "expr"){

    # MergeLoc output: convert it to three columns
    if (!is.data.frame(long_df) && is.list(long_df) && "data" %in% names(long_df))
        long_df <- adapter_mergeloc(long_df, sampleID_col = sampleID_col, Expr_col = Expr_col)

    # Check the input (columns are identified by position)
    if (ncol(long_df) != 3)
        stop("long_df must contain exactly 3 columns.")
    if (!is.numeric(long_df[[3]]))
        stop("The third column (expression values) must be numeric.")
    if (anyNA(long_df[[2]]))
        stop("The second column (gene IDs) contains NA.")
    if (anyNA(long_df[[3]]))
        stop("The third column (expression values) contains NA.")
    if (any(!is.finite(long_df[[3]])))
        stop("The third column contains non-finite values.")
    if (any(long_df[[3]] < 0))
        stop("Negative expression values are not supported.")
    if (anyDuplicated(long_df[, 1:2]) > 0)
        stop("Duplicated (sample, gene) pairs found. Use many_to_one other than 'asif' in MergeLoc, or aggregate beforehand.")

    # Unify the column names used by the later functions
    names(long_df)[1:3] <- c("sample_id", "human_gene", "expr")

    # Remove zero expression, then compute the specificity
    long_df %>%
        filter(expr > 0) %>%
        group_by(human_gene) %>%
        mutate(GeneExprSum = sum(expr),
               ExprSpecificity = expr * 10^6 / GeneExprSum) %>%
        ungroup()
}

# Helper: top-N rows of one sample (data.table)
myTopN_cap_dt <- function(df, Num_cap){
    if(nrow(df) > Num_cap){
        Threshold_Exp_Level <- sort(df$ExprSpecificity, decreasing = TRUE)[Num_cap]
        df <- df[ExprSpecificity >= Threshold_Exp_Level]
    }
    return(df)
}
#' Extract the top-N genes of each sample
#'
#' Keeps, for each `sample_id`, the genes whose `ExprSpecificity` is greater than or equal to the N-th highest value.
#' Ties can make the result slightly larger than `Num_cap`; samples with fewer than `Num_cap` genes keep all their genes.
#' `extract_topN_cap()` is a slower `group_split` version.
#'
#' @param spec_df Output of `calc_specificity()`.
#' @param Num_cap Upper limit on the number of genes per sample (a positive integer).
#' @return A table with the columns of `spec_df` (a `data.table` for `extract_topN_cap_dt()`).
extract_topN_cap_dt <- function(spec_df, Num_cap){
    # Num_cap must be a single positive integer
    if (length(Num_cap) != 1 || is.na(Num_cap) ||
    !is.finite(Num_cap) || Num_cap < 1 || Num_cap != as.integer(Num_cap))
    stop("Num_cap must be a positive integer.")

    spec_dt <- as.data.table(spec_df)
    result <- spec_dt[, myTopN_cap_dt(.SD, Num_cap), by = sample_id]
    return(result)
}

# Helper: top-N rows of one sample (dplyr)
myTopN_cap <- function(df, Num_cap){
    if(nrow(df) > Num_cap){
        Threshold_Exp_Level <- sort(df$ExprSpecificity, decreasing = TRUE)[Num_cap]
        df <- df %>% filter(ExprSpecificity >= Threshold_Exp_Level)
    }
    return(df)
}
#' @rdname extract_topN_cap_dt
extract_topN_cap <- function(spec_df, Num_cap){
    # Num_cap must be a single positive integer
    if (length(Num_cap) != 1 || is.na(Num_cap) ||
    !is.finite(Num_cap) || Num_cap < 1 || Num_cap != as.integer(Num_cap))
    stop("Num_cap must be a positive integer.")

    spec_df <- spec_df %>%
        group_split(sample_id) %>%
        map_dfr(myTopN_cap, Num_cap)
    return(spec_df)
}

#' Check for excess over the cap caused by ties
#'
#' Prints the number and proportion of samples that exceed `Num_cap`, and warns if the proportion is above a threshold.
#'
#' @param summary_df Output of `summarize_gene_count()` (`sample_id`, `N_genes`).
#' @param Num_cap The upper limit that was specified.
#' @param warn_threshold Warn if the proportion of samples exceeding `Num_cap` is above this value.
#' @return A list with `n_total`, `n_excess`, `pct_excess` and `max_excess`, invisibly.
check_tie_excess <- function(summary_df, Num_cap, warn_threshold = 0.05){
    # summary_df must not be empty
    if (nrow(summary_df) == 0)
    stop("summary_df contains no data.")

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

#' Write the MAGMA gene sets
#'
#' Writes the sample (the name of the gene set) and the human gene as two tab-separated columns, without header.
#'
#' @param top_df Output of `extract_topN_cap_dt()` or `filter_by_floor()` (columns `sample_id` and `human_gene`).
#' @param output_path File name to write.
#' @return `NULL`, invisibly.
export_magma_genelist <- function(top_df, output_path){
    top_df %>%
        select(sample_id, human_gene) %>%
        write.table(output_path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
    return(invisible(NULL))
}

#' Tally the number of genes per sample
#'
#' @param top_df Output of `extract_topN_cap_dt()` or `filter_by_floor()`.
#' @param output_path If given, the tally is written with header, tab-separated.
#' @return A table with `sample_id` and `N_genes`.
summarize_gene_count <- function(top_df, output_path = NULL){
    summary_df <- top_df %>%
        count(sample_id, name = "N_genes")

    if(!is.null(output_path)){
        summary_df %>%
            write.table(output_path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
    }
    return(summary_df)
}

#' Remove samples with fewer genes than a lower bound
#'
#' @param top_df Output of `extract_topN_cap_dt()` (with the upper limit already applied).
#' @param Num_floor `sample_id` with fewer genes than this are removed.
#' @return `top_df` without the removed samples.
filter_by_floor <- function(top_df, Num_floor){
    top_df <- top_df %>%
        group_by(sample_id) %>%
        filter(n() >= Num_floor) %>%
        ungroup()
    return(top_df)
}
