# Reads an h5ad file into a long-format table. Only needed if your data is h5ad (requires Python with anndata).
#
# Environment setup: run `conda activate STEM-GTA` before starting R. reticulate is set to use the Python of the active
# conda environment.

Sys.setenv(RETICULATE_AUTOCONFIGURE = "0")   # Disable reticulate's automatic Python setup

if (Sys.getenv("CONDA_PREFIX") != "") {
    Sys.setenv(RETICULATE_PYTHON = file.path(Sys.getenv("CONDA_PREFIX"), "bin", "python"))
} else {
    warning("CONDA_PREFIX not set. Please run `conda activate <env_name>` before starting R, or h5ad loading may fail.")
}

library(reticulate)   # used internally by the anndata package (Python interop)
library(Matrix)       # handling sparse matrices (dgCMatrix etc.), triplet conversion via summary()
library(anndata)      # read_h5ad() - reading h5ad files

#' Convert the expression matrix of an h5ad file to a long-format table
#'
#' Takes the non-zero entries of the expression matrix (`X`, a layer, or `raw`) and returns them with one row per
#' (sample, gene). The matrix must be non-negative and must not contain `NA`. Zeros are treated as "not expressed".
#'
#' @param h5ad_path Path to the h5ad file.
#' @param sample_prefix Prefix added to `sample_id` (avoids collisions when several slides are combined).
#' @param add_prefix If `TRUE`, `sample_id` becomes `sample_prefix_sample_id`.
#' @param IDcolName Name of the gene ID column in the result (e.g. `gene`, `EntrezID`, `EnsemblID`).
#' @param value_source Where the matrix is taken from: `"X"`, `"layer"` (with `layer_name`) or `"raw"`.
#' @param layer_name Name of the layer when `value_source = "layer"`.
#' @return A tibble with the columns `sample_id`, `IDcolName` and `expr`.
adapter_h5ad <- function(
    h5ad_path,
    sample_prefix = NULL,
    add_prefix = FALSE,
    IDcolName = "gene",
    value_source = "X",
    layer_name = NULL
){
    # Read the h5ad file
    H5AD <- read_h5ad(h5ad_path)

    # Select expression matrix and corresponding gene names
    if (value_source == "X") {

        sparse_X <- H5AD$X
        gene_names <- H5AD$var_names$tolist()

    } else if (value_source == "layer") {

        if (is.null(layer_name) || length(layer_name) != 1 ||
            is.na(layer_name) || layer_name == "")
            stop("layer_name must be specified when value_source='layer'.")

        available_layers <- unlist(names(H5AD$layers))   # names() can return a list (with NULL), so flatten it

        if (!layer_name %in% available_layers)
            stop("Layer '", layer_name, "' not found. Available layers: ",
                 paste(available_layers, collapse = ", "))

        sparse_X <- H5AD$layers[[layer_name]]
        gene_names <- H5AD$var_names$tolist()

    } else if (value_source == "raw") {

        if (is.null(H5AD$raw))
            stop("H5AD$raw is not available.")

        sparse_X <- H5AD$raw$X
        gene_names <- H5AD$raw$var_names$tolist()

    } else {
        stop("Unsupported value_source: ", value_source,
             ". Use 'X', 'layer', or 'raw'.")
    }

    # Set dimnames
    rownames(sparse_X) <- H5AD$obs_names$tolist()
    colnames(sparse_X) <- gene_names

    cat("Loaded:", h5ad_path, "\n")
    cat("  value source:", value_source, "\n")
    if (value_source == "layer")
        cat("  layer name:", layer_name, "\n")
    cat("  original dim:", paste(dim(sparse_X), collapse = " x "), "\n")

    # Convert to sparse matrix if necessary
    if (!inherits(sparse_X, "sparseMatrix"))
        sparse_X <- as(sparse_X, "CsparseMatrix")

    # Stop if there are NA or negative values
    if (anyNA(sparse_X@x))
        stop("H5AD expression matrix contains NA values. Missing values are not supported.")

    if (any(sparse_X@x < 0))
        stop("H5AD expression matrix contains negative values. Only non-negative expression matrices are supported.")

    # Extract non-zero elements from sparse matrix
    triplet <- summary(sparse_X)

    long_df <- tibble(
        sample_id    = rownames(sparse_X)[triplet$i],
        !!IDcolName := colnames(sparse_X)[triplet$j],
        expr         = as.numeric(triplet$x)
    )

    # Remove zero values (just in case)
    long_df <- long_df %>% filter(expr > 0)

    # Add sample prefix if requested
    if (add_prefix) {

        if (is.null(sample_prefix) || length(sample_prefix) != 1 ||
            is.na(sample_prefix) || sample_prefix == "")
            stop("add_prefix=TRUE but sample_prefix was not specified.")

        long_df <- long_df %>%
            mutate(sample_id = str_c(sample_prefix, "_", sample_id))
    }

    cat("  long format rows:", nrow(long_df), "\n")

    return(long_df)
}
