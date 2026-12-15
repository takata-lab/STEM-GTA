# Functions for converting IDs of a non-human species to human Ensembl IDs via Ensembl Compara orthologs,
# and for linking the converted data to the MAGMA gene location (Loc) file.
# See FUNCTIONS.md for the description of each function.

library(stringr)
library(tidyverse)
library(data.table)

#' Convert the gene IDs of a Loc file from Entrez IDs to Ensembl IDs
#'
#' Replaces the ID column of the MAGMA gene location file with human Ensembl IDs, using the human Entrez-Ensembl
#' conversion table. Genes whose Ensembl ID cannot be determined one-to-one are removed.
#'
#' @param loc Loc table (columns `CHR`, `ST`, `EN`, `STRAND`, `genesymbol` and the ID column `byLoc`).
#' @param MasterTable Human conversion table (columns `agree_ensID`, `agree_ensID_dup_geneID` and `byMasterTable`).
#' @param byLoc Name of the ID column in `loc`.
#' @param byMasterTable Name of the column in `MasterTable` that is matched to `byLoc`.
#' @return A table with the columns `agree_ensID`, `CHR`, `ST`, `EN`, `STRAND`, `genesymbol`.
LocEntrezConvertEnsID <- function(loc,
                                  MasterTable,
                                  byLoc         = "EntrezID",
                                  byMasterTable = "NCBI_entrezID") {
    # Stop if the IDs of the Loc file contain NA or duplicates
    if (anyNA(loc[[byLoc]]) || anyDuplicated(loc[[byLoc]]) > 0) {
        stop("The IDs of the Loc file contain missing values or duplicates")}

    # Stop if a required column is missing
	if (!"agree_ensID" %in% colnames(MasterTable)) stop("agree_ensID is not in MasterTable")
	if (!byLoc         %in% colnames(loc))         stop(str_c(byLoc,         " is not in loc"))
	if (!byMasterTable %in% colnames(MasterTable)) stop(str_c(byMasterTable, " is not in MasterTable"))

    # Keep entries whose key is not missing and whose Ensembl ID corresponds to exactly one GeneID
    MT <- MasterTable %>%
        filter(!is.na(.data[[byMasterTable]]),
			   !is.na(agree_ensID),
			   agree_ensID_dup_geneID == 1) %>%
        select(all_of(byMasterTable), agree_ensID)

    # Align the types of the join keys (Entrez IDs may be integer or character)
    MT  <- MT  %>% mutate(across(all_of(byMasterTable), as.character))
    loc <- loc %>% mutate(.key = as.character(.data[[byLoc]]))

    locMer <- loc %>%
        left_join(MT, by = c(".key" = byMasterTable), relationship = "many-to-one") %>%
		filter(!is.na(agree_ensID)) %>%
        select(agree_ensID, CHR, ST, EN, STRAND, genesymbol)

    # Warn if the same Ensembl ID is attached to several Loc rows (rows would multiply in the join in MergeLoc)
    if (anyDuplicated(locMer$agree_ensID) > 0) {
        warning("agree_ensID contains duplicates after processing: ", sum(duplicated(locMer$agree_ensID)), " rows")}

    return(locMer)
}

#' Filter Compara by thresholds
#'
#' Keeps the pairs whose `is_high_confidence` and `homology_identity` are at or above the thresholds, and adds
#' `homology_per_gene_stable_id` (the number of rows per human gene after filtering). Called inside the `convert_*`
#' functions.
#'
#' @param Compara_flt Output of `SpeciesToHuman_OneToManyAndOneToOne()`.
#' @param HighConfidence Minimum `is_high_confidence`.
#' @param HomologyIdentity Minimum `homology_identity`.
#' @return The filtered table. The attribute `all_homology_ids` holds all `homology_gene_stable_id` values before filtering.
prepare_compara <- function(Compara_flt,
                            HighConfidence = 1,
                            HomologyIdentity = 0)
{
    out <- Compara_flt %>%
        filter(is_high_confidence >= HighConfidence, homology_identity >= HomologyIdentity) %>%
        group_by(gene_stable_id) %>%
        mutate(homology_per_gene_stable_id = n()) %>%
        ungroup()
    attr(out, "all_homology_ids") <- unique(Compara_flt$homology_gene_stable_id)
    out
}

#' Convert gene symbols or Entrez IDs to human Ensembl IDs
#'
#' Converts the IDs in `df` to Ensembl IDs of the species with the conversion table, then attaches human Ensembl IDs
#' with Compara. For Ensembl IDs, use `convert_ensembl_to_human_ortholog()`.
#'
#' @param df Data of the species (long format, one row per sample and gene).
#' @param ID_col Name of the ID column in `df`.
#' @param by Type of ID: `"symbol"` or `"entrez"`.
#' @param Convert_MT `MasterTable` returned by `MakingConvertIDMasterTable()`.
#' @param comparaFlt Output of `SpeciesToHuman_OneToManyAndOneToOne()`.
#' @param highConfidence,homologyIdentity Thresholds passed to `prepare_compara()`.
#' @param filteroutofGTF If `TRUE`, remove Ensembl IDs that are not in the GTF (`NotinGTF`).
#' @param Match_GeneNameinGTF If `TRUE`, remove entries whose GTF gene name does not match the Symbol / Synonyms
#'   (`no_GeneNameMatch`).
#' @return A list: `data` (the converted data), `dropped` (input IDs that were dropped, with `reason`) and
#'   `compara_used` (Compara after the threshold filter; pass the same one to `MergeLoc()`).
convert_to_human_ortholog <- function(df,
                                      ID_col = "gene",
                                      by = c("symbol", "entrez"),
                                      Convert_MT,
                                      comparaFlt,
                                      highConfidence = 1,
                                      homologyIdentity = 0,
                                      filteroutofGTF = TRUE,
                                      Match_GeneNameinGTF = TRUE)
{
    by <- match.arg(by)
    # Check that the ID column exists
    if (!ID_col %in% colnames(df)) stop("ID_col is not in df: ", ID_col)

    # Matching key for each type of input ID
    key_of <- function(tbl) switch(by,
        symbol  = tbl$GeneNames_up,
        entrez  = as.character(tbl$GeneID))

    df <- df %>% mutate(MyID  = as.character(.data[[ID_col]]),
                        .key  = if (by == "symbol") toupper(MyID) else MyID)

    # Narrow down the conversion table
    MT0 <- Convert_MT
    MT  <- MT0 %>% filter(EnsIDinGTF != "no_EnsID", EnsID_per_GeneID == 1,  GeneID_per_EnsID == 1, SymbolAmbiguous == "UniqueSymbol")
    if (filteroutofGTF)      MT <- MT %>% filter(EnsIDinGTF != "NotinGTF")
    if (Match_GeneNameinGTF) MT <- MT %>% filter(EnsIDinGTF != "no_GeneNameMatch")
    if (by == "symbol")      MT <- MT %>% filter(GeneNamesAmbiguous == "UniqueGeneNames")

    # One row per key
    MT <- MT %>% mutate(.key = key_of(.)) %>%
        select(.key, Ensembl_gene_identifier, GeneID, Symbol, gene_name, EnsIDinGTF) %>%
        distinct()
    # Convert the IDs
    df <- df %>% left_join(MT, by = ".key", relationship = "many-to-one")

    # Input IDs that were dropped, with the reasons
    # Gene names that are ambiguous (symbol input only)
    amb_keys   <- if (by == "symbol") MT0$GeneNames_up[MT0$GeneNamesAmbiguous == "AmbiguousGeneNames"] else character(0)
    # EnsIDinGTF is the same within a key, so take the first; the flags are TRUE if any row is TRUE
    gtf_status <- MT0 %>% mutate(.key = key_of(pick(everything()))) %>%
				          group_by(.key) %>% summarise(EnsIDinGTF  = first(EnsIDinGTF),
							 						   multi_ensid = any(EnsID_per_GeneID > 1),
                                                       multi_entrezid = any(GeneID_per_EnsID > 1), .groups = "drop")

    # Reasons for dropping (the first that applies)
    dropped_mt <- df %>% filter(is.na(Ensembl_gene_identifier)) %>%
        distinct(MyID, .key) %>%
        left_join(gtf_status, by = ".key") %>%
        mutate(reason = case_when(
			    multi_ensid     %in% TRUE 		 ~ "multiple_ensembl_ids",
                multi_entrezid  %in% TRUE 		 ~ "multiple_entrez_ids",
                .key %in% amb_keys               ~ "ambiguous_symbol",
                EnsIDinGTF == "no_EnsID"         ~ "no_ensembl_id",
                EnsIDinGTF == "NotinGTF"         ~ "not_in_GTF",
                EnsIDinGTF == "no_GeneNameMatch" ~ "gene_name_mismatch",
                is.na(EnsIDinGTF)                ~ "not_in_table",
                TRUE                             ~ "excluded_by_filter")) %>%
        select(MyID, reason) %>%
        distinct(MyID, .keep_all = TRUE)

    # Keep only the entries that received an Ensembl ID
    df <- df %>% filter(!is.na(Ensembl_gene_identifier)) %>% select(-.key)

    # Join with Compara
    # IDs of the input data
    ids <- df %>% distinct(MyID, Ensembl_gene_identifier)
    # All IDs in Compara before the threshold filter (to tell "dropped by the threshold" from "not in Compara")
    Compara_use  <- prepare_compara(Compara_flt= comparaFlt, HighConfidence= highConfidence, HomologyIdentity = homologyIdentity)
	all_ids <- attr(Compara_use, "all_homology_ids")
	if (is.null(all_ids)) stop("Pass the output of prepare_compara() as Compara_use")
	dropped_cmp <- ids %>%
    anti_join(Compara_use, by = c("Ensembl_gene_identifier" = "homology_gene_stable_id")) %>%
    mutate(reason = if_else(Ensembl_gene_identifier %in% all_ids,
                            "filtered_by_compara_threshold", "no_compara")) %>%
    select(MyID, reason)

    # Inner join with Compara
    df_mer <- df %>%
        inner_join(Compara_use, by = c("Ensembl_gene_identifier" = "homology_gene_stable_id"),
                   relationship = "many-to-one") %>%
        rename(homology_gene_stable_id = Ensembl_gene_identifier)

    list(data         = df_mer,
         dropped      = bind_rows(dropped_mt, dropped_cmp),
         compara_used  = Compara_use)
}

#' Convert Ensembl IDs to human Ensembl IDs
#'
#' Attaches human Ensembl IDs to the Ensembl IDs of a species using Compara only. Neither the NCBI table nor the GTF
#' is used, because Compara and the GTF come from the same Ensembl release.
#'
#' @param df Data of the species (long format).
#' @param ID_col Name of the Ensembl ID column in `df`. Versioned IDs (e.g. `.1`) are not supported.
#' @param comparaFlt Output of `SpeciesToHuman_OneToManyAndOneToOne()`.
#' @param highConfidence,homologyIdentity Thresholds passed to `prepare_compara()`.
#' @param warn_rate Warn if the proportion of input IDs that are not in Compara exceeds this value.
#' @return Same structure as `convert_to_human_ortholog()`: `data`, `dropped` (reasons `no_compara` and
#'   `filtered_by_compara_threshold`) and `compara_used`.
convert_ensembl_to_human_ortholog <- function(df,
                                              ID_col = "gene",
                                              comparaFlt,
                                              highConfidence = 1,
                                              homologyIdentity = 0,
                                              warn_rate = 0.5)
{
    # Check that the ID column exists
    if (!ID_col %in% colnames(df)) stop("ID_col is not in df: ", ID_col)

    df <- df %>% mutate(MyID = as.character(.data[[ID_col]]),
                        homology_gene_stable_id = MyID)   # same name as the non-human ID column in Compara

    # Versioned IDs (e.g. ENSMFAG00000003292.1) are not in Compara
    if (any(str_detect(df$MyID, "\\.[0-9]+$"), na.rm = TRUE))
        warning("There are versioned Ensembl IDs (such as .1). They do not match Compara, so please remove the version suffix first")

    # Filter by the thresholds; all_ids holds every ID in Compara before filtering
    Compara_use <- prepare_compara(Compara_flt= comparaFlt, HighConfidence= highConfidence, HomologyIdentity = homologyIdentity)
    all_ids <- attr(Compara_use, "all_homology_ids")
    if (is.null(all_ids)) stop("Pass the output of prepare_compara() as Compara_use")

    # Dropped input IDs with reasons: in Compara but filtered by a threshold, or not in Compara
    dropped <- df %>% distinct(MyID) %>%
        filter(!MyID %in% Compara_use$homology_gene_stable_id) %>%
        mutate(reason = if_else(MyID %in% all_ids, "filtered_by_compara_threshold", "no_compara"))

    # A high proportion of no_compara suggests a mismatch of the Ensembl release or the ID format
    n_ids <- n_distinct(df$MyID)
    if (n_ids > 0 && sum(dropped$reason == "no_compara") / n_ids > warn_rate)
        warning("Of the input IDs, ", round(100 * sum(dropped$reason == "no_compara") / n_ids),
                "% are not in Compara. Please check the Ensembl release and the ID format")

    # Join with Compara
    df_mer <- df %>%
        inner_join(Compara_use, by = "homology_gene_stable_id", relationship = "many-to-one")

    list(data         = df_mer,
         dropped      = dropped,
         compara_used = Compara_use)
}

#' Link converted data to the Loc file
#'
#' Joins the output of `convert_to_human_ortholog()` or `convert_ensembl_to_human_ortholog()` to the Loc file with human
#' Ensembl IDs, and handles human genes to which several genes of the species correspond.
#'
#' @param res Return value of `convert_to_human_ortholog()` or `convert_ensembl_to_human_ortholog()`.
#' @param Loc_ENS Output of `LocEntrezConvertEnsID()` (the first column is `agree_ensID`).
#' @param sampleID_col Name of the sample ID column. If `NULL`, the first column of `res$data`.
#' @param Expr_col Name of the expression column.
#' @param gene_pool Gene set of the species: a vector of Ensembl IDs, or a data frame with a `homology_gene_stable_id`
#'   or `Ensembl_gene_identifier` column. If `NULL`, all genes in `res$data`.
#' @param filter_by_ThisInput If `TRUE`, only genes present in the data. If `FALSE`, all genes of the Loc file x all
#'   samples, with `NA` where there are no data (uses a lot of memory when there are many samples).
#' @param all_mapped_genes_fileName Optional output file listing all mapped genes with non-missing expression values
#'   in each sample (sample ID and human Ensembl ID, tab-separated, without header).
#'   The file is in MAGMA-compatible format, but no expression-specificity-based gene selection is applied.
#' @param many_to_one How to handle human genes to which several genes of the species correspond:
#'   * `"one2manyinMyGenes"`: drop the gene if several genes of the pool correspond to it, keep it otherwise.
#'   * `"drop"`: drop the gene if several genes correspond to it in the whole filtered Compara.
#'   * `"sum"`: add up the expression (use raw counts; adding TPM or log values changes their meaning).
#'   * `"asif"`: keep all rows as they are.
#' @return A list: `data` (joined to the Loc file), `dropped` (input IDs that were dropped, with `reason`) and
#'   `summary` (number of input IDs per reason, plus `kept`, `total_input` and `kept_human_genes`).
MergeLoc <- function(res,
                     Loc_ENS,
                     sampleID_col = NULL,
                     Expr_col = "expr",
                     gene_pool = NULL,
                     filter_by_ThisInput = TRUE,
                     all_mapped_genes_fileName = NA,
                     many_to_one = c("one2manyinMyGenes", "drop", "sum", "asif")) {

    many_to_one <- match.arg(many_to_one)

    # Take the converted data and check the column names
    df  <- res$data
    cmp <- res$compara_used
    if (is.null(sampleID_col)) sampleID_col <- colnames(df)[1]
    if (!sampleID_col %in% colnames(df)) stop("sampleID_col not found: ", sampleID_col)
    if (!Expr_col   %in% colnames(df)) stop("Expr_col not found: ", Expr_col)
    samples <- unique(df[[sampleID_col]])

    if (sampleID_col %in% c("MyID", "gene_stable_id", "homology_gene_stable_id"))
        stop("A gene ID column cannot be specified as sampleID_col: ", sampleID_col)
    if (n_distinct(df[[sampleID_col]]) > 0.5 * nrow(df))
        warning("The number of unique values of sampleID_col is close to the number of rows. Did you specify a gene ID column?")

    # Helper that records dropped IDs with a reason
    rec <- function(x, reason) x %>% distinct(MyID, homology_gene_stable_id, gene_stable_id) %>% mutate(reason = reason)

    # 1. Gene pool (all input IDs if not given)
    if (is.data.frame(gene_pool)) {
        col <- intersect(c("homology_gene_stable_id", "Ensembl_gene_identifier"), colnames(gene_pool))[1]
        if (is.na(col) | length(col) > 1) stop("The EnsID column of the gene_pool data frame is invalid")
        gene_pool <- gene_pool[[col]]
    }
    if (is.null(gene_pool)) gene_pool <- df$homology_gene_stable_id
    pool <- unique(as.character(gene_pool))

    # 2. Remove genes outside the pool
    d_pool <- rec(df %>% filter(!homology_gene_stable_id %in% pool), "not_in_pool")
    df <- df %>% filter(homology_gene_stable_id %in% pool)

    # 3. Count the genes of the species in the pool that correspond to the same human gene
    pool_count <- cmp %>% filter(homology_gene_stable_id %in% pool) %>%
        count(gene_stable_id, name = "n_in_pool")
    df <- df %>% left_join(pool_count, by = "gene_stable_id")

    # 4. Remove human genes that are not in the Loc file
    d_loc <- rec(df %>% filter(!gene_stable_id %in% Loc_ENS$agree_ensID), "not_in_Loc")
    df <- df %>% filter(gene_stable_id %in% Loc_ENS$agree_ensID)

    # 5. Handle one-to-many correspondences
    d_mode <- NULL
    # Keep the input IDs before MyID is lost in "sum"
    ids_before_mode <- df %>% distinct(MyID, gene_stable_id)
    if (many_to_one == "drop") {
        d_mode <- rec(df %>% filter(homology_per_gene_stable_id > 1), "dropped_by_compara")
        df <- df %>% filter(homology_per_gene_stable_id == 1)
    } else if (many_to_one == "one2manyinMyGenes") {
        d_mode <- rec(df %>% filter(n_in_pool > 1), "dropped_by_pool")
        df <- df %>% filter(n_in_pool <= 1)
    } else if (many_to_one == "sum") {
        df <- df %>%
            group_by(across(all_of(c(sampleID_col, "gene_stable_id")))) %>%
            summarise(homology_gene_stable_id = str_c(unique(homology_gene_stable_id), collapse = ";"),
                      n_source_genes = n(),
                      !!Expr_col := if (all(is.na(.data[[Expr_col]]))) NA_real_
                                    else sum(.data[[Expr_col]], na.rm = TRUE),
                      .groups = "drop")
    }   # "asif": keep the rows as they are

    # 6. Join with the Loc file
    if (filter_by_ThisInput) {
        loc <- Loc_ENS %>% inner_join(df, by = c("agree_ensID" = "gene_stable_id"))
    } else {
        loc <- Loc_ENS %>% tidyr::crossing(!!sampleID_col := samples) %>%
            left_join(df, by = c("agree_ensID" = "gene_stable_id", sampleID_col))
    }

    # 7. Dropped genes and summary
    dropped <- bind_rows(res$dropped, d_pool, d_mode, d_loc)

    # Input IDs that were used: those corresponding to human genes with a value after joining with the Loc file
    used_human <- loc %>% filter(!is.na(.data[[Expr_col]])) %>% distinct(agree_ensID)
    kept_ids   <- ids_before_mode %>% filter(gene_stable_id %in% used_human$agree_ensID) %>% distinct(MyID)

    summary <- bind_rows(
        dropped %>% distinct(MyID, reason) %>% count(reason),
        tibble(reason = "kept",             n = nrow(kept_ids)),
        tibble(reason = "total_input",      n = n_distinct(c(dropped$MyID, kept_ids$MyID))),
        tibble(reason = "kept_human_genes", n = nrow(used_human)))

    # 8. Per-sample gene list (only if a file name is given)
    if (!is.na(all_mapped_genes_fileName)) {
        loc %>% filter(!is.na(.data[[Expr_col]])) %>%
            select(all_of(sampleID_col), agree_ensID) %>%
            write.table(file = all_mapped_genes_fileName, sep = "\t", quote = FALSE,
                        row.names = FALSE, col.names = FALSE)
    }
    list(data = loc, dropped = dropped, summary = summary)
}
