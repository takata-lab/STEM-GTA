# Helper functions for tidying Ensembl Compara and for building the gene name - Entrez ID - Ensembl ID
# conversion table of a species. See FUNCTIONS.md for the description of each function.

library(stringr)
library(tidyverse)
library(data.table)

#' Count the overlap of two vectors
#'
#' @param A,B Vectors to compare.
#' @param names Names given to the first two elements (the lengths of `A` and `B`).
#' @return A named numeric vector: the lengths, the numbers of unique values (`uniqA`, `uniqB`), the values only in
#'   one vector (`A_only`, `B_only`), `overlap` and `union`. `NA` is counted as one value.
myVennNums <- function(A, B, names = c("A", "B")) {
    uniA <- unique(A)
    uniB <- unique(B)

    stats <- c(
        length(A),
        length(B),
        uniqA = length(uniA),
        uniqB = length(uniB),
        A_only = length(setdiff(uniA, uniB)),
        B_only = length(setdiff(uniB, uniA)),
        overlap = length(intersect(uniA, uniB)),
        union = length(union(uniA, uniB)))
    names(stats)[1:2] <- names
    return(stats)}

#' Count the overlap of three vectors
#'
#' @param A,B,C Vectors to compare.
#' @param names Names given to the first three elements (the lengths of `A`, `B` and `C`).
#' @return A named numeric vector: the lengths, the numbers of unique values, the values only in one vector
#'   (`A_only`, `B_only`, `C_only`), in exactly two (`AB_only`, `AC_only`, `BC_only`), in all three (`overlap`) and
#'   in any (`union`). `NA` is counted as one value.
my3VennNums <- function(A, B, C, names = c("A", "B", "C")) {
    uniA <- unique(A)
    uniB <- unique(B)
    uniC <- unique(C)

    stats <- c(
        length(A),
        length(B),
        length(C),
        uniqA = length(uniA),
        uniqB = length(uniB),
        uniqC = length(uniC),
        A_only = length(setdiff(setdiff(uniA, uniB), uniC)),
        B_only = length(setdiff(setdiff(uniB, uniA), uniC)),
        C_only = length(setdiff(setdiff(uniC, uniA), uniB)),
        AB_only = length(setdiff(intersect(uniA, uniB), uniC)),
        AC_only = length(setdiff(intersect(uniA, uniC), uniB)),
        BC_only = length(setdiff(intersect(uniB, uniC), uniA)),
        overlap = length(Reduce(intersect, list(uniA, uniB, uniC))),
        union = length(Reduce(union, list(uniA, uniB, uniC))))

    names(stats)[1:3] <- names
    return(stats)}

#' Tidy Compara so that each non-human gene appears once
#'
#' Keeps the rows of a human-first Compara table in which the non-human gene (`homology_gene_stable_id`) appears
#' exactly once. many2many pairs and pairs in which one non-human gene corresponds to several human genes are
#' removed. No thresholds are applied here.
#'
#' @param Compara Compara table with the human gene in `gene_stable_id` and the non-human gene in
#'   `homology_gene_stable_id` (columns `gene_stable_id`, `identity`, `homology_type`, `homology_gene_stable_id`,
#'   `homology_identity`, `is_high_confidence`).
#' @return A table with the six columns above, in which `homology_gene_stable_id` is unique.
SpeciesToHuman_OneToManyAndOneToOne <- function(Compara){
    org_RowNum <- Compara %>% nrow

    # Keep only the required columns and remove duplicated rows
    Compara <- Compara %>% select(gene_stable_id, identity, homology_type, homology_gene_stable_id, homology_identity, is_high_confidence) %>% distinct

    # Keep the rows whose non-human gene appears only once
    Compara_flt <- Compara %>% group_by(homology_gene_stable_id) %>% filter(n() ==1) %>% ungroup

    message(sprintf("Input rows: %d, after distinct: %d, with homology_gene_stable_id unique: %d rows ", org_RowNum, nrow(Compara), nrow(Compara_flt)))

    return(Compara_flt)
}

#' Build a gene name - Entrez ID - Ensembl ID conversion table
#'
#' Cross-references NCBI gene2ensembl and gene_info with the Ensembl GTF, and records how unique each correspondence
#' is and whether it is supported by the GTF. No rows are removed here; the conversion functions filter the table.
#'
#' @param G2E NCBI gene2ensembl of the species (columns `GeneID`, `Ensembl_gene_identifier`).
#' @param geneInfo NCBI gene_info of the species (columns `GeneID`, `Symbol`, `Synonyms`,
#'   `Symbol_from_nomenclature_authority`). A `-` in `Synonyms` is treated as missing.
#' @param GTF Gene rows of the Ensembl GTF (columns `gene_stable_id`, `gene_name`; other columns are kept).
#' @details `Synonyms` is split on `|`, giving one row per gene name. Names are matched in upper case.
#'   Status columns:
#'   * `EnsID_per_GeneID`, `GeneID_per_EnsID`: number of Ensembl IDs per Entrez ID, and of Entrez IDs per Ensembl ID.
#'   * `SymbolAmbiguous`: `no_Symbol`, `DupSymbol` or `UniqueSymbol`.
#'   * `EnsIDinGTF`: `no_EnsID`, `NotinGTF`, `no_GTFgenename`, `GeneNameMatch` or `no_GeneNameMatch`
#'     (whether the GTF gene name is among the Symbol / Synonyms).
#'   * `GeneNamesAmbiguous`: `no_GeneNames`, `AmbiguousGeneNames` or `UniqueGeneNames`.
#'   `convert_to_human_ortholog()` removes entries with several Ensembl IDs per Entrez ID (or the reverse), without an
#'   Ensembl ID, or not in the GTF. `no_GeneNameMatch` entries can be kept or removed (`Match_GeneNameinGTF`), and
#'   ambiguous gene names are not used for symbol input.
#' @return A list: `MasterTable` (one row per gene name, with the columns above) and `to_check` (entries whose ID is
#'   unique but whose Symbol / Synonyms are not supported by the GTF gene name).
MakingConvertIDMasterTable <- function(G2E, geneInfo, GTF){
    orgG2E_RowNum <- nrow(G2E)
    G2E <- G2E %>% select(GeneID, Ensembl_gene_identifier) %>% distinct
    distinctG2E_RowNum <- nrow(G2E)

    G2E_flt <- G2E %>% group_by(GeneID) %>%
							mutate(EnsID_per_GeneID = n_distinct(Ensembl_gene_identifier, na.rm = TRUE)) %>% ungroup %>%
				            group_by(Ensembl_gene_identifier) %>%
							mutate(GeneID_per_EnsID = n_distinct(GeneID                 , na.rm = TRUE)) %>% ungroup

    # Flag Symbols that correspond to more than one GeneID
    geneInfo <- geneInfo %>% group_by(Symbol) %>% mutate(Symbol_Dup= n_distinct(GeneID)) %>% ungroup %>%
                mutate(SymbolAmbiguous= case_when(is.na(Symbol) == TRUE ~ "no_Symbol",
                                                Symbol_Dup > 1 		    ~ "DupSymbol",
                                                TRUE 					~ "UniqueSymbol"))

    # Join with gene2ensembl and the GTF, to check the gene names against the GTF
    geneInfo_mer <- geneInfo %>% full_join(G2E_flt, by= "GeneID")
    geneInfo_mer <- geneInfo_mer %>%  left_join(GTF %>% mutate(gene_stable_id_inGTF= gene_stable_id), by=c("Ensembl_gene_identifier" = "gene_stable_id"))

    # Check (in upper case) whether the GTF gene name is among the Symbol / Synonyms
    status_fun <- function(symbol, synonyms, gtfgenename){
        pool <- paste(symbol, replace_na(synonyms, ""), sep = "|") %>% toupper
        map2_lgl(toupper(gtfgenename), pool, ~ !is.na(.x) && .x %in% str_split(.y, "\\|")[[1]])}

    geneInfo_mer <- geneInfo_mer %>% mutate(Synonyms = na_if(Synonyms, "-")) %>%
                                   mutate(EnsIDinGTF = case_when(is.na(Ensembl_gene_identifier)          == TRUE  ~ "no_EnsID",
                                                                 is.na(gene_stable_id_inGTF)             == TRUE  ~ "NotinGTF",
                                                                 is.na(gene_name)          			     == TRUE  ~ "no_GTFgenename",
                                                                 status_fun(Symbol, Synonyms, gene_name) == TRUE  ~ "GeneNameMatch",
                                                                 status_fun(Symbol, Synonyms, gene_name) == FALSE ~ "no_GeneNameMatch",
                                                                 TRUE 					                          ~ "Error")) %>%
                        select(-gene_stable_id_inGTF)

    # Expand the gene names (Symbol and Synonyms) to one row per name
    geneInfo_mer_genenames <- geneInfo_mer %>%
                              mutate(GeneNames = ifelse(is.na(Synonyms) == TRUE, Symbol, str_c(Symbol, Synonyms, sep = "|"))) %>%
                              separate_rows(GeneNames, sep = "\\|")

    # Use upper-case names to judge the ambiguity of aliases
    geneInfo_mer_genenames <- geneInfo_mer_genenames %>%
                                mutate(GeneNames_up = toupper(GeneNames)) %>%
                                distinct

    # Count the GeneIDs that share the same (upper-case) gene name
    geneInfo_mer_genenames <- geneInfo_mer_genenames %>%
        group_by(GeneNames_up) %>%
        mutate(GeneNames_Dup = n_distinct(GeneID, na.rm = TRUE)) %>%
        ungroup %>%
        mutate(GeneNamesAmbiguous = case_when(
            is.na(GeneNames_up) ~ "no_GeneNames",
            GeneNames_Dup > 1   ~ "AmbiguousGeneNames",
            TRUE                ~ "UniqueGeneNames"))

    # Entries whose ID is unique but whose gene name is not supported by the GTF
    no_GeneNameMatch <- geneInfo_mer_genenames %>% filter(SymbolAmbiguous== "UniqueSymbol", EnsIDinGTF =="no_GeneNameMatch") %>%
        select(GeneNames, Ensembl_gene_identifier, GeneID, Symbol, Symbol_from_nomenclature_authority, gene_name,
                            EnsID_per_GeneID, GeneID_per_EnsID, SymbolAmbiguous, EnsIDinGTF, GeneNamesAmbiguous)

    list(MasterTable  =  geneInfo_mer_genenames,
         to_check     =  no_GeneNameMatch)
}
