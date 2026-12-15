#Run in this folder (same as Geneset-ConvertID-Compara-Loc_main.sh)
#Activate the environment with conda activate STEM-GTA before starting R
library(stringr)
library(tidyverse)
library(data.table)
source("./R/ComparaMasterTable_function.R")
source("./R/Input2Human_Compara_function.R")
source("./R/STEM-GTA_Making_GeneSet_4MAGMA_function.R")
#source("./R/hd5aAdaptor_function.R")   #when your data is h5ad (7.1)

#Flow of this example:
# 1. Read the files  2. Human Loc (Ensembl ID)  3. Conversion table of the non-human species  4. Tidy Compara
# 5. ID conversion (non-human species -> human Ensembl ID)  6. Link to the Loc file  7. Create the gene sets (for STEM-GTA)


###############################################
## 0. Versions, taxon id
###############################################
## Keep the values consistent with Geneset-ConvertID-Compara-Loc_main.sh
DATE <- "260929"
TAX2 <- "9541"
RELEASE <- "116"
RELEASE2 <- "6.0.116"
Specie1 <- "macaca_fascicularis"
Specie2 <- "Macaca_fascicularis"


###############################################
## 1. Read the required files
###############################################
##The human Entrez-Ensembl conversion table made manually. Used to turn the Entrez Loc into the Ensembl Loc
HS_convert_MT <- fread(paste0("./data/", DATE, "_NCBI-HGNC-GTF", RELEASE, "_ENSG_crosswalk.tsv"))
dim(HS_convert_MT)
"agree_ensID" %in% colnames(HS_convert_MT)

##The human Loc for MAGMA
Loc  <-  fread("./data/NCBI37.3.gene.loc", header= F)
colnames(Loc) <- c("EntrezID", "CHR", "ST", "EN", "STRAND", "genesymbol")
dim(Loc)

##Made in the shell
#Compara file (Ensembl) of the target non-human species and human
compara <- fread(paste0("./data/Compara.", RELEASE, ".protein_default.orthologs.human-", Specie1, ".tsv"))
dim(compara)

##Gene2EnsID (NCBI) of the target non-human species
g2e <- fread(paste0("./data/", DATE, "_gene2ensembl_", TAX2, "_subset.tsv"))
dim(g2e)

##GeneInfo (NCBI) of the target non-human species
GeneInfo <- fread(paste0("./data/", DATE, "_gene_info_", TAX2, "_subset.tsv"))
dim(GeneInfo)

##GTF (Ensembl) of the target non-human species
gtf <- fread(paste0("./data/", Specie2, "_", RELEASE2, ".gtf.tsv"))
dim(gtf)


## Synthetic expression data of the target non-human species
GS  <- fread("./data/macaq_test_geneSymbol.txt")
ENZ <- fread("./data/macaq_test_Entrez.txt")
ENS <- fread("./data/macaq_test_Ensembl.txt")
c(dim(ENZ), dim(ENS ), dim(GS))

head(ENZ, n= 2)

head(ENS, n= 2)

head(GS,  n= 2)



###############################################
## 2. Make the Loc for MAGMA (Entrez ID -> Ensembl ID)
###############################################
## Once per human genome version and Loc file
LocwithEns <- LocEntrezConvertEnsID(loc= Loc, MasterTable = HS_convert_MT, byLoc= "EntrezID", byMasterTable= "NCBI_entrezID")
dim(LocwithEns)
head(LocwithEns, n= 2)
##Write out the Loc file
write.table(LocwithEns , file= "NCBI37.3.gene.EnsID.loc", sep= "\t", quote=F, row.names= F, col.names= F)


###############################################
## 3. Make the conversion table to Ensembl IDs for the species you want to handle
###############################################
MF_convert_MT <- MakingConvertIDMasterTable(G2E= g2e, geneInfo= GeneInfo, GTF= gtf)


##Tally of the state of the ID correspondences
MF_convert_MT$MasterTable %>% mutate(EnsID_per_GeneID= EnsID_per_GeneID > 1, GeneID_per_EnsID = GeneID_per_EnsID > 1 ) %>%
    count(EnsID_per_GeneID, GeneID_per_EnsID, SymbolAmbiguous, EnsIDinGTF, GeneNamesAmbiguous) %>% print(n=Inf, width= Inf)


##to_check is for checking entries whose ID is uniquely determined but cannot be supported by the GeneSymbol/Synonym with the gene name in the Ensembl GTF
MF_convert_MT %>% names
##Write out
write.table(MF_convert_MT$MasterTable, file= paste0("gene2Entrez2ensembl_", TAX2, "_MasterTable.txt"), sep="\t", quote= F, row.names= F, col.names= T)
write.table(MF_convert_MT$to_check, file= paste0("gene2Entrez2ensembl_", TAX2, "_MasterTable_GenenotInGTF_check.txt"), sep="\t", quote= F, row.names= F, col.names= T)


###############################################
## 4. Tidy Compara (to link your own data to human Ensembl IDs)
###############################################
##Make the orthologs between human and other species one2one or many2one
compara %>% select(gene_stable_id, homology_gene_stable_id, homology_type) %>% distinct %>%
			group_by(homology_gene_stable_id) %>% mutate(HS_EnsID_per_homology_EnsID= n() > 1)  %>% ungroup %>%
			group_by(gene_stable_id)          %>% mutate(homology_EnsID_per_HS_EnsID= n() > 1) %>% ungroup %>%
			count(homology_type, HS_EnsID_per_homology_EnsID, homology_EnsID_per_HS_EnsID)


compara_flt <- SpeciesToHuman_OneToManyAndOneToOne(compara)
compara_flt %>% select(gene_stable_id, homology_gene_stable_id, homology_type) %>% distinct %>%
			group_by(homology_gene_stable_id) %>% mutate(HS_EnsID_per_homology_EnsID= n() > 1)  %>% ungroup %>%
			group_by(gene_stable_id)          %>% mutate(homology_EnsID_per_HS_EnsID= n() > 1) %>% ungroup %>%
			count(homology_type, HS_EnsID_per_homology_EnsID, homology_EnsID_per_HS_EnsID)

##Write out the Compara with the direction arranged
write.table(compara_flt, file= paste0("Compara.", RELEASE, ".protein_default.orthologs.human-", Specie1, ".OneToManyAndOneToOne.txt"), sep="\t", quote= F, row.names= F, col.names= T)
##How much of the Loc does compara_flt cover
myVennNums(compara_flt$gene_stable_id, LocwithEns$agree_ensID, names = c("ComparaEnsID", "LocEnsID"))


###############################################
## 5. Attach human Ensembl IDs to your own data
###############################################
## Use the Compara with the direction arranged
##Using the Compara with the direction arranged, attach human EnsIDs to your own data
GSwithCompara  <- convert_to_human_ortholog(df= GS, ID_col= "gene", by= "symbol", Convert_MT= MF_convert_MT$MasterTable,
                        	comparaFlt= compara_flt, highConfidence= 1, homologyIdentity= 0,
						 	filteroutofGTF= TRUE, Match_GeneNameinGTF= TRUE)

ENZwithCompara <- convert_to_human_ortholog(df= ENZ, ID_col= "Other_GeneID", by= "entrez", Convert_MT= MF_convert_MT$MasterTable,
                        	comparaFlt= compara_flt, highConfidence= 1, homologyIdentity= 0,
						 	filteroutofGTF= TRUE, Match_GeneNameinGTF= TRUE)

##For Ensembl IDs, use the separate function that does not go through the NCBI table (no filtering by the GTF either)
ENSwithCompara <- convert_ensembl_to_human_ortholog(df= ENS, ID_col= "Other_Ensembl_gene_identifier",
                        	comparaFlt= compara_flt, highConfidence= 1, homologyIdentity= 0)

c(dim(GS),  dim(GSwithCompara$data))
c(dim(ENZ), dim(ENZwithCompara$data))
c(dim(ENS), dim(ENSwithCompara$data))


###############################################
## 6. Fit to the Ensembl IDs of the Loc (MergeLoc)
###############################################
##Check the number of samples
ENZ$sample_id %>% unique %>% length
ENS$sample_id %>% unique %>% length
 GS$sample_id %>% unique %>% length

##Adding TPM or log values changes their meaning. If you add them, use raw counts.
##GeneSymbol
GSconverted <- MergeLoc(res= GSwithCompara, Loc_ENS= LocwithEns, sampleID_col= "sample_id", Expr_col= "expr",
						filter_by_ThisInput= FALSE, all_mapped_genes_fileName= "macaq_test_geneSymbolconverted.txt", many_to_one= "one2manyinMyGenes")
dim(GSconverted$data)
system("head -3 macaq_test_geneSymbolconverted.txt; wc -l macaq_test_geneSymbolconverted.txt")

##EntrezID
ENZconverted <- MergeLoc(res = ENZwithCompara, Loc_ENS = LocwithEns, sampleID_col = "sample_id",
                      Expr_col = "expr", filter_by_ThisInput = FALSE,
                      all_mapped_genes_fileName = "macaq_test_Entrezconverted.txt", many_to_one = "one2manyinMyGenes")
dim(ENZconverted$data)     # Number of Loc rows x number of samples
system("head -3 macaq_test_Entrezconverted.txt; wc -l macaq_test_Entrezconverted.txt")


###############################################
## 6.2 Checking the behavior of the MergeLoc options (optional)
###############################################
## Check the difference between many_to_one and gene_pool. If you only want to run the example, you can skip this
ENZconverted <- MergeLoc(res = ENZwithCompara, Loc_ENS = LocwithEns, sampleID_col = "sample_id",
                      Expr_col = "expr", filter_by_ThisInput = FALSE,
                      all_mapped_genes_fileName = "macaq_test_Entrezconverted.txt", many_to_one = "drop")
dim(ENZconverted$data)     # Number of Loc rows x number of samples
system("head -3 macaq_test_Entrezconverted.txt; wc -l macaq_test_Entrezconverted.txt")

ENZconverted <- MergeLoc(res = ENZwithCompara, Loc_ENS = LocwithEns, sampleID_col = "sample_id",
                      Expr_col = "expr", filter_by_ThisInput = FALSE,
                      all_mapped_genes_fileName = "macaq_test_Entrezconverted.txt", many_to_one = "sum")
dim(ENZconverted$data)     # Number of Loc rows x number of samples
system("head -3 macaq_test_Entrezconverted.txt; wc -l macaq_test_Entrezconverted.txt")

ENZconverted_df <- ENZconverted$data %>% filter(!is.na(.data[["expr"]]))
ENZconverted_df %>% dim

ENZconverted <- MergeLoc(res = ENZwithCompara, Loc_ENS = LocwithEns, sampleID_col = "sample_id",
                      Expr_col = "expr", filter_by_ThisInput = FALSE,
                      all_mapped_genes_fileName = "macaq_test_Entrezconverted.txt", many_to_one = "asif")
dim(ENZconverted$data)     # Number of Loc rows x number of samples
system("head -3 macaq_test_Entrezconverted.txt; wc -l macaq_test_Entrezconverted.txt")

ENZconverted_df <- ENZconverted$data %>% filter(!is.na(.data[["expr"]]))
ENZconverted_df %>% dim

##GenePool
MyGenePool <- MF_convert_MT$MasterTable %>% select(Ensembl_gene_identifier) %>% distinct %>% slice(1:5000) %>% pull(Ensembl_gene_identifier)

ENZconverted <- MergeLoc(res = ENZwithCompara, Loc_ENS = LocwithEns, sampleID_col = "sample_id",
                      Expr_col = "expr", filter_by_ThisInput = FALSE, gene_pool= MyGenePool,
                      all_mapped_genes_fileName = "macaq_test_Entrezconverted.txt", many_to_one = "sum")


dim(ENZconverted$data)     # Number of Loc rows x number of samples
system("head -3 macaq_test_Entrezconverted.txt; wc -l macaq_test_Entrezconverted.txt")
ENZconverted_df <- ENZconverted$data %>% filter(!is.na(.data[["expr"]]))
ENZconverted_df %>% dim

ENZconverted <- MergeLoc(res = ENZwithCompara, Loc_ENS = LocwithEns, sampleID_col = "sample_id",
                      Expr_col = "expr", filter_by_ThisInput = FALSE, gene_pool= MyGenePool,
                      all_mapped_genes_fileName = "macaq_test_Entrezconverted.txt", many_to_one = "asif")
dim(ENZconverted$data)     # Number of Loc rows x number of samples
system("head -3 macaq_test_Entrezconverted.txt; wc -l macaq_test_Entrezconverted.txt")

ENZconverted_df <- ENZconverted$data %>% filter(!is.na(.data[["expr"]]))
ENZconverted_df %>% dim


###filter_by_ThisInput = FALSE expands to all genes of the Loc x all samples.
###If you only need the output file, TRUE is enough. Use FALSE only when you want to confirm, including NA, that the gene set is the same across all samples.
##Verification
system.time(a <- MergeLoc(res = ENZwithCompara, Loc_ENS = LocwithEns, sampleID_col = "sample_id",
              gene_pool = MyGenePool, filter_by_ThisInput = FALSE, many_to_one = "asif"))
system.time(b <- MergeLoc(res = ENZwithCompara, Loc_ENS = LocwithEns, sampleID_col = "sample_id",
              gene_pool = MyGenePool, filter_by_ThisInput = TRUE,  many_to_one = "asif"))

a$data %>% filter(!is.na(expr)) %>% nrow
nrow(b$data)
a$summary; b$summary
identical(a$summary, b$summary)


###############################################
## 7. Creating the gene sets (for STEM-GTA)
###############################################
## Compute the expression specificity (ExprSpecificity), and write the top-N genes of each sample as MAGMA gene sets
## Flow: (h5ad ->) long-format table -> human Ensembl ID -> link to the Loc file -> expression specificity -> top N -> (filter by a lower bound) -> write
## Shown here with the GeneSymbol test data (GS) (the same applies to Entrez IDs and Ensembl IDs)

## 7.1 If your data is h5ad (optional)
##     Source R/hd5aAdaptor_function.R (activate the conda environment before starting R)
##     Build a long-format table (sample_id, gene, expr) with adapter_h5ad(). Use this table instead of GS from here on
##     When handling one slice at a time, sample_prefix is not needed. When combining several slices, specify add_prefix = TRUE and sample_prefix
##     value_source: "X" (default) / "layer" (specify layer_name) / "raw"
##     expr must be non-negative and must not contain NA (0 is removed as "not expressed")
#source("./R/hd5aAdaptor_function.R")
#long_df <- adapter_h5ad("./data/xxx.h5ad", sample_prefix = NULL, add_prefix = FALSE,
#                              IDcolName = "gene", value_source = "X", layer_name = NULL)

## 7.2 Convert to human Ensembl IDs and link to the Loc file
##     many_to_one: drop or one2manyinMyGenes is recommended, with filter_by_ThisInput = TRUE
##     (with asif, calc_specificity stops if duplicated (sample, gene) pairs arise)
##     all_mapped_genes_fileName is not needed
GSconverted <- MergeLoc(res= GSwithCompara, Loc_ENS= LocwithEns, sampleID_col= "sample_id", Expr_col= "expr",
                        filter_by_ThisInput= TRUE, many_to_one= "one2manyinMyGenes")
dim(GSconverted$data)

## 7.3 Compute the expression specificity (ExprSpecificity)
##     ExprSpecificity = expr / (the gene's total over all samples) x 10^6
##     The values are summed as they are (if log-transformed values are passed, the result is the share of the log values)
##     expr must be non-negative and must not contain NA. The return value of MergeLoc can be passed as it is
GSconverted_spec <- calc_specificity(long_df= GSconverted, sampleID_col= "sample_id", Expr_col = "expr")

## 7.4 Extract the top N of each sample
##     Num_cap: upper limit (ties may exceed it slightly. Samples with fewer than N genes keep only the detected genes)
##     The data.table version is recommended
GSconverted_spec_top_full_dt <- extract_topN_cap_dt(GSconverted_spec, Num_cap = 100)

## 7.5 Filter by a lower bound on the number of genes (optional)
GSconverted_spec_top_flt_dt <- filter_by_floor(GSconverted_spec_top_full_dt, Num_floor= 90)

## 7.6 Write in the MAGMA format + tally the number of genes
export_magma_genelist(GSconverted_spec_top_flt_dt, "GS_magmaGenelist.txt")
GS_summary <- summarize_gene_count(GSconverted_spec_top_flt_dt, output_path = "GS_geneCountSummary.txt")

## 7.7 Check for excess over the cap caused by ties
check_tie_excess(GS_summary, Num_cap = 100)

#The top-N extraction takes genes whose ExprSpecificity is greater than or equal to the threshold (>=), so ties may
#exceed the specified N slightly.
#Also, for bins/cells with fewer than N expressed genes, only the detected genes are output.
