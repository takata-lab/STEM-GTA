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
#[1] 194109     71
"agree_ensID" %in% colnames(HS_convert_MT)
#[1] TRUE

##The human Loc for MAGMA
Loc  <-  fread("./data/NCBI37.3.gene.loc", header= F)
colnames(Loc) <- c("EntrezID", "CHR", "ST", "EN", "STRAND", "genesymbol")
dim(Loc)
#[1] 19427     6

##Made in the shell
#Compara file (Ensembl) of the target non-human species and human
compara <- fread(paste0("./data/Compara.", RELEASE, ".protein_default.orthologs.human-", Specie1, ".tsv"))
dim(compara)
#[1] 18406    15

##Gene2EnsID (NCBI) of the target non-human species
g2e <- fread(paste0("./data/", DATE, "_gene2ensembl_", TAX2, "_subset.tsv"))
dim(g2e)
#[1] 13514     7

##GeneInfo (NCBI) of the target non-human species
GeneInfo <- fread(paste0("./data/", DATE, "_gene_info_", TAX2, "_subset.tsv"))
dim(GeneInfo)
#[1] 40657    16

##GTF (Ensembl) of the target non-human species
gtf <- fread(paste0("./data/", Specie2, "_", RELEASE2, ".gtf.tsv"))
dim(gtf)
#[1] 38550     7


##RNA-Seq data of the target non-human species
GS  <- fread("./data/macaq_test_geneSymbol.txt")
ENZ <- fread("./data/macaq_test_Entrez.txt")
ENS <- fread("./data/macaq_test_Ensembl.txt")
c(dim(ENZ), dim(ENS ), dim(GS))
#[1]  9758     3  6821     3 10000     3

head(ENZ, n= 2)
#   sample_id Other_GeneID  expr
#1:  sample_4    102118031  0.27
#2:  sample_4    102139077  0.34

head(ENS, n= 2)
#   sample_id Other_Ensembl_gene_identifier  expr
#1:  sample_4            ENSMFAG00000003292  0.27
#2:  sample_4            ENSMFAG00000002681  0.34

head(GS,  n= 2)
#   sample_id   gene  expr
#1:  sample_4   AATK  0.27
#2:  sample_4  ABCA7  0.34



###############################################
## 2. Make the Loc for MAGMA (Entrez ID -> Ensembl ID)
###############################################
## Once per human genome version and Loc file
LocwithEns <- LocEntrezConvertEnsID(loc= Loc, MasterTable = HS_convert_MT, byLoc= "EntrezID", byMasterTable= "NCBI_entrezID")
dim(LocwithEns)
#[1] 19150     6
head(LocwithEns, n= 2)
#       agree_ensID    CHR     ST     EN STRAND genesymbol
#1: ENSG00000186092      1  69091  70008      +      OR4F5
#2: ENSG00000284733      1 367659 368597      +     OR4F29
##Write out the Loc file
write.table(LocwithEns , file= "NCBI37.3.gene.EnsID.loc", sep= "\t", quote=F, row.names= F, col.names= F)


###############################################
## 3. Make the conversion table to Ensembl IDs for the species you want to handle
###############################################
MF_convert_MT <- MakingConvertIDMasterTable(G2E= g2e, geneInfo= GeneInfo, GTF= gtf)


##Tally of the state of the ID correspondences
MF_convert_MT$MasterTable %>% mutate(EnsID_per_GeneID= EnsID_per_GeneID > 1, GeneID_per_EnsID = GeneID_per_EnsID > 1 ) %>%
    count(EnsID_per_GeneID, GeneID_per_EnsID, SymbolAmbiguous, EnsIDinGTF, GeneNamesAmbiguous) %>% print(n=Inf, width= Inf)
#	EnsID_per_GeneID	GeneID_per_EnsID	SymbolAmbiguous	EnsIDinGTF	GeneNamesAmbiguous	n	
#	NA	NA	DupSymbol	no_EnsID	AmbiguousGeneNames	442	#drops out naturally, but delete
#	NA	NA	DupSymbol	no_EnsID	UniqueGeneNames	2	#drops out naturally, but delete
#	NA	NA	UniqueSymbol	no_EnsID	AmbiguousGeneNames	140	#drops out naturally, but delete
#	NA	NA	UniqueSymbol	no_EnsID	UniqueGeneNames	29894	#drops out naturally, but delete
#							
#	FALSE	FALSE	UniqueSymbol	NotinGTF	AmbiguousGeneNames	11	#delete if it does not exist in the GTF
#	FALSE	FALSE	UniqueSymbol	NotinGTF	UniqueGeneNames	1621	#delete if it does not exist in the GTF
#	FALSE	TRUE	UniqueSymbol	NotinGTF	UniqueGeneNames	2	#delete if it does not exist in the GTF
#	TRUE	FALSE	UniqueSymbol	NotinGTF	UniqueGeneNames	18	#delete if it does not exist in the GTF
#							
#	TRUE	FALSE	UniqueSymbol	no_GTFgenename	UniqueGeneNames	5	#delete if one Entrez corresponds to several EnsIDs
#	TRUE	FALSE	UniqueSymbol	no_GeneNameMatch	UniqueGeneNames	1	#delete if one Entrez corresponds to several EnsIDs
#	TRUE	FALSE	UniqueSymbol	GeneNameMatch	UniqueGeneNames	22	#delete if one Entrez corresponds to several EnsIDs
#							
#	FALSE	TRUE	UniqueSymbol	GeneNameMatch	UniqueGeneNames	50	 #delete if one EnsID corresponds to several Entrez IDs
#	FALSE	TRUE	UniqueSymbol	no_GTFgenename	AmbiguousGeneNames	3	 #delete if one EnsID corresponds to several Entrez IDs
#	FALSE	TRUE	UniqueSymbol	no_GTFgenename	UniqueGeneNames	13	 #delete if one EnsID corresponds to several Entrez IDs
#	FALSE	TRUE	UniqueSymbol	no_GeneNameMatch	UniqueGeneNames	50	 #delete if one EnsID corresponds to several Entrez IDs
#							
#	FALSE	FALSE	UniqueSymbol	GeneNameMatch	AmbiguousGeneNames	21	#not used for GeneName; usable for Entrez
#	FALSE	FALSE	UniqueSymbol	no_GTFgenename	AmbiguousGeneNames	7	#not used for GeneName; usable for Entrez
#	FALSE	FALSE	UniqueSymbol	no_GeneNameMatch	AmbiguousGeneNames	4	#not used for GeneName; usable for Entrez
#							
#	FALSE	FALSE	UniqueSymbol	GeneNameMatch	UniqueGeneNames	10257	#use
#	FALSE	FALSE	UniqueSymbol	no_GTFgenename	UniqueGeneNames	1014	#use
#	FALSE	FALSE	UniqueSymbol	no_GeneNameMatch	UniqueGeneNames	206	#usable, selectable


##to_check is for checking entries whose ID is uniquely determined but cannot be supported by the GeneSymbol/Synonym with the gene name in the Ensembl GTF
MF_convert_MT %>% names
#[1] "MasterTable" "to_check" 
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

#  homology_type      HS_EnsID_per_homology_EnsID homology_EnsID_per_HS_EnsID     n
#1 ortholog_many2many TRUE                        TRUE                         1325
#2 ortholog_one2many  FALSE                       TRUE                          790
#3 ortholog_one2many  TRUE                        FALSE                         460
#4 ortholog_one2one   FALSE                       FALSE                       15831

compara_flt <- SpeciesToHuman_OneToManyAndOneToOne(compara)
#Input rows 18406, after distinct 18406, homology_gene_stable_id unique: 16621 rows
compara_flt %>% select(gene_stable_id, homology_gene_stable_id, homology_type) %>% distinct %>%  
			group_by(homology_gene_stable_id) %>% mutate(HS_EnsID_per_homology_EnsID= n() > 1)  %>% ungroup %>%
			group_by(gene_stable_id)          %>% mutate(homology_EnsID_per_HS_EnsID= n() > 1) %>% ungroup %>% 
			count(homology_type, HS_EnsID_per_homology_EnsID, homology_EnsID_per_HS_EnsID)
# A tibble: 2 × 4
#  homology_type     HS_EnsID_per_homology_EnsID homology_EnsID_per_HS_EnsID    n
#1 ortholog_one2many FALSE                       TRUE                         790
#2 ortholog_one2one  FALSE                       FALSE                      15831		

##Write out the Compara with the direction arranged
write.table(compara_flt, file= paste0("Compara.", RELEASE, ".protein_default.orthologs.human-", Specie1, ".OneToManyAndOneToOne.txt"), sep="\t", quote= F, row.names= F, col.names= T)
##How much of the Loc does compara_flt cover
myVennNums(compara_flt$gene_stable_id, LocwithEns$agree_ensID, names = c("ComparaEnsID", "LocEnsID"))
#ComparaEnsID     LocEnsID        uniqA        uniqB       A_only       B_only      overlap        union 
#       16621        19150        16175        19150          294         3269        15881        19444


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
#[1] 10000     3  5982    15
c(dim(ENZ), dim(ENZwithCompara$data))
#[1] 9758    3 5938   15
c(dim(ENS), dim(ENSwithCompara$data))
#[1] 6821    3 5960   11


###############################################
## 6. Fit to the Ensembl IDs of the Loc (MergeLoc)
###############################################
##Check the number of samples
ENZ$sample_id %>% unique %>% length
ENS$sample_id %>% unique %>% length
 GS$sample_id %>% unique %>% length
#[1] 21
#[1] 21
#[1] 21

##Adding TPM or log values changes their meaning. If you add them, use raw counts.
##GeneSymbol
GSconverted <- MergeLoc(res= GSwithCompara, Loc_ENS= LocwithEns, sampleID_col= "sample_id", Expr_col= "expr", 
						filter_by_ThisInput= FALSE, all_mapped_genes_fileName= "macaq_test_geneSymbolconverted.txt", many_to_one= "one2manyinMyGenes")
dim(GSconverted$data)
#[1] 402150     21
system("head -3 macaq_test_geneSymbolconverted.txt; wc -l macaq_test_geneSymbolconverted.txt")
#sample_13	ENSG00000001497
#sample_6	ENSG00000001626
#sample_4	ENSG00000002330
#5980 macaq_test_geneSymbolconverted.txt

##EntrezID
ENZconverted <- MergeLoc(res = ENZwithCompara, Loc_ENS = LocwithEns, sampleID_col = "sample_id",
                      Expr_col = "expr", filter_by_ThisInput = FALSE,
                      all_mapped_genes_fileName = "macaq_test_Entrezconverted.txt", many_to_one = "one2manyinMyGenes")
dim(ENZconverted$data)     # about 19150 (number of rows of the Loc) x number of samples
#[1] 402150     21
system("head -3 macaq_test_Entrezconverted.txt; wc -l macaq_test_Entrezconverted.txt")
#sample_13	ENSG00000001497
#sample_6	ENSG00000001626
#sample_4	ENSG00000002330
#5936 macaq_test_Entrezconverted.txt


###############################################
## 6.2 Checking the behavior of the MergeLoc options (optional)
###############################################
## Check the difference between many_to_one and gene_pool. If you only want to run the example, you can skip this
ENZconverted <- MergeLoc(res = ENZwithCompara, Loc_ENS = LocwithEns, sampleID_col = "sample_id",
                      Expr_col = "expr", filter_by_ThisInput = FALSE,
                      all_mapped_genes_fileName = "macaq_test_Entrezconverted.txt", many_to_one = "drop")
dim(ENZconverted$data)     # about 19150 (number of rows of the Loc) x number of samples
#[1] 402150     21
system("head -3 macaq_test_Entrezconverted.txt; wc -l macaq_test_Entrezconverted.txt")
#sample_13	ENSG00000001497
#sample_6	ENSG00000001626
#sample_4	ENSG00000002330
#5892 macaq_test_Entrezconverted.txt

ENZconverted <- MergeLoc(res = ENZwithCompara, Loc_ENS = LocwithEns, sampleID_col = "sample_id",
                      Expr_col = "expr", filter_by_ThisInput = FALSE,
                      all_mapped_genes_fileName = "macaq_test_Entrezconverted.txt", many_to_one = "sum")
dim(ENZconverted$data)     # about 19150 (number of rows of the Loc) x number of samples
#[1] 402150     10
system("head -3 macaq_test_Entrezconverted.txt; wc -l macaq_test_Entrezconverted.txt")
#sample_13	ENSG00000001497
#sample_6	ENSG00000001626
#sample_4	ENSG00000002330

ENZconverted_df <- ENZconverted$data %>% filter(!is.na(.data[["expr"]]))
ENZconverted_df %>% dim
#[1] 5936   10

ENZconverted <- MergeLoc(res = ENZwithCompara, Loc_ENS = LocwithEns, sampleID_col = "sample_id",
                      Expr_col = "expr", filter_by_ThisInput = FALSE,
                      all_mapped_genes_fileName = "macaq_test_Entrezconverted.txt", many_to_one = "asif")
dim(ENZconverted$data)     # about 19150 (number of rows of the Loc) x number of samples
#[1] 402150     21
system("head -3 macaq_test_Entrezconverted.txt; wc -l macaq_test_Entrezconverted.txt")
#sample_13	ENSG00000001497
#sample_6	ENSG00000001626
#sample_4	ENSG00000002330
#5936 macaq_test_Entrezconverted.txt

ENZconverted_df <- ENZconverted$data %>% filter(!is.na(.data[["expr"]]))
ENZconverted_df %>% dim
#[1] 5936   21

##GenePool
MyGenePool <- MF_convert_MT$MasterTable %>% select(Ensembl_gene_identifier) %>% distinct %>% slice(1:5000) %>% pull(Ensembl_gene_identifier)

ENZconverted <- MergeLoc(res = ENZwithCompara, Loc_ENS = LocwithEns, sampleID_col = "sample_id",
                      Expr_col = "expr", filter_by_ThisInput = FALSE, gene_pool= MyGenePool,
                      all_mapped_genes_fileName = "macaq_test_Entrezconverted.txt", many_to_one = "sum")
                      

dim(ENZconverted$data)     # about 19150 (number of rows of the Loc) x number of samples
#[1] 402150     10
system("head -3 macaq_test_Entrezconverted.txt; wc -l macaq_test_Entrezconverted.txt")
#sample_4	ENSG00000002330
#sample_51	ENSG00000002330
#sample_10	ENSG00000002919
#3061 macaq_test_Entrezconverted.txt
ENZconverted_df <- ENZconverted$data %>% filter(!is.na(.data[["expr"]]))
ENZconverted_df %>% dim
#[1] 3061   10

ENZconverted <- MergeLoc(res = ENZwithCompara, Loc_ENS = LocwithEns, sampleID_col = "sample_id",
                      Expr_col = "expr", filter_by_ThisInput = FALSE, gene_pool= MyGenePool,
                      all_mapped_genes_fileName = "macaq_test_Entrezconverted.txt", many_to_one = "asif")
dim(ENZconverted$data)     # about 19150 (number of rows of the Loc) x number of samples
#[1] 402150     21
system("head -3 macaq_test_Entrezconverted.txt; wc -l macaq_test_Entrezconverted.txt")
#sample_4	ENSG00000002330
#sample_51	ENSG00000002330
#sample_10	ENSG00000002919
#3061 macaq_test_Entrezconverted.txt

ENZconverted_df <- ENZconverted$data %>% filter(!is.na(.data[["expr"]]))
ENZconverted_df %>% dim
#[1] 3061   21


###filter_by_ThisInput = FALSE expands to all genes of the Loc x all samples (this time 19150 x 21).
###If you only need the output file, TRUE is enough. Use FALSE only when you want to confirm, including NA, that the gene set is the same across all samples.
##Verification
system.time(a <- MergeLoc(res = ENZwithCompara, Loc_ENS = LocwithEns, sampleID_col = "sample_id",
              gene_pool = MyGenePool, filter_by_ThisInput = FALSE, many_to_one = "asif"))
#   user  system elapsed 
#  0.231   0.029   0.260
system.time(b <- MergeLoc(res = ENZwithCompara, Loc_ENS = LocwithEns, sampleID_col = "sample_id",
              gene_pool = MyGenePool, filter_by_ThisInput = TRUE,  many_to_one = "asif"))
#   user  system elapsed 
#  0.069   0.004   0.073 

a$data %>% filter(!is.na(expr)) %>% nrow   # 3061
nrow(b$data)                               # 3061
a$summary; b$summary                       
identical(a$summary, b$summary)
#[1] TRUE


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
#exceed the specified N slightly (example: for the macaque data, up to 206 genes for N=205).
#Also, for bins/cells with fewer than N expressed genes, only the detected genes are output.
