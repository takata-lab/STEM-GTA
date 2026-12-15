library(stringr)
library(tidyverse)
library(data.table)

####Make the conversion table between EntrezID and EnsemblID for human. Includes manual steps.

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

##Versions, taxon id
#Keep the values consistent with Geneset-ConvertID-Compara-Loc_main.sh
DATE <- "260929"
TAX1 <- "9606"
RELEASE <- "116"
RELEASE1 <- "GRCh38.116"   
HGNC_DATE <- "2026-10-16"
     
###Read the required files
HS_NCBI_Ens <-  fread(paste0("./data/", DATE, "_gene2ensembl_", TAX1, "_subset.tsv"))
colnames(HS_NCBI_Ens)[1] <- "tax_id"
head(HS_NCBI_Ens, n= 2)
#   tax_id GeneID Ensembl_gene_identifier RNA_nucleotide_accession.version   Ensembl_rna_identifier protein_accession.version Ensembl_protein_identifier
#1:   9606      1         ENSG00000121410                      NM_130786.4      ENST00000263100.8               NP_570602.2          ENSP00000263100.2
#2:   9606      2         ENSG00000175899                      NM_000014.6     ENST00000318602.12               NP_000005.3          ENSP00000323929.8

HS_NCBI_geneinfo <- fread(paste0("./data/", DATE, "_gene_info_", TAX1, "_subset.tsv"))
colnames(HS_NCBI_geneinfo)[1] <- "tax_id"
head(HS_NCBI_geneinfo, n= 2)
#   tax_id GeneID Symbol LocusTag                  Synonyms                                                                dbXrefs
#1:    9606      1   A1BG        -      A1B|ABG|GAB|HYST2477 MIM:138670|HGNC:HGNC:5|Ensembl:ENSG00000121410|AllianceGenome:HGNC:5
#2:    9606      2    A2M        - A2MD|CPAMD5|FWP007|S863-7 MIM:103950|HGNC:HGNC:7|Ensembl:ENSG00000175899|AllianceGenome:HGNC:7
#   chromosome map_location            description   type_of_gene   Symbol_from_nomenclature_authority Full_name_from_nomenclature_authority
#1:         19     19q13.43 alpha-1-B glycoprotein protein-coding                               A1BG                alpha-1-B glycoprotein
#2:         12     12p13.31  alpha-2-macroglobulin protein-coding                                A2M                 alpha-2-macroglobulin
#   Nomenclature_status                                                                                  Other_designations
#1:                   O             alpha-1B-glycoprotein|HEL-S-163pA|epididymis secretory sperm binding protein Li 163pA
#2:                   O alpha-2-macroglobulin|C3 and PZP-like alpha-2-macroglobulin domain-containing protein 5|alpha-2-M
#   Modification_date Feature_type
#1:          20260910            -
#2:          20260913            -

HGNC <- fread(paste0("./data/", "hgnc_complete_set_", HGNC_DATE, ".txt"), na.strings = c("", "NA"))
head(HGNC, n= 2)
#      hgnc_id   symbol                   name         locus_group
#1:     HGNC:5     A1BG alpha-1-B glycoprotein protein-coding gene
#2: HGNC:37133 A1BG-AS1   A1BG antisense RNA 1      non-coding RNA
#                  locus_type   status location alias_symbol alias_name                 prev_symbol
#1: gene with protein product Approved 19q13.43         <NA>       <NA>                      <NA>
#2:      RNA, long non-coding Approved 19q13.43     FLJ23569       <NA> NCRNA00181|A1BGAS|A1BG-AS
#                                                                                                     prev_name                                                                                                         <char>
#1:                                                                                                         <NA>
#2: non-protein coding RNA 181|A1BG antisense RNA (non-protein coding)|A1BG antisense RNA 1 (non-protein coding)
#                              gene_group gene_group_id date_approved_reserved   date_symbol_changed date_name_changed date_modified entrez_id
#1: Immunoglobulin like domain containing           594             1989-06-30                <NA>              <NA>    2023-01-20         1
#2:                        Antisense RNAs          1987             2009-07-20          2010-11-25        2012-08-15    2013-06-27    503538
#   ensembl_gene_id            vega_id    ucsc_id      ena refseq_accession     ccds_id uniprot_ids pubmed_id      mgd_id    rgd_id   lsdb cosmic omim_id
#1: ENSG00000121410 OTTHUMG00000183507 uc002qsd.5     <NA>        NM_130786  CCDS12976      P04217   2591067 MGI:2152878 RGD:69417   <NA>   <NA>  138670
#2: ENSG00000268895 OTTHUMG00000183508 uc002qse.3 BC040926        NR_015380       <NA>        <NA>      <NA>        <NA>      <NA>   <NA>   <NA>    <NA>
#   mirbase homeodb snornabase bioparadigms_slc orphanet pseudogene.org horde_id    merops   imgt iuphar kznf_gene_catalog mamit-trnadb     cd lncrnadb
#1:    <NA>      NA       <NA>             <NA>       NA           <NA>     <NA> I43.950   <NA>   <NA>                NA           NA   <NA>     <NA>
#2:    <NA>      NA       <NA>             <NA>       NA           <NA>     <NA>    <NA>   <NA>   <NA>                NA           NA   <NA>     <NA>
#   enzyme_id intermediate_filament_db rna_central_id lncipedia gtrnadb          agr                   mane_select  gencc
#1:      <NA>                       NA           <NA>      <NA>    <NA>     HGNC:5 ENST00000263100.8|NM_130786.4   <NA>
#2:      <NA>                       NA  URS00007E4F6E  A1BG-AS1    <NA> HGNC:37133                          <NA>   <NA>

HS_Ens_GTF_gene <- fread(paste0("./data/Homo_sapiens.", RELEASE1, ".gtf.tsv"))
HS_Ens_GTF_gene %>% head(n=2)
#    gene_stable_id    chr   start     end strand gene_name gene_biotype
#1: ENSG00000284616      1 5301928 5307394      -      <NA>       lncRNA
#2: ENSG00000260972      1 5492978 5494674      +      <NA>       lncRNA

c(dim(HS_NCBI_Ens), dim(HS_NCBI_geneinfo), dim(HGNC), dim(HS_Ens_GTF_gene))
#[1]  96204      7 193838     16  45277     53  78941      7

colnames(HS_NCBI_Ens)
#[1] "tax_id"                           "GeneID"                          
#[3] "Ensembl_gene_identifier"          "RNA_nucleotide_accession.version"
#[5] "Ensembl_rna_identifier"           "protein_accession.version"       
#[7] "Ensembl_protein_identifier" 
colnames(HS_NCBI_geneinfo)
# [1] "tax_id"                              
# [2] "GeneID"                               
# [3] "Symbol"                               
# [4] "LocusTag"                             
# [5] "Synonyms"                             
# [6] "dbXrefs"                              
# [7] "chromosome"                           
# [8] "map_location"                         
# [9] "description"                          
#[10] "type_of_gene"                         
#[11] "Symbol_from_nomenclature_authority"   
#[12] "Full_name_from_nomenclature_authority"
#[13] "Nomenclature_status"                  
#[14] "Other_designations"                   
#[15] "Modification_date"                    
#[16] "Feature_type"                         
colnames(HGNC)
# [1] "hgnc_id"                  "symbol"                  
# [3] "name"                     "locus_group"             
# [5] "locus_type"               "status"                  
# [7] "location"                 "alias_symbol"            
# [9] "alias_name"               "prev_symbol"             
#[11] "prev_name"                "gene_group"              
#[13] "gene_group_id"            "date_approved_reserved"  
#[15] "date_symbol_changed"      "date_name_changed"       
#[17] "date_modified"            "entrez_id"               
#[19] "ensembl_gene_id"          "vega_id"                 
#[21] "ucsc_id"                  "ena"                     
#[23] "refseq_accession"         "ccds_id"                 
#[25] "uniprot_ids"              "pubmed_id"               
#[27] "mgd_id"                   "rgd_id"                  
#[29] "lsdb"                     "cosmic"                  
#[31] "omim_id"                  "mirbase"                 
#[33] "homeodb"                  "snornabase"              
#[35] "bioparadigms_slc"         "orphanet"                
#[37] "pseudogene.org"           "horde_id"                
#[39] "merops"                   "imgt"                    
#[41] "iuphar"                   "kznf_gene_catalog"       
#[43] "mamit-trnadb"             "cd"                      
#[45] "lncrnadb"                 "enzyme_id"               
#[47] "intermediate_filament_db" "rna_central_id"          
#[49] "lncipedia"                "gtrnadb"                 
#[51] "agr"                      "mane_select"             
#[53] "gencc"     

colnames(HS_Ens_GTF_gene)
#[1] "gene_stable_id" "chr"            "start"          "end"           
#[5] "strand"         "gene_name"      "gene_biotype"  


map_dbl(list(HS_NCBI_Ens$GeneID, HS_NCBI_geneinfo$GeneID, HGNC$hgnc_id, HS_Ens_GTF_gene$gene_stable_id), ~.x %>% duplicated %>% sum)
#[1] 57659     0     0     0

###Process into the required form
##Reduce the NCBI ENS conversion table to only GeneID and ENSID
HS_NCBI_Ens <- HS_NCBI_Ens %>% select("GeneID", "Ensembl_gene_identifier") %>% distinct
nrow(HS_NCBI_Ens) 
#[1] 38576
##Whether there are duplicated IDs or not
map_dbl(list(HS_NCBI_Ens$GeneID, HS_NCBI_geneinfo$GeneID, HGNC$hgnc_id, HS_Ens_GTF_gene$gene_stable_id), ~.x %>% duplicated %>% sum)
#[1] 31  0  0  0


##Extract only the Ensembl IDs from the dbXrefs of HS_NCBI_geneinfo
HS_NCBI_geneinfo$type_of_gene %>% table
#biological-region             ncRNA             other    protein-coding 
#           128261             22630               844             20578 
#           pseudo              rRNA             scRNA            snoRNA 
#            17516               781                 4              1201 
#            snRNA              tRNA           unknown 
#              168               658              1197 

HS_NCBI_geneinfo %>% slice(1,2) %>%                                                   
    select(GeneID, dbXrefs) %>%
    separate_rows(dbXrefs, sep = "\\|") 
#  GeneID dbXrefs               
#1      1 MIM:138670             
#2      1 HGNC:HGNC:5            
#3      1 Ensembl:ENSG00000121410
#4      1 AllianceGenome:HGNC:5  
#5      2 MIM:103950             
#6      2 HGNC:HGNC:7            
#7      2 Ensembl:ENSG00000175899
#8      2 AllianceGenome:HGNC:7  

HS_NCBI_geneinfo_ens <- HS_NCBI_geneinfo %>%
    select(GeneID, dbXrefs) %>%
    separate_rows(dbXrefs, sep = "\\|") %>%
    filter(str_detect(dbXrefs, "^Ensembl:")) %>%
    transmute(GeneID, Ensembl_gene_identifier = str_remove(dbXrefs, "^Ensembl:"))

HS_NCBI_geneinfo_hgnc <- HS_NCBI_geneinfo %>%
    select(GeneID, dbXrefs) %>%
    separate_rows(dbXrefs, sep = "\\|") %>%
    filter(str_detect(dbXrefs, "^HGNC:")) %>%
    transmute(GeneID, hgnc_id = str_remove(dbXrefs, "^HGNC:"))

HS_NCBI_geneinfo_ens  %>% group_by(GeneID) %>% summarise(ensNumPerEntrez= n())  %>% ungroup %>% group_by(ensNumPerEntrez)  %>% summarise(n())
#1               1 38485
#2               2    32
HS_NCBI_geneinfo_hgnc %>% group_by(GeneID) %>% summarise(hgncNumPerEntrez= n()) %>% ungroup %>% group_by(hgncNumPerEntrez) %>% summarise(n())
#  hgncNumPerEntrez `n()`
#1                1 45111

# Attach Symbol etc. (genes without Ensembl/HGNC are also kept as NA)
HS_NCBI_geneinfo_tbl <- HS_NCBI_geneinfo %>%
    select(GeneID, Symbol, Symbol_from_nomenclature_authority, Synonyms) %>%
    left_join(HS_NCBI_geneinfo_ens,  by = "GeneID") %>%
	left_join(HS_NCBI_geneinfo_hgnc, by = "GeneID") 

map_dbl(list(HS_NCBI_geneinfo, HS_NCBI_geneinfo_ens, HS_NCBI_geneinfo_hgnc, HS_NCBI_geneinfo_tbl), ~nrow(.))
#[1] 193838  38549  45111 193870

HS_NCBI_geneinfo_tbl %>% select(GeneID, Ensembl_gene_identifier, hgnc_id) %>% map_dbl(~.x %>% duplicated %>% sum)
#                 GeneID Ensembl_gene_identifier                 hgnc_id 
#                     32                  155602                  148758 
##When the NCBI geninfo, EnsID and HGNCID are expanded, 32 GeneIDs become duplicated. Different ENSs are attached to the same GeneID.
##282 are cases where the same Ens is attached to different GeneIDs.
HS_NCBI_geneinfo_tbl %>% select(GeneID, Ensembl_gene_identifier, hgnc_id) %>% map_dbl(~.x %>% na.omit %>% duplicated %>% sum)
#                 GeneID Ensembl_gene_identifier                 hgnc_id 
#                   32                     282                      32 

##myVennNums also counts NA as one element.
myVennNums(HS_NCBI_geneinfo_tbl$hgnc_id, HGNC$hgnc_id, c("NCBI_geneinfo", "HGNC"))
#NCBI_geneinfo          HGNC         uniqA         uniqB        A_only 
#       193870         45277         45112         45277           107 
#       B_only       overlap         union 
#          272         45005         45384 

##On the HGNC side, there are entries that attach different HGNCs to the same NCBI ID.
map_dbl(list(HS_NCBI_geneinfo_hgnc$GeneID, HS_NCBI_geneinfo_hgnc$hgnc_id, HGNC$entrez_id %>% na.omit, HGNC$hgnc_id), ~.x %>% duplicated %>% sum)
#[1] 0 0 2 0

##Clean up HGNC
HGNC %>% select(hgnc_id, symbol, entrez_id, ensembl_gene_id) %>% map_dbl(~.x %>% na.omit %>% duplicated %>% sum)
#        hgnc_id          symbol       entrez_id ensembl_gene_id 
#              0               0               2               3 

##NCBI GeneInfo seems to make EntrezID and HGNCID 1 vs 1, but HGNC seems to sometimes assign the same EntrezID to different HGNCIDs.
#HGNC:56232 125775236 ENSG00000272601 EFCAB3P1 and 1 HGNC:40244 100874204 ENSG00000250218 ALDH1L1-AS1 <- adopt
HGNC %>% filter(is.na(entrez_id)== FALSE) %>% group_by(entrez_id) %>% mutate(EntrezIDNumPerHgncID= n()) %>% ungroup %>%
		 filter(EntrezIDNumPerHgncID > 1 ) %>% arrange(-EntrezIDNumPerHgncID) %>% select(hgnc_id, entrez_id, ensembl_gene_id, symbol)
# A tibble: 4 × 4
#  hgnc_id    entrez_id ensembl_gene_id symbol         
#1 HGNC:40244 100874204 ENSG00000250218 ALDH1L1-AS1
#3 HGNC:55559 100874204 ENSG00000250012 SLC41A3-AS1 <- withdrawn, no problem

#4 HGNC:56232 125775236 ENSG00000272601 EFCAB3P1
#2 HGNC:55641 125775236 ENSG00000240758 HILPDA-AS1  <- AntiSense; it is more natural to regard it as a different gene, so delete the HGNC EntrezID and the NCBI Synonym

HS_NCBI_geneinfo_tbl %>% filter(GeneID %in% c(100874204, 125775236))
#      GeneID      Symbol Symbol_from_nomenclature_authority    Synonyms   Ensembl_gene_identifier    hgnc_id
#1: 100874204 ALDH1L1-AS1                        ALDH1L1-AS1 SLC41A3-AS1         ENSG00000250218 HGNC:40244  <- old name, no problem
#2: 125775236    EFCAB3P1                           EFCAB3P1  HILPDA-AS1                    <NA> HGNC:56232  <- it is strange to treat EFCAB3P1 and HILPDA-AS1 as the same
HS_NCBI_geneinfo_tbl %>% filter(Symbol %in% c("ALDH1L1-AS1", "HILPDA-AS1", "SLC41A3-AS1", "EFCAB3P1"))
#      GeneID      Symbol Symbol_from_nomenclature_authority    Synonyms   Ensembl_gene_identifier    hgnc_id
#1: 100874204 ALDH1L1-AS1                        ALDH1L1-AS1 SLC41A3-AS1         ENSG00000250218 HGNC:40244
#2: 125775236    EFCAB3P1                           EFCAB3P1  HILPDA-AS1                    <NA> HGNC:56232


HS_Ens_GTF_gene %>% filter(gene_stable_id %in% c("ENSG00000250218", "ENSG00000240758", "ENSG00000250012", "ENSG00000272601"))
#    gene_stable_id    chr     start       end strand   gene_name                         gene_biotype
#1: ENSG00000250218      3 126083650 126108069      + ALDH1L1-AS1                             lncRNA
#2: ENSG00000272601      7 128466563 128469171      +    EFCAB3P1 transcribed_unprocessed_pseudogene
#3: ENSG00000240758      7 128455937 128469326      +  HILPDA-AS1                             lncRNA



##There are also places where HGNC assigns the same Ensembl to different Entrez IDs. Moreover, the Symbols also disagree. <- Check this against the GTF and keep the correct one
sum(HGNC$ensembl_gene_id == "", na.rm = TRUE)   # should be 0
sum(is.na(HGNC$ensembl_gene_id))                 # the number that were blank moves here
HGNC$ensembl_gene_id %>% na.omit %>% duplicated %>% sum   # 2721 should decrease greatly
#[1] 0
#[1] 2687
#[1] 3
HGNC %>% filter(is.na(ensembl_gene_id)== FALSE) %>% group_by(ensembl_gene_id) %>% filter(n() > 1) %>% 
				select(hgnc_id, entrez_id, ensembl_gene_id, symbol, locus_group) %>% arrange(ensembl_gene_id)

#  hgnc_id    entrez_id ensembl_gene_id symbol     locus_group         
#1 HGNC:3028       1818 ENSG00000175658 DRD5P2     pseudogene    
#2 HGNC:59179 101060524 ENSG00000175658 DRD5P3     pseudogene       <- delete ENSID 
#3 HGNC:31430    414243 ENSG00000230417 LINC00595  non-coding RNA   <- delete ENSID
#4 HGNC:45111 100132987 ENSG00000230417 LINC00856  non-coding RNA
#5 HGNC:40636 105374476 ENSG00000250413 SLC2A9-AS1 non-coding RNA
#6 HGNC:59109 124900664 ENSG00000250413 SLC2A9-AS3 non-coding RNA   <- delete ENSID

HS_Ens_GTF_gene %>% filter(gene_stable_id %in% c("ENSG00000175658", "ENSG00000230417", "ENSG00000250413"))
#    gene_stable_id    chr     start       end strand  gene_name                       gene_biotype
#1: ENSG00000175658      1 144274892 144277993      -     DRD5P2 transcribed_processed_pseudogene
#2: ENSG00000250413      4  10006478  10073508      + SLC2A9-AS1                           lncRNA
#3: ENSG00000230417     10  78179167  78675109      +  LINC00856                           lncRNA

HS_Ens_GTF_gene %>% filter(gene_name %in% c("DRD5P2", "DRD5P3", "LINC00595", "SLC2A9-AS3"))
#    gene_stable_id    chr     start       end strand gene_name                       gene_biotype
#1: ENSG00000175658      1 144274892 144277993      -    DRD5P2 transcribed_processed_pseudogene

##What is the situation in NCBI
##The remaining side of HGNC is consistent with NCBI
HS_NCBI_geneinfo_tbl %>% filter(GeneID %in% c(1818,   100132987, 105374476))
#      GeneID     Symbol Symbol_from_nomenclature_authority Synonyms   Ensembl_gene_identifier    hgnc_id
#1:      1818     DRD5P2                             DRD5P2        -                    <NA>    HGNC:3028
#2: 100132987  LINC00856                          LINC00856        -         ENSG00000230417    HGNC:45111
#3: 105374476 SLC2A9-AS1                         SLC2A9-AS1        -                    <NA>    HGNC:40636
#The side to be deleted
HS_NCBI_geneinfo_tbl %>% filter(GeneID %in% c(101060524, 414243, 124900664))
#      GeneID     Symbol Symbol_from_nomenclature_authority  Synonyms   Ensembl_gene_identifier    hgnc_id
#1:    414243  LINC00595                          LINC00595 C10orf101         ENSG00000230417 HGNC:31430  <- collides again with the remaining one on Ensg; not good if you want to follow the GTF.
#2: 101060524     DRD5P3                             DRD5P3         -                    <NA> HGNC:59179  <- the ENSG disappears; that is fine because we follow the GTF,
#3: 124900664 SLC2A9-AS3                         SLC2A9-AS3         -                    <NA> HGNC:59109  <- the ENSG disappears; that is fine because we follow the GTF,


##In the end,
##As for SLC41A3-AS1
#3 HGNC:55559 100874204 ENSG00000250012 SLC41A3-AS1 <- withdrawn, no problem; rescued under another name in NCBI

#2 HGNC:55641 125775236 ENSG00000240758 HILPDA-AS1  <- AntiSense; we decide to consider that there is no corresponding Entrez.
##Manually, delete the HGNC Entrez above, and
#NCBI's #2: 125775236    EFCAB3P1  EFCAB3P1  HILPDA-AS1  <NA> HGNC:56232, delete the Synonym HILPDA-AS1.

#For LINC00595 and LINC00856, we want to follow the GTF, so delete the ENSID of LINC00595 in both NCBI and HGNC
#Symbol	    NCBI Gene ID	Ensembl ID	    HGNC ID
#LINC00595	414243	    ENSG00000230417	HGNC:31430
#LINC00856	100132987	ENSG00000230417	HGNC:45111

##For this, deleting the ENSID of DRD5P3 in HGNC is enough
#Symbol	    NCBI Gene ID	Ensembl ID	    HGNC ID
#DRD5P2	   1818	         ENSG00000175658   HGNC:3028
#DRD5P3	   101060524	   NA 		 	   HGNC:59179

##For this, deleting the ENSID of SLC2A9-AS3 in HGNC is enough
#Symbol	    NCBI Gene ID	Ensembl ID	    HGNC ID
#SLC2A9-AS1	105374476	ENSG00000250413	HGNC:40636
#SLC2A9-AS3	124900664	NA				HGNC:59109

###In other words
#ALDH1L1-AS1 SLC41A3-AS1 
HGNC <- HGNC %>% filter(symbol != "SLC41A3-AS1")

#EFCAB3P1  HILPDA-AS1
HGNC <-                 HGNC                 %>% mutate(entrez_id=  if_else(symbol == "HILPDA-AS1", NA_integer_, entrez_id))
HS_NCBI_geneinfo_tbl <- HS_NCBI_geneinfo_tbl %>% mutate(Synonyms=   if_else(Symbol == "EFCAB3P1"  , NA_character_, Synonyms))

#LINC00595 and LINC00856
HGNC <-                 HGNC                 %>% mutate(ensembl_gene_id=         if_else(symbol == "LINC00595", NA_character_, ensembl_gene_id))
HS_NCBI_geneinfo_tbl <- HS_NCBI_geneinfo_tbl %>% mutate(Ensembl_gene_identifier= if_else(Symbol == "LINC00595", NA_character_, Ensembl_gene_identifier))

#DRD5P2 and DRD5P3
HGNC <-                 HGNC                 %>% mutate(ensembl_gene_id=         if_else(symbol == "DRD5P3",     NA_character_, ensembl_gene_id))

#SLC2A9-AS1 and SLC2A9-AS3
HGNC <-                 HGNC                 %>% mutate(ensembl_gene_id=         if_else(symbol == "SLC2A9-AS3", NA_character_, ensembl_gene_id))

dim(HGNC)
#[1] 45276    53



##Now, clean up NCBI
##When the NCBI geninfo, EnsID and HGNCID are expanded, 32 GeneIDs become duplicated. Different ENSs are attached to the same GeneID.
##281 are cases where the same Ens is attached to different GeneIDs.
HS_NCBI_geneinfo_tbl %>% select(GeneID, Ensembl_gene_identifier, hgnc_id) %>% map_dbl(~.x %>% na.omit %>% duplicated %>% sum)
#                 GeneID Ensembl_gene_identifier                 hgnc_id 
#                   32                     281                      32 

##About the 32
HS_NCBI_geneinfo_tbl_32 <- HS_NCBI_geneinfo_tbl %>% group_by(GeneID) %>% filter(n() > 1)

HS_NCBI_geneinfo_tbl_32 %>% left_join(HS_Ens_GTF_gene, by = c("Ensembl_gene_identifier"= "gene_stable_id")) %>% pull(chr) %>% table
# 2  X  Y 
# 2 31 31

HS_NCBI_geneinfo_tbl_32 %>% left_join(HS_Ens_GTF_gene, by = c("Ensembl_gene_identifier"= "gene_stable_id")) %>% filter(chr==2) %>% print(width=Inf)
#  GeneID Symbol Symbol_from_nomenclature_authority Synonyms  gene_biotype
#1 150763 GPAT2  GPAT2                              CT123    protein_coding   
#2 150763 GPAT2  GPAT2                              CT123    transcribed_unprocessed_pseudogene

HS_NCBI_geneinfo_tbl %>% left_join(HGNC, by= "hgnc_id") %>% filter(Symbol=="GPAT2") %>% select(GeneID, entrez_id, Ensembl_gene_identifier, Symbol_from_nomenclature_authority, ensembl_gene_id, symbol)
#   GeneID entrez_id Ensembl_gene_identifier Symbol_from_nomenclature_authority   ensembl_gene_id symbol
#1: 150763    150763         ENSG00000186281                              GPAT2 ENSG00000186281  GPAT2
#2: 150763    150763         ENSG00000237510                              GPAT2 ENSG00000186281  GPAT2

HS_NCBI_geneinfo_tbl %>% filter(Ensembl_gene_identifier == "ENSG00000237510")
#   GeneID Symbol Symbol_from_nomenclature_authority Synonyms   Ensembl_gene_identifier    hgnc_id
#1: 150763  GPAT2                              GPAT2    CT123         ENSG00000237510 HGNC:27168


##I think the rest are PAR, but let me confirm
HS_NCBI_geneinfo_tbl_32  <- HS_NCBI_geneinfo_tbl_32 %>% filter(Symbol != "GPAT2")
par_chk <- HS_NCBI_geneinfo_tbl_32 %>%
    left_join(HS_Ens_GTF_gene, by = c("Ensembl_gene_identifier" = "gene_stable_id")) %>%
    left_join(HGNC %>% select(hgnc_id, hgnc_ens = ensembl_gene_id), by = "hgnc_id") %>%
    mutate(match_hgnc = Ensembl_gene_identifier == hgnc_ens)

par_chk %>% count(chr, match_hgnc)

##Keep X; for GPAT2, delete the wrong NCBI entry
# First, set aside the ENSG on the side to be dropped (can be used later for matching with other data)
HS_NCBI_geneinfo_tbl_ens <- HS_NCBI_geneinfo_tbl %>%
    left_join(HS_Ens_GTF_gene %>% select(gene_stable_id, chr),
              by = c("Ensembl_gene_identifier" = "gene_stable_id")) %>%
    left_join(HGNC %>% select(hgnc_id, hgnc_ens = ensembl_gene_id), by = "hgnc_id") %>%
    group_by(GeneID) %>%
    mutate(n_row = n(),
           prio = case_when(
               chr %in% "X"                          ~ 1L,   # X first
               Ensembl_gene_identifier %in% hgnc_ens ~ 2L,   # next, HGNC match (for GPAT2)
               TRUE                                  ~ 3L)) %>%
    arrange(GeneID, prio) %>%
    ungroup()

# for setting aside: the rows that are dropped
ens_alt <- HS_NCBI_geneinfo_tbl_ens %>%
    group_by(GeneID) %>% filter(n_row > 1, row_number() > 1) %>% ungroup() 

# main part: one row per GeneID
HS_NCBI_geneinfo_tbl <- HS_NCBI_geneinfo_tbl_ens %>%
    group_by(GeneID) %>%
    slice_min(prio, n = 1, with_ties = FALSE) %>%
    ungroup() %>% select(-chr, -hgnc_ens, -n_row, -prio)



##The same ENSG is attached to different NCBI entries
HS_NCBI_geneinfo_tbl %>% select(GeneID, Ensembl_gene_identifier, hgnc_id) %>% map_dbl(~.x %>% na.omit %>% duplicated %>% sum)
#                 GeneID Ensembl_gene_identifier                 hgnc_id 
#                      0                     281                       0 

HS_NCBI_geneinfo_tbl %>% filter(!is.na(Ensembl_gene_identifier)) %>%
    group_by(Ensembl_gene_identifier) %>% filter(n() > 1) %>% ungroup() %>% nrow
#[1] 542

##For these 542 rows, cross-check against the Ensembl GTF and HGNC; if the GTF GeneName and the HGNC ENSID match, keep the ENSG of the matching entry and delete the ENSG of the non-matching entry
##For the 55 rows that could not be decided, after visual inspection, make all the NCBI ENSG blank.
dup_tbl <- HS_NCBI_geneinfo_tbl %>%
    filter(!is.na(Ensembl_gene_identifier)) %>%
    group_by(Ensembl_gene_identifier) %>% filter(n() > 1) %>% ungroup() %>%
    left_join(HS_Ens_GTF_gene %>% select(gene_stable_id, gene_name, chr, gene_biotype),
              by = c("Ensembl_gene_identifier" = "gene_stable_id")) %>%
    left_join(HGNC %>% select(hgnc_id, hgnc_ens = ensembl_gene_id, hgnc_symbol= symbol, hgnc_date_mod= date_modified, hgnc_entrez_id= entrez_id), by = "hgnc_id") %>%
    mutate(hgnc_ENSID_match = !is.na(hgnc_ens)    & hgnc_ens == Ensembl_gene_identifier,
           Ens_Sym_match    = !is.na(gene_name)   & Symbol   == gene_name,
		   hgnc_Sym_match   = !is.na(hgnc_symbol) & Symbol   == hgnc_symbol,
		   score1     = 2L* hgnc_ENSID_match +     Ens_Sym_match,
		   score2     =     hgnc_ENSID_match + 2L* Ens_Sym_match) %>%
    group_by(Ensembl_gene_identifier) %>%
    mutate(n_top1 = sum(score1 == max(score1)),
           resolved1 = n_top1 == 1) %>%
	 mutate(n_top2 = sum(score2 == max(score2)),
           resolved2 = n_top2 == 1) %>%
	mutate(ENSGTF_resolved = sum(Ens_Sym_match) >=1) %>% ungroup()

dup_tbl$resolved1 %>% table
#FALSE  TRUE 
#   55   487
dup_tbl$resolved2 %>% table
#FALSE  TRUE 
#   55   487 
dup_tbl$ENSGTF_resolved %>% table
#FALSE  TRUE 
#   59   483
dup_tbl %>% filter(ENSGTF_resolved==FALSE, resolved1 ==TRUE) 
#     GeneID Symbol       Symbol_from_nomenclature_authority Synonyms  Ensembl_gene_identifier hgnc_id    gene_name chr   gene_biotype    
#1     25940 TSLIG3A      TSLIG3A                            FAM98A    ENSG00000119812         HGNC:24520 FAM98A    2     protein_coding 
#2 100287944 RFX4-AS1     RFX4-AS1                           uc.346    ENSG00000257545         HGNC:58967 NA        12    lncRNA 
#3 100505978 LOC100505978 -                                  -         ENSG00000257545         NA         NA        12    lncRNA   
#4 105374454 RASGRP3-AS1  RASGRP3-AS1                        -         ENSG00000119812         HGNC:40689 FAM98A    2     protein_coding
#  hgnc_ens        hgnc_symbol hgnc_date_mod hgnc_entrez_id hgnc_ENSID_match      Ens_Sym_match hgnc_Sym_match score1 score2 n_top1 resolved1 n_top2 resolved2      ENSGTF_resolved 
#1 ENSG00000119812 TSLIG3A     2026-06-08             25940 TRUE             FALSE         TRUE                2      1      1 TRUE           1 TRUE   FALSE 
#2 ENSG00000257545 RFX4-AS1    2025-12-15         100287944 TRUE             FALSE         TRUE                2      1      1 TRUE           1 TRUE   FALSE 
#3 NA              NA          NA                        NA FALSE            FALSE         FALSE               0      0      1 TRUE           1 TRUE   FALSE 
#4 ENSG00000237133 RASGRP3-AS1 2020-03-19         105374454 FALSE            FALSE         TRUE                0      0      1 TRUE           1 TRUE   FALSE 

dup_tbl %>% filter(ENSGTF_resolved==FALSE, resolved2 ==TRUE)
#     GeneID Symbol       Symbol_from_nomenclature_authority Synonyms  Ensembl_gene_identifier hgnc_id    gene_name chr   gene_biotype    
#1     25940 TSLIG3A      TSLIG3A                            FAM98A  ENSG00000119812         HGNC:24520 FAM98A    2     protein_coding 
#2 100287944 RFX4-AS1     RFX4-AS1                           uc.346   ENSG00000257545         HGNC:58967 NA        12    lncRNA
#3 100505978 LOC100505978 -                                  -        ENSG00000257545         NA         NA        12    lncRNA    
#4 105374454 RASGRP3-AS1  RASGRP3-AS1                        -        ENSG00000119812         HGNC:40689 FAM98A    2     protein_coding
#  hgnc_ens        hgnc_symbol hgnc_date_mod hgnc_entrez_id hgnc_ENSID_match   Ens_Sym_match hgnc_Sym_match score1 score2 n_top1 resolved1 n_top2 resolved2       ENSGTF_resolved 
#1 ENSG00000119812 TSLIG3A     2026-06-08             25940 TRUE           FALSE         TRUE                2      1      1 TRUE           1 TRUE    FALSE 
#2 ENSG00000257545 RFX4-AS1    2025-12-15         100287944 TRUE           FALSE         TRUE                2      1      1 TRUE           1 TRUE    FALSE 
#3 NA              NA          NA                        NA FALSE          FALSE         FALSE               0      0      1 TRUE           1 TRUE    FALSE 
#4 ENSG00000237133 RASGRP3-AS1 2020-03-19         105374454 FALSE          FALSE         TRUE                0      0      1 TRUE           1 TRUE    FALSE 

winner <- dup_tbl %>%
    group_by(Ensembl_gene_identifier) %>%
    summarise(
        win1 = if (sum(score1 == max(score1)) == 1) GeneID[which.max(score1)] else NA_integer_,
        win2 = if (sum(score2 == max(score2)) == 1) GeneID[which.max(score2)] else NA_integer_,
        .groups = "drop")

# winners are decided on both, and in different rows -> the same whichever is used
diff_win <- winner %>% filter(!is.na(win1), !is.na(win2), win1 != win2)
nrow(diff_win)
#[1] 0

##In the end, check whether the NCBI ENS matches the ENS of the same HGNCID, and whether the NCBI GeneSymbol matches the GTF GeneName of the ENS; adopt the entry if either matches, and for the 55 that cannot be decided that way, discard the NCBI ENSGID.
dup_tbl %>% filter(resolved2) %>% group_by(Ensembl_gene_identifier) %>%
    filter(score2 == max(score2)) %>% ungroup() %>% count(score2) %>% arrange(score2)
#  score2     n
#1      1     2
#2      2    12
#3      3   220

##The side where the NCBI ENSG is dropped
drop_tbl <- dup_tbl %>%
    group_by(Ensembl_gene_identifier) %>%
    filter(!resolved2 | score2 < max(score2)) %>%
    ungroup() %>%
    transmute(GeneID, Ensembl_gene_identifier, drop = TRUE)

nrow(drop_tbl)   # 55 + number of losing rows
#[1] 308
##Actually drop the ENSG
HS_NCBI_geneinfo_tbl <- HS_NCBI_geneinfo_tbl %>%
    left_join(drop_tbl, by = c("GeneID", "Ensembl_gene_identifier")) %>%
    mutate(Ensembl_gene_identifier = if_else(!is.na(drop), NA_character_, Ensembl_gene_identifier)) %>%
    select(-drop)

nrow(HS_NCBI_geneinfo_tbl)   # 193838
HS_NCBI_geneinfo_tbl %>% filter(!is.na(Ensembl_gene_identifier)) %>%
    pull(Ensembl_gene_identifier) %>% duplicated %>% sum   # 0

#[1] 193838
#[1] 0


###Before the full join of the cleaned NCBI and HGNC, check by joining on HGNCID whether the EntrezIDs disagree

HS_NCBI_geneinfo_tbl %>% inner_join(HGNC, by= c("hgnc_id" = "hgnc_id"))  %>% nrow
#[1] 45005
HS_NCBI_geneinfo_tbl %>% inner_join(HGNC %>% filter(is.na(entrez_id) == FALSE), by= c("GeneID"  = "entrez_id")) %>% nrow
#[1] 44494

##Even with the same hgncID, the EntrezID of NCBI and the EntrezID of HGNC may differ.
HS_NCBI_geneinfo_tbl %>% inner_join(HGNC, by= c("hgnc_id" = "hgnc_id")) %>% filter(GeneID != entrez_id) %>%
							select(GeneID, entrez_id, Ensembl_gene_identifier, Symbol_from_nomenclature_authority, ensembl_gene_id, symbol)
#      GeneID entrez_id Ensembl_gene_identifier   Symbol_from_nomenclature_authority ensembl_gene_id     symbol
#1:    338821 124902894                    <NA>                            SLCO1B7 ENSG00000205754    SLCO1B7
#2: 121853073 128966701                    <NA>                             GSTT3P ENSG00000224205     GSTT3P
#3: 137805492 124903517                    <NA>                          LINC03137 ENSG00000259457  LINC03137
#4: 143433685 105374516                    <NA>                         KCNIP4-AS2 ENSG00000250092 KCNIP4-AS2
#5: 143528983 107986277                    <NA>                          COMMD8-DT ENSG00000282904  COMMD8-DT

HS_NCBI_geneinfo_tbl %>% filter(GeneID %in% (HS_NCBI_geneinfo_tbl %>% inner_join(HGNC, by= c("hgnc_id" = "hgnc_id")) %>% filter(GeneID != entrez_id) %>% pull(entrez_id)))
#      GeneID       Symbol Symbol_from_nomenclature_authority Synonyms   Ensembl_gene_identifier hgnc_id
#3: 124902894 LOC124902894                                  -        -
#5: 128966701 LOC128966701                                  -        -     
#4: 124903517 LOC124903517                                  -        -
#1: 105374516 LOC105374516                                  -        -         ENSG00000250092    <NA>
#2: 107986277 LOC107986277                                  -        -         ENSG00000282904    <NA>

HS_Ens_GTF_gene %>% filter(gene_stable_id %in% (HS_NCBI_geneinfo_tbl %>% inner_join(HGNC, by= c("hgnc_id" = "hgnc_id")) %>% filter(GeneID != entrez_id) %>% pull(ensembl_gene_id)))
#    gene_stable_id    chr    start      end strand gene_name                         gene_biotype
#3: ENSG00000205754     12 20962768 21090106      +   SLCO1B7 transcribed_unprocessed_pseudogene
#5: ENSG00000224205     22 23976872 23991421      -    GSTT3P transcribed_unprocessed_pseudogene
#4: ENSG00000259457     15 69564724 69566912      - LINC03137                             lncRNA
#1: ENSG00000250092      4 21582096 21613728      +      <NA>                             lncRNA
#2: ENSG00000282904      4 47463153 47470852      +      <NA>                             lncRNA

HS_NCBI_geneinfo_tbl %>% filter(Symbol_from_nomenclature_authority %in% (HS_NCBI_geneinfo_tbl %>% inner_join(HGNC, by= c("hgnc_id" = "hgnc_id")) %>% filter(GeneID != entrez_id) %>% pull(symbol))) %>% nrow
HS_Ens_GTF_gene %>% filter(gene_name %in% (HS_NCBI_geneinfo_tbl %>% inner_join(HGNC, by= c("hgnc_id" = "hgnc_id")) %>% filter(GeneID != entrez_id) %>% pull(symbol))) %>% nrow
#[1] 5
#[1] 3

##When joining by EntrezID, it will disagree with the HGNC side, but that is accepted. The entrez_id derived from HGNC is not used.
##The problem when joining by EntrezID is that
#143433685 (KCNIP4-AS2) and 105374516 (NA) are linked to the same ENSG00000250092, and
#143528983 (COMMD8-DT) and 107986277 (NA) are linked to the same ENSG00000282904, so the same ENSG is linked to different EntrezIDs, which causes a problem and they are dropped.
#Handled later. Left as it is.




###Full join by HGNCID
HS_NCBI_geneinfo_HGNC <- HS_NCBI_geneinfo_tbl %>% full_join(HGNC, by= c("hgnc_id" = "hgnc_id"))

HS_NCBI_geneinfo_HGNC %>% select(hgnc_id, GeneID, entrez_id, Ensembl_gene_identifier, ensembl_gene_id) %>% map_dbl(~.x %>% na.omit %>%  duplicated %>% sum)
#                hgnc_id                  GeneID               entrez_id Ensembl_gene_identifier         ensembl_gene_id 
#                      0                       0                       0                       0                       0 

HS_NCBI_geneinfo_HGNC %>% dim
#[1] 194109     58

HS_NCBI_geneinfo_HGNC %>% nrow
HS_NCBI_geneinfo_HGNC %>% filter(!is.na(GeneID), !is.na(hgnc_id)) %>% nrow
HS_NCBI_geneinfo_HGNC %>% filter(!is.na(GeneID),  is.na(hgnc_id)) %>% nrow
HS_NCBI_geneinfo_HGNC %>% filter( is.na(GeneID), !is.na(hgnc_id)) %>% nrow
#[1] 194109
#[1] 45111
#[1] 148727
#[1] 271

##In the join by HGNCID, there is no EntrezID conflict between those that matched and those that did not.
myVennNums((HS_NCBI_geneinfo_HGNC %>% filter(!is.na(GeneID), !is.na(hgnc_id)) %>% pull(entrez_id) %>% na.omit),
		   (HS_NCBI_geneinfo_HGNC %>% filter( is.na(GeneID), !is.na(hgnc_id)) %>% pull(entrez_id)  %>% na.omit),
		    names = c("matched", "HGNC_only")) 
#matched HGNC_only     uniqA     uniqB    A_only    B_only   overlap     union 
#    44406        89     44406        89     44406        89         0     44495 
myVennNums((HS_NCBI_geneinfo_HGNC %>% filter(!is.na(GeneID),  is.na(hgnc_id)) %>% pull(entrez_id) %>% na.omit),
		   (HS_NCBI_geneinfo_HGNC %>% filter( is.na(GeneID), !is.na(hgnc_id)) %>% pull(entrez_id) %>% na.omit),
		    names = c("NCBI_only", "HGNC_only")) 
#NCBI_only HGNC_only     uniqA     uniqB    A_only    B_only   overlap     union 
#        0        89         0        89         0        89         0        89 


##Entries present in both NCBI and HGNC
chk <- HS_NCBI_geneinfo_HGNC %>%
    filter(!is.na(GeneID), !is.na(hgnc_id)) %>%
    mutate(state = case_when(
        is.na(Ensembl_gene_identifier) & is.na(ensembl_gene_id) ~ "both_NA",
        is.na(Ensembl_gene_identifier)                          ~ "hgnc_only",
        is.na(ensembl_gene_id)                                  ~ "ncbi_only",
        Ensembl_gene_identifier == ensembl_gene_id              ~ "agree",
        TRUE                                                    ~ "disagree"))
chk %>% count(state)

# A tibble: 5 × 2
#  state         n
#1 agree     33917
#3 disagree    601
#4 hgnc_only  7854
#5 ncbi_only   376
#2 both_NA    2363


HS_NCBI_HGNC <- HS_NCBI_geneinfo_HGNC %>%
	#Status of agreement between the EnsIDs of NCBI and HGNC
    mutate(state = case_when(
        !is.na(GeneID) & !is.na(hgnc_id) & is.na(Ensembl_gene_identifier) & is.na(ensembl_gene_id) ~ "both_NA",
        !is.na(GeneID) & !is.na(hgnc_id) & is.na(Ensembl_gene_identifier)                          ~ "hgncENS_only",
        !is.na(GeneID) & !is.na(hgnc_id) & is.na(ensembl_gene_id)                                  ~ "ncbiENS_only",
        !is.na(GeneID) & !is.na(hgnc_id) & Ensembl_gene_identifier == ensembl_gene_id              ~ "agree",
        !is.na(GeneID) & !is.na(hgnc_id) & Ensembl_gene_identifier != ensembl_gene_id              ~ "disagree",
		!is.na(GeneID) &  is.na(hgnc_id)                                                           ~ "NCBIrEcode_only",
		 is.na(GeneID) & !is.na(hgnc_id)                                                           ~ "HGNCrEcode_only"))

HS_NCBI_HGNC %>% count(state)
#  state            n
#3 agree            33917
#5 disagree           601
#6 hgncENS_only      7854
#7 ncbiENS_only       376
#1 HGNCrEcode_only    271
#2 NCBIrEcode_only 148727
#4 both_NA           2363


HS_NCBI_HGNC <- HS_NCBI_HGNC %>% rename(NCBI_entrezID= GeneID, NCBI_symbol=Symbol, NCBI_ensID= Ensembl_gene_identifier, 
										HGNC_symbol= symbol, HGNC_entrezID= entrez_id , HGNC_ensID= ensembl_gene_id)


status_fun <- function(ens, in_gtf, gtf_name, symbol) {
    case_when(
        is.na(ens)         ~ "no_ENSG",       # no ENSG at all
        !in_gtf            ~ "not_in_GTF",    # there is an ENSG but no entry in the GTF
        is.na(gtf_name)    ~ "ENSG_noName",   # there is an entry in the GTF but no gene_name
        is.na(symbol)      ~ "no_symbol",     # no Symbol to compare
        symbol == gtf_name ~ "name_match",
        TRUE               ~ "name_diff")
}

#Check against the Ensembl GeneName
HS_NCBI_HGNC <- HS_NCBI_HGNC %>%
    left_join(select(HS_Ens_GTF_gene, gene_stable_id, ENS_genename_NCBI = gene_name), by = c("NCBI_ensID" = "gene_stable_id")) %>%
    left_join(select(HS_Ens_GTF_gene, gene_stable_id, ENS_genename_HGNC = gene_name), by = c("HGNC_ensID" = "gene_stable_id")) %>%
    mutate(
		#Whether the EnsIDs of NCBI and HGNC exist in the GTF in the first place
        NCBI_ens_in_GTF = if_else(is.na(NCBI_ensID), NA, NCBI_ensID %in% HS_Ens_GTF_gene$gene_stable_id),
        HGNC_ens_in_GTF = if_else(is.na(HGNC_ensID), NA, HGNC_ensID %in% HS_Ens_GTF_gene$gene_stable_id)) %>%
    mutate(
		#Status of agreement between the GeneSymbol of NCBI and the GeneSymbol of HGNC
        NCBI_HGNC_symbol_status = case_when(
            is.na(NCBI_symbol) & is.na(HGNC_symbol) ~ "neither",
            is.na(NCBI_symbol)                      ~ "no_NCBI",
            is.na(HGNC_symbol)                      ~ "no_HGNC",
            NCBI_symbol == HGNC_symbol              ~ "match",
            TRUE                                    ~ "diff"),
		#Status of agreement between the GeneSymbols of NCBI/HGNC and the GTF gene names of the EnsIDs of NCBI/HGNC
        NCBI_ens_status = status_fun(NCBI_ensID, NCBI_ens_in_GTF, ENS_genename_NCBI, NCBI_symbol),
        HGNC_ens_status = status_fun(HGNC_ensID, HGNC_ens_in_GTF, ENS_genename_HGNC, HGNC_symbol),
		#Comparison between the gene names attached to the EnsIDs of NCBI and HGNC <- meaningful only for disagree; for agree the EnsID is the same in the first place, and otherwise one side has no EnsID, etc.
        ENS_name_pair_status = case_when(
            is.na(NCBI_ensID) | is.na(HGNC_ensID)               ~ "one_side_no_ENSG",
            !NCBI_ens_in_GTF | !HGNC_ens_in_GTF                 ~ "one_side_not_in_GTF",
            is.na(ENS_genename_NCBI) & is.na(ENS_genename_HGNC) ~ "both_noName",
            is.na(ENS_genename_NCBI) | is.na(ENS_genename_HGNC) ~ "one_side_noName",
            ENS_genename_NCBI == ENS_genename_HGNC              ~ "same_name",
            TRUE                                                ~ "diff_name"))




HS_NCBI_HGNC %>% filter(state == "agree") %>%
    count(NCBI_HGNC_symbol_status, NCBI_ens_status, HGNC_ens_status)
#  NCBI_HGNC_symbol_status NCBI_ens_status HGNC_ens_status         n 
#1 diff                    name_diff       name_diff                 1     #same ENSG but different Symbols; neither matches the GTF
#2 diff                    name_match      name_diff                 3     #same ENSG but different Symbols; NCBI matches the GTF
#3 match                   ENSG_noName     ENSG_noName             108     #same ENSG; no Symbol in the GTF, or no entry at all
#4 match                   name_diff       name_diff                79     #same ENSG; both Symbols are the same but differ from the GTF
#5 match                   name_match      name_match            33726     #same ENSG; both Symbols are the same and also match the GTF

HS_NCBI_HGNC %>% filter(state == "disagree") %>%
    count(NCBI_HGNC_symbol_status, NCBI_ens_status, HGNC_ens_status, ENS_name_pair_status) %>% print(n= Inf, width= Inf)
#  NCBI_HGNC_symbol_status NCBI_ens_status HGNC_ens_status ENS_name_pair_status      n       NCBI-side ENSG		    HGNC-side ENSG	    	direction             
#3 match                   ENSG_noName     name_match      one_side_noName          167   	no name			matches Symbol	     adopt HGNC, HGNC_match
#6 match                   name_diff       name_match      diff_name                 16		disagrees with Symbol	matches Symbol	     adopt HGNC, HGNC_match
#9 match                   name_match      not_in_GTF      one_side_not_in_GTF        9		matches Symbol		no entry in the GTF	  adopt NCBI, NCBI_match
#2 match                   ENSG_noName     name_diff       one_side_noName            2		no name		    disagrees with Symbol	 The NCBI-side ENSG has no name, and the name of the HGNC-side ENSG disagrees with the GTF. ambiguous_conflict
#4 match                   ENSG_noName     not_in_GTF      one_side_not_in_GTF        6		no name		    no entry in the GTF	  The NCBI-side ENSG has an entry in the GTF but no name. The HGNC-side ENSG has no entry in the GTF.ambiguous_conflict
#7 match                   name_diff       not_in_GTF      one_side_not_in_GTF       12      disagrees            no entry in the GTF   The NCBI side is contradictory, but the HGNC ENSG is not in the GTF.ambiguous_conflict
#5 match                   name_diff       name_diff       same_name                  7   	disagrees				disagrees	     Both GTF names differ from the Symbol. The names of NCBI and HGNC in the GTF agree.ambiguous_conflict
#1 match                   ENSG_noName     ENSG_noName     both_noName               10 	no name				no name         Neither has a name. The GTF entries have no name either. Check individually  ambiguous_noName
#8 match                   name_match      name_match      same_name                372		match					  match	        A different ENSG with the same name.ambiguous_conflict

##
HS_NCBI_HGNC %>% filter(state == "hgncENS_only") %>% count(HGNC_ens_status)
#1 ENSG_noName       475
#2 name_diff          25
#3 name_match       7258
#4 not_in_GTF         96

HS_NCBI_HGNC %>% filter(state == "ncbiENS_only") %>% count(NCBI_ens_status)
#  NCBI_ens_status     n
#1 ENSG_noName       302
#2 name_diff          24
#3 name_match         50

HS_NCBI_HGNC %>% filter(state == "NCBIrEcode_only") %>% count(NCBI_ens_status)
#  NCBI_ens_status      n
#1 ENSG_noName       3001
#2 name_diff          272
#3 name_match          41
#4 no_ENSG         145413

HS_NCBI_HGNC %>% filter(state == "HGNCrEcode_only") %>% count(HGNC_ens_status)
#1 ENSG_noName       184
#2 name_match         29
#3 no_ENSG            57
#4 not_in_GTF          1


##In the case of name_diff, is the name among the aliases?
HS_NCBI_HGNC %>%
    filter((state == "hgncENS_only"    & HGNC_ens_status == "name_diff") |
           (state == "ncbiENS_only"    & NCBI_ens_status == "name_diff") |
		   (state == "NCBIrEcode_only" & NCBI_ens_status == "name_diff") |
           (state == "HGNCrEcode_only" & HGNC_ens_status == "name_diff") ) %>%
    select(state, NCBI_entrezID, NCBI_symbol, HGNC_symbol, NCBI_ensID, HGNC_ensID,
           ENS_genename_NCBI, ENS_genename_HGNC, Synonyms, prev_symbol, alias_symbol) 

##Is there a match in NCBI's Synonyms, or HGNC's prev_symbol, alias_symbol?
chk_ren <- HS_NCBI_HGNC %>%
    filter((state == "hgncENS_only"    & HGNC_ens_status == "name_diff") |
           (state == "ncbiENS_only"    & NCBI_ens_status == "name_diff") |
		   (state == "NCBIrEcode_only" & NCBI_ens_status == "name_diff") |
           (state == "HGNCrEcode_only" & HGNC_ens_status == "name_diff") ) %>%
    mutate(gtf_name = coalesce(ENS_genename_HGNC, ENS_genename_NCBI),
           in_names = map2_lgl(gtf_name, paste(Synonyms, prev_symbol, alias_symbol, sep = "|"),
                               ~ !is.na(.x) & .x %in% str_split(.y, "\\|")[[1]]))

chk_ren %>% count(state, in_names)
#  state           in_names     n
#1 NCBIrEcode_only FALSE      272  # ambiguous_conflict
#2 hgncENS_only    TRUE        25  # There is an alias, so adopting it is fine.
#3 ncbiENS_only    FALSE       24  # ambiguous_conflict

chk_ren %>% filter(state == "NCBIrEcode_only") %>% count(is_LOC = str_detect(NCBI_symbol, "^LOC[0-9]+$"))
#  is_LOC     n
#1 FALSE      4
#2 TRUE     268

chk_ren %>% filter(state %in% c("hgncENS_only", "HGNCrEcode_only")) %>% select(NCBI_entrezID, hgnc_id) %>% map_dbl(~sum(is.na(.)))
chk_ren %>% filter(state %in% c("ncbiENS_only", "NCBIrEcode_only")) %>% select(NCBI_entrezID, hgnc_id) %>% map_dbl(~sum(is.na(.)))
#NCBI_entrezID       hgnc_id 
#            0             0 
#NCBI_entrezID       hgnc_id 
#            0           272 

##Summary
StateHGNC <- c("hgncENS_only", "HGNCrEcode_only")
StateNCBI <- c("ncbiENS_only", "NCBIrEcode_only")

ok_hgnc <- chk_ren %>% filter(in_names, state %in% StateHGNC) %>% pull(hgnc_id)
ok_ncbi <- chk_ren %>% filter(in_names, state %in% StateNCBI) %>% pull(NCBI_entrezID)

HS_NCBI_HGNC <- HS_NCBI_HGNC %>%
    mutate(result = case_when(
        state == "both_NA"  ~ "NoEnsID",
        state == "agree"    ~ "match",

        # disagree
        state == "disagree" & ENS_name_pair_status == "both_noName"                          ~ "ambiguous_noName",    # row 1
        state == "disagree" & ENS_name_pair_status == "same_name"                            ~ "ambiguous_conflict",  # rows 5, 8
        state == "disagree" & HGNC_ens_status == "name_match"                                ~ "HGNC_match",          # rows 3, 6
        state == "disagree" & NCBI_ens_status == "name_match"                                ~ "NCBI_match",          # row 9
        state == "disagree"                                                                  ~ "ambiguous_conflict",  # rows 2, 4, 7
		
        # HGNC side only
        state %in% StateHGNC & HGNC_ens_status == "no_ENSG"                                  ~ "NoEnsID",
		state %in% StateHGNC & HGNC_ens_status == "not_in_GTF"                               ~ "not_in_GTF",
        state %in% StateHGNC & HGNC_ens_status %in% c("ENSG_noName", "name_match")           ~ "HGNC_match",
        state %in% StateHGNC & hgnc_id %in% ok_hgnc                                          ~ "HGNC_match",
        state %in% StateHGNC                                                                 ~ "ambiguous_conflict",

        # NCBI side only
        state %in% StateNCBI & NCBI_ens_status == "no_ENSG"                                  ~ "NoEnsID",
		state %in% StateNCBI & NCBI_ens_status == "not_in_GTF"                               ~ "not_in_GTF",	
        state %in% StateNCBI & NCBI_ens_status %in% c("ENSG_noName", "name_match")           ~ "NCBI_match",
        state %in% StateNCBI & NCBI_entrezID %in% ok_ncbi                                    ~ "NCBI_match",
        state %in% StateNCBI                                                                 ~ "ambiguous_conflict",

        TRUE ~ NA_character_))


##Check
HS_NCBI_HGNC %>% count(state, result)
# 1 HGNCrEcode_only HGNC_match            213
# 2 HGNCrEcode_only NoEnsID                57
# 3 HGNCrEcode_only not_in_GTF              1
# 4 NCBIrEcode_only NCBI_match           3042
# 5 NCBIrEcode_only NoEnsID            145413
# 6 NCBIrEcode_only ambiguous_conflict    272
# 7 agree           match               33917
# 8 both_NA         NoEnsID              2363
# 9 disagree        HGNC_match            183
#10 disagree        NCBI_match              9
#11 disagree        ambiguous_conflict    399
#12 disagree        ambiguous_noName       10
#13 hgncENS_only    HGNC_match           7758
#14 hgncENS_only    not_in_GTF             96
#15 ncbiENS_only    NCBI_match            352
#16 ncbiENS_only    ambiguous_conflict     24

HS_NCBI_HGNC %>% filter(state == "disagree") %>% count(NCBI_ens_status, HGNC_ens_status, ENS_name_pair_status, result)
#  NCBI_ens_status HGNC_ens_status ENS_name_pair_status result                 n
#1 ENSG_noName     ENSG_noName     both_noName          ambiguous_noName      10
#2 ENSG_noName     name_diff       one_side_noName      ambiguous_conflict     2
#3 ENSG_noName     name_match      one_side_noName      HGNC_match           167
#4 ENSG_noName     not_in_GTF      one_side_not_in_GTF  ambiguous_conflict     6
#5 name_diff       name_diff       same_name            ambiguous_conflict     7
#6 name_diff       name_match      diff_name            HGNC_match            16
#7 name_diff       not_in_GTF      one_side_not_in_GTF  ambiguous_conflict    12
#8 name_match      name_match      same_name            ambiguous_conflict   372
#9 name_match      not_in_GTF      one_side_not_in_GTF  NCBI_match             9

####Next, the 1 vs 1 judgement of ENSGID
HS_NCBI_HGNC <- HS_NCBI_HGNC %>%
    mutate(agree_ensID = case_when(
               result %in% c("match", "NCBI_match") ~ NCBI_ensID,
               result == "HGNC_match"               ~ HGNC_ensID,
               TRUE                                 ~ NA_character_)) %>%
    group_by(agree_ensID) %>%
    mutate(agree_ensID_dup        = if_else(is.na(agree_ensID), NA_integer_, n()), #number of rows having agree_ensID. 2 means a collision (27 pairs)
           agree_ensID_dup_geneID = if_else(is.na(agree_ensID), NA_integer_, sum(!is.na(NCBI_entrezID)))) %>% #The above counted only over rows that have NCBI_entrezID. Collisions based on GeneID are 11 pairs
    ungroup()

HS_NCBI_HGNC$agree_ensID %>% na.omit %>% duplicated %>% sum
#[1] 27

HS_NCBI_HGNC %>% select(agree_ensID, NCBI_ensID, HGNC_ensID, state, result,agree_ensID_dup, agree_ensID_dup_geneID) %>%
		filter(agree_ensID_dup > 1) %>% arrange(agree_ensID) %>% print(width= Inf, n= Inf)

HS_NCBI_HGNC %>% count(agree_ensID_dup, agree_ensID_dup_geneID)
#  agree_ensID_dup agree_ensID_dup_geneID      n
#1               1                      0    197
#2               1                      1  45223
#3               2                      1     32
#4               2                      2     22
#5              NA                     NA 148635

fin <- HS_NCBI_HGNC %>% filter(!is.na(NCBI_entrezID))
nrow(fin)                                          # 193838
sum(duplicated(fin$NCBI_entrezID))                 # 0
fin %>% filter(!is.na(agree_ensID)) %>% nrow   
fin %>% filter(agree_ensID_dup_geneID > 1) %>% distinct(agree_ensID) %>% nrow   # 11
#[1] 193838
#[1] 0
#[1] 45261
#[1] 11
fin %>% count(result)
#  result                  n
#1 HGNC_match           7941
#2 NCBI_match           3403
#3 NoEnsID            147776
#4 ambiguous_conflict    695
#5 ambiguous_noName       10
#6 match               33917
#7 not_in_GTF             96


##When applying to the Loc file, filter(!is.na(NCBI_entrezID), agree_ensID_dup_geneID == 1)
write.table(HS_NCBI_HGNC, paste0("./data/", DATE, "_NCBI-HGNC-GTF",RELEASE, "_ENSG_crosswalk.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
