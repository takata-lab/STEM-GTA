#!/bin/bash
#####################################################################
# This is a protocol to be executed line by line (or block by block).
# Do not run everything from top to bottom at once (there are Method 1 / Method 2 alternatives and manual steps).
# The manual curation (Making_HS-Ens-Ent-ConvertMasterTable.R) depends on
# specific versions of NCBI/HGNC/Ensembl.
# If your versions differ, be sure to check the manual parts.
# Run it in this folder (the R scripts read ./data/ and ./R/ via relative paths).
#####################################################################

#####Prepare the required files
####Your own files
###Loc
#Only the IDs of the Loc file are converted, so the other information (positions, strand, gene names) is left as it is
#(it may not match the genome versions of the NCBI, HGNC and Ensembl files to be downloaded from now on)
ls ./data/NCBI37.3.gene.loc
##RNA-Seq data
ls ./data/macaq_test_geneSymbol.txt
ls ./data/macaq_test_Entrez.txt
ls ./data/macaq_test_Ensembl.txt

cd ./data   # Work inside data/ from here until "cd .."
####NCBI files
###Set the Taxon IDs of the required species and the date
##https://www.ncbi.nlm.nih.gov/taxonomy
##Homo sapiens: Taxonomy ID 9606 / Macaca fascicularis: Taxonomy ID 9541
DATE="260929"
TAX1="9606"
TAX2="9541"

##https://ftp.ncbi.nlm.nih.gov/gene/DATA/README
##gene2ensembl and gene_info
wget https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2ensembl.gz
wget https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene_info.gz

for TAX in "$TAX1" "$TAX2"; do
    zcat gene2ensembl.gz | awk -F'\t' -v t="$TAX" 'NR==1 || $1==t' > "${DATE}_gene2ensembl_${TAX}_subset.tsv"
    zcat gene_info.gz    | awk -F'\t' -v t="$TAX" 'NR==1 || $1==t' > "${DATE}_gene_info_${TAX}_subset.tsv"
done

####HGNC file
HGNC_DATE="2026-10-16"
wget -O "hgnc_complete_set_${HGNC_DATE}.txt" https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt

####Ensembl files
###Release numbers
RELEASE="116"
RELEASE1="GRCh38.116"     # Part of the human GTF file name
RELEASE2="6.0.116"        # Part of the macaque GTF file name
Specie1="macaca_fascicularis"
Specie2="Macaca_fascicularis"

###GTF
wget "http://ftp.ensembl.org/pub/release-${RELEASE}/gtf/homo_sapiens/Homo_sapiens.${RELEASE1}.gtf.gz"
wget "http://ftp.ensembl.org/pub/release-${RELEASE}/gtf/macaca_fascicularis/Macaca_fascicularis.Macaca_fascicularis_${RELEASE2}.gtf.gz"

##Extract only the gene rows of the GTF and make a tab-separated table with the required columns
GTF2TSV='
BEGIN { print "gene_stable_id", "chr", "start", "end", "strand", "gene_name", "gene_biotype" }
$3 == "gene" {
    id = "NA"; name = "NA"; bt = "NA"
    if (match($9, /gene_id "[^"]+"/))      id   = substr($9, RSTART + 9,  RLENGTH - 10)
    if (match($9, /gene_name "[^"]+"/))    name = substr($9, RSTART + 11, RLENGTH - 12)
    if (match($9, /gene_biotype "[^"]+"/)) bt   = substr($9, RSTART + 14, RLENGTH - 15)
    print id, $1, $4, $5, $7, name, bt
}'

zcat "Homo_sapiens.${RELEASE1}.gtf.gz" | awk -F'\t' -v OFS='\t' "$GTF2TSV" > "Homo_sapiens.${RELEASE1}.gtf.tsv"
zcat "Macaca_fascicularis.Macaca_fascicularis_${RELEASE2}.gtf.gz" | awk -F'\t' -v OFS='\t' "$GTF2TSV" > "${Specie2}_${RELEASE2}.gtf.tsv"

###Compara
##Make a file containing all the human information
#Method 1. Download Compara for all species (10G)
wget "http://ftp.ensembl.org/pub/release-${RELEASE}/tsv/ensembl-compara/homologies/Compara.${RELEASE}.protein_default.homologies.tsv.gz"
# Extract the human-related rows
zcat "Compara.${RELEASE}.protein_default.homologies.tsv.gz" |
 awk -F'\t' 'NR==1 || $3=="homo_sapiens" || $8=="homo_sapiens"' |
 gzip > "Compara.${RELEASE}.protein_default.homologies.human.tsv.gz"
zcat "Compara.${RELEASE}.protein_default.homologies.human.tsv.gz" | wc -l

#Method 2. (for confirmation, optional) Download only human and mus_musculus and edit them (this may differ depending on the release, so check)
#Used to confirm that the result is the same as Method 1. Not needed if you did Method 1.
mkdir -p mus_musculus homo_sapiens
wget -P homo_sapiens "http://ftp.ensembl.org/pub/release-${RELEASE}/tsv/ensembl-compara/homologies/homo_sapiens/Compara.${RELEASE}.protein_default.homologies.tsv.gz"
wget -P mus_musculus "http://ftp.ensembl.org/pub/release-${RELEASE}/tsv/ensembl-compara/homologies/mus_musculus/Compara.${RELEASE}.protein_default.homologies.tsv.gz"

(zcat "homo_sapiens/Compara.${RELEASE}.protein_default.homologies.tsv.gz"
 zcat "mus_musculus/Compara.${RELEASE}.protein_default.homologies.tsv.gz" | awk -F'\t' 'NR>1 && $8=="homo_sapiens"') | \
    gzip > "Compara.${RELEASE}.protein_default.homologies.human2.tsv.gz"

#Both give the same result
diff -u <(zcat "Compara.${RELEASE}.protein_default.homologies.human2.tsv.gz") <(zcat "Compara.${RELEASE}.protein_default.homologies.human.tsv.gz")

#Keep orthologs only
zcat "Compara.${RELEASE}.protein_default.homologies.human.tsv.gz" |
 awk -F'\t' 'NR==1 || $5 ~ /^ortholog_/' |
 gzip > "Compara.${RELEASE}.protein_default.orthologs.human.tsv.gz"

#In the mus_musculus file only, human is in the homolog column, which is hard to handle, so rearrange the table so that human is always in the first column (master)
#The column names are matched to the names used by the R functions (gene_stable_id, protein_stable_id, ...).
#(14 columns: the original 15 columns minus the constant column species (=homo_sapiens))
zcat "Compara.${RELEASE}.protein_default.orthologs.human.tsv.gz" |
awk -F'\t' 'BEGIN{OFS="\t"}
NR==1 {
    print "gene_stable_id",
          "protein_stable_id",
          "homology_species",
          "homology_gene_stable_id",
          "homology_protein_stable_id",
          "identity",
          "homology_identity",
          "homology_type",
          "dn","ds","goc_score","wga_coverage",
          "is_high_confidence","homology_id"
    next
}
$3=="homo_sapiens" {
    print $1,$2,$8,$6,$7,$4,$9,$5,$10,$11,$12,$13,$14,$15
}
$8=="homo_sapiens" {
    print $6,$7,$3,$1,$2,$9,$4,$5,$10,$11,$12,$13,$14,$15
}' |
gzip > "Compara.${RELEASE}.protein_default.orthologs.human_master.tsv.gz"

#Check that homology_id has no duplicates in master (should be 0)
zcat "Compara.${RELEASE}.protein_default.orthologs.human_master.tsv.gz" | awk -F'\t' 'NR>1' | cut -f14 | sort | uniq -d | wc -l

#Make Compara for only the required species (column 3 of master = homology_species)
zcat "Compara.${RELEASE}.protein_default.orthologs.human_master.tsv.gz" | \
awk -F'\t' -v specie="$Specie1" 'NR==1 || $3 == specie' \
   > "Compara.${RELEASE}.protein_default.orthologs.human-${Specie1}.tsv"
#Check: for macaque, 18406 + 1 header line
wc -l "Compara.${RELEASE}.protein_default.orthologs.human-${Specie1}.tsv"

cd ..   # Leave data/ and return to this folder
#####End of preparing the required files


#####Format with R
# (Activate the environment for R. When running as a script, run conda activate beforehand)
# conda activate STEM-GTA

####Make the human ID conversion file
### Manual checks are needed, so run it interactively in R
#Rscript Making_HS-Ens-Ent-ConvertMasterTable.R
#ls "./data/${DATE}_NCBI-HGNC-GTF116_ENSG_crosswalk.tsv"

####Convert the Loc file from Entrez IDs to Ensembl IDs, and convert your own file to human Ensembl IDs so that it fits that Loc file
####Then calculate expression specificity and create gene sets for STEM-GTA (MAGMA)
Rscript Geneset-ConvertID-Compara-Loc_main.R
