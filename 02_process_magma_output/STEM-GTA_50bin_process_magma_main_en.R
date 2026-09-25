# ------------------------------------------------------------------
# This script processes the E16.5 E1S3 section bin50 data: it computes
# decile bins from MAGMA gene-set analysis results (SZ, Height) and
# visualizes them on the tissue section.
# ------------------------------------------------------------------

library(here)
source(here("02_process_magma_output","STEM-GTA_50bin_process_magma_functions_en.R"))

# Create the output directory if it doesn't exist yet.
dir.create(here("02_process_magma_output", "output"), showWarnings = FALSE)

# Load the per-bin annotation file.
# VARIABLE:             the join key with MAGMA output
# spatial_1, spatial_2: x, y spatial coordinates
# annotation:           tissue region label
annot  <- fread(here("02_process_magma_output", "data","MOSTA_E165_E1S3_bin50_Anntation.tsv"))
head(annot)
#   VARIABLE spatial_1 spatial_2 annotation
#     <char>     <int>     <int>     <char>
#1:  105_344      -344       105     Cavity
#2:  105_350      -350       105     Cavity
#3:  105_354      -354       105     Cavity

# Load the annotation color settings.
annotation_list <- fread(here("02_process_magma_output", "data","MOSTA_bin50_Anntation_colors.tsv"))
annotation_list %>% head 
#             annotation     color
#                 <char>    <char>
#1:                Brain #ef833aff
#2:          Spinal cord #f9d5baff
annot_col <- annotation_list$color
names(annot_col) <- annotation_list$annotation

# Load the MAGMA gsa.out files and compute deciles.
SZ_dec <- load_magma_decile(here("02_process_magma_output", "data","MOSTA_E165_E1S3_bin50_MAGMA_SZ.gsa.out"))
HT_dec <- load_magma_decile(here("02_process_magma_output", "data","MOSTA_E165_E1S3_bin50_MAGMA_Height.gsa.out"))

# To save the decile-computed results as intermediate files, uncomment the two lines below.
#write.table(SZ_dec, here("02_process_magma_output", "output", "MOSTA_E165_E1S3_bin50_MAGMA_SZ_decile.txt"), sep= "\t", quote= F, row.names= F)
#write.table(HT_dec, here("02_process_magma_output", "output", "MOSTA_E165_E1S3_bin50_MAGMA_Height_decile.txt"), sep= "\t", quote= F, row.names= F)

# Plot the tissue annotation.
ano_gg <- myTissueTile(annodf= annot, colors= annot_col, yflip = TRUE)
myjpegPlot(ano_gg, here("02_process_magma_output", "output", "E165_E1S3_bin50_annot.jpg"))

# Plot the deciles.
SZ_gg <- myGGtile(df= SZ_dec, annodf= annot, yflip= TRUE)
HT_gg <- myGGtile(df= HT_dec, annodf= annot, yflip= TRUE)
ppp <- {(SZ_gg + labs(title = "SZ")) | (HT_gg+ labs(title = "Height"))} & theme(plot.title = element_text(size = 36))
myjpegPlot(ppp, here("02_process_magma_output", "output", "E165_E1S3_bin50_decile.jpg"))