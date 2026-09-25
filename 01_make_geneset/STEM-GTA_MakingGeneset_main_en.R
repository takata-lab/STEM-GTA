library(here)
source(here("01_make_geneset", "STEM-GTA_MakingGeneset_functions_en.R"))

## Load the homolog tables (created earlier)
mouse_human_homologs   <- fread(here("01_make_geneset", "data", "mouse_human_homologs.txt"))
macaque_human_homologs <- fread(here("01_make_geneset", "data","macaque_human_homologs.txt"))

# Create the output directory if it doesn't exist yet.
dir.create(here("01_make_geneset", "output"), showWarnings = FALSE)

###############################################
## Step A: Per-species data loading/formatting (adapters)
## Common output schema: sample_id, gene, expr
## Only a single slide is processed here, so add_prefix stays FALSE (default);
## no prefix is added to sample_id.
###############################################
## h5ad: MOSTA
mosta_long   <- adapter_h5ad(
    h5ad_path      = here("01_make_geneset", "data", "E16.5_E1S1.MOSTA.h5ad"),
    homolog_genes  = mouse_human_homologs$gene,
    add_prefix = FALSE
)

## txt: Macaque
macaque_long <- adapter_txt(
    txt_path       = here("01_make_geneset", "data", "total_gene_T573.type20230619-macaque2-contour2.round.txt"),
    homolog_genes  = macaque_human_homologs$gene, 
    add_prefix = FALSE
)

###############################################
## Step B: Join with the homolog table (assign human gene names)
###############################################
mosta_long_hum    <- add_human_gene(mosta_long,   mouse_human_homologs)
macaque_long_hum  <- add_human_gene(macaque_long, macaque_human_homologs)

###############################################
## Step C: Compute expression specificity (ExprSpecificity)
###############################################
mosta_spec    <- calc_specificity(mosta_long_hum)
macaque_spec  <- calc_specificity(macaque_long_hum)

###############################################
## Step D: Extract the top-N genes for each sample_id
###############################################
## data.table version recommended
mosta_top_full_dt   <- extract_topN_cap_dt(mosta_spec,   Num_cap = 910)
macaque_top_full_dt <- extract_topN_cap_dt(macaque_spec, Num_cap = 228)
#mosta_top_full <- extract_topN_cap(mosta_spec, Num_cap = 910)
#macaque_top_full <- extract_topN_cap(macaque_spec, Num_cap = 228)

## Reference benchmark
#Data           Method         #samples  Time      Memory increase (approx.)
#MOSTA (mouse)  group_split    121,767   ~3.2 min   ~17GB
#MOSTA (mouse)  data.table     121,767   ~1.3 min   ~21GB
#Macaque        group_split    349,502   ~6.9 min   ~13GB
#Macaque        data.table     349,502   ~1.8 min   ~14GB
#Figures above are per single slide (MOSTA: E16.5, Macaque: T573).
#Test environment: Intel(R) Xeon(R) Gold 6226R CPU @ 2.90GHz, 1.5TB RAM, R 4.3.3

###############################################
## Utility: optionally filter by a lower bound (floor)
###############################################
mosta_top_flt_dt   <- filter_by_floor(mosta_top_full_dt,   Num_floor= 819)
macaque_top_flt_dt <- filter_by_floor(macaque_top_full_dt, Num_floor= 205)


###############################################
## Step E: Export in MAGMA format + gene count summary
###############################################
## MOSTA
export_magma_genelist(mosta_top_flt_dt,   here("01_make_geneset", "output", "MOSTA_E165_E1S1_magmaGenelist.txt"))
mosta_summary   <- summarize_gene_count(mosta_top_flt_dt,   output_path = here("01_make_geneset", "output", "MOSTA_E165_E1S1_geneCountSummary.txt"))

## Macaque
export_magma_genelist(macaque_top_flt_dt, here("01_make_geneset", "output", "Macaque_T573_magmaGenelist.txt"))
macaque_summary <- summarize_gene_count(macaque_top_flt_dt, output_path = here("01_make_geneset", "output", "Macaque_T573_geneCountSummary.txt"))

###############################################
## Step E helper: check for tie-driven excess counts
###############################################
check_tie_excess(mosta_summary,   Num_cap = 910)
check_tie_excess(macaque_summary, Num_cap = 228)

#Top-N gene extraction uses genes at or above the ExprSpecificity threshold (`>=`).
#As a result, when tied ExprSpecificity values occur, the number of genes selected
#can slightly exceed the requested N (e.g., in the macaque data, a maximum of 206
#genes was observed for a requested N of 205).
#Also, for a bin/cell whose number of expressed genes is below N, only the genes
#actually detected are output.