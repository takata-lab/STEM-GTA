# Linking RNA-Seq data from non-human species to the human Loc file for MAGMA

This is code for converting RNA-Seq data from non-human species (e.g. the crab-eating macaque, *Macaca fascicularis*) to human Ensembl IDs via Ensembl Compara orthologs, and linking it to the MAGMA gene location file `NCBI37.3.gene.loc`.

It does two things:

1. Rewrite the gene IDs in `NCBI37.3.gene.loc` from Entrez IDs to Ensembl IDs (conversion of the human side).
2. Convert non-human data (gene symbols, Entrez IDs or Ensembl IDs — any of them will do) to human orthologs via Compara, and align it to the Loc file from step 1.

## Overview

```
[Human]  NCBI gene_info / gene2ensembl + HGNC + Ensembl GTF
          └─ Making_HS-Ens-Ent-ConvertMasterTable.R ─→ human Entrez-Ensembl conversion table (crosswalk)
                └─ LocEntrezConvertEnsID() ─→ Loc file with Ensembl IDs

[Non-human species]  NCBI gene_info / gene2ensembl + Ensembl GTF
          └─ MakingConvertIDMasterTable() ─→ gene name-Entrez-Ensembl conversion table

[Compara]  Ensembl Compara (orthologs with human)
          └─ SpeciesToHuman_OneToManyAndOneToOne() ─→ cleaned-up Compara

Non-human data ──(conversion table)──→ non-human Ensembl ID ──(Compara)──→ human Ensembl ID ──→ MergeLoc() ─→ linked to the Loc file / file for MAGMA
```

## Files

| File | Contents |
|---|---|
| `Geneset-ConvertID-Compara-Loc_main.sh`  | Downloads and preprocesses the required files, and runs R (**a protocol to be executed line by line**) |
| `Making_HS-Ens-Ent-ConvertMasterTable.R` | Builds the human Entrez-Ensembl conversion table (**includes manual steps**) |
| `ComparaMasterTable_function.R`          | Functions that tidy the non-human conversion table and Compara |
| `MAGMA_Input2Human_Compara_function.R`   | Functions for ID conversion and linking to the Loc file |
| `Geneset-ConvertID-Compara-Loc_main.R`   | Usage example for the above (macaque test data) |

## Requirements

- Shell: `wget`, `awk`, `zcat` (`gzip`)
- R: `tidyverse` (dplyr 1.1.0 or later; `pick()` and `relationship=` are used), `data.table`, `stringr`

## Usage

Work in `03_convert_ids_to_human` (the R scripts read `./data/` via a relative path).

### 1. Files you need to prepare (place them in `data/`)

- `NCBI37.3.gene.loc`: the gene location file for MAGMA
  - Columns: `EntrezID CHR ST EN STRAND genesymbol` (no header)
  - Only the IDs are converted to Ensembl IDs, so the IDs follow the version of the downloaded data, while all other information keeps the version of the Loc file you provide.
- RNA-Seq data of the non-human species (long format, with header, tab-separated)

  | sample_id | ID        | expr |
  |-----------|-----------|------|
  | sample_4  | AATK      | 0.27 |

  The name of the gene ID column is arbitrary (specify it with `ID_col` in the functions). In the examples, the columns are `gene` (gene symbol), `Other_GeneID` (Entrez ID) and `Other_Ensembl_gene_identifier` (Ensembl ID).

### 2. Download and preprocessing

Run `Geneset-ConvertID-Compara-Loc_main.sh` **from top to bottom, line by line (block by block)**. Running everything at once is not intended.

- Change `DATE`, `TAX1`, `TAX2`, `HGNC_DATE`, `RELEASE`, `RELEASE1`, `RELEASE2`, `Specie1` and `Specie2` at the top to match your non-human species and the versions you use.
- Also change the variables in `Making_HS-Ens-Ent-ConvertMasterTable.R` and `Geneset-ConvertID-Compara-Loc_main.R` to match the shell script.
- Here, Compara was obtained with "Method 1" (all species, about 10 GB). "Method 2" is only for confirming that it gives the same result as Method 1, and is optional.
- Compara is first arranged so that the human Ensembl ID is always in the first column (`human_master`), and then only the target species is extracted.

### 3. Build the human conversion table

```bash
Rscript Making_HS-Ens-Ent-ConvertMasterTable.R
```

This step cross-references NCBI, HGNC and the Ensembl GTF, and produced `260929_NCBI-HGNC-GTF116_ENSG_crosswalk.tsv`.
Because the same versions of the input files can no longer be downloaded, please obtain `260929_NCBI-HGNC-GTF116_ENSG_crosswalk.tsv` from Zenodo.

> **Note: this step includes manual curation.**
> Conflicts found in the combination of NCBI (obtained 2026-09-29), HGNC (obtained 2026-10-16) and Ensembl 116 were handled individually (e.g. `SLC41A3-AS1`, `HILPDA-AS1`, `LINC00595`, `DRD5P3`, `SLC2A9-AS3`, `GPAT2`).
> **If you run it with different versions, these steps will pass through without doing anything (no error is raised).** Be sure to check, using the checking code inside the script, whether the conflicts exist.

### 4. Conversion and linking

Run `Geneset-ConvertID-Compara-Loc_main.R` from top to bottom (the macaque test data is used as an example).

```r
# Convert the human Loc file (Entrez IDs) to Ensembl IDs (once per human genome version and Loc file)
LocwithEns <- LocEntrezConvertEnsID(loc = Loc, MasterTable = HS_convert_MT, byLoc = "EntrezID", byMasterTable = "NCBI_entrezID")

# Build the conversion table of the non-human species (once per species and genome version)
MF_convert_MT <- MakingConvertIDMasterTable(G2E = g2e, geneInfo = GeneInfo, GTF = gtf)

# Clean up Compara (once per species and genome version). Thresholds are specified in the conversion functions with highConfidence / homologyIdentity.
compara_flt <- SpeciesToHuman_OneToManyAndOneToOne(compara)

# Convert the non-human data to human Ensembl IDs (the function depends on the ID type)
# "symbol" or "entrez"
res <- convert_to_human_ortholog(df = GS, ID_col = "gene", by = "symbol",
                                 Convert_MT = MF_convert_MT$MasterTable, comparaFlt = compara_flt)
# "ensembl"
res <- convert_ensembl_to_human_ortholog(df = ENS, ID_col = "Other_Ensembl_gene_identifier", comparaFlt = compara_flt)

# Link to the Loc file / write the file for MAGMA
out <- MergeLoc(res = res, Loc_ENS = LocwithEns, sampleID_col = "sample_id", Expr_col = "expr",
                for_MAGMA_fileName = "xxx4MAGMA.txt", many_to_one = "one2manyinMyGenes")
```

## Functions

| Function | Role |
|---|---|
| `LocEntrezConvertEnsID`               | Using the prepared conversion table between human Entrez IDs and human Ensembl IDs, converts the Loc file from Entrez IDs to Ensembl IDs. Entries whose Ensembl ID corresponds to more than one Entrez ID are removed |
| `MakingConvertIDMasterTable`          | Builds a gene name (Symbol/Synonym) - Entrez - Ensembl conversion table for the non-human species, cross-checks it against the GTF, and judges the ambiguity of the IDs. Returns `MasterTable` and `to_check` |
| `SpeciesToHuman_OneToManyAndOneToOne` | Tidies Compara so that each gene of the target species (homology_gene_stable_id) appears only once. No thresholds are used, so low-confidence pairs are also taken into account in this judgement |
| `prepare_compara`                     | Filters Compara by the thresholds on is_high_confidence and homology_identity (called inside convert_to_human_ortholog and convert_ensembl_to_human_ortholog) |
| `convert_to_human_ortholog`           | Converts non-human gene symbols / Entrez IDs to human Ensembl IDs using the conversion table and Compara |
| `convert_ensembl_to_human_ortholog`   | Converts Ensembl IDs to human Ensembl IDs using Compara only (neither the NCBI table nor the GTF is used) |
| `MergeLoc`                            | Links the converted data to the Loc file. Can also write the file for MAGMA |

See [FUNCTIONS.md](FUNCTIONS.md) for details.

### Main options of `MergeLoc`

- `many_to_one`: how to handle the case where several genes of the non-human species correspond to one human gene
  - `one2manyinMyGenes` (default): if several genes within your gene set (`gene_pool`) correspond to the same human gene, they are discarded; if there is only one, it is kept
  - `drop`: discard if there are several in the whole Compara after threshold filtering
  - `sum`: add them up (adding TPM or log values changes their meaning, so if you sum, use raw counts)
  - `asif`: keep them as they are (see the notes below)
- `gene_pool`: the gene set of the non-human species (a vector of Ensembl IDs, or a data frame with a column of Ensembl IDs). If omitted, all the genes in the data you passed are used. Genes are counted by whether they are in the pool, not by whether they have a value.
- `filter_by_ThisInput`: `TRUE` keeps only genes present in the data. `FALSE` expands to all genes in the Loc file × all samples and keeps NA. When there are many samples, `FALSE` uses a large amount of memory. If you only need the file for MAGMA, `TRUE` is sufficient.
- `for_MAGMA_fileName`: if a file name is given, writes `sample ID<TAB>human Ensembl ID<TAB>expr` (no header; rows with NA are omitted).

### Record of dropped genes

The `dropped` element returned by each function holds the input IDs that were dropped and the reason. The `summary` of `MergeLoc` holds the count per reason, `kept` (number of input IDs that remained), `total_input` and `kept_human_genes`.

| Stage | Reason |
|---|---|
| `convert_to_human_ortholog` | `multiple_ensembl_ids`, `multiple_entrez_ids`, `ambiguous_symbol`, `no_ensembl_id`, `not_in_GTF`, `gene_name_mismatch`, `not_in_table`, `excluded_by_filter` |
| Compara (common to both conversion functions) | `no_compara`, `filtered_by_compara_threshold` |
| `MergeLoc` | `not_in_pool`, `dropped_by_compara`, `dropped_by_pool`, `not_in_Loc` |

## Design notes (please read before use)

- **How orthologs are selected**: Only correspondences classified as orthologs by Compara are intended to be handled. Among those, every case where "one gene of the target species corresponds to several human genes" is discarded (1,325 + 460 rows for the crab-eating macaque, Ensembl 116). What remains are the one2one pairs and the pairs where "several genes of the target species correspond to one human gene".
- **Meaning of `no_compara`**: "not present in the cleaned-up Compara". It also includes entries discarded by the cleaning described above.
- **How `drop` mode counts**: `homology_per_gene_stable_id` is counted in Compara after threshold filtering.
- **Threshold filtering and NA**: rows where `homology_identity` or `is_high_confidence` is NA are removed by the threshold filter (in the Ensembl files, these columns contain no NA).
- **`asif` mode**: the same (sample, human Ensembl ID) pair may appear in several rows. Duplicates will also appear in the file for MAGMA.
- **Versioned Ensembl IDs** (such as `ENSMFAG00000003292.1`) are not supported. Remove the version suffix beforehand. `convert_ensembl_to_human_ortholog` warns if any are present.
- **Ensembl ID input**: only whether the ID is present in Compara is checked. Compara and the GTF are built from the same Ensembl release, so no check against the GTF is made. If many input IDs end up as `no_compara` (more than 50% by default), suspect a mismatch of the Ensembl release.
- **Loc coordinates** are GRCh37, whereas the IDs are Ensembl 116 (GRCh38). Because only the IDs are converted, the result is a mixture.
- **Symbol matching** is done in upper case. Both Symbol and Synonyms are used, and names that match more than one gene are not used.

## Record for reproducibility

| Item | Value used here |
|---|---|
| Date NCBI gene_info / gene2ensembl were obtained | 2026-09-29 |
| Date the HGNC complete set was obtained | 2026-10-16 |
| Ensembl release | 116 (human GRCh38.116, macaque Macaca_fascicularis_6.0.116) |
| Taxon ID | 9606 (human), 9541 (*Macaca fascicularis*) |

## Data sources

- NCBI Gene: https://ftp.ncbi.nlm.nih.gov/gene/DATA/
- HGNC: https://www.genenames.org/
- Ensembl / Ensembl Compara: https://www.ensembl.org/
- MAGMA: https://cncr.nl/research/magma/
