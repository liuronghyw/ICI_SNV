# Data processing
# 2026-01-04
# Liao Zhijun

library(dplyr)
library(tidyverse)
library(data.table)
library(stringr)

#------- 1.1 Processing of strain data-------
species <- read.delim("1.rawData/4.species_data/new_raw/PRJEB43119/S.bracken_mpa.kreport2_species.txt", header = TRUE, sep = "\t", check.names = FALSE)
colnames(species)[1] <- "Species"
species <- species %>%
  filter(rowSums(select(., -Species)) != 0)

colnames(species) <- gsub("\\.S\\.bracken\\.kreport2$", "", colnames(species))
colnames(species)[1] <- "Species"

write.csv(species, 
          file = paste0("1.rawData/4.species_data/new_raw/PRJEB43119.csv"), 
          row.names = FALSE)

process_species_table <- function(input_path, output_path) {
  if (!requireNamespace("dplyr", quietly = TRUE)) {
    install.packages("dplyr")
  }
  library(dplyr)
  species <- read.delim(input_path, header = TRUE, sep = "\t", check.names = FALSE)
  colnames(species)[1] <- "Species"
  species <- species %>%
    filter(rowSums(select(., -Species)) != 0)
  
  colnames(species) <- gsub("\\.S\\.bracken\\.kreport2$", "", colnames(species))
  
  write.csv(species, file = output_path, row.names = FALSE)
}

process_species_table( "1.rawData/4.species_data/new_raw/PRJEB43119/S.bracken_mpa.kreport2_species.txt", "1.rawData/4.species_data/new_raw/species_data_PRJEB43119.csv")
process_species_table( "1.rawData/4.species_data/new_raw/PRJNA397906/S.bracken_mpa.kreport2_species.txt", "1.rawData/4.species_data/new_raw/species_data_PRJNA397906.csv")
process_species_table( "1.rawData/4.species_data/new_raw/PRJNA762360/S.bracken_mpa.kreport2_species.txt", "1.rawData/4.species_data/new_raw/species_data_PRJNA762360.csv")
process_species_table( "1.rawData/4.species_data/new_raw/PRJNA770295/S.bracken_mpa.kreport2_species.txt", "1.rawData/4.species_data/new_raw/species_data_PRJNA770295.csv")
process_species_table( "1.rawData/4.species_data/new_raw/PRJEB22863/S.bracken_mpa.kreport2_species.txt", "1.rawData/4.species_data/new_raw/species_data_PRJEB22863.csv")
process_species_table( "1.rawData/4.species_data/new_raw/PRJNA1023797/S.bracken_mpa.kreport2_species.txt", "1.rawData/4.species_data/new_raw/species_data_PRJNA1023797.csv")

calculate_frac <- function(datain, dataout) {
  df_abs <- read.csv(datain, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
  species_col <- df_abs[[1]]
  mat_abs     <- df_abs[, -1, drop = FALSE]
  
  col_sums <- colSums(mat_abs, na.rm = TRUE)
  mat_rel <- sweep(mat_abs, 2, col_sums, "/")
  
  df_rel <- cbind(Species = species_col, mat_rel)
  write.csv(df_rel, file = dataout, row.names = FALSE, quote = FALSE)
}

calculate_frac("1.rawData/4.species_data/new_raw/species_data_PRJEB43119.csv","1.rawData/4.species_data/PRJEB43119_new_rela.csv")
calculate_frac("1.rawData/4.species_data/new_raw/species_data_PRJNA397906.csv","1.rawData/4.species_data/PRJNA397906_new_rela.csv")
calculate_frac("1.rawData/4.species_data/new_raw/species_data_PRJNA762360.csv","1.rawData/4.species_data/PRJNA762360_new_rela.csv")
calculate_frac("1.rawData/4.species_data/new_raw/species_data_PRJNA770295.csv","1.rawData/4.species_data/PRJNA770295_new_rela.csv")
calculate_frac("1.rawData/4.species_data/new_raw/species_data_PRJEB22863.csv","1.rawData/4.species_data/PRJEB22863_new_rela.csv")
calculate_frac("1.rawData/4.species_data/new_raw/species_data_PRJNA1023797.csv","1.rawData/4.species_data/PRJNA1023797_new_rela.csv")

#------- 1.2 Filtering low-abundance strains -------
export_species_mean <- function(datain, dataout, threshold ) {
  df_rel <- read.table(datain, header = TRUE, sep = ",", quote = "", check.names = FALSE, stringsAsFactors = FALSE)
  
  full_tax <- df_rel[[1]]
  mat_rel  <- df_rel[, -1, drop = FALSE]
  
  species_names <- sub(".*\\|s__", "", full_tax)
  
  mean_abundance <- rowMeans(mat_rel, na.rm = TRUE)
  
  keep         <- mean_abundance > threshold
  species_kept <- species_names[keep]
  mean_kept    <- mean_abundance[keep]
  
  out_df <- data.frame(
    Species        = species_kept,
    mean_abundance = mean_kept,
    row.names      = NULL,
    stringsAsFactors = FALSE
  )
  
  species <- read.table( "3.association/4meta_species/GT_pro_UHGG_v2_0_1_genomes_all_metadata.tsv",header = TRUE,   sep = "\t", stringsAsFactors = FALSE)
  metadata_subset <- species[, c("Genome", "Genome_accession")]
  merged_df <- merge(out_df, metadata_subset,  by.x = "Species", by.y = "Genome",  all.x = TRUE, all.y = FALSE)
  merged_df$Genome_accession[is.na(merged_df$Genome_accession)] <- merged_df$Species[is.na(merged_df$Genome_accession)]
  # 7. Write CSV
  write.csv(merged_df, dataout, row.names = FALSE, quote = FALSE)
}

export_species_mean("1.rawData/4.species_data/PRJEB43119_relab.tsv", "1.rawData/4.species_data/select_species/PRJEB43119_new_0.00001.csv",threshold = 0.00001)
export_species_mean("1.rawData/4.species_data/PRJNA397906_relab.tsv", "1.rawData/4.species_data/select_species/PRJNA397906_new_0.00001.csv",threshold = 0.00001)
export_species_mean("1.rawData/4.species_data/PRJNA762360_relab.tsv", "1.rawData/4.species_data/select_species/PRJNA762360_new_0.00001.csv",threshold = 0.00001)
export_species_mean("1.rawData/4.species_data/PRJNA770295_relab.tsv", "1.rawData/4.species_data/select_species/PRJNA770295_new_0.00001.csv",threshold = 0.00001)
export_species_mean("1.rawData/4.species_data/PRJEB22863_relab.tsv", "1.rawData/4.species_data/select_species/PRJEB22863_new_0.00001.csv",threshold = 0.00001)
export_species_mean("1.rawData/4.species_data/PRJNA1023797_relab.tsv", "1.rawData/4.species_data/select_species/PRJNA1023797_new_0.00001.csv",threshold = 0.00001)


#------- 2 Processing of KO gene data-------
# The following Perl filtering script was used outside of R to filter KO tables by zero-count and CV thresholds.
# Example usage (run in shell):
# nohup perl filter_zero_cv.pl PRJEB43119_genefamilies_relab_ko.tsv 20 0.1 > PRJEB43119_genefamilies_relab_ko_filter_cv.tsv &
# nohup perl filter_zero_cv.pl PRJNA397906_genefamilies_relab_ko.tsv 20 0.1 > PRJNA397906_genefamilies_relab_ko_filter_cv.tsv &
# nohup perl filter_zero_cv.pl PRJNA762360_genefamilies_relab_ko.tsv 20 0.1 > PRJNA762360_genefamilies_relab_ko_filter_cv.tsv &
# nohup perl filter_zero_cv.pl PRJNA770295_genefamilies_relab_ko.tsv 20 0.1 > PRJNA770295_genefamilies_relab_ko_filter_cv.tsv &  
# nohup perl filter_zero_cv.pl PRJEB22863_genefamilies_relab_ko.tsv 20 0.1 > PRJEB22863_genefamilies_relab_ko_filter_cv.tsv &  
# nohup perl filter_zero_cv.pl PRJNA1023797_genefamilies_relab_ko.tsv 20 0.1 > PRJNA1023797_genefamilies_relab_ko_filter_cv.tsv &


#------- 3 Filtering SNVs in low-abundance strains -------
get_species_snp_count <- function(snp_file) {
  cols <- colnames(fread(snp_file, nrows = 0))
  df <- data.frame(SNP = cols, stringsAsFactors = FALSE)
  df <- df[-1, , drop = FALSE]   # remove sample ID column
  df$species <- str_extract(df$SNP, "^[^|]+")
  as.data.frame(table(df$species))
}

PRJNA770295_species_snp <- get_species_snp_count("1.rawData/3.snp_data/PRJNA770295.csv")
colnames(PRJNA770295_species_snp) <- c("species", "PRJNA770295_snp_number")

PRJNA397906_species_snp <- get_species_snp_count("1.rawData/3.snp_data/PRJNA397906.csv")
colnames(PRJNA397906_species_snp) <- c("species", "PRJNA397906_snp_number")

PRJNA762360_species_snp <- get_species_snp_count("1.rawData/3.snp_data/PRJNA762360.csv")
colnames(PRJNA762360_species_snp) <- c("species", "PRJNA762360_snp_number")

PRJEB22863_species_snp <- get_species_snp_count("1.rawData/3.snp_data/PRJEB22863.csv")
colnames(PRJEB22863_species_snp) <- c("species", "PRJEB22863_snp_number")

# Split projects
get_species_snp_count_split <- function(dir_path) {
  files <- list.files(dir_path, pattern = "\\.csv$", full.names = TRUE)
  all_cols <- unique(unlist(lapply(files, function(f) colnames(fread(f, nrows = 0)))))
  df <- data.frame(SNP = all_cols, stringsAsFactors = FALSE)
  df <- df[-1, , drop = FALSE]
  df$species <- str_extract(df$SNP, "^[^|]+")
  as.data.frame(table(df$species))
}

PRJEB43119_species_snp <- get_species_snp_count_split("1.rawData/3.snp_data/PRJEB43119_split")
colnames(PRJEB43119_species_snp) <- c("species", "PRJEB43119_snp_number")

PRJNA1023797_species_snp <- get_species_snp_count_split("1.rawData/3.snp_data/PRJNA1023797_split")
colnames(PRJNA1023797_species_snp) <- c("species", "PRJNA1023797_snp_number")

# Merge SNV counts across cohorts
species_snp <- Reduce(
  function(x, y) merge(x, y, by = "species", all = TRUE),
  list(
    PRJNA770295_species_snp,
    PRJEB43119_species_snp,
    PRJNA397906_species_snp,
    PRJNA762360_species_snp,
    PRJNA1023797_species_snp,
    PRJEB22863_species_snp
  )
)

species_snp$total_snp <- apply(species_snp[, -1], 1, sum, na.rm = TRUE)

# Add genome (strain) annotation
species_taxonomy_ext <- read_tsv(
  "3.association/4meta_snp/species_taxonomy_ext.tsv",
  col_names = FALSE
)
colnames(species_taxonomy_ext) <- c("GUT_GENOME", "species", "Lineage")

species_snp <- merge(
  species_snp,
  species_taxonomy_ext,
  by = "species"
)

# Determine strain presence across cohorts
# based on species-level abundance filtering
PRJEB43119 <- read.csv("1.rawData/4.species_data/select_species/PRJEB43119_new_0.00001.csv")
PRJNA397906 <- read.csv("1.rawData/4.species_data/select_species/PRJNA397906_new_0.00001.csv")
PRJNA762360 <- read.csv("1.rawData/4.species_data/select_species/PRJNA762360_new_0.00001.csv")
PRJNA770295 <- read.csv("1.rawData/4.species_data/select_species/PRJNA770295_new_0.00001.csv")
PRJEB22863 <- read.csv("1.rawData/4.species_data/select_species/PRJEB22863_new_0.00001.csv")
PRJNA1023797 <- read.csv("1.rawData/4.species_data/select_species/PRJNA1023797_new_0.00001.csv")

union_genomes <- Reduce(
  union,
  list(
    PRJEB43119$Genome_accession,
    PRJNA397906$Genome_accession,
    PRJNA762360$Genome_accession,
    PRJNA770295$Genome_accession,
    PRJEB22863$Genome_accession,
    PRJNA1023797$Genome_accession
  )
)

genome_presence_df <- data.frame(
  GUT_GENOME = union_genomes,
  presence_count = sapply(union_genomes, function(g) {
    sum(
      g %in% PRJEB43119$Genome_accession,
      g %in% PRJNA397906$Genome_accession,
      g %in% PRJNA762360$Genome_accession,
      g %in% PRJNA770295$Genome_accession,
      g %in% PRJEB22863$Genome_accession,
      g %in% PRJNA1023797$Genome_accession
    )
  })
)

# Retain strains detected in >= 3 cohorts
species_snp_kept <- species_snp %>%
  inner_join(genome_presence_df, by = "GUT_GENOME") %>%
  filter(presence_count >= 3)

kept_species <- unique(species_snp_kept$species)

write.table(
  data.frame(species = kept_species),
  file = "3.association/4meta_snp/kept_species_present_in_3plus_cohorts.tsv",
  sep = "\t", quote = FALSE, row.names = FALSE
)

# Filter SNV matrices by retained species
filter_snv_file <- function(input, output, kept_species) {
  hdr <- colnames(fread(input, nrows = 0))
  id_col <- hdr[1]
  snp_cols <- hdr[-1]
  snp_species <- str_replace(snp_cols, "\\|.*$", "")
  keep_cols <- c(id_col, snp_cols[snp_species %in% kept_species])
  dt <- fread(input, select = keep_cols)
  fwrite(dt, output)
}

out_dir <- "1.rawData/3.snp_data/filtered_by_strain_prevalence"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

single_files <- c(
  "PRJNA770295.csv",
  "PRJNA397906.csv",
  "PRJNA762360.csv",
  "PRJEB22863.csv"
)

for (f in single_files) {
  filter_snv_file(
    file.path("1.rawData/3.snp_data", f),
    file.path(out_dir, paste0(gsub("\\.csv$", "", f), "_filtered.csv")),
    kept_species
  )
}

# Filter split SNV files
split_projects <- c("PRJEB43119", "PRJNA1023797")

for (proj in split_projects) {
  in_dir <- file.path("1.rawData/3.snp_data", paste0(proj, "_split"))
  out_sub <- file.path(out_dir, proj)
  dir.create(out_sub, showWarnings = FALSE)
  
  files <- list.files(in_dir, pattern = "\\.csv$", full.names = TRUE)
  for (f in files) {
    filter_snv_file(
      f,
      file.path(out_sub, paste0(basename(f), "_filtered.csv")),
      kept_species
    )
  }
}
