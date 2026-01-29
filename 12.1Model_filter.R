# 12.1Model_filter
# 2026-01-04
# Wang Haoyi

#------1.1_genesfilter-----
library(data.table)

setwd("E:/RFile/GtPro_2025/3.association/1response_gene_ko/")

files <- c(
  "PRJEB22863_response_with_agebin_gender_pvalue.csv",
  "PRJEB43119_response_with_agebin_gender_pvalue.csv",
  "PRJNA397906_response_with_agebin_gender_pvalue.csv",
  "PRJNA762360_response_with_agebin_gender_pvalue.csv",
  "PRJNA770295_response_with_agebin_gender_pvalue.csv",
  "PRJNA1023797_response_with_agebin_gender_pvalue.csv"
)

# Extract and deduplicate ID columns from each file
genes_lists <- lapply(files, function(f) {
  df <- fread(f)
  if (!"ID" %in% colnames(df)) {
    stop(paste("Column 'ID' not found in file:", f))
  }
  unique(df$ID)
})

# Find intersection across all files
common_genes <- Reduce(intersect, genes_lists)
cat("Number of intersecting genes:", length(common_genes), "\n")

# Read one reference file
df <- fread("PRJNA1023797_response_with_agebin_gender_pvalue.csv")

# Keep genes in the intersection
df_common <- df[df$ID %in% common_genes, ]

# Sort by p-value in ascending order
df_common <- df_common[order(df_common$pvalue), ]

# Take top 50 with smallest p-values
top50_genes <- head(df_common, 50)

# Save file containing only IDs
write.table(top50_genes$ID,
            "../../6.model/2.pan_cancer/3.genes/pan_cancer_genes_id.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("Processing complete: Top 50 genes with smallest p-values from intersection saved.\n")

#------1.2_SNVfilter-----
library(data.table)

setwd("E:/RFile/GtPro_2025/3.association/1response_snp/")

files <- c(
  "PRJEB22863_snp_response_with_agebin_gender_pvalue_filter_6_3.csv",
  "PRJEB43119_snp_response_with_agebin_gender_pvalue_filter_6_3.csv",
  "PRJNA397906_snp_response_with_agebin_gender_pvalue_filter_6_3.csv",
  "PRJNA762360_snp_response_with_agebin_gender_pvalue_filter_6_3.csv",
  "PRJNA770295_snp_response_with_agebin_gender_pvalue_filter_6_3.csv",
  "PRJNA1023797_snp_response_with_agebin_gender_pvalue_filter_6_3.csv"
)

# Read and extract SNP column from each file
snp_lists <- lapply(files, function(f) {
  df <- fread(f)
  if (!"SNP" %in% colnames(df)) {
    stop(paste("Column 'SNP' not found in file:", f))
  }
  unique(df$SNP)
})

# Find intersection across all files
common_snps <- Reduce(intersect, snp_lists)
cat("Number of intersecting SNPs:", length(common_snps), "\n")

df <- fread("PRJNA1023797_snp_response_with_agebin_gender_pvalue_filter_6_3.csv")
df_common <- df[df$SNP %in% common_snps, ]
df_common <- df_common[order(df_common$pvalue), ]
top50_snps <- head(df_common, 50)

write.table(top50_snps$SNP, 
            "../../6.model/2.pan_cancer/1.snp/pan_cancer_snp_id.txt", 
            sep = "\t", quote = FALSE, col.names = FALSE, row.names = FALSE)

# ---------1.3_Speciesfilter------
library(data.table)

setwd("E:/RFile/GtPro_2025/3.association/1response_species/")

files <- c(
  "PRJEB22863_response_with_agebin_gender_pvalue_0.00001.csv",
  "PRJEB43119_response_with_agebin_gender_pvalue_0.00001.csv",
  "PRJNA397906_response_with_agebin_gender_pvalue_0.00001.csv",
  "PRJNA762360_response_with_agebin_gender_pvalue_0.00001.csv",
  "PRJNA770295_response_with_agebin_gender_pvalue_0.00001.csv",
  "PRJNA1023797_response_with_agebin_gender_pvalue_0.00001.csv"
)

# Extract and deduplicate species column from each file
species_lists <- lapply(files, function(f) {
  df <- fread(f)
  if (!"species" %in% colnames(df)) {
    stop(paste("Column 'species' not found in file:", f))
  }
  unique(df$species)
})

# Find intersection across all files
common_species <- Reduce(intersect, species_lists)
cat("Number of intersecting species:", length(common_species), "\n")

# Read one reference file
df <- fread("PRJNA1023797_response_with_agebin_gender_pvalue_0.00001.csv")

# Keep only species in the intersection
df_common <- df[df$species %in% common_species, ]

# Sort by p-value in ascending order
df_common <- df_common[order(df_common$pvalue), ]

# Take top 50 with smallest p-values
top50_species <- head(df_common, 50)

# Save species ID column (names only)
write.table(top50_species$species,
            "../../6.model/2.pan_cancer/2.species/pan_cancer_species_id.txt",
            sep = "\t", quote = FALSE, col.names = FALSE, row.names = FALSE)

cat("Processing complete: Top 50 species with smallest p-values from intersection saved.\n")

#-------2 DataProcess----
library(data.table)

setwd("E:/RFile/GtPro_2025")
clinical_raw <- read.csv("5.clinical/clinical_whole.csv")
clinical <- clinical_raw[c('id','response_code',"study")]

colnames(clinical)[colnames(clinical) == "response_code"] <- "Group"
colnames(clinical)[colnames(clinical) == "study"] <- "Cohort"
colnames(clinical)[colnames(clinical) == "id"] <- "SAMPLE"

clinical <- clinical[!is.na(clinical$Group), ]
clinical <- na.omit(clinical)
clinical_id <- clinical$SAMPLE
clinical$Group <- ifelse(clinical$Group == 0, "control", "response")

species_id <- read.delim2("6.model/2.pan_cancer/2.species/pan_cancer_species_id.txt", header = FALSE)

clean_read_delim <- function(file_path, sep = ",") {
  data <- read.delim2(file_path, sep = sep, check.names = FALSE, header = FALSE)
  data_transposed <- as.data.frame(t(data))
  rownames(data_transposed) <- data_transposed[,1]
  data_transposed <- data_transposed[,-1]
  colnames(data_transposed) <- data_transposed[1,]
  data_transposed <- data_transposed[-1,]
  return(data_transposed)
}

merge_feature_tables <- function(file_paths, read_fun = read.delim) {
  Feature_list <- lapply(file_paths, read_fun)
  all_features <- unique(unlist(lapply(Feature_list, colnames)))
  
  Feature_list_filled <- lapply(Feature_list, function(df) {
    missing <- setdiff(all_features, colnames(df))
    if(length(missing) > 0){
      df[, missing] <- 0
    }
    df[, all_features]
  })
  
  Feature_count <- do.call(rbind, Feature_list_filled)
  return(Feature_count)
}

file_paths <- c(
  "4.rawData/4.species_data/PRJEB43119_relab.csv",
  "4.rawData/4.species_data/PRJNA397906_relab.csv",
  "4.rawData/4.species_data/PRJNA762360_relab.csv",
  "4.rawData/4.species_data/PRJNA770295_relab.csv",
  "4.rawData/4.species_data/PRJEB22863_relab.csv",
  "4.rawData/4.species_data/PRJNA1023797_relab.csv"
)

Feature_count <- merge_feature_tables(file_paths, read_fun = clean_read_delim)
Feature_count[is.na(Feature_count)] <- 0
Feature_count <- cbind(SAMPLE = rownames(Feature_count), Feature_count)

clinical <- clinical[clinical$SAMPLE %in% rownames(Feature_count), ]
Feature_count <- Feature_count[Feature_count$SAMPLE %in% clinical$SAMPLE, ]
Feature_count <- Feature_count[, species_id$V1, drop = FALSE]

write.csv(Feature_count, "6.model/2.pan_cancer/2.species/data/Feature_count.csv", 
          row.names = TRUE, col.names = TRUE, quote = FALSE)
write.csv(clinical, "6.model/2.pan_cancer/2.species/data/metadata.csv",
          row.names = FALSE, col.names = TRUE, quote = FALSE)

test_meta <- clinical[clinical$Cohort != "DerosaL_2024", ]
test_feature <- Feature_count[rownames(Feature_count) %in% test_meta$SAMPLE, , drop = FALSE]
rownames(test_meta) <- test_meta$SAMPLE
test_meta <- test_meta[rownames(test_feature), , drop = FALSE]

train_meta <- clinical[clinical$Cohort == "DerosaL_2024", , drop = FALSE]
train_feature <- Feature_count[rownames(Feature_count) %in% train_meta$SAMPLE, , drop = FALSE]
rownames(train_meta) <- train_meta$SAMPLE
train_meta <- train_meta[rownames(train_feature), , drop = FALSE]

write.csv(train_feature, "6.model/2.pan_cancer/2.species/data/train_feature_count.csv",
          row.names = TRUE, col.names = TRUE, quote = FALSE)
write.csv(test_feature, "6.model/2.pan_cancer/2.species/data/test_feature_count.csv",
          row.names = TRUE, col.names = TRUE, quote = FALSE)

write.csv(train_meta, "6.model/2.pan_cancer/2.species/data/train_metadata.csv",
          row.names = TRUE, col.names = TRUE, quote = FALSE)
write.csv(test_meta, "6.model/2.pan_cancer/2.species/data/test_metadata.csv",
          row.names = TRUE, col.names = TRUE, quote = FALSE)

print("Processing complete")