# 13_network
# 2026-01-04
# Wang Haoyi

# ------------ 1_network_Datamerge ------------
library(readr)
library(MMUPHin)

setwd("E:/RFile/GtPro_2025/")
meta <- read.csv("5.clinical/clinical_whole.csv")
rownames(meta) <- meta$id

# KO
candidate_ko <- read.csv("6.model/2.pan_cancer/3.genes/xMarkFinder/Train_candidate_biomarker.csv", row.names = 1)
merged_data <- read.csv("6.model/2.pan_cancer/3.genes/data/Feature_count.csv", row.names = 1)
merged_data <- merged_data[, colnames(candidate_ko)]
ko_meta <- meta[meta$id %in% rownames(merged_data), ]
data <- merged_data[ko_meta$id, ]
data[is.na(data)] <- 0
correct <- adjust_batch(feature_abd = t(data),
                        batch = "study",
                        covariates = c("response_code"),
                        data = ko_meta)
ko_correct <- correct$feature_abd_adj
write.csv(ko_correct, "6.model/0.figures/Fig6/Figure_c/data/ko_correct.csv")

# Strain
candidate_species <- read.csv("6.model/2.pan_cancer/2.species/xMarkFinder/Train_candidate_biomarker.csv", row.names = 1, check.names = FALSE)
merged_data <- read.csv("6.model/2.pan_cancer/2.species/data/Feature_count.csv", row.names = 1, check.names = FALSE)
merged_data <- merged_data[, colnames(candidate_species)]

species_meta <- meta[meta$id %in% rownames(merged_data), ]
data <- merged_data[species_meta$id, , drop = FALSE]
data[is.na(data)] <- 0
if (ncol(merged_data) == 1) {
  species_correct <- t(merged_data)
} else {
  correct <- adjust_batch(
    feature_abd = t(data),
    batch = "study",
    data = species_meta
  )
  species_correct <- correct$feature_abd_adj
}

dic <- read.delim2("E:/RFile/GtPro_2025/1.GtPro/genomes-all_metadata.csv", sep = ',')
rownames(species_correct) <- dic$Lineage[match(rownames(species_correct), dic$Genome)]

fmt_species <- function(x) {
  parts <- strsplit(x, "s__")[[1]]
  species_name <- strsplit(parts[2], " ")[[1]]
  genus_abbrev <- toupper(substr(species_name[1], 1, 1))
  species <- species_name[2]
  paste0(genus_abbrev, ".", species)
}
rownames(species_correct) <- sapply(rownames(species_correct), fmt_species)

write.csv(species_correct, "6.model/0.figures/Fig6/Figure_c/data/species_correct.csv")

# SNV
candidate_snp <- read.csv("6.model/2.pan_cancer/1.snp/xMarkFinder/Train_candidate_biomarker.csv", row.names = 1, check.names = FALSE)
merged_data <- read.csv("6.model/2.pan_cancer/1.snp/data/Feature_count.csv", row.names = 1, check.names = FALSE)
merged_data <- merged_data[, colnames(candidate_snp)]
snp_meta <- meta[meta$id %in% rownames(merged_data), ]
data <- merged_data[snp_meta$id, ]
data[is.na(data)] <- 0
correct <- adjust_batch(feature_abd = t(data),
                        batch = "study",
                        covariates = c("response_code"),
                        data = snp_meta)
snp_correct <- correct$feature_abd_adj
write.csv(snp_correct, "6.model/0.figures/Fig6/Figure_c/data/snp_correct.csv")

# ------------ 2_network_DataProcess ------------
setwd("E:/RFile/GtPro_2025/6.model/0.figures/Fig6/Figure_c/data/")
library(dplyr)
KO <- read.csv("ko_correct.csv", row.names = 1)
Species <- read.csv("species_correct.csv", row.names = 1)
SNP <- read.csv("snp_correct.csv", row.names = 1)

clin <- read.csv("clinical_whole.csv")

Sample <- Reduce(intersect, list(colnames(KO), colnames(Species), colnames(SNP)))
annotation <- data.frame(
  Feature = rownames(KO),
  Type = "KO"
)

annotation <- rbind(annotation, data.frame(
  Feature = rownames(SNP),
  Type = "SNP"
))

annotation <- rbind(annotation, data.frame(
  Feature = rownames(Species),
  Type = "Species"
))

abundance_table <- bind_rows(KO, Species, SNP)
abundance_table <- abundance_table[, Sample]

clin <- clin[clin$id %in% colnames(abundance_table), ]
clin$response_code <- ifelse(clin$response_code == 1, "Patient", "Control")

names(clin)[names(clin) == "response_code"] <- "Group"
names(clin)[names(clin) == "id"] <- "SAMPLE"

clin <- clin[, c("SAMPLE", "Group")]

clin_control <- clin[clin$Group == "Control", ]
clin_response <- clin[clin$Group == "Patient", ]

abundance_t <- as.data.frame(t(abundance_table))
abundance_t$SAMPLE <- rownames(abundance_t)

abundance_table <- merge(abundance_t, clin, by = "SAMPLE")

abundance_control <- abundance_table[abundance_table$SAMPLE %in% clin_control$SAMPLE, ]

abundance_response <- abundance_table[abundance_table$SAMPLE %in% clin_response$SAMPLE, ]

write.csv(abundance_control, file = "abundance_control.csv", row.names = FALSE)
write.csv(abundance_response, file = "abundance_response.csv", row.names = FALSE)
write.csv(annotation, file = "annotation.csv", row.names = FALSE)

# ------------ 3_network_Produce_Graph ------------
library(tidyverse)
library(corrplot)
library(compositions)

setwd("E:/RFile/GtPro_2025/6.model/0.figures/Fig6/Figure_c/data/")

abundance_data <- read.csv(
  "abundance_control.csv",
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

data_mat <- abundance_data %>% select(-SAMPLE, -Group)
clr_data <- data_mat

cor_matrix <- cor(clr_data, method = "kendall", use = "pairwise.complete.obs")
cor_pvalues <- cor.mtest(clr_data, method = "kendall")

cor_pvalues$p <- matrix(cor_pvalues$p,
                        nrow = ncol(data_mat),
                        ncol = ncol(data_mat),
                        dimnames = list(colnames(data_mat), colnames(data_mat))
)

rho_threshold <- 0
p_threshold <- 0.05

feature_names <- colnames(data_mat)

edges <- expand.grid(Feature1 = feature_names, Feature2 = feature_names) %>%
  filter(Feature1 != Feature2) %>%
  mutate(
    Correlation = mapply(function(f1, f2) cor_matrix[match(f1, feature_names), match(f2, feature_names)], Feature1, Feature2),
    P_value = mapply(function(f1, f2) cor_pvalues$p[match(f1, feature_names), match(f2, feature_names)], Feature1, Feature2)
  ) %>%
  filter(abs(Correlation) > rho_threshold, P_value < p_threshold)

edges$color <- ifelse(edges$Correlation > 0, 1, 0)
edges$Weight <- abs(edges$Correlation)

feature_info <- read.csv("annotation.csv",
                         header = TRUE,
                         stringsAsFactors = FALSE,
                         check.names = FALSE
)

nodes <- unique(c(edges$Feature1, edges$Feature2)) %>%
  as.data.frame() %>%
  rename(Node = ".") %>%
  left_join(feature_info, by = c("Node" = "Feature"))

names(nodes)[names(nodes) == "Node"] <- "ID"
nodes$Label <- nodes$ID
write.csv(nodes, "nodes_control.csv", row.names = FALSE)

names(edges)[names(edges) == "Feature1"] <- "Source"
names(edges)[names(edges) == "Feature2"] <- "Target"

levels(edges) <- c(levels(edges), "B.wexlerae")

write.csv(edges, "edges_control.csv", row.names = FALSE)