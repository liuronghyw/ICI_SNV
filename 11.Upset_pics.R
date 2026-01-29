### 11. Visualization of SNVs associated with response and PFS12
### 2026-1-4
### Liao zhijun

#-------1 upset_plot_gene---------
rm(list = ls())

library(UpSetR)
library(tidyverse)
library(grid)

setwd("D:/research_topic/gut_bacteria_SNP/GT_pro")

# Load and filter response SNPs
snp_response <- read.csv("3.association/4meta_snp/all_response_meta_with_agebin_gender_pvalue_0.005_filter_6_3.csv", header = TRUE)
snp_response <- snp_response %>% filter(pvalue_meta < 0.0005) %>% select(Gene_Name)
snp_response$Gene_Name <- str_replace(snp_response$Gene_Name, "_\\d+$", "")

# Load and filter PFS12 SNPs
snp_pfs12 <- read.csv("3.association/4meta_snp/all_pfs_12m_meta_with_agebin_gender_pvalue_0.005_filter_6_3.csv", header = TRUE)
snp_pfs12 <- snp_pfs12 %>% filter(pvalue_meta < 0.0005) %>% select(Gene_Name)
snp_pfs12$Gene_Name <- str_replace(snp_pfs12$Gene_Name, "_\\d+$", "")

# Load KEGG orthology mapping
gene_ko <- read.csv("7.draw/4.1enrich_snp/meta_os_pfs_response_gene_to_ko.txt", 
                    header = TRUE, stringsAsFactors = FALSE, na.strings = "NA")

# Merge SNPs with KEGG IDs
snp_response_merged <- left_join(snp_response, gene_ko, by = c("Gene_Name" = "Symbol"))
snp_pfs12_merged <- left_join(snp_pfs12, gene_ko, by = c("Gene_Name" = "Symbol"))

names(snp_response_merged)[names(snp_response_merged) == "KO_ID"] <- "kegg_id"
names(snp_pfs12_merged)[names(snp_pfs12_merged) == "KO_ID"] <- "kegg_id"

# Extract unique KEGG IDs
snp_response_gene <- snp_response_merged %>%
  select(kegg_id) %>%
  filter(!is.na(kegg_id)) %>%
  distinct()

snp_pfs12_gene <- snp_pfs12_merged %>%
  select(kegg_id) %>%
  filter(!is.na(kegg_id)) %>%
  distinct()

# Load significant KEGG terms
kegg_response <- read.csv("3.association/4meta_gene_ko/all_response_meta_pvalue_fdr_0.1.csv", header = TRUE)
kegg_response <- kegg_response %>% filter(FDR < 0.1) %>% select(ID) %>% distinct()

kegg_pfs12 <- read.csv("3.association/4meta_gene_ko/all_pfs_12m_meta_pvalue_fdr_0.1.csv", header = TRUE)
kegg_pfs12 <- kegg_pfs12 %>% filter(FDR < 0.1) %>% select(ID) %>% distinct()

# Build long format data
all <- data.frame(ID = snp_response_gene$kegg_id, set = "SNP Response")
all <- rbind(all, data.frame(ID = snp_pfs12_gene$kegg_id, set = "SNP PFS12"))
all <- rbind(all, data.frame(ID = kegg_response$ID, set = "KO Response"))
all <- rbind(all, data.frame(ID = kegg_pfs12$ID, set = "KO PFS12"))

# Convert to binary matrix
upset_data <- all %>%
  mutate(value = 1) %>%
  spread(set, value, fill = 0)

write.csv(upset_data, "7.draw/5.1upset/upset_data_gene.csv", row.names = FALSE)

# Set colors
kegg_color <- "#f2a7ad"
snp_color  <- "#7fb3d5"
sets_colors <- c(kegg_color, kegg_color, snp_color, snp_color)

# Generate plot
output_path <- "4.pics_and_tables/F5_correlation_pics/upset_gene.png"
png(filename = output_path, width = 200, height = 150, units = "mm", res = 300)
par(mai = c(0, 1, 0, 0))

upset(
  upset_data,
  sets = c("KO PFS12", "KO Response", "SNP PFS12", "SNP Response"),
  keep.order = TRUE,
  order.by = "freq",
  nsets = 4,
  nintersects = 2000,
  number.angles = 0,
  point.size = 3,
  line.size = 1,
  mainbar.y.label = "Number of Genes",
  main.bar.color = "black",
  matrix.color = "black",
  sets.x.label = "Set size",
  sets.bar.color = sets_colors,
  mb.ratio = c(0.7, 0.3),
  set_size.show = TRUE,
  text.scale = c(2, 2, 1.5, 2, 2, 3),
  shade.color = "red",
  set_size.scale_max = 301
)

dev.off()

#-------2 upset_plot_pathway---------
# Load enriched pathways from SNP analysis
snp_response_all <- read.csv("3.association/5snp_enrich/all_response_meta_all_enriched_Non_bg_genes.csv", header = TRUE)
snp_response_all <- snp_response_all %>% filter(p.adjust < 0.1)

snp_pfs12_all <- read.csv("3.association/5snp_enrich/all_pfs12_meta_all_enriched_Non_bg_genes.csv", header = TRUE)
snp_pfs12_all <- snp_pfs12_all %>% filter(p.adjust < 0.1)

# Load enriched pathways from KEGG analysis
kegg_response_up <- read.csv("3.association/5kegg_enrich/all_up_enriched_Non_bg_genes_fdr_0.1.csv", header = TRUE)
kegg_response_down <- read.csv("3.association/5kegg_enrich/all_down_enriched_Non_bg_genes_fdr_0.1.csv", header = TRUE)
kegg_response_up <- kegg_response_up %>% filter(p.adjust < 0.1)
kegg_response_down <- kegg_response_down %>% filter(p.adjust < 0.1)

kegg_pfs12_up <- read.csv("3.association/5kegg_enrich/pfs12_all_up_enriched_Non_bg_genes_fdr_0.1.csv", header = TRUE)
kegg_pfs12_down <- read.csv("3.association/5kegg_enrich/pfs12_all_down_enriched_Non_bg_genes_fdr_0.1.csv", header = TRUE)
kegg_pfs12_up <- kegg_pfs12_up %>% filter(p.adjust < 0.1)
kegg_pfs12_down <- kegg_pfs12_down %>% filter(p.adjust < 0.1)

kegg_response_all <- bind_rows(kegg_response_up, kegg_response_down)
kegg_pfs12_all <- bind_rows(kegg_pfs12_up, kegg_pfs12_down)

# Build long format data
all <- data.frame(Description = kegg_response_all$Description, set = "KO Response")
all <- rbind(all, data.frame(Description = kegg_pfs12_all$Description, set = "KO PFS12"))
all <- rbind(all, data.frame(Description = snp_response_all$Description, set = "SNP Response"))
all <- rbind(all, data.frame(Description = snp_pfs12_all$Description, set = "SNP PFS12"))

# Convert to binary matrix
upset_data <- all %>%
  mutate(value = 1) %>%
  spread(set, value, fill = 0)

write.csv(upset_data, "7.draw/5.1upset/upset_data_enrichment_pathway.csv", row.names = FALSE)

# Set colors
kegg_color <- "#f2a7ad"
snp_color  <- "#7fb3d5"
sets_colors <- c(kegg_color, kegg_color, snp_color, snp_color)

# Generate plot
output_path <- "4.pics_and_tables/F5_correlation_pics/upset_enrichment_pathway.png"
png(filename = output_path, width = 200, height = 150, units = "mm", res = 300)
par(mai = c(0, 1, 0, 0))

upset(
  upset_data,
  sets = c("KO PFS12", "KO Response", "SNP PFS12", "SNP Response"),
  keep.order = TRUE,
  order.by = "freq",
  nsets = 4,
  nintersects = 2000,
  number.angles = 0,
  point.size = 3,
  line.size = 1,
  mainbar.y.label = "Number of Pathways",
  main.bar.color = "black",
  matrix.color = "black",
  sets.x.label = "Set size",
  sets.bar.color = sets_colors,
  mb.ratio = c(0.7, 0.3),
  set_size.show = TRUE,
  text.scale = c(2, 2, 1.5, 2, 2, 3),
  shade.color = "red",
  set_size.scale_max = 30,
  mainbar.y.max = 15
)

dev.off()