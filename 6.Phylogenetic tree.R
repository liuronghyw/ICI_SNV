### Strain phylogenetic tree
### 2026-1-4
### Liao Zhijun

#-------1 Strain response--------
rm(list = ls())
setwd("D:/research_topic/gut_bacteria_SNP/GT_pro")

library(tidyverse)
library(ggtree)
library(ggtreeExtra)
library(treeio)
library(ggnewscale)
library(vegan)
library(ape)
library(ggforce)
library(ggsci)
library(ggplot2)
library(phyloseq)
library(plyr)
library(dplyr)
library(MicrobiotaProcess)

species_label_size <- 8    
output_tiff_path <- "4.pics_and_tables/F2_Overview_pics/all_species_response_0.00001_fdr0.1.tiff"
output_width_mm <- 380
output_height_mm <- 380
output_dpi <- 300          

# 1. Read clinical data
clin <- read.csv("2.clinical/clinical_whole.csv", check.names = F, row.names = 1)
sample <- as.data.frame(clin[, "response_code"])
rownames(sample) <- rownames(clin)
colnames(sample) <- "response"

# 2. Read meta-analysis results
meta_response <- read.csv("3.association/4meta_species/all_response_meta_with_agebin_gender_pvalue_0.00001_fdr_0.1.csv", header = T, row.names = 1)
meta_response <- meta_response[!grepl("^k__Viruses", rownames(meta_response)), ]
rownames(meta_response) <- sub(".*s__ ?", "", rownames(meta_response))
rownames(meta_response) <- gsub("_", " ", rownames(meta_response))

meta_response_sub <- subset(meta_response, meta_response$FDR < 0.1 & meta_response$het_p > 0.05, drop = T)
meta_response_sub$species <- rownames(meta_response_sub)

PRJEB43119_response <- read.csv("3.association/1response_species/PRJEB43119_response_with_agebin_gender_pvalue_0.00001_fdr.csv", header = T, row.names = 1)
rownames(PRJEB43119_response) <- sub(".*s__ ?", "", rownames(PRJEB43119_response))
rownames(PRJEB43119_response) <- gsub("_", " ", rownames(PRJEB43119_response))

PRJNA397906_response <- read.csv("3.association/1response_species/PRJNA397906_response_with_agebin_gender_pvalue_0.00001_fdr.csv", header = T, row.names = 1)
rownames(PRJNA397906_response) <- sub(".*s__ ?", "", rownames(PRJNA397906_response))
rownames(PRJNA397906_response) <- gsub("_", " ", rownames(PRJNA397906_response))

PRJNA762360_response <- read.csv("3.association/1response_species/PRJNA762360_response_with_agebin_gender_pvalue_0.00001_fdr.csv", header = T, row.names = 1)
rownames(PRJNA762360_response) <- sub(".*s__ ?", "", rownames(PRJNA762360_response))
rownames(PRJNA762360_response) <- gsub("_", " ", rownames(PRJNA762360_response))

PRJNA770295_response <- read.csv("3.association/1response_species/PRJNA770295_response_with_agebin_gender_pvalue_0.00001_fdr.csv", header = T, row.names = 1)
rownames(PRJNA770295_response) <- sub(".*s__ ?", "", rownames(PRJNA770295_response))
rownames(PRJNA770295_response) <- gsub("_", " ", rownames(PRJNA770295_response))

PRJEB22863_response <- read.csv("3.association/1response_species/PRJEB22863_response_with_agebin_gender_pvalue_0.00001_fdr.csv", header = T, row.names = 1)
rownames(PRJEB22863_response) <- sub(".*s__ ?", "", rownames(PRJEB22863_response))
rownames(PRJEB22863_response) <- gsub("_", " ", rownames(PRJEB22863_response))

PRJNA1023797_response <- read.csv("3.association/1response_species/PRJNA1023797_response_with_agebin_gender_pvalue_0.00001_fdr.csv", header = T, row.names = 1)
rownames(PRJNA1023797_response) <- sub(".*s__ ?", "", rownames(PRJNA1023797_response))
rownames(PRJNA1023797_response) <- gsub("_", " ", rownames(PRJNA1023797_response))

# Extract heatmap data
meta_sub2 <- meta_response[meta_response_sub$species, ]
meta_sub2$species <- rownames(meta_sub2)
meta_sub2 <- meta_sub2[, c("species", "effect_meta")]
colnames(meta_sub2)[2] <- "meta"

sig_meta <- meta_response[meta_response_sub$species, ]
sig_meta$species <- rownames(sig_meta)
sig_meta <- sig_meta[, c("species", "FDR")]
colnames(sig_meta)[2] <- "meta"

PRJEB43119_sub2 <- PRJEB43119_response[meta_response_sub$species, ]
PRJEB43119_sub2$species <- rownames(PRJEB43119_sub2)
PRJEB43119_sub2 <- PRJEB43119_sub2[, c("species", "beta")]
colnames(PRJEB43119_sub2)[2] <- "PRJEB43119"
sig_PRJEB43119 <- PRJEB43119_response[meta_response_sub$species, ]
sig_PRJEB43119$species <- rownames(sig_PRJEB43119)
sig_PRJEB43119 <- sig_PRJEB43119[, c("species", "FDR")]
colnames(sig_PRJEB43119)[2] <- "PRJEB43119"

PRJNA397906_sub2 <- PRJNA397906_response[meta_response_sub$species, ]
PRJNA397906_sub2$species <- rownames(PRJNA397906_sub2)
PRJNA397906_sub2 <- PRJNA397906_sub2[, c("species", "beta")]
colnames(PRJNA397906_sub2)[2] <- "PRJNA397906"
sig_PRJNA397906 <- PRJNA397906_response[meta_response_sub$species, ]
sig_PRJNA397906$species <- rownames(sig_PRJNA397906)
sig_PRJNA397906 <- sig_PRJNA397906[, c("species", "FDR")]
colnames(sig_PRJNA397906)[2] <- "PRJNA397906"

PRJNA762360_sub2 <- PRJNA762360_response[meta_response_sub$species, ]
PRJNA762360_sub2$species <- rownames(PRJNA762360_sub2)
PRJNA762360_sub2 <- PRJNA762360_sub2[, c("species", "beta")]
colnames(PRJNA762360_sub2)[2] <- "PRJNA762360"
sig_PRJNA762360 <- PRJNA762360_response[meta_response_sub$species, ]
sig_PRJNA762360$species <- rownames(sig_PRJNA762360)
sig_PRJNA762360 <- sig_PRJNA762360[, c("species", "FDR")]
colnames(sig_PRJNA762360)[2] <- "PRJNA762360"

PRJNA770295_sub2 <- PRJNA770295_response[meta_response_sub$species, ]
PRJNA770295_sub2$species <- rownames(PRJNA770295_sub2)
PRJNA770295_sub2 <- PRJNA770295_sub2[, c("species", "beta")]
colnames(PRJNA770295_sub2)[2] <- "PRJNA770295"
sig_PRJNA770295 <- PRJNA770295_response[meta_response_sub$species, ]
sig_PRJNA770295$species <- rownames(sig_PRJNA770295)
sig_PRJNA770295 <- sig_PRJNA770295[, c("species", "FDR")]
colnames(sig_PRJNA770295)[2] <- "PRJNA770295"

PRJEB22863_sub2 <- PRJEB22863_response[meta_response_sub$species, ]
PRJEB22863_sub2$species <- rownames(PRJEB22863_sub2)
PRJEB22863_sub2 <- PRJEB22863_sub2[, c("species", "beta")]
colnames(PRJEB22863_sub2)[2] <- "PRJEB22863"
sig_PRJEB22863 <- PRJEB22863_response[meta_response_sub$species, ]
sig_PRJEB22863$species <- rownames(sig_PRJEB22863)
sig_PRJEB22863 <- sig_PRJEB22863[, c("species", "FDR")]
colnames(sig_PRJEB22863)[2] <- "PRJEB22863"

PRJNA1023797_sub2 <- PRJNA1023797_response[meta_response_sub$species, ]
PRJNA1023797_sub2$species <- rownames(PRJNA1023797_sub2)
PRJNA1023797_sub2 <- PRJNA1023797_sub2[, c("species", "beta")]
colnames(PRJNA1023797_sub2)[2] <- "PRJNA1023797"
sig_PRJNA1023797 <- PRJNA1023797_response[meta_response_sub$species, ]
sig_PRJNA1023797$species <- rownames(sig_PRJNA1023797)
sig_PRJNA1023797 <- sig_PRJNA1023797[, c("species", "FDR")]
colnames(sig_PRJNA1023797)[2] <- "PRJNA1023797"

# Merge beta and p-value tables
beta <- merge(meta_sub2, PRJEB43119_sub2, by = "species")
beta <- merge(beta, PRJNA397906_sub2, by = "species")
beta <- merge(beta, PRJNA762360_sub2, by = "species")
beta <- merge(beta, PRJNA770295_sub2, by = "species")
beta <- merge(beta, PRJEB22863_sub2, by = "species")
beta <- merge(beta, PRJNA1023797_sub2, by = "species")
rownames(beta) <- beta$species
beta <- beta[, -1]

P_value <- merge(sig_meta, sig_PRJEB43119, by = "species")
P_value <- merge(P_value, sig_PRJNA397906, by = "species")
P_value <- merge(P_value, sig_PRJNA762360, by = "species")
P_value <- merge(P_value, sig_PRJNA770295, by = "species")
P_value <- merge(P_value, sig_PRJEB22863, by = "species")
P_value <- merge(P_value, sig_PRJNA1023797, by = "species")
rownames(P_value) <- P_value$species
P_value <- P_value[, -1]

# 3. Read and merge species abundance data
species_PRJNA397906 <- read.table("1.rawData/4.species_data/PRJNA397906_relab.tsv", header = TRUE, sep = ",", stringsAsFactors = FALSE, quote = "")
species_PRJNA770295 <- read.table("1.rawData/4.species_data/PRJNA770295_relab.tsv", header = TRUE, sep = ",", stringsAsFactors = FALSE, quote = "")
species_PRJEB43119 <- read.table("1.rawData/4.species_data/PRJEB43119_relab.tsv", header = TRUE, sep = ",", stringsAsFactors = FALSE, quote = "")
species_PRJNA762360 <- read.table("1.rawData/4.species_data/PRJNA762360_relab.tsv", header = TRUE, sep = ",", stringsAsFactors = FALSE, quote = "")
species_PRJEB22863 <- read.table("1.rawData/4.species_data/PRJEB22863_relab.tsv", header = TRUE, sep = ",", stringsAsFactors = FALSE, quote = "")
species_PRJNA1023797 <- read.table("1.rawData/4.species_data/PRJNA1023797_relab.tsv", header = TRUE, sep = ",", stringsAsFactors = FALSE, quote = "")

species_merged_data <- Reduce(function(x, y) merge(x, y, by = "Genome", all = TRUE),
                              list(species_PRJNA397906, species_PRJNA770295, species_PRJEB43119, species_PRJNA762360, species_PRJEB22863, species_PRJNA1023797))

rownames(species_merged_data) <- species_merged_data$Genome
rownames(species_merged_data) <- sub(".*s__ ?", "", rownames(species_merged_data))

rela <- species_merged_data[, -1]
rela[is.na(rela)] <- 0
rownames(rela) <- gsub("_", " ", rownames(rela))

species_use <- intersect(meta_response_sub$species, rownames(rela))
sample_use <- intersect(rownames(sample), colnames(rela))
otu <- rela[species_use, sample_use, drop = FALSE]

# 4. Read taxonomy data
meta_response_type <- read.table("3.association/4meta_species/GT_pro_UHGG_v2_0_1_genomes_all_metadata.tsv", header = TRUE, sep = "\t", stringsAsFactors = FALSE)
meta_response_type$species <- sub("(k__[^|]+)\\|k__[^|]+", "\\1", meta_response_type$Lineage)

taxa <- meta_response_type %>%
  separate(Lineage, into = c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"), 
           sep = ";", fill = "right") %>%
  mutate(across(c(Kingdom, Phylum, Class, Order, Family, Genus, Species), 
                ~ sub("^[dpcofgs]__", "", .)))

taxa <- taxa %>% select(Genome, Kingdom, Phylum, Class, Order, Family, Genus, Species)
taxa <- taxa %>% distinct(Species, .keep_all = TRUE)
rownames(taxa) <- taxa$Genome
taxa <- taxa[rownames(otu), ]
taxa$Genome <- NULL 

library(stringr)

abbreviate_species <- function(x) {
  case_when(
    str_detect(x, "^[A-Za-z]+_[A-Za-z]+\\s") ~ 
      str_replace(x,
                  "^([A-Za-z])(?:[A-Za-z]*_)([A-Za-z])[A-Za-z]*\\s+(.*)$",
                  "\\1_\\2.\\3"),
    TRUE ~ str_replace(x,
                       "^([A-Za-z])[A-Za-z]*\\s+(.*)$",
                       "\\1.\\2")
  )
}

rownames(taxa) <- taxa$Species
rownames(taxa) <- abbreviate_species(rownames(taxa))

species_name <- read.table("3.association/4meta_species/GT_pro_UHGG_v2_0_1_genomes_all_metadata.tsv", header = TRUE, sep = "\t", stringsAsFactors = FALSE)
metadata_subset <- species_name[, c("Genome", "Lineage")]

otu <- otu %>% as.data.frame() %>% rownames_to_column(var = "species") %>% left_join(metadata_subset, by = c("species" = "Genome"))
otu <- otu %>%
  separate(Lineage, into = c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"), 
           sep = ";", fill = "right") %>%
  mutate(across(c(Kingdom, Phylum, Class, Order, Family, Genus, Species), 
                ~ sub("^[dpcofgs]__", "", .))) %>%
  mutate(species = Species)

beta <- beta %>% as.data.frame() %>% rownames_to_column(var = "species") %>% left_join(metadata_subset, by = c("species" = "Genome"))
beta <- beta %>%
  separate(Lineage, into = c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus, Species"), 
           sep = ";", fill = "right") %>%
  mutate(across(c(Kingdom, Phylum, Class, Order, Family, Genus, Species), 
                ~ sub("^[dpcofgs]__", "", .))) %>%
  mutate(species = Species)

P_value <- P_value %>% as.data.frame() %>% rownames_to_column(var = "species") %>% left_join(metadata_subset, by = c("species" = "Genome"))
P_value <- P_value %>%
  separate(Lineage, into = c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"), 
           sep = ";", fill = "right") %>%
  mutate(across(c(Kingdom, Phylum, Class, Order, Family, Genus, Species), 
                ~ sub("^[dpcofgs]__", "", .))) %>%
  mutate(species = Species)

rownames(otu) <- otu$species
rownames(beta) <- beta$species
rownames(P_value) <- P_value$species

rownames(otu) <- abbreviate_species(rownames(otu))
rownames(beta) <- abbreviate_species(rownames(beta))
rownames(P_value) <- abbreviate_species(rownames(P_value))

# 5. Build phyloseq object
detach("package:MicrobiotaProcess")
otu <- otu[, -c(1, (ncol(otu)-6):ncol(otu))]
beta <- beta[, -c(1, (ncol(beta)-6):ncol(beta))]
P_value <- P_value[, -c(1, (ncol(P_value)-6):ncol(P_value))]

ps <- phyloseq(sample_data(sample),
               otu_table(as.matrix(otu), taxa_are_rows = TRUE),
               tax_table(as.matrix(taxa)))

all(colnames(otu_table(ps)) %in% rownames(sample_data(ps)))
all(rownames(otu_table(ps)) %in% rownames(tax_table(ps)))

library(MicrobiotaProcess)
df <- ps %>% as.MPSE()
taxa.tree <- df %>% mp_extract_tree(type = "taxatree")

# Base tree plot
p <- ggtree(
  taxa.tree,
  layout = "fan",
  size = 0.3,
  open.angle = 105
) +
  geom_point(
    data = td_filter(!isTip),
    fill = "white",
    size = 1,
    shape = 21
  ) +
  geom_tiplab(
    aes(label = paste0("italic('", label, "')")),
    size = species_label_size,
    offset = 14,
    parse = TRUE
  ) +
  geom_hilight(
    data = td_filter(nodeClass == "Class"),
    mapping = aes(node = node, fill = label)
  ) +
  scale_fill_manual(
    values = c("#d6a01d","#eea6b7", "#1e9eb3",  "#983680"),
    name = "Class"
  ) +
  ggnewscale::new_scale("fill") +
  xlim(0, 25) +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 20),
    legend.text = element_text(size = 19),
    legend.key.size = unit(0.4, "cm"),
    legend.box.spacing = unit(0.1, "cm"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.line.x = element_blank()
  )

# 6. Prepare data for individual cohorts
beta_sub <- beta
beta_sub$species <- rownames(beta_sub)

beta_meta <- data.frame(beta_sub[, c("species", "meta")]); beta_meta <- data.frame(beta_meta[, -1]); rownames(beta_meta) <- rownames(beta_sub); colnames(beta_meta) <- "meta"
beta_PRJNA397906 <- data.frame(beta_sub[, c("species", "PRJNA397906")]); beta_PRJNA397906 <- data.frame(beta_PRJNA397906[, -1]); rownames(beta_PRJNA397906) <- rownames(beta_sub); colnames(beta_PRJNA397906) <- "PRJNA397906"
beta_PRJNA770295 <- data.frame(beta_sub[, c("species", "PRJNA770295")]); beta_PRJNA770295 <- data.frame(beta_PRJNA770295[, -1]); rownames(beta_PRJNA770295) <- rownames(beta_sub); colnames(beta_PRJNA770295) <- "PRJNA770295"
beta_PRJEB43119  <- data.frame(beta_sub[, c("species", "PRJEB43119")]);  beta_PRJEB43119  <- data.frame(beta_PRJEB43119[, -1]);  rownames(beta_PRJEB43119)  <- rownames(beta_sub); colnames(beta_PRJEB43119)  <- "PRJEB43119"
beta_PRJNA762360 <- data.frame(beta_sub[, c("species", "PRJNA762360")]); beta_PRJNA762360 <- data.frame(beta_PRJNA762360[, -1]); rownames(beta_PRJNA762360) <- rownames(beta_sub); colnames(beta_PRJNA762360) <- "PRJNA762360"
beta_PRJEB22863  <- data.frame(beta_sub[, c("species", "PRJEB22863")]);  beta_PRJEB22863  <- data.frame(beta_PRJEB22863[, -1]);  rownames(beta_PRJEB22863)  <- rownames(beta_sub); colnames(beta_PRJEB22863)  <- "PRJEB22863"
beta_PRJNA1023797<- data.frame(beta_sub[, c("species", "PRJNA1023797")]);beta_PRJNA1023797<- data.frame(beta_PRJNA1023797[, -1]);rownames(beta_PRJNA1023797)<-rownames(beta_sub);colnames(beta_PRJNA1023797)<-"PRJNA1023797"

P_value_sub <- P_value %>%
  rownames_to_column(var = "RowName") %>%
  pivot_longer(cols = -RowName, names_to = "ColName", values_to = "Value")
P_value_sub$ColName <- factor(P_value_sub$ColName, levels = c("meta", "PRJEB43119", "PRJNA397906", "PRJNA762360", "PRJNA770295", "PRJEB22863", "PRJNA1023797"))

p_meta <- subset(P_value_sub, ColName == "meta")
p_PRJNA397906 <- subset(P_value_sub, ColName == "PRJNA397906")
p_PRJNA770295 <- subset(P_value_sub, ColName == "PRJNA770295")
p_PRJEB43119  <- subset(P_value_sub, ColName == "PRJEB43119")
p_PRJNA762360 <- subset(P_value_sub, ColName == "PRJNA762360")
p_PRJEB22863  <- subset(P_value_sub, ColName == "PRJEB22863")
p_PRJNA1023797<- subset(P_value_sub, ColName == "PRJNA1023797")

# Rename columns for display
colnames(beta_meta)        <- "Meta"
colnames(beta_PRJNA397906) <- "FrankelAE_2017"
colnames(beta_PRJNA770295) <- " SpencerCN_2021 "
colnames(beta_PRJEB43119)  <- "LeeKA_2022"
colnames(beta_PRJNA762360) <- " McCullochJA_2022 "
colnames(beta_PRJEB22863)  <- "RoutyB_2018"
colnames(beta_PRJNA1023797)<- "DerosaL_2024"

p_meta$ColName        <- "Meta"
p_PRJNA397906$ColName <- "FrankelAE_2017"
p_PRJNA770295$ColName <- " SpencerCN_2021 "
p_PRJEB43119$ColName  <- "LeeKA_2022"
p_PRJNA762360$ColName <- " McCullochJA_2022 "
p_PRJEB22863$ColName  <- "RoutyB_2018"
p_PRJNA1023797$ColName <- "DerosaL_2024"

orig_map <- p$mapping

# 1) FrankelAE_2017 (PRJNA397906) - offset = 0
p2 <- gheatmap(p, beta_PRJNA397906,
               offset = 0, width = 0.2,
               colnames_angle = 90,
               color = "black", font.size = 8,
               colnames_position = "bottom",
               colnames_offset_y = 0.35, hjust = 0.97, colnames_offset_x = 0)

if ("data.frame" %in% class(p2$mapping)) p2$mapping <- orig_map

p2 <- p2 +
  scale_fill_gradientn(colors = c("#2775b6", "white", "#ee3f4d"),
                       values = scales::rescale(c(-1, 0, 1)),
                       limits = c(-1, 1),
                       breaks = c(-1, 0, 1),
                       labels = c("-1", "0", "1"),
                       na.value = "#dbdbdb") +
  labs(fill = "β value") +
  theme(legend.title = element_text(size = 15),
        axis.text.x = element_text(face = "bold", size = 15)) +
  geom_fruit(data = p_PRJNA397906 %>%
               mutate(text = case_when(
                 Value < 0.01 ~ "★",
                 Value < 0.05  ~ "☆",
                 Value < 0.1   ~ "*",
                 TRUE ~ " "
               )),
             geom = geom_text,
             mapping = aes(y = RowName, x = ColName, label = text),
             inherit.aes = FALSE,
             color = "black", size = 8, pwidth = 0.15, offset = 0.09) +
  scale_alpha_continuous(guide = NULL)

p2 <- p2 + ggnewscale::new_scale_fill()

# 2) McCullochJA_2022 (PRJNA762360) - offset = 1.8
p3 <- gheatmap(p2, beta_PRJNA762360,
               offset = 1.8, width = 0.2,
               colnames_angle = 90,
               color = "black", font.size = 8,
               colnames_position = "bottom",
               colnames_offset_y = 0.3, hjust = 0.91, colnames_offset_x = 0)

if ("data.frame" %in% class(p3$mapping)) p3$mapping <- orig_map

p3 <- p3 +
  scale_fill_gradientn(colors = c("#2775b6", "white", "#ee3f4d"),
                       values = scales::rescale(c(-1, 0, 1)),
                       limits = c(-1, 1),
                       breaks = c(-1, 0, 1),
                       labels = c("-1", "0", "1"),
                       na.value = "#dbdbdb", guide = "none") +
  labs(fill = "β value") +
  geom_fruit(data = p_PRJNA762360 %>%
               mutate(text = case_when(
                 Value < 0.01 ~ "★",
                 Value < 0.05  ~ "☆",
                 Value < 0.1   ~ "*",
                 TRUE ~ " "
               )),
             geom = geom_text,
             mapping = aes(y = RowName, x = ColName, label = text),
             inherit.aes = FALSE,
             color = "black", size = 8, pwidth = 0.35, offset = 0.11) +
  scale_alpha_continuous(guide = NULL)

p3 <- p3 + ggnewscale::new_scale_fill()

# 3) SpencerCN_2021 (PRJNA770295) - offset = 3.6
p4 <- gheatmap(p3, beta_PRJNA770295,
               offset = 3.6, width = 0.2,
               colnames_angle = 90,
               color = "black", font.size = 8,
               colnames_position = "bottom",
               colnames_offset_y = 0.35, hjust = 0.91, colnames_offset_x = 0)

if ("data.frame" %in% class(p4$mapping)) p4$mapping <- orig_map

p4 <- p4 +
  scale_fill_gradientn(colors = c("#2775b6", "white", "#ee3f4d"),
                       values = scales::rescale(c(-1, 0, 1)),
                       limits = c(-1, 1),
                       breaks = c(-1, 0, 1),
                       labels = c("-1", "0", "1"),
                       na.value = "#dbdbdb", guide = "none") +
  labs(fill = "β value") +
  geom_fruit(data = p_PRJNA770295 %>%
               mutate(text = case_when(
                 Value < 0.01 ~ "★",
                 Value < 0.05  ~ "☆",
                 Value < 0.1   ~ "*",
                 TRUE ~ " "
               )),
             geom = geom_text,
             mapping = aes(y = RowName, x = ColName, label = text),
             inherit.aes = FALSE,
             color = "black", size = 8, pwidth = 0.35, offset = 0.12) +
  scale_alpha_continuous(guide = NULL) +
  theme(plot.margin = unit(c(0, 0, 0, 0), "cm"))

p4 <- p4 + ggnewscale::new_scale_fill()

# 4) LeeKA_2022 (PRJEB43119) - offset = 5.4
p5 <- gheatmap(p4, beta_PRJEB43119,
               offset = 5.4, width = 0.2,
               colnames_angle = 90,
               color = "black", font.size = 8,
               colnames_position = "bottom",
               colnames_offset_y = 0.35, hjust = 0.91, colnames_offset_x = 0)

if ("data.frame" %in% class(p5$mapping)) p5$mapping <- orig_map

p5 <- p5 +
  scale_fill_gradientn(colors = c("#2775b6", "white", "#ee3f4d"),
                       values = scales::rescale(c(-1, 0, 1)),
                       limits = c(-1, 1),
                       breaks = c(-1, 0, 1),
                       labels = c("-1", "0", "1"),
                       na.value = "#dbdbdb", guide = "none") +
  labs(fill = "β value") +
  geom_fruit(data = p_PRJEB43119 %>%
               mutate(text = case_when(
                 Value < 0.01 ~ "★",
                 Value < 0.05  ~ "☆",
                 Value < 0.1   ~ "*",
                 TRUE ~ " "
               )),
             geom = geom_text,
             mapping = aes(y = RowName, x = ColName, label = text),
             inherit.aes = FALSE,
             color = "black", size = 8, pwidth = 0.35, offset = 0.12) +
  scale_alpha_continuous(guide = NULL) +
  theme(plot.margin = unit(c(0, 0, 0, 0), "cm"))

p5 <- p5 + ggnewscale::new_scale_fill()

# 5) RoutyB_2018 (PRJEB22863) - offset = 7.2
p6 <- gheatmap(p5, beta_PRJEB22863,
               offset = 7.2, width = 0.2,
               colnames_angle = 90,
               color = "black", font.size = 8,
               colnames_position = "bottom",
               colnames_offset_y = 0.35, hjust = 0.91, colnames_offset_x = 0)

if ("data.frame" %in% class(p6$mapping)) p6$mapping <- orig_map

p6 <- p6 +
  scale_fill_gradientn(colors = c("#2775b6", "white", "#ee3f4d"),
                       values = scales::rescale(c(-1, 0, 1)),
                       limits = c(-1, 1),
                       breaks = c(-1, 0, 1),
                       labels = c("-1", "0", "1"),
                       na.value = "#dbdbdb", guide = "none") +
  labs(fill = "β value") +
  geom_fruit(data = p_PRJEB22863 %>%
               mutate(text = case_when(
                 Value < 0.01 ~ "★",
                 Value < 0.05 ~ "☆",
                 Value < 0.1  ~ "*",
                 TRUE ~ " "
               )),
             geom = geom_text,
             mapping = aes(y = RowName, x = ColName, label = text),
             inherit.aes = FALSE,
             color = "black", size = 8, pwidth = 0.35, offset = 0.12) +
  scale_alpha_continuous(guide = NULL) +
  theme(plot.margin = unit(c(0, 0, 0, 0), "cm"),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.line.x = element_blank())

p6 <- p6 + ggnewscale::new_scale_fill()

# 6) DerosaL_2024 (PRJNA1023797) - offset = 9.0
p7 <- gheatmap(p6, beta_PRJNA1023797,
               offset = 9.0, width = 0.2,
               colnames_angle = 90,
               color = "black", font.size = 8,
               colnames_position = "bottom",
               colnames_offset_y = 0.35, hjust = 0.91, colnames_offset_x = 0)

if ("data.frame" %in% class(p7$mapping)) p7$mapping <- orig_map

p7 <- p7 +
  scale_fill_gradientn(colors = c("#2775b6", "white", "#ee3f4d"),
                       values = scales::rescale(c(-1, 0, 1)),
                       limits = c(-1, 1),
                       breaks = c(-1, 0, 1),
                       labels = c("-1", "0", "1"),
                       na.value = "#dbdbdb", guide = "none") +
  labs(fill = "β value") +
  geom_fruit(data = p_PRJNA1023797 %>%
               mutate(text = case_when(
                 Value < 0.01 ~ "★",
                 Value < 0.05 ~ "☆",
                 Value < 0.1  ~ "*",
                 TRUE ~ " "
               )),
             geom = geom_text,
             mapping = aes(y = RowName, x = ColName, label = text),
             inherit.aes = FALSE,
             color = "black", size = 8, pwidth = 0.35, offset = 0.10) +
  scale_alpha_continuous(guide = NULL) +
  theme(plot.margin = unit(c(0, 0, 0, 0), "cm"),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.line.x = element_blank())

p7 <- p7 + ggnewscale::new_scale_fill()

# 7) Meta - offset = 10.8
p8 <- gheatmap(p7, beta_meta,
               offset = 10.8, width = 0.2,
               colnames_angle = 90,
               color = "black", font.size = 8,
               colnames_position = "bottom",
               colnames_offset_y = 0.40, hjust = 0.91, colnames_offset_x = 0)

if ("data.frame" %in% class(p8$mapping)) p8$mapping <- orig_map

p8 <- p8 +
  scale_fill_gradientn(colors = c("#2775b6", "white", "#ee3f4d"),
                       values = scales::rescale(c(-1, 0, 1)),
                       limits = c(-1, 1),
                       breaks = c(-1, 0, 1),
                       labels = c("-1", "0", "1"),
                       na.value = "#dbdbdb", guide = "none") +
  labs(fill = "β value") +
  geom_fruit(data = p_meta %>%
               mutate(text = case_when(
                 Value < 0.01 ~ "★",
                 Value < 0.05 ~ "☆",
                 Value < 0.1  ~ "*",
                 TRUE ~ " "
               )),
             geom = geom_text,
             mapping = aes(y = RowName, x = ColName, label = text),
             inherit.aes = FALSE,
             color = "black", size = 8, pwidth = 0.35, offset = 0.10) +
  scale_alpha_continuous(guide = NULL) +
  theme(plot.margin = unit(c(0, 0, 0, 0), "cm"),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.line.x = element_blank())

p8 <- p8 + ggnewscale::new_scale_fill()

# Adjust legend position
p8 <- p8 + theme(legend.position = c(0.76, 0.17), legend.direction = "vertical", legend.box = "vertical", legend.title = element_text(size = 28), legend.text = element_text(size = 26))

ggsave(filename = "4.pics_and_tables/F2_Overview_pics/all_species_response_0.00001_fdr0.1.tiff",
       plot = p8, width = 390, height = 370, units = "mm", dpi = 300, bg = "transparent", device = "tiff")

#-------2 Strain pfs12--------
species_label_size <- 8
output_tiff_path <- "4.pics_and_tables/F2_Overview_pics/all_species_pfs12_0.00001_fdr0.1.tiff"
output_width_mm <- 420
output_height_mm <- 370
output_dpi <- 300

# 1. Read clinical data
clin <- read.csv("2.clinical/clinical_whole.csv", check.names = F, row.names = 1)
sample <- as.data.frame(clin[, "pfs_12_months"])
rownames(sample) <- rownames(clin)
colnames(sample) <- "pfs_12_months"

# 2. Read meta-analysis results
meta_response <- read.csv("3.association/4meta_species/all_pfs12_meta_with_agebin_gender_pvalue_0.00001_fdr_0.1.csv", header = T, row.names = 1)
meta_response <- meta_response[!grepl("^k__Viruses", rownames(meta_response)), ]
rownames(meta_response) <- sub(".*s__ ?", "", rownames(meta_response))
rownames(meta_response) <- gsub("_", " ", rownames(meta_response))

meta_response_sub <- subset(meta_response, meta_response$FDR < 0.1 & meta_response$het_p > 0.05, drop = T)
meta_response_sub$species <- rownames(meta_response_sub)

PRJEB43119_response <- read.csv("3.association/3others_species/PRJEB43119_pfs12_with_agebin_gender_pvalue_fdr.csv", header = T, row.names = 1)
rownames(PRJEB43119_response) <- sub(".*s__ ?", "", rownames(PRJEB43119_response))
rownames(PRJEB43119_response) <- gsub("_", " ", rownames(PRJEB43119_response))

PRJNA762360_response <- read.csv("3.association/3others_species/PRJNA762360_pfs12_with_agebin_gender_pvalue_fdr.csv", header = T, row.names = 1)
rownames(PRJNA762360_response) <- sub(".*s__ ?", "", rownames(PRJNA762360_response))
rownames(PRJNA762360_response) <- gsub("_", " ", rownames(PRJNA762360_response))

PRJNA770295_response <- read.csv("3.association/3others_species/PRJNA770295_pfs12_with_agebin_gender_pvalue_fdr.csv", header = T, row.names = 1)
rownames(PRJNA770295_response) <- sub(".*s__ ?", "", rownames(PRJNA770295_response))
rownames(PRJNA770295_response) <- gsub("_", " ", rownames(PRJNA770295_response))

PRJNA1023797_response <- read.csv("3.association/3others_species/PRJNA1023797_pfs12_with_agebin_gender_pvalue_fdr.csv", header = T, row.names = 1)
rownames(PRJNA1023797_response) <- sub(".*s__ ?", "", rownames(PRJNA1023797_response))
rownames(PRJNA1023797_response) <- gsub("_", " ", rownames(PRJNA1023797_response))

# Extract heatmap data
meta_sub2 <- meta_response[meta_response_sub$species, ]
meta_sub2$species <- rownames(meta_sub2)
meta_sub2 <- meta_sub2[, c("species", "effect_meta")]
colnames(meta_sub2)[2] <- "meta"

sig_meta <- meta_response[meta_response_sub$species, ]
sig_meta$species <- rownames(sig_meta)
sig_meta <- sig_meta[, c("species", "FDR")]
colnames(sig_meta)[2] <- "meta"

PRJEB43119_sub2 <- PRJEB43119_response[meta_response_sub$species, ]
PRJEB43119_sub2$species <- rownames(PRJEB43119_sub2)
PRJEB43119_sub2 <- PRJEB43119_sub2[, c("species", "beta")]
colnames(PRJEB43119_sub2)[2] <- "PRJEB43119"
sig_PRJEB43119 <- PRJEB43119_response[meta_response_sub$species, ]
sig_PRJEB43119$species <- rownames(sig_PRJEB43119)
sig_PRJEB43119 <- sig_PRJEB43119[, c("species", "FDR")]
colnames(sig_PRJEB43119)[2] <- "PRJEB43119"

PRJNA762360_sub2 <- PRJNA762360_response[meta_response_sub$species, ]
PRJNA762360_sub2$species <- rownames(PRJNA762360_sub2)
PRJNA762360_sub2 <- PRJNA762360_sub2[, c("species", "beta")]
colnames(PRJNA762360_sub2)[2] <- "PRJNA762360"
sig_PRJNA762360 <- PRJNA762360_response[meta_response_sub$species, ]
sig_PRJNA762360$species <- rownames(sig_PRJNA762360)
sig_PRJNA762360 <- sig_PRJNA762360[, c("species", "FDR")]
colnames(sig_PRJNA762360)[2] <- "PRJNA762360"

PRJNA770295_sub2 <- PRJNA770295_response[meta_response_sub$species, ]
PRJNA770295_sub2$species <- rownames(PRJNA770295_sub2)
PRJNA770295_sub2 <- PRJNA770295_sub2[, c("species", "beta")]
colnames(PRJNA770295_sub2)[2] <- "PRJNA770295"
sig_PRJNA770295 <- PRJNA770295_response[meta_response_sub$species, ]
sig_PRJNA770295$species <- rownames(sig_PRJNA770295)
sig_PRJNA770295 <- sig_PRJNA770295[, c("species", "FDR")]
colnames(sig_PRJNA770295)[2] <- "PRJNA770295"

PRJNA1023797_sub2 <- PRJNA1023797_response[meta_response_sub$species, ]
PRJNA1023797_sub2$species <- rownames(PRJNA1023797_sub2)
PRJNA1023797_sub2 <- PRJNA1023797_sub2[, c("species", "beta")]
colnames(PRJNA1023797_sub2)[2] <- "PRJNA1023797"
sig_PRJNA1023797 <- PRJNA1023797_response[meta_response_sub$species, ]
sig_PRJNA1023797$species <- rownames(sig_PRJNA1023797)
sig_PRJNA1023797 <- sig_PRJNA1023797[, c("species", "FDR")]
colnames(sig_PRJNA1023797)[2] <- "PRJNA1023797"

# Merge beta and p-value tables
beta <- merge(meta_sub2, PRJEB43119_sub2, by = "species")
beta <- merge(beta, PRJNA762360_sub2, by = "species")
beta <- merge(beta, PRJNA770295_sub2, by = "species")
beta <- merge(beta, PRJNA1023797_sub2, by = "species")
rownames(beta) <- beta$species
beta <- beta[, -1]

P_value <- merge(sig_meta, sig_PRJEB43119, by = "species")
P_value <- merge(P_value, sig_PRJNA762360, by = "species")
P_value <- merge(P_value, sig_PRJNA770295, by = "species")
P_value <- merge(P_value, sig_PRJNA1023797, by = "species")
rownames(P_value) <- P_value$species
P_value <- P_value[, -1]

# 3. Read and merge species abundance data
species_PRJNA770295 <- read.table("1.rawData/4.species_data/PRJNA770295_relab.tsv", header = TRUE, sep = ",", stringsAsFactors = FALSE, quote = "")
species_PRJEB43119 <- read.table("1.rawData/4.species_data/PRJEB43119_relab.tsv", header = TRUE, sep = ",", stringsAsFactors = FALSE, quote = "")
species_PRJNA762360 <- read.table("1.rawData/4.species_data/PRJNA762360_relab.tsv", header = TRUE, sep = ",", stringsAsFactors = FALSE, quote = "")
species_PRJNA1023797 <- read.table("1.rawData/4.species_data/PRJNA1023797_relab.tsv", header = TRUE, sep = ",", stringsAsFactors = FALSE, quote = "")

species_merged_data <- Reduce(function(x, y) merge(x, y, by = "Genome", all = TRUE),
                              list(species_PRJNA770295, species_PRJEB43119, species_PRJNA762360, species_PRJNA1023797))

rownames(species_merged_data) <- species_merged_data$Genome
rownames(species_merged_data) <- sub(".*s__ ?", "", rownames(species_merged_data))

rela <- species_merged_data[, -1]
rela[is.na(rela)] <- 0
rownames(rela) <- gsub("_", " ", rownames(rela))

species_use <- intersect(meta_response_sub$species, rownames(rela))
sample_use <- intersect(rownames(sample), colnames(rela))
otu <- rela[species_use, sample_use, drop = FALSE]

# 4. Read taxonomy data
meta_response_type <- read.table("3.association/4meta_species/GT_pro_UHGG_v2_0_1_genomes_all_metadata.tsv", header = TRUE, sep = "\t", stringsAsFactors = FALSE)
meta_response_type$species <- sub("(k__[^|]+)\\|k__[^|]+", "\\1", meta_response_type$Lineage)

taxa <- meta_response_type %>%
  separate(Lineage, into = c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"), 
           sep = ";", fill = "right") %>%
  mutate(across(c(Kingdom, Phylum, Class, Order, Family, Genus, Species), 
                ~ sub("^[dpcofgs]__", "", .)))

taxa <- taxa %>% select(Genome, Kingdom, Phylum, Class, Order, Family, Genus, Species)
taxa <- taxa %>% distinct(Species, .keep_all = TRUE)
rownames(taxa) <- taxa$Genome
taxa <- taxa[rownames(otu), ]
taxa$Genome <- NULL 

abbreviate_species <- function(x) {
  case_when(
    str_detect(x, "^[A-Za-z]+_[A-Za-z]+\\s") ~ 
      str_replace(x,
                  "^([A-Za-z])(?:[A-Za-z]*_)([A-Za-z])[A-Za-z]*\\s+(.*)$",
                  "\\1_\\2.\\3"),
    TRUE ~ str_replace(x,
                       "^([A-Za-z])[A-Za-z]*\\s+(.*)$",
                       "\\1.\\2")
  )
}

rownames(taxa) <- taxa$Species
rownames(taxa) <- abbreviate_species(rownames(taxa))

species_name <- read.table("3.association/4meta_species/GT_pro_UHGG_v2_0_1_genomes_all_metadata.tsv", header = TRUE, sep = "\t", stringsAsFactors = FALSE)
metadata_subset <- species_name[, c("Genome", "Lineage")]

otu <- otu %>% as.data.frame() %>% rownames_to_column(var = "species") %>% left_join(metadata_subset, by = c("species" = "Genome"))
otu <- otu %>%
  separate(Lineage, into = c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"), 
           sep = ";", fill = "right") %>%
  mutate(across(c(Kingdom, Phylum, Class, Order, Family, Genus, Species), 
                ~ sub("^[dpcofgs]__", "", .))) %>%
  mutate(species = Species)

beta <- beta %>% as.data.frame() %>% rownames_to_column(var = "species") %>% left_join(metadata_subset, by = c("species" = "Genome"))
beta <- beta %>%
  separate(Lineage, into = c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"), 
           sep = ";", fill = "right") %>%
  mutate(across(c(Kingdom, Phylum, Class, Order, Family, Genus, Species), 
                ~ sub("^[dpcofgs]__", "", .))) %>%
  mutate(species = Species)

P_value <- P_value %>% as.data.frame() %>% rownames_to_column(var = "species") %>% left_join(metadata_subset, by = c("species" = "Genome"))
P_value <- P_value %>%
  separate(Lineage, into = c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"), 
           sep = ";", fill = "right") %>%
  mutate(across(c(Kingdom, Phylum, Class, Order, Family, Genus, Species), 
                ~ sub("^[dpcofgs]__", "", .))) %>%
  mutate(species = Species)

rownames(otu) <- otu$species
rownames(beta) <- beta$species
rownames(P_value) <- P_value$species

rownames(otu) <- abbreviate_species(rownames(otu))
rownames(beta) <- abbreviate_species(rownames(beta))
rownames(P_value) <- abbreviate_species(rownames(P_value))

# 5. Build phyloseq object
detach("package:MicrobiotaProcess")
otu <- otu[, -c(1, (ncol(otu)-6):ncol(otu))]
beta <- beta[, -c(1, (ncol(beta)-6):ncol(beta))]
P_value <- P_value[, -c(1, (ncol(P_value)-6):ncol(P_value))]

ps <- phyloseq(sample_data(sample),
               otu_table(as.matrix(otu), taxa_are_rows = TRUE),
               tax_table(as.matrix(taxa)))

all(colnames(otu_table(ps)) %in% rownames(sample_data(ps)))
all(rownames(otu_table(ps)) %in% rownames(tax_table(ps)))

library(MicrobiotaProcess)
df <- ps %>% as.MPSE()
taxa.tree <- df %>% mp_extract_tree(type = "taxatree")

# Base tree plot with Arial italic font
p <- ggtree(
  taxa.tree,
  layout = "fan",
  size = 0.3,
  open.angle = 105
) +
  geom_point(
    data = td_filter(!isTip),
    fill = "white",
    size = 1,
    shape = 21
  ) +
  geom_tiplab(
    aes(label = label),
    size = species_label_size,
    offset = 10,
    fontface = "italic", 
    family = "Arial",
    hjust = 0
  ) +
  geom_hilight(
    data = td_filter(nodeClass == "Class"),
    mapping = aes(node = node, fill = label)
  ) +
  scale_fill_manual(
    values = c("#fa5d19", "#eea6b7", "#1e9eb3", "#983680",
               "#fed71a", "#43b244", "#8fb2c9", "#d6a01d", "#66c18c"),
    name = "Class"
  ) +
  ggnewscale::new_scale("fill") +
  xlim(0, 25) +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 20, family = "Arial"),
    legend.text = element_text(size = 19, family = "Arial"),
    legend.key.size = unit(0.4, "cm"),
    legend.box.spacing = unit(0.1, "cm"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.line.x = element_blank()
  )

# 6. Prepare data for individual cohorts
beta_sub <- beta
beta_sub$species <- rownames(beta_sub)

beta_meta <- data.frame(beta_sub[, c("species", "meta")]); beta_meta <- data.frame(beta_meta[, -1]); rownames(beta_meta) <- rownames(beta_sub); colnames(beta_meta) <- "meta"
beta_PRJNA770295 <- data.frame(beta_sub[, c("species", "PRJNA770295")]); beta_PRJNA770295 <- data.frame(beta_PRJNA770295[, -1]); rownames(beta_PRJNA770295) <- rownames(beta_sub); colnames(beta_PRJNA770295) <- "PRJNA770295"
beta_PRJEB43119  <- data.frame(beta_sub[, c("species", "PRJEB43119")]);  beta_PRJEB43119  <- data.frame(beta_PRJEB43119[, -1]);  rownames(beta_PRJEB43119)  <- rownames(beta_sub); colnames(beta_PRJEB43119)  <- "PRJEB43119"
beta_PRJNA762360 <- data.frame(beta_sub[, c("species", "PRJNA762360")]); beta_PRJNA762360 <- data.frame(beta_PRJNA762360[, -1]); rownames(beta_PRJNA762360) <- rownames(beta_sub); colnames(beta_PRJNA762360) <- "PRJNA762360"
beta_PRJNA1023797<- data.frame(beta_sub[, c("species", "PRJNA1023797")]);beta_PRJNA1023797<- data.frame(beta_PRJNA1023797[, -1]);rownames(beta_PRJNA1023797)<-rownames(beta_sub);colnames(beta_PRJNA1023797)<-"PRJNA1023797"

P_value_sub <- P_value %>%
  rownames_to_column(var = "RowName") %>%
  pivot_longer(cols = -RowName, names_to = "ColName", values_to = "Value")
P_value_sub$ColName <- factor(P_value_sub$ColName, levels = c("meta", "PRJEB43119", "PRJNA762360", "PRJNA770295", "PRJNA1023797"))

p_meta <- subset(P_value_sub, P_value_sub$ColName == "meta", drop = T)
p_PRJNA770295 <- subset(P_value_sub, P_value_sub$ColName == "PRJNA770295", drop = T)
p_PRJEB43119  <- subset(P_value_sub, P_value_sub$ColName == "PRJEB43119", drop = T)
p_PRJNA762360 <- subset(P_value_sub, P_value_sub$ColName == "PRJNA762360", drop = T)
p_PRJNA1023797<- subset(P_value_sub, P_value_sub$ColName == "PRJNA1023797", drop = T)

# Rename columns for display
colnames(beta_meta)        <- "Meta"
colnames(beta_PRJNA770295) <- "  SpencerCN_2021  "
colnames(beta_PRJEB43119)  <- "  LeeKA_2022  "
colnames(beta_PRJNA762360) <- "  McCullochJA_2022 "
colnames(beta_PRJNA1023797)<- "  DerosaL_2024  "

p_meta$ColName        <- "Meta"
p_PRJNA770295$ColName <- "  SpencerCN_2021  "
p_PRJEB43119$ColName  <- "  LeeKA_2022  "
p_PRJNA762360$ColName <- "  McCullochJA_2022 "
p_PRJNA1023797$ColName <- "  DerosaL_2024  "

orig_map <- p$mapping

# 1) McCullochJA_2022 (PRJNA762360) - offset = 0
p2 <- gheatmap(p, beta_PRJNA762360,
               offset = 0, width = 0.2,
               colnames_angle = 90,
               color = "black", font.size = 8,
               colnames_position = "bottom",
               colnames_offset_y = 0.35, hjust = 0.97, colnames_offset_x = 0)

if ("data.frame" %in% class(p2$mapping)) p2$mapping <- orig_map

p2 <- p2 +
  scale_fill_gradientn(colors = c("#fed71a", "white", "#66c18c"),
                       values = scales::rescale(c(-1, 0, 1)),
                       limits = c(-1, 1),
                       breaks = c(-1, 0, 1),
                       labels = c("-1", "0", "1"),
                       na.value = "#dbdbdb") +
  labs(fill = "β value") +
  theme(legend.title = element_text(size = 15, family = "Arial"),
        axis.text.x = element_text(face = "bold", size = 15, family = "Arial")) +
  geom_fruit(data = p_PRJNA762360 %>%
               mutate(text = case_when(
                 Value < 0.01 ~ "★",
                 Value < 0.05  ~ "☆",
                 Value < 0.1   ~ "*",
                 TRUE ~ " "
               )),
             geom = geom_text,
             mapping = aes(y = RowName, x = ColName, label = text),
             inherit.aes = FALSE,
             color = "black", size = 6, pwidth = 0.15, offset = 0.09) +
  scale_alpha_continuous(guide = NULL)

p2 <- p2 + ggnewscale::new_scale_fill()

# 2) SpencerCN_2021 (PRJNA770295) - offset = 1.8
p3 <- gheatmap(p2, beta_PRJNA770295,
               offset = 1.8, width = 0.2,
               colnames_angle = 90,
               color = "black", font.size = 8,
               colnames_position = "bottom",
               colnames_offset_y = 0.35, hjust = 0.91, colnames_offset_x = 0)

if ("data.frame" %in% class(p3$mapping)) p3$mapping <- orig_map

p3 <- p3 +
  scale_fill_gradientn(colors = c("#fed71a", "white", "#66c18c"),
                       values = scales::rescale(c(-1, 0, 1)),
                       limits = c(-1, 1),
                       breaks = c(-1, 0, 1),
                       labels = c("-1", "0", "1"),
                       na.value = "#dbdbdb", guide = "none") +
  labs(fill = "β value") +
  geom_fruit(data = p_PRJNA770295 %>%
               mutate(text = case_when(
                 Value < 0.01 ~ "★",
                 Value < 0.05  ~ "☆",
                 Value < 0.1   ~ "*",
                 TRUE ~ " "
               )),
             geom = geom_text,
             mapping = aes(y = RowName, x = ColName, label = text),
             inherit.aes = FALSE,
             color = "black", size = 6, pwidth = 0.35, offset = 0.11) +
  scale_alpha_continuous(guide = NULL) +
  theme(plot.margin = unit(c(0, 0, 0, 0), "cm"))

p3 <- p3 + ggnewscale::new_scale_fill()

# 3) LeeKA_2022 (PRJEB43119) - offset = 3.6
p4 <- gheatmap(p3, beta_PRJEB43119,
               offset = 3.6, width = 0.2,
               colnames_angle = 90,
               color = "black", font.size = 8,
               colnames_position = "bottom",
               colnames_offset_y = 0.35, hjust = 0.91, colnames_offset_x = 0)

if ("data.frame" %in% class(p4$mapping)) p4$mapping <- orig_map

p4 <- p4 +
  scale_fill_gradientn(colors = c("#fed71a", "white", "#66c18c"),
                       values = scales::rescale(c(-1, 0, 1)),
                       limits = c(-1, 1),
                       breaks = c(-1, 0, 1),
                       labels = c("-1", "0", "1"),
                       na.value = "#dbdbdb", guide = "none") +
  labs(fill = "β value") +
  geom_fruit(data = p_PRJEB43119 %>%
               mutate(text = case_when(
                 Value < 0.01 ~ "★",
                 Value < 0.05  ~ "☆",
                 Value < 0.1   ~ "*",
                 TRUE ~ " "
               )),
             geom = geom_text,
             mapping = aes(y = RowName, x = ColName, label = text),
             inherit.aes = FALSE,
             color = "black", size = 6, pwidth = 0.35, offset = 0.12) +
  scale_alpha_continuous(guide = NULL) +
  theme(plot.margin = unit(c(0, 0, 0, 0), "cm"))

p4 <- p4 + ggnewscale::new_scale_fill()

# 4) DerosaL_2024 (PRJNA1023797) - offset = 5.4
p5 <- gheatmap(p4, beta_PRJNA1023797,
               offset = 5.4, width = 0.2,
               colnames_angle = 90,
               color = "black", font.size = 8,
               colnames_position = "bottom",
               colnames_offset_y = 0.35, hjust = 0.91, colnames_offset_x = 0)

if ("data.frame" %in% class(p5$mapping)) p5$mapping <- orig_map

p5 <- p5 +
  scale_fill_gradientn(colors = c("#fed71a", "white", "#66c18c"),
                       values = scales::rescale(c(-1, 0, 1)),
                       limits = c(-1, 1),
                       breaks = c(-1, 0, 1),
                       labels = c("-1", "0", "1"),
                       na.value = "#dbdbdb", guide = "none") +
  labs(fill = "β value") +
  geom_fruit(data = p_PRJNA1023797 %>%
               mutate(text = case_when(
                 Value < 0.01 ~ "★",
                 Value < 0.05  ~ "☆",
                 Value < 0.1   ~ "*",
                 TRUE ~ " "
               )),
             geom = geom_text,
             mapping = aes(y = RowName, x = ColName, label = text),
             inherit.aes = FALSE,
             color = "black", size = 6, pwidth = 0.35, offset = 0.115) +
  scale_alpha_continuous(guide = NULL) +
  theme(plot.margin = unit(c(0, 0, 0, 0), "cm"))

p5 <- p5 + ggnewscale::new_scale_fill()

# 5) Meta - offset = 7.2
p6 <- gheatmap(p5, beta_meta,
               offset = 7.2, width = 0.2,
               colnames_angle = 90,
               color = "black", font.size = 8,
               colnames_position = "bottom",
               colnames_offset_y = 0.35, hjust = 0.91, colnames_offset_x = 0)

if ("data.frame" %in% class(p6$mapping)) p6$mapping <- orig_map

p6 <- p6 +
  scale_fill_gradientn(colors = c("#fed71a", "white", "#66c18c"),
                       values = scales::rescale(c(-1, 0, 1)),
                       limits = c(-1, 1),
                       breaks = c(-1, 0, 1),
                       labels = c("-1", "0", "1"),
                       na.value = "#dbdbdb", guide = "none") +
  labs(fill = "β value") +
  geom_fruit(data = p_meta %>%
               mutate(text = case_when(
                 Value < 0.01 ~ "★",
                 Value < 0.05 ~ "☆",
                 Value < 0.1  ~ "*",
                 TRUE ~ " "
               )),
             geom = geom_text,
             mapping = aes(y = RowName, x = ColName, label = text),
             inherit.aes = FALSE,
             color = "black", size = 6, pwidth = 0.35, offset = 0.115) +
  scale_alpha_continuous(guide = NULL) +
  theme(plot.margin = unit(c(0, 0, 0, 0), "cm"),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.line.x = element_blank())

p6 <- p6 + ggnewscale::new_scale_fill()

# Adjust legend position
p6 <- p6 +
  theme(
    legend.position = c(0.72, 0.17),
    legend.direction = "vertical",
    legend.box = "vertical",
    legend.title = element_text(size = 28, family = "Arial"),
    legend.text = element_text(size = 26, family = "Arial")
  ) +
  guides(
    fill = guide_legend(order = 2, title = "Class"),
    fill2 = guide_legend(order = 1, title = "β value")
  )

print(p6)

ggsave(filename = output_tiff_path,
       plot = p6,
       width = output_width_mm,
       height = output_height_mm,
       units = "mm",
       dpi = output_dpi,
       bg = "transparent",
       device = "tiff")

cat("PFS12 plot saved to:", output_tiff_path, "\n")

library(grid)
library(ComplexHeatmap)
solid_star_graphic <- function(x, y, w, h) {
  grid.text("★", x = x, y = y, gp = gpar(fontsize = 16, fontfamily = "sans"))
}
hollow_star_graphic <- function(x, y, w, h) {
  grid.text("☆", x = x, y = y, gp = gpar(fontsize = 16, fontfamily = "sans"))
}
asterisk_graphic <- function(x, y, w, h) {
  grid.text("*", x = x, y = y, gp = gpar(fontsize = 16, fontfamily = "sans"))
}
star_legend <- Legend(
  labels = c("fdr P < 0.01", "fdr P < 0.05", "fdr P < 0.1"),
  title = "",
  graphics = list(solid_star_graphic, hollow_star_graphic, asterisk_graphic),
  labels_gp = gpar(fontsize = 12, fontfamily = "sans"),
  title_gp = gpar(fontsize = 13, fontfamily = "sans"),
  ncol = 1
)
png("4.pics_and_tables/F2_Overview_pics/star_significance_legend.png",
    width = 520, height = 160, units = "px", res = 300, bg = "transparent")
draw(star_legend)
dev.off()