### Gene Enrichment Analysis
### 2026-1-4
### Liao Zhijun

#-------1.1 Enrichment Analysis of Upregulated Genes Associated with Response---------
all_response_meta_asso <- read.csv("3.association/4meta_gene_ko/all_response_meta_pvalue_fdr_0.1.csv", header = TRUE)
all_response_meta_asso0.05 <- all_response_meta_asso %>% 
  filter(effect_meta > 0)

sig_genes <- all_response_meta_asso0.05 %>%
  mutate(
    kegg_id = ifelse(
      grepl("^K[0-9]+", ID),
      gsub("(K[0-9]+).*", "\\1", ID),
      NA
    )
  )

sig_genes_vec <- sig_genes$kegg_id
sig_genes_vec <- sig_genes_vec[!is.na(sig_genes_vec)]
sig_genes_vec <- unique(sig_genes_vec)

kk <- enrichKEGG(gene         = sig_genes_vec,
                 organism     = 'ko',
                 pvalueCutoff = 0.05,
                 qvalueCutoff = 0.05,
                 pAdjustMethod = "BH")

enriched_pathways_info <- kk@result[, c("ID", "Description", "pvalue", "p.adjust", "Count")]
write.csv(kk@result, file = "3.association/5kegg_enrich/all_up_enriched_Non_bg_genes_fdr_0.1.csv", row.names = FALSE, quote = TRUE)

#-------1.2 Enrichment Analysis of Downregulated Genes Associated with Response---------
all_response_meta_asso <- read.csv("3.association/4meta_gene_ko/all_response_meta_pvalue_fdr_0.1.csv", header = TRUE)
all_response_meta_asso0.05 <- all_response_meta_asso %>% 
  filter(effect_meta < 0)

sig_genes <- all_response_meta_asso0.05 %>%
  mutate(
    kegg_id = ifelse(
      grepl("^K[0-9]+", ID),
      gsub("(K[0-9]+).*", "\\1", ID),
      NA
    )
  )

sig_genes_vec <- sig_genes$kegg_id
sig_genes_vec <- sig_genes_vec[!is.na(sig_genes_vec)]
sig_genes_vec <- unique(sig_genes_vec)

kk <- enrichKEGG(gene         = sig_genes_vec,
                 organism     = 'ko',
                 pvalueCutoff = 0.05,
                 qvalueCutoff = 0.05,
                 pAdjustMethod = "BH")

enriched_pathways_info <- kk@result[, c("ID", "Description", "pvalue", "p.adjust", "Count")]
write.csv(kk@result, file = "3.association/5kegg_enrich/all_down_enriched_Non_bg_genes_fdr_0.1.csv", row.names = FALSE, quote = TRUE)

#-------1.3 Enrichment Analysis of Upregulated Genes Associated with PFS12---------
all_response_meta_asso <- read.csv("3.association/4meta_gene_ko/all_pfs_12m_meta_pvalue_fdr_0.1.csv", header = TRUE)
all_response_meta_asso0.05 <- all_response_meta_asso %>% 
  filter(effect_meta > 0)

sig_genes <- all_response_meta_asso0.05 %>%
  mutate(
    kegg_id = ifelse(
      grepl("^K[0-9]+", ID),
      gsub("(K[0-9]+).*", "\\1", ID),
      NA
    )
  )

sig_genes_vec <- sig_genes$kegg_id
sig_genes_vec <- sig_genes_vec[!is.na(sig_genes_vec)]
sig_genes_vec <- unique(sig_genes_vec)

kk <- enrichKEGG(gene         = sig_genes_vec,
                 organism     = 'ko',
                 pvalueCutoff = 0.05,
                 qvalueCutoff = 0.05,
                 pAdjustMethod = "BH")

enriched_pathways_info <- kk@result[, c("ID", "Description", "pvalue", "p.adjust", "Count")]
write.csv(kk@result, file = "3.association/5kegg_enrich/pfs12_all_up_enriched_Non_bg_genes_fdr_0.1.csv", row.names = FALSE, quote = TRUE)

#-------1.4 Enrichment Analysis of Downregulated Genes Associated with PFS12---------
all_response_meta_asso <- read.csv("3.association/4meta_gene_ko/all_pfs_12m_meta_pvalue_fdr_0.1.csv", header = TRUE)
all_response_meta_asso0.05 <- all_response_meta_asso %>% 
  filter(effect_meta < 0)

sig_genes <- all_response_meta_asso0.05 %>%
  mutate(
    kegg_id = ifelse(
      grepl("^K[0-9]+", ID),
      gsub("(K[0-9]+).*", "\\1", ID),
      NA
    )
  )

sig_genes_vec <- sig_genes$kegg_id
sig_genes_vec <- sig_genes_vec[!is.na(sig_genes_vec)]
sig_genes_vec <- unique(sig_genes_vec)

kk <- enrichKEGG(gene         = sig_genes_vec,
                 organism     = 'ko',
                 pvalueCutoff = 0.05,
                 qvalueCutoff = 0.05,
                 pAdjustMethod = "BH")

enriched_pathways_info <- kk@result[, c("ID", "Description", "pvalue", "p.adjust", "Count")]
write.csv(kk@result, file = "3.association/5kegg_enrich/pfs12_all_down_enriched_Non_bg_genes_fdr_0.1.csv", row.names = FALSE, quote = TRUE)

#-------2.1 Enrichment Analysis of SNV Associated with Response---------
rm(list = ls())
library(clusterProfiler)
library(dplyr)
library(ggplot2)
library(stringr)
setwd("D:/research_topic/gut_bacteria_SNP/GT_pro")

all_response_meta_pvalue_0.005 <- read.csv("3.association/4meta_snp/all_response_meta_with_agebin_gender_pvalue_0.005_filter_6_3.csv", header = TRUE)
all_response_meta_pvalue_0.005 <- all_response_meta_pvalue_0.005 %>% filter(pvalue_meta < 0.0005)
all_response_meta_pvalue_0.005$Gene_Name <- str_replace(all_response_meta_pvalue_0.005$Gene_Name, "_\\d+$", "")
gene_ko <- read.csv("7.draw/4.1enrich_snp/meta_os_pfs_response_gene_to_ko.txt", 
                    header = TRUE, stringsAsFactors = FALSE, na.strings = "NA")

all_genes <- all_response_meta_pvalue_0.005$Gene_Name
ko_genes  <- gene_ko$Symbol
not_in_ko <- all_genes[!all_genes %in% ko_genes]
cat("Number of genes not found in gene_ko:", length(not_in_ko), "\n")

sig_merged <- left_join(all_response_meta_pvalue_0.005, gene_ko, 
                        by = c("Gene_Name" = "Symbol"))
names(sig_merged)[names(sig_merged) == "KO_ID"] <- "kegg_id"

all_kegg_genes <- sig_merged %>%
  filter(!is.na(kegg_id)) %>%
  select(kegg_id) %>%
  distinct()

all_genes_kegg <- all_kegg_genes$kegg_id
all_genes_kegg <- all_genes_kegg[!is.na(all_genes_kegg)]
all_genes_kegg <- unique(all_genes_kegg)

kk <- enrichKEGG(gene         = all_genes_kegg,
                 organism     = 'ko',
                 pvalueCutoff = 0.05,
                 qvalueCutoff = 0.05,
                 pAdjustMethod = "BH")

enriched_pathways_info <- kk@result[, c("ID", "Description", "pvalue", "p.adjust", "Count")]
write.csv(kk@result, file = "3.association/5snp_enrich/all_response_meta_all_enriched_Non_bg_genes.csv", row.names = FALSE)

#-------2.2 Enrichment Analysis of SNV Associated with PFS12---------
rm(list = ls())
library(clusterProfiler)
library(dplyr)
library(ggplot2)
library(stringr)
setwd("D:/research_topic/gut_bacteria_SNP/GT_pro")

all_response_meta_pvalue_0.005 <- read.csv("3.association/4meta_snp/all_pfs_12m_meta_with_agebin_gender_pvalue_0.005_filter_6_3.csv", header = TRUE)
all_response_meta_pvalue_0.005 <- all_response_meta_pvalue_0.005 %>% filter(pvalue_meta < 0.0005)
all_response_meta_pvalue_0.005$Gene_Name <- str_replace(all_response_meta_pvalue_0.005$Gene_Name, "_\\d+$", "")
gene_ko <- read.csv("7.draw/4.1enrich_snp/meta_os_pfs_response_gene_to_ko.txt", 
                    header = TRUE, stringsAsFactors = FALSE, na.strings = "NA")

all_genes <- all_response_meta_pvalue_0.005$Gene_Name
ko_genes  <- gene_ko$Symbol
not_in_ko <- all_genes[!all_genes %in% ko_genes]
cat("Number of genes not found in gene_ko:", length(not_in_ko), "\n")

sig_merged <- left_join(all_response_meta_pvalue_0.005, gene_ko, 
                        by = c("Gene_Name" = "Symbol"))
names(sig_merged)[names(sig_merged) == "KO_ID"] <- "kegg_id"

all_kegg_genes <- sig_merged %>%
  filter(!is.na(kegg_id)) %>%
  select(kegg_id) %>%
  distinct()

all_genes_kegg <- all_kegg_genes$kegg_id
all_genes_kegg <- all_genes_kegg[!is.na(all_genes_kegg)]
all_genes_kegg <- unique(all_genes_kegg)

kk <- enrichKEGG(gene         = all_genes_kegg,
                 organism     = 'ko',
                 pvalueCutoff = 0.05,
                 qvalueCutoff = 0.05,
                 pAdjustMethod = "BH")

enriched_pathways_info <- kk@result[, c("ID", "Description", "pvalue", "p.adjust", "Count")]
write.csv(kk@result, file = "3.association/5snp_enrich/all_pfs12_meta_all_enriched_Non_bg_genes.csv", row.names = FALSE)