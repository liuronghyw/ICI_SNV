### 8.Distribution of SNVs Across Strain and Pathways
### 2026-1-4
### Liao Zhijun

#-------1 Distribution of SNVs across pathways---------
library(data.table)
library(dplyr)
library(purrr)
theme_set(theme_minimal(base_family = "Arial", base_size = 12))
setwd("D:/research_topic/gut_bacteria_SNP/GT_pro")

response <- read.csv("3.association/4meta_snp/all_response_meta_with_agebin_gender_pvalue_0.005_filter_6_3.csv", header = TRUE)
pfs12 <- read.csv("3.association/4meta_snp/all_pfs_12m_meta_with_agebin_gender_pvalue_0.005_filter_6_3.csv", header = TRUE)

response_filtered <- response %>% filter(pvalue_meta < 0.0005) %>% select(SNP, Gene_Name)
pfs12_filtered <- pfs12 %>% filter(pvalue_meta < 0.0005) %>% select(SNP, Gene_Name)

merged_filtered <- bind_rows(response_filtered, pfs12_filtered)
merged_filtered <- merged_filtered %>%
  distinct(SNP, .keep_all = TRUE)
merged_filtered$Gene_Name <- str_replace(merged_filtered$Gene_Name, "_\\d+$", "")

snp_ko <- read.csv("7.draw/4.1enrich_snp/meta_os_pfs_response_gene_to_ko.txt", 
                   header = TRUE, stringsAsFactors = FALSE, na.strings = "NA")
snp_ko_merged <- merged_filtered %>%
  left_join(snp_ko, by = c("Gene_Name" = "Symbol"))

ko_pathway <- read.csv("7.draw/4.1enrich_snp/pathway_ko_values_merged.csv", header = TRUE, stringsAsFactors = FALSE)
merge_snp <- merge(snp_ko_merged, ko_pathway, by.x = "KO_ID", by.y = "KO")
merge_snp <- merge_snp %>% select(-any_of(c("KO_ID", "Gene_Name")))

merge_snp_long <- merge_snp %>%
  pivot_longer(
    cols = starts_with("KO_"),
    names_to = "KO_type",
    values_to = "pathway",
    values_drop_na = TRUE
  )
df_snp <- merge_snp_long %>% select(-KO_type)

pathway_description <- fread("7.draw/4.1enrich_snp/ko_description_subcategories.csv", 
                             fill = TRUE, 
                             header = TRUE)
pathway_description <- pathway_description %>%
  mutate(
    Description = ifelse(grepl(";", V4), 
                         paste(Description, Categories, sep = ", "), 
                         Description),
    temp = ifelse(grepl(";", V4), V4, NA),
    Categories = ifelse(grepl(";", V4), 
                        trimws(sapply(strsplit(temp, ";"), `[`, 1)), 
                        Categories),
    V4 = ifelse(grepl(";", V4), 
                trimws(sapply(strsplit(temp, ";"), `[`, 2)), 
                V4)
  ) %>%
  select(-temp)

pathway_description <- pathway_description %>%
  mutate(
    temp = map2(Categories, V4, ~ {
      if(grepl(";", .x)) {
        split_parts <- strsplit(.x, ";")[[1]]
        if(length(split_parts) == 2) {
          new_cat <- trimws(split_parts[1])
          second_part <- trimws(split_parts[2])
          new_v4 <- if(is.na(.y) || .y == "") second_part else paste(second_part, .y, sep = ", ")
          return(list(categories = new_cat, v4 = new_v4))
        }
      }
      return(list(categories = .x, v4 = .y))
    })
  ) %>%
  mutate(
    Categories = map_chr(temp, "categories"),
    V4 = map_chr(temp, "v4")
  ) %>%
  select(-temp)
colnames(pathway_description) <- c("KO_ID", "Description", "Categories", "Subcategories")

df_count <- df_snp %>%
  group_by(pathway) %>%
  summarise(SNP_count = n()) %>%
  ungroup()

df_merged <- df_count %>%
  left_join(pathway_description, by = c("pathway" = "KO_ID")) %>%
  arrange(desc(SNP_count)) %>%
  head(20)

df_merged$pathway <- factor(df_merged$pathway,
                            levels = df_merged$pathway[order(df_merged$SNP_count, decreasing = F)])
df_merged <- df_merged %>%
  mutate(
    Categories = ifelse(is.na(Categories) | Categories == "N/A",
                        "Metabolism", Categories),
    Subcategories = ifelse(is.na(Subcategories) | Subcategories == "",
                           "Global and overview maps", Subcategories)
  )

df_merged$fill_color <- ifelse(is.na(df_merged$Categories), "Poorly characterized", df_merged$Categories)

category_colors <- c(
  "Metabolism"                           = "#d7b3e0",
  "Environmental Information Processing" = "#b3de69",
  "Cellular Processes"                   = "#a6cee3"
)
df_merged$Description <- factor(df_merged$Description,
                                levels = df_merged$Description[order(df_merged$SNP_count, decreasing = FALSE)])

p <- ggplot(df_merged, aes(x = Description, y = SNP_count, fill = fill_color)) +
  geom_col(width = 0.7) +
  coord_flip(clip = "off") +
  scale_y_continuous(expand = expansion(mult = c(0.03, 0.05)), 
                     limits = c(0, 150)
  ) + 
  geom_text(aes(label = SNP_count), hjust = -0.2, size = 6, family = "Arial", color = "black") +
  labs(
    x = NULL,
    y = "Number of SNPs"
  ) +
  scale_fill_manual(values = category_colors) +
  theme_minimal(base_size = 20, base_family = "Arial") +
  theme(
    plot.title = element_text(hjust = 0.1, family = "Arial", color = "black"),
    axis.title = element_text(family = "Arial", color = "black"),
    axis.text = element_text(family = "Arial", color = "black"),
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black"),
    axis.text.y = element_text(margin = margin(r = 10), family = "Arial", color = "black"),
    legend.position = "none",
    plot.margin = unit(c(1, 1, 1, 1), "cm")
  )

#-------2 Distribution of SNVs across strain---------
response <- read.csv("3.association/4meta_snp/all_response_meta_with_agebin_gender_pvalue_0.005_filter_6_3.csv", header = TRUE)
pfs12 <- read.csv("3.association/4meta_snp/all_pfs_12m_meta_with_agebin_gender_pvalue_0.005_filter_6_3.csv", header = TRUE)

process_lineage <- function(lineage, GUT_GENOME) {
  if (grepl("s__", lineage)) {
    s_val <- sub(".*s__([^;]*).*", "\\1", lineage)
    if (nzchar(s_val)) return(s_val)
  }
  return(GUT_GENOME)
}
response$Lineage <- mapply(process_lineage, response$Lineage, response$GUT_GENOME)
pfs12$Lineage <- mapply(process_lineage, pfs12$Lineage, pfs12$GUT_GENOME)

response_filtered <- response %>% filter(pvalue_meta < 0.0005)
pfs12_filtered    <- pfs12 %>% filter(pvalue_meta < 0.0005)

species_count_response <- response_filtered %>%
  group_by(Lineage) %>%
  summarise(SNP_count_response = n(), .groups = 'drop')

species_count_pfs12 <- pfs12_filtered %>%
  group_by(Lineage) %>%
  summarise(SNP_count_pfs12 = n(), .groups = 'drop')

species_SNP_count <- full_join(species_count_response, species_count_pfs12, by = "Lineage") %>%
  mutate(SNP_count_response = ifelse(is.na(SNP_count_response), 0, SNP_count_response),
         SNP_count_pfs12 = ifelse(is.na(SNP_count_pfs12), 0, SNP_count_pfs12))

species_SNP_count <- species_SNP_count %>%
  mutate(count = SNP_count_response + SNP_count_pfs12 ) %>%
  arrange(desc(count))

species_SNP_count <- species_SNP_count %>%
  rename(species = Lineage)
write.csv(species_SNP_count, file = "7.draw/4.4chord/species_SNP_count.csv", row.names = FALSE)

top_species <- species_SNP_count$species[1:20]

top_df <- species_SNP_count %>%
  filter(species %in% top_species) %>%
  select(-count)

others_df <- data.frame(
  species = "Others",
  SNP_count_response = 4,
  SNP_count_pfs12 = 4
)

top_df$species   <- as.character(top_df$species)
others_df$species <- as.character(others_df$species)
species_SNP_count <- bind_rows(top_df, others_df)

species_SNP_count <- as.data.frame(species_SNP_count)
species_name_map  <- response %>% select(species, Lineage)
species_name_map <- response %>% select(species, Lineage) %>% distinct()

species_SNP_count$species <- as.character(species_SNP_count$species)
species_name_map$species <- as.character(species_name_map$species)

species_SNP_count <- species_SNP_count %>%
  mutate(species = if_else(rownames(species_SNP_count) == nrow(species_SNP_count),
                           species,
                           as.character(species))) %>%
  left_join(species_name_map %>% mutate(species = as.character(species)), by = "species") %>%
  mutate(species = if_else(!is.na(Lineage), Lineage, species)) %>%
  select(-Lineage)
species_SNP_count <- species_SNP_count %>% rename(Lineage = species)
rownames(species_SNP_count) <- species_SNP_count$Lineage
species_SNP_count <- species_SNP_count[, -1]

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
rownames(species_SNP_count) <- abbreviate_species(rownames(species_SNP_count))

species_SNP_count <- species_SNP_count %>%
  rename("Response" = SNP_count_response, 
         "PFS >= 12 months" = SNP_count_pfs12)

species_SNP_count <- as.matrix(species_SNP_count)

df <- data.frame(
  from = rep(rownames(species_SNP_count), times = ncol(species_SNP_count)),
  to = rep(colnames(species_SNP_count), each = nrow(species_SNP_count)),
  value = as.vector(species_SNP_count),
  stringsAsFactors = FALSE
)

top_species <- rownames(species_SNP_count)[1:20]
species_colors <- setNames(
  c("#a6cee3",    "#8dd3c7",    "#33a02c",    "#43b244",    "#b2df8a",  
    "#D4B000",    "#FFDC91FF",  "#fdb462",    "#ff7f00",    "#fb9a99",  
    "#e31a1c",    "#fb8072",    "#6a3d9a",    "#C08CC6",    "#cab2d6",
    "#bebada",    "#fccde5",    "#97C24E",    "#b3de69",    "#fdbf6f", "#B0B0B0"),
  rownames(species_SNP_count)
)

sector_colors <- c(
  "Response" = "#1E90FF",
  "PFS >= 12 months" = "#fed71a")

grid_colors <- c(species_colors, sector_colors)

df$chord_col <- ifelse(df$to %in% names(sector_colors),
                       sector_colors[df$to],
                       "#D3D3D3")

tiff(filename = '4.pics_and_tables/F4_snp_pics/all_Chord_0.0005_non_os.tiff',
     width = 8, height = 8, units = "in", res = 300, compression = "lzw")

windowsFonts(Arial = windowsFont("Arial"))
par(family = "Arial")

set.seed(12306)
opar <- par(no.readonly = TRUE)
par(
  mai = c(1.2, 1.5, 0.1, 1.6),
  cex = 1.6
)

circos.clear()
circos.par(start.degree = 200)

chordDiagram(
  df,
  annotationTrack = c("grid"),
  preAllocateTracks = 0.1,
  col = df$chord_col,
  grid.col = grid_colors,
  order = c("PFS >= 12 months",  "Response", "Os", rownames(species_SNP_count))
)

circos.trackPlotRegion(
  track.index = 1, 
  panel.fun = function(x, y) {
    xlim <- get.cell.meta.data("xlim")
    ylim <- get.cell.meta.data("ylim")
    sector.name <- get.cell.meta.data("sector.index")
    circos.text(
      x = mean(xlim),
      y = 1.0,
      labels = paste0(' ', sector.name, ' '),
      facing = "clockwise",
      niceFacing = TRUE,
      adj = c(0, 0.5),
      cex = 0.75,
      font = 1,
      family = "Arial",
      xpd = TRUE
    )
  },
  bg.border = NA
)

circos.clear()
dev.off()
par(opar)