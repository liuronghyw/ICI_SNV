# Clinical_pictures
# 2026-01-04
# Liao Zhijun

library(sf)
library(ggplot2)
library(rnaturalearth)
library(rnaturalearthdata)
library(dplyr)
library(cowplot)
library(ggspatial)
library(tidyverse)
library(ggridges)


#-----1. World map-------
work_dir <- "D:/research_topic/gut_bacteria_SNP/GT_pro"
out_dir <- file.path(work_dir, "4.pics_and_tables/F1_clinical_pics/single_country_maps")
out_main <- file.path(out_dir, "world_map_highlighted_no_legend.tiff")
out_legend <- file.path(out_dir, "world_map_legend.tiff")

target_map <- c(
  "USA"         = "United States of America",
  "France"      = "France",
  "Canada"      = "Canada",
  "Spain"       = "Spain",
  "Netherlands" = "Netherlands",
  "UK"          = "United Kingdom"
)

color_choices <- c(
  "United States of America" = "#1f78b4B3",
  "France"                    = "#33a02cB3",
  "Canada"                    = "#e31a1cB3",
  "Spain"                     = "#ff7f00B3",
  "Netherlands"               = "#6a3d9aB3",
  "United Kingdom"            = "#b15928B3",
  "Other"                     = "#d9d9d9"
)

plot_width  <- 12
plot_height <- 6.5
plot_dpi    <- 300


world_sf <- tryCatch({
  rnaturalearth::ne_countries(scale = "medium", returnclass = "sf")
}, error = function(e) {
  stop("Failed to load world geometry from rnaturalearth: ", e$message)
})

target_admins <- unname(target_map)
missing_admins <- setdiff(target_admins, unique(world_sf$admin))
if (length(missing_admins) > 0) {
  warning("The following target 'admin' names were not found in rnaturalearth data:\n",
          paste(missing_admins, collapse = ", "),
          "\nPlease check spelling or use an alternate admin name.")
}

world_sf <- world_sf %>%
  mutate(
    highlight_group = ifelse(admin %in% target_admins, admin, "Other")
  )

desired_levels <- c(target_admins, "Other")
world_sf$highlight_group <- factor(world_sf$highlight_group, levels = desired_levels)

missing_colors <- setdiff(desired_levels, names(color_choices))
if (length(missing_colors) > 0) {
  for (m in missing_colors) color_choices[m] <- "#d9d9d9"
}
color_choices <- color_choices[desired_levels]

# Build main map (no legend)
p_main <- ggplot(data = world_sf) +
  geom_sf(aes(fill = highlight_group), color = "grey50", size = 0.2) +
  scale_fill_manual(values = color_choices, drop = FALSE) +
  coord_sf(expand = FALSE) +
  labs(title = "World map — highlighted countries",
       subtitle = paste(names(target_map), collapse = ", ")) +
  theme_minimal() +
  theme(
    panel.background = element_rect(fill = "white", color = NA),
    panel.grid.major = element_line(color = "transparent"),
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 10, hjust = 0.5),
    legend.position = "none"
  )

if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

ggsave(filename = out_main, plot = p_main,
       width = plot_width, height = plot_height, units = "in", dpi = plot_dpi)
message("Saved main map to: ", normalizePath(out_main))

legend_plot <- ggplot(data = world_sf) +
  geom_sf(aes(fill = highlight_group), color = NA) +
  scale_fill_manual(values = color_choices, labels = c(names(color_choices)), drop = FALSE) +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE, title = NULL)) +
  theme_void() +
  theme(
    legend.position = "bottom",
    legend.text = element_text(size = 10),
    legend.key = element_rect(fill = "white", color = "black"),
    legend.key.size = unit(1.2, "lines"),
    plot.margin = margin(0, 0, 0, 0)
  )

legend_grob <- cowplot::get_legend(legend_plot)
legend_canvas <- ggdraw() + draw_grob(legend_grob)
ggsave(filename = out_legend, plot = legend_canvas, width = 8.0, height = 1.2, units = "in", dpi = plot_dpi)


#-------2. Age ridge plot-------
cli_whole <- read.csv("2.clinical/clinical_whole.csv", header = TRUE) %>%
  filter(!dataset %in% c("PRJNA541981", "PRJNA399742"))

age_levels <- c("15-20", "20-25", "25-30", "30-35", "35-40",
                "40-45", "45-50", "50-55", "55-60",
                "60-65", "65-70", "70-75", "75-80", "80-85", "85-90", "90-95")

cli_age <- cli_whole %>%
  filter(!is.na(age_bin)) %>%
  mutate(age_order = match(age_bin, age_levels)) %>%
  filter(!is.na(age_order))

desired_order <- c("DerosaL_2024","RoutyB_2018","McCullochJA_2022","LeeKA_2022","SpencerCN_2021","FrankelAE_2017")
cli_age <- cli_age %>% mutate(study = factor(study, levels = desired_order))

spacing <- 2.5
orig_scale <- 2.4
adjusted_scale <- orig_scale / spacing

cli_age <- cli_age %>%
  mutate(study_num = as.numeric(study),
         y_pos = study_num * spacing)

custom_colors <- c(
  "FrankelAE_2017"   = "#983680",
  "SpencerCN_2021"   = "#ee3f4d",
  "LeeKA_2022"       = "#17becf",
  "McCullochJA_2022" = "#2775b6",
  "RoutyB_2018"      = "#FF7F00",
  "DerosaL_2024"     = "#66c18c"
)

selected_positions <- c(1, 3, 5, 7, 9, 11, 13, 15)
selected_labels <- age_levels[selected_positions]

p_age <- ggplot(cli_age, aes(x = age_order, y = y_pos, fill = study, color = study)) +
  geom_density_ridges(
    jittered_points = FALSE,
    scale = adjusted_scale,
    rel_min_height = 0.005,
    alpha = 0.5,
    quantile_lines = TRUE,
    quantiles = 0.5,
    vline_width = 0.5,
    vline_linetype = "dashed",
    bandwidth = 1
  ) +
  scale_x_continuous(
    breaks = selected_positions,
    labels = selected_labels,
    expand = c(0, 0)
  ) +
  scale_fill_manual(values = custom_colors) +
  scale_color_manual(values = custom_colors) +
  scale_y_continuous(
    breaks = (seq_along(levels(cli_age$study))) * spacing,
    labels = levels(cli_age$study),
    expand = expansion(mult = c(0.04, 0.02))
  ) +
  labs(x = "Age (years)", y = NULL) +
  theme_classic(base_family = "Arial") +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 24, color = "black", family = "Arial"),
    axis.text.y = element_text(size = 24, color = "black", family = "Arial"),
    axis.title = element_text(size = 26, color = "black", family = "Arial"),
    legend.position = "none"
  ) +
  coord_cartesian(xlim = c(-0.7, 19), clip = "off")

print(p_age)

ggsave("4.pics_and_tables/F1_clinical_pics/F1_clin_AgeBin_RidgePlot.tiff",
       plot = p_age, width = 220, height = 260, units = "mm", dpi = 300)


#-------3. Gender pie chart-------
setwd("D:/research_topic/gut_bacteria_SNP/GT_pro")

cli_whole <- read.csv("2.clinical/clinical_whole.csv", header = TRUE) %>%
  filter(!dataset %in% c("PRJNA541981", "PRJNA399742"),
         !is.na(gender_num))

my_order <- c("FrankelAE_2017", "SpencerCN_2021", 
              "LeeKA_2022", "McCullochJA_2022", 
              "RoutyB_2018", "DerosaL_2024")

clin_whole_sub <- cli_whole %>% select(study, gender)
total_gender <- data.frame(table(clin_whole_sub$gender, useNA = "ifany"))
colnames(total_gender) <- c("gender", "count")
total_gender$percentage <- total_gender$count / sum(total_gender$count) * 100
total_gender$gender <- factor(total_gender$gender, levels = c("Female", "Male"))

queue_gender <- clin_whole_sub %>%
  group_by(study, gender) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(study) %>%
  mutate(percentage = count / sum(count) * 100) %>%
  ungroup()

queue_gender$study <- factor(queue_gender$study, levels = my_order)
queue_gender$gender <- factor(queue_gender$gender, levels = c("Female", "Male"))

queue_gender$study_lab <- gsub("_", "\\_", queue_gender$study)
queue_gender$study_lab <- factor(queue_gender$study_lab,
                                 levels = gsub("_", "\\_", my_order))

total_pie <- ggplot(total_gender, aes(x = "", y = count, fill = gender)) +
  geom_bar(stat = "identity", width = 1) +
  coord_polar("y", start = 0) +
  theme_void(base_size = 14) +
  scale_fill_manual(values = alpha(c("#FF69B4", "#1E90FF"), 0.7)) +
  geom_text(aes(label = paste0(round(percentage, 1), "%")),
            size = 5,
            position = position_stack(vjust = 0.5), color = "black",
            family = "Arial", fontface = "plain") +
  labs(title = "All", fill = NULL) +
  theme(
    text = element_text(family = "Arial", face = "plain", color = "black"),
    plot.title = element_text(hjust = 0.5, size = 15, margin = margin(t = 10, b = -30)),
    plot.margin = margin(t = 40, r = 10, b = 10, l = 0),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(size = 14),
    legend.box.margin = margin(t = -30, unit = "pt"),
    legend.justification = "center"
  )

queue_pie <- ggplot(queue_gender, aes(x = "", y = percentage, fill = gender)) +
  geom_bar(stat = "identity", width = 1) +
  coord_polar("y", start = 0) +
  theme_void(base_size = 10) +
  facet_wrap(~ study_lab, ncol = 3, nrow = 2, labeller = label_parsed) +
  scale_fill_manual(values = alpha(c("#FF69B4", "#1E90FF"), 0.7)) +
  geom_text(aes(label = paste0(round(percentage, 1), "%")),
            size = 5,
            position = position_stack(vjust = 0.5), color = "black",
            family = "Arial", fontface = "plain") +
  theme(
    text = element_text(family = "Arial", face = "plain", color = "black"),
    strip.text = element_text(size = 14),
    legend.position = "none"
  )

final_plot <- queue_pie + total_pie +
  plot_layout(ncol = 2, widths = c(2.5, 0.8)) +
  plot_annotation(title = NULL,
                  theme = theme(text = element_text(family = "Arial", face = "plain", color = "black")))

ggsave("4.pics_and_tables/F1_clinical_pics/F1_Clin_Gender.tiff", 
       plot = final_plot, width = 10, height = 5.5, units = "in", dpi = 300)

#-------4. BMI ridge plot-------
setwd("D:/research_topic/gut_bacteria_SNP/GT_pro")

cli_whole <- read.csv("2.clinical/clinical_whole.csv", header = TRUE) %>%
  filter(!dataset %in% c("PRJNA541981", "PRJNA399742")) %>%
  filter(!dataset %in% c("PRJEB22863", "PRJNA397906"))

cli_whole$BMI <- as.numeric(cli_whole$BMI)
cli_BMI <- subset(cli_whole, !is.na(BMI))

desired_order <- c("DerosaL_2024","McCullochJA_2022","LeeKA_2022","SpencerCN_2021")
desired_order <- intersect(desired_order, unique(cli_BMI$study))
cli_BMI <- cli_BMI %>% mutate(study = factor(study, levels = desired_order))

spacing <- 2.4
orig_scale <- 2.3
adjusted_scale <- orig_scale / spacing

cli_BMI <- cli_BMI %>%
  mutate(study_num = as.numeric(study),
         y_pos = study_num * spacing)

my3colors <- c(
  "SpencerCN_2021"   = "#ee3f4d",
  "LeeKA_2022"       = "#17becf",
  "McCullochJA_2022" = "#2775b6",
  "DerosaL_2024"     = "#66c18c"
)

present_levels <- levels(droplevels(cli_BMI$study))
breaks_y <- seq_along(present_levels) * spacing
labels_y <- present_levels

p <- ggplot(cli_BMI, aes(x = BMI, y = y_pos, fill = study, color = study)) +
  geom_density_ridges(
    jittered_points = FALSE,
    scale = adjusted_scale,
    rel_min_height = 0.005,
    position = position_points_jitter(height = 0),
    from = 10,
    to = 55,
    alpha = 0.4,
    quantile_lines = TRUE,
    quantiles = 0.5,
    vline_width = 0.5,
    vline_linetype = "dashed",
    bandwidth = 1.85
  ) +
  scale_fill_manual(values = my3colors) +
  scale_color_manual(values = my3colors) +
  labs(x = "BMI", y = "") +
  theme_classic() +
  theme(
    text = element_text(family = "Arial", color = "black"),
    axis.text = element_text(size = 17, family = "Arial", color = "black"),
    axis.title = element_text(size = 17, family = "Arial", color = "black"),
    legend.text = element_text(size = 17, family = "Arial", color = "black"),
    legend.title = element_blank(),
    legend.key.size = unit(0.3, "cm"),
    legend.position = "none"
  ) +
  coord_cartesian(clip = "off") +
  scale_y_continuous(breaks = breaks_y, labels = labels_y,
                     expand = expansion(mult = c(0.04, 0.02)))

ggsave("4.pics_and_tables/F1_clinical_pics/F1_clin_BMI.tiff",
       plot = p, width = 150, height = 140 + 20 * (spacing - 1), units = "mm", dpi = 300)


#-------5. Displaying Response by Datasets-------
setwd("D:/research_topic/gut_bacteria_SNP/GT_pro")

cli_whole <- read.csv("2.clinical/clinical_whole.csv", header = TRUE) %>%
  filter(!dataset %in% c("PRJNA541981", "PRJNA399742"),
         !is.na(response_code))

mycolor2_red_blue <- c("#2775b6", "#ee3f4d")

cli_whole_sub <- cli_whole[, c("study", "cancer_type", "response_code")]

study_n <- cli_whole_sub %>%
  group_by(study) %>%
  summarise(n_total = n(), .groups = "drop")

my_order <- c("FrankelAE_2017", "SpencerCN_2021", 
              "LeeKA_2022", "McCullochJA_2022",
              "RoutyB_2018", "DerosaL_2024")

count_df <- cli_whole_sub %>%
  group_by(study, response_code) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(study) %>%
  mutate(
    percentage = round(count / sum(count), 3),
    response_code = factor(response_code,
                           levels = c(0, 1),
                           labels = c("SD/PD", "CR/PR"))
  ) %>%
  ungroup() %>%
  left_join(study_n, by = "study") %>%
  mutate(study_lab = paste0(study, " (n=", n_total, ")")) %>%
  mutate(study_lab = factor(study_lab,
                            levels = paste0(my_order, " (n=",
                                            study_n$n_total[match(my_order, study_n$study)], ")")))

label_df <- count_df %>%
  group_by(study_lab) %>%
  mutate(
    label_y = ifelse(response_code == "CR/PR", 0.05,
                     sum(percentage[response_code == "CR/PR"]) + 0.05)
  ) %>%
  ungroup()

p <- ggplot(count_df, aes(x = study_lab, y = percentage, fill = response_code)) +
  geom_bar(position = "stack", stat = "identity", alpha = 0.6) +
  geom_text(
    data = label_df,
    aes(x = study_lab, y = label_y, label = sprintf("%.2f", percentage)),
    color = "black",
    size = 13.5,
    family = "Arial",
    vjust = 0
  ) +
  scale_fill_manual(values = rev(mycolor2_red_blue)) +
  scale_y_continuous(breaks = seq(0, 1, 0.25), limits = c(0, 1)) +
  labs(title = "", x = NULL, y = "Percentage", fill = "Response") +
  theme(
    legend.position = "none",
    legend.key = element_rect(fill = NA),
    legend.text = element_text(size = 36, family = "Arial", color = "black"),
    legend.title = element_text(size = 36, family = "Arial", color = "black"),
    axis.text.x = element_text(size = 36, family = "Arial", color = "black",
                               angle = 45, hjust = 1),
    axis.text.y = element_text(size = 36, family = "Arial", color = "black"),
    axis.title.x = element_blank(),
    axis.title.y = element_text(size = 39, family = "Arial", color = "black"),
    axis.line = element_line(color = "black", linewidth = 1),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = NA),
    plot.title = element_text(size = 36, family = "Arial", color = "black", hjust = 0.5),
    plot.margin = unit(c(1, 1, 1, 3.2), "cm")
  )

ggsave("4.pics_and_tables/F1_clinical_pics/F1_Clin_Response_0.6.tiff", p,
       width = 14, height = 14, dpi = 300)


#-------6. Displaying PFS12 by Datasets-------
setwd("D:/research_topic/gut_bacteria_SNP/GT_pro")

cli_whole <- read.csv("2.clinical/clinical_whole.csv", header = TRUE) %>%
  filter(!dataset %in% c("PRJNA541981", "PRJNA399742"))

cli_whole_sub <- cli_whole %>%
  filter(!dataset %in% c("PRJEB22863", "PRJNA397906")) %>%
  select(study, cancer_type, pfs_12_months) %>%
  filter(!is.na(pfs_12_months))

cli_whole_sub <- cli_whole_sub %>%
  mutate(pfs_12_months = case_when(
    pfs_12_months == 0 ~ "PFS < 12 months",
    pfs_12_months == 1 ~ "PFS >= 12 months"
  )) %>%
  mutate(pfs_12_months = factor(pfs_12_months, levels = c("PFS < 12 months", "PFS >= 12 months")))

study_n <- cli_whole_sub %>%
  group_by(study) %>%
  summarise(n_total = n(), .groups = "drop")

my_order <- c("SpencerCN_2021", "LeeKA_2022", "McCullochJA_2022", "DerosaL_2024")

count_df <- cli_whole_sub %>%
  group_by(study, cancer_type, pfs_12_months) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(study) %>%
  mutate(percentage = count / sum(count)) %>%
  ungroup() %>%
  left_join(study_n, by = "study") %>%
  mutate(study_lab = paste0(study, " (n=", n_total, ")")) %>%
  mutate(study_lab = factor(study_lab,
                            levels = paste0(my_order, " (n=",
                                            study_n$n_total[match(my_order, study_n$study)], ")")))

count_df <- count_df %>%
  group_by(study_lab) %>%
  mutate(new_col = (1 - cumsum(percentage)) + 0.05) %>%
  ungroup()

mycolor2_green_pink <- c(
  "PFS < 12 months" = "#66c18c",
  "PFS >= 12 months" = "#fed71a"
)

p <- ggplot(count_df, aes(x = study_lab, y = percentage, fill = pfs_12_months)) +
  geom_bar(position = "stack", stat = "identity", alpha = 0.7) +
  labs(title = "", x = "Study", y = "Percentage", fill = NULL) +
  geom_text(aes(y = new_col, label = sprintf("%.2f", percentage)),
            color = "black", size = 13.5, family = "Arial") +
  scale_y_continuous(labels = scales::number_format(accuracy = 0.01), breaks = seq(0, 1, 0.25)) +
  theme(
    text = element_text(family = "Arial"),
    axis.line.x = element_line(color = "black", linewidth = 1),
    axis.line.y = element_line(color = "black", linewidth = 1),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 37, color = "black"),
    axis.text.y = element_text(size = 36, color = "black"),
    axis.title.x = element_blank(),
    axis.title.y = element_text(size = 39, color = "black"),
    plot.title = element_text(hjust = 0.5, size = 36, color = "black"),
    legend.position = "bottom",
    legend.key = element_rect(fill = NA),
    legend.text = element_text(size = 36, color = "black"),
    legend.key.height = unit(2.2, "lines"),
    legend.key.width  = unit(2.2, "lines"),
    panel.grid.major = element_line(colour = NA, linetype = "dashed", linewidth = 0.2),
    panel.grid.minor = element_line(colour = NA),
    panel.background = element_rect(fill = NA),
    plot.margin = margin(t = 2, r = 55, b = 1, l = 62, unit = "mm")
  ) +
  scale_fill_manual(values = mycolor2_green_pink)

ggsave("4.pics_and_tables/F1_clinical_pics/F1_clin_PFS12_0.7.tiff", 
       p, width = 13.8, height = 14.5, units = "in", dpi = 300)
