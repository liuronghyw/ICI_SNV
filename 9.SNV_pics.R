### 9.Visualization of SNVs associated with response and PFS12
### 2026-1-4
### Liao Zhijun

#-------1 plot_response_SNVs---------
plot_snp_response_exact_fixed <- function(
    cohorts_to_include,
    snp_col = "100199|414796|C|T",
    plot_title = NULL,
    plot_width = 8,
    plot_height = 8,
    out_dir = "4.pics_and_tables/F4_snp_pics/response_small",
    save = TRUE,
    sd_label_y = 0.008,
    cli_path = "2.clinical/clinical_whole.csv",
    cohort_files = NULL,
    verbose = TRUE
) {
  library(data.table); library(dplyr); library(ggplot2); library(ggtext)
  fread <- data.table::fread
  
  cli_whole <- read.csv(cli_path, header = TRUE, stringsAsFactors = FALSE)
  cli_whole <- cli_whole[!is.na(cli_whole$response_code), ]
  if (!("id" %in% names(cli_whole))) stop("Missing id column in cli_whole")
  cli_whole$id <- as.character(cli_whole$id)
  
  default_map <- list(
    "FrankelAE_2017"   = list(type = "single", file = "1.rawData/3.snp_data/PRJNA397906.csv"),
    "SpencerCN_2021"   = list(type = "single", file = "1.rawData/3.snp_data/PRJNA770295.csv"),
    "McCullochJA_2022" = list(type = "single", file = "1.rawData/3.snp_data/PRJNA762360.csv"),
    "LeeKA_2022"       = list(type = "split",  base_path = "1.rawData/3.snp_data/PRJEB43119_split/PRJEB43119_", n_files = 8),
    "RoutyB_2018"      = list(type = "split",  base_path = "1.rawData/3.snp_data/PRJEB22863_split/PRJEB22863_", n_files = 4),
    "DerosaL_2024"     = list(type = "split",  base_path = "1.rawData/3.snp_data/PRJNA1023797_split/PRJNA1023797_", n_files = 12)
  )
  if (!is.null(cohort_files)) default_map <- modifyList(default_map, cohort_files)
  
  miss <- setdiff(cohorts_to_include, names(default_map))
  if (length(miss) > 0) stop("The following cohorts are not defined in cohort_files mapping: ", paste(miss, collapse = ", "))
  
  if (save && !dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  try_read_single_exact <- function(filepath, snp_col) {
    if (!file.exists(filepath)) return(list(ok = FALSE, reason = "File does not exist"))
    hdr <- tryCatch(names(fread(filepath, nrows = 0)), error = function(e) NULL)
    if (is.null(hdr)) return(list(ok = FALSE, reason = "Cannot read file header"))
    if (!(snp_col %in% hdr)) return(list(ok = FALSE, reason = "File header does not contain exact SNP column"))
    dt <- tryCatch(fread(filepath, select = c("V1", snp_col)), error = function(e) NULL)
    if (is.null(dt)) return(list(ok = FALSE, reason = "Failed to read columns"))
    return(list(ok = TRUE, data = dt, file = filepath))
  }
  
  try_find_in_split_exact <- function(base_path, n_files, snp_col) {
    files <- paste0(base_path, 1:n_files, ".csv")
    files <- files[file.exists(files)]
    if (length(files) == 0) return(list(ok = FALSE, reason = paste0("No csv files in split directory: ", base_path)))
    for (f in files) {
      hdr <- tryCatch(names(fread(f, nrows = 0)), error = function(e) NULL)
      if (is.null(hdr)) next
      if (snp_col %in% hdr) {
        dt <- tryCatch(fread(f, select = c("V1", snp_col)), error = function(e) NULL)
        if (is.null(dt)) return(list(ok = FALSE, reason = "Failed to read split column"))
        return(list(ok = TRUE, data = dt, file = f))
      }
    }
    return(list(ok = FALSE, reason = "Exact SNP column not found in split files"))
  }
  
  snp_data_list <- list()
  skipped <- data.frame(dataset = character(0), reason = character(0), stringsAsFactors = FALSE)
  used_files <- list()
  
  for (cohort in cohorts_to_include) {
    info <- default_map[[cohort]]
    if (is.null(info)) {
      skipped <- rbind(skipped, data.frame(dataset = cohort, reason = "Cohort mapping not defined", stringsAsFactors = FALSE))
      next
    }
    
    if (is.null(info$type) || info$type == "single") {
      res <- try_read_single_exact(info$file, snp_col)
      if (!isTRUE(res$ok)) {
        skipped <- rbind(skipped, data.frame(dataset = cohort, reason = res$reason, stringsAsFactors = FALSE))
        if (verbose) message("Skipping ", cohort, ": ", res$reason)
        next
      }
      dt <- res$data
      if ("V1" %in% names(dt)) names(dt)[names(dt) == "V1"] <- "id"
      dt$id <- as.character(dt$id)
      snp_data_list[[cohort]] <- dt
      used_files[[cohort]] <- list(type = "single", file = res$file)
      if (verbose) message("Read single file: ", cohort, " <- ", res$file)
    } else if (info$type == "split") {
      res <- try_find_in_split_exact(info$base_path, info$n_files, snp_col)
      if (!isTRUE(res$ok)) {
        skipped <- rbind(skipped, data.frame(dataset = cohort, reason = res$reason, stringsAsFactors = FALSE))
        if (verbose) message("Skipping ", cohort, ": ", res$reason)
        next
      }
      dt <- res$data
      if ("V1" %in% names(dt)) names(dt)[names(dt) == "V1"] <- "id"
      dt$id <- as.character(dt$id)
      snp_data_list[[cohort]] <- dt
      used_files[[cohort]] <- list(type = "split", file = res$file)
      if (verbose) message("Read split file: ", cohort, " <- ", res$file)
    } else {
      skipped <- rbind(skipped, data.frame(dataset = cohort, reason = "Unknown mapping type", stringsAsFactors = FALSE))
      if (verbose) message("Skipping ", cohort, ": Unknown mapping type")
    }
  }
  
  if (length(snp_data_list) == 0) stop("No cohort data read (please check cohorts_to_include and exact snp_col match); skipped:\n",
                                       paste0(skipped$dataset, ":", skipped$reason, collapse = "; "))
  
  normalize_snp_dt <- function(dt) {
    dt_df <- as.data.frame(dt)
    hdr <- names(dt_df)
    if ("V1" %in% hdr) names(dt_df)[names(dt_df) == "V1"] <- "id"
    hdr2 <- names(dt_df)
    if (!("temp" %in% hdr2)) {
      candidates <- hdr2[hdr2 != "id"]
      if (length(candidates) >= 1) {
        names(dt_df)[names(dt_df) == candidates[1]] <- "temp"
      } else stop("Cannot identify SNP column (normalize)")
    }
    dt_df$id <- as.character(dt_df$id)
    dt_df$temp <- as.numeric(as.character(dt_df$temp))
    return(dt_df)
  }
  
  process_one <- function(dt, dataset_name) {
    dt2 <- normalize_snp_dt(dt)
    test_join <- suppressWarnings(dplyr::inner_join(dt2[, c("id", setdiff(names(dt2), "id")[1])], cli_whole, by = "id"))
    if (nrow(test_join) == 0) stop("inner_join resulted in 0 rows (id mismatch) - check cli_whole vs SNP table id")
    dt2 <- dt2 %>%
      dplyr::rename(id = id, temp = temp) %>%
      dplyr::inner_join(cli_whole, by = "id") %>%
      dplyr::mutate(
        response = ifelse(response_code == 0, "SD/PD", "CR/PR"),
        response = factor(response, levels = c("SD/PD", "CR/PR")),
        subtybe = dplyr::case_when(
          temp <= 0.01 ~ "Reference allele",
          temp >= 0.99 ~ "Alternative allele",
          TRUE ~ "Intermediate"
        ),
        dataset = dataset_name
      ) %>%
      dplyr::filter(subtybe %in% c("Reference allele", "Alternative allele")) %>%
      dplyr::group_by(dataset, study, subtybe, response) %>%
      dplyr::summarise(n = dplyr::n(), .groups = "drop") %>%
      dplyr::group_by(dataset, study, subtybe) %>%
      dplyr::mutate(percentage = n / sum(n)) %>%
      dplyr::ungroup()
    return(dt2)
  }
  
  combined_list <- list()
  for (cohort in cohorts_to_include) {
    if (!is.null(snp_data_list[[cohort]])) {
      ok <- tryCatch({
        combined_list[[cohort]] <- process_one(snp_data_list[[cohort]], cohort)
        TRUE
      }, error = function(e) {
        skipped <<- rbind(skipped, data.frame(dataset = cohort, reason = paste0("Processing error: ", e$message), stringsAsFactors = FALSE))
        if (verbose) message("Failed to process cohort: ", cohort, " -> ", e$message)
        FALSE
      })
    }
  }
  
  if (length(combined_list) == 0) stop("All cohort processing failed; check skipped:\n", paste0(skipped$dataset, ":", skipped$reason, collapse = "; "))
  
  combined <- dplyr::bind_rows(combined_list)
  present <- intersect(cohorts_to_include, unique(combined$dataset))
  combined$dataset <- gsub("_", "\n_", combined$dataset)
  combined$dataset <- factor(combined$dataset, levels = gsub("_", "\n_", present))
  
  subtybe_counts <- combined %>% group_by(dataset, subtybe) %>% summarise(total_n = sum(n), .groups = "drop")
  combined <- combined %>% left_join(subtybe_counts, by = c("dataset", "subtybe")) %>% mutate(subtybe_label = paste0(subtybe, " (n=", total_n, ")"))
  
  cr_pct_df <- combined %>% filter(response == "CR/PR") %>% select(dataset, study, subtybe, cr_pct = percentage)
  
  sd_label_y_fixed <- sd_label_y
  
  label_df <- combined %>%
    left_join(cr_pct_df, by = c("dataset", "study", "subtybe")) %>%
    mutate(cr_pct = ifelse(is.na(cr_pct), 0, cr_pct)) %>%
    rowwise() %>%
    mutate(
      sd_offset = pmax(0.04, 0.06 * percentage),
      sd_label_y = ifelse(
        cr_pct > 0,
        pmin(cr_pct + sd_offset, cr_pct + percentage - 0.005),
        percentage / 2
      ),
      label_y = case_when(
        response == "CR/PR" & cr_pct > 0 ~ sd_label_y_fixed,
        response == "CR/PR" & cr_pct == 0 ~ NA_real_,
        response == "SD/PD" & cr_pct > 0 ~ sd_label_y,
        response == "SD/PD" & cr_pct == 0 ~ percentage / 2,
        TRUE ~ percentage / 2
      ),
      vjust_val = case_when(response == "CR/PR" ~ 0, TRUE ~ 0.5),
      label_text = sprintf("%.2f", percentage)
    ) %>%
    ungroup() %>%
    select(-sd_offset, -sd_label_y)
  
  mycolor2_red_blue <- c("CR/PR" = "#2775b6", "SD/PD" = "#ee3f4d")
  desired_bar_width <- 0.9
  desired_x_add <- 0.65
  
  p_combined <- ggplot(combined, aes(x = subtybe_label, y = percentage, fill = response)) +
    geom_col(position = "stack", width = desired_bar_width, alpha = 0.7) +
    geom_text(
      data = label_df %>% filter(!is.na(label_y)),
      aes(x = subtybe_label, y = label_y, label = label_text, vjust = vjust_val),
      color = "black", family = "Arial", size = 7.6, inherit.aes = FALSE
    ) +
    scale_fill_manual(values = mycolor2_red_blue) +
    scale_y_continuous(breaks = seq(0, 1, 0.25), limits = c(0, 1)) +
    scale_x_discrete(expand = expansion(add = c(desired_x_add, desired_x_add))) +
    facet_wrap(~ dataset, nrow = 1, scales = "free_x") +
    labs(title = ifelse(is.null(plot_title), "", plot_title), x = NULL, y = "Percentage", fill = NULL) +
    theme_minimal(base_family = "Arial") +
    theme(
      text = element_text(family = "Arial", color = "black"),
      legend.position = "bottom",
      legend.key = element_rect(fill = NA),
      legend.text = element_text(size = 24, family = "Arial", color = "black"),
      axis.text.x = element_text(size = 24, angle = 45, hjust = 1, vjust = 1, family = "Arial", color = "black"),
      axis.text.y = element_text(size = 24, family = "Arial", color = "black"),
      axis.title.y = element_text(size = 26, family = "Arial", color = "black"),
      strip.text = element_text(size = 26, family = "Arial", color = "black"),
      plot.margin = margin(t = 10, r = 10, b = 22, l = 50, unit = "pt"),
      panel.grid = element_blank(),
      plot.title = ggtext::element_markdown(size = 29, hjust = 0.5, lineheight = 1.2, family = "Arial"),
      panel.spacing.x = unit(1.2, "lines")
    )
  
  if (save) {
    safe_snp <- gsub("[^A-Za-z0-9]", "_", snp_col)
    safe_coh <- gsub("[^A-Za-z0-9]", "_", paste(cohorts_to_include, collapse = "_"))
    out_file <- file.path(out_dir, paste0(safe_coh, "_", safe_snp, ".png"))
    ggplot2::ggsave(filename = out_file, plot = p_combined, width = plot_width, height = plot_height, dpi = 300)
    if (verbose) message("Plot saved: ", out_file)
  }
  
  return(list(plot = p_combined, data = combined, label_data = label_df, skipped = skipped, used_files = used_files))
}

# ------Example usage---------
#102545|1098229|G|C Faecalibacterium prausnitzii_B S-ribosylhomocysteine lyase (LuxS, AI-2 synthase)
res <- plot_snp_response_exact_fixed(
  cohorts_to_include = c("SpencerCN_2021","LeeKA_2022","RoutyB_2018","DerosaL_2024"),
  snp_col = "102545|1098229|G|C",
  plot_title = "<i>Faecalibacterium prausnitzii_B</i>:snp(1098229|G|C)<br>Meta effect = 1.46 ; Meta <i>P</i> = 1.25 × 10<sup>-4</sup>",
  plot_width = 14, plot_height = 9,
  out_dir = "4.pics_and_tables/F4_snp_pics/response_small",
  save = TRUE,
  verbose = TRUE)

#102272|2701334|G|A Faecalibacterium prausnitzii_D Arginine transport ATP-binding protein ArtM
res <- plot_snp_response_exact_fixed(
  cohorts_to_include = c("SpencerCN_2021","LeeKA_2022","McCullochJA_2022","RoutyB_2018","DerosaL_2024"),
  snp_col = "102272|2701334|G|A",
  plot_title = "<i>Faecalibacterium prausnitzii_D</i>:snp(2701334|G|A)<br>Meta effect = -1.49 ; Meta <i>P</i> = 7.51 × 10<sup>-5</sup>",
  plot_width = 15, plot_height = 9,
  out_dir = "4.pics_and_tables/F4_snp_pics/response_small",
  save = TRUE,
  verbose = TRUE)

#---------2 plot_pfs12_SNVs--------
plot_snp_pfs12 <- function(
    cohorts_to_include = c("SpencerCN_2021", "LeeKA_2022", "McCullochJA_2022", "DerosaL_2024"),
    snp_col = "101500|3136583|C|T",
    plot_title = "<i>Clostridium_AJ phoceensis</i>:snp(3136583|C|T)<br>Meta effect = -1.24 ; Meta <i>P</i> = 4.37 × 10<sup>-4</sup>",
    plot_width = 12,
    plot_height = 8,
    out_dir = "4.pics_and_tables/F4_snp_pics/pfs12_small",
    save = TRUE,
    verbose = TRUE,
    sd_label_y_fixed = 0.008,
    bar_width = 0.9,
    group_spacing = 0.65
) {
  
  if(verbose) message("Processing SNP: ", snp_col)
  
  cli_whole <- read.csv("2.clinical/clinical_whole.csv", header = TRUE)
  cli_whole <- cli_whole[!is.na(cli_whole$pfs_12_months), ]
  
  cohort_files <- list(
    "SpencerCN_2021" = list(file = "1.rawData/3.snp_data/PRJNA770295.csv", 
                            col_select = c("V1", snp_col)),
    "LeeKA_2022" = list(type = "split", base_path = "1.rawData/3.snp_data/PRJEB43119_split/PRJEB43119_", 
                        n_files = 8, col_select = c("V1", snp_col)),
    "McCullochJA_2022" = list(file = "1.rawData/3.snp_data/PRJNA762360.csv", 
                              col_select = c("V1", snp_col)),
    "DerosaL_2024" = list(type = "split", base_path = "1.rawData/3.snp_data/PRJNA1023797_split/PRJNA1023797_", 
                          n_files = 12, col_select = c("V1", snp_col))
  )
  
  cohort_order <- c("SpencerCN_2021", "LeeKA_2022", "McCullochJA_2022", "DerosaL_2024")
  
  cohorts_to_process <- intersect(cohort_order, cohorts_to_include)
  cohorts_to_process <- cohort_order[cohort_order %in% cohorts_to_process]
  
  if(verbose) message("Processing cohorts in order: ", paste(cohorts_to_process, collapse = ", "))
  
  snp_data_list <- list()
  
  for(cohort in cohorts_to_process) {
    if(!cohort %in% names(cohort_files)) {
      warning(paste("Cohort", cohort, "not in predefined cohort list, skipping"))
      next
    }
    
    cohort_info <- cohort_files[[cohort]]
    
    if(is.null(cohort_info$type) || cohort_info$type == "single") {
      if(file.exists(cohort_info$file)) {
        snp_data_list[[cohort]] <- fread(cohort_info$file, 
                                         select = cohort_info$col_select)
        if(verbose) message("Read: ", cohort)
      } else {
        warning(paste("File does not exist:", cohort_info$file))
      }
    } else if(cohort_info$type == "split") {
      snp_file <- NULL
      files <- paste0(cohort_info$base_path, 1:cohort_info$n_files, ".csv")
      
      for(f in files) {
        if(file.exists(f)) {
          header <- names(fread(f, nrows = 0))
          if(snp_col %in% header) {
            snp_file <- f
            break
          }
        }
      }
      
      if(!is.null(snp_file)) {
        snp_data_list[[cohort]] <- fread(snp_file, 
                                         select = cohort_info$col_select)
        if(verbose) message("Read: ", cohort, " - file: ", basename(snp_file))
      } else {
        warning(paste("No file containing target SNP found:", cohort))
      }
    }
  }
  
  if(length(snp_data_list) == 0) {
    stop("No cohort data successfully read, please check cohort names and file paths")
  }
  
  mycolor2_red_blue <- c("PFS >= 12 months" = "#fed71a", "PFS < 12 months" = "#66c18c")
  
  normalize_snp_dt <- function(dt) {
    dt_df <- as.data.frame(dt)
    hdr <- names(dt_df)
    if ("V1" %in% hdr) names(dt_df)[names(dt_df) == "V1"] <- "id"
    hdr2 <- names(dt_df)
    if (!("temp" %in% hdr2)) {
      candidates <- hdr2[hdr2 != "id"]
      if (length(candidates) >= 1) {
        names(dt_df)[names(dt_df) == candidates[1]] <- "temp"
      } else {
        stop("Cannot identify SNP column")
      }
    }
    return(dt_df)
  }
  
  process_one <- function(dt, dataset_name) {
    dt2 <- normalize_snp_dt(dt)
    dt2 <- dt2 %>%
      dplyr::rename(id = id, temp = temp) %>%
      inner_join(cli_whole, by = "id") %>%
      mutate(
        pfs12 = ifelse(pfs_12_months == 0, "PFS < 12 months", "PFS >= 12 months"),
        pfs12 = factor(pfs12, levels = c("PFS < 12 months", "PFS >= 12 months")),
        subtybe = case_when(
          temp <= 0.01 ~ "Reference allele",
          temp >= 0.99 ~ "Alternative allele",
          TRUE ~ "Intermediate"
        ),
        dataset = dataset_name
      ) %>%
      filter(!is.na(pfs12)) %>%
      filter(subtybe %in% c("Reference allele", "Alternative allele")) %>%
      group_by(dataset, study, subtybe, pfs12) %>%
      summarise(n = n(), .groups = "drop") %>%
      group_by(dataset, study, subtybe) %>%
      mutate(percentage = n / sum(n)) %>%
      ungroup()
    return(dt2)
  }
  
  combined_list <- list()
  for(cohort_name in cohorts_to_process) {
    if(cohort_name %in% names(snp_data_list)) {
      combined_list[[cohort_name]] <- process_one(snp_data_list[[cohort_name]], cohort_name)
    }
  }
  
  combined <- bind_rows(combined_list)
  combined$dataset <- gsub("_", "\n_", combined$dataset)
  
  combined$dataset <- factor(combined$dataset, 
                             levels = gsub("_", "\n_", cohorts_to_process))
  
  subtybe_counts <- combined %>%
    group_by(dataset, subtybe) %>%
    summarise(total_n = sum(n), .groups = "drop")
  
  combined <- combined %>%
    left_join(subtybe_counts, by = c("dataset", "subtybe")) %>%
    mutate(
      subtybe_label = paste0(subtybe, " (n=", total_n, ")")
    )
  
  cr_pct_df <- combined %>%
    filter(pfs12 == "PFS >= 12 months") %>%
    select(dataset, study, subtybe, cr_pct = percentage)
  
  label_df <- combined %>%
    left_join(cr_pct_df, by = c("dataset", "study", "subtybe")) %>%
    mutate(cr_pct = ifelse(is.na(cr_pct), 0, cr_pct)) %>%
    rowwise() %>%
    mutate(
      sd_offset = pmax(0.04, 0.06 * percentage),
      sd_label_y = ifelse(
        cr_pct > 0,
        pmin(cr_pct + sd_offset, cr_pct + percentage - 0.005),
        percentage / 2
      ),
      label_y = case_when(
        pfs12 == "PFS >= 12 months" & cr_pct > 0 ~ sd_label_y_fixed,
        pfs12 == "PFS >= 12 months" & cr_pct == 0 ~ NA_real_,
        pfs12 == "PFS < 12 months" & cr_pct > 0 ~ sd_label_y,
        pfs12 == "PFS < 12 months" & cr_pct == 0 ~ percentage / 2,
        TRUE ~ percentage / 2
      ),
      vjust_val = case_when(pfs12 == "PFS >= 12 months" ~ 0, TRUE ~ 0.5),
      label_text = sprintf("%.2f", percentage)
    ) %>%
    ungroup() %>%
    select(-sd_offset, -sd_label_y)
  
  p_combined <- ggplot(combined, aes(x = subtybe_label, y = percentage, fill = pfs12)) +
    geom_col(position = "stack", width = bar_width, alpha = 0.7) +
    geom_text(
      data = label_df %>% filter(!is.na(label_y)),
      aes(x = subtybe_label, y = label_y, label = label_text, vjust = vjust_val),
      color = "black",
      family = "Arial",
      size = 7.6,
      inherit.aes = FALSE
    ) +
    scale_fill_manual(values = mycolor2_red_blue) +
    scale_y_continuous(breaks = seq(0, 1, 0.25), limits = c(0, 1)) +
    scale_x_discrete(expand = expansion(add = c(group_spacing, group_spacing))) +
    facet_wrap(~ dataset, nrow = 1, scales = "free_x") +
    labs(title = plot_title, x = NULL, y = "Percentage", fill = NULL) +
    theme_minimal(base_family = "Arial") +
    theme(
      text = element_text(family = "Arial", color = "black"),
      legend.position = "bottom",
      legend.key = element_rect(fill = NA),
      legend.text = element_text(size = 24, family = "Arial", color = "black"),
      axis.text.x = element_text(size = 24, angle = 45, hjust = 1, vjust = 1, family = "Arial", color = "black"),
      axis.text.y = element_text(size = 24, family = "Arial", color = "black"),
      axis.title.y = element_text(size = 26, family = "Arial", color = "black"),
      strip.text = element_text(size = 26, face = "plain", family = "Arial", color = "black"),
      plot.margin = margin(t = 10, r = 10, b = 22, l = 50, unit = "pt"),
      panel.grid = element_blank(),
      plot.title = ggtext::element_markdown(
        size = 29,
        hjust = 0.5,
        lineheight = 1.2,
        family = "Arial",
        face = "plain",
        color = "black"
      )
    )
  
  if(save) {
    if(!dir.exists(out_dir)) {
      dir.create(out_dir, recursive = TRUE)
      if(verbose) message("Created output directory: ", out_dir)
    }
    
    snp_info <- gsub("\\|", "_", snp_col)
    bacteria_name <- gsub("<i>|</i>|:.*", "", plot_title)
    bacteria_name <- gsub(" ", "_", bacteria_name)
    
    output_filename <- file.path(out_dir, paste0(bacteria_name, "_", snp_info, ".png"))
    
    ggsave(
      filename = output_filename,
      plot     = p_combined,
      width    = plot_width,
      height   = plot_height,
      dpi      = 300
    )
    
    if(verbose) message("Plot saved to: ", output_filename)
  }
  
  return(list(plot = p_combined, data = combined, label_data = label_df))
}

# --- Example usage-----------
#101500|3136583|C|T Clostridium_AJ phoceensis missense ispG
res <- plot_snp_pfs12(
  cohorts_to_include = c("SpencerCN_2021", "LeeKA_2022", "McCullochJA_2022", "DerosaL_2024"),
  snp_col = "101500|3136583|C|T",
  plot_title = "<i>Clostridium_AJ phoceensis</i>:snp(3136583|C|T)<br>Meta effect = -1.24 ; Meta <i>P</i> = 4.37 × 10<sup>-4</sup>",
  plot_width = 12, 
  plot_height = 9,
  out_dir = "4.pics_and_tables/F4_snp_pics/pfs12_small",
  save = TRUE,
  verbose = TRUE
)