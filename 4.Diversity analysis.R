### Diversity Calculation and Visualization
### 2026-1-4
### Liao zhijun


library(data.table)
library(dplyr)
library(vegan)
library(metafor)
library(parallel)
library(parallel)
library(foreach)

#-----1.1 Strain-level Shannon (response)----------
setwd("D:/research_topic/gut_bacteria_SNP/GT_pro")

clin <- fread("2.clinical/clinical_whole.csv", data.table = FALSE, check.names = FALSE, stringsAsFactors = FALSE)
clin <- clin %>% filter(!is.na(response_code))
if ("id" %in% colnames(clin)) { rownames(clin) <- clin$id; clin$id <- NULL }

clin$response_code <- as.character(clin$response_code)
clin$response_code[clin$response_code == "0"] <- "SD/PD"
clin$response_code[clin$response_code == "1"] <- "CR/PR"

read_strain <- function(path) {
  dat <- fread(path, header = TRUE, data.table = FALSE, check.names = FALSE, stringsAsFactors = FALSE)
  rownames(dat) <- dat[,1]
  dat <- dat[,-1, drop = FALSE]
  colnames(dat) <- trimws(colnames(dat))
  return(dat)
}

strain_list <- list(
  PRJNA397906  = read_strain("1.rawData/4.strain_data/PRJNA397906_relab.tsv"),
  PRJNA770295  = read_strain("1.rawData/4.strain_data/PRJNA770295_relab.tsv"),
  PRJEB43119   = read_strain("1.rawData/4.strain_data/PRJEB43119_relab.tsv"),
  PRJNA762360  = read_strain("1.rawData/4.strain_data/PRJNA762360_relab.tsv"),
  PRJEB22863   = read_strain("1.rawData/4.strain_data/PRJEB22863_relab.tsv"),
  PRJNA1023797 = read_strain("1.rawData/4.strain_data/PRJNA1023797_relab.tsv")
)

name_map <- c(
  PRJNA397906  = "FrankelAE_2017",
  PRJNA770295  = "SpencerCN_2021",
  PRJEB43119   = "LeeKA_2022",
  PRJNA762360  = "McCullochJA_2022",
  PRJEB22863   = "RoutyB_2018",
  PRJNA1023797 = "DerosaL_2024"
)

calc_shannon_for_cohort <- function(strain_df, clin_df, cohort_name) {
  common_samples <- intersect(colnames(strain_df), rownames(clin_df))
  if (length(common_samples) == 0) return(NULL)
  sp_sub <- strain_df[, common_samples, drop = FALSE]
  sp_sub[] <- lapply(sp_sub, function(x) as.numeric(as.character(x)))
  sp_t <- as.data.frame(t(sp_sub))
  row_sums <- rowSums(sp_t)
  if (any(row_sums == 0)) {
    zero_idx <- which(row_sums == 0)
    sp_t[zero_idx, ] <- NA
  }
  nonzero_idx <- which(row_sums > 0)
  if (length(nonzero_idx) > 0) {
    sp_t[nonzero_idx, ] <- sweep(sp_t[nonzero_idx, , drop = FALSE], 1, row_sums[nonzero_idx], "/")
  }
  sh_vals <- tryCatch({ diversity(sp_t, index = "shannon") }, error = function(e) rep(NA_real_, nrow(sp_t)))
  names(sh_vals) <- rownames(sp_t)
  data.frame(sample = names(sh_vals), shannon = as.numeric(sh_vals), cohort = cohort_name, stringsAsFactors = FALSE)
}

shannon_list <- lapply(names(strain_list), function(nm) calc_shannon_for_cohort(strain_list[[nm]], clin, nm))
shannon_all <- bind_rows(shannon_list[!sapply(shannon_list, is.null)])
if (nrow(shannon_all) == 0) stop("No sample-level Shannon computed. Check files and clinical sample IDs.")

shannon_all$cohort <- unname(name_map[shannon_all$cohort])
shannon_all$response_code <- as.character(clin[shannon_all$sample, "response_code"])
shannon_all <- shannon_all %>% filter(!is.na(shannon))

cohorts <- unique(shannon_all$cohort)
res_list <- list()
for (c in cohorts) {
  dd <- shannon_all %>% filter(cohort == c)
  x1 <- dd$shannon[dd$response_code == "SD/PD"]
  x2 <- dd$shannon[dd$response_code == "CR/PR"]
  n1 <- length(x1); n2 <- length(x2)
  mean1 <- if (n1>0) mean(x1, na.rm=TRUE) else NA_real_
  mean2 <- if (n2>0) mean(x2, na.rm=TRUE) else NA_real_
  sd1 <- if (n1>1) sd(x1, na.rm=TRUE) else NA_real_
  sd2 <- if (n2>1) sd(x2, na.rm=TRUE) else NA_real_
  hedges_g <- NA_real_; se_g <- NA_real_; p_pooledt <- NA_real_; t_stat <- NA_real_; df_t <- NA_real_
  if (n1 >= 2 && n2 >= 2 && !is.na(sd1) && !is.na(sd2) && sd1 > 0 && sd2 > 0) {
    pooled_sd <- sqrt(((n1 - 1) * sd1^2 + (n2 - 1) * sd2^2) / (n1 + n2 - 2))
    if (!is.na(pooled_sd) && pooled_sd > 0) {
      cohens_d <- (mean2 - mean1) / pooled_sd
      Ntot <- n1 + n2
      J <- if ((4 * Ntot - 9) > 0) 1 - (3 / (4 * Ntot - 9)) else 1
      hedges_g <- cohens_d * J
      var_d <- (n1 + n2) / (n1 * n2) + (cohens_d^2) / (2 * (n1 + n2))
      var_g <- (J^2) * var_d
      se_g <- sqrt(var_g)
    }
  }
  if (n1 >= 2 && n2 >= 2) {
    tt <- tryCatch(t.test(x2, x1, var.equal = TRUE), error = function(e) NULL)
    if (!is.null(tt)) { p_pooledt <- tt$p.value; t_stat <- as.numeric(tt$statistic); df_t <- as.numeric(tt$parameter) }
  }
  res_list[[c]] <- data.frame(cohort = c, n_grp1 = n1, n_grp2 = n2, mean_grp1 = mean1, mean_grp2 = mean2,
                              sd_grp1 = sd1, sd_grp2 = sd2, hedges_g = hedges_g, se_g = se_g,
                              t_stat = t_stat, df = df_t, p_pooledt = p_pooledt, stringsAsFactors = FALSE)
}
all_cohort_stats <- bind_rows(res_list)

meta_df <- all_cohort_stats %>% mutate(hedges_g = as.numeric(hedges_g), se_g = as.numeric(se_g)) %>% filter(!is.na(hedges_g) & !is.na(se_g) & se_g > 0)
message("Cohorts available for meta-analysis:", nrow(meta_df))
if (nrow(meta_df) >= 2) {
  res_fe <- rma(yi = meta_df$hedges_g, sei = meta_df$se_g, method = "FE", slab = meta_df$cohort)
  het_Q <- res_fe$QE; het_p <- res_fe$QEp; het_I2 <- res_fe$I2
  meta_summary_fe <- data.frame(model = "Fixed_effect_FE", metric = "shannon_strain", k = res_fe$k,
                                estimate = as.numeric(res_fe$b), se = res_fe$se, zval = res_fe$zval,
                                pval = res_fe$pval, ci.lb = res_fe$ci.lb, ci.ub = res_fe$ci.ub,
                                tau2 = ifelse(!is.null(res_fe$tau2), res_fe$tau2, 0), I2 = ifelse(!is.null(res_fe$I2), res_fe$I2, 0),
                                het_Q = het_Q, het_p = het_p, stringsAsFactors = FALSE)
  write.csv(meta_summary_fe, "7.draw/1.1alpha_all/shannon_strain_response.csv", row.names = FALSE)
}

-----#1.2 gene_shannon_meta_response-----
# 1.2 Gene-level Shannon (response)
clin <- fread("2.clinical/clinical_whole.csv", data.table = FALSE, check.names = FALSE, stringsAsFactors = FALSE)
clin <- clin %>% filter(!is.na(response_code))
if ("id" %in% colnames(clin)) { rownames(clin) <- clin$id; clin$id <- NULL }

resp_chr <- as.character(clin$response_code)
resp_mapped <- rep(NA_character_, length(resp_chr))
resp_mapped[resp_chr == "0"] <- "SD/PD"
resp_mapped[resp_chr == "1"] <- "CR/PR"
resp_mapped[resp_chr %in% c("SD/PD","CR/PR")] <- resp_chr[resp_chr %in% c("SD/PD","CR/PR")]
clin$response_code <- factor(resp_mapped, levels = c("SD/PD","CR/PR"))

cohort_files <- c(
  PRJNA397906  = "1.rawData/1.genefamilies_data/PRJNA397906_genefamilies_relab_ko_unstratified.tsv",
  PRJNA770295  = "1.rawData/1.genefamilies_data/PRJNA770295_genefamilies_relab_ko_unstratified.tsv",
  PRJEB43119   = "1.rawData/1.genefamilies_data/PRJEB43119_genefamilies_relab_ko_unstratified.tsv",
  PRJNA762360  = "1.rawData/1.genefamilies_data/PRJNA762360_genefamilies_relab_ko_unstratified.tsv",
  PRJEB22863   = "1.rawData/1.genefamilies_data/PRJEB22863_genefamilies_relab_ko_unstratified.tsv",
  PRJNA1023797 = "1.rawData/1.genefamilies_data/PRJNA1023797_genefamilies_relab_ko_unstratified.tsv"
)

name_map <- c(
  PRJNA397906  = "FrankelAE_2017",
  PRJNA770295  = "SpencerCN_2021",
  PRJEB43119   = "LeeKA_2022",
  PRJNA762360  = "McCullochJA_2022",
  PRJEB22863   = "RoutyB_2018",
  PRJNA1023797 = "DerosaL_2024"
)

shannon_per_sample_list <- list()
for (cohort_id in names(cohort_files)) {
  fp <- cohort_files[[cohort_id]]
  if (!file.exists(fp)) next
  ko_raw <- fread(fp, header = TRUE, data.table = FALSE, check.names = FALSE, sep = "\t", stringsAsFactors = FALSE)
  if (ncol(ko_raw) < 2) next
  ko_ids <- as.character(ko_raw[[1]])
  ko_df <- ko_raw[, -1, drop = FALSE]
  rownames(ko_df) <- ko_ids
  colnames(ko_df) <- gsub("_kneaddata.RPKs", "", colnames(ko_df))
  common_samples <- intersect(colnames(ko_df), rownames(clin))
  if (length(common_samples) == 0) next
  ko_sub <- ko_df[, common_samples, drop = FALSE]
  ko_sub[] <- lapply(ko_sub, function(x) as.numeric(as.character(x)))
  sh_vals <- tryCatch({ diversity(t(ko_sub), index = "shannon") }, error = function(e) stop("Error computing Shannon for cohort ", cohort_id, ": ", e$message))
  sh_df <- data.frame(sample = names(sh_vals), shannon = as.numeric(sh_vals), cohort = name_map[cohort_id], stringsAsFactors = FALSE)
  sh_df$response_code <- as.character(clin[sh_df$sample, "response_code"])
  shannon_per_sample_list[[cohort_id]] <- sh_df
}
all_shannon <- do.call(rbind, shannon_per_sample_list)
sh_df_all <- all_shannon
sh_df_all$response_code <- as.character(sh_df_all$response_code)
sh_df_all$response_code[sh_df_all$response_code == "0"] <- "SD/PD"
sh_df_all$response_code[sh_df_all$response_code == "1"] <- "CR/PR"

cohorts <- unique(sh_df_all$cohort)
res_list <- list()
for (c in cohorts) {
  dd <- sh_df_all %>% filter(cohort == c)
  x_SD <- dd$shannon[dd$response_code == "SD/PD"]
  x_CR <- dd$shannon[dd$response_code == "CR/PR"]
  n1 <- length(x_SD); n2 <- length(x_CR)
  mean1 <- if (n1>0) mean(x_SD, na.rm=TRUE) else NA_real_
  mean2 <- if (n2>0) mean(x_CR, na.rm=TRUE) else NA_real_
  sd1 <- if (n1>1) sd(x_SD, na.rm=TRUE) else NA_real_
  sd2 <- if (n2>1) sd(x_CR, na.rm=TRUE) else NA_real_
  hedges_g <- NA_real_; se_g <- NA_real_; p_welch <- NA_real_; t_stat <- NA_real_; df_t <- NA_real_
  if (n1 >= 2 && n2 >= 2 && !is.na(sd1) && !is.na(sd2) && sd1 > 0 && sd2 > 0) {
    pooled_sd <- sqrt(((n1 - 1) * sd1^2 + (n2 - 1) * sd2^2) / (n1 + n2 - 2))
    if (!is.na(pooled_sd) && pooled_sd > 0) {
      cohens_d <- (mean2 - mean1) / pooled_sd
      Ntot <- n1 + n2
      J <- if ((4 * Ntot - 9) > 0) 1 - (3 / (4 * Ntot - 9)) else 1
      hedges_g <- cohens_d * J
      var_d <- (n1 + n2) / (n1 * n2) + (cohens_d^2) / (2 * (n1 + n2))
      var_g <- (J^2) * var_d
      se_g <- sqrt(var_g)
    }
  }
  if (n1 >= 2 && n2 >= 2) {
    tt <- tryCatch(t.test(x_CR, x_SD, var.equal = TRUE), error = function(e) NULL)
    if (!is.null(tt)) { p_welch <- tt$p.value; t_stat <- as.numeric(tt$statistic); df_t <- as.numeric(tt$parameter) }
  }
  res_list[[c]] <- data.frame(cohort = c, n_SD = n1, n_CR = n2, mean_SD = mean1, mean_CR = mean2,
                              sd_SD = sd1, sd_CR = sd2, hedges_g = hedges_g, se_g = se_g,
                              t_stat = t_stat, df = df_t, p_welch = p_welch, stringsAsFactors = FALSE)
}
all_cohort_stats <- do.call(rbind, res_list)
meta_df <- all_cohort_stats %>% mutate(hedges_g = as.numeric(hedges_g), se_g = as.numeric(se_g)) %>% filter(!is.na(hedges_g) & !is.na(se_g) & se_g > 0)
if (nrow(meta_df) >= 2) {
  res_fe <- rma(yi = meta_df$hedges_g, sei = meta_df$se_g, method = "FE", slab = meta_df$cohort)
  meta_summary_fe <- data.frame(model = "Fixed_effect_FE", k = res_fe$k, estimate = as.numeric(res_fe$b), se = res_fe$se, zval = res_fe$zval, pval = res_fe$pval, ci.lb = res_fe$ci.lb, ci.ub = res_fe$ci.ub, tau2 = ifelse(!is.null(res_fe$tau2), res_fe$tau2, 0), I2 = ifelse(!is.null(res_fe$I2), res_fe$I2, 0), het_Q = res_fe$QE, het_p = res_fe$QEp, stringsAsFactors = FALSE)
  write.csv(meta_summary_fe, "7.draw/1.1alpha_all/shannon_gene_response.csv", row.names = FALSE)
}

-----#1.3 snv_shannon_meta_response-----
# 1.3 SNP-level Shannon (response)
transpose_to_df <- function(file_path) {
  dt <- fread(file_path, header = TRUE, check.names = FALSE)
  df <- as.data.frame(dt)
  rownames(df) <- df[[1]]
  df[[1]] <- NULL
  mat <- t(df)
  df_out <- as.data.frame(mat, check.names = FALSE)
  df_out$SNP <- rownames(df_out)
  df_out <- df_out[, c("SNP", setdiff(names(df_out), "SNP"))]
  rm(dt, df, mat); gc()
  return(df_out)
}

process_split_files <- function(file_pattern, split_dir) {
  files <- list.files(split_dir, pattern = file_pattern, full.names = TRUE)
  df <- fread(files[1], data.table = FALSE)
  rownames(df) <- df[[1]]
  df[[1]] <- NULL
  for (f in files[-1]) {
    tmp <- fread(f, data.table = FALSE)
    rownames(tmp) <- tmp[[1]]
    tmp[[1]] <- NULL
    df <- merge(df, tmp, by = "row.names", all = TRUE)
    rownames(df) <- df$Row.names
    df$Row.names <- NULL
    gc()
  }
  df_t <- t(df)
  df_t <- as.data.frame(df_t, check.names = FALSE)
  df_t$SNP <- rownames(df_t)
  df_t <- df_t[, c("SNP", setdiff(names(df_t), "SNP"))]
  rm(df); gc()
  return(df_t)
}

calculate_alpha_diversity <- function(snp_df, clin_data, output_file, cores = 48) {
  rownames(snp_df) <- snp_df$SNP
  mat <- snp_df[, -1, drop = FALSE]
  mat[] <- lapply(mat, as.numeric)
  mat[is.na(mat)] <- 0
  keep_cols <- colSums(mat > 0) > 0
  mat <- mat[, keep_cols, drop = FALSE]
  common_samps <- intersect(colnames(mat), rownames(clin_data))
  mat <- mat[, common_samps, drop = FALSE]
  clin_sub <- clin_data[common_samps, , drop = FALSE]
  snp_for_diversity <- t(mat)
  available_cores <- detectCores()
  if (available_cores < cores) { message("Using available cores: ", available_cores); cores <- available_cores }
  cl <- makeCluster(cores)
  clusterEvalQ(cl, library(vegan))
  clusterExport(cl, varlist = c("snp_for_diversity"), envir = environment())
  shannon    <- parApply(cl, snp_for_diversity, 1, diversity, index = "shannon")
  simpson    <- parApply(cl, snp_for_diversity, 1, diversity, index = "simpson")
  invsimpson <- parApply(cl, snp_for_diversity, 1, diversity, index = "invsimpson")
  stopCluster(cl)
  spe_alpha <- data.frame(sample = rownames(snp_for_diversity), response_code = clin_sub[rownames(snp_for_diversity), "response_code"], shannon, simpson, invsimpson, stringsAsFactors = FALSE)
  write.csv(spe_alpha, output_file, row.names = FALSE)
  rm(mat, snp_for_diversity, spe_alpha); gc()
}

clin <- fread("GT_pro/clinical/clinical_whole.csv", data.table = FALSE)
rownames(clin) <- clin[[1]]
clin[[1]] <- NULL
na_idx <- is.na(clin$response_code)
if (any(na_idx)) { clin <- clin[!na_idx, , drop = FALSE] }
clin$response_code <- factor(clin$response_code)

# PRJNA397906
prjna397906 <- transpose_to_df("GT_Pro_process/result/PRJNA397906.csv")
calculate_alpha_diversity(prjna397906, clin, "GT_pro/figure/3.alpha/spe_alpha_PRJNA397906.csv")
rm(prjna397906); gc()

# PRJNA770295
prjna770295 <- transpose_to_df("GT_Pro_process/result/PRJNA770295.csv")
calculate_alpha_diversity(prjna770295, clin, "GT_pro/figure/3.alpha/spe_alpha_PRJNA770295.csv")
rm(prjna770295); gc()

# PRJNA762360
prjna762360 <- transpose_to_df("GT_Pro_process/result/PRJNA762360.csv")
calculate_alpha_diversity(prjna762360, clin, "GT_pro/figure/3.alpha/spe_alpha_PRJNA762360.csv")
rm(prjna762360); gc()

# PRJEB43119
prjeb43119 <- process_split_files("^PRJEB43119_\\d+\\.csv$", "GT_Pro_process/result/PRJEB43119_split")
calculate_alpha_diversity(prjeb43119, clin, "GT_pro/figure/3.alpha/spe_alpha_PRJEB43119.csv")
rm(prjeb43119); gc()

# PRJEB22863
prjeb22863 <- process_split_files("^PRJEB22863_\\d+\\.csv$", "GT_Pro_process/result/PRJEB22863_split")
calculate_alpha_diversity(prjeb22863, clin, "GT_pro/figure/3.alpha/spe_alpha_PRJEB22863.csv")
rm(prjeb22863); gc()

# PRJNA1023797
prjna1023797 <- process_split_files("^PRJNA1023797_\\d+\\.csv$", "GT_Pro_process/result/PRJNA1023797_split")
calculate_alpha_diversity(prjna1023797, clin, "GT_pro/figure/3.alpha/spe_alpha_PRJNA1023797.csv")
rm(prjna1023797); gc()

setwd("D:/research_topic/gut_bacteria_SNP/GT_pro")
alpha_dir <- file.path("7.draw", "4.5snp_alpha")

cohort_file_map <- c(
  PRJNA397906  = file.path(alpha_dir, "spe_alpha_PRJNA397906.csv"),
  PRJNA770295  = file.path(alpha_dir, "spe_alpha_PRJNA770295.csv"),
  PRJEB43119   = file.path(alpha_dir, "spe_alpha_PRJEB43119.csv"),
  PRJNA762360  = file.path(alpha_dir, "spe_alpha_PRJNA762360.csv"),
  PRJEB22863   = file.path(alpha_dir, "spe_alpha_PRJEB22863.csv"),
  PRJNA1023797 = file.path(alpha_dir, "spe_alpha_PRJNA1023797.csv")
)

name_map <- c(
  PRJNA397906  = "FrankelAE_2017",
  PRJNA770295  = "SpencerCN_2021",
  PRJEB43119   = "LeeKA_2022",
  PRJNA762360  = "McCullochJA_2022",
  PRJEB22863   = "RoutyB_2018",
  PRJNA1023797 = "DerosaL_2024"
)

df_list <- list()
for(cohort_key in names(cohort_file_map)) {
  file <- cohort_file_map[[cohort_key]]
  if(!file.exists(file)) stop("File not found: ", file, " (cohort ", cohort_key, ")")
  dat <- tryCatch(fread(file, data.table = FALSE), error = function(e) stop("Failed to read: ", file, " - ", e$message))
  required_cols <- c("sample", "shannon", "response_code")
  miss <- setdiff(required_cols, colnames(dat))
  if(length(miss) > 0) stop("File ", file, " is missing columns: ", paste(miss, collapse = ", "))
  sub <- dat %>% dplyr::select(sample, shannon, response_code) %>% mutate(shannon = as.numeric(shannon), response_code = as.character(response_code), cohort_key = cohort_key)
  readable <- if(!is.null(name_map) && cohort_key %in% names(name_map)) name_map[[cohort_key]] else cohort_key
  sub <- sub %>% mutate(cohort = readable, response_code = case_when(response_code %in% c("1", "1.0", ">=1", "TRUE") ~ "CR/PR", response_code %in% c("0", "0.0", "<1", "FALSE")  ~ "SD/PD", TRUE ~ NA_character_)) %>% dplyr::select(sample, shannon, cohort, response_code)
  df_list[[cohort_key]] <- sub
}
combined <- bind_rows(df_list)
shannon_all <- combined %>% mutate(response_code = factor(response_code, levels = c("SD/PD", "CR/PR"))) %>% filter(!is.na(shannon))

cohorts <- unique(shannon_all$cohort)
res_list <- list()
for (c in cohorts) {
  dd <- shannon_all %>% filter(cohort == c)
  x1 <- dd$shannon[dd$response_code == "SD/PD"]
  x2 <- dd$shannon[dd$response_code == "CR/PR"]
  n1 <- length(x1); n2 <- length(x2)
  mean1 <- if (n1>0) mean(x1, na.rm=TRUE) else NA_real_
  mean2 <- if (n2>0) mean(x2, na.rm=TRUE) else NA_real_
  sd1 <- if (n1>1) sd(x1, na.rm=TRUE) else NA_real_
  sd2 <- if (n2>1) sd(x2, na.rm=TRUE) else NA_real_
  hedges_g <- NA_real_; se_g <- NA_real_; p_pooledt <- NA_real_; t_stat <- NA_real_; df_t <- NA_real_
  if (n1 >= 2 && n2 >= 2 && !is.na(sd1) && !is.na(sd2) && sd1 > 0 && sd2 > 0) {
    pooled_sd <- sqrt(((n1 - 1) * sd1^2 + (n2 - 1) * sd2^2) / (n1 + n2 - 2))
    if (!is.na(pooled_sd) && pooled_sd > 0) {
      cohens_d <- (mean2 - mean1) / pooled_sd
      Ntot <- n1 + n2
      J <- if ((4 * Ntot - 9) > 0) 1 - (3 / (4 * Ntot - 9)) else 1
      hedges_g <- cohens_d * J
      var_d <- (n1 + n2) / (n1 * n2) + (cohens_d^2) / (2 * (n1 + n2))
      var_g <- (J^2) * var_d
      se_g <- sqrt(var_g)
    }
  }
  if (n1 >= 2 && n2 >= 2) {
    tt <- tryCatch(t.test(x2, x1, var.equal = TRUE), error = function(e) NULL)
    if (!is.null(tt)) { p_pooledt <- tt$p.value; t_stat <- as.numeric(tt$statistic); df_t <- as.numeric(tt$parameter) }
  }
  res_list[[c]] <- data.frame(cohort = c, n_grp1 = n1, n_grp2 = n2, mean_grp1 = mean1, mean_grp2 = mean2, sd_grp1 = sd1, sd_grp2 = sd2, hedges_g = hedges_g, se_g = se_g, t_stat = t_stat, df = df_t, p_pooledt = p_pooledt, stringsAsFactors = FALSE)
}
all_cohort_stats <- bind_rows(res_list)
meta_df <- all_cohort_stats %>% mutate(hedges_g = as.numeric(hedges_g), se_g = as.numeric(se_g)) %>% filter(!is.na(hedges_g) & !is.na(se_g) & se_g > 0)
if (nrow(meta_df) >= 2) {
  res_fe <- rma(yi = meta_df$hedges_g, sei = meta_df$se_g, method = "FE", slab = meta_df$cohort)
  meta_summary_fe <- data.frame(model = "Fixed_effect_FE", metric = "shannon_snp", k = res_fe$k, estimate = as.numeric(res_fe$b), se = res_fe$se, zval = res_fe$zval, pval = res_fe$pval, ci.lb = res_fe$ci.lb, ci.ub = res_fe$ci.ub, tau2 = ifelse(!is.null(res_fe$tau2), res_fe$tau2, 0), I2 = ifelse(!is.null(res_fe$I2), res_fe$I2, 0), het_Q = res_fe$QE, het_p = res_fe$QEp, stringsAsFactors = FALSE)
  write.csv(meta_summary_fe, "7.draw/1.1alpha_all/shannon_snp_response.csv", row.names = FALSE)
}

-----#2.1 strain_simpson_meta_pfs12-----
# 2.1 Strain-level Simpson (PFS12)
clin <- fread("2.clinical/clinical_whole.csv", data.table = FALSE, check.names = FALSE, stringsAsFactors = FALSE)
clin <- clin %>% filter(!is.na(pfs_12_months))
if ("id" %in% colnames(clin)) { rownames(clin) <- clin$id; clin$id <- NULL }
clin$pfs_12_months <- as.character(clin$pfs_12_months)
clin$pfs_12_months[clin$pfs_12_months == "0"] <- "PFS < 12 months"
clin$pfs_12_months[clin$pfs_12_months == "1"] <- "PFS >= 12 months"

strain_list <- list(
  PRJNA770295  = read_strain("1.rawData/4.strain_data/PRJNA770295_relab.tsv"),
  PRJEB43119   = read_strain("1.rawData/4.strain_data/PRJEB43119_relab.tsv"),
  PRJNA762360  = read_strain("1.rawData/4.strain_data/PRJNA762360_relab.tsv"),
  PRJNA1023797 = read_strain("1.rawData/4.strain_data/PRJNA1023797_relab.tsv")
)

name_map <- c(
  PRJNA770295  = "SpencerCN_2021",
  PRJEB43119   = "LeeKA_2022",
  PRJNA762360  = "McCullochJA_2022",
  PRJNA1023797 = "DerosaL_2024"
)

calc_simpson_for_cohort <- function(strain_df, clin_df, cohort_name) {
  common_samples <- intersect(colnames(strain_df), rownames(clin_df))
  if (length(common_samples) == 0) return(NULL)
  sp_sub <- strain_df[, common_samples, drop = FALSE]
  sp_sub[] <- lapply(sp_sub, function(x) as.numeric(as.character(x)))
  sp_t <- as.data.frame(t(sp_sub))
  row_sums <- rowSums(sp_t)
  if (any(row_sums == 0)) { zero_idx <- which(row_sums == 0); sp_t[zero_idx, ] <- NA }
  nonzero_idx <- which(row_sums > 0)
  if (length(nonzero_idx) > 0) sp_t[nonzero_idx, ] <- sweep(sp_t[nonzero_idx, , drop = FALSE], 1, row_sums[nonzero_idx], "/")
  sim_vals <- tryCatch({ diversity(sp_t, index = "simpson") }, error = function(e) rep(NA_real_, nrow(sp_t)))
  names(sim_vals) <- rownames(sp_t)
  data.frame(sample = names(sim_vals), simpson = as.numeric(sim_vals), cohort = cohort_name, stringsAsFactors = FALSE)
}

simpson_list <- lapply(names(strain_list), function(nm) calc_simpson_for_cohort(strain_list[[nm]], clin, nm))
simpson_all <- bind_rows(simpson_list[!sapply(simpson_list, is.null)])
if (nrow(simpson_all) == 0) stop("No sample-level Simpson computed. Check files and clinical sample IDs.")

simpson_all$cohort <- unname(name_map[simpson_all$cohort])
simpson_all$pfs_12_months <- as.character(clin[simpson_all$sample, "pfs_12_months"]) 
simpson_all <- simpson_all %>% filter(!is.na(simpson))

cohorts <- unique(simpson_all$cohort)
res_list <- list()
for (c in cohorts) {
  dd <- simpson_all %>% filter(cohort == c)
  x1 <- dd$simpson[dd$pfs_12_months == "PFS < 12 months"]
  x2 <- dd$simpson[dd$pfs_12_months == "PFS >= 12 months"]
  n1 <- length(x1); n2 <- length(x2)
  mean1 <- if (n1>0) mean(x1, na.rm=TRUE) else NA_real_
  mean2 <- if (n2>0) mean(x2, na.rm=TRUE) else NA_real_
  sd1 <- if (n1>1) sd(x1, na.rm=TRUE) else NA_real_
  sd2 <- if (n2>1) sd(x2, na.rm=TRUE) else NA_real_
  hedges_g <- NA_real_; se_g <- NA_real_; p_pooledt <- NA_real_; t_stat <- NA_real_; df_t <- NA_real_
  if (n1 >= 2 && n2 >= 2 && !is.na(sd1) && !is.na(sd2) && sd1 > 0 && sd2 > 0) {
    pooled_sd <- sqrt(((n1 - 1) * sd1^2 + (n2 - 1) * sd2^2) / (n1 + n2 - 2))
    if (!is.na(pooled_sd) && pooled_sd > 0) {
      cohens_d <- (mean2 - mean1) / pooled_sd
      Ntot <- n1 + n2
      J <- if ((4 * Ntot - 9) > 0) 1 - (3 / (4 * Ntot - 9)) else 1
      hedges_g <- cohens_d * J
      var_d <- (n1 + n2) / (n1 * n2) + (cohens_d^2) / (2 * (n1 + n2))
      var_g <- (J^2) * var_d
      se_g <- sqrt(var_g)
    }
  }
  if (n1 >= 2 && n2 >= 2) {
    tt <- tryCatch(t.test(x2, x1, var.equal = TRUE), error = function(e) NULL)
    if (!is.null(tt)) { p_pooledt <- tt$p.value; t_stat <- as.numeric(tt$statistic); df_t <- as.numeric(tt$parameter) }
  }
  res_list[[c]] <- data.frame(cohort = c, n_grp1 = n1, n_grp2 = n2, mean_grp1 = mean1, mean_grp2 = mean2, sd_grp1 = sd1, sd_grp2 = sd2, hedges_g = hedges_g, se_g = se_g, t_stat = t_stat, df = df_t, p_pooledt = p_pooledt, stringsAsFactors = FALSE)
}
all_cohort_stats <- bind_rows(res_list)
meta_df <- all_cohort_stats %>% mutate(hedges_g = as.numeric(hedges_g), se_g = as.numeric(se_g)) %>% filter(!is.na(hedges_g) & !is.na(se_g) & se_g > 0)
if (nrow(meta_df) >= 2) {
  res_fe <- rma(yi = meta_df$hedges_g, sei = meta_df$se_g, method = "FE", slab = meta_df$cohort)
  meta_summary_fe <- data.frame(model = "Fixed_effect_FE", metric = "simpson_strain", k = res_fe$k, estimate = as.numeric(res_fe$b), se = res_fe$se, zval = res_fe$zval, pval = res_fe$pval, ci.lb = res_fe$ci.lb, ci.ub = res_fe$ci.ub, tau2 = ifelse(!is.null(res_fe$tau2), res_fe$tau2, 0), I2 = ifelse(!is.null(res_fe$I2), res_fe$I2, 0), het_Q = res_fe$QE, het_p = res_fe$QEp, stringsAsFactors = FALSE)
  write.csv(meta_summary_fe, "7.draw/1.1alpha_all/simpson_strain_pfs12.csv", row.names = FALSE)
}

-----#2.2 gene_shannon_meta_pfs12-----
# 2.2 Gene-level Shannon (PFS12)
clin <- fread("2.clinical/clinical_whole.csv", data.table = FALSE, check.names = FALSE, stringsAsFactors = FALSE)
clin <- clin %>% filter(!is.na(pfs_12_months))
if ("id" %in% colnames(clin)) { rownames(clin) <- clin$id; clin$id <- NULL }
resp_chr <- as.character(clin$pfs_12_months)
resp_mapped <- rep(NA_character_, length(resp_chr))
resp_mapped[resp_chr == "0"] <- "PFS < 12 months"
resp_mapped[resp_chr == "1"] <- "PFS >= 12 months"
resp_mapped[resp_chr %in% c("PFS < 12 months","PFS >= 12 months")] <- resp_chr[resp_chr %in% c("PFS < 12 months","PFS >= 12 months")]
clin$pfs_12_months <- factor(resp_mapped, levels = c("PFS < 12 months","PFS >= 12 months"))

cohort_files <- c(
  PRJNA770295  = "1.rawData/1.genefamilies_data/PRJNA770295_genefamilies_relab_ko_unstratified.tsv",
  PRJEB43119   = "1.rawData/1.genefamilies_data/PRJEB43119_genefamilies_relab_ko_unstratified.tsv",
  PRJNA762360  = "1.rawData/1.genefamilies_data/PRJNA762360_genefamilies_relab_ko_unstratified.tsv",
  PRJNA1023797 = "1.rawData/1.genefamilies_data/PRJNA1023797_genefamilies_relab_ko_unstratified.tsv"
)

name_map <- c(
  PRJNA770295  = "SpencerCN_2021",
  PRJEB43119   = "LeeKA_2022",
  PRJNA762360  = "McCullochJA_2022",
  PRJNA1023797 = "DerosaL_2024"
)

shannon_per_sample_list <- list()
for (cohort_id in names(cohort_files)) {
  fp <- cohort_files[[cohort_id]]
  if (!file.exists(fp)) next
  ko_raw <- fread(fp, header = TRUE, data.table = FALSE, check.names = FALSE, sep = "\t", stringsAsFactors = FALSE)
  if (ncol(ko_raw) < 2) next
  ko_ids <- as.character(ko_raw[[1]])
  ko_df <- ko_raw[, -1, drop = FALSE]
  rownames(ko_df) <- ko_ids
  colnames(ko_df) <- gsub("_kneaddata.RPKs", "", colnames(ko_df))
  common_samples <- intersect(colnames(ko_df), rownames(clin))
  if (length(common_samples) == 0) next
  ko_sub <- ko_df[, common_samples, drop = FALSE]
  ko_sub[] <- lapply(ko_sub, function(x) as.numeric(as.character(x)))
  sh_vals <- tryCatch({ diversity(t(ko_sub), index = "shannon") }, error = function(e) stop("Error computing shannon for cohort ", cohort_id, ": ", e$message))
  sh_df <- data.frame(sample = names(sh_vals), shannon = as.numeric(sh_vals), cohort = name_map[cohort_id], stringsAsFactors = FALSE)
  sh_df$pfs_12_months <- as.character(clin[sh_df$sample, "pfs_12_months"])
  shannon_per_sample_list[[cohort_id]] <- sh_df
}
all_shannon <- do.call(rbind, shannon_per_sample_list)
sh_df_all <- all_shannon
sh_df_all$pfs_12_months <- as.character(sh_df_all$pfs_12_months)
sh_df_all$pfs_12_months[sh_df_all$pfs_12_months == "0"] <- "PFS < 12 months"
sh_df_all$pfs_12_months[sh_df_all$pfs_12_months == "1"] <- "PFS >= 12 months"

cohorts <- unique(sh_df_all$cohort)
res_list <- list()
for (c in cohorts) {
  dd <- sh_df_all %>% filter(cohort == c)
  x_SD <- dd$shannon[dd$pfs_12_months == "PFS < 12 months"]
  x_CR <- dd$shannon[dd$pfs_12_months == "PFS >= 12 months"]
  n1 <- length(x_SD); n2 <- length(x_CR)
  mean1 <- if (n1>0) mean(x_SD, na.rm=TRUE) else NA_real_
  mean2 <- if (n2>0) mean(x_CR, na.rm=TRUE) else NA_real_
  sd1 <- if (n1>1) sd(x_SD, na.rm=TRUE) else NA_real_
  sd2 <- if (n2>1) sd(x_CR, na.rm=TRUE) else NA_real_
  hedges_g <- NA_real_; se_g <- NA_real_; p_welch <- NA_real_; t_stat <- NA_real_; df_t <- NA_real_
  if (n1 >= 2 && n2 >= 2 && !is.na(sd1) && !is.na(sd2) && sd1 > 0 && sd2 > 0) {
    pooled_sd <- sqrt(((n1 - 1) * sd1^2 + (n2 - 1) * sd2^2) / (n1 + n2 - 2))
    if (!is.na(pooled_sd) && pooled_sd > 0) {
      cohens_d <- (mean2 - mean1) / pooled_sd
      Ntot <- n1 + n2
      J <- if ((4 * Ntot - 9) > 0) 1 - (3 / (4 * Ntot - 9)) else 1
      hedges_g <- cohens_d * J
      var_d <- (n1 + n2) / (n1 * n2) + (cohens_d^2) / (2 * (n1 + n2))
      var_g <- (J^2) * var_d
      se_g <- sqrt(var_g)
    }
  }
  if (n1 >= 2 && n2 >= 2) {
    tt <- tryCatch(t.test(x_CR, x_SD, var.equal = TRUE), error = function(e) NULL)
    if (!is.null(tt)) { p_welch <- tt$p.value; t_stat <- as.numeric(tt$statistic); df_t <- as.numeric(tt$parameter) }
  }
  res_list[[c]] <- data.frame(cohort = c, n_SD = n1, n_CR = n2, mean_SD = mean1, mean_CR = mean2, sd_SD = sd1, sd_CR = sd2, hedges_g = hedges_g, se_g = se_g, t_stat = t_stat, df = df_t, p_welch = p_welch, stringsAsFactors = FALSE)
}
all_cohort_stats <- do.call(rbind, res_list)
meta_df <- all_cohort_stats %>% mutate(hedges_g = as.numeric(hedges_g), se_g = as.numeric(se_g)) %>% filter(!is.na(hedges_g) & !is.na(se_g) & se_g > 0)
if (nrow(meta_df) >= 2) {
  res_fe <- rma(yi = meta_df$hedges_g, sei = meta_df$se_g, method = "FE", slab = meta_df$cohort)
  meta_summary_fe <- data.frame(model = "Fixed_effect_FE", k = res_fe$k, estimate = as.numeric(res_fe$b), se = res_fe$se, zval = res_fe$zval, pval = res_fe$pval, ci.lb = res_fe$ci.lb, ci.ub = res_fe$ci.ub, tau2 = ifelse(!is.null(res_fe$tau2), res_fe$tau2, 0), I2 = ifelse(!is.null(res_fe$I2), res_fe$I2, 0), het_Q = res_fe$QE, het_p = res_fe$QEp, stringsAsFactors = FALSE)
  write.csv(meta_summary_fe, "7.draw/1.1alpha_all/shannon_gene_pfs12.csv", row.names = FALSE)
}


-----#2.3 snv_shannon_meta_pfs12-----
transpose_to_df <- function(file_path) {
  dt <- fread(file_path, header = TRUE, check.names = FALSE)
  df <- as.data.frame(dt)
  rownames(df) <- df[[1]]
  df[[1]] <- NULL
  mat <- t(df)
  df_out <- as.data.frame(mat, check.names = FALSE)
  df_out$SNP <- rownames(df_out)
  df_out <- df_out[, c("SNP", setdiff(names(df_out), "SNP"))]
  rm(dt, df, mat); gc()
  return(df_out)
}

process_split_files <- function(file_pattern, split_dir) {
  files <- list.files(split_dir, pattern = file_pattern, full.names = TRUE)
  
  df <- fread(files[1], data.table = FALSE)
  rownames(df) <- df[[1]]
  df[[1]] <- NULL
  
  for (f in files[-1]) {
    tmp <- fread(f, data.table = FALSE)
    rownames(tmp) <- tmp[[1]]
    tmp[[1]] <- NULL
    df <- merge(df, tmp, by = "row.names", all = TRUE)
    rownames(df) <- df$Row.names
    df$Row.names <- NULL
    gc()
  }
  
  df_t <- t(df)
  df_t <- as.data.frame(df_t, check.names = FALSE)
  df_t$SNP <- rownames(df_t)
  df_t <- df_t[, c("SNP", setdiff(names(df_t), "SNP"))]
  
  rm(df); gc()
  return(df_t)
}

calculate_alpha_diversity <- function(snp_df, clin_data, output_file, cores = 48) {
  
  rownames(snp_df) <- snp_df$SNP
  mat <- snp_df[, -1, drop = FALSE]
  mat[] <- lapply(mat, as.numeric)
  
  mat[is.na(mat)] <- 0
  keep_cols <- colSums(mat > 0) > 0
  mat <- mat[, keep_cols, drop = FALSE]
  
  common_samps <- intersect(colnames(mat), rownames(clin_data))
  mat <- mat[, common_samps, drop = FALSE]
  clin_sub <- clin_data[common_samps, , drop = FALSE]
  
  snp_for_diversity <- t(mat)
  
  if (detectCores() < cores) {
    message("Available cores insufficient, using ", detectCores(), " cores")
    cores <- detectCores()
  }
  
  cl <- makeCluster(cores)
  clusterEvalQ(cl, library(vegan))
  clusterExport(cl, varlist = c("snp_for_diversity"), envir = environment())
  
  shannon    <- parApply(cl, snp_for_diversity, 1, diversity, index = "shannon")
  simpson    <- parApply(cl, snp_for_diversity, 1, diversity, index = "simpson")
  invsimpson <- parApply(cl, snp_for_diversity, 1, diversity, index = "invsimpson")
  
  stopCluster(cl)
  
  spe_alpha <- data.frame(
    sample        = rownames(snp_for_diversity),
    pfs_12_months = clin_sub[rownames(snp_for_diversity), "pfs_12_months"],
    shannon, simpson, invsimpson,
    stringsAsFactors = FALSE
  )
  
  write.csv(spe_alpha, output_file, row.names = FALSE)
  message("Completed: ", output_file)
  
  rm(mat, snp_for_diversity, spe_alpha); gc()
}

clin <- fread("GT_pro/clinical/clinical_whole.csv", data.table = FALSE)
rownames(clin) <- clin[[1]]
clin[[1]] <- NULL

na_idx <- is.na(clin$pfs_12_months)
if (any(na_idx)) {
  removed <- rownames(clin)[na_idx]
  clin <- clin[!na_idx, , drop = FALSE]
  message("Samples removed due to NA in pfs_12_months: ", length(removed))
}

clin$pfs_12_months <- factor(clin$pfs_12_months)

# PRJNA770295
message("Processing cohort: PRJNA770295")
prjna770295 <- transpose_to_df("GT_Pro_process/result/PRJNA770295.csv")
calculate_alpha_diversity(prjna770295, clin, "GT_pro/figure/3.alpha/pfs12_spe_alpha_PRJNA770295.csv")
rm(prjna770295); gc()

# PRJNA762360
message("Processing cohort: PRJNA762360")
prjna762360 <- transpose_to_df("GT_Pro_process/result/PRJNA762360.csv")
calculate_alpha_diversity(prjna762360, clin, "GT_pro/figure/3.alpha/pfs12_spe_alpha_PRJNA762360.csv")
rm(prjna762360); gc()

# PRJEB43119
message("Processing cohort: PRJEB43119")
prjeb43119 <- process_split_files("^PRJEB43119_\\d+\\.csv$", "GT_Pro_process/result/PRJEB43119_split")
calculate_alpha_diversity(prjeb43119, clin, "GT_pro/figure/3.alpha/pfs12_spe_alpha_PRJEB43119.csv")
rm(prjeb43119); gc()

# PRJNA1023797
message("Processing cohort: PRJNA1023797")
prjna1023797 <- process_split_files("^PRJNA1023797_\\d+\\.csv$", "GT_Pro_process/result/PRJNA1023797_split")
calculate_alpha_diversity(prjna1023797, clin, "GT_pro/figure/3.alpha/pfs12_spe_alpha_PRJNA1023797.csv")
rm(prjna1023797); gc()

alpha_dir <- file.path("7.draw", "4.5snp_alpha")

cohort_file_map <- c(
  PRJNA770295  = file.path(alpha_dir, "pfs12_spe_alpha_PRJNA770295.csv"),
  PRJEB43119   = file.path(alpha_dir, "pfs12_spe_alpha_PRJEB43119.csv"),
  PRJNA762360  = file.path(alpha_dir, "pfs12_spe_alpha_PRJNA762360.csv"),
  PRJNA1023797 = file.path(alpha_dir, "pfs12_spe_alpha_PRJNA1023797.csv")
)

name_map <- c(
  PRJNA770295  = "SpencerCN_2021",
  PRJEB43119   = "LeeKA_2022",
  PRJNA762360  = "McCullochJA_2022",
  PRJNA1023797 = "DerosaL_2024"
)

df_list <- list()

for(cohort_key in names(cohort_file_map)) {
  file <- cohort_file_map[[cohort_key]]
  message("Reading cohort: ", cohort_key, " -> file: ", file)
  
  if(!file.exists(file)) {
    stop("File not found: ", file, " (cohort ", cohort_key, "). Check path or filename.")
  }
  
  dat <- tryCatch(fread(file, data.table = FALSE), error = function(e) {
    stop("Failed to read file: ", file, "\n", e$message)
  })
  
  required_cols <- c("sample", "shannon", "pfs_12_months")
  miss <- setdiff(required_cols, colnames(dat))
  if(length(miss) > 0) {
    stop("File ", file, " missing columns: ", paste(miss, collapse = ", "),
         ". Ensure file contains sample, shannon, pfs_12_months columns.")
  }
  
  sub <- dat %>%
    dplyr::select(sample, shannon, pfs_12_months) %>%
    mutate(
      shannon = as.numeric(shannon),
      pfs_12_months = as.character(pfs_12_months), 
      cohort_key = cohort_key
    )
  
  readable <- if(!is.null(name_map) && cohort_key %in% names(name_map)) name_map[[cohort_key]] else cohort_key
  sub <- sub %>%
    mutate(
      cohort = readable,
      pfs_12_months = case_when(
        pfs_12_months %in% c("1", "1.0", ">=1", "TRUE") ~ "PFS >= 12 months",
        pfs_12_months %in% c("0", "0.0", "<1", "FALSE")  ~ "PFS < 12 months",
        TRUE ~ NA_character_
      )
    ) %>%
    dplyr::select(sample, shannon, cohort, pfs_12_months)
  
  if(any(is.na(sub$pfs_12_months))) {
    warning("File ", file, " contains pfs_12_months values not in 0/1 format, marked as NA (please check).")
  }
  
  df_list[[cohort_key]] <- sub
}

combined <- bind_rows(df_list)

shannon_all <- combined %>%
  mutate(
    pfs_12_months = factor(pfs_12_months, levels = c("PFS < 12 months", "PFS >= 12 months"))
  )

shannon_all <- shannon_all %>% filter(!is.na(shannon))

cohorts <- unique(shannon_all$cohort)
res_list <- list()
for (c in cohorts) {
  dd <- shannon_all %>% filter(cohort == c)
  x1 <- dd$shannon[dd$pfs_12_months == "PFS < 12 months"]     # group1
  x2 <- dd$shannon[dd$pfs_12_months == "PFS >= 12 months"]    # group2
  n1 <- length(x1); n2 <- length(x2)
  mean1 <- if (n1>0) mean(x1, na.rm=TRUE) else NA_real_
  mean2 <- if (n2>0) mean(x2, na.rm=TRUE) else NA_real_
  sd1 <- if (n1>1) sd(x1, na.rm=TRUE) else NA_real_
  sd2 <- if (n2>1) sd(x2, na.rm=TRUE) else NA_real_
  
  hedges_g <- NA_real_; se_g <- NA_real_; p_pooledt <- NA_real_; t_stat <- NA_real_; df_t <- NA_real_
  
  if (n1 >= 2 && n2 >= 2 && !is.na(sd1) && !is.na(sd2) && sd1 > 0 && sd2 > 0) {
    pooled_sd <- sqrt(((n1 - 1) * sd1^2 + (n2 - 1) * sd2^2) / (n1 + n2 - 2))
    if (!is.na(pooled_sd) && pooled_sd > 0) {
      cohens_d <- (mean2 - mean1) / pooled_sd
      Ntot <- n1 + n2
      J <- if ((4 * Ntot - 9) > 0) 1 - (3 / (4 * Ntot - 9)) else 1
      hedges_g <- cohens_d * J
      
      var_d <- (n1 + n2) / (n1 * n2) + (cohens_d^2) / (2 * (n1 + n2))
      var_g <- (J^2) * var_d
      se_g <- sqrt(var_g)
    }
  }
  
  if (n1 >= 2 && n2 >= 2) {
    tt <- tryCatch(t.test(x2, x1, var.equal = TRUE), error = function(e) NULL)
    if (!is.null(tt)) {
      p_pooledt <- tt$p.value
      t_stat <- as.numeric(tt$statistic)
      df_t <- as.numeric(tt$parameter)
    }
  }
  
  res_list[[c]] <- data.frame(
    cohort = c,
    n_grp1 = n1, n_grp2 = n2,
    mean_grp1 = mean1, mean_grp2 = mean2,
    sd_grp1 = sd1, sd_grp2 = sd2,
    hedges_g = hedges_g, se_g = se_g,
    t_stat = t_stat, df = df_t, p_pooledt = p_pooledt,
    stringsAsFactors = FALSE
  )
}

all_cohort_stats <- bind_rows(res_list)

meta_df <- all_cohort_stats %>%
  mutate(hedges_g = as.numeric(hedges_g), se_g = as.numeric(se_g)) %>%
  filter(!is.na(hedges_g) & !is.na(se_g) & se_g > 0)

message("Cohorts available for meta-analysis: ", nrow(meta_df))
if (nrow(meta_df) < 2) {
  message("Insufficient cohorts for meta-analysis (<2). Skipping meta-analysis. Script ends.")
} else {
  res_fe <- rma(yi = meta_df$hedges_g, sei = meta_df$se_g, method = "FE", slab = meta_df$cohort)
  print(res_fe)
  
  het_Q <- res_fe$QE
  het_p <- res_fe$QEp
  het_I2 <- res_fe$I2
  
  cat("\n--- Heterogeneity test ---\n")
  cat("Q = ", het_Q, "\n")
  cat("df = ", res_fe$k - 1, "\n")
  cat("p-value (Q) = ", het_p, "\n")
  cat("I^2 = ", het_I2, "%\n\n")
  
  meta_summary_fe <- data.frame(
    model = "Fixed_effect_FE",
    metric = "shannon_strain",
    k = res_fe$k,
    estimate = as.numeric(res_fe$b),
    se = res_fe$se,
    zval = res_fe$zval,
    pval = res_fe$pval,
    ci.lb = res_fe$ci.lb,
    ci.ub = res_fe$ci.ub,
    tau2 = ifelse(!is.null(res_fe$tau2), res_fe$tau2, 0),
    I2 = ifelse(!is.null(res_fe$I2), res_fe$I2, 0),
    het_Q = het_Q,
    het_p = het_p,
    stringsAsFactors = FALSE
  )
  out_meta_summary <- "7.draw/1.1α_all/shannon_snp_pfs12.csv"
  write.csv(meta_summary_fe, out_meta_summary, row.names = FALSE)
}

-----#3.1strain_β_diversity_response-----
setwd("D:/research_topic/gut_bacteria_SNP/GT_pro")

species_PRJNA397906 <- read.table("1.rawData/4.species_data/PRJNA397906_relab.tsv", header = TRUE, sep = ",", stringsAsFactors = FALSE, quote = "")
species_PRJNA770295 <- read.table("1.rawData/4.species_data/PRJNA770295_relab.tsv", header = TRUE, sep = ",", stringsAsFactors = FALSE, quote = "")
species_PRJEB43119 <- read.table("1.rawData/4.species_data/PRJEB43119_relab.tsv", header = TRUE, sep = ",", stringsAsFactors = FALSE, quote = "")
species_PRJNA762360 <- read.table("1.rawData/4.species_data/PRJNA762360_relab.tsv", header = TRUE, sep = ",", stringsAsFactors = FALSE, quote = "")
species_PRJEB22863 <- read.table("1.rawData/4.species_data/PRJEB22863_relab.tsv", header = TRUE, sep = ",", stringsAsFactors = FALSE, quote = "")
species_PRJNA1023797 <- read.table("1.rawData/4.species_data/PRJNA1023797_relab.tsv", header = TRUE, sep = ",", stringsAsFactors = FALSE, quote = "")

clin <- read.csv("2.clinical/clinical_whole.csv", header = TRUE) %>%
  filter(!dataset %in% c("PRJNA541981", "PRJNA399742"))
clin <- clin %>% filter(!is.na(response_code))
rownames(clin) <- clin$id
clin$cohort <- factor(clin$cohort)

species_merged_data <- Reduce(function(x, y) merge(x, y, by = "Genome", all = TRUE),
                              list(species_PRJNA397906, species_PRJNA770295, species_PRJEB43119, species_PRJNA762360, species_PRJEB22863, species_PRJNA1023797))
rownames(species_merged_data) <- species_merged_data$Genome
species_merged_data <- species_merged_data[, -1]
species_merged_data[is.na(species_merged_data)] <- 0

species_merged_data <- species_merged_data[, rownames(clin)]

species_adjust_batch <- adjust_batch(feature_abd = species_merged_data,
                                     batch = "cohort",
                                     data = clin,
                                     control = list(verbose = FALSE))

species_merged_adj <- species_adjust_batch$feature_abd_adj
species_merged_filter <- data.frame(species_merged_adj)
idx = rowSums(species_merged_filter) > 0
species_merged_filter = na.omit(species_merged_filter[idx,])
species_merged_filter <- t(species_merged_filter)

clin_sub <- data.frame(samples = rownames(clin),
                       response_code = clin$response_code,
                       stringsAsFactors = FALSE)

dist_mat <- vegdist(species_merged_filter, method = "bray")
pcoa <- cmdscale(dist_mat, eig = TRUE)
pc12 <- as.data.frame(pcoa$points[, 1:2])
colnames(pc12) <- c("V1", "V2")
pc12$samples <- row.names(pc12)

pc <- round(pcoa$eig / sum(pcoa$eig) * 100, digits = 2)
expl1 <- pc[1]
expl2 <- pc[2]

df <- merge(pc12, clin_sub, by = "samples")
df$response_code <- as.factor(df$response_code)

set.seed(2)
adonis_result <- adonis2(species_merged_filter ~ response_code, data = clin, 
                         permutations = 999, method = "bray")

color = c( '#ee3f4d','#2775b6')

df <- df %>% rename(Group = response_code)
df$Group <- factor(df$Group, 
                   levels = c(0, 1),
                   labels = c("SD/PD", "CR/PR"))

r2_pct <- round(adonis_result$R2[1] * 100, 2)
pval <- adonis_result$`Pr(>F)`[1]
annot_text <- paste0("R² = ", r2_pct, "%\n", "P = ", format.pval(pval, digits = 3))

p_main <- ggplot(df, aes(x = V1, y = V2, color = Group, shape = Group, fill = Group)) +
  theme_bw(base_family = "Arial") +
  geom_point(size = 3, stroke = 1) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.5, color = "gray50") +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.5, color = "gray50") +
  labs(
    x = paste0("PCoA1 (", expl1, "%)"),
    y = paste0("PCoA2 (", expl2, "%)")
  ) +
  scale_color_manual(values = color) +
  scale_fill_manual(values = color) +
  scale_shape_manual(values = c(16, 17)) +
  stat_ellipse(aes(fill = Group), geom = "polygon", type = "norm", level = 0.95,
               alpha = 0.2, linetype = 2, linewidth = 0.5, show.legend = FALSE) +
  theme(
    panel.border = element_rect(color = "black", fill = NA, size = 0.6),
    axis.ticks = element_line(color = "black", size = 0.6),
    axis.title.x = element_text(size = 27, family = "Arial", color = "black"),
    axis.title.y = element_text(size = 27, family = "Arial", angle = 90, color = "black"),
    axis.text = element_text(size = 20, family = "Arial", color = "black"),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(size = 26, family = "Arial", color = "black"),
    legend.key = element_rect(fill = "transparent", color = NA),
    legend.background = element_blank(),
    legend.box.background = element_blank(),
    panel.grid = element_blank(),
    plot.title = element_text(size = 27, family = "Arial", hjust = 0.5)
  )

hist_top <- ggplot(df, aes(x = V1, fill = Group)) +
  geom_histogram(bins = 60, position = "identity", alpha = 0.5, color = "white") +
  scale_fill_manual(values = color) +
  theme_void() +
  theme(legend.position = "none")

hist_right <- ggplot(df, aes(x = V2, fill = Group)) +
  geom_histogram(bins = 60, position = "identity", alpha = 0.5, color = "white") +
  scale_fill_manual(values = color) +
  coord_flip() +
  theme_void() +
  theme(legend.position = "none")

box3 <- ggplot() +
  annotate("rect", xmin = 0.05, xmax = 0.95, ymin = 0.05, ymax = 0.95,
           fill = "white", alpha = 0.95, color = "black", linewidth = 0.6) +
  annotate("text", x = 0.5, y = 0.55, label = annot_text, size = 6, family = "Arial", hjust = 0.5, vjust = 0.5) +
  theme_void() +
  coord_cartesian(expand = FALSE)

plot_combined <- hist_top + box3 + p_main + hist_right +
  plot_layout(heights = c(1, 4), widths = c(4, 1), ncol = 2, nrow = 2)

ggsave(filename = "4.pics_and_tables/F2_Overview_pics/Species_all_response_PCoA_bray.png",
       plot = plot_combined, width = 8,  height = 8,dpi = 300)

-----#3.2gene_β_diversity_response-----
ko_PRJNA397906 <- read.csv("1.rawData/1.genefamilies_data/PRJNA397906_genefamilies_relab_ko_unstratified.tsv", sep = "\t", header = TRUE)
ko_PRJNA770295 <- read.csv("1.rawData/1.genefamilies_data/PRJNA770295_genefamilies_relab_ko_unstratified.tsv", sep = "\t", header = TRUE)
ko_PRJEB43119  <- read.csv("1.rawData/1.genefamilies_data/PRJEB43119_genefamilies_relab_ko_unstratified.tsv", sep = "\t", header = TRUE)
ko_PRJNA762360 <- read.csv("1.rawData/1.genefamilies_data/PRJNA762360_genefamilies_relab_ko_unstratified.tsv", sep = "\t", header = TRUE)
ko_PRJEB22863  <- read.csv("1.rawData/1.genefamilies_data/PRJEB22863_genefamilies_relab_ko_unstratified.tsv", sep = "\t", header = TRUE)
ko_PRJNA1023797<- read.csv("1.rawData/1.genefamilies_data/PRJNA1023797_genefamilies_relab_ko_unstratified.tsv", sep = "\t", header = TRUE)

clin <- read.csv("2.clinical/clinical_whole.csv", row.names = 1, header = TRUE)
clin <- clin %>% filter(!is.na(response_code))

ko_merged_data <- merge(ko_PRJNA397906, ko_PRJNA770295, by = "X..Gene.Family", all = TRUE)
ko_merged_data <- merge(ko_merged_data, ko_PRJEB43119,  by = "X..Gene.Family", all = TRUE)
ko_merged_data <- merge(ko_merged_data, ko_PRJNA762360, by = "X..Gene.Family", all = TRUE)
ko_merged_data <- merge(ko_merged_data, ko_PRJEB22863,  by = "X..Gene.Family", all = TRUE)
ko_merged_data <- merge(ko_merged_data, ko_PRJNA1023797,by = "X..Gene.Family", all = TRUE)

rownames(ko_merged_data) <- ko_merged_data$X..Gene.Family
ko_merged_data <- ko_merged_data[, -1]
colnames(ko_merged_data) <- gsub("_kneaddata.RPKs", "", colnames(ko_merged_data))

ko_merged_data[is.na(ko_merged_data)] <- 0

common_samples <- intersect(colnames(ko_merged_data), rownames(clin))
ko_merged_data <- ko_merged_data[, common_samples]
clin <- clin[common_samples, , drop = FALSE]

ko_merged_data <- ko_merged_data[, rownames(clin)]

clin$cohort <- factor(clin$cohort)

ko_adjust_batch <- adjust_batch(feature_abd = ko_merged_data,
                                batch = "cohort",
                                data = clin,
                                control = list(verbose = FALSE))

ko_merged_adj <- ko_adjust_batch$feature_abd_adj
ko_merged_filter <- data.frame(ko_merged_adj)
idx <- rowSums(ko_merged_filter) > 0
ko_merged_filter <- na.omit(ko_merged_filter[idx, , drop = FALSE])
ko_merged_filter <- t(ko_merged_filter)

clin_sub <- data.frame(samples = rownames(clin), response_code = clin$response_code, stringsAsFactors = FALSE)

dist_mat <- vegdist(ko_merged_filter, method = "bray")
pcoa <- cmdscale(dist_mat, eig = TRUE)
pc <- round(pcoa$eig / sum(pcoa$eig) * 100, digits = 2)
expl1 <- pc[1]
expl2 <- pc[2]

pc12 <- as.data.frame(pcoa$points[, 1:2])
colnames(pc12) <- c("V1", "V2")
pc12 <- pc12
pc12$samples <- row.names(pc12)

df <- merge(pc12, clin_sub, by = "samples")
df$response_code <- as.factor(df$response_code)

set.seed(2)
adonis_result <- adonis2(ko_merged_filter ~ response_code, data = clin, permutations = 999, method = "bray")
r2_pct <- round(adonis_result$R2[1] * 100, 2)
pval   <- adonis_result$`Pr(>F)`[1]

df <- df %>% rename(Group = response_code)
df$Group <- factor(df$Group, levels = c(0, 1), labels = c("SD/PD", "CR/PR"))

color_map <- c("SD/PD" = "#ee3f4d", "CR/PR" = "#2775b6")

p_main <- ggplot(df, aes(x = V1, y = V2, color = Group, shape = Group, fill = Group)) +
  theme_bw(base_family = "Arial") +
  geom_point(size = 3, stroke = 1) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.5, color = "gray50") +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.5, color = "gray50") +
  labs(
    x = paste0("PCoA1 (", expl1, "%)"),
    y = paste0("PCoA2 (", expl2, "%)")
  ) +
  scale_color_manual(values = color_map) +
  scale_fill_manual(values = color_map) +
  scale_shape_manual(values = c(16, 17)) +
  stat_ellipse(aes(fill = Group), geom = "polygon", type = "norm", level = 0.95,
               alpha = 0.2, linetype = 2, linewidth = 0.5, show.legend = FALSE) +
  theme(
    panel.border = element_rect(color = "black", fill = NA, size = 0.6),
    axis.ticks = element_line(color = "black", size = 0.6),
    axis.title.x = element_text(size = 27, family = "Arial", color = "black"),
    axis.title.y = element_text(size = 27, family = "Arial", angle = 90, color = "black"),
    axis.text = element_text(size = 20, family = "Arial", color = "black"),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(size = 26, family = "Arial", color = "black"),
    legend.key = element_rect(fill = "transparent", color = NA),
    legend.background = element_blank(),
    legend.box.background = element_blank(),
    panel.grid = element_blank(),
    plot.title = element_text(size = 27, family = "Arial", hjust = 0.5)
  )

hist_top <- ggplot(df, aes(x = V1, fill = Group)) +
  geom_histogram(bins = 60, position = "identity", alpha = 0.5, color = "white") +
  scale_fill_manual(values = color_map) +
  theme_void() +
  theme(legend.position = "none")

hist_right <- ggplot(df, aes(x = V2, fill = Group)) +
  geom_histogram(bins = 60, position = "identity", alpha = 0.5, color = "white") +
  scale_fill_manual(values = color_map) +
  coord_flip() +
  theme_void() +
  theme(legend.position = "none")

annot_text <- paste0("R² = ", r2_pct, "%\n", "P = ", format.pval(pval, digits = 3))

box3 <- ggplot() +
  annotate("rect", xmin = 0.05, xmax = 0.95, ymin = 0.05, ymax = 0.95,
           fill = "white", alpha = 0.95, color = "black", linewidth = 0.6) +
  annotate("text", x = 0.5, y = 0.55, label = annot_text, size = 6, family = "Arial", hjust = 0.5, vjust = 0.5) +
  theme_void() +
  coord_cartesian(expand = FALSE)

plot_combined <- hist_top + box3 + p_main + hist_right +
  plot_layout(heights = c(1, 4), widths = c(4, 1), ncol = 2, nrow = 2)

print(plot_combined)

out_file <- "4.pics_and_tables/F3_kegg_pics/KO_beta_diversity/all_ko_response_PCoA_no_species_bray.png"
ggsave(filename = out_file, plot = plot_combined, width = 8, height = 8, dpi = 300)



#-------4.1strain_β_diversity_pfs12--------
setwd("D:/research_topic/gut_bacteria_SNP/GT_pro")

species_PRJNA770295 <- read.table("1.rawData/4.species_data/PRJNA770295_relab.tsv", header = TRUE, sep = ",", stringsAsFactors = FALSE, quote = "")
species_PRJEB43119 <- read.table("1.rawData/4.species_data/PRJEB43119_relab.tsv", header = TRUE, sep = ",", stringsAsFactors = FALSE, quote = "")
species_PRJNA762360 <- read.table("1.rawData/4.species_data/PRJNA762360_relab.tsv", header = TRUE, sep = ",", stringsAsFactors = FALSE, quote = "")
species_PRJNA1023797 <- read.table("1.rawData/4.species_data/PRJNA1023797_relab.tsv", header = TRUE, sep = ",", stringsAsFactors = FALSE, quote = "")

clin <- read.csv("2.clinical/clinical_whole.csv", header = TRUE) %>%
  filter(!dataset %in% c("PRJNA541981", "PRJNA399742", "PRJNA397906", "PRJEB22863" ))
clin <- clin %>% filter(!is.na(pfs_12_months))
rownames(clin) <- clin$id
clin$cohort <- factor(clin$cohort)

species_merged_data <- Reduce(function(x, y) merge(x, y, by = "Genome", all = TRUE),
                              list( species_PRJNA770295, species_PRJEB43119, species_PRJNA762360, species_PRJNA1023797))
rownames(species_merged_data) <- species_merged_data$Genome
species_merged_data <- species_merged_data[, -1]
species_merged_data[is.na(species_merged_data)] <- 0

species_merged_data <- species_merged_data[, rownames(clin)]

species_adjust_batch <- adjust_batch(feature_abd = species_merged_data,
                                     batch = "cohort",
                                     data = clin,
                                     control = list(verbose = FALSE))

species_merged_adj <- species_adjust_batch$feature_abd_adj
species_merged_filter <- data.frame(species_merged_adj)
idx = rowSums(species_merged_filter) > 0
species_merged_filter = na.omit(species_merged_filter[idx,])
species_merged_filter <- t(species_merged_filter)

clin_sub <- data.frame(samples = rownames(clin),
                       pfs_12_months = clin$pfs_12_months,
                       stringsAsFactors = FALSE)

dist_mat <- vegdist(species_merged_filter, method = "bray")
pcoa <- cmdscale(dist_mat, eig = TRUE)
pc12 <- as.data.frame(pcoa$points[, 1:2])
colnames(pc12) <- c("V1", "V2")
pc12$samples <- row.names(pc12)

pc <- round(pcoa$eig / sum(pcoa$eig) * 100, digits = 2)
expl1 <- pc[1]
expl2 <- pc[2]

df <- merge(pc12, clin_sub, by = "samples")
df$pfs_12_months <- as.factor(df$pfs_12_months)

set.seed(2)
adonis_result <- adonis2(species_merged_filter ~ pfs_12_months, data = clin, 
                         permutations = 999, method = "bray")

color = c( '#66c18c','#fed71a')

df <- df %>% rename(Group = pfs_12_months)
df$Group <- factor(df$Group, 
                   levels = c(0, 1),
                   labels = c("PFS < 12 months", "PFS >= 12 months"))

r2_pct <- round(adonis_result$R2[1] * 100, 2)
pval <- adonis_result$`Pr(>F)`[1]
annot_text <- paste0("R² = ", r2_pct, "%\n", "P = ", format.pval(pval, digits = 3))


#-------4.2gene_β_diversity_pfs12--------
ko_PRJNA770295 <- read.csv("1.rawData/1.genefamilies_data/PRJNA770295_genefamilies_relab_ko_unstratified.tsv", sep = "\t", header = TRUE)
ko_PRJEB43119  <- read.csv("1.rawData/1.genefamilies_data/PRJEB43119_genefamilies_relab_ko_unstratified.tsv", sep = "\t", header = TRUE)
ko_PRJNA762360 <- read.csv("1.rawData/1.genefamilies_data/PRJNA762360_genefamilies_relab_ko_unstratified.tsv", sep = "\t", header = TRUE)
ko_PRJNA1023797<- read.csv("1.rawData/1.genefamilies_data/PRJNA1023797_genefamilies_relab_ko_unstratified.tsv", sep = "\t", header = TRUE)

clin <- read.csv("2.clinical/clinical_whole.csv", row.names = 1, header = TRUE)
clin <- clin %>% filter(!is.na(pfs_12_months))

ko_merged_data <- merge(ko_PRJNA770295, ko_PRJEB43119,  by = "X..Gene.Family", all = TRUE)
ko_merged_data <- merge(ko_merged_data, ko_PRJNA762360, by = "X..Gene.Family", all = TRUE)
ko_merged_data <- merge(ko_merged_data, ko_PRJNA1023797,by = "X..Gene.Family", all = TRUE)

rownames(ko_merged_data) <- ko_merged_data$X..Gene.Family
ko_merged_data <- ko_merged_data[, -1]
colnames(ko_merged_data) <- gsub("_kneaddata.RPKs", "", colnames(ko_merged_data))

ko_merged_data[is.na(ko_merged_data)] <- 0

common_samples <- intersect(colnames(ko_merged_data), rownames(clin))
ko_merged_data <- ko_merged_data[, common_samples]
clin <- clin[common_samples, , drop = FALSE]

ko_merged_data <- ko_merged_data[, rownames(clin)]

clin$cohort <- factor(clin$cohort)

ko_adjust_batch <- adjust_batch(feature_abd = ko_merged_data,
                                batch = "cohort",
                                data = clin,
                                control = list(verbose = FALSE))

ko_merged_adj <- ko_adjust_batch$feature_abd_adj
ko_merged_filter <- data.frame(ko_merged_adj)
idx <- rowSums(ko_merged_filter) > 0
ko_merged_filter <- na.omit(ko_merged_filter[idx, , drop = FALSE])
ko_merged_filter <- t(ko_merged_filter)

clin_sub <- data.frame(samples = rownames(clin), pfs_12_months = clin$pfs_12_months, stringsAsFactors = FALSE)

dist_mat <- vegdist(ko_merged_filter, method = "bray")
pcoa <- cmdscale(dist_mat, eig = TRUE)
pc <- round(pcoa$eig / sum(pcoa$eig) * 100, digits = 2)
expl1 <- pc[1]
expl2 <- pc[2]

pc12 <- as.data.frame(pcoa$points[, 1:2])
colnames(pc12) <- c("V1", "V2")
pc12 <- pc12
pc12$samples <- row.names(pc12)

df <- merge(pc12, clin_sub, by = "samples")
df$pfs_12_months <- as.factor(df$pfs_12_months)

set.seed(2)
adonis_result <- adonis2(ko_merged_filter ~ pfs_12_months, data = clin, permutations = 999, method = "bray")
r2_pct <- round(adonis_result$R2[1] * 100, 2)
pval   <- adonis_result$`Pr(>F)`[1]



#-------5.1strain_PERMANOVA--------
species_PRJNA397906 <- read.table("1.rawData/4.species_data/PRJNA397906_relab.tsv", header = TRUE, sep = ",", stringsAsFactors = FALSE, quote = "")
species_PRJNA770295 <- read.table("1.rawData/4.species_data/PRJNA770295_relab.tsv", header = TRUE, sep = ",", stringsAsFactors = FALSE, quote = "")
species_PRJEB43119 <- read.table("1.rawData/4.species_data/PRJEB43119_relab.tsv", header = TRUE, sep = ",", stringsAsFactors = FALSE, quote = "")
species_PRJNA762360 <- read.table("1.rawData/4.species_data/PRJNA762360_relab.tsv", header = TRUE, sep = ",", stringsAsFactors = FALSE, quote = "")
species_PRJEB22863 <- read.table("1.rawData/4.species_data/PRJEB22863_relab.tsv", header = TRUE, sep = ",", stringsAsFactors = FALSE, quote = "")
species_PRJNA1023797 <- read.table("1.rawData/4.species_data/PRJNA1023797_relab.tsv", header = TRUE, sep = ",", stringsAsFactors = FALSE, quote = "")

clin <- read.csv("2.clinical/clinical_whole.csv", row.names = 1)  
clin <- clin[, c("gender_num", "age_bins",  "cohort")]
clin <- na.omit(clin)

species_merged_data <- Reduce(function(x, y) merge(x, y, by = "Genome", all = TRUE),
                              list(species_PRJNA397906, species_PRJNA770295, species_PRJEB43119, species_PRJNA762360, species_PRJEB22863, species_PRJNA1023797))
rownames(species_merged_data) <- species_merged_data$Genome
species_merged_data <- species_merged_data[, -1]
species_merged_data <- t(species_merged_data)

common_samples <- intersect(rownames(species_merged_data), rownames(clin))
species_merged_data <- species_merged_data[common_samples, ]

combined_data <- merge(species_merged_data, clin, 
                       by = "row.names", all = FALSE) %>%
  column_to_rownames("Row.names") 

species_merged_data <- combined_data %>% select(colnames(species_merged_data))
clin <- combined_data %>% select(colnames(clin[, c("gender_num", "age_bins",  "cohort")]))

clin <- clin %>%
  mutate(
    gender_num = as.factor(gender_num),
    cohort = as.factor(cohort),
    age_bins = as.numeric(age_bins),
  )
species_merged_data[is.na(species_merged_data)]<-0

species_distance_matrix <- vegdist(species_merged_data, method = "bray")  

variables <- c("gender_num", "age_bins",  "cohort")

species_R2_matrix <- matrix(NA, nrow = length(variables), ncol = 1, dimnames = list(variables, "R²"))
species_p_matrix  <- matrix(NA, nrow = length(variables), ncol = 1, dimnames = list(variables, "p-value"))

for (var in variables) {
  adonis_res <- adonis2(as.formula(paste("species_distance_matrix ~", var)), 
                        data = clin, permutations = 999)
  species_R2_matrix[var, "R²"] <- adonis_res$R2[1]
  species_p_matrix[var, "p-value"] <- adonis_res$`Pr(>F)`[1]
}

species_R2_df <- as.data.frame(species_R2_matrix)
colnames(species_R2_df)[1] <- "species"
rownames(species_R2_df) <- c("Gender", "Age",  "Cohort")
species_R2_df$`species` <- round(species_R2_df$`species` * 100, 2)

species_display_values <- ifelse(species_p_matrix <= 0.001, 
                                 paste0("***\n", round(species_R2_matrix * 100, 2)),
                                 ifelse(species_p_matrix <= 0.01, 
                                        paste0("**\n", round(species_R2_matrix * 100, 2)),
                                        ifelse(species_p_matrix <= 0.05, 
                                               paste0("*\n", round(species_R2_matrix * 100, 2)),
                                               round(species_R2_matrix * 100, 2))))

colnames(species_display_values)[1] <- "species_pvalue"
rownames(species_display_values) <- c("Gender", "Age",  "Cohort")



#-------5.2gene_PERMANOVA--------
ko_PRJNA397906 <- read.csv("1.rawData/1.genefamilies_data/PRJNA397906_genefamilies_relab_ko_unstratified.tsv", sep = "\t")
ko_PRJNA770295 <- read.csv("1.rawData/1.genefamilies_data/PRJNA770295_genefamilies_relab_ko_unstratified.tsv", sep = "\t")
ko_PRJEB43119 <- read.csv("1.rawData/1.genefamilies_data/PRJEB43119_genefamilies_relab_ko_unstratified.tsv", sep = "\t")
ko_PRJNA762360 <- read.csv("1.rawData/1.genefamilies_data/PRJNA762360_genefamilies_relab_ko_unstratified.tsv", sep = "\t")
ko_PRJEB22863 <- read.csv("1.rawData/1.genefamilies_data/PRJEB22863_genefamilies_relab_ko_unstratified.tsv", sep = "\t")
ko_PRJNA1023797 <- read.csv("1.rawData/1.genefamilies_data/PRJNA1023797_genefamilies_relab_ko_unstratified.tsv", sep = "\t")

clin <- read.csv("2.clinical/clinical_whole.csv", row.names = 1)  
clin <- clin[, c("gender_num", "age_bins", "cohort")]
clin <- na.omit(clin)

ko_merged_data <- merge(ko_PRJNA397906, ko_PRJNA770295, by = "X..Gene.Family", all = TRUE)
ko_merged_data <- merge(ko_merged_data, ko_PRJEB43119, by = "X..Gene.Family", all = TRUE)
ko_merged_data <- merge(ko_merged_data, ko_PRJNA762360, by = "X..Gene.Family", all = TRUE)
ko_merged_data <- merge(ko_merged_data, ko_PRJEB22863, by = "X..Gene.Family", all = TRUE)
ko_merged_data <- merge(ko_merged_data, ko_PRJNA1023797, by = "X..Gene.Family", all = TRUE)

rownames(ko_merged_data) <- ko_merged_data$X..Gene.Family
ko_merged_data <- ko_merged_data[, -1]
colnames(ko_merged_data) <- gsub("_kneaddata.RPKs", "", colnames(ko_merged_data))
ko_merged_data <- t(ko_merged_data)

common_samples <- intersect(rownames(ko_merged_data), rownames(clin))
ko_merged_data <- ko_merged_data[common_samples, ]

combined_data <- merge(ko_merged_data, clin, 
                       by = "row.names", all = FALSE) %>%
  column_to_rownames("Row.names") 

ko_merged_data <- combined_data %>% select(colnames(ko_merged_data))
clin <- combined_data %>% select(colnames(clin[, c("gender_num", "age_bins", "cohort")]))
ko_merged_data[is.na(ko_merged_data)]<-0

clin <- clin %>%
  mutate(
    gender_num = as.factor(gender_num),
    cohort = as.factor(cohort),
    age_bins = as.numeric(age_bins)
  )

ko_distance_matrix <- vegdist(ko_merged_data, method = "bray")  

variables <- c("gender_num", "age_bins",  "cohort")

ko_R2_matrix <- matrix(NA, nrow = length(variables), ncol = 1, dimnames = list(variables, "R²"))
ko_p_matrix  <- matrix(NA, nrow = length(variables), ncol = 1, dimnames = list(variables, "p-value"))

for (var in variables) {
  adonis_res <- adonis2(as.formula(paste("ko_distance_matrix ~", var)), 
                        data = clin, permutations = 999)
  ko_R2_matrix[var, "R²"] <- adonis_res$R2[1]
  ko_p_matrix[var, "p-value"] <- adonis_res$`Pr(>F)`[1]
}

ko_R2_df <- as.data.frame(ko_R2_matrix)
colnames(ko_R2_df)[1] <- "KO gene"
rownames(ko_R2_df) <- c("Gender", "Age",  "Cohort")
ko_R2_df$`KO gene` <- round(ko_R2_df$`KO gene` * 100, 2)

ko_display_values <- ifelse(ko_p_matrix < 0.005, 
                            paste0("***\n", round(ko_R2_matrix * 100, 2)),
                            ifelse(ko_p_matrix < 0.01, 
                                   paste0("**\n", round(ko_R2_matrix * 100, 2)),
                                   ifelse(ko_p_matrix < 0.05, 
                                          paste0("*\n", round(ko_R2_matrix * 100, 2)),
                                          round(ko_R2_matrix * 100, 2))))

colnames(ko_display_values)[1] <- "ko_pvalue"
rownames(ko_display_values) <- c("Gender", "Age", "Cohort")