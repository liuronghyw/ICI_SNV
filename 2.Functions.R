### Function for correlation analysis
### 2026-1-4
### Liao zhijun


library(tidyverse)
library(ggpubr)
library(GGally)
library(ggmosaic)
library(cowplot)
library(ggsci)
library(ggthemes)
library(gplots)
library(VennDiagram)
library(circlize)
library(viridis)
library(wesanderson)
library(ggalluvial)
library(meta)

library(reshape2)
library(Hmisc)
library(vegan)
library(microbiome)
library(mediation)
library(metafor)
library(survival)
library(doParallel)

#1.1 Logistic regression function for correlation analysis between Strain and response
Strain_response_frac_with_agebins_gender <- function(microdata, clindata, count, n_sample_cutoff, cv_value, out) {
  micro <- read.table(microdata, header = TRUE, sep = ",", quote = "", check.names = FALSE, stringsAsFactors = FALSE)
  clin  <- read.csv(clindata, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)

  clin$age_bins <- as.numeric(clin$age_bins)
  clin$gender <- ifelse(is.na(clin$gender), NA,
                        ifelse(clin$gender == "Male", 1,
                               ifelse(clin$gender == "Female", 0, clin$gender)))
  
  genus_ID <- micro[, 1]
  ngenus <- nrow(micro)
  pvalue <- rep(NA, ngenus)
  beta   <- rep(NA, ngenus)
  beta_l <- rep(NA, ngenus)
  beta_r <- rep(NA, ngenus)
  se     <- rep(NA, ngenus)
  gender_included <- rep(NA, ngenus)
  nsamp <- rep(NA, ngenus)
  cv_values <- rep(NA, ngenus)
  resp_counts <- rep(NA, ngenus)
  non_resp_counts <- rep(NA, ngenus)
  
  colnames(clin)[1] <- "id"
  
  for (i in seq_len(ngenus)) {
    genus_row <- micro[i, ]
    exp <- t(genus_row[-1])
    RID <- rownames(exp)
    exp_df <- data.frame(genus = as.numeric(exp[,1]), id = RID, stringsAsFactors = FALSE)
    
    cor <- merge(clin, exp_df, by = "id")
    cor <- cor[!is.na(cor$genus), , drop = FALSE]
    
    resp_table <- table(cor$response_code)
    resp_num <- ifelse(1 %in% names(resp_table), resp_table["1"], 0)
    non_resp_num <- ifelse(0 %in% names(resp_table), resp_table["0"], 0)
    
    if (mean(cor$genus) == 0) {
      cv <- 0
    } else {
      cv <- sd(cor$genus) / mean(cor$genus)
    }
    
    nonzero_count <- sum(cor$genus > 0)
    nonzero_ratio <- nonzero_count / nrow(cor)
    
    if (nrow(cor) < n_sample_cutoff || 
        length(unique(cor$response_code)) <= 1 ||
        resp_num < count || 
        non_resp_num < count ||
        mean(cor$genus) < 1e-5 || 
        nonzero_count < 20 ||
        cv < cv_value) {
      next
    }
    
    qt <- quantile(cor$genus, probs = c(0.25, 0.5, 0.75), na.rm = TRUE)
    cor$Qt <- NA_integer_
    cor$Qt[!is.na(cor$genus) & cor$genus <= qt[1]] <- 1
    cor$Qt[!is.na(cor$genus) & cor$genus > qt[1] & cor$genus <= qt[2]] <- 2
    cor$Qt[!is.na(cor$genus) & cor$genus > qt[2] & cor$genus <= qt[3]] <- 3
    cor$Qt[!is.na(cor$genus) & cor$genus > qt[3]] <- 4
    
    cor_model <- cor[complete.cases(cor[, c("response_code", "Qt", "age_bins")]), , drop = FALSE]
    cor_model$age_bins <- as.numeric(cor_model$age_bins)
    cor_model$Qt <- as.numeric(cor_model$Qt)
    cor_model$response_code <- as.factor(cor_model$response_code)
    cor_model$gender <- as.factor(cor_model$gender)
    
    resp_table_model <- table(cor_model$response_code)
    resp_num_model <- ifelse(1 %in% names(resp_table_model), resp_table_model["1"], 0)
    non_resp_num_model <- ifelse(0 %in% names(resp_table_model), resp_table_model["0"], 0)
    
    if (nrow(cor_model) < n_sample_cutoff || 
        resp_num_model < count || 
        non_resp_num_model < count) {
      next
    }
    
    genders_present <- unique(na.omit(cor_model$gender))
    gender_table <- table(cor_model$gender)
    include_gender <- length(genders_present) > 1  
    
    model <- NULL
    if (include_gender) {
      cor_model$gender <- as.factor(cor_model$gender)
      if (length(unique(na.omit(cor_model$gender))) > 1) {
        try(model <- glm(response_code ~ Qt + gender + age_bins, 
                         family = binomial(link = "logit"), 
                         data = cor_model), silent = TRUE)
      }
      if (is.null(model)) {
        try(model <- glm(response_code ~ Qt + age_bins, 
                         family = binomial(link = "logit"), 
                         data = cor_model), silent = TRUE)
        include_gender <- FALSE
      }
    } else {
      try(model <- glm(response_code ~ Qt + age_bins, 
                       family = binomial(link = "logit"), 
                       data = cor_model), silent = TRUE)
    }
    
    if (is.null(model)) next
    
    fitSum <- summary(model)
    coef_tab <- fitSum$coefficients
    if ("Qt" %in% rownames(coef_tab)) {
      p_qt <- coef_tab["Qt", "Pr(>|z|)"]
      B_qt <- coef_tab["Qt", "Estimate"]
      SE_qt <- coef_tab["Qt", "Std. Error"]
      ci_left <- NA; ci_right <- NA
      ci_try <- try({
        ci_mat <- confint(model)
        if ("Qt" %in% rownames(ci_mat)) {
          ci_left <- ci_mat["Qt", 1]
          ci_right <- ci_mat["Qt", 2]
        }
      }, silent = TRUE)
      
      pvalue[i] <- p_qt
      beta[i] <- B_qt
      beta_l[i] <- ci_left
      beta_r[i] <- ci_right
      se[i] <- SE_qt
      gender_included[i] <- include_gender
      nsamp[i] <- nrow(cor_model)
      cv_values[i] <- cv
      resp_counts[i] <- resp_num_model
      non_resp_counts[i] <- non_resp_num_model
    }
  }
  
  re <- data.frame(
    pvalue = pvalue,
    beta = beta,
    beta_l = beta_l,
    beta_r = beta_r,
    se = se,
    Gender_Included = gender_included,
    N = nsamp,
    CV = cv_values,
    Resp_num = resp_counts,
    Non_Resp_num = non_resp_counts,
    row.names = genus_ID,
    stringsAsFactors = FALSE
  )
  write.csv(re, out, row.names = TRUE)
  return(invisible(re))
}

#1.2 Logistic regression function for correlation analysis between KO gene and response
Gene_drug_response_with_agebin_gender <- function(datain, clinin, name, count, number_of_cores, n_sample_cutoff, cv_value, out) {
  
  species <- read.table(datain, header = TRUE,sep = "\t", quote = "", stringsAsFactors = FALSE )
  colnames(species)[-1] <- gsub(name, "", colnames(species)[-1])
  
  filtered_data <- species %>% rowwise() %>% filter(length(unique(c_across(2:ncol(species)))) > 2) %>% as.data.frame()  
  rownames(filtered_data) <- filtered_data[, 1]
  filtered_data <- filtered_data[, -1]
  
  clin <- read.csv(clinin, header = TRUE)
  filtered_data <- as.data.frame(t(filtered_data))
  filtered_data$id <- row.names(filtered_data)
  cor <- merge(clin, filtered_data, by.x = "id", by.y = "id")
  
  clinical_data <- cor[, 1:32]
  count_data <- clinical_data$response_code
  
  result <- data.frame(
    matrix(NA, nrow = 0, ncol = 13)
  )  
  colnames(result) <- c(
    "ID", "B", "wald", "se", "pvalue", "OR", "OR_Left", "OR_Right", 
    "Gender_Included", "CV", "Resp_num", "Non_Resp_num", "NonZero_Ratio"
  )
  
  num_cores <- number_of_cores
  cl <- makeCluster(num_cores)
  registerDoParallel(cl)
  
  results <- foreach(
    col = 33:ncol(cor), 
    .packages = c("stats", "methods", "foreach", "dplyr")
  ) %dopar% {
    
    pathway <- colnames(cor)[col]
    
    merged_data <- as.data.frame(
      cbind(
        count_data, 
        clinical_data$age_bins, 
        clinical_data$gender, 
        cor[, col]
      )
    )
    colnames(merged_data) <- c("response", "age_bins", "gender", "freq")
    
    merged_data$gender <- as.factor(merged_data$gender)
    merged_data$response <- as.factor(merged_data$response)
    merged_data$age_bins <- as.numeric(merged_data$age_bins)
    merged_data$freq <- as.numeric(merged_data$freq)
    
    qt <- quantile(merged_data$freq, probs = c(0.25, 0.5, 0.75), na.rm = TRUE)
    n <- nrow(merged_data)
    
    for (j in 1:n) {
      if (is.na(merged_data$freq[j])) { 
        merged_data$Qt[j] <- NA
      } else if (merged_data$freq[j] <= qt[1]) { 
        merged_data$Qt[j] <- 1
      } else if (merged_data$freq[j] > qt[1] & merged_data$freq[j] <= qt[2]) {
        merged_data$Qt[j] <- 2
      } else if (merged_data$freq[j] > qt[2] & merged_data$freq[j] <= qt[3]) {
        merged_data$Qt[j] <- 3
      } else if (merged_data$freq[j] > qt[3]) {
        merged_data$Qt[j] <- 4
      }
    }
    
    merged_data <- merged_data[complete.cases(merged_data), ]
    
    non_zero_ratio <- sum(merged_data$freq != 0) / nrow(merged_data)
    
    num <- table(merged_data$response)
    min_number <- min(num)
    num_levels <- as.numeric(table(merged_data$gender))
    n_sample <- nrow(merged_data)
    
    if (mean(merged_data$freq) == 0) {
      cv <- 0
    } else {
      cv <- sd(merged_data$freq) / mean(merged_data$freq)
    }
    
    if (n_sample >= n_sample_cutoff & 
        num_levels[1] > 0 & 
        num_levels[2] > 0 & 
        min_number >= count & 
        cv >= cv_value) {
      model <- glm(
        response ~ Qt + age_bins + gender, 
        family = binomial(link = "logit"), 
        data = merged_data
      )
      gender_included <- TRUE
    } else if (n_sample >= n_sample_cutoff & 
               (num_levels[1] == 0 | num_levels[2] == 0) & 
               min_number >= count & 
               cv >= cv_value) {
      model <- glm(
        response ~ Qt + age_bins, 
        family = binomial(link = "logit"), 
        data = merged_data
      )
      gender_included <- FALSE
    } else {
      result_row <- data.frame(
        ID = pathway,
        B = NA,
        wald = NA,
        se = NA,
        pvalue = NA,
        OR = NA,
        OR_Left = NA,
        OR_Right = NA,
        Gender_Included = NA,
        CV = NA,
        Resp_num = NA,
        Non_Resp_num = NA,
        NonZero_Ratio = non_zero_ratio
      )  
      return(result_row)
    }
    
    fitSum <- summary(model)
    pvalue <- fitSum$coefficients[2, 4]
    wald <- fitSum$coefficients[2, 3]^2
    valueB <- fitSum$coefficients[2, 1]
    SE <- fitSum$coefficients[2, 2]
    OR <- exp(fitSum$coefficients[2, 1])
    
    ci_left <- NA
    ci_right <- NA
    tryCatch({
      ci <- exp(confint(model))[2, ]
      ci_left <- ci[1]
      ci_right <- ci[2]}, error = function(e) {})
    
    result_row <- data.frame(
      ID = pathway,
      B = valueB,
      wald = wald,
      se = SE,
      pvalue = pvalue,
      OR = OR,
      OR_Left = ci_left,
      OR_Right = ci_right,
      Gender_Included = gender_included,
      CV = cv,
      Resp_num = num[2],
      Non_Resp_num = num[1],
      NonZero_Ratio = non_zero_ratio
    )  
    
    return(result_row)
  }
  
  result <- do.call(rbind, results)
  write.csv(result, out, row.names = FALSE)
  stopCluster(cl)
}


#1.3 Logistic regression function for correlation analysis between SNV and response
SNV_drug_response_with_agebin_gender <- function(datain, clinin, count, number_of_cores, n_sample_cutoff, cv_value, out) {
  
  species_raw <- fread(datain, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
  species <- as.data.frame(species_raw)
  
  rownames(species) <- species[[1]]
  species[[1]] <- NULL
  
  filtered_data <- species %>% 
    select(where(~ length(unique(.[!is.na(.)])) > 1))
  
  filtered_data$id <- rownames(filtered_data)
  
  clin <- fread(clinin, data.table = FALSE)
  
  cor <- merge(clin, filtered_data, by.x = "id", by.y = "id")
  
  clinical_data <- cor[, 1:32]
  count_data <- clinical_data$response_code
  
  result <- data.frame(matrix(NA, nrow = 0, ncol = 12))
  colnames(result) <- c("SNP", "B", "wald", "se", "pvalue", "OR", "OR_Left", "OR_Right",
                        "Gender_Included", "CV", "Resp_num", "Non_Resp_num")
  
  cl <- makeCluster(number_of_cores)
  registerDoParallel(cl)
  
  results <- foreach(col = 33:ncol(cor), .packages = c("stats", "foreach", "dplyr")) %dopar% {
    snp <- colnames(cor)[col]
    
    merged_data <- data.frame(
      response = count_data,
      age_bins = clinical_data$age_bins,
      gender = clinical_data$gender,
      freq = as.numeric(cor[[col]])
    )
    
    merged_data$gender <- as.factor(merged_data$gender)
    merged_data$response <- as.factor(merged_data$response)
    merged_data$age_bins <- as.numeric(merged_data$age_bins)
    
    merged_data <- merged_data[complete.cases(merged_data), ]
    
    num <- table(merged_data$response)
    min_number <- min(num)
    num_levels <- as.numeric(table(merged_data$gender))
    n_sample <- nrow(merged_data)
    cv <- sd(merged_data$freq) / mean(merged_data$freq)
    
    if (is.na(cv)) {
      return(data.frame(SNP = snp, B = NA, wald = NA, se = NA, pvalue = NA, OR = NA,
                        OR_Left = NA, OR_Right = NA, Gender_Included = NA,
                        CV = NA, Resp_num = NA, Non_Resp_num = NA))
    }
    
    if (n_sample >= n_sample_cutoff && num_levels[1] > 0 && num_levels[2] > 0 && min_number >= count && cv >= cv_value) {
      model <- glm(response ~ freq + age_bins + gender, family = binomial(link = "logit"), data = merged_data)
      gender_included <- TRUE
    } else if (n_sample >= n_sample_cutoff && (num_levels[1] == 0 || num_levels[2] == 0) && min_number >= count && cv >= cv_value) {
      model <- glm(response ~ freq + age_bins, family = binomial(link = "logit"), data = merged_data)
      gender_included <- FALSE
    } else {
      return(data.frame(SNP = snp, B = NA, wald = NA, se = NA, pvalue = NA, OR = NA,
                        OR_Left = NA, OR_Right = NA, Gender_Included = NA,
                        CV = cv, Resp_num = NA, Non_Resp_num = NA))
    }
    
    fitSum <- summary(model)
    pvalue <- fitSum$coefficients[2, 4]
    wald <- fitSum$coefficients[2, 3]^2
    valueB <- fitSum$coefficients[2, 1]
    SE <- fitSum$coefficients[2, 2]
    OR <- exp(valueB)
    
    ci_left <- NA
    ci_right <- NA
    tryCatch({
      ci <- exp(confint(model))[2, ]
      ci_left <- ci[1]
      ci_right <- ci[2]
    }, error = function(e) {})
    
    return(data.frame(SNP = snp, B = valueB, wald = wald, se = SE, pvalue = pvalue, OR = OR,
                      OR_Left = ci_left, OR_Right = ci_right, Gender_Included = gender_included,
                      CV = cv, Resp_num = num[2], Non_Resp_num = num[1]))
  }
  
  stopCluster(cl)
  result <- do.call(rbind, results)
  
  write.csv(result, out, row.names = FALSE)
}


#2.1 Logistic regression function for correlation analysis between Strain and pfs12
Strain_pfs12_frac_with_agebins_gender <- function(microdata, clindata, count, n_sample_cutoff, cv_value, out) {

  micro <- read.table(microdata, header = TRUE, sep = ",", quote = "", check.names = FALSE, stringsAsFactors = FALSE)
  clin  <- read.csv(clindata, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)

  clin$age_bins <- as.numeric(clin$age_bins)
  clin$gender <- ifelse(is.na(clin$gender), NA,
                        ifelse(clin$gender == "Male", 1,
                               ifelse(clin$gender == "Female", 0, clin$gender)))
  
  genus_ID <- micro[, 1]
  ngenus <- nrow(micro)
  pvalue <- rep(NA, ngenus)
  beta   <- rep(NA, ngenus)
  beta_l <- rep(NA, ngenus)
  beta_r <- rep(NA, ngenus)
  se     <- rep(NA, ngenus)
  gender_included <- rep(NA, ngenus)
  nsamp <- rep(NA, ngenus)
  cv_values <- rep(NA, ngenus)
  pfs12_counts <- rep(NA, ngenus)
  non_pfs12_counts <- rep(NA, ngenus)
  
  colnames(clin)[1] <- "id"
  for (i in seq_len(ngenus)) {
    genus_row <- micro[i, ]
    exp <- t(genus_row[-1])
    RID <- rownames(exp)
    exp_df <- data.frame(genus = as.numeric(exp[,1]), id = RID, stringsAsFactors = FALSE)
    
    cor <- merge(clin, exp_df, by = "id")
    cor <- cor[!is.na(cor$genus), , drop = FALSE]
    
    pfs12_table <- table(cor$pfs_12_months)
    pfs12_num <- ifelse(1 %in% names(pfs12_table), pfs12_table["1"], 0)
    non_pfs12_num <- ifelse(0 %in% names(pfs12_table), pfs12_table["0"], 0)
    
    if (mean(cor$genus) == 0) {
      cv <- 0
    } else {
      cv <- sd(cor$genus) / mean(cor$genus)
    }
    
    nonzero_count <- sum(cor$genus > 0)
    nonzero_ratio <- nonzero_count / nrow(cor)
    
    if (nrow(cor) < n_sample_cutoff || 
        length(unique(cor$pfs_12_months)) <= 1 ||
        pfs12_num < count || 
        non_pfs12_num < count ||
        mean(cor$genus) < 1e-5 || 
        nonzero_count < 20 ||
        cv < cv_value) {
      next
    }
    
    qt <- quantile(cor$genus, probs = c(0.25, 0.5, 0.75), na.rm = TRUE)
    cor$Qt <- NA_integer_
    cor$Qt[!is.na(cor$genus) & cor$genus <= qt[1]] <- 1
    cor$Qt[!is.na(cor$genus) & cor$genus > qt[1] & cor$genus <= qt[2]] <- 2
    cor$Qt[!is.na(cor$genus) & cor$genus > qt[2] & cor$genus <= qt[3]] <- 3
    cor$Qt[!is.na(cor$genus) & cor$genus > qt[3]] <- 4
    
    cor_model <- cor[complete.cases(cor[, c("pfs_12_months", "Qt", "age_bins")]), , drop = FALSE]
    cor_model$age_bins <- as.numeric(cor_model$age_bins)
    cor_model$Qt <- as.numeric(cor_model$Qt)
    cor_model$pfs_12_months <- as.factor(cor_model$pfs_12_months)
    cor_model$gender <- as.factor(cor_model$gender)
    
    pfs12_table_model <- table(cor_model$pfs_12_months)
    pfs12_num_model <- ifelse(1 %in% names(pfs12_table_model), pfs12_table_model["1"], 0)
    non_pfs12_num_model <- ifelse(0 %in% names(pfs12_table_model), pfs12_table_model["0"], 0)
    
    if (nrow(cor_model) < n_sample_cutoff || 
        pfs12_num_model < count || 
        non_pfs12_num_model < count) {
      next
    }
    
    genders_present <- unique(na.omit(cor_model$gender))
    gender_table <- table(cor_model$gender)
    include_gender <- length(genders_present) > 1  
    
    model <- NULL
    if (include_gender) {
      cor_model$gender <- as.factor(cor_model$gender)
      if (length(unique(na.omit(cor_model$gender))) > 1) {
        try(model <- glm(pfs_12_months ~ Qt + gender + age_bins, 
                         family = binomial(link = "logit"), 
                         data = cor_model), silent = TRUE)
      }
      if (is.null(model)) {
        try(model <- glm(pfs_12_months ~ Qt + age_bins, 
                         family = binomial(link = "logit"), 
                         data = cor_model), silent = TRUE)
        include_gender <- FALSE
      }
    } else {
      try(model <- glm(pfs_12_months ~ Qt + age_bins, 
                       family = binomial(link = "logit"), 
                       data = cor_model), silent = TRUE)
    }
    
    if (is.null(model)) next
    
    fitSum <- summary(model)
    coef_tab <- fitSum$coefficients
    if ("Qt" %in% rownames(coef_tab)) {
      p_qt <- coef_tab["Qt", "Pr(>|z|)"]
      B_qt <- coef_tab["Qt", "Estimate"]
      SE_qt <- coef_tab["Qt", "Std. Error"]
      ci_left <- NA; ci_right <- NA
      ci_try <- try({
        ci_mat <- confint(model)
        if ("Qt" %in% rownames(ci_mat)) {
          ci_left <- ci_mat["Qt", 1]
          ci_right <- ci_mat["Qt", 2]
        }
      }, silent = TRUE)
      
      pvalue[i] <- p_qt
      beta[i] <- B_qt
      beta_l[i] <- ci_left
      beta_r[i] <- ci_right
      se[i] <- SE_qt
      gender_included[i] <- include_gender
      nsamp[i] <- nrow(cor_model)
      cv_values[i] <- cv
      pfs12_counts[i] <- pfs12_num_model
      non_pfs12_counts[i] <- non_pfs12_num_model
    }
  }
  
  re <- data.frame(
    pvalue = pvalue,
    beta = beta,
    beta_l = beta_l,
    beta_r = beta_r,
    se = se,
    Gender_Included = gender_included,
    N = nsamp,
    CV = cv_values,
    pfs12_num = pfs12_counts,
    Non_pfs12_num = non_pfs12_counts,
    row.names = genus_ID,
    stringsAsFactors = FALSE
  )
  write.csv(re, out, row.names = TRUE)
  return(invisible(re))
}

#2.2 Logistic regression function for correlation analysis between KO gene and pfs12
pfs_12_months_with_agebin_gender <- function(datain, clinin, number_of_cores, n_sample_cutoff, cv_value, out) {
  
  species <- read.table( datain, header = TRUE,  sep = "\t",  quote = "",  stringsAsFactors = FALSE )
  colnames(species)[-1] <- gsub(name, "", colnames(species)[-1])
  
  filtered_data <- species %>%
    rowwise() %>%
    filter(length(unique(c_across(2:ncol(species)))) > 2) %>%
    as.data.frame()  
  rownames(filtered_data) <- filtered_data[, 1]
  filtered_data <- filtered_data[, -1]
  
    clin <- read.csv(clinin, header = TRUE)
  filtered_data <- as.data.frame(t(filtered_data))
  filtered_data$id <- row.names(filtered_data)
  cor <- merge(clin, filtered_data, by.x = "id", by.y = "id")
  
  clinical_data <- cor[, 1:32]
  count_data <- clinical_data$pfs_12_months
  
  result <- data.frame(
    matrix(NA, nrow = 0, ncol = 13)
  )  
  colnames(result) <- c(
    "ID", "B", "wald", "se", "pvalue", "OR", "OR_Left", "OR_Right", 
    "Gender_Included", "CV", "pfs12_num", "Non_pfs12_num", "NonZero_Ratio"
  )
  
  num_cores <- number_of_cores
  cl <- makeCluster(num_cores)
  registerDoParallel(cl)
  
  results <- foreach(
    col = 33:ncol(cor), 
    .packages = c("stats", "methods", "foreach", "dplyr")
  ) %dopar% {
    
    pathway <- colnames(cor)[col]
    
    merged_data <- as.data.frame(
      cbind(
        count_data, 
        clinical_data$age_bins, 
        clinical_data$gender, 
        cor[, col]
      )
    )
    colnames(merged_data) <- c("pfs_12_months", "age_bins", "gender", "freq")
    
    merged_data$gender <- as.factor(merged_data$gender)
    merged_data$pfs_12_months <- as.factor(merged_data$pfs_12_months)
    merged_data$age_bins <- as.numeric(merged_data$age_bins)
    merged_data$freq <- as.numeric(merged_data$freq)
    
    qt <- quantile(merged_data$freq, probs = c(0.25, 0.5, 0.75), na.rm = TRUE)
    n <- nrow(merged_data)
    
    for (j in 1:n) {
      if (is.na(merged_data$freq[j])) { 
        merged_data$Qt[j] <- NA
      } else if (merged_data$freq[j] <= qt[1]) { 
        merged_data$Qt[j] <- 1
      } else if (merged_data$freq[j] > qt[1] & merged_data$freq[j] <= qt[2]) {
        merged_data$Qt[j] <- 2
      } else if (merged_data$freq[j] > qt[2] & merged_data$freq[j] <= qt[3]) {
        merged_data$Qt[j] <- 3
      } else if (merged_data$freq[j] > qt[3]) {
        merged_data$Qt[j] <- 4
      }
    }
    
    merged_data <- merged_data[complete.cases(merged_data), ]
    
    non_zero_ratio <- sum(merged_data$freq != 0) / nrow(merged_data)
    
    num <- table(merged_data$pfs_12_months)
    min_number <- min(num)
    num_levels <- as.numeric(table(merged_data$gender))
    n_sample <- nrow(merged_data)
    
    if (mean(merged_data$freq) == 0) {
      cv <- 0
    } else {
      cv <- sd(merged_data$freq) / mean(merged_data$freq)
    }
    
    if (n_sample >= n_sample_cutoff & 
        num_levels[1] > 0 & 
        num_levels[2] > 0 & 
        min_number >= count & 
        cv >= cv_value) {
      model <- glm(
        pfs_12_months ~ Qt + age_bins + gender, 
        family = binomial(link = "logit"), 
        data = merged_data
      )
      gender_included <- TRUE
    } else if (n_sample >= n_sample_cutoff & 
               (num_levels[1] == 0 | num_levels[2] == 0) & 
               min_number >= count & 
               cv >= cv_value) {
      model <- glm(
        pfs_12_months ~ Qt + age_bins, 
        family = binomial(link = "logit"), 
        data = merged_data
      )
      gender_included <- FALSE
    } else {
      result_row <- data.frame(
        ID = pathway,
        B = NA,
        wald = NA,
        se = NA,
        pvalue = NA,
        OR = NA,
        OR_Left = NA,
        OR_Right = NA,
        Gender_Included = NA,
        CV = NA,
        pfs12_num = NA,
        Non_pfs12_num = NA,
        NonZero_Ratio = non_zero_ratio
      )  
      return(result_row)
    }
    
    fitSum <- summary(model)
    pvalue <- fitSum$coefficients[2, 4]
    wald <- fitSum$coefficients[2, 3]^2
    valueB <- fitSum$coefficients[2, 1]
    SE <- fitSum$coefficients[2, 2]
    OR <- exp(fitSum$coefficients[2, 1])
    
    ci_left <- NA
    ci_right <- NA
    tryCatch({
      ci <- exp(confint(model))[2, ]
      ci_left <- ci[1]
      ci_right <- ci[2]
    }, error = function(e) {})
    
    result_row <- data.frame(
      ID = pathway,
      B = valueB,
      wald = wald,
      se = SE,
      pvalue = pvalue,
      OR = OR,
      OR_Left = ci_left,
      OR_Right = ci_right,
      Gender_Included = gender_included,
      CV = cv,
      pfs12_num = num[2],
      Non_pfs12_num = num[1],
      NonZero_Ratio = non_zero_ratio
    ) 
    return(result_row)
  }
  
  
  result <- do.call(rbind, results)
  write.csv(result, out, row.names = FALSE)
  stopCluster(cl)
}

#2.3 Logistic regression function for correlation analysis between SNV and pfs12
SNV_pfs_12_months_with_agebin_gender <- function(datain, clinin, count, number_of_cores, n_sample_cutoff, cv_value, out) {
  
  species_raw <- fread(datain, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
  species <- as.data.frame(species_raw)
  
  rownames(species) <- species[[1]]
  species[[1]] <- NULL
  
  filtered_data <- species[, sapply(species, function(x) length(unique(x[!is.na(x)])) > 1)]
  
  filtered_data$id <- rownames(species)
  
  clin <- read.csv(clinin, header = TRUE)
  cor <- merge(clin, filtered_data, by.x = "id", by.y = "id")
  
  clinical_data <- cor[, 1:32]  
  count_data <- clinical_data$pfs_12_months
  
  result <- data.frame(matrix(NA, nrow = 0, ncol = 12))
  colnames(result) <- c("SNP", "B", "wald", "se", "pvalue", "OR", "OR_Left", "OR_Right", "Gender_Included", "CV", "pfs12", "non_pfs12")
  
  cl <- makeCluster(number_of_cores)
  registerDoParallel(cl)
  
  results <- foreach(col = 33:ncol(cor), .packages = c("stats", "foreach", "dplyr")) %dopar% {
    snp <- colnames(cor)[col]
    
    merged_data <- data.frame(
      pfs_12_months = as.factor(clinical_data$pfs_12_months),
      age_bins = as.numeric(clinical_data$age_bins),
      gender = as.factor(clinical_data$gender),
      freq = as.numeric(cor[[col]])
    )
    
    merged_data <- merged_data[complete.cases(merged_data), ]
    if (nrow(merged_data) == 0) {
      return(data.frame(SNP = snp, B = NA, wald = NA, se = NA, pvalue = NA, OR = NA,
                        OR_Left = NA, OR_Right = NA, Gender_Included = NA,
                        CV = NA, pfs12 = NA, non_pfs12 = NA))
    }
    
    num <- table(merged_data$pfs_12_months)
    min_number <- min(num)
    num_levels <- as.numeric(table(merged_data$gender))
    n_sample <- nrow(merged_data)
    cv <- sd(merged_data$freq) / mean(merged_data$freq)
    
     if (is.na(cv)) {
      return(data.frame(SNP = snp, B = NA, wald = NA, se = NA, pvalue = NA, OR = NA,
                        OR_Left = NA, OR_Right = NA, Gender_Included = NA,
                        CV = NA, pfs12 = NA, non_pfs12 = NA))
    }
    
    if (n_sample >= n_sample_cutoff && cv >= cv_value && num_levels[1] > 0 && num_levels[2] > 0 && min_number >= count) {
      model <- glm(pfs_12_months ~ freq + age_bins + gender, family = binomial(link = "logit"), data = merged_data)
      gender_included <- TRUE
    } else if (n_sample >= n_sample_cutoff && cv >= cv_value && min_number >= count) {
      model <- glm(pfs_12_months ~ freq + age_bins, family = binomial(link = "logit"), data = merged_data)
      gender_included <- FALSE
    } else {
      return(data.frame(SNP = snp, B = NA, wald = NA, se = NA, pvalue = NA, OR = NA,
                        OR_Left = NA, OR_Right = NA, Gender_Included = NA,
                        CV = cv, pfs12 = NA, non_pfs12 = NA))
    }
    
    fitSum <- summary(model)
    pvalue <- fitSum$coefficients[2, 4]
    wald <- fitSum$coefficients[2, 3]^2
    valueB <- fitSum$coefficients[2, 1]
    SE <- fitSum$coefficients[2, 2]
    OR <- exp(valueB)
    
    ci_left <- NA
    ci_right <- NA
    tryCatch({
      ci <- exp(confint(model))[2, ]
      ci_left <- ci[1]
      ci_right <- ci[2]
    }, error = function(e) {})
    
    return(data.frame(SNP = snp, B = valueB, wald = wald, se = SE, pvalue = pvalue, OR = OR,
                      OR_Left = ci_left, OR_Right = ci_right, Gender_Included = gender_included,
                      CV = cv, pfs12 = num[2], non_pfs12 = num[1]))
  }
  
  stopCluster(cl)
  result <- do.call(rbind, results)
  write.csv(result, out, row.names = FALSE)
}


surv_os_with_age_gender_optimiz <- function(datain, clinin, min_event, number_of_cores, n_sample_cutoff, cv_value, out) {
  species_raw <- fread(datain, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
  species <- as.data.frame(species_raw)
  rownames(species) <- species[[1]]
  species[[1]] <- NULL
  species$site <- row.names(species)
  
  clin <- fread(clinin, header = TRUE)
  clin <- as.data.frame(clin)
  
  nsite <- ncol(species) - 1  # 除去 site 列
  
  cl <- makeCluster(number_of_cores)
  registerDoParallel(cl)
  
  result <- foreach(i = 1:nsite, .combine = rbind, .packages = c("survival", "dplyr")) %dopar% {
    snp <- colnames(species)[i]
    freq <- species[[i]]
    exp <- data.frame(id = rownames(species), freq = freq)
    
    cor <- merge(clin, exp, by = "id")
    cor <- subset(cor, !is.na(freq))
    cor$freq <- as.numeric(cor$freq)
    cor$age_bins <- as.numeric(cor$age_bins)
    cor$gender <- as.factor(cor$gender)
    
    num_levels <- as.numeric(table(cor$gender))
    n_sample <- nrow(cor)
    os_event_num <- table(cor$os_event)
    cv <- sd(cor$freq) / mean(cor$freq)
    
    if (is.na(cv)) {
      return(data.frame(SNP = snp, B = NA, se = NA, pvalue = NA, HR = NA,
                        HR_Left = NA, HR_Right = NA, Gender_Included = NA,
                        CV = NA, os = NA, non_os = NA))
    }
    
    if (n_sample >= n_sample_cutoff && cv >= cv_value && length(os_event_num) == 2 && min(os_event_num) >= min_event) {
      tryCatch({
        if (all(num_levels > 0)) {
          model <- coxph(Surv(os, os_event) ~ freq + age_bins + gender, data = cor, na.action = na.exclude)
          gender_included <- TRUE
        } else {
          model <- coxph(Surv(os, os_event) ~ freq + age_bins, data = cor, na.action = na.exclude)
          gender_included <- FALSE
        }
        a <- summary(model)
        B <- a$coefficients[1, 1]
        se <- a$coefficients[1, 3]
        pvalue <- a$coefficients[1, 5]
        HR <- exp(B)
        
        HR_ci <- tryCatch(exp(confint(model)[1, ]), error = function(e) c(NA, NA))
        
        data.frame(
          SNP = snp, B = B, se = se, pvalue = pvalue, HR = HR,
          HR_Left = HR_ci[1], HR_Right = HR_ci[2], Gender_Included = gender_included,
          CV = cv, os = os_event_num["1"], non_os = os_event_num["0"]
        )
      }, error = function(e) {
        data.frame(SNP = snp, B = NA, se = NA, pvalue = NA, HR = NA,
                   HR_Left = NA, HR_Right = NA, Gender_Included = NA,
                   CV = NA, os = NA, non_os = NA)
      })
    } else {
      data.frame(SNP = snp, B = NA, se = NA, pvalue = NA, HR = NA,
                 HR_Left = NA, HR_Right = NA, Gender_Included = NA,
                 CV = NA, os = NA, non_os = NA)
    }
  }
  
  stopCluster(cl)
  write.csv(result, out, row.names = FALSE)
}


#3.1 Logistic regression function for correlation analysis between KO gene and pfs12
Gene_surv_os_with_age_gender_optimiz <- function(datain, clinin, name, min_event, number_of_cores, n_sample_cutoff, cv_value, out) {
  species <- read.table(datain, header = TRUE,sep = "\t", quote = "", stringsAsFactors = FALSE)
  colnames(species)[-1] <- gsub(name, "", colnames(species)[-1])
  filtered_data <- species %>%
    rowwise() %>%
    filter(length(unique(c_across(2:ncol(species)))) > 2) %>%
    as.data.frame()  
  rownames(filtered_data) <- filtered_data[, 1]
  filtered_data <- filtered_data[, -1]
  
  clin <- read.csv(clinin, header = TRUE)
  filtered_data <- as.data.frame(t(filtered_data))
  filtered_data$id <- row.names(filtered_data)
  cor <- merge(clin, filtered_data, by.x = "id", by.y = "id")
  
  pathway_ID <- species[, 1]
  npathway <- nrow(species)
  
  result <- data.frame(matrix(NA, nrow = 0, ncol = 11))
  colnames(result) <- c("ID", "B", "se", "pvalue", "HR", "HR_Left", "HR_Right", "Gender_Included", "CV", "os", "non_os")
  
  cl <- makeCluster(number_of_cores)
  registerDoParallel(cl)
  
  result_list <- foreach(i = 1:npathway, .combine = rbind, .packages = c("survival")) %dopar% {
    site <- species[i, ]
    pathway <- site[1, 1]
    
    exp <- as.data.frame(t(site[-1]))  # 只排除第一列
    exp$id <- rownames(exp)
    colnames(exp) <- c("freq", "id")
    
    cor <- merge(clin, exp, by = "id")
    cor <- subset(cor, !is.na(freq))
    cor$freq <- as.numeric(cor$freq)
    cor$age_bins <- as.numeric(cor$age_bins)
    cor$gender <- as.factor(cor$gender)
    
    num_levels <- as.numeric(table(cor$gender))
    n_sample <- nrow(cor)
    os_event_num <- table(cor$os_event)
    min_os_event <- min(os_event_num)
    
    gender_included <- NA
    cv <- if (mean(cor$freq) == 0) 0 else sd(cor$freq) / mean(cor$freq)
    
    qt <- quantile(cor$freq, probs = c(0.25, 0.5, 0.75), na.rm = TRUE)
    cor$Qt <- NA
    for (j in 1:nrow(cor)) {
      if (is.na(cor$freq[j])) {
        cor$Qt[j] <- NA
      } else if (cor$freq[j] <= qt[1]) {
        cor$Qt[j] <- 1
      } else if (cor$freq[j] > qt[1] & cor$freq[j] <= qt[2]) {
        cor$Qt[j] <- 2
      } else if (cor$freq[j] > qt[2] & cor$freq[j] <= qt[3]) {
        cor$Qt[j] <- 3
      } else if (cor$freq[j] > qt[3]) {
        cor$Qt[j] <- 4
      }
    }

    if (n_sample >= n_sample_cutoff & cv >= cv_value & length(os_event_num) == 2 & min_os_event >= min_event) {
      if (is.na(num_levels[1]) | is.na(num_levels[2])) {
        model <- coxph(Surv(os, os_event) ~ Qt + age_bins, data = cor, na.action = na.exclude)
        gender_included <- FALSE
      } else if (num_levels[1] > 0 & num_levels[2] > 0) {
        tryCatch({
          model <- coxph(Surv(os, os_event) ~ Qt + age_bins + gender, data = cor, na.action = na.exclude)
          gender_included <- TRUE
        }, error = function(e) {
          return(data.frame(ID = pathway, B = NA, se = NA, pvalue = NA, HR = NA, HR_Left = NA, HR_Right = NA,
                            Gender_Included = NA, CV = NA, os = NA, non_os = NA))
        })
      }
    } else {
      return(data.frame(ID = pathway, B = NA, se = NA, pvalue = NA, HR = NA, HR_Left = NA, HR_Right = NA,
                        Gender_Included = NA, CV = NA, os = NA, non_os = NA))
    }
    
    a <- summary(model)
    B <- a$coefficients[1, 1]
    se <- a$coefficients[1, 3]
    pvalue <- a$coefficients[1, 5]
    HR <- exp(a$coefficients[1, 1])
    HR_left <- exp(confint(model)[1, 1])
    HR_right <- exp(confint(model)[1, 2])
    
    return(data.frame(ID = pathway, B = B, se = se, pvalue = pvalue, HR = HR, HR_Left = HR_left, HR_Right = HR_right,
                      Gender_Included = gender_included, CV = cv, os = os_event_num[2], non_os = os_event_num[1]))
  }
  stopCluster(cl)
  
  write.csv(result_list, out, row.names = FALSE)
  
}

#3.2 Logistic regression function for correlation analysis between SNV and pfs12
surv_os_with_age_gender_optimiz <- function(datain, clinin, min_event, number_of_cores, n_sample_cutoff, cv_value, out) {
  species_raw <- fread(datain, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
  species <- as.data.frame(species_raw)
  rownames(species) <- species[[1]]
  species[[1]] <- NULL
  species$site <- row.names(species)
  
  clin <- fread(clinin, header = TRUE)
  clin <- as.data.frame(clin)
  
  nsite <- ncol(species) - 1  
  
  cl <- makeCluster(number_of_cores)
  registerDoParallel(cl)
  
  result <- foreach(i = 1:nsite, .combine = rbind, .packages = c("survival", "dplyr")) %dopar% {
    snp <- colnames(species)[i]
    freq <- species[[i]]
    exp <- data.frame(id = rownames(species), freq = freq)
    
    cor <- merge(clin, exp, by = "id")
    cor <- subset(cor, !is.na(freq))
    cor$freq <- as.numeric(cor$freq)
    cor$age_bins <- as.numeric(cor$age_bins)
    cor$gender <- as.factor(cor$gender)
    
    num_levels <- as.numeric(table(cor$gender))
    n_sample <- nrow(cor)
    os_event_num <- table(cor$os_event)
    cv <- sd(cor$freq) / mean(cor$freq)
    
    if (is.na(cv)) {
      return(data.frame(SNP = snp, B = NA, se = NA, pvalue = NA, HR = NA,
                        HR_Left = NA, HR_Right = NA, Gender_Included = NA,
                        CV = NA, os = NA, non_os = NA))
    }
    
    if (n_sample >= n_sample_cutoff && cv >= cv_value && length(os_event_num) == 2 && min(os_event_num) >= min_event) {
      tryCatch({
        if (all(num_levels > 0)) {
          model <- coxph(Surv(os, os_event) ~ freq + age_bins + gender, data = cor, na.action = na.exclude)
          gender_included <- TRUE
        } else {
          model <- coxph(Surv(os, os_event) ~ freq + age_bins, data = cor, na.action = na.exclude)
          gender_included <- FALSE
        }
        a <- summary(model)
        B <- a$coefficients[1, 1]
        se <- a$coefficients[1, 3]
        pvalue <- a$coefficients[1, 5]
        HR <- exp(B)
        
        HR_ci <- tryCatch(exp(confint(model)[1, ]), error = function(e) c(NA, NA))
        
        data.frame(
          SNP = snp, B = B, se = se, pvalue = pvalue, HR = HR,
          HR_Left = HR_ci[1], HR_Right = HR_ci[2], Gender_Included = gender_included,
          CV = cv, os = os_event_num["1"], non_os = os_event_num["0"]
        )
      }, error = function(e) {
        data.frame(SNP = snp, B = NA, se = NA, pvalue = NA, HR = NA,
                   HR_Left = NA, HR_Right = NA, Gender_Included = NA,
                   CV = NA, os = NA, non_os = NA)
      })
    } else {
      data.frame(SNP = snp, B = NA, se = NA, pvalue = NA, HR = NA,
                 HR_Left = NA, HR_Right = NA, Gender_Included = NA,
                 CV = NA, os = NA, non_os = NA)
    }
  }
  
  stopCluster(cl)
  write.csv(result, out, row.names = FALSE)
}


#4.Meta-analysis function
my_batch_meta_p <- function(datain, effect_col, se_col, dataout) {
  data <- datain
  nc <- ncol(data)
  nr <- nrow(data)
  
  effect_meta <- rep(NA, nr)
  pvalue_meta <- rep(NA, nr)
  cilb <- rep(NA, nr)
  ciub <- rep(NA, nr)
  I2 <- rep(NA, nr)
  het_p <- rep(NA, nr)
  
  for (i in 1:nr) {
    site_effect <- unlist(data[i, effect_col])
    site_se <- unlist(data[i, se_col])
    
    # Remove NA and infinite values
    valid <- !is.na(site_effect) & !is.na(site_se) & site_effect != 0 & site_effect != Inf & site_se != 0 & site_se != Inf
    site_effect <- site_effect[valid]
    site_se <- site_se[valid]
    
    # Only proceed if there are at least two sets of effect and se values
    if (length(site_effect) > 1 && length(site_se) > 1) {
      res <- rma(measure = "GEN", yi = site_effect, sei = site_se, method = "EE", control = list(maxiter = 10000))
      effect_meta[i] <- res$b
      pvalue_meta[i] <- res$pval
      cilb[i] <- res$ci.lb
      ciub[i] <- res$ci.ub
      I2[i] <- res$I2
      het_p[i] <- res$QEp
    } else if (length(site_effect) == 1 && length(site_se) == 1) {
      p_value <- 2*pnorm (abs (site_effect/site_se),lower.tail=FALSE)
      
      effect_meta[i] <- site_effect
      pvalue_meta[i] <- p_value
    }
  }
  
  re <- cbind(data, effect_meta = effect_meta, pvalue_meta = pvalue_meta, cilb = cilb, ciub = ciub, I2 = I2, het_p = het_p)
  
  write.csv(re, dataout, row.names = FALSE)
  
}


