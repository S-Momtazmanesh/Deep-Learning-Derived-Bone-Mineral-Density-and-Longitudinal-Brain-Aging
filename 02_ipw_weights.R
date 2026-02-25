################################################################################
# MESA vBMD and Brain Outcomes Study
# Script 02: Inverse Probability Weighting (IPW) for All Outcomes
#
# Purpose:
#   - Calculate IPW weights to address selection bias from loss to follow-up
#   - Separate weights for 6 cognitive + 2 imaging outcomes (8 total)
#   - Pool weights across 10 imputed datasets
#
# IPW Predictors: age6c, gender1, race1c, site6c, total_educ_yrs,
#                 exercm6c (winsorized), htn6c
#
# Input:  outputs/mice/imputed_dataset_m1-m10.csv, datasets/*.csv
# Output: outputs/mice/imputed_dataset_m*_with_ipw.csv,
#         outputs/ipw_weights/ipw_diagnostics_comprehensive.xlsx
#
# Dependencies: tidyverse, openxlsx, pROC
################################################################################

library(tidyverse)
library(openxlsx)
library(pROC)

# ── Configuration ──────────────────────────────────────────────────────────────
DATA_DIR <- "datasets"

dir.create("outputs/ipw_weights", showWarnings = FALSE, recursive = TRUE)

cat("IPW CALCULATION - 8 OUTCOMES\n")

################################################################################
# STEP 1: LOAD IMPUTED DATASETS
################################################################################

cat("STEP 1: Loading imputed datasets...\n")

imputed_list <- list()
for (m in 1:10) {
  file_path <- sprintf("outputs/mice/imputed_dataset_m%d.csv", m)
  if (!file.exists(file_path)) stop(sprintf("ERROR: %s not found!\n", file_path))
  imputed_list[[m]] <- read_csv(file_path, show_col_types = FALSE)
}

cat(sprintf("  Loaded 10 datasets (N=%d each)\n\n", nrow(imputed_list[[1]])))

################################################################################
# STEP 1B: FIX AGE VARIABLE
################################################################################

cat("STEP 1B: Checking age variable...\n")

test_data <- imputed_list[[1]]
if (!"age6c" %in% names(test_data)) {
  if ("age6c.x" %in% names(test_data)) {
    for (m in 1:10) imputed_list[[m]]$age6c <- imputed_list[[m]]$age6c.x
    cat("  Fixed: age6c.x -> age6c\n")
  } else if ("age6c.y" %in% names(test_data)) {
    for (m in 1:10) imputed_list[[m]]$age6c <- imputed_list[[m]]$age6c.y
    cat("  Fixed: age6c.y -> age6c\n")
  } else {
    baseline_source <- read_csv(file.path(DATA_DIR, "dataset1_baseline_clinical.csv"),
                                show_col_types = FALSE)
    age_col <- intersect(c("age6c", "age1c"), names(baseline_source))[1]
    if (!is.na(age_col)) {
      age_data <- baseline_source %>% select(idno, age6c = all_of(age_col))
      for (m in 1:10) imputed_list[[m]] <- imputed_list[[m]] %>% left_join(age_data, by = "idno")
      cat(sprintf("  Merged age6c from baseline (%s)\n", age_col))
    } else {
      stop("ERROR: No age variable found!")
    }
  }
} else {
  cat("  age6c already exists.\n")
}

################################################################################
# STEP 2: LOAD OUTCOME DATA
################################################################################

cat("\nSTEP 2: Loading outcome datasets...\n")

cog_data <- read_csv(file.path(DATA_DIR, "dataset2_cognitive_outcomes.csv"),
                     show_col_types = FALSE)
wmh_data <- read_csv(file.path(DATA_DIR, "dataset5_brain_wmh.csv"),
                     show_col_types = FALSE)
fa_data  <- read_csv(file.path(DATA_DIR, "combined_outcomes_wide.csv"),
                     show_col_types = FALSE)

################################################################################
# STEP 3: DEFINE OUTCOMES
################################################################################

cat("STEP 3: Defining outcomes...\n")

all_outcomes <- list(
  gcc     = list(type = "cognitive", e6_var = "ex6_GCC",    e7_var = "ex7_GCC",     data_source = cog_data),
  casi    = list(type = "cognitive", e6_var = "casisum6c",  e7_var = "casisum7c",   data_source = cog_data),
  dsymscr = list(type = "cognitive", e6_var = "dsymscr6",   e7_var = "dsymscr7",    data_source = cog_data),
  dgtbck  = list(type = "cognitive", e6_var = "dgtbck6c",   e7_var = "dgtbckmb7c",  data_source = cog_data),
  dgtfor  = list(type = "cognitive", e6_var = "dgtfor6c",   e7_var = "dgtformb7c",  data_source = cog_data),
  wmh_wm  = list(type = "imaging",   e6_var = "e6_wmh_wm",  e7_var = "e7_wmh_wm",   data_source = wmh_data),
  fa_wm   = list(type = "imaging",   e6_var = "e6_fa_wm",   e7_var = "e7_fa_wm",    data_source = fa_data)
)

################################################################################
# STEP 4: MERGE OUTCOME DATA & CREATE FOLLOW-UP INDICATORS
################################################################################

cat("STEP 4: Merging outcome data...\n")

for (m in 1:10) {
  # Cognitive
  cog_vars <- intersect(c("idno", "ex6_GCC", "ex7_GCC", "casisum6c", "casisum7c",
                           "dsymscr6", "dsymscr7",
                           "dgtbck6c", "dgtbckmb7c", "dgtfor6c", "dgtformb7c"),
                         names(cog_data))
  imputed_list[[m]] <- imputed_list[[m]] %>%
    left_join(cog_data %>% select(all_of(cog_vars)), by = "idno", suffix = c("", "_cog"))

  # WMH
  wmh_vars <- intersect(c("idno", "e6_wmh_wm", "e7_wmh_wm"), names(wmh_data))
  imputed_list[[m]] <- imputed_list[[m]] %>%
    left_join(wmh_data %>% select(all_of(wmh_vars)), by = "idno", suffix = c("", "_wmh"))

  # FA
  fa_vars <- intersect(c("idno", "e6_fa_wm", "e7_fa_wm"), names(fa_data))
  imputed_list[[m]] <- imputed_list[[m]] %>%
    left_join(fa_data %>% select(all_of(fa_vars)), by = "idno", suffix = c("", "_fa"))
}

# Create follow-up indicators
for (m in 1:10) {
  for (outcome_name in names(all_outcomes)) {
    info <- all_outcomes[[outcome_name]]
    if (info$e6_var %in% names(imputed_list[[m]]) && info$e7_var %in% names(imputed_list[[m]])) {
      imputed_list[[m]][[paste0("has_e7_", outcome_name)]] <-
        !is.na(imputed_list[[m]][[info$e6_var]]) & !is.na(imputed_list[[m]][[info$e7_var]])
    }
  }
}

################################################################################
# STEP 5: PREPARE IPW PREDICTOR VARIABLES
################################################################################

cat("STEP 5: Preparing IPW predictors...\n")

for (m in 1:10) {
  exerc_99th <- quantile(imputed_list[[m]]$exercm6c, 0.99, na.rm = TRUE)
  imputed_list[[m]] <- imputed_list[[m]] %>%
    mutate(
      exercm6c_wins = pmin(exercm6c, exerc_99th, na.rm = TRUE),
      gender1_f = factor(gender1),
      race1c_f  = factor(race1c),
      site6c_f  = factor(site6c),
      htn6c_f   = factor(htn6c)
    )
}

################################################################################
# STEP 6: CALCULATE IPW WEIGHTS
################################################################################

cat("STEP 6: Calculating IPW weights...\n\n")

calculate_ipw_single <- function(data, outcome_name, outcome_info) {
  followup_var <- paste0("has_e7_", outcome_name)

  data_eligible <- data %>%
    filter(!is.na(age6c), !is.na(gender1_f), !is.na(race1c_f),
           !is.na(site6c_f), !is.na(total_educ_yrs),
           !is.na(exercm6c_wins), !is.na(htn6c_f)) %>%
    filter(!is.na(.data[[outcome_info$e6_var]]))

  n_eligible <- nrow(data_eligible)
  n_followed <- sum(data_eligible[[followup_var]], na.rm = TRUE)
  if (n_eligible == 0 || n_followed == 0) {
    return(list(data = data.frame(), n_eligible = 0, n_followed = 0,
                c_statistic = NA, ess = NA, ess_pct = NA,
                weight_mean = NA, weight_median = NA, weight_min = NA, weight_max = NA))
  }

  ipw_model <- glm(
    as.formula(paste(followup_var,
                     "~ age6c + gender1_f + race1c_f + site6c_f + total_educ_yrs + exercm6c_wins + htn6c_f")),
    data = data_eligible, family = binomial(link = "logit")
  )

  pred_prob <- predict(ipw_model, type = "response")
  data_eligible <- data_eligible %>%
    mutate(pred_prob_followup = pred_prob,
           ipw_weight = ifelse(.data[[followup_var]], 1 / pred_prob, NA))

  # Truncate weights at 99th percentile to limit influence of extreme values
  w99 <- quantile(data_eligible$ipw_weight, 0.99, na.rm = TRUE)
  data_eligible$ipw_weight <- pmin(data_eligible$ipw_weight, w99)

  c_stat <- as.numeric(auc(roc(data_eligible[[followup_var]], pred_prob, quiet = TRUE)))
  followed <- data_eligible %>% filter(.data[[followup_var]])
  ess     <- (sum(followed$ipw_weight, na.rm = TRUE))^2 / sum(followed$ipw_weight^2, na.rm = TRUE)
  ess_pct <- 100 * ess / n_followed

  list(data = data_eligible, n_eligible = n_eligible, n_followed = n_followed,
       c_statistic = c_stat, ess = ess, ess_pct = ess_pct,
       weight_mean = mean(followed$ipw_weight, na.rm = TRUE),
       weight_median = median(followed$ipw_weight, na.rm = TRUE),
       weight_min = min(followed$ipw_weight, na.rm = TRUE),
       weight_max = max(followed$ipw_weight, na.rm = TRUE))
}

ipw_results <- list()

for (i in seq_along(all_outcomes)) {
  outcome_name <- names(all_outcomes)[i]
  outcome_info <- all_outcomes[[outcome_name]]

  cat(sprintf("  [%d/%d] %-12s ", i, length(all_outcomes), outcome_name))

  results_by_imputation <- list()
  for (m in 1:10) {
    results_by_imputation[[m]] <- calculate_ipw_single(imputed_list[[m]], outcome_name, outcome_info)
  }

  pooled_c <- mean(sapply(results_by_imputation, function(x) x$c_statistic), na.rm = TRUE)
  pooled_ess <- mean(sapply(results_by_imputation, function(x) x$ess_pct), na.rm = TRUE)
  pooled_n_elig <- round(mean(sapply(results_by_imputation, function(x) x$n_eligible)))
  pooled_n_foll <- round(mean(sapply(results_by_imputation, function(x) x$n_followed)))

  cat(sprintf("N=%d -> %d  C=%.3f  ESS=%.0f%%\n", pooled_n_elig, pooled_n_foll, pooled_c, pooled_ess))

  ipw_results[[outcome_name]] <- list(
    outcome = outcome_name, type = outcome_info$type,
    n_eligible = pooled_n_elig, n_followed = pooled_n_foll,
    c_statistic = pooled_c, ess_pct = pooled_ess,
    weight_mean   = mean(sapply(results_by_imputation, function(x) x$weight_mean), na.rm = TRUE),
    weight_median = mean(sapply(results_by_imputation, function(x) x$weight_median), na.rm = TRUE),
    weight_min    = mean(sapply(results_by_imputation, function(x) x$weight_min), na.rm = TRUE),
    weight_max    = mean(sapply(results_by_imputation, function(x) x$weight_max), na.rm = TRUE),
    results_by_imputation = results_by_imputation
  )
}

################################################################################
# STEP 7: MERGE WEIGHTS TO DATASETS
################################################################################

cat("\nSTEP 7: Merging weights to datasets...\n")

for (outcome_name in names(ipw_results)) {
  ipw_result <- ipw_results[[outcome_name]]
  for (m in 1:10) {
    weights_df <- ipw_result$results_by_imputation[[m]]$data %>%
      select(idno, ipw_weight) %>%
      rename(!!paste0("ipw_", outcome_name) := ipw_weight)
    imputed_list[[m]] <- imputed_list[[m]] %>% left_join(weights_df, by = "idno")
  }
}

for (m in 1:10) {
  write_csv(imputed_list[[m]],
            sprintf("outputs/mice/imputed_dataset_m%d_with_ipw.csv", m))
}

cat("  Saved: imputed_dataset_m*_with_ipw.csv (10 files)\n")

################################################################################
# STEP 8: DIAGNOSTICS
################################################################################

cat("\nSTEP 8: Creating diagnostics...\n")

summary_df <- data.frame(
  Outcome       = names(ipw_results),
  Type          = sapply(ipw_results, function(x) x$type),
  N_Eligible    = sapply(ipw_results, function(x) x$n_eligible),
  N_Followed    = sapply(ipw_results, function(x) x$n_followed),
  Followup_Rate = sprintf("%.1f%%", 100 * sapply(ipw_results, function(x) x$n_followed / x$n_eligible)),
  C_Statistic   = sapply(ipw_results, function(x) round(x$c_statistic, 3)),
  ESS_Pct       = sapply(ipw_results, function(x) round(x$ess_pct, 1)),
  Weight_Mean   = sapply(ipw_results, function(x) round(x$weight_mean, 3)),
  Weight_Median = sapply(ipw_results, function(x) round(x$weight_median, 3)),
  Weight_Min    = sapply(ipw_results, function(x) round(x$weight_min, 3)),
  Weight_Max    = sapply(ipw_results, function(x) round(x$weight_max, 3))
)

print(summary_df)

wb <- createWorkbook()
addWorksheet(wb, "IPW_Summary")
writeData(wb, "IPW_Summary", summary_df)
hs <- createStyle(fontSize = 11, fontColour = "#FFFFFF", halign = "center",
                  fgFill = "#4F81BD", textDecoration = "bold")
addStyle(wb, "IPW_Summary", hs, rows = 1, cols = 1:ncol(summary_df), gridExpand = TRUE)
freezePane(wb, "IPW_Summary", firstRow = TRUE)
setColWidths(wb, "IPW_Summary", cols = 1:ncol(summary_df), widths = "auto")
saveWorkbook(wb, "outputs/ipw_weights/ipw_diagnostics_comprehensive.xlsx", overwrite = TRUE)

cat("IPW CALCULATION COMPLETE\n")
cat("Next: Run Script 03 (unified analysis)\n\n")
