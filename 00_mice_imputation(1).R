################################################################################
# MESA vBMD and Brain Outcomes Study
# Script 00: Multiple Imputation with MICE
#
# Purpose: Multiple imputation for missing covariates using MICE with:
#   - Pre-imputation missingness assessment
#   - PMM for continuous, polyreg for ordinal, logreg for binary variables
#   - Convergence diagnostics and distribution comparison
#   - Sanity checks with statistical tests
#
# Input:  datasets/*.csv
# Output: outputs/mice/imputed_dataset_m1-m10.csv, diagnostics
#
# Dependencies: tidyverse, mice, VIM, openxlsx
################################################################################

library(tidyverse)
library(mice)
library(VIM)
library(openxlsx)

# ── Configuration ──────────────────────────────────────────────────────────────
# Set DATA_DIR to the folder containing the dataset CSV files.
# All paths are relative to the project root (where this script lives).
DATA_DIR <- "datasets"

dir.create("outputs/mice", showWarnings = FALSE, recursive = TRUE)

cat("MICE MULTIPLE IMPUTATION\n")

################################################################################
# STEP 1: LOAD AND MERGE ALL DATASETS
################################################################################


baseline <- read_csv(file.path(DATA_DIR, "dataset1_baseline_clinical.csv"),
                     show_col_types = FALSE)
cognitive <- read_csv(file.path(DATA_DIR, "dataset2_cognitive_outcomes.csv"),
                      show_col_types = FALSE)
roi      <- read_csv(file.path(DATA_DIR, "dataset3_brain_roi_volumes.csv"),
                     show_col_types = FALSE)
fa       <- read_csv(file.path(DATA_DIR, "dataset4_brain_fa.csv"),
                     show_col_types = FALSE)
wmh      <- read_csv(file.path(DATA_DIR, "dataset5_brain_wmh.csv"),
                     show_col_types = FALSE)
bmd      <- read_csv(file.path(DATA_DIR, "dataset7_bmd.csv"),
                     show_col_types = FALSE)

cat(sprintf("  Baseline: %d | Cognitive: %d | ROI: %d | FA: %d | WMH: %d | BMD: %d\n",
            nrow(baseline), nrow(cognitive), nrow(roi), nrow(fa), nrow(wmh), nrow(bmd)))

# Merge all datasets by participant ID
master <- baseline %>%
  left_join(cognitive, by = "idno") %>%
  left_join(bmd, by = "idno") %>%
  left_join(roi %>% select(idno, starts_with("e6_"), starts_with("e7_")),
            by = "idno") %>%
  left_join(fa %>% select(idno, starts_with("e6_fa"), starts_with("e7_fa"),
                          -any_of(c("brainmri_tt6c", "bmri_tt7c"))),
            by = "idno") %>%
  left_join(wmh %>% select(idno, starts_with("e6_wmh"), starts_with("e7_wmh"),
                           -any_of(c("brainmri_tt6c", "bmri_tt7c"))),
            by = "idno")

# If age6c was sourced from an external file, merge it here.
# The variable age6c must exist in the baseline or be merged separately.
# Adjust this block if age6c comes from a different source in your setup.
if (!"age6c" %in% names(master) && "age6c.x" %in% names(master)) {
  master$age6c <- master$age6c.x
}

cat(sprintf("Merged dataset: %d participants, %d variables\n",
            nrow(master), ncol(master)))

################################################################################
# STEP 2: APPLY INCLUSION/EXCLUSION CRITERIA
################################################################################

cat("Applying inclusion/EXCLUSION CRITERIA\n")

n_total <- nrow(master)

# Inclusion: Attended Exam 6
master <- master %>% filter(exam_6 == 1)
cat(sprintf("After exam_6 == 1: %d (excluded %d)\n",
            nrow(master), n_total - nrow(master)))

# Inclusion: Has vBMD data
n_before <- nrow(master)
master <- master %>% filter(!is.na(e6_mean_v_bmd))
cat(sprintf("After has vBMD: %d (excluded %d)\n",
            nrow(master), n_before - nrow(master)))

# Exclusion: Prior dementia
n_before <- nrow(master)
master <- master %>% filter(dementia_before_e16dyc == 0 | is.na(dementia_before_e16dyc))
cat(sprintf("Excluded prior dementia: %d\n", n_before - nrow(master)))

# Exclusion: Prior stroke
n_before <- nrow(master)
master <- master %>% filter(stroke_before_e16dyc == 0 | is.na(stroke_before_e16dyc))
cat(sprintf("Excluded prior stroke: %d\n", n_before - nrow(master)))

n_final <- nrow(master)
cat(sprintf("\nFINAL SAMPLE FOR IMPUTATION: %d\n", n_final))

################################################################################
# STEP 3: DEFINE VARIABLES TO IMPUTE
################################################################################


# Variables to impute (continuous, categorical, binary)
vars_to_impute <- c(
  # Continuous
  "age6c", "bmi6c", "pkyrs6c", "egfr6c", "exercm6c",
  "chol6", "ldl6", "hdl6", "trig6",
  # Categorical/Ordinal
  "educ1_3lev", "site6c", "race1c", "dm_3lev",
  # Binary
  "apoe_carrier", "gender1", "curalc6", "any_antidepressant_e6",
  "any_antiresorptive_e6", "alzh6c", "benzod6c", "htnmed6c",
  "ostrd6c", "hrmrep6_corrected"
)

# Handle age6c naming variants
if (!"age6c" %in% names(master) && "age6c.x" %in% names(master)) {
  vars_to_impute[vars_to_impute == "age6c"] <- "age6c.x"
}

vars_present <- vars_to_impute[vars_to_impute %in% names(master)]
vars_missing_from_data <- setdiff(vars_to_impute, vars_present)

if (length(vars_missing_from_data) > 0) {
  cat("Variables not found in data (skipped):\n")
  cat(paste("  -", vars_missing_from_data, collapse = "\n"), "\n")
}

# Missingness summary
missingness_table <- data.frame(
  Variable = names(master),
  N_Missing = sapply(master, function(x) sum(is.na(x))),
  Pct_Missing = sapply(master, function(x) 100 * sum(is.na(x)) / length(x)),
  To_Impute = names(master) %in% vars_to_impute,
  stringsAsFactors = FALSE
) %>% arrange(desc(Pct_Missing))

write.xlsx(missingness_table, "outputs/mice/missingness_summary.xlsx", overwrite = TRUE)

# Select data for imputation
data_to_impute <- master %>% select(idno, all_of(vars_present))

# Missingness pattern plots
pdf("outputs/mice/missing_data_pattern.pdf", width = 12, height = 10)
md.pattern(data_to_impute, rotate.names = TRUE)
dev.off()

pdf("outputs/mice/missing_data_aggregation.pdf", width = 12, height = 8)
aggr(data_to_impute, col = c('navyblue', 'red'),
     numbers = TRUE, sortVars = TRUE,
     labels = names(data_to_impute), cex.axis = 0.7,
     gap = 3, ylab = c("Missing data pattern", "Pattern"))
dev.off()

################################################################################
# STEP 4: PREPARE DATA FOR IMPUTATION
################################################################################


# Convert categorical variables to factors
if ("educ1_3lev" %in% names(data_to_impute)) {
  data_to_impute$educ1_3lev <- factor(data_to_impute$educ1_3lev,
                                      levels = c(1, 2, 3),
                                      labels = c("<HS", "HS", ">HS"))
}

if ("site6c" %in% names(data_to_impute)) {
  data_to_impute$site6c <- factor(data_to_impute$site6c)
}

if ("race1c" %in% names(data_to_impute)) {
  data_to_impute$race1c <- factor(data_to_impute$race1c,
                                  levels = c(1, 2, 3, 4),
                                  labels = c("White", "Chinese", "Black", "Hispanic"))
}

if ("dm_3lev" %in% names(data_to_impute)) {
  data_to_impute$dm_3lev <- factor(data_to_impute$dm_3lev,
                                   levels = c(0, 1, 2),
                                   labels = c("No", "Prediabetes", "Diabetes"))
}

# Binary variables as factors
binary_vars <- c("apoe_carrier", "gender1", "curalc6", "any_antidepressant_e6",
                 "any_antiresorptive_e6", "alzh6c", "benzod6c", "htnmed6c",
                 "hrmrep6_corrected", "ostrd6c")

for (var in binary_vars) {
  if (var %in% names(data_to_impute)) {
    data_to_impute[[var]] <- factor(data_to_impute[[var]], levels = c(0, 1))
  }
}

################################################################################
# STEP 5: SET UP MICE METHODS
################################################################################


methods <- make.method(data_to_impute)
methods[] <- ""

# Continuous: Predictive Mean Matching
continuous_vars <- c("age6c", "age6c.x", "bmi6c", "pkyrs6c", "egfr6c",
                     "exercm6c", "chol6", "ldl6", "hdl6", "trig6")
for (var in continuous_vars) {
  if (var %in% names(data_to_impute)) methods[var] <- "pmm"
}

# Categorical: Polytomous regression
categorical_vars <- c("educ1_3lev", "site6c", "race1c", "dm_3lev")
for (var in categorical_vars) {
  if (var %in% names(data_to_impute)) methods[var] <- "polyreg"
}

# Binary: Logistic regression
for (var in binary_vars) {
  if (var %in% names(data_to_impute)) methods[var] <- "logreg"
}

methods["idno"] <- ""

cat("Methods assigned:\n")
print(data.frame(Variable = names(methods)[methods != ""],
                 Method = methods[methods != ""],
                 stringsAsFactors = FALSE))

################################################################################
# STEP 6: PREDICTOR MATRIX
################################################################################


pred_matrix <- quickpred(data_to_impute,
                         mincor = 0.1,
                         minpuc = 0.25,
                         exclude = "idno")

pred_matrix["idno", ] <- 0
pred_matrix[, "idno"] <- 0
diag(pred_matrix) <- 0

cat(sprintf("  Average predictors per variable: %.1f\n", mean(rowSums(pred_matrix))))

################################################################################
# STEP 7: RUN MICE
################################################################################


set.seed(12345)

imp <- mice(data_to_impute,
            m = 10,
            maxit = 20,
            method = methods,
            predictorMatrix = pred_matrix,
            printFlag = TRUE,
            seed = 12345)

saveRDS(imp, "outputs/mice/mice_object.rds")
cat("Saved: mice_object.rds\n")

################################################################################
# STEP 8: CONVERGENCE DIAGNOSTICS
################################################################################


pdf("outputs/mice/convergence_plots.pdf", width = 14, height = 10)
plot(imp, layout = c(4, 4))
dev.off()

################################################################################
# STEP 9: DISTRIBUTION COMPARISON
################################################################################


imputed_vars <- names(methods)[methods != ""]
imputed_vars <- imputed_vars[sapply(imputed_vars, function(v) {
  sum(is.na(data_to_impute[[v]])) > 0
})]

if (length(imputed_vars) > 0) {
  pdf("outputs/mice/distribution_comparison.pdf", width = 14, height = 10)
  tryCatch({
    p <- densityplot(imp, as.formula(paste("~", paste(imputed_vars, collapse = "+"))))
    print(p)
  }, error = function(e) {
    for (var in imputed_vars) {
      if (is.numeric(data_to_impute[[var]])) {
        tryCatch({ print(densityplot(imp, as.formula(paste0("~", var)))) },
                 error = function(e2) {})
      }
    }
  })
  dev.off()

  pdf("outputs/mice/stripplots.pdf", width = 14, height = 10)
  tryCatch({
    p <- stripplot(imp, as.formula(paste("~", paste(imputed_vars, collapse = "+"))))
    print(p)
  }, error = function(e) {
    for (var in imputed_vars) {
      tryCatch({ print(stripplot(imp, as.formula(paste0("~", var)))) },
               error = function(e2) {})
    }
  })
  dev.off()
}

################################################################################
# STEP 10: SAVE PREDICTOR MATRIX
################################################################################

wb_pred <- createWorkbook()
addWorksheet(wb_pred, "Predictor_Matrix")
writeData(wb_pred, "Predictor_Matrix", as.data.frame(imp$predictorMatrix), rowNames = TRUE)
saveWorkbook(wb_pred, "outputs/mice/predictor_matrix.xlsx", overwrite = TRUE)

################################################################################
# STEP 11: SANITY CHECKS
################################################################################


sanity_check <- data.frame(
  Variable = character(), Type = character(),
  N_Observed = integer(), N_Missing = integer(), Pct_Missing = numeric(),
  Mean_Observed = numeric(), SD_Observed = numeric(),
  Mean_Imputed_Pooled = numeric(), SD_Imputed_Pooled = numeric(),
  Standardized_Diff = numeric(),
  Test_Statistic = numeric(), Test_P = numeric(),
  Test_Method = character(), Flag = character(),
  stringsAsFactors = FALSE
)

# Check continuous variables
continuous_to_check <- continuous_vars[continuous_vars %in% names(data_to_impute)]

for (var in continuous_to_check) {
  obs_vals <- data_to_impute[[var]][!is.na(data_to_impute[[var]])]
  n_miss <- sum(is.na(data_to_impute[[var]]))
  if (n_miss == 0) next

  mean_obs <- mean(obs_vals, na.rm = TRUE)
  sd_obs <- sd(obs_vals, na.rm = TRUE)

  all_imputed <- unlist(lapply(1:10, function(m) {
    complete(imp, m)[[var]][is.na(data_to_impute[[var]])]
  }))

  std_diff <- (mean(all_imputed) - mean_obs) / sd_obs
  ks_result <- ks.test(obs_vals, all_imputed)

  flag <- "OK"
  if (abs(std_diff) > 0.1) flag <- "CHECK - means differ"
  if (ks_result$p.value < 0.01) {
    flag <- ifelse(flag == "OK", "CHECK - distributions differ",
                   paste(flag, "| distributions differ"))
  }
  # Check for extreme extrapolation
  if (min(all_imputed, na.rm = TRUE) < min(obs_vals, na.rm = TRUE) * 0.5 |
      max(all_imputed, na.rm = TRUE) > max(obs_vals, na.rm = TRUE) * 1.5) {
    flag <- ifelse(flag == "OK", "CHECK - possible extrapolation",
                   paste(flag, "| extrapolation"))
  }

  sanity_check <- rbind(sanity_check, data.frame(
    Variable = var, Type = "Continuous",
    N_Observed = length(obs_vals), N_Missing = n_miss,
    Pct_Missing = 100 * n_miss / (length(obs_vals) + n_miss),
    Mean_Observed = mean_obs, SD_Observed = sd_obs,
    Mean_Imputed_Pooled = mean(all_imputed),
    SD_Imputed_Pooled = sd(all_imputed),
    Standardized_Diff = std_diff,
    Test_Statistic = ks_result$statistic,
    Test_P = ks_result$p.value,
    Test_Method = "KS test", Flag = flag,
    stringsAsFactors = FALSE
  ))
}

# Check categorical/binary variables
categorical_to_check <- c(categorical_vars, binary_vars)
categorical_to_check <- categorical_to_check[categorical_to_check %in% names(data_to_impute)]

for (var in categorical_to_check) {
  n_miss <- sum(is.na(data_to_impute[[var]]))
  if (n_miss == 0) next

  obs_vals <- data_to_impute[[var]][!is.na(data_to_impute[[var]])]
  all_imputed <- unlist(lapply(1:10, function(m) {
    complete(imp, m)[[var]][is.na(data_to_impute[[var]])]
  }))

  cont_table <- table(c(obs_vals, all_imputed),
                       c(rep("Observed", length(obs_vals)),
                         rep("Imputed", length(all_imputed))))

  test_result <- tryCatch(
    fisher.test(cont_table, simulate.p.value = TRUE, B = 10000),
    error = function(e) tryCatch(chisq.test(cont_table),
                                  error = function(e2) list(statistic = NA, p.value = NA, method = "failed"))
  )

  flag <- ifelse(is.na(test_result$p.value) || test_result$p.value < 0.05,
                 "CHECK - distributions differ", "OK")

  sanity_check <- rbind(sanity_check, data.frame(
    Variable = var,
    Type = ifelse(var %in% binary_vars, "Binary", "Categorical"),
    N_Observed = length(obs_vals), N_Missing = n_miss,
    Pct_Missing = 100 * n_miss / (length(obs_vals) + n_miss),
    Mean_Observed = NA, SD_Observed = NA,
    Mean_Imputed_Pooled = NA, SD_Imputed_Pooled = NA,
    Standardized_Diff = NA,
    Test_Statistic = ifelse(is.null(test_result$statistic), NA, as.numeric(test_result$statistic)),
    Test_P = test_result$p.value,
    Test_Method = ifelse(grepl("Fisher", test_result$method, ignore.case = TRUE),
                         "Fisher's exact", "Chi-square"),
    Flag = flag,
    stringsAsFactors = FALSE
  ))
}

n_flagged <- sum(sanity_check$Flag != "OK", na.rm = TRUE)
cat(sprintf("Variables flagged: %d / %d\n", n_flagged, nrow(sanity_check)))
write.xlsx(sanity_check, "outputs/mice/sanity_check_table.xlsx", overwrite = TRUE)

################################################################################
# STEP 12: OBSERVED vs IMPUTED BOXPLOTS
################################################################################

continuous_imputed <- intersect(continuous_to_check,
                                names(methods)[methods != ""][sapply(
                                  names(methods)[methods != ""],
                                  function(v) sum(is.na(data_to_impute[[v]])) > 0
                                )])

if (length(continuous_imputed) > 0) {
  pdf("outputs/mice/observed_vs_imputed_boxplots.pdf", width = 14, height = 10)
  n_cols <- min(4, length(continuous_imputed))
  par(mfrow = c(ceiling(length(continuous_imputed) / n_cols), n_cols))
  for (var in continuous_imputed) {
    obs_vals <- data_to_impute[[var]][!is.na(data_to_impute[[var]])]
    imp_vals <- unlist(lapply(1:10, function(m) {
      complete(imp, m)[[var]][is.na(data_to_impute[[var]])]
    }))
    boxplot(list(Observed = obs_vals, Imputed = imp_vals),
            main = var, col = c("lightblue", "lightcoral"), ylab = "Value")
  }
  dev.off()
}

################################################################################
# STEP 13: SAVE COMPLETED DATASETS
################################################################################


for (m in 1:10) {
  completed_covariates <- complete(imp, m)
  full_imputed <- master %>%
    select(-any_of(names(completed_covariates)[-1])) %>%
    left_join(completed_covariates, by = "idno")
  write_csv(full_imputed, sprintf("outputs/mice/imputed_dataset_m%d.csv", m))
  cat(sprintf("  Saved: imputed_dataset_m%d.csv (N=%d, %d vars)\n",
              m, nrow(full_imputed), ncol(full_imputed)))
}

################################################################################
# SUMMARY
################################################################################

cat(sprintf("  Sample: %d | Variables imputed: %d | m=10, maxit=20\n",
            n_final, sum(methods != "")))
cat("  Next: Run Script 01 (data preparation)\n\n")
