################################################################################
# MESA vBMD and Brain Outcomes - UNIFIED ANALYSIS SCRIPT
#
# Handles all three outcome domains:
#   1. COGNITIVE: GCC, CASI, DSYMSCR, Digit Span (forward, backward)
#   2. WMH: White matter hyperintensities (log-transformed)
#   3. FA: Fractional anisotropy (z-scored)
#
# Features:
#   - VIF (Variance Inflation Factor) for multicollinearity assessment
#   - Subgroup median splits from ORIGINAL (pre-imputation) baseline data
#   - Categorical variables as factors
#   - Dynamic vBMD scaling (per 100 mg/cm² default)
#   - Analyses: Primary, Quartiles, Subgroups, Three-way, Sensitivity
#   - Comprehensive Excel output with VIF diagnostics
#
# Input:  outputs/mice/imputed_dataset_m*_with_ipw.csv, datasets/*.csv
# Output: outputs/unified_analysis/{cognitive,wmh,fa}/*_COMPLETE_RESULTS.xlsx
#
# Dependencies: tidyverse, lme4, lmerTest, car, broom.mixed, openxlsx,
#               readxl, ggplot2, gridExtra
################################################################################

library(tidyverse)
library(lme4)
library(lmerTest)
library(car)
library(broom.mixed)
library(openxlsx)
library(readxl)
library(ggplot2)
library(gridExtra)
################################################################################
# VIF FUNCTIONS
################################################################################

# Function: Calculate VIF for a single lmer model
calculate_vif_lmer <- function(model, model_name = "model") {
  
  tryCatch({
    # Use car::vif() which works with lmer models
    vif_values <- car::vif(model)
    
    # Handle both vector and matrix returns from vif()
    if (is.matrix(vif_values)) {
      # For factors with multiple levels, vif() returns GVIF^(1/(2*Df))
      vif_df <- data.frame(
        predictor = rownames(vif_values),
        VIF = vif_values[, "GVIF"],
        df = vif_values[, "Df"],
        GVIF_scaled = vif_values[, "GVIF^(1/(2*Df))"],
        stringsAsFactors = FALSE
      )
    } else {
      # For continuous predictors, vif() returns a named vector
      vif_df <- data.frame(
        predictor = names(vif_values),
        VIF = as.numeric(vif_values),
        df = 1,
        GVIF_scaled = as.numeric(vif_values),
        stringsAsFactors = FALSE
      )
    }
    
    # Add model name
    vif_df$model <- model_name
    
    # Add max VIF flag
    vif_df$is_max <- vif_df$VIF == max(vif_df$VIF, na.rm = TRUE)
    
    return(vif_df)
    
  }, error = function(e) {
    cat(sprintf("  VIF calculation failed for %s: %s\n", model_name, e$message))
    return(data.frame(
      predictor = "ERROR",
      VIF = NA,
      df = NA,
      GVIF_scaled = NA,
      model = model_name,
      is_max = FALSE,
      error = e$message,
      stringsAsFactors = FALSE
    ))
  })
}

# Function: Pool VIF across multiple imputation
pool_vif_across_imputations <- function(vif_list, analysis_name = "analysis") {
  
  # Combine all VIF data frames
  all_vif <- bind_rows(vif_list)
  
  # Calculate mean and max VIF for each predictor
  pooled_vif <- all_vif %>%
    filter(!is.na(VIF)) %>%
    group_by(predictor) %>%
    summarise(
      mean_VIF = mean(VIF, na.rm = TRUE),
      min_VIF = min(VIF, na.rm = TRUE),
      max_VIF = max(VIF, na.rm = TRUE),
      sd_VIF = sd(VIF, na.rm = TRUE),
      n_imputations = n(),
      .groups = 'drop'
    ) %>%
    arrange(desc(mean_VIF))
  
  # Add analysis name
  pooled_vif$analysis <- analysis_name
  
  # Flag high VIF (>5 or >10)
  pooled_vif <- pooled_vif %>%
    mutate(
      VIF_concern_5 = mean_VIF > 5,
      VIF_concern_10 = mean_VIF > 10,
      VIF_status = case_when(
        mean_VIF > 10 ~ "HIGH (>10)",
        mean_VIF > 5 ~ "MODERATE (>5)",
        TRUE ~ "OK (<5)"
      )
    )
  
  return(pooled_vif)
}

# Function: Create VIF summary report
create_vif_summary <- function(all_vif_results, outcome_name) {
  
  # Combine all VIF results
  combined <- bind_rows(all_vif_results, .id = "analysis_type")
  
  if (nrow(combined) == 0) {
    return(list(
      overall_max_vif = NA,
      overall_max_predictor = NA,
      overall_max_analysis = NA,
      summary = data.frame(),
      detailed = data.frame()
    ))
  }
  
  # Overall maximum VIF
  overall_max_vif <- max(combined$mean_VIF, na.rm = TRUE)
  overall_max_predictor <- combined$predictor[which.max(combined$mean_VIF)]
  overall_max_analysis <- combined$analysis_type[which.max(combined$mean_VIF)]
  
  # Create summary table by analysis type
  summary_table <- combined %>%
    group_by(analysis_type, analysis) %>%
    summarise(
      n_predictors = n(),
      max_VIF = max(mean_VIF, na.rm = TRUE),
      max_predictor = predictor[which.max(mean_VIF)],
      n_high_VIF_5 = sum(VIF_concern_5, na.rm = TRUE),
      n_high_VIF_10 = sum(VIF_concern_10, na.rm = TRUE),
      mean_VIF_all = mean(mean_VIF, na.rm = TRUE),
      .groups = 'drop'
    ) %>%
    arrange(desc(max_VIF))
  
  # Add outcome name
  summary_table$outcome <- outcome_name
  
  # Print summary to console
  cat("\nVIF SUMMARY \n")
  cat(sprintf("Outcome: %s\n", outcome_name))
  cat(sprintf("Overall Maximum VIF: %.2f\n", overall_max_vif))
  cat(sprintf("  Predictor: %s\n", overall_max_predictor))
  cat(sprintf("  Analysis: %s\n\n", overall_max_analysis))
  
  for (i in 1:nrow(summary_table)) {
    cat(sprintf("  %s:\n", summary_table$analysis_type[i]))
    cat(sprintf("    Max VIF: %.2f (%s)\n", 
                summary_table$max_VIF[i], 
                summary_table$max_predictor[i]))
    if (summary_table$n_high_VIF_10[i] > 0) {
      cat(sprintf("    %d predictors with VIF > 10\n", 
                  summary_table$n_high_VIF_10[i]))
    }
    if (summary_table$n_high_VIF_5[i] > 0) {
      cat(sprintf("    %d predictors with VIF > 5\n", 
                  summary_table$n_high_VIF_5[i]))
    }
  }
  
  return(list(
    overall_max_vif = overall_max_vif,
    overall_max_predictor = overall_max_predictor,
    overall_max_analysis = overall_max_analysis,
    summary = summary_table,
    detailed = combined
  ))
}

################################################################################
# CONFIGURATION
################################################################################

# ── Configuration ──────────────────────────────────────────────────────────────
# Set DATA_DIR to the folder containing dataset CSVs.
# All paths are relative to the project root.
DATA_DIR <- "datasets"

# vBMD scaling choice
VBMD_SCALING_CHOICE <- 4  # 1=per SD, 2=per 10mg, 3=per 50mg, 4=per 100mg

scaling_options <- list(
  list(factor = 45.49, name = "per SD", description = "per 1 SD (45.49 mg/cm²)"),
  list(factor = 10, name = "per 10 mg/cm²", description = "per 10 mg/cm²"),
  list(factor = 50, name = "per 50 mg/cm²", description = "per 50 mg/cm²"),
  list(factor = 100, name = "per 100 mg/cm²", description = "per 100 mg/cm²")
)

VBMD_SCALE_FACTOR <- scaling_options[[VBMD_SCALING_CHOICE]]$factor
VBMD_SCALE_NAME <- scaling_options[[VBMD_SCALING_CHOICE]]$name

cat(sprintf("vBMD SCALING: %s (%.2f mg/cm²)\n", VBMD_SCALE_NAME, VBMD_SCALE_FACTOR))

# Create output directories
dir.create("outputs/unified_analysis", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/unified_analysis/cognitive", showWarnings = FALSE)
dir.create("outputs/unified_analysis/wmh", showWarnings = FALSE)
dir.create("outputs/unified_analysis/fa", showWarnings = FALSE)
dir.create("outputs/unified_analysis/plots", showWarnings = FALSE)

################################################################################
# FUNCTION: Calculate Outcome-Specific Median Splits from Original Baseline Data
################################################################################

calculate_outcome_specific_cutoffs <- function(participant_ids, outcome_name) {
  
  cat(sprintf("CALCULATING SUBGROUP CUTOFFS FOR %s \n", toupper(outcome_name)))
  cat("  Using ONLY participants included in this outcome's analysis\n\n")
  
  # Load original baseline data
  baseline_path <- file.path(DATA_DIR, "dataset1_baseline_clinical.csv")
  baseline_data <- read_csv(baseline_path, show_col_types = FALSE)
  
  # Load BMD data
  bmd_path <- file.path(DATA_DIR, "dataset7_bmd.csv")
  bmd_data <- read_csv(bmd_path, show_col_types = FALSE) %>%
    select(idno, e6_mean_v_bmd)
  
  # Merge BMD into baseline
  baseline_data <- baseline_data %>%
    left_join(bmd_data, by = "idno")
  
  # Filter to only participants in THIS outcome analysis
  baseline_data <- baseline_data %>%
    filter(idno %in% participant_ids)
  
  cat(sprintf("  Analysis sample: %d participants (out of 6814 total)\n", nrow(baseline_data)))
  
  # Initialize cutoffs list
  cutoffs <- list()
  
  # BMI - Overall median from analysis sample
  if ("bmi6c" %in% names(baseline_data)) {
    bmi_values <- baseline_data$bmi6c[!is.na(baseline_data$bmi6c)]
    cutoffs$bmi_median <- median(bmi_values)
    cutoffs$bmi_n_with_data <- length(bmi_values)
  }
  
  # Triglycerides - Overall median from analysis sample
  if ("trig6" %in% names(baseline_data)) {
    trig_values <- baseline_data$trig6[!is.na(baseline_data$trig6)]
    cutoffs$trig_median <- median(trig_values)
    cutoffs$trig_n_with_data <- length(trig_values)
  }
  
  # HDL - Sex-specific medians from analysis sample
  if ("hdl6" %in% names(baseline_data) && "gender1" %in% names(baseline_data)) {
    hdl_women <- baseline_data$hdl6[baseline_data$gender1 == 0 & !is.na(baseline_data$hdl6)]
    hdl_men <- baseline_data$hdl6[baseline_data$gender1 == 1 & !is.na(baseline_data$hdl6)]
    
    cutoffs$hdl_median_women <- median(hdl_women)
    cutoffs$hdl_median_men <- median(hdl_men)
    cutoffs$hdl_n_women <- length(hdl_women)
    cutoffs$hdl_n_men <- length(hdl_men)
    
                cutoffs$hdl_median_women, cutoffs$hdl_n_women))
                cutoffs$hdl_median_men, cutoffs$hdl_n_men))
  }
  
  # Waist - Sex-specific medians from analysis sample
  if ("waistcm6" %in% names(baseline_data) && "gender1" %in% names(baseline_data)) {
    waist_women <- baseline_data$waistcm6[baseline_data$gender1 == 0 & !is.na(baseline_data$waistcm6)]
    waist_men <- baseline_data$waistcm6[baseline_data$gender1 == 1 & !is.na(baseline_data$waistcm6)]
    
    cutoffs$waist_median_women <- median(waist_women)
    cutoffs$waist_median_men <- median(waist_men)
    cutoffs$waist_n_women <- length(waist_women)
    cutoffs$waist_n_men <- length(waist_men)
    
                cutoffs$waist_median_women, cutoffs$waist_n_women))
                cutoffs$waist_median_men, cutoffs$waist_n_men))
  }
  
  # Age - Median split from analysis sample
  if ("age6c" %in% names(baseline_data)) {
    age_values <- baseline_data$age6c[!is.na(baseline_data$age6c)]
    cutoffs$age_median <- median(age_values)
    cutoffs$age_n_with_data <- length(age_values)
                cutoffs$age_median, cutoffs$age_n_with_data))
  }
  
  # vBMD Quartiles - Outcome-specific from analysis sample
  if ("e6_mean_v_bmd" %in% names(baseline_data)) {
    vbmd_values <- baseline_data$e6_mean_v_bmd[!is.na(baseline_data$e6_mean_v_bmd)]
    
    if (length(vbmd_values) > 0) {
      # Calculate quartile cutpoints
      quartile_probs <- c(0, 0.25, 0.5, 0.75, 1)
      quartile_values <- quantile(vbmd_values, probs = quartile_probs, na.rm = TRUE)
      
      cutoffs$vbmd_quartile_breaks <- quartile_values
      cutoffs$vbmd_n_with_data <- length(vbmd_values)
      
      cat(sprintf("  vBMD quartiles (n=%d with non-missing data):\n", cutoffs$vbmd_n_with_data))
      cat(sprintf("      Q1 (0-25%%):   %.1f - %.1f mg/cm²\n", 
                  quartile_values[1], quartile_values[2]))
      cat(sprintf("      Q2 (25-50%%):  %.1f - %.1f mg/cm²\n", 
                  quartile_values[2], quartile_values[3]))
      cat(sprintf("      Q3 (50-75%%):  %.1f - %.1f mg/cm²\n", 
                  quartile_values[3], quartile_values[4]))
      cat(sprintf("      Q4 (75-100%%): %.1f - %.1f mg/cm²\n", 
                  quartile_values[4], quartile_values[5]))
    } else {
      cat("  No non-missing vBMD values found - cannot create quartiles\n")
    }
  } else {
    cat("  e6_mean_v_bmd not found in baseline data - cannot create quartiles\n")
  }
  
  cat("\n  These cutoffs are SPECIFIC to this outcome's analysis sample\n")
  cat("  Applied to RAW (original) values only\n")
  cat("  Missing in original = EXCLUDED from that subgroup\n\n")
  
  return(cutoffs)
}

################################################################################
# FUNCTION: Apply Outcome-Specific Subgroup Indicators to Imputed Data
################################################################################

apply_outcome_specific_subgroup_indicators <- function(imputed_list, subgroup_cutoffs, outcome_name) {
  
  cat(sprintf("APPLYING SUBGROUP INDICATORS FOR %s \n", toupper(outcome_name)))
  cat("  Using RAW baseline values (not imputed values)\n")
  cat("  Missing in original data = NA for that subgroup\n\n")
  
  # Load original baseline to get raw values
  baseline_data <- read_csv(file.path(DATA_DIR, "dataset1_baseline_clinical.csv"), show_col_types = FALSE) %>%
    select(idno, bmi6c, trig6, hdl6, waistcm6, age6c, gender1)
  
  # Load BMD data
  bmd_data <- read_csv(file.path(DATA_DIR, "dataset7_bmd.csv"), show_col_types = FALSE) %>%
    select(idno, e6_mean_v_bmd)
  
  # Merge BMD into baseline  
  baseline_data <- baseline_data %>%
    left_join(bmd_data, by = "idno")
  
  if (!is.null(subgroup_cutoffs$bmi_median)) {
  }
  if (!is.null(subgroup_cutoffs$trig_median)) {
  }
  if (!is.null(subgroup_cutoffs$hdl_median_women)) {
  }
  if (!is.null(subgroup_cutoffs$waist_median_women)) {
  }
  if (!is.null(subgroup_cutoffs$age_median)) {
  }
  
  # Apply to each imputed dataset
  for (m in 1:10) {
    
    # Merge original values
    imputed_list[[m]] <- imputed_list[[m]] %>%
      left_join(baseline_data %>% 
                  select(idno, 
                         bmi6c_orig = bmi6c,
                         trig6_orig = trig6,
                         hdl6_orig = hdl6,
                         waistcm6_orig = waistcm6,
                         age6c_orig = age6c,
                         gender1_orig = gender1),
                by = "idno")
    
    # BMI - Overall median split on ORIGINAL values
    if (!is.null(subgroup_cutoffs$bmi_median)) {
      imputed_list[[m]]$bmi_high <- ifelse(
        is.na(imputed_list[[m]]$bmi6c_orig), 
        NA_integer_,
        as.integer(imputed_list[[m]]$bmi6c_orig >= subgroup_cutoffs$bmi_median)
      )
    }
    
    # Triglycerides - Overall median split on ORIGINAL values
    if (!is.null(subgroup_cutoffs$trig_median)) {
      imputed_list[[m]]$trig_high <- ifelse(
        is.na(imputed_list[[m]]$trig6_orig),
        NA_integer_,
        as.integer(imputed_list[[m]]$trig6_orig >= subgroup_cutoffs$trig_median)
      )
    }
    
    # HDL - Sex-specific median split on ORIGINAL values
    if (!is.null(subgroup_cutoffs$hdl_median_women) && !is.null(subgroup_cutoffs$hdl_median_men)) {
      imputed_list[[m]]$hdl_low <- case_when(
        is.na(imputed_list[[m]]$hdl6_orig) | is.na(imputed_list[[m]]$gender1_orig) ~ NA_integer_,
        imputed_list[[m]]$gender1_orig == 0 ~ as.integer(imputed_list[[m]]$hdl6_orig < subgroup_cutoffs$hdl_median_women),
        imputed_list[[m]]$gender1_orig == 1 ~ as.integer(imputed_list[[m]]$hdl6_orig < subgroup_cutoffs$hdl_median_men),
        TRUE ~ NA_integer_
      )
    }
    
    # Waist - Sex-specific median split on ORIGINAL values
    if (!is.null(subgroup_cutoffs$waist_median_women) && !is.null(subgroup_cutoffs$waist_median_men)) {
      imputed_list[[m]]$waist_high <- case_when(
        is.na(imputed_list[[m]]$waistcm6_orig) | is.na(imputed_list[[m]]$gender1_orig) ~ NA_integer_,
        imputed_list[[m]]$gender1_orig == 0 ~ as.integer(imputed_list[[m]]$waistcm6_orig >= subgroup_cutoffs$waist_median_women),
        imputed_list[[m]]$gender1_orig == 1 ~ as.integer(imputed_list[[m]]$waistcm6_orig >= subgroup_cutoffs$waist_median_men),
        TRUE ~ NA_integer_
      )
    }
    
    # Age - Median split on ORIGINAL values
    if (!is.null(subgroup_cutoffs$age_median)) {
      imputed_list[[m]]$age_high <- ifelse(
        is.na(imputed_list[[m]]$age6c_orig),
        NA_integer_,
        as.integer(imputed_list[[m]]$age6c_orig >= subgroup_cutoffs$age_median)
      )
    }
    
    # vBMD Quartiles - Outcome-specific quartiles
    if (!is.null(subgroup_cutoffs$vbmd_quartile_breaks)) {
      
      # Check if vBMD exists in this dataset
      if (!"e6_mean_v_bmd" %in% names(imputed_list[[m]])) {
        if (m == 1) {
          cat("  WARNING: e6_mean_v_bmd not found in data - cannot create quartiles\n")
          cat(sprintf("  Available variables (first 40): %s\n",
                      paste(head(names(imputed_list[[m]]), 40), collapse=", ")))
        }
      } else {
        # vBMD exists - create quartiles
        imputed_list[[m]]$e6_mean_vbmd_quartile <- cut(
          imputed_list[[m]]$e6_mean_v_bmd,
          breaks = subgroup_cutoffs$vbmd_quartile_breaks,
          labels = c("Q1_Lowest", "Q2", "Q3", "Q4_Highest"),
          include.lowest = TRUE
        )
        
        if (m == 1) {
          cat(sprintf("  Created vBMD quartiles from e6_mean_v_bmd (n=%d non-missing)\n",
                      sum(!is.na(imputed_list[[m]]$e6_mean_vbmd_quartile))))
        }
      }
    }
    
    }
  }
  
  return(imputed_list)
}

################################################################################
# FUNCTION: Convert vBMD to Chosen Scaling (Dynamic SD)
################################################################################

convert_vbmd_scaling_dynamic <- function(data, scale_factor) {
  
  # Calculate SD from baseline only (time==0) to avoid duplicates
  if ("time" %in% names(data)) {
    vbmd_raw_baseline <- data$e6_mean_v_bmd[data$time == 0]
  } else {
    vbmd_raw_baseline <- data$e6_mean_v_bmd
  }
  
  vbmd_sd_actual <- sd(vbmd_raw_baseline, na.rm = TRUE)
  
  cat(sprintf("    Sample-specific vBMD SD: %.2f mg/cm²\n", vbmd_sd_actual))
  
  # Scale vBMD
  data$e6_mean_v_bmd_scaled <- data$e6_mean_v_bmd / scale_factor
  
  return(data)
}

################################################################################
# FUNCTION: Get Participant IDs from Excel (Cognitive Outcomes Only)
################################################################################

get_excel_ids <- function(outcome_name) {
  
  excel_path <- DATA_DIR
  
  excel_config <- list(
    gcc = list(file = "gcc.xlsx", e6_var = "ex6_GCC", e7_var = "ex7_GCC"),
    casi = list(file = "casi.xlsx", e6_var = "casisum6c", e7_var = "casisum7c"),
    dsymscr = list(file = "dsymscr.xlsx", e6_var = "dsymscr6", e7_var = "dsymscr7"),
    dgtbck = list(file = "digit_span.xlsx", e6_var = "dgtbck6c", e7_var = "dgtbckmb7c"),
    dgtfor = list(file = "digit_span.xlsx", e6_var = "dgtfor6c", e7_var = "dgtformb7c")
  )
  
  config <- excel_config[[outcome_name]]
  excel_file <- file.path(excel_path, config$file)
  
  # Read Excel and get IDs with both outcomes
  wide_data <- read_excel(excel_file, sheet = 1)
  
  ids_with_both <- wide_data %>%
    filter(!is.na(.data[[config$e6_var]]) & !is.na(.data[[config$e7_var]])) %>%
    pull(idno)
  
  return(ids_with_both)
}

################################################################################
# FUNCTION: Filter to Both Timepoints
################################################################################

filter_both_timepoints <- function(data) {
  
  ids_with_both <- data %>%
    group_by(idno) %>%
    summarize(
      has_time0 = any(time == 0, na.rm = TRUE),
      has_followup = any(time > 0, na.rm = TRUE),
      has_both = has_time0 & has_followup,
      .groups = "drop"
    ) %>%
    filter(has_both) %>%
    pull(idno)
  
  data_filtered <- data %>%
    filter(idno %in% ids_with_both)
  
  n_excluded <- length(unique(data$idno)) - length(ids_with_both)
  
  
  return(data_filtered)
}

################################################################################
# STEP 1: PLACEHOLDER FOR GLOBAL SETUP
################################################################################

# Note: Subgroup cutoffs are now calculated SEPARATELY for each outcome
# This ensures medians are based on each outcome's actual analysis sample

################################################################################
# STEP 2: LOAD IMPUTED DATASETS (10 CSV FILES)
################################################################################

cat("\nLOADING IMPUTED DATASETS \n")

# Load 10 imputed CSV files (same format as original scripts)
imputed_list <- list()
for (m in 1:10) {
  file_path <- sprintf("outputs/mice/imputed_dataset_m%d_with_ipw.csv", m)
  
  if (!file.exists(file_path)) {
    stop(sprintf("\n\nERROR: %s not found!\nPlease ensure imputed datasets exist.\n", file_path))
  }
  
  imputed_list[[m]] <- read_csv(file_path, show_col_types = FALSE)
}

cat(sprintf("  Loaded %d imputed datasets\n", length(imputed_list)))
cat(sprintf("  Each dataset: %d participants, %d variables\n",
            nrow(imputed_list[[1]]), ncol(imputed_list[[1]])))

# Check if vBMD data is present, if not, merge it in
if (!"e6_mean_v_bmd" %in% names(imputed_list[[1]])) {
  cat("\n  ℹ vBMD data not found in imputed datasets - loading and merging...\n")
  
  bmd_file <- file.path(DATA_DIR, "dataset7_bmd.csv")
  if (file.exists(bmd_file)) {
    bmd_data <- read_csv(bmd_file, show_col_types = FALSE) %>%
      select(idno, e6_mean_v_bmd)
    
    for (m in 1:10) {
      imputed_list[[m]] <- imputed_list[[m]] %>%
        left_join(bmd_data, by = "idno")
    }
    
    cat(sprintf("  Merged vBMD data: %d participants with vBMD\n",
                sum(!is.na(bmd_data$e6_mean_v_bmd))))
  } else {
    stop(sprintf("\n\nERROR: vBMD data file not found: %s\n", bmd_file))
  }
} else {
  cat("  vBMD data already present in imputed datasets\n")
}
################################################################################
# STEP 3: CONVERT CATEGORICAL VARIABLES TO FACTORS
################################################################################

cat("\nCONVERTING CATEGORICAL VARIABLES TO FACTORS \n")

for (m in 1:10) {
  
  # Site
  if ("site6c" %in% names(imputed_list[[m]])) {
    imputed_list[[m]]$site6c <- factor(paste0("site", imputed_list[[m]]$site6c))
  }
  
  # Education
  if ("educ1_3lev" %in% names(imputed_list[[m]])) {
    imputed_list[[m]]$educ1_3lev <- factor(imputed_list[[m]]$educ1_3lev)
  }
  
  # Race
  if ("race1c" %in% names(imputed_list[[m]])) {
    imputed_list[[m]]$race1c <- factor(imputed_list[[m]]$race1c)
  }
  
  # Diabetes 3-level: handle both numeric (0/1/2) and character ("No"/"Prediabetes"/"Diabetes")
  if ("dm_3lev" %in% names(imputed_list[[m]])) {
    dm_vals <- imputed_list[[m]]$dm_3lev
    if (is.numeric(dm_vals)) {
      imputed_list[[m]]$dm_3lev <- factor(dm_vals,
                                          levels = c(0, 1, 2),
                                          labels = c("No", "Prediabetes", "Diabetes"))
    } else {
      imputed_list[[m]]$dm_3lev <- factor(as.character(dm_vals),
                                          levels = c("No", "Prediabetes", "Diabetes"))
    }
  }
  
  # Gender (keep as 0/1 but ensure numeric)
  if ("gender1" %in% names(imputed_list[[m]])) {
    imputed_list[[m]]$gender1 <- as.numeric(imputed_list[[m]]$gender1)
  }
}

cat("  Converted categorical variables to factors in all 10 imputations\n")

################################################################################
# STEP 4: Z-SCORE CONTINUOUS COVARIATES
################################################################################

cat("Z-SCORING CONTINUOUS COVARIATES \n")

continuous_to_zscore <- c("age6c", "bmi6c", "pkyrs6c", "egfr6c", "exercm6c",
                          "chol6", "ldl6", "hdl6", "trig6", 
                          "sbp6c", "dbp6c", "glucose6")

for (m in 1:10) {
  for (var in continuous_to_zscore) {
    if (var %in% names(imputed_list[[m]])) {
      z_var <- paste0(var, "_z")
      imputed_list[[m]][[z_var]] <- scale(imputed_list[[m]][[var]])[,1]
    }
  }
}

cat(sprintf("  Z-scored %d continuous variables\n", length(continuous_to_zscore)))

################################################################################
# STEP 5: CREATE vBMD QUARTILES AND QUINTILES
################################################################################

cat("CREATING vBMD QUARTILES AND QUINTILES \n")

# vBMD quartiles/quintiles will be calculated OUTCOME-SPECIFICALLY
# (removed global calculation - each outcome gets its own quartiles based on its sample)
################################################################################
# STEP 6: CREATE ADDITIONAL SUBGROUP VARIABLES (GLOBAL)
################################################################################

cat("CREATING ADDITIONAL SUBGROUP VARIABLES \n")

# Create smoking_3lev from cig6c
for (m in 1:10) {
  if ("cig6c" %in% names(imputed_list[[m]])) {
    imputed_list[[m]]$smoking_3lev <- factor(
      imputed_list[[m]]$cig6c,
      levels = c(0, 1, 2),
      labels = c("Never", "Former", "Current")
    )
  }
}

################################################################################
# STEP 7: LOAD ICV DATA (FOR WMH/VOLUME ANALYSES)
################################################################################

cat("LOADING AND Z-SCORING ICV DATA \n")

icv_path <- file.path(DATA_DIR, "dataset3_brain_roi_volumes.csv")

if (file.exists(icv_path)) {
  icv_data_raw <- read_csv(icv_path, show_col_types = FALSE) %>%
    select(idno, e6_icv)
  
  icv_data <- icv_data_raw %>%
    mutate(e6_icv_z = scale(e6_icv)[,1])
  
  cat(sprintf("  Loaded ICV data: %d participants\n", nrow(icv_data)))
  cat(sprintf("  Z-scored: e6_icv_z (mean=%.3f, SD=%.3f)\n",
              mean(icv_data$e6_icv_z, na.rm = TRUE),
              sd(icv_data$e6_icv_z, na.rm = TRUE)))
  
  # Merge into all imputed datasets
  for (m in 1:10) {
    imputed_list[[m]] <- imputed_list[[m]] %>%
      left_join(icv_data %>% select(idno, e6_icv_z), by = "idno")
  }
  
  cat("  Merged e6_icv_z into all 10 imputations\n\n")
  has_icv <- TRUE
} else {
  cat("  ICV file not found - proceeding without ICV\n\n")
  has_icv <- FALSE
}



cat("IMPORTANT:\n")
cat("  • Continuous subgroup indicators (BMI, Trig, HDL, Waist, Age)\n")
cat("  • Will be calculated SEPARATELY for EACH outcome\n")
cat("  • Based on that outcome's actual analysis sample\n")
cat("  • Ensuring outcome-specific median splits\n\n")

cat("NEXT STEPS:\n")
cat("  For each outcome:\n")
cat("  1. Create long-format data\n")
cat("  2. Calculate outcome-specific subgroup cutoffs\n")
cat("  3. Apply cutoffs to original data\n")
cat("  4. Run comprehensive analyses\n")
cat("  5. Generate outputs\n\n")

cat("Proceeding to outcome analyses...\n")

################################################################################
# DEFINE ADJUSTMENT SETS
################################################################################

# Cognitive adjustment set (NO ICV)
################################################################################
# ADJUSTMENT SETS (Outcome-Specific)
################################################################################

# COGNITIVE outcomes adjustment set (20 covariates)
adjustment_set_cognitive <- c(
  "e6_mean_v_bmd_scaled", "time", "e6_mean_v_bmd_scaled:time",
  "age6c_z", "gender1", "race1c", "educ1_3lev",
  "apoe_carrier", "site6c",
  "bmi6c_z", "curalc6", "pkyrs6c_z", "egfr6c_z",
  "any_antidepressant_e6", "any_antiresorptive_e6", 
  "alzh6c", "benzod6c", "htnmed6c", "exercm6c_z",
  "chol6_z", "dm_3lev",
  "hrmrep6_corrected", "ostrd6c"  # These are in cognitive but NOT in brain imaging
)

# WMH adjustment set (19 covariates - includes ICV, NO HRT or ostrd6c)
adjustment_set_wmh <- c(
  "e6_mean_v_bmd_scaled", "time", "e6_mean_v_bmd_scaled:time",
  "age6c_z", "gender1", "race1c", "educ1_3lev",
  "apoe_carrier", "site6c",
  "bmi6c_z", "curalc6", "pkyrs6c_z", "egfr6c_z",
  "any_antidepressant_e6", "any_antiresorptive_e6", 
  "alzh6c", "benzod6c", "htnmed6c", "exercm6c_z",
  "chol6_z", "dm_3lev",
  "e6_icv_z"  # ICV for brain imaging
)

# FA adjustment set (20 covariates - same as cognitive, NO ICV)
adjustment_set_fa <- c(
  "e6_mean_v_bmd_scaled", "time", "e6_mean_v_bmd_scaled:time",
  "age6c_z", "gender1", "race1c", "educ1_3lev",
  "apoe_carrier", "site6c",
  "bmi6c_z", "curalc6", "pkyrs6c_z", "egfr6c_z",
  "any_antidepressant_e6", "any_antiresorptive_e6", 
  "alzh6c", "benzod6c", "htnmed6c", "exercm6c_z",
  "chol6_z", "dm_3lev",
  "hrmrep6_corrected", "ostrd6c"  # Added to match cognitive
)

cat("ADJUSTMENT SETS DEFINED \n")
cat(sprintf("  Cognitive: %d covariates (includes HRT & ostrd6c)\n", 
            length(adjustment_set_cognitive) - 3))
cat(sprintf("  WMH: %d covariates (includes ICV, NO HRT/ostrd6c)\n", 
            length(adjustment_set_wmh) - 3))
cat(sprintf("  FA: %d covariates (includes HRT & ostrd6c, NO ICV)\n\n", 
            length(adjustment_set_fa) - 3))

cat("  REMOVED from original (wrong) list:\n")
cat("    • ldl6_z, hdl6_z, trig6_z\n")

################################################################################
# FUNCTION: Create Long Format for Cognitive Outcomes
################################################################################

create_long_cognitive <- function(outcome_name, imputed_list, scale_factor) {
  
  cat(sprintf("\nProcessing %s\n", toupper(outcome_name)))
  
  # Get IDs with both timepoints from Excel
  valid_ids <- get_excel_ids(outcome_name)
  cat(sprintf("  Found %d participants with both E6 and E7 data\n", length(valid_ids)))
  
  # Load cognitive data
  cog_data <- read_csv(file.path(DATA_DIR, "dataset2_cognitive_outcomes.csv"), show_col_types = FALSE)
  
  # Map outcome to variable names
  var_map <- list(
    gcc = list(e6 = "ex6_GCC", e7 = "ex7_GCC", transform = "none"),
    casi = list(e6 = "casisum6c", e7 = "casisum7c", transform = "log"),
    dsymscr = list(e6 = "dsymscr6", e7 = "dsymscr7", transform = "none"),
    dgtbck = list(e6 = "dgtbck6c", e7 = "dgtbckmb7c", transform = "none"),
    dgtfor = list(e6 = "dgtfor6c", e7 = "dgtformb7c", transform = "none")
  )
  
  vars <- var_map[[outcome_name]]
  
  # Create long format for each imputation
  long_list <- list()
  
  for (m in 1:10) {
    
    # Start with imputed baseline data (has dates!)
    baseline <- imputed_list[[m]] %>%
      filter(idno %in% valid_ids) %>%
      select(idno, e16dyc, e17dyc, everything())
    
    # Check for IPW weight variable
    # Check for IPW weight variable
    if (!"ipw_weight" %in% names(baseline)) {
      # Try outcome-specific IPW column first (e.g., ipw_gcc, ipw_casi)
      outcome_ipw_col <- paste0("ipw_", outcome_name)
      
      if (outcome_ipw_col %in% names(baseline)) {
        baseline$ipw_weight <- baseline[[outcome_ipw_col]]
        if (m == 1) cat(sprintf("  Using '%s' (outcome-specific)\n", outcome_ipw_col))
      } else {
        # Fallback: try any IPW column
        weight_col <- names(baseline)[grepl("ipw|weight", names(baseline), ignore.case = TRUE)]
        if (length(weight_col) > 0) {
          baseline$ipw_weight <- baseline[[weight_col[1]]]
          if (m == 1) cat(sprintf("  Using '%s' (outcome-specific weight not found)\n", weight_col[1]))
        } else {
          # No weight column found - create uniform weights
          baseline$ipw_weight <- 1
          if (m == 1) cat("  No IPW weight found - using uniform weights (1)\n")
        }
      }
    }
    
    # Get outcome data (NO dates here - they're in baseline)
    outcome_data <- cog_data %>%
      select(idno,
             outcome_e6 = !!vars$e6, 
             outcome_e7 = !!vars$e7) %>%
      filter(idno %in% valid_ids,
             !is.na(outcome_e6),
             !is.na(outcome_e7))
    
    # Merge baseline (with dates) and outcomes
    merged <- baseline %>%
      inner_join(outcome_data, by = "idno")
    
    # Create long format
    long_data <- merged %>%
      pivot_longer(
        cols = c(outcome_e6, outcome_e7),
        names_to = "timepoint",
        values_to = "outcome_value",
        names_prefix = "outcome_"
      ) %>%
      mutate(
        exam_date = if_else(timepoint == "e6", e16dyc, e17dyc),
        time = if_else(timepoint == "e6", 0, (e17dyc - e16dyc) / 365.25)
      )
    
    # Apply transformation
    if (vars$transform == "log") {
      long_data <- long_data %>%
        mutate(outcome_value = log(outcome_value + 1))
    }
    
    # Filter to both timepoints
    long_data <- filter_both_timepoints(long_data)
    
    # Scale vBMD
    long_data <- convert_vbmd_scaling_dynamic(long_data, scale_factor)
    
    # Verify ipw_weight exists in final data
    if (!"ipw_weight" %in% names(long_data) && m == 1) {
      cat("  WARNING: ipw_weight missing from long data\n")
    }
    
    long_list[[m]] <- long_data
  }
  
  cat(sprintf("  Created long format for %d imputations\n", length(long_list)))
  cat(sprintf("  Final N: %d participants, %d observations\n",
              length(unique(long_list[[1]]$idno)),
              nrow(long_list[[1]])))
  
  return(long_list)
}

################################################################################
# FUNCTION: Create Long Format for WMH Outcomes
################################################################################

create_long_wmh <- function(outcome_name, imputed_list, scale_factor) {
  
  cat(sprintf("\nProcessing %s\n", toupper(outcome_name)))
  
  # Load WMH data
  wmh_data <- read_csv(file.path(DATA_DIR, "dataset5_brain_wmh.csv"), show_col_types = FALSE)
  
  # Map outcome to variable names
  var_map <- list(
    wmh_wm = list(e6 = "e6_wmh_wm_log", e7 = "e7_wmh_wm_log"),
    wmh_corpus_callosum = list(e6 = "e6_wmh_corpus_callosum_log", e7 = "e7_wmh_corpus_callosum_log"),
    wmh_deep_wm = list(e6 = "e6_wmh_deep_wm_log", e7 = "e7_wmh_deep_wm_log"),
    wmh_frontal_wm = list(e6 = "e6_wmh_frontal_wm_log", e7 = "e7_wmh_frontal_wm_log"),
    wmh_occipital_wm = list(e6 = "e6_wmh_occipital_wm_log", e7 = "e7_wmh_occipital_wm_log"),
    wmh_parietal_wm = list(e6 = "e6_wmh_parietal_wm_log", e7 = "e7_wmh_parietal_wm_log"),
    wmh_temporal_wm = list(e6 = "e6_wmh_temporal_wm_log", e7 = "e7_wmh_temporal_wm_log")
  )
  
  vars <- var_map[[outcome_name]]
  
  # Create composites if needed
  if (outcome_name == "wmh_fornix") {
    wmh_data <- wmh_data %>%
      mutate(
        e6_wmh_fornix_log = rowMeans(select(., e6_wmh_fornixleft_log, e6_wmh_fornixright_log), na.rm = FALSE),
        e7_wmh_fornix_log = rowMeans(select(., e7_wmh_fornixleft_log, e7_wmh_fornixright_log), na.rm = FALSE)
      )
    vars <- list(e6 = "e6_wmh_fornix_log", e7 = "e7_wmh_fornix_log")
  } else if (outcome_name == "wmh_alic") {
    wmh_data <- wmh_data %>%
      mutate(
        e6_wmh_alic_log = rowMeans(select(., e6_wmh_anteriorlimbinternalcapsulel_log, 
                                          e6_wmh_anteriorlimbinternalcapsuler_log), na.rm = FALSE),
        e7_wmh_alic_log = rowMeans(select(., e7_wmh_anteriorlimbinternalcapsulel_log,
                                          e7_wmh_anteriorlimbinternalcapsuler_log), na.rm = FALSE)
      )
    vars <- list(e6 = "e6_wmh_alic_log", e7 = "e7_wmh_alic_log")
  } else if (outcome_name == "wmh_plic") {
    wmh_data <- wmh_data %>%
      mutate(
        e6_wmh_plic_log = rowMeans(select(., e6_wmh_postlimbofintcapscerebpedlef_log,
                                          e6_wmh_postlimbofintcapscerebpedrig_log), na.rm = FALSE),
        e7_wmh_plic_log = rowMeans(select(., e7_wmh_postlimbofintcapscerebpedlef_log,
                                          e7_wmh_postlimbofintcapscerebpedrig_log), na.rm = FALSE)
      )
    vars <- list(e6 = "e6_wmh_plic_log", e7 = "e7_wmh_plic_log")
  }
  
  # Get MRI dates
  mri_dates <- wmh_data %>%
    select(idno, e6_mri_date = brainmri_tt6c, e7_mri_date = bmri_tt7c)
  
  # Create long format for each imputation
  long_list <- list()
  
  for (m in 1:10) {
    
    # Get outcome data
    outcome_data <- wmh_data %>%
      select(idno,
             outcome_e6 = !!vars$e6,
             outcome_e7 = !!vars$e7) %>%
      filter(!is.na(outcome_e6), !is.na(outcome_e7))
    
    valid_ids <- outcome_data$idno
    
    # Start with imputed baseline
    baseline <- imputed_list[[m]] %>%
      filter(idno %in% valid_ids)
    
    # Check for IPW weight variable
    # Check for IPW weight variable
    if (!"ipw_weight" %in% names(baseline)) {
      # Try outcome-specific IPW column first (e.g., ipw_wmh_wm)
      outcome_ipw_col <- paste0("ipw_", outcome_name)
      
      if (outcome_ipw_col %in% names(baseline)) {
        baseline$ipw_weight <- baseline[[outcome_ipw_col]]
        if (m == 1) cat(sprintf("  Using '%s' (outcome-specific)\n", outcome_ipw_col))
      } else {
        # Fallback: try any IPW column
        weight_col <- names(baseline)[grepl("ipw|weight", names(baseline), ignore.case = TRUE)]
        if (length(weight_col) > 0) {
          baseline$ipw_weight <- baseline[[weight_col[1]]]
          if (m == 1) cat(sprintf("  Using '%s' (outcome-specific weight not found)\n", weight_col[1]))
        } else {
          baseline$ipw_weight <- 1
          if (m == 1) cat("  No IPW weight found - using uniform weights (1)\n")
        }
      }
    }
    
    # Merge
    merged <- baseline %>%
      inner_join(outcome_data, by = "idno") %>%
      inner_join(mri_dates, by = "idno")
    
    # Create long format
    long_data <- merged %>%
      pivot_longer(
        cols = c(outcome_e6, outcome_e7),
        names_to = "timepoint",
        values_to = "outcome_value",
        names_prefix = "outcome_"
      ) %>%
      mutate(
        exam_date = if_else(timepoint == "e6", e6_mri_date, e7_mri_date),
        time = if_else(timepoint == "e6", 0, (e7_mri_date - e6_mri_date) / 365.25)
      )
    
    # Filter to both timepoints
    long_data <- filter_both_timepoints(long_data)
    
    # Scale vBMD
    long_data <- convert_vbmd_scaling_dynamic(long_data, scale_factor)
    
    long_list[[m]] <- long_data
  }
  
  cat(sprintf("  Created long format for %d imputations\n", length(long_list)))
  cat(sprintf("  Final N: %d participants, %d observations\n",
              length(unique(long_list[[1]]$idno)),
              nrow(long_list[[1]])))
  
  return(long_list)
}

################################################################################
# FUNCTION: Create Long Format for FA Outcomes
################################################################################

create_long_fa <- function(outcome_name, imputed_list, scale_factor) {
  
  cat(sprintf("\nProcessing %s\n", toupper(outcome_name)))
  
  # Load FA data from combined outcomes (has all regional composites)
  fa_data <- read_csv(file.path(DATA_DIR, "combined_outcomes_wide.csv"), show_col_types = FALSE)
  
  # Map outcome to variable names (already computed in combined_outcomes_wide.csv)
  var_map <- list(
    fa_wm = list(e6 = "e6_fa_wm", e7 = "e7_fa_wm"),
    fa_frontal = list(e6 = "e6_fa_frontal_wm", e7 = "e7_fa_frontal_wm"),
    fa_occipital = list(e6 = "e6_fa_occipital_wm", e7 = "e7_fa_occipital_wm"),
    fa_parietal = list(e6 = "e6_fa_parietal_wm", e7 = "e7_fa_parietal_wm"),
    fa_temporal = list(e6 = "e6_fa_temporal_wm", e7 = "e7_fa_temporal_wm"),
    fa_corpus_callosum = list(e6 = "e6_fa_corpus_callosum", e7 = "e7_fa_corpuscallosum"),  # Note spelling difference
    fa_deep = list(e6 = "e6_fa_deep_wm", e7 = "e7_fa_deep_wm"),
    fa_alic = list(e6 = "e6_fa_alic_mean", e7 = "e7_fa_alic_mean"),
    fa_plic = list(e6 = "e6_fa_plic_mean", e7 = "e7_fa_plic_mean"),
    fa_fornix = list(e6 = "e6_fa_fornix_mean", e7 = "e7_fa_fornix_mean")
  )
  
  # Get the variable names for this outcome
  if (!outcome_name %in% names(var_map)) {
    stop(sprintf("Unknown FA outcome: %s", outcome_name))
  }
  
  vars <- var_map[[outcome_name]]
  
  # Get MRI dates from combined outcomes
  mri_dates <- fa_data %>%
    select(idno, e6_mri_date = e6_brainmri_tt6c, e7_mri_date = e7_bmri_tt7c)
  
  # Create long format for each imputation
  long_list <- list()
  
  for (m in 1:10) {
    
    # Get outcome data
    outcome_data <- fa_data %>%
      select(idno,
             outcome_e6 = !!vars$e6,
             outcome_e7 = !!vars$e7) %>%
      filter(!is.na(outcome_e6), !is.na(outcome_e7))
    
    valid_ids <- outcome_data$idno
    
    # Start with imputed baseline
    baseline <- imputed_list[[m]] %>%
      filter(idno %in% valid_ids)
    
    # Check for IPW weight variable
    # Check for IPW weight variable
    if (!"ipw_weight" %in% names(baseline)) {
      # Try outcome-specific IPW column first (e.g., ipw_fa_wm)
      outcome_ipw_col <- paste0("ipw_", outcome_name)
      
      if (outcome_ipw_col %in% names(baseline)) {
        baseline$ipw_weight <- baseline[[outcome_ipw_col]]
        if (m == 1) cat(sprintf("  Using '%s' (outcome-specific)\n", outcome_ipw_col))
      } else {
        # Fallback: try any IPW column
        weight_col <- names(baseline)[grepl("ipw|weight", names(baseline), ignore.case = TRUE)]
        if (length(weight_col) > 0) {
          baseline$ipw_weight <- baseline[[weight_col[1]]]
          if (m == 1) cat(sprintf("  Using '%s' (outcome-specific weight not found)\n", weight_col[1]))
        } else {
          baseline$ipw_weight <- 1
          if (m == 1) cat("  No IPW weight found - using uniform weights (1)\n")
        }
      }
    }

    
    # Merge
    merged <- baseline %>%
      inner_join(outcome_data, by = "idno") %>%
      inner_join(mri_dates, by = "idno")
    
    # Create long format
    long_data <- merged %>%
      pivot_longer(
        cols = c(outcome_e6, outcome_e7),
        names_to = "timepoint",
        values_to = "outcome_value",
        names_prefix = "outcome_"
      ) %>%
      mutate(
        exam_date = if_else(timepoint == "e6", e6_mri_date, e7_mri_date),
        time = if_else(timepoint == "e6", 0, (e7_mri_date - e6_mri_date) / 365.25)
      )
    
    # Z-score FA outcomes (standardized effect sizes)
    long_data <- long_data %>%
      group_by(timepoint) %>%
      mutate(outcome_value_z = scale(outcome_value)[,1]) %>%
      ungroup() %>%
      mutate(outcome_value = outcome_value_z) %>%
      select(-outcome_value_z)
    
    # Filter to both timepoints
    long_data <- filter_both_timepoints(long_data)
    
    # Scale vBMD
    long_data <- convert_vbmd_scaling_dynamic(long_data, scale_factor)
    
    long_list[[m]] <- long_data
  }
  
  cat(sprintf("  Created long format for %d imputations\n", length(long_list)))
  cat(sprintf("  Final N: %d participants, %d observations\n",
              length(unique(long_list[[1]]$idno)),
              nrow(long_list[[1]])))
  
  return(long_list)
}

################################################################################
# FUNCTION: Run Primary Analysis (Continuous vBMD)
################################################################################

run_primary_analysis <- function(long_list, outcome_name, outcome_type, adjustment_set) {
  
  cat(sprintf("PRIMARY ANALYSIS: %s \n", toupper(outcome_name)))
  
  # Build formula
  formula_str <- paste("outcome_value ~", paste(adjustment_set, collapse = " + "),
                       "+ (1 | idno)")
  
  cat("  Formula:", formula_str, "\n\n")
  
  # Fit models on each imputation
  models <- list()
  vif_list <- list()  # NEW: Store VIF results
  
  for (m in 1:10) {
    
    model <- lmer(
      as.formula(formula_str),
      data = long_list[[m]],
      weights = long_list[[m]]$ipw_weight,  # Explicit reference to weights
      REML = FALSE
    )
    
    models[[m]] <- model
    
    # NEW: Calculate VIF for this model
    vif_list[[m]] <- calculate_vif_lmer(model, paste0("primary_imp_", m))
  }
  
  cat("\n  Fitted models on all 10 imputations\n")
  
  # NEW: Pool VIF across imputations
  pooled_vif <- pool_vif_across_imputations(vif_list, "primary_analysis")
  
  cat("\n  VIF Results (Primary Analysis):\n")
  if (nrow(pooled_vif) > 0) {
    print(pooled_vif %>% select(predictor, mean_VIF, VIF_status), n = 20)
    cat(sprintf("\n  Maximum VIF: %.2f (%s)\n\n", 
                max(pooled_vif$mean_VIF, na.rm = TRUE), 
                pooled_vif$predictor[which.max(pooled_vif$mean_VIF)]))
  }
  
  # Pool results using Rubin's Rules
  pooled <- pool_lmer_results(models, "vbmd_time_interaction")
  
  return(list(pooled_results = pooled, vif_results = pooled_vif))  # MODIFIED: Return both
}

################################################################################
# FUNCTION: Pool Mixed-Effects Model Results (Rubin's Rules)
################################################################################

pool_lmer_results <- function(models, analysis_type) {
  
  # Extract fixed effects from each model
  coef_list <- list()
  vcov_list <- list()
  
  for (m in 1:10) {
    coef_list[[m]] <- fixef(models[[m]])
    vcov_list[[m]] <- as.matrix(vcov(models[[m]]))
  }
  
  # Pool using Rubin's Rules
  # Q_bar = mean of estimates
  # U_bar = mean of within-imputation variances
  # B = between-imputation variance
  # T = U_bar + (1 + 1/M) * B
  
  M <- 10
  param_names <- names(coef_list[[1]])
  
  pooled_results <- data.frame()
  
  for (param in param_names) {
    
    # Extract estimates and SEs
    estimates <- sapply(coef_list, function(x) x[param])
    ses <- sapply(vcov_list, function(x) sqrt(x[param, param]))
    
    # Rubin's Rules
    Q_bar <- mean(estimates)
    U_bar <- mean(ses^2)
    B <- var(estimates)
    T <- U_bar + (1 + 1/M) * B
    pooled_se <- sqrt(T)
    
    # Degrees of freedom
    lambda <- (1 + 1/M) * B / T
    nu_old <- (M - 1) / lambda^2
    nu_obs <- 1000  # Large sample approximation
    nu <- (nu_old * nu_obs) / (nu_old + nu_obs)
    
    # Test statistic and p-value
    t_stat <- Q_bar / pooled_se
    p_value <- 2 * pt(-abs(t_stat), df = nu)
    
    # Confidence interval
    t_crit <- qt(0.975, df = nu)
    ci_lower <- Q_bar - t_crit * pooled_se
    ci_upper <- Q_bar + t_crit * pooled_se
    
    # Add to results
    pooled_results <- rbind(pooled_results, data.frame(
      parameter = param,
      estimate = Q_bar,
      se = pooled_se,
      ci_lower = ci_lower,
      ci_upper = ci_upper,
      t_stat = t_stat,
      p_value = p_value,
      df = nu
    ))
  }
  
  return(pooled_results)
}

################################################################################
# FUNCTION: Run Quartile Analysis (Dose-Response)
################################################################################

run_quartile_analysis <- function(long_list, outcome_name, outcome_type, adjustment_set) {
  
  cat(sprintf("QUARTILE ANALYSIS: %s \n", toupper(outcome_name)))
  
  # Replace continuous vBMD with quartiles in adjustment set
  adj_quartile <- adjustment_set
  adj_quartile <- adj_quartile[!grepl("e6_mean_v_bmd_scaled", adj_quartile)]
  adj_quartile <- c("e6_mean_vbmd_quartile", "time", "e6_mean_vbmd_quartile:time", 
                    adj_quartile[!grepl("time|e6_mean_v_bmd_scaled", adj_quartile)])
  
  formula_str <- paste("outcome_value ~", paste(adj_quartile, collapse = " + "),
                       "+ (1 | idno)")
  
  # Fit models on each imputation
  models <- list()
  vif_list <- list()  # NEW: Store VIF results
  
  for (m in 1:10) {
    cat(sprintf("  Fitting quartile model on imputation %d...\n", m))
    
    # DIAGNOSTIC: Show what variables we have
    if (m == 1) {
      cat(sprintf("    Variables in long_list[[1]]: %s\n", 
                  paste(names(long_list[[m]])[1:min(30, length(names(long_list[[m]])))], collapse=", ")))
      if ("e6_mean_vbmd_quartile" %in% names(long_list[[m]])) {
        cat(sprintf("    Quartile variable found: class=%s\n", class(long_list[[m]]$e6_mean_vbmd_quartile)))
        if (is.factor(long_list[[m]]$e6_mean_vbmd_quartile)) {
          cat(sprintf("    Quartile levels: %s\n", paste(levels(long_list[[m]]$e6_mean_vbmd_quartile), collapse=", ")))
        }
        cat(sprintf("    First 10 values: %s\n", paste(head(long_list[[m]]$e6_mean_vbmd_quartile, 10), collapse=", ")))
      } else {
        cat("    Quartile variable NOT found!\n")
      }
    }
    
    # Check if quartile variable exists
    if (!"e6_mean_vbmd_quartile" %in% names(long_list[[m]])) {
      stop("Quartile variable 'e6_mean_vbmd_quartile' not found in data. ",
           "This should have been created by apply_outcome_specific_subgroup_indicators()")
    }
    
    # Ensure quartile is properly formatted
    if (!is.factor(long_list[[m]]$e6_mean_vbmd_quartile)) {
      long_list[[m]]$e6_mean_vbmd_quartile <- factor(long_list[[m]]$e6_mean_vbmd_quartile)
    }
    
    # Check current levels
    quartile_levels <- levels(long_list[[m]]$e6_mean_vbmd_quartile)
    
    if (m == 1) {
      cat(sprintf("    Current quartile levels: %s\n", paste(quartile_levels, collapse=", ")))
    }
    
    # If levels are wrong, try to fix them
    expected_levels <- c("Q1_Lowest", "Q2", "Q3", "Q4_Highest")
    if (length(quartile_levels) > 0 && !all(expected_levels %in% quartile_levels)) {
      if (m == 1) {
        cat("    Incorrect quartile levels detected - attempting to recode\n")
      }
      
      # Try to recode if they're numeric or have wrong names
      quartile_values <- as.character(long_list[[m]]$e6_mean_vbmd_quartile)
      
      # Recode common patterns
      quartile_values[quartile_values %in% c("1", "Q1")] <- "Q1_Lowest"
      quartile_values[quartile_values %in% c("2", "Q2")] <- "Q2"
      quartile_values[quartile_values %in% c("3", "Q3")] <- "Q3"
      quartile_values[quartile_values %in% c("4", "Q4")] <- "Q4_Highest"
      
      long_list[[m]]$e6_mean_vbmd_quartile <- factor(
        quartile_values,
        levels = expected_levels
      )
      
      if (m == 1) {
        cat(sprintf("    Recoded to: %s\n", 
                    paste(levels(long_list[[m]]$e6_mean_vbmd_quartile), collapse=", ")))
      }
    }
    
    # Now set reference level
    quartile_levels <- levels(long_list[[m]]$e6_mean_vbmd_quartile)
    if ("Q1_Lowest" %in% quartile_levels) {
      long_list[[m]]$e6_mean_vbmd_quartile <- relevel(
        long_list[[m]]$e6_mean_vbmd_quartile,
        ref = "Q1_Lowest"
      )
    } else if (length(quartile_levels) > 0) {
      # Use first available level as reference
      long_list[[m]]$e6_mean_vbmd_quartile <- relevel(
        long_list[[m]]$e6_mean_vbmd_quartile,
        ref = quartile_levels[1]
      )
      if (m == 1) {
        cat(sprintf("    Using '%s' as reference (Q1_Lowest not available)\n", quartile_levels[1]))
      }
    } else {
      stop("No quartile levels found - quartile variable appears to be empty or all NA")
    }
    
    model <- lmer(
      as.formula(formula_str),
      data = long_list[[m]],
      weights = long_list[[m]]$ipw_weight,  # Explicit reference to weights
      REML = FALSE
    )
    
    models[[m]] <- model
    
    # NEW: Calculate VIF for this model
    vif_list[[m]] <- calculate_vif_lmer(model, paste0("quartile_imp_", m))
  }
  
  cat("\n  Fitted quartile models on all 10 imputations\n")
  
  # NEW: Pool VIF across imputations
  pooled_vif <- pool_vif_across_imputations(vif_list, "quartile_analysis")
  
  cat("\n  VIF Results (Quartile Analysis):\n")
  if (nrow(pooled_vif) > 0) {
    print(pooled_vif %>% select(predictor, mean_VIF, VIF_status), n = 20)
    cat(sprintf("\n  Maximum VIF: %.2f (%s)\n\n", 
                max(pooled_vif$mean_VIF, na.rm = TRUE), 
                pooled_vif$predictor[which.max(pooled_vif$mean_VIF)]))
  }
  
  # Pool results
  pooled <- pool_lmer_results(models, "quartile_analysis")
  
  # Extract quartile × time interactions
  int_terms <- pooled[grepl("time.*Q[234]|Q[234].*time", pooled$parameter), ]
  
  return(list(full_results = pooled, interactions = int_terms, vif_results = pooled_vif))  # MODIFIED
}

################################################################################
# FUNCTION: Q4 vs Rest Analysis (High vs Low vBMD)
################################################################################

run_q4_vs_rest_analysis <- function(long_list, outcome_name, outcome_type, adjustment_set) {
  
  cat(sprintf("Q4 vs REST ANALYSIS: %s \n", toupper(outcome_name)))
  cat("Comparing Q4 (Highest vBMD) vs Q1+Q2+Q3 (Lower vBMD)\n\n")
  
  # Create binary variable: Q4 vs Rest
  for (m in 1:10) {
    if ("e6_mean_vbmd_quartile" %in% names(long_list[[m]])) {
      # Ensure it's a factor
      if (!is.factor(long_list[[m]]$e6_mean_vbmd_quartile)) {
        long_list[[m]]$e6_mean_vbmd_quartile <- factor(long_list[[m]]$e6_mean_vbmd_quartile)
      }
      
      # Create binary variable
      long_list[[m]]$vbmd_q4_vs_rest <- factor(
        ifelse(
          as.character(long_list[[m]]$e6_mean_vbmd_quartile) %in% c("Q4_Highest", "Q4", "4"),
          "Q4_Highest",
          "Q1+Q2+Q3"
        ),
        levels = c("Q1+Q2+Q3", "Q4_Highest")
      )
      
      if (m == 1) {
        cat(sprintf("  Created binary variable: %d in Q1+Q2+Q3, %d in Q4_Highest\n",
                    sum(long_list[[m]]$vbmd_q4_vs_rest == "Q1+Q2+Q3", na.rm = TRUE) / 2,  # Divide by 2 for longitudinal
                    sum(long_list[[m]]$vbmd_q4_vs_rest == "Q4_Highest", na.rm = TRUE) / 2))
      }
    } else {
      stop("Quartile variable 'e6_mean_vbmd_quartile' not found in data.")
    }
  }
  
  # Replace continuous vBMD with binary variable in adjustment set
  adj_binary <- adjustment_set
  adj_binary <- adj_binary[!grepl("e6_mean_v_bmd_scaled", adj_binary)]
  adj_binary <- c("vbmd_q4_vs_rest", "time", "vbmd_q4_vs_rest:time", 
                  adj_binary[!grepl("time|e6_mean_v_bmd_scaled", adj_binary)])
  
  formula_str <- paste("outcome_value ~", paste(adj_binary, collapse = " + "),
                       "+ (1 | idno)")
  
  # Fit models on each imputation
  models <- list()
  
  for (m in 1:10) {
    cat(sprintf("  Fitting Q4 vs rest model on imputation %d...\n", m))
    
    tryCatch({
      model <- lmer(
        as.formula(formula_str),
        data = long_list[[m]],
        weights = long_list[[m]]$ipw_weight,
        REML = FALSE
      )
      models[[m]] <- model
    }, error = function(e) {
      cat(sprintf("    Model %d failed: %s\n", m, e$message))
    })
  }
  
  cat(sprintf("\n  Successfully fit %d/%d models\n\n", length(models), 10))
  
  if (length(models) < 3) {
    cat("  Too few successful models for pooling\n")
    return(NULL)
  }
  
  # Pool results
  pooled <- pool_lmer_results(models, "Q4_vs_rest")
  
  # Extract key results for Q4 effect
  q4_main <- pooled[pooled$parameter == "vbmd_q4_vs_restQ4_Highest", ]
  time_main <- pooled[pooled$parameter == "time", ]
  interaction <- pooled[grepl("vbmd_q4_vs_restQ4_Highest:time", pooled$parameter), ]
  
  # Create summary table
  summary_df <- data.frame(
    comparison = "Q4 (Highest) vs Q1+Q2+Q3 (Lower)",
    n_participants_q123 = sum(long_list[[1]]$vbmd_q4_vs_rest[long_list[[1]]$time == 0] == "Q1+Q2+Q3", na.rm = TRUE),
    n_participants_q4 = sum(long_list[[1]]$vbmd_q4_vs_rest[long_list[[1]]$time == 0] == "Q4_Highest", na.rm = TRUE),
    vbmd_main_est = q4_main$estimate,
    vbmd_main_se = q4_main$se,
    vbmd_main_p = q4_main$p_value,
    time_main_est = time_main$estimate,
    time_main_se = time_main$se,
    time_main_p = time_main$p_value,
    interaction_est = interaction$estimate,
    interaction_se = interaction$se,
    interaction_ci_lower = interaction$ci_lower,
    interaction_ci_upper = interaction$ci_upper,
    interaction_p = interaction$p_value,
    stringsAsFactors = FALSE
  )
  
  # Interpretation
  cat("Q4 vs REST RESULTS \n")
  cat(sprintf("  Q1+Q2+Q3 (Lower): n=%d participants\n", summary_df$n_participants_q123))
  cat(sprintf("  Q4 (Highest):     n=%d participants\n\n", summary_df$n_participants_q4))
  
  cat("  Main effect (Q4 vs Q1+Q2+Q3):\n")
  cat(sprintf("    β = %.4f, SE = %.4f, p = %.4f\n\n",
              summary_df$vbmd_main_est,
              summary_df$vbmd_main_se,
              summary_df$vbmd_main_p))
  
  cat("  Interaction (Q4 vs Q1+Q2+Q3 × Time):\n")
  cat(sprintf("    β = %.4f, SE = %.4f, p = %.4f\n",
              summary_df$interaction_est,
              summary_df$interaction_se,
              summary_df$interaction_p))
  cat(sprintf("    95%% CI: [%.4f, %.4f]\n\n",
              summary_df$interaction_ci_lower,
              summary_df$interaction_ci_upper))
  
  if (summary_df$interaction_p < 0.05) {
    if (summary_df$interaction_est > 0) {
      cat("  Q4 (highest vBMD) associated with SLOWER outcome decline over time\n\n")
    } else {
      cat("  Q4 (highest vBMD) associated with FASTER outcome decline over time\n\n")
    }
  } else {
    cat("  ○ No significant difference in rate of change between Q4 and Q1+Q2+Q3\n\n")
  }
  
  return(list(
    full_results = pooled,
    summary = summary_df
  ))
}

################################################################################
# FUNCTION: Run Subgroup Analysis (Stratified)
################################################################################

run_subgroup_analysis <- function(long_list, outcome_name, outcome_type, adjustment_set) {
  
  cat(sprintf("SUBGROUP ANALYSIS: %s \n", toupper(outcome_name)))
  
  # Define subgroups to analyze
  subgroups <- list(
    list(var = "age_high", levels = c(0, 1), 
         labels = c("Younger", "Older"), name = "Age"),
    list(var = "gender1", levels = c(0, 1), 
         labels = c("Women", "Men"), name = "Sex"),
    list(var = "race1c", levels = NULL,  # Will use factor levels
         labels = NULL, name = "Race"),
    list(var = "apoe_carrier", levels = c(0, 1),
         labels = c("Non-carrier", "Carrier"), name = "APOE"),
    list(var = "waist_high", levels = c(0, 1),
         labels = c("Lower Waist", "Higher Waist"), name = "Waist"),
    list(var = "hdl_low", levels = c(0, 1),
         labels = c("Higher HDL", "Lower HDL"), name = "HDL"),
    list(var = "trig_high", levels = c(0, 1),
         labels = c("Lower Trig", "Higher Trig"), name = "Triglycerides"),
    list(var = "dm_3lev", levels = NULL,  # Will use factor levels
         labels = NULL, name = "Diabetes (3-level)"),
    list(var = "htn6c", levels = c(0, 1),
         labels = c("No HTN", "HTN"), name = "Hypertension"),
    list(var = "smoking_3lev", levels = NULL,  # Will use factor levels
         labels = NULL, name = "Smoking")
  )
  
  all_results <- list()
  
  for (subgroup in subgroups) {
    
    cat(sprintf("\n─── Subgroup: %s\n", subgroup$name))
    
    # Check if variable exists
    if (!subgroup$var %in% names(long_list[[1]])) {
      cat(sprintf("  Variable %s not found, skipping\n", subgroup$var))
      next
    }
    
    # Get levels
    if (is.null(subgroup$levels)) {
      # Factor variable - get actual levels
      levels_to_use <- levels(factor(long_list[[1]][[subgroup$var]]))
      labels_to_use <- levels_to_use
    } else {
      levels_to_use <- subgroup$levels
      labels_to_use <- subgroup$labels
    }
    
    # Fit models for each stratum
    for (i in seq_along(levels_to_use)) {
      
      level_val <- levels_to_use[i]
      level_label <- labels_to_use[i]
      
      cat(sprintf("  Stratum: %s\n", level_label))
      
      # Fit models on each imputation
      models_stratum <- list()
      
      for (m in 1:10) {
        
        # Filter to stratum (based on ORIGINAL data indicators)
        if (is.factor(long_list[[m]][[subgroup$var]])) {
          data_stratum <- long_list[[m]][
            !is.na(long_list[[m]][[subgroup$var]]) & 
            long_list[[m]][[subgroup$var]] == level_val, 
          ]
        } else {
          data_stratum <- long_list[[m]][
            !is.na(long_list[[m]][[subgroup$var]]) & 
            long_list[[m]][[subgroup$var]] == level_val, 
          ]
        }
        
        # Skip if too few observations
        if (nrow(data_stratum) < 100) {
          cat(sprintf("    Imputation %d: N=%d (too small, skipping)\n", m, nrow(data_stratum)))
          next
        }
        
        # Build formula (remove subgroup variable from covariates)
        adj_stratum <- adjustment_set[!grepl(subgroup$var, adjustment_set)]
        
        # Special handling for diabetes: remove dm_3lev when stratifying by it
        if (subgroup$var == "dm_3lev") {
          adj_stratum <- adj_stratum[!grepl("dm_3lev", adj_stratum)]
        }
        
        formula_str <- paste("outcome_value ~", paste(adj_stratum, collapse = " + "),
                             "+ (1 | idno)")
        
        tryCatch({
          model <- lmer(
            as.formula(formula_str),
            data = data_stratum,
            weights = data_stratum$ipw_weight,  # Explicit reference to weights
            REML = FALSE
          )
          models_stratum[[m]] <- model
        }, error = function(e) {
          err_msg <- substr(as.character(e$message), 1, 80)
          cat(sprintf("    Imputation %d: FAILED - %s\n", m, err_msg))
        }, warning = function(w) {
          # Still try to save model even with warnings
          tryCatch({
            model <- suppressWarnings(lmer(
              as.formula(formula_str),
              data = data_stratum,
              weights = data_stratum$ipw_weight,
              REML = FALSE
            ))
            models_stratum[[m]] <<- model
          }, error = function(e) {
            # If it truly fails, skip it
          })
        })
      }
      
      # Pool results if we have enough successful models
      n_successful <- length(models_stratum)
      
      if (n_successful >= 3) {  # Lowered from 5 to 3
        pooled <- pool_lmer_results(models_stratum, paste0("subgroup_", subgroup$name))
        
        # Extract key results
        int_row <- pooled[grepl("e6_mean_v_bmd_scaled:time", pooled$parameter), ]
        vbmd_row <- pooled[pooled$parameter == "e6_mean_v_bmd_scaled", ]
        time_row <- pooled[pooled$parameter == "time", ]
        
        # Get sample sizes
        n_ids <- length(unique(long_list[[1]][
          !is.na(long_list[[1]][[subgroup$var]]) & 
          long_list[[1]][[subgroup$var]] == level_val, 
        ]$idno))
        
        result <- data.frame(
          outcome = outcome_name,
          subgroup = subgroup$name,
          stratum = level_label,
          n_ids = n_ids,
          vbmd_est = vbmd_row$estimate,
          vbmd_se = vbmd_row$se,
          vbmd_p = vbmd_row$p_value,
          time_est = time_row$estimate,
          time_se = time_row$se,
          time_p = time_row$p_value,
          int_est = int_row$estimate,
          int_se = int_row$se,
          int_ci_lower = int_row$ci_lower,
          int_ci_upper = int_row$ci_upper,
          int_p = int_row$p_value
        )
        
        all_results[[paste(subgroup$name, level_label, sep = "_")]] <- result
        
        cat(sprintf("    β=%0.4f, SE=%0.4f, p=%0.4f (n=%d, %d successful models)\n",
                    int_row$estimate, int_row$se, int_row$p_value, n_ids, n_successful))
      } else {
        # Not enough successful models
        n_ids <- length(unique(long_list[[1]][
          !is.na(long_list[[1]][[subgroup$var]]) & 
          long_list[[1]][[subgroup$var]] == level_val, 
        ]$idno))
        
        cat(sprintf("    Stratum skipped: Only %d/%d models converged (need ≥3) [n=%d]\n",
                    n_successful, 10, n_ids))
      }
    }
  }
  
  # Combine all results
  if (length(all_results) > 0) {
    results_df <- do.call(rbind, all_results)
    rownames(results_df) <- NULL
    return(results_df)
  } else {
    return(NULL)
  }
}

################################################################################
# FUNCTION: Run Three-Way Interaction Analysis
################################################################################

run_threeway_analysis <- function(long_list, outcome_name, outcome_type, adjustment_set) {
  
  cat(sprintf("THREE-WAY INTERACTION ANALYSIS: %s \n", toupper(outcome_name)))
  
  # Define modifiers to test
  modifiers <- list(
    list(var = "age_high", name = "Age"),
    list(var = "gender1", name = "Sex"),
    list(var = "apoe_carrier", name = "APOE"),
    list(var = "waist_high", name = "Waist"),
    list(var = "hdl_low", name = "HDL"),
    list(var = "trig_high", name = "Triglycerides"),
    list(var = "dm_3lev", name = "Diabetes (3-level)"),
    list(var = "htn6c", name = "Hypertension")
  )
  
  all_results <- list()
  
  for (modifier in modifiers) {
    
    cat(sprintf("\n─── Modifier: %s\n", modifier$name))
    
    # Check if variable exists
    if (!modifier$var %in% names(long_list[[1]])) {
      cat(sprintf("  Variable %s not found, skipping\n", modifier$var))
      next
    }
    
    # Build three-way interaction formula
    adj_threeway <- adjustment_set
    
    # Special handling for diabetes: remove dm_3lev from covariates when used as modifier
    if (modifier$var == "dm_3lev") {
      adj_threeway <- adj_threeway[!grepl("dm_3lev", adj_threeway)]
    }
    
    # Add three-way interaction term
    threeway_term <- paste0("e6_mean_v_bmd_scaled:time:", modifier$var)
    
    # Also need two-way terms
    twoway_terms <- c(
      paste0("e6_mean_v_bmd_scaled:", modifier$var),
      paste0("time:", modifier$var)
    )
    
    # Main effect of modifier (if not already in adjustment set)
    if (!modifier$var %in% adj_threeway) {
      adj_threeway <- c(adj_threeway, modifier$var)
    }
    
    formula_str <- paste("outcome_value ~",
                         paste(c(adj_threeway, twoway_terms, threeway_term), 
                               collapse = " + "),
                         "+ (1 | idno)")
    
    # Fit models on each imputation
    models_threeway <- list()
    
    for (m in 1:10) {
      
      # Filter to non-missing modifier
      data_complete <- long_list[[m]][!is.na(long_list[[m]][[modifier$var]]), ]
      
      if (nrow(data_complete) < 100) {
        cat(sprintf("  Imputation %d: Insufficient data\n", m))
        next
      }
      
      tryCatch({
        model <- lmer(
          as.formula(formula_str),
          data = data_complete,
          weights = data_complete$ipw_weight,  # Explicit reference to weights
          REML = FALSE
        )
        models_threeway[[m]] <- model
      }, error = function(e) {
        cat(sprintf("  Imputation %d: Model failed\n", m))
      })
    }
    
    # Pool results
    if (length(models_threeway) >= 5) {
      pooled <- pool_lmer_results(models_threeway, paste0("threeway_", modifier$name))
      
      # Extract three-way interaction
      threeway_row <- pooled[grepl(threeway_term, pooled$parameter, fixed = TRUE), ]
      
      if (nrow(threeway_row) > 0) {
        result <- data.frame(
          outcome = outcome_name,
          modifier = modifier$name,
          threeway_est = threeway_row$estimate,
          threeway_se = threeway_row$se,
          threeway_ci_lower = threeway_row$ci_lower,
          threeway_ci_upper = threeway_row$ci_upper,
          threeway_p = threeway_row$p_value
        )
        
        all_results[[modifier$name]] <- result
        
        cat(sprintf("  Three-way β=%0.5f, SE=%0.5f, p=%0.4f\n",
                    threeway_row$estimate, threeway_row$se, threeway_row$p_value))
      }
    }
  }
  
  # Combine results
  if (length(all_results) > 0) {
    results_df <- do.call(rbind, all_results)
    rownames(results_df) <- NULL
    return(results_df)
  } else {
    return(NULL)
  }
}

################################################################################
# FUNCTION: Run Sensitivity Analysis - Complete Case
################################################################################

run_sensitivity_complete_case <- function(long_list, outcome_name, outcome_type, adjustment_set) {
  
  cat(sprintf("SENSITIVITY: COMPLETE CASE - %s \n", toupper(outcome_name)))
  
  # CRITICAL: Complete case should use ORIGINAL pre-imputation data,
  # not imputed data (which has no missing values by definition!)
  
  # Get participant IDs from current analysis
  analysis_ids <- unique(long_list[[1]]$idno)
  
  # Load ORIGINAL baseline data (pre-imputation)
  baseline_orig <- read_csv(file.path(DATA_DIR, "dataset1_baseline_clinical.csv"), show_col_types = FALSE) %>%
    filter(idno %in% analysis_ids)
  
  cat(sprintf("  Loaded %d participants from original baseline\n", nrow(baseline_orig)))
  
  # Load BMD data (not imputed)
  bmd_orig <- read_csv(file.path(DATA_DIR, "dataset7_bmd.csv"), show_col_types = FALSE) %>%
    filter(idno %in% analysis_ids) %>%
    select(idno, e6_mean_v_bmd)
  
  # Merge BMD
  baseline_orig <- baseline_orig %>%
    left_join(bmd_orig, by = "idno")
  
  # For WMH outcomes, also need ICV from brain imaging dataset
  if (outcome_type == "wmh" && any(grepl("e6_icv", adjustment_set))) {
    cat("  Loading ICV from brain imaging dataset...\n")
    icv_data <- read_csv(file.path(DATA_DIR, "dataset3_brain_roi_volumes.csv"), show_col_types = FALSE) %>%
      filter(idno %in% analysis_ids) %>%
      select(idno, e6_icv)
    
    baseline_orig <- baseline_orig %>%
      left_join(icv_data, by = "idno")
    
    cat(sprintf("  Loaded ICV for %d participants\n", sum(!is.na(baseline_orig$e6_icv))))
  }
  
  # Identify BASE covariates to check (not scaled/transformed versions, not interactions)
  # Remove the scaled/z-scored/log versions - check the BASE variables
  base_covariates <- adjustment_set[!grepl(":", adjustment_set)]
  base_covariates <- base_covariates[!base_covariates %in% c("e6_mean_v_bmd_scaled", "time")]
  
  # Map to original variable names (remove _z suffix)
  original_vars <- base_covariates
  original_vars <- gsub("_z$", "", original_vars)
  
  # Don't add vBMD here - will add separately
  # Remove duplicates
  original_vars <- unique(original_vars)
  
  # Add vBMD
  vars_to_check <- c(original_vars, "e6_mean_v_bmd")
  
  # Check which variables exist in baseline data
  vars_in_data <- vars_to_check[vars_to_check %in% names(baseline_orig)]
  missing_vars <- vars_to_check[!vars_to_check %in% names(baseline_orig)]
  
  if (length(missing_vars) > 0) {
    cat(sprintf("  Variables not in baseline: %s\n", paste(missing_vars, collapse=", ")))
  }
  
  cat(sprintf("\n  Checking completeness for %d variables:\n", length(vars_in_data)))
  
  # Show missingness for each variable
  cat("\n  Missingness by variable:\n")
  for (var in vars_in_data) {
    n_missing <- sum(is.na(baseline_orig[[var]]))
    n_total <- nrow(baseline_orig)
    pct_missing <- round(100 * n_missing / n_total, 1)
    if (n_missing > 0) {
      cat(sprintf("    %s: %d missing (%.1f%%)\n", var, n_missing, pct_missing))
    }
  }
  
  # Find participants with complete data on all variables
  complete_rows <- complete.cases(baseline_orig[, vars_in_data])
  n_complete_rows <- sum(complete_rows)
  complete_ids <- baseline_orig$idno[complete_rows]
  
  cat(sprintf("\n  Rows with complete data: %d out of %d\n", n_complete_rows, nrow(baseline_orig)))
  
  # Filter long_list to only complete case participants
  data_cc <- long_list[[1]] %>%
    filter(idno %in% complete_ids)
  
  n_original <- length(unique(long_list[[1]]$idno))
  n_cc <- length(unique(data_cc$idno))
  
  cat(sprintf("\n  Original: %d participants\n", n_original))
  cat(sprintf("  Complete case: %d participants (%d excluded)\n", 
              n_cc, n_original - n_cc))
  cat(sprintf("  Exclusion rate: %.1f%%\n", 100 * (n_original - n_cc) / n_original))
  
  if (n_cc < 100) {
    cat("  Insufficient complete cases\n")
    return(NULL)
  }
  
  # Build formula
  formula_str <- paste("outcome_value ~", paste(adjustment_set, collapse = " + "),
                       "+ (1 | idno)")
  
  # Fit model (unweighted for complete case)
  model_cc <- lmer(
    as.formula(formula_str),
    data = data_cc,
    REML = FALSE
  )
  
  # Extract results using lmerTest for proper t-tests with df approximation
  model_summary <- summary(model_cc)
  coef_table <- coef(model_summary)
  
  results <- data.frame(
    parameter = rownames(coef_table),
    estimate = coef_table[, "Estimate"],
    se = coef_table[, "Std. Error"],
    df = coef_table[, "df"],  # Degrees of freedom from Satterthwaite approximation
    t_value = coef_table[, "t value"],
    p_value = coef_table[, "Pr(>|t|)"],  # Proper t-test p-values
    ci_lower = coef_table[, "Estimate"] - 1.96 * coef_table[, "Std. Error"],
    ci_upper = coef_table[, "Estimate"] + 1.96 * coef_table[, "Std. Error"]
  )
  
  rownames(results) <- NULL
  
  # Filter to only key coefficients (vBMD, time, vBMD×time)
  key_params <- c("e6_mean_v_bmd_scaled", "time", "e6_mean_v_bmd_scaled:time")
  results <- results %>%
    filter(parameter %in% key_params)
  
  cat("  Complete case analysis done (showing only vBMD, time, vBMD×time)\n")
  
  # Return both results and sample size
  return(list(
    results = results,
    n_cc = n_cc
  ))
}

################################################################################
# FUNCTION: Run Sensitivity Analysis - Unweighted
################################################################################

run_sensitivity_unweighted <- function(long_list, outcome_name, outcome_type, adjustment_set) {
  
  cat(sprintf("SENSITIVITY: UNWEIGHTED - %s \n", toupper(outcome_name)))
  
  # Fit models WITHOUT IPW weights
  formula_str <- paste("outcome_value ~", paste(adjustment_set, collapse = " + "),
                       "+ (1 | idno)")
  
  models_unweighted <- list()
  
  for (m in 1:10) {
    cat(sprintf("  Fitting unweighted model on imputation %d...\n", m))
    
    model <- lmer(
      as.formula(formula_str),
      data = long_list[[m]],
      REML = FALSE  # No weights
    )
    
    models_unweighted[[m]] <- model
  }
  
  cat("\n  Fitted unweighted models on all 10 imputations\n")
  
  # Pool results
  pooled <- pool_lmer_results(models_unweighted, "unweighted_sensitivity")
  
  # Filter to only key coefficients (vBMD, time, vBMD×time)
  key_params <- c("e6_mean_v_bmd_scaled", "time", "e6_mean_v_bmd_scaled:time")
  pooled <- pooled %>%
    filter(parameter %in% key_params)
  
  cat("  Unweighted analysis done (showing only vBMD, time, vBMD×time)\n")
  
  return(pooled)
}

################################################################################
# FUNCTION: Create Forest Plot for Subgroups
################################################################################

create_forest_plot <- function(subgroup_results, outcome_name, output_path) {
  
  if (is.null(subgroup_results) || nrow(subgroup_results) == 0) {
    cat("  No subgroup results to plot\n")
    return(NULL)
  }
  
  # Prepare data for plotting
  plot_data <- subgroup_results %>%
    mutate(
      label = paste(subgroup, stratum, sep = ": "),
      significant = int_p < 0.05
    )
  
  # Create forest plot
  p <- ggplot(plot_data, aes(x = int_est, y = label)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
    geom_errorbarh(aes(xmin = int_ci_lower, xmax = int_ci_upper, color = significant),
                   height = 0.3, size = 1) +
    geom_point(aes(color = significant), size = 3) +
    scale_color_manual(values = c("FALSE" = "gray50", "TRUE" = "red")) +
    labs(
      title = paste("Subgroup Analysis:", outcome_name),
      subtitle = "vBMD × Time Interaction Effect",
      x = "β coefficient (95% CI)",
      y = "Subgroup"
    ) +
    theme_minimal() +
    theme(
      legend.position = "none",
      panel.grid.major.y = element_line(color = "gray90"),
      panel.grid.minor = element_blank()
    )
  
  # Save plot
  ggsave(output_path, p, width = 10, height = 8, dpi = 300)
  
  cat(sprintf("  Forest plot saved: %s\n", output_path))
  
  return(p)
}

################################################################################
# FUNCTION: Create Simplified Summary of Key Coefficients
################################################################################

create_key_coefficients_summary <- function(results_df, analysis_name) {
  
  # Extract just the three key parameters
  key_params <- c("e6_mean_v_bmd_scaled", "time", "e6_mean_v_bmd_scaled:time")
  
  summary <- results_df %>%
    filter(parameter %in% key_params) %>%
    mutate(
      Parameter = case_when(
        parameter == "e6_mean_v_bmd_scaled" ~ "vBMD",
        parameter == "time" ~ "Time",
        parameter == "e6_mean_v_bmd_scaled:time" ~ "vBMD × Time",
        TRUE ~ parameter
      ),
      Estimate = estimate,
      `CI Lower` = ci_lower,
      `CI Upper` = ci_upper,
      `P-value` = p_value,
      Analysis = analysis_name
    ) %>%
    select(Analysis, Parameter, Estimate, `CI Lower`, `CI Upper`, `P-value`)
  
  return(summary)
}

################################################################################
# FUNCTION: Generate Comprehensive Excel Output
################################################################################

generate_excel_output <- function(outcome_name, outcome_type, all_results, subgroup_cutoffs, output_path) {
  
  cat(sprintf("GENERATING EXCEL OUTPUT: %s \n", toupper(outcome_name)))
  
  # HANDLE NEW PRIMARY RESULTS STRUCTURE
  # Primary now returns list(pooled_results, vif_results)
  # Extract pooled_results for backward compatibility with rest of function
  if (!is.null(all_results$primary) && is.list(all_results$primary) && 
      "pooled_results" %in% names(all_results$primary)) {
    primary_pooled <- all_results$primary$pooled_results
    primary_vif <- all_results$primary$vif_results
  } else if (!is.null(all_results$primary)) {
    # Backward compatibility
    primary_pooled <- all_results$primary
    primary_vif <- NULL
  } else {
    primary_pooled <- NULL
    primary_vif <- NULL
  }
  
  # Create workbook
  wb <- createWorkbook()
  
  # Define styles
  headerStyle <- createStyle(
    fontSize = 11,
    fontColour = "#FFFFFF",
    halign = "center",
    valign = "center",
    textDecoration = "bold",
    fgFill = "#4F81BD",
    border = "TopBottomLeftRight",
    borderColour = "#4F81BD"
  )
  
  significantStyle <- createStyle(
    fontColour = "#C00000",
    textDecoration = "bold"
  )
  
  numberStyle <- createStyle(numFmt = "0.0000")
  pvalueStyle <- createStyle(numFmt = "0.0000")
  
  #═══════════════════════════════════════════════════════════════════════
  # SHEET 1: PRIMARY RESULTS
  #═══════════════════════════════════════════════════════════════════════
  
  if (!is.null(primary_pooled)) {
    
    primary_df <- primary_pooled %>%
      mutate(
        outcome = outcome_name,
        analysis = "Primary (IPW)",
        n_ids = all_results$sample_sizes$n_primary
      ) %>%
      select(outcome, analysis, n_ids, everything())
    
    addWorksheet(wb, "1_Primary")
    writeData(wb, "1_Primary", primary_df)
    addStyle(wb, "1_Primary", headerStyle, rows = 1, cols = 1:ncol(primary_df), gridExpand = TRUE)
    freezePane(wb, "1_Primary", firstRow = TRUE)
    setColWidths(wb, "1_Primary", cols = 1:ncol(primary_df), widths = "auto")
    
    # Highlight significant p-values
    sig_rows <- which(primary_df$p_value < 0.05) + 1
    if (length(sig_rows) > 0) {
      addStyle(wb, "1_Primary", significantStyle, rows = sig_rows, 
               cols = which(names(primary_df) == "p_value"), gridExpand = TRUE)
    }
    
    cat("  Sheet 1: Primary Results\n")
  }
  
  #═══════════════════════════════════════════════════════════════════════
  # SHEET 2: PRIMARY RESULTS - SIGNIFICANT ONLY
  #═══════════════════════════════════════════════════════════════════════
  
  if (!is.null(primary_pooled)) {
    
    sig_primary <- primary_df %>%
      filter(p_value < 0.05)
    
    if (nrow(sig_primary) > 0) {
      addWorksheet(wb, "1A_Primary_Significant")
      writeData(wb, "1A_Primary_Significant", sig_primary)
      addStyle(wb, "1A_Primary_Significant", headerStyle, rows = 1, 
               cols = 1:ncol(sig_primary), gridExpand = TRUE)
      freezePane(wb, "1A_Primary_Significant", firstRow = TRUE)
      setColWidths(wb, "1A_Primary_Significant", cols = 1:ncol(sig_primary), widths = "auto")
      
      cat("  Sheet 1A: Significant Primary Results\n")
    }
    
    #═══════════════════════════════════════════════════════════════════════
    # SHEET 1B: PRIMARY KEY COEFFICIENTS (SIMPLIFIED)
    #═══════════════════════════════════════════════════════════════════════
    
    primary_summary <- create_key_coefficients_summary(primary_pooled, "Primary (IPW)")
    primary_summary <- primary_summary %>%
      mutate(
        outcome = outcome_name,
        n_ids = all_results$sample_sizes$n_primary
      ) %>%
      select(outcome, n_ids, everything())
    
    addWorksheet(wb, "1B_Primary_KeyCoefficients")
    writeData(wb, "1B_Primary_KeyCoefficients", primary_summary)
    addStyle(wb, "1B_Primary_KeyCoefficients", headerStyle, rows = 1,
             cols = 1:ncol(primary_summary), gridExpand = TRUE)
    freezePane(wb, "1B_Primary_KeyCoefficients", firstRow = TRUE)
    setColWidths(wb, "1B_Primary_KeyCoefficients", cols = 1:ncol(primary_summary), widths = "auto")
    
    # Highlight significant p-values
    sig_rows <- which(primary_summary$`P-value` < 0.05) + 1
    if (length(sig_rows) > 0) {
      addStyle(wb, "1B_Primary_KeyCoefficients", significantStyle, rows = sig_rows,
               cols = which(names(primary_summary) == "P-value"), gridExpand = TRUE)
    }
    
    cat("  Sheet 1B: Primary Key Coefficients\n")
  }
  
  #═══════════════════════════════════════════════════════════════════════
  # SHEET 3: SENSITIVITY - COMPLETE CASE
  #═══════════════════════════════════════════════════════════════════════
  
  if (!is.null(all_results$sensitivity_cc)) {
    
    cc_df <- all_results$sensitivity_cc %>%
      mutate(
        outcome = outcome_name,
        analysis = "Complete Case",
        n_ids = all_results$sample_sizes$n_cc
      ) %>%
      select(outcome, analysis, n_ids, everything())
    
    addWorksheet(wb, "2_Sensitivity_CC")
    writeData(wb, "2_Sensitivity_CC", cc_df)
    addStyle(wb, "2_Sensitivity_CC", headerStyle, rows = 1, cols = 1:ncol(cc_df), gridExpand = TRUE)
    freezePane(wb, "2_Sensitivity_CC", firstRow = TRUE)
    setColWidths(wb, "2_Sensitivity_CC", cols = 1:ncol(cc_df), widths = "auto")
    
    cat("  Sheet 2: Sensitivity - Complete Case (key coefficients only)\n")
  }
  
  #═══════════════════════════════════════════════════════════════════════
  # SHEET 4: SENSITIVITY - UNWEIGHTED
  #═══════════════════════════════════════════════════════════════════════
  
  if (!is.null(all_results$sensitivity_unweighted)) {
    
    unw_df <- all_results$sensitivity_unweighted %>%
      mutate(
        outcome = outcome_name,
        analysis = "Unweighted",
        n_ids = all_results$sample_sizes$n_primary
      ) %>%
      select(outcome, analysis, n_ids, everything())
    
    addWorksheet(wb, "3_Sensitivity_Unweighted")
    writeData(wb, "3_Sensitivity_Unweighted", unw_df)
    addStyle(wb, "3_Sensitivity_Unweighted", headerStyle, rows = 1, 
             cols = 1:ncol(unw_df), gridExpand = TRUE)
    freezePane(wb, "3_Sensitivity_Unweighted", firstRow = TRUE)
    setColWidths(wb, "3_Sensitivity_Unweighted", cols = 1:ncol(unw_df), widths = "auto")
    
    cat("  Sheet 3: Sensitivity - Unweighted (key coefficients only)\n")
  }
  
  #═══════════════════════════════════════════════════════════════════════
  # SHEET 4: QUARTILE ANALYSIS
  #═══════════════════════════════════════════════════════════════════════
  
  if (!is.null(all_results$quartiles)) {
    
    # Sheet 4: Full quartile results (all parameters)
    full_quart_df <- all_results$quartiles$full_results %>%
      mutate(
        outcome = outcome_name,
        n_ids = all_results$sample_sizes$n_primary
      ) %>%
      select(outcome, n_ids, everything())
    
    addWorksheet(wb, "4_Quartiles_Full")
    writeData(wb, "4_Quartiles_Full", full_quart_df)
    addStyle(wb, "4_Quartiles_Full", headerStyle, rows = 1, 
             cols = 1:ncol(full_quart_df), gridExpand = TRUE)
    freezePane(wb, "4_Quartiles_Full", firstRow = TRUE)
    setColWidths(wb, "4_Quartiles_Full", cols = 1:ncol(full_quart_df), widths = "auto")
    
    # Highlight significant p-values
    sig_rows <- which(full_quart_df$p_value < 0.05) + 1
    if (length(sig_rows) > 0) {
      addStyle(wb, "4_Quartiles_Full", significantStyle, rows = sig_rows,
               cols = which(names(full_quart_df) == "p_value"), gridExpand = TRUE)
    }
    
    cat("  Sheet 4: Quartile Analysis (Full)\n")
    
    # Sheet 4A: Quartile × Time interactions only (simplified)
    quart_int_df <- all_results$quartiles$interactions %>%
      mutate(
        outcome = outcome_name,
        n_ids = all_results$sample_sizes$n_primary
      ) %>%
      select(outcome, n_ids, everything())
    
    addWorksheet(wb, "4A_Quartiles_Interactions")
    writeData(wb, "4A_Quartiles_Interactions", quart_int_df)
    addStyle(wb, "4A_Quartiles_Interactions", headerStyle, rows = 1, 
             cols = 1:ncol(quart_int_df), gridExpand = TRUE)
    freezePane(wb, "4A_Quartiles_Interactions", firstRow = TRUE)
    setColWidths(wb, "4A_Quartiles_Interactions", cols = 1:ncol(quart_int_df), widths = "auto")
    
    # Highlight significant interactions
    sig_rows <- which(quart_int_df$p_value < 0.05) + 1
    if (length(sig_rows) > 0) {
      addStyle(wb, "4A_Quartiles_Interactions", significantStyle, rows = sig_rows,
               cols = which(names(quart_int_df) == "p_value"), gridExpand = TRUE)
    }
    
    cat("  Sheet 4A: Quartile Interactions Only\n")
  }
  
  #═══════════════════════════════════════════════════════════════════════
  # SHEET 4B: Q4 vs REST ANALYSIS (High vs Low vBMD)
  #═══════════════════════════════════════════════════════════════════════
  
  if (!is.null(all_results$q4_vs_rest)) {
    
    # Add summary sheet with interpretation
    q4_summary <- all_results$q4_vs_rest$summary %>%
      mutate(
        outcome = outcome_name,
        interpretation = case_when(
          interaction_p < 0.05 & interaction_est > 0 ~ 
            "Q4 (highest vBMD) shows slower decline over time (protective)",
          interaction_p < 0.05 & interaction_est < 0 ~ 
            "Q4 (highest vBMD) shows faster decline over time",
          TRUE ~ "No significant difference in rate of change between groups"
        )
      ) %>%
      select(outcome, comparison, n_participants_q123, n_participants_q4, everything())
    
    addWorksheet(wb, "4B_Q4_vs_Rest")
    writeData(wb, "4B_Q4_vs_Rest", q4_summary)
    addStyle(wb, "4B_Q4_vs_Rest", headerStyle, rows = 1, 
             cols = 1:ncol(q4_summary), gridExpand = TRUE)
    freezePane(wb, "4B_Q4_vs_Rest", firstRow = TRUE)
    setColWidths(wb, "4B_Q4_vs_Rest", cols = 1:ncol(q4_summary), widths = "auto")
    
    # Highlight significant interaction p-value
    if (q4_summary$interaction_p < 0.05) {
      addStyle(wb, "4B_Q4_vs_Rest", significantStyle, rows = 2,
               cols = which(names(q4_summary) == "interaction_p"), gridExpand = TRUE)
    }
    
    cat("  Sheet 4B: Q4 vs Rest (High vs Low vBMD)\n")
  }
  
  #═══════════════════════════════════════════════════════════════════════
  # SHEET 5: SUBGROUP ANALYSIS
  #═══════════════════════════════════════════════════════════════════════
  
  if (!is.null(all_results$subgroups)) {
    
    addWorksheet(wb, "5_Subgroups")
    writeData(wb, "5_Subgroups", all_results$subgroups)
    addStyle(wb, "5_Subgroups", headerStyle, rows = 1, 
             cols = 1:ncol(all_results$subgroups), gridExpand = TRUE)
    freezePane(wb, "5_Subgroups", firstRow = TRUE)
    setColWidths(wb, "5_Subgroups", cols = 1:ncol(all_results$subgroups), widths = "auto")
    
    # Highlight significant interactions
    sig_rows <- which(all_results$subgroups$int_p < 0.05) + 1
    if (length(sig_rows) > 0) {
      addStyle(wb, "5_Subgroups", significantStyle, rows = sig_rows,
               cols = which(names(all_results$subgroups) == "int_p"), gridExpand = TRUE)
    }
    
    cat("  Sheet 5: Subgroup Analysis\n")
  }
  
  #═══════════════════════════════════════════════════════════════════════
  # SHEET 5A: SUBGROUPS - SIGNIFICANT ONLY
  #═══════════════════════════════════════════════════════════════════════
  
  if (!is.null(all_results$subgroups)) {
    
    sig_subgroups <- all_results$subgroups %>%
      filter(int_p < 0.05 | vbmd_p < 0.05 | time_p < 0.05)
    
    if (nrow(sig_subgroups) > 0) {
      addWorksheet(wb, "5A_Subgroups_Significant")
      writeData(wb, "5A_Subgroups_Significant", sig_subgroups)
      addStyle(wb, "5A_Subgroups_Significant", headerStyle, rows = 1,
               cols = 1:ncol(sig_subgroups), gridExpand = TRUE)
      freezePane(wb, "5A_Subgroups_Significant", firstRow = TRUE)
      setColWidths(wb, "5A_Subgroups_Significant", cols = 1:ncol(sig_subgroups), widths = "auto")
      
      cat("  Sheet 5A: Significant Subgroup Results\n")
    }
  }
  
  #═══════════════════════════════════════════════════════════════════════
  # SHEET 6: THREE-WAY INTERACTIONS
  #═══════════════════════════════════════════════════════════════════════
  
  if (!is.null(all_results$threeway)) {
    
    addWorksheet(wb, "6_ThreeWay")
    writeData(wb, "6_ThreeWay", all_results$threeway)
    addStyle(wb, "6_ThreeWay", headerStyle, rows = 1,
             cols = 1:ncol(all_results$threeway), gridExpand = TRUE)
    freezePane(wb, "6_ThreeWay", firstRow = TRUE)
    setColWidths(wb, "6_ThreeWay", cols = 1:ncol(all_results$threeway), widths = "auto")
    
    # Highlight significant three-way interactions
    sig_rows <- which(all_results$threeway$threeway_p < 0.05) + 1
    if (length(sig_rows) > 0) {
      addStyle(wb, "6_ThreeWay", significantStyle, rows = sig_rows,
               cols = which(names(all_results$threeway) == "threeway_p"), gridExpand = TRUE)
    }
    
    cat("  Sheet 6: Three-Way Interactions\n")
  }
  
  #═══════════════════════════════════════════════════════════════════════
  #═══════════════════════════════════════════════════════════════════════
  # SHEET 7: INTERPRETATION GUIDE
  #═══════════════════════════════════════════════════════════════════════
  
  interpretation <- data.frame(
    Topic = c(
      "vBMD Scaling",
      "",
      "Outcome Transformations",
      "",
      "",
      "",
      "Interpretation",
      "",
      "",
      "",
      "Sample Size Reporting",
      "",
      "",
      "Subgroup Analysis",
      "",
      "",
      "",
      "",
      "",
      "",
      ""
    ),
    Description = c(
      sprintf("Current: %s (%.2f mg/cm²)", VBMD_SCALE_NAME, VBMD_SCALE_FACTOR),
      "All effect sizes are per this scaling factor",
      paste("COGNITIVE:", ifelse(outcome_type == "cognitive", 
                                  ifelse(outcome_name == "casi", "log-transformed", "raw scale"),
                                  "N/A")),
      paste("WMH:", ifelse(outcome_type == "wmh", "log-transformed volumes", "N/A")),
      paste("FA:", ifelse(outcome_type == "fa", "z-scored (standardized)", "N/A")),
      "",
      "vBMD main effect: Cross-sectional association at baseline",
      "Time main effect: Overall rate of change (all participants)",
      "vBMD × time interaction: Differential rate of change by vBMD level",
      "",
      "ALWAYS report n_ids (unique participants), NOT n_obs",
      "n_obs = total observations (includes repeated measures)",
      "Example: n_obs=2000 means ~1000 participants with 2 timepoints each",
      "",
      "CRITICAL: Median splits calculated SEPARATELY for each outcome",
      "Based on participants actually included in that outcome's analysis",
      "Applied to RAW values from original baseline data (not imputed)",
      "Missing in original data = excluded from that subgroup analysis",
      "",
      "E > 2.0: Strong evidence (robust to unmeasured confounding)",
      "E 1.5-2.0: Moderate evidence",
      "E < 1.5: Weak evidence (vulnerable to confounding)"
    )
  )
  
  addWorksheet(wb, "8_Interpretation")
  writeData(wb, "8_Interpretation", interpretation)
  addStyle(wb, "8_Interpretation", headerStyle, rows = 1, cols = 1:2, gridExpand = TRUE)
  freezePane(wb, "8_Interpretation", firstRow = TRUE)
  setColWidths(wb, "8_Interpretation", cols = 1:2, widths = c(30, 80))
  
  cat("  Sheet 8: Interpretation Guide\n")
  
  #═══════════════════════════════════════════════════════════════════════
  # SHEET 8A: CUTOFF VALUES (QUARTILES & MEDIANS)
  #═══════════════════════════════════════════════════════════════════════
  
  cutoff_data <- data.frame(
    Variable = character(),
    Type = character(),
    Value = character(),
    Notes = character(),
    stringsAsFactors = FALSE
  )
  
  # vBMD Quartiles
  if (!is.null(subgroup_cutoffs$vbmd_quartile_breaks)) {
    q_breaks <- subgroup_cutoffs$vbmd_quartile_breaks
    cutoff_data <- rbind(cutoff_data, data.frame(
      Variable = "vBMD Quartiles",
      Type = "Q1 Cutpoint (25th percentile)",
      Value = sprintf("%.1f mg/cm²", q_breaks[2]),
      Notes = sprintf("Q1: %.1f - %.1f mg/cm²", q_breaks[1], q_breaks[2])
    ))
    cutoff_data <- rbind(cutoff_data, data.frame(
      Variable = "",
      Type = "Q2 Cutpoint (50th percentile / Median)",
      Value = sprintf("%.1f mg/cm²", q_breaks[3]),
      Notes = sprintf("Q2: %.1f - %.1f mg/cm²", q_breaks[2], q_breaks[3])
    ))
    cutoff_data <- rbind(cutoff_data, data.frame(
      Variable = "",
      Type = "Q3 Cutpoint (75th percentile)",
      Value = sprintf("%.1f mg/cm²", q_breaks[4]),
      Notes = sprintf("Q3: %.1f - %.1f mg/cm²", q_breaks[3], q_breaks[4])
    ))
    cutoff_data <- rbind(cutoff_data, data.frame(
      Variable = "",
      Type = "Range",
      Value = sprintf("%.1f - %.1f mg/cm²", q_breaks[1], q_breaks[5]),
      Notes = sprintf("Q4: %.1f - %.1f mg/cm²", q_breaks[4], q_breaks[5])
    ))
  }
  
  # Median splits for subgroups
  if (!is.null(subgroup_cutoffs$bmi_median)) {
    cutoff_data <- rbind(cutoff_data, data.frame(
      Variable = "BMI",
      Type = "Median (overall)",
      Value = sprintf("%.2f kg/m²", subgroup_cutoffs$bmi_median),
      Notes = sprintf("n=%d with data", subgroup_cutoffs$bmi_n_with_data)
    ))
  }
  
  if (!is.null(subgroup_cutoffs$trig_median)) {
    cutoff_data <- rbind(cutoff_data, data.frame(
      Variable = "Triglycerides",
      Type = "Median (overall)",
      Value = sprintf("%.1f mg/dL", subgroup_cutoffs$trig_median),
      Notes = sprintf("n=%d with data", subgroup_cutoffs$trig_n_with_data)
    ))
  }
  
  if (!is.null(subgroup_cutoffs$hdl_median_women)) {
    cutoff_data <- rbind(cutoff_data, data.frame(
      Variable = "HDL",
      Type = "Median (women)",
      Value = sprintf("%.1f mg/dL", subgroup_cutoffs$hdl_median_women),
      Notes = sprintf("n=%d women with data", subgroup_cutoffs$hdl_n_women)
    ))
    cutoff_data <- rbind(cutoff_data, data.frame(
      Variable = "",
      Type = "Median (men)",
      Value = sprintf("%.1f mg/dL", subgroup_cutoffs$hdl_median_men),
      Notes = sprintf("n=%d men with data", subgroup_cutoffs$hdl_n_men)
    ))
  }
  
  if (!is.null(subgroup_cutoffs$waist_median_women)) {
    cutoff_data <- rbind(cutoff_data, data.frame(
      Variable = "Waist Circumference",
      Type = "Median (women)",
      Value = sprintf("%.1f cm", subgroup_cutoffs$waist_median_women),
      Notes = sprintf("n=%d women with data", subgroup_cutoffs$waist_n_women)
    ))
    cutoff_data <- rbind(cutoff_data, data.frame(
      Variable = "",
      Type = "Median (men)",
      Value = sprintf("%.1f cm", subgroup_cutoffs$waist_median_men),
      Notes = sprintf("n=%d men with data", subgroup_cutoffs$waist_n_men)
    ))
  }
  
  if (!is.null(subgroup_cutoffs$age_median)) {
    cutoff_data <- rbind(cutoff_data, data.frame(
      Variable = "Age",
      Type = "Median (overall)",
      Value = sprintf("%.1f years", subgroup_cutoffs$age_median),
      Notes = sprintf("n=%d with data", subgroup_cutoffs$age_n_with_data)
    ))
  }
  
  # Add important notes
  cutoff_data <- rbind(cutoff_data, data.frame(
    Variable = "",
    Type = "",
    Value = "",
    Notes = ""
  ))
  cutoff_data <- rbind(cutoff_data, data.frame(
    Variable = "IMPORTANT",
    Type = "Outcome-Specific",
    Value = "YES",
    Notes = "All cutoffs calculated from THIS outcome's analysis sample"
  ))
  cutoff_data <- rbind(cutoff_data, data.frame(
    Variable = "",
    Type = "Based on",
    Value = "Original data",
    Notes = "Cutoffs from pre-imputation baseline data"
  ))
  cutoff_data <- rbind(cutoff_data, data.frame(
    Variable = "",
    Type = "Applied to",
    Value = "Raw values",
    Notes = "Applied to original (non-imputed) baseline values"
  ))
  
  addWorksheet(wb, "8A_Cutoff_Values")
  writeData(wb, "8A_Cutoff_Values", cutoff_data)
  addStyle(wb, "8A_Cutoff_Values", headerStyle, rows = 1,
           cols = 1:ncol(cutoff_data), gridExpand = TRUE)
  freezePane(wb, "8A_Cutoff_Values", firstRow = TRUE)
  setColWidths(wb, "8A_Cutoff_Values", cols = 1:ncol(cutoff_data), 
               widths = c(20, 35, 20, 40))
  
  cat("  Sheet 8A: Cutoff Values\n")
  
  #═══════════════════════════════════════════════════════════════════════
  # SHEET 9: COLUMN DESCRIPTIONS
  #═══════════════════════════════════════════════════════════════════════
  
  columns <- data.frame(
    Column = c(
      "outcome", "analysis", "n_ids", "n_obs",
      "parameter", "estimate", "se", "ci_lower", "ci_upper",
      "t_stat", "p_value", "df",
      "vbmd_est", "vbmd_se", "vbmd_p",
      "time_est", "time_se", "time_p",
      "int_est", "int_se", "int_ci_lower", "int_ci_upper", "int_p",
      "subgroup", "stratum",
      "modifier", "threeway_est", "threeway_p"
    ),
    Description = c(
      "Outcome variable name",
      "Analysis type (Primary, Sensitivity, etc.)",
      "Number of unique participants (TRUE sample size)",
      "Total observations (includes repeated measures)",
      "Model parameter name",
      "Point estimate (β coefficient)",
      "Standard error",
      "95% CI lower bound",
      "95% CI upper bound",
      "t-statistic",
      "p-value (two-sided)",
      "Degrees of freedom",
      "vBMD main effect estimate",
      "vBMD main effect SE",
      "vBMD main effect p-value",
      "Time main effect estimate",
      "Time main effect SE",
      "Time main effect p-value",
      "Interaction effect estimate (vBMD × time)",
      "Interaction effect SE",
      "Interaction 95% CI lower",
      "Interaction 95% CI upper",
      "Interaction p-value",
      "Subgroup variable name",
      "Subgroup stratum level",
      "Effect modifier variable",
      "Three-way interaction estimate",
      "Three-way interaction p-value"
    )
  )
  
  addWorksheet(wb, "9_Column_Descriptions")
  writeData(wb, "9_Column_Descriptions", columns)
  addStyle(wb, "9_Column_Descriptions", headerStyle, rows = 1, cols = 1:2, gridExpand = TRUE)
  freezePane(wb, "9_Column_Descriptions", firstRow = TRUE)
  setColWidths(wb, "9_Column_Descriptions", cols = 1:2, widths = c(25, 70))
  
  cat("  Sheet 9: Column Descriptions\n")
  
  #═══════════════════════════════════════════════════════════════════════
  # SHEET 10: SUMMARY
  #═══════════════════════════════════════════════════════════════════════
  
  summary_df <- data.frame(
    Item = c(
      "Outcome",
      "Outcome Type",
      "vBMD Scaling",
      "Sample Size (Primary)",
      "Sample Size (Complete Case)",
      "Number of Imputations",
      "IPW Applied",
      "ICV Adjusted",
      "Number of Covariates",
      "",
      "Primary Analysis",
      "Quartile Analysis",
      "Subgroup Analysis",
      "Three-Way Interactions",
      "Sensitivity - Complete Case",
      "Sensitivity - Unweighted",
    ),
    Value = c(
      outcome_name,
      outcome_type,
      VBMD_SCALE_NAME,
      ifelse(!is.null(all_results$sample_sizes$n_primary), 
             all_results$sample_sizes$n_primary, "N/A"),
      ifelse(!is.null(all_results$sample_sizes$n_cc),
             all_results$sample_sizes$n_cc, "N/A"),
      "10",
      "Yes",
      ifelse(outcome_type == "wmh", "Yes", "No"),
      ifelse(outcome_type == "wmh", "21", "20"),
      "",
      ifelse(!is.null(all_results$primary), "Done", "Skipped"),
      ifelse(!is.null(all_results$quartiles), "Done", "Skipped"),
      ifelse(!is.null(all_results$subgroups), 
             paste0("Done: ", nrow(all_results$subgroups), " strata"), "Skipped"),
      ifelse(!is.null(all_results$threeway),
             paste0("Done: ", nrow(all_results$threeway), " modifiers"), "Skipped"),
      ifelse(!is.null(all_results$sensitivity_cc), "Done", "Skipped"),
      ifelse(!is.null(all_results$sensitivity_unweighted), "Done", "Skipped"),
    )
  )
  
  addWorksheet(wb, "10_Summary")
  writeData(wb, "10_Summary", summary_df)
  addStyle(wb, "10_Summary", headerStyle, rows = 1, cols = 1:2, gridExpand = TRUE)
  freezePane(wb, "10_Summary", firstRow = TRUE)
  setColWidths(wb, "10_Summary", cols = 1:2, widths = c(35, 50))
  
  cat("  Sheet 10: Summary\n")
  
  #═══════════════════════════════════════════════════════════════════════
  # NEW: VIF SHEETS
  #═══════════════════════════════════════════════════════════════════════
  
  if (!is.null(all_results$vif_summary)) {
    
    # SHEET 11: VIF SUMMARY
    if (!is.null(all_results$vif_summary$summary) && nrow(all_results$vif_summary$summary) > 0) {
      
      vif_summary_sheet <- all_results$vif_summary$summary %>%
        mutate(outcome = outcome_name) %>%
        select(outcome, everything())
      
      addWorksheet(wb, "11_VIF_Summary")
      writeData(wb, "11_VIF_Summary", vif_summary_sheet)
      addStyle(wb, "11_VIF_Summary", headerStyle, rows = 1, 
               cols = 1:ncol(vif_summary_sheet), gridExpand = TRUE)
      freezePane(wb, "11_VIF_Summary", firstRow = TRUE)
      setColWidths(wb, "11_VIF_Summary", cols = 1:ncol(vif_summary_sheet), widths = "auto")
      
      # Highlight high VIF values (>10)
      if ("max_VIF" %in% names(vif_summary_sheet)) {
        high_vif_rows <- which(vif_summary_sheet$max_VIF > 10) + 1
        if (length(high_vif_rows) > 0) {
          addStyle(wb, "11_VIF_Summary", significantStyle, rows = high_vif_rows,
                   cols = which(names(vif_summary_sheet) == "max_VIF"), gridExpand = TRUE)
        }
      }
      
      cat("  Sheet 11: VIF Summary\n")
    }
    
    # SHEET 12: VIF DETAILED
    if (!is.null(all_results$vif_summary$detailed) && nrow(all_results$vif_summary$detailed) > 0) {
      
      vif_detailed_sheet <- all_results$vif_summary$detailed %>%
        mutate(outcome = outcome_name) %>%
        select(outcome, everything()) %>%
        arrange(desc(mean_VIF))
      
      addWorksheet(wb, "12_VIF_Detailed")
      writeData(wb, "12_VIF_Detailed", vif_detailed_sheet)
      addStyle(wb, "12_VIF_Detailed", headerStyle, rows = 1,
               cols = 1:ncol(vif_detailed_sheet), gridExpand = TRUE)
      freezePane(wb, "12_VIF_Detailed", firstRow = TRUE)
      setColWidths(wb, "12_VIF_Detailed", cols = 1:ncol(vif_detailed_sheet), widths = "auto")
      
      # Highlight high VIF values (>10)
      if ("mean_VIF" %in% names(vif_detailed_sheet)) {
        high_vif_rows <- which(vif_detailed_sheet$mean_VIF > 10) + 1
        if (length(high_vif_rows) > 0) {
          addStyle(wb, "12_VIF_Detailed", significantStyle, rows = high_vif_rows,
                   cols = which(names(vif_detailed_sheet) == "mean_VIF"), gridExpand = TRUE)
        }
      }
      
      cat("  Sheet 12: VIF Detailed\n")
    }
    
    # SHEET 13: VIF INTERPRETATION
    vif_notes <- data.frame(
      Topic = c(
        "What is VIF?",
        "",
        "Interpretation Guidelines",
        "",
        "",
        "",
        "For This Analysis",
        "",
        "",
        "",
        "Technical Notes",
        "",
        ""
      ),
      Explanation = c(
        "VIF (Variance Inflation Factor) measures multicollinearity among predictors in regression models",
        "",
        "VIF < 5: Low multicollinearity (acceptable)",
        "VIF 5-10: Moderate multicollinearity (caution advised)",
        "VIF > 10: High multicollinearity (concerning, may need to address)",
        "",
        paste0("Overall Maximum VIF: ", sprintf("%.2f", all_results$vif_summary$overall_max_vif)),
        paste0("Predictor with max VIF: ", all_results$vif_summary$overall_max_predictor),
        paste0("Analysis type: ", all_results$vif_summary$overall_max_analysis),
        "",
        "VIF calculated separately for each of 10 imputed datasets",
        "Reported VIF is the mean across imputations",
        "For categorical predictors, GVIF (Generalized VIF) is shown"
      )
    )
    
    addWorksheet(wb, "13_VIF_Notes")
    writeData(wb, "13_VIF_Notes", vif_notes)
    addStyle(wb, "13_VIF_Notes", headerStyle, rows = 1, cols = 1:2, gridExpand = TRUE)
    freezePane(wb, "13_VIF_Notes", firstRow = TRUE)
    setColWidths(wb, "13_VIF_Notes", cols = 1:2, widths = c(30, 70))
    
    cat("  Sheet 13: VIF Interpretation Notes\n")
  }
  
  # Save workbook
  saveWorkbook(wb, output_path, overwrite = TRUE)
  
  cat(sprintf("\n  Excel file saved: %s\n", output_path))
  cat(sprintf("  Total sheets: %d\n\n", length(names(wb))))
  
  return(wb)
}

################################################################################
# MASTER FUNCTION: Run Complete Analysis for One Outcome
################################################################################

run_complete_analysis <- function(outcome_name, outcome_type, imputed_list, scale_factor) {
  
  cat(sprintf("\nANALYZING: %s\n", toupper(outcome_name)))
  
  # Initialize results storage
  all_results <- list()
  all_results$sample_sizes <- list()
  
  #═══════════════════════════════════════════════════════════════════════
  # STEP 1: CREATE LONG FORMAT DATA (to know which participants are included)
  #═══════════════════════════════════════════════════════════════════════
  
  cat("\nSTEP 1: CREATING LONG FORMAT DATA \n")
  
  if (outcome_type == "cognitive") {
    long_list <- create_long_cognitive(outcome_name, imputed_list, scale_factor)
    adjustment_set <- adjustment_set_cognitive
  } else if (outcome_type == "wmh") {
    long_list <- create_long_wmh(outcome_name, imputed_list, scale_factor)
    adjustment_set <- adjustment_set_wmh
  } else if (outcome_type == "fa") {
    long_list <- create_long_fa(outcome_name, imputed_list, scale_factor)
    adjustment_set <- adjustment_set_fa
  } else {
    stop(sprintf("Unknown outcome type: %s", outcome_type))
  }
  
  # Store sample sizes
  all_results$sample_sizes$n_primary <- length(unique(long_list[[1]]$idno))
  all_results$sample_sizes$n_obs <- nrow(long_list[[1]])
  
  cat(sprintf("\n  Long format created: %d participants, %d observations\n",
              all_results$sample_sizes$n_primary, 
              all_results$sample_sizes$n_obs))
  
  #═══════════════════════════════════════════════════════════════════════
  # STEP 2: CALCULATE OUTCOME-SPECIFIC SUBGROUP CUTOFFS
  #═══════════════════════════════════════════════════════════════════════
  
  # Get participant IDs in THIS analysis
  participant_ids <- unique(long_list[[1]]$idno)
  
  # Calculate medians from ORIGINAL data for THESE participants only
  subgroup_cutoffs <- calculate_outcome_specific_cutoffs(participant_ids, outcome_name)
  
  # Apply to long format data
  long_list <- apply_outcome_specific_subgroup_indicators(long_list, subgroup_cutoffs, outcome_name)
  
  #═══════════════════════════════════════════════════════════════════════
  # STEP 3: PRIMARY ANALYSIS
  #═══════════════════════════════════════════════════════════════════════
  
  tryCatch({
    all_results$primary <- run_primary_analysis(
      long_list, outcome_name, outcome_type, adjustment_set
    )
    cat("  Primary analysis complete\n")
  }, error = function(e) {
    cat(sprintf("  Primary analysis failed: %s\n", e$message))
    all_results$primary <- NULL
  })
  
  #═══════════════════════════════════════════════════════════════════════
  # STEP 4: QUARTILE ANALYSIS
  #═══════════════════════════════════════════════════════════════════════
  
  tryCatch({
    all_results$quartiles <- run_quartile_analysis(
      long_list, outcome_name, outcome_type, adjustment_set
    )
    cat("  Quartile analysis complete\n")
  }, error = function(e) {
    cat(sprintf("  Quartile analysis failed: %s\n", e$message))
    all_results$quartiles <- NULL
  })
  
  #═══════════════════════════════════════════════════════════════════════
  # STEP 4B: Q4 vs REST ANALYSIS (High vs Low vBMD)
  #═══════════════════════════════════════════════════════════════════════
  
  tryCatch({
    all_results$q4_vs_rest <- run_q4_vs_rest_analysis(
      long_list, outcome_name, outcome_type, adjustment_set
    )
    cat("  Q4 vs rest analysis complete\n")
  }, error = function(e) {
    cat(sprintf("  Q4 vs rest analysis failed: %s\n", e$message))
    all_results$q4_vs_rest <- NULL
  })
  
  #═══════════════════════════════════════════════════════════════════════
  # STEP 5: SUBGROUP ANALYSIS
  #═══════════════════════════════════════════════════════════════════════
  
  tryCatch({
    all_results$subgroups <- run_subgroup_analysis(
      long_list, outcome_name, outcome_type, adjustment_set
    )
    cat("  Subgroup analysis complete\n")
  }, error = function(e) {
    cat(sprintf("  Subgroup analysis failed: %s\n", e$message))
    all_results$subgroups <- NULL
  })
  
  #═══════════════════════════════════════════════════════════════════════
  # STEP 6: THREE-WAY INTERACTION ANALYSIS
  #═══════════════════════════════════════════════════════════════════════
  
  tryCatch({
    all_results$threeway <- run_threeway_analysis(
      long_list, outcome_name, outcome_type, adjustment_set
    )
    cat("  Three-way interaction analysis complete\n")
  }, error = function(e) {
    cat(sprintf("  Three-way analysis failed: %s\n", e$message))
    all_results$threeway <- NULL
  })
  
  #═══════════════════════════════════════════════════════════════════════
  # STEP 7: SENSITIVITY ANALYSIS - COMPLETE CASE
  #═══════════════════════════════════════════════════════════════════════
  
  tryCatch({
    cc_results <- run_sensitivity_complete_case(
      long_list, outcome_name, outcome_type, adjustment_set
    )
    
    if (!is.null(cc_results)) {
      all_results$sensitivity_cc <- cc_results$results
      all_results$sample_sizes$n_cc <- cc_results$n_cc  # Use the correct n_cc from the function
      cat("  Complete case sensitivity analysis complete\n")
    }
  }, error = function(e) {
    cat(sprintf("  Complete case analysis failed: %s\n", e$message))
    all_results$sensitivity_cc <- NULL
  })
  
  #═══════════════════════════════════════════════════════════════════════
  # STEP 8: SENSITIVITY ANALYSIS - UNWEIGHTED
  #═══════════════════════════════════════════════════════════════════════
  
  tryCatch({
    all_results$sensitivity_unweighted <- run_sensitivity_unweighted(
      long_list, outcome_name, outcome_type, adjustment_set
    )
    cat("  Unweighted sensitivity analysis complete\n")
  }, error = function(e) {
    cat(sprintf("  Unweighted analysis failed: %s\n", e$message))
    all_results$sensitivity_unweighted <- NULL
  })
  
  #═══════════════════════════════════════════════════════════════════════
  # STEP 9A: COLLECT AND SUMMARIZE VIF RESULTS
  #═══════════════════════════════════════════════════════════════════════
  
  tryCatch({
    cat("\nCOLLECTING VIF RESULTS \n")
    
    # Collect VIF from all analyses
    vif_collection <- list()
    
    if (!is.null(all_results$primary) && is.list(all_results$primary) && 
        "vif_results" %in% names(all_results$primary)) {
      vif_collection$primary <- all_results$primary$vif_results
    }
    
    if (!is.null(all_results$quartiles) && is.list(all_results$quartiles) && 
        "vif_results" %in% names(all_results$quartiles)) {
      vif_collection$quartile <- all_results$quartiles$vif_results
    }
    
    # Create VIF summary if we have any VIF results
    if (length(vif_collection) > 0) {
      all_results$vif_summary <- create_vif_summary(vif_collection, outcome_name)
      cat("  VIF summary created\n")
    } else {
      cat("  No VIF results available\n")
      all_results$vif_summary <- NULL
    }
    
  }, error = function(e) {
    cat(sprintf("  VIF collection failed: %s\n", e$message))
    all_results$vif_summary <- NULL
  })
  
  #═══════════════════════════════════════════════════════════════════════
  # STEP 10: CREATE FOREST PLOT
  #═══════════════════════════════════════════════════════════════════════
  
  if (!is.null(all_results$subgroups)) {
    tryCatch({
      plot_path <- sprintf("outputs/unified_analysis/plots/%s_subgroups_forest.png", 
                           outcome_name)
      create_forest_plot(all_results$subgroups, outcome_name, plot_path)
      cat("  Forest plot created\n")
    }, error = function(e) {
      cat(sprintf("  Forest plot failed: %s\n", e$message))
    })
  }
  
  #═══════════════════════════════════════════════════════════════════════
  # STEP 11: GENERATE EXCEL OUTPUT
  #═══════════════════════════════════════════════════════════════════════
  
  output_path <- sprintf("outputs/unified_analysis/%s/%s_COMPLETE_RESULTS.xlsx",
                         outcome_type, outcome_name)
  
  tryCatch({
    generate_excel_output(outcome_name, outcome_type, all_results, subgroup_cutoffs, output_path)
    cat("  Excel output generated\n")
  }, error = function(e) {
    cat(sprintf("  Excel output failed: %s\n", e$message))
  })
  
  #═══════════════════════════════════════════════════════════════════════
  # COMPLETION SUMMARY
  #═══════════════════════════════════════════════════════════════════════
  
  cat(sprintf("COMPLETE: %s\n", toupper(outcome_name)))
  
  cat("\nANALYSES COMPLETED:\n")
  cat(sprintf("  [%s] Primary Analysis\n", 
              ifelse(!is.null(all_results$primary), "Y", "N")))
  cat(sprintf("  [%s] Quartile Analysis\n",
              ifelse(!is.null(all_results$quartiles), "Y", "N")))
  cat(sprintf("  [%s] Subgroup Analysis (%d strata)\n",
              ifelse(!is.null(all_results$subgroups), "Y", "N"),
              ifelse(!is.null(all_results$subgroups), nrow(all_results$subgroups), 0)))
  cat(sprintf("  [%s] Three-Way Interactions\n",
              ifelse(!is.null(all_results$threeway), "Y", "N")))
  cat(sprintf("  [%s] Sensitivity - Complete Case\n",
              ifelse(!is.null(all_results$sensitivity_cc), "Y", "N")))
  cat(sprintf("  [%s] Sensitivity - Unweighted\n",
              ifelse(!is.null(all_results$sensitivity_unweighted), "Y", "N")))
  cat(sprintf("  [%s] Forest Plot\n",
              ifelse(!is.null(all_results$subgroups), "Y", "N")))
  cat(sprintf("  [%s] Excel Output\n", "Y"))
  
  cat(sprintf("\nSAMPLE SIZES:\n"))
  cat(sprintf("  Primary: %d participants\n", all_results$sample_sizes$n_primary))
  if (!is.null(all_results$sample_sizes$n_cc)) {
    cat(sprintf("  Complete Case: %d participants\n", all_results$sample_sizes$n_cc))
  }
  
  cat(sprintf("\nOUTPUT: %s\n\n", output_path))
  
  return(all_results)
}

################################################################################
# FUNCTION: Create Combined Excel for Brain Regions (WMH or FA)
################################################################################

create_combined_brain_excel <- function(master_results, outcome_type) {
  
              toupper(outcome_type)))
  
  # Filter to only this outcome type
  type_results <- master_results[sapply(names(master_results), function(name) {
    grepl(ifelse(outcome_type == "wmh", "^wmh_", "^fa_"), name)
  })]
  
  if (length(type_results) == 0) {
    cat(sprintf("  No %s results found\n", outcome_type))
    return(NULL)
  }
  
  cat(sprintf("  Found %d %s regions\n", length(type_results), outcome_type))
  
  # Create workbook
  wb <- createWorkbook()
  
  # Define styles
  headerStyle <- createStyle(
    fontSize = 11,
    fontColour = "#FFFFFF",
    halign = "center",
    valign = "center",
    textDecoration = "bold",
    fgFill = "#4F81BD",
    border = "TopBottomLeftRight",
    borderColour = "#4F81BD"
  )
  
  significantStyle <- createStyle(
    fontColour = "#C00000",
    textDecoration = "bold"
  )
  
  # Sheet 1: Primary Analysis - All Regions
  cat("  Creating sheet: 1_Primary_AllRegions\n")
  
  primary_all <- data.frame()
  for (region_name in names(type_results)) {
    if (!is.null(type_results[[region_name]]$primary)) {
      region_data <- type_results[[region_name]]$primary %>%
        mutate(
          region = region_name,
          n_ids = type_results[[region_name]]$sample_sizes$n_primary
        ) %>%
        select(region, n_ids, everything())
      
      primary_all <- rbind(primary_all, region_data)
    }
  }
  
  if (nrow(primary_all) > 0) {
    addWorksheet(wb, "1_Primary_AllRegions")
    writeData(wb, "1_Primary_AllRegions", primary_all)
    addStyle(wb, "1_Primary_AllRegions", headerStyle, rows = 1, 
             cols = 1:ncol(primary_all), gridExpand = TRUE)
    freezePane(wb, "1_Primary_AllRegions", firstRow = TRUE)
    setColWidths(wb, "1_Primary_AllRegions", cols = 1:ncol(primary_all), widths = "auto")
    
    # Highlight significant p-values
    sig_rows <- which(primary_all$p_value < 0.05) + 1
    if (length(sig_rows) > 0) {
      addStyle(wb, "1_Primary_AllRegions", significantStyle, rows = sig_rows,
               cols = which(names(primary_all) == "p_value"), gridExpand = TRUE)
    }
  }
  
  # Sheet 2: Primary Key Coefficients - All Regions
  cat("  Creating sheet: 2_Primary_KeyCoef_AllRegions\n")
  
  primary_key_all <- data.frame()
  for (region_name in names(type_results)) {
    if (!is.null(type_results[[region_name]]$primary)) {
      key_params <- c("e6_mean_v_bmd_scaled", "time", "e6_mean_v_bmd_scaled:time")
      
      region_data <- type_results[[region_name]]$primary %>%
        filter(parameter %in% key_params) %>%
        mutate(
          region = region_name,
          n_ids = type_results[[region_name]]$sample_sizes$n_primary,
          Parameter = case_when(
            parameter == "e6_mean_v_bmd_scaled" ~ "vBMD",
            parameter == "time" ~ "Time",
            parameter == "e6_mean_v_bmd_scaled:time" ~ "vBMD × Time",
            TRUE ~ parameter
          )
        ) %>%
        select(region, n_ids, Parameter, estimate, ci_lower, ci_upper, p_value)
      
      primary_key_all <- rbind(primary_key_all, region_data)
    }
  }
  
  if (nrow(primary_key_all) > 0) {
    addWorksheet(wb, "2_Primary_KeyCoef_AllRegions")
    writeData(wb, "2_Primary_KeyCoef_AllRegions", primary_key_all)
    addStyle(wb, "2_Primary_KeyCoef_AllRegions", headerStyle, rows = 1,
             cols = 1:ncol(primary_key_all), gridExpand = TRUE)
    freezePane(wb, "2_Primary_KeyCoef_AllRegions", firstRow = TRUE)
    setColWidths(wb, "2_Primary_KeyCoef_AllRegions", cols = 1:ncol(primary_key_all), 
                 widths = "auto")
    
    # Highlight significant p-values
    sig_rows <- which(primary_key_all$p_value < 0.05) + 1
    if (length(sig_rows) > 0) {
      addStyle(wb, "2_Primary_KeyCoef_AllRegions", significantStyle, rows = sig_rows,
               cols = which(names(primary_key_all) == "p_value"), gridExpand = TRUE)
    }
  }
  
  # Sheet 3: Complete Case - All Regions
  cat("  Creating sheet: 3_CompleteCase_AllRegions\n")
  
  cc_all <- data.frame()
  for (region_name in names(type_results)) {
    if (!is.null(type_results[[region_name]]$sensitivity_cc)) {
      region_data <- type_results[[region_name]]$sensitivity_cc %>%
        mutate(
          region = region_name,
          n_ids = type_results[[region_name]]$sample_sizes$n_cc,
          Parameter = case_when(
            parameter == "e6_mean_v_bmd_scaled" ~ "vBMD",
            parameter == "time" ~ "Time",
            parameter == "e6_mean_v_bmd_scaled:time" ~ "vBMD × Time",
            TRUE ~ parameter
          )
        ) %>%
        select(region, n_ids, Parameter, estimate, se, df, t_value, p_value, ci_lower, ci_upper)
      
      cc_all <- rbind(cc_all, region_data)
    }
  }
  
  if (nrow(cc_all) > 0) {
    addWorksheet(wb, "3_CompleteCase_AllRegions")
    writeData(wb, "3_CompleteCase_AllRegions", cc_all)
    addStyle(wb, "3_CompleteCase_AllRegions", headerStyle, rows = 1,
             cols = 1:ncol(cc_all), gridExpand = TRUE)
    freezePane(wb, "3_CompleteCase_AllRegions", firstRow = TRUE)
    setColWidths(wb, "3_CompleteCase_AllRegions", cols = 1:ncol(cc_all), widths = "auto")
    
    # Highlight significant p-values
    sig_rows <- which(cc_all$p_value < 0.05) + 1
    if (length(sig_rows) > 0) {
      addStyle(wb, "3_CompleteCase_AllRegions", significantStyle, rows = sig_rows,
               cols = which(names(cc_all) == "p_value"), gridExpand = TRUE)
    }
  }
  
  # Sheet 4: Unweighted - All Regions
  cat("  Creating sheet: 4_Unweighted_AllRegions\n")
  
  unw_all <- data.frame()
  for (region_name in names(type_results)) {
    if (!is.null(type_results[[region_name]]$sensitivity_unweighted)) {
      region_data <- type_results[[region_name]]$sensitivity_unweighted %>%
        mutate(
          region = region_name,
          n_ids = type_results[[region_name]]$sample_sizes$n_primary,
          Parameter = case_when(
            parameter == "e6_mean_v_bmd_scaled" ~ "vBMD",
            parameter == "time" ~ "Time",
            parameter == "e6_mean_v_bmd_scaled:time" ~ "vBMD × Time",
            TRUE ~ parameter
          )
        ) %>%
        select(region, n_ids, Parameter, estimate, se, ci_lower, ci_upper, p_value)
      
      unw_all <- rbind(unw_all, region_data)
    }
  }
  
  if (nrow(unw_all) > 0) {
    addWorksheet(wb, "4_Unweighted_AllRegions")
    writeData(wb, "4_Unweighted_AllRegions", unw_all)
    addStyle(wb, "4_Unweighted_AllRegions", headerStyle, rows = 1,
             cols = 1:ncol(unw_all), gridExpand = TRUE)
    freezePane(wb, "4_Unweighted_AllRegions", firstRow = TRUE)
    setColWidths(wb, "4_Unweighted_AllRegions", cols = 1:ncol(unw_all), widths = "auto")
    
    # Highlight significant p-values
    sig_rows <- which(unw_all$p_value < 0.05) + 1
    if (length(sig_rows) > 0) {
      addStyle(wb, "4_Unweighted_AllRegions", significantStyle, rows = sig_rows,
               cols = which(names(unw_all) == "p_value"), gridExpand = TRUE)
    }
  }
  
  # Save workbook
  output_path <- sprintf("outputs/unified_analysis/%s/%s_COMBINED_REGIONS.xlsx",
                         outcome_type, toupper(outcome_type))
  
  saveWorkbook(wb, output_path, overwrite = TRUE)
  
  cat(sprintf("\n  Combined Excel saved: %s\n", output_path))
  cat(sprintf("  Total sheets: %d\n\n", length(names(wb))))
  
  return(wb)
}

################################################################################
# MASTER EXECUTION: RUN ALL OUTCOMES
################################################################################
# Define all outcomes to analyze
outcomes_to_analyze <- list(
  # Cognitive outcomes
  list(name = "gcc", type = "cognitive"),
  list(name = "casi", type = "cognitive"),
  list(name = "dsymscr", type = "cognitive"),
  list(name = "dgtbck", type = "cognitive"),
  list(name = "dgtfor", type = "cognitive"),
  
  # WMH outcomes
  list(name = "wmh_wm", type = "wmh"),
  list(name = "wmh_corpus_callosum", type = "wmh"),
  list(name = "wmh_deep_wm", type = "wmh"),
  list(name = "wmh_frontal_wm", type = "wmh"),
  list(name = "wmh_occipital_wm", type = "wmh"),
  list(name = "wmh_parietal_wm", type = "wmh"),
  list(name = "wmh_temporal_wm", type = "wmh"),
  list(name = "wmh_fornix", type = "wmh"),
  list(name = "wmh_alic", type = "wmh"),
  list(name = "wmh_plic", type = "wmh"),
  
  # FA outcomes - ALL 9 REGIONS
  list(name = "fa_wm", type = "fa"),
  list(name = "fa_frontal", type = "fa"),
  list(name = "fa_occipital", type = "fa"),
  list(name = "fa_parietal", type = "fa"),
  list(name = "fa_temporal", type = "fa"),
  list(name = "fa_corpus_callosum", type = "fa"),
  list(name = "fa_deep", type = "fa"),
  list(name = "fa_alic", type = "fa"),
  list(name = "fa_plic", type = "fa"),
  list(name = "fa_fornix", type = "fa")
)

cat(sprintf("TOTAL OUTCOMES TO ANALYZE: %d\n", length(outcomes_to_analyze)))
cat(sprintf("  • Cognitive: 6 outcomes\n"))
cat(sprintf("  • WMH: 10 outcomes\n"))
cat(sprintf("  • FA: 10 outcomes\n\n"))

# Storage for all results
master_results <- list()

# Run analysis for each outcome
for (i in seq_along(outcomes_to_analyze)) {
  
  outcome <- outcomes_to_analyze[[i]]
  
  cat(sprintf("\n═══════════════════════════════════════════════════════════════════════\n"))
  cat(sprintf("OUTCOME %d of %d\n", i, length(outcomes_to_analyze)))
  cat(sprintf("═══════════════════════════════════════════════════════════════════════\n"))
  
  tryCatch({
    result <- run_complete_analysis(
      outcome_name = outcome$name,
      outcome_type = outcome$type,
      imputed_list = imputed_list,
      scale_factor = VBMD_SCALE_FACTOR
    )
    
    master_results[[outcome$name]] <- result
    
  }, error = function(e) {
    cat(sprintf("\nFAILED: %s\n", outcome$name))
    cat(sprintf("Error: %s\n", e$message))
    cat(sprintf("Call: %s\n\n", deparse(e$call)))
    print(traceback())
    master_results[[outcome$name]] <- list(error = e$message, call = deparse(e$call))
  })
  
  # Pause between outcomes
  Sys.sleep(1)
}

################################################################################
# FINAL SUMMARY
################################################################################
# Count successes and failures
n_success <- sum(sapply(master_results, function(x) is.null(x$error)))
n_failed <- sum(sapply(master_results, function(x) !is.null(x$error)))

cat("EXECUTION SUMMARY \n")
cat(sprintf("Total Outcomes: %d\n", length(outcomes_to_analyze)))
cat(sprintf("  Successful: %d\n", n_success))
cat(sprintf("  Failed: %d\n\n", n_failed))

if (n_failed > 0) {
  cat("FAILED OUTCOMES:\n")
  for (name in names(master_results)) {
    if (!is.null(master_results[[name]]$error)) {
      cat(sprintf("  • %s: %s\n", name, master_results[[name]]$error))
    }
  }
}

################################################################################
# CREATE COMBINED EXCEL FILES FOR BRAIN REGIONS
################################################################################
# Create combined WMH Excel
tryCatch({
  wmh_combined <- create_combined_brain_excel(master_results, "wmh")
}, error = function(e) {
  cat(sprintf("  Failed to create combined WMH Excel: %s\n", e$message))
})

# Create combined FA Excel
tryCatch({
  fa_combined <- create_combined_brain_excel(master_results, "fa")
}, error = function(e) {
  cat(sprintf("  Failed to create combined FA Excel: %s\n", e$message))
})
cat("OUTPUT LOCATIONS \n")
cat("Excel files:\n")
cat("  • outputs/unified_analysis/cognitive/[outcome]_COMPLETE_RESULTS.xlsx\n")
cat("  • outputs/unified_analysis/wmh/[outcome]_COMPLETE_RESULTS.xlsx\n")
cat("  • outputs/unified_analysis/fa/[outcome]_COMPLETE_RESULTS.xlsx\n\n")
cat("Forest plots:\n")
cat("  • outputs/unified_analysis/plots/[outcome]_subgroups_forest.png\n\n")

cat("KEY FEATURES \n")

cat("COVARIATE SETS \n")
cat(sprintf("Cognitive: %d covariates (includes HRT & ostrd6c)\n", 
            length(adjustment_set_cognitive) - 3))
cat(sprintf("WMH: %d covariates (includes ICV, NO HRT/ostrd6c)\n",
            length(adjustment_set_wmh) - 3))
cat(sprintf("FA: %d covariates (NO ICV, NO HRT/ostrd6c)\n\n",
            length(adjustment_set_fa) - 3))

cat("INTERPRETATION NOTES \n")
cat(sprintf("vBMD Scaling: %s (%.2f mg/cm²)\n", 
            VBMD_SCALE_NAME, VBMD_SCALE_FACTOR))
cat("  • Change VBMD_SCALING_CHOICE at line ~49 to adjust\n\n")
cat("Sample Size Reporting:\n")
cat("  • ALWAYS report n_ids (unique participants)\n")
cat("  • n_obs = total observations (2 per participant)\n\n")
cat("Subgroup Analysis:\n")
cat("  • Median splits calculated SEPARATELY for each outcome\n")
cat("  • Based on each outcome's actual analysis sample\n")
cat("  • Applied to RAW values from original data\n")
cat("  • Missing in original = NA for that subgroup\n\n")


################################################################################
# END OF UNIFIED BRAIN ANALYSIS SCRIPT
################################################################################
