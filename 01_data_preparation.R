################################################################################
# MESA vBMD and Brain Outcomes Study
# Script 01: Data Preparation - All Outcomes
#
# Purpose:
#   1. Load 10 multiply imputed datasets from Script 00
#   2. Merge date variables from source datasets
#   3. Create z-scored continuous variables
#   4. Create vBMD quartiles
#   5. Create subgroup variables (age, BMI, HDL, triglycerides, waist, smoking)
#   6. Create long-format files for cognitive outcomes
#
# Input:  outputs/mice/imputed_dataset_m1-m10.csv, datasets/*.csv
# Output: outputs/data_prepared/imputed/*.csv, outputs/data_prepared/long_format/*.csv
#
# Dependencies: tidyverse
################################################################################

library(tidyverse)

# Resolve namespace conflicts
select    <- dplyr::select
filter    <- dplyr::filter
mutate    <- dplyr::mutate
summarise <- dplyr::summarise
arrange   <- dplyr::arrange

# ── Configuration ──────────────────────────────────────────────────────────────
DATA_DIR <- "datasets"

dir.create("outputs/data_prepared/imputed", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/data_prepared/long_format", showWarnings = FALSE, recursive = TRUE)

cat("DATA PREPARATION FOR ALL OUTCOMES\n")

################################################################################
# STEP 1: LOAD IMPUTED DATASETS
################################################################################

cat("STEP 1: Loading imputed datasets...\n")

imputed_list <- list()
for (m in 1:10) {
  file_path <- sprintf("outputs/mice/imputed_dataset_m%d.csv", m)
  if (!file.exists(file_path)) {
    stop(sprintf("ERROR: %s not found. Run Script 00 first.\n", file_path))
  }
  imputed_list[[m]] <- read_csv(file_path, show_col_types = FALSE)
}

cat(sprintf("  Loaded 10 datasets (N=%d each)\n", nrow(imputed_list[[1]])))

################################################################################
# STEP 1B: MERGE DATE VARIABLES FROM SOURCE
################################################################################

cat("\nSTEP 1B: Merging date variables...\n")

baseline_source  <- read_csv(file.path(DATA_DIR, "dataset1_baseline_clinical.csv"),
                             show_col_types = FALSE)
wmh_source       <- read_csv(file.path(DATA_DIR, "dataset5_brain_wmh.csv"),
                             show_col_types = FALSE)

exam6_dates <- baseline_source  %>% select(idno, e16dyc, e17dyc)
mri_dates   <- wmh_source       %>% select(idno, brainmri_tt6c, bmri_tt7c)

for (m in 1:10) {
  date_vars <- c("e16dyc", "e17dyc", "brainmri_tt6c", "bmri_tt7c")
  imputed_list[[m]] <- imputed_list[[m]] %>%
    select(-any_of(date_vars)) %>%
    left_join(exam6_dates, by = "idno") %>%
    left_join(mri_dates, by = "idno")
}

cat("  Date variables merged.\n")

################################################################################
# STEP 1C: FIX AGE VARIABLE NAMING
################################################################################

cat("\nSTEP 1C: Checking age variable...\n")

for (m in 1:10) {
  master <- imputed_list[[m]]
  if (!"age6c" %in% names(master)) {
    if ("age6c.x" %in% names(master)) {
      master$age6c <- master$age6c.x
    } else if ("age6c.y" %in% names(master)) {
      master$age6c <- master$age6c.y
    } else {
      # Attempt to merge from baseline
      for (age_var in c("age6c", "age6", "age1c")) {
        if (age_var %in% names(baseline_source)) {
          age_data <- baseline_source %>% select(idno, age6c = all_of(age_var))
          master <- master %>% left_join(age_data, by = "idno")
          break
        }
      }
    }
  }
  master <- master %>% select(-any_of(c("age6c.x", "age6c.y")))
  imputed_list[[m]] <- master
}

################################################################################
# STEP 2: Z-SCORE CONTINUOUS VARIABLES
################################################################################

cat("\nSTEP 2: Z-scoring continuous variables...\n")

continuous_vars_to_zscore <- c(
  "age6c", "bmi6c", "pkyrs6c", "egfr6c", "exercm6c",
  "chol6", "ldl6", "hdl6", "trig6",
  "sbp6c", "dbp6c", "glucose6",
  "e6_mean_v_bmd",
  paste0("e6_v_bmd_t", 1:10)
)

for (m in 1:10) {
  for (var in continuous_vars_to_zscore) {
    if (var %in% names(imputed_list[[m]])) {
      imputed_list[[m]][[paste0(var, "_z")]] <- scale(imputed_list[[m]][[var]])[, 1]
    }
  }
}

################################################################################
# STEP 3: vBMD QUARTILES
################################################################################

cat("STEP 3: Creating vBMD quartiles...\n")

for (m in 1:10) {
  if ("e6_mean_v_bmd" %in% names(imputed_list[[m]])) {
    imputed_list[[m]] <- imputed_list[[m]] %>%
      mutate(
        e6_mean_vbmd_quartile_num = ntile(e6_mean_v_bmd, 4),
        e6_mean_vbmd_quartile = factor(
          e6_mean_vbmd_quartile_num,
          levels = 1:4,
          labels = c("Q1_Lowest", "Q2", "Q3", "Q4_Highest")
        )
      )
  }
}

################################################################################
# STEP 4: SUBGROUP VARIABLES
################################################################################

cat("STEP 4: Creating subgroup variables...\n")

for (m in 1:10) {
  master <- imputed_list[[m]]

  # Age: median split
  if ("age6c" %in% names(master)) {
    master$age_high <- as.integer(master$age6c >= median(master$age6c, na.rm = TRUE))
  }

  # BMI: clinical cutoff >= 30
  if ("bmi6c" %in% names(master)) {
    master$bmi_high <- as.integer(master$bmi6c >= 30)
  }

  # LDL: clinical cutoff >= 130 mg/dL
  if ("ldl6" %in% names(master)) {
    master$ldl_high <- as.integer(master$ldl6 >= 130)
  }

  # HDL: median split
  if ("hdl6" %in% names(master)) {
    master$hdl_high <- as.integer(master$hdl6 >= median(master$hdl6, na.rm = TRUE))
  }

  # Triglycerides: clinical cutoff >= 150 mg/dL
  if ("trig6" %in% names(master)) {
    master$trig_high <- as.integer(master$trig6 >= 150)
  }

  # Waist circumference: sex-specific cutoffs (WHO/IDF)
  if ("waistcm6" %in% names(master) && "gender1" %in% names(master)) {
    master$waist_high <- case_when(
      is.na(master$waistcm6) | is.na(master$gender1) ~ NA_integer_,
      master$gender1 == 0 ~ as.integer(master$waistcm6 >= 88),   # Women >= 88 cm
      master$gender1 == 1 ~ as.integer(master$waistcm6 >= 102),  # Men >= 102 cm
      TRUE ~ NA_integer_
    )
  }

  # Smoking: 3-level (Never/Former/Current)
  if ("cig6c" %in% names(master)) {
    master$smoking_3lev <- case_when(
      is.na(master$cig6c) ~ NA_character_,
      as.character(master$cig6c) %in% c("0", "never", "Never") ~ "Never",
      as.character(master$cig6c) %in% c("1", "former", "Former") ~ "Former",
      as.character(master$cig6c) %in% c("2", "current", "Current") ~ "Current",
      master$cig6c == 0 ~ "Never",
      master$cig6c == 1 ~ "Former",
      master$cig6c == 2 ~ "Current",
      TRUE ~ NA_character_
    )
    master$smoking_3lev <- factor(master$smoking_3lev,
                                  levels = c("Never", "Former", "Current"))
  }

  # HRT (hormone replacement therapy): use existing or create
  if (!"hrmrep6_corrected" %in% names(master)) {
    if ("hrmrep6" %in% names(master) && "gender1" %in% names(master)) {
      master$hrmrep6_corrected <- case_when(
        master$gender1 == 1 ~ 0,
        master$gender1 == 0 & master$hrmrep6 == 1 ~ 1,
        master$gender1 == 0 & master$hrmrep6 == 0 ~ 0,
        TRUE ~ NA_real_
      )
    } else {
      master$hrmrep6_corrected <- NA_real_
    }
  }

  # Diabetes: ensure properly labeled factor
  if ("dm_3lev" %in% names(master)) {
    if (is.numeric(master$dm_3lev)) {
      master$dm_3lev <- factor(master$dm_3lev,
                               levels = c(0, 1, 2),
                               labels = c("No", "Prediabetes", "Diabetes"))
    } else if (is.character(master$dm_3lev) || is.factor(master$dm_3lev)) {
      dm_temp <- as.character(master$dm_3lev)
      dm_temp[grepl("^no", dm_temp, ignore.case = TRUE)] <- "No"
      dm_temp[grepl("prediabet|pre-diabet|impaired", dm_temp, ignore.case = TRUE)] <- "Prediabetes"
      dm_temp[grepl("^diabet|^dm|^t2d", dm_temp, ignore.case = TRUE)] <- "Diabetes"
      master$dm_3lev <- factor(dm_temp, levels = c("No", "Prediabetes", "Diabetes"))
    }
  }

  imputed_list[[m]] <- master
}

cat("  Subgroup variables created.\n")

################################################################################
# STEP 5: SAVE MASTER DATASETS
################################################################################

cat("\nSTEP 5: Saving master datasets...\n")

for (m in 1:10) {
  write_csv(imputed_list[[m]],
            sprintf("outputs/data_prepared/imputed/master_imputed_m%d.csv", m))
}

################################################################################
# STEP 6: COGNITIVE LONG FORMAT
################################################################################

cat("\nSTEP 6: Creating cognitive long-format files...\n")

cognitive_outcomes <- list(
  gcc     = c("ex6_GCC", "ex7_GCC"),
  casi    = c("casisum6c", "casisum7c"),
  dsymscr = c("dsymscr6", "dsymscr7"),
  dgtbck  = c("dgtbck6c", "dgtbckmb7c"),
  dgtfor  = c("dgtfor6c", "dgtformb7c")
)

cognitive_common_vars <- c(
  "idno",
  "gender1", "race1c", "educ1_3lev", "age6c", "age6c_z",
  "site6c", "apoe_carrier",
  "e6_mean_v_bmd", "e6_mean_v_bmd_z", "e6_mean_vbmd_quartile", "e6_mean_vbmd_quartile_num",
  paste0("e6_v_bmd_t", 1:10, "_z"),
  "bmi6c", "bmi6c_z", "pkyrs6c", "pkyrs6c_z",
  "chol6", "chol6_z", "ldl6", "ldl6_z", "hdl6", "hdl6_z", "trig6", "trig6_z",
  "cig6c", "waistcm6",
  "egfr6c", "egfr6c_z", "exercm6c", "exercm6c_z",
  "sbp6c", "sbp6c_z", "dbp6c", "dbp6c_z",
  "glucose6", "glucose6_z",
  "curalc6", "htnmed6c", "htn6c",
  "any_antidepressant_e6", "any_antiresorptive_e6",
  "alzh6c", "benzod6c", "dm_3lev",
  "hrmrep6_corrected", "ostrd6c",
  "mtsy036c", "metsyn6c",
  "age_high", "bmi_high", "ldl_high", "hdl_high", "trig_high",
  "waist_high", "smoking_3lev",
  "e16dyc", "e17dyc"
)

create_cognitive_long <- function(data, e6_var, e7_var, outcome_name) {
  common_vars_available <- cognitive_common_vars[cognitive_common_vars %in% names(data)]

  exam6 <- data %>%
    filter(!is.na(.data[[e6_var]])) %>%
    select(all_of(common_vars_available), outcome = all_of(e6_var)) %>%
    mutate(time = 0, exam = 6)

  exam7 <- data %>%
    filter(!is.na(.data[[e7_var]])) %>%
    select(all_of(common_vars_available), outcome = all_of(e7_var)) %>%
    mutate(
      time = ifelse(!is.na(e17dyc) & !is.na(e16dyc),
                    (e17dyc - e16dyc) / 365.25, NA_real_),
      exam = 7
    )

  bind_rows(exam6, exam7) %>%
    arrange(idno, time) %>%
    select(-any_of(c("e16dyc", "e17dyc")))
}

for (outcome_name in names(cognitive_outcomes)) {
  cat(sprintf("  %s...\n", outcome_name))
  for (m in 1:10) {
    vars <- cognitive_outcomes[[outcome_name]]
    long_data <- create_cognitive_long(
      data = imputed_list[[m]], e6_var = vars[1], e7_var = vars[2],
      outcome_name = outcome_name
    )
    if (nrow(long_data) > 0) {
      write_csv(long_data,
                sprintf("outputs/data_prepared/long_format/%s_m%d_long.csv",
                        outcome_name, m))
    }
  }
}

cat("SCRIPT 01 COMPLETE\n")
cat("Next: Run Script 02 (IPW weights)\n\n")
