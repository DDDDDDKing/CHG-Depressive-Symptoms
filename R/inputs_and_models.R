options(stringsAsFactors = FALSE)

to_numeric <- function(x) {
  suppressWarnings(as.numeric(gsub("[^0-9eE+.-]", "", gsub("[, ]", "", as.character(x)))))
}

make_rank_quartile <- function(x, labels = paste0("Q", 1:4)) {
  q <- as.integer(cut(rank(x, ties.method = "first"),
    breaks = c(0, length(x) * (1:4) / 4), include.lowest = TRUE, labels = FALSE))
  factor(q, levels = 1:4, labels = labels)
}

read_nhanes <- function() {
  d <- utils::read.csv(NHANES_FILE, check.names = FALSE)
  num_vars <- c("CHG", "CHG_BMI", "CHG_WC", "depression", "PHQ9_TOTAL", "age", "PIR",
    "alcohol_g", "PA_total_MET", "hei2015_total_score", "energy", "CVD",
    "avg_systolic", "avg_diastolic", "WTSAF_7cycle", "sdmvpsu", "sdmvstra",
    "BMI_original", "BMI_kg.m2", "LBXGLU_original", "LBXTC_original",
    "Waist_Circumference", "HDL")
  for (v in intersect(num_vars, names(d))) d[[v]] <- to_numeric(d[[v]])
  for (v in intersect(c("sex", "eth", "edu_group", "smoke", "CVD"), names(d))) d[[v]] <- factor(d[[v]])
  d
}

read_knhanes <- function() {
  d <- utils::read.csv(KNHANES_FILE, check.names = FALSE)
  d <- d[d$analysis_six_year == 1, ]
  for (v in intersect(c("sex_f", "income_f", "education_f", "smoking_f", "alcohol_f", "activity_f", "cvd_f"), names(d))) {
    d[[v]] <- factor(d[[v]])
  }
  for (v in c("chg_q6", "chg_bmi_q6", "chg_wc_q6")) d[[v]] <- factor(d[[v]], levels = paste0("Q", 1:4))
  d
}

read_elsa <- function() {
  d <- utils::read.csv(ELSA_FILE, check.names = FALSE)
  d$sex_male <- factor(d$sex_male, levels = 0:1)
  d$race_white <- factor(d$race_white, levels = 0:1)
  d$education_level <- factor(d$education_level, levels = 1:3)
  d$smoking_status <- factor(d$smoking_status, levels = 0:2)
  d$physical_activity_level <- factor(d$physical_activity_level, levels = 0:3)
  d$cvd_history <- factor(d$cvd_history, levels = 0:1)
  d$wealth_q <- make_rank_quartile(d$household_wealth_gbp)
  # Recreate deterministic equal-sized quartiles. This reproduces the 672/673
  # ELSA group sizes used in the final tables.
  d$chg_q <- make_rank_quartile(d$chg)
  d$chg_bmi_q <- make_rank_quartile(d$chg_bmi)
  d$chg_wc_q <- make_rank_quartile(d$chg_wc)
  d
}

NHANES_MODELS <- list(
  "Model 1" = c("age", "sex", "eth"),
  "Model 2" = c("age", "sex", "eth", "PIR", "edu_group", "smoke", "alcohol_g",
    "PA_total_MET", "hei2015_total_score", "energy"),
  "Model 3" = c("age", "sex", "eth", "PIR", "edu_group", "smoke", "alcohol_g",
    "PA_total_MET", "hei2015_total_score", "energy", "CVD", "avg_systolic", "avg_diastolic")
)

KNHANES_MODELS <- list(
  "Model 1" = c("age", "sex_f"),
  "Model 2" = c("age", "sex_f", "income_f", "education_f", "smoking_f", "alcohol_f",
    "activity_f", "log_energy"),
  "Model 3" = c("age", "sex_f", "income_f", "education_f", "smoking_f", "alcohol_f",
    "activity_f", "log_energy", "sbp", "dbp")
)

ELSA_MODELS <- list(
  "Model 1" = c("age_years", "sex_male", "race_white"),
  "Model 2" = c("age_years", "sex_male", "race_white", "education_level", "wealth_q",
    "smoking_status", "alcohol_days_week", "physical_activity_level"),
  "Model 3" = c("age_years", "sex_male", "race_white", "education_level", "wealth_q",
    "smoking_status", "alcohol_days_week", "physical_activity_level", "cvd_history",
    "systolic_bp_mmhg", "diastolic_bp_mmhg")
)
