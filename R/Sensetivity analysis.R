


### Table 1 sensetivity analysis #####
# 1. Plasma p-tau217 (Adjusted)
model_glu_ptau217_cov <- glm(decliner_regression ~ plasma_ptau217_z + sexe + initiale_age, data = MRS_prediction, family = "binomial")
summary(model_glu_ptau217_cov)
roc_ptau217_cov <- roc(model_glu_ptau217_cov$y, fitted(model_glu_ptau217_cov))
auc(roc_ptau217_cov)
coords(roc_ptau217_cov, "best", ret=c("threshold", "specificity", "sensitivity"), best.method="youden")
overall_m_sig(model_glu_ptau217_cov)

# 2. Precuneus Glutamate (Adjusted)
model_glu_prec_cov <- glm(decliner_regression ~ m_m_precuneus_z + sexe + initiale_age, data = MRS_prediction, family = "binomial")
summary(model_glu_prec_cov)
roc_glu_prec_cov <- roc(model_glu_prec_cov$y, fitted(model_glu_prec_cov))
auc(roc_glu_prec_cov)
coords(roc_glu_prec_cov, "best", ret=c("threshold", "specificity", "sensitivity"), best.method="youden")
overall_m_sig(model_glu_prec_cov)

# 3. ACC Glutamate (Adjusted)
model_glu_acc_cov <- glm(decliner_regression ~ m_m_acc_z + sexe + initiale_age, data = MRS_prediction, family = "binomial")
summary(model_glu_acc_cov)
roc_glu_acc_cov <- roc(model_glu_acc_cov$y, fitted(model_glu_acc_cov))
auc(roc_glu_acc_cov)
coords(roc_glu_acc_cov, "best", ret=c("threshold", "specificity", "sensitivity"), best.method="youden")
overall_m_sig(model_glu_acc_cov)

# 4. Cortical Thickness (Adjusted)
model_struc_thick_cov <- glm(decliner_regression ~ cortical_thickness_adsignature_dickson_z + sexe + initiale_age, data = MRS_prediction, family = "binomial")
summary(model_struc_thick_cov)
roc_struc_thick_cov <- roc(model_struc_thick_cov$y, fitted(model_struc_thick_cov))
auc(roc_struc_thick_cov)
coords(roc_struc_thick_cov, "best", ret=c("threshold", "specificity", "sensitivity"), best.method="youden")
overall_m_sig(model_struc_thick_cov)

# 5. Hippocampal Activation (Adjusted)
model_func_hip_cov <- glm(decliner_regression ~ arsenii_hippocampus_avg_act + sexe + initiale_age, data = MRS_prediction, family = "binomial")
summary(model_func_hip_cov)
roc_func_hip_cov <- roc(model_func_hip_cov$y, fitted(model_func_hip_cov))
auc(roc_func_hip_cov)
coords(roc_func_hip_cov, "best", ret=c("threshold", "specificity", "sensitivity"), best.method="youden")
overall_m_sig(model_func_hip_cov)
# ACC Glutamate + Plasma p-Tau217 + cortical thickness + covariates 
model_full_step_sig <- glm(decliner_regression ~ plasma_ptau217_z + m_m_acc_z + cortical_thickness_adsignature_dickson_z + sexe + initiale_age, data = MRS_prediction, family = "binomial")
summary(model_full_step_sig)
roc_model_full_step_sig <- roc(model_full_step_sig$y, fitted(model_full_step_sig))
auc(roc_model_full_step_sig)
coords(roc_model_full_step_sig, "best", ret=c("threshold", "specificity", "sensitivity"), best.method="youden")
overall_m_sig(model_full_step_sig)





##### Table 2 sensetivity analysis #######
#   pTau217 
mixed_model_ptau217 <- lmer(moca ~ years_from_baseline * plasma_ptau217_z + age_difference + sexe + diagnostic_nick + education + initiale_age +(1 | pscid),  
                            data = MRS_prediction_long)
summary(mixed_model_ptau217)

mixed_model_ptau217 <- lmer(moca ~ years_from_baseline * plasma_ptau217_z * age_difference + sexe + diagnostic_nick + education + initiale_age +(1 | pscid),  
                            data = MRS_prediction_long)
summary(mixed_model_ptau217)

mixed_model_ptau217 <- lmer(moca ~ years_from_baseline * plasma_ptau217_z + years_from_baseline * age_difference + sexe + diagnostic_nick + education + initiale_age +(1 | pscid),  
                            data = MRS_prediction_long)
summary(mixed_model_ptau217)




#################### Table 3  sensetivity (objective 1) lmer Multimodal #####################################



############### Habib theory driven ###########
MRS_long_54 <- na.omit(MRS_prediction_long[, c("pscid", "moca", "years_from_baseline",
  "m_m_acc_z", "m_m_precuneus_z","plasma_ptau217_z", "cortical_thickness_adsignature_dickson_z",
  "age_difference", "sexe", "diagnostic_nick", "education", "initiale_age")])


# ACC Glutamate 
lmm_core_acc <- lmer(moca ~ years_from_baseline * (plasma_ptau217_z + cortical_thickness_adsignature_dickson_z) +
    m_m_acc_z + age_difference + sexe + diagnostic_nick + education + initiale_age + (1 | pscid), data = MRS_long_54, REML = FALSE) 
summary(lmm_core_acc)

lmm_acc <- lmer(moca ~ years_from_baseline * (plasma_ptau217_z + cortical_thickness_adsignature_dickson_z + m_m_acc_z) +
    age_difference + sexe + diagnostic_nick + education + initiale_age + (1 | pscid),data = MRS_long_54, REML = FALSE)
summary(lmm_acc)

anova(lmm_core_acc, lmm_acc) 

# Precuneus Glutamate 
lmm_core_prec <- lmer(moca ~ years_from_baseline * (plasma_ptau217_z + cortical_thickness_adsignature_dickson_z) +
    m_m_precuneus_z +age_difference + sexe + diagnostic_nick + education + initiale_age + (1 | pscid),data = MRS_long_54, REML = FALSE)
summary(lmm_core_prec)

lmm_prec <- lmer(moca ~ years_from_baseline * (plasma_ptau217_z + cortical_thickness_adsignature_dickson_z + m_m_precuneus_z) +
    age_difference + sexe + diagnostic_nick + education + initiale_age + (1 | pscid),data = MRS_long_54, REML = FALSE)
summary(lmm_prec)

anova(lmm_core_prec, lmm_prec)
#sink()







############### Table 4 Sensetivity analysis #################

# Arsenii: decliners defined based on slope

# plasma_ptau217 
model_glu_ptau217 <- glm(decliner_regression ~ plasma_ptau217_z  , data = MRS_prediction, family = "binomial")
summary(model_glu_ptau217)
roc_ptau217 <- roc(model_glu_ptau217$y, fitted(model_glu_ptau217))
auc(roc_ptau217)
coords(roc_ptau217, "best", ret=c("threshold", "specificity", "sensitivity"), best.method="youden")
overall_m_sig(model_glu_ptau217)


# Precuneus Glutamate
model_glu_prec <- glm(decliner_regression ~ m_m_precuneus_z , data = MRS_prediction, family = "binomial")
summary(model_glu_prec)
roc_glu_prec <- roc(model_glu_prec$y, fitted(model_glu_prec))
auc(roc_glu_prec)
coords(roc_glu_prec, "best", ret=c("threshold", "specificity", "sensitivity"), best.method="youden")
overall_m_sig(model_glu_prec)

# ACC Glutamate
model_glu_acc <- glm(decliner_regression ~ m_m_acc_z  , data = MRS_prediction, family = "binomial")
summary(model_glu_acc)
roc_glu_acc <- roc(model_glu_acc$y, fitted(model_glu_acc))
auc(roc_glu_acc)
coords(roc_glu_acc, "best", ret=c("threshold", "specificity", "sensitivity"), best.method="youden")
overall_m_sig(model_glu_acc)


# Cortical Thickness
model_struc_thick <- glm(decliner_regression ~ cortical_thickness_adsignature_dickson_z  , data = MRS_prediction, family = "binomial")
summary(model_struc_thick)
roc_struc_thick <- roc(model_struc_thick$y, fitted(model_struc_thick))
auc(roc_struc_thick)
coords(roc_struc_thick, "best", ret=c("threshold", "specificity", "sensitivity"), best.method="youden")
overall_m_sig(model_struc_thick)

# Hippocampal Activation
model_func_hip <- glm(decliner_regression ~ arsenii_hippocampus_avg_act  , data = MRS_prediction, family = "binomial")
summary(model_func_hip)
roc_func_hip <- roc(model_func_hip$y, fitted(model_func_hip))
auc(roc_func_hip)
coords(roc_func_hip, "best", ret=c("threshold", "specificity", "sensitivity"), best.method="youden")
overall_m_sig(model_func_hip)


# Hippocampal Volume
#model_struc_hip <- glm(decliner_regression ~ hipp_mean_z  , data = MRS_prediction, family = "binomial")
#summary(model_struc_hip)
#roc_struc_hip <- roc(model_struc_hip$y, fitted(model_struc_hip))
#auc(roc_struc_hip)
#coords(roc_struc_hip, "best", ret=c("threshold", "specificity", "sensitivity"), best.method="youden")
#overall_m_sig(model_struc_hip)

# Superior Parietal Activation
#model_func_par <- glm(decliner_regression ~ activation_parietal_sup_l_z , data = MRS_prediction, family = "binomial")
#summary(model_func_par)
#roc_func_par <- roc(model_func_par$y, fitted(model_func_par))
#auc(roc_func_par)
#coords(roc_func_par, "best", ret=c("threshold", "specificity", "sensitivity"), best.method="youden")
#overall_m_sig(model_func_par)


# Arsenii multimodal.  ACC Glutamate + Plasma p-Tau217 + cortical thickenss 
model_nocov_step_sig <- glm(decliner_regression ~ plasma_ptau217_z  + cortical_thickness_adsignature_dickson_z + m_m_acc_z
                            , data = MRS_prediction, family = "binomial")
summary(model_nocov_step_sig)

roc_model_nocov_step_sig <- roc(model_nocov_step_sig$y, fitted(model_nocov_step_sig))
auc(roc_model_nocov_step_sig)
coords(roc_model_nocov_step_sig, "best", ret=c("threshold", "specificity", "sensitivity"), best.method="youden")
overall_m_sig(model_nocov_step_sig)




############ One leave out cross validation ##############
library(pROC)

# ==============================================================================
# 1. Master LOOCV Function (Computes true out-of-sample metrics)
# ==============================================================================
run_loocv <- function(formula_str, data, model_name) {
  form <- as.formula(formula_str)
  vars <- all.vars(form)
  
  # Extract relevant columns and handle missing data per model
  clean_data <- as.data.frame(data[, vars, drop = FALSE])
  clean_data <- clean_data[complete.cases(clean_data), ]
  
  n <- nrow(clean_data)
  cv_predictions <- numeric(n)
  
  # Leave-One-Out Loop
  for (i in 1:n) {
    train_set <- clean_data[-i, ]
    test_set  <- clean_data[i, ]
    
    fit <- glm(form, data = train_set, family = binomial())
    cv_predictions[i] <- predict(fit, newdata = test_set, type = "response")
  }
  
  # Out-of-sample ROC and optimal threshold (Youden index)
  actual_outcomes <- clean_data[[vars[1]]]
  roc_cv <- pROC::roc(actual_outcomes, cv_predictions, quiet = TRUE)
  coords_cv <- pROC::coords(roc_cv, "best", ret = c("threshold", "specificity", "sensitivity"), best.method = "youden")
  
  if (!is.null(nrow(coords_cv)) && nrow(coords_cv) > 1) {
    coords_cv <- coords_cv[1, ]
  }
  
  predicted_classes <- ifelse(cv_predictions >= coords_cv$threshold, 1, 0)
  acc_cv <- mean(predicted_classes == actual_outcomes)
  
  return(data.frame(
    Model          = model_name,
    N              = n,
    CV_AUC         = round(pROC::auc(roc_cv) * 100, 1),
    CV_Accuracy    = round(acc_cv * 100, 1),
    CV_Sensitivity = round(coords_cv$sensitivity * 100, 1),
    CV_Specificity = round(coords_cv$specificity * 100, 1),
    Optimal_Cutoff = round(coords_cv$threshold, 3)
  ))
}







# ==============================================================================
# Sensitivity Analysis (Objective 3): Interval-Censored Survival Analysis
# ==============================================================================
library(survival)
library(icenReg)

#sink("Supp_Interval_Censoring.txt")

# ------------------------------------------------------------------------------
# 1. Construct [left_time, right_time] Intervals from Longitudinal Visits
# ------------------------------------------------------------------------------
# Decliners:     [last visit strictly before decline, first declined visit]
# Non-decliners: [last observed visit, Inf)
make_intervals <- function(df_wide, df_long, tol = 0.05) {
  df_wide$left_time  <- NA_real_
  df_wide$right_time <- NA_real_
  
  for (i in seq_len(nrow(df_wide))) {
    id     <- df_wide$pscid[i]
    visits <- sort(unique(df_long$years_from_baseline[df_long$pscid == id]))
    
    if (df_wide$sustained_decliner[i] == 1) {
      r_t    <- df_wide$surv_time[i]
      prev_v <- visits[visits < (r_t - tol)]
      df_wide$left_time[i]  <- if (length(prev_v) > 0) max(prev_v) else 0
      df_wide$right_time[i] <- r_t
    } else {
      df_wide$left_time[i]  <- df_wide$surv_time[i]
      df_wide$right_time[i] <- Inf
    }
  }
  
  # survreg() requires NA for left = 0 (left-censored) and right = Inf (right-censored)
  df_wide$left_sr  <- ifelse(df_wide$left_time == 0, NA, df_wide$left_time)
  df_wide$right_sr <- ifelse(is.infinite(df_wide$right_time), NA, df_wide$right_time)
  df_wide
}

MRS_full_ic <- make_intervals(MRS_prediction, MRS_prediction_long)
MRS_surv_ic <- make_intervals(MRS_surv_step, MRS_prediction_long)

# ------------------------------------------------------------------------------
# 2. Parametric Weibull Interval-Censored Models & Incremental LRTs (N = 54)
# ------------------------------------------------------------------------------
wb_null <- survreg(
  Surv(left_sr, right_sr, type = "interval2") ~
    plasma_ptau217_z + cortical_thickness_adsignature_dickson_z,
  data = MRS_surv_ic, dist = "weibull"
)
wb_acc  <- update(wb_null, . ~ . + m_m_acc_z)
wb_prec <- update(wb_null, . ~ . + m_m_precuneus_z)

# Incremental LRTs (Core vs. Core + ACC; Core vs. Core + Precuneus)
cat("\n--- Weibull Incremental LRT: Core + ACC ---\n")
print(anova(wb_null, wb_acc))

cat("\n--- Weibull Incremental LRT: Core + Precuneus ---\n")
print(anova(wb_null, wb_prec))

# Extract PH-scale Hazard Ratios (HR = exp(-beta / scale))
extract_wb_hr <- function(fit) {
  data.frame(
    Predictor    = names(coef(fit))[-1],
    Hazard_Ratio = exp(-coef(fit)[-1] / fit$scale),
    row.names    = NULL
  )
}

cat("\n--- Weibull PH-Scale Hazard Ratios: Core + ACC ---\n")
print(extract_wb_hr(wb_acc))

cat("\n--- Weibull PH-Scale Hazard Ratios: Core + Precuneus ---\n")
print(extract_wb_hr(wb_prec))

# ------------------------------------------------------------------------------
# 3. Nonparametric Turnbull Interval-Censored Medians (Tertiles)
# ------------------------------------------------------------------------------
ic_median <- function(np_list) {
  curves <- np_list$scurves
  do.call(rbind, lapply(names(curves), function(grp) {
    ints <- curves[[grp]]$Tbull_ints
    surv <- curves[[grp]]$S_curves$baseline
    if (length(surv) == nrow(ints) + 1) surv <- surv[-1]
    
    idx <- which(surv <= 0.5)
    if (length(idx) == 0 || is.infinite(ints[idx[1], 2])) {
      lower_bound <- if (length(idx) > 0) ints[idx[1], 1] else max(ints[, 1])
      data.frame(Group = grp, Median_Lower = lower_bound, Median_Upper = Inf, Status = "Not reached")
    } else {
      k <- idx[1]
      data.frame(Group = grp, Median_Lower = ints[k, 1], Median_Upper = ints[k, 2], Status = "Reached")
    }
  }))
}

np_acc <- ic_np(
  cbind(left_time, right_time) ~ acc_tertile,
  data = na.omit(MRS_full_ic[, c("left_time", "right_time", "acc_tertile")])
)
np_prec <- ic_np(
  cbind(left_time, right_time) ~ prec_tertile,
  data = na.omit(MRS_full_ic[, c("left_time", "right_time", "prec_tertile")])
)
np_multi <- ic_np(
  cbind(left_time, right_time) ~ risk_tertile,
  data = na.omit(MRS_surv_ic[, c("left_time", "right_time", "risk_tertile")])
)

cat("\n--- Turnbull Interval-Censored Medians: ACC Tertiles ---\n")
print(ic_median(np_acc))

cat("\n--- Turnbull Interval-Censored Medians: Precuneus Tertiles ---\n")
print(ic_median(np_prec))

cat("\n--- Turnbull Interval-Censored Medians: Multimodal Risk Tertiles (N = 54) ---\n")
print(ic_median(np_multi))

# ------------------------------------------------------------------------------
# 4. Semiparametric Interval-Censored PH Models (N = 54, Bootstrap SEs)
# ------------------------------------------------------------------------------
set.seed(1)
ic_acc <- ic_sp(
  cbind(left_time, right_time) ~
    plasma_ptau217_z + cortical_thickness_adsignature_dickson_z + m_m_acc_z,
  data = MRS_surv_ic, model = "ph", bs_samples = 1000
)
cat("\n--- Semiparametric Interval-Censored PH: Core + ACC ---\n")
print(summary(ic_acc))

set.seed(1)
ic_prec <- ic_sp(
  cbind(left_time, right_time) ~
    plasma_ptau217_z + cortical_thickness_adsignature_dickson_z + m_m_precuneus_z,
  data = MRS_surv_ic, model = "ph", bs_samples = 1000
)
cat("\n--- Semiparametric Interval-Censored PH: Core + Precuneus ---\n")
print(summary(ic_prec))

#sink()













names(MRS_prediction)
##### Sensetivty analysis of missing participants ########
# --- 1. Identify Included vs Excluded Participants ---
MRS_prediction$complete_case <- ifelse(
  complete.cases(MRS_prediction[, c("slope_regression_yearly", "m_m_acc_z", 
                                    "m_m_precuneus_z", "plasma_ptau217_z", 
                                    "cortical_thickness_adsignature_dickson_z", 
                                    "arsenii_hippocampus_avg_act", "sexe", 
                                    "diagnostic_nick", "education", "initiale_age", "age_difference")]),
  "Included", "Excluded"
)

# Check sample sizes (should be 48 vs 36)
table(MRS_prediction$complete_case)

# --- 2. Demographic & Baseline Comparisons ---
# Age comparison
cat("\n--- AGE ---\n")
t.test(initiale_age ~ complete_case, data = MRS_prediction)

# Education comparison
cat("\n--- EDUCATION ---\n")
t.test(education ~ complete_case, data = MRS_prediction)

# Sex comparison
cat("\n--- SEX ---\n")
chisq.test(table(MRS_prediction$sexe, MRS_prediction$complete_case))

# Clinical Diagnostic status comparison
cat("\n--- DIAGNOSIS (SCD vs MCI) ---\n")
chisq.test(table(MRS_prediction$diagnostic_nick, MRS_prediction$complete_case))
# --- 3. Cognitive Comparisons ---
# Baseline MoCA comparison
cat("\n--- BASELINE MOCA ---\n")
t.test(initiale_moca_score_total_30 ~ complete_case, data = MRS_prediction)

# Longitudinal cognitive slope comparison
cat("\n--- ANNUALIZED SLOPE ---\n")
t.test(slope_regression_yearly ~ complete_case, data = MRS_prediction)

# Clinically meaningful decliners proportion (Krishnan threshold)
cat("\n--- DECLINER STATUS (KRISHNAN) ---\n")
chisq.test(table(MRS_prediction$decliner_regression, MRS_prediction$complete_case))


# Get Means and SDs
aggregate(cbind(initiale_age, education, initiale_moca_score_total_30, slope_regression_yearly) ~ complete_case, data = MRS_prediction, FUN = function(x) c(mean = mean(x), sd = sd(x)))

# Get Counts for Categorical variables
table(MRS_prediction$sexe, MRS_prediction$complete_case)
table(MRS_prediction$diagnostic_nick, MRS_prediction$complete_case)
table(MRS_prediction$decliner_regression, MRS_prediction$complete_case)







# 1. Overall follow-up duration (Mean, SD, Median, Min, Max)
summary(MRS_prediction$max_years_from_baseline)
sd(MRS_prediction$max_years_from_baseline, na.rm = TRUE)

# 2. Check if follow-up duration differed between Stable and Decliners
t.test(max_years_from_baseline ~ decliner_regression, data = MRS_prediction)

# 3. Test the proportional hazards assumption (Schoenfeld residuals)
cox.zph(surv_acc)
cox.zph(surv_prec)

