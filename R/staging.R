# Version 1 article: objective 1. multimodal with OLS stepwise backward
# Syntax Isaora
#ols_step_backward_p(OLS_mod0,prem=0.1) 
help(package = olsrr)
citation("olsrr")
########### backward stepwise lienar mixed regression ################

### Arsenii Backward stepwise ###

MRS_step <- na.omit(MRS_prediction[, c("slope_regression_yearly","sustained_decliner",  "m_m_acc_z", 
                                       "m_m_precuneus_z", "plasma_ptau217_z", 
                                       "cortical_thickness_adsignature_dickson_z", 
                                       "arsenii_hippocampus_avg_act", "sexe", 
                                       "diagnostic_nick", "education", "initiale_age", "age_difference")])
#  Full multivariable model & backward selection
full_lm_model <- lm(slope_regression_yearly ~ m_m_acc_z + m_m_precuneus_z + plasma_ptau217_z + 
                      cortical_thickness_adsignature_dickson_z + arsenii_hippocampus_avg_act + 
                      sexe + diagnostic_nick + education + initiale_age + age_difference, 
                    data = MRS_step)
step_result <- ols_step_backward_p(full_lm_model, p_val = 0.25, details = TRUE)
# Output
print(step_result)
summary(step_result$model)

# With AIC
#step_aic_result <- ols_step_backward_aic(full_lm_model, details = TRUE)
#print(step_aic_result)
#summary(step_aic_result)




















#### Survival anslysis staging ####


################# Objective 3. Survival Analysis ######################
library(survival)

# 1. Define consistent survival time upfront
MRS_prediction$surv_time <- ifelse(
  MRS_prediction$sustained_decliner == 1,
  MRS_prediction$time_to_sustained_decline,
  MRS_prediction$max_years_from_baseline
)
MRS_prediction$surv_time <- pmax(MRS_prediction$surv_time, 0.1)

# Helper: extract HR, 95% CI, C-index, and PH assumption check
summarize_cox <- function(fit) {
  s <- summary(fit)
  print(s)
  cat("\n--- Omnibus LRT (exact) ---\n")
  print(s$logtest)
  cat("\n--- HRs & 95% CIs ---\n")
  print(exp(cbind(HR = coef(fit), confint(fit))))
  if (length(coef(fit)) > 1) {
    cat("\n--- 1-df LRTs (drop1) ---\n")
    print(drop1(fit, test = "Chisq"))
  }
  cat("\n--- Harrell's C-index ---\n")
  print(s$concordance)
  cat("\n--- Proportional Hazards Test (cox.zph) ---\n")
  print(cox.zph(fit))
}
#sink("Table 4.txt")

# ==============================================================================
# 1. Unimodal Cox Proportional Hazards Models (Full Available Sample)
# ==============================================================================
# (Parallels Objective 2's 4 significant Objective 1 biomarkers)

cox_ptau217 <- coxph(Surv(surv_time, sustained_decliner) ~ plasma_ptau217_z, data = MRS_prediction)
summarize_cox(cox_ptau217)

cox_prec <- coxph(Surv(surv_time, sustained_decliner) ~ m_m_precuneus_z, data = MRS_prediction)
summarize_cox(cox_prec)

cox_acc <- coxph(Surv(surv_time, sustained_decliner) ~ m_m_acc_z, data = MRS_prediction)
summarize_cox(cox_acc)

cox_thick <- coxph(Surv(surv_time, sustained_decliner) ~ cortical_thickness_adsignature_dickson_z, data = MRS_prediction)
summarize_cox(cox_thick)


# ==============================================================================
# 2. Multimodal Nested Cox Models (Complete-Case Subsample, N = 54)
# ==============================================================================

MRS_surv_step <- na.omit(MRS_prediction[, c(
  "pscid", "surv_time", "sustained_decliner", "plasma_ptau217_z",
  "cortical_thickness_adsignature_dickson_z", "m_m_acc_z", "m_m_precuneus_z",
  "initiale_age", "age_difference"
)])

# Core (p-tau217 + Cortical Thickness)
cox_null <- coxph(
  Surv(surv_time, sustained_decliner) ~ plasma_ptau217_z + cortical_thickness_adsignature_dickson_z,
  data = MRS_surv_step
)
summarize_cox(cox_null)

# Core + ACC Glutamate
cox_null_acc <- coxph(
  Surv(surv_time, sustained_decliner) ~ plasma_ptau217_z + cortical_thickness_adsignature_dickson_z + m_m_acc_z,
  data = MRS_surv_step
)
summarize_cox(cox_null_acc)
anova(cox_null, cox_null_acc) # 1-df LRT for incremental value of ACC Glu

# Core + Precuneus Glutamate
cox_null_prec <- coxph(
  Surv(surv_time, sustained_decliner) ~ plasma_ptau217_z + cortical_thickness_adsignature_dickson_z + m_m_precuneus_z,
  data = MRS_surv_step
)
summarize_cox(cox_null_prec)
anova(cox_null, cox_null_prec) # 1-df LRT for incremental value of Precuneus Glu


# ==============================================================================
# 3. Kaplan-Meier Tertiles & Log-Rank Tests (for Figure + Median Survival)
# ==============================================================================

# ACC Glutamate tertiles (full MRS sample)
MRS_prediction$acc_tertile <- cut(
  MRS_prediction$m_m_acc_z,
  breaks = quantile(MRS_prediction$m_m_acc_z, probs = 0:3/3, na.rm = TRUE),
  labels = c("Low ACC Glu", "Medium ACC Glu", "High ACC Glu"),
  include.lowest = TRUE
)
fit_km_acc <- survfit(Surv(surv_time, sustained_decliner) ~ acc_tertile, data = MRS_prediction)
print(fit_km_acc)
survdiff(Surv(surv_time, sustained_decliner) ~ acc_tertile, data = MRS_prediction)

# Precuneus Glutamate tertiles (full MRS sample)
MRS_prediction$prec_tertile <- cut(
  MRS_prediction$m_m_precuneus_z,
  breaks = quantile(MRS_prediction$m_m_precuneus_z, probs = 0:3/3, na.rm = TRUE),
  labels = c("Low Prec Glu", "Medium Prec Glu", "High Prec Glu"),
  include.lowest = TRUE
)
fit_km_prec <- survfit(Surv(surv_time, sustained_decliner) ~ prec_tertile, data = MRS_prediction)
print(fit_km_prec)
survdiff(Surv(surv_time, sustained_decliner) ~ prec_tertile, data = MRS_prediction)

# Multimodal Risk Score tertiles (from Core + ACC model, N = 54)
MRS_surv_step$risk_score <- predict(cox_null_acc, type = "lp")
MRS_surv_step$risk_tertile <- cut(
  MRS_surv_step$risk_score,
  breaks = quantile(MRS_surv_step$risk_score, probs = 0:3/3, na.rm = TRUE),
  labels = c("Low Risk", "Intermediate Risk", "High Risk"),
  include.lowest = TRUE
)
fit_km_multi <- survfit(Surv(surv_time, sustained_decliner) ~ risk_tertile, data = MRS_surv_step)
print(fit_km_multi)
survdiff(Surv(surv_time, sustained_decliner) ~ risk_tertile, data = MRS_surv_step)

#sink()
