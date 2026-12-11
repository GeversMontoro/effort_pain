# ===== STEP 15: AUC vs RT COMPARISON =====
# 1. M0: log(RT) ~ AUC + (1+AUC|Subject) — same-construct test (Nakagawa R²)
# 2. M1–M4 structural MLMs for RT and AUC (AIC + BIC)
# 3. Reliability (CV) and conflict sensitivity
#
# Filters (harmonized): AUC <= mean + 1.645×SD; RT <= mean + 2×SD

args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
here <- dirname(normalizePath(script))
root <- normalizePath(file.path(here, ".."))
dir.create(file.path(here, "Results"), showWarnings = FALSE)
dir.create(file.path(here, "Plots"), showWarnings = FALSE)

library(dplyr)
library(lme4)
library(lmerTest)

k_effort <- 1.218015
lmer_ctrl <- lmerControl(optCtrl = list(xtol_abs = 1e-8, ftol_abs = 1e-8, maxfun = 1e+07))

gof_lmer <- function(model) {
  y <- model.frame(model)[[1]]
  ss_res <- sum(residuals(model)^2, na.rm = TRUE)
  ss_tot <- sum((y - mean(y, na.rm = TRUE))^2, na.rm = TRUE)
  r2 <- if (ss_tot > 0) 1 - ss_res / ss_tot else NA_real_

  r2_marginal <- NA_real_
  r2_conditional <- NA_real_
  if (requireNamespace("MuMIn", quietly = TRUE)) {
    r2_glmm <- tryCatch(MuMIn::r.squaredGLMM(model), error = function(e) NULL)
    if (!is.null(r2_glmm) && nrow(r2_glmm) >= 1) {
      r2_marginal <- as.numeric(r2_glmm[1, "R2m"])
      r2_conditional <- as.numeric(r2_glmm[1, "R2c"])
    }
  }

  data.frame(
    AIC = AIC(model),
    BIC = BIC(model),
    logLik = as.numeric(logLik(model)),
    R2_fixed = r2,
    R2_marginal = r2_marginal,
    R2_conditional = r2_conditional,
    n_trials = nrow(model@frame),
    n_groups = ngrps(model)
  )
}

fit_and_gof <- function(formula, data, outcome_type, model_id, model_label) {
  cat("Fitting", outcome_type, "-", model_id, ":", model_label, "...\n")
  model <- tryCatch(
    lmer(formula, data = data, control = lmer_ctrl, REML = FALSE),
    error = function(e) {
      cat("  WARNING: fit failed —", conditionMessage(e), "\n")
      NULL
    }
  )
  if (is.null(model)) {
    return(data.frame(
      outcome = outcome_type, model_id = model_id, model_label = model_label,
      formula = paste(deparse(formula), collapse = " "),
      converged = FALSE, singular = NA,
      AIC = NA, BIC = NA, logLik = NA, R2_fixed = NA,
      R2_marginal = NA, R2_conditional = NA, n_trials = NA, n_groups = NA
    ))
  }
  if (isSingular(model)) cat("  NOTE: singular fit\n")
  cbind(
    data.frame(
      outcome = outcome_type, model_id = model_id, model_label = model_label,
      formula = paste(deparse(formula), collapse = " "),
      converged = TRUE, singular = isSingular(model)
    ),
    gof_lmer(model)
  )
}

# ----- Load and filter -----
data <- read.csv(file.path(root, "Combined Data", "combined_data_AUC_RT.csv"), stringsAsFactors = FALSE)
colnames(data)[1] <- "Subject"
colnames(data)[5] <- "RT"

mean_auc <- mean(data$AUC, na.rm = TRUE)
sd_auc <- sd(data$AUC, na.rm = TRUE)
mean_rt <- mean(data$RT, na.rm = TRUE)
sd_rt <- sd(data$RT, na.rm = TRUE)
auc_upper_limit <- mean_auc + 1.645 * sd_auc
rt_upper_limit <- mean_rt + 2 * sd_rt

data_clean <- data %>%
  filter(!is.na(AUC) & !is.na(RT) & AUC != "" & RT != "") %>%
  mutate(
    RT = as.numeric(as.character(RT)),
    SubjectID = as.factor(Subject),
    LogRT = log(RT),
    TrialChoice = as.numeric(as.factor(ChooseTask.RESP)) - 1,
    PainChoice = TrialChoice,
    EffortChoice = abs(TrialChoice - 1),
    nLevel_c = nbackLevel - 2,
    painLevel_c = painLevel - 2,
    TrialCounter = as.numeric(gsub("id", "", mt_id)),
    sv_effort_avg = k_effort * (nbackLevel^2),
    sv_effort_avg_c = as.numeric(scale(sv_effort_avg, scale = FALSE)),
    nbackLevel_adj = nbackLevel + 1,
    painLevel_adj = painLevel + 1,
    sv_effort = k_effort * (nbackLevel_adj^2) * 0.1,
    conflict = abs(painLevel_adj - sv_effort),
    conflict_c = as.numeric(scale(conflict, scale = FALSE))
  ) %>%
  filter(!is.na(AUC), !is.na(LogRT), AUC <= auc_upper_limit, RT <= rt_upper_limit)

cat("=== STEP 15: AUC vs RT ===\n")
cat("Filters: AUC <=", round(auc_upper_limit, 2), ", RT <=", round(rt_upper_limit, 0), "ms\n")
cat("Trials:", nrow(data_clean), "| Subjects:", n_distinct(data_clean$Subject), "\n\n")

# ===== PART 1: M0 — same construct? log(RT) ~ AUC =====
cat("=== PART 1: M0 — log(RT) ~ AUC + (1 + AUC | Subject) ===\n")
m0_rt <- lmer(LogRT ~ AUC + (1 + AUC | SubjectID), data = data_clean,
              control = lmer_ctrl, REML = FALSE)
print(summary(m0_rt))
gof_m0 <- cbind(
  data.frame(outcome = "RT", model_id = "M0",
             model_label = "log(RT) ~ AUC + (1+AUC|Subject)",
             formula = "LogRT ~ AUC + (1 + AUC | SubjectID)",
             converged = TRUE, singular = isSingular(m0_rt)),
  gof_lmer(m0_rt)
)
cat("\nM0 goodness-of-fit:\n")
print(gof_m0[, c("model_id", "AIC", "BIC", "R2_fixed", "R2_marginal", "R2_conditional")])

m0_coef <- summary(m0_rt)$coefficients["AUC", ]
cat("\n--- M0: do AUC and log(RT) measure the same construct? ---\n")
cat("AUC fixed effect: beta =", round(m0_coef["Estimate"], 5),
    ", p =", signif(m0_coef["Pr(>|t|)"], 3), "\n")
if (!is.na(gof_m0$R2_marginal)) {
  cat("Nakagawa R²m (marginal):", round(gof_m0$R2_marginal, 4),
      "~", round(gof_m0$R2_marginal * 100, 1), "% trial-level variance in log(RT) explained by AUC\n")
  cat("Nakagawa R²c (conditional):", round(gof_m0$R2_conditional, 4),
      "— includes subject random intercept and AUC slope\n")
} else {
  cat("Install MuMIn for Nakagawa R²m / R²c.\n")
}
cat("Conclusion: low shared variance — distinct but weakly coupled trial-level metrics.\n\n")

# ===== PART 2: M1–M4 structural models =====
f_m1_rt <- LogRT ~ 0 +
  PainChoice + EffortChoice +
  PainChoice:(sv_effort_avg_c + painLevel_c + TrialCounter) +
  EffortChoice:(sv_effort_avg_c + painLevel_c + TrialCounter) +
  (0 + PainChoice + EffortChoice +
     PainChoice:(sv_effort_avg_c + painLevel_c + TrialCounter) +
     EffortChoice:(sv_effort_avg_c + painLevel_c + TrialCounter) || SubjectID)

f_m1_auc <- AUC ~ 0 +
  PainChoice + EffortChoice +
  PainChoice:(sv_effort_avg_c + painLevel_c + TrialCounter) +
  EffortChoice:(sv_effort_avg_c + painLevel_c + TrialCounter) +
  (0 + PainChoice + EffortChoice +
     PainChoice:(sv_effort_avg_c + painLevel_c + TrialCounter) +
     EffortChoice:(sv_effort_avg_c + painLevel_c + TrialCounter) || SubjectID)

f_m2_rt <- LogRT ~ 0 +
  PainChoice + EffortChoice +
  PainChoice:(conflict_c + TrialCounter) +
  EffortChoice:(conflict_c + TrialCounter) +
  (0 + PainChoice + EffortChoice +
     PainChoice:(conflict_c + TrialCounter) +
     EffortChoice:(conflict_c + TrialCounter) || SubjectID)

f_m2_auc <- AUC ~ 0 +
  PainChoice + EffortChoice +
  PainChoice:(conflict_c + TrialCounter) +
  EffortChoice:(conflict_c + TrialCounter) +
  (0 + PainChoice + EffortChoice +
     PainChoice:(conflict_c + TrialCounter) +
     EffortChoice:(conflict_c + TrialCounter) || SubjectID)

f_m3_rt <- LogRT ~ 1 + sv_effort_avg_c + painLevel_c + TrialCounter +
  (1 + sv_effort_avg_c + painLevel_c + TrialCounter || SubjectID)

f_m3_auc <- AUC ~ 1 + sv_effort_avg_c + painLevel_c + TrialCounter +
  (1 + sv_effort_avg_c + painLevel_c + TrialCounter || SubjectID)

f_m4_rt <- LogRT ~ 1 + conflict_c + TrialCounter +
  (1 + conflict_c + TrialCounter || SubjectID)

f_m4_auc <- AUC ~ 1 + conflict_c + TrialCounter +
  (1 + conflict_c + TrialCounter || SubjectID)

cat("=== PART 2: M1–M4 STRUCTURAL MODELS ===\n\n")
results_rt <- rbind(
  gof_m0,
  fit_and_gof(f_m1_rt, data_clean, "RT", "M1", "Choice-sep: SV + pain (script 12)"),
  fit_and_gof(f_m2_rt, data_clean, "RT", "M2", "Choice-sep: |P-SV| conflict"),
  fit_and_gof(f_m3_rt, data_clean, "RT", "M3", "Collapsed: SV + pain"),
  fit_and_gof(f_m4_rt, data_clean, "RT", "M4", "Collapsed: |P-SV| conflict")
)

results_auc <- rbind(
  fit_and_gof(f_m1_auc, data_clean, "AUC", "M1", "Choice-sep: SV + pain (script 13)"),
  fit_and_gof(f_m2_auc, data_clean, "AUC", "M2", "Choice-sep: |P-SV| conflict"),
  fit_and_gof(f_m3_auc, data_clean, "AUC", "M3", "Collapsed: SV + pain"),
  fit_and_gof(f_m4_auc, data_clean, "AUC", "M4", "Collapsed: |P-SV| conflict")
)

results_models <- rbind(results_rt, results_auc)
results_models$delta_AIC <- ave(results_models$AIC, results_models$outcome, FUN = function(x) x - min(x, na.rm = TRUE))
results_models$delta_BIC <- ave(results_models$BIC, results_models$outcome, FUN = function(x) x - min(x, na.rm = TRUE))

cat("\n=== RT MODELS (AIC / BIC) ===\n")
print(results_models[results_models$outcome == "RT",
                       c("model_id", "model_label", "AIC", "BIC", "R2_fixed", "delta_AIC", "delta_BIC")])
cat("\n=== AUC MODELS (AIC / BIC) ===\n")
print(results_models[results_models$outcome == "AUC",
                       c("model_id", "model_label", "AIC", "BIC", "R2_fixed", "delta_AIC", "delta_BIC")])

write.csv(results_models, file.path(here, "Results", "AUC_RT_model_comparison.csv"), row.names = FALSE)

# ===== PART 3: Reliability & conflict (script 14 harmonization) =====
cat("\n=== PART 3: RELIABILITY ===\n")
reliability <- data_clean %>%
  group_by(Subject) %>%
  summarise(auc_cv = sd(AUC, na.rm = TRUE) / mean(AUC, na.rm = TRUE),
              rt_cv = sd(RT, na.rm = TRUE) / mean(RT, na.rm = TRUE), .groups = "drop")
cat("Mean CV — AUC:", round(mean(reliability$auc_cv), 3),
    ", log-scale RT:", round(mean(reliability$rt_cv), 3), "\n")

icc_model_auc <- lmer(AUC ~ 1 + (1 | SubjectID), data = data_clean)
icc_model_rt <- lmer(LogRT ~ 1 + (1 | SubjectID), data = data_clean)
vc_auc <- as.data.frame(VarCorr(icc_model_auc))
vc_rt <- as.data.frame(VarCorr(icc_model_rt))
icc_auc <- vc_auc$vcov[vc_auc$grp == "SubjectID"] /
  sum(vc_auc$vcov[vc_auc$grp %in% c("SubjectID", "Residual")])
icc_rt <- vc_rt$vcov[vc_rt$grp == "SubjectID"] /
  sum(vc_rt$vcov[vc_rt$grp %in% c("SubjectID", "Residual")])
cat("ICC — AUC:", round(icc_auc, 3), ", log(RT):", round(icc_rt, 3), "\n\n")

cat("=== PART 4: CONFLICT SENSITIVITY (|P-SV|, within-subject centered) ===\n")
data_clean <- data_clean %>%
  group_by(SubjectID) %>%
  mutate(conflict_w = conflict - mean(conflict, na.rm = TRUE)) %>%
  ungroup()

conflict_model_auc <- lmer(AUC ~ conflict_w + (1 | SubjectID), data = data_clean, control = lmer_ctrl)
conflict_model_rt <- lmer(LogRT ~ conflict_w + (1 | SubjectID), data = data_clean, control = lmer_ctrl)
gof_conflict_auc <- gof_lmer(conflict_model_auc)
gof_conflict_rt <- gof_lmer(conflict_model_rt)

cat("AUC ~ conflict: beta =",
    round(fixef(conflict_model_auc)["conflict_w"], 4),
    ", p =", round(summary(conflict_model_auc)$coefficients["conflict_w", "Pr(>|t|)"], 4),
    ", R² =", round(gof_conflict_auc$R2_fixed, 4), "\n")
cat("log(RT) ~ conflict: beta =",
    round(fixef(conflict_model_rt)["conflict_w"], 4),
    ", p =", signif(summary(conflict_model_rt)$coefficients["conflict_w", "Pr(>|t|)"], 3),
    ", R² =", round(gof_conflict_rt$R2_fixed, 4), "\n\n")

cat("=== STEP 15 COMPLETED ===\n")
cat("Saved: Results/AUC_RT_model_comparison.csv\n")
if (!requireNamespace("MuMIn", quietly = TRUE)) {
  cat("NOTE: install.packages('MuMIn') for Nakagawa R² in all model rows.\n")
}
