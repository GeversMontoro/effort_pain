# Self-reported ratings: mixed models for all trials and for N-back trials.

args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
here <- dirname(normalizePath(script))
root <- normalizePath(file.path(here, ".."))
dir.create(file.path(here, "Results"), showWarnings = FALSE)
dir.create(file.path(here, "Plots"), showWarnings = FALSE)

library(dplyr)
library(lme4)
library(lmerTest)

data <- read.csv(file.path(root, "Combined Data", "alldata.csv"))
data$nLevel_c <- data$nLevel - 2
data$painLevel_c <- data$painLevel - 8
data$TrialChoice <- as.factor(data$TrialChoice)
data$SubjectID <- as.factor(data$SubjectID)
data$PainChoice <- as.numeric(data$TrialChoice == "Pain")
data$EffortChoice <- as.numeric(data$TrialChoice == "N-back")

if (!dir.exists("Results")) dir.create("Results")

ctrl <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e5))

coef_tab <- function(model, measure) {
  s <- coef(summary(model))
  data.frame(
    Measure = measure,
    Term = rownames(s),
    Estimate = s[, "Estimate"],
    `Std. Error` = s[, "Std. Error"],
    df = s[, "df"],
    `t value` = s[, "t value"],
    `Pr(>|t|)` = s[, "Pr(>|t|)"],
    CI_low = s[, "Estimate"] - 1.96 * s[, "Std. Error"],
    CI_high = s[, "Estimate"] + 1.96 * s[, "Std. Error"],
    singular = isSingular(model),
    row.names = NULL,
    check.names = FALSE
  )
}

# ---- 9a: all-trial ratings ----
all_vars <- c("Concentration", "Control", "Difficulty", "Effort")
lmer_form <- paste(
  "~ 0 + PainChoice + EffortChoice",
  "+ PainChoice:(nLevel_c * painLevel_c)",
  "+ EffortChoice:(nLevel_c * painLevel_c)",
  "+ (1 | SubjectID)"
)

sink(file.path(here, "Results", "9a_selfreport_lmer_results.txt"))
cat("=== 9a PARALLEL: all-trial ratings, alldata.csv ===\n")
cat("N trials:", nrow(data), "  N subjects:", nlevels(data$SubjectID), "\n")
cat("Formula: Y ~ 0 + PainChoice + EffortChoice +\n")
cat("         PainChoice:(nLevel_c * painLevel_c) +\n")
cat("         EffortChoice:(nLevel_c * painLevel_c) + (1 | SubjectID)\n\n")

res_a <- list()
for (v in all_vars) {
  form <- as.formula(paste(v, lmer_form))
  model <- lmer(form, data = data, REML = TRUE, control = ctrl)
  cat("--------------------------------------------------------------------\n")
  cat(v, "\n")
  cat("singular:", isSingular(model), "\n")
  print(summary(model))
  res_a[[v]] <- coef_tab(model, v)
}
sink()
write.csv(bind_rows(res_a), file.path(here, "Results", "9a_selfreport_lmer_coefs.csv"), row.names = FALSE)

# ---- 9b: n-back-trial ratings ----
nback_data <- data %>% filter(TrialChoice == "N-back")
eff_vars <- c("Frustration", "Importance", "Enjoyment", "Likeness")

sink(file.path(here, "Results", "9b_selfreport_lmer_results.txt"))
cat("=== 9b PARALLEL: n-back-trial ratings, alldata.csv ===\n")
cat("N trials:", nrow(nback_data), "  N subjects:", nlevels(nback_data$SubjectID), "\n")
cat("Formula: Y ~ nLevel_c * painLevel_c + (1 | SubjectID)\n\n")

res_b <- list()
for (v in eff_vars) {
  form <- as.formula(paste(v, "~ nLevel_c * painLevel_c + (1 | SubjectID)"))
  model <- lmer(form, data = nback_data, REML = TRUE, control = ctrl)
  cat("--------------------------------------------------------------------\n")
  cat(v, "\n")
  cat("singular:", isSingular(model), "\n")
  print(summary(model))
  res_b[[v]] <- coef_tab(model, v)
}
sink()
write.csv(bind_rows(res_b), file.path(here, "Results", "9b_selfreport_lmer_coefs.csv"), row.names = FALSE)

cat("Wrote  9a/9b LMM results.\n")
