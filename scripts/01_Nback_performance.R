# N-back performance, and choice models that include accuracy.

args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
here <- dirname(normalizePath(script))
root <- normalizePath(file.path(here, ".."))
dir.create(file.path(here, "Results"), showWarnings = FALSE)
dir.create(file.path(here, "Plots"), showWarnings = FALSE)

library(dplyr)
library(lme4)
library(lmerTest)

set.seed(12345)
ctrl_lmer <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e5))
ctrl_glmer <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e6))

coef_fixed <- function(model) {
  s <- coef(summary(model))
  data.frame(
    Term = rownames(s),
    Estimate = s[, "Estimate"],
    SE = s[, "Std. Error"],
    t_or_z = s[, grep("value", colnames(s))[1]],
    p = s[, grep("^Pr", colnames(s))[1]],
    row.names = NULL
  )
}

run_one <- function(path, label) {
  data <- read.csv(path)
  data$SubjectID <- as.factor(data$SubjectID)
  cat("\n################  ", label, "  ################\n")
  cat("Trials:", nrow(data), "  Subjects:", nlevels(data$SubjectID), "\n")

  # ---- 6c accuracy ----
  perf <- subset(data, TrialChoice == "N-back")
  cat("\n=== 6c: N-back accuracy by n-back level ===\n")
  print(perf %>%
          group_by(nLevel) %>%
          summarise(n = n(),
                    mean_A = round(mean(A, na.rm = TRUE), 3),
                    sd_A = round(sd(A, na.rm = TRUE), 3),
                    .groups = "drop"))

  perf$nLevel_c <- scale(perf$nLevel)[, 1]
  perf$painLevel_c <- scale(perf$painLevel)[, 1]
  perf_m <- lmer(A ~ nLevel_c * painLevel_c + (1 | SubjectID),
                 data = perf, control = ctrl_lmer)
  cat("\n=== 6c: Accuracy LMM  A ~ nLevel * painLevel + (1|ID) ===\n")
  print(coef_fixed(perf_m))
  cat("singular:", isSingular(perf_m), "\n")

  subject_perf <- perf %>%
    group_by(SubjectID, nLevel) %>%
    summarise(mean_accuracy = mean(A, na.rm = TRUE), .groups = "drop")

  choice <- data %>%
    left_join(subject_perf, by = c("SubjectID", "nLevel")) %>%
    mutate(
      TrialChoice = as.numeric(as.factor(TrialChoice)) - 1,
      nLevel_c = scale(nLevel)[, 1],
      painLevel_c = scale(painLevel)[, 1],
      accuracy_c = scale(mean_accuracy)[, 1]
    )

  cat("\n=== 6c: Choice GLMMs with accuracy ===\n")
  m1 <- glmer(TrialChoice ~ nLevel_c * painLevel_c +
                (nLevel_c + painLevel_c + 1 | SubjectID),
              family = binomial, data = choice, control = ctrl_glmer)
  m2 <- glmer(TrialChoice ~ nLevel_c * painLevel_c + accuracy_c +
                (nLevel_c + painLevel_c + 1 | SubjectID),
              family = binomial, data = choice, control = ctrl_glmer)
  m3 <- glmer(TrialChoice ~ nLevel_c * painLevel_c + accuracy_c * nLevel_c +
                (nLevel_c + painLevel_c + 1 | SubjectID),
              family = binomial, data = choice, control = ctrl_glmer)

  aics <- c(baseline = AIC(m1), plus_acc = AIC(m2), acc_x_nback = AIC(m3))
  cat("AIC  M1 baseline =", round(aics[1], 2),
      "  M2 +accuracy =", round(aics[2], 2),
      "  M3 accuracy×n-back =", round(aics[3], 2), "\n")
  cat("Best:", names(aics)[which.min(aics)], "\n")
  cat("\nM2 accuracy main:\n")
  print(coef_fixed(m2))
  cat("\nM3 accuracy terms:\n")
  print(coef_fixed(m3))

  # ---- 11b effort MLM (n-back trials) ----
  nb <- data %>%
    filter(TrialChoice == "N-back", !is.na(Effort), !is.na(nLevel)) %>%
    mutate(nLevel_c = nLevel - 2, Effort = as.numeric(Effort))
  cat("\n=== 11b: Effort ~ nLevel_c + (1 + nLevel_c | ID), n-back trials ===\n")
  cat("N trials:", nrow(nb), "  N subjects:", n_distinct(nb$SubjectID), "\n")
  cat("Mean Effort by n-back:\n")
  print(nb %>%
          group_by(nLevel) %>%
          summarise(n = n(), mean_E = round(mean(Effort), 3),
                    sd_E = round(sd(Effort), 3), .groups = "drop"))
  eff <- lmer(Effort ~ nLevel_c + (1 + nLevel_c | SubjectID),
              data = nb, control = ctrl_lmer)
  print(coef_fixed(eff))
  cat("singular:", isSingular(eff), "\n")
  s <- coef(summary(eff))
  cat(sprintf("nLevel_c  95%% Wald CI [%.3f, %.3f]\n",
              s["nLevel_c", "Estimate"] - 1.96 * s["nLevel_c", "Std. Error"],
              s["nLevel_c", "Estimate"] + 1.96 * s["nLevel_c", "Std. Error"]))

  invisible(list(perf = coef_fixed(perf_m), m2 = coef_fixed(m2),
                 m3 = coef_fixed(m3), aic = aics, effort = coef_fixed(eff)))
}

sink(file.path(here, "Results", "nback_performance.txt"))
run_one(file.path(root, "Combined Data", "alldata.csv"), "alldata.csv")
sink()
cat("Wrote Results/nback_performance.txt\n")
