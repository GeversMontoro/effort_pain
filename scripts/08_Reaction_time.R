# Choice reaction time.
# Within-person |z(log RT)| < 2.
# SV = median parabolic k * (n-back level 1-5)^2, then mean-centered.
# Pain is stored 6-10 and centered at 8.
# Intervals are Wald (estimate ± 1.96 SE).

suppressPackageStartupMessages({
  library(dplyr)
  library(lme4)
  library(lmerTest)
})

args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
here <- dirname(normalizePath(script))
root <- normalizePath(file.path(here, ".."))
dir.create(file.path(here, "Results"), showWarnings = FALSE)

k_effort <- 1.02317268099771

raw <- read.csv(file.path(root, "Combined Data", "alldata.csv"))
dat <- raw %>%
  group_by(SubjectID) %>%
  mutate(LogRT = log(ChoiceRT), z_LogRT = as.numeric(scale(LogRT))) %>%
  ungroup() %>%
  filter(is.finite(ChoiceRT), ChoiceRT > 0, abs(z_LogRT) < 2) %>%
  mutate(
    PainChoice = as.numeric(TrialChoice == "Pain"),
    EffortChoice = as.numeric(TrialChoice == "N-back"),
    painLevel_c = painLevel - 8,
    LogRT2 = log(ChoiceRT),
    sv_effort_avg = k_effort * ((nLevel + 1)^2),
    sv_effort_avg_c = as.numeric(scale(sv_effort_avg, scale = FALSE)),
    SubjectID = factor(SubjectID)
  )

m <- lmer(
  LogRT2 ~ 0 + PainChoice + EffortChoice
    + PainChoice:(sv_effort_avg_c + painLevel_c + TrialCounter)
    + EffortChoice:(sv_effort_avg_c + painLevel_c + TrialCounter)
    + (0 + PainChoice + EffortChoice
       + PainChoice:(sv_effort_avg_c + painLevel_c + TrialCounter)
       + EffortChoice:(sv_effort_avg_c + painLevel_c + TrialCounter) || SubjectID),
  control = lmerControl(optCtrl = list(maxfun = 1e7)),
  data = dat
)
pars <- getME(m, "theta")
m <- update(m, start = pars)

s <- summary(m, ddf = "Kenward-Roger")
cf <- as.data.frame(coef(s))
cf$term <- rownames(cf)
fe <- fixef(m)
nm <- names(fe)
se <- sqrt(diag(vcov(m)))
ci <- data.frame(
  term = nm,
  Estimate = as.numeric(fe),
  CI_lo = as.numeric(fe) - 1.96 * se,
  CI_hi = as.numeric(fe) + 1.96 * se
)

idx <- function(p) match(p, nm)
c0 <- contest(m, L = {L <- numeric(8); L[idx("PainChoice")] <- 1; L[idx("EffortChoice")] <- -1; L})
c1 <- contest(m, L = {L <- numeric(8); L[idx("PainChoice:painLevel_c")] <- 1; L[idx("EffortChoice:sv_effort_avg_c")] <- -1; L})
c2 <- contest(m, L = {L <- numeric(8); L[idx("PainChoice:sv_effort_avg_c")] <- 1; L[idx("EffortChoice:painLevel_c")] <- -1; L})
c3 <- contest(m, L = {L <- numeric(8); L[idx("PainChoice:TrialCounter")] <- 1; L[idx("EffortChoice:TrialCounter")] <- -1; L})

cat("Subjects", n_distinct(dat$SubjectID), " trials", nrow(dat), "\n\n")
cat("Mean RT: N-back", round(mean(dat$ChoiceRT[dat$EffortChoice == 1]), 1),
    " Pain", round(mean(dat$ChoiceRT[dat$PainChoice == 1]), 1), "\n\n")

cat("=== Estimates [Wald 95% CI]  p ===\n")
for (t in c("EffortChoice:sv_effort_avg_c", "PainChoice:painLevel_c",
            "EffortChoice:painLevel_c", "PainChoice:sv_effort_avg_c",
            "PainChoice:TrialCounter", "EffortChoice:TrialCounter")) {
  r <- ci[ci$term == t, ]
  p <- cf$`Pr(>|t|)`[cf$term == t]
  cat(sprintf("%-32s  %7.4f [%7.4f, %7.4f]  p=%.3g\n", t, r$Estimate, r$CI_lo, r$CI_hi, p))
}

cat("\n=== Contrasts (p) ===\n")
cat("Pain vs Effort intercept: "); print(summary(c0))
cat("Pain x pain vs Effort x SV: "); print(summary(c1))
cat("Pain x SV vs Effort x pain: "); print(summary(c2))
cat("Trial number, pain vs effort: "); print(summary(c3))

write.csv(ci, file.path(here, "Results", "RT_Vogel_MLM_coefs.csv"), row.names = FALSE)
write.csv(cf, file.path(here, "Results", "RT_Vogel_MLM_fullcoef.csv"), row.names = FALSE)
sink(file.path(here, "Results", "RT_Vogel_MLM.txt"))
cat("Choice RT mixed model; within-person |z(log RT)| < 2; k =", k_effort, "\n")
cat("Wald confidence intervals\n\n")
print(ci, digits = 5)
cat("\n")
print(summary(c0))
print(summary(c1))
print(summary(c2))
print(summary(c3))
cat("\n")
print(cf)
sink()
cat("Wrote Results/RT_Vogel_MLM.txt\n")
