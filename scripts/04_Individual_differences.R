# Individual differences in choice behavior.
# alldata.csv stores n-back as 0-4 and pain as 6-10.
# Center both at their midpoint so a two-way interaction is the
# moderation at average pain or average effort:
#   nLevel_c    = nLevel - 2     -> -2..2
#   painLevel_c = painLevel - 8  -> -2..2  (10/100 .. 80/100)
# Subtracting 2 from pain (as in 10a-10c) only matches a 0-4 pain file.
# TrialChoice: 1 = Pain, 0 = N-back.
# Traits are z-scored. Intervals are parametric bootstrap 95% CIs
# (2.5th and 97.5th percentiles), matching 10a/10b. p-values are Wald.

library(dplyr)
library(lme4)

root <- normalizePath(file.path(dirname(sub(
  "^--file=", "",
  grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
)), ".."))
out_dir <- file.path(root, "Full_sample", "Results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

raw <- read.csv(file.path(root, "Combined Data", "alldata.csv"))
data <- raw %>%
  group_by(SubjectID) %>%
  mutate(z_LogRT = as.numeric(scale(log(ChoiceRT)))) %>%
  ungroup() %>%
  filter(abs(z_LogRT) < 2) %>%
  mutate(
    SubjectID = as.factor(SubjectID),
    PainChoice = as.integer(TrialChoice == "Pain"),
    nLevel_c = nLevel - 2,
    painLevel_c = painLevel - 8
  )

traits <- c("NCS", "PCS", "FOP", "MOE", "BAS", "BIS",
            "BFI_EXTRA", "BFI_AGREE", "BFI_CONSC", "BFI_NEUROTIC", "BFI_OPENESS")

cat("N subjects", nlevels(data$SubjectID), " N trials", nrow(data), "\n")
cat("painLevel_c", paste(sort(unique(data$painLevel_c)), collapse = " "), "\n")
cat("nLevel_c", paste(sort(unique(data$nLevel_c)), collapse = " "), "\n")

ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e7))
models <- list()
rows <- list()

for (q in traits) {
  d <- data %>%
    filter(!is.na(.data[[q]])) %>%
    mutate(trait_c = as.numeric(scale(.data[[q]])))
  n_subj <- nlevels(droplevels(d$SubjectID))
  cat("\n===", q, "subjects", n_subj, "trials", nrow(d), "===\n")
  form <- as.formula(paste(
    "PainChoice ~ nLevel_c * painLevel_c * trait_c",
    "+ (nLevel_c + painLevel_c | SubjectID)"
  ))
  t0 <- proc.time()[["elapsed"]]
  model <- glmer(form, family = binomial, data = d, control = ctrl)
  cat(sprintf("fit %.1fs  singular=%s\n", proc.time()[["elapsed"]] - t0, isSingular(model)))
  models[[q]] <- model
  co <- as.data.frame(summary(model)$coefficients)
  co$Term <- rownames(co)
  co$Trait <- q
  co$N <- n_subj
  co$N_trials <- nrow(d)
  co$singular <- isSingular(model)
  rows[[q]] <- co
  print(round(co[, c("Estimate", "Std. Error", "z value", "Pr(>|z|)")], 4))
}

coef_tab <- bind_rows(rows)
write.csv(coef_tab, file.path(out_dir, "10_individ_diff_wald.csv"), row.names = FALSE)
saveRDS(models, file.path(out_dir, "10_individ_diff_models.rds"))
cat("\nWrote Wald table and models.\n")
