# Trait moderation of self-reports.

args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
here <- dirname(normalizePath(script))
root <- normalizePath(file.path(here, ".."))
dir.create(file.path(here, "Results"), showWarnings = FALSE)
dir.create(file.path(here, "Plots"), showWarnings = FALSE)

library(dplyr)
library(lme4)
library(lmerTest)

traits <- c("NCS", "PCS", "FOP", "MOE", "BAS", "BIS")
all_vars <- c("Concentration", "Control", "Difficulty", "Effort")
eff_vars <- c("Frustration", "Importance", "Enjoyment", "Likeness")
ctrl <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e5))

data <- read.csv(file.path(root, "Combined Data", "alldata.csv")) %>%
  mutate(
    SubjectID = as.factor(SubjectID),
    nLevel_c = nLevel - 2,
    painLevel_c = painLevel - 8,
    PainChoice = as.numeric(TrialChoice == "Pain"),
    EffortChoice = as.numeric(TrialChoice == "N-back")
  )

for (q in traits) {
  data[[q]] <- as.numeric(data[[q]])
}

coef_tab <- function(model, measure, trait, family) {
  s <- coef(summary(model))
  data.frame(
    Family = family,
    Measure = measure,
    Trait = trait,
    Term = rownames(s),
    Estimate = s[, "Estimate"],
    SE = s[, "Std. Error"],
    df = s[, "df"],
    t = s[, "t value"],
    p = s[, "Pr(>|t|)"],
    singular = isSingular(model),
    row.names = NULL
  )
}

rows <- list()

all_form <- paste(
  "~ 0 + PainChoice + EffortChoice",
  "+ PainChoice:(nLevel_c * painLevel_c)",
  "+ EffortChoice:(nLevel_c * painLevel_c)",
  "+ PainChoice:%s + EffortChoice:%s",
  "+ PainChoice:(nLevel_c * painLevel_c):%s",
  "+ EffortChoice:(nLevel_c * painLevel_c):%s",
  "+ (1 | SubjectID)"
)

cat("=== 9c PARALLEL: TRAIT MODERATION, alldata.csv ===\n")
cat("N subjects:", nlevels(data$SubjectID), "  N trials:", nrow(data), "\n\n")

for (v in all_vars) {
  for (q in traits) {
    m <- paste0(q, "_c")
    d <- data %>%
      filter(!is.na(.data[[v]]), !is.na(.data[[q]])) %>%
      mutate(!!m := as.numeric(scale(.data[[q]])))
    form <- as.formula(paste(v, sprintf(all_form, m, m, m, m)))
    cat("all-trial ", v, " x ", q, "  n=", nrow(d),
        "  nsubj=", n_distinct(d$SubjectID), "\n", sep = "")
    model <- tryCatch(
      lmer(form, data = d, REML = TRUE, control = ctrl),
      error = function(e) NULL
    )
    if (is.null(model)) {
      cat("  FAILED\n")
      next
    }
    rows[[length(rows) + 1]] <- coef_tab(model, v, q, "all_trial")
  }
}

nb <- data %>% filter(TrialChoice == "N-back")
for (v in eff_vars) {
  for (q in traits) {
    m <- paste0(q, "_c")
    d <- nb %>%
      filter(!is.na(.data[[v]]), !is.na(.data[[q]])) %>%
      mutate(!!m := as.numeric(scale(.data[[q]])))
    form <- as.formula(paste0(v, " ~ nLevel_c * painLevel_c * ", m, " + (1 | SubjectID)"))
    cat("n-back ", v, " x ", q, "  n=", nrow(d),
        "  nsubj=", n_distinct(d$SubjectID), "\n", sep = "")
    model <- tryCatch(
      lmer(form, data = d, REML = TRUE, control = ctrl),
      error = function(e) NULL
    )
    if (is.null(model)) {
      cat("  FAILED\n")
      next
    }
    rows[[length(rows) + 1]] <- coef_tab(model, v, q, "nback_only")
  }
}

all_coefs <- bind_rows(rows)
all_coefs$is_moderation <- vapply(seq_len(nrow(all_coefs)), function(i) {
  grepl(paste0(all_coefs$Trait[i], "_c"), all_coefs$Term[i], fixed = TRUE)
}, logical(1))

write.csv(all_coefs, file.path(here, "Results", "9c_selfreport_trait_moderation_allcoefs.csv"),
          row.names = FALSE)
cat("Wrote Results/9c_selfreport_trait_moderation_allcoefs.csv  n=",
    nrow(all_coefs), "\n")
