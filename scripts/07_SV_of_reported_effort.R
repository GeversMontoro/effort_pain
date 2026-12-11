# Parabolic subjective value of reported effort. Pain and effort on 1-5.
# Same horse race as the Nelder-Mead comparison (AIC 5426 vs n-back 4339):
# optim() default Nelder-Mead, start (1, 1, 1), k < 0 rejected.
# Pain trials use the person's mean reported effort at that n-back.

library(readr)
library(dplyr)
library(lme4)
library(lmerTest)

args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
here <- dirname(normalizePath(script))
root <- normalizePath(file.path(here, ".."))
dir.create(file.path(here, "Results"), showWarnings = FALSE, recursive = TRUE)

get_nll <- function(params, data) {
  if (params[3] < 0) return(10000)
  sv <- params[3] * (data$Effort ^ 2) * 0.1
  p <- 1 / (1 + exp(params[2] * (params[1] + data$painLevel - sv)))
  p <- pmin(pmax(p, 1e-12), 1 - 1e-12)
  ll <- ifelse(data$TrialChoice == 2, log(p), log(1 - p))
  -sum(ll)
}

raw <- read_csv(file.path(root, "Combined Data/alldata.csv"), show_col_types = FALSE) %>%
  mutate(
    TrialChoice_f = factor(TrialChoice),
    TrialChoice = as.numeric(factor(TrialChoice)),
    Effort_raw = round(scales::rescale(Effort, to = c(1, 5), from = range(Effort, na.rm = TRUE))),
    painLevel = painLevel - 5
  )

nb_means <- raw %>%
  filter(TrialChoice_f == "N-back", !is.na(Effort_raw)) %>%
  group_by(SubjectID, nLevel) %>%
  summarise(E_nback = mean(Effort_raw), .groups = "drop")
lvl_means <- raw %>%
  filter(TrialChoice_f == "N-back", !is.na(Effort_raw)) %>%
  group_by(nLevel) %>%
  summarise(E_lvl = mean(Effort_raw), .groups = "drop")

df <- raw %>%
  left_join(nb_means, by = c("SubjectID", "nLevel")) %>%
  left_join(lvl_means, by = "nLevel") %>%
  mutate(
    Effort = case_when(
      TrialChoice_f == "N-back" & !is.na(Effort_raw) ~ Effort_raw,
      !is.na(E_nback) ~ E_nback,
      TRUE ~ E_lvl
    )
  ) %>%
  filter(!is.na(Effort))

cat("Trials", nrow(df), " subjects", n_distinct(df$SubjectID), "\n")
cat("Pain trials imputed from the person:",
    sum(df$TrialChoice_f == "Pain" & !is.na(df$E_nback)), "\n")
cat("Pain trials imputed from the sample:",
    sum(df$TrialChoice_f == "Pain" & is.na(df$E_nback)), "\n")

rows <- list()
for (sid in unique(df$SubjectID)) {
  sub <- df[df$SubjectID == sid, ]
  res <- tryCatch(
    optim(c(1, 1, 1), get_nll, data = sub, control = list(maxit = 10000)),
    error = function(e) NULL
  )
  if (is.null(res) || !is.finite(res$value)) next
  rows[[length(rows) + 1]] <- data.frame(
    SubjectID = sid, c = res$par[1], beta = res$par[2], k = res$par[3],
    nll = res$value, conv = res$convergence
  )
}
par <- bind_rows(rows)
cat("Fitted", nrow(par), " conv failures", sum(par$conv != 0), "\n")
cat(sprintf("NLL %.2f  AIC %.2f\n", sum(par$nll), 2 * sum(par$nll) + 2 * 3 * nrow(par)))
cat(sprintf("Median c %.4f  beta %.4f  k %.4f\n",
            median(par$c), median(par$beta), median(par$k)))

# SV from each person's parabolic k, then its association with n-back level
df <- df %>%
  left_join(par %>% select(SubjectID, k), by = "SubjectID") %>%
  mutate(sv = k * (Effort ^ 2) * 0.1)
m <- lmer(sv ~ nLevel + (1 | SubjectID), data = df)
s <- coef(summary(m))
est <- s["nLevel", "Estimate"]
se <- s["nLevel", "Std. Error"]
cat(sprintf("SV ~ nLevel: beta %.3f  [%.3f, %.3f]  p = %.4g\n",
            est, est - 1.96 * se, est + 1.96 * se, s["nLevel", "Pr(>|t|)"]))
print(round(s, 4))

# At matched SV, what does median c imply for P(pain)?
mc <- median(par$c); mb <- median(par$beta)
pp <- 1 / (1 + exp(mb * mc))
cat(sprintf("At SV_pain = SV_effort, median c implies P(pain) = %.3f\n", pp))

write.csv(par, file.path(here, "Results/11e_SVRE_para_subject_params.csv"), row.names = FALSE)
