# Subjective value of effort (Table 1).
# Vogel coding: n-back and pain both on 1–5.
# alldata stores nLevel 0–4 and painLevel 6–10 → nLevel+1; painLevel-5.

library(readr)
library(dplyr)

# Run from anywhere: inputs live in the project root; outputs stay in this folder.
args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
here <- dirname(normalizePath(script))
root <- normalizePath(file.path(here, ".."))
dir.create(file.path(here, "Results"), showWarnings = FALSE)

get_AIC <- function(LL, num_params) {
  return(-2 * LL + 2 * num_params)
}

fit_SV_function <- function(func_type, k, data, levels_var) {
  switch(func_type,
         "linear" = k * data[[levels_var]] * 0.1,
         "hyper" = 1 / (1 - k * data[[levels_var]] * 0.1),
         "para" = k * (data[[levels_var]]^2) * 0.1,
         "expo" = exp(k * data[[levels_var]] * 0.1),
         "none" = data[[levels_var]]
  )
}

get_model_LL <- function(params, data, effort_func, pain_func) {
  if (length(params) < 4) {
    if (effort_func != "none") {
      choice_bias <- params[1]
      beta_param <- params[2]
      k_effort <- params[3]
      k_pain <- 1
    } else if (pain_func != "none") {
      choice_bias <- params[1]
      beta_param <- params[2]
      k_pain <- params[3]
      k_effort <- 1
    } else {
      choice_bias <- params[1]
      beta_param <- params[2]
      k_effort <- 1
      k_pain <- 1
    }
  } else {
    choice_bias <- params[1]
    beta_param <- params[2]
    k_effort <- params[3]
    k_pain <- params[4]
  }

  if ((k_effort < 0) || (k_pain < 0)) {
    return(10000)
  }

  sv_effort <- fit_SV_function(effort_func, k_effort, data, "nbackLevel")
  sv_pain <- fit_SV_function(pain_func, k_pain, data, "painLevel")
  sv_both <- sv_pain - sv_effort

  p_pain <- 1 / (1 + exp(beta_param * (choice_bias + sv_both)))
  data <- data %>% mutate(p_pain = p_pain)
  LL <- ifelse(data$TrialChoice == 2, log(p_pain), log(1 - p_pain))

  return(-1 * sum(LL))
}

df <- read_csv(file.path(root, "Combined Data/alldata.csv"), show_col_types = FALSE) %>%
  mutate(TrialChoice = as.numeric(factor(TrialChoice)),
         nbackLevel = nLevel + 1,      # 0–4 → 1–5
         painLevel = painLevel - 5)    # 6–10 → 1–5 (Vogel)

cat("=== STEP 7 PARALLEL (Vogel 1–5 coding), alldata.csv ===\n")
cat("Trials:", nrow(df), "  Subjects:", length(unique(df$SubjectID)), "\n")
cat("nbackLevel:", paste(sort(unique(df$nbackLevel)), collapse = " "), "\n")
cat("painLevel:", paste(sort(unique(df$painLevel)), collapse = " "), "\n\n")

effort_models <- c("linear", "hyper", "para", "expo")
pain_models <- c("none")
model_combinations <- expand.grid(effort_models, pain_models, stringsAsFactors = FALSE)

LL_dict <- list()
AIC_dict <- list()
fit_models_summaries <- list()

for (i in 1:nrow(model_combinations)) {
  model_type_combo <- model_combinations[i, ]
  effort_func <- model_type_combo[[1]]
  pain_func <- model_type_combo[[2]]

  cat("Fitting model:", paste(model_type_combo, collapse = "_"), "\n")

  total_LL <- 0
  total_AIC <- 0
  summary_df <- data.frame()

  for (subject in unique(df$SubjectID)) {
    subj_data <- filter(df, SubjectID == subject)

    arg_array <- c(1, 1, 1)
    res <- tryCatch({
      optim(arg_array, get_model_LL, data = subj_data, effort_func = effort_func,
            pain_func = pain_func, control = list(maxit = 10000))
    }, error = function(e) NULL)

    if (is.null(res)) next

    res_params <- res$par
    if (pain_func == "none") res_params <- c(res_params[1:3], 1)

    total_LL <- total_LL + res$value
    total_AIC <- total_AIC + get_AIC(-1 * res$value, length(res$par))

    summary_df <- bind_rows(summary_df, tibble(
      subj = subject,
      choice_bias = res_params[1],
      beta = res_params[2],
      k_effort = res_params[3],
      k_pain = res_params[4],
      ll = -1 * res$value,
      convergence = res$convergence
    ))
  }

  key <- paste(model_type_combo, collapse = "_")
  LL_dict[[key]] <- total_LL
  AIC_dict[[key]] <- total_AIC
  fit_models_summaries[[key]] <- summary_df

  cat("Total LL:", total_LL, "\n")
  cat("Total AIC:", total_AIC, "\n")
  cat("Subjects fitted:", nrow(summary_df), "\n")
  cat("Convergence failures:", sum(summary_df$convergence != 0, na.rm = TRUE), "\n")
  cat("Median c / beta / k:",
      median(summary_df$choice_bias), "/",
      median(summary_df$beta), "/",
      median(summary_df$k_effort), "\n\n")
}

cat("=== FINAL RESULTS ===\n")
print(LL_dict)
print(AIC_dict)
best <- names(AIC_dict)[which.min(unlist(AIC_dict))]
cat("\nBest model:", best, " AIC =", AIC_dict[[best]], "\n")

out <- bind_rows(lapply(names(AIC_dict), function(k) {
  s <- fit_models_summaries[[k]]
  data.frame(
    form = sub("_none", "", k),
    n_fitted = nrow(s),
    LL = LL_dict[[k]],
    AIC = AIC_dict[[k]],
    med_c = median(s$choice_bias),
    med_beta = median(s$beta),
    med_k = median(s$k_effort),
    conv_fail = sum(s$convergence != 0)
  )
}))
out_csv <- file.path(here, "Results/7_nback_SV_AIC_params.csv")
write.csv(out, out_csv, row.names = FALSE)
cat("Wrote", out_csv, "\n")
