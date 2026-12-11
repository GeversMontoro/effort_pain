# ===================================================================
# MULTILEVEL LOGISTIC REGRESSION ANALYSIS - CHOICE BEHAVIOR
# ===================================================================

args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
here <- dirname(normalizePath(script))
root <- normalizePath(file.path(here, ".."))
dir.create(file.path(here, "Results"), showWarnings = FALSE)
dir.create(file.path(here, "Plots"), showWarnings = FALSE)

library(dplyr)
library(lme4)
library(lmerTest)

# Set seed for reproducibility
set.seed(12345)

cat("=== MULTILEVEL LOGISTIC REGRESSION ANALYSIS ===\n")
cat("Analyzing choice behavior with N-back and Pain levels\n\n")

# Function to fit the core choice model
fit_choice_model <- function(data) {
  # Formula: TrialChoice ~ nLevel_c * painLevel_c + (nLevel_c + painLevel_c + 1 | SubjectID)
  formula <- as.formula("TrialChoice ~ nLevel_c * painLevel_c + (nLevel_c + painLevel_c + 1 | SubjectID)")
  
  cat("Fitting multilevel logistic regression model...\n")
  choicemodel <- glmer(formula, family = "binomial", 
                       control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e+07)), 
                       data = data)
  
  return(choicemodel)
}

# Function to calculate confidence intervals with 5000 bootstrap iterations
calculate_choice_confints <- function(model) {
  cat("Calculating bootstrap confidence intervals (5000 iterations)...\n")
  cat("This may take several minutes...\n\n")
  
  ci <- confint(model, oldNames = FALSE, method = "boot", .progress = "txt", nsim = 5000, seed = 12345)
  return(ci)
}

# Function to fit the null model
fit_null_model <- function(data) {
  cat("Fitting null model...\n")
  nullmodel <- glmer(TrialChoice ~ 1 + (1 | SubjectID), family = "binomial", data = data)
  return(nullmodel)
}

# Function to calculate null model confidence intervals
calculate_null_confints <- function(model) {
  cat("Calculating null model bootstrap confidence intervals (5000 iterations)...\n")
  ci <- confint(model, oldNames = FALSE, method = "boot", .progress = "txt", nsim = 5000, seed = 12345)
  return(ci)
}

# Function to format and display results
display_results <- function(model, ci) {
  cat("\n=== MODEL SUMMARY ===\n")
  print(summary(model))
  
  cat("\n=== BOOTSTRAP CONFIDENCE INTERVALS (5000 iterations) ===\n")
  print(ci)
  
  # Extract key coefficients
  coef_summary <- summary(model)$coefficients
  
  cat("\n=== KEY RESULTS FORMATTED ===\n")
  
  # N-back level effect
  nback_coef <- coef_summary["nLevel_c", "Estimate"]
  nback_se <- coef_summary["nLevel_c", "Std. Error"]
  nback_z <- coef_summary["nLevel_c", "z value"]
  nback_p <- coef_summary["nLevel_c", "Pr(>|z|)"]
  nback_ci <- ci["nLevel_c", ]
  
  cat("N-back Level Effect:\n")
  cat(sprintf("  β = %.2f, SE = %.2f, 95%% CI [%.2f, %.2f], z = %.2f, p = %.3f\n", 
              nback_coef, nback_se, nback_ci[1], nback_ci[2], nback_z, nback_p))
  
  # Pain level effect
  pain_coef <- coef_summary["painLevel_c", "Estimate"]
  pain_se <- coef_summary["painLevel_c", "Std. Error"]
  pain_z <- coef_summary["painLevel_c", "z value"]
  pain_p <- coef_summary["painLevel_c", "Pr(>|z|)"]
  pain_ci <- ci["painLevel_c", ]
  
  cat("Pain Level Effect:\n")
  cat(sprintf("  β = %.2f, SE = %.2f, 95%% CI [%.2f, %.2f], z = %.2f, p = %.3f\n", 
              pain_coef, pain_se, pain_ci[1], pain_ci[2], pain_z, pain_p))
  
  # Interaction effect
  int_coef <- coef_summary["nLevel_c:painLevel_c", "Estimate"]
  int_se <- coef_summary["nLevel_c:painLevel_c", "Std. Error"]
  int_z <- coef_summary["nLevel_c:painLevel_c", "z value"]
  int_p <- coef_summary["nLevel_c:painLevel_c", "Pr(>|z|)"]
  int_ci <- ci["nLevel_c:painLevel_c", ]
  
  cat("N-back × Pain Level Interaction:\n")
  cat(sprintf("  β = %.2f, SE = %.2f, 95%% CI [%.2f, %.2f], z = %.2f, p = %.3f\n", 
              int_coef, int_se, int_ci[1], int_ci[2], int_z, int_p))
  
  # Interpretation
  cat("\n=== INTERPRETATION ===\n")
  if (nback_p < 0.001) {
    cat("N-back Level: Highly significant positive effect (p < .001)\n")
    cat("  → Pain acceptance increases with higher cognitive demand\n")
  } else if (nback_p < 0.05) {
    cat("N-back Level: Significant positive effect\n")
  }
  
  if (pain_p < 0.001) {
    cat("Pain Level: Highly significant negative effect (p < .001)\n")
    cat("  → Cognitive effort chosen when pain intensity is high\n")
  } else if (pain_p < 0.05) {
    cat("Pain Level: Significant negative effect\n")
  }
  
  if (int_p < 0.05) {
    cat("Interaction: Significant interaction between N-back and Pain levels\n")
  }
}

# ===================================================================
# MAIN ANALYSIS
# ===================================================================

# Load the data
cat("Loading data from alldata.csv...\n")
alldata <- read.csv(file.path(root, "Combined Data", "alldata.csv"))

cat("Original data: ", nrow(alldata), " trials from ", length(unique(alldata$SubjectID)), " participants\n")

# Remove trials with RTs > 2 SDs away from the mean
cat("Applying RT filtering (> 2 SDs)...\n")
alldata <- alldata %>%
  group_by(SubjectID) %>%
  mutate(LogRT = log(ChoiceRT),
         z_LogRT = scale(LogRT)) %>%
  ungroup() %>%
  filter(abs(z_LogRT) < 2)

cat("After RT filtering: ", nrow(alldata), " trials remaining\n")

# Prepare variables
cat("Preparing variables...\n")
alldata <- alldata %>%
  mutate(SubjectID = as.factor(SubjectID),
         across(c(A, PainRating), as.numeric),
         TrialChoice = as.numeric(as.factor(TrialChoice)) - 1,
         PainChoice = TrialChoice,
         EffortChoice = abs(TrialChoice - 1),
         nLevel_c = nLevel - 2,          # Center N-back levels
         painLevel_c = painLevel - 8,    # Center pain at the midpoint of the offered intensities
         LogRT2 = log(ChoiceRT),
         painLevel = painLevel + 1,
         nLevel = nLevel + 1)

cat("Final dataset: ", nrow(alldata), " trials from ", length(unique(alldata$SubjectID)), " participants\n\n")

# Run the null model
nullmodel <- fit_null_model(alldata)
nullmodel_ci <- calculate_null_confints(nullmodel)

# Calculate ICC
intercept_variance <- as.numeric(VarCorr(nullmodel)$SubjectID)
ICC <- intercept_variance / (intercept_variance + (pi^2) / 3)

cat("\n=== NULL MODEL RESULTS ===\n")
print(summary(nullmodel))
cat("\nIntraclass Correlation Coefficient (ICC):", round(ICC, 3), "\n")

# Run the main choice model
choicemodel <- fit_choice_model(alldata)
choicemodel_ci <- calculate_choice_confints(choicemodel)

# Display comprehensive results
display_results(choicemodel, choicemodel_ci)

# Model comparison
cat("\n=== MODEL COMPARISON ===\n")
model_comparison <- anova(nullmodel, choicemodel)
print(model_comparison)

cat("\n=== ANALYSIS COMPLETED ===\n")
cat("Multilevel logistic regression analysis completed successfully\n")
cat("Results show the effects of N-back and Pain levels on choice behavior\n") 
