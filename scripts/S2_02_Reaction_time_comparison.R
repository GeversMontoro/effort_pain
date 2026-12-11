# ===== PREP STEP: GENERATE COMBINED AUC + RT CSV =====
# (mousetrap used only for AUC if needed)
args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
here <- dirname(normalizePath(script))
root <- normalizePath(file.path(here, ".."))
dir.create(file.path(here, "Results"), showWarnings = FALSE)
dir.create(file.path(here, "Plots"), showWarnings = FALSE)

library(dplyr)

# Load raw data
raw_data <- read.csv(file.path(root, "Combined Data", "combined_data_N.csv"))

# Define AUC calculation
calculate_auc <- function(xpos, ypos, end_x, end_y) {
  slope <- (end_y - 0) / (end_x - 0)
  direct_y <- slope * xpos
  auc <- sum(abs(ypos - direct_y))
  return(auc)
}

# Calculate AUC for each trial based on choice type
raw_data <- raw_data %>%
  rowwise() %>%
  mutate(
    AUC = if_else(
      ChooseTask.RESP == "{NbackButton}",
      calculate_auc(c_across(contains("xpos")), c_across(contains("ypos")), -1, 1),
      calculate_auc(c_across(contains("xpos")), c_across(contains("ypos")), 1, 1)
    )
  )

# Save the combined data with AUC + RT
write.csv(raw_data, file.path(root, "Combined Data", "combined_data_AUC_RT.csv"), row.names = FALSE)
cat("✅ Combined AUC + RT file created: ./Combined Data/combined_data_AUC_RT.csv\n\n")


# ===== STEP 12: RT MLM PLOTS =====
# RT analysis extracted from Fig4_RT_CGM.R focusing only on reaction time components

# Load necessary libraries
library(dplyr)
library(ggplot2)
library(boot)
library(ggpubr)
library(scales)
library(lme4)  # For mixed models
library(sjPlot)
library(lmerTest)  # For mixed models p value
library(car)  # For contrast testing (contest function)

cat("=== STEP 12: RT MLM PLOTS ===\n")
cat("Analyzing reaction time patterns using mixed-effects models\n")
cat("Extracted from Fig4_RT_CGM.R - RT components only\n\n")

# Load the combined data with AUC and RT calculations
data <- read.csv(file.path(root, "Combined Data", "combined_data_AUC_RT.csv"))

cat("Data loaded successfully!\n")
cat("Total trials:", nrow(data), "\n")
cat("Unique subjects:", length(unique(data$Subject)), "\n\n")

# Create necessary variables for RT analysis
data$LogRT2 <- log(data$Reaction.Time..ms.)
data$SubjectID <- as.factor(data$Subject)
data$TrialChoice <- as.numeric(as.factor(data$ChooseTask.RESP))
data$TrialChoice <- data$TrialChoice - 1
data$PainChoice <- data$TrialChoice #Codes EffortChoice=0, Painchoice=1
data$EffortChoice <- abs(data$TrialChoice - 1) #Codes EffortChoice=1, Painchoice=0
data$nLevel_c <- data$nbackLevel - 2
data$painLevel_c <- data$painLevel - 2

# Create 'TrialCounter' by extracting the numeric part of 'mt_id'
data$TrialCounter <- as.numeric(gsub("id", "", data$mt_id))

# Calculate mean and standard deviation for RT filtering
mean_rt <- mean(data$Reaction.Time..ms., na.rm = TRUE)
sd_rt <- sd(data$Reaction.Time..ms., na.rm = TRUE)

# Set dynamic limits based on 2 standard deviations for RT
rt_upper_limit <- mean_rt + 2 * sd_rt

cat("RT filtering parameters:\n")
cat("Mean RT:", round(mean_rt, 2), "ms\n")
cat("SD RT:", round(sd_rt, 2), "ms\n")
cat("Upper limit (mean + 2*SD):", round(rt_upper_limit, 2), "ms\n\n")

# Filter data using calculated limits for RT only
data_filtered <- data %>%
  filter(Reaction.Time..ms. <= rt_upper_limit)

cat("After RT filtering:\n")
cat("Remaining trials:", nrow(data_filtered), "\n")
cat("Trials removed:", nrow(data) - nrow(data_filtered), "\n\n")

# Calculate RT t-test and display results
rt_p_value <- t.test(Reaction.Time..ms. ~ ChooseTask.RESP, data = data_filtered)$p.value
cat("RT t-test p-value:", format(rt_p_value, digits = 3), "\n\n")

# Plot RT distribution with p-value annotation
rt_density_plot <- ggplot(data_filtered, aes(x = Reaction.Time..ms., fill = ChooseTask.RESP)) +
  geom_density(alpha = 0.5) +
  labs(title = "Distribution of Reaction Time by Choice Type", 
       x = "Reaction Time (ms)", 
       y = "Density", 
       fill = "Choice Type") +
  theme_minimal() +
  scale_fill_manual(labels = c("Effort Choice", "Pain Choice"), 
                    values = c("{NbackButton}" = "#00BFC4", "{PainLevelButton}" = "#F8766D")) +
  annotate("text", x = Inf, y = Inf, 
           label = paste("p =", format(rt_p_value, digits = 3)), 
           hjust = 1.1, vjust = 2) +
  theme(panel.grid = element_blank())

print(rt_density_plot)

# Summarize response time by nbackLevel and painLevel
summary_data_rt <- data_filtered %>%
  group_by(nbackLevel, painLevel) %>%
  summarize(mean_ResponseTime = mean(Reaction.Time..ms., na.rm = TRUE), .groups = "drop")

cat("RT summary by conditions:\n")
print(summary_data_rt)

# Create the heatmap for RT with numerical axes and yellow-purple gradient
rt_heatmap <- ggplot(summary_data_rt, aes(x = factor(nbackLevel), y = factor(painLevel), fill = mean_ResponseTime)) +
  geom_tile(color = "white") +
  scale_fill_gradient(low = "#4B0082", high = "yellow", name = "Mean RT (ms)") +
  theme_minimal() +
  labs(title = "Mean Reaction Time by N-back and Pain Levels", 
       x = "N-back Level", 
       y = "Pain Level") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(rt_heatmap)

# ===== SPLIT HEATMAPS BY CHOICE TYPE =====
cat("\n=== CREATING SPLIT HEATMAPS BY CHOICE TYPE ===\n")

# Calculate RT by choice type and condition
rt_by_choice <- data_filtered %>%
  group_by(nbackLevel, painLevel, ChooseTask.RESP) %>%
  summarize(mean_ResponseTime = mean(Reaction.Time..ms., na.rm = TRUE), .groups = "drop")

# Pain choices heatmap with numerical axes
pain_rt_heatmap <- rt_by_choice %>%
  filter(ChooseTask.RESP == "{PainLevelButton}") %>%
  ggplot(aes(x = factor(nbackLevel), y = factor(painLevel), fill = mean_ResponseTime)) +
  geom_tile(color = "white") +
  scale_fill_gradient(low = "#4B0082", high = "yellow", name = "Mean RT (ms)") +
  theme_minimal() +
  labs(title = "Mean RT: Pain Choices", 
       x = "N-back Level", 
       y = "Pain Level") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Effort choices heatmap with numerical axes
effort_rt_heatmap <- rt_by_choice %>%
  filter(ChooseTask.RESP == "{NbackButton}") %>%
  ggplot(aes(x = factor(nbackLevel), y = factor(painLevel), fill = mean_ResponseTime)) +
  geom_tile(color = "white") +
  scale_fill_gradient(low = "#4B0082", high = "yellow", name = "Mean RT (ms)") +
  theme_minimal() +
  labs(title = "Mean RT: Effort Choices", 
       x = "N-back Level", 
       y = "Pain Level") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Combine split heatmaps
split_rt_heatmaps <- ggpubr::ggarrange(pain_rt_heatmap, effort_rt_heatmap,
                                       nrow = 1, ncol = 2,
                                       common.legend = TRUE, legend = "right")

print(split_rt_heatmaps)

# ===== MIXED-EFFECTS MODEL FOR RT =====
cat("\n=== MIXED-EFFECTS MODEL ANALYSIS ===\n")

# Use the filtered data for modeling
RTdata <- data_filtered

# Use k_effort parameter from computational modeling
k_effort <- 1.218015  # From Step 8 SV effort curve analysis

cat("Using k_effort parameter:", k_effort, "\n")

# Compute 'sv_effort_avg' based on 'nbackLevel' using parabolic function
RTdata$sv_effort_avg <- k_effort * (RTdata$nbackLevel^2)

# Create centered version of 'sv_effort_avg' (scaled without standard deviation)
RTdata$sv_effort_avg_c <- scale(RTdata$sv_effort_avg, scale = F)

cat("SV effort values computed using parabolic transformation\n")
cat("SV effort range:", round(range(RTdata$sv_effort_avg), 2), "\n\n")

# Fit the mixed-effects model with lmer
cat("Fitting mixed-effects model for RT...\n")
RTmodel1.0 <- lmer(LogRT2 ~ 0 
                   + PainChoice + EffortChoice
                   + PainChoice:(sv_effort_avg_c + painLevel_c + TrialCounter)
                   + EffortChoice:(sv_effort_avg_c + painLevel_c + TrialCounter)
                   + (0 
                      + PainChoice + EffortChoice
                      + PainChoice:(sv_effort_avg_c + painLevel_c + TrialCounter)
                      + EffortChoice:(sv_effort_avg_c + painLevel_c + TrialCounter)
                      || SubjectID),
                   control = lmerControl(optCtrl = list(xtol_abs = 1e-8, ftol_abs = 1e-8, maxfun = 1e+07)),
                   data = RTdata)

# Print the model summary
cat("Mixed-effects model fitted successfully!\n\n")
print(summary(RTmodel1.0))

# ===== BOOTSTRAPPING FOR CONFIDENCE INTERVALS =====
cat("\n=== BOOTSTRAPPING ANALYSIS ===\n")
cat("Performing bootstrapping with 5000 iterations...\n")

# Define a function to extract fixed effects from the model
extract_fixed_effects <- function(model) {
  fixef(model)
}

# Perform bootstrapping with 5000 iterations
set.seed(123)
bootstrap_results <- bootMer(RTmodel1.0, 
                             FUN = extract_fixed_effects, 
                             nsim = 5000,
                             type = "parametric")

cat("Bootstrapping completed!\n")

# Calculate 95% confidence intervals for each fixed effect
conf_intervals <- apply(bootstrap_results$t, 2, function(x) quantile(x, probs = c(0.025, 0.975)))

# Display the confidence intervals in a readable format
conf_intervals_df <- as.data.frame(t(conf_intervals))
colnames(conf_intervals_df) <- c("2.5%", "97.5%")
conf_intervals_df$Estimate <- fixef(RTmodel1.0)

cat("\n=== BOOTSTRAP CONFIDENCE INTERVALS ===\n")
print(conf_intervals_df)

# ===== CONTRAST TESTING =====
cat("\n=== CONTRAST TESTING ===\n")

# Test for the difference between PainChoice:painLevel_c and EffortChoice:sv_effort_avg_c
contrast_1 <- contest(RTmodel1.0, L = c(0, 0, 0, 1, 0, -1, 0, 0))
cat("Contrast 1 - PainChoice:painLevel_c vs EffortChoice:sv_effort_avg_c:\n")
print(summary(contrast_1))

# Test for the difference between PainChoice:sv_effort_avg_c and EffortChoice:painLevel_c
contrast_2 <- contest(RTmodel1.0, L = c(0, 0, 1, 0, 0, 0, -1, 0))
cat("Contrast 2 - PainChoice:sv_effort_avg_c vs EffortChoice:painLevel_c:\n")
print(summary(contrast_2))

# Test for the difference between PainChoice:TrialCounter and EffortChoice:TrialCounter
contrast_3 <- contest(RTmodel1.0, L = c(0, 0, 0, 0, 1, 0, 0, -1))
cat("Contrast 3 - PainChoice:TrialCounter vs EffortChoice:TrialCounter:\n")
print(summary(contrast_3))

# ===== MODEL VISUALIZATION =====
cat("\n=== GENERATING MODEL PLOTS ===\n")

# Plot non-intercept terms (PainChoice and EffortChoice effects)
p1 <- plot_model(RTmodel1.0,
                 group.terms = c(1,2,1,1,1,2,2,2),
                 order.terms = c(1,2,5,8,3,6,4,7),
                 axis.labels = c("Pain Level",
                                 "Pain Level",
                                 expression(paste(italic("SV")[effort])),
                                 expression(paste(italic("SV")[effort])),
                                 "Trial Number",
                                 "Trial Number",
                                 "(Effort Intercept)",
                                 "(Pain Intercept)"),
                 title = "", 
                 axis.title = "RT effect estimates", 
                 wrap.labels = 10,                   
                 show.values = TRUE,                 
                 value.size = 14/.pt,                 
                 value.offset = .4,                  
                 line.size = .5,                     
                 vline.color = 'gray') +             
  ylim(-.1, .2) +                                   
  guides(colour = "legend") +                       
  labs(colour = "") +                               
  scale_colour_manual(labels = c("Pain Choice", "Effort Choice"),
                      values = c("#d95f02", "#7570b3")) +
  theme_sjplot2() +                                 
  theme(legend.position = "bottom",                 
        text = element_text(size = 14),
        axis.text.y = element_text(size = 16),  # Slightly bigger y-axis labels
        plot.title = element_blank(),
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA))             

# Plot intercepts (for Pain and Effort intercepts)
p2 <- plot_model(RTmodel1.0,
                 group.terms = c(1,2,1,1,1,2,2,2),
                 order.terms = c(1,2,5,8,3,6,4,7),
                 title = "", 
                 axis.title = "RT effect estimates",
                 wrap.labels = 10,                   
                 show.values = TRUE,                 
                 value.size = 14/.pt,                 
                 value.offset = .4,                  
                 line.size = .5) +                   
  ylim(7, 9) +                                
  guides(colour = "legend") +                       
  labs(colour = "") +                               
  scale_colour_manual(labels = c("Pain Choice", "Effort Choice"),
                      values = c("#d95f02", "#7570b3")) +
  theme_sjplot2() +                                 
  theme(legend.position = "bottom",                 
        text = element_text(size = 14),
        axis.text.y = element_blank(),              
        axis.line.y = element_blank(),
        plot.title = element_blank(),
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA))              

# Combine both plots (Non-intercept + Intercept)
combined_plot <- ggpubr::ggarrange(p1, p2,
                                   nrow = 1,
                                   widths = c(2, 1),
                                   legend = "top",
                                   common.legend = TRUE)

print(combined_plot)

# Save plots
ggsave(file.path(here, "Plots", "RT_Density_Distribution.png"), plot = rt_density_plot, width = 10, height = 6, dpi = 300)
ggsave(file.path(here, "Plots", "RT_Heatmap_by_Conditions.png"), plot = rt_heatmap, width = 8, height = 6, dpi = 300)
ggsave(file.path(here, "Plots", "RT_Split_Heatmaps_by_Choice.png"), plot = split_rt_heatmaps, width = 12, height = 6, dpi = 300)
ggsave(file.path(here, "Plots", "RT_Mixed_Effects_Model.png"), plot = combined_plot, width = 12, height = 8, dpi = 300)

cat("\n=== STEP 12 COMPLETED ===\n")
cat("RT analysis completed with mixed-effects modeling\n")
cat("Bootstrapping performed with 5000 iterations\n")
cat("Plots saved:\n")
cat("- RT_Density_Distribution.png\n")
cat("- RT_Heatmap_by_Conditions.png\n")
cat("- RT_Split_Heatmaps_by_Choice.png\n")
cat("- RT_Mixed_Effects_Model.png\n")
cat("Ready for next analysis step!\n") 
