# Load necessary libraries
args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
here <- dirname(normalizePath(script))
root <- normalizePath(file.path(here, ".."))
dir.create(file.path(here, "Results"), showWarnings = FALSE)
dir.create(file.path(here, "Plots"), showWarnings = FALSE)

library(readr)
library(dplyr)
library(ggplot2)

cat("=== STEP 6: PAIN CHOICE HEATMAP ===\n")
cat("Generating heatmap showing raw choice behavior by N-back and pain levels\n\n")

# Load the data and recode levels to match the figure axes
df <- read_csv(file.path(root, "Combined Data", "alldata.csv")) %>%
  mutate(nbackLevel = nLevel + 1,
         painLevel = painLevel - 5,
         # Create pain level labels with /100 format
         painLevel_label = case_when(
           painLevel == 1 ~ "10/100",
           painLevel == 2 ~ "28/100",
           painLevel == 3 ~ "45/100",
           painLevel == 4 ~ "63/100",
           painLevel == 5 ~ "80/100"
         ))

cat("Data loaded successfully!\n")
cat("Total trials:", nrow(df), "\n")
cat("Unique subjects:", length(unique(df$SubjectID)), "\n")
cat("N-back levels:", sort(unique(df$nbackLevel)), "\n")
cat("Pain levels:", sort(unique(df$painLevel)), "\n\n")

# Calculate the percentage of Pain choices for each combination of nbackLevel and painLevel
choice_summary_heatmap <- df %>%
  group_by(nbackLevel, painLevel, painLevel_label) %>%
  summarize(pain_choice_percent = mean(TrialChoice == "Pain") * 100, .groups = "drop")

cat("Choice percentages calculated for", nrow(choice_summary_heatmap), "N-back/pain level combinations\n")

# Create the heatmap with yellow to purple gradient
pain_choice_heatmap <- ggplot(choice_summary_heatmap, aes(x = factor(painLevel_label), y = factor(nbackLevel), fill = pain_choice_percent)) +
  geom_tile(color = "white") +
  scale_fill_gradient(low = "#4B0082", high = "yellow", name = "Pain Choice (%)") +
  theme_minimal() +
  labs(
    title = "Pain Choice Behavior Heatmap",
    subtitle = "Percentage of trials where participants chose pain over cognitive effort",
    x = "Pain Level", 
    y = "N-back Level (Cognitive Effort)"
  ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(size = 14, face = "bold"),
        plot.subtitle = element_text(size = 12))

# Display the heatmap
print(pain_choice_heatmap)

# Save the heatmap
ggsave(file.path(here, "Plots", "Fig2_Choice_behavior.png"),
       plot = pain_choice_heatmap,
       width = 10, height = 8,
       dpi = 300)

cat("\n=== HEATMAP COMPLETED ===\n")
cat("Heatmap saved as: Plots/Fig2_Choice_behavior.png\n")
cat("Color interpretation: Purple = Low pain choice %, Yellow = High pain choice %\n")
cat("This visualization shows the foundational choice behavior patterns\n")
cat("before computational modeling in the next step.\n\n")

# Print summary statistics
cat("=== CHOICE BEHAVIOR SUMMARY ===\n")
overall_pain_choice <- mean(df$TrialChoice == "Pain") * 100
cat("Overall pain choice percentage:", round(overall_pain_choice, 1), "%\n")

# Show range of choice percentages across conditions
cat("Pain choice % range across conditions:", 
    round(min(choice_summary_heatmap$pain_choice_percent), 1), "% to", 
    round(max(choice_summary_heatmap$pain_choice_percent), 1), "%\n")



cat("\nReady for Step 7: Computational Modeling\n")
