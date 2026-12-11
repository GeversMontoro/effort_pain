# Figure 9: reaction-time density and heatmap, drawn like Plots/RT_Figure8_AB.png
# (script 12_RT_Figure8_AB.R): same colors, legend, axis titles, and
# heatmap orientation. Trials match the RT model: within-person |z(log RT)| < 2.
# Axis numbers stay 0-4, as in that figure. Pain in alldata is stored 6-10.

library(dplyr)
library(ggplot2)
library(ggpubr)

args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
here <- dirname(normalizePath(script))
root <- normalizePath(file.path(here, ".."))
dir.create(file.path(here, "Plots"), showWarnings = FALSE)

d <- read.csv(file.path(root, "Combined Data", "alldata.csv")) %>%
  filter(is.finite(ChoiceRT), ChoiceRT > 0) %>%
  group_by(SubjectID) %>%
  mutate(z_logRT = as.numeric(scale(log(ChoiceRT)))) %>%
  ungroup() %>%
  filter(abs(z_logRT) < 2) %>%
  mutate(
    TrialChoice = factor(TrialChoice, levels = c("N-back", "Pain")),
    nbackLevel = nLevel,
    painLevel = painLevel - 6
  )

cat("Trials", nrow(d), " subjects", n_distinct(d$SubjectID), "\n")
cat("Mean RT effort", round(mean(d$ChoiceRT[d$TrialChoice == "N-back"])),
    " pain", round(mean(d$ChoiceRT[d$TrialChoice == "Pain"])), "\n")

big_theme <- theme_minimal(base_size = 16) +
  theme(
    panel.grid = element_blank(),
    legend.title = element_text(size = 16),
    legend.text = element_text(size = 15),
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 14),
    legend.key.size = unit(0.85, "cm"),
    plot.margin = margin(8, 8, 8, 8)
  )

# Density uses the same window as the previous figure (that axis topped out at 7201 ms).
# The handful of slower trials stay in the heatmap means.
pA <- ggplot(d, aes(x = ChoiceRT, fill = TrialChoice)) +
  geom_density(alpha = 0.5, color = "black", linewidth = 0.4) +
  scale_fill_manual(
    name = "Choice Type",
    labels = c("Effort Choice", "Pain Choice"),
    values = c("N-back" = "#00BFC4", "Pain" = "#F8766D")
  ) +
  scale_x_continuous(limits = c(0, 7600), breaks = seq(0, 6000, 2000)) +
  labs(x = "Reaction Time (ms)", y = "Density") +
  big_theme +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.62, 0.58),
    legend.justification = c(0.5, 0.5),
    legend.background = element_blank(),
    legend.margin = margin(0, 0, 0, 0)
  )

summary_data_rt <- d %>%
  group_by(nbackLevel, painLevel) %>%
  summarize(mean_ResponseTime = mean(ChoiceRT, na.rm = TRUE), .groups = "drop")

pB <- ggplot(summary_data_rt,
             aes(x = factor(painLevel), y = factor(nbackLevel), fill = mean_ResponseTime)) +
  geom_tile(color = "white", linewidth = 0.6) +
  scale_fill_gradient(low = "#4B0082", high = "yellow", name = "Mean RT (ms)") +
  labs(x = "Pain Level", y = "N-back Level") +
  coord_fixed() +
  guides(fill = guide_colorbar(barwidth = 0.9, barheight = 8)) +
  big_theme

combined <- ggarrange(
  pA, pB,
  labels = c("A", "B"),
  font.label = list(size = 22, face = "bold", family = "sans"),
  ncol = 2, nrow = 1,
  widths = c(0.82, 1.2)
)

out <- file.path(here, "Plots", "Fig9_RT_density_heatmap.png")
ggsave(out, plot = combined, width = 14, height = 6.2, dpi = 300, bg = "white")
cat("Wrote", out, "\n")
print(summary_data_rt)
