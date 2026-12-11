# Figure 3: parabolic n-back SV (median k from the subjective-value fit, Vogel 1–5)
# plus empirical pain-choice heatmap.

library(readr)
library(dplyr)
library(ggplot2)
library(cowplot)

args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
here <- dirname(normalizePath(script))
root <- normalizePath(file.path(here, ".."))
dir.create(file.path(here, "Plots"), showWarnings = FALSE)

theme_sv <- theme_minimal() +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(size = 20),
    axis.title = element_text(size = 22),
    plot.title = element_blank(),
    plot.subtitle = element_blank(),
    plot.tag = element_text(size = 22, face = "bold"),
    plot.margin = margin(8, 8, 8, 8)
  )

fit_sv <- function(form, k, x) {
  switch(form,
         "linear" = k * x * 0.1,
         "para"   = k * (x^2) * 0.1)
}

nll <- function(params, data, form) {
  x <- data$nbackLevel
  sv <- fit_sv(form, params[3], x)
  p <- 1 / (1 + exp(params[2] * (params[1] + data$painLevel - sv)))
  p <- pmin(pmax(p, 1e-12), 1 - 1e-12)
  LL <- ifelse(data$TrialChoice == 2, log(p), log(1 - p))
  -sum(LL, na.rm = TRUE)
}

raw <- read_csv(file.path(root, "Combined Data/alldata.csv"), show_col_types = FALSE) %>%
  mutate(
    TrialChoice_f = factor(TrialChoice),
    TrialChoice = as.numeric(factor(TrialChoice)),
    nbackLevel = nLevel + 1,
    painLevel = painLevel - 5
  )

# Median k from per-subject parabolic MLE (Results/7_nback_SV_AIC_params.csv)
k_para <- 1.02317268099771
cat("Parabolic median k =", round(k_para, 4), "\n")

make_curve <- function(form, k) {
  pts <- data.frame(nback = 0:4)
  pts$sv <- fit_sv(form, k, pts$nback + 1)
  ggplot(pts, aes(x = nback, y = sv)) +
    geom_point(size = 0) +
    geom_line(linewidth = 1, color = "black") +
    scale_x_continuous(breaks = 0:4, limits = c(0, 4)) +
    labs(x = "N-back Level", y = "Subjective Value of Effort") +
    theme_sv +
    theme(aspect.ratio = 1)
}

pA_para <- make_curve("para", k_para)

# Heatmap: same category order and colors; empirical choice rates
labs5 <- c("Very Low", "Low", "Medium", "High", "Very High")
heat <- raw %>%
  mutate(
    sv_effort_cat = factor(labs5[nLevel + 1], levels = labs5),
    pain_cat = factor(labs5[painLevel], levels = labs5)
  ) %>%
  group_by(sv_effort_cat, pain_cat) %>%
  summarise(pain_choice_percent = mean(TrialChoice_f == "Pain") * 100, .groups = "drop")

pB <- ggplot(heat, aes(x = pain_cat, y = sv_effort_cat, fill = pain_choice_percent)) +
  geom_tile(color = "white") +
  scale_fill_gradient(low = "#4B0082", high = "yellow", name = "Pain Choice (%)",
                      breaks = c(20, 40, 60), labels = c("20", "40", "60")) +
  theme_minimal() +
  labs(x = "Pain Level", y = "SV Effort Value") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 16),
        axis.text.y = element_text(size = 16),
        axis.title = element_text(size = 20),
        legend.title = element_text(size = 16),
        legend.text = element_text(size = 15),
        aspect.ratio = 1,
        plot.tag = element_text(size = 22, face = "bold"),
        plot.margin = margin(8, 12, 8, 8))

fig_para <- plot_grid(pA_para, pB, labels = c("A", "B"), label_size = 24,
                      nrow = 1, rel_widths = c(0.92, 1.2))
out_fig <- file.path(here, "Plots/Fig3_SV_of_effort.png")
ggsave(out_fig, fig_para, width = 13.2, height = 6.6, dpi = 300, bg = "white")

cat("Wrote", out_fig, "\n")
cat("Para SV at n-back 0-4:", paste(round(fit_sv("para", k_para, 1:5), 2), collapse = ", "), "\n")
