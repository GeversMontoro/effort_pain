# Figure 5: effort-trial ratings vs N-back, one line per pain level.
# Ratings stay on the 0-100 slider.
# Pain 6-10 is labeled as 1-5 intensities (10/100 ... 80/100).

library(dplyr)
library(ggplot2)
library(gridExtra)
library(grid)

args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
here <- dirname(normalizePath(script))
root <- normalizePath(file.path(here, ".."))
dir.create(file.path(here, "Plots"), showWarnings = FALSE)

raw <- read.csv(file.path(root, "Combined Data", "alldata.csv")) %>%
  filter(TrialChoice == "N-back") %>%
  mutate(
    SubjectID = factor(SubjectID),
    nback = nLevel,
    pain_lab = factor(
      painLevel - 5,
      levels = 1:5,
      labels = c("10/100", "28/100", "45/100", "63/100", "80/100")
    )
  )

subj_mean <- function(df, y) {
  df %>%
    filter(!is.na(.data[[y]])) %>%
    group_by(SubjectID, nback, pain_lab) %>%
    summarise(y = mean(.data[[y]], na.rm = TRUE), .groups = "drop") %>%
    group_by(nback, pain_lab) %>%
    summarise(
      mean = mean(y, na.rm = TRUE),
      se = sd(y, na.rm = TRUE) / sqrt(n()),
      n = n(),
      .groups = "drop"
    )
}

pain5_cols <- c(
  "10/100" = "#C6DBEF",
  "28/100" = "#9ECAE1",
  "45/100" = "#6BAED6",
  "63/100" = "#3182BD",
  "80/100" = "#08519C"
)

theme_three <- theme_classic(base_size = 13) +
  theme(
    panel.grid = element_blank(),
    legend.position = "bottom",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 11),
    axis.title = element_text(size = 13),
    axis.text = element_text(size = 11, color = "black"),
    plot.title = element_text(size = 14, face = "bold", hjust = 0),
    plot.margin = margin(6, 8, 4, 6)
  )

panel_vs_nback <- function(df, y, title, show_legend = FALSE) {
  d <- subj_mean(df, y)
  ggplot(d, aes(nback, mean, color = pain_lab, fill = pain_lab, group = pain_lab)) +
    geom_ribbon(aes(ymin = mean - se, ymax = mean + se), alpha = 0.18, color = NA) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 2.1) +
    scale_color_manual(values = pain5_cols, name = "Pain level") +
    scale_fill_manual(values = pain5_cols, name = "Pain level") +
    scale_x_continuous(breaks = 0:4, labels = 0:4) +
    scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25), expand = c(0, 0)) +
    labs(title = title, x = "N-back level", y = y) +
    guides(
      color = guide_legend(nrow = 1, override.aes = list(linewidth = 1.2, size = 3, alpha = 1)),
      fill = guide_legend(nrow = 1)
    ) +
    theme_three +
    theme(legend.position = if (show_legend) "bottom" else "none")
}

cat("Effort trials:", nrow(raw), " subjects:", nlevels(raw$SubjectID), "\n")
for (v in c("Enjoyment", "Frustration", "Importance")) {
  cat("\n", v, "\n", sep = "")
  print(as.data.frame(subj_mean(raw, v)), digits = 3)
}

pA <- panel_vs_nback(raw, "Enjoyment", "A. Enjoyment")
pB <- panel_vs_nback(raw, "Frustration", "B. Frustration")
pC <- panel_vs_nback(raw, "Importance", "C. Importance", show_legend = TRUE)

gC <- ggplotGrob(pC)
leg <- gC$grobs[[which(sapply(gC$grobs, function(x) x$name) == "guide-box")]]
pC_noleg <- pC + theme(legend.position = "none")

fig3 <- arrangeGrob(
  arrangeGrob(pA, pB, pC_noleg, ncol = 3),
  leg,
  nrow = 2,
  heights = c(1, 0.12)
)

out <- file.path(here, "Plots", "Fig5_effort_ratings.png")
ggsave(out, fig3, width = 11.4, height = 4.4, dpi = 300, bg = "white")
cat("Wrote", out, "\n")
