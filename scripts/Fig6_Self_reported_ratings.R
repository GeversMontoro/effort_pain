# Figure 6: all-trial ratings.
# Left column: effort choices, lines = pain on offer.
# Right column: pain choices, lines = N-back on offer.
# Ratings are shown on the 0-100 scale. Reported effort, stored 1-5,
# is rescaled with (effort - 1) x 25.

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
  mutate(
    SubjectID = factor(SubjectID),
    TrialChoice = factor(TrialChoice, levels = c("N-back", "Pain")),
    nback = nLevel,
    pain = painLevel - 5,
    nback_lab = factor(nLevel, levels = 0:4,
                       labels = c("0-back", "1-back", "2-back", "3-back", "4-back")),
    pain_lab = factor(painLevel - 5, levels = 1:5,
                      labels = c("10/100", "28/100", "45/100", "63/100", "80/100")),
    Effort = (Effort - 1) * 25
  )

subj_mean <- function(df, y, ...) {
  df %>%
    filter(!is.na(.data[[y]])) %>%
    group_by(SubjectID, ...) %>%
    summarise(y = mean(.data[[y]], na.rm = TRUE), .groups = "drop") %>%
    group_by(...) %>%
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
nback5_red <- c(
  "0-back" = "#FCBBA1",
  "1-back" = "#FC9272",
  "2-back" = "#FB6A4A",
  "3-back" = "#DE2D26",
  "4-back" = "#A50F15"
)

theme_three <- theme_classic(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    legend.position = "bottom",
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
    axis.title = element_text(size = 11),
    axis.text = element_text(size = 10, color = "black"),
    plot.title = element_text(size = 12, face = "bold", hjust = 0)
  )

panel_choice_nback <- function(df, y, pal, title = NULL, ylab = y, show_x = FALSE) {
  d <- subj_mean(df, y, nback, pain_lab)
  ggplot(d, aes(nback, mean, color = pain_lab, fill = pain_lab, group = pain_lab)) +
    geom_ribbon(aes(ymin = mean - se, ymax = mean + se), alpha = 0.14, color = NA) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 1.8) +
    scale_color_manual(values = pal, name = "Pain level", drop = FALSE) +
    scale_fill_manual(values = pal, name = "Pain level", drop = FALSE) +
    scale_x_continuous(breaks = 0:4) +
    scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25), expand = c(0, 0)) +
    labs(title = title, x = if (show_x) "N-back level" else NULL, y = ylab) +
    guides(
      color = guide_legend(nrow = 1, override.aes = list(linewidth = 1.1, size = 2.6, alpha = 1)),
      fill = guide_legend(nrow = 1)
    ) +
    theme_three +
    theme(
      legend.position = "none",
      axis.title.x = if (show_x) element_text(size = 11) else element_blank(),
      plot.margin = margin(4, 8, 2, 6)
    )
}

panel_choice_pain <- function(df, y, pal, title = NULL, ylab = y, show_x = FALSE) {
  d <- subj_mean(df, y, pain, nback_lab)
  ggplot(d, aes(pain, mean, color = nback_lab, fill = nback_lab, group = nback_lab)) +
    geom_ribbon(aes(ymin = mean - se, ymax = mean + se), alpha = 0.14, color = NA) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 1.8) +
    scale_color_manual(values = pal, name = "N-back level", drop = FALSE) +
    scale_fill_manual(values = pal, name = "N-back level", drop = FALSE) +
    scale_x_continuous(breaks = 1:5, labels = c("10", "28", "45", "63", "80")) +
    scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25), expand = c(0, 0)) +
    labs(title = title, x = if (show_x) "Pain level" else NULL, y = ylab) +
    guides(
      color = guide_legend(nrow = 1, override.aes = list(linewidth = 1.1, size = 2.6, alpha = 1)),
      fill = guide_legend(nrow = 1)
    ) +
    theme_three +
    theme(
      legend.position = "none",
      axis.title.x = if (show_x) element_text(size = 11) else element_blank(),
      plot.margin = margin(4, 8, 2, 6)
    )
}

nb_trials <- filter(raw, TrialChoice == "N-back")
pn_trials <- filter(raw, TrialChoice == "Pain")
cat("Effort trials", nrow(nb_trials), "subjects", nlevels(droplevels(nb_trials$SubjectID)), "\n")
cat("Pain trials", nrow(pn_trials), "subjects", nlevels(droplevels(pn_trials$SubjectID)), "\n")

ratings <- c("Concentration", "Difficulty", "Control", "Effort")
panel_letters <- matrix(LETTERS[1:8], nrow = 4, ncol = 2, byrow = TRUE)
split_rows <- vector("list", 4)

for (i in seq_along(ratings)) {
  y <- ratings[i]
  show_x <- i == 4
  left <- panel_choice_nback(
    nb_trials, y, pain5_cols,
    title = paste0(panel_letters[i, 1], ". ", y, ", effort trials"),
    ylab = y, show_x = show_x
  )
  right <- panel_choice_pain(
    pn_trials, y, nback5_red,
    title = paste0(panel_letters[i, 2], ". ", y, ", pain trials"),
    ylab = NULL, show_x = show_x
  ) + theme(axis.title.y = element_blank())
  split_rows[[i]] <- arrangeGrob(left, right, ncol = 2)
}

g_blue <- ggplotGrob(panel_choice_nback(nb_trials, "Concentration", pain5_cols) +
                       theme(legend.position = "bottom"))
g_red <- ggplotGrob(panel_choice_pain(pn_trials, "Concentration", nback5_red) +
                      theme(legend.position = "bottom"))
leg_blue <- g_blue$grobs[[which(sapply(g_blue$grobs, function(x) x$name) == "guide-box")]]
leg_red <- g_red$grobs[[which(sapply(g_red$grobs, function(x) x$name) == "guide-box")]]
leg_row <- arrangeGrob(leg_blue, leg_red, ncol = 2)

fig_split <- arrangeGrob(
  split_rows[[1]], split_rows[[2]], split_rows[[3]], split_rows[[4]],
  leg_row,
  nrow = 5,
  heights = c(1, 1, 1, 1.14, 0.22)
)

out <- file.path(here, "Plots", "Fig6_alltrial_ratings.png")
ggsave(out, fig_split, width = 10.6, height = 10.8, dpi = 300, bg = "white")
cat("Wrote", out, "\n")
