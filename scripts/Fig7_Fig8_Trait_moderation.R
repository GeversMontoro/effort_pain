# Figure 7 (effort trials) and Figure 8 (pain trials): trait x self-report.
# Effort-trial figure: every panel is N-back level, lower vs upper quartile.
# Pain-trial figure: pain level, except the two panels about the unchosen N-back.
# Ratings are on the 0-100 scale. Reported effort is (slider 1-5 - 1) x 25.
# NCS is labeled Need for Cognition.

library(dplyr)
library(ggplot2)
library(gridExtra)
library(grid)
library(scales)

args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
here <- dirname(normalizePath(script))
root <- normalizePath(file.path(here, ".."))
dir.create(file.path(here, "Plots"), showWarnings = FALSE)

raw <- read.csv(file.path(root, "Combined Data", "alldata.csv")) %>%
  mutate(
    SubjectID = factor(SubjectID),
    nback = nLevel,
    pain = painLevel - 5,
    ReportedEffort = (Effort - 1) * 25
  )

cols_effort <- c(Lower = "#9ECAE1", Upper = "#08519C")
cols_pain   <- c(Lower = "#FC9272", Upper = "#A50F15")

theme_panel <- theme_classic(base_size = 11) +
  theme(
    legend.position = "none",
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 9, color = "black"),
    plot.margin = margin(2, 8, 2, 4)
  )

quartile_split <- function(df, trait) {
  subj <- df %>%
    group_by(SubjectID) %>%
    summarise(val = mean(.data[[trait]], na.rm = TRUE), .groups = "drop") %>%
    filter(is.finite(val))
  qs <- quantile(subj$val, c(0.25, 0.75), names = FALSE, type = 7)
  subj %>%
    mutate(
      grp = case_when(
        val <= qs[1] ~ "Lower",
        val >= qs[2] ~ "Upper",
        TRUE ~ NA_character_
      )
    ) %>%
    filter(!is.na(grp)) %>%
    mutate(grp = factor(grp, levels = c("Lower", "Upper"))) %>%
    select(SubjectID, grp)
}

collapsed_means <- function(df, y, x) {
  df %>%
    filter(!is.na(.data[[y]])) %>%
    group_by(SubjectID, grp, .data[[x]]) %>%
    summarise(y = mean(.data[[y]], na.rm = TRUE), .groups = "drop") %>%
    group_by(grp, x = .data[[x]]) %>%
    summarise(
      mean = mean(y, na.rm = TRUE),
      se = sd(y, na.rm = TRUE) / sqrt(n()),
      n = n(),
      .groups = "drop"
    )
}

trait_label <- function(trait) {
  switch(as.character(trait),
    BAS = "Behavioral Activation System",
    BIS = "Behavioral Inhibition System",
    FOP = "Fear of Pain",
    MOE = "Meaningfulness of Effort",
    NCS = "Need for Cognition",
    PCS = "Pain Catastrophizing Scale",
    as.character(trait)
  )
}

make_panel <- function(measure, trait, trial, x_var, letter, ylab, show_x = TRUE) {
  choice_lab <- if (trial == "Effort") "N-back" else "Pain"
  split <- quartile_split(raw, trait)
  d <- raw %>%
    inner_join(split, by = "SubjectID") %>%
    filter(TrialChoice == choice_lab)
  sm <- collapsed_means(d, measure, x_var)
  cat(letter, trial, measure, trait, x_var,
      " cells", nrow(sm),
      " n/cell", paste(range(sm$n), collapse = "-"), "\n")

  if (x_var == "nback") {
    xbr <- 0:4
    xlabs <- as.character(0:4)
    xlab <- "N-back level"
  } else {
    xbr <- 1:5
    xlabs <- c("10", "28", "45", "63", "80")
    xlab <- "Pain level"
  }
  pal <- if (trial == "Pain") cols_pain else cols_effort

  ggplot(sm, aes(x, mean, color = grp, fill = grp, group = grp)) +
    geom_ribbon(aes(ymin = mean - se, ymax = mean + se), alpha = 0.22, color = NA) +
    geom_line(linewidth = 0.7) +
    geom_point(size = 1.7) +
    scale_color_manual(values = pal) +
    scale_fill_manual(values = pal) +
    scale_x_continuous(breaks = xbr, labels = xlabs) +
    scale_y_continuous(breaks = seq(0, 100, 25), expand = c(0, 0)) +
    coord_cartesian(ylim = c(0, 100)) +
    labs(
      title = paste0(letter, "  ", trait_label(trait)),
      x = xlab,
      y = ylab
    ) +
    theme_panel +
    theme(
      plot.title = element_text(size = 9, face = "bold", hjust = 0,
                                margin = margin(b = 1)),
      axis.title.x = if (show_x) element_text(size = 10) else element_blank()
    )
}

draw_key_ribbonline <- function(data, params, size) {
  fill <- data$fill
  if (is.null(fill) || length(fill) == 0 || is.na(fill[1])) fill <- data$colour
  alpha <- data$alpha
  if (is.null(alpha) || length(alpha) == 0 || is.na(alpha[1])) alpha <- 0.35
  grid::grobTree(
    grid::rectGrob(
      width = grid::unit(1, "npc"),
      height = grid::unit(0.55, "npc"),
      gp = grid::gpar(col = NA, fill = scales::alpha(fill, alpha))
    ),
    grid::linesGrob(
      x = grid::unit(c(0.08, 0.92), "npc"),
      y = grid::unit(c(0.5, 0.5), "npc"),
      gp = grid::gpar(col = data$colour, lwd = 1.5, lineend = "butt")
    )
  )
}

legend_guide <- function(pal, name) {
  p <- ggplot(
    data.frame(
      x = c(1, 2, 1, 2), y = c(1, 1, 2, 2),
      grp = factor(c("Lower", "Lower", "Upper", "Upper"),
                   levels = c("Lower", "Upper"))
    ),
    aes(x, y, color = grp, group = grp)
  ) +
    geom_line(key_glyph = draw_key_ribbonline) +
    scale_color_manual(
      values = pal, name = name,
      labels = c(Lower = "Lower quartile", Upper = "Upper quartile"),
      guide = guide_legend(override.aes = list(
        fill = unname(pal[c("Lower", "Upper")]),
        alpha = 0.35
      ))
    ) +
    theme_void() +
    theme(
      legend.position = "bottom",
      legend.title = element_text(size = 10),
      legend.text = element_text(size = 9)
    )
  g <- ggplotGrob(p)
  g$grobs[[which(sapply(g$grobs, function(x) x$name) == "guide-box")]]
}

hdr <- function(label) {
  textGrob(label, x = 0.005, hjust = 0,
           gp = gpar(fontsize = 12, fontface = "bold"))
}

row_of <- function(specs, trial) {
  grobs <- lapply(seq_len(nrow(specs)), function(i) {
    r <- specs[i, ]
    make_panel(r$measure, r$trait, trial, r$x, r$letter, r$ylab, r$show_x)
  })
  arrangeGrob(grobs = grobs, ncol = nrow(specs))
}

effort_rows <- list(
  data.frame(
    measure = c("Difficulty", "ReportedEffort", "Importance", "Concentration"),
    trait = "MOE",
    x = "nback",
    letter = c("A", "B", "C", "D"),
    ylab = c("Difficulty", "Effort", "Importance", "Concentration"),
    show_x = TRUE,
    stringsAsFactors = FALSE
  ),
  data.frame(
    measure = "Enjoyment",
    trait = c("MOE", "BAS", "BIS"),
    x = "nback",
    letter = c("E", "F", "G"),
    ylab = "Enjoyment",
    show_x = TRUE,
    stringsAsFactors = FALSE
  ),
  data.frame(
    measure = "Control",
    trait = c("BAS", "MOE", "NCS"),
    x = "nback",
    letter = c("H", "I", "J"),
    ylab = "Control",
    show_x = TRUE,
    stringsAsFactors = FALSE
  )
)

# Keep every panel the same width: 3-panel rows are centered under the row of 4.
center3 <- function(specs) {
  arrangeGrob(
    nullGrob(), row_of(specs, "Effort"), nullGrob(),
    ncol = 3, widths = c(0.5, 3, 0.5)
  )
}

effort_g <- arrangeGrob(
  hdr("Difficulty, effort, importance, and concentration"),
  row_of(effort_rows[[1]], "Effort"),
  hdr("Enjoyment"),
  center3(effort_rows[[2]]),
  hdr("Control"),
  center3(effort_rows[[3]]),
  legend_guide(cols_effort, "Effort trials"),
  ncol = 1,
  heights = c(0.16, 1, 0.16, 1, 0.16, 1, 0.22)
)

effort_path <- file.path(here, "Plots", "Fig7_effort_trials.png")
ggsave(effort_path, effort_g, width = 13.4, height = 9.6, dpi = 300, bg = "white")
cat("Wrote", effort_path, "\n")

# Slopes only. Overall trait differences on pain trials are not plotted.
pain_rows <- list(
  data.frame(
    measure = c("Control", "Control"),
    trait = c("NCS", "PCS"),
    x = c("nback", "pain"),
    letter = c("A", "B"),
    ylab = "Control",
    show_x = TRUE,
    stringsAsFactors = FALSE
  ),
  data.frame(
    measure = "Concentration",
    trait = "BAS",
    x = c("pain", "nback"),
    letter = c("C", "D"),
    ylab = "Concentration",
    show_x = TRUE,
    stringsAsFactors = FALSE
  ),
  data.frame(
    measure = "Concentration",
    trait = c("PCS", "FOP"),
    x = "pain",
    letter = c("E", "F"),
    ylab = "Concentration",
    show_x = TRUE,
    stringsAsFactors = FALSE
  ),
  data.frame(
    measure = "Concentration",
    trait = c("NCS", "MOE"),
    x = "pain",
    letter = c("G", "H"),
    ylab = "Concentration",
    show_x = TRUE,
    stringsAsFactors = FALSE
  )
)

pain_g <- arrangeGrob(
  hdr("Control"),
  row_of(pain_rows[[1]], "Pain"),
  hdr("Concentration"),
  row_of(pain_rows[[2]], "Pain"),
  hdr("Concentration"),
  row_of(pain_rows[[3]], "Pain"),
  hdr("Concentration"),
  row_of(pain_rows[[4]], "Pain"),
  legend_guide(cols_pain, "Pain trials"),
  ncol = 1,
  heights = c(0.14, 1, 0.14, 1, 0.14, 1, 0.14, 1, 0.20)
)

pain_path <- file.path(here, "Plots", "Fig8_pain_trials.png")
ggsave(pain_path, pain_g, width = 7.4, height = 12.2, dpi = 300, bg = "white")
cat("Wrote", pain_path, "\n")
