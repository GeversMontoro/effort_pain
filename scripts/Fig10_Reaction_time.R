# Figure 10: reaction-time mixed-model estimates.
# Same plot layout as the reaction-time comparison script. Wald error bars.
# SV = 1.02317268099771 * (n-back level 1-5)^2, then mean-centered.
# Pain is the 1-5 intensity, centered at 3 (stored painLevel 6-10, minus 8).

library(dplyr)
library(ggplot2)
library(ggpubr)
library(lme4)
library(lmerTest)
library(sjPlot)

args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
here <- dirname(normalizePath(script))
root <- normalizePath(file.path(here, ".."))
dir.create(file.path(here, "Plots"), showWarnings = FALSE)

k_effort <- 1.02317268099771

d <- read.csv(file.path(root, "Combined Data", "alldata.csv")) %>%
  filter(is.finite(ChoiceRT), ChoiceRT > 0) %>%
  group_by(SubjectID) %>%
  mutate(z_logRT = as.numeric(scale(log(ChoiceRT)))) %>%
  ungroup() %>%
  filter(abs(z_logRT) < 2) %>%
  mutate(
    LogRT2 = log(ChoiceRT),
    SubjectID = factor(SubjectID),
    PainChoice = as.numeric(TrialChoice == "Pain"),
    EffortChoice = as.numeric(TrialChoice == "N-back"),
    painLevel_c = painLevel - 8,
    sv_effort_avg = k_effort * (nLevel + 1)^2
  )

d$sv_effort_avg_c <- scale(d$sv_effort_avg, scale = FALSE)

cat("Trials", nrow(d), " subjects", n_distinct(d$SubjectID), "\n")

RTmodel1.0 <- lmer(
  LogRT2 ~ 0
    + PainChoice + EffortChoice
    + PainChoice:(sv_effort_avg_c + painLevel_c + TrialCounter)
    + EffortChoice:(sv_effort_avg_c + painLevel_c + TrialCounter)
    + (0
       + PainChoice + EffortChoice
       + PainChoice:(sv_effort_avg_c + painLevel_c + TrialCounter)
       + EffortChoice:(sv_effort_avg_c + painLevel_c + TrialCounter)
       || SubjectID),
  control = lmerControl(optCtrl = list(xtol_abs = 1e-8, ftol_abs = 1e-8, maxfun = 1e+07)),
  data = d
)

p1 <- plot_model(RTmodel1.0,
                 group.terms = c(1, 2, 1, 1, 1, 2, 2, 2),
                 order.terms = c(1, 2, 5, 8, 3, 6, 4, 7),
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
                 value.size = 14 / .pt,
                 value.offset = .4,
                 line.size = .5,
                 vline.color = "gray") +
  ylim(-.1, .2) +
  guides(colour = "legend") +
  labs(colour = "") +
  scale_colour_manual(labels = c("Pain Choice", "Effort Choice"),
                      values = c("#d95f02", "#7570b3")) +
  theme_sjplot2() +
  theme(legend.position = "bottom",
        text = element_text(size = 14),
        axis.text.y = element_text(size = 16),
        plot.title = element_blank(),
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA))

p2 <- plot_model(RTmodel1.0,
                 group.terms = c(1, 2, 1, 1, 1, 2, 2, 2),
                 order.terms = c(1, 2, 5, 8, 3, 6, 4, 7),
                 title = "",
                 axis.title = "RT effect estimates",
                 wrap.labels = 10,
                 show.values = TRUE,
                 value.size = 14 / .pt,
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

combined_plot <- ggarrange(p1, p2,
                           nrow = 1,
                           widths = c(2, 1),
                           legend = "top",
                           common.legend = TRUE)

out <- file.path(here, "Plots", "Fig10_RT_effects.png")
ggsave(out, plot = combined_plot, width = 12, height = 8, dpi = 300, bg = "white")
cat("Wrote", out, "\n")
