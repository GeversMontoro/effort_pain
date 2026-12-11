# ===== SUPPLEMENT S7: PATH-LENGTH THRESHOLD SWEEP =====
# Companion to s6_jitter_radius_detection.R (Euclidean radius from start).
# Not required for the manuscript Methods justification of distance thirds;
# run only if comparing path-length % vs Euclidean radius.
#
# For each p in 5,10,...,50: "inside" = cumulative path distance <= p% of
# total path length; compare mean step velocity and mean Stillman deviation
# inside vs outside. Same filters as supplement S6.

args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
here <- dirname(normalizePath(script))
root <- normalizePath(file.path(here, ".."))
dir.create(file.path(here, "Results"), showWarnings = FALSE)
dir.create(file.path(here, "Plots"), showWarnings = FALSE)

library(dplyr)
library(tidyr)
library(ggplot2)

cat("=== SUPPLEMENT S7: PATH-LENGTH THRESHOLD SWEEP ===\n\n")

stillman_dev_points <- function(x, y, end_x, end_y) {
  if (length(x) < 1 || end_x == 0) return(rep(NA_real_, length(x)))
  slope <- end_y / end_x
  abs(y - slope * x)
}

get_endpoint <- function(choice_resp) {
  if (choice_resp == "{NbackButton}") c(-1, 1) else c(1, 1)
}

traj <- read.csv(file.path(root, "Combined Data", "combined_data_N.csv"))
auc_ref <- read.csv(file.path(root, "Combined Data", "combined_data_AUC_RT.csv")) %>%
  select(Subject, nbackLevel, painLevel, ChooseTask.RESP, mt_id,
         AUC_trial = AUC, RT_ms = Reaction.Time..ms.)

mean_auc <- mean(auc_ref$AUC_trial, na.rm = TRUE)
sd_auc <- sd(auc_ref$AUC_trial, na.rm = TRUE)
mean_rt <- mean(auc_ref$RT_ms, na.rm = TRUE)
sd_rt <- sd(auc_ref$RT_ms, na.rm = TRUE)
auc_upper_limit <- mean_auc + 1.645 * sd_auc
rt_upper_limit <- mean_rt + 2 * sd_rt

auc_ref <- auc_ref %>%
  filter(AUC_trial <= auc_upper_limit, RT_ms <= rt_upper_limit) %>%
  select(-RT_ms, -AUC_trial)

traj <- traj %>%
  inner_join(auc_ref, by = c("Subject", "nbackLevel", "painLevel",
                             "ChooseTask.RESP", "mt_id"))

cat("Filters: AUC <=", round(auc_upper_limit, 2),
    ", RT <=", round(rt_upper_limit, 0), "ms\n")
cat("Trials:", nrow(traj), "| Subjects:", length(unique(traj$Subject)), "\n\n")

xpos_cols <- grep("^X[0-9]+\\.xpos$", names(traj), value = TRUE)
ypos_cols <- grep("^X[0-9]+\\.ypos$", names(traj), value = TRUE)

percentages <- seq(5, 50, by = 5)
n_pct <- length(percentages)

sum_vel_in <- numeric(n_pct)
sum_vel_out <- numeric(n_pct)
n_vel_in <- numeric(n_pct)
n_vel_out <- numeric(n_pct)
sum_auc_in <- numeric(n_pct)
sum_auc_out <- numeric(n_pct)
n_auc_in <- numeric(n_pct)
n_auc_out <- numeric(n_pct)
n_trials_usable <- integer(n_pct)

cat("Sweeping path-length thresholds...\n")
n <- nrow(traj)

for (i in seq_len(n)) {
  if (i %% 500 == 0) cat("  Trial", i, "of", n, "\n")

  x <- as.numeric(traj[i, xpos_cols])
  y <- as.numeric(traj[i, ypos_cols])
  valid <- !is.na(x) & !is.na(y)
  x <- x[valid]
  y <- y[valid]
  if (length(x) < 5) next

  end_pt <- get_endpoint(traj$ChooseTask.RESP[i])
  end_x <- end_pt[1]
  end_y <- end_pt[2]

  step_v <- sqrt(diff(x)^2 + diff(y)^2)
  total_path <- sum(step_v)
  if (total_path < 1e-6) next

  cum_at_pts <- c(0, cumsum(step_v))
  cum_at_steps <- cumsum(step_v)
  frac_pts <- cum_at_pts / total_path
  frac_steps <- cum_at_steps / total_path

  dev <- stillman_dev_points(x, y, end_x, end_y)

  for (j in seq_along(percentages)) {
    thr <- percentages[j] / 100

    inside_pts <- frac_pts <= thr
    outside_pts <- !inside_pts
    inside_steps <- frac_steps <= thr
    outside_steps <- !inside_steps

    if (!any(inside_steps) || !any(outside_steps)) next
    if (!any(inside_pts) || !any(outside_pts)) next

    n_trials_usable[j] <- n_trials_usable[j] + 1L

    sum_vel_in[j] <- sum_vel_in[j] + mean(step_v[inside_steps], na.rm = TRUE)
    sum_vel_out[j] <- sum_vel_out[j] + mean(step_v[outside_steps], na.rm = TRUE)
    n_vel_in[j] <- n_vel_in[j] + 1
    n_vel_out[j] <- n_vel_out[j] + 1

    sum_auc_in[j] <- sum_auc_in[j] + mean(dev[inside_pts], na.rm = TRUE)
    sum_auc_out[j] <- sum_auc_out[j] + mean(dev[outside_pts], na.rm = TRUE)
    n_auc_in[j] <- n_auc_in[j] + 1
    n_auc_out[j] <- n_auc_out[j] + 1
  }
}

results <- data.frame(
  percentage = percentages,
  n_trials = n_trials_usable,
  within_velocity = ifelse(n_vel_in > 0, sum_vel_in / n_vel_in, NA_real_),
  outside_velocity = ifelse(n_vel_out > 0, sum_vel_out / n_vel_out, NA_real_),
  within_auc = ifelse(n_auc_in > 0, sum_auc_in / n_auc_in, NA_real_),
  outside_auc = ifelse(n_auc_out > 0, sum_auc_out / n_auc_out, NA_real_)
) %>%
  mutate(
    velocity_diff = within_velocity - outside_velocity,
    auc_diff = within_auc - outside_auc,
    abs_velocity_diff = abs(velocity_diff),
    abs_auc_diff = abs(auc_diff)
  )

dir.create("Results", showWarnings = FALSE)
dir.create("Plots", showWarnings = FALSE)

write.csv(results, file.path(here, "Results", "pathlength_threshold_detection.csv"), row.names = FALSE)
cat("\nSaved: Results/pathlength_threshold_detection.csv\n\n")

cat("=== ABSOLUTE INSIDE–OUTSIDE DIFFERENCES (path-length, 5–50%) ===\n")
print(results %>% select(percentage, n_trials, velocity_diff, auc_diff,
                         abs_velocity_diff, abs_auc_diff), row.names = FALSE)

best_vel <- results %>% slice_max(abs_velocity_diff, n = 1, with_ties = FALSE)
best_auc <- results %>% slice_max(abs_auc_diff, n = 1, with_ties = FALSE)

cat("\nLargest |velocity| difference:", best_vel$percentage, "% (diff =",
    round(best_vel$velocity_diff, 5), ")\n")
cat("Largest |AUC| difference:", best_auc$percentage, "% (diff =",
    round(best_auc$auc_diff, 5), ")\n")

cat("\n=== FOCUS: 30%, 35%, 40% ===\n")
print(results %>%
        filter(percentage %in% c(30, 35, 40)) %>%
        select(percentage, n_trials, velocity_diff, auc_diff,
               abs_velocity_diff, abs_auc_diff),
      row.names = FALSE)

cat("\nNote: Path-length thresholds also do not uniquely peak at 33%/35%.\n")

# Plots (dashed = 33% pragmatic third used in supplement S8)
seg_vline <- 33

vel_data <- results %>%
  select(percentage, within_velocity, outside_velocity) %>%
  pivot_longer(cols = c(within_velocity, outside_velocity),
               names_to = "location", values_to = "velocity") %>%
  mutate(location = ifelse(location == "within_velocity",
                           "Inside threshold", "Outside threshold"))

p1 <- ggplot(vel_data, aes(x = percentage, y = velocity, color = location)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 2) +
  geom_vline(xintercept = seg_vline, linetype = "dashed", color = "gray40") +
  labs(
    title = "Velocity Inside vs Outside Path-Length Threshold",
    subtitle = "Supplemental; dashed = 33% pragmatic third (not claimed peak)",
    x = "Path-length threshold (% of total path)",
    y = "Mean step velocity",
    color = "Location"
  ) +
  theme_minimal() +
  scale_color_manual(values = c("Inside threshold" = "blue",
                                "Outside threshold" = "red")) +
  theme(legend.position = "bottom")

auc_data <- results %>%
  select(percentage, within_auc, outside_auc) %>%
  pivot_longer(cols = c(within_auc, outside_auc),
               names_to = "location", values_to = "auc") %>%
  mutate(location = ifelse(location == "within_auc",
                           "Inside threshold", "Outside threshold"))

p2 <- ggplot(auc_data, aes(x = percentage, y = auc, color = location)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 2) +
  geom_vline(xintercept = seg_vline, linetype = "dashed", color = "gray40") +
  labs(
    title = "Path deviation (Stillman) Inside vs Outside Path-Length Threshold",
    subtitle = "Supplemental; dashed = 33% pragmatic third (not claimed peak)",
    x = "Path-length threshold (% of total path)",
    y = "Mean |deviation from direct path|",
    color = "Location"
  ) +
  theme_minimal() +
  scale_color_manual(values = c("Inside threshold" = "blue",
                                "Outside threshold" = "red")) +
  theme(legend.position = "bottom")

diff_data <- results %>%
  select(percentage, abs_velocity_diff, abs_auc_diff) %>%
  pivot_longer(cols = c(abs_velocity_diff, abs_auc_diff),
               names_to = "metric", values_to = "abs_diff") %>%
  mutate(metric = ifelse(metric == "abs_velocity_diff",
                         "|Velocity diff|", "|AUC diff|"))

p3 <- ggplot(diff_data, aes(x = percentage, y = abs_diff, color = metric)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 2) +
  geom_vline(xintercept = seg_vline, linetype = "dashed", color = "gray40") +
  labs(
    title = "Absolute Inside–Outside Difference by Path-Length Threshold",
    subtitle = "Supplemental; dashed = 33%; peaks need not coincide with 33%",
    x = "Path-length threshold (% of total path)",
    y = "Absolute mean difference",
    color = "Metric"
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

ggsave(file.path(here, "Plots", "PathLength_Velocity_by_Threshold.png"), p1, width = 12, height = 8, dpi = 300)
ggsave(file.path(here, "Plots", "PathLength_AUC_by_Threshold.png"), p2, width = 12, height = 8, dpi = 300)
ggsave(file.path(here, "Plots", "PathLength_AbsDiff_by_Threshold.png"), p3, width = 12, height = 8, dpi = 300)

cat("\nPlots saved:\n")
cat("- Plots/PathLength_Velocity_by_Threshold.png\n")
cat("- Plots/PathLength_AUC_by_Threshold.png\n")
cat("- Plots/PathLength_AbsDiff_by_Threshold.png\n")
cat("\n=== SUPPLEMENT S7 COMPLETED ===\n")
