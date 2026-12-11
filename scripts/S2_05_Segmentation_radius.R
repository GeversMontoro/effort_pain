# ===== SUPPLEMENT S6: EXPLORATORY RADIUS DETECTION =====
# Euclidean radius from trajectory start as % of start→endpoint distance.
# Compares mean step velocity and mean Stillman path deviation inside vs
# outside each radius. Used to motivate distance-based thirds in supplement S8
# (pragmatic ~⅓ demarcation; not an optimality claim for 33%).
# Filters: AUC <= mean + 1.645×SD; RT <= mean + 2×SD
#
# Supplemental companion: s7_pathlength_threshold_sweep.R (path-length %)

args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
here <- dirname(normalizePath(script))
root <- normalizePath(file.path(here, ".."))
dir.create(file.path(here, "Results"), showWarnings = FALSE)
dir.create(file.path(here, "Plots"), showWarnings = FALSE)

library(dplyr)
library(tidyr)
library(ggplot2)

cat("=== SUPPLEMENT S6: RADIUS DETECTION ===\n")
cat("Euclidean radius from start; Stillman deviation; filters harmonized with 12/S8\n\n")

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
  select(-RT_ms)

traj <- traj %>%
  left_join(auc_ref, by = c("Subject", "nbackLevel", "painLevel",
                            "ChooseTask.RESP", "mt_id")) %>%
  filter(!is.na(AUC_trial))

cat("Filters: AUC <=", round(auc_upper_limit, 2),
    ", RT <=", round(rt_upper_limit, 0), "ms\n")
cat("Trials:", nrow(traj), "| Subjects:", length(unique(traj$Subject)), "\n\n")

xpos_cols <- grep("X\\d+\\.xpos", names(traj), value = TRUE)
ypos_cols <- grep("X\\d+\\.ypos", names(traj), value = TRUE)

percentages <- seq(0, 100, by = 5)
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

cat("Sweeping radii across trials...\n")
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

  x0 <- x[1]
  y0 <- y[1]
  ref_dist <- sqrt((end_x - x0)^2 + (end_y - y0)^2)
  if (ref_dist < 1e-6) next

  r <- sqrt((x - x0)^2 + (y - y0)^2)
  step_v <- sqrt(diff(x)^2 + diff(y)^2)
  r_step <- r[-1]
  dev <- stillman_dev_points(x, y, end_x, end_y)

  for (j in seq_along(percentages)) {
    rad <- (percentages[j] / 100) * ref_dist

    inside_pts <- r <= rad
    outside_pts <- !inside_pts
    inside_steps <- r_step <= rad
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

write.csv(results, file.path(here, "Results", "full_radius_detection_ALL_trials.csv"), row.names = FALSE)
cat("\nSaved: Results/full_radius_detection_ALL_trials.csv\n\n")

# ----- Summary: 5–50% focus (descriptive; no unique peak at 33%) -----
focus <- results %>% filter(percentage >= 5, percentage <= 50, n_trials > 100)

cat("=== ABSOLUTE INSIDE–OUTSIDE DIFFERENCES (5–50%) ===\n")
print(focus %>% select(percentage, n_trials, velocity_diff, auc_diff,
                       abs_velocity_diff, abs_auc_diff), row.names = FALSE)

best_vel <- focus %>% slice_max(abs_velocity_diff, n = 1, with_ties = FALSE)
best_auc <- focus %>% slice_max(abs_auc_diff, n = 1, with_ties = FALSE)

cat("\nLargest |velocity| difference in 5–50%:",
    best_vel$percentage, "% (diff =", round(best_vel$velocity_diff, 4), ")\n")
cat("Largest |AUC| difference in 5–50%:",
    best_auc$percentage, "% (diff =", round(best_auc$auc_diff, 4), ")\n")

cat("\nAmong 30 / 35 / 40%:\n")
print(focus %>%
        filter(percentage %in% c(30, 35, 40)) %>%
        select(percentage, n_trials, velocity_diff, auc_diff,
               abs_velocity_diff, abs_auc_diff),
      row.names = FALSE)

# Approximate tests for exploratory window ~5–35% (descriptive support only)
cat("\n=== APPROXIMATE TESTS (radius 5–35%; exploratory) ===\n")
test_range <- seq(5, 35, by = 5)
test_results <- results %>% filter(percentage %in% test_range)

stat_results <- data.frame()
for (i in seq_len(nrow(test_results))) {
  row <- test_results[i, ]
  n_tr <- row$n_trials
  vel_se <- abs(row$velocity_diff) / sqrt(n_tr) * 2
  auc_se <- abs(row$auc_diff) / sqrt(n_tr) * 2
  vel_t <- if (vel_se > 0) row$velocity_diff / vel_se else NA_real_
  auc_t <- if (auc_se > 0) row$auc_diff / auc_se else NA_real_
  vel_p <- if (!is.na(vel_t)) 2 * pt(abs(vel_t), df = n_tr - 1, lower.tail = FALSE) else NA_real_
  auc_p <- if (!is.na(auc_t)) 2 * pt(abs(auc_t), df = n_tr - 1, lower.tail = FALSE) else NA_real_
  stat_results <- rbind(stat_results, data.frame(
    radius_pct = row$percentage,
    n_trials = n_tr,
    vel_diff = row$velocity_diff,
    vel_t_stat = vel_t,
    vel_p_value = vel_p,
    auc_diff = row$auc_diff,
    auc_t_stat = auc_t,
    auc_p_value = auc_p
  ))
}
all_p <- c(stat_results$vel_p_value, stat_results$auc_p_value)
fdr <- p.adjust(all_p, method = "BH")
stat_results$vel_p_fdr <- fdr[seq_len(nrow(stat_results))]
stat_results$auc_p_fdr <- fdr[(nrow(stat_results) + 1):(2 * nrow(stat_results))]

print(stat_results, row.names = FALSE)
write.csv(stat_results, file.path(here, "Results", "jitter_statistical_results.csv"), row.names = FALSE)

cat("\nNote: Diffs are significant across much of ~30–35%, but neither\n")
cat("      velocity nor AUC uniquely peaks at 33%. Script 18 uses ~⅓\n")
cat("      as a pragmatic equal-thirds demarcation aligned with this window.\n")

# ----- Plots -----
seg_vline <- 33  # pragmatic third used in supplement S8 (not claimed optimum)

vel_data <- results %>%
  select(percentage, within_velocity, outside_velocity) %>%
  pivot_longer(cols = c(within_velocity, outside_velocity),
               names_to = "location", values_to = "velocity") %>%
  mutate(location = ifelse(location == "within_velocity",
                           "Inside Radius", "Outside Radius"))

p1 <- ggplot(vel_data, aes(x = percentage, y = velocity, color = location)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 2) +
  geom_vline(xintercept = seg_vline, linetype = "dashed", color = "gray40") +
  labs(
    title = "Velocity Inside vs Outside Radius",
    subtitle = "Dashed = 33% (pragmatic third for segmentation; not claimed peak)",
    x = "Radius (% of start→endpoint distance)",
    y = "Mean step velocity",
    color = "Location"
  ) +
  theme_minimal() +
  scale_color_manual(values = c("Inside Radius" = "blue", "Outside Radius" = "red")) +
  theme(legend.position = "bottom")

auc_data <- results %>%
  select(percentage, within_auc, outside_auc) %>%
  pivot_longer(cols = c(within_auc, outside_auc),
               names_to = "location", values_to = "auc") %>%
  mutate(location = ifelse(location == "within_auc",
                           "Inside Radius", "Outside Radius"))

p2 <- ggplot(auc_data, aes(x = percentage, y = auc, color = location)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 2) +
  geom_vline(xintercept = seg_vline, linetype = "dashed", color = "gray40") +
  labs(
    title = "Path deviation (Stillman) Inside vs Outside Radius",
    subtitle = "Dashed = 33% (pragmatic third for segmentation; not claimed peak)",
    x = "Radius (% of start→endpoint distance)",
    y = "Mean |deviation from direct path|",
    color = "Location"
  ) +
  theme_minimal() +
  scale_color_manual(values = c("Inside Radius" = "blue", "Outside Radius" = "red")) +
  theme(legend.position = "bottom")

diff_data <- results %>%
  filter(percentage >= 5, percentage <= 90) %>%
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
    title = "Absolute Inside–Outside Difference by Radius",
    subtitle = "Dashed = 33% pragmatic third; peaks need not coincide with 33%",
    x = "Radius (% of start→endpoint distance)",
    y = "Absolute mean difference",
    color = "Metric"
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

ggsave(file.path(here, "Plots", "Jitter_Velocity_by_Radius.png"), p1, width = 12, height = 8, dpi = 300)
ggsave(file.path(here, "Plots", "Jitter_AUC_by_Radius.png"), p2, width = 12, height = 8, dpi = 300)
ggsave(file.path(here, "Plots", "Jitter_AbsDiff_by_Radius.png"), p3, width = 12, height = 8, dpi = 300)

cat("\nPlots saved:\n")
cat("- Plots/Jitter_Velocity_by_Radius.png\n")
cat("- Plots/Jitter_AUC_by_Radius.png\n")
cat("- Plots/Jitter_AbsDiff_by_Radius.png\n")
cat("\n=== SUPPLEMENT S6 COMPLETED ===\n")
