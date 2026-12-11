# ===== SUPPLEMENT S8: COMPREHENSIVE SEGMENTATION ANALYSIS =====
# Distance-based thirds (33% / 66% of path length)
# Stillman-style AUC per segment; SV/conflict aligned with script 14
# Filters: AUC <= mean + 1.645×SD; RT <= mean + 2×SD

args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
here <- dirname(normalizePath(script))
root <- normalizePath(file.path(here, ".."))
dir.create(file.path(here, "Results"), showWarnings = FALSE)
dir.create(file.path(here, "Plots"), showWarnings = FALSE)

library(dplyr)
library(tidyr)
library(ggplot2)
library(lme4)
library(lmerTest)
library(broom.mixed)

cat("=== SUPPLEMENT S8: SEGMENTATION ANALYSIS ===\n")
cat("Stillman AUC per segment; SV/conflict harmonized with script 14\n\n")

k_effort <- 1.218015  # Median from primary SV script 7

stillman_auc_points <- function(x, y, end_x, end_y) {
  if (length(x) < 1) return(NA_real_)
  if (end_x == 0) return(NA_real_)
  slope <- end_y / end_x
  direct_y <- slope * x
  sum(abs(y - direct_y), na.rm = TRUE)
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

cat("Filters: AUC <=", round(auc_upper_limit, 2),
    ", RT <=", round(rt_upper_limit, 0), "ms\n")

traj <- traj %>%
  left_join(auc_ref, by = c("Subject", "nbackLevel", "painLevel", "ChooseTask.RESP", "mt_id")) %>%
  mutate(
    nbackLevel_adj = nbackLevel + 1,
    painLevel_adj = painLevel + 1,
    sv_effort = k_effort * (nbackLevel_adj^2) * 0.1,
    P_SV = abs(painLevel_adj - sv_effort),
    conflict_c = P_SV - mean(P_SV, na.rm = TRUE)
  ) %>%
  filter(!is.na(AUC_trial))

cat("Trials after filter:", nrow(traj), "\n")
cat("Subjects:", length(unique(traj$Subject)), "\n\n")

xpos_cols <- grep("X\\d+\\.xpos", names(traj), value = TRUE)
ypos_cols <- grep("X\\d+\\.ypos", names(traj), value = TRUE)

segment_trajectories <- function(data) {
  results <- data.frame()
  n <- nrow(data)

  for (i in seq_len(n)) {
    if (i %% 500 == 0) cat("  Trial", i, "of", n, "\n")

    x_coords <- as.numeric(data[i, xpos_cols])
    y_coords <- as.numeric(data[i, ypos_cols])
    valid <- !is.na(x_coords) & !is.na(y_coords)
    x_coords <- x_coords[valid]
    y_coords <- y_coords[valid]

    if (length(x_coords) < 9) next

    end_pt <- get_endpoint(data$ChooseTask.RESP[i])
    end_x <- end_pt[1]
    end_y <- end_pt[2]

    step_dist <- c(0, sqrt(diff(x_coords)^2 + diff(y_coords)^2))
    distances <- cumsum(step_dist)
    total_distance <- max(distances)
    if (total_distance < 0.001) next

    b1 <- total_distance * 0.33
    b2 <- total_distance * 0.66

    seg_idx <- list(
      Segment_1 = which(distances <= b1),
      Segment_2 = which(distances > b1 & distances <= b2),
      Segment_3 = which(distances > b2)
    )

    if (any(vapply(seg_idx, length, integer(1)) == 0)) next

    for (seg_name in names(seg_idx)) {
      idx <- seg_idx[[seg_name]]
      sx <- x_coords[idx]
      sy <- y_coords[idx]

      step_d <- sqrt(diff(sx)^2 + diff(sy)^2)
      avg_velocity <- if (length(step_d) > 0) mean(step_d, na.rm = TRUE) else NA_real_
      seg_auc <- stillman_auc_points(sx, sy, end_x, end_y)

      results <- rbind(results, data.frame(
        trial_id = i,
        Subject = data$Subject[i],
        mt_id = data$mt_id[i],
        nbackLevel = data$nbackLevel_adj[i],
        painLevel = data$painLevel_adj[i],
        ChooseTask.RESP = data$ChooseTask.RESP[i],
        AUC_trial = data$AUC_trial[i],
        sv_effort = data$sv_effort[i],
        P_SV = data$P_SV[i],
        conflict_c = data$conflict_c[i],
        segment = seg_name,
        n_points = length(idx),
        velocity = avg_velocity,
        auc = seg_auc,
        stringsAsFactors = FALSE
      ))
    }
  }
  results
}

cat("Segmenting trajectories...\n")
segment_data <- segment_trajectories(traj)
cat("Segment rows:", nrow(segment_data), "\n")
cat("Trials segmented:", length(unique(segment_data$trial_id)), "\n\n")

auc_check <- segment_data %>%
  group_by(trial_id, AUC_trial) %>%
  summarise(seg_sum = sum(auc), .groups = "drop") %>%
  mutate(diff = seg_sum - AUC_trial)

cat("Stillman check: mean |sum(segment AUC) - trial AUC| =",
    round(mean(abs(auc_check$diff), na.rm = TRUE), 4), "\n\n")

segment_wide <- segment_data %>%
  select(trial_id, segment, n_points, velocity, auc) %>%
  pivot_wider(names_from = segment, values_from = c(n_points, velocity, auc), names_sep = "_") %>%
  filter(complete.cases(.))

perform_comparisons <- function(data, metric) {
  v1 <- paste0(metric, "_Segment_1")
  v2 <- paste0(metric, "_Segment_2")
  v3 <- paste0(metric, "_Segment_3")

  m1 <- mean(data[[v1]]); m2 <- mean(data[[v2]]); m3 <- mean(data[[v3]])

  t12 <- t.test(data[[v1]], data[[v2]], paired = TRUE)
  t13 <- t.test(data[[v1]], data[[v3]], paired = TRUE)
  t23 <- t.test(data[[v2]], data[[v3]], paired = TRUE)

  cat(sprintf("\n=== %s (Stillman AUC or velocity) ===\n", toupper(metric)))
  cat(sprintf("  Seg1 mean = %.4f, Seg2 = %.4f, Seg3 = %.4f\n", m1, m2, m3))
  if (metric == "velocity") {
    cat(sprintf("  Seg2/Seg1 ratio = %.2f, Seg2/Seg3 ratio = %.2f\n", m2/m1, m2/m3))
  }

  out <- data.frame(
    metric = metric,
    comparison = c("Seg1 vs Seg2", "Seg1 vs Seg3", "Seg2 vs Seg3"),
    mean_diff = c(m1 - m2, m1 - m3, m2 - m3),
    t = c(t12$statistic, t13$statistic, t23$statistic),
    p = c(t12$p.value, t13$p.value, t23$p.value)
  )
  out$p_fdr <- p.adjust(out$p, method = "BH")
  print(out)
  invisible(out)
}

cat("=== PAIRED T-TESTS (distance-based segments) ===\n")
vel_comp <- perform_comparisons(segment_wide, "velocity")
auc_comp <- perform_comparisons(segment_wide, "auc")

cat("\n=== MIXED MODELS: segment × conflict_c ===\n")
segment_data$segment <- factor(segment_data$segment,
                               levels = c("Segment_1", "Segment_2", "Segment_3"))
segment_data$SubjectID <- factor(segment_data$Subject)

vel_mlm <- lmer(velocity ~ segment * conflict_c + (1 | SubjectID), data = segment_data)
auc_mlm <- lmer(auc ~ segment * conflict_c + (1 | SubjectID), data = segment_data)

cat("\n--- Velocity MLM ---\n")
print(summary(vel_mlm))
cat("\n--- Stillman AUC MLM ---\n")
print(summary(auc_mlm))

auc_fe <- tidy(auc_mlm, effects = "fixed")
cat("\nAUC fixed effects:\n")
print(auc_fe)

write.csv(segment_data, file.path(here, "Results", "segmentation_complete_data.csv"), row.names = FALSE)
write.csv(auc_comp, file.path(here, "Results", "segmentation_basic_comparisons.csv"), row.names = FALSE)
write.csv(auc_fe, file.path(here, "Results", "segmentation_conflict_mlm.csv"), row.names = FALSE)

cat("\n=== SUPPLEMENT S8 COMPLETED ===\n")
