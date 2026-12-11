# ===== STEP 3b: TRAJECTORY CLEANING =====
# Remove poor-quality mouse trajectories during mousetrap normalization
# Same spatial/temporal pipeline as script 3, plus mt_measures filters
#
# Keeps trials with:
#   xpos_reversals < 3, ypos_reversals < 3
#   MAD < 1
#   xpos_min > -1.5, ypos_min > -1.5
#
# This is NOT an AUC filter (AUC is computed later in script 12).
# Use this instead of script 3 when building the mouse-tracking sample.
# Output: ./Normalized Data/ (same *N.csv files as script 3)

args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
here <- dirname(normalizePath(script))
root <- normalizePath(file.path(here, ".."))
dir.create(file.path(here, "Results"), showWarnings = FALSE)
dir.create(file.path(here, "Plots"), showWarnings = FALSE)

library(mousetrap)
library(abind)

input_folder <- paste0(file.path(root, "Processed Data"), "/")
output_folder <- paste0(file.path(root, "Normalized Data"), "/")

if (!dir.exists(output_folder)) {
  dir.create(output_folder, recursive = TRUE)
  cat("Created output directory:", output_folder, "\n")
}

if (!dir.exists(input_folder)) {
  stop("Input directory does not exist: ", input_folder)
}

files <- list.files(input_folder, pattern = "\\.csv$", full.names = TRUE)
if (length(files) == 0) {
  stop("No CSV files found in input directory: ", input_folder)
}

cat("=== STEP 3b: TRAJECTORY CLEANING ===\n")
cat("Found", length(files), "files to process\n\n")

# Drop trials with too many reversals, large MAD, or out-of-range coordinates
clean_trajectories <- function(mt) {
  if (nrow(mt$data) == 0) {
    return(list(mt = mt, n_before = 0, n_after = 0))
  }
  n_before <- nrow(mt$data)
  mt <- mt_measures(mt)
  mt <- mt_subset(
    mt,
    ypos_reversals < 3 & xpos_reversals < 3 &
      MAD < 1 & xpos_min > -1.5 & ypos_min > -1.5,
    check = "measures"
  )
  list(mt = mt, n_before = n_before, n_after = nrow(mt$data))
}

processed_count <- 0
error_count <- 0
error_files <- character()
total_before_qc <- 0
total_after_qc <- 0

for (file in files) {
  cat("Processing:", basename(file), "... ")

  tryCatch({
    data <- read.csv(file)

    required_cols <- c("ChooseTask.RESP")
    missing_cols <- setdiff(required_cols, names(data))
    if (length(missing_cols) > 0) {
      stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
    }

    xtracked_cols <- grep("^XTracked", names(data), value = TRUE)
    ytracked_cols <- grep("^YTracked", names(data), value = TRUE)
    if (length(xtracked_cols) == 0 || length(ytracked_cols) == 0) {
      stop("No tracking columns found (XTracked*/YTracked*)")
    }

    mt_data <- mt_import_wide(data, xpos_label = "XTracked", ypos_label = "YTracked",
                             pos_sep = "", verbose = FALSE)

    # Drop trials with no finite coordinates (keep data and trajectories aligned)
    xposTrialna <- rowSums(is.finite(mt_data$trajectories[, , "xpos"]))
    yposTrialna <- rowSums(is.finite(mt_data$trajectories[, , "ypos"]))
    valid_trials <- xposTrialna > 0 & yposTrialna > 0
    mt_data$trajectories <- mt_data$trajectories[valid_trials, , ]
    mt_data$data <- mt_data$data[valid_trials, ]

    if (nrow(mt_data$data) == 0) {
      stop("No valid trials after coordinate filtering")
    }

    # Effort choices: align to (-1, 1), then clean
    mt_data_nback <- mt_subset(mt_data, ChooseTask.RESP == "{NbackButton}")
    nback_clean <- list(n_before = 0, n_after = 0)
    if (nrow(mt_data_nback$data) > 0) {
      mt_data_nback <- mt_exclude_initiation(mt_data_nback)
      mt_data_nback <- mt_remap_symmetric(mt_data_nback, remap_ypos = "down", remap_xpos = "no")
      mt_data_nback <- mt_align_start_end(mt_data_nback, start = c(0, 0), end = c(-1, 1))
      cleaned <- clean_trajectories(mt_data_nback)
      mt_data_nback <- cleaned$mt
      nback_clean <- cleaned
    }

    # Pain choices: align to (1, 1), then clean
    mt_data_pain <- mt_subset(mt_data, ChooseTask.RESP == "{PainLevelButton}")
    pain_clean <- list(n_before = 0, n_after = 0)
    if (nrow(mt_data_pain$data) > 0) {
      mt_data_pain <- mt_exclude_initiation(mt_data_pain)
      mt_data_pain <- mt_remap_symmetric(mt_data_pain, remap_ypos = "down", remap_xpos = "no")
      mt_data_pain <- mt_align_start_end(mt_data_pain, start = c(0, 0), end = c(1, 1))
      cleaned <- clean_trajectories(mt_data_pain)
      mt_data_pain <- cleaned$mt
      pain_clean <- cleaned
    }

    file_before <- nback_clean$n_before + pain_clean$n_before
    file_after <- nback_clean$n_after + pain_clean$n_after
    total_before_qc <- total_before_qc + file_before
    total_after_qc <- total_after_qc + file_after

    has_nback <- nrow(mt_data_nback$data) > 0
    has_pain <- nrow(mt_data_pain$data) > 0
    if (!has_nback && !has_pain) {
      stop("No valid trials remaining after trajectory cleaning")
    }

    if (has_nback && has_pain) {
      combined_data <- rbind(mt_data_nback$data, mt_data_pain$data)
      combined_trajectories <- abind(mt_data_nback$trajectories, mt_data_pain$trajectories, along = 1)
    } else if (has_nback) {
      combined_data <- mt_data_nback$data
      combined_trajectories <- mt_data_nback$trajectories
    } else {
      combined_data <- mt_data_pain$data
      combined_trajectories <- mt_data_pain$trajectories
    }

    mt_data_combined <- list(data = combined_data, trajectories = combined_trajectories)
    class(mt_data_combined) <- "mousetrap"
    mt_data_combined <- mt_time_normalize(mt_data_combined)

    final_combined_data <- cbind(mt_data_combined$data, mt_data_combined$tn_trajectories)
    file_base <- tools::file_path_sans_ext(basename(file))
    output_file <- paste0(output_folder, file_base, "N.csv")
    write.csv(final_combined_data, output_file, row.names = FALSE)

    processed_count <- processed_count + 1
    cat("OK (", file_after, "/", file_before, "trials kept after cleaning)\n")

  }, error = function(e) {
    error_count <- error_count + 1
    error_files <- c(error_files, basename(file))
    cat("Error:", e$message, "\n")
  })
}

cat("\n", paste(rep("=", 50), collapse = ""), "\n")
cat("TRAJECTORY CLEANING SUMMARY\n")
cat(paste(rep("=", 50), collapse = ""), "\n")
cat("Files processed:", processed_count, "\n")
cat("Files failed:", error_count, "\n")
cat("Trials before cleaning:", total_before_qc, "\n")
cat("Trials after cleaning:", total_after_qc, "\n")
if (total_before_qc > 0) {
  cat("Trials removed:", total_before_qc - total_after_qc,
      sprintf("(%.1f%%)\n", 100 * (total_before_qc - total_after_qc) / total_before_qc))
}
if (error_count > 0) {
  cat("\nFailed files:\n")
  for (f in error_files) cat(" -", f, "\n")
}
cat("Output directory:", output_folder, "\n")
cat("Next: script 4 (combine normalized files)\n")
cat(paste(rep("=", 50), collapse = ""), "\n")
