# Load necessary library
args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
here <- dirname(normalizePath(script))
root <- normalizePath(file.path(here, ".."))
dir.create(file.path(here, "Results"), showWarnings = FALSE)
dir.create(file.path(here, "Plots"), showWarnings = FALSE)

library(dplyr)

# Read the data
data <- read.csv(file.path(root, "Combined Data", "combined_data.csv"))

# Function to calculate velocity
calculate_velocity <- function(x, y, time_interval) {
  # Calculate differences
  dx <- diff(x, lag = 1, differences = 1)
  dy <- diff(y, lag = 1, differences = 1)
  
  # Calculate velocity
  velocity <- sqrt(dx^2 + dy^2) / time_interval
  
  # Return average velocity, handling NAs
  avg_velocity <- mean(velocity, na.rm = TRUE)
  
  return(avg_velocity)
}


# Time interval in seconds (10 milliseconds)
time_interval <- 0.01

results <- data

# Process each row
results <- data %>%
  rowwise() %>%
  mutate(
    avg_velocity = calculate_velocity(
      na.omit(as.numeric(c_across(starts_with("XTracked")))),
      na.omit(as.numeric(c_across(starts_with("YTracked")))),
      time_interval
    )
  ) %>%
  ungroup() %>%
  select(1:5, Avg_Velocity_mm_s = avg_velocity)

#Define Folder Path
folder_path <- paste0(file.path(root, "Combined Data"), "/")

# Check if the folder exists
if (!file.exists(folder_path)) {
  # If it doesn't exist, create it
  dir.create(folder_path, recursive = TRUE)
}

# Write the output to a CSV file
write.csv(results, file.path(root, "Combined Data", "combined_data_V.csv"), row.names = FALSE)

# Print the average velocity column data
print(results$Avg_Velocity_mm_s)
