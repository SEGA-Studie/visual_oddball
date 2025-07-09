# ===========================================================
# Script purpose: SEGA PROJECT - VISUAL ODDBALL -
# READ, PREPROCESS PUPIL DATA AND MERGE WITH EEG DATA
# Author: Anna K. Müller
# Date Created: `r paste(Sys.Date())`
# Email: anna.mueller@med.uni-frankfurt.de
# ===========================================================

## NOTES ON MISSING DATA ####
## SETUP ####
# Load libraries
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
if (!requireNamespace("rhdf5", quietly = TRUE))
  BiocManager::install("rhdf5")
library(rhdf5, warn.conflicts = FALSE) # read hdf file format
library(here) # Consistent paths from working dir, Rproj not required
library(data.table)

# Set working directory
setwd(here::here())

# Paths
pupil_path <- here("data", "pupillometry")
eeg_path <- here("data", "eeg")
task_data_path <- here("data", "task_data")
output_path <- here("output")

## READ PUPIL DATA ####
data_files_et <- list.files(
  path = pupil_path,
  pattern = "\\.hdf5$",
  full.names = TRUE
)

# Data frame names are unique subject IDs from filenames
extract_ids <- function(filename) {
  match <- regmatches(basename(filename),
                      regexpr("[0-9]{1,3}_",
                              basename(filename)))
  gsub("_", "", match)  # Remove the underscore
}
list_et_data <- vector("list", length(data_files_et))
names(list_et_data) <- sapply(data_files_et, extract_ids)

for (i in seq_along(data_files_et)) {
  cat("Now reading:", data_files_et[i], "\n")
  # Error handling in case some files still can't be read
  tryCatch({
    list_et_data[[i]] <- h5read(
      file = data_files_et[i],
      name = "data_collection/events/eyetracker/BinocularEyeSampleEvent"
    )
  }, error = function(e) {
    warning(sprintf("Failed to read file: %s\nError: %s",
                    data_files_et[i], e$message))
    list_et_data[[i]] <- NULL
  })
}
h5closeAll()

# Keep only these variables:
cols_to_keep_et <- c("logged_time",
                     "left_pupil_measure1",
                     "right_pupil_measure1")
list_et_data <- lapply(list_et_data, function(df) {
  # no error for non-existing column
  df[ , intersect(cols_to_keep_et, names(df)), drop = FALSE]
})

## READ TASK DATA ####
data_files_task <- list.files(path = task_data_path, pattern = "\\.csv$",
                              full.names = TRUE)
list_task_data <- lapply(data_files_task, read.csv)

# Data frame names are unique subject IDs from filenames
extract_ids <- function(filename) {
  match <- regmatches(basename(filename),
                      regexpr("[0-9]{1,3}_",
                              basename(filename)))
  gsub("_", "", match)
}

names(list_task_data) <- sapply(data_files_task, extract_ids)

# Keep only these variables:
cols_to_keep_task <- c(".thisRepN",
                       ".thisTrialN",
                       "phase",
                       "block_counter",
                       "stimulus_duration",
                       "baseline_trial_counter",
                       "trial",
                       "timestamp_exp",
                       "practice_trial_counter",
                       "responses_timestamp",
                       "ISI_duration",
                       "responses_rt",
                       "responses_median",
                       "oddball_trial_counter",
                       "feedback",
                       "id")

list_task_data <- lapply(list_task_data, function(df) {
  df[ , intersect(cols_to_keep_task, names(df)), drop = FALSE]
})

## CHECK FILE MATCHING ####
et_names <- names(list_et_data)
task_names <- names(list_task_data)
common_names <- intersect(et_names, task_names)
et_only <- setdiff(et_names, task_names)
task_only <- setdiff(task_names, et_names)
if (length(et_only) > 0) {
  cat("Removed from list_et_data:\n")
  cat(paste0("  - ", et_only), sep = "\n")
  list_et_data <- list_et_data[common_names]
}

if (length(task_only) > 0) {
  cat("Removed the followng subjects from list_task_data:\n")
  cat(paste0("  - ", task_only), sep = "\n")
  list_task_data <- list_task_data[common_names]
}
