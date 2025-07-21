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
library(stringr)
library(pbapply)
library(zoo)
library(ggplot2)
library(dplyr)
library(pbapply)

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
  gsub("_", "", match)}
names(list_task_data) <- sapply(data_files_task, extract_ids)

# Keep only these variables:
cols_to_keep_task <- c(".thisRepN",
                       ".thisTrialN",
                       ".thisN",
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
  list_task_data <- list_task_data[common_names]}


## Merge pupil and task data
df_trial <- plyr::rbind.fill(list_task_data)

fun_merge_all_ids <- function(et_data, trial_data) {
  # Time variables: eye tracking (logged_time) + trial data (timestamp_exp)
  start_ts <- trial_data$timestamp_exp # trial start
  end_ts <- c(trial_data$timestamp_exp[-1], NA) # trial end
  et_ts <- et_data$logged_time
  split_trial_data <- split(trial_data, seq(nrow(trial_data)))

  fun_merge_data <- function(ts_1, ts_2, trial_data_splitted) {
    matched_time <- which(et_ts >= ts_1 & et_ts < ts_2)
    if (trial_data_splitted$baseline_trial_counter == "6" & !is.na(trial_data_splitted$baseline_trial_counter)) {
      matched_time <- which(et_ts >= ts_1)
    }
    selected_et_data <- et_data[matched_time, ] # et data for trial duration
    # trial data: 1 row == 1 trial -> is repeated for each eye tracking event
    repeated_trial_data <- data.frame(
      sapply(trial_data_splitted, function(x) {
        rep(x, length(matched_time))}, simplify = FALSE))
    merged_data <- data.frame(repeated_trial_data, selected_et_data)}
  print(paste0("merge: ", unique(trial_data$id)))

  df_one_id <- mapply(
    fun_merge_data,
    ts_1 = start_ts,
    ts_2 = end_ts,
    trial_data_splitted = split_trial_data,
    SIMPLIFY = FALSE)
  df_one_id <- dplyr::bind_rows(df_one_id) # faster than rbind.fill
}

# Calling function
df_list <- pbmapply(
  fun_merge_all_ids,
  et_data = list_et_data,
  trial_data = list_task_data, SIMPLIFY = FALSE)

rm(list_task_data)
rm(list_et_data)

# Create variables "trial_index" + "trial_number"
df_list <- pblapply(df_list, function(x) {
  # New variable trial_index (not unique for 3 baseline calibration trials and
  # the 3 standards at the beginning of each task block.
  x$trial_index <- with(x, droplevels(interaction(
    .thisTrialN, .thisRepN, block_counter)))
  # New variable: trial_number
  # 
  x$trial_number <- with(
    x, rep(seq_along(table(trial_index)),
           times = table(trial_index)))
  return(x)})

# Remove 3 preceding standards
standards_index <- c("-1.0.6", "-1.0.8", "-1.0.10", "-1.0.12", "-1.0.15", "-1.0.17", "-1.0.19", "-1.0.21")
df_list <- pblapply(df_list, function(x) {
  x <- subset(x, ! trial_index %in% standards_index)
  return(x)
})

# list of all trials of all subjects.
# Each list element contains a df of trial data
list_split_trial <- pblapply(df_list, function(x) {
  split(x, x$trial_number)})
list_split_trial <- unlist(list_split_trial, recursive = FALSE)

rm(df_list)

# New variable ts_trial: Timestamp for each pupil data point within a trial
list_split_trial <- pblapply(list_split_trial, function(x) {
  x$ts_trial <- x$logged_time - x$timestamp_exp
  return(x)
})

# Blinks are defined as consecutive missing pupil data for 75–250 ms
fun_blink_cor <- function(
    signal, lower_threshold = 23, upper_threshold = 75,
    samples_before = 8, samples_after = 8) {
  # Replace Na with 999
  findna <- ifelse(is.na(signal), 999, signal)
  repets <- rle(findna) # gives number of repetitions
  # Repeat number of repetition as often the value is
  repets <- rep(repets[["lengths"]], times = repets[["lengths"]])
  # 75 ms / 3,33 sampling interval = 23 samples (rows of et data)
  # 250 ms / 3,33 ms sampling interval = 75 samples (rows of eye tracking data)
  # If value is consecutively repeted >= 23 and <= 75, coding is "1", else "0"
  repets <- ifelse(repets >= lower_threshold & repets <= upper_threshold, 1, 0)
  # Repeated values other than Na are set to "0"
  repets[findna != 999 & repets == 1] <- 0
  # Differences between consecutive values indicate blink artefact bounderies
  changes <- c(diff(repets), 0)
  change_start <- which(changes == 1)
  # Blink sequence includes 8 samples before after blink, repectively.
  start_seq <- unlist(lapply(change_start, function(x) {
    seq(max(x - (samples_before - 1), 1), x)
  }
  ))
  repets[start_seq] <- 1
  changes_end <- which(changes == -1) + 1
  end_seq <- unlist(lapply(changes_end, function(x) {
    seq(x, min(x + (samples_before - 1), length(repets)))
  }
  ))
  repets[end_seq] <- 1
  # Data in blink interval is replaced with Na.
  signal[repets == 1] <- NA
  return(signal)
}

func_pd_preprocess <- function(x) {
  left_diameter <- x$left_pupil_measure1
  right_diameter <- x$right_pupil_measure1
  remote_time <- x$ts_trial * 1000 # *1000 to convert s -> ms format
  # Pupil diameter outliers (< 2 mm or > 8 mm) are replaced with Na.
  pl <- ifelse((left_diameter < 2 | left_diameter > 8), NA, left_diameter)
  pr <- ifelse((right_diameter < 2 | right_diameter > 8), NA, right_diameter)
  # Dilation speed outliers: > constant * median change values are excluded
  constant <- 3
  # speed defined as movement / time
  # Dilatation speed for left eye
  pl_speed1 <- diff(pl) / diff(remote_time) # compared to previous et event
  pl_speed2 <- diff(rev(pl)) / diff(rev(remote_time)) # compared to next event
  pl_speed1 <- c(NA, pl_speed1)
  pl_speed2 <- c(rev(pl_speed2), NA)
  pl_speed <- pmax(pl_speed1, pl_speed2, na.rm = TRUE)
  rm(pl_speed1, pl_speed2)
  # Dilatation speed for right eye
  pr_speed1 <- diff(pr) / diff(remote_time) # compared to previous et event
  pr_speed2 <- diff(rev(pr)) / diff(rev(remote_time)) # compared to next event
  pr_speed1 <- c(NA, pr_speed1)
  pr_speed2 <- c(rev(pr_speed2), NA)
  pr_speed <- pmax(pr_speed1, pr_speed2, na.rm = TRUE)
  rm(pr_speed1, pr_speed2)
  # Threshold (in mm/ms): dilation speed median + 3 * median absolute deviation
  # Left eye
  pl_speed_med <- median(pl_speed, na.rm = TRUE)
  pl_mad <- median(abs(pl_speed - pl_speed_med), na.rm = TRUE)
  pl_treshold_speed <- pl_speed_med + constant * pl_mad
  # Right eye
  pr_speed_med <- median(pr_speed, na.rm = TRUE)
  pr_mad <- median(abs(pr_speed - pr_speed_med), na.rm = TRUE)
  pr_treshold_speed <- pr_speed_med + constant * pr_mad
  # Replace pupil data higher than threshold with Na
  pl <- ifelse(abs(pl_speed) > pl_treshold_speed, NA, pl)
  pr <- ifelse(abs(pr_speed) > pr_treshold_speed, NA, pr)
  # Calling function for blink correction
  pl <- fun_blink_cor(pl)
  pr <- fun_blink_cor(pr)
  # Two pass approach. 1st pass: Exclude deviation from trend
  # line derived from all samples. 2nd pass: Exclude deviation from trend
  # line derived from samples passing. Reintroduction of sample that might
  # have been falsely excluded due to outliers estimate smooth size based
  # on sampling rate
  smooth_length <- 150 # in ms
  # take sampling rate into account (300 vs. 120):
  smooth_size <- round(
    smooth_length / median(diff(remote_time), # remote_time is ts_trial in ms
                           na.rm = TRUE))
  is_even <- function(x) {
    x %% 2 == 0
  }
  smooth_size <- ifelse(
    is_even(smooth_size) == TRUE,
    smooth_size + 1, smooth_size) # odd values for runmed()-function
  # for left and right eye:
  # giving the smooth function NA would raise an error
  pl_smooth <- na.approx(pl, na.rm = FALSE, rule = 2)
  # Robust Scatter Plot Smoothing
  if (sum(!is.na(pl_smooth)) != 0) {
    pl_smooth <- runmed(pl_smooth, k = smooth_size)
  }
  pl_mad <- median(abs(pl - pl_smooth), na.rm = TRUE)
  # Giving the smooth function Na would raise an error
  pr_smooth <- na.approx(pr, na.rm = FALSE, rule = 2)
  # Robust Scatter Plot Smoothing
  if (sum(!is.na(pr_smooth)) != 0) {
    pr_smooth <- runmed(pr_smooth, k = smooth_size)
  }
  pr_mad <- median(abs(pr - pr_smooth), na.rm = TRUE)
  # correct pupil dilation for size outliers - 1st pass
  pl_pass1 <- ifelse(
    (pl > pl_smooth + constant * pl_mad) | (pl < pl_smooth - constant * pl_mad),
    NA, pl)
  pr_pass1 <- ifelse(
    (pr > pr_smooth + constant * pr_mad) | (pr < pr_smooth - constant * pr_mad),
    NA, pr)
  # for left and right eye:
  # giving the smooth function Na would raise an error
  pl_smooth <- na.approx(pl_pass1, na.rm = FALSE, rule = 2)
  # Robust Scatter Plot Smoothing
  if (sum(!is.na(pl_smooth)) != 0) {
    pl_smooth <- runmed(pl_smooth, k = smooth_size)
  }
  pl_mad <- median(abs(pl - pl_smooth), na.rm = TRUE)
  # Giving the smooth function Na would raise an error
  pr_smooth <- na.approx(pr_pass1, na.rm = FALSE, rule = 2)
  # Robust Scatter Plot Smoothing
  if (sum(!is.na(pr_smooth)) != 0) {
    pr_smooth <- runmed(pr_smooth, k = smooth_size)
  }
  pr_mad <- median(abs(pr - pr_smooth), na.rm = TRUE)
  # correct pupil dilation for size outliers - 2nd pass
  pl_pass2 <- ifelse(
    (pl > pl_smooth + constant * pl_mad) | (pl < pl_smooth - constant * pl_mad),
    NA, pl)
  pr_pass2 <- ifelse(
    (pr > pr_smooth + constant * pr_mad) | (pr < pr_smooth - constant * pr_mad),
    NA, pr)
  pl <- pl_pass2
  pr <- pr_pass2
  # Fill Na with offset value
  pd_offset <- pl - pr
  pd_offset <- na.approx(pd_offset, rule = 2)
  pl <- ifelse(is.na(pl) == FALSE, pl, pr + pd_offset)
  pr <- ifelse(is.na(pr) == FALSE, pr, pl - pd_offset)
  # Interpolation of missing values < 300 ms
  pl <- na.approx(pl, na.rm = FALSE, maxgap = 90, rule = 2)
  pr <- na.approx(pr, na.rm = FALSE, maxgap = 90, rule = 2)
  # mean pupil dilation across both eyes
  pd <- (pl + pr) / 2
  x[, "pd"] <- pd
  return(x)
}

list_split_trial <- pblapply(
  list_split_trial, func_pd_preprocess)

# pd_low (BPS) = < 250 ms of each trial
list_split_trial <- lapply(list_split_trial, function(x){
  x$pd_low <- mean(x$pd[x$ts_trial <= 0.250], na.rm = T)
  return(x)})

# Bind trials together to a df
df <- dplyr::bind_rows(list_split_trial)
# rm(list_split_trial)

# Task block structure: add variables
# list_split_blocks <- split(df,
#                            droplevels(interaction(df$block_counter, df$id)))
# list_split_blocks <- pblapply(list_split_blocks, function(x) {
#   # name to identify individual trials within BLOCK
#   x$trial_index_in_block <- with(x,
#                                  droplevels(interaction(.thisTrialN, .thisRepN)))
#   # all trials including empty trials
#   x$trial_number_in_block <- with(x,
#                                   rep(seq_along(table(trial_index_in_block)),
#                                       times = table(trial_index_in_block)))
#   return(x)})
#
# rm(df)
# gc()
#df <- data.table::rbindlist(list_split_blocks)
#df <- Reduce(rbind, list_split_blocks)

# rm(list_split_blocks)
df$id <- as.character(df$id)

# variables for manipulation conditions stimulus salience + task utility
df <- df %>%
  mutate(symbol_pair = str_extract(phase, "[^_]+$"),
         first_symbol = str_sub(symbol_pair, 1, 1),
         second_symbol = str_sub(symbol_pair, 2, 2),
         task_utility = case_when(
           first_symbol == "+" ~ "high",
           first_symbol == "-" ~ "low",
           TRUE ~ NA_character_),
         stimulus_salience = case_when(
           second_symbol == "+" ~ "high",
           second_symbol == "-" ~ "low",
           TRUE ~ NA_character_)) %>%
  select(-symbol_pair, -first_symbol, -second_symbol)
df$task_utility <- as.factor(df$task_utility)
df$stimulus_salience <- as.factor(df$stimulus_salience)

# rpd = pd_high-pd_low
df$rpd <- df$pd-df$pd_low

#list_split_trial <- split(df, droplevels(interaction(df$id, df$trial_number)))

pd_high <- sapply(list_split_trial, function(x) {
  mean(x$pd[x$ts_trial > 0.500 & x$ts_trial < 1.5])})
pd_low <- sapply(list_split_trial, function(x) {
  mean(x$pd[x$ts_trial < 0.250])})
trial_number <- sapply(list_split_trial, function(x) {
  unique(x$trial_number)})
trial_number_in_block <- sapply(list_split_trial, function(x) {
  unique(x$trial_number_in_block)[1]})
merger_id <- sapply(list_split_trial, function(x) {
  interaction(x$id, x$trial_index)[1]})

# Merge variables into "df_et_trial" (for combining with df_trial)
df_et_trial <- data.frame(
  merger_id,
  pd_low,
  pd_high,
  trial_number)
#  trial_number_in_block)

# New variable "trial_index" to merge df_trial with df_et_trial
df_trial$trial_index <- with(df_trial,
                             interaction(.thisTrialN, .thisRepN, block_counter))
df_trial$merger_id <- interaction(df_trial$id, df_trial$trial_index)
df_trial <- merge(df_trial, df_et_trial, id = "merger_id")

# rpd = baseline-corrected relative pupil size
df_trial$rpd <- df_trial$pd_high - df_trial$pd_low

# variables for manipulation conditions stimulus salience + task utility
df_trial <- df_trial %>%
  mutate(symbol_pair = str_extract(phase, "[^_]+$"),
         first_symbol = str_sub(symbol_pair, 1, 1),
         second_symbol = str_sub(symbol_pair, 2, 2),
         task_utility = case_when(
           first_symbol == "+" ~ "high",
           first_symbol == "-" ~ "low",
           TRUE ~ NA_character_),
         stimulus_salience = case_when(
           second_symbol == "+" ~ "high",
           second_symbol == "-" ~ "low",
           TRUE ~ NA_character_)) %>%
select(-symbol_pair, -first_symbol, -second_symbol)

df_trial$stimulus_duration <- df_trial$stimulus_duration * 1000 # in ms
df_trial$ISI_duration <- df_trial$ISI_duration * 1000 # in ms
df_trial$responses_rt <- as.numeric(gsub("\\[|\\]", "", df_trial$responses_rt)) # extract values from []
df_trial$responses_rt <- df_trial$responses_rt * 1000 # in ms
df$id <- as.factor(df$id) # id as factor

# Can be used to skip preprocessing and directly read data from .rds file:
saveRDS(df_trial,file=paste0(output_path,'/preprocessed_visual_ETdata_trial_structure.rds'))
saveRDS(df,file=paste0(output_path,'/preprocessed_visual_ETdata_trial_pupildata_structure.rds'))