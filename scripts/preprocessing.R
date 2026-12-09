# ===========================================================
# Script purpose: SEGA PROJECT - VISUAL ODDBALL -
# READ, PREPROCESS PUPIL DATA AND MERGE WITH EEG DATA
# Author: Anna K. Müller
# Date Created: `r paste(Sys.Date())`
# Email: anna.mueller@med.uni-frankfurt.de
# ===========================================================

## SETUP ####
# Load libraries
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
if (!requireNamespace("rhdf5", quietly = TRUE))
  BiocManager::install("rhdf5")
library(rhdf5, warn.conflicts = FALSE) # read hdf files
library(here) # consistent paths from working dir, Rproj not required
library(data.table)
library(stringr)
library(pbapply)
library(zoo)
library(ggplot2)
library(dplyr)
library(pbapply)
library(readr) # Read data
library(ggsignif) # ggplot significance
library(gridExtra) # arrange questionnaire plots
library(tidyr) # EEG data reshaping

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

# UDF: extracts subject ID for file naming
extract_ids <- function(filename) {
  match <- regmatches(basename(filename),
                      regexpr("[0-9]{1,3}_",
                              basename(filename)))
  gsub("_", "", match)}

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
  df[ , intersect(cols_to_keep_et, names(df)), drop = FALSE]
})

## READ TASK DATA ####
data_files_task <- list.files(path = task_data_path, pattern = "\\.csv$",
                              full.names = TRUE)
list_task_data <- lapply(data_files_task, read.csv)

# Data frame names are unique subject IDs from file names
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
  cat("REMOVED THE FOLLOWING SUBJECTS FROM LIST_ET_DATA:\n")
  cat(paste0("  - ", et_only), sep = "\n")
  list_et_data <- list_et_data[common_names]
}
if (length(task_only) > 0) {
  cat("REMOVED THE FOLLOWING SUBJECTS FROM LIST_TASK_DATA:\n")
  cat(paste0("  - ", task_only), sep = "\n")
  list_task_data <- list_task_data[common_names]}

df_trial <- plyr::rbind.fill(list_task_data)

## MERGE EYE TRACKING AND TASK DATA ####
# Goal:assign each eye-tracking row to the trial it belongs to based on timestamps.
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

## PUPIL PREPROCESSING ####

# Create variables "trial_index" + "trial_number"
df_list <- pblapply(df_list, function(x) {
  # New variable trial_index (not unique for 3 baseline calibration trials and
  # the 3 standards at the beginning of each task block.
  x$trial_index <- with(x, droplevels(interaction(
    .thisTrialN, .thisRepN, block_counter)))
  # New variable: trial_number
  x$trial_number <- with(
    x, rep(seq_along(table(trial_index)),
           times = table(trial_index)))
  return(x)})

# Remove 3 preceding standards
standards_index <- c("-1.0.6", "-1.0.8", "-1.0.10", "-1.0.12", "-1.0.15", "-1.0.17", "-1.0.19", "-1.0.21")
any(df_list[[11]]$trial_index %in% standards_index) # check before exclusion (should return TRUE)
nrow(df_list[[1]]) # check before exclusion
standards_index <- c("-1.0.6", "-1.0.8", "-1.0.10", "-1.0.12", "-1.0.15", "-1.0.17", "-1.0.19", "-1.0.21")
df_list <- pblapply(df_list, function(x) {
  x <- subset(x, ! trial_index %in% standards_index)
  return(x)})
any(df_list[[11]]$trial_index %in% standards_index) # check after exclusion (should return FALSE)
nrow(df_list[[1]]) # check after exclusion

# list of all trials of all subjects.
# Each list element contains a df of trial data
list_split_trial <- pblapply(df_list, function(x) {
  split(x, x$trial_number)})
list_split_trial <- unlist(list_split_trial, recursive = FALSE)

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
  return(signal)}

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

# For memory reasons: Save the large objects to disk and
# remove them from environment
save(df_list, file = "output/large_object_df_list.RData")
save(df_trial, file = "output/large_object_df_trial.RData")
rm(df_list, df_trial)

# Bind trials together to a df
df <- dplyr::bind_rows(list_split_trial)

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

# df <- data.table::rbindlist(list_split_blocks)
# df <- Reduce(rbind, list_split_blocks)
# 
# rm(list_split_blocks)

df$id <- as.factor(df$id) # id as factor
df$trial <- as.factor(df$trial) # trial as factor

# Save the large objects to disk
save(list_split_trial, file = "output/large_object_list_split_trial.RData")
rm(list_split_trial)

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

# Can be used to skip preprocessing and directly read data from .rds file:
# df is a data frame with all pupil data, used for pupil plot within trial.

save(df, file = "output/large_object_df.RData")
rm(df)

#list_split_trial <- split(df, droplevels(interaction(df$id, df$trial_number)))

# Reload them large items (df_list, df_trial)
#load("output/large_object_df_list.RData")
load("output/large_object_df_trial.RData")
load("output/large_object_list_split_trial.RData")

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

rm(list_split_trial)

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

table(df_trial$phase[df_trial$phase %in% paste0("oddball_", c("--", "-+", "+-", "++"))])
df_trial <- merge(df_trial, df_et_trial, by = "merger_id", all.x = TRUE)

# Exclude 3 preceding standard trials at block start in df_trial
any(df_trial$trial_index %in% standards_index) # check before exclusion (should return TRUE)
nrow(df_trial)  # check before exclusion
df_trial <- df_trial[!df_trial$trial_index %in% standards_index, ]
any(df_trial$trial_index %in% standards_index) # check after exclusion (should return FALSE)
nrow(df_trial)  # check after exclusion

#table(df_trial_merged$phase[df_trial_merged$phase %in% paste0("oddball_", c("--", "-+", "+-", "++"))])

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
df_trial$id <- as.factor(df_trial$id)

## DEMOGRAPHICS ####
sample_description_data <- read_csv(here(
  "data", "sample_description", "checkliste.csv"),
  show_col_types = FALSE)

sample_description_data <- sample_description_data %>%
  rename(id = ID_Studie)

sample_description_data <- sample_description_data %>%
  mutate(
    age = as.integer(floor(as.numeric(date_data_collection - Geburt_Index) / 365.25))
  ) %>%
  mutate(
    age_check = ifelse(age < 12 | age > 18,
                       paste0("⚠️ Age ", age, " is out of range (12–18)."),
                       "✔️ Age is within range."))

read_questionnaire_data <- function(file_name, cols) {
  readr::read_delim(
    here::here("data", "sample_description", file_name),
    delim = ";",
    col_types = readr::cols_only(!!!cols))}

fsk_data <- read_questionnaire_data("FSK.csv", list(
  ID_Bado = col_character(),
  FSK_ges = col_integer()))

srs_data <- read_questionnaire_data("SRS.csv", list(
  ID_Bado = col_character(),
  Gesamtwert_N_k_RW = col_integer())) %>%
  dplyr::rename(SRS_Gesamtwert_N_k_RW = Gesamtwert_N_k_RW)

cbcl_data <- read_questionnaire_data("CBCL_4_18.csv", list(
  ID_Bado = col_character(),
  CBCL_T_INT = col_integer(),
  CBCL_T_EXT = col_integer(),
  CBCL_T_GES = col_integer()))

ysr_data <- read_questionnaire_data("YSR.csv", list(
  ID_Bado = col_character(),
  YSR_T_INT = col_integer(),
  YSR_T_EXT = col_integer(),
  YSR_T_GES = col_integer()))

sp2_data <- read_questionnaire_data("SP2_Eltern.csv", list(
  ID_Bado = col_character(),
  SP2_Eltern_RW_Visuell = col_integer()))

iq_data <- read_questionnaire_data("iq_estimates.csv", list(
  ID_Bado = col_character(),
  iq_verbal_estimate = col_double(), # double because decimal numbers
  iq_nonverbal_estimate = col_double()))


merged_sample_description <- sample_description_data %>%
  left_join(fsk_data,  by = "ID_Bado") %>%
  left_join(srs_data,  by = "ID_Bado") %>%
  left_join(cbcl_data, by = "ID_Bado") %>%
  left_join(ysr_data,  by = "ID_Bado") %>%
  left_join(sp2_data,  by = "ID_Bado") %>%
  left_join(iq_data,   by = "ID_Bado")

merged_sample_description <- merged_sample_description %>%
  mutate(across(c(group, id, ID_Bado, Geschlecht_Index), as.factor))

# SEGA_XXX -> XXX
merged_sample_description <- merged_sample_description %>%
  mutate(id = factor(
    as.integer(str_extract(as.character(id), "\\d+"))))

# Remove sample description data for excluded participants
merged_sample_description$id <- as.character(merged_sample_description$id)
df_trial$id <- as.character(df_trial$id) # %in% requires character type
merged_sample_description <- merged_sample_description[
  merged_sample_description$id %in% df_trial$id, ]
merged_sample_description$id <- as.factor(merged_sample_description$id)
df_trial$id <- as.factor(df_trial$id)

# ET_df_trial = subset of df_trial with ET data only from oddball phases, used for analysis
ET_only_oddball_phases <- df_trial %>%
  filter(grepl("oddball_", phase) & !grepl("practoddball_", phase))

### Keep only reaction times between 200-1500 ms
ET_only_oddball_phases$rt_before <- ET_only_oddball_phases$responses_rt
n_before <- sum(!is.na(ET_only_oddball_phases$rt_before)) # before applied exclusion criteria

# reaction time exclusion criteria:
n_not_oddball <- sum(!(ET_only_oddball_phases$trial == "oddball") & !is.na(ET_only_oddball_phases$rt_before))
n_too_low     <- sum(ET_only_oddball_phases$rt_before < 200 & !is.na(ET_only_oddball_phases$rt_before))
n_too_high    <- sum(ET_only_oddball_phases$rt_before > 1500 & !is.na(ET_only_oddball_phases$rt_before))

ET_only_oddball_phases$responses_rt <- ifelse(
  ET_only_oddball_phases$trial == "oddball" &
    ET_only_oddball_phases$rt_before >= 200 &
    ET_only_oddball_phases$rt_before <= 1500,
  ET_only_oddball_phases$rt_before, NA)
n_after <- sum(!is.na(ET_only_oddball_phases$responses_rt)) # after applied exclusion criteria

summary_table <- data.frame(
  Condition = c("Non-NA before filtering",
                "Set to NA: trial != oddball",
                "Set to NA: rt < 200",
                "Set to NA: rt > 1500",
                "Non-NA after filtering"),
  Count = c(n_before, n_not_oddball, n_too_low, n_too_high, n_after))

pdf("output/responses_rt_summary.pdf", width = 7, height = 5)
grid.table(summary_table)
dev.off()

## CONDITION LEVEL ####
# outcome variables averaged per condition
ET_df <- ET_only_oddball_phases %>%
  group_by(id, phase, stimulus = trial) %>%
  summarise(
    rpd = mean(rpd, na.rm = TRUE),
    pd_low = mean(pd_low, na.rm = TRUE),
    responses_median = mean(responses_median, na.rm = TRUE),
    responses_rt = mean(responses_rt, na.rm = TRUE),
    task_utility = first(task_utility),
    stimulus_salience = first(stimulus_salience),
    .groups = "drop")

# z-standardization of dependent variables
ET_df$z_rpd <- as.numeric(scale(ET_df$rpd))
ET_df$z_pd_low <- as.numeric(scale(ET_df$pd_low))

## Add group, gender, age and iq to ET_df
# id in same format (e. g. SEGA_041 -> 41) for matching with pupil data
ET_df$id <- as.factor(ET_df$id)
ET_df <- ET_df %>%
  left_join(
    merged_sample_description %>%
      select(id, group, age, gender = Geschlecht_Index, iq_verbal_estimate, iq_nonverbal_estimate),
    by = "id")

ET_df$stimulus <- as.factor(ET_df$stimulus)
ET_df$task_utility <- as.factor(ET_df$task_utility)
ET_df$stimulus_salience <- as.factor(ET_df$stimulus_salience)

## df FOR PUPIL PLOTS ####
## Add group to df
load("output/large_object_df.RData")
df <- df %>%
  left_join(
    merged_sample_description %>%
      select(id, group),
    by = "id")

saveRDS(df,file=paste0(output_path,'/preprocessed_df.rds'))

## ADD CONDITION LEVEL EEG DATA ####
data_files_eeg <- list.files(
  path = eeg_path,
  pattern = "\\.txt$",
  full.names = TRUE)

# MMN
mmn_data <- read.table(
  data_files_eeg[grep("Peaks_MMN_VisualOddball", data_files_eeg)],
  header = TRUE,
  fill = TRUE,
  skip = 1,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  sep = "")
mmn_data$id <- as.integer(sub("SEGA_?(\\d+).*", "\\1", mmn_data$File))

mmn_data$`L-Peak_Detection_MMN_Standard_shigh_ulow` <- as.character(mmn_data$`L-Peak_Detection_MMN_Standard_shigh_ulow`)
mmn_data$`L-Peak_Detection_MMN_Standard_slow_ulow` <- as.character(mmn_data$`L-Peak_Detection_MMN_Standard_slow_ulow`)
mmn_data$`L-Peak_Detection_MMN_Oddball_shigh_ulow` <- as.character(mmn_data$`L-Peak_Detection_MMN_Oddball_shigh_ulow`)
mmn_data$`L-Peak_Detection_MMN_Oddball_slow_ulow` <- as.character(mmn_data$`L-Peak_Detection_MMN_Oddball_slow_ulow`)
mmn_data$`L-Peak_Detection_MMN_Standard_shigh_uhigh` <- as.character(mmn_data$`L-Peak_Detection_MMN_Standard_shigh_uhigh`)
mmn_data$`L-Peak_Detection_MMN_Standard_slow_uhigh` <- as.character(mmn_data$`L-Peak_Detection_MMN_Standard_slow_uhigh`)
mmn_data$`L-Peak_Detection_MMN_Oddball_shigh_uhigh` <- as.character(mmn_data$`L-Peak_Detection_MMN_Oddball_shigh_uhigh`)
mmn_data$`L-Peak_Detection_MMN_Oddball_slow_uhigh` <- as.character(mmn_data$`L-Peak_Detection_MMN_Oddball_slow_uhigh`)

mmn_reshaped <- mmn_data %>%
  select(-File) %>% 
  pivot_longer(
    cols = -id,
    names_to = "Condition",
    values_to = "Value") %>%
  mutate(
    # latency vs amplitude
    measure = ifelse(str_starts(Condition, "L-Peak"), "mmn_latency", "mmn_amplitude"),
    # extract stimulus
    stimulus = ifelse(str_detect(Condition, "Standard"), "standard", "oddball"),
    # extract salience from "s..." 
    stimulus_salience = case_when(
      str_detect(Condition, "shigh") ~ "high",
      str_detect(Condition, "slow") ~ "low"),
    # extract utility from "u..."
    task_utility = case_when(
      str_detect(Condition, "uhigh") ~ "high",
      str_detect(Condition, "ulow") ~ "low")) %>%
  select(id, stimulus, task_utility, stimulus_salience, measure, Value) %>%
  pivot_wider(
    names_from = measure,
    values_from = Value) %>%
  mutate(
    id = as.factor(id),
    stimulus = as.factor(stimulus),
    stimulus_salience = as.factor(stimulus_salience),
    task_utility = as.factor(task_utility),
    mmn_latency = as.numeric(mmn_latency),
    mmn_amplitude = as.numeric(str_replace(mmn_amplitude, ",", ".")))

# MMN difference wave
mmn_diff_data <- read.table(
  data_files_eeg[grep("Peaks_MMN_diff", data_files_eeg)],
  header = TRUE,
  fill = TRUE,
  skip = 1,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  sep = "")
mmn_diff_data$id <- as.integer(sub("SEGA_?(\\d+).*", "\\1", mmn_diff_data$File))

mmn_diff_data$`L-Peak_Detection_shigh_uhigh_MMN_diff` <- as.character(mmn_diff_data$`L-Peak_Detection_shigh_uhigh_MMN_diff`)
mmn_diff_data$`L-Peak_Detection_shigh_ulow_MMN_diff` <- as.character(mmn_diff_data$`L-Peak_Detection_shigh_ulow_MMN_diff`)
mmn_diff_data$`L-Peak_Detection_slow_uhigh_MMN_diff` <- as.character(mmn_diff_data$`L-Peak_Detection_slow_uhigh_MMN_diff`)
mmn_diff_data$`L-Peak_Detection_slow_ulow_MMN_diff` <- as.character(mmn_diff_data$`L-Peak_Detection_slow_ulow_MMN_diff`)

mmn_diff_reshaped <- mmn_diff_data %>%
  select(-File) %>% 
  pivot_longer(
    cols = -id,
    names_to = "Condition",
    values_to = "Value") %>%
  mutate(
    # latency vs amplitude
    measure = ifelse(str_starts(Condition, "L-Peak"), "mmn_latency", "mmn_amplitude"),
    # extract stimulus
    stimulus = ifelse(str_detect(Condition, "Standard"), "standard", "oddball"),
    # extract salience from "s..." 
    stimulus_salience = case_when(
      str_detect(Condition, "shigh") ~ "high",
      str_detect(Condition, "slow") ~ "low"),
    # extract utility from "u..."
    task_utility = case_when(
      str_detect(Condition, "uhigh") ~ "high",
      str_detect(Condition, "ulow") ~ "low")) %>%
  select(id, stimulus, task_utility, stimulus_salience, measure, Value) %>%
  pivot_wider(
    names_from = measure,
    values_from = Value) %>%
  mutate(
    id = as.factor(id),
    stimulus = as.factor(stimulus),
    stimulus_salience = as.factor(stimulus_salience),
    task_utility = as.factor(task_utility),
    mmn_latency = as.numeric(mmn_latency),
    mmn_amplitude = as.numeric(str_replace(mmn_amplitude, ",", ".")))

lookup_vars <- ET_df %>%
  select(id, group, age, gender) %>%
  distinct()

mmn_diff_reshaped <- mmn_diff_reshaped %>%
  left_join(lookup_vars, by = "id")

mmn_diff_df <- mmn_diff_reshaped # rename df
rm(mmn_diff_reshaped)

mmn_diff_df$z_mmn_latency <- as.numeric(scale(mmn_diff_df$mmn_latency))
mmn_diff_df$z_mmn_amplitude <- as.numeric(scale(mmn_diff_df$mmn_amplitude))

saveRDS(mmn_diff_df,file=paste0(output_path,'/mmn_difference_waves_condition.rds'))

# P3
P3_data <- read.table(
  data_files_eeg[grep("Peaks_P3_VisualOddball", data_files_eeg)],
  header = TRUE,
  fill = TRUE,
  skip = 1,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  sep = "")
P3_data$id <- as.integer(sub("SEGA_?(\\d+).*", "\\1", P3_data$File))

cols_to_convert <- c(
  "L-Peak_Detection_P3_Standard_shigh_uhigh",
  "L-Peak_Detection_P3_Standard_shigh_ulow",
  "L-Peak_Detection_P3_Standard_slow_uhigh",
  "L-Peak_Detection_P3_Standard_slow_ulow",
  "L-Peak_Detection_P3_Oddball_shigh_uhigh",
  "L-Peak_Detection_P3_Oddball_shigh_ulow",
  "L-Peak_Detection_P3_Oddball_slow_uhigh",
  "L-Peak_Detection_P3_Oddball_slow_ulow")
P3_data[cols_to_convert] <- lapply(P3_data[cols_to_convert], as.character)

P3_reshaped <- P3_data %>%
  select(-File) %>% 
  pivot_longer(
    cols = -id,
    names_to = "Condition",
    values_to = "Value") %>%
  mutate(
    # latency vs amplitude
    measure = ifelse(str_starts(Condition, "L-Peak"), "P3_latency", "P3_amplitude"),
    # extract stimulus
    stimulus = ifelse(str_detect(Condition, "Standard"), "standard", "oddball"),
    # extract salience from "s..." 
    stimulus_salience = case_when(
      str_detect(Condition, "shigh") ~ "high",
      str_detect(Condition, "slow") ~ "low"),
    # extract utility from "u..."
    task_utility = case_when(
      str_detect(Condition, "uhigh") ~ "high",
      str_detect(Condition, "ulow") ~ "low")) %>%
  select(id, stimulus, task_utility, stimulus_salience, measure, Value) %>%
  pivot_wider(
    names_from = measure,
    values_from = Value) %>%
  mutate(
    id = as.factor(id),
    stimulus = as.factor(stimulus),
    stimulus_salience = as.factor(stimulus_salience),
    task_utility = as.factor(task_utility),
    P3_latency = as.numeric(P3_latency),
    P3_amplitude = as.numeric(str_replace(P3_amplitude, ",", ".")))

et_erp_condition <- ET_df %>%
  left_join(
    mmn_reshaped %>%
      select(id, stimulus, task_utility, stimulus_salience, mmn_latency, mmn_amplitude),
    by = c("id", "stimulus", "task_utility", "stimulus_salience")) %>%
  left_join(
    P3_reshaped %>%
      select(id, stimulus, task_utility, stimulus_salience, P3_latency, P3_amplitude),
    by = c("id", "stimulus", "task_utility", "stimulus_salience"))

et_erp_condition$z_mmn_latency <- as.numeric(scale(et_erp_condition$mmn_latency))
et_erp_condition$z_mmn_amplitude <- as.numeric(scale(et_erp_condition$mmn_amplitude))
et_erp_condition$z_P3_latency <- as.numeric(scale(et_erp_condition$P3_latency))
et_erp_condition$z_P3_amplitude <- as.numeric(scale(et_erp_condition$P3_amplitude))
et_erp_condition$z_responses_rt <- as.numeric(scale(et_erp_condition$responses_rt))

saveRDS(et_erp_condition,file=paste0(output_path,'/et_erp_condition_for_analysis.rds'))

# ------- begin reviewer 2026-12-08
# et_erp_condition_without_anxiety: participants from MHC group with a primary anxiety diagnosis are excluded.

et_erp_condition <- readRDS(paste0(output_path,'/et_erp_condition_for_analysis.rds'))



# ------- begin reviewer 2026-12-08
# et_erp_condition_without_anxiety:
# Participants from the MHC group with a primary anxiety diagnosis are excluded.
ids_anxiety <- c(65, 84, 85, 101, 111, 120, 129, 132,
                 148, 150, 177, 195)
et_erp_condition_without_anxiety <- et_erp_condition[
  !et_erp_condition[[1]] %in% ids_anxiety, ]

saveRDS(
  et_erp_condition_without_anxiety,
  paste0(output_path, '/et_erp_condition_without_anxiety.rds'))
# et_erp_condition_without_depression:
# Participants from the MHC group with a primary depression diagnosis are excluded.
ids_depression <- c(15, 22, 61, 72, 100, 106, 114, 115,
                    117, 125, 126, 136, 161, 164, 166)
et_erp_condition_without_depression <- et_erp_condition[
  !et_erp_condition[[1]] %in% ids_depression, ]

saveRDS(
  et_erp_condition_without_depression, paste0(output_path, '/et_erp_condition_without_depression.rds'))
# ------- end reviewer 2026-12-08

## Clean up: Remove saved RData objects in output folder
file.remove("output/large_object_df.RData")
file.remove("output/large_object_df_list.RData")
file.remove("output/large_object_list_split_trial.RData")
file.remove("output/large_object_df_trial.RData")

# Add RT per subject to merged_sample_description
mean_rt_per_id <- et_erp_condition %>%
  group_by(id) %>%
  summarise(
    mean_responses_rt = mean(responses_rt, na.rm = TRUE),
    mean_z_responses_rt = mean(z_responses_rt, na.rm = TRUE),
    .groups = "drop")
merged_sample_description <- merged_sample_description %>%
  left_join(mean_rt_per_id, by = "id")

## TRIAL LEVEL ####
ET_only_oddball_phases <- ET_only_oddball_phases %>%
  left_join(
    merged_sample_description %>%
      select(id, group, age, gender = Geschlecht_Index, iq_verbal_estimate, iq_nonverbal_estimate),
    by = "id")

# z-standardization
ET_only_oddball_phases$z_pd_low <- as.numeric(scale(ET_only_oddball_phases$pd_low))
ET_only_oddball_phases$z_rpd <- as.numeric(scale(ET_only_oddball_phases$rpd))
ET_only_oddball_phases$z_responses_rt <- as.numeric(scale(ET_only_oddball_phases$responses_rt))

# data types
ET_only_oddball_phases$phase <- as.factor(ET_only_oddball_phases$phase)
ET_only_oddball_phases$stimulus_salience <- as.factor(ET_only_oddball_phases$stimulus_salience)
ET_only_oddball_phases$task_utility <- as.factor(ET_only_oddball_phases$task_utility)
ET_only_oddball_phases$trial <- as.factor(ET_only_oddball_phases$trial)

# df_trial_only_oddball_blocks = subset of df_trial with exclusively oddball phase
# nrow(df_trial) # check before filtering
# unique(df_trial$phase) # check before filtering (should incl. all phases, e. g. baseline, practoddball)
# df_trial_only_oddball_blocks <- df_trial %>%
#   filter(grepl("oddball_", phase) & !grepl("practoddball_", phase)) %>%
#   mutate(phase = droplevels(phase))
# nrow(df_trial_only_oddball_blocks) # check after filtering
# unique(df_trial_only_oddball_blocks$phase) # check after filtering (should only be oddball phases)
# table(df_trial_only_oddball_blocks$id) # check: should be 600 trials/id

# rename trial -> stimulus + loose unused factor levels
ET_only_oddball_phases <- ET_only_oddball_phases %>%
  rename(stimulus = trial) %>%        # rename column
  mutate(stimulus = droplevels(stimulus))  # drop unused factor levels


## ADD TRIAL LEVEL EGG DATA  ####
# List .txt files containing "P3_single_trial_" in their names
eeg_file_list <- list.files(
  path = eeg_path, 
  pattern = "P3_single_trial_.*\\.txt$", 
  full.names = TRUE)

# Read and combine all files into a single data frame
# Using read_table() ensures proper parsing of space/tab-delimited files
P3_single_trial_data <- eeg_file_list %>%
  lapply(read_table, col_types = cols()) %>%
  bind_rows()

# Correct misnamed file
P3_single_trial_data <- P3_single_trial_data %>%
  mutate(Filename = str_replace_all(Filename, "SEGA003_VisualOddball_05012023", 
                                    "SEGA_003_VisualOddball_05012023"))

# Extract the id from the filename
P3_single_trial_data <- P3_single_trial_data %>%
  mutate(
    id = str_extract(Filename, "SEGA_(\\d{3})") %>%
      str_remove("SEGA_") %>%
      as.integer(),      # remove leading zeros
    id = as.factor(id))      # convert numeric ID to factor

# Rename amplitude + latency columns
P3_single_trial_data <- P3_single_trial_data %>%
  rename(
    P3_latency = `MaxP3-L`,
    P3_amplitude = `MaxP3-V`)

# Keep only rows with valid segments per id
# (Segments present in ET_only_oddball_phases)
valid_segments <- ET_only_oddball_phases %>%
  select(id, oddball_trial_counter)

P3_single_trial_data <- P3_single_trial_data %>%
  inner_join(valid_segments, 
             by = c("id" = "id", "Segment" = "oddball_trial_counter"))

# Merge P3 data with ET_only_oddball_phases to et_erp_trial
et_erp_trial <- ET_only_oddball_phases %>%
  left_join(P3_single_trial_data %>% select(id, Segment, "P3_latency", "P3_amplitude"), 
            by = c("id" = "id", "oddball_trial_counter" = "Segment"))

# z-standardization of P3 amplitude + latency
et_erp_trial$P3_amplitude <- as.numeric(as.character(et_erp_trial$P3_amplitude))
et_erp_trial$P3_latency <- as.numeric(as.character(et_erp_trial$P3_latency))
et_erp_trial$z_P3_amplitude <- as.numeric(scale(et_erp_trial$P3_amplitude))
et_erp_trial$z_P3_latency <- as.numeric(scale(et_erp_trial$P3_latency))

# save data frame for trial-level analyses
saveRDS(et_erp_trial,file=paste0(output_path,'/et_erp_trial.rds'))

## SAMPLE DESCRIPTION TABLE ####

# Add number of included (eeg/et)trials to merged_sample_description
et_erp_trial$id <- trimws(as.character(et_erp_trial$id))
merged_sample_description$id <- trimws(as.character(merged_sample_description$id))

merged_sample_description$included_trials_et <- NA
merged_sample_description$included_trials_eeg <- NA

for (row in 1:nrow(merged_sample_description)) {
  SEGA_ID <- merged_sample_description[[row, "id"]]   # scalar
  id_df <- et_erp_trial[et_erp_trial$id == SEGA_ID,
                        c("z_rpd", "z_P3_amplitude")]
  sum_trials_et  <- sum(!is.na(id_df$z_rpd))
  sum_trials_eeg <- sum(!is.na(id_df$z_P3_amplitude))
  merged_sample_description$included_trials_et[row]  <- sum_trials_et  / 600
  merged_sample_description$included_trials_eeg[row] <- sum_trials_eeg / 600}
et_erp_trial$id <- as.factor(et_erp_trial$id)
merged_sample_description$id <- as.factor(merged_sample_description$id)

# ______ begin of reviewer answer 2026-12-08
# Add range of valid trials for eeg + pupillometry data
# Calculate the number of valid trials per participant
library(dplyr)

# Count valid trials per participant
trial_counts <- et_erp_trial %>%
  group_by(group, id) %>%
  summarise(
    valid_trials_et  = sum(!is.na(z_rpd)),
    valid_trials_eeg = sum(!is.na(z_P3_amplitude)),
    .groups = "drop"
  )

# Print minimum and maximum valid trials per group
for (g in c("ASD", "CON", "MHC")) {
  group_data <- trial_counts %>%
    filter(group == g)
  cat("\nGroup:", g, "\n")
  
  # ET: only participants with > 0 valid trials
  et_data <- group_data %>%
    filter(valid_trials_et > 0)
  cat("ET (z_rpd): min =",
      min(et_data$valid_trials_et),
      ", max =",
      max(et_data$valid_trials_et), "\n")
  
  # EEG: only participants with > 0 valid trials
  eeg_data <- group_data %>%
    filter(valid_trials_eeg > 0)
  
  cat("EEG (z_P3_amplitude): min =",
      min(eeg_data$valid_trials_eeg),
      ", max =",
      max(eeg_data$valid_trials_eeg), "\n")
}
# ______ end of reviewer answer 2026-12-08


# Add trial_duration to merged_sample_description
et_erp_trial$stimulus_isi_duration <- (et_erp_trial$stimulus_duration + et_erp_trial$ISI_duration)/1000

stimulus_isi_df <- et_erp_trial %>%
  group_by(id) %>%
  summarise(stimulus_isi_duration = 
              mean(stimulus_duration + ISI_duration, na.rm = TRUE) / 1000)

merged_sample_description <- merged_sample_description %>%
  left_join(stimulus_isi_df, by = "id")

# Add accuracy measures (omission, commission errors)
## Problem: Column responses_timestamp is character with format [value]/[].
et_erp_trial$responses_timestamp_num <- as.numeric(
  gsub("\\[|\\]", "",                    # remove []
       na_if(et_erp_trial$responses_timestamp, "[]")))  # [] → NA

## omissions_per_id
omissions_summary <- et_erp_trial %>%
  group_by(id) %>%
  summarise(
    no_missed_oddballs = sum(stimulus == "oddball" & is.na(responses_timestamp_num)),
    no_oddballs = sum(stimulus == "oddball"),
    .groups = "drop") %>%
  mutate(
    omissions_per_id = (no_missed_oddballs / no_oddballs) * 100) %>% # in % for reporting
  select(id, omissions_per_id)  # keep only the new variable

## merge into merged_sample_description
merged_sample_description <- merged_sample_description %>%
  left_join(omissions_summary, by = "id")

## commission_per_id
commissions_summary <- et_erp_trial %>%
  group_by(id) %>%
  summarise(
    no_responded_standards = sum(stimulus == "standard" & !is.na(responses_timestamp_num)),
    no_standards = sum(stimulus == "standard"),
    .groups = "drop") %>%
  mutate(
    commissions_per_id = (no_responded_standards / no_standards) * 100) %>% # in % for reporting
  select(id, commissions_per_id)  # keep only the new variable

## merge into merged_sample_description
merged_sample_description <- merged_sample_description %>%
  left_join(commissions_summary, by = "id")

# Statistics for sample descriptive data
mean_sd_str <- function(x) {
  m <- round(mean(x, na.rm = TRUE), 1)
  s <- round(sd(x, na.rm = TRUE), 1)
  paste0(m, " (", s, ")")}

fun_return_descriptives <- function(group) {
  group_df <- merged_sample_description[merged_sample_description$group == group, ]
  n <- length(unique(group_df$id))
  male <- sum(group_df$Geschlecht_Index == "männlich", na.rm = TRUE)
  female <- sum(group_df$Geschlecht_Index == "weiblich", na.rm = TRUE)
  gender_f_m <- paste0(female, "/", male)
  age <- mean_sd_str(group_df$age)
  srs <- mean_sd_str(group_df$SRS_Gesamtwert_N_k_RW)
  cbcl <- mean_sd_str(group_df$CBCL_T_GES)
  scq <- mean_sd_str(group_df$FSK_ges)
  ysr <- mean_sd_str(group_df$YSR_T_GES)
  sp2_visual <- mean_sd_str(group_df$SP2_Eltern_RW_Visuell)
  iq_verbal <- mean_sd_str(group_df$iq_verbal_estimate)
  iq_nonverbal <- mean_sd_str(group_df$iq_nonverbal_estimate)
  included_trials_et_mean <- round((mean(group_df$included_trials_et))*100, digits = 1)
  included_trials_et_sd <- round((sd(group_df$included_trials_et))*100, digits = 1)
  included_trials_et <- paste(included_trials_et_mean, "(", included_trials_et_sd, ")")
  included_trials_eeg_mean <- round((mean(group_df$included_trials_eeg))*100, digits = 1)
  included_trials_eeg_sd <- round((sd(group_df$included_trials_eeg))*100, digits = 1)
  included_trials_eeg <- paste(included_trials_eeg_mean, "(", included_trials_eeg_sd, ")")
  stimulus_isi_duration <- mean_sd_str(group_df$stimulus_isi_duration)
  reaction_time <- mean_sd_str(group_df$mean_responses_rt)
  commissions <- mean_sd_str(group_df$commissions_per_id)
  omissions <- mean_sd_str(group_df$omissions_per_id)

  group_description <- data.frame(
    n,
    gender_f_m,
    age,
    srs,
    cbcl,
    scq,
    ysr,
    sp2_visual,
    iq_verbal,
    iq_nonverbal,
    included_trials_et,
    included_trials_eeg,
    stimulus_isi_duration,
    reaction_time,
    commissions,
    omissions)
  t(group_description)}

# Apply for each group
asd_description <- fun_return_descriptives("ASD")
colnames(asd_description) <- "ASD"
con_description <- fun_return_descriptives("CON")
colnames(con_description) <- "CON"
mhc_description <- fun_return_descriptives("MHC")
colnames(mhc_description) <- "MHC"

# p-values for descriptive statistics
age_anova <- aov(age ~ group, data = merged_sample_description)
age_anova_p <- summary(age_anova)[[1]][["Pr(>F)"]][[1]]
gender_chi2 <- chisq.test(merged_sample_description$Geschlecht_Index, merged_sample_description$group)
gender_chi2_p <- gender_chi2$p.value
srs_anova <- aov(SRS_Gesamtwert_N_k_RW ~ group, data = merged_sample_description)
srs_anova_p <- summary(srs_anova)[[1]][["Pr(>F)"]][[1]]
cbcl_anova <- aov(CBCL_T_GES ~ group, data = merged_sample_description)
cbcl_anova_p <- summary(cbcl_anova)[[1]][["Pr(>F)"]][[1]]
scq_anova <- aov(FSK_ges ~ group, data = merged_sample_description)
scq_anova_p <- summary(scq_anova)[[1]][["Pr(>F)"]][[1]]
ysr_anova <- aov(YSR_T_GES ~ group, data = merged_sample_description)
ysr_anova_p <- summary(ysr_anova)[[1]][["Pr(>F)"]][[1]]
sp2_anova <- aov(SP2_Eltern_RW_Visuell ~ group, data = merged_sample_description)
sp2_anova_p <- summary(sp2_anova)[[1]][["Pr(>F)"]][[1]]
iq_verbal_anova <- aov(iq_verbal_estimate ~ group, data = merged_sample_description)
iq_verbal_anova_p <- summary(iq_verbal_anova)[[1]][["Pr(>F)"]][[1]]
iq_nonverbal_anova <- aov(iq_nonverbal_estimate ~ group, data = merged_sample_description)
iq_nonverbal_anova_p <- summary(iq_nonverbal_anova)[[1]][["Pr(>F)"]][[1]]
included_trials_et_anova <- aov(included_trials_et ~ group, data = merged_sample_description)
included_trials_et_p <- summary(included_trials_et_anova)[[1]][["Pr(>F)"]][[1]]
included_trials_eeg_anova <- aov(included_trials_eeg ~ group, data = merged_sample_description)
included_trials_eeg_p <- summary(included_trials_eeg_anova)[[1]][["Pr(>F)"]][[1]]
stimulus_isi_duration_anova <- aov(stimulus_isi_duration ~ group, data = merged_sample_description)
stimulus_isi_duration_anova_p <- summary(stimulus_isi_duration_anova)[[1]][["Pr(>F)"]][[1]]
reaction_time_anova <- aov(mean_responses_rt ~ group, data = merged_sample_description)
reaction_time_anova_p <- summary(reaction_time_anova)[[1]][["Pr(>F)"]][[1]]
commissions_anova <- aov(commissions_per_id ~ group, data = merged_sample_description)
commissions_p <- summary(commissions_anova)[[1]][["Pr(>F)"]][[1]]
omissions_anova <- aov(omissions_per_id ~ group, data = merged_sample_description)
omissions_p <- summary(omissions_anova)[[1]][["Pr(>F)"]][[1]]

p_values <- c(
  NA,
  gender_chi2_p,
  age_anova_p,
  srs_anova_p,
  cbcl_anova_p,
  scq_anova_p,
  ysr_anova_p,
  sp2_anova_p,
  iq_verbal_anova_p,
  iq_nonverbal_anova_p,
  included_trials_et_p,
  included_trials_eeg_p,
  stimulus_isi_duration_anova_p,
  reaction_time_anova_p,
  commissions_p,
  omissions_p)

p_value <- sapply(p_values, function(p) {
  if (is.na(p)) {
    NA
  } else if (p < 0.001) {
    "< 0.001"
  } else {
    format(p, scientific = F)
    round(p, 3)
  }})

# Define the group pairs
groups <- c("ASD", "CON", "MHC")
pairwise_combinations <- combn(groups, 2, simplify = FALSE)
pair_names <- sapply(pairwise_combinations, function(x) paste(x, collapse = "_vs_"))

# Chi-squared test for categorical variable Geschlecht_Index
chi_sq_results <- list()
for (pair in pairwise_combinations) {
  subset_data <- droplevels(merged_sample_description[merged_sample_description$group %in% pair, ])
  tab <- table(subset_data$Geschlecht_Index, subset_data$group)
  # Convert to numeric matrix
  tab_matrix <- as.matrix(tab)
  # Run chi-squared test
  test <- chisq.test(tab_matrix)
  # Store result
  chi_sq_results[[paste(pair, collapse = "_vs_")]] <- test}
# P-values only
chi_sq_row <- sapply(chi_sq_results, function(x) x$p.value)

# List of continuous variables
variables <- c(
  "age",
  "SRS_Gesamtwert_N_k_RW",
  "CBCL_T_GES",
  "FSK_ges",
  "YSR_T_GES",
  "SP2_Eltern_RW_Visuell",
  "iq_verbal_estimate",
  "iq_nonverbal_estimate",
  "included_trials_et",
  "included_trials_eeg",
  "stimulus_isi_duration",
  "mean_responses_rt",
  "commissions_per_id",
  "omissions_per_id")

# Function for t-test p-values
get_pvalues <- function(var_name) {
  sapply(pairwise_combinations, function(pair) {
    subset_data <- merged_sample_description[merged_sample_description$group %in% pair, ]
    t.test(subset_data[[var_name]] ~ subset_data$group)$p.value})}

# Compute all t-test p-values
pvalue_table <- sapply(variables, get_pvalues)
pvalue_table <- as.data.frame(t(pvalue_table))
colnames(pvalue_table) <- pair_names

# extra empty row for n
empty_row <- rep(NA, ncol(pvalue_table))

# Combine empty row, t-test + chi-sq
p_group_comp <- rbind(n = empty_row, gender_f_m = chi_sq_row, pvalue_table)

# Make p value format nicer
format_p <- function(p) {
  if (is.na(p)) {
    return(NA)
  } else if (p < 0.001) {
    return("< 0.001")
  } else if (p < 0.01) {
    return("< 0.01")
  } else if (p < 0.05) {
    return("< 0.05")
  } else {
    return(format(round(p, 3), nsmall = 3, scientific = FALSE))}}
p_group_comp_formatted <- as.data.frame(lapply(p_group_comp, function(col) sapply(col, format_p)))
rownames(p_group_comp_formatted) <- rownames(p_group_comp)
p_group_comp_formatted

sample_table <- cbind(asd_description, con_description, mhc_description, p_value, p_group_comp_formatted)

rownames(sample_table)[rownames(sample_table) == "gender_f_m"] <- "gender (f/m)"
rownames(sample_table)[rownames(sample_table) == "stimulus_isi_duration"] <- "stimulus_isi_duration [s]"
rownames(sample_table)[rownames(sample_table) == "included_trials_et"] <- "included_trials_et [%]"
rownames(sample_table)[rownames(sample_table) == "included_trials_eeg"] <- "included_trials_eeg [%]"
rownames(sample_table)[rownames(sample_table) == "reaction_time"] <- "reaction time"
rownames(sample_table)[rownames(sample_table) == "commissions"] <- "commission error rate [%]"
rownames(sample_table)[rownames(sample_table) == "omissions"] <- "omission error rate [%]"

colnames(sample_table)[colnames(sample_table) == "p_value"] <- "Overall p value"

saveRDS(sample_table,file=paste0(output_path,'/sample_table.rds'))

## Questionnaire plots are saved as PDF + TIFF
plot_scq <- ggplot(merged_sample_description, aes(x = group, y = FSK_ges), col = "group") + 
  geom_boxplot(fill = "grey") +
  geom_signif(comparisons = list(c("ASD", "CON"), c("ASD", "MHC"), c("MHC", "CON")),
              map_signif_level=TRUE,
              y_position = c(24, 25.5, 21)) +
  theme_bw() + 
  theme_classic() +
  ggtitle("SCQ") +
  theme(
      plot.title = element_text(face = "bold"),
      axis.title.x = element_text(face = "bold"),
      axis.title.y = element_text(face = "bold"),
      axis.text.x = element_text(size = 14, face = "bold"),
      axis.text.y = element_text(size = 14, face = "bold"))

## Plot srs
plot_srs <- ggplot(merged_sample_description, aes(x = group, y = SRS_Gesamtwert_N_k_RW), col = "group") + 
  geom_boxplot(fill = "grey") +
  geom_signif(comparisons = list(c("ASD", "CON"), c("ASD", "MHC"), c("MHC", "CON")),
              map_signif_level=TRUE,
              y_position = c(42, 45, 40)) +
  theme_bw() + 
  theme_classic() +
  ggtitle("SRS") +
  theme(
    plot.title = element_text(face = "bold"),
    axis.title.x = element_text(face = "bold"),
    axis.title.y = element_text(face = "bold"),
    axis.text.x = element_text(size = 14, face = "bold"),
    axis.text.y = element_text(size = 14, face = "bold"))

## Plot cbcl
plot_cbcl <- ggplot(merged_sample_description, aes(x = group, y = CBCL_T_GES), col = "group") + 
  geom_boxplot(fill = "grey") +
  geom_signif(comparisons = list(c("ASD", "CON"), c("ASD", "MHC"), c("MHC", "CON")),
              map_signif_level=TRUE,
              y_position = c(87, 90, 84)) +
  theme_bw() + 
  theme_classic() +
  ggtitle("CBCL") +
  theme(
    plot.title = element_text(face = "bold"),
    axis.title.x = element_text(face = "bold"),
    axis.title.y = element_text(face = "bold"),
    axis.text.x = element_text(size = 14, face = "bold"),
    axis.text.y = element_text(size = 14, face = "bold"))

## Plot ysr
plot_ysr <- ggplot(merged_sample_description, aes(x = group, y = YSR_T_GES), col = "group") + 
  geom_boxplot(fill = "grey") +
  geom_signif(comparisons = list(c("ASD", "CON"), c("ASD", "MHC"), c("MHC", "CON")),
              map_signif_level=TRUE,
              y_position = c(87, 90, 84)) +
  theme_bw() + 
  theme_classic() +
  ggtitle("YSR") +
  theme(
    plot.title = element_text(face = "bold"),
    axis.title.x = element_text(face = "bold"),
    axis.title.y = element_text(face = "bold"),
    axis.text.x = element_text(size = 14, face = "bold"),
    axis.text.y = element_text(size = 14, face = "bold"))

## Plot sp2 visual
plot_sp2 <- ggplot(merged_sample_description, aes(x = group, y = SP2_Eltern_RW_Visuell), col = "group") + 
  geom_boxplot(fill = "grey") +
  geom_signif(comparisons = list(c("ASD", "CON"), c("ASD", "MHC"), c("MHC", "CON")),
              map_signif_level=TRUE,
              y_position = c(43, 46, 40)) +
  theme_bw() + 
  theme_classic() +
  ggtitle("SP2 visual") +
  theme(
    plot.title = element_text(face = "bold"),
    axis.title.x = element_text(face = "bold"),
    axis.title.y = element_text(face = "bold"),
    axis.text.x = element_text(size = 14, face = "bold"),
    axis.text.y = element_text(size = 14, face = "bold"))

pdf("output/questionnaire_plots.pdf", width = 10, height = 12)
grid.arrange(
  plot_scq,
  plot_srs,
  plot_cbcl,
  plot_ysr,
  plot_sp2,
  ncol = 2)
dev.off()

tiff("output/questionnaire_plots.tiff", width = 10, height = 12, units = "in", res = 300)  # Auflösung in dpi
grid.arrange(
  plot_scq,
  plot_srs,
  plot_cbcl,
  plot_ysr,
  plot_sp2,
  ncol = 2)
dev.off()

## IQ plots are saved as PDF 
plot_verbal_iq <- ggplot(merged_sample_description, aes(x = group, y = iq_verbal_estimate), col = "group") + 
  geom_boxplot(fill = "grey") +
  geom_signif(comparisons = list(c("ASD", "CON"), c("ASD", "MHC"), c("MHC", "CON")),
              map_signif_level=TRUE,
              y_position = c(131, 135, 127)) +
  theme_bw() + 
  theme_classic() +
  ggtitle("iq_verbal") +
  theme(
    plot.title = element_text(face = "bold"),
    axis.title.x = element_text(face = "bold"),
    axis.title.y = element_text(face = "bold"))

plot_nonverbal_iq <- ggplot(merged_sample_description, aes(x = group, y = iq_nonverbal_estimate), col = "group") + 
  geom_boxplot(fill = "grey") +
  geom_signif(comparisons = list(c("ASD", "CON"), c("ASD", "MHC"), c("MHC", "CON")),
              map_signif_level=TRUE,
              y_position = c(141, 145, 137)) +
  theme_bw() + 
  theme_classic() +
  ggtitle("iq_nonverbal") +
  theme(
    plot.title = element_text(face = "bold"),
    axis.title.x = element_text(face = "bold"),
    axis.title.y = element_text(face = "bold"))

pdf("output/iq_plots.pdf", width = 12, height = 6)
grid.arrange(
  plot_verbal_iq,
  plot_nonverbal_iq,
  ncol = 2)
dev.off()
