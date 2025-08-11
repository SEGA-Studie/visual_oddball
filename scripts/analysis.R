# ===========================================================
# Script purpose: SEGA PROJECT - VISUAL ODDBALL -
# ANALYSIS
# Author: Anna K. Müller
# Date Created: `r paste(Sys.Date())`
# Email: anna.mueller@med.uni-frankfurt.de
# ===========================================================

## SETUP ####
# Load libraries
library(here) # consistent paths from working dir, Rproj not required
library(readr) # read data
library(dplyr)
library(tidyr)
library(kableExtra) # table formatting
library(ggsignif) # ggplot significance
library(ggplot2)
library(gridExtra)

# Set working directory
setwd(here::here())

# Paths
pupil_path <- here("data", "pupillometry")
eeg_path <- here("data", "eeg")
task_data_path <- here("data", "task_data")
output_path <- here("output")

## Read preprocessed data ####
df <- readRDS(paste0(output_path,'/preprocessed_visual_ETdata_trial_pupildata_structure.rds'))
ET_df <- readRDS(paste0(output_path,'/ET_df_for_analysis.rds'))
sample_table <- readRDS(paste0(output_path,'/sample_table.rds'))


sample_description_table <- kable(sample_table, caption = "Sample description", digits = 4) %>%
  kable_classic(full_width = F, html_font = "Cambria") %>% kable_styling
sample_description_table

