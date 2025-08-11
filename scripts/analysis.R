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
library(dplyr)
library(kableExtra) # table formatting
library(gridExtra)
require(performance) # marginal + conditional R2
require(lme4) # linear-mixed-effects models
require(lmerTest) # linear-mixed-effects models
library(emmeans) # post-hoc tests

# Set working directory
setwd(here::here())

# Paths
pupil_path <- here("data", "pupillometry")
eeg_path <- here("data", "eeg")
task_data_path <- here("data", "task_data")
output_path <- here("output")

## Read preprocessed data ####
# df <- readRDS(paste0(output_path,'/preprocessed_visual_ETdata_trial_pupildata_structure.rds'))
ET_df <- readRDS(paste0(output_path,'/ET_df_for_analysis.rds'))
sample_table <- readRDS(paste0(output_path,'/sample_table.rds'))

ET_df$stimulus <- as.factor(ET_df$stimulus)
ET_df$task_utility <- as.factor(ET_df$task_utility)
ET_df$stimulus_salience <- as.factor(ET_df$stimulus_salience)

## Sample description table ####
sample_description_table <- kable(sample_table, caption = "Sample description", digits = 4) %>%
  kable_classic(full_width = F, html_font = "Cambria") %>% kable_styling
sample_description_table

## Power Analysis ####


## MODEL 1: SEPR ####
lmm <- lmer(
  z_rpd ~ stimulus * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = ET_df)
anova(lmm)
r2_nakagawa(lmm)

## Post-hoc: stimulus
contrast(emmeans(lmm, ~ stimulus), "pairwise")
confint(contrast(emmeans(lmm, ~ stimulus), "pairwise"))
emmip(lmm, ~ stimulus, linearg = list(linetype = "blank"), CIs = T)

## Post-hoc: stimulus_salience
contrast(emmeans(lmm, ~ stimulus_salience), "pairwise")
confint(contrast(emmeans(lmm, ~ stimulus_salience), "pairwise"))
emmip(lmm, ~ stimulus_salience, linearg = list(linetype = "blank"), CIs = T)

## Post-hoc: task_utility
contrast(emmeans(lmm, ~ task_utility), "pairwise")
confint(contrast(emmeans(lmm, ~ task_utility), "pairwise"))
emmip(lmm, ~ task_utility, linearg = list(linetype = "blank"), CIs = T)

## Post-hoc: stimulus x group
contrast(emmeans(lmm, ~ stimulus|group), method = "pairwise")
confint(contrast(emmeans(lmm, ~ stimulus|group), method = "pairwise"))
emmip(lmm, ~ stimulus | group, linearg = list(linetype = "blank"), CIs = T)

## Post-hoc: stimulus x stimulus_salience
contrast(emmeans(lmm, ~ stimulus|stimulus_salience), method = "pairwise")
confint(contrast(emmeans(lmm, ~ stimulus|stimulus_salience), method = "revpairwise"))
emmip(lmm, ~ stimulus | stimulus_salience, linearg = list(linetype = "blank"), CIs = T)

## Post-hoc: stimulus x task_utility
contrast(emmeans(lmm, ~ stimulus|task_utility), method = "pairwise")
confint(contrast(emmeans(lmm, ~ stimulus|task_utility), method = "revpairwise"))
emmip(lmm, ~ stimulus | task_utility, linearg = list(linetype = "blank"), CIs = T)


## Model 2: BPS ####
lmm <- lmer(
  z_pd_low ~ stimulus * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = ET_df)
anova(lmm)
r2_nakagawa(lmm)

