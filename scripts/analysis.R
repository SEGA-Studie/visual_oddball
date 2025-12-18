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
# library(simr) # power analysis
library(ggplot2)
library(tidyr)

# Make sure global packages are visible inside renv
.libPaths(c("/opt/homebrew/lib/R/4.5/site-library", .libPaths()))
library(simr) # fortran toolchain issue on M2 mac

# Set working directory
setwd(here::here())

# Paths
if (Sys.info()["sysname"] == "Darwin") {
  pupil_path <- here("data", "pupillometry")
  eeg_path <- here("data", "eeg")
  task_data_path <- here("data", "task_data")
  output_path <- here("output")}

## Read preprocessed data ####
sample_table <- readRDS(paste0(output_path,'/sample_table.rds'))
et_erp_condition <- readRDS(paste0(output_path,'/et_erp_condition_for_analysis.rds'))
et_erp_trial <- readRDS(paste0(output_path,'/et_erp_trial.rds'))
et_erp_condition_500 <- readRDS(paste0(output_path,'/et_erp_condition_for_analysis_500.rds'))
et_erp_condition_50 <- readRDS(paste0(output_path,'/et_erp_condition_for_analysis_50.rds'))
mmn_difference_waves_condition <- readRDS(paste0(output_path,'/mmn_difference_waves_condition'))

## Sample description table ####
sample_description_table <- kable(sample_table, caption = "Sample description", digits = 4) %>%
  kable_classic(full_width = F, html_font = "Cambria") %>% kable_styling
sample_description_table

## Covariates Models ####
lmm <- lmer(
  z_rpd ~ stimulus * group * stimulus_salience * task_utility + (1|id) + age + gender + iq_verbal_estimate + iq_nonverbal_estimate,
  data = et_erp_condition)
anova(lmm)
r2_nakagawa(lmm)

lmm <- lmer(
  z_pd_low ~ stimulus * group * stimulus_salience * task_utility + (1|id) + age + gender + iq_verbal_estimate + iq_nonverbal_estimate,
  data = et_erp_condition)
anova(lmm)
r2_nakagawa(lmm)

emtrends(lmm, ~ age, var = "age")

lmm <- lmer(
  z_P3_amplitude ~ stimulus * group * stimulus_salience * task_utility + (1|id) + age + gender + iq_verbal_estimate + iq_nonverbal_estimate,
  data = et_erp_condition)
anova(lmm)
r2_nakagawa(lmm)

lmm <- lmer(
  z_P3_latency ~ stimulus * group * stimulus_salience * task_utility + (1|id) + age + gender + iq_verbal_estimate + iq_nonverbal_estimate,
  data = et_erp_condition)
anova(lmm)
r2_nakagawa(lmm)

lmm <- lmer(
  z_mmn_amplitude ~ stimulus * group * stimulus_salience * task_utility + (1|id) + age + gender + iq_verbal_estimate + iq_nonverbal_estimate,
  data = et_erp_condition)
anova(lmm)
r2_nakagawa(lmm)

emtrends(lmm, ~ age, var = "age")

lmm <- lmer(
  z_mmn_latency ~ stimulus * group * stimulus_salience * task_utility + (1|id) + age + gender + iq_verbal_estimate + iq_nonverbal_estimate,
  data = et_erp_condition)
anova(lmm)
r2_nakagawa(lmm)

## Power analysis ####

# average no of valid eeg trials per subject (instead of 600 trials)
avg_valid_trials <- et_erp_trial %>%
  group_by(id) %>%
  summarise(
    n_valid_trials = sum(!is.na(z_P3_amplitude)),
    .groups = "drop"
  ) %>%
  summarise(
    avg_valid_trials = mean(n_valid_trials))
avg_valid_trials # -> no of valid trials in eeg (conservative): 446

n_size <- 143      # number of subjects
k_size <- 446      # actual number of valid trials per subject

# Subjects and trial IDs
subj <- factor(1:n_size)
trial_id <- 1:k_size

# Conditions and groups
conditions <- c("stimulus_salience", "task_utility")
groups <- c("ASD", "MHC", "CON")

# Build full vectors for the data frame
subj_full <- rep(subj, each = k_size)                   # repeats each subject k_size times
trial_full <- rep(trial_id, times = n_size)             # repeats trial IDs for all subjects
condition_full <- rep(rep(conditions, length.out = k_size),
                      times = n_size)
group_vec <- rep(groups, length.out = n_size)           # assign each subject to a group
group_full <- rep(group_vec, each = k_size)

# Create data frame
covars <- data.frame(
  id = subj_full,
  trial = trial_full,
  condition = condition_full,
  group = group_full)

# Define model parameters
fixed <- c(0.1, 0.1, 0.1, 0.1, 0.1, 0.1)  # effect sizes
rand <- list(0.05)                         # random intercept
res_sd <- 1.2                              # residual SD

# Create model
model <- makeLmer(
  y ~ group*condition + (1|id), 
  fixef = fixed, 
  VarCorr = rand, 
  sigma = res_sd, 
  data = covars)
summary(model)

# Run power simulation
power_interaction <- powerSim(model, nsim = 1000, test = fcompare(y ~ group + condition))
print(power_interaction)

# Power curve
power_curve_interaction <- powerCurve(model, test = fcompare(y ~ group + condition), along = "id")
plot(power_curve_interaction)

# Condition Level ####

## Model 1: SEPR ####
lmm <- lmer(
  z_rpd ~ stimulus * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_condition)
anova(lmm)
r2_nakagawa(lmm)

### Post-hoc: stimulus
summary(contrast(emmeans(lmm, ~ stimulus), method = "pairwise"), infer = TRUE)

### Post-hoc: stimulus_salience
summary(contrast(emmeans(lmm, ~ stimulus_salience), method = "pairwise"), infer = TRUE)

### Post-hoc: task_utility
summary(contrast(emmeans(lmm, ~ task_utility), method = "pairwise"), infer = TRUE)

### Post-hoc: stimulus x group
emm <- emmeans(lmm, ~ group * stimulus)
contr <- contrast(emmeans(lmm, ~ stimulus | group), method = "pairwise")
confint(contr)
interaction_contrast <- contrast(emm, interaction = list(
  stimulus = "pairwise", group = "pairwise"))
summary(interaction_contrast, infer = TRUE)

### Post-hoc: stimulus x stimulus_salience
emm <- emmeans(lmm, ~ stimulus * stimulus_salience)
interaction_contrast <- contrast(emm, interaction = list(
  stimulus = "pairwise", group = "pairwise"))
summary(interaction_contrast, infer = TRUE)

emm <- emmeans(lmm, ~ stimulus|task_utility)
contr <- contrast(emm, method = "pairwise")
confint(contr)

### Post-hoc: stimulus x task_utility
emm <- emmeans(lmm, ~ stimulus * task_utility)
interaction_contrast <- contrast(emm, interaction = list(
  stimulus = "pairwise", group = "pairwise"))
summary(interaction_contrast, infer = TRUE)
emm <- emmeans(lmm, ~ stimulus|task_utility)
contr <- contrast(emm, method = "pairwise")
confint(contr)

## Model 2: BPS ####
lmm <- lmer(
  z_pd_low ~ stimulus * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_condition)
anova(lmm)
r2_nakagawa(lmm)

### Post-hoc: stimulus
emm <- emmeans(lmm, ~ stimulus)
summary(contrast(emmeans(lmm, ~ stimulus), method = "pairwise"), infer = TRUE)

### Post-hoc: stimulus_salience
summary(contrast(emmeans(lmm, ~ stimulus_salience), method = "pairwise"), infer = TRUE)
summary(contrast(emmeans(lmm, ~ stimulus_salience|stimulus), method = "pairwise"), infer = TRUE) # additional for BPS-perceptual argumentation

### Post-hoc: group x stimulus_salience
emm <- emmeans(lmm, ~ group * stimulus_salience)
interaction_contrast <- contrast(emm, interaction = list(
  stimulus_salience = "pairwise", group = "pairwise"))
summary(interaction_contrast, infer = TRUE)

emm <- emmeans(lmm, ~ group * stimulus_salience)
contr <- contrast(emmeans(lmm, ~ stimulus_salience | group), method = "pairwise")
confint(contr)

## Model 3: P3 amplitude ####
lmm <- lmer(
  z_P3_amplitude ~ stimulus * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_condition)
anova(lmm)
r2_nakagawa(lmm)

### Post-hoc: stimulus
summary(contrast(emmeans(lmm, ~ stimulus), method = "pairwise"), infer = TRUE)

### Post-hoc: group
summary(contrast(emmeans(lmm, ~ group), method = "pairwise"), infer = TRUE)
emmip(lmm, ~ group, linearg = list(linetype = "blank"), CIs = T)

### Post-hoc: stimulus_salience
summary(contrast(emmeans(lmm, ~ stimulus_salience), method = "pairwise"), infer = TRUE)

### Post-hoc: task_utility
summary(contrast(emmeans(lmm, ~ task_utility), method = "pairwise"), infer = TRUE)

### Post-hoc: stimulus x group
emm <- emmeans(lmm, ~ group * stimulus)
contr <- contrast(emmeans(lmm, ~ stimulus | group), method = "pairwise")
confint(contr)
interaction_contrast <- contrast(emm, interaction = list(
  stimulus = "pairwise", group = "pairwise"))
summary(interaction_contrast, infer = TRUE)

### Post-hoc: stimulus x stimulus_salience
emm <- emmeans(lmm, ~ stimulus * stimulus_salience)
stimulus_salience_diff <- contrast(emm, method = "pairwise", by = "stimulus")
summary(stimulus_salience_diff, infer = TRUE)
interaction_contrast <- contrast(emm, interaction = list(
  stimulus = "pairwise", group = "pairwise"))
summary(interaction_contrast, infer = TRUE)
emm <- emmeans(lmm, ~ stimulus|task_utility)
contr <- contrast(emm, method = "pairwise")
confint(contr)

### Post-hoc: stimulus x task_utility
emm <- emmeans(lmm, ~ stimulus * task_utility)
task_utility_diff <- contrast(emm, method = "pairwise", by = "stimulus")
summary(task_utility_diff, infer = TRUE)
interaction_contrast <- contrast(emm, interaction = list(
  stimulus = "pairwise", group = "pairwise"))
summary(interaction_contrast, infer = TRUE)
emm <- emmeans(lmm, ~ stimulus|task_utility)
contr <- contrast(emm, method = "pairwise")
confint(contr)

## Model 4: P3 latency ####
lmm <- lmer(
  z_P3_latency ~ stimulus * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_condition)
anova(lmm)
r2_nakagawa(lmm)

### Post-hoc: stimulus
summary(contrast(emmeans(lmm, ~ stimulus), method = "pairwise"), infer = TRUE)

### Post-hoc: task_utility
summary(contrast(emmeans(lmm, ~ task_utility), method = "pairwise"), infer = TRUE)

### Post-hoc: stimulus x stimulus_salience
emm <- emmeans(lmm, ~ stimulus * stimulus_salience)
interaction_contrast <- contrast(emm, interaction = list(
  stimulus = "pairwise", group = "pairwise"))
summary(interaction_contrast, infer = TRUE)

### Post-hoc: group x task_utility
emm_plot <- emmeans(lmm, ~ task_utility | group)
plot(emm_plot)
emm <- emmeans(lmm, ~ group * task_utility)
task_utility_diff <- contrast(emm, method = "pairwise", by = "group")
summary(task_utility_diff, infer = TRUE)

## Model 5: MMN amplitude ####
lmm <- lmer(
  z_mmn_amplitude ~ stimulus * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_condition)
anova(lmm)
r2_nakagawa(lmm)

### Post-hoc: stimulus
summary(contrast(emmeans(lmm, ~ stimulus), method = "pairwise"), infer = TRUE)

## Model 6: MMN latency ####
lmm <- lmer(
  z_mmn_latency ~ stimulus * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_condition)
anova(lmm)
r2_nakagawa(lmm)

### Post-hoc: stimulus_salience
summary(contrast(emmeans(lmm, ~ stimulus_salience), method = "pairwise"), infer = TRUE)

### Post-hoc: stimulus_salience x task_utility
emm <- emmeans(lmm, ~ stimulus_salience * task_utility)
plot(emm)
stimulus_salience_diff <- contrast(emm, method = "pairwise", by = "task_utility")
summary(stimulus_salience_diff, infer = TRUE)
interaction_contrast <- contrast(emm, interaction = list(
  task_utility = "pairwise", stimulus_salience = "pairwise"))
summary(interaction_contrast, infer = TRUE)




## Model 7: MMN difference wave amplitude ####
lmm <- lmer(
  z_mmn_amplitude ~ group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = mmn_difference_waves_condition)
anova(lmm)
r2_nakagawa(lmm)

### Post-hoc: stimulus_salience
summary(contrast(emmeans(lmm, ~ stimulus_salience), method = "pairwise"), infer = TRUE)
emm <- emmeans(lmm, ~ stimulus_salience)
plot(emm)

### Post-hoc: stimulus_salience x task_utility
emm_1 <- emmeans(lmm, ~ stimulus_salience | task_utility)
contrast(emm_1, "pairwise")
plot(emm_1) # stimulus salience for high/low task utility
emm_2 <- emmeans(lmm, ~ task_utility | stimulus_salience)
contrast(emm_2, "pairwise")
plot(emm_2) # task utility for high/low stimulus salience



## Model 8: MMN difference wave latency ####
lmm <- lmer(
  z_mmn_latency ~ group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = mmn_difference_waves_condition)
anova(lmm)
r2_nakagawa(lmm)

## Model 9: SEPR on RT ####
lmm <- lmer(
  z_responses_rt ~ z_rpd * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_condition)
anova(lmm)
r2_nakagawa(lmm)

### Post-hoc: SEPR
summary(emtrends(lmm, ~ z_rpd, var = "z_rpd"), infer = T)

## Model 10: BPS on RT ####
lmm <- lmer(
  z_responses_rt ~ z_pd_low * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_condition)
anova(lmm)
r2_nakagawa(lmm)

## Model 11: P3 amplitude on RT  ####
lmm <- lmer(
  z_responses_rt ~ z_P3_amplitude * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_condition)
anova(lmm)
r2_nakagawa(lmm)

### Post-hoc: P3 amplitude x group x stimulus_salience
emt <- emtrends(lmm, ~ group * stimulus_salience, var = "z_P3_amplitude")
contrast(emt, method = "pairwise") # contrast of all factor levels
confint(contrast(emt))
pairs(emt, by = "stimulus_salience") # group comparison
pairs(emt, by = "group") # salience comparison

## Model 12: P3 latency on RT ####
lmm <- lmer(
  z_responses_rt ~ z_P3_latency * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_condition)
anova(lmm)
r2_nakagawa(lmm)

### Post-hoc: P3 latency x group x task_utility
emt <- emtrends(lmm, ~ group * task_utility, var = "z_P3_latency")
emt
contrast_groups <- pairs(emt, by = "task_utility")
confint(contrast_groups)

## Model 13: MMN amplitude on RT ####
lmm <- lmer(
  z_responses_rt ~ z_mmn_amplitude * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_condition)
anova(lmm)
r2_nakagawa(lmm)

### Post-hoc: MMN amplitude x group x stimulus_salience
emt <- emtrends(lmm, ~ group * stimulus_salience, var = "z_mmn_amplitude")
contrast(emt, method = "pairwise") # contrast of all factor levels
confint(contrast(emt))
pairs(emt, by = "stimulus_salience") # group comparison
pairs(emt, by = "group") # salience comparison

## Model 14: MMN latency on RT ####
lmm <- lmer(
  z_responses_rt ~ z_mmn_latency * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_condition)
anova(lmm)
r2_nakagawa(lmm)




lmm <- lmer(
  z_responses_rt ~ z_mmn_latency * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_condition)
anova(lmm)
r2_nakagawa(lmm)


## Model 15: Manipulations on RT ####
lmm <- lmer(
  z_responses_rt ~ group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_condition)
anova(lmm)
r2_nakagawa(lmm)

### Post-hoc: stimulus_salience
emmeans(lmm, ~ stimulus_salience)
summary(contrast(emmeans(lmm, ~ stimulus_salience), method = "pairwise"), infer = TRUE)

### Post-hoc: task_utility
emmeans(lmm, ~ task_utility)
summary(contrast(emmeans(lmm, ~ task_utility), method = "pairwise"), infer = TRUE)








# Trial Level ####


## Model 16: SEPR ####
lmm <- lmer(
  z_rpd ~ stimulus * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_trial)
anova(lmm)
r2_nakagawa(lmm)

## Post-hoc: stimulus
summary(contrast(emmeans(lmm, ~ stimulus), method = "pairwise"), infer = TRUE)

## Post-hoc: group
emmeans(lmm, ~ group)
summary(contrast(emmeans(lmm, ~ group), method = "pairwise"), infer = TRUE)

## Post-hoc: stimulus_salience
emmeans(lmm, ~ stimulus_salience)
summary(contrast(emmeans(lmm, ~ stimulus_salience), method = "pairwise"), infer = TRUE)

## Post-hoc: task_utility
emmeans(lmm, ~ task_utility)
summary(contrast(emmeans(lmm, ~ task_utility), method = "pairwise"), infer = TRUE)

## Post-hoc: stimulus x group
emm <- emmeans(lmm, ~ group * stimulus)
contr <- contrast(emmeans(lmm, ~ stimulus | group), method = "pairwise")
confint(contr)
interaction_contrast <- contrast(emm, interaction = list(
  stimulus = "pairwise", group = "pairwise"))
summary(interaction_contrast, infer = TRUE)

## Post-hoc: stimulus x stimulus_salience
emm <- emmeans(lmm, ~ stimulus * stimulus_salience)
interaction_contrast <- contrast(emm, interaction = list(
  stimulus = "pairwise", group = "pairwise"))
summary(interaction_contrast, infer = TRUE)
emm <- emmeans(lmm, ~ stimulus|stimulus_salience)
contr <- contrast(emm, method = "pairwise")
confint(contr)

## Post-hoc: group x stimulus_salience
emm <- emmeans(lmm, ~ group * stimulus_salience)
contr <- contrast(emmeans(lmm, ~ stimulus_salience | group), method = "pairwise")
confint(contr)
interaction_contrast <- contrast(emm, interaction = list(
  stimulus_salience = "pairwise", group = "pairwise"))
summary(interaction_contrast, infer = TRUE)

## Post-hoc: stimulus x task_utility
emm <- emmeans(lmm, ~ stimulus * task_utility)
interaction_contrast <- contrast(emm, interaction = list(
  stimulus = "pairwise", group = "pairwise"))
summary(interaction_contrast, infer = TRUE)
emm <- emmeans(lmm, ~ stimulus|task_utility)
contr <- contrast(emm, method = "pairwise")
confint(contr)

## Post-hoc: group x task_utility
emm <- emmeans(lmm, ~ group * task_utility)
contr <- contrast(emmeans(lmm, ~ task_utility | group), method = "pairwise")
confint(contr)
interaction_contrast <- contrast(emm, interaction = list(
  task_utility = "pairwise", group = "pairwise"))
summary(interaction_contrast, infer = TRUE)

## Post-hoc: stimulus x group x stimulus_salience
emm <- emmeans(lmm, ~ stimulus * stimulus_salience * group)

interaction_contrast <- contrast(emm, interaction = list(
  stimulus = "pairwise", stimulus_salience = "pairwise"), by = "group")
confint(interaction_contrast)

interaction_contrast <- contrast(emm, interaction = list(
  group = "pairwise", stimulus = "pairwise", stimulus_salience = "pairwise"))
interaction_contrast
confint(interaction_contrast)

## Post-hoc: stimulus x group x task_utility
emm <- emmeans(lmm, ~ stimulus * task_utility * group)

interaction_contrast <- contrast(emm, interaction = list(
  stimulus = "pairwise", task_utility = "pairwise"), by = "group")
confint(interaction_contrast)

interaction_contrast <- contrast(emm, interaction = list(
  group = "pairwise", stimulus = "pairwise", task_utility = "pairwise"))
interaction_contrast
confint(interaction_contrast)

## Model 17: BPS ####
lmm <- lmer(
  z_pd_low ~ stimulus * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_trial)
anova(lmm)
r2_nakagawa(lmm)

### Post-hoc: stimulus
emmeans(lmm, ~ stimulus)
summary(contrast(emmeans(lmm, ~ stimulus), method = "pairwise"), infer = TRUE)

### Post-hoc: stimulus_salience
emmeans(lmm, ~ stimulus_salience)
summary(contrast(emmeans(lmm, ~ stimulus_salience), method = "pairwise"), infer = TRUE)
summary(contrast(emmeans(lmm, ~ stimulus_salience|stimulus), method = "pairwise"), infer = TRUE) # additional for BPS-perceptual argumentation

### Post-hoc: task_utility
emmeans(lmm, ~ task_utility)
summary(contrast(emmeans(lmm, ~ task_utility), method = "pairwise"), infer = TRUE)

### Post-hoc: stimulus x stimulus_salience
emm <- emmeans(lmm, ~ stimulus * stimulus_salience)
contr <- contrast(emm, method = "revpairwise", by = "stimulus_salience")
confint(contr) # rev because stimulus effect on BPS is higher for standards -> nicer report
interaction_contrast <- contrast(emm, interaction = list(
  stimulus = "revpairwise", group = "revpairwise"))
summary(interaction_contrast, infer = TRUE)

### Post-hoc: group x stimulus_salience
emm <- emmeans(lmm, ~ group * stimulus_salience)
contr <- contrast(emmeans(lmm, ~ stimulus_salience | group), method = "pairwise")
confint(contr)

interaction_contrast <- contrast(emm, interaction = list(
  stimulus_salience = "pairwise", group = "pairwise"))
summary(interaction_contrast, infer = TRUE)

### Post-hoc: group x task_utility
contr <- contrast(emmeans(lmm, ~ task_utility | group), method = "pairwise")
confint(contr)
interaction_contrast <- contrast(emm, interaction = list(
  task_utility = "pairwise", group = "pairwise"))
summary(interaction_contrast, infer = TRUE)

### Post-hoc: stimulus_salience x task_utility
emm <- emmeans(lmm, ~ stimulus_salience * task_utility)
emm_1 <- emmeans(lmm, ~ stimulus_salience | task_utility)
plot(emm_1) # stimulus salience for high/low task utility
emm_2 <- emmeans(lmm, ~ task_utility | stimulus_salience)
plot(emm_2) # task utility for high/low stimulus salience

contr_1 <- contrast(emmeans(lmm, ~ stimulus_salience | task_utility), method = "pairwise")
confint(contr_1)
contr_2 <- contrast(emmeans(lmm, ~ task_utility | stimulus_salience), method = "revpairwise")
confint(contr_2)

### Post-hoc: stimulus x group x stimulus_salience
emm <- emmeans(lmm, ~ stimulus | group * stimulus_salience)
contr <- contrast(emm, list("standard - oddball" = c(-1, 1))) # to get positive values
confint(contr)

### Post-hoc: group x stimulus_salience x task_utility
emm <- emmeans(lmm, ~ task_utility | stimulus_salience * group)
emm
contr <- contrast(emmeans(lmm, ~ task_utility | stimulus_salience * group), method = "pairwise")
contr
confint(contr)
plot(emm)

interaction_contrast <- contrast(emm, interaction = list(
  task_utility = "pairwise", group = "pairwise"), by = "stimulus_salience")
summary(interaction_contrast, infer = TRUE) # group comparisons not sig.

## Model 18: P3 amplitude ####
lmm <- lmer(
  z_P3_amplitude ~ stimulus * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_trial)
anova(lmm)
r2_nakagawa(lmm)

### Post-hoc: stimulus
summary(contrast(emmeans(lmm, ~ stimulus), method = "pairwise"), infer = TRUE)

### Post-hoc: group
summary(contrast(emmeans(lmm, ~ group), method = "pairwise"), infer = TRUE)
emmip(lmm, ~ group, linearg = list(linetype = "blank"), CIs = T)

### Post-hoc: stimulus_salience
summary(contrast(emmeans(lmm, ~ stimulus_salience), method = "pairwise"), infer = TRUE)

### Post-hoc: task_utility
summary(contrast(emmeans(lmm, ~ task_utility), method = "pairwise"), infer = TRUE)

### Post-hoc: stimulus x group
emm <- emmeans(lmm, ~ group * stimulus)
contr <- contrast(emmeans(lmm, ~ stimulus | group), method = "pairwise")
confint(contr)
interaction_contrast <- contrast(emm, interaction = list(
  stimulus = "pairwise", group = "pairwise"))
summary(interaction_contrast, infer = TRUE)

### Post-hoc: stimulus x stimulus_salience
emm <- emmeans(lmm, ~ stimulus * stimulus_salience)
stimulus_diff <- contrast(emm, method = "pairwise", by = "stimulus_salience")
summary(stimulus_diff, infer = TRUE)
interaction_contrast <- contrast(emm, interaction = list(
  stimulus = "pairwise", group = "pairwise"))
summary(interaction_contrast, infer = TRUE)

### Post-hoc: stimulus x task_utility
emm <- emmeans(lmm, ~ stimulus * task_utility)
stimulus_diff <- contrast(emm, method = "pairwise", by = "task_utility")
summary(stimulus_diff, infer = TRUE)
interaction_contrast <- contrast(emm, interaction = list(
  stimulus = "pairwise", group = "pairwise"))
summary(interaction_contrast, infer = TRUE)

### Post-hoc: stimulus x group x task_utility
emm <- emmeans(lmm, ~ stimulus * task_utility * group)

interaction_contrast <- contrast(emm, interaction = list(
  stimulus = "pairwise", task_utility = "pairwise"), by = "group")
confint(interaction_contrast)

interaction_contrast <- contrast(emm, interaction = list(
  group = "pairwise", stimulus = "pairwise", task_utility = "pairwise"))
interaction_contrast
confint(interaction_contrast)

### Post-hoc: group x stimulus_salience x task_utility
emm <- emmeans(lmm, ~ task_utility * stimulus_salience * group)
emm
contr <- contrast(emmeans(lmm, ~ group| stimulus_salience * task_utility), method = "pairwise")
contr

### Post-hoc: stimulus x group x stimulus_salience x task_utility
## -> we refrain from interpreting higher (4>=) interactions
# emm <- emmeans(lmm, ~ group | stimulus | stimulus_salience | task_utility)
# interaction_contrast <- contrast(emm, interaction = list(
#   task_utility = "pairwise", stimulus = "pairwise", group = "pairwise"), by = "stimulus_salience")
# interaction_contrast
# 
# interaction_contrast <- contrast(emm, interaction = list(
#   task_utility = "pairwise", stimulus = "pairwise"), by = c("stimulus_salience", "group"))
# interaction_contrast
# confint(interaction_contrast) # We refrain from interpreting 4 or more way interactions.

## Model 19: P3 latency ####
lmm <- lmer(
  z_P3_latency ~ stimulus * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_trial)
anova(lmm)
r2_nakagawa(lmm)

### Post-hoc: stimulus
summary(contrast(emmeans(lmm, ~ stimulus), method = "pairwise"), infer = TRUE)

### Post-hoc: stimulus_salience
summary(contrast(emmeans(lmm, ~ stimulus_salience), method = "pairwise"), infer = TRUE)

### Post-hoc: task_utility
summary(contrast(emmeans(lmm, ~ task_utility), method = "pairwise"), infer = TRUE)

### Post-hoc: stimulus x group
emm <- emmeans(lmm, ~ group * stimulus)
contr <- contrast(emmeans(lmm, ~ stimulus | group), method = "pairwise")
confint(contr)
interaction_contrast <- contrast(emm, interaction = list(
  stimulus = "pairwise", group = "pairwise"))
summary(interaction_contrast, infer = TRUE)

### Post-hoc: stimulus x task_utility
emm <- emmeans(lmm, ~ stimulus * task_utility)
stimulus_diff <- contrast(emm, method = "pairwise", by = "task_utility")
summary(stimulus_diff, infer = TRUE)
interaction_contrast <- contrast(emm, interaction = list(
  stimulus = "pairwise", group = "pairwise"))
summary(interaction_contrast, infer = TRUE)

### Post-hoc: stimulus x stimulus_salience x task_utility
emm <- emmeans(lmm, ~ stimulus | stimulus_salience | task_utility)

interaction_contrast_by_salience <- contrast(emm, interaction = list(
  task_utility = "pairwise", stimulus = "pairwise"), by = "stimulus_salience")
interaction_contrast_by_salience

interaction_contrast_by_utility <- contrast(emm, interaction = list(
  stimulus_salience = "pairwise", stimulus = "pairwise"), by = "task_utility")
interaction_contrast_by_utility

## Model 20: Association: BPS-SEPR ####
lmm <- lmer(
  z_rpd ~ z_pd_low * stimulus * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_trial)
anova(lmm)
r2_nakagawa(lmm)

### Post-hoc: BPS
summary(emtrends(lmm, ~ z_pd_low, var = "z_pd_low"), infer = T) # increasing BPS -> decreasing SEPR

## Post-hoc: BPS x group x stimulus
emt <- emtrends(lmm, ~ group|stimulus, var = "z_pd_low")
emt
pairs(emt)

## Post-hoc: BPS x stimulus x group x stimulus_salience x task_utility
emt <- emtrends(lmm, ~ group * task_utility|stimulus * stimulus_salience, var = "z_pd_low")
emt
pairs(emt)

## Model 21: Association: SEPR-P3 amplitude ####
lmm <- lmer(
  z_P3_amplitude ~ z_rpd * stimulus * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_trial)
anova(lmm)
r2_nakagawa(lmm)

## Post-hoc: SEPR
summary(emtrends(lmm, ~ z_rpd, var = "z_rpd"), infer = T) # increasing SEPR -> decreasing P3 amplitude

## Post-hoc: SEPR x group x stimulus_salience
emt <- emtrends(lmm, ~ group|stimulus_salience, var = "z_rpd")
emt
pairs(emt)

## Model 22: Exploratory: BPS with 500 ms ####
lmm <- lmer(
  z_pd_low ~ stimulus * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_condition_500)
anova(lmm)
r2_nakagawa(lmm)

### Post-hoc: stimulus
emm <- emmeans(lmm, ~ stimulus)
summary(contrast(emmeans(lmm, ~ stimulus), method = "pairwise"), infer = TRUE)

## Model 23: Exploratory: BPS with 50 ms ####
lmm <- lmer(
  z_pd_low ~ stimulus * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_condition_50)
anova(lmm)
r2_nakagawa(lmm)

### Post-hoc: stimulus
emm <- emmeans(lmm, ~ stimulus)
summary(contrast(emmeans(lmm, ~ stimulus), method = "pairwise"), infer = TRUE)

## Model 24: Exploratory: BPS with trial_number ####
lmm <- lmer(
  z_pd_low ~ stimulus * group * stimulus_salience * task_utility * trial_number + (1|id) + age + gender,
  data = et_erp_trial)
anova(lmm)
r2_nakagawa(lmm)

### Post-hoc: trial_number
summary(emtrends(lmm, ~ trial_number, var = "trial_number"), infer = T)



## Plot: Manipulation Effects by group ####
# Create condition factor with descriptive labels
et_long <- et_erp_condition %>%
  mutate(
    condition = interaction(stimulus_salience, task_utility, sep = "_")
  ) %>%
  mutate(
    condition = factor(
      condition,
      levels = c("low_low", "low_high", "high_low", "high_high"),
      labels = c(
        "Low Salience / Low Utility",
        "Low Salience / High Utility",
        "High Salience / Low Utility",
        "High Salience / High Utility"
      )
    )
  ) %>%
  # Gather all three measures into long format
  pivot_longer(
    cols = c(z_rpd, z_P3_amplitude, z_pd_low),
    names_to = "measure",
    values_to = "value"
  ) %>%
  # Average per subject × group × condition × measure
  group_by(id, group, condition, measure) %>%
  summarise(value = mean(value, na.rm = TRUE), .groups = "drop") %>%
  # Make measure factor for ordering/labels
  mutate(measure = factor(measure, 
                          levels = c("z_rpd", "z_P3_amplitude", "z_pd_low"),
                          labels = c("z_rPD", "z P3 Amplitude", "z PD Low")))



ggplot(et_long, aes(x = group, y = value, fill = group)) +
  geom_boxplot(width = 0.6, outlier.shape = NA) +
  geom_jitter(aes(color = group), width = 0.15, alpha = 0.5, size = 1.5) +
  facet_grid(measure ~ condition, scales = "fixed") +  # 3 rows × 4 columns
  labs(x = "Group", y = "Value", fill = "Group") +
  theme_minimal(base_size = 13) +
  theme(
    panel.spacing = unit(1.5, "cm"),
    panel.border = element_rect(color = "black", fill = NA, size = 0.8),
    strip.background = element_rect(fill = "lightgray", color = "black", size = 0.8),
    strip.text = element_text(face = "bold", hjust = 0, vjust = 0.5)
  ) +
  guides(color = "none")




## NEW 2025-12-17


et_long <- et_erp_condition %>%
  mutate(
    condition = interaction(stimulus_salience, task_utility, sep = "_")
  ) %>%
  mutate(
    condition = factor(
      condition,
      levels = c("low_low", "low_high", "high_low", "high_high"),
      labels = c(
        "low salience / low utility",
        "low salience / high utility",
        "high salience / low utility",
        "high salience / high utility"
      )
    )
  ) %>%
  pivot_longer(
    cols = c(z_rpd, z_P3_amplitude, z_pd_low),
    names_to = "measure",
    values_to = "value"
  ) %>%
  group_by(id, group, condition, measure) %>%
  summarise(value = mean(value, na.rm = TRUE), .groups = "drop") %>%
  mutate(
    measure = factor(
      measure,
      levels = c("z_rpd", "z_P3_amplitude", "z_pd_low"),
      labels = c("SEPR [z]", "P3 amplitude [z]", "BPS [z]")
    )
  )

ggplot(et_long, aes(x = group, y = value, fill = group)) +
  geom_boxplot(width = 0.6, outlier.shape = NA) +
  geom_jitter(
    aes(color = group),
    width = 0.15,
    alpha = 0.5,
    size = 1.5
  ) +
  facet_grid(
    measure ~ condition,
    scales = "free_y",
    switch = "y"
  ) +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme_minimal(base_size = 13) +
  theme(
    panel.spacing = unit(1.5, "cm"),
    panel.border = element_rect(color = "black", fill = NA, size = 0.8),
    panel.grid.major = element_line(color = "grey80", linewidth = 0.5),
    panel.grid.minor = element_line(color = "grey90", linewidth = 0.3),
    strip.background = element_rect(fill = "lightgray", color = "black", size = 0.8),
    strip.text = element_text(face = "bold", hjust = 0.5, vjust = 0.5),
    strip.placement = "outside",
    axis.text.y = element_text(),
    legend.position = "none"
  ) +
  guides(color = "none")

### Last
library(ggplot2)
library(dplyr)
library(cowplot)

# Function to create a facet violin plot for any variable
plot_variable_violin <- function(df, var, y_label) {
  
  # Average across stimulus
  df_avg <- df %>%
    group_by(id, group, stimulus_salience, task_utility) %>%
    summarise(!!var := mean(.data[[var]], na.rm = TRUE), .groups = "drop") %>%
    mutate(
      stimulus_salience = factor(stimulus_salience, levels = c("high", "low")),
      task_utility = factor(task_utility, levels = c("high", "low")),
      group = factor(group, levels = c("ASD", "CON", "MHC"))
    )
  
  # Violin plot
  p <- ggplot(df_avg, aes(x = group, y = .data[[var]], fill = group)) +
    geom_violin(trim = FALSE, alpha = 0.7) +
    labs(x = " ", y = y_label) +
    facet_grid(task_utility ~ stimulus_salience,
               labeller = labeller(
                 stimulus_salience = c(high = "High", low = "Low"),
                 task_utility = c(high = "High", low = "Low")
               ),
               switch = "y") +
    theme_classic(base_size = 14) +
    theme(
      strip.text = element_text(face = "bold"),
      legend.position = "none",
      panel.border = element_rect(color = "black", fill = NA, size = 1),
      panel.spacing = unit(1, "lines")
    )
  
  # Outer headers
  top_header <- ggdraw() + draw_label("Stimulus Salience", fontface = 'bold', size = 16)
  left_header <- ggdraw() + draw_label("Task Utility", fontface = 'bold', size = 16, angle = 90)
  
  final_plot <- plot_grid(
    NULL, top_header,
    left_header, p,
    ncol = 2, nrow = 2,
    rel_widths = c(0.1, 1),
    rel_heights = c(0.1, 1)
  )
  
  return(final_plot)
}

# Create violin plots for the three variables
plot_SEPR_v <- plot_variable_violin(et_erp_condition, "z_rpd", "SEPR [z]")
plot_P3_v <- plot_variable_violin(et_erp_condition, "z_P3_amplitude", "P3 Amplitude [z]")
plot_PD_v <- plot_variable_violin(et_erp_condition, "z_pd_low", "BPS [z]")

# Combine all three side by side
final_combined_violin <- plot_grid(plot_SEPR_v, plot_P3_v, plot_PD_v, ncol = 3, align = "hv")
final_combined_violin

library(ggplot2)
library(cowplot)

# Unsichtbarer Spacer-Plot
spacer <- ggplot() + theme_void()

# Combine plots with BPS in the middle and P3 on the right
final_combined_violin <- plot_grid(
  plot_SEPR_v, spacer,
  plot_PD_v, spacer,
  plot_P3_v,
  ncol = 5,              # 5 columns: Plot, Spacer, Plot, Spacer, Plot
  rel_widths = c(1, 0.1, 1, 0.1, 1),  # equal spacing
  align = "hv"
)

final_combined_violin