# ===========================================================
# Script purpose: SEGA PROJECT - VISUAL ODDBALL - ANALYSIS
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
library(cowplot)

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

emm <- emmeans(lmm, ~ stimulus|stimulus_salience)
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

## Post-hoc: stimulus x group x task_utility
emm <- emmeans(lmm, ~ stimulus * task_utility * group)

interaction_contrast <- contrast(emm, interaction = list(
  stimulus = "pairwise", task_utility = "pairwise"), by = "group")
confint(interaction_contrast)

interaction_contrast <- contrast(emm, interaction = list(
  group = "pairwise", stimulus = "pairwise", task_utility = "pairwise"))
interaction_contrast
confint(interaction_contrast)

## Plot: stimulus x group x task utility (EER Stiftung Jan 2026)
emm_tu <- emmeans(
  lmm,
  ~ task_utility | group)
emm_df <- as.data.frame(emm_tu)

ggplot(emm_df, aes(x = task_utility, y = emmean)) +
  geom_point(size = 3) +
  geom_errorbar(
    aes(
      ymin = asymp.LCL,
      ymax = asymp.UCL),
    width = 0.15) +
  facet_wrap(~ group, nrow = 1) +
  labs(
    x = "Task Utility",
    y = "Estimated marginal mean",
    title = "Estimated Marginal Means by Task Utility and Group") +
  theme_minimal(base_size = 13)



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
emm <- emmeans(lmm, ~ stimulus * stimulus_salience * group)

interaction_contrast <- contrast(emm, interaction = list(
  stimulus = "pairwise", stimulus_salience = "pairwise"), by = "group")
confint(interaction_contrast)
interaction_contrast <- contrast(emm, interaction = list(
  group = "pairwise", stimulus = "pairwise", stimulus_salience = "pairwise"))
interaction_contrast

### Post-hoc: group x stimulus_salience x task_utility
emm <- emmeans(lmm, ~ task_utility * stimulus_salience * group)

interaction_contrast <- contrast(emm, interaction = list(
  task_utility = "pairwise", stimulus_salience = "pairwise"), by = "group")
confint(interaction_contrast)
interaction_contrast <- contrast(emm, interaction = list(
  group = "pairwise", task_utility = "pairwise", stimulus_salience = "pairwise"))
interaction_contrast

interaction_contrast <- contrast(emm, interaction = list(
  task_utility = "pairwise"), by = c("group", "stimulus_salience"))
interaction_contrast
emmip(lmm, task_utility ~ stimulus_salience | group, CIs = TRUE)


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

interaction_contrast <- contrast(emm, interaction = list(
  task_utility = "pairwise", stimulus_salience = "pairwise"), by = "group")
confint(interaction_contrast)
interaction_contrast <- contrast(emm, interaction = list(
  group = "pairwise", task_utility = "pairwise", stimulus_salience = "pairwise"))
interaction_contrast

interaction_contrast <- contrast(emm, interaction = list(
  task_utility = "pairwise"), by = c("group", "stimulus_salience"))
interaction_contrast
emmip(lmm, task_utility ~ stimulus_salience | group, CIs = TRUE)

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

## Model 20: SEPR on RT ####
lmm <- lmer(
  z_responses_rt ~ z_rpd * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_trial)
anova(lmm)
r2_nakagawa(lmm)

### Post-hoc: SEPR
summary(emtrends(lmm, ~ z_rpd, var = "z_rpd"), infer = T)

### Post-hoc: SEPR x stimulus_salience x task_utility
emm <- emtrends(lmm, ~ task_utility | stimulus_salience, var = "z_rpd")
summary(emm, infer = TRUE)
contrast(emm, "pairwise")
confint(contrast(emm, "pairwise"))
plot(emm)

emm <- emtrends(lmm, ~ stimulus_salience| task_utility, var = "z_rpd")
summary(emm, infer = TRUE)
contrast(emm, "pairwise")
confint(contrast(emm, "pairwise"))
plot(emm)
                     
## Model 21: BPS on RT #### 
lmm <- lmer(
  z_responses_rt ~ z_pd_low * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_trial)
anova(lmm)
r2_nakagawa(lmm)

### BPS x group x stimulus_salience
emm <- emtrends(lmm, ~ group | stimulus_salience, var = "z_pd_low")
summary(emm, infer = TRUE)
contrast(emm, "pairwise")
confint(contrast(emm, "pairwise"))
plot(emm)

## Model 22: P3 amplitude on RT ####
lmm <- lmer(
  z_responses_rt ~ z_P3_amplitude * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_trial)
anova(lmm)
r2_nakagawa(lmm)

### P3 amplitude
summary(emtrends(lmm, ~ z_P3_amplitude, var = "z_P3_amplitude"), infer = T)

### Post-hoc: P3 amplitude x group x stimulus_salience
emm <- emtrends(lmm, ~ group | stimulus_salience, var = "z_P3_amplitude")
summary(emm, infer = TRUE)
contrast(emm, "pairwise")
confint(contrast(emm, "pairwise"))
plot(emm)

### P3 amplitude x stimulus_salience x task_utility
emm <- emtrends(lmm, ~ task_utility | stimulus_salience, var = "z_P3_amplitude")
summary(emm, infer = TRUE)
contrast(emm, "pairwise")
confint(contrast(emm, "pairwise"))
plot(emm)



## Model 23: P3 latency on RT ####
lmm <- lmer(
  z_responses_rt ~ z_P3_latency * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_trial)
anova(lmm)
r2_nakagawa(lmm)

## P3 latency
summary(emtrends(lmm, ~ z_P3_latency, var = "z_P3_latency"), infer = T)



## Model 24: Manipulations on RT ####
lmm <- lmer(
  z_responses_rt ~ group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_trial)
anova(lmm)
r2_nakagawa(lmm)

### Post-hoc: stimulus_salience
emmeans(lmm, ~ stimulus_salience)
summary(contrast(emmeans(lmm, ~ stimulus_salience), method = "pairwise"), infer = TRUE)

### Post-hoc: task_utility
emmeans(lmm, ~ task_utility)
summary(contrast(emmeans(lmm, ~ task_utility), method = "pairwise"), infer = TRUE)

### group x stimulus_salience x task_utility
emm_1 <- emmeans(lmm, ~ group | stimulus_salience * task_utility)
contrast(emm_1, "pairwise")
plot(emm_1)





## Model 25: Association: BPS-SEPR ####
lmm <- lmer(
  z_rpd ~ z_pd_low * stimulus * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_trial)
anova(lmm)
r2_nakagawa(lmm)

### Post-hoc: BPS
summary(emtrends(lmm, ~ z_pd_low, var = "z_pd_low"), infer = T) # increasing BPS -> decreasing SEPR

## Post-hoc: BPS x group x task_utility
emt <- emtrends(lmm, ~ group|task_utility, var = "z_pd_low")
contrast(emt, method = "pairwise")

## Post-hoc: BPS x stimulus x group x stimulus_salience x task_utility
# emt <- emtrends(lmm, ~ group * task_utility|stimulus * stimulus_salience, var = "z_pd_low")
# emt
# pairs(emt)

## Model 26: Association: SEPR-P3 amplitude ####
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

## Post-hoc: SEPR x stimulus x stimulus_salience
emt <- emtrends(lmm, ~ stimulus_salience|stimulus, var = "z_rpd")
emt
pairs(emt)

## Model 27: Exploratory: BPS with 500 ms ####
lmm <- lmer(
  z_pd_low ~ stimulus * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_condition_500)
anova(lmm)
r2_nakagawa(lmm)

### Post-hoc: stimulus
emm <- emmeans(lmm, ~ stimulus)
summary(contrast(emmeans(lmm, ~ stimulus), method = "pairwise"), infer = TRUE)

## Model 28: Exploratory: BPS with 50 ms ####
lmm <- lmer(
  z_pd_low ~ stimulus * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_condition_50)
anova(lmm)
r2_nakagawa(lmm)

### Post-hoc: stimulus
emm <- emmeans(lmm, ~ stimulus)
summary(contrast(emmeans(lmm, ~ stimulus), method = "pairwise"), infer = TRUE)

## Model 29: Exploratory: BPS with trial_number ####
lmm <- lmer(
  z_pd_low ~ stimulus * group * stimulus_salience * task_utility * trial_number + (1|id) + age + gender,
  data = et_erp_trial)
anova(lmm)
r2_nakagawa(lmm)

### Post-hoc: trial_number
summary(emtrends(lmm, ~ trial_number, var = "trial_number"), infer = T)




## Model 30: Exploratory: BPS-SEPR model fit comparison ####
# lmer()-, but not poly()-function can handle NAs in the predictors, so
# et_erp_trial_for_model_fit excludes NAs for these exploratory model fit comparisons. 
et_erp_trial_for_model_fit <- na.omit(et_erp_trial[ , c(
  "z_rpd",
  "z_pd_low",
  "stimulus",
  "group",
  "stimulus_salience",
  "task_utility",
  "id",
  "age",
  "gender")])

# linear fit
lmm_linear_fit <- lmer(
  z_rpd ~ z_pd_low * stimulus * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_trial_for_model_fit, REML = FALSE)

# quadratic
lmm_quadratic_fit <- lmer(
  z_rpd ~ poly(z_pd_low, 2) * stimulus * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_trial_for_model_fit, REML = FALSE)

# cubic
lmm_cubic_fit <- lmer(
  z_rpd ~ poly(z_pd_low, 3) * stimulus * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_trial_for_model_fit, REML = FALSE)

table_model_compare <- anova(
  lmm_linear_fit, lmm_quadratic_fit, lmm_cubic_fit)

table_model_compare <- cbind(
  c("linear_fit", "quadratic_fit", "cubic_fit"),
  table_model_compare)

table_formatted_BPS_SEPR <- table_model_compare %>% 
  kbl(caption = "Model comparision of BPS-SEPR association",
      col.names = c("","number of parameters",'AIC','BIC','log likelihood','deviance','Chi-squared','df','p-value'),
      row.names = F) %>%
  kable_classic(full_width = F, html_font = "Cambria")

table_formatted_BPS_SEPR




## Model 31: Exploratory: Quadratic association between BPS and RT ####
# lmer()-, but not poly()-function can handle NAs in the predictors, so
# et_erp_trial_for_model_fit excludes NAs for these exploratory model fit comparisons.
et_erp_trial_for_model_fit <- na.omit(et_erp_trial[ , c(
  "z_pd_low",
  "stimulus",
  "group",
  "stimulus_salience",
  "task_utility",
  "id",
  "age",
  "gender",
  "z_responses_rt")])

lmm <- lmer(
  z_responses_rt ~ poly(z_pd_low, 2) * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_trial_for_model_fit, REML = FALSE)
anova(lmm)
r2_nakagawa(lmm)

## Model 32: Exploratory: Quadratic association between SEPR and RT
# lmer()-, but not poly()-function can handle NAs in the predictors, so
# et_erp_trial_for_model_fit excludes NAs for these exploratory model fit comparisons.
et_erp_trial_for_model_fit <- na.omit(et_erp_trial[ , c(
  "z_rpd",
  "stimulus",
  "group",
  "stimulus_salience",
  "task_utility",
  "id",
  "age",
  "gender",
  "z_responses_rt")])

lmm <- lmer(
  z_responses_rt ~ poly(z_rpd, 2) * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_trial_for_model_fit, REML = FALSE)
anova(lmm)
r2_nakagawa(lmm)

## Plot: Manipulation Effects by group ####
# Create condition factor with descriptive labels
# Function to create a facet violin plot for any variable
plot_variable_violin <- function(df, var, y_label) {
  # Average across stimulus
  df_avg <- df %>%
    group_by(id, group, stimulus_salience, task_utility) %>%
    summarise(!!var := mean(.data[[var]], na.rm = TRUE), .groups = "drop") %>%
    mutate(
      stimulus_salience = factor(stimulus_salience, levels = c("high", "low")),
      task_utility = factor(task_utility, levels = c("high", "low")),
      group = factor(group, levels = c("ASD", "CON", "MHC")))
  # Violin plot
  p <- ggplot(df_avg, aes(x = group, y = .data[[var]], fill = group)) +
    geom_violin(trim = FALSE, alpha = 0.7) +
    labs(x = " ", y = y_label) +
    facet_grid(task_utility ~ stimulus_salience,
               labeller = labeller(
                 stimulus_salience = c(high = "High", low = "Low"),
                 task_utility = c(high = "High", low = "Low")),
               switch = "y") +
    theme_classic(base_size = 14) +
    theme(
      strip.text = element_text(face = "bold"),
      legend.position = "none",
      panel.border = element_rect(color = "black", fill = NA, size = 1),
      panel.spacing = unit(1, "lines"))
  # Outer headers
  top_header <- ggdraw() + draw_label("Stimulus Salience", fontface = 'bold', size = 16)
  left_header <- ggdraw() + draw_label("Task Utility", fontface = 'bold', size = 16, angle = 90)
  
  final_plot <- plot_grid(
    NULL, top_header,
    left_header, p,
    ncol = 2, nrow = 2,
    rel_widths = c(0.1, 1),
    rel_heights = c(0.1, 1))
  return(final_plot)}

# Create violin plots for the three variables
plot_SEPR_v <- plot_variable_violin(et_erp_condition, "z_rpd", "SEPR [z]")
plot_P3_v <- plot_variable_violin(et_erp_condition, "z_P3_amplitude", "P3 Amplitude [z]")
plot_PD_v <- plot_variable_violin(et_erp_condition, "z_pd_low", "BPS [z]")

# Combine all three side by side
final_combined_violin <- plot_grid(plot_SEPR_v, plot_P3_v, plot_PD_v, ncol = 3, align = "hv")
final_combined_violin

# Non-visible space plot to increase space between 3 plots
spacer <- ggplot() + theme_void()

# Combine plots with BPS in the middle and P3 on the right
final_combined_violin <- plot_grid(
  plot_SEPR_v, spacer,
  plot_PD_v, spacer,
  plot_P3_v,
  ncol = 5,              # 5 columns: Plot, Spacer, Plot, Spacer, Plot
  rel_widths = c(1, 0.1, 1, 0.1, 1),
  align = "hv")

final_combined_violin


## Plot: Manipulation Effects by group (WITHOUT BPS in later draft version) ####
# Create condition factor with descriptive labels
# Function to create a facet violin plot for any variable
plot_variable_violin <- function(df, var, y_label) {
  # Average across stimulus
  df_avg <- df %>%
    group_by(id, group, stimulus_salience, task_utility) %>%
    summarise(!!var := mean(.data[[var]], na.rm = TRUE), .groups = "drop") %>%
    mutate(
      stimulus_salience = factor(stimulus_salience, levels = c("high", "low")),
      task_utility = factor(task_utility, levels = c("high", "low")),
      group = factor(group, levels = c("ASD", "CON", "MHC")))
  # Violin plot
  p <- ggplot(df_avg, aes(x = group, y = .data[[var]], fill = group)) +
    geom_violin(trim = FALSE, alpha = 0.7) +
    labs(x = " ", y = y_label) +
    facet_grid(task_utility ~ stimulus_salience,
               labeller = labeller(
                 stimulus_salience = c(high = "High", low = "Low"),
                 task_utility = c(high = "High", low = "Low")),
               switch = "y") +
    theme_classic(base_size = 14) +
    theme(
      strip.text = element_text(face = "bold"),
      legend.position = "none",
      panel.border = element_rect(color = "black", fill = NA, size = 1),
      panel.spacing = unit(1, "lines"))
  # Outer headers
  top_header <- ggdraw() + draw_label("Stimulus Salience", fontface = 'bold', size = 16)
  left_header <- ggdraw() + draw_label("Task Utility", fontface = 'bold', size = 16, angle = 90)
  
  final_plot <- plot_grid(
    NULL, top_header,
    left_header, p,
    ncol = 2, nrow = 2,
    rel_widths = c(0.1, 1),
    rel_heights = c(0.1, 1))
  return(final_plot)}

# Create violin plots for the three variables
plot_SEPR_v <- plot_variable_violin(et_erp_condition, "z_rpd", "SEPR [z]")
plot_P3_v <- plot_variable_violin(et_erp_condition, "z_P3_amplitude", "P3 Amplitude [z]")

# Combine all three side by side
final_combined_violin <- plot_grid(plot_SEPR_v, plot_P3_v, ncol = 2, align = "hv")
final_combined_violin

# Non-visible space plot to increase space between 3 plots
spacer <- ggplot() + theme_void()

# Combine plots with BPS in the middle and P3 on the right
final_combined_violin <- plot_grid(
  plot_SEPR_v,
  spacer,
  plot_P3_v,
  ncol = 3,              # 5 columns: Plot, Spacer, Plot
  rel_widths = c(1, 0.1, 1),
  align = "hv")

final_combined_violin

# Save plot as SVG
ggsave(
  filename = "output/final_combined_violin.svg",
  plot = final_combined_violin,
  width = 12,
  height = 6,
  units = "in"
)

# Save plot as TIFF (high resolution for publications)
ggsave(
  filename = "output/final_combined_violin.tiff",
  plot = final_combined_violin,
  width = 12,
  height = 6,
  units = "in",
  dpi = 300,
  compression = "lzw"
)

## Plot: Plot for reviewer (with mean line) ####
plot_variable_violin <- function(df, var, y_label) {
  # Average across stimulus
  df_avg <- df %>%
    group_by(id, group, stimulus_salience, task_utility) %>%
    summarise(!!var := mean(.data[[var]], na.rm = TRUE), .groups = "drop") %>%
    mutate(
      stimulus_salience = factor(stimulus_salience, levels = c("high", "low")),
      task_utility = factor(task_utility, levels = c("high", "low")),
      group = factor(group, levels = c("ASD", "CON", "MHC")))
  # Violin plot
  p <- ggplot(df_avg, aes(x = group, y = .data[[var]], fill = group)) +
    geom_violin(trim = FALSE, alpha = 0.7) +
    geom_hline(yintercept = 0, linetype = "dotted", color = "grey40", linewidth = 0.3) +
    stat_summary(
      fun.data = function(x){
        m <- mean(x, na.rm = TRUE)
        data.frame(y = m, ymin = m, ymax = m)},
      geom = "errorbar",
      width = 0.5,
      linewidth = 0.9,
      colour = "black"
    ) +
    labs(x = " ", y = y_label) +
    facet_grid(task_utility ~ stimulus_salience,
               labeller = labeller(
                 stimulus_salience = c(high = "High", low = "Low"),
                 task_utility = c(high = "High", low = "Low")),
               switch = "y") +
    theme_classic(base_size = 14) +
    theme(
      strip.text = element_text(face = "bold"),
      legend.position = "none",
      panel.border = element_rect(color = "black", fill = NA, size = 1),
      panel.spacing = unit(1, "lines"))
  # Outer headers
  top_header <- ggdraw() + draw_label("Stimulus Salience", fontface = 'bold', size = 16)
  left_header <- ggdraw() + draw_label("Task Utility", fontface = 'bold', size = 16, angle = 90)
  
  final_plot <- plot_grid(
    NULL, top_header,
    left_header, p,
    ncol = 2, nrow = 2,
    rel_widths = c(0.1, 1),
    rel_heights = c(0.1, 1))
  return(final_plot)}

# Create violin plots for the three variables
plot_SEPR_v <- plot_variable_violin(et_erp_condition, "z_rpd", "SEPR [z]")
plot_P3_v <- plot_variable_violin(et_erp_condition, "z_P3_amplitude", "P3 Amplitude [z]")

# Combine all three side by side
final_combined_violin <- plot_grid(plot_SEPR_v, plot_P3_v, ncol = 2, align = "hv")
final_combined_violin

# Non-visible space plot to increase space between 3 plots
spacer <- ggplot() + theme_void()

# Combine plots
final_combined_violin_with_mean <- plot_grid(
  plot_SEPR_v,
  spacer,
  plot_P3_v,
  ncol = 3,              # 5 columns: Plot, Spacer, Plot
  rel_widths = c(1, 0.1, 1),
  align = "hv")

final_combined_violin_with_mean

# Save plot as SVG
ggsave(
  filename = "output/final_combined_violin.svg",
  plot = final_combined_violin_with_mean,
  width = 12,
  height = 12,
  units = "in"
)

# Save plot as TIFF (high resolution for publications)
tiff("output/final_combined_violin.tiff", width = 12, height = 12,
     units = "in", res = 300)
print(final_combined_violin_with_mean)
dev.off()

## Plot: Plot for reviewer (bar chart for fig. 5) ####
# Function for mean and 95% confidence interval
mean_ci <- function(x) {
  x <- x[!is.na(x)]
  n <- length(x)
  m <- mean(x)
  se <- sd(x) / sqrt(n)
  ci <- qt(0.975, df = n - 1) * se
  
  data.frame(
    y = m,
    ymin = m - ci,
    ymax = m + ci
  )
}


plot_variable_bar <- function(df, var, y_label) {
  
  # Average across stimulus
  df_avg <- df %>%
    group_by(id, group, stimulus_salience, task_utility) %>%
    summarise(
      !!var := mean(.data[[var]], na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      stimulus_salience = factor(stimulus_salience, levels = c("high", "low")),
      task_utility = factor(task_utility, levels = c("high", "low")),
      group = factor(group, levels = c("ASD", "CON", "MHC"))
    )
  
  # Bar plot with 95% CI
  p <- ggplot(df_avg, aes(x = group, y = .data[[var]], fill = group)) +
    
    geom_bar(
      stat = "summary",
      fun = mean,
      width = 0.7,
      colour = "black"
    ) +
    
    stat_summary(
      fun.data = mean_ci,
      geom = "errorbar",
      width = 0.2,
      linewidth = 0.8,
      colour = "black"
    ) +
    
    labs(
      x = " ",
      y = y_label
    ) +
    
    facet_grid(
      task_utility ~ stimulus_salience,
      labeller = labeller(
        stimulus_salience = c(
          high = "High",
          low = "Low"
        ),
        task_utility = c(
          high = "High",
          low = "Low"
        )
      ),
      switch = "y"
    ) +
    
    theme_classic(base_size = 14) +
    theme(
      strip.text = element_text(face = "bold"),
      legend.position = "none",
      panel.border = element_rect(
        color = "black",
        fill = NA,
        linewidth = 1
      ),
      panel.spacing = unit(1, "lines")
    )
  
  
  # Outer headers
  top_header <- ggdraw() +
    draw_label(
      "Stimulus Salience",
      fontface = "bold",
      size = 16
    )
  
  left_header <- ggdraw() +
    draw_label(
      "Task Utility",
      fontface = "bold",
      size = 16,
      angle = 90
    )
  
  
  # Combine headers and plot
  final_plot <- plot_grid(
    NULL,
    top_header,
    left_header,
    p,
    ncol = 2,
    nrow = 2,
    rel_widths = c(0.1, 1),
    rel_heights = c(0.1, 1)
  )
  
  return(final_plot)
}


# Create bar plots
plot_SEPR_b <- plot_variable_bar(
  et_erp_condition,
  "z_rpd",
  "SEPR [z]"
)

plot_P3_b <- plot_variable_bar(
  et_erp_condition,
  "z_P3_amplitude",
  "P3 Amplitude [z]"
)


# Spacer between panels
spacer <- ggplot() +
  theme_void()


# Combine plots
final_combined_bar_with_ci <- plot_grid(
  plot_SEPR_b,
  spacer,
  plot_P3_b,
  ncol = 3,
  rel_widths = c(1, 0.1, 1),
  align = "hv"
)


# Display
final_combined_bar_with_ci

# Save plot as SVG
ggsave(
  filename = "output/final_combined_barplot.svg",
  plot = final_combined_bar_with_ci,
  width = 12,
  height = 6,
  units = "in"
)

# Save plot as TIFF (high resolution for publications)
tiff("output/final_combined_barplot.tiff", width = 12, height = 6,
     units = "in", res = 300)
print(final_combined_bar_with_ci)
dev.off()