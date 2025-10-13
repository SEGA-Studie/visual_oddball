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
if (Sys.info()["sysname"] == "Darwin") {
  pupil_path <- here("data", "pupillometry")
  eeg_path <- here("data", "eeg")
  task_data_path <- here("data", "task_data")
  output_path <- here("output")}

## Read preprocessed data ####
sample_table <- readRDS(paste0(output_path,'/sample_table.rds'))
et_erp_condition <- readRDS(paste0(output_path,'/et_erp_condition_for_analysis.rds'))
et_erp_trial <- readRDS(paste0(output_path,'/preprocessed_df_trial.rds'))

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

## Post-hoc: age
emtrends(lmm, ~ age, var = "age")

lmm <- lmer(
  z_mmn_amplitude ~ stimulus * group * stimulus_salience * task_utility + (1|id) + age + gender + iq_verbal_estimate + iq_nonverbal_estimate,
  data = et_erp_condition)
anova(lmm)
r2_nakagawa(lmm)

## Post-hoc: age
emtrends(lmm, ~ age, var = "age")

lmm <- lmer(
  z_mmn_latency ~ stimulus * group * stimulus_salience * task_utility + (1|id) + age + gender + iq_verbal_estimate + iq_nonverbal_estimate,
  data = et_erp_condition)
anova(lmm)
r2_nakagawa(lmm)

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

## Model 1: SEPR ####
lmm <- lmer(
  z_rpd ~ stimulus * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_condition)
anova(lmm)
r2_nakagawa(lmm)

## Post-hoc: stimulus
summary(contrast(emmeans(lmm, ~ stimulus), method = "pairwise"), infer = TRUE)

## Post-hoc: stimulus_salience
summary(contrast(emmeans(lmm, ~ stimulus_salience), method = "pairwise"), infer = TRUE)
emm <- emmeans(lmm, ~ stimulus_salience)
contr <- contrast(emmeans(lmm, ~ stimulus_salience), method = "pairwise")
confint(contr)

## Post-hoc: task_utility
summary(contrast(emmeans(lmm, ~ task_utility), method = "pairwise"), infer = TRUE)
emm <- emmeans(lmm, ~ task_utility)
contr <- contrast(emmeans(lmm, ~ task_utility), method = "pairwise")
confint(contr)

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
summary(contrast(emmeans(lmm, ~ stimulus_salience|stimulus), metho = "pairwise", infer = TRUE))

## Post-hoc: stimulus x task_utility
emm <- emmeans(lmm, ~ stimulus * task_utility)
interaction_contrast <- contrast(emm, interaction = list(
  stimulus = "pairwise", group = "pairwise"))
summary(interaction_contrast, infer = TRUE)

## Model 2: BPS ####
lmm <- lmer(
  z_pd_low ~ stimulus * group * stimulus_salience * task_utility + (1|id) + age +  gender,
  data = et_erp_condition)
anova(lmm)
r2_nakagawa(lmm)

## Post-hoc: stimulus
emm <- emmeans(lmm, ~ stimulus)
summary(contrast(emmeans(lmm, ~ stimulus), method = "pairwise"), infer = TRUE)

## Post-hoc: stimulus_salience
summary(contrast(emmeans(lmm, ~ stimulus_salience), method = "pairwise"), infer = TRUE)
summary(contrast(emmeans(lmm, ~ stimulus_salience|stimulus), method = "pairwise"), infer = TRUE) # additional for BPS-perceptual argumentation

## Post-hoc: group x stimulus_salience
emm <- emmeans(lmm, ~ group * stimulus_salience)
interaction_contrast <- contrast(emm, interaction = list(
  stimulus_salience = "pairwise", group = "pairwise"))
summary(interaction_contrast, infer = TRUE)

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

### Post-hoc: stimulus x task_utility
emm <- emmeans(lmm, ~ stimulus * task_utility)
task_utility_diff <- contrast(emm, method = "pairwise", by = "stimulus")
summary(task_utility_diff, infer = TRUE)
interaction_contrast <- contrast(emm, interaction = list(
  stimulus = "pairwise", group = "pairwise"))
summary(interaction_contrast, infer = TRUE)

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
emm <- emmeans(lmm, ~ group * task_utility)
plot(emm)
task_utility_diff <- contrast(emm, method = "pairwise", by = "group")
summary(task_utility_diff, infer = TRUE)
group_diff <- contrast(emm, method = "pairwise", by = "task_utility")
summary(group_diff, infer = TRUE)
interaction_contrast <- contrast(emm, interaction = list(
  task_utility = "pairwise", group = "pairwise"))
summary(interaction_contrast, infer = TRUE)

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


## Model 7: RT and SEPR ####
lmm <- lmer(
  z_responses_rt ~ z_rpd * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_condition)
anova(lmm)
r2_nakagawa(lmm)

### Post-hoc: SEPR
emtrends(lmm, ~ z_rpd, var = "z_rpd")
summary(emtrends(lmm, ~ z_rpd, var = "z_rpd"), infer = T)

### Post-hoc: stimulus_salience
summary(contrast(emmeans(lmm, ~ stimulus_salience), method = "pairwise"), infer = TRUE)
emmip(lmm, ~ stimulus_salience, linearg = list(linetype = "blank"), CIs = T)

### Post-hoc: task_utility
summary(contrast(emmeans(lmm, ~ task_utility), method = "pairwise"), infer = TRUE)
emmip(lmm, ~ task_utility, linearg = list(linetype = "blank"), CIs = T)

## Model 8: RT and BPS ####
lmm <- lmer(
  z_responses_rt ~ z_pd_low * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_condition)
anova(lmm)
r2_nakagawa(lmm)

### Post-hoc: stimulus_salience
summary(contrast(emmeans(lmm, ~ stimulus_salience), method = "pairwise"), infer = TRUE)
emmip(lmm, ~ stimulus_salience, linearg = list(linetype = "blank"), CIs = T)

### Post-hoc: task_utility
summary(contrast(emmeans(lmm, ~ task_utility), method = "pairwise"), infer = TRUE)
emmip(lmm, ~ task_utility, linearg = list(linetype = "blank"), CIs = T)

## Model 9: RT and P3 amplitude ####
lmm <- lmer(
  z_responses_rt ~ z_P3_amplitude * group * stimulus_salience * task_utility + (1|id) + age + gender,
  data = et_erp_condition)
anova(lmm)
r2_nakagawa(lmm)

### Post-hoc: stimulus_salience
summary(contrast(emmeans(lmm, ~ stimulus_salience), method = "pairwise"), infer = TRUE)
emmip(lmm, ~ stimulus_salience, linearg = list(linetype = "blank"), CIs = T)

### Post-hoc: task_utility
summary(contrast(emmeans(lmm, ~ task_utility), method = "pairwise"), infer = TRUE)
emmip(lmm, ~ task_utility, linearg = list(linetype = "blank"), CIs = T)

### Post-hoc: P3 amplitude x group x stimulus_salience
emt <- emtrends(lmm, ~ group * stimulus_salience, var = "z_P3_amplitude")
pairs(emt, by = "group")
contrast_groups <- pairs(emt, by = "stimulus_salience")
confint(contrast_groups)

## Model 10: RT and P3 latency ####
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