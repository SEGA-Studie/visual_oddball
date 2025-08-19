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
sample_table <- readRDS(paste0(output_path,'/sample_table.rds'))
et_erp_condition <- readRDS(paste0(output_path,'/et_erp_condition_for_analysis.rds'))

## Sample description table ####
sample_description_table <- kable(sample_table, caption = "Sample description", digits = 4) %>%
  kable_classic(full_width = F, html_font = "Cambria") %>% kable_styling
sample_description_table

## Models: Covariates ####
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
  z_rpd ~ stimulus * group * stimulus_salience * task_utility + (1|id) + age,
  data = et_erp_condition)
anova(lmm)
r2_nakagawa(lmm)

## Post-hoc: stimulus
contrast(emmeans(lmm, ~ stimulus), "pairwise")
confint(contrast(emmeans(lmm, ~ stimulus), "pairwise"))

## Post-hoc: group
contrast(emmeans(lmm, ~ group), "pairwise")
confint(contrast(emmeans(lmm, ~ group), "pairwise"))
emmip(lmm, ~ group, linearg = list(linetype = "blank"), CIs = T)

## Post-hoc: stimulus_salience
contrast(emmeans(lmm, ~ stimulus_salience), "pairwise")
confint(contrast(emmeans(lmm, ~ stimulus_salience), "pairwise"))

## Post-hoc: task_utility
contrast(emmeans(lmm, ~ task_utility), "pairwise")
confint(contrast(emmeans(lmm, ~ task_utility), "pairwise"))

## Post-hoc: stimulus x group
emm <- emmeans(lmm, ~ group * stimulus)
# stimulus differences within each group
stimulus_diff <- contrast(emm, method = "pairwise", by = "group")
summary(stimulus_diff, infer = TRUE)
# group differences within each stimulus
group_diff <- contrast(emm, method = "pairwise", by = "stimulus")
summary(group_diff, infer = TRUE)
# direct test of the interaction (difference-of-differences)
interaction_contrast <- contrast(emm, interaction = list(
  stimulus = "pairwise", group = "pairwise"))
summary(interaction_contrast, infer = TRUE)

## Post-hoc: stimulus x stimulus_salience
emm <- emmeans(lmm, ~ stimulus * stimulus_salience)
# stimulus_salience differences within each stimulus
stimulus_salience_diff <- contrast(emm, method = "pairwise", by = "stimulus")
summary(stimulus_salience_diff, infer = TRUE)
# stimulus differences within each stimulus_salience
stimulus_diff <- contrast(emm, method = "pairwise", by = "stimulus_salience")
summary(stimulus_diff, infer = TRUE)
# direct test of the interaction (difference-of-differences)
interaction_contrast <- contrast(emm, interaction = list(
  stimulus = "pairwise", group = "pairwise"))
summary(interaction_contrast, infer = TRUE)

## Post-hoc: stimulus x task_utility
emm <- emmeans(lmm, ~ stimulus * task_utility)
# task_utility differences within each stimulus
task_utility_diff <- contrast(emm, method = "pairwise", by = "stimulus")
summary(task_utility_diff, infer = TRUE)
# stimulus differences within each task_utility
stimulus_diff <- contrast(emm, method = "pairwise", by = "task_utility")
summary(stimulus_diff, infer = TRUE)
# direct test of the interaction (difference-of-differences)
interaction_contrast <- contrast(emm, interaction = list(
  stimulus = "pairwise", group = "pairwise"))
summary(interaction_contrast, infer = TRUE)
emmip(lmm, ~ stimulus | task_utility, linearg = list(linetype = "blank"), CIs = T)

## Model 2: BPS ####
lmm <- lmer(
  z_pd_low ~ stimulus * group * stimulus_salience * task_utility + (1|id) + age,
  data = et_erp_condition)
anova(lmm)
r2_nakagawa(lmm)

## Post-hoc: stimulus
contrast(emmeans(lmm, ~ stimulus), "pairwise")
confint(contrast(emmeans(lmm, ~ stimulus), "pairwise"))

## Post-hoc: stimulus_salience
contrast(emmeans(lmm, ~ stimulus_salience), "pairwise")
confint(contrast(emmeans(lmm, ~ stimulus_salience), "pairwise"))

## Post-hoc: group x stimulus_salience
emm <- emmeans(lmm, ~ group * stimulus_salience)
# stimulus differences within each group
stimulus_salience_diff <- contrast(emm, method = "pairwise", by = "group")
summary(stimulus_salience_diff, infer = TRUE)
# group differences within each stimulus
group_diff <- contrast(emm, method = "pairwise", by = "stimulus_salience")
summary(group_diff, infer = TRUE)
# direct test of the interaction (difference-of-differences)
interaction_contrast <- contrast(emm, interaction = list(
  stimulus_salience = "pairwise", group = "pairwise"))
summary(interaction_contrast, infer = TRUE)
emmip(lmm, ~ stimulus_salience | group, linearg = list(linetype = "blank"), CIs = T)

## Model 3: P3 amplitude ####
lmm <- lmer(
  z_P3_amplitude ~ stimulus * group * stimulus_salience * task_utility + (1|id) + age,
  data = et_erp_condition)
anova(lmm)
r2_nakagawa(lmm)

### Post-hoc: stimulus
contrast(emmeans(lmm, ~ stimulus), "pairwise")
confint(contrast(emmeans(lmm, ~ stimulus), "pairwise"))

### Post-hoc: group
contrast(emmeans(lmm, ~ group), "pairwise")
confint(contrast(emmeans(lmm, ~ group), "pairwise"))
emmip(lmm, ~ group, linearg = list(linetype = "blank"), CIs = T)

### Post-hoc: stimulus_salience
contrast(emmeans(lmm, ~ stimulus_salience), "pairwise")
confint(contrast(emmeans(lmm, ~ stimulus_salience), "pairwise"))

### Post-hoc: task_utility
contrast(emmeans(lmm, ~ task_utility), "pairwise")
confint(contrast(emmeans(lmm, ~ task_utility), "pairwise"))
emmip(lmm, ~ task_utility, linearg = list(linetype = "blank"), CIs = T)

### Post-hoc: stimulus x group
emm <- emmeans(lmm, ~ group * stimulus)
# stimulus differences within each group
stimulus_diff <- contrast(emm, method = "pairwise", by = "group")
summary(stimulus_diff, infer = TRUE)
# group differences within each stimulus
group_diff <- contrast(emm, method = "pairwise", by = "stimulus")
summary(group_diff, infer = TRUE)
# direct test of the interaction (difference-of-differences)
interaction_contrast <- contrast(emm, interaction = list(
  stimulus = "pairwise", group = "pairwise"))
summary(interaction_contrast, infer = TRUE)

### Post-hoc: stimulus x stimulus_salience
emm <- emmeans(lmm, ~ stimulus * stimulus_salience)
# stimulus_salience differences within each stimulus
stimulus_salience_diff <- contrast(emm, method = "pairwise", by = "stimulus")
summary(stimulus_salience_diff, infer = TRUE)
# stimulus differences within each stimulus_salience
stimulus_diff <- contrast(emm, method = "pairwise", by = "stimulus_salience")
summary(stimulus_diff, infer = TRUE)
# direct test of the interaction (difference-of-differences)
interaction_contrast <- contrast(emm, interaction = list(
  stimulus = "pairwise", group = "pairwise"))
summary(interaction_contrast, infer = TRUE)

### Post-hoc: stimulus x task_utility
emm <- emmeans(lmm, ~ stimulus * task_utility)
# task_utility differences within each stimulus
task_utility_diff <- contrast(emm, method = "pairwise", by = "stimulus")
summary(task_utility_diff, infer = TRUE)
# stimulus differences within each task_utility
stimulus_diff <- contrast(emm, method = "pairwise", by = "task_utility")
summary(stimulus_diff, infer = TRUE)
# direct test of the interaction (difference-of-differences)
interaction_contrast <- contrast(emm, interaction = list(
  stimulus = "pairwise", group = "pairwise"))
summary(interaction_contrast, infer = TRUE)
emmip(lmm, ~ stimulus | task_utility, linearg = list(linetype = "blank"), CIs = T)

## Model 4: P3 latency ####
lmm <- lmer(
  z_P3_latency ~ stimulus * group * stimulus_salience * task_utility + (1|id) + age,
  data = et_erp_condition)
anova(lmm)
r2_nakagawa(lmm)

### Post-hoc: stimulus
contrast(emmeans(lmm, ~ stimulus), "pairwise")
confint(contrast(emmeans(lmm, ~ stimulus), "pairwise"))

### Post-hoc: task_utility
contrast(emmeans(lmm, ~ task_utility), "pairwise")
confint(contrast(emmeans(lmm, ~ task_utility), "pairwise"))
emmip(lmm, ~ task_utility, linearg = list(linetype = "blank"), CIs = T)

### Post-hoc: stimulus x stimulus_salience
emm <- emmeans(lmm, ~ stimulus * stimulus_salience)
# stimulus_salience differences within each stimulus
stimulus_salience_diff <- contrast(emm, method = "pairwise", by = "stimulus")
summary(stimulus_salience_diff, infer = TRUE)
# stimulus differences within each stimulus_salience
stimulus_diff <- contrast(emm, method = "pairwise", by = "stimulus_salience")
summary(stimulus_diff, infer = TRUE)
# direct test of the interaction (difference-of-differences)
interaction_contrast <- contrast(emm, interaction = list(
  stimulus = "pairwise", group = "pairwise"))
summary(interaction_contrast, infer = TRUE)

### Post-hoc: group x task_utility
emm <- emmeans(lmm, ~ group * task_utility)
plot(emm)
# stimulus differences within each group
task_utility_diff <- contrast(emm, method = "pairwise", by = "group")
summary(task_utility_diff, infer = TRUE)
# group differences within each stimulus
group_diff <- contrast(emm, method = "pairwise", by = "task_utility")
summary(group_diff, infer = TRUE)
# direct test of the interaction (difference-of-differences)
interaction_contrast <- contrast(emm, interaction = list(
  task_utility = "pairwise", group = "pairwise"))
summary(interaction_contrast, infer = TRUE)

## Models: Reaction Times


## Association: pupil data-ERPs ####
# Correlations are saved as PDF
crl_oddball <- cor(et_erp_condition[et_erp_condition$stimulus == "oddball", c(
  "z_pd_low",
  "z_rpd",
  "z_P3_amplitude",
  "z_P3_latency"
)],
use="complete.obs")

crl_standard <- cor(et_erp_condition[et_erp_condition$stimulus == "standard", c(
  "z_pd_low",
  "z_rpd",
  "z_P3_amplitude",
  "z_P3_latency"
)],
use="complete.obs")

crl_oddball_utility <- cor(et_erp_condition[et_erp_condition$stimulus == "oddball" & et_erp_condition$task_utility == "high", c(
  "z_pd_low",
  "z_rpd",
  "z_P3_amplitude",
  "z_P3_latency"
)],
use="complete.obs")

crl_standard_utility <- cor(et_erp_condition[et_erp_condition$stimulus == "standard" & et_erp_condition$task_utility == "high", c(
  "z_pd_low",
  "z_rpd",
  "z_P3_amplitude",
  "z_P3_latency"
)],
use="complete.obs")

crl_oddball_salience <- cor(et_erp_condition[et_erp_condition$stimulus == "oddball" & et_erp_condition$stimulus_salience == "high", c(
  "z_pd_low",
  "z_rpd",
  "z_P3_amplitude",
  "z_P3_latency"
)],
use="complete.obs")

crl_standard_salience <- cor(et_erp_condition[et_erp_condition$stimulus == "standard" & et_erp_condition$stimulus_salience == "high", c(
  "z_pd_low",
  "z_rpd",
  "z_P3_amplitude",
  "z_P3_latency"
)],
use="complete.obs")

pdf("output/correlations_outcomes.pdf", width = 10, height = 12)
par(mfrow = c(3, 2))
corrplot::corrplot(crl_oddball,
                   title = "oddball trials",
                   method = "circle",
                   tl.cex = 0.8,
                   mar = c(0,0,1,0))

corrplot::corrplot(crl_standard,
                   title = "standard trials",
                   method = "circle",
                   tl.cex = 0.8,
                   mar = c(0,0,1,0))

corrplot::corrplot(
  crl_oddball_utility,
                   title = "oddball trials during high utility",
                   method = "circle",
                   tl.cex = 0.8,
                   mar = c(0,0,1,0))

corrplot::corrplot(crl_standard_utility,
                   title = "standard trials during high utility",
                   method = "circle",
                   tl.cex = 0.8,
                   mar = c(0,0,1,0))

corrplot::corrplot(crl_oddball_salience,
                   title = "oddball trials during high salience",
                   method = "circle",
                   tl.cex = 0.8,
                   mar = c(0,0,1,0))

corrplot::corrplot(crl_standard_salience,
                   title = "standard trials during high salience",
                   method = "circle",
                   tl.cex = 0.8,
                   mar = c(0,0,1,0))
dev.off()