# ===========================================================
# Script purpose: SEGA PROJECT - VISUAL ODDBALL -
# ANALYSIS
# Author: Anna K. Müller
# Date Created: `r paste(Sys.Date())`
# Email: anna.mueller@med.uni-frankfurt.de
# ===========================================================

## SETUP ####
# Load libraries
library(here) # Consistent paths from working dir, Rproj not required
library(readr) # Read data
library(dplyr)
library(tidyr)
library(kableExtra) # table formatting
library(ggsignif) # ggplot significance

# Set working directory
setwd(here::here())

# Paths
pupil_path <- here("data", "pupillometry")
eeg_path <- here("data", "eeg")
task_data_path <- here("data", "task_data")
output_path <- here("output")

## Read preprocessed data ####
df_trial <- readRDS(paste0(output_path,'/preprocessed_visual_ETdata_trial_structure.rds'))
df <- readRDS(paste0(output_path,'/preprocessed_visual_ETdata_trial_pupildata_structure.rds'))

## Sample description ####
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

merged_sample_description <- sample_description_data %>%
  left_join(fsk_data,  by = "ID_Bado") %>%
  left_join(srs_data,  by = "ID_Bado") %>%
  left_join(cbcl_data, by = "ID_Bado") %>%
  left_join(ysr_data,  by = "ID_Bado") %>%
  left_join(sp2_data,  by = "ID_Bado")

merged_sample_description <- merged_sample_description %>%
  mutate(across(c(group, id, ID_Bado, Geschlecht_Index), as.factor))
str(merged_sample_description)

# Helper function to calculate "mean (sd)" string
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
  group_description <- data.frame(
    n,
    gender_f_m,
    age,
    srs,
    cbcl,
    scq,
    ysr,
    sp2_visual)
  t(group_description)}

# Apply for each group
asd_description <- fun_return_descriptives("ASD")
colnames(asd_description) <- "ASD"
con_description <- fun_return_descriptives("CON")
colnames(con_description) <- "CON"
mhc_description <- fun_return_descriptives("MHC")
colnames(mhc_description) <- "MHC"

## p-values for descriptive statistics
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

p_values <- c(
  NA,
  gender_chi2_p,
  age_anova_p,
  srs_anova_p,
  cbcl_anova_p,
  scq_anova_p,
  ysr_anova_p,
  sp2_anova_p)

p_value <- sapply(p_values, function(p) {
  if (is.na(p)) {
    NA
  } else if (p < 0.001) {
    "< 0.001"
  } else {
    format(p, scientific = F)
    round(p, 3)
  }})

sample_table <- cbind(asd_description, con_description, mhc_description, p_value)
# Redo table row and column names
rownames(sample_table)[rownames(sample_table) == "gender_f_m"] <- "gender (f/m)"
colnames(sample_table)[colnames(sample_table) == "p_value"] <- "p value"

sample_description_table <- kable(sample_table, caption = "Sample description", digits = 4) %>%
  kable_classic(full_width = F, html_font = "Cambria") %>% kable_styling
sample_description_table

## Plots
plot_scq <- ggplot(merged_sample_description, aes(x = group, y = FSK_ges), col = "group") + 
  geom_boxplot(fill = "grey") +
  geom_signif(comparisons = list(c("ASD", "CON"), c("ASD", "MHC"), c("MHC", "CON")),
              map_signif_level=TRUE,
              y_position = c(24, 25.5, 21)) +
  theme_bw() + 
  theme_classic() +
  ggtitle("SCQ") +
  theme(plot.title = element_text(face = "bold"))

## Plot srs
plot_srs <- ggplot(merged_sample_description, aes(x = group, y = SRS_Gesamtwert_N_k_RW), col = "group") + 
  geom_boxplot(fill = "grey") +
  geom_signif(comparisons = list(c("ASD", "CON"), c("ASD", "MHC"), c("MHC", "CON")),
              map_signif_level=TRUE,
              y_position = c(42, 45, 40)) +
  theme_bw() + 
  theme_classic() +
  ggtitle("SRS") +
  theme(plot.title = element_text(face = "bold"))

## Plot cbcl
plot_cbcl <- ggplot(merged_sample_description, aes(x = group, y = CBCL_T_GES), col = "group") + 
  geom_boxplot(fill = "grey") +
  geom_signif(comparisons = list(c("ASD", "CON"), c("ASD", "MHC"), c("MHC", "CON")),
              map_signif_level=TRUE,
              y_position = c(87, 90, 84)) +
  theme_bw() + 
  theme_classic() +
  ggtitle("CBCL") +
  theme(plot.title = element_text(face = "bold"))

## Plot ysr
plot_ysr <- ggplot(merged_sample_description, aes(x = group, y = YSR_T_GES), col = "group") + 
  geom_boxplot(fill = "grey") +
  geom_signif(comparisons = list(c("ASD", "CON"), c("ASD", "MHC"), c("MHC", "CON")),
              map_signif_level=TRUE,
              y_position = c(87, 90, 84)) +
  theme_bw() + 
  theme_classic() +
  ggtitle("YSR") +
  theme(plot.title = element_text(face = "bold"))

## Plot sp2 visual
plot_sp2 <- ggplot(merged_sample_description, aes(x = group, y = SP2_Eltern_RW_Visuell), col = "group") + 
  geom_boxplot(fill = "grey") +
  geom_signif(comparisons = list(c("ASD", "CON"), c("ASD", "MHC"), c("MHC", "CON")),
              map_signif_level=TRUE,
              y_position = c(43, 46, 40)) +
  theme_bw() + 
  theme_classic() +
  ggtitle("SP2 visual") +
  theme(plot.title = element_text(face = "bold"))

pdf("output/questionnaire_plots.pdf", width = 10, height = 12)
grid.arrange(
  plot_scq,
  plot_srs,
  plot_cbcl,
  plot_ysr,
  plot_sp2,
  ncol = 2)
dev.off()