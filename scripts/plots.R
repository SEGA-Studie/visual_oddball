# ===========================================================
# Script purpose: SEGA PROJECT - VISUAL ODDBALL - PLOTS
# Author: Anna K. Müller
# Date Created: `r paste(Sys.Date())`
# Email: anna.mueller@med.uni-frankfurt.de
# ===========================================================

## SETUP ####
# libraries
library(ggplot2)
library(here)
library(dplyr)
library(patchwork)
library(cowplot)

# paths
output_path <- here("output")

# read rds file for pupil data
df <- readRDS(paste0(output_path,'/preprocessed_df.rds'))

## P3: MANIPULATION X STIMULUS ####
bva_files <- c(
  "Oddball_shigh_uhigh_14082025_Pooling_P3_Oddball_shigh_uhigh.dat",
  "Oddball_shigh_ulow_14082025_Pooling_P3_Oddball_shigh_ulow.dat",
  "Oddball_slow_uhigh_14082025_Pooling_P3_Oddball_slow_uhigh.dat",
  "Oddball_slow_ulow_14082025_Pooling_P3_Oddball_slow_ulow.dat",
  "Standard_shigh_uhigh_14082025_Pooling_P3_standard_shigh_uhigh.dat",
  "Standard_shigh_ulow_14082025_Pooling_P3_Standard_shigh_ulow.dat",
  "Standard_slow_uhigh_14082025_Pooling_P3_Standard_slow_uhigh.dat",
  "Standard_slow_ulow_14082025_Pooling_P3_Standard_slow_ulow.dat")

# Parameters
sampling_interval <- 2000 / 1e6  # 0.002 s
pre_stim_ms <- 500
shade_start <- 0.25
shade_end <- 0.35

# READ AND RESTRUCTURE DATA
df_all <- lapply(seq_along(bva_files), function(i){
  file_name <- bva_files[i]
  full_path <- here("data", "eeg", "bva_export", file_name)
  
  # Read first line
  line <- readLines(full_path, n = 1)
  # Replace commas with dots and split
  entries <- unlist(strsplit(gsub(",", ".", line), "[ \t]+"))
  entries <- entries[entries != ""]
  # Numeric values
  values <- as.numeric(entries[-1])
  if(any(is.na(values))) stop(paste("Some values in", file_name, "could not be converted to numeric!"))
  # Time vector (data from vhdr file exported from BVA)
  n_points <- length(values)
  pre_stim_samples <- pre_stim_ms / (sampling_interval * 1000)
  time <- seq(-pre_stim_samples * sampling_interval, by = sampling_interval, length.out = n_points)
  # Determine Stimulus type for line type (Oddball → solid, Standard → dashed)
  stim_type <- ifelse(grepl("Oddball", file_name, ignore.case = TRUE), "Oddball", "Standard")
  # Determine line color based on condition
  line_color <- case_when(
    grepl("_shigh_uhigh", file_name, ignore.case = TRUE) ~ "red",
    grepl("_shigh_ulow", file_name, ignore.case = TRUE)  ~ "blue",
    grepl("_slow_uhigh", file_name, ignore.case = TRUE)  ~ "green",
    grepl("_slow_ulow", file_name, ignore.case = TRUE)   ~ "purple",
    TRUE ~ "black")
  # Return data frame
  data.frame(
    Time = time,
    Voltage = values,
    File = paste0("File_", i),
    StimType = stim_type,
    LineColor = line_color)
}) %>% bind_rows()

# Convert StimType to factor to control legend order
df_all$StimType <- factor(df_all$StimType, levels = c("Oddball", "Standard"))

# Define correct color-to-label mapping
color_mapping <- c(
  "red"    = "shigh/uhigh",
  "blue"   = "shigh/ulow",
  "green"  = "slow/uhigh",
  "purple" = "slow/ulow")

P3_by_condition <- ggplot(df_all, aes(x = Time, y = Voltage, color = LineColor, linetype = StimType)) +
  annotate("rect", xmin = shade_start, xmax = shade_end, ymin = -Inf, ymax = Inf,
           fill = "grey80", alpha = 0.5) +
  geom_line(linewidth = 1) +
  scale_color_identity(
    name = "Condition",
    breaks = names(color_mapping),   # colors to show in legend
    labels = color_mapping,          # labels corresponding to each color
    guide = "legend") +
  labs(x = "trial duration [s]", y = "P3 amplitude [µV]", linetype = "Stimulus Type") +
  theme_minimal() +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
  scale_y_reverse() +
  scale_x_continuous(breaks = seq(-0.5, 1.5, by = 0.5))

## P3 plot: Manipulation x Stimulus for INSAR CONFERENCE 2026
P3_by_condition_without_legend <- ggplot(df_all, aes(x = Time, y = Voltage, color = LineColor, linetype = StimType)) +
  annotate("rect", xmin = shade_start, xmax = shade_end, ymin = -Inf, ymax = Inf,
           fill = "grey80", alpha = 0.5) +
  geom_line(linewidth = 1.5) +
  scale_color_identity(
    name = "Condition",
    breaks = names(color_mapping),   # colors to show in legend
    labels = color_mapping,          # labels corresponding to each color
    guide = "legend") +
  labs(x = "trial duration [s]", y = "P3 amplitude [µV]", linetype = "Stimulus Type") +
  theme_minimal() +
  theme(
    legend.position = "none",
    legend.title = element_text(face = "bold", size = 14),
    legend.text = element_text(face = "bold", size = 12),
    axis.text.y = element_text(face = "bold", size = 16),
    axis.title.y = element_text(face = "bold", size = 18),
    axis.title.x = element_text(face = "bold", size = 18),
    axis.text.x = element_text(face = "bold", size = 16)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
  scale_y_reverse() +
  scale_x_continuous(breaks = seq(-0.5, 1.5, by = 0.5))
P3_by_condition_without_legend

# save plot as TIFF
ggsave(
  filename = paste0(output_path, "/P3_by_condition_without_legend_INSAR.tiff"),
  plot = P3_by_condition_without_legend,
  width = 7,
  height = 5,
  units = "in")

# save plot as PDF
ggsave(
  filename = paste0(output_path, "/P3_by_condition_without_legend_INSAR.pdf"),
  plot = P3_by_condition_without_legend,
  width = 7,
  height = 5,
  units = "in")

# extract legend
legend <- get_legend(
  P3_by_condition_without_legend + theme(legend.position = "right"))

# save legend as TIFF
ggsave(
  filename = paste0(output_path, "/legend_EEG_INSAR.tiff"),
  plot = legend,
  width = 5,
  height = 3,
  units = "in")




## PUPIL: MANIPULATION X STIMULUS ####
df_oddball <- df %>%
  filter(grepl("oddball_", phase) & !grepl("practoddball_", phase))
df_oddball$condition <- with(df_oddball, factor(
  paste0("salience = ", stimulus_salience, ", utility = ", task_utility),
  levels = c(
    "salience = high, utility = high",
    "salience = high, utility = low",
    "salience = low, utility = high",
    "salience = low, utility = low")))
df_oddball$trial <- droplevels(df_oddball$trial)

df_plot <- df_oddball %>%
  filter(ts_trial < 1.9,
         is.finite(ts_trial),
         trial %in% c("oddball", "standard")) %>%
  group_by(trial, condition) %>%
  slice_sample(n = 175504) %>%
  ungroup()

pupil_by_condition <- ggplot(
  df_plot,
  aes(x = ts_trial,
      y = rpd,
      group = interaction(trial, condition),
      color = condition,
      linetype = trial)) + 
  geom_smooth(
    method = "gam",
    formula = y ~ s(x, bs = "cs"),
    se = TRUE,
    alpha = 0.3) +
  labs(
    x = "trial duration [s]",
    y = "standardized pupil response [z]",
    title = "Manipulation Effects on Pupil Response",
    color = "Condition"
  ) +
  scale_color_manual(values = c(
    "salience = high, utility = high" = "red",
    "salience = high, utility = low" = "blue",
    "salience = low, utility = high" = "green",
    "salience = low, utility = low" = "purple")) +
  theme_minimal() +
  theme(
    legend.title = element_text(face = "bold", size = 14),
    legend.text = element_text(face = "bold", size = 12),
    axis.text.y = element_text(face = "bold", size = 14),
    axis.title.y = element_text(face = "bold", size = 16),
    axis.title.x = element_text(face = "bold", size = 16),
    axis.text.x = element_text(face = "bold", size = 14))

pupil_by_condition

# Save single pupil plot as TIFF and SVG
ggsave(
  filename = "output/figure_INSAR.svg",
  plot = pupil_by_condition,
  width = 12,
  height = 6,
  units = "in")

ggsave(
  filename = "output/INSAR",
  plot = pupil_by_condition,
  width = 12,
  height = 6,
  units = "in",
  dpi = 300,
  compression = "lzw")

## PUPIL: MANIPULATION X STIMULUS FOR INSAR CONFERENCE 2026####
df_oddball <- df %>%
  filter(grepl("oddball_", phase) & !grepl("practoddball_", phase))
df_oddball$condition <- with(df_oddball, factor(
  paste0("salience = ", stimulus_salience, ", utility = ", task_utility),
  levels = c(
    "salience = high, utility = high",
    "salience = high, utility = low",
    "salience = low, utility = high",
    "salience = low, utility = low")))
df_oddball$trial <- droplevels(df_oddball$trial)

df_plot <- df_oddball %>%
  filter(ts_trial < 1.9,
         is.finite(ts_trial),
         trial %in% c("oddball", "standard")) %>%
  group_by(trial, condition) %>%
  slice_sample(n = 175504) %>%
  ungroup()

pupil_by_condition_no_legend <- ggplot(
  df_plot,
  aes(x = ts_trial,
      y = rpd,
      group = interaction(trial, condition),
      color = condition,
      linetype = trial)) + 
  geom_smooth(
    method = "gam",
    formula = y ~ s(x, bs = "cs"),
    se = TRUE,
    alpha = 0.3,
    linewidth = 1.5) +
  labs(
    x = "trial duration [s]",
    y = "standardized pupil response [z]",
    color = NULL) + # remove legend title
  scale_color_manual(
    values = c(
      "salience = high, utility = high" = "red",
      "salience = high, utility = low" = "blue",
      "salience = low, utility = high" = "green",
      "salience = low, utility = low" = "purple"
    ),
    labels = c(
      "salience = high, utility = high" = "salience = high, reward = high",
      "salience = high, utility = low" = "salience = high, reward = low",
      "salience = low, utility = high" = "salience = low, reward = high",
      "salience = low, utility = low" = "salience = low, reward = low"
    )
  ) +
  guides(linetype = "none") +
  theme_minimal() +
  theme(
    legend.position = c(0.02, 0.98),
    legend.justification = c(0, 1),
    axis.text.y = element_text(face = "bold", size = 16),
    axis.title.y = element_text(face = "bold", size = 18),
    axis.title.x = element_text(face = "bold", size = 18),
    axis.text.x = element_text(face = "bold", size = 16))
pupil_by_condition_no_legend

# save plot as TIFF
ggsave(
  filename = paste0(output_path, "/pupil_by_condition_no_legend_INSAR.tiff"),
  plot = pupil_by_condition_no_legend,
  width = 7,
  height = 5,
  units = "in")

# save plot as PDF
ggsave(
  filename = paste0(output_path, "/pupil_by_condition_no_legend_INSAR.pdf"),
  plot = pupil_by_condition_no_legend,
  width = 7,
  height = 5,
  units = "in")

## END INSAR PLOTS ----------------------

## COMBINE PUPIL AND P3 PLOT ####

# --- 1. Pupil plot with clean white legend ---
pupil_plot_clean <- pupil_by_condition +
  theme(
    plot.title = element_blank(),
    axis.title.x = element_text(face = "bold", size = 14),
    axis.title.y = element_text(face = "bold", size = 14),
    axis.text.x = element_text(face = "bold", size = 12),
    axis.text.y = element_text(face = "bold", size = 12),
    legend.position = "right",
    legend.background = element_rect(fill = "white", color = NA),
    legend.key = element_rect(fill = "white", color = NA),
    legend.key.size = unit(2, "lines"),
    legend.text = element_text(face = "plain", size = 10),
    legend.spacing.y = unit(1, "cm")
  ) +
  scale_color_manual(
    values = c(
      "salience = high, utility = high" = "red",
      "salience = high, utility = low"  = "blue",
      "salience = low, utility = high"  = "green",
      "salience = low, utility = low"   = "purple"
    ),
    labels = c(
      "salience = high, utility = high" = "salience = high\nutility = high\n ",
      "salience = high, utility = low"  = "salience = high\nutility = low\n ",
      "salience = low, utility = high"  = "salience = low\nutility = high\n ",
      "salience = low, utility = low"   = "salience = low\nutility = low\n "
    ),
    name = NULL
  ) +
  scale_linetype_manual(values = c("oddball" = "solid", "standard" = "dashed"), name = NULL) +
  guides(
    color = guide_legend(title = NULL, override.aes = list(fill = "white", alpha = 1)),
    linetype = guide_legend(title = NULL, override.aes = list(color = "black", fill = "white", alpha = 1))
  ) +
  theme(plot.margin = margin(t = 0, r = 20, b = 0, l = 0))

# --- 2. P3 plot without legend ---
P3_by_condition_clean <- P3_by_condition +
  theme(
    legend.position = "none",
    plot.title = element_blank(),
    axis.title.x = element_text(face = "bold", size = 14),
    axis.title.y = element_text(face = "bold", size = 14),
    axis.text.x = element_text(face = "bold", size = 12),
    axis.text.y = element_text(face = "bold", size = 12),
    panel.border = element_blank()
  ) +
  coord_cartesian(xlim = c(min(df_all$Time), max(df_all$Time))) +
  theme(plot.margin = margin(t = 0, r = 0, b = 0, l = 20))

# --- 3. Combine plots with collected legend at the very right ---
combined_plot <- pupil_plot_clean + P3_by_condition_clean +
  plot_layout(ncol = 2, widths = c(1, 1.2), guides = "collect") +
  plot_annotation(
    theme = theme(
      plot.background = element_rect(color = "black", size = 1.5, fill = NA),
      plot.margin = margin(10, 10, 10, 10)
    )
  )

combined_plot

# Save plot as TIFF and SVG
ggsave(
  filename = "output/figure_4.svg",
  plot = combined_plot,
  width = 12,
  height = 6,
  units = "in")

ggsave(
  filename = "output/figure_4.tiff",
  plot = combined_plot,
  width = 12,
  height = 6,
  units = "in",
  dpi = 300,
  compression = "lzw")

## Export both plots separately without legend (Draft NEXT in 2026-03)
# Pupil plot
pupil_plot_no_legend <- pupil_plot_clean +
  theme(
    legend.position = "none",
    plot.background = element_rect(color = "black", size = 1.5, fill = "white"),
    # Add space between border and axes/labels
    plot.margin = margin(t = 20, r = 20, b = 20, l = 20))  # values in points

pupil_plot_no_legend

ggsave(
  filename = paste0(output_path, "/pupil_plot_no_legend.tiff"),
  plot = pupil_plot_no_legend,
  width = 8,
  height = 6,
  dpi = 300,
  compression = "lzw")

ggsave(
  filename = paste0(output_path, "/pupil_plot_no_legend.svg"),
  plot = pupil_plot_no_legend,
  width = 8,
  height = 6)

# P3 Plot
P3_plot_no_legend <- P3_by_condition_clean +
  theme(
    legend.position = "none",
    plot.background = element_rect(color = "black", size = 1.5, fill = "white"),
    plot.margin = margin(t = 20, r = 20, b = 20, l = 20))

P3_plot_no_legend

ggsave(
  filename = paste0(output_path, "/P3_plot_no_legend.tiff"),
  plot = P3_plot_no_legend,
  width = 8,
  height = 6,
  dpi = 300,
  compression = "lzw")

ggsave(
  filename = paste0(output_path, "/P3_plot_no_legend.svg"),
  plot = P3_plot_no_legend,
  width = 8,
  height = 6)

##


## _______###
## VERIFICATION PLOT: P3 ####
# List .dat files
bva_files <- c(
  "Oddball_shigh_uhigh_14082025_Pooling_P3_Oddball_shigh_uhigh.dat",
  "Oddball_shigh_ulow_14082025_Pooling_P3_Oddball_shigh_ulow.dat",
  "Oddball_slow_uhigh_14082025_Pooling_P3_Oddball_slow_uhigh.dat",
  "Oddball_slow_ulow_14082025_Pooling_P3_Oddball_slow_ulow.dat",
  "Standard_shigh_uhigh_14082025_Pooling_P3_standard_shigh_uhigh.dat",
  "Standard_shigh_ulow_14082025_Pooling_P3_Standard_shigh_ulow.dat",
  "Standard_slow_uhigh_14082025_Pooling_P3_Standard_slow_uhigh.dat",
  "Standard_slow_ulow_14082025_Pooling_P3_Standard_slow_ulow.dat"
)

# Parameters
sampling_interval <- 2000 / 1e6  # 0.002 s
pre_stim_ms <- 500
shade_start <- 0.25
shade_end <- 0.35

# Read and combine all files, adding the filename for verification
df_all <- lapply(seq_along(bva_files), function(i){
  file_name <- bva_files[i]
  full_path <- here("data", "eeg", "bva_export", file_name)
  
  # Read first line
  line <- readLines(full_path, n = 1)
  
  # Replace commas with dots and split
  entries <- unlist(strsplit(gsub(",", ".", line), "[ \t]+"))
  entries <- entries[entries != ""]
  
  # Numeric values
  values <- as.numeric(entries[-1])
  if(any(is.na(values))) stop(paste("Some values in", file_name, "could not be converted to numeric!"))
  
  # Time vector
  n_points <- length(values)
  pre_stim_samples <- pre_stim_ms / (sampling_interval * 1000)
  time <- seq(-pre_stim_samples * sampling_interval, by = sampling_interval, length.out = n_points)
  
  # Determine Stimulus type: Oddball → solid, Standard → dashed
  stim_type <- ifelse(grepl("Oddball", file_name, ignore.case = TRUE), "Oddball", "Standard")
  
  # Determine line color based on condition
  line_color <- case_when(
    grepl("_shigh_uhigh", file_name, ignore.case = TRUE) ~ "red",
    grepl("_shigh_ulow", file_name, ignore.case = TRUE)  ~ "blue",
    grepl("_slow_uhigh", file_name, ignore.case = TRUE)  ~ "green",
    grepl("_slow_ulow", file_name, ignore.case = TRUE)   ~ "purple",
    TRUE ~ "black"
  )
  
  # Return data frame with filename included
  data.frame(
    Time = time,
    Voltage = values,
    File = paste0("File_", i),
    Filename = file_name,       # added for verification
    StimType = stim_type,
    LineColor = line_color
  )
}) %>% bind_rows()

# Convert StimType to factor to control legend order
df_all$StimType <- factor(df_all$StimType, levels = c("Oddball", "Standard"))

ggplot(df_all, aes(x = Time, y = Voltage, color = Filename)) +
  geom_line(linewidth = 1) +
  geom_text(
    data = df_all %>% group_by(Filename) %>% slice(1),  # label first point of each file
    aes(label = Filename),
    hjust = 0, vjust = 0, check_overlap = TRUE
  ) +
  labs(title = "Verification: Each line mapped to correct .dat file",
       x = "Time (s)", y = "Voltage (µV)") +
  theme_minimal() +
  scale_y_reverse()