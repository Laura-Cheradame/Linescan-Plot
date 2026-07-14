# ==================================================================================================
# Title: Linescan_plot.R
#
# Purpose: Plot normalized fluorescence (mean +/- SEM) vs. distance to leading edge for each
#   stain, comparing two genotypes. Per-distance intensity is normalized to mean background and
#   mean cell intensity. Phalloidin, WAVE complex, and Arp2/3 staining are being plotted here.
#
# Input: Folder containing per-cell CSVs generated via FIJI linescan and thresholding macros, with
#   for each cell_id
#   <cell_id>-CellBackground.csv (mean cell/background values per stain, see STAIN_ROWS below),
#   <cell_id>-Phal.csv, <cell_id>-Wave.csv, <cell_id>-Arp.csv (per-distance raw intensity profiles).
#   Cell IDs are auto-detected from whichever "*-Phal.csv" files are present in input_dir
#   
# Output: df_WT.csv, df_Mutant.csv (long-format normalized data, one row per distance x dataset x
#   stain), <Stain>_plot.pdf (one per stain, WT vs. Mutant comparison)
#
# Requirements: Must be run in RStudio (uses rstudioapi for interactive folder selection).
#   Requires the following packages: tidyverse, fs, rstudioapi. Each is auto-installed below if
#   missing, or install manually in advance with:
#     install.packages(c("tidyverse", "fs", "rstudioapi"))
#
# Author: Laura - Date: 2026-07-14
# ==================================================================================================

# ---- 1. Setup Environment ----

## ---- 1.1 Load Packages ----
if (!requireNamespace("tidyverse", quietly = TRUE)) install.packages("tidyverse")
library(tidyverse)
if (!requireNamespace("fs", quietly = TRUE)) install.packages("fs")
library(fs)

## ---- 1.2 Confirm RStudio ----
# This script relies on rstudioapi for interactive folder selection and must be run from within
#   RStudio.
if (!requireNamespace("rstudioapi", quietly = TRUE)) install.packages("rstudioapi")
if (!rstudioapi::isAvailable()) {
  stop("This script must be run inside RStudio (uses rstudioapi for file/folder selection).")
}

## ---- 1.3 Set Parameters ----
# Row (1-indexed) in each *-CellBackground.csv holding the cell mean and background value for each
#   stain, both read from column 3 (Mean Intensity). Row order follows channel order (channel 1 =
#   phal, channel 2 = wave, channel 3 = arp). Kept as a lookup table so a channel-order change only
#   needs updating here.
STAIN_ROWS <- tribble(
  ~stain, ~cell_mean_row, ~background_row,
  "phal", 1,              2,
  "wave", 3,              4,
  "arp",  5,              6
)

STAIN_Y_LABELS <- c(
  phal = "Normalized Phalloidin Intensity",
  wave = "Normalized Wave Intensity",
  arp  = "Normalized Arp Intensity"
)

X_AXIS_MAX   <- 5     # Distance (µm) axis upper limit
X_AXIS_BREAK <- 0.5   # Distance (µm) axis tick spacing

# Note: the leading edge itself is not at x = 0 - the linescan starts before the edge for better
#   visibility of the pre-edge signal.

## ---- 1.4 Set Paths ----
input_dir  <- rstudioapi::selectDirectory(caption = "Select folder with *-Phal/Wave/Arp/CellBackground.csv files")
output_dir <- rstudioapi::selectDirectory(caption = "Select output folder for normalized data and plots")

if (is.null(input_dir) || is.na(input_dir) || is.null(output_dir) || is.na(output_dir)) {
  stop("Folder selection cancelled - please re-run and choose both folders.")
}

## ---- 1.5 Load Data ----
# Discover which cell_ids are present. A dataset is defined by its "<cell_id>-Phal.csv" file, where
# the cell_id is the image/cell number: WT cell_ids are plain numbers (e.g. "1"), Mutant cell_ids
# are the same numbers followed by "b" (e.g. "1b").
phal_files <- dir_ls(input_dir, regexp = "-Phal\\.csv$", ignore.case = TRUE)
if (length(phal_files) == 0) stop("No '*-Phal.csv' files found in input_dir. Check the path.")

all_cell_ids <- str_remove(path_file(phal_files), regex("-Phal\\.csv$", ignore_case = TRUE))

CONDITION_CELL_IDS <- list(
  WT     = str_sort(all_cell_ids[str_detect(all_cell_ids, "^[0-9]+$")], numeric = TRUE),
  Mutant = str_sort(all_cell_ids[str_detect(all_cell_ids, "^[0-9]+b$")], numeric = TRUE)
)

# Confirm each cell_id's other 3 companion files exist too (Wave, Arp, CellBackground); drop with a
#   warning if any are missing, rather than failing partway through normalization.
check_complete_cell_ids <- function(cell_ids, input_dir) {
  keep <- map_lgl(cell_ids, function(cell_id) {
    required <- paste0(cell_id, c("-Wave.csv", "-Arp.csv", "-CellBackground.csv"))
    all_present <- all(file_exists(path(input_dir, required)))
    if (!all_present) warning("Dataset '", cell_id, "' is missing one or more companion files - skipping.")
    all_present
  })
  cell_ids[keep]
}

CONDITION_CELL_IDS <- map(CONDITION_CELL_IDS, check_complete_cell_ids, input_dir = input_dir)

message("Found ", length(CONDITION_CELL_IDS$WT), " WT dataset(s) and ",
        length(CONDITION_CELL_IDS$Mutant), " Mutant dataset(s).")


# ---- 2. Normalize Datasets ----

## ---- 2.1 Helper Function to Normalize One Dataset ----
normalize_dataset <- function(cell_id, input_dir) {
  background <- read.csv(path(input_dir, paste0(cell_id, "-CellBackground.csv")), header = TRUE, row.names = 1)
  raw_stains <- list(
    phal = read.csv(path(input_dir, paste0(cell_id, "-Phal.csv")), header = TRUE, row.names = 1),
    wave = read.csv(path(input_dir, paste0(cell_id, "-Wave.csv")), header = TRUE, row.names = 1),
    arp  = read.csv(path(input_dir, paste0(cell_id, "-Arp.csv")),  header = TRUE, row.names = 1)
  )
  
  # Normalize each stain: (raw - background) / cell mean intensity, rows/column looked up in
  #   STAIN_ROWS
  normalized <- map(STAIN_ROWS$stain, function(s) {
    row_info    <- STAIN_ROWS %>% filter(stain == s)
    mean_value  <- background[row_info$cell_mean_row, 3]
    back_value  <- background[row_info$background_row, 3]
    (raw_stains[[s]] - back_value) / mean_value
  })
  names(normalized) <- STAIN_ROWS$stain
  
  normalized
}

## ---- 2.2 Normalize All Datasets for Each Condition ----
normalize_condition <- function(cell_ids, input_dir) {
  result <- map(cell_ids, normalize_dataset, input_dir = input_dir)
  names(result) <- paste0("dataset_", cell_ids)
  result
}

all_norm <- map(CONDITION_CELL_IDS, normalize_condition, input_dir = input_dir)
all_norm_WT     <- all_norm$WT
all_norm_Mutant <- all_norm$Mutant


# ---- 3. Build Long-Format Summary Data ----

## ---- 3.1 Helper Function to Build Long-Format Data for One Condition ----
create_long_df <- function(all_norm, condition_name) {
  long_list <- list()
  
  for (stain in STAIN_ROWS$stain) {
    stain_combined <- do.call(cbind, map(all_norm, ~ .x[[stain]]))
    
    df <- as.data.frame(stain_combined)
    df$distance  <- as.numeric(rownames(df))  # make distance numeric
    df$mean      <- rowMeans(stain_combined)
    df$se        <- apply(stain_combined, 1, function(x) sd(x) / sqrt(length(x)))
    df$stain     <- stain
    df$condition <- condition_name
    
    long_list[[stain]] <- df
  }
  
  bind_rows(long_list)
}

## ---- 3.2 Build and Export Per-Condition Long-Format Data ----
df_WT     <- create_long_df(all_norm_WT, "WT")
df_Mutant <- create_long_df(all_norm_Mutant, "Mutant")

write_csv(df_WT, path(output_dir, "df_WT.csv"))
write_csv(df_Mutant, path(output_dir, "df_Mutant.csv"))

## ---- 3.3 Combine Conditions ----
df_all <- bind_rows(df_WT, df_Mutant)


# ---- 4. Plot Each Stain, Comparing Conditions ----

## ---- 4.1 Helper Function to Build One Stain's Comparison Plot ----
plot_stain_conditions <- function(df_all, stain_name, y_label) {
  df_plot <- df_all %>% filter(stain == stain_name)
  
  ggplot(df_plot, aes(x = distance, y = mean, group = condition, color = condition, fill = condition)) +
    geom_line(linewidth = 1.1) +
    geom_ribbon(aes(ymin = mean - se, ymax = mean + se), alpha = 0.3, color = NA) +
    theme_bw() +
    labs(x = "Distance to leading edge (µm)", y = y_label, color = "Condition", fill = "Condition") +
    scale_x_continuous(
      breaks = seq(0, X_AXIS_MAX, by = X_AXIS_BREAK),
      limits = c(0, X_AXIS_MAX + 0.02)
    ) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

## ---- 4.2 Generate and Print Plots ----
stain_plots <- map(STAIN_ROWS$stain, function(s) {
  plot_stain_conditions(df_all, s, STAIN_Y_LABELS[[s]])
})
names(stain_plots) <- STAIN_ROWS$stain

iwalk(stain_plots, ~ print(.x))


# ---- N. Export Results ----
iwalk(stain_plots, function(p, stain_name) {
  out_file <- path(output_dir, paste0(str_to_title(stain_name), "_plot.pdf"))
  ggsave(out_file, p, width = 6, height = 4, units = "in")
  message("Saved: ", out_file)
})

message("\nDone. Normalized CSVs and stain comparison plots written to: ", output_dir)