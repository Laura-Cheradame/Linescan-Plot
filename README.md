# Leading-Edge Linescan Analysis

Quantifies Phalloidin, WAVE complex, and Arp2/3 fluorescence intensity as a function of distance
to the leading edge, comparing WT and Mutant cells.

Cells are imaged, linescanned, and thresholded in FIJI to produce per-cell CSVs of raw intensity
vs. distance, which are then normalized and plotted in R.

## Pipeline overview

| Step | Tool | Purpose |
|------|------|---------|
| 1 | Linescan FIJI macro (not provided) | Selects ROIs along the leading edge and runs a multi-measure linescan per channel (Phalloidin, WAVE, Arp), producing per-distance raw intensity values |
| 2 | Thresholding FIJI macro (not provided) | Defines a whole-cell ROI and a background ROI per image, producing the mean cell and background intensity used for normalization |
| 3 | `Linescan_plot.R` | Normalizes each cell's per-distance intensity profile to its own background and mean cell intensity, then plots mean +/- SEM normalized fluorescence vs. distance to leading edge, comparing WT vs. Mutant, for each stain |

The two FIJI macros are run per image/cell in ImageJ/FIJI and are not included in this repo; only
their CSV outputs are consumed by the R script.

## Requirements

The R script must be run from within **RStudio**, since folder selection is interactive (via
`rstudioapi`). Required packages: tidyverse, fs, rstudioapi. All three are auto-installed the
first time the script is run if missing, so no manual setup step is required.

## Expected input files

For each cell, the FIJI macros should produce four CSVs, all sharing the same cell ID prefix:

```
<cell_id>-CellBackground.csv   # mean cell and background intensity per stain
<cell_id>-Phal.csv             # per-distance raw Phalloidin intensity
<cell_id>-Wave.csv             # per-distance raw WAVE intensity
<cell_id>-Arp.csv              # per-distance raw Arp intensity
```

The cell ID indicates genotype: WT cells are labeled `1`, `2`, `3`, etc.; Mutant cells are labeled
`1b`, `2b`, `3b`, etc. Cell IDs are auto-detected from
whichever `*-Phal.csv` files are present in the selected input folder, so any number of WT/Mutant
cells can be dropped in without editing the script. If a cell is missing one of its companion
files, it's skipped with a warning rather than stopping the whole run.

Row order in `*-CellBackground.csv` follows channel order (channel 1 = Phal, channel 2 = Wave,
channel 3 = Arp); which row holds the cell mean vs. background value for each stain is set in the
script's `STAIN_ROWS` table.

## Output

- `df_WT.csv`, `df_Mutant.csv` - long-format normalized data, one row per distance x cell x stain
- `Phal_plot.pdf`, `Wave_plot.pdf`, `Arp_plot.pdf` - mean +/- SEM normalized fluorescence vs.
  distance to leading edge, WT vs. Mutant, one plot per stain

Note: the leading edge itself is not at x = 0 on these plots - the linescan starts before the edge
for better visibility of the pre-edge signal.

## Notes

- All normalization is per-cell: each cell's intensity is normalized to its own background and
  mean cell intensity before being averaged across cells within a condition.
- No paths are hardcoded; the script prompts for the input and output folders interactively when
  run.
