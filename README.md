# Effort–pain choice study

Analysis and figure code for a study of choices between cognitive effort (N-back) and thermal pain, extending the paradigm of [Vogel et al. (2020)](https://doi.org/10.7554/eLife.59410).

The scripts are grouped below by analysis step. They retain the model specifications and variable names used in the study.

## Analysis scripts

| Script | Analysis |
| --- | --- |
| `01_Nback_performance.R` | N-back accuracy and its relationship to choices. |
| `02_Choice_behavior.R` | Mixed-effects models of effort–pain choices. |
| `03_SV_of_effort.R` | Comparison of subjective-value functions using N-back level. |
| `04_Individual_differences.R` | Trait moderation of choice behavior. |
| `05_Self_reported_ratings.R` | Trial-by-trial ratings and mixed-effects models. |
| `06_Trait_moderation_of_self_reports.R` | Trait moderation of subjective experience. |
| `07_SV_of_reported_effort.R` | Parabolic choice model using reported effort ratings. |
| `08_Reaction_time.R` | Choice reaction-time models. |

## Figures

The `Fig*.R` files reproduce the corresponding manuscript plots: choice behavior (Fig. 2), effort valuation (Fig. 3), self-reports (Figs. 5–6), trait moderation (Figs. 7–8), and reaction times (Figs. 9–10).

## Mouse-tracking supplements

| Script | Analysis |
| --- | --- |
| `S2_00_Velocity.R` | Trial-level movement velocity. |
| `S2_01_Trajectory_cleaning.R` | Normalize and quality-filter mouse trajectories. |
| `S2_02_Reaction_time_comparison.R` | Reaction times, trajectories, and AUC measures. |
| `S2_03_AUC_vs_RT.R` | Comparison of AUC and reaction-time models. |
| `S2_04_Segmentation.R` | Trajectory segmentation by thirds. |
| `S2_05_Segmentation_radius.R` | Radius-based sensitivity analysis. |
| `S2_06_Segmentation_path_length.R` | Path-length threshold sensitivity analysis. |

## Running the code

The analyses use R. Packages referenced across the scripts include `dplyr`, `readr`, `lme4`, `lmerTest`, `ggplot2`, `ggpubr`, `gridExtra`, `cowplot`, `scales`, `sjPlot`, `tidyr`, `broom.mixed`, `mousetrap`, `abind`, `boot`, `car`, and `MuMIn`.

The supplied scripts expect input files in the following locations relative to the repository root:

```text
Combined Data/alldata.csv
Combined Data/combined_data.csv
Combined Data/combined_data_N.csv
Combined Data/combined_data_AUC_RT.csv
Processed Data/*.csv
```

Not every script requires every file. `alldata.csv` is the input for the main choice, effort-valuation, self-report, and reaction-time analyses. The mouse-tracking scripts use the combined trajectory files and, where applicable, participant-level files in `Processed Data/`. The trajectory-cleaning script writes participant-level normalized files to `Normalized Data/`. **Participant data and upstream aggregation code are not included** in this release.

For example, once the relevant data are in place, run from a terminal:

```bash
Rscript scripts/02_Choice_behavior.R
Rscript scripts/03_SV_of_effort.R
Rscript scripts/05_Self_reported_ratings.R
Rscript scripts/Fig2_Choice_behavior.R
```

Other analysis and figure scripts can be run individually. Model output is written to `scripts/Results/` (with one individual-differences output in `Full_sample/Results/`) and plots to `scripts/Plots/`. Some mouse-tracking scripts also create derived files in `Combined Data/` or `Normalized Data/`.

**Coding note:** In `alldata.csv`, `nLevel` is coded 0–4 and `painLevel` 6–10. The subjective-value scripts recode these as 1–5 where needed.

## Reference

Vogel, T. A., Savelson, Z. M., Otto, A. R., & Roy, M. (2020). Forced choices reveal a trade-off between cognitive effort and physical pain. *eLife*, 9, e59410. https://doi.org/10.7554/eLife.59410