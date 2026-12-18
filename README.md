# SAdeerSDM

Species distribution models predicting feral deer habitat suitability in South Australia.

| Model | Extent | Script |
|---|---|---|
| A | South Australia (statewide) | `scripts/sa/DeerSDM26_local.R` |
| B | Limestone Coast Landscape Region | `scripts/lc/LCdeerSDM.R` |
| C | Green Adelaide, Hills and Fleurieu, and Northern and Yorke Landscape Regions (GAHFNY) | `scripts/mlr/MLRdeerSDM.R` |

The models are built with the `biomod2` R package from presence-only deer records (deer control
operations and opportunistic sightings) and randomly generated pseudo-absences. Each combines
random forest (RF), gradient boosting (GBM), generalised linear (GLM), generalised additive
(GAM, `mgcv`) and MaxEnt models.

Candidate predictors covered climate (annual precipitation, precipitation seasonality, maximum
and minimum temperature), topography (elevation, terrain ruggedness), soils (nitrogen,
phosphorus, bare soil, Prescott soil moisture index), woodland (proportion and edge density within
1.25 km, distance to woodland) and distance to registered deer farms.

The GAMs differ between models: those in Model A used linear terms only, while those in Models B
and C used smooth terms with `mgcv` default settings. See the comments in each model script.

## Contents

| Folder | Contents |
|---|---|
| `scripts/sa/`, `scripts/lc/`, `scripts/mlr/` | Model fitting and variable importance for each model |
| `scripts/shared/` | Response curves, summary tables and figures |
| `scripts/sa_nofarm/` | Sensitivity analysis omitting distance to deer farm |
| `results/` | Result tables behind the figures ([details](results/README.md)) |
| `data/` | Where to place input data ([details](data/README.md)) |

## Data availability

Deer location records, predictor layers (including distance to deer farm) and the training data
for the sensitivity analysis are available from the authors on request. The result tables are
included in `results/`.

## Requirements

- R (4.4.3 used) and Java
- `biomod2` (4.3-4-6 used for the variable importance scripts; the models were originally fitted
  with an earlier release, and those scripts update the saved objects so they load in the newer one)
- R packages: `adehabitatLT`, `caret`, `dismo`, `dplyr`, `flextable`, `foreach`, `gam`, `gbm`,
  `ggplot2`, `ggtext`, `maxnet`, `mda`, `mgcv`, `officer`, `patchwork`, `predicts`, `purrr`,
  `ragg`, `randomForest`, `raster`, `readr`, `rgbif`, `scales`, `sf`, `sp`, `stringr`, `terra`,
  `tidyr`, `tidyterra`, `tidyverse`, `usdm`, `xgboost`
- [MaxEnt](https://biodiversityinformatics.amnh.org/open_source/maxent/): place `maxent.jar` in a
  `maxent/` folder in the repository root

## Running

The main figures and the supplementary variable importance table can be rebuilt from the included
result tables without any input data.
Run every script from the repository root. For example:

```bash
Rscript scripts/shared/3x3_RC_plots_extended.R
```

```bash
Rscript scripts/shared/produce_VI_comparison_figures.R
```

```bash
Rscript "scripts/shared/Table S3 VI all algos.R"
```

Figures and tables are written to `outputs/figures/`.

Refitting the models needs the input data, takes many hours and writes tens of gigabytes to
`outputs/`. Run in this order:

1. Model fitting: `sa/DeerSDM26_local.R`, `lc/LCdeerSDM.R`, `mlr/MLRdeerSDM.R`
2. Response curves: `shared/recover_response_curves.R`
3. Variable importance: `sa/SA VIs.R`, `lc/LC_rerun_ensemble_with_VI.R`,
   `mlr/GAHFNY_rerun_ensemble_with_VI.R`
4. Statewide ensemble confidence intervals: `sa/rerun_SA_ensemble_with_CI.R`
5. Combined table: `shared/compile_VI_table.R`
6. Figures and tables: the other scripts in `shared/`

Pseudo-absences and model fitting involve random sampling, so a refit may not reproduce the
published values exactly.

## Sensitivity analysis: distance to deer farm

[`scripts/sa_nofarm/`](scripts/sa_nofarm/) refits Model A with and without distance to deer farm
and compares the results. See the [README](scripts/sa_nofarm/README.md) in that folder.

## Licence and citation

The code is released under the [MIT licence](LICENSE) and the result tables under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). To cite this repository, use
[`CITATION.cff`](CITATION.cff) (the "Cite this repository" button on GitHub).
