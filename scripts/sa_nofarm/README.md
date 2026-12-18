# SDM sensitivity analysis: omitting distance to deer farm

Supplementary code that refits the South Australia-wide (Model A) deer species distribution
model (fitted by `../sa/DeerSDM26_local.R`) with and without distance to deer farm (`d2dfarm`), and compares model evaluation,
variable importance and predicted suitability.

| Scenario | Predictors |
|---|---|
| `full` | the original 11 predictors (control) |
| `nofarm` | the 11 without `d2dfarm` |
| `nofarm_vif` | `nofarm` plus `mintemp`, which passes VIF < 5 once `d2dfarm` is removed |

All scenarios reuse the presences, pseudo-absences and cross-validation splits of the original fit.

## Scripts

| Script | Purpose |
|---|---|
| `R/01_export_inputs.R` | Export training data and predictors from the original fitted model |
| `R/check_setup.R` | Check R, Java, packages and input files |
| `R/02_run_sdm.R` | Fit one scenario |
| `R/03_compare.R` | Compare finished scenarios against `full` |

## Inputs not included in this repository

- `inputs/training_data.rds` contains deer location records.
- `inputs/predictors.tif` is the predictor raster stack, including distance to deer farm.
- `maxent/maxent.jar` is third-party software; download it from the MaxEnt website.

The two input files are available from the authors on request. They can also be rebuilt with
`R/01_export_inputs.R` after the statewide model has been fitted (from this folder):

```bash
Rscript R/01_export_inputs.R
```

## Running

Requires R (4.4.3 used), `biomod2` 4.3-4-6 and Java. From this folder:

```bash
Rscript R/check_setup.R
```

```bash
Rscript R/02_run_sdm.R full
```

```bash
Rscript R/02_run_sdm.R nofarm
```

```bash
Rscript R/02_run_sdm.R nofarm_vif
```

```bash
Rscript R/03_compare.R
```

GAMs use linear terms by default, matching what the original South Australia run fitted.
Add `--smooth-gam` to `02_run_sdm.R` and `03_compare.R` to use smoothers instead.
