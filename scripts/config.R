# Folder locations used by every script. Edit here if your layout differs.
# All scripts must be started from the repository root.
ROOT <- normalizePath(getwd())
if (!file.exists(file.path(ROOT, "scripts", "config.R")))
  stop("Run this script from the repository root (the folder containing README.md).")

# Inputs (not in the repository; see data/README.md)
DATA_SA      <- file.path(ROOT, "data", "sa")
DATA_REG     <- file.path(ROOT, "data", "regional")
DATA_DERIVED <- file.path(ROOT, "data", "derived")
MAXENT_DIR   <- file.path(ROOT, "maxent")   # folder containing maxent.jar

# Fitted models and other run outputs (not in the repository)
OUT_SA  <- file.path(ROOT, "outputs", "sa")
OUT_LC  <- file.path(ROOT, "outputs", "lc")
OUT_MLR <- file.path(ROOT, "outputs", "mlr")
FIG_DIR <- file.path(ROOT, "outputs", "figures")

# Result tables (in the repository)
RESULTS_VI     <- file.path(ROOT, "results", "variable_importance")
RESULTS_EVAL   <- file.path(ROOT, "results", "evaluations")
RESULTS_CURVES <- file.path(ROOT, "results", "response_curves")

for (d in c(OUT_SA, OUT_LC, OUT_MLR, FIG_DIR))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
