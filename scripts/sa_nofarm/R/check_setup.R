# Rscript R/check_setup.R            report only
# Rscript R/check_setup.R --install  also install missing packages
install <- "--install" %in% commandArgs(TRUE)
script  <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root    <- normalizePath(file.path(dirname(script), ".."))
repo    <- "https://cloud.r-project.org"

pkgs <- c("terra", "randomForest", "gbm", "mgcv", "dplyr", "tidyr", "ggplot2", "doParallel", "remotes")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) && install) install.packages(missing, repos = repo)

want <- "4.3.4.6"
have <- if (requireNamespace("biomod2", quietly = TRUE)) as.character(packageVersion("biomod2")) else "not installed"
if (have == "not installed" && install) {
  remotes::install_version("biomod2", version = "4.3-4-6", repos = repo, upgrade = "never")
  have <- as.character(packageVersion("biomod2"))
}

missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
cat("\nR:", R.version.string, "\n")
cat("biomod2:", have, "(this project was set up with", want, ")\n")
cat("Missing packages:", if (length(missing)) paste(missing, collapse = ", ") else "none", "\n")
cat("Java:", if (nzchar(Sys.which("java")) && system("java -version", ignore.stdout = TRUE, ignore.stderr = TRUE) == 0)
  "found" else "NOT FOUND (needed for MaxEnt)", "\n")
for (f in c("inputs/training_data.rds", "inputs/predictors.tif", "maxent/maxent.jar"))
  cat(f, ":", if (file.exists(file.path(root, f))) "ok" else "MISSING", "\n")
