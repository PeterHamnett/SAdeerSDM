# rerun ensemble for GAHFNY (Mt Lofty Ranges) to generate TSS weighted mean VI scores
# extract algorithm specific VI scores and unweighted mean for all algos
# combine all into a single table, save as a CSV.
# plot in combined plot

# to bypass rerunning the ensemble, you can load the saved ensemble object and extract VI directly.
#load("/Users/hamn0008/Documents/Local_R/DeerSDM_local_regional/MtLoftyRanges/outputs/deer/deer.Ensemble.models.out.VI.RData")
#vi_em <- get_variables_importance(BiomodEM_vi)

rm(list = ls()); gc()
library(biomod2)
library(dplyr)
library(ggplot2)

setwd("/Users/hamn0008/Documents/Local_R/DeerSDM_local_regional/MtLoftyRanges/outputs")
out_dir <- "/Users/hamn0008/Documents/Local_R/DeerSDM_local_regional/MtLoftyRanges/outputs"

# ---- load original models.out object ----
nm <- load("deer/deer.AllModels.models.out")
bm_raw <- get(nm)
bm_mod <- unserialize(serialize(bm_raw, NULL))

# ---- data.type: only patch if missing/invalid (confirm actual status via pre-check for GAHFNY) ----
if (!("data.type" %in% slotNames(bm_mod)) || is.na(bm_mod@data.type) || bm_mod@data.type == "") {
  attr(bm_mod, "data.type") <- "binary"
  cat("data.type was missing/invalid - patched to 'binary'\n")
} else {
  cat("data.type already set to:", bm_mod@data.type, "- leaving as is\n")
}

print(class(bm_mod))
print(bm_mod@data.type)

# ---- patch MAXENT options: backfill any args missing for this version ----
# Confirm via pre-check which args GAHFNY is actually missing before running -
# the loop only adds what's actually missing via setdiff(), so it's safe to
# run this full backfill list regardless of how many args are missing.
default_new_maxent_args <- list(
  initial_heap_size    = NULL,
  max_heap_size        = NULL,
  togglelayerselected   = NULL,
  maximumbackground     = 10000,
  maximumiterations     = 500,
  convergencethreshold  = 0.00005,
  autofeature           = TRUE,
  jackknife             = FALSE,
  writeclampgrid        = FALSE,
  writemess             = FALSE,
  logfile               = "maxent.log",
  verbose               = FALSE
)

maxent_idx <- which(bm_mod@models.options@val@models == "MAXENT.binary.MAXENT.MAXENT")

for (ds in names(bm_mod@models.options@val@options[[maxent_idx]]@args.values)) {
  current <- bm_mod@models.options@val@options[[maxent_idx]]@args.values[[ds]]
  missing_names <- setdiff(names(default_new_maxent_args), names(current))
  if (length(missing_names) > 0) {
    current[missing_names] <- default_new_maxent_args[missing_names]
    bm_mod@models.options@val@options[[maxent_idx]]@args.values[[ds]] <- current
  }
}

setdiff(names(default_new_maxent_args),
        names(bm_mod@models.options@val@options[[maxent_idx]]@args.values[[1]]))

# ---- also patch the on-disk options file ----
opt_link <- bm_mod@models.options@link
saved_name <- load(opt_link)
saved_obj <- get(saved_name)

file.copy(opt_link, paste0(opt_link, ".bak_", format(Sys.time(), "%Y%m%d_%H%M%S")))

maxent_idx_disk <- which(saved_obj@models == "MAXENT.binary.MAXENT.MAXENT")

for (ds in names(saved_obj@options[[maxent_idx_disk]]@args.values)) {
  current <- saved_obj@options[[maxent_idx_disk]]@args.values[[ds]]
  missing_names <- setdiff(names(default_new_maxent_args), names(current))
  if (length(missing_names) > 0) {
    current[missing_names] <- default_new_maxent_args[missing_names]
    saved_obj@options[[maxent_idx_disk]]@args.values[[ds]] <- current
  }
}

setdiff(names(default_new_maxent_args),
        names(saved_obj@options[[maxent_idx_disk]]@args.values[[1]]))

assign(saved_name, saved_obj)
save(list = saved_name, file = opt_link)

# ---- also patch each individual MAXENT model file ----
maxent_model_files <- list.files(
  file.path(bm_mod@dir.name, bm_mod@sp.name, "models", bm_mod@modeling.id),
  pattern = "MAXENT$", full.names = TRUE  # $ anchor excludes the _outputs folders
)
print(maxent_model_files)  # sanity check - confirm expected number of paths for GAHFNY's PA design

for (mp in maxent_model_files) {
  nm3 <- load(mp)
  obj3 <- get(nm3)

  file.copy(mp, paste0(mp, ".bak_", format(Sys.time(), "%Y%m%d_%H%M%S")))

  for (ds in names(obj3@model_options@args.values)) {
    current <- obj3@model_options@args.values[[ds]]
    missing_names <- setdiff(names(default_new_maxent_args), names(current))
    if (length(missing_names) > 0) {
      current[missing_names] <- default_new_maxent_args[missing_names]
      obj3@model_options@args.values[[ds]] <- current
    }
  }

  assign(nm3, obj3)
  save(list = nm3, file = mp)
  cat("Patched:", mp, "\n")
}

mods.use <- get_built_models(bm_mod)
length(mods.use)

# ---- build vi_by_model from base models (self-contained, no session carry-over needed) ----
# 1) Pull variable importance from existing base model output
vi_df <- get_variables_importance(bm_mod)

# 2) Average permutation reps within each model-variable
vi_by_model <- vi_df %>%
  group_by(full.name, PA, run, algo, expl.var) %>%
  summarise(VI = mean(var.imp, na.rm = TRUE), .groups = "drop")

# ---- ensemble rerun with VI (EMwmean by TSS only) ----
BiomodEM_vi <- BIOMOD_EnsembleModeling(
  bm.mod               = bm_mod,
  models.chosen        = mods.use,
  em.by                = "all",
  em.algo              = "EMwmean",
  metric.select        = "TSS",
  metric.select.thresh = 0.7,
  metric.eval          = "TSS",
  EMci.alpha           = 0.05,
  EMwmean.decay        = "proportional",
  var.import           = 2
)

# Extract ensemble VI
vi_em <- get_variables_importance(BiomodEM_vi)
head(vi_em)
vi_em

vi_em_summary <- vi_em %>%
  group_by(expl.var) %>%
  summarise(
    algo = "EMweightedByTSS",
    mean_VI = mean(var.imp, na.rm = TRUE),
    sd_VI   = sd(var.imp, na.rm = TRUE),
    n_perm  = n(),
    .groups = "drop"
  ) %>%
  arrange(desc(mean_VI))

vi_em_summary

# =========================
# COMBINE VI SUMMARIES
# (algo-specific + all-model unweighted + true ensemble)
# =========================

# A) Base models: algorithm-specific
vi_algo <- vi_by_model %>%
  group_by(algo, expl.var) %>%
  summarise(
    n_models = n_distinct(full.name),
    mean_VI  = mean(VI, na.rm = TRUE),
    sd_VI    = sd(VI, na.rm = TRUE),
    .groups  = "drop"
  ) %>%
  mutate(source = "base_algo")

# B) Base models: unweighted across all algorithms
vi_unweighted <- vi_by_model %>%
  group_by(expl.var) %>%
  summarise(
    n_models = n_distinct(full.name),
    mean_VI  = mean(VI, na.rm = TRUE),
    sd_VI    = sd(VI, na.rm = TRUE),
    .groups  = "drop"
  ) %>%
  mutate(
    algo   = "ALL_unweighted",
    source = "base_summary"
  )

# C) Ensemble VI summary (true ensemble from BIOMOD_EnsembleModeling var.import)
vi_ensemble <- vi_em %>%
  group_by(expl.var) %>%
  summarise(
    n_models = n_distinct(full.name),   # usually 1 ensemble model
    mean_VI  = mean(var.imp, na.rm = TRUE),
    sd_VI    = sd(var.imp, na.rm = TRUE),
    .groups  = "drop"
  ) %>%
  mutate(
    algo   = "EMwmeanByTSS_ensemble",
    source = "ensemble"
  )

# D) Combine all
vi_combined <- bind_rows(
  vi_algo,
  vi_unweighted,
  vi_ensemble
) %>%
  mutate(
    sd_VI = ifelse(is.na(sd_VI), 0, sd_VI)
  )

# E) Relative importance within each algo/series
vi_combined <- vi_combined %>%
  group_by(algo) %>%
  mutate(
    rel_VI     = mean_VI / sum(mean_VI, na.rm = TRUE),
    rel_VI_pct = 100 * rel_VI
  ) %>%
  ungroup()

# F) Save
write.csv(
  vi_combined,
  file.path(out_dir, "GAHFNY_deer_VI_combined_algo_unweighted_ensemble.csv"),
  row.names = FALSE
)

# quick inspect
vi_combined %>% arrange(algo, desc(mean_VI)) %>% print(n = 200)

##### Save the updated ensemble object, patched MAXENT models for future use.

# 1) Save updated BIOMOD.models.out object (the patched one you used)
save(
  bm_mod,
  file = "/Users/hamn0008/Documents/Local_R/DeerSDM_local_regional/MtLoftyRanges/outputs/deer/deer.AllModels.models.out.patched.RData"
)

# 2) Save ensemble object with true ensemble VI
save(
  BiomodEM_vi,
  file = "/Users/hamn0008/Documents/Local_R/DeerSDM_local_regional/MtLoftyRanges/outputs/deer/deer.Ensemble.models.out.VI.RData"
)

# 3) Save extracted VI tables too for redundancy.
write.csv(
  vi_em,
  "/Users/hamn0008/Documents/Local_R/DeerSDM_local_regional/MtLoftyRanges/outputs/GAHFNY_deer_ensemble_VI_raw.csv",
  row.names = FALSE
)

writeLines(capture.output(sessionInfo()),
           "/Users/hamn0008/Documents/Local_R/DeerSDM_local_regional/MtLoftyRanges/outputs/GAHFNY_sessionInfo.txt")

### produce VI plots
library(dplyr)
library(ggplot2)

# option 1: all algorithms grouped by variable. Looks busy.
# note, no SDs as these plots show relative importance, not absolute VI values.

# Order variables by ensemble relative importance (largest at top)
var_order <- vi_combined %>%
  filter(algo == "EMwmeanByTSS_ensemble") %>%
  arrange(rel_VI_pct) %>%   # ascending; largest appears at top after coord_flip
  pull(expl.var)

plot_df <- vi_combined %>%   # keep per-algo + ensemble + unweighted mean
  mutate(
    expl.var = factor(expl.var, levels = var_order)
  )

p_rel <- ggplot(plot_df, aes(x = expl.var, y = rel_VI_pct, fill = algo)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.72) +
  coord_flip() +
  labs(
    title = "Relative variable importance by algorithm (Mt Lofty Ranges / GAHFNY)",
    subtitle = "Variables ranked by ensemble importance",
    x = "Variable",
    y = "Relative importance (%)",
    fill = "Algorithm"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )
print(p_rel)

ggsave(
  file.path(out_dir, "GAHFNY_deer_relative_VI_grouped_ranked_by_ensemble.png"),
  p_rel, width = 12, height = 8, dpi = 300
)

# option 2: faceted with one plot per algorithm, including ensemble and unweighted mean. Easier to read.
p_rel_fac <- ggplot(plot_df, aes(x = expl.var, y = rel_VI_pct, fill = algo)) +
  geom_col(width = 0.72, show.legend = FALSE) +
  coord_flip() +
  facet_wrap(~ algo, nrow = 2) +
  labs(
    title = "Relative variable importance by algorithm (Mt Lofty Ranges / GAHFNY)",
    subtitle = "Variables ranked by ensemble importance",
    x = "Variable",
    y = "Relative importance (%)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold")
  )
print(p_rel_fac)

ggsave(
  file.path(out_dir, "GAHFNY_deer_relative_VI_facted_ranked_by_ensemble.png"),
  p_rel_fac, width = 12, height = 8, dpi = 300
)
