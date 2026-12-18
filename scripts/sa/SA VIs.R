# rerun ensemble for SA to generate TSS weighted mean VI scores
# extract algorithm specific VI scores and unweighted mean for all algos
# combine all into a single table, save as a CSV.
# plot in combined plot

# to bypass rerunning the ensemble, you can load the saved ensemble object and extract VI directly.

#vi_em <- get_variables_importance(BiomodEM_vi)


rm(list = ls()); gc()
source("scripts/config.R")
library(biomod2)
setwd(OUT_SA)
out_dir <- file.path(OUT_SA, "reports")
dir.create(out_dir, showWarnings = FALSE)

# ---- load original models.out object ----
nm <- load("deer/deer.AllModels.models.out")
bm_raw <- get(nm)

# deep copy (kept from your original script, harmless but not what fixes the error)
bm_mod <- unserialize(serialize(bm_raw, NULL))

# ---- reconcile old S4 object against current biomod2 class definition ----
# S4 slots are implemented as R attributes under the hood. The object was
# saved under an older biomod2 version whose BIOMOD.models.out class didn't
# have a data.type slot, so the attribute is simply missing. updateObject()
# would normally handle this, but isn't exported in this R/methods setup, so
# add the attribute directly instead. Deer SDMs = presence/pseudo-absence -> "binary"
attr(bm_mod, "data.type") <- "binary"

# confirm the slot now exists
print("data.type" %in% slotNames(bm_mod))   # should be TRUE

# ---- checks ----
print(class(bm_mod))
print(slotNames(bm_mod))
print(bm_mod@data.type)

# ---- patch MAXENT options: backfill args added in later biomod2 versions ----
# bm_mod was fit before biomod2 added these 12 MAXENT parameters, so they're
# absent from args.values entirely (not just unset). Backfill with the
# current package's documented defaults (see ?bm_ModelingOptions), for every
# dataset/run entry, without touching any of your existing 18 stored values.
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

# confirm the patch worked (should print an empty character(0) if nothing missing)
setdiff(names(default_new_maxent_args),
        names(bm_mod@models.options@val@options[[maxent_idx]]@args.values[[1]]))

# ---- also patch the on-disk options file ----
# Some internal biomod2 projection steps reload models.options from the
# linked file directly rather than using bm_mod@models.options@val, so the
# in-memory patch above alone isn't enough. Confirmed the disk copy is also
# missing the same 12 args, so patch and overwrite it the same way.
opt_link <- bm_mod@models.options@link
saved_name <- load(opt_link)
saved_obj <- get(saved_name)

# backup the original file before overwriting, just in case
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

# confirm disk patch worked
setdiff(names(default_new_maxent_args),
        names(saved_obj@options[[maxent_idx_disk]]@args.values[[1]]))

# re-save under the same object name and file path so any internal reload picks it up
assign(saved_name, saved_obj)
save(list = saved_name, file = opt_link)

# ---- also patch each individual MAXENT model file ----
# Each fitted MAXENT model is saved as its own MAXENT_biomod2_model object
# (e.g. deer_PA1_RUN1_MAXENT), with its own embedded @model_options slot
# separate from both locations patched above. This is what's actually read
# when BIOMOD_EnsembleModeling() needs a fresh projection for ensemble
# merging, so it needs the same backfill.
maxent_model_files <- list.files(
  file.path(bm_mod@dir.name, bm_mod@sp.name, "models", bm_mod@modeling.id),
  pattern = "MAXENT$", full.names = TRUE  # $ anchor excludes the _outputs folders
)
print(maxent_model_files)  # sanity check - should be exactly 13 paths, no "_outputs" entries

for (mp in maxent_model_files) {
  nm3 <- load(mp)
  obj3 <- get(nm3)
  
  # backup before overwriting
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

# ---- variable importance of the individual (base) models ----
library(dplyr)
vi_df <- get_variables_importance(bm_mod)

# average the permutation replicates within each model-variable combination
vi_by_model <- vi_df %>%
  group_by(full.name, PA, run, algo, expl.var) %>%
  summarise(VI = mean(var.imp, na.rm = TRUE), .groups = "drop")

# ---- ensemble rerun with VI ----
BiomodEM_vi <- BIOMOD_EnsembleModeling(
  bm.mod               = bm_mod,
  models.chosen        = mods.use,
  em.by                = "all",
  em.algo              = "EMwmean",
  metric.select        = "TSS",
  metric.select.thresh =  0.7,
  metric.eval          =  "TSS",
  EMci.alpha           = 0.05,
  EMwmean.decay        = "proportional",
  var.import           = 2
)

# Extract ensemble VI
vi_em <- get_variables_importance(BiomodEM_vi)
head(vi_em)
vi_em
library(dplyr)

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

library(dplyr)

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
# uses vi_em from: vi_em <- get_variables_importance(BiomodEM_vi)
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
  file.path(out_dir, "SA_deer_VI_combined_algo_unweighted_ensemble.csv"),
  row.names = FALSE
)

# quick inspect
vi_combined %>% arrange(algo, desc(mean_VI)) %>% print(n = 200)

##### Save the updated ensemble object, patched MAXENT models for future use.

# 1) Save updated BIOMOD.models.out object (the patched one you used)
save(
  bm_mod,
  file = file.path(OUT_SA, "deer", "deer.AllModels.models.out.patched.RData")
)

# 2) Save ensemble object with true ensemble VI
save(
  BiomodEM_vi,
  file = file.path(OUT_SA, "deer", "deer.Ensemble.models.out.VI.RData")
)

# 3) Save extracted VI tables too for redundancy.
write.csv(
  vi_em,
  file.path(out_dir, "SA_deer_ensemble_VI_raw.csv"),
  row.names = FALSE
)

writeLines(capture.output(sessionInfo()),
           file.path(out_dir, "SA_sessionInfo.txt"))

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
    title = "Relative variable importance by algorithm",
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
  file.path(out_dir, "SA_deer_relative_VI_grouped_ranked_by_ensemble.png"),
  p_rel, width = 12, height = 8, dpi = 300
)

# option 2: facted with one plot per algorithm, including ensemble and unweighted mean. Easier to read.

# Order variables by ensemble relative importance (largest at top)
p_rel_fac <- ggplot(plot_df, aes(x = expl.var, y = rel_VI_pct, fill = algo)) +
  geom_col(width = 0.72, show.legend = FALSE) +
  coord_flip() +
  facet_wrap(~ algo, nrow = 2) +
  labs(
    title = "Relative variable importance by algorithm",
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
  file.path(out_dir, "SA_deer_relative_VI_facted_ranked_by_ensemble.png"),
  p_rel_fac, width = 12, height = 8, dpi = 300
)
