# Rscript R/03_compare.R [--test] [--smooth-gam]   compares every finished scenario against "full"
suppressMessages({library(terra); library(dplyr); library(tidyr); library(ggplot2)})

test   <- "--test" %in% commandArgs(TRUE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root   <- normalizePath(file.path(dirname(script), ".."))
smooth <- "--smooth-gam" %in% commandArgs(TRUE)
base   <- file.path(root, paste0("outputs", if (smooth) "_smoothgam", if (test) "_test"))
out    <- file.path(base, "comparison"); dir.create(out, showWarnings = FALSE, recursive = TRUE)

scen <- c("full", "nofarm", "nofarm_vif")
scen <- scen[file.exists(file.path(base, scen, "results/sessionInfo.txt"))]
if (!"full" %in% scen || length(scen) < 2) stop("Need a finished 'full' run and at least one other.")
get_csv <- function(file) bind_rows(lapply(setNames(scen, scen), function(s)
  read.csv(file.path(base, s, "results", file))), .id = "scenario")

write.csv(get_csv("eval_ensemble.csv"), file.path(out, "eval_ensemble.csv"), row.names = FALSE)
evals <- get_csv("eval_models.csv") %>% group_by(scenario, algo, metric.eval) %>%
  summarise(mean_validation = mean(validation, na.rm = TRUE),
            sd_validation = sd(validation, na.rm = TRUE), .groups = "drop")
write.csv(evals, file.path(out, "eval_by_algorithm.csv"), row.names = FALSE)

vi <- get_csv("variable_importance.csv")
write.csv(vi %>% select(scenario, algo, expl.var, rel_VI_pct) %>%
            pivot_wider(names_from = scenario, values_from = rel_VI_pct),
          file.path(out, "relative_VI.csv"), row.names = FALSE)
p <- vi %>% filter(algo == "EMwmeanByTSS_ensemble") %>%
  ggplot(aes(reorder(expl.var, rel_VI_pct), rel_VI_pct, fill = scenario)) +
  geom_col(position = position_dodge2(preserve = "single")) + coord_flip() +
  labs(x = NULL, y = "Relative importance (%)") + theme_minimal(base_size = 12)
ggsave(file.path(out, "ensemble_VI.png"), p, width = 8, height = 6, dpi = 300)

maps <- lapply(setNames(scen, scen), function(s)
  rast(file.path(base, s, "results/suitability_EMwmeanByTSS.tif")))
area <- cellSize(maps$full, unit = "km")
total <- function(mask) global(area * mask, "sum", na.rm = TRUE)[[1]]
stats <- bind_rows(lapply(setdiff(scen, "full"), function(s) {
  a <- maps$full; b <- maps[[s]]
  diff <- b - a
  writeRaster(diff, file.path(out, paste0("difference_", s, "_minus_full.tif")), overwrite = TRUE)
  png(file.path(out, paste0("difference_", s, "_minus_full.png")), 1800, 1600, res = 200)
  plot(diff, col = hcl.colors(101, "Blue-Red 3"), range = c(-1000, 1000), main = paste(s, "minus full"))
  dev.off()
  set.seed(1)
  xy <- na.omit(spatSample(c(a, b), 100000, na.rm = TRUE))
  pa <- a / global(a, "sum", na.rm = TRUE)[[1]]
  pb <- b / global(b, "sum", na.rm = TRUE)[[1]]
  res <- data.frame(scenario = s,
    pearson = cor(xy[[1]], xy[[2]]), spearman = cor(xy[[1]], xy[[2]], method = "spearman"),
    schoeners_D = 1 - 0.5 * global(abs(pa - pb), "sum", na.rm = TRUE)[[1]],
    mean_abs_diff = global(abs(diff), "mean", na.rm = TRUE)[[1]])
  for (t in c(500, 750)) {
    res[[paste0("km2_over", t, "_full")]] <- total(a > t)
    res[[paste0("km2_over", t, "_new")]]  <- total(b > t)
    res[[paste0("jaccard_over", t)]]      <- total(a > t & b > t) / total(a > t | b > t)
  }
  res
}))
write.csv(stats, file.path(out, "map_agreement.csv"), row.names = FALSE)
print(stats)
cat("Comparison written to", out, "\n")
