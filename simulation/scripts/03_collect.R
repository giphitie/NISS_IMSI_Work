# =============================================================================
#  03_collect.R  --  gather the finished scenarios of one run into results/<RUN>/
#
#  Use:  Rscript scripts/03_collect.R RUN        (RUN = main, dmlsy, smalleffect or dmlcheck)
#  In:   runs/<RUN>/cells/cell_XXX.rds  (from scripts/02_run_laptop.R or cluster/submit.sh)
#  Out:  results/<RUN>/
#          estimates_statewide.csv.gz  one row per replication x statewide estimator version
#          estimates_county.csv.gz     one row per replication x county x county estimator
#                                      (large; not in the GitHub repository, see README)
#          summary_statewide.csv       bias, SD, rejection rate, coverage per scenario and version
#          cell_timings.csv            minutes per scenario
#        main run only: county summaries, treatment-model diagnostics, SE checks, quick figures
#  Columns: cell, setting, K (counties), Tm (months), dep (dependence setting), shape (effect),
#           key (estimator version), rep, est, se, lo, hi (95% interval), truth (true value), ...
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
if (!exists("run", inherits = FALSE)) run <- if (length(args)) args[1] else "main"
if (!file.exists("R/sim_core.R")) stop("Run from the simulation folder.")
base <- sub("_fast$", "", run)                 # "main_fast" etc. = a FAST test of run "main"
source("R/runs.R"); def <- load_run(base)
suppressPackageStartupMessages(source("R/plots.R"))
OUT <- file.path("results", run); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
options(width = 200)
if (exists("estimates_in", inherits = FALSE)) {   # only when re-collecting saved estimates
  raw <- estimates_in
} else {
  files <- list.files(file.path("runs", run, "cells"), "^cell_\\d+\\.rds$", full.names = TRUE)
  if (!length(files)) stop("No finished cells in runs/", run, "/cells/")
  miss <- setdiff(def$cells(), as.integer(gsub("\\D", "", basename(files))))
  if (length(miss)) cat(sprintf("Note: %d of %d cells not (yet) run\n", length(miss), length(def$cells())))
  obj <- lapply(files, readRDS)
  raw <- bind_rows(lapply(obj, `[[`, "results"))
  write_csv(bind_rows(lapply(obj, function(o) data.frame(cell = o$cell, reps = o$reps, minutes = o$seconds / 60, cores = o$cores))),
            file.path(OUT, "cell_timings.csv"))
}
cat(sprintf("%d cells, %d estimates, %d failed fits\n", length(unique(raw$cell)), nrow(raw), sum(is.na(raw$est))))

if (base == "dmlcheck") {               # statewide only; six DML control sets, noisy and noise-free data
  data.table::fwrite(raw, file.path(OUT, "estimates_statewide.csv.gz"))
  write_csv(dc_summarise(raw), file.path(OUT, "summary_statewide.csv"))
} else {
  data.table::fwrite(raw[raw$level == "state", ], file.path(OUT, "estimates_statewide.csv.gz"))
  data.table::fwrite(raw[raw$level == "county", ], file.path(OUT, "estimates_county.csv.gz"))
  s <- summarise_state(raw); write_csv(s, file.path(OUT, "summary_statewide.csv"))
  print(as.data.frame(s |> filter(dep == "wv_realistic", K == 19, Tm == 49) |>
                        select(key, shape, truth, rel_bias, rejection, coverage)), digits = 3)
}

if (base == "main") {                   # extra tables and quick-look figures of the main run
  save_table(summarise_county(raw), OUT, "summary_county")
  save_table(county_metrics(raw), OUT, "county_metrics")        # false alarms, power, coverage per county method
  dg <- raw |> filter(level == "state", !is.na(d_r2)) |> group_by(key, setting, dep, shape) |>
    summarise(d_r2 = mean(d_r2), d_between = mean(d_between), sd_d_between = sd(d_between), .groups = "drop")
  save_table(dg, OUT, "treatment_diagnostics")                  # R^2 of the treatment model; between-month share
  ck <- raw |> filter(level == "state", key %in% c("DML", "CF")) |> group_by(key) |>
    summarise(min_a = min(chk_a, na.rm = TRUE), max_a = max(chk_a, na.rm = TRUE),
              min_b = min(chk_b, na.rm = TRUE), max_b = max(chk_b, na.rm = TRUE))
  save_table(ck, OUT, "se_formula_checks")                      # DML: chk_a/chk_b ~ 1; CF: chk_a ~ 0, chk_b ~ 1
  save_plot(plot_effect_maps("alpha"), OUT, "map_alpha", 11, 6.5)   # Supplement figure: county jump effects
  save_plot(plot_effect_maps("beta"), OUT, "map_beta", 11, 6.5)
}
cat("\nResults in", normalizePath(OUT), "\n")
