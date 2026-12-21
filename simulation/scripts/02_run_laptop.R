# =============================================================================
#  02_run_laptop.R  --  run the simulation on your own computer (Windows, macOS or Linux)
#
#  Gives the same numbers as the cluster (every replication has its own seed), so you can run
#  a few scenarios here and the rest elsewhere.  Progress is saved every CHUNK replications in
#  runs/<RUN>/partial/: if R stops, just run this file again and it carries on.
#  Finished scenarios go to runs/<RUN>/cells/, exactly as on the cluster; then run
#  scripts/03_collect.R.
#
#  How long?  One replication takes about 2 core-minutes at the study size (19 counties x 49 months)
#  and about 9 at the largest (55 x 120), for the main run (all 12 statewide versions + county fits).
#  So one study-size scenario with 200 replications is about 1 hour on 8 cores.  The whole study
#  (all four runs, 240 scenarios) took about 3,500 core-hours, so run a few scenarios here (see the
#  examples under KNOBS) and the full study on a cluster.  FAST = TRUE checks the code in minutes.
#
#  Use: open simulation.Rproj in RStudio (or setwd() to the simulation folder), set the
#  KNOBS, then source this file.
# =============================================================================
if (!file.exists("R/sim_core.R")) stop("Set the working folder to the simulation folder (open simulation.Rproj).")

# ==== KNOBS ======================================================================
RUN   <- "main"     # "main", "dmlsy", "smalleffect" or "dmlcheck" (see R/runs.R)
SCENARIOS <- 45     # scenario (cell) numbers, or NULL for every cell of the run.  Examples (main / dmlsy):
                    #   45 = WV-realistic, jump + slope, 19 counties x 49 months (the study size)
                    #   c(45, 50, 55, 60) = the same at the four panel sizes (main-text figure)
                    #   see CELLS in R/sim_core.R for the full list
REPS  <- 200        # replications per scenario (the paper uses 200)
CORES <- max(1, parallel::detectCores() - 1)
CHUNK <- 10         # replications per saved block
FAST  <- FALSE      # TRUE = small forests, for checking the code only (results not comparable)
# =================================================================================

source("R/runs.R"); def <- load_run(RUN)
if (FAST) use_fast_settings()
todo <- if (is.null(SCENARIOS)) def$cells() else SCENARIOS
stopifnot(all(todo %in% def$cells()))
id <- if (FAST) paste0(RUN, "_fast") else RUN           # fast runs never mix with real ones
part_dir <- file.path("runs", id, "partial"); dir.create(part_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path("runs", id, "cells"), recursive = TRUE, showWarnings = FALSE)

cl <- parallel::makeCluster(CORES)                       # PSOCK workers: also work on Windows
parallel::clusterCall(cl, function(dir, run, fast) {
  setwd(dir); suppressMessages({ source("R/runs.R"); def <<- load_run(run) })
  if (fast) use_fast_settings()
  CFG0 <<- CFG; NULL }, getwd(), RUN, FAST)
one_chunk <- function(j, reps, file) {                   # runs on a worker
  CFG <<- CFG0                                           # undo any per-cell setting of the previous cell
  res <- if (RUN == "dmlcheck") def$run(j, reps, 1, first = 1 %in% reps) else def$run(j, reps, 1)
  saveRDS(list(results = res, truths = attr(res, "truths")), file); file
}
parallel::clusterExport(cl, c("one_chunk", "RUN"))
cat(sprintf("Run %s: %d scenario(s), %d replications each, %d workers\n", id, length(todo), REPS, CORES))

tryCatch({
  for (j in todo) {
    out <- cell_file(id, j)
    if (file.exists(out)) { cat("cell", j, "already done\n"); next }
    t0 <- Sys.time()
    blocks <- split(seq_len(REPS), ceiling(seq_len(REPS) / CHUNK))
    files <- file.path(part_dir, sprintf("cell_%03d_reps_%03d.rds", j, vapply(blocks, min, 1)))
    left <- which(!file.exists(files))
    cat(sprintf("cell %d: %d of %d blocks to run\n", j, length(left), length(blocks)))
    if (length(left)) parallel::clusterApplyLB(cl, left, function(b, j, blocks, files) one_chunk(j, blocks[[b]], files[b]),
                                               j = j, blocks = blocks, files = files)
    parts <- lapply(files, readRDS)
    res <- dplyr::bind_rows(lapply(parts, `[[`, "results"))
    saveRDS(list(run = RUN, cell = j, reps = REPS, seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")),
                 cores = CORES, cfg = CFG, fast = FAST, truths = parts[[1]]$truths, results = res), out)
    cat(sprintf("cell %d saved (%d rows, %d failed fits, %.1f min)\n", j, nrow(res), sum(is.na(res$est)),
                as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
}, finally = parallel::stopCluster(cl))
cat("\nDone.  Next: Rscript scripts/03_collect.R", id, "\n")
