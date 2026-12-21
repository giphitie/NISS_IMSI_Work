# One Slurm array task = one cell (scenario) of one run, all its replications spread over the task's cores.
# Usage (from the simulation folder):  Rscript cluster/run_cell.R RUN CELL REPS [OUT]
#   -> runs/OUT/cells/cell_XXX.rds   (RUN = main, dmlsy, smalleffect or dmlcheck, see R/runs.R; OUT defaults to RUN)
args <- commandArgs(trailingOnly = TRUE)
run <- args[1]; j <- as.integer(args[2]); R <- as.integer(args[3]); id <- if (length(args) > 3) args[4] else run
stopifnot(!is.na(j), !is.na(R), R >= 1)
source("R/runs.R"); def <- load_run(run)
fast <- identical(Sys.getenv("FAST"), "1"); if (fast) use_fast_settings()
stopifnot(j %in% def$cells())
out <- cell_file(id, j); dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
if (file.exists(out)) { cat("Already done:", out, "\n"); quit(save = "no") }
cores <- max(1L, as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")))
cat(sprintf("Run %s, cell %d: %d replications on %d cores\n", run, j, R, cores))
t0 <- Sys.time()
res <- def$run(j, seq_len(R), cores)          # parallel::mclapply over replications (Linux)
secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
saveRDS(list(run = run, cell = j, reps = R, seconds = secs, cores = cores, cfg = CFG, fast = fast,
             truths = attr(res, "truths"), results = res), paste0(out, ".tmp"))
stopifnot(file.rename(paste0(out, ".tmp"), out))
cat(sprintf("Saved %s in %.1f min (%d rows, %d failed fits)\n", out, secs / 60, nrow(res), sum(is.na(res$est))))
