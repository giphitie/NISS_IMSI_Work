# =============================================================================
#  runs.R  --  the four simulation runs and how to run one scenario ("cell") of each
#
#  run          definitions        scenarios (cells)                      used in the paper for
#  main         R/sim_core.R       1-80: 5 effect shapes x 4 panel sizes  RD and causal forest, all
#                                  x 4 dependence settings                statewide and county results
#  dmlsy        R/dml_sy.R         1-80 and 101-116                       DML (season = sin/cos month,
#                                                                          plus year): every DML result
#  smalleffect  R/small_effect.R   101-116: jump of -0.03 (alone and      Supplement: the smaller jump
#                                  with the slope), WV-realistic + spatial
#  dmlcheck     R/dml_check.R      48 cells, six DML control sets         Supplement: choice of DML
#                                                                          season controls
#  Every replication r of every cell uses seed CFG$seed + r, so any subset of replications can be
#  run anywhere (laptop or cluster, in any order) and gives the same numbers.
# =============================================================================
RUN_DEFS <- list(
  main        = list(file = "R/sim_core.R",     cells = function() CELLS$cell,
                     run  = function(j, reps, cores = 1) run_cell(j, reps, cores)),
  dmlsy       = list(file = "R/dml_sy.R",       cells = function() SY_CELLS,
                     run  = function(j, reps, cores = 1) sy_run_cell(j, reps, cores)),
  smalleffect = list(file = "R/small_effect.R", cells = function() SE_CELLS$cell,
                     run  = function(j, reps, cores = 1) se_run_cell(j, reps, cores)),
  # the 20 noise-free data sets of each cell are fitted once (with the first block of replications)
  dmlcheck    = list(file = "R/dml_check.R",    cells = function() DC_CELLS,
                     run  = function(j, reps, cores = 1, first = TRUE)
                       dc_run_cell(j, reps, cores, noise_free = if (first) DC_NOISE_FREE else 0)))

# load the definitions of one run into the global environment; returns its entry of RUN_DEFS
load_run <- function(run) {
  if (!run %in% names(RUN_DEFS)) stop("Unknown run '", run, "'. Choose one of: ", paste(names(RUN_DEFS), collapse = ", "))
  source(RUN_DEFS[[run]]$file)
  RUN_DEFS[[run]]
}

# smaller forests for a quick test of the plumbing (NOT for results): set FAST=1 in the environment
use_fast_settings <- function() {
  CFG$dml_trees <<- 100; CFG$dml_trees_county <<- 50; CFG$dml_rep <<- 1
  CFG$cf_trees <<- 500; CFG$cf_tune <<- "none"; CFG$oracle_copies <<- 20
  if (exists("DC_NOISE_FREE")) DC_NOISE_FREE <<- 2
}

# file where one finished cell is saved
cell_file <- function(run, j) file.path("runs", run, "cells", sprintf("cell_%03d.rds", j))
