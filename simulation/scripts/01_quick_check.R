# =============================================================================
#  01_quick_check.R  --  start here: simulate ONE data set and fit every method (a few minutes)
#
#  1. prints the calibration numbers and the design
#  2. checks that the simulated data are built as described in the paper (each line: PASS)
#  3. fits RD, DML and the causal forest (statewide, all versions) and compares with the truth
#  Uses small forests unless FULL = TRUE, so the estimates are for checking only.
#  Use: open simulation.Rproj in RStudio (or setwd() to the simulation folder) and source
#  this file, or run  Rscript scripts/01_quick_check.R  from the simulation folder.
# =============================================================================
if (!file.exists("R/sim_core.R")) stop("Set the working folder to the simulation folder (open simulation.Rproj).")
FULL <- FALSE      # TRUE = the forests used in the paper (about 10 minutes instead of 1-2)
CELL <- 45         # scenario: WV-realistic, jump + slope, 19 counties x 49 months (see CELLS)
source("R/runs.R"); load_run("dmlsy")          # sim_core.R + the DML used in the paper (sin/cos + year)
if (!FULL) use_fast_settings()
options(width = 160)

# ---- 1. Design --------------------------------------------------------------------------------
cat("\nCalibration (from the real data, data/calibration/):\n")
print(round(unlist(P[c("sd_e", "sd_w", "mu_int", "mu_sd", "off_sd")]), 4))
cat("Mean minimum temperature by calendar month (F):", round(P$t_month, 1), "\n")
cat(sprintf("Cutoff c = %.2f F; regime effects %.2f, %.2f; precipitation effect %.2f\n",
            CFG$cutoff, CFG$delta[["reg2"]], CFG$delta[["reg3"]], CFG$prcp_eff))
cat(sprintf("Scenarios: %d (5 effect shapes x 4 panel sizes x 4 dependence settings)\n", nrow(CELLS)))
print(CELLS[CELL, ], row.names = FALSE)

# ---- 2. Checks of the simulated data ---------------------------------------------------------------
chk <- function(ok, what) cat(sprintf("  [%s] %s\n", if (isTRUE(ok)) "PASS" else "FAIL", what))
cat("\nChecks\n")
ok <- TRUE
for (j in CELLS$cell[CELLS$K == 19 & CELLS$Tm == 49]) {
  w <- make_world(j)
  ok <- ok && max(abs(colMeans(w$alpha) - CELLS$alpha0[j])) < 1e-12 && max(abs(colMeans(w$beta) - CELLS$beta0[j])) < 1e-12
}
chk(ok, "in every scenario the county effects average to the statewide effect in every month")
w0 <- make_world(CELLS$cell[CELLS$K == 19 & CELLS$Tm == 49 & CELLS$dep == "wv_realistic" & CELLS$shape == "null"])
chk(max(abs(w0$alpha), abs(w0$beta)) == 0, "'no effect' scenario: every county effect is exactly 0")
w <- make_world(CELL)
chk(abs(mean(w$mu) - CFG$mu0) < 1e-12, sprintf("mean county level = %.3f (calibration)", CFG$mu0))
d <- gen_data(w, CFG$seed + 1)
fr <- coef(lm(f_true ~ factor(county_id) + prcp + reg2 + reg3 + cold + tmin, d))
chk(abs(fr[["reg2"]] - CFG$delta[["reg2"]]) < 0.01 && abs(fr[["reg3"]] - CFG$delta[["reg3"]]) < 0.01,
    sprintf("regime effects in the noise-free outcome: %.3f, %.3f", fr[["reg2"]], fr[["reg3"]]))
chk(abs(fr[["tmin"]] - CELLS$beta0[CELL]) < 5e-4, sprintf("slope in the noise-free outcome: %.4f per F", fr[["tmin"]]))
chk(abs(fr[["cold"]] - CELLS$alpha0[CELL]) < 0.02, sprintf("jump in the noise-free outcome: %.3f", fr[["cold"]]))
cat(sprintf("  data: %d counties x %d months = %d rows; %.0f%% of county-months colder than the cutoff\n",
            w$K, w$Tm, nrow(d), 100 * mean(d$cold)))

# ---- 3. Fit every method once ----------------------------------------------------------------------
cat("\nFitting (", if (FULL) "paper settings" else "small forests", ") ...\n", sep = "")
t0 <- Sys.time()
tr <- truths(w)
est <- rbind(fit_all(d, CFG$seed + 1, county = FALSE), fit_sy(d, CFG$seed + 1, county = FALSE))
est$truth <- tr$state[sub("^DMLsy", "DML", sub("_.*", "", est$key))]
est$covers <- est$lo <= est$truth & est$truth <= est$hi
print(est[, c("key", "est", "se", "lo", "hi", "truth", "covers")], digits = 3, row.names = FALSE)
cat(sprintf("Done in %.1f minutes.  Paper DML = DMLsy* rows; RD_* = regression discontinuity; CF* = causal forest.\n",
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
