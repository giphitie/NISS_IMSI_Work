# =============================================================================
#  small_effect.R  --  scenarios with a smaller jump of -0.03 (the size estimated in the study data)
#
#  Everything as in R/sim_core.R (same DGP, seeds, truths, estimators and versions), except:
#    * two effect shapes: jump03 (alpha0 = -0.03) and mixed03 (alpha0 = -0.03, slope 0.003);
#      county SD of the jump = 0.015 (half the statewide jump, the same rule as the main run);
#    * DML is also fitted with season as sin/cos of the month, without year (keys DMLsc*).
#      The paper's DML for these scenarios (sin/cos + year) comes from R/dml_sy.R.
#  16 scenarios: {wv_realistic, spatial} x {4 panel sizes} x {jump03, mixed03}, cells 101-116.
# =============================================================================
source("R/sim_core.R")

SE_SHAPES <- data.frame(shape = c("jump03", "mixed03"), alpha0 = c(-0.03, -0.03), beta0 = c(0, 0.003),
                        het_alpha = c(1, 1), het_beta = c(0, 1))
SE_HET_ALPHA <- 0.015                       # county SD of the jump: half of |alpha0| (main run: 0.05 for -0.10)
SE_CELLS <- local({
  g <- expand.grid(sh = seq_len(nrow(SE_SHAPES)), s = seq_len(nrow(SETTINGS)),
                   dep = c("wv_realistic", "spatial"), KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  data.frame(cell = 100 + seq_len(nrow(g)), SETTINGS[g$s, ], dep = g$dep, SE_SHAPES[g$sh, ], row.names = NULL)
})

# DML-s through the unchanged dml_fit(): dml_fit() uses the columns month_num and year as forest
# controls (x = pr, month_num, year, reg2, reg3).  Putting sin(month) into month_num and cos(month)
# into year gives the controls prcp, sin, cos, regimes.
as_sincos <- function(d) { m <- d$month_num
  d$month_num <- sin(2 * pi * (m - 1) / 12); d$year <- cos(2 * pi * (m - 1) / 12); d }

fit_all_se <- function(d, seed, county = CFG$county_fits) {
  out <- fit_all(d, seed, county)                       # all 12 versions of the main run (+ county fits)
  ds <- as_sincos(d)
  d0 <- dml_fit(ds, CFG$dml_trees, seed)
  dC <- dml_fit(ds, CFG$dml_trees, seed, "county"); dT <- dml_fit(ds, CFG$dml_trees, seed, "month")
  d2 <- dml_fit(ds, CFG$dml_trees, seed, "twoway")
  seT <- d0[["se_seT"]] * d0[["se"]] / d0[["se_check"]]
  r4 <- function(v) v[c("est", "se", "lo", "hi")]
  st <- rbind(DMLsc = r4(d0), DMLsc_seT = c(est = d0[["est"]], se = seT, lo = d0[["est"]] - 1.96 * seT, hi = d0[["est"]] + 1.96 * seT),
              DMLsc_clC = r4(dC), DMLsc_clT = r4(dT), DMLsc_cl2 = r4(d2))
  add <- data.frame(level = "state", county_id = NA_integer_, key = rownames(st), st, row.names = NULL,
                    d_between = NA_real_, d_r2 = NA_real_, chk_b = NA_real_, chk_a = NA_real_)
  dg <- list(DMLsc = d0, DMLsc_seT = d0, DMLsc_clC = dC, DMLsc_clT = dT, DMLsc_cl2 = d2)
  for (k in names(dg)) { i <- add$key == k; add$d_r2[i] <- dg[[k]][["d_r2"]]; add$d_between[i] <- dg[[k]][["d_between"]] }
  add$chk_a[add$key == "DMLsc"] <- d0[["se_check"]]; add$chk_b[add$key == "DMLsc"] <- d0[["se"]]
  if (county) {
    cty <- lapply(sort(unique(ds$county_id)), function(i) {
      r <- dml_fit(ds[ds$county_id == i, ], CFG$dml_trees_county, seed + i)[c("est", "se", "lo", "hi")]
      data.frame(level = "county", county_id = i, key = "DMLsc", t(r), row.names = NULL,
                 d_between = NA_real_, d_r2 = NA_real_, chk_b = NA_real_, chk_a = NA_real_) })
    add <- rbind(add, do.call(rbind, cty))
  }
  rbind(out, add[, names(out)])
}

se_run_cell <- function(j, reps, cores = 1) {
  cl <- SE_CELLS[SE_CELLS$cell == j, ]; stopifnot(nrow(cl) == 1)
  CFG$het_sd[["alpha"]] <<- SE_HET_ALPHA
  w <- make_world(cl); tr <- truths(w)
  one <- function(r) { o <- fit_all_se(gen_data(w, CFG$seed + r), CFG$seed + r); o$rep <- r; o }
  res <- if (cores > 1) parallel::mclapply(reps, one, mc.cores = cores, mc.preschedule = FALSE) else lapply(reps, one)
  bad <- vapply(res, function(x) inherits(x, "try-error") || is.null(x), logical(1))
  if (any(bad)) stop("Replication(s) failed or returned nothing: ", paste(reps[bad], collapse = ","))
  res <- bind_rows(res)
  m <- sub("_.*", "", res$key); m[m == "DMLsc"] <- "DML"          # DML-s has the DML truth
  st <- res$level == "state"
  res$truth <- NA_real_
  res$truth[st] <- tr$state[m[st]]
  res$truth[!st] <- mapply(function(k, i) tr$county[[k]][i], m[!st], res$county_id[!st])
  res$county_name <- ifelse(is.na(res$county_id), "Statewide", w$names[pmax(1, res$county_id)])
  attr(res, "truths") <- tr
  cbind(cl[rep(1, nrow(res)), c("cell", "setting", "K", "Tm", "dep", "shape")], res, row.names = NULL)
}
