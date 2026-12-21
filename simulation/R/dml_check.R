# =============================================================================
#  dml_check.R  --  which season controls should DML use?  (Supplement)
#
#  With controls prcp, month_num, year, regimes (as in the real-data DML; ranger, max.depth 5,
#  mtry = all) DML is biased by -22% to -76% in the WV-realistic setting.  This run compares six
#  control sets / learners on the same data (same DGP, truths and seeds as R/sim_core.R):
#    V1_cur        prcp, month_num, year, regimes      | ranger depth 5, mtry = all  (= DML in sim_core.R)
#    V2_mtrydef    same controls                       | ranger depth 5, default mtry (sqrt p)
#    V3_sincos     prcp, sin/cos month, regimes        | ranger depth 5, mtry = all
#    V4_sincosyr   prcp, sin/cos month, year, regimes  | ranger depth 5, mtry = all  (= the paper's DML)
#    V5_deep       prcp, month_num, year, regimes      | ranger, no depth limit, mtry = all
#    V6_lm         prcp, month dummies, year dummies, regimes | linear regression (sanity anchor)
#  Each scenario also fits every variant to 20 NOISE-FREE data sets (Y = true mean): what the
#  procedure itself targets.  If noise-free and noisy biases agree, the bias comes from the
#  nuisance fit (here: month_num inside a depth-5 forest leaves part of the seasonal cycle in
#  the temperature residual), not from overfitting noise.
# =============================================================================
source("R/sim_core.R")

DC_VARIANTS <- c("V1_cur", "V2_mtrydef", "V3_sincos", "V4_sincosyr", "V5_deep", "V6_lm")
DC_LABELS <- c(V1_cur = "month_num + year, depth 5 (main run)", V2_mtrydef = "month_num + year, depth 5, default mtry (real script)",
               V3_sincos = "sin/cos month, depth 5", V4_sincosyr = "sin/cos month + year, depth 5",
               V5_deep = "month_num + year, no depth limit", V6_lm = "month + year dummies, linear")
DC_CELLS <- CELLS$cell[CELLS$dep %in% c("independent", "spatial", "wv_realistic") &
                       CELLS$shape %in% c("null", "jump", "slope", "mixed")]
DC_NOISE_FREE <- 20

# share of the residual variance explained by CALENDAR-month means (seasonal cycle left over)
season_share <- function(r, month_num) { rb <- ave(r, month_num); sum((rb - mean(r))^2) / sum((r - mean(r))^2) }

dc_prep <- function(d) {
  dm <- d |> group_by(county_id) |>
    mutate(y = Y - mean(Y), dd = tmin - mean(tmin), pr = prcp - mean(prcp)) |> ungroup() |>
    mutate(sinm = sin(2 * pi * (month_num - 1) / 12), cosm = cos(2 * pi * (month_num - 1) / 12)) |>
    as.data.frame()
  for (m in 2:12) dm[[paste0("mo", m)]] <- as.integer(dm$month_num == m)
  for (yy in sort(unique(dm$year))[-1]) dm[[paste0("yr", yy)]] <- as.integer(dm$year == yy)
  dm
}
dc_controls <- function(v, dm) {
  x <- switch(v,
    V1_cur = , V2_mtrydef = , V5_deep = c("pr", "month_num", "year", "reg2", "reg3"),
    V3_sincos = c("pr", "sinm", "cosm", "reg2", "reg3"),
    V4_sincosyr = c("pr", "sinm", "cosm", "year", "reg2", "reg3"),
    V6_lm = c("pr", grep("^mo[0-9]|^yr[0-9]", names(dm), value = TRUE), "reg2", "reg3"))
  x <- x[vapply(x, function(z) sd(dm[[z]]) > 0, logical(1))]
  if (v == "V6_lm") {               # drop columns that are linear combinations of others
    q <- qr(cbind(1, as.matrix(dm[, x]))); x <- x[sort(q$pivot[seq_len(q$rank)])[-1] - 1] }
  x
}
dc_learner <- function(v, trees, p) {
  switch(v,
    V1_cur = , V3_sincos = , V4_sincosyr = mlr3::lrn("regr.ranger", num.trees = trees, max.depth = 5,
                                                     min.node.size = 5, mtry = p, num.threads = 1),
    V2_mtrydef = mlr3::lrn("regr.ranger", num.trees = trees, max.depth = 5, min.node.size = 5, num.threads = 1),
    V5_deep = mlr3::lrn("regr.ranger", num.trees = trees, min.node.size = 5, mtry = p, num.threads = 1),
    V6_lm = mlr3::lrn("regr.lm"))
}
# one unclustered DoubleML PLR fit; same data handling, folds and seed as dml_fit() in sim_core.R
dc_fit <- function(d, v, seed, trees = CFG$dml_trees) {
  dm <- dc_prep(d); x <- dc_controls(v, dm)
  out <- c(est = NA_real_, se = NA_real_, se_seT = NA_real_, d_r2 = NA_real_, d_between = NA_real_,
           d_season = NA_real_, y_season = NA_real_)
  dt <- data.table::as.data.table(dm[, c("y", "dd", x)])
  obj <- DoubleML::DoubleMLData$new(dt, y_col = "y", d_cols = "dd", x_cols = x)
  set.seed(seed)
  f <- tryCatch(suppressWarnings(DoubleML::DoubleMLPLR$new(obj, ml_l = dc_learner(v, trees, length(x)),
                  ml_m = dc_learner(v, trees, length(x)), n_folds = CFG$dml_folds, n_rep = CFG$dml_rep)$fit(store_predictions = TRUE)),
                error = function(e) NULL)
  if (is.null(f)) return(out)
  out[["est"]] <- f$coef[[1]]; out[["se"]] <- f$se[[1]]
  s1 <- tryCatch(dml_cluster_se(f, seq_len(nrow(dm)))[["se"]], error = function(e) NA_real_)
  sT <- tryCatch(dml_cluster_se(f, dm$t)[["se"]], error = function(e) NA_real_)
  out[["se_seT"]] <- sT * out[["se"]] / s1          # on DoubleML's SE scale, as in the main run
  mh <- f$predictions$ml_m; lh <- f$predictions$ml_l
  R <- dim(mh)[2]
  dg <- rowMeans(vapply(seq_len(R), function(r) {
    c(treat_diag(dm$dd, mh[, r, 1], dm$t), season_share(dm$dd - mh[, r, 1], dm$month_num),
      if (is.null(lh)) NA_real_ else season_share(dm$y - lh[, r, 1], dm$month_num)) }, numeric(4)))
  out[c("d_r2", "d_between", "d_season", "y_season")] <- dg
  out
}
dc_fit_all <- function(d, seed) {
  rows <- lapply(DC_VARIANTS, function(v) {
    o <- dc_fit(d, v, seed)
    data.frame(variant = v, se_type = c("plain", "seT"), est = o[["est"]], se = c(o[["se"]], o[["se_seT"]]),
               d_r2 = o[["d_r2"]], d_between = o[["d_between"]], d_season = o[["d_season"]], y_season = o[["y_season"]]) })
  out <- do.call(rbind, rows)
  out$lo <- out$est - 1.96 * out$se; out$hi <- out$est + 1.96 * out$se
  out
}
dc_run_cell <- function(j, reps, cores = 1, noise_free = DC_NOISE_FREE) {
  w <- make_world(j); tr <- truths(w); cl <- CELLS[j, ]
  one <- function(r, nf) { d <- gen_data(w, CFG$seed + r); if (nf) d$Y <- d$f_true
    o <- dc_fit_all(d, CFG$seed + r); o$rep <- r; o$noise_free <- nf; o }
  jobs <- c(lapply(reps, function(r) list(r, FALSE)), lapply(seq_len(noise_free), function(r) list(r, TRUE)))
  run1 <- function(jb) one(jb[[1]], jb[[2]])
  res <- if (cores > 1) parallel::mclapply(jobs, run1, mc.cores = cores, mc.preschedule = FALSE) else lapply(jobs, run1)
  bad <- vapply(res, inherits, logical(1), "try-error")
  if (any(bad)) stop("Replication(s) failed:\n", as.character(res[[which(bad)[1]]]))
  res <- bind_rows(res); res$truth <- tr$state[["DML"]]
  cbind(cl[rep(1, nrow(res)), c("cell", "setting", "K", "Tm", "dep", "shape")], res, row.names = NULL)
}
dc_summarise <- function(raw) {
  raw |> mutate(sig = lo > 0 | hi < 0, covers = lo <= truth & truth <= hi) |>
    group_by(noise_free, variant, se_type, setting, K, Tm, dep, shape) |>
    summarise(R = sum(!is.na(est)), failed = sum(is.na(est)), truth = mean(truth),
              mean_est = mean(est, na.rm = TRUE), bias = mean(est - truth, na.rm = TRUE), sd_est = sd(est, na.rm = TRUE),
              mean_se = mean(se, na.rm = TRUE), rejection = mean(sig, na.rm = TRUE), coverage = mean(covers, na.rm = TRUE),
              d_r2 = mean(d_r2, na.rm = TRUE), d_between = mean(d_between, na.rm = TRUE),
              d_season = mean(d_season, na.rm = TRUE), y_season = mean(y_season, na.rm = TRUE), .groups = "drop") |>
    mutate(rel_bias = ifelse(abs(truth) > 1e-10, bias / truth, NA), se_ratio = mean_se / sd_est,
           mc_se_bias = sd_est / sqrt(R))
}
