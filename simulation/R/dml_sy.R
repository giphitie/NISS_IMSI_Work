# =============================================================================
#  dml_sy.R  --  the DML used in the paper: season as sin/cos of the month, plus year
#
#  Controls: prcp (county-demeaned), sin(month), cos(month), year, regimes.  Fitted in every version
#  reported in the paper, on the same data and seeds as R/sim_core.R:
#    DMLsy        no clusters;  DMLsy_seT: same fit, SE clustered by month (from the scores)
#    DMLsy_clC    fitted with county clusters;  DMLsy_clT: month clusters
#    DMLsy_cl2    two-way county x month (3 x 3 folds)
#    county level one DML per county (100 trees)
#  Scenarios: the 80 main scenarios (cells 1-80) and the 16 small-jump scenarios (cells 101-116).
#  RD and the causal forest are not refitted here: they come from runs "main" and "smalleffect".
#  Check: the unclustered fit equals version V4_sincosyr of R/dml_check.R.
# =============================================================================
source("R/small_effect.R")          # sim_core.R + the small-jump cells (SE_CELLS, SE_HET_ALPHA)

SY_X <- c("pr", "sinm", "cosm", "year", "reg2", "reg3")   # same order as version 4 of R/dml_check.R
SY_CELLS <- c(CELLS$cell, SE_CELLS$cell)

# dml_fit() of sim_core.R with the sin/cos + year controls (everything else identical)
dml_fit_sy <- function(d, trees, seed, cluster = "none") {
  dm <- d |> group_by(county_id) |>
    mutate(y = Y - mean(Y), dd = tmin - mean(tmin), pr = prcp - mean(prcp)) |> ungroup() |>
    mutate(sinm = sin(2 * pi * (month_num - 1) / 12), cosm = cos(2 * pi * (month_num - 1) / 12),
           cl_county = county_id, cl_month = t)
  x <- SY_X[vapply(SY_X, function(v) sd(dm[[v]]) > 0, logical(1))]
  ccols <- switch(cluster, none = NULL, county = "cl_county", month = "cl_month", twoway = c("cl_county", "cl_month"))
  dt <- data.table::as.data.table(dm[, c("y", "dd", x, ccols)])
  nf <- CFG$dml_folds
  if (is.null(ccols)) {
    obj <- DoubleML::DoubleMLData$new(dt, y_col = "y", d_cols = "dd", x_cols = x)
  } else {
    obj <- DoubleML::DoubleMLClusterData$new(dt, y_col = "y", d_cols = "dd", x_cols = x, cluster_cols = ccols)
    nf <- if (length(ccols) == 2) CFG$dml_cluster_K else min(CFG$dml_folds, length(unique(dm[[ccols]])))
  }
  rf <- function() mlr3::lrn("regr.ranger", num.trees = trees, max.depth = 5, min.node.size = 5,
                             mtry = length(x), num.threads = 1)
  set.seed(seed)
  f <- tryCatch(DoubleML::DoubleMLPLR$new(obj, ml_l = rf(), ml_m = rf(), n_folds = nf,
                                          n_rep = CFG$dml_rep)$fit(store_predictions = TRUE), error = function(e) NULL)
  out <- c(est = NA_real_, se = NA_real_, lo = NA_real_, hi = NA_real_, se_seT = NA_real_, se_check = NA_real_,
           d_r2 = NA_real_, d_between = NA_real_)
  if (is.null(f)) return(out)
  b <- f$coef[[1]]; s <- f$se[[1]]
  out[c("est", "se", "lo", "hi")] <- c(b, s, b - 1.96 * s, b + 1.96 * s)
  if (is.null(ccols)) {   # month-clustered SE from the scores of the same fit (as DML_seT in the main run)
    out["se_seT"]   <- tryCatch(dml_cluster_se(f, dm$t)[["se"]], error = function(e) NA_real_)
    out["se_check"] <- tryCatch(dml_cluster_se(f, seq_len(nrow(dm)))[["se"]], error = function(e) NA_real_)
  }
  dg <- tryCatch({ mh <- f$predictions$ml_m
    rowMeans(vapply(seq_len(dim(mh)[2]), function(r) treat_diag(dm$dd, mh[, r, 1], dm$t), numeric(2))) },
    error = function(e) c(NA_real_, NA_real_))
  out[c("d_r2", "d_between")] <- dg
  out
}

fit_sy <- function(d, seed, county = CFG$county_fits) {
  d0 <- dml_fit_sy(d, CFG$dml_trees, seed)
  dC <- dml_fit_sy(d, CFG$dml_trees, seed, "county"); dT <- dml_fit_sy(d, CFG$dml_trees, seed, "month")
  d2 <- dml_fit_sy(d, CFG$dml_trees, seed, "twoway")
  seT <- d0[["se_seT"]] * d0[["se"]] / d0[["se_check"]]          # on DoubleML's SE scale, as in the main run
  r4 <- function(v) v[c("est", "se", "lo", "hi")]
  st <- rbind(DMLsy = r4(d0), DMLsy_seT = c(est = d0[["est"]], se = seT, lo = d0[["est"]] - 1.96 * seT, hi = d0[["est"]] + 1.96 * seT),
              DMLsy_clC = r4(dC), DMLsy_clT = r4(dT), DMLsy_cl2 = r4(d2))
  out <- data.frame(level = "state", county_id = NA_integer_, key = rownames(st), st, row.names = NULL)
  dg <- list(DMLsy = d0, DMLsy_seT = d0, DMLsy_clC = dC, DMLsy_clT = dT, DMLsy_cl2 = d2)
  out$d_r2 <- vapply(out$key, function(k) dg[[k]][["d_r2"]], numeric(1))
  out$d_between <- vapply(out$key, function(k) dg[[k]][["d_between"]], numeric(1))
  out$chk_a <- ifelse(out$key == "DMLsy", d0[["se_check"]], NA_real_); out$chk_b <- ifelse(out$key == "DMLsy", d0[["se"]], NA_real_)
  if (county) {
    cty <- lapply(sort(unique(d$county_id)), function(i) {
      r <- dml_fit_sy(d[d$county_id == i, ], CFG$dml_trees_county, seed + i)[c("est", "se", "lo", "hi")]
      data.frame(level = "county", county_id = i, key = "DMLsy", t(r), row.names = NULL,
                 d_r2 = NA_real_, d_between = NA_real_, chk_a = NA_real_, chk_b = NA_real_) })
    out <- rbind(out, do.call(rbind, cty))
  }
  out
}

sy_cell_row <- function(j) if (j %in% CELLS$cell) CELLS[CELLS$cell == j, ] else SE_CELLS[SE_CELLS$cell == j, ]

sy_run_cell <- function(j, reps, cores = 1) {
  cl <- sy_cell_row(j); stopifnot(nrow(cl) == 1)
  if (j %in% SE_CELLS$cell) CFG$het_sd[["alpha"]] <<- SE_HET_ALPHA      # small-jump scenarios, as in that run
  w <- make_world(cl); tr <- truths(w)
  one <- function(r) { o <- fit_sy(gen_data(w, CFG$seed + r), CFG$seed + r); o$rep <- r; o }
  res <- if (cores > 1) parallel::mclapply(reps, one, mc.cores = cores, mc.preschedule = FALSE) else lapply(reps, one)
  bad <- vapply(res, function(x) inherits(x, "try-error") || is.null(x), logical(1))
  if (any(bad)) stop("Replication(s) failed or returned nothing: ", paste(reps[bad], collapse = ","))
  res <- bind_rows(res); st <- res$level == "state"
  res$truth <- NA_real_
  res$truth[st] <- tr$state[["DML"]]
  res$truth[!st] <- tr$county$DML[res$county_id[!st]]
  res$county_name <- ifelse(is.na(res$county_id), "Statewide", w$names[pmax(1, res$county_id)])
  cbind(cl[rep(1, nrow(res)), c("cell", "setting", "K", "Tm", "dep", "shape")], res, row.names = NULL)
}
