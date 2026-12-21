# =============================================================================
#  sim_core.R  --  the simulation: design, data-generating process, true values, estimators
#
#  Sourced by every other script; nothing heavy runs when it is sourced.  Sections:
#    0. Configuration   all fixed numbers (CFG) and the 80 scenarios (CELLS)
#    1. Calibration     numbers taken from the real data (data/calibration/)
#    2. Geography       distances between county centroids, spatial correlation
#    3. DGP             make_world() fixes a scenario, gen_data() draws one data set
#    4. True values     truths(): what each method estimates, statewide and per county
#    5. Estimators      rd_fit(), dml_fit(), cf_fit(); fit_all() fits every version on one data set
#    6. Summaries       rejection rates, coverage, bias
#
#  DATA-GENERATING PROCESS (county i, month t)
#    Y_it = mu_i + 0.01 prcp_it + rho_2 R2_t + rho_3 R3_t + alpha_it 1(x_it < c) + beta_it x_it + e_it
#    x_it = mean min temperature of the calendar month + county offset o_i + AR(1) anomaly
#    c = 31.05 F; rho_2 = 0.24, rho_3 = -0.02 (regimes); alpha0 = -0.10 (jump), beta0 = 0.003 (slope)
#    Season enters temperature only, so it is not a confounder.  e_it: AR(1), coefficient 0.15.
#  County effects alpha_it, beta_it vary around the statewide value (SD 0.05 and 0.0015 before
#    centring), smoothly in space (75 km), and are centred in every month, so the statewide
#    effect equals the scenario value.  Drawn once per scenario, fixed across replications.
#  Five effect shapes: no effect; no statewide effect but counties vary; jump; slope; jump + slope.
#  Four dependence settings (same random draws in all four):
#    independent    temperature, rain and noise independent across counties
#    spatial        all three correlated, exp(-distance / 75 km)
#    wv_realistic   temperature nearly statewide, rain spatial, noise independent (as in the data)
#    spatiotemporal as wv_realistic, and the county effects also drift over months (AR(1) 0.3)
#  Four panel sizes: 19 x 49 (the study), 19 x 120, 55 x 49, 55 x 120 (counties x months).
#
#  ESTIMATOR VERSIONS (key in the results; statewide unless noted)
#    RD_paper         RD (rdrobust, local linear, uniform kernel), pooled, SE clustered by county
#    RD_countyFE      RD on county-demeaned Y, SE clustered by month;  RD_countyFE_clC: SE by county
#    DML, DML_*       DoubleML partially linear model with controls prcp, month_num, year, regimes.
#                     The paper uses DML with sin/cos month + year instead: R/dml_sy.R (keys DMLsy*)
#    CF               grf causal forest, overlap-weighted ATE of a cold month
#    *_seT            same fit, SE clustered by month (computed from the fitted model's scores)
#    *_clC / *_clT    fitted with clusters: county / month;  DML_cl2: two-way county x month
#    county level     RD, DML, CF and CF_clT: one estimate per county
# =============================================================================

SIM_CORE_VERSION <- "2026-12-04"
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(readr); library(data.table)
  # estimation packages; explore_dgp.R sets SIM_CORE_NO_ESTIMATORS to review the DGP without them
  if (!exists("SIM_CORE_NO_ESTIMATORS")) {
    library(rdrobust); library(DoubleML); library(mlr3); library(mlr3learners); library(ranger); library(grf) }
})
if (requireNamespace("lgr", quietly = TRUE)) lgr::get_logger("mlr3")$set_threshold("warn")

# ---- 0. Configuration ---------------------------------------------------------------
CFG <- list(
  calibration_dir = "data/calibration",   # numbers from the real data (scripts/00_make_calibration.R)
  centroid_csv = "data/wv_county_centroids.csv",
  seed = 20261110,            # replication r uses seed + r in every scenario
  cutoff = 31.0526,
  spatial_km = 75,            # range for spatially correlated fields and county effects
  wv_km = 5000, wv_nugget = 0.05,   # near-statewide temperature in the WV-realistic settings
  rho_time = 0.3,             # AR(1) for temperature anomalies (real data: 0.27)
  rho_noise = 0.15,           # AR(1) for the outcome noise (real residuals: 0.12)
  rho_theta = 0.3,            # AR(1) for county effects in the spatiotemporal setting
  het_sd = c(alpha = 0.05, beta = 0.0015),       # county SD: 50% of the statewide effect
  mu0 = NA,                   # state-level mean location: set from the calibration below (P$mu_int)
  # regime effects on the log rate (the paper's Table 1): rho_2 (regime 2 vs 1), rho_3 (regime 3 vs 1)
  delta = c(reg2 = 0.24, reg3 = -0.02), prcp_eff = 0.01,
  rd_p = 1, rd_county_fallback_h = 16,
  dml_trees = 500, dml_trees_county = 100, dml_rep = 3, dml_folds = 5,
  # clustered DML (DoubleMLClusterData): one-way folds = dml_folds (at most the number of clusters);
  # two-way county x month: K groups per dimension -> K^2 folds, each nuisance fit trains on (1-1/K)^2
  # of the data.  K = 3 for the main run; K = 5 is the backup (env DML_K2=5).
  dml_cluster_K = as.integer(Sys.getenv("DML_K2", "3")),
  cf_trees = 2000, cf_tune = "all",
  oracle_copies = 40, near_F = 5,   # truth: effects averaged over months within 5 F of c
  county_fits = TRUE)

SETTINGS <- data.frame(setting = c("WV (19 x 49)", "More months (19 x 120)", "More counties (55 x 49)", "Both (55 x 120)"),
                       K = c(19, 19, 55, 55), Tm = c(49, 120, 49, 120))
DEPS <- data.frame(dep = c("independent", "spatial", "wv_realistic", "spatiotemporal"),
                   w = c("iid", "spatial", "statewide", "statewide"),   # temperature anomalies
                   p = c("iid", "spatial", "spatial", "spatial"),       # precipitation
                   e = c("iid", "spatial", "iid", "iid"),               # outcome noise
                   tv = c(FALSE, FALSE, FALSE, TRUE))                   # effects drift over months
# het_alpha / het_beta: does that effect vary between counties in this shape?
#   null     : no effect anywhere (every county effect exactly 0)  -> true county false-alarm rate
#   null_het : no STATEWIDE effect, but counties vary around 0
#   jump, slope, mixed (= jump + slope): only the effects that are switched on vary by county
SHAPES <- data.frame(shape = c("null", "null_het", "jump", "slope", "mixed"),
                     alpha0 = c(0, 0, -0.10, 0, -0.10), beta0 = c(0, 0, 0, 0.003, 0.003),
                     het_alpha = c(0, 1, 1, 0, 1), het_beta = c(0, 1, 0, 1, 1))
SHAPE_LABELS <- c(null = "No effect", null_het = "No statewide effect, counties vary", jump = "Jump",
                  slope = "Slope", mixed = "Jump + slope")
CELLS <- expand.grid(sh = seq_len(nrow(SHAPES)), s = seq_len(nrow(SETTINGS)), dp = seq_len(nrow(DEPS)),
                     KEEP.OUT.ATTRS = FALSE)
CELLS <- data.frame(cell = seq_len(nrow(CELLS)), SETTINGS[CELLS$s, ], dep = DEPS$dep[CELLS$dp],
                    SHAPES[CELLS$sh, ], row.names = NULL)

# Versions:
#   RD_paper        pooled RD, SE clustered by county (manuscript)
#   RD_countyFE     RD on county-demeaned Y, SE clustered by MONTH (as in the real data)
#   RD_countyFE_clC RD on county-demeaned Y, SE clustered by county
#   DML / CF        unclustered fit, unclustered SE
#   DML_seT / CF_seT  unclustered fit, SE clustered by month from the scores
#   DML_clC, DML_clT, DML_cl2 / CF_clC, CF_clT: clustered fit and SE
#   county level: RD, DML (unclustered), CF and CF_clT (county rows of the plain / month-clustered forest)
STATE_KEYS  <- c("RD_paper", "RD_countyFE", "RD_countyFE_clC", "DML", "DML_seT", "DML_clC", "DML_clT", "DML_cl2",
                 "CF", "CF_seT", "CF_clC", "CF_clT")
COUNTY_KEYS <- c("RD", "DML", "CF", "CF_clT")
LABELS <- c(RD_paper = "RD pooled (manuscript)", RD_countyFE = "RD + county FE (SE by month)",
            RD_countyFE_clC = "RD + county FE (SE by county)", RD = "RD",
            DML = "DML", DML_seT = "DML, SE by month", DML_clC = "DML, cl. county", DML_clT = "DML, cl. month",
            DML_cl2 = "DML, cl. county x month", CF = "Causal forest", CF_seT = "CF, SE by month",
            CF_clC = "CF, cl. county", CF_clT = "CF, cl. month")
DEP_LABELS <- c(independent = "Independent", spatial = "Spatial", wv_realistic = "WV-realistic",
                spatiotemporal = "Spatio-temporal")

# ---- 1. Calibration: numbers taken from the real data ------------------------------------------
# The county-month ED visit data are not public.  scripts/00_make_calibration.R turned them into the
# few numbers below (data/calibration/); the simulation uses nothing else from the real data.
#   P$sd_e    SD of the outcome noise          P$sd_w    SD of the temperature anomalies
#   P$mu_int  state-level mean log ED rate     P$t_month mean min temperature of each calendar month
#   P$mu_sd, P$off_sd  spread of county levels / temperature offsets (used for the 36 non-study counties)
#   STUDY     the 19 study counties with their real level and temperature offset
read_cal <- function(f) utils::read.csv(file.path(CFG$calibration_dir, f), stringsAsFactors = FALSE)
P <- local({ s <- read_cal("scalars.csv"); p <- as.list(setNames(as.numeric(s$value), s$name))
  m <- read_cal("month_tmin.csv"); p$t_month <- as.numeric(m$tmin_mean[order(m$month)]); p })
STUDY <- read_cal("study_counties.csv")
STUDY <- STUDY[order(STUDY$county_name), ]
STUDY_COUNTIES <- STUDY$county_name
stopifnot(length(STUDY_COUNTIES) == 19, length(P$t_month) == 12)

# ---- 2. Geography and correlation factors ------------------------------------------------
CENT <- readr::read_csv(CFG$centroid_csv, show_col_types = FALSE) |> arrange(county_name)
hav <- function(lon, lat) { p <- lat * pi / 180; l <- lon * pi / 180
  outer(seq_along(p), seq_along(p), function(i, j)
    2 * 6371.0088 * asin(sqrt(sin((p[j] - p[i]) / 2)^2 + cos(p[i]) * cos(p[j]) * sin((l[j] - l[i]) / 2)^2))) }
D_ALL <- hav(CENT$lon, CENT$lat); dimnames(D_ALL) <- list(CENT$county_name, CENT$county_name)
stopifnot(all(STUDY_COUNTIES %in% CENT$county_name))
corr_factor <- function(D, type) {
  R <- switch(type, iid = diag(nrow(D)), spatial = exp(-D / CFG$spatial_km),
              statewide = (1 - CFG$wv_nugget) * exp(-D / CFG$wv_km) + CFG$wv_nugget * diag(nrow(D)))
  t(chol(R + diag(1e-8, nrow(D))))
}
# AR(1) over months; rows = months, columns = counties; z_list supplies the innovations so
# the same draws can be reused under different spatial structures (paired settings).
ar1_field <- function(L, Z, rho) {
  Tm <- nrow(Z); out <- matrix(0, Tm, ncol(L))
  out[1, ] <- drop(L %*% Z[1, ])
  if (Tm > 1) for (t in 2:Tm) out[t, ] <- rho * out[t - 1, ] + sqrt(1 - rho^2) * drop(L %*% Z[t, ])
  out
}

# ---- 3. Data-generating process --------------------------------------------------------------
# Y_it = mu_i + 0.01 prcp + rho_2 R2 + rho_3 R3 + alpha_it 1(x_it < c) + beta_it x_it + e_it
#        mean_i mu_i = mu0 (study-data intercept), rho_2 = 0.24, rho_3 = -0.02 (Table 1),
#        beta = 0.003 (Table 1); e_it AR(1) 0.15
#        (no slope change at c: the kink term is gone, so the slope is on x_it itself)
# x_it = tbar_m(t) + o_i + sd_w w_it   (season in temperature only; tbar_m = real mean tmin of
#        calendar month m, which puts the right share of months near the cutoff)

# County levels, temperature offsets: once for all 55 counties (smooth, same in every scenario).
COUNTY_BASE <- local({ set.seed(20260101); L <- corr_factor(D_ALL, "spatial")
  data.frame(county_name = CENT$county_name, mu = P$mu_sd * drop(L %*% rnorm(55)),
             off = P$off_sd * drop(L %*% rnorm(55))) })
# The 19 study counties take their REAL level and temperature offset (from the study data); the
# other 36 counties keep the spatial draws.  Reason: with drawn values the 19
# study counties happened to have corr(level, temperature offset) = 0.34 (real data: 0.04), so
# warmer counties had higher levels by chance -- a county confounder that biased the causal
# forest (whose county input is a numeric code) by about -0.06 to -0.1 even with no effect.
CFG$county_base <- "real"            # "drawn" = all 55 counties from the spatial draws
if (CFG$county_base == "real") local({
  i <- match(STUDY_COUNTIES, COUNTY_BASE$county_name)
  COUNTY_BASE$mu[i]  <<- STUDY$level - mean(STUDY$level)
  COUNTY_BASE$off[i] <<- STUDY$temp_offset
})
# COUNTY_BASE$mu holds the county deviations; make_world centres them over the panel's counties
# and adds mu0, so the state-level mean location is mu0 in every panel.
CFG$mu0 <- P$mu_int
# County effect deviations, drawn once for all 55 counties x 120 months (same in every scenario;
# alpha and beta use fixed seeds):
#   county : one spatially smooth value per county, constant over time
#   drift  : AR(1) over months (rho_theta) with the same spatial correlation
DEV <- local({ set.seed(20260102); L <- corr_factor(D_ALL, "spatial")
  lapply(c(alpha = 1, beta = 2), function(k) {
    county <- drop(L %*% rnorm(55))
    drift  <- ar1_field(L, matrix(rnorm(120 * 55), 120, 55), CFG$rho_theta)      # 120 x 55
    list(county = matrix(county, 120, 55, byrow = TRUE), drift = drift) }) })
# How effects vary in the time-varying setting:
#   "county_plus_drift" (default): county value + month-to-month drift, each with SD het_sd, so
#        counties keep their own average effect (county-level analysis has something to find)
#   "drift_only": the original specification: the AR(1) draw replaces the county value; averaged over
#        months each county's effect is then close to the statewide value
CFG$tv_mode <- "county_plus_drift"

make_world <- function(cell) {
  cl <- if (is.data.frame(cell)) cell else CELLS[cell, ]
  dp <- DEPS[DEPS$dep == cl$dep, ]
  nm <- if (cl$K == 55) CENT$county_name else STUDY_COUNTIES
  idx <- match(nm, CENT$county_name)
  eff <- function(comp, base, on) {
    dv <- DEV[[comp]]
    full <- if (!dp$tv) dv$county else if (CFG$tv_mode == "drift_only") dv$drift else dv$county + dv$drift
    m <- full[seq_len(cl$Tm), idx, drop = FALSE]
    m <- m - rowMeans(m)                                       # centre each month across counties
    t(base + on * CFG$het_sd[[comp]] * m)                      # K x Tm
  }
  list(cell = cl$cell, K = cl$K, Tm = cl$Tm, names = nm, idx = idx, dep = dp,
       mu = CFG$mu0 + COUNTY_BASE$mu[idx] - mean(COUNTY_BASE$mu[idx]), off = COUNTY_BASE$off[idx],
       alpha = eff("alpha", cl$alpha0, cl$het_alpha), beta = eff("beta", cl$beta0, cl$het_beta),
       Lw = corr_factor(D_ALL[nm, nm], dp$w), Lp = corr_factor(D_ALL[nm, nm], dp$p),
       Le = corr_factor(D_ALL[nm, nm], dp$e))
}

gen_data <- function(w, seed) {
  set.seed(seed)
  # draw innovations for the full 120 x 55 grid, then keep this panel's months/counties,
  # so smaller panels and other settings reuse the same random numbers
  Zw <- matrix(rnorm(120 * 55), 120, 55); Ze <- matrix(rnorm(120 * 55), 120, 55)
  Zp <- matrix(rnorm(120 * 55), 120, 55)
  K <- w$K; Tm <- w$Tm; sub <- function(Z) Z[seq_len(Tm), w$idx, drop = FALSE]
  zw <- ar1_field(w$Lw, sub(Zw), CFG$rho_time)
  ze <- ar1_field(w$Le, sub(Ze), CFG$rho_noise)
  zp <- t(w$Lp %*% t(sub(Zp)))
  date <- seq(as.Date("2022-01-01"), by = "month", length.out = Tm)
  g <- expand.grid(t = seq_len(Tm), i = seq_len(K)); t_ <- g$t; i_ <- g$i
  dt <- date[t_]; m <- as.integer(format(dt, "%m"))
  reg2 <- as.integer(dt >= as.Date("2023-01-01") & dt < as.Date("2023-10-01"))
  reg3 <- as.integer(dt >= as.Date("2023-10-01"))
  ti <- cbind(t_, i_); it <- cbind(i_, t_)
  tmin <- P$t_month[m] + w$off[i_] + P$sd_w * zw[ti]
  prcp <- qgamma(pnorm(zp[ti]), shape = 4, scale = 3.5 / 4)
  cold <- as.integer(tmin < CFG$cutoff); x <- tmin - CFG$cutoff
  a <- w$alpha[it]; b <- w$beta[it]
  f <- w$mu[i_] + CFG$prcp_eff * prcp + CFG$delta[["reg2"]] * reg2 + CFG$delta[["reg3"]] * reg3 +
    a * cold + b * tmin
  data.frame(county_id = i_, t = t_, month_num = m, year = as.integer(format(dt, "%Y")),
             tmin, prcp, reg2, reg3, regime_code = 1L + reg2 + 2L * reg3, cold,
             a, b, f_true = f, Y = f + P$sd_e * ze[ti])
}

# ---- 4. True values, statewide and per county -----------------------------------------------
# RD : minus the average jump over county-months within 5 F of the cutoff;
#      statewide = over all such county-months (so counties weigh by their near-cutoff months)
# DML: partially linear coefficient on within-county temperature with the DML controls
#      (prcp, sin/cos month, regimes), from noise-free copies; per county within that county
# CF : overlap-weighted cold-minus-not-cold contrast within (county, month, regime) cells
truths <- function(w, copies = CFG$oracle_copies) {
  big <- bind_rows(lapply(seq_len(copies), function(b) cbind(copy = b, gen_data(w, 9e6 + b))))
  big <- big |> mutate(sinm = sin(2 * pi * (month_num - 1) / 12), cosm = cos(2 * pi * (month_num - 1) / 12),
                       near = abs(tmin - CFG$cutoff) < CFG$near_F) |>
    group_by(copy, county_id) |>
    mutate(y = f_true - mean(f_true), dd = tmin - mean(tmin), pr = prcp - mean(prcp)) |> ungroup()
  # season enters as calendar-month dummies: temperature follows the real monthly means (not a
  # cosine), so sin/cos would leave part of the seasonal cycle in temperature and the "truth" would
  # differ from what forest-based DML targets (it can use month fully).  Same in slope scenarios.
  plr <- function(d) unname(coef(lm(y ~ dd + factor(month_num) + factor(year) + pr + reg2 + reg3, d))["dd"])
  cells <- big |> group_by(county_id, month_num, regime_code) |>
    summarise(n = n(), e = mean(cold), y1 = mean(f_true[cold == 1]), y0 = mean(f_true[cold == 0]), .groups = "drop") |>
    filter(e > 0, e < 1) |> mutate(tau = y1 - y0, wt = n * e * (1 - e))
  cells_all <- cells                                     # every cell with some overlap
  cells <- cells |> filter(n * e >= 10, n * (1 - e) >= 10)   # cells with >= 10 cold and >= 10 not cold
  nr <- big |> filter(near)
  county <- tibble(county_id = seq_len(w$K)) |>
    left_join(nr |> group_by(county_id) |> summarise(RD = -mean(a), n_near = n(), .groups = "drop"), by = "county_id") |>
    left_join(big |> group_by(county_id) |> group_modify(~ tibble(DML = plr(.x))) |> ungroup(), by = "county_id") |>
    left_join(cells |> group_by(county_id) |> summarise(CF = sum(wt * tau) / sum(wt), .groups = "drop"), by = "county_id") |>
    # a county with no cell meeting the >= 10 rule (e.g. warm Cabell with 20 copies) uses all its
    # overlapping cells, so every county has a causal-forest truth
    left_join(cells_all |> group_by(county_id) |> summarise(CF_all = sum(wt * tau) / sum(wt), .groups = "drop"), by = "county_id") |>
    mutate(CF = ifelse(is.na(CF), CF_all, CF)) |> select(-CF_all)
  state <- c(RD = -mean(nr$a), DML = plr(big), CF = sum(cells$wt * cells$tau) / sum(cells$wt))
  list(state = state, county = county)
}

# ---- 5. Estimators ---------------------------------------------------------------------------
NA4 <- c(est = NA_real_, se = NA_real_, lo = NA_real_, hi = NA_real_)
# ============================================================================================
# RD with county fixed effects, SE clustered by month (as in the real data)
#     county_fe = TRUE : y <- Y - (county mean of Y) + overall mean   -> subtracts each county's mean log ED rate
#                        (adding back the overall mean only shifts the level; the jump at the cutoff is unchanged)
#     cluster_by = "month": rdrobust(cluster = d$t)  -> SE clustered by month (t = month index 1..Tm)
#     Called in fit_all() as RD_countyFE (month) and RD_countyFE_clC (county, kept for comparison).
# ============================================================================================
rd_fit <- function(d, county_fe = FALSE, state = TRUE, cluster_by = "county") {
  y <- d$Y; if (county_fe) y <- y - ave(y, d$county_id) + mean(y)
  covs <- cbind(d$prcp, d$reg2, d$reg3); covs <- covs[, apply(covs, 2, sd) > 0, drop = FALSE]
  args <- list(y = y, x = d$tmin, c = CFG$cutoff, p = CFG$rd_p,
               covs = covs, kernel = "uniform", bwselect = "mserd")
  if (state) { args$cluster <- if (cluster_by == "month") d$t else d$county_id; args$masspoints <- "adjust" }
  f <- tryCatch(do.call(rdrobust::rdrobust, args), error = function(e) {
    if (state) return(NULL)
    args$bwselect <- NULL; args$h <- CFG$rd_county_fallback_h        # as in the real code
    tryCatch(do.call(rdrobust::rdrobust, args), error = function(e2) NULL) })
  if (is.null(f)) return(NA4)
  c(est = unname(f$coef[3]), se = unname(f$se[3]), lo = unname(f$ci[3, 1]), hi = unname(f$ci[3, 2]))
}
# calendar-year blocks of months (a final block shorter than 6 months joins the previous year)
year_block <- function(t) { b <- (t - 1) %/% 12; last <- max(b)
  if (sum(b == last) < 6 && last > 0) b[b == last] <- last - 1; b }
# cluster: "none", "county", "month", "twoway" (county x month), "year" (calendar-year blocks)
# Treatment-model diagnostics: R^2 of the prediction, and the share of the leftover (residual)
# treatment variation that lies BETWEEN months:  sum_t n_t (rbar_t - rbar)^2 / sum_i (r_i - rbar)^2
# ============================================================================================
# how well the treatment is predicted, and how much of the leftover is BETWEEN months
#     w = treatment (CF: cold status 0/1; DML: county-demeaned temperature), w_hat = model's prediction
#     d_r2      = 1 - var(leftover) / var(treatment)                   -> how well it is predicted
#     d_between = variance of the monthly means of the leftover / total -> share varying between months
#     Real data: d_between about 0.25 without month clusters, more than 0.5 with month clusters.
# ============================================================================================
treat_diag <- function(w, w_hat, month) {
  r <- w - w_hat; rb <- ave(r, month)
  c(d_r2 = 1 - sum(r^2) / sum((w - mean(w))^2), d_between = sum((rb - mean(r))^2) / sum((r - mean(r))^2))
}
# Month-clustered SE for an UNCLUSTERED DoubleML fit, from its scores (per repetition, then the
# DoubleML median aggregation).  With one observation per cluster this equals DoubleML's own SE.
# ============================================================================================
# DML fitted as before (no clusters); SE clustered by month computed from the SCORES
#     f = the fitted (unclustered) DoubleMLPLR object;  g = month index d$t
#     For each cross-fitting repetition r: psi = score of each observation, J = mean derivative,
#       se_r = sqrt( sum over months of (sum of psi within the month)^2 ) / (n * |J|)
#     then DoubleML's own rule for combining repetitions: se = sqrt(median(se_r^2 + (theta_r - median theta)^2)).
#     The estimate is NOT changed: only the SE.  With g = 1..n (one row per cluster) this equals DoubleML's SE.
# ============================================================================================
dml_cluster_se <- function(f, g) {
  th <- f$all_coef[1, ]; R <- length(th)
  se_r <- vapply(seq_len(R), function(r) {
    psi <- f$psi[, r, 1]; J <- mean(f$psi_a[, r, 1])
    sqrt(sum(rowsum(psi, g)^2)) / (length(psi) * abs(J)) }, numeric(1))
  th0 <- stats::median(th); c(est = th0, se = sqrt(stats::median(se_r^2 + (th - th0)^2)))
}
# cluster: "none", "county", "month", "twoway" (county x month), "year" (calendar-year blocks)
# Controls as in the real-data DML: prcp (county-demeaned), month_num, year, regimes.
# Returns est/se/lo/hi; for cluster = "none" also se_seT (month-clustered SE from the scores) and,
# for every fit, the treatment-model diagnostics d_r2 and d_between (temperature residual).
dml_fit <- function(d, trees, seed, cluster = "none") {
  # DML controls now match the real-data DML: prcp (county-demeaned), month_num, year, regimes.
  x <- c("pr", "month_num", "year", "reg2", "reg3")
  dm <- d |> group_by(county_id) |>
    mutate(y = Y - mean(Y), dd = tmin - mean(tmin), pr = prcp - mean(prcp)) |> ungroup() |>
    mutate(cl_county = county_id, cl_month = t, cl_year = year_block(t))
  x <- x[vapply(x, function(v) sd(dm[[v]]) > 0, logical(1))]
  ccols <- switch(cluster, none = NULL, county = "cl_county", month = "cl_month",
                  twoway = c("cl_county", "cl_month"), year = "cl_year")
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
  if (is.null(ccols)) {
    # same unclustered fit f; month-clustered SE from its scores (g = month index dm$t)
    out["se_seT"]   <- tryCatch(dml_cluster_se(f, dm$t)[["se"]], error = function(e) NA_real_)
    out["se_check"] <- tryCatch(dml_cluster_se(f, seq_len(nrow(dm)))[["se"]], error = function(e) NA_real_)  # should equal se
  }
  # R^2 of the temperature model and between-month share of its leftover (ml_m = temperature prediction)
  dg <- tryCatch({ mh <- f$predictions$ml_m
    rowMeans(vapply(seq_len(dim(mh)[2]), function(r) treat_diag(dm$dd, mh[, r, 1], dm$t), numeric(2))) },
    error = function(e) c(NA_real_, NA_real_))
  out[c("d_r2", "d_between")] <- dg
  out
}
# cluster: "none", "county" or "month" (grf: clusters change the subsampling and the SE)
cf_fit <- function(d, seed, cluster = "none") {
  X <- cbind(prcp = d$prcp, month_num = d$month_num, county_code = d$county_id, regime_code = d$regime_code)
  args <- list(X = X, Y = d$Y, W = d$cold, num.trees = CFG$cf_trees, honesty = TRUE,
               tune.parameters = CFG$cf_tune, num.threads = 1, seed = seed)
  if (cluster == "county") args$clusters <- d$county_id
  # Fitted WITH month clusters (CF_clT): grf grows each tree on whole months -> changes the ESTIMATE as well as the SE
  if (cluster == "month")  args$clusters <- d$t
  tryCatch(do.call(grf::causal_forest, args), error = function(e) NULL)
}
cf_ate <- function(cf, subset = NULL) {
  if (is.null(cf)) return(NA4)
  a <- tryCatch(grf::average_treatment_effect(cf, target.sample = "overlap", subset = subset),
                error = function(e) c(estimate = NA_real_, std.err = NA_real_))
  c(est = a[["estimate"]], se = a[["std.err"]], lo = a[["estimate"]] - 1.96 * a[["std.err"]],
    hi = a[["estimate"]] + 1.96 * a[["std.err"]])
}
# Overlap ATE recomputed from the forest's out-of-bag nuisances (grf's overlap estimator: regression of
# Y - Y.hat on W - W.hat) with a cluster-robust SE for any grouping g (HC1-type, G/(G-1) correction,
# as sandwich::vcovCL).  Used for CF_seT: unclustered forest, SE clustered by month.
# ============================================================================================
# causal forest fitted as before (no clusters); SE clustered by month from its scores
#     grf's overlap ATE = slope of (Y - Y.hat) on (W - W.hat), using the forest's out-of-bag predictions
#     Same slope (estimate unchanged), sandwich SE with scores summed within months g = d$t
#     Check: our estimate = grf's (to 1e-15); with g = 1..n our SE ~ grf's SE (ratio 0.95-1.00)
# ============================================================================================
cf_overlap_cl <- function(cf, g) {
  wr <- cf$W.orig - cf$W.hat; yr <- cf$Y.orig - cf$Y.hat
  X <- cbind(1, wr); fit <- lm.fit(X, yr); e <- fit$residuals; b <- fit$coefficients[[2]]
  B <- solve(crossprod(X)); U <- rowsum(X * e, g); G <- nrow(U); n <- nrow(X)
  V <- B %*% crossprod(U) %*% B * (G / (G - 1)) * ((n - 1) / (n - 2))
  c(est = b, se = sqrt(V[2, 2]))
}
# leftover cold status = W.orig - W.hat (cold status minus the forest's predicted probability of cold)
cf_diag <- function(cf, month) {
  if (is.null(cf)) return(c(d_r2 = NA_real_, d_between = NA_real_))
  treat_diag(cf$W.orig, cf$W.hat, month)
}

fit_all <- function(d, seed, county = CFG$county_fits) {
  # ---- ONE REPLICATION: every version is fitted here on the same data set d ----
  # cf (no clusters) and dml0 (no clusters) are the fits whose SE is then clustered by month;
  #     cfT / dT are the versions FITTED with month clusters (whole months held out) for comparison.
  # cf vs cfT are the forests without / with month clusters compared by cf_diag() below.
  cf <- cf_fit(d, seed); cfC <- cf_fit(d, seed, "county"); cfT <- cf_fit(d, seed, "month")
  dml0 <- dml_fit(d, CFG$dml_trees, seed)
  dC <- dml_fit(d, CFG$dml_trees, seed, "county"); dT <- dml_fit(d, CFG$dml_trees, seed, "month")
  d2 <- dml_fit(d, CFG$dml_trees, seed, "twoway")
  row4 <- function(v) v[c("est", "se", "lo", "hi")]
  seT <- function(est, se) c(est = est, se = se, lo = est - 1.96 * se, hi = est + 1.96 * se)
  # Month-clustered SEs are put on the package's own scale: multiplied by (package SE / our SE with one
  # observation per cluster).  The two differ by about 1% (DoubleML) and 1.2% (grf),
  # so DML vs DML_seT and CF vs CF_seT then differ by the month clustering only.
  # DML_seT = dml0's estimate with the month-clustered SE from its scores
  dml_seT <- dml0[["se_seT"]] * dml0[["se"]] / dml0[["se_check"]]
  # CF_seT = cf's estimate with the month-clustered SE from its scores
  cf_seT <- if (is.null(cf)) NA4 else {
    o <- cf_overlap_cl(cf, d$t); o1 <- cf_overlap_cl(cf, seq_len(nrow(d))); a <- cf_ate(cf)
    seT(a[["est"]], o[["se"]] * a[["se"]] / o1[["se"]]) }
  # RD_countyFE = county means subtracted + SE by month (real-data set-up); RD_countyFE_clC = SE by county
  # rows DML vs DML_seT vs DML_clT and CF vs CF_seT vs CF_clT are the three-way comparison
  st <- rbind(RD_paper = rd_fit(d, FALSE), RD_countyFE = rd_fit(d, TRUE, cluster_by = "month"),
              RD_countyFE_clC = rd_fit(d, TRUE, cluster_by = "county"),
              DML = row4(dml0), DML_seT = seT(dml0[["est"]], dml_seT),
              DML_clC = row4(dC), DML_clT = row4(dT), DML_cl2 = row4(d2),
              CF = cf_ate(cf), CF_seT = cf_seT, CF_clC = cf_ate(cfC), CF_clT = cf_ate(cfT))
  out <- data.frame(level = "state", county_id = NA_integer_, key = rownames(st), st, row.names = NULL)
  # diagnostics columns (NA where not applicable); check columns compare our recomputed SE / estimate
  # with the packages' own (DML: singleton-cluster SE vs DoubleML SE; CF: lm estimate and
  # singleton-cluster SE vs grf's overlap ATE and SE)
  out$d_r2 <- out$d_between <- out$chk_a <- out$chk_b <- NA_real_
  # diagnostics stored per row (d_r2, d_between); CF = without, CF_clT = with month clusters
  dg <- list(DML = dml0, DML_seT = dml0, DML_clC = dC, DML_clT = dT, DML_cl2 = d2,
             CF = cf_diag(cf, d$t), CF_seT = cf_diag(cf, d$t), CF_clC = cf_diag(cfC, d$t), CF_clT = cf_diag(cfT, d$t))
  for (k in names(dg)) { i <- out$key == k; out$d_r2[i] <- dg[[k]][["d_r2"]]; out$d_between[i] <- dg[[k]][["d_between"]] }
  i <- out$key == "DML"; out$chk_a[i] <- dml0[["se_check"]]; out$chk_b[i] <- dml0[["se"]]
  if (!is.null(cf)) { o1 <- cf_overlap_cl(cf, seq_len(nrow(d))); i <- out$key == "CF"
    out$chk_a[i] <- o1[["est"]] - out$est[i]; out$chk_b[i] <- o1[["se"]] / out$se[i] }
  if (county) {
    cty <- lapply(sort(unique(d$county_id)), function(i) {
      di <- d[d$county_id == i, ]
      r <- rbind(RD = rd_fit(di, FALSE, FALSE),
                 DML = row4(dml_fit(di, CFG$dml_trees_county, seed + i)),
                 CF = cf_ate(cf, d$county_id == i), CF_clT = cf_ate(cfT, d$county_id == i))
      data.frame(level = "county", county_id = i, key = rownames(r), r, row.names = NULL,
                 d_between = NA_real_, d_r2 = NA_real_, chk_b = NA_real_, chk_a = NA_real_) })
    out <- rbind(out, do.call(rbind, cty))
  }
  out
}

run_cell <- function(j, reps, cores = 1) {
  w <- make_world(j); tr <- truths(w); cl <- CELLS[j, ]
  one <- function(r) { o <- fit_all(gen_data(w, CFG$seed + r), CFG$seed + r); o$rep <- r; o }
  res <- if (cores > 1) parallel::mclapply(reps, one, mc.cores = cores, mc.preschedule = FALSE) else lapply(reps, one)
  bad <- vapply(res, inherits, logical(1), "try-error")
  if (any(bad)) stop("Replication(s) failed: ", paste(reps[bad], collapse = ","), "\n", as.character(res[[which(bad)[1]]]))
  res <- bind_rows(res)
  m <- sub("_.*", "", res$key)                                   # RD_paper / RD_countyFE -> RD
  st <- res$level == "state"
  res$truth <- NA_real_
  res$truth[st] <- tr$state[m[st]]
  res$truth[!st] <- mapply(function(k, i) tr$county[[k]][i], m[!st], res$county_id[!st])
  res$county_name <- ifelse(is.na(res$county_id), "Statewide", w$names[pmax(1, res$county_id)])
  attr(res, "truths") <- tr
  cbind(cl[rep(1, nrow(res)), c("cell", "setting", "K", "Tm", "dep", "shape")], res, row.names = NULL)
}

# ---- 6. Summaries ----------------------------------------------------------------------------
wilson <- function(k, n, z = 1.96) { p <- k / n; c0 <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n); cbind(pmax(0, c0 - h), pmin(1, c0 + h)) }
add_flags <- function(raw) raw |> mutate(sig = lo > 0 | hi < 0, covers = lo <= truth & truth <= hi,
                                         null_truth = abs(truth) < 1e-10)
summarise_state <- function(raw) {
  add_flags(raw) |> filter(level == "state") |>
    group_by(key, setting, K, Tm, dep, shape) |>
    summarise(R = sum(!is.na(est)), failed = sum(is.na(est)), truth = mean(truth),
              mean_est = mean(est, na.rm = TRUE), bias = mean(est - truth, na.rm = TRUE),
              sd_est = sd(est, na.rm = TRUE), mean_se = mean(se, na.rm = TRUE),
              rejection = mean(sig, na.rm = TRUE), coverage = mean(covers, na.rm = TRUE), .groups = "drop") |>
    mutate(rel_bias = ifelse(abs(truth) > 1e-10, bias / truth, NA), se_ratio = mean_se / sd_est,
           rej_lo = wilson(rejection * R, R)[, 1], rej_hi = wilson(rejection * R, R)[, 2])
}
# County level: does each method track county-specific effects?
#   coverage / rejection averaged over counties and replications; RMSE of county estimates;
#   tracking = correlation between county estimates and county truths within a replication;
#   any_sig = share of replications with at least one county significant.
summarise_county <- function(raw) {
  r <- add_flags(raw) |> filter(level == "county")
  per_rep <- r |> group_by(key, setting, K, Tm, dep, shape, rep) |>
    summarise(track = suppressWarnings(cor(est, truth, use = "complete.obs")),
              n_sig = sum(sig, na.rm = TRUE), fail = mean(is.na(est)), .groups = "drop")
  r |> group_by(key, setting, K, Tm, dep, shape) |>
    summarise(fits = n(), failed = mean(is.na(est)), mean_abs_truth = mean(abs(truth), na.rm = TRUE), no_truth = mean(is.na(truth)),
              sd_truth = sd(truth, na.rm = TRUE), bias = mean(est - truth, na.rm = TRUE),
              rmse = sqrt(mean((est - truth)^2, na.rm = TRUE)), mean_se = mean(se, na.rm = TRUE),
              coverage = mean(covers, na.rm = TRUE), rejection = mean(sig, na.rm = TRUE),
              right_sign = mean(sig & sign(est) == sign(truth), na.rm = TRUE), .groups = "drop") |>
    left_join(per_rep |> group_by(key, setting, K, Tm, dep, shape) |>
                summarise(tracking = mean(track, na.rm = TRUE), mean_n_sig = mean(n_sig),
                          any_sig = mean(n_sig > 0), .groups = "drop"),
              by = c("key", "setting", "K", "Tm", "dep", "shape"))
}
