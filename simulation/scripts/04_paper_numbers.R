# =============================================================================
#  04_paper_numbers.R  --  every number in the paper's simulation tables, from results/
#
#  Use:  Rscript scripts/04_paper_numbers.R        (after scripts/03_collect.R for main, dmlsy, smalleffect)
#  In:   results/{main,dmlsy,smalleffect}/estimates_statewide.csv.gz and estimates_county.csv.gz
#  Out:  results/paper/
#    statewide_summary.csv  per estimator version (key) x dependence setting (dep) x effect (shape)
#                           x panel size (P = counties x months):
#                           R replications, truth, mean and SD of the estimates, 2.5% / 97.5% quantiles,
#                           mean SE, rej = share with the 95% interval excluding 0 (false alarms when
#                           there is no effect, power otherwise), cov = coverage of the truth,
#                           rel_bias = (mean - truth) / truth, se_ratio = mean SE / SD,
#                           mc_rel_bias = Monte Carlo SE of rel_bias
#    county_summary.csv     county-level estimates per key x dep x P: fa = false alarms per county
#                           (no-effect scenario), fwer = share of replications with at least one county
#                           significant, power and cov (coverage) for the method's own effect (jump for
#                           RD and CF, slope for DML), med_relerr = median relative error,
#                           rank_corr = mean Spearman correlation of county estimates with county truths
#    county_by_county.csv   WV-realistic, 19 x 49 and 55 x 120, per key and county: fa, power and cov
#                           (jump + slope), median relative error and the quantiles of the relative error
#                           (lo = 2.5%, q1, med, q3, hi = 97.5%) used for the county boxplots
#  Conventions: a failed fit (no estimate) counts as not significant and not covering; relative
#  errors are in units of the truth (x 100 = %).  Keys: RD_paper, RD_countyFE, ... (R/sim_core.R);
#  DMLsy* = the paper's DML (R/dml_sy.R).
# =============================================================================
if (!file.exists("R/sim_core.R")) stop("Run from the simulation folder.")
suppressPackageStartupMessages(library(data.table))
rd <- function(run, level) {
  f <- file.path("results", run, sprintf("estimates_%s.csv.gz", level))
  if (!file.exists(f)) stop(f, " is missing.  Run scripts/03_collect.R ", run,
                            if (level == "county") " (or download the county estimates, see README)", call. = FALSE)
  fread(f, na.strings = "", select = c("cell", "K", "Tm", "dep", "shape", "key", "rep", "est", "se", "lo", "hi", "truth",
                                       if (level == "county") "county_name"))
}
flags <- function(d) d[, `:=`(P = paste0(K, "x", Tm),
                              sig = !is.na(lo) & !is.na(hi) & (lo > 0 | hi < 0),
                              cov = !is.na(lo) & !is.na(hi) & lo <= truth & truth <= hi)][]
q <- function(x, p) unname(quantile(x, p, na.rm = TRUE))
OUT <- file.path("results", "paper"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# ---- statewide --------------------------------------------------------------------------------
S <- flags(rbind(rd("main", "statewide"), rd("dmlsy", "statewide"), rd("smalleffect", "statewide")))
T <- S[, .(R = .N, truth = mean(truth), mean = mean(est, na.rm = TRUE), sd = sd(est, na.rm = TRUE),
           q025 = q(est, 0.025), q975 = q(est, 0.975), mean_se = mean(se, na.rm = TRUE),
           rej = mean(sig), cov = mean(cov)), by = .(key, dep, shape, P)]
T[, `:=`(rel_bias = fifelse(abs(truth) > 1e-12, (mean - truth) / truth, NA_real_), se_ratio = mean_se / sd,
         mc_rel_bias = fifelse(abs(truth) > 1e-12, sd / sqrt(R) / abs(truth), NA_real_))]
setorder(T, key, dep, shape, P); fwrite(T, file.path(OUT, "statewide_summary.csv"))

# ---- county level (main scenarios; the paper's DML is DMLsy) -------------------------------------
# The county estimates are large (about 160 MB) and are not in the GitHub repository; download them
# from the repository's Releases page (see README).  Without them the county tables already in
# results/paper/ are kept.
have_county <- all(file.exists(file.path("results", c("main", "dmlsy"), "estimates_county.csv.gz")))
if (!have_county) {
  cat("County estimates not found: kept results/paper/county_summary.csv and county_by_county.csv as they are.\n")
} else {
  C <- flags(rbind(rd("main", "county"), rd("dmlsy", "county")[cell <= 80]))
  C <- C[key %in% c("RD", "DMLsy", "CF", "CF_clT")]
  own <- c(RD = "jump", DMLsy = "slope", CF = "jump", CF_clT = "jump")
  C[, relerr := (est - truth) / truth]
  CT <- C[, {
    n <- .SD[shape == "null"]; o <- .SD[shape == own[[.BY$key]]]
    .(fa = mean(n$sig), fwer = mean(n[, any(sig), by = rep]$V1), power = mean(o$sig), cov = mean(o$cov),
      med_relerr = median(o$relerr, na.rm = TRUE),
      rank_corr = mean(o[, suppressWarnings(cor(est, truth, method = "spearman", use = "complete.obs")), by = rep]$V1, na.rm = TRUE))
  }, by = .(key, dep, P)]
  setorder(CT, key, dep, P); fwrite(CT, file.path(OUT, "county_summary.csv"))

  M <- C[dep == "wv_realistic" & P %in% c("19x49", "55x120"), {
    n <- .SD[shape == "null"]; m <- .SD[shape == "mixed"]
    .(fa = mean(n$sig), power = mean(m$sig), cov = mean(m$cov), truth = m$truth[1],
      lo = q(m$relerr, 0.025), q1 = q(m$relerr, 0.25), med = q(m$relerr, 0.5), q3 = q(m$relerr, 0.75), hi = q(m$relerr, 0.975),
      n = sum(!is.na(m$relerr)))
  }, by = .(key, P, county = county_name)]
  setorder(M, key, P, county); fwrite(M, file.path(OUT, "county_by_county.csv"))
}
cat("Wrote", paste(list.files(OUT, "csv$"), collapse = ", "), "to", normalizePath(OUT), "\n")
