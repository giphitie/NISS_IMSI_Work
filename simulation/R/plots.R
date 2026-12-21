# =============================================================================
#  plots.R  --  figures and tables for the county-level study (RD, DML, causal forest)
# =============================================================================
theme_set(theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank(),
          strip.background = element_rect(fill = "grey93", colour = NA),
          strip.text = element_text(face = "bold"), legend.position = "bottom"))
DEP_COL <- c(independent = "#1F5FA8", spatial = "#E67E22", wv_realistic = "#1B9E77", spatiotemporal = "#7570B3")
SHORT <- c("WV (19 x 49)" = "19x49", "More months (19 x 120)" = "19x120", "More counties (55 x 49)" = "55x49", "Both (55 x 120)" = "55x120")
# Each method is judged on the effect it is built for ("its own effect").
TARGET <- c(RD_paper = "jump", RD_countyFE = "jump", RD_countyFE_clC = "jump", RD = "jump",
            DML = "slope", DML_seT = "slope", DML_clC = "slope", DML_clT = "slope", DML_cl2 = "slope", DML_clY = "slope",
            CF = "jump", CF_seT = "jump", CF_clC = "jump", CF_clT = "jump")

save_table <- function(x, dir, name, show = 30) {
  readr::write_csv(x, file.path(dir, paste0(name, ".csv")))
  cat("\n---", name, "---\n"); print(head(as.data.frame(x), show), row.names = FALSE, digits = 3)
  if (nrow(x) > show) cat("... (", nrow(x) - show, " more rows in ", name, ".csv)\n", sep = "")
}
save_plot <- function(p, dir, name, w = 12, h = 6) {
  ggsave(file.path(dir, paste0(name, ".pdf")), p, width = w, height = h)
  if (interactive()) print(p); cat("Saved figure:", name, ".pdf\n", sep = "")
}
prep <- function(s, keys = unique(c(STATE_KEYS, COUNTY_KEYS))) s |> filter(key %in% keys) |>
  mutate(set = factor(SHORT[setting], SHORT), dep = factor(dep, names(DEP_COL)), method = factor(LABELS[key], LABELS[keys]))
dep_scale <- function() list(scale_colour_manual(values = DEP_COL, labels = DEP_LABELS, name = NULL),
                             guides(colour = guide_legend(nrow = 1)))
ref <- function(metric, y) geom_hline(data = data.frame(metric = metric, y = y), aes(yintercept = y), linetype = 2, colour = "grey40")

# ---- Statewide ---------------------------------------------------------------------------
# false alarms: "null" shape (no effect anywhere); power: each method's own effect
plot_state_rates <- function(s) {
  d <- prep(s, STATE_KEYS) |> filter(shape == "null" | shape == TARGET[key]) |>
    mutate(metric = factor(ifelse(shape == "null", "False-alarm rate (no effect)", "Power (method's own effect)"),
                           c("False-alarm rate (no effect)", "Power (method's own effect)")))
  ggplot(d, aes(set, rejection, colour = dep, group = dep)) +
    ref(factor(levels(d$metric), levels(d$metric)), c(0.05, 0.80)) +
    geom_errorbar(aes(ymin = rej_lo, ymax = rej_hi), width = 0, alpha = 0.4) +
    geom_line() + geom_point(size = 1.8) + facet_grid(metric ~ method, scales = "free_y") + dep_scale() +
    scale_y_continuous(labels = scales::percent) +
    labs(x = "Panel (counties x months)", y = NULL, title = "Statewide estimates: false alarms and power",
         subtitle = "% of replications whose 95% CI excludes 0.  RD and CF: jump -0.10; DML: slope 0.003 per F")
}
plot_state_bias_cov <- function(s) {
  d <- prep(s, STATE_KEYS) |> filter(shape == TARGET[key]) |>
    transmute(set, dep, method, `Relative bias (%)` = 100 * rel_bias, `Coverage (%)` = 100 * coverage) |>
    bind_rows(prep(s, STATE_KEYS) |> filter(shape == "null") |> transmute(set, dep, method, `SE / SD` = se_ratio)) |>
    pivot_longer(c(`Relative bias (%)`, `Coverage (%)`, `SE / SD`), names_to = "metric", values_to = "v") |>
    filter(!is.na(v)) |> mutate(metric = factor(metric, c("Relative bias (%)", "Coverage (%)", "SE / SD")))
  ggplot(d, aes(set, v, colour = dep, group = dep)) + ref(factor(levels(d$metric), levels(d$metric)), c(0, 95, 1)) +
    geom_line() + geom_point(size = 1.8) + facet_grid(metric ~ method, scales = "free_y") + dep_scale() +
    labs(x = "Panel (counties x months)", y = NULL, title = "Statewide estimates: bias, coverage, SE honesty")
}

# ---- County level ------------------------------------------------------------------------
# One row per method x panel x setting, pooled over all counties and replications.
county_metrics <- function(raw) {
  r <- add_flags(raw) |> filter(level == "county", !is.na(est))
  own <- r |> filter(shape == TARGET[key]) |> group_by(key, setting, dep) |>
    summarise(power = mean(sig), right_sign = mean(sig & sign(est) == sign(truth)), coverage = mean(covers),
              med_bias_pct = 100 * median(est - truth) / c(jump = abs(SHAPES$alpha0[SHAPES$shape == "jump"]), slope = SHAPES$beta0[SHAPES$shape == "slope"])[TARGET[key[1]]],
              n_est = n(), .groups = "drop")
  nul <- r |> filter(shape == "null") |> group_by(key, setting, dep) |>
    summarise(fpr = mean(sig), cov_null = mean(covers), .groups = "drop")
  fw <- r |> filter(shape == "null") |> group_by(key, setting, dep, rep) |> summarise(any = any(sig), .groups = "drop") |>
    group_by(key, setting, dep) |> summarise(fwer = mean(any), .groups = "drop")
  het <- r |> filter(shape == "null_het") |> group_by(key, setting, dep) |>
    summarise(sig_null_het = mean(sig), .groups = "drop")
  Reduce(function(a, b) full_join(a, b, by = c("key", "setting", "dep")), list(own, nul, fw, het))
}
plot_county <- function(cm) {
  lv <- c("False-alarm rate (%)", "Power (%)", "Median bias (% of statewide effect)", "Coverage (%)")
  d <- prep(cm, COUNTY_KEYS) |> transmute(set, dep, method, `False-alarm rate (%)` = 100 * fpr, `Power (%)` = 100 * power,
                                          `Median bias (% of statewide effect)` = med_bias_pct, `Coverage (%)` = 100 * coverage) |>
    pivot_longer(-c(set, dep, method), names_to = "metric", values_to = "v") |> filter(!is.na(v)) |>
    mutate(metric = factor(metric, lv))
  ggplot(d, aes(set, v, colour = dep, group = dep)) + ref(factor(lv, lv), c(5, 5, 0, 95)) +
    geom_line() + geom_point(size = 1.8) + facet_grid(metric ~ method, scales = "free_y") + dep_scale() +
    labs(x = "Panel (counties x months)", y = NULL, title = "County-level estimates (each method's own effect)",
         subtitle = "Each dot pools all county estimates of one scenario (counties x replications)")
}
# County estimates vs truths, pooled over replications, for one scenario
plot_county_scatter <- function(raw, setting_ = "WV (19 x 49)", dep_ = "wv_realistic") {
  d <- raw |> filter(level == "county", setting == setting_, dep == dep_, shape == TARGET[key]) |>
    group_by(key, county_id) |> summarise(truth = mean(truth), med = median(est, na.rm = TRUE),
                                          q1 = quantile(est, .25, na.rm = TRUE), q3 = quantile(est, .75, na.rm = TRUE), .groups = "drop") |>
    mutate(method = factor(LABELS[key], LABELS[COUNTY_KEYS]))
  ggplot(d, aes(truth, med)) + geom_abline(linetype = 2) +
    geom_errorbar(aes(ymin = q1, ymax = q3), width = 0, colour = "grey60") + geom_point(colour = "#B2182B") +
    facet_wrap(~method, scales = "free", nrow = 1) +
    labs(x = "County true value", y = "County estimate (median and IQR over reps)",
         title = sprintf("County estimates vs county truths: %s, %s", setting_, DEP_LABELS[dep_]),
         subtitle = "Dashed line = estimate equals truth")
}

# ---- Maps of the county effects --------------------------------------------------------------
# The effects alpha_it (jump) and beta_it (slope) used to build the data: all 55 counties, the
# 19 study counties outlined.  Uses ggplot2::map_data (needs the 'maps' package); if 'maps' is
# missing, counties are drawn as points at their centroids instead.
effect_long <- function(w, comp, months) {
  m <- w[[comp]]                                                       # K x Tm
  data.frame(county_name = rep(w$names, length(months)), month = rep(months, each = w$K),
             value = as.vector(m[, months, drop = FALSE]))
}
map_layer <- function(d, fill_lab, mid, diverging = TRUE) {
  key <- function(x) tolower(gsub("[ .]", "", x))
  d$region_key <- key(d$county_name); study <- key(STUDY_COUNTIES)
  if (requireNamespace("maps", quietly = TRUE)) {
    poly <- ggplot2::map_data("county", "west virginia")
    g <- left_join(poly, d, by = c("subregion" = "region_key"), relationship = "many-to-many")
    p <- ggplot(g, aes(long, lat, group = interaction(group, panel))) + geom_polygon(aes(fill = value), colour = "white", linewidth = 0.15) +
      geom_polygon(data = subset(g, subregion %in% study), fill = NA, colour = "black", linewidth = 0.35) + coord_quickmap()
  } else {
    g <- left_join(d, CENT, by = "county_name")
    p <- ggplot(g, aes(lon, lat)) + geom_point(aes(colour = value, shape = region_key %in% study), size = 3.5) +
      scale_shape_manual(values = c(`TRUE` = 15, `FALSE` = 16), labels = c("other", "study county"), name = NULL) + coord_quickmap()
  }
  fill <- if (diverging) scale_fill_gradient2(low = "#2166AC", mid = "grey95", high = "#B2182B", midpoint = mid, name = fill_lab)
          else scale_fill_viridis_c(option = "magma", direction = -1, name = fill_lab)
  col <- if (diverging) scale_colour_gradient2(low = "#2166AC", mid = "grey95", high = "#B2182B", midpoint = mid, name = fill_lab)
         else scale_colour_viridis_c(option = "magma", direction = -1, name = fill_lab)
  p + fill + col + theme_void(base_size = 10) +
    theme(strip.text = element_text(face = "bold", size = 9), legend.position = "right", plot.title = element_text(face = "bold"))
}
# (1) Effect values: fixed over time vs spatio-temporal snapshots and the spatio-temporal mean
plot_effect_maps <- function(comp = c("alpha", "beta"), months = c(1, 13, 25, 49)) {
  comp <- match.arg(comp)
  cellj <- function(dep) CELLS$cell[CELLS$setting == "Both (55 x 120)" & CELLS$dep == dep & CELLS$shape == "mixed"]
  wf <- make_world(cellj("wv_realistic")); wt <- make_world(cellj("spatiotemporal"))
  base <- c(alpha = SHAPES$alpha0[SHAPES$shape == "mixed"], beta = SHAPES$beta0[SHAPES$shape == "mixed"])[[comp]]
  d <- bind_rows(effect_long(wf, comp, 1) |> mutate(panel = "Fixed over time"),
                 effect_long(wt, comp, months) |> mutate(panel = paste("Spatio-temporal, month", month)),
                 data.frame(county_name = wt$names, value = rowMeans(wt[[comp]]), panel = "Spatio-temporal, mean over 120 months"))
  d$panel <- factor(d$panel, unique(d$panel))
  lab <- c(alpha = "jump\nalpha_it", beta = "slope\nbeta_it")[[comp]]
  map_layer(d, lab, base) + facet_wrap(~panel, nrow = 2) +
    labs(title = sprintf("County %s effects (statewide value %s every month); study counties outlined",
                         c(alpha = "jump", beta = "slope")[[comp]], base))
}
# (2) How much each county's effect moves over time in the spatio-temporal setting
plot_effect_sd_maps <- function() {
  cellj <- CELLS$cell[CELLS$setting == "Both (55 x 120)" & CELLS$dep == "spatiotemporal" & CELLS$shape == "mixed"]
  wt <- make_world(cellj)
  d <- bind_rows(data.frame(county_name = wt$names, value = apply(wt$alpha, 1, sd) / CFG$het_sd[["alpha"]], panel = "Jump alpha_it"),
                 data.frame(county_name = wt$names, value = apply(wt$beta, 1, sd) / CFG$het_sd[["beta"]], panel = "Slope beta_it"))
  map_layer(d, "SD over months\n(in units of the\ncounty SD)", NA, diverging = FALSE) + facet_wrap(~panel) +
    labs(title = "Spatio-temporal setting: month-to-month SD of each county's effect",
         subtitle = "1 = moves as much over time as counties differ from each other")
}
