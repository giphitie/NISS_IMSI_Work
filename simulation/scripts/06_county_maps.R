# =============================================================================
#  06_county_maps.R  --  Supplement: maps of per-county false alarms, power and coverage (19 x 49)
#  Use:  Rscript scripts/06_county_maps.R      (after 04_paper_numbers.R)
#  In:   results/paper/county_by_county.csv     Out: figures/sim_county_maps.pdf (+ .png)
#  Needs: ggplot2, dplyr, tidyr, maps; gridExtra (optional, to put the three maps on one page)
# =============================================================================
if (!file.exists("R/sim_core.R")) stop("Run from the simulation folder.")
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(tidyr) })
dir.create("figures", showWarnings = FALSE)
lab <- c(RD = "RD", DMLsy = "DML", CF = "Causal forest", CF_clT = "CF, fitted by month")
M <- read.csv("results/paper/county_by_county.csv") |> filter(P == "19x49") |>
  mutate(method = lab[key], fa = 100 * fa, power = 100 * power, cov = 100 * cov)
poly <- map_data("county", "west virginia") |> mutate(county = tools::toTitleCase(subregion))
L <- M |> select(method, county, fa, power, cov) |>
  pivot_longer(c(fa, power, cov), names_to = "metric", values_to = "v") |>
  mutate(metric = factor(metric, c("fa", "power", "cov"), c("False alarms (%)", "Power, jump + slope (%)", "Coverage (%)")),
         method = factor(method, lab))
mk <- function(met, lim, mid = NULL) {
  dd <- poly |> inner_join(L |> filter(metric == met), by = "county", relationship = "many-to-many")
  p <- ggplot() + geom_polygon(data = poly, aes(long, lat, group = group), fill = "grey95", colour = "grey80", linewidth = 0.15) +
    geom_polygon(data = dd, aes(long, lat, group = group, fill = v), colour = "white", linewidth = 0.25) +
    facet_wrap(~method, nrow = 1) + coord_quickmap() + theme_void(base_size = 13) +
    labs(fill = NULL, title = met) + theme(plot.title = element_text(size = 14, face = "bold"), strip.text = element_text(size = 12),
                                           legend.key.height = unit(0.7, "cm"), legend.text = element_text(size = 11))
  if (is.null(mid)) p + scale_fill_gradient(low = "#e8f1fc", high = "#1f5fa8", limits = lim)
  else p + scale_fill_gradient2(low = "#1f5fa8", mid = "white", high = "#c0392b", midpoint = mid, limits = lim)
}
p1 <- mk("False alarms (%)", c(0, 15), mid = 5)        # grey counties: not among the 19 study counties
p2 <- mk("Power, jump + slope (%)", c(0, 45))
p3 <- mk("Coverage (%)", c(80, 100), mid = 95)
draw <- function() if (requireNamespace("gridExtra", quietly = TRUE)) gridExtra::grid.arrange(p1, p2, p3, ncol = 1) else { print(p1); print(p2); print(p3) }
pdf("figures/sim_county_maps.pdf", width = 12, height = 8.5); draw(); invisible(dev.off())
png("figures/sim_county_maps.png", width = 1200, height = 850); draw(); invisible(dev.off())
cat("Wrote figures/sim_county_maps.pdf\n")
