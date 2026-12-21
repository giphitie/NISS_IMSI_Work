# =============================================================================
#  00_make_calibration.R  --  turn the real data into the few numbers the simulation needs
#
#  YOU DO NOT NEED TO RUN THIS.  Its output is already in data/calibration/.
#  It needs the county-month ED visit data (data/private/wv_ed_noaa_merged.csv), which
#  is not public and is not in this repository.  It is included so you can see exactly
#  how every calibration number was obtained.
#
#  Inputs (data/private/, not shared):
#    wv_ed_noaa_merged.csv   county x month: ED visits, min temperature (F), precipitation (in)
#    co-est2025-pop-54.xlsx  Census county population estimates for West Virginia
#  Outputs (data/calibration/, shared):
#    scalars.csv        one row per number (noise SDs, mean level, spreads between counties)
#    month_tmin.csv     mean minimum temperature for each calendar month (12 rows)
#    study_counties.csv the 19 study counties: level and temperature offset
#  Run from the simulation folder:  Rscript scripts/00_make_calibration.R
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(readr); library(readxl) })
dir.create("data/calibration", showWarnings = FALSE, recursive = TRUE)

# ---- 1. Read the data and pick the 19 study counties ----------------------------------------
real <- read_csv("data/private/wv_ed_noaa_merged.csv", show_col_types = FALSE) |>
  rename(tmin = `Min Temp (F)`, prcp = `Precipitation (in)`) |> filter(!is.na(tmin)) |>
  mutate(date = as.Date(paste0(date, "-01")), month_num = as.integer(format(date, "%m")))
# Study counties: complete series Jan 2022 - Jan 2026 (49 months), at least 294 visits in total,
# Hancock excluded (as in the manuscript).
keep <- real |> group_by(county_name) |>
  summarise(start = min(date), end = max(date), total = sum(ED_visits, na.rm = TRUE), .groups = "drop") |>
  filter(start == as.Date("2022-01-01"), end == as.Date("2026-01-01"), total >= 294, county_name != "Hancock") |>
  pull(county_name) |> sort()
stopifnot(length(keep) == 19)
pop <- read_xlsx("data/private/co-est2025-pop-54.xlsx", range = "A5:B60", col_names = c("county_name", "pop")) |>
  mutate(county_name = sub("^\\.", "", sub(" County, West Virginia", "", county_name)))
r <- real |> filter(county_name %in% keep) |> left_join(pop, by = "county_name") |>
  mutate(Y = log((ED_visits + 1) / pop * 1e5),                       # log ED rate per 100,000
         reg2 = as.integer(date >= as.Date("2023-01-01") & date < as.Date("2023-10-01")),
         reg3 = as.integer(date >= as.Date("2023-10-01")), regime = 1L + reg2 + 2L * reg3,
         Y = ifelse(county_name == "Cabell" & date == as.Date("2023-10-01"), NA, Y))   # data error, dropped

# ---- 2. The calibration numbers ----------------------------------------------------------------
fy <- lm(Y ~ factor(county_name):factor(regime) + factor(month_num) + prcp, r)   # outcome noise SD
ft <- lm(tmin ~ factor(county_name) + factor(month_num), r)                      # temperature noise SD
fs <- lm(tmin ~ cos(2 * pi * (month_num - 1) / 12), r)                           # seasonal summary (reported only)
off <- tapply(r$tmin, r$county_name, mean) - mean(r$tmin)                        # county temperature offsets
rr <- r[!is.na(r$Y), ]
fl <- lm(Y ~ 0 + factor(county_name) + reg2 + reg3 + tmin, rr)                   # county levels
lev <- coef(fl)[paste0("factor(county_name)", keep)]
scalars <- c(
  sd_e      = sigma(fy),                    # SD of the outcome noise
  sd_w      = sigma(ft),                    # SD of the temperature anomalies
  mu_int    = mean(lev),                    # state-level mean of the log ED rate (mu0)
  mu_sd     = sd(tapply(r$Y, r$county_name, mean, na.rm = TRUE)),   # spread of county levels (36 non-study counties)
  off_sd    = sd(off),                      # spread of temperature offsets (36 non-study counties)
  t_mean    = unname(coef(fs)[1]), t_amp = -unname(coef(fs)[2]),
  mean_Y    = mean(r$Y, na.rm = TRUE), mean_rate = mean(exp(r$Y), na.rm = TRUE))

# %.17g writes every double exactly, so the simulation reproduces the original run bit for bit
fmt <- function(x) sprintf("%.17g", x)
write_csv(data.frame(name = names(scalars), value = fmt(scalars)), "data/calibration/scalars.csv")
write_csv(data.frame(month = 1:12, tmin_mean = fmt(as.numeric(tapply(r$tmin, r$month_num, mean)))),
          "data/calibration/month_tmin.csv")
write_csv(data.frame(county_name = keep, level = fmt(unname(lev)), temp_offset = fmt(unname(off[keep]))),
          "data/calibration/study_counties.csv")
cat("Calibration written to data/calibration/\n")
print(signif(scalars, 4))
