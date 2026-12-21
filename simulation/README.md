# Simulation study: RD, DML and causal forests for county-month panels

This folder (`simulation/` in the NISS_IMSI_Work repository) holds the code for the simulation study in *[manuscript title]* (Osei, Murphy, Lee, et al.). The paper looks at how cold temperatures relate to overdose-related emergency department (ED) visits in West Virginia counties. The simulation compares three methods on data built to resemble the study data, where the true effects are known:

- regression discontinuity (**RD**);
- double machine learning (**DML**);
- the causal forest (**CF**).

Each method appears in several versions, depending on how the standard errors are clustered.

Everything runs in R. The paper's figures are drawn with a short Python script.

## Quick start

1. Install R (4.3 or later) and the packages below.
2. Open `simulation.Rproj` in RStudio, or `setwd()` to this folder.
3. Run `source("scripts/01_quick_check.R")`. It simulates one data set, checks it, and fits every method, which takes 1–2 minutes.

```r
install.packages(c("dplyr", "tidyr", "readr", "ggplot2", "data.table", "maps", "gridExtra",
                   "rdrobust", "DoubleML", "mlr3", "mlr3learners", "ranger", "grf"))
```

The figures also need Python 3 with `pandas`, `numpy` and `matplotlib`.

## What is where

| Folder / file | What it is |
|---|---|
| `R/sim_core.R` | **The simulation.** Design (80 scenarios), data-generating process, true values, estimators. Read this first. |
| `R/dml_sy.R` | The DML used in the paper (season as sin/cos of the month, plus year), in every version |
| `R/small_effect.R` | Scenarios with a smaller jump (−0.03) |
| `R/dml_check.R` | Comparison of six DML control sets (Supplement) |
| `R/runs.R` | The four runs and how to run one scenario of each |
| `R/plots.R` | Summary functions and quick-look plots |
| `scripts/00_make_calibration.R` | How the calibration numbers were made from the real data (needs the private data; you do not need to run it) |
| `scripts/01_quick_check.R` | Start here: one data set, checks, every method once |
| `scripts/02_run_laptop.R` | Run scenarios on your own computer (Windows, macOS or Linux) |
| `cluster/` | Run everything on a Slurm cluster (`submit.sh`, `run_cell.R`, `env.sh`) |
| `scripts/03_collect.R` | Gather finished scenarios into `results/<run>/` |
| `scripts/04_paper_numbers.R` | Every number in the paper's simulation tables → `results/paper/` |
| `scripts/05_paper_figures.py`, `scripts/06_county_maps.R` | The paper's figures → `figures/` |
| `data/` | Calibration numbers and county centroids (see *Data*) |
| `results/` | Results of our runs (see *Results*) |
| `figures/` | The figures as they appear in the paper |

## The simulation in brief

County *i*, month *t*:

Y<sub>it</sub> = μ<sub>i</sub> + 0.01·prcp<sub>it</sub> + ρ<sub>2</sub>R2<sub>t</sub> + ρ<sub>3</sub>R3<sub>t</sub> + α<sub>it</sub>·1(x<sub>it</sub> < c) + β<sub>it</sub>·x<sub>it</sub> + e<sub>it</sub>

where:

- Y is the log ED visit rate per 100,000 and x is the monthly minimum temperature (°F).
- c = 31.05 °F, ρ<sub>2</sub> = 0.24 and ρ<sub>3</sub> = −0.02 (policy regimes).
- The statewide jump below the cutoff is α<sub>0</sub> = −0.10 (−0.03 in the small-jump run). The slope is β<sub>0</sub> = 0.003 per °F.
- County effects vary smoothly in space around the statewide value.

**Scenarios.** The design crosses three factors, giving 80 scenarios with 200 replications each:

- 5 effect shapes: no effect; no statewide effect but counties vary; jump; slope; jump + slope.
- 4 dependence settings: independent; spatial; WV-realistic; spatio-temporal.
- 4 panel sizes (counties × months): 19 × 49 is the study size; 19 × 120, 55 × 49 and 55 × 120 are larger.

`R/sim_core.R` has the full description in its header.

**Seeds.** Replication *r* of every scenario uses seed `20261110 + r`. Any replication therefore gives the same numbers on any machine, in any order.

## Reproducing the paper

There are two ways to reproduce the paper's results.

**A. From our results (minutes).**

```sh
Rscript scripts/04_paper_numbers.R       # tables -> results/paper/
python3 scripts/05_paper_figures.py      # figures -> figures/
Rscript scripts/06_county_maps.R
```

**B. From scratch.** The full study took about 3,500 core-hours, so run it on a cluster:

```sh
bash cluster/submit.sh check main        # edit cluster/env.sh first
bash cluster/submit.sh run main          # then: dmlsy, smalleffect, dmlcheck
bash cluster/submit.sh collect main      # -> results/main/   (or: Rscript scripts/03_collect.R main)
```

After that, run the three commands in A. To run a few scenarios on a laptop, use `scripts/02_run_laptop.R`. For example, one study-size scenario with 200 replications takes about 1 hour on 8 cores. Results from the laptop and the cluster are identical and can be mixed.

| Run | Scenarios | Used in the paper for |
|---|---|---|
| `main` | 80 | RD and causal forest, statewide and county |
| `dmlsy` | 80 + 16 | every DML result (sin/cos month + year) |
| `smalleffect` | 16 | jump of −0.03 (Supplement) |
| `dmlcheck` | 48 | choice of DML season controls (Supplement) |

### Paper item → file

| Paper | File | Notes |
|---|---|---|
| Main-text statewide figure | `figures/sim_main_relerr.pdf` | |
| Main-text county figure | `figures/sim_main_county_relerr.pdf` | |
| Statewide tables (Supplement) | `results/paper/statewide_summary.csv` | columns `rel_bias`, `sd`, `rej`, `cov`, `se_ratio`; filter by `key`, `dep`, `shape`, `P` |
| County tables (Supplement) | `results/paper/county_summary.csv`, `county_by_county.csv` | |
| Jump of −0.03 | `results/paper/statewide_summary.csv` | shapes `jump03`, `mixed03` |
| | `figures/sim_supp_power_small.pdf` | |
| DML season controls | `results/dmlcheck/summary_statewide.csv` | rows `noise_free == FALSE`, `se_type == "plain"` |
| Other supplement figures | `figures/sim_supp_*.pdf`, `sim_county_*.pdf` | |
| | `figures/sim_map_alpha.pdf` | a copy of `results/main/map_alpha.pdf`, written by `03_collect.R main` |

The supplement's comparison of simulated and real spatial correlation uses the private ED data, so it cannot be reproduced from this repository.

**Check.** WV-realistic setting, jump + slope, 19 × 49: the relative bias is +6% for RD with county fixed effects, +15% for DML and +12% for the causal forest (`statewide_summary.csv`).

## Data

The real county-month ED visit counts are **not public and are not in this repository**. The simulation uses only a few numbers derived from them. These are in `data/calibration/`, written by `scripts/00_make_calibration.R`:

| File | Contents |
|---|---|
| `scalars.csv` | Noise SDs, the state-level mean log ED rate, and the spread of county levels and temperature offsets |
| `month_tmin.csv` | Mean minimum temperature of each calendar month (12 numbers) |
| `study_counties.csv` | The 19 study counties: an adjusted mean log ED rate and a mean temperature offset for each |
| `data/wv_county_centroids.csv` | County centroid coordinates, used for distances between counties |

The values are written to full precision, so the simulation reproduces the original runs exactly. We checked that simulated data, county effects and true values are bit-for-bit identical to those produced from the raw data.

## Results

`results/<run>/` holds what `scripts/03_collect.R` wrote for our runs:

- `estimates_statewide.csv.gz`: every statewide estimate, one row per replication × estimator version.
- `summary_statewide.csv`: summaries of those estimates.
- `cell_timings.csv`: computing time per scenario.

The county-level estimates (`estimates_county.csv.gz`, about 160 MB) are too large for GitHub. They are attached to the repository's **Releases** page as `county_estimates.zip`. Unzip it inside the `simulation/` folder (it fills `results/`) only if you want to recompute the county tables. The county tables in `results/paper/` are already included.

**Column names**

| Column | Meaning |
|---|---|
| `key` | Estimator version (listed in the header of `R/sim_core.R`) |
| `dep` | Dependence setting |
| `shape` | Effect shape |
| `K`, `Tm` | Counties and months |
| `est`, `se`, `lo`, `hi` | Estimate, standard error and 95% interval |
| `truth` | The true value that estimator targets |

## License and citation

The code is released under the MIT License (see `LICENSE`). If you use it, please cite the paper.
