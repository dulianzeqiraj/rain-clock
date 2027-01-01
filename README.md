# RAIN-CLOCK

Deterministic inputs for the flow and transport equations of an aquifer whose recharge is random.

This repository holds the MATLAB code, the input data and the stored results of the article *Deterministic
inputs for aquifer equations from random rainfall* (D. Zeqiraj), revised version of January 2027. The computed
numbers of the article are read from the files in `results/`. The list is `results/numbers_used.csv`, and
`rc_numbers` compares each entry with the stored result. The figures are drawn from the same files by
`rc_make_figures`, and the numbers of Tables 3 and 4 are written by `rc_tables`.

## What to look at

**Flow.** The flow equation can be driven by a deterministic series. The series must have the function W of the
random recharge at the decay rates of the aquifer, Theorem 1 (`rc_filter`, `rc_pulse_spacing`, `rc_fk_heads`).
The mean recharge switched on over an aquifer at rest gives the mean and the variance of the heads
(`rc_switch_on`, `rc_e2_heads`).

**Storage.** Storage delays the effect of the rain on the accumulated flow but does not change its long-term
variance, Theorem 2 (`rc_e3_storage`). The delay follows from the same switch-on run (`rc_lag_variance`).

**Concentration.** One run in the steady mean flow, read on the rain clock, gives the percentiles of the
concentration (`rc_clock_quantiles`, `rc_gamma_mean`, `rc_e1_det`).

**When the mean recharge is good enough.** This takes the variance time theta of the recharge, which
`rc_fk_rain` reads from a record of rainfall and temperature.

The functions `rc_fk_*` apply this to the aquifer of Fushë-Kuqe, Albania, with the recharge of 1981-2025.
They use the areal model of the aquifer in `matlab/fkcl`.

`rc_e1_det` also computes the expected concentration with the equation of the mean (`rc_poisson_mean`,
`rc_implicit`) and the variance of the clock along a path (`rc_path_share`). The article does not use these
parts. Their theory and their tests belong to a companion manuscript on the decline of contaminants, whose
code is in https://github.com/dulianzeqiraj/plume-rain-clock. One number of the article, the error of 5.4% in an
unconfined strip, is quoted from there.

## Running

All code is MATLAB. The results were computed with release R2026b on a laptop with 16 GB of memory; other
releases were not tried. The small map in Fig. 4 takes its coastline from the Mapping Toolbox. Everything
else needs MATLAB alone.

```matlab
cd matlab
rc_make_figures     % the figures from the stored results, a few minutes
rc_tables           % Tables 3 and 4 from the stored results
rc_numbers          % the computed numbers of the text against the stored results
rc_run_all          % every calculation again
```

Most of the time goes into the Monte Carlo solutions. The calculations were run function by function;
`rc_run_all` calls them in the right order. The random streams have fixed seeds. The calculations without a
long Monte Carlo run were repeated on the same laptop and gave the same numbers. Only run times change, and
two of them are printed in the article (16 minutes and 0.4 s).

| Function | Result | Used in |
|---|---|---|
| `rc_e1_mc`, `rc_e1_det` | `e1_mc_S*.mat`, `e1_det.*` | Section 3.4, Figs. 1 and 3 |
| `rc_e2_heads` | `e2_heads.*` | Section 3.2 |
| `rc_e3_storage`, `rc_e3_rain` | `e3_storage.*`, `e3_rain.json` | Section 3.3, Fig. 2 |
| `rc_e5_theta` | `e5_theta.*` | Section 2.6 |
| `rc_fk_flow` | none, computed when needed | Fig. 4 |
| `rc_fk_check` | `fk_check.json` | Section 4.1 |
| `rc_fk_rain` | `fk_rain.*` | Section 4.2, Fig. 5 |
| `rc_fk_heads` | `fk_heads.*` | Table 3 |
| `rc_fk_transport`, `rc_fk_param` | `fk_transport.*`, `fk_param.*` | Table 4, Sections 4.4 and 4.5, Figs. 6 and 7 |
| `rc_fk_mc`, `rc_fk_bands` | `fk_mc.mat`, `fk_bands.*` | Section 4.4, Figs. 6 and 7 |

`help` followed by the name of a function gives its inputs, outputs and units.

## Data

`data/power_monthly_41.65N_19.65E.csv` holds the monthly precipitation and temperature of 1981-2025 from the
POWER project of the NASA Langley Research Center (MERRA-2 cell of the site).

`data/Fushe_Kuqe_All_Data.xlsx` holds the hydrogeological data of the aquifer. The workbook belongs to the
Albanian Geological Survey and A. Beqiraj and is redistributed with their permission. Its column
`Piezometric_Level_m` is the depth to the aquifer of the DRASTIC method, not a head.

`data/derived` holds the shoreline from the GLOBE land mask (NOAA, public domain), the 20 000 prior draws of
the parameters of the areal model, the rivers of the maps (`rivers_osm_km.csv`, © OpenStreetMap contributors,
Open Database License) and the coefficients that turn the kilometres of the model into degrees
(`local_km_to_wgs84.csv`).

## License

The code is under the MIT license (see `LICENSE`). The license does not cover the workbook.
