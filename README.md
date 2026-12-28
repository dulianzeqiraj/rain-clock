# RAIN-CLOCK

Deterministic inputs for the flow and transport equations of an aquifer whose recharge is random.

This repository holds the MATLAB code, the input data and the stored results of the article *Deterministic
inputs for aquifer equations from random rainfall* (D. Zeqiraj). Every computed number of the article is
read from a file in `results/`. The list is `results/numbers_used.csv`, and `rc_numbers` compares each entry
with the stored result. The figures are drawn from the same files by `rc_make_figures`, and the cells of
Tables 2 to 6 are written by `rc_tables`.

## What to look at

The two equations of the article need two different things from the rain.

The flow equation can be driven by a deterministic series. The series must have the function W of the
random recharge at the recession rates of the aquifer (`rc_filter`, `rc_pulse_spacing`). The mean recharge
switched on over an aquifer at rest gives the covariance of the heads (`rc_switch_on`, `rc_e2_heads`).

For the transport equation no series gives the expected concentration. An equation gives it, built from the
transport matrices of a steady flow model and one more number, the variance time theta of the recharge
(`rc_poisson_mean`, `rc_closed_mean`). Backward Euler steps of the length theta in the steady mean flow do
the same in a standard code (`rc_implicit`, `rc_e1_det`).

One run in the steady mean flow also gives the distribution of the concentration (`rc_clock_quantiles`,
`rc_gamma_mean`). Storage delays the effect of the rain. The delay follows from one run in which the mean
recharge is switched on (`rc_lag_variance`), or from one run backward in time along a flow path
(`rc_path_share`, `rc_e4_backward`).

The functions `rc_fk_*` apply this to the aquifer of Fushë-Kuqe, Albania, with the recharge of 1981-2025.
They use the areal model of the aquifer in `matlab/fkcl`.

## Running

All code is MATLAB. The results were computed with release R2026b on a laptop with 16 GB of memory; other
releases were not tried. The small map in Fig. 8 takes its coastline from the Mapping Toolbox. Everything
else needs MATLAB alone.

```matlab
cd matlab
rc_make_figures     % the figures from the stored results, a few minutes
rc_tables           % Tables 2 to 6 from the stored results
rc_numbers          % the computed numbers of the text against the stored results
rc_run_all          % every calculation again
```

Most of the time goes into the Monte Carlo solutions; their stored run times add up to 2.6 hours on that
laptop. The calculations were run function by function. `rc_run_all` calls them in the right order. The
random streams have fixed seeds. The calculations without a long Monte Carlo run were repeated on the same
laptop and gave the same numbers. Only run times change, and two of them are printed in the article
(16 minutes and 0.4 s).

| Function | Result | Used in |
|---|---|---|
| `rc_e1_mc`, `rc_e1_det` | `e1_mc_S*.mat`, `e1_det.*` | Table 2, Figs. 1, 2, 3, 4, 6 |
| `rc_e1_steps` | `e1_steps.json` | lines of Fig. 4 |
| `rc_e1_same_rain` | `e1_same.*` | Table 2, last two rows |
| `rc_e2_heads` | `e2_heads.*` | Section 3.2 |
| `rc_e3_storage`, `rc_e3_rain` | `e3_storage.*`, `e3_rain.json` | Section 3.5, Fig. 5 |
| `rc_e4_unconfined`, `rc_e4_backward` | `e4_unconfined.*`, `e4_backward.*` | Table 4 |
| `rc_e5_theta` | `e5_theta.*` | Section 2.10 |
| `rc_e6_mixed` | `e6_mixed.*` | Table 3, Fig. 7 |
| `rc_fk_flow` | none, computed when needed | Fig. 8 |
| `rc_fk_check` | `fk_check.json` | Section 4.1 |
| `rc_fk_rain` | `fk_rain.*` | Section 4.2, Fig. 9 |
| `rc_fk_heads` | `fk_heads.*` | Table 5 |
| `rc_fk_transport`, `rc_fk_param` | `fk_transport.*`, `fk_param.*` | Table 6, Sections 4.4 and 4.5, Figs. 10, 11 |
| `rc_fk_mc`, `rc_fk_bands` | `fk_mc.mat`, `fk_bands.*` | Section 4.4, Figs. 10, 11 |

`help` followed by the name of a function gives its inputs, outputs and units.

## Data

`data/power_monthly_41.65N_19.65E.csv` holds the monthly precipitation and temperature of 1981-2025 from the
POWER project of the NASA Langley Research Center (MERRA-2 cell of the site).

`data/Fushe_Kuqe_All_Data.xlsx` holds the hydrogeological data of the aquifer. The workbook belongs to the
Albanian Geological Survey and A. Beqiraj. It is the same file as in the repository
[relic-go](https://github.com/dulianzeqiraj/relic-go), where it was published with their permission. Its
chemistry sheets were compiled from Cenameri and Beqiraj, [doi:10.12681/bgsg.11772](https://doi.org/10.12681/bgsg.11772).
Contact the owners for any use beyond reproducing the results given here. The column `Piezometric_Level_m` is
the depth to the aquifer of the DRASTIC method, not a head.

`data/derived` holds the shoreline from the GLOBE land mask (NOAA, public domain), the 20 000 prior draws of
the parameters of the areal model, the rivers of the maps (`rivers_osm_km.csv`, © OpenStreetMap contributors,
Open Database License) and the coefficients that turn the kilometres of the model into degrees
(`local_km_to_wgs84.csv`).

## License

The code is under the MIT license (see `LICENSE`). The license covers neither the workbook nor the rivers;
their terms are given above.
