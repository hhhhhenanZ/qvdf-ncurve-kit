# qvdf-ncurve-kit: QVDF and N-curve checks on PeMS I-405

This repository runs the cumulative-curve (N-curve) and queue-based volume-delay function (QVDF) method of
[Zhou et al. (2022)](#citation) on two Caltrans PeMS District 7 freeway corridors, **I-405 northbound and southbound**
(5-min detector data, June 2025 to June 2026, weekdays 07:00-21:00). It runs the same pipeline twice on the same
station-days: **Test A** with the counted flow and **Test B** with flow recovered from the observed speed through a
station-fitted S3 fundamental diagram, as in a speed-only (probe) data setting where no counts exist. Because the
congestion episode is found from speed alone, both tests share t0, t2, t3 and P; the difference between them shows how
much the speed-to-flow step changes the demand D, the volume V, QDF, PLF1, D/C and the QVDF parameters.

**[Open the dashboard](https://hhhhhenanz.github.io/qvdf-ncurve-kit/)** (available when the repository is public; figures and
tables, no install; the page is `docs/index.html` and can also be opened locally).

**Main finding.** With an S3 curve fitted to the station's own speed-flow data, the congestion quantities are recovered
well: D and D/C within about 2 % (relative MAE, day-to-day correlation 0.99-1.00), QDF within 1.7-5.5 % and f_d of the
first-order QVDF within 1.4 %; t0, t2, t3, P, v_t2, f_p and s do not change at all. The error sits in the uncongested
flows: V and V_ph are 0-4.3 % low and lose most of their day-to-day variation (r 0.05-0.42), so PLF1 (3.0-3.5 % error) is
the least reliable output.

## Method

Per station and day (15-min bins, $t$ in hours of local time, flows in veh/h over all lanes):

| Quantity | Definition |
|---|---|
| Cut-off speed | v_co = 0.70 v_f (v_f = free speed of the station) |
| Episode | the run of bins with speed < v_co around the lowest speed (searched in 12:00-21:00), gaps up to 0.5 h bridged; start t0, end t3, lowest speed v_t2 at t2; P = t3 - t0 |
| Departure curve | G(t) = cumulative counted (A) or recovered (B) flow |
| Demand, discharge rate | $D = G(t_3) - G(t_0)$, $\mu = D/P$ |
| Queue, arrival curve | $Q(t) = \mu W(t)$ with $W = \max(L/v - L/v_{co}, 0)$ on the station link of length L; $A(t) = G(t) + Q(t)$ |
| Period volume | V = G(21) - G(7), H = 14 h; V_ph = highest clock-hour volume in the period |
| Queue demand factor | QDF = D / V |
| Peak-load factor | PLF1 = (V/H) / V_ph, range [1/H, 1] |
| QVDF | $P = f_d (D/C)^n$ and $v_{co}/v_{t2} - 1 = f_p P^s$; alpha = (8/15) f_p f_d^s, beta = n s |

The QVDF fit follows the method rules in [`docs/method/QVDF_METHOD_RULES.md`](docs/method/QVDF_METHOD_RULES.md):
weighted bounded least squares, one point per distinct P weighted by its number of days, days with P <= mean + 2 SD;
main fit n = s = 1, free fit n, s >= 1 as a diagnostic.

**S3 curve (Test B).** $v = v_f / [1 + (k/k_c)^m]^{2/m}$ with $v_c = r v_f$, $k_c = C/v_c$ and $m = 2\ln 2/\ln(1/r)$,
so that q(k_c) = C is the maximum. Flow per lane is read from speed on the curve (speed clipped to [1, 0.99 v_f]) and
multiplied by the number of lanes. v_f and r are fitted on a grid and C in closed form, minimising the squared error of
flow given speed, on all observed weekdays of the year at the station.

## Settings

| Item | Value |
|---|---|
| Data | TrafficFlowBench public data package (derived from Caltrans PeMS), District 7 mainline 5-min station data, 2025-06-01 to 2026-06-30 (not included, see [Inputs](#inputs)) |
| Corridors | D7_I405_N, D7_I405_S |
| Days | weekdays without US federal holidays; observed days only: all 56 bins of 07-21 present and >= 90 % non-imputed 5-min rows |
| Stations | all with >= 50 % non-imputed rows; main station per corridor = most kept days: I-405 N 717760 (4 lanes, L = 0.772 km), I-405 S 718287 (4 lanes, L = 1.038 km) |
| Resolution, period | 15 min (mean of three 5-min values); 07:00-21:00 local time (H = 14 h) |
| v_co, C | 0.70 x free_speed_kmh (82.5 / 78.5 km/h); C = capacity_vph, all lanes (8,268 / 7,416 veh/h) |
| Kept days | complete PM episode (t0 > 12:15, t3 < 20:45) and 1 <= P <= 6 h: 87 (N) and 148 (S) |

All settings are in [`config.yaml`](config.yaml).

## Results

### S3 fit (flow per lane from speed)

| Station | v_f (km/h) | C (veh/h/lane) | r | m | v_c (km/h) | Bins (days) | RMSE | Bias | R² | RMSE below / above v_c |
|---|---|---|---|---|---|---|---|---|---|---|
| I-405 N 717760 | 112.0 | 1,750 | 0.710 | 4.05 | 79.5 | 9,856 (176) | 324 | -5 | 0.22 | 114 / 414 |
| I-405 S 718287 | 112.0 | 1,605 | 0.658 | 3.31 | 73.6 | 10,808 (193) | 135 | 0 | 0.51 | 75 / 152 |

RMSE and bias in veh/h/lane. R² is low because the observed flow is nearly flat (about 1,600-1,700 veh/h/lane) between
50 and 100 km/h; the congested branch fits much better than the uncongested one. Source:
[`results/tables/f2_3_s3_params.csv`](results/tables/f2_3_s3_params.csv).

![S3 fit](results/figures/f2_3_fig_qv_s3.png)

### Test B vs Test A

| Metric | Station | Mean A | Bias (B - A) | MAE | rel. MAE | r (B, A) |
|---|---|---|---|---|---|---|
| D (veh) | N | 14,990 | +195 | 293 | 2.0 % | 1.00 |
| | S | 29,837 | -337 | 564 | 1.9 % | 0.99 |
| V (veh) | N | 91,325 | -3,554 | 4,255 | 4.7 % | 0.25 |
| | S | 84,070 | -181 | 1,715 | 2.0 % | 0.42 |
| V_ph (veh/h) | N | 7,173 | -306 | 317 | 4.4 % | 0.05 |
| | S | 6,643 | -238 | 241 | 3.6 % | 0.23 |
| mu/C | N | 0.779 | +0.012 | 0.017 | 2.2 % | 0.89 |
| | S | 0.864 | -0.010 | 0.017 | 2.0 % | 0.57 |
| D/C (h) | N | 1.813 | +0.024 | 0.036 | 2.0 % | 1.00 |
| | S | 4.023 | -0.045 | 0.076 | 1.9 % | 0.99 |
| QDF | N | 0.164 | +0.0081 | 0.0090 | 5.5 % | 1.00 |
| | S | 0.354 | -0.0030 | 0.0061 | 1.7 % | 0.99 |
| PLF1 | N | 0.910 | +0.0033 | 0.0272 | 3.0 % | 0.20 |
| | S | 0.904 | +0.0314 | 0.0317 | 3.5 % | 0.49 |

One value per station-day (N: 87 days, S: 148 days); rel. MAE = MAE / mean of Test A. t0, t2, t3, P, v_t2 and closure are
identical in both tests. Source: [`results/tables/f2_5_main_table.csv`](results/tables/f2_5_main_table.csv); error
propagation (log-ratio identities e_QDF = e_D - e_V, e_PLF1 = e_V - e_Vph):
[`f2_5_propagation.csv`](results/tables/f2_5_propagation.csv).

![Test B vs Test A](results/figures/f2_5_fig_B_vs_A.png)

![Flow on one day per station](results/figures/f2_4_fig_flow_day.png)

### N-curves on one typical day per station

The day is the Test A day with P closest to the station median (I-405 N 2025-11-06, P = 1.75 h; I-405 S 2026-03-12,
P = 4.75 h). Inside the episode the Test B curves G(t) and A(t) follow Test A closely (D_B - D_A = +3.3 % at N and -1.4 %
at S); the flows differ mainly outside the episode.

![N-curves](results/figures/f2_6_fig_ncurves.png)

### QVDF parameters (main fit n = s = 1)

| Station | Test | f_d | f_p | alpha | P MAE (min) | v_t2 MAE (km/h) |
|---|---|---|---|---|---|---|
| I-405 N 717760 | A | 1.290 | 0.413 | 0.284 | 4.8 | 9.75 |
| | B | 1.271 | 0.413 | 0.280 | 4.0 | 9.62 |
| I-405 S 718287 | A | 1.159 | 0.117 | 0.072 | 5.4 | 7.95 |
| | B | 1.172 | 0.117 | 0.073 | 2.6 | 7.94 |

In-sample errors on all kept days. f_p and s depend only on P and v_t2, so they are the same in both tests; refitting on
Test B moves f_d by -1.4 % / +1.1 %, about minus the mean D/C error, so the fitted QVDF absorbs a uniform flow bias. The
lower P error of Test B is not a better model: D/C and P then come from the same speed profile. Free fits (n, s >= 1):
[`results/tables/f2_4_qvdf_fits.csv`](results/tables/f2_4_qvdf_fits.csv).

### Peak-load factor PLF1

Median PLF1 on the main stations: 0.912 (N) and 0.908 (S) over 07-21, 0.942 / 0.964 over 14-20 and 0.987 / 0.989 over
16-18; no station-day lies outside [1/H, 1]. The earlier definition V/(H D) = 1/(H QDF) only restates QDF (unit 1/h);
PLF1 replaces it. Source: [`results/tables/f2_2b_plf1_summary.csv`](results/tables/f2_2b_plf1_summary.csv).

![PLF1](results/figures/f2_2b_fig_plf1.png)

### Limits

Test B is fitted on counts of the same station and year (in-sample); transfer of an S3 curve between stations or years is
not tested. Two stations, one data set, 15-min speeds. Only 4 of 105 (N) and 4 of 114 (S) stations have >= 50 %
non-imputed data, so the check is on single stations, not on whole corridors.

## Reproduce

Python 3.10 or newer.

```bash
pip install -r requirements.txt
# put the data under data/pems (see docs/INPUTS.md), or pass --data <folder>
python -B run_all.py --data /path/to/pems_data
```

`run_all.py` runs the steps in order and writes every table to `results/tables`, every figure to `results/figures` and the
dashboard to `docs/index.html` (console output in `results/logs`). Run time about 2.5 min (step 0 about 1 min).

| Step | Script (`src/`) | Needs | Output |
|---|---|---|---|
| 0 | `f2_0_build_15min.py` | raw 5-min files | `results/work/f2_0_i405_15min.parquet` (4 MB, not tracked) |
| 1 | `f2_1_run_qvdf.py` | step 0, `fd_parameters.csv` | episodes, N-curve quantities, QVDF parameters and errors, all stations (`f2_1_*.csv`) |
| 2 | `f2_2_check_time_format.py` | raw 5-min files | clock-time check of the timestamps (`f2_2_*.csv`) |
| 2b | `f2_2b_plf1_periods.py` | step 1 | PLF1 by period (`f2_2b_*`) |
| 3 | `f2_3_s3_fit.py` | step 1, `fd_parameters.csv` | S3 fit per main station (`f2_3_*`) |
| 4 | `f2_4_speed_to_flow_run.py` | steps 1, 3 | Tests A and B per day, QVDF fits (`f2_4_*`) |
| 5 | `f2_5_compare.py` | step 4 | B vs A errors, propagation (`f2_5_*`) |
| 6 | `f2_6_ncurve_fig.py` | steps 3, 4 | N-curve figure (`f2_6_*`) |
| - | `make_dashboard.py` | results only | `docs/index.html`, `docs/assets/*.png` |

`src/ncurve_qvdf_core.py` holds the episode and N-curve code (`episode()`, `build()`) and the QVDF fit (`power_fit()`);
`src/s3_curve.py` holds the S3 curve and its fit. A subset of steps: `python -B run_all.py --steps 1 2b 3 4 5 6 dashboard`.

**Check.** A clean copy of this repository run on the data gives tables, figures and the 15-min table byte-identical to
the stored ones in `results/`.

## Inputs

The code needs a data root with two parts (exact layout, columns and units:
[`docs/INPUTS.md`](docs/INPUTS.md)):

- `raw_fast/D7/mainline/corridor_id=D7_I405_N/*/*.parquet` (and `_S`): PeMS 5-min mainline station data, one file per
  day, columns `timestamp`, `station_id`, `speed_kmh`, `flow_vph`, `pct_observed`, `is_imputed` (steps 0 and 2);
- `corridors/D7_I405_N/network/fd_parameters.csv` (and `_S`): one row per station with `length_km`, `lanes`,
  `free_speed_kmh`, `capacity_vph`, `v_cut`, `milepost` (steps 1 and 3).

Data are not included. The scripts read the TrafficFlowBench public data package (California freeway corridors derived from Caltrans PeMS; network derived from OpenStreetMap/OSM2GMNS, © OpenStreetMap contributors), whose terms limit its use to the TrafficFlowBench competition. Obtain the package from the competition release and follow its terms; the station table fd_parameters.csv, the imputation flags and the timestamp convention are those of the package, not raw PeMS. In the package the timestamps are labelled UTC but carry California local time (checked by step 2).

## Repository layout

```
config.yaml            settings (data root, corridors, period, v_co ratio, day and station rules)
run_all.py             runs all steps in order
src/                   step scripts f2_0 ... f2_6, core code, S3 curve, settings loader, dashboard builder
results/tables/        result tables (csv)
results/figures/       figures (png)
docs/index.html        dashboard (GitHub Pages), docs/assets/ its figures
docs/INPUTS.md         input layout and data source
docs/method/           QVDF method rules and the check protocol
```

## Citation

Method:

> Zhou, X. S., et al. (2022). A meso-to-macro cross-resolution performance approach for connecting polynomial arrival
> queue model to volume-delay function with inflow demand-to-capacity ratio. *Multimodal Transportation*, 1(2), 100017.
> https://doi.org/10.1016/j.multra.2022.100017

This code: Zhu, H. (2026). qvdf-ncurve-kit: QVDF and N-curve checks on PeMS I-405 (see [`CITATION.cff`](CITATION.cff)).

## License

Code: [MIT License](LICENSE), Copyright (c) 2026 Henan Zhu. The data are not part of this repository; they are
subject to the terms of the TrafficFlowBench public data package (derived from Caltrans PeMS and OpenStreetMap/OSM2GMNS,
© OpenStreetMap contributors). The result tables and figures are derived from them.
