# Inputs

The code reads one data root, given by `data_root` in [`config.yaml`](../config.yaml) (default `data/pems`, relative to
the repository; the folder `data/` is ignored by git) or by `--data <folder>` on the command line. No path is written in
the scripts. The data are **not included** in this repository (see [Data source](#data-source)).

## Layout under the data root

```
<data root>/
  raw_fast/
    D7/
      mainline/
        corridor_id=D7_I405_N/
          year_month=2025-06/
            d07_text_station_5min_2025_06_01.parquet     one file per day, all stations of the corridor
            d07_text_station_5min_2025_06_02.parquet
            ...
          year_month=2025-07/
          ...
          year_month=2026-06/
        corridor_id=D7_I405_S/
          (same)
  corridors/
    D7_I405_N/
      network/
        fd_parameters.csv                                 one row per mainline station
    D7_I405_S/
      network/
        fd_parameters.csv
```

`D7` is `district` and `D7_I405_N`, `D7_I405_S` are `corridors` in `config.yaml`. Step 0 reads every
`raw_fast/<district>/mainline/corridor_id=<corridor>/*/*.parquet`; the sub-folder names are free, but step 2 (clock-time
check) finds files by the date in the name, `*_text_station_5min_YYYY_MM_DD.parquet`, and tests the dates 2025-11-02,
2025-11-05, 2026-03-08, 2026-03-11 and the weekdays two weeks around the two DST changes of 2025-26.

Which step needs what:

| Step | Raw 5-min files | `fd_parameters.csv` |
|---|---|---|
| 0 build 15-min table | yes | no |
| 1 episodes and QVDF | no (uses the 15-min table of step 0) | yes |
| 2 clock-time check | yes | no |
| 3 S3 fit | no | yes |
| 2b, 4, 5, 6, dashboard | no | no |

## Raw 5-min files (parquet)

One row per station and 5-min interval. Columns read by the code (other columns are ignored):

| Column | Type | Unit / values | Used by |
|---|---|---|---|
| `timestamp` | string | `YYYY-MM-DDTHH:MM:SSZ`, start of the 5-min interval; the first 19 characters are read as **local clock time** (see below) | 0, 2 |
| `date` | string | `YYYY-MM-DD` (reported in the step 2 check only) | 2 |
| `station_id` | string or integer | PeMS station (VDS) id; must match `fd_parameters.csv` | 0, 2 |
| `speed_kmh` | float | mean speed, km/h | 0, 2 |
| `flow_vph` | float | flow over all lanes of the station, veh/h (5-min count x 12) | 0, 2 |
| `pct_observed` | integer | PeMS "% Observed", share of lane detectors with observed data, 0-100 | 0 |
| `is_imputed` | integer 0/1 | 0 = observed row, 1 = imputed row. In the package, `is_imputed = 0` exactly when `pct_observed = 100` | 0 |

Rows with missing speed or flow are not expected (the package has none).

**Time zone.** The timestamps of the package are labelled UTC ("Z") but carry California local time (America/Los_Angeles, with
daylight saving time). Step 2 shows it: on 2026-03-08 (spring forward) each station has 276 rows and no 02:xx hour, and the
lowest flow (02 h) and the PM speed minimum (17 h) do not move at the DST changes. The code therefore reads the stored
clock as local time with no conversion. If your files carry true UTC, convert them to local time before step 0.

## `fd_parameters.csv`

One row per mainline station of the corridor. Columns read:

| Column | Unit | Meaning | Used by |
|---|---|---|---|
| `corridor_id` | - | corridor name, e.g. `D7_I405_N` | 1 |
| `station_id` | - | PeMS station id | 1, 3 |
| `length_km` | km | length L of the station link (for W = L/v - L/v_co) | 1 |
| `lanes` | - | number of mainline lanes (flow per lane = flow_vph / lanes) | 1, 3 |
| `free_speed_kmh` | km/h | free speed v_f; v_co = `v_co_ratio` x v_f | 1, 3 |
| `capacity_vph` | veh/h, all lanes | capacity_vph: station capacity as given in the package table | 1, 3 |
| `v_cut` | km/h | cut speed of the source table; reported only, not used | 1 |
| `milepost` | mi | postmile; reported only | 1 |

Example rows (the two main stations):

```
corridor_id,station_id,link_id,milepost,x_km,length_km,lanes,free_speed_kmh,capacity_vph,critical_density,k_jam,v_cut,...
D7_I405_N,717760,L405N-076,42.122,29.071,0.772,4,117.8,8268.0,70.19,400.0,70.68,...
D7_I405_S,718287,L405S-234,48.022,38.705,1.038,4,112.2,7416.0,66.1,400.0,67.32,...
```

## Stations and corridors

| Corridor | Stations in `fd_parameters.csv` | Stations run (>= 50 % non-imputed rows) | Main station (most kept days) |
|---|---|---|---|
| D7_I405_N (I-405 northbound, Los Angeles County) | 105 | 4 | 717760 |
| D7_I405_S (I-405 southbound) | 114 | 4 | 718287 |

Station quality of every station: `results/tables/f2_1_station_quality.csv`.

## Data source

Data are not included. The scripts read the TrafficFlowBench public data package (California freeway corridors derived from Caltrans PeMS; network derived from OpenStreetMap/OSM2GMNS, © OpenStreetMap contributors), whose terms limit its use to the TrafficFlowBench competition. Obtain the package from the competition release and follow its terms; the station table fd_parameters.csv, the imputation flags and the timestamp convention are those of the package, not raw PeMS.

## Generated files (not tracked by git)

| File | Size | Made by |
|---|---|---|
| `results/work/f2_0_i405_15min.parquet` | about 4 MB | step 0: one row per corridor, station, day and 15-min bin (07-21): `speed_kmh`, `flow_vph` (means of three 5-min values), `n5`, `pct_obs`, `obs_share` |
| `results/logs/*.log` | small | console output of each step |
