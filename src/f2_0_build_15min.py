"""F2 step 0: build one 15-min table for PeMS D7 I-405 N and S mainline stations from the raw_fast parquet files of the PeMS data set (5-min).
- Clock time: the 'Z' (UTC) timestamps carry the local Pacific clock. Checked on 5 days of I-405 N and of a second D7 freeway: flow is lowest at
  02-03 h, rises at 05-06 h and speed is lowest at 17 h, and the 'date' column equals the timestamp date. Converting to Pacific time
  would move the PM peak to 09-10 h. Full test (DST days, daily pattern): f2_2_check_time_format.py. So the timestamp clock is used as local time, with no conversion (README says UTC).
- Kept: weekdays, not US federal holidays, 07:00-21:00 local (the analysis period of the 2022 QVDF paper).
- 15-min bin: mean of the three 5-min speeds (km/h) and flows (veh/h, total link); n5 = number of 5-min rows;
  pct_obs = mean pct_observed (PeMS share of lane detectors observed, 0-100); obs_share = share of 5-min rows with is_imputed == 0.
Usage: python -B src/f2_0_build_15min.py [--config config.yaml] [--data <data root>]
Reads <data root>/raw_fast/<district>/mainline/corridor_id=<corridor>/*/*.parquet; writes results/work/f2_0_i405_15min.parquet."""
import sys, glob
from pathlib import Path
import numpy as np, pandas as pd
import kit_config
from pandas.tseries.holiday import USFederalHolidayCalendar
K = kit_config.load(); root, out = K.data, K.work
HOL = pd.to_datetime(USFederalHolidayCalendar().holidays("2025-01-01", "2026-12-31"))
COLS = ["timestamp", "station_id", "speed_kmh", "flow_vph", "pct_observed", "is_imputed"]
parts = []
for c in K.corridors:
    for f in sorted(glob.glob(str(root / f"raw_fast/{K.district}/mainline/corridor_id={c}/*/*.parquet"))):
        d = pd.read_parquet(f, columns=COLS)
        ts = pd.to_datetime(d.timestamp.str[:19])          # local clock (see docstring)
        h = ts.dt.hour + ts.dt.minute / 60
        ld = ts.dt.normalize()
        k = (h >= K.t_start) & (h < K.t_end) & (ld.dt.weekday < 5) & (~ld.isin(HOL))
        if not k.any(): continue
        d = d[k].assign(ldate=ld[k], bin=((h[k] - K.t_start) * 4).astype(int), obs=(d.is_imputed[k] == 0).astype(float), corridor=c)
        parts.append(d.drop(columns=["timestamp", "is_imputed"]))
if not parts:
    sys.exit(f"no raw 5-min files found under {root / 'raw_fast'} (see docs/INPUTS.md)")
D = pd.concat(parts, ignore_index=True)
D["station_id"] = D.station_id.astype(str)
B = D.groupby(["corridor", "station_id", "ldate", "bin"], observed=True).agg(
    speed_kmh=("speed_kmh", "mean"), flow_vph=("flow_vph", "mean"), n5=("flow_vph", "size"),
    pct_obs=("pct_observed", "mean"), obs_share=("obs", "mean")).reset_index()
B.to_parquet(out / "f2_0_i405_15min.parquet", index=False)
print(B.shape, B.groupby("corridor").agg(stations=("station_id", "nunique"), days=("ldate", "nunique"),
                                          pct_obs=("pct_obs", "mean"), obs_share=("obs_share", "mean")))
