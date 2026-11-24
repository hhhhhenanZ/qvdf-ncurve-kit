"""F2 step 2: which clock do the PeMS raw_fast timestamps carry? (README: "ISO-8601 UTC timestamp"; values end in "Z".)
Tests on D7_I405_N mainline (all stations):
1. DST days: rows per station and whether the hour 02:xx exists on 2025-11-02 (fall back) and 2026-03-08 (spring forward).
   Local clock: 2026-03-08 has no 02:00-02:55 (23-h day, 276 rows); true UTC: 288 rows, no gap.
2. Daily pattern by stored hour, weekdays, two weeks before and after each DST change: hour of lowest median flow,
   hour of lowest mean speed in 05-11 and 12-21. Local clock: the same hours on both sides. True UTC: everything moves by 1 h,
   and the PM low would sit at 00-01 h.
The test dates are those of the 2025-06..2026-06 data set; the first corridor of the settings is used.
Usage: python -B src/f2_2_check_time_format.py [--config config.yaml] [--data <data root>]   (needs the raw 5-min files)"""
import sys, glob
from pathlib import Path
import pandas as pd
import kit_config
K = kit_config.load(); root, out = K.data, K.tables
R = root / f"raw_fast/{K.district}/mainline/corridor_id={K.corridors[0]}"
def load(day):
    f = glob.glob(str(R / f"*/*_text_station_5min_{day:%Y_%m_%d}.parquet"))
    return pd.read_parquet(f[0], columns=["timestamp", "date", "station_id", "flow_vph", "speed_kmh"]) if f else None
rows = []
for day in [pd.Timestamp("2025-11-02"), pd.Timestamp("2026-03-08"), pd.Timestamp("2025-11-05"), pd.Timestamp("2026-03-11")]:
    d = load(day)
    if d is None:
        sys.exit(f"raw file of {day.date()} not found under {R}")
    c = d.groupby("station_id").size()
    rows.append(dict(test="DST day" if day.day in (2, 8) else "normal day", date=day.date(), rows_per_station=int(c.median()),
                     first_ts=d.timestamp.min(), last_ts=d.timestamp.max(), hour_02_present=bool(d.timestamp.str[11:13].eq("02").any()),
                     duplicate_station_ts=int(d.duplicated(["station_id", "timestamp"]).sum())))
A = pd.DataFrame(rows)
rows = []
for lab, a, b in [("2025-10-20..31 (PDT)", "2025-10-20", "2025-10-31"), ("2025-11-03..14 (PST)", "2025-11-03", "2025-11-14"),
                  ("2026-02-23..03-06 (PST)", "2026-02-23", "2026-03-06"), ("2026-03-09..20 (PDT)", "2026-03-09", "2026-03-20")]:
    ds = [load(x) for x in pd.date_range(a, b) if x.weekday() < 5]
    d = pd.concat([x for x in ds if x is not None]); d["h"] = d.timestamp.str[11:13].astype(int)
    g = d.groupby("h").agg(flow=("flow_vph", "median"), spd=("speed_kmh", "mean"))
    rows.append(dict(window=lab, weekdays=len(ds), lowest_flow_hour=int(g.flow.idxmin()), am_lowest_speed_hour=int(g.spd.loc[5:11].idxmin()),
                     pm_lowest_speed_hour=int(g.spd.loc[12:21].idxmin()), speed_00_01=round(g.spd.loc[[0, 1]].mean(), 1),
                     speed_17=round(g.spd.loc[17], 1)))
P = pd.DataFrame(rows)
A.to_csv(out / "f2_2_time_check_dst_days.csv", index=False); P.to_csv(out / "f2_2_time_check_daily_pattern.csv", index=False)
pd.set_option("display.width", 250); print(A.to_string(index=False)); print(P.to_string(index=False))
