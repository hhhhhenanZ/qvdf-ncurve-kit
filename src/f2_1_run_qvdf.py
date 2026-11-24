"""F2 step 1: run the N-curve / QVDF code (method of the 2022 QVDF paper) on PeMS D7 I-405 N and S (two corridors).

Reference code: src/ncurve_qvdf_core.py (episode(), build(), power_fit()):
- Episode: the reference build() / episode() in ncurve_qvdf_core.py (speed < v_co around the lowest speed, gaps <= 0.5 h bridged).
  G = cumulative counted flow, D = G(t3) - G(t0), P = t3 - t0, mu = D/P, W = max(L/v - L/v_co, 0) on the station link,
  Q_max = mu x max W (single station link).
- Parameters on odd calendar dates, errors on even dates (main split):
  T1 (n = s = 1): f_d = median P/(D/C), f_p = median (v_co/v_t2 - 1)/P;  T2 (n = 1.1): f_d = median P/(D/C)^1.1;
  T3 = method-rules fit (power_fit, n >= 1, s >= 1, R1 filter P <= mean + 2 SD, points = distinct P).
  Test: P_m = f_d (D/C)^n; v_t2,m = v_co/(1 + f_p P_m^s); Q_max,m = (C/f_d)(D/C)^(1-n) (L/v_t2,m - L/v_co).
  E_P = |P_m - P|/P, E_Q = |Q_max,m - Q_max|/Q_max (D observed, run a); E_D = |V x QDF_cal - D|/D (run b).
- Period 07:00-21:00 local (as the 2022 QVDF paper): V = G(21) - G(7), H = 14 h, QDF = D/V, V_ph = highest 60-min volume
  in the period (rolling 4 bins), PLF1 = (V/H)/V_ph (decision 4), range [1/H, 1]. The episode lies inside 07-21 on every kept
  day, so the whole-episode D and the in-period D are equal (decision 4b: both QDFs are the same number here).
PeMS-specific choices (stated in F2_results.md):
- 15-min bins (mean of three 5-min values) (the resolution of the 2022 QVDF paper data).
- PM episode: the lowest speed is searched in 12:00-21:00 local (I-405 also has an AM peak; episode() takes the global minimum).
  Day kept when the episode is complete (t0 > 12:15 and t3 < 20:45, one-bin margin) and 1 <= P <= 6 h.
- v_co = 0.70 x free_speed_kmh from fd_parameters.csv of the PeMS data set. C = capacity_vph, L = length_km
  from the same file. The data set's own v_cut (about 0.60 v_f) is reported, not used.
- Observed days only: all 56 bins present and share of non-imputed 5-min rows (is_imputed == 0) >= 0.9 over 07-21.
- Stations: those with >= 50 % non-imputed rows (weekday 07-21, whole year); all are run; per corridor the station with the most
  kept days is the main one.
Usage: python -B src/f2_1_run_qvdf.py [--config config.yaml] [--data <data root>]
Reads results/work/f2_0_i405_15min.parquet and <data root>/corridors/<corridor>/network/fd_parameters.csv;
writes the f2_1_* tables to results/tables."""
import sys, importlib.util
from pathlib import Path
import numpy as np, pandas as pd
import kit_config
K = kit_config.load(); pems, out = K.data, K.tables
import ncurve_qvdf_core as Z
from ncurve_qvdf_core import power_fit, FIT_SD
CORR = K.corridors; DT = K.dt; OBS_DAY = K.obs_day; OBS_STATION = K.obs_station; PM0 = K.pm_search_start

kit_config.need(K.work / "f2_0_i405_15min.parquet")
B = pd.read_parquet(K.work / "f2_0_i405_15min.parquet"); B["station_id"] = B.station_id.astype(str)
fd = pd.concat([pd.read_csv(pems / f"corridors/{c}/network/fd_parameters.csv") for c in CORR])
fd["station_id"] = fd.station_id.astype(str); fd = fd.rename(columns={"corridor_id": "corridor"}).set_index(["corridor", "station_id"])
sq = B.groupby(["corridor", "station_id"]).agg(obs_share=("obs_share", "mean"), pct_obs=("pct_obs", "mean"),
                                                days=("ldate", "nunique")).reset_index()
sq.sort_values(["corridor", "obs_share"], ascending=[True, False]).round(4).to_csv(out / "f2_1_station_quality.csv", index=False)
cand = sq[sq.obs_share >= OBS_STATION]

rows, skipped = [], []
for _, s in cand.iterrows():
    m = fd.loc[(s.corridor, s.station_id)]
    vf, C, L = float(m.free_speed_kmh), float(m.capacity_vph), float(m.length_km); vco = K.v_co_ratio * vf
    g0 = B[(B.corridor == s.corridor) & (B.station_id == s.station_id)]
    for day, g in g0.groupby("ldate"):
        g = g.sort_values("bin")
        why = None
        if len(g) != K.nb or (g.n5 < 3).any(): why = "incomplete"
        elif g.obs_share.mean() < OBS_DAY: why = "imputed"
        if why is None:
            t = K.t_start + g.bin.values * DT; v = g.speed_kmh.values.astype(float); q = g.flow_vph.values.astype(float)
            k = t >= PM0
            W = np.maximum(L / v[k] - L / vco, 0)
            r = Z.build(t[k], q[k], v[k], W, C, vco, vf, (PM0, float(K.t_end)), "", {})
            if r is None: why = "no_episode"
            elif not r["checks"]["complete"]: why = "censored"
            elif not (K.p_min <= r["P"] <= K.p_max): why = "P_out_of_1_6"
        if why:
            skipped.append(dict(corridor=s.corridor, station_id=s.station_id, date=day, reason=why)); continue
        te = np.concatenate([t, [t[-1] + DT]]); G = np.concatenate([[0.0], np.cumsum(q * DT)])
        V = float(np.interp(K.t_end, te, G) - np.interp(K.t_start, te, G)); Vph = float(pd.Series(q).rolling(4).mean().max())
        i0 = int(np.searchsorted(t, r["t0"] - 1e-9)); i3 = int(np.searchsorted(t, r["t3"] - 1e-9))
        Wd = np.maximum(L / v - L / vco, 0)
        rows.append(dict(corridor=s.corridor, station_id=s.station_id, date=pd.Timestamp(day).date().isoformat(),
                         split="cal" if pd.Timestamp(day).day % 2 == 1 else "test", obs_share_day=float(g.obs_share.mean()),
                         pct_obs_day=float(g.pct_obs.mean()), L=L, C=C, vf=vf, vco=vco, v_cut_source=float(m.v_cut),
                         lanes=int(m.lanes), milepost=float(m.milepost), t0=r["t0"], t2=r["t2"], t3=r["t3"], P=r["P"], D=r["D"],
                         mu=r["mu"], v_t2=float(v[i0:i3].min()), Q_max=float(r["mu"] * Wd[i0:i3].max()),
                         V=V, H=K.H, V_ph=Vph, QDF=r["D"] / V, PLF1=(V / K.H) / Vph))
R = pd.DataFrame(rows); R.to_csv(out / "f2_1_episodes_by_day.csv", index=False)
S = pd.DataFrame(skipped); S.to_csv(out / "f2_1_days_skipped.csv", index=False)

def fit_t3(c):
    P, DC, y = c.P.values, (c.D / c.C).values, (c.vco / c.v_t2 - 1).values
    k = P <= P.mean() + FIT_SD * P.std(ddof=1)
    t = pd.DataFrame(dict(P=P[k], dc=DC[k], y=y[k])).groupby("P").agg(dc=("dc", "mean"), y=("y", "mean"), days=("y", "size"))
    f_d, n = power_fit(t.dc.values, t.index.values.astype(float), t.days.values.astype(float), 1.0)
    f_p, s_ = power_fit(t.index.values.astype(float), np.maximum(0, t.y.values), t.days.values.astype(float), 1.0)
    return dict(f_d=f_d, n=n, f_p=f_p, s=s_, fit_points=len(t))

summ = []
for (c, st), g in R.groupby(["corridor", "station_id"]):
    cal, te_ = g[g.split == "cal"], g[g.split == "test"]
    base = dict(corridor=c, station_id=st, milepost=g.milepost.iloc[0], lanes=g.lanes.iloc[0], L_km=g.L.iloc[0], C=g.C.iloc[0],
                vco_kmh=g.vco.iloc[0], v_cut_source=g.v_cut_source.iloc[0],
                station_obs_share=float(sq[(sq.corridor == c) & (sq.station_id == st)].obs_share.iloc[0]),
                days_kept=len(g), cal_days=len(cal), test_days=len(te_),
                skipped_imputed=int(((S.corridor == c) & (S.station_id == st) & (S.reason == "imputed")).sum()) if len(S) else 0,
                skipped_no_episode=int(((S.corridor == c) & (S.station_id == st) & (S.reason == "no_episode")).sum()) if len(S) else 0,
                skipped_censored=int(((S.corridor == c) & (S.station_id == st) & (S.reason == "censored")).sum()) if len(S) else 0,
                skipped_P=int(((S.corridor == c) & (S.station_id == st) & (S.reason == "P_out_of_1_6")).sum()) if len(S) else 0,
                obs_share_kept_days=g.obs_share_day.mean(),
                t0_median=g.t0.median(), t2_median=g.t2.median(), t3_median=g.t3.median(),
                P_min=g.P.min(), P_median=g.P.median(), P_max=g.P.max(), D_min=g.D.min(), D_median=g.D.median(), D_max=g.D.max(),
                DC_median=(g.D / g.C).median(), mu_over_C_median=(g.mu / g.C).median(),
                QDF_median=g.QDF.median(), QDF_p10=g.QDF.quantile(.1), QDF_p90=g.QDF.quantile(.9),
                PLF1_median=g.PLF1.median(), PLF1_p10=g.PLF1.quantile(.1), PLF1_p90=g.PLF1.quantile(.9),
                PLF1_out_of_range=int(((g.PLF1 < 1 / K.H - 1e-9) | (g.PLF1 > 1 + 1e-9)).sum()))
    if len(cal) < 4 or len(te_) < 4:
        summ.append(dict(base, note="fewer than 4 calibration or test days: no fit")); continue
    QDF_cal = cal.QDF.median(); E_D = ((te_.V * QDF_cal - te_.D).abs() / te_.D)
    base.update(QDF_cal=QDF_cal, E_D_median=E_D.median(), E_D_mean=E_D.mean())
    f_p1 = ((cal.vco / cal.v_t2 - 1) / cal.P).median()
    t3 = fit_t3(cal)
    types = {"T1": dict(n=1.0, s=1.0, f_d=(cal.P / (cal.D / cal.C)).median(), f_p=f_p1),
             "T2": dict(n=1.1, s=1.0, f_d=(cal.P / (cal.D / cal.C) ** 1.1).median(), f_p=f_p1),
             "T3": dict(n=t3["n"], s=t3["s"], f_d=t3["f_d"], f_p=t3["f_p"])}
    for k, p in types.items():
        DC = te_.D / te_.C; Pm = p["f_d"] * DC ** p["n"]; vt2m = te_.vco / (1 + p["f_p"] * Pm ** p["s"])
        Qm = (te_.C / p["f_d"]) * DC ** (1 - p["n"]) * (te_.L / vt2m - te_.L / te_.vco)
        base.update({f"{k}_f_d": p["f_d"], f"{k}_n": p["n"], f"{k}_f_p": p["f_p"], f"{k}_s": p["s"],
                     f"{k}_E_P_median": ((Pm - te_.P).abs() / te_.P).median(), f"{k}_E_Q_median": ((Qm - te_.Q_max).abs() / te_.Q_max).median()})
    base["T3_fit_points"] = t3["fit_points"]
    summ.append(base)
SU = pd.DataFrame(summ)
SU["main_station"] = SU.groupby("corridor").days_kept.transform("max").eq(SU.days_kept)
SU.round(4).to_csv(out / "f2_1_summary.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 80)
print(SU.round(3).T.to_string())
