"""Step 3: fit an S3 fundamental diagram per main station to the PeMS speed-flow pairs (Test B, speed-to-flow).

Data: 15-min bins (mean of three 5-min values, results/work/f2_0_i405_15min.parquet), weekdays (no federal holidays), 07:00-21:00,
observed days only (the f2_1 day rule: 56 bins with three 5-min rows each and >= 90 % non-imputed 5-min rows), all such days
of the year (congested and uncongested; PeMS has no weather class). Flow per lane = flow_vph / lanes (fd_parameters.csv).
Main stations: main_station = True in results/tables/f2_1_summary.csv.
Fit (s3_curve.py, variant "fitted", used by Test B):
  v_f, r fitted on a grid (v_f 90-160 km/h step 0.5, r 0.40-0.95 step 0.0025), C closed-form least squares,
  m tied to r (m = 2 ln2 / ln(1/r), as the 2022 QVDF paper); objective: squared error of flow given speed.
Fit quality on all fit bins: RMSE and bias of flow per lane (veh/h/lane), R^2 = 1 - SSE/SST; also by branch (speed below /
above v_c). Writes f2_3_s3_params.csv and f2_3_fig_qv_s3.png.
Usage: python -B src/f2_3_s3_fit.py [--config config.yaml] [--data <data root>]   (needs fd_parameters.csv)
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import s3_curve as s3
import kit_config

K = kit_config.load(); pems = K.data; IN = OUT = K.tables; FIG = K.figures
kit_config.need(K.work / "f2_0_i405_15min.parquet", IN / "f2_1_summary.csv")
B = pd.read_parquet(K.work / "f2_0_i405_15min.parquet"); B["station_id"] = B.station_id.astype(str)
S = pd.read_csv(IN / "f2_1_summary.csv", dtype={"station_id": str}); S = S[S.main_station]
fd = pd.concat([pd.read_csv(pems / f"corridors/{c}/network/fd_parameters.csv") for c in S.corridor.unique()])
fd["station_id"] = fd.station_id.astype(str); fd = fd.set_index("station_id")


def fit_days(g):
    d = g.groupby("ldate").agg(nb=("bin", "size"), n5=("n5", "min"), obs=("obs_share", "mean"))
    return d[(d.nb == K.nb) & (d.n5 >= 3) & (d.obs >= K.obs_day)].index


rows, pts = [], {}
for s in S.itertuples():
    m = fd.loc[s.station_id]; lanes = int(m.lanes)
    g = B[B.station_id == s.station_id]; g = g[g.ldate.isin(fit_days(g))]
    v = g.speed_kmh.values.astype(float); q = g.flow_vph.values.astype(float) / lanes
    pts[s.station_id] = (s.corridor, v, q)
    var = {"fitted": s3.fit(v, q, np.arange(90, 160.01, 0.5), np.arange(0.40, 0.9501, 0.0025))}
    for name, p in var.items():
        qh = s3.flow(v, p["v_f"], p["C"], p["r"]); e = qh - q; vc = p["r"] * p["v_f"]; lo = v < vc
        rows.append(dict(corridor=s.corridor, station_id=s.station_id, variant=name, lanes=lanes, v_f_kmh=p["v_f"],
                         C_vphpl=p["C"], r=p["r"], m=s3.m_from_r(p["r"]), v_c_kmh=vc, k_c_vpkmpl=p["C"] / vc,
                         free_speed_kmh_table=float(m.free_speed_kmh), capacity_vphpl_table=float(m.capacity_vph) / lanes,
                         fit_days=int(g.ldate.nunique()), fit_bins=len(v), share_bins_above_099vf=float((v > 0.99 * p["v_f"]).mean()),
                         RMSE_vphpl=float(np.sqrt((e ** 2).mean())), bias_vphpl=float(e.mean()), MAE_vphpl=float(np.abs(e).mean()),
                         R2=float(1 - (e ** 2).sum() / ((q - q.mean()) ** 2).sum()), mean_q_vphpl=float(q.mean()),
                         RMSE_below_vc=float(np.sqrt((e[lo] ** 2).mean())) if lo.any() else np.nan, bins_below_vc=int(lo.sum()),
                         RMSE_above_vc=float(np.sqrt((e[~lo] ** 2).mean())), bias_below_vc=float(e[lo].mean()) if lo.any() else np.nan,
                         bias_above_vc=float(e[~lo].mean())))
P = pd.DataFrame(rows); P.round(4).to_csv(OUT / "f2_3_s3_params.csv", index=False)
pd.set_option("display.width", 250); print(P.round(3).T.to_string())

# figure: q-v scatter with the fitted S3 curve, one panel per main station
GRID, INK = "#e1e0d9", "#0b0b0b"
fig, axs = plt.subplots(1, len(pts), figsize=(6.5 * len(pts), 5.2))
for ax, (st, (corr, v, q)) in zip(np.atleast_1d(axs), pts.items()):
    ax.scatter(q, v, s=3, color="#8a8984", alpha=0.25, lw=0, label="15-min bins, observed days, 07-21")
    for name, col, ls in (("fitted", "#2a78d6", "-"),):
        p = P[(P.station_id == st) & (P.variant == name)].iloc[0]
        vv = np.linspace(1, 0.99 * p.v_f_kmh, 400)
        ax.plot(s3.flow(vv, p.v_f_kmh, p.C_vphpl, p.r), vv, color=col, lw=2, ls=ls,
                label=f"S3 {name}: v_f {p.v_f_kmh:.1f}, C {p.C_vphpl:,.0f}, r {p.r:.3f}, m {p.m:.2f}; RMSE {p.RMSE_vphpl:.0f}, R2 {p.R2:.2f}")
    ax.set_xlabel("flow per lane (veh/h/lane)"); ax.set_ylabel("speed (km/h)")
    ax.set_title(f"{kit_config.label(corr)}, station {st}", loc="left", fontsize=10)
    ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True); ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=7.5, loc="lower left"); ax.set_xlim(0, None); ax.set_ylim(0, 130)
plt.tight_layout(); plt.savefig(FIG / "f2_3_fig_qv_s3.png", dpi=150); plt.close()
