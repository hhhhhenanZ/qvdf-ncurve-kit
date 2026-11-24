"""Step 4: the same N-curve and QVDF pipeline with observed flow (Test A) and with flow recovered from speed (Test B).

Stations and days: the main station per corridor and its kept days in results/tables/f2_1_episodes_by_day.csv (I-405 N 717760,
I-405 S 718287; observed days, complete PM episode, 1 <= P <= 6 h).
Tests (speed, v_co, C, L, episode rule identical; only the flow differs):
  A   flow = PeMS counts (flow_vph of f2_0, all lanes)
  B   flow = lanes x S3 flow per lane at the observed 15-min speed, S3 fitted per station (f2_3_s3_params.csv, variant fitted)
Settings: v_co = 0.70 v_f (v_f = free_speed_kmh); C = capacity_vph (all lanes, veh/h); period 07:00-21:00 (H = 14 h);
episode from the reference build() (lowest speed searched in 12:00-21:00, as f2_1). Per day:
  t0, t2, t3, P; D = G(t3) - G(t0); mu = D/P; V = G(21) - G(7); V_ph = highest clock-hour volume in 07-21;
  QDF = D/V (episode inside 07-21, so D_in = D); PLF1 = (V/H)/V_ph; D/C; mu/C; v_t2 = lowest 15-min speed in the episode;
  closure = max(Q(t0), Q(t3)) / Q_max (build() check); Q_max = mu x max W.
QVDF fit per station and test (QVDF_METHOD_RULES M3; all kept days; R1 filter P <= mean + 2 SD; one point per distinct P,
weighted by days): main n = s = 1 (f_d, f_p only); free fit n >= 1, s >= 1 (diagnostic). alpha = (8/15) f_p f_d^s,
beta = n s. In-sample errors on all kept days: P_hat = f_d (D/C)^n, v_t2_hat = v_co / (1 + f_p P_hat^s); MAE of P (min) and of
v_t2 (km/h). Cross check: Test A parameters applied to the Test B D/C ("A params").
Writes f2_4_by_day.csv, f2_4_qvdf_fits.csv, f2_4_fig_flow_day.png.
Usage: python -B src/f2_4_speed_to_flow_run.py [--config config.yaml]
  (reads results/work/f2_0_i405_15min.parquet, results/tables/f2_1_*.csv and results/tables/f2_3_s3_params.csv)
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import s3_curve as s3
import ncurve_qvdf_core as Z
import kit_config

K = kit_config.load(); IN = OUT = K.tables; FIG = K.figures
kit_config.need(IN / "f2_1_episodes_by_day.csv", IN / "f2_1_summary.csv", IN / "f2_3_s3_params.csv", K.work / "f2_0_i405_15min.parquet")
DT, PM0, H, THETA = K.dt, K.pm_search_start, K.H, 8.0 / 15.0
E = pd.read_csv(IN / "f2_1_episodes_by_day.csv", dtype={"station_id": str})
S = pd.read_csv(IN / "f2_1_summary.csv", dtype={"station_id": str})
mains = S.loc[S.main_station, "station_id"].tolist(); E = E[E.station_id.isin(mains)]
SP = pd.read_csv(OUT / "f2_3_s3_params.csv", dtype={"station_id": str}).set_index(["station_id", "variant"])
B = pd.read_parquet(K.work / "f2_0_i405_15min.parquet"); B["station_id"] = B.station_id.astype(str)
B = B[B.station_id.isin(mains)]; B["date"] = pd.to_datetime(B.ldate).dt.date.astype(str)
B = B.set_index(["station_id", "date"]).sort_index()
TESTS = {"A": None, "B": "fitted"}

rows, series = [], {}
for e in E.itertuples():
    g = B.loc[(e.station_id, e.date)].sort_values("bin")
    t = K.t_start + g.bin.values * DT; v = g.speed_kmh.values.astype(float); qA = g.flow_vph.values.astype(float)
    C, L, vf, vco, lanes = e.C, e.L, e.vf, e.vco, e.lanes
    k = t >= PM0; W = np.maximum(L / v[k] - L / vco, 0); Wd = np.maximum(L / v - L / vco, 0)
    for test, var in TESTS.items():
        if var is None:
            q = qA
        else:
            p = SP.loc[(e.station_id, var)]; q = lanes * s3.flow(v, p.v_f_kmh, p.C_vphpl, p.r)
        r = Z.build(t[k], q[k], v[k], W, C, vco, vf, (PM0, float(K.t_end)), "", {})
        te = np.concatenate([t, [t[-1] + DT]]); G = np.concatenate([[0.0], np.cumsum(q * DT)])
        Gi = lambda x: float(np.interp(x, te, G))
        V = Gi(K.t_end) - Gi(K.t_start); Vh = np.array([Gi(h + 1) - Gi(h) for h in range(K.t_start, K.t_end)]); ih = int(Vh.argmax())
        i0 = int(np.searchsorted(t, r["t0"] - 1e-9)); i3 = int(np.searchsorted(t, r["t3"] - 1e-9))
        ep = np.zeros(len(t), bool); ep[i0:i3] = True
        rows.append(dict(test=test, corridor=e.corridor, station_id=e.station_id, date=e.date, lanes=lanes, L=L, C=C, vf=vf,
                         vco=vco, t0=r["t0"], t2=r["t2"], t3=r["t3"], P=r["P"], D=r["D"], mu=r["mu"], V=V, V_ph=float(Vh[ih]),
                         V_ph_hour=K.t_start + ih, QDF=r["D"] / V, PLF1=(V / H) / float(Vh[ih]), D_over_C=r["D"] / C, mu_over_C=r["mu"] / C,
                         v_t2=float(v[i0:i3].min()), closure=r["checks"]["closure"], Q_max=float(r["mu"] * Wd[i0:i3].max()),
                         complete=r["checks"]["complete"], q_mean_ep=float(q[ep].mean()), q_mean_off=float(q[~ep].mean()),
                         q_rmse_vs_A=float(np.sqrt(((q - qA) ** 2).mean())), q_mean_vs_A_mean=float(qA.mean())))
        series[(e.station_id, e.date, test)] = (t, q, v)
R = pd.DataFrame(rows); R.to_csv(OUT / "f2_4_by_day.csv", index=False)

# consistency with f2_1 (Test A must reproduce the stored episodes)
A = R[R.test == "A"].merge(E, on=["station_id", "date"], suffixes=("", "_f21"))
assert len(A) == len(E), "Test A days differ from f2_1"
for c in ("t0", "t2", "t3", "P", "D", "mu", "V", "v_t2"):
    assert np.allclose(A[c], A[c + "_f21"], atol=1e-6), c
print("Test A reproduces f2_1 (t0, t2, t3, P, D, mu, V, v_t2) on", len(A), "station-days")


def qvdf_fit(d, n_ub, s_ub):
    P, DC, y = d.P.values, d.D_over_C.values, (d.vco / d.v_t2 - 1).values
    k = P <= P.mean() + Z.FIT_SD * P.std(ddof=1)
    t = pd.DataFrame(dict(P=P[k], dc=DC[k], y=y[k])).groupby("P").agg(dc=("dc", "mean"), y=("y", "mean"), days=("y", "size"))
    Pg, w = t.index.values.astype(float), t.days.values.astype(float)
    f_d, n = Z.power_fit(t.dc.values, Pg, w, 1.0, 10.0, n_ub)
    f_p, s_ = Z.power_fit(Pg, np.maximum(0, t.y.values), w, 1.0, 10.0, s_ub)
    return dict(f_d=f_d, n=n, f_p=f_p, s=s_, fit_days=int(k.sum()), fit_points=len(t))


def errs(d, p):
    Ph = p["f_d"] * d.D_over_C.values ** p["n"]; vh = d.vco.values / (1 + p["f_p"] * Ph ** p["s"])
    return dict(P_MAE_min=float(np.abs(Ph - d.P.values).mean() * 60), P_bias_min=float((Ph - d.P.values).mean() * 60),
                v_t2_MAE_kmh=float(np.abs(vh - d.v_t2.values).mean()))


fits = []
for st in mains:
    pA = {}
    for test in TESTS:
        d = R[(R.test == test) & (R.station_id == st)]
        for fit, n_ub in (("n=s=1", 1.0), ("free n,s>=1", 10.0)):
            p = qvdf_fit(d, n_ub, n_ub)
            if test == "A":
                pA[fit] = p
            row = dict(corridor=d.corridor.iloc[0], station_id=st, test=test, fit=fit, days=len(d), **p,
                       alpha=THETA * p["f_p"] * p["f_d"] ** p["s"], beta=p["n"] * p["s"], mu_over_C_mean=d.mu_over_C.mean(),
                       one_over_f_d=1 / p["f_d"], **errs(d, p))
            row.update({f"Aparams_{k}": v for k, v in errs(d, pA[fit]).items()})
            fits.append(row)
F = pd.DataFrame(fits); F.round(5).to_csv(OUT / "f2_4_qvdf_fits.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40)
print(F.round(4).to_string(index=False))

# figure: one typical day per station (median D/C day of Test A): 15-min flow A vs B and speed
GRID, MUTED = "#e1e0d9", "#52514e"
fig, axs = plt.subplots(2, len(mains), figsize=(6.8 * len(mains), 7.5), sharex=True)
for j, st in enumerate(mains):
    a = R[(R.test == "A") & (R.station_id == st)].copy()
    a["dist"] = (a.D_over_C - a.D_over_C.median()).abs(); day = a.sort_values(["dist", "date"]).iloc[0]
    tA, qA_, v = series[(st, day.date, "A")]; _, qB_, _ = series[(st, day.date, "B")]
    b = R[(R.test == "B") & (R.station_id == st) & (R.date == day.date)].iloc[0]
    ax = axs[0, j]
    ax.step(tA, qA_, where="post", color="#eb6834", lw=1.8, label=f"Test A, counted: D {day.D:,.0f} veh, V {day.V:,.0f} veh")
    ax.step(tA, qB_, where="post", color="#2a78d6", lw=1.8, label=f"Test B, from speed (S3): D {b.D:,.0f} veh, V {b.V:,.0f} veh")
    ax.axvspan(day.t0, day.t3, color=GRID, alpha=0.7, lw=0, label=f"episode t0-t3 ({day.t0:.2f}-{day.t3:.2f} h)")
    ax.set_ylabel("flow, all lanes (veh/h)"); ax.legend(frameon=False, fontsize=8, loc="lower left"); ax.set_ylim(0, None)
    ax.set_title(f"{kit_config.label(day.corridor)} station {st}, {day.date} (median D/C day)", loc="left", fontsize=10)
    ax = axs[1, j]
    ax.step(tA, v, where="post", color="#52514e", lw=1.6, label="observed 15-min speed")
    ax.axhline(day.vco, color="#0b0b0b", ls="--", lw=1, label=f"v_co = {K.v_co_ratio:.2f} v_f = {day.vco:.1f} km/h")
    ax.axvspan(day.t0, day.t3, color=GRID, alpha=0.7, lw=0)
    ax.set_ylabel("speed (km/h)"); ax.set_xlabel("hour (local time)"); ax.legend(frameon=False, fontsize=8, loc="lower left")
    ax.set_ylim(0, 130)
for ax in axs.ravel():
    ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True); ax.spines[["top", "right"]].set_visible(False)
plt.tight_layout(); plt.savefig(FIG / "f2_4_fig_flow_day.png", dpi=150); plt.close()
