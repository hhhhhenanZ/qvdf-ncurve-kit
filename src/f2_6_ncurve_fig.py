"""Step 6: N-curve figure, Test A (counted flow) vs Test B (flow from speed, fitted S3),
one typical day per main station (I-405 N 717760, I-405 S 718287).
Day choice: Test A day with P closest to the station median P; ties broken by the lowest closure, then by date.
Panels per station (column): 1 speed v(t) with v_co, t0, t2, t3 (speed only, so the same in all tests);
2 flow q(t), all lanes, A / B with C dashed; 3 N-curves as deviations from the Test A reference line
mu_A (t - t0) + G(t0) (each test anchored at its own G(t0), as Gd/Ad of the reference build()): G(t) solid, A(t) = G + Q dashed;
4 queue Q(t) = A - G = mu W, W = max(L/v - L/v_co, 0).
G(t) = cumulative 15-min flow from 07:00; episode, D = G(t3) - G(t0), mu = D/P from the reference build() exactly as f2_4
(lowest speed searched in 12:00-21:00); values are checked against results/tables/f2_4_by_day.csv.
Writes f2_6_fig_ncurves.png and f2_6_ncurve_days.csv.
Usage: python -B src/f2_6_ncurve_fig.py [--config config.yaml]
  (reads results/work/f2_0_i405_15min.parquet, results/tables/f2_4_by_day.csv and results/tables/f2_3_s3_params.csv)
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import s3_curve as s3
import ncurve_qvdf_core as Z
import kit_config

K = kit_config.load(); IN = OUT = K.tables; FIG = K.figures
kit_config.need(IN / "f2_4_by_day.csv", IN / "f2_3_s3_params.csv", K.work / "f2_0_i405_15min.parquet")
DT, PM0 = K.dt, K.pm_search_start
COL = {"A": "#eb6834", "B": "#2a78d6"}
LW = {"A": 1.9, "B": 1.9}
NAME = {"A": "Test A (counted flow)", "B": "Test B (flow from speed, fitted S3)"}
GRID, INK, MUTED = "#e1e0d9", "#0b0b0b", "#52514e"

R = pd.read_csv(IN / "f2_4_by_day.csv", dtype={"station_id": str})
SP = pd.read_csv(OUT / "f2_3_s3_params.csv", dtype={"station_id": str}).set_index(["station_id", "variant"])
mains = sorted(R.station_id.unique())
B = pd.read_parquet(K.work / "f2_0_i405_15min.parquet"); B["station_id"] = B.station_id.astype(str)
B = B[B.station_id.isin(mains)]; B["date"] = pd.to_datetime(B.ldate).dt.date.astype(str)
B = B.set_index(["station_id", "date"]).sort_index()

rows, days, Pmed = [], {}, {}
for st in mains:
    a = R[(R.test == "A") & (R.station_id == st)].copy()
    a["dist"] = (a.P - a.P.median()).abs()
    day = a.sort_values(["dist", "closure", "date"]).iloc[0]
    g = B.loc[(st, day.date)].sort_values("bin")
    t = K.t_start + g.bin.values * DT; v = g.speed_kmh.values.astype(float)
    te = np.concatenate([t, [t[-1] + DT]])
    k = t >= PM0; W = np.maximum(day.L / v - day.L / day.vco, 0); Wk = W[k]
    res = {}
    for test, var in (("A", None), ("B", "fitted")):
        if var is None:
            q = g.flow_vph.values.astype(float)
        else:
            p = SP.loc[(st, var)]; q = day.lanes * s3.flow(v, p.v_f_kmh, p.C_vphpl, p.r)
        r = Z.build(t[k], q[k], v[k], Wk, day.C, day.vco, day.vf, (PM0, float(K.t_end)), "", {})
        ref = R[(R.test == test) & (R.station_id == st) & (R.date == day.date)].iloc[0]
        for c in ("t0", "t2", "t3", "P", "D", "mu"):
            assert np.isclose(r[c], ref[c], atol=1e-6), (st, test, c)
        G = np.concatenate([[0.0], np.cumsum(q * DT)])                 # at bin edges, from period start
        Q = r["mu"] * np.concatenate([W, [W[-1]]])
        res[test] = dict(q=q, G=G, Q=Q, A=G + Q, **{c: r[c] for c in ("t0", "t2", "t3", "P", "D", "mu", "qmax")},
                         closure=r["checks"]["closure"])
        rows.append(dict(corridor=day.corridor, station_id=st, date=day.date, test=test, P_median_station=a.P.median(),
                         t0=r["t0"], t2=r["t2"], t3=r["t3"], P=r["P"], D=r["D"], mu=r["mu"], Q_max=r["qmax"],
                         closure=r["checks"]["closure"], v_t2=float(v[(t >= r["t0"]) & (t < r["t3"])].min())))
    days[st] = (day, t, te, v, res); Pmed[st] = a.P.median()
pd.DataFrame(rows).round(4).to_csv(OUT / "f2_6_ncurve_days.csv", index=False)

fig, axs = plt.subplots(4, len(mains), figsize=(7.0 * len(mains), 13.5), gridspec_kw=dict(height_ratios=[1, 1.15, 1.5, 1]))
for j, st in enumerate(mains):
    day, t, te, v, res = days[st]
    a, b = res["A"], res["B"]; t0, t2, t3 = a["t0"], a["t2"], a["t3"]
    i0 = int(np.argmin(np.abs(te - t0))); i3 = int(np.argmin(np.abs(te - t3)))
    lo, hi = t0 - 0.75, t3 + 0.75; w = (te >= lo - 1e-9) & (te <= hi + 1e-9)
    lab = kit_config.label(day.corridor)
    # 1 speed
    ax = axs[0, j]
    ax.step(t, v, where="post", color=MUTED, lw=1.6)
    ax.axhline(day.vco, color=INK, ls=":", lw=1.1)
    ax.text(K.t_start + 0.15, 6, f"dotted line: v_co = {K.v_co_ratio:.2f} v_f = {day.vco:.1f} km/h", fontsize=8, color=INK, va="bottom")
    ax.plot([t2], [float(v[np.searchsorted(t, t2) - 1])], "v", color=INK, ms=6)
    ax.set_ylim(0, 135); ax.set_xlim(K.t_start, K.t_end); ax.set_ylabel("speed v (km/h)")
    ax.set_title(f"{lab}, station {st}, {day.date}\nP = {a['P']:.2f} h (station median {Pmed[st]:.2f} h), "
                 f"closure {a['closure']:.2f}", loc="left", fontsize=10, pad=16)
    # 2 flow
    ax = axs[1, j]
    for test in ("A", "B"):
        ax.step(t, res[test]["q"], where="post", color=COL[test], lw=LW[test])
    ax.axhline(day.C, color=INK, ls="--", lw=1.0)
    ax.text(K.t_start + 0.1, day.C + 150, f"C = {day.C:,.0f} veh/h", fontsize=8, color=INK)
    ax.set_ylim(0, day.C * 1.12); ax.set_xlim(K.t_start, K.t_end); ax.set_ylabel("flow q, all lanes (veh/h)")
    ax.set_xlabel("hour (local time)")
    # 3 N-curves, deviations from mu_A (t - t0) + G(t0)
    ax = axs[2, j]
    for test in ("A", "B"):
        r = res[test]; base = a["mu"] * (te - t0) + r["G"][i0]
        ax.plot(te[w], (r["G"] - base)[w], color=COL[test], lw=LW[test])
        ax.plot(te[w], (r["A"] - base)[w], color=COL[test], lw=LW[test] * 0.8, ls="--")
    ax.axhline(0, color=INK, lw=0.8)
    ax.plot([t0, t3], [0, 0], "o", color=INK, ms=5, zorder=5)
    dB = b["D"] - a["D"]
    ax.plot([t3], [dB], "o", mfc="white", mec=COL["B"], ms=6, zorder=6)
    yl = ax.get_ylim(); yr = yl[1] - yl[0]; yl = (yl[0] - 0.30 * yr, yl[1] + 0.45 * yr); yr = yl[1] - yl[0]
    ax.annotate("", xy=(t0, yl[0] + 0.10 * yr), xytext=(t3, yl[0] + 0.10 * yr), arrowprops=dict(arrowstyle="<->", color=INK, lw=1))
    ax.text((t0 + t3) / 2, yl[0] + 0.03 * yr, f"P = t3 - t0 = {a['P']:.2f} h", ha="center", va="bottom", fontsize=8.5)
    ax.text(0.015, 0.97, f"D = G(t3) - G(t0):  A {a['D']:,.0f} veh,  B {b['D']:,.0f} veh ({100 * dB / a['D']:+.1f} %)\n"
            f"mu = D/P:  A {a['mu']:,.0f} veh/h,  B {b['mu']:,.0f} veh/h\n"
            f"Q_max = mu max W:  A {a['qmax']:.0f} veh,  B {b['qmax']:.0f} veh (A - G small: L = {day.L:.2f} km)",
            transform=ax.transAxes, va="top", fontsize=8.5, bbox=dict(fc="white", ec=GRID, lw=0.6))
    ax.set_ylim(yl); ax.set_xlim(lo, hi)
    ax.set_ylabel("N(t) - [mu_A (t - t0) + G(t0)] (veh)\n(each test at its own G(t0))", fontsize=9)
    # 4 queue
    ax = axs[3, j]
    for test in ("A", "B"):
        ax.plot(te[w], res[test]["Q"][w], color=COL[test], lw=LW[test])
    ax.set_xlim(lo, hi); ax.set_ylim(0, None); ax.set_ylabel("queue Q(t) = A - G (veh)"); ax.set_xlabel("hour (local time)")
    for i, ax in enumerate(axs[:, j]):
        for x in (t0, t3):
            ax.axvline(x, color=INK, lw=0.8, ls="-.", alpha=0.6)
        ax.axvline(t2, color=INK, lw=0.6, ls=":", alpha=0.6)
        if i < 2:
            ax.axvspan(t0, t3, color=GRID, alpha=0.6, lw=0)
        yt = ax.get_ylim()[1]
        for x, s in ((t0, "t0"), (t2, "t2"), (t3, "t3")):
            ax.text(x, yt, s, ha="center", va="bottom", fontsize=8, color=INK)
        ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True); ax.spines[["top", "right"]].set_visible(False)

h = [Line2D([], [], color=COL[x], lw=LW[x]) for x in ("A", "B")]
lb = [NAME[x] for x in ("A", "B")]
h += [Line2D([], [], color=INK, lw=1.4), Line2D([], [], color=INK, lw=1.0, ls="--"),
      Line2D([], [], marker="o", color=INK, ls="", ms=5), Line2D([], [], marker="o", mfc="white", mec=COL["B"], ls="", ms=6),
      Line2D([], [], color=INK, ls="-.", lw=0.8), Line2D([], [], marker="v", color=INK, ls="", ms=6)]
lb += ["N-curve panel: departure G(t), solid", "N-curve panel: arrival A(t) = G + Q, dashed; flow panel: capacity C",
       "G(t0) and G(t3) of Test A (deviation 0)", "G(t3) of Test B: offset = D_B - D_A",
       "t0, t3 = start and end of the episode (v < v_co); t2 dotted", "lowest 15-min speed v_t2 at t2; dotted line: v_co"]
fig.legend(h, lb, loc="lower center", ncol=3, frameon=False, fontsize=8.5, bbox_to_anchor=(0.5, 0.0))
fig.suptitle("N-curves on one typical day per station: counted flow (Test A) vs flow recovered from speed (Test B)",
             fontsize=11.5, x=0.01, ha="left")
plt.tight_layout(rect=(0, 0.07, 1, 0.97), h_pad=1.6)
plt.savefig(FIG / "f2_6_fig_ncurves.png", dpi=150); plt.close()
print(pd.DataFrame(rows).round(3).to_string(index=False))
