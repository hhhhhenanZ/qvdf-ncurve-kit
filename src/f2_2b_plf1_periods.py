"""F2 step 2b: PLF1, the peak-load factor of the main work, on the PeMS D7 I-405 station-days of F2 step 1.

Definitions (per day, period [a, b], H = b - a hours; volumes are totals over all lanes, veh):
  V      = G(b) - G(a), counted vehicles in the period (G = cumulative counted flow)
  V_h    = G(h + 1) - G(h), volume of clock hour h (h = a, ..., b - 1); 15-min data are summed to clock hours
  V_ph   = max_h V_h, highest clock-hour volume inside the period (veh/h)
  PLF1   = (V / H) / V_ph, range [1/H, 1] by construction; it does not use the episode (D, P)
  PLF_Q  = V / (H x D) = 1 / (H x QDF), the earlier PLF (unit 1/h), kept for comparison only
  QDF    = D / V; D/C with C = capacity_vph (all lanes, veh/h); P = t3 - t0 (episode of f2_1)
  Check column: PLF1_roll60 uses the highest rolling 60-min volume (four 15-min bins, any start), as the PLF1 column
  of f2_1_episodes_by_day.csv; PLF1_roll60 <= PLF1.
Periods: 07:00-21:00 (H = 14, main, as the 2022 QVDF paper; contains every kept episode), 14:00-20:00 (H = 6, PM period)
and 16:00-18:00 (H = 2, sensitivity).
Days: the kept station-days of results/tables/f2_1_episodes_by_day.csv; volumes from results/work/f2_0_i405_15min.parquet;
main station per corridor = main_station in f2_1_summary.csv.
Usage: python -B src/f2_2b_plf1_periods.py [--config config.yaml]   (inputs: results/tables/f2_1_*.csv, results/work/f2_0_i405_15min.parquet)
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import kit_config

K = kit_config.load(); IN = OUT = K.tables; FIG = K.figures
kit_config.need(IN / "f2_1_episodes_by_day.csv", IN / "f2_1_summary.csv", K.work / "f2_0_i405_15min.parquet")
PERIODS = tuple(K.plf1_periods); MAINP = PERIODS[0][0]
DT = K.dt


def period_values(te, G, q, a, b):
    """V, clock-hour V_ph (and its hour), rolling 60-min V_ph for one period."""
    Gi = lambda x: float(np.interp(x, te, G))
    V = Gi(b) - Gi(a)
    hours = np.arange(a, b)
    Vh = np.array([Gi(h + 1) - Gi(h) for h in hours])
    k = int(Vh.argmax())
    t = te[:-1]; m = (t >= a - 1e-9) & (t < b - 1e-9)
    roll = pd.Series(q[m]).rolling(4).mean().max()
    return dict(V=V, V_ph=float(Vh[k]), V_ph_hour=int(hours[k]), V_ph_roll60=float(roll))


E = pd.read_csv(IN / "f2_1_episodes_by_day.csv", dtype={"station_id": str})
S = pd.read_csv(IN / "f2_1_summary.csv", dtype={"station_id": str})
mains = set(S.loc[S.main_station, "station_id"])
B = pd.read_parquet(K.work / "f2_0_i405_15min.parquet")
B["station_id"] = B.station_id.astype(str); B["date"] = pd.to_datetime(B.ldate).dt.date.astype(str)
B = B.set_index(["station_id", "date"]).sort_index()
rows, chk = [], []
for e in E.itertuples():
    g = B.loc[(e.station_id, e.date)].sort_values("bin")
    t = K.t_start + g.bin.values * DT; q = g.flow_vph.values.astype(float)
    te = np.concatenate([t, [t[-1] + DT]]); G = np.concatenate([[0.0], np.cumsum(q * DT)])
    corr = kit_config.label(e.corridor)
    for per, a0, b0 in PERIODS:
        H = b0 - a0; r = period_values(te, G, q, a0, b0)
        if per == MAINP:
            chk.append((r["V"] - e.V, (r["V"] / H) / r["V_ph_roll60"] - e.PLF1))
        rows.append(dict(unit=corr, station_id=e.station_id, main=e.station_id in mains, date=e.date, period=per, H=H,
                         V=r["V"], V_ph=r["V_ph"], V_ph_hour=r["V_ph_hour"], PLF1=(r["V"] / H) / r["V_ph"],
                         PLF1_roll60=(r["V"] / H) / r["V_ph_roll60"], D=e.D, P=e.P, C=e.C, D_over_C=e.D / e.C,
                         t0=e.t0, t3=e.t3, QDF=e.D / r["V"], PLF_Q=r["V"] / (H * e.D),
                         episode_inside=bool(e.t0 >= a0 and e.t3 <= b0)))
R = pd.DataFrame(rows)
R["PLF1_in_range"] = (R.PLF1 >= 1 / R.H - 1e-9) & (R.PLF1 <= 1 + 1e-9)
R.to_csv(OUT / "f2_2b_plf1_by_day.csv", index=False)
pc = np.array(chk)
checks = pd.DataFrame([
    dict(check="max |V - V of f2_1| (veh), 07-21", value=float(np.abs(pc[:, 0]).max())),
    dict(check="max |PLF1_roll60 - PLF1 column of f2_1|, 07-21", value=float(np.abs(pc[:, 1]).max())),
    dict(check="max |PLF_Q x H x QDF - 1|", value=float((R.PLF_Q * R.H * R.QDF - 1).abs().max())),
    dict(check="station-days x periods with PLF1 outside [1/H, 1]", value=float((~R.PLF1_in_range).sum())),
    dict(check="station-days x periods with PLF1_roll60 > PLF1", value=float((R.PLF1_roll60 > R.PLF1 + 1e-12).sum())),
])
checks.to_csv(OUT / "f2_2b_checks.csv", index=False)
summ = []
for unit in [kit_config.label(c) for c in K.corridors]:
    for main_only in (True, False):
        for per, a0, b0 in PERIODS:
            g = R[(R.unit == unit) & (R.period == per)]
            if main_only:
                g = g[g.main]
            sp = lambda c: g.PLF1.corr(g[c], method="spearman")
            summ.append(dict(unit=unit, stations=("main station " + ",".join(sorted(g.station_id.unique()))) if main_only
                             else "all stations with kept days", period=per, H=b0 - a0, days=len(g),
                             episode_inside_share=g.episode_inside.mean(), PLF1_median=g.PLF1.median(),
                             PLF1_p10=g.PLF1.quantile(.1), PLF1_p90=g.PLF1.quantile(.9), PLF1_min=g.PLF1.min(), PLF1_max=g.PLF1.max(),
                             PLF1_out_of_range_share=(~g.PLF1_in_range).mean(), PLF1_roll60_median=g.PLF1_roll60.median(),
                             PLF_Q_median=g.PLF_Q.median(), QDF_median=g.QDF.median(), D_over_C_median=g.D_over_C.median(),
                             P_median=g.P.median(), V_ph_hour_mode=int(g.V_ph_hour.mode().iloc[0]),
                             spearman_PLF1_QDF=sp("QDF"), spearman_PLF1_DC=sp("D_over_C"), spearman_PLF1_P=sp("P")))
SU = pd.DataFrame(summ); SU.round(4).to_csv(OUT / "f2_2b_plf1_summary.csv", index=False)
pd.set_option("display.width", 250)
print(checks.to_string(index=False))
print(SU.round(3)[["unit", "stations", "period", "days", "PLF1_median", "PLF1_p10", "PLF1_p90", "QDF_median",
                   "V_ph_hour_mode", "spearman_PLF1_QDF"]].to_string(index=False))

# figure: PLF1 per main-station day, three periods (left), PLF1 vs QDF on 07-21 (middle),
# earlier definition PLF_Q = V/(H D) = 1/(H QDF) vs PLF1 on 07-21 (right)
COL = {kit_config.label(c): kit_config.PALETTE[i % 4] for i, c in enumerate(K.corridors)}; MUTED, GRID = "#52514e", "#e1e0d9"
M = R[R.main]
fig, axs = plt.subplots(1, 3, figsize=(19.5, 5.4))
ax = axs[0]
for i, (per, a0, b0) in enumerate(PERIODS):
    for j, u in enumerate(COL):
        d = M[(M.unit == u) & (M.period == per)].PLF1.values
        x = i + (j - 0.5) * 0.3
        bp = ax.boxplot([d], positions=[x], widths=0.22, patch_artist=True, showfliers=False,
                        medianprops=dict(color="#0b0b0b", lw=1.5), boxprops=dict(edgecolor=MUTED))
        bp["boxes"][0].set_facecolor(COL[u]); bp["boxes"][0].set_alpha(0.5)
        ax.scatter(x + np.random.default_rng(1).uniform(-0.06, 0.06, len(d)), d, s=5, color=COL[u], alpha=0.4, lw=0)
    ax.hlines(1 / (b0 - a0), i - 0.4, i + 0.4, color=MUTED, ls="--", lw=1)
for u, c in COL.items():
    ax.plot([], [], "s", color=c, alpha=0.6, label=f"{u} (main station)")
ax.set_xticks(range(3)); ax.set_xticklabels([f"{p} (H = {b - a} h)" for p, a, b in PERIODS])
ax.set_ylim(0, 1.05); ax.set_ylabel("PLF1 = (V/H)/V_ph (-)"); ax.legend(frameon=False, loc="lower right")
ax.set_title("PLF1 per day by period (dashed: lower bound 1/H)", loc="left", fontsize=10)
ax = axs[1]
for u, c in COL.items():
    g = M[(M.unit == u) & (M.period == MAINP)]
    ax.scatter(g.QDF, g.PLF1, s=10, color=c, alpha=0.6, lw=0,
               label=f"{u}, Spearman rho = {g.PLF1.corr(g.QDF, method='spearman'):+.2f}")
ax.set_xlabel("QDF = D/V, 07-21 (-)"); ax.set_ylabel("PLF1, 07-21 (-)"); ax.legend(frameon=False)
ax.set_title("PLF1 vs QDF, 07:00-21:00", loc="left", fontsize=10)
ax = axs[2]
M7 = M[M.period == MAINP]
for u, c in COL.items():
    g = M7[M7.unit == u]
    ax.scatter(g.PLF1, g.PLF_Q, s=10, color=c, alpha=0.6, lw=0,
               label=f"{u}: 1/(H QDF) {g.PLF_Q.min():.2f}-{g.PLF_Q.max():.2f} 1/h, PLF1 {g.PLF1.min():.2f}-{g.PLF1.max():.2f}")
hi = max(1.0, float(M7.PLF_Q.max()), float(M7.PLF1.max())) * 1.05
ax.plot([0, hi], [0, hi], color="#0b0b0b", lw=1, ls="--", label="1:1 (numeric values)")
ax.set_xlim(0, hi); ax.set_ylim(0, hi); ax.set_aspect("equal", adjustable="box")
ax.set_xlabel("PLF1 = (V/H)/V_ph, 07-21 (-)"); ax.set_ylabel("earlier definition V/(H D) = 1/(H QDF), H = 14 h (1/h)")
ax.set_title("Earlier definition 1/(H QDF) vs PLF1, 07:00-21:00", loc="left", fontsize=10)
ax.legend(frameon=False, fontsize=7.5, loc="upper left")
ax.text(0.02, 0.80, "The earlier quantity equals 1/(14 QDF) on every day (it restates QDF);\nPLF1 stays in a narrow band near 0.85-0.95.",
        transform=ax.transAxes, fontsize=8, color=MUTED, va="top")
for ax in axs:
    ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True); ax.spines[["top", "right"]].set_visible(False)
plt.tight_layout(); plt.savefig(FIG / "f2_2b_fig_plf1.png", dpi=150); plt.close()
