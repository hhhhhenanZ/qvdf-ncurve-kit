"""Step 5: compare Test B (flow from speed, S3 fitted) with Test A (observed flow).

Per station-day metrics from results/tables/f2_4_by_day.csv; QVDF fits from results/tables/f2_4_qvdf_fits.csv.
Errors of B against A, per main station, over its kept days (x = test value, a = Test A value):
  bias = mean(x - a); MAE = mean|x - a|; RMSE = sqrt(mean (x - a)^2); rel_MAE = MAE / mean|a| (%); rel_bias = bias / mean(a) (%);
  r = Pearson correlation of x and a across days (does the test keep the day-to-day variation?).
Propagation (per day, log ratios, exact identities because P, C and the episode are the same in both tests):
  e_X = ln(X_B / X_A);  e_QDF = e_D - e_V;  e_PLF1 = e_V - e_Vph;  e_D = e_mu = e_(D/C) = ln of the in-episode mean-flow ratio.
  Day flow error = e_V (07-21 mean flow), split into in-episode (e_D) and off-episode flow error.
  P from the QVDF with Test A parameters (n = 1): P_hat_B - P_hat_A = f_d,A (D/C_B - D/C_A).
Writes f2_5_errors.csv, f2_5_main_table.csv, f2_5_propagation.csv, f2_5_error_correlations.csv, f2_5_fig_B_vs_A.png.
Usage: python -B src/f2_5_compare.py [--config config.yaml]   (reads the f2_4 tables from results/tables)
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import kit_config

K = kit_config.load(); OUT = K.tables; FIG = K.figures
kit_config.need(OUT / "f2_4_by_day.csv", OUT / "f2_4_qvdf_fits.csv")
R = pd.read_csv(OUT / "f2_4_by_day.csv", dtype={"station_id": str})
F = pd.read_csv(OUT / "f2_4_qvdf_fits.csv", dtype={"station_id": str})
METRICS = [("t0", "h"), ("t2", "h"), ("t3", "h"), ("P", "h"), ("v_t2", "km/h"), ("D", "veh"), ("V", "veh"), ("V_ph", "veh/h"),
           ("mu", "veh/h"), ("mu_over_C", "-"), ("D_over_C", "-"), ("QDF", "-"), ("PLF1", "-"), ("closure", "-"), ("Q_max", "veh")]
KEY = ["station_id", "date"]
A = R[R.test == "A"].set_index(KEY)
NAME = {c: kit_config.label(c) for c in K.corridors}

err, prop, cors = [], [], []
for test in ("B",):
    X = R[R.test == test].set_index(KEY).loc[A.index]
    for st in A.index.get_level_values(0).unique():
        a, x = A.loc[st], X.loc[st]; unit = NAME[a.corridor.iloc[0]]
        for m, u in METRICS:
            d = x[m] - a[m]; ma = a[m].abs().mean()
            same = bool(np.allclose(x[m], a[m], atol=1e-9))
            err.append(dict(test=test, unit=unit, station_id=st, metric=m, unit_of_metric=u, days=len(a), mean_A=a[m].mean(),
                            mean_test=x[m].mean(), bias=d.mean(), MAE=d.abs().mean(), RMSE=float(np.sqrt((d ** 2).mean())),
                            rel_bias_pct=100 * d.mean() / a[m].mean() if a[m].mean() else np.nan,
                            rel_MAE_pct=100 * d.abs().mean() / ma if ma else np.nan,
                            pearson_r=np.nan if same else float(np.corrcoef(x[m], a[m])[0, 1]), identical=same))
        e = pd.DataFrame({k: np.log(x[k] / a[k]) for k in ("V", "V_ph", "D", "QDF", "PLF1", "D_over_C", "mu")})
        e["flow_off"] = np.log(x.q_mean_off / a.q_mean_off); e["flow_nrmse"] = x.q_rmse_vs_A / x.q_mean_vs_A_mean
        fA = F[(F.station_id == st) & (F.test == "A") & (F.fit == "n=s=1")].f_d.iloc[0]
        fX = F[(F.station_id == st) & (F.test == test) & (F.fit == "n=s=1")].f_d.iloc[0]
        dP = fA * (x.D_over_C - a.D_over_C) * 60
        prop.append(dict(test=test, unit=unit, station_id=st, days=len(a),
                         flow_nrmse_15min_mean=e.flow_nrmse.mean(),
                         e_V_mean=e.V.mean(), e_V_sd=e.V.std(), e_flow_off_mean=e.flow_off.mean(), e_flow_off_sd=e.flow_off.std(),
                         e_D_mean=e.D.mean(), e_D_sd=e.D.std(), e_Vph_mean=e.V_ph.mean(), e_Vph_sd=e.V_ph.std(),
                         e_QDF_mean=e.QDF.mean(), e_QDF_sd=e.QDF.std(), e_PLF1_mean=e.PLF1.mean(), e_PLF1_sd=e.PLF1.std(),
                         check_QDF_identity=float((e.QDF - (e.D - e.V)).abs().max()),
                         check_PLF1_identity=float((e.PLF1 - (e.V - e.V_ph)).abs().max()),
                         check_D_equals_DC_equals_mu=float(max((e.D - e.D_over_C).abs().max(), (e.D - e.mu).abs().max())),
                         corr_eD_eV=e.D.corr(e.V), corr_eV_eVph=e.V.corr(e.V_ph),
                         P_shift_Aparams_mean_min=dP.mean(), P_shift_Aparams_MAE_min=dP.abs().mean(),
                         f_d_A=fA, f_d_test=fX, f_d_ratio_minus_1=fX / fA - 1, DC_ratio_minus_1_mean=float(np.exp(e.D).mean() - 1)))
        C_ = e[["V", "flow_off", "D", "V_ph", "QDF", "PLF1", "D_over_C"]].rename(
            columns={"V": "e_flow_day(=e_V)", "flow_off": "e_flow_off_episode", "D": "e_flow_in_episode(=e_D)"}).corr()
        for i in C_.index:
            for j in C_.columns:
                cors.append(dict(test=test, unit=unit, station_id=st, error_1=i, error_2=j, pearson_r=C_.loc[i, j]))
E_ = pd.DataFrame(err); E_.round(5).to_csv(OUT / "f2_5_errors.csv", index=False)
PR = pd.DataFrame(prop); PR.round(5).to_csv(OUT / "f2_5_propagation.csv", index=False)
CO = pd.DataFrame(cors); CO.round(4).to_csv(OUT / "f2_5_error_correlations.csv", index=False)
MAIN = ["D", "V", "V_ph", "mu_over_C", "D_over_C", "QDF", "PLF1", "closure"]
T = E_[(E_.test == "B") & E_.metric.isin(MAIN)][["unit", "metric", "unit_of_metric", "mean_A", "mean_test", "bias", "MAE", "RMSE",
                                                  "rel_MAE_pct", "pearson_r"]]
T.round(4).to_csv(OUT / "f2_5_main_table.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40)
print(E_[E_.metric.isin(MAIN + ["P", "v_t2", "t0", "t3"])].round(4).to_string(index=False))
print(PR.round(4).T.to_string())
print(CO[(CO.test == "B") & CO.error_1.str.startswith("e_flow")].pivot_table(index=["unit", "error_1"], columns="error_2", values="pearson_r").round(2).to_string())

# figure: Test B vs Test A, one panel per metric, 1:1 line, one colour per corridor
COL = {kit_config.label(c): kit_config.PALETTE[i % 4] for i, c in enumerate(K.corridors)}; GRID, INK = "#e1e0d9", "#0b0b0b"
PAN = [("D", "D, episode demand (veh, all lanes)"), ("V", "V, volume 07-21 (veh, all lanes)"), ("QDF", "QDF = D/V (-)"),
       ("PLF1", "PLF1 = (V/H)/V_ph (-)"), ("D_over_C", "D/C (h)"), ("mu", "mu, discharge rate (veh/h, all lanes)")]
X = R[R.test == "B"].set_index(KEY).loc[A.index].reset_index(); Aa = A.reset_index()
fig, axs = plt.subplots(2, 3, figsize=(15, 9.6))
for ax, (m, lab) in zip(axs.ravel(), PAN):
    for st in Aa.station_id.unique():
        k = Aa.station_id == st; u = NAME[Aa.corridor[k].iloc[0]]
        r = E_[(E_.test == "B") & (E_.station_id == st) & (E_.metric == m)].iloc[0]
        ax.scatter(Aa[m][k], X[m][k], s=12, color=COL[u], alpha=0.65, lw=0,
                   label=f"{u}: bias {r.rel_bias_pct:+.1f} %, rel. MAE {r.rel_MAE_pct:.1f} %, r {r.pearson_r:.2f}")
    lo = min(Aa[m].min(), X[m].min()); hi = max(Aa[m].max(), X[m].max()); pad = 0.04 * (hi - lo); lo, hi = lo - pad, hi + pad
    ax.plot([lo, hi], [lo, hi], color=INK, lw=1, ls="--", label="1:1")
    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi); ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel(f"Test A, observed flow: {lab}", fontsize=8.5); ax.set_ylabel("Test B, flow from speed (S3)", fontsize=8.5)
    ax.set_title(m.replace("_over_", "/"), loc="left", fontsize=10)
    ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True); ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=7, loc="upper left")
fig.suptitle("Test B (flow recovered from speed with a fitted S3 curve) vs Test A (counted flow), one dot per station-day; "
             "rel. MAE = MAE / mean of Test A", x=0.01, ha="left", fontsize=10)
plt.tight_layout(); plt.savefig(FIG / "f2_5_fig_B_vs_A.png", dpi=150); plt.close()
