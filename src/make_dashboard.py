"""Build the static dashboard docs/index.html from the result tables and figures (no data needed).

Copies results/figures/*.png to docs/assets/ and writes one self-contained HTML page (inline CSS and a small
tab script; images referenced relatively), so GitHub Pages can serve it from the /docs folder.
Usage: python -B src/make_dashboard.py [--config config.yaml]"""
import html
import shutil
from pathlib import Path

import pandas as pd

import kit_config

K = kit_config.load()
DOCS = kit_config.REPO / "docs"; ASSETS = DOCS / "assets"; ASSETS.mkdir(parents=True, exist_ok=True)
T = K.tables
kit_config.need(*(T / f for f in ("f2_1_summary.csv", "f2_2b_plf1_summary.csv", "f2_3_s3_params.csv", "f2_4_qvdf_fits.csv",
                                  "f2_5_main_table.csv", "f2_5_errors.csv", "f2_6_ncurve_days.csv")))
FIGS = ["f2_3_fig_qv_s3.png", "f2_5_fig_B_vs_A.png", "f2_4_fig_flow_day.png", "f2_6_fig_ncurves.png", "f2_2b_fig_plf1.png"]
for f in FIGS:
    kit_config.need(K.figures / f)
    shutil.copyfile(K.figures / f, ASSETS / f)

rd = lambda f: pd.read_csv(T / f, dtype={"station_id": str})
SU = rd("f2_1_summary.csv"); M = SU[SU.main_station].sort_values("corridor")
S3 = rd("f2_3_s3_params.csv"); FIT = rd("f2_4_qvdf_fits.csv"); MT = rd("f2_5_main_table.csv"); ER = rd("f2_5_errors.csv")
PL = rd("f2_2b_plf1_summary.csv"); ND = rd("f2_6_ncurve_days.csv")
lab = kit_config.label
e = html.escape


def table(df, cols, heads, fmts, note=""):
    h = "".join(f"<th>{e(x)}</th>" for x in heads)
    body = ""
    for _, r in df.iterrows():
        tds = []
        for c, f in zip(cols, fmts):
            v = r[c]
            if not f:
                s = str(v)
            elif isinstance(v, float) and pd.isna(v):
                s = ""
            elif f == "smart":                      # thousands with separators, small values with 3-4 significant digits
                s = f"{v:,.0f}" if abs(v) >= 100 else f"{v:.4g}"
                s = "0" if s in ("-0", "0") else s
            elif f == "smart+":
                s = f"{v:+,.0f}" if abs(v) >= 100 else f"{v:+.3g}"
                s = "0" if s in ("-0", "+0") else s
            else:
                s = f.format(v)
            tds.append(f"<td>{e(s)}</td>")
        body += "<tr>" + "".join(tds) + "</tr>"
    n = f'<p class="note">{note}</p>' if note else ""
    return f'<div class="tw"><table><thead><tr>{h}</tr></thead><tbody>{body}</tbody></table></div>{n}'


def fig(f, alt):
    return f'<figure><a href="assets/{f}"><img src="assets/{f}" alt="{e(alt)}" loading="lazy"></a><figcaption>{e(alt)}</figcaption></figure>'


# --- overview tiles
tiles = ""
for _, r in M.iterrows():
    fa = FIT[(FIT.station_id == r.station_id) & (FIT.test == "A") & (FIT.fit == "n=s=1")].iloc[0]
    fb = FIT[(FIT.station_id == r.station_id) & (FIT.test == "B") & (FIT.fit == "n=s=1")].iloc[0]
    tiles += (f'<div class="tile"><h3>{e(lab(r.corridor))}, station {e(r.station_id)}</h3><dl>'
              f'<dt>kept days</dt><dd>{int(r.days_kept)}</dd><dt>median P</dt><dd>{r.P_median:.2f} h</dd>'
              f'<dt>median D/C</dt><dd>{r.DC_median:.2f} h</dd><dt>median QDF</dt><dd>{r.QDF_median:.3f}</dd>'
              f'<dt>f_d (n = s = 1), A &rarr; B</dt><dd>{fa.f_d:.3f} &rarr; {fb.f_d:.3f}</dd>'
              f'<dt>f_p (s = 1)</dt><dd>{fa.f_p:.3f}</dd></dl></div>')

st_tab = table(M.assign(corr=M.corridor.map(lab)), ["corr", "station_id", "lanes", "L_km", "C", "vco_kmh", "days_kept", "t0_median", "t3_median",
               "P_median", "D_median", "QDF_median", "PLF1_median", "T1_f_d", "T1_f_p", "T1_E_P_median", "E_D_median"],
               ["corridor", "station", "lanes", "L (km)", "C (veh/h)", "v_co (km/h)", "kept days", "t0 med. (h)", "t3 med. (h)",
                "P med. (h)", "D med. (veh)", "QDF med.", "PLF1 med.", "f_d (T1)", "f_p (T1)", "E_P", "E_D"],
               [None, None, "{:.0f}", "{:.3f}", "{:,.0f}", "{:.1f}", "{:.0f}", "{:.2f}", "{:.2f}", "{:.2f}", "{:,.0f}", "{:.3f}", "{:.3f}",
                "{:.3f}", "{:.3f}", "{:.1%}", "{:.1%}"],
               "Main station per corridor (most kept days). T1: n = s = 1, f_d = median P/(D/C) on odd-date calibration days; "
               "E_P, E_D = median relative errors on even-date test days. All stations: results/tables/f2_1_summary.csv.")

s3_tab = table(S3.assign(corr=S3.corridor.map(lab)), ["corr", "station_id", "v_f_kmh", "C_vphpl", "r", "m", "v_c_kmh", "fit_bins", "fit_days",
               "RMSE_vphpl", "bias_vphpl", "R2", "RMSE_below_vc", "RMSE_above_vc"],
               ["corridor", "station", "v_f (km/h)", "C (veh/h/lane)", "r = v_c/v_f", "m", "v_c (km/h)", "bins", "days", "RMSE",
                "bias", "R²", "RMSE below v_c", "RMSE above v_c"],
               [None, None, "{:.1f}", "{:,.0f}", "{:.3f}", "{:.2f}", "{:.1f}", "{:,.0f}", "{:.0f}", "{:.0f}", "{:.0f}", "{:.2f}", "{:.0f}", "{:.0f}"],
               "RMSE and bias of flow per lane (veh/h/lane), all 15-min bins of observed weekdays 07-21.")

NM = {"D": "D (veh)", "V": "V (veh)", "V_ph": "V_ph (veh/h)", "mu_over_C": "mu/C", "D_over_C": "D/C (h)", "QDF": "QDF", "PLF1": "PLF1",
      "closure": "closure"}
mt = MT.assign(m=MT.metric.map(NM))
ab_tab = table(mt, ["unit", "m", "mean_A", "mean_test", "bias", "MAE", "rel_MAE_pct", "pearson_r"],
               ["corridor", "metric", "mean A", "mean B", "bias (B - A)", "MAE", "rel. MAE (%)", "r (B, A)"],
               [None, None, "smart", "smart", "smart+", "smart", "{:.1f}", "{:.2f}"],
               "Per station-day, main stations. rel. MAE = MAE / mean of Test A. Empty r: identical in both tests.")
same = ER[ER.identical].groupby("unit").metric.apply(lambda s: ", ".join(s)).to_dict()
same_txt = "; ".join(f"{k}: {v}" for k, v in same.items())

fit_tab = table(FIT.assign(corr=FIT.corridor.map(lab)), ["corr", "test", "fit", "f_d", "n", "f_p", "s", "alpha", "beta", "fit_days", "fit_points",
                "P_MAE_min", "v_t2_MAE_kmh", "Aparams_P_MAE_min"],
                ["corridor", "test", "fit", "f_d", "n", "f_p", "s", "alpha", "beta", "fit days", "points", "P MAE (min)",
                 "v_t2 MAE (km/h)", "P MAE, A params (min)"],
                [None, None, None, "{:.3f}", "{:.3f}", "{:.3f}", "{:.3f}", "{:.3f}", "{:.3f}", "{:.0f}", "{:.0f}", "{:.1f}", "{:.2f}", "{:.1f}"],
                "Weighted bounded fit: one point per distinct P weighted by days, days with P &le; mean + 2 SD. "
                "alpha = (8/15) f_p f_d^s, beta = n s. In-sample errors on all kept days.")

pl = PL[PL.stations.str.startswith("main")]
pl_tab = table(pl, ["unit", "period", "H", "days", "PLF1_median", "PLF1_p10", "PLF1_p90", "QDF_median", "V_ph_hour_mode", "spearman_PLF1_QDF"],
               ["corridor", "period", "H (h)", "days", "PLF1 median", "p10", "p90", "QDF median", "peak hour (mode)", "Spearman PLF1-QDF"],
               [None, None, "{:.0f}", "{:.0f}", "{:.3f}", "{:.3f}", "{:.3f}", "{:.3f}", "{:.0f}", "{:+.2f}"],
               "PLF1 = (V/H)/V_ph with V_ph = highest clock-hour volume in the period; range [1/H, 1]. Main stations.")

nd_tab = table(ND.assign(corr=ND.corridor.map(lab)), ["corr", "station_id", "date", "test", "t0", "t2", "t3", "P", "D", "mu", "Q_max", "closure", "v_t2"],
               ["corridor", "station", "date", "test", "t0", "t2", "t3", "P (h)", "D (veh)", "mu (veh/h)", "Q_max (veh)", "closure", "v_t2 (km/h)"],
               [None, None, None, None, "{:.2f}", "{:.3f}", "{:.2f}", "{:.2f}", "{:,.0f}", "{:,.0f}", "{:.0f}", "{:.3f}", "{:.1f}"],
               "Typical day = Test A day with P closest to the station median P (ties: lowest closure, then date).")

SECTIONS = [
    ("overview", "Overview", f"""
<p>Two checks of the queue-based volume-delay function (QVDF) and the cumulative-curve (N-curve) method on two Caltrans PeMS
District 7 freeway corridors, I-405 northbound and southbound (5-min detector data, June 2025 - June 2026, weekdays 07:00-21:00).
<b>Test A</b> uses the counted flow; <b>Test B</b> recovers flow from the observed speed with a station-fitted S3 fundamental
diagram, as in a speed-only (probe) data setting. The same congestion episodes are used in both tests, so the difference shows
what the speed-to-flow step costs.</p>
<p class="concl"><b>Conclusion.</b> With an S3 curve fitted to the station's own speed-flow data, the congestion quantities are recovered
well: D and D/C within about 2 % (relative MAE, day-to-day correlation 0.99-1.00), QDF within 1.7-5.5 % and f_d of the first-order
QVDF within 1.4 %; t0, t2, t3, P, v_t2, f_p and s do not change. The error is in the uncongested flows: V and V_ph lose most of their
day-to-day variation, so PLF1 is the least reliable output.</p>
<div class="tiles">{tiles}</div>
<h3>Main stations</h3>{st_tab}"""),
    ("s3", "S3 fit", f"""
<p>S3 curve: v = v_f / [1 + (k/k_c)^m]^(2/m), v_c = r v_f, k_c = C/v_c, m = 2 ln2 / ln(1/r). v_f and r on a grid, C in closed form;
objective = squared error of flow given speed (the direction in which the curve is used).</p>{s3_tab}
{fig("f2_3_fig_qv_s3.png", "Speed-flow scatter (15-min, observed weekdays) with the fitted S3 curve, one panel per main station")}"""),
    ("ab", "Test A vs B", f"""<p>Identical in both tests on every day: {e(same_txt)}.</p>{ab_tab}
{fig("f2_5_fig_B_vs_A.png", "Test B vs Test A per station-day: D, V, QDF, PLF1, D/C, mu")}
{fig("f2_4_fig_flow_day.png", "Flow from counts (A) and from speed (B) on the median-D/C day of each station")}"""),
    ("ncurve", "N-curves", f"""<p>Speed, flow, N-curves (as deviations from the Test A reference line mu_A (t - t0) + G(t0)) and queue
Q(t) = A - G = mu W on one typical day per station.</p>{nd_tab}
{fig("f2_6_fig_ncurves.png", "N-curves on one typical day per station, Test A vs Test B")}"""),
    ("qvdf", "QVDF parameters", f"""<p>P = f_d (D/C)^n; v_co / v_t2 - 1 = f_p P^s. Main fit n = s = 1; free fit n, s &ge; 1 is a
diagnostic.</p>{fit_tab}"""),
    ("plf1", "PLF1", f"""{pl_tab}{fig("f2_2b_fig_plf1.png", "PLF1 per day by period, PLF1 vs QDF, earlier definition 1/(H QDF) vs PLF1")}"""),
]

nav = "".join(f'<a href="#{k}" data-tab="{k}">{e(t)}</a>' for k, t, _ in SECTIONS)
body = "".join(f'<section id="{k}"><h2>{e(t)}</h2>{c}</section>' for k, t, c in SECTIONS)
page = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>qvdf-ncurve-kit: QVDF and N-curve checks on PeMS I-405</title>
<style>
:root{{--ink:#1d1d1b;--muted:#5d5c57;--line:#e1e0d9;--bg:#fbfbf9;--acc:#2a78d6}}
*{{box-sizing:border-box}} body{{margin:0;font:15px/1.5 system-ui,-apple-system,"Segoe UI",Roboto,sans-serif;color:var(--ink);background:var(--bg)}}
header{{padding:22px 28px 0;max-width:1280px;margin:auto}} h1{{font-size:22px;margin:0 0 4px}} header p{{margin:0;color:var(--muted)}}
nav{{position:sticky;top:0;background:var(--bg);border-bottom:1px solid var(--line);z-index:2}}
nav div{{max-width:1280px;margin:auto;padding:0 20px;display:flex;flex-wrap:wrap;gap:4px}}
nav a{{padding:10px 12px;color:var(--muted);text-decoration:none;border-bottom:2px solid transparent}}
nav a.on{{color:var(--ink);border-bottom-color:var(--acc)}}
main{{max-width:1280px;margin:auto;padding:8px 28px 40px}} h2{{font-size:19px;margin:22px 0 10px}} h3{{font-size:15px;margin:18px 0 8px}}
.tw{{overflow-x:auto}} table{{border-collapse:collapse;font-size:13px;font-variant-numeric:tabular-nums;margin:6px 0}}
th,td{{padding:4px 9px;border-bottom:1px solid var(--line);text-align:right;white-space:nowrap}} th{{color:var(--muted);font-weight:600}}
th:first-child,td:first-child{{text-align:left}} .note{{color:var(--muted);font-size:12.5px;margin:2px 0 14px}}
figure{{margin:14px 0}} img{{max-width:100%;border:1px solid var(--line);background:#fff}} figcaption{{color:var(--muted);font-size:12.5px}}
.tiles{{display:flex;flex-wrap:wrap;gap:14px}} .tile{{border:1px solid var(--line);background:#fff;padding:10px 16px;min-width:290px}}
.tile h3{{margin:2px 0 6px}} dl{{display:grid;grid-template-columns:auto auto;gap:2px 16px;margin:0;font-size:13.5px}}
dt{{color:var(--muted)}} dd{{margin:0;text-align:right;font-variant-numeric:tabular-nums}}
.concl{{border-left:3px solid var(--acc);padding:4px 12px;background:#fff}}
footer{{max-width:1280px;margin:auto;padding:0 28px 30px;color:var(--muted);font-size:12.5px}}
.js section{{display:none}} .js section.on{{display:block}}
</style></head>
<body>
<header><h1>QVDF and N-curve checks on PeMS I-405 (Test A: counted flow, Test B: flow from speed)</h1>
<p>Generated by <code>src/make_dashboard.py</code> from the tables in <code>results/tables</code>. Data: TrafficFlowBench public data package, derived from Caltrans PeMS (not included).</p></header>
<nav><div>{nav}</div></nav>
<main>{body}</main>
<footer>Method: Zhou, X. S., et al. (2022). A meso-to-macro cross-resolution performance approach for connecting polynomial arrival
queue model to volume-delay function with inflow demand-to-capacity ratio. <i>Multimodal Transportation</i>, 1(2), 100017.
<a href="https://doi.org/10.1016/j.multra.2022.100017">doi:10.1016/j.multra.2022.100017</a>. Code: MIT License.</footer>
<script>
(function(){{var d=document.documentElement;d.className+=" js";
function show(k){{var ok=false;document.querySelectorAll("section").forEach(function(s){{var on=s.id===k;s.classList.toggle("on",on);ok=ok||on}});
if(!ok){{k="overview";document.getElementById(k).classList.add("on")}}
document.querySelectorAll("nav a").forEach(function(a){{a.classList.toggle("on",a.dataset.tab===k)}})}}
window.addEventListener("hashchange",function(){{show(location.hash.slice(1))}});show(location.hash.slice(1)||"overview");}})();
</script>
</body></html>
"""
(DOCS / "index.html").write_text(page, encoding="utf-8")
print("wrote", DOCS / "index.html", f"({len(page) / 1024:.0f} KB) and", len(FIGS), "figures in", ASSETS)
