"""Settings and paths shared by all steps. Read from config.yaml (repository root) or --config <file>;
--data <folder> overrides data_root. No path is written in the step scripts."""
import argparse
import sys
from pathlib import Path
from types import SimpleNamespace

import yaml

REPO = Path(__file__).resolve().parents[1]
DT = 0.25                                    # 15-min bins (h)
PALETTE = ["#2a78d6", "#eb6834", "#2e9e6a", "#8a4fbf"]


def label(corridor):
    """'D7_I405_N' -> 'I-405 N' (display name of a corridor)."""
    p = corridor.split("_")
    if len(p) >= 3 and p[1][:1].isalpha():
        return f"{p[1][0]}-{p[1][1:]} {' '.join(p[2:])}"
    return corridor


def load(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config", default=str(REPO / "config.yaml"), help="settings file (default: config.yaml)")
    ap.add_argument("--data", default=None, help="data root; overrides data_root of the settings file")
    a, _ = ap.parse_known_args(sys.argv[1:] if argv is None else argv)
    cfg_path = Path(a.config).resolve()
    if not cfg_path.exists():
        sys.exit(f"settings file not found: {cfg_path}")
    c = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
    base = cfg_path.parent

    def path(x):
        p = Path(x).expanduser()
        return p if p.is_absolute() else (base / p).resolve()

    data = Path(a.data).expanduser().resolve() if a.data else path(c["data_root"])
    res = path(c.get("results_dir", "results"))
    k = SimpleNamespace(
        config=cfg_path, data=data, results=res,
        tables=res / "tables", figures=res / "figures", work=res / "work", logs=res / "logs",
        district=str(c.get("district", "D7")), corridors=list(c["corridors"]),
        t_start=int(c["period"]["start_h"]), t_end=int(c["period"]["end_h"]),
        v_co_ratio=float(c["v_co_ratio"]), pm_search_start=float(c["pm_search_start_h"]),
        p_min=float(c["episode_P_range_h"][0]), p_max=float(c["episode_P_range_h"][1]),
        obs_day=float(c["day_observed_share_min"]), obs_station=float(c["station_observed_share_min"]),
        plf1_periods=[(f"{a_:02d}-{b_:02d}", int(a_), int(b_)) for a_, b_ in c.get("plf1_periods", [[7, 21]])],
        dt=DT)
    k.H = float(k.t_end - k.t_start)
    k.nb = int(round(k.H / DT))              # 15-min bins per day in the period
    for d in (k.tables, k.figures, k.work, k.logs):
        d.mkdir(parents=True, exist_ok=True)
    return k


def need(*files):
    """stop with a clear message when an input of an earlier step is missing."""
    for f in files:
        if not Path(f).exists():
            sys.exit(f"missing input: {f} (run the earlier steps first: python -B run_all.py)")
