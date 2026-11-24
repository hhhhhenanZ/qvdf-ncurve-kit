"""Run the whole kit in order and write every result to results/ (tables, figures; work/ and logs/ are not tracked).

  python -B run_all.py                       # all steps, data root from config.yaml
  python -B run_all.py --data /path/to/data
  python -B run_all.py --steps 1 2b 3 4 5 6  # skip the raw-data steps 0 and 2 (needs results/work/f2_0_i405_15min.parquet)
  python -B run_all.py --steps dashboard     # rebuild docs/index.html from results/ only

Steps: 0 raw 5-min -> 15-min table | 1 episodes, N-curves, QVDF (all stations) | 2 clock-time check (raw data)
       2b PLF1 by period | 3 S3 fit | 4 Tests A and B, QVDF fits | 5 B vs A errors | 6 N-curve figure | dashboard
The console output of each step is saved in results/logs/<step>.log."""
import argparse
import os
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO / "src"))
import kit_config  # noqa: E402

STEPS = {"0": "f2_0_build_15min.py", "1": "f2_1_run_qvdf.py", "2": "f2_2_check_time_format.py", "2b": "f2_2b_plf1_periods.py",
         "3": "f2_3_s3_fit.py", "4": "f2_4_speed_to_flow_run.py", "5": "f2_5_compare.py", "6": "f2_6_ncurve_fig.py",
         "dashboard": "make_dashboard.py"}

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--config", default=str(REPO / "config.yaml"))
ap.add_argument("--data", default=None, help="data root (overrides data_root of the config)")
ap.add_argument("--steps", nargs="+", default=list(STEPS), choices=list(STEPS))
a = ap.parse_args()
extra = ["--config", str(Path(a.config).resolve())] + (["--data", a.data] if a.data else [])
K = kit_config.load(extra)
print(f"config  {K.config}\ndata    {K.data}\nresults {K.results}")
env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", MPLBACKEND="Agg")
for s in [x for x in STEPS if x in a.steps]:
    t = time.time()
    p = subprocess.run([sys.executable, "-B", str(REPO / "src" / STEPS[s])] + extra, cwd=REPO, env=env,
                       capture_output=True, text=True)
    (K.logs / f"{Path(STEPS[s]).stem}.log").write_text(p.stdout + p.stderr, encoding="utf-8")
    print(f"step {s:<9} {STEPS[s]:<28} {'ok' if p.returncode == 0 else 'FAILED'}  {time.time() - t:6.1f} s")
    if p.returncode:
        print(p.stdout[-2000:], p.stderr[-4000:], sep="\n")
        sys.exit(p.returncode)
