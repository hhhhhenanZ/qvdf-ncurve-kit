# N-curve check protocol

Rules followed in the PeMS I-405 checks of this repository. The method is that of the 2022 QVDF paper (Multimodal Transportation 1(2): 100017). Steps: raw data -> congestion episode -> N-curves -> (D, C, mu, P) -> (D/C, mu/C) -> QVDF parameters (f_d, n, f_p, s) -> QVDF vs observed.

## 1. Steps

| Step | Content |
|---|---|
| Step 1 (`f2_1`) | Episodes, N-curves, D, mu, V, QDF, PLF1 per station-day; QVDF parameters and errors (calibration and test days) |
| Step 2 (`f2_2`) | Clock-time check of the PeMS timestamps |
| Step 2b (`f2_2b`) | PLF1 by period (07-21, 14-20, 16-18) |
| Steps 3-6 (`f2_3` ... `f2_6`) | Observed flow (Test A) vs flow recovered from speed with an S3 curve (Test B); errors and their propagation to D, V, QDF, PLF1, D/C and the QVDF parameters |

## 2. Checks on every step

**Numbers and figures**
- Every table and figure comes from real data or a script output and can be rerun.
- The reference code (`src/ncurve_qvdf_core.py`) is used as is; a rerun reproduces the stored outputs.
- Physical checks: t0 < t2 < t3; P = t3 − t0; D = G(t3) − G(t0); μ = D / P; A ≥ G; Q(t0), Q(t3) close to 0 (closure = max(Q(t0), Q(t3)) / Q_max ≤ 0.05); speeds and flows in a plausible range.
- The observation window covers the whole episode (t0 to t3 not cut by the window).

**Definitions**
- G = cumulative departures (counted); Q = μ × W, W = delay below the cut-off speed v_co; A = G + Q.
- D is reported both for the whole episode and inside the period; each number states which. QDF = D / V, PLF = V / (H × D), H = period length.
- PLF1 = (V/H)/V_ph is the peak-load factor used here; PLF = V/(H x D) is the earlier quantity (unit 1/h, so it scales with the period length); it is superseded by PLF1 and reported for comparison only.
- n, s, β: n = s = β = 1 and n = 1.1 (s = 1, β = 1.1) are reported side by side, each with its own f_d, f_p. A freely fitted n is a diagnostic only (both fit directions reported).
- Time window: 07:00–21:00 (as the 2022 QVDF paper); the window must cover the whole congestion episode.
- For speed-only data, flows recovered from speed are labelled "recovered", not "observed".

**Red flags** (marked with a reason, not removed): P outside 0.5–8 h, closure > 0.05, f_d < 0.5 (as the reliability rule M4.2 in [`QVDF_METHOD_RULES.md`](QVDF_METHOD_RULES.md)), μ > C.
