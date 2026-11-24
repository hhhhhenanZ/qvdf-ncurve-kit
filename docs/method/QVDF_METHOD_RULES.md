# QVDF method rules

This file states the general rules of the QVDF method used in this repository: the QVDF fits on PeMS D7 I-405 (`power_fit` in `src/ncurve_qvdf_core.py`: "T3" of step 1, and the n = s = 1 and free fits of step 4). The settings of the data set (cut-off speed, capacity, window) are in [`config.yaml`](../../config.yaml) and the README.

Reference: Zhou, X. S., et al. (2022), Multimodal Transportation 1(2), 100017, https://doi.org/10.1016/j.multra.2022.100017 ("the 2022 QVDF paper").

## Fit settings

| Name | Value |
|---|---|
| R1 day filter | fit days: congested days with P ≤ mean + 2 SD |
| R2 weights | one point per P value, weighted by its number of days |
| R3 | f_d ≥ 0.5 |
| Fit bounds | n ∈ [1, 10], s ∈ [1, 10]; f_d, f_p ∈ [0, 10]; reliability: M4 |
| Minimum data | 20 congested days and 4 points |

## M1. S3 curve and flow from speed (used for Test B)

| ID | Rule |
|---|---|
| M1.1 | v = v_f / [1 + (k/k_c)^m]^(2/m) |
| M1.2 | v_c = r v_f; k_c = C / v_c; m = 2 ln2 / ln(1/r), so that the curve passes through (k_c, v_c) with q = C at its maximum |
| M1.3 | Flow per lane read from speed on the curve; speed clipped to [1, 0.99 v_f]; volume = flow × lanes |
| M1.4 | C alone does not change the QVDF coefficients (D/C is unchanged); the ratio r = v_c / v_f does |

## M2. Congestion episode (per site and day)

| ID | Rule |
|---|---|
| M2.1 | Congested day: lowest speed below the cut-off speed v_co |
| M2.2 | t2 = time of the lowest speed; t0–t3 = run of steps below v_co containing t2; P = t3 − t0 |
| M2.3 | D = sum of flow per lane from t0 to t3; D/C = D / C |

## M3. QVDF fit

| ID | Rule | Source |
|---|---|---|
| M3.1 | P = f_d (D/C)^n; v_co / v(t2) − 1 = f_p P^s; α = 8/15 f_p f_d^s; β = n s | the 2022 QVDF paper |
| M3.2 | Fit days: congested days with P ≤ mean + 2 SD | method rule |
| M3.3 | One point per P value (mean D/C, mean speed drop), weighted by its number of days | the 2022 QVDF paper code; method rule |
| M3.4 | Fit bounds: n ∈ [1, 10] and s ∈ [1, 10] in both curve fits; f_d, f_p ∈ [0, 10] | lower bounds n ≥ 1, s ≥ 1: the 2022 QVDF paper (text under Eq. 25a, 27b); upper bound 10 and the bounds of f_d, f_p: this kit |

**M3.5 Meaning of the two lower bounds.** Both are model assumptions stated in the 2022 QVDF paper; the paper does not derive them.

| | n ≥ 1 | s ≥ 1 |
|---|---|---|
| Law | P = f_d (D/C)^n (congestion duration) | v_co / v(t2) − 1 = f_p P^s (magnitude of speed reduction) |
| Paper | text under Eq. 25a: "n ≥ 1 is the oversaturation-to-duration elasticity" | text under Eq. 27b: "s ≥ 1 is the duration-to-speed reduction elasticity factor" |
| Meaning | the duration grows at least in proportion to D/C (10 % more demand → at least 10 % longer congestion) | the speed drop at the bottom of the queue grows at least in proportion to the duration (a twice as long episode is at least twice as deep) |
| Consequence | discharge rate μ = min[(C/f_d)(D/C)^(1−n), C] (Eq. 26a) does not rise with D/C; n = 1: μ = C/f_d constant; n > 1: μ falls. n < 1 would mean faster service at higher demand | the paper's polynomial queue with a fixed shape γ gives s = 4 (Eq. 29b, 30b); s ≥ 1 is a weaker form. Values in the 2022 QVDF paper: s = 1.14–2.10 |
| Together | β = n s ≥ 1: the delay term α (D/C)^β is convex; 10 % more demand adds at least 10 % to it | |
| At the bound (= 1) | the data's trend is weaker than the assumption; the bound sets the paper's minimum. The fit is reliable (M4.2) | same, except when the data show no trend at all (M4.4) |

## M4. Reliability

| ID | Class | Rule |
|---|---|---|
| M4.1 | Not fitted | < 20 congested days or < 4 points |
| M4.2 | Unreliable | coefficient at 0 or 10 (f_d, f_p at 0; any at 10), n > 2.0, or f_d < 0.5. n = 1 or s = 1 (the lower bound) is accepted |
| M4.3 | Reliable | fitted and passes M4.2 and M4.4 |
| M4.4 | Unreliable (no trend) | the speed-drop law fitted without bounds on the same points gives s < 0.05: the lowest speed does not change with P, so s is not forced to 1 |
