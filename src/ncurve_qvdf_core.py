"""Reference N-curve and QVDF-fit code used by the PeMS scripts (method of the 2022 QVDF paper,
Multimodal Transportation 1(2): 100017). No data are included.

episode(), hourly_style() and build() are the reference N-curve code, used as is;
power_fit() is the weighted bounded power-law fit of the QVDF method rules (docs/method/QVDF_METHOD_RULES.md, M3).
  G(t) = cumulative counted departures at the station; Q(t) = mu W(t), W = max(L/v - L/v_co, 0); A = G + Q.
  episode(): block of 15-min bins with speed < v_co around the lowest speed, gaps up to 0.5 h bridged.
  build(): t0, t2, t3, P = t3 - t0, D = G(t3) - G(t0), mu = D/P, Q_max and checks (complete, closure, ...).
FD_PM, FD_AM, N2 are only used for the check value mu2_over_C when build() is called without fdn.
"""
import numpy as np

FIT_SD = 2.0          # R1 day filter of the QVDF fit: days with P <= mean P + 2 SD

FD_PM, FD_AM, N2 = 0.99, 1.07, 1.1          # first-order QVDF (Type 2) f_d by period, PeMS v8; n = 1.1

def episode(t, v, vco, close_h=0.5):
    """block of speed < vco around the minimum speed; gaps up to close_h are bridged"""
    k = int(np.nanargmin(v))
    if not v[k] < vco:
        return None
    slow = v < vco
    dt = t[1] - t[0]; gap = int(round(close_h / dt))
    i = k
    while True:
        j = i - 1
        while j >= 0 and not slow[j] and i - j <= gap: j -= 1
        if j >= 0 and slow[j] and i - j <= gap + 1: i = j
        else: break
    e = k
    while True:
        j = e + 1
        while j < len(v) and not slow[j] and j - e <= gap: j += 1
        if j < len(v) and slow[j] and j - e <= gap + 1: e = j
        else: break
    return i, e

def hourly_style(t, q, v, vco):
    """the same sample as hourly network data see it: hourly mean speed and flow, clock 13-23 only"""
    h = np.floor(t + 1e-9).astype(int)
    hrs = [x for x in sorted(set(h)) if 13 <= x < 23 and (h == x).sum() == (h == h[0]).sum()]
    if not hrs:
        return None, None, None
    vh = np.array([v[h == x].mean() for x in hrs]); qh = np.array([q[h == x].mean() for x in hrs])
    th = np.array(hrs, float)
    if len(th) < 2:
        return None, None, None
    ep = episode(th, vh, vco)
    if ep is None:
        return 0.0, 0.0, False
    i0, i3 = ep
    P = float(i3 - i0 + 1); D = float(qh[i0:i3 + 1].sum())
    cens = bool(i0 == 0 or i3 == len(th) - 1)
    return P, D, cens

def build(t, q, v, W, C, vco, vf, window, label, meta, fdn=None):
    dt = t[1] - t[0]
    ep = episode(t, v, vco)
    if ep is None:
        return None
    i0, i3 = ep
    t0, t3 = t[i0], t[i3] + dt
    P = t3 - t0
    G = np.concatenate([[0], np.cumsum(q * dt)])          # at bin edges
    te = np.concatenate([t, [t[-1] + dt]])
    D = G[i3 + 1] - G[i0]
    mu = D / P
    Q = mu * np.concatenate([W, [W[-1]]])
    A = G + Q
    i2 = int(np.nanargmin(v)); t2 = t[i2] + dt / 2
    iq = int(np.argmax(Q)); tq = te[iq]
    fd, nn = fdn if fdn else ((FD_PM if t2 >= 12 else FD_AM), N2)
    mu2 = min(C, (C / fd) * (D / C) ** (1 - nn))
    cs = hourly_style(t, q, v, vco)
    qmax = Q.max()
    # kernel: 2 h centred on t2, served volume
    a, b = t2 - 1, t2 + 1
    Va = np.interp(b, te, G) - np.interp(a, te, G)
    checks = {
        'complete': bool(t0 > window[0] + dt and t3 < window[1] - dt),
        'P_range': bool(0.5 <= P <= 8),
        'closure': float(max(Q[i0], Q[i3 + 1]) / qmax) if qmax > 0 else 0.0,
        'mu_over_C': float(mu / C),
        'mu2_over_C': float(mu2 / C),
        't2_gap_h': float(abs(tq - t2)),
        'V_over_D': float(Va / D),
        'fd_used': float(fd), 'n_used': float(nn),
        'chi_P': cs[0], 'chi_D_ratio': (cs[1] / D if cs[1] else None), 'chi_censored': cs[2],
    }
    ref = mu * (te - t0) + G[i0]
    w = (te >= t0 - 0.75) & (te <= t3 + 0.75)
    return dict(label=label, **meta, C=float(C), vco=float(vco), vf=float(vf), t0=float(t0), t2=float(t2), t3=float(t3),
                P=float(P), D=float(D), mu=float(mu), qmax=float(qmax), Vk=float(Va), checks=checks,
                s=dict(t=te[w].round(4).tolist(), Gd=(G - ref)[w].round(1).tolist(), Ad=(A - ref)[w].round(1).tolist(),
                       Q=Q[w].round(1).tolist(),
                       ts=t.round(4).tolist(), v=np.round(v, 2).tolist(), q=np.round(q, 0).tolist()))


def power_fit(x, y, w, b_lb=0.0, a_ub=10.0, b_ub=10.0):
    """Weighted bounded fit y = a x^b, a in [0, a_ub], b in [b_lb, b_ub]; minimises sum w (y - a x^b)^2, the same objective
    as a bounded weighted least-squares curve fit. Exact profile: for fixed b, a is closed form (clipped);
    b by a 0.001 grid, then golden-section refinement. No scipy needed."""
    x, y, w = (np.asarray(v, float) for v in (x, y, w))
    def prof(b):
        xb = x ** b; a = float(np.clip((w * xb * y).sum() / (w * xb * xb).sum(), 0, a_ub))
        return float((w * (y - a * xb) ** 2).sum()), a
    grid = np.arange(b_lb, b_ub + 1e-12, 0.001); sse = np.array([prof(b)[0] for b in grid]); k = int(sse.argmin())
    lo, hi = grid[max(k - 1, 0)], grid[min(k + 1, len(grid) - 1)]
    g = (np.sqrt(5) - 1) / 2
    for _ in range(60):
        c, d = hi - g * (hi - lo), lo + g * (hi - lo)
        if prof(c)[0] < prof(d)[0]: hi = d
        else: lo = c
    b = (lo + hi) / 2
    if prof(grid[k])[0] < prof(b)[0]: b = grid[k]
    return prof(b)[1], float(b)
