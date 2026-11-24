"""S3 fundamental diagram used to recover flow from speed (QVDF method rules M1; same form as the paper's flow-from-speed step).
  v = v_f / [1 + (k/k_c)^m]^(2/m);  v_c = r v_f;  k_c = C / v_c;  m = 2 ln2 / ln(1/r)   (so that v(k_c) = v_c and q(k_c) = C)
Inverse: k = k_c [(v_f/v)^(m/2) - 1]^(1/m);  q = k v  (flow per lane, veh/h/lane). Speed clipped to [1, 0.99 v_f] (M1.3)."""
import numpy as np


def m_from_r(r):
    return 2 * np.log(2) / np.log(1 / r)


def basis(v, v_f, r):
    """q / C as a function of speed (flow per lane divided by C); the curve is linear in C."""
    m = m_from_r(r)
    vc = np.clip(np.asarray(v, float), 1.0, 0.99 * v_f)
    return vc / (r * v_f) * np.maximum((v_f / vc) ** (m / 2) - 1, 0) ** (1 / m)


def flow(v, v_f, C, r):
    """flow per lane (veh/h/lane) recovered from speed v (km/h)."""
    return C * basis(v, v_f, r)


def fit(v, q, vf_grid, r_grid):
    """least squares of observed flow per lane on the S3 flow at the observed speed; v_f and r on a grid, C closed form."""
    v, q = np.asarray(v, float), np.asarray(q, float)
    best = (np.inf, None)
    for vf in vf_grid:
        Bm = np.array([basis(v, vf, r) for r in r_grid])           # (n_r, n_points)
        C = (Bm @ q) / (Bm * Bm).sum(1)
        sse = ((q[None, :] - C[:, None] * Bm) ** 2).sum(1)
        k = int(sse.argmin())
        if sse[k] < best[0]:
            best = (sse[k], dict(v_f=float(vf), C=float(C[k]), r=float(r_grid[k])))
    return best[1]
