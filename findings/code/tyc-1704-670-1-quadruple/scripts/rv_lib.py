"""Orbit functions for the velocity test, copied unchanged from the project's
tools/tess/pilot/lead1/rv_tests.py (lines 31 to 103): true_anomaly, kepler, grid_one, polish,
errors, conj_time. That file's loader and main() are not copied; rv_alias.py reads the CSV.
"""
import numpy as np
from scipy.optimize import least_squares

def true_anomaly(M, e):
    E = M + e * np.sin(M)
    for _ in range(80):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))


def kepler(t, P, T0, e, w, K, g):
    nu = true_anomaly(2 * np.pi * (((t - T0) / P) % 1), e)
    return g + K * (np.cos(nu + w) + e * np.cos(w))


def grid_one(t, v, s, periods, base=None, es=np.arange(0, 0.91, 0.1), nph=24):
    """Smallest chi-square of one orbit at each period; base = residual model columns to add."""
    out = np.full(periods.size, np.inf)
    arg = np.zeros((periods.size, 2))
    ws = 1 / s
    for e in es:
        for k in range(nph if e > 0 else 1):
            M = 2 * np.pi * (((t[None, :] / periods[:, None]) - k / nph) % 1)
            nu = true_anomaly(M, e)
            cols = [np.cos(nu) + e, -np.sin(nu), np.ones_like(nu)]
            if base is not None:
                cols += [np.broadcast_to(b, nu.shape) for b in base]
            X = np.stack(cols, axis=2) * ws[None, :, None]
            y = (v * ws)[None, :, None]
            XtX = np.einsum("pni,pnj->pij", X, X)
            Xty = np.einsum("pni,pnj->pij", X, np.broadcast_to(y, (periods.size, t.size, 1)))
            try:
                beta = np.linalg.solve(XtX + 1e-12 * np.eye(XtX.shape[1]), Xty)
            except np.linalg.LinAlgError:
                continue
            r = np.einsum("pni,pij->pn", X, beta) - (v * ws)[None, :]
            c = (r**2).sum(axis=1)
            better = c < out
            out[better] = c[better]
            arg[better] = (e, k / nph)
    return out, arg


def polish(t, v, s, P0, e0, ph0, free_period=0.02):
    best = None
    for de in (0.0, 0.05, -0.05):
        e_ = float(np.clip(e0 + de, 0, 0.9))
        for w0 in (0.0, 1.5, 3.0, 4.5):
            x0 = [P0, ph0 * P0, e_, w0, (v.max() - v.min()) / 2, np.median(v)]
            try:
                r = least_squares(lambda x: (kepler(t, *x) - v) / s, x0,
                                  bounds=([P0 * (1 - free_period), -np.inf, 0, -10, 0, -200],
                                          [P0 * (1 + free_period), np.inf, 0.95, 10, 200, 200]))
            except Exception:
                continue
            c = float((r.fun**2).sum())
            if best is None or c < best[0]:
                best = (c, r.x, r.jac)
    return best


def errors(jac, n_par):
    try:
        cov = np.linalg.inv(jac.T @ jac)
        return np.sqrt(np.diag(cov))
    except np.linalg.LinAlgError:
        return np.full(n_par, np.nan)


def conj_time(P, T0, e, w, near):
    """Time nearest to `near` when the companion is in front of the star (nu = pi/2 - w)."""
    nu = np.pi / 2 - w
    E = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(nu / 2), np.sqrt(1 + e) * np.cos(nu / 2))
    tc = T0 + P * (E - e * np.sin(E)) / (2 * np.pi)
    return tc + P * np.round((near - tc) / P)

