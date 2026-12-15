"""Shared code of the V572 Lyr kit: constants, the Gaia DR4 outer orbit, the TESS eclipse times,
the light-time models and the shape-free fit of the eclipse times. Paths are relative to this file.
"""

import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

DATA = Path(__file__).resolve().parent.parent / "data"
AU_S = 499.004784  # light time of 1 au in seconds
T_REF = 936.875  # J2017.5 in BTJD (BJD - 2457000)

# ---- Gaia DR4 rows (nss_two_body_orbit) ------------------------------------------------------
_nss = pd.read_csv(DATA / "gaia_dr4_nss_two_body_orbit.csv", dtype={"source_id": str})
_orb = _nss[_nss.solution_type == "Orbital"].iloc[0]
_sb2 = _nss[_nss.solution_type == "EclipsingSpectroSB2"].iloc[0]
DR4 = dict(
    P=float(_orb.period), P_err=float(_orb.period_error),
    e=float(_orb.eccentricity), e_err=float(_orb.eccentricity_error),
    tp=T_REF + float(_orb.t_periastron), tp_err=float(_orb.t_periastron_error),
    om=float(_orb.arg_periastron), om_err=float(_orb.arg_periastron_error),
    a0=float(_orb.semi_major_axis), plx=float(_orb.parallax), inc=float(_orb.inclination),
)
# a sin i / c of the light centre's orbit, in seconds: the light time of a dark third body (s = 1)
ASINI_S = DR4["a0"] / DR4["plx"] * math.sin(math.radians(DR4["inc"])) * AU_S


def kep(t, P, e, tp):
    """Kepler's equation: X = cos E - e, Y = sqrt(1 - e^2) sin E, true anomaly, mean anomaly."""
    m = 2 * np.pi * (((np.asarray(t) - tp) / P) % 1.0)
    E = m + e * np.sin(m)
    for _ in range(50):
        E = E - (E - e * np.sin(E) - m) / (1 - e * np.cos(E))
    X, Y = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E)
    return X, Y


def tau_s(t, P, e, tp, om_deg, amp_s=ASINI_S):
    """Light-time delay in seconds: amp (X sin w + Y cos w)."""
    X, Y = kep(t, P, e, tp)
    w = math.radians(om_deg)
    return amp_s * (X * math.sin(w) + Y * math.cos(w))


def tau_dr4(t):
    """Light time of the Gaia DR4 orbit for s = 1."""
    return tau_s(t, DR4["P"], DR4["e"], DR4["tp"], DR4["om"])


# ---- TESS eclipse times ---------------------------------------------------------------------
def load_minima():
    """One row per eclipse: sector, kind (P, S), cycle, t_pred (linear ephemeris), t_min, err (d)."""
    d = pd.read_csv(DATA / "tess_minima.csv")
    return d[d.keep].reset_index(drop=True)


def ephemeris(d):
    """Period and epoch (BTJD) of the linear ephemeris that gives t_pred = T0 + P cycle."""
    P, T0 = np.polyfit(d.cycle.values, d.t_pred.values, 1)
    return P, T0


def line_design(d):
    """Columns of the common model: offset, slope in the cycle number, offset of the secondaries."""
    return np.column_stack([np.ones(len(d)), d.cycle.values, (d.kind.values == "S").astype(float)])


def lin_fit(d, extra_cols, sig):
    """Weighted linear fit of t_min - t_pred (s) on [1, E, secondary, extra...]."""
    y = (d.t_min.values - d.t_pred.values) * 86400
    X = np.column_stack([line_design(d)] + list(extra_cols))
    A, b = X / sig[:, None], y / sig
    c, *_ = np.linalg.lstsq(A, b, rcond=None)
    r = b - A @ c
    cov = np.linalg.inv(A.T @ A)
    return float(r @ r), c, cov, y - X @ c


# ---- shape-free fit of the eclipse times ----------------------------------------------------
def timing_free(d, sig, mask=None, start=None):
    """Keplerian light time with P, e, w, tp and amplitude free (plus offset, slope, secondary offset)."""
    m = np.ones(len(d), bool) if mask is None else mask
    t = d.t_min.values
    y = (d.t_min.values - d.t_pred.values) * 86400
    XL = line_design(d)

    def lin_resid(X, yy, s):
        c, *_ = np.linalg.lstsq(X / s[:, None], yy / s, rcond=None)
        return (yy - X @ c) / s

    def r(p):
        P, ec, es, tp, amp = p
        e = math.hypot(ec, es)
        if e >= 0.95:
            return np.full(m.sum(), 1e3)
        tau = tau_s(t[m], P, e, tp, math.degrees(math.atan2(es, ec)), amp)
        return lin_resid(XL[m], y[m] - tau, sig[m])

    starts = [start] if start is not None else [
        [P0, e0 * math.cos(o), e0 * math.sin(o), tp0, 55.0]
        for P0 in (240, 245, 250) for e0 in (0.2, 0.4) for o in np.radians([0, 90, 180, 270])
        for tp0 in (920.0, 1000.0, 1080.0)]
    best = None
    for st in starts:
        rr = least_squares(r, st, bounds=([150, -0.95, -0.95, 0, 0], [400, 0.95, 0.95, 2000, 500]))
        if best is None or rr.cost < best.cost:
            best = rr
    P, ec, es, tp, amp = best.x
    return dict(P=P, e=math.hypot(ec, es), om=math.degrees(math.atan2(es, ec)) % 360,
                tp=tp, amp=amp, chi2=2 * best.cost, x=best.x, res=best.fun)


def sector_error_factors(d):
    """Error factor per sector (at least 1) so that the sector's residuals about the shape-free fit
    have chi2/dof 1. The factor cancels in the fit, so the formal errors are used for the first pass."""
    sig0 = d.err.values * 86400
    f0 = timing_free(d, sig0)
    fac = np.ones(len(d))
    facs = {}
    for sc in np.unique(d.sector.values):
        m = d.sector.values == sc
        k = max(1.0, math.sqrt(np.sum(f0["res"][m] ** 2) / max(m.sum() - 2, 1)))
        fac[m], facs[int(sc)] = k, k
    return sig0 * fac, facs
