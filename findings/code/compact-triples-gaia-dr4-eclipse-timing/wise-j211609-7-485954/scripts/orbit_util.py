"""Shared helpers: file reading, Gaia DR4 outer orbit, light-time curve, weighted fits.

Gaia DR4 Orbital row of 2165810380836234624 is read from data/gaia_dr4_nss_two_body_orbit.csv:
P 214.2445386 d, e 0.30955045, omega 54.39976 deg, t_periastron -4.85909 d from J2017.5
(BTJD 936.875), a0 0.44868 mas, parallax 4.11769 mas, i 88.0779 deg.
Light time for s = 1 (Irwin 1952 without its constant term, which the series offsets absorb):
tau = a0 / plx * sin i * (1 - e^2) sin(nu + omega) / (1 + e cos nu) / c.
"""

import csv
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent.parent / "data"


def read_csv(name):
    """Read data/<name> into {column: numpy array}. Numbers become float, the rest stay text."""
    with open(DATA / name, newline="") as f:
        rows = list(csv.DictReader(f))
    out = {}
    for k in rows[0]:
        col = [r[k] for r in rows]
        try:
            out[k] = np.array([float(x) for x in col])
        except ValueError:
            out[k] = np.array(col)
    return out


def gaia_row(solution_type):
    """One row of the Gaia DR4 nss_two_body_orbit extract as {column: text}."""
    with open(DATA / "gaia_dr4_nss_two_body_orbit.csv", newline="") as f:
        for r in csv.DictReader(f):
            if r["solution_type"] == solution_type:
                return r
    raise KeyError(solution_type)


_ORB = {k: float(v) for k, v in gaia_row("Orbital").items()
        if k in ("period", "eccentricity", "arg_periastron", "t_periastron", "semi_major_axis",
                 "parallax", "inclination", "period_error", "eccentricity_error",
                 "t_periastron_error", "arg_periastron_error", "semi_major_axis_error")}
P_OUT = _ORB["period"]
E_OUT = _ORB["eccentricity"]
OMEGA = np.radians(_ORB["arg_periastron"])
TP = 936.875 + _ORB["t_periastron"]  # BTJD; J2017.5 = JD 2457936.875
A0_MAS, PLX, INC = _ORB["semi_major_axis"], _ORB["parallax"], np.radians(_ORB["inclination"])
P_ERR, E_ERR, TP_ERR = _ORB["period_error"], _ORB["eccentricity_error"], _ORB["t_periastron_error"]
OM_ERR = np.radians(_ORB["arg_periastron_error"])
A0_ERR = _ORB["semi_major_axis_error"]
AU_S = 499.00478384  # light time of 1 au, seconds
ASINI_AU = A0_MAS / PLX * np.sin(INC)
# Inner eclipsing pair: period and primary minimum (BTJD) of the project's search, from TESS.
P_ECL = 0.4211999159115854
T0_ECL = 1711.4068378541162


def kepler(m, e):
    ee = m + e * np.sin(m)
    for _ in range(60):
        ee = ee - (ee - e * np.sin(ee) - m) / (1 - e * np.cos(ee))
    return ee


def tau_s(t, tp=TP, p=P_OUT, e=E_OUT, om=OMEGA, asini=ASINI_AU):
    """Light time in seconds at BTJD t for s = 1."""
    m = 2 * np.pi * (((np.asarray(t, float) - tp) / p) % 1.0)
    ee = kepler(m, e)
    nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(ee / 2), np.sqrt(1 - e) * np.cos(ee / 2))
    return asini * AU_S * (1 - e * e) * np.sin(nu + om) / (1 + e * np.cos(nu))


def wls(a, y, w):
    c, *_ = np.linalg.lstsq(a * w[:, None], y * w, rcond=None)
    r = (y - a @ c) * w
    return c, float(r @ r)


def ltte(t, d, e, series, cycle, tp=TP, p=P_OUT, extra=None):
    """Line (offset per series + slope in cycle) against line + s tau. Returns dict."""
    ser = np.asarray(series)
    cols = [(ser == s).astype(float) for s in np.unique(ser)]
    x = (cycle - cycle.mean()) / max(np.ptp(cycle), 1.0)
    cols.append(x)
    if extra is not None:
        cols += list(extra)
    base = np.column_stack(cols)
    tt = tau_s(t, tp=tp, p=p)
    w = 1 / e
    _, cb = wls(base, d, w)
    c, cl = wls(np.column_stack([base, tt]), d, w)
    a = np.column_stack([base, tt]) * w[:, None]
    cov = np.linalg.inv(a.T @ a)
    return dict(s=float(c[-1]), s_err=float(np.sqrt(cov[-1, -1])), chi_line=cb, chi_ltte=cl,
                fall=cb - cl, n=len(d), npar=base.shape[1] + 1)


def scale_errors(t, d, e, series, cycle):
    """Per-series scale f = sqrt(max(1, chi2 / (n - 1))) from the light-time fit, iterated."""
    ser = np.asarray(series)
    f = np.ones(len(d))
    for _ in range(6):
        cols = [(ser == s).astype(float) for s in np.unique(ser)]
        x = (cycle - cycle.mean()) / max(np.ptp(cycle), 1.0)
        a = np.column_stack([*cols, x, tau_s(t)])
        w = 1 / (e * f)
        c, _ = wls(a, d, w)
        r = (d - a @ c) / e
        nf = np.ones(len(d))
        for s in np.unique(ser):
            m = ser == s
            nf[m] = np.sqrt(max(1.0, float(np.sum(r[m] ** 2)) / max(m.sum() - 1, 1)))
        f = nf
    return f


def basis(ph, k):
    cols = [np.ones_like(ph)]
    for j in range(1, k + 1):
        cols += [np.cos(2 * np.pi * j * ph), np.sin(2 * np.pi * j * ph)]
    return np.column_stack(cols)


def load_chunks(name, series, kind="both"):
    """Chunk eclipse times of one series: dict of arrays t_mid, d, e, cycle, chunk, series.

    d is the eclipse-time residual in seconds (observed minus the linear ephemeris), e its error."""
    c = read_csv(name)
    k = c["kind"] == kind
    out = {key: c[key][k] for key in ("chunk", "t_mid", "d", "e", "cycle")}
    out["series"] = np.array([series] * int(k.sum()))
    return out


def stack(*parts):
    return {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}


def arrays(x):
    return x["t_mid"], x["d"], x["e"], x["series"], x["cycle"]


def subset(x, k):
    return {key: v[k] for key, v in x.items()}
