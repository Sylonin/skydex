#!/usr/bin/env python3
"""V572 Lyr: own fits of the Gaia DR4 epoch astrometry (one outer orbit in the along-scan positions).

Input: data/gaia_dr4_epoch_astrometry.csv (one row per CCD, ten per transit) and the DR4 orbit row.
Transit means: the CCDs used by the astrometric solution (used_by_agis_al) with a finite position and
error, at least 3 per transit, weighted mean; error the larger of the formal error and the CCD scatter
over sqrt(n). Times are barycentric: obs_time_tcb + obs_time_bary_corr, ns from J2010.0 (TCB).
Along-scan model (Lindegren et al. 2012; Halbwachs et al. 2023 eq. 10):
  w = sin(psi) (da* + pma* t) + cos(psi) (dd + pmd t) + plx f_al
      + sin(psi) (B X + G Y) + cos(psi) (A X + F Y),
X = cos E - e, Y = sqrt(1 - e^2) sin E. A jitter in quadrature makes the orbit fit chi2/dof 1.

1. Five parameters, jerk, and the orbit at the DR4 P, e, t_periastron (Thiele-Innes free).
2. The orbit with P, e and t_periastron free (nonlinear least squares, errors from the Jacobian) and
   its Campbell elements (formulas of Halbwachs et al. 2023 appendix A); errors of the elements and
   4,000 draws of the orbit (used by elements_compare.py) from the full covariance.
"""

import math

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

import v572lib as L

DAY_NS = 86400e9
J2017_5_DAYS = 2739.375  # J2017.5 in days from J2010.0 (JD 2455197.5)
DR4_TP_REL = L.DR4["tp"] - L.T_REF  # t_periastron in days from J2017.5, as Gaia gives it


def transits():
    c = pd.read_csv(L.DATA / "gaia_dr4_epoch_astrometry.csv")
    rows = []
    for tid, g in c.groupby("transit_id", sort=False):
        pos, err = g.centroid_pos_al.values, g.centroid_pos_error_al.values
        ok = (g.used_by_agis_al.values == True) & np.isfinite(pos) & np.isfinite(err) & (err > 0)  # noqa: E712
        if ok.sum() < 3:
            continue
        w = 1 / err[ok] ** 2
        tt = g.obs_time_tcb.values.astype(float)[ok].mean() + float(g.obs_time_bary_corr.iloc[0])
        psi = np.radians(g.scan_pos_angle.values[ok])
        rows.append(dict(
            tid=int(tid), td=tt / DAY_NS - J2017_5_DAYS,
            psi=math.atan2(np.sin(psi).mean(), np.cos(psi).mean()),
            fal=float(g.parallax_factor_al.iloc[0]),
            w=float(np.sum(w * pos[ok]) / w.sum()),
            e=max(float(1 / np.sqrt(w.sum())), float(np.std(pos[ok], ddof=1) / np.sqrt(ok.sum()))),
            nccd=int(ok.sum()), multipeak=bool(g.multipeak.iloc[0]), blended=bool(g.blended.iloc[0]),
        ))
    return pd.DataFrame(rows).sort_values("td").reset_index(drop=True)


def cols_base(T):
    s, c, ty = np.sin(T.psi.values), np.cos(T.psi.values), T.td.values / 365.25
    return np.column_stack([s, c, T.fal.values, ty * s, ty * c])


def cols_jerk(T):
    s, c, ty = np.sin(T.psi.values), np.cos(T.psi.values), T.td.values / 365.25
    return np.column_stack([cols_base(T), s * ty**2, c * ty**2, s * ty**3, c * ty**3])


def cols_orbit(T, P, e, tp):
    X, Y = L.kep(T.td.values, P, e, tp)
    s, c = np.sin(T.psi.values), np.cos(T.psi.values)
    return np.column_stack([s * X, s * Y, c * X, c * Y])  # coefficients B, G, A, F


def wls(X, y, sig):
    A, b = X / sig[:, None], y / sig
    coef, *_ = np.linalg.lstsq(A, b, rcond=None)
    cov = np.linalg.inv(A.T @ A)
    r = b - A @ coef
    return float(r @ r), coef, cov


def jitter(X, y, e):
    lo, hi = 0.0, 2.0
    if wls(X, y, e)[0] / (len(y) - X.shape[1]) <= 1:
        return 0.0
    for _ in range(60):
        mid = (lo + hi) / 2
        c2 = wls(X, y, np.sqrt(e**2 + mid**2))[0] / (len(y) - X.shape[1])
        lo, hi = (mid, hi) if c2 > 1 else (lo, mid)
    return (lo + hi) / 2


def campbell(A, B, F, G):
    u, v = (A * A + B * B + F * F + G * G) / 2, A * G - B * F
    a0 = math.sqrt(u + math.sqrt(max(u * u - v * v, 0.0)))
    inc = math.degrees(math.acos(max(-1.0, min(1.0, v / a0**2))))
    wp, wm = math.atan2(B - F, A + G), math.atan2(-B - F, A - G)
    om, Om = (wp + wm) / 2, (wp - wm) / 2
    if Om < 0:  # Omega in 0..180 deg: (om, Om) -> (om + pi, Om + pi)
        om, Om = om + math.pi, Om + math.pi
    return a0, inc, math.degrees(om) % 360, math.degrees(Om) % 360


def free_orbit(T=None):
    """Fit with P, e, t_periastron free. Returns (result dict, draws array of P, e, tp, a0, inc, om, Om)."""
    T = transits() if T is None else T
    y, e0 = T.w.values, T.e.values
    rng = np.random.default_rng(4242)
    Xo = np.column_stack([cols_base(T), cols_orbit(T, L.DR4["P"], L.DR4["e"], DR4_TP_REL)])
    sig = np.sqrt(e0**2 + jitter(Xo, y, e0) ** 2)

    def resid(p):
        P, e, tp = p
        X = np.column_stack([cols_base(T), cols_orbit(T, P, e, tp)])
        _, cf, _ = wls(X, y, sig)
        return (y - X @ cf) / sig

    best = None
    for tp0 in DR4_TP_REL + np.linspace(-60, 60, 7):
        for e_0 in (0.1, 0.2, 0.3):
            r = least_squares(resid, [L.DR4["P"], e_0, tp0], bounds=([200, 0, -400], [300, 0.9, 400]))
            if best is None or r.cost < best.cost:
                best = r
    P, e, tp = best.x
    J = best.jac
    cov3 = np.linalg.inv(J.T @ J)
    X = np.column_stack([cols_base(T), cols_orbit(T, P, e, tp)])
    _, cf, cvf = wls(X, y, sig)
    a0f, incf, omf, Omf = campbell(cf[7], cf[5], cf[8], cf[6])
    # errors of the Campbell elements: draws from the full covariance (nonlinear P, e, tp from cov3;
    # linear coefficients from cvf at the best P, e, tp)
    draws = []
    for _ in range(4000):
        p = rng.multivariate_normal(best.x, cov3)
        if not (0 <= p[1] < 0.9):
            continue
        Xd = np.column_stack([cols_base(T), cols_orbit(T, *p)])
        _, cd, cvd = wls(Xd, y, sig)
        cd = rng.multivariate_normal(cd, cvd)
        a_, i_, o_, O_ = campbell(cd[7], cd[5], cd[8], cd[6])
        draws.append((p[0], p[1], p[2], a_, i_, o_, O_))
    D = np.array(draws)
    names = ["P", "e", "tp", "a0", "inc", "om", "Om"]
    sd = {}
    for k, n in enumerate(names):
        v = D[:, k]
        if n in ("om", "Om"):
            ref = {"om": omf, "Om": Omf}[n]
            v = (v - ref + 180) % 360 - 180 + ref
        sd[n] = float(np.std(v))
    free = dict(P=P, e=e, tp=tp, a0=a0f, inc=incf, om=omf, Om=Omf, chi2=float(2 * best.cost), sd=sd)
    return free, D


def main():
    T = transits()
    y, e0 = T.w.values, T.e.values
    print(f"{len(T)} transit means from {int(pd.read_csv(L.DATA / 'gaia_dr4_epoch_astrometry.csv').transit_id.nunique())} "
          f"transits; flagged multi-peak {int(T.multipeak.sum())}, blended {int(T.blended.sum())}")
    Xo = np.column_stack([cols_base(T), cols_orbit(T, L.DR4["P"], L.DR4["e"], DR4_TP_REL)])
    jit = jitter(Xo, y, e0)
    sig = np.sqrt(e0**2 + jit**2)
    c5 = wls(cols_base(T), y, sig)[0]
    cj = wls(cols_jerk(T), y, sig)[0]
    co, coef, _ = wls(Xo, y, sig)
    a0, inc, om, Om = campbell(coef[7], coef[5], coef[8], coef[6])  # A, B, F, G
    print(f"jitter {jit:.4f} mas; chi2 five parameters {c5:.1f}, with jerk {cj:.1f}, "
          f"orbit at the DR4 P, e, tp {co:.1f}; gain of the orbit over the jerk {cj - co:.1f}")
    print(f"orbit at the DR4 P, e, tp: a0 {a0:.4f} mas, i {inc:.2f}, omega {om:.2f}, Omega {Om:.2f} "
          f"(DR4 {L.DR4['a0']:.4f}, {L.DR4['inc']:.2f}, {L.DR4['om']:.2f}, "
          f"{float(L._orb.pos_ascending_node):.2f})")
    free, _ = free_orbit(T)
    sd = free["sd"]
    print("orbit with P, e, tp free: " + ", ".join(
        f"{n} {free[n]:.3f} +- {sd[n]:.3f}" for n in ("P", "e", "tp", "a0", "inc", "om", "Om"))
        + f"; chi2 {free['chi2']:.1f}")


if __name__ == "__main__":
    main()
