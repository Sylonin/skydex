#!/usr/bin/env python3
"""V572 Lyr: are the outer-orbit elements from the eclipse times and from Gaia the same orbit?

Elements compared: P, e cos w, e sin w and the mean longitude lambda = 360 (t - tp) / P + w at
BTJD 2000 (well defined also when e is small). The argument of periastron of the pair from the eclipse
times is compared with the one of the light centre plus 180 deg (the Gaia double-lined velocities,
rv_fit.py, and the timing fit at the DR4 elements both put the pair on that side).
Timing covariance: jackknife over the 9 TESS sectors of the shape-free fit (timing_orbit.py).
Gaia side, two ways:
  - own fit of the epoch astrometry (astrometry.py): its 4,000 draws give the covariance;
  - the DR4 elements with their published errors, uncorrelated (the DR4 correlations are not used).
Distance: chi2 = d^T (C_timing + C_gaia)^-1 d with 4 degrees of freedom, and each element on its own.
"""

import numpy as np
from scipy.stats import chi2 as chi2d

import astrometry as astro
import v572lib as L

T_LAM = 2000.0
NAMES = ["P", "e cos w", "e sin w", "lambda"]


def vec(P, e, om_deg, tp):
    w = np.radians(om_deg)
    lam = (360 * (T_LAM - tp) / P + om_deg) % 360
    return np.array([P, e * np.cos(w), e * np.sin(w), lam])


def wrap(d):
    d = d.copy()
    d[3] = (d[3] + 180) % 360 - 180
    return d


def main():
    d = L.load_minima()
    sig, _ = L.sector_error_factors(d)
    f1 = L.timing_free(d, sig)
    vt = vec(f1["P"], f1["e"], f1["om"], f1["tp"])
    loo = []
    for sc in np.unique(d.sector.values):
        o = L.timing_free(d, sig, d.sector.values != sc, start=f1["x"])
        loo.append(vt + wrap(vec(o["P"], o["e"], o["om"], o["tp"]) - vt))
    Lm = np.array(loo)
    n = len(Lm)
    Ct = (n - 1) / n * (Lm - Lm.mean(0)).T @ (Lm - Lm.mean(0))

    free, Dr = astro.free_orbit()  # draws: P, e, tp (days from J2017.5), a0, inc, om, Om
    va = vec(free["P"], free["e"], free["om"] + 180, free["tp"] + L.T_REF)
    A = np.array([vec(r[0], r[1], r[5] + 180, r[2] + L.T_REF) for r in Dr])
    A = va + np.array([wrap(a - va) for a in A])
    Ca = np.cov(A.T)

    rng = np.random.default_rng(42)
    G = L.DR4
    vd = vec(G["P"], G["e"], G["om"] + 180, G["tp"])
    Dd = []
    for _ in range(20000):
        e = rng.normal(G["e"], G["e_err"])
        if not 0 <= e < 0.9:
            continue
        Dd.append(vd + wrap(vec(rng.normal(G["P"], G["P_err"]), e, rng.normal(G["om"], G["om_err"]) + 180,
                                rng.normal(G["tp"], G["tp_err"])) - vd))
    Cd = np.cov(np.array(Dd).T)

    sd = np.sqrt(np.diag(Ct))
    print("eclipse times: " + ", ".join(f"{nm} {v:.3f} +- {s:.3f}" for nm, v, s in zip(NAMES, vt, sd))
          + "  (errors by leaving out one sector)")
    for lab, v, C in (("own astrometric fit", va, Ca), ("DR4 elements", vd, Cd)):
        dv = wrap(vt - v)
        S = Ct + C
        x2 = float(dv @ np.linalg.solve(S, dv))
        z = dv / np.sqrt(np.diag(S))
        print(f"{lab}: " + ", ".join(f"{nm} {a:.3f} vs {b:.3f} (z {zz:+.2f})" for nm, a, b, zz in zip(NAMES, vt, v, z))
              + f"; chi2 {x2:.1f} for 4, p {chi2d.sf(x2, 4):.3g}")


if __name__ == "__main__":
    main()
