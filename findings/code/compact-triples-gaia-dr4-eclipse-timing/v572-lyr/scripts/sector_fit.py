#!/usr/bin/env python3
"""V572 Lyr: the eclipse times as one time per TESS sector and eclipse kind (18 times).

The weighted mean of the offsets (observed minus ephemeris) of the primaries, and of the secondaries,
of each sector; its error is the larger of the formal error and the scatter over sqrt(n).
Model: offset, line in the cycle number, offset of the secondaries, plus s times the light time of the
Gaia DR4 orbit. Errors scaled so that the fit has chi2/dof 1 (scale at least 1).
Fall = chi2 of the line minus chi2 of the fit, at the same errors.
Phase control: 2,000 periastron times shifted by 0.15 to 0.35 or 0.65 to 0.85 of the period; the share
with a fall as large and 0.4 <= |s| <= 11.
Leave one sector out: the fall and s of each fit, and the smallest fall. s error: jackknife over sectors.
"""

import math

import numpy as np
import pandas as pd

import v572lib as L


def sector_times(d):
    """One row per sector and eclipse kind: mean time, cycle, offset (s) and error (s)."""
    rows = []
    for (sec, kind), g in d.groupby(["sector", "kind"]):
        w = 1 / g.err.values**2
        o_c = g.t_min.values - g.t_pred.values
        m = np.average(o_c, weights=w)
        ef = 1 / np.sqrt(w.sum())
        chi2r = np.sum(w * (o_c - m) ** 2) / max(len(g) - 1, 1)
        rows.append(dict(sector=sec, kind=kind, n=len(g), t_mid=np.average(g.t_min, weights=w),
                         cycle=np.average(g.cycle, weights=w), o_c_s=m * 86400,
                         err_s=ef * 86400 * max(1, np.sqrt(chi2r))))
    return pd.DataFrame(rows)


def lsq(y, X, sig):
    c, *_ = np.linalg.lstsq(X / sig[:, None], y / sig, rcond=None)
    r = (y - X @ c) / sig
    return float(r @ r), c


def fall_s(d, tp, scale=None):
    y, sig0 = d.o_c_s.values, d.err_s.values
    XL = L.line_design(d)
    XF = np.column_stack([XL, L.tau_s(d.t_mid.values, L.DR4["P"], L.DR4["e"], tp, L.DR4["om"])])
    if scale is None:
        c2, _ = lsq(y, XF, sig0)
        scale = max(1.0, math.sqrt(c2 / (len(d) - XF.shape[1])))
    sig = sig0 * scale
    cl, _ = lsq(y, XL, sig)
    cf, c = lsq(y, XF, sig)
    return cl - cf, c[-1], scale, cl, cf


def main():
    d = sector_times(L.load_minima())
    tp = L.DR4["tp"]
    fall, s, scale, cl, cf = fall_s(d, tp)
    secs = d.sector.unique()
    loo = {int(k): fall_s(d[d.sector != k], tp)[:2] for k in secs}
    sj = np.array([v[1] for v in loo.values()])
    s_jk = math.sqrt((len(sj) - 1) / len(sj) * np.sum((sj - sj.mean()) ** 2))
    rng = np.random.default_rng(422)
    shifts = np.concatenate([rng.uniform(0.15, 0.35, 1000), rng.uniform(0.65, 0.85, 1000)])
    ctrl = [fall_s(d, tp + f * L.DR4["P"]) for f in shifts]
    share = float(np.mean([(f >= fall) and (0.4 <= abs(ss) <= 11) for f, ss, *_ in ctrl]))
    print(f"{len(d)} sector times (P and S apart), error scale {scale:.2f}: chi2 line {cl:.1f}, fit {cf:.1f}, "
          f"fall {fall:.1f}")
    print(f"s {s:+.3f} +- {s_jk:.3f} (jackknife over sectors)")
    print("leave one sector out: " + ", ".join(f"{k} fall {v[0]:.0f} s {v[1]:+.3f}" for k, v in loo.items()))
    kmin = min(loo, key=lambda k: loo[k][0])
    print(f"smallest fall with one sector left out: {loo[kmin][0]:.0f} (sector {kmin})")
    print(f"phase control: {share * 100:.2f}% of 2,000 as large; largest control fall "
          f"{max(c[0] for c in ctrl):.1f}")


if __name__ == "__main__":
    main()
