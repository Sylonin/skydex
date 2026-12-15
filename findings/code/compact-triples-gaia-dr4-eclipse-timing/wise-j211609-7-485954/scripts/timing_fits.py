#!/usr/bin/env python3
"""Light-time fits to the eclipse times of WISE J211609.7+485954 (TESS and ZTF chunk times).

Times: data/tess_chunks.csv (7 TESS sectors, 10 chunks) and data/ztf_chunks.csv (13 ZTF chunks),
the "both" rows (primary and secondary minima together). Model: an offset per series plus a
slope in the cycle number plus s tau(t), tau the light time of the Gaia DR4 outer orbit
(orbit_util). Error scale per series f = sqrt(max(1, chi2 / (n - 1))) of the light-time fit.
Printed: fall in chi-square against the line, s with formal and jackknife errors, expected fall
at |s| 1 and 0.4, phase control (2,000 shifted periastron times), then TESS + ZTF, ZTF alone,
a period scan (Gaia e and omega, periastron free) and a free light-time orbit
(P, e, omega, periastron, amplitude) on TESS + ZTF.
"""

import os

# Small matrices: one BLAS thread is fastest and keeps the sums in the same order on every run.
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"

import numpy as np  # noqa: E402
from scipy.optimize import least_squares  # noqa: E402

import orbit_util as ou
from orbit_util import arrays

rng = np.random.default_rng(5052)


def full(x, label, ctl=True):
    t, d, e, ser, cyc = arrays(x)
    f = ou.scale_errors(t, d, e, ser, cyc)
    r = ou.ltte(t, d, e * f, ser, cyc)
    jk = []
    for i in range(len(t)):
        k = np.arange(len(t)) != i
        jk.append(ou.ltte(t[k], d[k], (e * f)[k], ser[k], cyc[k])["s"])
    jk = np.array(jk)
    sjk = np.sqrt((len(jk) - 1) / len(jk) * np.sum((jk - jk.mean()) ** 2))
    exp1 = ou.ltte(t, ou.tau_s(t), e * f, ser, cyc)["chi_line"]
    msg = (f"{label}: N {len(t)}, scale {', '.join(f'{s} {f[ser == s][0]:.2f}' for s in np.unique(ser))}; "
           f"fall {r['fall']:.1f} (line {r['chi_line']:.1f}, light time {r['chi_ltte']:.1f}); "
           f"s {r['s']:+.3f} +- {r['s_err']:.3f} (jackknife {sjk:.3f}); expected fall at |s| 1 "
           f"{exp1:.1f}, at 0.4 {exp1 * 0.16:.1f}")
    if ctl:
        hits = 0
        for _ in range(2000):
            uu = rng.uniform(0.15, 0.35)
            tp = ou.TP + (uu if rng.random() < 0.5 else 1 - uu) * ou.P_OUT
            rr = ou.ltte(t, d, e * f, ser, cyc, tp=tp)
            hits += rr["fall"] >= r["fall"] and 0.4 <= abs(rr["s"]) <= 11
        msg += f"; phase control {hits} of 2,000"
    print(msg, flush=True)
    return r, f


def main():
    tess = ou.load_chunks("tess_chunks.csv", "TESS")
    ztf = ou.load_chunks("ztf_chunks.csv", "ZTF")
    both = ou.stack(tess, ztf)
    print("TESS chunk times, Gaia DR4 orbit fixed")
    full(tess, "TESS")
    t, d, e, ser, cyc = arrays(tess)
    f = ou.scale_errors(t, d, e, ser, cyc)
    a = np.column_stack([np.ones_like(t), (cyc - cyc.mean()) / np.ptp(cyc), ou.tau_s(t)])
    c, *_ = np.linalg.lstsq(a / (e * f)[:, None], d / (e * f), rcond=None)
    res = d - a @ c
    print("Residuals of the TESS light-time fit (s): " + ", ".join(
        f"{ch} {x:+.1f}" for ch, x in zip(tess["chunk"], res, strict=True))
        + f"; rms {np.std(res):.1f}, median error {np.median(e):.1f}")
    print()
    print("TESS and ZTF together")
    full(both, "TESS + ZTF")
    full(ztf, "ZTF alone")
    print()
    print("Period scan, TESS + ZTF and TESS alone (Gaia e, omega; periastron free; P 0.5 to 2 x)")
    for lab, x in (("TESS + ZTF", both), ("TESS", tess)):
        t, d, e, ser, cyc = arrays(x)
        f = ou.scale_errors(t, d, e, ser, cyc)
        res = []
        for p in ou.P_OUT * np.geomspace(0.5, 2.0, 401):
            bb = (-1, 0)
            for phs in np.arange(32) / 32:
                rr = ou.ltte(t, d, e * f, ser, cyc, tp=ou.TP + phs * p, p=p)
                if rr["fall"] > bb[0]:
                    bb = (rr["fall"], rr["s"])
            res.append((bb[0], p, bb[1]))
        res.sort(reverse=True)
        top = res[0]
        far = [r for r in res if abs(np.log(r[1] / top[1])) > np.log(1.15)]
        print(f"  {lab}: best fall {top[0]:.1f} at {top[1]:.1f} d (ratio {top[1] / ou.P_OUT:.3f}); "
              f"best away from it (beyond 15%) {far[0][0]:.1f} at {far[0][1]:.1f} d", flush=True)
    print()
    print("Free light-time orbit on TESS + ZTF (offsets, slope, P, e, omega, periastron, amplitude)")
    t, d, e, ser, cyc = arrays(both)
    f = ou.scale_errors(t, d, e, ser, cyc)
    w = 1 / (e * f)
    sers = np.unique(ser)
    x = (cyc - cyc.mean()) / np.ptp(cyc)

    def resid(p):
        per, ecc, om, tp, amp = p[:5]
        off = p[5:5 + len(sers)]
        sl = p[5 + len(sers)]
        tt = ou.tau_s(t, tp=tp, p=per, e=ecc, om=om, asini=amp / ou.AU_S)
        mod = sl * x + tt
        for i, s in enumerate(sers):
            mod = mod + off[i] * (ser == s)
        return (d - mod) * w

    best = None
    for p0 in (150, 180, 214, 250, 300):
        for e0 in (0.1, 0.3, 0.5):
            for om0 in np.radians([0, 90, 180, 270]):
                for tp0 in ou.TP + np.arange(4) / 4 * p0:
                    st = [p0, e0, om0, tp0, 60.0] + [0.0] * len(sers) + [0.0]
                    try:
                        r = least_squares(resid, st, bounds=(
                            [100, 0, -10, -1e4, 0] + [-1e4] * len(sers) + [-1e4],
                            [400, 0.9, 10, 1e4, 1000] + [1e4] * len(sers) + [1e4]))
                    except ValueError:
                        continue
                    if best is None or r.cost < best.cost:
                        best = r
    p = best.x
    jac = best.jac
    cov = np.linalg.inv(jac.T @ jac)
    print(f"  P {p[0]:.1f} +- {np.sqrt(cov[0, 0]):.1f} d, e {p[1]:.2f} +- {np.sqrt(cov[1, 1]):.2f}, "
          f"omega {np.degrees(p[2]) % 360:.0f} deg (Gaia {np.degrees(ou.OMEGA):.0f} or +180), periastron "
          f"BTJD {p[3]:.0f} (mod P; Gaia {ou.TP:.0f}), amplitude a sin i / c {p[4]:.1f} +- "
          f"{np.sqrt(cov[4, 4]):.1f} s (Gaia at s 1: {ou.ASINI_AU * ou.AU_S:.1f}); chi2 {2 * best.cost:.1f} "
          f"for {len(t) - len(p)} dof")


if __name__ == "__main__":
    main()
