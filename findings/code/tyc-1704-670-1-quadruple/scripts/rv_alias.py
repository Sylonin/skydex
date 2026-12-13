#!/usr/bin/env python3
"""Test 2 of the signals of the larger run: which period do the DR4 epoch velocities follow?

One Keplerian orbit is fitted at every period from 0.2 to 3,000 d (the grid and the polish of the
first lead, tools/tess/pilot/lead1/rv_tests.py). The script reports the best periods, the fit at
the eclipse period and at its double, and where the eclipses fall on the velocity curve.
Times are BJD(TCB) - 2455197.5 as in DR4; BTJD = this - 1802.5.

Usage: rv_alias.py SOURCE_ID TESS_PERIOD_D TESS_EPOCH_BTJD [OTHER_PERIOD_D ...]

Skydex copy: reads data/epoch_rvs_<id>.csv instead of the parquet cache, imports the orbit
functions from rv_lib.py, and does not save the period grid (.npy). Nothing else is changed.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

CODE = Path(__file__).resolve().parent
DATA = CODE.parent / "data"
sys.path.insert(0, str(CODE))
from rv_lib import conj_time, errors, grid_one, kepler, polish  # noqa: E402


def load(sid):
    d = pd.read_csv(DATA / f"epoch_rvs_{sid}.csv").sort_values("obs_time_rv")
    n_all = len(d)
    d = d[d.rv_validity_flag & d.radial_velocity.notna()]
    return n_all, d.obs_time_rv.to_numpy(float), d.radial_velocity.to_numpy(float), d.radial_velocity_error.to_numpy(float), d


def near(periods, chi, arg, p, tol=0.01):
    m = np.abs(periods / p - 1) < tol
    if not m.any():  # the grid is uniform in frequency: a long period can fall between points
        return int(np.argmin(np.abs(periods - p)))
    return np.flatnonzero(m)[np.argmin(chi[m])]


def main():
    sid, p_ecl, epoch = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]) + 1802.5
    others = [float(x) for x in sys.argv[4:]]
    n_all, t, v, s, d = load(sid)
    w = 1 / s**2
    mean = (w * v).sum() / w.sum()
    chi0 = (((v - mean) / s) ** 2).sum()
    print(f"== {sid}: {t.size} valid of {n_all} velocities, days {t.min():.1f} to {t.max():.1f}, span {np.ptp(t):.0f} d")
    print(f"   {v.min():.1f} to {v.max():.1f} km/s, weighted mean {mean:.2f}, median error {np.median(s):.2f}, "
          f"chi2 of a constant {chi0:.1f} for {t.size - 1} dof; rv_assumed_sb2 in {int(d.rv_assumed_sb2.sum())} transits; "
          f"median vbroad {np.nanmedian(d.vbroad):.0f}")
    if t.size < 8:
        print("   too few velocities: test 2 not done")
        return
    f = np.arange(1 / 3000, 5.0, 1 / (np.ptp(t) * 10))
    periods = 1 / f[::-1]
    # in chunks: the grid holds periods x velocities x columns in memory
    parts = [grid_one(t, v, s, periods[k : k + 5000]) for k in range(0, periods.size, 5000)]
    chi, arg = np.concatenate([p[0] for p in parts]), np.concatenate([p[1] for p in parts])
    order = np.argsort(chi)
    seen = []
    print(f"   {periods.size} periods from {periods.min():.2f} to {periods.max():.0f} d; best distinct periods (grid):")
    for i in order:
        if all(abs(periods[i] / q - 1) > 0.02 for q in seen):
            seen.append(periods[i])
            print(f"     P {periods[i]:10.5f} d  chi2 {chi[i]:8.2f}  e {arg[i][0]:.1f}")
        if len(seen) == 8:
            break
    best = chi[order[0]]
    for label, p in [("eclipse period", p_ecl), ("twice the eclipse period", 2 * p_ecl)] + [(f"{q} d", q) for q in others]:
        i = near(periods, chi, arg, p)
        b = polish(t, v, s, periods[i], *arg[i], free_period=0.01)
        x, err = b[1], errors(b[2], 6)
        P, T0, e, om, K, g = x
        line = (f"   {label}: chi2 {b[0]:.2f} for {t.size - 6} dof (grid {chi[i]:.2f}, best of all {best:.2f}, "
                f"difference {b[0] - best:+.1f}); P {P:.6f} ± {err[0]:.6f} e {e:.3f} ± {err[2]:.3f} "
                f"K {K:.2f} ± {err[4]:.2f} gamma {g:.2f} ± {err[5]:.2f}")
        print(line)
        if p in (p_ecl, 2 * p_ecl):
            # the companion is in front at conj_time; the star is in front half an orbit away (e = 0)
            tc = conj_time(P, T0, e, om, epoch)
            dt = ((epoch - tc + P / 4) % (P / 2)) - P / 4
            print(f"     an eclipse at BTJD {epoch - 1802.5:.4f}; nearest conjunction of the velocity orbit {dt:+.4f} d away "
                  f"({dt / P:+.3f} of the period)")
            ph = ((t - epoch) / P) % 1
            print("     phase, velocity, error:", " ".join(f"{a:.2f}:{b_:.0f}±{c:.0f}" for a, b_, c in sorted(zip(ph, v, s))))


if __name__ == "__main__":
    main()
