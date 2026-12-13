#!/usr/bin/env python3
"""Test 3 of the signals of the larger run: is the long DR4 orbit in the epoch astrometry?

The procedure of tools/hip16212/d_epoch_check.py and tools/tess/pilot/lead1/ast_tests.py, whose
loader and orbit functions are used here: transit means of the along-scan positions, a
five-parameter fit, an acceleration and a jerk, then a search for a Keplerian orbit. Added: a fit
of scan-angle harmonics (3 and 5 times the scan angle, the terms of gaiadr4.spurious_signal) as
the artefact model, and the error of the semi-major axis with the jitter that makes the orbit
fit acceptable.

Usage: ast_tests.py SOURCE_ID [DR4_PERIOD_D]

Skydex copy: the loader and orbit functions come from ast_lib.py (CSV input), and the period
grid is not saved (.npy). Nothing else is changed.
"""
import sys
from pathlib import Path

import numpy as np

CODE = Path(__file__).resolve().parent
sys.path.insert(0, str(CODE))
import ast_lib as l1  # noqa: E402


def main():
    sid = int(sys.argv[1])
    p_dr4 = float(sys.argv[2]) if len(sys.argv) > 2 else None
    p_max = float(sys.argv[3]) if len(sys.argv) > 3 else 2500.0
    t, th, f, w, e, n_rows = l1.load(sid)
    s, c = np.sin(th), np.cos(th)
    base = np.column_stack([s, c, f, s * t, c * t])

    def fit(design, err):
        a = design / err[:, None]
        x, *_ = np.linalg.lstsq(a, w / err, rcond=None)
        r = w - design @ x
        return x, r, float(np.sum((r / err) ** 2))

    def orbit(period_yr, ecc, phase0, err):
        big_e = l1.kepler(2 * np.pi * ((t / period_yr - phase0) % 1), ecc)
        xx, yy = np.cos(big_e) - ecc, np.sqrt(1 - ecc**2) * np.sin(big_e)
        return fit(np.column_stack([base, xx * s, yy * s, xx * c, yy * c]), err)

    def jitter_for(chi_of, dof):
        for jit in np.arange(0, 8, 0.005):
            if chi_of(np.hypot(e, jit)) <= dof:
                return jit
        return 8.0

    x5, r5, chi5 = fit(base, e)
    n = len(t)
    print(f"{sid}: {n} of {n_rows} transits with 3 or more CCDs used, {t.min() + 2017.5:.2f} to "
          f"{t.max() + 2017.5:.2f}; median error of a transit mean {np.median(e):.3f} mas")
    print(f"  five parameters: parallax {x5[2]:.3f} mas, motion ({x5[3]:.3f}, {x5[4]:.3f}) mas/yr, "
          f"rms {np.sqrt(np.mean(r5**2)):.3f} mas, chi2 {chi5:.0f} for {n - 5}")
    jit5 = jitter_for(lambda err: fit(base, err)[2], n - 5)
    ej = np.hypot(e, jit5)
    acc = np.column_stack([base, s * t**2, c * t**2])
    jerk = np.column_stack([acc, s * t**3, c * t**3])
    harm = np.column_stack([base, np.sin(3 * th), np.cos(3 * th), np.sin(5 * th), np.cos(5 * th)])
    chi_b, chi_a, chi_j, chi_h = (fit(d, ej)[2] for d in (base, acc, jerk, harm))
    print(f"  with a jitter of {jit5:.3f} mas (five parameters acceptable): chi2 {chi_b:.1f}; acceleration "
          f"{chi_a:.1f} (7 parameters); jerk {chi_j:.1f} (9); scan-angle harmonics 3 and 5 {chi_h:.1f} (9)")

    span = np.ptp(t) * 365.25
    periods = 1 / np.arange(1 / p_max, 1 / 20, 1 / (span * 8))[::-1]
    grid = np.array([(p, *min((orbit(p / 365.25, ecc, ph, ej)[2], ecc, ph)
                              for ecc in (0, 0.2, 0.4, 0.6, 0.75, 0.85, 0.92) for ph in np.arange(0, 1, 0.04)))
                     for p in periods])
    order = np.argsort(grid[:, 1])
    k = order[0]
    seen = []
    for j in order:
        if all(abs(np.log(grid[j, 0] / q)) > 0.05 for q, _ in seen):
            seen.append((grid[j, 0], grid[j, 1]))
        if len(seen) == 6:
            break
    print(f"  orbit search ({periods.size} periods, 20 to {p_max:,.0f} d, 12 parameters): best {grid[k, 0]:.1f} d, "
          f"chi2 {grid[k, 1]:.1f} for {n - 12}; gain over five parameters {chi_b - grid[k, 1]:.1f}, over the jerk "
          f"{chi_j - grid[k, 1]:.1f}, over the harmonics {chi_h - grid[k, 1]:.1f}")
    print("  best periods (chi2):", "  ".join(f"{p:.1f} ({ch:.1f})" for p, ch in seen))

    # refine near the best period with the jitter that makes the orbit fit acceptable
    p0 = grid[k, 0]
    pp = np.linspace(p0 * 0.94, p0 * 1.06, 61)
    ee = np.arange(0, 0.96, 0.05)
    phs = np.arange(0, 1, 0.02)
    jit_o = jitter_for(lambda err: min(orbit(p0 / 365.25, ecc, ph, err)[2] for ecc in ee for ph in phs), n - 12)
    eo = np.hypot(e, jit_o)
    sols = []
    for p in pp:
        for ecc in ee:
            for ph in phs:
                x, r, ch = orbit(p / 365.25, ecc, ph, eo)
                sols.append((ch, p, ecc, ph, *l1.campbell(x[5:]), x[2]))
    sols = np.array(sols)
    b = sols[np.argmin(sols[:, 0])]
    one = sols[sols[:, 0] < b[0] + 1]
    print(f"  refined with a jitter of {jit_o:.3f} mas (orbit acceptable): P {b[1]:.1f} d ({one[:, 1].min():.1f} to "
          f"{one[:, 1].max():.1f} within 1 of the best chi2), e {b[2]:.2f} ({one[:, 2].min():.2f} to {one[:, 2].max():.2f}), "
          f"a0 {b[4]:.3f} mas ({one[:, 4].min():.3f} to {one[:, 4].max():.3f}), inclination {b[5]:.0f} deg, "
          f"parallax {b[8]:.3f} mas")
    half = (one[:, 4].max() - one[:, 4].min()) / 2
    print(f"  a0 over its error: {b[4] / half:.1f}" if half > 0 else "  a0 error not resolved by the grid")
    xb, rb, ch_o = orbit(b[1] / 365.25, b[2], b[3], eo)
    _, rj, ch_j = fit(jerk, eo)
    print(f"  with that jitter: jerk chi2 {ch_j:.1f} (rms {np.sqrt(np.mean(rj**2)):.3f} mas), orbit {ch_o:.1f}, "
          f"gain {ch_j - ch_o:.1f}")
    hres = np.column_stack([np.sin(3 * th), np.cos(3 * th), np.sin(5 * th), np.cos(5 * th)])
    a = hres / eo[:, None]
    xh, *_ = np.linalg.lstsq(a, rb / eo, rcond=None)
    gain = float(np.sum((rb / eo) ** 2) - np.sum(((rb - hres @ xh) / eo) ** 2))
    print(f"  rms after the orbit {np.sqrt(np.mean(rb**2)):.3f} mas; scan-angle harmonics fitted to the residuals "
          f"gain {gain:.1f} in chi2 for 4 parameters, amplitudes {np.hypot(xh[0], xh[1]):.3f} and "
          f"{np.hypot(xh[2], xh[3]):.3f} mas")
    m = np.abs(grid[:, 0] / p_dr4 - 1) < 0.03 if p_dr4 else np.zeros(len(grid), bool)
    if m.any():
        j = np.flatnonzero(m)[np.argmin(grid[m, 1])]
        print(f"  at the DR4 period {p_dr4:.1f} d (within 3%): chi2 {grid[j, 1]:.1f} at {grid[j, 0]:.1f} d, "
              f"{grid[j, 1] - grid[k, 1]:+.1f} from the best")


if __name__ == "__main__":
    main()
