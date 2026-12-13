"""Gaia DR4 epoch astrometry of D (source_id 5101513745613560448), with A (5101513745613343232) as control.

1. epoch_check(D): per-transit means of the along-scan positions, a five-parameter fit, then a
   search for a Keplerian orbit (Thiele-Innes constants, linear for a given period,
   eccentricity and periastron phase).
2. epoch_check(A): the same per-transit means and five-parameter fit, as a control.
3. passages(): residuals of a five-parameter fit near each periastron of the orbit
   P = 549.4606 d, T0 = -147.3285 d from J2017.5, fitted first to the transits that DR4 used,
   then only to those more than 60 d from a periastron.

Reads only data/epoch_ast_<source_id>.csv. Run from the kit directory:
    python scripts/astrometry_d.py [--near]
--near adds, for D, the rms of the five-parameter residuals near and away from the periastron of the best orbit.
Time: obs_time_tcb is in ns since J2010.0 (TCB); the scripts use t = obs_time_tcb / (365.25 * 86400e9) - 7.5,
years from J2017.5.
"""

import csv
import sys
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent.parent / "data"
A, D = 5101513745613343232, 5101513745613560448
YEAR_NS = 365.25 * 86400e9


def read_transits(sid):
    """One tuple per transit: (obs_time_tcb, scan_pos_angle, parallax_factor_al, centroid_pos_al,
    centroid_pos_error_al, used_by_agis_al). All but parallax_factor_al are lists of ten values
    (SM, AF1 to AF9), None where the CSV cell is empty."""
    by_transit = {}
    with open(DATA / f"epoch_ast_{sid}.csv", newline="") as fh:
        for r in csv.DictReader(fh):
            by_transit.setdefault(int(r["transit_number"]), []).append(r)

    def number(x):
        return float(x) if x != "" else None

    def flag(x):
        return {"true": True, "false": False}.get(x)

    rows = []
    for num in sorted(by_transit):
        ccd = sorted(by_transit[num], key=lambda r: int(r["ccd_index"]))
        rows.append((
            [int(r["obs_time_tcb"]) if r["obs_time_tcb"] != "" else None for r in ccd],
            [number(r["scan_pos_angle"]) for r in ccd],
            number(ccd[0]["parallax_factor_al"]),
            [number(r["centroid_pos_al"]) for r in ccd],
            [number(r["centroid_pos_error_al"]) for r in ccd],
            [flag(r["used_by_agis_al"]) for r in ccd],
        ))
    return rows


def epoch_check(sid, search=True, near_flag=False):
    rows = read_transits(sid)
    t, th, f, w, e = [], [], [], [], []
    for times, angles, factor, pos, err, used in rows:
        ok = [k for k in range(len(pos)) if pos[k] is not None and err[k] is not None and used[k]
              and np.isfinite(pos[k]) and np.isfinite(err[k])]
        if len(ok) < 3:
            continue
        p = np.array([pos[k] for k in ok])
        wt = 1 / np.array([err[k] for k in ok]) ** 2
        mean = np.sum(wt * p) / np.sum(wt)
        t.append(np.mean([times[k] for k in ok]) / YEAR_NS - 7.5)   # years from J2017.5
        th.append(np.radians(np.mean([angles[k] for k in ok])))
        f.append(factor)
        w.append(mean)
        # Error of a transit mean from the scatter of its CCDs, not below the formal error.
        e.append(max(np.std(p, ddof=1) / np.sqrt(len(ok)), 1 / np.sqrt(np.sum(wt))))
    t, th, f, w, e = map(np.array, (t, th, f, w, e))
    order = np.argsort(t)
    t, th, f, w, e = t[order], th[order], f[order], w[order], e[order]
    s, c = np.sin(th), np.cos(th)
    base = np.column_stack([s, c, f, s * t, c * t])

    def fit(design, err):
        a = design / err[:, None]
        x, *_ = np.linalg.lstsq(a, w / err, rcond=None)
        r = w - design @ x
        return x, r, float(np.sum((r / err) ** 2))

    x5, r5, chi5 = fit(base, e)
    print(f"{sid}: {len(t)} transits, {t.min() + 2017.5:.2f} to {t.max() + 2017.5:.2f}; median error {np.median(e):.3f} mas")
    print(f"  five parameters: parallax {x5[2]:.3f} mas, motion ({x5[3]:.3f}, {x5[4]:.3f}) mas/yr, "
          f"rms {np.sqrt(np.mean(r5**2)):.3f} mas, chi2 {chi5:.0f} for {len(t) - 5}")
    if not search:
        return
    # A jitter that makes the five-parameter fit acceptable: a conservative error for all models.
    jit = 0.0
    for jit in np.arange(0, 2, 0.005):
        if fit(base, np.hypot(e, jit))[2] <= len(t) - 5:
            break
    ej = np.hypot(e, jit)
    chi5j = fit(base, ej)[2]
    acc = np.column_stack([base, s * t**2, c * t**2])
    print(f"  jitter {jit:.3f} mas: chi2 five parameters {chi5j:.1f}, with acceleration {fit(acc, ej)[2]:.1f}")

    def kepler(mean_anomaly, ecc):
        big_e = mean_anomaly + ecc * np.sin(mean_anomaly)
        for _ in range(60):
            big_e -= (big_e - ecc * np.sin(big_e) - mean_anomaly) / (1 - ecc * np.cos(big_e))
        return big_e

    def orbit_chi(period_yr, ecc, phase0, err):
        big_e = kepler(2 * np.pi * ((t / period_yr - phase0) % 1), ecc)
        xx, yy = np.cos(big_e) - ecc, np.sqrt(1 - ecc**2) * np.sin(big_e)
        design = np.column_stack([base, xx * s, yy * s, xx * c, yy * c])
        return fit(design, err)

    periods = np.exp(np.linspace(np.log(40), np.log(1500), 500)) / 365.25
    best = []
    for p in periods:
        chi = min(orbit_chi(p, ecc, ph, ej)[2] for ecc in (0, 0.3, 0.6, 0.8, 0.9) for ph in np.arange(0, 1, 0.05))
        best.append(chi)
    best = np.array(best)
    k = int(np.argmin(best))
    print(f"  orbit search (40 to 1500 d): best period {periods[k] * 365.25:.0f} d with chi2 {best[k]:.1f} for {len(t) - 9}")
    far = np.abs(np.log(periods / periods[k])) > 0.1
    k2 = int(np.argmin(np.where(far, best, np.inf)))
    print(f"  best period more than 10% away: {periods[k2] * 365.25:.0f} d with chi2 {best[k2]:.1f}")
    # Refine near the best period.
    fine = min(
        ((orbit_chi(p, ecc, ph, ej)[2], p * 365.25, ecc, ph)
         for p in np.linspace(periods[k] * 0.97, periods[k] * 1.03, 61)
         for ecc in np.arange(0, 0.96, 0.05) for ph in np.arange(0, 1, 0.02)),
    )
    print(f"  refined: P {fine[1]:.1f} d, e {fine[2]:.2f}, chi2 {fine[0]:.1f}")
    x, r, _ = orbit_chi(fine[1] / 365.25, fine[2], fine[3], ej)
    ti = x[5:]
    print(f"  rms after the orbit {np.sqrt(np.mean(r**2)):.3f} mas; Thiele-Innes (B, G, A, F) = " + ", ".join(f"{v:.2f}" for v in ti))
    if near_flag:
        # Residuals of the five-parameter fit near and away from the periastron of the best orbit.
        phase = (t / (fine[1] / 365.25) - fine[3]) % 1
        near = (phase > 0.93) | (phase < 0.09)
        print(f"  five-parameter residuals: rms {np.sqrt(np.mean(r5[near]**2)):.3f} mas in {near.sum()} transits "
              f"near periastron, {np.sqrt(np.mean(r5[~near]**2)):.3f} mas in the other {(~near).sum()}")


def passages():
    """Shift of D near each periastron of its DR4 orbit.

    Per-transit means of the along-scan positions, all transits with three or more CCD positions
    (also those DR4 did not use).
    """
    rows = read_transits(D)
    T = []
    for times, angles, factor, pos, err, used in rows:
        ok = [k for k in range(len(pos)) if pos[k] is not None and err[k] is not None and np.isfinite(pos[k]) and np.isfinite(err[k])]
        if len(ok) < 3: continue
        p = np.array([pos[k] for k in ok]); wt = 1 / np.array([err[k] for k in ok]) ** 2
        nused = sum(1 for k in ok if used[k])
        T.append((np.mean([times[k] for k in ok]) / YEAR_NS - 7.5, np.mean([angles[k] for k in ok]), factor, np.sum(wt * p) / np.sum(wt),
                  max(np.std(p, ddof=1) / np.sqrt(len(ok)), 1 / np.sqrt(np.sum(wt))), nused, len(ok)))
    T.sort()
    t, ang, f, w, e, nu, n = map(np.array, zip(*T))
    th = np.radians(ang); s, c = np.sin(th), np.cos(th)
    base = np.column_stack([s, c, f, s * t, c * t])
    fit = nu >= 3                                  # the set epoch_check uses
    coef, *_ = np.linalg.lstsq(base[fit], w[fit], rcond=None)
    res = w - base @ coef
    print("transits with 3+ CCDs:", len(t), " used by the script:", fit.sum(), " rms of those: %.3f" % np.std(res[fit]))
    P = 549.4606 / 365.25; T0 = -147.3285 / 365.25
    near = np.zeros(len(t), bool)
    for k in range(-2, 3):
        tp = T0 + k * P
        sel = np.abs(t - tp) < 45 / 365.25
        near |= sel
        print("periastron %.3f:" % (2017.5 + tp))
        for i in np.where(sel)[0]:
            print("   %.3f  scan %5.1f  residual %+.2f +- %.2f mas  CCDs used %d of %d" % (2017.5 + t[i], ang[i] % 360, res[i], e[i], nu[i], n[i]))
    far = ~near & fit
    print("away from periastron: %d transits, residuals %.2f to %.2f, rms %.3f" % (far.sum(), res[far].min(), res[far].max(), np.std(res[far])))
    for i in np.where(near & (np.abs(res) > 0.8))[0]:
        d = np.abs((ang[far] - ang[i] + 180) % 360 - 180) < 12
        print("   scan %5.1f at %.3f (%+.2f): %d other transits within 12 deg, residuals %.2f to %.2f" % (ang[i] % 360, 2017.5 + t[i], res[i], d.sum(), res[far][d].min() if d.any() else np.nan, res[far][d].max() if d.any() else np.nan))
    print("--- five parameters fitted to the transits more than 60 d from a periastron")
    near2 = np.zeros(len(t), bool)
    for k in range(-2, 3):
        near2 |= np.abs(t - (T0 + k * P)) < 60 / 365.25
    far2 = ~near2 & fit
    coef2, *_ = np.linalg.lstsq(base[far2], w[far2], rcond=None)
    r2 = w - base @ coef2
    print("far: %d transits, rms %.3f, range %.2f to %.2f" % (far2.sum(), np.std(r2[far2]), r2[far2].min(), r2[far2].max()))
    for i in np.where(near2)[0]:
        print("   %.3f  scan %5.1f  %+.2f +- %.2f  used %d/%d  days from periastron %+.0f" % (2017.5 + t[i], ang[i] % 360, r2[i], e[i], nu[i], n[i], ((t[i] - T0 + P / 2) % P - P / 2) * 365.25))
    print("far transits beyond 0.5 mas:")
    for i in np.where(far2 & (np.abs(r2) > 0.5))[0]:
        print("   %.3f  scan %5.1f  %+.2f +- %.2f  days from periastron %+.0f" % (2017.5 + t[i], ang[i] % 360, r2[i], e[i], ((t[i] - T0 + P / 2) % P - P / 2) * 365.25))
    # east and north shift per passage from the near transits (two unknowns per passage)
    for k, lab in [(-1, 2015.6), (0, 2017.1), (1, 2018.6), (2, 2020.1)]:
        sel = (np.abs(t - (T0 + k * P)) < 45 / 365.25) & (np.abs(r2) > 0.5)
        if sel.sum() >= 2 and np.ptp(ang[sel]) > 5:
            A_ = np.column_stack([s[sel], c[sel]]); x, *_ = np.linalg.lstsq(A_, r2[sel], rcond=None)
            print("   passage %.1f: %d transits, shift east %+.2f north %+.2f mas, size %.2f" % (lab, sel.sum(), x[0], x[1], np.hypot(*x)))
        else:
            print("   passage %.1f: %d transit(s) beyond 0.5 mas, shift along scan only" % (lab, sel.sum()))


def main():
    print("== D: per-transit means, five-parameter fit, orbit search")
    epoch_check(D, near_flag="--near" in sys.argv[1:])
    print()
    print("== A (control): per-transit means, five-parameter fit")
    epoch_check(A, search=False)
    print()
    print("== D: shifts at each periastron")
    passages()


if __name__ == "__main__":
    main()
