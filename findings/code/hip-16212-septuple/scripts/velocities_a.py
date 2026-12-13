"""Gaia DR4 epoch radial velocities of A (source_id 5101513745613343232).

1. Lomb-Scargle period search and Keplerian fits of the valid velocities.
2. The Keplerian fit near 3.18284 d with its errors, a circular fit, and the model in the
   TRES night of 2019-02-02.
3. The prediction of that fit for three ground velocities not used in the fit.

Reads only data/rv_5101513745613343232.csv. Run from the kit directory:
    python scripts/velocities_a.py [period_d ...]
Each period given on the command line is used as an extra starting period for a Keplerian fit.
Time: obs_time_rv is in days since JD 2455197.5 (TCB), used as given.
"""

import csv
import sys
import warnings
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.timeseries import LombScargle
from astropy.utils import iers
from scipy.optimize import least_squares
from scipy.stats import chi2 as chi2_dist

DATA = Path(__file__).resolve().parent.parent / "data"
SID = 5101513745613343232
JD0 = 2455197.5  # J2010.0, the zero of obs_time_rv
STAR = SkyCoord(52.225645 * u.deg, -19.979813 * u.deg)
GROUND = [  # label, UTC, velocity, error (km/s)
    ("RAVE DR6, 2004-01-10", "2004-01-10 11:33:26", 94.73, 5.06),
    ("RAVE DR6, 2005-10-12", "2005-10-12 17:26:52", -50.45, 1.77),
    ("TRES, 2019-02-02", "2019-02-02 02:43:58", -55.765, None),
]


def kepler(t, P, T0, e, w, K, g):
    M = 2 * np.pi * (((t - T0) / P) % 1)
    E = M.copy()
    for _ in range(60):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    return g + K * (np.cos(nu + w) + e * np.cos(w))


def fit(t, v, s, P0, width=0.003):
    best = None
    for e0 in (0.02, 0.3, 0.6):
        for w0 in (0.0, 2.0, 4.0):
            for k in range(6):
                T0 = t.min() + k * P0 / 6
                try:
                    r = least_squares(
                        lambda x: (kepler(t, *x) - v) / s,
                        [P0, T0, e0, w0, (v.max() - v.min()) / 2, np.median(v)],
                        bounds=(
                            [P0 * (1 - width), -np.inf, 0, -10, 0, -500],
                            [P0 * (1 + width), np.inf, 0.95, 10, 500, 500],
                        ),
                    )
                except Exception:
                    continue
                c = float(np.sum(r.fun**2))
                if best is None or c < best[0]:
                    best = (c, r.x, r.jac)
    return best


def load(sid):
    """Valid epoch velocities of a source: transit count, time, velocity, error."""
    with open(DATA / f"rv_{sid}.csv", newline="") as fh:
        rows = list(csv.DictReader(fh))

    def column(name):
        return np.array([float(r[name]) if r[name] != "" else np.nan for r in rows])

    flag = np.array([r["rv_validity_flag"].lower() == "true" for r in rows])
    rv, err, time = column("radial_velocity"), column("radial_velocity_error"), column("obs_time_rv")
    ok = flag & np.isfinite(rv) & np.isfinite(err)
    return len(rows), time[ok], rv[ok], err[ok]


def period_search(periods):
    n, tt, v, s = load(SID)
    print(f"== {SID}: {n} transits, {len(tt)} valid")
    w = 1 / s**2
    mean = np.sum(w * v) / np.sum(w)
    chi0 = np.sum(((v - mean) / s) ** 2)
    p0 = chi2_dist.sf(chi0, len(tt) - 1)
    print(
        f"   velocities {v.min():.1f} to {v.max():.1f} km/s, weighted mean {mean:.2f}, rms {np.std(v):.2f}, "
        f"median error {np.median(s):.2f}; chi2 of a constant {chi0:.0f} for {len(tt) - 1} dof (p = {p0:.2g})"
    )
    print(f"   time span {tt.max() - tt.min():.0f} d")
    span = tt.max() - tt.min()
    fr, p = LombScargle(tt, v, s).autopower(minimum_frequency=1 / span, maximum_frequency=2.0, samples_per_peak=40)
    top = np.argsort(p)[::-1]
    peaks = []
    for i in top:
        if all(abs(1 / fr[i] - q) / q > 0.01 for q in peaks):
            peaks.append(1 / fr[i])
        if len(peaks) == 8:
            break
    print("   strongest periods (d):", " ".join(f"{q:.4f}" for q in peaks))
    results = []
    for P0 in [*periods, *peaks[:6]]:
        b = fit(tt, v, s, P0)
        if b is None:
            continue
        c, x, jac = b
        dof = len(tt) - 6
        try:
            cov = np.linalg.inv(jac.T @ jac) * max(c / dof, 1.0)
            kerr = float(np.sqrt(cov[4, 4]))
        except Exception:
            kerr = float("nan")
        results.append((c, P0, x, kerr, dof))
        print(
            f"   Keplerian near {P0:.4f} d: P {x[0]:.5f}, e {x[2]:.2f}, K {x[4]:.2f} ± {kerr:.2f} km/s, "
            f"gamma {x[5]:.2f}; chi2 {c:.1f} for {dof} dof (p = {chi2_dist.sf(c, dof):.2g})"
        )
    if results:
        results.sort(key=lambda r: r[0])
        best = results[0]
        print(
            f"   best: P {best[2][0]:.5f} d, chi2 {best[0]:.1f}; next: "
            + ", ".join(f"{r[2][0]:.4f} d chi2 {r[0]:.1f}" for r in results[1:4])
        )


def tres_night():
    """Fit near 3.18284 d and its model in the TRES night; the fit is returned for the ground velocities."""
    n, tt, v, s = load(SID)
    print("obs_time_rv: days since JD %.1f, TCB" % JD0)
    c, x, jac = fit(tt, v, s, 3.18284)
    print("fit: P %.5f T0 %.4f e %.3f w %.2f K %.2f gamma %.2f chi2 %.1f" % (*x, c))
    cov = np.linalg.inv(jac.T @ jac) * max(c / (len(tt) - 6), 1.0)
    print("errors: P %.6f K %.2f gamma %.2f" % (np.sqrt(cov[0, 0]), np.sqrt(cov[4, 4]), np.sqrt(cov[5, 5])))
    print(
        "span of the Gaia epochs: %s to %s"
        % (Time(tt.min() + JD0, format="jd").iso[:10], Time(tt.max() + JD0, format="jd").iso[:10])
    )
    observed_tres = GROUND[2][2]
    for label, iso0, iso1 in (
        ("TRES 2019-02-02 (Arizona night, 02 to 13 UT)", "2019-02-02 02:00", "2019-02-02 13:00"),
        ("whole UT day 2019-02-02", "2019-02-02 00:00", "2019-02-03 00:00"),
    ):
        ts = np.linspace(Time(iso0).jd, Time(iso1).jd, 200) - JD0
        m = kepler(ts, *x)
        print(f"{label}: model velocity from {m.min():.1f} to {m.max():.1f} km/s (observed {observed_tres})")
    # circular fit for a cleaner prediction
    r = least_squares(
        lambda p: (p[3] + p[2] * np.sin(2 * np.pi * (tt - p[1]) / p[0]) - v) / s, [x[0], tt.min(), x[4], x[5]]
    )
    print(
        "circular fit: P %.5f K %.2f gamma %.2f chi2 %.1f for %d dof"
        % (r.x[0], abs(r.x[2]), r.x[3], np.sum(r.fun**2), len(tt) - 4)
    )
    ts = np.linspace(Time("2019-02-02 02:00").jd, Time("2019-02-02 13:00").jd, 200) - JD0
    m = r.x[3] + r.x[2] * np.sin(2 * np.pi * (ts - r.x[1]) / r.x[0])
    print(f"circular model in the TRES night: {m.min():.1f} to {m.max():.1f} km/s")
    print(
        "fraction of a cycle with a velocity below -45 km/s: %.2f"
        % np.mean(r.x[3] + abs(r.x[2]) * np.sin(np.linspace(0, 2 * np.pi, 10000)) < -45)
    )
    return tt, x


def ground_velocities(tt, x):
    """The Keplerian fit evaluated at the mid-exposure times of the ground velocities (barycentric TCB)."""
    print("ground velocities, not used in the fit:")
    for label, utc, vel, _ in GROUND:
        when = Time(utc, scale="utc", location=EarthLocation.from_geocentric(0, 0, 0, unit="m"))
        tg = (when.tcb + when.light_travel_time(STAR, "barycentric")).jd - JD0
        model = float(kepler(np.array([tg]), *x)[0])
        print(
            f"   {label}: observed {vel:+.2f}, orbit {model:+.2f}, O-C {vel - model:+.2f} km/s, "
            f"{(tg - tt.min()) / x[0]:+.0f} cycles from the first Gaia epoch"
        )


def main():
    warnings.filterwarnings("ignore")
    iers.conf.auto_download = False  # the time conversions below need no network
    period_search([float(p) for p in sys.argv[1:]])
    print()
    tt, x = tres_night()
    print()
    ground_velocities(tt, x)


if __name__ == "__main__":
    main()
