#!/usr/bin/env python3
"""Gaia DR4 epoch velocities against the outer orbit.

Data: data/gaia_dr4_epoch_rv.csv, the 24 epoch radial velocities (RvsEpochParametersSingle) with a
true validity flag. obs_time_rv is in days from JD 2455197.5 (TCB); BTJD = obs_time_rv - 1802.5
(TCB - TDB, about 20 s, is negligible here). Fits, weighted by the listed errors; the "jitter"
variant adds a term in quadrature so that the reduced chi-square of the fit is 1:
  1. constant;
  2. gamma + k v(t), v the light-centre velocity of the Gaia orbit for s = 1 (orbit.py);
  3. as 2 plus a sine and cosine at the eclipse period (lines of the eclipsing pair);
  4. the Gaia DR4 SB1 row as published (data/gaia_dr4_nss_two_body_orbit.csv, row SB1);
  5. a free Keplerian (period scan 20 to 2,000 d, e, omega, periastron and K free).
Error of k: 2,000 bootstrap resamples of the epochs. k is the number that mass_share.py uses.
"""

import csv
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

import orbit

DATA = Path(__file__).resolve().parent.parent / "data"
P_ECL = 1.279663465


def load():
    with open(DATA / "gaia_dr4_epoch_rv.csv", newline="") as f:
        rows = [r for r in csv.DictReader(f) if r["rv_validity_flag"] == "true"]
    rows.sort(key=lambda r: float(r["obs_time_rv"]))
    t = np.array([float(r["obs_time_rv"]) for r in rows]) - 1802.5
    y = np.array([float(r["radial_velocity"]) for r in rows])
    e = np.array([float(r["radial_velocity_error"]) for r in rows])
    return t, y, e


def wls(a, y, w):
    c, *_ = np.linalg.lstsq(a * w[:, None], y * w, rcond=None)
    r = y - a @ c
    return c, float(((r * w) ** 2).sum()), r


def jitter_fit(a, y, e):
    lo, hi = 0.0, 100.0
    for _ in range(60):
        j = 0.5 * (lo + hi)
        _, chi, _ = wls(a, y, 1 / np.sqrt(e**2 + j**2))
        if chi / (len(y) - a.shape[1]) > 1:
            lo = j
        else:
            hi = j
    c, chi, r = wls(a, y, 1 / np.sqrt(e**2 + hi**2))
    return c, chi, r, hi


def kepler_v(t, p, e, om, tp, k, g):
    nu = orbit.nu_of(t, p, e, tp)
    return g + k * (np.cos(nu + om) + e * np.cos(om))


def k_fit():
    """gamma and k of the light-centre velocity, weighted by the listed errors, and the bootstrap
    sd of k (2,000 resamples)."""
    t, y, e = load()
    n = len(y)
    a = np.vstack([np.ones(n), orbit.v_kms(t)]).T
    c = wls(a, y, 1 / e)[0]
    rng = np.random.default_rng(49)
    ks = []
    for _ in range(2000):
        i = rng.integers(0, n, n)
        ks.append(wls(a[i], y[i], 1 / e[i])[0][1])
    return c[1], float(np.std(ks)), np.percentile(ks, [2.5, 97.5])


def main():
    t, y, e = load()
    n = len(y)
    print("%d valid epochs over %.0f d" % (n, t.max() - t.min()))
    one = np.ones(n)
    v = orbit.v_kms(t)
    ph = 2 * np.pi * t / P_ECL
    res = {}
    for name, a in {"const": one[:, None], "k": np.vstack([one, v]).T,
                    "k_inner": np.vstack([one, v, np.sin(ph), np.cos(ph)]).T,
                    "inner_only": np.vstack([one, np.sin(ph), np.cos(ph)]).T}.items():
        c, chi, r = wls(a, y, 1 / e)
        cj, _, _, jit = jitter_fit(a, y, e)
        res[name] = c
        print("%-10s coef %s  chi2 %.1f (%d dof)  rms %.3f  jitter %.3f  coef with jitter %s" %
              (name, np.round(c, 3).tolist(), chi, n - a.shape[1], np.std(r), jit,
               np.round(cj, 3).tolist()))
    # bootstrap errors of k, without and with a sine at the eclipse period
    rng = np.random.default_rng(49)
    ks, ks_in, amp_in = [], [], []
    for _ in range(2000):
        i = rng.integers(0, n, n)
        ks.append(wls(np.vstack([one[i], v[i]]).T, y[i], 1 / e[i])[0][1])
        c = wls(np.vstack([one[i], v[i], np.sin(ph[i]), np.cos(ph[i])]).T, y[i], 1 / e[i])[0]
        ks_in.append(c[1])
        amp_in.append(np.hypot(c[2], c[3]))
    print("k %+.3f, bootstrap sd %.3f, 95 percent %.2f to %.2f" %
          (res["k"][1], np.std(ks), *np.percentile(ks, [2.5, 97.5])))
    print("k with a sine at the eclipse period %+.3f, bootstrap sd %.3f" %
          (res["k_inner"][1], np.std(ks_in)))
    print("inner sine amplitude %.2f km/s (95 percent of bootstraps below %.2f)" %
          (np.hypot(*res["k_inner"][2:]), np.percentile(amp_in, 95)))
    # the Gaia DR4 SB1 row as published
    row = orbit.gaia_row("SB1")
    sb1 = dict(p=row["period"], e=row["eccentricity"], om=np.radians(row["arg_periastron"]),
               tp=row["t_periastron"] + orbit.J2017_5_BTJD, k=row["semi_amplitude_primary"],
               g=row["center_of_mass_velocity"])
    r = y - kepler_v(t, **sb1)
    print("SB1 row as published (P %.2f d, e %.3f, K %.2f km/s): chi2 %.1f, rms %.2f km/s" %
          (sb1["p"], sb1["e"], sb1["k"], ((r / e) ** 2).sum(), np.std(r)))
    # free Keplerian, period scan: for fixed P, e and periastron time the velocity is linear,
    # g + A cos(nu) + B sin(nu); grid in e (0 to 0.8) and periastron phase (1/36), all
    # combinations solved at once; then a free refinement at the 30 best grid periods
    w = 1 / e
    eg, pg = np.meshgrid(np.arange(0, 0.85, 0.05), np.arange(0, 1, 1 / 36), indexing="ij")
    eg, pg = eg.ravel(), pg.ravel()
    periods = np.unique(np.concatenate([np.exp(np.linspace(np.log(20), np.log(2000), 3000)),
                                        np.arange(270, 300.01, 0.1)]))
    best = []
    for p in periods:
        m = 2 * np.pi * (t[None, :] / p - pg[:, None])
        ee = m.copy()
        for _ in range(40):
            ee = ee - (ee - eg[:, None] * np.sin(ee) - m) / (1 - eg[:, None] * np.cos(ee))
        nu = 2 * np.arctan2(np.sqrt(1 + eg[:, None]) * np.sin(ee / 2),
                            np.sqrt(1 - eg[:, None]) * np.cos(ee / 2))
        a = np.stack([np.broadcast_to(one, nu.shape), np.cos(nu), np.sin(nu)], 2) * w[None, :, None]
        c = np.linalg.solve(np.einsum("kni,knj->kij", a, a),
                            np.einsum("kni,n->ki", a, y * w)[..., None])[..., 0]
        chi = ((y * w - np.einsum("kni,ki->kn", a, c)) ** 2).sum(1)
        i = int(np.argmin(chi))
        kk = np.hypot(c[i, 1], c[i, 2])
        om = np.arctan2(-c[i, 2], c[i, 1])
        best.append((p, chi[i], eg[i], om, pg[i] * p, kk, c[i, 0] - kk * eg[i] * np.cos(om)))
    best = np.array(best)
    for j in np.argsort(best[:, 1])[:30]:
        p = best[j, 0]

        def f(x, p=p):
            return (kepler_v(t, p, x[0], x[1], x[2], x[3], x[4]) - y) / e

        s = least_squares(f, best[j, 2:], bounds=([0, -10, -1e5, 0, -500],
                                                  [0.9, 10, 1e5, 300, 500]))
        if 2 * s.cost < best[j, 1]:
            best[j, 1], best[j, 2:] = 2 * s.cost, s.x
    j = int(np.argmin(best[:, 1]))
    print("free Keplerian, period scan 20 to 2,000 d: best P %.1f d, e %.3f, omega %.1f deg, "
          "K %.2f km/s, gamma %.2f km/s, chi2 %.1f" %
          (best[j, 0], best[j, 2], np.degrees(best[j, 3]) % 360, best[j, 5], best[j, 6], best[j, 1]))
    near = (best[:, 0] > 250) & (best[:, 0] < 320)
    other = ~((best[:, 0] > 240) & (best[:, 0] < 330))
    jo = np.argmin(np.where(other, best[:, 1], np.inf))
    print("  best period outside 240 to 330 d: %.1f d, chi2 %.1f" % (best[jo, 0], best[jo, 1]))
    jn = np.argmin(np.where(near, best[:, 1], np.inf))
    ok = near & (best[:, 1] < best[jn, 1] + 1)
    print("  chi2 + 1 range near 283 d: %.1f to %.1f d" % (best[ok, 0].min(), best[ok, 0].max()))
    print("  omega of the light-centre orbit %.1f deg, of the SB1 row %.1f deg" %
          (np.degrees(orbit.OMEGA), np.degrees(sb1["om"])))


if __name__ == "__main__":
    main()
