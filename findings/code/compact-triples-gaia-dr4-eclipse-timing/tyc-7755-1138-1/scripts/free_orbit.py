#!/usr/bin/env python3
"""An outer orbit fitted to the eclipse times alone, against the Gaia orbit.

Light time of a Keplerian orbit: amp [sin(omega) (cos E - e) + cos(omega) sqrt(1 - e^2) sin E]
(amp = a_AB sin i / c), linear in amp sin(omega) and amp cos(omega) for fixed P, e and periastron
time. Grid: P 200 to 400 d in 0.1 d, e 0 to 0.70 in 0.02, periastron phase in 1/96; with the line
(offset, secondary offset, cycle term) all linear. The 14 sector means of data/times.csv with
their measured errors. Ranges: grid points within chi2_min + scale^2 (scale^2 = chi2_min / dof,
dof 14 - 8 = 6), a rough one-sigma profile. amp / 122.28 s (the light time of the Gaia
light-centre orbit) is |s| with the shape free.
"""

import numpy as np

import orbit
from sectors import table


def main():
    g = table()
    t, y, e = g.t, g.oc, g.err
    w = 1 / e
    base = np.vstack([np.ones(len(g)), (g.kind == "s").astype(float), g.epoch]).T
    phases = np.arange(0, 1, 1 / 96)
    eccs = np.arange(0, 0.701, 0.02)
    best = []
    for p in np.arange(200, 400.05, 0.1):
        # all eccentricities and periastron phases of this period at once: shape (e, phase, time)
        m = 2 * np.pi * ((t[None, None, :] - orbit.TP) / p - phases[None, :, None])
        ecc = eccs[:, None, None]
        ee = m.copy()
        for _ in range(15):
            ee = ee - (ee - ecc * np.sin(ee) - m) / (1 - ecc * np.cos(ee))
        x = np.cos(ee) - ecc
        yy = np.sqrt(1 - ecc**2) * np.sin(ee)
        a = np.concatenate([np.broadcast_to(base, (len(eccs), len(phases)) + base.shape),
                            x[..., None], yy[..., None]], axis=3) * w[None, None, :, None]
        ata = np.einsum("jkni,jknl->jkil", a, a)
        atb = np.einsum("jkni,n->jki", a, y * w)
        c = np.linalg.solve(ata, atb[..., None])[..., 0]
        r = y * w - np.einsum("jkni,jki->jkn", a, c)
        chi = (r**2).sum(2)
        best.append(np.column_stack([np.full(chi.size, p), np.repeat(eccs, len(phases)),
                                     np.tile(phases, len(eccs)), chi.ravel(),
                                     c[..., 3].ravel(), c[..., 4].ravel()]))
    b = np.concatenate(best)
    j = int(np.argmin(b[:, 3]))
    dof = len(y) - 8
    sc2 = max(1.0, b[j, 3] / dof)
    amp = np.hypot(b[:, 4], b[:, 5])
    om = np.degrees(np.arctan2(b[:, 4], b[:, 5])) % 360
    ok = b[:, 3] <= b[j, 3] + sc2
    unit = orbit.ASINI_AU * orbit.AU_S
    print("free outer orbit on the 14 sector means (6 dof), grid edge e = 0.70:")
    print("  best P %.1f d, e %.2f, omega %.1f deg, amp %.1f s (|s| %.2f), chi2 %.2f, scale %.2f" %
          (b[j, 0], b[j, 1], om[j], amp[j], amp[j] / unit, b[j, 3], np.sqrt(sc2)))
    print("  within chi2_min + scale^2 (%d grid points):" % ok.sum())
    print("    P %.1f to %.1f d" % (b[ok, 0].min(), b[ok, 0].max()))
    print("    e %.2f to %.2f" % (b[ok, 1].min(), b[ok, 1].max()))
    d_om = (om[ok] - om[j] + 180) % 360 - 180
    print("    omega %.0f to %.0f deg" % (om[j] + d_om.min(), om[j] + d_om.max()))
    print("    |s| %.2f to %.2f" % (amp[ok].min() / unit, amp[ok].max() / unit))
    print("  Gaia orbit: P %.1f d, e %.3f, omega %.1f deg, light time for s = 1 %.2f s" %
          (orbit.P, orbit.E, np.degrees(orbit.OMEGA), unit))


if __name__ == "__main__":
    main()
