#!/usr/bin/env python3
"""The light-time ratio s that Gaia DR4 alone predicts, without the eclipse times.

nss_masses (data/gaia_dr4_nss_masses.csv): m1 the luminous star the Gaia orbit belongs to, m2 the
companion, fluxratio the companion's G flux over m1's. If the eclipsing pair is the companion (m2)
and the single star C is m1, the pair's orbit about the centre of mass is a_AB = a_rel m1 /
(m1 + m2), a_rel from Kepler's law with the Gaia period. The light-centre orbit is a0 / parallax
(DR4 Orbital row). s = -(a_AB / a_photo) when the light centre moves with C, that is when the pair
moves against it (light share b of C above its mass fraction f). Also the reverse assignment (the
pair is m1), the expected light-centre shift gamma = 1 - s, and the light share b = 1 / (1 +
fluxratio). Monte Carlo over the nss_masses lower and upper values read as 16 and 84 percent
points (asymmetric normal); period, a0 and parallax from the Orbital row with their errors.
"""

import csv
from pathlib import Path

import numpy as np

import orbit

DATA = Path(__file__).resolve().parent.parent / "data"


def draw(rng, mid, lo, hi, n):
    z = rng.normal(0, 1, n)
    return np.where(z < 0, mid + z * (mid - lo), mid + z * (hi - mid))


def main():
    with open(DATA / "gaia_dr4_nss_masses.csv", newline="") as f:
        m = next(csv.DictReader(f))
    m = {k: float(v) for k, v in m.items() if k in (
        "m1", "m1_lower", "m1_upper", "m2", "m2_lower", "m2_upper", "fluxratio",
        "fluxratio_lower", "fluxratio_upper")}
    o = orbit.gaia_row("Orbital")
    rng = np.random.default_rng(1)
    n = 100000
    m1 = draw(rng, m["m1"], m["m1_lower"], m["m1_upper"], n)
    m2 = draw(rng, m["m2"], m["m2_lower"], m["m2_upper"], n)
    fr = draw(rng, m["fluxratio"], m["fluxratio_lower"], m["fluxratio_upper"], n)
    p_yr = rng.normal(o["period"], o["period_error"], n) / 365.25
    a0 = rng.normal(o["semi_major_axis"], o["semi_major_axis_error"], n)
    plx = rng.normal(o["parallax"], o["parallax_error"], n)
    a_rel = ((m1 + m2) * p_yr**2) ** (1 / 3)
    a_ph = a0 / plx
    print("nss_masses: m1 %.3f, m2 %.3f solar masses, flux ratio %.3f" %
          (m["m1"], m["m2"], m["fluxratio"]))
    print("Orbital row: a0 %.4f mas, parallax %.4f mas, P %.3f d" %
          (o["semi_major_axis"], o["parallax"], o["period"]))
    for label, share in (("pair is m2 (the single star C is m1)", m1 / (m1 + m2)),
                         ("pair is m1", m2 / (m1 + m2))):
        s_abs = a_rel * share / a_ph
        lo, hi = np.percentile(s_abs, [16, 84])
        print("%s: |s| median %.3f, 16 to 84 percent %.3f to %.3f" %
              (label, np.median(s_abs), lo, hi))
    b = 1 / (1 + fr)
    f = m1 / (m1 + m2)
    print("pair is m2: light share of C b %.3f, mass share f %.3f" % (np.median(b), np.median(f)))
    print("  a_rel %.3f au, a_pair %.3f au, light centre a0 / parallax %.4f au" %
          (np.median(a_rel), np.median(a_rel * f), np.median(a_ph)))
    print("  signed s %.3f (b above f, so s is negative), expected gamma %.2f" %
          (np.median(-a_rel * f / a_ph), np.median(b / (b - f))))


if __name__ == "__main__":
    main()
