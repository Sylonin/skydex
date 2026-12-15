#!/usr/bin/env python3
"""Mass share of the bright third star from k and s.

The light centre of Gaia moves with the bright star C. k is the factor between the Gaia velocity
orbit of the lines and the light-centre velocity for s = 1 (rv.py), s the factor of the light
time of the eclipsing pair (ltte_fit2.py). The pair moves against the lines, so k / s =
-(1 - f) / f for lines of C with mass fraction f, that is f = 1 / (1 + |k / s|). Compared with
the mass share of the Gaia DR4 nss_masses row, m1 / (m1 + m2).
"""

import csv

import numpy as np

import orbit
from ltte_fit2 import fit_s
from rv import DATA, k_fit
from sectors import table


def main():
    k, k_sd, _ = k_fit()
    print("k %+.3f +- %.3f (bootstrap)" % (k, k_sd))
    g = table()
    for label, kw in (("Gaia period %.3f d" % orbit.P, {}), ("period 282.6 d", {"p": 282.6})):
        s = fit_s(g, **kw)["s"]
        print("%s: s %+.3f, k / s %+.3f, mass share f = 1 / (1 + |k / s|) = %.3f" %
              (label, s, k / s, 1 / (1 + abs(k / s))))
    with open(DATA / "gaia_dr4_nss_masses.csv", newline="") as f:
        m = next(csv.DictReader(f))
    m1, m2 = float(m["m1"]), float(m["m2"])
    print("Gaia nss_masses: m1 %.3f, m2 %.3f, m1 / (m1 + m2) = %.3f" % (m1, m2, m1 / (m1 + m2)))
    # the same with the error of k and of s drawn (s error from ltte_fit2: scaled formal error)
    rng = np.random.default_rng(7)
    for label, kw in (("Gaia period", {}), ("period 282.6 d", {"p": 282.6})):
        r = fit_s(g, **kw)
        f = 1 / (1 + np.abs(rng.normal(k, k_sd, 20000) / rng.normal(r["s"], r["s_err_scaled"], 20000)))
        print("  %s: f 16 to 84 percent %.3f to %.3f" % (label, *np.percentile(f, [16, 84])))


if __name__ == "__main__":
    main()
