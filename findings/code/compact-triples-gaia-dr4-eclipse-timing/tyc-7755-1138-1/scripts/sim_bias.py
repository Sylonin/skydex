#!/usr/bin/env python3
"""Is s from a fit with the Gaia orbit's shape and phase held fixed biased, and how wide is it?

Simulation on the sector times (same cycles and errors as ltte_fit.py): the true light time is
s_true times the light time of an orbit with P, e, omega and periastron time drawn from their DR4
errors (OrbitalAlternative row, independent normal draws), plus a line and noise of the measured
errors times 1.33 (the error scale of the fit at 282.6 d). It is fitted with the nominal elements
fixed, as ltte_fit.py does. 4,000 draws for s_true = -2.03 (the value the Gaia DR4 masses give)
and for s_true = 1. Prints the fitted over true ratio and the spread it implies on s.
"""

import numpy as np

import orbit
from sectors import design, table, wfit


def main():
    g = table()
    t, e = g.t, g.err
    a = design(g, True)
    rng = np.random.default_rng(4903)
    for s_true in (-2.03, 1.0):
        ratio = []
        for _ in range(4000):
            kw = dict(p=rng.normal(orbit.P, orbit.ERR["p"]),
                      e=float(np.clip(rng.normal(orbit.E, orbit.ERR["e"]), 0, 0.9)),
                      om=rng.normal(orbit.OMEGA, np.radians(orbit.ERR["omega_deg"])),
                      tp=rng.normal(orbit.TP, orbit.ERR["tp"]))
            y = s_true * orbit.ltt_s(t, **kw) + 30 + 0.002 * g.epoch + rng.normal(0, 1.33 * e)
            ratio.append(wfit(a, y, e)[0][3] / s_true)
        r = np.array(ratio)
        p16, p84 = np.percentile(r, [16, 84])
        print("s_true %+.2f: fitted / true  median %.3f, mean %.3f, 16 to 84 percent %.3f to %.3f"
              % (s_true, np.median(r), r.mean(), p16, p84))
        hw = (p84 - p16) / 2
        print("   half width of the 16 to 84 percent range: %.2f of s, that is %.2f at |s| 2.03 "
              "and %.2f at |s| 2.17" % (hw, hw * 2.03, hw * 2.17))


if __name__ == "__main__":
    main()
