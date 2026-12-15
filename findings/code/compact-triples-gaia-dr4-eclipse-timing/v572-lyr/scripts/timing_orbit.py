#!/usr/bin/env python3
"""V572 Lyr: the outer orbit from the TESS eclipse times alone, with its shape free.

A Keplerian light time with period, eccentricity, argument of periastron, time of periastron and
amplitude free (plus offset, slope and secondary offset), fitted to the 418 eclipse times.
Errors per eclipse: the formal error times a factor per sector (at least 1) so that the sector's
residuals about the fit have chi2/dof 1. Errors of the elements: jackknife over the 9 sectors.
The amplitude is compared with a sin i / c of the Gaia DR4 orbit of the light centre: 1 for a dark
third body.
"""

import math

import numpy as np

import v572lib as L


def main():
    d = L.load_minima()
    sig, facs = L.sector_error_factors(d)
    print("sector error factors: " + ", ".join(f"{a} {b:.2f}" for a, b in facs.items()))
    f1 = L.timing_free(d, sig)
    jk = [L.timing_free(d, sig, d.sector.values != sc, start=f1["x"]) for sc in np.unique(d.sector.values)]
    names = ["P", "e", "om", "tp", "amp"]
    err = {}
    for n in names:
        v = np.array([j[n] for j in jk])
        if n == "om":
            v = (v - f1["om"] + 180) % 360 - 180
        err[n] = float(math.sqrt((len(v) - 1) / len(v) * np.sum((v - v.mean()) ** 2)))
    # move tp to the periastron nearest the Gaia one
    tp = f1["tp"] + round((L.DR4["tp"] - f1["tp"]) / f1["P"]) * f1["P"]
    print(f"shape-free fit of {len(d)} eclipse times, chi2 {f1['chi2']:.1f} (errors by jackknife over sectors):")
    print(f"  P {f1['P']:.2f} +- {err['P']:.2f} d, e {f1['e']:.3f} +- {err['e']:.3f}, "
          f"omega of the pair {f1['om']:.1f} +- {err['om']:.1f} deg")
    print(f"  tp BTJD {tp:.1f} (fit {f1['tp']:.1f}) +- {err['tp']:.1f}, amplitude {f1['amp']:.1f} +- {err['amp']:.1f} s")
    print(f"  Gaia a sin i / c {L.ASINI_S:.2f} s; amplitude ratio {f1['amp'] / L.ASINI_S:.3f} +- "
          f"{err['amp'] / L.ASINI_S:.3f}")
    print("  leave one sector out e: " + str([round(j['e'], 3) for j in jk]))
    print("  leave one sector out P: " + str([round(float(j['P']), 2) for j in jk]))


if __name__ == "__main__":
    main()
