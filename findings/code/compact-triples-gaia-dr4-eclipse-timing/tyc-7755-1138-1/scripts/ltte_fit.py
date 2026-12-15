#!/usr/bin/env python3
"""Eclipse times of TYC 7755-1138-1 against the light time of the Gaia DR4 outer orbit.

Data: data/times.csv, the eclipse times measured from TESS pixels in sectors 10, 37, 63, 64, 90,
101 and 111, averaged per sector and minimum (sectors.py). Models (weighted least squares, linear
in the parameters):
  line: offset, offset of the secondary, cycle term;
  ltt:  line + s * light time of the Gaia orbit (orbit.py). On a sky orbit only |s| counts;
        s = 1 is the size the light centre predicts for a dark third body.
Prints s with its formal error and with the error scaled so that chi-square per degree of freedom
is 1, the chi-square fall over the line, the F-test of that fall, the slope of the light time
between sectors 63 and 64, and a scan of the outer period (e, omega and the periastron time kept
as Gaia gives them) that finds the best period near 283 d.
"""

import numpy as np
from scipy import stats

import orbit
from sectors import design, table, wfit

P_ECL = 1.279663465


def fit(g, **kw):
    y, e = g.oc, g.err
    _, chi_line, _, _ = wfit(design(g, False), y, e)
    c, chi_ltt, r, cov = wfit(design(g, True, **kw), y, e)
    return {"s": c[3], "s_err": float(np.sqrt(cov[3, 3])), "chi2_line": chi_line,
            "chi2_ltt": chi_ltt, "fall": chi_line - chi_ltt, "dof_ltt": len(g) - 4, "resid": r}


def main():
    g = table()
    print("sector means (t BTJD, O-C and error in s):")
    for i in range(len(g)):
        print("  %3d %s  t %8.2f  oc %8.2f  err %5.2f  n %2d" %
              (g.sector[i], g.kind[i], g.t[i], g.oc[i], g.err[i], g.n[i]))
    a = fit(g)
    dof = a["dof_ltt"]
    f = a["fall"] / (a["chi2_ltt"] / dof)
    scale = np.sqrt(a["chi2_ltt"] / dof)
    print("\nat the Gaia period %.3f d (OrbitalAlternative row):" % orbit.P)
    print("  s %.4f formal error %.4f, error scaled by %.3f: %.4f" %
          (a["s"], a["s_err"], scale, a["s_err"] * max(1.0, scale)))
    print("  chi2 line %.1f, chi2 light time %.1f (%d dof), fall %.1f, fall / scale^2 %.1f" %
          (a["chi2_line"], a["chi2_ltt"], dof, a["fall"], a["fall"] / scale**2))
    print("  F-test of the fall: F %.1f, p %.2e" % (f, stats.f.sf(f, 1, dof)))
    print("  residuals (s):", " ".join("%d%s %+.1f" % (g.sector[i], g.kind[i], a["resid"][i])
                                       for i in range(len(g))))
    # step between sectors 63 and 64
    t63, t64 = g.t[g.sector == 63].mean(), g.t[g.sector == 64].mean()
    obs = g.oc[g.sector == 64].mean() - g.oc[g.sector == 63].mean()
    step1 = orbit.ltt_s(t64) - orbit.ltt_s(t63)
    print("step 63 to 64 over %.2f d: observed %.1f s, light time at fitted s %.1f s "
          "(%.1f s for s = 1)" % (t64 - t63, obs, a["s"] * step1, step1))
    # period scan, periastron time kept
    scan = np.array([(p, *(lambda r: (r["fall"], r["s"], r["chi2_ltt"]))(fit(g, p=p, tp=orbit.TP)))
                     for p in np.arange(150, 600, 0.1)])
    j = int(np.argmax(scan[:, 1]))
    near = scan[(scan[:, 0] > 250) & (scan[:, 0] < 320)]
    k = int(np.argmin(near[:, 3]))
    ok = near[:, 3] < near[k, 3] + 1
    print("\nperiod scan 150 to 600 d in 0.1 d (e, omega, periastron time as Gaia):")
    print("  largest fall %.1f at P %.1f d, s %.4f" % (scan[j, 1], scan[j, 0], scan[j, 2]))
    print("  best chi2 near 283 d: %.2f at P %.1f d; chi2 + 1 range %.1f to %.1f d" %
          (near[k, 3], near[k, 0], near[ok, 0].min(), near[ok, 0].max()))
    print("  fall at the Gaia period %.1f" %
          scan[np.argmin(np.abs(scan[:, 0] - orbit.P)), 1])


if __name__ == "__main__":
    main()
