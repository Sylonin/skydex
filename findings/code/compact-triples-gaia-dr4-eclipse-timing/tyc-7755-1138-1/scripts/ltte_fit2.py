#!/usr/bin/env python3
"""Further checks of the eclipse times against the Gaia light time (see ltte_fit.py).

For the Gaia period and for the best scan period 282.6 d (periastron time kept):
1. s with the error scaled so that chi-square per degree of freedom is 1 (F-test as in
   ltte_fit.py), for all sectors, with each sector left out, and without sectors 63 and 64
   together.
2. Phase control: 2,000 periastron times shifted by 0.15 to 0.35 or 0.65 to 0.85 of the period;
   share with a fall as large as the real one and 0.4 <= |s| <= 11. Jackknife over sectors.
   Primary minus secondary against the light time (k; half k is the share of the signal that
   moves the two minima apart). The fall over a cubic in cycle number. Falls are given at the
   measured errors and divided by the fitted scale squared.
3. The dynamical delay of a coplanar third body (Borkovits et al. 2016 eq. 12 reduced to the
   coplanar case): A_dyn (nu - M + e sin nu), A_dyn = (1 / 2 pi) (m_C / M) (P1^2 / P2)
   (1 - e^2)^-1.5, with m_C / M = 0.431 (the Gaia DR4 nss_masses split), as a fixed term and as a
   free column; effect on s.
"""

import numpy as np
from scipy import stats

import orbit
from ltte_fit import P_ECL
from sectors import design, table, wfit

P1 = P_ECL


def fit_s(g, extra=None, fixed=None, **kw):
    y, e = g.oc, g.err
    if fixed is not None:
        y = y - fixed
    a1 = design(g, False)
    a2 = design(g, True, **kw)
    if extra is not None:
        a1 = np.hstack([a1, extra])
        a2 = np.hstack([a2, extra])
    _, chi1, _, _ = wfit(a1, y, e)
    c2, chi2, _, cov = wfit(a2, y, e)
    dof = len(y) - a2.shape[1]
    sc2 = max(1.0, chi2 / dof)
    return {"s": c2[3], "s_err_scaled": float(np.sqrt(cov[3, 3] * sc2)), "fall": chi1 - chi2,
            "chi2": chi2, "dof": dof, "fall_over_scale2": (chi1 - chi2) / sc2,
            "F_p": float(stats.f.sf((chi1 - chi2) / (chi2 / dof), 1, dof))}


def dyn(t, p=orbit.P, e=orbit.E, tp=orbit.TP, frac=0.431):
    nu = orbit.nu_of(t, p, e, tp)
    m = np.angle(np.exp(1j * 2 * np.pi * (t - tp) / p))
    x = np.angle(np.exp(1j * (nu - m)))
    amp = frac * P1**2 / p / (2 * np.pi) * (1 - e**2) ** -1.5 * 86400
    return amp * (x + e * np.sin(nu)), amp


def show(label, r):
    print("  %-22s s %+.3f +- %.3f  fall %8.1f  fall/scale^2 %8.1f  F p %.2e  chi2 %.1f (%d dof)" %
          (label, r["s"], r["s_err_scaled"], r["fall"], r["fall_over_scale2"], r["F_p"],
           r["chi2"], r["dof"]))


def main():
    g = table()
    ep = g.epoch
    for label, kw in (("Gaia period", {}), ("period 282.6 d", {"p": 282.6})):
        p = kw.get("p", orbit.P)
        print("==", label, "(%.3f d)" % p)
        r_all = fit_s(g, **kw)
        show("all sectors", r_all)
        show("without 63 and 64", fit_s(g.where(~np.isin(g.sector, [63, 64])), **kw))
        loo = {int(s): fit_s(g.where(g.sector != s), **kw) for s in sorted(set(g.sector))}
        for s, v in loo.items():
            show("without %d" % s, v)
        sv = np.array([v["s"] for v in loo.values()])
        print("  jackknife sd of s %.3f" % np.sqrt((len(sv) - 1) / len(sv) * np.sum((sv - sv.mean())**2)))
        show("over a cubic in cycle", fit_s(g, extra=np.vstack([(ep / 1000)**2, (ep / 1000)**3]).T,
                                            **kw))
        rng = np.random.default_rng(2049)
        shifts = np.concatenate([rng.uniform(0.15, 0.35, 1000), rng.uniform(0.65, 0.85, 1000)])
        hits = 0
        for sh in shifts:
            c = fit_s(g, p=p, tp=orbit.TP + sh * p)
            if c["fall"] >= r_all["fall"] and 0.4 <= abs(c["s"]) <= 11:
                hits += 1
        best = max(fit_s(g, p=p, tp=orbit.TP + sh * p)["fall"] for sh in shifts[::20])
        print("  phase control: %d of %d shifted orbits fall as much; best fall of 100 shifts %.1f" %
              (hits, len(shifts), best))
        pp, ss = g.kind == "p", g.kind == "s"
        d, de, tt = g.oc[pp] - g.oc[ss], np.hypot(g.err[pp], g.err[ss]), g.t[pp]
        a = np.vstack([np.ones_like(tt), g.epoch[pp], orbit.ltt_s(tt, **kw)]).T
        c, chi, _, cov = wfit(a, d, de)
        sc2 = max(1.0, chi / (len(d) - 3))
        print("  primary minus secondary: k %+.3f +- %.3f (half k %+.3f), chi2 %.2f (%d dof)" %
              (c[2], np.sqrt(cov[2, 2] * sc2), c[2] / 2, chi, len(d) - 3))
        dd, amp = dyn(g.t, p=p)
        peak = np.max(np.abs(dyn(np.linspace(0, p, 400), p=p)[0]))
        print("  dynamical delay: amplitude %.1f s, peak %.1f s" % (amp, peak))
        show("with it fixed", fit_s(g, fixed=dd, **kw))
        show("with it free", fit_s(g, extra=dd[:, None], **kw))


if __name__ == "__main__":
    main()
