#!/usr/bin/env python3
"""V572 Lyr: the TESS eclipse times against the light-travel-time curve of the Gaia DR4 outer orbit.

Model of each eclipse time:  t = T0 + P E + d_S [secondary] + s tau(t),
tau the light time of the Gaia DR4 orbit for the eclipsing pair (s = 1 for a dark third body; on a
sky orbit only |s| counts). One row per eclipse, 418 eclipses in 9 TESS sectors.

1. DR4 elements held, s free. Errors are scaled so that the fit has chi2/dof 1. The fall of chi2
   against a straight ephemeris, s with its error from the scaled covariance, and s with its error
   by a jackknife over the 9 sectors.
2. Attenuation: the elements are held at their DR4 values in fit 1. If the true elements differ from
   them (within the DR4 errors, uncorrelated normal draws), a true s = 1 is fitted as less than 1.
   20,000 simulated time series with truth s = 1 and noise from the scaled errors.
"""

import math

import numpy as np

import v572lib as L


N_DRAWS = 20000


def main():
    d = L.load_minima()
    t = d.t_min.values
    e1 = d.err.values * 86400
    tau0 = L.tau_dr4(t)
    c2t, c, cov, r = L.lin_fit(d, [tau0], e1)
    k = math.sqrt(c2t / (len(d) - 4))
    sig = e1 * k
    c2l, _, _, _ = L.lin_fit(d, [], sig)
    c2t, c, cov, r = L.lin_fit(d, [tau0], sig)
    s, s_err = c[3], math.sqrt(cov[3, 3])
    secs = sorted(d.sector.unique())
    jk = []
    for sc in secs:
        m = d.sector.values != sc
        _, cj, _, _ = L.lin_fit(d[m].reset_index(drop=True), [tau0[m]], sig[m])
        jk.append(cj[3])
    jk = np.array(jk)
    s_jk = math.sqrt((len(jk) - 1) / len(jk) * np.sum((jk - jk.mean()) ** 2))
    print(f"Gaia DR4 outer orbit: P {L.DR4['P']:.3f} d, e {L.DR4['e']:.4f}, a sin i / c {L.ASINI_S:.2f} s")
    print(f"1. {len(d)} eclipses, error scale {k:.2f}: chi2 straight {c2l:.1f}, light time {c2t:.1f}, "
          f"fall {c2l - c2t:.1f}")
    print(f"   s {s:+.3f} +- {s_jk:.3f} (jackknife over sectors); formal error {s_err:.3f} (scaled covariance)")
    print("   leave one sector out: " + ", ".join(f"{a} {b:+.3f}" for a, b in zip(secs, jk)))

    # 2. attenuation of s at the fixed DR4 elements
    rng = np.random.default_rng(4243)
    X0 = np.column_stack([L.line_design(d), tau0])
    pinv = np.linalg.pinv(X0 / sig[:, None])
    ss = []
    for _ in range(N_DRAWS):
        P = L.DR4["P"] + L.DR4["P_err"] * rng.standard_normal()
        e = abs(L.DR4["e"] + L.DR4["e_err"] * rng.standard_normal())
        tp = L.DR4["tp"] + L.DR4["tp_err"] * rng.standard_normal()
        om = L.DR4["om"] + L.DR4["om_err"] * rng.standard_normal()
        truth = L.tau_s(t, P, e, tp, om) + sig * rng.standard_normal(len(t))
        ss.append((pinv @ (truth / sig))[3])
    ss = np.array(ss)
    print(f"2. attenuation: true s 1 gives fitted s {ss.mean():.3f} mean, {np.median(ss):.3f} median, "
          f"16-84% {np.percentile(ss, 16):.3f} to {np.percentile(ss, 84):.3f}; "
          f"share at or below {abs(s):.3f}: {np.mean(ss <= abs(s)):.3f}")


if __name__ == "__main__":
    main()
