#!/usr/bin/env python3
"""Robustness of s: sectors as the unit, and the bias of a fit with the Gaia elements held.

A. Sectors as the independent unit (chunks in one sector share spot noise): jackknife over the 7
   TESS sectors, and a bootstrap that resamples whole sectors (2,000), TESS and TESS + ZTF.
B. Bias of s with the DR4 elements held fixed: simulate times with true s 1.0 and 1.5 on the TESS
   chunk times, Gaussian noise of the scaled errors, the true orbit drawn within the DR4 errors
   (P, e, periastron, omega, a0; independent, the correlations are not used), fitted with the DR4
   elements fixed. 2,000 draws each.
"""

import os

# Small matrices: one BLAS thread is fastest and keeps the sums in the same order on every run.
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"

import numpy as np  # noqa: E402

import orbit_util as ou
from orbit_util import arrays, subset

rng = np.random.default_rng(5053)


def fit_s(x):
    t, d, e, ser, cyc = arrays(x)
    f = ou.scale_errors(t, d, e, ser, cyc)
    return ou.ltte(t, d, e * f, ser, cyc)["s"]


def part_a(tess, ztf):
    print("A. Sectors as the unit")
    sec = np.array([str(int(c)) for c in tess["chunk"]])
    us = list(dict.fromkeys(sec))
    jk = np.array([fit_s(subset(tess, sec != s)) for s in us])
    sj = np.sqrt((len(jk) - 1) / len(jk) * np.sum((jk - jk.mean()) ** 2))
    s0 = fit_s(tess)
    print(f"  TESS: s {s0:+.3f}; jackknife over {len(us)} sectors {sj:.3f}; s / error {abs(s0) / sj:.1f}")
    zyr = np.floor(2014 + (ztf["t_mid"] + 2457000 - 2456658.5) / 365.25).astype(int).astype(str)
    both = ou.stack(tess, ztf)
    both["unit"] = np.concatenate([sec, np.array(["Z" + y for y in zyr])])
    t_only = dict(tess, unit=sec)
    for lab, x in (("TESS", t_only), ("TESS + ZTF (ZTF by year)", both)):
        units = np.array(list(dict.fromkeys(x["unit"])))
        bs = []
        for _ in range(2000):
            pick = rng.choice(units, len(units))
            sub = ou.stack(*[subset(x, x["unit"] == u) for u in pick])
            if len(np.unique(sub["series"])) < len(np.unique(x["series"])) or len(np.unique(sub["cycle"])) < 4:
                continue
            try:
                bs.append(fit_s(sub))
            except np.linalg.LinAlgError:
                continue
        bs = np.array(bs)
        lo, med, hi = np.percentile(bs, [2.5, 50, 97.5])
        print(f"  {lab}: sector bootstrap ({len(bs)} usable) median {med:+.3f}, 95% {lo:+.3f} to "
              f"{hi:+.3f}; fraction with |s| < 0.4: {np.mean(np.abs(bs) < 0.4):.4f}, with s > 0: "
              f"{np.mean(bs > 0):.4f}", flush=True)


def part_b(tess):
    print("B. Bias of s with the DR4 elements fixed (true orbit drawn within the DR4 errors)")
    t, d, e, ser, cyc = arrays(tess)
    f = ou.scale_errors(t, d, e, ser, cyc)
    sig = e * f
    for s_true in (1.0, 1.5):
        out = []
        for _ in range(2000):
            p = ou.P_OUT + rng.normal() * ou.P_ERR
            ecc = np.clip(ou.E_OUT + rng.normal() * ou.E_ERR, 0, 0.9)
            tp = ou.TP + rng.normal() * ou.TP_ERR
            om = ou.OMEGA + rng.normal() * ou.OM_ERR
            asini = ou.ASINI_AU * (1 + rng.normal() * ou.A0_ERR / ou.A0_MAS)
            y = s_true * ou.tau_s(t, tp=tp, p=p, e=ecc, om=om, asini=asini) + rng.normal(size=len(t)) * sig
            y = y + 30 * rng.normal() + 20 * rng.normal() * (cyc - cyc.mean()) / np.ptp(cyc)
            out.append(ou.ltte(t, y, sig, ser, cyc)["s"])
        out = np.array(out)
        print(f"  true s {s_true}: fitted median {np.median(out):.3f}, mean {out.mean():.3f}, 16-84% "
              f"{np.percentile(out, 16):.3f} to {np.percentile(out, 84):.3f}", flush=True)


def main():
    tess = ou.load_chunks("tess_chunks.csv", "TESS")
    ztf = ou.load_chunks("ztf_chunks.csv", "ZTF")
    part_a(tess, ztf)
    part_b(tess)


if __name__ == "__main__":
    main()
