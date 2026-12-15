#!/usr/bin/env python3
"""Light time in all ZTF points of the target at once (no chunks).

Chunks of P_out / 8 keep only 2018 to 2020: from 2021 ZTF has about 80 points a year per filter.
Here every point counts. Data: data/ztf_target_lightcurve.csv (ZTF light-curve service, catflags 0,
magerr < 0.2, the target's own ZTF objects, times already in BTJD at the barycentre). Points
within 0.15 in phase of either minimum. Per filter a Fourier template (K = min(20, n / 10)
harmonics) and per-object offsets, fitted to those points; then the templates are held and
(c0, c1, s) found by non-linear least squares of m - T(phase(t - c0 - c1 n - s tau)); two passes,
the templates refitted at the shifted times after the first. Errors: magerr times a per-filter
scale for chi2 per dof 1 at the line; points beyond 5 sigma dropped. Fall = chi2(line) -
chi2(line + s tau), both at the held templates. s error: formal, block bootstrap over P_out / 8
windows (300), 2018 to 2020 and 2021 to 2025 apart; phase control of 300 shifted periastron times.
"""

import os

# Small matrices: one BLAS thread is fastest and keeps the sums in the same order on every run.
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"

import numpy as np  # noqa: E402
from scipy.optimize import least_squares  # noqa: E402

import orbit_util as ou  # noqa: E402

rng = np.random.default_rng(5056)


def phase(t, p=ou.P_ECL, t0=ou.T0_ECL):
    return ((t - t0) / p) % 1.0


def prep():
    z = ou.read_csv("ztf_target_lightcurve.csv")
    o = np.argsort(z["btjd"], kind="stable")
    z = {k: v[o] for k, v in z.items()}
    ph = phase(z["btjd"])
    win = (np.minimum(ph, 1 - ph) < 0.15) | (np.abs(ph - 0.5003) < 0.15)
    return {k: v[win] for k, v in z.items()}


class Data:
    def __init__(self, d):
        self.t, self.m = d["btjd"], d["mag"]
        self.err = d["magerr"].copy()
        self.oid_u, self.oid = np.unique(d["oid"], return_inverse=True)
        self.f_u, self.filt = np.unique(d["filtercode"], return_inverse=True)
        n = (self.t - ou.T0_ECL) / ou.P_ECL
        self.n = (n - n.mean()) / np.ptp(n)
        self.kf = [min(20, int(np.sum(self.filt == f) / 10)) for f in range(len(self.f_u))]

    def sub(self, k):
        c = object.__new__(Data)
        for a in ("t", "m", "err", "oid", "filt", "n"):
            setattr(c, a, getattr(self, a)[k])
        c.oid_u, c.f_u, c.kf = self.oid_u, self.f_u, self.kf
        return c


def fit_templates(D, dt):
    ph = phase(D.t - dt / 86400)
    tpl = []
    w = 1 / D.err
    for f in range(len(D.f_u)):
        k = D.filt == f
        a = np.column_stack([ou.basis(ph[k], D.kf[f]), np.eye(len(D.oid_u))[D.oid[k]][:, 1:]])
        cf, *_ = np.linalg.lstsq(a * w[k, None], D.m[k] * w[k], rcond=None)
        tpl.append(cf)
    return tpl


def model(D, tpl, dt):
    ph = phase(D.t - dt / 86400)
    out = np.empty(D.t.size)
    for f in range(len(D.f_u)):
        k = D.filt == f
        a = np.column_stack([ou.basis(ph[k], D.kf[f]), np.eye(len(D.oid_u))[D.oid[k]][:, 1:]])
        out[k] = a @ tpl[f]
    return out


def fit(D, tpl, tau, with_s=True, x0=(0.0, 0.0, 0.0)):
    def res(p):
        dt = p[0] + p[1] * D.n + (p[2] * tau if with_s else 0)
        return (D.m - model(D, tpl, dt)) / D.err

    r = least_squares(res, np.array(x0[:3] if with_s else x0[:2]), x_scale=[10, 10, 0.5][:3 if with_s else 2],
                      diff_step=1e-3)
    cov = np.linalg.pinv(r.jac.T @ r.jac)
    return r.x, np.sqrt(np.diag(cov)), 2 * r.cost


def run(D, tpl, tau):
    p1, e1, c1 = fit(D, tpl, tau, True, (0, 0, -1.4))
    p0, _, c0 = fit(D, tpl, tau, False)
    return p1[2], e1[2], c0 - c1


def main():
    D = Data(prep())
    npts = D.t.size
    tau = ou.tau_s(D.t)
    for _ in range(2):
        tpl = fit_templates(D, np.zeros(D.t.size))
        z = (D.m - model(D, tpl, np.zeros(D.t.size))) / D.err
        for f in range(len(D.f_u)):
            k = D.filt == f
            D.err[k] *= np.sqrt(np.sum(z[k] ** 2) / (k.sum() - 2 * D.kf[f] - len(D.oid_u)))
    tpl = fit_templates(D, np.zeros(D.t.size))
    z = (D.m - model(D, tpl, np.zeros(D.t.size))) / D.err
    keep = np.abs(z) < 5
    D = D.sub(keep)
    tau = tau[keep]
    print(f"ZTF points within 0.15 in phase of a minimum: {npts}, kept {keep.sum()}; "
          + ", ".join(f"{f} {np.sum(D.filt == i)} (K {D.kf[i]})" for i, f in enumerate(D.f_u)), flush=True)
    p, e, _ = fit(D, tpl, tau, True, (0, 0, -1.4))
    tpl = fit_templates(D, p[0] + p[1] * D.n + p[2] * tau)
    s, se, fall = run(D, tpl, tau)
    print(f"all ZTF points: s {s:+.3f} +- {se:.3f} (formal), fall {fall:.1f}, N {D.t.size}", flush=True)
    blk = np.floor((D.t - D.t.min()) / (ou.P_OUT / 8)).astype(int)
    ub = np.unique(blk)
    bs = []
    for _ in range(300):
        pick = rng.choice(ub, ub.size)
        idx = np.concatenate([np.flatnonzero(blk == b) for b in pick])
        bs.append(run(D.sub(idx), tpl, tau[idx])[0])
    bs = np.array(bs)
    print(f"block bootstrap over {ub.size} windows of P_out/8 (300): s sd {np.std(bs):.3f}, median "
          f"{np.median(bs):+.3f}, fraction with s >= 0 {np.mean(bs >= 0):.3f}", flush=True)
    for lab, k in (("2018 to 2020", D.t < 2215), ("2021 to 2025", D.t >= 2215)):
        idx = np.flatnonzero(k)
        ss, sse, ff = run(D.sub(idx), tpl, tau[idx])
        bl = np.unique(blk[idx])
        kb = []
        for _ in range(300):
            pick = rng.choice(bl, bl.size)
            ii = np.concatenate([np.flatnonzero((blk == b) & k) for b in pick])
            kb.append(run(D.sub(ii), tpl, tau[ii])[0])
        print(f"  {lab}: N {idx.size}, {bl.size} windows, s {ss:+.3f} +- {sse:.3f} (formal), block "
              f"bootstrap {np.std(kb):.3f}, fall {ff:.1f}", flush=True)
    hits, falls = 0, []
    for _ in range(300):
        uu = rng.uniform(0.15, 0.35)
        tp = ou.TP + (uu if rng.random() < 0.5 else 1 - uu) * ou.P_OUT
        ss, _, ff = run(D, tpl, ou.tau_s(D.t, tp=tp))
        falls.append(ff)
        hits += ff >= fall and 0.4 <= abs(ss) <= 11
    print(f"phase control, 300 shifted periastron times: {hits} as large; median fall "
          f"{np.median(falls):.1f}, 99th percentile {np.percentile(falls, 99):.1f}")


if __name__ == "__main__":
    main()
