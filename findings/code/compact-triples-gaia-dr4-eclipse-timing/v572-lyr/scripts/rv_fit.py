#!/usr/bin/env python3
"""V572 Lyr: do the Gaia DR4 double-lined epoch velocities move with the outer orbit?

Input: data/gaia_dr4_epoch_rv_double.csv, 18 transits with a velocity for each star
(RvsEpochParametersDouble). obs_time_rv is barycentric, in days from J2010.0 (TCB): BTJD = obs_time_rv - 1802.5.

Model (linear): v1 = g1 + k v_out(t) + a1 sin(2 pi phi) + b1 cos(2 pi phi)
                v2 = g2 + k v_out(t) + a2 sin(2 pi phi) + b2 cos(2 pi phi)
phi the inner phase from the TESS ephemeris, v_out the line-of-sight velocity of the eclipsing pair,
c d tau / dt, on a given outer orbit. The components are assigned per epoch by the sign the inner orbit
predicts (swaps are counted). A jitter per star in quadrature gives chi2/dof 1. Error of k: covariance
and 2,000 bootstrap draws of epochs.

Outer orbits tried:
 A. the Gaia DR4 orbit of the light centre at s = 1 (the sign along the line of sight is not known,
    so k = +1 or -1 for the pair);
 B. the shape-free fit of the eclipse times (timing_orbit.py): there the sign is known, and k = +1 if
    the velocities follow the same body as the eclipse times.
Also listed: the centre-of-mass velocity of each epoch against both curves.
"""

import math

import numpy as np
import pandas as pd

import v572lib as L

AU_KM = 1.495978707e8


def kepE(t, P, e, tp):
    m = 2 * np.pi * (((np.asarray(t) - tp) / P) % 1.0)
    E = m + e * np.sin(m)
    for _ in range(50):
        E = E - (E - e * np.sin(E) - m) / (1 - e * np.cos(E))
    return E


def v_out(t, P, e, tp, om_deg, asini_au):
    """d z / dt in km/s, z = a sin i (X sin w + Y cos w)."""
    E = kepE(t, P, e, tp)
    n = 2 * np.pi / (P * 86400)
    w = math.radians(om_deg)
    dEdt = n / (1 - e * np.cos(E))
    return asini_au * AU_KM * dEdt * (-np.sin(E) * math.sin(w) + math.sqrt(1 - e * e) * np.cos(E) * math.cos(w))


def main():
    t = pd.read_csv(L.DATA / "gaia_dr4_epoch_rv_double.csv")
    ok = t.rv_validity_flag_primary & t.rv_validity_flag_secondary
    t = t[ok].reset_index(drop=True)
    btjd = t.obs_time_rv.values - 1802.5
    Pin, T0 = L.ephemeris(L.load_minima())
    phi = ((btjd - T0) / Pin) % 1.0
    v1, v2 = t.radial_velocity_primary.values, t.radial_velocity_secondary.values
    e1, e2 = t.radial_velocity_primary_error.values, t.radial_velocity_secondary_error.values
    sn = np.sin(2 * np.pi * phi)
    # a is the star with the sign of -sin(2 pi phi) relative to the other; the free amplitudes decide the rest
    swap = np.sign(v1 - v2) != np.sign(-sn)
    va, vb = np.where(swap, v2, v1), np.where(swap, v1, v2)
    ea, eb = np.where(swap, e2, e1), np.where(swap, e1, e2)
    print(f"{len(t)} epochs, BTJD {btjd.min():.1f} to {btjd.max():.1f}; components swapped at {int(swap.sum())}")

    d = L.load_minima()
    sig_t, _ = L.sector_error_factors(d)
    tf = L.timing_free(d, sig_t)
    G = L.DR4
    asini_dr4 = G["a0"] / G["plx"] * math.sin(math.radians(G["inc"]))
    orbits = {
        "A_dr4_s1": v_out(btjd, G["P"], G["e"], G["tp"], G["om"], asini_dr4),
        "B_timing_free": v_out(btjd, tf["P"], tf["e"], tf["tp"], tf["om"], tf["amp"] / L.AU_S),
    }
    y = np.concatenate([va, vb])
    n = len(t)
    cs, cc = np.cos(2 * np.pi * phi), sn
    Z, O = np.zeros(n), np.ones(n)
    base = np.column_stack([np.r_[O, Z], np.r_[Z, O], np.r_[cc, Z], np.r_[cs, Z], np.r_[Z, cc], np.r_[Z, cs]])

    def fit(X, sig):
        A, b = X / sig[:, None], y / sig
        c, *_ = np.linalg.lstsq(A, b, rcond=None)
        r = b - A @ c
        return float(r @ r), c, np.linalg.inv(A.T @ A)

    def jit_for(X):
        ja = jb = 0.0
        for _ in range(30):
            sig = np.r_[np.hypot(ea, ja), np.hypot(eb, jb)]
            _, c, _ = fit(X, sig)
            r = y - X @ c
            dof_each = n - X.shape[1] / 2
            ja = math.sqrt(max(0.0, np.sum(r[:n] ** 2 - ea**2) / dof_each))
            jb = math.sqrt(max(0.0, np.sum(r[n:] ** 2 - eb**2) / dof_each))
        return ja, jb

    rng = np.random.default_rng(4244)
    for name, vo in orbits.items():
        X = np.column_stack([base, np.r_[vo, vo]])
        ja, jb = jit_for(X)
        sig = np.r_[np.hypot(ea, ja), np.hypot(eb, jb)]
        c2, c, cov = fit(X, sig)
        c2b, _, _ = fit(base, sig)
        kb = []
        for _ in range(2000):
            i = rng.integers(0, n, n)
            ii = np.r_[i, i + n]
            cb, *_ = np.linalg.lstsq(X[ii] / sig[ii, None], y[ii] / sig[ii], rcond=None)
            kb.append(cb[-1])
        kb = np.array(kb)
        print(f"{name}: k {c[-1]:+.3f} +- {math.sqrt(cov[-1, -1]):.3f} formal, +- {kb.std():.3f} bootstrap; "
              f"chi2 {c2:.1f} vs {c2b:.1f} without (gain {c2b - c2:.1f}); jitter {ja:.2f}, {jb:.2f} km/s; "
              f"K {math.hypot(c[2], c[3]):.1f}, {math.hypot(c[4], c[5]):.1f} km/s; "
              f"gamma {c[0]:.1f}, {c[1]:.1f}; v_out half range {np.ptp(vo) / 2:.2f} km/s")
    # centre-of-mass velocity of each epoch with the inner orbit of the base fit
    vb_ = orbits["B_timing_free"]
    XB = np.column_stack([base, np.r_[vb_, vb_]])
    ja, jb = jit_for(XB)
    sig = np.r_[np.hypot(ea, ja), np.hypot(eb, jb)]
    _, c, _ = fit(XB, sig)
    ra = va - (c[2] * cc + c[3] * cs)
    rb = vb - (c[4] * cc + c[5] * cs)
    wa, wb = 1 / sig[:n] ** 2, 1 / sig[n:] ** 2
    vcm = (wa * (ra - c[0]) + wb * (rb - c[1])) / (wa + wb)
    ecm = 1 / np.sqrt(wa + wb)
    for i in np.argsort(btjd):
        print(f"  BTJD {btjd[i]:7.1f}  phi {phi[i]:.3f}  v_cm {vcm[i]:+6.2f} +- {ecm[i]:.2f}   "
              f"DR4 {orbits['A_dr4_s1'][i]:+6.2f}   timing {orbits['B_timing_free'][i]:+6.2f}")


if __name__ == "__main__":
    main()
