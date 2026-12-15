"""The Gaia DR4 outer orbit as a light time and a velocity, from one function.

z(t) is the line-of-sight position of the light centre in the convention of the Gaia elements,
z = a sin i (1 - e^2) / (1 + e cos nu) sin(nu + omega), in au, positive away from us. The light
time is z / c. The velocity dz/dt is taken by finite differences of the same function, so the two
cannot differ in sign. Times are BTJD (BJD_TDB - 2457000). Gaia times of periastron count from
J2017.5 = BTJD 936.875.

The elements are read from data/gaia_dr4_nss_two_body_orbit.csv, row OrbitalAlternative (the
solution the project's search used; the adopted Orbital row differs by 0.008 d in period and 0.1 d
in periastron). Run this file to check that the velocity and the light time agree.
"""

import csv
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent.parent / "data"
AU_S = 499.00478383615643  # light seconds per au
AU_KMS_PER_D = 149597870.7 / 86400.0
J2017_5_BTJD = 936.875


def gaia_row(solution_type):
    """One row of the two-body table; numeric columns as floats, empty cells as nan, the rest text."""
    with open(DATA / "gaia_dr4_nss_two_body_orbit.csv", newline="") as f:
        for row in csv.DictReader(f):
            if row["solution_type"] == solution_type:
                out = {}
                for k, v in row.items():
                    try:
                        out[k] = float(v) if v != "" else float("nan")
                    except ValueError:
                        out[k] = v
                return out
    raise KeyError(solution_type)


_ROW = gaia_row("OrbitalAlternative")
P = _ROW["period"]
E = _ROW["eccentricity"]
OMEGA = np.radians(_ROW["arg_periastron"])
TP = _ROW["t_periastron"] + J2017_5_BTJD
A0_MAS = _ROW["semi_major_axis"]
PLX = _ROW["parallax"]
INC = np.radians(_ROW["inclination"])
ASINI_AU = A0_MAS / PLX * np.sin(INC)
# one-sigma errors of the elements, used by sim_bias.py
ERR = {"p": _ROW["period_error"], "e": _ROW["eccentricity_error"],
       "omega_deg": _ROW["arg_periastron_error"], "tp": _ROW["t_periastron_error"]}


def nu_of(t, p=P, e=E, tp=TP):
    m = 2 * np.pi * (np.asarray(t, float) - tp) / p
    ecc = m.copy()
    for _ in range(60):
        ecc = ecc - (ecc - e * np.sin(ecc) - m) / (1 - e * np.cos(ecc))
    return 2 * np.arctan2(np.sqrt(1 + e) * np.sin(ecc / 2), np.sqrt(1 - e) * np.cos(ecc / 2))


def z_au(t, p=P, e=E, om=OMEGA, tp=TP, asini=ASINI_AU):
    nu = nu_of(t, p, e, tp)
    return asini * (1 - e**2) / (1 + e * np.cos(nu)) * np.sin(nu + om)


def ltt_s(t, **kw):
    return z_au(t, **kw) * AU_S


def v_kms(t, **kw):
    h = 1e-3
    return (z_au(np.asarray(t) + h, **kw) - z_au(np.asarray(t) - h, **kw)) / (2 * h) * AU_KMS_PER_D


def main():
    t = np.linspace(0, 600, 7)
    k = 2 * np.pi * ASINI_AU * AU_KMS_PER_D / (P * np.sqrt(1 - E**2))
    print("K of the light centre for s = 1: %.3f km/s; light time amplitude %.2f s" %
          (k, ASINI_AU * AU_S))
    nu = nu_of(t)
    print("finite difference minus formula (km/s):",
          np.round(v_kms(t) - k * (np.cos(nu + OMEGA) + E * np.cos(OMEGA)), 6))


if __name__ == "__main__":
    main()
