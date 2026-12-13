"""Phase-folded velocities of A for the Skydex plot.

Fits the Keplerian orbit near 3.18284 d with the functions of velocities_a.py (same data, same fit),
then writes every valid Gaia DR4 epoch velocity of A and the three ground velocities with their
orbital phase. Phase 0 is the maximum velocity of the fitted orbit, phases run from -0.5 to 0.5,
as in figure.py. Only measured velocities are written, no model curve.

Writes expected/fold_a.csv. Run from any directory:
    python scripts/fold_a.py
"""

import csv
import warnings
from pathlib import Path

import numpy as np
from astropy.coordinates import EarthLocation
from astropy.time import Time
from astropy.utils import iers

from velocities_a import GROUND, JD0, SID, STAR, fit, kepler, load

OUT = Path(__file__).resolve().parent.parent / "expected" / "fold_a.csv"


def main():
    warnings.filterwarnings("ignore")
    iers.conf.auto_download = False
    _, tt, v, s = load(SID)
    c, x, _ = fit(tt, v, s, 3.18284)
    P = x[0]
    fine = np.linspace(0, P, 4000)
    t_max = fine[np.argmax(kepler(fine, *x))]

    def phase(t):
        return f"{((t - t_max) / P + 0.5) % 1 - 0.5:.4f}"

    print(f"fit: P {P:.5f} d, T0 {x[1]:.4f} (days since JD {JD0}), e {x[2]:.3f}, K {x[4]:.2f}, gamma {x[5]:.2f}, chi2 {c:.1f}")
    # measured values are written as read (repr of the float), only the phase is computed
    rows = [("Gaia DR4 epoch RV", repr(float(t)), phase(t), repr(float(vi)), repr(float(si))) for t, vi, si in zip(tt, v, s)]
    for label, utc, vel, err in GROUND:
        when = Time(utc, scale="utc", location=EarthLocation.from_geocentric(0, 0, 0, unit="m"))
        tg = (when.tcb + when.light_travel_time(STAR, "barycentric")).jd - JD0
        rows.append((label, f"{tg:.6f}", phase(tg), repr(vel), "" if err is None else repr(err)))
    with open(OUT, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["source", "time_d_since_jd0", "phase", "rv_km_s", "rv_err_km_s"])
        w.writerows(rows)
    print(f"wrote {OUT.name}: {len(tt)} Gaia velocities, {len(GROUND)} ground velocities")


if __name__ == "__main__":
    main()
