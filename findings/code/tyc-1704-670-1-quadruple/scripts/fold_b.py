"""Phase-folded Gaia DR4 epoch velocities of B for the Skydex plot.

Folds the valid velocities (rv_validity_flag true) on twice the TESS dip period, with phase 0 at
the TESS eclipse epoch. Only measured velocities are written, no model curve.
Times: obs_time_rv is BJD(TCB) - 2455197.5 as in DR4; BTJD = obs_time_rv - 1802.5.

Writes expected/fold_b.csv. Run from any directory:
    python scripts/fold_b.py
"""

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
B = 2834424909211911424
P_DIP = 1.1612744895333205       # TESS-SPOC dip period of TIC 242347308, d
EPOCH_BTJD = 2825.641623196489   # TESS eclipse epoch, BTJD


def main():
    period = 2 * P_DIP
    rows = []
    with open(ROOT / "data" / f"epoch_rvs_{B}.csv", newline="") as fh:
        for r in csv.DictReader(fh):
            if r["rv_validity_flag"] != "true" or r["radial_velocity"] == "":
                continue
            btjd = float(r["obs_time_rv"]) - 1802.5
            rows.append((r["transit_id"], r["obs_time_rv"], f"{(btjd - EPOCH_BTJD) / period % 1:.4f}",
                         r["radial_velocity"], r["radial_velocity_error"]))
    rows.sort(key=lambda x: float(x[1]))
    with open(ROOT / "expected" / "fold_b.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["transit_id", "obs_time_rv", "phase", "radial_velocity", "radial_velocity_error"])
        w.writerows(rows)
    print(f"wrote fold_b.csv: {len(rows)} valid velocities folded on {period!r} d")


if __name__ == "__main__":
    main()
