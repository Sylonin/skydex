"""Loader and orbit functions for the astrometry test, from the project's
tools/tess/pilot/lead1/ast_tests.py. kepler and campbell are unchanged (lines 49 to 65); load
reads the CSV export (one row per CCD) instead of the parquet cache, and gives the same arrays.
"""
import csv
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent.parent / "data"
YEAR_NS = 365.25 * 86400e9


def read_transits(sid):
    """One tuple per transit, as the parquet query returned: obs_time_tcb, scan_pos_angle,
    parallax_factor_al, centroid_pos_al, centroid_pos_error_al, used_by_agis_al (lists per CCD)."""
    by_transit = {}
    with open(DATA / f"epoch_ast_{sid}.csv", newline="") as fh:
        for r in csv.DictReader(fh):
            by_transit.setdefault(int(r["transit_number"]), []).append(r)

    def number(x):
        return float(x) if x != "" else None

    rows = []
    for num in sorted(by_transit):
        ccd = sorted(by_transit[num], key=lambda r: int(r["ccd_index"]))
        rows.append((
            [int(r["obs_time_tcb"]) if r["obs_time_tcb"] != "" else None for r in ccd],
            [number(r["scan_pos_angle"]) for r in ccd],
            number(ccd[0]["parallax_factor_al"]),
            [number(r["centroid_pos_al"]) for r in ccd],
            [number(r["centroid_pos_error_al"]) for r in ccd],
            [{"true": True, "false": False}.get(r["used_by_agis_al"]) for r in ccd],
        ))
    return rows


def load(sid):
    rows = read_transits(sid)
    t, th, f, w, e, n_ccd = [], [], [], [], [], []
    for times, angles, factor, pos, err, used in rows:
        ok = [k for k in range(len(pos)) if pos[k] is not None and err[k] is not None and used[k]
              and np.isfinite(pos[k]) and np.isfinite(err[k])]
        if len(ok) < 3:
            continue
        p = np.array([pos[k] for k in ok])
        wt = 1 / np.array([err[k] for k in ok]) ** 2
        t.append(np.mean([times[k] for k in ok]) / YEAR_NS - 7.5)   # years from J2017.5
        th.append(np.radians(np.mean([angles[k] for k in ok])))
        f.append(factor)
        w.append(np.sum(wt * p) / np.sum(wt))
        # error of a transit mean from the scatter of its CCDs, not below the formal error
        e.append(max(np.std(p, ddof=1) / np.sqrt(len(ok)), 1 / np.sqrt(np.sum(wt))))
        n_ccd.append(len(ok))
    t, th, f, w, e = map(np.array, (t, th, f, w, e))
    o = np.argsort(t)
    return t[o], th[o], f[o], w[o], e[o], len(rows)


def kepler(mean_anomaly, ecc):
    big_e = mean_anomaly + ecc * np.sin(mean_anomaly)
    for _ in range(60):
        big_e -= (big_e - ecc * np.sin(big_e) - mean_anomaly) / (1 - ecc * np.cos(big_e))
    return big_e


def campbell(ti):
    """a0 (mas), inclination, node and periastron (degrees) from Thiele-Innes B, G, A, F."""
    b, g, a, f = ti
    u = (a * a + b * b + f * f + g * g) / 2
    v = a * g - b * f
    a0 = np.sqrt(u + np.sqrt(max(u * u - v * v, 0.0)))
    inc = np.degrees(np.arccos(np.clip(v / (a0 * a0), -1, 1)))
    wpO = np.arctan2(b - f, a + g)
    wmO = np.arctan2(-b - f, a - g)
    return a0, inc, np.degrees((wpO - wmO) / 2) % 180, np.degrees((wpO + wmO) / 2) % 360
