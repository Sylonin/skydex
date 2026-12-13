#!/usr/bin/env python3
"""Ground test of a lead: ZTF photometry of one member, folded on the TESS ephemeris.

The rule is that of tools/tess/full/fold.py: at least 3 good points within 0.4 durations of
mid-eclipse, their median fainter than that of the others by more than 3 sigma, and more than
half of them faint by more than the scatter. ZTF times are heliocentric; the 8 s to the
barycentre do not matter for an eclipse of an hour.

Usage: ztf_fold.py NAME RA DEC PERIOD_D EPOCH_BTJD DURATION_H [RADIUS_ARCSEC]
"""
import io
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import requests

CODE = Path(__file__).resolve().parent
HERE = CODE.parent / "data"  # Skydex copy: the cached light curve ztf_<name>.csv is read from data/
URL = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"


def fetch(name, ra, dec, radius):
    path = HERE / f"ztf_{name}.csv"
    if not path.exists():
        r = requests.get(URL, params=dict(POS=f"CIRCLE {ra} {dec} {radius / 3600:.6f}", FORMAT="csv"), timeout=240)
        r.raise_for_status()
        path.write_text(r.text)
    return pd.read_csv(io.StringIO(path.read_text()))


def main():
    name, ra, dec, period, epoch, dur_h = sys.argv[1], *map(float, sys.argv[2:7])
    radius = float(sys.argv[7]) if len(sys.argv) > 7 else 3.0
    d = fetch(name, ra, dec, radius)
    print(f"{name}: {len(d)} rows, {d.oid.nunique()} light curves within {radius} arcsec")
    for (oid, band), g in d.groupby(["oid", "filtercode"]):
        ok = g[g.catflags == 0]
        if len(ok) < 30:
            print(f"  {oid} {band}: {len(ok)} good of {len(g)} points, skipped")
            continue
        t = ok.hjd.to_numpy(float) - 2457000.0
        m = ok.mag.to_numpy(float)
        ph = ((t - epoch) / period + 0.5) % 1 - 0.5
        inn = np.abs(ph) * period < 0.4 * dur_h / 24
        out = np.abs(ph) * period > 1.0 * dur_h / 24
        med = np.median(m[out])
        s = 1.4826 * np.median(np.abs(m[out] - med))
        n = int(inn.sum())
        dm = float(np.median(m[inn]) - med) if n else float("nan")
        z = dm / (s / math.sqrt(n)) if n else float("nan")
        frac = float(np.mean(m[inn] - med > s)) if n else float("nan")
        named = n >= 3 and z > 3 and frac > 0.5
        print(f"  {oid} {band}: {len(ok)} good of {len(g)} points, BTJD {t.min():.0f} to {t.max():.0f}, median {med:.3f}, "
              f"scatter {s:.3f}; in eclipse {n}, fainter by {dm:+.3f} mag, {z:.1f} sigma, faint fraction {frac:.2f} "
              f"-> {'PASS' if named else 'no'}")
        # the same statistic at shifted phases is the control
        zs = []
        for shift in np.arange(0.1, 0.95, 0.05):
            p2 = (ph + 0.5 + shift) % 1 - 0.5
            i2 = np.abs(p2) * period < 0.4 * dur_h / 24
            if i2.sum() >= 3:
                zs.append((np.median(m[i2]) - med) / (s / math.sqrt(i2.sum())))
        print(f"     control, the same window at {len(zs)} other phases: z from {min(zs):+.1f} to {max(zs):+.1f}")
        print("     in-eclipse points (phase in hours, mag - median):",
              " ".join(f"{a * period * 24:+.2f}:{b - med:+.3f}" for a, b in sorted(zip(ph[inn], m[inn], strict=True))))


if __name__ == "__main__":
    main()
