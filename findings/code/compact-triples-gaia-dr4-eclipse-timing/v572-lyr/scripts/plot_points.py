#!/usr/bin/env python3
"""V572 Lyr: the numbers behind the eclipse-time plot, written as two CSV files in expected/.

Same model as sector_fit.py: one time per TESS sector and eclipse kind (18 times), fitted with an offset,
a line in the cycle number, an offset of the secondaries and s times the light time of the Gaia DR4 orbit.
The line part of the fit (offset, slope, secondary offset) is taken out of the data, so the points are
the eclipse times minus the fitted linear ephemeris, in seconds, and the curve is s times the light time.

  expected/plot_points.csv  one row per sector: t_btjd (mean time of its primaries and secondaries),
                            oc_s (weighted mean of the two kinds), err_s (its error, scaled as in the fit),
                            sector.
  expected/plot_model.csv   t_btjd every 2 days over the TESS span, model_s = s tau(t).
"""

import math
from pathlib import Path

import numpy as np
import pandas as pd

import sector_fit as sf
import v572lib as L

EXPECTED = Path(__file__).resolve().parent.parent / "expected"


def main():
    d = sf.sector_times(L.load_minima())
    fall, s, scale, _, _ = sf.fall_s(d, L.DR4["tp"])
    sig = d.err_s.values * scale
    XF = np.column_stack([L.line_design(d), L.tau_dr4(d.t_mid.values)])
    c, *_ = np.linalg.lstsq(XF / sig[:, None], d.o_c_s.values / sig, rcond=None)
    d["resid_s"] = d.o_c_s.values - L.line_design(d) @ c[:3]
    d["sig"] = sig
    rows = []
    for sec, g in d.groupby("sector"):
        w = 1 / g.sig.values**2
        rows.append(dict(t_btjd=round(float(np.average(g.t_mid, weights=w)), 3),
                         oc_s=round(float(np.average(g.resid_s, weights=w)), 2),
                         err_s=round(float(1 / math.sqrt(w.sum())), 2), sector=int(sec)))
    pts = pd.DataFrame(rows)
    t = np.arange(math.floor(d.t_mid.min()) - 2, math.ceil(d.t_mid.max()) + 3, 2.0)
    mod = pd.DataFrame(dict(t_btjd=t, model_s=np.round(c[3] * L.tau_dr4(t), 2)))
    EXPECTED.mkdir(exist_ok=True)
    pts.to_csv(EXPECTED / "plot_points.csv", index=False)
    mod.to_csv(EXPECTED / "plot_model.csv", index=False)
    print(f"s {c[3]:+.3f}; wrote {len(pts)} points to expected/plot_points.csv and {len(mod)} model rows "
          f"to expected/plot_model.csv")


if __name__ == "__main__":
    main()
