"""Sector means of the eclipse times and the least-squares design shared by the fit scripts.

data/times.csv has one row per measured eclipse: sector, kind (p primary, s secondary), epoch
(cycle number), t (BTJD of the minimum), oc_s (observed minus the linear ephemeris, seconds).
A sector mean per sector and kind has the mean O-C as value and the standard error of the single
eclipse O-C (sd / sqrt(n)) as error, so the error is the measured scatter, not a formal one.
"""

import csv
from pathlib import Path

import numpy as np

import orbit

DATA = Path(__file__).resolve().parent.parent / "data"


class Table:
    def __init__(self, sector, kind, t, oc, sd, n, epoch):
        self.sector, self.kind, self.t, self.oc = sector, kind, t, oc
        self.sd, self.n, self.epoch = sd, n, epoch
        self.err = sd / np.sqrt(n)

    def __len__(self):
        return len(self.t)

    def where(self, mask):
        m = np.asarray(mask)
        return Table(self.sector[m], self.kind[m], self.t[m], self.oc[m], self.sd[m], self.n[m],
                     self.epoch[m])


def table():
    with open(DATA / "times.csv", newline="") as f:
        rows = list(csv.DictReader(f))
    sec = np.array([int(r["sector"]) for r in rows])
    kind = np.array([r["kind"] for r in rows])
    t = np.array([float(r["t"]) for r in rows])
    oc = np.array([float(r["oc_s"]) for r in rows])
    ep = np.array([float(r["epoch"]) for r in rows])
    cols = {k: [] for k in ("sector", "kind", "t", "oc", "sd", "n", "epoch")}
    for s in sorted(set(sec)):
        for k in ("p", "s"):
            m = (sec == s) & (kind == k)
            cols["sector"].append(s)
            cols["kind"].append(k)
            cols["t"].append(t[m].mean())
            cols["oc"].append(oc[m].mean())
            cols["sd"].append(oc[m].std(ddof=1))
            cols["n"].append(m.sum())
            cols["epoch"].append(ep[m].mean())
    return Table(*(np.array(cols[k]) for k in ("sector", "kind", "t", "oc", "sd", "n", "epoch")))


def design(g, with_ltt=True, **kw):
    """Columns: offset, offset of the secondary, cycle term and, if with_ltt, the light time of
    the Gaia orbit for s = 1 (orbit elements overridable with keywords)."""
    cols = [np.ones(len(g)), (g.kind == "s").astype(float), g.epoch]
    if with_ltt:
        cols.append(orbit.ltt_s(g.t, **kw))
    return np.vstack(cols).T


def wfit(a, y, e):
    w = 1 / e
    c, *_ = np.linalg.lstsq(a * w[:, None], y * w, rcond=None)
    r = y - a @ c
    cov = np.linalg.inv((a * w[:, None]).T @ (a * w[:, None]))
    return c, float(((r * w) ** 2).sum()), r, cov
