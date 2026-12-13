"""Figure: the velocity orbit of A and the periastron shifts of D.

Left: the 24 valid Gaia DR4 epoch velocities of A with a Keplerian fitted to them alone, and
three ground velocities the fit did not use (RAVE DR6, VizieR III/283, mid-exposure times;
TRES from the ExoFOP note of 2019-02-06). Right: per-transit means of the along-scan positions
of D in the DR4 epoch astrometry, as residuals of a five-parameter fit to the transits more
than 60 d from a periastron, against the DR4 orbit (nss_two_body_orbit) treated the same way.

Reads only data/rv_5101513745613343232.csv, data/epoch_ast_5101513745613343232.csv and
data/epoch_ast_5101513745613560448.csv. Writes hip16212.png and hip16212.pdf into the kit directory.
Run from the kit directory: python scripts/figure.py

obs_time_rv is used as given. Adding obs_time_bary_corr moves the period by 0.00001 d.
"""

import csv
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
A, D = 5101513745613343232, 5101513745613560448
JD0 = 2455197.5  # J2010.0, the zero of obs_time_rv
STAR = SkyCoord(52.225645 * u.deg, -19.979813 * u.deg)
# nss_two_body_orbit row of D (data/tab-nss_two_body_orbit.csv), t_periastron in days from J2017.5.
P_D, T_D, E_D, A0, INC, ARGP, NODE = 549.4606, -147.3285, 0.89503, 1.10200, 57.0396, 31.5113, 75.9067
GROUND = [  # label, UTC, velocity, error (km/s)
    ("RAVE DR6, 2004-01-10", "2004-01-10 11:33:26", 94.73, 5.06),
    ("RAVE DR6, 2005-10-12", "2005-10-12 17:26:52", -50.45, 1.77),
    ("TRES, 2019-02-02", "2019-02-02 02:43:58", -55.765, None),
]


def ecc_anomaly(M, e):
    E = np.where(e > 0.8, np.pi, M) * np.ones_like(M)
    for _ in range(200):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E


def kepler(t, P, T0, e, w, K, g):
    E = ecc_anomaly(2 * np.pi * (((t - T0) / P) % 1), e)
    nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    return g + K * (np.cos(nu + w) + e * np.cos(w))


def read_transits(sid):
    """One tuple per transit: (obs_time_tcb, scan_pos_angle, parallax_factor_al, centroid_pos_al,
    centroid_pos_error_al, used_by_agis_al). All but parallax_factor_al are lists of ten values
    (SM, AF1 to AF9), None where the CSV cell is empty."""
    by_transit = {}
    with open(DATA / f"epoch_ast_{sid}.csv", newline="") as fh:
        for r in csv.DictReader(fh):
            by_transit.setdefault(int(r["transit_number"]), []).append(r)

    def number(x):
        return float(x) if x != "" else None

    def flag(x):
        return {"true": True, "false": False}.get(x)

    rows = []
    for num in sorted(by_transit):
        ccd = sorted(by_transit[num], key=lambda r: int(r["ccd_index"]))
        rows.append((
            [int(r["obs_time_tcb"]) if r["obs_time_tcb"] != "" else None for r in ccd],
            [number(r["scan_pos_angle"]) for r in ccd],
            number(ccd[0]["parallax_factor_al"]),
            [number(r["centroid_pos_al"]) for r in ccd],
            [number(r["centroid_pos_error_al"]) for r in ccd],
            [flag(r["used_by_agis_al"]) for r in ccd],
        ))
    return rows


def velocities():
    with open(DATA / f"rv_{A}.csv", newline="") as fh:
        rows = list(csv.DictReader(fh))

    def column(name):
        return np.array([float(r[name]) if r[name] != "" else np.nan for r in rows])

    rv = column("radial_velocity")
    ok = np.array([r["rv_validity_flag"].lower() == "true" for r in rows]) & np.isfinite(rv)
    tt, v, s = column("obs_time_rv")[ok], rv[ok], column("radial_velocity_error")[ok]
    best = None
    for w0 in (0.0, 2.0, 4.0):
        for k in range(6):
            x0 = [3.18284, tt.min() + k * 3.18284 / 6, 0.02, w0, 73.0, 18.5]
            r = least_squares(lambda p: (kepler(tt, *p) - v) / s, x0, x_scale=[1e-5, 0.1, 0.01, 1, 1, 1],
                              bounds=([3.17, -np.inf, 0, -20, 0, -100], [3.19, np.inf, 0.5, 20, 200, 100]))
            if best is None or r.cost < best.cost:
                best = r
    p, chi = best.x, 2 * best.cost
    cov = np.linalg.inv(best.jac.T @ best.jac) * max(chi / (len(tt) - 6), 1)
    print(f"A: {len(tt)} velocities; P {p[0]:.5f} ± {np.sqrt(cov[0, 0]):.5f} d, e {p[2]:.3f}, "
          f"K {p[4]:.2f} ± {np.sqrt(cov[4, 4]):.2f}, gamma {p[5]:.2f} ± {np.sqrt(cov[5, 5]):.2f} km/s, chi2 {chi:.1f} for {len(tt) - 6}")
    ground = []
    for label, utc, vel, err in GROUND:
        when = Time(utc, scale="utc", location=EarthLocation.from_geocentric(0, 0, 0, unit="m"))
        tg = (when.tcb + when.light_travel_time(STAR, "barycentric")).jd - JD0
        model = float(kepler(np.array([tg]), *p)[0])
        print(f"   {label}: observed {vel:+.2f}, orbit {model:+.2f}, O-C {vel - model:+.2f} km/s, {(tg - tt.min()) / p[0]:+.0f} cycles from the first Gaia epoch")
        ground.append((label, tg, vel, err, model))
    return tt, v, s, p, ground


def transits(sid):
    """Per-transit means of the CCD positions DR4 used; of all of them where it used fewer than three."""
    out = []
    for times, angles, factor, pos, err, used in read_transits(sid):
        ok = [k for k in range(len(pos)) if pos[k] is not None and err[k] is not None
              and np.isfinite(pos[k]) and np.isfinite(err[k])]
        nused = sum(1 for k in ok if used[k])
        if nused >= 3:
            ok = [k for k in ok if used[k]]
        if len(ok) < 3:
            continue
        p = np.array([pos[k] for k in ok])
        wt = 1 / np.array([err[k] for k in ok]) ** 2
        out.append((np.mean([times[k] for k in ok]) / (365.25 * 86400e9) - 7.5, np.mean([angles[k] for k in ok]), factor,
                    np.sum(wt * p) / np.sum(wt), max(np.std(p, ddof=1) / np.sqrt(len(ok)), 1 / np.sqrt(np.sum(wt))),
                    nused))
    out.sort()
    return map(np.array, zip(*out, strict=True))


def astrometry(sid):
    """Residuals of five parameters fitted to the transits far from a periastron of D, and the DR4 orbit likewise."""
    t, ang, f, w, e, nused = transits(sid)
    th = np.radians(ang)
    base = np.column_stack([np.sin(th), np.cos(th), f, np.sin(th) * t, np.cos(th) * t])
    days = ((t * 365.25 - T_D + P_D / 2) % P_D) - P_D / 2   # days from the nearest periastron
    far = (np.abs(days) > 60) & (nused >= 3)
    res = w - base @ np.linalg.lstsq(base[far], w[far], rcond=None)[0]
    # Photocentre orbit from the Campbell elements, as Thiele-Innes constants.
    i, om, node = np.radians([INC, ARGP, NODE])
    ti_a = A0 * (np.cos(om) * np.cos(node) - np.sin(om) * np.sin(node) * np.cos(i))
    ti_b = A0 * (np.cos(om) * np.sin(node) + np.sin(om) * np.cos(node) * np.cos(i))
    ti_f = A0 * (-np.sin(om) * np.cos(node) - np.cos(om) * np.sin(node) * np.cos(i))
    ti_g = A0 * (-np.sin(om) * np.sin(node) + np.cos(om) * np.cos(node) * np.cos(i))
    E = ecc_anomaly(2 * np.pi * (((t * 365.25 - T_D) / P_D) % 1), E_D)
    x, y = np.cos(E) - E_D, np.sqrt(1 - E_D**2) * np.sin(E)
    orbit = (ti_b * x + ti_g * y) * np.sin(th) + (ti_a * x + ti_f * y) * np.cos(th)
    model = orbit - base @ np.linalg.lstsq(base[far], orbit[far], rcond=None)[0]
    return t + 2017.5, res, e, nused, days, far, model


def main():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from astropy.utils import iers

    iers.conf.auto_download = False  # the time conversions below need no network

    tt, v, s, p, ground = velocities()
    year, res, err, nused, days, far, model = astrometry(D)
    year_a, res_a, _, nused_a, *_ = astrometry(A)
    year_a, res_a = year_a[nused_a >= 3], res_a[nused_a >= 3]
    near = np.abs(days) <= 60
    print(f"D: {len(year)} transit means, {far.sum()} more than 60 d from a periastron (rms {np.std(res[far]):.2f} mas), "
          f"all with 3 or more used CCDs rms {np.std(res[nused >= 3]):.2f}; A: {len(year_a)} (rms {np.std(res_a):.2f} mas)")
    print(f"   D near periastron: rms of the residuals {np.std(res[near]):.2f} mas, after the DR4 orbit {np.std((res - model)[near]):.2f} mas")
    for k in np.where(near & (np.abs(res) > 0.6))[0]:
        print(f"   {year[k]:.3f}: observed {res[k]:+.2f} ± {err[k]:.2f}, DR4 orbit {model[k]:+.2f} mas, CCDs used by DR4 {nused[k]}")

    plt.rcParams.update({"font.size": 9, "axes.linewidth": 0.8})
    fig = plt.figure(figsize=(11, 6.2))
    grid = fig.add_gridspec(2, 2, height_ratios=[3, 1.25], width_ratios=[1, 1.25], hspace=0.08, wspace=0.2)
    ax, axr = fig.add_subplot(grid[0, 0]), fig.add_subplot(grid[1, 0])
    bx, bxr = fig.add_subplot(grid[0, 1]), fig.add_subplot(grid[1, 1])

    # Phase zero at the maximum velocity of the model.
    fine = np.linspace(0, p[0], 4000)
    t_max = fine[np.argmax(kepler(fine, *p))]
    phase = lambda t: ((t - t_max) / p[0] + 0.5) % 1 - 0.5  # noqa: E731
    grid_phase = np.linspace(-0.5, 0.5, 600)
    ax.plot(grid_phase, kepler(t_max + grid_phase * p[0], *p), color="0.55", lw=1, zorder=1)
    ax.errorbar(phase(tt), v, s, fmt="o", ms=4, color="k", lw=0.8, label=f"Gaia DR4 epoch velocities ({len(tt)}), 2015 to 2019")
    axr.errorbar(phase(tt), v - kepler(tt, *p), s, fmt="o", ms=4, color="k", lw=0.8)
    for (label, tg, vel, e, m), (mk, col) in zip(ground, [("s", "C0"), ("D", "C2"), ("^", "C3")], strict=True):
        ax.errorbar(phase(tg), vel, e, fmt=mk, ms=6, color=col, mfc="w", mew=1.3, lw=1, label=label + " (not fitted)", zorder=3)
        axr.errorbar(phase(tg), vel - m, e, fmt=mk, ms=6, color=col, mfc="w", mew=1.3, lw=1, zorder=3)
    axr.axhline(0, color="0.55", lw=1)
    ax.set_title(f"A: orbit fitted to the Gaia velocities alone, P = {p[0]:.5f} d", fontsize=9.5)
    ax.set_ylabel("radial velocity (km/s)")
    ax.legend(loc="lower center", fontsize=7.5, frameon=False)
    ax.set_ylim(-140, 112)
    ax.tick_params(labelbottom=False)
    axr.set_xlabel("orbital phase (0 at maximum velocity)")
    axr.set_ylabel("O - C (km/s)")
    axr.set_ylim(-9, 9)

    for k in range(-2, 4):
        for a in (bx, bxr):
            a.axvline(2017.5 + (T_D + k * P_D) / 365.25, color="C3", lw=0.8, ls=":", zorder=0)
    used = nused >= 3
    bx.plot(year_a, res_a, ".", ms=4, color="0.65", label="A, 2.3 arcsec away, same transits", zorder=1)
    bx.plot(year, model, "x", ms=5, color="C3", mew=1.1, label="DR4 orbit of D (P = 549.5 d), same treatment", zorder=2)
    bx.errorbar(year[used], res[used], err[used], fmt="o", ms=3.5, color="k", lw=0.8, label="D, per-transit mean", zorder=3)
    bx.errorbar(year[~used], res[~used], err[~used], fmt="o", ms=5, color="k", mfc="w", lw=0.8,
                label="D, transit with fewer than 3 CCDs used by DR4", zorder=3)
    bxr.errorbar(year[used], (res - model)[used], err[used], fmt="o", ms=3.5, color="k", lw=0.8)
    bxr.errorbar(year[~used], (res - model)[~used], err[~used], fmt="o", ms=5, color="k", mfc="w", lw=0.8)
    bxr.axhline(0, color="0.55", lw=1)
    bx.set_title("D: along-scan residuals of a five-parameter fit (dotted: DR4 periastron dates)", fontsize=9.5)
    bx.set_ylabel("along-scan residual (mas)")
    bx.legend(loc="upper left", fontsize=7.5, frameon=False)
    bx.set_ylim(-2.1, 4.1)
    bx.tick_params(labelbottom=False)
    bxr.set_xlabel("year")
    bxr.set_ylabel("minus orbit (mas)")
    bxr.set_ylim(-1.6, 1.6)
    for a in (bx, bxr):
        a.set_xlim(2014.9, 2020.2)
    fig.suptitle("HIP 16212 (WDS 03289-1959): Gaia DR4 epoch data of A and D", fontsize=10.5, y=0.965)
    fig.savefig(ROOT / "hip16212.png", dpi=170, bbox_inches="tight")
    fig.savefig(ROOT / "hip16212.pdf", bbox_inches="tight")


if __name__ == "__main__":
    main()
