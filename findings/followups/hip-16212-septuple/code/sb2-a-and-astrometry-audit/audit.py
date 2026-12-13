#!/usr/bin/env python3
"""Multi-archive audit and SB2 follow-up of HIP 16212 (WDS 03289-1959).

Reads the parent kit's Gaia DR4 epoch CSVs (findings/code/hip-16212-septuple/data/) and
fetches public archival spectra and light curves on demand (cached in a temporary or
user-specified --cache-dir outside the repository):
  - ExoFOP-TESS public spectra:
      * TRES 2019-02-02 of A (TIC 92359850, file id 8804)
      * KiwiSpec 2019-01-28a & b of A (file ids 9575, 9576, 9577)
      * TRES 2021-09-08 & 2022-09-19 of B (TIC 92359852, file ids 228721, 882940)
      * CHIRON 2022-09-22, 09-24, 10-28, 11-01 of B (file ids 1039236, 1039241, 1039310, 1039318)
      * Gemini-South Zorro 832 nm speckle sensitivity table of B (file id 238733)
  - MAST public TESS light curves (optional --with-tess, enabled by default):
      * TIC 92359852 SPOC 2-min Sectors 106-109 (2026) and QLP Sectors 4, 31
      * TIC 92359850 SPOC 2-min Sector 4 and QLP Sector 31

Reproduces every measurement quoted in the follow-up and writes:
  - findings/followups/hip-16212-septuple/code/sb2-a-and-astrometry-audit/audit_summary.json
  - findings/followups/hip-16212-septuple/assets/sb2-a-and-astrometry-audit/figure.webp
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import tempfile
import urllib.request
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.timeseries import LombScargle
from astropy.utils import iers
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import curve_fit, least_squares

C_KMS = 299792.458
YEAR_NS = 365.25 * 86400e9
JD0 = 2455197.5  # J2010.0 TCB (zero of Gaia DR4 obs_time_rv)
JD_2017_5 = JD0 + 7.5 * 365.25
AU_PER_DAY_TO_KMS = 149597870.7 / 86400.0
C_MASS = 1.036149e-7  # Msun / (d * (km/s)^3)

SID_A = 5101513745613343232
SID_B = 5101513745613342592
SID_C = 5101513745612592896
SID_D = 5101513745613560448

STAR_A = SkyCoord(52.225645 * u.deg, -19.979813 * u.deg)
STAR_B = SkyCoord(52.2308596 * u.deg, -19.9746370 * u.deg)

# B -> C vector from Gaia DR4 gaia_source (J2017.5)
SEP_BC_ARCSEC = 1.8877
PA_BC_DEG = 101.125
# A -> D vector from Gaia DR4 gaia_source (J2017.5)
SEP_AD_ARCSEC = 2.2854
PA_AD_DEG = 342.89

# D orbital elements from Gaia DR4 nss_two_body_orbit
P_D_DAYS = 549.4606033683597
T_D_DAYS = -147.32848789497427  # days from J2017.5
E_D = 0.8950303834673085
INC_D_DEG = 57.03957013280101
A0_D_MAS = 1.1019963983616476
PLX_D_MAS = 4.558302846854151
W_D_RAD = np.radians(31.511311945128305)

# C orbital elements from Gaia DR4 nss_two_body_orbit
P_C_DAYS = 2.2022695244595973
T_C_DAYS = 0.588451522355953  # days from J2017.5
E_C = 0.0871016290983738
W_C_RAD = np.radians(218.9218669058351)
K_C = 70.14922618684457
GAM_C = 16.594993151261374

EXOFOP_FILES = {
    "TOI387_TRES_20190202.fits": 8804,
    "TOI387O-rw20190214JDs.txt": 9575,
    "TOI387S-rw20190128a.txt": 9576,
    "TOI387S-rw20190128b.txt": 9577,
    "TOI2690_TRES_20210908.fits": 228721,
    "TOI2690_TRES_20220919.fits": 882940,
    "TOI2690_CHIRON_20220922.fits": 1039236,
    "TOI2690_CHIRON_20220924.fits": 1039241,
    "TOI2690_CHIRON_20221028.fits": 1039310,
    "TOI2690_CHIRON_20221101.fits": 1039318,
    "TOI2690_zorro_832.dat": 238733,
}

# Clean isolated NIST/Moore optical air absorption lines for zero-template SB2 cross-check
NIST_LINES_AIR = np.array([
    4404.750, 4415.122, 4427.310, 4442.339, 4447.717, 4454.780, 4461.653, 4466.551, 4476.019, 4482.170,
    4494.563, 4528.614, 4531.148, 4549.467, 4554.033, 4571.971, 4583.829, 4602.941, 4654.500, 4668.134,
    4702.991, 4736.773, 4789.651, 4871.318, 4872.138, 4890.755, 4891.492, 4918.994, 4920.503, 4938.814,
    4957.300, 4957.597, 4982.500, 4994.130, 5001.864, 5006.119, 5012.068, 5014.943, 5041.756, 5049.820,
    5051.635, 5068.766, 5079.224, 5083.338, 5110.413, 5123.720, 5139.251, 5139.462, 5167.321, 5171.596,
    5172.684, 5183.604, 5191.455, 5192.344, 5194.941, 5204.511, 5208.419, 5216.274, 5227.189, 5232.940,
    5266.555, 5269.537, 5270.356, 5281.790, 5283.621, 5302.300, 5324.179, 5328.039, 5328.532, 5339.929,
    5341.024, 5367.466, 5369.961, 5371.489, 5383.369, 5397.128, 5405.775, 5410.910, 5415.199, 5424.068,
    5429.696, 5434.524, 5446.917, 5455.609, 5497.516, 5501.465, 5506.779, 5528.405, 5569.618, 5572.842,
    5586.756, 5588.749, 5615.644, 5624.542, 5658.816, 5709.378, 5711.088, 5762.992, 6003.012, 6024.058,
    6065.482, 6102.723, 6122.217, 6136.615, 6137.691, 6162.173, 6191.558, 6213.430, 6219.281, 6230.723,
    6252.555, 6265.134, 6301.501, 6318.018, 6335.330, 6336.824, 6393.601, 6400.001, 6411.649, 6421.350,
    6430.846, 6439.075, 6494.980, 6546.239, 6592.914, 6677.987, 6717.681,
])

TESS_URIS = {
    "s0004_92359850_spoc.fits": "mast:TESS/product/tess2018292075959-s0004-0000000092359850-0124-s_lc.fits",
    "s0004_92359852_qlp.fits": "mast:HLSP/qlp/s0004/0000/0000/9235/9852/hlsp_qlp_tess_ffi_s0004-0000000092359852_tess_v01_llc.fits",
    "s0031_92359852_qlp.fits": "mast:HLSP/qlp/s0031/0000/0000/9235/9852/hlsp_qlp_tess_ffi_s0031-0000000092359852_tess_v01_llc.fits",
    "s0106_92359852_spoc.fits": "mast:TESS/product/tess2026192185000-s0106-0000000092359852-0308-s_lc.fits",
    "s0107_92359852_spoc.fits": "mast:TESS/product/tess2026221103959-s0107-0000000092359852-0309-s_lc.fits",
    "s0108_92359852_spoc.fits": "mast:TESS/product/tess2026250081459-s0108-0000000092359852-0310-s_lc.fits",
    "s0109_92359852_spoc.fits": "mast:TESS/product/tess2026277215959-s0109-0000000092359852-0311-s_lc.fits",
}


def download_cached(url: str, dest: Path) -> Path:
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    req = urllib.request.Request(url, headers={"User-Agent": "skydex-followup-audit/1.0"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        dest.write_bytes(resp.read())
    return dest


def ensure_exofop(cache_dir: Path) -> dict[str, Path]:
    paths: dict[str, Path] = {}
    for fname, fid in EXOFOP_FILES.items():
        url = f"https://exofop.ipac.caltech.edu/tess/get_file.php?id={fid}"
        paths[fname] = download_cached(url, cache_dir / "exofop" / fname)
    return paths


def ensure_tess(cache_dir: Path) -> dict[str, Path]:
    paths: dict[str, Path] = {}
    for fname, uri in TESS_URIS.items():
        url = f"https://mast.stsci.edu/api/v0.1/Download/file?uri={uri}"
        paths[fname] = download_cached(url, cache_dir / "tess" / fname)
    return paths


def read_tres_orders(path: Path) -> tuple[fits.Header, dict[int, tuple[np.ndarray, np.ndarray]]]:
    with fits.open(path) as hdul:
        hdr = hdul[0].header
        data = hdul[0].data
        wat2 = "".join(
            hdr[k].ljust(68)
            for k in sorted(c.keyword for c in hdr.cards if c.keyword.startswith("WAT2_"))
        )
        specs = re.findall(r'spec(\d+)\s*=\s*"([^"]+)"', wat2)
        orders: dict[int, tuple[np.ndarray, np.ndarray]] = {}
        for idx_s, s in specs:
            idx = int(idx_s) - 1
            parts = s.split()
            dtype, nw = int(parts[2]), int(parts[5])
            if dtype == 0:
                wl = float(parts[3]) + float(parts[4]) * np.arange(nw)
            else:
                ftype, order = int(float(parts[11])), int(float(parts[12]))
                pmin, pmax = float(parts[13]), float(parts[14])
                coeffs = [float(x) for x in parts[15 : 15 + order]]
                x = (2.0 * np.arange(1, nw + 1, dtype=float) - (pmax + pmin)) / (pmax - pmin)
                if ftype == 1:
                    wl = np.polynomial.chebyshev.chebval(x, coeffs)
                else:
                    wl = np.polynomial.legendre.legval(x, coeffs)
            orders[idx] = (wl, data[idx].astype(float))
        return hdr, orders


def norm_spec(wl: np.ndarray, fl: np.ndarray, n_poly: int = 3) -> tuple[np.ndarray, np.ndarray]:
    ok = np.isfinite(wl) & np.isfinite(fl) & (fl > 0)
    w, f = wl[ok], fl[ok]
    if len(w) < 50:
        return w, np.ones_like(w)
    x = (w - w.mean()) / (w.std() + 1e-9)
    mask = np.ones(len(w), dtype=bool)
    c = np.zeros(n_poly + 1)
    for _ in range(5):
        c = np.polyfit(x[mask], f[mask], n_poly)
        res = f - np.polyval(c, x)
        sig = np.median(np.abs(res[mask] - np.median(res[mask]))) * 1.4826
        mask = (res > -0.8 * sig) & (res < 3.0 * sig)
        if mask.sum() < 20:
            break
    return w, f / np.polyval(c, x)


def broadening_function(
    wl_obs: np.ndarray,
    fl_obs: np.ndarray,
    wl_tpl: np.ndarray,
    fl_tpl: np.ndarray,
    dv_step: float = 2.0,
    n_half: int = 120,
    reg: float = 0.15,
) -> tuple[np.ndarray | None, np.ndarray | None]:
    wmin = max(wl_obs.min(), wl_tpl.min()) * 1.0012
    wmax = min(wl_obs.max(), wl_tpl.max()) * 0.9988
    if wmax <= wmin:
        return None, None
    dln = dv_step / C_KMS
    w_grid = np.exp(np.arange(np.log(wmin), np.log(wmax), dln))
    m = 2 * n_half + 1
    if len(w_grid) <= m + 50:
        return None, None
    obs_d = np.clip(1.0 - np.interp(w_grid, wl_obs, fl_obs), -0.25, 1.0)
    tpl_d = np.clip(1.0 - np.interp(w_grid, wl_tpl, fl_tpl), -0.25, 1.0)
    n_eq = len(w_grid) - 2 * n_half
    D = np.empty((n_eq, m))
    for k, lag in enumerate(range(-n_half, n_half + 1)):
        D[:, k] = tpl_d[n_half - lag : n_half - lag + n_eq]
    y = obs_d[n_half : n_half + n_eq]
    DtD = D.T @ D
    lam = reg * np.mean(np.diag(DtD))
    bf = np.linalg.solve(DtD + lam * np.eye(m), D.T @ y)
    lags = np.arange(-n_half, n_half + 1) * dv_step
    return lags, gaussian_filter1d(bf, 1.2)


def ccf_1d(wl_obs: np.ndarray, fl_obs: np.ndarray, wl_tpl: np.ndarray, fl_tpl: np.ndarray, dv_grid: np.ndarray) -> np.ndarray | None:
    wmin = max(wl_obs.min(), wl_tpl.min()) * 1.0006
    wmax = min(wl_obs.max(), wl_tpl.max()) * 0.9994
    if wmax <= wmin:
        return None
    w_grid = np.exp(np.arange(np.log(wmin), np.log(wmax), 0.5 / C_KMS))
    f1 = np.clip(1.0 - np.interp(w_grid, wl_obs, fl_obs), -0.3, 1.0)
    win = np.hanning(len(w_grid))
    f1m = f1 - np.sum(win * f1) / np.sum(win)
    n1 = np.sqrt(np.sum(win * f1m**2)) + 1e-12
    out = np.empty(len(dv_grid))
    for i, d in enumerate(dv_grid):
        t = np.clip(1.0 - np.interp(w_grid / (1.0 + d / C_KMS), wl_tpl, fl_tpl), -0.3, 1.0)
        tm = t - np.sum(win * t) / np.sum(win)
        out[i] = np.sum(win * f1m * tm) / (n1 * (np.sqrt(np.sum(win * tm**2)) + 1e-12))
    return out


def line_stack_ccf(orders_dict: dict[int, tuple[np.ndarray, np.ndarray]], bcv: float, v_grid: np.ndarray) -> tuple[int, np.ndarray]:
    stacks = []
    for w, f in orders_dict.values():
        wn, fn = norm_spec(w, f)
        in_ord = NIST_LINES_AIR[(NIST_LINES_AIR > wn.min() + 5.0) & (NIST_LINES_AIR < wn.max() - 5.0)]
        for w0 in in_ord:
            w_eval = w0 * (1.0 + (v_grid - bcv) / C_KMS)
            stacks.append(np.clip(1.0 - np.interp(w_eval, wn, fn), -0.3, 1.0))
    return len(stacks), np.mean(stacks, axis=0)


def fit_two_gauss(v: np.ndarray, y: np.ndarray, v1: float, v2: float) -> np.ndarray:
    def model(x, a1, m1, s1, a2, m2, s2, c0):
        return c0 + a1 * np.exp(-0.5 * ((x - m1) / s1) ** 2) + a2 * np.exp(-0.5 * ((x - m2) / s2) ** 2)

    popt, _ = curve_fit(
        model,
        v,
        y,
        p0=[float(np.max(y)), v1, 10.0, float(np.max(y)) * 0.25, v2, 10.0, 0.0],
        maxfev=12000,
    )
    return popt


def load_gaia_rv(parent_data: Path, sid: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, list[dict]]:
    with open(parent_data / f"rv_{sid}.csv", newline="") as fh:
        rows = list(csv.DictReader(fh))
    t, v, s = [], [], []
    for r in rows:
        if r["rv_validity_flag"].lower() == "true" and r["radial_velocity"] != "" and r["radial_velocity_error"] != "":
            t.append(float(r["obs_time_rv"]))
            v.append(float(r["radial_velocity"]))
            s.append(float(r["radial_velocity_error"]))
    return np.array(t), np.array(v), np.array(s), rows


def load_gaia_transits(parent_data: Path, sid: int, require_used: bool = True) -> dict[str, np.ndarray]:
    by_t: dict[int, list[dict]] = {}
    with open(parent_data / f"epoch_ast_{sid}.csv", newline="") as fh:
        for r in csv.DictReader(fh):
            by_t.setdefault(int(r["transit_number"]), []).append(r)
    out = []
    for tn in sorted(by_t):
        g = by_t[tn]
        ok = [r for r in g if r["centroid_pos_al"] != "" and r["centroid_pos_error_al"] != ""]
        used = [r for r in ok if r["used_by_agis_al"].lower() == "true"]
        sel = used if (require_used or len(used) >= 3) else ok
        if len(sel) < 3:
            continue
        p = np.array([float(r["centroid_pos_al"]) for r in sel])
        err_ccd = np.array([float(r["centroid_pos_error_al"]) for r in sel])
        wt = 1.0 / err_ccd**2
        w_mean = float(np.sum(wt * p) / np.sum(wt))
        w_err = float(max(np.std(p, ddof=1) / np.sqrt(len(p)), 1.0 / np.sqrt(np.sum(wt))))
        t_yr = float(np.mean([int(r["obs_time_tcb"]) for r in sel]) / YEAR_NS - 7.5)
        ang = float(np.mean([float(r["scan_pos_angle"]) for r in sel]) % 360.0)
        f_al = float(sel[0]["parallax_factor_al"])
        out.append((t_yr, ang, f_al, w_mean, w_err, len(used)))
    out.sort()
    t, ang, f_al, w, e, n_used = map(np.array, zip(*out, strict=True))
    return {"t": t, "ang": ang, "f": f_al, "w": w, "e": e, "n_used": n_used}


def wls(X: np.ndarray, y: np.ndarray, sig: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    W = 1.0 / sig**2
    cov = np.linalg.inv((X.T * W) @ X)
    beta = cov @ ((X.T * W) @ y)
    res = y - X @ beta
    chi2 = float(np.sum((res / sig) ** 2))
    return beta, np.sqrt(np.diag(cov)), res, chi2


def ecc_anomaly(M: np.ndarray, e: float) -> np.ndarray:
    E = np.where(e > 0.8, np.pi, M) * np.ones_like(M, dtype=float)
    for _ in range(150):
        E -= (E - e * np.sin(E) - M) / (1.0 - e * np.cos(E))
    return E


def kepler_rv(t: np.ndarray, P: float, T0: float, e: float, w: float, K: float, g: float) -> np.ndarray:
    t_arr = np.asarray(t, dtype=float)
    M = 2.0 * np.pi * (((t_arr - T0) / P) % 1.0)
    E = ecc_anomaly(M, e)
    nu = 2.0 * np.arctan2(np.sqrt(1.0 + e) * np.sin(E / 2.0), np.sqrt(1.0 - e) * np.cos(E / 2.0))
    return g + K * (np.cos(nu + w) + e * np.cos(w))


def to_bjd_tcb_m_jd0(t_utc: Time, star: SkyCoord, loc: EarthLocation) -> float:
    return float((t_utc.tcb + t_utc.light_travel_time(star, "barycentric", location=loc)).jd - JD0)


def analyze_star_a_sb2(parent_data: Path, exofop: dict[str, Path]) -> dict:
    rng = np.random.default_rng(42)
    mjuo = EarthLocation.from_geodetic(170.4649 * u.deg, -43.9853 * u.deg, 1029.0 * u.m)
    flwo = EarthLocation.of_site("whipple")
    aao = EarthLocation.of_site("aao")

    hdr_b2, ord_b2 = read_tres_orders(exofop["TOI2690_TRES_20220919.fits"])
    hdr_b1, ord_b1 = read_tres_orders(exofop["TOI2690_TRES_20210908.fits"])
    hdr_a, ord_a = read_tres_orders(exofop["TOI387_TRES_20190202.fits"])

    rv_obs_b2 = 18.181 - float(hdr_b2["BCV"])
    tpl = {}
    for idx, (w, f) in ord_b2.items():
        wn, fn = norm_spec(w, f)
        tpl[idx] = (wn / (1.0 + rv_obs_b2 / C_KMS), fn)

    # Clean optical TRES orders excluding broad Mg b (22), Na D (30), H-alpha (36)
    clean_tres_ords = [11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 23, 24, 25, 26, 27, 28, 29, 31, 32, 33, 34, 35]

    # 1. Control: TRES B1 BF
    bfs_b1 = []
    lags = None
    for idx in clean_tres_ords:
        wn, fn = norm_spec(*ord_b1[idx])
        lg, bf = broadening_function(wn, fn, *tpl[idx])
        if bf is not None:
            lags = lg
            bfs_b1.append(bf)
    bf_b1 = np.mean(bfs_b1, axis=0)
    v_b1 = lags + float(hdr_b1["BCV"])
    sel_b1 = np.abs(v_b1 - 18.3) < 15.0
    pb1, _ = curve_fit(lambda x, a, m, s, c: c + a * np.exp(-0.5 * ((x - m) / s) ** 2), v_b1[sel_b1], bf_b1[sel_b1], p0=[0.15, 18.3, 4.5, 0.0])

    # 2. TRES A (2019-02-02) BF + order bootstrap
    bfs_a = []
    for idx in clean_tres_ords:
        wn, fn = norm_spec(*ord_a[idx])
        lg, bf = broadening_function(wn, fn, *tpl[idx])
        if bf is not None:
            bfs_a.append(bf)
    bfs_a_arr = np.array(bfs_a)
    bf_a = np.mean(bfs_a_arr, axis=0)
    v_a = lags + float(hdr_a["BCV"])
    pa = fit_two_gauss(v_a, bf_a, -55.5, 124.5)
    nm_a = (np.abs(v_a - pa[1]) > 40.0) & (np.abs(v_a - pa[4]) > 35.0)
    sig_a = float(np.std(bf_a[nm_a]))
    bs_v1, bs_v2, bs_ar = [], [], []
    for _ in range(400):
        samp = bfs_a_arr[rng.integers(0, len(bfs_a_arr), len(bfs_a_arr))].mean(axis=0)
        try:
            po = fit_two_gauss(v_a, samp, -55.5, 124.5)
            bs_v1.append(po[1])
            bs_v2.append(po[4])
            bs_ar.append((po[3] * abs(po[5])) / (po[0] * abs(po[2])))
        except Exception:
            pass

    # Pure zero-template NIST atomic line stack check on TRES A & TRES B2
    v_nist = np.arange(-210.0, 210.5, 0.5)
    sub_a = {k: ord_a[k] for k in range(10, 38) if k not in (30, 36) and k in ord_a}
    n_lines_a, mn_nist_a = line_stack_ccf(sub_a, float(hdr_a["BCV"]), v_nist)
    bg_na = (np.abs(v_nist + 56.0) > 45.0) & (np.abs(v_nist - 124.0) > 35.0)
    sec_na = np.abs(v_nist - 124.0) < 15.0
    nist_tres_v2 = float(v_nist[sec_na][np.argmax(mn_nist_a[sec_na])])
    nist_tres_snr2 = float((np.max(mn_nist_a[sec_na]) - np.median(mn_nist_a[bg_na])) / np.std(mn_nist_a[bg_na]))

    # Order-22 Mg b check (explains why TRES single-order classification missed Ab)
    w22_a, f22_a = norm_spec(*ord_a[22])
    dv_mg = np.arange(-200.0, 200.5, 0.5)
    c22 = ccf_1d(w22_a, f22_a, *tpl[22], dv_mg)
    dv_mg_bary = dv_mg + float(hdr_a["BCV"])
    s22 = np.abs(dv_mg_bary - 124.0) < 15.0
    nm22 = (np.abs(dv_mg_bary + 56.0) > 35.0) & (np.abs(dv_mg_bary - 124.0) > 25.0)
    mgb_order22_snr2 = float(np.max(c22[s22]) / np.std(c22[nm22]))

    # 3. KiwiSpec A (2019-01-28a & b) BF + order bootstrap
    jd_lines = exofop["TOI387O-rw20190214JDs.txt"].read_text().strip().splitlines()
    jd_ka = float(jd_lines[0].split()[-1])
    jd_kb = float(jd_lines[1].split()[-1])
    arr_ka = np.loadtxt(exofop["TOI387S-rw20190128a.txt"])
    arr_kb = np.loadtxt(exofop["TOI387S-rw20190128b.txt"])
    k_ords = [18, 19, 20, 21, 23, 24, 25, 26, 27, 28, 29, 31, 32]

    kiwi_res = {}
    for key, wl, fl, jd in [
        ("a", arr_ka[:, 0], arr_ka[:, 2], jd_ka),
        ("b", arr_kb[:, 0], arr_kb[:, 2], jd_kb),
        ("coadd", arr_ka[:, 0], 0.5 * (arr_ka[:, 2] + np.interp(arr_ka[:, 0], arr_kb[:, 0], arr_kb[:, 2])), 0.5 * (jd_ka + jd_kb)),
    ]:
        t_utc = Time(jd, format="jd", scale="utc")
        bcv = float(STAR_A.radial_velocity_correction(obstime=t_utc, location=mjuo).to(u.km / u.s).value)
        bfs_k = []
        for idx in k_ords:
            wt, ft = tpl[idx]
            sel = (wl >= wt.min() - 5.0) & (wl <= wt.max() + 5.0)
            if sel.sum() < 200:
                continue
            wk, fk = norm_spec(wl[sel], fl[sel], n_poly=2)
            lg, bf = broadening_function(wk, fk, wt, ft)
            if bf is not None:
                bfs_k.append(bf)
        bk_arr = np.array(bfs_k)
        bf_k = np.mean(bk_arr, axis=0)
        v_k = lags + bcv
        pk = fit_two_gauss(v_k, bf_k, 85.0, -74.0)
        nm_k = (np.abs(v_k - pk[1]) > 40.0) & (np.abs(v_k - pk[4]) > 35.0)
        sig_k = float(np.std(bf_k[nm_k]))
        kv1, kv2, kar = [], [], []
        for _ in range(400):
            samp = bk_arr[rng.integers(0, len(bk_arr), len(bk_arr))].mean(axis=0)
            try:
                po = fit_two_gauss(v_k, samp, 85.0, -74.0)
                if abs(po[1] - 85.0) < 10.0 and abs(po[4] + 74.0) < 15.0:
                    kv1.append(po[1])
                    kv2.append(po[4])
                    kar.append((po[3] * abs(po[5])) / (po[0] * abs(po[2])))
            except Exception:
                pass
        kiwi_res[key] = {
            "jd_utc": jd,
            "bcv": bcv,
            "t_bjd_tcb_m_jd0": to_bjd_tcb_m_jd0(t_utc, STAR_A, mjuo),
            "v_grid": v_k,
            "bf": bf_k,
            "v1": float(pk[1]),
            "ev1": float(np.std(kv1)),
            "s1": float(abs(pk[2])),
            "snr1": float((pk[0] - pk[6]) / sig_k),
            "v2": float(pk[4]),
            "ev2": float(np.std(kv2)),
            "s2": float(abs(pk[5])),
            "snr2": float((pk[3] - pk[6]) / sig_k),
            "area_ratio": float((pk[3] * abs(pk[5])) / (pk[0] * abs(pk[2]))),
            "e_area_ratio": float(np.std(kar)),
        }

    # 4. Joint SB2 circular & elliptical fits with Gaia DR4 + RAVE DR6 + KiwiSpec + TRES
    t_g, v_g, s_g, _ = load_gaia_rv(parent_data, SID_A)
    t_r1 = to_bjd_tcb_m_jd0(Time("2004-01-10 11:33:26", scale="utc"), STAR_A, aao)
    t_r2 = to_bjd_tcb_m_jd0(Time("2005-10-12 17:26:52", scale="utc"), STAR_A, aao)
    t_tr = to_bjd_tcb_m_jd0(Time("2019-02-02T02:43:20", scale="utc"), STAR_A, flwo)
    t_ka = kiwi_res["a"]["t_bjd_tcb_m_jd0"]
    t_kb = kiwi_res["b"]["t_bjd_tcb_m_jd0"]

    v1_tr, ev1_tr = float(pa[1]), max(float(np.std(bs_v1)), 0.30)
    v2_tr, ev2_tr = float(pa[4]), max(float(np.std(bs_v2)), 0.50)
    v1_ka, ev1_ka = kiwi_res["a"]["v1"], max(kiwi_res["a"]["ev1"], 0.50)
    v2_ka, ev2_ka = kiwi_res["a"]["v2"], max(kiwi_res["a"]["ev2"], 1.30)
    v1_kb, ev1_kb = kiwi_res["b"]["v1"], max(kiwi_res["b"]["ev1"], 0.50)
    v2_kb, ev2_kb = kiwi_res["b"]["v2"], max(kiwi_res["b"]["ev2"], 1.40)

    # Zero-point-free direct K1+K2 at each quadrature using Gaia ephemeris
    r_g0 = least_squares(lambda p: (p[3] + p[2] * np.cos(2 * np.pi * (t_g - p[1]) / p[0]) - v_g) / s_g, [3.18284, 2343.5, 73.1, 18.5])
    P_g0, Tm_g0, K1_g0, gam_g0 = r_g0.x
    k12_tres = float((v2_tr - v1_tr) / abs(np.cos(2 * np.pi * (t_tr - Tm_g0) / P_g0)))
    ek12_tres = float(np.hypot(ev1_tr, ev2_tr) / abs(np.cos(2 * np.pi * (t_tr - Tm_g0) / P_g0)))
    t_km = kiwi_res["coadd"]["t_bjd_tcb_m_jd0"]
    k12_kiwi = float((kiwi_res["coadd"]["v1"] - kiwi_res["coadd"]["v2"]) / abs(np.cos(2 * np.pi * (t_km - Tm_g0) / P_g0)))
    ek12_kiwi = float(np.hypot(kiwi_res["coadd"]["ev1"], kiwi_res["coadd"]["ev2"]) / abs(np.cos(2 * np.pi * (t_km - Tm_g0) / P_g0)))

    # Model A: single K1 + free KiwiSpec zero-point offset
    def res_single_k1(p):
        P, Tm, K1, K2, gam, dz = p
        rg = (gam + K1 * np.cos(2 * np.pi * (t_g - Tm) / P) - v_g) / s_g
        rrv = (gam + K1 * np.cos(2 * np.pi * (np.array([t_r1, t_r2]) - Tm) / P) - np.array([94.73, -50.45])) / np.array([5.06, 1.77])
        rt1 = (gam + K1 * np.cos(2 * np.pi * (t_tr - Tm) / P) - v1_tr) / ev1_tr
        rt2 = (gam - K2 * np.cos(2 * np.pi * (t_tr - Tm) / P) - v2_tr) / ev2_tr
        rk1 = (gam + dz + K1 * np.cos(2 * np.pi * (np.array([t_ka, t_kb]) - Tm) / P) - np.array([v1_ka, v1_kb])) / np.array([ev1_ka, ev1_kb])
        rk2 = (gam + dz - K2 * np.cos(2 * np.pi * (np.array([t_ka, t_kb]) - Tm) / P) - np.array([v2_ka, v2_kb])) / np.array([ev2_ka, ev2_kb])
        return np.concatenate([rg, rrv, [rt1, rt2], rk1, rk2])

    f1 = least_squares(res_single_k1, [3.18284, 2343.503, 74.0, 107.0, 18.5, 1.5])
    c1 = float(np.sum(f1.fun**2))
    dof1 = len(f1.fun) - 6
    cov1 = np.linalg.inv(f1.jac.T @ f1.jac) * max(c1 / dof1, 1.0)

    # Model B: separate K1_single (Gaia+RAVE) and K1_resolved (TRES+KiwiSpec) + free KiwiSpec zero-point
    def res_sep_k1(p):
        P, Tm, K1g, K1h, K2, gam, dz = p
        rg = (gam + K1g * np.cos(2 * np.pi * (t_g - Tm) / P) - v_g) / s_g
        rrv = (gam + K1g * np.cos(2 * np.pi * (np.array([t_r1, t_r2]) - Tm) / P) - np.array([94.73, -50.45])) / np.array([5.06, 1.77])
        rt1 = (gam + K1h * np.cos(2 * np.pi * (t_tr - Tm) / P) - v1_tr) / ev1_tr
        rt2 = (gam - K2 * np.cos(2 * np.pi * (t_tr - Tm) / P) - v2_tr) / ev2_tr
        rk1 = (gam + dz + K1h * np.cos(2 * np.pi * (np.array([t_ka, t_kb]) - Tm) / P) - np.array([v1_ka, v1_kb])) / np.array([ev1_ka, ev1_kb])
        rk2 = (gam + dz - K2 * np.cos(2 * np.pi * (np.array([t_ka, t_kb]) - Tm) / P) - np.array([v2_ka, v2_kb])) / np.array([ev2_ka, ev2_kb])
        return np.concatenate([rg, rrv, [rt1, rt2], rk1, rk2])

    f2 = least_squares(res_sep_k1, [3.18284, 2343.503, 73.2, 74.8, 107.0, 18.5, 1.5])
    c2 = float(np.sum(f2.fun**2))
    dof2 = len(f2.fun) - 7
    cov2 = np.linalg.inv(f2.jac.T @ f2.jac) * max(c2 / dof2, 1.0)
    e2 = np.sqrt(np.diag(cov2))

    # Monte Carlo mass propagation for Model B (primary result) and Model A (sensitivity check)
    def mc_masses(x, cov, iK1, iK2):
        s = rng.multivariate_normal(x, cov, 20000)
        P, K1, K2 = s[:, 0], s[:, iK1], s[:, iK2]
        m1 = C_MASS * P * K2 * (K1 + K2) ** 2
        m2 = C_MASS * P * K1 * (K1 + K2) ** 2
        q = K1 / K2
        return {
            "q": float(np.mean(q)), "eq": float(np.std(q)),
            "K1_plus_K2": float(np.mean(K1 + K2)), "e_K1_plus_K2": float(np.std(K1 + K2)),
            "M1_sin3i": float(np.mean(m1)), "e_M1_sin3i": float(np.std(m1)),
            "M2_sin3i": float(np.mean(m2)), "e_M2_sin3i": float(np.std(m2)),
            "Mtot_sin3i": float(np.mean(m1 + m2)), "e_Mtot_sin3i": float(np.std(m1 + m2)),
        }

    # Elliptical SB2 test (Model B + ecosw, esinw)
    def kepler_sb2(t, P, T_max, ec, es, K, g, secondary=False):
        e = np.hypot(ec, es)
        w = np.arctan2(es, ec)
        M = (2 * np.pi * (t - T_max) / P - w) % (2 * np.pi)
        E = ecc_anomaly(M, e)
        nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
        we = w + np.pi if secondary else w
        return g + K * (np.cos(nu + we) + e * np.cos(we))

    def res_ecc(p):
        P, Tm, ec, es, K1g, K1h, K2, gam, dz = p
        if np.hypot(ec, es) > 0.3:
            return np.full(32, 1e3)
        rg = (kepler_sb2(t_g, P, Tm, ec, es, K1g, gam) - v_g) / s_g
        rrv = (kepler_sb2(np.array([t_r1, t_r2]), P, Tm, ec, es, K1g, gam) - np.array([94.73, -50.45])) / np.array([5.06, 1.77])
        rt1 = (kepler_sb2(np.array([t_tr]), P, Tm, ec, es, K1h, gam)[0] - v1_tr) / ev1_tr
        rt2 = (kepler_sb2(np.array([t_tr]), P, Tm, ec, es, K2, gam, True)[0] - v2_tr) / ev2_tr
        rk1 = (kepler_sb2(np.array([t_ka, t_kb]), P, Tm, ec, es, K1h, gam + dz) - np.array([v1_ka, v1_kb])) / np.array([ev1_ka, ev1_kb])
        rk2 = (kepler_sb2(np.array([t_ka, t_kb]), P, Tm, ec, es, K2, gam + dz, True) - np.array([v2_ka, v2_kb])) / np.array([ev2_ka, ev2_kb])
        return np.concatenate([rg, rrv, [rt1, rt2], rk1, rk2])

    fe = least_squares(res_ecc, [f2.x[0], f2.x[1], 0.0, 0.0, f2.x[2], f2.x[3], f2.x[4], f2.x[5], f2.x[6]])
    ce = float(np.sum(fe.fun**2))
    cove = np.linalg.inv(fe.jac.T @ fe.jac) * max(ce / (len(fe.fun) - 9), 1.0)
    ee = np.sqrt(np.diag(cove))
    e_val = float(np.hypot(fe.x[2], fe.x[3]))
    e_3sig = float(e_val + 3.0 * np.hypot(ee[2], ee[3]))

    return {
        "tres_b1_control_v": float(pb1[1]),
        "tres_a": {
            "t_bjd_tcb_m_jd0": t_tr,
            "v1": float(pa[1]), "ev1": float(np.std(bs_v1)), "s1": float(abs(pa[2])), "snr1": float((pa[0] - pa[6]) / sig_a),
            "v2": float(pa[4]), "ev2": float(np.std(bs_v2)), "s2": float(abs(pa[5])), "snr2": float((pa[3] - pa[6]) / sig_a),
            "area_ratio": float((pa[3] * abs(pa[5])) / (pa[0] * abs(pa[2]))),
            "e_area_ratio": float(np.std(bs_ar)),
            "nist_n_lines": n_lines_a, "nist_v2": nist_tres_v2, "nist_snr2": nist_tres_snr2,
            "mgb_order22_snr2": mgb_order22_snr2,
            "v_grid": v_a, "bf": bf_a,
        },
        "kiwi_a": kiwi_res,
        "direct_k1_plus_k2": {"tres": k12_tres, "e_tres": ek12_tres, "kiwi": k12_kiwi, "e_kiwi": ek12_kiwi},
        "fit_single_k1": {
            "P": float(f1.x[0]), "eP": float(np.sqrt(cov1[0, 0])),
            "Tmax": float(f1.x[1]), "K1": float(f1.x[2]), "eK1": float(np.sqrt(cov1[2, 2])),
            "K2": float(f1.x[3]), "eK2": float(np.sqrt(cov1[3, 3])),
            "gamma": float(f1.x[4]), "egamma": float(np.sqrt(cov1[4, 4])),
            "dz_kiwi": float(f1.x[5]), "edz_kiwi": float(np.sqrt(cov1[5, 5])),
            "chi2": c1, "dof": dof1,
            "masses": mc_masses(f1.x, cov1, 2, 3),
        },
        "fit_sep_k1": {
            "P": float(f2.x[0]), "eP": float(e2[0]),
            "Tmax": float(f2.x[1]), "eTmax": float(e2[1]),
            "K1_single": float(f2.x[2]), "eK1_single": float(e2[2]),
            "K1_hi": float(f2.x[3]), "eK1_hi": float(e2[3]),
            "K2_hi": float(f2.x[4]), "eK2_hi": float(e2[4]),
            "gamma": float(f2.x[5]), "egamma": float(e2[5]),
            "dz_kiwi": float(f2.x[6]), "edz_kiwi": float(e2[6]),
            "chi2": c2, "dof": dof2, "dchi2_vs_single": float(c1 - c2),
            "e_ellip": e_val, "e_3sigma_upper": e_3sig, "dchi2_ellip": float(c2 - ce),
            "masses": mc_masses(f2.x, cov2, 3, 4),
        },
        "plot_arrays": {
            "t_g": t_g, "v_g": v_g, "s_g": s_g,
            "t_rave": np.array([t_r1, t_r2]), "v_rave": np.array([94.73, -50.45]), "s_rave": np.array([5.06, 1.77]),
            "t_tr": t_tr, "v1_tr": v1_tr, "ev1_tr": ev1_tr, "v2_tr": v2_tr, "ev2_tr": ev2_tr,
            "t_kiwi": np.array([t_ka, t_kb]),
            "v1_kiwi": np.array([v1_ka, v1_kb]), "ev1_kiwi": np.array([ev1_ka, ev1_kb]),
            "v2_kiwi": np.array([v2_ka, v2_kb]), "ev2_kiwi": np.array([ev2_ka, ev2_kb]),
        },
    }


def analyze_bc_blending_and_b_limits(parent_data: Path, exofop: dict[str, Path]) -> dict:
    dA = load_gaia_transits(parent_data, SID_A, require_used=True)
    dB = load_gaia_transits(parent_data, SID_B, require_used=True)
    dC = load_gaia_transits(parent_data, SID_C, require_used=True)

    def fit_5_7(d: dict[str, np.ndarray], mask: np.ndarray) -> dict:
        t, th, f, w, e = d["t"][mask], np.radians(d["ang"][mask]), d["f"][mask], d["w"][mask], d["e"][mask]
        s, c = np.sin(th), np.cos(th)
        X5 = np.column_stack([s, c, f, s * t, c * t])
        X7 = np.column_stack([X5, 0.5 * s * t**2, 0.5 * c * t**2])
        b5, eb5, r5, c5 = wls(X5, w, e)
        b7, eb7, r7, c7 = wls(X7, w, e)
        sc5 = np.sqrt(max(c5 / (len(t) - 5), 1.0))
        sc7 = np.sqrt(max(c7 / (len(t) - 7), 1.0))
        return {
            "N": int(len(t)),
            "plx": float(b5[2]), "e_plx": float(eb5[2] * sc5),
            "pmra": float(b5[3]), "e_pmra": float(eb5[3] * sc5),
            "pmdec": float(b5[4]), "e_pmdec": float(eb5[4] * sc5),
            "rms_5p": float(np.std(r5)), "chi2_5p": c5, "red_chi2_5p": float(c5 / (len(t) - 5)),
            "chi2_7p": c7, "dchi2_7p": float(c5 - c7),
            "a_ra": float(b7[5]), "e_a_ra": float(eb7[5] * sc7),
            "a_dec": float(b7[6]), "e_a_dec": float(eb7[6] * sc7),
            "sig_a_dec": float(abs(b7[6]) / (eb7[6] * sc7)),
            "b5": b5,
        }

    sep_al_B = SEP_BC_ARCSEC * np.cos(np.radians(dB["ang"] - PA_BC_DEG))
    sep_al_C = SEP_BC_ARCSEC * np.cos(np.radians(dC["ang"] - PA_BC_DEG))
    clean_B = np.abs(sep_al_B) >= 0.5
    clean_C = np.abs(sep_al_C) >= 0.5

    res_A = fit_5_7(dA, np.ones(len(dA["t"]), bool))
    res_B_all = fit_5_7(dB, np.ones(len(dB["t"]), bool))
    res_B_clean = fit_5_7(dB, clean_B)
    res_C_all = fit_5_7(dC, np.ones(len(dC["t"]), bool))
    res_C_clean = fit_5_7(dC, clean_C)

    # Residuals against clean 5-parameter fits for matched B-C transits
    def res_against(d, b5):
        th = np.radians(d["ang"])
        X5 = np.column_stack([np.sin(th), np.cos(th), d["f"], np.sin(th) * d["t"], np.cos(th) * d["t"]])
        return d["w"] - X5 @ b5

    rB_cl = res_against(dB, res_B_clean["b5"])
    rC_cl = res_against(dC, res_C_clean["b5"])

    matched = []
    for i in range(len(dB["t"])):
        dt = np.abs(dC["t"] - dB["t"][i])
        j = int(np.argmin(dt))
        if dt[j] < 2e-5:
            matched.append((dB["t"][i] + 2017.5, dB["ang"][i], sep_al_B[i], rB_cl[i], dB["e"][i], rC_cl[j], dC["e"][j]))
    m_arr = np.array(matched)
    is_bl = np.abs(m_arr[:, 2]) < 0.5
    corr_bl = float(np.corrcoef(m_arr[is_bl, 3], m_arr[is_bl, 5])[0, 1])
    corr_cl = float(np.corrcoef(m_arr[~is_bl, 3], m_arr[~is_bl, 5])[0, 1])
    big = m_arr[is_bl & (np.abs(m_arr[:, 3]) > 0.05)]
    n_attract_B = int(np.sum(np.sign(big[:, 3]) == np.sign(big[:, 2])))
    n_attract_C = int(np.sum(np.sign(big[:, 5]) == -np.sign(big[:, 2])))
    med_ratio = float(np.median(-big[:, 5] / big[:, 3]))

    # Parallax tension A vs B (clean)
    plx_diff_clean_sig = abs(res_A["plx"] - res_B_clean["plx"]) / np.hypot(res_A["e_plx"], res_B_clean["e_plx"])

    # Star B RV stability (Gaia 2015-2019 + TRES 2021-2022 + CHIRON 2022)
    t_b, v_b, s_b, _ = load_gaia_rv(parent_data, SID_B)
    t_b_yr = (t_b + JD0 - JD_2017_5) / 365.25 + 2017.5
    wb = 1.0 / s_b**2
    mean_rv_b = float(np.sum(wb * v_b) / np.sum(wb))
    emean_rv_b = float(1.0 / np.sqrt(np.sum(wb)))
    X_lin = np.column_stack([np.ones_like(t_b_yr), t_b_yr - 2017.5])
    cov_lin = np.linalg.inv((X_lin.T * wb) @ X_lin)
    beta_lin = cov_lin @ ((X_lin.T * wb) @ v_b)

    # Measure CHIRON B RVs against TRES B2 rest-frame template
    hdr_b2, ord_b2 = read_tres_orders(exofop["TOI2690_TRES_20220919.fits"])
    rv_obs_b2 = 18.181 - float(hdr_b2["BCV"])
    tpl_b = {idx: (norm_spec(*ord_b2[idx])[0] / (1.0 + rv_obs_b2 / C_KMS), norm_spec(*ord_b2[idx])[1]) for idx in ord_b2}
    ctio = EarthLocation.of_site("ctio")
    dv_ch = np.arange(-15.0, 35.25, 0.25)
    chiron_rvs = []
    for fname in [
        "TOI2690_CHIRON_20220922.fits",
        "TOI2690_CHIRON_20220924.fits",
        "TOI2690_CHIRON_20221028.fits",
        "TOI2690_CHIRON_20221101.fits",
    ]:
        with fits.open(exofop[fname]) as hdul:
            hdr = hdul[0].header
            d = hdul[0].data
        t_mid = Time(hdr["DATE-OBS"], format="isot", scale="utc") + 0.5 * float(hdr["EXPTIME"]) * u.s
        bcv = float(STAR_B.radial_velocity_correction(obstime=t_mid, location=ctio).to(u.km / u.s).value)
        bjd = float((t_mid.tcb + t_mid.light_travel_time(STAR_B, "barycentric", location=ctio)).jd)
        rvs_ord = []
        for oi in range(5, 38):
            w, f = d[oi, :, 0].astype(float), d[oi, :, 1].astype(float)
            if (w[0] < 5910 and w[-1] > 5880) or (w[0] < 6575 and w[-1] > 6550) or (w[0] < 5185 and w[-1] > 5165):
                continue
            wn, fn = norm_spec(w, f)
            for wt, ft in tpl_b.values():
                if wt[0] < wn[0] and wt[-1] > wn[-1]:
                    c = ccf_1d(wn, fn, wt, ft, dv_ch)
                    if c is not None and c.max() > 0.45:
                        pk = int(np.argmax(c))
                        if 3 < pk < len(dv_ch) - 4:
                            pf = np.polyfit(dv_ch[pk - 3 : pk + 4], c[pk - 3 : pk + 4], 2)
                            rvs_ord.append(-pf[1] / (2.0 * pf[0]) + bcv)
                    break
        rvs_ord = np.array(rvs_ord)
        chiron_rvs.append({
            "date": t_mid.iso[:10],
            "bjd_tcb": bjd,
            "rv": float(np.median(rvs_ord)),
            "err": float(np.std(rvs_ord, ddof=1) / np.sqrt(len(rvs_ord))),
            "n_ord": int(len(rvs_ord)),
        })

    # Parse Zorro 832 nm sensitivity curve
    zorro_pts = []
    in_fit = False
    for line in exofop["TOI2690_zorro_832.dat"].read_text().splitlines():
        if "fit of angular separation" in line:
            in_fit = True
            continue
        if in_fit and line.strip() and not line.startswith("#"):
            a, b = map(float, line.split()[:2])
            zorro_pts.append((a, b))
    zorro_arr = np.array(zorro_pts)
    zorro_summary = {
        f"{sep:.2f}arcsec": float(np.interp(sep, zorro_arr[:, 0], zorro_arr[:, 1]))
        for sep in (0.10, 0.20, 0.50, 1.00)
    }

    for dct in (res_A, res_B_all, res_B_clean, res_C_all, res_C_clean):
        dct.pop("b5", None)

    return {
        "A_all": res_A,
        "B_all": res_B_all,
        "B_clean": res_B_clean,
        "C_all": res_C_all,
        "C_clean": res_C_clean,
        "parallax_A_vs_B_clean_sigma": float(plx_diff_clean_sig),
        "matched_bc": {
            "n_total": int(len(m_arr)),
            "n_blended": int(is_bl.sum()),
            "n_clean": int((~is_bl).sum()),
            "corr_blended": corr_bl,
            "corr_clean": corr_cl,
            "rms_B_blended": float(np.std(m_arr[is_bl, 3])),
            "rms_C_blended": float(np.std(m_arr[is_bl, 5])),
            "rms_B_clean": float(np.std(m_arr[~is_bl, 3])),
            "rms_C_clean": float(np.std(m_arr[~is_bl, 5])),
            "n_big_blended": int(len(big)),
            "n_attract_B": n_attract_B,
            "n_attract_C": n_attract_C,
            "median_neg_rC_over_rB": med_ratio,
        },
        "B_rv_stability": {
            "gaia_mean": mean_rv_b, "gaia_err": emean_rv_b,
            "gaia_slope_kms_yr": float(beta_lin[1]), "gaia_slope_err": float(np.sqrt(cov_lin[1, 1])),
            "tres_2021_09_08": 18.375, "tres_2022_09_19": 18.181,
            "chiron": chiron_rvs,
        },
        "zorro_832nm_dmag": zorro_summary,
        "plot_arrays": {
            "dB_year": dB["t"] + 2017.5, "dB_sep_al": sep_al_B, "dB_r_clean": rB_cl, "dB_e": dB["e"],
            "dC_year": dC["t"] + 2017.5, "dC_sep_al": sep_al_C, "dC_r_clean": rC_cl, "dC_e": dC["e"],
            "matched_arr": m_arr, "is_bl": is_bl,
        },
    }


def analyze_star_d(parent_data: Path) -> dict:
    dD = load_gaia_transits(parent_data, SID_D, require_used=True)
    t, th, f, w, e = dD["t"], np.radians(dD["ang"]), dD["f"], dD["w"], dD["e"]
    s, c = np.sin(th), np.cos(th)
    X5 = np.column_stack([s, c, f, s * t, c * t])
    P_yr, T_yr = P_D_DAYS / 365.25, T_D_DAYS / 365.25
    E = ecc_anomaly(2.0 * np.pi * (((t - T_yr) / P_yr) % 1.0), E_D)
    xx, yy = np.cos(E) - E_D, np.sqrt(1.0 - E_D**2) * np.sin(E)
    X9 = np.column_stack([X5, xx * s, yy * s, xx * c, yy * c])
    ej = np.hypot(e, 0.1225)  # Gaia DR4 astrometric_jitter

    sep_al_AD = SEP_AD_ARCSEC * np.cos(np.radians(dD["ang"] - PA_AD_DEG))
    sep_ac_AD = SEP_AD_ARCSEC * np.sin(np.radians(dD["ang"] - PA_AD_DEG))

    _, _, r5_all, c5_all = wls(X5, w, ej)
    _, _, r9_all, c9_all = wls(X9, w, ej)

    # Cut |sep_ac| >= 0.5"
    m_ac = np.abs(sep_ac_AD) >= 0.5
    _, _, r5_ac, c5_ac = wls(X5[m_ac], w[m_ac], ej[m_ac])
    _, _, r9_ac, c9_ac = wls(X9[m_ac], w[m_ac], ej[m_ac])

    # Harmonics 2..6 simultaneously with orbit (zero-jitter formal errors)
    H26 = np.column_stack([fn(k * th) for k in range(2, 7) for fn in (np.sin, np.cos)])
    _, _, r5_h, c5_h = wls(np.column_stack([X5, H26]), w, e)
    _, _, r9_h, c9_h = wls(np.column_stack([X9, H26]), w, e)

    # Leave-one-passage-out blind prediction
    lopo = []
    for k_hold, lab in [(0, "2017.1"), (1, "2018.6"), (2, "2020.1")]:
        tp = T_yr + k_hold * P_yr
        hold = np.abs(t - tp) < 45.0 / 365.25
        train = ~hold
        b5_tr, _, _, _ = wls(X5[train], w[train], ej[train])
        b9_tr, _, _, _ = wls(X9[train], w[train], ej[train])
        r5_h_p = w[hold] - X5[hold] @ b5_tr
        r9_h_p = w[hold] - X9[hold] @ b9_tr
        lopo.append({
            "passage": lab,
            "n_transits": int(hold.sum()),
            "rms_5p_mas": float(np.sqrt(np.mean(r5_h_p**2))),
            "rms_blind_orb_mas": float(np.sqrt(np.mean(r9_h_p**2))),
            "chi2_5p": float(np.sum((r5_h_p / ej[hold]) ** 2)),
            "chi2_blind_orb": float(np.sum((r9_h_p / ej[hold]) ** 2)),
            "years": (t[hold] + 2017.5).tolist(),
            "obs_5p": r5_h_p.tolist(),
            "pred_orb": (r5_h_p - r9_h_p).tolist(),
            "obs_minus_blind_orb": r9_h_p.tolist(),
            "err": e[hold].tolist(),
        })

    # D epoch-RV reflex test
    t_dv, v_dv, s_dv, rows_d = load_gaia_rv(parent_data, SID_D)
    a0_au = A0_D_MAS / PLX_D_MAS
    K1_dark = float((2.0 * np.pi * a0_au * np.sin(np.radians(INC_D_DEG))) / (P_D_DAYS * np.sqrt(1.0 - E_D**2)) * AU_PER_DAY_TO_KMS)
    T_D_jd0 = 2739.375 + T_D_DAYS

    def rv_reflex(ts, vs, ss):
        f_orb = kepler_rv(ts, P_D_DAYS, T_D_jd0, E_D, W_D_RAD, 1.0, 0.0)
        X = np.column_stack([np.ones_like(f_orb), f_orb])
        W = 1.0 / ss**2
        cov = np.linalg.inv((X.T * W) @ X)
        beta = cov @ ((X.T * W) @ vs)
        chi_c = float(np.sum(((vs - np.sum(W * vs) / np.sum(W)) / ss) ** 2))
        chi_o = float(np.sum(((vs - X @ beta) / ss) ** 2))
        return {
            "N": int(len(ts)),
            "gamma": float(beta[0]), "egamma": float(np.sqrt(cov[0, 0])),
            "K": float(beta[1]), "eK": float(np.sqrt(cov[1, 1])),
            "chi2_const": chi_c, "chi2_orb": chi_o, "dchi2": float(chi_c - chi_o),
        }

    t_18, v_18, s_18 = [], [], []
    for r in rows_d:
        if r["rv_validity_flag"].lower() == "true" or r["rv_invalid_reason"] == "768":
            t_18.append(float(r["obs_time_rv"]))
            v_18.append(float(r["radial_velocity"]))
            s_18.append(float(r["radial_velocity_error"]))

    return {
        "n_transits": int(len(t)),
        "min_abs_sep_al_AD_arcsec": float(np.min(np.abs(sep_al_AD))),
        "all_rms_5p": float(np.std(r5_all)), "all_rms_orb": float(np.std(r9_all)),
        "all_dchi2_jitter": float(c5_all - c9_all),
        "ac_cut_n": int(m_ac.sum()), "ac_cut_rms_orb": float(np.std(r9_ac)), "ac_cut_dchi2_jitter": float(c5_ac - c9_ac),
        "harmonics_2to6_5p_rms": float(np.std(r5_h)), "harmonics_2to6_orb_rms": float(np.std(r9_h)),
        "harmonics_2to6_dchi2_formal": float(c5_h - c9_h),
        "leave_one_passage_out": lopo,
        "rv_reflex": {
            "K1_dark_kms": K1_dark,
            "valid_6": rv_reflex(t_dv, v_dv, s_dv),
            "valid_plus_768_19": rv_reflex(np.array(t_18), np.array(v_18), np.array(s_18)),
        },
    }


def analyze_tess(tess_paths: dict[str, Path]) -> dict:
    P_toi = 4.1549988
    T0_toi = 2459167.712302 - 2457000.0

    def load_spoc(p: Path):
        with fits.open(p) as hdul:
            d = hdul[1].data
            t, f, q = np.array(d["TIME"], float), np.array(d["PDCSAP_FLUX"], float), np.array(d["QUALITY"], int)
            m = np.isfinite(t) & np.isfinite(f) & (q == 0)
            return t[m], f[m] / np.nanmedian(f[m])

    def load_qlp(p: Path, col: str = "KSPSAP_FLUX"):
        with fits.open(p) as hdul:
            d = hdul[1].data
            t, f, q = np.array(d["TIME"], float), np.array(d[col], float), np.array(d["QUALITY"], int)
            m = np.isfinite(t) & np.isfinite(f) & (q == 0)
            return t[m], f[m] / np.nanmedian(f[m])

    # TIC 92359852 SPOC S106-109 (2026)
    sec_peaks = {}
    ts_b, fs_b = [], []
    for sec in ("s0106", "s0107", "s0108", "s0109"):
        t, f = load_spoc(tess_paths[f"{sec}_92359852_spoc.fits"])
        ts_b.append(t)
        fs_b.append(f)
        oot = np.abs(((t - T0_toi + P_toi / 2) % P_toi) - P_toi / 2) > 0.12
        ls = LombScargle(t[oot], f[oot])
        fr, pw = ls.autopower(minimum_frequency=1.0 / 15.0, maximum_frequency=2.0, samples_per_peak=20)
        k = int(np.argmax(pw))
        mod = ls.model(t[oot], fr[k])
        sec_peaks[sec] = {
            "top_period_d": float(1.0 / fr[k]),
            "power": float(pw[k]),
            "semi_amp_ppt": float(np.ptp(mod) / 2.0 * 1e3),
        }

    t_b, f_b = np.concatenate(ts_b), np.concatenate(fs_b)
    oot_b = np.abs(((t_b - T0_toi + P_toi / 2) % P_toi) - P_toi / 2) > 0.12
    ls_all = LombScargle(t_b[oot_b], f_b[oot_b])
    fr_b, pw_b = ls_all.autopower(minimum_frequency=1.0 / 15.0, maximum_frequency=2.0, samples_per_peak=10)
    kb = int(np.argmax(pw_b))
    mod_b = ls_all.model(t_b[oot_b], fr_b[kb])

    # Individual TOI-2690.01 transits in S106-109
    def trap_local(x, t0, depth, dur, ing, c0, c1, c2):
        ax = np.abs(x - t0)
        d = np.where(ax <= dur / 2 - ing, depth, np.where(ax >= dur / 2, 0.0, depth * (dur / 2 - ax) / max(ing, 1e-4)))
        return (c0 + c1 * (x - t0) + c2 * (x - t0) ** 2) - d

    e_min = int(np.floor((t_b.min() - T0_toi) / P_toi))
    e_max = int(np.ceil((t_b.max() - T0_toi) / P_toi))
    eps, tmids, errs, deps = [], [], [], []
    for ep in range(e_min, e_max + 1):
        t_pred = T0_toi + ep * P_toi
        sel = np.abs(t_b - t_pred) < 0.25
        in_s = np.abs(t_b - t_pred) < 0.06
        if sel.sum() < 150 or in_s.sum() < 40:
            continue
        x, y = t_b[sel] - t_pred, f_b[sel]
        r = least_squares(
            lambda p: trap_local(x, *p) - y,
            [0.0, 0.020, 0.12, 0.02, 1.0, 0.0, 0.0],
            bounds=([-0.03, 0.005, 0.07, 0.003, 0.9, -1.0, -10.0], [0.03, 0.05, 0.18, 0.055, 1.1, 1.0, 10.0]),
        )
        cov = np.linalg.inv(r.jac.T @ r.jac) * np.std(r.fun) ** 2
        eps.append(ep)
        tmids.append(t_pred + r.x[0])
        errs.append(float(np.sqrt(cov[0, 0])))
        deps.append(float(r.x[1] * 1e3))

    # S04 & S31 QLP mean transit times for 8-yr baseline
    qlp_dts = {}
    for lbl, fn in [("s04", "s0004_92359852_qlp.fits"), ("s31", "s0031_92359852_qlp.fits")]:
        tq, fq = load_qlp(tess_paths[fn], "KSPSAP_FLUX")
        pha = ((tq - T0_toi + P_toi / 2) % P_toi) - P_toi / 2
        sel = np.abs(pha) < 0.20
        r = least_squares(
            lambda p: trap_local(pha[sel], p[0], p[1], p[2], p[3], p[4], 0.0, 0.0) - fq[sel],
            [0.0, 0.013, 0.12, 0.02, 1.0],
            bounds=([-0.03, 0.002, 0.05, 0.002, 0.95], [0.03, 0.05, 0.20, 0.06, 1.05]),
        )
        ep_q = int(np.round((np.median(tq) - T0_toi) / P_toi))
        qlp_dts[lbl] = (ep_q, T0_toi + ep_q * P_toi + float(r.x[0]))

    ep_full = np.concatenate([[qlp_dts["s04"][0], qlp_dts["s31"][0]], eps])
    tm_full = np.concatenate([[qlp_dts["s04"][1], qlp_dts["s31"][1]], tmids])
    er_full = np.concatenate([[0.0008, 0.0005], np.hypot(errs, 0.0005)])
    W = 1.0 / er_full**2
    X = np.column_stack([np.ones_like(ep_full), ep_full])
    cov = np.linalg.inv((X.T * W) @ X)
    b = cov @ ((X.T * W) @ tm_full)
    sc = np.sqrt(max(float(np.sum(((tm_full - X @ b) / er_full) ** 2)) / (len(ep_full) - 2), 1.0))
    eb = np.sqrt(np.diag(cov)) * sc
    res_min = (tm_full - X @ b) * 1440.0

    # Check A S04 SPOC eclipse null at A's conjunction phases
    t_a4, f_a4 = load_spoc(tess_paths["s0004_92359850_spoc.fits"])
    oot_a4 = np.abs(((t_a4 - T0_toi + P_toi / 2) % P_toi) - P_toi / 2) > 0.12
    ls_a4 = LombScargle(t_a4[oot_a4], f_a4[oot_a4])
    fr_a4, pw_a4 = ls_a4.autopower(minimum_frequency=1.0 / 15.0, maximum_frequency=2.0, samples_per_peak=20)
    ka4 = int(np.argmax(pw_a4))

    return {
        "S106_109_span_d": float(t_b.max() - t_b.min()),
        "S106_109_n_points": int(len(t_b)),
        "S106_109_top_period_d": float(1.0 / fr_b[kb]),
        "S106_109_top_power": float(pw_b[kb]),
        "S106_109_top_semi_amp_ppt": float(np.ptp(mod_b) / 2.0 * 1e3),
        "S106_109_by_sector": sec_peaks,
        "S106_109_n_transits": int(len(eps)),
        "S106_109_mean_depth_ppt": float(np.mean(deps)),
        "S106_109_odd_depth_ppt": float(np.mean(np.array(deps)[np.array(eps) % 2 == 1])),
        "S106_109_even_depth_ppt": float(np.mean(np.array(deps)[np.array(eps) % 2 == 0])),
        "S106_109_mean_omc_exofop_min": float(np.mean((np.array(tmids) - (T0_toi + np.array(eps) * P_toi)) * 1440.0)),
        "refined_P_d": float(b[1]),
        "refined_eP_d": float(eb[1]),
        "refined_T0_bjd_tdb": float(b[0] + 2457000.0),
        "refined_eT0_d": float(eb[0]),
        "S106_109_ttv_rms_min": float(np.std(res_min[2:])),
        "S04_A_top_period_d": float(1.0 / fr_a4[ka4]),
        "S04_A_top_power": float(pw_a4[ka4]),
    }


def make_diagnostic_figure(res_a: dict, res_bc: dict, res_d: dict, out_webp: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from PIL import Image

    plt.rcParams.update({
        "font.size": 8.5,
        "axes.linewidth": 0.8,
        "xtick.direction": "in",
        "ytick.direction": "in",
    })
    fig, axes = plt.subplots(2, 2, figsize=(10.6, 7.0), dpi=160)
    fig.subplots_adjust(hspace=0.33, wspace=0.26)

    # --- Panel A (top-left): Broadening Functions of Star A at opposite quadratures ---
    ax = axes[0, 0]
    vt, bft = res_a["tres_a"]["v_grid"], res_a["tres_a"]["bf"]
    vk, bfk = res_a["kiwi_a"]["coadd"]["v_grid"], res_a["kiwi_a"]["coadd"]["bf"]
    # Normalize each BF to its primary peak for clear side-by-side comparison, offset vertically
    bft_n = bft / np.max(bft)
    bfk_n = bfk / np.max(bfk)
    ax.plot(vk, bfk_n + 1.15, color="#1d4ed8", lw=1.3, label="KiwiSpec 2019-01-28 (φ=0.08)")
    ax.plot(vt, bft_n, color="#b91c1c", lw=1.3, label="TRES 2019-02-02 (φ=0.52)")
    ax.axvline(res_a["fit_sep_k1"]["gamma"], color="0.45", ls="--", lw=0.9, label=f"γ = {res_a['fit_sep_k1']['gamma']:+.1f} km/s")
    v1k, v2k, snr2k = res_a["kiwi_a"]["coadd"]["v1"], res_a["kiwi_a"]["coadd"]["v2"], res_a["kiwi_a"]["coadd"]["snr2"]
    v1t, v2t, snr2t = res_a["tres_a"]["v1"], res_a["tres_a"]["v2"], res_a["tres_a"]["snr2"]
    ax.annotate(f"Aa ({v1k:+.1f})", xy=(v1k, 2.16), xytext=(112, 2.02), fontsize=7.5, color="#1d4ed8",
                arrowprops=dict(arrowstyle="->", color="#1d4ed8", lw=0.7))
    ax.annotate(f"Ab ({v2k:+.1f}, {snr2k:.1f}σ)", xy=(v2k, 1.43), xytext=(-178, 1.66), fontsize=7.5, color="#1d4ed8",
                arrowprops=dict(arrowstyle="->", color="#1d4ed8", lw=0.7))
    ax.annotate(f"Aa ({v1t:+.1f})", xy=(v1t, 1.01), xytext=(-175, 0.86), fontsize=7.5, color="#b91c1c",
                arrowprops=dict(arrowstyle="->", color="#b91c1c", lw=0.7))
    ax.annotate(f"Ab ({v2t:+.1f}, {snr2t:.1f}σ)", xy=(v2t, 0.30), xytext=(52, 0.62), fontsize=7.5, color="#b91c1c",
                arrowprops=dict(arrowstyle="->", color="#b91c1c", lw=0.7))
    ax.set_xlim(-190, 195)
    ax.set_ylim(-0.15, 2.38)
    ax.set_xlabel("Barycentric radial velocity (km/s)")
    ax.set_ylabel("Normalized BF (offset)")
    ax.set_title("A: Double-lined (SB2) broadening functions", fontsize=9.2, fontweight="bold")
    ax.legend(loc="upper left", fontsize=7.0, frameon=False)

    # --- Panel B (top-right): Phase-folded SB2 orbit of Star A ---
    ax = axes[0, 1]
    fp = res_a["fit_sep_k1"]
    pa = res_a["plot_arrays"]
    P, Tm, gam, dz = fp["P"], fp["Tmax"], fp["gamma"], fp["dz_kiwi"]
    phase = lambda t: ((t - Tm) / P + 0.5) % 1.0 - 0.5
    ph_grid = np.linspace(-0.5, 0.5, 400)
    ax.plot(ph_grid, gam + fp["K1_hi"] * np.cos(2 * np.pi * ph_grid), color="#111827", lw=1.2, label=f"Aa (K₁ = {fp['K1_hi']:.1f} km/s)")
    ax.plot(ph_grid, gam - fp["K2_hi"] * np.cos(2 * np.pi * ph_grid), color="#dc2626", lw=1.2, ls="--", label=f"Ab (K₂ = {fp['K2_hi']:.1f} km/s)")
    ax.errorbar(phase(pa["t_g"]), pa["v_g"], pa["s_g"], fmt="o", ms=3.5, color="0.35", lw=0.7, label="Gaia DR4 Aa (24)")
    ax.errorbar(phase(pa["t_rave"]), pa["v_rave"], pa["s_rave"], fmt="s", ms=4.5, color="#047857", mfc="w", mew=1.1, lw=0.8, label="RAVE DR6 Aa (2)")
    ax.errorbar(phase(pa["t_tr"]), pa["v1_tr"], pa["ev1_tr"], fmt="^", ms=6.0, color="#111827", lw=1.0, label="TRES + KiwiSpec Aa")
    ax.errorbar(phase(pa["t_kiwi"]), pa["v1_kiwi"] - dz, pa["ev1_kiwi"], fmt="^", ms=6.0, color="#111827", lw=1.0)
    ax.errorbar(phase(pa["t_tr"]), pa["v2_tr"], pa["ev2_tr"], fmt="D", ms=5.5, color="#dc2626", mfc="w", mew=1.2, lw=1.0, label="TRES + KiwiSpec Ab")
    ax.errorbar(phase(pa["t_kiwi"]), pa["v2_kiwi"] - dz, pa["ev2_kiwi"], fmt="D", ms=5.5, color="#dc2626", mfc="w", mew=1.2, lw=1.0)
    ax.axhline(gam, color="0.65", ls=":", lw=0.8)
    ax.set_xlim(-0.52, 0.52)
    ax.set_ylim(-138, 152)
    ax.set_xlabel(f"Orbital phase (P = {P:.6f} d, 0 at Aa max RV)")
    ax.set_ylabel("Barycentric RV (km/s)")
    ax.set_title(f"A: SB2 orbit (q = {fp['masses']['q']:.3f}, M₁sin³i = {fp['masses']['M1_sin3i']:.2f} M☉)", fontsize=9.2, fontweight="bold")
    ax.legend(loc="lower center", ncol=2, fontsize=6.6, frameon=True, facecolor="white", framealpha=0.88, edgecolor="none")

    # --- Panel C (bottom-left): B & C mutual AL-blending proof ---
    ax = axes[1, 0]
    mb = res_bc["plot_arrays"]["matched_arr"]
    is_bl = res_bc["plot_arrays"]["is_bl"]
    ax.axhline(0, color="0.7", lw=0.7)
    ax.axvline(0, color="0.7", lw=0.7)
    ax.errorbar(mb[~is_bl, 3], mb[~is_bl, 5], xerr=mb[~is_bl, 4], yerr=mb[~is_bl, 6],
                fmt="o", ms=3.2, color="0.65", alpha=0.8, lw=0.6,
                label=f"Clean |Δw_AL| ≥ 0.5″ (N={int((~is_bl).sum())}, r={res_bc['matched_bc']['corr_clean']:+.2f})")
    ax.errorbar(mb[is_bl, 3], mb[is_bl, 5], xerr=mb[is_bl, 4], yerr=mb[is_bl, 6],
                fmt="s", ms=5.2, color="#b91c1c", lw=0.9,
                label=f"AL-blended |Δw_AL| < 0.5″ (N={int(is_bl.sum())}, r={res_bc['matched_bc']['corr_blended']:+.2f})")
    xs = np.linspace(-0.58, 0.25, 50)
    ax.plot(xs, -1.98 * xs, color="#1d4ed8", ls="--", lw=1.0, label="Expected −F_B/F_C = −1.98")
    ax.set_xlim(-0.62, 0.28)
    ax.set_ylim(-0.72, 0.85)
    ax.set_xlabel("Star B clean 5-param AL residual (mas)")
    ax.set_ylabel("Star C clean 5-param AL residual (mas)")
    ax.set_title("B & C: Spurious acceleration from AL blending", fontsize=9.2, fontweight="bold")
    ax.legend(loc="upper right", fontsize=6.8, frameon=False)

    # --- Panel D (bottom-right): Star D leave-one-passage-out blind prediction ---
    ax = axes[1, 1]
    colors = ["#1d4ed8", "#047857", "#b91c1c"]
    for col, pas in zip(colors, res_d["leave_one_passage_out"], strict=True):
        ax.errorbar(
            pas["pred_orb"], pas["obs_5p"], yerr=pas["err"],
            fmt="o", ms=5.5, color=col, lw=0.9,
            label=f"Hold out {pas['passage']} (N={pas['n_transits']}, rms {pas['rms_5p_mas']:.2f}→{pas['rms_blind_orb_mas']:.2f} mas)",
        )
    lim = np.linspace(-1.7, 1.5, 50)
    ax.plot(lim, lim, color="0.4", ls="--", lw=1.0, label="1:1 blind prediction")
    ax.axhline(0, color="0.8", lw=0.6)
    ax.axvline(0, color="0.8", lw=0.6)
    ax.set_xlim(-1.65, 1.45)
    ax.set_ylim(-1.65, 1.65)
    ax.set_xlabel("Blind orbit prediction from other passages (mas)")
    ax.set_ylabel("Observed 5-param AL shift at held-out periastron (mas)")
    ax.set_title("D: Blind periastron cross-validation (min |Δw_AL| = 1.01″)", fontsize=9.2, fontweight="bold")
    ax.legend(loc="upper left", fontsize=6.7, frameon=False)

    out_webp.parent.mkdir(parents=True, exist_ok=True)
    tmp_png = out_webp.with_suffix(".tmp.png")
    fig.savefig(tmp_png, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    im = Image.open(tmp_png).convert("RGB")
    im.save(out_webp, "WEBP", quality=82, method=6)
    tmp_png.unlink(missing_ok=True)


def main() -> None:
    iers.conf.auto_download = False
    ap = argparse.ArgumentParser(description="Multi-archive SB2 + astrometry + TESS audit of HIP 16212")
    ap.add_argument("--cache-dir", type=Path, default=None, help="Cache directory for downloaded ExoFOP/MAST files")
    ap.add_argument("--skip-tess", action="store_true", help="Skip downloading/analyzing MAST TESS light curves")
    args = ap.parse_args()

    repo_root = Path(__file__).resolve().parents[5]
    parent_data = repo_root / "findings" / "code" / "hip-16212-septuple" / "data"
    out_json = Path(__file__).resolve().parent / "audit_summary.json"
    out_webp = repo_root / "findings" / "followups" / "hip-16212-septuple" / "assets" / "sb2-a-and-astrometry-audit" / "figure.webp"

    cache_dir = args.cache_dir if args.cache_dir is not None else Path(tempfile.gettempdir()) / "hip16212_audit_cache"
    exofop = ensure_exofop(cache_dir)

    res_a = analyze_star_a_sb2(parent_data, exofop)
    res_bc = analyze_bc_blending_and_b_limits(parent_data, exofop)
    res_d = analyze_star_d(parent_data)
    res_tess = None if args.skip_tess else analyze_tess(ensure_tess(cache_dir))

    make_diagnostic_figure(res_a, res_bc, res_d, out_webp)

    # Strip large arrays before JSON serialization
    summary = {
        "star_a_sb2": {
            "tres_b1_control_v": res_a["tres_b1_control_v"],
            "tres_a": {k: v for k, v in res_a["tres_a"].items() if k not in ("v_grid", "bf")},
            "kiwi_a": {kk: {k: v for k, v in vv.items() if k not in ("v_grid", "bf")} for kk, vv in res_a["kiwi_a"].items()},
            "direct_k1_plus_k2": res_a["direct_k1_plus_k2"],
            "fit_single_k1": res_a["fit_single_k1"],
            "fit_sep_k1": res_a["fit_sep_k1"],
        },
        "star_bc_audit": {k: v for k, v in res_bc.items() if k != "plot_arrays"},
        "star_d_audit": res_d,
        "tess_audit": res_tess,
        "figure_bytes": out_webp.stat().st_size,
    }
    out_json.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    # Concise terminal summary
    fp = res_a["fit_sep_k1"]
    m = fp["masses"]
    print("=== STAR A SB2 ===")
    print(f"TRES 2019-02-02: Aa={res_a['tres_a']['v1']:+.2f}±{res_a['tres_a']['ev1']:.2f}, Ab={res_a['tres_a']['v2']:+.2f}±{res_a['tres_a']['ev2']:.2f} km/s (SNR {res_a['tres_a']['snr2']:.1f}, NIST SNR {res_a['tres_a']['nist_snr2']:.1f}, Mg b ord22 SNR {res_a['tres_a']['mgb_order22_snr2']:.1f})")
    print(f"KiwiSpec 2019-01-28 (a+b): Aa={res_a['kiwi_a']['coadd']['v1']:+.2f}±{res_a['kiwi_a']['coadd']['ev1']:.2f}, Ab={res_a['kiwi_a']['coadd']['v2']:+.2f}±{res_a['kiwi_a']['coadd']['ev2']:.2f} km/s (SNR {res_a['kiwi_a']['coadd']['snr2']:.1f})")
    print(f"Joint SB2: P={fp['P']:.7f}±{fp['eP']:.7f} d, K1_hi={fp['K1_hi']:.2f}±{fp['eK1_hi']:.2f}, K1_single={fp['K1_single']:.2f}±{fp['eK1_single']:.2f}, K2={fp['K2_hi']:.2f}±{fp['eK2_hi']:.2f}, gamma={fp['gamma']:+.2f}±{fp['egamma']:.2f}")
    print(f"Masses: q={m['q']:.4f}±{m['eq']:.4f}, M_Aa sin^3 i={m['M1_sin3i']:.3f}±{m['e_M1_sin3i']:.3f}, M_Ab sin^3 i={m['M2_sin3i']:.3f}±{m['e_M2_sin3i']:.3f} Msun, e<{fp['e_3sigma_upper']:.3f} (3sig)")
    print("\n=== STAR B & C ASTROMETRY AUDIT ===")
    print(f"B all (N={res_bc['B_all']['N']}): a_Dec={res_bc['B_all']['a_dec']:+.4f}±{res_bc['B_all']['e_a_dec']:.4f} ({res_bc['B_all']['sig_a_dec']:.1f}σ), rms={res_bc['B_all']['rms_5p']:.4f}")
    print(f"B clean (|sep_al|>=0.5\", N={res_bc['B_clean']['N']}): a_Dec={res_bc['B_clean']['a_dec']:+.4f}±{res_bc['B_clean']['e_a_dec']:.4f} ({res_bc['B_clean']['sig_a_dec']:.1f}σ), rms={res_bc['B_clean']['rms_5p']:.4f}, plx={res_bc['B_clean']['plx']:.4f}±{res_bc['B_clean']['e_plx']:.4f} (A vs B_clean {res_bc['parallax_A_vs_B_clean_sigma']:.1f}σ)")
    print(f"C all -> clean: rms {res_bc['C_all']['rms_5p']:.4f} -> {res_bc['C_clean']['rms_5p']:.4f}, a_Dec {res_bc['C_all']['a_dec']:+.4f} ({res_bc['C_all']['sig_a_dec']:.1f}σ) -> {res_bc['C_clean']['a_dec']:+.4f} ({res_bc['C_clean']['sig_a_dec']:.1f}σ)")
    print(f"Matched B-C AL-blended (N={res_bc['matched_bc']['n_blended']}): corr={res_bc['matched_bc']['corr_blended']:+.3f} (clean N={res_bc['matched_bc']['n_clean']}: corr={res_bc['matched_bc']['corr_clean']:+.3f}), med(-rC/rB)={res_bc['matched_bc']['median_neg_rC_over_rB']:.2f}")
    print("\n=== STAR D AUDIT ===")
    print(f"Min |sep_al(A-D)|={res_d['min_abs_sep_al_AD_arcsec']:.2f}\"; 9p+H2..6 dchi2={res_d['harmonics_2to6_dchi2_formal']:.1f}; LOPO blind rms: " +
          ", ".join(f"{p['passage']}: {p['rms_5p_mas']:.2f}->{p['rms_blind_orb_mas']:.2f}" for p in res_d["leave_one_passage_out"]))
    print(f"D epoch RVs: K1_dark={res_d['rv_reflex']['K1_dark_kms']:.2f} km/s; valid-6 K={res_d['rv_reflex']['valid_6']['K']:+.1f}±{res_d['rv_reflex']['valid_6']['eK']:.1f}; 19-pt K={res_d['rv_reflex']['valid_plus_768_19']['K']:+.1f}±{res_d['rv_reflex']['valid_plus_768_19']['eK']:.1f}")
    if res_tess:
        print("\n=== TESS AUDIT ===")
        print(f"S106-109 (2026) B+C: top P={res_tess['S106_109_top_period_d']:.4f} d (amp {res_tess['S106_109_top_semi_amp_ppt']:.1f} ppt); TOI-2690.01 8-yr P={res_tess['refined_P_d']:.8f}±{res_tess['refined_eP_d']:.8f} d, TTV rms={res_tess['S106_109_ttv_rms_min']:.2f} min")
    print(f"\nWrote {out_json} and {out_webp} ({out_webp.stat().st_size/1024:.1f} KB)")


if __name__ == "__main__":
    main()
