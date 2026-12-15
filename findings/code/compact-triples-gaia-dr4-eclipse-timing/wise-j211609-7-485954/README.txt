WISE J211609.7+485954: eclipse times against the light-travel-time curve of a Gaia DR4 outer orbit
==================================================================================================

Candidate triple (project case 50). Gaia DR4 2165810380836234624 (TIC 62602104, WISE J211609.7+485954,
VSX EA, inner period 0.4211999 d) has a Gaia DR4 two-body astrometric orbit with P = 214.24 d. If the
eclipsing pair circles a dim third star, the eclipse times must follow the light-travel-time curve of
that orbit. The scripts here fit the measured eclipse times with that curve, scaled by one number s
(|s| = 1 is the size the light centre predicts for a dark third body; on a sky orbit only |s| counts,
the sign of the Gaia omega is not fixed). They then fit a free light-time orbit to the same times and
work out the mass and the light of the third body.

The kit starts from the eclipse times that the project's fresh review measured (it does not redo the
photometry) plus Gaia DR4 table rows and the ZTF light curve of the target. Nothing is read from
outside this directory and no script uses the network.

1. Files
--------
data/gaia_dr4_nss_two_body_orbit.csv
    The two nss_two_body_orbit rows of the source from the Gaia DR4 archive, all columns, unchanged:
    the Orbital row (astrometric outer orbit: period 214.2445 d, eccentricity 0.3096, omega 54.40 deg,
    t_periastron -4.859 d from J2017.5, a0 0.44868 mas, inclination 88.08 deg, parallax 4.1177 mas, and
    the errors) and the EclipsingBinary row (inner pair; g_luminosity_ratio 0.914 is used). Columns that
    do not apply to a solution type are empty. t_periastron is in days from J2017.5 = JD 2457936.875,
    that is BTJD 936.875 (BTJD = BJD_TDB - 2457000).
data/gaia_dr4_vari_eclipsing_binary.csv
    The row of the source in vari_eclipsing_binary of Gaia DR4, all columns, unchanged. The script
    third_body.py reads derived_primary_ecl_depth (0.5947 mag, G band).
data/tess_chunks.csv
    Eclipse times from the TESS sectors 15, 16, 55, 56, 76, 82, 83 (full-frame cutouts), measured by the
    review from its own aperture photometry of TESScut pixels with its own barycentric time stamps.
    One row per chunk and kind. The sectors are cut into equal parts no shorter than P_out / 8; chunk
    is sector.part (15.0 is sector 15, first part). kind: both = primary and secondary minima fitted
    together (the rows the scripts use), prim, sec = that minimum alone. t_mid: mean time of the chunk,
    BTJD. n: points used; n_ev: eclipses in the chunk. d: shift of a Fourier template of the eclipse
    against the ephemeris P 0.4211999159 d, T0 BTJD 1711.40684 (seconds, positive = late). e: error of
    d in seconds, the larger of e_formal (curvature of chi-square, scaled by the residuals) and e_boot
    (spread over 300 resamplings of the eclipses). cycle: eclipse cycle of t_mid since T0.
data/ztf_chunks.csv
    The same for ZTF (g, r, i of the target, fields 769 and 1805), chunks of P_out / 8 = 26.8 d.
    Only 2018 to 2020 have enough points per chunk. n_in: points inside an eclipse. Times are mid
    exposure, MJD (UTC) converted to BJD_TDB at Palomar with astropy; a constant offset of the ZTF
    stamps goes into the offset of the series in the fit. chunk is a window number; t_mid is BTJD.
data/ztf_target_lightcurve.csv
    The ZTF light curve of the target (IRSA ZTF light-curve service, 10 arcsec cone, the objects at
    the target position): 2,687 points with catflags 0 and magerr < 0.2, five ZTF objects (one per
    field, filter and CCD). Columns: oid (ZTF object id), filtercode (zg, zr, zi), btjd (BJD_TDB -
    2457000, light-time corrected to the barycentre with astropy at Palomar for the target position),
    mag, magerr. Values are kept at full precision on purpose: the block bootstrap of ztf_all_points.py
    changes in its second decimal if mag or magerr are rounded to nine digits.
data/eem_dwarf_mass_MG.csv
    Spectral type, mass (solar masses) and M_G of main-sequence dwarfs, the 72 rows with both values
    of E. Mamajek's "A Modern Mean Dwarf Stellar Color and Effective Temperature Sequence", version
    2022.04.16 (after Pecaut & Mamajek 2013, ApJS 208, 9), sorted by mass.

scripts/orbit_util.py
    Shared code, not run on its own. Reads the Gaia orbit from the CSV, the Kepler solver, the
    light-time curve tau(t) for s = 1 (a0 / parallax * sin i * (1 - e^2) sin(nu + omega) / (1 + e cos nu)
    / c, in seconds), weighted fits, the per-series error scale (sqrt(max(1, chi2 / (n - 1))) of the
    light-time fit, iterated), and the CSV reader.
scripts/timing_fits.py
    Model: an offset per series plus a slope in the cycle number plus s tau(t), the Gaia orbit held.
    TESS chunks: fall in chi-square against the line, s with formal and jackknife (over chunks) errors,
    phase control (2,000 shifted periastron times; counts those with at least the same fall and
    0.4 <= |s| <= 11); the residuals. TESS + ZTF together and ZTF alone (chunks). A period scan with
    the Gaia e and omega and the periastron free. A free light-time orbit (P, e, omega, periastron,
    amplitude, offsets, slope) on TESS + ZTF times, 240 starts, errors from the Jacobian.
scripts/ztf_all_points.py
    s from every ZTF point of the target at once, no chunks. Per filter a Fourier template of the
    eclipses (points within 0.15 in phase of either minimum) with per-object offsets; the time of
    each point is shifted by c0 + c1 n + s tau and (c0, c1, s) found by non-linear least squares with
    the templates held (two passes). Formal error, block bootstrap over P_out / 8 windows (300), the
    years 2018 to 2020 and 2021 to 2025 apart, and a phase control with 300 shifted periastron times.
scripts/robustness_bias.py
    A: jackknife over the 7 TESS sectors, and a bootstrap that resamples whole sectors (2,000), for
    TESS and for TESS + ZTF (ZTF by year). B: bias of s when the Gaia elements are held. Times are
    simulated on the TESS chunk epochs for a true s of 1.0 and 1.5 with Gaussian noise of the scaled
    errors and the true orbit drawn within the Gaia errors (P, e, periastron, omega, a0, independent),
    then fitted with the Gaia elements held; 2,000 draws each.
scripts/third_body.py
    For pair masses 0.8 to 1.1 solar masses: the pair's orbit |s| a0 / parallax, the third-body mass
    from Kepler's law, the third body's light share (two branches, f (1 - 1/|s|) and f (1 + 1/|s|)),
    the light share of a main-sequence star of that mass, the upper bound on the third light from the
    primary eclipse depth, and the dynamical delay (Borkovits et al. 2016, eq. 12).
expected/
    The text each script printed (timing_fits.txt, ztf_all_points.txt, robustness_bias.txt,
    third_body.txt). Every script uses fixed random seeds and a second run gives the same text.

2. How to run
-------------
From any directory (the scripts find data/ by their own location):
    python3 scripts/timing_fits.py
    python3 scripts/ztf_all_points.py
    python3 scripts/robustness_bias.py
    python3 scripts/third_body.py
Each prints to the terminal. Run time on a 12-core workstation with the four scripts started at the same time (one core each): about
4 to 5 minutes for timing_fits.py, 4 to 5 minutes for ztf_all_points.py, 1 minute for robustness_bias.py,
under 1 second for third_body.py. Memory: under 100 MB each. The scripts set one BLAS thread. The block bootstrap of the 2021 to 2025
fit is the most delicate number: it depends on the last digits of the data and on the Python and
library versions, so compare with expected/ using the versions of section 4.

3. What the output shows (headline numbers)
-------------------------------------------
timing_fits.py, TESS, Gaia orbit held: fall in chi-square 99.0, s -1.500 +- 0.151 (formal), jackknife
over chunks 0.274, phase control 0 of 2,000. robustness_bias.py: jackknife over sectors 0.300.
timing_fits.py, ZTF chunks alone (2018 to 2020): s -1.40 +- 0.37 (jackknife error; formal 0.36). ztf_all_points.py: all ZTF points
s -1.28 +- 0.26 (block bootstrap error; formal 0.22); 2021 to 2025 alone -1.38 +- 0.52 (block bootstrap).
timing_fits.py, free orbit on TESS + ZTF times: P 211.4 +- 1.4 d, e 0.44 +- 0.23, amplitude 89.8 +- 15.8 s
(the Gaia orbit at |s| 1 gives 54.3 s), omega 234 deg against the Gaia 54 deg (turned by 180 degrees).
robustness_bias.py: a fit with the Gaia orbit held returns a median of 1.37 for a true s of 1.5 (0.91
for 1.0), so the held elements bias |s| low. third_body.py: for a pair of 0.8 to 1.1 solar masses
the third body has 0.24 to 0.33 solar masses (|s| 1.5 to 1.65) and gives 7 to 10% of the light, as a
main-sequence star of that mass would (5 to 14%); the other sign would need 35 to 40%, but the
primary depth allows at most 19%.

4. Python packages
------------------
Python 3.14.10, numpy 2.5.4, scipy 1.18.1. Only these two and the standard library are used.
The ZTF and TESS times were prepared with astropy; the kit does not need it.
