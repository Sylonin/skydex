V572 Lyr compact triple candidate: eclipse times, Gaia DR4 rows, and the scripts that reproduce the numbers
==========================================================================================================

Star: V572 Lyr, Gaia DR4 2114453601444545024, TIC 7849727. An eclipsing pair of 0.9933 days. Gaia DR4 gives its
light centre an orbit of 245.8 days on the sky (nss_two_body_orbit, solution Orbital) and the pair a
double-lined eclipsing velocity orbit (solution EclipsingSpectroSB2). The kit tests whether the TESS eclipse
times of the pair follow the light-travel-time curve of that outer orbit. Project page:
https://stellar.sperg.net/finds/42-v572-lyr (the project calls it case 42, search gaia-orbit-eclipse-timing).

The kit starts from the eclipse times that the project's review measured from the SPOC 2-minute light curves
(the light curves themselves are not in the kit) and from the Gaia DR4 rows. No script reads anything but
the files in data/. Nothing uses the network. Python 3 with numpy, scipy and pandas. All random draws use
fixed seeds, so the output is the same on every run.

1. Run
------
All paths are relative to the scripts, so run them from any directory, for example from the directory that
holds this README:
    python3 scripts/etv_fit.py
    python3 scripts/sector_fit.py
    python3 scripts/timing_orbit.py
    python3 scripts/astrometry.py
    python3 scripts/elements_compare.py
    python3 scripts/rv_fit.py
    python3 scripts/plot_points.py
Each script prints to the screen; expected/<name>.txt holds what it printed. plot_points.py also writes
expected/plot_points.csv and expected/plot_model.csv (it overwrites them).
Run time on one laptop core pair, in seconds: etv_fit 50, sector_fit 9, timing_orbit 74, astrometry 23,
elements_compare 77, rv_fit 55, plot_points 2; about 5 minutes together. Memory about 150 MB each.

2. Files
--------
data/tess_minima.csv    (60 KB)
    The eclipse times. One row per eclipse, 418 rows, 9 TESS sectors (14, 26, 40, 52, 53, 54, 74, 79, 80), as
    measured by the project's review: each eclipse, primary (P) and secondary (S), fitted alone in a window of
    +-0.11 d with a 60-harmonic template of the folded SPOC PDCSAP light curve (quality flag 0). Times are
    BTJD = BJD_TDB - 2457000 at the star (TIMEREF SOLARSYSTEM, TIMESYS TDB in every TESS file).
      sector       TESS sector
      kind         P primary eclipse, S secondary eclipse
      cycle        cycle number from the linear ephemeris (0 = the primary at BTJD 1684.1636; secondaries at x.5)
      t_pred       time predicted by the linear ephemeris P 0.9933039768 d, T0 1684.1635638 (BTJD)
      t_min        fitted time of minimum (BTJD)
      err          formal error of t_min (days)
      rms          rms of the fit residuals (normalised flux)
      n            number of 2-minute points in the window
      depth_scale  depth of the eclipse relative to the template
      o_c          t_min - t_pred (days)
      keep         true for the 418 rows the fits use (all 418 pass the clipping at 5 robust sigma)
data/gaia_dr4_nss_two_body_orbit.csv   (5 KB)
    The two rows of the Gaia DR4 table nss_two_body_orbit for this source, with every column of the archive
    table, unchanged: solution_type Orbital (the sky orbit: period 245.751 d, eccentricity 0.1757,
    t_periastron 1.810 d after J2017.5 (BTJD 936.875), arg_periastron 19.06 deg, inclination 77.38 deg,
    semi_major_axis 0.2802 mas, parallax 2.4119 mas, and their errors) and solution_type EclipsingSpectroSB2
    (period 0.993304 d, semi_amplitude_primary 132.3 km/s, mass_ratio 0.836, inclination 76.18 deg).
data/gaia_dr4_epoch_astrometry.csv   (132 KB)
    Gaia DR4 epoch astrometry of the source (94 transits, 940 rows). The VOTable of the Gaia archive
    (table epoch_astrometry) was unnested: one row per CCD, ten rows per transit, ccd_index 0 = SM, 1 to 9 =
    AF1 to AF9. Only the columns the scripts read are kept; the values are copied unchanged. Empty cell =
    no value (9 transits have none). Units and descriptions are those of the VOTable.
      transit_id             transit identifier
      ccd_index              0 to 9
      obs_time_tcb           effective observing time of the CCD, TCB, ns since J2010.0
      obs_time_bary_corr     barycentric correction to obs_time_tcb (ns), one value per transit
      scan_pos_angle         position angle of the scan (deg)
      parallax_factor_al     parallax factor along scan, one value per transit
      centroid_pos_al        along-scan local plane coordinate w of the image centroid (mas)
      centroid_pos_error_al  standard error of centroid_pos_al (mas)
      used_by_agis_al        whether the CCD transit was used in AL by AGIS-DR4 (true/false)
      multipeak, blended     image flags of the transit (true/false), one value per transit
data/gaia_dr4_epoch_rv_double.csv   (3 KB)
    Gaia DR4 epoch radial velocities of the two stars of the pair (table epoch_parameters_rvs, double-lined
    solution), 18 transits, columns copied unchanged:
      transit_id
      obs_time_rv            barycentric observing time, days since J2010.0 (TCB); BTJD = obs_time_rv - 1802.5
      obs_time_bary_corr     barycentric correction (ns)
      radial_velocity_primary, radial_velocity_primary_error, rv_validity_flag_primary
      radial_velocity_secondary, radial_velocity_secondary_error, rv_validity_flag_secondary
      is_reordered           flag that the primary and secondary velocities have been swapped
scripts/v572lib.py
    Shared code: reads the Gaia DR4 row and the eclipse times, the light-time model, the straight-line fit and
    the shape-free fit of the eclipse times (period, eccentricity, argument of periastron, time of
    periastron and amplitude free).
scripts/etv_fit.py
    The model of each eclipse time is t = T0 + P E + (offset of the secondaries) + s tau(t). tau is the light
    time of the Gaia DR4 orbit of the pair (s = 1 is the size a dark third body gives; on a sky orbit only |s|
    counts). Fit 1: the DR4 elements held, s free, one row per eclipse. Fit 2: attenuation of s. If the true
    elements differ from DR4 within the DR4 errors, a true s of 1 is fitted as less than 1 when the elements
    are held at DR4. 20,000 simulated series (uncorrelated normal draws of P, e, w, tp; noise from the scaled
    errors). The Monte Carlo error of the median is about 0.003.
scripts/sector_fit.py
    The same fit on one time per sector and eclipse kind (18 times, error scale from chi2/dof 1), the leave
    one sector out fits, and a phase control with 2,000 shifted periastron times (seed 422).
scripts/timing_orbit.py
    The outer orbit from the eclipse times alone, shape free, with errors by a jackknife over the 9 sectors,
    and its amplitude against a sin i / c of the Gaia orbit.
scripts/astrometry.py
    Transit means of the Gaia epoch positions, the five-parameter fit, the fit with jerk, the orbit at the DR4
    P, e, tp, and the orbit with P, e, tp free (draws of seed 4242). elements_compare.py imports it.
scripts/elements_compare.py
    Compares the outer-orbit elements P, e cos w, e sin w and the mean longitude from the eclipse times with
    those of the own astrometric fit and with the DR4 elements (chi-square with 4 degrees of freedom).
scripts/rv_fit.py
    Fits the 18 double-lined epochs of both stars with the inner orbit plus k times the outer velocity of the
    pair, on the Gaia orbit and on the orbit of the eclipse times; jitter per star; 2,000 bootstrap draws
    (seed 4244).
scripts/plot_points.py
    Writes the data of the eclipse-time plot (see 4).
expected/
    The text each script printed on a fresh copy of this kit, and the two plot files. A second run on another
    fresh copy gave identical files.

3. Numbers the scripts give (expected/*.txt)
--------------------------------------------
etv_fit.py (418 eclipses, Gaia DR4 elements held):
    error scale 1.37; chi2 11,310.1 for a straight ephemeris, 414.0 with the light time; fall 10,896.1
    s -0.923 +- 0.064 (jackknife over sectors; the formal error is 0.009)
    attenuation, true s 1, elements drawn within the DR4 errors: fitted s median 0.912, mean 0.818, 16 to 84% 0.611
    to 1.004 (simulation, so the last digit changes with the seed and the number of draws: 40,000 draws give
    a median 0.913 and 0.615 to 1.003)
sector_fit.py (18 sector times): error scale 1.68; fall 2,425.5; s -0.923 +- 0.086 (jackknife); leave one
    sector out: smallest fall 1,189 (sector 79), s -0.830 to -0.931; phase control 0.00% of 2,000, largest 18.2
timing_orbit.py (shape free, 418 eclipses, chi2 390.5): P 244.59 +- 0.55 d, e 0.406 +- 0.048, w of the pair
    166.1 +- 9.1 deg, amplitude 61.1 +- 4.1 s; Gaia a sin i / c 56.57 s; ratio 1.080 +- 0.073
astrometry.py (84 transit means from 94 transits; none of the 94 is flagged multi-peak or blended): the orbit at
    the DR4 P, e, tp gains 1,456.2 in chi2 over a jerk fit (71.2 against 1,527.4); with P, e, tp free:
    P 245.115 +- 0.550 d, e 0.195 +- 0.049, chi2 69.7
elements_compare.py: e cos w from the eclipse times -0.394 +- 0.033, from the DR4 elements -0.166 (z -3.35),
    from the own astrometric fit -0.190 (z -3.34); chi2 for 4 degrees of freedom 12.2 (DR4 elements,
    chance 1.6%) and 12.6 (own fit, chance 1.3%); period and mean longitude agree
rv_fit.py: k = +1.3 +- 0.5 (bootstrap 0.476; formal 0.295) on the orbit of the eclipse times, 1 expected;
    k = -0.90 +- 0.49 (bootstrap 0.493; formal 0.351) on the Gaia orbit at s = 1

4. Plot data
------------
expected/plot_points.csv   one row per TESS sector (9 rows)
    t_btjd   mean time of the sector's primaries and secondaries (BTJD)
    oc_s     weighted mean of the sector's primary and secondary offsets, minus the fitted linear ephemeris
             (offset, slope, secondary offset of the fit of sector_fit.py), in seconds
    err_s    its error in seconds, scaled as in the fit (error scale 1.68)
    sector   TESS sector
expected/plot_model.csv    t_btjd every 2 days from BTJD 1694 to 3494, model_s = s tau(t) in seconds, the light-time
    curve of the Gaia DR4 orbit at the fitted s of -0.923.
The curve is the Gaia orbit with the sign and size fitted here; s is negative because of the sign convention
of the sky orbit, whose direction along the line of sight is not known from the sky orbit alone.
