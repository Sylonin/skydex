TYC 7755-1138-1: eclipse times against the Gaia DR4 outer orbit, and the scripts that fit them
================================================================================================

Candidate compact triple (project case 49 of the stellar project). TYC 7755-1138-1 is an eclipsing
binary of 1.2797 d (Gaia DR4 3460522568491270784, TIC 165494144, G 10.43, 402 pc). Gaia DR4 gives its
light centre an orbit of 283.4 d on the sky and a velocity orbit of 281.8 d. The kit fits the TESS eclipse
times with the light time of that orbit and reproduces the numbers of the public text. The inputs are the
eclipse times that the project's fresh review measured from TESS pixels, and the Gaia DR4 rows and epoch
velocities. The measuring of the times (TESScut photometry) is not in the kit: the cutouts are large
and are public at MAST. The times are the starting point.

1. Files
--------
All paths are relative to the directory that holds this README. The scripts find data/ by their own
location, so any working directory works. No script uses the network.

data/times.csv   (242 rows, one per eclipse)
    TESS eclipse times of sectors 10, 37, 63, 64, 90, 101 and 111 (7 sectors, 14 sector-minimum groups).
    Columns:
      sector   TESS sector
      kind     p primary minimum, s secondary minimum
      epoch    cycle number from the primary at BTJD 1571.83398 (the secondary minima are at epoch + 0.5)
      t_pred   predicted time of the minimum on the linear ephemeris T0 = BTJD 1571.83398, P = 1.279663465 d
      oc_d     measured time of the minimum minus t_pred, days
      err_d    error of this one eclipse from the curvature of the fit, days
      depth    fitted depth over the template depth
      n        number of photometric points in the window of 0.16 d each side of the minimum
      clipped  points dropped as outliers (5 robust sigma) in the fit
      t        measured time of the minimum, BTJD (BJD_TDB - 2457000), t_pred + oc_d
      oc_s     oc_d in seconds
      err_s    err_d in seconds
    The times are on the project's own time stamps (TIME - TIMECORR plus the barycentric light time at the
    star), checked against the TESS-SPOC stamps to 0.3 s for sectors 63 and 64. The scripts use t and oc_s
    and, as the error of a sector mean, the standard error of the single eclipses (sd / sqrt(n)); err_s
    is not used.
data/gaia_dr4_nss_two_body_orbit.csv   (3 rows, all columns of the Gaia DR4 table nss_two_body_orbit)
    One solution_id, three rows: Orbital (the adopted sky orbit, 283.443 d), OrbitalAlternative (283.451 d,
    the orbit the project's search used) and SB1 (velocity orbit, 281.80 d, K1 25.60 km/s). Empty cell =
    no value. t_periastron counts days from J2017.5 = BTJD 936.875.
data/gaia_dr4_nss_masses.csv   (1 row, all columns of the Gaia DR4 table nss_masses)
    ORBITAL_SB1_M1: m1 1.203, m2 1.586 solar masses, flux ratio 0.564, with lower and upper values.
data/gaia_dr4_epoch_rv.csv   (24 rows)
    Gaia DR4 epoch radial velocities of the star (RvsEpochParametersSingle). Columns: source_id,
    transit_id, rv_validity_flag (true/false), radial_velocity (km/s, barycentric), radial_velocity_error
    (km/s), obs_time_rv (days from JD 2455197.5 TCB; BTJD = obs_time_rv - 1802.5) and outlier_status.
    Converted from the Parquet file of the archive to CSV, only these columns kept.

scripts/orbit.py       The Gaia outer orbit as a light time and a velocity from one function. Reads the
                       OrbitalAlternative row. Run alone it checks that the velocity and the light time agree.
scripts/sectors.py     Sector means of times.csv and the least-squares design (offset, offset of the
                       secondary, cycle term, s times the light time). Used by the other scripts.
scripts/ltte_fit.py    s with its error, chi-square fall and F-test at the Gaia period; the step between
                       sectors 63 and 64; a scan of the outer period.
scripts/ltte_fit2.py   s with the error scaled, all sectors, each sector left out, without sectors 63 and 64,
                       phase control (2,000 shifted orbits, seed 2049), jackknife, primary minus secondary,
                       a cubic in cycle number, the dynamical delay. For the Gaia period and for 282.6 d.
scripts/free_orbit.py  A free outer orbit fitted to the 14 sector means alone (grid over P, e, phase).
scripts/predict_s.py   |s| that the Gaia nss_masses row predicts without any eclipse time (Monte Carlo,
                       100,000 draws, seed 1).
scripts/rv.py          The Gaia epoch velocities: k, the lines against the eclipse period, the SB1 row,
                       a free Keplerian scan (20 to 2,000 d); bootstrap seed 49.
scripts/mass_share.py  Mass share of the bright star from k and s, against the Gaia masses.
scripts/sim_bias.py    Simulation of the fixed-shape s: 4,000 fits with the orbit drawn within its DR4
                       errors, for s = -2.03 and s = 1 (seed 4903).
expected/*.txt         The text each script printed when it was run on these files. One file per script.

2. What s and k mean
--------------------
s is the one scale that multiplies the light time of the Gaia light-centre orbit. On a sky orbit only |s|
counts. s = 1 is the size the light centre predicts for a dark third body. Here s is about -2: the eclipsing
pair moves about twice as far as the light centre, on the other side, which is what a bright third star
with 64 percent of the light and 43 percent of the mass gives. k is the same kind of scale for the Gaia
velocities: gamma + k v(t), v the light-centre velocity for s = 1.
Errors of s: "formal" is from the least squares with the measured sector errors. "Scaled" multiplies the
formal error by sqrt(chi-square / dof) when that is above 1. The F-test compares the fit with the line alone.
"fall / scale^2" is the chi-square fall divided by the fitted scale squared.

3. How to run
-------------
From any directory:
    python3 scripts/orbit.py
    python3 scripts/ltte_fit.py
    python3 scripts/ltte_fit2.py
    python3 scripts/free_orbit.py
    python3 scripts/predict_s.py
    python3 scripts/rv.py
    python3 scripts/mass_share.py
    python3 scripts/sim_bias.py
Each prints to the terminal and writes nothing. Compare with the file of the same name in expected/.
Run times on a 12-core workstation: about 10 s for ltte_fit.py, 10 s for ltte_fit2.py and 10 s for sim_bias.py;
about 2 minutes each for free_orbit.py (880 MB of memory) and rv.py; a few seconds for the other four.
Seeds are fixed, so a second run prints the same text.

4. Numbers of the public text, and where the kit prints them
-----------------------------------------------------------
s -2.17 +- 0.15 at the Gaia period, F-test p 4e-8, fall 219 scaled   ltte_fit.py, ltte_fit2.py
s -1.90 at the best scan period 282.6 d                             ltte_fit.py (scan), ltte_fit2.py
without sectors 63 and 64: s -1.97, F-test p 0.07                    ltte_fit2.py (Gaia period)
real error of the fixed-shape s about 30 percent (about +- 0.6)     sim_bias.py
Gaia masses alone: |s| 2.03 (1.87 to 2.20)                           predict_s.py
k +2.83 +- 0.165 (bootstrap), 24 Gaia epochs                      rv.py
velocities alone: 281.6 d, e 0.12, K 25.0 km/s                      rv.py
mass share of the bright star 0.40 to 0.43 (Gaia 0.43)               mass_share.py
free orbit on the times alone: P 277 to 286 d, e 0.08 to 0.70       free_orbit.py

5. Python packages
------------------
Python 3.14.10, numpy 2.5.4, scipy 1.18.1. These are the versions the files in expected/ were made with.
The scripts use only these two packages and the Python standard library.
