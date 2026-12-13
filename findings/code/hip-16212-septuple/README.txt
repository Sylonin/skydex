Epoch data of four stars: Gaia DR4 velocities and astrometry, and the scripts that use them
==========================================================================================

1. The four stars
-----------------
Labels A, B, C, D are the ones used in the scripts and in the figure. Ids are Gaia DR4 source_id.
    A  5101513745613343232
    B  5101513745613342592
    C  5101513745612592896
    D  5101513745613560448

2. Files
--------
All paths are relative to the directory that holds this README.

data/rv_<source_id>.csv   (4 files)
    Gaia DR4 epoch radial velocities, one row per transit. Converted from the VOTable files of
    the Gaia archive with every column kept. solution_id and source_id are the two table
    parameters of the VOTable header, written as the first two columns. Empty cell = no value.
    els_probability is an array of three values written as [x, y, z]. Booleans are true/false.
      A: 24 rows
      B: 23 rows
      C: 25 rows
      D: 24 rows
data/epoch_ast_<source_id>.csv   (4 files)
    Gaia DR4 epoch astrometry. The Parquet files were unnested: one row per CCD observation, ten
    rows per transit. All columns of the Parquet files are kept. Columns that hold one value per
    transit (for example parallax_factor_al, zeta, ra0) are repeated on all ten rows. Columns that
    hold ten values per transit (obs_time_tcb, scan_pos_angle, centroid_pos_al, ...) have the value
    of that CCD. Empty cell = no value (null). Two columns are added in front:
      transit_number  1, 2, 3, ... in order of the mean obs_time_tcb of the transit.
      ccd_index       0 to 9. The data model says: "The ten entries are ordered and contain the single entry
                      of the SM CCD followed by the nine entries of the AF1 to AF9 CCDs." So 0 = SM, 1 = AF1, ... 9 = AF9.
      A: 970 rows = 97 transits
      B: 960 rows = 96 transits
      C: 940 rows = 94 transits
      D: 950 rows = 95 transits
    centroid_pos_ac and centroid_pos_error_ac are empty in all rows.
data/tab-*.csv   (6 files)
    The rows of the Gaia DR4 archive tables that belong to these four sources, copied unchanged with
    the header line of the table. A table is listed only if it has at least one such row. The
    columns are those of the archive table of the same name.
      tab-all_source_rvs.csv: 4 rows, source_id 5101513745613342592; 5101513745613560448; 5101513745613343232; 5101513745612592896
      tab-nss_acceleration_astro.csv: 1 rows, source_id 5101513745613342592
      tab-nss_masses.csv: 2 rows, source_id 5101513745613560448; 5101513745612592896
      tab-nss_resolved_pair.csv: 2 rows, source_id 5101513745613342592 / secondary 5101513745612592896; 5101513745613343232 / secondary 5101513745613560448
      tab-nss_two_body_orbit.csv: 2 rows, source_id 5101513745612592896; 5101513745613560448
      tab-spurious_signal.csv: 4 rows, source_id 5101513745613343232; 5101513745612592896; 5101513745613560448; 5101513745613342592
scripts/velocities_a.py
    Period search and Keplerian fit of the valid Gaia velocities of A, then the prediction of the
    fit for three ground velocities that are listed in the script (GROUND). Reads data/rv_5101513745613343232.csv.
scripts/astrometry_d.py
    Per-transit means of the along-scan positions of D, a five-parameter fit, an orbit search, and the
    shifts of D near each periastron; the same five-parameter fit for A as a control.
    Reads data/epoch_ast_5101513745613560448.csv and data/epoch_ast_5101513745613343232.csv.
scripts/figure.py
    Draws hip16212.png and hip16212.pdf from the same files, with the same fits. Writes them into this
    directory. The orbit elements of D that it draws (P, T_D, e, a0, i, omega, node) are typed into the script;
    they are the values of the row of D in data/tab-nss_two_body_orbit.csv.
expected/
    The text each script printed when it was run on these files (velocities_a.txt, astrometry_d.txt,
    figure.txt), and the figure (hip16212.png, hip16212.pdf).

3. Columns the scripts use
-------------------------
3.1 data/rv_<source_id>.csv. Unit and description are copied from the FIELD elements of the VOTable.

    rv_validity_flag
      VOTable unit: none given
      VOTable description: "Radial velocity validity flag"
    radial_velocity
      VOTable unit: km.s**-1
      VOTable description: "Radial velocity in the barycentric frame"
    radial_velocity_error
      VOTable unit: km.s**-1
      VOTable description: "Error on the radial velocity"
    obs_time_rv
      VOTable unit: d
      VOTable description: "Observing time"
    (VOTable unit km.s**-1 is km/s; unit d is days.)
    The scripts use a row only if rv_validity_flag is true and radial_velocity and radial_velocity_error are numbers.

3.2 data/epoch_ast_<source_id>.csv. Title, type and unit, and text are copied from the data model
    of the table epoch_astrometry (Gaia DR4 documentation release 1.0, section 25.3.1). In the data
    model a type such as "double[10] array" is a list of ten values per transit, one per CCD; in the CSV
    file each of the ten rows of a transit holds one of them.

    obs_time_tcb
      title: "effective observing time as TCB"
      type, unit: (Long[10] array, Time[ns])
      text: "Effective observation time for each CCD in this FoV transit, i.e. the centre of the actual exposure time for the given window/CCD, depending on readout time and gate. These are TCB moments of the observation events at Gaia expressed in units of nanoseconds since J2010.0 (TCB)."
    scan_pos_angle
      title: "Position angle of the scan"
      type, unit: (double[10] array, Angle[deg])
      text: "Position angle θ of the scan for each of the CCD transits."
      text: "The sine and cosine of θ are the derivatives of the along-scan local plane coordinate w with respect to right ascension and declination, respectively."
    parallax_factor_al
      title: "Parallax factor AL"
      type, unit: (float)
      text: "Parallax factor in the AL direction w, needed to use the local plane coordinates for detailed object modelling."
      text: "The parallax factor fw is the derivative of the along-scan local plane coordinate w with respect to the parallax. See Hernandez et al. (2026) for details."
      (The data model gives no unit for parallax_factor_al.)
    centroid_pos_al
      title: "Local plane coordinate (w) of image centroid AL"
      type, unit: (double[10] array, Angle[mas] )
      text: "AL local plane coordinate w of the image centroid (one per CCD transit). See Hernandez et al. (2026) for details."
    centroid_pos_error_al
      title: "standard error of centroid_pos_al"
      type, unit: (float[10] array, Angle[mas] )
      text: "Standard errors of AL local plane coordinates w of the image centroid positions."
      text: "This quantity represents the standard errors used by AGIS, or more precisely: together with the agis_source_excess_noise and the used_by_agis_al flag it represents the actual weight for the AL coordinate used in the final AGIS source update (if used_by_agis_al is ‘true’)."
    used_by_agis_al
      title: "whether the CCD transit was used in AL by AGIS-DR4"
      type, unit: (Boolean[10] array)
      text: "Flag saying whether the CCD transit was used by AGIS-DR4 in AL direction."
      text: "This assumes that the AGIS DR4 downweight factors are either zero or one."
    The scripts read the six columns above and the added columns transit_number and ccd_index.
    A CCD row enters a transit mean only if centroid_pos_al and centroid_pos_error_al are numbers.
    Which rows are also required to have used_by_agis_al true is set in the code of each script.

3.3 Other columns of data/epoch_ast_<source_id>.csv (title and type line of the data model)

    solution_id: Solution Identifier (long)
    source_id: Unique source identifier (long)
    transit_id: Transit Identifier (long)
    ra0: Right ascension of reference point (double, Angle[deg])
    dec0: Declination of reference point (double, Angle[deg])
    agis_source_excess_noise: the unscaled AGIS Source Excess Noise (float, Angle[mas])
    obs_time_bary_corr: barycentric correction to obs_time_tcb (float, Time[ns])
    zeta: across-scan field angle zeta of the reference point (ra0, dec0) (float, Angle[deg])
    parallax_factor_ac: Parallax factor AC (float)
    colour_factor_al: colour factor AL (float[10] array)
    colour_factor_ac: colour factor AC (float[10] array)
    nu_eff_used_in_astrometry: colour (i.e. effective wavenumber) used in AGIS (and in IPD) (float, Misc[μ⁢m−1])
    nu_eff_error: standard error of nu_eff_used_in_astrometry (float, Misc[μ⁢m−1])
    centroid_pos_ac: Local plane coordinate (z) of image centroid AC (double[10] array, Angle[mas] )
    calculated_pos_ac: Calculated Local plane coordinate (z) (double[10] array, Angle[mas])
    centroid_pos_error_ac: standard error of centroid_pos_ac (float[10] array, Angle[mas] )
    used_by_agis_ac: whether the CCD transit was used in AC by AGIS-DR4 (Boolean[10] array)
    transit_acq_flags: Transit-level information on the on-board acquisition (short)
    transit_proc_flags: Transit-level information on the processing results (short)
    ccd_proc_flags: CCD-level information on the processing results (Short[10] array)
    multipeak: True if the AstroElementary is multipeak; false otherwise (boolean)
    blended: True if the peak for this source is also matched to another source (boolean)
    ipd_error_al: standard error of IDU IPD centroid AL (float[10] array, Angle[mas])
    ipd_error_ac: standard error of IDU IPD centroid AC (NaN for 1d windows) (float[10] array, Angle[mas])
    g_mag: G Magnitude, either from CU5 or from on-board estimate (float, Magnitude[mag] )
    g_class: Window class used in SM, AF and XP (byte)
    gates: Gate information for all CCDs (Byte[10] array)
    source_dist_to_last_ci: source distance to last charge injection (float[10] array, Length & Distance[pixel] )
    ac_rate: AstroElementary AC rates for the transit time (float, Angular Velocity[pix/s])
    sub_pixel_coord: Subpixel coordinate AL (float[10] array, Length & Distance[pixel])
    mu: Ac coordinate of the image (or window centre) on a CCD (float[10] array, Length & Distance[pixel])

3.4 Other columns of data/rv_<source_id>.csv (VOTable unit; description)

    transit_id: unit none given; "transit identifier"
    rv_invalid_reason: unit none given; "The reason why the radial velocity is set as invalid"
    vbroad_validity_flag: unit none given; "Spectral line broadening validity flag"
    vbroad_invalid_reason: unit none given; "The reason why the spectral line broadening is set as invalid"
    grvs_validity_flag: unit none given; "Grvs validity flag"
    grvs_invalid_reason: unit none given; "The reason why the Grvs is set as invalid"
    emission_lines: unit none given; "Flag for emission lines"
    rv_assumed_sb2: unit none given; "Flag for transits of stars assumed SB2"
    radial_velocity_status: unit none given; "Status of the radial velocity"
    rad_vel_bary_corr: unit km.s**-1; "Barycentric correction"
    obs_time_bary_corr: unit ns; "Barycentric correction of observing time"
    raw_radial_velocity_error: unit km.s**-1; "The uncertainty provided by the model"
    radial_velocity_mc_error: unit km.s**-1; "MonteCarlo error on spectroscopic radial velocity"
    els_probability: unit none given; "Probability of having emission lines"
    rv_outlier_probability: unit none given; "Probability for radial velocity to be an outlier"
    rv_outlier_condition: unit none given; "Condition for radial velocity to be an outlier in the time series"
    outlier_status: unit none given; "Outlier status of this transit"
    vbroad: unit km.s**-1; "Spectral line broadening"
    vbroad_error: unit km.s**-1; "Uncertainty on the spectral line broadening"
    grvs_flux: unit 'electron'.s**-1; "Total flux of the system"
    grvs_flux_error: unit 'electron'.s**-1; "Error on the total flux"
    grvs_mag: unit mag; "Grvs magnitude of the system"
    grvs_mag_error: unit mag; "Grvs magnitude error"
    grvs_zero_point: unit mag; "Grvs zero point for this transit"
    expected_sig_to_noise: unit none given; "The signal to noise expected"
    rv_systematic_corr: unit km.s**-1; "The correction applied to the radial velocity"
    solution_id (VOTable PARAM): "Solution Identifier"
    source_id (VOTable PARAM): "Unique source identifier (unique within a particular Data Release)"

4. Zero point of each time column, as the scripts use it
--------------------------------------------------------
obs_time_rv (data/rv_*.csv). Unit: d. The header of the VOTable files has this line:
    <TIMESYS ID="time_frame" refposition="BARYCENTER" timeorigin="2455197.5" timescale="TCB"/>
  The scripts take obs_time_rv as days since JD 2455197.5 (TCB, barycentre). In velocities_a.py and figure.py
  JD0 = 2455197.5, and a ground observation time becomes (JD in TCB at the barycentre) - JD0. The
  column obs_time_bary_corr is not added.
obs_time_tcb (data/epoch_ast_*.csv). Unit: ns. The data model says: "These are TCB moments of the observation
  events at Gaia expressed in units of nanoseconds since J2010.0 (TCB)." The scripts compute
  t = mean(obs_time_tcb) / (365.25 * 86400e9) - 7.5, so t is in years of 365.25 days and t = 0 is 7.5 years
  after J2010.0 (called J2017.5 in the scripts). The scripts print the year as 2017.5 + t.
Periastron time of D in the scripts: T_D = -147.3285 d (column t_periastron of the row of D in
  data/tab-nss_two_body_orbit.csv, typed into the scripts). The scripts compare it with t * 365.25, that is
  they take it as days from the same zero as t (called J2017.5 above).

5. How to run
-------------
From inside this directory (the scripts find data/ by their own location, so any working directory works):
    python scripts/velocities_a.py
    python scripts/astrometry_d.py
    python scripts/figure.py
Each prints to the terminal. figure.py also writes hip16212.png and hip16212.pdf here.
velocities_a.py takes optional extra starting periods in days. astrometry_d.py takes the option --near.
The scripts do not need a network and do not read any file outside this directory.
Run time on a 12-core workstation: about 2 minutes each for velocities_a.py and astrometry_d.py, about 20 seconds for figure.py (the three were run at the same time).

6. Python packages
------------------
Python 3.14.10, numpy 2.5.4, scipy 1.18.1, astropy 8.0.0, matplotlib 3.11.2.
These are the versions the files in expected/ were made with. The scripts use only these four packages and the Python standard library.
