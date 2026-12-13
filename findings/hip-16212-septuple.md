---
id: hip-16212-septuple
name: HIP 16212 septuple candidate
short_description: "A visual quadruple 220 pc away may hold seven stars. A is double-lined; Gaia data suggest C and D are pairs."
subtitle: Gaia DR4 · 220 pc · WDS 03289-1959 · inner periods 3.18284, 2.20227 and 549.5 days
claim: >-
  Candidate system of seven stars. The visual quadruple WDS 03289-1959 (HIP 16212 and HIP 16216)
  is known. Gaia DR4 data suggest that three of its four stars, A, C and D, are each two stars too
  close to see apart. For A, public spectra show the lines of both stars. The companion of D rests
  on Gaia astrometry alone. No catalogue lists more than four stars here.
claim_type: archival candidate
status: candidate
kind: high-order-multiple-candidate
moving: false
discoverer: Zack Piper (@Sylonin), with AI agents (Claude)
discovered_date: '2026-12-09'
viewer: data-plot
images:
  cutout: null
  cutout_label: Live survey cutout centred on A (HIP 16212) · 60″ field · B and C lie 25.7″ to the north-east
  fov_arcsec: 60
  survey: auto
  blink_surveys: []
  figure: findings/assets/hip-16212-septuple/figure.webp
coords:
  ra_deg: 52.225645
  dec_deg: -19.979813
  epoch_mjd: null
identifiers:
- HIP 16212
- HIP 16216
- BD-20 646
- TOI-387
- TOI-2690
- TIC 92359850
- TIC 92359852
- WDS J03289-1959
- Gaia DR4 5101513745613343232
- Gaia DR4 5101513745613342592
- Gaia DR4 5101513745612592896
- Gaia DR4 5101513745613560448
summary_rows:
- label: A · HIP 16212 · G 10.03
  value: Velocity orbit 3.18284 ± 0.00004 d · K 73.1 ± 0.6 km/s
  dim: Our fit to 24 Gaia DR4 epoch velocities, chi-square 45.5 for 18 dof. No published orbit.
- label: Ab · second star of A
  value: Lines at -76 km/s (2019-01-28) and +125 km/s (2019-02-02) · K2 about 107 km/s
  dim: Public MINERVA-Australis and TRES spectra, two dates. Mass ratio 0.68 to 0.70.
- label: C · G 12.45 · 1.89″ from B
  value: Gaia DR4 SB1 orbit 2.20227 d · K 70.1 ± 2.7 km/s
  dim: Significance 25.8. The 22 velocities of B, the brighter neighbour, are flat (p = 0.22).
- label: D · G 13.62 · 2.29″ from A
  value: Gaia DR4 orbit 549.5 ± 3.1 d · e 0.90 ± 0.09
  dim: Significance 5.45, flag LARGE_GOF. Epoch astrometry shows it. Rests on Gaia alone.
- label: B · G 11.70
  value: DR4 acceleration read as a blend with C · 1.5 sigma without 12 transits
  dim: Suspected companion of B withdrawn after review.
- label: Layout
  value: A with D 2.29″, B with C 1.89″, pairs 25.7″ (5,700 au) apart
  dim: 220 pc. Hierarchy ratio 10.9.
- label: Count
  value: Seven by the strict count (Aa, Ab, B, Ca, Cb, Da, Db)
  dim: Seven by the catalogue-style count too, after review. Six without the companion of D.
viewer_data:
  export_pill: Gaia DR4 epoch velocities of A · folded on 3.18284 d
  plot:
    mode: phase
    x_label: Orbital phase of A (P = 3.18284 d, 0 at maximum velocity)
    y_label: Radial velocity (km/s)
    legend_pos: bottom-left
    series:
    - label: Gaia DR4 epoch velocities of A (24, fitted)
      style: points
      color: '#1f1f1f'
      points:
      - [0.0065, -8.756395, 1.0765045]
      - [0.9387, 17.791737, 1.5313027]
      - [0.6931, 92.076126, 1.4265832]
      - [0.7485, 89.22874, 1.201261]
      - [0.0846, -37.183018, 1.162795]
      - [0.1079, -46.6551, 1.2248719]
      - [0.1865, -55.148518, 1.2075953]
      - [0.8016, 72.82509, 1.4173557]
      - [0.7379, 88.4857, 1.0733699]
      - [0.0478, -24.891075, 1.1582681]
      - [0.7411, 89.36688, 1.1217338]
      - [0.7644, 85.313385, 1.6733099]
      - [0.9685, 7.6499333, 1.2287647]
      - [0.1216, -47.060734, 1.0385809]
      - [0.1769, -54.403164, 1.0196882]
      - [0.2788, -44.668903, 0.96043897]
      - [0.4561, 21.854446, 1.05286]
      - [0.5347, 57.055027, 1.1287313]
      - [0.0761, -29.850597, 1.7113345]
      - [0.0886, -41.23168, 1.0084668]
      - [0.3823, -9.4406, 1.0804387]
      - [0.4056, 3.407281, 0.8765885]
      - [0.0624, -30.383848, 1.1048574]
      - [0.2124, -55.027206, 2.7000492]
    - label: RAVE DR6, 2004-01-10 and 2005-10-12 (not fitted)
      style: points
      color: '#2a78c2'
      points:
      - [0.6896, 94.73, 5.06]
      - [0.1597, -50.45, 1.77]
    - label: TRES, 2019-02-02 (not fitted, no error given)
      style: points
      color: '#c23a2a'
      points:
      - [0.2164, -55.765]
reproduce:
  command: >-
    python3 findings/code/hip-16212-septuple/scripts/velocities_a.py &&
    python3 findings/code/hip-16212-septuple/scripts/astrometry_d.py &&
    python3 findings/code/hip-16212-septuple/scripts/fold_a.py &&
    python3 findings/code/hip-16212-septuple/scripts/figure.py
  files:
  - path: findings/code/hip-16212-septuple/README.txt
    label: What the kit holds, how to run it, and the expected output
  - path: findings/code/hip-16212-septuple/SKYDEX.txt
    label: What differs from the original kit
  - path: findings/code/hip-16212-septuple/scripts/velocities_a.py
    label: Period search and Keplerian fit of the Gaia DR4 velocities of A; ground velocities against the fit
  - path: findings/code/hip-16212-septuple/scripts/astrometry_d.py
    label: Orbit search in the Gaia DR4 epoch astrometry of D, with A as control; residuals near each periastron
  - path: findings/code/hip-16212-septuple/scripts/fold_a.py
    label: Phase-folded velocities of A for the plot on this page
  - path: findings/code/hip-16212-septuple/scripts/figure.py
    label: The two-panel figure (velocities of A, astrometry of D)
  - path: findings/code/hip-16212-septuple/data/rv_5101513745613343232.csv
    label: Gaia DR4 epoch velocities of A
  - path: findings/code/hip-16212-septuple/data/rv_5101513745613342592.csv
    label: Gaia DR4 epoch velocities of B
  - path: findings/code/hip-16212-septuple/data/rv_5101513745612592896.csv
    label: Gaia DR4 epoch velocities of C
  - path: findings/code/hip-16212-septuple/data/rv_5101513745613560448.csv
    label: Gaia DR4 epoch velocities of D
  - path: findings/code/hip-16212-septuple/data/epoch_ast_5101513745613343232.csv
    label: Gaia DR4 epoch astrometry of A (one row per CCD)
  - path: findings/code/hip-16212-septuple/data/epoch_ast_5101513745613560448.csv
    label: Gaia DR4 epoch astrometry of D (one row per CCD)
  - path: findings/code/hip-16212-septuple/data/epoch_ast_5101513745613342592.csv
    label: Gaia DR4 epoch astrometry of B (one row per CCD)
  - path: findings/code/hip-16212-septuple/data/epoch_ast_5101513745612592896.csv
    label: Gaia DR4 epoch astrometry of C (one row per CCD)
  - path: findings/code/hip-16212-septuple/data/tab-nss_two_body_orbit.csv
    label: Gaia DR4 nss_two_body_orbit rows of the four stars
  - path: findings/code/hip-16212-septuple/data/tab-nss_resolved_pair.csv
    label: Gaia DR4 nss_resolved_pair rows
  - path: findings/code/hip-16212-septuple/data/tab-all_source_rvs.csv
    label: Gaia DR4 all_source_rvs rows
  - path: findings/code/hip-16212-septuple/data/tab-nss_acceleration_astro.csv
    label: Gaia DR4 nss_acceleration_astro row of B
  - path: findings/code/hip-16212-septuple/data/tab-nss_masses.csv
    label: Gaia DR4 nss_masses rows of C and D
  - path: findings/code/hip-16212-septuple/data/tab-spurious_signal.csv
    label: Gaia DR4 spurious_signal rows of the four stars
  - path: findings/code/hip-16212-septuple/expected/velocities_a.txt
    label: Expected output of velocities_a.py
  - path: findings/code/hip-16212-septuple/expected/astrometry_d.txt
    label: Expected output of astrometry_d.py
  - path: findings/code/hip-16212-septuple/expected/figure.txt
    label: Expected output of figure.py
  - path: findings/code/hip-16212-septuple/expected/fold_a.csv
    label: Output of fold_a.py, the points of the plot
  repo: null
  data_inputs: >-
    Gaia DR4 epoch radial velocities and epoch astrometry of the four sources, and their rows of
    nss_two_body_orbit, nss_resolved_pair and all_source_rvs. Ground velocities of A: RAVE DR6
    (2004-01-10, 2005-10-12) and TRES (2019-02-02, from an ExoFOP note on TOI-387). Python 3 with
    numpy, scipy, astropy and matplotlib. The spectra of A (ExoFOP files 8804, 9576 and 9577) are
    measured in the follow-up and in the project's review of it, not by these scripts.
credit:
  observed_by: >-
    ESA Gaia; RAVE; TRES (Tillinghast Reflector Echelle Spectrograph, via ExoFOP);
    MINERVA-Australis (KiwiSpec, via ExoFOP)
  measured_by: >-
    ESA Gaia DR4 (catalogue orbits of C and D, velocity period of A, acceleration of B); Zack Piper
    (@Sylonin), with AI agents (Claude) (orbit fit of A, epoch-astrometry test of D, the count; lines
    of Ab and the blend of B with C in the Skydex follow-up and the project's review of it)
  found_by: Zack Piper (@Sylonin), with AI agents (Claude)
data:
  survey: Gaia DR4, RAVE DR6, TRES and MINERVA-Australis via ExoFOP
  release: Gaia DR4
  usage_rules: Public archives. Gaia data credit ESA/Gaia/DPAC.
known_check:
  date: '2026-12-13'
  sources:
  - Skydex (all findings at commit 03073f5, by name, Gaia id and position)
  - Zenodo (records API)
  - SIMBAD (simbad.harvard.edu mirror)
  - Washington Double Star catalogue (VizieR B/wds/wds)
  - Multiple Star Catalog (VizieR J/ApJS/235/6, Dec 2023 version)
  - arXiv (export API search)
  result: >-
    No source counts more than four stars. Skydex has no entry within 10 arcmin of A and no
    shared identifier. Zenodo has 0 records for 12 queries. SIMBAD lists A as a star with 42
    references and HIP 16216 (B with C) as a double; D has no entry of its own. The WDS within
    60 arcsec has I 720 AB, TOI2690 AD and I 720 BC. The MSC on VizieR has no component within
    60 arcsec. arXiv has 0 results for 12 queries (names, TIC and Gaia ids); 6 of them failed
    first with HTTP 429 and gave 0 on a retry.
reported_to: Mailed to the author of the Multiple Star Catalog on 2026-12-09; no answer yet.
---

## Evidence

The plot shows the 24 Gaia DR4 epoch velocities of A folded on 3.18284 days, the period of our
fit. Three older velocities from the ground are drawn on the same fold. They were not used in the
fit. The figure shows the same velocities with the fitted curve, and the along-scan residuals of D
with its Gaia DR4 orbit.

A follow-up on this page found the lines of the second star of A in public spectra and read the
acceleration of B as a blend with C:
https://skydex.org/hip-16212-septuple#followup-sb2-a-and-astrometry-audit. A separate session
reviewed it on 2026-12-13 with its own code and with tests fixed before its own measurements. It
holds with corrections. This entry follows that review.

Project page: https://stellar.sperg.net/finds/1-hip-16212

## Measured

Taken from Gaia DR4 tables:

- C has an SB1 orbit in nss_two_body_orbit: 2.20227 days, K = 70.1 ± 2.7 km/s, significance 25.8,
  goodness of fit 8.16. B is 1.89 arcsec away and 0.74 mag brighter. Its 22 velocities are flat
  (p = 0.22), so the orbit belongs to C.
- D has an Orbital solution: 549.5 ± 3.1 days, e = 0.90 ± 0.09, significance 5.45, flag
  LARGE_GOF (goodness of fit 11.92). Its spurious_signal row shows no scan-angle signal (1.1 sigma).
- A has no Gaia orbit. DR4 gives the period of its velocities, 3.182878 ± 0.0021 days.
- B has an acceleration solution (JerkColour, significance 8.3, goodness of fit 13.5). Its
  scan-angle signal is 3.0 sigma. The review reads it as a blend with C (below).
- Parallax: 4.580 ± 0.031 mas for the pair A, D and 4.494 ± 0.009 mas for the pair B, C, 2.6 sigma
  apart.

Our measurements from the Gaia DR4 epoch data:

- A: a Keplerian fit to the 24 valid epoch velocities gives P = 3.18284 ± 0.00004 days,
  K = 73.1 ± 0.6 km/s, e = 0.002 ± 0.012, chi-square 45.5 for 18 degrees of freedom. The next
  best period has a chi-square of 6,992.
- A: three ground velocities, not fitted, agree with the orbit. RAVE gave +94.73 ± 5.06 km/s on
  2004-01-10 (predicted +91.6). RAVE gave -50.45 ± 1.77 km/s on 2005-10-12 (predicted -52.7).
  TRES gave -55.765 km/s on 2019-02-02 (predicted -54.0).
- D: on 87 transit means, chi-square is 81.5 for five parameters, 79.1 with an acceleration and
  10.9 with an orbit at 547 days. The best period more than 10% away has 28.2.
- D: near the periastrons of 2017 and 2018, D is shifted by 1.44 mas and 1.38 mas, each time at
  three scan angles. Single transits near those of 2015 and 2020 show +1.66 mas (2015.590) and
  -1.53 mas (2020.050).
- A, 2.29 arcsec from D and in the same transits, is the control. It stays within -0.07 to +0.13
  mas. The rms about a five-parameter fit is 0.43 mas for D and 0.06, 0.08 and 0.16 mas for A, B
  and C (review fit with 89 transit means).

From the review of the follow-up, with its own code, on public spectra and the Gaia DR4 epoch
data:

- A: in the TRES spectrum of 2019-02-02 the second star Ab is at +124.71 ± 0.42 km/s (8.6 sigma).
  In the MINERVA-Australis (KiwiSpec) spectrum of 2019-01-28 it is at -76.43 ± 0.58 km/s (6.0
  sigma). A second KiwiSpec spectrum, 21 minutes later, has it at -76.29 ± 0.68 km/s (4.8 sigma).
  Each time Ab is on the other side of the centre-of-mass velocity from Aa.
- A: with the Gaia phases, Ab gives K2 = 107.29 km/s (TRES) and 107.18 km/s (KiwiSpec). Aa gives
  75.0 and 75.7 km/s, about 2 km/s more than the Gaia fit. The mass ratio from each spectrum is
  0.699, 0.706 and 0.696.
- B: its DR4 acceleration sits on 12 transits where C lies within 0.5 arcsec of B along the scan.
  With them a_Dec is -0.0384 ± 0.0064 mas per year squared (6.0 sigma, 90 transits). Without them
  it is -0.0128 ± 0.0085 (1.5 sigma, 78 transits). The opposite acceleration of C falls from 6.4
  to 0.4 sigma. An acceleration of that size put into simulated data survives the cut at 3 sigma
  or more in 93.5% of 1,000 trials.
- D: refitted without the transits near each of the periastrons of 2017, 2018 and 2020, the orbit
  is found again, at 547 to 550 days and e 0.87 to 0.89. With scan-angle harmonics k = 2 to 6 in
  the model, the orbit keeps a chi-square gain of 63.7 (errors with a jitter of 0.38 mas).

## Inferred

- Seven stars by the strict count: Aa, Ab, B, Ca, Cb, Da, Db. The pipeline's catalogue-style
  count added a suspected companion of B and gave eight. After review it gives seven too. Six
  without the companion of D.
- The DR4 acceleration of B is a blend with C, not a sign of a companion. The suspected companion
  of B is withdrawn.
- A: with the period of 3.18284 days from the Gaia velocities, a swing of 73 to 75 km/s for Aa and
  107 km/s for Ab give a mass ratio of 0.68 to 0.70 and minimum masses of 1.15 to 1.18 and 0.79 to
  0.83 solar masses. No paper gives this orbit.
- The DR4 mass table gives the companion of D 0.13 to 1.13 solar masses.
- The two pairs share parallax and motion. They differ in motion by 0.75 km/s. The escape speed
  at 5,700 au is 1.3 km/s for 5.4 solar masses. A bound orbit is likely but not shown.
- Hierarchy: the outer separation is 10.9 times the inner ones (11.2 from 25.7 over 2.29 arcsec).
- The WDS mixes labels here. The SOAR measure of 2019.13 filed as I 720 BC matches A,D. The row
  TOI2690 AD matches D measured from B.

## Confidence

Candidate. The project's vetting tests 8 to 16 all pass. Several passed only on readings chosen
after the data were seen:

- Test 10, companions with a period. When the case passed, the test asked for a second,
  independent sign for A at the same period: a published orbit, a Gaia velocity orbit or a
  photometric signal. None exists. Velocities in phase over 15 years were counted as a pass, which
  the test did not name. For D the test cannot fail an Orbital row, since DR4 publishes those from
  a significance of 5.
- Test 16, the orbit search in the epoch astrometry of D, was written after the data were seen.
- Test 8, members: which parallax counts for a star with several DR4 solutions was chosen after
  the data. A against the acceleration solution of B differs by 3.5 sigma. Without the 12
  transits where C overlaps B, B has 4.504 ± 0.010 mas against 4.528 ± 0.013 for A in the
  follow-up's fit, 1.5 sigma.
- Test 11, suspected companions: 3.0 sigma was called a weak scan-angle signal after the data.
  Its result predates the review.
- The vetting was not blind. The first vetting gave five by the firm count, and a review found
  that this did not hold.
- The tests of the follow-up were not fixed beforehand. The review fixed its own in commit
  e64c6a9 of the project, after it had read the follow-up's numbers but before its own
  measurements. Each of its tests on A, B and D failed once by the letter: one spectrum of A at
  4.8 sigma, a correlation of the blended transits that 16% of random sets reach, and a
  leave-one-out window of D with no signal to predict.

What rests on a single measurement: the companion of D rests on Gaia astrometry alone. D is 3.6
mag fainter than A and 2.29 arcsec from it. Light of A could disturb the positions of D, and a
disturbance that repeats every 549 days is not ruled out. The lines of Ab are measured at two
dates only, 2019-01-28 and 2019-02-02, by our own sessions in public spectra that the observers
did not publish as double-lined. By the review's test the date of 2019-01-28 rests on one
spectrum at 6.0 sigma; the next, 21 minutes later, has 4.8. An ExoFOP note on the TRES spectrum
saw no second set of lines. The period comes from Gaia. The fit of A scatters 1.6 times more than
the errors allow.

## Left out

- The spectral analysis of a review of 2026-12-09 (a weak second set of lines, mass ratio 0.71)
  is not used. The lines of Ab here are those of the review of 2026-12-13.
- The follow-up's velocities of B and D and its speckle limits on B were not checked by the
  review and are not used.
- The follow-up's TESS results on B and C add no star and are not used.
- The photometric period of A is rotation and is no sign of the orbit.
- The planet candidate TOI-2690.01 (4.155 days) is on B or C. It is no star and is not counted.

## Open questions

- Spectra of A over a whole cycle would give the eccentricity and the masses from the ground
  alone. The second star no longer needs them to be seen.
- Velocities of D through its next periastron, 2027-08-18 plus or minus 22 days by the DR4
  elements, or Gaia DR5, would test the companion of D.

## Reproduce

The scripts and data are in findings/code/hip-16212-septuple/. They read only the CSV files in
data/. Each script prints what expected/ holds. velocities_a.py and astrometry_d.py take about
2 minutes each, figure.py about 20 seconds. Python 3 with numpy, scipy, astropy and matplotlib.
The lines of Ab and the blend of B with C are measured by the follow-up's script
(findings/followups/hip-16212-septuple/code/sb2-a-and-astrometry-audit/audit.py) and by the
project's review, whose scripts are not in this folder.

```
python3 findings/code/hip-16212-septuple/scripts/velocities_a.py
python3 findings/code/hip-16212-septuple/scripts/astrometry_d.py
python3 findings/code/hip-16212-septuple/scripts/fold_a.py
python3 findings/code/hip-16212-septuple/scripts/figure.py
```

Known check of 2026-12-13 (UTC): Skydex, Zenodo, SIMBAD, WDS, MSC and arXiv. The MSC on VizieR
is the version of Dec 2023. The project's own novelty test of 2026-12-09 used the MSC file of
2026-06-19, the WDS, SB9, SIMBAD with its 42 references, ExoFOP and the TESS eclipsing binary
catalogue. No source counts more than four stars.

## Corrections

- 2026-12-13: updated after the follow-up and its review in a separate session. A is
  double-lined in public spectra of 2019-01-28 and 2019-02-02. The suspected companion of B is
  withdrawn: its DR4 acceleration is a blend with C. Seven by both counts; the count of eight is
  gone. D still rests on Gaia astrometry alone. Status stays candidate. Code and figure unchanged.
