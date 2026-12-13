---
id: tyc-1704-670-1-quadruple
name: TYC 1704-670-1 quadruple candidate
short_description: "A wide pair 76 pc away may hold four stars: the fainter star is a 2.3225-day eclipsing pair with a 1,095-day companion."
subtitle: Gaia DR4 · TESS · ZTF · 76.2 pc · 10.1″ apart · inner periods 2.32254 and 1,095.3 days
claim: >-
  Candidate system of four stars. TYC 1704-670-1 (A) has a fainter companion B 10.1 arcsec away.
  Gaia DR4 already lists a body on a 1,095.3 day orbit around B. TESS shows that B dims every
  1.16127 days, with odd and even eclipses of different depth, so B is itself a pair with a
  period of 2.32254 days. The Gaia velocities of B follow that period. No spectrum or image
  confirms it.
claim_type: archival candidate
status: candidate
kind: hierarchical-quadruple-candidate
moving: false
discoverer: Zack Piper (@Sylonin), with AI agents (Claude)
discovered_date: '2026-12-10'
viewer: data-plot
images:
  cutout: null
  cutout_label: Live survey cutout centred on A (TYC 1704-670-1) · 40″ field · crosshair on B, 10.1″ to the south
  fov_arcsec: 40
  survey: auto
  blink_surveys: []
  crosshair:
    ra_deg: 338.89536802020575
    dec_deg: 20.331983047097133
coords:
  ra_deg: 338.89549846555246
  dec_deg: 20.334784011654644
  epoch_mjd: null
identifiers:
- TYC 1704-670-1
- TIC 242347308
- TIC 242347307
- Gaia DR4 2834425703780344704
- Gaia DR4 2834424909211911424
summary_rows:
- label: B · G 12.91 · 10.1″ from A
  value: Eclipses every 1.16127 d · odd and even unequal, so 2.32254 d
  dim: TESS-SPOC light curve. Also seen in the Gaia photometry of B (z = 6.86) and its ZTF g light curve (6.8 sigma).
- label: Velocities of B
  value: Best of 99,997 periods 2.32251 d · K 60.5 ± 1.1 km/s
  dim: Chi-square 884.5 for 32 dof. Next distinct period 0.8965 d at 1,539.7. DR4 errors too small by about 5.
- label: Long orbit of B
  value: Gaia DR4 1,095.27 ± 4.79 d · significance 72.4
  dim: Our refit of the epoch astrometry gives 1,092.9 d and a0 = 2.916 mas, 381 times its error.
- label: A · G 9.82
  value: RUWE 0.98 · no sign of a companion
  dim: Not faint in eclipse (z = 0.32). Astrometric control a0 = 0.058 mas, 2.6 times its error.
- label: Count
  value: Four, A plus the eclipsing pair in B plus the body on the 1,095 d orbit
  dim: Gaia DR4 and the project's automated count have three.
viewer_data:
  export_pill: Gaia DR4 epoch velocities of B · folded on 2 × 1.16127 d
  plot:
    mode: phase
    x_label: Phase at twice the TESS dip period (2 × 1.16127 d), 0 at a TESS eclipse
    y_label: Radial velocity of B (km/s)
    legend_pos: bottom-left
    series:
    - label: Gaia DR4 epoch velocities of B (38 valid)
      style: points
      color: '#1f1f1f'
      points:
      - [0.5421, 23.38056, 6.074963]
      - [0.6179, 25.762308, 6.4397087]
      - [0.6498, 76.19978, 4.4817247]
      - [0.7256, 35.154655, 9.860814]
      - [0.5418, 10.698678, 4.389668]
      - [0.3092, -70.786896, 5.162717]
      - [0.3411, -61.43636, 4.3004923]
      - [0.9801, 22.592577, 2.4893055]
      - [0.8485, 36.68503, 4.330383]
      - [0.2881, -56.50632, 4.054285]
      - [0.8048, 75.08128, 3.914307]
      - [0.5359, 25.625528, 4.205028]
      - [0.7019, 53.862007, 12.473671]
      - [0.1494, -38.474648, 4.7417035]
      - [0.4924, 11.419644, 10.272261]
      - [0.2983, 63.6153, 5.4302545]
      - [0.3302, -56.63325, 3.3623228]
      - [0.1805, -56.786854, 4.3935003]
      - [0.0998, -28.933887, 2.9881394]
      - [0.1317, -60.173885, 4.1364923]
      - [0.1696, -62.862667, 5.271599]
      - [0.0587, -15.588963, 3.689748]
      - [0.8679, 56.742783, 4.663461]
      - [0.8997, 51.429657, 3.6065254]
      - [0.3035, -9.256441, 6.981115]
      - [0.5035, 5.5858774, 4.4844275]
      - [0.5354, 23.90395, 5.0006313]
      - [0.6112, 52.210583, 3.1327562]
      - [0.6431, -2.690318, 4.3644586]
      - [0.1897, -79.57395, 8.643778]
      - [0.8839, 49.468193, 8.639694]
      - [0.9916, 9.448157, 4.942951]
      - [0.1929, -103.51263, 12.967487]
      - [0.2248, -53.03998, 3.7592783]
      - [0.3006, -47.153576, 8.856242]
      - [0.3841, -35.203197, 3.7984633]
      - [0.4159, 16.485374, 7.8036556]
      - [0.6931, 90.54293, 4.9942923]
reproduce:
  command: >-
    python3 findings/code/tyc-1704-670-1-quadruple/scripts/fold_b.py &&
    python3 findings/code/tyc-1704-670-1-quadruple/scripts/rv_alias.py 2834424909211911424 1.1612744895333205 2825.641623196489 1095.274371644426 &&
    python3 findings/code/tyc-1704-670-1-quadruple/scripts/ast_tests.py 2834424909211911424 1095.274371644426 &&
    python3 findings/code/tyc-1704-670-1-quadruple/scripts/ast_tests.py 2834425703780344704 1095.274371644426 &&
    python3 findings/code/tyc-1704-670-1-quadruple/scripts/ztf_fold.py tycB 338.89536802020575 20.331983047097133 1.1612744895333205 2825.641623196489 0.9998400000000001
  files:
  - path: findings/code/tyc-1704-670-1-quadruple/SKYDEX.txt
    label: What the files are, how they were made, what differs from the project's scripts
  - path: findings/code/tyc-1704-670-1-quadruple/scripts/fold_b.py
    label: Phase-folded velocities of B for the plot on this page
  - path: findings/code/tyc-1704-670-1-quadruple/scripts/rv_alias.py
    label: Test 2, which period the velocities of B follow (grid of 99,997 periods)
  - path: findings/code/tyc-1704-670-1-quadruple/scripts/rv_lib.py
    label: Orbit functions of the velocity test
  - path: findings/code/tyc-1704-670-1-quadruple/scripts/ast_tests.py
    label: Test 3, the long orbit in the epoch astrometry of B, with A as control
  - path: findings/code/tyc-1704-670-1-quadruple/scripts/ast_lib.py
    label: Loader and orbit functions of the astrometry test
  - path: findings/code/tyc-1704-670-1-quadruple/scripts/ztf_fold.py
    label: Test 1, the eclipses in the ZTF g light curve of B
  - path: findings/code/tyc-1704-670-1-quadruple/data/epoch_rvs_2834424909211911424.csv
    label: Gaia DR4 epoch velocities of B
  - path: findings/code/tyc-1704-670-1-quadruple/data/epoch_rvs_2834425703780344704.csv
    label: Gaia DR4 epoch velocities of A
  - path: findings/code/tyc-1704-670-1-quadruple/data/epoch_ast_2834424909211911424.csv
    label: Gaia DR4 epoch astrometry of B (one row per CCD)
  - path: findings/code/tyc-1704-670-1-quadruple/data/epoch_ast_2834425703780344704.csv
    label: Gaia DR4 epoch astrometry of A (one row per CCD)
  - path: findings/code/tyc-1704-670-1-quadruple/data/epoch_phot_2834424909211911424.csv
    label: Gaia DR4 epoch photometry of B
  - path: findings/code/tyc-1704-670-1-quadruple/data/epoch_phot_2834425703780344704.csv
    label: Gaia DR4 epoch photometry of A
  - path: findings/code/tyc-1704-670-1-quadruple/data/ztf_tycB.csv
    label: ZTF light curves within 3 arcsec of B (IRSA)
  - path: findings/code/tyc-1704-670-1-quadruple/data/tab-nss_two_body_orbit.csv
    label: Gaia DR4 nss_two_body_orbit rows of B
  - path: findings/code/tyc-1704-670-1-quadruple/data/tab-all_source_rvs.csv
    label: Gaia DR4 all_source_rvs rows of A and B
  - path: findings/code/tyc-1704-670-1-quadruple/expected/fold_b.csv
    label: Output of fold_b.py, the points of the plot
  - path: findings/code/tyc-1704-670-1-quadruple/expected/rv_alias_B.txt
    label: Output of rv_alias.py as the project recorded it (stopped before the 1,095 d comparison)
  - path: findings/code/tyc-1704-670-1-quadruple/expected/ast_tests_B.txt
    label: Output of ast_tests.py for B
  - path: findings/code/tyc-1704-670-1-quadruple/expected/ast_tests_A.txt
    label: Output of ast_tests.py for A, the control
  - path: findings/code/tyc-1704-670-1-quadruple/expected/ztf_fold_B.txt
    label: Output of ztf_fold.py
  - path: findings/code/tyc-1704-670-1-quadruple/expected/gaia_fold_tyc.txt
    label: Output of the project's Gaia photometry fold (script not included)
  repo: null
  data_inputs: >-
    Gaia DR4 epoch velocities, epoch astrometry and epoch photometry of A and B, and their rows of
    nss_two_body_orbit and all_source_rvs. ZTF DR light curves from IRSA. TESS-SPOC light curve of
    TIC 242347308 (period and epoch only; the light curve is not included). Python 3 with numpy,
    scipy, pandas and requests.
credit:
  observed_by: ESA Gaia; NASA TESS (TESS-SPOC light curves); ZTF
  measured_by: >-
    ESA Gaia DR4 (the 1,095 d orbit of B); Zack Piper (@Sylonin), with AI agents (Claude) (eclipse
    tests, velocity period search, refit of the epoch astrometry, the count)
  found_by: Zack Piper (@Sylonin), with AI agents (Claude)
data:
  survey: Gaia DR4, TESS, ZTF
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
    No match. Skydex has no entry within 10 arcmin and no shared identifier. Zenodo has 0 records
    for 5 queries. SIMBAD lists A as a star without class with one reference, and has no object
    within 5 arcsec of B. The WDS and the MSC on VizieR have no row within 60 arcsec of A. arXiv
    has 0 results for 5 queries; 2 of them failed first with HTTP 429 and gave 0 on a retry.
reported_to: not yet
---

## Evidence

The plot shows the valid Gaia DR4 epoch velocities of B, folded on twice the TESS dip period with
phase 0 at a TESS eclipse. A fit at that period gives K = 60.5 ± 1.1 km/s. Gaia DR4 counts 39
velocity transits for B; its epoch table has 40 rows, of which 38 are valid.

Project page: https://stellar.sperg.net/finds/2-tyc-1704-670-1

## Measured

Taken from Gaia DR4 tables:

- B has an Orbital solution of 1,095.27 ± 4.79 days, significance 72.4.
- A: G = 9.82, RUWE 0.98. B: G = 12.91, 10.1 arcsec from A.

Our measurements:

- TESS: the TESS-SPOC light curve of TIC 242347308 has dips every 1.16127 days. Odd and even dips
  differ in depth, so the orbit is 2.32254 days.
- Gaia photometry, folded on the dip period: 5 of 92 transits of B fall in eclipse, 0.0761 mag
  faint, z = 6.86. For A it is 5 of 96, 0.0008 mag, z = 0.32.
- ZTF g light curve of B: 1,208 good points from 2018 to 2025, 28 in eclipse, 0.076 mag faint,
  6.8 sigma, 61% of them faint by more than the scatter. The same window at 17 other phases gives
  -2.9 to +1.7 sigma.
- Velocities of B: a grid of 99,997 periods has its best at 2.32251 days, chi-square 884.5 for 32
  degrees of freedom. The next distinct period, 0.8965 days, has 1,539.7. The dip period of
  1.16127 days has 2,161.0. At twice the dip period the fit gives K = 60.5 ± 1.1 km/s and a
  conjunction 0.031 days (0.013 of the period) from an eclipse.
- Epoch astrometry of B: 84 transits from 2014.89 to 2020.04, median error 0.036 mas. Five
  parameters leave an rms of 1.49 mas. The grid search has its best period at 1,073.6 days. The
  refined fit gives P = 1,092.9 days (1,088.6 to 1,097.2), e = 0.30, a0 = 2.916 mas, 381 times its
  error, and leaves 0.099 mas.
- Control A, in the same transits: five parameters fit it to 0.033 mas. Its best "orbit" has
  a0 = 0.058 mas, 2.6 times its error.
- Scan angle: harmonics 3 and 5 in place of the orbit leave a chi-square of 67.5 where the orbit
  leaves 0.5.

## Inferred

- Four stars: A, the two stars of the eclipsing pair B, and the body on the 1,095 day orbit around
  B. Gaia DR4 and the project's automated count have three, A, B and that body.
- The ratio of the outer to the inner period of B is 472.
- The body on the long orbit has no measured mass. If it gives no light, and the pair has 0.9
  solar masses, an orbit of 2.916 mas at 76.2 pc and 1,093 days needs about 0.11 solar masses.
- B gives 5.5% of the summed light in Gaia G and 8.8% in Gaia RP, which is close to the TESS band
  (arithmetic from the DR4 magnitudes).

## Confidence

Candidate. Tests 1 to 4 of the project, fixed before the epoch data were read, pass:

1. The eclipse is on B: pass on the Gaia photometry and on ZTF. The TESS pixel test was not run.
2. The velocities follow the eclipse period: pass on the grid. The DR4 velocity errors are too
   small here by a factor of about 5 (chi-square 882 for 32), so the errors of the fit are too
   small as well. Its eccentricity of 0.107 ± 0.017 is not to be trusted.
3. The long orbit is real and belongs to B: pass on the refined fit, not on the grid of the search.
   The grid's best period is 4.5 sigma from DR4. The test text said "the search".
4. Novelty: pass. ASAS-SN and El-Badry et al. 2021 were not checked.

A review session without the history of the work read the notes and scripts, ran its own fits,
and found that the candidate holds.

What rests on few measurements: an artefact of the astrometry with a period near 3 years is
excluded only by the scan-angle test and the control star. A background eclipsing star within
about 1 arcsec of B cannot be ruled out with these data. No spectrum shows two sets of lines, and
no image resolves B.

## Left out

- The TESS light curve itself. Only its period and epoch are used here.
- The Gaia source 2834425703781956736, 1.17 arcsec from A (G = 15.22, parallax 7.80 ± 1.45 mas,
  RUWE 38.5). It is not counted.
- Depths. The search tool's box depth of 0.44% is in the summed light, the two eclipses averaged.
  A review session measured 0.66% and 0.39% in the TESS-SPOC light curve, which is 7% and 4% of
  the light of B. The project did not repeat that.
- The VSX has one row 52 arcsec from B: Gaia DR3 2834424844786887168, a pulsator candidate of
  G = 14.95 without a period. It is not B.

## Open questions

- A spectrum of B that shows two sets of lines.
- An image that resolves B.
- A TESS pixel-level test of which star dims.

## Reproduce

Scripts and data are in findings/code/tyc-1704-670-1-quadruple/. SKYDEX.txt says how the CSV files
were made and what was changed in the project's scripts (input paths only). rv_alias.py takes
more than an hour; the other scripts take a few minutes or less. Its output in expected/ is the
one the project recorded on 2026-12-10; a rerun on these files was stopped after 61 minutes. Python 3 with numpy, scipy, pandas
and requests (requests only if the ZTF file is missing).

```
python3 findings/code/tyc-1704-670-1-quadruple/scripts/fold_b.py
python3 findings/code/tyc-1704-670-1-quadruple/scripts/rv_alias.py 2834424909211911424 1.1612744895333205 2825.641623196489 1095.274371644426
python3 findings/code/tyc-1704-670-1-quadruple/scripts/ast_tests.py 2834424909211911424 1095.274371644426
python3 findings/code/tyc-1704-670-1-quadruple/scripts/ast_tests.py 2834425703780344704 1095.274371644426
python3 findings/code/tyc-1704-670-1-quadruple/scripts/ztf_fold.py tycB 338.89536802020575 20.331983047097133 1.1612744895333205 2825.641623196489 0.9998400000000001
```

Known check of 2026-12-13 (UTC): Skydex, Zenodo, SIMBAD, WDS, MSC and arXiv. The project's own
novelty test of 2026-12-10 also found: Kostov et al. 2025 list A and B among 872,724 unvetted
targets with eclipse-like events, without a period, and neither among their 10,001 vetted
eclipsing binaries. DR4 has no row for B in vari_eclipsing_binary; its classifier calls B
"SOLARLIKE" (0.96).

## Corrections

None yet.
