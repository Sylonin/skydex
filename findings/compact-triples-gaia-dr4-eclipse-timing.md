---
id: compact-triples-gaia-dr4-eclipse-timing
name: Three compact triple candidates from Gaia DR4 orbits and TESS eclipse times
batch_count: 3
short_description: Three eclipsing pairs whose eclipse times follow outer orbits Gaia DR4 publishes, each likely with a third body
subtitle: Gaia DR4 · TESS · ZTF · V572 Lyr, TYC 7755-1138-1, WISE J211609.7+485954 · outer orbits 246, 283 and 214 days
claim: 'Three candidate compact triples. In V572 Lyr, TYC 7755-1138-1 and WISE J211609.7+485954 the eclipses come early and late with an outer orbit that Gaia DR4 already publishes for the light centre, so the eclipsing pair is on that orbit with a third body. The method is not ours: Roberts (2026, doi:10.5281/zenodo.25149326) published it for Gaia DR4 on 1,839 systems and did not test these three. Each stays a candidate with open points.'
claim_type: archival candidate
status: candidate
kind: compact-hierarchical-triple-candidate
moving: false
discoverer: Zack Piper (@Sylonin), with AI agents (Claude)
discovered_date: '2026-12-14'
viewer: data-plot
images:
  cutout: null
  cutout_label: Live survey cutout centred on V572 Lyr, the lead star of the plot
  fov_arcsec: 60
  survey: auto
  blink_surveys: []
  figure: null
coords:
  ra_deg: 275.409645
  dec_deg: 42.168677
  epoch_mjd: null
identifiers:
- V572 Lyr
- BD+42 3060
- TYC 3112-179-1
- TIC 7849727
- Gaia DR4 2114453601444545024
- TYC 7755-1138-1
- TIC 165494144
- RAVE J120131.4-373707
- Gaia DR4 3460522568491270784
- WISE J211609.7+485954
- ZTF J211609.75+485954.6
- TIC 62602104
- Gaia DR4 2165810380836234624
summary_rows:
- label: V572 Lyr · G 10.36 · 415 pc
  value: Pair 0.993304 d · Gaia DR4 orbit 245.751 ± 0.592 d
  dim: 'TESS times: size 1.08 ± 0.07 of the Gaia prediction with the shape free; s -0.923 ± 0.086 with Gaia elements held'
- label: V572 Lyr · open
  value: Eccentricity from the times 0.41 ± 0.05, Gaia 0.18 ± 0.06
  dim: e cos w differs by 3.3 sigma; all elements together, chance 1.6%. Gaia double-lined velocities agree (k +1.3 ± 0.5)
- label: TYC 7755-1138-1 · G 10.43 · 402 pc
  value: Pair 1.279657 d · Gaia DR4 orbit 283.443 ± 0.499 d
  dim: 'The pair is the companion of a brighter star. TESS times: s -2.17 ± 0.15, real error about ± 0.6; Gaia masses predict 2.03'
- label: TYC 7755-1138-1 · open
  value: TESS alone; sectors 63 and 64 carry most of it
  dim: Without them p 0.07 at the Gaia period. One RAVE velocity of 2005 is 5 to 15 km/s off the orbit
- label: WISE J211609.7+485954 · G 15.29 · 243 pc
  value: Red dwarf pair 0.4212 d · Gaia DR4 orbit 214.245 ± 0.776 d
  dim: 'TESS times: s -1.500 ± 0.274. ZTF alone: s -1.28 ± 0.26. Times alone: 211.4 ± 1.4 d'
- label: WISE J211609.7+485954 · open
  value: Faint; two stars 3 arcsec away share the TESS pixels
  dim: ZTF and Gaia put the eclipse on the target. Gaia velocities cannot show the orbit
- label: Method
  value: 'Not ours: Roberts 2026, 1,839 systems'
  dim: doi:10.5281/zenodo.25149326. He did not test these three
viewer_data:
  export_pill: V572 Lyr · TESS eclipse time offsets per sector, with the Gaia DR4 light time curve
  plot:
    mode: timeseries
    x_label: TESS time (BTJD = BJD - 2457000)
    y_label: Eclipse time offset of V572 Lyr (s)
    legend_pos: bottom-left
    series:
    - label: TESS sector means of 418 eclipse times (errors scaled by 1.68)
      style: points
      color: '#1f1f1f'
      points:
      - - 1696.531
        - -37.62
        - 1.65
      - - 2022.91
        - -5.03
        - 2.06
      - - 2405.325
        - -8.72
        - 3.99
      - - 2732.047
        - -31.38
        - 1.8
      - - 2757.525
        - -9.92
        - 2.2
      - - 2782.798
        - 17.33
        - 2.34
      - - 3327.083
        - 56.32
        - 1.37
      - - 3466.401
        - -35.16
        - 1.72
      - - 3492.516
        - -11.81
        - 2.55
    - label: Gaia DR4 orbit, light time at s = -0.923
      style: line
      color: '#c23a2a'
      points:
      - - 1694.0
        - -37.08
      - - 1704.0
        - -44.76
      - - 1714.0
        - -48.24
      - - 1724.0
        - -47.78
      - - 1734.0
        - -43.9
      - - 1744.0
        - -37.29
      - - 1754.0
        - -28.61
      - - 1764.0
        - -18.5
      - - 1774.0
        - -7.54
      - - 1784.0
        - 3.74
      - - 1794.0
        - 14.88
      - - 1804.0
        - 25.41
      - - 1814.0
        - 34.92
      - - 1824.0
        - 42.99
      - - 1834.0
        - 49.22
      - - 1844.0
        - 53.18
      - - 1854.0
        - 54.49
      - - 1864.0
        - 52.79
      - - 1874.0
        - 47.79
      - - 1884.0
        - 39.38
      - - 1894.0
        - 27.74
      - - 1904.0
        - 13.51
      - - 1914.0
        - -2.12
      - - 1924.0
        - -17.49
      - - 1934.0
        - -30.86
      - - 1944.0
        - -40.85
      - - 1954.0
        - -46.75
      - - 1964.0
        - -48.5
      - - 1974.0
        - -46.51
      - - 1984.0
        - -41.38
      - - 1994.0
        - -33.81
      - - 2004.0
        - -24.45
      - - 2014.0
        - -13.92
      - - 2024.0
        - -2.76
      - - 2034.0
        - 8.52
      - - 2044.0
        - 19.45
      - - 2054.0
        - 29.6
      - - 2064.0
        - 38.55
      - - 2074.0
        - 45.89
      - - 2084.0
        - 51.2
      - - 2094.0
        - 54.09
      - - 2104.0
        - 54.16
      - - 2114.0
        - 51.08
      - - 2124.0
        - 44.63
      - - 2134.0
        - 34.8
      - - 2144.0
        - 21.95
      - - 2154.0
        - 6.95
      - - 2164.0
        - -8.79
      - - 2174.0
        - -23.51
      - - 2184.0
        - -35.58
      - - 2194.0
        - -43.87
      - - 2204.0
        - -47.98
      - - 2214.0
        - -48.08
      - - 2224.0
        - -44.67
      - - 2234.0
        - -38.43
      - - 2244.0
        - -30.02
      - - 2254.0
        - -20.09
      - - 2264.0
        - -9.22
      - - 2274.0
        - 2.05
      - - 2284.0
        - 13.23
      - - 2294.0
        - 23.88
      - - 2304.0
        - 33.58
      - - 2314.0
        - 41.89
      - - 2324.0
        - 48.42
      - - 2334.0
        - 52.75
      - - 2344.0
        - 54.48
      - - 2354.0
        - 53.25
      - - 2364.0
        - 48.76
      - - 2374.0
        - 40.85
      - - 2384.0
        - 29.67
      - - 2394.0
        - 15.77
      - - 2404.0
        - 0.25
      - - 2414.0
        - -15.27
      - - 2424.0
        - -29.04
      - - 2434.0
        - -39.6
      - - 2444.0
        - -46.13
      - - 2454.0
        - -48.49
      - - 2464.0
        - -47.02
      - - 2474.0
        - -42.33
      - - 2484.0
        - -35.08
      - - 2494.0
        - -25.95
      - - 2504.0
        - -15.55
      - - 2514.0
        - -4.45
      - - 2524.0
        - 6.84
      - - 2534.0
        - 17.85
      - - 2544.0
        - 28.14
      - - 2554.0
        - 37.3
      - - 2564.0
        - 44.91
      - - 2574.0
        - 50.55
      - - 2584.0
        - 53.82
      - - 2594.0
        - 54.34
      - - 2604.0
        - 51.75
      - - 2614.0
        - 45.82
      - - 2624.0
        - 36.48
      - - 2634.0
        - 24.05
      - - 2644.0
        - 9.29
      - - 2654.0
        - -6.44
      - - 2664.0
        - -21.44
      - - 2674.0
        - -33.99
      - - 2684.0
        - -42.89
      - - 2694.0
        - -47.63
      - - 2704.0
        - -48.3
      - - 2714.0
        - -45.38
      - - 2724.0
        - -39.52
      - - 2734.0
        - -31.39
      - - 2744.0
        - -21.65
      - - 2754.0
        - -10.89
      - - 2764.0
        - 0.35
      - - 2774.0
        - 11.57
      - - 2784.0
        - 22.34
      - - 2794.0
        - 32.2
      - - 2804.0
        - 40.75
      - - 2814.0
        - 47.57
      - - 2824.0
        - 52.25
      - - 2834.0
        - 54.4
      - - 2844.0
        - 53.64
      - - 2854.0
        - 49.65
      - - 2864.0
        - 42.26
      - - 2874.0
        - 31.54
      - - 2884.0
        - 17.99
      - - 2894.0
        - 2.63
      - - 2904.0
        - -13.01
      - - 2914.0
        - -27.15
      - - 2924.0
        - -38.26
      - - 2934.0
        - -45.42
      - - 2944.0
        - -48.39
      - - 2954.0
        - -47.47
      - - 2964.0
        - -43.21
      - - 2974.0
        - -36.3
      - - 2984.0
        - -27.41
      - - 2994.0
        - -17.17
      - - 3004.0
        - -6.15
      - - 3014.0
        - 5.15
      - - 3024.0
        - 16.23
      - - 3034.0
        - 26.66
      - - 3044.0
        - 36.02
      - - 3054.0
        - 43.88
      - - 3064.0
        - 49.84
      - - 3074.0
        - 53.5
      - - 3084.0
        - 54.45
      - - 3094.0
        - 52.35
      - - 3104.0
        - 46.93
      - - 3114.0
        - 38.09
      - - 3124.0
        - 26.09
      - - 3134.0
        - 11.61
      - - 3144.0
        - -4.09
      - - 3154.0
        - -19.3
      - - 3164.0
        - -32.31
      - - 3174.0
        - -41.81
      - - 3184.0
        - -47.19
      - - 3194.0
        - -48.45
      - - 3204.0
        - -46.03
      - - 3214.0
        - -40.56
      - - 3224.0
        - -32.73
      - - 3234.0
        - -23.19
      - - 3244.0
        - -12.55
      - - 3254.0
        - -1.35
      - - 3264.0
        - 9.91
      - - 3274.0
        - 20.77
      - - 3284.0
        - 30.79
      - - 3294.0
        - 39.56
      - - 3304.0
        - 46.67
      - - 3314.0
        - 51.7
      - - 3324.0
        - 54.26
      - - 3334.0
        - 53.95
      - - 3344.0
        - 50.46
      - - 3354.0
        - 43.59
      - - 3364.0
        - 33.35
      - - 3374.0
        - 20.18
      - - 3384.0
        - 5.0
      - - 3394.0
        - -10.71
      - - 3404.0
        - -25.19
      - - 3414.0
        - -36.83
      - - 3424.0
        - -44.61
      - - 3434.0
        - -48.21
      - - 3444.0
        - -47.83
      - - 3454.0
        - -44.04
      - - 3464.0
        - -37.48
      - - 3474.0
        - -28.85
      - - 3484.0
        - -18.77
      - - 3494.0
        - -7.83
reproduce:
  command: python3 findings/code/compact-triples-gaia-dr4-eclipse-timing/v572-lyr/scripts/sector_fit.py
  files:
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/README.txt
    label: What the kit holds
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/catalog.csv
    label: 'One row per star: identifiers, periods, timing scale s, third body'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/v572-lyr/README.txt
    label: 'V572 Lyr: README: files, run commands, run times, numbers each script prints'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/v572-lyr/data/gaia_dr4_epoch_astrometry.csv
    label: 'V572 Lyr: data gaia_dr4_epoch_astrometry.csv'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/v572-lyr/data/gaia_dr4_epoch_rv_double.csv
    label: 'V572 Lyr: data gaia_dr4_epoch_rv_double.csv'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/v572-lyr/data/gaia_dr4_nss_two_body_orbit.csv
    label: 'V572 Lyr: data gaia_dr4_nss_two_body_orbit.csv'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/v572-lyr/data/tess_minima.csv
    label: 'V572 Lyr: data tess_minima.csv'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/v572-lyr/expected/astrometry.txt
    label: 'V572 Lyr: expected output astrometry.txt'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/v572-lyr/expected/elements_compare.txt
    label: 'V572 Lyr: expected output elements_compare.txt'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/v572-lyr/expected/etv_fit.txt
    label: 'V572 Lyr: expected output etv_fit.txt'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/v572-lyr/expected/plot_model.csv
    label: 'V572 Lyr: expected output plot_model.csv'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/v572-lyr/expected/plot_points.csv
    label: 'V572 Lyr: expected output plot_points.csv'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/v572-lyr/expected/plot_points.txt
    label: 'V572 Lyr: expected output plot_points.txt'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/v572-lyr/expected/rv_fit.txt
    label: 'V572 Lyr: expected output rv_fit.txt'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/v572-lyr/expected/sector_fit.txt
    label: 'V572 Lyr: expected output sector_fit.txt'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/v572-lyr/expected/timing_orbit.txt
    label: 'V572 Lyr: expected output timing_orbit.txt'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/v572-lyr/scripts/astrometry.py
    label: 'V572 Lyr: script astrometry.py'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/v572-lyr/scripts/elements_compare.py
    label: 'V572 Lyr: script elements_compare.py'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/v572-lyr/scripts/etv_fit.py
    label: 'V572 Lyr: script etv_fit.py'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/v572-lyr/scripts/plot_points.py
    label: 'V572 Lyr: script plot_points.py'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/v572-lyr/scripts/rv_fit.py
    label: 'V572 Lyr: script rv_fit.py'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/v572-lyr/scripts/sector_fit.py
    label: 'V572 Lyr: script sector_fit.py'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/v572-lyr/scripts/timing_orbit.py
    label: 'V572 Lyr: script timing_orbit.py'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/v572-lyr/scripts/v572lib.py
    label: 'V572 Lyr: script v572lib.py'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/tyc-7755-1138-1/README.txt
    label: 'TYC 7755-1138-1: README: files, run commands, run times, numbers each script prints'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/tyc-7755-1138-1/data/gaia_dr4_epoch_rv.csv
    label: 'TYC 7755-1138-1: data gaia_dr4_epoch_rv.csv'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/tyc-7755-1138-1/data/gaia_dr4_nss_masses.csv
    label: 'TYC 7755-1138-1: data gaia_dr4_nss_masses.csv'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/tyc-7755-1138-1/data/gaia_dr4_nss_two_body_orbit.csv
    label: 'TYC 7755-1138-1: data gaia_dr4_nss_two_body_orbit.csv'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/tyc-7755-1138-1/data/times.csv
    label: 'TYC 7755-1138-1: data times.csv'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/tyc-7755-1138-1/expected/free_orbit.txt
    label: 'TYC 7755-1138-1: expected output free_orbit.txt'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/tyc-7755-1138-1/expected/ltte_fit.txt
    label: 'TYC 7755-1138-1: expected output ltte_fit.txt'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/tyc-7755-1138-1/expected/ltte_fit2.txt
    label: 'TYC 7755-1138-1: expected output ltte_fit2.txt'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/tyc-7755-1138-1/expected/mass_share.txt
    label: 'TYC 7755-1138-1: expected output mass_share.txt'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/tyc-7755-1138-1/expected/orbit.txt
    label: 'TYC 7755-1138-1: expected output orbit.txt'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/tyc-7755-1138-1/expected/predict_s.txt
    label: 'TYC 7755-1138-1: expected output predict_s.txt'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/tyc-7755-1138-1/expected/rv.txt
    label: 'TYC 7755-1138-1: expected output rv.txt'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/tyc-7755-1138-1/expected/sim_bias.txt
    label: 'TYC 7755-1138-1: expected output sim_bias.txt'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/tyc-7755-1138-1/scripts/free_orbit.py
    label: 'TYC 7755-1138-1: script free_orbit.py'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/tyc-7755-1138-1/scripts/ltte_fit.py
    label: 'TYC 7755-1138-1: script ltte_fit.py'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/tyc-7755-1138-1/scripts/ltte_fit2.py
    label: 'TYC 7755-1138-1: script ltte_fit2.py'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/tyc-7755-1138-1/scripts/mass_share.py
    label: 'TYC 7755-1138-1: script mass_share.py'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/tyc-7755-1138-1/scripts/orbit.py
    label: 'TYC 7755-1138-1: script orbit.py'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/tyc-7755-1138-1/scripts/predict_s.py
    label: 'TYC 7755-1138-1: script predict_s.py'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/tyc-7755-1138-1/scripts/rv.py
    label: 'TYC 7755-1138-1: script rv.py'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/tyc-7755-1138-1/scripts/sectors.py
    label: 'TYC 7755-1138-1: script sectors.py'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/tyc-7755-1138-1/scripts/sim_bias.py
    label: 'TYC 7755-1138-1: script sim_bias.py'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/wise-j211609-7-485954/README.txt
    label: 'WISE J211609.7+485954: README: files, run commands, run times, numbers each script prints'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/wise-j211609-7-485954/data/eem_dwarf_mass_MG.csv
    label: 'WISE J211609.7+485954: data eem_dwarf_mass_MG.csv'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/wise-j211609-7-485954/data/gaia_dr4_nss_two_body_orbit.csv
    label: 'WISE J211609.7+485954: data gaia_dr4_nss_two_body_orbit.csv'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/wise-j211609-7-485954/data/gaia_dr4_vari_eclipsing_binary.csv
    label: 'WISE J211609.7+485954: data gaia_dr4_vari_eclipsing_binary.csv'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/wise-j211609-7-485954/data/tess_chunks.csv
    label: 'WISE J211609.7+485954: data tess_chunks.csv'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/wise-j211609-7-485954/data/ztf_chunks.csv
    label: 'WISE J211609.7+485954: data ztf_chunks.csv'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/wise-j211609-7-485954/data/ztf_target_lightcurve.csv
    label: 'WISE J211609.7+485954: data ztf_target_lightcurve.csv'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/wise-j211609-7-485954/expected/robustness_bias.txt
    label: 'WISE J211609.7+485954: expected output robustness_bias.txt'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/wise-j211609-7-485954/expected/third_body.txt
    label: 'WISE J211609.7+485954: expected output third_body.txt'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/wise-j211609-7-485954/expected/timing_fits.txt
    label: 'WISE J211609.7+485954: expected output timing_fits.txt'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/wise-j211609-7-485954/expected/ztf_all_points.txt
    label: 'WISE J211609.7+485954: expected output ztf_all_points.txt'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/wise-j211609-7-485954/scripts/orbit_util.py
    label: 'WISE J211609.7+485954: script orbit_util.py'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/wise-j211609-7-485954/scripts/robustness_bias.py
    label: 'WISE J211609.7+485954: script robustness_bias.py'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/wise-j211609-7-485954/scripts/third_body.py
    label: 'WISE J211609.7+485954: script third_body.py'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/wise-j211609-7-485954/scripts/timing_fits.py
    label: 'WISE J211609.7+485954: script timing_fits.py'
  - path: findings/code/compact-triples-gaia-dr4-eclipse-timing/wise-j211609-7-485954/scripts/ztf_all_points.py
    label: 'WISE J211609.7+485954: script ztf_all_points.py'
  repo: null
  data_inputs: TESS SPOC light curves (V572 Lyr), TESScut pixels (TYC 7755-1138-1, WISE J211609.7+485954), ZTF DR light curve (WISE J211609.7+485954), Gaia DR4 nss_two_body_orbit, nss_masses, vari_eclipsing_binary, epoch astrometry and epoch velocities. The kits start from the eclipse times measured from them.
credit:
  observed_by: ESA Gaia; NASA TESS; ZTF (Palomar)
  measured_by: ESA Gaia DR4 (outer orbits, eclipse periods, masses); Zack Piper (@Sylonin), with AI agents (Claude) (eclipse times, light time fits, tests)
  found_by: Zack Piper (@Sylonin), with AI agents (Claude)
data:
  survey: Gaia DR4, TESS, ZTF
  release: Gaia DR4
  usage_rules: Public archives. Gaia data credit ESA/Gaia/DPAC.
known_check:
  date: '2026-12-15'
  sources:
  - Roberts 2026, Zenodo doi:10.5281/zenodo.25149326 and doi:10.5281/zenodo.25131255 (all tables and files)
  - SIMBAD and NASA ADS by every identifier
  - AAVSO VSX detail pages (no remarks on file)
  - VizieR, including Multiple Star Catalog 2026-06-19 and Shahaf et al. 2023 and 2024
  - 'Zenodo: metadata by every name and id, and the files of 76 related deposits searched by id and position'
  - 'Skydex: fresh clone of macrogrants/skydex at babb5ceb (2026-12-15 02:38 UTC), names, ids and 120 arcsec around each star'
  - 'arXiv: API by every name and id, and the astro-ph listing of the past week (640 papers, to 2612.19019)'
  - 'Published times of minima of V572 Lyr: IBVS 5060, 5224 and 6149, OEJV 94, Marchini et al. 2011 (JAAVSO 39, 102)'
  result: No earlier claim of a third body found for any of the three. Roberts 2026 ran the same method on 1,839 systems and did not test these three. A Zenodo record of Gaia SB1 inclinations (doi:10.5281/zenodo.25208722) lists the Gaia SB1 row of TYC 7755-1138-1 without a triple claim. Each search had a control that it found.
reported_to: not yet
---

## Evidence

An eclipsing pair that orbits a third star comes to its eclipses early or late by the light travel time across
that orbit. Gaia DR4 publishes orbits for the light centres of many eclipsing stars. Each such orbit predicts
the shape of that early-and-late curve, up to one scale s. On a sky orbit only the size of s counts; 1 is the
size the light centre predicts for a dark third body.

The method is not ours. Roberts (2026, Zenodo doi:10.5281/zenodo.25149326, version 1 of 2026-12-12
doi:10.5281/zenodo.25131255) published this test for Gaia DR4 before us, on 1,839 systems with TESS eclipse
times. He selected targets with an eclipse period below 10 days, a Gaia primary eclipse deeper than 0.03 mag
and a reference timing scale above 60 s, and kept those with at least five timed sectors. He did not test these
three stars. V572 Lyr (56.6 s) and WISE J211609.7+485954 (54.3 s) fall below his 60 s cut by his own formula.
TYC 7755-1138-1 (122.2 s) is in his target list but not among the 1,839; his record does not say why.

We ran the same kind of test on 499 Gaia DR4 eclipsing stars with orbits, from the project's pipeline. Each
case was then vetted with one protocol of four deciding tests: which star carries the eclipse; eclipse times
measured again; other causes (apsidal motion, spots, period change, one sector); and the orbit in the Gaia
epoch astrometry and not in stars scanned with it. The tests of each case were committed before its data were
read. The protocol passes 34 of the 39 known compact triples the search detects (5 stay not decided, none
fails) and none of 13 eclipsing binaries given another star's orbit. A fresh review with its own code then
redid each case. Fourteen other systems of the search are in Roberts' record or in Shahaf et al. (2023, 2024)
and are left out.

The plot shows V572 Lyr: the mean eclipse time offset of each TESS sector after a linear ephemeris, and the
light time curve of the Gaia DR4 orbit at the fitted s. In each star the eclipse times follow an orbit that
Gaia DR4 already publishes. What is new is that the eclipsing pair is on that orbit, with a third body.

Project pages: https://stellar.sperg.net/finds/42-v572-lyr, https://stellar.sperg.net/finds/49-tyc-7755-1138-1,
https://stellar.sperg.net/finds/50-wise-j211609-7-485954

## Measured

V572 Lyr (Gaia DR4 2114453601444545024, TIC 7849727, G 10.36, 415 pc):

- Gaia DR4: eclipsing double-lined orbit 0.993304 d; Orbital solution 245.751 ± 0.592 d, e 0.18 ± 0.06,
  significance 30.6.
- 418 TESS eclipse times in 9 sectors (14 to 80), Gaia elements held: s -0.923 ± 0.086 (18 sector times,
  jackknife over sectors), chi-square fall 2,425.5. Leaving out any one sector leaves a fall of at least 1,189.
  No shifted copy of the orbit in 2,000 does as well.
- Shape free: outer period 244.59 ± 0.55 d, e 0.406 ± 0.048, amplitude 61.1 ± 4.1 s, which is 1.080 ± 0.073
  times the 56.57 s the Gaia orbit predicts.
- The 18 double-lined Gaia DR4 velocity epochs move with the outer orbit: k +1.3 ± 0.5 on the orbit of the
  eclipse times (1 expected).

TYC 7755-1138-1 (Gaia DR4 3460522568491270784, TIC 165494144, G 10.43, 402 pc):

- Gaia DR4: eclipse period 1.279657 d; Orbital solution 283.443 ± 0.499 d, e 0.20, significance 44.1; SB1
  velocity orbit 281.80 ± 1.42 d, K 25.6 km/s; masses 1.20 and 1.59 solar masses, flux ratio 0.56.
- 242 TESS eclipse times in 7 sectors (10, 37, 63, 64, 90, 101, 111): s -2.17 ± 0.15 at the Gaia period
  (F-test p 4e-8); s -1.90 at 282.6 d, inside the Gaia error.
- Gaia epoch velocities (24): k +2.83 ± 0.17, against the sense of the eclipse times.

WISE J211609.7+485954 (Gaia DR4 2165810380836234624, TIC 62602104, G 15.29, 243 pc):

- Gaia DR4: eclipse period 0.4212 d, a detached pair; Orbital solution 214.245 ± 0.776 d, e 0.31 ± 0.12,
  significance 14.6.
- TESS eclipse times in 7 sectors (15 to 83): s -1.500 ± 0.274 (jackknife over chunks; ± 0.30 over sectors),
  chi-square fall 99.0. No shifted copy of the orbit in 2,000 does as well.
- ZTF alone, apart from TESS: s -1.28 ± 0.26 from all points (block bootstrap).
- TESS and ZTF times alone, orbit free: 211.4 ± 1.4 d, e 0.44 ± 0.23, amplitude 89.8 ± 15.8 s, argument of
  periastron turned by 180 degrees from Gaia's, as the sign of s says.

## Inferred

- V572 Lyr: a faint third body of about 0.32 to 0.37 solar masses, an M dwarf, for a pair of 2.7 to 2.8 solar
  masses from the Gaia velocities. The fit with Gaia's elements held gives too small an s: for a true size of
  1 it gives a median of 0.91 (16 to 84 percent 0.61 to 1.00).
- TYC 7755-1138-1: the eclipsing pair, about 1.6 solar masses, is the companion of a brighter star of about
  1.2 solar masses with 64 percent of the light. The Gaia DR4 masses alone predict a timing size of 2.03 (1.87
  to 2.20). With k +2.83 the mass share of the bright star is 0.40 to 0.43; Gaia gives 0.43.
- WISE J211609.7+485954: a third body of 0.24 to 0.33 solar masses giving 7 to 10 percent of the light, for a
  pair of 0.8 to 1.1 solar masses from its colour. The fit with the Gaia orbit held gives too small an s
  (1.37 for a true 1.5).

## Confidence

Candidates, by computed tests. All four deciding tests pass for each star, and a fresh review with its own code
holds each with corrections. Open points:

- V572 Lyr: the eccentricity from the eclipse times (0.41 ± 0.05) is not Gaia's (0.18 ± 0.06). In e cos w they
  differ by 3.3 sigma; with all elements the chance is 1.6 percent. Period and phase agree. The cause is not
  known.
- TYC 7755-1138-1: the signal rests on TESS alone, and sectors 63 and 64 carry most of it; without them the
  other sectors are not significant at the Gaia period (p 0.07). A simulation puts the real error of s near 30
  percent, about ± 0.6. The one RAVE velocity of 2005 lies 5 to 15 km/s above what the orbit predicts that night.
- WISE J211609.7+485954: the star is faint. Two background stars 3.05 and 3.41 arcsec away share the TESS
  pixels; ZTF and Gaia photometry, which separate them, put the eclipse on the target. The 8 Gaia velocities
  (scatter 157 km/s) cannot show the outer orbit. Spots move the eclipses (scatter 12 s against errors of 5 s).
  The detection appeared only after the project corrected wrong TESS time stamps in some QLP and TARS sectors.
- For all three, a companion closer than about 0.5 arcsec is not tested, and no full-text literature search
  behind ADS was done.

## Left out

- Fourteen systems the search also found are known: 13 are candidates in Roberts (2026) and one (Gaia DR3
  1097283368679759488) is a likely triple in Shahaf et al. (2023, doi:10.1093/mnras/stac3290; 2024,
  doi:10.1093/mnras/stae773).
- Nine other cases of the search are not decided yet and are not part of this entry.
- Ground times of minima of V572 Lyr (39 from 1999 to 2021) scatter too much to see a 61 s light time.
- ASAS-SN times of TYC 7755-1138-1 carry nothing at its 4 percent eclipse depth.

## Open questions

- Eclipse times with errors of a few seconds over one outer orbit of each star would measure the outer orbits
  apart from Gaia, and for V572 Lyr its eccentricity.
- Velocities of each eclipsing pair over its outer orbit, which this project cannot obtain.
- Spectra of TYC 7755-1138-1 that separate the lines of the bright star from those of the pair.

## Reproduce

One folder per star under findings/code/compact-triples-gaia-dr4-eclipse-timing/, each with a README, scripts, data and expected outputs. The kits
start from the eclipse times the project's reviews measured and from Gaia DR4 rows; they do not include the
light curves. Python 3 with numpy and scipy (pandas for V572 Lyr); about 5 minutes per star.

```
python3 findings/code/compact-triples-gaia-dr4-eclipse-timing/v572-lyr/scripts/sector_fit.py
python3 findings/code/compact-triples-gaia-dr4-eclipse-timing/tyc-7755-1138-1/scripts/ltte_fit2.py
python3 findings/code/compact-triples-gaia-dr4-eclipse-timing/wise-j211609-7-485954/scripts/timing_fits.py
```

Known check, 2026-12-15: no earlier claim of a third body was found for any of the three in SIMBAD, ADS, VSX, VizieR (including the Multiple Star Catalog of 2026-06-19), Zenodo (metadata and the files of 76 related deposits), Skydex and arXiv (by name and id, and the astro-ph listing of the past week). Each search had a control that it found. Published minima of V572 Lyr (IBVS 5060, 5224 and 6149, OEJV 94, Marchini et al. 2011) give linear ephemerides with no third body. A Zenodo record of Gaia SB1 inclinations (doi:10.5281/zenodo.25208722) lists the Gaia SB1 row of TYC 7755-1138-1 without a triple claim.

## Corrections

None yet.
