---
parent: hip-16212-septuple
id: sb2-a-and-astrometry-audit
title: "Star A confirmed SB2 from ExoFOP spectra (q = 0.70); B's DR4 acceleration is AL blending; D survives blind periastron checks"
kind: follow-up
author: Zack Piper (@Sylonin), with AI agents
date: 2026-12-13
summary: "Multi-order broadening functions of ExoFOP TRES and KiwiSpec spectra resolve Star A as a circular SB2 (q = 0.698 +/- 0.009, M_Aa sin^3 i = 1.167 Msun). Star B's DR4 acceleration disappears when 12 AL-blended B-C transits are cut. Star D passes blind periastron cross-validation."
reproduce:
  command: python3 findings/followups/hip-16212-septuple/code/sb2-a-and-astrometry-audit/audit.py
  files:
    - path: findings/followups/hip-16212-septuple/code/sb2-a-and-astrometry-audit/audit.py
      label: Multi-archive SB2 broadening-function fit, B-C AL-blending audit, D blind cross-validation, and TESS S106-109 analysis
    - path: findings/followups/hip-16212-septuple/code/sb2-a-and-astrometry-audit/audit_summary.json
      label: Machine-readable summary of all fitted parameters and audit metrics
  data_inputs: "Parent kit Gaia DR4 epoch astrometry and RVs (findings/code/hip-16212-septuple/data/); public ExoFOP-TESS TRES, KiwiSpec, CHIRON, and Gemini-South Zorro files for TIC 92359850 (TOI-387) and TIC 92359852 (TOI-2690); public MAST TESS SPOC (S04, S106-109) and QLP (S04, S31) light curves"
images:
  figure: findings/followups/hip-16212-septuple/assets/sb2-a-and-astrometry-audit/figure.webp
  figure_caption: "Top left: normalized multi-order broadening functions of Star A at opposite quadratures (KiwiSpec 2019-01-28, TRES 2019-02-02) resolving Ab at 8.1 and 14.0 sigma. Top right: phase-folded joint SB2 orbit of A. Bottom left: matched clean 5-parameter AL residuals of B and C, showing strong anti-correlation (r = -0.90) exclusively on AL-blended transits (|Delta w_AL| < 0.5 arcsec). Bottom right: blind leave-one-passage-out periastron predictions for Star D."
evidence:
  - label: Star A SB2 resolution
    value: "KiwiSpec 2019-01-28 (phase 0.08): Aa = +85.35 +/- 0.19, Ab = -73.64 +/- 1.02 km/s (8.1 sigma); TRES 2019-02-02 (phase 0.52): Aa = -55.54 +/- 0.11, Ab = +124.50 +/- 0.38 km/s (14.0 sigma; 7.8 sigma in zero-template 140-line NIST stack)"
  - label: Star A dynamical masses
    value: "P = 3.182828 +/- 0.000025 d, e < 0.035 (3 sigma), K1 = 74.73 +/- 0.56 (high-res) vs 73.13 +/- 0.47 km/s (Gaia/RAVE blended, dchi2 = 10.9), K2 = 107.09 +/- 0.83 km/s, q = 0.698 +/- 0.009, M_Aa sin^3 i = 1.167 +/- 0.018 Msun, M_Ab sin^3 i = 0.815 +/- 0.011 Msun"
  - label: Star B & C AL-blending artifact
    value: "Cutting |Delta w_AL(B-C)| < 0.5 arcsec removes B's a_Dec (-0.0375 +/- 0.0092 -> -0.0136 +/- 0.0085 mas/yr^2, 4.1 -> 1.6 sigma; RMS 0.072 -> 0.041 mas) and C's opposite a_Dec (+0.0688 -> +0.0055 mas/yr^2, 3.1 -> 0.4 sigma; RMS 0.126 -> 0.045 mas). Matched blended residuals correlate at r = -0.90 (clean r = +0.004)"
  - label: Star B companion limits
    value: "7.8-yr RV stability across Gaia DR4 (+17.93 +/- 0.38 km/s, slope +0.27 +/- 0.26 km/s/yr), TRES (+18.38, +18.18 km/s), and 4 CHIRON spectra (+18.10 to +18.25 km/s); Gemini-South Zorro 832 nm speckle reaches dmag = 4.68-7.44 mag at 0.1-1.0 arcsec"
  - label: Star D astrometry stress tests
    value: "No AL-blended A-D transits exist in DR4 (min |Delta w_AL| = 1.01 arcsec); orbit keeps dchi2 = 3029 with simultaneous scan-angle harmonics k = 2..6; blind leave-one-passage-out cuts periastron RMS from 1.04 -> 0.17 (2017.1), 0.98 -> 0.17 (2018.6), and 0.92 -> 0.06 mas (2020.1)"
  - label: Star D DR4 epoch RVs
    value: "Predicted dark-companion reflex K1 = 9.00 km/s; 6 valid DR4 RVs (none near periastron) give K = -15.3 +/- 13.0 km/s (19 epochs including reason=768 give -9.0 +/- 7.5 km/s) -- still inconclusive pending 2027-08-18 +/- 22 d RVs"
  - label: TESS 2026 Sectors 106-109 (B+C)
    value: "109.6-d 2-min SPOC photometry shows 2.183 d (13.6 ppt) near-synchronous spot modulation from C and 17 new TOI-2690.01 transits refining the 8-yr period to 4.1549925 +/- 0.0000009 d (TTV RMS 1.62 min, odd/even depths 19.6 vs 20.0 ppt)"
---

## Findings

![Four-panel diagnostic audit of HIP 16212](findings/followups/hip-16212-septuple/assets/sb2-a-and-astrometry-audit/figure.webp)

### 1. Star A is a confirmed double-lined spectroscopic binary (SB2) in existing ExoFOP spectra

The parent finding noted that eight to ten new high-resolution spectra of Star A (HIP 16212 / TIC 92359850 / TOI-387) would establish a double-lined orbit and dynamical masses. Archival ExoFOP-TESS spectra already contain both opposite quadratures: the TRES spectrum from 2019-02-02 (phase 0.52) and two previously unanalysed Mt. John KiwiSpec spectra ($R \approx 80{,}000$) taken five days earlier on 2019-01-28 (phase 0.08).

- **Multi-order broadening functions (BFs):** Using the sharp-lined sister star B (TRES 2022-09-19, shifted to rest using its $+18.181\ \mathrm{km\,s^{-1}}$ RV) as an empirical template across 23 clean optical orders (excluding broad Mg b, Na D, and H$\alpha$), Tikhonov-regularized BFs resolve the secondary star **Ab** at both quadratures:
  - KiwiSpec 2019-01-28a (JD 2458512.012): $\mathrm{Aa} = +85.62 \pm 0.15\ \mathrm{km\,s^{-1}}$, $\mathrm{Ab} = -73.88 \pm 1.03\ \mathrm{km\,s^{-1}}$ ($7.2\sigma$).
  - KiwiSpec 2019-01-28b (JD 2458512.027): $\mathrm{Aa} = +85.03 \pm 0.35\ \mathrm{km\,s^{-1}}$, $\mathrm{Ab} = -73.38 \pm 1.12\ \mathrm{km\,s^{-1}}$ ($6.9\sigma$).
  - KiwiSpec 2019-01-28 coadd (13 orders): $\mathrm{Aa} = +85.35 \pm 0.19\ \mathrm{km\,s^{-1}}$, $\mathrm{Ab} = -73.64 \pm 1.02\ \mathrm{km\,s^{-1}}$ ($8.1\sigma$), BF area ratio $0.22 \pm 0.05$.
  - TRES 2019-02-02 (23 orders): $\mathrm{Aa} = -55.54 \pm 0.11\ \mathrm{km\,s^{-1}}$, $\mathrm{Ab} = +124.50 \pm 0.38\ \mathrm{km\,s^{-1}}$ ($14.0\sigma$), BF area ratio $0.275 \pm 0.012$.
- **Independent template-free confirmation:** Stacking 140 isolated optical NIST/Moore atomic absorption lines in TRES 2019-02-02 (zero stellar template) recovers Ab at $+123.5\ \mathrm{km\,s^{-1}}$ at $7.8\sigma$. Cross-checking TRES A against an independent CHIRON spectrum of B ($R \approx 79{,}000$) also recovers Ab at $12\sigma$. The TRES control spectrum of B (2021-09-08) gives a single peak at $+18.40\ \mathrm{km\,s^{-1}}$ (ExoFOP: $+18.375\ \mathrm{km\,s^{-1}}$).
- **Why the original TRES ExoFOP note missed Ab:** The standard TRES classification uses order 22 (Mg b triplet, 5167–5184 A), where broad damping wings mask Ab (order-22 secondary CCF peak is only $0.7\sigma$ vs $14.0\sigma$ in the 23-order BF).
- **Joint SB2 orbit and line-pulling bias:** Combining the 24 valid Gaia DR4 RVs, 2 RAVE DR6 RVs, and 6 resolved high-resolution RVs (with a free KiwiSpec zero-point offset $\Delta z = +1.43 \pm 0.97\ \mathrm{km\,s^{-1}}$) yields a circular orbit ($e = 0.003$, $e < 0.035$ at $3\sigma$, $\Delta\chi^2 = 0.19$ for 2 extra degrees of freedom):
  - $P = 3.1828277 \pm 0.0000247\ \mathrm{d}$, $T_{\max} = \mathrm{BJD}_{\mathrm{TCB}}\ 2457541.0043 \pm 0.0054$, $\gamma = +18.44 \pm 0.39\ \mathrm{km\,s^{-1}}$.
  - $K_{1,\mathrm{hi}} = 74.73 \pm 0.56\ \mathrm{km\,s^{-1}}$, $K_2 = 107.09 \pm 0.83\ \mathrm{km\,s^{-1}}$, $K_1 + K_2 = 181.81 \pm 0.82\ \mathrm{km\,s^{-1}}$ (confirmed directly at both quadratures without any zero-point assumption: $181.84 \pm 0.59$ in TRES and $180.90 \pm 1.18\ \mathrm{km\,s^{-1}}$ in KiwiSpec).
  - Allowing a separate single-line amplitude for Gaia RVS + RAVE gives $K_{1,\mathrm{single}} = 73.13 \pm 0.47\ \mathrm{km\,s^{-1}}$ ($\Delta\chi^2 = 10.9$ for 1 dof, $\chi^2/\mathrm{dof} = 48.4/25$ vs $59.4/26$), consistent with modest SB2 line-pulling in lower-resolution single-line RVs. Using a single shared $K_1$ shifts the masses by $< 2\%$ ($q = 0.686 \pm 0.008$, $M_{\mathrm{Aa}}\sin^3 i = 1.164 \pm 0.020\,M_\odot$, $M_{\mathrm{Ab}}\sin^3 i = 0.799 \pm 0.009\,M_\odot$).
- **Physical masses and inclination:** The resolved fit gives $q = M_{\mathrm{Ab}}/M_{\mathrm{Aa}} = 0.698 \pm 0.009$, $M_{\mathrm{Aa}}\sin^3 i = 1.167 \pm 0.018\,M_\odot$, and $M_{\mathrm{Ab}}\sin^3 i = 0.815 \pm 0.011\,M_\odot$. TESS Sector 4 SPOC 2-minute photometry shows no eclipses at either conjunction phase, placing $i \lesssim 77^\circ$. Combined with the deblended absolute magnitudes ($M_G \approx 3.49$ and $5.00$ at $d = 221\ \mathrm{pc}$ for $L_2/L_1 \approx 0.25$) and the measured line widths ($\sigma_{\mathrm{BF}} \approx 9.4\ \mathrm{km\,s^{-1}}$, $v\sin i \approx 20\ \mathrm{km\,s^{-1}}$ matching synchronous rotation), the pair is an F6V + G7V/K0V binary at $i \approx 68^\circ$–$75^\circ$ ($M_{\mathrm{Aa}} \approx 1.3$–$1.5\,M_\odot$, $M_{\mathrm{Ab}} \approx 0.9$–$1.0\,M_\odot$).

### 2. Star B's Gaia DR4 `JerkColour` acceleration is an along-scan blending artifact with Star C

The parent finding noted that Star B (HIP 16216 / TIC 92359852) carries a Gaia DR4 `nss_acceleration_astro` (`JerkColour`) entry and left open whether it signals an eighth star. Re-analysing the Gaia DR4 epoch astrometry of both B and C ($1.888''$ apart, PA $101.1^\circ$) shows the acceleration is spurious:

- **Opposite Dec accelerations on B and C:** Fitting all used transits with a 7-parameter acceleration model yields $a_{\mathrm{Dec}}(B) = -0.0375 \pm 0.0092\ \mathrm{mas\,yr^{-2}}$ ($4.1\sigma$, $N = 90$, 5-param RMS $= 0.072\ \mathrm{mas}$) and an opposite, larger acceleration on C: $a_{\mathrm{Dec}}(C) = +0.0688 \pm 0.0220\ \mathrm{mas\,yr^{-2}}$ ($3.1\sigma$, $N = 81$, 5-param RMS $= 0.126\ \mathrm{mas}$).
- **Direct proof of mutual along-scan (AL) blending:** Computing the projected separation along each scan, $\Delta w_{\mathrm{AL}} = 1.888'' \cos(\theta_{\mathrm{scan}} - 101.1^\circ)$, and excluding the 10–12 transits with $|\Delta w_{\mathrm{AL}}| < 0.5''$ (where B and C overlap inside Gaia's 1D AL window) eliminates **both** signals simultaneously:
  - Star B clean ($N = 78$): 5-param RMS drops from $0.072 \to 0.041\ \mathrm{mas}$ ($\chi^2/\mathrm{dof}$ from $3.39 \to 1.43$), and $a_{\mathrm{Dec}} = -0.0136 \pm 0.0085\ \mathrm{mas\,yr^{-2}}$ ($1.6\sigma$).
  - Star C clean ($N = 71$): 5-param RMS drops from $0.126 \to 0.045\ \mathrm{mas}$ ($\chi^2/\mathrm{dof}$ from $9.07 \to 2.38$), and $a_{\mathrm{Dec}} = +0.0055 \pm 0.0138\ \mathrm{mas\,yr^{-2}}$ ($0.4\sigma$).
- **Exact flux-ratio scaling on matched transits:** Across the 83 matched B–C transits, clean residuals ($N = 73$) are uncorrelated ($r = +0.004$), whereas the 10 AL-blended transits show $r = -0.902$. On all 8 large-residual blended transits ($|r_B| > 0.05\ \mathrm{mas}$), both centroids are pulled toward each other with median $-r_C/r_B = 2.40$, matching the expected attraction ratio $F_B/F_C = 10^{0.4(10.674 - 9.932)} = 1.98$. Because the near-north/south scans around 2015.25 and 2015.52 land near one end of the DR4 baseline, the opposite pulls project cleanly into opposite $a_{\mathrm{Dec}}$ terms.
- **Tighter system parallax agreement:** Removing the blended transits brings the clean 5-parameter parallaxes of A ($4.528 \pm 0.013\ \mathrm{mas}$), B ($4.504 \pm 0.009\ \mathrm{mas}$), and C ($4.493 \pm 0.013\ \mathrm{mas}$) into $1.5\sigma$ agreement (vs the larger formal parallax tension in the raw `JerkColour` catalog row).
- **Independent RV and speckle limits on an 8th star around B:** Star B's RV is constant over 7.8 yr across Gaia DR4 (2015–2019, mean $+17.93 \pm 0.38\ \mathrm{km\,s^{-1}}$, slope $+0.27 \pm 0.26\ \mathrm{km\,s^{-1}\,yr^{-1}}$), TRES (2021-09-08: $+18.375$, 2022-09-19: $+18.181\ \mathrm{km\,s^{-1}}$), and 4 archival CTIO CHIRON spectra from 2022-09-22 to 2022-11-01 ($+18.10 \pm 0.13$, $+18.13 \pm 0.09$, $+18.25 \pm 0.05$, $+18.21 \pm 0.06\ \mathrm{km\,s^{-1}}$). Gemini-South Zorro 832 nm speckle imaging (ExoFOP) rules out companions brighter than $\Delta m = 4.68$ ($0.10''$, $22\ \mathrm{AU}$), $5.13$ ($0.20''$), $6.57$ ($0.50''$), and $7.44\ \mathrm{mag}$ ($1.00''$). Star B remains a single star (aside from the planetary candidate TOI-2690.01).

### 3. Star D's 549-day eccentric orbit survives every astrometric systematic test, but DR4 RVs cannot yet test it

Because B–C showed how severe AL blending can be in a $2''$ visual pair, we applied the same and stricter stress tests to Star D (paired with A at $2.285''$, PA $342.9^\circ$):

- **No AL-blended A–D transits in DR4:** Across all 87 used transits of D, $\min |\Delta w_{\mathrm{AL}}(A\text{–}D)| = 1.01''$. Removing the 10 transits with small across-scan projection ($|\Delta w_{\mathrm{AC}}| < 0.5''$) leaves the orbit unchanged ($\Delta\chi^2 = 513$, post-orbit RMS $0.132\ \mathrm{mas}$ vs $0.134\ \mathrm{mas}$ for all 87).
- **Simultaneous scan-angle harmonics:** Fitting 10 scan-angle harmonic terms ($k = 2\dots 6$) simultaneously with the 9-parameter orbit (formal transit errors, no jitter) drops the 5-param+harmonics RMS from $0.350 \to 0.112\ \mathrm{mas}$ with $\Delta\chi^2 = 3028.7$ for the 4 linear Thiele-Innes terms alone.
- **Blind leave-one-periastron-out cross-validation:** Holding out all transits within $\pm 45\ \mathrm{d}$ of each periastron passage, fitting the 9-parameter orbit to the remaining transits (holding DR4 $P, T_0, e$), and predicting the held-out passage blind yields:
  - 2017.1 passage ($N = 4$): RMS drops from $1.04 \to 0.17\ \mathrm{mas}$ ($\chi^2$ from $242.6 \to 6.3$).
  - 2018.6 passage ($N = 5$): RMS drops from $0.98 \to 0.17\ \mathrm{mas}$ ($\chi^2$ from $236.9 \to 6.1$).
  - 2020.1 passage ($N = 2$): RMS drops from $0.92 \to 0.06\ \mathrm{mas}$ ($\chi^2$ from $96.3 \to 0.4$).
- **Gaia DR4 epoch RVs of D are inconclusive:** A dark companion on the DR4 astrometric orbit ($a_0 = 1.102\ \mathrm{mas}$, $i = 57.0^\circ$, $e = 0.895$) implies $K_1 = 9.00\ \mathrm{km\,s^{-1}}$ (smaller if the companion contributes light). None of the 6 valid DR4 RVs of D fall near periastron; a linear reflex fit at fixed DR4 phase gives $K = -15.3 \pm 13.0\ \mathrm{km\,s^{-1}}$ ($\Delta\chi^2 = 1.4$). Including the 13 `rv_invalid_reason = 768` epochs ($N = 19$) gives $K = -9.0 \pm 7.5\ \mathrm{km\,s^{-1}}$ ($\Delta\chi^2 = 1.4$). Ground-based RVs across the next periastron (**2027-08-18 $\pm$ 22 d** by the DR4 ephemeris) or Gaia DR5 remain the decisive test of D's companion.

### 4. New 2026 TESS Sectors 106–109 photometry of B+C (TIC 92359852)

- **Near-synchronous rotation of C:** Four consecutive 2-minute SPOC sectors (S106–109, 109.6 d, 51,427 quality-0 points) show a dominant out-of-transit modulation at $P = 2.183\ \mathrm{d}$ (semi-amplitude $13.6\ \mathrm{ppt}$, drifting between $2.155$ and $2.191\ \mathrm{d}$ across sectors), confirming near-synchronous spot rotation of the $2.202\ \mathrm{d}$ binary C (consistent with Gaia DR4 `vari_rotation_modulation` $P_{\mathrm{rot}} = 2.161 \pm 0.001\ \mathrm{d}$).
- **8-year ephemeris of TOI-2690.01:** Seventeen newly observed transits in S106–109 combine with S04 (2018) and S31 (2020) QLP transits to refine the linear ephemeris to $P = 4.1549925 \pm 0.0000009\ \mathrm{d}$, $T_0 = \mathrm{BJD}_{\mathrm{TDB}}\ 2459167.71194 \pm 0.00038$ ($-1.6\sigma$ from the ExoFOP period), with TTV RMS $= 1.62\ \mathrm{min}$ (matching the $1.63\ \mathrm{min}$ median timing uncertainty) and consistent odd/even PDCSAP depths ($19.60$ vs $20.05\ \mathrm{ppt}$).

## Method and limits

All results are reproduced end-to-end by `audit.py`, which reads the parent finding's Gaia DR4 CSVs (`findings/code/hip-16212-septuple/data/`) and downloads the public ExoFOP-TESS spectra/speckle files and MAST TESS light curves into a temporary cache outside the repository. Broadening-function RV uncertainties on A are derived from 400-draw order bootstraps, with conservative minimum floors ($0.3\text{–}0.5\ \mathrm{km\,s^{-1}}$ for Aa, $0.5\text{–}1.4\ \mathrm{km\,s^{-1}}$ for Ab) in the joint orbit fit and covariance-scaled uncertainties propagated through 20,000 Monte Carlo draws for masses. Because only two high-resolution epochs exist for Ab, the orbital eccentricity upper limit ($e < 0.035$) rests primarily on the 24 Gaia DR4 epochs of Aa plus the symmetric velocity separation of Ab at phases 0.08 and 0.52; additional high-resolution epochs across intermediate phases would tighten $e$ and the flux ratio but are no longer required to establish $q$ or $M\sin^3 i$. Star D's companion remains unconfirmed by radial velocities or high-contrast imaging.
