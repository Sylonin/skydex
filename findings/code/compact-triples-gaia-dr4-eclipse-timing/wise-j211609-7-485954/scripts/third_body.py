#!/usr/bin/env python3
"""Third body implied by the light-time amplitude, and the light it must give.

The pair's orbit around the common centre is |s| a0 / parallax (Gaia DR4 a0 and parallax). Kepler's
law gives the mass fraction f = m_C / m_ABC for pair masses 0.8 to 1.1 solar masses (Gaia DR3
GSP-Phot 3551 K, a reddened early-M pair; SHBoost 0.56 to 0.58 solar masses for one star). Light
share of the third star f (1 - 1/|s|) or f (1 + 1/|s|); main-sequence share from the M_G and mass
columns of Pecaut & Mamajek (data/eem_dwarf_mass_MG.csv, version 2022.04.16), the pair as two
equal stars. Upper bound on the third light from the Gaia DR4 primary eclipse depth (0.595 mag,
data/gaia_dr4_vari_eclipsing_binary.csv) and luminosity ratio (0.914, nss_two_body_orbit): the
primary eclipse can remove at most the light of the brighter star.
Dynamical delay (Borkovits et al. 2016 eq. 12) at f, for comparison with the light time.
"""

import numpy as np

import orbit_util as ou


def main():
    eem = ou.read_csv("eem_dwarf_mass_MG.csv")
    m_arr, g_arr = eem["Msun"], eem["M_G"]
    lum_ratio = float(ou.gaia_row("EclipsingBinary")["g_luminosity_ratio"])
    depth_g = float(ou.read_csv("gaia_dr4_vari_eclipsing_binary.csv")["derived_primary_ecl_depth"][0])
    print(f"EEM table: {len(m_arr)} dwarfs with mass and M_G, {m_arr.min():.3f} to {m_arr.max():.2f} "
          f"solar masses")

    def mg(m):
        return np.interp(m, m_arr, g_arr)

    dflux = 1 - 10 ** (-0.4 * depth_g)
    frac_a = 1 / (1 + lum_ratio)
    print(f"Gaia DR4 primary depth {depth_g:.3f} mag = flux loss {dflux:.3f}; brighter star {frac_a:.3f} of "
          f"the pair's light; third light at most {1 - dflux / frac_a:.3f}")
    p_yr = ou.P_OUT / 365.25
    for s_abs, lab in ((1.50, "|s| 1.50 (TESS fit, DR4 elements fixed)"), (1.65, "|s| 1.65 (free orbit)")):
        a_ab = s_abs * ou.A0_MAS / ou.PLX
        print(f"{lab}: pair's orbit {a_ab:.4f} au")
        for m_ab in (0.8, 0.9, 1.0, 1.1):
            ff = np.linspace(0.001, 0.9, 90000)
            a_tot = (m_ab / (1 - ff) * p_yr ** 2) ** (1 / 3)
            f = ff[np.argmin(np.abs(ff * a_tot - a_ab))]
            m_c = f * m_ab / (1 - f)
            l_pair = 2 * 10 ** (-0.4 * mg(m_ab / 2))
            l_c = 10 ** (-0.4 * mg(m_c))
            ms = l_c / (l_pair + l_c)
            dyn = f / (2 * np.pi) * ou.P_ECL ** 2 / ou.P_OUT * (1 - ou.E_OUT ** 2) ** -1.5 * 86400
            print(f"  pair {m_ab:.1f}: f {f:.3f}, m_C {m_c:.3f}; light share {f * (1 - 1 / s_abs):.3f} "
                  f"or {f * (1 + 1 / s_abs):.3f}; main sequence {ms:.3f} (M_G pair star "
                  f"{mg(m_ab / 2):.2f}, third {mg(m_c):.2f}); dynamical delay {dyn:.2f} s")


if __name__ == "__main__":
    main()
