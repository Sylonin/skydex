Three compact triple candidates from Gaia DR4 orbits and TESS eclipse times
==============================================================================

Kit of the Skydex entry compact-triples-gaia-dr4-eclipse-timing and of the Zenodo record of the same name. One folder per star,
each with its own README.txt, scripts/, data/ and expected/:

  v572-lyr/                V572 Lyr, Gaia DR4 2114453601444545024 (project case 42)
  tyc-7755-1138-1/         TYC 7755-1138-1, Gaia DR4 3460522568491270784 (project case 49)
  wise-j211609-7-485954/   WISE J211609.7+485954, Gaia DR4 2165810380836234624 (project case 50)
  catalog.csv              one row per star: identifiers, periods, timing scale s, third body

Each kit starts from the eclipse times measured by the project's review of the case and from Gaia DR4
rows (and, for WISE J211609.7+485954, the ZTF light curve of the star). The light curves themselves are
not included. Scripts read only their own data/ folder, resolve paths relative to themselves, use no
network and fixed random seeds. Python 3 with numpy and scipy (pandas for v572-lyr). Each folder's
README lists the scripts, their run times and which headline number each prints; expected/ holds what
each script printed.

s is the scale of the light travel time curve that the Gaia DR4 orbit predicts for the eclipses. On a
sky orbit only its size counts; 1 is the size for a dark third body.

The method is not ours: Roberts (2026, doi:10.5281/zenodo.25149326) published the same test for Gaia
DR4 on 1,839 systems. He did not test these three.

Content CC BY 4.0, code MIT (Skydex); the Zenodo record is CC BY 4.0.
Zack Piper (@Sylonin), with AI agents (Claude).
