# Orbit sizes in another direction: pulsating stars of the Kepler field
Not part of the argument of the paper. The clock table is not shipped; `python3 fetch_clocks.py`, then `python3 step7_clocks.py` recomputes the numbers below (`out/step7_clocks.txt` holds them).

**What.** The pulsations of a star in a binary arrive early and late by the light travel time across its orbit (Murphy et al. 2018, MNRAS 474, 4322). With the size of the same orbit in Gaia's images this gives a parallax: orbital parallax = 499.005 s x a sin i / (light travel time). It uses no Gaia velocity and no luminosity. It assumes that the companion gives no light.

**Result** (`step7_clocks.py`, own match of the published clock table with the orbits of DR4; l about 76 deg, b about +13 deg). Median ratio of the orbital parallax to Gaia's parallax:

| stars | number | listed | corrected |
|---|---|---|---|
| mass function below 0.03 | 90 | 1.083 +- 0.012 | 1.000 +- 0.007 |
| mass function below 0.08 | 137 | 1.065 +- 0.009 | 0.995 +- 0.006 |
| red giants with two orbits, same field, mass function below 0.03 | 524 | 1.078 +- 0.004 | 0.994 +- 0.004 |

**What it can say.** In this direction orbit sizes in the images and the published correction agree to about 1 per cent.

**What it cannot say.**
- It does not measure the error of the listed parallaxes alone. With the scale fixed to 1 the 90 stars ask for an offset of 62 +- 6 microarcseconds; with scale and offset both free for 93 +- 24 and a scale of 0.959 +- 0.029. Light of the companion lowers the ratio and trades against the offset.
- It tests orbit sizes, not velocities, on hotter stars than the giants of the paper.
- It says nothing about the box. None of the 41 TESS entries with period uncertainties in Tables 2 and 3 of Dholakia et al. (arXiv:2410.19729) lies at longitudes 120 to 240 degrees.
- The ratio falls weakly with period (137 stars, corrected): 1.010 +- 0.019 below 400 d, 0.998 +- 0.007 from 400 to 1300 d, 0.970 +- 0.015 above; 1.7 standard deviations from first to last.
