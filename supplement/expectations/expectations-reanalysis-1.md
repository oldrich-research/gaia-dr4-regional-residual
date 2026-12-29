# Own check of the Gaia DR4 parallax-correction find: what I expect, written before any own number
Claim under test (units/broken/SKY/RESULT.md section 2): near the anticentre (l 150-210, |b| < 15) the official correction makes parallaxes of bright giants too large by 16.2 +- 1.4 uas; quasars |b| < 10 there 14.5 +- 2.7, rest of the plane 0.4 +- 1.1.

Own estimator (a), giants: delta = (parallax - bias) - parallax_geo, parallax_geo = 29.7847 a0 sin i / (K P sqrt(1-e^2)) [mas, km/s, yr], in uas, not in logarithms; weighted with own errors, robust; slope with parallax taken out inside each region (scale error); regions are matched in parallax, G, colour before they are compared.
- I expect the region minus the rest: +11 +- 3 uas after matching, i.e. smaller than printed, same sign (P = 0.8 that it lies between 7 and 17).
Own estimator (b), quasars: own query with stricter cuts: proper motion consistent with 0 at 3 sigma, |parallax| < 3.5 sigma around the correction, G < 20, five- and six-parameter solutions apart, |b| in steps.
- If stars contaminate the quasar list, the parallax excess must fall with stricter proper-motion cuts and grow towards faint magnitudes, and it must appear as well at l 0-90 and 270-360 at the same |b|, where stars are denser.
- I expect +11 +- 4 for |b| < 10 at l 150-210 after the strict cuts (P = 0.65 that it stays above 6 with more than 2.5 sigma).
(c) the correction itself: I expect it to be a low-order smooth function of sky position (degree <= 3 or 4), so that a feature 60 degrees wide and 20 degrees high in the plane cannot be followed (P = 0.7).
Falls if: (b) gives 0 +- 4, or (a) vanishes when parallax, magnitude and colour are matched.
Sun Dec 27 02:08:25 UTC 2026
