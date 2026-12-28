RELEASE COPY. Redacted: the name of a working folder and the names of two roles in the working group, replaced by words in square brackets. Nothing else was changed. Check sum of the original: ORIGINALS.sha256.

# Expectations, written before the numbers existed (paper on the DR4 parallax correction near the anticentre)
Known when written: my earlier run ([earlier folder]), the [coordinator]'s check (twins, mixture, contam, krige). Not known: any of the items below.
1. Noise. My estimator is delta = plx_corr * ln(K_spec/K_phot); the [coordinator]'s is plx_corr - plx_orbit (linear). Simulation with published errors and the same cuts: bias of mine below 0.6 uas in size, of the linear one between -1 and -3 uas for the all-sky mean of the dark class; after correction the two agree within 1 uas. If not, no absolute all-sky number is quoted.
2. Region against twins, my estimator, dark class: +11 +- 3; f<0.08: +12 +- 2.
3. Giants against clean quasars, cell by cell (30 x 10 deg for |b|<20, larger outside; quasars probability > 0.5, proper motion within 3 sigma near the plane): weighted correlation +0.25 to +0.75; slope quasar on giant 0.3 to 0.9; of the 11 rotations of one map in longitude by 30 deg none, or at most one, reaches the true correlation. If the correlation is below 0.2 or three or more rotations reach it, the skies do not agree and the paper says so.
4. Correction function made from one half of the giants: on the other half the region mean falls from about +12 to within +-3.5 of the level elsewhere, the scatter of cell means outside the region does not grow by more than 0.3 uas; clean quasars |b|<10 in the region: from about +10 to between -6 and +5; quasars |b| 10-20 in the region may go negative (-3 to -8), which would show that the function overdoes it for faint stars there.
5. Red clump stars matched in distance, extinction, [Fe/H], colour: I do not trust any outcome in advance (P=0.5 for +3 to +12, 0.3 for 0 +- 3).
6. Cepheids (DR4 light curves, Wesenheit magnitudes, zero point taken from the rest of the plane): region minus rest +10 +- 8; with fewer than 40 stars beyond 2 kpc it does not decide.
7. Ring paradox (few list objects with proper motion between 3.5 and 5 sigma): I expect the low-probability objects of the region to show an upstream gate in proper motion: their pm2 distribution breaks off well below 25.
Sun Dec 27 02:43:55 UTC 2026

# Added 03:06Z, before the spectrum-only probability was fetched
8. Gaia's combined quasar probability uses parallax and proper motion as inputs. Repeat with the probability from the BP/RP spectrum alone (ap_class.classprob_dsc_specmod_quasar). Expected if stars are really there: doubtful objects of the region (probability < 0.01) stay above +30 uas, elsewhere in the plane within +-12; objects with probability > 0.5: region minus rest +3 to +12. If the doubtful class of the region falls below +15, the trap story is an artefact of the classifier and is taken out.
Sun Dec 27 03:02:28 UTC 2026
