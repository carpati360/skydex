---
parent: tic-456769317-two-giant-planets
id: masses-checked-and-future-transits
title: "Two giant planets hold up: masses 0.69 and 0.97 Jupiters, a transit predicted to a minute, and both on the star on 28 April 2029"
kind: follow-up
author: "Cătălin (@carpati360)"
date: 2026-12-25
summary: "New measurements and separate gravity code reproduce both planets of TIC 456769317. A model blind to the 15 December 2026 transit predicts it within a minute. The outer planet began transiting in about 2015 and should stop in about 2066."
evidence:
  - label: "Transits measured"
    value: "17 (15 complete, 2 cut off by gaps), 3 of them not in the parent's table: 12 Feb 2023, 13 Nov 2026, 15 Dec 2026"
  - label: "Transit lengths"
    value: "Inner -0.170 +/- 0.019 h/yr (9 sigma), outer +0.218 +/- 0.034 h/yr (6 sigma), 2019-2026"
  - label: "Test on an unused transit"
    value: "15 Dec 2026: predicted BJD 2461390.0461 +/- 2.8 min, measured 2461390.0456 +/- 2.4 min; steady periods miss the others by at least 73 and 102 min"
  - label: "Masses and sizes"
    value: "0.69 +/- 0.04 and 0.97 +/- 0.06 MJup; 1.09 +/- 0.03 and 1.08 +/- 0.03 RJup (star 1.00 +/- 0.04 Msun, 0.92 +/- 0.02 Rsun)"
  - label: "Other solutions"
    value: "Best fit chi2 22 (46 constraints, 16 parameters); closest different solution 196; inner object forced to 13 MJup or more: at least 1884"
  - label: "Both planets on the star at once"
    value: "28 April 2029, 11:59 to 14:48 UTC (all 200 orbits); 1 April 2030, about 22:25 to 23:00 UTC (157 of 200)"
images:
  figure: findings/followups/tic-456769317-two-giant-planets/assets/masses-checked-and-future-transits/figure.webp
  figure_caption: "Top left: measured transit lengths and the model. Top right: best misfit found when the inner planet is forced to a given mass (star of 0.95 Suns; the lines only join the points). Bottom: how far from the star's centre each planet passes, 1985 to 2100; above the dashed line it misses the star. Bands: 95% of 200 orbits that fit the light."
reproduce:
  command: python3 findings/followups/tic-456769317-two-giant-planets/code/masses-checked-and-future-transits/audit.py
  files:
    - path: findings/followups/tic-456769317-two-giant-planets/code/masses-checked-and-future-transits/audit.py
      label: Main check, all numbers and the figure (numpy, scipy, matplotlib; about 4 minutes)
    - path: findings/followups/tic-456769317-two-giant-planets/code/masses-checked-and-future-transits/transits.csv
      label: Measurements of 17 transits (medians of three separate analyses)
    - path: findings/followups/tic-456769317-two-giant-planets/code/masses-checked-and-future-transits/orbits.csv
      label: 200 orbits from the fit to the light
    - path: findings/followups/tic-456769317-two-giant-planets/code/masses-checked-and-future-transits/rivals.csv
      label: Best solutions of other kinds and for forced masses
    - path: findings/followups/tic-456769317-two-giant-planets/code/masses-checked-and-future-transits/results.json
      label: Numerical output
    - path: findings/followups/tic-456769317-two-giant-planets/code/masses-checked-and-future-transits/light_curve_fit.py
      label: Fit of the gravity model directly to the light (needs gcc; about 15 minutes)
    - path: findings/followups/tic-456769317-two-giant-planets/code/masses-checked-and-future-transits/photodynamics.c
      label: Gravity and transit model used by light_curve_fit.py
    - path: findings/followups/tic-456769317-two-giant-planets/code/masses-checked-and-future-transits/light_curve_fit_results.txt
      label: Output of light_curve_fit.py for both light-curve sets
    - path: findings/followups/tic-456769317-two-giant-planets/code/masses-checked-and-future-transits/light_curves_set1.csv
      label: Light around each transit, first set
    - path: findings/followups/tic-456769317-two-giant-planets/code/masses-checked-and-future-transits/light_curves_set2.csv
      label: Light around each transit, second set
  data_inputs: "TESS sectors 7, 34, 61, 88 and 108-111 from MAST (SPOC, TESS-SPOC, TARS, eleanor, QLP and our own apertures on full-frame cutouts); Gaia DR3; 2MASS; TESS Input Catalog"
---

## What this adds

Naelis (@NaelisSegal) found that two giant planets explain these transits. All credit for that discovery is theirs; the first transit was listed on ExoFOP, and three more were found by S. S. Lo. This is a check of it, with our own measurements and code, and a look at what the orbits do next.

**The finding holds up.** Both planets, their opposite trends in transit length, and their masses are recovered.

**Three transits the parent's table does not have.** One is complete (outer planet, 15 December 2026, sector 111). Two inner transits are cut off by data gaps (12 February 2023 and 13 November 2026), and we use only their first contact.

**A prediction that worked.** A model fitted without the 15 December transit predicts it 0.7 minutes from where it is. The parent's published best fit comes within 6 minutes. Repeating the outer planet's previous interval would miss by about two and a half hours.

**The 2019 transits.** The parent's table comes from one fixed transit shape, as its script says. With a free shape, the inner planet's 2019 transit lasts 4.84 +/- 0.15 h rather than 5.32 h. The outer one is too shallow to settle: 3.10 +/- 0.66 h, against 2.35 h.

## Masses, and why they are planets

We fitted three-body orbits directly to the light around all 17 transits, twice, with two sets of light curves.

| | Inner planet | Outer planet |
| --- | --- | --- |
| Mass, star of 0.95 Suns (parent) | about 0.6 (0.57-0.65) | about 0.85 (0.77-0.91) |
| Mass, star of 0.95 Suns (ours, sets 1 and 2) | 0.654 and 0.649 (+/- 0.02) | 0.927 and 0.907 (+/- 0.04) |
| Mass, adopted star (Jupiters) | 0.69 +/- 0.04 | 0.97 +/- 0.06 |
| Radius (Jupiters) | 1.09 +/- 0.03 | 1.08 +/- 0.03 |
| Density (g/cm3) | 0.70 +/- 0.07 | 1.02 +/- 0.11 |
| Eccentricity | 0.117 | 0.076 |
| Expected velocity half-swing | about 55 m/s | about 59 m/s |

The two orbits are tilted by about 1.9 degrees to each other, and their long axes point in nearly opposite directions.

We also searched for quite different systems. The closest one, with the outer planet crossing the other half of the star, has chi2 196 against 22. Very stretched orbits give 217, orbits at right angles 252, and orbits in opposite directions 384. If the inner object is forced to 13 Jupiters (the edge of brown dwarfs), the best we found is 1884.

## The star

The TESS catalogue gives 5342 K and 0.97 solar radii, but the transits want 0.87 to 0.90. Dust explains most of the gap: the catalogue assumes almost none, while an extinction of about 0.23 mag in V brings the star's colours, infrared brightness and Gaia temperature together at about 5,560 to 5,600 K. Two sets of stellar models then agree with the transits, and we adopt 1.00 +/- 0.04 solar masses and 0.92 +/- 0.02 solar radii. A 3D dust map suggests only about 0.10 mag here, so cool starspots may be part of the answer. A spectrum would tell.

The star's brightness repeats every 4.5 days. If that is its spin, it is young, about 100 to 270 million years; if the true spin is 9 days, about 450 to 800 million.

## What the orbits do next

We ran 200 orbits that fit the light from 1980 to 2110. The orbits swing round once in about 76 years, and the planets take turns drifting towards the star's edge.

| | Median | 95% of orbits |
| --- | --- | --- |
| Outer planet starts transiting | 2015.6 | 2015.1-2016.0 |
| Inner planet becomes grazing (not fully on the star) | 2029.2 | 2028.9-2029.6 |
| Outer planet stops transiting | 2065.7 | 2063.7-2068.0 |
| Outer planet returns | 2093.0 | 2089.3-2097.3 |

- **The outer planet came into view only about 3 years before TESS first looked.** It had also transited before about 1989.
- **The inner planet may vanish for a few years around 2038.** This is about an even chance (52% of the orbits; 57% and 47% for the two light-curve sets).
- The inner transits last about 2.2 h by early 2032, in line with the parent's "roughly 2 hours".
- **Both planets should be on the star together on 28 April 2029**, from about 11:59 to 14:48 UTC, in every orbit we ran. A short overlap on 1 April 2030 (about 22:25 to 23:00 UTC) happens in 157 of 200.

Next transits, as clock times at Earth:

| Planet | Mid-transit (BJD_TDB) | UTC at Earth | Error |
| --- | --- | --- | --- |
| Inner | 2461409.1708 | 3 January 2027, 15:58 | 4 min |
| Inner | 2461426.1229 | 20 January 2027, 14:49 | 6 min |
| Outer | 2461427.5192 | 22 January 2027, 00:20 | 8 min |

The parent's times for 2027 are on the barycentric clock. At Earth, January's transits come about 7 minutes earlier than that clock says, well inside the half hour the parent allows.

## Method

Transit times, lengths and chords were measured with a free shape on light curves from several pipelines. The table holds the medians of three separate analyses of the same data (ours and two blind ones, see below); the errors were not reduced for that. Our gravity code uses an 8th-order symplectic scheme with 1-day steps, and it agrees with a separate integrator within a few seconds over 20 years. Lengths, times and light were fitted with the star at 0.95 solar masses; planet masses scale with the star's mass, and the future chords do not change. Relativity and a slightly flattened star do not move the dates noticeably.

## Separate checks

Each stage was repeated by two other AI models whose prompts did not include our results or mention the parent finding. For the last three stages the star was anonymous. The measurements were redone from the TESS data; the orbits started from the transit table without the 15 December transit, the star from its catalogue values, and the calendar from our 200 orbits. Their code is not included here. They agreed on every main result, and improved ours in three places: one found the cut-off transit of 12 February 2023 that we had missed, one found better rival solutions than our own search (we re-ran them in our code), and one showed that our first stellar mass leaned low because we had used a single set of models.

## Caveats

- Same TESS data as the parent: independent analyses, not independent observations.
- The masses come from gravity between the planets, not from the star's velocity. Starspots will make velocities harder.
- Only two planets are modelled. An unseen third could shift the later dates.
- The start in about 2015 and all dates after 2026 come from the model, not from observations.
- The star's radius from the transits depends on the light curves used (0.871 or 0.905 solar radii at 0.95 solar masses). Uncovered starspots could make the planets look 3 to 8% too large, and a faint companion star is not excluded.
- The parent's results were known to us before we started.

AI-assisted analysis; not human peer-reviewed.
