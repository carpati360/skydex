---
parent: tyc-2844-2018-1-eclipsing-hierarchical-triple
id: three-body-model-and-gaia-eclipse
title: "Three-body model reproduces every eclipse time, and Gaia caught the one eclipse it predicts among 94 visits"
kind: follow-up
author: "Cătălin (@carpati360)"
date: 2026-12-15
summary: "A full three-body fit matches all eight TESS eclipse times within errors, including the 6-hour shift. It says one of 94 Gaia visits fell in an eclipse: that visit is the deepest dip. The orbits are tilted by under 14 degrees. Eclipse forecast to 2028."
reproduce:
  command: python3 findings/followups/tyc-2844-2018-1-eclipsing-hierarchical-triple/code/three-body-model-and-gaia-eclipse/audit.py
  files:
    - path: findings/followups/tyc-2844-2018-1-eclipsing-hierarchical-triple/code/three-body-model-and-gaia-eclipse/audit.py
      label: Times the TESS eclipses, fits the three-body model, tests it on Gaia photometry, makes the forecast (about 20 minutes on two cores, needs gcc)
    - path: findings/followups/tyc-2844-2018-1-eclipsing-hierarchical-triple/code/three-body-model-and-gaia-eclipse/threebody.c
      label: Three-body integrator and eclipse finder
    - path: findings/followups/tyc-2844-2018-1-eclipsing-hierarchical-triple/code/three-body-model-and-gaia-eclipse/results.json
      label: Fitted values with 68% ranges
    - path: findings/followups/tyc-2844-2018-1-eclipsing-hierarchical-triple/code/three-body-model-and-gaia-eclipse/eclipse_times.csv
      label: Eight TESS eclipse times with errors and model residuals
    - path: findings/followups/tyc-2844-2018-1-eclipsing-hierarchical-triple/code/three-body-model-and-gaia-eclipse/gaia_visits.csv
      label: All 94 Gaia visits with brightness change and predicted chance of being in eclipse
    - path: findings/followups/tyc-2844-2018-1-eclipsing-hierarchical-triple/code/three-body-model-and-gaia-eclipse/forecast.csv
      label: Predicted eclipses from December 2026 to December 2028
  data_inputs: "MAST: TESS-SPOC and QLP light curves of TIC 396557064, sectors 18, 58, 85. Gaia DR4 EPOCH_PHOTOMETRY, nss_two_body_orbit and nss_masses of source 340257518328698496"
images:
  figure: findings/followups/tyc-2844-2018-1-eclipsing-hierarchical-triple/assets/three-body-model-and-gaia-eclipse/figure.webp
  figure_caption: "Left: eclipse times against a constant period, simulated and observed. Middle: light lost at Gaia's visit of 29 June 2019. Right: tilt between the inner and outer orbits."
coords:
  ra_deg: 39.36891
  dec_deg: 43.482397
evidence:
  - label: Fit to TESS
    value: "Eight eclipse times and durations: chi2 5.0 for 16 data points; primaries within 0.6 min"
  - label: Blind test on Gaia photometry
    value: "1 of 94 visits predicted in eclipse (2019-06-29, 18 min after mid-eclipse); it is the deepest dip, 5.4% in RP and 2.6% in BP"
  - label: Orbit tilt
    value: "Inner and outer orbits within 14 deg of each other (95%); a retrograde orbit fits worse by 13 in chi2"
  - label: Inner pair
    value: "e = 0.196 ± 0.009; total mass 0.97 ± 0.05 solar masses"
  - label: Next primary eclipses
    value: "2026-12-19 18:09 and 2027-01-07 03:01 (BJD_TDB), ± 2 min"
---

## Findings

**Measured**
- **All of the parent's eclipse times are confirmed** with separate fits in two pipelines (TESS-SPOC and QLP).
- **One more eclipse is usable.** The parent left out the secondary at BTJD 3612.80 because TESS-SPOC data cut it off. QLP covers all of it: mid-eclipse is at 3612.795 ± 0.002.
- **Gaia saw an eclipse too.** Of 94 Gaia DR4 visits, the one on 2019-06-29 (BTJD 1656.629) is the faintest in each of the three bands: 5.4% of the light lost in RP, 3.7% in G and 2.6% in BP. The stronger loss in red light is what an eclipse of a red dwarf beside a brighter K star should look like.

**Inferred**
- **Gravity between three stars explains all the shifts.** This is the calculation the parent lists as still needed. The model uses Gaia's outer orbit and masses as starting knowledge and solves for the inner orbit. It matches all eight times and the eclipse durations with chi2 = 5.0 for 16 data points. That includes the 6-hour change between primary and secondary eclipse and the 67-74 minute early arrivals in sector 58.
- **The model passes a blind test.** Gaia photometry was not used in the fit. The model puts exactly one of the 94 visits inside an eclipse, with the predicted middle 18 ± 1 min before the visit. That is the visit with the dip. No other visit was predicted to be in eclipse, and none fades by more than 1.1% in RP.
- **The two orbits are nearly in one plane.** The tilt between them is under 14 deg (95%). Two solutions fit about equally well, near 0-2 deg and near 13 deg. A retrograde inner orbit is worse by 13 in chi2.
- **The inner orbit is a little more eccentric than estimated:** 0.196 ± 0.009, against about 0.16.
- **Eclipses involving the K star are unlikely.** The parent calls the system a prime candidate for them because the outer orbit is inclined by 90.9 deg. In the simulations the small stars pass about 5.4 solar radii from the K star on the sky (68%: 3.4-6.6), while an eclipse needs roughly 1.3 or less. Only 2% of the simulated systems come that close at any time in the 11 years followed.

| Predicted eclipse (BJD_TDB) | Type | Error |
|---|---|---|
| 2026-12-19 18:09 | primary | 2 min |
| 2026-12-28 07:15 | secondary | 6 min |
| 2027-01-07 03:01 | primary | 2 min |
| 2027-01-15 16:26 | secondary | 5 min |

The full list to December 2028 is in `forecast.csv`.

**Caveats**
- The fit has 15 parameters, of which eight are held near outside estimates: Gaia's outer orbit and masses, and an assumed mass ratio of 0.85 ± 0.15 for the pair. The low chi2 shows that the model is sufficient, not that every value is well measured.
- The split of mass within the pair (about 0.53 and 0.44) depends mostly on that assumed ratio.
- The Gaia eclipse came only eight orbits before the first TESS data. It confirms the source and the timing near 2019, but is not a strong test of the long-term shifts. Eclipses in 2026-2028 will be.
- Tides, stellar shape and relativity are not included. Their effect over this time span should be small next to that of the third star.

**Best next test.** A primary eclipse dims the star by about 5.5% in TESS light and lasts 3.2 hours, which is within reach of small telescopes at magnitude 11.5. Timing one to a few minutes would test the forecast. The secondary eclipses carry the most information about how the orbit turns.

**Credit.** Analysis carried out with Claude (Anthropic) as the analysis agent. Data: NASA TESS, TESS-SPOC, MIT QLP, MAST, ESA Gaia DPAC. Original discovery: Jacob West-Roberts (@jwestrob).
