---
parent: tyc-9155-1507-1
id: gaia-epoch-astrometry-and-timing-limit
title: "Gaia positions confirm the third star and show the giant's 37.7-day wobble, which suggests the partner shines"
kind: follow-up
author: "Cătălin (@carpati360)"
date: 2026-12-15
summary: "Raw Gaia DR4 positions, without velocities, give a 1402 ± 16 d outer orbit and recover the 37.7 d orbit blindly. The wobble is 0.76 of the size expected for a dark partner. TESS eclipse times scatter by 33 min, too much for the timing test."
reproduce:
  command: python3 findings/followups/tyc-9155-1507-1/code/gaia-epoch-astrometry-and-timing-limit/audit.py
  files:
    - path: findings/followups/tyc-9155-1507-1/code/gaia-epoch-astrometry-and-timing-limit/audit.py
      label: Fits Gaia DR4 epoch positions and velocities, searches for the short orbit, times the TESS eclipses
    - path: findings/followups/tyc-9155-1507-1/code/gaia-epoch-astrometry-and-timing-limit/results.json
      label: Fitted values with 68% ranges
    - path: findings/followups/tyc-9155-1507-1/code/gaia-epoch-astrometry-and-timing-limit/eclipse_times.csv
      label: 26 eclipse times from TESS QLP
  data_inputs: "Gaia DR4 EPOCH_ASTROMETRY and EPOCH_PARAMETERS_RVS_SINGLE (ESA DataLink); TESS QLP light curves of TIC 31963492 (MAST)"
images:
  figure: findings/followups/tyc-9155-1507-1/assets/gaia-epoch-astrometry-and-timing-limit/figure.webp
  figure_caption: "Left: search for a short orbit in Gaia positions after removing the outer orbit. Middle: east-west shift folded on the eclipse period. Right: TESS eclipse times against the expected light-travel curve."
coords:
  ra_deg: 55.104237
  dec_deg: -70.910172
evidence:
  - label: Third star from positions alone
    value: "P = 1402 ± 16 d, inclination 102 ± 1 deg; chi2 4648 to 192 over 72 transits"
  - label: Giant's inner wobble
    value: "Best blind period from 8 to 400 d is 37.79 d; chi2 192 to 60 (56 dof) at the eclipse period"
  - label: Wobble size
    value: "0.158 mas (0.140-0.173), or 0.76 (0.67-0.85) of the dark-partner value"
  - label: Orbit alignment
    value: "Inner and outer orbits tilted by about 11 deg (6-19)"
  - label: Eclipse timing
    value: "26 eclipses, 33 min scatter, against an expected 6.5 min signal: not testable with TESS"
---

## Findings

**Measured**
- **The third star is confirmed by independent data.** The parent's two lines of evidence, the `nss_multiple_orbits` solution and the sinusoid added to the velocities, both rest on the same Gaia velocities. Here the outer orbit was fitted to raw Gaia positions only. The result is P = 1402 ± 16 d, e = 0.11 ± 0.03 and inclination 102 ± 1 deg. Gaia DR4 also lists an astrometric orbit (`nss_two_body_orbit`, 1400 ± 32 d), which the parent does not mention.
- **The sizes agree.** The outer orbit is 0.82 au from positions and 0.80 au from velocities.
- **Gaia positions also show the 37.7 d orbit.** With the outer orbit removed, a blind search from 8 to 400 d has its strongest peak at 37.79 d. At the eclipse period itself, chi2 falls from 192 to 60 for 56 degrees of freedom.
- **The eclipses cannot test the light-travel effect.** The velocities predict a swing of ± 6.5 min. The 26 measurable eclipses scatter by 33 min, though their formal errors are near 4 min. The giant's irregular brightness changes distort the eclipse shapes. The fitted scale is 0.3 ± 1.8, which fits both the prediction and no signal at all.

**Inferred**
- **The partner probably gives a fair share of the light.** If it were dark, Gaia would see the giant's full motion, about 0.21 mas. The measured 0.158 mas is 0.76 of that. Light from the partner, on the far side of the orbit, pulls the centre of light back.
- **How much light.** About 22% (14-30%) in Gaia G for the parent's stripped-giant masses (0.2 + 1.8 solar masses), or 17% (11-23%) for a normal giant (1.2 + 2.8). Both fit the parent's limit of at least 13% in the TESS band.
- **This weighs against a dark compact partner.** In 300 resamplings, 0.7% gave a wobble as large as a dark partner would. That is supportive, not conclusive.
- **The two orbits are nearly aligned,** to about 11 deg (6-19).
- **The third star** has about 0.6 solar masses if the inner pair has 2.0, or about 0.95 if it has 4.0, assuming it adds little light.

**Caveats**
- The scan pattern creates other strong peaks in the blind search, for example near 63 d. Out of 3,000 random periods between 25 and 60 d, the largest chi2 drop was 125, against 119 at the eclipse period. The match with a period known from the eclipses is what makes the detection convincing.
- The wobble is slightly larger in the first half of the Gaia data (0.19 mas) than in the second (0.14 mas). The difference is close to the noise, but it shows that the light share is not yet precise.
- The partner's light share depends on the assumed masses and on the velocity amplitude (70.4 km/s here, 71.0 in Gaia DR4).
- This does not test whether the giant has been stripped. That still needs spectroscopy.

**For anyone repeating the timing test.** More TESS sectors alone are unlikely to help, because the limit is the star itself. A model that fits the eclipses and the giant's variability together might do better.

**Credit.** Analysis carried out with Claude (Anthropic) as the analysis agent. Data: ESA Gaia DPAC, NASA TESS, MIT QLP, MAST. Parent finding: Tim Lehmann (@TiLe08). First flagged as a likely eclipsing triple by Devine (2026).
