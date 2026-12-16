---
parent: gaia-dr4-five-ellipsoidal-dark-companions
id: hd-300315-disc-and-stripped-giant
title: "HD 300315: gas glows around the unseen companion, and the giant weighs about 0.6 Suns, not 3.5"
kind: follow-up
author: "Cătălin (@carpati360)"
date: 2026-12-16
summary: "Gaia spectra show strong, broad Ca II emission around HD 300315's companion, probably a gas disc. The giant is stripped (0.3-1.0 Suns, not 3.5). The companion still has roughly 3-7.5 Suns: a partly hidden star or a black hole. Not settled."
reproduce:
  command: python3 findings/followups/gaia-dr4-five-ellipsoidal-dark-companions/code/hd-300315-disc-and-stripped-giant/audit.py data
  files:
    - path: findings/followups/gaia-dr4-five-ellipsoidal-dark-companions/code/hd-300315-disc-and-stripped-giant/audit.py
      label: Runs every step from public data (about 4 minutes after the downloads; needs numpy, scipy, astropy, gcc)
    - path: findings/followups/gaia-dr4-five-ellipsoidal-dark-companions/code/hd-300315-disc-and-stripped-giant/sb2.py
      label: Fits the Gaia epoch spectra with a giant and a second component
    - path: findings/followups/gaia-dr4-five-ellipsoidal-dark-companions/code/hd-300315-disc-and-stripped-giant/roche.c
      label: Brightness model of a tidally stretched star
    - path: findings/followups/gaia-dr4-five-ellipsoidal-dark-companions/code/hd-300315-disc-and-stripped-giant/results.json
      label: Numbers from audit.py
    - path: findings/followups/gaia-dr4-five-ellipsoidal-dark-companions/code/hd-300315-disc-and-stripped-giant/check.py
      label: Second, separate check with simpler methods and no shared code (under a minute; run after audit.py)
    - path: findings/followups/gaia-dr4-five-ellipsoidal-dark-companions/code/hd-300315-disc-and-stripped-giant/check_results.json
      label: Numbers from check.py
    - path: findings/followups/gaia-dr4-five-ellipsoidal-dark-companions/code/hd-300315-disc-and-stripped-giant/disc_profile.csv
      label: Emission profile of the three Ca II lines in the companion's frame
  data_inputs: "Gaia DR4 EPOCH_SPECTRUM_RVS and EPOCH_PARAMETERS_RVS_SINGLE (target and eight control binaries), EPOCH_ASTROMETRY and EPOCH_PHOTOMETRY (target). MAST: QLP light curves of TIC 444084089, sectors 9, 36, 63, 90"
images:
  figure: findings/followups/gaia-dr4-five-ellipsoidal-dark-companions/assets/hd-300315-disc-and-stripped-giant/figure.webp
  figure_caption: "a: Ca II emission left after the giant's light is separated out, for the three lines. b: gain in fit from adding a wobble at each period to Gaia's positions, without using the velocities. c: masses allowed by all the data together, with the published nominal values."
coords:
  ra_deg: 147.277799
  dec_deg: -55.813986
evidence:
  - label: Scope
    value: "Only HD 300315 (Gaia DR4 5307730209442216192), object 4 of the parent's five"
  - label: Gas around the companion
    value: "Broad emission in all three Ca II lines, over 40 formal sigma; eight control binaries give -4 to +1 sigma"
  - label: Speeds from the spectra
    value: "Giant 77.5 ± 1 km/s (77.1 in a separate check; Gaia's velocities give 82.5), gas 8.5 ± 3 km/s; f(M) = 1.50 solar masses, not 1.8"
  - label: Wobble in Gaia positions
    value: "Strongest at 31.12 d without using the velocities (orbit: 31.10 d); its timing agrees with the velocities to 0.3 d (95%: -2.1 to +2.9 d)"
  - label: Giant mass
    value: "0.62 solar masses (95%: 0.32-1.03); separate check 0.54 (0.29-0.93); published nominal value 3.52"
  - label: Companion mass
    value: "5.2 solar masses (95%: 3.6-7.4); separate check 4.4 (3.1-6.4); 1.9-7.9 if the wobble is left out"
---

## Findings

This follow-up covers only **HD 300315**, number 4 in the parent's list. The other four systems were not checked.

**Measured**
- **The 31.1-day orbit is right.** Gaia's velocities give 31.099 d. Gaia's positions, without the velocities, are fitted best at 31.12 d. A 46.2-day period fits them almost as well (gain in chi-squared 56 against 61), so the positions alone do not settle the period. But at 31.1 days their timing matches the velocities to 0.3 d (95%: -2.1 to +2.9 d).
- **The giant moves more slowly than Gaia's velocities say.** Fitting the 27 spectra directly gives 77.5 ± 1 km/s, against 82.5 km/s from Gaia's published velocities. The result is the same with the Ca II lines left out, and the method recovers the right speed from fake data to within 1 km/s. A separate program without the Ca II lines gives 77.1. Of four short wavelength ranges taken alone, three give 77 and one (851.3-853 nm) gives 82. This lowers f(M) from 1.81 to 1.50 solar masses.
- **There is glowing gas around the companion.** The parent reports a 2.3% hint of Ca II emission. Fitting the giant and a second component together shows broad emission in all three Ca II lines, at over 40 formal sigma. The same search on eight other Gaia binaries gives between -4 and +1 sigma.
- **The gas shows without any separation.** Comparing spectra from the two extremes of the orbit, lined up on the giant, the line wings on the two sides differ by 9-16% of the starlight. They would match if only the giant had lines.
- **The gas hardly moves:** 8.5 ± 3 km/s. Leaving out the Ca II lines gives the same answer.
- **The emission reaches about ±250 km/s, with a flat top and a small central dip.** The dip is 1-2% of the starlight and shows in all three lines and in both halves of the data. In tests on fake data, a single-peaked glow came back single-peaked, and a star without gas gave nothing.
- **The tidal signal is steady:** 47 ppt in Gaia G, and 40-48 ppt in four TESS sectors.

**Inferred**
- **The gas is probably a rotating disc.** A width of hundreds of km/s, a central dip and almost no orbital motion fit a disc around the heavier body. The dip is shallow, so part of the light may come from other gas in the system.
- **The giant has been stripped.** All the data together give it 0.62 solar masses (95%: 0.32-1.03). The published nominal 3.52 does not fit. Leaving out any one of the spin, tidal signal, radius, wobble or gas speed keeps it below 1.7. The parent named a stripped giant as a possibility.
- **The companion is still heavy:** 5.2 solar masses (95%: 3.6-7.4). A separate calculation with textbook formulas gives 4.4 (95%: 3.1-6.4), so a fair overall range is about 3-7.5. The value depends mainly on the wobble: without it the range is 1.9-7.9.
- **This is probably an interacting binary.** In the fit the giant fills 82-99% of its Roche lobe, so it is the likely source of the gas.
- **What the companion is stays open.** Two readings fit:
  - **A hot star partly hidden by the disc.** V4142 Sgr is a known example: a 30.6-day orbit, a stripped giant of 1.1 solar masses and 19 solar radii, and a B star of 3.9 solar masses inside a disc (Rosales et al. 2023, arXiv:2302.10962).
  - **A black hole with a disc.** Nothing here rules it out.
- **Evidence on light from the companion is mixed.** The fit puts 4-30% of the light at the companion, disc included. But the tidal signal is 1.21 times stronger in blue than in red light, about what a single star gives, so there is no sign of a bright, exposed blue star.

| Left out of the fit | Giant (95%) | Companion (95%) |
|---|---|---|
| Nothing | 0.32-1.03 | 3.6-7.4 |
| Speed of the gas | 0.32-1.63 | 3.6-7.2 |
| Spin | 0.25-0.96 | 3.6-7.4 |
| Tidal signal | 0.31-1.39 | 3.3-10.6 |
| Radius | 0.24-1.25 | 3.2-8.0 |
| Wobble | 0.16-0.97 | 1.9-7.9 |

**Caveats**
- The two calculations share the same Gaia data and some assumptions (below), so their agreement does not rule out an error common to both.
- "Dark" may no longer fit, but that does not decide between a star and a black hole.
- Emission from a disc may not follow the companion exactly. The formal errors on the emission are too small to be taken at face value: the controls scatter by up to 4 sigma.
- The spin comes from Gaia's line width, which the emission may also affect, so it was given a wide error of 4 km/s.
- The masses assume a circular orbit, rotation locked to the orbit, and a simple brightness model. The radius range allows for Gaia's two conflicting temperatures (6,200 and about 7,000-7,800 K).
- V4142 Sgr also brightens and fades every 1,200 days. No long cycle stronger than about 4 ppt was found in HD 300315.
- X-ray catalogues could not be reached for this audit.

**Best next test.** One optical spectrum of this 10th-magnitude star, covering H-alpha and the helium lines. Helium absorption moving slowly, opposite to the giant, would show a hot star. An ultraviolet image and an X-ray check would also separate the two readings.

**Credit.** Analysis carried out with Claude (Anthropic) as the analysis agent. Data: ESA Gaia DPAC, NASA TESS, MIT QLP, MAST. Original candidate: Joshua Wolk (@woshuajolk).
