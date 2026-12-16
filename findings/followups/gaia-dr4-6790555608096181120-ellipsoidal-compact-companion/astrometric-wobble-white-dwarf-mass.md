---
parent: gaia-dr4-6790555608096181120-ellipsoidal-compact-companion
id: astrometric-wobble-white-dwarf-mass
title: "Gaia's raw positions show the star wobbling, and favour a white-dwarf mass over 1.5 Suns"
kind: follow-up
author: "Cătălin (@carpati360)"
date: 2026-12-16
summary: "Orbit and dark companion confirmed. The 2.76-day wobble is detected directly in Gaia DR4 epoch positions. It favours a more edge-on orbit than the published 50 degrees, so a lighter companion: 1.16 Suns (95%: 0.99-1.43) with all evidence."
reproduce:
  command: python3 findings/followups/gaia-dr4-6790555608096181120-ellipsoidal-compact-companion/code/astrometric-wobble-white-dwarf-mass/audit.py data
  files:
    - path: findings/followups/gaia-dr4-6790555608096181120-ellipsoidal-compact-companion/code/astrometric-wobble-white-dwarf-mass/audit.py
      label: Runs every step from public data (about half a minute after the downloads; needs numpy, scipy, astropy, gcc)
    - path: findings/followups/gaia-dr4-6790555608096181120-ellipsoidal-compact-companion/code/astrometric-wobble-white-dwarf-mass/sb2.py
      label: Search of the Gaia epoch spectra for a second set of lines
    - path: findings/followups/gaia-dr4-6790555608096181120-ellipsoidal-compact-companion/code/astrometric-wobble-white-dwarf-mass/roche.c
      label: Brightness model of a tidally stretched star
    - path: findings/followups/gaia-dr4-6790555608096181120-ellipsoidal-compact-companion/code/astrometric-wobble-white-dwarf-mass/results.json
      label: All numbers quoted here
  data_inputs: "Gaia DR4 EPOCH_ASTROMETRY, EPOCH_PARAMETERS_RVS_SINGLE, EPOCH_SPECTRUM_RVS, and MEAN_SPECTRUM_RVS of two comparison stars. MAST: light curves of TIC 326395240 (TESS-SPOC sectors 1, 28, 68; QLP sectors 92, 95)"
images:
  figure: findings/followups/gaia-dr4-6790555608096181120-ellipsoidal-compact-companion/assets/astrometric-wobble-white-dwarf-mass/figure.webp
  figure_caption: "a: gain in fit from adding a wobble at each period; the many other peaks come from the gaps between Gaia's visits and vanish once the 2.76 d orbit is removed. b: how well each orbit tilt fits the positions. c: companion mass from light and spin, from positions, and from everything together."
coords:
  ra_deg: 319.900929
  dec_deg: -27.050745
evidence:
  - label: Orbit
    value: "Confirmed from 34 Gaia velocities: K1 = 87.29 ± 0.37 km/s, f(M) = 0.190 solar masses"
  - label: Wobble in Gaia positions
    value: "Detected at the orbital period: chi2 gain 26 for 2 free values, against at most 8.5 at any period once it is removed (4 free values)"
  - label: Wobble size
    value: "0.95 (0.73-1.15) times the size expected if the companion gives no light"
  - label: Orbit tilt from positions
    value: "78 deg (95%: 59-89); the published 49.9 deg fits worse by 7.8 in chi2"
  - label: Companion mass
    value: "Positions only 1.04 (0.95-1.26); light and spin only 1.40 (1.05-1.86); together 1.16 (0.99-1.43) solar masses, 95% ranges"
  - label: Light from the companion
    value: "None found: -0.4 ± 0.3% (cool-star lines), -0.4 ± 0.9% (the same lines blurred by 120 km/s)"
---

## Findings

**Measured**
- **The orbit is right.** A separate fit to 34 Gaia velocities gives K1 = 87.29 ± 0.37 km/s and f(M) = 0.190 solar masses.
- **The tidal and beaming signals are right.** Five TESS sectors give tidal signals of 2.0-2.4 parts per thousand, 2.2 on average, and beaming signals of 0.5-0.9.
- **The companion looks dark here too.** A search of all 34 spectra at speeds of 45-110 km/s finds no second set of lines: -0.4 ± 0.3% of the star's light for cool-star lines, and -0.4 ± 0.9% if they are blurred by 120 km/s. Gaia's line width of 22.8 ± 0.5 km/s is flagged valid.
- **The star's wobble shows up directly in Gaia's raw positions.** The velocities fix its period, its phase and its least size (0.086 milliarcseconds). With only the tilt and the direction on the sky left free, the fit to 49 visits improves by 26 in chi2. Once this wobble is taken out, no period from 1.2 to 20 days gains more than 8.5, even with four free values. Its size is 0.95 (0.73-1.15) times that expected for a dark companion.

**Inferred**
- **The orbit is probably more edge-on than published.** The positions give a tilt of 78 deg (95%: 59-89). The parent's 49.9 deg fits worse by 7.8 in chi2. In 3,000 simulated orbits with a true tilt of 50 deg, 0.4% ended up that far from 49.9 deg, and the method recovered tilts of 50, 60 and 78 deg without bias.
- **That makes the companion lighter.** Positions alone give 1.04 solar masses (95%: 0.95-1.26).
- **Why light and spin gave 50 deg.** The tidal signal depends steeply on the star's radius, so a few per cent in radius moves the tilt by many degrees. With a radius of 1.60 ± 0.07 solar radii, an 8% allowance for the model and 2 km/s for the spin, light and spin give 1.40 solar masses (95%: 1.05-1.86). The parent's agreement to 0.9 deg does not include these errors.
- **Everything together gives 1.16 solar masses** (95%: 0.99-1.43), with a 4% chance of more than 1.4. A heavy white dwarf fits best. A neutron star is not excluded.

| Evidence | Companion mass (solar masses) | 95% range | Chance above 1.4 |
|---|---|---|---|
| Light and spin | 1.40 | 1.05-1.86 | 49% |
| Positions | 1.04 | 0.95-1.26 | 0.3% |
| All together | 1.16 | 0.99-1.43 | 4% |

**Caveats**
- The wobble is about the size of one Gaia measurement's error. The case against 49.9 deg ranges from 4.9 to 13.1 in chi2, depending on the assumed noise and extra terms. Leaving out any one visit keeps the best tilt between 72 and 82 deg.
- The positions alone could not pick out the period: a peak at 6.35 days is slightly higher (28.3 against 26.6). The period comes from the velocities.
- Positions pull towards edge-on, while light and spin pull towards 50-55 deg. The two agree only within their broad errors, so an unknown error in either could move the answer.
- The allowances for the model, spin and radius are judgement calls. Smaller ones would pull the mass up.
- A close pair of small stars instead of one companion is not ruled out. With a lower total mass, such a pair would be fainter than the one the parent tested.

**Best next test.** A high-resolution spectrum to measure the star's spin and radius better, and an ultraviolet observation: a warm white dwarf would stand out there. No entry was found at this position in the GALEX catalogue at MAST, but whether GALEX observed this field was not checked. Later Gaia data should also sharpen the tilt.

**Credit.** Analysis carried out with Claude (Anthropic) as the analysis agent. Data: ESA Gaia DPAC, NASA TESS, TESS-SPOC, MIT QLP, MAST. Original candidate: Marce Coll (@MarceColl).
