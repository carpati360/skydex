---
parent: gaia-dr4-5620089711849774080-ellipsoidal-massgap-bh-candidate
id: lighter-giant-and-unproven-darkness
title: "The giant is probably lighter than 1.45 Suns, and the companion is not yet shown to be dark"
kind: follow-up
author: "Cătălin (@carpati360)"
date: 2026-12-16
summary: "Orbit confirmed. The published 1.45-Sun giant gives only about half the observed tidal signal at best; a giant of 0.4-1.1 Suns fits. The 3.8-Sun companion mass rests on line widths Gaia flags invalid. A wider spectrum search hints at a second star but does not prove one."
reproduce:
  command: python3 findings/followups/gaia-dr4-5620089711849774080-ellipsoidal-massgap-bh-candidate/code/lighter-giant-and-unproven-darkness/audit.py data
  files:
    - path: findings/followups/gaia-dr4-5620089711849774080-ellipsoidal-massgap-bh-candidate/code/lighter-giant-and-unproven-darkness/audit.py
      label: Runs every step from public data (needs numpy, scipy, astropy, gcc)
    - path: findings/followups/gaia-dr4-5620089711849774080-ellipsoidal-massgap-bh-candidate/code/lighter-giant-and-unproven-darkness/sb2.py
      label: Search of the Gaia epoch spectra for a second set of lines
    - path: findings/followups/gaia-dr4-5620089711849774080-ellipsoidal-massgap-bh-candidate/code/lighter-giant-and-unproven-darkness/roche.c
      label: Brightness model of a tidally stretched star
    - path: findings/followups/gaia-dr4-5620089711849774080-ellipsoidal-massgap-bh-candidate/code/lighter-giant-and-unproven-darkness/results.json
      label: All numbers quoted here
    - path: findings/followups/gaia-dr4-5620089711849774080-ellipsoidal-massgap-bh-candidate/code/lighter-giant-and-unproven-darkness/second_star_map.csv
      label: Second-star signal against velocity for the target and seven control binaries
  data_inputs: "Gaia DR4 EPOCH_PARAMETERS_RVS_SINGLE, EPOCH_SPECTRUM_RVS, EPOCH_PHOTOMETRY and MEAN_SPECTRUM_RVS (target, 7 control binaries, 8 comparison giants). MAST: QLP light curves of TIC 456760147, sectors 34, 61, 88"
images:
  figure: findings/followups/gaia-dr4-5620089711849774080-ellipsoidal-massgap-bh-candidate/assets/lighter-giant-and-unproven-darkness/figure.webp
  figure_caption: "a: TESS brightness on the Gaia orbit, once-per-orbit spot term removed, with the published star (inclination 52.9 deg) and the fits from this audit. b: masses allowed for a dark companion, with the two published solutions. c: signal of a second set of lines in Gaia spectra against velocity, for the target and seven control binaries."
coords:
  ra_deg: 112.999020
  dec_deg: -21.097941
evidence:
  - label: Orbit
    value: "Confirmed from 44 Gaia velocities: K1 = 105.6 km/s, f(M) = 1.01 solar masses"
  - label: Tidal signal (TESS)
    value: "51 ppt observed (47.7, 58.1, 47.0 by sector); published star gives 26 ppt edge-on and 19 ppt at 52.9 deg"
  - label: Giant mass
    value: "0.42-1.08 solar masses (95%) using the spin; 0.46-1.47 without it; published 1.45"
  - label: Companion mass if dark
    value: "1.98-6.2 solar masses (95%); 66% chance above 3 with the spin, 35% without it"
  - label: Gaia line widths
    value: "0 of 44 visits flagged valid; middle 68% of values spans 4-65 km/s"
  - label: Second star
    value: "7.4 formal sigma at the system velocity, but one control binary reaches 6.2: a hint, not a detection"
---

## Findings

**Measured**
- **The orbit is right.** A separate fit to 44 Gaia velocities gives K1 = 105.6 km/s and f(M) = 1.01 solar masses.
- **The tidal signal is right.** It is 51 parts per thousand (ppt) in TESS and 55 ± 5 ppt in Gaia G. Spots add a once-per-orbit signal of 9-43 ppt that changes between sectors, and Gaia's points scatter by about 39 ppt around the mean curve.
- **The line widths are not usable one by one.** The parent's inclination of 52.9 deg, and so its 3.79 solar masses, comes from the median `vbroad` of single visits. Gaia marks `vbroad` as invalid for all 44 visits, and the values run from about 4 to 65 km/s. Stacking the spectra gives 26 ± 4 km/s, but the same method reads 4-11 km/s too high on three giants of known width.

**Inferred**
- **The published giant does not fit its own light curve.** With 1.45 solar masses and 6.08 solar radii, a Roche model gives 26 ppt edge-on and 19 ppt at 52.9 deg. Even at 7.0 solar radii, edge-on, it gives 41 ppt. The parent noted this mismatch and named a stripped giant as one way out. Here it is worked through.
- **A lighter giant fits.** Matching the tidal signal, radius and spin gives 0.42-1.08 solar masses (95%). Without the spin the range is 0.46-1.47, with a 5% chance of more than 1.38.
- **The companion stays heavy, but its mass is open.** If dark, it has 1.98-6.2 solar masses (95%). That allows a heavy neutron star as well as a black hole, so the mass gap is possible but not established.
- **The search for a second star missed the likely case.** A light giant means that the companion moves slowly, at about 9-44 km/s (95%). The parent tested mass ratios of 0.4-3.0, which is 35 km/s and faster.
- **The published 5.3% light limit is not reproduced.** Using only the eight visits nearest maximum velocity, as the parent did, the error here is 3.5-3.7% (1 sigma), so a 3-sigma limit could not be below about 10%.
- **There is a hint of a second star.** With all 44 spectra, a second set of lines at 15 ± 2% of the giant's light (formal error) appears at the system velocity. It is present in both halves of the data. **It is not a detection:** one of seven control binaries reaches 6.2 formal sigma at a nearby velocity, so the real errors are larger than the formal ones.
- **The giant's lines look washed out.** They are 0.55 times as deep as in sharp-lined giants of the same temperature, against 0.73-0.79 in the three broad-lined giants. Extra light could do this, and so could activity or an unusual composition.

**Why this matters.** V723 Mon ("the Unicorn") and 2M04123153+6738486 ("the Giraffe") were also proposed as mass-gap black holes beside giants. Both turned out to be stripped giants of about 0.4 solar masses with ordinary stars as companions (El-Badry et al. 2022, arXiv:2203.06348). In the Unicorn, fast rotation had blurred the companion's lines. This system could be similar.

**Caveats**
- None of this shows that the companion is a normal star. A compact object remains possible.
- The parent's colour test rules out normal main-sequence companions. A cooler, evolved companion like those in the Unicorn and Giraffe was not tested there or here.
- The model assumes a circular orbit, rotation locked to the orbit, black-body colours with simple limb darkening, and a radius of 6.1-7.0 solar radii. That range covers distances from about 1,240 to 1,340 pc, because Gaia's radius of 6.1 goes with the shorter distance.
- If the companion gives 35% of the giant's light, the 95% ranges become 0.26-0.68 and 1.75-4.1 solar masses.
- One control (4585290729974164992) has outlying velocities, so its orbit fit is poor.

**Best next test.** A few high-resolution spectra in blue light near maximum velocity, separated into two components. They would show or exclude a second star, and measure the giant's spin and surface chemistry.

**Credit.** Analysis carried out with Claude (Anthropic) as the analysis agent. Data: ESA Gaia DPAC, NASA TESS, MIT QLP, MAST. Original candidate: Marce Coll (@MarceColl).
