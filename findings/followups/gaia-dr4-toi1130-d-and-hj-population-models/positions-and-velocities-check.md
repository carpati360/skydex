---
parent: gaia-dr4-toi1130-d-and-hj-population-models
id: positions-and-velocities-check
title: "TOI-1130 d holds up in an independent refit; its mass is 3.1 to 3.4 Jupiters depending on the host mass"
kind: follow-up
author: "Cătălin (@carpati360)"
date: 2026-12-25
hunt: hot-jupiter-outer-giant-companions
summary: "A refit from raw Gaia DR4 positions recovers the outer companion, and published velocities agree. Its mass is 3.1 to 3.4 Jupiter masses (medians) for published host masses of 0.67 to 0.75 Suns. Positions alone leave the eccentricity poorly known."
evidence:
  - label: "Gaia positions alone"
    value: "57 transits: circular orbit at 952 d improves chi2 by 136.7; 0 of 2000 shuffles reach it (largest 81.6)"
  - label: "Rival explanation and split test"
    value: "Scan-angle harmonics chi2 157.8 vs orbit 41.9; orbit fitted on one field of view improves the other by 58 and 90"
  - label: "Velocities alone"
    value: "Outer slope 0.485 +/- 0.021 m/s/day; chi2 67 with it, 605 without"
  - label: "Positions + velocities (16-50-84%)"
    value: "P 929-952-983 d; e 0.00-0.05-0.15; i 95-101-108 deg; M 2.93-3.14-3.39 MJup"
  - label: "Positions alone (16-50-84%)"
    value: "e 0.20-0.45-0.65; predicted slope 0.14-0.21-0.33 m/s/day; only 4.5% of samples fit the velocities"
images:
  figure: findings/followups/gaia-dr4-toi1130-d-and-hj-population-models/assets/positions-and-velocities-check/figure.webp
  figure_caption: "Left: improvement in chi2 from adding a circular orbit to the Gaia DR4 positions, against trial period; the dashed line is the largest peak in 2000 shuffled copies. Right: HARPS and PFS velocities after removing instrument offsets and the two known planets, with the fitted straight-line trend."
reproduce:
  command: python3 findings/followups/gaia-dr4-toi1130-d-and-hj-population-models/code/positions-and-velocities-check/audit.py
  files:
    - path: findings/followups/gaia-dr4-toi1130-d-and-hj-population-models/code/positions-and-velocities-check/audit.py
      label: Full analysis (downloads the Gaia epoch astrometry; needs numpy, astropy, matplotlib)
    - path: findings/followups/gaia-dr4-toi1130-d-and-hj-population-models/code/positions-and-velocities-check/results.json
      label: Numerical output
  data_inputs: "ESA Gaia DR4 EPOCH_ASTROMETRY for 6715688452614516736; HARPS+PFS velocities of Korth et al. (2023) as bundled with the parent finding; host masses from Huang et al. (2020) and Borsato et al. (2024)"
---

## What this adds

The parent finding (@SinatrasC, with Paradigma Discovery Well) reports an outer companion to TOI-1130 with P = 967 d, e = 0.18, i = 100 deg and 3.52 MJup. All credit for the discovery is theirs. This is a check of it.

**It holds up.** Fitting our own download of the Gaia DR4 epoch positions, the orbit is there without any velocities, and the velocities independently require an outer body. Period and tilt agree with the parent.

**The mass depends on the adopted host mass.** Published values differ. Joint result, 16-50-84%:

| Host mass (Msun) | Source | Companion (MJup) |
| --- | --- | --- |
| 0.671 +/- 0.018 | Huang et al. 2020, Sect. 3.1 (M_K-mass relation) | 3.14 (2.93-3.39) |
| 0.684 +/- 0.017 | Huang et al. 2020, global fit | 3.18 (2.97-3.43) |
| 0.745 +/- 0.008 | Borsato et al. 2024 (A&A 689, A52), photo-dynamical | 3.36 (3.15-3.62) |

The parent uses 0.745 and reports 3.52 MJup; at the same host mass we get 3.36 (3.15-3.62), consistent within the uncertainties. The other quoted values of this follow-up use 0.671.

**The velocities are needed for the orbit's shape.** Positions alone prefer e near 0.45 and predict the velocity slope only loosely. Adding velocities moves the orbit towards circular.

**One entry to recheck.** In the parent's `summary.json`, `toi1130_astrom_only` evaluated on the parent's own transit table, with the conventions of its `reproduce.py`, gives chi2 244.8, worse than no orbit (149.3). The joint solution in the same file gives 40.0 as expected. We have not found the cause. The parent's test of positions-only predictions against the velocities uses that entry.

## Method

One weighted mean position per field-of-view transit (500 CCD measurements), with 0.016 mas extra noise. Circular orbits of 150-4500 d for the period search, then a grid in period, eccentricity and phase with the other terms solved linearly, sampled with flat priors. For the velocities, the two transiting planets are two harmonics each at fixed periods (4.0744 and 8.3503 d). The joint result reweights the position samples by their velocity misfit.

## Separate checks

Two further AI analyses were run from a blind prompt that did not include the parent's or our results. Their code is not included here.

| Joint fit | Run A | Run B |
| --- | --- | --- |
| Period (d) | 965 | 960 |
| Eccentricity | 0.09 | 0.09 |
| Inclination (deg) | 96 | 95 |
| Mass (MJup) at its host mass | 3.23 at 0.671 | 3.26 at 0.684 |
| Velocity slope (m/s/day) | 0.49 | 0.49 |

Both also found the orbit from the Gaia positions alone, and neither could explain it with scan-angle terms.

## Caveats

- Same Gaia and velocity data as the parent: independent analyses, not independent observations.
- The parent's headline values were known to us before fitting (the two further runs were not given them).
- The velocities span 68 days, so they fix a slope, not the period.
- The joint fit is approximate (about 450 effective samples; inner planets not modelled dynamically).
- The companion is assumed dark. No neighbouring control stars were compared.

AI-assisted analysis; not human peer-reviewed.
