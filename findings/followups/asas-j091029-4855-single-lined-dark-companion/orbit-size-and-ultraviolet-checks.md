---
parent: asas-j091029-4855-single-lined-dark-companion
id: orbit-size-and-ultraviolet-checks
title: "ASAS J091029-4855.5: the orbit holds, the star is small rather than metal-poor, and any white dwarf is cooler than about 20,000 K"
kind: follow-up
author: "Cătălin (@carpati360)"
date: 2026-12-18
summary: "Orbit confirmed from Gaia velocities alone (K1 = 215 ± 6 km/s). The faintness is not metal poverty: the co-moving M dwarf sits on the normal main sequence. Visible star 0.14-0.27 Suns, companion 0.54-0.79. SkyMapper u shows no hot white dwarf."
reproduce:
  command: python3 findings/followups/asas-j091029-4855-single-lined-dark-companion/code/orbit-size-and-ultraviolet-checks/audit.py data
  files:
    - path: findings/followups/asas-j091029-4855-single-lined-dark-companion/code/orbit-size-and-ultraviolet-checks/audit.py
      label: Runs every step from public Gaia data (about 10 minutes, mostly downloads; needs numpy, scipy, pandas, astropy, requests)
    - path: findings/followups/asas-j091029-4855-single-lined-dark-companion/code/orbit-size-and-ultraviolet-checks/results.json
      label: Numbers from audit.py
    - path: findings/followups/asas-j091029-4855-single-lined-dark-companion/code/orbit-size-and-ultraviolet-checks/check.py
      label: Second, separate check with simpler methods (seconds; run after audit.py with the same data folder)
    - path: findings/followups/asas-j091029-4855-single-lined-dark-companion/code/orbit-size-and-ultraviolet-checks/check_results.json
      label: Numbers from check.py
    - path: findings/followups/asas-j091029-4855-single-lined-dark-companion/code/orbit-size-and-ultraviolet-checks/figure.py
      label: Draws the figure from the outputs of audit.py
  data_inputs: "Gaia DR4 EPOCH_PARAMETERS_RVS_SINGLE and EPOCH_SPECTRUM_RVS (target, 9 template stars, 5 control stars) and gaia_source; SkyMapper DR2 through the Gaia archive (external.skymapperdr2_master)"
images:
  figure: findings/followups/asas-j091029-4855-single-lined-dark-companion/assets/orbit-size-and-ultraviolet-checks/figure.webp
  figure_caption: "a: the 42 valid Gaia DR4 velocities folded on the period found from the velocities alone, with the circular orbit (error bars include the 23 km/s extra scatter). b: Gaia colour-magnitude diagram of nearby field stars; the target sits 1.3 mag below stars of its colour, while its co-moving M dwarf (88 arcsec away) sits on them, so the system is not metal-poor. c: masses for a star filling 90-100% of its Roche lobe with the radius from its brightness and colour, inclination 65-90 degrees; dashed, the parent's ranges."
coords:
  ra_deg: 137.61935
  dec_deg: -48.92356
evidence:
  - label: Orbit from velocities alone
    value: "P = 0.3383381 d, K1 = 214.9 ± 5.6 km/s, gamma = -25.2 ± 3.8 km/s, f(M) = 0.348; separate check 216.0 (208.5-222.9) and 0.353"
  - label: Below the main sequence
    value: "Target 1.30 mag (separate check 1.33); co-moving M dwarf +0.04 (separate check +0.02, field scatter 0.14)"
  - label: Visible star
    value: "Radius 0.47-0.57 solar radii; mass 0.14-0.27 Suns (95%); separate check 0.12-0.29"
  - label: Companion mass
    value: "0.54-0.79 Suns (95%)"
  - label: SkyMapper u-g against field stars
    value: "+0.03 (separate check 0.00); field scatter 0.11"
  - label: White dwarf temperature, 2 sigma upper limit
    value: "18,500 K for 0.6 Suns, 21,900 K for 0.8, 27,700 K for 1.0 (blackbody)"
---

## Findings

The parent's orbit and its main conclusion hold up: one star is seen, and its partner is heavier and dark. These checks close one alternative explanation of the star's faintness, narrow the visible star's mass, and set a first ultraviolet limit on the companion.

**Measured**
- **The orbit is right.** Gaia's velocities alone pick the same period, 0.3383381 d; the next-best period fits far worse (775 in chi-squared). K1 = 214.9 ± 5.6 km/s and f(M) = 0.348 Suns, as in the parent.
- **Gaia's velocity errors are too small for this star.** The points scatter by an extra 23 km/s around the orbit, about five times the quoted errors (median 4.8 km/s). The parent's ± 7 km/s on K1 already allows for this.
- **The star is not metal-poor.** Gaia's own fit gives [M/H] = -1.66, which alone could make a star of this colour about a magnitude too faint. But that fit also gives a negative extinction (-0.06 mag), which cannot be right. The M dwarf that moves with the star (same parallax, proper motion and velocity) sits on the field main sequence, 0.04 mag from stars of its colour, and Gaia gives it [M/H] = +0.07. Stars born together share their metals. The target's SkyMapper v-g, which is sensitive to metals, is within the scatter of field stars of its colour (-0.09; separate check -0.13; scatter 0.11-0.13). Its space velocity, 71 km/s, is ordinary for the disc.
- **No ultraviolet excess.** SkyMapper u-g is 0.03 mag from field stars of the same colour (scatter 0.11). GALEX never observed this part of the Galactic plane.

**Inferred**
- **The faintness is real, so the star is small:** 0.47-0.57 solar radii from its brightness, distance and colour (5,000-5,350 K). A normal K dwarf of this colour is much bigger.
- **The visible star weighs about 0.2 Suns.** A star that fills 90-100% of its Roche lobe (the parent's light-curve range) at this period has a fixed mean density, so its size gives its mass: 0.14-0.27 Suns (95%; a simple period-density formula gives 0.12-0.29). With the mass function, the companion has 0.54-0.79 Suns. Both lie inside the parent's ranges, which were 0.11-0.53 and 0.56-1.07.
- **A normal star of 0.54-0.79 Suns would be about as bright as the visible star** and would show in its colours and spectra, which the parent excluded. A white dwarf fits.
- **Any white dwarf is not hot.** If it supplied more than about 25% of the u-band light it would show. That limits it to below 18,500 K (0.6 Suns), 21,900 K (0.8) or 27,700 K (1.0), at 2 sigma.
- **The system resembles evolved cataclysmic variables,** whose mass-losing stars are stripped down to about 0.15 Suns and lie below the main sequence (El-Badry et al. 2021, MNRAS 508, 4106, arXiv:2108.04255). Their survey took periods under 6 hours and ZTF's northern sky, so this 8.1-hour star at declination -49 degrees was outside it.

**Caveats**
- **Rotation could not be measured from Gaia's spectra.** A synchronised star of this size should show v sin i = 67-83 km/s. Fits dominated by the calcium lines give 118-142 km/s, but slow stars measured the same way give 11-23 and five stars that Gaia lists as fast rotators give 59-113 with the calcium lines and 20-50 without them, so the calcium lines are not a reliable guide. Without them the target gives 40-87 km/s, depending on the template. We quote no value. Gaia's own broadening for this star (115 ± 52 km/s in DR3) should not be used either.
- **Line widths do not change around the orbit** (116 km/s near conjunction, 128 near quadrature, same method). In simulated spectra a second star with 30% of the light and 100 km/s would more than double the width at quadrature (131 and 290). This only tests close blends; the parent's search for a separate set of lines covers wider ones.
- The mass estimate depends on the parent's Roche filling (0.90-1.00) from a home-made light-curve model. If the star filled only 70% of its lobe, it would weigh about three times more.
- The ultraviolet limit uses a blackbody for the white dwarf and three SkyMapper visits of a star that varies by about 0.3 mag; a real white-dwarf spectrum would change it somewhat.
- SIMBAD and VizieR could not be reached for this check.

**Best next test.** A few optical spectra over the 8-hour orbit. They should confirm a single set of lines and give v sin i near 67-83 km/s. El-Badry et al. found that the cooler stars of this kind were still passing gas to their companions, so look for hydrogen emission too. An ultraviolet measurement from space (Swift or HST) would reach much cooler white dwarfs than SkyMapper can.

**Credit.** The discovery, the orbit, the single-lined spectra, the light-curve models and the white-dwarf interpretation come from the parent by GoodBadBitcoin (@GoodBadBitcoin). Analysis here carried out with Claude (Anthropic) as the analysis agent. Data: ESA Gaia DPAC; SkyMapper (ANU).
