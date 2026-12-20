---
parent: tyc-6174-522-1-dark-partner
id: companion-light-and-primary-mass
title: "TYC 6174-522-1: the 1% light limit is a one-sigma value, but the star's own luminosity makes a normal-star partner unlikely"
kind: follow-up
author: "Cătălin (@carpati360)"
date: 2026-12-20
summary: "DR4 counts t_periastron from J2017.5. The <1% light limit is a 1-sigma value. At the parallax luminosity the subgiant weighs 1.44-1.58 Msun, and a normal K-dwarf partner is then disfavoured at 3.7 sigma (2.1 to >4.4); at Gaia's 1.33 Msun only 1.5 sigma."
reproduce:
  command: python3 findings/followups/tyc-6174-522-1-dark-partner/code/companion-light-and-primary-mass/audit.py data
  files:
    - path: findings/followups/tyc-6174-522-1-dark-partner/code/companion-light-and-primary-mass/audit.py
      label: Runs every step from public Gaia data (about 3 minutes; needs numpy, scipy, pandas, astropy, cosmic-popsynth)
    - path: findings/followups/tyc-6174-522-1-dark-partner/code/companion-light-and-primary-mass/results.json
      label: Numbers from audit.py
    - path: findings/followups/tyc-6174-522-1-dark-partner/code/companion-light-and-primary-mass/check.py
      label: Second, simpler check by plain error propagation (seconds; run after audit.py with the same data folder)
    - path: findings/followups/tyc-6174-522-1-dark-partner/code/companion-light-and-primary-mass/check_results.json
      label: Numbers from check.py
    - path: findings/followups/tyc-6174-522-1-dark-partner/code/companion-light-and-primary-mass/figure.py
      label: Draws the figure from results.json
  data_inputs: "Gaia DR4 gaia_source, nss_two_body_orbit (with its correlation vector), nss_masses, ap_xp, ap_rvs and EPOCH_PARAMETERS_RVS_SINGLE for Gaia DR4 6257647851398552960; 2MASS and AllWISE photometry through the Gaia DR3 cross-matches; Mamajek dwarf table (version 2022.04.16, K3V-M1V rows)"
images:
  figure: findings/followups/tyc-6174-522-1-dark-partner/assets/companion-light-and-primary-mass/figure.webp
  figure_caption: "a: the 52 Gaia DR4 epoch velocities with the catalogue orbit, periastron counted from J2017.5 (blue, fits) or from J2016.0 (grey dashed, misses). b: the companion's share of the G-band light, measured from the size of the photocentre orbit against the size of the subgiant's own orbit (blue), and what a main-sequence companion of the implied mass would give (orange), for four primary masses; bars are 16-84 percentiles from 200,000 draws of the catalogue covariance; right, how strongly a normal star is disfavoured. c: that significance against the primary mass; blue band, the mass from SSE tracks at the luminosity measured here; dotted lines, Gaia's nss_masses, FLAME-RVS and FLAME-XP masses; open triangles are lower limits (no draw of 200,000 reached a normal star)."
coords:
  ra_deg: 228.152047
  dec_deg: -17.799484
evidence:
  - label: Reference epoch of DR4 t_periastron
    value: "52 Gaia epoch velocities: chi2 = 27.4 with J2017.5, 1687 with J2016.0; free fit gives periastron at J2017.5 - 256 ± 18 d (catalogue - 249.0 ± 6.0 d)"
  - label: Orbit from the velocities alone
    value: "P = 643.2 ± 3.5 d, e = 0.180 ± 0.030, K1 = 7.20 ± 0.34 km/s (catalogue 647.2, 0.185, 7.24)"
  - label: Companion's share of G light (photocentre vs primary orbit)
    value: "-0.7% (16-84%: -2.3 to +0.9%; 97.7%: 2.6%; 99.87%: 4.2%); Gaia nss_masses fluxratio -0.78% (-2.5 to +1.0%)"
  - label: Primary luminosity and mass
    value: "L = 7.8-8.7 Lsun from the spectral energy distribution and parallax; 1.44-1.58 Msun from SSE tracks at Teff 5090-5290 K, [M/H] -0.25 to -0.05 (Gaia: nss_masses 1.33, FLAME-RVS 1.53, FLAME-XP 1.74)"
  - label: Normal K-dwarf companion, how strongly disfavoured
    value: "3.7 sigma for the SSE mass (2.1 to more than 4.4 with ±0.03 Msun on the dwarf masses and ±0.1 mag on the primary); 1.5 sigma (1.1-2.3) at Gaia's 1.33 Msun; 1.3-1.6 sigma if the link between companion mass and light share is ignored"
---

## Findings

Original finding by Derek Gathright (@derek), who first flagged this star and its faint, heavy partner. This follow-up settles the two questions the finding left open and tests its main argument in a stricter way.

**What holds up**
- **DR4 counts t_periastron from J2017.5.** The finding needed this to match the RAVE and GALAH velocities, but DR4 does not document it. Gaia's own 52 epoch velocities settle it: the catalogue orbit fits them with chi2 = 27.4 (rms 0.71 km/s) when periastron is counted from J2017.5, and with chi2 = 1687 (rms 4.3 km/s) when counted from J2016.0. A free fit of the velocities puts periastron 256 ± 18 days before J2017.5; the catalogue says 249.0 ± 6.0.
- **The orbit.** The velocities alone give P = 643.2 ± 3.5 d, e = 0.180 ± 0.030 and K1 = 7.20 ± 0.34 km/s, matching the catalogue (647.2 d, 0.185, 7.24 km/s).

**What needs a correction**
- **"< 1.0%" is a one-sigma value, not a limit.** We rebuilt the companion's share of the light from the size of the photocentre orbit (0.614 AU) against the size of the subgiant's own orbit (0.601 AU), drawing 200,000 times from the full 14-parameter covariance of the DR4 solution. The share is -0.7%, with 16-84% range -2.3 to +0.9%. This reproduces Gaia's nss_masses fluxratio (-0.78%, -2.5 to +1.0%), so Gaia's upper value of 1.0% is the 84th percentile. At 97.7% the share can reach 2.6%, and at 99.87% 4.2%. On its own, then, the share does not rule out a normal star of 0.9-3.7%, the finding's own range.
- **The primary's luminosity and mass.** From the star's spectral energy distribution (Gaia BP, G, RP, 2MASS, AllWISE; GSP-Phot dust A0 = 0.30) and its parallax (2.12-2.18 mas, with or without DR4's tentative bias), the subgiant has 7.8-8.7 Lsun. Two of Gaia's own inputs disagree with that parallax: GSP-Phot puts the star at 626 pc (M_G = 1.77) where the parallax gives 459 pc (M_G = 2.48), and FLAME-XP uses 14.7 Lsun. Single-star SSE tracks (Hurley et al. 2000, through COSMIC) at Teff = 5190 ± 100 K and [M/H] between -0.25 and -0.05 give 1.44-1.58 Msun at our luminosity. That is close to FLAME-RVS (1.53) and above nss_masses (1.33). The companion's mass then becomes about 0.70 Msun (16-84%: 0.65-0.74) instead of 0.65.

**What this means for a normal companion**
- **The test is sharper than comparing two ranges.** The companion's mass and its measured light share both come from the same velocity amplitude: if the true amplitude is a bit larger, the companion is heavier (so a normal star would be brighter) and the measured share is larger too. Comparing the two draw by draw, a normal K dwarf of the implied mass is disfavoured at 3.7 sigma for our primary mass, 3.1 sigma at FLAME-RVS's 1.53 Msun, and 1.5 sigma at Gaia's 1.33 Msun (panel c).
- **Systematics.** Moving the dwarf-table masses by ±0.03 Msun and the primary's magnitude by ±0.1 mag gives 2.1 to more than 4.4 sigma for our primary mass, and 1.1-2.3 sigma at 1.33 Msun. Using the raw parallax instead of the bias-corrected one makes the test stronger, not weaker. The simpler check (check.py), which ignores the link between mass and light, gives 1.3-1.6 sigma; that is a floor, not a second answer.
- **So the white-dwarf reading gets stronger, but it rests on the primary's mass.** If the subgiant weighs about 1.5 Msun, as its luminosity says, an ordinary K dwarf partner is unlikely. If it weighs 1.33 Msun, as nss_masses says, the light test alone cannot tell.

**Not tested here**
- A close pair of red dwarfs (about 0.15% of the light, as the finding says) is still allowed by every test above.
- Mass transfer from a former giant would usually leave extra barium or cerium on the subgiant. Gaia's GSP-Spec gives no Ce or Nd abundance for this star, so that test could not be done.
- No ultraviolet data cover the star (GALEX did not observe it), so a hot white dwarf could not be looked for.
- The SSE tracks are analytic fits to models; a different set of models could shift the primary mass by about 0.1 Msun, which is why the result is given as a function of that mass.

**What would settle it:** a spectroscopic mass or asteroseismic mass for the subgiant, or a high-resolution spectrum near the velocity extremes, where a normal K-dwarf companion (about 1.6% of the G light) would move up to about 22 km/s away from the subgiant's lines.
