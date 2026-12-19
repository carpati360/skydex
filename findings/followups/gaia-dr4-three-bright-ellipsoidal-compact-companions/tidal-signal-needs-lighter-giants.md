---
parent: gaia-dr4-three-bright-ellipsoidal-compact-companions
id: tidal-signal-needs-lighter-giants
title: "Three bright giants: the tidal signals need lighter giants, so two companions are lighter than claimed, and none is shown to be dark"
kind: follow-up
author: "Cătălin (@carpati360)"
date: 2026-12-19
summary: "Orbits confirmed. The tidal signals of TIC 69590117 and TIC 191520404 are 2-3 times too strong for 2 Msun giants, so the giants are lighter and the companions weigh 1.3-2.3 and 1.0-1.8 Msun. No hot-star hydrogen line, but normal 1.5-2 Msun stars still fit all three."
reproduce:
  command: python3 findings/followups/gaia-dr4-three-bright-ellipsoidal-compact-companions/code/tidal-signal-needs-lighter-giants/audit.py data
  files:
    - path: findings/followups/gaia-dr4-three-bright-ellipsoidal-compact-companions/code/tidal-signal-needs-lighter-giants/audit.py
      label: Runs every step from public data (about 3 minutes after the downloads, which can take up to an hour when the Gaia server is slow; needs numpy, scipy, pandas, astropy, gcc)
    - path: findings/followups/gaia-dr4-three-bright-ellipsoidal-compact-companions/code/tidal-signal-needs-lighter-giants/sb2.py
      label: Reads and fits the Gaia epoch spectra
    - path: findings/followups/gaia-dr4-three-bright-ellipsoidal-compact-companions/code/tidal-signal-needs-lighter-giants/roche.c
      label: Brightness model of a tidally stretched star
    - path: findings/followups/gaia-dr4-three-bright-ellipsoidal-compact-companions/code/tidal-signal-needs-lighter-giants/results.json
      label: Numbers from audit.py
    - path: findings/followups/gaia-dr4-three-bright-ellipsoidal-compact-companions/code/tidal-signal-needs-lighter-giants/check.py
      label: Second, separate check with simpler methods (under a minute; run after audit.py with the same data folder)
    - path: findings/followups/gaia-dr4-three-bright-ellipsoidal-compact-companions/code/tidal-signal-needs-lighter-giants/check_results.json
      label: Numbers from check.py
    - path: findings/followups/gaia-dr4-three-bright-ellipsoidal-compact-companions/code/tidal-signal-needs-lighter-giants/figure.py
      label: Draws the figure from the outputs of audit.py and check.py
  data_inputs: "Gaia DR4 EPOCH_PARAMETERS_RVS_SINGLE, EPOCH_SPECTRUM_RVS, EPOCH_PHOTOMETRY and MEAN_SPECTRUM_RVS (targets); MEAN_SPECTRUM_RVS of 70 single giants, 39 Gaia SB1 giant binaries and 6 single hot stars; epoch spectra of 16 of those binaries; gaia_source, nss_two_body_orbit and nss_acceleration_astro. IRSA dust maps (Schlafly & Finkbeiner 2011; Schlegel et al. 1998)"
images:
  figure: findings/followups/gaia-dr4-three-bright-ellipsoidal-compact-companions/assets/tidal-signal-needs-lighter-giants/figure.webp
  figure_caption: "a: tidal brightness signal in Gaia G (colour) against the largest signal a giant of the parent's mass and size could give, seen edge-on and with strong gravity darkening (grey, from a Roche model). b: companion masses (95%) from the orbit, the giant's radius, its Roche lobe, the tidal signal and the line width, for a dark companion; grey, the parent's ranges. c: strength of the hydrogen line region at 859.8 nm in Gaia's mean spectra, relative to 70 single giants of the same temperature, gravity and metallicity; grey, 39 Gaia SB1 giant binaries with periods of 8-30 days; ticks, where each star would sit with a normal 2 or 2.5 Msun star beside it (a real hot star's spectrum mixed in at its share of the light). d: Gaia velocities of TIC 12189121 folded on the orbit, with a circular and a slightly oval fit."
coords:
  ra_deg: 290.269249
  dec_deg: -22.514821
evidence:
  - label: Orbits from Gaia velocities
    value: "K1 = 80.8 ± 1.6, 73.5 ± 2.9, 61.6 ± 2.1 km/s; f(M) = 0.81, 0.63, 0.35 Msun (separate check 0.78, 0.62, 0.38)"
  - label: Tidal signal against the parent's giant masses
    value: "Observed 62, 55, 41 ppt; at most 88, 29, 34 ppt for the parent's masses and sizes (Roche model, edge-on), or 49, 15, 16 ppt from the textbook formula"
  - label: Largest giant mass that can give the signal (textbook formula, edge-on)
    value: "1.27, 1.04, 1.30 Msun, against the parent's 1.01, 2.02, 2.07"
  - label: Companion masses (95%, dark)
    value: "1.72-2.88, 1.25-2.34, 0.98-1.83 Msun; parent 1.75-2.13, 1.98-2.57, 1.52-1.93"
  - label: Hydrogen line (hot companion test)
    value: "No excess in any star; a 2.5 Msun normal star disfavoured at 3.5-4.7, 2.7-3.6 and 2.4-3.2 sigma; a 1.5-2.0 Msun star at no more than 2 sigma"
  - label: Orbit shape of TIC 12189121
    value: "Gaia e = 0.128 ± 0.040; our fit e = 0.11 ± 0.05 (chi2 12.0 to 6.1); separate check: 5% chance of a circular orbit"
---

## Findings

The orbits hold up, but the parent's masses don't fit its own tidal signals. For two of the three stars, the parent takes the giant's mass to be about 2 Msun from Gaia's FLAME model. A 2 Msun giant of that size would sit far inside its Roche lobe and could not be stretched enough to give the observed brightness changes. A giant that does give them must be lighter, and so must its companion. This answers the "stripped-giant test" that the parent asks for. Gaia's spectra show no hot companion, but they cannot rule out a normal star of 1.5-2 Msun next to any of the three, so none of the companions is shown to be dark.

Names below: TIC 12189121 = Gaia DR4 6772575122655104640, TIC 69590117 = 4298051567869380352, TIC 191520404 = 6026165022757146624.

**Measured**
- **The orbits are right.** Gaia velocities give K1 = 80.8 ± 1.6, 73.5 ± 2.9 and 61.6 ± 2.1 km/s and f(M) = 0.81, 0.63 and 0.35 Msun. The parent has 81.5, 74.0 and 61.7.
- **The giants' sizes agree with the parent's.** From distance, temperature and dust we get 10.0, 9.0 and 9.1 solar radii (68% ranges 9.2-11.0, 8.2-10.0 and 8.2-10.1). The parent has 9.2, 8.5 and 9.0.
- **Tidal signals in Gaia G:** 62 ± 4, 55 ± 2 and 41 ± 2 ppt (parent 66, 54, 40).
- **The parent's giant masses can't produce these signals** (panel a). For the parent's masses and sizes, TIC 69590117 and TIC 191520404 fill only 55% and 58% of their Roche lobes. Our Roche model then gives at most 29 and 34 ppt, even edge-on and with strong gravity darkening. The textbook formula, a separate check, gives at most 15 and 16 ppt. The observed values are 55 and 41.
- **How heavy the giants can be.** The textbook formula, at the largest likely radius, allows giants of at most 1.04 and 1.30 Msun for those two stars. For TIC 12189121 the limit is 1.27 Msun, close to the parent's 1.01.
- **Orbit shape of TIC 12189121.** Gaia's catalogue gives an oval orbit, e = 0.128 ± 0.040, while the parent assumed a circle. Our own fit gives e = 0.11 ± 0.05; chi-squared drops from 12.0 to 6.1 with two extra parameters. The separate check gives a 5% chance that the orbit is circular. The other two orbits are circular within the errors.
- **No hydrogen line from a hot star in any of the three** (panel c). Their Paschen 14 line (859.8 nm) is within the spread of 39 ordinary Gaia binaries with similar giants.
  - A normal 2.5 Msun star would give 29-39% of the light at 860 nm and raise the line clearly: disfavoured at 3.5-4.7 sigma (TIC 12189121), 2.7-3.6 (TIC 69590117) and 2.4-3.2 (TIC 191520404).
  - A normal 1.5-2.0 Msun star would give 7-24% of the light. That is disfavoured at no more than 2 sigma for any of the three. The separate check, from plain stacks of the epoch spectra, gives 1.6-2.7 sigma against a 20% share of an 8,500 K star.
- **No sign of a third body.** All three have single-star astrometry in Gaia DR4 (RUWE 0.98-1.01), and there are no extra orbit or acceleration solutions.

**Inferred**
- **Masses, if the companions are dark** (95%; orbit, radius, Roche lobe, Gaia G tidal signal, line width where Gaia gives one):

| | Giant | Companion | Parent's companion |
|---|---|---|---|
| TIC 12189121 | 0.66-1.93 | 1.72-2.88 | 1.75-2.13 |
| TIC 69590117 | 0.42-1.54 | 1.25-2.34 | 1.98-2.57 |
| TIC 191520404 | 0.50-1.89 | 0.98-1.83 | 1.52-1.93 |

- **TIC 69590117 and TIC 191520404 have lighter giants than FLAME says,** most likely about 0.9 and 1.0 Msun rather than 2.0. That fits ordinary low-mass giants, or giants that lost some mass to their companion. Their companions are lighter than published: about 1.7 Msun (1.25-2.34) and 1.4 Msun (0.98-1.83). For TIC 191520404 a white dwarf or a normal star of about 1 Msun is as likely as a neutron star.
- **TIC 12189121 keeps its mass range:** 1.72-2.88 Msun. If its orbit really is oval, f(M) rises to 0.94 Msun and the companion becomes roughly 5-10% heavier. But a giant filling about 80% of its Roche lobe should have circularised its orbit long ago, so an oval orbit would itself need explaining.
- **None of the three is shown to be a neutron star or a black hole.** Every companion range includes masses where a normal A or F star would hide in the giant's glare (7-24% of the light) without being seen in Gaia's spectra.

**What did not help**
- **The blue-to-red ratio of the tidal signal** (1.08, 1.09, 1.24). In our previous follow-up, ten ordinary ellipsoidal giants showed 0.99-1.33, so the ratio does not tell a dark companion from a faint star.

**Caveats**
- The Roche model and the textbook formula assume a synchronised giant in a circular orbit. The masses also assume a dark companion; a faint star adds a little light, which would dilute the tidal signal and make the giants even lighter.
- The light shares use blackbodies and typical main-sequence temperatures and radii. The hydrogen test uses one or two real hot stars' spectra per mass.
- Gaia DR4 gives a line width only for TIC 12189121, so the other two masses rest on the tidal signal, the radius and the Roche lobe.
- The giants' temperatures are Gaia's XP values. A 150 K error changes the radii by about 5%, which is included in the ranges.
- The eccentricity of TIC 12189121 rests on 16 visits.

**Best next tests**
- Spectra near the quadratures that the parent lists for May 2027, in the blue. A 1.5-2 Msun A/F star would give 20-63% of the light near 400 nm and lines moving opposite to the giant's.
- A few more velocities of TIC 12189121, to settle whether its orbit is really oval.

**Credit.** The three systems, their orbits, the radii, the tidal signals and the stripped-giant caveat come from the parent by @SinatrasC with Paradigma Discovery Well. Analysis here carried out with Claude (Anthropic) as the analysis agent. Data: ESA Gaia DPAC; NASA/IPAC Infrared Science Archive dust maps.
