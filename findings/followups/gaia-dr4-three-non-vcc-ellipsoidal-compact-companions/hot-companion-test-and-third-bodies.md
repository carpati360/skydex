---
parent: gaia-dr4-three-non-vcc-ellipsoidal-compact-companions
id: hot-companion-test-and-third-bodies
title: "Three non-VCC giants: masses hold, the black-hole candidate's companion is not a single hot star, and two show signs of a third body"
kind: follow-up
author: "Cătălin (@carpati360)"
date: 2026-12-19
summary: "Orbits and masses confirmed. No hot-star hydrogen line, and the parent's colour fits need more dust than exists, so a single 2.5-4.5 Msun star beside 4302…3872 is disfavoured. A 1.5-1.7 Msun star still fits 579721…8032. Gaia DR4 shows signs of outer bodies around two systems."
reproduce:
  command: python3 findings/followups/gaia-dr4-three-non-vcc-ellipsoidal-compact-companions/code/hot-companion-test-and-third-bodies/audit.py data
  files:
    - path: findings/followups/gaia-dr4-three-non-vcc-ellipsoidal-compact-companions/code/hot-companion-test-and-third-bodies/audit.py
      label: Runs every step from public data (about 3 minutes after the downloads, which can take an hour when the Gaia server is slow; needs numpy, scipy, pandas, astropy, gcc)
    - path: findings/followups/gaia-dr4-three-non-vcc-ellipsoidal-compact-companions/code/hot-companion-test-and-third-bodies/sb2.py
      label: Fits the Gaia epoch spectra with a giant and a second set of lines
    - path: findings/followups/gaia-dr4-three-non-vcc-ellipsoidal-compact-companions/code/hot-companion-test-and-third-bodies/roche.c
      label: Brightness model of a tidally stretched star
    - path: findings/followups/gaia-dr4-three-non-vcc-ellipsoidal-compact-companions/code/hot-companion-test-and-third-bodies/results.json
      label: Numbers from audit.py
    - path: findings/followups/gaia-dr4-three-non-vcc-ellipsoidal-compact-companions/code/hot-companion-test-and-third-bodies/check.py
      label: Second, separate check with simpler methods (under a minute; run after audit.py with the same data folder)
    - path: findings/followups/gaia-dr4-three-non-vcc-ellipsoidal-compact-companions/code/hot-companion-test-and-third-bodies/check_results.json
      label: Numbers from check.py
    - path: findings/followups/gaia-dr4-three-non-vcc-ellipsoidal-compact-companions/code/hot-companion-test-and-third-bodies/figure.py
      label: Draws the figure from the outputs of audit.py
  data_inputs: "Gaia DR4 EPOCH_PARAMETERS_RVS_SINGLE, EPOCH_SPECTRUM_RVS, EPOCH_PHOTOMETRY and MEAN_SPECTRUM_RVS (targets); MEAN_SPECTRUM_RVS of 70 single giants, 39 Gaia SB1 giant binaries and 10 single hot stars; epoch spectra of 16 of those binaries; gaia_source, nss_two_body_orbit and nss_acceleration_astro. IRSA dust maps (Schlafly & Finkbeiner 2011; Schlegel et al. 1998)"
images:
  figure: findings/followups/gaia-dr4-three-non-vcc-ellipsoidal-compact-companions/assets/hot-companion-test-and-third-bodies/figure.webp
  figure_caption: "a: velocities of 5614271783517764480 minus its 21-day orbit (77 visits). Solid: the outer orbit that Gaia DR4 fitted to the star's sky motion alone (P = 2243 d, e = 0.73), with no fitting to the velocities; dashed: the same orbit with its size fitted. b: strength of the hydrogen line region at 859.8 nm in Gaia's mean spectra, relative to 70 single giants of the same temperature, gravity and metallicity. Grey: 39 Gaia SB1 giant binaries with periods of 8-30 days. Ticks: where the targets would sit with a normal star of that mass beside them (a real hot star's spectrum mixed in at its share of the light). c: dust dimming in the parent's colour fits (single and binary model) against all the dust in that direction, from the dust maps, and against Gaia's own estimate. d: companion masses (95%) from the orbit, the giant's radius, its Roche lobe, the tidal signal and the line width, for a dark companion; grey, the parent's ranges; dotted, 5614…4480 at the Gaia DR3 distance."
coords:
  ra_deg: 293.732676
  dec_deg: 9.832586
evidence:
  - label: Orbits from Gaia velocities
    value: "K1 = 92.8 ± 2.9, 78.9 ± 1.0, 69.0 ± 1.0 km/s; f(M) = 1.27, 0.62, 0.71 Msun (separate check 1.24, 0.62, 0.71)"
  - label: Hydrogen line, 4302505002297183872
    value: "Same as single giants (residual 0.00 Å); a single 2.5-4.3 Msun star would raise it, disfavoured at 2.7-5.9 sigma. Separate check: 2.2 sigma for a 25% A star, 3.3 for a 40% B star"
  - label: Hydrogen line, 579721530130028032
    value: "A 1.9-2.0 Msun star disfavoured at 4.5-6.0 sigma; 1.5-1.7 Msun at only 1.8-2.9"
  - label: Dust needed by the parent's colour fits (single, binary)
    value: "A_V = 3.1-3.6, 1.6-1.9, 2.5-2.7 mag; all dust in those directions 1.8-2.1, 0.14-0.17, 1.8-2.1"
  - label: Outer body of 5614271783517764480
    value: "Gaia DR4 orbit P = 2243 ± 547 d, e = 0.73 (poorly constrained); velocities agree (chi2 72.9 to 62.0 with nothing fitted; size 5.2 ± 1.5 km/s, ± 2.3 leaving out one observing day at a time, against 3.6 predicted)"
  - label: Outer body of 4302505002297183872
    value: "Gaia DR4 acceleration-and-jerk solution, significance 5.1"
  - label: Companion masses (95%, dark)
    value: "2.53-4.53, 1.45-2.26, 1.90-2.79 Msun (1.70-2.65 at the DR3 distance)"
---

## Findings

The parent's orbits and companion masses hold up. For the black-hole candidate 4302505002297183872, Gaia's spectra and the dust maps now argue against the hot-star companion that the parent could not rule out. For the two neutron-star candidates, a normal star is ruled out only for 579721530130028032 above 1.9 Msun, so "neutron star" is not established for either. Two of the three systems show signs of a third body that the parent did not mention: clear for 4302505002297183872, probable for 5614271783517764480.

Short names below: …3872 = 4302505002297183872 (TIC 135674719), …8032 = 579721530130028032 (TYC 233-1711-1), …4480 = 5614271783517764480 (TIC 125891240).

**Measured**
- **The orbits are right.** Gaia velocities give K1 = 92.8 ± 2.9, 78.9 ± 1.0 and 69.0 ± 1.0 km/s and f(M) = 1.27, 0.62 and 0.71 Msun. The parent has 93.6, 78.3 and 69.1.
- **No hydrogen line from a hot star.** Stars of 7,000-15,000 K have a strong hydrogen line at 859.8 nm (Paschen 14), clear of the calcium lines. In Gaia's mean spectra this line is as weak in all three targets as in single giants and in 39 ordinary Gaia binaries with giants of the same kind (panel b).
  - …3872: a single main-sequence companion of 2.5-4.3 Msun would give 25-58% of the light at 860 nm. That would raise the line by 0.4-0.9 Å, which is disfavoured at 2.7-5.9 sigma against the spread of the 39 binaries. The weakest case is 2.5 Msun, at 2.7-3.1 sigma.
  - …8032: a normal star of 1.9-2.0 Msun is disfavoured at 4.5-6.0 sigma. One of 1.5-1.7 Msun is not (1.8-2.9 sigma).
  - …4480: its giant is so large that a 1.7-2.0 Msun star gives only 3-14% of the light, and the test reaches at most 2.3 sigma.
  - A separate check uses plain stacks of the epoch spectra and 16 of the binaries. It gives the same picture: 2.2 sigma against a 25% A star and 3.3 against a 40% B star for …3872.
- **The parent's colour fits need more dust than exists.** The three single-star fits all land on exactly 6,500 K and the binary fits on 5,750-6,200 K, while Gaia gives 4,620-4,880 K for these giants. To match the observed colours with such warm stars, the fits need A_V = 3.1-3.6, 1.6-1.9 and 2.5-2.7 mag. All the dust in those directions, from the maps, gives only 1.8-2.1, 0.14-0.17 and 1.8-2.1 (panel c). …8032 is 34 degrees off the Galactic plane, where its 1.6-1.9 mag would be impossible. Gaia's own estimates (A_G = 1.58, 0.36, 0.93) fit a lone giant.
  - This removes the parent's escape route for a hot companion of …3872: letting the dust float freely to A_V = 3.6. A star of 3.3 Msun next to it would need nearly twice the dust in that whole line of sight.
- **…4480 probably has an outer orbit.** Gaia DR4 lists its sky motion as an orbit of 2243 ± 547 days, e = 0.73 (OrbitalPoorlyConstrained), not as a single star. The velocities agree with it. Taking the orbit as Gaia gives it, with no fitting, lowers chi-squared from 72.9 to 62.0. Fitting its size gives 5.2 ± 1.5 km/s, against 3.6 predicted from the sky motion. The separate check shows yearly means of 60.5-61.4 km/s in 2014-2017, 63.8 in 2018, 66.1 in 2019 and 61.6 in early 2020, the rise and fall that the orbit predicts around its late-2019 periastron (panel a). On their own the velocities are only suggestive: leaving out one observing day at a time widens the size's error to ± 2.3 km/s (2.3 sigma).
- **…3872 has an outer body.** Gaia DR4 fitted its sky motion with an acceleration-and-jerk solution (JerkColour, significance 5.1). That needs a third body on an orbit of several years. Its mass cannot be found from this solution.
- So the parent's "single-star astrometry" holds only for …8032. The DR4 parallaxes are not blank: for the other two they sit in these extra solutions.
- **…4480 is further away and larger.** The DR4 orbit gives a parallax of 0.3954 ± 0.0085 mas (2.5 kpc). The parent used 2.09 kpc, from Gaia DR3, which did not model the outer orbit. The giant then has 15-19 solar radii rather than 12.6.
- **…4480 also brightens and fades once per orbit,** besides the tidal signal: 31 ppt in Gaia G, 7 sigma. It is faintest about when the companion is in front. Our tidal model gives at most 14 ppt for this system unless the giant filled its Roche lobe, and then the tidal signal would be more than twice the observed 61 ppt. Part of the signal is also shifted in phase, which tides cannot do. Starspots are the likely cause; Gaia classes the star as a long-period variable.

**Inferred**
- **Masses, if the companions are dark** (95%; orbit, radius from distance and temperature, Roche lobe, Gaia G tidal signal, line width):

| | Giant | Companion | Parent's companion |
|---|---|---|---|
| …3872 | 0.81-1.88 | 2.53-4.53 | 2.47-4.28 |
| …8032 | 0.68-1.66 | 1.45-2.26 | 1.54-1.76 |
| …4480, DR4 distance | 1.04-2.48 | 1.90-2.79 | 1.82-2.06 |
| …4480, DR3 distance | 0.80-2.07 | 1.70-2.65 | |

- **The giant of …3872 is not stripped.** It must fit inside its Roche lobe, so it has at least 0.53 Msun even edge-on (separate check). The full calculation gives 0.81-1.88. That eases the parent's worry that its tidal mass ratio sits near the stripped-giant boundary.
- **…3872 stays a good black-hole candidate.** A companion of 2.5-4.5 Msun that is neither a single hot star nor hidden behind extra dust is either a compact object or a close pair of fainter stars. Two stars of 1.5-1.8 Msun each would give 11-21% of the light at 860 nm; the hydrogen line allows that (under 2 sigma).
- **For …8032, "neutron star" is not shown.** A normal star of 1.5-1.7 Msun fits the lower half of its mass range and passes our tests.
- **For …4480 the question is open.** Its companion is probably heavier than most neutron stars (1.9-2.8 Msun at the DR4 distance), but a normal star of that mass would be too faint next to this giant for Gaia's spectra to show.

**What did not help**
- **The calcium lines.** All three are 17-29% weaker than in single giants. But the 39 ordinary binaries are 16% weaker too (ratio 0.84 ± 0.05; targets 0.71, 0.83, 0.77). Hot stars also have strong lines in the same windows (2-4.5 Å), so the test is weak.
- **A second set of moving lines.** Our second-star search (as in our TYC 7182-1579-1 follow-up) gives 5.9, 12.7 and 8.8 formal sigma. But companions put at wrong orbital phases give nearly as much (4.8, 12.4 and 8.5 at most), and 3 of 16 ordinary binaries give 10-14. At this signal-to-noise (5-14 per visit) the test cannot tell these stars apart from ordinary binaries, so we draw nothing from it.
- **The blue-to-red ratio of the tidal signal** (1.14-1.17) is the same as in 10 ordinary ellipsoidal giant binaries (0.99-1.33). We had used this ratio as a hint for a second star in TYC 7182-1579-1; it is a weaker hint than we thought.

**Caveats**
- The light shares use blackbodies and typical main-sequence temperatures and radii. Real spectra differ by perhaps 20%. The hydrogen test uses real hot stars' spectra, but only one or two templates per mass; the 3.3 and 4.3 Msun cases depend on that choice (3.0-3.8 sigma against 4.3-5.9 for the others).
- The control binaries may themselves hide some hot companions, which would make our limits too cautious, not too bold.
- …4480 lies 1.1 degrees from the Galactic plane, where dust maps are least reliable. …3872 lies 5 degrees from it.
- The masses assume a circular, synchronised orbit and a dark companion. Gaia DR4 gives no line width for …3872 and …4480, so we used the parent's values (from DR3). The radius of …4480 depends on which parallax and dust value is right.
- The outer orbit of …4480 is poorly fixed (its sky-motion size is 0.30 ± 0.17 mas). If the third body is faint, it has very roughly 0.6 Msun.
- A narrower hydrogen index (depth within 0.4 nm of the line, continuum 0.65-1.05 nm away) also shows no excess, but it is about three times less sensitive for …3872: 1.2 sigma instead of 3.3 for a 2.5 Msun star, and 2.1 instead of 6.0 for a 4 Msun star. A hot star's broad Paschen wings reach its continuum windows, so most of the line is lost.
- The author repeated the main steps blind with another AI model, from Gaia@AIP data and its own code. It agreed on the orbits, the dust columns, Gaia's extra solutions, the tidal amplitudes and the companion masses. It found the outer orbit of …4480 "suggestive" (5.1 ± 2.1 km/s with whole days left out). With the narrower index above, it could not rule out a hot companion of …3872.
- SIMBAD and VizieR could not be reached for this audit.

**Best next tests.**
- …3872: a blue spectrum, which the parent also proposes. Balmer or helium lines would show a hot star; two sets of A/F-star lines would show a hidden pair.
- …8032: the same spectrum near quadrature. A 1.5-1.7 Msun star should give 31-52% of the light near 400 nm, with lines about 95-130 km/s from the giant's.
- …4480: more velocities through 2026-2027, to pin down the outer orbit.

**Credit.** The three systems, their orbits, the mass estimates and the proposed decisive tests come from the parent by @SinatrasC with Paradigma Discovery Well. Analysis here carried out with Claude (Anthropic) as the analysis agent. Data: ESA Gaia DPAC; NASA/IPAC Infrared Science Archive dust maps.
