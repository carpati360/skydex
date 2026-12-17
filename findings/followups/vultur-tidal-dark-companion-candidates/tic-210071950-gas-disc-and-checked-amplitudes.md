---
parent: vultur-tidal-dark-companion-candidates
id: tic-210071950-gas-disc-and-checked-amplitudes
title: "30 of 31 tidal signals confirmed; the top system's 55% swing is a TESS error, and the system holds glowing gas"
kind: follow-up
author: "Cătălin (@carpati360)"
date: 2026-12-17
summary: "Gaia confirms 30 of the 31 tidal signals. TIC 210071950 varies by 3.7%, not 55%: late TESS sectors are faulty. It holds glowing gas, probably a disc around its companion of about 4-7.5 Suns. TIC 79909350, also black-hole grade, probably hides a second star."
reproduce:
  command: python3 findings/followups/vultur-tidal-dark-companion-candidates/code/tic-210071950-gas-disc-and-checked-amplitudes/audit.py data
  files:
    - path: findings/followups/vultur-tidal-dark-companion-candidates/code/tic-210071950-gas-disc-and-checked-amplitudes/audit.py
      label: Runs every step from public data (about 4 minutes after the downloads; needs numpy, scipy, astropy, gcc)
    - path: findings/followups/vultur-tidal-dark-companion-candidates/code/tic-210071950-gas-disc-and-checked-amplitudes/sb2.py
      label: Fits the Gaia epoch spectra with a giant and a second component
    - path: findings/followups/vultur-tidal-dark-companion-candidates/code/tic-210071950-gas-disc-and-checked-amplitudes/roche.c
      label: Brightness model of a tidally stretched star
    - path: findings/followups/vultur-tidal-dark-companion-candidates/code/tic-210071950-gas-disc-and-checked-amplitudes/results.json
      label: Numbers from audit.py
    - path: findings/followups/vultur-tidal-dark-companion-candidates/code/tic-210071950-gas-disc-and-checked-amplitudes/check.py
      label: Second, separate check with simpler methods (about a minute; run after audit.py)
    - path: findings/followups/vultur-tidal-dark-companion-candidates/code/tic-210071950-gas-disc-and-checked-amplitudes/check_results.json
      label: Numbers from check.py
    - path: findings/followups/vultur-tidal-dark-companion-candidates/code/tic-210071950-gas-disc-and-checked-amplitudes/tidal_signals.csv
      label: Published (TESS) and Gaia tidal signals of all 31 stars
    - path: findings/followups/vultur-tidal-dark-companion-candidates/code/tic-210071950-gas-disc-and-checked-amplitudes/gas_profile.csv
      label: Extra light of TIC 210071950 in the three Ca II lines against speed
  data_inputs: "Gaia DR4 EPOCH_PHOTOMETRY (all 31 stars), EPOCH_SPECTRUM_RVS and EPOCH_PARAMETERS_RVS_SINGLE (nine stars of the list and seven control binaries), EPOCH_ASTROMETRY (TIC 210071950), MEAN_SPECTRUM_RVS (10 single stars). MAST: QLP light curves of TIC 210071950, sectors 11, 38, 99-102"
images:
  figure: findings/followups/vultur-tidal-dark-companion-candidates/assets/tic-210071950-gas-disc-and-checked-amplitudes/figure.webp
  figure_caption: "a: brightness of TIC 210071950 over its orbit in Gaia and in two TESS sectors. b: published tidal signals against Gaia's for all 31 stars; the line marks equal values. c: extra light of TIC 210071950 in the three Ca II lines, after the visible star is separated out (gas assumed to move at 15 km/s against the star). d: TIC 79909350, average spectrum with the giant receding minus the average with it approaching, lined up on the giant (three Ca II lines); the curve is a real 5,559 K star."
coords:
  ra_deg: 211.456655
  dec_deg: -59.382862
evidence:
  - label: Tidal signals checked
    value: "30 of 31 confirmed in Gaia G, the weakest at 5 sigma; published/Gaia ratio 0.46-1.39, median 0.76"
  - label: TIC 210071950, tidal signal
    value: "36.8 ± 0.7 ppt in Gaia, 32-36 ppt in TESS sectors 11 and 38; published 552"
  - label: TIC 210071950, gas
    value: "Broad Ca II emission that does not follow the visible star, 30-40 formal sigma; about 20% of the starlight at 854 nm (9-25%, depending on the gas speed, which is not known); 15 other binaries give at most 0.3 sigma"
  - label: TIC 210071950, speed of the visible star
    value: "72.5 ± 1.2 km/s from the spectra (separate check 75 ± 2), not 80.4; f(M) = 1.16 solar masses, not 1.59"
  - label: TIC 210071950, masses
    value: "Visible star 1.0 (95%: 0.4-2.2), companion 5.4 (3.9-7.5) solar masses; separate check 1.1 (0.5-2.3) and 5.3 (4.1-7.6)"
  - label: TIC 79909350, probable second star
    value: "About 15% of the light, 11.6 formal sigma, 7.4-9 in each of eight subsets; separate check 16 ± 1.5%. Control stars give up to 11.5 formal sigma at wrong velocities"
---

## Findings

This follow-up checks the tidal signals of all 31 systems, and looks for gas or a second star in nine of them: the four black-hole-grade ones and the five others with the best Gaia spectra.

### All 31 tidal signals

- **30 of the 31 are real.** Gaia's own brightness measurements show a signal at half the orbital period in every one of them, at 5 sigma or more.
- **TESS usually shows them weaker than Gaia,** by a typical factor of 0.76. Light from neighbouring stars in TESS's large pixels would do this.
- **One is wrong: TIC 210071950,** the first in the parent's table.

### TIC 210071950: not a 55% swing

- **Gaia gives 3.7%** (36.8 ± 0.7 ppt), and the star never strays by more than 0.13 mag in its measurements. TESS sectors 11 and 38 agree, at 32-36 ppt.
- **The published 552 ppt follows the four late sectors, 99-102.** There the QLP light curves (SAP_FLUX) swing between nearly zero and up to twice the usual brightness.
- **Those sectors show the normal signal magnified 19-28 times.** They follow the shape seen by Gaia (correlation 0.84-0.98). That is what happens if about 95% or more of the steady starlight is wrongly subtracted. A real fade cannot explain it: some points fall below 4% of normal, less than the close neighbour alone would leave. We did not find the cause, and raw TESS images could not be reached.
- **A 55% signal is not possible from stretching alone.** The largest in our model grid is 25%.

### TIC 210071950: glowing gas and a heavy companion

**Measured**
- **The system holds glowing gas.** All three Ca II lines show broad emission, out to about ±200 km/s, which does not follow the visible star. It is visible without separating anything: the lines reach down only to 0.75-0.78 of the star's light, against 0.44-0.71 in real stars of similar temperature. Average spectra from the two ends of the orbit show it too (23 ± 1% for a fixed shape). None of 15 other binaries searched the same way shows it.
- **Its own speed is not known.** The best value runs from 5 to 120 km/s, depending on the line shape assumed and the visits used. The amount of gas light depends on it: about 20% of the starlight at 854 nm for 15 km/s, 9-25% for 0-120 km/s.
- **Its top is broad and flat** for every speed tried. In fake data a single narrower peak comes back as a peak, so the flat top looks real. Any dip in the middle is not certain.
- **The visible star moves at about 72.5 km/s** (± 1.2; the separate check, visit by visit against real stars with calcium left out, gives 75 ± 2). Gaia's published velocities give 80-81, probably because the gas distorts the calcium lines.
- **The wobble shows in Gaia's positions.** Without the velocities, the strongest period is 29.48 d (orbit: 29.45 d).
- **The visible star is hotter than a red giant.** Real stars of about 6,600-7,400 K match its spectrum best.

**Inferred**
- **The gas is probably a disc around the companion,** fed by the visible star, which nearly fills its Roche lobe. Gas circling both stars would show at most about 75 km/s, too slow. Gas at 200 km/s fits an orbit about 13 solar radii from the companion. This rests on the speeds alone; a wind is not excluded.
- **The companion has about 5 solar masses** (95%: 3.9-7.5) and the visible star about 1 (0.4-2.2). The orbit is tilted by about 42 deg. With seven other ways of fitting the positions (extra terms, or half of the visits), the companion's middle value stays between 4.8 and 5.7, and the widest 95% range is 3.5-8.4.
- **This does not show a black hole.** V495 Cen is a close match with a known answer: a 33.5-day orbit, an evolved 6,000 K star of 0.9 solar masses, and a hot star of 5.8 solar masses inside a disc (Rosales et al. 2018, arXiv:1801.08659). A hot star hidden by its disc is the simplest reading here too. A black hole with a disc is not excluded.

| Left out of the fit | Visible star (95%) | Companion (95%) |
|---|---|---|
| Nothing | 0.4-2.2 | 3.9-7.5 |
| Any light from the companion | 1.2-3.3 | 3.7-6.1 |
| Wobble | 0.2-2.1 | 1.6-8.3 |
| Radius | 0.1-4.2 | 2.5-9.5 |
| Tidal signal | 0.4-6.3 | 4.1-27.9 |

### TIC 79909350: probably a second star

- **A second set of star lines seems to move opposite to the giant,** with about 15% of the light. It appears in each half of the visits, in both wavelength halves, with the calcium lines left out, and with only the visits when the giant moves fast (7.5 sigma).
- **It sits where a companion should.** Scanned over speed and centre velocity, the signal peaks at the binary's own centre velocity. Light that stands still, such as a background star, fits clearly worse (7.5 formal sigma). No single visit carries it.
- **It is not proven.** Only three visits catch the giant approaching. Two of the seven control stars, with nothing at the right velocity, still reach 9 and 11.5 formal sigma at wrong ones, so the 13.1 found here in the same scan does not settle it alone.
- **Cool stars match it best** (about 4,500 K), so it may be a smaller giant.
- **If confirmed, this black-hole-grade candidate does not need a dark object.** The companion's mass is open. The main fit gives the second star 23 ± 5 km/s, which puts the companion at 1.3-2.1 solar masses or more. The simpler check, with only two visits at one end of the orbit, gives 55 ± 14 km/s and a heavier companion.

### The other systems searched

- **TIC 445557487 and TIC 105442084 show hints of a second star** (9-13 formal sigma), but the speeds change too much between subsets to count as detections.
- **TIC 56411257 and TIC 318522357,** the other two black-hole-grade systems, are too faint for this test. Their tidal signals are confirmed.
- **TIC 398982226, 264692528 and 380833520** show no clear second star.

**Caveats**
- Only 19 spectra exist for TIC 210071950, with three at each end of the orbit. The two calculations share the same Gaia data, the phase of the orbit and several assumptions: a circular orbit, a radius of 17-22 solar radii before allowing for the companion's light, and a simple brightness model.
- A star 3.5 mag fainter lies 1.5 arcsec from TIC 210071950. It adds about 4% of the light, and the parent does not mention it.
- The gas speed was given little weight in the masses, because it is poorly known.
- The formal sigmas are too generous. Some bright control giants show second sets of lines of their own, possibly real companions, so each case was judged on its subsets.
- For TIC 79909350, the lines outside calcium are stronger than a 5,559 K star with 15% of the light would give. A cooler star would reduce the mismatch.
- The 22 systems not searched for a second star remain open.

**Best next tests.** For TIC 210071950 (10th magnitude), one blue spectrum: helium lines would show a hot star. For TIC 79909350, a few spectra with the giant approaching would confirm or reject the second star, and fix its speed.

**Credit.** The 31 systems, their selection and the tidal-signal search are the work of Gilang Adam (@bO-05), Project VULTUR. The parent flagged TIC 210071950 as "extreme and messy", with the highest impostor risk. Analysis here carried out with Claude (Anthropic) as the analysis agent. Data: ESA Gaia DPAC, NASA TESS, MIT QLP, MAST.
