---
parent: tic-178938417-eclipse-spacing
id: two-red-dwarfs-around-the-bright-star
title: "TIC 178938417: the eclipses come from a faint red-dwarf pair orbiting the bright star, and known physics explains the gap"
kind: follow-up
author: "Cătălin (@carpati360)"
date: 2026-12-22
summary: "Gaia DR4 shows the bright star does not move with the 5.975 d eclipses. They come from its unseen 0.48 Msun companion, a pair on a tilted 9.5 yr orbit. A three-body fit matches 38 eclipse times and predicts a 22-43 min drop of the gap around January 2028."
reproduce:
  command: python3 findings/followups/tic-178938417-eclipse-spacing/code/two-red-dwarfs-around-the-bright-star/audit.py
  files:
    - path: findings/followups/tic-178938417-eclipse-spacing/code/two-red-dwarfs-around-the-bright-star/README.md
      label: How to run, and what each file is
    - path: findings/followups/tic-178938417-eclipse-spacing/code/two-red-dwarfs-around-the-bright-star/audit.py
      label: Orientation search, tests, uncertainties and forecast (about 70 min on two cores, needs gcc)
    - path: findings/followups/tic-178938417-eclipse-spacing/code/two-red-dwarfs-around-the-bright-star/model.py
      label: Data handling and joint model
    - path: findings/followups/tic-178938417-eclipse-spacing/code/two-red-dwarfs-around-the-bright-star/triple.c
      label: Three-body integrator with relativity, tides and spin
    - path: findings/followups/tic-178938417-eclipse-spacing/code/two-red-dwarfs-around-the-bright-star/check.py
      label: Independent check with a different integrator and orbit fit
    - path: findings/followups/tic-178938417-eclipse-spacing/code/two-red-dwarfs-around-the-bright-star/check_results.json
      label: Results of the independent check
    - path: findings/followups/tic-178938417-eclipse-spacing/code/two-red-dwarfs-around-the-bright-star/figure.py
      label: Figure script
    - path: findings/followups/tic-178938417-eclipse-spacing/code/two-red-dwarfs-around-the-bright-star/results.json
      label: All fitted values, tests and alternative solutions
    - path: findings/followups/tic-178938417-eclipse-spacing/code/two-red-dwarfs-around-the-bright-star/eclipse_times.csv
      label: The 38 re-measured eclipses with model residuals
    - path: findings/followups/tic-178938417-eclipse-spacing/code/two-red-dwarfs-around-the-bright-star/forecast.csv
      label: Predicted eclipses to September 2028, for all four allowed tilts
    - path: findings/followups/tic-178938417-eclipse-spacing/code/two-red-dwarfs-around-the-bright-star/data/rv.csv
      label: Gaia DR4 epoch velocities
    - path: findings/followups/tic-178938417-eclipse-spacing/code/two-red-dwarfs-around-the-bright-star/data/ast.csv
      label: Gaia DR4 epoch positions
    - path: findings/followups/tic-178938417-eclipse-spacing/code/two-red-dwarfs-around-the-bright-star/blind-test/PROMPT.txt
      label: The blind test given to other AI models
    - path: findings/followups/tic-178938417-eclipse-spacing/code/two-red-dwarfs-around-the-bright-star/blind-test/velocities.csv
      label: Blind test, velocities
    - path: findings/followups/tic-178938417-eclipse-spacing/code/two-red-dwarfs-around-the-bright-star/blind-test/positions.csv
      label: Blind test, positions averaged per transit
    - path: findings/followups/tic-178938417-eclipse-spacing/code/two-red-dwarfs-around-the-bright-star/blind-test/eclipses.csv
      label: Blind test, eclipse times, widths and depths
  data_inputs: "Gaia DR4 EPOCH_PARAMETERS_RVS_SINGLE, EPOCH_ASTROMETRY, nss_two_body_orbit, nss_masses and gaia_source for 4894801780022148608; the parent's windows.csv and raw.csv (TESS sectors 5, 32, 98, 106-109)"
images:
  figure: findings/followups/tic-178938417-eclipse-spacing/assets/two-red-dwarfs-around-the-bright-star/figure.webp
  figure_caption: "a: Gaia DR4 speeds of the bright star, long orbit removed, folded on the eclipse period; dashed, the motion a 0.1 Msun partner would cause. b: change of the gap between the long and the following short eclipse; points are pairs of TESS eclipses. c: eclipse times against a constant period; lines are the best model. d: the four tilts that fit, by how much worse than the best; grey, tilts at which the pair could not eclipse."
coords:
  ra_deg: 68.27613
  dec_deg: -24.01358
evidence:
  - label: Bright star at the eclipse period
    value: "K = 0.15 ± 0.09 km/s from 52 Gaia DR4 velocities; a 0.1 Msun eclipsing partner would give 15 km/s"
  - label: Eclipses follow Gaia's orbit
    value: "chi2 = 355 for 366 data values; 2,562 without light-travel time on that orbit, 813 without the bright star's pull on the pair"
  - label: Eclipses left out of the fit
    value: "13 of 13 within 1.7 min of the model (chi2 7.0)"
  - label: Cause of the +23 min since 2020
    value: "16-20 min from the pair's own orbit turning (tides, relativity), 3-5 min from the bright star, over the four allowed tilts"
  - label: Tilt between the orbits
    value: "at least about 38 deg; best fit 55 deg; 70, 115 and 89 deg are worse by 9, 11 and 20 in chi2"
  - label: Blind check
    value: "Another AI model, given anonymised data, wrote its own code: chi2 367, tilts 55, 70 and 113 deg, +18.8 min from the pair and +3.3 min from the bright star, drop of 40 min"
  - label: Test
    value: "Closest approach 2028-01-06 (± 2 d): the gap should fall by 22-43 min over the preceding months, then recover"
---

## Findings

**Measured**
- **The bright star is not eclipsed.** Its 52 valid Gaia DR4 velocities show no motion at 5.975 days (K = 0.15 ± 0.09 km/s). They follow only the slow outer orbit.
- **It has an unseen companion of about half a solar mass.** Gaia DR4 lists an orbit of 3,552 ± 38 days, e = 0.70, inclination 50.5°. Our own fits to Gaia's epoch positions and velocities agree, and the two kinds of data give the same orbit size (1.68 and 1.74 au).
- **No other star can cause the dips.** Gaia's nearest entry (2.0″, G = 16.2) gives 0.1% of the light; the deeper dips are 0.8%.
- **The parent's timings hold.** Ours, from the parent's raw-flux windows, agree to 0.15 min (scatter), and we also get +23.1 min since sector 32.

**Inferred**
- **The eclipsing object is that companion: two red dwarfs, 0.48 ± 0.02 Msun together.** The eclipse times follow Gaia's orbit. Without the changing light-travel time of that orbit, chi2 rises from 355 to 2,562.
- **Known physics explains the changing gap.** The model has three-body gravity, relativity, and tides computed from the stars' sizes. It fits all 38 eclipses, and 13 more that we left out agree within 1.7 min.
- **Most of the growth since 2020 is the pair's own orbit slowly turning** (16-20 of 23 min). The bright star adds 3-5 min, and explains why the gap first shrank by 8 min from 2018 to 2020: the pair had just passed close to it.
- **The two orbits are tilted by at least about 38°.** The pair is seen nearly edge-on (within 1.6°, or one kind of eclipse would stop), the outer orbit is not. The best tilt is 55°.
- **Outer period 3,464 ± 2 days** in the joint fit, 2.3 sigma below Gaia's own value and longer than the 2,744-day candidate in Dominic Oddo's atlas.

**Prediction.** The pair passes closest to the bright star, at about 1.6 au, on 2028-01-06 ± 2 days. The gap should peak in mid-2027 and then fall by about 40 min (tilt 55°; best fit 43), 28 min (70°), 34 min (115°) or 22 min (89°) by December 2027 or January 2028. Timing one long and one short eclipse in mid-2027 and again around New Year 2028 would test the model and pick the tilt. Predicted times for each case are in `forecast.csv`.

**Caveats**
- **The tilt is not settled.** Four values fit; the preference for 55° rests on 9 in chi2.
- **The bright star's mass is partly assumed** (0.87 ± 0.05 Msun). Without that, the timings prefer 1.26 ± 0.09, too heavy for its brightness and colour (chi2 better by 13). Something small may be missing, such as misaligned spins or starspots. The full fit pulls the bright star to 0.98 Msun, 2.2 sigma above our input. A safer range for the pair is 0.46-0.51 Msun.
- **Tides are calculated, not detected.** A fit without them is as good (354.8), but needs e = 0.86 instead of 0.67 ± 0.02. At that shape real stars would raise strong tides, so we set it aside.
- **We cannot say which red dwarf is which.** The fit makes the smaller one brighter for its size, which is unexpected. Their separate masses and sizes are not measured.
- A fit without the 2026 eclipses agrees with them, but its error on the gap (± 10-13 min) makes that a weak test.
- We could not download the TESS files themselves and relied on the parent's published windows and times.
- An early version of our integrator drifted by many minutes. The independent check caught it; the final codes agree to 0.012 min.

**Blind check (24 December 2026).** We gave two other AI models the measurements without the star's name or our results, and asked them not to search the web.
- One completed every step with its own three-body code. It found the same companion (0.463 ± 0.019 Msun), tilts of 55°, 70° and 113°, and 18.8 + 3.3 min for the two causes of the gap change. Its forecast peaks at +31 min in July 2027 and falls to -9 min at the end of December 2027. Without the bright star's pull its chi2 rises from 367 to 863, and without light-travel time to 3,055.
- The other agreed on the orbit, the companion, the gap change and which object is eclipsed. It did not finish the three-body part.
- Both used the same measurements and three of our assumptions (bright-star mass, tidal constant, red-dwarf sizes), so this checks the calculations, not those inputs.

**Credit.** Changing spacing and eclipse data: Wentao Li (@VictorLiwentao). Eclipses first described by Battley, Pollacco & Armstrong (2020, doi:10.1093/mnras/staa1626), who place the star in the AB Doradus group (about 150 Myr). Earlier outer-orbit candidate: Dominic Oddo, gaia-tess-eb-atlas. Data: ESA Gaia DPAC, NASA TESS. Analysis carried out with Claude (Anthropic) as the analysis agent.

## Corrections
- 2026-12-24: The smallest possible tilt is now "about 38°", not 39°. The old value assumed a pair seen exactly edge-on; one of the blind checks pointed this out. Figure panel d is updated. We also added the blind checks, two caveats on the masses, and the typical (40 min) as well as the best-fit (43 min) forecast drop. The main results are unchanged.
