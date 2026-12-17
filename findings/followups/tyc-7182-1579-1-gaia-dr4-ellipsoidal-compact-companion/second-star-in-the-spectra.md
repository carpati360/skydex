---
parent: tyc-7182-1579-1-gaia-dr4-ellipsoidal-compact-companion
id: second-star-in-the-spectra
title: "TYC 7182-1579-1: a second star's lines appear in Gaia's spectra, so the companion is probably not dark"
kind: follow-up
author: "Cătălin (@carpati360)"
date: 2026-12-17
summary: "Gaia's spectra show a second, fainter set of star lines moving opposite to the giant, with about 11% of the light. The parent's masses hold (giant 0.15-0.5 Suns, companion 1.7-2.4), but a cool star explains the companion without a neutron star or black hole."
reproduce:
  command: python3 findings/followups/tyc-7182-1579-1-gaia-dr4-ellipsoidal-compact-companion/code/second-star-in-the-spectra/audit.py data
  files:
    - path: findings/followups/tyc-7182-1579-1-gaia-dr4-ellipsoidal-compact-companion/code/second-star-in-the-spectra/audit.py
      label: Runs every step from public data (about 3 minutes after the downloads; needs numpy, scipy, astropy, gcc)
    - path: findings/followups/tyc-7182-1579-1-gaia-dr4-ellipsoidal-compact-companion/code/second-star-in-the-spectra/sb2.py
      label: Fits the Gaia epoch spectra with a giant and a second star
    - path: findings/followups/tyc-7182-1579-1-gaia-dr4-ellipsoidal-compact-companion/code/second-star-in-the-spectra/roche.c
      label: Brightness model of a tidally stretched star
    - path: findings/followups/tyc-7182-1579-1-gaia-dr4-ellipsoidal-compact-companion/code/second-star-in-the-spectra/results.json
      label: Numbers from audit.py
    - path: findings/followups/tyc-7182-1579-1-gaia-dr4-ellipsoidal-compact-companion/code/second-star-in-the-spectra/check.py
      label: Second, separate check with simpler methods (under a minute; run after audit.py)
    - path: findings/followups/tyc-7182-1579-1-gaia-dr4-ellipsoidal-compact-companion/code/second-star-in-the-spectra/check_results.json
      label: Numbers from check.py
    - path: findings/followups/tyc-7182-1579-1-gaia-dr4-ellipsoidal-compact-companion/code/second-star-in-the-spectra/second_star_map.csv
      label: Strength of a second set of lines against speed offset, for the target and 14 control binaries
  data_inputs: "Gaia DR4 EPOCH_SPECTRUM_RVS and EPOCH_PARAMETERS_RVS_SINGLE (target and 14 control binaries), MEAN_SPECTRUM_RVS (13 single stars), EPOCH_ASTROMETRY and EPOCH_PHOTOMETRY (target). GALEX AIS for 3,720 comparison stars, through the Gaia archive"
images:
  figure: findings/followups/tyc-7182-1579-1-gaia-dr4-ellipsoidal-compact-companion/assets/second-star-in-the-spectra/figure.webp
  figure_caption: "a: average spectrum with the giant receding minus the average with it approaching, lined up on the giant (Ca II 854 and 866 nm). The giant's own lines cancel; a second star leaves dark lines that switch sides. Curve: a real 5,559 K star with 12% of the light. b: how much worse each of 13 real stars matches the second set of lines than the best one does; shaded, the temperatures that would also supply the extra ultraviolet light. c: masses from all the data together, with the parent's values."
coords:
  ra_deg: 152.293208
  dec_deg: -36.581136
evidence:
  - label: Second set of lines
    value: "24.5 formal sigma in 71 spectra; 19.9 using only visits when the giant moves fast"
  - label: Share of the light near 860 nm
    value: "11% (9-14% for matched stars of 4,500-6,600 K); separate check 11.8 ± 0.8%"
  - label: Speeds from the spectra
    value: "Giant 65.4 ± 0.5 km/s, second star 18 ± 4 (17 ± 6 adopted; separate check 13 ± 5.5), opposite to the giant"
  - label: Sky wobble, without the spectra
    value: "Period 42.01 d; smaller than a dark companion would give, by 10-30% in the separate check"
  - label: Giant mass
    value: "0.34 solar masses (95%: 0.21-0.51); separate check 0.25 (0.15-0.38)"
  - label: Companion mass
    value: "2.04 solar masses (95%: 1.78-2.36); separate check 1.96 (1.73-2.27)"
---

## Findings

The parent's orbit and its stripped-giant masses hold up. Its companion is probably not dark. The parent named this possibility itself: a cool subgiant, or a close pair of stars, giving 10-15% of the light. Gaia's spectra now show that light.

**Measured**
- **The orbit is right.** Velocities give 41.984 d. Gaia's positions, without the velocities, are fitted best at 42.01 d.
- **There is a second set of star lines.** It moves opposite to the giant and gives about 11% of the light near 860 nm.
- **It shows without any separation.** Comparing average spectra from the two ends of the orbit, lined up on the giant, the light is 2-7% lower on the side where a second star's calcium lines should be, and the side switches with the orbit (figure, panel a).
- **It appears in every part of the data:** odd and even visits, first and second half, four wavelength ranges, and with the calcium lines left out (4.8 sigma there).
- **It is not the giant's own lines changing.** In fake data, a giant whose lines deepen and weaken by 10% around the orbit gives a false signal of 10 sigma from all visits, but only 1.9 from visits when the giant moves fast. The real signal there is 19.9.
- **Fake data behave.** A giant alone gives 0.2 sigma. A planted star with 10% of the light comes back with 9%, at the right speed.
- **The wobble also favours a shining companion.** It is smaller than a dark companion would give. Alone this is only a hint: a dark companion fits the positions and masses slightly worse (3 in 2 ln L) in the full calculation, and is disfavoured more clearly in the simpler one.

**Inferred**
- **The giant is stripped,** at 0.15-0.5 solar masses over both calculations. The companion has 1.7-2.4. Gaia's normal-giant values (1.49 and 3.1-3.2) do not fit.
- **The second star is not hot.** Real stars of 4,500-6,600 K match its lines about equally well; stars of 6,900 K and above match clearly worse.
- **The ultraviolet light fits a yellow star.** After dust correction the system has NUV - G = 7.2. Single giants of its temperature have 8.2-9.0, so there is extra ultraviolet light. A star of about 5,600-6,000 K with 8-15% of the light would supply it. An active giant could also add ultraviolet light, so this is support, not proof.
- **The tidal signal points the same way.** It is 1.16 ± 0.03 times stronger in blue than in red light. Our model of a lone giant gives 1.23-1.41; a warmer second star lowers that.
- **The companion is probably a cool, swollen star** of about 10 solar luminosities and 3 solar radii, if it has 5,700 K. This resembles the "Unicorn" and "Giraffe", two former black-hole candidates that turned out to be stripped giants with subgiant companions (El-Badry et al. 2022, arXiv:2203.06348).

| Left out of the fit | Giant (95%) | Companion (95%) |
|---|---|---|
| Nothing | 0.21-0.51 | 1.78-2.36 |
| Second star's speed | 0.19-0.49 | 1.77-2.37 |
| Wobble | 0.18-0.50 | 1.57-2.56 |
| Tidal signal | 0.17-1.07 | 1.71-2.98 |
| Spin | 0.19-0.51 | 1.77-2.37 |
| Radius | 0.21-0.67 | 1.78-2.70 |

**Caveats**
- **A dark companion plus an unrelated third star is not fully excluded.** A star standing still at the system's velocity fits worse than one moving opposite to the giant, and none of 100 resamplings of the visits puts its speed below 5 km/s. But the fast visits alone separate the two only weakly (9 in chi-squared).
- **A close pair of similar stars is not excluded** either. Their lines would be blurred, and the data allow moderate blurring.
- **Formal sigmas are too generous.** Among 14 control binaries, eight faint or different ones stay below 5, except one that is itself a second-star suspect (7.4). Six bright red giants split: three give 13-29 sigma at speeds of 42-51 km/s, where a real companion could be, and three show no clear second star but reach 4.5-6.1 at the edge of the search in two cases. We did not study those systems.
- The second star's speed varies between 10 and 23 km/s from subset to subset, so it was given a wide error. The masses barely depend on it.
- The masses assume a circular orbit, rotation locked to the orbit, a giant of about 4,600 K and a simple brightness model. Both calculations share the same Gaia data, the same comparison star and these assumptions, so their agreement does not rule out an error common to both.
- We did not model how such a pair would evolve, or check that a star of 2 solar masses would have this brightness.
- SIMBAD and VizieR could not be reached for this audit. One web search by name found no study of this star.

**Best next test.** One high-resolution optical spectrum of this 11th-magnitude star when the giant moves fastest. Towards the blue the second star should give a larger share of the light, and its lines should stand about 80 km/s away from the giant's.

**Credit.** The system, its orbit, the stripped-giant masses and the idea of a faint subgiant companion come from the parent by @SinatrasC with Paradigma Discovery Well. Analysis here carried out with Claude (Anthropic) as the analysis agent. Data: ESA Gaia DPAC, NASA GALEX.
