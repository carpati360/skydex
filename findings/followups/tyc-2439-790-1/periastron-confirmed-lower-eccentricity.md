---
parent: tyc-2439-790-1
id: periastron-confirmed-lower-eccentricity
title: "Close passage confirmed: the rest of the data predicts the +49 km/s spike; e = 0.90 fits with no extra light needed"
kind: follow-up
author: "Cătălin (@carpati360)"
date: 2026-12-15
summary: "The parent's orbit leans on one velocity. Gaia positions alone put closest approach within a day of it, and a fit without it predicts 39 (32-46) km/s against 49.3 measured. A joint fit gives e = 0.900 ± 0.013 with a dark 0.42 solar-mass companion."
reproduce:
  command: python3 findings/followups/tyc-2439-790-1/code/periastron-confirmed-lower-eccentricity/audit.py
  files:
    - path: findings/followups/tyc-2439-790-1/code/periastron-confirmed-lower-eccentricity/audit.py
      label: Downloads the Gaia DR4 epoch data and samples four orbit fits (about 20 minutes on two cores)
    - path: findings/followups/tyc-2439-790-1/code/periastron-confirmed-lower-eccentricity/results.json
      label: All fitted values with 68% and 95% ranges
    - path: findings/followups/tyc-2439-790-1/code/periastron-confirmed-lower-eccentricity/velocities.csv
      label: The 28 Gaia velocities with line broadening
  data_inputs: "Gaia DR4 EPOCH_ASTROMETRY and EPOCH_PARAMETERS_RVS_SINGLE of source 938460494596462336 (ESA DataLink). Parallax and star mass range taken from the parent."
images:
  figure: findings/followups/tyc-2439-790-1/assets/periastron-confirmed-lower-eccentricity/figure.webp
  figure_caption: "Left: date of closest approach from positions only, with the date of the +49 km/s reading. Middle: velocities predicted without that reading, and the reading itself. Right: eccentricity from each fit."
coords:
  ra_deg: 101.004421
  dec_deg: 33.159136
evidence:
  - label: Date from positions alone
    value: "Closest approach at day 133.2 (130.9-137.0) from J2017.5; the +49 km/s reading was taken on day 133.8"
  - label: Prediction with that reading left out
    value: "39 km/s (68%: 32-46; 95%: 27-51); measured 49.3; normal level about 20"
  - label: Eccentricity
    value: "Joint fit 0.900 ± 0.013 (95%: 0.875-0.927); positions alone 0.79 (95%: 0.42-0.98)"
  - label: Companion if dark
    value: "0.42 ± 0.02 solar masses; orbit size from positions and velocities agrees"
  - label: Next well-placed close passages
    value: "2028-03-24 and 2028-12-19, each ± 6-7 d"
---

## Findings

**Measured**
- **The binary is real.** An independent fit to 62 raw Gaia DR4 transits lowers chi2 from 1268 to 73 with an orbit of 270.0 ± 0.7 d.
- **The +49 km/s reading is a real close passage, not a glitch.** The parent rightly lists it as the main weakness, since only one of 28 velocities catches the spike. Two tests support it:
  1. *Date.* Positions alone, with no velocities, put closest approach at day 133.2 (130.9-137.0) from J2017.5. The reading was taken on day 133.8. The orbit repeats every 270 d, so a match this close by chance is unlikely.
  2. *Size.* With the reading removed, positions and the other 27 velocities predict 39 km/s on that date (68%: 32-46). The measured 49.3 is about 1.5 sigma higher. In 99.5% of the samples the prediction is above 25 km/s, well clear of the usual level near 20.

**Inferred**
- **A less extreme orbit fits well: e = 0.900 ± 0.013.** Here one orbit has to explain both data sets, with the velocity amplitude set by the size of the position orbit. The parent's 0.939 is outside the 95% range (0.875-0.927).
- **The size mismatch goes away.** The parent's best fit needs the position orbit to be only 0.41 of the size implied by the velocities, which would require a fairly bright companion. At e = 0.90 the two sizes agree with a dark or very faint companion. Leaving the light share free improves the fit by only 1.5 in log-likelihood, so the data do not call for it.
- **The companion is about 0.42 solar masses if dark,** which agrees with the parent's 0.45 and narrows its long upper tail. A red dwarf or a white dwarf both fit.

| Fit | e (68%) | e (95%) |
|---|---|---|
| Positions only | 0.60-0.91 | 0.42-0.98 |
| Positions and velocities, dark companion | 0.887-0.913 | 0.875-0.927 |
| Same, without the +49 km/s reading | 0.874-0.911 | 0.853-0.927 |
| Positions and velocities, light share free | 0.891-0.928 | 0.876-0.944 |

**Caveats**
- The parent's e = 0.939 is disfavoured, not ruled out. If the companion does add light, it sits just inside the 95% range.
- The key spectrum is unusual. Gaia gives a line broadening of 23.6 ± 5.5 km/s, against a median of 5.8 and a maximum of 12.8 in the other visits. It is also one of four visits with a non-zero `outlier_status`. Broad lines at closest approach could mean that the companion's lines are separating from the star's, which would support a brighter companion. One spectrum cannot settle this.
- The prediction test assumes a dark companion.
- The exact peak velocity is still sampled only once.
- Parallax (2.71 mas) and stellar mass (1.30-1.56) were taken from the parent, and their errors are not all included.

**Best next test.** A few spectra in the days around closest approach would measure the spike and show whether the lines split. Predicted dates are 2027-06-28 (the star is near the Sun), 2028-03-24 and 2028-12-19, each uncertain by about 6 d. One or two spectra in the weeks before would help narrow the date.

**Credit.** Analysis carried out with Claude (Anthropic) as the analysis agent. Data: ESA Gaia DPAC. Original discovery: Nikhil Vinay Sharma (@nnnvs).
