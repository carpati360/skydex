---
parent: gaia-dr4-3158024448422975104-k5v-compact-remnant
id: catalogue-check-and-periastron-uncertainty
title: "Gaia DR4 3158024448422975104: 1.1 Msun companion confirmed; 2027 periastron uncertain by ±5 days"
kind: follow-up
author: "Cătălin (@carpati360)"
date: 2026-12-20
summary: "The catalogue orbit's full covariance gives M2 = 1.11 Msun (1.06-1.16; below 1.0 Msun in <1% of draws). The 2027 periastron is Feb 18 ± 4.9 d, not a 0.6-day window, and 2K1 is 13.1 km/s (10.4-15.7), not 13.0-13.7, because i = 15.7 ± 3.2 deg."
reproduce:
  command: python3 findings/followups/gaia-dr4-3158024448422975104-k5v-compact-remnant/code/catalogue-check-and-periastron-uncertainty/audit.py data
  files:
    - path: findings/followups/gaia-dr4-3158024448422975104-k5v-compact-remnant/code/catalogue-check-and-periastron-uncertainty/audit.py
      label: Runs every step from public Gaia DR4 data (about 1 minute; needs numpy, pandas, astropy)
    - path: findings/followups/gaia-dr4-3158024448422975104-k5v-compact-remnant/code/catalogue-check-and-periastron-uncertainty/results.json
      label: Numbers from audit.py
    - path: findings/followups/gaia-dr4-3158024448422975104-k5v-compact-remnant/code/catalogue-check-and-periastron-uncertainty/check.py
      label: Second check by plain error propagation (run after audit.py with the same data folder)
    - path: findings/followups/gaia-dr4-3158024448422975104-k5v-compact-remnant/code/catalogue-check-and-periastron-uncertainty/check_results.json
      label: Numbers from check.py
    - path: findings/followups/gaia-dr4-3158024448422975104-k5v-compact-remnant/code/catalogue-check-and-periastron-uncertainty/figure.py
      label: Draws the figure from results.json
  data_inputs: "Gaia DR4 gaia_source, nss_two_body_orbit_supp (with its correlation vector), nss_masses_supp, ap_xp, spurious_signal and EPOCH_PARAMETERS_RVS_SINGLE for Gaia DR4 3158024448422975104; flag counts over all Orbital solutions in nss_two_body_orbit and nss_two_body_orbit_supp"
images:
  figure: findings/followups/gaia-dr4-3158024448422975104-k5v-compact-remnant/assets/catalogue-check-and-periastron-uncertainty/figure.webp
  figure_caption: "a: companion mass from 200,000 draws of the catalogue orbit's 12-parameter covariance (parallax corrected by DR4's tentative bias, primary 0.68 ± 0.03 Msun), with Gaia's nss_masses_supp value and the parent's value; bars are 16-84 percentiles (parent: its quoted range). b: radial velocity about the systemic velocity from November 2026 to May 2027 for the two astrometric branches (omega and omega + 180 deg), median and 16-84 percentile band; grey, the 16-84 percentile range of the periastron date; black, the parent's 0.6-day window."
coords:
  ra_deg: 105.691916
  dec_deg: 9.943635
evidence:
  - label: Companion mass from the catalogue covariance
    value: "1.11 Msun (16-84%: 1.06-1.16; 2.3-97.7%: 1.02-1.21) for M1 = 0.68; 1.15 for FLAME's 0.73; 1.16 with the uncorrected parallax; below 1.0 Msun in 0.9% of draws"
  - label: Independent period from Gaia's astrometry periodogram
    value: "676 d (spurious_signal astro_circ_freq, false-alarm probability 10^-39); scan-angle ampl35/error = 2.2 (Gaia's warning level is 5)"
  - label: How common the solution's flag value is
    value: "Same value (bits 49, 54, 55) on 1,144,394 of 3,411,353 main-table Orbital solutions and 9,381 of 14,406 supplementary ones"
  - label: 2027 periastron date
    value: "2027-02-18 00:32 UTC ± 4.9 d (16-84%: Feb 13-23; 2.3-97.7%: Feb 8-28); parent: JD 2461454.5-2461455.1"
  - label: Radial-velocity swing 2 K1
    value: "13.1 km/s (16-84%: 10.4-15.7; 2.3-97.7%: 7.8-18.3), from sin i = 0.27 ± 0.05; parent: 13.0-13.7 km/s"
---

## Findings

Original finding by River Baig (@AlchemistChaos), who found this K5V dwarf with an unseen 1.1 Msun partner in Gaia DR4's supplementary orbit table. This follow-up checks the result from the published catalogue values alone, with their full covariance, and works out how precisely the decisive 2027 observation can be timed.

**What holds up**
- **The companion's mass.** We drew 200,000 times from the full 12-parameter covariance of the catalogue Orbital solution. With the parallax corrected by DR4's tentative bias (2.464 mas) and a 0.68 ± 0.03 Msun primary (LAMOST), the companion has 1.11 Msun (16-84%: 1.06-1.16; 2.3-97.7%: 1.02-1.21). Only 0.9% of draws fall below 1.0 Msun. With FLAME's 0.73 Msun primary it is 1.15 Msun, and with the uncorrected parallax 1.16 Msun. This matches Gaia's own nss_masses_supp value (1.115, 1.080-1.151) and the parent's 1.13. A plain error propagation (check.py) gives 1.109 ± 0.044 Msun.
- **The orbit is not a scan-pattern artefact.** Gaia's own periodogram of the astrometry, in the spurious_signal table, peaks at 676 days with a false-alarm probability of 10^-39, close to the orbit's 685.9 days. The scan-angle amplitude ampl35/error is 2.2, below the level of 5 that the DR4 team uses to flag spurious short-period orbits.

**What needs a correction**
- **The flag value is not a warning.** The parent describes the solution as relegated to the supplementary table with flags = 0xc2000000000000. That exact value (bits 49, 54 and 55) is carried by 1,144,394 of the 3,411,353 Orbital solutions in the main nss_two_body_orbit table (34%) and by 9,381 of the 14,406 supplementary ones. The DR4 astrometric-orbit paper (arXiv:2612.02820) explains the supplementary tables as a rerun with the intended observation filters, published where the main table has no solution of the same type. The supplementary table is therefore not a list of rejected orbits.
- **The 2027 periastron is uncertain by about 5 days, not 0.6 days.** Five orbits after the reference epoch, the catalogue errors on the period (0.78 d) and the periastron time (1.72 d, correlation +0.47) add up to ± 4.9 days. The periastron falls on 2027-02-18 00:32 UTC, with a 16-84% range of 13-23 February and a 2.3-97.7% range of 8-28 February. The parent's window (JD 2461454.5-2461455.1) has the right centre but is about 15 times too narrow.
- **The velocity swing is uncertain by about 20%.** The orbit is seen nearly face-on (i = 15.7 ± 3.2 deg), so sin i = 0.27 ± 0.05. The full swing 2 K1 is 13.1 km/s (16-84%: 10.4-15.7; 2.3-97.7%: 7.8-18.3), not 13.0-13.7 km/s. If the parent's own epoch-level fit gives a tighter inclination, those errors should be quoted. The 15.4-16.2 deg range on the page looks like the spread between fits.

**What this means for the 2027 observations**
- Spectra taken a few weeks on either side of periastron settle the sign question even if periastron falls a week early or late. Between 19 January and 20 March 2027 the velocity changes by -12.2 km/s (16-84%: -14.6 to -9.7) on one astrometric branch and by +12.2 km/s on the other (panel b).
- **Absolute velocities disagree between surveys.** Gaia's combined RVS velocity is 71.9 ± 2.9 km/s from 36 transits. Averaged over the RVS transit times, the orbit shifts that by less than 1 km/s, so the systemic velocity is 71.3 or 72.5 km/s depending on the branch. The two LAMOST values quoted by the parent (61.4 and 61.6 km/s) are about 10 km/s lower. The orbit cannot pull the star that far below its systemic velocity at two epochs about six years apart, unless both fell close to periastron. The difference is more likely a zero-point offset between the two instruments. Observers should look for the change in velocity between epochs, not for a particular absolute value.

**Not tested here**
- Whether the companion is one massive white dwarf, a white dwarf with an M dwarf, or a neutron star. MAST lists no GALEX, Swift or HST ultraviolet observation of the field, so a hot white dwarf could not be looked for.
- The raw epoch astrometry. This check uses only the published solution and its covariance; the parent's epoch-level refit is not repeated.
