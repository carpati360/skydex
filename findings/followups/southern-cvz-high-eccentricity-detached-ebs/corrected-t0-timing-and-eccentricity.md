---
parent: southern-cvz-high-eccentricity-detached-ebs
id: corrected-t0-timing-and-eccentricity
title: "Both eccentric binaries confirmed; TIC 369711521 needs a corrected T0 (11.7 d off), with refined periods and modelled eccentricities"
kind: follow-up
author: "Cătălin (@carpati360)"
date: 2026-12-15
summary: "Independent timing of 41 clean eclipses confirms both binaries. The listed T0 of TIC 369711521 matches no eclipse; the correct one is BTJD 1599.5864. Light-curve models give e = 0.577 and 0.537. No apsidal motion is detected."
reproduce:
  command: python3 findings/followups/southern-cvz-high-eccentricity-detached-ebs/code/corrected-t0-timing-and-eccentricity/audit.py
  files:
    - path: findings/followups/southern-cvz-high-eccentricity-detached-ebs/code/corrected-t0-timing-and-eccentricity/audit.py
      label: Downloads the TESS light curves, times every eclipse, fits ephemerides and a two-sphere eclipse model
    - path: findings/followups/southern-cvz-high-eccentricity-detached-ebs/code/corrected-t0-timing-and-eccentricity/eclipse_times.csv
      label: Every eclipse time, with error, depth, width and a clean / flagged / partial label
    - path: findings/followups/southern-cvz-high-eccentricity-detached-ebs/code/corrected-t0-timing-and-eccentricity/results.json
      label: Ephemerides and model parameters with uncertainties
  data_inputs: "MAST: QLP light curves of TIC 369711521 (10 sectors) and TIC 349268681 (S13, S32); TGLC light curves of TIC 349268681 (S1, S3-S11); Gaia DR3 gaia_source, Gaia DR4 vari_classifier_result"
images:
  figure: findings/followups/southern-cvz-high-eccentricity-detached-ebs/assets/corrected-t0-timing-and-eccentricity/figure.webp
  figure_caption: "Folded primary and secondary eclipses with the best two-sphere model (lines), and timing residuals from a linear ephemeris fitted separately to each eclipse type. Top: TIC 369711521. Bottom: TIC 349268681."
coords:
  ra_deg: 127.473218
  dec_deg: -84.311724
evidence:
  - label: T0 correction
    value: "TIC 369711521: BTJD 1599.58635, not 1338.15 (0.386 cycle, 11.72 d from the nearest primary)"
  - label: TIC 369711521
    value: "P = 30.350227 ± 0.000003 d; e = 0.577; omega = 141.4 deg"
  - label: TIC 349268681
    value: "P = 18.285528 ± 0.000016 d; e = 0.537; omega = 38.6 deg"
  - label: Apsidal motion
    value: "None detected: P_sec - P_pri = -0.9 ± 0.7 s and -2.4 ± 1.9 s"
---

## Findings

**Measured**
- **Both binaries are real.** Every primary and secondary eclipse expected in usable data is present. For TIC 349268681 this also holds in TGLC, a pipeline the parent did not use, including sector 3, for which MAST has no QLP file.
- **Correction: T0 of TIC 369711521.** `targets_summary.csv` lists T0 = BTJD 1338.15. With the parent's period, that predicts primaries 0.386 cycle (11.72 d) away from the observed ones, and it matches no secondary either. The parent's period, secondary phase and eclipse counts are unaffected, so this looks like a table error. Its T0 for TIC 349268681 is correct to 0.5 min.
- **Refined ephemerides** (BTJD = BJD_TDB - 2457000), from eclipses in unflagged data only:

| Star | Eclipse | N | T0 (BTJD) | Period (d) | rms |
|---|---|---|---|---|---|
| TIC 369711521 | primary | 8 | 1599.58635 ± 0.00011 | 30.350227 ± 0.000003 | 0.23 min |
| TIC 369711521 | secondary | 7 | 1605.79775 ± 0.00031 | 30.350217 ± 0.000008 | 0.84 min |
| TIC 349268681 | primary | 13 | 1327.60324 ± 0.00018 | 18.285528 ± 0.000016 | 0.37 min |
| TIC 349268681 | secondary | 13 | 1341.75306 ± 0.00019 | 18.285500 ± 0.000015 | 0.50 min |

- **No apsidal motion or timing drift seen.** Primary and secondary periods agree to 1.2 and 1.3 sigma, over baselines of up to 74 and 46 orbits.

**Inferred**
- **Eccentricity from a light-curve model.** Two limb-darkened spheres on a Kepler orbit were fitted to the clean eclipses. Errors come from resampling whole eclipses while varying the limb darkening.

| Star | e cos w | e sin w | e | omega | Parent e_est |
|---|---|---|---|---|---|
| TIC 369711521 | -0.4510 ± 0.0005 | 0.360 ± 0.003 | 0.577 ± 0.002 | 141.4 ± 0.3 deg | 0.588 |
| TIC 349268681 | 0.4196 ± 0.0007 | 0.335 ± 0.004 | 0.537 ± 0.002 | 38.6 ± 0.4 deg | 0.559 |

- **The parent's |e cos w| is slightly high.** It uses pi/2 × (phase - 0.5), which is a small-e approximation. The model gives 0.451 and 0.420, against the parent's 0.464 and 0.430.
- **The lower limit on e is higher than stated.** For an edge-on orbit, the exact relation between eclipse spacing and e gives e ≥ 0.483 and e ≥ 0.445, independent of the eclipse durations.

**Next primary eclipses (BJD_TDB)**
- TIC 369711521: 2461391.8072, 2461422.1574, 2461452.5076
- TIC 349268681: 2461399.5719, 2461417.8574

**Caveats**
- The quoted errors on e are statistical. They do not include effects the model leaves out, such as spots, reflection and star shape. An uncertainty nearer 0.01 is a safer working value.
- The radius ratio and impact parameter are poorly constrained, and no masses can be derived without radial velocities.
- TGLC depths for TIC 349268681 vary between sectors: 0.45-0.49 in most, but about 0.61 in S5 and S7. Those two sectors were used for timing and left out of the model. A per-sector depth scale was fitted for the rest.
- Eclipses in quality-flagged data are listed in `eclipse_times.csv` but not used in any fit.
- The 33 later full-frame-image sectors of TIC 349268681 (S27-S98) that the parent lists as unextracted were not extracted here either. They remain the best test for slow apsidal motion or a third body.
- Catalogue re-check: neither star is in VSX (within 2 arcmin) or the Villanova TESS EB catalogue. SIMBAD was not re-checked.

**Credit.** Analysis carried out with Claude (Anthropic) as the analysis agent. Data: NASA TESS, MIT QLP, TGLC, MAST, ESA Gaia DPAC. Original discovery: @SinatrasC, with Paradigma Discovery Well.
