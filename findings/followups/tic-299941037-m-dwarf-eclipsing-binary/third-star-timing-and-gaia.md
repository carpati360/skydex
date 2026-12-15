---
parent: tic-299941037-m-dwarf-eclipsing-binary
id: third-star-timing-and-gaia
title: "A probable third star: eclipses drift off schedule over 7 years and Gaia DR4 sees an extended source along one axis"
kind: follow-up
author: "Cătălin (@carpati360)"
date: 2026-12-15
summary: "38 TESS sectors show both eclipses following the same curve, not a constant period. Gaia DR4 (RUWE 10.9, scan-dependent position errors) and excess brightness also point to a third star. The parent's T0 is about 97 s early."
reproduce:
  command: python3 findings/followups/tic-299941037-m-dwarf-eclipsing-binary/code/third-star-timing-and-gaia/audit.py
  files:
    - path: findings/followups/tic-299941037-m-dwarf-eclipsing-binary/code/third-star-timing-and-gaia/audit.py
      label: Downloads TESS and Gaia data, measures eclipse offsets, tests for curvature, checks Gaia (add --control for the clock test)
    - path: findings/followups/tic-299941037-m-dwarf-eclipsing-binary/code/third-star-timing-and-gaia/parent_timing_test.py
      label: Runs the parent's timing function on synthetic data with known shifts
    - path: findings/followups/tic-299941037-m-dwarf-eclipsing-binary/code/third-star-timing-and-gaia/eclipse_offsets.csv
      label: Eclipse time offset per sector, pipeline and eclipse type
    - path: findings/followups/tic-299941037-m-dwarf-eclipsing-binary/code/third-star-timing-and-gaia/results.json
      label: Fit results
    - path: findings/followups/tic-299941037-m-dwarf-eclipsing-binary/code/third-star-timing-and-gaia/control_output.txt
      label: Clock test on WASP-62 b, WASP-100 b and WASP-126 b
  data_inputs: "MAST: QLP and TESS-SPOC full-frame-image light curves, sectors 1-98; ESA Gaia DR3 and DR4 gaia_source, Gaia DR4 EPOCH_ASTROMETRY"
images:
  figure: findings/followups/tic-299941037-m-dwarf-eclipsing-binary/assets/third-star-timing-and-gaia/figure.webp
  figure_caption: "Left: eclipse times minus the best constant period, per TESS sector. Right: residuals of Gaia DR4 positions from a single-star model, split by scan direction."
coords:
  ra_deg: 106.364804
  dec_deg: -67.155548
evidence:
  - label: Eclipse timing
    value: "38 sectors, 2018-2025: constant period chi2 701 (36 dof), one curvature term 74 (35 dof)"
  - label: Period change
    value: "-83 ± 5 ms per year on average; the same sense in primary and secondary eclipses"
  - label: Gaia DR4
    value: "RUWE 10.9 (4.3 in DR3); position residuals 4.3 mas on east-west scans, 0.17 mas on north-south scans"
  - label: Brightness
    value: "1.38 mag (3.6x) above the median red dwarf of the same colour; two equal stars give at most 2x"
  - label: Clock control
    value: "Three hot Jupiters in the same field: no comparable curvature (-10 ± 4, +6 ± 6, 0 ± 6 s against -43 ± 3 s)"
---

## Findings

**Measured**
- **The eclipsing binary is confirmed** in full-frame-image data the parent did not use, including 26 further sectors from 2018-19 and 2023-25, in two pipelines (QLP and TESS-SPOC).
- **The period is not constant.** With one offset per sector, a constant period gives chi2 = 701 for 36 degrees of freedom. Adding curvature gives 74, and a cubic term 49. Relative to a constant period, the eclipses run from about 40 s early in 2018 to 35 s late in 2022-23 and 60 s early at the end of 2025.
- **The curve is not specific to one data set.** It appears separately in primaries, secondaries, QLP, TESS-SPOC, and with the 30-minute data left out.
- **It is not a TESS clock effect.** The same code on WASP-62 b, WASP-100 b and WASP-126 b leaves mean offsets of at most 9 s in any group of sectors. The two pipelines' time stamps differ by a steady 2 s.
- **Gaia DR4 does not see a single point source.** RUWE is 10.9. Residuals from a single-star model stay at 0.17-0.30 mas rms on scans near north-south, but grow from 0.73 to 4.31 mas on scans nearer east-west (before and after BTJD 900). The image-shape amplitude `ipd_gof_harmonic_amplitude` rises from 0.015 (DR3) to 2.59 (DR4).
- **The system is too bright for two stars.** M_G = 8.92, against a median of 10.30 for 614 red dwarfs within 50 pc of the same colour. Only 0.8% of them are this bright.

**Inferred**
- **A third star is the simplest single explanation.** A companion about 0.1-0.3 arcsec away, roughly east-west, would blur the Gaia image along that axis, add the extra light, and shift the eclipse times through light travel time.
- **The sizes agree.** The curvature corresponds to a line-of-sight acceleration of 3.5e-6 m/s2. A companion of 0.37 solar masses can produce that only within about 25 au (0.34 arcsec at 75 pc).
- **An unrelated background star is less likely.** The target moves 27 mas/yr almost due south, so a fixed background star would mainly change its north-south separation.
- **The outer orbit is not determined.** Circular orbits shorter than about 8 years fit clearly worse. Longer ones all fit about equally well.

**Corrections to the parent**
- **T0.** The true primary minimum falls about 97 s (0.0011 d) after the published BJD 2459334.966938, whose quoted error is 2 s. The code fits each eclipse against a template folded on the starting T0, so an error in that starting value is never seen. On synthetic data with a 100 s shift, it reports a shift of under 2 s.
- **Secondary phase.** The published offset of +0.05 ± 0.03 min has the same problem: synthetic offsets of 20 s and -80 s both come back as about +1 s. Measured directly, the secondary arrives 15 ± 2 s after phase 0.5. The orbit is still very nearly circular, and starspots could cause an offset this small.
- **Period.** A single period of 2.63666764 ± 0.00000009 d describes only the average over the parent's sectors. Use a curved ephemeris for predictions.

**Caveats**
- The third star is a candidate. It has not been imaged, and neither the Gaia nor the timing signal alone proves it.
- Magnetic activity can also change the period of a close red-dwarf pair. It would not explain the Gaia signal or the extra light, but it could contribute to the timing.
- Starspots move individual eclipses by several seconds. The curvature in primaries (-37 ± 3 s) and secondaries (-48 ± 2 s) differs by more than the formal errors, so those errors are too small.
- The excess brightness assumes ordinary age and metallicity. A young or metal-rich star would also be brighter.
- The 0.1-0.3 arcsec separation is an estimate from how Gaia behaves with close pairs, not a fit.
- The published 2-minute light curves could not be downloaded for this check, so the T0 result comes from full-frame-image data.
- Not listed in VSX or the Villanova TESS EB catalogue. SIMBAD could not be reached.

**Best next test.** Speckle or adaptive-optics imaging would show a companion at this separation directly.

**Credit.** Analysis carried out with Claude (Anthropic) as the analysis agent. Data: NASA TESS, MIT QLP, TESS-SPOC, MAST, ESA Gaia DPAC. Original discovery: Jeremy (@jeremyphilemon).
