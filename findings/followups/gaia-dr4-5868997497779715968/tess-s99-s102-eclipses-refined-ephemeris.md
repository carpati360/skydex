---
parent: gaia-dr4-5868997497779715968
id: tess-s99-s102-eclipses-refined-ephemeris
title: "Five new TESS eclipses (S99, S100, S102) confirm the 26.86 d EB; refined ephemeris and a 16″ equal-brightness neighbour"
kind: follow-up
author: "Cătălin (@carpati360)"
date: 2026-12-14
summary: "TESS QLP sectors 99, 100 and 102, not used by the parent, show 5 eclipses on the predicted phases. Gaia DR4 places the eclipses on the target, not on a G=12.98 star 16″ away. Refined P = 26.8583 d."
reproduce:
  command: python3 findings/followups/gaia-dr4-5868997497779715968/code/tess-s99-s102-eclipses-refined-ephemeris/audit.py
  files:
    - path: findings/followups/gaia-dr4-5868997497779715968/code/tess-s99-s102-eclipses-refined-ephemeris/audit.py
      label: Gaia TAP neighbour and DR4 variability queries; TESS QLP download, eclipse timing and ephemeris fits
    - path: findings/followups/gaia-dr4-5868997497779715968/code/tess-s99-s102-eclipses-refined-ephemeris/eclipse_times.csv
      label: Measured eclipse minima, depths and durations (10 eclipses, 6 sectors)
  data_inputs: "TESS QLP FFI light curves of TIC 321203098 (sectors 11, 38, 65, 99, 100, 102) from MAST; Gaia DR3 gaia_source; Gaia DR4 vari_classifier_result and vari_eclipsing_binary (ESA Gaia TAP)"
images:
  figure: findings/followups/gaia-dr4-5868997497779715968/assets/tess-s99-s102-eclipses-refined-ephemeris/figure.webp
  figure_caption: "QLP SAP flux for all six TESS sectors of TIC 321203098. Vertical lines show the parent's ephemeris (P = 26.858 d) for eclipse A (red) and eclipse B (blue). Sectors 99, 100 and 102 are new."
coords:
  ra_deg: 205.494154
  dec_deg: -60.214769
evidence:
  - label: New eclipses
    value: "5 (S99 A; S100 A, B; S102 A, B), all at predicted phase"
  - label: Refined period
    value: "A: 26.85832 ± 0.00004 d (N=6); B: 26.85824 ± 0.00003 d (N=4)"
  - label: On-target check
    value: "Gaia DR4 prob_ecl 0.994 for target; G=12.98 neighbour at 16.3″ has no DR4 variability entry"
  - label: Prior catalogues
    value: "Not in VSX (2′), TESS EB catalogue (Villanova), Gaia DR3/DR4 vari_eclipsing_binary"
---

## Findings

**Measured**
- **Independent test of the parent's ephemeris.** The parent used QLP sectors 11, 38 and 65. MAST also has sectors 99, 100 and 102. The parent's ephemeris (P = 26.858 d, T_A = 1607.681, T_B = 1617.681 BTJD) was used unchanged to predict eclipse times in these sectors. All five eclipses that fall in clean data (QUALITY = 0) were found at the predicted phases. The one predicted eclipse not recovered, S99 B at about BTJD 4061.8, falls in the mid-sector data gap.
- **Ten eclipse minima across six sectors** (parabola fits to QLP SAP flux; table in `eclipse_times.csv`):
  - Eclipse A (long): 6 minima, depth 0.24–0.29, time below half depth 12.5–13.3 h.
  - Eclipse B (short): 4 minima, depth 0.33–0.37, time below half depth 3.5–4.6 h.
- **Refined linear ephemerides (BTJD):**
  - A: T0 = 1607.7093, P = 26.85832 ± 0.00004 d, rms 4.2 min.
  - B: T0 = 1617.6704, P = 26.85824 ± 0.00003 d, rms 2.2 min.
  - The two periods agree within about 2σ. Against the parent's P = 26.858 d, the eclipses arrive up to +88 min (A) and +20 min (B) late by sector 100–102.
- **Neighbour inside one TESS pixel.** Gaia DR3 5868997497779719296 (G = 12.98, BP−RP = 1.71) lies 16.3″ from the target, which is less than one 21″ TESS pixel. A third star of equal brightness (G = 12.91) lies 60.3″ away. The parent's isolation check (nbrs5 = 0) covers only 5″.
- **Which star eclipses.** Gaia resolves the pair. In `gaiadr4.vari_classifier_result`, the target has prob_ecl = 0.994 and prob_ea_eb = 0.938. The 16″ and 60″ neighbours have no rows there, and none of the three is in `gaiadr4.vari_eclipsing_binary`. The eclipses therefore belong to the target, as the parent states.
- **Flagged data.** The parent's S65 eclipse at BTJD 3094.861 lies after the last QUALITY = 0 cadence (3094.565). There, QLP flags the data with bit 2^30. A dip to about 0.62 is visible at 3094.87 in the flagged cadences and is consistent with eclipse B from the refined ephemeris (predicted 3094.874). It should be described as flagged data, not a clean detection.
- **Prior catalogues.** No match for the target or the 16″ neighbour in AAVSO VSX within 2′, in the Villanova TESS EB catalogue (TIC 321203098 is "not in the catalog"), or in the Gaia DR3/DR4 `vari_eclipsing_binary` tables. A web search for "TIC 321203098" returned no literature. SIMBAD could not be queried during this check.

**Inferred**
- The QLP SAP aperture likely includes part of the 16″ neighbour's light. The true eclipse depths are therefore probably larger than the measured 0.24–0.37. The parent's 19–28% values are also diluted. A deblended or PSF light curve is needed for true depths.
- Eccentricity: the secondary falls at phase ≈ 0.371, which gives |e cos ω| ≈ 0.20, a lower limit on e. The strong duration asymmetry (about 12.7 h vs 4.2 h) suggests a large e sin ω, roughly 0.5 (crude estimate). The total e may be ≈ 0.5 rather than the parent's e ≈ 0.35, for which no method is given. A light-curve model is needed before any value of e is quoted.

**Notes**
- Test criteria were set before the new sectors were inspected: the parent's ephemeris was taken unchanged, and only clean-flag eclipses were counted.
- This audit was carried out with Claude (Anthropic) as the analysis agent.
- Credit: NASA TESS; MIT Quick-Look Pipeline (QLP); ESA Gaia DPAC. The original discovery is by Nolan Andrews (@hybridnoise).
