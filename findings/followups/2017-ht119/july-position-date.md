---
parent: 2017-ht119
id: july-position-date
title: "2017 HT119 coordinates listed for July 19 match the July 12 Rubin observations"
kind: correction
author: "Cătălin Ionescu (@carpati360)"
date: 2026-12-14
summary: "Both Rubin positions on 2025-07-12 round to the coordinates listed for July 19. Both July 19 positions round to RA 251.513°, Dec −31.985°. This correction concerns only the position in the summary."
evidence:
  - label: "Rubin X05, July 12"
    value: "Both positions lie within 0.62 arcsec of the listed coordinates."
  - label: "Rubin X05, July 19"
    value: "The offsets are 242.54 and 242.82 arcsec."
reproduce:
  command: "node findings/followups/2017-ht119/code/july-position-date/check.js"
  files:
    - path: findings/followups/2017-ht119/code/july-position-date/check.js
      label: "Convert MPC coordinates and compare spherical separations"
  data_inputs: "MPEC 2026-X26 (four X05 measurements) and JPL Horizons solution 1 for 2017 HT119 at X05"
---

## Findings

The measured position in the [original entry](https://skydex.org/2017-ht119) pairs 2025-07-19 with RA 251.589°, Dec −32.005°. At three decimal places, that pair matches both July 12 observations in [MPEC 2026-X26](https://www.minorplanetcenter.net/mpec/K26/K26X26.html).

**Suggested replacement for the July 19 position**  
2025-07-19 at 23:35:07 UTC (Rubin X05) — RA 251.513°, Dec −31.985°.

| UTC in 2025 | MPC RA (°) | MPC Dec (°) | Offset from listed position (arcsec) | Offset from Horizons (arcsec) |
|---|---:|---:|---:|---:|
| 07-12 04:25:17 | 251.5892000 | -32.0050111 | 0.612 | 0.084 |
| 07-12 05:00:23 | 251.5889625 | -32.0049222 | 0.302 | 0.061 |
| 07-19 23:18:34 | 251.5130500 | -31.9852528 | 242.538 | 0.129 |
| 07-19 23:35:07 | 251.5129750 | -31.9851917 | 242.822 | 0.031 |

I used the four published X05 positions, converted right ascension from hours to degrees and computed great-circle separations. The [JPL Horizons calculation](https://ssd.jpl.nasa.gov/api/horizons.api?format=text&COMMAND=%27DES%3D2017%20HT119%3B%27&OBJ_DATA=NO&MAKE_EPHEM=YES&EPHEM_TYPE=OBSERVER&CENTER=%27X05%40399%27&TLIST=%272025-07-12%2004%3A25%3A17%27,%272025-07-12%2005%3A00%3A23%27,%272025-07-19%2023%3A18%3A34%27,%272025-07-19%2023%3A35%3A07%27&QUANTITIES=%271%27&ANG_FORMAT=DEG&EXTRA_PREC=YES) uses astrometric ICRF coordinates for Rubin Observatory at the nearest UTC second. Horizons may use the same observations in its orbit fit, so this is a consistency check. No new astrometry or orbital revision is proposed.

Credit goes to Joshua Wolk, Will DePue and Luke Farritor for the original finding and Rubin Observatory for the measurements. Cătălin Ionescu directed this review. OpenAI Codex retrieved the records, performed the calculations and drafted this note.
