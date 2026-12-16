---
parent: 2017-ht119
id: ty328-separation
title: "2004 TY328 passed within 0.4° of 2017 HT119 in four Rubin exposures"
kind: follow-up
author: "Cătălin Ionescu (@carpati360)"
date: 2026-12-16
summary: "JPL Horizons reproduces the reported 196″ separation on July 12. Four of the nine Rubin positions lie within 0.4° of the predicted asteroid position. The original search description leaves the scope of that radius unclear."
evidence:
  - label: "Smallest sampled separation"
    value: "195.60″ at Rubin on 2025-07-12 at 04:25:16.490 UTC"
  - label: "Inside 0.4°"
    value: "4 of 9 Rubin exposures and 0 of 13 archival exposures"
reproduce:
  command: "python3 findings/followups/2017-ht119/code/ty328-separation/check.py"
  files:
    - path: findings/followups/2017-ht119/code/ty328-separation/check.py
      label: "Compute great-circle separations or refresh Horizons predictions"
    - path: findings/followups/2017-ht119/code/ty328-separation/positions.csv
      label: "UTC, MPC site and both ICRF positions in degrees"
  data_inputs: "MPC astrometry from the resonance-and-archive-search follow-up and NASA/JPL Horizons solution 30 for (276958) 2004 TY328"
---

## Findings

The [original entry](https://skydex.org/2017-ht119) reports a nearest object at 196″ and says no known object was within 0.4° (1,440″). I compared each of the 22 measured positions of 2017 HT119 with the predicted position of (276958) 2004 TY328 at the same time and observatory. Four separations fall inside that radius.

| Rubin observation (UTC) | Separation |
|---|---:|
| 2025-07-11 00:29:41.250 | 363.87″ |
| 2025-07-11 00:30:20.810 | 363.62″ |
| 2025-07-12 04:25:16.490 | 195.60″ |
| 2025-07-12 05:00:22.720 | 207.18″ |

At the [closest sampled epoch](https://ssd.jpl.nasa.gov/api/horizons.api?format=text&COMMAND=276958&CENTER=X05%40399&QUANTITIES=1&ANG_FORMAT=DEG&EXTRA_PREC=YES&TLIST=%272025-07-12%2004%3A25%3A16.490%27), the separation rounds to the published 196″. By July 19 it exceeded 3,230″. The two objects followed distinct paths on the sky.

**Suggested wording**

> At four Rubin observation times on July 11–12, 2025, the predicted position of (276958) 2004 TY328 lay within 0.4° of 2017 HT119. The smallest sampled separation was 196″.

This comparison covers one named asteroid. It cannot establish which object was nearest across the entire catalogue or whether the original radius applied to a restricted search. The designation and orbital solution are unaffected.

## Reproduction

The first four CSV columns come from the [MPC observations tabulated by James Guillochon](https://github.com/macrogrants/skydex/blob/main/findings/followups/2017-ht119/code/resonance-and-archive-search/mpc_resid.csv). The last two give Horizons astrometric RA and Dec for the asteroid at T14, W84 or X05. Run the command above with Python 3.9 or later. Append `--refresh` to query Horizons again in memory. The default uses the saved predictions.

Credit goes to Joshua Wolk, Will DePue and Luke Farritor for the discovery and to CFHT, DECam and Rubin for the observations. Cătălin Ionescu directed the review. OpenAI Codex retrieved data, computed separations and drafted the note.
