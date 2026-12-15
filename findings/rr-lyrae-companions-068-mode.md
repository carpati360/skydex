---
id: rr-lyrae-companions-068-mode
name: TYC 3135-673-1 and J2134+6910
batch_count: 2
short_description: Two pulsating RR Lyrae stars with unseen companions share an unexplained extra pulsation
claim: Two first-overtone RR Lyrae stars with Gaia DR4 astrometric orbits, recovered in a search of 451 bright nearby targets with rules fixed beforehand, both carry the unexplained 0.68 extra pulsation, which 11 of 138 comparable stars show; a link between that pulsation and companions is a candidate, not established.
claim_type: confirmation
kind: RR Lyrae binaries
moving: false
discoverer: Cătălin (@carpati360)
discovered_date: '2026-12-15'
viewer: data-plot
images:
  cutout: null
  fov_arcsec: 60
  survey: dss2
  figure: findings/assets/rr-lyrae-companions-068-mode/figure.webp
  figure_caption: 'Left: Gaia velocities of TYC 3135-673-1 against the orbit predicted from its positions (one fitted scale, 0.72). Middle: TESS signal left after removing the main pulsation; both companion stars peak in the 0.68 band. Right: 138 first-overtone stars; both stars with companions have the 0.68 signal, the other nine stars with it show no orbit.'
coords:
  ra_deg: 294.9625559815615
  dec_deg: 38.352159195661805
  epoch_mjd: null
identifiers:
- Gaia DR4 2052128918706818944
- TYC 3135-673-1
- TIC 138887802
- KIC 3249756
- Gaia DR4 2223973442129066112
- WISE J213404.30+691022.8
- TIC 321913004
summary_rows:
- label: TYC 3135-673-1 orbit
  value: about 2,700 d, e = 0.40
  dim: 2,430-3,000 d; Gaia DR4 2,853 ± 400 d
- label: J2134+6910 orbit
  value: about 1,840 d, e = 0.40
  dim: 1,796-1,897 d; Gaia DR4 1,877 ± 84 d
- label: Companion masses
  value: about 0.4 and 0.3 Msun
  dim: if dark and the pulsator is 0.65 Msun
- label: 0.68 signal
  value: both stars; 11 of 138 overall
  dim: chance of both 0.6%, post hoc
- label: Companion rate
  value: 0.5%, below 1.5% (95%)
  dim: M2 >= 0.4 Msun, 500-4,000 d, 445 stars
viewer_data:
  plot:
    mode: scatter
    title: Orbit signal against extra-pulsation signal, 138 first-overtone RR Lyrae
    x_label: Orbit signal F (detection limit 60.4)
    y_label: 0.68 signal strength S
    x_log: true
    series:
    - label: No 0.68 signal
      color: '#9a9a9a'
      style: points
      points:
      - - 2.02
        - 4.02
      - - 5.54
        - 1.64
      - - 2.71
        - 2.08
      - - 7.34
        - 2.79
      - - 4.36
        - 1.14
      - - 2.4
        - 0.8
      - - 2.35
        - 1.27
      - - 3.27
        - 1.26
      - - 3.38
        - 0.92
      - - 3.23
        - 0.87
      - - 4.46
        - 1.39
      - - 2.61
        - 1.43
      - - 4.08
        - 0.97
      - - 2.75
        - 1.16
      - - 4.0
        - 2.36
      - - 2.69
        - 1.45
      - - 2.61
        - 2.26
      - - 4.3
        - 0.95
      - - 2.31
        - 0.74
      - - 1.81
        - 1.26
      - - 2.8
        - 1.65
      - - 3.44
        - 4.29
      - - 2.45
        - 1.02
      - - 3.49
        - 1.22
      - - 4.11
        - 1.4
      - - 2.23
        - 1.03
      - - 2.35
        - 1.1
      - - 3.37
        - 1.76
      - - 2.58
        - 1.1
      - - 4.31
        - 0.72
      - - 3.58
        - 1.3
      - - 2.72
        - 3.17
      - - 2.11
        - 0.73
      - - 1.56
        - 2.63
      - - 2.88
        - 1.63
      - - 3.38
        - 0.63
      - - 3.51
        - 3.3
      - - 2.41
        - 1.86
      - - 1.86
        - 1.11
      - - 4.74
        - 1.83
      - - 4.11
        - 1.05
      - - 3.34
        - 3.95
      - - 2.53
        - 2.06
      - - 2.01
        - 4.4
      - - 4.38
        - 0.95
      - - 2.52
        - 1.57
      - - 3.55
        - 1.36
      - - 3.33
        - 1.2
      - - 3.73
        - 2.82
      - - 2.09
        - 2.39
      - - 3.48
        - 1.47
      - - 4.67
        - 1.8
      - - 2.37
        - 1.36
      - - 3.68
        - 1.64
      - - 1.31
        - 1.39
      - - 2.21
        - 1.6
      - - 4.76
        - 1.63
      - - 1.44
        - 0.81
      - - 4.01
        - 0.84
      - - 2.97
        - 0.76
      - - 2.93
        - 1.93
      - - 8.67
        - 1.26
      - - 3.51
        - 1.39
      - - 83.88
        - 3.13
      - - 3.69
        - 1.18
      - - 3.06
        - 0.73
      - - 1.82
        - 3.74
      - - 2.8
        - 1.4
      - - 2.73
        - 0.86
      - - 4.01
        - 1.56
      - - 2.44
        - 1.46
      - - 3.47
        - 2.05
      - - 3.7
        - 1.18
      - - 3.29
        - 0.75
      - - 2.68
        - 0.87
      - - 5.02
        - 0.85
      - - 2.83
        - 0.74
      - - 1.92
        - 1.33
      - - 2.51
        - 1.03
      - - 4.62
        - 1.12
      - - 2.19
        - 1.07
      - - 2.43
        - 1.02
      - - 4.39
        - 1.38
      - - 1.52
        - 1.06
      - - 6.66
        - 1.3
      - - 2.21
        - 1.28
      - - 1.6
        - 1.57
      - - 2.49
        - 1.03
      - - 2.5
        - 4.07
      - - 1.45
        - 1.3
      - - 2.6
        - 0.82
      - - 2.95
        - 0.97
      - - 3.46
        - 0.84
      - - 3.85
        - 1.93
      - - 6.48
        - 2.47
      - - 4.02
        - 1.52
      - - 3.09
        - 1.55
      - - 2.26
        - 1.66
      - - 1.51
        - 1.8
      - - 2.88
        - 1.3
      - - 3.84
        - 0.94
      - - 3.28
        - 1.28
      - - 3.76
        - 1.06
      - - 3.46
        - 1.19
      - - 5.25
        - 1.3
      - - 1.82
        - 4.21
      - - 2.97
        - 3.89
      - - 2.81
        - 1.71
      - - 3.93
        - 1.79
      - - 1.39
        - 3.43
      - - 2.4
        - 0.96
      - - 3.4
        - 4.05
      - - 8.65
        - 0.8
      - - 3.48
        - 1.42
      - - 3.69
        - 1.57
      - - 1.69
        - 1.01
      - - 3.25
        - 1.0
      - - 2.0
        - 2.26
      - - 1.48
        - 1.21
      - - 3.4
        - 0.98
      - - 4.29
        - 2.37
      - - 1.23
        - 1.07
      - - 2.08
        - 2.05
      - - 2.57
        - 0.81
      - - 2.08
        - 2.7
      - - 1.53
        - 1.95
      - - 2.15
        - 0.72
    - label: 0.68 signal
      color: '#f47230'
      style: points
      points:
      - - 4.45
        - 7.78
      - - 3.86
        - 11.98
      - - 2.36
        - 11.61
      - - 2.7
        - 12.42
      - - 2.79
        - 5.76
      - - 7.41
        - 8.2
      - - 3.57
        - 13.08
      - - 2.41
        - 8.34
      - - 3.99
        - 5.9
    - label: 0.68 signal and companion
      color: '#257de0'
      style: points
      points:
      - - 553.82
        - 10.38
      - - 689.44
        - 18.72
reproduce:
  command: python3 findings/code/rr-lyrae-companions-068-mode/summary.py
  files:
  - path: findings/code/rr-lyrae-companions-068-mode/PROTOCOL.md
    label: Rules written before each step, with dated changes
  - path: findings/code/rr-lyrae-companions-068-mode/summary.py
    label: Recomputes every headline number from the tables
  - path: findings/code/rr-lyrae-companions-068-mode/catalog.csv
    label: 'All 451 target stars: orbit search, impostor check, extra-pulsation results'
  - path: findings/code/rr-lyrae-companions-068-mode/controls.csv
    label: Control stars
  - path: findings/code/rr-lyrae-companions-068-mode/injections.csv
    label: 990 fake companions
  - path: findings/code/rr-lyrae-companions-068-mode/velocities.csv
    label: Gaia velocities and predicted orbit
  - path: findings/code/rr-lyrae-companions-068-mode/timing.csv
    label: Pulsation timing, Gaia and TESS
  - path: findings/code/rr-lyrae-companions-068-mode/fit.py
    label: Orbit search
  - path: findings/code/rr-lyrae-companions-068-mode/mode68.py
    label: Extra-pulsation test
  - path: findings/code/rr-lyrae-companions-068-mode/rvtest.py
    label: Velocity test
  - path: findings/code/rr-lyrae-companions-068-mode/orbit_ranges.py
    label: Orbit ranges, companion masses and rate
  - path: findings/code/rr-lyrae-companions-068-mode/README.md
    label: Full rebuild steps
  repo: null
  data_inputs: Gaia DR4 vari_rrlyrae, gaia_source, nss_two_body_orbit (ESA TAP); EPOCH_ASTROMETRY, EPOCH_PHOTOMETRY, EPOCH_PARAMETERS_RVS_SINGLE (ESA DataLink); TESS QLP light curves (MAST).
credit:
  observed_by: ESA Gaia (DR4) and NASA TESS (MIT Quick-Look Pipeline)
  measured_by: Cătălin (@carpati360), with Claude (Anthropic)
  found_by: 'Orbits first listed by the Gaia Collaboration in DR4; link to the 0.68 signal: Cătălin (@carpati360), with Claude'
data:
  survey: Gaia and TESS
  release: Gaia DR4; TESS QLP sectors 4-104
  usage_rules: Public archive data
known_check:
  date: '2026-12-15'
  sources:
  - Gaia DR4 non-single-star tables
  - arXiv:2612.03525 (Gaia DR4 RR Lyrae paper; text partly read)
  - arXiv and web search
  - Skydex
  result: Both orbits are already in Gaia DR4 nss_two_body_orbit, so the companions are not new. No earlier report found linking either star's companion to the 0.68 signal. The TESS RRc survey of Benko et al. (2023, doi:10.1093/mnras/stad556) was not checked star by star and may already list the signal itself. SIMBAD and VSX could not be reached.
reported_to: not yet
---

## Evidence
RR Lyrae with confirmed companions are very rare: TU UMa is the only one established by spectroscopy (arXiv:2612.03525). We searched 451 bright RR Lyrae candidates (mean G < 13, parallax > 0.5 mas) for orbital motion in the raw Gaia DR4 positions. The rules were written down before any target was opened (`PROTOCOL.md`).

**Tests of the method**
- Known binaries: 96 of 99 ordinary stars with DR4 orbits pass the detection limit; 88 periods agree within 10%.
- Distant RR Lyrae, where orbits are harder to see: these set the limit at F = 60.4, the 99.8% level of 444 stars.
- Ordinary stars with no listed companion: 2 of 198 pass. They were not followed up, so false alarms are not excluded.
- Scrambled data: highest F = 12.3 in 2,205 trials.

**Result.** Four targets pass the limit. Two are RR Lyrae that also pass every other check (table below). The other two were rejected: RY Lep is a known delta Scuti binary, 0.95 mag off the RR Lyrae period-brightness line, and Gaia DR4 3370818117767792896 follows the scan-angle pattern of a close pair.

**Velocities (separate Gaia instrument).** We predicted the line-of-sight motion of TYC 3135-673-1 from its positions alone. The 37 Gaia velocities follow it with a scale of 0.72 ± 0.21, where 1 is expected for a dark companion. Shuffled predictions do as well in 0.017% of trials. This is about 3.4 sigma: support, not proof. For J2134+6910 the velocities are too noisy to test (8.4 km/s errors against a 7 km/s expected range).

**The shared extra pulsation.** In TESS, both stars show a second signal at 0.689 and 0.686 times the main frequency. This marks the "RR0.68" group, whose origin is unknown. The same rule applied to all 138 first-overtone targets with usable TESS data finds it in 11. Both stars with companions are among them, a 0.6% chance coincidence. Published rates are higher, 15% for K2 (arXiv:2303.12884) and 21% for a larger TESS survey (Benkő et al. 2023, doi:10.1093/mnras/stad556), and would make it 2% and 4%. The only published explanation for the group is that these are giants stripped by a companion (Dziembowski 2016, discussed in arXiv:2404.14373).

## Measured
| | TYC 3135-673-1 | J2134+6910 |
|---|---|---|
| Gaia DR4 | 2052128918706818944 | 2223973442129066112 |
| G, parallax (DR4) | 10.82, 0.903 ± 0.009 mas | 12.96, 0.597 ± 0.009 mas |
| Main pulsation (DR4) | 0.2972447 d | 0.3142415 d |
| Orbit signal F | 689 | 554 |
| Orbital period, this work | 2,697 d (2,431-3,003) | 1,840 d (1,796-1,897) |
| Orbital period, Gaia DR4 | 2,853 ± 400 d | 1,877 ± 84 d |
| Eccentricity | 0.40 ± 0.06 | 0.40 ± 0.06 |
| Wobble size | 1.47 au (1.37-1.60) | 0.90 au (0.88-0.95) |
| 0.68 signal in TESS | 5.2 parts per 1000 | 3.6 parts per 1000 |

Ranges are 16-84% from 40 simulated data sets each. The data cover 1,895 and 1,862 days.

## Inferred
- **Companion masses:** about 0.40 and 0.30 Msun if the companions give off no light and the pulsators have 0.65 Msun. A stripped giant of 0.25 Msun would be about 0.7 mag fainter than a normal first-overtone star of the same period. Both stars have normal brightness (-0.08 and -0.09 ± 0.18 mag from the line), which is 4.5 sigma from that prediction, so neither is a stripped giant of that kind.
- **Companion rate:** 2 of 445 genuine RR Lyrae, 0.5% after correcting for 94% completeness; 95% upper limit 1.5%. This covers faint companions of 0.4 Msun or more on 500-4,000 day orbits with e < 0.6. If the rejected pair and the near miss (Gaia DR4 6262626680572363648, F = 56.5) are both real, the limit becomes 2.2%.

## Confidence
- **Orbits:** high. Two independent fits of the same Gaia data agree, with extra support from velocities for one star.
- **Link between companions and the 0.68 signal:** low to moderate (judgment). It rests on two stars and was noticed after the search. A test written before the other stars were classified did **not** support it: the other nine 0.68 stars show no extra orbital signal at 100-4,000 d (p = 0.13, highest F = 7.4). One of those nine, TYC 7654-3854-1, does have a companion on a 20-day orbit, too short for this search, and so does another 0.68 star that our filter had removed: see [binary-evolution-pulsators-gaia-dr4](https://skydex.org/binary-evolution-pulsators-gaia-dr4).

## Left out
- Two of the 451 targets had too little usable data.
- Six targets lie more than 0.6 mag off the RR Lyrae line and are not counted in the rate. One of them, TYC 3655-151-1 (Gaia DR4 417906781837888896), is itself a binary with a 12-day orbit, so this filter can hide real companions.
- 16 of 154 first-overtone stars had no usable TESS light curve.
- Pulsation timing (Gaia and TESS, 2014-2024) was tried as a further check and is inconclusive. Both pulsation periods drift by more than the predicted light-travel delay (`timing.csv`).
- The four comparison bands for the extra-pulsation test are not empty (1, 6, 5 and 23 stars), because these stars have other extra signals. The 0.68 count may therefore include a few unrelated cases.

## Open questions
- **Weak pulsation velocity.** TYC 3135-673-1 has the lowest ratio of velocity to brightness change among 124 bright first-overtone stars in DR4 (17 km/s per mag; median 62). We cannot explain this. It could be a fault in the velocities, which would weaken the velocity test, or a real oddity of the star.
- The orbit of TYC 3135-673-1 is longer than the data, so its period is uncertain.
- High-resolution spectra of both stars would test the orbits, the pulsator masses and the weak velocity signal.
- Orbits for more 0.68 stars, especially shorter ones than this search can see, would test the stripped-star idea.

## Reproduce
`python3 findings/code/rr-lyrae-companions-068-mode/summary.py` recomputes the search, rate and extra-pulsation numbers from the attached tables. Full rebuild steps are in the `README.md` there.

## Corrections
2026-12-15, by the author, same day:
- Added the higher 0.68 rate from a larger TESS survey, which weakens the coincidence from 2% to 4% on published rates.
- Added a brightness test: these two stars are not low-mass stripped giants. The companion masses given for that case were removed.
- The statement that the other 0.68 stars show no orbits now gives its period range, because two 0.68 stars turned out to have short orbits.
- Added `orbit_ranges.py`, the script behind the orbit ranges and companion masses, which was missing.
