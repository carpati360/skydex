---
id: binary-evolution-pulsators-gaia-dr4
name: V1047 Cas and V0739 Pup
batch_count: 2
short_description: Two bright 'RR Lyrae' stars orbit unseen companions every 12 and 20 days, so both were stripped
claim: V1047 Cas (TYC 3655-151-1), catalogued as an RR Lyrae star, is in a previously unlisted 12.087-day binary (K = 71 km/s), and V0739 Pup (TYC 7654-3854-1) is confirmed in a 20.24-day binary; TESS pulsation timing shows that the pulsating star itself orbits in both. The orbits are too small for a normal RR Lyrae progenitor, which makes both candidate binary evolution pulsators.
claim_type: new discovery
kind: Pulsating stars in close binaries
moving: false
discoverer: Cătălin (@carpati360)
discovered_date: '2026-12-15'
viewer: data-plot
images:
  cutout: null
  fov_arcsec: 60
  survey: dss2
  figure: findings/assets/binary-evolution-pulsators-gaia-dr4/figure.webp
  figure_caption: 'a: Gaia velocities of star 1 on the 12.087 d orbit. b, d: TESS pulsation delay; the curves are predicted from the velocities, not fitted to TESS. c: sky-position signal of star 2 against trial period. e: dust-corrected brightness against period with lines for first-overtone (solid) and fundamental-mode (dashed) stars; both stars are far below the first line and near the second.'
coords:
  ra_deg: 10.50621022392953
  dec_deg: 54.25137203447719
  epoch_mjd: null
identifiers:
- V1047 Cas
- V0739 Pup
- ASAS J075127-4136.3
- TIC 131251909
- Gaia DR4 417906781837888896
- Gaia DR3 417906781834850816
- TYC 3655-151-1
- TIC 445132977
- Gaia DR4 5535693054726123136
- TYC 7654-3854-1
summary_rows:
- label: Star 1 orbit
  value: P = 12.0871 ± 0.0007 d, K = 71.1 ± 1.6 km/s
  dim: 77 Gaia velocities; not in the DR4 orbit tables
- label: Star 2 orbit
  value: P = 20.24 d
  dim: listed in DR4 (K = 55.8 km/s); confirmed by positions and TESS
- label: TESS timing, measured / predicted
  value: 1.14 ± 0.12 and 1.19 ± 0.07
  dim: light-travel delay of about ±39 and ±37 s
- label: Least companion mass
  value: 0.8-1.1 and 0.7-1.0 Msun
  dim: for a pulsator of 0.25-0.65 Msun
- label: Room for the pulsator
  value: 6-9 and 9-13 Rsun
  dim: Roche limit; a red giant before the RR Lyrae stage is far larger
- label: Distance
  value: about 900 and 1,590 pc
  dim: G = 10.97 and 11.70
viewer_data:
  plot:
    mode: scatter
    title: 'V1047 Cas: velocity on the 12.087-day orbit'
    x_label: Orbit phase (0 = greatest recession, shown twice)
    y_label: Velocity, pulsation removed (km/s)
    y_ref: 0
    series:
    - label: Gaia DR4 velocities
      color: '#257de0'
      style: points
      points:
      - - 0.0042
        - 69.82
      - - 0.0115
        - 68.09
      - - 0.0527
        - 68.56
      - - 0.0605
        - 61.19
      - - 0.0636
        - 67.02
      - - 0.0809
        - 65.04
      - - 0.0995
        - 63.26
      - - 0.1185
        - 43.68
      - - 0.121
        - 40.44
      - - 0.1331
        - 24.21
      - - 0.1392
        - 46.39
      - - 0.1538
        - 26.12
      - - 0.1599
        - 37.93
      - - 0.1745
        - 26.86
      - - 0.1951
        - 18.04
      - - 0.2049
        - 11.28
      - - 0.2313
        - -3.61
      - - 0.2317
        - -3.86
      - - 0.2459
        - -9.15
      - - 0.252
        - -15.68
      - - 0.2523
        - -17.28
      - - 0.2585
        - -22.38
      - - 0.297
        - -30.0
      - - 0.3116
        - -28.98
      - - 0.385
        - -55.92
      - - 0.3911
        - -54.44
      - - 0.4102
        - -65.54
      - - 0.4118
        - -45.56
      - - 0.4608
        - -72.77
      - - 0.4866
        - -77.81
      - - 0.5079
        - -69.67
      - - 0.5403
        - -61.28
      - - 0.5632
        - -72.59
      - - 0.5693
        - -78.84
      - - 0.6256
        - -55.73
      - - 0.6523
        - -47.71
      - - 0.6809
        - -47.32
      - - 0.6839
        - -35.5
      - - 0.6859
        - -32.77
      - - 0.687
        - -33.97
      - - 0.6901
        - -44.9
      - - 0.7073
        - -26.71
      - - 0.7083
        - -25.87
      - - 0.7162
        - -26.02
      - - 0.7187
        - -27.23
      - - 0.7224
        - -31.5
      - - 0.7229
        - -9.76
      - - 0.7248
        - -40.41
      - - 0.728
        - -15.27
      - - 0.729
        - -18.5
      - - 0.7306
        - -16.46
      - - 0.7369
        - -14.55
      - - 0.7429
        - 5.37
      - - 0.7431
        - -23.54
      - - 0.7436
        - -32.61
      - - 0.7471
        - -29.04
      - - 0.7487
        - -11.29
      - - 0.7539
        - -14.96
      - - 0.7559
        - -9.26
      - - 0.762
        - -6.41
      - - 0.7636
        - -11.15
      - - 0.7709
        - -8.42
      - - 0.7746
        - 12.8
      - - 0.7766
        - -2.44
      - - 0.777
        - 0.39
      - - 0.7808
        - -4.06
      - - 0.7827
        - 0.71
      - - 0.7953
        - 23.32
      - - 0.7987
        - 12.92
      - - 0.8015
        - 16.91
      - - 0.8034
        - 9.17
      - - 0.8169
        - 2.33
      - - 0.8222
        - 29.06
      - - 0.9483
        - 60.25
      - - 0.9628
        - 65.96
      - - 0.9835
        - 72.37
      - - 0.9897
        - 73.51
      - - 1.0042
        - 69.82
      - - 1.0115
        - 68.09
      - - 1.0527
        - 68.56
      - - 1.0605
        - 61.19
      - - 1.0636
        - 67.02
      - - 1.0809
        - 65.04
      - - 1.0995
        - 63.26
      - - 1.1185
        - 43.68
      - - 1.121
        - 40.44
      - - 1.1331
        - 24.21
      - - 1.1392
        - 46.39
      - - 1.1538
        - 26.12
      - - 1.1599
        - 37.93
      - - 1.1745
        - 26.86
      - - 1.1951
        - 18.04
      - - 1.2049
        - 11.28
      - - 1.2313
        - -3.61
      - - 1.2317
        - -3.86
      - - 1.2459
        - -9.15
      - - 1.252
        - -15.68
      - - 1.2523
        - -17.28
      - - 1.2585
        - -22.38
      - - 1.297
        - -30.0
      - - 1.3116
        - -28.98
      - - 1.385
        - -55.92
      - - 1.3911
        - -54.44
      - - 1.4102
        - -65.54
      - - 1.4118
        - -45.56
      - - 1.4608
        - -72.77
      - - 1.4866
        - -77.81
      - - 1.5079
        - -69.67
      - - 1.5403
        - -61.28
      - - 1.5632
        - -72.59
      - - 1.5693
        - -78.84
      - - 1.6256
        - -55.73
      - - 1.6523
        - -47.71
      - - 1.6809
        - -47.32
      - - 1.6839
        - -35.5
      - - 1.6859
        - -32.77
      - - 1.687
        - -33.97
      - - 1.6901
        - -44.9
      - - 1.7073
        - -26.71
      - - 1.7083
        - -25.87
      - - 1.7162
        - -26.02
      - - 1.7187
        - -27.23
      - - 1.7224
        - -31.5
      - - 1.7229
        - -9.76
      - - 1.7248
        - -40.41
      - - 1.728
        - -15.27
      - - 1.729
        - -18.5
      - - 1.7306
        - -16.46
      - - 1.7369
        - -14.55
      - - 1.7429
        - 5.37
      - - 1.7431
        - -23.54
      - - 1.7436
        - -32.61
      - - 1.7471
        - -29.04
      - - 1.7487
        - -11.29
      - - 1.7539
        - -14.96
      - - 1.7559
        - -9.26
      - - 1.762
        - -6.41
      - - 1.7636
        - -11.15
      - - 1.7709
        - -8.42
      - - 1.7746
        - 12.8
      - - 1.7766
        - -2.44
      - - 1.777
        - 0.39
      - - 1.7808
        - -4.06
      - - 1.7827
        - 0.71
      - - 1.7953
        - 23.32
      - - 1.7987
        - 12.92
      - - 1.8015
        - 16.91
      - - 1.8034
        - 9.17
      - - 1.8169
        - 2.33
      - - 1.8222
        - 29.06
      - - 1.9483
        - 60.25
      - - 1.9628
        - 65.96
      - - 1.9835
        - 72.37
      - - 1.9897
        - 73.51
    - label: Fitted orbit
      color: '#f47230'
      style: line
      points:
      - - 0.0
        - 71.09
      - - 0.025
        - 69.88
      - - 0.05
        - 66.33
      - - 0.075
        - 60.65
      - - 0.1
        - 53.11
      - - 0.125
        - 44.08
      - - 0.15
        - 33.95
      - - 0.175
        - 23.11
      - - 0.2
        - 11.91
      - - 0.225
        - 0.69
      - - 0.25
        - -10.27
      - - 0.275
        - -20.74
      - - 0.3
        - -30.51
      - - 0.325
        - -39.44
      - - 0.35
        - -47.4
      - - 0.375
        - -54.31
      - - 0.4
        - -60.09
      - - 0.425
        - -64.69
      - - 0.45
        - -68.07
      - - 0.475
        - -70.2
      - - 0.5
        - -71.07
      - - 0.525
        - -70.66
      - - 0.55
        - -68.96
      - - 0.575
        - -65.98
      - - 0.6
        - -61.73
      - - 0.625
        - -56.24
      - - 0.65
        - -49.53
      - - 0.675
        - -41.68
      - - 0.7
        - -32.77
      - - 0.725
        - -22.92
      - - 0.75
        - -12.3
      - - 0.775
        - -1.1
      - - 0.8
        - 10.42
      - - 0.825
        - 21.94
      - - 0.85
        - 33.11
      - - 0.875
        - 43.53
      - - 0.9
        - 52.8
      - - 0.925
        - 60.5
      - - 0.95
        - 66.29
      - - 0.975
        - 69.88
      - - 1.0
        - 71.09
      - - 1.025
        - 69.88
      - - 1.05
        - 66.33
      - - 1.075
        - 60.65
      - - 1.1
        - 53.11
      - - 1.125
        - 44.08
      - - 1.15
        - 33.95
      - - 1.175
        - 23.11
      - - 1.2
        - 11.91
      - - 1.225
        - 0.69
      - - 1.25
        - -10.27
      - - 1.275
        - -20.74
      - - 1.3
        - -30.51
      - - 1.325
        - -39.44
      - - 1.35
        - -47.4
      - - 1.375
        - -54.31
      - - 1.4
        - -60.09
      - - 1.425
        - -64.69
      - - 1.45
        - -68.07
      - - 1.475
        - -70.2
      - - 1.5
        - -71.07
      - - 1.525
        - -70.66
      - - 1.55
        - -68.96
      - - 1.575
        - -65.98
      - - 1.6
        - -61.73
      - - 1.625
        - -56.24
      - - 1.65
        - -49.53
      - - 1.675
        - -41.68
      - - 1.7
        - -32.77
      - - 1.725
        - -22.92
      - - 1.75
        - -12.3
      - - 1.775
        - -1.1
      - - 1.8
        - 10.42
      - - 1.825
        - 21.94
      - - 1.85
        - 33.11
      - - 1.875
        - 43.53
      - - 1.9
        - 52.8
      - - 1.925
        - 60.5
      - - 1.95
        - 66.29
      - - 1.975
        - 69.88
      - - 2.0
        - 71.09
reproduce:
  command: python3 findings/code/binary-evolution-pulsators-gaia-dr4/analysis.py
  files:
  - path: findings/code/binary-evolution-pulsators-gaia-dr4/analysis.py
    label: Recomputes every number from the tables (no downloads)
  - path: findings/code/binary-evolution-pulsators-gaia-dr4/velocities.csv
    label: 'Gaia velocities: 2 targets, 41 comparison stars, other faint stars'
  - path: findings/code/binary-evolution-pulsators-gaia-dr4/positions.csv
    label: Gaia along-scan positions of both stars
  - path: findings/code/binary-evolution-pulsators-gaia-dr4/tess_timing.csv
    label: TESS pulsation timing in one-day pieces
  - path: findings/code/binary-evolution-pulsators-gaia-dr4/brightness.csv
    label: '158 first-overtone stars: brightness, shape, 0.68 signal'
  - path: findings/code/binary-evolution-pulsators-gaia-dr4/brightness_rrab.csv
    label: Fundamental-mode comparison stars
  - path: findings/code/binary-evolution-pulsators-gaia-dr4/PROTOCOL.md
    label: Rules written before each step, with dated changes
  - path: findings/code/binary-evolution-pulsators-gaia-dr4/fit.py
    label: How the positions were extracted
  - path: findings/code/binary-evolution-pulsators-gaia-dr4/mode68.py
    label: How the 0.68 signal was classified
  - path: findings/code/binary-evolution-pulsators-gaia-dr4/README.md
    label: Data sources
  repo: null
  data_inputs: Gaia DR4 vari_rrlyrae, gaia_source, nss_two_body_orbit; DataLink EPOCH_PARAMETERS_RVS_SINGLE, EPOCH_ASTROMETRY, EPOCH_PHOTOMETRY; TESS QLP light curves (MAST).
credit:
  observed_by: ESA Gaia (DR4) and NASA TESS (MIT Quick-Look Pipeline)
  measured_by: Cătălin (@carpati360), with Claude (Anthropic)
  found_by: 'Star 1 orbit: Cătălin (@carpati360), with Claude. Star 2 orbit: Gaia Collaboration, DR4'
data:
  survey: Gaia and TESS
  release: Gaia DR4; TESS QLP sectors 58, 62, 84, 85, 88, 89
  usage_rules: Public archive data
known_check:
  date: '2026-12-15'
  sources:
  - SIMBAD (CfA mirror) with both reference lists
  - AAVSO VSX
  - NASA ADS full-text search by star name
  - 'Gaia DR4: binary, multiplicity and compact-companion tables; Gaia DR3 nss_two_body_orbit'
  - arXiv:2612.03525 (Gaia DR4 RR Lyrae paper)
  - arXiv:2612.07386 (Gaia DR4 SB1 paper)
  - arXiv:2603.20429
  - web search
  - Skydex
  result: 'Both stars are known variables (SIMBAD, VSX), listed only as RR Lyrae stars with no binary note. SIMBAD links six papers to each: for star 1 all are large catalogues; for star 2 two discuss its pulsation mode (Molnar et al. 2016, Zinn et al. 2020), and the parts we could read mention no orbit. Star 1 is in no Gaia DR4 binary table. Star 2 has an SB1 orbit there (20.242 d), so its orbit is Gaia''s and not new. Neither star is named in the Gaia DR4 RR Lyrae paper, whose shortest listed candidate orbit is about 204 d. No report found of either as a binary evolution pulsator. An ADS full-text search by star name (not by Gaia number) returned only Molnar et al. 2016; it also missed Zinn et al. 2020, so it is not exhaustive. Not checked: the data tables of Zinn et al. 2020.'
related:
- rr-lyrae-companions-068-mode
reported_to: not yet
---

Star 1 is V1047 Cas (TYC 3655-151-1, Gaia DR4 417906781837888896); star 2 is V0739 Pup (TYC 7654-3854-1, Gaia DR4 5535693054726123136). Both have long been catalogued as RR Lyrae stars; what is new here is the orbits and what they imply. Gaia lists both as first-overtone RR Lyrae stars. They were found while testing the idea that stars with the "0.68" extra pulsation are giants stripped by a companion (see [rr-lyrae-companions-068-mode](https://skydex.org/rr-lyrae-companions-068-mode)).

## Evidence
**1. Velocities.** A blind search of 77 Gaia DR4 velocities of star 1, with the pulsation removed, gives 12.089 d with a score of F = 682. The highest score in 1,000 shuffled versions is 20, and the highest among 40 comparison stars is 30. Ten other RR Lyrae stars of similar low brightness reach at most 20. Star 2 does **not** pass this blind test (F = 11); its 20.242 d orbit comes from the Gaia DR4 catalogue.

**2. Positions.** For star 2, Gaia's positions on the sky, which are measured separately from its velocities, give 20.233 d as the strongest signal of 2,000 trial periods between 5 and 40 d. For star 1 the positions show only a weak signal at the orbital period (F = 7.0; 5% of trial periods do as well), so they neither confirm nor contradict it.

**3. Pulsation timing.** If the pulsating star itself orbits, its pulses arrive late when it is on the far side. TESS data taken years after the Gaia velocities show this with the predicted timing. Fitting only the size of the predicted curve gives 1.14 ± 0.12 (star 1) and 1.19 ± 0.07 (star 2) times the expected delay. So it is the pulsating star itself that orbits, not an unrelated star in the same pixel.

## Measured
| | Star 1 | Star 2 |
|---|---|---|
| Position (J2000) | 10.50621, +54.25137 | 117.86420, -41.60406 |
| G; parallax (DR4) | 10.97; 1.114 ± 0.010 mas | 11.70; 0.631 ± 0.006 mas |
| Main pulsation | 0.334406 d | 0.335712 d |
| Extra signal / main frequency | 0.682 | 0.683 |
| Orbital period | 12.0871 ± 0.0007 d | 20.233 ± 0.015 d (DR4: 20.242 ± 0.008) |
| Velocity semi-amplitude K | 71.1 ± 1.6 km/s | 43 ± 10 km/s (DR4: 55.8 ± 6.0) |
| Eccentricity | 0.08 ± 0.02 | 0.3 ± 0.2 (DR4: 0.19) |
| Greatest recession (JD, TCB) | 2457948.37 | 2457948.54 |
| Mass function | 0.446 Msun | 0.345 Msun (DR4 orbit) |
| Expected light delay | ±39 s | ±37 s |

Both light curves are also unusual for first-overtone stars: lopsided (R21 = 0.40 and 0.42; median 0.13) with a small colour change (blue-to-red amplitude ratio 1.34 and 1.30; median 1.63). About 1% of the sample is as extreme in both.

## Inferred
- **Both stars lost mass to a companion.** In these orbits the pulsator can grow to only about 6-9 Rsun (star 1) or 9-13 Rsun (star 2) before spilling over. A normal RR Lyrae star first passes through a red-giant stage of roughly 100 Rsun or more (textbook value, not measured here).
- **Companions:** at least 0.8-1.1 Msun (star 1) and 0.7-1.0 Msun (star 2) for a pulsator of 0.25-0.65 Msun. They are not seen directly and could be normal stars or white dwarfs.
- **Class:** candidate binary evolution pulsators, like OGLE-BLG-RRLYR-02792 (0.26 Msun, 15.24 d orbit, main pulsation 0.6275 d), the only confirmed one we found. One more candidate, CV Scl (14.04 d), was published in 2026, but its authors call the case inconclusive (arXiv:2603.20429).
- **Not ordinary heavier stars.** A delta Scuti star of about 2 Msun could orbit this closely without losing mass. With these periods it would be 1.3 mag (star 1) and 0.8 mag (star 2) brighter than observed. That uses the line in arXiv:2610.40656, which was fitted only up to 0.16 d (scatter 0.25 mag), so it is extended by a factor of two. A separate estimate, from the size a 2 Msun star needs to pulsate this slowly, gives about 1.1 mag for both. Dust could hide the gap only if the stars were as blue as B stars, too hot for this kind of pulsation.

## Confidence
- **Orbit of star 1:** high. **Orbit of star 2:** high, from three kinds of data.
- **Stripped by the companion:** high. The main alternative, an unstripped delta Scuti star, fails on brightness (see above).
- **Low mass of about 0.25 Msun:** not established. Brightness allows two readings. Compared with first-overtone stars, both are too faint (+0.63 and +0.49 ± 0.18 mag), as a star of about 0.3 Msun would be. Compared with fundamental-mode stars they are nearly normal (+0.22 and +0.08 ± 0.09 mag). The longer-period extra signal favours the first overtone, but this does not settle it. For star 2, published light-curve and spectral work also leans towards the first overtone (Molnar et al. 2016; Zinn et al. 2020), although VSX lists it as a fundamental-mode star.

## Left out
- Star 1 was nearly missed: our first search removed it as a suspected misclassified star because it was more than 0.6 mag off the line for RR Lyrae stars.
- Four of the 14 other faint first-overtone stars have too few velocities to search.
- No eclipses were seen: folded on the orbit, the TESS residuals stay within about 1 part per 1000. The fold is not part of the attached script.
- The first-overtone line includes some stars that are probably fundamental-mode pulsators with the wrong label, so offsets from it are approximate.
- Gaia DR4 gives star 2 a mass of 2.4 Msun (table nss_masses), from a model for ordinary single stars. We do not use it, because the brightness test above rules out such a star.
- Star 2's velocities scatter far more than their errors (37 km/s extra). We do not know why.

## Open questions
- What are the masses? A few high-resolution spectra over one orbit could show lines of the companion and settle this.
- Are the pulsation periods getting shorter, as they should if the stars are shrinking toward the white-dwarf stage?
- How many other catalogued RR Lyrae stars have short orbits? Only 41 comparison stars, two candidates and 14 faint stars were examined here.

## Reproduce
`python3 findings/code/binary-evolution-pulsators-gaia-dr4/analysis.py` (numpy, scipy; under a minute) recomputes the orbits, shuffles, positions, timing and brightness from the attached tables.

## Corrections
None yet.
