# Three-body test of TIC 178938417

Run from a clone of the Skydex repository (needs gcc, numpy, scipy, matplotlib; about 70 minutes on two cores):

    python3 audit.py          # search, tests, sample, summary -> results.json, eclipse_times.csv, forecast.csv
    python3 check.py          # independent code (scipy DOP853, own orbit fit) -> check_results.json
    python3 figure.py         # figure.webp

- `triple.c`, `model.py`: Newtonian three-body integrator with relativity, tides and spin for the pair; light-travel time; Gaia positions and velocities.
- `data/`: Gaia DR4 EPOCH_PARAMETERS_RVS_SINGLE and EPOCH_ASTROMETRY of source 4894801780022148608 (data-server, 2026-12-22), needed columns only.
- Eclipses are re-measured from the parent's `windows.csv`; TESS files themselves were not reachable from our workspace.
- Accuracy: the step is proportional to the pair's separation, and audit.py stops if cutting it by a factor of 2.5 changes any eclipse time by over 0.05 min. An earlier version with a fixed step drifted by many minutes; check.py caught it.
- In results.json, `repeat` is a second chain of the same solution, and each value is [median, 16%, 84%].
- `blind-test/`: anonymised data and the prompt given to other AI models. Positions are averaged per transit; times use the same zero point (BJD - 2457000).
