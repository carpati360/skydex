`analysis.py` recomputes the published numbers from the CSV files here (numpy, scipy; no downloads).

Where the tables come from:
- `velocities.csv`: Gaia DR4 DataLink EPOCH_PARAMETERS_RVS_SINGLE, valid velocities only. Times are days from JD 2457936.875 (TCB).
- `positions.csv`: Gaia DR4 EPOCH_ASTROMETRY reduced to one position per transit by `load()` in `fit.py`; brightness from EPOCH_PHOTOMETRY.
- `tess_timing.csv`: TESS QLP SAP_FLUX, unflagged cadences; phase of the main pulsation in one-day pieces (5 harmonics and a parabola).
- `brightness.csv`, `brightness_rrab.csv`: Gaia DR4 vari_rrlyrae joined to gaia_source, mean G < 13, parallax > 0.5 mas. `mode068` from `mode68.py` (1 yes, 0 no, empty = no usable TESS data).

`PROTOCOL.md` holds the rules as written before each step, including the tests that failed or were changed.
