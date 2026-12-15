# How to rebuild this result
`python3 summary.py` recomputes every headline number from the CSV tables in this folder (numpy, scipy; no downloads).

Full rebuild from public archives (numpy, scipy, astropy, matplotlib, Pillow, curl), run in an empty working folder holding these scripts, with `mkdir data out`:
1. `tap.py targets D B`, `getS.py`: star lists from the Gaia archive.
2. `fetch1.py B:100 D:450 S:200` and `fetch2.py D:450`: control stars (positions, brightness). About 40 minutes.
3. `controls.py`: false-alarm level. The 99.8% level of group D goes into `out/thr.txt` (60.4).
4. `inject.py 40`: fake companions.
5. `fetch1.py targets:451`, `fetch2.py targets:451`, `targets.py`, `imp.py`: the search and the impostor check.
6. `getrv.py`, `rvtest.py`, `rvcheck.py`: velocity test. `getlc.py`, `timing.py`: pulsation timing.
7. `mode68.py` after `getrrc.py` (needs `data/rrc.csv`, the RRc rows of `data/tinfo.csv` that are fitted and on the RR Lyrae line).
8. `export.py <folder>`, `figure.py <folder> <figure.webp>`.

`PROTOCOL.md` holds the rules as written before each step, with every later change dated.
