`analysis.py` recomputes every number in the finding from the CSV files here (numpy; no downloads; about 10 s) and writes `results.json`. `figure.py` draws the figure (matplotlib, Pillow). `fetch.py` downloads all the tables again (standard library only; about 5 minutes).

Where the tables come from (all queries are in `fetch.py`):
- `star.csv`: Gaia DR4 `gaia_source`, `ap_rvs`, `ap_xp`; Gaia DR3 `gaia_source` (G, BP-RP, parallax) and `astrophysical_parameters` (calcium-triplet activity index); 2MASS PSC through the Gaia DR3 cross-match; nearest GALEX GR6/7 source (MAST `Mast.Galex.Catalog`) to the Gaia position moved back to 2007.0.
- `orbit_dr4.csv`: Gaia DR4 `nss_two_body_orbit`, the AstroSpectroSB1 solution, with its 91-value correlation vector (upper triangle, column by column; parameters ra, dec, parallax, pmra, pmdec, period, t_periastron, e, i, omega, Omega, a0, gamma, K). DR4 `t_periastron` is counted from J2017.5 (JD 2457936.875).
- `rv_epochs.csv`: Gaia DR4 DataLink `EPOCH_PARAMETERS_RVS_SINGLE`, valid velocities only; times are JD - 2455197.5 (TCB).
- `neighbours.csv`: Gaia DR4 stars with parallax > 10 mas, parallax/error > 20, RUWE < 1.4, BP-RP 1.207-1.247 and M_G 5.0-8.0, each with its nearest GALEX source and its Gaia DR3 activity index. Only matches within 3 arcsec with no NUV artifact flag are used.
- `mks_sample.csv`: Gaia DR3 stars with parallax > 10 mas, parallax/error > 20, RUWE < 1.4 and 2MASS quality AAA, with M_Ks 4.68-4.88.
- `montreal_da.csv`, `montreal_db.csv`: synthetic G, NUV and FUV absolute magnitudes of hydrogen and helium white dwarfs of 0.2-1.3 Msun (Bedard et al. 2020, ApJ 901, 93), as packaged in github.com/SihaoCheng/WD_models (commit 52aaa6f).

Fixed inputs written into `analysis.py`: the Mann et al. (2019, ApJ 871, 63) M_Ks-mass relation (Table 6, fifth-order fit without [Fe/H], 2% scatter) and the M_G column of the Mamajek dwarf table (version 2022.04.16), K0V to M6V.

Methods in brief:
- Velocities: gamma and K fitted by least squares with P, e, omega and the periastron time fixed to the DR4 orbit.
- Masses and companion light: 200,000 draws from the 14 x 14 covariance of the DR4 solution, the parallax corrected by the DR4 `tentative_parallax_bias`. The companion mass uses the velocity orbit and the inclination (it does not depend on the companion's light). The light share is beta = B (1 - a0/a1), with B = M2/(M1 + M2), a0 the photocentre orbit and a1 the orbit from the velocities.
- Ultraviolet: the K dwarf's own near-UV is the neighbours' median NUV - G (with their robust scatter as its error). Its far-UV is bounded by the brightest FUV - G among neighbours with ordinary colours (FUV - NUV >= 2), and half of that bound, plus or minus half, is subtracted. Each white-dwarf mass gets its best temperature by chi2 on the two bands.
- Joint test (`joint_test.py`, numpy and scipy, writes `joint_results.json`): for each kind of companion the light share is a function of its mass, and the orbit is fitted with that link. It uses the published covariance, and separately the epoch velocities here with the epoch positions in Tharindu Jayasinghe's follow-up folder (`ASTROMETRY.csv`, Gaia DR4 DataLink), with floors of 0.05, 0.10 and 0.15 mas.
