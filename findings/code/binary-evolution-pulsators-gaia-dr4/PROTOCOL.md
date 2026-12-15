# Frozen protocol v1: hidden companions of bright nearby RR Lyrae stars (Gaia DR4 epoch astrometry)
Written 2026-12-15 before fetching or fitting any target star. Already known when writing: only aggregate DR4 counts
(26 Orbital, 43 SB1, 19 acceleration solutions among all 246,380 RR Lyrae), and one epoch file opened to learn the format
(Gaia DR4 1167409941124817664: columns read, nothing fitted).

## Samples
- TARGETS: gaiadr4.vari_rrlyrae, int_average_g < 13.0, parallax > 0.5 mas. No cut on RUWE or existing NSS flags.
- CONTROL D (distant RR Lyrae): int_average_g 12.5-14.5, parallax < 0.2 mas. Same pulsation and colour changes, but orbits look >2.5x smaller.
- CONTROL S (ordinary stars): G 10-13, parallax 0.5-2 mas, BP-RP 0.3-1.0, random, in no nss table, not variable.
- CONTROL B (known binaries): same cuts, random, DR4 solution_type 'Orbital', P 100-2000 d.

## Measurement
One along-scan position per transit: inverse-variance mean of CCDs with used_by_agis_al. Drop multipeak/blended transits,
then drop residuals > 5 robust sigma from the null model once. Need >= 25 transits.
Null model (8 terms): position(2), proper motion(2), parallax, colour term (colour_factor_al x brightness change),
variability-induced motion (2; mean flux / flux - 1 along sin, cos of scan angle). Plus a fitted jitter.
Orbit model: null + circular orbit (4 linear terms), 3000 frequencies, P = 100-4000 d, 350-381 d excluded (parallax alias).
Statistic F = [(chi2_null - chi2_orbit)/4] / [chi2_orbit/(N-12)], maximum over periods, weights fixed from the null fit.

## Detection rule
Threshold = the F exceeded by 0.2% of CONTROL D (interpolated or tail-fitted if the group is small), expected false alarms about 1 in 500.
Candidates must also: (a) keep the period (within 20%, or the same long-period trend) in both halves split by field of view;
(b) beat a fixed scan-angle pattern (cos/sin of 3 x scan angle), the signature of a close resolved pair;
(c) survive a full Keplerian fit; (d) not be a misclassified non-RR Lyrae star.
Any later change is listed below with the date and reason.

## Tests required before opening the targets
1. CONTROL B: blind recovery of published periods. 2. CONTROL S and D: false-alarm rate.
3. Scrambled residuals. 4. Injected orbits in CONTROL D data passed through the whole chain.
Report a null result as an upper limit on the companion fraction, using the injection completeness.

## Changes
- 2026-12-15, before any target was fetched: g_mag in the epoch astrometry file is the star's mean magnitude, so the colour and
  variability terms were empty. Per-transit G flux is now taken from EPOCH_PHOTOMETRY, matched on transit_id. Transits without G
  photometry get the mean brightness if they are < 20% of the data; otherwise the star is dropped. Model unchanged.
- 2026-12-15, after the controls and before any target was fetched: candidates with P within 5 d of 182.6 d, or at the edges of the
  excluded band (345-350, 381-386 d), are rejected; CONTROL D shows false signals there (182, 182, 184, 350, 381 d).
- Threshold fixed from CONTROL D (444 stars): F = 60.4. Kept although the top control star (6110989905250548480) has its own DR4 orbit,
  i.e. the control contains at least one probable real binary, so the threshold is conservative.
- Check (a) needs >= 18 transits per field of view. Check (b) = F still above threshold after adding sin/cos(3 x scan angle).

## Timing test (written 2026-12-15 before any TESS light curve was downloaded)
Prediction from the position orbit only: light-travel delay = z(t)/parallax x 499.0 s/au, sign free (one value per star), orbit elements fixed.
Data: TESS QLP (TYC 3135-673-1 sectors 14,40,41,54,55,74,75,81,82; J2134 sectors 17,18,24,25,57,58,77,78,84,85,86) and Gaia G photometry.
One phase per sector from a fixed 4-harmonic template; Gaia split into yearly bins with its own offset because the filter differs.
Null: constant period (2 terms + Gaia offset). Alternative adds the fixed delay curve with one scale c; expected |c| = 1 for a dark companion.
RR Lyrae periods can also change by themselves, so a quadratic term is tried as a rival explanation.
- Change before timing: the phase of the fundamental is fitted together with 3 free harmonics and a slow trend in each 2-day piece,
  rather than with a fixed template, because TESS exposure times (30, 10, 3.3 min) smear the light curve differently.

## Extra-mode test (written 2026-12-15 after seeing the signal in the two companion stars, before looking at any other star)
Post-hoc idea: both companion stars show an extra frequency at 0.686-0.690 x the main one. Question: how common is it in the other first-overtone targets?
Sample: every RRc target within 0.6 mag of the RR Lyrae line. Data: up to 3 TESS QLP sectors per star, the latest ones available.
Per sector: remove the main frequency + 4 harmonics and a cubic per 3-day piece; amplitude spectrum of the residuals (step 0.004 c/d).
S = highest amplitude at 0.675-0.700 x f1, divided by the median amplitude at 0.55-0.85 x f1 outside that band.
Detected if S >= 5 in at least two sectors (or the only one) with frequencies agreeing within 0.03 c/d.
Control bands of the same width with the same rule: 0.575-0.600, 0.625-0.650, 0.725-0.750, 0.775-0.800.
The chance that both companion stars have it = [k/N] x [(k-1)/(N-1)], reported as post hoc.
- Second test, written before classifying the other stars: leaving out the two companion stars, compare the position-search F values of the
  stars with and without the 0.68 signal (one-sided Mann-Whitney). If the signal marks stripped binaries, the F values should be higher.

## Brightness (mass) test of the stripped-giant idea (written 2026-12-15 evening, before computing it for the 0.68 group)
Already known: both companion stars lie within about 0.1 mag of the all-type RR Lyrae line (from the impostor check). Not yet looked at: the other 0.68 stars.
Physics: Marconi et al. (2015) first-overtone relation, log P = 11.167 + 0.822 log L - 0.56 log M - 3.40 log T + 0.013 log Z.
At the same period and temperature a star of 0.25 Msun is 2.5 x (0.56/0.822) x log10(0.65/0.25) = 0.71 mag fainter than one of 0.65 Msun (0.87 mag for 0.20 Msun).
Data: every RRc in the target list, INCLUDING those the impostor check removed (> 0.6 mag off the line), because stripped giants would be removed there.
Their TESS data are fetched and classified with the same 0.68 rule.
Measure: W = G - 1.9 (BP - RP) + 5 log10(parallax/100 mas); line in log P fitted robustly to RRc without the 0.68 signal; offset d = W - line (positive = fainter).
Decision: a star fits the stripped idea if |d - 0.71| < 2 sigma and d > 3 sigma, sigma = robust scatter of RRc without the signal and the star's parallax error in quadrature.

## Velocity-orbit test of the two faint 0.68 stars (written 2026-12-15 evening, before downloading their velocities)
Stars: Gaia DR4 417906781837888896 (offset +0.63 mag, removed earlier as an impostor) and 5535693054726123136 (+0.49 mag).
Already known: DR4 lists an SB1 orbit for 5535693054726123136 (P = 20.242 d, K = 55.8 km/s, e = 0.19); DR4 lists none for 417906781837888896.
Method: per-visit Gaia velocities; null = constant + pulsation (2 harmonics at the photometric period); alternative adds a circular orbit;
blind search 1.5-300 d; periods within 1% of an alias of the pulsation (|f_puls - k| and |2 f_puls - k| c/d, k integer) flagged.
Significance: the same search on 1,000 shuffles of the velocities. Controls: the same search on the 41 comparison first-overtone stars nearest in
brightness to TYC 3135-673-1 (no 0.68 selection). An orbit counts if it beats 99.9% of shuffles and every control star's improvement.

## Independent checks of the two velocity orbits (written 2026-12-15 evening, after the velocity search, before looking at positions or TESS timing at these periods)
Found: 417906781837888896, P = 12.089 d, F = 682 (shuffle maximum 22.6, best comparison star 30.0). Not found blind: the DR4 20.24 d orbit of 5535693054726123136.
(i) Full Kepler fit of the velocities with pulsation (2 harmonics). (ii) Gaia positions: same null model as the main search, orbit period FIXED to the
velocity period (12.089 d; 20.242 d for the other star); F compared with F at 2,000 other periods between 5 and 40 d in the same star.
(iii) TESS pulsation timing in 1-day pieces, phase fixed by the velocities: light-travel delay expected.

## Rival explanation found while checking the figure (2026-12-15 evening)
About ten first-overtone (RRc) stars without the 0.68 signal are also 0.3-0.5 mag below the line, mostly at P > 0.36 d: probably fundamental-mode
stars labelled RRc. The two candidates could be that too. Check: offsets of the two from a line fitted to the RRab targets, extended to 0.335 d;
velocities of every RRc fainter than +0.25 mag searched for orbits with the same rules as before.

## Second rival explanation, added after the novelty check (2026-12-15, late evening)
Gaia DR4 nss_masses gives star 2 a primary of 2.4 Msun. An unstripped delta Scuti star of about 2 Msun would also fit inside these orbits. Test: compare
M_G (no dust correction) with the fundamental-mode delta Scuti line of arXiv:2610.40656 at the pulsation period, and ask how much dust would be needed to
hide the difference. This test was chosen after the orbits were known.
That line was fitted only for 0.016-0.16 d, so a second estimate was added: radius from the pulsation constant (Q = 0.033 d, assumed) for 2 Msun, with the
coolest temperature allowed by the observed colour (about 7,000 K and 7,700 K, read from standard main-sequence colours, approximate).
