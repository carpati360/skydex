---
id: tyc-901-644-1-dark-companion-uv
name: TYC 901-644-1
short_description: A nearby orange dwarf orbits an unseen Sun-mass companion whose UV glow fits no single white dwarf
claim: TYC 901-644-1 (Gaia DR4 3722651565094601600), a K dwarf 78 pc away, has an unseen companion of 1.06 (16-84%, 1.02-1.11) Msun on a 4.81-year, e = 0.77 orbit (Gaia DR4 AstroSpectroSB1, confirmed with the epoch velocities). The companion's share of the G-band light is consistent with zero (95% upper limit 1.9%), which rules out one or two ordinary stars. The system's GALEX ultraviolet excess, already listed by Nayak et al. (2023) as a white-dwarf candidate with a failed fit, cannot come from a single white dwarf of this mass; one hydrogen or helium white dwarf fits the two UV bands only below 0.5 Msun. Two white dwarfs remain possible if they total about 1.13-1.18 Msun, as does a heavy white dwarf beside an unusually UV-bright K dwarf.
claim_type: new discovery
kind: dark-companion
uat:
- Astrometric binary stars
- Spectroscopic binary stars
- White dwarf stars
- Ultraviolet photometry
moving: false
discoverer: Cătălin (@carpati360)
discovered_date: '2026-12-21'
viewer: data-plot
images:
  cutout: null
  fov_arcsec: 60
  survey: dss2
  figure: findings/assets/tyc-901-644-1-dark-companion-uv/figure.webp
  figure_caption: 'a: the 31 Gaia DR4 velocities on the orbit, with gamma and K fitted and the orbit shape fixed to the astrometric solution. b: BP-RP of 3,992 stars within 100 pc that have the same infrared brightness (M_Ks 4.68-4.88); the star is bluer than 99.6% of them. c: UV minus G of 554 same-colour stars within 100 pc that have a GALEX match (grey: near-UV; outline: the 62 also seen in far-UV) and of the star (red lines). d: misfit of one hydrogen (DA) white dwarf of each mass to the companion''s near- and far-UV light; the shaded band is the mass from the orbit.'
coords:
  ra_deg: 211.017692
  dec_deg: 8.581252
  epoch_mjd: 57936.375
identifiers:
- TYC 901-644-1
- Gaia DR4 3722651565094601600
- Gaia DR3 3722651565094601600
- TIC 457881529
- 2MASS J14040420+0834516
- GALEX J140404.2+083452
summary_rows:
- label: Orbit
  value: P = 1757.5 ± 1.8 d (4.81 yr), e = 0.771 ± 0.004, i = 106.5°
  dim: Gaia DR4 AstroSpectroSB1; velocities give K = 19.91 ± 0.54 km/s
- label: Unseen companion
  value: 1.06 Msun (16-84%, 1.02-1.11)
  dim: for a K dwarf of 0.628 Msun (Mann et al. 2019, from M_Ks)
- label: Companion light
  value: consistent with zero (95% upper limit 1.9% of G)
  dim: one ordinary star would outshine the whole system, an equal pair would give 48%
- label: Ultraviolet
  value: near-UV 15.6x the usual for this colour
  dim: FUV - NUV = 1.75; 2 of 554 same-colour stars are as bright in far-UV
- label: One white dwarf of 0.9-1.3 Msun
  value: does not fit (chi2 = 230-420, 2 bands)
  dim: hydrogen models; helium models chi2 = 70-240
- label: Next closest approach
  value: 2029-01-16 ± 4 d
  dim: then 2033-11-09; velocity changes by 40 km/s over about four months, 29 of them within six weeks
viewer_data:
  plot:
    mode: phase
    title: 'TYC 901-644-1: Gaia DR4 velocities on the 1,757-day orbit'
    x_label: Orbital phase (0 = closest approach)
    y_label: Radial velocity (km/s)
    series:
    - label: Gaia DR4 velocities
      color: '#2e6db4'
      style: points
      points:
      - [-0.4971, 11.98, 1.12]
      - [-0.4771, 11.62, 1.05]
      - [-0.4697, 11.57, 1.12]
      - [-0.4152, 10.33, 1.31]
      - [-0.4063, 13.22, 0.94]
      - [-0.3858, 12.39, 0.99]
      - [-0.3857, 12.99, 0.99]
      - [-0.3115, 16.16, 1.10]
      - [-0.2021, 18.98, 1.08]
      - [-0.1899, 18.85, 1.63]
      - [-0.0986, 25.74, 1.36]
      - [-0.0698, 31.77, 1.17]
      - [0.0115, 3.01, 1.67]
      - [0.0115, 1.23, 0.97]
      - [0.0126, 1.38, 1.64]
      - [0.0126, -2.75, 4.15]
      - [0.0356, -5.81, 1.25]
      - [0.0756, -3.71, 1.09]
      - [0.1044, -1.46, 1.78]
      - [0.1304, -1.07, 0.93]
      - [0.1861, 1.31, 1.32]
      - [0.2039, 2.61, 1.03]
      - [0.3069, 5.07, 1.18]
      - [0.3176, 7.64, 1.08]
      - [0.3729, 9.37, 1.14]
      - [0.3730, 7.16, 0.81]
      - [0.3763, 8.53, 1.11]
      - [0.3764, 6.67, 0.96]
      - [0.3765, 7.64, 1.37]
      - [0.4210, 7.22, 1.20]
      - [0.4211, 9.02, 1.11]
    - label: Orbit fit (K = 19.91 km/s)
      color: '#333333'
      style: line
      points:
      - [-0.5000, 10.73]
      - [-0.4800, 11.23]
      - [-0.4600, 11.74]
      - [-0.4400, 12.25]
      - [-0.4200, 12.77]
      - [-0.4000, 13.30]
      - [-0.3800, 13.84]
      - [-0.3600, 14.40]
      - [-0.3400, 14.98]
      - [-0.3200, 15.58]
      - [-0.3000, 16.21]
      - [-0.2800, 16.86]
      - [-0.2600, 17.56]
      - [-0.2400, 18.30]
      - [-0.2200, 19.09]
      - [-0.2000, 19.95]
      - [-0.1800, 20.90]
      - [-0.1600, 21.94]
      - [-0.1400, 23.12]
      - [-0.1200, 24.46]
      - [-0.1000, 26.03]
      - [-0.0800, 27.90]
      - [-0.0600, 30.14]
      - [-0.0500, 31.39]
      - [-0.0475, 31.71]
      - [-0.0450, 32.02]
      - [-0.0425, 32.34]
      - [-0.0400, 32.64]
      - [-0.0375, 32.92]
      - [-0.0350, 33.18]
      - [-0.0325, 33.41]
      - [-0.0300, 33.59]
      - [-0.0275, 33.69]
      - [-0.0250, 33.70]
      - [-0.0225, 33.58]
      - [-0.0200, 33.28]
      - [-0.0175, 32.74]
      - [-0.0150, 31.89]
      - [-0.0125, 30.65]
      - [-0.0100, 28.93]
      - [-0.0075, 26.67]
      - [-0.0050, 23.85]
      - [-0.0025, 20.54]
      - [0.0000, 16.88]
      - [0.0025, 13.11]
      - [0.0050, 9.47]
      - [0.0075, 6.18]
      - [0.0100, 3.34]
      - [0.0125, 0.99]
      - [0.0150, -0.89]
      - [0.0175, -2.36]
      - [0.0200, -3.49]
      - [0.0225, -4.33]
      - [0.0250, -4.96]
      - [0.0275, -5.41]
      - [0.0300, -5.72]
      - [0.0325, -5.93]
      - [0.0350, -6.05]
      - [0.0375, -6.10]
      - [0.0400, -6.10]
      - [0.0425, -6.07]
      - [0.0450, -6.00]
      - [0.0475, -5.91]
      - [0.0500, -5.80]
      - [0.0600, -5.23]
      - [0.0800, -3.92]
      - [0.1000, -2.64]
      - [0.1200, -1.48]
      - [0.1400, -0.44]
      - [0.1600, 0.50]
      - [0.1800, 1.37]
      - [0.2000, 2.16]
      - [0.2200, 2.90]
      - [0.2400, 3.60]
      - [0.2600, 4.26]
      - [0.2800, 4.88]
      - [0.3000, 5.48]
      - [0.3200, 6.06]
      - [0.3400, 6.61]
      - [0.3600, 7.16]
      - [0.3800, 7.68]
      - [0.4000, 8.20]
      - [0.4200, 8.72]
      - [0.4400, 9.22]
      - [0.4600, 9.72]
      - [0.4800, 10.23]
      - [0.5000, 10.73]
reproduce:
  command: python3 findings/code/tyc-901-644-1-dark-companion-uv/analysis.py
  files:
  - path: findings/code/tyc-901-644-1-dark-companion-uv/analysis.py
    label: Recomputes every number from the tables (no downloads, about 10 s)
  - path: findings/code/tyc-901-644-1-dark-companion-uv/fetch.py
    label: Downloads all tables again from Gaia, MAST and GitHub (about 5 min)
  - path: findings/code/tyc-901-644-1-dark-companion-uv/figure.py
    label: Draws the figure
  - path: findings/code/tyc-901-644-1-dark-companion-uv/results.json
    label: Output of analysis.py
  - path: findings/code/tyc-901-644-1-dark-companion-uv/joint_test.py
    label: Tests mass and light together, on the published orbit and on the epoch data
  - path: findings/code/tyc-901-644-1-dark-companion-uv/joint_results.json
    label: Output of joint_test.py
  - path: findings/code/tyc-901-644-1-dark-companion-uv/star.csv
    label: The star in Gaia DR4/DR3, 2MASS and GALEX
  - path: findings/code/tyc-901-644-1-dark-companion-uv/orbit_dr4.csv
    label: Gaia DR4 AstroSpectroSB1 orbit with its correlation vector
  - path: findings/code/tyc-901-644-1-dark-companion-uv/rv_epochs.csv
    label: 31 Gaia DR4 epoch velocities
  - path: findings/code/tyc-901-644-1-dark-companion-uv/neighbours.csv
    label: 1,157 same-colour stars within 100 pc with GALEX and Gaia activity data
  - path: findings/code/tyc-901-644-1-dark-companion-uv/mks_sample.csv
    label: 4,024 stars within 100 pc with the same infrared brightness
  - path: findings/code/tyc-901-644-1-dark-companion-uv/montreal_da.csv
    label: Montreal hydrogen white-dwarf colours (Bedard et al. 2020)
  - path: findings/code/tyc-901-644-1-dark-companion-uv/montreal_db.csv
    label: Montreal helium white-dwarf colours (Bedard et al. 2020)
  - path: findings/code/tyc-901-644-1-dark-companion-uv/README.md
    label: Data sources and methods
  repo: null
  data_inputs: Gaia DR4 gaia_source, nss_two_body_orbit, ap_rvs, ap_xp and DataLink EPOCH_PARAMETERS_RVS_SINGLE; Gaia DR3 gaia_source, astrophysical_parameters and the 2MASS cross-match; GALEX GR6/7 catalogue (MAST); Montreal white-dwarf tables via github.com/SihaoCheng/WD_models.
credit:
  observed_by: ESA Gaia (DR4, DR3), NASA GALEX, 2MASS
  measured_by: Cătălin (@carpati360), with Claude (Anthropic)
  found_by: 'Orbit: Gaia Collaboration, DR4. Ultraviolet excess and white-dwarf candidacy: Nayak, Ganguly & Chatterjee (2023). Companion mass, the exclusion of ordinary stars and the white-dwarf colour test: Cătălin (@carpati360), with Claude'
data:
  survey: Gaia, GALEX and 2MASS
  release: Gaia DR4; Gaia DR3; GALEX GR6/7 AIS; 2MASS PSC
  usage_rules: Public archive data
known_check:
  date: '2026-12-21'
  sources:
  - SIMBAD (CfA mirror; the CDS site was down) with its reference list
  - VizieR position search (CfA mirror; incomplete, the service then refused further queries)
  - Nayak, Ganguly & Chatterjee 2023 (MNRAS) supplementary tables, Zenodo 10149072
  - Li et al. 2025 (ApJS) Gaia XP white dwarf + main-sequence candidates, Zenodo 14411003
  - Nayak 2026 (A&A 709, A114) cross-match files, Zenodo 19270085
  - Gaia DR4 GAMS triage catalogue (Shahaf et al., arXiv:2612.15890)
  - Zenodo 24886963 (Gaia DR4 neutron-star and mass-gap candidates with epoch re-fits)
  - Zenodo search for the Gaia and Tycho numbers
  - 'NASA ADS full text, run by Cătălin on 21 Dec 2026: full:"TYC 901-644-1", full:"3722651565094601600", full:"J14040420+0834516", full:"J140404.2+083452" and object:"TYC 901-644-1", no filters'
  - web search
  - Skydex
  result: 'SIMBAD lists the star only as a high proper-motion star, with three catalogue references and no binary note. Nayak, Ganguly & Chatterjee (2023) list it (GALEX J140404.2+083452) as one of 163 white dwarf + main-sequence candidates within 100 pc whose spectral energy distribution could not be fitted; they give no parameters for it. So the ultraviolet excess and the white-dwarf candidacy are theirs. The star is not in Li et al. (2025), not in the Nayak (2026) cross-match files (that study uses near-UV-only sources), not in Zenodo 24886963, and not named in the GAMS paper, which counts it only among about 500 dark companions above 0.9 Msun. All five NASA ADS full-text searches returned nothing, including the GALEX name under which Nayak et al. list it, so ADS does not index their star table and cannot see entries kept only in data tables. No report found of its companion mass or of the white-dwarf colour test. Not checked: the Jackim, Heyl & Richer (2024) GALEX-Gaia catalogue (arXiv:2404.07388), and arXiv:2605.13112.'
reported_to: not yet
---

TYC 901-644-1 (Gaia DR4 3722651565094601600) is a K dwarf of magnitude G = 11.4 at 78 pc. Gaia DR4 gives it a combined astrometric and velocity orbit (AstroSpectroSB1): 1,757-day period, eccentricity 0.77. Gaia adopts that orbit with acceleration terms that are consistent with zero, so there is no sign of a third body on longer periods. Nayak, Ganguly & Chatterjee (2023, [doi:10.1093/mnras/stad3580](https://doi.org/10.1093/mnras/stad3580)) had already listed it as a white dwarf + main-sequence candidate from its GALEX ultraviolet excess. They could not fit it and gave no parameters. What is new here is the companion's mass, the proof that it is not one or two ordinary stars, and the finding that its ultraviolet light does not fit a single white dwarf of that mass.

## Evidence
**1. The orbit is real and the companion is dark.** Fitting only the systemic velocity and the semi-amplitude to the 31 Gaia DR4 velocities, with the orbit shape fixed to the astrometric solution, gives K = 19.91 ± 0.54 km/s (chi2 = 25.9 for 29 degrees of freedom). If the companion gives no light, the astrometric orbit predicts 20.30 km/s. The orbit measured from positions and the one measured from velocities agree.

**2. Not ordinary stars.** In 200,000 draws from the full 14-parameter covariance of the Gaia solution, the companion gives -1.2% of the G light (median; 16-84%, -2.6% to +0.1%). Requiring the share to be zero or more, its 95% upper limit is 1.9%. One main-sequence star of 0.87 Msun or more (every draw) would be at least 3.6 times brighter than the whole system. Two equal stars, each half the mass, would give 48% (39-59%) of the light; no draw allows that. A white dwarf with an M-dwarf partner would need the M dwarf below 0.23 Msun (95%), so the white dwarf above about 0.84 Msun.

**3. The distance is secure.** The orbit alone, through the ratio of the astrometric and velocity sizes, gives a parallax of 13.06 (12.79-13.34) mas, against 12.80 mas from Gaia (bias-corrected).

**4. Ultraviolet.** GALEX AIS sees the star 0.5 arcsec from its Gaia position (moved back to 2007) at NUV = 16.50 ± 0.02 and FUV = 18.24 ± 0.08. Among 554 same-colour stars within 100 pc with a GALEX match, the median NUV - G is 8.06; the star has 5.08, about 15.6 times the usual near-UV. In far-UV only 2 of the 62 detected neighbours are as bright for their G, and both have FUV - NUV of 1.2 or less, as expected if they also have hot companions. Ordinary neighbours have FUV - NUV of about 4.0; the star has 1.75.

**5. The K dwarf is not unusually active.** Its Gaia DR3 calcium-triplet activity index is 0.0297 ± 0.0009 nm; 30.6% of 1,036 same-colour neighbours score higher. Gaia XP shows no H-alpha emission (equivalent width -0.003 ± 0.014 nm), and Gaia flags the star as not variable. So the ultraviolet most likely comes from the companion side.

**6. No single heavy white dwarf fits.** After removing the K dwarf's expected ultraviolet, the companion has M_NUV = 12.11 ± 0.02 and M_FUV = 13.84 ± 0.10, so FUV - NUV = 1.73. Montreal hydrogen (DA) models of 0.9-1.3 Msun give chi2 = 230-420 for these two bands; at 1.0 Msun the best model has FUV - NUV of about 0.0. One DA fits only at 0.4 Msun (10,810 K, chi2 = 0.8). Helium (DB) models fit only at 0.2-0.3 Msun and give chi2 = 70-240 at 0.9-1.3 Msun.

## Measured
| Quantity | Value |
|---|---|
| Position (J2017.5) | 211.017692, +8.581252 |
| G; BP - RP (DR4) | 11.416; 1.227 |
| Parallax (DR4 orbit solution) | 12.744 ± 0.019 mas; 12.802 after the DR4 bias term (78.1 pc) |
| Period; eccentricity | 1757.45 ± 1.78 d; 0.7712 ± 0.0038 |
| Inclination; photocentre orbit | 106.52 ± 0.11 deg; 27.88 ± 0.21 mas |
| K (DR4; own fit) | 19.91 ± 0.44; 19.91 ± 0.54 km/s |
| Systemic velocity (own fit) | 11.43 ± 0.22 km/s |
| Mass function (from velocities and i) | 0.420 (0.389-0.453) Msun |
| K dwarf mass (Mann et al. 2019, M_Ks = 4.78) | 0.628 (0.616-0.641) Msun |
| Companion mass | 1.06 (1.02-1.11); 2 sigma 0.97-1.16 Msun; P(below 1 Msun) = 9% |
| Companion mass from positions instead | 1.10 (1.08-1.12) Msun |
| 2MASS J, H, Ks | 9.891, 9.396, 9.247 |
| GALEX NUV, FUV (AIS, 223 s and 111 s) | 16.50 ± 0.02, 18.24 ± 0.08 |
| Gaia GSP-Spec Teff, log g, [M/H] | 4767 K, 4.81, -0.05 |
| Closest approaches | 2024-03-26 ± 2.5 d; 2029-01-16 ± 4.3 d; 2033-11-09 ± 6.1 d |

## Inferred
- **The companion is probably made of one or more white dwarfs.** It is about as heavy as the Sun, dark in visible light and bright in ultraviolet.
- **But not a single white dwarf of that mass.** A white dwarf of 1 Msun is small, so to give this much near-UV it would have to be hot, and then its far-UV would be much brighter than seen.
- **Two white dwarfs remain possible, if they are heavier than our central value.** They fit the two ultraviolet bands for every mass split we tried, and would give 1.8-1.9% of the G light. In this orbit the mass and the light share are tightly linked (correlation 0.96), so they must be tested together, as Tharindu Jayasinghe pointed out. Two equal white dwarfs then fit best at a total of 1.17 Msun with the published orbit (cost 5.3 in chi2, against 0.9 for no light) and at 1.13 Msun with the Gaia epoch data themselves (1.9 against 0.2). That is about 1.3-2 sigma worse than a companion with no light: slightly disfavoured, not excluded.
- **A heavy white dwarf (1.0-1.1 Msun, about 12,500-12,900 K) could give the far-UV** if the K dwarf itself made the rest of the near-UV. That needs NUV - G of 5.6-5.7 from the K dwarf, which 5 of 554 neighbours reach; its normal activity index argues against it.

## Confidence
- **Dark companion of about 1.06 Msun:** high. Positions and velocities agree, and ordinary stars are excluded at every draw. If the light share is required to be zero or more, the median mass becomes 1.13 (1.11-1.16) Msun.
- **Checked by another author:** Tharindu Jayasinghe refitted the Gaia epoch positions and spectra ([follow-up](https://skydex.org/tyc-901-644-1-dark-companion-uv#followup-joint-mass-light-and-rvs-forecast)) and confirms the orbit and the heavy unseen companion.
- **Ultraviolet from the system:** high. It is the only GALEX source within 14 arcsec, and the nearest other Gaia source (G = 20.2, 14 arcsec) is far too faint.
- **Checked independently:** another AI model, working blind from the catalogue numbers and the GALEX images, got the same K-dwarf mass (0.628 Msun), companion mass (1.064 ± 0.044 Msun), light share (-1.2 ± 1.6%), orbit parallax (13.06 ± 0.32 mas), periastron dates, and the same white-dwarf result (one hydrogen white dwarf fits only at 0.39 Msun; at 1.0-1.1 Msun the models are 1.8 mag too bright in far-UV).
- **What the companion is:** open. The single-white-dwarf test uses two broad-band points and model colours, and the K dwarf's own far-UV is only bounded (we subtract half of the brightest far-UV seen among ordinary-coloured neighbours, plus or minus half).

## Left out
- The K dwarf is fainter and bluer than almost all stars with the same infrared brightness. It is bluer than 99.6% of 4,024 stars within 100 pc with the same M_Ks in BP - RP (1.221 vs median 1.655) and in G - Ks, and than 99.2% in J - Ks, which a white dwarf hardly affects. At its colour it is 0.57 mag below the median of 1,157 neighbours (0.8% are fainter). It would need a parallax of 9.86 mas to look normal, which the orbit excludes (11.6 sigma). Gaia spectroscopy gives near-solar metallicity, so a metal-poor star is not the answer. We do not know the reason. It also widens the K dwarf's mass: Gaia FLAME gives 0.72-0.76 Msun, which would raise the companion to about 1.13-1.16 Msun.
- Gaia DR3 gives this star a parallax of 11.74 mas from a single-star solution; it is wrong because of the orbit and is not used.
- No model with a magnetic, carbon or mixed-atmosphere white dwarf was tried.
- GALEX observed the field twice: near-UV in May 2005, and near-UV and far-UV together in May 2007. An independent look at the images found no change in near-UV between the two visits (+0.02 ± 0.07 mag); one far-UV visit cannot test far-UV variability.

## Open questions
- What is the hot companion? An ultraviolet spectrum, or new near- and far-UV photometry taken at the same time, would separate one, two or more white dwarfs.
- Optical velocities around the next closest approach (January 2029) would refine the masses. The velocity falls by about 40 km/s in four months (early December 2028 to late March 2029), 29 of them within six weeks. The follow-up by Tharindu Jayasinghe gives a daily forecast.
- Why is the K dwarf so compact for its brightness? A high-resolution spectrum would test its metallicity and activity.

## Reproduce
`python3 findings/code/tyc-901-644-1-dark-companion-uv/analysis.py` (numpy; about 10 s) recomputes the numbers above from the attached tables and writes `results.json`; `joint_test.py` (numpy, scipy; about 20 s) does the joint test of mass and light, and the velocity change. `fetch.py` downloads all tables again (about 5 minutes); a fresh download and rerun gave the same results. `figure.py` draws the figure.

## Corrections
- 2026-12-24: **Two-white-dwarf test corrected, thanks to Tharindu Jayasinghe (@tjayasinghe, PR #2872).** We had compared a pair held at 1.06 Msun with a light limit averaged over all masses, and wrote that 5.6% of draws reach the pair's light. Mass and light are linked, so that number was not meaningful and is removed. Our own code reproduces his result (1.17 Msun, chi2 cost 5.3; 65.9 if held at 1.063), and a direct fit to the Gaia epoch data gives 1.13 Msun.
- 2026-12-24: **Light shares corrected.** We had divided by the K dwarf's light instead of the observed total. One ordinary star: 78% became "brighter than the whole system"; an equal pair of ordinary stars: 32% became 48%; two white dwarfs at 1.06 Msun: 1.84-1.99% became 1.88-2.03%. Ordinary stars are excluded even more clearly.
- 2026-12-24: **Velocity change corrected.** The 40 km/s change takes about four months, not "weeks".
