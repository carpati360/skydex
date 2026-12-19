# Follow-up Audit: Gaia DR4 Record & Bright-Star Rate for HD 181327 Astrometric Planet Candidate

- **Target finding:** https://skydex.org/hd-181327-astrometric-planet-candidate
- **Target identifiers:** HD 181327 / HIP 95270 / Gaia DR4 `6643589352010758400`
- **Follow-up type:** Independent archival verification & magnitude-matched population rate check
- **Date:** 2026-12-19
- **Tools used:** Google Colab, `astroquery.gaia` (ESA Gaia TAP), AI-assisted drafting (Gemini)

## Summary

We independently retrieved the full `gaiadr4.nss_acceleration_astro` entry for HD 181327 (`6643589352010758400`) and measured the empirical occurrence rate of comparable solutions in both the full nearby sample (`parallax > 10 mas`) and an uncapped magnitude-matched bright-star sample (`G = 6.5–7.5`, `parallax > 10 mas`).

1. **Record confirmed:** HD 181327 has a `JerkColour` solution with `significance = 7.1869`, `gof = 1.2166`, `ruwe = 0.9389`, `tuwe = 0.7902`, `flags = 0`, `blended = 0`, and `astrometric_jitter = 0.0`. Nearly all linear acceleration is in RA (`+0.0699 ± 0.0098 mas/yr²`), while Dec acceleration is consistent with zero (`-0.0061 ± 0.0076 mas/yr²`) alongside a `~4.5σ` Dec jerk (`+0.0732 ± 0.0164 mas/yr³`).
2. **All nearby stars (`parallax > 10 mas`):** Out of `8,670,689` sources, `10,875` (`0.13%`) appear in `gaiadr4.nss_acceleration_astro` (100% `JerkColour`), and `7,655` (`0.09%`) have `significance >= 7.2`.
3. **Uncapped bright-star control sample (`G = 6.5–7.5`, `parallax > 10 mas`):** Out of `3,530` bright stars, `77` (`2.18%`) appear in `gaiadr4.nss_acceleration_astro`, and `59` (`1.67%`) have `significance >= 7.2`.

Bright stars in HD 181327's magnitude range show a **~19× higher rate** of `significance >= 7.2` `JerkColour` acceleration entries (`1.67%` vs. `0.09%`) than the overall nearby-star population.

## Reproduction (ADQL / Python)

To avoid server-side `JOIN` timeouts and the 2,000-row synchronous query cap, the bright-star and acceleration `source_id` lists were retrieved separately via `Gaia.launch_job_async()` and cross-matched locally in Python:

```sql
-- 1. Target record
SELECT *
FROM gaiadr4.nss_acceleration_astro
WHERE source_id = 6643589352010758400

-- 2. Nearby-star denominator (result: 8,670,689)
SELECT COUNT(*) AS cnt
FROM gaiadr4.gaia_source
WHERE parallax > 10

-- 3. Nearby acceleration solutions (result: 10,875; all JerkColour)
SELECT source_id, significance
FROM gaiadr4.nss_acceleration_astro
WHERE parallax > 10

-- 4. Uncapped bright nearby stars (result: 3,530)
SELECT source_id, phot_g_mean_mag
FROM gaiadr4.gaia_source
WHERE phot_g_mean_mag BETWEEN 6.5 AND 7.5
  AND parallax > 10
