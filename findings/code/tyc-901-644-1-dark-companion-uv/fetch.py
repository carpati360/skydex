"""Download every input table used by analysis.py (Python 3 standard library only).

Run once: python3 fetch.py   (about 3-5 minutes; Gaia TAP sometimes answers 503, the script retries)
It writes the CSV files that sit next to it. analysis.py needs no network.

Sources: Gaia DR4 and DR3 archive (ESA, gea.esac.esa.int), GALEX GR6/7 AIS catalogue (MAST),
2MASS PSC via the Gaia DR3 cross-match, Montreal white-dwarf cooling/colour tables (Bedard et al. 2020)
as packaged in github.com/SihaoCheng/WD_models (commit 52aaa6f).
"""
import csv, io, json, math, time, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
SID = 3722651565094601600
TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
UA = {"User-Agent": "skydex-tyc-901-644-1/1.0"}


def get(url, data=None, tries=6, timeout=180):
    for k in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers=UA)
            return urllib.request.urlopen(req, timeout=timeout).read()
        except Exception as exc:  # Gaia TAP answers 503 now and then
            if k == tries - 1:
                raise
            print("  retry after", exc)
            time.sleep(10 * (k + 1))


def tap(query):
    body = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": query}).encode()
    rows = list(csv.DictReader(io.StringIO(get(TAP, body).decode())))
    return rows


def write(name, rows, fields=None):
    fields = fields or list(rows[0].keys())
    with open(HERE / name, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {name}: {len(rows)} rows")


# ---------- 1. the star itself ----------
star = tap(f"""SELECT source_id, ra, dec, parallax, parallax_error, tentative_parallax_bias, pmra, pmdec,
 phot_g_mean_mag, bp_rp, ruwe, phot_variable_flag FROM gaiadr4.gaia_source WHERE source_id={SID}""")[0]
orb = tap(f"""SELECT * FROM gaiadr4.nss_two_body_orbit WHERE source_id={SID} AND solution_type='AstroSpectroSB1'""")[0]
keep = ["solution_type", "parallax", "parallax_error", "period", "period_error", "t_periastron", "t_periastron_error",
        "eccentricity", "eccentricity_error", "inclination", "inclination_error", "arg_periastron", "arg_periastron_error",
        "pos_ascending_node", "pos_ascending_node_error", "semi_major_axis", "semi_major_axis_error",
        "center_of_mass_velocity", "center_of_mass_velocity_error", "semi_amplitude_primary",
        "semi_amplitude_primary_error", "pmra", "pmra_error", "pmdec", "pmdec_error", "ra_error", "dec_error",
        "correlations", "rv_n_good_obs_primary", "flags"]
write("orbit_dr4.csv", [{k: orb[k] for k in keep}], keep)

ap = {}
for table, cols in [("gaiadr4.ap_rvs", "teff_gspspec_calib, logg_gspspec_calib, mh_gspspec_calib, alphafe_gspspec_calib, radius_flame_spec, lum_flame_spec, mass_flame_spec"),
                    ("gaiadr4.ap_xp", "teff_gspphot, mh_gspphot, radius_flame, lum_flame, mass_flame, ew_espels_halpha, ew_espels_halpha_uncertainty")]:
    ap.update(tap(f"SELECT {cols} FROM {table} WHERE source_id={SID}")[0])
ap.update(tap(f"""SELECT activityindex_espcs, activityindex_espcs_uncertainty FROM gaiadr3.astrophysical_parameters
 WHERE source_id={SID}""")[0])
tm = tap(f"""SELECT t.j_m, t.j_msigcom, t.h_m, t.h_msigcom, t.ks_m, t.ks_msigcom, t.ph_qual
 FROM gaiadr3.tmass_psc_xsc_best_neighbour AS x
 JOIN gaiadr3.tmass_psc_xsc_join AS j ON j.clean_tmass_psc_xsc_oid=x.clean_tmass_psc_xsc_oid
 JOIN gaiadr1.tmass_original_valid AS t ON t.designation=j.original_psc_source_id WHERE x.source_id={SID}""")[0]
d3 = tap(f"SELECT phot_g_mean_mag AS dr3_g, bp_rp AS dr3_bp_rp, parallax AS dr3_parallax FROM gaiadr3.gaia_source WHERE source_id={SID}")[0]
star.update(ap); star.update(tm); star.update(d3)

# epoch radial velocities (Gaia DR4 DataLink)
q = urllib.parse.urlencode({"RETRIEVAL_TYPE": "EPOCH_PARAMETERS_RVS_SINGLE", "ID": str(SID), "RELEASE": "Gaia DR4", "FORMAT": "csv"})
txt = get("https://gea.esac.esa.int/data-server/data?" + q).decode()
rv = [r for r in csv.DictReader(io.StringIO(txt)) if r.get("rv_validity_flag", "").lower() in ("true", "1")]
write("rv_epochs.csv", rv, ["transit_id", "obs_time_rv", "radial_velocity", "radial_velocity_error"])


# ---------- 2. GALEX ----------
def galex_nearest(ra, dec, pmra, pmdec, radius_deg=0.004):
    """Nearest GALEX AIS/MIS/... source to the Gaia position moved back to 2007.0 (GALEX mid-mission)."""
    dt = 2007.0 - 2017.5  # DR4 reference epoch J2017.5
    ra7 = ra + pmra * dt / 3.6e6 / math.cos(math.radians(dec))
    de7 = dec + pmdec * dt / 3.6e6
    req = {"service": "Mast.Galex.Catalog", "format": "json", "params": {"ra": ra7, "dec": de7, "radius": radius_deg}, "pagesize": 50}
    js = json.loads(get("https://mast.stsci.edu/api/v0/invoke", urllib.parse.urlencode({"request": json.dumps(req)}).encode(), timeout=120))
    best = None
    for r in js.get("data", []):
        d = 3600 * math.hypot((r["ra"] - ra7) * math.cos(math.radians(de7)), r["dec"] - de7)
        if best is None or d < best[0]:
            best = (d, r)
    if best is None:
        return {"galex_sep": "", "nuv": "", "nuv_err": "", "fuv": "", "fuv_err": "", "nuv_artifact": "", "fuv_artifact": "", "nuv_exptime": "", "fuv_exptime": ""}
    d, r = best
    g = lambda k: "" if r.get(k) in (None, -999, -999.0) else r.get(k)
    return {"galex_sep": round(d, 3), "nuv": g("nuv_mag"), "nuv_err": g("nuv_magerr"), "fuv": g("fuv_mag"), "fuv_err": g("fuv_magerr"),
            "nuv_artifact": g("nuv_artifact"), "fuv_artifact": g("fuv_artifact"), "nuv_exptime": g("nuv_exptime"), "fuv_exptime": g("fuv_exptime")}


star.update(galex_nearest(float(star["ra"]), float(star["dec"]), float(star["pmra"]), float(star["pmdec"])))
write("star.csv", [star])

# ---------- 3. same-colour main-sequence stars within 100 pc ----------
nb = tap(f"""SELECT source_id, ra, dec, pmra, pmdec, parallax, phot_g_mean_mag, bp_rp FROM gaiadr4.gaia_source
 WHERE parallax > 10 AND parallax_over_error > 20 AND ruwe < 1.4 AND bp_rp BETWEEN 1.207 AND 1.247
 AND phot_g_mean_mag + 5*LOG10(parallax/100.) BETWEEN 5.0 AND 8.0 AND source_id != {SID}""")
print("same-colour neighbours:", len(nb))
act = {}
ids = [r["source_id"] for r in nb]
for i in range(0, len(ids), 300):
    for r in tap("SELECT source_id, activityindex_espcs FROM gaiadr3.astrophysical_parameters WHERE source_id IN (" + ",".join(ids[i:i + 300]) + ")"):
        act[r["source_id"]] = r["activityindex_espcs"]
with ThreadPoolExecutor(8) as pool:
    gal = list(pool.map(lambda r: galex_nearest(float(r["ra"]), float(r["dec"]), float(r["pmra"]), float(r["pmdec"])), nb))
for r, g in zip(nb, gal):
    r.update(g)
    r["activityindex_espcs"] = act.get(r["source_id"], "")
write("neighbours.csv", nb)

# ---------- 4. stars with the same infrared brightness (M_Ks 4.68-4.88) within 100 pc ----------
mk = tap("""SELECT g.source_id, g.phot_g_mean_mag, g.bp_rp, g.parallax, t.j_m, t.h_m, t.ks_m
 FROM gaiadr3.gaia_source AS g
 JOIN gaiadr3.tmass_psc_xsc_best_neighbour AS x ON x.source_id=g.source_id
 JOIN gaiadr3.tmass_psc_xsc_join AS j ON j.clean_tmass_psc_xsc_oid=x.clean_tmass_psc_xsc_oid
 JOIN gaiadr1.tmass_original_valid AS t ON t.designation=j.original_psc_source_id
 WHERE g.parallax>10 AND g.parallax_over_error>20 AND g.ruwe<1.4
 AND t.ks_m + 5*LOG10(g.parallax/100.) BETWEEN 4.68 AND 4.88 AND t.ph_qual LIKE 'AAA%'""")
write("mks_sample.csv", mk)

# ---------- 5. Montreal white-dwarf colour tables ----------
base = "https://raw.githubusercontent.com/SihaoCheng/WD_models/52aaa6faf43ada11aa945d4677e1a575717d1476/Montreal_atm_grid_2021/"
for kind in ("DA", "DB"):
    out = []
    for m10 in range(2, 14):
        lines = get(base + f"Table_Mass_{m10 / 10:.1f}_{kind}").decode().splitlines()
        hdr = lines[1].split()
        for line in lines[2:]:
            p = line.split()
            if len(p) < len(hdr) or line.startswith("#"):
                continue
            d = dict(zip(hdr, p))
            out.append({"mass": m10 / 10, "teff": d["Teff"], "logg": d["logg"], "G3": d["G3"], "NUV": d["NUV"], "FUV": d["FUV"], "age_yr": d["Age"]})
    write(f"montreal_{kind.lower()}.csv", out)
print("done")
