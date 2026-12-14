// 2017 HT119, Rubin X05. Run with Node.js. No network or dependencies.
// MPEC 2026-X26: https://www.minorplanetcenter.net/mpec/K26/K26X26.html
// NASA/JPL Horizons solution #1, X05, astrometric ICRF, UTC to nearest second.
// https://ssd.jpl.nasa.gov/api/horizons.api?format=text&COMMAND=%27DES%3D2017%20HT119%3B%27&OBJ_DATA=NO&MAKE_EPHEM=YES&EPHEM_TYPE=OBSERVER&CENTER=%27X05%40399%27&TLIST=%272025-07-12%2004%3A25%3A17%27,%272025-07-12%2005%3A00%3A23%27,%272025-07-19%2023%3A18%3A34%27,%272025-07-19%2023%3A35%3A07%27&QUANTITIES=%271%27&ANG_FORMAT=DEG&EXTRA_PREC=YES
// Day in July 2025, seconds of RA (16h 46m), signed Dec degrees,
// absolute arcminutes and arcseconds, JPL RA and Dec (degrees).
const obs=[[12.184219,21.408,-32,0,18.04,251.589200092,-32.004987790],
           [12.208596,21.351,-32,0,17.72,251.588942922,-32.004925610],
           [19.971229,3.132,-31,59,6.91,251.513081996,-31.985229247],
           [19.982720,3.114,-31,59,6.69,251.512975101,-31.985200239]];
const rad = Math.PI / 180;
function separation(ra, dec, ra2, dec2) {
  const x = Math.sin((dec2-dec)*rad/2);
  const y = Math.sin((ra2-ra)*rad/2);
  const h = x*x + Math.cos(dec*rad)*Math.cos(dec2*rad)*y*y;
  return 7200*Math.asin(Math.sqrt(h))/rad;
}
const results = obs.map(([day, sec, deg, min, arcsec, jra, jdec]) => {
  const ra = 15*(16 + 46/60 + sec/3600);
  const dec = deg - min/60 - arcsec/3600;
  const utc = new Date(Date.UTC(2025,6,1)+1000*Math.round((day-1)*86400));
  const gap = separation(ra, dec, 251.589, -32.005);
  const residual = separation(ra, dec, jra, jdec);
  const expected = day < 13 ? "251.589 -32.005" : "251.513 -31.985";
  if (ra.toFixed(3)+" "+dec.toFixed(3) !== expected || residual > 0.13)
    throw Error("Input check failed for "+utc.toISOString());
  return [utc.toISOString(),ra.toFixed(7),dec.toFixed(7),gap.toFixed(3),residual.toFixed(3)];
});
console.log("UTC,RA_deg,Dec_deg,to_summary_arcsec,to_Horizons_arcsec");
for (const row of results) console.log(row.join(","));
