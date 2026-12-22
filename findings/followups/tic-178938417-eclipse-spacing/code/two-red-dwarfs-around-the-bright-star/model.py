"""Joint model of TIC 178938417: Gaia DR4 epoch positions and velocities of the bright
star, and TESS eclipse times, widths and depths of the faint pair, under three-body gravity."""
import csv, collections, ctypes, os, subprocess, tempfile
import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.environ.get("TRIPLE_DATA", os.path.join(HERE, "data"))
WINDOWS = os.environ.get("TRIPLE_WINDOWS", os.path.join(HERE, *[".."] * 4, "code", "tic-178938417-eclipse-spacing", "results"))
SO = os.path.join(tempfile.gettempdir(), "tic178938417_triple.so")
if not os.path.exists(SO) or os.path.getmtime(SO) < os.path.getmtime(os.path.join(HERE, "triple.c")):
    subprocess.run(["gcc", "-O3", "-march=native", "-ffast-math", "-shared", "-fPIC", os.path.join(HERE, "triple.c"), "-o", SO, "-lm"], check=True)
L = ctypes.CDLL(SO)
dp = ctypes.POINTER(ctypes.c_double)
L.run.argtypes = [dp, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int, dp, dp]
L.settide.argtypes = L.setltt.argtypes = [ctypes.c_int]
L.setcq.argtypes = [ctypes.c_double] * 3
L.shape.argtypes = [ctypes.c_double] * 4 + [dp, dp]
GG, KMS = 2.959122082855911e-4, 1731.4568368
REL, K2 = 1.0, 0.14              # relativity on; apsidal constant of a fully convective star (sets the tides)
T0, NSTEP = 1439.0, 90           # osculation epoch (BJD - 2457000); steps per inner orbit, shorter near closest approach
RSUN = 0.00465047                # au
BT = -1802.5                     # Gaia days from J2010.0 -> BJD - 2457000


def rows(f):
    return list(csv.DictReader(open(f)))


# ---------- Gaia ----------
def load_gaia(ja=0.05, jr=0.2):
    r = [x for x in rows(f"{DATA}/rv.csv") if x["rv_validity_flag"] == "True"]
    tr, v, ev = (np.array([float(x[k]) for x in r]) for k in ("obs_time_rv", "radial_velocity", "radial_velocity_error"))
    a = [x for x in rows(f"{DATA}/ast.csv") if x["used"] == "1"]
    f = lambda k: np.array([float(x[k]) for x in a])
    t = (f("t_ns") + f("bary_ns")) / 86400e9
    th, pf, al, er = np.radians(f("theta")), f("plxf"), f("al"), f("err")
    tid = np.array([x["transit"] for x in a])
    b = []
    for u in np.unique(tid):
        j = tid == u
        w = 1 / er[j] ** 2
        m = lambda q: (w * q[j]).sum() / w.sum()
        y = al[j]
        b.append([m(t), m(th), m(pf), m(al), max(y.std(ddof=1) / np.sqrt(j.sum()), 0.03) if j.sum() > 3 else 0.15])
    b = np.array(b)
    b = b[np.argsort(b[:, 0])]
    return dict(tr=tr + BT, v=v, ev=np.hypot(ev, jr), t=b[:, 0] + BT, s=np.sin(b[:, 1]), c=np.cos(b[:, 1]),
                pf=b[:, 2], al=b[:, 3], ea=np.hypot(b[:, 4], ja))


# ---------- eclipses, re-measured from the published raw-flux windows ----------
def profile(p, x):
    c, w, k, d, b0, b1, b2 = p
    return b0 + b1 * x + b2 * x * x - d * np.exp(-np.log(2) * np.abs((x - c) / w) ** k)


def load_eclipses():
    W = collections.defaultdict(list)
    for r in rows(f"{WINDOWS}/windows.csv"):
        W[(int(r["s"]), int(r["n"]), r["k"])].append((float(r["dt"]), float(r["rel"])))
    out = []
    for (s, n, k), a in sorted(W.items()):
        a = np.array(a)
        x, y = a[:, 0], a[:, 1] * 1e3
        y = y - np.median(y)
        w0 = 0.011 if k == "A" else 0.05
        best = None
        for c0 in np.linspace(-0.02, 0.02, 9):
            q = least_squares(lambda p: profile(p, x) - y, [c0, w0, 2, 5, 0, 0, 0], loss="soft_l1", f_scale=0.6,
                              bounds=([-0.05, 0.004, 1.2, 0, -20, -200, -400], [0.05, 0.09, 8, 20, 20, 200, 400]))
            if best is None or q.cost < best.cost:
                best = q
        r = profile(best.x, x) - y
        sg = 1.4826 * np.median(abs(r))
        m = len(r) // 10
        red = max(1, r[:m * 10].reshape(m, 10).mean(1).std() / (sg / np.sqrt(10)))
        C = np.linalg.inv(best.jac.T @ best.jac) * (sg * red) ** 2
        centre = 1442.996 + 5.97535 * n - (2.53 if k == "B" else 0)
        out.append((s, n, 0 if k == "A" else 1, centre + best.x[0], np.sqrt(C[0, 0]), 2 * best.x[1],
                    2 * np.sqrt(C[1, 1]), best.x[3], np.sqrt(C[3, 3])))
    return np.array(out)


# ---------- model ----------
NAMES = ("M3 Mp q P1 h k TA i1 O1 P2 e2 T2 i2 O2 w2 beta R0 R1 cq").split()
SCALE = np.array([.05, .02, .1, .0005, .01, .01, .001, .3, 3., 15., .003, 1., .3, .5, .5, .01, .02, .02, 1.])
LO = np.array([.4, .2, .3, 5.9, -.9, -.9, 1442.8, 60, -400, 1500, .2, 1240, 20, 100, 100, -.1, .05, .05, 0.])
HI = np.array([1.8, 1.2, 3., 6.05, .9, .9, 1443.2, 120, 800, 9000, .95, 1400, 85, 400, 400, .2, .8, .8, 300.])


def kepler(M, e):
    M = np.mod(M + np.pi, 2 * np.pi) - np.pi
    E = M + e * np.sin(M)
    for _ in range(40):
        d = (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
        E = E - d
        if np.max(np.abs(d)) < 1e-12:
            break
    return E


def rel_orbit(t, P, e, T, i, O, w, Mt):
    """bright star minus pair: x north, y east, z away; au and au/day"""
    n = 2 * np.pi / P
    a = (GG * Mt / n ** 2) ** (1 / 3)
    E = kepler(n * (t - T), e)
    q = np.sqrt(1 - e * e)
    X, Y, ed = a * (np.cos(E) - e), a * q * np.sin(E), n / (1 - e * np.cos(E))
    VX, VY = -a * np.sin(E) * ed, a * q * np.cos(E) * ed
    cO, sO, cw, sw, ci, si = np.cos(O), np.sin(O), np.cos(w), np.sin(w), np.cos(i), np.sin(i)
    return ((cO * cw - sO * sw * ci) * X + (-cO * sw - sO * cw * ci) * Y,
            (sO * cw + cO * sw * ci) * X + (-sO * sw + cO * cw * ci) * Y,
            sw * si * X + cw * si * Y, sw * si * VX + cw * si * VY)


def nbody_args(p):
    M3, Mp, q, P1, h, k, TA, i1, O1, P2, e2, T2, i2, O2, w2 = p[:15]
    e1, w1 = np.hypot(h, k), np.arctan2(k, h)            # h = e cos w, k = e sin w (hot star relative to cool star)
    nu = np.pi / 2 - w1
    E = 2 * np.arctan2(np.sqrt(1 - e1) * np.sin(nu / 2), np.sqrt(1 + e1) * np.cos(nu / 2))
    M = E - e1 * np.sin(E) - 2 * np.pi * (TA - T0) / P1
    r = np.radians
    return np.array([Mp / (1 + q), Mp * q / (1 + q), M3, P1, e1, M, r(i1), r(O1), w1,
                     P2, e2, 2 * np.pi * (T0 - T2) / P2, r(i2), r(O2), r(w2)])


def eclipses(p, t1=4350., nstep=NSTEP):
    a = nbody_args(p)
    L.setcq(p[18] * 1e-9, REL, 6 * K2 * (p[2] * (p[16] * RSUN) ** 5 + (p[17] * RSUN) ** 5 / p[2]))   # spin >= 0 is free, tides are not
    o = np.zeros((4000, 5))
    n = L.run(a.ctypes.data_as(dp), T0, t1, p[3] / nstep, len(o), o.ctypes.data_as(dp), None)
    return o[:n]


def timing_error(p):
    """largest change of any eclipse time (min) when the step is cut by 2.5"""
    a, b = eclipses(p), eclipses(p, nstep=2.5 * NSTEP)
    assert len(a) == len(b)
    return 1440 * np.abs(a[:, 0] - b[:, 0]).max()


def solve(D, y, s):
    x = np.linalg.lstsq(D / s[:, None], y / s, rcond=None)[0]
    return x, (y - D @ x) / s


def gaia_parts(p, G):
    M3, Mp = p[0], p[1]
    Mt, f = M3 + Mp, Mp / (M3 + Mp)
    el = (p[9], p[10], p[11], np.radians(p[12]), np.radians(p[13]), np.radians(p[14]), Mt)
    x, y, _, _ = rel_orbit(G["t"], *el)
    ph = (f - p[15]) * (x * G["c"] + y * G["s"])         # photocentre displacement along scan, au
    dt = (G["t"] - 936.875) / 365.25
    D = np.c_[G["s"], G["c"], G["pf"] + ph, G["s"] * dt, G["c"] * dt]
    xa, ra = solve(D, G["al"], G["ea"])
    vz = rel_orbit(G["tr"], *el)[3] * f * KMS
    g = np.sum((G["v"] - vz) / G["ev"] ** 2) / np.sum(1 / G["ev"] ** 2)
    return xa, ra, g, (G["v"] - vz - g) / G["ev"]


def eclipse_parts(p, X, t1=4350., jit=0.15 / 1440, shapes=True):
    o = eclipses(p, t1)
    ev = [o[o[:, 1] == k] for k in (0, 1)]
    k, n = X[:, 2].astype(int), X[:, 1].astype(int)
    if min(len(ev[0]), len(ev[1])) <= n.max():
        return None
    m = np.array([ev[a][b] for a, b in zip(k, n)])
    rt = (X[:, 3] - m[:, 0]) / np.hypot(X[:, 4], jit)
    if not shapes:
        return rt, m
    fw, pk = np.zeros(len(X)), np.zeros(len(X))
    a, b = ctypes.c_double(), ctypes.c_double()
    for j in range(len(X)):
        R = (p[16], p[17]) if k[j] == 0 else (p[17], p[16])
        L.shape(R[0] * RSUN, R[1] * RSUN, m[j, 2], m[j, 3], ctypes.byref(a), ctypes.byref(b))
        fw[j], pk[j] = a.value, b.value
    # widths: discs are uniform here and the fitted profile is empirical, so each type may be off by a common 5%
    sw, sd = np.hypot(X[:, 6], 0.01 * X[:, 5]), np.hypot(X[:, 8], 0.02 * X[:, 7])
    rw, rd, lum = np.zeros(len(X) + 2), np.zeros(len(X)), []
    for q in (0, 1):
        j = k == q
        u = (np.sum(X[j, 5] * fw[j] / sw[j] ** 2) + 400) / (np.sum(fw[j] ** 2 / sw[j] ** 2) + 400)
        rw[:-2][j] = (X[j, 5] - u * fw[j]) / sw[j]
        rw[len(X) + q] = (u - 1) / .05
        den = np.sum(pk[j] ** 2 / sd[j] ** 2)
        l = np.sum(X[j, 7] * pk[j] / sd[j] ** 2) / den if den > 0 else 0
        rd[j] = (X[j, 7] - l * pk[j]) / sd[j]
        lum.append(l)
    return rt, rw, rd, m, lum


PRIOR = {0: (0.87, 0.05)}         # bright star; Gaia DR4 nss_masses gives 0.848 (0.823-0.874)


def residuals(p, G, X, prior=PRIOR, shapes=True):
    _, ra, _, rv = gaia_parts(p, G)
    e = eclipse_parts(p, X, shapes=shapes)
    if e is None:
        return np.full(len(ra) + len(rv) + len(X) * (3 if shapes else 1) + len(prior) + (4 if shapes else 2), 1e3)
    pr = [(p[k] - a) / s for k, (a, s) in prior.items()]
    # weak: radii of the pair follow a red-dwarf mass-radius relation R = 0.95 M + 0.03 to 10%
    m0, m1 = p[1] / (1 + p[2]), p[1] * p[2] / (1 + p[2])
    pr += [(p[16] / (0.95 * m0 + 0.03) - 1) / 0.10, (p[17] / (0.95 * m1 + 0.03) - 1) / 0.10]
    return np.r_[ra, rv, e[0], e[1], e[2], pr] if shapes else np.r_[ra, rv, e[0], pr]
