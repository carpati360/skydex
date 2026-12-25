#!/usr/bin/env python3
"""Fits a three-body model directly to the TESS light around all 17 transits of TIC 456769317.

    python3 light_curve_fit.py 1        first set of light curves (SPOC, TESS-SPOC and our own apertures)
    python3 light_curve_fit.py 2        second set (TARS and other apertures)
    python3 light_curve_fit.py 1 1000   a short test with 1000 steps

Needs numpy and a C compiler (gcc). The full run takes about 15 minutes on one core. It starts from the 200
orbits in orbits.csv, which came from the same fit, retunes itself three times during the first 35% of the
steps, and throws that part away. Star mass fixed at 0.95 Msun, everything else free.
"""
import csv
import ctypes
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
which = int(sys.argv[1]) if len(sys.argv) > 1 else 1
steps = int(sys.argv[2]) if len(sys.argv) > 2 else 5000
M, T0, END, WALKERS = 0.95, 1490.0, 4391.0, 40

lib_path = Path(tempfile.mkdtemp()) / "photodynamics.so"
subprocess.run(["gcc", "-O3", "-march=native", "-shared", "-fPIC", str(HERE / "photodynamics.c"), "-o", str(lib_path), "-lm"], check=True)
lib = ctypes.CDLL(str(lib_path))
dp, d = ctypes.POINTER(ctypes.c_double), ctypes.c_double
lib.chi2.argtypes, lib.chi2.restype = [dp, d, d, d, d, ctypes.c_int, dp, dp, dp, d], d

# light curves: one block of points per transit
rows = list(csv.DictReader(open(HERE / f"light_curves_set{which}.csv")))
t = np.array([float(r["bjd_tdb"]) - 2457000 for r in rows])
f = np.array([float(r["flux"]) for r in rows])
key = [(["inner", "outer"].index(r["planet"]), int(r["orbit"])) for r in rows]
ev = []
for k in dict.fromkeys(key):
    s = key.index(k)
    ex = float(rows[s]["exposure_s"])
    ev.append([*k, s, key.count(k), ex / 86400, float(rows[s]["scatter"]), 12 if ex > 1000 else 4 if ex > 400 else 3])
ev = np.ascontiguousarray(ev, float)
ptr = [np.ascontiguousarray(a).ctypes.data_as(dp) for a in (ev, t, f)]

LO = np.array([16.4, 1499.4, -.9, -.9, 0, -2, .09, 36.8, 1493.3, -.9, -.9, -1.2, -2, .09, -60, .4, .05, 0])
HI = np.array([17.5, 1499.8, .9, .9, 1.2, 3, .16, 38.5, 1493.9, .9, .9, 1.2, 3, .16, 60, 1.8, .65, .5])


def chi2(p):
    p = np.ascontiguousarray(p, float)
    return lib.chi2(p.ctypes.data_as(dp), M, T0, END, 1.0, len(ev), *ptr, .03)


def lnp(p):
    if np.any(p < LO) or np.any(p > HI):
        return -1e30
    return -.5 * (chi2(p) + ((p[16] - .33) / .1)**2 + ((p[17] - .23) / .1)**2)


# The periods depend on the other parameters along narrow curved valleys, so the sampler works in coordinates
# in which a quadratic fit has straightened them.
OTHER, UP = [i for i in range(18) if i not in (0, 7)], np.triu_indices(16)


class Straight:
    def __init__(self, X):
        o = X[:, OTHER]
        self.m, self.s = o.mean(0), o.std(0)
        _, S, V = np.linalg.svd((o - self.m) / self.s / np.sqrt(len(X)), full_matrices=False)
        self.R = V.T / np.maximum(S, 1e-3)
        self.Rinv = np.linalg.inv(self.R)
        F = self.terms(o)
        self.c = X[:, [0, 7]].mean(0)
        self.B = np.linalg.solve(F.T @ F + 1e-3 * np.eye(F.shape[1]), F.T @ (X[:, [0, 7]] - self.c))
        self.d = (X[:, [0, 7]] - self.c - F @ self.B).std(0)
        self.C = np.linalg.cholesky(np.cov(self.fwd(X).T) + 1e-9 * np.eye(18))

    def terms(self, o):
        z = (np.atleast_2d(o) - self.m) / self.s @ self.R
        return np.c_[np.ones(len(z)), z, z[:, UP[0]] * z[:, UP[1]]]

    def fwd(self, X):
        F = self.terms(X[:, OTHER])
        return np.c_[F[:, 1:17], (X[:, [0, 7]] - self.c - F @ self.B) / self.d]

    def inv(self, Y):
        o = Y[:, :16] @ self.Rinv * self.s + self.m
        X = np.zeros((len(Y), 18))
        X[:, OTHER] = o
        X[:, [0, 7]] = self.c + self.terms(o) @ self.B + Y[:, 16:] * self.d
        return X


start = np.array([[float(v) for v in r] for r in list(csv.reader(open(HERE / "orbits.csv")))[1:]])
start = start[:, 1:]
start[:, [1, 8]] -= 2457000
rng = np.random.default_rng(100 + which)
S = Straight(start)
X = start[rng.choice(len(start), WALKERS, replace=False)]
Y, L = S.fwd(X), np.array([lnp(x) for x in X])
burn = int(steps * .35)
retune, hist, keep, best = [int(burn * .35), int(burn * .65), burn], [], [], (L.max(), X[L.argmax()].copy())
for n in range(1, steps + 1):
    for half in (0, 1):
        mine, others = np.arange(half, WALKERS, 2), np.arange(1 - half, WALKERS, 2)
        P = []
        for j in mine:
            if rng.random() < .6:
                P.append(Y[j] + S.C @ rng.normal(size=18) * 2.38 / np.sqrt(18) * rng.choice([.15, .4, .8, 1.1]))
            else:
                a, b = rng.choice(others, 2, replace=False)
                P.append(Y[j] + (1. if rng.random() < .1 else 2.38 / 6 * rng.uniform(.3, 1.1)) * (Y[a] - Y[b]))
        for j, y, x in zip(mine, P, S.inv(np.array(P))):
            new = lnp(x)
            if np.log(rng.random()) < new - L[j]:
                Y[j], X[j], L[j] = y, x, new
    if L.max() > best[0]:
        best = (L.max(), X[L.argmax()].copy())
    if n <= burn:
        hist.append(X.copy())
    elif n % 4 == 0:
        keep.append(X.copy())
    if n in retune:
        H = np.concatenate(hist[len(hist) // 2:])
        S = Straight(H[rng.permutation(len(H))[:12000]])
        Y = S.fwd(X)
        hist = hist[len(hist) // 2:]
    if n % 500 == 0:
        print(f"step {n}: median chi2 {-2 * np.median(L):.1f}", flush=True)

K = np.array(keep)
flat = K.reshape(-1, 18)
print(f"set {which}: {len(f)} points, chi2 of the best sample {chi2(best[1]):.1f}")
half1, half2 = K[:len(K) // 2].reshape(-1, 18), K[len(K) // 2:].reshape(-1, 18)
for name, get in (("inner mass (Jupiters)", lambda q: 10**q[:, 5]), ("outer mass (Jupiters)", lambda q: 10**q[:, 12]),
                  ("inner eccentricity", lambda q: q[:, 2]**2 + q[:, 3]**2), ("outer eccentricity", lambda q: q[:, 9]**2 + q[:, 10]**2),
                  ("star radius (Rsun)", lambda q: q[:, 15]), ("outer node (deg)", lambda q: q[:, 14])):
    lo, md, hi = np.percentile(get(flat), [16, 50, 84])
    print(f"  {name}: {md:.3f} ({lo:.3f}-{hi:.3f})   first half {np.median(get(half1)):.3f}, second half {np.median(get(half2)):.3f}")
