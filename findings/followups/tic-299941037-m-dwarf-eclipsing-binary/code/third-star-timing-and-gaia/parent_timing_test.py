#!/usr/bin/env python3
"""Feed the parent's eclipse_times() synthetic 2-min data with known time shifts and see what it reports. Needs numpy, astropy."""
import importlib.util, pathlib
import numpy as np
f = pathlib.Path(__file__).resolve().parents[4]/"code"/"tic-299941037-m-dwarf-eclipsing-binary"/"analyze.py"
s = importlib.util.spec_from_file_location("parent", f); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
rng = np.random.default_rng(2); P, T0 = a.P_START, a.T0_START; T = np.arange(2040, 2340, 2/1440)
for dp, ds in ((0, 0), (100, 120), (100, 20)):
    F = np.ones_like(T)
    for off, sh, d in ((0, dp, .086), (.5, ds, .083)):
        F -= d*np.clip(1-abs((((T-T0-sh/86400)/P-off+.5)%1-.5)*P)/.029, 0, 1)
    F += rng.normal(0, .003, len(T)); p, _, _ = a.eclipse_times(T, F, P, T0, 0.)
    t0, pp = np.linalg.lstsq(np.vstack([np.ones(len(p)), p[:, 0]]).T, p[:, 1], rcond=None)[0]
    q, _, _ = a.eclipse_times(T, F, pp, t0, .5); o = q[:, 1]-(t0+pp*q[:, 0])
    print(f"injected: primary {dp:+d} s, secondary {ds:+d} s -> reported T0 shift {(t0-T0)*86400:+.1f} s, reported secondary offset {o.mean()*86400:+.1f} s")
