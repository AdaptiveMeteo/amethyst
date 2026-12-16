#!/usr/bin/env python
"""
CH4 / N2O uncertainty as an observation-error covariance (2026-12-16).

usage: trace_gas_error.py SCENE_DIR CHLIST OUT.npz BASE_TAG GAS:TAG:FACTOR:SIGMA [GAS:TAG:FACTOR:SIGMA ...]

  BASE_TAG, TAG  merged runs (SCENE_DIR/<tag>_scene.nc) identical except for one gas scaled by FACTOR
                 (e.g. CH4:tg_ch4:1.03:0.03); only their first-guess residuals are used: F_TAG - F_BASE at the
                 first guess of every FOV
  SIGMA          prior relative sd of the gas amount (scaling of the whole profile)

For every FOV i the sensitivity g_i = dR/dln(s) = (F(s*FACTOR) - F(s)) / ln(FACTOR); the added covariance is
  S_tg = sum_gas SIGMA^2 mean_i(g_i g_i'),
written as G (nchan, k) with S_tg = G G' (truncated eigen-decomposition, 99.999 % of the trace), and chan = the
0-based instrument channels of the rows (CHLIST, 1-based, as the processor's channel list).
"""
import sys

import netCDF4 as nc
import numpy as np

D, chlist, out, base = sys.argv[1:5]
specs = [a.split(":") for a in sys.argv[5:]]
chan = np.loadtxt(chlist, dtype=int) - 1


def fgres(tag):
    d = nc.Dataset(f"{D}/{tag}_scene.nc")
    d.set_auto_mask(False)
    r = d["fgresiduals"][:].astype(np.float64)
    ok = d["retrieved"][:] > 0
    r[np.abs(r) >= 1e19] = np.nan
    return r, ok


rb, okb = fgres(base)
cols, report = [], []
for gas, tag, fac, sig in specs:
    fac, sig = float(fac), float(sig)
    r, ok = fgres(tag)
    m = okb & ok & np.all(np.isfinite(rb), 1) & np.all(np.isfinite(r), 1)
    g = (rb[m] - r[m]) / np.log(fac)            # residual = y - F  ->  F_tag - F_base = r_base - r_tag
    cols.append(sig * g.T / np.sqrt(m.sum()))   # (nchan, nfov): sum of col col' = sig^2 mean(g g')
    report.append(f"{gas}: {m.sum()} FOVs, factor {fac}, sigma {sig}, |sigma*g| max {sig * np.abs(g).max():.4g}")
A = np.concatenate(cols, 1)
U, s, _ = np.linalg.svd(A, full_matrices=False)
e = s ** 2
k = int(np.searchsorted(np.cumsum(e) / e.sum(), 0.99999) + 1)
G = U[:, :k] * s[:k]
np.savez(out, chan=chan, G=G, note=np.array("; ".join(report)))
print("; ".join(report))
print(f"{out}: G {G.shape} (rank {k} of {A.shape[1]}), diag sqrt(S_tg) max {np.sqrt((G ** 2).sum(1)).max():.4g}")
