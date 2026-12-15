#!/usr/bin/env python
"""Mean spectral residuals (obs - calc, brightness temperature) at the sonde-collocated FOVs:
calc from the radiosonde, from the first guess and from the converged retrieval, for OSS and HELIOS-RT.

usage: plot_sonde_residuals.py RESULTS_DIR SONDE_FG_DIR OUT.png INSTRUMENT SCENE [SCENE ...]
  INSTRUMENT  iasi | cris (noise file and channel list of amethyst_config_<instrument>.py)
  SONDE_FG_DIR from sonde_fg.py, with the runs of run_sonde_fg.sh in <scene>/{oss,helios}/
Residuals from the sonde = fgresiduals of the sonde-first-guess runs; first guess and retrieval =
fgresiduals and residuals of RESULTS_DIR/<scene>/{oss,helios}_scene.nc. Radiance residuals are turned
into BT with the Planck slope at the observed radiance. Grey band: +-1 sigma of the observation error.
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import netCDF4 as nc
import numpy as np

AM = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
INSTR = {"iasi": ("ancillary/instrument/iasi_obserr.nc", "ancillary/instrument/iasi_chList.dat"),
         "cris": ("ancillary/instrument/cris_obserr.nc", "ancillary/instrument/cris_FSR_chList.dat")}
BANDS = (("LW", 645.0, 1210.0), ("MW", 1210.0, 2000.0), ("SW", 2000.0, 2760.0))
C1, C2 = 1.191042e-5, 1.4387770   # mW/(m2 sr cm-4), K cm


def bt(nu, r):
    return C2 * nu / np.log(1.0 + C1 * nu ** 3 / r)


def gaps(x, *ys):
    cut = np.where(np.diff(x) > 3.0)[0] + 1
    return [np.insert(np.asarray(v, float), cut, np.nan) for v in (x,) + ys]


results, sfg, out, instr = sys.argv[1:5]
scenes = sys.argv[5:]
err_nc, chl = (os.path.join(AM, f) for f in INSTR[instr])
idx = np.loadtxt(chl, dtype=int) - 1
E = nc.Dataset(err_nc)["obs_err"]
sig = np.sqrt(np.array([E[i, i] for i in idx], dtype=float))

MODELS = (("oss", "OSS", "tab:orange"), ("helios", "HELIOS-RT", "tab:blue"))
MODELS = tuple(m for m in MODELS if m[0] in os.environ.get("SONDE_RES_MODELS", "oss,helios").split(","))
acc = {m: {"sonde": [], "first guess": [], "retrieval": []} for m, _, _ in MODELS}
sig_bt, n_used, wn = [], [], None
for s in scenes:
    fovs = [int(l.split()[0]) for l in open(os.path.join(sfg, s, "sonde_fovs.txt"))]
    fv = nc.Dataset(os.path.join(results, s, "fov.nc"))
    w = fv["Wavenumbers"][:].astype(float)[idx]
    wn = w if wn is None else wn
    scene = {m: nc.Dataset(os.path.join(results, s, f"{m}_scene.nc")) for m, _, _ in MODELS
             if os.path.exists(os.path.join(results, s, f"{m}_scene.nc"))}
    for k in fovs:
        runs = {m: os.path.join(sfg, s, m, f"{m}_s{k:05d}.nc") for m, _, _ in MODELS}
        if not all(m in scene and os.path.exists(runs[m]) for m, _, _ in MODELS):
            continue
        robs = fv["Radiance"][k].astype(float)[idx]
        bobs = bt(w, robs)
        to_bt = lambda res: bobs - bt(w, robs - res)
        sig_bt.append(bobs - bt(w, robs - sig))
        for m, _, _ in MODELS:
            g = lambda d, v: np.ma.filled(d[v][0 if d is not scene[m] else k].astype(float), np.nan)
            acc[m]["sonde"].append(to_bt(g(nc.Dataset(runs[m]), "fgresiduals")))
            acc[m]["first guess"].append(to_bt(g(scene[m], "fgresiduals")))
            acc[m]["retrieval"].append(to_bt(g(scene[m], "residuals")))
        n_used.append(f"{s.split('_')[0]} {k}")

n = len(n_used)
if n == 0:
    raise SystemExit("no collocation with sonde runs of every model yet")
sb = np.nanmean(sig_bt, 0)
bands = [(b, lo, hi) for b, lo, hi in BANDS if ((wn >= lo) & (wn < hi)).any()]
fig, ax = plt.subplots(len(MODELS), len(bands), figsize=(16, 3.8 * len(MODELS) + 1), squeeze=False, sharey="row",
                       gridspec_kw=dict(width_ratios=[max(np.ptp(wn[(wn >= lo) & (wn < hi)]), 150) for _, lo, hi in bands]))
STY = {"sonde": dict(color="k", lw=0.6), "first guess": dict(color="tab:green", lw=0.5)}
lines = []
for r, (m, lab, col) in enumerate(MODELS):
    mean = {key: np.nanmean(v, 0) for key, v in acc[m].items()}
    lines.append(f"{lab}: mean BT residual, LW 650-770 / 700-750 cm-1: " + ", ".join(
        f"{key} {np.nanmean(mean[key][(wn > 650) & (wn < 770)]):+.2f}" for key in mean))
    for c, (b, lo, hi) in enumerate(bands):
        a = ax[r, c]
        msk = (wn >= lo) & (wn < hi)
        x, s0, ys, yf, yr = gaps(wn[msk], sb[msk], mean["sonde"][msk], mean["first guess"][msk], mean["retrieval"][msk])
        a.fill_between(x, -s0, s0, color="0.88", lw=0, label="±1σ obs error")
        a.plot(x, yf, label="first guess", **STY["first guess"])
        a.plot(x, ys, label="sonde", **STY["sonde"])
        a.plot(x, yr, color=col, lw=0.6, label="retrieval (converged)")
        a.axhline(0, color="k", lw=0.4); a.grid(alpha=0.3)
        a.set_xlim(wn[msk].min() - 2, wn[msk].max() + 2)
        if c == 0:
            a.set_ylabel(f"{lab}\nmean obs − calc BT [K]")
        if r == 0:
            a.set_title(b)
        if r == len(MODELS) - 1:
            a.set_xlabel("wavenumber [cm$^{-1}$]")
    ax[r, 0].set_ylim(-3, 3)
    h = [Patch(color="0.88", label="±1σ obs error"), Line2D([], [], color="k", lw=2, label="sonde"),
         Line2D([], [], color="tab:green", lw=2, label="first guess"),
         Line2D([], [], color=col, lw=2, label=f"{lab} retrieval (converged)")]
    ax[r, 0].legend(handles=h, fontsize=7, loc="lower left")
fig.suptitle(f"{instr.upper()}: mean residuals over {n} sonde collocations ({', '.join(scenes)})\n"
             + "\n".join(lines), fontsize=9)
fig.tight_layout()
fig.savefig(out, dpi=110)
print("saved", out, "n =", n)
print("\n".join(lines))
