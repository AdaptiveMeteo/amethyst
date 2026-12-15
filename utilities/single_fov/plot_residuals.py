#!/usr/bin/env python
"""Plot spectral residuals (observed - calculated radiance) of single-FOV AMETHYST runs, at convergence and at the
first guess, with the observation-error envelope used by the retrieval.

usage: plot_residuals.py OUT.png OBS FOV_NC OBSERR_NC CHLIST LABEL=OUTPUT_NC [LABEL=OUTPUT_NC ...]
  FOV_NC     fov.nc of the run (wavenumbers)
  OBSERR_NC  noise_file of the config (obs_err, selchannels x selchannels over all channels)
  CHLIST     instr_chan_list of the config (1-based channel numbers of the retrieval)
  OUTPUT_NC  output written with output_vars residuals and fg_residuals on
One row per run, one column per band (LW, MW, SW).
"""
import sys
import netCDF4 as nc
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BANDS = (("LW", 645.0, 1210.0), ("MW", 1210.0, 2000.0), ("SW", 2000.0, 2760.0))

out, obs, fov_nc, err_nc, chlist = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5]
runs = [a.split("=", 1) for a in sys.argv[6:]]

idx = np.loadtxt(chlist, dtype=int) - 1
wn = nc.Dataset(fov_nc)["Wavenumbers"][:].astype(float)[idx]
E = nc.Dataset(err_nc)["obs_err"]
sig = np.sqrt(np.array([E[i, i] for i in idx], dtype=float))
# bands that hold retrieval channels; x range = channel coverage
BANDS = tuple((b, max(lo, wn[(wn >= lo) & (wn < hi)].min() - 2), min(hi, wn[(wn >= lo) & (wn < hi)].max() + 2))
              for b, lo, hi in BANDS if ((wn >= lo) & (wn < hi)).any())


def gaps(x, *ys):
    """NaN after every jump of more than 1 cm-1, so lines do not bridge channel gaps"""
    cut = np.where(np.diff(x) > 1.0)[0] + 1
    return [np.insert(np.asarray(v, float), cut, np.nan) for v in (x,) + ys]

fig, ax = plt.subplots(len(runs), len(BANDS), figsize=(16, 3.3 * len(runs) + 0.8), squeeze=False,
                       gridspec_kw=dict(width_ratios=[max(b[2] - b[1], 150) for b in BANDS]))
lines = []
for r, (lab, fn) in enumerate(runs):
    d = nc.Dataset(fn)
    res = np.ma.filled(d["residuals"][0].astype(float), np.nan)
    fgr = np.ma.filled(d["fgresiduals"][0].astype(float), np.nan)
    if res.size != wn.size:
        raise SystemExit(f"{lab}: {res.size} residuals vs {wn.size} channels in {chlist}")
    lines.append(f"{lab}: residual/σ rms " + ", ".join(
        f"{b} {np.sqrt(np.nanmean((res[(wn >= lo) & (wn < hi)] / sig[(wn >= lo) & (wn < hi)]) ** 2)):.2f}"
        f" (first guess {np.sqrt(np.nanmean((fgr[(wn >= lo) & (wn < hi)] / sig[(wn >= lo) & (wn < hi)]) ** 2)):.2f})"
        for b, lo, hi in BANDS))
    for c, (b, lo, hi) in enumerate(BANDS):
        a = ax[r, c]
        m = (wn >= lo) & (wn < hi)
        x, sg, f0, r0 = gaps(wn[m], sig[m], fgr[m], res[m])
        a.fill_between(x, -sg, sg, color="0.85", lw=0, label="±1σ observation error")
        a.plot(x, f0, color="0.55", lw=0.4, label="first guess")
        a.plot(x, r0, color="tab:blue", lw=0.5, label="at convergence")
        a.axhline(0, color="k", lw=0.4)
        a.set_xlim(lo, hi)
        a.grid(alpha=0.3)
        lim = np.nanpercentile(np.abs(np.concatenate([res[m], 3 * sig[m]])), 99.5)
        a.set_ylim(-1.15 * lim, 1.15 * lim)
        if c == 0:
            a.set_ylabel(f"{lab}\nobs − calc radiance\n[mW m$^{{-2}}$ sr$^{{-1}}$ (cm$^{{-1}}$)$^{{-1}}$]", fontsize=8)
        if r == 0:
            a.set_title(b)
        if r == len(runs) - 1:
            a.set_xlabel("wavenumber [cm$^{-1}$]")
ax[0, 0].legend(fontsize=7, loc="lower left")
fig.suptitle(f"FOV {obs}: spectral residuals, {idx.size} retrieval channels\n" + "\n".join(lines), fontsize=9)
fig.tight_layout()
fig.savefig(out, dpi=110)
print("saved", out)
print("\n".join(lines))
