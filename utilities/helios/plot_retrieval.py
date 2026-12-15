#!/usr/bin/env python
"""Plot first guess and AMETHYST retrieved profiles (T, H2O, O3, CO2) of one FOV for one or more runs.

usage: plot_retrieval.py OUT.png OBS LABEL=WRKDIR [LABEL=WRKDIR ...]
  each WRKDIR holds fg.nc, fov.nc and amethyst_out_fov<OBS>.nc (as written by run_one_fov.sh)
"""
import sys
import netCDF4 as nc
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

out, obs = sys.argv[1], int(sys.argv[2])
runs_arg = [a.split("=", 1) for a in sys.argv[3:]]
w0 = runs_arg[0][1]
g = nc.Dataset(f"{w0}/fg.nc")["atmospheric_components"]
f = nc.Dataset(f"{w0}/fov.nc")
p = g["p"][obs].astype(float)
fg = {"t": g["T"][obs].astype(float), "q": g["q"][obs].astype(float),
      "o3": np.exp(g["O3"][obs].astype(float)) * 1e3, "co2": None, "skt": float(g["skT"][obs])}

runs = {}
for lab, w in runs_arg:
    d = nc.Dataset(f"{w}/amethyst_out_fov{obs}.nc")
    r = {k: np.ma.filled(d[k][0].astype(float), np.nan) for k in ("t", "q", "o3", "co2") if k in d.variables}
    r["skt"] = float(np.ma.filled(d["skt"][0], np.nan))
    r["d2"] = float(np.ma.filled(d["d2"][0], np.nan))
    r["ems"] = np.ma.filled(d["ems_coeff"][0], np.nan)
    runs[lab] = r

panels = [("t", "T [K]"), ("q", "H$_2$O [g/kg]"), ("o3", "O$_3$ [g/kg]"), ("co2", "CO$_2$ [ppmv]"),
          ("t", "T − first guess [K]"), ("q", "H$_2$O / first guess")]
fig, ax = plt.subplots(1, 6, figsize=(19, 6.5), sharey=True)
for i, (k, xl) in enumerate(panels):
    a, diff = ax[i], i >= 4
    if diff:
        a.axvline(0 if k == "t" else 1, color="k", lw=0.6)
    elif fg[k] is not None:
        a.plot(fg[k], p, color="k", lw=1.0, ls="--", label="first guess (= a priori)")
    for lab, r in runs.items():
        if k not in r:
            continue
        y = (r[k] - fg[k] if k == "t" else r[k] / fg[k]) if diff else r[k]
        a.plot(y, p, lw=1.0, label=lab)
    if k == "q" and not diff:
        a.set_xscale("log")
    a.set_xlabel(xl); a.grid(alpha=0.3)
ax[0].set_yscale("log"); ax[0].set_ylim(p.max() * 1.04, p.min()); ax[0].set_ylabel("pressure [hPa]")
ax[0].legend(fontsize=8, loc="upper right")
txt = [f"skin T: first guess {fg['skt']:.2f} K"] + [
    f"{lab}: skin T {r['skt']:.2f} K, d2 {r['d2']:.3g}, emissivity coef {np.array2string(r['ems'][:3], precision=3)}"
    for lab, r in runs.items()]
fig.suptitle(f"FOV {obs} ({float(f['Latitude'][obs]):.1f}, {float(f['Longitude'][obs]):.1f}, "
             f"angle {float(f['FOV_angle'][obs]):.1f}°)\n" + "\n".join(txt), fontsize=9)
fig.tight_layout()
fig.savefig(out, dpi=110)
print("saved", out)
