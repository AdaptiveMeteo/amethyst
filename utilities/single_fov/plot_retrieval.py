#!/usr/bin/env python
"""Plot first guess and AMETHYST retrieved profiles (T, H2O, O3, CO2) of one FOV for one or more runs.

usage: plot_retrieval.py [--profiles] OUT.png OBS LABEL=RUN [LABEL=RUN ...]
  --profiles: only T, H2O, O3, CO2 (no departure panels)
  RUN = a WRKDIR (reads WRKDIR/amethyst_out_fov<OBS>.nc) or an output .nc file; fg.nc and fov.nc are read from the
  directory of the first RUN (as written by run_one_fov.sh)
"""
import os
import sys
import netCDF4 as nc
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

argv = [a for a in sys.argv[1:] if a != "--profiles"]
only_profiles = len(argv) < len(sys.argv) - 1
out, obs = argv[0], int(argv[1])
runs_arg = [(lab, r if r.endswith(".nc") else f"{r}/amethyst_out_fov{obs}.nc")
            for lab, r in (a.split("=", 1) for a in argv[2:])]
w0 = os.path.dirname(runs_arg[0][1])
g = nc.Dataset(f"{w0}/fg.nc")["atmospheric_components"]
f = nc.Dataset(f"{w0}/fov.nc")
p = g["p"][obs].astype(float)
fg = {"t": g["T"][obs].astype(float), "q": g["q"][obs].astype(float),
      "o3": np.exp(g["O3"][obs].astype(float)) * 1e3, "co2": None, "skt": float(g["skT"][obs])}

runs = {}
for lab, fn in runs_arg:
    d = nc.Dataset(fn)
    r = {k: np.ma.filled(d[k][0].astype(float), np.nan) for k in ("t", "q", "o3", "co2") if k in d.variables}
    r["skt"] = float(np.ma.filled(d["skt"][0], np.nan))
    r["d2"] = float(np.ma.filled(d["d2"][0], np.nan))
    r["ems"] = np.ma.filled(d["ems_coeff"][0], np.nan)
    runs[lab] = r

# optional fixed styles: OSS dashed-dotted, a priori as is red-ish, repaired blue-ish
STY = {lab: dict(color=("tab:red" if "as is" in lab else "tab:blue"), ls=("-." if "OSS" in lab else "-"))
       for lab, _ in runs_arg if ("as is" in lab or "repaired" in lab)}
panels = [("t", "T [K]"), ("q", "H$_2$O [g/kg]"), ("o3", "O$_3$ [g/kg]"), ("co2", "CO$_2$ [ppmv]"),
          ("t", "T − first guess [K]"), ("q", "H$_2$O / first guess")]
if only_profiles:
    panels = panels[:4]
fig, ax = plt.subplots(1, len(panels), figsize=(3.2 * len(panels) + 0.8, 6.5), sharey=True)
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
        a.plot(y, p, lw=1.0, label=lab, **STY.get(lab, {}))
    if k == "q" and not diff:
        a.set_xscale("log")
    a.set_xlabel(xl); a.grid(alpha=0.3)
ax[0].set_yscale("log"); ax[0].set_ylim(p.max() * 1.04, p.min())   # log(p), surface at the bottom
ax[0].set_ylabel("pressure [hPa]")
ax[0].legend(fontsize=8, loc="upper right")
txt = [f"skin T: first guess {fg['skt']:.2f} K"] + [
    f"{lab}: skin T {r['skt']:.2f} K, d2 {r['d2']:.3g}, emissivity coef {np.array2string(r['ems'][:3], precision=3)}"
    for lab, r in runs.items()]
fig.suptitle(f"FOV {obs} ({float(f['Latitude'][obs]):.1f}, {float(f['Longitude'][obs]):.1f}, "
             f"angle {float(f['FOV_angle'][obs]):.1f}°)\n" + "\n".join(txt), fontsize=9)
fig.tight_layout()
fig.savefig(out, dpi=110)
print("saved", out)
