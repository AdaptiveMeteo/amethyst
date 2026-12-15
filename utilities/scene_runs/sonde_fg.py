#!/usr/bin/env python
"""Build first-guess files whose profile at the sonde-collocated FOVs is the radiosonde.

usage: sonde_fg.py RESULTS_DIR SONDE_DIR OUT_DIR [--maxdist 60]

Same collocations as validate_sondes.py (closest FOV retrieved by every available model, <= maxdist km,
time-interpolated sonde). For every scene with collocations, OUT_DIR/<scene>/ gets
  fov.nc, apriori.nc   symlinks to the scene's files
  fg.nc                copy of the scene fg.nc; at the collocated FOVs T is the sonde up to its top,
                       q the sonde up to 300 hPa (first guess above, unchanged surface/skin/emissivity)
  sonde_fovs.txt       FOV, station id, station, distance, sonde times
Running the processor on these files gives fgresiduals = obs - F(sonde) at the collocated FOVs.
"""
import argparse
import glob
import os
import shutil
from datetime import timedelta

import netCDF4 as nc
import numpy as np

from validate_sondes import SCENES, MODELS, stations, soundings, sonde_at, dist_km


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("results"); ap.add_argument("sondes"); ap.add_argument("out")
    ap.add_argument("--maxdist", type=float, default=60.0)
    a = ap.parse_args()
    st = stations(a.sondes)
    zips = {os.path.basename(z)[:11]: z for z in glob.glob(os.path.join(a.sondes, "*-data.txt.zip"))}

    for folder, label, t_ov in SCENES:
        D = os.path.join(a.results, folder)
        res = [os.path.join(D, f"{t}_scene.nc") for t, _, _ in MODELS if os.path.exists(os.path.join(D, f"{t}_scene.nc"))]
        if not res:
            continue
        ok = np.logical_and.reduce([nc.Dataset(f)["retrieved"][:] > 0 for f in res])
        fov = nc.Dataset(os.path.join(D, "fov.nc"))
        lat, lon = fov["Latitude"][:].astype(float), fov["Longitude"][:].astype(float)
        fg_in = nc.Dataset(os.path.join(D, "fg.nc"))
        P = fg_in["atmospheric_components"]["p"][:].astype(float)
        cols = []
        for sid, z in sorted(zips.items()):
            if sid not in st:
                continue
            slat, slon, sname = st[sid]
            d = dist_km(slat, slon, lat, lon)
            cand = np.where(ok)[0]
            if cand.size == 0 or d[cand].min() > a.maxdist:
                continue
            k = cand[np.argmin(d[cand])]
            s, desc = sonde_at(soundings(z, t_ov - timedelta(hours=14), t_ov + timedelta(hours=14)), t_ov, P[k])
            if s is not None:
                cols.append((k, sid, sname, d[k], desc, s))
        fg_in.close()
        if not cols:
            continue
        O = os.path.join(a.out, folder)
        os.makedirs(O, exist_ok=True)
        for f in ("fov.nc", "apriori.nc"):
            dst = os.path.join(O, f)
            if not os.path.lexists(dst):
                os.symlink(os.path.realpath(os.path.join(D, f)), dst)
        shutil.copyfile(os.path.realpath(os.path.join(D, "fg.nc")), os.path.join(O, "fg.nc"))
        with nc.Dataset(os.path.join(O, "fg.nc"), "a") as g, open(os.path.join(O, "sonde_fovs.txt"), "w") as txt:
            atm = g["atmospheric_components"]
            for k, sid, sname, dk, desc, s in cols:
                T, Q = atm["T"][k].astype(float), atm["q"][k].astype(float)
                mt, mq = np.isfinite(s["t"]), np.isfinite(s["q"]) & (s["q"] > 0)
                T[mt], Q[mq] = s["t"][mt], s["q"][mq]
                atm["T"][k], atm["q"][k] = T, Q
                txt.write(f"{k} {sid} {sname.replace(' ', '_')} {dk:.1f} {desc.replace(' ', '_')} "
                          f"T_levels={mt.sum()} q_levels={mq.sum()}\n")
        print(f"{label}: {len(cols)} sonde first guesses -> {O}")


if __name__ == "__main__":
    main()
