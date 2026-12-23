#!/usr/bin/env python
"""TEST VERSION (2026-12-23): land emissivity a priori from the CAMEL v3 monthly climatology (RTTOV IR atlas).

Writes a copy of a scene fg.nc in which, for every LAND FOV that falls in a CAMEL 0.25 deg cell, the emissivity
a priori of the PCA model is moved to the atlas. The PCA model itself is kept:
    logit(e(nu)) = ModelFunctionsBias(nu) + sum_k c_k ModelFunctions_k(nu),   c_k a priori 0, var(c_k) = ModelCovariance_k
(ModelFunctions = orthonormal PCs of logit emissivity spectra, ModelCovariance = their eigenvalues). Per land FOV:
  - ModelFunctionsBias := logit(CAMEL emis_mean) interpolated to ModelWaveNumbers (constant beyond 698-2778 cm-1),
    so the a priori mean spectrum is the atlas spectrum;
  - ModelCovariance[:NPC] := (ModelFunctions_k . sd_logit)^2, sd_logit = sqrt(emis_diagCov) / (e (1 - e)): the CAMEL
    sd spectrum projected on each PC assuming fully correlated spectral errors (emissivity errors are strongly
    correlated in wavenumber); floored at FLOOR x the PCA eigenvalue (numerical guard only).
    For Italy CrIS 2022-07-15 this reproduces the CAMEL sd to 0.8-1.3 and is <= 0.5 % of the PCA eigenvalues:
    land emissivity is held close to the atlas (option B of 2026-12-23).
Sea FOVs, land FOVs without a CAMEL cell, ModelFunctions and every other variable are copied unchanged.
CAMEL emis_diagCov is the 2003-2021 inter-annual variance of the monthly mean in the cell, not the error of one FOV.

usage: camel_emis_fg.py IN_fg.nc OUT_fg.nc MONTH [--npc 4] [--floor 1e-6]
       [--camel /home/paoloa/projects/aurora/ForwardModels/RTTOV/emis_data]
"""
import argparse
import shutil

import netCDF4 as nc
import numpy as np


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inp"); ap.add_argument("out"); ap.add_argument("month", type=int)
    ap.add_argument("--npc", type=int, default=4)
    ap.add_argument("--floor", type=float, default=1e-6)
    ap.add_argument("--camel", default="/home/paoloa/projects/aurora/ForwardModels/RTTOV/emis_data")
    a = ap.parse_args()
    cf = f"{a.camel}/CAMEL_hsremis_covmat_deg0.25_2003-2021_month{a.month:02d}_V003_mask.nc"
    d = nc.Dataset(cf); d.set_auto_maskandscale(False)
    nob = d["emis_numObs"][:]                        # (lon 1440, lat 720); mask cells in C order of this array
    fr = d["frequencies"][:] * 0.1
    idx = -np.ones(nob.size, int); m = nob.ravel() > 0; idx[np.where(m)[0]] = np.arange(m.sum())
    I = idx.reshape(nob.shape)

    shutil.copyfile(a.inp, a.out)
    with nc.Dataset(a.out, "r+") as f:
        sc = f["surface_components"]
        land = np.asarray(sc["LandOrWater"][:]) != 0
        lat = np.asarray(f["Latitude"][:], float); lon = np.asarray(f["Longitude"][:], float)
        wn = np.asarray(sc["ModelWaveNumbers"][:], float)
        MF = np.asarray(sc["ModelFunctions"][:], float)
        MB = np.asarray(sc["ModelFunctionsBias"][:], float)
        MC = np.asarray(sc["ModelCovariance"][:], float)
        ix = np.clip(np.floor((lon + 180) / 0.25).astype(int), 0, nob.shape[0] - 1)
        iy = np.clip(np.floor((90 - lat) / 0.25).astype(int), 0, nob.shape[1] - 1)
        cell = I[ix, iy]
        todo = np.where(land & (cell >= 0))[0]
        em = d["emis_mean"][:][cell[todo]].astype(float) * 1e-3
        ev = d["emis_diagCov"][:][cell[todo]].astype(float) * 1e-6
        nbad = 0
        for j, i in enumerate(todo):
            e, v = em[j], ev[j]
            ok = (e > 0) & (e < 1) & (v >= 0)
            if ok.sum() < 10:
                nbad += 1; continue
            ew = np.interp(wn, fr[ok], e[ok]); vw = np.interp(wn, fr[ok], v[ok])
            MB[i] = np.log(ew / (1 - ew))
            sdl = np.sqrt(vw) / (ew * (1 - ew))
            var = (MF[i, :a.npc] @ sdl) ** 2
            MC[i, :a.npc] = np.maximum(var, a.floor * MC[i, :a.npc])
        sc["ModelFunctionsBias"][:] = MB.astype(np.float32)
        sc["ModelCovariance"][:] = MC.astype(np.float32)
        f.setncattr("camel_emis_fg", f"TEST: land emissivity a priori mean and PC variances from {cf} "
                    f"(camel_emis_fg.py, npc {a.npc}, floor {a.floor}); source {a.inp}")
    print(f"{a.out}: land {land.sum()}, changed {len(todo) - nbad}, no CAMEL cell {(land & (cell < 0)).sum()}, "
          f"bad cell {nbad}; sea {(~land).sum()} unchanged")


if __name__ == "__main__":
    main()
