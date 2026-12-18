#!/usr/bin/env python
"""CrIS FSR observation-error covariance for the processor (noise_file / AMETHYST_NOISE_FILE) from an NEdN file.

usage: cris_obserr_from_nedn.py NEDN.nc OUT.nc

NEDN.nc: per-channel unapodized CrIS FSR NEdN with guard channels, variables nedn_<B> and guard_<B> (B = LW, MW, SW),
as written by the CrIS noise tools (median over the FOVs and scans of SDR ES_NEdN granules, e.g. NOAA-20).
OUT.nc:  obs_err = diag(NEdN**2) on the 2211 non-guard channels (713 LW, 865 MW, 633 SW; the processor's full
channel numbering), plus inv_obs_err, obs_err_U (identity) and obs_err_D (the variances), as cris_obserr.nc.
The diagonal is the VARIANCE: ObservationError uses obs_err as the covariance Se.
"""
import sys
import numpy as np
from netCDF4 import Dataset

src, out = sys.argv[1:3]
NCH = {"LW": 713, "MW": 865, "SW": 633}
with Dataset(src) as d:
    sig = []
    for b, n in NCH.items():
        v = np.asarray(d[f"nedn_{b}"][:], np.float64)
        g = np.asarray(d[f"guard_{b}"][:]).astype(bool)
        v = v[~g]
        if v.size != n or not np.all(np.isfinite(v)) or np.any(v <= 0):
            sys.exit(f"{b}: {v.size} non-guard channels (expected {n}) or invalid NEdN")
        sig.append(v)
    desc = getattr(d, "description", "")
sig = np.concatenate(sig)
var = sig ** 2
n = var.size
with Dataset(out, "w", format="NETCDF4") as o:
    o.description = "CrIS FSR observation error covariance: diag(NEdN**2), unapodized, from " + src
    o.nedn_source_description = desc[:500]
    o.createDimension("selchannels", n)
    for name, val in (("obs_err", np.diag(var)), ("inv_obs_err", np.diag(1.0 / var)), ("obs_err_U", np.identity(n))):
        o.createVariable(name, "f4", ("selchannels", "selchannels"))[:] = val
    o.createVariable("obs_err_D", "f4", ("selchannels",))[:] = var
for b0, b1, lab in ((0, 713, "LW"), (713, 1578, "MW"), (1578, 2211, "SW")):
    print(f"{lab}: NEdN median {np.median(sig[b0:b1]):.4f}, min {sig[b0:b1].min():.4f}, max {sig[b0:b1].max():.4f}")
print("wrote", out)
