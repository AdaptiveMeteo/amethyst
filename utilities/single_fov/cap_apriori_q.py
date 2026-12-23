#!/usr/bin/env python
"""Replace outlier ln q standard deviations of an AMETHYST apriori.nc in the upper troposphere / lower stratosphere.

Found 2026-12-23: the Italy CrIS 2022-07-15 a priori (user file /mnt/galaxy/amethyst/italy/cris/apriori.nc) has
sd(ln q) 2.3-6.0 on the levels between 135 and 189 hPa (and 3.0-5.7 at 32-63 hPa) in every FOV, against 0.02-0.6 on the
neighbouring levels; ancillary/atmosphere/arctic_apriori.nc (Alaska CrIS 2022-08-20 a priori) has 2.4-4.5 at
153-222 hPa. sd 6 lets q change by a factor of e^6 ~ 400 at one sigma: both models put a +25..+60 %RH spike at
160 hPa on every Italy sonde. The defect is in the climatologies upstream, not in AMETHYST.

Per FOV: on levels with PMIN < p < PMAX hPa and sd(ln q) > MAXSD, sd(ln q) is replaced by linear interpolation in ln p
between the nearest accepted levels above and below (end levels: nearest accepted value). Correlations are kept:
q -> F q F and T_q -> T_q F with F = diag(sd_new / sd_old), so a positive-definite joint [T q] matrix stays
positive definite. T, O3 and every other level are left exactly as they are.

usage: cap_apriori_q.py IN_apriori.nc FG.nc OUT_apriori.nc [--maxsd 1.5] [--pmax 400] [--pmin 10]
PMIN keeps the model top (p < 1 hPa, sd(ln q) up to 6 in the Hawaii CrIS file) untouched: no radiative weight there.
FG.nc gives the per-FOV pressure levels (atmospheric_components/p), the grid of the covariances.
"""
import argparse
import shutil

import netCDF4 as nc
import numpy as np


def new_sd(sd, p, maxsd, pmax, pmin):
    bad = (p < pmax) & (p > pmin) & (sd > maxsd)
    if not bad.any():
        return sd, bad
    good = ~bad
    lp = np.log(p)
    o = np.argsort(lp[good])
    out = sd.copy()
    out[bad] = np.interp(lp[bad], lp[good][o], sd[good][o])
    return out, bad


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inp"); ap.add_argument("fg"); ap.add_argument("out")
    ap.add_argument("--maxsd", type=float, default=1.5)
    ap.add_argument("--pmax", type=float, default=400.0)
    ap.add_argument("--pmin", type=float, default=10.0)
    a = ap.parse_args()
    shutil.copyfile(a.inp, a.out)
    P = np.asarray(nc.Dataset(a.fg)["atmospheric_components"]["p"][:], float)
    with nc.Dataset(a.out, "r+") as d:
        C = d["atmospheric_components/Covariances"]
        Q = np.ma.filled(C["q"][:], 0.0).astype(float)
        TQ = np.ma.filled(C["T_q"][:], 0.0).astype(float)
        nfov, n = Q.shape[0], Q.shape[1]
        p = P if P.ndim == 2 else np.broadcast_to(P, (nfov, n))
        nlev = np.zeros(nfov, int); maxold = np.zeros(nfov)
        for i in range(nfov):
            sd = np.sqrt(np.clip(np.diag(Q[i]), 0, None))
            sdn, bad = new_sd(sd, p[i], a.maxsd, a.pmax, a.pmin)
            if not bad.any():
                continue
            f = np.where(sd > 0, sdn / np.where(sd > 0, sd, 1), 1.0)
            Q[i] = Q[i] * f[:, None] * f[None, :]
            TQ[i] = TQ[i] * f[None, :]
            nlev[i] = bad.sum(); maxold[i] = sd[bad].max()
        C["q"][:] = Q.astype(np.float32)
        C["T_q"][:] = TQ.astype(np.float32)
        d.setncattr("cap_apriori_q", f"sd(ln q) > {a.maxsd} at {a.pmin} < p < {a.pmax} hPa replaced by ln p interpolation of "
                    f"the neighbouring levels, correlations kept (cap_apriori_q.py, source {a.inp})")
    hit = nlev > 0
    print(f"{a.out}: {hit.sum()} of {nfov} FOVs changed; levels per changed FOV median {np.median(nlev[hit]) if hit.any() else 0:.0f}"
          f" (max {nlev.max()}); largest original sd median {np.median(maxold[hit]) if hit.any() else 0:.2f}")


if __name__ == "__main__":
    main()
