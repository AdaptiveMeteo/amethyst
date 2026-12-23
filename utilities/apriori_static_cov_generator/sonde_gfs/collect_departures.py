"""GFS 6 h / 12 h forecast minus IGRA2 sonde departures on the AMETHYST 81-level hybrid grid, JJA 2021-2023,
50 stations in 35-51N 7W-25E (the Italy CrIS case days 2022-07-13..17 excluded by the GFS download).
Also the lagged forecast difference f012 - f006 (NMC) at the same stations, full depth.
usage: collect_departures.py GFS_DIR IGRA_DIR FG.nc OUT.npz"""
import sys, os, glob, importlib.util
from datetime import datetime, timedelta
import numpy as np, netCDF4 as nc
spec = importlib.util.spec_from_file_location("vs", os.path.expanduser("~/repository/amethyst/utilities/scene_runs/validate_sondes.py"))
vs = importlib.util.module_from_spec(spec); spec.loader.exec_module(vs)
gdir, idir, fgf, out = sys.argv[1:5]
Q_TOP = 200.0      # sonde humidity used from the surface up to Q_TOP hPa
# hybrid grid p_k = a_k + b_k sp, fitted on the case first guess (max fit error 0.7 hPa)
F = nc.Dataset(fgf)["atmospheric_components"]; P = np.asarray(F["p"][:], float); SP = np.asarray(F["sp"][:], float)
ab = np.linalg.lstsq(np.c_[np.ones_like(SP), SP], P, rcond=None)[0]; ab[1][np.abs(ab[1]) < 1e-6] = 0.0
nl = P.shape[1]
st = vs.stations(idir)
ids = sorted(os.path.basename(z)[:11] for z in glob.glob(f"{idir}/*-data.txt.zip"))
cache = {}
def gfs(valid, lead):
    k = (valid, lead)
    if k not in cache:
        f = f"{gdir}/{valid:%Y%m%d%H}_f{lead:03d}.npz"
        cache[k] = np.load(f) if os.path.exists(f) else None
    return cache[k]
def at(z, var, lat, lon, pk):
    la, lo = z["lat"], z["lon"]; x = z[var]
    i = np.searchsorted(-la, -lat) - 1; j = np.searchsorted(lo, lon) - 1
    wy = (la[i] - lat) / (la[i] - la[i + 1]); wx = (lon - lo[j]) / (lo[j + 1] - lo[j])
    c = (1 - wy) * ((1 - wx) * x[:, i, j] + wx * x[:, i, j + 1]) + wy * ((1 - wx) * x[:, i + 1, j] + wx * x[:, i + 1, j + 1])
    pp = z["pT" if var == "T" else "pQ"]
    y = np.log(c) if var == "Q" else c
    lp = np.log(pp)[::-1]; yy = y[::-1]
    r = np.interp(np.log(pk), lp, yy)
    hi = pk > pp.max()   # below 1000 hPa: linear extrapolation in ln p from 975-1000 hPa
    if hi.any():
        s = (y[0] - y[1]) / (np.log(pp[0]) - np.log(pp[1])); r[hi] = y[0] + s * (np.log(pk[hi]) - np.log(pp[0]))
    return r                                    # T [K] or ln q [ln kg/kg]
rows = []
for sid in ids:
    lat, lon, name = st[sid]
    n0 = len(rows)
    for y in (2021, 2022, 2023):
        for snd in vs.soundings(f"{idir}/{sid}-data.txt.zip", datetime(y, 5, 31, 18), datetime(y, 9, 1, 6)):
            trel, Ps, Ts, Qs = snd
            valid = min((datetime(trel.year, trel.month, trel.day) + timedelta(hours=h) for h in (0, 12, 24)),
                        key=lambda v: abs((v - trel).total_seconds()))
            if abs((valid - trel).total_seconds()) > 2.5 * 3600 or Ps.size < 10 or Ps[0] < 500 or Ps[-1] > 150:
                continue
            sp = Ps[0]; pk = ab[0] + ab[1] * sp
            ts = vs.on_grid(pk, Ps, Ts)
            qs = vs.on_grid(pk, Ps, np.log(np.where(Qs > 0, Qs / 1000.0, np.nan)))
            qs[pk < Q_TOP] = np.nan
            g = {L: gfs(valid, L) for L in (6, 12)}
            if g[6] is None or g[12] is None:
                continue
            gt = {L: at(g[L], "T", lat, lon, pk) for L in (6, 12)}
            gq = {L: at(g[L], "Q", lat, lon, pk) for L in (6, 12)}
            for L in (6, 12):
                rows.append((sid, valid.strftime("%Y%m%d%H"), L, sp, gt[L] - ts, gq[L] - qs, gt[12] - gt[6], gq[12] - gq[6]))
    print(sid, name, len(rows) - n0, flush=True)
sid, vt, L, sp, dT, dQ, nT, nQ = zip(*rows)
np.savez_compressed(out, sid=np.array(sid), valid=np.array(vt), lead=np.array(L), sp=np.array(sp), ab=ab, pref=P[np.argmax(SP)],
                    dT=np.array(dT), dQ=np.array(dQ), nT=np.array(nT), nQ=np.array(nQ))
print("rows", len(rows))
