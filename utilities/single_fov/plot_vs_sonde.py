#!/usr/bin/env python
"""Compare single-FOV AMETHYST retrievals (T, H2O) with the radiosondes that bracket the overpass.

usage: plot_vs_sonde.py OUT.png TITLE OVERPASS_UTC FG_NC OBS BEFORE.igra AFTER.igra LABEL=OUTPUT_NC [LABEL=OUTPUT_NC ...]
  OVERPASS_UTC  e.g. 2020-11-20T06:25
  FG_NC         fg.nc of the run (first guess of FOV OBS)
  *.igra        one IGRA2 sounding each (header + data lines, as extracted from the IGRA2 station archive);
                the release time in the header is used for the time weighting.
The sonde at the overpass time is the linear time interpolation of the two soundings on a common log-p grid.
Humidity: specific humidity [g/kg] from the dew-point depression (RH where it is missing), over water; not used
above Q_TOP hPa (sonde humidity unreliable there, IGRA dew-point depressions are capped).
"""
import sys
from datetime import datetime, timedelta
import netCDF4 as nc
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


Q_TOP = 300.0


def read_igra(fn):
    """IGRA2 v2 sounding -> release time, p [hPa], T [K], q [g/kg] (levels with p and T)"""
    lines = open(fn).read().splitlines()
    h = lines[0]
    y, mo, d, hh = int(h[13:17]), int(h[18:20]), int(h[21:23]), int(h[24:26])
    rel = h[27:31]
    t0 = datetime(y, mo, d, hh)
    if rel.strip() not in ("", "9999") and int(rel[:2]) <= 23:
        t_rel = datetime(y, mo, d, int(rel[:2]), int(rel[2:]) % 60)
        if t_rel > t0 + timedelta(hours=3):      # release on the previous day (e.g. 23 UTC for 00 UTC)
            t_rel -= timedelta(days=1)
    else:
        t_rel = t0
    P, T, Q = [], [], []
    for ln in lines[1:]:
        p, t = int(ln[9:15]), int(ln[22:27])
        rh, dpd = int(ln[28:33]), int(ln[34:39])
        if p < 0 or t <= -8888:
            continue
        pc, tc = p / 100.0, t / 10.0
        if dpd > -8888:
            td = tc - dpd / 10.0
            e = 6.112 * np.exp(17.67 * td / (td + 243.5))
        elif rh > -8888:
            e = rh / 1000.0 * 6.112 * np.exp(17.67 * tc / (tc + 243.5))
        else:
            e = np.nan
        P.append(pc); T.append(tc + 273.15); Q.append(622.0 * e / (pc - 0.378 * e))
    P, T, Q = map(np.asarray, (P, T, Q))
    Q = np.where(P >= Q_TOP, Q, np.nan)
    o = np.argsort(P)[::-1]
    P, T, Q = P[o], T[o], Q[o]
    keep = np.concatenate([[True], np.diff(P) < 0])      # strictly decreasing pressure
    return t_rel, P[keep], T[keep], Q[keep]


def on_grid(lp, P, X):
    ok = np.isfinite(X)
    return np.interp(lp, np.log(P[ok])[::-1], X[ok][::-1], left=np.nan, right=np.nan)


out, title, t_ov, fg_nc, obs, f_b, f_a = sys.argv[1:8]
obs = int(obs)
runs = [a.split("=", 1) for a in sys.argv[8:]]
t_ov = datetime.fromisoformat(t_ov)

g = nc.Dataset(fg_nc)["atmospheric_components"]
p = g["p"][obs].astype(float)
fg = {"t": g["T"][obs].astype(float), "q": g["q"][obs].astype(float)}

tb, Pb, Tb, Qb = read_igra(f_b)
ta, Pa, Ta, Qa = read_igra(f_a)
w = (t_ov - tb).total_seconds() / (ta - tb).total_seconds()        # weight of the later sonde
lp = np.log(p)
sb = {"t": on_grid(lp, Pb, Tb), "q": on_grid(lp, Pb, Qb)}
sa = {"t": on_grid(lp, Pa, Ta), "q": on_grid(lp, Pa, Qa)}
si = {k: (1 - w) * sb[k] + w * sa[k] for k in sb}

ret = {}
for lab, fn in runs:
    d = nc.Dataset(fn)
    ret[lab] = {k: np.ma.filled(d[k][0].astype(float), np.nan) for k in ("t", "q")}

COL = {"HELIOS-RT": "tab:blue", "OSS": "tab:orange"}


def style(lab):
    """colour by forward model (label starts with HELIOS-RT / OSS), dashed for 'repaired', dotted for 'sonde Sa'"""
    c = next((v for k, v in COL.items() if lab.startswith(k)), None)
    return dict(color=c, ls="--" if "repaired" in lab else (":" if "sonde Sa" in lab else "-"))

fig, ax = plt.subplots(1, 4, figsize=(15, 6.5), sharey=True)
lb = f"sonde {tb:%d %H:%M} (release)"; la = f"sonde {ta:%d %H:%M} (release)"
li = f"sonde at {t_ov:%H:%M} (time interp., w={w:.2f})"
for k, i, xl in (("t", 0, "T [K]"), ("q", 2, "H$_2$O [g/kg]")):
    a = ax[i]
    a.plot(sb[k], p, color="0.6", lw=0.8, ls=":", label=lb)
    a.plot(sa[k], p, color="0.6", lw=0.8, ls="--", label=la)
    a.plot(si[k], p, color="k", lw=1.2, label=li)
    a.plot(fg[k], p, color="tab:green", lw=0.9, ls="-.", label="first guess")
    for lab, r in ret.items():
        a.plot(r[k], p, lw=1.0, label=lab, **style(lab))
    a.set_xlabel(xl); a.grid(alpha=0.3)
    if k == "q":
        a.set_xscale("log")
    # departures from the interpolated sonde
    b = ax[i + 1]
    b.axvline(0, color="k", lw=0.6)
    for lab, r in [("first guess", fg)] + list(ret.items()):
        y = r[k] - si[k] if k == "t" else 100.0 * (r[k] / si[k] - 1.0)
        st = dict(color="tab:green", ls="-.") if lab == "first guess" else style(lab)
        b.plot(y, p, lw=1.0, label=lab, **st)
    b.plot(sb[k] - si[k] if k == "t" else 100.0 * (sb[k] / si[k] - 1.0), p, color="0.6", lw=0.8, ls=":")
    b.plot(sa[k] - si[k] if k == "t" else 100.0 * (sa[k] / si[k] - 1.0), p, color="0.6", lw=0.8, ls="--")
    b.set_xlabel("T − sonde [K]" if k == "t" else "H$_2$O − sonde [%]"); b.grid(alpha=0.3)
    if k == "q":
        b.set_xlim(-80, 80)
ax[0].set_yscale("log")
top = max(np.nanmin(np.where(np.isfinite(si["t"]), p, np.nan)), 5.0)
ax[0].set_ylim(p.max() * 1.02, top * 0.8)                       # log(p), surface at the bottom, up to the sonde top
ax[0].set_ylabel("pressure [hPa]")
ax[0].legend(fontsize=7, loc="upper right")

stats = []
for lab, r in [("first guess", fg)] + list(ret.items()):
    m = np.isfinite(si["t"]) & (p >= 100)
    mq = np.isfinite(si["q"]) & (p >= 300)
    stats.append(f"{lab}: T rms {np.sqrt(np.nanmean((r['t'][m] - si['t'][m]) ** 2)):.2f} K (1000-100 hPa), "
                 f"H2O rms of 100 ln(x/sonde) {np.sqrt(np.nanmean((100 * np.log(r['q'][mq] / si['q'][mq])) ** 2)):.0f} (surface-300 hPa)")
fig.suptitle(title + "\n" + "\n".join(stats), fontsize=9)
fig.tight_layout()
fig.savefig(out, dpi=110)
print("saved", out)
print("\n".join(stats))
