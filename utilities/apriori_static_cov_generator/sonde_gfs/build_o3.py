"""Static ozone a priori covariance (ln O3 mass mixing ratio) on the AMETHYST 81-level hybrid grid.
Departures = ln O3(sonde) - ln O3(first guess); the Italy first-guess ozone is one fixed profile above ~300 hPa
(a climatology), so the departures are the variability around it.  WOUDC ECC ozonesondes, 35-52N 7W-25E,
June-August 2021-2023.  Same method as build_cov_hl.py: mean removed, sonde error (ln 0.05) subtracted,
correlated part fitted (alpha exp(-d^2/2L^2)) and kept, non-stationary Gaussian correlation, sd smoothed.
Above the sonde coverage (O_TOP): sd and correlation length taken from the current O3 a priori.
usage: build_o3.py WOUDC_DIR FG.nc CURRENT_apriori.nc COV_TQ.npz OUT.npz"""
import sys, json, glob, numpy as np, netCDF4 as nc
wd, fgf, curf, tqf, out = sys.argv[1:6]
O_TOP = 15.0; SE = 0.05; DMAX = 0.5; SIG_SD = 2.0; SIG_FIT = 2.0
F = nc.Dataset(fgf)["atmospheric_components"]; P = np.asarray(F["p"][:], float); SP = np.asarray(F["sp"][:], float)
ab = np.load(tqf)["ab"] if "ab" in np.load(tqf).files else None
ab = np.linalg.lstsq(np.c_[np.ones_like(SP), SP], P, rcond=None)[0]; ab[1][np.abs(ab[1]) < 1e-6] = 0.0
i0 = np.argmax(SP); pref = P[i0]; n = pref.size
fgo = np.asarray(F["O3"][i0], float)       # ln(kg/kg)
lp = np.log(pref)
rows, info = [], []
for f in sorted(glob.glob(f"{wd}/woudc_*.json")):
    for ft in json.load(open(f)):
        pr = ft["properties"]
        try:
            pp = np.array(pr["pressure"], float); o3 = np.array(pr["o3partialpressure"], float)
        except (TypeError, ValueError):
            continue
        ok = np.isfinite(pp) & np.isfinite(o3) & (pp > 0) & (o3 > 0)
        pp, o3 = pp[ok], o3[ok]
        if pp.size < 50 or pp.min() > 50: continue
        o = np.argsort(pp)[::-1]; pp, o3 = pp[o], o3[o]; k = np.r_[True, np.diff(pp) < 0]; pp, o3 = pp[k], o3[k]
        mmr = np.log(o3 * 1e-3 / (pp * 100.0) * 47.997 / 28.964)
        sp = pp[0]; pk = ab[0] + ab[1] * sp
        so = np.interp(np.log(pk), np.log(pp)[::-1], mmr[::-1], left=np.nan, right=np.nan)
        go = np.interp(np.log(pk), lp[::-1], fgo[::-1])
        rows.append(so - go); info.append((pr["station_name"], pr["timestamp_date"][:10]))
X = np.array(rows); print("profiles", X.shape[0], "stations", sorted(set(s for s, _ in info)))
m = np.nanmean(X, 0); A = np.nan_to_num(X - m); M = np.isfinite(X).astype(float); cnt = M.T @ M
C = (A.T @ A) / np.maximum(cnt - 1, 1); sdD = np.sqrt(np.diag(C))
with np.errstate(invalid="ignore", divide="ignore"): RD = C / np.outer(sdD, sdD)
ok = (np.diag(cnt) >= 0.5 * np.diag(cnt).max()) & (pref >= O_TOP)
sd = np.sqrt(np.maximum(sdD ** 2 - SE ** 2, 0.5 * sdD ** 2))
Rs = RD * np.outer(sdD, sdD) / np.outer(sd, sd)
g = nc.Dataset(curf)["atmospheric_components/Covariances"]; CO = np.asarray(g["O3"][0], float); sdO = np.sqrt(np.diag(CO)); RO = CO / np.outer(sdO, sdO)
Ls = np.exp(np.linspace(np.log(0.01), np.log(1.5), 200))
def fit(R, sel, i, afix=None):
    j = np.where(sel & (np.abs(lp - lp[i]) <= DMAX) & (np.arange(n) != i))[0]
    if j.size < 2: return np.nan, np.nan
    d = lp[j] - lp[i]; r = R[i, j]; mm = np.isfinite(r); d, r = d[mm], r[mm]
    if r.size < 2: return np.nan, np.nan
    best = (np.inf, np.nan, np.nan)
    for L in Ls:
        gg = np.exp(-d ** 2 / (2 * L * L)); a = afix if afix is not None else min(1.0, max(0.0, (gg @ r) / (gg @ gg)))
        e = np.sum((r - a * gg) ** 2)
        if e < best[0]: best = (e, a, L)
    return best[1], best[2]
def smooth(v, sig):
    mm = int(4 * sig) + 1; x = np.r_[v[mm:0:-1], v, v[-2:-mm - 2:-1]]
    k = np.arange(-mm, mm + 1); w = np.exp(-0.5 * (k / sig) ** 2); w /= w.sum()
    return np.convolve(x, w, mode="same")[mm:mm + v.size]
def fill(v):
    gd = np.isfinite(v); return np.interp(np.arange(n), np.where(gd)[0], v[gd])
aL = np.array([fit(Rs, ok, i) if ok[i] else (np.nan, np.nan) for i in range(n)])
aLo = np.array([fit(RO, ~ok, i, afix=1.0) if not ok[i] else (np.nan, np.nan) for i in range(n)])
a = aL[:, 0].copy(); a[(a < 0.05)] = np.nan; a = fill(a); top = np.where(ok)[0].max(); a[~ok] = a[top]; a = np.clip(smooth(a, SIG_FIT), 0.05, 1)
L = np.where(ok, aL[:, 1], aLo[:, 1]); L = np.exp(smooth(np.log(fill(L)), SIG_FIT))
sdc = np.sqrt(a) * sd
f = np.median(sdc[(pref <= 50) & ok] / sdO[(pref <= 50) & ok]); sdc = np.where(ok, sdc, f * sdO); sdc = smooth(sdc, SIG_SD)
LL = L[:, None] ** 2 + L[None, :] ** 2
R = np.sqrt(2 * np.outer(L, L) / LL) * np.exp(-(lp[:, None] - lp[None, :]) ** 2 / LL)
ev, V = np.linalg.eigh(R); R = (V * np.maximum(ev, 1e-4 * ev.max())) @ V.T; dd = np.sqrt(np.diag(R)); R = R / np.outer(dd, dd)   # numerical PD floor
Cn = R * np.outer(sdc, sdc)
np.savez(out, p=pref, C=Cn, R=R, sd=sdc, sd_raw=sdD, sd_cur=sdO, mean=m, count=np.diag(cnt), ok=ok, alpha=a, L=L,
         alpha_raw=aL[:, 0], L_raw=np.where(ok, aL[:, 1], aLo[:, 1]), scale_above=f, settings=np.array([O_TOP, SE, DMAX, SIG_SD, SIG_FIT]))
print("min eig %.2e; scale of current sd above O_TOP %.2f" % (np.linalg.eigvalsh(R).min(), f))
print("    p    n    bias   sd raw  alpha  L     sd Sa  | current sd  R(+1) new/cur")
for k in list(range(0, 50, 3)) + list(range(50, 70, 3)):
    print("%7.1f %4d %+6.2f  %5.2f  %5.2f %5.3f  %5.2f  |  %5.2f  %5.2f/%5.2f" % (pref[k], np.diag(cnt)[k], m[k], sdD[k], a[k], L[k], sdc[k], sdO[k], R[k, k + 1], RO[k, k + 1]))
