#!/usr/bin/env python
"""Rebuild the T / H2O a priori correlations of an AMETHYST apriori.nc from radiosonde statistics, keeping the
variances of the input file.

For every FOV (on its own pressure grid, fg.nc):
  - anomalies of T and ln q of the selected IGRA2 soundings (minus the station / month / hour mean) give the
    correlations T-T (p >= T_TOP), lnq-lnq and T-lnq (p >= Q_TOP);
  - pairs outside the sonde range use a Gaussian correlation in ln p, r = exp(-(dlnp)^2 / (2 L^2)), with L fitted
    to the sonde correlations of the top sonde layer (T-lnq outside the sonde range: 0);
  - the joint [T, lnq] correlation is made positive definite (eigenvalues floored at FLOOR x largest, then unit
    diagonal again) and scaled with the standard deviations of the input file: T, q, T_q blocks.
O3 is copied from the input file.
With --sonde-sd the standard deviations themselves also come from the sonde anomalies where the sondes have data
(T for p >= T_TOP, ln q for p >= Q_TOP; floors --sd-min-t / --sd-min-q); above, the input standard deviations are
scaled by r(top) ** exp(-dlnp / --sd-taper), r(top) = sonde / input sd at the top sonde level, so the profile of
standard deviations has no step at the top of the sonde range.

usage: apriori_from_sondes.py FG_NC APRIORI_IN APRIORI_OUT IGRA_ZIP [IGRA_ZIP ...]
         [--months 10,11,12] [--years 2010-2025] [--ttop 20] [--qtop 300] [--floor 1e-3] [--fovs 256,441,468]
         [--sonde-sd] [--sd-min-t 0.5] [--sd-min-q 0.05] [--sd-taper 0.5]
  --fovs: rebuild only these FOVs (the others keep the input matrices)
"""
import argparse
import io
import shutil
import zipfile
import netCDF4 as nc
import numpy as np


def soundings(zip_path, months, years):
    """yield (station, month, hour, lnp[desc p], T, lnq) from an IGRA2 por zip (q from dew-point depression)"""
    z = zipfile.ZipFile(zip_path)
    st = zip_path.split("/")[-1][:11]
    with z.open(z.namelist()[0]) as fh:
        cur = None
        for raw in io.TextIOWrapper(fh, encoding="ascii", errors="replace"):
            if raw.startswith("#"):
                if cur is not None and len(cur[3]) > 10:
                    yield finish(*cur)
                y, mo, hh = int(raw[13:17]), int(raw[18:20]), int(raw[24:26])
                cur = (st, mo, hh, [], [], []) if (mo in months and years[0] <= y <= years[1]) else None
                continue
            if cur is None:
                continue
            p, t, dpd = int(raw[9:15]), int(raw[22:27]), int(raw[34:39])
            if p <= 0 or t <= -8888:
                continue
            tc = t / 10.0
            if dpd > -8888:
                td = tc - dpd / 10.0
                e = 6.112 * np.exp(17.67 * td / (td + 243.5))
                q = 0.622 * e / (p / 100.0 - 0.378 * e)
            else:
                q = np.nan
            cur[3].append(p / 100.0); cur[4].append(tc + 273.15); cur[5].append(q)
        if cur is not None and len(cur[3]) > 10:
            yield finish(*cur)


def finish(st, mo, hh, P, T, Q):
    P, T, Q = map(np.asarray, (P, T, Q))
    o = np.argsort(-P)
    P, T, Q = P[o], T[o], Q[o]
    k = np.concatenate([[True], np.diff(P) < 0])
    return st, mo, hh, np.log(P[k]), T[k], np.log(np.where(Q[k] > 0, Q[k], np.nan))


def interp(lpg, lps, x):
    """sonde values on the grid (lpg, lps descending in p): NaN outside the sonde range or where x is NaN"""
    ok = np.isfinite(x)
    if ok.sum() < 5:
        return np.full(lpg.size, np.nan)
    xs, ls = x[ok], lps[ok]
    v = np.interp(-lpg, -ls, xs, left=np.nan, right=np.nan)
    # below the lowest sonde level by < 10 hPa (FOV surface slightly higher pressure): nearest value
    lo = (lpg > ls[0]) & (np.exp(lpg) - np.exp(ls[0]) < 10.0)
    v[lo] = xs[0]
    return v


def gauss(lp, L):
    d = lp[:, None] - lp[None, :]
    return np.exp(-d ** 2 / (2 * L ** 2))


def fit_L(R, lp, idx):
    """length scale from the correlations between levels idx (pairs within 1 ln p unit)"""
    d, r = [], []
    for a in idx:
        for b in idx:
            dd = abs(lp[a] - lp[b])
            if 0 < dd < 1.0 and 0.05 < R[a, b] < 0.999:
                d.append(dd); r.append(R[a, b])
    d, r = np.asarray(d), np.asarray(r)
    return float(np.sqrt(np.sum(d ** 2) / np.sum(-2 * np.log(r)))) if d.size else 0.3


def sonde_sd(lp, anom, sd_in, top, sd_min, taper, nmin=30):
    """sd from the sonde anomalies for p >= top (levels with >= nmin values), input sd above, tapered (see doc)"""
    p = np.exp(lp)
    n = np.isfinite(anom).sum(0)
    with np.errstate(invalid="ignore"):
        ss = np.sqrt(np.nanmean(anom ** 2, axis=0))
    ok = (p >= top) & (n >= nmin) & np.isfinite(ss)
    if not ok.any():
        return sd_in.copy()
    out = sd_in.copy()
    out[ok] = np.maximum(ss[ok], sd_min)
    itop = np.where(ok)[0][np.argmin(p[ok])]
    r = out[itop] / sd_in[itop]
    above = p < p[itop]
    out[above] = sd_in[above] * r ** np.exp(-(lp[itop] - lp[above]) / taper)
    # levels inside the range without enough sondes (e.g. below the lowest sonde level): nearest valid level
    gap = (~ok) & (p >= p[itop])
    for k in np.where(gap)[0]:
        j = np.where(ok)[0][np.argmin(np.abs(lp[ok] - lp[k]))]
        out[k] = out[j]
    return out


def build_fov(lp, anomT, anomQ, sdT, sdQ, ttop, qtop, floor):
    n = lp.size
    p = np.exp(lp)
    cT, cQ = p >= ttop, p >= qtop
    X = np.concatenate([anomT[:, cT], anomQ[:, cQ]], axis=1)
    good = np.all(np.isfinite(X), axis=1)
    X = X[good]
    C = np.corrcoef(X, rowvar=False)
    nt = cT.sum()
    Rs_TT, Rs_QQ, Rs_TQ = C[:nt, :nt], C[nt:, nt:], C[:nt, nt:]
    iT, iQ = np.where(cT)[0], np.where(cQ)[0]
    LT = fit_L(Rs_TT, lp[iT], range(max(0, nt - 8), nt))
    LQ = fit_L(Rs_QQ, lp[iQ], range(max(0, len(iQ) - 8), len(iQ)))
    RTT, RQQ, RTQ = gauss(lp, LT), gauss(lp, LQ), np.zeros((n, n))
    RTT[np.ix_(iT, iT)] = Rs_TT
    RQQ[np.ix_(iQ, iQ)] = Rs_QQ
    RTQ[np.ix_(iT, iQ)] = Rs_TQ
    R = np.block([[RTT, RTQ], [RTQ.T, RQQ]])
    R = (R + R.T) / 2
    ev, V = np.linalg.eigh(R)
    nneg = int((ev <= floor * ev[-1]).sum())
    R2 = (V * np.maximum(ev, floor * ev[-1])) @ V.T
    s = 1 / np.sqrt(np.diag(R2))
    R2 = R2 * s[:, None] * s[None, :]
    change = float(np.abs(R2 - R).max())
    sd = np.concatenate([sdT, sdQ])
    S = R2 * sd[:, None] * sd[None, :]
    return S[:n, :n], S[n:, n:], S[:n, n:], dict(nsonde=int(good.sum()), LT=LT, LQ=LQ, floored=nneg,
                                                  max_corr_change=change)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("fg"); ap.add_argument("src"); ap.add_argument("dst"); ap.add_argument("igra", nargs="+")
    ap.add_argument("--months", default="10,11,12"); ap.add_argument("--years", default="2010-2025")
    ap.add_argument("--ttop", type=float, default=20.0); ap.add_argument("--qtop", type=float, default=300.0)
    ap.add_argument("--floor", type=float, default=1e-3); ap.add_argument("--fovs", default=None)
    ap.add_argument("--sonde-sd", action="store_true", help="standard deviations from the sondes too")
    ap.add_argument("--sd-min-t", type=float, default=0.5); ap.add_argument("--sd-min-q", type=float, default=0.05)
    ap.add_argument("--sd-taper", type=float, default=0.5)
    a = ap.parse_args()
    months = {int(m) for m in a.months.split(",")}
    years = tuple(int(y) for y in a.years.split("-"))

    S = [s for z in a.igra for s in soundings(z, months, years)]
    print(f"{len(S)} soundings ({', '.join(a.igra)}), months {sorted(months)}, years {years}")

    g = nc.Dataset(a.fg)["atmospheric_components"]
    P = g["p"][:].astype(float)
    shutil.copyfile(a.src, a.dst)
    d = nc.Dataset(a.dst, "a")
    C = d["atmospheric_components"]["Covariances"]
    for k in ("T", "q", "T_q"):
        C[k].set_auto_mask(False)
    fovs = range(P.shape[0]) if a.fovs is None else [int(x) for x in a.fovs.split(",")]
    for i in fovs:
        lp = np.log(P[i])
        T = np.array([interp(lp, s[3], s[4]) for s in S])
        Q = np.array([interp(lp, s[3], s[5]) for s in S])
        # anomalies: minus the mean of the same station / month / hour (00 or 12)
        key = np.array([f"{s[0]}{s[1]:02d}{(s[2] + 6) // 12 % 2}" for s in S])
        for kk in np.unique(key):
            m = key == kk
            T[m] -= np.nanmean(T[m], axis=0)
            Q[m] -= np.nanmean(Q[m], axis=0)
        sdT = np.sqrt(np.diag(C["T"][i].astype(float)))
        sdQ = np.sqrt(np.diag(C["q"][i].astype(float)))
        if a.sonde_sd:
            sdT0, sdQ0 = sdT, sdQ
            sdT = sonde_sd(lp, T, sdT, a.ttop, a.sd_min_t, a.sd_taper)
            sdQ = sonde_sd(lp, Q, sdQ, a.qtop, a.sd_min_q, a.sd_taper)
            print(f"FOV {i}: sd T sfc {sdT0[0]:.2f} -> {sdT[0]:.2f} K, 850 hPa-ish {sdT0[np.argmin(abs(lp-np.log(850)))]:.2f}"
                  f" -> {sdT[np.argmin(abs(lp-np.log(850)))]:.2f}; sd lnq sfc {sdQ0[0]:.2f} -> {sdQ[0]:.2f}")
        sT, sQ, sTQ, info = build_fov(lp, T, Q, sdT, sdQ, a.ttop, a.qtop, a.floor)
        C["T"][i] = sT.astype(np.float32); C["q"][i] = sQ.astype(np.float32); C["T_q"][i] = sTQ.astype(np.float32)
        print(f"FOV {i}: {info['nsonde']} complete soundings, L_T {info['LT']:.2f}, L_q {info['LQ']:.2f} (ln p), "
              f"eigenvalues floored {info['floored']}, max correlation change {info['max_corr_change']:.3f}")
    d.close()


if __name__ == "__main__":
    main()
