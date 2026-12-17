#!/usr/bin/env python
"""Validate scene retrievals (OSS, HELIOS-RT) and their first guess against IGRA2 radiosondes.

usage: validate_sondes.py RESULTS_DIR SONDE_DIR OUT_DIR [--maxdist 60]

RESULTS_DIR  /mnt/miwa/ann/amethyst_retrievals: one folder per scene (SCENES below) with fg.nc and
             {oss,helios}_scene.nc from merge_scene.py
SONDE_DIR    IGRA2 por archives <ID>-data.txt.zip and igra2-station-list.txt

Every station with a retrieved FOV within --maxdist km is used. Collocated FOV = the closest FOV that
BOTH forward models retrieved (the closest one retrieved by the available model if only one exists).
The sonde at the overpass is the linear time interpolation (release times) of the two soundings that
bracket the overpass within 13 h; one sounding within 3 h is used alone.
T compared from the surface to 10 hPa, H2O (specific humidity from dew-point depression) up to 300 hPa.
Outputs: validation_table.txt (per sonde and pooled), validation_profiles.png (pooled mean/std of the
departures on a common log-p grid), profiles/<scene>_<station>.png, profiles/<scene>_<station>_layers.png.

Besides the level-by-level departures (sensitive to the vertical placement of sharp features such as the
trade-wind inversion, which the retrieval cannot resolve), two comparisons that remove the vertical-resolution
mismatch (2026-12-17):
  layers  T layer means (ln p weighted) in T_LAYERS (about 1 km in the troposphere) and the H2O column
          int q dp in Q_LAYERS (about 2 km); H2O departure = 100 ln(W / W_sonde). Profile and sonde both on the
          FOV levels.
  AK      sonde smoothed with the averaging kernel of the retrieval (Rodgers and Connor 2003):
          x_s = x_a + A (x_sonde - x_a), x = [T, ln q] on the 81 retrieval levels, x_a = first guess (the
          AMETHYST a priori mean). A is rebuilt from the transformed-retrieval outputs of the processor
          (amethyst_code_transform.py, approach 2): DA_Hret = Lambda V Sa^-1/2 (R = 20 leading components),
          so with M = DA_Hret / Lambda,  A = Sa M' diag(Lambda^2 / (1 + Lambda^2)) M,  Sa = the [T, ln q] block
          of the FOV's apriori.nc (T, q, T_q). The T / H2O block only: the coupling to skin T, emissivity and
          O3 is not included. Sonde levels without data (below its first / above its last level, q above
          RH_TOP) are set to x_a, i.e. left to the a priori; statistics only where the sonde has data.
"""
import argparse
import glob
import io
import os
import zipfile
from datetime import datetime, timedelta

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FormatStrFormatter, NullLocator
import netCDF4 as nc
import numpy as np

SCENES = [  # folder, label, overpass (UTC)
    ("hawaii_iasi_20201120", "Hawaii IASI", datetime(2020, 11, 20, 6, 26)),
    ("hawaii_cris_20201120", "Hawaii CrIS", datetime(2020, 11, 20, 12, 14)),
    ("siberia_iasi_20220808", "Siberia IASI", datetime(2022, 8, 8, 13, 49)),
    ("italy_iasi_20220715", "Italy IASI", datetime(2022, 7, 15, 9, 52)),
    ("italy_cris_20220715", "Italy CrIS", datetime(2022, 7, 15, 11, 54)),
    ("alaska_cris_20220820", "Arctic CrIS", datetime(2022, 8, 20, 10, 50)),
]
MODELS = [("oss", "OSS", "tab:orange"), ("helios", "HELIOS-RT", "tab:blue")]
Q_TOP, T_TOP = 300.0, 10.0   # humidity statistics up to Q_TOP, temperature up to T_TOP
RH_TOP = 100.0               # humidity plotted up to RH_TOP (sonde humidity above Q_TOP is less reliable)
PGRID = np.exp(np.linspace(np.log(1050.0), np.log(T_TOP), 60))
T_LAYERS = (1100.0, 925.0, 850.0, 700.0, 600.0, 500.0, 400.0, 300.0, 250.0, 200.0, 150.0, 100.0)
Q_LAYERS = (1100.0, 850.0, 700.0, 500.0, 400.0, 300.0)
R_EARTH = 6371.0
COAST = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))),
                     "ancillary", "maps", "coast_gshhs_i.npz")   # GSHHS intermediate coastlines (lon, lat)


def coastlines(ax, box):
    """draw the GSHHS coastline segments that touch box = (lon0, lon1, lat0, lat1)"""
    if not os.path.exists(COAST):
        return
    c = np.load(COAST)
    xy, n = c["xy"], c["n"]
    lon0, lon1, lat0, lat1 = box
    for seg in np.split(xy, np.cumsum(n)[:-1]):
        if (seg[:, 0].max() >= lon0 and seg[:, 0].min() <= lon1 and seg[:, 1].max() >= lat0
                and seg[:, 1].min() <= lat1):
            ax.plot(seg[:, 0], seg[:, 1], color="0.25", lw=0.6, zorder=1)


def dist_km(lat1, lon1, lat2, lon2):
    p1, p2 = np.radians(lat1), np.radians(lat2)
    a = np.sin((p2 - p1) / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(np.radians(lon2 - lon1) / 2) ** 2
    return 2 * R_EARTH * np.arcsin(np.sqrt(a))


def stations(sonde_dir):
    st = {}
    for ln in open(os.path.join(sonde_dir, "igra2-station-list.txt")):
        try:
            st[ln[:11]] = (float(ln[12:20]), float(ln[21:30]), ln[41:71].strip())
        except ValueError:
            pass
    return st


def soundings(zip_path, t0, t1):
    """IGRA2 soundings with nominal time in [t0, t1] -> list of (release time, P, T, Q)"""
    out = []
    with zipfile.ZipFile(zip_path) as z:
        txt = io.TextIOWrapper(z.open(z.namelist()[0]), encoding="ascii", errors="replace")
        block, keep = None, False
        for ln in txt:
            if ln.startswith("#"):
                if keep and block:
                    out.append(parse(block))
                y, mo, d, hh = int(ln[13:17]), int(ln[18:20]), int(ln[21:23]), int(ln[24:26])
                keep = hh <= 23 and t0 <= datetime(y, mo, d, hh) <= t1
                block = [ln] if keep else None
            elif keep:
                block.append(ln)
        if keep and block:
            out.append(parse(block))
    return [s for s in out if s[1].size > 5]


def parse(lines):
    h = lines[0]
    y, mo, d, hh = int(h[13:17]), int(h[18:20]), int(h[21:23]), int(h[24:26])
    rel = h[27:31]
    t0 = datetime(y, mo, d, hh)
    t_rel = t0
    if rel.strip() not in ("", "9999") and int(rel[:2]) <= 23:
        t_rel = datetime(y, mo, d, int(rel[:2]), int(rel[2:]) % 60)
        if t_rel > t0 + timedelta(hours=3):
            t_rel -= timedelta(days=1)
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
    Q = np.where(P >= RH_TOP, Q, np.nan)
    o = np.argsort(P)[::-1]
    P, T, Q = P[o], T[o], Q[o]
    k = np.concatenate([[True], np.diff(P) < 0]) if P.size else np.zeros(0, bool)
    return t_rel, P[k], T[k], Q[k]


def on_grid(p_out, P, X):
    ok = np.isfinite(X)
    if ok.sum() < 2:
        return np.full(p_out.shape, np.nan)
    return np.interp(np.log(p_out), np.log(P[ok])[::-1], X[ok][::-1], left=np.nan, right=np.nan)


def sonde_at(snd, t_ov, p, mode="interp", near_h=3.0):
    """sonde at the overpass on levels p -> ({t, q}, short description, [(release time, weight), ...])
    mode interp: linear time interpolation of the two soundings that bracket the overpass;
    mode nearest: the closest sounding alone if within near_h hours, else as interp"""
    if mode == "nearest" and snd:
        c = min(snd, key=lambda s: abs((s[0] - t_ov).total_seconds()))
        if abs((c[0] - t_ov).total_seconds()) <= near_h * 3600:
            return ({"t": on_grid(p, c[1], c[2]), "q": on_grid(p, c[1], c[3])}, f"{c[0]:%d %H:%M} nearest",
                    [(c[0], 1.0)])
    before = [s for s in snd if s[0] <= t_ov and t_ov - s[0] <= timedelta(hours=13)]
    after = [s for s in snd if s[0] > t_ov and s[0] - t_ov <= timedelta(hours=13)]
    b = max(before, key=lambda s: s[0]) if before else None
    a = min(after, key=lambda s: s[0]) if after else None
    if b and a:
        w = (t_ov - b[0]).total_seconds() / (a[0] - b[0]).total_seconds()
        desc = f"{b[0]:%d %H:%M}/{a[0]:%d %H:%M} w={w:.2f}"
        return ({k: (1 - w) * on_grid(p, b[1], b[i]) + w * on_grid(p, a[1], a[i])
                 for k, i in (("t", 2), ("q", 3))}, desc, [(b[0], 1 - w), (a[0], w)])
    one = [s for s in (b, a) if s and abs((s[0] - t_ov).total_seconds()) <= 3 * 3600]
    if one:
        s = one[0]
        return ({"t": on_grid(p, s[1], s[2]), "q": on_grid(p, s[1], s[3])}, f"{s[0]:%d %H:%M} only",
                [(s[0], 1.0)])
    return None, None, None


def load(path, keys, optional=()):
    d = nc.Dataset(path)
    out = {k: np.ma.filled(d[k][:].astype(float), np.nan) for k in keys}
    out.update({k: np.ma.filled(d[k][:].astype(float), np.nan) for k in optional if k in d.variables})
    return out


def departures(prof, s, p):
    """T [K] and 100 ln(q/q_sonde) on the profile levels, T only above T_TOP, q only below Q_TOP"""
    dt = np.where(p >= T_TOP, prof["t"] - s["t"], np.nan)
    dq = np.where(p >= Q_TOP, 100.0 * np.log(prof["q"] / s["q"]), np.nan)
    return dt, dq


def rh(t, q, p):
    """relative humidity [%] over water from T [K], specific humidity q [g/kg] and p [hPa]"""
    qq = q / 1000.0
    e = qq * p / (0.622 + 0.378 * qq)
    tc = t - 273.15
    return 100.0 * e / (6.112 * np.exp(17.67 * tc / (tc + 243.5)))


def rms(x):
    return np.sqrt(np.nanmean(x ** 2)) if np.isfinite(x).any() else np.nan


def layers(p, x, bounds, kind):
    """layer values of profile x on levels p (surface first): kind 'T' = ln p weighted mean,
    'W' = int x dp [x hPa]; the lowest layer starts at the lowest level; NaN where x does not cover the layer"""
    out = []
    lp = np.log(p)[::-1]
    for pb, pt in zip(bounds[:-1], bounds[1:]):
        pb = min(pb, p[0])
        if pb <= pt * 1.01:
            out.append(np.nan)
            continue
        g = np.linspace(np.log(pb), np.log(pt), 41)
        xi = np.interp(g, lp, x[::-1], left=np.nan, right=np.nan)
        if not np.all(np.isfinite(xi)):
            out.append(np.nan)
        elif kind == "T":
            out.append(np.trapz(xi, g) / (g[-1] - g[0]))
        else:
            out.append(np.trapz(xi, np.exp(g)) * -1.0)
    return np.array(out)


def layer_departures(prof, s, p):
    """layer T departures [K] (T_LAYERS) and 100 ln(W/W_sonde) (Q_LAYERS)"""
    dt = layers(p, prof["t"], T_LAYERS, "T") - layers(p, s["t"], T_LAYERS, "T")
    dq = 100.0 * np.log(layers(p, prof["q"], Q_LAYERS, "W") / layers(p, s["q"], Q_LAYERS, "W"))
    return dt, dq


def averaging_kernel(r, k, cov):
    """[T, ln q] averaging kernel (2 nlev x 2 nlev) of FOV k rebuilt from DA_Hret / DA_Lambda (see the
    module docstring); None if the outputs are missing"""
    if "DA_Hret" not in r:
        return None
    H, lam = r["DA_Hret"][k], r["DA_Lambda"][k]
    ok = np.isfinite(lam) & (lam > 0) & np.all(np.isfinite(H), axis=1)
    if not ok.any():
        return None
    M = H[ok] / lam[ok, None]
    D = lam[ok] ** 2 / (1.0 + lam[ok] ** 2)
    n = M.shape[1] // 2
    T, Q, TQ = (np.asarray(cov[v][k], float) for v in ("T", "q", "T_q"))
    Sa = np.block([[T[:n, :n], TQ[:n, :n]], [TQ[:n, :n].T, Q[:n, :n]]])
    return Sa @ (M.T * D) @ M


def smooth_sonde(s, xa, A):
    """sonde smoothed by A: x_a + A (x_sonde - x_a) in [T, ln q]; levels without sonde data -> x_a"""
    n = A.shape[0] // 2
    xs = np.concatenate([s["t"][:n], np.log(s["q"][:n])])
    x0 = np.concatenate([xa["t"][:n], np.log(xa["q"][:n])])
    xs = np.where(np.isfinite(xs), xs, x0)
    x = x0 + A @ (xs - x0)
    t, q = np.full(s["t"].shape, np.nan), np.full(s["q"].shape, np.nan)
    t[:n] = np.where(np.isfinite(s["t"][:n]), x[:n], np.nan)
    q[:n] = np.where(np.isfinite(s["q"][:n]), np.exp(x[n:]), np.nan)
    return {"t": t, "q": q}


def stats(dt, dq, p=None):
    """(T rms, T bias, Q rms); level departures: T sfc-100 hPa when p is given"""
    if p is not None:
        dt = dt[p >= 100]
    return rms(dt), (np.nanmean(dt) if np.isfinite(dt).any() else np.nan), rms(dq)


def layers_figure(out, folder, sid, label, sname, k, dist, land, p, s, profs, smoothed, title_times):
    """level departures vs the raw sonde (dotted) and vs the AK-smoothed sonde (solid), and layer departures"""
    cols = {"first guess": "tab:green", "OSS": "tab:orange", "HELIOS-RT": "tab:blue"}
    fig, ax = plt.subplots(2, 2, figsize=(12, 10.5))
    rh_s = np.where(p >= RH_TOP, rh(s["t"], s["q"], p), np.nan)
    for n, pr in profs.items():
        c = cols[n]
        dt, _ = departures(pr, s, p)
        rh_m = np.where(p >= RH_TOP, rh(pr["t"], pr["q"], p), np.nan)
        ls = "-." if n == "first guess" else ":"
        ax[0, 0].plot(dt, p, color=c, lw=1, ls=ls, label=f"{n} − sonde")
        ax[0, 1].plot(rh_m - rh_s, p, color=c, lw=1, ls=ls, label=f"{n} − sonde")
        if n in smoothed:
            ss = smoothed[n]
            dts, _ = departures(pr, ss, p)
            rh_ss = np.where(p >= RH_TOP, rh(ss["t"], ss["q"], p), np.nan)
            ax[0, 0].plot(dts, p, color=c, lw=1.4, label=f"{n} − AK-smoothed sonde")
            ax[0, 1].plot(rh_m - rh_ss, p, color=c, lw=1.4, label=f"{n} − AK-smoothed sonde")
        for j, (bounds, ref) in enumerate(((T_LAYERS, s), (Q_LAYERS, s))):
            dl = layer_departures(pr, ref, p)[j]
            if j == 1:                                  # water column: plot (W / W_sonde - 1) in % (table keeps 100 ln)
                dl = 100.0 * np.expm1(dl / 100.0)
            pb = np.minimum(np.array(bounds[:-1]), p[0]); pt = np.array(bounds[1:])
            for i in range(dl.size):
                lab = f"{n} − sonde" if i == 0 else None
                ax[1, j].plot([dl[i], dl[i]], [pb[i], pt[i]], color=c, lw=1.2, ls=ls if n == "first guess" else "--",
                              label=lab)
            if n in smoothed:
                dl = layer_departures(pr, smoothed[n], p)[j]
                if j == 1:
                    dl = 100.0 * np.expm1(dl / 100.0)
                for i in range(dl.size):
                    ax[1, j].plot([dl[i], dl[i]], [pb[i], pt[i]], color=c, lw=2.4,
                                  label=f"{n} − AK-smoothed sonde" if i == 0 else None)
    for x, top, ticks in ((ax[0, 0], T_TOP, (1000, 850, 700, 500, 300, 200, 100, 50, 30, 20, 10)),
                          (ax[0, 1], RH_TOP, (1000, 850, 700, 600, 500, 400, 300, 250, 200, 150, 100)),
                          (ax[1, 0], 100.0, (1000, 925, 850, 700, 600, 500, 400, 300, 250, 200, 150, 100)),
                          (ax[1, 1], Q_TOP, (1000, 850, 700, 500, 400, 300))):
        x.set_yscale("log"); x.set_ylim(p[0] * 1.02, top * 0.95); x.grid(alpha=0.3)
        x.axvline(0, color="k", lw=0.6)
        x.yaxis.set_major_locator(FixedLocator(ticks)); x.yaxis.set_major_formatter(FormatStrFormatter("%g"))
        x.yaxis.set_minor_locator(NullLocator()); x.set_ylabel("pressure [hPa]")
        x.legend(fontsize=7, loc="upper left")
    ax[0, 1].axhline(Q_TOP, color="0.5", lw=0.6, ls=":")
    lim = np.nanmax(np.abs(ax[0, 1].get_xlim())); ax[0, 1].set_xlim(-min(lim, 60), min(lim, 60))
    ax[0, 0].set_xlabel("T departure [K] (levels)"); ax[0, 1].set_xlabel("RH departure [%RH] (levels)")
    ax[1, 0].set_xlabel("layer-mean T departure [K]")
    ax[1, 1].set_xlabel("layer H$_2$O column W / W$_{sonde}$ − 1 [%] (W = ∫ q dp, not RH)")
    fig.suptitle(f"{label} — {sname}: FOV {k} ({dist:.1f} km, {'land' if land else 'sea'}).  "
                 f"Sonde release(s): {title_times}\nThin dotted/dashed: vs the sonde; solid: vs the sonde smoothed "
                 "with the retrieval averaging kernel, x$_a$ + A (x$_{sonde}$ − x$_a$)", fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "profiles", f"{folder}_{sid}_layers.png"), dpi=110)
    plt.close(fig)


def emissivity(fg, k, coeff):
    """surface emissivity spectrum of FOV k for the eigenvector coefficients (NaN = not used)"""
    sc = fg["surface_components"]
    wn = np.asarray(sc["ModelWaveNumbers"][:], float)
    F = np.asarray(sc["ModelFunctions"][k], float)
    B = np.asarray(sc["ModelFunctionsBias"][k], float)
    c = np.asarray(coeff, float)
    c = c[np.isfinite(c) & (np.abs(c) < 1e19)]
    x = B + (F[:c.size].T @ c if c.size else 0.0)
    return wn, 1.0 / (1.0 + np.exp(-x)), c.size


def surface_figure(out, folder, sid, label, sname, k, dist, land, fg, res, s, p, t_ov, times):
    """surface emissivity (first guess, OSS, HELIOS-RT) at the collocated FOV, skin temperatures as text"""
    fig, ax = plt.subplots(figsize=(13, 5.5))
    wn, e0, _ = emissivity(fg, k, [])
    ax.plot(wn, e0, color="tab:green", lw=1, ls="-.", label="first guess / a priori")
    lines = []
    skt0 = float(fg["atmospheric_components"]["skT"][k])
    lines.append(f"first guess   SKT {skt0:7.2f} K")
    for name, r in res.items():
        c = {"OSS": "tab:orange", "HELIOS-RT": "tab:blue"}[name]
        _, e, ne = emissivity(fg, k, r["ems_coeff"][k])
        ax.plot(wn, e, color=c, lw=1, label=f"{name} ({ne} eigenvectors)")
        lines.append(f"{name:13s} SKT {r['skt'][k]:7.2f} K  ({r['skt'][k] - skt0:+.2f} K vs first guess)")
    ok = np.isfinite(s["t"])
    if ok.any():
        i = np.where(ok)[0][0]          # levels are stored surface first
        lines.append(f"sonde lowest level T  {s['t'][i]:.2f} K at {p[i]:.0f} hPa (air, not skin)")
    for name, r in res.items():
        lines.append(f"{name} lowest level T {r['t'][k][0]:.2f} K at {r['p'][k][0]:.0f} hPa")
    lines.append(f"first-guess lowest level T {float(fg['atmospheric_components']['T'][k][0]):.2f} K "
                 f"at {float(fg['atmospheric_components']['p'][k][0]):.0f} hPa, "
                 f"surface pressure {float(fg['atmospheric_components']['sp'][k]):.0f} hPa")
    ax.text(0.30, 0.03, "\n".join(lines), transform=ax.transAxes, fontsize=9, family="monospace",
            va="bottom", bbox=dict(fc="white", ec="0.6", alpha=0.9))
    ax.set_xlim(wn.min(), wn.max()); ax.grid(alpha=0.3)
    ax.text(0.99, 0.98, f"emissivity model defined {wn.min():.0f}–{wn.max():.0f} cm$^{{-1}}$",
            transform=ax.transAxes, fontsize=8, ha="right", va="top")
    ax.set_xlabel("wavenumber [cm$^{-1}$]"); ax.set_ylabel("surface emissivity")
    lo = min(np.nanmin(e0), *[np.nanmin(l.get_ydata()) for l in ax.get_lines()])
    ax.set_ylim(max(0.5, lo - 0.02), 1.005)
    ax.legend(fontsize=8, loc="lower right")
    fig.suptitle(f"{label} — {sname}: surface at the collocated FOV {k} ({dist:.1f} km, "
                 f"{'land' if land else 'sea'})\nOverpass {t_ov:%d %b %Y %H:%M} UTC.  Sonde release(s): {times}",
                 fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "profiles", f"{folder}_{sid}_surface.png"), dpi=110)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("results"); ap.add_argument("sondes"); ap.add_argument("out")
    ap.add_argument("--maxdist", type=float, default=60.0)
    ap.add_argument("--sonde", choices=("interp", "nearest"), default="interp",
                    help="interp: time interpolation of the bracketing soundings; "
                         "nearest: closest sounding within 3 h (else interp)")
    ap.add_argument("--only", default=None, help="comma-separated IGRA station ids to process")
    a = ap.parse_args()
    os.makedirs(os.path.join(a.out, "profiles"), exist_ok=True)
    st = stations(a.sondes)
    zips = {os.path.basename(z)[:11]: z for z in glob.glob(os.path.join(a.sondes, "*-data.txt.zip"))}

    rows, pooled, notes = [], {}, []
    for folder, label, t_ov in SCENES:
        D = os.path.join(a.results, folder)
        if not os.path.exists(os.path.join(D, "fg.nc")):
            continue                                  # scene not in this results tree
        fg = nc.Dataset(os.path.join(D, "fg.nc"))
        atm = fg["atmospheric_components"]
        lat = nc.Dataset(os.path.join(D, "fov.nc"))["Latitude"][:].astype(float)
        lon = nc.Dataset(os.path.join(D, "fov.nc"))["Longitude"][:].astype(float)
        lw = np.asarray(fg["surface_components"]["LandOrWater"][:]).astype(int)
        res = {}
        for tag, name, _ in MODELS:
            f = os.path.join(D, f"{tag}_scene.nc")
            if os.path.exists(f):
                res[name] = load(f, ("retrieved", "p", "t", "q", "d2", "skt", "ems_coeff"),
                                 optional=("DA_Hret", "DA_Lambda"))
            else:
                notes.append(f"{label}: no {name} results yet")
        if not res:
            continue
        cov = nc.Dataset(os.path.join(D, "apriori.nc"))["atmospheric_components"]["Covariances"]
        ok_all = np.logical_and.reduce([r["retrieved"] > 0 for r in res.values()])
        for sid, z in sorted(zips.items()):
            if sid not in st or (a.only and sid not in a.only.split(",")):
                continue
            slat, slon, sname = st[sid]
            d = dist_km(slat, slon, lat, lon)
            cand = np.where(ok_all)[0]
            if cand.size == 0 or d[cand].min() > a.maxdist:
                if d.min() < 300:
                    notes.append(f"{label}: {sname} closest FOV {d.min():.0f} km > {a.maxdist:.0f} km, not used")
                continue
            k = cand[np.argmin(d[cand])]
            snd = soundings(z, t_ov - timedelta(hours=14), t_ov + timedelta(hours=14))
            p = np.ma.filled(atm["p"][k].astype(float), np.nan)
            s, sdesc, sinfo = sonde_at(snd, t_ov, p, a.sonde)
            if s is None:
                notes.append(f"{label}: {sname} no sounding within 13 h (bracketing) or 3 h")
                continue
            profs = {"first guess": {"t": np.ma.filled(atm["T"][k].astype(float), np.nan),
                                     "q": np.ma.filled(atm["q"][k].astype(float), np.nan)}}
            for name, r in res.items():
                profs[name] = {"t": r["t"][k], "q": r["q"][k]}
            row = dict(scene=label, station=sname, fov=k, dist=d[k], land=int(lw[k]), sonde=sdesc,
                       d2={n: res[n]["d2"][k] for n in res}, layer={}, ak={}, dof={})
            smoothed = {}
            for name, r in res.items():
                A = averaging_kernel(r, k, cov)
                if A is not None:
                    smoothed[name] = smooth_sonde(s, profs["first guess"], A)
                    nl = A.shape[0] // 2
                    row["dof"][name] = (np.trace(A[:nl, :nl]), np.trace(A[nl:, nl:]))
            fig = plt.figure(figsize=(14.5, 11))
            gs = fig.add_gridspec(2, 3, width_ratios=[1, 1, 0.75])
            axT = fig.add_subplot(gs[0, 0]); axdT = fig.add_subplot(gs[0, 1], sharey=axT)
            axR = fig.add_subplot(gs[1, 0]); axdR = fig.add_subplot(gs[1, 1], sharey=axR)
            rh_s = np.where(p >= RH_TOP, rh(s["t"], s["q"], p), np.nan)
            axT.plot(s["t"], p, color="k", lw=1.6, label="sonde (at overpass time)")
            axR.plot(rh_s, p, color="k", lw=1.6, label="sonde (at overpass time)")
            for n, pr in profs.items():
                dt, dq = departures(pr, s, p)
                row[n] = (rms(dt[p >= 100]), np.nanmean(dt[p >= 100]), rms(dq))
                row["layer"][n] = stats(*layer_departures(pr, s, p))
                if n in smoothed:
                    row["ak"][n] = stats(*departures(pr, smoothed[n], p), p=p) + \
                        stats(*layer_departures(pr, smoothed[n], p))
                if len(res) == len(MODELS):   # pooled plot: only collocations with every model
                    pooled.setdefault((label, n), []).append((on_grid(PGRID, p, dt), on_grid(PGRID, p, dq)))
                c = {"first guess": "tab:green", "OSS": "tab:orange", "HELIOS-RT": "tab:blue"}[n]
                ls = "-." if n == "first guess" else "-"
                rh_m = np.where(p >= RH_TOP, rh(pr["t"], pr["q"], p), np.nan)
                drh = rh_m - rh_s
                drh_st = np.where(p >= Q_TOP, drh, np.nan)
                axT.plot(np.where(p >= T_TOP, pr["t"], np.nan), p, color=c, lw=1, ls=ls, label=n)
                axR.plot(rh_m, p, color=c, lw=1, ls=ls, label=n)
                axdT.plot(dt, p, color=c, lw=1, ls=ls,
                          label=f"{n}: rms {row[n][0]:.2f} K, bias {row[n][1]:+.2f} K (sfc–100 hPa)")
                axdR.plot(drh, p, color=c, lw=1, ls=ls,
                          label=f"{n}: rms {rms(drh_st):.1f}, bias {np.nanmean(drh_st):+.1f} %RH; "
                                f"q rms {row[n][2]:.0f} % (sfc–{Q_TOP:.0f} hPa)")
            for x in (axT, axdT, axR, axdR):
                x.grid(alpha=0.3); x.set_yscale("log")
            for x in (axdT, axdR):
                x.axvline(0, color="k", lw=0.6); x.tick_params(labelleft=False)
            axT.set_ylim(p[0] * 1.02, T_TOP * 0.9); axR.set_ylim(p[0] * 1.02, RH_TOP * 0.95)
            axT.axhline(100, color="0.5", lw=0.6, ls=":"); axdT.axhline(100, color="0.5", lw=0.6, ls=":")
            axR.axhline(Q_TOP, color="0.5", lw=0.6, ls=":"); axdR.axhline(Q_TOP, color="0.5", lw=0.6, ls=":")
            for x, ticks in ((axT, (1000, 850, 700, 500, 300, 200, 100, 50, 30, 20, 10)),
                             (axR, (1000, 850, 700, 600, 500, 400, 300, 250, 200, 150, 100))):
                x.yaxis.set_major_locator(FixedLocator(ticks))
                x.yaxis.set_major_formatter(FormatStrFormatter("%g"))
                x.yaxis.set_minor_locator(NullLocator())
            axT.set_ylabel("pressure [hPa]"); axR.set_ylabel("pressure [hPa]")
            axT.set_xlabel("temperature [K]"); axdT.set_xlabel("T − sonde [K]")
            axR.set_xlabel("relative humidity (over water) [%]"); axdR.set_xlabel("RH − RH$_{sonde}$ [%RH]")
            axR.set_xlim(0, 105)
            lim = np.nanmax(np.abs(axdR.get_xlim())); axdR.set_xlim(-min(lim, 60), min(lim, 60))
            axT.legend(fontsize=8, loc="upper right"); axR.legend(fontsize=8, loc="upper right")
            axdT.legend(fontsize=7, loc="upper left"); axdR.legend(fontsize=7, loc="upper left")
            # map: FOVs coloured by surface type (draws the coast), retrieved FOVs, station, collocated FOV
            m = fig.add_subplot(gs[:, 2])
            box = (lon.min() - 0.7, lon.max() + 0.7, lat.min() - 0.7, lat.max() + 0.7)
            coastlines(m, box)
            m.scatter(lon[ok_all], lat[ok_all], s=7, color="tab:cyan", lw=0, alpha=0.6, zorder=2,
                      label="retrieved FOVs")
            m.scatter(lon[~ok_all], lat[~ok_all], s=9, marker="x", color="0.55", lw=0.6, zorder=2,
                      label="FOV not retrieved")
            first = True
            for sid2 in zips:
                if sid2 in st and sid2 != sid:
                    y2, x2, _ = st[sid2]
                    if box[0] <= x2 <= box[1] and box[2] <= y2 <= box[3]:
                        m.plot(x2, y2, "^", color="0.35", ms=5, mfc="none", mew=0.8, zorder=3,
                               label="other sonde stations" if first else None)
                        first = False
            m.plot([slon, lon[k]], [slat, lat[k]], "k-", lw=0.8, zorder=4)
            m.plot(lon[k], lat[k], "o", ms=9, mfc="none", mec="crimson", mew=1.6, zorder=5,
                   label=f"collocated FOV {k} ({d[k]:.1f} km)")
            m.plot(slon, slat, "*", ms=14, color="crimson", mec="k", mew=0.5, zorder=6, label=sname)
            m.set_xlim(box[0], box[1]); m.set_ylim(box[2], box[3])
            m.set_aspect(1.0 / np.cos(np.radians(np.mean(lat))))
            m.set_xlabel("longitude [°E]"); m.set_ylabel("latitude [°N]"); m.grid(alpha=0.3)
            m.legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.1), ncol=2, framealpha=0.9)
            # zoom around the station: FOV positions, coast, distance
            r = max(1.5 * d[k], 25.0) / 111.0
            rx = r / np.cos(np.radians(slat))
            zi = m.inset_axes([0.0, 0.0, 0.34, 0.34])
            coastlines(zi, (slon - rx, slon + rx, slat - r, slat + r))
            near = (np.abs(lat - slat) < 1.5 * r) & (np.abs(lon - slon) < 1.5 * rx)
            zi.scatter(lon[near], lat[near], s=30, color="tab:cyan", lw=0, alpha=0.6, zorder=2)
            zi.plot([slon, lon[k]], [slat, lat[k]], "k-", lw=0.8, zorder=4)
            zi.plot(lon[k], lat[k], "o", ms=10, mfc="none", mec="crimson", mew=1.6, zorder=5)
            zi.plot(slon, slat, "*", ms=13, color="crimson", mec="k", mew=0.5, zorder=6)
            zi.set_xlim(slon - rx, slon + rx); zi.set_ylim(slat - r, slat + r)
            zi.set_aspect(1.0 / np.cos(np.radians(slat)))
            zi.set_xticks([]); zi.set_yticks([]); zi.set_facecolor("white")
            zi.text(0.03, 0.97, f"{d[k]:.1f} km", transform=zi.transAxes, fontsize=8, va="top",
                    bbox=dict(fc="white", ec="none", alpha=0.8))
            times = "; ".join(f"{tr:%d %b %H:%M} UTC ({(tr - t_ov).total_seconds() / 3600:+.1f} h, weight {wt:.2f})"
                              for tr, wt in sinfo)
            fig.suptitle(f"{label} — {sname} ({slat:.2f}°N, {slon:.2f}°E)\n"
                         f"Overpass {t_ov:%d %b %Y %H:%M} UTC.  Sonde release(s): {times}\n"
                         f"Collocated FOV {k}: {d[k]:.1f} km from the station, "
                         f"{'land' if lw[k] else 'sea'}; departures = profile − "
                         + ("sonde interpolated to the overpass time" if len(sinfo) > 1 else "single sonde"),
                         fontsize=9)
            fig.tight_layout()
            fig.savefig(os.path.join(a.out, "profiles", f"{folder}_{sid}.png"), dpi=110)
            plt.close(fig)
            surface_figure(a.out, folder, sid, label, sname, k, d[k], lw[k], fg, res, s, p, t_ov, times)
            layers_figure(a.out, folder, sid, label, sname, k, d[k], lw[k], p, s, profs, smoothed, times)
            rows.append(row)

    # table
    names = ["first guess"] + [m[1] for m in MODELS]
    L = []
    L.append(f"Collocation: closest FOV retrieved by all available models, <= {a.maxdist:.0f} km. "
             "T rms/bias: surface-100 hPa [K]; H2O: rms of 100 ln(q/q_sonde), surface-300 hPa")
    hdr = f"{'scene':13s} {'station':28s} {'FOV':>5s} {'km':>5s} {'sfc':4s} {'sonde':22s}"
    for n in names:
        hdr += f" | {n[:11]:>11s} Trms  bias  Qrms"
    L.append(hdr)
    for r in rows:
        ln = (f"{r['scene']:13s} {r['station'][:28]:28s} {r['fov']:5d} {r['dist']:5.1f} "
              f"{'land' if r['land'] else 'sea':4s} {r['sonde']:22s}")
        for n in names:
            ln += (" | {:>11s} {:4.2f} {:+5.2f} {:5.0f}".format("", *r[n]) if n in r
                   else " | {:>11s}    -     -     -".format(""))
        L.append(ln)
    L.append("")
    L.append("Pooled over the sondes of each scene (mean of the per-sonde values):")
    for folder, label, _ in SCENES:
        rs = [r for r in rows if r["scene"] == label]
        if not rs:
            continue
        ln = f"{label:13s} n={len(rs):2d}"
        for n in names:
            v = np.array([r[n] for r in rs if n in r])
            ln += (f" | {n:11s} Trms {np.nanmean(v[:, 0]):4.2f} bias {np.nanmean(v[:, 1]):+5.2f} "
                   f"Qrms {np.nanmean(v[:, 2]):4.0f}" if v.size else f" | {n:11s} -")
        L.append(ln)
    L.append("")
    L.append("Layers vs the sonde: T layer means " + "-".join(f"{x:g}" for x in T_LAYERS) + " hPa (rms/bias over "
             "layers); H2O: rms over layers of 100 ln(W/W_sonde), W = int q dp in " + "-".join(f"{x:g}" for x in Q_LAYERS)
             + " hPa (first layer from the lowest FOV level)")
    L.append(hdr)
    for r in rows:
        ln = (f"{r['scene']:13s} {r['station'][:28]:28s} {r['fov']:5d} {r['dist']:5.1f} "
              f"{'land' if r['land'] else 'sea':4s} {r['sonde']:22s}")
        for n in names:
            ln += (" | {:>11s} {:4.2f} {:+5.2f} {:5.0f}".format("", *r["layer"][n]) if n in r["layer"]
                   else " | {:>11s}    -     -     -".format(""))
        L.append(ln)
    L.append("")
    L.append("Retrieval vs the sonde smoothed with its averaging kernel, x_a + A (x_sonde - x_a): levels (as the "
             "first table) and layers (as the second); DOF = trace of the T and ln q blocks of A")
    h2 = f"{'scene':13s} {'station':28s} {'FOV':>5s}"
    for n in names[1:]:
        h2 += f" | {n[:9]:>9s} lev Trms  bias  Qrms  lay Trms  bias  Qrms  DOF T/q"
    L.append(h2)
    for r in rows:
        ln = f"{r['scene']:13s} {r['station'][:28]:28s} {r['fov']:5d}"
        for n in names[1:]:
            if n in r["ak"]:
                v = r["ak"][n]; dT, dQ = r["dof"][n]
                ln += (f" | {'':9s}     {v[0]:4.2f} {v[1]:+5.2f} {v[2]:5.0f}      {v[3]:4.2f} {v[4]:+5.2f} {v[5]:5.0f}"
                       f"  {dT:3.1f}/{dQ:3.1f}")
            else:
                ln += f" | {'':9s}        -     -     -         -     -     -        -"
        L.append(ln)
    L.append("")
    L.append("Pooled (mean of the per-sonde values): layers vs sonde | levels vs AK-smoothed sonde | layers vs AK-smoothed")
    for folder, label, _ in SCENES:
        rs = [r for r in rows if r["scene"] == label]
        if not rs:
            continue
        ln = f"{label:13s} n={len(rs):2d}"
        for n in names:
            v = np.array([r["layer"][n] for r in rs if n in r["layer"]])
            w = np.array([r["ak"][n] for r in rs if n in r["ak"]])
            ln += f" | {n:11s} lay {np.nanmean(v[:, 0]):4.2f} {np.nanmean(v[:, 1]):+5.2f} {np.nanmean(v[:, 2]):4.0f}" if v.size else f" | {n:11s} -"
            if w.size:
                ln += (f"; AK lev {np.nanmean(w[:, 0]):4.2f} {np.nanmean(w[:, 1]):+5.2f} {np.nanmean(w[:, 2]):4.0f}"
                       f" lay {np.nanmean(w[:, 3]):4.2f} {np.nanmean(w[:, 4]):+5.2f} {np.nanmean(w[:, 5]):4.0f}")
        L.append(ln)
    L.append("")
    L += notes
    open(os.path.join(a.out, "validation_table.txt"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))

    # pooled departure profiles: all sondes of all scenes, per model, only collocations with every model
    fig, ax = plt.subplots(1, 2, figsize=(10, 6.5), sharey=True)
    for n in names:
        rs = [v for (lab, m), vals in pooled.items() if m == n for v in vals]
        if not rs:
            continue
        dt = np.array([v[0] for v in rs]); dq = np.array([v[1] for v in rs])
        c = {"first guess": "tab:green", "OSS": "tab:orange", "HELIOS-RT": "tab:blue"}[n]
        nt = np.sum(np.isfinite(dt), 0)
        for x, dd in ((ax[0], dt), (ax[1], dq)):
            m, sd = np.nanmean(dd, 0), np.nanstd(dd, 0)
            good = np.sum(np.isfinite(dd), 0) >= 3
            x.plot(np.where(good, m, np.nan), PGRID, color=c, lw=1.2, label=f"{n} mean (n≤{nt.max()})")
            x.plot(np.where(good, sd, np.nan), PGRID, color=c, lw=0.9, ls="--", label=f"{n} std")
    for x in ax:
        x.axvline(0, color="k", lw=0.6); x.grid(alpha=0.3)
    ax[0].set_yscale("log"); ax[0].set_ylim(1050, T_TOP)
    ax[0].set_ylabel("pressure [hPa]"); ax[0].set_xlabel("T − sonde [K]")
    ax[1].set_xlabel("100 ln(q / q$_{sonde}$)"); ax[1].set_ylim(1050, T_TOP)
    ax[0].legend(fontsize=7)
    fig.suptitle("Departures from radiosondes: scenes with both forward models, pooled (solid = mean, dashed = std)\n" + ", ".join(sorted({lab for lab, _ in pooled})), fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(a.out, "validation_profiles.png"), dpi=110)


if __name__ == "__main__":
    main()
