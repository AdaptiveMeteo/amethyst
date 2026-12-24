"""
HNO3 for HELIOS-RT (bundle 2.0-b3 has no HNO3: no network, no cross-section): a fixed HNO3 optical depth per FOV.

HELIOS-RT stays as delivered. This module computes, for one HELIOS-RT profile and view angle, the HNO3 cross-section
optical depth of every layer at the nodes of every band, (L, K) per band, which heliosFM adds to the band's non-line
optical depth (the same place as the CFC cross-sections, see heliosFM cfc_fixed).

  amount      HNO3 volume mixing ratio from a fixed climatology (default: the HNO3 profile of the OSS v3 CrIS
              coefficients, ancillary/forward_model/helios_rt/hno3_oss_v3_climatology.txt), interpolated in ln p to the
              profile levels. Layer amounts [molec cm-2] come from HELIOS-RT's own LBLATM layering (HeliosRT.layers,
              view angle included): the climatology is put in place of NO (molecule 8) on a copy of the profile and the
              NO column of WK is the HNO3 layer amount (LBLATM integrates every molecule the same way). The layering of
              the copy is identical to the real one (same p, T, H2O); NO itself is untouched in the real profile.
  spectroscopy LBLRTM's HNO3 cross-sections (FSCDXS regions 332-984, 1073-1413, 1625-1795 cm-1, 6 temperatures each),
              read from an LBLRTM cross-section directory (FSCDXS + xs/), default the radiance bundle used for the
              HELIOS-RT training spectra (lblrtm_bundle_rad_dvfix/cross-sections).
  per layer   LBLRTM v12.17 XSECTM's steps as in the bundle's lblrtm_xsec.layer_od (the "quick" path): XSNTMP table
              choice, XSBINF widths, XSCNVN Lorentz convolution (SLRENZ kernel, SHRKSC), XSECIN padding, XINT
              interpolation; HNO3 mass 63.01 in the Doppler width. The convolution is vectorised here (same formula as
              lblrtm_xsec._convolve, which loops in Python over the 130401 points of an HNO3 table). The bundle module
              is only read (constants, xint, _read_table, _XF).
Validation 2026-12-24 (scratch/amethyst_helios/continuum/hno3_val; 10 Italy sea first guesses, nadir, CRIS_UNAPOD, LBLRTM
v12.17 with the same profiles + LBLRTM HNO3 cross-sections): at the nodes the HNO3 effect equals LBLRTM's (1.8 % rms LW,
<0.1 % MW); in the channels the band means agree but the node -> channel maps, trained without HNO3, do not resolve the
Q branches: error rms 0.4 x noise, max 6.5 x noise (878.75 cm-1), > 1 x noise in 18 of the 862 retrieval channels
(762-764, 878-881, 893-901, 1385-1390 cm-1). Through the HELIOS-RT gain (sfc-850 hPa ln q) the missing HNO3 is -32 (x100),
the remaining map error -0.2. TEST option, off by default.
"""
from pathlib import Path

import numpy as np

M_HNO3 = 63.01
CLIM_DEFAULT = Path(__file__).resolve().parents[2] / "ancillary/forward_model/helios_rt/hno3_oss_v3_climatology.txt"
XSDIR_DEFAULT = Path("/mnt/miwa/ann/lblrtm_bundle_rad_dvfix/cross-sections")


def _X():
    import lblrtm_xsec as X                     # bundle module (heliosFM put its code directory on sys.path)
    return X


def climatology(fn=CLIM_DEFAULT):
    a = np.loadtxt(fn, comments="#")
    return a[:, 0], a[:, 1]                     # hPa, ppmv


def hno3_on_levels(p, clim):
    """ppmv on pressures p [hPa] (any order): linear in ln p, constant outside the climatology."""
    pc, vc = clim
    o = np.argsort(pc)
    return np.interp(np.log(np.asarray(p, float)), np.log(pc[o]), vc[o])


def regions(v1_band, v2_band, xsdir=XSDIR_DEFAULT, margin=2.0):
    """HNO3 FSCDXS regions overlapping [v1_band, v2_band], tables sorted by temperature and cut to the band +- margin
    (cm-1; the Lorentz wings are at most 16 x 0.1 cm-1). Same dict layout as lblrtm_xsec.regions."""
    X = _X()
    xsdir = Path(xsdir)
    out = []
    for l in (xsdir / "FSCDXS").read_text().split("\n")[2:]:
        if not l.strip() or l[0] in "*%" or l[:10].strip().upper() != "HNO3":
            continue
        v1x, v2x, ntemp = float(l[10:20]), float(l[20:30]), int(l[40:45])
        if not (v2x > v1_band and v1x < v2_band):
            continue
        files = [l[60 + 10 * k:70 + 10 * k].strip() for k in range(ntemp)]
        tabs = sorted((X._read_table(xsdir / f) for f in files), key=lambda d: d["t"])
        lo, hi = v1_band - margin, v2_band + margin
        cut = []
        for t in tabs:                          # keep whole table steps: the grid is v1 + k dv as in the file
            k1 = max(0, int(np.floor((lo - t["v1"]) / t["dv"])))
            k2 = min(t["n"] - 1, int(np.ceil((hi - t["v1"]) / t["dv"])))
            s = t["s"][k1:k2 + 1]
            cut.append(dict(t, v1=t["v1"] + k1 * t["dv"], v2=t["v1"] + k2 * t["dv"], n=s.size, s=s))
        v1c, v2c = cut[0]["v1"], cut[0]["v2"]
        out.append(dict(species="HNO3", v1=v1c, v2=v2c, tables=cut,
                        doppler=3.58115E-07 * (0.5 * (v1x + v2x)) * np.sqrt(296.0 / M_HNO3)))
    return out


def _convolve(S, v1i, dvi, v2, hwhm, dvo):
    """lblrtm_xsec._convolve (XSCNVN + SHRKSC + SLRENZ kernel), vectorised over the input points."""
    X = _X()
    sample = hwhm / dvo
    nbound = int((2. * X.HWF) * sample + 0.01)
    bound = nbound * dvo / 2.
    vft = v1i - 2. * bound
    dvsc = hwhm / 12.
    irat = int(dvsc / dvi + 0.5)
    for k in range(1, 24):
        if X.JRATIO[k] > irat:
            irat = X.JRATIO[k - 1]
            break
    irat = min(irat, X.JRATIO[23])
    if irat > 1:
        m = (S.size // irat) * irat
        S = S[:m].reshape(-1, irat).mean(1)
        v1i = v1i + (irat - 1) * dvi / 2.
        dvi = irat * dvi
    nout = int((v2 - vft) / dvo + 1.5) + 2 * nbound + 4
    R = np.zeros(nout + 2)
    ratio, zint = dvi / dvo, (v1i - vft) / dvo
    zslope, zbound, xnorm = dvo / (X.DXF * hwhm), (X.HWF / dvo) * hwhm, dvi / hwhm
    i = np.nonzero(S != 0.)[0]
    zpeak = i * ratio + zint
    jmin = np.maximum((zpeak - zbound + 1.5).astype(np.int64), 1)
    jmax = (zpeak + zbound + 1.5).astype(np.int64)
    ntap = int((jmax - jmin).max()) + 1
    for c in range(0, i.size, 20000):           # chunks: (points x taps) stays small
        sl = slice(c, c + 20000)
        jf = jmin[sl, None] + np.arange(ntap)[None, :]
        ok = jf <= jmax[sl, None]
        zf = (jf - 1 - zpeak[sl, None]) * zslope
        it = (np.abs(zf) + 1.5).astype(np.int64)
        w = np.where(ok & (it <= X.NFMAX), X._XF[np.minimum(it, X.NFMAX)], 0.) * (xnorm * S[i[sl]])[:, None]
        np.add.at(R, jf[ok], w[ok])
    nlo = nbound + 1
    nhi = int((v2 - vft) / dvo + 1.5)
    return R[nlo:nhi + 1], v1i if irat <= 1 else vft + nbound * dvo


def _region_on_grid(reg, P, T, amount):
    """lblrtm_xsec._region_on_grid with the vectorised convolution."""
    tabs = reg["tables"]
    if len(tabs) <= 1:
        nmode, n1, n2 = 1, 0, 0
    else:
        nmode, n1, n2 = 2, None, None
        for i in range(1, len(tabs)):
            if T < tabs[i]["t"]:
                n1, n2 = i - 1, i
                break
        if n1 is None:
            n2 = len(tabs) - 1
            n1 = n2 - 1
    t1, t2 = tabs[n1], tabs[n2]
    fac2 = (T - t1["t"]) / (t2["t"] - t1["t"]) if nmode == 2 else 0.0
    fac1 = 1.0 - fac2
    pd = t1["p"] * fac1 + t2["p"] * fac2
    hwhmf = 0.10 * (P / 1013.) * (273.15 / T)
    hwhmd = max(reg["doppler"] * np.sqrt(T / 296.0), 0.10 * (pd / 1013.) * (273.15 / T))
    hwhmsc = hwhmf - hwhmd
    if hwhmsc / hwhmd < 0.1 or hwhmsc / 2.0 < t1["dv"]:
        return t1["s"] * amount, t1["v1"], t1["dv"]
    mix = fac1 * t1["s"] + (fac2 * t2["s"] if nmode == 2 else 0.)
    conv, v1c = _convolve(mix, t1["v1"], t1["dv"], t1["v2"], hwhmsc, hwhmf / 2.0)
    nmax = int((t1["v2"] - v1c) / (hwhmf / 2.0) + 1.)
    return conv[:nmax] * amount, v1c, hwhmf / 2.0


def layer_od(v, P, T, amount, regs):
    """HNO3 OD of one layer at wavenumbers v (lblrtm_xsec.layer_od for one species); amount [molec cm-2]."""
    X = _X()
    if not regs or amount <= 0.0:
        return np.zeros_like(v)
    dvx = min(r["tables"][0]["dv"] for r in regs)
    v1x = min(r["v1"] for r in regs) - 2.0 * dvx
    n = int((max(r["v2"] for r in regs) - v1x) / dvx) + 8
    grid = v1x + dvx * np.arange(n)
    rx = np.zeros(n)
    for r in regs:
        a, v1a, dva = _region_on_grid(r, P, T, amount)
        pad = np.concatenate([np.full(4, a[0]), a, np.full(4, a[-1])])
        v1p = v1a - 4 * dva
        v2p = v1p + dva * (pad.size - 2)
        m = (grid >= v1p + dva - 1e-9) & (grid <= v2p - dva + 1e-9)
        rx[m] += X.xint(v1p, dva, pad, grid[m])
    val = np.zeros_like(v)
    m = (v > grid[1]) & (v < grid[-3])
    val[m] = X.xint(v1x, dvx, rx, v[m])
    return val


class HNO3:
    """fixed HNO3 OD of HELIOS-RT profiles. M: helios_rt.HeliosRT; regions are read once per band."""

    def __init__(self, M, clim_file=CLIM_DEFAULT, xsdir=XSDIR_DEFAULT, scale=1.0):
        import lblrtm_atm as LA
        import lblrtm_wrapper as W
        self.M, self.clim, self.scale = M, climatology(clim_file), float(scale)
        self.ino = LA.MOLECULES.index("NO")
        self.regs = {b: regions(*W.BANDS[b], xsdir=xsdir) for b in M.FW.bands}
        self.clim_file, self.xsdir = str(clim_file), str(xsdir)

    def profile_ppmv(self, prof):
        return self.scale * hno3_on_levels(prof["p"], self.clim)

    def amounts(self, prof, band, angle):
        """HNO3 layer amounts [molec cm-2] on the layers HeliosRT.forward builds for (prof, band, angle)."""
        g = dict(prof["gases"])                 # gases of the YAML 'model' source are not in the dict (LBLATM fills them)
        g["NO"] = (self.profile_ppmv(prof), "ppmv")
        atm = self.M.layers(dict(prof, gases=g)) if angle == 0.0 else self.M.layers(dict(prof, gases=g), band, angle)
        return atm, atm["wk"][:, self.ino].detach().cpu().numpy().astype(float)

    def od(self, prof, angle=0.0):
        """{band: (L, K) numpy} HNO3 OD at the band's nodes on the layers of (prof, angle)."""
        out = {}
        for b, B in self.M.FW.bands.items():
            atm, w = self.amounts(prof, b, angle)
            P = atm["pave"].detach().cpu().numpy().astype(float)
            T = atm["tave"].detach().cpu().numpy().astype(float)
            wn = np.asarray(B.ns.wn, float)
            out[b] = np.array([layer_od(wn, P[k], T[k], w[k], self.regs[b]) for k in range(P.size)])
        return out
