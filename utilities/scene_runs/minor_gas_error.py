#!/usr/bin/env python
"""
Uncertainty of the gases held fixed in the retrieval, as an observation-error covariance on top of the noise.

usage: minor_gas_error.py sens  CONFIG SCENE_DIR GRID_SCENE.nc SENS.npy     (one per forward model, in its own environment)
       minor_gas_error.py build SCENE_DIR CHLIST NOISE.nc SENS.npy OUT.npz [GAS=OTHER_SENS.npy ...]

sens   forward runs at the first guess of every FOV (skin T and emissivity of the first guess, T, q, O3 of fg.nc on the
       level grid p of GRID_SCENE.nc, fixed gases from the environment as in the retrieval: AMETHYST_CO2, _CH4, _N2O,
       _CFC), then with each gas changed by one prior sd (SIGMA): y(gas + sd) - y, (nfov, nchan).
       HELIOS-RT: one process. OSS: one process per gas (the CFC amounts are fixed when its tables are loaded).
build  S_gas = sum_gas mean_i(d_i d_i'), the full spectral covariance of each gas averaged over the FOVs, written as G
       (S_gas = G G', 99.999 % of the trace) for processor_vars["trace_gas_error_file"]; Se = noise + G G'.
       GAS=FILE takes a gas from another model's SENS (NO2 for OSS: not among the molecules of its tables).
       Checks that Se is nowhere below the noise: smallest eigenvalue of Se / (noise sd noise sd') >= 1.
"""
import importlib
import multiprocessing as mp
import os
import sys
from pathlib import Path

import numpy as np

# prior sd of each fixed gas: CO2 ppmv (uniform), the others relative (whole profile)
SIGMA = {"CO2": 4.0, "CH4": 0.03, "N2O": 0.015, "NO2": 1.0, "CCL4": 0.05, "F11": 0.05, "F12": 0.05}
# HNO3 (a fixed climatology in OSS and in HELIOS-RT >= 2.0-b4): relative sd of the whole profile, from AMETHYST_HNO3_SIGMA
# (e.g. derived from CAMS EAC4 nitric acid); unset: HNO3 is not in Se (OSS sens then keeps the old diagnostic, HNO3 x2)
if os.environ.get("AMETHYST_HNO3_SIGMA"):
    SIGMA["HNO3"] = float(os.environ["AMETHYST_HNO3_SIGMA"])
CFC = ("CCL4", "F11", "F12")
REPO = Path(__file__).resolve().parents[2]


def setup(config):
    sys.path[:0] = [str(REPO / "processor"), str(REPO)]
    os.chdir(REPO / "processor")
    C = importlib.import_module(config)
    sys.modules["amethyst_config"] = C
    return C.processor_vars


def profiles(scene, grid):
    """first guess of every FOV on the retrieval levels (surface first)"""
    import netCDF4 as nc
    F, V, H = nc.Dataset(f"{scene}/fg.nc"), nc.Dataset(f"{scene}/fov.nc"), nc.Dataset(grid)
    A, S = F["atmospheric_components"], F["surface_components"]
    P = np.ma.filled(H["p"][:].astype(float), np.nan)
    out = []
    for k in range(P.shape[0]):
        p = P[k]
        if not np.all(np.isfinite(p)) or np.any(p <= 0) or p.max() > 1.2e3:
            continue
        fp = np.asarray(A["p"][k], float)
        lf = lambda x: np.interp(np.log(p), np.log(fp)[::-1], np.asarray(x, float)[::-1])      # noqa: E731,B023
        x = np.asarray(S["ModelFunctionsBias"][k], float)
        out.append(dict(fov=k, p=p, t=lf(A["T"][k]), q=np.exp(lf(np.log(np.clip(np.asarray(A["q"][k], float) * 1e-3, 1e-9, None)))),
                        o3=np.exp(lf(A["O3"][k])), skt=float(A["skT"][k]), sp=float(A["sp"][k]),
                        sfgrd=np.asarray(S["ModelWaveNumbers"][:], float), em=np.exp(x) / (1 + np.exp(x)),
                        ang=float(V["FOV_angle"][k]), sza=float(V["Solar_zenith_angle"][k]),
                        az=float(V["Solar_azimuth_angle"][k]), lat=float(V["Latitude"][k])))
    return out


def indata(c, pv, gas=None):
    from main import trace_gases as TG
    co2 = float(os.environ["AMETHYST_CO2"]) + (SIGMA["CO2"] if gas == "CO2" else 0.0)
    top = slice(None, None, -1)
    p = c["p"][top].copy()
    d = dict(sfgrd=c["sfgrd"], emrf=np.column_stack([c["em"], 1 - c["em"]]), tskin=np.array([c["skt"]]), psf=c["sp"],
             temp=c["t"][top].copy(), h2o=c["q"][top].copy(), co2=np.full(p.size, 1e-6 * (44.01 / 28.966) * co2),
             o3=c["o3"][top].copy(), pressure=p, pobs=p[0], obsang=c["ang"], sunang=90.0, solzenith=c["sza"],
             azangle=c["az"], obslevel=pv["oss_obslevel"], lat=c["lat"], extra_gases={})
    d["pobs"] = c["p"][-1]
    for g, v in pv["fixed_trace_gases"].items():
        x = TG.profile_ppmv(g, v * (1 + SIGMA[g] if gas == g else 1.0), p, pv["od_file"])
        d["extra_gases"][g] = (x, "ppmv")
        d[g.lower()] = TG.ppmv_to_mmr(g, x)
    d["co"] = TG.ppmv_to_mmr("CO", TG.profile_ppmv("CO", TG.default_ppmv("CO", pv["od_file"]), p, pv["od_file"]))
    return d


def oss_run(a):
    pv, cases, gas = a
    from processor.ossfm.v3.ossFM import ossFM
    from dobjects.Hitran import Hitran
    from dobjects.Solar import Solar
    from main import trace_gases as TG
    h = Hitran(pv["od_file"])
    if pv.get("cfc_ppmv"):
        TG.set_oss_cfc(h, {g: v * (1 + SIGMA[g] if gas == g else 1.0) for g, v in pv["cfc_ppmv"].items()})
    if gas == "HNO3":                                         # in Se: x (1 + sd); without AMETHYST_HNO3_SIGMA the old
        f = 1.0 + SIGMA["HNO3"] if "HNO3" in SIGMA else 2.0  # diagnostic (HNO3 doubled); 0 gives NaN in OSS
        h.get("molProf")[:, list(h.get("molid")).index(12)] *= f
    m = ossFM(Solar(pv["constant_solar_irradiance_file"]), h, imolid=np.array([1, 2, 3, 4, 5, 6]))
    Y = []
    for c in cases:
        o = {}
        m.compute(indata(c, pv, gas), o)
        Y.append(np.array(o["y"], float))
    return np.array(Y)


def helios_run(pv, cases, gases):
    import torch
    from heliosfm.heliosFM import heliosFM
    m = heliosFM(bundle_dir=pv["helios_bundle_dir"], config_yaml=pv["helios_config_yaml"], instrument=pv["helios_instrument"],
                 wrt=["temperature"], jac_workers=1, torch_threads=4, angle_type=pv["helios_angle_type"],
                 extra_input_gases=tuple(pv["fixed_trace_gases"]), cross_sections=pv.get("cfc_ppmv"),
                 hno3_mode=pv.get("helios_hno3_mode"), hno3_scale=float(pv.get("helios_hno3_scale", 1.0)))
    m._init_model()
    if "HNO3" in gases and getattr(m._M, "hno3", None) is None:
        raise SystemExit("HNO3 in SIGMA but HELIOS-RT runs without HNO3 (bundle >= 2.0-b4 and helios_hno3_mode climatology)")
    import lblrtm_atm as LA
    Y = {g: [] for g in gases}
    for i, c in enumerate(cases):
        for g in gases:
            pr, _ = m._profile(indata(c, pv, g))
            no2 = LA.defalt_p_vec(np.asarray(pr["p"], float), pr["model"], LA.MOLECULES.index("NO2") + 1)
            pr["gases"] = dict(pr["gases"], NO2=(no2 * (1 + SIGMA["NO2"] if g == "NO2" else 1.0), "ppmv"))
            if g in CFC:
                pr["xs"] = dict(pr["xs"], **{g: pr["xs"][g] * (1 + SIGMA[g])})
            if g == "HNO3":                                   # the climatology of the node tables x (1 + sd)
                q0 = m._M.hno3.clim_q
                m._M.hno3.clim_q = q0 * (1 + SIGMA["HNO3"])
            try:
                with torch.no_grad():
                    Y[g].append(m._M.forward(pr, angle=c["ang"])["instrument"][m.instrument].cpu().numpy().astype(float))
            finally:
                if g == "HNO3":
                    m._M.hno3.clim_q = q0
        if i % 20 == 0:
            print(f"FOV {i + 1}/{len(cases)}", flush=True)
    m.close()
    return {g: np.array(v) for g, v in Y.items()}


def sens(config, scene, grid, out):
    pv = setup(config)
    cases = profiles(scene, grid)
    print(f"{config}: {len(cases)} FOVs, CFC {pv.get('cfc_ppmv')}, {pv['fixed_trace_gases']}", flush=True)
    if pv.get("fm_engine") == "helios":
        Y = helios_run(pv, cases, [None] + list(SIGMA))
    else:
        gases = [None] + [g for g in SIGMA if g not in ("NO2", "HNO3")] + ["HNO3"]
        with mp.get_context("spawn").Pool(len(gases), initializer=setup, initargs=(config,)) as pool:
            Y = dict(zip(gases, pool.map(oss_run, [(pv, cases, g) for g in gases], chunksize=1)))
    r = dict(fov=np.array([c["fov"] for c in cases]), y=Y[None], d={g: Y[g] - Y[None] for g in Y if g})
    np.save(out, r, allow_pickle=True)
    print("written", out, flush=True)


def build(scene, chlist, noisefile, sfile, out, extra):
    import netCDF4 as nc
    chan = np.loadtxt(chlist, dtype=int) - 1
    r = np.load(sfile, allow_pickle=True).item()
    d = {g: v[:, chan] for g, v in r["d"].items() if g in SIGMA}
    fm = {}                                 # forward-model error terms (not gases): NAME=FILE with d[NAME] (n, nchan)
    for e in extra:
        g, f = e.split("=")
        x = np.load(f, allow_pickle=True).item()["d"][g][:, chan]
        (d if g in SIGMA else fm)[g] = x
    if set(d) != set(SIGMA):
        raise SystemExit(f"missing gases: {set(SIGMA) - set(d)}")
    S = np.asarray(nc.Dataset(noisefile)["obs_err"][:], float)[np.ix_(chan, chan)]
    sd = np.sqrt(np.diag(S))
    wn = np.asarray(nc.Dataset(f"{scene}/fov.nc")["Wavenumbers"][:], float)[chan]
    bands = [(650, 700), (700, 760), (760, 980), (980, 1095), (1200, 1380), (1380, 1500), (1500, 1750)]
    print("sd of each gas / noise sd, rms over channels (max)\n" + " " * 8 + "".join(f"{a}-{b}".rjust(14) for a, b in bands))
    show = lambda n, x: print(n.ljust(8) + "".join(                                               # noqa: E731
        (f"{np.sqrt(np.mean(x[m] ** 2)):.2f} ({x[m].max():.2f})" if m.any() else "-").rjust(14)
        for m in ((wn >= a) & (wn < b) for a, b in bands)))
    cols = []
    for g in SIGMA:
        x = d[g]
        x = x[np.all(np.isfinite(x), 1)]
        cols.append(x.T / np.sqrt(len(x)))
        show(g, np.sqrt((cols[-1] ** 2).sum(1)) / sd)
    for g, x in fm.items():                 # S_g = mean_i(e_i e_i') over the given cases
        x = x[np.all(np.isfinite(x), 1)]
        cols.append(x.T / np.sqrt(len(x)))
        show(g, np.sqrt((cols[-1] ** 2).sum(1)) / sd)
    if "HNO3" in r["d"] and "HNO3" not in SIGMA:
        show("(HNO3)", np.sqrt(np.mean(r["d"]["HNO3"][:, chan] ** 2, 0)) / sd)
    A = np.concatenate(cols, 1)
    U, s, _ = np.linalg.svd(A, full_matrices=False)
    k = int(np.searchsorted(np.cumsum(s ** 2) / (s ** 2).sum(), 0.99999) + 1)
    G = U[:, :k] * s[:k]
    Se = S + G @ G.T
    show("total", np.sqrt(np.diag(Se)) / sd)
    ev = np.linalg.eigvalsh(Se / np.outer(sd, sd)).min()
    print(f"Se / noise: diagonal min {np.min(np.sqrt(np.diag(Se)) / sd):.4f}, smallest eigenvalue {ev:.5f}; rank of G {k}")
    if ev < 0.9999:
        raise SystemExit("Se below the noise")
    np.savez(out, chan=chan, G=G, note=np.array("1 sd: " + ", ".join(f"{g} {v}" for g, v in SIGMA.items())
                                               + "".join(f"; + {g} (forward-model term, {len(x)} cases)" for g, x in fm.items())))
    print("written", out)


if __name__ == "__main__":
    if sys.argv[1] == "sens":
        sens(*[sys.argv[2]] + [str(Path(a).resolve()) for a in sys.argv[3:6]])
    else:
        build(*sys.argv[2:7], sys.argv[7:])
