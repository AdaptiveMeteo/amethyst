"""
Fixed trace-gas profiles (CH4, N2O) shared by every forward model (2026-12-16).

The vertical shape is the OSS reference profile (molProf of the OSS coefficient file, the US-standard
shape with the stratospheric decrease); it is scaled so that the tropospheric value equals the configured
amount (processor_vars["fixed_trace_gases"], ppmv, e.g. the global annual mean of the scene's year).
Before this, OSS used its defaults (CH4 1.70, N2O 0.32 ppmv) and HELIOS-RT the US standard atmosphere.
"""
import numpy as np
from netCDF4 import Dataset

MOLID = {"N2O": 4, "CO": 5, "CH4": 6}
MASS = {"N2O": 44.013, "CO": 28.010, "CH4": 16.043}
M_DRY = 28.966

_SHAPE = {}
_DEFAULT = {}


def _load_shapes(od_file):
    with Dataset(od_file) as d:
        molid = list(np.asarray(d["molid"][:]).astype(int))
        pref = np.asarray(d["pref"][:], np.float64)
        prof = np.asarray(d["molProf"][:], np.float64)          # (nlev, nmol), mass mixing ratio
    for g, m in MOLID.items():
        x = prof[:, molid.index(m)]
        tropo = x[np.argmax(pref)]                               # value at the highest pressure (troposphere)
        o = np.argsort(np.log(pref))
        _SHAPE[g] = (np.log(pref)[o], (x / tropo)[o])
        _DEFAULT[g] = tropo / (1e-6 * MASS[g] / M_DRY)            # OSS default tropospheric amount [ppmv]


def profile_ppmv(gas, value_ppmv, pressure_hpa, od_file):
    """gas profile [ppmv] on pressure_hpa (any order): value_ppmv x the OSS reference shape (log-p interpolation,
    constant beyond the reference grid)."""
    if gas not in _SHAPE:
        _load_shapes(od_file)
    lp, s = _SHAPE[gas]
    return value_ppmv * np.interp(np.log(np.asarray(pressure_hpa, np.float64)), lp, s)


def ppmv_to_mmr(gas, ppmv):
    return np.asarray(ppmv) * 1e-6 * MASS[gas] / M_DRY


def default_ppmv(gas, od_file):
    """tropospheric amount [ppmv] of the OSS reference profile (OSS defaults: CH4 1.70, N2O 0.32)"""
    if gas not in _DEFAULT:
        _load_shapes(od_file)
    return _DEFAULT[gas]


# constant CFCs -------------------------------------------------------------------------------------------
_CFC = {"CCL4": (51, 153.82), "F11": (54, 137.37), "F12": (56, 120.91)}      # OSS molecule id, g/mol


def set_oss_cfc(hitran, cfc_ppmv):
    """Scale the CFC reference profiles (molProf, mass mixing ratio) of the loaded OSS tables so that the
    tropospheric amounts are cfc_ppmv = {CCL4|F11|F12: ppmv}. In memory only; call before ossFM is built."""
    ids = list(hitran.get("molid"))
    prof = hitran.get("molProf")                              # (level, molecule), surface = highest pressure
    k0 = int(np.argmax(hitran.get("pref")))
    for g, v in cfc_ppmv.items():
        mid, M = _CFC[g.upper()]
        j = ids.index(mid)
        old = float(prof[k0, j]) * 28.964 / M * 1e6           # ppmv
        prof[:, j] *= v / old
