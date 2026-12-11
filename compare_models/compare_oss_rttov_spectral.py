#!/home/paoloa/anaconda3/envs/rttov/bin/python3
"""
Compare OSS and RTTOV forward models on the same first-guess profile (obs=0).

Calls both FM compute() directly — no retrieval, no channel sub-selection.
Plots radiances and brightness temperatures for all channels, plus differences.

Run from: /home/paoloa/repository/amethyst/processor/
"""

import os, sys, ctypes
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker

# ── paths ────────────────────────────────────────────────────────────────────
AMETHYST_ROOT = '/home/paoloa/repository/amethyst'
PROCESSOR_DIR = AMETHYST_ROOT + '/processor'
RTTOV_PATH    = '/home/paoloa/projects/aurora/ForwardModels/RTTOV'
RTTOV_COEF    = (RTTOV_PATH +
                 '/rtcoef_rttov14/rttov13pred101L/rtcoef_metop_2_iasi_7gas.nc')
RTTOV_LIB     = '/home/paoloa/anaconda3/envs/rttov/lib'

WRKDIR = '/dev/shm/amethyst_test_iasi'
FG_FILE  = WRKDIR + '/fg.nc'
FOV_FILE = WRKDIR + '/fov.nc'
OUT_DIR  = WRKDIR + '/plots'

for p in [AMETHYST_ROOT, PROCESSOR_DIR]:
    if p not in sys.path:
        sys.path.insert(0, p)

os.makedirs(OUT_DIR, exist_ok=True)

# ── pre-load RTTOV netcdf libs (must happen before any netCDF4 import) ───────
for lib in ['libnetcdf.so.19', 'libnetcdff.so.7']:
    try:
        ctypes.CDLL(RTTOV_LIB + '/' + lib, mode=ctypes.RTLD_GLOBAL)
    except OSError:
        pass

# ── inject the OSS config so dobjects (FirstGuess, Emissivity …) import it ──
import importlib
oss_cfg = importlib.import_module('amethyst_config_iasi')
sys.modules['amethyst_config'] = oss_cfg

# ── project imports ──────────────────────────────────────────────────────────
os.chdir(PROCESSOR_DIR)   # Fortran OSS shared library looks for files relative to here

from dobjects.Solar       import Solar
from dobjects.Hitran      import Hitran
from dobjects.Emissivity  import Emissivity
from dobjects.FirstGuess  import FirstGuess
from dobjects.SounderFOV  import SounderFOV
from ossfm.v3.ossFM       import ossFM
from rttovfm.rttovFM      import rttovFM

# ── Planck functions ─────────────────────────────────────────────────────────
C1 = 1.1910427e-5     # mW m-2 sr-1 cm-1 / cm-4  (2hc²)
C2 = 1.4387752        # K cm                      (hc/k_B)

def rad2bt(wn, rad):
    """Radiance [mW/(m² sr cm⁻¹)] → brightness temperature [K]."""
    wn = np.asarray(wn, dtype=np.float64)
    rad = np.asarray(rad, dtype=np.float64)
    with np.errstate(divide='ignore', invalid='ignore'):
        bt = C2 * wn / np.log1p(C1 * wn**3 / rad)
    return np.where(rad > 0, bt, np.nan)


def levels_to_layers(indata):
    """Convert level-based indata to layer-center values for RTTOV.

    indata['pressure'] contains interface (level boundary) pressures as OSS
    expects them.  RTTOV's myProf.P must be full-level (layer-center) pressures,
    so we derive nlev-1 layer quantities by averaging adjacent level pairs.

      pressure : geometric (log-linear) mean — physically correct for pressure
      temp, co2: arithmetic mean
      h2o, o3  : geometric mean — these span orders of magnitude in log space

    All scalar keys (tskin, psf, obsang, …) are passed through unchanged.
    """
    p   = np.asarray(indata['pressure'], dtype=np.float64)
    T   = np.asarray(indata['temp'],     dtype=np.float64)
    h2o = np.asarray(indata['h2o'],      dtype=np.float64)
    co2 = np.asarray(indata['co2'],      dtype=np.float64)
    o3  = np.asarray(indata['o3'],       dtype=np.float64)

    p_lay   = np.exp(0.5 * (np.log(p[:-1])                          + np.log(p[1:])))
    T_lay   = 0.5  * (T[:-1]   + T[1:])
    co2_lay = 0.5  * (co2[:-1] + co2[1:])
    h2o_lay = np.exp(0.5 * (np.log(np.maximum(h2o[:-1], 1e-30))     + np.log(np.maximum(h2o[1:], 1e-30))))
    o3_lay  = np.exp(0.5 * (np.log(np.maximum(o3[:-1],  1e-30))     + np.log(np.maximum(o3[1:],  1e-30))))

    indata_lay = dict(indata)   # shallow copy — scalars (tskin, psf, …) unchanged
    indata_lay['pressure'] = p_lay
    indata_lay['temp']     = T_lay
    indata_lay['h2o']      = h2o_lay
    indata_lay['co2']      = co2_lay
    indata_lay['o3']       = o3_lay
    return indata_lay


def setup_pressure_yaxis(ax):
    """Log-scale pressure y-axis: surface (high p) at bottom, TOA (low p) at top.

    Must be called exactly once per shared-y group — calling it twice on axes
    that share a y-axis would toggle invert_yaxis() back to the wrong direction.
    """
    ax.set_yscale('log')
    ax.invert_yaxis()
    ax.yaxis.set_major_locator(mticker.LogLocator(base=10, numticks=8))
    ax.yaxis.set_major_formatter(mticker.LogFormatterSciNotation(base=10, labelOnlyBase=True))
    ax.yaxis.set_minor_locator(mticker.NullLocator())


# ── initialise forward models ─────────────────────────────────────────────────
print('Loading OSS …')
cfg = oss_cfg.processor_vars
solar   = Solar(cfg['constant_solar_irradiance_file'])
hitran  = Hitran(cfg['od_file'])
oss_fm  = ossFM(solar, hitran)

print('Loading RTTOV …')
rttov_fm = rttovFM(RTTOV_COEF, RTTOV_PATH,
                   surftype=2,       # sea ice (Arctic, matches rttov config)
                   lib_path=RTTOV_LIB)

print(f'  OSS  channels : {oss_fm.nchan}')
print(f'  RTTOV channels: {rttov_fm.nchan}')

# ── read obs=0 ────────────────────────────────────────────────────────────────
OBS = 0
print(f'\nReading first-guess profile obs={OBS} …')

conf_vars = {
    'fov_file'       : FOV_FILE,
    'instrument'     : 'iasi',
    'instr_chan_list' : cfg['instr_chan_list'],
}
fg  = FirstGuess(FG_FILE)
fov = SounderFOV(conf_vars)

[pressure, xhat, xa, sp] = fg.state_vector(OBS)
xdim = fg.xdim(OBS)
nlev = xdim[0]
Md = 28.966; Mw = 18.016; Mc = 44.01

# ── decode state vector (same logic as ForwardModel.compute_forward) ─────────
tds, tde = 0,    nlev
wvs, wve = nlev, 2*nlev
cos, coe = 2*nlev, 3*nlev
ozs, oze = 3*nlev, 4*nlev
sks, ske = 4*nlev, 4*nlev+1
ems      = 4*nlev+1

temp     = xhat[tds:tde]
vmr_h2o  = np.exp(xhat[wvs:wve])          # kg/kg
co2_ppmv = xhat[cos:coe]
oz_vmr   = np.exp(xhat[ozs:oze])          # kg/kg
tskin    = xhat[sks]

# ── emissivity (SEC = 0 → model bias only) ────────────────────────────────────
emiss = Emissivity(FG_FILE,
                   cfg['eigenforland'],
                   cfg['eigenforsea'])
SEC = np.zeros(fg.eigenvalues(OBS))
[sfgrd, emrf_1d] = emiss.get(OBS, SEC)
emrf = np.column_stack([emrf_1d, 1.0 - emrf_1d])

# ── geometry from fov ─────────────────────────────────────────────────────────
[lat, lon, _, fov_ang, sol_zen, sol_azi, wn_obs, rad_obs] = fov.fov(OBS)
print(f'  lat={lat:.2f}  lon={lon:.2f}  obsang={fov_ang:.2f}  solzen={sol_zen:.2f}')

# ── build indata dict (profiles are top-first via flipud) ────────────────────
indata = {
    'temp'     : np.flipud(temp),
    'h2o'      : np.flipud(vmr_h2o),
    'co2'      : np.flipud(1e-6 * (Mc / Md) * co2_ppmv),
    'o3'       : np.flipud(oz_vmr),
    'pressure' : np.flipud(pressure),
    'tskin'    : np.array([tskin]),
    'psf'      : pressure[0],          # surface pressure (bottom of profile)
    'sfgrd'    : sfgrd,
    'emrf'     : emrf,
    'obsang'   : fov_ang,
    'sunang'   : sol_zen,
    'solzenith': sol_zen,
    'azangle'  : sol_azi,
    'pobs'     : pressure[-1],
    'obslevel' : cfg['oss_obslevel'],
    'lat'      : lat,
}

print('\nProfile summary:')
print(f'  p   : {pressure[0]:.1f} … {pressure[-1]:.4f} hPa  ({nlev} levels)')
print(f'  T   : {temp.min():.1f} … {temp.max():.1f} K')
print(f'  q   : {vmr_h2o.min():.2e} … {vmr_h2o.max():.2e} kg/kg')
print(f'  o3  : {oz_vmr.min():.2e} … {oz_vmr.max():.2e} kg/kg')
print(f'  tskin={tskin:.2f} K  psf={indata["psf"]:.1f} hPa')

# ── note on level vs layer inputs ────────────────────────────────────────────
# levels_to_layers(indata) is defined above and would convert the 81 level
# pressures to 80 layer-center pressures for RTTOV.  For this comparison we
# keep BOTH models on the same 81-level grid so Jacobians are directly
# comparable without any chain-rule remapping.  The retrieval implication
# (whether RTTOV Jacobians need remapping) is investigated in the plots below.

# ── run OSS ──────────────────────────────────────────────────────────────────
print('\nRunning OSS …')
outdata_oss = {}
oss_fm.compute(indata, outdata_oss)
rad_oss = outdata_oss['y']              # [nchan_oss]
wn_oss  = oss_fm.cwvn                  # [nchan_oss]
bt_oss  = rad2bt(wn_oss, rad_oss)

print(f'  OSS  BT range: {np.nanmin(bt_oss):.1f} … {np.nanmax(bt_oss):.1f} K')

# ── run RTTOV (same level inputs as OSS for direct Jacobian comparison) ───────
print('Running RTTOV …')
outdata_rttov = {}
rttov_fm.compute(indata, outdata_rttov)
rad_rttov = outdata_rttov['y']         # [nchan_rttov]
wn_rttov  = rttov_fm.cwvn              # [nchan_rttov]
bt_rttov  = rad2bt(wn_rttov, rad_rttov)

print(f'  RTTOV BT range: {np.nanmin(bt_rttov):.1f} … {np.nanmax(bt_rttov):.1f} K')

# ── interpolate RTTOV onto OSS wavenumber grid for diff ──────────────────────
# (both cover IASI channels but may be in different order — sort by wavenumber)
sort_oss   = np.argsort(wn_oss)
sort_rttov = np.argsort(wn_rttov)

wn_oss_s  = wn_oss[sort_oss]
bt_oss_s  = bt_oss[sort_oss]
rad_oss_s = rad_oss[sort_oss]

wn_rttov_s  = wn_rttov[sort_rttov]
bt_rttov_s  = bt_rttov[sort_rttov]
rad_rttov_s = rad_rttov[sort_rttov]

# Match channels: interpolate RTTOV BT to OSS wavenumber grid
bt_rttov_on_oss  = np.interp(wn_oss_s, wn_rttov_s, bt_rttov_s)
rad_rttov_on_oss = np.interp(wn_oss_s, wn_rttov_s, rad_rttov_s)
dbt  = bt_rttov_on_oss - bt_oss_s
drad = rad_rttov_on_oss - rad_oss_s

print(f'\nBT diff (RTTOV-OSS): mean={np.nanmean(dbt):+.3f} K  std={np.nanstd(dbt):.3f} K'
      f'  max|Δ|={np.nanmax(np.abs(dbt)):.2f} K')

# ── PLOT 1: BT spectra ────────────────────────────────────────────────────────
fig, axes = plt.subplots(2, 1, figsize=(14, 8), sharex=True,
                         gridspec_kw={'height_ratios': [3, 1]})
fig.suptitle(f'OSS vs RTTOV — IASI forward model comparison (obs {OBS})', fontsize=13)

ax = axes[0]
ax.plot(wn_oss_s,  bt_oss_s,  lw=0.6, color='steelblue', label='OSS',  alpha=0.85)
ax.plot(wn_rttov_s, bt_rttov_s, lw=0.6, color='tomato',    label='RTTOV', alpha=0.85)
ax.set_ylabel('BT  [K]')
ax.legend(fontsize=9)
ax.grid(True, lw=0.3)
ax.set_title('Brightness Temperature spectra')

ax = axes[1]
ax.plot(wn_oss_s, dbt, lw=0.5, color='purple', alpha=0.8)
ax.axhline(0, color='k', lw=0.8)
ax.axhline(np.nanmean(dbt), color='red', lw=1, ls='--',
           label=f'mean={np.nanmean(dbt):+.3f} K')
ax.fill_between(wn_oss_s,
                np.nanmean(dbt) - np.nanstd(dbt),
                np.nanmean(dbt) + np.nanstd(dbt),
                alpha=0.2, color='red', label=f'±1σ={np.nanstd(dbt):.3f} K')
ax.set_ylabel('ΔBT  [K]  (RTTOV − OSS)')
ax.set_xlabel('Wavenumber  [cm⁻¹]')
ax.legend(fontsize=8)
ax.grid(True, lw=0.3)

plt.tight_layout()
out = OUT_DIR + '/spectral_BT_comparison.png'
plt.savefig(out, dpi=150)
print(f'\nSaved {out}')
plt.close()

# ── PLOT 2: zoom into the three IASI bands ─────────────────────────────────
BANDS = [
    ('Band 1 (LW)', 645,  1210),
    ('Band 2 (MW)', 1210, 2000),
    ('Band 3 (SW)', 2000, 2760),
]

fig, axes = plt.subplots(len(BANDS), 2, figsize=(16, 10))
fig.suptitle('OSS vs RTTOV — BT and ΔBT by IASI band', fontsize=13)

for row, (band_name, wn_lo, wn_hi) in enumerate(BANDS):
    mask = (wn_oss_s >= wn_lo) & (wn_oss_s <= wn_hi)
    wn_b   = wn_oss_s[mask]
    bt_o   = bt_oss_s[mask]
    bt_r   = bt_rttov_on_oss[mask]
    dbt_b  = dbt[mask]

    ax = axes[row, 0]
    ax.plot(wn_b, bt_o, lw=0.6, color='steelblue', label='OSS',  alpha=0.85)
    ax.plot(wn_b, bt_r, lw=0.6, color='tomato',    label='RTTOV', alpha=0.85)
    ax.set_title(band_name)
    ax.set_ylabel('BT [K]')
    ax.legend(fontsize=8)
    ax.grid(True, lw=0.3)
    if row == len(BANDS) - 1:
        ax.set_xlabel('Wavenumber [cm⁻¹]')

    ax = axes[row, 1]
    ax.plot(wn_b, dbt_b, lw=0.5, color='purple', alpha=0.8)
    ax.axhline(0, color='k', lw=0.8)
    mn, sd = np.nanmean(dbt_b), np.nanstd(dbt_b)
    ax.axhline(mn, color='red', lw=1, ls='--', label=f'mean={mn:+.3f} K')
    ax.fill_between(wn_b, mn-sd, mn+sd, alpha=0.2, color='red',
                    label=f'±1σ={sd:.3f} K')
    ax.set_title(f'{band_name} — ΔBT')
    ax.set_ylabel('RTTOV − OSS  [K]')
    ax.legend(fontsize=8)
    ax.grid(True, lw=0.3)
    if row == len(BANDS) - 1:
        ax.set_xlabel('Wavenumber [cm⁻¹]')

plt.tight_layout()
out = OUT_DIR + '/spectral_BT_bands.png'
plt.savefig(out, dpi=150)
print(f'Saved {out}')
plt.close()

# ── PLOT 3: radiance comparison ───────────────────────────────────────────────
fig, axes = plt.subplots(2, 1, figsize=(14, 7), sharex=True,
                         gridspec_kw={'height_ratios': [3, 1]})
fig.suptitle('OSS vs RTTOV — Radiances [mW m⁻² sr⁻¹ cm]', fontsize=13)

axes[0].plot(wn_oss_s,  rad_oss_s,  lw=0.6, color='steelblue', label='OSS',  alpha=0.85)
axes[0].plot(wn_rttov_s, rad_rttov_s, lw=0.6, color='tomato',    label='RTTOV', alpha=0.85)
axes[0].set_ylabel('Radiance  [mW m⁻² sr⁻¹ cm]')
axes[0].legend(fontsize=9)
axes[0].grid(True, lw=0.3)

axes[1].plot(wn_oss_s, drad, lw=0.5, color='purple', alpha=0.8)
axes[1].axhline(0, color='k', lw=0.8)
axes[1].set_ylabel('ΔRad  (RTTOV − OSS)')
axes[1].set_xlabel('Wavenumber  [cm⁻¹]')
axes[1].grid(True, lw=0.3)

plt.tight_layout()
out = OUT_DIR + '/spectral_radiance_comparison.png'
plt.savefig(out, dpi=150)
print(f'Saved {out}')
plt.close()

# ══════════════════════════════════════════════════════════════════════════════
# JACOBIAN COMPARISON
# Both models were run on the same 81 pressure levels, so xkt arrays are
# directly comparable.
#
# xkt layout (OSS convention, adopted by rttovFM):
#   rows  0     : nlev-1      →  dF/dT           [mW m⁻² sr⁻¹ cm / K]
#   row   nlev              →  dF/dTskin
#   row   nlev+1            →  dF/dpsf  (unused)
#   rows  nlev+2 : 2*nlev+1  →  dF/d(q)  (OSS: dF/d(kg/kg); RTTOV: ≈ same after unit conv.)
#   rows  2*nlev+2 : 3*nlev+1 → dF/d(CO2)
#   rows  3*nlev+2 : 4*nlev+1 → dF/d(O3)
# ══════════════════════════════════════════════════════════════════════════════

xkt_oss   = outdata_oss['xkt']    # (4*nlev+2, nchan)
xkt_rttov = outdata_rttov['xkt']  # (4*nlev+2, nchan)

p_lev = np.asarray(indata['pressure'])  # top-first, hPa

# Helper: find channel index nearest to a target wavenumber (on sorted OSS grid)
def find_chan(wn_sorted, target_wn):
    return int(np.argmin(np.abs(wn_sorted - target_wn)))

# Representative channels spanning the IASI spectrum
CHAN_TARGETS = {
    'CO₂ strat (667 cm⁻¹)' : 667,
    'CO₂ upper-trop (700 cm⁻¹)' : 700,
    'CO₂ lower-trop (748 cm⁻¹)' : 748,
    'Window (900 cm⁻¹)'     : 900,
    'H₂O (1400 cm⁻¹)'       : 1400,
}
chan_idx = {label: find_chan(wn_oss_s, wn)
            for label, wn in CHAN_TARGETS.items()}

# Map sorted-channel index back to original (unsorted) channel index so we can
# index into xkt (which is ordered as the FM output, not by wavenumber).
sort_oss_inv = np.argsort(sort_oss)   # inverse permutation

def xkt_col(xkt, sorted_idx):
    """Return one xkt column using the original (unsorted) channel index."""
    return xkt[:, sort_oss_inv[sorted_idx]]

colors = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd']


def plot_jacobian_var(xkt_oss_all, xkt_rttov_all, row_slice, p_lev,
                      chan_targets, chan_idx_map, sort_oss_inv,
                      var_label, xlabel, wn_oss_s, filename,
                      weight=None):
    """Two-row layout per channel: top=profiles, bottom=absolute difference.

    weight : array of shape (nlev,) or None
        Per-level multiplicative factor applied to both Jacobians before
        plotting.  Use q_kgkg to convert dF/d(q) → dF/d(ln q), matching
        the units used by ForwardModel.py in the retrieval.
    """
    ncols = len(chan_targets)
    fig, axes = plt.subplots(2, ncols, figsize=(4 * ncols, 8), sharey=True,
                             gridspec_kw={'height_ratios': [3, 1]})
    fig.suptitle(f'{var_label}  — OSS (solid colour) vs RTTOV (black dashed)\n'
                 f'bottom row: |RTTOV − OSS|', fontsize=11)

    for col, ((label, _), col_color) in enumerate(zip(chan_targets.items(), colors)):
        si = chan_idx_map[label]
        oi = sort_oss_inv[si]
        K_oss   = xkt_oss_all[row_slice, oi]
        K_rttov = xkt_rttov_all[row_slice, oi]
        if weight is not None:
            K_oss   = K_oss   * weight
            K_rttov = K_rttov * weight
        diff    = np.abs(K_rttov - K_oss)

        ax_top = axes[0, col]
        ax_top.plot(K_oss,   p_lev, '-',  color=col_color, lw=1.5, label='OSS')
        ax_top.plot(K_rttov, p_lev, '--', color='black',   lw=1.2, label='RTTOV')
        ax_top.axvline(0, color='grey', lw=0.5, ls=':')
        ax_top.set_title(f'{label}\n(wn={wn_oss_s[si]:.1f})', fontsize=8)
        ax_top.set_xlabel(xlabel, fontsize=8)
        ax_top.grid(True, lw=0.3)
        ax_top.legend(fontsize=7)

        ax_bot = axes[1, col]
        ax_bot.plot(diff, p_lev, '-', color='purple', lw=1.0)
        ax_bot.axvline(0, color='grey', lw=0.5, ls=':')
        ax_bot.set_xlabel(f'|ΔRTTOV−OSS|', fontsize=8)
        ax_bot.grid(True, lw=0.3)

    # setup_pressure_yaxis called once on axes[0,0]: sharey=True propagates
    # log scale and inversion to all subplots; calling it twice would toggle
    # invert_yaxis back to the wrong direction.
    setup_pressure_yaxis(axes[0, 0])
    for row in range(2):
        axes[row, 0].set_ylabel('Pressure [hPa]')

    plt.tight_layout()
    plt.savefig(filename, dpi=150)
    print(f'Saved {filename}')
    plt.close()


# ── PLOT 4: Temperature Jacobians ─────────────────────────────────────────────
plot_jacobian_var(
    xkt_oss, xkt_rttov,
    row_slice=slice(0, nlev),
    p_lev=p_lev,
    chan_targets=CHAN_TARGETS,
    chan_idx_map=chan_idx,
    sort_oss_inv=sort_oss_inv,
    var_label='Temperature Jacobians  dF/dT  [mW m⁻² sr⁻¹ cm⁻¹ K⁻¹]',
    xlabel='dF/dT',
    wn_oss_s=wn_oss_s,
    filename=OUT_DIR + '/jacobian_T.png',
)

# ── PLOT 5: Water vapour Jacobians ────────────────────────────────────────────
# xkt stores dF/d(q_kgkg).  ForwardModel.py multiplies by q to get dF/d(ln q),
# the quantity actually used in the retrieval.  Apply the same weight here so
# the two models are compared in a physically meaningful space.
#
# WV-sensitive channels: avoid CO₂-dominated regions (667–750 cm⁻¹) where
# WV sensitivity is near zero and the comparison is meaningless.
# Use channels where H₂O actually absorbs: window/continuum (900–1100 cm⁻¹)
# and the H₂O rotation band (1300–1600 cm⁻¹).
WV_CHAN_TARGETS = {
    'WV cont/window (900 cm⁻¹)' : 900,    # window — lower-troposphere WV continuum
    'WV rot wing (1100 cm⁻¹)'   : 1100,   # wing of H₂O rotation band / WV continuum
    'WV rot wing (1300 cm⁻¹)'   : 1300,   # stronger rotation band wing (upper trop)
    'WV rot band (1400 cm⁻¹)'   : 1400,   # rotation band peak (mid troposphere)
    'WV rot band (1600 cm⁻¹)'   : 1600,   # strong rotation band (lower troposphere)
}
wv_chan_idx = {label: find_chan(wn_oss_s, wn) for label, wn in WV_CHAN_TARGETS.items()}

q_toa_first = np.asarray(indata['h2o'])   # TOA-first, same order as xkt rows

# Diagnostic: print max |dF/d(ln q)| per channel to confirm non-zero sensitivity
print('\nWV Jacobian max |dF/d(ln q)| per channel:')
for label in WV_CHAN_TARGETS:
    si = wv_chan_idx[label]
    oi = sort_oss_inv[si]
    Kq_oss   = xkt_oss[nlev+2   : 2*nlev+2, oi] * q_toa_first
    Kq_rttov = xkt_rttov[nlev+2 : 2*nlev+2, oi] * q_toa_first
    print(f'  {label}: OSS max={np.max(np.abs(Kq_oss)):.3e}  RTTOV max={np.max(np.abs(Kq_rttov)):.3e}')

plot_jacobian_var(
    xkt_oss, xkt_rttov,
    row_slice=slice(nlev + 2, 2 * nlev + 2),
    p_lev=p_lev,
    chan_targets=WV_CHAN_TARGETS,
    chan_idx_map=wv_chan_idx,
    sort_oss_inv=sort_oss_inv,
    var_label='Water vapour Jacobians  dF/d(ln q)  [= xkt_WV × q]',
    xlabel='dF/d(ln q)',
    wn_oss_s=wn_oss_s,
    filename=OUT_DIR + '/jacobian_WV.png',
    weight=q_toa_first,
)

# ── PLOT 6: Ozone Jacobians ───────────────────────────────────────────────────
# Same log-space conversion for O3.
O3_TARGETS = {
    'CO₂/O₃ strat (667 cm⁻¹)' : 667,
    'O₃ band centre (1042 cm⁻¹)': 1042,
    'O₃ band wing (1140 cm⁻¹)' : 1140,
}
o3_chan_idx = {label: find_chan(wn_oss_s, wn) for label, wn in O3_TARGETS.items()}
o3_toa_first = np.asarray(indata['o3'])   # TOA-first, same order as xkt rows

# Print max magnitudes after log-space conversion
print('\nO3 Jacobian max |dF/d(ln O3)| per channel:')
for label in O3_TARGETS:
    si = o3_chan_idx[label]
    oi = sort_oss_inv[si]
    Ko = xkt_oss[3*nlev+2 : 4*nlev+2, oi]   * o3_toa_first
    Kr = xkt_rttov[3*nlev+2 : 4*nlev+2, oi] * o3_toa_first
    print(f'  {label}: OSS max={np.max(np.abs(Ko)):.3e}  RTTOV max={np.max(np.abs(Kr)):.3e}')

plot_jacobian_var(
    xkt_oss, xkt_rttov,
    row_slice=slice(3 * nlev + 2, 4 * nlev + 2),
    p_lev=p_lev,
    chan_targets=O3_TARGETS,
    chan_idx_map=o3_chan_idx,
    sort_oss_inv=sort_oss_inv,
    var_label='Ozone Jacobians  dF/d(ln O₃)  [= xkt_O3 × O₃]',
    xlabel='dF/d(ln O₃)',
    wn_oss_s=wn_oss_s,
    filename=OUT_DIR + '/jacobian_O3.png',
    weight=o3_toa_first,
)

# ── PLOT 7: Max absolute Jacobian difference spectrum ─────────────────────────
# With a single profile the only honest per-channel scalar is the maximum
# absolute difference across levels: max_k |K_RTTOV(k) - K_OSS(k)|.
# This requires no averaging assumption and is in the same units as the
# Jacobians.  The OSS peak magnitude max_k |K_OSS(k)| is shown as a grey
# shaded reference so the reader can gauge relative importance.

T_oss_all    = xkt_oss[0:nlev, :]
T_rttov_all  = xkt_rttov[0:nlev, :]
# Convert WV and O3 to log-space (multiply by q / O3) to match ForwardModel.py
WV_oss_all   = xkt_oss[nlev+2   : 2*nlev+2, :] * q_toa_first[:, None]
WV_rttov_all = xkt_rttov[nlev+2 : 2*nlev+2, :] * q_toa_first[:, None]
O3_oss_all   = xkt_oss[3*nlev+2   : 4*nlev+2, :] * o3_toa_first[:, None]
O3_rttov_all = xkt_rttov[3*nlev+2 : 4*nlev+2, :] * o3_toa_first[:, None]

def max_abs_diff(K_oss, K_rttov):
    return np.nanmax(np.abs(K_rttov - K_oss), axis=0)

def max_abs_ref(K_oss):
    return np.nanmax(np.abs(K_oss), axis=0)

fig, axes = plt.subplots(3, 1, figsize=(14, 10), sharex=True)
fig.suptitle('Jacobian difference  max_level |RTTOV − OSS|  per channel  (single profile)\n'
             'grey shading = max_level |OSS|  (reference magnitude)',
             fontsize=12)

for ax, K_o, K_r, var, unit in zip(
        axes,
        [T_oss_all,  WV_oss_all,  O3_oss_all],
        [T_rttov_all, WV_rttov_all, O3_rttov_all],
        ['T', 'WV', 'O3'],
        ['mW m⁻² sr⁻¹ cm⁻¹ K⁻¹', 'same units as dF/dq', 'same units as dF/dO₃']):
    diff = max_abs_diff(K_o, K_r)[sort_oss]
    ref  = max_abs_ref(K_o)[sort_oss]
    ax.fill_between(wn_oss_s, ref,  alpha=0.15, color='grey',   label='max|OSS| (reference)')
    ax.plot(wn_oss_s, diff, lw=0.6, color='indigo', alpha=0.9,  label='max|RTTOV−OSS|')
    ax.set_ylabel(f'max|ΔK|  ({var})\n[{unit}]', fontsize=8)
    ax.set_ylim(bottom=0)
    ax.legend(fontsize=8)
    ax.grid(True, lw=0.3)

axes[-1].set_xlabel('Wavenumber [cm⁻¹]')
plt.tight_layout()
out = OUT_DIR + '/jacobian_maxdiff_spectrum.png'
plt.savefig(out, dpi=150)
print(f'Saved {out}')
plt.close()

print('\nDone.')
