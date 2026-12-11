#!/usr/bin/env python3
"""Compare OSS vs RTTOV IASI retrieval outputs: mean and std of differences."""

import numpy as np
import xarray as xr
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import os

OSS_FILE   = '/dev/shm/amethyst_test_iasi/amethyst_output_iasi.nc'
RTTOV_FILE = '/dev/shm/amethyst_test_iasi/amethyst_output_iasi_rttov.nc'
OUT_DIR    = '/dev/shm/amethyst_test_iasi/plots'

os.makedirs(OUT_DIR, exist_ok=True)

ds_oss  = xr.open_dataset(OSS_FILE,   engine='h5netcdf')
ds_rttov = xr.open_dataset(RTTOV_FILE, engine='h5netcdf')

# Variables with profile dimension (obsnum, levels) — plot vs level index
PROFILE_VARS = ['p', 't', 'q', 'o3']

# Variables with (obsnum,) — scalar per obs
SCALAR_VARS  = ['skt', 'd2', 'DA_R']

# Variables with (obsnum, coefficients)
COEFF_VARS   = ['ems_coeff']

# Variables with (obsnum, mnel) — eigenvalue/channel space
MNEL_VARS    = ['DA_Yret', 'DA_Lambda']

# DA_Hret (obsnum, mnel, twice_levels) — 2D difference map
MATRIX_VARS  = ['DA_Hret']

# ── helper ──────────────────────────────────────────────────────────────────

def diff_stats(oss, rttov):
    """Return (mean_diff, std_diff) along obs axis (axis 0)."""
    d = rttov.values - oss.values
    return np.nanmean(d, axis=0), np.nanstd(d, axis=0)


# ── 1. Profile variables: mean & std diff vs level ──────────────────────────

fig, axes = plt.subplots(1, len(PROFILE_VARS), figsize=(14, 7), sharey=True)
fig.suptitle('RTTOV − OSS: profile variables (mean ± std over obs)', fontsize=13)

for ax, vname in zip(axes, PROFILE_VARS):
    mn, sd = diff_stats(ds_oss[vname], ds_rttov[vname])
    levels = np.arange(len(mn))
    ax.plot(mn, levels, 'b-', lw=1.5, label='mean diff')
    ax.fill_betweenx(levels, mn - sd, mn + sd, alpha=0.3, color='blue', label='±1 std')
    ax.axvline(0, color='k', lw=0.8, ls='--')
    ax.set_title(vname)
    ax.set_xlabel('RTTOV − OSS')
    ax.grid(True, lw=0.4)

axes[0].set_ylabel('Level index (0=TOA)')
axes[0].invert_yaxis()
axes[-1].legend(fontsize=8)
plt.tight_layout()
out = os.path.join(OUT_DIR, 'profile_vars_diff.png')
plt.savefig(out, dpi=150)
print(f'Saved {out}')
plt.close()


# ── 2. Scalar variables: bar chart of mean ± std ────────────────────────────

fig, axes = plt.subplots(1, len(SCALAR_VARS), figsize=(10, 4))
fig.suptitle('RTTOV − OSS: scalar variables (mean ± std over obs)', fontsize=13)

for ax, vname in zip(axes, SCALAR_VARS):
    mn, sd = diff_stats(ds_oss[vname], ds_rttov[vname])
    ax.bar(['diff'], [mn], yerr=[sd], capsize=8, color='steelblue', alpha=0.8)
    ax.axhline(0, color='k', lw=0.8, ls='--')
    ax.set_title(vname)
    ax.set_ylabel('RTTOV − OSS')
    ax.grid(True, axis='y', lw=0.4)

plt.tight_layout()
out = os.path.join(OUT_DIR, 'scalar_vars_diff.png')
plt.savefig(out, dpi=150)
print(f'Saved {out}')
plt.close()


# ── 3. ems_coeff: mean & std diff per coefficient ───────────────────────────

fig, axes = plt.subplots(1, 2, figsize=(9, 4))
fig.suptitle('RTTOV − OSS: ems_coeff (mean ± std over obs)', fontsize=13)

mn, sd = diff_stats(ds_oss['ems_coeff'], ds_rttov['ems_coeff'])
idx = np.arange(len(mn))

axes[0].bar(idx, mn, yerr=sd, capsize=5, color='steelblue', alpha=0.8)
axes[0].axhline(0, color='k', lw=0.8, ls='--')
axes[0].set_title('mean diff per coefficient')
axes[0].set_xlabel('Coefficient index')
axes[0].set_ylabel('RTTOV − OSS')
axes[0].grid(True, axis='y', lw=0.4)

axes[1].bar(idx, sd, color='orange', alpha=0.8)
axes[1].set_title('std diff per coefficient')
axes[1].set_xlabel('Coefficient index')
axes[1].set_ylabel('std(RTTOV − OSS)')
axes[1].grid(True, axis='y', lw=0.4)

plt.tight_layout()
out = os.path.join(OUT_DIR, 'ems_coeff_diff.png')
plt.savefig(out, dpi=150)
print(f'Saved {out}')
plt.close()


# ── 4. DA_Yret and DA_Lambda: mean & std diff per mode ──────────────────────

for vname in MNEL_VARS:
    mn, sd = diff_stats(ds_oss[vname], ds_rttov[vname])
    idx = np.arange(len(mn))

    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    fig.suptitle(f'RTTOV − OSS: {vname}', fontsize=13)

    axes[0].bar(idx, mn, yerr=sd, capsize=4, color='steelblue', alpha=0.8)
    axes[0].axhline(0, color='k', lw=0.8, ls='--')
    axes[0].set_title('mean diff per mode')
    axes[0].set_xlabel('Mode index')
    axes[0].set_ylabel('RTTOV − OSS')
    axes[0].grid(True, axis='y', lw=0.4)

    axes[1].bar(idx, sd, color='orange', alpha=0.8)
    axes[1].set_title('std diff per mode')
    axes[1].set_xlabel('Mode index')
    axes[1].set_ylabel('std(RTTOV − OSS)')
    axes[1].grid(True, axis='y', lw=0.4)

    plt.tight_layout()
    out = os.path.join(OUT_DIR, f'{vname}_diff.png')
    plt.savefig(out, dpi=150)
    print(f'Saved {out}')
    plt.close()


# ── 5. DA_Hret: 2D maps of mean and std diff (mnel × twice_levels) ───────────

mn, sd = diff_stats(ds_oss['DA_Hret'], ds_rttov['DA_Hret'])
# mn shape: (mnel, twice_levels)

fig, axes = plt.subplots(1, 2, figsize=(14, 5))
fig.suptitle('RTTOV − OSS: DA_Hret (mean and std over obs)', fontsize=13)

for ax, data, title in zip(axes, [mn, sd], ['mean diff', 'std diff']):
    im = ax.imshow(data, aspect='auto', origin='upper',
                   cmap='RdBu_r' if title == 'mean diff' else 'viridis')
    plt.colorbar(im, ax=ax, shrink=0.8)
    ax.set_title(title)
    ax.set_xlabel('twice_levels index')
    ax.set_ylabel('mnel (mode) index')

plt.tight_layout()
out = os.path.join(OUT_DIR, 'DA_Hret_diff.png')
plt.savefig(out, dpi=150)
print(f'Saved {out}')
plt.close()


# ── 6. Summary table printed to stdout ───────────────────────────────────────

print('\n=== Summary of differences (RTTOV − OSS) ===')
all_vars = PROFILE_VARS + SCALAR_VARS + COEFF_VARS + MNEL_VARS + MATRIX_VARS
for vname in all_vars:
    d = ds_rttov[vname].values - ds_oss[vname].values
    print(f'  {vname:12s}  mean={np.nanmean(d):+.4e}  std={np.nanstd(d):.4e}'
          f'  max_abs={np.nanmax(np.abs(d)):.4e}')

ds_oss.close()
ds_rttov.close()
print('\nDone. Plots saved to', OUT_DIR)
