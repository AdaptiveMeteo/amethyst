"""
ERA5 first-guess source (Copernicus CDS netCDF, new CDS-API layout).

A source is a directory holding
    era5_pl_*.nc   pressure levels: t (K), q (kg/kg, specific humidity),
                   o3, z; dims (valid_time, pressure_level, latitude, longitude)
    era5_sfc_*.nc  single levels: skt (K), sp (Pa), ... same time/lat/lon grid
Each file may hold several times; all files are merged by valid_time.
(utilities/scene_runs/get_era5.py style requests, 0.25 deg, 37 levels.)

Era5File exposes the interface of GfsGridFile / WrfFile (times, lons, lats,
get_closest_timestep, get_profile) so that SourceFile can use it.

Levels kept for each profile, from the surface upward: every ERA5 pressure
level with  P_TOP < p < surface pressure (ERA5 levels below the surface are
extrapolated and dropped).  The first guess builder fills the levels above
the source with climatology, as for the GFS source.  ERA5 specific humidity
q is converted to the mixing ratio q / (1 - q) that WrfProfile carries.
Ozone is not passed on (climatology, as for GFS).
"""

import glob
import logging
from os import path

import numpy as np
from netCDF4 import Dataset

from preprocessor.fg_generator.fg_generator_utilities.wrf_file import WrfProfile

log = logging.getLogger(__name__)

PL_PATTERN = 'era5_pl_*.nc'
SFC_PATTERN = 'era5_sfc_*.nc'
P_TOP = 10.39      # hPa, as gfs_file.P_TOP


def is_era5_source(source):
    """True if *source* is a directory with ERA5 pressure-level files."""
    return path.isdir(source) and len(glob.glob(path.join(source, PL_PATTERN))) > 0


def _read(files, names):
    """Read *names* from *files*, merged and sorted by valid_time."""
    out = {n: [] for n in names}
    times, grid = [], None
    for f in files:
        with Dataset(f) as d:
            d.set_auto_mask(False)
            t = np.array(d['valid_time'][:], dtype='int64').astype('datetime64[s]').astype('datetime64[ms]')
            g = (np.array(d['latitude'][:]), np.array(d['longitude'][:]))
            if grid is None:
                grid = g
            elif not (np.array_equal(grid[0], g[0]) and np.array_equal(grid[1], g[1])):
                raise ValueError('ERA5 files on different grids: {}'.format(f))
            times.append(t)
            for n in names:
                out[n].append(np.array(d[n][:], dtype=np.float64))
            if 'pressure_level' in d.variables:
                out['plev'] = np.array(d['pressure_level'][:], dtype=np.float64)
    times = np.concatenate(times)
    order = np.argsort(times)
    if np.any(np.diff(times[order]) == np.timedelta64(0, 'ms')):
        raise ValueError('Duplicated ERA5 times in {}'.format(files))
    for n in names:
        out[n] = np.concatenate(out[n], axis=0)[order]
    return times[order], grid, out


class Era5File(object):

    def __init__(self, source):
        pl_files = sorted(glob.glob(path.join(source, PL_PATTERN)))
        sfc_files = sorted(glob.glob(path.join(source, SFC_PATTERN)))
        if not pl_files or not sfc_files:
            raise ValueError('ERA5 source {} needs {} and {} files'.format(source, PL_PATTERN, SFC_PATTERN))
        t_pl, grid, pl = _read(pl_files, ('t', 'q'))
        t_sf, grid_sf, sf = _read(sfc_files, ('skt', 'sp'))
        if not np.array_equal(t_pl, t_sf):
            raise ValueError('ERA5 pressure-level and surface times differ: {} / {}'.format(t_pl, t_sf))
        if not (np.array_equal(grid[0], grid_sf[0]) and np.array_equal(grid[1], grid_sf[1])):
            raise ValueError('ERA5 pressure-level and surface grids differ')
        self.times = t_pl
        self.plev = pl['plev']
        self.t, self.q = pl['t'], pl['q']
        self.skt, self.sp = sf['skt'], sf['sp'] / 100.    # Pa -> hPa
        lon2, lat2 = np.meshgrid((grid[1] + 180.) % 360. - 180., grid[0])
        nt = self.times.size
        self.lats = np.broadcast_to(lat2, (nt,) + lat2.shape)
        self.lons = np.broadcast_to(lon2, (nt,) + lon2.shape)
        # SourceFile copies these; per-point values come with get_profile
        self.skin_temperature = None
        self.surface_pressure = None
        log.info('ERA5 source: {} times from {} to {}, {} levels'.format(
            nt, self.times.min(), self.times.max(), self.plev.size))

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_value, tb):
        self.close()

    def close(self):
        return

    def get_closest_timestep(self, time):
        return int(np.argmin(np.abs(self.times - np.datetime64(time, 'ms'))))

    def get_profile(self, t, i, j):
        surface_pressure = float(self.sp[t, i, j])
        skin_temperature = float(self.skt[t, i, j])
        order = np.argsort(self.plev)[::-1]                    # surface first
        p = self.plev[order]
        k = order[(p < surface_pressure) & (p > P_TOP)]
        temperature = self.t[t, k, i, j]
        q = self.q[t, k, i, j]
        if np.any(temperature <= 0) or np.any(q <= 0):
            raise ValueError('Invalid ERA5 profile at grid point ({}, {})'.format(i, j))
        return WrfProfile(self.lons[t, i, j], self.lats[t, i, j], k.size,
                          self.plev[k], temperature, q / (1. - q),
                          skin_temperature, surface_pressure)
