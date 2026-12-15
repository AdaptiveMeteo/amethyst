"""
GFS first-guess source from NOAA JRR (CSPP) NWPGFS-GRID files.

The JRR-NWPGFS-GRID_*.nc files that come with the VIIRS Enterprise products
hold the GFS fields on a global 0.5 deg grid, interpolated in time to the
VIIRS granule time, with the profiles on the 101 AIRS pressure levels
(PressProf101, TempProf101, MoistureProf101 in g/kg).

GfsGridFile exposes the same interface as WrfFile (times, lons, lats,
get_profile) so that SourceFile can use it in place of a WRF output.
A source is a directory holding the GRID files, or a list of GRID files;
every file is one time step (time_coverage_start).

Levels kept for each profile, from the surface upward:
    - every 101-grid level with  P_STRATO <= p < surface pressure,
    - every second level with    P_TOP    <  p < P_STRATO.
P_TOP is the top of the static Arctic a priori covariance
(ancillary/atmosphere/arctic_apriori.nc, 10.39 hPa); the first guess builder
fills the levels above the source with climatology.  Thinning the
stratospheric levels leaves about 16 of the 81 levels to the climatology
above P_TOP over the sea, close to the WRF case (70 + 11).
"""

import glob
import logging
from os import path

import numpy as np
from netCDF4 import Dataset

from preprocessor.fg_generator.fg_generator_utilities.wrf_file import WrfProfile

log = logging.getLogger(__name__)

GRID_PATTERN = 'JRR-NWPGFS-GRID*.nc'
P_TOP = 10.39      # hPa, top of arctic_apriori.nc
P_STRATO = 100.0   # hPa, above this keep every second level


def is_gfs_source(source):
    """True if *source* is a directory with NWPGFS-GRID files or such a file."""
    if path.isdir(source):
        return len(glob.glob(path.join(source, GRID_PATTERN))) > 0
    return 'NWPGFS-GRID' in path.basename(source)


def select_levels(pressure, surface_pressure):
    """Indices of the levels kept, surface first (see module docstring)."""
    order = np.argsort(pressure)[::-1]             # surface first
    p = pressure[order]
    lower = order[(p >= P_STRATO) & (p < surface_pressure)]
    upper = order[(p < P_STRATO) & (p > P_TOP)]
    upper = upper[::2]
    return np.concatenate((lower, upper))


class GfsGridFile(object):

    def __init__(self, source):
        if isinstance(source, (list, tuple)):
            files = sorted(source)
        elif path.isdir(source):
            files = sorted(glob.glob(path.join(source, GRID_PATTERN)))
        else:
            files = [source]
        if len(files) == 0:
            raise ValueError('No {} files in {}'.format(GRID_PATTERN, source))
        self.files = files

        times = []
        for f in files:
            with Dataset(f) as d:
                times.append(np.datetime64(d.time_coverage_start.rstrip('Z'), 'ms'))
        self.times = np.array(times)

        with Dataset(files[0]) as d:
            d.set_auto_mask(False)
            lats = np.array(d['NWP_Latitude'][:], dtype=np.float64)
            lons = np.array(d['NWP_Longitude'][:], dtype=np.float64)
        lons = (lons + 180.) % 360. - 180.
        nt = len(files)
        self.lats = np.broadcast_to(lats, (nt,) + lats.shape)
        self.lons = np.broadcast_to(lons, (nt,) + lons.shape)
        self._open = {}
        log.info('GFS source: {} files from {} to {}'.format(nt, self.times.min(), self.times.max()))

        # SourceFile copies these; per-point values come with get_profile
        self.skin_temperature = None
        self.surface_pressure = None

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_value, tb):
        self.close()

    def close(self):
        for d in self._open.values():
            d.close()
        self._open = {}

    def _dataset(self, t):
        if t not in self._open:
            d = Dataset(self.files[t])
            d.set_auto_mask(False)
            self._open[t] = d
        return self._open[t]

    def get_closest_timestep(self, time):
        return int(np.argmin(np.abs(self.times - np.datetime64(time, 'ms'))))

    def get_profile(self, t, i, j):
        d = self._dataset(t)
        pressure = np.array(d['PressProf101'][:, i, j], dtype=np.float64)
        temperature = np.array(d['TempProf101'][:, i, j], dtype=np.float64)
        moisture = np.array(d['MoistureProf101'][:, i, j], dtype=np.float64)   # g/kg
        surface_pressure = float(d['PressSfc'][i, j])
        skin_temperature = float(d['TempSfc'][i, j])

        k = select_levels(pressure, surface_pressure)
        if np.any(temperature[k] <= 0) or np.any(moisture[k] <= 0):
            raise ValueError('Invalid GFS profile at grid point ({}, {})'.format(i, j))

        return WrfProfile(self.lons[t, i, j], self.lats[t, i, j], k.size,
                          pressure[k], temperature[k], moisture[k] * 1e-3,   # kg/kg
                          skin_temperature, surface_pressure)
