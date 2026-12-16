#!/usr/bin/env python
"""
NASA SNDR CrIS L1B (GES DISC netCDF) -> AMETHYST observation file.

Reads the NASA Sounder SIPS CrIS Level-1B product (SNDR.<sat>.CRIS.*.L1B.*.nc,
full spectral resolution, unapodized radiances in mW/(m2 sr cm-1)) and writes
the same fov.nc as cris2observations.py does from the NOAA SDR (SCRIF/GCRSO).

Cloud screening uses the matching NASA CrIS-VIIRS collocation file
(SNDR.<sat>.CRIS.*.IMG.*.nc): a FOV is kept when the fraction of cloudy VIIRS
pixels inside it is <= --cloud-max. The default 0.05 is the counterpart of the
-cmt 0.95 clear-probability threshold used with the NOAA cloud mask.
Satellite and solar azimuths are taken from the IMG file (the L1B has none).

Channel layout as cris2observations.py: the two guard channels at each band
edge are removed -> 713 + 865 + 633 = 2211 channels, 650-2550 cm-1.

Optional index map (-m): (atrack, xtrack, fov) of every saved FOV.
"""

import logging
from argparse import ArgumentParser
from sys import exit as sysexit

import numpy as np
from netCDF4 import Dataset

from preprocessor.fov_generator.cris.fov_generator_cris_utilities.obs_indices import ObsMap
from preprocessor.fov_generator.fov_generator_utilities.boxes import Rectangle
from preprocessor.fov_generator.fov_generator_utilities.fov_file import FovFile

LOGGER = logging.getLogger(__name__)
BANDS = ('lw', 'mw', 'sw')
GUARD = 2


def read_l1b(path, qc_max):
    with Dataset(path) as d:
        d.set_auto_mask(False)
        rad, wn, ok = [], [], None
        for b in BANDS:
            r = d['rad_' + b][:].astype(np.float32)[..., GUARD:-GUARD]
            q = d['rad_' + b + '_qc'][:]
            rad.append(r)
            wn.append(d['wnum_' + b][:][GUARD:-GUARD])
            # LW/MW: all radiances must be positive (as cris2observations.py).
            # SW: finite only. At night the 2250-2390 cm-1 CO2 channels carry
            # ~0 radiance and the unapodized noise makes a few slightly
            # negative (-1e-4..-2e-2); rejecting those FOVs removed 10 % of
            # the clear Hawaii FOVs (2020-11-20 12:12 UTC).
            valid = np.isfinite(r) & ((r > 0) if b != 'sw' else True)
            good = (q <= qc_max) & np.all(valid, axis=-1)
            ok = good if ok is None else ok & good
        out = dict(rad=np.concatenate(rad, axis=-1), wn=np.concatenate(wn),
                   lat=d['lat'][:], lon=d['lon'][:], sat_zen=d['sat_zen'][:],
                   sol_zen=d['sol_zen'][:], ok=ok)
        # UTC tuple per (atrack, xtrack): year month day hour minute second ms us
        u = d['obs_time_utc'][:].astype(np.int64)
        t = np.array(['{:04d}-{:02d}-{:02d}T{:02d}:{:02d}:{:02d}'.format(*x[:6]) for x in u.reshape(-1, 8)],
                     dtype='datetime64[ms]').reshape(u.shape[:2])
        t = t + u[..., 6].astype('timedelta64[ms]')
        out['time'] = np.broadcast_to(t[..., None], out['lat'].shape)
        out['platform'] = d.getncattr('product_name_platform')
        out['granule'] = d.getncattr('product_name')
    return out


def main():
    p = ArgumentParser(description=__doc__.split('\n')[1])
    p.add_argument('L1B', help='NASA SNDR CrIS L1B file')
    p.add_argument('output', help='output fov.nc')
    p.add_argument('--img', help='NASA SNDR CrIS IMG (CrIS-VIIRS) file for cloud screening')
    p.add_argument('--cloud-max', type=float, default=0.05,
                   help='max VIIRS cloudy fraction in a clear FOV (default 0.05)')
    p.add_argument('--qc-max', type=int, default=0, help='max L1B radiance QC (0 best, 1 good)')
    p.add_argument('--latmin', type=float); p.add_argument('--latmax', type=float)
    p.add_argument('--lonmin', type=float); p.add_argument('--lonmax', type=float)
    p.add_argument('-m', '--index-map-file', default=None)
    p.add_argument('-v', '--verbose', default='info')
    a = p.parse_args()
    logging.basicConfig(level=getattr(logging, a.verbose.upper()),
                        format='%(asctime)s - %(levelname)s - %(message)s')

    g = read_l1b(a.L1B, a.qc_max)
    lat, lon = g['lat'], g['lon']
    box = Rectangle(a.lonmin if a.lonmin is not None else lon.min(),
                    a.lonmax if a.lonmax is not None else lon.max(),
                    a.latmin if a.latmin is not None else lat.min(),
                    a.latmax if a.latmax is not None else lat.max())
    keep = box.contains(lon.flatten(), lat.flatten()).astype(bool)
    LOGGER.info('%s: %d FOVs, %d in box', g['granule'], keep.size, keep.sum())
    keep &= g['ok'].flatten()
    LOGGER.info('%d with valid radiances (QC <= %d)', keep.sum(), a.qc_max)

    sat_azi = sol_azi = np.full(lat.shape, np.nan, np.float32)
    if a.img:
        with Dataset(a.img) as m:
            m.set_auto_mask(False)
            if not np.allclose(m['lat'][:], lat, atol=1e-4) or not np.allclose(m['lon'][:], lon, atol=1e-4):
                raise SystemExit('IMG file does not match the L1B geolocation')
            cf = m['viirs_cloud_frac'][:]
            sat_azi, sol_azi = m['sat_azi'][:], m['sol_azi'][:]
        clear = np.isfinite(cf) & (cf >= 0) & (cf <= a.cloud_max)
        keep &= clear.flatten()
        LOGGER.info('%d clear (VIIRS cloud fraction <= %.2f)', keep.sum(), a.cloud_max)
    else:
        LOGGER.warning('no IMG file: no cloud screening')

    n = int(keep.sum())
    if n == 0:
        raise SystemExit('no FOV left')
    with FovFile(a.output, n, g['rad'].shape[-1], 'cris') as f:
        f.save_latitude(lat, keep)
        f.save_longitude(lon, keep)
        f.save_time(g['time'], keep)
        f.save_radiance(g['rad'], keep)
        f.save_wavenumbers(g['wn'])
        f.save_fov_angle(g['sat_zen'], keep)
        f.save_sat_azimuth_angle(sat_azi, keep)
        f.save_sat_zenith_angle(g['sat_zen'], keep)
        f.save_solar_azimuth_angle(sol_azi, keep)
        f.save_solar_zenith_angle(g['sol_zen'], keep)
    with Dataset(a.output, 'a') as d:
        d.source = g['granule'] + ((' + ' + a.img.split('/')[-1]) if a.img else '')
        d.cloud_screening = 'VIIRS cloud fraction <= {}'.format(a.cloud_max) if a.img else 'none'
        d.history = 'cris_l1b2observations.py'

    if a.index_map_file:
        idx = np.stack(np.meshgrid(*[np.arange(s) for s in lat.shape], indexing='ij'), axis=-1)
        mode = 'a' if a.index_map_file == a.output else 'w'
        with ObsMap(n, a.index_map_file, mode) as om:
            om.save_index_map(idx.astype(np.int32), keep)
    LOGGER.info('wrote %d FOVs x %d channels to %s', n, g['rad'].shape[-1], a.output)
    return 0


if __name__ == '__main__':
    sysexit(main())
