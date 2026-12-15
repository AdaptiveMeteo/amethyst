#!/usr/bin/env python
"""Write an AMETHYST IASI observation-error file (obs_err only, full 8461 x 8461, zlib) from CNES_NOISE.mat
(cnes.noise_cov, same radiance units as iasi_obserr.nc). ObservationError computes the inverse and eigenvectors of
the selected channels itself, so no inverse is stored.

usage: cnes_obserr.py CNES_NOISE.mat OUT.nc [--scale 1.0]   (scale multiplies the standard deviations)
"""
import argparse
import numpy as np
import netCDF4 as nc
import scipy.io as sio

ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
ap.add_argument("mat"); ap.add_argument("out"); ap.add_argument("--scale", type=float, default=1.0)
a = ap.parse_args()
c = sio.loadmat(a.mat)["cnes"][0, 0]
C = np.asarray(c["noise_cov"], np.float64) * a.scale ** 2
C = (C + C.T) / 2
with nc.Dataset(a.out, "w") as d:
    d.description = f"IASI observation error covariance: CNES noise (CNES_NOISE.mat) x {a.scale} in standard deviation"
    d.createDimension("selchannels", C.shape[0])
    v = d.createVariable("obs_err", "f8", ("selchannels", "selchannels"), zlib=True, complevel=4)
    v[:] = C
    d.createVariable("wavenumber", "f8", ("selchannels",))[:] = np.asarray(c["noise_wn"], float).ravel()
print("written", a.out, C.shape, "min eigenvalue of 200-channel block", np.linalg.eigvalsh(C[:200, :200]).min())
