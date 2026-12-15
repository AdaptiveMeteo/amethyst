#!/usr/bin/env python
"""Repair the a priori covariances (T, q, O3) of an AMETHYST apriori.nc so that every matrix is a valid covariance.

Per FOV and variable: symmetric part, eigenvalues floored at FLOOR x largest eigenvalue, then rescaled so every
level keeps its original variance (diagonal unchanged, |correlation| <= 1). T_q is left as it is.
Written for the IASI 2020-11-20 case, whose T, q and O3 matrices are symmetric but indefinite in every FOV
(docs/devel_record.md, 2026-12-15).

usage: repair_apriori.py IN_apriori.nc OUT_apriori.nc [--floor 1e-4]
"""
import argparse
import shutil
import netCDF4 as nc
import numpy as np


def repair(A, floor):
    S = (A + A.transpose(0, 2, 1)) / 2
    ev, V = np.linalg.eigh(S)
    evc = np.maximum(ev, floor * ev[:, -1:])
    P = np.einsum('fij,fj,fkj->fik', V, evc, V)
    s = np.sqrt(np.diagonal(A, axis1=1, axis2=2) / np.diagonal(P, axis1=1, axis2=2))
    P = P * s[:, :, None] * s[:, None, :]
    return (P + P.transpose(0, 2, 1)) / 2


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('src'); ap.add_argument('dst')
    ap.add_argument('--floor', type=float, default=1e-4)
    a = ap.parse_args()
    shutil.copyfile(a.src, a.dst)
    with nc.Dataset(a.dst, 'a') as d:
        C = d['atmospheric_components']['Covariances']
        for k in ('T', 'q', 'O3'):
            v = C[k]; v.set_auto_mask(False)
            A = v[:].astype(np.float64)
            neg0 = int((np.linalg.eigvalsh((A + A.transpose(0, 2, 1)) / 2) < 0).sum(1).max())
            v[:] = repair(A, a.floor).astype(np.float32)
            P = v[:].astype(np.float64)
            e = np.linalg.eigvalsh(P)
            rel = np.linalg.norm(P - A, axis=(1, 2)) / np.linalg.norm(A, axis=(1, 2))
            print(f"{k}: negative eigenvalues per FOV before {neg0}, after {int((e <= 0).sum(1).max())}; "
                  f"cond max {(e[:, -1] / e[:, 0]).max():.2e}; relative change median {np.median(rel):.3f}")


if __name__ == '__main__':
    main()
