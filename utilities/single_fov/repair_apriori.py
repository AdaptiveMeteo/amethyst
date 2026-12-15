#!/usr/bin/env python
"""Repair the a priori covariances (T, q, T_q, O3) of an AMETHYST apriori.nc so that every matrix the processor
inverts is a valid covariance.

The processor inverts the joint [T q] block (with the T_q cross-covariance) and the O3 block. Per FOV:
  - a matrix that is already positive definite is left exactly as it is;
  - T_q all zero (e.g. IASI 2020-11-20): T and q separately, symmetric part, eigenvalues floored at
    FLOOR x largest eigenvalue, then rescaled so every level keeps its original variance (the 2026-12-15 repair);
  - T_q non zero: the joint [T q] correlation matrix (T and q in different units, so the floor is applied to the
    correlation, not the covariance), eigenvalues floored at FLOOR x largest, unit diagonal restored, scaled back
    with the original standard deviations: T, q and T_q are rewritten together, variances unchanged;
  - O3: as T and q in the first case.
Written for the IASI 2020-11-20 case (docs/devel_record.md, 2026-12-15); joint mode for the IASI 2022 cases whose
T_q is filled and whose joint [T q] block is indefinite even where T and q alone are not.

usage: repair_apriori.py IN_apriori.nc OUT_apriori.nc [--floor 1e-4]
"""
import argparse
import shutil
import netCDF4 as nc
import numpy as np


def floor_eig(S, floor):
    ev, V = np.linalg.eigh(S)
    evc = np.maximum(ev, floor * ev[:, -1:])
    return np.einsum('fij,fj,fkj->fik', V, evc, V)


def repair(A, floor):
    """covariance-space floor, original diagonal kept"""
    S = (A + A.transpose(0, 2, 1)) / 2
    P = floor_eig(S, floor)
    s = np.sqrt(np.diagonal(A, axis1=1, axis2=2) / np.diagonal(P, axis1=1, axis2=2))
    P = P * s[:, :, None] * s[:, None, :]
    return (P + P.transpose(0, 2, 1)) / 2


def repair_joint(J, floor):
    """correlation-space floor of the joint matrix, original diagonal kept"""
    J = (J + J.transpose(0, 2, 1)) / 2
    d = np.sqrt(np.diagonal(J, axis1=1, axis2=2))
    R = floor_eig(J / d[:, :, None] / d[:, None, :], floor)
    r = np.sqrt(np.diagonal(R, axis1=1, axis2=2))
    R = R / r[:, :, None] / r[:, None, :]
    P = R * d[:, :, None] * d[:, None, :]
    return (P + P.transpose(0, 2, 1)) / 2


def is_pd(S):
    return np.linalg.eigvalsh((S + S.transpose(0, 2, 1)) / 2)[:, 0] > 0


def rel_change(P, A):
    return np.linalg.norm(P - A, axis=(1, 2)) / np.linalg.norm(A, axis=(1, 2))


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('src'); ap.add_argument('dst')
    ap.add_argument('--floor', type=float, default=1e-4)
    a = ap.parse_args()
    shutil.copyfile(a.src, a.dst)
    with nc.Dataset(a.dst, 'a') as d:
        C = d['atmospheric_components']['Covariances']
        for v in C.variables.values():
            v.set_auto_mask(False)
        T, q, Tq = (C[k][:].astype(np.float64) for k in ('T', 'q', 'T_q'))
        n = T.shape[1]
        joint = np.any(Tq != 0, axis=(1, 2))
        if joint.any():
            J = np.block([[T, Tq], [Tq.transpose(0, 2, 1), q]])
            bad = joint & ~is_pd(J)
            if bad.any():
                P = J.copy()
                P[bad] = repair_joint(J[bad], a.floor)
                ch = rel_change(P[bad], J[bad])
                e = np.linalg.eigvalsh(P[bad])
                print(f"T+q joint: {int(bad.sum())}/{len(J)} FOVs repaired; cond max {(e[:, -1] / e[:, 0]).max():.2e}; "
                      f"relative change median {np.median(ch):.3f} max {ch.max():.3f}")
                T[bad], q[bad], Tq[bad] = P[bad, :n, :n], P[bad, n:, n:], P[bad, :n, n:]
                C['T'][:], C['q'][:], C['T_q'][:] = T.astype(np.float32), q.astype(np.float32), Tq.astype(np.float32)
            else:
                print(f"T+q joint: all {int(joint.sum())} FOVs with T_q already positive definite, unchanged")
        sep = ['O3'] + (['T', 'q'] if (~joint).any() else [])
        for k in ('T', 'q', 'O3'):
            if k not in sep:
                continue
            A = C[k][:].astype(np.float64)
            bad = ~is_pd(A) & (np.ones(len(A), bool) if k == 'O3' else ~joint)
            if not bad.any():
                print(f"{k}: already positive definite, unchanged"); continue
            neg0 = int((np.linalg.eigvalsh((A[bad] + A[bad].transpose(0, 2, 1)) / 2) < 0).sum(1).max())
            P = A.copy()
            P[bad] = repair(A[bad], a.floor)
            C[k][:] = P.astype(np.float32)
            e = np.linalg.eigvalsh(P[bad])
            print(f"{k}: {int(bad.sum())}/{len(A)} FOVs repaired; negative eigenvalues per FOV before {neg0}, after "
                  f"{int((e <= 0).sum(1).max())}; cond max {(e[:, -1] / e[:, 0]).max():.2e}; relative change median "
                  f"{np.median(rel_change(P[bad], A[bad])):.3f}")


if __name__ == '__main__':
    main()
