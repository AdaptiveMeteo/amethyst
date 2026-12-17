#!/usr/bin/env python
"""
Flag the climatology cell-months whose monthly statistics are contaminated by missing days stored as zero.

The daily series of ancillary/atmosphere/{temperature,h2o,o3}_climatology.nc (<X>_values, 2022, a few valid
days per cell and month) contain days with an all-zero profile (missing data written as 0). Where such a day
falls in a month, the monthly mean mm_<X>_values and precision mm_<X>_prec of that cell are wrong: e.g.
T, November, 16.25 N 158.75 W: mean 50 K too cold at every level, precision ~100 K (good cells 2-20 K).
Cell-months without zero days reproduce the stored mean exactly. (Found 2026-12-17, Hawaii CrIS a priori.)

Output: an npz with, per file, a bool array (cells, 12) = True where the month holds at least one all-zero
day. preprocessor/utilities/climatology.py replaces those cell-months with the nearest clean cell.

usage: climatology_zero_days.py [OUT.npz]   (default ancillary/atmosphere/climatology_zero_days.npz)
"""
import os
import sys

import numpy as np
from netCDF4 import Dataset

A = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "ancillary", "atmosphere")
FILES = (("temperature_climatology.nc", "T"), ("h2o_climatology.nc", "H2O"), ("o3_climatology.nc", "O3"))


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(A, "climatology_zero_days.npz")
    res = {}
    for f, v in FILES:
        with Dataset(os.path.join(A, f)) as d:
            d.set_auto_mask(False)
            t = np.asarray(d["times"][:], "int64").astype("datetime64[s]")
            month = t.astype("datetime64[M]").astype(int) % 12
            n = d[f"{v}_values"].shape[0]
            flag = np.zeros((n, 12), bool)
            for s in range(0, n, 500):
                x = d[f"{v}_values"][s:s + 500]                   # (cells, days, levels)
                zero = np.all(x == 0, axis=2)                     # (cells, days)
                for m in range(12):
                    flag[s:s + 500, m] = zero[:, month == m].any(axis=1)
        res[v] = flag
        print(f"{f}: {flag.any(1).sum()} of {n} cells with zero days; {flag.sum()} of {flag.size} cell-months flagged")
    np.savez_compressed(out, **res)
    print("wrote", out)


if __name__ == "__main__":
    main()
