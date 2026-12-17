#!/usr/bin/env python
"""
Copy a scene's fov.nc, fg.nc and apriori.nc keeping every STRIDE-th FOV (2026-12-17).

Used for the trace-gas sensitivity runs of large scenes: trace_gas_error.py only needs a representative set
of FOVs (it averages g g' over them), not all of them.

usage: subset_scene.py SRC_DIR DST_DIR STRIDE
Every variable is copied (groups, attributes, compression); dimension number_of_FOVs is sliced [::STRIDE].
DST_DIR/subset_fovs.txt lists the kept FOV indices of SRC_DIR.
"""
import os
import sys

import numpy as np
from netCDF4 import Dataset

FOVDIM = "number_of_FOVs"


def copy_group(src, dst, keep):
    dst.setncatts({k: src.getncattr(k) for k in src.ncattrs()})
    for name, dim in src.dimensions.items():
        n = keep.size if name == FOVDIM else (None if dim.isunlimited() else len(dim))
        dst.createDimension(name, n)
    for name, var in src.variables.items():
        fill = var.getncattr("_FillValue") if "_FillValue" in var.ncattrs() else None
        filt = var.filters() or {}
        out = dst.createVariable(name, var.datatype, var.dimensions, fill_value=fill,
                                 zlib=bool(filt.get("zlib")), complevel=filt.get("complevel") or 4)
        out.setncatts({k: var.getncattr(k) for k in var.ncattrs() if k != "_FillValue"})
        var.set_auto_mask(False)
        data = var[:]
        if FOVDIM in var.dimensions:
            data = np.take(data, keep, axis=var.dimensions.index(FOVDIM))
        out[:] = data
    for name, g in src.groups.items():
        copy_group(g, dst.createGroup(name), keep)


def main():
    src, dst, stride = sys.argv[1], sys.argv[2], int(sys.argv[3])
    os.makedirs(dst, exist_ok=True)
    with Dataset(os.path.join(src, "fov.nc")) as d:
        n = len(d.dimensions[FOVDIM])
    keep = np.arange(0, n, stride)
    for f in ("fov.nc", "fg.nc", "apriori.nc"):
        with Dataset(os.path.join(src, f)) as s, Dataset(os.path.join(dst, f), "w") as o:
            copy_group(s, o, keep)
    np.savetxt(os.path.join(dst, "subset_fovs.txt"), keep, fmt="%d")
    print(f"{dst}: {keep.size} of {n} FOVs (every {stride})")


if __name__ == "__main__":
    main()
