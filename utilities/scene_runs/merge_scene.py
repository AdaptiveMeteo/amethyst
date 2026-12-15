#!/usr/bin/env python
"""Join the outputs of run_scene.sh (TAG/TAG_sNNNNN.nc chunks and TAG/TAG_fNNNNN.nc single FOVs) into one file
per scene and forward model, indexed by FOV over the whole scene (FOVs without a retrieval or whose inversion
failed, written as 1e20 by the processor: NaN, retrieved = 0), with
latitude, longitude, time, satellite zenith angle and the land/water flag of fov.nc / fg.nc.

usage: merge_scene.py WRKDIR TAG [OUT]      (OUT default WRKDIR/TAG_scene.nc)
"""
import glob
import os
import sys
import netCDF4 as nc
import numpy as np


def main():
    w, tag = sys.argv[1], sys.argv[2]
    out = sys.argv[3] if len(sys.argv) > 3 else os.path.join(w, f"{tag}_scene.nc")
    files = sorted(glob.glob(os.path.join(w, tag, f"{tag}_[sf][0-9]*.nc")))
    fov = nc.Dataset(os.path.join(w, "fov.nc"))
    nfov = fov.dimensions["number_of_FOVs"].size
    fg = nc.Dataset(os.path.join(w, "fg.nc"))
    data, dims, dtypes, attrs = {}, {}, {}, {}
    done = np.zeros(nfov, bool)
    maxdim = {}
    for f in files:   # largest size of every non-FOV dimension (e.g. emissivity coefficients: sea 4, land 5)
        with nc.Dataset(f) as d:
            for dn, dd in d.dimensions.items():
                maxdim[dn] = max(maxdim.get(dn, 0), dd.size)
    for f in files:
        with nc.Dataset(f) as d:
            d.set_auto_mask(False)
            if "obsnum" not in d.dimensions or d.dimensions["obsnum"].size == 0:
                continue
            obs = d["obs"][:].astype(int)
            ok = (obs >= 0) & (obs < nfov)
            for k, v in d.variables.items():
                if k == "obs" or v.dimensions[:1] != ("obsnum",):
                    continue
                if k not in data:
                    shape = (nfov,) + tuple(maxdim[dn] for dn in v.dimensions[1:])
                    fill = np.nan if np.issubdtype(v.dtype, np.floating) else -1
                    data[k] = np.full(shape, fill, dtype=v.dtype)
                    dims[k] = v.dimensions
                    dtypes[k] = v.dtype
                    attrs[k] = {a: v.getncattr(a) for a in v.ncattrs() if a != "_FillValue"}
                    for dn, size in zip(v.dimensions[1:], shape[1:]):
                        dims.setdefault("_size_" + dn, size)
                idx = (obs[ok],) + tuple(slice(0, n) for n in v.shape[1:])
                x = v[:][ok]
                if np.issubdtype(x.dtype, np.floating):
                    x = np.where(np.abs(x) >= 1e19, np.nan, x)   # scriba fill (1e20): inversion failed
                data[k][idx] = x
            done[obs[ok]] = True
    with nc.Dataset(out, "w") as o:
        o.createDimension("fov", nfov)
        for k in dims:
            if k.startswith("_size_"):
                o.createDimension(k[6:], dims[k])
        if "d2" in data:
            done &= np.isfinite(data["d2"])   # FOVs whose inversion failed carry fill values only
        o.createVariable("retrieved", "i1", ("fov",))[:] = done.astype(np.int8)
        for k in ("Latitude", "Longitude", "Time", "Satellite_zenith_angle", "FOV_angle"):
            if k in fov.variables:
                v = fov[k]
                o.createVariable(k, v.dtype, ("fov",), zlib=True)[:] = v[:]
        lw = fg["surface_components"]["LandOrWater"][:]
        o.createVariable("LandOrWater", "i1", ("fov",))[:] = np.asarray(lw).astype(np.int8)
        for k, a in data.items():
            fv = np.nan if np.issubdtype(dtypes[k], np.floating) else -1
            v = o.createVariable(k, dtypes[k], ("fov",) + dims[k][1:], zlib=True, fill_value=fv)
            v.setncatts(attrs[k])
            v[:] = a
        o.source = f"merge_scene.py {w} {tag}: {len(files)} files"
    print(f"{out}: {int(done.sum())}/{nfov} FOVs retrieved from {len(files)} files")


if __name__ == "__main__":
    main()
