"""Write the static [T, ln q] covariance of build_cov.py into an AMETHYST apriori.nc (same matrix for every FOV,
O3 and geolocation kept from the template).  usage: write_apriori.py TEMPLATE_apriori.nc COV.npz OUT_apriori.nc [COV_O3.npz]"""
import sys, shutil, numpy as np, netCDF4 as nc
tpl, covf, out = sys.argv[1:4]; o3f = sys.argv[4] if len(sys.argv) > 4 else None
z = np.load(covf); C = z["C"]; n = C.shape[0] // 2
shutil.copyfile(tpl, out)
d = nc.Dataset(out, "a"); g = d["atmospheric_components/Covariances"]; nf = g["T"].shape[0]
blocks = [("T", C[:n, :n]), ("q", C[n:, n:]), ("T_q", C[:n, n:])]
if o3f: blocks.append(("O3", np.load(o3f)["C"]))
for name, blk in blocks:
    for i in range(0, nf, 500):
        k = min(nf, i + 500); g[name][i:k] = np.broadcast_to(blk, (k - i, n, n))
d.apriori_source = ("TEST: static [T, ln q] covariance from GFS 6/12 h forecast minus IGRA2 sonde departures, JJA 2021-2023, "
                    "50 stations 35-51N 7W-25E (case days 2022-07-13..17 excluded), correlated part only "
                    "(build_cov_hl.py) settings " + ", ".join("%g" % v for v in z["settings"]))
if o3f:
    d.apriori_source_o3 = ("static ln O3 covariance from WOUDC ECC ozonesondes minus the first-guess ozone, June-August 2021-2023, "
                           "35-52N 7W-25E (build_o3.py); above the sonde top the current shape scaled")
d.close(); print("wrote", out, nf, "FOVs")
