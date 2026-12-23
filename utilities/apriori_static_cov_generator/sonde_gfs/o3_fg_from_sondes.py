"""TEST: replace the first-guess ozone of an AMETHYST fg.nc by first guess + smoothed mean sonde departure
(ln O3(sonde) - ln O3(first guess), build_o3.py, WOUDC June-August 2021-2023), per hybrid level index, so the
FOV-to-FOV structure of the original is kept.  Levels without sonde coverage (count < half, i.e. above ~15 hPa):
departure tapered to 0 over TAPER levels.  usage: o3_fg_from_sondes.py IN_fg.nc COV_O3.npz OUT_fg.nc"""
import sys, shutil, numpy as np, netCDF4 as nc
fin, covf, fout = sys.argv[1:4]; SIG = 2.0; TAPER = 4
z = np.load(covf); m = z["mean"].copy(); ok = z["count"] >= 0.5 * z["count"].max(); n = m.size
top = np.where(ok)[0].max(); m[~ok] = 0.0
w = np.ones(n); w[top + 1:top + 1 + TAPER] = np.linspace(1, 0, TAPER + 2)[1:-1]; w[top + 1 + TAPER:] = 0.0
m[top + 1:] = m[top] * w[top + 1:]
mm = int(4 * SIG) + 1; x = np.r_[m[mm:0:-1], m, m[-2:-mm - 2:-1]]; k = np.arange(-mm, mm + 1); g = np.exp(-0.5 * (k / SIG) ** 2); g /= g.sum()
ms = np.convolve(x, g, mode="same")[mm:mm + n]; ms[top + 1 + TAPER:] = 0.0
shutil.copyfile(fin, fout)
d = nc.Dataset(fout, "a"); v = d["atmospheric_components/O3"]; o = np.asarray(v[:], float)
v[:] = o + ms[None, :]
d.o3_fg_from_sondes = ("TEST: first-guess ozone + smoothed mean WOUDC sonde departure (June-August 2021-2023, 35-52N 7W-25E), "
                       "per hybrid level; tapered to 0 above level %d" % top)
d.close()
p = z["p"]
for i in range(0, 60, 4): print("%7.1f  mean dep %+.2f  applied %+.2f" % (p[i], z["mean"][i] if ok[i] else np.nan, ms[i]))
print("wrote", fout)
