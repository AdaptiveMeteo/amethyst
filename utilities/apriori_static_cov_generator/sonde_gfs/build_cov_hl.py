"""Static a priori covariance [T, ln q] on the AMETHYST 81-level hybrid grid from GFS-minus-sonde departures,
split into a vertically correlated part (kept as Sa) and a small-scale part (dropped), Hollingsworth-Lonnberg style
in the vertical.
  1. per-level mean removed; pairwise-complete departure covariance; sonde error variance subtracted on the diagonal
     (T 0.3 K, ln q 0.06 below 500 hPa, 0.10 above; never below half the departure variance);
  2. at each level i the sample correlations with levels j != i, 0 < |ln p_i - ln p_j| <= DMAX, are fitted by
     alpha_i exp(-d^2 / (2 L_i^2)); alpha_i = correlated fraction of the variance, L_i = correlation length in ln p;
     alpha and L smoothed in level index;
  3. Sa sd = sqrt(alpha) x sd; Sa correlation = non-stationary Gaussian (Paciorek-Schervish, positive definite):
     rho_ij = sqrt(2 L_i L_j / (L_i^2 + L_j^2)) exp(-d^2 / (L_i^2 + L_j^2));
  4. outside the sonde coverage (T above T_TOP, ln q above Q_TOP): alpha, L fitted on the lagged forecast difference
     f012 - f006 (NMC), sd = NMC sd scaled to the correlated sonde sd in an overlap layer; ln q sd above Q_TOP tapered
     (held to Q_UT, linear in ln p to Q_FLOOR at Q_STRAT);
  5. T-ln q cross covariance: departure cross covariance smoothed in ln p with the local correlation length,
     only where both are sonde-covered; joint [T q] made positive definite by an eigenvalue floor on the correlation.
usage: build_cov_hl.py DEPARTURES.npz OUT.npz"""
import sys, numpy as np
z = np.load(sys.argv[1]); out = sys.argv[2]
T_TOP, Q_TOP = 15.0, 200.0
Q_UT, Q_STRAT, Q_FLOOR = 150.0, 70.0, 0.10
DMAX = 0.5
SIG_T, SIG_Q = 2.0, 1.0          # sd smoothing (level index)
SIG_FIT = 2.0                    # alpha, L smoothing (level index)
LT_MIN, LT_MIN_P = 0.15, 300.0   # minimum T correlation length (ln p) above LT_MIN_P hPa (imposed, not fitted)
EIG_FLOOR = 1e-4
p = z["pref"]; lp = np.log(p); n = p.size
D = np.concatenate([z["dT"], z["dQ"]], 1); N = np.concatenate([z["nT"], z["nQ"]], 1)
def pcov(X):
    m = np.nanmean(X, 0); A = np.nan_to_num(X - m); M = np.isfinite(X).astype(float); cnt = M.T @ M
    return m, (A.T @ A) / np.maximum(cnt - 1, 1), cnt
mD, CD, cD = pcov(D); mN, CN, cN = pcov(N)
sdD = np.sqrt(np.diag(CD)); sdN = np.sqrt(np.diag(CN))
with np.errstate(invalid="ignore", divide="ignore"):
    RD = CD / np.outer(sdD, sdD); RN = CN / np.outer(sdN, sdN)
ok = np.diag(cD) >= 0.3 * np.diag(cD).max(); ok[:n] &= p >= T_TOP; ok[n:] &= p >= Q_TOP
se = np.r_[np.full(n, 0.3), np.where(p >= 500, 0.06, 0.10)]
sd = np.sqrt(np.maximum(sdD ** 2 - se ** 2, 0.5 * sdD ** 2))
# the sonde error is uncorrelated: correlations of the error-free departures = sample correlation x sdD^2 / sd^2 off-diagonal
Ls = np.exp(np.linspace(np.log(0.01), np.log(1.5), 200))
def fit(Rb, okb, i):
    src = okb[i]; j = np.where((okb == src) & (np.abs(lp - lp[i]) <= DMAX) & (np.arange(n) != i))[0]
    if j.size < 2: return np.nan, np.nan
    d = lp[j] - lp[i]; r = Rb[i, j]; m = np.isfinite(r); d, r = d[m], r[m]
    if r.size < 2: return np.nan, np.nan
    best = (np.inf, np.nan, np.nan)
    for L in Ls:
        g = np.exp(-d ** 2 / (2 * L * L)); a = min(1.0, max(0.0, (g @ r) / (g @ g)))
        e = np.sum((r - a * g) ** 2)
        if e < best[0]: best = (e, a, L)
    return best[1], best[2]
def smooth(v, sig):
    m = int(4 * sig) + 1; x = np.r_[v[m:0:-1], v, v[-2:-m - 2:-1]]
    k = np.arange(-m, m + 1); w = np.exp(-0.5 * (k / sig) ** 2); w /= w.sum()
    return np.convolve(x, w, mode="same")[m:m + v.size]
res = {}
for b, o in (("T", 0), ("q", n)):
    okb = ok[o:o + n]
    Rs = RD[o:o + n, o:o + n] * np.outer(sdD[o:o + n], sdD[o:o + n]) / np.outer(sd[o:o + n], sd[o:o + n])   # sonde error removed
    Rb = np.where(np.outer(okb, okb), Rs, RN[o:o + n, o:o + n])
    aL = np.array([fit(Rb, okb, i) for i in range(n)])
    a, L = aL[:, 0], aL[:, 1]
    # NMC side: alpha of the forecast difference is not a sonde correlated fraction; use the sonde alpha at the top of coverage
    top = np.where(okb)[0].max()
    bad = ~np.isfinite(a) | ~np.isfinite(L) | (a < 0.05)           # failed fits (few or no usable neighbours)
    a[bad] = np.nan; L[bad] = np.nan
    def fill(v):
        g = np.isfinite(v); return np.interp(np.arange(n), np.where(g)[0], v[g])
    a = fill(a); a[~okb] = a[top]; L = fill(L)
    a = np.clip(smooth(a, SIG_FIT), 0.05, 1.0)
    L = np.exp(smooth(np.log(L), SIG_FIT))
    if b == "T":
        L = np.exp(smooth(np.log(np.where(p < LT_MIN_P, np.maximum(L, LT_MIN), L)), SIG_FIT))
    sdc = np.sqrt(a) * sd[o:o + n]
    k = (p <= (50.0 if b == "T" else 400.0)) & (p >= (T_TOP if b == "T" else Q_TOP)) & okb
    f = np.median(sdc[k] / sdN[o:o + n][k]); sdc = np.where(okb, sdc, f * sdN[o:o + n])
    if b == "q":
        s0 = sdc[top]; w = np.clip((np.log(Q_UT) - lp) / (np.log(Q_UT) - np.log(Q_STRAT)), 0, 1)
        sdc = np.where(p < Q_TOP, s0 + w * (Q_FLOOR - s0), sdc)
    sdc = smooth(sdc, SIG_T if b == "T" else SIG_Q)
    LL = L[:, None] ** 2 + L[None, :] ** 2
    rho = np.sqrt(2 * np.outer(L, L) / LL) * np.exp(-(lp[:, None] - lp[None, :]) ** 2 / LL)
    res[b] = dict(alpha=a, L=L, sd=sdc, rho=rho, f=f, alpha_raw=aL[:, 0], L_raw=aL[:, 1])
# cross block
oT, oQ = ok[:n], ok[n:]
CX = CD[:n, n:].copy(); CX[~np.outer(oT, oQ)] = 0.0
Lx = 0.5 * (res["T"]["L"][:, None] + res["q"]["L"][None, :])
W1 = np.exp(-0.5 * ((lp[:, None] - lp[None, :]) / res["T"]["L"][:, None]) ** 2); W1 /= W1.sum(1, keepdims=True)
W2 = np.exp(-0.5 * ((lp[:, None] - lp[None, :]) / res["q"]["L"][:, None]) ** 2); W2 /= W2.sum(1, keepdims=True)
CXs = W1 @ CX @ W2.T; CXs[~np.outer(oT, oQ)] = 0.0
sdf = np.r_[res["T"]["sd"], res["q"]["sd"]]
R = np.zeros((2 * n, 2 * n)); R[:n, :n] = res["T"]["rho"]; R[n:, n:] = res["q"]["rho"]
RX = np.clip(CXs / np.outer(res["T"]["sd"], res["q"]["sd"]), -0.9, 0.9); R[:n, n:] = RX; R[n:, :n] = RX.T
ev, V = np.linalg.eigh(R); ev0 = ev.min(); evf = np.maximum(ev, EIG_FLOOR * ev.max()); R2 = (V * evf) @ V.T
dd = np.sqrt(np.diag(R2)); R2 = R2 / np.outer(dd, dd); chg = np.abs(R2 - R).max()
C = R2 * np.outer(sdf, sdf)
np.savez(out, p=p, C=C, R=R2, sd=sdf, sd_raw=sdD, sd_err=sd, sd_nmc=sdN, mean=mD, ok=ok, count=np.diag(cD), ev0=ev0,
         alpha=np.r_[res["T"]["alpha"], res["q"]["alpha"]], L=np.r_[res["T"]["L"], res["q"]["L"]],
         alpha_raw=np.r_[res["T"]["alpha_raw"], res["q"]["alpha_raw"]], L_raw=np.r_[res["T"]["L_raw"], res["q"]["L_raw"]],
         settings=np.array([T_TOP, Q_TOP, Q_UT, Q_STRAT, Q_FLOOR, DMAX, SIG_T, SIG_Q, SIG_FIT, EIG_FLOOR, LT_MIN, LT_MIN_P]))
print("NMC scale T %.2f lnq %.2f; joint min eig before floor %.2e, max |R change| %.3f" % (res["T"]["f"], res["q"]["f"], ev0, chg))
print("   p     | T: alpha raw/sm  L raw/sm  sd tot  sd Sa | lnq: alpha raw/sm  L raw/sm  sd tot  sd Sa")
for k in list(range(0, 14, 2)) + list(range(14, 64, 3)):
    print("%7.1f | %.2f/%.2f  %.3f/%.3f  %.2f  %.2f | %.2f/%.2f  %.3f/%.3f  %.2f  %.2f" % (p[k],
        res["T"]["alpha_raw"][k], res["T"]["alpha"][k], res["T"]["L_raw"][k], res["T"]["L"][k], sd[k], res["T"]["sd"][k],
        res["q"]["alpha_raw"][k], res["q"]["alpha"][k], res["q"]["L_raw"][k], res["q"]["L"][k], sd[n + k], res["q"]["sd"][k]))
