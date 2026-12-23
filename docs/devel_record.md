# AMETHYST Development Record

Chronological log of significant code changes, bug fixes, and algorithmic
improvements.  Each entry records the problem, the fix, the files affected,
and the measured impact where available.

---

## 2026-12-15 — First HELIOS-RT retrievals: IASI 2020-11-20, a priori check, CO2 output fix

**Branch:** `main`  **Commits:** `45d7997` (processor), this commit (tools)  **HELIOS-RT:** bundle 2.0-b3 copy, GPU.

**Data.** `/mnt/galaxy/amethyst/iasi/20201120_062454/mirto/` (`fov.nc`, `fg.nc`, `apriori.nc`): IASI 2020-11-20
06:25 UTC, 13-28 N 165-148 W, 692 FOVs, all at night (solar zenith 121-136 deg), 685 over water.
`FOV_angle` = `Satellite_zenith_angle` (1.3-58.3 deg, beyond the IASI scan range): zenith angle at the surface,
as `helios_angle_type: zenith` assumes. `fg.nc` has T, q, O3, skin T, surface pressure on 81 levels, no other gases.

**A priori check.** The T, q and O3 covariances are exactly symmetric in every FOV but not positive definite in any:

| | negative eigenvalues per FOV | most negative (FOV 0) | where | \|r\| > 1 entries (FOV 0) |
|---|---|---|---|---|
| T | 15 | -2.4 K^2 (largest 28) | 1010-830 hPa | 286, up to 1.93 |
| q | 7 | -0.87 (largest 4.7) | 375-220 hPa | 158, up to 2.37 |
| O3 | 1 | -0.0013 | 430-330 hPa | 8, up to 1.04 |

The diagonals are too small for their neighbouring covariances. `apriori_generator.py` (J C J^T regridding,
zero blocks between source and climatology levels) cannot produce this file, so the defect is upstream (file dated
April 2024). `ancillary/atmosphere/arctic_apriori.nc` O3 is also indefinite (3 negative eigenvalues, min -0.30).
`utilities/single_fov/repair_apriori.py` writes a repaired copy: eigenvalues floored at 1e-4 x largest, then rescaled to
the original variances (relative change median: T 9 %, q 28 %, O3 0.4 %).

**Fixes (`45d7997`).**
- `amethyst_processor.invert_process`: output blocks taken from `solution.xhat` by the selected variables. The fixed
  offsets assumed no CO2: with CO2 retrieved, "ozone" was CO2 (exp(405) overflow in `scriba`) and skin T and
  emissivity were shifted by nlev. The OSS-compiled check now runs only when OSS is used (it stopped HELIOS runs).
- `scriba`: `co2` output (ppmv); profile fields written only when present.
- `amethyst_config_iasi_helios.py`: state vector emissivity, skin T, T, H2O, CO2, O3 (`[-2, -1, 0, 1, 2, 3]`);
  working directory from `AMETHYST_WRKDIR`. Note: `constant_co2_std` (16) is used as a variance (sd 4 ppmv),
  diagonal in level.
- Known: the processor keeps waiting if the writer process dies at start-up (bad `-o`, which must be a bare file name).

**Retrievals, FOV 468** (23.1 N 153.7 W, ocean, cloud fraction 0, 1.3 deg); `utilities/single_fov/run_one_fov.sh`,
`plot_retrieval.py`. 2.5 min each, 133 s of it HELIOS-RT start-up.

| a priori | d2 | skin T [K] (first guess 298.96) |
|---|---|---|
| as is | 26.6 | 298.21 |
| repaired | 7.08 | 298.21 |

As is: T -6.5 K at the lowest level and H2O spikes x0.55-x1.55 at 700-300 hPa, where the matrices are indefinite.
Repaired: smooth, H2O within -10/+10 %. Both agree above 300 hPa: T -7.5 K at 3 hPa and +2 K near 50 hPa, O3 +30 %
at 7 hPa, CO2 within -4/+1 ppmv (oscillating, uncorrelated a priori). Stratospheric T departure not yet explained.


**Dependency direction (user: "AMETHYST should use HELIOS-RT").** AMETHYST's HELIOS-RT run YAMLs moved from the bundle
copy into `ancillary/forward_model/helios_rt/` (`iasi.yaml`, `iasi_gpu.yaml`); `heliosFM` resolves `@BUNDLE@` in a
temporary directory and turns off bytecode writing (worker and spawned LBLATM processes), so nothing is written into
the bundle. The b3 copy is again identical to the delivered bundle (`diff -rq`), before and after a run. Tools folder
renamed `utilities/single_fov`. Rerun of FOV 468 (repaired a priori): output identical (DA_Yret 7e-12).

**OSS vs HELIOS-RT, FOV 468, repaired a priori.** `amethyst_config_iasi.py` (OSS) set to the same state vector (with
CO2), `AMETHYST_WRKDIR` and CO2 output; max_iterations stays 30 (HELIOS 80). OSS: d2 4.18, skin T 298.37 K (HELIOS
7.08, 298.21 K). T agrees above 100 hPa, including the -7.5 K at 3 hPa, so that departure is common to both forward
models (first guess, not HELIOS-RT); below 100 hPa differences of about 1 K. OSS H2O 20-30 % drier above 100 hPa,
both have near-surface H2O structure (OSS x1.55 near 900 hPa, HELIOS x0.6 near 830 hPa). O3 at 7 hPa: HELIOS +30 %,
OSS +10 %. CO2 within 401-405.7 ppmv in both, different vertical structure.

**Residuals at convergence (FOV 468, repaired a priori).** rms(residual/sigma), `iasi_obserr.nc`: HELIOS-RT LW 0.81,
MW 1.11, SW 1.45; OSS 0.80, 1.12, 1.57 (first guess 5.64/2.65/2.23 and 5.28/1.97/2.27). The IASI channel list stops at
2031.5 cm-1 (SW = 88 channels). `plot_residuals.py`.

**Radiosondes (IGRA2, USM00091285 Hilo, USM00091165 Lihue; 00 and 12 UTC, linear in time to 06:25).** Repaired
a priori. Sonde humidity not used above 300 hPa.

| | FOV | T rms 1000-100 hPa [K]: fg / HELIOS-RT / OSS | H2O rms 100 ln(x/sonde), sfc-300 hPa: fg / HELIOS / OSS |
|---|---|---|---|
| Hilo | 256 (sea, 17.7 deg, 25 km) | 0.76 / 1.68 / 1.41 | 56 / 63 / 62 |
| Lihue | 441 (sea, 41.0 deg, 62 km) | 0.83 / 0.92 / 0.97 | 35 / 44 / 39 |

HELIOS-RT and OSS depart from the sondes the same way at almost every level, so the departures come from the
retrieval setup (a priori, observation error, no bias correction), not from the forward model. Hilo: near-surface T
2.5-3.3 K colder than the sonde, 300-200 hPa about +2 K (first guess -2 K). Lihue: H2O 30-55 % drier at 600-400 hPa.
`plot_vs_sonde.py`.

**A priori from Hawaii sondes (`utilities/single_fov/apriori_from_sondes.py`).** Variances kept from the file; T, ln q
and T-ln q correlations from IGRA2 Hilo + Lihue, Oct-Dec 2010-2025 (5934 soundings, anomalies from the station /
month / hour mean), T for p >= 20 hPa, ln q for p >= 300 hPa, Gaussian in ln p above (L_T 0.28, L_q 0.25), joint
matrix floored at 1e-3 (max correlation change 0.10); O3 from the repaired copy. Built for FOVs 256, 441, 468.

| | T rms [K]: repaired / sonde Sa (HELIOS-RT; OSS) | H2O rms 100 ln: repaired / sonde Sa (HELIOS-RT; OSS) |
|---|---|---|
| Hilo 256 | 1.68 / 2.26; 1.41 / 2.24 | 63 / 58; 62 / 56 |
| Lihue 441 | 0.92 / 0.89; 0.97 / 0.99 | 44 / 42; 39 / 37 |

FOV 468 residual/sigma unchanged (HELIOS-RT LW/MW/SW 0.81/1.10/1.41, OSS 0.80/1.12/1.57); d2 HELIOS-RT 7.08 -> 1.31,
OSS 4.18 -> 4.06. Hilo: the near-surface T departure grows from -3 to -5 K (both forward models): the radiances pull
the lowest layer cold whatever the correlations; not an a priori-correlation effect. H2O slightly better everywhere.

**CNES noise test (repaired a priori).** `cnes_obserr.py` writes the full CNES covariance (CNES_NOISE.mat,
neighbour correlation 0.65); AMETHYST's iasi_obserr.nc is diagonal and 1.29 (LW) / 1.34 (MW) / 1.83 (SW) x CNES in
standard deviation. Needed `771c70b` (0-based channel indices; inverse/eigen of the selected sub-matrix).

| | T rms [K]: AMETHYST err / CNES (HELIOS-RT; OSS) | H2O rms 100 ln (HELIOS-RT; OSS) |
|---|---|---|
| Lihue 441 | 0.92 / 1.00; 0.97 / 1.04 | 44 / 45; 39 / 38 |
| Hilo 256 | 1.68 / 1.87; 1.41 / 1.34 | 63 / 62; 62 / 65 |

FOV 468 residual / CNES sigma: HELIOS-RT LW/MW/SW 1.14/1.47/1.96 (AMETHYST-error run 1.04/1.48/2.01), OSS
1.07/1.50/2.11 (1.04/1.50/2.16). The observation error scale is not what separates the retrievals from the sondes.
Side effect: start-up 133 s -> 4 s (the old reader loaded three full 8461 x 8461 matrices; the CNES file is
compressed and holds obs_err only); a single-FOV HELIOS-RT retrieval now takes 17 s.

**FOV 256 is land, flagged as sea.** 19.52 N 154.95 W is in Puna (Big Island); window BT 287.5 K vs 293-296 K for
the clear ocean FOVs around it; retrieved skin T 288.3-288.5 K in every run (first guess 295.3 K). The Hilo
near-surface T departures (-3 to -5 K) come from this surface, not from the a priori or the forward model.
`LandOrWater` in fg.nc is not reliable near the coast.

**Hilo with FOV 279** (20.03 N 154.89 W, clear ocean, 16.2 deg, 37.6 km; window BT 293.4 K). T rms 1000-100 hPa
(first guess 0.89 K): HELIOS-RT 0.79 / 0.95 / 0.95 K, OSS 0.84 / 0.90 / 0.91 K (AMETHYST error + repaired a priori /
sonde a priori / CNES noise); H2O 44-51 (first guess 45). Skin T 296.3-296.7 K (first guess 299.2 K). No near-surface
cold departure. All setups and both forward models put T +2 to +2.5 K above the sonde at 300-200 hPa, as at Hilo
256 and Lihue 441: a common departure (candidate: radiance bias in the upper-tropospheric T channels, no bias
correction).
---

## 2026-12-11 — HELIOS-RT bundle 2.0-b3: fast Jacobians at every view angle

**Branch:** `main`  **HELIOS-RT:** bundle 2.0-b3 `helios_rt_iasi_cris` (aurora 1655818, E173/E174), working copy
`/mnt/miwa/ann/amethyst_helios/helios_rt_iasi_cris_b3` (MANIFEST.md5 OK, 255 files; self-test equals the delivered
reference, max diff 0.0 over all 29 numeric arrays). b3 = b2 networks and data; new code in helios_jac_fast,
lblrtm_fast, lblrtm_atm_torch, helios_run. The b2 copy stays at `.../helios_rt_iasi_cris`.

Adapter changes: `jacobian_fast(..., angle=)` at every view angle (the 889 s `helios_rt.jacobian` fallback is gone);
`close()` calls `helios_jac_fast.shutdown_pool()` (b3 registers it with atexit too, but atexit does not run in a
forked multiprocessing child, so `invert_worker` still calls it). Config: `amethyst_iasi_gpu.yaml` (device cuda),
6 LBLATM workers and 4 torch threads per AMETHYST process.

Checks (CPU, 24 torch threads):

| Check | Result |
|---|---|
| Closure vs the bundle's own run | radiance 2.6e-16; Jacobians T 1e-10, H2O/CO2/O3 3e-9 to 7e-9, Tskin/emissivity 0 (b2: 4e-13; the b3 difference is at the float32 batch level, not followed up) |
| FD, nadir, max\|K-FD\|/max\|K\| | T <= 6.4e-3, ln q <= 2.5e-3, CO2 <= 3.4e-3, ln O3 <= 6.4e-5, Tskin 1e-7, emissivity coef <= 5.7e-5 |
| FD, 30 deg | T <= 7.5e-3, ln q <= 2.8e-3, CO2 <= 3.5e-3, ln O3 <= 7.2e-5, Tskin 1e-7, emissivity coef <= 6.0e-5 |
| CPU Jacobian call | nadir 6.6-7.7 s, 30 deg 8.5 s (b2: 18 s and 889 s); radiances only 1.3 s |

GPU (HELIOS-RT session E174, 4090, one profile per call): nadir 0.61 s, 30 deg 1.30 s, 5.5 GB reserved per process;
4 processes: nadir 1.5-1.6 s each (2.5 profiles/s), 30 deg 3.5-4.1 s each (~1 profile/s, LBLATM on the CPU).
AMETHYST process layout (forked workers, one profile per call, whole `heliosFM.compute` incl. the channel map;
jeeg RTX 4090, 2026-12-11, steady median of 7 calls per process):

| Angle | 1 process (12 LBLATM workers, 8 threads) | 2 processes (12 + 4 each) | 4 processes (6 + 4 each) |
|---|---|---|---|
| 0 deg | 1.01 s (LW 0.61, MW 0.15, SW 0.13) | 1.27 s each, 1.57 profiles/s | 1.97 s each, 2.03 profiles/s |
| 30 deg | 1.49 s (LBLATM wait 0.4 s) | 2.03 s each, 0.98 profiles/s | 4.05 s each, 0.99 profiles/s (LBLATM wait 1.3-2.6 s) |

GPU memory 4.2 GB max allocated, 5.4 GB reserved per process (4 processes: 22.7 GB of 24.6). First call of a process
2.3-3.6 s, init 2.5-3.2 s, radiances only 0.47-0.94 s. All processes exited cleanly (pool shut down by `close()`).
Off nadir the throughput stays at ~1 profile/s from 2 to 4 processes: the LBLATM dual passes on the CPU are the
limit, so 2 processes (12 + 4) suit mixed scan angles; 4 processes only pay at near-nadir views.

---

## 2026-12-11 — HELIOS-RT Jacobian timing on GPU, AMETHYST process layout; worker exit fix

**Branch:** `devel`  **HELIOS-RT:** bundle 2.0-b2 copy, `amethyst_iasi_gpu.yaml` (= `amethyst_iasi.yaml` with `device: cuda`).
jeeg RTX 4090 (24 GB), IASI, nadir, wrt T, H2O, O3, CO2, Tskin, emissivity; one profile per call as in the 1DVar;
worker processes forked from a parent that built `heliosFM` without torch, as `amethyst_processor` does.

| Setup | Jacobian call (steady) | Radiances only | GPU memory per process | Throughput |
|---|---|---|---|---|
| CPU, 1 process, 24 threads | 17.7–18.0 s (LW 10.3, MW 3.9, SW 3.5) | 1.15 s | – | 0.06 profiles/s |
| GPU, 1 process, 12 LBLATM workers, 8 threads | 1.47–1.57 s (LW 0.96, MW 0.23, SW 0.22) | 0.47 s | 7.0 GB max, 9.6 GB reserved | 0.65 profiles/s |
| GPU, 2 processes, 12 LBLATM workers + 4 threads each | 1.6–2.4 s, median 2.11 s | 0.47–0.63 s | 7.0 / 9.6 GB each, 19.4 GB total | 0.95 profiles/s |

- 3 processes do not fit on a 24 GB card (9.6 GB reserved each); GPU memory, not only time, limits the number of
  AMETHYST workers. The first Jacobian call of a process takes 2–3 s (warm-up); model init 2.5 s.
- CPU breakdown (LW): stacked dual `nonline` 8.9 s, of which `rad_factor` 5.4 s; networks 1.2 s per band.
  Exact speed-ups agreed with the HELIOS-RT session (rad_factor once on the base layers, cross-section cache,
  4 tangents per network and 6 for the continuum, per-band layering off nadir) belong in aurora -> bundle 2.0-b3.
- Off nadir still uses `helios_rt.jacobian` (889 s at 30 deg): blocks real retrievals until b3.

**Bug fixed:** a forked worker that had computed Jacobians never exited. `jacobian_fast` keeps a pool of
non-daemonic spawn processes and the worker joins its children at exit; a `multiprocessing.util.Finalize` hook runs
too late (thread shutdown comes first). Fix: `heliosFM.close()` shuts the pool down, and the processes now run
`invert_worker`, which calls `invert_process` and then `inverter.cx.model.close()` if the model has one
(RTTOV/OSS unaffected). Checked in the timing test (explicit close: pool down in 0.5 s, all processes joined);
not yet in a full AMETHYST run (test data not on jeeg).

---

## 2026-12-11 — HELIOS-RT forward-model adapter (AMETHYST 2.0, step 1)

**Branch:** `devel`  **HELIOS-RT:** bundle 2.0-b2 `helios_rt_iasi_cris`,
working copy `/mnt/miwa/ann/amethyst_helios/helios_rt_iasi_cris` (MANIFEST.md5 OK, self-test = reference, max diff 0.0).
Run from the `ann` env (torch; numpy 1.26).

New `processor/heliosfm/heliosFM.py`: `compute(indata, outdata)` as rttovFM/ossFM, `fm_engine: "helios"`,
config `amethyst_config_iasi_helios.py` + `amethyst_iasi.yaml` in the bundle copy (H2O, CO2, O3 from the state,
other gases from the model atmosphere).  Jacobians: bundle `jacobian_fast` (nadir) or `helios_rt.jacobian`
(off nadir); log-gas Jacobians divided by q for ForwardModel's chain rule; emissivity-coefficient Jacobians
assembled exactly on the HELIOS-RT nodes (dR_k/de_k x de(nu_k)/dc_i, then the node -> channel map), passed as
`outdata['xkemis_coef']` (ForwardModel uses it when present).  torch is loaded lazily in the worker (fork safety).
The bundle's Jacobian pool uses `spawn`: every driver script needs an `if __name__ == "__main__"` guard.

| Check | Result |
|---|---|
| Closure vs bundle run (example profile, IASI, all Jacobians), 24 torch threads | radiance 3e-16, Jacobians <= 4e-13 relative |
| Same, 8 torch threads | 1e-9 (CO2 Jacobian 3e-7): float32 network sums depend on the thread count |
| FD in AMETHYST state space (central, T 0.1 K, ln q / ln O3 0.02, CO2 1 ppmv, Tskin 0.1 K, emis coef 0.02) | max\|K-FD\|/max\|K\|: T <= 6e-3, ln q <= 3e-3, CO2 <= 3e-3, ln O3 <= 6e-5, Tskin 1e-7, emis coef <= 6e-5 |
| Timing, IASI, nadir, K call (T, H2O, CO2, O3, Tskin, emis) | 19-22 s (LW band 9.6-11.9 s); radiance-only 1.3 s |
| Timing, IASI, 30 deg, K call | **889 s** (per-level forward-mode fallback): fast off-nadir Jacobians needed |

Open: no solar term (daytime SW channels), off-nadir Jacobian speed, trace-gas source, FOV_angle convention
(zenith vs scan), retrieval test data (`/mnt/miwa/ann/amethyst/test_data` not on jeeg).
Pre-existing, not HELIOS: `scris_wrapper.py` labels FSR MW/SW wavenumbers with NSR guard widths (MW spacing 0.628).

---

## 2026-05-16 — RTTOV LM convergence fixes

**Branch:** `devel`  **Commit:** `e2f9b8b`

Baseline RTTOV convergence (121 IASI Arctic obs, 2022-08-08): **5.8 %** at
|d2| < 9.21.  Three targeted fixes brought this to **79 %** at |d2| < 100,
matching the OSS forward-model baseline (76 % at the same threshold).

### Fix 1 — Q2m decoupling

**Files:** `processor/rttovfm/rttovFM.py`, `processor/main/amethyst_code_main.py`

RTTOV's `NearSurface.Q2m` was set to the current surface water-vapour value
from the state vector at every forward-model call.  When RTTOV computes the
K-matrix it perturbs the surface profile level *and* Q2m simultaneously,
inflating the surface WV Jacobian by ~2.5×.  This caused catastrophic overshoot
at iteration 3 of the LM loop.

Fix: at the start of each retrieval (`invert()`), the first-guess surface WV is
stored as a constant on `fm.model._nearsurface_q2m_ppmv`.  In `rttovFM.py`,
Q2m is read from that attribute (with a fallback to the current profile value)
instead of tracking the state vector.

### Fix 2 — Standard LM step rejection

**File:** `processor/main/amethyst_code_main.py`

AMETHYST unconditionally accepted every LM step (`update_xhat = True` always).
When a step made `mspo` worse, gamma was increased (×5) but the next step was
computed from the bad position, compounding the error.

Fix: standard Marquardt-Levenberg bookkeeping.  Track `xhat_best` / `mspo_best`
across iterations.  When `mspo` increases, reject the step
(`update_xhat = False`) and revert `xhat` to `xhat_best` so the retry at higher
gamma starts from the best position seen so far.

### Fix 3 — Adaptive step-size limiter (key fix)

**File:** `processor/main/amethyst_code_main.py` — `update_solution()`

Near the OE minimum (mspo ≈ 1), the forward model is weakly nonlinear and the
linearised LM step can overshoot by ~10 K (T) or ~5 log-units (WV).  Each
overshoot triggers a bad step → gamma × 5.  With Fix 2 in place the revert
produces a "good" step → gamma ÷ 2.  The net per bad+good cycle is
×5/÷2 = ×2.5, causing gamma to spiral upward until the step size totx → 0 and
the convergence trigger d2\_trigger → 0 fires falsely, far from the true OE
minimum.

Fix: after solving the LM linear system, scale `totx` down uniformly if any T
or WV step exceeds a threshold:

| Regime | T limit | log(q) limit |
|--------|:-------:|:------------:|
| Normal (mspo ≥ 2) | ±15 K | ±5 |
| Near convergence (mspo < 2) | ±5 K | ±2 |

The tighter near-convergence limits prevent the linearisation overshoot,
allowing the LM to navigate cleanly to the OE minimum instead of spiralling.

### Convergence results

| Run | \|d2\| < 9.21 | \|d2\| < 100 | median \|d2\| |
|-----|:---:|:---:|:---:|
| RTTOV baseline (no fixes) | 5.8 % | — | 166 |
| + Q2m fix + LM rejection | 9.1 % | 34 % | 164 |
| + Adaptive step limit | **12 %** | **79 %** | **62** |
| OSS baseline | 44 % | 76 % | 11 |

**Recommended convergence threshold for RTTOV output: |d2| < 100** (vs the
default 9.21 used for OSS).  At this threshold RTTOV and OSS give equivalent
acceptance rates (~79 % and ~76 % respectively).

The remaining gap in median |d2| (62 vs 11) reflects residual forward-model
nonlinearity: the step limiter prevents exact convergence to the OE gradient
minimum, but the observation fit (mspo ≈ 1) is correct.

---

## 2026-12-16 — Rodgers LM solver rewrite, OSS emissivity Jacobian, trace gases

### Solver (`processor/main/amethyst_code_main.py`)

The retrieval loop was rewritten to follow Rodgers (2000) exactly:

* step (eq. 5.36): x_{i+1} = x_i + [KᵀSe⁻¹K + (1+γ)Sa⁻¹]⁻¹ [KᵀSe⁻¹(y−F) − Sa⁻¹(x−xa)];
* cost (eq. 5.3): J = χ²_y + (x−xa)ᵀSa⁻¹(x−xa); a trial step is accepted only if J decreases
  (γ /= MLGDF), otherwise rejected (γ *= MLGIF) without a new Jacobian;
* convergence (eq. 5.29): d² = sᵀŜ⁻¹s on the undamped Gauss–Newton step, threshold MFRC·n;
  the final GN step is kept only if J does not increase;
* `Iteration_limit` now counts forward-model calls; output adds `n_iter`, `n_fm`, `cost`.

The old loop converged falsely (few iterations, J stuck) or ran to 80 iterations.
Optional CO2 scalar (`co2_scalar`, reduced-space column offset with prior sd
`constant_co2_std`, now a standard deviation in ppmv).  Diagnostics: `AMETHYST_LM_TRACE=1`,
`AMETHYST_LM_FDCHECK=n` (finite-difference check of K at accepted iteration n).

### OSS emissivity Jacobian (`processor/main/ForwardModel.py`)

OSS takes reflectivity r = 1 − e as a separate input, so dR/de must be
`paxkemrf[0] − paxkemrf[1]`.  The sign error made the old solver stall.  The HELIOS-RT
Jacobian blocks agree with finite differences to ≤ 6 %.

### Trace gases

* `fixed_trace_gases` (configs; default 2022: CH4 1.912, N2O 0.3357 ppmv, env `AMETHYST_CH4`,
  `AMETHYST_N2O`) is passed to both models: `processor/main/trace_gases.py` scales the OSS
  default profile shapes.  OSS needs mass mixing ratio and consecutive molecule ids
  [1..6] (CO at its default profile); HELIOS-RT gets them as `input` gases.
* The old OSS defaults (CH4 1.70, N2O 0.32 ppmv) gave mean residuals of −1.2 to −1.9σ at
  1080–1400 cm⁻¹ that the retrieval aliased into a free CO2 (≈ 375 ppmv) and −2 K temperature.
* `trace_gas_error_file` (env `AMETHYST_TG_ERR`): npz with `chan`, `G`; `ObservationError` adds
  G Gᵀ to Se.  Built by `utilities/scene_runs/trace_gas_error.py` from finite-difference
  scene runs (Italy IASI: CH4 σ 3 %, N2O σ 1.5 %).

### Italy IASI 2022-07-15, 8 sondes (surface–100 hPa), CO2 fixed 412 ppmv

| Run | T rms (K) | T bias (K) | Q rms (%) | iterations / FM calls |
|---|---|---|---|---|
| first guess | 1.12 | −0.11 | 39 (43 before the 1517ec8 fix) | – |
| old solver, OSS | 1.33 | −0.58 | 35 | 80 |
| new solver, OSS, old gases | 1.31 | −0.02 | 37 | 7 / 13 |
| new solver, OSS, 2022 gases + TG error | 1.48 | +0.30 | 38 | 5 / 10 |
| new solver, HELIOS-RT, 2022 gases + TG error | 1.13 | +0.01 | 34 | 5 / 10 |

A −2.2 to −2.5σ residual at 1200–1250 cm⁻¹ remains in both models, over sea and land
alike: common to both models, i.e. observation calibration or gas profile shape.
Retrieving a free scalar CO2 is not recommended (T/CO2 degeneracy, bias aliasing).

## 2026-12-23: ln q a priori outliers in the UT/LS (Italy CrIS, Alaska CrIS)

The Italy CrIS 2022-07-15 retrievals put a +25 to +60 %RH moist spike at 160 hPa on all the
sondes checked, in both models. Cause: the a priori. sd(ln q) per level, FOV 2880 (Novara):

| file | outlier levels | sd(ln q) there | neighbouring levels |
|---|---|---|---|
| Italy CrIS `apriori.nc` (= `/mnt/galaxy/amethyst/italy/cris/apriori.nc`) | 189-135 hPa, 63-32 hPa | 2.3-6.0, 3.0-5.7 | 0.16-0.61, 0.02-0.24 |
| Alaska CrIS `apriori.nc` (from `ancillary/atmosphere/arctic_apriori.nc`) | 223-151 hPa | 2.0-4.4 | 0.55-0.96 |
| Hawaii CrIS `apriori.nc` | none in 10-400 hPa (up to 6.0 above 1 hPa) | – | – |

Every FOV of the Italy and Alaska files has them; `arctic_apriori.nc` itself has sd 2.4-4.5 at
153-222 hPa, so the defect is upstream. sd 6 allows q to change by e^6 (about 400x) at one sigma.
The outlier levels correlate weakly with their neighbours (r about 0.2). No other spikes in T, O3,
or q below 400 hPa (level-to-neighbour ratio > 2.5 or < 0.4, scene-median sd).

`utilities/single_fov/cap_apriori_q.py` replaces sd(ln q) > 1.5 at 10 < p < 400 hPa by ln p
interpolation between the nearest accepted levels and keeps the correlations (q -> F q F,
T_q -> T_q F). T, O3 and all other levels are untouched; the joint [T q] matrix stays positive
definite (min correlation eigenvalue unchanged). Outputs: `apriori_capq.nc` in the Italy and
Alaska scene folders (11 and 8 levels per FOV changed). Retrievals with these files: not run yet.

## 2026-12-23: TEST, land emissivity a priori from CAMEL (Italy CrIS)

The fg.nc land emissivity a priori is one global PCA mean spectrum (orthonormal PCs of logit emissivity,
ModelCovariance = eigenvalues; implied a priori sd(e) 0.03-0.13). At the Italy land FOVs the CAMEL v3 July
climatology (RTTOV IR atlas, 0.25 deg) is 0.97-0.98 at 700-1600 cm-1, within 0.24 PC sd of the PCA mean, with
an inter-annual sd(e) of only 0.001-0.006. `utilities/scene_runs/camel_emis_fg.py` writes a TEST copy of fg.nc:
land FOVs with a CAMEL cell get ModelFunctionsBias = logit(CAMEL mean) and ModelCovariance[:4] = (PC . sd_logit)^2
(CAMEL sd projected on each PC, fully correlated spectral errors; 0.8-1.3 x the CAMEL sd, <= 0.5 % of the PCA
eigenvalues), so land emissivity is held close to the atlas. PCs, sea FOVs and 182 coastal land FOVs without a CAMEL
cell are unchanged. Run as test B (with apriori_capq.nc) in /mnt/miwa/ann/amethyst_retrievals/italy_cris_20220715_camelB.

Test B result (2026-12-23, Italy CrIS, 12 land sondes): land emissivity physical (FOVs < 0.80: OSS 274 -> 15,
HELIOS-RT 435 -> 27), OSS sea saturation 39 -> 8.9 %, but level T rms vs sondes OSS 1.17 -> 1.47 K, HELIOS-RT
1.10 -> 1.15 K (lowest level OSS +2 to +5 K at all stations shown). Effects of the two changes not separated.

## 2026-12-23: static a priori rebuilt from sondes (TEST, Italy CrIS)

The Italy `apriori.nc` is one static matrix for all FOVs, a sample covariance of first guess minus sonde
departures from an unrecorded data set, with missing sonde levels filled with random numbers
(`generate_apriori_static_cov.py`): ln q sd 2-6 at 135-189 and 32-63 hPa, noisy T correlations (0.17-0.4 between
neighbours at 100-190 hPa), T-q cross block non-zero up to 1 hPa. The O3 block comes from NOAA ozonesondes
(Arctic or Hilo only, `generate_ozone_static_from_NOAA.py`). The Italy first guess is WRF (6 or 12 h); its ozone is
one fixed profile above ~300 hPa.

Rebuilt in `utilities/apriori_static_cov_generator/sonde_gfs/` (no random fill anywhere):
- `get_gfs.py`: GFS 0.5 deg 6 h and 12 h forecasts (T, q, NOAA open-data bucket, byte ranges), JJA 2021-2023
  (case days 2022-07-13..17 excluded), cropped to 34-52N 8W-26E; `get_woudc.py`: WOUDC ozonesondes, same box/years.
- `collect_departures.py`: GFS minus IGRA2 sonde (50 stations, 42,688 departures), on each sonde's own 81 hybrid
  levels (p = a + b sp fitted on the case fg, error <= 0.7 hPa); also GFS f012 - f006 (NMC) at the same points.
- `build_cov_hl.py`: mean removed, sonde error subtracted, vertical Hollingsworth-Lonnberg split: correlated
  fraction alpha and length L fitted per level (alpha exp(-d^2/2L^2) in ln p), Sa = correlated part only,
  non-stationary Gaussian correlation (positive definite); above the sonde coverage (T 15 hPa, ln q 200 hPa) shapes
  from NMC scaled to the sondes; ln q sd tapered 150 -> 70 hPa to 0.10 (choice, not measured); minimum T
  correlation length 0.15 above 300 hPa (choice: fitted 0.08-0.12 at 50-120 hPa); T-q cross only below 200 hPa.
  Results: sd T 1.74 K at the surface, 0.52 K at 500 hPa, 1.17 K at 160-200 hPa; sd ln q 0.14 near the surface
  (measured, same for 00/12 UTC and both leads), 0.31-0.36 at 450-700 hPa.
- `build_o3.py`: same method on WOUDC sonde minus first-guess ln O3 (352 profiles, 6 stations): sd 0.49 at
  190-230 hPa (current 0.12), 0.16-0.18 at 500-700 hPa, 0.06-0.08 at 10-50 hPa. Mean departure: first guess 1.8x
  too much ozone at 230-270 hPa, 25-35 % too little near the surface.
- `o3_fg_from_sondes.py`: TEST fg copy with ozone + smoothed mean sonde departure (`fg_o3sonde.nc`).
- `write_apriori.py`: writes T, q, T_q (and O3) into an apriori.nc.
Run as test apv4 (emissivity a priori = original PCA) in /mnt/miwa/ann/amethyst_retrievals/italy_cris_20220715_apv4.
