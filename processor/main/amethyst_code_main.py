#!/usr/bin/env python

"""
Main class providing the inverter method for the UW PHYS retrieval
Implemented 1DVar algorithm using the ForwardModel class
"""

from __future__ import print_function
import numpy as np
# scipy not required: using numpy.linalg.solve directly

from main.ForwardModel import ForwardModel
from main.ForwardModel import NotConvergentIteration
import sys
import amethyst_config
import traceback
import os
_TRACE = bool(os.environ.get('AMETHYST_LM_TRACE'))
_FDCHECK = os.environ.get('AMETHYST_LM_FDCHECK') is not None


def _build_interp_matrix(p_old, p_new):
    """Log-pressure interpolation matrix W (n x n) mapping p_old → p_new.

    Both arrays are surface-first (p[0] is highest pressure, p[-1] is TOA).
    x_new = W @ x_old.  Interior levels use linear interpolation in
    log-pressure; the surface level uses linear extrapolation from the two
    deepest old levels; the TOA level uses nearest-neighbor.
    """
    n = len(p_old)
    assert len(p_new) == n
    lp = np.log(np.asarray(p_old, dtype=np.float64))   # decreasing
    lq = np.log(np.asarray(p_new, dtype=np.float64))   # decreasing
    W = np.zeros((n, n), dtype=np.float64)
    # Work on -log(p) so arrays are ascending, making searchsorted straightforward.
    neg_lp = -lp   # ascending
    for i in range(n):
        neg_lq_i = -lq[i]
        j = np.searchsorted(neg_lp, neg_lq_i, side='left') - 1
        # j < 0  → new level is deeper than all old (higher pressure): extrapolate
        # j >= n-1 → new level is above all old (lower pressure): nearest-neighbour
        if j < 0:
            # linear extrapolation below p_old[0] using levels 0 and 1
            denom = lp[1] - lp[0]   # < 0 (lp decreasing)
            w = (lq[i] - lp[0]) / denom   # w < 0 (lq[i] > lp[0])
            W[i, 0] = 1.0 - w
            W[i, 1] = w
        elif j >= n - 1:
            W[i, -1] = 1.0
        else:
            denom = lp[j + 1] - lp[j]   # < 0
            w = (lq[i] - lp[j]) / denom  # in [0, 1]
            W[i, j]     = 1.0 - w
            W[i, j + 1] = w
    return W

class amethyst_state(object):
    """
    This class stores the inversion results along with intermediate results
    """
    def __init__(self):
        """ Initialize all object attributes to None type """
        self.Sa_ret = None
        self.SaInv_ret = None
        self.xa = None
        self.xhat = None
        self.xhat_pre = None
        self.xhat_new = None
        self.d2 = None
        self.fm = None
        self.yobs_minus_yhat = None

class amethyst_core_config(object):
    """ Utility class to keep in one place all needed by Forward Model"""
    def __init__(self, model):
        """ Initialize all class attributes """
        self.model = model
        self.surfacePressure_mb = amethyst_config.processor_vars["constant_pressure"]
        self.observationAltitude_km = amethyst_config.processor_vars["observation_altitude"]["value"]
        self.observationPressure_mb = amethyst_config.processor_vars["observation_pressure"]["value"]
        max_iter = amethyst_config.processor_vars.get("max_iterations", 11)
        self.EstimateK = np.ones(max_iter, dtype=int)
        self.Jvar = np.array(amethyst_config.processor_vars["selected_state_vector_variables"])

        SKTflag = np.size(np.where(self.Jvar == -1)) > 0
        Tflag = np.size(np.where(self.Jvar == 0)) > 0
        WVflag = np.size(np.where(self.Jvar == 1)) > 0
        CO2flag = np.size(np.where(self.Jvar == 2)) > 0
        O3flag = np.size(np.where(self.Jvar == 3)) > 0

        self.variable_selection = [ SKTflag, Tflag, WVflag, CO2flag, O3flag ]

        self.Iteration_limit = sum(self.EstimateK)
        self.retrievalMLGamma      = amethyst_config.processor_vars["ml_gamma"]
        self.retrievalFixGammaZero = amethyst_config.processor_vars["fix_gamma_zero"]
        self.MFRC                  = amethyst_config.processor_vars["minimum_fraction_rate_change"]
        self.MLGIF                 = amethyst_config.processor_vars["ml_gamma_increase_factor"]
        self.MLGDF                 = amethyst_config.processor_vars["ml_gamma_decrease_factor"]
        self.xdim = None
        self.indx = None
        self.state_var_indx = None
        self.fov_latitude = None
        self.fov_longitude = None
        self.fov_time = None
        self.FOVangle = None
        self.Solar_azimuth_angle = None
        self.Solar_zenith_angle  = None
        self.wnR = None
        self.R = None
        # Hardcode this, should be function of latitude an time of day....
        self.SunAngle = 90.0
        self.pressure_grid = None
        self.p = None
        self.emiss = None
        self.sfgrd = None
        self.emrf = None
        self.oss_obslevel = amethyst_config.processor_vars["oss_obslevel"]

class amethyst_apriori(object):
    """ Utility class to keep apriori estimate and model error """
    def __init__(self):
        """ Initialize all class attributes """
        self.x0 = None
        self.xa = None
        self.Sa = None
        self.SaInv = None

class core(object):
    """
    This class is the core of the inversion system
    """
    def __init__(self, forward_model, obserr, debugger = None):
        """ Load configuration parameters and Input data for retrieval """
        self.cx = amethyst_core_config(forward_model)
        self.obs_err = obserr.obs_err
        self.dot_inv_obs_err = obserr.dot_inv_obs_err
        self.inv_obs_err_dot = obserr.inv_obs_err_dot
        self.apriori = amethyst_apriori()
        self.state = amethyst_state()
        self.yobs_minus_yhat = None
        self.mspo = np.NAN
        self.fm = None

        # Default Marquardt-Levemberg parameter
        self.gamma = 0.0
        # CO2 as one retrieved element (uniform offset of the profile) with prior sd constant_co2_std [ppmv]
        self.co2_scalar = bool(amethyst_config.processor_vars.get("co2_scalar", True))
        self.co2_std = float(amethyst_config.processor_vars["constant_co2_std"]["value"])

        # Debug        
        self.debugger = debugger
        self.debug_counter = 0

    # ------------------------------------------------------------------------------------------------
    # Rodgers (2000), "Inverse Methods for Atmospheric Sounding", ch. 5:
    #   cost      J(x)  = (y-F(x))' Se^-1 (y-F(x)) + (x-xa)' Sa^-1 (x-xa)                       (5.3)
    #   LM step   x_i+1 = x_i + [K'Se^-1 K + (1+g) Sa^-1]^-1 [K'Se^-1 (y-F(x_i)) - Sa^-1 (x_i-xa)]  (5.36)
    #   converge  d_i^2 = (x_i+1-x_i)' S^-1 (x_i+1-x_i) << n, S^-1 = K'Se^-1 K + Sa^-1, Gauss-Newton step (5.29)
    # LM (Rodgers 5.7.3): a trial step is accepted if J decreases (g /= MLGDF), otherwise rejected (g *= MLGIF)
    # and recomputed from the same x_i with the cached F and K: no forward model call is repeated.
    # The retrieval works in a reduced space x_r: x_sel = x_sel,a + P (x_r - x_r,a); with co2_scalar the CO2
    # profile is one element (a uniform ppmv offset, prior sd constant_co2_std), the other elements are 1:1.
    # ------------------------------------------------------------------------------------------------
    def _setup_reduced_space(self, nlev):
        """P (nsel x nred), R (nred x nsel, R P = I) and the reduced Sa, Sa^-1 from the selected Sa, Sa^-1."""
        jj = np.asarray(self.cx.state_var_indx)
        nsel = jj.size
        co2 = (jj >= 2 * nlev) & (jj < 3 * nlev)
        if not (self.co2_scalar and co2.any()):
            self.P = self.R = None
            self.Sa_r, self.SaInv_r = self.state.Sa_ret, self.state.SaInv_ret
            return
        cols, c_co2 = [], None
        for k in range(nsel):
            if co2[k]:
                if c_co2 is None:
                    c_co2 = len(cols)
                    cols.append(-1)
            else:
                cols.append(k)
        nred = len(cols)
        P = np.zeros((nsel, nred))
        R = np.zeros((nred, nsel))
        for c, k in enumerate(cols):
            if k >= 0:
                P[k, c] = 1.0
                R[c, k] = 1.0
        P[co2, c_co2] = 1.0
        R[c_co2, co2] = 1.0 / co2.sum()
        keep = np.array([k for k in cols if k >= 0])
        kc = np.array([c for c, k in enumerate(cols) if k >= 0])
        Sa_r = np.zeros((nred, nred))
        SaInv_r = np.zeros((nred, nred))
        # CO2 is uncorrelated with the other elements in Sa, so the other blocks of Sa^-1 are unchanged
        Sa_r[np.ix_(kc, kc)] = self.state.Sa_ret[np.ix_(keep, keep)]
        SaInv_r[np.ix_(kc, kc)] = self.state.SaInv_ret[np.ix_(keep, keep)]
        Sa_r[c_co2, c_co2] = self.co2_std ** 2
        SaInv_r[c_co2, c_co2] = 1.0 / self.co2_std ** 2
        self.P, self.R, self.Sa_r, self.SaInv_r = P, R, Sa_r, SaInv_r

    def _to_r(self, v):
        return v if self.R is None else self.R @ v

    def _from_r(self, v):
        return v if self.P is None else self.P @ v

    def _kr(self, K):
        return K if self.P is None else K @ self.P

    def compute_cost(self, ymy, x_sel):
        """J (5.3) and the measurement chi^2 per channel (mspo) at x_sel (selected variables)."""
        chi2y = float(np.dot(ymy, self.inv_obs_err_dot(ymy)))
        dxr = self._to_r(x_sel - self.state.xa)
        chi2a = float(dxr @ (self.SaInv_r @ dxr))
        return chi2y + chi2a, chi2y / len(ymy)

    def lm_system(self, K, ymy, x_sel):
        """K_r'Se^-1 K_r and the gradient term g = K_r'Se^-1 (y-F) - Sa_r^-1 (x_r - xa_r) at x_sel."""
        Kr = self._kr(K)
        KtSeInv = self.dot_inv_obs_err(Kr.T)
        KtSeInvK = KtSeInv @ Kr
        g = KtSeInv @ ymy - self.SaInv_r @ self._to_r(x_sel - self.state.xa)
        return KtSeInvK, g

    def solve_step(self, KtSeInvK, g, gamma):
        """step in the selected space for damping gamma (gamma = 0: Gauss-Newton), and the reduced step."""
        A = KtSeInvK + (1.0 + gamma) * self.SaInv_r
        if not np.all(np.isfinite(A)) or not np.all(np.isfinite(g)):
            raise NotConvergentIteration("Found an inf or a NaN in the LM system")
        try:
            sr = np.linalg.solve(A, g)
        except np.linalg.LinAlgError:
            raise NotConvergentIteration("Singular A matrix in LM solve")
        return self._from_r(sr), sr

    def limit_step(self, step):
        """Uniform scaling of an unphysically large step (T, log q), as before the 2026-12-16 changes."""
        near_conv = (self.mspo < 2.0)
        T_lim = 5.0 if near_conv else 15.0
        WV_lim = 2.0 if near_conv else 5.0
        nlev = self.cx.xdim[0]
        jj = np.asarray(self.cx.state_var_indx)
        T_sel = (jj >= 0) & (jj < nlev)
        WV_sel = (jj >= nlev) & (jj < 2 * nlev)
        scale = 1.0
        if T_sel.any():
            m = np.max(np.abs(step[T_sel]))
            if m > T_lim:
                scale = min(scale, T_lim / m)
        if WV_sel.any():
            m = np.max(np.abs(step[WV_sel]))
            if m > WV_lim:
                scale = min(scale, WV_lim / m)
        return step * scale, scale

    def invert(self, fov, fg, apriori, emiss, obs, log, profile=None):
        """ Invert the measurement to get physical sounding profile """
        L = log
        if self.cx.retrievalFixGammaZero == 0:
            # Marquardt-Levemberg parameter
            self.gamma = self.cx.retrievalMLGamma
        self.mspo = np.NAN

        self.cx.xdim = fg.xdim
        # Index in file 1 based. Python zero based.
        self.cx.indx = fov.indx
        self.cx.state_var_indx = apriori.varindx

        [self.cx.fov_latitude, self.cx.fov_longitude, self.cx.fov_time,
         self.cx.FOVangle, self.cx.Solar_zenith_angle, self.cx.Solar_azimuth_angle, self.cx.wnR, self.cx.R] = fov.fov(obs)
        [self.cx.p, self.apriori.x0, self.apriori.xa, sp] = fg.state_vector(obs)

        # Scale the profile so its bottom level reaches the actual surface
        # pressure (sp from fg.nc).  The first-guess profile typically ends
        # ~3 hPa above sp; extending it to sp ensures NearSurface.T = T_profile[-1]
        # is at the true surface, and surfacePressure_mb = sp is consistent.
        # The K-matrix error for the near-surface level (TK missing the
        # NearSurfaceK[T2m] contribution) is corrected in rttovFM.py.
        n = self.cx.xdim[0]
        p_old = self.cx.p[0:n].copy()
        p_new = p_old * (sp / p_old[0])        # proportional scaling to sp
        W = _build_interp_matrix(p_old, p_new)
        self.cx.p[0:n] = p_new
        x0 = self.apriori.x0
        x0[0:n]     = W @ x0[0:n]              # T
        x0[n:2*n]   = W @ x0[n:2*n]            # log(q)
        # x0[2n:3n] CO2 — constant, no regrid needed
        x0[3*n:4*n] = W @ x0[3*n:4*n]          # O3

        self.cx.pressure_grid = self.cx.p[0:n]
        self.cx.surfacePressure_mb = sp          # actual surface pressure (NOT profile bottom)
        self.cx.observationPressure_mb = self.cx.pressure_grid[-1]
        L.log('OBS ' + str(obs) + ': Surface   Pressure = '+
              repr(self.cx.surfacePressure_mb), 4, False)
        L.log('OBS ' + str(obs) + ': Satellite Pressure = '+
              repr(self.cx.observationPressure_mb), 4, False)

        # Load apriori covariance.
        # Sa regridding is omitted: the pressure shift is ~3 hPa (W ≈ I),
        # so the effect on covariances is negligible.  The critical fix is
        # the profile and surface-pressure regridding applied above.
        [self.apriori.Sa, self.apriori.SaInv] = apriori.covariance_matrix(obs)

        # Assign values for the state vector
        xhat = np.copy(self.apriori.x0)

        self.cx.emiss = emiss
        fm = ForwardModel(self.cx, debugger = self.debugger )
        self.fm = fm

        # Fix Q2m at FG surface WV to decouple NearSurface from the state.
        # Without this, RTTOV perturbs both the surface profile level AND Q2m
        # when computing K, inflating the surface WV Jacobian by ~2.5x.
        _n = self.cx.xdim[0]
        _Md, _Mw = 28.966, 18.016
        _fg_q_kgkg = np.exp(float(x0[_n]))   # surface log(q) → kg/kg (index n = surface in surface-first layout)
        fm.model._nearsurface_q2m_ppmv = float(_fg_q_kgkg * (_Md / _Mw) * 1e6)

        ems = fg.xdim[0]+fg.xdim[1]+fg.xdim[2]+fg.xdim[3]+fg.xdim[4]
        eme = fg.xdim[0]+fg.xdim[1]+fg.xdim[2]+fg.xdim[3]+fg.xdim[4]+fg.xdim[5]

        # Selection indexes for variables
        jj = self.cx.state_var_indx

        # Self.state.xxxxx has only the varaibles which will be updated
        # also referred to as reduced or selected variables
        # Starting from October 2014 the input files
        # (apriori.nc, fov.nc, and observationError.nc)
        # store only the selected variables.
        # This was done to reduce the size of the input files.
        self.state.Sa_ret = self.apriori.Sa
        self.state.SaInv_ret = self.apriori.SaInv
        self.state.xa = self.apriori.xa[jj]

        nlev = self.cx.xdim[0]
        self._setup_reduced_space(nlev)
        converge = self.cx.MFRC * self.SaInv_r.shape[0]          # d^2 << n, n = retrieved elements
        L.log('OBS ' + str(obs) + ': d2 threshold = ' + repr(converge), 4, False)
        fix_gamma = (self.cx.retrievalFixGammaZero != 0)
        if fix_gamma:
            self.gamma = 0.0
        n_fm = 0

        # Trial points of the LM loop only need the cost: with a model that can skip its Jacobians
        # (HELIOS-RT: compute_jacobians), trial points are radiance-only calls and the Jacobian is computed
        # only at accepted points. AMETHYST_LM_RADONLY_TRIAL=0 restores one Jacobian call per evaluation.
        rad_trial = (hasattr(fm.model, 'compute_jacobians') and not fix_gamma
                     and os.environ.get('AMETHYST_LM_RADONLY_TRIAL', '1') != '0')

        def evaluate(x_full, jac=True):
            """forward model at x_full -> (y-F, K selected, J, mspo); jac=False: radiances only, K = None"""
            nonlocal n_fm
            try:
                [self.cx.sfgrd, self.cx.emrf] = emiss.get(obs, x_full[ems:eme])
            except FloatingPointError:
                raise NotConvergentIteration("Can not get emissivity: overflow!")
            if jac:
                fm.compute_forward(x_full)
            else:
                fm.model.compute_jacobians = False
                try:
                    fm.compute_forward(x_full)
                finally:
                    fm.model.compute_jacobians = True
            n_fm += 1
            ymy = fm.compute_residuals()
            K = fm.K[:, jj] if jac else None
            J, mspo = self.compute_cost(ymy, x_full[jj])
            if not np.isfinite(J):
                raise NotConvergentIteration("Non-finite cost")
            return ymy, K, J, mspo

        # current (accepted) state and its forward model; a model with per-FOV state (HELIOS-RT fixed CFC OD) is told
        # that a new FOV starts: its first call is the first guess
        begin_fov = getattr(fm.model, 'begin_fov', None)
        if begin_fov is not None:
            begin_fov()
        x_cur = np.copy(xhat)
        ymy_cur, K_cur, J_cur, self.mspo = evaluate(x_cur)
        self.state.fgresiduals = ymy_cur
        n_acc = 0
        system = None                     # (K'Se^-1 K, g) of the current state
        while True:
            if system is None:
                system = self.lm_system(K_cur, ymy_cur, x_cur[jj])
                # convergence test on the current accepted state: Gauss-Newton step and (5.29)
                step_gn, sr_gn = self.solve_step(system[0], system[1], 0.0)
                d2 = float(sr_gn @ system[1])                    # = s' (K'Se^-1 K + Sa^-1) s
                L.log('OBS ' + str(obs) + ': it ' + repr(n_acc) + ' J ' + repr(J_cur) + ' mspo ' + repr(self.mspo)
                      + ' gamma ' + repr(self.gamma) + ' d2 ' + repr(d2), 4, False)
                if _TRACE:
                    print(f"LMTRACE obs {obs} fm {n_fm} acc {n_acc} J {J_cur:.4f} mspo {self.mspo:.4f} gamma {self.gamma:.4g} d2 {d2:.4g} thr {converge:.4g}", flush=True)
                if d2 < converge:
                    # final Gauss-Newton step (gamma = 0), kept only if J does not increase
                    x_fin = np.copy(x_cur)
                    x_fin[jj] = x_cur[jj] + self.limit_step(step_gn)[0]
                    ymy_f, K_f, J_f, mspo_f = evaluate(x_fin, jac=not rad_trial)
                    if J_f <= J_cur:
                        if K_f is None:                                   # Jacobian at the accepted point
                            ymy_f, K_f, J_f, mspo_f = evaluate(x_fin)
                        x_cur, ymy_cur, K_cur, J_cur, self.mspo = x_fin, ymy_f, K_f, J_f, mspo_f
                    else:
                        ymy_cur, K_cur, J_cur, self.mspo = evaluate(x_cur)   # rare: restore fm at x_cur
                    L.log('**** OBS ' + str(obs) + ' CONVERGED!!! ****', 4, False)
                    break
            if _FDCHECK and n_acc == int(os.environ.get('AMETHYST_LM_FDCHECK')) and system is not None and not getattr(self, '_fd_done', False):
                self._fd_done = True
                nlev_ = self.cx.xdim[0]
                jsel = np.asarray(jj)
                blocks = {'T': (jsel < nlev_), 'logq': (jsel >= nlev_) & (jsel < 2*nlev_), 'CO2': (jsel >= 2*nlev_) & (jsel < 3*nlev_),
                          'O3': (jsel >= 3*nlev_) & (jsel < 4*nlev_), 'skT': (jsel == 4*nlev_), 'emis': (jsel > 4*nlev_)}
                step_gn, _ = self.solve_step(system[0], system[1], 0.0)
                Kc = np.copy(K_cur); y0 = np.copy(ymy_cur)
                for name, msk in blocks.items():
                    if not msk.any():
                        continue
                    sb = np.where(msk, step_gn, 0.0)
                    for eps in (1.0, 0.1):
                        xt = np.copy(x_cur); xt[jj] = x_cur[jj] + eps * sb
                        ymy_e = evaluate(xt)[0]
                        dF = y0 - ymy_e                     # F(x+e s) - F(x)
                        lin = Kc @ (eps * sb)
                        rel = np.linalg.norm(dF - lin) / max(np.linalg.norm(lin), 1e-30)
                        g_act = float(-(dF) @ self.inv_obs_err_dot(y0))   # ~ change of chi2y/2 along e s (actual)
                        g_lin = float(-(lin) @ self.inv_obs_err_dot(y0))
                        print(f"FDCHECK obs {obs} {name:5s} eps {eps:4.2f} |s| {np.max(np.abs(sb)):.3g} rel_err {rel:.3g} "
                              f"grad_act {g_act:.4g} grad_lin {g_lin:.4g} corr {np.corrcoef(dF, lin)[0,1]:.4f}", flush=True)
                evaluate(x_cur)
            if n_fm >= self.cx.Iteration_limit:
                raise NotConvergentIteration("Limit of forward model calls reached for OBS " + str(obs))
            step, _ = self.solve_step(system[0], system[1], self.gamma)
            step, scale = self.limit_step(step)
            x_try = np.copy(x_cur)
            x_try[jj] = x_cur[jj] + step
            ymy_t, K_t, J_t, mspo_t = evaluate(x_try, jac=not rad_trial)
            if fix_gamma or J_t < J_cur:
                if K_t is None:                                           # Jacobian at the accepted point
                    ymy_t, K_t, J_t, mspo_t = evaluate(x_try)
                x_cur, ymy_cur, K_cur, J_cur, self.mspo = x_try, ymy_t, K_t, J_t, mspo_t
                system = None
                n_acc += 1
                if not fix_gamma:
                    self.gamma = self.gamma / self.cx.MLGDF
            else:
                self.gamma = self.gamma * self.cx.MLGIF
                L.log('OBS ' + str(obs) + ': step rejected, J ' + repr(J_t) + ' > ' + repr(J_cur), 4, False)
                if _TRACE:
                    print(f"LMTRACE obs {obs} fm {n_fm} rejected J_try {J_t:.4f} gamma-> {self.gamma:.4g} scale {scale:.3g}", flush=True)

        # solution: fm holds the forward model at x_cur
        self.yobs_minus_yhat = ymy_cur
        self.state.yobs_minus_yhat = ymy_cur
        self.state.xhat = x_cur[jj]
        self.state.d2 = d2
        self.state.cost = J_cur
        self.state.n_iter = n_acc
        self.state.n_fm = n_fm
        fm.K = K_cur
        self.fm.K = K_cur
        self.state.fm = fm

        #PaoloA 14112018
        #self.state.jacobian = self.fm.K
        self.state.jacobian = fm.K
        target_length = 249
        axis = 1 
        pad_size = target_length - fm.K.shape[axis]
        axis_nb = len(fm.K.shape)
        
        if pad_size >=  0:
            npad = [(0, 0) for x in range(axis_nb)]
            npad[axis] = (0, pad_size)
            self.state.jacobian = np.pad(fm.K, pad_width=npad, mode='constant', constant_values=0)
        else:
            self.state.jacobian = self.fm.K 

        #PaoloA 12112018
        self.state.residuals = self.state.yobs_minus_yhat

        return(self.state)
