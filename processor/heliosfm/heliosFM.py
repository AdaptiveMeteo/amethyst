#!/usr/bin/env python

"""
HELIOS-RT forward model adapter (AMETHYST 2.0).

Implements the compute(indata, outdata) protocol of ossFM / rttovFM so that
ForwardModel.py can use HELIOS-RT transparently.  HELIOS-RT is taken from a
delivered, MANIFEST-checked bundle (2.0-b3 or later: jacobian_fast at every view angle), used as
it is: the code, networks, node sets and node -> channel maps of the bundle,
the direct instrument operator, the fast (structured) node Jacobians.

indata convention (set by ForwardModel.py, profiles top-first):
    temp     [nlev]        temperature, K
    h2o      [nlev]        water vapour, kg/kg
    o3       [nlev]        ozone, kg/kg
    co2      [1 or nlev]   CO2, kg/kg
    pressure [nlev]        pressure, hPa
    tskin    scalar        skin temperature, K
    sfgrd    [nsfgrd]      emissivity grid wavenumbers, cm-1
    emrf     [nsfgrd, 2]   emissivity (column 0 used)
    obsang   scalar        view angle, degrees (see angle_type)
    lat      scalar        latitude, degrees
    extra_gases (optional) {gas: (values top-first, unit)} for absorbers whose source
                           is 'input' in the YAML (default: the YAML's model/constant)
    emis_model (optional)  AMETHYST emissivity_model (SEwn, SEMF, SEvalues):
                           when given, the emissivity-coefficient Jacobians
                           are assembled exactly on the HELIOS-RT nodes.

outdata keys filled (ossFM layout):
    y          [nchan]            radiances, mW m-2 sr-1 (cm-1)-1
    xkt        [4*nlev+2, nchan]  Jacobians (T | SKT | psf | WV | CO2 | O3),
                                  per K and per kg/kg (ForwardModel applies
                                  the log chain rule for WV and O3)
    paxkemrf   [2, nchan]         dR/d(emissivity), spectrally uniform change
    xkemis_coef [nchan, ncoef]    exact dR/d(emissivity coefficient), only
                                  with indata['emis_model']
    timing     dict               seconds of the last call

torch and the bundle are loaded lazily, in the process that runs the first
compute(): AMETHYST forks its workers after building the model, and torch
must not be initialised before a fork.
"""

import os
import tempfile
import sys
import time
from pathlib import Path

import numpy as np

MD, MW, MC, MO = 28.966, 18.016, 44.01, 48.0
ORDER = ("lw", "mw", "sw")
WRT_ALL = ("temperature", "H2O", "O3", "CO2", "skin_temperature", "surface_emissivity")


class heliosFM(object):
    """HELIOS-RT bundle wrapper with the ossFM compute() interface."""

    def __init__(self, bundle_dir, config_yaml, instrument="IASI", wrt=WRT_ALL,
                 jac_workers=8, torch_threads=4, angle_type="zenith", emis_dv=0.5, extra_input_gases=(),
                 cross_sections=None, cfc_fixed=False, hno3_fixed=False, hno3_climatology=None, hno3_xsdir=None):
        """
        bundle_dir  : HELIOS-RT bundle directory, used read-only (a working copy, never the delivered one)
        config_yaml : AMETHYST run YAML for HELIOS-RT (ancillary/forward_model/helios_rt, may use @BUNDLE@); supplies the model atmosphere, the
                      gases not given by AMETHYST and the run options.  Profile, surface,
                      geometry, instruments and Jacobians are overridden here.
        instrument  : one instrument of the bundle (IASI, CRIS, CRIS_UNAPOD)
        wrt         : Jacobian variables (subset of WRT_ALL); the others are left zero
        jac_workers : LBLATM worker processes of the fast Jacobians (per AMETHYST worker)
        torch_threads: torch intra-op threads per AMETHYST worker
        angle_type  : 'zenith' (local zenith angle at the surface) | 'satellite' (scan angle)
        emis_dv     : spacing [cm-1] of the uniform emissivity table handed to HELIOS-RT
        extra_input_gases: gases (e.g. CH4, N2O) taken from indata['extra_gases'] instead of the YAML source
        cross_sections: {CCL4, F11, F12: ppmv} constant CFC amounts (None: the YAML's, default = the bundle's)
        cfc_fixed   : True: the CFC (cross-section) optical depth of each FOV is computed once, at the profile of the
                      first call after begin_fov() (the first guess), and held fixed in every later call of that FOV
                      (radiances and Jacobians); the error of the fixed value belongs in Se with the amount uncertainty.
                      False: computed at every call (exact).
        hno3_fixed  : True: add HNO3 (not in the bundle: no network, no cross-section) as a fixed optical depth per FOV,
                      computed like the fixed CFC OD at the first call after begin_fov() (hno3_xs.py: LBLRTM's HNO3
                      cross-sections, fixed climatology, HELIOS-RT's own layering and view angle) and added to every
                      band's non-line OD in every later call of that FOV (radiances and Jacobians). False: no HNO3.
        hno3_climatology, hno3_xsdir: climatology file (hPa, ppmv) and LBLRTM cross-section directory (FSCDXS + xs/);
                      None: the hno3_xs defaults (OSS v3 climatology, lblrtm_bundle_rad_dvfix/cross-sections).

        The bands computed are the YAML's run.bands; the channels (cwvn, y, xkt) are those of the listed bands,
        in the order lw, mw, sw. Leaving out sw keeps the channel numbers of lw and mw.
        """
        self.bundle = Path(bundle_dir).resolve()
        self.config_yaml = Path(config_yaml).resolve()
        self.instrument = instrument
        self.wrt = tuple(w for w in WRT_ALL if w in wrt)
        self.jac_workers = int(jac_workers)
        self.torch_threads = int(torch_threads)
        self.angle_type = angle_type
        self.emis_dv = float(emis_dv)
        self.extra_input_gases = tuple(g.upper() for g in extra_input_gases)
        self.cross_sections = dict(cross_sections) if cross_sections else None
        import yaml
        bands = [b.lower() for b in yaml.safe_load(self.config_yaml.read_text().replace("@BUNDLE@", str(self.bundle)))["run"]["bands"]]
        self.bands = tuple(b for b in ORDER if b in bands)
        if self.bands != ORDER[:len(self.bands)] or len(bands) != len(self.bands):
            raise ValueError(f"heliosFM: run.bands {bands}: only leading bands of {ORDER} keep the channel numbers")
        # channel wavenumbers from the bundle operators (no torch needed)
        self.cwvn = np.concatenate([np.load(self.bundle / "aux" / b / f"inst_{instrument}.npz")["ch"]
                                    for b in self.bands]).astype(np.float64)
        self.nchan = self.cwvn.size
        self._M = None
        self.timing = {}
        self.wants_emis_model = True      # ForwardModel passes indata['emis_model']
        self.compute_jacobians = True     # False: radiances only (xkt, paxkemrf zero)
        self.cfc_fixed = bool(cfc_fixed)
        self._cfc_pending = False         # begin_fov() -> the next call computes the fixed CFC optical depth
        self._cfc_od = None               # {band: (L, K) CFC optical depth of the current FOV on the band's nodes}
        self.cfc_stats = {"fixed_calls": 0, "exact_calls": 0}
        self.hno3_fixed = bool(hno3_fixed)
        self.hno3_climatology, self.hno3_xsdir = hno3_climatology, hno3_xsdir
        self._hno3 = None                 # hno3_xs.HNO3 of this process's model
        self._hno3_pending = False
        self._hno3_od = None              # {band: (L, K) HNO3 optical depth of the current FOV on the band's nodes}

    def begin_fov(self):
        """a new FOV starts (amethyst_code_main.invert): with cfc_fixed the next call sets its CFC optical depth."""
        if self.cfc_fixed:
            self._cfc_pending = True
            self._cfc_od = None
        if self.hno3_fixed:
            self._hno3_pending = True
            self._hno3_od = None

    # ------------------------------------------------------------------
    def _init_model(self):
        os.environ["HELIOS_NODE_ROOT"] = str(self.bundle / "data" / "nodes")
        os.environ["HELIOS_XSDIR"] = str(self.bundle / "data" / "xs")
        code = str(self.bundle / "code" / "lblrtm_permol")
        if code not in sys.path:
            sys.path.insert(0, code)
        import torch
        torch.set_num_threads(self.torch_threads)
        # the bundle is used read-only: no __pycache__ in it, here (networks are imported later) and in the
        # spawned LBLATM workers (they inherit the environment)
        sys.dont_write_bytecode = True
        os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
        import helios_config as HC
        import helios_rt as R
        import helios_jac_fast as JF
        self._torch, self._HC, self._R, self._JF = torch, HC, R, JF

        # resolve @BUNDLE@ in a private temporary file: nothing is written into the bundle or the AMETHYST tree
        txt = self.config_yaml.read_text().replace("@BUNDLE@", str(self.bundle))
        with tempfile.TemporaryDirectory(prefix="amethyst_heliosrt_") as tmp:
            res = Path(tmp) / (self.config_yaml.stem + ".resolved.yaml")
            res.write_text(txt)
            cfg = HC.load(str(res), validate=False)
        cfg["output"]["instruments"] = [self.instrument]
        cfg["output"]["instrument_mode"] = "direct"
        cfg["output"]["operator"] = "production"
        cfg["geometry"]["angle_type"] = self.angle_type
        cfg["jacobians"]["enabled"] = True
        cfg["jacobians"]["gas_units"] = "log"
        # the gases AMETHYST supplies; the others keep the source given in the YAML
        for g in ("H2O", "CO2", "O3") + self.extra_input_gases:
            cfg["atmosphere"]["gases"][g] = "input"
        if self.cross_sections:
            cfg["atmosphere"]["cross_sections"] = self.cross_sections
        self._cfg = cfg
        self._M = R.HeliosRT(cfg)
        if self.cfc_fixed or self.hno3_fixed:
            # the bundle stays as delivered: each band's non-line OD (continuum + CFC cross-sections) is wrapped on this
            # process's model object only; with a fixed CFC OD the bundle runs without CFC amounts and the OD is added;
            # a fixed HNO3 OD is added on top
            for b, B in self._M.FW.bands.items():
                B.nonline = self._fixed_cfc_nonline(b, B.nonline)
        if self.hno3_fixed:
            from heliosfm import hno3_xs as HX
            kw = {k: v for k, v in (("clim_file", self.hno3_climatology), ("xsdir", self.hno3_xsdir)) if v}
            self._hno3 = HX.HNO3(self._M, **kw)
        ch = self._M.ops.inst
        wn = np.concatenate([ch[b, self.instrument]["ch"] for b in self._M.ops.bands])
        if wn.size != self.nchan or np.max(np.abs(wn - self.cwvn)) > 1e-9:
            raise RuntimeError("heliosFM: channel list of the operators differs from the aux files")

    @staticmethod
    def _no_cfc(lay):
        lay = dict(lay)
        lay["xamnt_np"] = np.zeros_like(np.asarray(lay["xamnt_np"], float))
        return lay

    def _fixed_cfc_nonline(self, band, nonline):
        """BandFast.nonline(lay) with the FOV's fixed CFC OD: nonline(lay without CFC amounts) + fixed OD, tiled over the
        stacked copies of the Jacobian pass (E73: Q identical copies of the L layers, one after the other). Exact
        nonline while no fixed OD is set or if the layer count does not fit."""
        def tile(X, N):
            L = int(X.shape[0])
            return X if N == L else X.repeat(N // L, 1)

        def f(lay):
            N = int(lay["dv"].shape[0])
            C = None if self._cfc_od is None else self._cfc_od.get(band)
            Hn = None if self._hno3_od is None else self._hno3_od.get(band)
            if Hn is not None and N % int(Hn.shape[0]) != 0:
                raise RuntimeError(f"heliosFM: HNO3 OD has {Hn.shape[0]} layers, the call {N}")
            if C is not None and N % int(C.shape[0]) == 0:
                self.cfc_stats["fixed_calls"] += 1
                out = nonline(self._no_cfc(lay)) + tile(C, N)
            else:
                if self.cfc_fixed:
                    self.cfc_stats["exact_calls"] += 1
                out = nonline(lay)
            return out if Hn is None else out + tile(Hn, N)
        f.__wrapped__ = nonline
        return f

    def _set_fixed_cfc(self, prof, ang):
        """the CFC OD of every band at prof: nonline(with CFCs) - nonline(without), on the layers forward() builds."""
        torch, R, M = self._torch, self._R, self._M
        od = {}
        with torch.no_grad():
            for b, B in M.FW.bands.items():
                atm = M.layers(prof) if ang == 0.0 else M.layers(prof, b, ang)
                lay = R.layer_inputs_t(atm, b, M.dev)
                nl = B.nonline.__wrapped__
                od[b] = (nl(lay) - nl(self._no_cfc(lay))).detach()
        self._cfc_od = od

    def close(self):
        """shut down this process's Jacobian worker pool (helios_jac_fast.shutdown_pool: non-daemonic spawn processes).
        A forked AMETHYST worker that exits without calling this hangs joining them (atexit does not run in a
        multiprocessing child), so amethyst_processor.invert_worker calls it explicitly."""
        JF = getattr(self, "_JF", None)
        if JF is not None:
            JF.shutdown_pool()

    # ------------------------------------------------------------------
    def _profile(self, indata):
        """AMETHYST indata -> HELIOS-RT profile dict (as helios_config.profiles builds it)."""
        HC = self._HC
        cfg = self._cfg
        p = np.asarray(indata["pressure"], np.float64).ravel()[::-1].copy()     # surface first
        t = np.asarray(indata["temp"], np.float64).ravel()[::-1].copy()
        q = np.asarray(indata["h2o"], np.float64).ravel()[::-1].copy()        # kg/kg
        o3 = np.asarray(indata["o3"], np.float64).ravel()[::-1].copy()        # kg/kg
        co2 = np.asarray(indata["co2"], np.float64).ravel()[::-1].copy()      # kg/kg
        if co2.size == 1:
            co2 = np.full(p.size, co2[0])
        for name, a in (("temperature", t), ("h2o", q), ("o3", o3), ("co2", co2)):
            if not np.all(np.isfinite(a)) or (name != "temperature" and np.any(a <= 0.0)):
                raise FloatingPointError(f"heliosFM: non-finite or non-positive {name}")
        gin = {"H2O": (q * 1e3, "g/kg"),
               "O3": (o3 * (MD / MO) * 1e6, "ppmv"),
               "CO2": (co2 * (MD / MC) * 1e6, "ppmv")}
        for g, (v, u) in (indata.get("extra_gases") or {}).items():       # optional {gas: (values top-first, unit)}
            gin[g.upper()] = (np.asarray(v, np.float64).ravel()[::-1].copy(), u)
        gases = HC._apply_gas_sources(cfg, p, gin)
        p2, t2, gases = HC._cut_and_extend(p, t, gases, cfg)
        prof = dict(p=p2, t=t2, z0=float(cfg["input"]["surface_altitude_km"]), gases=gases, xs=HC._xs(cfg),
                    model=HC._model_no(cfg), latitude=float(np.asarray(indata["lat"]).ravel()[0]))
        prof["tskin"] = float(np.asarray(indata["tskin"]).ravel()[0])
        # emissivity: AMETHYST table -> uniform table (the production surface reader takes v1, dv from it)
        sfgrd = np.asarray(indata["sfgrd"], np.float64).ravel()
        emis = np.asarray(indata["emrf"], np.float64)[:, 0]
        wn = np.arange(600.0, 2810.0 + 0.5 * self.emis_dv, self.emis_dv)
        prof["emis"] = (wn, np.interp(wn, sfgrd, emis, left=emis[0], right=emis[-1]))
        return prof, p.size

    # ------------------------------------------------------------------
    def compute(self, indata, outdata, dbg=False):
        """Radiances and Jacobians of one profile; fills outdata."""
        if self._M is None:
            self._init_model()
        torch, R, JF, M = self._torch, self._R, self._JF, self._M
        t0 = time.perf_counter()
        prof, nlev = self._profile(indata)
        ang = float(np.asarray(indata["obsang"]).ravel()[0])
        if self._cfc_pending:
            self._set_fixed_cfc(prof, ang)
            self._cfc_pending = False
        if self._hno3_pending:
            self._hno3_od = {b: torch.as_tensor(v, dtype=torch.float64, device=M.dev) for b, v in self._hno3.od(prof, ang).items()}
            self._hno3_pending = False
        tm = {}
        if not self.compute_jacobians:
            with torch.no_grad():
                o = M.forward(prof, angle=ang)
            outdata["y"] = o["instrument"][self.instrument].cpu().numpy()
            outdata["xkt"] = np.zeros((4 * nlev + 2, self.nchan), np.float64)
            outdata["paxkemrf"] = np.zeros((2, self.nchan), np.float64)
            outdata.pop("xkemis_coef", None)
            tm["compute_s"] = time.perf_counter() - t0
            self.timing = tm
            outdata["timing"] = tm
            return
        J, rad = JF.jacobian_fast(M, prof, wrt=self.wrt, gas_units="log", workers=self.jac_workers, timing=tm,
                                  angle=ang)                  # bundle >= 2.0-b3: every view angle
        ins = self.instrument
        with torch.no_grad():
            y = M.ops.channels({b: torch.as_tensor(rad[b]) for b in M.ops.bands})[ins][1].cpu().numpy()
        # emissivity coefficients: dR_k/de_k on the nodes x de(nu_k)/dc_i, then the node -> channel map
        em = indata.get("emis_model")
        if em is not None and "surface_emissivity" in self.wrt:
            SEwn = np.asarray(em.SEwn, np.float64)
            SEMF = np.asarray(em.SEMF, np.float64)
            SEv = np.asarray(em.SEvalues, np.float64)
            for i in range(SEMF.shape[0]):
                J[f"_emc{i}"] = {}
            for b in M.ops.bands:
                wn_n = np.asarray(M.FW.bands[b].ns.wn, np.float64)
                e_n = np.interp(wn_n, SEwn, SEv, left=0.999, right=0.999)
                for i in range(SEMF.shape[0]):
                    with np.errstate(under="ignore"):         # opaque nodes: dR/de ~ 0
                        J[f"_emc{i}"][b] = (J["surface_emissivity"][b]
                                            * np.interp(wn_n, SEwn, SEMF[i], left=0.0, right=0.0) * e_n * (1.0 - e_n))
        CJ = M.channel_jacobian(J)

        n = nlev
        xkt = np.zeros((4 * n + 2, self.nchan), np.float64)
        # profile Jacobians: HELIOS-RT levels surface first (input levels first, model levels above the top after
        # them) -> AMETHYST top-first rows; per ln(amount) -> per kg/kg
        q = np.asarray(indata["h2o"], np.float64).ravel()
        o3 = np.asarray(indata["o3"], np.float64).ravel()
        co2 = np.asarray(indata["co2"], np.float64).ravel()
        if co2.size == 1:
            co2 = np.full(n, co2[0])
        lev = lambda var: CJ[var][ins][:n][::-1]                                       # noqa: E731
        if "temperature" in CJ:
            xkt[0:n] = lev("temperature")
        if "skin_temperature" in CJ:
            xkt[n] = CJ["skin_temperature"][ins]
        if "H2O" in CJ:
            xkt[n + 2:2 * n + 2] = lev("H2O") / q[:, None]
        if "CO2" in CJ:
            xkt[2 * n + 2:3 * n + 2] = lev("CO2") / co2[:, None]
        if "O3" in CJ:
            xkt[3 * n + 2:4 * n + 2] = lev("O3") / o3[:, None]

        outdata["y"] = y
        outdata["xkt"] = xkt
        outdata["paxkemrf"] = np.zeros((2, self.nchan), np.float64)
        if "surface_emissivity" in CJ:
            outdata["paxkemrf"][0] = CJ["surface_emissivity"][ins]
        if em is not None and "surface_emissivity" in self.wrt:
            outdata["xkemis_coef"] = np.stack([CJ[f"_emc{i}"][ins] for i in range(SEMF.shape[0])], 1)
        else:
            outdata.pop("xkemis_coef", None)
        if "xkemrf" not in outdata:
            outdata["xkemrf"] = np.zeros((1, self.nchan, 2), np.float64)
        tm["compute_s"] = time.perf_counter() - t0
        self.timing = tm
        outdata["timing"] = tm
