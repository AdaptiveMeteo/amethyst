#!/usr/bin/env python

"""
AMETHYST Configuration File — CrIS (FSR) with HELIOS-RT forward model (AMETHYST 2.0)

Working directory: $AMETHYST_WRKDIR (default /dev/shm/amethyst_helios_cris): fov.nc, fg.nc, apriori.nc
Test data:         /mnt/galaxy/amethyst/iasi/20201120_062454/mirto/ (Hawaii, night, 692 FOVs)
"""

__author__ = 'Paolo Antonelli'
__copyright__ = "Copyright 2024, Adaptive Meteo S.r.l."

import os

AMETHYST_PATH = os.path.dirname(os.path.realpath(__file__))
# HELIOS-RT 2.0-b3 bundle (iasi_cris): a working copy of the delivered bundle
# (/mnt/miwa/ann/helios_bundle/deliver_b3/helios_rt_iasi_cris, MANIFEST.md5 checked);
# used read-only; needs torch: run the processor from the ann env.
HELIOS_BUNDLE = os.environ.get("AMETHYST_HELIOS_BUNDLE", "/mnt/miwa/ann/amethyst_helios/helios_rt_iasi_cris_b3")

### COMMON
common_vars = {
                  "instrument" : "cris",
                  "fm_version" : 3,      # ignored for HELIOS-RT, kept for compatibility
                  "levels"     : 101,
                  "wrfdir"     : "/mnt/miwa/ann/amethyst/test_data/wrf",
                  "wrkdir"     : os.environ.get("AMETHYST_WRKDIR", "/dev/shm/amethyst_helios_cris"),

                  # Arctic
                  "geobox"     : { "lonmin" : -180.0,
                                   "lonmax" :  180.0,
                                   "latmin" :  70.0,
                                   "latmax" :  90.0},
             }

#### PRE-PROCESSOR  (unchanged from OSS config)
preprocessor_vars = {
                  "basedir"          : "/mnt/miwa/ann/amethyst/test_data",
                  "iasidir"          : "/mnt/miwa/ann/amethyst/test_data/iasi/20220808_134754",
                  "gcrso"            : "/mnt/miwa/ann/amethyst/test_data/cris/20220820_104410/GCRSO_j01_d20220820_t1046239_e1058057_b24631_c20221011034338465526_cspp_dev.h5",
                  "scris"            : "/mnt/miwa/ann/amethyst/test_data/cris/20220820_104410/SCRIF_j01_d20220820_t1046239_e1058057_b24631_c20221011034338607949_cspp_dev.h5",
                  "l1dir"            : "/mnt/miwa/ann/amethyst/test_data/iasi/",
                  "static_apriori"   : AMETHYST_PATH + "/ancillary/atmosphere/arctic_apriori.nc",
                  "iasi_cmt"         : 5,
                  "cris_cmt"         : .95,
                  "first_guess"      : {
                                          "top_pressure"             : 0.005,
                                          "bottom_pressure"          : 1000,
                                          "surface_pressure"         : 1013,
                                          "min_water_vapor"          : 0.003,
                                          "p_min_water_vapor"        : 45,
                                          "water_vapor_smooth_after" : 60
                                        },
                  "climatology"      : {
                                          "h2o"         : AMETHYST_PATH + "/ancillary/atmosphere/h2o_climatology.nc",
                                          "temperature" : AMETHYST_PATH + "/ancillary/atmosphere/temperature_climatology.nc",
                                          "o3"          : AMETHYST_PATH + "/ancillary/atmosphere/o3_climatology.nc"
                                       }
                  }
preprocessor_vars["bindir"] = preprocessor_vars["basedir"] + "/bin",
preprocessor_vars["logdir"] = preprocessor_vars["basedir"] + "/log/mirto"
preprocessor_vars["rundir"] = {
                                "cris" : preprocessor_vars["basedir"] + "/run_cris",
                                "iasi" : preprocessor_vars["basedir"] + "/run_iasi"
                                }

#### PROCESSOR
processor_vars = {
                # Instrument
                "instrument"      : common_vars["instrument"],
                "noise_file"      : os.environ.get("AMETHYST_NOISE_FILE", AMETHYST_PATH + "/ancillary/instrument/cris_obserr.nc"),
                # AMETHYST_CHAN_LIST: other channel list (1-based), then also used for the transformed retrieval
                "instr_chan_list" : os.environ.get("AMETHYST_CHAN_LIST", AMETHYST_PATH + "/ancillary/instrument/cris_FSR_chList.dat"),

                # Forward model — HELIOS-RT
                "fm_engine"            : "helios",
                "helios_bundle_dir"    : HELIOS_BUNDLE,
                # AMETHYST's own HELIOS-RT run YAML (the bundle stays as delivered); device: cuda
                # (helios_rt/iasi.yaml = the same on the CPU). Per process 5.4 GB of GPU memory: at most
                # 4 AMETHYST processes on the 24 GB jeeg RTX 4090. Measured 2026-12-11 (devel_record): run with -p 2
                # (12 LBLATM workers + 4 threads each, ~1 profile/s off nadir); -p 4 with 6 + 4 only helps near nadir.
                "helios_config_yaml"   : os.environ.get("AMETHYST_HELIOS_YAML", AMETHYST_PATH + "/ancillary/forward_model/helios_rt/cris_gpu.yaml"),
                # CRIS = Hamming apodized, CRIS_UNAPOD = unapodized (SDR radiances as read by the AMETHYST preprocessor)
                "helios_instrument"    : os.environ.get("AMETHYST_HELIOS_INSTRUMENT", "CRIS_UNAPOD"),
                # per AMETHYST process: LBLATM Jacobian processes (CPU; off nadir ~18 CPU-s per Jacobian) and torch
                # threads; keep processes x (jac_workers + threads) within the CPU count (jeeg 32)
                "helios_jac_workers"   : 12,
                "helios_torch_threads" : 4,
                # FOV_angle convention: zenith (at the surface) | satellite (scan angle)
                "helios_angle_type"    : "zenith",
                # CFC optical depth fixed per FOV at the first guess (heliosFM cfc_fixed); its error goes in Se with the amount uncertainty
                "helios_cfc_fixed"     : os.environ.get("AMETHYST_HELIOS_CFC_FIXED", "1") == "1",   # on since 2026-12-21 (Hawaii CrIS test)
                # HNO3 (HELIOS-RT >= 2.0-b4, fixed climatology from node tables): None = the YAML's (off), "off" | "climatology"
                "helios_hno3_mode"     : os.environ.get("AMETHYST_HELIOS_HNO3") or None,
                "helios_hno3_scale"    : float(os.environ.get("AMETHYST_HELIOS_HNO3_SCALE", "1.0")),

                # Not used by HELIOS-RT but kept for API compatibility
                "od_file"         : AMETHYST_PATH + "/ancillary/forward_model/cris_coefficients_oss_v3.nc",

                "fov_file"        : common_vars['wrkdir'] + "/fov.nc",
                "fg_file"         : common_vars['wrkdir'] + "/fg.nc",
                "apriori_file"    : common_vars['wrkdir'] + "/apriori.nc",

                # Geometry
                "observation_altitude" : {"units":"Km",   "value":100.0},
                "observation_pressure" : {"units":"hPa",  "value":0.005},

                # State Vector
                "constant_pressure"                    : {"units":"mb",   "value":1013},
                "constant_co2"                         : {"units":"ppmv", "value":float(os.environ.get("AMETHYST_CO2", 405.0))},
                "constant_co2_std"                     : {"units":"ppmv", "value":float(os.environ.get("AMETHYST_CO2_STD", 4.0))},    # prior sd (was 16 used as a variance)
                # fixed CH4 / N2O [ppmv, tropospheric value; shape of the OSS reference profile], the same in every
                # forward model; default 2022 global annual means (NOAA): CH4 1.912, N2O 0.3357
                "fixed_trace_gases"                    : {"N2O": float(os.environ.get("AMETHYST_N2O", 0.3357)),
                                                          "CH4": float(os.environ.get("AMETHYST_CH4", 1.912))},
                # constant CFC amounts, same in OSS and HELIOS-RT: AMETHYST_CFC="CCL4:76.4,F11:223.2,F12:495.6" [ppt];
                # default None = the values built into each model (OSS 100/260/500, HELIOS-RT 110.5/278.3/502.7)
                "cfc_ppmv"                             : {k.split(":")[0].upper(): float(k.split(":")[1]) * 1e-6
                                                          for k in os.environ.get("AMETHYST_CFC", "").split(",") if k} or None,
                # CH4/N2O uncertainty in Se: npz (chan, G) from utilities/scene_runs/trace_gas_error.py, Se += G G'
                "trace_gas_error_file"                 : os.environ.get("AMETHYST_TG_ERR") or None,
                "co2_scalar"                           : os.environ.get("AMETHYST_CO2_SCALAR", "1") == "1",   # CO2 retrieved as one uniform offset of the profile
                "constant_skt_std"                     : {"units":"K",    "value":3.0},
                "constant_inflation_surface_emiss_cov" : {"units":1,"value":1},
                "constant_solar_irradiance_file"       : AMETHYST_PATH + "/ancillary/atmosphere/solar_irradiances.nc",
                "eigenforland"         : 4,
                "eigenforsea"          : 3,
                "eigenfortcov"         : 9,
                "clear_outside_diag"   : False,

                # Retrieval
                "selected_state_vector_variables" : [int(v) for v in os.environ.get("AMETHYST_STATE_VARS", "-2,-1,0,1,2,3").split(",")],   # emissivity, skin T, T, H2O, CO2, O3
                "fix_gamma_zero"                  : 0,
                "noise_scaling_factor"            : 1.0,
                "chi_square_limit"                : 0.01,
                "ml_gamma"                        : 3.0,
                "ml_gamma_increase_factor"        : 5.0,
                "ml_gamma_decrease_factor"        : 2.0,
                "minimum_fraction_rate_change"    : 0.03,
                "max_iterations"                  : 80,

                # Transformed Retrieval
                "tr_chan_list"   : os.environ.get("AMETHYST_CHAN_LIST", AMETHYST_PATH + "/ancillary/instrument/cris_FSR_chList_tr.dat"),

                # Amethyst Output
                "output_file"  : "amethyst_output_cris_helios.nc",
                "output_vars"  : {
                                     "pressure"                         : True,
                                     "temperature"                      : True,
                                     "water_vapor"                      : True,
                                     "ozone"                            : True,
                                     "co2"                              : True,     # ppmv, when CO2 is retrieved
                                     "surface_temperature"              : True,
                                     "surface_emissivity_coefficients"  : True,
                                     "d2"                               : True,
                                     "da_r"                             : True,
                                     "transformed_retrievals"           : True,
                                     "sn_eigenvalues"                   : True,
                                     "assimilation_operator"            : True,
                                     "residuals"                        : True ,
                                     "fg_residuals"                     : True ,
                                     "jacobian"                         : False,
                                     "sa"                               : False,
                                     "indices"                          : False},

                # Not used by HELIOS-RT
                "oss_obslevel"   : 0
                }

### POST-PROCESSOR
postprocessor_vars = {}
