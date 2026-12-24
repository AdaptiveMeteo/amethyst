#!/usr/bin/env python

from __future__ import print_function, division

import argparse
from os import path, listdir, system
import sys
import time
import numpy as np
import importlib

# Repository root directory
ROOT_DIR = path.abspath(path.join(path.dirname(__file__), '..'))

# Get python major version
py_version = int(sys.version_info[0])

# Ensure the repo root is on sys.path so config modules (amethyst_config*.py)
# living there are importable regardless of where the script is invoked from.
if ROOT_DIR not in sys.path:
    sys.path.insert(0, ROOT_DIR)

# Pre-scan sys.argv for --config BEFORE importing any project modules,
# so that all submodules that do 'import amethyst_config' pick up the
# correct config (e.g. amethyst_config_iasi) via sys.modules.
_config_mod = 'amethyst_config'
for _i, _arg in enumerate(sys.argv):
    if _arg == '--config' and _i + 1 < len(sys.argv):
        _config_mod = sys.argv[_i + 1].removesuffix('.py')
        break
amethyst_config = importlib.import_module(_config_mod)
sys.modules['amethyst_config'] = amethyst_config  # expose as the canonical name

# If RTTOV is the FM engine, preload its NetCDF libraries BEFORE any project
# module (which would otherwise pull in the amethyst env's older libnetcdf).
# This must happen here, before the dobjects / main imports below.
if amethyst_config.processor_vars.get('fm_engine') == 'rttov':
    _rttov_lib = amethyst_config.processor_vars.get('rttov_lib_path')
    if _rttov_lib:
        import ctypes
        for _lib in ['libnetcdf.so.19', 'libnetcdff.so.7']:
            try:
                ctypes.CDLL(_rttov_lib + '/' + _lib, mode=ctypes.RTLD_GLOBAL)
            except OSError:
                pass  # library not found at that path — ignore and continue

# Parallel libraries
from multiprocessing import Process, Queue # @UnresolvedImport
if py_version > 2:
    from queue import Empty    # @UnresolvedImport @UnusedImport
else:
    from Queue import Empty    # @UnresolvedImport @Reimport
import traceback

from dobjects.Solar            import Solar
from dobjects.Hitran           import Hitran
from dobjects.SounderFOV       import FOVCount
from dobjects.ObservationError import create_obs_err
from dobjects.ObservationError import create_obs_err_tr
from main.ForwardModel         import NotConvergentIteration
from main.amethyst_code_main   import core
from main.reader               import reader_f
from main.scriba               import scriba_f, ProgressBar
import cProfile, pstats
import multiprocessing

_FM_ENGINE = amethyst_config.processor_vars.get('fm_engine', 'oss')

if _FM_ENGINE == 'rttov':
    OSS_PATH = None   # not used for RTTOV
    from processor.rttovfm.rttovFM import rttovFM
elif _FM_ENGINE == 'helios':
    OSS_PATH = None   # not used for HELIOS-RT
    from processor.heliosfm.heliosFM import heliosFM
elif amethyst_config.common_vars["fm_version"] == 2:
    OSS_PATH = path.join(ROOT_DIR, "processor", "ossfm", "v2")
    from processor.ossfm.v2.ossFM import ossFM
else:
    OSS_PATH = path.join(ROOT_DIR, "processor", "ossfm", "v3")
    from processor.ossfm.v3.ossFM import ossFM


class logger():
    def __init__(self, verbose_level, file_log=sys.stdout, file_debug = None):
        self.__verbose_level = int(verbose_level)
        self.output_str = ""
        self.__file_log = file_log
        self.file_debug = None if file_debug is None else file_debug
        if file_debug != None:
            if path.isfile(self.file_debug):
                self.log("Replaced old debug file {}".format(self.file_debug),self.__verbose_level)
                system("rm {}".format(self.file_debug))

    def log(self, txt_val, verbose_val, print_now=True, end='\n'):
        if verbose_val <= self.__verbose_level:
            self.output_str += txt_val
            self.output_str += end
        if print_now:
            print(self.output_str, end="", file=self.__file_log)
            if self.__file_log == sys.stdout:
                sys.stdout.flush()
            self.output_str = ""
            
    def debug(self, variable, dimension, label, file_debug = None, dtype='f8'):
        from netCDF4 import Dataset
        
        if self.file_debug == None and file_debug is None:
                sys.exit("Specify netcdf debug file!")

        ncfile = Dataset(self.file_debug,"a") if path.isfile(self.file_debug) \
            else Dataset(self.file_debug,"w")
            
        if 'numpy.ndarray' in repr(type(variable)):
            shape = variable.shape
            for idim,dim in enumerate(dimension):
                if dim not in list(ncfile.dimensions):
                    ncfile.createDimension(dim, variable.shape[idim])

        if label not in list(ncfile.variables):
            if dimension != 'scalar':
                v=ncfile.createVariable(label, dtype, dimension )
                v[:] = variable
            else:
                if 'scalar' not in list(ncfile.dimensions):
                    ncfile.createDimension('scalar',1)
                v=ncfile.createVariable(label, dtype, ( 'scalar',) )
                v[:]=variable
            self.log('DEBUG: Saved debug variable {} '.format(label), self.__verbose_level)
            ncfile.close()

    def close(self):
        if self.__file_log != sys.stdout and self.__file_log != sys.stderr:
            self.__file_log.close()

def read_log_file(arg_passed):
    if arg_passed == 'stderr':
        return sys.stderr
    elif arg_passed == 'stdout':
        return sys.stdout
    else:
        try:
            return open(arg_passed, 'w')
        except:
            raise ValueError('Invalid file name')

def invert_worker(*args):
    """invert_process, then release the forward model's own worker processes: HELIOS-RT keeps a pool of
    non-daemonic Jacobian processes that would block this process at exit (it joins its children)."""
    try:
        invert_process(*args)
    finally:
        close = getattr(inverter.cx.model, 'close', None)
        if close is not None:
            close()


def invert_process( nlev, proc_num, to_compute, to_write,
                   reader_is_alive, L, transformer,
                   output_vars, log_data, start_process ):

    proc_str = '{0:03d}'.format(proc_num+1)
    obs_computed_by_me = list()
    Myprofile = type('Myprofile', (object,), {})
    profile = Myprofile()
    profile.prall = None
    profile.prlinalg = None
    if VERBOSE == 5:
        profile.prall = cProfile.Profile()
    if VERBOSE == 6:
        profile.prlinalg = cProfile.Profile()

    first_time = True
    while reader_is_alive.empty() or first_time:
        first_time = False
        while not to_compute.empty():
            try:
                obs, data = to_compute.get(block=True, timeout=3)
            except:
                break
            L.log('%%%%%%%%%%%%%%%%%% PROCESSING OBS' + str(obs) +
                  ' %%%%%%%%%%%%%%%%%%', 4, print_now = False)
            obs_computed_by_me.append(obs)
            start = time.time()
            fov, fg, apriori, aemiss = data
            output = dict()
            if profile.prall is not None:
                profile.prall.enable( )
            try:
                time_invert=time.time()
                solution = inverter.invert(fov, fg, apriori, aemiss,
                                           obs, log=L, profile=profile)
                L.log('Elapsed Time in the inverter for OBS '+str(obs)+' : '+
                      repr(time.time()-time_invert)+' s', 3, print_now=False)
                time_output=time.time()
                # solution.xhat holds only the selected variables, in the order
                # T | H2O | CO2 | O3 (nlev each) | skin T | emissivity coefficients
                sel = inverter.cx.variable_selection      # [SKT, T, H2O, CO2, O3]
                xpos, blocks = 0, {}
                for name, on in zip(('temperature', 'water_vapor', 'co2', 'ozone'), sel[1:]):
                    if on:
                        blocks[name] = solution.xhat[xpos:xpos+nlev]
                        xpos += nlev
                if sel[0]:
                    blocks['surface_temperature'] = solution.xhat[xpos]
                    xpos += 1
                if output_vars["pressure"]:
                    output['pressure'] = inverter.cx.pressure_grid
                for name in ('temperature', 'water_vapor', 'co2', 'ozone', 'surface_temperature'):
                    if output_vars.get(name) and name in blocks:
                        output[name] = blocks[name]
                if 'surface_emissivity_coefficients' in output_vars:
                    output['surface_emissivity_coefficients'] = solution.xhat[xpos:]
                if 'd2' in output_vars:
                    output['d2'] = solution.d2
                    for k in ('n_iter', 'n_fm', 'cost'):
                        if hasattr(solution, k):
                            output[k] = getattr(solution, k)
                if output_vars.get('jacobian'):
                    output['jacobian'] = solution.jacobian
                if 'residuals' in output_vars:
                    output['residuals'] = solution.residuals
                #PaoloA 12112018
                if 'fg_residuals' in output_vars and output_vars['fg_residuals']:
                    output['fgresiduals'] = solution.fgresiduals
                #PaoloA
                if output_vars.get('sa') or output_vars.get('Sa'):     # config key is 'sa' (scriba); 'Sa' accepted
                    output['Sa_ret'] = solution.Sa_ret
                    output['SaInv_ret'] = solution.SaInv_ret

                L.log('Elapsed Time in the output for OBS '+str(obs)+' : '+
                      repr(time.time()-time_output)+' s', 3, print_now=False)
                # Apply retrieval transfromation
                # residulas are passed as argument to allow for
                # a second option in calculating tranformed retrievals
                time_transform=time.time()
                DA = transformer.transform_retrievals_for_DA(
                              solution.Sa_ret,
                              solution.SaInv_ret,
                              solution.xa,
                              solution.xhat,
                              solution.fm.K,
                              inverter.yobs_minus_yhat,
                              profile)
                L.log('Elapsed Time in the transform for OBS '+str(obs)+' : '+
                      repr(time.time()-time_transform)+' s', 3, print_now=False)

                #These values should be added to the output netcdf file
                if 'da_r' in output_vars:
                    output['da_r'] = DA.R #optimal number of elements to be assimilated
                if 'transformed_retrievals' in output_vars:
                    output['transformed_retrievals'] = DA.Yret_prime
                if 'sn_eigenvalues' in output_vars:
                    output['sn_eigenvalues'] = DA.Lambda
                if 'assimilation_operator' in output_vars:
                    output['assimilation_operator'] = DA.Hret_prime
                    

                L.log('Elapsed Time computing (inv + trans) OBS ' + str(obs) + ' : '+
                      repr(time.time()-start)+' s', 3, print_now=False)
            except NotConvergentIteration as exc:
                # traceback.print_exc(file=sys.stderr)
                print('%%%%%%%%%%%%%%%%%% Inversion failed for FOV in OBS'+
                      str(obs) + ' %%%%%%%%%%%%%%%%%% ' + str(exc), file=sys.stderr)
                L.log('Wasted Time computing OBS ' + str(obs) + ': '+
                      repr(time.time()-start)+' s', 3, print_now=False)
                output = None
            if profile.prall is not None:
                profile.prall.disable( )
            to_write.put([obs,output])

    # This will alert if a process for some strange reason exits from
    # the main cycle when there are others jobs to be computed.
    # This could happen, for example, if to_compute.get reach a timeout
    if not to_compute.empty():
        print('Process ' + proc_str + ' anomaly ended after ' +
              str(time.time()-start_process) + ' seconds', file=sys.stderr)
        return

    if profile.prall is not None:
        try:
            f1 = open('./profile_process'+ proc_str +'.dat', 'w+')
            ps = pstats.Stats(profile.prall, stream=f1)
            ps.strip_dirs().sort_stats('cumulative').print_stats()
            ps.strip_dirs().sort_stats('time').print_stats()
            f1.close( )
        except:
            pass
    if profile.prlinalg is not None:
        try:
            f2 = open('./linalg_profile_process' + proc_str + '.dat', 'w+')
            ps = pstats.Stats(profile.prlinalg, stream=f2)
            ps.strip_dirs().sort_stats('cumulative').print_stats()
            ps.strip_dirs().sort_stats('time').print_stats()
            f2.close()
        except:
            pass

    if len(obs_computed_by_me) < 10:
        L.log('Process ' + proc_str + ' computed the following observations:',
               3, print_now = False)
        L.log(str(obs_computed_by_me), 3, print_now=False)
    else:
        L.log('Process ' + proc_str + ' computed ' +
               str(len(obs_computed_by_me)) +
               ' observations', 3, print_now = False)
    log_data.put(L.output_str) 


def processor(L, log_file, numobs, process_number, startobs, verbose,
              output_file = amethyst_config.processor_vars["output_file"]):
 
    return


if __name__ == '__main__':

    # Parse arguments
    parser = argparse.ArgumentParser()
    parser.add_argument('--config', default='amethyst_config',
                        help="Config module name (default: amethyst_config)")
    parser.add_argument('-d', '--debug', default=None,
                        help="Define which debug variables must be saved")
    parser.add_argument('--debug_file', default=None,
                        help="Define netcdf debug file")
    parser.add_argument('-l', '--log_file', default='stdout',
                        help="Define where print the log file")
    parser.add_argument('-n', '--numobs', type=int, default=-1,
                        help="Define the max number of observations to be computed")
    parser.add_argument('-p', '--processes', type=int, default=1,
                        help="Define the number of COMPUTING processes")
    parser.add_argument('-s', '--startobs', type=int, default=0,
                        help="Define the number of the first observation to be computed")
    parser.add_argument('-o', '--output', default=amethyst_config.processor_vars["output_file"],
                        help="Define the output filename")
    parser.add_argument('-v', '--verbose', type=int, default=2,
                        help="Define the level of verbosity")
    DBG_FILE = parser.parse_args().debug_file

    # Check whether OSS FM is compiled (not applicable for RTTOV or HELIOS-RT)
    if OSS_PATH is not None:
        if len([x for x in listdir(OSS_PATH) if 'cpython' in x]) == 0:
            sys.exit("Compile forward model in {}".format(OSS_PATH))

    # INPUT 4 FUNCTION
    LOG_FILE         = read_log_file(parser.parse_args().log_file)
    OUTPUT_FILE      = parser.parse_args().output
    NUMOBS           = parser.parse_args().numobs
    PROCESSES_NUMBER = parser.parse_args().processes
    STARTOBS         = parser.parse_args().startobs
    VERBOSE          = parser.parse_args().verbose
    if DBG_FILE:
        if NUMOBS == 1: 
              L = logger(VERBOSE, LOG_FILE,file_debug=DBG_FILE)
              debugger = L.debug
        else:
              sys.exit("Debug file alowed only with one observation")
    else:
        L = logger(VERBOSE, LOG_FILE)
        debugger = None


    start_process = time.time()
    
    #
    # Forward model + observation error initialisation
    #
    L.log('Initialising forward model... ', 1, end='')

    workingDir  = amethyst_config.common_vars['wrkdir']
    co2         = amethyst_config.processor_vars['constant_co2']["value"]
    eigen_land  = amethyst_config.processor_vars['eigenforland']
    eigen_sea   = amethyst_config.processor_vars['eigenforsea']

    obs_err = create_obs_err(amethyst_config.processor_vars["noise_file"],
                             indx_file=amethyst_config.processor_vars["instr_chan_list"])
    obs_err_tr = create_obs_err_tr(amethyst_config.processor_vars["noise_file"],
                                   amethyst_config.processor_vars["instr_chan_list"],
                                   amethyst_config.processor_vars["tr_chan_list"])

    if _FM_ENGINE == 'rttov':
        pv = amethyst_config.processor_vars
        oss = rttovFM(coef_file  = pv['rttov_coef_file'],
                      rttov_path = pv['rttov_path'],
                      surftype   = pv.get('rttov_surftype', 1),
                      nthreads   = 1,
                      lib_path   = pv.get('rttov_lib_path', None))
    elif _FM_ENGINE == 'helios':
        pv = amethyst_config.processor_vars
        # Jacobians only for the retrieved variables (ForwardModel codes:
        # -2 emissivity, -1 skin T, 0 T, 1 H2O, 2 CO2, 3 O3)
        _wrt = {-2: 'surface_emissivity', -1: 'skin_temperature', 0: 'temperature',
                1: 'H2O', 2: 'CO2', 3: 'O3'}
        oss = heliosFM(bundle_dir    = pv['helios_bundle_dir'],
                       config_yaml   = pv['helios_config_yaml'],
                       instrument    = pv['helios_instrument'],
                       wrt           = [_wrt[v] for v in pv['selected_state_vector_variables']],
                       jac_workers   = pv.get('helios_jac_workers', 8),
                       torch_threads = pv.get('helios_torch_threads', 4),
                       angle_type    = pv.get('helios_angle_type', 'zenith'),
                       extra_input_gases = tuple((pv.get('fixed_trace_gases') or {}).keys()),
                       cross_sections = pv.get('cfc_ppmv'),
                       cfc_fixed     = bool(pv.get('helios_cfc_fixed', False)),
                       hno3_fixed    = bool(pv.get('helios_hno3_fixed', False)),
                       hno3_climatology = pv.get('helios_hno3_climatology'),
                       hno3_xsdir    = pv.get('helios_hno3_xsdir'))
    else:
        asolar  = Solar(amethyst_config.processor_vars["constant_solar_irradiance_file"])
        ahitran = Hitran(amethyst_config.processor_vars["od_file"])
        # constant CFC amounts: OSS folds the non-scene molecules into its fixed absorption at this molProf
        if amethyst_config.processor_vars.get("cfc_ppmv"):
            from main import trace_gases
            trace_gases.set_oss_cfc(ahitran, amethyst_config.processor_vars["cfc_ppmv"])
        # fixed CH4/N2O as OSS scene molecules (else OSS uses its defaults, CH4 1.70 / N2O 0.32 ppmv)
        _tg = amethyst_config.processor_vars.get("fixed_trace_gases") or {}
        # OSS pairs the scene gas blocks with consecutive LUT molecules: pass 1..6 (CO at its default profile)
        _imol = [1, 2, 3, 4, 5, 6] if _tg else [1, 2, 3]
        oss = ossFM(asolar, ahitran, imolid=np.array(_imol))

    oss_time = time.time()
    L.log('Done in ' + str(oss_time - start_process) + ' seconds', 1)

    L.log('Creating an inverter... ', 1, end='')
    inverter = core(oss, obs_err, debugger=debugger)
    inverter_time=time.time()
    L.log('Done in ' +str(inverter_time-oss_time)+' seconds', 1)
    # <-----
    # Check which observations should be computed
    allobs = FOVCount(amethyst_config.processor_vars["fg_file"])
    obsnum = list(range(STARTOBS, allobs))
    if NUMOBS > 0:
        obsnum = list(range(STARTOBS, min(STARTOBS+NUMOBS, allobs)))
    L.log('Processing Range '+str(obsnum[0])+":"+str(obsnum[-1]), 1)

    #create a reader
    L.log('Creating a data reader... ', 1, end='')

    to_compute = Queue(PROCESSES_NUMBER*2)
    reader_is_alive = Queue()
    
    reader = Process(target=reader_f,
                     args=[to_compute, 
                           obs_err_tr, 
                           obsnum, 
                           L, 
                           eigen_land, 
                           eigen_sea, 
                           co2, 
                           amethyst_config.processor_vars,
                           inverter.cx.variable_selection,
                           debugger]
                     )
    reader.start()
    reader_time=time.time()
    L.log('Done in ' +str(reader_time-inverter_time)+' seconds', 1)

    # Wait for the data
    L.log('Loading data objects... ', 1, end='')
    while to_compute.empty():
        time.sleep(0.05)
    nlev, nselstate, selchannels, transformer = to_compute.get()
    
    L.log('Done in ' +str(time.time()-reader_time)+' seconds', 1)
  
    # Create a queue where the output should be stored
    log_data = Queue()
    # Create a queue for the progress bar
    progress_bar_queue = Queue()
    # Create a progress bar to show the progress
    pb = ProgressBar(len(obsnum), 0, progress_bar_queue)
    
    #create a scriba
    L.log('Creating the scriba process... ', 1, end='')

    to_write    = Queue()
    stop_scriba = Queue()

    eigen_max = max(eigen_sea, eigen_land)

    outfile = workingDir + '/' + OUTPUT_FILE

    scriba = Process(target = scriba_f,
                     args=[to_write, stop_scriba, outfile, obsnum, nlev,
                           eigen_max, nselstate + eigen_max, selchannels,
                           STARTOBS, amethyst_config.processor_vars["output_vars"], progress_bar_queue])
    scriba.start()
    L.log('Done!', 1)

    # Create the processes needed for the computation
    process_list = []

    L.log('Starting computation... ',1, end='')
    for i in range(min(PROCESSES_NUMBER,len(obsnum))):
        p = Process(target=invert_worker,
                    args=[nlev, i, to_compute, to_write, reader_is_alive,
                          logger(VERBOSE, LOG_FILE), transformer,
                          amethyst_config.processor_vars["output_vars"] , log_data, start_process])
        process_list.append((i, p))
        p.start()
    L.log('Running!',1)
   
    start_computing_processes=time.time()
    while True:
        time.sleep(1)
        pb.update()
        pb.draw()

        if any([p.is_alive() for (i, p) in process_list]):
            dead_processes = [p for (i, p) in process_list if not p.is_alive()]
            n_dead_processes = len(dead_processes)
            if len(dead_processes) > 0  and to_compute.empty():
                print(str(n_dead_processes) +
                      " processes have crashed", file=sys.stderr)
                # Terminate all dead processes
                for p in dead_processes:
                    p.terminate()  # Ensure crashed processes are terminated
                    print(f"Process {p.pid} has been terminated.", file=sys.stderr)
                process_list = [(i, p) for (i, p) in process_list if p.is_alive()]
                print("Now there are " + str(len(process_list)) +
                      " processes running", file=sys.stderr)
        else:
            print("All the compute processes are dead!!!", file=sys.stderr)
            break
        if not reader.is_alive():
            reader_is_alive.put(False)
            break


    while any([p.is_alive() for (i, p) in process_list]):
        if not log_data.empty():
            process_log = log_data.get()
            if process_log != "":
                L.log(log_data.get(), 2)

        for i,p in process_list:
             p.join()

    strange_error = False
    if not to_compute.empty():
        strange_error = True

    stop_scriba.put(True)
    scriba.join()

    pb.update()
    pb.draw()

    end_process = time.time()
    total_computing_processes=  end_process -start_computing_processes
    L.log('\nTotal running time of processes : ' + str(total_computing_processes), 1)
    total_time = end_process - start_process
    L.log('\nTotal running time: ' + str(total_time), 1)


    L.close()

    err_comp = list()

    if strange_error:
        while not to_compute.empty():
            try:
                not_comp = to_compute.get(block=False)
                err_comp.append(not_comp)
            except Empty:
                pass
        if len(err_comp) == 0:
            print('A strange behaviour has been detected! Some '
                  'observations could have been skipped!', file=sys.stderr)
        elif len(err_comp) < 20:
            print('The following observations were NOT executed'+
                  ' due to some strange errors:', file=sys.stderr)
            print(str(err_comp), file=sys.stderr)
        else:
            print(str(len(err_comp)) + ' observations were NOT executed'
                  ' due to some strange errors', file=sys.stderr)
        sys.exit(1)



    # Launch processor
    # processor(L, LOG_FILE, NUMOBS, PROCESSES_NUMBER, STARTOBS, VERBOSE,
    #           output_file = OUTPUT_FILE)
