#!/bin/bash
# One AMETHYST HELIOS-RT retrieval of a single FOV.
# usage: run_one_fov.sh WRKDIR OBS [CONFIG]
#   WRKDIR holds fov.nc, fg.nc, apriori.nc; writes amethyst_out_fov<OBS>.nc, run.log, stdout.log there.
#   Runs from the ann env (torch). -o must be a bare file name: the processor puts it inside WRKDIR.
set -u
W=$1; OBS=$2; CFG=${3:-amethyst_config_iasi_helios}
PY=${AMETHYST_PYTHON:-$HOME/anaconda3/envs/ann/bin/python}
cd "$(dirname "$(readlink -f "$0")")/../../processor"
AMETHYST_WRKDIR=$W /usr/bin/time -v "$PY" amethyst_processor.py --config "$CFG" \
    -s "$OBS" -n 1 -p 1 -v 3 -o "amethyst_out_fov$OBS.nc" -l "$W/run.log" > "$W/stdout.log" 2>&1
