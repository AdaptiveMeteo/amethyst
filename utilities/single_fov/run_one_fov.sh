#!/bin/bash
# One AMETHYST retrieval of a single FOV (HELIOS-RT by default, or any config).
# usage: run_one_fov.sh WRKDIR OBS [CONFIG] [TAG]
#   WRKDIR holds fov.nc, fg.nc, apriori.nc; writes amethyst_out_fov<OBS><TAG>.nc, run<TAG>.log, stdout<TAG>.log there.
#   OSS configs need the amethyst env: AMETHYST_PYTHON=~/anaconda3/envs/amethyst/bin/python.
#   Runs from the ann env (torch). -o must be a bare file name: the processor puts it inside WRKDIR.
set -u
W=$1; OBS=$2; CFG=${3:-amethyst_config_iasi_helios}; TAG=${4:-}
PY=${AMETHYST_PYTHON:-$HOME/anaconda3/envs/ann/bin/python}
cd "$(dirname "$(readlink -f "$0")")/../../processor"
AMETHYST_WRKDIR=$W /usr/bin/time -v "$PY" amethyst_processor.py --config "$CFG" \
    -s "$OBS" -n 1 -p 1 -v 3 -o "amethyst_out_fov$OBS$TAG.nc" -l "$W/run$TAG.log" > "$W/stdout$TAG.log" 2>&1
