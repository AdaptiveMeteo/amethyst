#!/bin/bash
# AMETHYST retrievals of a whole scene, in chunks of FOVs (one processor call per chunk).
# usage: run_scene.sh WRKDIR CONFIG TAG CHUNK PROCS [FIRST LAST]
#   WRKDIR : fov.nc, fg.nc, apriori.nc; outputs go to WRKDIR/TAG/
#            TAG/<TAG>_sNNNNN.nc (chunk from FOV NNNNN), TAG/logs/, TAG/<TAG>_sNNNNN.done when written.
#   CONFIG : processor config module (amethyst_config_iasi_helios, amethyst_config_iasi, ..._cris_...)
#   CHUNK  : FOVs per processor call; PROCS: processor -p
#   FIRST LAST : FOV range (0-based, inclusive; default the whole file)
# A chunk that fails (exit != 0, missing output, or over the time limit of CHUNK x FOV_TIMEOUT s) is rerun FOV by FOV
# (TAG/<TAG>_fNNNNN.nc), so one bad FOV only loses itself. Chunks already .done are skipped (restartable).
# Env: AMETHYST_PYTHON (ann for HELIOS-RT, amethyst for OSS), FOV_TIMEOUT (default 600 s), plus whatever the
# config reads (AMETHYST_HELIOS_INSTRUMENT, AMETHYST_NOISE_FILE). merge_scene.py joins the outputs.
set -u
W=$1; CFG=$2; TAG=$3; CHUNK=$4; PROCS=$5
PY=${AMETHYST_PYTHON:-$HOME/anaconda3/envs/ann/bin/python}
FT=${FOV_TIMEOUT:-600}
N=$(ncdump -h "$W/fov.nc" | awk '/number_of_FOVs =/{print $3}')
FIRST=${6:-0}; LAST=${7:-$((N-1))}
PROC_DIR="$(dirname "$(readlink -f "$0")")/../../processor"
mkdir -p "$W/$TAG/logs"
cd "$PROC_DIR"
run() {   # run START COUNT OUTNAME TIMEOUT PROCS
    AMETHYST_WRKDIR=$W timeout --kill-after=60 "$4" "$PY" amethyst_processor.py --config "$CFG" \
        -s "$1" -n "$2" -p "$5" -v 3 -o "$TAG/$3" -l "$W/$TAG/logs/${3%.nc}.log" \
        > "$W/$TAG/logs/${3%.nc}.stdout" 2>&1
}
echo "$(date '+%F %T') $TAG: FOVs $FIRST-$LAST, chunk $CHUNK, -p $PROCS, $CFG"
for ((s=FIRST; s<=LAST; s+=CHUNK)); do
    n=$(( LAST-s+1 < CHUNK ? LAST-s+1 : CHUNK ))
    out=$(printf "%s_s%05d.nc" "$TAG" "$s")
    [ -e "$W/$TAG/${out%.nc}.done" ] && continue
    t0=$(date +%s)
    run "$s" "$n" "$out" $(( n*FT/PROCS + 300 )) "$PROCS"; rc=$?
    if [ $rc -eq 0 ] && [ -s "$W/$TAG/$out" ]; then
        touch "$W/$TAG/${out%.nc}.done"
        echo "$(date '+%F %T') $out ok ($n FOVs, $(( $(date +%s)-t0 )) s)"
        continue
    fi
    echo "$(date '+%F %T') $out FAILED rc=$rc after $(( $(date +%s)-t0 )) s: FOV by FOV"
    rm -f "$W/$TAG/$out"
    for ((f=s; f<s+n; f++)); do
        fo=$(printf "%s_f%05d.nc" "$TAG" "$f")
        [ -e "$W/$TAG/${fo%.nc}.done" ] && continue
        run "$f" 1 "$fo" $(( FT + 120 )) 1; rc=$?
        if [ $rc -eq 0 ] && [ -s "$W/$TAG/$fo" ]; then touch "$W/$TAG/${fo%.nc}.done"
        else echo "$(date '+%F %T') FOV $f FAILED rc=$rc"; rm -f "$W/$TAG/$fo"; fi
    done
    touch "$W/$TAG/${out%.nc}.done"
done
echo "$(date '+%F %T') $TAG: finished"
