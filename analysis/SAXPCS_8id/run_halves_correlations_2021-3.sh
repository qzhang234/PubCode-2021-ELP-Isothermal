#!/bin/bash
# Correlate the two halves of every acquisition of the 28.50 C isothermal
# experiment, H0404_D7_285C10p (Supplementary Note 2.2):
#
#   part1   frames 0-49,999        -> reprocess_results_part1
#   part2   frames 50,000-99,999   -> reprocess_results_part2
#
# BEAMLINE-ONLY. Needs /gdata and a GPU host. Run on adamite on 22 Dec 2026:
# 1522 acquisitions in 21 min for each half, on four A100s.
#
# The settings are those of run_babnigg202110_correlations.sh: the CrossRm2
# q-map, -t Multitau, --crop-ratio-threshold 0.5, -w. The results therefore
# differ from those in reprocess_results only in the frames correlated
# (-b and -e; the end frame is exclusive).
#
#   setsid nohup bash run_halves_correlations_2021-3.sh all > run.out 2>&1 &
#
# A rerun skips acquisitions that already have a result. To stop a detached
# run, kill its process group (kill -- -PGID): killing the script alone leaves
# the xargs workers running.

set -u

NEXUS=/gdata/s8id-dmdtn/2021-3/babnigg202110_nexus
QMAP=$NEXUS/babnigg202110_nexus_Sq270_Dq27_Sphi8_Dphi1_Q0p0032_Lin_CrossRm2.hdf
RUNDIR=$NEXUS/correlation_run_20261222
RUN=H0404_D7_285C10p
NWORKERS=${NWORKERS:-4}
CHUNK=${CHUNK:-12}
# -i -2 takes one GPU per process, so each of the four workers has an A100.
GPU=${GPU:--2}
MAXMEM=${MAXMEM:-36}
export PATH=/home/beams/8IDIUSER/bin:$PATH

run_job() {          # name, output directory, frame arguments
    local name=$1 out=$2 frames=$3
    local work=$RUNDIR/$name
    mkdir -p "$out" "$work"
    local list=$work/filelist.txt
    find "$NEXUS" -mindepth 2 -maxdepth 2 -path "$NEXUS/${RUN}_*" -name '*.bin' | sort > "$list"
    local todo=$work/todo.txt
    : > "$todo"
    while read -r b; do
        [ -e "$out/$(basename "$b" .bin)_results.hdf" ] || echo "$b" >> "$todo"
    done < "$list"
    echo "$(date '+%F %T') $name: $(wc -l < "$list") acquisitions, $(wc -l < "$todo") to do -> $out"
    rm -rf "$work/chunks"; mkdir -p "$work/chunks"
    split -l "$CHUNK" -d -a 4 "$todo" "$work/chunks/c_"
    export QMAP out work frames GPU MAXMEM
    ls "$work"/chunks/c_* 2>/dev/null | xargs -r -P "$NWORKERS" -I{} bash -c \
        'boost_corr_bin -r $(tr "\n" " " < "$1") -q "$QMAP" -o "$out" $frames \
             -i "$GPU" --max-memory "$MAXMEM" -t Multitau --crop-ratio-threshold 0.5 -w \
             >> "$work/boost.log" 2>&1' _ {}
    local n=0
    while read -r b; do
        [ -e "$out/$(basename "$b" .bin)_results.hdf" ] && n=$((n + 1))
    done < "$list"
    echo "$(date '+%F %T') $name: $n of $(wc -l < "$list") results"
}

case "${1:-all}" in
    part1) run_job part1 "$NEXUS/reprocess_results_part1" "-b 0 -e 50000" ;;
    part2) run_job part2 "$NEXUS/reprocess_results_part2" "-b 50000 -e 100000" ;;
    all)   run_job part1 "$NEXUS/reprocess_results_part1" "-b 0 -e 50000"
           run_job part2 "$NEXUS/reprocess_results_part2" "-b 50000 -e 100000" ;;
    *)     echo "usage: $0 [part1|part2|all]"; exit 1 ;;
esac
