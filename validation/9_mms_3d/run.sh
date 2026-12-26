#!/bin/bash
# run.sh [mesh ...]   -- waves_disp, waves_mixed and tank on the given meshes (default: all), into runs/<problem>_<mesh>
# Small meshes: one process each, at the same time.  More than 100k cells: NP processes (default 10), one after the other.
C=$(realpath "$(dirname "$0")"); SOLID=${SOLID:-$(realpath "$C/../../solid")}; export OMP_NUM_THREADS=1
run(){ d=$C/runs/$1_$2; rm -rf "${C:?}/runs/${1:?}_${2:?}"; mkdir -p "$d"; cd "$d" || exit 1; ln -s ../../meshes/$2.vog $1.vog; cp "$C/$1.vars" .; t0=$(date +%s%N)
  timeout ${TMAX:-600} $3 "$SOLID" $1 > log 2>&1; rc=$?; echo "$rc $(grep -cP '^\d+\t' log) $(( ($(date +%s%N)-t0)/1000000 ))ms $(grep -P '^\d+\t' log | tail -1)" > status; echo "$1_$2: exit, iters, time, last residuals = $(cat status)"; }
L="$@"; [ -z "$L" ] && L=$(cd "$C/meshes"; ls *.vog | sed 's/.vog//')
big=""; for l in $L; do if [ $(stat -c %s "$C/meshes/$l.vog") -gt 3000000 ]; then big="$big $l"; else for p in ${PROBLEMS:-waves_disp waves_mixed tank}; do (run $p $l) & done; fi; done; wait
for l in $big; do for p in ${PROBLEMS:-waves_disp waves_mixed tank}; do (run $p $l "mpirun -np ${NP:-10}"); done; done
