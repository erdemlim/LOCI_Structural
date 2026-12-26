#!/bin/bash
# run_case.sh <case dir> [level ...]   -- runs every mesh in <case>/meshes, one process each, at the same time
C=$(realpath "$1"); shift; SOLID=${SOLID:-$(realpath "$(dirname "$0")/../../solid")}
v=$(basename "$C"/*.vars .vars); export OMP_NUM_THREADS=1
L="$@"; [ -z "$L" ] && L=$(cd "$C/meshes"; ls *.vog | sed 's/.vog//')
for l in $L; do (
  d=$C/runs/$l; rm -rf "${C:?}/runs/${l:?}"; mkdir -p "$d"; cd "$d" || exit 1
  ln -s ../../meshes/$l.vog $v.vog; cp "$C/$v.vars" .; t0=$(date +%s%N)
  timeout ${TMAX:-600} "$SOLID" $v > log 2>&1; rc=$?
  t1=$(date +%s%N)
  extract -vtk $v 0 sldUDisp sldVDisp sldSigma_xx sldSigma_yy sldSigma_xy > extract.log 2>&1 && mv ${v}_vtk.0/Volume.vtu fields.vtu
  extract -vtk $v 0 sldSigma_zz sldSigma_vm >> extract.log 2>&1 && mv ${v}_vtk.0/Volume.vtu fields_zz_vm.vtu
  echo "$rc $(grep -cP '^\d+\t' log) $(( (t1-t0)/1000000 ))ms $(grep -P '^\d+\t' log | tail -1)" > status
  echo "$(basename $C)/$l: exit, iters, time, last residuals = $(cat status)"
) & done; wait
