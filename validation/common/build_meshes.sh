#!/bin/bash
# build_meshes.sh <case dir>   -- Salome -> .ugrid/.med -> .vog
set -e
export CASE=$(realpath "$1"); SALOME=${SALOME:-$HOME/opt/SALOME-9.16.0-native-UB24.04-SRC/salome}
"$SALOME" -t "$CASE/make_mesh.py" 2>&1 | tee "$CASE/meshes/build.log"
cd "$CASE/meshes"
for f in *.ugrid; do ugrid2vog -m ${f%.ugrid} > /dev/null 2>&1; rm $f
  echo "${f%.ugrid}: $(vogcheck ${f%.ugrid} 2>&1 | grep 'Assesment')" | tee -a build.log; done
rm -rf "${CASE:?}/meshes/debug" "${CASE:?}/meshes/output"; rm -f "${CASE:?}"/meshes/*.quality
