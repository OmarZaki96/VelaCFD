#!/usr/bin/env bash
# Throwaway (release GPU check branch, not for main): only the icoFoam cavity
# tutorial, unmeshed, for remote-test.sh's check of the released CUDA package.
set -eo pipefail
OUT=${1:?usage: prepare-cases.sh <out-dir>}
mkdir -p "$OUT"
source /usr/share/openfoam/etc/bashrc >/dev/null 2>&1 || true
TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
  if [ -n "$d" ] && [ -d "$d/incompressible/icoFoam/cavity/cavity" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found"; exit 1; }
cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$OUT/relcavity"
find "$OUT/relcavity" -name "*.gz" -exec gunzip -f {} \;
echo "relcavity none" > "$OUT/cases.txt"
