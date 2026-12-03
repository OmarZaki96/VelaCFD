#!/usr/bin/env bash
# Runs on the free GitHub build runner. Generates the VelaCFD-vs-brae comparison
# cases from OpenFOAM v1912 tutorials with OpenFOAM's blockMesh (binary mesh), so
# the paid GPU pod only runs the solvers. Both codes get identical case files.
#
# Usage: prepare.sh <out-dir> [refine factors, default "1 3 9 20"] [--transient "3 9"]
# Writes <out-dir>/<case>/ and <out-dir>/cases.txt ("<case> <kind>" per line,
# kind = steady | transient). Steady: 100 fixed SIMPLE iterations; transient:
# 40 PIMPLE steps. No writes (writeInterval > endTime), no function objects,
# no residualControl.
#   pitzDaily{Laminar,KEps}_r<N>   simpleFoam pitzDaily, laminar (nu 1e-3) or the
#                                  tutorial's kEpsilon, every block refined N x N
#   pitzDailyPimple_r<N>           pimpleFoam RAS pitzDaily tutorial, 40 steps
set -eo pipefail
OUT=${1:?usage: prepare.sh <out-dir> [factors] [--transient factors]}
FACTORS=${2:-"1 3 9 20"}
TRANSIENT=""; [ "${3:-}" = --transient ] && TRANSIENT=${4:-"3 9"}
mkdir -p "$OUT"; OUT=$(cd "$OUT" && pwd)

# shellcheck disable=SC1091
source /usr/share/openfoam/etc/bashrc >/dev/null 2>&1 || true
command -v blockMesh >/dev/null || { echo "OpenFOAM is not available (blockMesh not found)"; exit 1; }
TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
  if [ -n "$d" ] && [ -f "$d/incompressible/simpleFoam/pitzDaily/system/controlDict" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found"; exit 1; }
fd() { foamDictionary "$@" >/dev/null; }

common() {  # case dir, endTime
  local c=$1
  chmod -R u+w "$c"
  foamDictionary -entry functions -remove "$c/system/controlDict" >/dev/null 2>&1 || true
  fd -entry endTime -set "$2" "$c/system/controlDict"
  fd -entry writeControl -set timeStep "$c/system/controlDict"
  fd -entry writeInterval -set 100000 "$c/system/controlDict"
  fd -entry writeFormat -set binary "$c/system/controlDict"
  fd -entry writeCompression -set off "$c/system/controlDict" || true
  foamDictionary -entry SIMPLE/residualControl -remove "$c/system/fvSolution" >/dev/null 2>&1 || true
  foamDictionary -entry PIMPLE/residualControl -remove "$c/system/fvSolution" >/dev/null 2>&1 || true
}
refine() {  # case dir, factor: refine every block N x N in-plane (2D case: one cell in z)
  [ "$2" = 1 ] || perl -pi -e "s/\\((\\d+) (\\d+) 1\\)/\"(\".(\$1*$2).\" \".(\$2*$2).\" 1)\"/ge" "$1/system/blockMeshDict"
}
mesh() {  # case dir
  (cd "$1" && blockMesh > log.blockMesh 2>&1) || { tail "$1/log.blockMesh"; exit 1; }
  echo "$(basename "$1"): $(grep -m1 -oE 'nCells: [0-9]+' "$1/log.blockMesh")"
}

: > "$OUT/cases.txt.tmp"
for f in $FACTORS; do
  c="$OUT/pitzDailyLaminar_r$f"
  cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$c"; common "$c" 100
  fd -entry simulationType -set laminar "$c/constant/turbulenceProperties"
  fd -entry nu -set 1e-3 "$c/constant/transportProperties"
  rm -f "$c"/0/{k,epsilon,omega,nut,nuTilda,f,v2}
  refine "$c" "$f"; mesh "$c"; echo "pitzDailyLaminar_r$f steady" >> "$OUT/cases.txt.tmp"

  c="$OUT/pitzDailyKEps_r$f"
  cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$c"; common "$c" 100
  fd -entry RAS/RASModel -set kEpsilon "$c/constant/turbulenceProperties"
  rm -f "$c"/0/{omega,nuTilda,f,v2}
  refine "$c" "$f"; mesh "$c"; echo "pitzDailyKEps_r$f steady" >> "$OUT/cases.txt.tmp"
done
for f in $TRANSIENT; do
  src="$TUT/incompressible/pimpleFoam/RAS/pitzDaily"
  [ -d "$src" ] || { echo "no pimpleFoam pitzDaily tutorial; transient cases skipped"; break; }
  c="$OUT/pitzDailyPimple_r$f"
  cp -r "$src" "$c"; chmod -R u+w "$c"
  dt=$(foamDictionary -entry deltaT -value "$c/system/controlDict")
  # Refining N x N shrinks cells N times: shrink deltaT too so the Courant number matches.
  ndt=$(awk -v d="$dt" -v n="$f" 'BEGIN{printf "%.6g", d/n}')
  fd -entry deltaT -set "$ndt" "$c/system/controlDict"
  fd -entry adjustTimeStep -set no "$c/system/controlDict" || true
  common "$c" "$(awk -v d="$ndt" 'BEGIN{printf "%.6g", 40*d}')"
  refine "$c" "$f"; mesh "$c"; echo "pitzDailyPimple_r$f transient" >> "$OUT/cases.txt.tmp"
done
mv "$OUT/cases.txt.tmp" "$OUT/cases.txt"
echo "Prepared cases:"; cat "$OUT/cases.txt"; du -sh "$OUT"
