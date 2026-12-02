#!/usr/bin/env bash
# Runs on the free GitHub build runner (never on the paid GPU pod).
# Generates the solver timing cases from OpenFOAM tutorials with OpenFOAM's own
# blockMesh, so the GPU pod only has to run VelaCFD on them. With --baseline it
# also times OpenFOAM itself on each case (serial, on this runner) for comparison.
#
# Usage: prepare-cases.sh <out-dir> [--baseline] [--fixed100]
# --fixed100: every case runs exactly 100 SIMPLE iterations (no residualControl),
#             as used for profiling.
# Writes <out-dir>/<case>/, <out-dir>/cases.txt ("<case> <solver>" per line) and,
# with --baseline, <out-dir>/openfoam-times.txt ("<case> <wall-s> <iterations>").
#
# Cases (keep them short; GPU time is paid):
#   pitzDailyLaminar    velaSimple  pitzDaily tutorial, laminar, nu = 1e-3, tutorial
#                                   schemes/solvers and residualControl, no function objects
#   pitzDailyLaminar1M  velaSimple  the same refined 9x9 in-plane (~0.99M cells),
#                                   fixed 100 SIMPLE iterations (no residualControl)
set -eo pipefail
OUT=${1:?usage: prepare-cases.sh <out-dir> [--baseline] [--fixed100]}
shift
BASELINE=""; FIXED=""
for a in "$@"; do
  case "$a" in
    --baseline) BASELINE=--baseline ;;
    --fixed100) FIXED=1 ;;
    *) echo "unknown option $a"; exit 1 ;;
  esac
done
mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)

# shellcheck disable=SC1091
source /usr/share/openfoam/etc/bashrc >/dev/null 2>&1 || true
command -v blockMesh >/dev/null || { echo "OpenFOAM is not available (blockMesh not found)"; exit 1; }

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
  if [ -n "$d" ] && [ -f "$d/incompressible/simpleFoam/pitzDaily/system/controlDict" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found"; exit 1; }

fd() { foamDictionary "$@" >/dev/null; }
: > "$OUT/cases.txt.tmp"  # renamed to cases.txt only if every case was generated

laminarPitzDaily() {  # dst
  local c=$1
  cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$c"
  chmod -R u+w "$c"
  fd -entry functions -remove "$c/system/controlDict" || true
  fd -entry simulationType -set laminar "$c/constant/turbulenceProperties"
  fd -entry nu -set 1e-3 "$c/constant/transportProperties"
  rm -f "$c"/0/{k,epsilon,omega,nut,nuTilda,f,v2}
}

fixed100() {  # case dir
  fd -entry SIMPLE/residualControl -remove "$1/system/fvSolution" || true
  fd -entry endTime -set 100 "$1/system/controlDict"
  fd -entry writeInterval -set 100 "$1/system/controlDict"
}

c="$OUT/pitzDailyLaminar"
laminarPitzDaily "$c"
[ -z "$FIXED" ] || fixed100 "$c"
echo "pitzDailyLaminar velaSimple" >> "$OUT/cases.txt.tmp"

c="$OUT/pitzDailyLaminar1M"
laminarPitzDaily "$c"
# Refine every block 9x in x and y (2D case: one cell in z).
perl -pi -e 's/\((\d+) (\d+) 1\)/"(".($1*9)." ".($2*9)." 1)"/ge' "$c/system/blockMeshDict"  # perl-base: python3 isn't in the CUDA image
fixed100 "$c"
echo "pitzDailyLaminar1M velaSimple" >> "$OUT/cases.txt.tmp"

mv "$OUT/cases.txt.tmp" "$OUT/cases.txt.list"
while read -r name _; do
  (cd "$OUT/$name" && blockMesh > log.blockMesh 2>&1) || { tail "$OUT/$name/log.blockMesh"; exit 1; }
  echo "$name: $(grep -m1 -oE 'nCells: [0-9]+' "$OUT/$name/log.blockMesh")"
done < "$OUT/cases.txt.list"
mv "$OUT/cases.txt.list" "$OUT/cases.txt"

if [ "$BASELINE" = "--baseline" ]; then
  : > "$OUT/openfoam-times.txt"
  while read -r name _; do
    w="$OUT/.of-$name"
    cp -r "$OUT/$name" "$w"
    t0=$(date +%s.%N)
    (cd "$w" && simpleFoam > log.simpleFoam 2>&1) || { tail "$w/log.simpleFoam"; exit 1; }
    t1=$(date +%s.%N)
    iters=$(grep -cE '^Time = ' "$w/log.simpleFoam")
    wall=$(awk "BEGIN{printf \"%.1f\", $t1-$t0}")
    echo "$name $wall $iters" >> "$OUT/openfoam-times.txt"
    echo "OpenFOAM simpleFoam (1 core, $(nproc)-core runner): $name ${wall}s, $iters iterations"
    rm -rf "$w"
  done < "$OUT/cases.txt"
fi

echo "Prepared cases:"; cat "$OUT/cases.txt"
