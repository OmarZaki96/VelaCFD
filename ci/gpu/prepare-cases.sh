#!/usr/bin/env bash
# Runs on the free GitHub build runner (never on the paid GPU pod).
# Generates the solver timing cases from OpenFOAM tutorials with OpenFOAM's own
# blockMesh, so the GPU pod only has to run VelaCFD on them. With --baseline it
# also times OpenFOAM itself on each case (serial, on this runner) for comparison.
#
# Usage: prepare-cases.sh <out-dir> [--baseline]
# Writes <out-dir>/<case>/, <out-dir>/cases.txt ("<case> <solver>" per line) and,
# with --baseline, <out-dir>/openfoam-times.txt ("<case> <wall-s> <iterations>").
#
# Cases (keep them short; GPU time is paid):
#   pitzDailyLaminar    velaSimple  pitzDaily tutorial, laminar, nu = 1e-3, tutorial
#                                   schemes/solvers and residualControl, no function objects
#   pitzDailyLaminar1M  velaSimple  the same refined 9x9 in-plane (~0.99M cells),
#                                   fixed 100 SIMPLE iterations (no residualControl)
set -eo pipefail
OUT=${1:?usage: prepare-cases.sh <out-dir> [--baseline]}
BASELINE=${2:-}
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
: > "$OUT/cases.txt"

laminarPitzDaily() {  # dst
  local c=$1
  cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$c"
  chmod -R u+w "$c"
  fd -entry functions -remove "$c/system/controlDict" || true
  fd -entry simulationType -set laminar "$c/constant/turbulenceProperties"
  fd -entry nu -set 1e-3 "$c/constant/transportProperties"
  rm -f "$c"/0/{k,epsilon,omega,nut,nuTilda,f,v2}
}

c="$OUT/pitzDailyLaminar"
laminarPitzDaily "$c"
echo "pitzDailyLaminar velaSimple" >> "$OUT/cases.txt"

c="$OUT/pitzDailyLaminar1M"
laminarPitzDaily "$c"
# Refine every block 9x in x and y (2D case: one cell in z).
python3 - "$c/system/blockMeshDict" <<'PY'
import re, sys
p = sys.argv[1]; s = open(p).read()
s = re.sub(r"\((\d+) (\d+) 1\)", lambda m: f"({int(m.group(1))*9} {int(m.group(2))*9} 1)", s)
open(p, "w").write(s)
PY
fd -entry SIMPLE/residualControl -remove "$c/system/fvSolution" || true
fd -entry endTime -set 100 "$c/system/controlDict"
fd -entry writeInterval -set 100 "$c/system/controlDict"
echo "pitzDailyLaminar1M velaSimple" >> "$OUT/cases.txt"

while read -r name _; do
  (cd "$OUT/$name" && blockMesh > log.blockMesh 2>&1) || { tail "$OUT/$name/log.blockMesh"; exit 1; }
  echo "$name: $(grep -m1 -oE 'nCells: [0-9]+' "$OUT/$name/log.blockMesh")"
done < "$OUT/cases.txt"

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
