#!/usr/bin/env bash
# Runs on the free GitHub build runner (never on the paid GPU pod).
# Generates the solver timing cases from OpenFOAM tutorials with OpenFOAM's own
# blockMesh, so the GPU pod only has to run VelaCFD on them.
#
# Usage: prepare-cases.sh <out-dir>
# Writes <out-dir>/<case>/ and <out-dir>/cases.txt with one "<case> <solver>" per line.
#
# Cases (keep them short; GPU time is paid):
#   pitzDailyLaminar  velaSimple  pitzDaily tutorial, laminar, nu = 1e-3,
#                                 tutorial schemes/solvers, no function objects
set -eo pipefail
OUT=${1:?usage: prepare-cases.sh <out-dir>}
mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)

# shellcheck disable=SC1091
source /usr/share/openfoam/etc/bashrc >/dev/null 2>&1 || true
command -v blockMesh >/dev/null || { echo "OpenFOAM is not available (blockMesh not found)"; exit 1; }

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
  if [ -n "$d" ] && [ -d "$d/incompressible/simpleFoam/pitzDaily" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found"; exit 1; }

fd() { foamDictionary "$@" >/dev/null; }
: > "$OUT/cases.txt"

c="$OUT/pitzDailyLaminar"
cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$c"
chmod -R u+w "$c"
fd -entry functions -remove "$c/system/controlDict" || true
fd -entry simulationType -set laminar "$c/constant/turbulenceProperties"
fd -entry nu -set 1e-3 "$c/constant/transportProperties"
rm -f "$c"/0/{k,epsilon,omega,nut,nuTilda,f,v2}
(cd "$c" && blockMesh > log.blockMesh 2>&1) || { tail "$c/log.blockMesh"; exit 1; }
echo "pitzDailyLaminar velaSimple" >> "$OUT/cases.txt"

echo "Prepared cases:"; cat "$OUT/cases.txt"
