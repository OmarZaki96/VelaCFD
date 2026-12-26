#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the isentropic aeroacoustics solver: VelaCFD (the `vela`
# command, as rhoPimpleAdiabaticFoam) against a real OpenFOAM installation, on
# the rutlandVortex2D tutorial (a vortex convected through non-reflecting
# waveTransmissive outlets, backward time scheme with ddtPhiCoeff 1), run
# serially for 100 time steps, and again decomposed on 2 processors.
#
# The tutorial writes its initial vortex with a coded function object, which
# needs a compiler set up for OpenFOAM; rutland_vortex.py writes the same
# cell values from the cell centres (postProcess -func writeCellCentres),
# and the boundary values keep the uniform values of the files.
# Every linear solver is replaced by a tight Krylov solve (1e-16), so that
# the comparison checks the discretisation, not the smoother.
# VelaCFD runs with -strict, so every setting of the case must be honoured.
#
# Must-fail control: the comparison is repeated with Cp changed by 0.1% in
# the VelaCFD copy, and that comparison must FAIL.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/compressible/adiabatic_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: adiabatic_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v rhoPimpleAdiabaticFoam >/dev/null || { echo "OpenFOAM is not sourced (rhoPimpleAdiabaticFoam not found)"; exit 1; }
for b in vela velaRhoPimpleAdiabatic; do [ -x "$BUILD/$b" ] || { echo "missing $BUILD/$b"; exit 1; }; done
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/compressible/rhoPimpleAdiabaticFoam/rutlandVortex2D" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/compressible/rhoPimpleAdiabaticFoam/rutlandVortex2D"
echo "== OpenFOAM: $(command -v rhoPimpleAdiabaticFoam), tutorial: $TUT, work dir: $WORK"

# OpenFOAM v1912 as packaged by Ubuntu 24.04 aborts reading function
# objects (dictionary::digest() fails on its SHA1 stream; see
# tests/functionObjects/openfoam_validation.sh): a small LD_PRELOAD library
# returns a fixed digest for writeCellCentres.
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi

fd() { foamDictionary "$@" >/dev/null; }
t=0.0032
fields="U p T phi rho phiByRho"
c="$WORK/rutlandVortex2D"
rm -rf "$c"
cp -r "$TUT" "$c"
chmod -R u+w "$c"
rm -rf "$c/0" "$c"/log.* "$c/constant/polyMesh" "$c"/processor*
cp -r "$c/0.orig" "$c/0"
fd -entry functions -remove "$c/system/controlDict" 2>/dev/null || true
fd -entry endTime -set "$t" "$c/system/controlDict"
fd -entry writeControl -set runTime "$c/system/controlDict"
fd -entry writeInterval -set "$t" "$c/system/controlDict"
fd -entry writePrecision -set 12 "$c/system/controlDict"
fd -entry writeFormat -set ascii "$c/system/controlDict"
python3 - "$c/system/fvSolution" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
i = s.index("solvers")
j = s.index("{", i)
depth = 0
for k in range(j, len(s)):
    if s[k] == "{":
        depth += 1
    elif s[k] == "}":
        depth -= 1
        if depth == 0:
            break
s = (s[:i] + 'solvers\n{\n'
     '    "(p|rho).*" { solver PCG; preconditioner DIC; tolerance 1e-16; relTol 0; maxIter 5000; }\n'
     '    "(U|e|h).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-16; relTol 0; maxIter 5000; }\n'
     '}' + s[k + 1:])
open(p, "w").write(s)
PY
(cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; exit 1; }
(cd "$c" && LD_PRELOAD="$PRELOAD" postProcess -func writeCellCentres -time 0 > log.writeCellCentres 2>&1) ||
    { echo "writeCellCentres failed"; tail "$c/log.writeCellCentres"; exit 1; }
python3 "$HERE/rutland_vortex.py" "$c"
rm -f "$c/0/C" "$c/0/Cx" "$c/0/Cy" "$c/0/Cz" "$c/0/V"

v="${c}_vela"
rm -rf "$v" "${v}_control"
cp -r "$c" "$v"
cp -r "$c" "${v}_control"
(cd "$c" && rhoPimpleAdiabaticFoam > log.rhoPimpleAdiabaticFoam 2>&1) ||
    { echo "rhoPimpleAdiabaticFoam failed"; tail "$c/log.rhoPimpleAdiabaticFoam"; exit 1; }

fail=0
"$BUILD/vela" -strict -case "$v" > "$v/log.vela" 2>&1 || { echo "vela failed"; tail "$v/log.vela"; exit 1; }
grep -q "^VelaCFD .* vela (rhoPimpleAdiabaticFoam)" "$v/log.vela" || { echo "vela did not run rhoPimpleAdiabaticFoam"; fail=1; }
echo "== rutlandVortex2D (vela as rhoPimpleAdiabaticFoam, t = $t)"
python3 "$COMPARE" "$v/$t" "$c/$t" 1e-6 $fields || fail=1
a=$(grep -cE "^Time =" "$v/log.vela" || true)
b=$(grep -cE "^Time =" "$c/log.rhoPimpleAdiabaticFoam" || true)
if [ "$a" = "$b" ]; then
    echo "  time steps: $a in both"
else
    echo "  time steps: DIFFER ($a against $b)"; fail=1
fi
python3 "$HERE/perturb_mu.py" "${v}_control" 1.001 Cp
"$BUILD/vela" -strict -case "${v}_control" > "${v}_control/log.vela" 2>&1 || { echo "control run failed"; exit 1; }
if python3 "$COMPARE" "${v}_control/$t" "$c/$t" 1e-6 $fields > "${v}_control/compare.txt"; then
    echo "  must-fail control: PASSED the comparison, so the gate cannot see the change"
    cat "${v}_control/compare.txt"; fail=1
else
    echo "  must-fail control: detected (as required)"
fi

# Decomposed: the same case on 2 processors (OpenFOAM's decomposePar and
# reconstructPar, VelaCFD with -parallel) against the serial OpenFOAM run.
MPIRUN=${MPIRUN:-mpirun --oversubscribe}
[ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
d="${c}_parallel"
rm -rf "$d"
cp -r "${c}_vela" "$d"
rm -rf "$d/$t" "$d"/log.*
cat > "$d/system/decomposeParDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains 2;
method simple;
coeffs { n (2 1 1); }
DICT
(cd "$d" && decomposePar > log.decomposePar 2>&1) || { echo "decomposePar failed"; tail "$d/log.decomposePar"; exit 1; }
(cd "$d" && $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.vela 2>&1) ||
    { echo "decomposed vela failed"; tail "$d/log.vela"; exit 1; }
(cd "$d" && reconstructPar -latestTime > log.reconstructPar 2>&1) ||
    { echo "reconstructPar failed"; tail "$d/log.reconstructPar"; exit 1; }
echo "== rutlandVortex2D decomposed on 2 processors (t = $t)"
python3 "$COMPARE" "$d/$t" "$c/$t" 1e-6 $fields || fail=1

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== rhoPimpleAdiabaticFoam validation gate passed"
