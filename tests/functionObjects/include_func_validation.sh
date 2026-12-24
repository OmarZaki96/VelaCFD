#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM.com #includeFunc in controlDict functions against OpenFOAM
# (functionObjectList::readFunctionObject), on icoFoam's cavity run to
# 0.1 s, writing at 0.05 s, with converged linear solves:
#
#   #includeFunc Q                    etc/caseDicts template, no arguments
#   #includeFunc mag(U)               positional argument -> field/fields
#   #includeFunc components(U)
#   #includeFunc "writeCellCentres"   quoted name
#   #includeFunc vortCase             <case>/system/vortCase, whose entries
#                                     sit in a sub-dictionary of that name
#   #includeFunc patchAverage(name=movingWall,p)
#                                     named argument added to the template
#
# The fields the function objects write (Q, mag(U), U components, C,
# vortCase's result) at both times must agree to 1e-9 of their largest
# magnitude, and the patchAverage table to 1e-9. Must-fail control: the
# VelaCFD copy includes mag(p) in place of Q, so Q is missing.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/functionObjects/include_func_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: include_func_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v icoFoam >/dev/null || { echo "OpenFOAM is not sourced (icoFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    # See hydrostatic_validation.sh: v1912 as packaged for Ubuntu aborts in
    # dictionary::digest() when a case has function objects.
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/icoFoam/cavity/cavity" ]; then TUT=$d/incompressible/icoFoam/cavity/cavity; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v icoFoam), tutorial: $TUT, work dir: $WORK"

# newCase dir firstFunction
newCase() {
    local c=$1
    rm -rf "${c:?}"
    cp -r "$TUT" "$c"
    chmod -R u+w "$c"
    foamDictionary -entry endTime -set 0.1 "$c/system/controlDict" >/dev/null
    foamDictionary -entry writeInterval -set 10 "$c/system/controlDict" >/dev/null
    foamDictionary -entry writePrecision -set 12 "$c/system/controlDict" >/dev/null
    # Converged linear solves, so that the flow agrees to round-off.
    foamDictionary -entry solvers.p -set "{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }" "$c/system/fvSolution" >/dev/null
    foamDictionary -entry solvers.pFinal -set "{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }" "$c/system/fvSolution" >/dev/null
    foamDictionary -entry solvers.U -set "{ solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }" "$c/system/fvSolution" >/dev/null
    cat >> "$c/system/controlDict" <<EOF
functions
{
    #includeFunc $2
    #includeFunc mag(U)
    #includeFunc components(U)
    #includeFunc "writeCellCentres"
    #includeFunc vortCase
    #includeFunc patchAverage(name=movingWall,p)
}
EOF
    cat > "$c/system/vortCase" <<'EOF'
vortCase
{
    type            vorticity;
    field           U;
    result          vortCase;
    writeControl    writeTime;
}
EOF
    (cd "$c" && blockMesh >log.blockMesh 2>&1)
}

fail=0
o=$WORK/openfoam
v=$WORK/vela
x=$WORK/control
newCase "$o" Q
newCase "$v" Q
newCase "$x" "mag(p)"
(cd "$o" && LD_PRELOAD=$PRELOAD icoFoam >log.icoFoam 2>&1) || { tail -20 "$o/log.icoFoam"; exit 1; }
for c in "$v" "$x"; do
    (cd "$c" && "$BUILD/vela" >log.vela 2>&1) || { tail -20 "$c/log.vela"; exit 1; }
done

fields="Q mag(U) Ux Uy Uz C Cx Cy Cz vortCase"
for t in 0.05 0.1; do
    python3 "$COMPARE" "$v/$t" "$o/$t" 1e-9 $fields || fail=1
done
table() { find "$1/postProcessing" -path "*patchAverage*" -name "*.dat" | head -1; }
python3 - "$(table "$v")" "$(table "$o")" <<'EOF' || fail=1
import sys
def rows(p):
    return [[float(x) for x in l.split()] for l in open(p) if l.strip() and not l.startswith("#")]
a, b = rows(sys.argv[1]), rows(sys.argv[2])
assert len(a) == len(b) and len(a) > 0, f"rows {len(a)} vs {len(b)}"
scale = max(abs(x) for r in b for x in r[1:]) or 1
d = max(abs(x - y) for r, s in zip(a, b) for x, y in zip(r, s))
print(f"patchAverage table: {len(a)} rows, max diff {d:.3e} (scale {scale:.3e})")
sys.exit(0 if d <= 1e-9 * scale else 1)
EOF

echo "== must-fail control (mag(p) in place of Q)"
if python3 "$COMPARE" "$x/0.1" "$o/0.1" 1e-9 Q >/dev/null 2>&1; then
    echo "FAIL: the control passed"
    fail=1
else
    echo "control fails as it should"
fi
[ "$fail" = 0 ] && echo "includeFunc validation PASSED" || { echo "includeFunc validation FAILED"; exit 1; }
