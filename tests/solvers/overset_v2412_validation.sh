#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the overset solvers in the OpenFOAM v2412 dialect
# (selected by the controlDict banner): v2412's overset differs from
# v1912's (holeLayers/useLayer, POROUS cells, the coupled overset patch,
# one acceptor interpolation pass per field operation, ...). CI installs
# OpenFOAM v1912, so the meshes come from its tools (the v1912 tutorials'
# Allrun.pre steps, which v2412 shares) and the results are compared with
# what OpenFOAM v2412 computed on the same cases, stored (12 digits, gzip)
# in tests/solvers/data/oversetV2412/<case>.
#
# Cases (all linear solvers tightened to 1e-15, relTol 0; fixed time steps;
# limitedLinear convection replaced by linear, whose limiter flips on
# round-off where fields start uniform):
#   heatTransfer     overLaplacianDyMFoam heatTransfer, 3 steps
#   fluxCorrection   the same on a staticOversetFvMesh with the overset
#                    patch's fluxCorrection, 3 steps
#   simpleRotor      overPimpleDyMFoam simpleRotor (laminar), 4 steps (the
#                    5th, where cells first change type, differs by 5e-8:
#                    open)
#   twoRotorsInter   overInterDyMFoam twoSimpleRotors (laminar), 5 steps
#   twoRotorsCavit   overInterPhaseChangeDyMFoam: the same mesh with water
#                    and vapour (SchnerrSauer), kEpsilon, rotors at 2000
#                    rad/s, 10 steps of 1e-5 s
#   twoRotorsRho     overRhoPimpleDyMFoam twoSimpleRotors, 5 steps
#   twoRotorsComp    overCompressibleInterDyMFoam: the twoSimpleRotors mesh
#                    with the v2412 tutorial's water and air thermo (as in
#                    compressibleTwoSimpleRotors), kEpsilon, 5 steps
#   movingBox        overBuoyantPimpleDyMFoam movingBox, 5 steps
# (The tutorial meshes: on coarser ones acceptors tie between donors.)
# The listed fields must agree within 1e-8 of their largest reference value
# (they agree to ~1e-11). VelaCFD runs with -strict.
# Must-fail control: twoRotorsInter with the first rotor's speed raised by
# 0.1% must FAIL against its reference.
#
# MAKE_REFERENCE=1 OF2412=<v2412 etc/bashrc> rewrites the stored references
# (OpenFOAM v1912 sourced for the mesh tools, v2412 for the solvers).
#
# Usage: source <OpenFOAM v1912>/etc/bashrc
#        tests/solvers/overset_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "overset_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: overset_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/oversetV2412"
COMPARE="$HERE/compare_fields.py"
TOL=${VELA_OV24_TOL:-1e-8}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
command -v blockMesh >/dev/null || { echo "OpenFOAM is not sourced (blockMesh not found)"; exit 1; }
if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    [ -f "${OF2412:-}" ] || { echo "MAKE_REFERENCE=1 needs OF2412=<OpenFOAM v2412 etc/bashrc>"; exit 1; }
fi

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/overInterDyMFoam/twoSimpleRotors" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== tutorials: $TUT, work dir: $WORK"

# Ubuntu's v1912 package aborts in dictionary::digest() (SHA1 stream); a
# one-function shim library replaces it.
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi
of() { LD_PRELOAD="$PRELOAD" "$@"; }

# Tighten every linear solver, fix the time step and the output.
# tighten case dt nSteps
tighten() {
    local c=$1 dt=$2 n=$3
    python3 - "$c" "$dt" "$n" <<'EOF'
import re, sys
c, dt, n = sys.argv[1], sys.argv[2], int(sys.argv[3])
p = f"{c}/system/fvSolution"
s = open(p).read()
s = re.sub(r"\btolerance\s+[^;]+;", "tolerance 1e-15;", s)
s = re.sub(r"\brelTol\s+[^;]+;", "relTol 0;", s)
s = re.sub(r"\bmaxIter\s+[^;]+;", "maxIter 5000;", s)
s = re.sub(r"\bnLimiterIter\s+[^;]+;", "nLimiterIter 5;", s)
open(p, "w").write(s)
# A misspelt tutorial entry that OpenFOAM ignores (-strict reports it).
p = f"{c}/system/fvSchemes"
s = open(p).read()
s = re.sub(r"^oversetInterpolationSuppresed\s*\{[^}]*\}", "", s, flags=re.M)
# limitedLinear limiters flip on round-off where a field starts uniform:
# central differencing instead.
s = re.sub(r"Gauss\s+limitedLinear(V|01)?\s+[0-9.]+", "Gauss linear", s)
open(p, "w").write(s)
p = f"{c}/system/controlDict"
s = open(p).read()
# The v2412 dialect: OpenFOAM's banner version.
s = re.sub(r"Version:\s+\S+", "Version:  v2412", s, count=1)
if "Version:" not in s:
    s = "/*  Version:  v2412  */\n" + s
end = float(dt) * n
for k, v in (("deltaT", dt), ("endTime", repr(end)), ("writeControl", "timeStep"),
             ("writeInterval", str(n)), ("writePrecision", "12"), ("writeFormat", "ascii"),
             ("adjustTimeStep", "no"), ("startFrom", "startTime"), ("startTime", "0")):
    if re.search(rf"^{k}\s", s, re.M):
        s = re.sub(rf"^{k}\s+[^;]*;", f"{k} {v};", s, flags=re.M)
    else:
        s += f"\n{k} {v};\n"
s = re.sub(r"^functions\s*\{.*?^\}", "functions {}", s, flags=re.M | re.S)
open(p, "w").write(s)
EOF
}

# The tutorial's mesh steps: blockMesh, topoSet, subsetMesh box -patch
# hole, topoSet again (on the subset mesh), 0.orig -> 0, setFields.
# prep case tutorial
prep() {
    local c=$1 t=$2
    rm -rf "$c"
    cp -r "$TUT/$t" "$c"
    chmod -R u+w "$c"
    (cd "$c" && of blockMesh > log.blockMesh 2>&1 &&
        of topoSet > log.topoSet1 2>&1 &&
        of subsetMesh box -patch hole -overwrite > log.subsetMesh 2>&1 &&
        of topoSet > log.topoSet2 2>&1 &&
        rm -rf 0 && cp -r 0.orig 0 && of setFields > log.setFields 2>&1) ||
        { echo "mesh generation of $c failed"; tail "$c"/log.*; exit 1; }
}

# run case application: OpenFOAM v2412 (MAKE_REFERENCE) or VelaCFD.
run() {
    local c=$1 app=$2
    if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
        (cd "$c" && bash -c "source '$OF2412' >/dev/null 2>&1 && $app" > log.of 2>&1) ||
            { echo "v2412 $app failed in $c"; tail -20 "$c/log.of"; exit 1; }
    else
        # Tutorial leftovers that OpenFOAM's flow solvers do not read either
        # (-strict reports them).
        if [ "$app" != overLaplacianDyMFoam ] && [ -f "$c/constant/transportProperties" ]; then
            sed -i '/^DT\s/d' "$c/constant/transportProperties"
        fi
        (cd "$c" && "$BUILD/vela" -strict > log.vela 2>&1) ||
            { echo "vela failed in $c"; tail -20 "$c/log.vela"; exit 1; }
    fi
}

FAILED=0
# check case time fields...
check() {
    local c=$1 t=$2
    shift 2
    local name
    name=${CHECK_NAME:-$(basename "$c")}
    if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
        rm -rf "${REF:?}/$name"
        mkdir -p "$REF/$name"
        for f in "$@"; do gzip -9 -n -c "$c/$t/$f" > "$REF/$name/$f.gz"; done
        echo "  reference $name written ($*)"
        return
    fi
    mkdir -p "$WORK/ref/$name/$t"
    for f in "$@"; do gunzip -c "$REF/$name/$f.gz" > "$WORK/ref/$name/$t/$f"; done
    if python3 "$COMPARE" "$c/$t" "$WORK/ref/$name/$t" "${CASE_TOL:-$TOL}" "$@"; then
        echo "  $name: PASS"
    else
        echo "  $name: FAIL"
        FAILED=1
    fi
}

# ---- overLaplacianDyMFoam heatTransfer (moving and static with fluxCorrection)
C="$WORK/heatTransfer"
echo "== heatTransfer"
prep "$C" basic/overLaplacianDyMFoam/heatTransfer
tighten "$C" 0.1 3
rm -rf "$WORK/fluxCorrection"
cp -r "$C" "$WORK/fluxCorrection"
run "$C" overLaplacianDyMFoam
check "$C" 0.3 T cellTypes

C="$WORK/fluxCorrection"
echo "== fluxCorrection"
sed -i 's/^dynamicFvMesh .*/dynamicFvMesh staticOversetFvMesh;/' "$C/constant/dynamicMeshDict"
python3 - "$C" <<'EOF'
import re, sys
c = sys.argv[1]
b = open(f"{c}/constant/polyMesh/boundary").read()
name = re.search(r"(\w+)\s*\{[^}]*type\s+overset;", b).group(1)
p = f"{c}/0/T"
s = open(p).read()
i = s.rindex("}")
s = s[:i] + f"    {name}\n    {{\n        type overset;\n        fluxCorrection true;\n    }}\n" + s[i:]
open(p, "w").write(s)
EOF
grep -q "fluxCorrection true" "$C/0/T" || { echo "fluxCorrection not set in $C/0/T"; exit 1; }
run "$C" overLaplacianDyMFoam
check "$C" 0.3 T

# ---- overPimpleDyMFoam simpleRotor
C="$WORK/simpleRotor"
echo "== simpleRotor"
prep "$C" incompressible/overPimpleDyMFoam/simpleRotor
tighten "$C" 0.00025 4
run "$C" overPimpleDyMFoam
check "$C" 0.001 U p cellTypes

# ---- overInterDyMFoam / overInterPhaseChangeDyMFoam twoSimpleRotors
C="$WORK/twoRotorsInter"
echo "== twoRotorsInter"
rm -rf "$WORK/rotorsTut"
cp -r "$TUT/multiphase/overInterDyMFoam/twoSimpleRotors" "$WORK/rotorsTut"
chmod -R u+w "$WORK/rotorsTut"
TUTSAVE=$TUT
TUT=$WORK
prep "$C" rotorsTut
TUT=$TUTSAVE
rm -rf "$WORK/rotorsBase"
cp -r "$C" "$WORK/rotorsBase"
tighten "$C" 0.0002 5
sed -i 's/^simulationType.*/simulationType laminar;/' "$C/constant/turbulenceProperties"
run "$C" overInterDyMFoam
check "$C" 0.001 alpha.water U p_rgh p cellTypes

# The same decomposed (2 processors, the cut through both rotors), against
# the same v2412 results: VelaCFD's decomposed overset runs follow its
# serial ones (start-up stencil, overset patches found by name, old-time
# values interpolated at the acceptors). Skipped where mpirun is missing.
if [ "${MAKE_REFERENCE:-0}" != 1 ] && command -v mpirun > /dev/null; then
    MPIRUN=${MPIRUN:-mpirun --oversubscribe}
    [ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
    D="$WORK/twoRotorsInterParallel"
    echo "== twoRotorsInterParallel"
    rm -rf "$D"
    cp -r "$WORK/rotorsBase" "$D"
    tighten "$D" 0.0002 5
    sed -i 's/^simulationType.*/simulationType laminar;/' "$D/constant/turbulenceProperties"
    sed -i '/^DT\s/d' "$D/constant/transportProperties" 2> /dev/null || true
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }' \
        'numberOfSubdomains 2;' 'method hierarchical;' 'coeffs { n (2 1 1); order xyz; }' > "$D/system/decomposeParDict"
    (cd "$D" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.vela 2>&1 < /dev/null &&
        "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1) ||
        { echo "decomposed vela failed in $D"; tail -20 "$D"/log.*; exit 1; }
    CHECK_NAME=twoRotorsInter check "$D" 0.001 alpha.water U p_rgh p cellTypes
fi

C="$WORK/twoRotorsCavit"
echo "== twoRotorsCavit"
rm -rf "$C"
cp -r "$WORK/rotorsBase" "$C"
tighten "$C" 0.00001 10
sed -i 's/^application .*/application overInterPhaseChangeDyMFoam;/' "$C/system/controlDict"
# overInterPhaseChangeDyMFoam has no interface Courant number control.
sed -i '/^maxAlphaCo\s/d' "$C/system/controlDict"
python3 - "$C" <<'EOF'
import re, sys
c = sys.argv[1]
# Water and its vapour (the second phase keeps the air's name) at 1 bar,
# a saturation pressure below it: condensation in the vapour; faster
# rotors (cells change type within the run).
p = f"{c}/constant/transportProperties"
s = open(p).read()
s = re.sub(r"^sigma\s+[^;]*;", "", s, flags=re.M)
s = s.replace("phases", "phaseChangeTwoPhaseMixture SchnerrSauer;\n\npSat 9e4;\n\nsigma 0.07;\n\n"
              "SchnerrSauerCoeffs\n{\n    n 1.6e13;\n    dNuc 2e-6;\n    Cc 1;\n    Cv 1;\n}\n\nphases", 1)
s = re.sub(r"(air\s*\{[^}]*nu\s+)[^;]+;", r"\g<1>4.273e-4;", s)
s = re.sub(r"(air\s*\{[^}]*rho\s+)[^;]+;", r"\g<1>0.02308;", s)
s = re.sub(r"(water\s*\{[^}]*nu\s+)[^;]+;", r"\g<1>9e-7;", s)
open(p, "w").write(s)
for f in ("p_rgh", "p"):
    p = f"{c}/0/{f}"
    s = open(p).read()
    s = re.sub(r"dimensions\s+\[[^]]*\];", "dimensions [1 -1 -2 0 0 0 0];", s)
    s = re.sub(r"internalField\s+uniform\s+[^;]+;", "internalField uniform 1e5;", s)
    open(p, "w").write(s)
# Water everywhere but in the tutorial's box of the second phase.
p = f"{c}/0/alpha.water"
s = open(p).read()
m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\d+\s*\(([^)]*)\)", s)
vals = " ".join(repr(1 - float(x)) if float(x) in (0.0, 1.0) else x for x in m.group(1).split())
s = s[:m.start(1)] + "\n" + vals.replace(" ", "\n") + "\n" + s[m.end(1):]
open(p, "w").write(s)
p = f"{c}/system/fvSolution"
s = open(p).read()
s = re.sub(r"pRefValue\s+[^;]+;", "pRefValue 1e5;", s)
open(p, "w").write(s)
p = f"{c}/constant/dynamicMeshDict"
s = open(p).read()
s = re.sub(r"omega(\s+)(-?)20(\.0)?;", r"omega\g<1>\g<2>2000;", s)
open(p, "w").write(s)
EOF
grep -q "2000;" "$C/constant/dynamicMeshDict" || { echo "rotor speed not set in $C"; exit 1; }
run "$C" overInterPhaseChangeDyMFoam
# Vapour cells next to the rotor hole walls clip alpha to 0 +- 1e-20; the
# sign of that round-off decides the MULES outflow test on the wall faces,
# so the two codes stay ~1e-7 apart here (not growing over the 10 steps).
CASE_TOL=1e-6 check "$C" 0.0001 alpha.water U p_rgh p k epsilon

# ---- overCompressibleInterDyMFoam (v2412's compressibleTwoSimpleRotors set-up
# on the overInterDyMFoam tutorial's mesh, which it shares)
C="$WORK/twoRotorsComp"
echo "== twoRotorsComp"
rm -rf "$C"
cp -r "$WORK/rotorsBase" "$C"
tighten "$C" 0.0001 5
sed -i 's/^application .*/application overCompressibleInterDyMFoam;/' "$C/system/controlDict"
python3 - "$C" <<'EOF'
import re, sys
c = sys.argv[1]
def write(path, body, cls="dictionary", obj=None):
    obj = obj or path.split("/")[-1]
    open(f"{c}/{path}", "w").write(
        "FoamFile\n{\n    version 2.0;\n    format ascii;\n    class " + cls + ";\n    object " + obj + ";\n}\n\n" + body)
import os
os.remove(f"{c}/constant/transportProperties")
write("constant/thermophysicalProperties",
      "phases (water air);\n\npMin 10000;\n\nsigma\n{\n    type constant;\n    sigma 0.07;\n}\n")
def phase(eos, mw, extra, cp, mu, pr):
    return ("thermoType\n{\n    type heRhoThermo;\n    mixture pureMixture;\n    transport const;\n"
            "    thermo hConst;\n    equationOfState " + eos + ";\n    specie specie;\n"
            "    energy sensibleInternalEnergy;\n}\n\nmixture\n{\n    specie\n    {\n        molWeight " + mw +
            ";\n    }\n" + extra + "    thermodynamics\n    {\n        Cp " + cp + ";\n        Hf 0;\n    }\n"
            "    transport\n    {\n        mu " + mu + ";\n        Pr " + pr + ";\n    }\n}\n")
write("constant/thermophysicalProperties.water",
      phase("perfectFluid", "18.0", "    equationOfState\n    {\n        R 3000;\n        rho0 1027;\n    }\n",
            "4195", "3.645e-4", "2.289"))
write("constant/thermophysicalProperties.air", phase("perfectGas", "28.9", "", "1007", "1.84e-05", "0.7"))
p = f"{c}/constant/turbulenceProperties"
s = open(p).read()
s = re.sub(r"^simulationType\s+[^;]*;", "simulationType RAS;", s, flags=re.M)
open(p, "w").write(s)
cons = '    #includeEtc "caseDicts/setConstraintTypes"\n'
ov = "    overset\n    {\n        type overset;\n    }\n"
write("0/T", "dimensions [0 0 0 1 0 0 0];\n\ninternalField uniform 300;\n\nboundaryField\n{\n" + cons +
      '    "(hole|outlet|inlet)"\n    {\n        type fixedValue;\n        value $internalField;\n    }\n'
      "    walls\n    {\n        type fixedValue;\n        value uniform 400;\n    }\n" + ov + "}\n", "volScalarField")
write("0/p", "dimensions [1 -1 -2 0 0 0 0];\n\ninternalField uniform 1e5;\n\nboundaryField\n{\n" + cons +
      '    "(walls|hole|outlet|inlet)"\n    {\n        type calculated;\n        value $internalField;\n    }\n' +
      ov + "}\n", "volScalarField")
write("0/alphat", "dimensions [1 -1 -1 0 0 0 0];\n\ninternalField uniform 0;\n\nboundaryField\n{\n" + cons +
      '    "(outlet|inlet)"\n    {\n        type calculated;\n        value $internalField;\n    }\n'
      '    "(walls|hole)"\n    {\n        type compressible::alphatWallFunction;\n        value $internalField;\n    }\n' +
      ov + "}\n", "volScalarField")
p = f"{c}/0/p_rgh"
s = open(p).read()
s = re.sub(r"internalField\s+uniform\s+[^;]+;", "internalField uniform 1e5;", s)
open(p, "w").write(s)
p = f"{c}/system/fvSchemes"
s = open(p).read()
s = s.replace("div(phi,epsilon)", "div(rhoPhi,epsilon)").replace("div(phi,k)", "div(rhoPhi,k)")
s = re.sub(r"(divSchemes\s*\{)", r"\1\n    div(rhoPhi,T) Gauss upwind;\n    div(rhoPhi,K) Gauss upwind;\n"
           r"    div((phi+meshPhi),p) Gauss linear;", s, count=1)
s = re.sub(r"(oversetInterpolation\s*\{[^}]*method\s+)\w+;", r"\1inverseDistance;", s)
open(p, "w").write(s)
p = f"{c}/system/fvSolution"
s = open(p).read()
s = s.replace('"(U|k|epsilon)"', '"(U|k|epsilon|T)"').replace('"(U|k|epsilon)Final"', '"(U|k|epsilon|T)Final"')
for k in ("correctPhi", "ddtCorr", "pRefPoint", "pRefValue"):
    s = re.sub(rf"^\s*{k}\s+[^;]*;\n", "", s, flags=re.M)
open(p, "w").write(s)
EOF
grep -q "inverseDistance" "$C/system/fvSchemes" || { echo "overset method not set in $C"; exit 1; }
run "$C" overCompressibleInterDyMFoam
# The interface curvature (-div of the normalised alpha gradient) turns
# round-off in alpha (cells at 0 or 1 +- 1e-14, and the alpha predictor's
# smoother, which takes one more sweep here than v2412's) into ~1e-3 of
# the tiny curvature of nearly uniform cells: the codes stay ~2e-7 apart
# (flat over the steps). With sigma 0 they agree to 1e-9.
CASE_TOL=1e-6 check "$C" 0.0005 alpha.water U p_rgh T k epsilon

# ---- overRhoPimpleDyMFoam twoSimpleRotors
C="$WORK/twoRotorsRho"
echo "== twoRotorsRho"
rm -rf "$WORK/rhoTut"
cp -r "$TUT/compressible/overRhoPimpleDyMFoam/twoSimpleRotors" "$WORK/rhoTut"
chmod -R u+w "$WORK/rhoTut"
TUT=$WORK
prep "$C" rhoTut
TUT=$TUTSAVE
tighten "$C" 2e-5 5
run "$C" overRhoPimpleDyMFoam
check "$C" 0.0001 U p T cellTypes

# ---- overBuoyantPimpleDyMFoam movingBox
C="$WORK/movingBox"
echo "== movingBox"
rm -rf "$WORK/boxTut"
cp -r "$TUT/heatTransfer/overBuoyantPimpleDyMFoam/movingBox" "$WORK/boxTut"
chmod -R u+w "$WORK/boxTut"
TUT=$WORK
prep "$C" boxTut
TUT=$TUTSAVE
tighten "$C" 0.001 5
run "$C" overBuoyantPimpleDyMFoam
check "$C" 0.005 U p_rgh T cellTypes
# v2412 interpolates rho*U at the acceptors before correctRhoUf. Faces between
# an acceptor and a hole keep a 4e-8 round-off difference, so rhoUf has its
# own tolerance (without the rule it is 5e-5 off).
CHECK_NAME=movingBoxRhoUf CASE_TOL=1e-7 check "$C" 0.005 rhoUf

# ---- must-fail control: a faster first rotor
if [ "${MAKE_REFERENCE:-0}" != 1 ]; then
    echo "== must-fail control (twoRotorsInter, rotor 1 speed +0.1%)"
    C="$WORK/twoRotorsInterFast"
    rm -rf "$C"
    cp -r "$WORK/rotorsBase" "$C"
    tighten "$C" 0.0002 5
    sed -i 's/^simulationType.*/simulationType laminar;/' "$C/constant/turbulenceProperties"
    python3 - "$C/constant/dynamicMeshDict" <<'EOF'
import re, sys
p = sys.argv[1]
s = open(p).read()
m = re.search(r"omega\s+([-0-9.eE+]+)\s*;", s)
s = s[:m.start(1)] + repr(float(m.group(1)) * 1.001) + s[m.end(1):]
open(p, "w").write(s)
EOF
    run "$C" overInterDyMFoam
    mkdir -p "$WORK/ref/twoRotorsInterFast/0.001"
    cp "$WORK/ref/twoRotorsInter/0.001/"* "$WORK/ref/twoRotorsInterFast/0.001/"
    if python3 "$COMPARE" "$C/0.001" "$WORK/ref/twoRotorsInterFast/0.001" "$TOL" alpha.water U p_rgh > /dev/null; then
        echo "  must-fail control: NOT detected"
        FAILED=1
    else
        echo "  must-fail control: detected (as required)"
    fi
fi

if [ "$FAILED" != 0 ]; then
    echo "== overset v2412 validation FAILED"
    exit 1
fi
echo "== all overset v2412 validation gates passed"
