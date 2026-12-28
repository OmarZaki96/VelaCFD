#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of an OpenFOAM 13 multiphaseEuler fluid region beside a
# solid (foamMultiRun, regionSolvers { fluid multiphaseEuler; solid solid; })
# against stored OpenFOAM 13 results.
# Every phase temperature of the fluid has a multiphaseCoupledTemperature
# wall: the phase's alpha kappaEff deltaCoeffs on its own side, the other
# phases' and the solid's conductances on the other. The solid's
# coupledTemperature sees the sum over the phases. foamMultiRun runs the
# regions stage by stage (models, pre-predictor, momentum, energy of every
# region, pressure, transport) in each outer corrector; OpenFOAM 13 uses
# p_rghFinal on the last corrector of every outer corrector.
#
# Case: a 2-D channel (0.1 m x 0.02 m, 20x8 cells) of oil dispersed in water
# (alpha.oil 0.2, laminar, Schiller-Naumann drag, Ranz-Marshall heat
# transfer, gravity across the channel) over an aluminium plate (20x4
# cells at 360 K, base held there); the fluid starts at 300 K; inlet
# 0.01 m/s; 6 steps of 0.005 s with 2 outer correctors; tight linear
# solvers. Compared: T.oil, T.water and the solid's T relative to their
# largest change from the start, U.oil, U.water, alpha.oil and p_rgh
# relative to their ranges; tolerance 1e-8.
# A second case makes the water turbulent (kOmegaSST, eddyDiffusivity with
# Prt 1, alphat wall functions on the walls and a fixedValue 0 alphat at
# the inlet, which OpenFOAM 13's alphat = rho nut/Prt leaves alone); its
# reference is in turbulent/, with k.water compared too. It also runs two
# top-level function objects of the fluid region (region fluid): the
# water's wallHeatFlux (eddyDiffusivity: alpha (kappa + Cp alphat)
# snGrad(T), the coupled wall's snGrad from its mixed coefficients), whose
# wall values are compared, and writeObjects of rho.water and alphat.water
# (written under those names), and of OpenFOAM 13's stored thermo fields
# mu.water, psi.water and kappa.water (compared). A wallHeatFlux of the
# solid region (region solid: kappa snGrad(T), the coupled wall's from its
# coefficients, as read at the start) is compared on the walls and in its
# file (OpenFOAM 13's layout: min, max, Q and q per patch, a row at the
# start).
# A third case runs the laminar one decomposed on 2 processors (the fluid
# split in x, the solid in y, so processor 0 holds none of the solid's
# coupled faces and its fluid faces sample processor 1's), from OpenFOAM
# 13's decomposed input, against OpenFOAM 13's own 2-processor run.
# Skipped when mpirun is missing.
# Must-fail control: a run with the solid's kappa 190 (reference 200).
#
# The meshes (OpenFOAM 13 blockMesh + splitMeshRegions -cellZones) are
# stored with the reference. MAKE_REFERENCE=1 with OpenFOAM 13 sourced
# rewrites the stored reference.
#
# Usage: tests/cht/foundation_euler_region_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "foundation_euler_region_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_euler_region_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF0="$HERE/data/foundationEulerRegion"
REF=$REF0
TURB=0
END=0.03
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {  # <class> <object>
    printf 'FoamFile\n{\n    format      ascii;\n    class       %s;\n    object      %s;\n}\n' "$1" "$2"
}

# field <file> <class> <dimensions> <internal> <boundary entries>
field() {
    { header "$2" "$(basename "$1")"; printf 'dimensions %s;\ninternalField uniform %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    #includeEtc "caseDicts/setConstraintTypes"\n%s\n}\n' "$5"; } > "$1"
}

# setup <dir> <solid kappa>: everything but the region meshes.
setup() {
    local d=$1 kappa=$2
    rm -rf "${d:?}"
    mkdir -p "$d/system/fluid" "$d/system/solid" "$d/constant/fluid" "$d/constant/solid" "$d/0/fluid" "$d/0/solid"
    { header dictionary controlDict; cat <<'X'
regionSolvers
{
    fluid           multiphaseEuler;
    solid           solid;
}
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         0.03;
deltaT          0.005;
writeControl    timeStep;
writeInterval   6;
writeFormat     ascii;
writePrecision  15;
timePrecision   6;
X
      if [ "$TURB" = 1 ]; then cat <<'X'
functions
{
    waterWallHeatFlux
    {
        type            wallHeatFlux;
        libs            ("libfieldFunctionObjects.so");
        region          fluid;
        phase           water;
        writeControl    writeTime;
    }
    writeWater
    {
        type            writeObjects;
        libs            ("libutilityFunctionObjects.so");
        region          fluid;
        objects         (rho.water alphat.water mu.water psi.water kappa.water);
        writeControl    writeTime;
    }
    solidWallHeatFlux
    {
        type            wallHeatFlux;
        libs            ("libfieldFunctionObjects.so");
        region          solid;
        writeControl    writeTime;
    }
}
X
      fi
    } > "$d/system/controlDict"
    { header dictionary blockMeshDict; cat <<'X'
convertToMeters 0.01;
vertices
(
    (0 0 0)  (10 0 0)  (10 1 0)  (0 1 0)
    (0 0 1)  (10 0 1)  (10 1 1)  (0 1 1)
    (10 3 0) (0 3 0)   (10 3 1)  (0 3 1)
);
blocks
(
    hex (0 1 2 3 4 5 6 7) solid (20 4 1) simpleGrading (1 1 1)
    hex (3 2 8 9 7 6 10 11) fluid (20 8 1) simpleGrading (1 1 1)
);
boundary
(
    inlet  { type patch; faces ((3 7 11 9)); }
    outlet { type patch; faces ((2 8 10 6)); }
    top    { type wall; faces ((9 11 10 8)); }
    base   { type wall; faces ((0 1 5 4)); }
    solidSides { type wall; faces ((0 4 7 3) (1 2 6 5)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7) (3 9 8 2) (7 6 10 11)); }
);
X
    } > "$d/system/blockMeshDict"
    { header dictionary fvSchemes; echo; } > "$d/system/fvSchemes"
    { header dictionary fvSolution; echo "PIMPLE { nOuterCorrectors 2; }"; } > "$d/system/fvSolution"
    { header dictionary fvSchemes; cat <<'X'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default                         none;
    "div\(phi,alpha.*\)"            Gauss vanLeer;
    "div\(phir,alpha.*,alpha.*\)"   Gauss vanLeer;
    div(alphaRhoPhi,U)              Gauss upwind;
    div(phi,U)                      Gauss upwind;
    "div\(alphaRhoPhi,(h|e)\)"      Gauss upwind;
    div(alphaRhoPhi,K)              Gauss linear;
    div(alphaRhoPhi,(p|rho))        Gauss linear;
    div((((alpha*rho)*nuEff)*dev2(T(grad(U))))) Gauss linear;
    "div\(alphaRhoPhi,(k|omega)\)" Gauss upwind;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method meshWave; }
X
    } > "$d/system/fluid/fvSchemes"
    { header dictionary fvSolution; cat <<'X'
solvers
{
    "alpha.*" { nCorrectors 1; nSubCycles 1; }
    "p_rgh.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 2000; }
    "(U|e|k|omega).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 200; }
}
PIMPLE
{
    nCorrectors     1;
    nNonOrthogonalCorrectors 0;
    nEnergyCorrectors 1;
}
relaxationFactors { equations { ".*" 1; } }
X
    } > "$d/system/fluid/fvSolution"
    { header dictionary fvSchemes; cat <<'X'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
X
    } > "$d/system/solid/fvSchemes"
    { header dictionary fvSolution; cat <<'X'
solvers { "e.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 500; } }
PIMPLE { nNonOrthogonalCorrectors 0; }
X
    } > "$d/system/solid/fvSolution"
    { header dictionary phaseProperties; cat <<'X'
phases          (oil water);
oil
{
    type            purePhaseModel;
    diameterModel   constant;
    constantCoeffs { d 5e-4; }
    residualAlpha   1e-6;
}
water
{
    type            purePhaseModel;
    diameterModel   constant;
    constantCoeffs { d 1e-4; }
    residualAlpha   1e-6;
}
blending
{
    default
    {
        type            linear;
        minFullyContinuousAlpha.oil 0.7;
        minPartlyContinuousAlpha.oil 0.3;
        minFullyContinuousAlpha.water 0.7;
        minPartlyContinuousAlpha.water 0.3;
    }
}
surfaceTension { oil_water { type constant; sigma 0.03; } }
X
    } > "$d/constant/fluid/phaseProperties"
    { header dictionary momentumTransfer; cat <<'X'
drag
{
    oil_dispersedIn_water { type SchillerNaumann; }
    water_dispersedIn_oil { type SchillerNaumann; }
}
virtualMass {}
lift {}
wallLubrication {}
turbulentDispersion {}
X
    } > "$d/constant/fluid/momentumTransfer"
    { header dictionary heatTransfer; cat <<'X'
oil_dispersedIn_water { type RanzMarshall; residualAlpha 1e-4; }
water_dispersedIn_oil { type RanzMarshall; residualAlpha 1e-4; }
X
    } > "$d/constant/fluid/heatTransfer"
    # (name, molWeight, rho, Cv, mu, Pr)
    for p in "oil 160 850 1900 3e-3 60" "water 18 998 4180 1e-3 7"; do
        set -- $p
        { header dictionary "physicalProperties.$1"; cat <<X
thermoType
{
    type            heRhoThermo;
    mixture         pureMixture;
    transport       const;
    thermo          eConst;
    equationOfState rhoConst;
    specie          specie;
    energy          sensibleInternalEnergy;
}
mixture
{
    specie { molWeight $2; }
    equationOfState { rho $3; }
    thermodynamics { Cv $4; hf 0; }
    transport { mu $5; Pr $6; }
}
X
        } > "$d/constant/fluid/physicalProperties.$1"
        if [ "$TURB" = 1 ] && [ "$1" = water ]; then
            { header dictionary momentumTransport.water
              echo "simulationType RAS; RAS { model kOmegaSST; turbulence on; }"; } \
                > "$d/constant/fluid/momentumTransport.water"
            { header dictionary thermophysicalTransport.water
              echo "RAS { model eddyDiffusivity; Prt 1; }"; } \
                > "$d/constant/fluid/thermophysicalTransport.water"
        else
            { header dictionary "momentumTransport.$1"; echo "simulationType laminar;"; } \
                > "$d/constant/fluid/momentumTransport.$1"
        fi
    done
    { header uniformDimensionedVectorField g; printf 'dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n'; } \
        > "$d/constant/fluid/g"
    { header dictionary physicalProperties; cat <<X
thermoType
{
    type            heSolidThermo;
    mixture         pureMixture;
    transport       constIsoSolid;
    thermo          eConst;
    equationOfState rhoConst;
    specie          specie;
    energy          sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 27; }
    equationOfState { rho 2700; }
    transport { kappa $kappa; }
    thermodynamics { hf 0; Cv 900; }
}
X
    } > "$d/constant/solid/physicalProperties"
    local f=$d/0/fluid
    for ph in oil water; do
        local a=0.2 o=water
        [ $ph = water ] && a=0.8 && o=oil
        field "$f/alpha.$ph" volScalarField "[0 0 0 0 0 0 0]" $a "
    inlet  { type fixedValue; value uniform $a; }
    outlet { type inletOutlet; phi phi.$ph; inletValue uniform $a; value uniform $a; }
    \"(top|fluid_to_solid)\" { type zeroGradient; }"
        field "$f/U.$ph" volVectorField "[0 1 -1 0 0 0 0]" "(0.01 0 0)" "
    inlet  { type fixedValue; value uniform (0.01 0 0); }
    outlet { type pressureInletOutletVelocity; phi phi.$ph; value \$internalField; }
    \"(top|fluid_to_solid)\" { type noSlip; }"
        field "$f/T.$ph" volScalarField "[0 0 0 1 0 0 0]" 300 "
    inlet  { type fixedValue; value uniform 300; }
    outlet { type inletOutlet; phi phi.$ph; inletValue uniform 300; value uniform 300; }
    top    { type zeroGradient; }
    fluid_to_solid { type multiphaseCoupledTemperature; value \$internalField; }"
        : "$o"
    done
    if [ "$TURB" = 1 ]; then
        # The inlet's alphat stays as read (fixedValue 0): OpenFOAM 13's
        # alphat = rho nut/Prt leaves fixedValue patches alone.
        field "$f/k.water" volScalarField "[0 2 -2 0 0 0 0]" 1e-5 "
    inlet  { type fixedValue; value uniform 1e-5; }
    outlet { type inletOutlet; phi phi.water; inletValue uniform 1e-5; value uniform 1e-5; }
    \"(top|fluid_to_solid)\" { type kqRWallFunction; value uniform 1e-5; }"
        field "$f/omega.water" volScalarField "[0 0 -1 0 0 0 0]" 1 "
    inlet  { type fixedValue; value uniform 1; }
    outlet { type inletOutlet; phi phi.water; inletValue uniform 1; value uniform 1; }
    \"(top|fluid_to_solid)\" { type omegaWallFunction; value uniform 1; }"
        field "$f/nut.water" volScalarField "[0 2 -1 0 0 0 0]" 0 "
    \"(inlet|outlet)\" { type calculated; value uniform 0; }
    \"(top|fluid_to_solid)\" { type nutkWallFunction; value uniform 0; }"
        field "$f/alphat.water" volScalarField "[1 -1 -1 0 0 0 0]" 0 "
    inlet  { type fixedValue; value uniform 0; }
    outlet { type calculated; value uniform 0; }
    \"(top|fluid_to_solid)\" { type compressible::alphatWallFunction; Prt 0.85; value uniform 0; }"
    fi
    field "$f/p_rgh" volScalarField "[1 -1 -2 0 0 0 0]" 1e5 "
    outlet { type prghPressure; p \$internalField; value \$internalField; }
    \".*\"   { type fixedFluxPressure; value \$internalField; }"
    field "$f/p" volScalarField "[1 -1 -2 0 0 0 0]" 1e5 "
    \".*\"   { type calculated; value \$internalField; }"
    field "$d/0/solid/T" volScalarField "[0 0 0 1 0 0 0]" 360 "
    base       { type fixedValue; value uniform 360; }
    solidSides { type zeroGradient; }
    solid_to_fluid { type coupledTemperature; Tnbr T.water; value \$internalField; }"
}

MESHFILES="boundary faces owner neighbour points"

decomposeDict() {  # <file> <simple n>
    { header dictionary decomposeParDict
      printf 'numberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n %s; }\n' "$2"; } > "$1"
}
FIELDS="fluid/T.oil fluid/T.water solid/T fluid/U.oil fluid/U.water fluid/alpha.oil fluid/p_rgh"
# The turbulent case's writeObjects of OpenFOAM 13's stored thermo fields.
TURBFIELDS="fluid/mu.water fluid/psi.water fluid/kappa.water"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v foamMultiRun >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    rm -rf "${REF0:?}"
    for TURB in 0 1; do
        REF=$REF0
        [ $TURB = 1 ] && REF=$REF0/turbulent
        mkdir -p "$REF"
        setup "$WORK/ref$TURB" 200
        (cd "$WORK/ref$TURB" && blockMesh > log.blockMesh 2>&1 &&
            splitMeshRegions -cellZones -overwrite > log.splitMeshRegions 2>&1 &&
            foamMultiRun > log.foamMultiRun 2>&1)
        mkdir -p "$REF/fluid" "$REF/solid"
        fields=$FIELDS
        [ $TURB = 1 ] && fields="$FIELDS fluid/k.water fluid/wallHeatFlux.water $TURBFIELDS solid/wallHeatFlux"
        for f in $fields; do gzip -9 -n -c "$WORK/ref$TURB/$END/$f" > "$REF/$f.gz"; done
        [ $TURB = 1 ] && gzip -9 -n -c "$WORK/ref1/postProcessing/solid/solidWallHeatFlux/0/wallHeatFlux.dat" \
            > "$REF/solidWallHeatFlux.dat.gz"
    done
    # The decomposed case: OpenFOAM 13 decomposePar's processor meshes and
    # fields (input) and its 2-processor run (reference).
    TURB=0
    P=$WORK/refpar
    setup "$P" 200
    cp -r "$WORK/ref0/constant/fluid/polyMesh" "$P/constant/fluid/"
    cp -r "$WORK/ref0/constant/solid/polyMesh" "$P/constant/solid/"
    # One region at a time (OpenFOAM 13's decomposePar reads only
    # system/decomposeParDict): the fluid split in x, the solid in y.
    decomposeDict "$P/system/decomposeParDict" "(2 1 1)"
    (cd "$P" && decomposePar -region fluid > log.decomposePar.fluid 2>&1)
    decomposeDict "$P/system/decomposeParDict" "(1 2 1)"
    (cd "$P" && decomposePar -region solid > log.decomposePar.solid 2>&1)
    mkdir -p "$REF0/parallel"
    (cd "$P" && tar --sort=name --mtime=@0 --owner=0 --group=0 -czf "$REF0/parallel/case.tgz" processor0 processor1)
    (cd "$P" && mpirun -np 2 foamMultiRun -parallel > log.foamMultiRun 2>&1)
    for n in 0 1; do
        mkdir -p "$REF0/parallel/processor$n/fluid" "$REF0/parallel/processor$n/solid"
        for f in $FIELDS; do gzip -9 -n -c "$P/processor$n/$END/$f" > "$REF0/parallel/processor$n/$f.gz"; done
    done
    for r in fluid solid; do
        mkdir -p "$REF0/mesh/$r"
        for f in $MESHFILES; do gzip -9 -n -c "$WORK/ref0/constant/$r/polyMesh/$f" > "$REF0/mesh/$r/$f.gz"; done
    done
    echo "reference written to $REF0 (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

# run <dir> <solid kappa>
run() {
    setup "$1" "$2"
    for r in fluid solid; do
        mkdir -p "$1/constant/$r/polyMesh"
        for f in $MESHFILES; do gunzip -c "$REF0/mesh/$r/$f.gz" > "$1/constant/$r/polyMesh/$f"; done
    done
    (cd "$1" && OMP_NUM_THREADS=1 "$BUILD/vela" -strict > log.vela 2>&1) || {
        echo "   vela failed (see $1/log.vela)"
        tail -5 "$1/log.vela" || true
        return 1
    }
}

# compareWall <run dir> <field>: the field's non-uniform patch values
# relative to their largest magnitude, within 1e-8.
compareWall() {
    python3 - "$REF" "$1" "$END" "$2" <<'PY'
import gzip, re, sys
num = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")
def patches(text):
    body = text[text.index("boundaryField"):]
    out = []
    for m in re.finditer(r"value\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(([^)]*)\)", body):
        out += [float(x) for x in num.findall(m.group(2))]
    return out
ref, run, end, f = sys.argv[1:5]
a = patches(gzip.open(f"{ref}/{f}.gz", "rt").read())
b = patches(open(f"{run}/{end}/{f}").read())
if not a or len(a) != len(b):
    print(f"   {f}: {len(b)} wall values, reference {len(a)}"); sys.exit(1)
scale = max(abs(x) for x in a) or 1.0
d = max(abs(x - y) for x, y in zip(a, b)) / scale
print(f"   {f} (walls): max |diff| / {scale:.4g} = {d:.3e}")
sys.exit(0 if d <= 1e-8 else 1)
PY
}

# compareTable <run dir>: the solid's wallHeatFlux file (OpenFOAM 13
# layout: time, patch, min, max, Q, q; a row per wall patch at the start
# and at every write), each number within 1e-8 of max(|reference|, 1).
compareTable() {
    python3 - "$REF/solidWallHeatFlux.dat.gz" "$1/postProcessing/solid/solidWallHeatFlux/0/wallHeatFlux.dat" <<'PY'
import gzip, sys
a = gzip.open(sys.argv[1], "rt").read().splitlines()
b = open(sys.argv[2]).read().splitlines()
ok = len(a) == len(b) and [l for l in a if l.startswith("#")] == [l for l in b if l.startswith("#")]
d = 0.0
for x, y in zip(a, b):
    if x.startswith("#"): continue
    x, y = x.split("\t"), y.split("\t")
    ok = ok and len(x) == len(y) == 6 and x[1] == y[1]
    for u, v in zip(x[:1] + x[2:], y[:1] + y[2:]):
        d = max(d, abs(float(u) - float(v)) / max(abs(float(u)), 1.0))
print(f"   solid wallHeatFlux.dat: {len(b)} lines (reference {len(a)}), max rel diff {d:.3e}")
sys.exit(0 if ok and d <= 1e-8 else 1)
PY
}

# compare <run dir>: temperatures relative to their change from the start,
# the rest relative to their ranges, within 1e-8.
compare() {
    python3 - "$REF" "$1" "$END" $FIELDS <<'PY'
import gzip, re, sys
num = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")
def internal(text):
    body = text[text.index("internalField"):]
    body = body[: body.index("boundaryField")]
    m = re.search(r"List<\w+>\s*(\d+)\s*\(", body)
    if not m:  # uniform
        return [float(num.findall(body[len("internalField"):])[0])]
    return [float(x) for x in num.findall(body[m.end():])]
ref, run, end = sys.argv[1:4]
ok = True
for f in sys.argv[4:]:
    a = internal(gzip.open(f"{ref}/{f}.gz", "rt").read())
    b = internal(open(f"{run}/{end}/{f}").read())
    if len(a) != len(b):
        print(f"   {f}: {len(b)} values, reference {len(a)}"); ok = False; continue
    name = f.split("/")[1]
    t0 = 360.0 if f.startswith("solid") else 300.0
    scale = max(abs(x - t0) for x in a) if name.startswith("T") else (max(a) - min(a)) or 1.0
    d = max(abs(x - y) for x, y in zip(a, b)) / scale
    print(f"   {f}: max |diff| / {scale:.4g} = {d:.3e}")
    ok = ok and d <= 1e-8
sys.exit(0 if ok else 1)
PY
}

FAILED=""
echo "== reference: $REF, work dir: $WORK"
echo "-- oil and water over a heated plate (6 steps, 2 outer correctors)"
if run "$WORK/case" 200 && compare "$WORK/case"; then
    echo "   PASS"
else
    echo "   FAILED"
    FAILED="$FAILED case"
fi

echo "-- the same with turbulent water (kOmegaSST, eddyDiffusivity alphat, fixedValue inlet alphat)"
TURB=1
REF=$REF0/turbulent
SAVED=$FIELDS
FIELDS="$FIELDS fluid/k.water $TURBFIELDS"
if run "$WORK/turbulent" 200 && compare "$WORK/turbulent" && compareWall "$WORK/turbulent" fluid/wallHeatFlux.water &&
    compareWall "$WORK/turbulent" solid/wallHeatFlux && compareTable "$WORK/turbulent" &&
    grep -q "object *rho.water;" "$WORK/turbulent/$END/fluid/rho.water"; then
    echo "   PASS"
else
    echo "   FAILED"
    FAILED="$FAILED turbulent"
fi
TURB=0
REF=$REF0
FIELDS=$SAVED

echo "-- the laminar case decomposed on 2 processors (fluid split in x, solid in y)"
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
if ! command -v mpirun > /dev/null; then
    echo "   SKIPPED (mpirun not found)"
else
    P=$WORK/parallel
    setup "$P" 200
    tar xzf "$REF0/parallel/case.tgz" -C "$P"
    if (cd "$P" && OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.vela 2>&1); then
        pok=1
        for n in 0 1; do
            REF=$REF0/parallel/processor$n
            compare "$P/processor$n" || pok=0
        done
        REF=$REF0
        if [ $pok = 1 ]; then echo "   PASS"; else echo "   FAILED"; FAILED="$FAILED parallel"; fi
    else
        echo "   vela failed (see $P/log.vela)"
        tail -5 "$P/log.vela" || true
        FAILED="$FAILED parallel"
    fi
fi

echo "-- control: the solid's kappa 190 (must FAIL)"
if ! run "$WORK/control" 190; then
    FAILED="$FAILED control-run"
elif compare "$WORK/control" > "$WORK/control.log" 2>&1; then
    echo "   control: the comparison passed"
    FAILED="$FAILED control"
else
    echo "   control: FAILED as it must ($(sort -t= -k2 -g "$WORK/control.log" | tail -1 | sed 's/^ *//'))"
fi

if [ -n "$FAILED" ]; then
    echo "== foundation multiphaseEuler region validation: FAILED:$FAILED"
    exit 1
fi
echo "== foundation multiphaseEuler region validation: PASS"
