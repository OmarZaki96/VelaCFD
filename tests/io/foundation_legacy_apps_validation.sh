#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's legacy applications (an OpenFOAM 13 case,
# openfoam.org banner, no foamRun module, run with -solver <application>)
# against stored OpenFOAM 13 results (CI installs OpenFOAM v1912 only).
# Such a run uses OpenFOAM 13's libraries with the application's own
# algorithm:
#   - lap: laplacianFoam on a block with warped faces: OpenFOAM 13's face
#     centres (face::areaAndCentre, projected-area weights) and DT from
#     constant/physicalProperties; 3 steps;
#   - porous: rhoPorousSimpleFoam (implicit porosity in a cellZone, RAS
#     kEpsilon) with OpenFOAM 13 fvConstraints (limitPressure,
#     fixedTemperature in the zone): OpenFOAM 13's thermo (Avogadro
#     constant), RAS and stress forms, alphat from thermophysicalTransport
#     predict(), alphaEff = kappa/Cv + alphat, phiHbyA =
#     interpolate(rho)*flux(HbyA); 3 iterations;
#   - adjoint: adjointShapeOptimisationFoam (OpenFOAM 13's name), RAS
#     kEpsilon, adjoint outlet conditions; 3 iterations.
#   - porous14: the porous case with OpenFOAM 14's banner, against OpenFOAM
#     14 (the legacy application's own energy equation, fvc::div(phi, Ekp)).
# Must-fail control: lap with DT x 1.001.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored OpenFOAM 13
# references; MAKE_REFERENCE=14 with OpenFOAM 14 sourced rewrites porous14's.
#
# Usage: tests/io/foundation_legacy_apps_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_legacy_apps_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_legacy_apps_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationLegacyApps"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_LEGACY_TOL:-1e-9}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

# setUp <dir> <case> [DT] [version]: writes the case (every file with
# OpenFOAM 13's banner, or 14's, which is what marks the case's release).
setUp() {
    rm -rf "$1"
    python3 - "$1" "$2" "${3:-0.5}" "${4:-13}" <<'PY'
import os, sys
d, case, dt, ver = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
BANNER = ("/*--------------------------------*- C++ -*----------------------------------*\\\n"
          "  =========                 |\n"
          "  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox\n"
          "   \\\\    /   O peration     | Website:  https://openfoam.org\n"
          "    \\\\  /    A nd           | Version:  %s\n" % ver +
          "     \\\\/     M anipulation  |\n"
          "\\*---------------------------------------------------------------------------*/\n")
def w(rel, cls, body):
    p = os.path.join(d, rel); os.makedirs(os.path.dirname(p), exist_ok=True)
    obj = os.path.basename(rel)
    with open(p, "w") as f:
        f.write(BANNER + "FoamFile { format ascii; class %s; object %s; }\n" % (cls, obj) + body + "\n")
def field(name, cls, dims, internal, bcs):
    w("0/" + name, cls, "dimensions %s;\ninternalField %s;\nboundaryField\n{\n%s\n}" %
      (dims, internal, "\n".join("    %s { %s }" % kv for kv in bcs)))
def control(end, extra=""):
    w("system/controlDict", "dictionary",
      "startFrom startTime; startTime 0; stopAt endTime; endTime %s; deltaT 1;\n"
      "writeControl timeStep; writeInterval 3; writeFormat ascii; writePrecision 17;\n"
      "writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;%s" % (end, extra))
tight = "tolerance 1e-15; relTol 0; maxIter 5000;"
if case == "lap":
    # One block, vertex 6 moved off its planes: warped faces.
    w("system/blockMeshDict", "dictionary", """convertToMeters 1;
vertices ((0 0 0) (1 0 0) (1.4 0.9 -0.4) (0 1 0) (0 0 1) (1 0 1) (1.6 1.5 1.7) (-0.3 1 1.2));
blocks (hex (0 1 2 3 4 5 6 7) (6 6 6) simpleGrading (1 2 0.5));
boundary
(
    hot { type wall; faces ((0 4 7 3)); }
    cold { type wall; faces ((2 6 5 1)); }
    sides { type wall; faces ((0 3 2 1) (4 5 6 7) (3 7 6 2) (1 5 4 0)); }
);""")
    w("system/controlDict", "dictionary",
      "startFrom startTime; startTime 0; stopAt endTime; endTime 0.03; deltaT 0.01;\n"
      "writeControl timeStep; writeInterval 3; writeFormat ascii; writePrecision 17;\n"
      "writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;")
    w("system/fvSchemes", "dictionary", """ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default none; laplacian(DT,T) Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }""")
    w("system/fvSolution", "dictionary", "solvers { T { solver PCG; preconditioner DIC; %s } }\n"
      "SIMPLE { nNonOrthogonalCorrectors 2; }" % tight)
    w("constant/physicalProperties", "dictionary", "DT DT [0 2 -1 0 0 0 0] %s;" % dt)
    field("T", "volScalarField", "[0 0 0 1 0 0 0]", "uniform 273",
          [("hot", "type fixedValue; value uniform 573;"), ("cold", "type fixedValue; value uniform 273;"),
           ("sides", "type zeroGradient;")])
else:
    # A 2-D channel: an open block then (porous) a porosity block.
    w("system/blockMeshDict", "dictionary", """convertToMeters 1;
vertices ((0 0 0) (1 0 0) (1.5 0 0) (0 0.2 0) (1 0.2 0) (1.5 0.2 0)
          (0 0 0.1) (1 0 0.1) (1.5 0 0.1) (0 0.2 0.1) (1 0.2 0.1) (1.5 0.2 0.1));
blocks (hex (0 1 4 3 6 7 10 9) (20 8 1) simpleGrading (1 1 1)
        hex (1 2 5 4 7 8 11 10) porosity (10 8 1) simpleGrading (1 1 1));
boundary
(
    inlet { type patch; faces ((0 6 9 3)); }
    outlet { type patch; faces ((2 5 11 8)); }
    upperWall { type wall; faces ((3 9 10 4) (4 10 11 5)); }
    lowerWall { type wall; faces ((0 1 7 6) (1 2 8 7)); }
    frontAndBack { type empty; faces ((0 3 4 1) (1 4 5 2) (6 7 10 9) (7 8 11 10)); }
);""")
    control(3)
    def bcs(inlet, outlet, wallbc):
        return [("inlet", inlet), ("outlet", outlet), ("upperWall", wallbc), ("lowerWall", wallbc),
                ("frontAndBack", "type empty;")]
    field("k", "volScalarField", "[0 2 -2 0 0 0 0]", "uniform 0.375",
          bcs("type fixedValue; value uniform 0.375;", "type zeroGradient;",
              "type kqRWallFunction; value uniform 0.375;"))
    field("epsilon", "volScalarField", "[0 2 -3 0 0 0 0]", "uniform 14.855",
          bcs("type fixedValue; value uniform 14.855;", "type zeroGradient;",
              "type epsilonWallFunction; value uniform 14.855;"))
    field("nut", "volScalarField", "[0 2 -1 0 0 0 0]", "uniform 0",
          bcs("type calculated; value uniform 0;", "type calculated; value uniform 0;",
              "type nutkWallFunction; value uniform 0;"))
    w("constant/momentumTransport", "dictionary", "simulationType RAS;\nRAS { model kEpsilon; turbulence on; }")
    if case == "adjoint":
        field("U", "volVectorField", "[0 1 -1 0 0 0 0]", "uniform (0 0 0)",
              bcs("type fixedValue; value uniform (10 0 0);",
                  "type inletOutlet; inletValue uniform (0 0 0); value uniform (0 0 0);", "type noSlip;"))
        field("Ua", "volVectorField", "[0 1 -1 0 0 0 0]", "uniform (0 0 0)",
              bcs("type fixedValue; value uniform (-1 0 0);",
                  "type adjointOutletVelocity; value uniform (0 0 0);", "type noSlip;"))
        field("p", "volScalarField", "[0 2 -2 0 0 0 0]", "uniform 0",
              bcs("type zeroGradient;", "type fixedValue; value uniform 0;", "type zeroGradient;"))
        field("pa", "volScalarField", "[0 2 -2 0 0 0 0]", "uniform 0",
              bcs("type zeroGradient;", "type adjointOutletPressure; value uniform 0;", "type zeroGradient;"))
        w("constant/physicalProperties", "dictionary",
          "viscosityModel constant;\nnu [0 2 -1 0 0 0 0] 1e-5;\n"
          "lambda lambda [0 -2 1 0 0 0 0] 1e5;\nalphaMax alphaMax [0 0 -1 0 0 0 0] 200.0;")
        w("system/fvSchemes", "dictionary", """ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) bounded Gauss upwind;
    div(phi,k) bounded Gauss upwind;
    div(phi,epsilon) bounded Gauss upwind;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
    div(-phi,Ua) bounded Gauss upwind;
    div((nuEff*dev2(T(grad(Ua))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }""")
        w("system/fvSolution", "dictionary", """solvers
{
    "(p|pa)" { solver PCG; preconditioner DIC; %s }
    "(U|Ua|k|epsilon)" { solver smoothSolver; smoother symGaussSeidel; %s }
}
SIMPLE { nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
relaxationFactors
{
    fields { "(p|pa)" 0.3; alpha 0.1; }
    equations { "(U|Ua)" 0.7; "(k|epsilon)" 0.7; }
}""" % (tight, tight))
    else:
        field("U", "volVectorField", "[0 1 -1 0 0 0 0]", "uniform (0 0 0)",
              bcs("type fixedValue; value uniform (5 0 0);",
                  "type inletOutlet; inletValue uniform (0 0 0); value uniform (0 0 0);", "type noSlip;"))
        field("p", "volScalarField", "[1 -1 -2 0 0 0 0]", "uniform 1e5",
              bcs("type zeroGradient;", "type fixedValue; value uniform 1e5;", "type zeroGradient;"))
        field("T", "volScalarField", "[0 0 0 1 0 0 0]", "uniform 293",
              bcs("type fixedValue; value uniform 293;",
                  "type inletOutlet; inletValue uniform 293; value uniform 293;", "type zeroGradient;"))
        field("alphat", "volScalarField", "[1 -1 -1 0 0 0 0]", "uniform 0",
              bcs("type calculated; value uniform 0;", "type calculated; value uniform 0;",
                  "type compressible::alphatWallFunction; Prt 0.85; value uniform 0;"))
        w("constant/physicalProperties", "dictionary", """thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState perfectGas; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 28.9; }
    thermodynamics { Cp 1005; hf 0; }
    transport { mu 1.82e-05; Pr 0.71; }
}""")
        w("constant/porosityProperties", "dictionary", """porosity1
{
    type DarcyForchheimer;
    cellZone porosity;
    d (5e5 -1000 -1000);
    f (0 0 0);
    coordinateSystem { type cartesian; origin (0 0 0);
        coordinateRotation { type axesRotation; e1 (1 0 0); e2 (0 1 0); } }
}""")
        w("system/fvConstraints", "dictionary", """limitp { type limitPressure; minFactor 0.5; maxFactor 2; }
source1 { type fixedTemperature; cellZone porosity; mode uniform; temperature 350; }""")
        w("system/fvSchemes", "dictionary", """ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) bounded Gauss upwind;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
    div(phi,e) bounded Gauss upwind;
    div(phi,epsilon) bounded Gauss upwind;
    div(phi,k) bounded Gauss upwind;
    div(phi,Ekp) bounded Gauss upwind;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }""")
        w("system/fvSolution", "dictionary", """solvers
{
    p { solver PCG; preconditioner DIC; %s }
    "(U|e|k|epsilon)" { solver smoothSolver; smoother symGaussSeidel; %s }
}
SIMPLE { nUCorrectors 2; nNonOrthogonalCorrectors 0; }
relaxationFactors
{
    fields { p 0.3; rho 1; }
    equations { U 0.7; "(k|epsilon)" 0.9; e 0.9; }
}""" % (tight, tight))
PY
}

declare -A APP=([lap]=laplacianFoam [porous]=rhoPorousSimpleFoam [porous14]=rhoPorousSimpleFoam
                [adjoint]=adjointShapeOptimisationFoam)
declare -A END=([lap]=0.03 [porous]=3 [porous14]=3 [adjoint]=3)
declare -A FLD=([lap]="T gradTx gradTy gradTz" [porous]="U p T k epsilon nut alphat rho"
                [porous14]="U p T k epsilon nut alphat rho" [adjoint]="U p Ua pa k epsilon nut")
CASES="lap porous porous14 adjoint"

# setUpCase <dir> <case> [DT]: porous14 is the porous case with 14's banner.
setUpCase() {
    if [ "$2" = porous14 ]; then setUp "$1" porous "${3:-0.5}" 14; else setUp "$1" "$2" "${3:-0.5}"; fi
}

if [ "${MAKE_REFERENCE:-}" = 1 ] || [ "${MAKE_REFERENCE:-}" = 14 ]; then
    if [ "$MAKE_REFERENCE" = 14 ]; then MADE="porous14"; else MADE="lap porous adjoint"; fi
    mkdir -p "$REF"
    for c in $MADE; do
        rm -rf "${REF:?}/${c:?}"
        setUpCase "$WORK/ref/$c" "$c"
        (cd "$WORK/ref/$c" && blockMesh > log.blockMesh 2>&1 && "${APP[$c]}" > log.run 2>&1) ||
            { echo "OpenFOAM failed on $c"; exit 1; }
        mkdir -p "$REF/$c"
        for f in ${FLD[$c]}; do gzip -9 -c "$WORK/ref/$c/${END[$c]}/$f" > "$REF/$c/$f.gz"; done
    done
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # dir case
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        "$BUILD/vela" -strict -solver "${APP[$2]}" > log.vela 2>&1) || { tail -20 "$1/log.vela"; exit 1; }
}

reference() {  # case
    local r="$WORK/reference/$1/${END[$1]}"
    rm -rf "$WORK/reference/$1"; mkdir -p "$r"
    for f in ${FLD[$1]}; do gunzip -c "$REF/$1/$f.gz" > "$r/$f"; done
    echo "$r"
}

fail=0
for c in $CASES; do
    setUpCase "$WORK/$c" "$c"
    runVela "$WORK/$c" "$c"
    r=$(reference "$c")
    # shellcheck disable=SC2086
    if python3 "$FIELDS" "$WORK/$c/${END[$c]}" "$r" "$TOL" ${FLD[$c]}; then
        echo "PASS $c (${APP[$c]})"
    else
        echo "FAIL $c (${APP[$c]})"; fail=1
    fi
done

setUp "$WORK/control" lap 0.5005
runVela "$WORK/control" lap
r=$(reference lap)
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/${END[lap]}" "$r" "$TOL" ${FLD[lap]} > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see DT"; fail=1
else
    echo "PASS must-fail control (DT x 1.001)"
fi

[ "$fail" = 0 ] && echo "== foundation legacy applications validation: PASS" ||
    { echo "== foundation legacy applications validation: FAIL"; exit 1; }
