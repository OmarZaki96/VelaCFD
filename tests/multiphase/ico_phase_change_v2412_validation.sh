#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the OpenFOAM v2412 interface mass-transfer models of
# icoReactingMultiphaseInterFoam (the v2412 tutorials oxideFormation,
# poolEvaporation and poolEvaporationMultiComponent):
# - interfaceOxideRate: mDot = C Salpha Soxide ST, Salpha = 1 in the cells
#   cut by the isoAlpha isosurface of the point-interpolated source phase
#   (cutCellIso), Soxide = max((oxideCrit - alpha_oxide)/oxideCrit, 0),
#   ST = exp(1 - 1/max((T - Tsolidus)/(Tliquidus - Tsolidus), 1e-6)), plus
#   rho_oxide source() in the cells next to timeVaryingMassSorption patches
#   of the oxide fraction. That condition steps its value explicitly from
#   the old-time value; inside the whole-solve alpha sub-cycle each sub-step
#   is a time step of its own (old time = the previous sub-step);
# - kineticGasEvaporation: Hertz-Knudsen, mDot = htc max(T - Tact, 0)
#   interfaceArea (|isoface area|/V of the cut cells), htc = 2C/(2 - C)
#   |L| rho_vapour/sqrt(2 pi Tact^3 R/Mv), and its implicit linearisation
#   (KSp, KSu) in the T equation;
# - diffusionGasEvaporation: mDot = -pos(T - Tact) C rho_gas D_v (grad(Ygm) .
#   nVolHatfv(gas, liquid)) interfaceArea/(1 - YvSat), Ygm = max(alpha_l YvSat
#   + alpha_g Yv, 0), YvSat from an Antoine saturation pressure, D_v =
#   alphah/rho/Le of the vapour; explicit in the T equation;
# - includeVolChange false drops volTransfer from the p_rgh equation;
# - MultiComponentPhaseModel addDiffusion: a turbulent diffusion step
#   fvm::ddt(Y) - fvc::ddt(Y) - laplacian(alpha nut/Sct, Y) after the
#   species MULES solve.
#
# The cases are 2-D problems in a 10 x 10 mm box (25 x 25 cells, a wall at
# x = 0, an outlet at x = 10 mm, walls at y = 0 and 10 mm) with a smeared,
# inclined liquid interface, a T gradient along x, 3 steps, every linear
# solver converged:
#   oxide      oxide, liquid and gas; sorption wall; nAlphaCorr 2,
#              nAlphaSubCycles 2
#   kinetic    liquid and an air/vapour gas, includeVolChange true
#   kineticNoVol  the same with includeVolChange false
#   diffusion  liquid and an air/vapour gas, kEpsilon, addDiffusion true
# OpenFOAM v1912, which CI installs, has none of these, so the fields are
# compared with what OpenFOAM v2412 computed for the same cases, stored
# gzipped in tests/multiphase/data/icoPhaseChangeV2412/<case> (17 digits),
# within 1e-8 of the largest reference value (U only in the kinetic case:
# without the volume change it is round-off). The outlet keeps zeroGradient
# temperature, as inletOutlet would switch on the sign of a round-off flux.
# Must-fail controls: oxide
# with kabs 20% higher, kinetic with C 1% higher, diffusion with Antoine A
# 1% higher and diffusion without addDiffusion must FAIL against the
# references.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored
# references; OFRUN="<runner>" runs each OpenFOAM command as
# `<runner> <case dir> <cmd>`.
#
# Usage: tests/multiphase/ico_phase_change_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "ico_phase_change_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: ico_phase_change_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/icoPhaseChangeV2412"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_IPC_TOL:-1e-8}
END=3e-05
[ -n "$MAKE_REFERENCE" ] || [ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

ofrun() {  # <case dir> <command...>
    local c=$1
    shift
    if [ -n "$OFRUN" ]; then $OFRUN "$c" "$@"; else (cd "$c" && "$@"); fi
}

header() {  # <class> <object>
    printf 'FoamFile\n{\n    version 2.0;\n    format ascii;\n    class %s;\n    object %s;\n}\n' "$1" "$2"
}

banner() {
    printf '/*---------------------------------------------------------------------------*\\\n'
    printf '| =========                 |                                                 |\n'
    printf '| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |\n'
    printf '|  \\\\    /   O peration     | Version:  %-38s|\n' v2412
    printf '\\*---------------------------------------------------------------------------*/\n'
}

pureThermo() {  # <rho> <Cp> <Hf> <mu> <Pr> <W>
    header dictionary thermophysicalProperties
    cat <<EOT
thermoType { type heRhoThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState rhoConst; specie specie; energy sensibleEnthalpy; }
mixture { specie { nMoles 1; molWeight $6; } equationOfState { rho $1; }
    thermodynamics { Cp $2; Hf $3; } transport { mu $4; Pr $5; } }
EOT
}

gasThermo() {  # <addDiffusion>
    header dictionary thermophysicalProperties
    cat <<EOT
thermoType { type heRhoThermo; mixture multiComponentMixture; transport const; thermo hConst;
    equationOfState incompressiblePerfectGas; specie specie; energy sensibleEnthalpy; }
species (air vapour);
inertSpecie air;
addDiffusion $1;
vapour { specie { nMoles 1; molWeight 18.9; } equationOfState { pRef 1e5; }
    thermodynamics { Hf 0; Cp 1900; } transport { mu 1.8e-05; Pr 0.7; } }
air { specie { nMoles 1; molWeight 28.9; } equationOfState { pRef 1e5; }
    thermodynamics { Hf 0; Cp 900; } transport { mu 1.8e-05; Pr 0.7; } }
EOT
}

# makeCase <dir> <case> <parameter>: case oxide (parameter kabs), kinetic
# and kineticNoVol (C), diffusion (Antoine A).
makeCase() {
    local c=$1 kind=$2 par=$3
    rm -rf "${c:?}"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    local phases="liquid gas" nCorr=1 nSub=1 dt=1e-05 turb=laminar
    case $kind in
        oxide) phases="oxide liquid gas" nCorr=2 nSub=2 ;;
        diffusion) turb=RAS ;;
    esac
    { banner; header dictionary controlDict; cat <<EOT
application icoReactingMultiphaseInterFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT $dt;
writeControl timeStep; writeInterval 3; purgeWrite 0; writeFormat ascii;
writePrecision 17; writeCompression off; timeFormat general; timePrecision 10;
runTimeModifiable no; adjustTimeStep no; maxCo 1; maxAlphaCo 1; maxAlphaDdt 1;
EOT
    } > "$c/system/controlDict"
    { header dictionary blockMeshDict; cat <<'EOT'
scale 0.001;
vertices ((0 0 0) (10 0 0) (10 10 0) (0 10 0) (0 0 0.4) (10 0 0.4) (10 10 0.4) (0 10 0.4));
blocks (hex (0 1 2 3 4 5 6 7) (25 25 1) simpleGrading (1 1 1));
patches (
    wall faceWall ((0 4 7 3))
    patch outlet ((2 6 5 1))
    wall sides ((1 5 4 0) (3 7 6 2))
    empty frontAndBack ((0 3 2 1) (4 5 6 7))
);
EOT
    } > "$c/system/blockMeshDict"
    { header dictionary fvSchemes; cat <<'EOT'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    div(rhoPhi,U) Gauss linearUpwind grad(U);
    "div\(phi,alpha.*\)" Gauss vanLeer;
    "div\(phir,alpha.*\)" Gauss linear;
    "div\(Yiphir,alpha.*\)" Gauss linear;
    "div\(phi,.*\.gas.*\)" Gauss vanLeer;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
    div(phi,T) Gauss vanLeer;
    div(rhoPhi,k) Gauss upwind;
    div(rhoPhi,epsilon) Gauss upwind;
}
laplacianSchemes { default Gauss linear uncorrected; }
interpolationSchemes { default linear; }
snGradSchemes { default uncorrected; }
fluxRequired { default no; p_rgh; "alpha.*"; "Xvapour.gas"; }
wallDist { method meshWave; }
EOT
    } > "$c/system/fvSchemes"
    local cAlphas="(liquid and gas) 0.1" cYi=" cYi 1;"
    [ "$kind" = oxide ] && cYi=""
    [ "$kind" = oxide ] && cAlphas="(liquid and gas) 0.1 (oxide and gas) 0.1 (oxide and liquid) 0.1"
    { header dictionary fvSolution; cat <<EOT
solvers
{
    "alpha.*" { nAlphaCorr $nCorr; nAlphaSubCycles $nSub; cAlphas ($cAlphas);$cYi
        solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 2000; }
    "(p_rgh|pcorr).*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 2000; }
    "(U|T|k|epsilon|Xvapour.gas).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 2000; }
    "diffusionXvapour.gas.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 2000; }
}
PIMPLE { momentumPredictor yes; nCorrectors 3; nOuterCorrectors 1; nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { ".*" 1; } }
EOT
    } > "$c/system/fvSolution"
    local model gas
    case $kind in
        oxide)
            model="(liquid to oxide) { type interfaceOxideRate; C 2e4; Tsolidus 823.15; Tliquidus 884.15;
        oxideCrit 1e-2; isoAlpha 0.5; includeVolChange false; }"
            gas="gas { type pureMovingPhaseModel; } oxide { type pureMovingPhaseModel; }" ;;
        kinetic | kineticNoVol)
            local vol=true
            [ "$kind" = kineticNoVol ] && vol=false
            model="(liquid to gas) { type kineticGasEvaporation; species vapour.gas; C $par; isoAlpha 0.5;
        Tactivate 373.25; includeVolChange $vol; }"
            gas="gas { type multiComponentMovingPhaseModel; }" ;;
        diffusion)
            model="(liquid to gas) { type diffusionGasEvaporation; species vapour.gas; isoAlpha 0.5;
        includeVolChange false; saturationPressure { type Antoine; A $par; B 643; C -198; } C 1; Tactivate 0; }"
            gas="gas { type multiComponentMovingPhaseModel; }" ;;
    esac
    local sigma="(gas and liquid) { type constant; sigma 0; }"
    [ "$kind" = oxide ] && sigma="$sigma (oxide and gas) { type constant; sigma 0; } (oxide and liquid) { type constant; sigma 0; }"
    { header dictionary phaseProperties; cat <<EOT
type massTransferMultiphaseSystem;
phases ($phases);
liquid { type pureMovingPhaseModel; }
$gas
surfaceTension ( $sigma );
massTransferModel ( $model );
EOT
    } > "$c/constant/phaseProperties"
    if [ "$kind" = oxide ]; then
        pureThermo 2380 1100 0 1.3e-3 0.0181 26.98 > "$c/constant/thermophysicalProperties.liquid"
        pureThermo 2416 900 0 1e-1 1 102 > "$c/constant/thermophysicalProperties.oxide"
        pureThermo 1.2 1007 0 1.8e-05 0.7 28.9 > "$c/constant/thermophysicalProperties.gas"
    else
        pureThermo 958.4 4216 -2.26e6 959e-6 6.62 18.9 > "$c/constant/thermophysicalProperties.liquid"
        local add=false
        [ "$kind" = diffusion ] && add=true
        gasThermo $add > "$c/constant/thermophysicalProperties.gas"
    fi
    { header uniformDimensionedVectorField g; echo "dimensions [0 1 -2 0 0 0 0]; value (0 0 0);"; } > "$c/constant/g"
    { header dictionary turbulenceProperties
      if [ "$turb" = RAS ]; then echo "simulationType RAS; RAS { RASModel kEpsilon; turbulence on; printCoeffs off; }"
      else echo "simulationType laminar;"; fi; } > "$c/constant/turbulenceProperties"
    python3 - "$c" "$kind" "$par" <<'PY'
import math, sys
c, kind, par = sys.argv[1], sys.argv[2], sys.argv[3]
# Cell (i, j) of the 25 x 25 has its centre at ((i + 1/2) 0.4, (j + 1/2) 0.4) mm.
cells = [((i + 0.5) * 4e-4, (j + 0.5) * 4e-4) for j in range(25) for i in range(25)]
n = len(cells)
def field(cls, obj, dims, internal, bcs):
    s = "FoamFile\n{\n    version 2.0;\n    format ascii;\n    class %s;\n    object %s;\n}\n" % (cls, obj)
    s += "dimensions %s;\ninternalField %s;\nboundaryField\n{\n" % (dims, internal)
    for name, bc in bcs:
        s += "    %s { %s }\n" % (name, bc)
    return s + "    frontAndBack { type empty; }\n}\n"
def nonuniform(vals):
    return "nonuniform List<scalar> %d\n(\n%s\n)" % (len(vals), "\n".join(repr(v) for v in vals))
zg = [("faceWall", "type zeroGradient;"), ("outlet", "type zeroGradient;"), ("sides", "type zeroGradient;")]
def scalar(name, dims, vals, bcs=zg):
    open(c + "/0/" + name, "w").write(field("volScalarField", name, dims, nonuniform(vals), bcs))
# A smeared, inclined interface: liquid for x + 0.3 (y - 5 mm) < 5 mm.
liquid = [0.5 * (1 - math.tanh(((x - 5e-3) + 0.3 * (y - 5e-3)) / 6e-4)) for x, y in cells]
if kind == "oxide":
    # an oxide film in the liquid next to the wall; T from 860 K to 870 K
    # (between Tsolidus and Tliquidus).
    oxide = [2e-3 if x < 1e-3 else 0.0 for x, y in cells]
    liquid = [l * (1 - o) for l, o in zip(liquid, oxide)]
    scalar("alpha.oxide", "[0 0 0 0 0 0 0]", oxide,
           [("faceWall", "type timeVaryingMassSorption; kabs %s; max 1e-2; value uniform 0;" % par),
            ("outlet", "type zeroGradient;"), ("sides", "type zeroGradient;")])
    scalar("alpha.liquid", "[0 0 0 0 0 0 0]", liquid)
    scalar("alpha.gas", "[0 0 0 0 0 0 0]", [1.0 - l - o for l, o in zip(liquid, oxide)])
    T = [860 + 1000 * x for x, y in cells]
    Tb = [("faceWall", "type fixedValue; value uniform 860;"),
          ("outlet", "type zeroGradient;"), ("sides", "type zeroGradient;")]
else:
    # the gas (with vapour) beyond the liquid; T from 373 K to 374 K.
    scalar("alpha.liquid", "[0 0 0 0 0 0 0]", liquid)
    scalar("alpha.gas", "[0 0 0 0 0 0 0]", [1 - a for a in liquid])
    vap = [0.01 + 2.0 * x + 0.5 * y for x, y in cells]
    scalar("vapour.gas", "[0 0 0 0 0 0 0]", vap)
    scalar("air.gas", "[0 0 0 0 0 0 0]", [1 - v for v in vap])
    T = [373 + 100 * x for x, y in cells]
    Tb = [("faceWall", "type fixedValue; value uniform 373;"),
          ("outlet", "type zeroGradient;"), ("sides", "type zeroGradient;")]
    if kind == "diffusion":
        T = [300 + 1000 * x for x, y in cells]
        Tb = [("faceWall", "type fixedValue; value uniform 300;"), ("outlet", "type zeroGradient;"),
              ("sides", "type zeroGradient;")]
        walls = lambda wf, v: [("faceWall", "type %s; value uniform %s;" % (wf, v)), ("outlet", "type zeroGradient;"),
                               ("sides", "type %s; value uniform %s;" % (wf, v))]
        scalar("k", "[0 2 -2 0 0 0 0]", [1e-4 * (1 + 100 * x) for x, y in cells], walls("kqRWallFunction", "1e-4"))
        scalar("epsilon", "[0 2 -3 0 0 0 0]", [1e-3] * n, walls("epsilonWallFunction", "1e-3"))
        calc = lambda wf: [("faceWall", "type %s; value uniform 0;" % wf), ("outlet", "type calculated; value uniform 0;"),
                           ("sides", "type %s; value uniform 0;" % wf)]
        scalar("alphat", "[1 -1 -1 0 0 0 0]", [0.0] * n, calc("compressible::alphatWallFunction; Prt 0.85"))
        scalar("nut", "[0 2 -1 0 0 0 0]", [0.0] * n, calc("nutkWallFunction"))
scalar("T", "[0 0 0 1 0 0 0]", T, Tb)
open(c + "/0/U", "w").write(field("volVectorField", "U", "[0 1 -1 0 0 0 0]", "uniform (0 0 0)",
    [("faceWall", "type noSlip;"), ("outlet", "type pressureInletOutletVelocity; value uniform (0 0 0);"),
     ("sides", "type noSlip;")]))
open(c + "/0/p_rgh", "w").write(field("volScalarField", "p_rgh", "[1 -1 -2 0 0 0 0]", "uniform 1e5",
    [("faceWall", "type fixedFluxPressure;"), ("outlet", "type totalPressure; rho rho; p0 uniform 1e5; value uniform 1e5;"),
     ("sides", "type fixedFluxPressure;")]))
PY
    [ -z "$OFRUN" ] || chmod -R a+rwX "$c"
    if [ -n "$MAKE_REFERENCE" ]; then
        ofrun "$c" blockMesh > "$c/log.blockMesh" 2>&1 || { echo "blockMesh failed in $c"; exit 1; }
    else
        (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed in $c"; exit 1; }
    fi
}

fieldsOf() {  # <case>; U only where the volume change drives a flow
    case $1 in
        oxide) echo "T p_rgh alpha.oxide alpha.liquid alpha.gas dmdt.liquidToOxide" ;;
        kinetic) echo "T p_rgh U alpha.liquid alpha.gas vapour.gas dmdt.liquidToGas" ;;
        kineticNoVol) echo "T p_rgh alpha.liquid alpha.gas vapour.gas dmdt.liquidToGas" ;;
        diffusion) echo "T p_rgh alpha.liquid alpha.gas vapour.gas dmdt.liquidToGas k epsilon nut" ;;
    esac
}

CASES="oxide:10 kinetic:0.1 kineticNoVol:0.1 diffusion:3.55"

if [ -n "$MAKE_REFERENCE" ]; then
    rm -rf "${REF:?}"
    for spec in $CASES; do
        IFS=: read -r name par <<< "$spec"
        c="$WORK/$name.of"
        makeCase "$c" "$name" "$par"
        ofrun "$c" icoReactingMultiphaseInterFoam > "$c/log.run" 2>&1 || { echo "OpenFOAM failed in $c"; exit 1; }
        mkdir -p "$REF/$name"
        for f in $(fieldsOf "$name"); do gzip -9 -n -c "$c/$END/$f" > "$REF/$name/$f.gz"; done
    done
    echo "references written to $REF"
    exit 0
fi

fail=0
for spec in $CASES; do
    IFS=: read -r name par <<< "$spec"
    ref="$WORK/ref.$name"
    rm -rf "${ref:?}"
    mkdir -p "$ref"
    for f in $(fieldsOf "$name"); do gunzip -c "$REF/$name/$f.gz" > "$ref/$f"; done
    c="$WORK/$name"
    makeCase "$c" "$name" "$par"
    (cd "$c" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed in $c"; tail -5 "$c/log.vela"; exit 1; }
    echo "== $name: fields at $END against OpenFOAM v2412"
    # shellcheck disable=SC2046
    python3 "$FIELDS" "$c/$END" "$ref" "$TOL" $(fieldsOf "$name") || fail=1
done

control() {  # <label> <case> <parameter> [sed script for the gas thermo]
    local c="$WORK/control"
    makeCase "$c" "$2" "$3"
    [ -z "$4" ] || sed -i "$4" "$c/constant/thermophysicalProperties.gas"
    (cd "$c" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed in $c"; tail -5 "$c/log.vela"; exit 1; }
    # shellcheck disable=SC2046
    if python3 "$FIELDS" "$c/$END" "$WORK/ref.$2" "$TOL" $(fieldsOf "$2") > /dev/null; then
        echo "  $1: the fields match the reference  FAILED"; fail=1
    else
        echo "  $1: the fields differ from the reference, as they should"
    fi
}
control "oxide with kabs 20% higher" oxide 12
control "kinetic with C 1% higher" kinetic 0.101
control "diffusion with Antoine A 1% higher" diffusion 3.5855
control "diffusion without addDiffusion" diffusion 3.55 's/addDiffusion true/addDiffusion false/'

[ $fail -eq 0 ] && echo "v2412 icoReactingMultiphaseInterFoam phase change: matches OpenFOAM v2412" ||
    { echo "v2412 icoReactingMultiphaseInterFoam phase change: FAILED"; exit 1; }
