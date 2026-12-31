#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's VoFFilmTransfer (compressibleVoF side)
# and filmVoFTransfer (film side) in a foamMultiRun case (regionSolvers {
# film film; VoF compressibleVoF; }, a coarse multiRegion/film/VoFToFilm)
# against stored OpenFOAM 13 results. Liquid leaves the VoF region for the
# film where the VoF interface touches the film patch (0 < alpha < 0.86 and
# a thin film), and the film goes back to the VoF region where the VoF cell
# is liquid (alpha > 0.9): the explicit and implicit terms in the VoF alpha,
# continuity, p_rgh, energy and momentum equations and in the film's alpha,
# energy and momentum equations, and the film surface coupling (VoF U
# mappedValue, film filmSurfaceVelocity on the VoF mixture viscosity,
# mappedFilmPressure, coupledTemperature).
#
# The start is chosen so that the transfer tests are not decided by
# round-off: a graded VoF interface (alpha 1 -> 0 over y = 74..86 mm) and a
# 20 um film over the middle of the wall only (away from the film's end
# patches). In the tutorial itself the first transfer cell is one whose
# alpha is 3e-20 in OpenFOAM 13 and -6e-20 in Vela (MULES round-off), so the
# two runs transfer in different time steps.
# 5 fixed steps of 1e-3 s, tight solvers. Film fields agree to 3e-12
# (relative to their largest values); the VoF fields to 1.2e-9 (phi) and
# 5e-10 (U): compressibleVoF itself differs from OpenFOAM 13 at about that
# level from its second time step on (also single-region damBreak, without
# a film). Tolerances: film 1e-10, VoF 2e-8.
# Must-fail controls: VoF side transferRateCoeff 0.1 -> 0.11, film side
# transferRateCoeff 0.1 -> 0.11.
# Decomposed runs (mpirun -parallel; MPIRUN overrides the launcher) against
# OpenFOAM 13's own decomposed runs (stored in parallel-<n>; they differ
# from its serial run: the film pressure's processor values are sent before
# the VoF pressure is mapped into the film, so they lag one evaluation),
# same tolerances: 2 processors (method
# simple, n (1 2 1): the processor boundary crosses the interface and the
# film) and 4 (n (2 2 1) for the VoF region, (1 4 1) for the film, so that
# film surface faces and their VoF faces are on different processors).
# Each region is decomposed and reconstructed through a one-region case.
#
# The meshes (OpenFOAM 13 blockMesh and extrudeToRegionMesh) and the two
# initial fields are stored with the reference.
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_vof_film_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_vof_film_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_vof_film_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationVoFFilm"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL_FILM=${VELA_VOF_FILM_TOL:-1e-10}
TOL_VOF=${VELA_VOF_FILM_VOF_TOL:-2e-8}
END=0.005
FILM_NAMES="delta alpha U phi alphaRhoPhi T"
VOF_NAMES="alpha.liquid U p_rgh phi T"
MESH="points faces owner neighbour boundary"
PAR_CASES=${VELA_VOF_FILM_PAR_CASES-2:1_2_1:1_2_1 4:2_2_1:1_4_1}
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims internal boundary...
    local f=$1 cls=$2 dims=$3 internal=$4
    shift 4
    { header "$cls" "$(basename "$f")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$dims" "$internal"
      for b in "$@"; do printf '    %s\n' "$b"; done
      printf '    "(front|back)" { type empty; }\n}\n'
    } > "$f"
}

liquid() {
    cat <<'EOF2'
thermoType { type heRhoThermo; mixture pureMixture; properties liquid; energy sensibleInternalEnergy; }
mixture { H2O; }
EOF2
}

setUp() {  # dir [VoF transferRateCoeff] [film transferRateCoeff]
    local c=$1 cv=${2:-0.1} cf=${3:-0.1}
    rm -rf "$c"
    for d in 0/VoF 0/film constant/VoF constant/film system/VoF system/film; do mkdir -p "$c/$d"; done
    { header dictionary blockMeshDict
      cat <<'EOF2'
convertToMeters 0.001;
vertices ((0 0 -1) (50 0 -1) (0 100 -1) (50 100 -1) (0 0 0) (50 0 0) (0 100 0) (50 100 0));
blocks (hex (0 1 3 2 4 5 7 6) (16 40 1) simpleGrading (((0.1 1 1) (0.9 2.25 10)) 1 1));
boundary
(
    film { type mappedExtrudedWall; neighbourRegion film; neighbourPatch surface; isExtrudedRegion no; faces ((0 2 6 4)); }
    vessel { type symmetryPlane; faces ((1 3 7 5)); }
    bottom { type patch; faces ((0 1 5 4)); }
    atmosphere { type patch; faces ((2 3 7 6)); }
    back { type empty; faces ((0 2 3 1)); }
    front { type empty; faces ((4 5 7 6)); }
);
EOF2
    } > "$c/system/VoF/blockMeshDict"
    { header dictionary extrudeToRegionMeshDict
      cat <<'EOF2'
region film;
patches (film);
extrudeModel { type linearNormal; nLayers 1; expansionRatio 1; thickness 0.001; }
intrude yes;
adaptMesh no;
patchTypes (mappedExtrudedWall);
patchNames (film);
regionPatchTypes (filmWall);
regionPatchNames (wall);
regionOppositePatchTypes (mappedFilmSurface);
regionOppositePatchNames (surface);
EOF2
    } > "$c/system/VoF/extrudeToRegionMeshDict"
    # VoF fields (alpha.liquid is stored with the reference).
    field "$c/0/VoF/U" volVectorField "[0 1 -1 0 0 0 0]" "uniform (0 0 0)" \
        "film { type mappedValue; value uniform (0 0 0); }" \
        "bottom { type flowRateOutletVelocity; volumetricFlowRate 2e-6; value uniform (0 0 0); }" \
        "atmosphere { type pressureInletOutletVelocity; value uniform (0 0 0); }" \
        "vessel { type symmetryPlane; }"
    field "$c/0/VoF/p_rgh" volScalarField "[1 -1 -2 0 0 0 0]" "uniform 1e5" \
        "\"(film|bottom)\" { type fixedFluxPressure; }" \
        "atmosphere { type prghTotalPressure; p0 uniform 1e5; }" "vessel { type symmetryPlane; }"
    field "$c/0/VoF/p" volScalarField "[1 -1 -2 0 0 0 0]" "uniform 1e5" \
        "\"(film|bottom|atmosphere)\" { type calculated; value uniform 1e5; }" "vessel { type symmetryPlane; }"
    field "$c/0/VoF/T" volScalarField "[0 0 0 1 0 0 0]" "uniform 300" \
        "film { type coupledTemperature; value uniform 300; }" \
        "\"(bottom|atmosphere)\" { type inletOutlet; inletValue uniform 300; }" "vessel { type symmetryPlane; }"
    # Film fields (delta is stored with the reference).
    field "$c/0/film/U" volVectorField "[0 1 -1 0 0 0 0]" "uniform (0 0 0)" \
        "wall { type noSlip; }" "surface { type filmSurfaceVelocity; value uniform (0 0 0); }" \
        "bottom { type zeroGradient; }" "atmosphere { type fixedValue; value uniform (0 0 0); }"
    field "$c/0/film/p" volScalarField "[1 -1 -2 0 0 0 0]" "uniform 1e5" \
        "\"(wall|bottom|atmosphere)\" { type zeroGradient; }" \
        "surface { type mappedFilmPressure; value uniform 1e5; }"
    field "$c/0/film/T" volScalarField "[0 0 0 1 0 0 0]" "uniform 300" \
        "wall { type fixedValue; value uniform 300; }" "surface { type coupledTemperature; value uniform 300; }" \
        "\"(bottom|atmosphere)\" { type inletOutlet; inletValue uniform 300; }"
    for r in VoF film; do
        { header uniformDimensionedVectorField g
          printf 'dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n'
        } > "$c/constant/$r/g"
        { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/$r/momentumTransport"
    done
    { header dictionary phaseProperties; printf 'phases (liquid air);\nsigma 0.0309;\n'; } \
        > "$c/constant/VoF/phaseProperties"
    { header dictionary physicalProperties
      cat <<'EOF2'
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState rhoConst; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 28.9; }
    equationOfState { rho 1.2; }
    thermodynamics { Cp 1007; hf 0; }
    transport { mu 1.84e-05; Pr 0.7; }
}
EOF2
    } > "$c/constant/VoF/physicalProperties.air"
    { header dictionary physicalProperties; liquid; } > "$c/constant/VoF/physicalProperties.liquid"
    { header dictionary physicalProperties; liquid; printf 'sigma { type constant; sigma 0.07; }\ndeltaWet 1e-8;\n'; } \
        > "$c/constant/film/physicalProperties"
    { header dictionary fvModels
      printf 'VoFFilmTransfer\n{\n    type VoFFilmTransfer;\n    libs ("libfilmVoFTransfer.so");\n'
      printf '    filmPatch film;\n    phase liquid;\n    deltaFactorToFilm 0.9;\n    alphaToFilm 0.86;\n'
      printf '    transferRateCoeff %s;\n}\n' "$cv"
    } > "$c/constant/VoF/fvModels"
    { header dictionary fvModels
      printf 'filmVoFTransfer\n{\n    type filmVoFTransfer;\n    deltaFactorToVoF 1.5;\n    alphaToVoF 0.9;\n'
      printf '    transferRateCoeff %s;\n}\n' "$cf"
    } > "$c/constant/film/fvModels"
    { header dictionary fvSchemes
      cat <<'EOF2'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    div(phi,alpha) Gauss interfaceCompression vanLeer 1;
    div(rhoPhi,U) Gauss linearUpwindV grad(U);
    div(alphaRhoPhi,e) Gauss linearUpwind grad(e);
    div(alphaRhoPhi,T) Gauss upwind;
    div(phi,p) Gauss upwind;
    div(rhoPhi,K) Gauss upwind;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF2
    } > "$c/system/VoF/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF2'
solvers
{
    "alpha.liquid.*"
    {
        nCorrectors 2; nSubCycles 1; MULESCorr yes; MULES { nIter 5; }
        solver smoothSolver; smoother symGaussSeidel; tolerance 1e-15; relTol 0; maxIter 2000;
    }
    "(pcorr|p_rgh).*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 2000; }
    "(U|T).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 2000; }
}
PIMPLE { momentumPredictor no; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { ".*" 1; } }
EOF2
    } > "$c/system/VoF/fvSolution"
    { header dictionary fvSchemes
      cat <<'EOF2'
ddtSchemes { default Euler; }
gradSchemes { default filmGauss linear; }
divSchemes
{
    default none; div(phid,alpha) Gauss upwind; div(alphaRhoPhi,U) Gauss upwind;
    div(alphaRhoPhi,e) Gauss upwind;
}
laplacianSchemes { default Gauss linear orthogonal; }
snGradSchemes { default orthogonal; }
EOF2
    } > "$c/system/film/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF2'
solvers
{
    "(alpha|U|e).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 2000; }
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 2; nCorrectors 1; nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { ".*" 1; } }
EOF2
    } > "$c/system/film/fvSolution"
    { header dictionary fvSolution; echo 'PIMPLE { nOuterCorrectors 1; }'; } > "$c/system/fvSolution"
    { header dictionary controlDict
      cat <<EOF2
regionSolvers { film film; VoF compressibleVoF; }
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 1e-3;
writeControl timeStep; writeInterval 5; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false;
adjustTimeStep no; maxCo 1; maxAlphaCo 1; maxDeltaT 1;
EOF2
    } > "$c/system/controlDict"
}

# The graded interface and the partial film, from the cells' centres.
initialFields() {  # dir
    python3 - "$1" <<'EOF2'
import re, sys
c = sys.argv[1]

def centres(path):
    s = open(path).read()
    m = re.search(r"internalField\s+nonuniform\s+List<vector>\s*(\d+)\s*\(", s)
    n = int(m.group(1))
    return [tuple(float(x) for x in t.group(1).split())
            for t in list(re.finditer(r"\(([^()]*)\)", s[m.end():]))[:n]]

def write(path, cls, dims, vals, boundary):
    with open(path, "w") as f:
        f.write("FoamFile { version 2.0; format ascii; class %s; object %s; }\n" % (cls, path.split("/")[-1]))
        f.write("dimensions %s;\ninternalField nonuniform List<scalar>\n%d\n(\n" % (dims, len(vals)))
        f.write("".join("%.17g\n" % v for v in vals))
        f.write(")\n;\nboundaryField\n{\n%s    \"(front|back)\" { type empty; }\n}\n" % boundary)

C = centres(c + "/0/VoF/C")
a = [min(max((0.086 - y) / 0.012, 0.0), 1.0) for (x, y, z) in C]
write(c + "/0/VoF/alpha.liquid", "volScalarField", "[0 0 0 0 0 0 0]", a,
      "    \"(film|bottom)\" { type zeroGradient; }\n"
      "    atmosphere { type inletOutlet; inletValue uniform 0; value uniform 0; }\n"
      "    vessel { type symmetryPlane; }\n")
F = centres(c + "/0/film/C")
d = [2e-5 if 0.0125 < y < 0.0875 else 0.0 for (x, y, z) in F]
write(c + "/0/film/delta", "volScalarField", "[0 1 0 0 0 0 0]", d,
      "    \"(wall|surface)\" { type zeroGradient; }\n"
      "    \"(bottom|atmosphere)\" { type zeroInletOutlet; }\n")
EOF2
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"
    for r in VoF film; do mkdir -p "$REF/$r" "$REF/mesh/$r" "$REF/initial/$r"; done
    setUp "$WORK/ref"
    (cd "$WORK/ref" && blockMesh -region VoF > log.blockMesh 2>&1 &&
        extrudeToRegionMesh -region VoF > log.extrude 2>&1 &&
        foamPostProcess -region VoF -func writeCellCentres -time 0 > log.ccVoF 2>&1 &&
        foamPostProcess -region film -func writeCellCentres -time 0 > log.ccFilm 2>&1) ||
        { tail -20 "$WORK"/ref/log.*; echo "OpenFOAM mesh set-up failed"; exit 1; }
    initialFields "$WORK/ref"
    rm -f "$WORK"/ref/0/*/C* "$WORK"/ref/0/*/V
    (cd "$WORK/ref" && foamMultiRun > log.foamMultiRun 2>&1) ||
        { tail -20 "$WORK/ref/log.foamMultiRun"; echo "OpenFOAM failed"; exit 1; }
    for f in $FILM_NAMES; do gzip -9 -n -c "$WORK/ref/$END/film/$f" > "$REF/film/$f.gz"; done
    for f in $VOF_NAMES; do gzip -9 -n -c "$WORK/ref/$END/VoF/$f" > "$REF/VoF/$f.gz"; done
    gzip -9 -n -c "$WORK/ref/0/VoF/alpha.liquid" > "$REF/initial/VoF/alpha.liquid.gz"
    gzip -9 -n -c "$WORK/ref/0/film/delta" > "$REF/initial/film/delta.gz"
    for r in VoF film; do
        for f in $MESH; do gzip -9 -n -c "$WORK/ref/constant/$r/polyMesh/$f" > "$REF/mesh/$r/$f.gz"; done
    done
    # Decomposed runs: OpenFOAM 13's decomposePar takes system/decomposeParDict
    # for every region, so each region is decomposed with its own in turn.
    for e in $PAR_CASES; do
        IFS=: read -r np nv nf <<< "$e"
        c="$WORK/ref-$np"
        rm -rf "$c"; cp -r "$WORK/ref" "$c"; rm -rf "$c"/0.0* "$c"/processor*
        mkdir -p "$REF/parallel-$np/film" "$REF/parallel-$np/VoF"
        for r in VoF film; do
            n=$nv; [ $r = film ] && n=$nf
            { printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\n'
              printf 'numberOfSubdomains %s;\nmethod simple;\nsimpleCoeffs { n (%s); }\n' "$np" "${n//_/ }"
            } > "$c/system/decomposeParDict"
            (cd "$c" && decomposePar -region $r > log.decomposePar.$r 2>&1) ||
                { tail -20 "$c/log.decomposePar.$r"; echo "OpenFOAM failed"; exit 1; }
        done
        (cd "$c" && $MPIRUN -np "$np" foamMultiRun -parallel > log.foamMultiRun 2>&1 < /dev/null &&
            reconstructPar -allRegions -latestTime > log.reconstructPar 2>&1) ||
            { tail -20 "$c"/log.*; echo "OpenFOAM failed"; exit 1; }
        for f in $FILM_NAMES; do gzip -9 -n -c "$c/$END/film/$f" > "$REF/parallel-$np/film/$f.gz"; done
        for f in $VOF_NAMES; do gzip -9 -n -c "$c/$END/VoF/$f" > "$REF/parallel-$np/VoF/$f.gz"; done
    done
    echo "reference written to $REF (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

runVela() {  # dir
    for r in VoF film; do
        mkdir -p "$1/constant/$r/polyMesh"
        for f in $MESH; do gunzip -c "$REF/mesh/$r/$f.gz" > "$1/constant/$r/polyMesh/$f"; done
    done
    gunzip -c "$REF/initial/VoF/alpha.liquid.gz" > "$1/0/VoF/alpha.liquid"
    gunzip -c "$REF/initial/film/delta.gz" > "$1/0/film/delta"
    (cd "$1" && VELA_SOLVER_SELECTION=exact "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -n 20 "$1/log.vela"; exit 1; }
}

compare() {  # dir [reference dir]
    local ref=${2:-$WORK/reference}
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$1/$END/film" "$ref/film" "$TOL_FILM" $FILM_NAMES &&
        python3 "$FIELDS" "$1/$END/VoF" "$ref/VoF" "$TOL_VOF" $VOF_NAMES
}

rm -rf "$WORK/reference"
for r in VoF film; do mkdir -p "$WORK/reference/$r"; done
for f in $FILM_NAMES; do gunzip -c "$REF/film/$f.gz" > "$WORK/reference/film/$f"; done
for f in $VOF_NAMES; do gunzip -c "$REF/VoF/$f.gz" > "$WORK/reference/VoF/$f"; done
for e in $PAR_CASES; do
    np=${e%%:*}
    d="$WORK/reference-$np"
    rm -rf "$d"; for r in VoF film; do mkdir -p "$d/$r"; done
    for f in $FILM_NAMES; do gunzip -c "$REF/parallel-$np/film/$f.gz" > "$d/film/$f"; done
    for f in $VOF_NAMES; do gunzip -c "$REF/parallel-$np/VoF/$f.gz" > "$d/VoF/$f"; done
done
fail=0
setUp "$WORK/case"
runVela "$WORK/case"
if compare "$WORK/case"; then echo "PASS VoF film transfer"; else echo "FAIL VoF film transfer"; fail=1; fi
regionCase() {  # case region work-dir
    rm -rf "$3"; mkdir -p "$3/system" "$3/constant" "$3/0"
    cp "$1/system/controlDict" "$3/system/"
    ln -s "$1/constant/$2/polyMesh" "$3/constant/polyMesh"
}
for e in $PAR_CASES; do
    IFS=: read -r np nv nf <<< "$e"
    c="$WORK/parallel-$np"
    setUp "$c"
    for r in VoF film; do
        mkdir -p "$c/constant/$r/polyMesh"
        for f in $MESH; do gunzip -c "$REF/mesh/$r/$f.gz" > "$c/constant/$r/polyMesh/$f"; done
    done
    gunzip -c "$REF/initial/VoF/alpha.liquid.gz" > "$c/0/VoF/alpha.liquid"
    gunzip -c "$REF/initial/film/delta.gz" > "$c/0/film/delta"
    for r in VoF film; do
        n=$nv; [ $r = film ] && n=$nf
        t="$c/decompose-$r"
        regionCase "$c" $r "$t"
        cp "$c/0/$r/"* "$t/0/"
        { printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\n'
          printf 'numberOfSubdomains %s;\nmethod simple;\nsimpleCoeffs { n (%s); }\n' "$np" "${n//_/ }"
        } > "$t/system/decomposeParDict"
        (cd "$t" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1) ||
            { tail -n 20 "$t/log.decomposePar"; echo "FAIL VoF film on $np processors: decomposePar $r"; exit 1; }
        for ((p = 0; p < np; ++p)); do
            mkdir -p "$c/processor$p/constant/$r" "$c/processor$p/0"
            mv "$t/processor$p/constant/polyMesh" "$c/processor$p/constant/$r/"
            mv "$t/processor$p/0" "$c/processor$p/0/$r"
        done
    done
    (cd "$c" && VELA_SOLVER_SELECTION=exact $MPIRUN -np "$np" "$BUILD/vela" -parallel -strict -case "$c" \
        > log.vela 2>&1 < /dev/null) || { tail -n 20 "$c/log.vela"; echo "FAIL VoF film on $np processors"; exit 1; }
    for r in VoF film; do
        t="$c/reconstruct-$r"
        regionCase "$c" $r "$t"
        for ((p = 0; p < np; ++p)); do
            mkdir -p "$t/processor$p/constant"
            ln -s "$c/processor$p/constant/$r/polyMesh" "$t/processor$p/constant/polyMesh"
            cp -r "$c/processor$p/$END/$r" "$t/processor$p/$END"
        done
        (cd "$t" && "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1) ||
            { tail -n 20 "$t/log.reconstructPar"; echo "FAIL VoF film on $np processors: reconstructPar $r"; exit 1; }
        mkdir -p "$c/$END"; rm -rf "${c:?}/$END/$r"; mv "$t/$END" "$c/$END/$r"
    done
    if compare "$c" "$WORK/reference-$np"; then
        echo "PASS VoF film transfer on $np processors (VoF $nv, film $nf)"
    else
        echo "FAIL VoF film transfer on $np processors"; fail=1
    fi
done
for ctl in "0.11 0.1 VoF-side transferRateCoeff 0.11" "0.1 0.11 film-side transferRateCoeff 0.11"; do
    set -- $ctl
    setUp "$WORK/control" "$1" "$2"
    runVela "$WORK/control"
    if compare "$WORK/control" > "$WORK/control/compare.log" 2>&1; then
        cat "$WORK/control/compare.log"
        echo "must-fail control PASSED: the comparison cannot see the change (${*:3})"; fail=1
    else
        echo "PASS must-fail control (${*:3})"
    fi
done
[ "$fail" = 0 ] && echo "== foundation VoF film validation: PASS" ||
    { echo "== foundation VoF film validation: FAIL"; exit 1; }
