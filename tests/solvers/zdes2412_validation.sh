#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's SpalartAllmarasDDES `shielding
# ZDES2020` (Deck & Renard 2020: the shielding function lowered by the
# nuTilda- and vorticity-gradient terms along the nearest-wall normal, with
# the exactDistance wall distance and its normals, `nRequired yes`), the
# v2412 DEShybrid scheme with its nut limiter (GAM extension, nutLim 10)
# and the blendingFactor function object of DEShybrid (the face factor's
# minimum per cell), as the incompressible/pimpleFoam/LES/NACA4412
# tutorial uses them. OpenFOAM v1912, which CI installs, has none of
# these, so the results are compared with what OpenFOAM v2412 computed for
# the same case, stored in tests/solvers/data/zdes2412 (17 digits).
#
# Case: a 2-D channel 1 x 0.5 (24 x 12 cells, graded towards both walls)
# started from a sheared velocity and a nuTilda that falls towards the
# middle (so that the ZDES2020 terms act), a uniform inlet at 1 m/s, pimpleFoam with SpalartAllmarasDDES
# (delta cubeRootVol, shielding ZDES2020) and nutLowReWallFunction walls,
# div(phi,U) DEShybrid linear/linearUpwind with nutLim 10.0, 3 steps of
# 0.005 s, every linear solver converged to 1e-14; turbulenceFields fd and
# blendingFactor(U) at every step. U, p, nuTilda, nut, fd and
# blendingFactor(U) must agree within 1e-8 of their largest reference
# value, and the fd patch values entry by entry.
# DESModelRegions without a DES model (Smagorinsky): the regions field, the
# file (header only) and the log line as v2412 writes them; control: the
# v1912 banner (field named after the object).
# Must-fail controls: shielding standard (the ZDES terms), and nutLim
# written `10` (v2412 reads a whole number there as 0, so the GAM limiter
# is off), must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/solvers/zzdes2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "zdes2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: zdes2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/zdes2412"
FIELDS="$HERE/compare_fields.py"
TOL=1e-8
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

banner() {
    cat <<EOB
/*--------------------------------*- C++ -*----------------------------------*\\
| =========                 |                                                 |
| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\\\    /   O peration     | Version:  $1                                 |
|   \\\\  /    A nd           | Website:  www.openfoam.com                      |
|    \\\\/     M anipulation  |                                                 |
\\*---------------------------------------------------------------------------*/
EOB
}

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

# makeCase dir shielding nutLim: the case (v2412 banner).
makeCase() {
    local c=$1 ver=v2412 shield=$2 nutlim=$3
    rm -rf "$c"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { banner "$ver"; header dictionary controlDict
      cat <<'EOD'
application pimpleFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.015; deltaT 0.005;
writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
EOD
      cat <<'EOD'
functions
{
    turbulenceFields1 { type turbulenceFields; libs (fieldFunctionObjects); writeControl writeTime; fields (fd); }
    blendingFactor1 { type blendingFactor; libs (fieldFunctionObjects); field U; writeControl writeTime; log false; }
}
EOD
    } > "$c/system/controlDict"
    { header dictionary blockMeshDict
      cat <<'EOD'
vertices ((0 0 0) (1 0 0) (1 0.5 0) (0 0.5 0) (0 0 0.05) (1 0 0.05) (1 0.5 0.05) (0 0.5 0.05));
blocks (hex (0 1 2 3 4 5 6 7) (24 12 1) simpleGrading (1 ((0.5 0.5 4) (0.5 0.5 0.25)) 1));
edges ();
boundary (
 inlet { type patch; faces ((0 4 7 3)); }
 outlet { type patch; faces ((1 2 6 5)); }
 walls { type wall; faces ((0 1 5 4) (3 7 6 2)); }
 frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOD
    } > "$c/system/blockMeshDict"
    { header dictionary fvSchemes
      cat <<'EOD'
ddtSchemes { default backward; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,nuTilda) Gauss linear; div(phi,U) Gauss DEShybrid linear linearUpwind grad(U) delta 0.65 1 1 0 1 1 NUTLIM;
             div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method exactDistance; nRequired yes; }
EOD
    } | sed "s/NUTLIM/$nutlim/" > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOD'
solvers
{
    "(p|pcorr)" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "(p|pcorr)Final" { $p; }
    "(U|nuTilda)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
    "(U|nuTilda)Final" { $U; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOD
    } > "$c/system/fvSolution"
    { header dictionary transportProperties; echo 'transportModel Newtonian; nu 1e-05;'; } > "$c/constant/transportProperties"
    { header dictionary turbulenceProperties
      echo 'simulationType LES; LES { LESModel SpalartAllmarasDDES; turbulence on; printCoeffs off; delta cubeRootVol;'
      echo "  SpalartAllmarasDDESCoeffs { shielding $shield; } cubeRootVolCoeffs { deltaCoeff 1; } }"; } > "$c/constant/turbulenceProperties"
    # A sheared start whose vorticity, and nuTilda, fall away from each
    # wall over part of the channel, so that the ZDES2020 terms act (the
    # wall-distance normal n points into the wall: grad(nuTilda).n > 0 and
    # grad(mag(curl U)).n > 0 there).
    python3 - "$c/0" <<'PY'
import math, sys
r = 4 ** 0.2
lo = [0.25 * (r - 1) / (r ** 6 - 1) * r ** k for k in range(6)]
sizes = lo + lo[::-1]
ys, y = [], 0.0
for h in sizes:
    ys.append(y + 0.5 * h)
    y += h
U = ["(%.17g 0 0)" % (1 - 0.5 * math.cos(2 * math.pi * yc / 0.5)) for yc in ys for _ in range(24)]
nt = ["%.17g" % (4e-5 + 4e-4 * math.cos(math.pi * yc / 0.5) ** 2) for yc in ys for _ in range(24)]
def write(name, cls, dims, values, bcs):
    with open(sys.argv[1] + "/" + name, "w") as f:
        f.write("FoamFile { version 2.0; format ascii; class %s; object %s; }\n" % (cls, name))
        f.write("dimensions %s;\ninternalField nonuniform List<%s> %d\n(\n%s\n);\n" % (
            dims, "vector" if cls == "volVectorField" else "scalar", len(values), "\n".join(values)))
        f.write("boundaryField { %s }\n" % bcs)
write("U", "volVectorField", "[0 1 -1 0 0 0 0]", U,
      "inlet { type fixedValue; value uniform (1 0 0); } outlet { type zeroGradient; } "
      "walls { type noSlip; } frontAndBack { type empty; }")
write("nuTilda", "volScalarField", "[0 2 -1 0 0 0 0]", nt,
      "inlet { type fixedValue; value uniform 4e-5; } outlet { type zeroGradient; } "
      "walls { type fixedValue; value uniform 0; } frontAndBack { type empty; }")
PY
    { header volScalarField p
      echo 'dimensions [0 2 -2 0 0 0 0]; internalField uniform 0;'
      echo 'boundaryField { inlet { type zeroGradient; } outlet { type fixedValue; value uniform 0; }'
      echo '  walls { type zeroGradient; } frontAndBack { type empty; } }'; } > "$c/0/p"
    { header volScalarField nut
      echo 'dimensions [0 2 -1 0 0 0 0]; internalField uniform 0;'
      echo 'boundaryField { inlet { type calculated; value uniform 0; } outlet { type calculated; value uniform 0; }'
      echo '  walls { type nutLowReWallFunction; value uniform 0; } frontAndBack { type empty; } }'; } > "$c/0/nut"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { cat "$c/log.blockMesh"; exit 1; }
}

# noDesCase dir banner: the case with Smagorinsky (no DES model), linear
# convection and a DESModelRegions function object (default result name).
noDesCase() {
    makeCase "$1" ZDES2020 10.0
    sed -i 's/LESModel SpalartAllmarasDDES/LESModel Smagorinsky/; s/SpalartAllmarasDDESCoeffs { shielding [A-Za-z0-9]*; }//' \
        "$1/constant/turbulenceProperties"
    sed -i 's/    turbulenceFields1 .*/    dmr { type DESModelRegions; libs (fieldFunctionObjects); writeControl writeTime; }/; /    blendingFactor1 /d' \
        "$1/system/controlDict"
    sed -i 's/div(phi,U) Gauss DEShybrid[^;]*;/div(phi,U) Gauss linear;/' "$1/system/fvSchemes"
    [ "$2" = v1912 ] && sed -i 's/Version:  v2412/Version:  v1912/' "$1/system/controlDict"
    return 0
}

FIELDS_LIST="U p nuTilda nut turbulenceProperties:fd blendingFactor(U)"
TIMES="0.005 0.01 0.015"

if [ -n "${MAKE_REFERENCE:-}" ]; then
    command -v pimpleFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    makeCase "$WORK/ref" ZDES2020 10.0
    (cd "$WORK/ref" && pimpleFoam > log.pimpleFoam 2>&1) || { tail -30 "$WORK/ref/log.pimpleFoam"; exit 1; }
    rm -rf "$REF"
    mkdir -p "$REF"
    for t in $TIMES; do
        mkdir -p "$REF/$t"
        for f in $FIELDS_LIST; do gzip -9n -c "$WORK/ref/$t/$f" > "$REF/$t/$f.gz"; done
    done
    noDesCase "$WORK/refnd" v2412
    (cd "$WORK/refnd" && pimpleFoam > log.pimpleFoam 2>&1) || { tail -30 "$WORK/refnd/log.pimpleFoam"; exit 1; }
    mkdir -p "$REF/noDES"
    gzip -9n -c "$WORK/refnd/0.015/regions" > "$REF/noDES/regions.gz"
    cp "$WORK/refnd/postProcessing/dmr/0/DESModelRegions.dat" "$REF/noDES/"
    echo "reference written to $REF"
    exit 0
fi

# run name shielding nutLim: Vela on that case.
run() {
    makeCase "$WORK/$1" "$2" "$3"
    (cd "$WORK/$1" && "$BUILD/vela" -strict -case . > log.vela 2>&1) || { tail -30 "$WORK/$1/log.vela"; exit 1; }
}

# compare name fields...: every stored time and the given fields within TOL.
compare() {
    local ok=0 t f c=$1
    shift
    for t in $TIMES; do
        mkdir -p "$WORK/ref/$t"
        for f in $FIELDS_LIST; do gunzip -c "$REF/$t/$f.gz" > "$WORK/ref/$t/$f"; done
        python3 "$FIELDS" "$WORK/$c/$t" "$WORK/ref/$t" "$TOL" "$@" || ok=1
    done
    return $ok
}

run zdes ZDES2020 10.0
echo "== ZDES2020 shielding, DEShybrid nutLim 10.0 (must PASS)"
# shellcheck disable=SC2086
compare zdes $FIELDS_LIST || { echo "FAIL: zdes2412"; exit 1; }
# The patch values of fd, entry by entry.
for t in $TIMES; do
    f=turbulenceProperties:fd
    python3 - "$WORK/zdes/$t/$f" "$WORK/ref/$t/$f" <<'PY' || { echo "FAIL: zdes2412 ($t/$f patch values)"; exit 1; }
import re, sys
def patches(path):
    s = open(path).read()
    b = s[s.index("boundaryField"):]
    return re.findall(r"[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?", b)
a, b = patches(sys.argv[1]), patches(sys.argv[2])
err = max([abs(float(x) - float(y)) for x, y in zip(a, b)] + [0]) if len(a) == len(b) else float("inf")
print("  %s patch values: max |diff| %.2e" % (sys.argv[1].split("/")[-1], err))
sys.exit(0 if err <= 1e-8 else 1)
PY
done
for ctl in "standard 10.0:shielding standard" "ZDES2020 10:nutLim written 10, which v2412 reads as 0"; do
    args=${ctl%%:*}
    run control $args
    echo "== must-fail control (${ctl#*:})"
    # shellcheck disable=SC2086
    if compare control U nuTilda turbulenceProperties:fd blendingFactor\(U\) > "$WORK/control.log" 2>&1; then
        cat "$WORK/control.log"
        echo "FAIL: the must-fail control (${ctl#*:}) passed"
        exit 1
    fi
    echo "  detected (as required)"
done
# DESModelRegions without a DES model: the field stays 0 (v2412 default
# name "regions"), the file gets only its header, execute only logs.
# Control: a v1912 banner names the field after the object (dmr).
for ban in v2412 v1912; do
    noDesCase "$WORK/nd$ban" $ban
    (cd "$WORK/nd$ban" && "$BUILD/vela" -strict -case . > log.vela 2>&1) || { tail -30 "$WORK/nd$ban/log.vela"; exit 1; }
    ok=1
    cmp -s <(gunzip -c "$REF/noDES/regions.gz" | sed -n '/^dimensions/,$p') <(sed -n '/^dimensions/,$p' "$WORK/nd$ban/0.015/regions" 2>/dev/null) || ok=0
    cmp -s "$REF/noDES/DESModelRegions.dat" "$WORK/nd$ban/postProcessing/dmr/0/DESModelRegions.dat" || ok=0
    grep -q "No DES turbulence model found in database" "$WORK/nd$ban/log.vela" || ok=0
    if [ $ban = v2412 ]; then
        [ $ok = 1 ] || { echo "FAIL: zdes2412 (DESModelRegions without a DES model)"; exit 1; }
        echo "== DESModelRegions without a DES model: regions field, file and log as v2412"
    else
        [ $ok = 0 ] || { echo "FAIL: the must-fail control (DESModelRegions, v1912 banner) passed"; exit 1; }
        echo "== must-fail control (DESModelRegions result name, v1912 banner)"
        echo "  detected (as required)"
    fi
done
echo "PASS: zdes2412 (and its must-fail controls failed as they should)"
