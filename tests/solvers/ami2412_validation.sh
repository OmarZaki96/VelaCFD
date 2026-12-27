#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the OpenFOAM v2412 forms that a case with a v2412
# banner selects: the v2412 cyclicAMI walk (advancingFrontAMI +
# faceAreaWeightAMI: projected face areas, bounding-box-centre seeds, the
# 0.95 restart from each vertex) and the near-wall distance over all wall
# patches together (cellDistFuncs useCombinedWallPatch), and the
# AMIWeights function object's writeFields VTK files. OpenFOAM v1912,
# which CI installs, has neither, so the results are compared with what
# OpenFOAM v2412 computed for the same case, stored in
# tests/solvers/data/ami2412 (17 digits).
#
# Case: a 90 degree annular sector split at r = 0.5 into an inner block
# (r 0.2..0.5, 7 x 9 x 4 cells) and an outer block (r 0.5..1, 6 x 7 x 3
# cells) coupled by cyclicAMI on their faceted, non-matching curved faces;
# walls hub, shroud, side1, side2, floor and a lid moving at (0.3 0 0),
# so cells in the corners touch two wall patches. pimpleFoam, kOmegaSST
# with omegaWallFunction and nutkWallFunction, 3 steps of 0.002 s, every
# linear solver converged to 1e-14. The mesh is made by `vela blockMesh`.
# U, p, k, omega and nut must agree within 1e-8 of their largest
# reference value.
# Must-fail control: the same case with a v1912 banner (v1912's AMI walk
# and per-patch wall distance) must FAIL against the references.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/solvers/ami2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "ami2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: ami2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/ami2412"
FIELDS="$HERE/compare_fields.py"
TOL=1e-8
MPIRUN=${MPIRUN:-mpirun --allow-run-as-root --oversubscribe}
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

# makeCase dir version: the case with the banner of that release.
makeCase() {
    local c=$1 ver=$2
    rm -rf "$c"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { banner "$ver"; header dictionary controlDict
      cat <<'EOD'
application pimpleFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.006; deltaT 0.002;
writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
EOD
      if [ "$ver" = v2412 ]; then
          echo 'functions { AMIWeights1 { type AMIWeights; libs (fieldFunctionObjects); writeFields true; writeControl writeTime; } }'
      fi
    } > "$c/system/controlDict"
    python3 - "$c/system/blockMeshDict" <<'PY'
import math, sys
def pt(r, a, z):
    return (r * math.cos(math.radians(a)), r * math.sin(math.radians(a)), z)
H = 0.3
blocks = []
verts = []
def block(r0, r1, nr, na, nz):
    base = len(verts)
    for z in (0, H):
        verts.extend([pt(r0, 0, z), pt(r1, 0, z), pt(r1, 90, z), pt(r0, 90, z)])
    return base
b0 = block(0.2, 0.5, 7, 9, 4)
b1 = block(0.5, 1.0, 6, 7, 3)
def hexs(b):
    return " ".join(str(b + i) for i in (0, 1, 2, 3, 4, 5, 6, 7))
def arcs(b, r0, r1):
    out = []
    for z, o in ((0, 0), (H, 4)):
        out.append("arc %d %d (%r %r %r)" % ((b + o + 1, b + o + 2) + pt(r1, 45, z)))
        out.append("arc %d %d (%r %r %r)" % ((b + o + 0, b + o + 3) + pt(r0, 45, z)))
    return out
def face(b, idx):
    return "(" + " ".join(str(b + i) for i in idx) + ")"
s = "FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }\n"
s += "vertices (\n" + "\n".join("(%r %r %r)" % v for v in verts) + "\n);\n"
s += "blocks (\n hex (%s) (7 9 4) simpleGrading (1 1 1)\n hex (%s) (6 7 3) simpleGrading (1 1 1)\n);\n" % (hexs(b0), hexs(b1))
s += "edges (\n" + "\n".join(arcs(b0, 0.2, 0.5) + arcs(b1, 0.5, 1.0)) + "\n);\n"
s += """boundary (
 hub { type wall; faces (%s); }
 shroud { type wall; faces (%s); }
 side1 { type wall; faces (%s %s); }
 side2 { type wall; faces (%s %s); }
 floor { type wall; faces (%s %s); }
 lid { type wall; faces (%s %s); }
 AMI1 { type cyclicAMI; neighbourPatch AMI2; transform noOrdering; faces (%s); }
 AMI2 { type cyclicAMI; neighbourPatch AMI1; transform noOrdering; faces (%s); }
);
""" % (face(b0, (0, 4, 7, 3)), face(b1, (1, 2, 6, 5)),
       face(b0, (0, 1, 5, 4)), face(b1, (0, 1, 5, 4)),
       face(b0, (3, 7, 6, 2)), face(b1, (3, 7, 6, 2)),
       face(b0, (0, 3, 2, 1)), face(b1, (0, 3, 2, 1)),
       face(b0, (4, 5, 6, 7)), face(b1, (4, 5, 6, 7)),
       face(b0, (1, 2, 6, 5)), face(b1, (0, 4, 7, 3)))
open(sys.argv[1], "w").write(s)
PY
    { header dictionary fvSchemes
      cat <<'EOD'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linearUpwind grad(U); div(phi,k) Gauss upwind; div(phi,omega) Gauss upwind;
             div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method meshWave; }
EOD
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOD'
solvers
{
    "(p|pcorr)" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "(p|pcorr)Final" { $p; }
    "(U|k|omega)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
    "(U|k|omega)Final" { $U; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
EOD
    } > "$c/system/fvSolution"
    { header dictionary decomposeParDict; echo 'numberOfSubdomains 4; method simple; coeffs { n (2 2 1); }'; } \
        > "$c/system/decomposeParDict"
    { header dictionary transportProperties; echo 'transportModel Newtonian; nu 1e-05;'; } > "$c/constant/transportProperties"
    { header dictionary turbulenceProperties
      echo 'simulationType RAS; RAS { RASModel kOmegaSST; turbulence on; printCoeffs off; }'; } \
        > "$c/constant/turbulenceProperties"
    local w="hub|shroud|side1|side2|floor"
    { header volVectorField U
      echo 'dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0);'
      echo "boundaryField { \"($w)\" { type noSlip; } lid { type movingWallVelocity; value uniform (0.3 0 0); }"
      echo '  "AMI.*" { type cyclicAMI; value uniform (0 0 0); } }'; } > "$c/0/U"
    { header volScalarField p
      echo 'dimensions [0 2 -2 0 0 0 0]; internalField uniform 0;'
      echo "boundaryField { \"($w|lid)\" { type zeroGradient; } \"AMI.*\" { type cyclicAMI; value uniform 0; } }"; } > "$c/0/p"
    { header volScalarField k
      echo 'dimensions [0 2 -2 0 0 0 0]; internalField uniform 0.004;'
      echo "boundaryField { \"($w|lid)\" { type kqRWallFunction; value uniform 0.004; } \"AMI.*\" { type cyclicAMI; value uniform 0.004; } }"; } > "$c/0/k"
    { header volScalarField omega
      echo 'dimensions [0 0 -1 0 0 0 0]; internalField uniform 2;'
      echo "boundaryField { \"($w|lid)\" { type omegaWallFunction; value uniform 2; } \"AMI.*\" { type cyclicAMI; value uniform 2; } }"; } > "$c/0/omega"
    { header volScalarField nut
      echo 'dimensions [0 2 -1 0 0 0 0]; internalField uniform 0;'
      echo "boundaryField { \"($w|lid)\" { type nutkWallFunction; value uniform 0; } \"AMI.*\" { type cyclicAMI; value uniform 0; } }"; } > "$c/0/nut"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { cat "$c/log.blockMesh"; exit 1; }
}

FIELDS_LIST="U p k omega nut"
TIMES="0.002 0.004 0.006"

if [ -n "${MAKE_REFERENCE:-}" ]; then
    command -v pimpleFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    makeCase "$WORK/ref" v2412
    (cd "$WORK/ref" && pimpleFoam > log.pimpleFoam 2>&1) || { tail -30 "$WORK/ref/log.pimpleFoam"; exit 1; }
    rm -rf "$REF"
    mkdir -p "$REF"
    for t in $TIMES; do
        mkdir -p "$REF/$t"
        for f in $FIELDS_LIST; do gzip -9n -c "$WORK/ref/$t/$f" > "$REF/$t/$f.gz"; done
    done
    mkdir -p "$REF/AMIWeights"
    cp "$WORK/ref/postProcessing/AMIWeights1/0.006/AMI1_src.vtp" "$WORK/ref/postProcessing/AMIWeights1/0.006/AMI2_tgt.vtp" \
        "$REF/AMIWeights/"
    # Decomposed: the processors' halves merged (AMIWeights of
    # `pimpleFoam -postProcess -parallel` at time 0).
    makeCase "$WORK/refPar" v2412
    (cd "$WORK/refPar" && decomposePar > log.decomposePar 2>&1 &&
        $MPIRUN -np 4 pimpleFoam -postProcess -parallel -time 0 > log.post 2>&1) ||
        { tail -30 "$WORK/refPar/log.post"; exit 1; }
    mkdir -p "$REF/AMIWeightsParallel"
    cp "$WORK/refPar/postProcessing/AMIWeights1/0/AMI1_src.vtp" "$WORK/refPar/postProcessing/AMIWeights1/0/AMI2_tgt.vtp" \
        "$REF/AMIWeightsParallel/"
    echo "reference written to $REF"
    exit 0
fi

# run name version: Vela on the case with that banner.
run() {
    makeCase "$WORK/$1" "$2"
    (cd "$WORK/$1" && "$BUILD/vela" -strict -case . > log.vela 2>&1) || { tail -30 "$WORK/$1/log.vela"; exit 1; }
}

# compare name: every stored time and field within TOL.
compare() {
    local ok=0 t f
    for t in $TIMES; do
        mkdir -p "$WORK/ref/$t"
        for f in $FIELDS_LIST; do gunzip -c "$REF/$t/$f.gz" > "$WORK/ref/$t/$f"; done
        # shellcheck disable=SC2086
        python3 "$FIELDS" "$WORK/$1/$t" "$WORK/ref/$t" "$TOL" $FIELDS_LIST || ok=1
    done
    return $ok
}

run v2412 v2412
echo "== v2412 banner (must PASS)"
compare v2412 || { echo "FAIL: ami2412"; exit 1; }
# AMIWeights writeFields (v2412): the weight-sum VTK files at the last
# time, the text identical, the base64 blocks' size headers and integer
# arrays identical, the Float32 values within 1e-6.
compareVtp() {  # <vela file> <reference file>
    python3 - "$1" "$2" <<'PY'
import base64, re, struct, sys
def parse(path):
    s = open(path).read()
    blocks = re.findall(r"<DataArray type='(\w+)' Name='(\w+)'[^>]*>\s*([A-Za-z0-9+/=]+)\s*</DataArray>", s)
    out = []
    for kind, name, b64 in blocks:
        raw = base64.b64decode(b64)
        head, body = struct.unpack("<Q", raw[:8])[0], raw[8:]
        vals = struct.unpack("<" + ("f" if kind == "Float32" else "i") * (len(body) // 4), body)
        out.append((name, head, vals))
    return re.sub(r">\s*[A-Za-z0-9+/=]+\s*<", "><", s), out
ta, a = parse(sys.argv[1])
tb, b = parse(sys.argv[2])
ok = ta == tb and len(a) == len(b)
for (na, ha, va), (nb, hb, vb) in zip(a, b):
    good = na == nb and ha == hb and len(va) == len(vb)
    if good and isinstance(vb[0], float):
        good = max(abs(x - y) for x, y in zip(va, vb)) <= 1e-6 * max(abs(y) for y in vb)
    elif good:
        good = va == vb
    ok = ok and good
print("  %s: %s" % (sys.argv[1].split("/")[-1], "ok" if ok else "DIFFERS"))
sys.exit(0 if ok else 1)
PY
}
for f in AMI1_src.vtp AMI2_tgt.vtp; do
    compareVtp "$WORK/v2412/postProcessing/AMIWeights1/0.006/$f" "$REF/AMIWeights/$f" || { echo "FAIL: ami2412 ($f)"; exit 1; }
done
# The same files of a decomposed -postProcess (time 0): the processors'
# patch points merged as v2412's PatchTools::gatherAndMerge does.
makeCase "$WORK/par" v2412
(cd "$WORK/par" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
    $MPIRUN -np 4 "$BUILD/vela" -postProcess -parallel -time 0 > log.post 2>&1) ||
    { tail -30 "$WORK/par/log.post"; exit 1; }
for f in AMI1_src.vtp AMI2_tgt.vtp; do
    compareVtp "$WORK/par/postProcessing/AMIWeights1/0/$f" "$REF/AMIWeightsParallel/$f" ||
        { echo "FAIL: ami2412 (decomposed $f)"; exit 1; }
done
run v1912 v1912
echo "== v1912 banner, v1912 AMI walk and wall distance (must FAIL)"
if compare v1912; then
    echo "FAIL: the must-fail control (v1912 forms) passed"
    exit 1
fi
echo "PASS: ami2412 (and its must-fail control failed as it should)"
