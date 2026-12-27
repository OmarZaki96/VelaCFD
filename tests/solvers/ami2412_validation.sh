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
# AMIWeights files also of a decomposed -postProcess (4 processors: the
# processors' patch points merged as v2412 merges them), and of a copy
# whose AMI faces are warped at random, serial and decomposed: v2412's
# decomposed AMI walks each processor's source faces against the target
# faces near them, which there gives other weights than the serial walk.
# Q and grad(U) computed from v2412's fields of the last time: every patch
# value, the cyclicAMI ones too (coupled gradient values, Q re-evaluated
# from its cells after the field functions).
# Must-fail controls: the same case with a v1912 banner (v1912's AMI walk
# and per-patch wall distance) must FAIL against the references; the warped
# copy's decomposed statistics must FAIL against the serial ones; Q with a
# v1912 banner (no re-evaluation) must FAIL on the cyclicAMI patches.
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
# Field functions compared on the last time (reference files named without
# parentheses).
POST_FUNCS='(Q "grad(U)" Lambda2 flowType "mag(U)" enstrophy)'
POST_FIELDS=(Q "grad(U)" Lambda2 flowType "mag(U)" enstrophy)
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

# perturbCase dir: the AMI patches' inner points moved radially at random
# (amplitude 0.06, seed 2), each side on its own: warped faces whose
# overlaps v2412's walk finds in an order-dependent way, so that the
# decomposed AMI (each processor's own walk) differs from the serial one.
perturbCase() {
    python3 - "$1/constant/polyMesh" <<'PY'
import math, random, re, sys
d = sys.argv[1]
txt = open(d + "/points").read()
m = re.search(r"\n(\d+)\n\(\n", txt)
n, st = int(m.group(1)), m.end()
rows = txt[st:].split("\n")
X = [list(map(float, l.strip("()").split())) for l in rows[:n]]
ftxt = open(d + "/faces").read()
m2 = re.search(r"\n(\d+)\n\(\n", ftxt)
F = [list(map(int, re.match(r"\d+\((.*)\)", l).group(1).split())) for l in ftxt[m2.end():].split("\n")[:int(m2.group(1))]]
b = open(d + "/boundary").read()
random.seed(2)
for name in ("AMI1", "AMI2"):
    mm = re.search(name + r"\s*\{[^}]*?nFaces\s+(\d+);[^}]*?startFace\s+(\d+);", b, re.S)
    nf, sf = int(mm.group(1)), int(mm.group(2))
    for p in sorted(set(q for f in F[sf:sf + nf] for q in f)):
        x, y, z = X[p]
        a = math.atan2(y, x)
        if z < 1e-9 or z > 0.3 - 1e-9 or a < 1e-9 or a > math.pi / 2 - 1e-9:
            continue
        r = math.hypot(x, y) + 0.06 * (2 * random.random() - 1)
        X[p] = [r * math.cos(a), r * math.sin(a), z]
open(d + "/points", "w").write(txt[:st] + "\n".join("(%.17g %.17g %.17g)" % tuple(v) for v in X) + "\n" +
                               "\n".join(rows[n:]))
PY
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
    # Field functions of the last time (their cyclicAMI patch values).
    (cd "$WORK/ref" && pimpleFoam -postProcess -time 0.006 -funcs "$POST_FUNCS" > log.post 2>&1) ||
        { tail -30 "$WORK/ref/log.post"; exit 1; }
    mkdir -p "$REF/post"
    for f in "${POST_FIELDS[@]}"; do gzip -9n -c "$WORK/ref/0.006/$f" > "$REF/post/${f//[()]/}.gz"; done
    # Decomposed: the processors' halves merged (AMIWeights of
    # `pimpleFoam -postProcess -parallel` at time 0).
    makeCase "$WORK/refPar" v2412
    (cd "$WORK/refPar" && decomposePar > log.decomposePar 2>&1 &&
        $MPIRUN -np 4 pimpleFoam -postProcess -parallel -time 0 > log.post 2>&1) ||
        { tail -30 "$WORK/refPar/log.post"; exit 1; }
    mkdir -p "$REF/AMIWeightsParallel"
    cp "$WORK/refPar/postProcessing/AMIWeights1/0/AMI1_src.vtp" "$WORK/refPar/postProcessing/AMIWeights1/0/AMI2_tgt.vtp" \
        "$REF/AMIWeightsParallel/"
    # The perturbed case: serial and decomposed.
    makeCase "$WORK/refPert" v2412
    perturbCase "$WORK/refPert"
    (cd "$WORK/refPert" && pimpleFoam -postProcess -time 0 > log.ser 2>&1 && mv postProcessing ppSer &&
        decomposePar > log.decomposePar 2>&1 &&
        $MPIRUN -np 4 pimpleFoam -postProcess -parallel -time 0 > log.par 2>&1 && mv postProcessing ppPar) ||
        { tail -30 "$WORK/refPert/log.par"; exit 1; }
    for k in Ser Par; do
        mkdir -p "$REF/AMIWeightsPerturbed$k"
        cp "$WORK/refPert/pp$k/AMIWeights1/0/"{AMI1_src.vtp,AMI2_tgt.vtp,AMIWeights.dat} "$REF/AMIWeightsPerturbed$k/"
    done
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
# Field functions from v2412's fields of the last time: every patch value
# within 1e-12 of the patch's largest, the cyclicAMI ones too (the gradient
# there is the coupled patch value w gP + (1 - w) gN; the cyclicAMI values
# of the others are evaluated again from their cell values after the field
# functions, as v2306+ do; Lambda2 is the middle eigenvalue, not minus it).
# postFields name version: Vela's field functions on a copy of the reference
# fields with that banner.
postFields() {
    makeCase "$WORK/$1" "$2"
    mkdir -p "$WORK/$1/0.006"
    cp "$WORK/ref/0.006/"{U,p,k,omega,nut} "$WORK/$1/0.006/"
    (cd "$WORK/$1" && "$BUILD/vela" -postProcess -time 0.006 -funcs "$POST_FUNCS" > log.post 2>&1) ||
        { tail -30 "$WORK/$1/log.post"; exit 1; }
}
# comparePatches dir: the field functions of dir/0.006 against the reference.
comparePatches() {
    local f
    for f in "${POST_FIELDS[@]}"; do
        gunzip -c "$REF/post/${f//[()]/}.gz" > "$WORK/ref/0.006/$f.ref"
        python3 - "$1/0.006/$f" "$WORK/ref/0.006/$f.ref" <<'PY' || return 1
import re, sys
def fields(path):
    s = open(path).read()
    out = {}
    i = s.index("internalField")
    out["internal"] = s[i:s.index("boundaryField")]
    for m in re.finditer(r"\n    (\w+)\n    \{(.*?)\n    \}", s[s.index("boundaryField"):], re.S):
        v = re.search(r"value\s+(nonuniform[^;]*);", m.group(2), re.S)
        if v:
            out[m.group(1)] = v.group(1)
    return out
def numbers(t):
    t = t[t.index(">") + 1:] if ">" in t else t
    t = t[t.index("(") + 1:]
    return [float(x) for x in re.findall(r"[-+]?[0-9.]+(?:[eE][-+]?[0-9]+)?", t)]
a, b = fields(sys.argv[1]), fields(sys.argv[2])
ok = set(a) == set(b)
for k in b:
    x, y = numbers(a.get(k, "nonuniform List<scalar> 0()")), numbers(b[k])
    sc = max([abs(t) for t in y] + [1e-300])
    good = len(x) == len(y) and all(abs(p - q) <= 1e-12 * sc for p, q in zip(x, y))
    if not good:
        print("  %s %s: differs" % (sys.argv[1].split("/")[-1], k))
    ok = ok and good
sys.exit(0 if ok else 1)
PY
    done
}
postFields postV2412 v2412
comparePatches "$WORK/postV2412" || { echo "FAIL: ami2412 (field functions)"; exit 1; }
echo "  ${POST_FIELDS[*]} patch values: ok"
# The perturbed case (warped AMI faces): serial and decomposed, each as
# v2412's own run; the decomposed one walks each processor's source faces
# against the target faces near them (its .dat differs from the serial).
makeCase "$WORK/pert" v2412
perturbCase "$WORK/pert"
(cd "$WORK/pert" && "$BUILD/vela" -postProcess -time 0 > log.ser 2>&1 && mv postProcessing ppSer &&
    "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
    $MPIRUN -np 4 "$BUILD/vela" -postProcess -parallel -time 0 > log.par 2>&1 && mv postProcessing ppPar) ||
    { tail -30 "$WORK/pert/log.par"; exit 1; }
for k in Ser Par; do
    for f in AMI1_src.vtp AMI2_tgt.vtp; do
        compareVtp "$WORK/pert/pp$k/AMIWeights1/0/$f" "$REF/AMIWeightsPerturbed$k/$f" ||
            { echo "FAIL: ami2412 (perturbed $k $f)"; exit 1; }
    done
done
# datRow <vela .dat> <reference .dat>: the statistics row within 1e-12.
datRow() {
    python3 - "$1" "$2" <<'PY'
import sys
def row(p):
    r = [l for l in open(p) if not l.startswith("#")][-1].split()
    return r[:3], [float(x) for x in r[3:] if x not in ("true", "false")]
(ha, a), (hb, b) = row(sys.argv[1]), row(sys.argv[2])
sys.exit(0 if ha == hb and len(a) == len(b) and all(abs(x - y) <= 1e-12 * max(1, abs(y)) for x, y in zip(a, b)) else 1)
PY
}
datRow "$WORK/pert/ppPar/AMIWeights1/0/AMIWeights.dat" "$REF/AMIWeightsPerturbedPar/AMIWeights.dat" ||
    { echo "FAIL: ami2412 (perturbed decomposed AMIWeights.dat)"; exit 1; }
echo "== decomposed statistics against the serial run's (must FAIL)"
if datRow "$WORK/pert/ppPar/AMIWeights1/0/AMIWeights.dat" "$REF/AMIWeightsPerturbedSer/AMIWeights.dat"; then
    echo "FAIL: the must-fail control (decomposed AMI as the serial one) passed"
    exit 1
fi
run v1912 v1912
echo "== v1912 banner, v1912 AMI walk and wall distance (must FAIL)"
if compare v1912; then
    echo "FAIL: the must-fail control (v1912 forms) passed"
    exit 1
fi
echo "== Q with a v1912 banner: no re-evaluation of its cyclicAMI values (must FAIL)"
postFields postV1912 v1912
if comparePatches "$WORK/postV1912"; then
    echo "FAIL: the must-fail control (Q of v1912 forms) passed"
    exit 1
fi
echo "PASS: ami2412 (and its must-fail control failed as it should)"
