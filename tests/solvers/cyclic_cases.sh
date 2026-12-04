# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Cyclic validation cases shared by tests/solvers/openfoam_validation.sh and
# tests/parallel/parallel_validation.sh (sourced; needs the fd and newCase
# helpers of those scripts):
#   cyclicCases <work dir>
# creates channelCyclic, ductCyclicKOmegaSST and ductCyclicKEpsilon there;
#   pipeCase <dir> <cyclic|cyclicAMI> [refine] [sst]
# the pipeCyclic tutorial (needs TUT and the tight helper too).

CYCLIC_CASES_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

cyclicCases() {
# Periodic laminar channel: cyclic in x and z, walls in y, pimpleFoam from a
# smooth non-uniform velocity that is periodic in x and z (generated at the
# cell centres of the uniform blockMesh grid, so no postProcess is needed).
c16="$1/channelCyclic"
rm -rf "$c16" && mkdir -p "$c16/0" "$c16/constant" "$c16/system"
cat > "$c16/system/blockMeshDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
scale 1;
vertices ( (0 0 0) (2 0 0) (2 1 0) (0 1 0) (0 0 1) (2 0 1) (2 1 1) (0 1 1) );
blocks ( hex (0 1 2 3 4 5 6 7) (16 12 8) simpleGrading (1 1 1) );
edges ();
boundary
(
    left   { type cyclic; neighbourPatch right; faces ((0 4 7 3)); }
    right  { type cyclic; neighbourPatch left;  faces ((1 2 6 5)); }
    front  { type cyclic; neighbourPatch back;  faces ((0 3 2 1)); }
    back   { type cyclic; neighbourPatch front; faces ((4 5 6 7)); }
    walls  { type wall; faces ((0 1 5 4) (3 7 6 2)); }
);
DICT
cat > "$c16/system/controlDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application pimpleFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.1; deltaT 0.01;
writeControl timeStep; writeInterval 10; purgeWrite 0; writeFormat ascii; writePrecision 12;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable true;
DICT
cat > "$c16/system/fvSchemes" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
DICT
cat > "$c16/system/fvSolution" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers
{
    p { solver GAMG; smoother GaussSeidel; tolerance 1e-12; relTol 0; maxIter 5000; }
    pFinal { $p; }
    U { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-12; relTol 0; maxIter 5000; }
    UFinal { $U; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
DICT
cat > "$c16/constant/transportProperties" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object transportProperties; }
transportModel Newtonian;
nu 0.01;
DICT
cat > "$c16/constant/turbulenceProperties" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }
simulationType laminar;
DICT
cat > "$c16/0/p" <<'FIELD'
FoamFile { version 2.0; format ascii; class volScalarField; object p; }
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField { walls { type zeroGradient; } "(left|right|front|back)" { type cyclic; } }
FIELD
python3 - "$c16/0/U" <<'PY'
import math, sys
U = []
for k in range(8):
    for j in range(12):
        for i in range(16):
            x, y, z = (i + 0.5) / 8, (j + 0.5) / 12, (k + 0.5) / 8
            wy = math.sin(math.pi * y)
            U.append("(%.12g %.12g %.12g)" % (wy * (1 + 0.3 * math.sin(math.pi * x) * math.cos(2 * math.pi * z)),
                                              0.2 * wy * wy * math.cos(math.pi * x) * math.sin(2 * math.pi * z),
                                              0.25 * wy * math.sin(math.pi * x + 0.5)))
open(sys.argv[1], "w").write(
    "FoamFile { version 2.0; format ascii; class volVectorField; object U; }\n"
    "dimensions [0 1 -1 0 0 0 0];\n"
    "internalField nonuniform List<vector> %d\n(\n%s\n);\n" % (len(U), "\n".join(U)) +
    "boundaryField { walls { type noSlip; } \"(left|right|front|back)\" { type cyclic; } }\n")
PY

# Steady duct with k-omega SST, walls in y and cyclic front/back in z, with an
# inlet profile that is periodic in z so that the flow crosses the coupling
# (and the wall distance is computed through it).
c17="$1/ductCyclicKOmegaSST"
rm -rf "$c17" && mkdir -p "$c17/0" "$c17/constant" "$c17/system"
cat > "$c17/system/blockMeshDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
scale 1;
vertices ( (0 0 0) (4 0 0) (4 1 0) (0 1 0) (0 0 1) (4 0 1) (4 1 1) (0 1 1) );
blocks ( hex (0 1 2 3 4 5 6 7) (24 16 6) simpleGrading (1 ((0.5 0.5 4) (0.5 0.5 0.25)) 1) );
edges ();
boundary
(
    inlet  { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    front  { type cyclic; neighbourPatch back;  faces ((0 3 2 1)); }
    back   { type cyclic; neighbourPatch front; faces ((4 5 6 7)); }
    walls  { type wall; faces ((0 1 5 4) (3 7 6 2)); }
);
DICT
cat > "$c17/system/controlDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application simpleFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 20; deltaT 1;
writeControl timeStep; writeInterval 20; purgeWrite 0; writeFormat ascii; writePrecision 12;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable true;
DICT
cat > "$c17/system/fvSchemes" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) bounded Gauss linearUpwind grad(U);
    div(phi,k) bounded Gauss upwind;
    div(phi,omega) bounded Gauss upwind;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method meshWave; }
DICT
cat > "$c17/system/fvSolution" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers
{
    p { solver GAMG; smoother GaussSeidel; tolerance 1e-12; relTol 0; maxIter 5000; }
    "(U|k|omega|epsilon)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-12; relTol 0; maxIter 5000; }
}
SIMPLE { nNonOrthogonalCorrectors 0; consistent yes; }
relaxationFactors { equations { U 0.9; ".*" 0.9; } }
DICT
cat > "$c17/constant/transportProperties" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object transportProperties; }
transportModel Newtonian;
nu 1e-4;
DICT
cat > "$c17/constant/turbulenceProperties" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }
simulationType RAS;
RAS { RASModel kOmegaSST; turbulence on; printCoeffs off; }
DICT
(cd "$c17" && blockMesh > log.blockMesh 2>&1)
python3 - "$c17" <<'PY'
import math, re, sys
c = sys.argv[1]
def foamList(name):
    t = open(c + "/constant/polyMesh/" + name).read()
    t = re.sub(r"FoamFile\s*\{[^}]*\}", "", t)
    m = re.search(r"(\d+)\s*\(", t)
    return t[m.end():]
pts = [tuple(map(float, x.split())) for x in re.findall(r"\(([-0-9.e ]+)\)", foamList("points"))]
faces = [list(map(int, f.split())) for f in re.findall(r"\d+\(([0-9 ]+)\)", foamList("faces"))]
b = open(c + "/constant/polyMesh/boundary").read()
m = re.search(r"inlet\s*\{[^}]*nFaces\s+(\d+);\s*startFace\s+(\d+);", b)
n, start = int(m.group(1)), int(m.group(2))
U = []
for f in faces[start:start + n]:
    z = sum(pts[i][2] for i in f) / len(f)
    U.append("(%.12g 0 %.12g)" % (1 + 0.2 * math.sin(2 * math.pi * z), 0.1 * math.cos(2 * math.pi * z)))
def hdr(cls, obj, dims):
    return "FoamFile { version 2.0; format ascii; class %s; object %s; }\ndimensions %s;\n" % (cls, obj, dims)
d = c + "/0"
cyc = '"(front|back)" { type cyclic; }'
open(d + "/U", "w").write(hdr("volVectorField", "U", "[0 1 -1 0 0 0 0]") +
    "internalField uniform (1 0 0);\nboundaryField\n{\n"
    "    inlet { type fixedValue; value nonuniform List<vector> %d\n(\n%s\n); }\n" % (len(U), "\n".join(U)) +
    "    outlet { type zeroGradient; }\n    walls { type noSlip; }\n    %s\n}\n" % cyc)
open(d + "/p", "w").write(hdr("volScalarField", "p", "[0 2 -2 0 0 0 0]") +
    "internalField uniform 0;\nboundaryField\n{\n    inlet { type zeroGradient; }\n"
    "    outlet { type fixedValue; value uniform 0; }\n    walls { type zeroGradient; }\n    %s\n}\n" % cyc)
open(d + "/k", "w").write(hdr("volScalarField", "k", "[0 2 -2 0 0 0 0]") +
    "internalField uniform 0.00375;\nboundaryField\n{\n    inlet { type fixedValue; value uniform 0.00375; }\n"
    "    outlet { type zeroGradient; }\n    walls { type kqRWallFunction; value uniform 0.00375; }\n    %s\n}\n" % cyc)
open(d + "/omega", "w").write(hdr("volScalarField", "omega", "[0 0 -1 0 0 0 0]") +
    "internalField uniform 4;\nboundaryField\n{\n    inlet { type fixedValue; value uniform 4; }\n"
    "    outlet { type zeroGradient; }\n    walls { type omegaWallFunction; value uniform 4; }\n    %s\n}\n" % cyc)
open(d + "/nut", "w").write(hdr("volScalarField", "nut", "[0 2 -1 0 0 0 0]") +
    "internalField uniform 0;\nboundaryField\n{\n    inlet { type calculated; value uniform 0; }\n"
    "    outlet { type calculated; value uniform 0; }\n    walls { type nutkWallFunction; value uniform 0; }\n    %s\n}\n" % cyc)
PY

# The same duct with k-epsilon (wall functions next to the coupling).
c18="$1/ductCyclicKEpsilon"
newCase "$c17" "$c18"
rm -f "$c18/0/omega"
fd -entry RAS/RASModel -set kEpsilon "$c18/constant/turbulenceProperties"
fd -entry "divSchemes/div(phi,omega)" -remove "$c18/system/fvSchemes"
fd -entry "divSchemes/div(phi,epsilon)" -set "bounded Gauss upwind" "$c18/system/fvSchemes"
cat > "$c18/0/epsilon" <<'FIELD'
FoamFile { version 2.0; format ascii; class volScalarField; object epsilon; }
dimensions [0 2 -3 0 0 0 0];
internalField uniform 0.0135;
boundaryField
{
    inlet  { type fixedValue; value uniform 0.0135; }
    outlet { type zeroGradient; }
    walls  { type epsilonWallFunction; value uniform 0.0135; }
    "(front|back)" { type cyclic; }
}
FIELD
}

pipeCase() {  # dir patchType [refine] [sst]
    local c=$1
    newCase "$TUT/incompressible/simpleFoam/pipeCyclic" "$c"
    rm -rf "$c/0" && cp -r "$c/0.orig" "$c/0"
    sed -i "s/type cyclicAMI;/type $2;/" "$c/system/blockMeshDict"
    (cd "$c" && blockMesh > log.blockMesh 2>&1)
    if [ "${3:-}" = refine ]; then
        # Refine without fields (the coded inlet would need compiling), then
        # start again from the uniform 0.orig fields.
        rm -rf "$c/0"
        (cd "$c" && topoSet > log.topoSet 2>&1 && refineHexMesh c0 -overwrite > log.refineHexMesh 2>&1)
        rm -rf "$c/0" && cp -r "$c/0.orig" "$c/0"
    fi
    tight "$c" p
    fd -entry solvers/pFinal -remove "$c/system/fvSolution"
    fd -entry "solvers/(U|k|epsilon)Final" -remove "$c/system/fvSolution"
    fd -entry "solvers/(U|k|epsilon)/tolerance" -set 1e-12 "$c/system/fvSolution"
    fd -entry "solvers/(U|k|epsilon)/relTol" -set 0 "$c/system/fvSolution"
    fd -entry "solvers/(U|k|epsilon)/maxIter" -set 5000 "$c/system/fvSolution"
    fd -entry PIMPLE -remove "$c/system/fvSolution"
    fd -entry SIMPLE/residualControl -remove "$c/system/fvSolution"
    fd -entry "divSchemes/div(phi,U)" -set "bounded Gauss linearUpwind grad(U)" "$c/system/fvSchemes"
    fd -entry "divSchemes/div(phi,k)" -set "bounded Gauss upwind" "$c/system/fvSchemes"
    fd -entry "divSchemes/div(phi,epsilon)" -set "bounded Gauss upwind" "$c/system/fvSchemes"
    fd -entry endTime -set 10 "$c/system/controlDict"
    fd -entry writeInterval -set 10 "$c/system/controlDict"
    fd -entry writeFormat -set ascii "$c/system/controlDict"
    fd -entry functions -remove "$c/system/controlDict" || true
    python3 "$CYCLIC_CASES_DIR/swirl_inlet.py" "$c"
    if [ "${4:-}" = sst ]; then
        # k-omega SST (wall distance across the AMI): omega from the
        # epsilon file (inlet frequency, wall function), meshWave wallDist.
        sed 's/object *epsilon;/object omega;/; s/\[0 2 -3 0 0 0 0\]/[0 0 -1 0 0 0 0]/;
             s/turbulentMixingLengthDissipationRateInlet/turbulentMixingLengthFrequencyInlet/;
             s/epsilonWallFunction/omegaWallFunction/' "$c/0/epsilon" > "$c/0/omega"
        rm -f "$c/0/epsilon"
        fd -entry RAS/RASModel -set kOmegaSST "$c/constant/turbulenceProperties"
        sed -i 's/div(phi,epsilon)/div(phi,omega)/' "$c/system/fvSchemes"
        sed -i 's/(U|k|epsilon)/(U|k|omega)/; s/"epsilon\.\*"/"omega.*"/' "$c/system/fvSolution"
        fd -entry wallDist -add "{ method meshWave; }" "$c/system/fvSchemes"
    fi
}
