#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate for codedFixedValue, codedMixed, the coded fvOptions sources and
# the coded function object. The Ubuntu OpenFOAM v1912 package
# cannot compile coded conditions (no wmake or headers), so each VelaCFD run
# with codedFixedValue is compared with an OpenFOAM run of the same case in
# which the coded values are given another way:
#
#   profile   simpleFoam channel: a vector inlet profile in y and z (uses
#             Cf, component, replace, gMin/gMax, localCode, codeInclude) and a
#             scalar outlet pressure profile; OpenFOAM gets the same values as
#             nonuniform fixedValue lists computed from its own face centres
#   timeVary  pimpleFoam channel: an inlet velocity that is a sine of time
#             (db().time().value(), deltaTValue()), against OpenFOAM
#             v2412's run of the same coded case (stored in
#             data/codedTimeVary: OpenFOAM here cannot compile code). It is
#             not the same as uniformFixedValue with a sine Function1:
#             OpenFOAM keeps the code in a condition of its own, so each
#             step's momentum equation sees the values of the step before
#             (5e-3 apart here, in OpenFOAM too)
#   mixed     simpleFoam channel: a codedMixed outlet velocity (refValue,
#             refGrad, valueFraction from Cf); OpenFOAM uses mixed with the
#             same values as nonuniform lists
#   source    simpleFoam channel: a vectorCodedSource adding an explicit
#             force and sink in one box of cells and an implicit term in
#             another (mesh_.C(), mesh_.V(), eqn.source(), eqn.diag(),
#             eqn.psi()); OpenFOAM uses vectorSemiImplicitSource on cellZones
#             of the same cells
#   foFields  pimpleFoam channel: a coded function object (codeData, codeRead,
#             codeExecute, codeWrite, codeEnd) writing 2 p and |U| from
#             lookupObject'ed fields; OpenFOAM uses its add and mag objects
#   foDeltaT  pimpleFoam channel: a coded codeExecute halving the time step
#             from t = 0.01 (setDeltaT); OpenFOAM is restarted at 0.01 with
#             the smaller step
#   codeStream  #codeStream in the cylinder and bump2D tutorials
#             blockMeshDicts (vela blockMesh against OpenFOAM's blockMesh on
#             the expanded text) and in a dictionary
#   cylinder, rutland  the coded function objects of the v1912 tutorials
#             potentialFoam cylinder and rhoPimpleAdiabaticFoam
#             rutlandVortex2D, unchanged; check_tutorial_code.py evaluates
#             their formulas from OpenFOAM's cell centres
#   angledDuct  rhoPorousSimpleFoam angledDuct/implicit, unchanged: a stored
#             cellZoneID field sampled on a cutting plane; OpenFOAM reads the
#             same field made by setFields
#
# Must-fail control: each case runs again with one constant in the code
# changed by 0.1%, and that comparison must FAIL. A last check gives code
# that does not compile and expects a clear error.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/coded/openfoam_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
COMPARE="$HERE/../solvers/compare_fields.py"
BUILD=$(cd "${1:?usage: openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v simpleFoam >/dev/null || { echo "OpenFOAM is not sourced (simpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
echo "== OpenFOAM: $(command -v simpleFoam), work dir: $WORK"

# postProcess reads function objects, which the Ubuntu v1912 package aborts
# on (dictionary::digest); see tests/functionObjects/openfoam_validation.sh.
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
fd() { foamDictionary "$@" >/dev/null; }
H='FoamFile { version 2.0; format ascii; class dictionary; object dict; }'

channel() {  # dir application endTime deltaT
    local d=$1
    rm -rf "$d" && mkdir -p "$d/system" "$d/constant" "$d/0"
    cat > "$d/system/blockMeshDict" <<EOF
$H
vertices ( (0 0 0) (1 0 0) (1 0.25 0) (0 0.25 0) (0 0 0.25) (1 0 0.25) (1 0.25 0.25) (0 0.25 0.25) );
blocks ( hex (0 1 2 3 4 5 6 7) (20 8 8) simpleGrading (1 1 1) );
boundary (
 inlet { type patch; faces ((0 4 7 3)); }
 outlet { type patch; faces ((1 2 6 5)); }
 walls { type wall; faces ((0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); }
);
EOF
    cat > "$d/system/controlDict" <<EOF
$H
application $2; startFrom startTime; startTime 0; stopAt endTime; endTime $3; deltaT $4;
writeControl runTime; writeInterval $3; purgeWrite 0; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
EOF
    if [ "$2" = simpleFoam ]; then
        cat > "$d/system/fvSchemes" <<EOF
$H
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) bounded Gauss linearUpwind grad(U); div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
        cat > "$d/system/fvSolution" <<EOF
$H
solvers {
 p { solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; maxIter 5000; }
 U { solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0; maxIter 5000; }
}
SIMPLE { nNonOrthogonalCorrectors 0; consistent yes; }
relaxationFactors { equations { ".*" 0.9; } }
EOF
    else
        cat > "$d/system/fvSchemes" <<EOF
$H
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
        cat > "$d/system/fvSolution" <<EOF
$H
solvers {
 "(p|pFinal)" { solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; maxIter 5000; }
 "(U|UFinal)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0; maxIter 5000; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOF
    fi
    printf '%s\ntransportModel Newtonian; nu 1e-3;\n' "$H" > "$d/constant/transportProperties"
    printf '%s\nsimulationType laminar;\n' "$H" > "$d/constant/turbulenceProperties"
    cat > "$d/0/p" <<'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object p; }
dimensions [0 2 -2 0 0 0 0]; internalField uniform 0;
boundaryField { inlet { type zeroGradient; } outlet { type fixedValue; value uniform 0; } walls { type zeroGradient; } }
EOF
    (cd "$d" && blockMesh > log.blockMesh 2>&1) || { echo "$d: blockMesh failed"; exit 1; }
}

uField() {  # file inlet-entry
    cat > "$1" <<EOF
FoamFile { version 2.0; format ascii; class volVectorField; object U; }
dimensions [0 1 -1 0 0 0 0]; internalField uniform (1 0 0);
boundaryField { inlet { $2 } outlet { type zeroGradient; } walls { type noSlip; } }
EOF
}

# --- profile: coded vector inlet and scalar outlet, vs nonuniform lists ---------------
v="$WORK/profile_vela"
channel "$v" simpleFoam 8 1
uField "$v/0/U" 'type codedFixedValue; value uniform (1 0 0); name inletProfile;
    codeInclude #{ #include <cmath> #};
    localCode #{ static scalar bump(scalar e) { return 4.0*e*(1.0 - e); } #};
    code
    #{
        const vectorField& C = this->patch().Cf();
        const scalarField y(C.component(vector::Y));
        const scalarField z(C.component(vector::Z));
        const scalar y0 = gMin(y), y1 = gMax(y), z0 = gMin(z), z1 = gMax(z);
        vectorField v(this->patch().size(), vector::zero);
        forAll(v, i)
        {
            const scalar ey = (y[i] - y0)/(y1 - y0)*0.8 + 0.1;
            const scalar ez = (z[i] - z0)/(z1 - z0)*0.8 + 0.1;
            v[i] = vector(1.5*bump(ey)*bump(ez), 0, 0);
        }
        v.replace(vector::Y, 0.02*(y - y0));
        operator==(v);
    #};'
fd -entry boundaryField.outlet -set '{ type codedFixedValue; value uniform 0; name outletP;
    code #{ operator==(0.01*sqr(this->patch().Cf().component(vector::Y))); #}; }' "$v/0/p"

c="$WORK/profile"
rm -rf "$c" && cp -r "$v" "$c"
of postProcess -case "$c" -func writeCellCentres -time 0 > "$c/log.postProcess" 2>&1 ||
    { echo "postProcess writeCellCentres failed"; tail "$c/log.postProcess"; exit 1; }
python3 - "$c" "$v" <<'EOF'
import re, sys
case, velaCase = sys.argv[1], sys.argv[2]
text = open(f"{case}/0/C").read()
def patch(name):
    m = re.search(name + r"\s*\{[^}]*?value\s+nonuniform\s+List<vector>\s*(\d+)\s*\((.*?)\)\s*;", text, re.S)
    return [tuple(float(x) for x in t.split()) for t in re.findall(r"\(([^()]*)\)", m.group(2))]
def bump(e): return 4.0*e*(1.0 - e)
C = patch("inlet")
y = [p[1] for p in C]; z = [p[2] for p in C]
y0, y1, z0, z1 = min(y), max(y), min(z), max(z)
U = []
for yi, zi in zip(y, z):
    ey = (yi - y0)/(y1 - y0)*0.8 + 0.1
    ez = (zi - z0)/(z1 - z0)*0.8 + 0.1
    U.append((1.5*bump(ey)*bump(ez), 0.02*(yi - y0), 0.0))
P = [0.01*(p[1]*p[1]) for p in patch("outlet")]
r = repr
u = "nonuniform List<vector> %d(%s)" % (len(U), " ".join("(%s %s %s)" % tuple(map(r, t)) for t in U))
p = "nonuniform List<scalar> %d(%s)" % (len(P), " ".join(map(r, P)))
s = open(f"{case}/0/U").read()
a, b = s.index("inlet {"), s.index("outlet {")
open(f"{case}/0/U", "w").write(s[:a] + "inlet { type fixedValue; value %s; } " % u + s[b:])
s = open(f"{case}/0/p").read()
a, b = s.index("outlet"), s.index("walls")
open(f"{case}/0/p", "w").write(s[:a] + "outlet { type fixedValue; value %s; }\n    " % p + s[b:])
# The coded case starts from the same boundary values (OpenFOAM, like
# VelaCFD, builds the initial flux from the value entry).
s = open(f"{velaCase}/0/U").read()
open(f"{velaCase}/0/U", "w").write(s.replace("value uniform (1 0 0); name inletProfile", "value %s; name inletProfile" % u, 1))
s = open(f"{velaCase}/0/p").read()
a = s.index("outlet")
s2 = s[:a] + re.sub(r"value\s+uniform 0;", "value %s;" % p, s[a:], count=1)
open(f"{velaCase}/0/p", "w").write(s2)
EOF
rm -f "$c/0/C" "$c/0/Cx" "$c/0/Cy" "$c/0/Cz"
grep -q "nonuniform" "$v/0/U" && grep -q "nonuniform" "$v/0/p" || { echo "profile: initial values not set"; exit 1; }

# --- timeVary: coded sine of time vs OpenFOAM v2412's run of it (stored) ----------------
v="$WORK/timeVary_vela"
channel "$v" pimpleFoam 0.02 0.002
uField "$v/0/U" 'type codedFixedValue; value uniform (1 0 0); name inletSine;
    code
    #{
        const scalar t = this->db().time().value();
        const scalar on = this->db().time().deltaTValue() > 0 ? 1.0 : 0.0;
        operator==(vector(on*(1.0 + 0.5*sin(2.0*constant::mathematical::pi*25.0*t)), 0, 0));
    #};'
c="$WORK/timeVary"
rm -rf "$c" && cp -r "$v" "$c"
uField "$c/0/U" 'type uniformFixedValue; value uniform (1 0 0);
    uniformValue { type sine; amplitude 0.5; frequency 25; scale (1 0 0); level (1 0 0); }'

# --- mixed: codedMixed outlet velocity vs mixed with the same lists -------------------
v="$WORK/mixed_vela"
channel "$v" simpleFoam 8 1
uField "$v/0/U" 'type fixedValue; value uniform (1 0 0);'
fd -entry boundaryField.outlet -set '{ type codedMixed; refValue uniform (0 0 0); refGradient uniform (0 0 0);
    valueFraction uniform 0; value uniform (1 0 0); name outletMixed;
    code
    #{
        const scalarField y(this->patch().Cf().component(vector::Y));
        this->refValue() = vector(0.8, 0, 0) + y*vector(1, 0.05, 0);
        this->refGrad() = 0.4*y*vector(1, 0, 0);
        this->valueFraction() = 0.2 + 2.0*y;
    #}; }' "$v/0/U"
c="$WORK/mixed"
rm -rf "$c" && cp -r "$v" "$c"
of postProcess -case "$c" -func writeCellCentres -time 0 > "$c/log.postProcess" 2>&1 ||
    { echo "postProcess writeCellCentres failed"; tail "$c/log.postProcess"; exit 1; }
python3 - "$c" "$v" <<'EOF'
import re, sys
case, velaCase = sys.argv[1], sys.argv[2]
text = open(f"{case}/0/C").read()
m = re.search(r"outlet\s*\{[^}]*?value\s+nonuniform\s+List<vector>\s*(\d+)\s*\((.*?)\)\s*;", text, re.S)
y = [float(t.split()[1]) for t in re.findall(r"\(([^()]*)\)", m.group(2))]
r = repr
def vl(vals): return "nonuniform List<vector> %d(%s)" % (len(vals), " ".join("(%s %s %s)" % tuple(map(r, t)) for t in vals))
def sl(vals): return "nonuniform List<scalar> %d(%s)" % (len(vals), " ".join(map(r, vals)))
refV = vl([(0.8 + yi*1, 0 + yi*0.05, 0 + yi*0) for yi in y])
refG = vl([(0.4*yi*1, 0.4*yi*0, 0.4*yi*0) for yi in y])
frac = sl([0.2 + 2.0*yi for yi in y])
entries = "refValue %s; refGradient %s; valueFraction %s;" % (refV, refG, frac)
# Both runs start from the same parameters.
for d, mixedType in ((case, "mixed"), (velaCase, None)):
    s = open(f"{d}/0/U").read()
    a, b = s.index("outlet"), s.index("walls")
    blk = s[a:b]
    if mixedType:
        blk = "outlet { type mixed; %s value uniform (1 0 0); }\n    " % entries
    else:
        blk = re.sub(r"refValue\s+uniform\s*\(\s*0\s+0\s+0\s*\);", "refValue %s;" % refV, blk, count=1)
        blk = re.sub(r"refGradient\s+uniform\s*\(\s*0\s+0\s+0\s*\);", "refGradient %s;" % refG, blk, count=1)
        blk = re.sub(r"valueFraction\s+uniform 0;", "valueFraction %s;" % frac, blk, count=1)
    open(f"{d}/0/U", "w").write(s[:a] + blk + s[b:])
EOF
rm -f "$c/0/C" "$c/0/Cx" "$c/0/Cy" "$c/0/Cz"
[ "$(grep -c nonuniform "$v/0/U")" -ge 3 ] || { echo "mixed: initial parameters not set"; exit 1; }

# --- source: vectorCodedSource vs vectorSemiImplicitSource on a cellZone -------------
v="$WORK/source_vela"
channel "$v" simpleFoam 8 1
uField "$v/0/U" 'type fixedValue; value uniform (1 0 0);'
cat > "$v/constant/fvOptions" <<EOF
$H
boxForce
{
    type vectorCodedSource; selectionMode all; fields (U); name boxForce;
    codeInclude #{ #};
    codeCorrect #{ #};
    codeSetValue #{ #};
    codeAddSup
    #{
        const vectorField& C = mesh_.C();
        const scalarField& V = mesh_.V();
        vectorField& Su = eqn.source();
        scalarField& D = eqn.diag();
        forAll(C, i)
        {
            // Explicit force and sink (semiImplicitSource treats a
            // negative Sp explicitly).
            if (C[i].x() > 0.3 && C[i].x() < 0.5)
            {
                Su[i] += V[i]*(vector(0.5, 0.1, 0) - 2.0*eqn.psi()[i]);
            }
            // Implicit (diagonal) term: a positive Sp.
            if (C[i].x() > 0.6 && C[i].x() < 0.7)
            {
                D[i] -= 0.5*V[i];
            }
        }
    #};
}
EOF
c="$WORK/source"
rm -rf "$c" && cp -r "$v" "$c"
cat > "$c/system/topoSetDict" <<EOF
$H
actions (
 { name zoneSet; type cellSet; action new; source boxToCell; sourceInfo { box (0.3 -1 -1) (0.5 1 1); } }
 { name zone; type cellZoneSet; action new; source setToCellZone; sourceInfo { set zoneSet; } }
 { name zoneSetB; type cellSet; action new; source boxToCell; sourceInfo { box (0.6 -1 -1) (0.7 1 1); } }
 { name zoneB; type cellZoneSet; action new; source setToCellZone; sourceInfo { set zoneSetB; } }
);
EOF
(cd "$c" && topoSet > log.topoSet 2>&1) || { echo "source: topoSet failed"; exit 1; }
cat > "$c/constant/fvOptions" <<EOF
$H
boxForce { type vectorSemiImplicitSource; selectionMode cellZone; cellZone zone; volumeMode specific;
           injectionRateSuSp { U ((0.5 0.1 0) -2); } }
sink { type vectorSemiImplicitSource; selectionMode cellZone; cellZone zoneB; volumeMode specific;
       injectionRateSuSp { U ((0 0 0) 0.5); } }
EOF

# --- foFields: coded function object reading, computing and writing fields ----------
# The coded object (codeData, codeRead from its dictionary, codeExecute
# counting executes, codeWrite) writes 2 p and |U| with their boundary
# values; OpenFOAM computes the same with its add (p + p) and mag function
# objects.
v="$WORK/foFields_vela"
channel "$v" pimpleFoam 0.02 0.002
uField "$v/0/U" 'type fixedValue; value uniform (1 0 0);'
cat >> "$v/system/controlDict" <<'EOF'
functions
{
    fields
    {
        type            coded;
        libs            (utilityFunctionObjects);
        name            codedFields;
        writeControl    writeTime;
        scale           2;
        codeData
        #{
            scalar scale_ = 0;
            label nExec_ = 0;
        #};
        codeRead
        #{
            scale_ = dict.get<scalar>("scale");
        #};
        codeExecute
        #{
            ++nExec_;
        #};
        codeWrite
        #{
            const volScalarField& p = mesh().lookupObject<volScalarField>("p");
            const volVectorField& U = mesh().lookupObject<volVectorField>("U");
            volScalarField sp(IOobject("scaledP", mesh().time().timeName(), mesh()), p);
            sp.primitiveFieldRef() = scale_*p.primitiveField();
            forAll(sp.boundaryField(), patchi)
            {
                sp.boundaryFieldRef()[patchi] = scale_*p.boundaryField()[patchi];
            }
            sp.write();
            volScalarField magU
            (
                IOobject("magUc", mesh().time().timeName(), mesh(), IOobject::NO_READ, IOobject::AUTO_WRITE),
                mesh(),
                dimensionedScalar("zero", dimVelocity, 0)
            );
            magU.primitiveFieldRef() = mag(U.primitiveField());
            forAll(magU.boundaryField(), patchi)
            {
                magU.boundaryFieldRef()[patchi] = mag(U.boundaryField()[patchi]);
            }
            magU.write();
            Info<< "codedFields: executes " << nExec_ << ", inlet patch "
                << mesh().boundaryMesh().findPatchID("inlet") << endl;
        #};
        codeEnd
        #{
            Info<< "codedFields: end after " << nExec_ << " executes" << endl;
        #};
    }
}
EOF
c="$WORK/foFields"
rm -rf "$c" && cp -r "$v" "$c"
python3 - "$c/system/controlDict" <<'EOF'
import sys
p = sys.argv[1]
s = open(p).read()
s = s[:s.index("functions")] + """functions
{
    scaled { type add; libs (fieldFunctionObjects); fields (p p); result scaledP; writeControl writeTime; }
    magU { type mag; libs (fieldFunctionObjects); field U; result magUc; writeControl writeTime; }
}
"""
open(p, "w").write(s)
EOF

# --- foDeltaT: coded codeExecute halving the time step from t = 0.01 --------------------
# OpenFOAM runs to 0.01 and is restarted there with the smaller step.
v="$WORK/foDeltaT_vela"
channel "$v" pimpleFoam 0.02 0.002
uField "$v/0/U" 'type fixedValue; value uniform (1 0 0);'
fd -entry writeInterval -set 0.01 "$v/system/controlDict"
cat >> "$v/system/controlDict" <<'EOF'
functions
{
    step
    {
        type    coded;
        libs    (utilityFunctionObjects);
        name    halveStep;
        codeExecute
        #{
            const Time& runTime = mesh().time();
            if (runTime.value() > 0.01 - 1e-9)
            {
                const_cast<Time&>(runTime).setDeltaT(0.5*0.002);
            }
        #};
    }
}
EOF
c="$WORK/foDeltaT"
rm -rf "$c" && cp -r "$v" "$c"
python3 - "$c/system/controlDict" <<'EOF'
import sys
p = sys.argv[1]
s = open(p).read()
open(p, "w").write(s[:s.index("functions")])
EOF
fd -entry endTime -set 0.01 "$c/system/controlDict"
(cd "$c" && pimpleFoam > log.pimpleFoam.first 2>&1) || { echo "foDeltaT: first OpenFOAM run failed"; exit 1; }
fd -entry startFrom -set latestTime "$c/system/controlDict"
fd -entry endTime -set 0.02 "$c/system/controlDict"
fd -entry deltaT -set 0.001 "$c/system/controlDict"

# --- run and compare -----------------------------------------------------------------
fail=0
vela() { "$BUILD/vela" -strict -case "$1" > "$2" 2>&1; }
for entry in "profile|8|0/U|s/1.5\*bump/1.5015*bump/|U p phi" \
             "timeVary|0.02|0/U|s/0.5\*sin/0.5005*sin/|U p phi" \
             "mixed|8|0/U|s/0.2 + 2.0\*y/0.2002 + 2.0*y/|U p phi" \
             "source|8|constant/fvOptions|s/D\\[i\\] -= 0.5/D[i] -= 0.5005/|U p phi" \
             "foFields|0.02|system/controlDict|s/scale           2;/scale           2.002;/|U p phi scaledP magUc" \
             "foDeltaT|0.02|system/controlDict|s/0.01 - 1e-9/0.008 - 1e-9/|U p phi"; do
    IFS="|" read -r name t ctlFile ctlSed fields <<<"$entry"
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    app=$(foamDictionary -entry application -value "$c/system/controlDict")
    rm -rf "${v}_control" && cp -r "$v" "${v}_control"
    if [ "$name" = timeVary ]; then
        mkdir -p "$c/$t"
        for f in $fields; do gunzip -c "$HERE/data/codedTimeVary/$f.gz" > "$c/$t/$f"; done
    else
        (cd "$c" && of $app > "log.$app" 2>&1) || { echo "$name: $app failed"; tail "$c/log.$app"; exit 1; }
    fi
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail -30 "$v/log.vela"; fail=1; continue; }
    echo "== $name ($app, t = $t)"
    python3 "$COMPARE" "$v/$t" "$c/$t" 1e-10 $fields || fail=1
    if [ "$name" = foFields ]; then
        # codeData persists: one execute per step (10 steps), codeEnd runs.
        grep -q "codedFields: executes 10, inlet patch 0" "$v/log.vela" &&
            grep -q "codedFields: end after 10 executes" "$v/log.vela" ||
            { echo "  coded function object log lines missing"; grep codedFields "$v/log.vela"; fail=1; }
    fi
    sed -i "$ctlSed" "${v}_control/$ctlFile"
    if cmp -s "${v}_control/$ctlFile" "$v/$ctlFile"; then echo "  control edit did not apply: $ctlSed"; fail=1; fi
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$t" "$c/$t" 1e-10 $fields > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see a 0.1% change"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

# --- tutorials: the coded function objects of two v1912 tutorials, unchanged ------------
# potentialFoam cylinder (codeEnd: analytic UA and the error field, whole-field
# algebra on volume fields) and rhoPimpleAdiabaticFoam rutlandVortex2D
# (system/preProcess run with -postProcess -dict: codeWrite overwrites the
# solver's U, p and T, corrects their boundaries and writes them). OpenFOAM
# cannot compile them, so check_tutorial_code.py evaluates the same formulas
# from OpenFOAM's cell centres. Control: one constant of the code x1.001.
TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/basic/potentialFoam/cylinder" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
tutCase() {  # src dst
    rm -rf "$2" && cp -r "$1" "$2" && chmod -R u+w "$2"
    rm -rf "$2/0" && cp -r "$2/0.orig" "$2/0"
    fd -entry writeFormat -set ascii "$2/system/controlDict"
    fd -entry writePrecision -set 17 "$2/system/controlDict"
}
v="$WORK/cylinder_vela"
tutCase "$TUT/basic/potentialFoam/cylinder" "$v"
# Its blockMeshDict computes the vertices with #codeStream (see the
# codeStream cases below).
"$BUILD/vela" blockMesh -case "$v" > "$v/log.blockMesh" 2>&1 || { echo "cylinder: vela blockMesh failed"; tail "$v/log.blockMesh"; exit 1; }
v="$WORK/rutland_vela"
tutCase "$TUT/compressible/rhoPimpleAdiabaticFoam/rutlandVortex2D" "$v"
(cd "$v" && blockMesh > log.blockMesh 2>&1) || { echo "rutland: blockMesh failed"; tail "$v/log.blockMesh"; exit 1; }
for entry in "cylinder|system/controlDict|s/pow((radius\/magCentres),2)/pow((1.001*radius\/magCentres),2)/|-withFunctionObjects -writePhi -writep" \
             "rutland|system/preProcess|s/scalar UInf = 50;/scalar UInf = 50.05;/|-postProcess -dict system/preProcess"; do
    IFS="|" read -r name ctlFile ctlSed opts <<<"$entry"
    v="$WORK/${name}_vela"
    m="$WORK/${name}_centres"
    rm -rf "$m" && mkdir -p "$m" && cp -r "$v/constant" "$v/system" "$v/0" "$m/"
    (cd "$m" && of postProcess -func writeCellCentres > log.postProcess 2>&1) ||
        { echo "$name: writeCellCentres failed"; tail "$m/log.postProcess"; exit 1; }
    rm -rf "${v}_control" && cp -r "$v" "${v}_control"
    # shellcheck disable=SC2086
    "$BUILD/vela" -strict -case "$v" $opts > "$v/log.vela" 2>&1 || { echo "$name: vela failed"; tail -30 "$v/log.vela"; fail=1; continue; }
    echo "== $name (tutorial coded function object, vela $opts)"
    python3 "$HERE/check_tutorial_code.py" "$name" "$v" "$m/0/C" 1e-12 || fail=1
    sed -i "$ctlSed" "${v}_control/$ctlFile"
    if cmp -s "${v}_control/$ctlFile" "$v/$ctlFile"; then echo "  control edit did not apply: $ctlSed"; fail=1; fi
    # shellcheck disable=SC2086
    "$BUILD/vela" -strict -case "${v}_control" $opts > "${v}_control/log.vela" 2>&1 || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$HERE/check_tutorial_code.py" "$name" "${v}_control" "$m/0/C" 1e-12 > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see a 0.1% change"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

# --- angledDuct: the cellZoneID coded function object of rhoPorousSimpleFoam ---------
# angledDuct/implicit, unchanged (to t = 10, written every 5): localCode
# builds a stored zeroGradient field from mesh.cellZones() (cellZoneMesh,
# cellZone::index(), UIndirectList, store(), correctBoundaryConditions) that
# the cuttingPlane surfaces object samples. OpenFOAM gets the same field from
# setFields (zoneToCell) through readFields, and the planes are compared.
# Control: the zone value x1.001.
a="$WORK/angledDuct_vela"
src="$TUT/compressible/rhoPorousSimpleFoam/angledDuct"
rm -rf "$a" && cp -r "$src/implicit" "$a" && chmod -R u+w "$a"
rm -rf "$a/0" "$a/constant" && cp -r "$src/common/0.orig" "$a/0" && cp -r "$src/common/constant" "$a/constant"
m4 "$src/common/blockMeshDict.m4" > "$a/system/blockMeshDict"
# (sed: foamDictionary would expand the #include "sampling" into controlDict)
sed -i -e 's/^endTime .*/endTime         10;/' -e 's/^writeInterval .*/writeInterval   5;/' "$a/system/controlDict"
grep -q '^endTime         10;' "$a/system/controlDict" && grep -q '^writeInterval   5;' "$a/system/controlDict" ||
    { echo "angledDuct: controlDict edit did not apply"; exit 1; }
(cd "$a" && blockMesh > log.blockMesh 2>&1) || { echo "angledDuct: blockMesh failed"; tail "$a/log.blockMesh"; exit 1; }
r="$WORK/angledDuct"
rm -rf "$r" && cp -r "$a" "$r"
cat > "$r/0/cellZoneID" <<'EOT'
FoamFile { version 2.0; format ascii; class volScalarField; object cellZoneID; }
dimensions [0 0 0 0 0 0 0];
internalField uniform -1;
boundaryField { ".*" { type zeroGradient; } }
EOT
cat > "$r/system/setFieldsDict" <<'EOT'
FoamFile { version 2.0; format ascii; class dictionary; object setFieldsDict; }
defaultFieldValues ( volScalarFieldValue cellZoneID -1 );
regions
(
    zoneToCell { name inlet; fieldValues ( volScalarFieldValue cellZoneID 0 ); }
    zoneToCell { name porosity; fieldValues ( volScalarFieldValue cellZoneID 1 ); }
    zoneToCell { name outlet; fieldValues ( volScalarFieldValue cellZoneID 2 ); }
);
EOT
python3 - "$r/system/sampling" <<'EOT'
import sys
p = sys.argv[1]
s = open(p).read()
i, j = s.index("cellZoneID\n{"), s.index("plane\n{")
s = s[:i] + ("cellZoneID\n{\n    type readFields;\n    libs (fieldFunctionObjects);\n"
             "    fields (cellZoneID);\n    executeControl writeTime;\n}\n\n") + s[j:]
open(p, "w").write(s)
EOT
(cd "$r" && setFields > log.setFields 2>&1 && for t in 5 10; do mkdir -p $t && cp 0/cellZoneID $t/; done &&
    of rhoPorousSimpleFoam > log.rhoPorousSimpleFoam 2>&1) ||
    { echo "angledDuct: OpenFOAM failed"; tail "$r/log.rhoPorousSimpleFoam"; exit 1; }
rm -rf "${a}_control" && cp -r "$a" "${a}_control"
sed -i 's/= scalar(zn.index());/= 1.001*scalar(zn.index());/' "${a}_control/system/sampling"
if cmp -s "${a}_control/system/sampling" "$a/system/sampling"; then echo "  angledDuct control edit did not apply"; fail=1; fi
for k in "$a" "${a}_control"; do
    "$BUILD/vela" -strict -case "$k" > "$k/log.vela" 2>&1 || { echo "angledDuct: vela failed"; tail -30 "$k/log.vela"; fail=1; }
done
echo "== angledDuct (tutorial coded cellZoneID function object, sampled on the cutting plane)"
python3 "$HERE/../functionObjects/compare_postprocessing.py" "$a" "$r" 1e-12 || fail=1
if python3 "$HERE/../functionObjects/compare_postprocessing.py" "${a}_control" "$r" 1e-12 > "${a}_control/compare.txt"; then
    echo "  must-fail control: PASSED the comparison, so the gate cannot see a 0.1% change"
    cat "${a}_control/compare.txt"; fail=1
else
    echo "  must-fail control: detected (as required)"
fi

# --- codeStream: #codeStream in dictionaries -----------------------------------------
# The blockMeshDicts of the v1912 tutorials potentialFoam cylinder (vertices)
# and simpleFoam bump2D (spline edges), unchanged, meshed by vela blockMesh;
# OpenFOAM meshes the same dictionaries with the code's output written in by
# expand_code_stream.py (at the stream precision, controlDict's
# writePrecision). The points must be identical; a control changes one
# constant of the code. A last dictionary checks $variables in the code and
# #codeStream at keyword level (floatingObject's momentOfInertia code).
for entry in "cylinder|basic/potentialFoam/cylinder|s/point(0.5, 0, -0.5)/point(0.5005, 0, -0.5)/" \
             "bump2D|incompressible/simpleFoam/bump2D|s/0.05\*pow4/0.05005*pow4/"; do
    IFS="|" read -r name src ctlSed <<<"$entry"
    v="$WORK/codeStream_${name}_vela"
    c="$WORK/codeStream_${name}"
    rm -rf "$v" "$c" "${v}_control"
    cp -r "$TUT/$src" "$v" && chmod -R u+w "$v"
    cp -r "$v" "$c" && cp -r "$v" "${v}_control"
    prec=$(foamDictionary -entry writePrecision -value "$c/system/controlDict")
    python3 "$HERE/expand_code_stream.py" "$name" "$c/system/blockMeshDict" "$prec"
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "codeStream $name: OpenFOAM blockMesh failed"; exit 1; }
    "$BUILD/vela" blockMesh -case "$v" > "$v/log.vela" 2>&1 || { echo "codeStream $name: vela blockMesh failed"; tail "$v/log.vela"; fail=1; continue; }
    echo "== codeStream $name (vela blockMesh, tutorial dictionary unchanged)"
    pts() { sed -n '/^(/,$p' "$1/constant/polyMesh/points"; }
    if [ "$(pts "$v")" = "$(pts "$c")" ]; then echo "  points: identical"; else echo "  points: DIFFER"; fail=1; fi
    sed -i "$ctlSed" "${v}_control/system/blockMeshDict"
    if cmp -s "${v}_control/system/blockMeshDict" "$v/system/blockMeshDict"; then echo "  control edit did not apply"; fail=1; fi
    "$BUILD/vela" blockMesh -case "${v}_control" > "${v}_control/log.vela" 2>&1 || { echo "codeStream $name: control failed"; fail=1; continue; }
    if [ "$(pts "${v}_control")" = "$(pts "$c")" ]; then
        echo "  must-fail control: points still identical"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done
d="$WORK/codeStreamDict"
rm -rf "$d" && mkdir -p "$d/system"
cat > "$d/system/testDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object testDict; }
Lx 0.3; Ly 0.2; Lz 0.5; mass 15;
momentOfInertia #codeStream
{
    codeInclude
    #{
        #include "diagTensor.H"
    #};
    code
    #{
        scalar sqrLx = sqr($Lx);
        scalar sqrLy = sqr($Ly);
        scalar sqrLz = sqr($Lz);
        os  <<
            $mass
           *diagTensor(sqrLy + sqrLz, sqrLx + sqrLz, sqrLx + sqrLy)/12.0;
    #};
};
#codeStream
{
    code
    #{
        os << "generated " << 2*$Lx << ";" << nl;
    #};
}
EOF
got=$("$BUILD/vela" foamDictionary -entry momentOfInertia -value "$d/system/testDict" 2>&1 | tr -s ' ')
got2=$("$BUILD/vela" foamDictionary -entry generated -value "$d/system/testDict" 2>&1)
if [ "$got" = "( 0.3625 0.425 0.1625 )" ] && [ "$got2" = "0.6" ]; then
    echo "== codeStream dictionary: \$variables and keyword-level output read back (as required)"
else
    echo "== codeStream dictionary: got '$got' and '$got2'"; fail=1
fi

# Code outside the supported interface stops with the compiler's message.
b="$WORK/badCode"
rm -rf "$b" && cp -r "$WORK/profile_vela" "$b" && rm -rf "$b/dynamicCode" "$b/8"
fd -entry boundaryField.outlet.code -set '#{ const volScalarField& q = this->db().lookupObject<volScalarField>("p"); #}' "$b/0/p"
if vela "$b" "$b/log.vela"; then
    echo "== badCode: vela ran code that cannot compile"; fail=1
elif grep -q "failed to compile" "$b/log.vela" && grep -q "lookupObject" "$b/log.vela"; then
    echo "== badCode: compilation error reported (as required)"
else
    echo "== badCode: unexpected failure"; tail -20 "$b/log.vela"; fail=1
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all coded condition and source cases passed"
