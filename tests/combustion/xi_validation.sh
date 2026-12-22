#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates of the premixed combustion solver: VelaCFD (the `vela`
# command, as XiFoam) against a real OpenFOAM installation, on the XiFoam
# tutorial moriyoshiHomogeneous (heheuPsiThermo, homogeneousMixture,
# Gulders laminar flame speed, Xi transport, LaunderSharmaKE, ignition at
# the corner of two symmetry planes, two outer iterations):
#   - moriyoshiHomogeneous: the tutorial's schemes, 50 steps;
#   - moriyoshiHomogeneousUpwind: ha and hau upwind in the multivariate
#     scheme div(phi,ft_b_ha_hau), with the tutorial's DILU solvers, to
#     1 ms (200 steps; the flame grows to a few cells);
#   - moriyoshiHomogeneousModels: that case with SuModel transport and
#     XiModel algebraic, to 0.5 ms, with the XiReactionRate function
#     object (St and wdot);
#   - moriyoshiHomogeneousPart2: the upwind case restarted from
#     OpenFOAM's 1 ms results with a 10 us time step, 20 steps;
#   - moriyoshiHomogeneousHydrogen(Lean): RaviPetersen flame speed of
#     hydrogen, in and below its tabulated equivalence-ratio range;
#   - moriyoshiHomogeneousEquilibrium: SuModel equilibrium with a constant
#     laminar flame speed, to 0.5 ms;
#   - moriyoshiHomogeneousStretched (XiDyMFoam): the upwind case with its
#     right plane moved 10 mm in 1 ms (displacementLaplacian), to 0.5 ms;
#   - moriyoshiHomogeneousTranslating (XiDyMFoam): the upwind case moving as
#     a solid body (linearMotion), to 0.5 ms;
#   - oscillatingCylinder (XiDyMFoam tutorial): a codedFixedValue point
#     condition moves the cylinder (OpenFOAM: the same sine as
#     uniformFixedValue), upwind, 20 steps;
#   - annularCombustorTurbine (XiDyMFoam tutorial): inhomogeneous mixture,
#     LES kEqn, a rotating cellZone behind cyclicAMI, a
#     cylindricalInletVelocity inlet and waveTransmissive outlet. The mesh
#     is the tutorial's without snappyHexMesh refinement; the rotor turns at
#     200 rad/s (the tutorial's 2000 makes v1912 itself fail), the initial U
#     is a smooth non-uniform field (perturb_u.py) and the scalars are
#     upwind, so no limiter switches on round-off; 20 steps of 2 us.
# With the tutorial's limitedLinear ha and hau, the multivariate limiter is
# set where the enthalpy is uniform by differences of one unit in the last
# place between neighbouring cells, and it switches between 0 and 1 on
# them; the difference grows by about a factor 10 every 20 steps (about
# 1e-6 after 50 steps, 1e-2 after 200). That case is short and compared at
# 1e-5;
# the upwind cases agree to round-off and are compared at 1e-9. All runs
# solve to 1e-13 or tighter. VelaCFD runs with -strict, so every setting of
# these cases must be honoured.
#
# Must-fail controls: each comparison is repeated with the reactants'
# molecular weight changed by 0.1% in the VelaCFD copy, and that comparison
# must FAIL. A determinism gate runs the upwind case twice (to 0.5 ms) with
# binary output and requires identical bytes; its control changes the
# reactants' molecular weight by one unit in the last place and requires
# different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/combustion/xi_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases (and skips the
# determinism gate).

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: xi_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v XiFoam >/dev/null || { echo "OpenFOAM is not sourced (XiFoam not found)"; exit 1; }
# OpenFOAM v1912 as packaged for Ubuntu aborts when a case has function
# objects (dictionary::digest() fails on its SHA1 stream; see
# tests/functionObjects/openfoam_validation.sh): a small LD_PRELOAD library
# returns a fixed digest.
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/combustion/XiFoam/RAS/moriyoshiHomogeneous" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/combustion/XiFoam/RAS/moriyoshiHomogeneous"
echo "== OpenFOAM: $(command -v XiFoam), tutorial: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
newCase() {  # src dst
    rm -rf "$2"
    cp -r "$1" "$2"
    chmod -R u+w "$2"
    rm -rf "$2"/[1-9]* "$2"/0.[0-9]* "$2"/log.* "$2"/constant/polyMesh
    fd -entry writePrecision -set 17 "$2/system/controlDict"
    fd -entry writeFormat -set ascii "$2/system/controlDict"
    fd -entry startFrom -set startTime "$2/system/controlDict"
}
endTime() {  # case time
    fd -entry endTime -set "$2" "$1/system/controlDict"
    fd -entry writeInterval -set "$2" "$1/system/controlDict"
    fd -entry writeControl -set adjustableRunTime "$1/system/controlDict"
}
solvers() {  # case preconditioner tolerance
    local k
    for k in '"(U|b|Su|Xi|ha|hau|k|epsilon)"' '"(U|b|Su|Xi|ha|hau|k|epsilon)Final"'; do
        fd -entry "solvers/$k" -set "{ solver PBiCGStab; preconditioner $2; tolerance $3; relTol 0; maxIter 2000; }" \
            "$1/system/fvSolution"
    done
    for k in '"(p|rho)"' '"(p|rho)Final"'; do
        fd -entry "solvers/$k" -set "{ solver PCG; preconditioner DIC; tolerance $3; relTol 0; maxIter 2000; }" \
            "$1/system/fvSolution"
    done
}
mvUpwind() {  # case
    fd -entry 'divSchemes/div(phi,ft_b_ha_hau)' \
        -set "Gauss multivariateSelection { fu limitedLinear01 1; ft limitedLinear01 1; b limitedLinear01 1; ha upwind; hau upwind; }" \
        "$1/system/fvSchemes"
}
# Molecular weight of a mixture component (default: the reactants) *= factor,
# or the next double above it (ulp).
perturbW() {  # case factor|ulp [component]
    python3 - "$1/constant/thermophysicalProperties" "$2" "${3:-reactants}" <<'PY'
import math, re, sys
p, how, comp = sys.argv[1], sys.argv[2], sys.argv[3]
s = open(p).read()
i = re.search(r"^" + comp + r"\s*\{", s, re.M).end()
m = re.compile(r"(molWeight\s+)([-+0-9.eE]+)").search(s, i)
old = float(m.group(2))
new = math.nextafter(old, math.inf) if how == "ulp" else old * float(how)
open(p, "w").write(s[: m.start(2)] + repr(new) + s[m.end(2):])
print(f"  control: {comp} molWeight {old!r} -> {new!r}")
PY
}

# --- cases -------------------------------------------------------------------
cases=()
declare -A tolerance=() mesher=() component=()
FIELDS="U p T Tu b Xi Su St k epsilon nut alphat phi rho"

c="$WORK/moriyoshiHomogeneous"
newCase "$TUT" "$c"
endTime "$c" 0.00025
solvers "$c" none 1e-13
cases+=("moriyoshiHomogeneous 0.00025 $FIELDS")
tolerance[moriyoshiHomogeneous]=1e-5

c="$WORK/moriyoshiHomogeneousUpwind"
newCase "$TUT" "$c"
endTime "$c" 0.001
solvers "$c" DILU 1e-14
mvUpwind "$c"
cases+=("moriyoshiHomogeneousUpwind 0.001 $FIELDS")
tolerance[moriyoshiHomogeneousUpwind]=1e-9

c="$WORK/moriyoshiHomogeneousModels"
newCase "$WORK/moriyoshiHomogeneousUpwind" "$c"
endTime "$c" 0.0005
fd -entry SuModel -set transport "$c/constant/combustionProperties"
fd -entry XiModel -set algebraic "$c/constant/combustionProperties"
# the XiReactionRate function object: St = Xi Su and wdot = St |grad b|
fd -entry functions -set "{ XiRate { type XiReactionRate; libs (fieldFunctionObjects); writeControl writeTime; } }" \
    "$c/system/controlDict"
cases+=("moriyoshiHomogeneousModels 0.0005 $FIELDS wdot")
tolerance[moriyoshiHomogeneousModels]=1e-9

c="$WORK/moriyoshiHomogeneousEquilibrium"
newCase "$WORK/moriyoshiHomogeneousUpwind" "$c"
endTime "$c" 0.0005
fd -entry SuModel -set equilibrium "$c/constant/combustionProperties"
fd -entry laminarFlameSpeedCorrelation -set constant "$c/constant/combustionProperties"
cases+=("moriyoshiHomogeneousEquilibrium 0.0005 $FIELDS")
tolerance[moriyoshiHomogeneousEquilibrium]=1e-9

# moriyoshiHomogeneousHydrogen (the tutorial Allrun's third case): the
# RaviPetersen laminar flame speed of HydrogenInAir with the hydrogen
# thermophysical properties, at its equivalence ratio 1 (in the tabulated
# range, pressure interpolated between its first two points) and at 0.4
# (below the range: extended linearly from its bound).
hydrogen() {  # case equivalenceRatio
    fd -entry laminarFlameSpeedCorrelation -set RaviPetersen "$1/constant/combustionProperties"
    fd -entry fuel -set HydrogenInAir "$1/constant/combustionProperties"
    fd -entry equivalenceRatio -set "equivalenceRatio [0 0 0 0 0 0 0] $2" "$1/constant/combustionProperties"
    mv "$1/constant/thermophysicalProperties" "$1/constant/thermophysicalProperties.propane"
    mv "$1/constant/thermophysicalProperties.hydrogen" "$1/constant/thermophysicalProperties"
}
c="$WORK/moriyoshiHomogeneousHydrogen"
newCase "$WORK/moriyoshiHomogeneousUpwind" "$c"
endTime "$c" 0.0005
hydrogen "$c" 1
cases+=("moriyoshiHomogeneousHydrogen 0.0005 $FIELDS")
tolerance[moriyoshiHomogeneousHydrogen]=1e-9

c="$WORK/moriyoshiHomogeneousHydrogenLean"
newCase "$WORK/moriyoshiHomogeneousUpwind" "$c"
endTime "$c" 0.0005
hydrogen "$c" 0.4
cases+=("moriyoshiHomogeneousHydrogenLean 0.0005 $FIELDS")
tolerance[moriyoshiHomogeneousHydrogenLean]=1e-9

# moriyoshiHomogeneousPart2 (the tutorial Allrun's second case): the
# upwind case restarted from OpenFOAM's 1 ms results (latestTime) with the
# time step doubled to 10 us, 20 steps. Needs moriyoshiHomogeneousUpwind's
# OpenFOAM run, which comes first in the case loop.
c="$WORK/moriyoshiHomogeneousPart2"
newCase "$WORK/moriyoshiHomogeneousUpwind" "$c"
fd -entry startFrom -set latestTime "$c/system/controlDict"
fd -entry deltaT -set 1e-05 "$c/system/controlDict"
endTime "$c" 0.0012
fd -entry writeControl -set timeStep "$c/system/controlDict"
fd -entry writeInterval -set 20 "$c/system/controlDict"
part2Mesh() {  # case
    local src="$WORK/moriyoshiHomogeneousUpwind/0.001"
    [ -d "$src" ] || { echo "moriyoshiHomogeneousPart2 needs moriyoshiHomogeneousUpwind's OpenFOAM run ($src)"; return 1; }
    (cd "$1" && blockMesh > log.blockMesh 2>&1) && cp -r "$src" "$1/"
}
cases+=("moriyoshiHomogeneousPart2 0.0012 $FIELDS")
tolerance[moriyoshiHomogeneousPart2]=1e-9
mesher[moriyoshiHomogeneousPart2]=part2Mesh

xidym() {  # case
    fd -entry application -set XiDyMFoam "$1/system/controlDict"
    fd -entry "divSchemes/div(meshPhi,p)" -add "Gauss linear" "$1/system/fvSchemes"
    # XiDyMFoam reads g (readGravitationalAcceleration.H) but does not use it.
    cat > "$1/constant/g" <<'B'
FoamFile { version 2.0; format ascii; class uniformDimensionedVectorField; object g; }
dimensions [0 1 -2 0 0 0 0];
value (0 0 0);
B
    fd -entry 'solvers/"(cellDisplacement|pcorr).*"' \
        -add '{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }' "$1/system/fvSolution"
}
c="$WORK/moriyoshiHomogeneousStretched"
newCase "$WORK/moriyoshiHomogeneousUpwind" "$c"
endTime "$c" 0.0005
xidym "$c"
cat > "$c/constant/dynamicMeshDict" <<'B'
FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }
dynamicFvMesh dynamicMotionSolverFvMesh;
motionSolverLibs ("libfvMotionSolvers.so");
motionSolver displacementLaplacian;
displacementLaplacianCoeffs { diffusivity uniform; }
B
# The moving right plane is a slip wall (a point displacement on a symmetry
# plane is not allowed); its fields are zero-gradient.
sed -i "/^ *right$/,/}/s/symmetryPlane/wall/" "$c/system/blockMeshDict"
for f in "$c"/0/*; do
    case $(basename "$f") in
        U) fd -entry boundaryField/right -set '{ type slip; }' "$f" ;;
        *) fd -entry boundaryField/right -set '{ type zeroGradient; }' "$f" ;;
    esac
done
cat > "$c/0/pointDisplacement" <<'B'
FoamFile { version 2.0; format ascii; class pointVectorField; object pointDisplacement; }
dimensions [0 1 0 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    "(left|top|bottom)" { type symmetryPlane; }
    right { type uniformFixedValue; uniformValue table ((0 (0 0 0)) (0.001 (0.001 0 0))); value uniform (0 0 0); }
    frontAndBack { type empty; }
}
B
cases+=("moriyoshiHomogeneousStretched 0.0005 $FIELDS meshPhi rhoUf cellDisplacement")
# On a moving mesh the two codes part at about 1e-10 from the second step on
# (the same for a translation at 1 and at 10 m/s; it does not grow with
# the motion), so these cases are compared at 1e-8.
tolerance[moriyoshiHomogeneousStretched]=1e-8

c="$WORK/moriyoshiHomogeneousTranslating"
newCase "$WORK/moriyoshiHomogeneousUpwind" "$c"
endTime "$c" 0.0005
xidym "$c"
cat > "$c/constant/dynamicMeshDict" <<'B'
FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }
dynamicFvMesh dynamicMotionSolverFvMesh;
motionSolver solidBody;
solidBodyMotionFunction linearMotion;
velocity (10 5 0);
B
cases+=("moriyoshiHomogeneousTranslating 0.0005 $FIELDS meshPhi rhoUf")
tolerance[moriyoshiHomogeneousTranslating]=1e-8

# annularCombustorTurbine: the tutorial's mesh steps (Allrun.mesh) at
# refinement level 0, then its 0.orig with a non-uniform U.
ATUT="${TUT%/XiFoam/*}/XiDyMFoam/annularCombustorTurbine"
annularMesh() {  # case (the if/|| caller turns off set -e, hence the && chain)
    (
        cd "$1" &&
        sed -i 's/level (1 1);/level (0 0);/' system/snappyHexMeshDict &&
        blockMesh > log.blockMesh 2>&1 &&
        createPatch -dict system/createPatchDict.cyclic -overwrite > log.createPatch.cyclic 2>&1 &&
        snappyHexMesh -overwrite > log.snappyHexMesh 2>&1 &&
        rm -rf 0 &&
        createPatch -dict system/createPatchDict.ami -overwrite > log.createPatch.ami 2>&1 &&
        transformPoints -scale '(0.01 0.01 0.01)' > log.transformPoints 2>&1 &&
        mergeOrSplitBaffles -split -overwrite > log.mergeOrSplitBaffles 2>&1 &&
        cp -r 0.orig 0 &&
        rm -f 0/pPotential &&
        python3 "$HERE/perturb_u.py" .
    )
}
if [ -d "$ATUT" ]; then
    c="$WORK/annularCombustorTurbine"
    rm -rf "$c" && cp -r "$ATUT" "$c" && chmod -R u+w "$c"
    rm -rf "$c"/0 "$c"/[1-9]* "$c"/log.* "$c"/constant/polyMesh
    for e in "startFrom startTime" "writeFormat ascii" "writePrecision 17" "adjustTimeStep no" \
             "deltaT 2e-06" "endTime 4e-05" "writeControl timeStep" "writeInterval 20" \
             "runTimeModifiable false"; do
        fd -entry "${e% *}" -set "${e#* }" "$c/system/controlDict"
    done
    fd -entry solvers -set '{
        "(p|Phi|rho|pcorr)(|Final)" { solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; minIter 1; maxIter 3000; }
        "(U|b|ft|fu|Su|Xi|ha|hau|k|epsilon)(|Final)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-13; relTol 0; minIter 1; }
    }' "$c/system/fvSolution"
    for k in 'div(phi,K)' 'div(phi,k)' 'div(phi,epsilon)' 'div(phi,R)' 'div(phiXi,Xi)' 'div(phiXi,Su)' 'div(phiSt,b)'; do
        fd -entry "divSchemes/$k" -set "Gauss upwind" "$c/system/fvSchemes"
    done
    fd -entry 'divSchemes/div(phi,ft_b_ha_hau)' \
        -set "Gauss multivariateSelection { fu upwind; ft upwind; b upwind; ha upwind; hau upwind; }" \
        "$c/system/fvSchemes"
    fd -entry solidBodyCoeffs/rotatingMotionCoeffs/omega -set 200 "$c/constant/dynamicMeshDict"
    cases+=("annularCombustorTurbine 4e-05 U p T Tu b ft Xi Su St k nut alphat phi rho meshPhi rhoUf")
    # Xi transport ends a few orders above round-off (PBiCGStab on a
    # nearly singular Xi system); every other field agrees to about 1e-11.
    tolerance[annularCombustorTurbine]=1e-8
    mesher[annularCombustorTurbine]=annularMesh
    component[annularCombustorTurbine]=oxidant
else
    echo "== annularCombustorTurbine tutorial not found ($ATUT); skipped"
fi

# oscillatingCylinder (XiDyMFoam tutorial): a cylinder moved in y by a
# codedFixedValue point condition (a sin(2 pi f t), displacementComponentLaplacian).
# OpenFOAM cannot compile coded conditions, so its copy gets the same motion
# from uniformFixedValue with a sine Function1; the VelaCFD copies keep the
# tutorial's code. 20 steps of 1e-5, upwind, solved tight.
declare -A velaPrep=()
OTUT="${TUT%/XiFoam/*}/XiDyMFoam/oscillatingCylinder"
if [ -d "$OTUT" ]; then
    c="$WORK/oscillatingCylinder"
    newCase "$OTUT" "$c"
    for e in "endTime 0.0002" "writeInterval 0.0002" "writeControl adjustableRunTime"; do
        fd -entry "${e% *}" -set "${e#* }" "$c/system/controlDict"
    done
    fd -entry solvers -set '{
        "(p|rho|cellDisplacementy)(|Final)" { solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 3000; }
        "pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 3000; }
        "(U|b|ft|fu|Su|Xi|ha|hau|k|epsilon)(|Final)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-13; relTol 0; maxIter 3000; }
    }' "$c/system/fvSolution"
    # The tutorial's limited schemes switch on round-off in its uniform
    # initial fields (see above), so the convection is upwind.
    for k in 'div(phi,U)' 'div(phid,p)' 'div(phi,K)' 'div(phi,k)' 'div(phi,epsilon)' 'div(phi,R)' 'div(phiXi,Su)' 'div(phiSt,b)'; do
        fd -entry "divSchemes/$k" -set "Gauss upwind" "$c/system/fvSchemes"
    done
    fd -entry 'divSchemes/div(phi,ft_b_ha_hau)' \
        -set "Gauss multivariateSelection { fu upwind; ft upwind; b upwind; ha upwind; hau upwind; }" \
        "$c/system/fvSchemes"
    cp "$c/0/pointDisplacementy" "$c/pointDisplacementy.coded"
    fd -entry boundaryField/cylinder -set '{ type uniformFixedValue; uniformValue { type sine; amplitude 0.001; frequency 200; scale 1; level 0; } value uniform 0; }' \
        "$c/0/pointDisplacementy"
    codedCylinder() {  # vela case dirs: the tutorial's coded condition
        local k
        for k in "$@"; do cp "$k/pointDisplacementy.coded" "$k/0/pointDisplacementy"; done
    }
    velaPrep[oscillatingCylinder]=codedCylinder
    cases+=("oscillatingCylinder 0.0002 U p T Tu b ft Xi Su k epsilon phi rho meshPhi")
    tolerance[oscillatingCylinder]=1e-8
    component[oscillatingCylinder]=oxidant
else
    echo "== oscillatingCylinder tutorial not found ($OTUT); skipped"
fi

# --- run and compare -----------------------------------------------------------
fail=0
vela() {  # case-dir log-file
    "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
for entry in "${cases[@]}"; do
    read -r name t fields <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    if [ -n "${mesher[$name]:-}" ]; then
        "${mesher[$name]}" "$c" || { echo "$name: meshing failed"; exit 1; }
    else
        (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "$name: blockMesh failed"; exit 1; }
    fi
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    if [ -n "${velaPrep[$name]:-}" ]; then "${velaPrep[$name]}" "$v" "${v}_control"; fi
    app=$(foamDictionary -entry application -value "$c/system/controlDict")
    (cd "$c" && LD_PRELOAD="$PRELOAD" $app > log.$app 2>&1) || { echo "$name: $app failed"; tail "$c/log.$app"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela ($app)" "$v/log.vela" || { echo "$name: vela did not run $app"; fail=1; }
    echo "== $name (t = $t)"
    tol=${tolerance[$name]:-1e-6}
    # shellcheck disable=SC2086
    python3 "$COMPARE" "$v/$t" "$c/$t" "$tol" $fields || fail=1
    perturbW "${v}_control" 1.001 "${component[$name]:-reactants}"
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    # shellcheck disable=SC2086
    if python3 "$COMPARE" "${v}_control/$t" "$c/$t" "$tol" $fields > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see the change"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

if [ -n "${VELA_CASES:-}" ]; then
    if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
    echo "== selected cases passed"; exit 0
fi

# Determinism gate: the same run twice gives identical bytes (binary
# output); one ULP in the reactants' molecular weight gives different bytes.
d="$WORK/moriyoshiHomogeneousUpwind_determinism"
for k in 1 2 ulp; do
    rm -rf "$d$k" && cp -r "$WORK/moriyoshiHomogeneousUpwind_vela" "$d$k"
    rm -rf "$d$k"/[1-9]* "$d$k"/0.[0-9]* "$d$k"/log.*
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
    endTime "$d$k" 0.0005
done
perturbW "${d}ulp" ulp
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (moriyoshiHomogeneousUpwind, binary output)"
if [ "$dfail" -ne 0 ]; then
    fail=1
elif diff -r "${d}1/0.0005" "${d}2/0.0005" > /dev/null; then
    echo "  repeated run: identical bytes"
else
    echo "  repeated run: DIFFERENT bytes"; fail=1
fi
if diff -r -q "${d}1/0.0005" "${d}ulp/0.0005" > /dev/null; then
    echo "  1-ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
else
    echo "  1-ULP control: different bytes (as required)"
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all XiFoam validation gates passed"
