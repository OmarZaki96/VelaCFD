#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates of the newer OpenFOAM case formats: the same pitzDaily
# k-epsilon case (5 SIMPLE iterations, tight solver tolerances, upwind k and
# epsilon) is written once as OpenFOAM v1912 expects it, run by OpenFOAM, and
# once in a newer dialect, run by VelaCFD (the `vela` command, -strict).
# The results must agree to 1e-10:
#   - foundation: an OpenFOAM Foundation (v11+) case: no `application`,
#     `solver incompressibleFluid`, constant/physicalProperties
#     (viscosityModel constant), momentumTransport (model, viscosityModel
#     Newtonian), system/functions with a multi-line #includeFunc, and a
#     Foundation setFieldsDict (defaultValues, a box zone) for the initial k;
#     the steady controls in PIMPLE, nu given with a unit ("0.1 [cm^2/s]")
#     and a semiImplicitSource fvModel with an implicit sink. Its reference
#     is OpenFOAM 13's run of the same case (stored in
#     data/newerFormats/foundation; p by PCG): OpenFOAM 13's kEpsilon,
#     viscous stress, face centres and semiImplicitSource (- SuSp(-Sp), the
#     sink implicit) differ from v1912's. MAKE_REFERENCE=1 with FOAM13_RUN
#     set to a command that runs its arguments in an OpenFOAM 13 environment
#     (and v1912 sourced, for the mesh) rewrites it;
#   - meshInTime: the mesh in 0/polyMesh (as PDRMesh -overwrite leaves it),
#     where OpenFOAM's faces instance rule finds it;
#   - v2412Syntax: the inlet velocity a Function1 `table` read from a file
#     ("<constant>/inletU", v2412), the wall functions with `blending
#     stepwise`, a streamLine with `direction backward`, a `sets` function
#     object with its sets as a dictionary, a semiImplicitSource with
#     `sources { U { explicit; implicit; } }` and the U relaxation factor
#     as a Function1 table (OpenFOAM v1912: inline table, no blending,
#     trackForward false, a sets list, injectionRateSuSp, a number); the
#     streamline tracks and sampled lines are compared too.
#   The v2412Syntax case also carries entries v2412 tutorials give that
#   OpenFOAM reads nowhere (probes `name`, a probes `write` switch) and
#   probes with `fixedLocations false` and cellPoint (v1912 samples the
#   cell value then), plus a surfaceFieldValue sum with a weightField
#   (unused by sum), all under -strict.
#   - foundationVoF: the laminar damBreak (interFoam, 10 steps) written as
#     an OpenFOAM Foundation incompressibleVoF case: phaseProperties with
#     physicalProperties.<phase>, momentumTransport, div(phi,alpha) "Gauss
#     interfaceCompression vanLeer 1" without div(phirb,alpha), the alpha
#     controls nCorrectors/nSubCycles and MULES { nIter }, a
#     surfaceFieldValue with `patch` and no regionType; it must give the
#     same bits as VelaCFD on the tutorial layout and agree to 1e-7 with
#     OpenFOAM v1912's interFoam (the multiphase gates' round-off level).
# Must-fail controls: each comparison is repeated with nu x 1.001 in the
# VelaCFD copy, and must FAIL.
#
set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: newer_openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v simpleFoam >/dev/null || { echo "OpenFOAM is not sourced (simpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"
COMPARE_PP="$HERE/../functionObjects/compare_postprocessing.py"
REF13="$HERE/data/newerFormats/foundation"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/simpleFoam/pitzDaily" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/incompressible/simpleFoam/pitzDaily"
echo "== OpenFOAM: $(command -v simpleFoam), tutorial: $TUT, work dir: $WORK"

# Ubuntu's OpenFOAM v1912 aborts reading function objects (dictionary::
# digest() fails on its SHA1 stream): runs with function objects preload a
# library returning a fixed digest.
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi

fd() { foamDictionary "$@" >/dev/null; }
header() {  # class object
    printf 'FoamFile\n{\n    version 2.0;\n    format ascii;\n    class %s;\n    object %s;\n}\n' "$1" "$2"
}

# The v1912 reference case (OpenFOAM) and its mesh.
base="$WORK/base"
rm -rf "$base"
cp -r "$TUT" "$base"
chmod -R u+w "$base"
rm -rf "$base"/[1-9]* "$base"/log.* "$base/system/streamlines"
fd -entry functions -remove "$base/system/controlDict" || true
for k in endTime writeInterval; do fd -entry $k -set 5 "$base/system/controlDict"; done
fd -entry writePrecision -set 17 "$base/system/controlDict"
fd -entry writeFormat -set ascii "$base/system/controlDict"
for k in p '"(U|k|epsilon|omega|f|v2)"'; do
    fd -entry "solvers/$k/tolerance" -set 1e-14 "$base/system/fvSolution"
    fd -entry "solvers/$k/relTol" -set 0 "$base/system/fvSolution"
    fd -entry "solvers/$k/maxIter" -set 5000 "$base/system/fvSolution"
done
fd -entry "divSchemes/div(phi,k)" -set "bounded Gauss upwind" "$base/system/fvSchemes"
fd -entry "divSchemes/div(phi,epsilon)" -set "bounded Gauss upwind" "$base/system/fvSchemes"
(cd "$base" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; tail "$base/log.blockMesh"; exit 1; }

newCase() {  # name: the OpenFOAM copy $WORK/<name> and the VelaCFD copy $WORK/<name>_vela
    rm -rf "$WORK/$1" "$WORK/$1_vela"
    cp -r "$base" "$WORK/$1"
    rm -f "$WORK/$1"/log.*
}

# --- foundation ------------------------------------------------------------------
c="$WORK/foundation"
newCase foundation
cat > "$c/system/setFieldsDict" <<EOF
$(header dictionary setFieldsDict)
defaultFieldValues ( volScalarFieldValue k 0.375 );
regions ( boxToCell { box (0.01 -0.02 -1) (0.1 0.0101 1); fieldValues ( volScalarFieldValue k 0.6 ); } );
EOF
header dictionary fvOptions > "$c/constant/fvOptions"
echo 'push { type vectorSemiImplicitSource; selectionMode all; volumeMode specific; injectionRateSuSp { U ((0.3 0 0) -0.05); } }' >> "$c/constant/fvOptions"
cp -r "$c" "${c}_vela"
v="${c}_vela"
# OpenFOAM Foundation dictionaries (steady controls in PIMPLE, as the
# fluid modules write them).
sed -i 's/^SIMPLE/PIMPLE/' "$v/system/fvSolution"
rm "$v/constant/fvOptions"
header dictionary fvModels > "$v/constant/fvModels"
echo 'push { type semiImplicitSource; cellZone all; volumeMode specific; sources { U { explicit (0.3 0 0); implicit -0.05; } } }' >> "$v/constant/fvModels"
fd -entry application -remove "$v/system/controlDict"
fd -entry solver -add incompressibleFluid "$v/system/controlDict"
rm "$v/constant/transportProperties" "$v/constant/turbulenceProperties"
cat > "$v/constant/physicalProperties" <<EOF
$(header dictionary physicalProperties)
viscosityModel  constant;
nu              0.1 [cm^2/s];
EOF
cat > "$v/constant/momentumTransport" <<EOF
$(header dictionary momentumTransport)
simulationType RAS;
RAS
{
    model           kEpsilon;
    turbulence      on;
    printCoeffs     on;
    viscosityModel  Newtonian;
}
EOF
cat > "$v/system/functions" <<EOF
$(header dictionary functions)
#includeFunc streamlinesLine
(
    name=streamlines,
    start=(-0.0205 0.001 0.00001),
    end=(-0.0205 0.0251 0.00001),
    nPoints=10,
    fields=(p k U)
)
EOF
cat > "$v/system/setFieldsDict" <<EOF
$(header dictionary setFieldsDict)
defaultValues
{
    k   0.375;
}
zones
{
    nearStep
    {
        type    box;
        box     (0.01 -0.02 -1) (0.1 0.0101 1);
        values
        {
            k   0.6;
        }
    }
}
EOF
for d in "$c" "$v"; do
    fd -entry solvers/p -set "{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }" \
        "$d/system/fvSolution"
done
if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    : "${FOAM13_RUN:?MAKE_REFERENCE=1 needs FOAM13_RUN (runs its arguments with OpenFOAM 13 sourced)}"
    r="$WORK/foundation_of13"
    rm -rf "$r"; cp -r "$v" "$r"; chmod -R a+rwX "$r"
    $FOAM13_RUN bash -c "cd '$r' && setFields > log.setFields 2>&1 && foamRun > log.foamRun 2>&1" ||
        { echo "OpenFOAM 13 failed"; tail "$r"/log.*; exit 1; }
    rm -rf "${REF13:?}"; mkdir -p "$REF13"
    for f in U p phi k epsilon nut; do gzip -9 -n -c "$r/5/$f" > "$REF13/$f.gz"; done
    echo "reference written to $REF13"
    exit 0
fi
"$BUILD/vela" setFields -case "$v" > "$v/log.setFields" 2>&1 ||
    { echo "foundation: vela setFields failed"; tail "$v/log.setFields"; exit 1; }
cp -r "$v" "${v}_control"
sed -i 's/^nu .*/nu              0.1001 [cm^2\/s];/' "${v}_control/constant/physicalProperties"

# --- meshInTime ------------------------------------------------------------------
c="$WORK/meshInTime"
newCase meshInTime
mv "$c/constant/polyMesh" "$c/0/polyMesh"
cp -r "$c" "${c}_vela"
cp -r "$c" "${c}_vela_control"
sed -i -E 's/^nu( +)(\[[^]]*\] *)?1e-05;/nu\1\21.001e-05;/' "${c}_vela_control/constant/transportProperties"

# --- v2412Syntax -----------------------------------------------------------------
c="$WORK/v2412Syntax"
newCase v2412Syntax
fd -entry boundaryField/inlet -set '{ type uniformFixedValue; uniformValue table ((0 (10 0 0)) (2 (10.5 0 0)) (10 (10.5 0 0))); value uniform (10 0 0); }' "$c/0/U"
streamFo='type streamLine; libs ("libfieldFunctionObjects.so"); writeControl writeTime; setFormat raw;
        fields (p k U); lifeTime 300; nSubCycle 3; cloud tracksBack;
        seedSampleSet { type uniform; axis xyz; start (0.2 -0.02 0.0001); end (0.2 0.02 0.0001); nPoints 6; }'
setsFo='type sets; libs ("libsampling.so"); writeControl writeTime; setFormat raw; interpolationScheme cellPoint; fields (p U);'
line='{ type uniform; axis distance; start (0.01 -0.02 0.0001); end (0.2 0.02 0.0001); nPoints 12; }'
fd -entry functions -set "{ back { $streamFo trackForward false; } lines { $setsFo sets ( line1 $line ); } }" "$c/system/controlDict"
srcOpt='type vectorSemiImplicitSource; active yes; selectionMode all; volumeMode specific;'
header dictionary fvOptions > "$c/constant/fvOptions"
printf 'push { %s injectionRateSuSp { U ((0.5 0 0) -0.1); } }\n' "$srcOpt" >> "$c/constant/fvOptions"
probeFo='type probes; libs ("libsampling.so"); writeControl writeTime; fields (p U); interpolationScheme cellPoint;
        fixedLocations false; probeLocations ((0.1 0 0.0001) (0.2 0.01 0.0001));'
fluxFo='type surfaceFieldValue; libs ("libfieldFunctionObjects.so"); writeControl writeTime; writeFields false;
        regionType patch; name outlet; operation sum; fields (phi); weightField k;'
fd -entry functions/probes -set "{ $probeFo }" "$c/system/controlDict"
fd -entry functions/outletFlux -set "{ $fluxFo }" "$c/system/controlDict"
cp -r "$c" "${c}_vela"
v="${c}_vela"
printf '(\n    (0 (10 0 0))\n    (2 (10.5 0 0))\n    (10 (10.5 0 0))\n)\n' > "$v/constant/inletU"
fd -entry boundaryField/inlet -set '{ type uniformFixedValue; uniformValue { type table; file "<constant>/inletU"; } value uniform (10 0 0); }' "$v/0/U"
fd -entry functions -set "{ back { $streamFo direction backward; } lines { $setsFo sets { line1 $line } } }" "$v/system/controlDict"
fd -entry functions/probes -set "{ $probeFo name probes; write true; }" "$v/system/controlDict"
fd -entry functions/outletFlux -set "{ $fluxFo }" "$v/system/controlDict"
header dictionary fvOptions > "$v/constant/fvOptions"
printf 'push { %s sources { U { explicit (0.5 0 0); implicit -0.1; } } }\n' "$srcOpt" >> "$v/constant/fvOptions"
fd -entry relaxationFactors/equations/U -set '{ type table; values ((0 0.9) (100 0.9)); }' "$v/system/fvSolution"
for f in nut epsilon; do
    for p in upperWall lowerWall; do fd -entry "boundaryField/$p/blending" -add stepwise "$v/0/$f"; done
done
cp -r "$v" "${v}_control"
sed -i -E 's/^nu( +)(\[[^]]*\] *)?1e-05;/nu\1\21.001e-05;/' "${v}_control/constant/transportProperties"

# --- foundationVoF ---------------------------------------------------------------
command -v interFoam >/dev/null || { echo "interFoam not found"; exit 1; }
DB=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/interFoam/laminar/damBreak/damBreak" ]; then DB=$d/multiphase/interFoam/laminar/damBreak/damBreak; break; fi
done
[ -n "$DB" ] || { echo "damBreak tutorial not found"; exit 1; }
c="$WORK/foundationVoF"
rm -rf "$c" "${c}_vela" "${c}_vela_control"
cp -r "$DB" "$c"
chmod -R u+w "$c"
rm -rf "$c"/log.* "$c/0/alpha.water"
(cd "$c" && blockMesh > log.blockMesh 2>&1 && cp 0/alpha.water.orig 0/alpha.water && setFields > log.setFields 2>&1) ||
    { echo "foundationVoF: case generation failed"; exit 1; }
sed -i '/#sinclude/d' "$c/system/controlDict"
for kv in "endTime 0.01" "deltaT 0.001" "adjustTimeStep no" "writeControl runTime" "writeInterval 0.01" \
    "writePrecision 17" "writeFormat ascii"; do
    fd -entry "${kv%% *}" -set "${kv#* }" "$c/system/controlDict"
done
for k in '"alpha.water.*"' '"pcorr.*"' p_rgh p_rghFinal; do
    fd -entry "solvers/$k/tolerance" -set 1e-13 "$c/system/fvSolution"
    fd -entry "solvers/$k/relTol" -set 0 "$c/system/fvSolution"
    fd -entry "solvers/$k/maxIter" -set 5000 "$c/system/fvSolution"
done
fd -entry functions -set '{ outletFlux { type surfaceFieldValue; libs ("libfieldFunctionObjects.so");
    writeControl timeStep; writeFields false; regionType patch; name leftWall; operation areaAverage; fields (p_rgh); } }' \
    "$c/system/controlDict"
cp -r "$c" "${c}_v1912vela"
cp -r "$c" "${c}_vela"
v="${c}_vela"
fd -entry application -remove "$v/system/controlDict"
fd -entry solver -add incompressibleVoF "$v/system/controlDict"
fd -entry functions -set '{ outletFlux { type surfaceFieldValue; libs ("libfieldFunctionObjects.so");
    writeControl timeStep; writeFields false; patch leftWall; operation areaAverage; fields (p_rgh); } }' \
    "$v/system/controlDict"
rm "$v/constant/transportProperties"
mv "$v/constant/turbulenceProperties" "$v/constant/momentumTransport"
{ header dictionary phaseProperties; printf 'phases (water air);\nsigma 0.07;\n'; } > "$v/constant/phaseProperties"
{ header dictionary physicalProperties.water; printf 'viscosityModel constant;\nnu 1e-06;\nrho 1000;\n'; } \
    > "$v/constant/physicalProperties.water"
{ header dictionary physicalProperties.air; printf 'viscosityModel constant;\nnu 1.48e-05;\nrho 1;\n'; } \
    > "$v/constant/physicalProperties.air"
fd -entry "divSchemes/div(phi,alpha)" -set "Gauss interfaceCompression vanLeer 1" "$v/system/fvSchemes"
fd -entry "divSchemes/div(phirb,alpha)" -remove "$v/system/fvSchemes"
a="solvers/\"alpha.water.*\""
fd -entry "$a/nAlphaCorr" -remove "$v/system/fvSolution"
fd -entry "$a/nAlphaSubCycles" -remove "$v/system/fvSolution"
fd -entry "$a/cAlpha" -remove "$v/system/fvSolution"
fd -entry "$a/nLimiterIter" -remove "$v/system/fvSolution"
fd -entry "$a/nCorrectors" -add 2 "$v/system/fvSolution"
fd -entry "$a/nSubCycles" -add 1 "$v/system/fvSolution"
fd -entry "$a/MULES" -add "{ nIter 5; }" "$v/system/fvSolution"
cp -r "$v" "${v}_control"
sed -i 's/^nu 1e-06;/nu 1.001e-06;/' "${v}_control/constant/physicalProperties.water"

# --- runs and comparisons --------------------------------------------------------
fail=0
for name in foundation meshInTime v2412Syntax; do
    c="$WORK/$name"
    echo "== $name"
    if [ "$name" = foundation ]; then
        # OpenFOAM 13's results (stored).
        rm -rf "$c"; mkdir -p "$c/5"
        for f in U p phi k epsilon nut; do gunzip -c "$REF13/$f.gz" > "$c/5/$f"; done
    else
        (cd "$c" && LD_PRELOAD="$PRELOAD" simpleFoam > log.simpleFoam 2>&1) ||
            { echo "  $name: simpleFoam failed"; tail "$c/log.simpleFoam"; exit 1; }
    fi
    for v in "${c}_vela" "${c}_vela_control"; do
        "$BUILD/vela" -strict -case "$v" > "$v/log.vela" 2>&1 ||
            { echo "  $name: vela failed ($v)"; tail "$v/log.vela"; fail=1; continue 2; }
    done
    python3 "$COMPARE" "${c}_vela/5" "$c/5" 1e-10 U p phi k epsilon nut || fail=1
    if python3 "$COMPARE" "${c}_vela_control/5" "$c/5" 1e-10 U p phi k epsilon nut > "${c}_vela_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see nu x 1.001"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
    if [ -d "$c/postProcessing" ]; then
        python3 "$COMPARE_PP" "${c}_vela" "$c" 1e-9 || fail=1
    fi
done
c="$WORK/foundationVoF"
echo "== foundationVoF"
(cd "$c" && LD_PRELOAD="$PRELOAD" interFoam > log.interFoam 2>&1) ||
    { echo "  foundationVoF: interFoam failed"; tail "$c/log.interFoam"; exit 1; }
# v1912's discretisation (VELA_V1912_FORMS), as the comparison is with v1912.
for v in "${c}_vela" "${c}_vela_control" "${c}_v1912vela"; do
    VELA_V1912_FORMS=1 "$BUILD/vela" -strict -case "$v" > "$v/log.vela" 2>&1 || { echo "  foundationVoF: vela failed ($v)"; tail "$v/log.vela"; fail=1; }
done
# The translated settings are v1912's: the same bits as VelaCFD on the
# tutorial layout, and OpenFOAM's interFoam within the multiphase gates'
# round-off.
echo "  VelaCFD, Foundation layout vs v1912 layout:"
python3 "$COMPARE" "${c}_vela/0.01" "${c}_v1912vela/0.01" 1e-15 alpha.water U p_rgh p phi || fail=1
echo "  VelaCFD, Foundation layout vs OpenFOAM v1912:"
python3 "$COMPARE" "${c}_vela/0.01" "$c/0.01" 1e-7 alpha.water U p_rgh p phi || fail=1
if python3 "$COMPARE" "${c}_vela_control/0.01" "$c/0.01" 1e-7 alpha.water U p_rgh p phi > "${c}_vela_control/compare.txt"; then
    echo "  must-fail control: PASSED the comparison, so the gate cannot see nu x 1.001"; fail=1
else
    echo "  must-fail control: detected (as required)"
fi
# The v1912 layout's surfaceFieldValue (regionType/name) against v1912;
# the Foundation layout's (`patch`) writes OpenFOAM 13's header
# (Selection/Faces/Area) over the same rows, after OpenFOAM 13's row for
# the start time.
python3 "$COMPARE_PP" "${c}_v1912vela" "$c" 1e-8 || fail=1
sfv=postProcessing/outletFlux/0/surfaceFieldValue.dat
# OpenFOAM 13 also executes and writes the function objects at the start
# time (executeAtStart), so its file has a row for time 0 first.
if grep -q '^# Selection *: patch(leftWall)$' "${c}_vela/$sfv" &&
    grep -v '^#' "${c}_vela/$sfv" | head -1 | grep -q '^0 ' &&
    cmp -s <(grep -v '^#' "${c}_vela/$sfv" | tail -n +2) <(grep -v '^#' "${c}_v1912vela/$sfv"); then
    echo "  $sfv: OpenFOAM 13 header and start row, rows identical to the v1912 layout's"
else
    echo "  $sfv: Foundation layout differs (OpenFOAM 13 header and the v1912 layout's rows expected)"; fail=1
fi
grep -q "running as interFoam" "${c}_vela/log.vela" || { echo "  foundationVoF: not mapped to interFoam"; fail=1; }
grep -q "interfaceCompression (OpenFOAM Foundation) runs as" "${c}_vela/log.vela" ||
    { echo "  foundationVoF: no interfaceCompression notice"; fail=1; }

grep -q "running as simpleFoam" "$WORK/foundation_vela/log.vela" ||
    { echo "  foundation: the solver module was not mapped to simpleFoam"; fail=1; }

if [ "$fail" -ne 0 ]; then
    echo "newer OpenFOAM format gates FAILED"
    exit 1
fi
echo "newer OpenFOAM format gates passed"
