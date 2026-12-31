#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of VelaCFD's OpenFOAM run environment
# (share/openfoam-env, docs/openfoam-env.md): OpenFOAM tutorial scripts run
# unchanged with VelaCFD and no OpenFOAM on PATH.
#
#   cavity   v1912's incompressible/icoFoam/cavity Allrun (linear solvers
#            to 1e-13, 12 digits written; cloneCase,
#            mapFields between cases, getApplication, runApplication) with
#            only the environment's commands; the fields of every case at
#            its last time against the same Allrun run by OpenFOAM v1912's
#            applications (with this environment's RunFunctions: Debian's
#            OpenFOAM package has none), within 1e-8 of their largest
#            value (cavityClipped included: mapFields between different
#            patches); every log written
#            by VelaCFD. Then its Allclean (foamCleanTutorials, removeCase)
#            must give back the tutorial's files.
#   parallel a cavity copy with an Allrun of runApplication blockMesh,
#            decomposePar, runParallel icoFoam, reconstructPar, -s and -o
#            logs, foamLog (logs/Ux_0 has one line per step), and a second
#            runApplication of a step already run, which must be refused
#            (log kept). Skipped without mpirun.
#   merge    foamMergeCase from a source case and a variant (a .orig file
#            with a merged sub-dictionary, a replaced entry and a ~removal,
#            a plain file copied, a source .orig field restored), then
#            foamUnMergeCase gives back the variant's own files.
#   runTutorials foamRunTutorials on a directory with a case without an
#            Allrun (blockMesh, then the application).
#   remove0  remove0DirFields (v2606 tutorials) on 0/<region> and the
#            processor directories, other fields and regions kept.
#
# Must-fail control: the cavity comparison with cavityHighRe's
# viscosity changed after the run.
#
# Usage: source <OpenFOAM v1912>/etc/bashrc; tests/utilities/openfoam_env_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "openfoam_env_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
ROOT=$(cd "$HERE/../.." && pwd)
BUILD=$(cd "${1:?usage: openfoam_env_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
command -v icoFoam >/dev/null || { echo "OpenFOAM v1912 is not sourced (icoFoam not found)"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"
ENVDIR="$ROOT/share/openfoam-env"

TUT=""
for d in "${VELA_V1912_TUTORIALS:-}" "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -f "$d/incompressible/icoFoam/cavity/Allrun" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM v1912 tutorials not found (set VELA_V1912_TUTORIALS)"; exit 1; }
echo "== tutorials: $TUT, work dir: $WORK"

# velaEnv <dir> <command...>: runs a command in a clean environment with
# only VelaCFD's OpenFOAM environment (OpenFOAM's /usr/bin commands are
# shadowed by the environment's; the logs are checked to be VelaCFD's).
velaEnv() {
    local d=$1
    shift
    env -i HOME="$WORK/home" PATH=/usr/bin:/bin VELA_BIN="$BUILD/vela" VELA_SHIM_DIR="$WORK/shims" \
        VELA_SOLVER_SELECTION=exact OMP_NUM_THREADS=1 ${VELA_MPIRUN:+VELA_MPIRUN="$VELA_MPIRUN"} \
        bash -c 'source "$0/etc/bashrc" && cd "$1" && shift && "$@"' "$ENVDIR" "$d" "$@"
}
mkdir -p "$WORK/home"

fail=0
# ---------------------------------------------------------------------------
echo "== cavity: the tutorial's Allrun with OpenFOAM v1912"
rm -rf "$WORK/of" "$WORK/vela" "$WORK/pristine"
cp -r "$TUT/incompressible/icoFoam/cavity" "$WORK/pristine"
chmod -R u+w "$WORK/pristine"
# Linear solvers converged to round-off and 12 digits written, so that the
# two runs agree to 1e-8 (the Allrun's own edits are unaffected)
for c in "$WORK"/pristine/*/; do
    sed -i -e 's/^\( *tolerance *\)[^;]*;/\1 1e-13;/' -e 's/^\( *relTol *\)[^;]*;/\1 0;/' "$c/system/fvSolution"
    sed -i 's/^\(writePrecision *\)[^;]*;/\1 12;/' "$c/system/controlDict"
done
cp -r "$WORK/pristine" "$WORK/of"
cp -r "$WORK/pristine" "$WORK/vela"
# OpenFOAM's project directory with this environment's bin/tools
rm -rf "$WORK/ofproject"
mkdir -p "$WORK/ofproject"
ln -s "${WM_PROJECT_DIR:?}/etc" "$WORK/ofproject/etc"
ln -s "$ENVDIR/bin" "$WORK/ofproject/bin"
(cd "$WORK/of" && WM_PROJECT_DIR="$WORK/ofproject" ./Allrun > allrun.out 2>&1) ||
    { echo "OpenFOAM's Allrun failed"; tail -20 "$WORK/of/allrun.out"; exit 1; }
for log in $(cd "$WORK/of" && find . -name 'log.*' | sort); do
    grep -q "^Build  *:" "$WORK/of/$log" || { echo "  reference $log not written by OpenFOAM"; exit 1; }
done
echo "== cavity: the tutorial's Allrun with VelaCFD's environment"
velaEnv "$WORK/vela" ./Allrun > "$WORK/vela/allrun.out" 2>&1 || { echo "Allrun failed"; tail -20 "$WORK/vela/allrun.out"; exit 1; }
# OpenFOAM's banner has a "Build  :" line, VelaCFD's logs none
for log in $(cd "$WORK/vela" && find . -name 'log.*' | sort); do
    grep -q "^Build  *:" "$WORK/vela/$log" && { echo "  $log: written by OpenFOAM"; fail=1; }
done
cases="cavity cavityFine cavityGrade cavityHighRe cavityClipped"
lastTime() { ls "$1" | grep -E '^[0-9.e+-]+$' | sort -g | tail -n 1; }
checkCavity() {
    local ok=0 c t
    for c in $cases; do
        t=$(lastTime "$WORK/of/$c")
        [ "$(lastTime "$WORK/vela/$c")" = "$t" ] || { echo "  $c: last time $(lastTime "$WORK/vela/$c"), OpenFOAM $t"; ok=1; continue; }
        echo "  $c at $t"
        python3 "$COMPARE" "$WORK/vela/$c/$t" "$WORK/of/$c/$t" 1e-8 U p || ok=1
    done
    return $ok
}
checkCavity || fail=1

echo "== cavity: Allclean gives back the tutorial's files"
velaEnv "$WORK/vela" ./Allclean > "$WORK/vela/allclean.out" 2>&1 || { echo "Allclean failed"; fail=1; }
rm -f "$WORK/vela/allrun.out" "$WORK/vela/allclean.out"
if ! diff -r "$WORK/pristine" "$WORK/vela" > "$WORK/clean.diff"; then
    echo "  the cleaned tutorial differs:"; head -20 "$WORK/clean.diff"; fail=1
fi

echo "== must-fail control: cavityHighRe's viscosity changed"
velaEnv "$WORK/vela" ./Allrun > /dev/null 2>&1 || true
sed -i 's/0\.001/0.0011/' "$WORK/vela/cavityHighRe/constant/transportProperties"
rm -rf "$WORK/vela/cavityHighRe"/[1-9]* "$WORK/vela/cavityHighRe/log.icoFoam"
(cd "$WORK/vela/cavityHighRe" && velaEnv . icoFoam > log.icoFoam 2>&1)
if checkCavity > /dev/null; then echo "control PASSED (must FAIL)"; fail=1; else echo "control FAILS as required"; fi

# ---------------------------------------------------------------------------
if command -v mpirun > /dev/null; then
    echo "== parallel: runParallel, -s/-o logs, foamLog, a step already run"
    p="$WORK/parallel"
    rm -rf "$p"
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$p"
    chmod -R u+w "$p"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n (2 1 1); delta 0.001; }\n' \
        > "$p/system/decomposeParDict"
    cat > "$p/Allrun" <<'EOS'
#!/bin/sh
cd "${0%/*}" || exit
. ${WM_PROJECT_DIR:?}/bin/tools/RunFunctions
runApplication blockMesh
runApplication decomposePar
runParallel $(getApplication)
runApplication reconstructPar
runApplication -s first checkMesh
runApplication -s first -o checkMesh
runApplication -a checkMesh
if runApplication checkMesh; then echo "SECOND RUN NOT REFUSED"; exit 1; fi
foamLog log.icoFoam > /dev/null
EOS
    chmod +x "$p/Allrun"
    [ "$(id -u)" = 0 ] && export VELA_MPIRUN="mpirun --oversubscribe --allow-run-as-root"
    if velaEnv "$p" ./Allrun > "$p/allrun.out" 2>&1; then
        for f in log.blockMesh log.decomposePar log.icoFoam log.reconstructPar log.checkMesh.first log.checkMesh logs/Ux_0 logs/p_0 logs/CourantMax_0; do
            [ -s "$p/$f" ] || { echo "  missing $f"; fail=1; }
        done
        n=$(wc -l < "$p/logs/Ux_0")
        [ "$n" = 100 ] || { echo "  logs/Ux_0 has $n lines (100 steps)"; fail=1; }
        grep -q "Running icoFoam (2 processes)" "$p/allrun.out" || { echo "  runParallel message missing"; fail=1; }
        grep -q "checkMesh already run" "$p/allrun.out" || { echo "  repeated step not refused"; fail=1; }
        [ -d "$p/0.5" ] || { echo "  reconstructPar wrote no 0.5"; fail=1; }
    else
        echo "  Allrun failed"; tail -20 "$p/allrun.out"; fail=1
    fi
else
    echo "== parallel: skipped (no mpirun)"
fi

# ---------------------------------------------------------------------------
echo "== merge: foamMergeCase and foamUnMergeCase"
m="$WORK/merge"
rm -rf "$m"
mkdir -p "$m/source/system" "$m/source/0" "$m/variant/system" "$m/variant/constant"
hdr() { printf 'FoamFile\n{\n    format      ascii;\n    class       %s;\n    object      %s;\n}\n' "$1" "$2"; }
{ hdr dictionary fvSolution; printf 'solvers\n{\n    p\n    {\n        solver PCG;\n        tolerance 1e-06;\n    }\n}\nPISO\n{\n    nCorrectors 2;\n    pRefCell 0;\n}\n'; } > "$m/source/system/fvSolution"
{ hdr dictionary controlDict; printf 'application icoFoam;\nendTime 1;\n'; } > "$m/source/system/controlDict"
{ hdr volScalarField alpha; printf 'dimensions [0 0 0 0 0 0 0];\ninternalField uniform 0;\nboundaryField {}\n'; } > "$m/source/0/alpha.orig"
{ hdr dictionary fvSolution; printf 'solvers\n{\n    p\n    {\n        tolerance 1e-08;\n    }\n}\nPISO\n{\n    nCorrectors 3;\n    ~pRefCell;\n}\n'; } > "$m/variant/system/fvSolution.orig"
{ hdr dictionary g; printf 'value (0 -9.81 0);\n'; } > "$m/variant/constant/g"
cp -r "$m/variant" "$m/variant.pristine"
"$BUILD/vela" foamMergeCase -help > /dev/null
velaEnv "$m/variant" foamMergeCase ../source > "$m/merge.out" 2>&1 || { echo "  foamMergeCase failed"; cat "$m/merge.out"; fail=1; }
q() { (cd "$m/variant" && "$BUILD/vela" foamDictionary -entry "$1" -value "$2"); }
[ "$(q solvers/p/solver system/fvSolution)" = PCG ] || { echo "  sub-dictionary not merged"; fail=1; }
[ "$(q solvers/p/tolerance system/fvSolution)" = 1e-08 ] || { echo "  entry not replaced"; fail=1; }
[ "$(q PISO/nCorrectors system/fvSolution)" = 3 ] || { echo "  PISO/nCorrectors not replaced"; fail=1; }
(cd "$m/variant" && "$BUILD/vela" foamDictionary -entry PISO -keywords system/fvSolution) | grep -q pRefCell &&
    { echo "  ~pRefCell not removed"; fail=1; }
[ "$(q application system/controlDict)" = icoFoam ] || { echo "  source file not copied"; fail=1; }
[ -f "$m/variant/0/alpha" ] && [ ! -f "$m/variant/0/alpha.orig" ] || { echo "  source 0/alpha.orig not restored as 0/alpha"; fail=1; }
velaEnv "$m/variant" foamUnMergeCase ../source > /dev/null 2>&1 || { echo "  foamUnMergeCase failed"; fail=1; }
diff -r "$m/variant.pristine" "$m/variant" > /dev/null || { echo "  foamUnMergeCase did not give back the variant"; diff -r "$m/variant.pristine" "$m/variant" | head; fail=1; }

# ---------------------------------------------------------------------------
echo "== runTutorials: foamRunTutorials on a case without an Allrun"
r="$WORK/runTutorials"
rm -rf "$r"
mkdir -p "$r"
cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$r/one"
chmod -R u+w "$r"
rm -f "$r/one/Allrun"
velaEnv "$r" foamRunTutorials > "$r/out" 2>&1 || { echo "  foamRunTutorials failed"; tail "$r/out"; fail=1; }
[ -f "$r/one/log.blockMesh" ] && [ -f "$r/one/log.icoFoam" ] && [ -d "$r/one/0.5" ] || { echo "  case not run"; fail=1; }
velaEnv "$r" foamCleanTutorials > /dev/null 2>&1
[ ! -e "$r/one/log.icoFoam" ] && [ ! -d "$r/one/0.5" ] && [ ! -d "$r/one/constant/polyMesh" ] || { echo "  foamCleanTutorials left results"; fail=1; }

# ---------------------------------------------------------------------------
echo "== remove0: remove0DirFields"
z="$WORK/remove0"
rm -rf "$z"
for d in 0/solid processor0/0/solid processor1/0/solid 0/fluid; do mkdir -p "$z/$d" && touch "$z/$d/T" "$z/$d/U" "$z/$d/p"; done
printf '. "$WM_PROJECT_DIR/bin/tools/RunFunctions"\nremove0DirFields -region solid -- "U p"\n' > "$z/run.sh"
velaEnv "$z" bash ./run.sh > "$z/out" 2>&1 || { echo "  remove0DirFields failed"; cat "$z/out"; fail=1; }
left=$(cd "$z" && find . -type f -path '*/0/*' | sort | tr '\n' ' ')
[ "$left" = "./0/fluid/T ./0/fluid/U ./0/fluid/p ./0/solid/T ./processor0/0/solid/T ./processor1/0/solid/T " ] ||
    { echo "  remove0DirFields left: $left"; fail=1; }

[ $fail = 0 ] && echo "openfoam_env_validation: PASS" || { echo "openfoam_env_validation: FAIL"; exit 1; }
