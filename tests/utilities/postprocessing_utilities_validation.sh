#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Post-processing and miscellaneous utilities against OpenFOAM v1912:
# `vela <utility>` and the OpenFOAM utility run on copies of the same case,
# and their standard output and the files they write must be identical
# (tests/utilities/compare_foam_outputs.py; FoamFile banners and the arch
# header entry are not compared).
#
#   profilingSummary  icoFoam cavity run with profiling on 2 and 3
#                     processors; all times, -latestTime, -time ranges,
#                     -withZero (no files at 0), a missing processor file,
#                     triggers and numbers missing on one processor,
#                     writePrecision 10; no processor directories.
#   foamHelp          lists VelaCFD's own types in v1912's layout: the log
#                     around the lists must match; -constraint lists a
#                     subset of v1912's constraint types in its order;
#                     -field U/p list sorted names under v1912's heading
#                     (names v1912's foamHelp does not list, from solver
#                     libraries it does not load, are printed as info);
#                     no tool given and an unreadable field fail as v1912.
#   smapToFoam        pitzDaily with a generated SMAP file of two blocks
#                     (U from SU SV SW, p, k, epsilon, an unmapped column),
#                     U, p, k, epsilon and nut compared to 1e-12
#                     (compare_set_fields.py: internal and patch values);
#                     a case without U (SU columns skipped); a non-zero
#                     dummy row and a file without CELL fail as v1912.
#   engineCompRatio   kivaTest (crankConRod, layered) from -180 and from
#                     -100 (two moves via 180 and 360 CAD), writePrecision
#                     12 with pistonLayers, engineMesh static; the
#                     coldEngineFoam freePiston case (pistonPositionTime
#                     table); a missing liner patch fails as v1912. v1912's
#                     mesh motion needs dictionary::digest(), which fails on
#                     Ubuntu 24.04: a small LD_PRELOAD library returns a
#                     fixed digest (as tests/functionObjects does).
#   noise             pointNoise on generated probe files: Hanning windows
#                     (N 4096, rhoRef), two files with outputPrefix, fl/fu
#                     bounds, some writeOptions off and writePrecision 12;
#                     a uniform window with nWindow, N 3001 (not a power of
#                     2) and startTime; pressures outside maxPressure; a
#                     variable time step fails as v1912. The graphs must
#                     agree to 1e-5 relative (1e-9 at writePrecision 12):
#                     v1912 sums with FFTW, VelaCFD with its own transform.
#   foamToTetDualMesh pitzDaily after 6 simpleFoam iterations with a copy of
#                     its mesh as the tetDualMesh and a generated
#                     pointDualAddressing (cells, inlet/outlet/wall faces,
#                     unmapped points); times 0 (9 fields: hash order),
#                     -latestTime, -time 2.9 at writePrecision 12, a
#                     tetDualMesh in the time directory with a
#                     volTensorField; an internal face and a size mismatch
#                     fail as v1912. Wall-function types: v1912 fails (it
#                     loads no turbulence library), VelaCFD refuses.
#
# Must-fail controls: each section has one (named "*_control") that
# changes the input for VelaCFD only and must FAIL. Determinism: two
# VelaCFD runs write identical bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/utilities/postprocessing_utilities_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching sections.

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: postprocessing_utilities_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v profilingSummary >/dev/null || { echo "OpenFOAM is not sourced (profilingSummary not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -f "$d/incompressible/icoFoam/cavity/cavity/system/controlDict" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
CMP="python3 $HERE/compare_foam_outputs.py"
MPIRUN=(mpirun -np)
if [ "$(id -u)" = 0 ]; then MPIRUN=(mpirun --allow-run-as-root --oversubscribe -np); else MPIRUN=(mpirun --oversubscribe -np); fi
echo "== OpenFOAM: $(command -v profilingSummary), tutorials: $TUT, work dir: $WORK"

fail=0
selected() {
    { [ -z "${VELA_CASES:-}" ] || [[ "$1" =~ $VELA_CASES ]]; } &&
        { [ -z "${VELA_SKIP_CASES:-}" ] || ! [[ "$1" =~ $VELA_SKIP_CASES ]]; }
}
result() {  # name expect(pass|fail) status message
    local name=$1 expect=$2 st=$3 msg=$4
    if [ "$st" = 0 ]; then
        if [ "$expect" = pass ]; then echo "ok   $name ($msg)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
    else
        if [ "$expect" = fail ]; then echo "ok   $name (must-fail control failed as it should)"
        else echo "FAIL $name: $msg"; fail=1; fi
    fi
}

# ---------------------------------------------------------------- profilingSummary
# ps_case name n  : a cavity run on n processors with profiling on.
ps_case() {
    local dir=$WORK/ps_src$2
    [ -d "$dir" ] && return 0
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$dir"
    (
        cd "$dir"
        foamDictionary -entry profiling -set '{ active true; cpuInfo true; memInfo true; sysInfo true; }' \
            system/controlDict >/dev/null
        cat >system/decomposeParDict <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains $2;
method simple;
coeffs { n ($2 1 1); }
EOF
        blockMesh >log.blockMesh 2>&1
        decomposePar >log.decomposePar 2>&1
        "${MPIRUN[@]}" "$2" icoFoam -parallel >log.icoFoam 2>&1
    )
}
# ps_pair name expect src args... ; PS_EDIT runs in the VelaCFD copy only.
ps_pair() {
    local name=$1 expect=$2 src=$3
    shift 3
    selected "$name" || return 0
    rm -rf "$WORK/$name.of" "$WORK/$name.vela"
    cp -r "$src" "$WORK/$name.of"
    [ -n "${PS_PREP:-}" ] && (cd "$WORK/$name.of" && eval "$PS_PREP")
    cp -r "$WORK/$name.of" "$WORK/$name.vela"
    [ -n "${PS_EDIT:-}" ] && (cd "$WORK/$name.vela" && eval "$PS_EDIT")
    local st=0 msg
    (cd "$WORK/$name.of" && profilingSummary "$@" >log.ps 2>&1) || true
    (cd "$WORK/$name.vela" && "$BUILD/vela" profilingSummary "$@" >log.ps 2>&1) || true
    msg=$($CMP log "$WORK/$name.vela/log.ps" "$WORK/$name.of/log.ps") || st=1
    if [ $st = 0 ] && [ -d "$WORK/$name.of/postProcessing" ]; then
        # location is the absolute output directory: compare it relative to the case
        sed -i "s#$WORK/$name.vela/#$WORK/$name.of/#" $(find "$WORK/$name.vela/postProcessing" -type f)
        msg="$msg, $($CMP tree "$WORK/$name.vela/postProcessing" "$WORK/$name.of/postProcessing")" || st=1
    elif [ $st = 0 ] && [ -d "$WORK/$name.vela/postProcessing" ]; then
        msg="vela wrote postProcessing/, OpenFOAM did not"; st=1
    fi
    result "$name" "$expect" $st "$msg"
}

if selected profilingSummary; then
    ps_case ps 2
    ps_case ps 3
    P2=$WORK/ps_src2 P3=$WORK/ps_src3
    PS_PREP='' ps_pair profilingSummary_all pass "$P2"
    PS_PREP='' ps_pair profilingSummary_3procs pass "$P3"
    PS_PREP='' ps_pair profilingSummary_latest pass "$P3" -latestTime
    PS_PREP='' ps_pair profilingSummary_ranges pass "$P2" -time '0.2:0.3,0.44'
    PS_PREP='' ps_pair profilingSummary_withZero pass "$P2" -withZero -time 0:0.1
    PS_PREP='rm processor1/0.3/uniform/profiling' ps_pair profilingSummary_missingFile pass "$P3"
    PS_PREP='rm processor0/0.3/uniform/profiling processor1/0.3/uniform/profiling' \
        ps_pair profilingSummary_missingTwo pass "$P3" -time 0.3
    # trigger5 missing on processor 1, maxMem missing on processor 2, calls
    # differing, and a description without the processor suffix.
    PS_PREP="foamDictionary -entry profiling/trigger5 -remove processor1/0.5/uniform/profiling >/dev/null;
             foamDictionary -entry profiling/trigger3/maxMem -remove processor2/0.5/uniform/profiling >/dev/null;
             foamDictionary -entry profiling/trigger4/calls -set 7 processor2/0.5/uniform/profiling >/dev/null;
             foamDictionary -entry memInfo/free -set 12345 processor1/0.5/uniform/profiling >/dev/null" \
        ps_pair profilingSummary_edited pass "$P3" -latestTime
    PS_PREP='foamDictionary -entry writePrecision -set 10 system/controlDict >/dev/null' \
        ps_pair profilingSummary_precision pass "$P2" -latestTime
    PS_PREP='rm -rf processor*' ps_pair profilingSummary_noProcessors pass "$P2"
    PS_PREP='' PS_EDIT='foamDictionary -entry profiling/trigger4/calls -set 7 processor1/0.5/uniform/profiling >/dev/null' \
        ps_pair profilingSummary_control fail "$P2" -latestTime
    PS_EDIT=''
    # Determinism: a second VelaCFD run writes the same bytes.
    if [ -d "$WORK/profilingSummary_all.vela/postProcessing" ]; then
        rm -rf "$WORK/ps_det1" && cp -r "$WORK/profilingSummary_all.vela/postProcessing" "$WORK/ps_det1"
        (cd "$WORK/profilingSummary_all.vela" && rm -rf postProcessing && "$BUILD/vela" profilingSummary >/dev/null 2>&1)
        sed -i "s#$WORK/profilingSummary_all.vela/#$WORK/profilingSummary_all.of/#" \
            $(find "$WORK/profilingSummary_all.vela/postProcessing" -type f)
        if diff -r "$WORK/ps_det1" "$WORK/profilingSummary_all.vela/postProcessing" >/dev/null; then
            echo "ok   profilingSummary_determinism (identical bytes)"
        else echo "FAIL profilingSummary_determinism"; fail=1; fi
    fi
fi

# ---------------------------------------------------------------- foamHelp
if selected foamHelp; then
    fh=$WORK/fh
    rm -rf "$fh" && cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$fh"
    (cd "$fh" && blockMesh >log.blockMesh 2>&1)
    # Lines outside the indented lists must match; list entries are checked below.
    fh_frame() { grep -v '^    ' "$1" | grep -v '^\(Valid types\|No Doxygen\|[0-9]*$\|(\|)\|"\)' || true; }
    fh_pair() {  # name args...
        local name=$1
        shift
        (cd "$fh" && foamHelp "$@" >"$name.of" 2>&1) || true
        (cd "$fh" && "$BUILD/vela" foamHelp "$@" >"$name.vela" 2>&1) || true
    }
    fh_pair fh_none
    st=0; msg=$($CMP log <(grep -v '^  *what\|^terminate' "$fh/fh_none.vela") <(grep -v '^  *what\|^terminate' "$fh/fh_none.of")) || st=1
    result foamHelp_noTool pass $st "$msg"
    fh_pair fh_constraint boundary -constraint
    st=0
    msg=$($CMP log <(fh_frame "$fh/fh_constraint.vela") <(fh_frame "$fh/fh_constraint.of")) || st=1
    if [ $st = 0 ]; then
        ofl=$(grep '^    ' "$fh/fh_constraint.of" | tr -d ' ' | tr '\n' ' ')
        vl=$(grep '^    ' "$fh/fh_constraint.vela" | tr -d ' ' | tr '\n' ' ')
        # VelaCFD's list must be v1912's with some names left out, in order.
        python3 -c "import sys; o=sys.argv[1].split(); v=sys.argv[2].split(); it=iter(o); sys.exit(0 if v and all(x in it for x in v) else 1)" "$ofl" "$vl" \
            && msg="$msg, $(echo $vl | wc -w) of $(echo $ofl | wc -w) constraint types in v1912 order" || { st=1; msg="constraint types not a v1912 subsequence: $vl"; }
    fi
    result foamHelp_constraint pass $st "$msg"
    for f in U p; do
        fh_pair "fh_field_$f" boundary -field "$f"
        st=0
        msg=$($CMP log <(fh_frame "$fh/fh_field_$f.vela") <(fh_frame "$fh/fh_field_$f.of")) || st=1
        if [ $st = 0 ]; then
            grep '^    ' "$fh/fh_field_$f.vela" | sed 's/^ *//' >"$fh/v.$f"
            LC_ALL=C sort -c "$fh/v.$f" 2>/dev/null && [ -z "$(uniq -d "$fh/v.$f")" ] || { st=1; msg="list not sorted and unique"; }
            extra=$(grep '^    ' "$fh/fh_field_$f.of" | sed 's/^ *//' | LC_ALL=C sort | LC_ALL=C comm -23 <(LC_ALL=C sort "$fh/v.$f") - | tr '\n' ' ')
            [ $st = 0 ] && msg="$msg, $(wc -l <"$fh/v.$f") types; not in v1912's foamHelp list: ${extra:-none}"
        fi
        result "foamHelp_field_$f" pass $st "$msg"
    done
    fh_pair fh_missing boundary -field nothere
    if grep -q '^Unable to read field nothere$' "$fh/fh_missing.of" && grep -q '^Unable to read field nothere$' "$fh/fh_missing.vela"; then
        echo "ok   foamHelp_missingField (both fail: Unable to read field nothere)"
    else echo "FAIL foamHelp_missingField"; fail=1; fi
    # Must-fail control: VelaCFD asked for p, OpenFOAM for U (heading differs).
    (cd "$fh" && "$BUILD/vela" foamHelp boundary -field p >fh_control.vela 2>&1) || true
    st=0; msg=$($CMP log <(fh_frame "$fh/fh_control.vela") <(fh_frame "$fh/fh_field_U.of")) || st=1
    result foamHelp_control fail $st "$msg"
fi

# ---------------------------------------------------------------- smapToFoam
# make_smap file n seed blocks... ; each block "COL COL ..." gets n rows.
make_smap() {
    python3 - "$@" <<'PYEOF'
import random, sys
path, n, seed, *blocks = sys.argv[1:]
n = int(n)
random.seed(int(seed))
with open(path, "w") as f:
    for b in blocks:
        dummy = "0"
        if b.startswith("!"):  # a block whose dummy row is not cell 0
            b, dummy = b[1:], "7"
        cols = b.split()
        f.write("CELL " + " ".join(cols) + "\n")
        for c in range(n):
            f.write(f"{c + 1} " + " ".join(f"{random.uniform(-1, 1):.12g}" for _ in cols) + "\n")
        f.write(dummy + " " + " ".join("0" for _ in cols) + "\n")
PYEOF
}
sm_pair() {  # name expect base smap fields [VELA smap]
    local name=$1 expect=$2 base=$3 smap=$4 fields=$5 vsmap=${6:-$4}
    selected "$name" || return 0
    rm -rf "$WORK/$name.of" "$WORK/$name.vela"
    cp -r "$base" "$WORK/$name.of" && cp -r "$base" "$WORK/$name.vela"
    (cd "$WORK/$name.of" && smapToFoam "$smap" >log.smap 2>&1) || true
    (cd "$WORK/$name.vela" && "$BUILD/vela" smapToFoam "$vsmap" >log.smap 2>&1) || true
    local st=0 msg
    msg=$($CMP log "$WORK/$name.vela/log.smap" "$WORK/$name.of/log.smap") || st=1
    if [ $st = 0 ]; then
        # shellcheck disable=SC2086
        msg="$msg, $(python3 "$HERE/compare_set_fields.py" "$WORK/$name.vela/0" "$WORK/$name.of/0" $fields | tr -s ' \n' ' ')" || st=1
    fi
    result "$name" "$expect" $st "$msg"
}
if selected smapToFoam; then
    sm=$WORK/sm_base
    if [ ! -d "$sm" ]; then
        cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$sm"
        (cd "$sm" && blockMesh >log.blockMesh 2>&1)
    fi
    sm_noU=$WORK/sm_noU
    rm -rf "$sm_noU" && cp -r "$sm" "$sm_noU" && rm "$sm_noU/0/U"
    make_smap "$WORK/two.smap" 12225 1 "SU SV SW P TE XX" "ED P"
    make_smap "$WORK/two_b.smap" 12225 1 "SU SV SW P TE XX" "ED P"
    sed -i '6s/^5 [^ ]*/5 0.123456789/' "$WORK/two_b.smap"
    make_smap "$WORK/bad_dummy.smap" 12225 2 "!P"
    printf 'P 1 2\n' >"$WORK/no_cell.smap"
    sm_pair smapToFoam_pitzDaily pass "$sm" "$WORK/two.smap" "U p k epsilon nut"
    sm_pair smapToFoam_noU pass "$sm_noU" "$WORK/two.smap" "p k epsilon nut"
    sm_pair smapToFoam_badDummy pass "$sm" "$WORK/bad_dummy.smap" "p"
    sm_pair smapToFoam_noCell pass "$sm" "$WORK/no_cell.smap" "U p"
    sm_pair smapToFoam_control fail "$sm" "$WORK/two.smap" "U p" "$WORK/two_b.smap"
fi

# ---------------------------------------------------------------- engineCompRatio
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        >"$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi
ecr_pair() {  # name expect base ; ECR_PREP edits both copies, ECR_EDIT the VelaCFD one
    local name=$1 expect=$2 base=$3
    selected "$name" || return 0
    rm -rf "$WORK/$name.of" "$WORK/$name.vela"
    cp -r "$base" "$WORK/$name.of"
    [ -n "${ECR_PREP:-}" ] && (cd "$WORK/$name.of" && eval "$ECR_PREP")
    cp -r "$WORK/$name.of" "$WORK/$name.vela"
    [ -n "${ECR_EDIT:-}" ] && (cd "$WORK/$name.vela" && eval "$ECR_EDIT")
    (cd "$WORK/$name.of" && LD_PRELOAD="$PRELOAD" engineCompRatio >log.ecr 2>&1) || true
    (cd "$WORK/$name.vela" && "$BUILD/vela" engineCompRatio >log.ecr 2>&1) || true
    local st=0 msg
    msg=$($CMP log "$WORK/$name.vela/log.ecr" "$WORK/$name.of/log.ecr") || st=1
    [ $st = 0 ] && msg="$msg: $(grep '^Vmax/Vmin' "$WORK/$name.of/log.ecr" || echo 'no ratio')"
    result "$name" "$expect" $st "$msg"
}
if selected engineCompRatio; then
    kiva=$WORK/ecr_kiva
    if [ ! -d "$kiva" ]; then
        cp -r "$TUT/combustion/XiEngineFoam/kivaTest" "$kiva"
        (cd "$kiva" && kivaToFoam -file otape17 >log.kivaToFoam 2>&1 &&
            foamDictionary -entry functions -remove system/controlDict >/dev/null)
    fi
    fp=$WORK/ecr_freePiston
    if [ ! -d "$fp" ]; then
        cp -r "$TUT/combustion/coldEngineFoam/freePiston" "$fp"
        (cd "$fp" && blockMesh >log.blockMesh 2>&1)
    fi
    ECR_PREP='' ECR_EDIT='' ecr_pair engineCompRatio_kiva pass "$kiva"
    ECR_PREP='cp -r -- -180 -100 && foamDictionary -entry startTime -set -100 system/controlDict >/dev/null' \
        ecr_pair engineCompRatio_kiva100 pass "$kiva"
    ECR_PREP='foamDictionary -entry writePrecision -set 12 system/controlDict >/dev/null;
              foamDictionary -entry pistonLayers -add "pistonLayers [0 1 0 0 0 0 0] 0.004" constant/engineGeometry >/dev/null' \
        ecr_pair engineCompRatio_layers pass "$kiva"
    ECR_PREP='foamDictionary -entry engineMesh -set static constant/engineGeometry >/dev/null' \
        ecr_pair engineCompRatio_static pass "$kiva"
    ECR_PREP='' ecr_pair engineCompRatio_freePiston pass "$fp"
    ECR_PREP='sed -i "s/^\( *\)liner$/\1sleeve/" constant/polyMesh/boundary' ecr_pair engineCompRatio_noLiner pass "$kiva"
    ECR_PREP='' ECR_EDIT='foamDictionary -entry stroke -set "stroke [0 1 0 0 0 0 0] 0.0843" constant/engineGeometry >/dev/null' \
        ecr_pair engineCompRatio_control fail "$kiva"
    ECR_EDIT=''
fi

# ---------------------------------------------------------------- noise
if selected noise; then
    nz=$WORK/nz_base
    if [ ! -d "$nz" ]; then
        cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$nz"
        mkdir -p "$nz/postProcessing/probes/0" "$nz/postProcessing/probes/0.1"
        python3 - "$nz" <<'PYEOF'
import math, random, sys
random.seed(3)
root = sys.argv[1]
def probes(path, n, dt, t0=0.0, jitter=False):
    with open(path, "w") as f:
        f.write("# Probe 0 (0 0 0)\n# Probe 1 (1 0 0)\n#\n#\n#\n#       Time\n")
        for i in range(n):
            t = t0 + i * dt
            if jitter and i == n // 2:
                t += 0.3 * dt
            p = 101325 + 3 * math.sin(2 * math.pi * 440 * t) + 0.5 * math.sin(2 * math.pi * 1250 * t + 0.3) \
                + random.gauss(0, 0.2)
            f.write(f"{t:.8g} {p:.10g} {0.5 * p:.10g}\n")
probes(f"{root}/postProcessing/probes/0/p", 20000, 1e-4)
probes(f"{root}/postProcessing/probes/0.1/Curle.dat", 9000, 2e-5, 0.1)
probes(f"{root}/postProcessing/probes/0/jitter", 6000, 1e-4, jitter=True)
PYEOF
    fi
    nz_dict() {  # coeff lines...
        {
            echo 'FoamFile { version 2.0; format ascii; class dictionary; object noiseDict; }'
            echo 'noiseModel pointNoise;'
            echo 'pointNoiseCoeffs {'
            echo 'nHeaderLine 6; refColumn 0; componentColumns (1); mergeSeparators yes; separator " ";'
            printf '%s\n' "$@"
            echo '}'
        }
    }
    nz_pair() {  # name expect rtol ; NZ_DICT (both) and NZ_VDICT (VelaCFD only), NZ_PREP
        local name=$1 expect=$2 rtol=$3
        selected "$name" || return 0
        rm -rf "$WORK/$name.of" "$WORK/$name.vela"
        cp -r "$nz" "$WORK/$name.of"
        printf '%s\n' "$NZ_DICT" >"$WORK/$name.of/system/noiseDict"
        [ -n "${NZ_PREP:-}" ] && (cd "$WORK/$name.of" && eval "$NZ_PREP")
        cp -r "$WORK/$name.of" "$WORK/$name.vela"
        [ -n "${NZ_VDICT:-}" ] && printf '%s\n' "$NZ_VDICT" >"$WORK/$name.vela/system/noiseDict"
        (cd "$WORK/$name.of" && noise >log.noise 2>&1) || true
        (cd "$WORK/$name.vela" && "$BUILD/vela" noise >log.noise 2>&1) || true
        sed -i "s#$WORK/$name.vela/#$WORK/$name.of/#" "$WORK/$name.vela/log.noise"
        local st=0 msg
        msg=$($CMP log "$WORK/$name.vela/log.noise" "$WORK/$name.of/log.noise") || st=1
        if [ $st = 0 ] && [ -d "$WORK/$name.of/postProcessing/noise" ]; then
            msg="$msg, $($CMP numbers "$WORK/$name.vela/postProcessing/noise" "$WORK/$name.of/postProcessing/noise" "$rtol")" || st=1
        elif [ $st = 0 ] && [ -d "$WORK/$name.vela/postProcessing/noise" ]; then
            msg="vela wrote postProcessing/noise, OpenFOAM did not"; st=1
        fi
        result "$name" "$expect" $st "$msg"
    }
    hanning='windowModel Hanning; HanningCoeffs { overlapPercent 50; symmetric yes; extended yes; }'
    NZ_PREP='' NZ_VDICT='' NZ_DICT=$(nz_dict "$hanning" 'file "postProcessing/probes/0/p";' 'N 4096;' 'rhoRef 1.205;') \
        nz_pair noise_hanning pass 1e-5
    NZ_PREP='foamDictionary -entry writePrecision -set 12 system/controlDict >/dev/null' \
    NZ_DICT=$(nz_dict 'windowModel Hanning; HanningCoeffs { overlapPercent 25; symmetric no; extended no; alpha 0.54; }' \
        'files ( "postProcessing/probes/0/p" "$FOAM_CASE/postProcessing/probes/0.1/Curle.dat" );' 'N 2048;' \
        'outputPrefix run1;' 'fl 100;' 'fu 3000;' 'writeOptions { writePSD no; writePrmsf off; }') \
        nz_pair noise_twoFiles pass 1e-9
    NZ_PREP='' NZ_DICT=$(nz_dict 'windowModel uniform; uniformCoeffs { overlapPercent 10; value 1; nWindow 4; }' \
        'file "postProcessing/probes/0/p";' 'N 3001;' 'startTime 0.5;') \
        nz_pair noise_uniform pass 1e-5
    NZ_DICT=$(nz_dict "$hanning" 'file "postProcessing/probes/0/p";' 'N 4096;' 'maxPressure 101327;') \
        nz_pair noise_bounds pass 1e-5
    NZ_DICT=$(nz_dict "$hanning" 'file "postProcessing/probes/0/jitter";' 'N 1024;') nz_pair noise_variableStep pass 1e-5
    NZ_DICT=$(nz_dict "$hanning" 'file "postProcessing/probes/0/p";' 'N 4096;' 'fl 1;' 'fu 18;') nz_pair noise_noOctaves pass 1e-5
    NZ_DICT=$(nz_dict "$hanning" 'file "postProcessing/probes/0/p";' 'N 4096;' 'rhoRef 1.205;') \
    NZ_VDICT=$(nz_dict "$hanning" 'file "postProcessing/probes/0/p";' 'N 4096;' 'rhoRef 1.2051;') \
        nz_pair noise_control fail 1e-5
    NZ_VDICT=''
fi

# ---------------------------------------------------------------- foamToTetDualMesh
# td_case: pitzDaily after 6 simpleFoam iterations (fields at 0, 3 and 6),
# with a copy of its mesh as constant/tetDualMesh and a generated
# pointDualAddressing: every third point a cell, every third a face of the
# inlet, outlet or wall patches, the rest unmapped.
td_case() {
    local dir=$WORK/td_src
    [ -d "$dir" ] && return 0
    cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$dir"
    (
        cd "$dir"
        foamDictionary -entry endTime -set 6 system/controlDict >/dev/null
        foamDictionary -entry writeInterval -set 3 system/controlDict >/dev/null
        # its streamlines function object needs dictionary::digest (broken on Ubuntu 24.04)
        foamDictionary -entry functions -remove system/controlDict >/dev/null
        blockMesh >log.blockMesh 2>&1
        simpleFoam >log.simpleFoam 2>&1
        mkdir -p constant/tetDualMesh system/tetDualMesh
        cp -r constant/polyMesh constant/tetDualMesh/
        cp system/fvSchemes system/fvSolution system/tetDualMesh/
        # v1912's foamToTetDualMesh loads no turbulence library: wall
        # functions become calculated (their values kept); wf0 keeps 0 as it was.
        cp -r 0 wf0
        find [0-9]* -maxdepth 1 -type f -exec sed -i -E 's/type( +)[A-Za-z0-9]+WallFunction;/type\1calculated;/' {} +
        python3 - <<'PY'
import re
own = open("constant/polyMesh/owner").read()
nCells = int(re.search(r"nCells:\s*(\d+)", own).group(1))
nInternal = int(re.search(r"nInternalFaces:\s*(\d+)", own).group(1))
bnd = open("constant/polyMesh/boundary").read()
faces = []
for name, body in re.findall(r"\n\s*(\w+)\s*\{([^}]*)\}", bnd):
    if re.search(r"type\s+empty", body) or "nFaces" not in body: continue
    n = int(re.search(r"nFaces\s+(\d+)", body).group(1)); st = int(re.search(r"startFace\s+(\d+)", body).group(1))
    faces += range(st, st + n)
pts = open("constant/polyMesh/points").read()
nPoints = int(re.search(r"\n(\d+)\n\(", pts).group(1))
m = []
for i in range(nPoints):
    m.append((i * 7) % nCells + 1 if i % 3 == 0 else -(faces[(i * 5) % len(faces)] + 1) if i % 3 == 1 else 0)
with open("constant/tetDualMesh/polyMesh/pointDualAddressing", "w") as f:
    f.write("FoamFile { version 2.0; format ascii; class labelList; object pointDualAddressing; }\n")
    f.write("%d\n(\n%s\n)\n" % (len(m), "\n".join(map(str, m))))
PY
    )
}
# td_tensor: the tetDualMesh also in time 3 (findInstance picks it) and a
# volTensorField gradU there (U's vectors repeated three times, noSlip
# walls as zeroGradient).
td_tensor() {
    mkdir -p 3/tetDualMesh && cp -r constant/tetDualMesh/polyMesh 3/tetDualMesh/
    python3 - <<'PY'
import re
s = open("3/U").read().replace("volVectorField", "volTensorField").replace("[0 1 -1", "[0 2 -2")
s = s.replace("object      U;", "object      gradU;").replace("List<vector>", "List<tensor>").replace("noSlip;", "zeroGradient;")
s = re.sub(r"\(([^()]*)\)", lambda m: "(" + " ".join(m.group(1).split() * 3) + ")" if len(m.group(1).split()) == 3 else m.group(0), s)
open("3/gradU", "w").write(s)
PY
}
# td_pair name expect args... ; TD_PREP edits both copies, TD_EDIT the VelaCFD one.
td_pair() {
    local name=$1 expect=$2
    shift 2
    selected "$name" || return 0
    rm -rf "$WORK/$name.of" "$WORK/$name.vela"
    cp -r "$WORK/td_src" "$WORK/$name.of"
    [ -n "${TD_PREP:-}" ] && (cd "$WORK/$name.of" && eval "$TD_PREP")
    cp -r "$WORK/$name.of" "$WORK/$name.vela"
    [ -n "${TD_EDIT:-}" ] && (cd "$WORK/$name.vela" && eval "$TD_EDIT")
    local st=0 msg n=0
    (cd "$WORK/$name.of" && foamToTetDualMesh "$@" >log.td 2>&1) || true
    (cd "$WORK/$name.vela" && "$BUILD/vela" foamToTetDualMesh "$@" >log.td 2>&1) || true
    sed -i "s#$WORK/$name.vela/#$WORK/$name.of/#" "$WORK/$name.vela/log.td"
    msg=$($CMP log "$WORK/$name.vela/log.td" "$WORK/$name.of/log.td") || st=1
    for t in "$WORK/$name.of"/[0-9]*/tetDualMesh "$WORK/$name.vela"/[0-9]*/tetDualMesh; do
        [ -d "$t" ] || continue
        local rel=${t#"$WORK/$name."*/}
        if [ ! -d "$WORK/$name.of/$rel" ] || [ ! -d "$WORK/$name.vela/$rel" ]; then
            st=1; msg="$rel written by only one of the tools"; break
        fi
        [ "${t#"$WORK/$name.of"}" != "$t" ] || continue
        n=$((n + 1))
        [ $st = 0 ] && { msg="$msg, $rel: $($CMP tree "$WORK/$name.vela/$rel" "$WORK/$name.of/$rel")" || st=1; }
    done
    result "$name" "$expect" $st "$msg"
}

if selected foamToTetDualMesh; then
    td_case
    TD_PREP='' td_pair foamToTetDualMesh_start pass
    TD_PREP='' td_pair foamToTetDualMesh_latest pass -latestTime
    TD_PREP='foamDictionary -entry writePrecision -set 12 system/controlDict >/dev/null' \
        td_pair foamToTetDualMesh_nearest pass -time 2.9
    # A time directory holding the tetDualMesh (findInstance) and a volTensorField.
    TD_PREP='td_tensor' td_pair foamToTetDualMesh_tensor pass -time 3
    TD_PREP="sed -i '0,/^-[0-9]*$/s//-6/' constant/tetDualMesh/polyMesh/pointDualAddressing" \
        td_pair foamToTetDualMesh_internalFace pass
    TD_PREP="python3 -c \"
p='constant/tetDualMesh/polyMesh/pointDualAddressing'; l=open(p).read().split('\\n')
n=int(l[1]); l[1]=str(n-1); del l[3]; open(p,'w').write('\\n'.join(l))\"" \
        td_pair foamToTetDualMesh_sizeMismatch pass
    # Wall-function patch types: v1912 fails (unknown patchField type), VelaCFD refuses.
    if selected foamToTetDualMesh_wallFunctions; then
        n=foamToTetDualMesh_wallFunctions
        rm -rf "$WORK/$n" && cp -r "$WORK/td_src" "$WORK/$n" && rm -rf "$WORK/$n/0" && mv "$WORK/$n/wf0" "$WORK/$n/0"
        (cd "$WORK/$n" && foamToTetDualMesh >log.of 2>&1) || true
        st=0; (cd "$WORK/$n" && "$BUILD/vela" foamToTetDualMesh >log.vela 2>&1) || st=$?
        if grep -q "Unknown patchField type" "$WORK/$n/log.of" && [ $st = 2 ]; then
            echo "ok   $n (v1912 fails on the unknown type, VelaCFD refuses)"
        else echo "FAIL $n: v1912 log / VelaCFD exit code $st"; fail=1; fi
    fi
    TD_PREP='' TD_EDIT="sed -i '0,/^22\$/s//23/' constant/tetDualMesh/polyMesh/pointDualAddressing" \
        td_pair foamToTetDualMesh_control fail -latestTime
    TD_EDIT=''
fi

if [ $fail = 0 ]; then echo "== all post-processing utility checks passed"; else echo "== FAILED"; fi
exit $fail
