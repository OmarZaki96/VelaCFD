#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's MPPIC, used for cases whose
# controlDict banner names v2412 (io::v2412Dialect()). v2412 folds
# MPPICCloud into KinematicCloud: the averages and the damping and packing
# models' fields are built at the start of the step from the parcels before
# the injection, and each parcel adds their velocity correction inside each
# tracking step (v1912: corrector moves after the step's move). v2412 also
# samples the normal size distribution through the normal CDF (mu, sigma)
# and draws a patch-injection point's barycentric s before t.
#
# Cases (MPPICFoam tutorials as CI installs them, v1912 files read by
# v2412's compatibility names):
#   column            implicit packing + stochastic isotropy, parcels from a
#                     positions file, 4 steps; with v2412's MPPICDyMFoam/column
#                     dynamicMeshDict (solidBody oscillatingLinearMotion), which
#                     MPPICFoam does not read (static mesh); also the parcels'
#                     U and UCorrect (v2412 keeps each parcel's last damping +
#                     packing correction and writes it);
#   columnDyM         the same column run by MPPICDyMFoam (the v2606
#                     tutorial's solver) on the oscillating mesh with
#                     correctPhi no: packing on a moving mesh (v1912 stops),
#                     phic = Sf & Ucf made relative without CorrectPhi, and
#                     alphac's old level first taken after the cloud moved
#                     (OpenFOAM creates it at its first use); the control
#                     runs it with correctPhi yes, whose continuity errors
#                     take alphac's old level before the cloud moves (the
#                     run then stops, in OpenFOAM v2412 too);
#   injectionChannel  relaxation damping + stochastic isotropy, patch
#                     injection with normal sizes, every block count halved
#                     (rounded up), 4 steps.
# Converged linear solvers. OpenFOAM v1912, which CI installs, has no v2412,
# so the fields are compared with what OpenFOAM v2412 computed for the same
# cases, stored in tests/lagrangian/data/v2412MPPIC/<case> (17 digits);
# TOL 1e-9 (U.air of column has an absolute floor: it is round-off, 1e-14).
# Checks: the log names the v2412 forms; each case with a v1912 banner must
# FAIL against its reference.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored references
# (with FOAM_TUTORIALS pointing at the v1912 tutorials, the cases CI runs).
#
# Usage: tests/lagrangian/v2412_mppic_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_mppic_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_mppic_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412MPPIC"
TOL=1e-9
NSTEPS=4
[ -n "$MAKE_REFERENCE" ] || [ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/lagrangian/MPPICFoam/column" ]; then
        TUT=$d
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/lagrangian/MPPICFoam"

edit() {  # file python-expression-on-s
    python3 - "$1" "$2" <<'PY'
import re, sys
p, expr = sys.argv[1], sys.argv[2]
s = open(p).read()
s2 = eval(expr, {"re": re, "s": s})
if s2 == s:
    sys.exit("edit had no effect on " + p + ": " + expr)
open(p, "w").write(s2)
PY
}

endTime() {  # <case>
    python3 - "$1/system/controlDict" "$NSTEPS" <<'PY'
import re, sys
s = open(sys.argv[1]).read()
dt = float(re.search(r"\ndeltaT\s+([^;]+);", s).group(1))
print(repr(dt * int(sys.argv[2])))
PY
}

makeCase() {  # <dir> <tutorial> <release>
    local c=$1
    rm -rf "${c:?}"
    mkdir -p "$c"
    local src=$2
    [ "$2" = columnDyM ] && src=column
    cp -r "$TUT/$src/0" "$TUT/$src/constant" "$TUT/$src/system" "$c/"
    chmod -R u+w "$c"
    rm -rf "$c/constant/polyMesh"
    if [ "$2" = injectionChannel ]; then
        # Every block count halved, rounded up (shared edges stay equal).
        python3 - "$c/system/blockMeshDict" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
s = re.sub(r"\)\s*\(\s*(\d+)\s+(\d+)\s+(\d+)\s*\)\s*simpleGrading",
           lambda m: ") (" + " ".join(str((int(g) + 1) // 2) for g in m.groups()) + ") simpleGrading", s)
open(p, "w").write(s)
PY
    fi
    if [ "$2" = column ] || [ "$2" = columnDyM ]; then
        cat > "$c/constant/dynamicMeshDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }
dynamicFvMesh dynamicMotionSolverFvMesh;
motionSolver solidBody;
solidBodyMotionFunction oscillatingLinearMotion;
amplitude (3 0 0);
omega 0.1;
EOF
    fi
    if [ "$2" = columnDyM ]; then
        edit "$c/system/controlDict" "re.sub(r'\\napplication\\s+[^;]*;', '\\napplication MPPICDyMFoam;', s)"
        edit "$c/system/fvSolution" "re.sub(r'\\nPIMPLE\\s*\\{', '\\nPIMPLE\\n{\\n    correctPhi ${4:-no};', s)"
        edit "$c/system/fvSolution" "re.sub(r'\\nsolvers\\s*\\{', '\\nsolvers\\n{\\n    \"pcorr.*\" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; }', s)"
    fi
    sed -i "0,/Version:  v[0-9]*/s//Version:  $3/" "$c/system/controlDict"
    grep -q "Version:  $3 " "$c/system/controlDict" || { echo "no banner in the tutorial's controlDict"; exit 1; }
    local et
    et=$(endTime "$c")
    edit "$c/system/controlDict" "re.sub(r'\nendTime\s+[^;]*;', '\nendTime $et;', s)"
    edit "$c/system/controlDict" "re.sub(r'\nwriteInterval\s+[^;]*;', '\nwriteInterval $NSTEPS;', s)"
    edit "$c/system/controlDict" "re.sub(r'\nwriteControl\s+[^;]*;', '\nwriteControl timeStep;', s)"
    edit "$c/system/controlDict" "re.sub(r'\nwriteFormat\s+[^;]*;', '\nwriteFormat ascii;', s)"
    edit "$c/system/controlDict" "re.sub(r'\nwritePrecision\s+[^;]*;', '\nwritePrecision 17;', s)"
    edit "$c/system/fvSolution" "re.sub(r'tolerance\s+[^;]*;', 'tolerance 1e-15;', s)"
    edit "$c/system/fvSolution" "re.sub(r'relTol\s+[^;]*;', 'relTol 0;', s)"
    python3 - "$c/system/fvSolution" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
s = re.sub(r"solver\s+GAMG;", "solver PCG; preconditioner DIC; maxIter 5000;", s)
s = re.sub(r"\n\s*smoother\s+[A-Za-z]+;", "", s)
s = re.sub(r"solver\s+smoothSolver;", "solver PBiCGStab; preconditioner DILU; maxIter 5000;", s)
open(p, "w").write(s)
PY
    echo "$et"
}

CASES="column columnDyM injectionChannel"
if [ -n "$MAKE_REFERENCE" ]; then
    rm -rf "${REF:?}"
    for t in $CASES; do
        c="$WORK/$t"
        et=$(makeCase "$c" "$t" v2412)
        app=MPPICFoam
        [ "$t" = columnDyM ] && app=MPPICDyMFoam
        (cd "$c" && blockMesh > log.blockMesh 2>&1 && $app > log.$app 2>&1) ||
            { echo "$app failed in $c"; tail "$c/log.$app"; exit 1; }
        mkdir -p "$REF/$t"
        cp "$c/$et/alpha.air" "$c/$et/U.air" "$c/$et/p" "$REF/$t/"
        if [ "$t" = column ]; then
            cp "$c/$et/lagrangian/kinematicCloud/U" "$REF/$t/parcelU"
            cp "$c/$et/lagrangian/kinematicCloud/UCorrect" "$REF/$t/parcelUCorrect"
        fi
    done
    echo "references written to $REF"
    exit 0
fi

run() {  # <case dir>
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { echo "vela failed in $1"; tail -5 "$1/log.vela"; exit 1; }
}
cmp() {  # <dir> <ref dir> <fields...>: largest |diff| / max(|ref|, 1e-12 floor for U.air)
    python3 - "$@" <<'PY'
import re, sys
a, b, fields = sys.argv[1], sys.argv[2], sys.argv[3:]
def internal(p):
    s = open(p).read()
    s = s[s.index("internalField"):]
    m = re.match(r"internalField\s+uniform\s+([^;]+);", s)
    if m:
        return None
    m = re.search(r"nonuniform\s+List<\w+>\s*(\d+)\s*\(", s)
    body = s[m.end():].split("\n)\n", 1)[0]
    return [float(x) for x in re.findall(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?", body)]
worst = 0
for f in fields:
    x, y = internal(f"{a}/{f}"), internal(f"{b}/{f}")
    if x is None or y is None or len(x) != len(y):
        print(f"  {f}: layout differs")
        worst = 1
        continue
    ref = max(max(abs(v) for v in y), 1e-12 if f == "U.air" else 0) or 1
    d = max(abs(u - v) for u, v in zip(x, y))
    floor = 1e-12 if f == "U.air" else 0
    r = max(d - floor, 0) / ref
    print(f"  {f}: max |diff| = {d:.3e} (max |ref| = {ref:.3e}, rel {r:.2e})")
    worst = max(worst, r)
print(f"WORST {worst:.3e}")
PY
}

cmpParcels() {  # <cloud dir> <ref dir>: parcel U and UCorrect, relative to the largest
    python3 - "$1" "$2" "$TOL" <<'PY'
import re, sys
a, b, tol = sys.argv[1], sys.argv[2], float(sys.argv[3])
def vecs(p):
    s = open(p).read()
    s = s[s.index("FoamFile"):]
    s = s[s.index("}") + 1:]
    m = re.search(r"(\d+)\s*\{\s*\(([^)]*)\)\s*\}", s)
    m2 = re.search(r"(\d+)\s*\(", s)
    if m and (not m2 or m.start() < m2.start()):
        return [tuple(float(x) for x in m.group(2).split())] * int(m.group(1))
    n = int(m2.group(1))
    return [tuple(float(x) for x in v.split()) for v in re.findall(r"\(([^()]*)\)", s[m2.end():])[:n]]
ok = True
for f, r in (("U", "parcelU"), ("UCorrect", "parcelUCorrect")):
    x, y = vecs(f"{a}/{f}"), vecs(f"{b}/{r}")
    if len(x) != len(y):
        print(f"  parcel {f}: {len(x)} parcels, reference {len(y)}  FAILED")
        ok = False
        continue
    ref = max(max(abs(c) for v in y for c in v), 1e-300)
    d = max(abs(p - q) for u, v in zip(x, y) for p, q in zip(u, v)) / ref
    good = d <= tol
    ok &= good
    print(f"  parcel {f}: rel {d:.2e}" + ("" if good else "  FAILED"))
sys.exit(0 if ok else 1)
PY
}

fail=0
for t in $CASES; do
    c="$WORK/$t"
    et=$(makeCase "$c" "$t" v2412)
    run "$c"
    echo "== $t, v2412 banner: fields at $et against OpenFOAM v2412"
    grep -q "^OpenFOAM v2412 forms (controlDict header)" "$c/log.vela" ||
        { echo "  log does not name the v2412 forms  FAILED"; fail=1; }
    out=$(cmp "$c/$et" "$REF/$t" alpha.air U.air p)
    echo "$out" | grep -v WORST
    w=$(echo "$out" | sed -n 's/^WORST //p')
    python3 -c "import sys; sys.exit(0 if $w <= $TOL else 1)" || { echo "  FAILED"; fail=1; }
    if [ "$t" = column ]; then cmpParcels "$c/$et/lagrangian/kinematicCloud" "$REF/$t" || fail=1; fi
    if [ "$t" = columnDyM ]; then
        o="$WORK/${t}_correctPhi"
        makeCase "$o" "$t" v2412 yes > /dev/null
        what="correctPhi yes"
    else
        o="$WORK/${t}_v1912"
        makeCase "$o" "$t" v1912 > /dev/null
        what="a v1912 banner"
    fi
    if [ "$t" = columnDyM ]; then
        # OpenFOAM v2412 stops here too (a floating-point exception after
        # the continuity error of 0.3 in the first step).
        if (cd "$o" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1); then
            w=$(cmp "$o/$et" "$REF/$t" alpha.air U.air p | sed -n 's/^WORST //p')
        else
            w=inf
        fi
    else
        run "$o"
        w=$(cmp "$o/$et" "$REF/$t" alpha.air U.air p | sed -n 's/^WORST //p')
    fi
    if [ "$w" = inf ]; then
        echo "  control: $what stops (as OpenFOAM v2412 does), unlike the reference run"
    elif python3 -c "import sys; sys.exit(0 if $w <= $TOL else 1)"; then
        echo "  control: $what matches the v2412 reference  FAILED"; fail=1
    else
        echo "  control: $what differs from the v2412 reference (rel $w), as it should"
    fi
done

[ $fail -eq 0 ] && echo "v2412 MPPIC: matches OpenFOAM v2412" || { echo "v2412 MPPIC: FAILED"; exit 1; }
