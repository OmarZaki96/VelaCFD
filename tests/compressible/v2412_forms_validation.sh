#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of two OpenFOAM v2412 forms used for cases whose
# controlDict banner names v2412 (io::v2412Dialect()):
#   - prism: hConst/eConst without Tref take Tref = Tstd (298.15 K), so the
#     sensible energy is Cp (T - Tstd) (v1912: Cp T). The energy's absolute
#     level changes the converged temperature of the Newton inversion. The
#     sonicFoam RAS tutorial prism, 3 steps.
#   - smallPoolFire2D: fvDOM on a 2-D mesh gives each ray the 3-D solid angle
#     of theta = pi/2, dTheta = pi (omega = 2 dPhi; v1912: dPhi), which
#     doubles G. The fireFoam tutorial on a 50 x 50 mesh, 1 step.
# OpenFOAM v1912, which CI installs, has no v2412, so the fields are compared
# with what OpenFOAM v2412 computed for the same cases, stored gzipped in
# tests/compressible/data/v2412Forms (15 digits); TOL 1e-9, every linear solver
# converged to 1e-12. Checks: the log names the v2412 forms; the same cases
# with a v1912 banner must FAIL against the references.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored references
# (with FOAM_TUTORIALS pointing at the v1912 tutorials, the cases CI runs).
#
# Usage: tests/compressible/v2412_forms_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_forms_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_forms_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412Forms"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=1e-9
[ -n "$MAKE_REFERENCE" ] || [ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/compressible/sonicFoam/RAS/prism" ]; then
        TUT=$d
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }

declare -A SRC=([prism]=compressible/sonicFoam/RAS/prism [smallPoolFire2D]=combustion/fireFoam/LES/smallPoolFire2D)
declare -A STEPS=([prism]=3 [smallPoolFire2D]=1)
declare -A CMP=([prism]="p T U" [smallPoolFire2D]="G T")

# makeCase <name> <dir> <release>: copies the tutorial, sets the banner, the
# run length, ascii output and converged solvers, and meshes it with the
# OpenFOAM utilities (also used by the VelaCFD runs).
makeCase() {
    local name=$1 c=$2
    rm -rf "${c:?}"
    cp -r "$TUT/${SRC[$name]}" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.* "$c/constant/polyMesh"
    python3 - "$c" "$name" "$3" "${STEPS[$name]}" <<'PY'
import re, sys
c, name, release, steps = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
def edit(p, f):
    s = open(p).read(); s2 = f(s)
    if s2 == s:
        sys.exit("edit had no effect on " + p)
    open(p, "w").write(s2)
def setk(s, k, v):
    if re.search(r"^\s*" + k + r"\s", s, re.M):
        return re.sub(r"^(\s*" + k + r"\s+)[^;]+;", lambda m: m.group(1) + v + ";", s, count=1, flags=re.M)
    return s + "\n" + k + " " + v + ";\n"
def control(s):
    s = re.sub(r"Version:  v[0-9]+", "Version:  " + release, s, count=1)
    dt = re.search(r"^\s*deltaT\s+([^;]+);", s, re.M).group(1).strip()
    end = repr(float(dt) * steps)
    for k, v in (("endTime", end), ("writeControl", "timeStep"), ("writeInterval", str(steps)),
                 ("adjustTimeStep", "no"), ("writeFormat", "ascii"), ("writePrecision", "15"),
                 ("writeCompression", "off")):
        s = setk(s, k, v)
    return s
edit(c + "/system/controlDict", control)
def solution(t):
    t = re.sub(r"(\brelTol\s+)[^;]+;", r"\g<1>0;", t)
    t = re.sub(r"(\btolerance\s+)[^;(]+;", r"\g<1>1e-12;", t)
    return re.sub(r"(\bmaxIter\s+)[^;]+;", r"\g<1>2000;", t)
edit(c + "/system/fvSolution", solution)
if name == "smallPoolFire2D":
    edit(c + "/system/blockMeshDict", lambda s: s.replace("(150 150 1)", "(50 50 1)"))
PY
    grep -q "Version:  $3 " "$c/system/controlDict" || { echo "no banner in $c/system/controlDict"; exit 1; }
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed in $c"; exit 1; }
    if [ "$name" = smallPoolFire2D ]; then
        (cd "$c" && topoSet > log.topoSet 2>&1 && createPatch -overwrite > log.createPatch 2>&1 &&
            cp 0/ph_rgh.orig 0/ph_rgh) || { echo "meshing failed in $c"; exit 1; }
    fi
}

endTime() {  # <case dir>: the last time directory
    (cd "$1" && ls -d [0-9]* | sort -g | tail -1)
}

if [ -n "$MAKE_REFERENCE" ]; then
    rm -rf "${REF:?}"
    for n in prism smallPoolFire2D; do
        c="$WORK/$n.of"
        makeCase "$n" "$c" v2412
        app=$(sed -n 's/^ *application *\([A-Za-z0-9_]*\);.*/\1/p' "$c/system/controlDict")
        (cd "$c" && $app > log.$app 2>&1) || { echo "$app failed in $c"; exit 1; }
        t=$(endTime "$c")
        mkdir -p "$REF/$n"
        for f in ${CMP[$n]}; do gzip -9 -c "$c/$t/$f" > "$REF/$n/$f.gz"; done
    done
    echo "references written to $REF"
    exit 0
fi

fail=0
for n in prism smallPoolFire2D; do
    ref="$WORK/$n.ref"
    rm -rf "${ref:?}"
    mkdir -p "$ref"
    for f in ${CMP[$n]}; do gunzip -c "$REF/$n/$f.gz" > "$ref/$f"; done
    for rel in v2412 v1912; do
        c="$WORK/$n.$rel"
        makeCase "$n" "$c" $rel
        (cd "$c" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed in $c"; tail -5 "$c/log.vela"; exit 1; }
        t=$(endTime "$c")
        if [ $rel = v2412 ]; then
            echo "== $n, v2412 banner: fields at $t against OpenFOAM v2412"
            grep -q "^OpenFOAM v2412 forms (controlDict header)" "$c/log.vela" ||
                { echo "  log does not name the v2412 forms  FAILED"; fail=1; }
            python3 "$FIELDS" "$c/$t" "$ref" $TOL ${CMP[$n]} || fail=1
        elif python3 "$FIELDS" "$c/$t" "$ref" $TOL ${CMP[$n]} > /dev/null; then
            echo "  $n, v1912 banner: the fields match the v2412 reference  FAILED"; fail=1
        else
            echo "  $n, v1912 banner: the fields differ from the v2412 reference, as they should"
        fi
    done
done

[ $fail -eq 0 ] && echo "v2412 forms (Tref, 2-D fvDOM): match OpenFOAM v2412" || { echo "v2412 forms: FAILED"; exit 1; }
