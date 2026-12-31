#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the ESI releases between v1912 and v2412. VelaCFD
# runs such a case with v1912's rules except where a rule changed in an
# earlier release than v2412; each such rule is switched on from the
# release that changed it (io::esiSince).
#
# Case angledDuct: OpenFOAM v2212's rhoPimpleFoam RAS angledDuct, coarsened
# (cellWidth 10, the #eval sizes as literals), one step of 0.01 with tight
# solvers; data in tests/io/data/v2212AngledDuct. Two v2212 rules meet
# here:
#  - blockMesh `transform` (and prescale, vector scale) arrived in v2112;
#    VelaCFD ignored them before v2412, so the duct was not rotated. The
#    points must match OpenFOAM v2212's to 1e-12.
#  - hConst/eConst thermo: Tref defaults to Tstd since v2012 (k 12x off
#    with v1912's Tref = 0).
#  U, p, T and k are compared with what OpenFOAM v2212 wrote, to 1e-9.
# Must-fail controls: the same case with a v2006 banner must FAIL both the
# points (blockMesh) and the fields (the solver run on the v2212 mesh).
#
# Case scalarTransport: v2212's icoFoam cavity with a scalarTransport
# function object (s fixed at 1 on the moving wall), 4 steps, s written
# every 2 (data in tests/io/data/esiScalarTransport). Since v2206 the
# function object writes s itself after solving it (before: with the
# solver's fields, before the function objects ran; s 24% off). Control:
# a v2112 banner must FAIL. The same case from v2406 with nCorr 3 and a
# loose relTol: the corrector loop stops at `tolerance` (default 1) only
# from v2412 on, so v2406 runs all 3 correctors. Control: a v2412 banner
# must FAIL (s 6% off).
#
# Case sphereTransport: v2212's sphereSurfactantFoam tutorial for two steps
# (tests/io/data/esiSphereTransport). Since v2112 the area mesh's point
# normals use the face dual method; since v2212 the skew correction is
# always kept. Cs to 1e-12; control: a v2106 banner must FAIL (2e-5).
#
# Case crankNicolson: v2212's icoFoam cavity with CrankNicolson 0.9, 4
# steps (tests/io/data/esiCrankNicolson). Since v2012 the scheme advances
# ddt0 once per time step (evaluate() stamps the time index); before, at
# every pressure corrector. U and p to 1e-12; control: a v2006 banner must
# FAIL (p 7e-3).
#
# Case zoneHeaders: v2212's cavity blockMeshDict with the block in a
# cellZone, 4x4 cells (tests/io/data/esiZoneHeaders). Since v2106 every
# ESI header carries the arch entry (and a note before the class) and a
# zone file lists the zone names under `meta`; since v2112 each zone
# starts right after the bracket with its entries in keyword columns.
# cellZones and owner must equal OpenFOAM v2212's text from FoamFile on;
# control: a v2012 banner (v1912's forms) must FAIL.
#
# Usage: tests/io/esi_release_rules_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "esi_release_rules_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: esi_release_rules_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

unpack() { # data dir
    rm -rf "${2:?}"
    mkdir -p "$2"
    tar -xzf "$1/case.tar.gz" -C "$2" --strip-components=1
}
banner() { # dir version
    sed -i -E "s/(Version: *)v[0-9]+/\1$2/" "$1/system/controlDict"
}
run() { # dir [utility]
    (cd "$1" && OMP_NUM_THREADS=1 VELA_SOLVER_SELECTION=exact VELA_NATURAL_DIC=1 "$BUILD/vela" $2 > "log.vela${2:+.$2}" 2>&1) ||
        { echo "   vela ${2:-solver} failed:"; tail -n 5 "$1/log.vela${2:+.$2}"; return 1; }
}
compare() { # ref-dir result-dir tol fields...
    python3 - "$@" <<'PY'
import gzip, re, sys
ref, d, tol, fields = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4:]
num = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
def values(s, points):
    if points:
        i = s.index("FoamFile")
        body = s[s.index("}", i) + 1:]
        m = re.search(r"\n\s*(\d+)\s*\(", body)
        body = body[m.end():]
    else:
        i = s.index("internalField")
        m = re.search(r"nonuniform\s+List<\w+>\s*(\d+)\s*\(", s[i:])
        body = s[i + m.end():]
    return [float(v) for v in re.findall(num, body[:body.index("\n)")])]
ok = True
for f in fields:
    pts = f == "points"
    a = values(gzip.open(f"{ref}/{f}.gz", "rt").read(), pts)
    b = values(open(f"{d}/{f}").read(), pts)
    if len(a) != len(b):
        print(f"   {f}: size {len(b)} vs {len(a)}"); ok = False; continue
    m = max(abs(x) for x in a) or 1.0
    e = max(abs(x - y) for x, y in zip(a, b)) / m
    print(f"   {f}: rel {e:.2e}" + ("" if e <= tol else "  FAILED"))
    ok = ok and e <= tol
sys.exit(0 if ok else 1)
PY
}
mustfail() { # name command...
    if "${@:2}" > "$WORK/$1.log" 2>&1; then
        echo "   control $1 PASSED the comparison: the gate cannot see the rule"; FAILED="$FAILED $1"
    else
        echo "   control $1 fails, as it must"
    fi
}

FAILED=""
REF="$HERE/data/v2212AngledDuct"

echo "== VelaCFD meshes and runs OpenFOAM v2212's angledDuct (blockMesh transform, hConst Tref), compared at 0.01"
C="$WORK/angledDuct"
unpack "$REF" "$C"
if run "$C" blockMesh && compare "$REF" "$C/constant/polyMesh" 1e-12 points &&
   run "$C" && compare "$REF" "$C/0.01" 1e-9 U p T k; then
    echo "   PASS"
else
    echo "   FAILED"; FAILED="$FAILED angledDuct"
fi
X="$WORK/angledDuctMesh2006"
unpack "$REF" "$X"
banner "$X" v2006
run "$X" blockMesh
mustfail angledDuctMesh2006 compare "$REF" "$X/constant/polyMesh" 1e-12 points
X="$WORK/angledDuct2006"
unpack "$REF" "$X"
cp -r "$C/constant/polyMesh" "$X/constant/"
banner "$X" v2006
run "$X"
mustfail angledDuct2006 compare "$REF" "$X/0.01" 1e-9 U p T k

REF="$HERE/data/esiScalarTransport"
scalarCase() { # release dir
    rm -rf "${2:?}"
    mkdir -p "$2"
    tar -xzf "$REF/$1.tar.gz" -C "$2" --strip-components=1
    run "$2" blockMesh
}
for rel in v2212 v2406; do
    echo "== VelaCFD runs a $rel scalarTransport function object, compared at 0.01 and 0.02"
    C="$WORK/scalar$rel"
    scalarCase $rel "$C"
    if run "$C" && compare "$REF/$rel-0.01" "$C/0.01" 1e-12 s && compare "$REF/$rel-0.02" "$C/0.02" 1e-12 s; then
        echo "   PASS"
    else
        echo "   FAILED"; FAILED="$FAILED scalar$rel"
    fi
done
X="$WORK/scalarV2112"
scalarCase v2212 "$X"
banner "$X" v2112
run "$X"
mustfail scalarV2112 compare "$REF/v2212-0.01" "$X/0.01" 1e-12 s
X="$WORK/scalarV2412"
scalarCase v2406 "$X"
banner "$X" v2412
run "$X"
mustfail scalarV2412 compare "$REF/v2406-0.02" "$X/0.02" 1e-12 s

REF="$HERE/data/esiSphereTransport"
echo "== VelaCFD runs OpenFOAM v2212's sphereTransport (finite-area point normals), compared at 0.2"
C="$WORK/sphereTransport"
unpack "$REF" "$C"
if run "$C" && compare "$REF/v2212-0.2" "$C/0.2" 1e-12 Cs; then
    echo "   PASS"
else
    echo "   FAILED"; FAILED="$FAILED sphereTransport"
fi
X="$WORK/sphereTransport2106"
unpack "$REF" "$X"
banner "$X" v2106
run "$X"
mustfail sphereTransport2106 compare "$REF/v2212-0.2" "$X/0.2" 1e-12 Cs

REF="$HERE/data/esiCrankNicolson"
echo "== VelaCFD runs a v2212 CrankNicolson cavity, compared at 0.02"
C="$WORK/crankNicolson"
unpack "$REF" "$C"
if run "$C" blockMesh && run "$C" && compare "$REF/v2212-0.02" "$C/0.02" 1e-12 U p; then
    echo "   PASS"
else
    echo "   FAILED"; FAILED="$FAILED crankNicolson"
fi
X="$WORK/crankNicolson2006"
unpack "$REF" "$X"
banner "$X" v2006
run "$X" blockMesh
run "$X"
mustfail crankNicolson2006 compare "$REF/v2212-0.02" "$X/0.02" 1e-12 U p

REF="$HERE/data/esiZoneHeaders"
echo "== VelaCFD meshes a v2212 cavity with a cellZone: header and zone file text"
sametext() { # ref-dir mesh-dir files...
    local r=$1 m=$2 f bad=0; shift 2
    for f in "$@"; do
        if diff <(gzip -dc "$r/v2212-$f.gz") <(sed -n '/^FoamFile/,$p' "$m/$f") > /dev/null; then
            echo "   $f: same text"
        else
            echo "   $f: text differs  FAILED"; bad=1
        fi
    done
    return $bad
}
Z="$WORK/zoneHeaders"
unpack "$REF" "$Z"
if run "$Z" blockMesh && sametext "$REF" "$Z/constant/polyMesh" cellZones owner; then
    echo "   PASS"
else
    echo "   FAILED"; FAILED="$FAILED zoneHeaders"
fi
X="$WORK/zoneHeaders2012"
unpack "$REF" "$X"
sed -i -E "s/(Version: *)v[0-9]+/\1v2012/" "$X/system/blockMeshDict"
banner "$X" v2012
run "$X" blockMesh
mustfail zoneHeaders2012 sametext "$REF" "$X/constant/polyMesh" cellZones owner

if [ -n "$FAILED" ]; then
    echo "esi_release_rules_validation.sh: FAILED:$FAILED"
    exit 1
fi
echo "esi_release_rules_validation.sh: all cases PASS"
