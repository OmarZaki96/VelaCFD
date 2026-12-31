#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 14 (and 13) restarts. OpenFOAM 14
# writes the scheme's state under the scheme's name
# (CrankNicolson:ddt0(U), CrankNicolson:ddt0(sigma),
# CrankNicolson:ddtCorrDdt0(U), CrankNicolson:ddtCorrDdt0(phi)); a restart
# that misses them starts the scheme cold (p 100% off).
# The case is OpenFOAM 14's planarContraction (incompressibleFluid, laminar
# Maxwell, CrankNicolson 0.9, tight solvers) as OpenFOAM 14 wrote it at
# 0.0006, stored in tests/solvers/data/of14CnRestart/case.tar.gz. VelaCFD
# restarts from it to 0.0012; U, p and sigma are compared with what
# OpenFOAM 14 wrote there (stored gzipped), to 1e-9 relative. VelaCFD must
# also write its own state under OpenFOAM 14's names, so that OpenFOAM 14
# can restart from it.
# Must-fail control: the restart without the CrankNicolson:* files must
# FAIL the comparison.
# OpenFOAM 13 species with a backward ddt: OpenFOAM 13 writes <specie>_0
# and reads it on a restart. VelaCFD neither wrote nor read it
# (counterFlowFlame2D-type flameChem: phi 1e-1 off). Case
# of13FlameChemRestart restarts from 3e-06 to 6e-06 (1e-9); control: no
# species _0 files must FAIL. Case of13Xi1DRestart is XiFluid's b_0 plus
# the unburnt energy hau, which OpenFOAM 13 does not write and so steps
# with Euler first on a restart (Tu 9e-2 off before): one step from 3e-05,
# to 1e-5 (the case's own solver noise is 1e-7 after one step). Control:
# no b_0 must FAIL.
# Second case: OpenFOAM 14's capillaryRise (incompressibleVoF) restarted
# from 3e-05 to 6e-05. OpenFOAM 13/14 write the contact-angle wall back as
# contactAngle { type constant; theta0 45; } with the gradient it reached,
# which VelaCFD must read (data in tests/solvers/data/of14CapillaryRestart;
# U, p_rgh and alpha.water to 1e-9). Must-fail control: theta0 60 in the
# written sub-dictionary must FAIL.
# Also capillaryRise at 0.2 s, one step: the wall's first value comes from
# the stored gradient unlimited (OpenFOAM's constructor).
# Another case: OpenFOAM 13's dahl (incompressibleDriftFlux) restarted from
# 0.3 to 0.6. OpenFOAM 13 reads the stored Udm and its first alpha solve
# uses it (Udm is corrected only after the alpha equation); VelaCFD
# started from zero (alpha.sludge 4e-3 off). Control: no Udm must FAIL.
# Third case: OpenFOAM 14's hotRoom (buoyantFluid, kEpsilon, backward)
# restarted from 6 to 12. OpenFOAM 13/14 start dpdt at 0, and he and K,
# which have no _0 file, take one Euler step (backwardDdtScheme's
# deltaT0_(vf) is GREAT while a field has fewer than two old levels).
# 1e-4: the fluid's written rho is read only with PR 634 (1e-12 with it,
# 2e-5 without; 2e-3 without these rules). Control: no U_0 must FAIL.
# Fifth case: OpenFOAM 13's cavity (incompressibleFluid, kEpsilon,
# CrankNicolson 0.9, tight solvers) restarted from 0.015 to 0.03.
# OpenFOAM 13 also writes the scheme's state under its typedName
# (CrankNicolson:ddt0(k), ...); VelaCFD read those names only for
# OpenFOAM 14 and restarted OpenFOAM 13 cases cold (p 6e-2 off). Control:
# no CrankNicolson:* files must FAIL.
# Also: OpenFOAM 13's plateHole (solidDisplacement) restarted from 3 to 6.
# OpenFOAM 13 writes tractionDisplacement's pressure back as a Function1
# dictionary (pressure { type uniform; value 0; }), which VelaCFD refused
# ("expected a value, found a dictionary"). Control: value 1e5 in the
# right patch's written pressure must FAIL.
#
# Case of13FanJumpRestart: OpenFOAM 13's TJunctionFan (fanPressureJump)
# restarted from 0.005 to 0.01. OpenFOAM 13 writes the fan's current jump
# and the owner reads it back; the restart's first step uses it until the
# fan curve updates it. VelaCFD wrote the initial jump (0) and ignored the
# file's (U 7e-2 off after a restart). Control: jump 0 in 0.005/p must
# FAIL.
# Case of13ScalarTransportRestart: OpenFOAM 13's cavity with a backward ddt
# and a scalarTransport function object (s), restarted from 0.01 to 0.02.
# OpenFOAM 13/14's backward ddt is Euler while a field has fewer than two
# old levels, so s, which has no s_0 file, takes one Euler step after the
# restart; VelaCFD went straight to backward with s_00 = s_0 (s 1e-1 off;
# pitzDailyLES 4e-2). Control: ddt(s) Euler in both steps must FAIL.
# Sixth case: OpenFOAM 13's hotRoom (buoyantFluid, kEpsilon, CrankNicolson
# 0.9, tight solvers) from 0 to 6 in three steps, no restart. OpenFOAM 13
# and 14 advance each ddt0 once per time step (DDt0Field::operator= goes
# through internalFieldRef(), which stamps the time index), and their
# fluid modules have no createDpdt.H, so ddt0(p) starts in the first step
# with the others. VelaCFD had v1912's rules (p_rgh 1e-1 off). Control:
# VELA_FOUNDATION_CN_V1912=1 must FAIL.
# Fourth case: OpenFOAM 14's damBreak (incompressibleVoF, CrankNicolson
# 0.9) from 0.003 to 0.006: the mixture density has no stored old level on
# a restart, so ddt0(rho,U) advances with rho00 = rho0 = the density after
# the first alpha solve (5e-2 off before). Control: no
# CrankNicolson:ddt0(rho,U) must FAIL.
# Also: capillaryRise with 2 alpha sub-cycles for one step, where the
# written alphaPhi.water must be the sub-cycles' mean, as OpenFOAM 13/14
# keep it (VelaCFD wrote the last sub-cycle's). Control: 3 sub-cycles.
# Sixth case: OpenFOAM 14's XiFluid (xi1D-like 1-D flame, bXiIgnited)
# restarted from 3e-05 for one step. A restart (start time != beginTime)
# that is already ignited keeps the burnt gas as read; VelaCFD re-ran the
# ignition step (h.b = h.u + hf_u - hf_b) and T.b came out 1e-3 off.
# Control: beginTime 3e-05 in uniform/time (so not a restart) must FAIL.
# Also: the same with nOuterCorrectors 3 and relaxation 0.7. XiFluid is
# an isothermalFluid, which reads the written rho (the density the last
# step ended with, not the thermo's); VelaCFD took the thermo's (phi 4e-3
# off). Control: no rho file must FAIL.
#
# Usage: tests/solvers/of14_restart_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "of14_restart_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of14_restart_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/of14CnRestart"
FIELDS="U p sigma"
END=0.0012
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

unpack() { # dir
    rm -rf "${1:?}"
    mkdir -p "$1"
    tar -xzf "$REF/case.tar.gz" -C "$1" --strip-components=1
}
run() { # dir
    (cd "$1" && OMP_NUM_THREADS=1 VELA_SOLVER_SELECTION=exact VELA_NATURAL_DIC=1 "$BUILD/vela" > log.vela 2>&1) ||
        { echo "   vela failed:"; tail -n 5 "$1/log.vela"; return 1; }
}
compare() { # dir
    python3 - "$REF" "$1/$END" $FIELDS <<'PY'
import gzip, re, sys
ref, d, fields = sys.argv[1], sys.argv[2], sys.argv[3:]
tol = float(__import__("os").environ.get("TOL", "1e-9"))
def internal(s):
    i = s.index("internalField")
    m = re.search(r"nonuniform\s+List<\w+>\s*(\d+)\s*\(", s[i:])
    body = s[i + m.end():]
    vals = re.findall(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?", body[:body.index("\n)")])
    return [float(v) for v in vals]
ok = True
for f in fields:
    a = internal(gzip.open(f"{ref}/{f}.gz", "rt").read())
    b = internal(open(f"{d}/{f}").read())
    if len(a) != len(b):
        print(f"   {f}: size {len(b)} vs {len(a)}"); ok = False; continue
    m = max(abs(x) for x in a) or 1.0
    e = max(abs(x - y) for x, y in zip(a, b)) / m
    print(f"   {f}: rel {e:.2e}" + ("" if e <= tol else "  FAILED"))
    ok = ok and e <= tol
sys.exit(0 if ok else 1)
PY
}

FAILED=""
echo "== VelaCFD restarts OpenFOAM 14's planarContraction (CrankNicolson 0.9) at 0.0006, compared at 0.0012"
unpack "$WORK/vela"
if run "$WORK/vela" && compare "$WORK/vela"; then echo "   PASS"; else echo "   FAILED"; FAILED="$FAILED restart"; fi
for f in "CrankNicolson:ddt0(U)" "CrankNicolson:ddt0(sigma)" "CrankNicolson:ddtCorrDdt0(U)" "CrankNicolson:ddtCorrDdt0(phi)"; do
    [ -f "$WORK/vela/0.0012/$f" ] || { echo "   VelaCFD did not write $f"; FAILED="$FAILED names"; }
done

echo "-- control: the restart without the CrankNicolson:* files (must FAIL)"
unpack "$WORK/control"
rm -f "$WORK/control/0.0006/CrankNicolson:"*
if ! run "$WORK/control"; then
    FAILED="$FAILED control"
elif compare "$WORK/control" > "$WORK/control.log" 2>&1; then
    echo "   control: the comparison passed without the scheme's state"; FAILED="$FAILED control"
else
    echo "   control: FAILED as it must"
fi

REF="$HERE/data/of14CapillaryRestart"
FIELDS="U p_rgh alpha.water"
END=6e-05
echo "== VelaCFD restarts OpenFOAM 14's capillaryRise at 3e-05 (contactAngle { type constant; } as OpenFOAM 14 wrote it), compared at 6e-05"
unpack "$WORK/cap"
grep -q "type            constant;" "$WORK/cap/3e-05/alpha.water" || { echo "   the stored case lost its contactAngle sub-dictionary"; FAILED="$FAILED capdata"; }
if run "$WORK/cap" && compare "$WORK/cap"; then echo "   PASS"; else echo "   FAILED"; FAILED="$FAILED capillary"; fi

echo "-- control: theta0 60 in the written contactAngle sub-dictionary (must FAIL)"
unpack "$WORK/capControl"
sed -i 's/theta0          45;/theta0          60;/' "$WORK/capControl/3e-05/alpha.water"
if ! run "$WORK/capControl"; then
    FAILED="$FAILED capControl"
elif compare "$WORK/capControl" > "$WORK/capControl.log" 2>&1; then
    echo "   control: the comparison passed with another contact angle"; FAILED="$FAILED capControl"
else
    echo "   control: FAILED as it must"
fi

# OpenFOAM 14's capillaryRise as OpenFOAM 14 wrote it at 0.2 s (the
# meniscus at the walls, where the stored contact-angle gradient puts the
# wall value near 1), one step. OpenFOAM's constructor evaluates the wall
# with the gradient as read, unlimited, and the first contact-angle
# correction's gradient limit measures from that value; VelaCFD limited the
# read gradient already (alpha.water 1e-5, p_rgh 1e-4 off). The mesh is
# made by VelaCFD's blockMesh.
REF="$HERE/data/of14CapillaryLate"
FIELDS="U p_rgh alpha.water"
END=0.200012
echo "== VelaCFD restarts OpenFOAM 14's capillaryRise at 0.200003 (stored wall gradient at the meniscus), compared at $END"
unpack "$WORK/capLate"
(cd "$WORK/capLate" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "   blockMesh failed"; FAILED="$FAILED capLateMesh"; }
if run "$WORK/capLate" && compare "$WORK/capLate"; then echo "   PASS"; else echo "   FAILED"; FAILED="$FAILED capillaryLate"; fi

# Same stored case with 2 alpha sub-cycles, one step: OpenFOAM 13/14 keep
# the sub-cycles' time-weighted mean alpha flux (and write it); VelaCFD
# wrote the last sub-cycle's (2e-3 off on the faces at the walls).
echo "== OpenFOAM 14's capillaryRise, 2 alpha sub-cycles: the written alphaPhi.water is the sub-cycle mean"
REF="$HERE/data/of14CapillaryRestart"
unpack "$WORK/capSub"
REF="$HERE/data/of14CapillarySubcycle"
FIELDS="U alpha.water alphaPhi.water"
END=4e-05
sed -i "s/^endTime .*/endTime $END;/; s/^writeInterval .*/writeInterval 1;/" "$WORK/capSub/system/controlDict"
sed -i "s/nSubCycles      polynomial (0 4);/nSubCycles      2;/" "$WORK/capSub/system/fvSolution"
grep -q "nSubCycles      2;" "$WORK/capSub/system/fvSolution" || { echo "   could not set 2 sub-cycles"; FAILED="$FAILED capSubData"; }
if run "$WORK/capSub" && compare "$WORK/capSub"; then echo "   PASS"; else echo "   FAILED"; FAILED="$FAILED capSub"; fi
echo "-- control: 3 sub-cycles (must FAIL)"
cp -r "$WORK/capSub" "$WORK/capSubControl"
rm -rf "${WORK:?}/capSubControl/$END"
sed -i "s/nSubCycles      2;/nSubCycles      3;/" "$WORK/capSubControl/system/fvSolution"
if ! run "$WORK/capSubControl"; then
    FAILED="$FAILED capSubControl"
elif compare "$WORK/capSubControl" > "$WORK/capSubControl.log" 2>&1; then
    echo "   control: the comparison passed with 3 sub-cycles"; FAILED="$FAILED capSubControl"
else
    echo "   control: FAILED as it must"
fi

# restartCase <name> <end> <tol> <fields> <control description> <control command on $1> [control env NAME=value]
restartCase() {
    local name=$1 end=$2 tol=$3 fields=$4 what=$5 ctl=$6 cenv=${7:-}
    REF="$HERE/data/$name"
    FIELDS=$fields
    END=$end
    echo "== VelaCFD restarts OpenFOAM ${VER:-14}'s $name, compared at $end"
    unpack "$WORK/$name"
    if run "$WORK/$name" && TOL=$tol compare "$WORK/$name"; then echo "   PASS"; else echo "   FAILED"; FAILED="$FAILED $name"; fi
    echo "-- control: $what (must FAIL)"
    unpack "$WORK/${name}Control"
    (cd "$WORK/${name}Control" && eval "$ctl")
    if ! ( if [ -n "$cenv" ]; then export "${cenv?}"; fi; run "$WORK/${name}Control" ); then
        FAILED="$FAILED ${name}Control"
    elif TOL=$tol compare "$WORK/${name}Control" > "$WORK/${name}Control.log" 2>&1; then
        echo "   control: the comparison passed"; FAILED="$FAILED ${name}Control"
    else
        echo "   control: FAILED as it must"
    fi
}
VER=13 restartCase of13DahlRestart 0.6 1e-9 "U p_rgh alpha.sludge" "no Udm" 'rm -f 0.3/Udm'
restartCase of14HotRoomRestart 12 1e-4 "U p_rgh T k epsilon" "no U_0" 'rm -f 6/U_0'
VER=13 restartCase of13FlameChemRestart 6e-06 1e-9 "U p T CH4 O2" "no species _0 files" 'rm -f 3e-06/CH4_0 3e-06/CO2_0 3e-06/H2O_0 3e-06/O2_0'
VER=13 restartCase of13Xi1DRestart 4e-05 1e-5 "U p Tu b" "no b_0" 'rm -f 3e-05/b_0'
restartCase of14DamBreakRestart 0.006 1e-9 "U p_rgh alpha.water" "no CrankNicolson:ddt0(rho,U)" 'rm -f "0.003/CrankNicolson:ddt0(rho,U)"'
restartCase of14XiRestart 4e-05 1e-9 "U p T.b T.u b" "beginTime 3e-05 (not a restart)" 'sed -i "s/^beginTime .*/beginTime       3e-05;/" 3e-05/uniform/time'
restartCase of14XiOuterRestart 4e-05 1e-9 "U p T.b T.u b" "no rho file" 'rm -f 3e-05/rho'
VER=13 restartCase of13CavityCnRestart 0.03 1e-9 "U p k epsilon" "no CrankNicolson:* files" 'rm -f 0.015/CrankNicolson:*'
VER=13 restartCase of13FanJumpRestart 0.01 1e-8 "U p k epsilon" "fan jump 0 in the restart file" 'sed -i "s/jump            uniform 100;/jump            uniform 0;/" 0.005/p'
VER=13 restartCase of13ScalarTransportRestart 0.02 1e-9 "U p s" "ddt(s) Euler in both steps" 'sed -i "s/default         backward;/default         backward;\\n    ddt(s)          Euler;/" system/fvSchemes'
VER=13 restartCase of13HotRoomCn 6 1e-9 "U p_rgh T k epsilon" "v1912's Crank-Nicolson rules" 'true' VELA_FOUNDATION_CN_V1912=1
VER=13 restartCase of13PlateHoleRestart 6 1e-9 "D sigma" "pressure value 1e5 on the right patch" "sed -i '0,/            value           0;/s//            value           100000;/' 3/D"

# OpenFOAM 13's capillaryRise with CrankNicolson 0.9, from 0 to 3e-05: its
# nSubCycles polynomial (0 4) gives no sub-cycles, which OpenFOAM 13 checks
# against CrankNicolson only when it evaluates it, at each step (VelaCFD
# refused the case at start-up). Control: nSubCycles 2 must be refused.
REF="$HERE/data/of13CapillaryCn"; FIELDS="U p_rgh alpha.water"; END=3e-05
echo "== VelaCFD runs OpenFOAM 13's capillaryRise with CrankNicolson, compared at $END"
unpack "$WORK/of13CapillaryCn"
if run "$WORK/of13CapillaryCn" && compare "$WORK/of13CapillaryCn"; then echo "   PASS"; else echo "   FAILED"; FAILED="$FAILED of13CapillaryCn"; fi
echo "-- control: nSubCycles 2 (must be refused)"
unpack "$WORK/of13CapillaryCnControl"
sed -i 's/nSubCycles *polynomial (0 4);/nSubCycles 2;/' "$WORK/of13CapillaryCnControl/system/fvSolution"
if run "$WORK/of13CapillaryCnControl" > /dev/null 2>&1; then
    echo "   control: VelaCFD ran it"; FAILED="$FAILED of13CapillaryCnControl"
elif grep -q 'sub-cycling is not supported with the CrankNicolson' "$WORK/of13CapillaryCnControl/log.vela"; then
    echo "   control: refused as it must"
else
    echo "   control: failed for another reason"; tail -n 3 "$WORK/of13CapillaryCnControl/log.vela"; FAILED="$FAILED of13CapillaryCnControl"
fi

if [ -n "$FAILED" ]; then echo "== OpenFOAM 14 restart validation: FAILED:$FAILED"; exit 1; fi
echo "== OpenFOAM 14 restart validation: PASS"
