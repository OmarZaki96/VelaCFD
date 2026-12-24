#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the OpenFOAM v2412 forms of injectedParticleInjection
# and injectedParticleDistributionInjection (sprayFoam) against stored
# v2412 results, on the tutorials
# multiphase/interFoam/laminar/vofToLagrangian/lagrangian{Particle,
# Distribution}Injection (copied from the v1912 tutorials at run time: the
# v2412 copies differ only in white space; the controlDict banner says
# v2412).
#
# v2412 rules checked:
# - a particle's volume is pi/6 d^3 (v1912 pi/16), in both injectors: the
#   average parcel mass and the injected mass follow it;
# - a `positions` entry with cell -1 (extractEulerianParticles writes its
#   positions without cells) is located by searching the mesh.
#
# Each case gets a synthetic injectedParticle cloud in the `positions` form
# with every cell -1 (the particle gate's 14 particles, the distribution
# gate's 25). Changes to the tutorials, as in those gates: mesh 12^3 cells,
# fixed steps of 1e-4 s to 4 ms, solvers converged to 1e-14, ASCII output
# with 17 digits (and resampleSize 37, minParticlesPerParcel 1e-4 for the
# distribution case).
#
# Compared at 4 ms: every parcel by origId to 1e-8, the carrier fields to
# 1e-9 and the injector log lines.
#
# Must-fail control: the distribution case with a v1912 banner (pi/16).
#
# Usage: tests/lagrangian/injected_particle_v2412_validation.sh <build-dir> [work-dir]
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored results.

set -eo pipefail
trap 'echo "injected_particle_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
SOLVERS=$(cd "$HERE/../solvers" && pwd)
BUILD=$(cd "${1:?usage: injected_particle_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/injectedParticleV2412.tar.gz"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact
CLOUD=sprayCloud
CFIELDS="positions,U,d,T,nParticle,Cp,rho,mass0,d0,age,injector"
FIELDS="U T p rho H2O N2"
END=0.004

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/interFoam/laminar/vofToLagrangian/lagrangianDistributionInjection" ]; then
        TUT=$d/multiphase/interFoam/laminar/vofToLagrangian
        break
    fi
done
[ -n "$TUT" ] || { echo "the vofToLagrangian tutorials were not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== tutorials: $TUT, work dir: $WORK"

mk() {  # mk <dir> <particle|distribution> <banner version>
    local d="$1" tut
    [ "$2" = particle ] && tut=lagrangianParticleInjection || tut=lagrangianDistributionInjection
    rm -rf "${d:?}"
    cp -r "$TUT/$tut" "$d"
    chmod -R u+w "$d"
    find "$d" -name '*.gz' -exec gunzip -f {} +
    rm -rf "${d:?}/0" "${d:?}"/log.*
    cp -r "$d/0.orig" "$d/0"
    python3 - "$d" "$2" "$3" "$END" <<'PY'
import os, re, sys
d, kind, ver, end = sys.argv[1:5]
def sub(p, pat, rep, flags=0):
    s = open(p).read()
    s2, n = re.subn(pat, rep, s, flags=flags)
    assert n, (p, pat)
    open(p, "w").write(s2)
p = d + "/system/blockMeshDict"
sub(p, r"\(40 40 40\)", "(12 12 12)")
p = d + "/system/controlDict"
s = open(p).read()
s = "/*  Version:  %s  */\n" % ver + s[s.index("FoamFile"):]
for k, v in (("startFrom", "startTime"), ("endTime", end), ("writeControl", "timeStep"), ("writeInterval", "40"),
             ("adjustTimeStep", "no"), ("writeFormat", "ascii"), ("writePrecision", "17")):
    s, n = re.subn(r"\n%s\s+[^;]*;" % k, "\n%s %s;" % (k, v), s)
    assert n, k
open(p, "w").write(s)
p = d + "/system/fvSolution"
s = open(p).read()
tight = "tolerance 1e-14; relTol 0; maxIter 5000;"
cg = "{ solver PCG; preconditioner DIC; %s }" % tight
bi = "{ solver PBiCGStab; preconditioner DILU; %s }" % tight
s = s[:s.index("solvers")] + "solvers\n{\n" + "".join(
    "    %s %s\n" % (k, v) for k, v in (
        ('"(rho|p)(Final)?"', cg), ('"(U|k|epsilon|Yi|O2|N2|H2O|h)(Final)?"', bi))) + "}\n" + \
    s[s.index("PIMPLE"):]
open(p, "w").write(s)
p = d + "/constant/sprayCloudProperties"
if kind == "distribution":
    sub(p, r"resampleSize\s+100;", "resampleSize 37; minParticlesPerParcel 1e-4;")

t = d + "/0"
ld = os.path.join(t, "lagrangian", "eulerianParticleCloud")
ud = os.path.join(t, "uniform", "lagrangian", "eulerianParticleCloud")
os.makedirs(ld, exist_ok=True)
os.makedirs(ud, exist_ok=True)
def header(cls, obj, loc):
    return ("FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       %s;\n"
            "    location    \"%s\";\n    object      %s;\n}\n\n" % (cls, loc, obj))
if kind == "particle":
    n = 14
    tags = [k % 3 for k in range(n)]
    soi = [0.0102 + 0.0002 * (k // 2 if k < 4 else k - 2) for k in range(n)]
    soi[-1] = soi[-2] + 0.0003
    pos = [(0.004 + 0.0031 * k, 0.006 + 0.0023 * ((3 * k) % 7), 0.01 + 0.0017 * ((5 * k) % 9)) for k in range(n)]
    dd = [2e-4 + 4.3e-5 * ((7 * k) % 11) for k in range(n)]
    order = [3, 0, 7, 1, 12, 5, 9, 2, 13, 4, 11, 6, 10, 8]
else:
    tags = [0] * 9 + [1] * 7 + [2] * 6 + [3] + [4] * 2
    n = len(tags)
    t0 = {0: 0.0102, 1: 0.0108, 2: 0.0111, 3: 0.0104, 4: 0.0106}
    soi, seen = [], {}
    for k, g in enumerate(tags):
        i = seen.get(g, 0)
        seen[g] = i + 1
        soi.append(t0[g] if g == 4 else t0[g] + 0.00023 * i + 0.00001 * ((3 * k) % 5))
    pos = [(0.004 + 0.0017 * k, 0.006 + 0.0023 * ((3 * k) % 7), 0.01 + 0.0017 * ((5 * k) % 9)) for k in range(n)]
    dd = [2.07e-4 + 4.3e-5 * ((7 * k) % 11) + 1.1e-5 * tags[k] for k in range(n)]
    order = [(7 * k + 3) % n for k in range(n)]
U = [(0.1 * ((k % 3) - 1), -1.5 - 0.07 * k, 0.05 * ((k % 4) - 1.5)) for k in range(n)]
def write(name, cls, items):
    with open(os.path.join(ld, name), "w") as f:
        f.write(header(cls, name, "0/lagrangian/eulerianParticleCloud"))
        f.write("%d\n(\n%s\n)\n" % (len(items), "\n".join(items)))
# cell -1: located by search, as extractEulerianParticles output is
write("positions", "Cloud<injectedParticle>", ["(%.17g %.17g %.17g) -1" % pos[k] for k in order])
write("soi", "scalarField", ["%.17g" % soi[k] for k in order])
write("d", "scalarField", ["%.17g" % dd[k] for k in order])
write("U", "vectorField", ["(%.17g %.17g %.17g)" % U[k] for k in order])
write("tag", "labelField", ["%d" % tags[k] for k in order])
write("origProcId", "labelField", ["0"] * n)
write("origId", "labelField", ["%d" % i for i in range(n)])
with open(os.path.join(ud, "cloudProperties"), "w") as f:
    f.write(header("dictionary", "cloudProperties", "0/uniform/lagrangian/eulerianParticleCloud"))
    f.write("processor0\n{\n    particleCount   %d;\n}\n" % (n + 6))
PY
    (cd "$d" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed ($d)"; tail "$d/log.blockMesh"; exit 1; }
}

loglines() { grep -E "Average parcel mass|Read .* particles|Set mass to inject" "$1" | sed 's/^ *//' || true; }

extract() {  # extract <case dir> <out dir>
    mkdir -p "$2/$END/lagrangian/$CLOUD"
    for f in $FIELDS; do cp "$1/$END/$f" "$2/$END/"; done
    for f in ${CFIELDS//,/ } origId origProcId; do cp "$1/$END/lagrangian/$CLOUD/$f" "$2/$END/lagrangian/$CLOUD/"; done
    loglines "$1/log.run" > "$2/injector.log"
}

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    command -v sprayFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    rm -rf "${WORK:?}/ref"
    for c in particle distribution; do
        mk "$WORK/of_$c" "$c" v2412
        (cd "$WORK/of_$c" && sprayFoam > log.run 2>&1) || { echo "OpenFOAM failed ($c)"; tail "$WORK/of_$c/log.run"; exit 1; }
        extract "$WORK/of_$c" "$WORK/ref/$c"
    done
    tar -C "$WORK/ref" -czf "$REF" particle distribution
    echo "== reference written: $REF"
    exit 0
fi

[ -f "$REF" ] || { echo "missing reference $REF"; exit 1; }
rm -rf "${WORK:?}/ref"
mkdir -p "$WORK/ref"
tar -C "$WORK/ref" -xzf "$REF"

fail=0
run() {  # run <case dir> <kind> <banner>
    mk "$1" "$2" "$3"
    (cd "$1" && "$BUILD/vela" -strict > log.run 2>&1) || { echo "vela failed ($1)"; tail -20 "$1/log.run"; exit 1; }
}
for c in particle distribution; do
    v="$WORK/vela_$c"
    run "$v" "$c" v2412
    echo "-- $c: $END s"
    python3 "$HERE/compare_cloud.py" "$WORK/ref/$c/$END/lagrangian/$CLOUD" "$v/$END/lagrangian/$CLOUD" 1e-8 "$CFIELDS" || fail=1
    # shellcheck disable=SC2086
    python3 "$SOLVERS/compare_fields.py" "$v/$END" "$WORK/ref/$c/$END" 1e-9 $FIELDS || fail=1
    if [ -s "$WORK/ref/$c/injector.log" ] && diff "$WORK/ref/$c/injector.log" <(loglines "$v/log.run") > /dev/null; then
        echo "  injector log lines: identical ($(tr '\n' ';' < "$WORK/ref/$c/injector.log"))"
    else
        echo "  injector log lines: DIFFER"
        diff "$WORK/ref/$c/injector.log" <(loglines "$v/log.run") || true
        fail=1
    fi
done

ctl="$WORK/vela_control"
run "$ctl" distribution v1912
if python3 "$HERE/compare_cloud.py" "$WORK/ref/distribution/$END/lagrangian/$CLOUD" "$ctl/$END/lagrangian/$CLOUD" 1e-8 "$CFIELDS" \
    > "$ctl/compare.txt" 2>&1; then
    echo "  must-fail control (v1912 banner, pi/16 volumes): PASSED the comparison, so the gate cannot see the change"
    fail=1
else
    echo "  must-fail control (v1912 banner, pi/16 volumes): detected (as required)"
fi

if [ "$fail" -ne 0 ]; then
    echo "v2412 injected-particle injection validation: FAILED"
    exit 1
fi
echo "v2412 injected-particle injection validation: PASSED"
