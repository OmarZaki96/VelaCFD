#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of injectedParticleDistributionInjection (sprayFoam):
# VelaCFD (the `vela` command) against a real OpenFOAM installation on the
# tutorial multiphase/interFoam/laminar/vofToLagrangian/
# lagrangianDistributionInjection (copied at run time): the particles of an
# injectedParticle cloud (extractEulerianParticles output) grouped by tag
# into injectors, each injecting parcels at its mean volume flow rate
# between its first and last particle, at resampled positions/velocities,
# with diameters from a binned (general) distribution of its particles.
#
# The tutorial takes its cloud from a 420,000-cell interFoam run; the gate
# writes a 25-particle cloud instead (pre-v1706 `positions` form): three
# tags kept, one tag with a single particle and one with two particles at
# the same time (both dropped, as v1912 does).
#
# Changes to the tutorial (the same in both codes): the mesh coarsened
# 40^3 -> 12^3 cells, fixed time steps of 1e-4 s to 4 ms (written at 2 and
# 4 ms), every linear solver converged to 1e-14, ASCII output with 17
# digits, resampleSize 37, minParticlesPerParcel 1e-4 (the synthetic
# cloud's parcels hold fewer than one particle).
#
# Compared: every parcel by origId to 1e-8, the carrier fields to 1e-9, the
# injector log lines, the per-step cloud summary and the injector state
# written with the cloud. A restart from 2 ms must stop in both codes: v1912
# cannot read back the size distributions it writes; VelaCFD refuses it.
#
# Must-fail control: positionOffset y + 1e-4 in the VelaCFD copy.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/lagrangian/injected_particle_distribution_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: injected_particle_distribution_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v sprayFoam >/dev/null || { echo "OpenFOAM is not sourced (sprayFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/compare_cloud.py"
FIELDS_CMP="$HERE/../solvers/compare_fields.py"
CLOUD=sprayCloud
FIELDS="positions,U,d,T,nParticle,Cp,rho,mass0,sigma,mu,d0,YH2O(l),age,ms,liquidCore,KHindex,y,yDot,tc,injector,user"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/interFoam/laminar/vofToLagrangian/lagrangianDistributionInjection" ]; then
        TUT=$d
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/multiphase/interFoam/laminar/vofToLagrangian/lagrangianDistributionInjection"
echo "== OpenFOAM: $(command -v sprayFoam), tutorial: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
c="$WORK/distributionInjection"
rm -rf "${c:?}"
cp -r "$TUT" "$c"
chmod -R u+w "$c"
find "$c" -name '*.gz' -exec gunzip -f {} +
rm -rf "${c:?}/0"
cp -r "$c/0.orig" "$c/0"
sed -i 's/(40 40 40)/(12 12 12)/' "$c/system/blockMeshDict"
cd_=$c/system/controlDict
fd -entry startFrom -set startTime "$cd_"
fd -entry endTime -set 4e-3 "$cd_"
fd -entry writeControl -set timeStep "$cd_"
fd -entry writeInterval -set 20 "$cd_"
fd -entry adjustTimeStep -set no "$cd_"
fd -entry writeFormat -set ascii "$cd_"
fd -entry writePrecision -set 17 "$cd_"
fv=$c/system/fvSolution
tight="tolerance 1e-14; relTol 0; maxIter 5000;"
fd -entry solvers/rho -set "{ solver PCG; preconditioner DIC; $tight }" "$fv"
fd -entry solvers/rhoFinal -set "{ solver PCG; preconditioner DIC; $tight }" "$fv"
fd -entry solvers/p -set "{ solver PCG; preconditioner DIC; $tight }" "$fv"
fd -entry solvers/pFinal -set "{ solver PCG; preconditioner DIC; $tight }" "$fv"
fd -entry 'solvers/"(U|k|epsilon)"' -set "{ solver PBiCGStab; preconditioner DILU; $tight }" "$fv"
fd -entry 'solvers/"(U|k|epsilon)Final"' -set "{ solver PBiCGStab; preconditioner DILU; $tight }" "$fv"
fd -entry 'solvers/"(Yi|O2|N2|H2O)"' -set "{ solver PBiCGStab; preconditioner DILU; $tight }" "$fv"
fd -entry solvers/h -set "{ solver PBiCGStab; preconditioner DILU; $tight }" "$fv"
fd -entry solvers/hFinal -set "{ solver PBiCGStab; preconditioner DILU; $tight }" "$fv"
(cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; exit 1; }
fd -entry subModels/injectionModels/model1/resampleSize -set 37 "$c/constant/${CLOUD}Properties"
fd -entry subModels/injectionModels/model1/minParticlesPerParcel -add 1e-4 "$c/constant/${CLOUD}Properties"

# The injectedParticle cloud (positions form: position and a cell,
# located from that cell's centre: cell 0 here).
python3 - "$c/0" <<'PY'
import os, sys
t = sys.argv[1]
ld = os.path.join(t, "lagrangian", "eulerianParticleCloud")
ud = os.path.join(t, "uniform", "lagrangian", "eulerianParticleCloud")
os.makedirs(ld, exist_ok=True)
os.makedirs(ud, exist_ok=True)
def header(cls, obj, loc):
    return ("FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       %s;\n"
            "    location    \"%s\";\n    object      %s;\n}\n\n" % (cls, loc, obj))
# Tags 0-2: injectors (kept); tag 3: one particle, tag 4: two at the same
# time (dropped: no flow rate). Diameters avoid multiples of binWidth.
tags = [0] * 9 + [1] * 7 + [2] * 6 + [3] + [4] * 2
n = len(tags)
t0 = {0: 0.0102, 1: 0.0108, 2: 0.0111, 3: 0.0104, 4: 0.0106}
soi, seen = [], {}
for k, g in enumerate(tags):
    i = seen.get(g, 0)
    seen[g] = i + 1
    soi.append(t0[g] if g == 4 else t0[g] + 0.00023 * i + 0.00001 * ((3 * k) % 5))
pos = [(0.004 + 0.0017 * k, 0.006 + 0.0023 * ((3 * k) % 7), 0.01 + 0.0017 * ((5 * k) % 9)) for k in range(n)]
d = [2.07e-4 + 4.3e-5 * ((7 * k) % 11) + 1.1e-5 * tags[k] for k in range(n)]
U = [(0.1 * ((k % 3) - 1), -1.5 - 0.07 * k, 0.05 * ((k % 4) - 1.5)) for k in range(n)]
order = [(7 * k + 3) % n for k in range(n)]  # file order differs from tag/time order
def write(name, cls, items):
    with open(os.path.join(ld, name), "w") as f:
        f.write(header(cls, name, "0/lagrangian/eulerianParticleCloud"))
        f.write("%d\n(\n%s\n)\n" % (len(items), "\n".join(items)))
write("positions", "Cloud<injectedParticle>",
      ["(%.17g %.17g %.17g) 0" % p for p in (pos[k] for k in order)])
write("soi", "scalarField", ["%.17g" % soi[k] for k in order])
write("d", "scalarField", ["%.17g" % d[k] for k in order])
write("U", "vectorField", ["(%.17g %.17g %.17g)" % U[k] for k in order])
write("tag", "labelField", ["%d" % tags[k] for k in order])
write("origProcId", "labelField", ["0"] * n)
write("origId", "labelField", ["%d" % i for i in range(n)])
with open(os.path.join(ud, "cloudProperties"), "w") as f:
    f.write(header("dictionary", "cloudProperties", "0/uniform/lagrangian/eulerianParticleCloud"))
    # particleCount: where the ids of the parcels injected from it start
    f.write("processor0\n{\n    particleCount   %d;\n}\n" % (n + 6))
PY

v="$WORK/distributionInjection_vela"
rm -rf "$v" "${v}_control"
cp -r "$c" "$v"
cp -r "$c" "${v}_control"
fd -entry subModels/injectionModels/model1/positionOffset -set "(-0.025 2.0001 -0.025)" \
    "${v}_control/constant/${CLOUD}Properties"

(cd "$c" && sprayFoam > log.of 2>&1) || { echo "sprayFoam failed"; tail "$c/log.of"; exit 1; }
fail=0
"$BUILD/vela" -strict -case "$v" > "$v/log.vela" 2>&1 || { echo "vela failed"; tail -20 "$v/log.vela"; exit 1; }

for t in 0.002 0.004; do
    echo "-- t = $t"
    python3 "$COMPARE" "$c/$t/lagrangian/$CLOUD" "$v/$t/lagrangian/$CLOUD" 1e-8 "$FIELDS" || fail=1
    python3 "$FIELDS_CMP" "$v/$t" "$c/$t" 1e-9 U T p rho H2O N2 || fail=1
done
a=$(grep -E "Average parcel mass|Read .* particles|Set mass to inject" "$c/log.of" | sed 's/^ *//' || true)
b=$(grep -E "Average parcel mass|Read .* particles|Set mass to inject" "$v/log.vela" | sed 's/^ *//' || true)
if [ -n "$a" ] && [ "$a" = "$b" ]; then
    echo "  injector log lines: identical ($(echo "$a" | tr '\n' ';'))"
else
    echo "  injector log lines: DIFFER"
    diff <(echo "$a") <(echo "$b") || true
    fail=1
fi
python3 - "$c/log.of" "$v/log.vela" <<'PY' || fail=1
import re, sys
def nums(p):
    out, on = [], False
    for line in open(p):
        if line.startswith("Cloud: "):
            on = True
        elif line.startswith(("ExecutionTime", "Timing", "diagonal", "DILU", "DIC", "PIMPLE", "Solving",
                              "Courant", "deltaT", "Time =", "T gas", "rho ")):
            on = False
        elif on and "=" in line:
            out.append((line.split("=")[0].strip(), [float(x) for x in re.findall(r"-?\d+\.?\d*(?:e[-+]?\d+)?", line.split("=", 1)[1])]))
    return out
a, b = nums(sys.argv[1]), nums(sys.argv[2])
if len(a) != len(b) or not a:
    sys.exit("  cloud summaries differ in length: %d vs %d lines" % (len(a), len(b)))
worst = 0.0
for (la, x), (lb, y) in zip(a, b):
    if la != lb or len(x) != len(y):
        sys.exit("  cloud summary lines differ: %s %s vs %s %s" % (la, x, lb, y))
    scale = max([abs(t) for t in x + y] + [1e-300])
    for u, w in zip(x, y):
        worst = max(worst, abs(u - w) / scale)
print("  cloud summary: %d lines, max relative difference %.3e" % (len(a), worst))
sys.exit(0 if worst <= 1e-8 else 1)
PY

# The injector state written with the cloud (InjectedParticleInjection::info).
blk() { sed -n '/^injectionModel/,/^}/p' "$1/0.004/uniform/lagrangian/$CLOUD/${CLOUD}OutputProperties"; }
if [ -n "$(blk "$c")" ] && [ "$(blk "$c")" = "$(blk "$v")" ]; then
    echo "  injectionModel state in ${CLOUD}OutputProperties: identical"
else
    echo "  injectionModel state in ${CLOUD}OutputProperties: DIFFERS"
    diff <(blk "$c") <(blk "$v") | head -20 || true
    fail=1
fi
# Restart from the 2 ms output: v1912 writes each size distribution as x
# and y lists but reads back a `distribution` entry, so its restart stops;
# VelaCFD refuses it with a clear message.
r="$WORK/distributionInjection_restart"
rm -rf "$r" "${r}_of"
mkdir -p "$r"
cp -r "$c/constant" "$c/system" "$c/0.002" "$r/"
fd -entry startFrom -set latestTime "$r/system/controlDict"
cp -r "$r" "${r}_of"
if (cd "${r}_of" && sprayFoam > log.of 2>&1); then
    echo "  restart: OpenFOAM ran (expected v1912 to stop reading its size distributions); compare by hand"
    fail=1
elif grep -q "Entry 'distribution' not found" "${r}_of/log.of"; then
    echo "  restart: OpenFOAM v1912 stops (cannot read its own distributions), as expected"
else
    echo "  restart: OpenFOAM failed for another reason"
    tail "${r}_of/log.of"
    fail=1
fi
if "$BUILD/vela" -strict -case "$r" > "$r/log.vela" 2>&1; then
    echo "  restart: VelaCFD ran, expected a refusal"
    fail=1
elif grep -q "restarting injectedParticleDistributionInjection" "$r/log.vela"; then
    echo "  restart: VelaCFD refuses it"
else
    echo "  restart: VelaCFD failed for another reason"
    tail "$r/log.vela"
    fail=1
fi

"$BUILD/vela" -strict -case "${v}_control" > "${v}_control/log.vela" 2>&1 || { echo "control run failed"; exit 1; }
if python3 "$COMPARE" "$c/0.004/lagrangian/$CLOUD" "${v}_control/0.004/lagrangian/$CLOUD" 1e-8 "$FIELDS" \
    > "${v}_control/compare.txt" 2>&1; then
    echo "  must-fail control (positionOffset y + 1e-4): PASSED the comparison, so the gate cannot see the change"
    cat "${v}_control/compare.txt"
    fail=1
else
    echo "  must-fail control (positionOffset y + 1e-4): detected (as required)"
fi

if [ "$fail" -ne 0 ]; then
    echo "injectedParticleDistributionInjection validation: FAILED"
    exit 1
fi
echo "injectedParticleDistributionInjection validation: PASSED"
