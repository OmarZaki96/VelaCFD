#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the surface film region (vela/solvers/surface_film.hpp):
# VelaCFD (the `vela` command) against a real OpenFOAM installation on the
# rivuletPanel tutorial of reactingParcelFoam: water enters a vertical
# panel at its top edge (deltaf 1 mm, 0.075 m/s) and runs down as a
# kinematicSingleLayer film (constant properties, laminar wall and surface
# shear, thermocapillary force and a contact angle force with normally
# distributed random angles), with the primary region not solved
# (solvePrimaryRegion no) and the cloud inactive. The mesh is made with
# OpenFOAM's blockMesh, topoSet and extrudeToRegionMesh, as the tutorial's
# Allrun.pre does; the fieldExtents function object is removed.
#
#   rivulet   0 -> 0.005 s (adjustable time step from the film Courant
#             number), written at 0.0025 and 0.005: the film fields Uf,
#             deltaf, phi, alpha, contactAngle:contactForce, rhof, muf,
#             sigmaf to 1e-6 of their largest value, the primary fields
#             unchanged, the same time steps, and the film summary (current
#             mass, velocity and thickness ranges, coverage) of every step
#             to 1e-6
#   restart   0.0025 -> 0.005 s from OpenFOAM's own 0.0025 output, compared
#             the same way
#   thermo    the same panel with a thermoSingleLayer film (liquid water
#             properties, constant heat transfer coefficients to the gas
#             and the wall) entering at 330 K over 300 K gas: also Tf, Cp,
#             kappa and the film temperature summary
#   thermoRestart  0.0025 -> 0.005 s of thermo from OpenFOAM's output
#   evap      thermo with film evaporation (phaseChangeModel
#             standardPhaseChange) at 350 K, the gas solved
#             (solvePrimaryRegion yes, the gas closed except at its outlet,
#             every linear solver to 1e-14), 0 -> 0.01 s: also the gas
#             fields (with H2O and O2) to 1e-6, the phase change and
#             transferred masses of the summary and of the film's
#             OutputProperties
#   evapRestart  0.005 -> 0.01 s of evap from OpenFOAM's output
#   wallFn    evap with RAS kEpsilon in the gas and the film wall functions
#             nutkFilmWallFunction / alphatFilmWallFunction on the film
#             patch: also k, epsilon, nut, alphat and the wall nut and
#             alphat of the film patch to 1e-6
#
# Agreement is ~1e-8: the codes differ in round-off only (the linear
# solver's multicolour Gauss-Seidel sweep), which cells at the contact line
# with nearly cancelling face fluxes amplify (a thickness of 1e-10 m can
# differ by 1e-4 of itself), slowly growing with time (~2e-6 at 0.02 s).
#
# Must-fail controls: the comparison of `rivulet` is repeated with the
# contact force coefficient Ccf changed by 0.1% (1 -> 1.001) and with the
# film viscosity mu0 (the wall shear) by 0.1% (1e-3 -> 1.001e-3) in the
# VelaCFD copy; both comparisons must FAIL. (The surface shear of the
# laminar model, Cf rho_primary |Up - U|, is ~1e-5 of the wall shear here:
# a 1% change of Cf moves the film by 1e-8 only.) A third control changes
# the thermo film's gas-side heat transfer coefficient by 0.1% (100 ->
# 100.1), a fourth the evaporation length L of evap (1 -> 1.001), and two
# more the film wall functions' B of nut (5.5 -> 5.5055) and Prt of alphat
# (0.85 -> 0.85085) in wallFn.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/film/film_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: film_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v reactingParcelFoam >/dev/null || { echo "OpenFOAM is not sourced (reactingParcelFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
FIELDS="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/lagrangian/reactingParcelFoam/rivuletPanel" ]; then
        TUT=$d
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v reactingParcelFoam), tutorials: $TUT, work dir: $WORK"

# edit <file> <python expression on s>: rewrites a file with a substitution.
edit() {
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
setControl() {  # case startTime endTime writeInterval
    edit "$1/system/controlDict" "re.sub(r'\nstartTime\s+[^;]*;', '\nstartTime $2;', s)"
    edit "$1/system/controlDict" "re.sub(r'\nendTime\s+[^;]*;', '\nendTime $3;', s)"
    edit "$1/system/controlDict" "re.sub(r'\nwriteInterval\s+[^;]*;', '\nwriteInterval $4;', s)"
    edit "$1/system/controlDict" "re.sub(r'\nwritePrecision\s+[^;]*;', '\nwritePrecision 17;', s)"
    edit "$1/system/controlDict" "re.sub(r'\nstartFrom\s+[^;]*;', '\nstartFrom startTime;', s)"
}

fail=0
runOF() {
    (cd "$1" && reactingParcelFoam > log.of 2>&1) || { echo "OpenFOAM failed in $1"; tail "$1/log.of"; exit 1; }
}
runVela() {
    "$BUILD/vela" -case "$1" > "$1/log.vela" 2>&1 || { echo "vela failed in $1"; tail -20 "$1/log.vela"; exit 1; }
}
# Film summary numbers of every step (current mass, |U| and delta ranges,
# coverage), to a relative tolerance of the largest value of each.
compareSummary() {  # of-log vela-log tol
    python3 - "$1" "$2" "$3" <<'PY'
import re, sys
keys = ("current mass", "min/max(mag(U))", "min/max(delta)", "coverage", "min/mean/max(T)",
        "mass phase change", "vapourisation rate", "- patch:")
def read(p):
    out = {k: [] for k in keys}
    for line in open(p):
        for k in keys:
            if line.strip().startswith(k):
                f = re.split(r"[=,]", line)[1:] if k != "- patch:" else line.split(": ")[-1:]
                out[k].append([float(x) for x in f])
    return out
a, b, tol = read(sys.argv[1]), read(sys.argv[2]), float(sys.argv[3])
ok = True
for k in keys:
    if k in ("min/mean/max(T)", "mass phase change", "vapourisation rate") and not a[k] and not b[k]:
        continue  # kinematic film
    if len(a[k]) != len(b[k]) or not a[k]:
        print(f"  summary {k}: {len(a[k])} vs {len(b[k])} steps  FAILED")
        ok = False
        continue
    scale = max(max(abs(x) for x in r) for r in a[k]) or 1.0
    d = max(abs(x - y) for r, q in zip(a[k], b[k]) for x, y in zip(r, q))
    bad = d > tol * scale
    print(f"  summary {k}: max |diff| = {d:.3e} (scale {scale:.3e}, rel {d / scale:.2e}){'  FAILED' if bad else ''}")
    ok = ok and not bad
sys.exit(0 if ok else 1)
PY
}
# Time directories of both runs must be the same (the same time steps).
compareTimes() {  # of-case vela-case
    local ta tb d1 d2
    ta=$(cd "$1" && ls -d [0-9]* | sort -g | tr '\n' ' ')
    tb=$(cd "$2" && ls -d [0-9]* | sort -g | tr '\n' ' ')
    if [ "$ta" != "$tb" ]; then
        echo "  time directories differ: OpenFOAM [$ta] VelaCFD [$tb]  FAILED"
        return 1
    fi
    d1=$(grep -c "^deltaT = " "$1/log.of")
    d2=$(grep -c "^deltaT = " "$2/log.vela")
    [ "$d1" = "$d2" ] || { echo "  number of time steps differs: $d1 vs $d2  FAILED"; return 1; }
    paste <(grep "^deltaT = " "$1/log.of" | awk '{print $3}') <(grep "^deltaT = " "$2/log.vela" | awk '{print $3}') |
        awk '{ d = $1 - $2; if (d < 0) d = -d; if (d > 1e-12 * $1) { bad = 1 } } END { exit bad }' ||
        { echo "  time steps differ  FAILED"; return 1; }
    echo "  time steps: $d1, identical times"
}
compareCase() {  # of-case vela-case times...
    local a=$1 b=$2 ok=1 extra=""
    shift 2
    grep -q "^surfaceFilmModel *thermoSingleLayer" "$a/constant/surfaceFilmProperties" && extra="Tf Cp kappa"
    for t in "$@"; do
        # shellcheck disable=SC2086
        python3 "$FIELDS" "$b/$t/wallFilmRegion" "$a/$t/wallFilmRegion" 1e-6 \
            Uf deltaf phi alpha contactAngle:contactForce rhof muf sigmaf $extra || ok=0
        # shellcheck disable=SC2086
        python3 "$FIELDS" "$b/$t" "$a/$t" "${GAS_TOL:-1e-12}" U p p_rgh T rho ${GAS_EXTRA:-} || ok=0
        if [ -n "${PATCH_FIELDS:-}" ]; then
            # Values on the gas side of the film patch (wall functions).
            # shellcheck disable=SC2086
            python3 - "$a/$t" "$b/$t" $PATCH_FIELDS <<'PY' || ok=0
import re, sys
name = "region0_to_wallFilmRegion_wallFilmFaces"
def values(path):
    s = open(path).read()
    t = s[s.index(name, s.index("boundaryField")):]
    t = t[: t.index("}")]
    m = re.search(r"value\s+nonuniform\s+List<scalar>\s+(\d+)\s*\(([^)]*)\)", t)
    if m:
        return [float(x) for x in m.group(2).split()]
    return [float(re.search(r"value\s+uniform\s+([^;]+);", t).group(1))]
ok = True
for f in sys.argv[3:]:
    a, b = values(f"{sys.argv[1]}/{f}"), values(f"{sys.argv[2]}/{f}")
    scale = max(abs(x) for x in a) or 1.0
    d = max(abs(x - y) for x, y in zip(a, b)) if len(a) == len(b) else float("inf")
    bad = d > 1e-6 * scale
    print(f"  {f} on the film patch: max |diff| = {d:.3e} (scale {scale:.3e}, {sum(1 for x in a if x)} nonzero){'  FAILED' if bad else ''}")
    ok = ok and not bad
sys.exit(0 if ok else 1)
PY
        fi
        if [ -n "${GAS_EXTRA:-}" ]; then
            # The film's OutputProperties (phase change and transferred mass).
            python3 - "$a/$t" "$b/$t" <<'PY' || ok=0
import re, sys
f = "/uniform/regionModels/wallFilmRegion/wallFilmRegionOutputProperties"
num = lambda p: [float(x) for x in re.findall(r"(?<![\w.])-?\d+\.?\d*(?:e[-+]?\d+)?", open(p).read().split("*/", 1)[1].split("addedMassTotal", 1)[1])]
a, b = num(sys.argv[1] + f), num(sys.argv[2] + f)
bad = len(a) != len(b) or any(abs(x - y) > 1e-6 * max(abs(x), 1e-300) for x, y in zip(a, b))
print(f"  film OutputProperties: {a} vs {b}{'  FAILED' if bad else ''}")
sys.exit(1 if bad else 0)
PY
        fi
    done
    compareTimes "$a" "$b" || ok=0
    compareSummary "$a/log.of" "$b/log.vela" 1e-6 || ok=0
    [ $ok = 1 ]
}

# The tutorial's mesh (Allrun.pre) with OpenFOAM's utilities.
base="$WORK/rivuletPanel"
rm -rf "$base"
cp -r "$TUT/lagrangian/reactingParcelFoam/rivuletPanel" "$base"
chmod -R u+w "$base"
rm -rf "$base"/log.* "$base/0" "$base"/0.[0-9]*
cp -r "$base/0.orig" "$base/0"
(cd "$base" && blockMesh > log.blockMesh 2>&1 && topoSet -dict system/wallFilmRegion.topoSet > log.topoSet 2>&1 &&
    extrudeToRegionMesh -overwrite > log.extrude 2>&1) || { echo "mesh preparation failed"; exit 1; }
# No function objects (fieldExtents of the film region).
edit "$base/system/controlDict" "re.sub(r'\nfunctions\s*\{.*\}\s*\n', '\nfunctions\n{\n}\n', s, flags=re.S)"

mk() {  # name: copies the base case
    rm -rf "$WORK/$1"
    cp -r "$base" "$WORK/$1"
}
mk rivulet
setControl "$WORK/rivulet" 0 0.005 0.0025
runOF "$WORK/rivulet"
for c in rivulet ccf mu; do
    rm -rf "$WORK/${c}_vela"
    cp -r "$WORK/rivulet" "$WORK/${c}_vela"
    rm -rf "$WORK/${c}_vela"/0.0* "$WORK/${c}_vela/log.of"
done
edit "$WORK/ccf_vela/constant/surfaceFilmProperties" "re.sub(r'(\n\s*Ccf\s+)1;', r'\g<1>1.001;', s)"
edit "$WORK/mu_vela/constant/surfaceFilmProperties" "re.sub(r'(\n\s*mu0\s+)1e-3;', r'\g<1>1.001e-3;', s)"
for c in rivulet ccf mu; do runVela "$WORK/${c}_vela"; done
grep -q "^VelaCFD .* vela (reactingParcelFoam)" "$WORK/rivulet_vela/log.vela" ||
    { echo "vela did not run reactingParcelFoam"; fail=1; }
grep -q "^Evolving kinematicSingleLayer for region wallFilmRegion" "$WORK/rivulet_vela/log.vela" ||
    { echo "vela did not evolve the film"; fail=1; }

echo "== rivulet (0 -> 0.005 s)"
if compareCase "$WORK/rivulet" "$WORK/rivulet_vela" 0.0025 0.005; then echo "rivulet: PASS"; else
    echo "rivulet: FAIL"
    fail=1
fi

# Restart from OpenFOAM's 0.0025 output.
mk restart
rm -rf "$WORK/restart/0"
cp -r "$WORK/rivulet/0.0025" "$WORK/restart/"
setControl "$WORK/restart" 0.0025 0.005 0.0025
rm -rf "$WORK/restart_vela"
cp -r "$WORK/restart" "$WORK/restart_vela"
runOF "$WORK/restart"
runVela "$WORK/restart_vela"
echo "== restart (0.0025 -> 0.005 s)"
if compareCase "$WORK/restart" "$WORK/restart_vela" 0.005; then echo "restart: PASS"; else
    echo "restart: FAIL"
    fail=1
fi

# The thermo film: the same panel with thermoSingleLayer (liquid water
# properties, constant heat transfer coefficients 100 to the gas and 50 to
# the wall) and water entering at 330 K over the 300 K gas.
mk thermo
python3 - "$WORK/thermo" <<'PY'
import re, sys
c = sys.argv[1]
p = c + "/constant/surfaceFilmProperties"
s = open(p).read()
s = s[: s.index("surfaceFilmModel")] + """surfaceFilmModel thermoSingleLayer;

region          wallFilmRegion;

active          true;

thermoSingleLayerCoeffs
{
    filmThermoModel liquid;
    liquidCoeffs
    {
        useReferenceValues no;
        liquid      H2O;
    }

    filmViscosityModel liquid;

    deltaWet    1e-4;
    hydrophilic no;

    injectionModels ();

    phaseChangeModel none;

    radiationModel none;

    upperSurfaceModels
    {
        heatTransferModel constant;
        constantCoeffs
        {
            c0              100;
        }
    }

    lowerSurfaceModels
    {
        heatTransferModel constant;
        constantCoeffs
        {
            c0              50;
        }
    }

    turbulence      laminar;
    laminarCoeffs
    {
        Cf          0.001;
    }

    forces
    (
        thermocapillary
        distributionContactAngle
    );

    distributionContactAngleCoeffs
    {
        Ccf             1;

        distribution
        {
            type            normal;
            normalDistribution
            {
                minValue        50;
                maxValue        100;
                expectation     75;
                variance        100;
            }
        }

        zeroForcePatches ();
    }
}
"""
open(p, "w").write(s)
p = c + "/0/wallFilmRegion/Tf"
s = open(p).read()
s2 = re.sub(r"(inlet\s*\{\s*type\s+fixedValue;\s*value\s+uniform )300", r"\g<1>330", s)
assert s2 != s
open(p, "w").write(s2)
PY
setControl "$WORK/thermo" 0 0.005 0.0025
runOF "$WORK/thermo"
for c in thermo htc; do
    rm -rf "$WORK/${c}_vela"
    cp -r "$WORK/thermo" "$WORK/${c}_vela"
    rm -rf "$WORK/${c}_vela"/0.0* "$WORK/${c}_vela/log.of"
done
edit "$WORK/htc_vela/constant/surfaceFilmProperties" "s.replace('c0              100;', 'c0              100.1;')"
for c in thermo htc; do runVela "$WORK/${c}_vela"; done
grep -q "^Evolving thermoSingleLayer for region wallFilmRegion" "$WORK/thermo_vela/log.vela" ||
    { echo "vela did not evolve the thermo film"; fail=1; }
echo "== thermo (0 -> 0.005 s)"
if compareCase "$WORK/thermo" "$WORK/thermo_vela" 0.0025 0.005; then echo "thermo: PASS"; else
    echo "thermo: FAIL"
    fail=1
fi

# Restart of the thermo film from OpenFOAM's 0.0025 output (its written
# inlet temperature has drifted from 330 K: hs keeps the fixed value it had
# at the start, divided by the Cp of each step).
rm -rf "$WORK/thermoRestart"
cp -r "$WORK/thermo" "$WORK/thermoRestart"
rm -rf "$WORK/thermoRestart/0" "$WORK/thermoRestart/0.005" "$WORK/thermoRestart/log.of"
edit "$WORK/thermoRestart/system/controlDict" "re.sub(r'\nstartTime\s+[^;]*;', '\nstartTime 0.0025;', s)"
rm -rf "$WORK/thermoRestart_vela"
cp -r "$WORK/thermoRestart" "$WORK/thermoRestart_vela"
runOF "$WORK/thermoRestart"
runVela "$WORK/thermoRestart_vela"
echo "== thermoRestart (0.0025 -> 0.005 s)"
if compareCase "$WORK/thermoRestart" "$WORK/thermoRestart_vela" 0.005; then echo "thermoRestart: PASS"; else
    echo "thermoRestart: FAIL"
    fail=1
fi

# Film evaporation (standardPhaseChange): the thermo panel with the gas
# solved (solvePrimaryRegion yes, every linear solver to 1e-14 so that only
# round-off differs), water entering at 350 K, the gas closed except at the
# outlet; the vapour feeds the gas continuity, H2O and energy equations.
rm -rf "$WORK/evap"
cp -r "$WORK/thermo" "$WORK/evap"
rm -rf "$WORK/evap"/0.0* "$WORK/evap/log.of"
python3 - "$WORK/evap" <<'PY'
import re, sys
c = sys.argv[1]
def rewrite(p, f):
    s = open(p).read()
    s2 = f(s)
    assert s2 != s, p
    open(p, "w").write(s2)
def tight(s):
    s = re.sub(r"solver\s+GAMG;", "solver PCG; preconditioner DIC;", s)
    s = re.sub(r"solver\s+smoothSolver;", "solver PBiCGStab; preconditioner DILU;", s)
    s = re.sub(r"smoother\s+\w+;", "", s)
    s = re.sub(r"tolerance\s+[^;]+;", "tolerance 1e-14;", s)
    s = re.sub(r"relTol\s+[^;]+;", "relTol 0;", s)
    return re.sub(r"maxIter\s+[^;]+;", "maxIter 5000;", s)
rewrite(c + "/system/fvSolution", lambda s: tight(s).replace("solvePrimaryRegion no;", "solvePrimaryRegion yes;"))
rewrite(c + "/system/wallFilmRegion/fvSolution", tight)
rewrite(c + "/constant/surfaceFilmProperties", lambda s: s.replace("phaseChangeModel none;",
    "phaseChangeModel standardPhaseChange;\n\n    standardPhaseChangeCoeffs\n    {\n"
    "        deltaMin        1e-8;\n        L               1.0;\n        TbFactor        1.1;\n    }"))
rewrite(c + "/0/wallFilmRegion/Tf",
        lambda s: re.sub(r"(inlet\s*\{\s*type\s+fixedValue;\s*value\s+uniform )330", r"\g<1>350", s))
# The gas in a box open at the outlet only (the tutorial's gas, open on
# every side with fixedFluxPressure, free-falls: its velocity is solver
# noise), so that it moves with the vapour.
for pt in ("inlet", "sides"):
    rewrite(c + "/0/U", lambda s: re.sub(r"(\n\s*%s\s*\{)[^}]*\}" % pt,
                                         r"\1\n        type            noSlip;\n    }", s))
rewrite(c + "/0/p_rgh", lambda s: re.sub(r"(\n\s*outlet\s*\{)[^}]*\}",
        r"\1\n        type            fixedValue;\n        value           uniform 100000;\n    }", s))
PY
edit "$WORK/evap/system/controlDict" "re.sub(r'\\nendTime\\s+[^;]*;', '\\nendTime 0.01;', s)"
edit "$WORK/evap/system/controlDict" "re.sub(r'\\nwriteInterval\\s+[^;]*;', '\\nwriteInterval 0.005;', s)"
runOF "$WORK/evap"
for c in evap len; do
    rm -rf "$WORK/${c}_vela"
    cp -r "$WORK/evap" "$WORK/${c}_vela"
    rm -rf "$WORK/${c}_vela"/0.0* "$WORK/${c}_vela/log.of"
done
edit "$WORK/len_vela/constant/surfaceFilmProperties" "re.sub(r'(\n\s*L\s+)1.0;', r'\g<1>1.001;', s)"
for c in evap len; do runVela "$WORK/${c}_vela"; done
export GAS_TOL=1e-6 GAS_EXTRA="H2O O2"
echo "== evap (0 -> 0.01 s)"
if compareCase "$WORK/evap" "$WORK/evap_vela" 0.005 0.01; then echo "evap: PASS"; else
    echo "evap: FAIL"
    fail=1
fi
rm -rf "$WORK/evapRestart"
cp -r "$WORK/evap" "$WORK/evapRestart"
rm -rf "$WORK/evapRestart/0" "$WORK/evapRestart/0.01" "$WORK/evapRestart/log.of"
edit "$WORK/evapRestart/system/controlDict" "re.sub(r'\nstartTime\s+[^;]*;', '\nstartTime 0.005;', s)"
rm -rf "$WORK/evapRestart_vela"
cp -r "$WORK/evapRestart" "$WORK/evapRestart_vela"
runOF "$WORK/evapRestart"
runVela "$WORK/evapRestart_vela"
echo "== evapRestart (0.005 -> 0.01 s)"
if compareCase "$WORK/evapRestart" "$WORK/evapRestart_vela" 0.01; then echo "evapRestart: PASS"; else
    echo "evapRestart: FAIL"
    fail=1
fi
echo "== must-fail control: len"
if compareCase "$WORK/evap" "$WORK/len_vela" 0.005 0.01 > "$WORK/len.compare" 2>&1; then
    cat "$WORK/len.compare"
    echo "control len: the comparison passed (it must fail)  FAIL"
    fail=1
else
    grep FAILED "$WORK/len.compare" | head -5
    echo "control len: detected"
fi
unset GAS_TOL GAS_EXTRA

# The film wall functions: evap with the gas turbulent (RAS kEpsilon, k 1,
# epsilon 10), nutkFilmWallFunction and alphatFilmWallFunction on the film
# patch (blown log laws driven by the evaporated mass), kqRWallFunction and
# epsilonWallFunction there.
rm -rf "$WORK/wallFn"
cp -r "$WORK/evap" "$WORK/wallFn"
rm -rf "$WORK/wallFn"/0.0* "$WORK/wallFn/log.of"
python3 - "$WORK/wallFn" <<'PY'
import sys
c = sys.argv[1]
film = "region0_to_wallFilmRegion_wallFilmFaces"
def field(name, dims, val, bcs):
    s = ('FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       volScalarField;\n'
         f'    location    "0";\n    object      {name};\n}}\n\ndimensions      {dims};\n\n'
         f'internalField   uniform {val};\n\nboundaryField\n{{\n')
    for p, bc in zip(("inlet", "outlet", "sides", film), bcs):
        s += f"    {p}\n    {{\n{bc}    }}\n"
    open(f"{c}/0/{name}", "w").write(s + "}\n")
v = lambda t, x: f"        type            {t};\n        value           uniform {x};\n"
io = lambda x: f"        type            inletOutlet;\n        inletValue      uniform {x};\n        value           uniform {x};\n"
field("k", "[0 2 -2 0 0 0 0]", 1, [v("fixedValue", 1), io(1), v("fixedValue", 1), v("kqRWallFunction", 1)])
zg = "        type            zeroGradient;\n"
field("epsilon", "[0 2 -3 0 0 0 0]", 10, [zg, io(10), zg, v("epsilonWallFunction", 10)])
cv = v("calculated", 0)
field("nut", "[0 2 -1 0 0 0 0]", 0, [cv, cv, cv, v("nutkFilmWallFunction", 0)])
field("alphat", "[1 -1 -1 0 0 0 0]", 0, [cv, cv, cv, v("alphatFilmWallFunction", 0)])
p = c + "/constant/turbulenceProperties"
s = open(p).read()
s2 = s.replace("simulationType  laminar;", "simulationType  RAS;\n\nRAS\n{\n    RASModel        kEpsilon;\n"
               "    turbulence      on;\n    printCoeffs     on;\n}")
assert s2 != s
open(p, "w").write(s2)
p = c + "/system/fvSolution"
s = open(p).read()
s2 = s.replace('"(k|epsilon)"', '"(k|epsilon)(|Final)"')
assert s2 != s
open(p, "w").write(s2)
PY
runOF "$WORK/wallFn"
for c in wallFn filmB filmPrt; do
    rm -rf "$WORK/${c}_vela"
    cp -r "$WORK/wallFn" "$WORK/${c}_vela"
    rm -rf "$WORK/${c}_vela"/0.0* "$WORK/${c}_vela/log.of"
done
edit "$WORK/filmB_vela/0/nut" "s.replace('type            nutkFilmWallFunction;', 'type            nutkFilmWallFunction;\n        B               5.5055;')"
edit "$WORK/filmPrt_vela/0/alphat" "s.replace('type            alphatFilmWallFunction;', 'type            alphatFilmWallFunction;\n        Prt             0.85085;')"
for c in wallFn filmB filmPrt; do runVela "$WORK/${c}_vela"; done
export GAS_TOL=1e-6 GAS_EXTRA="H2O O2 k epsilon nut alphat" PATCH_FIELDS="nut alphat"
echo "== wallFn (0 -> 0.01 s)"
if compareCase "$WORK/wallFn" "$WORK/wallFn_vela" 0.005 0.01; then echo "wallFn: PASS"; else
    echo "wallFn: FAIL"
    fail=1
fi
for c in filmB filmPrt; do
    echo "== must-fail control: $c"
    if compareCase "$WORK/wallFn" "$WORK/${c}_vela" 0.005 0.01 > "$WORK/$c.compare" 2>&1; then
        cat "$WORK/$c.compare"
        echo "control $c: the comparison passed (it must fail)  FAIL"
        fail=1
    else
        grep FAILED "$WORK/$c.compare" | head -5
        echo "control $c: detected"
    fi
done
unset GAS_TOL GAS_EXTRA PATCH_FIELDS

for c in ccf mu htc; do
    echo "== must-fail control: $c"
    ref=rivulet
    [ $c = htc ] && ref=thermo
    if compareCase "$WORK/$ref" "$WORK/${c}_vela" 0.0025 0.005 > "$WORK/$c.compare" 2>&1; then
        cat "$WORK/$c.compare"
        echo "control $c: the comparison passed (it must fail)  FAIL"
        fail=1
    else
        grep FAILED "$WORK/$c.compare" | head -5
        echo "control $c: detected"
    fi
done

[ $fail = 0 ] && echo "film validation: PASS" || { echo "film validation: FAIL"; exit 1; }
