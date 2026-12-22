#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the parcel-film coupling (ThermoSurfaceFilm in
# KinematicCloud, SurfaceFilm::addSources) and of
# reactingMultiphaseLookupTableInjection: VelaCFD (the `vela` command)
# against a real OpenFOAM installation on the splashPanel tutorial of
# reactingParcelFoam: water drops fall on a horizontal panel covered by a
# thermoSingleLayer film (0.13 mm, thermocapillary force) and are absorbed,
# bounce or splash (splashBai: dry below deltaWet, wet above it). The mesh
# is made with OpenFOAM's blockMesh, topoSet, extrudeToRegionMesh and
# createPatch, as the tutorial's Allrun.pre does. Changes to the tutorial:
#
#   - three injector positions instead of one (randomise picks one per
#     parcel): the tutorial's sits on an edge between four cells, where the
#     face a drop hits is decided by round-off; these sit inside cells. (A
#     parcel takes the properties of injector parcelI*nInjectors/nParcels:
#     with one parcel per injection, always the first injector's, which
#     here has a tangential velocity so that the splash parcels' Cf term
#     counts.) The drops splash dry and wet and are absorbed
#   - every linear solver to 1e-14 (the primary region's smoothSolver and
#     GAMG become PBiCGStab and PCG) so that only round-off differs
#   - no cloud function objects (particleCollector)
#
#   splash    0 -> 0.1 s (adjustable time step), written at 0.05 and 0.1:
#             the same time steps; the cloud and film summaries of every
#             step (parcel count, absorbed / splash counters exactly, mass,
#             momentum, film mass and ranges to 1e-6); the parcels (matched
#             by origId: position, U, d, age, nParticle, T, mass0) to 1e-6;
#             the film fields to 1e-6 and the gas fields to 1e-6 (U, of
#             2e-5 m/s at most, to 2e-3 of its largest value); the
#             cloud's OutputProperties counters exactly
#   restart   0.05 -> 0.1 s from OpenFOAM's own 0.05 output (parcels in
#             flight, the injectors', counters' and film's added mass
#             state), compared the same way
#
#   drip      the film injection models (curvatureSeparation on the side
#             patch side1, drippingInjection: deltaStable 1e-4, one drop per
#             parcel, RosinRammler diameters) with gravity reversed, so that
#             the film hangs from the panel: 200 parcels drip in the first
#             step, more where the drops land. 0 -> 0.1 s, compared as
#             splash, plus the film's injected-mass totals (log and
#             OutputProperties)
#   curv      curvatureSeparation alone, the radius 0 defined on every film
#             cell (the coupled patch): film moving fast enough under the
#             impacts separates into parcels of the film's thickness.
#             0 -> 0.028 s; a cell emptied by separation keeps a film of
#             round-off thickness whose temperature follows round-off (as
#             in OpenFOAM against itself with the initial thickness changed
#             by 1e-13: a few K), so its thermal fields are compared where
#             the film is thicker than 1e-8 m, and the summaries' T line is
#             left out
#
# rivuletPanel (the tutorial as it is: a kinematicSingleLayer film fed at
# the top of a vertical panel, distributionContactAngle and
# thermocapillary forces, no parcels), with every linear solver to 1e-14,
# 0 -> 0.03 s: the film fields to 1e-10, the gas fields, the time steps
# and the tutorial's fieldExtents function object in region
# wallFilmRegion (postProcessing/wallFilmRegion/fieldExtents) byte for
# byte. Must-fail control: the film viscosity mu0 x1.001.
#
# Agreement is ~1e-10 (the parcels as written, the film fields; the
# round-off of the gas solution) except for the nearly still gas's velocity
# (~1e-4 of its 4e-5 m/s).
#
# Must-fail controls: the comparison of `splash` is repeated with the
# splash parcels' tangential velocity coefficient Cf (0.6 -> 0.6006) and
# with the dry splash coefficient Adry (2630 -> 2632.63, which moves the
# dissipated energy) changed by 0.1% in the VelaCFD copy; both must FAIL.
# The comparison of `drip` is repeated with the RosinRammler d of the
# dripping diameters changed by 0.1%, and that of `curv` with the
# separation switched off (deltaByR1Min 1e6); both must FAIL.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/film/film_cloud_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: film_cloud_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v reactingParcelFoam >/dev/null || { echo "OpenFOAM is not sourced (reactingParcelFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
FIELDS="$HERE/../solvers/compare_fields.py"
CLOUD="$HERE/../lagrangian/compare_cloud.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/lagrangian/reactingParcelFoam/splashPanel" ]; then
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

# Ubuntu's OpenFOAM v1912 aborts in functionObjectList::read() on its SHA1
# stream: the case with a function object (rivuletPanel) preloads a library
# returning a fixed digest.
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi

fail=0
runOF() {
    (cd "$1" && LD_PRELOAD="${2:-}" reactingParcelFoam > log.of 2>&1) ||
        { echo "OpenFOAM failed in $1"; tail "$1/log.of"; exit 1; }
}
runVela() {
    "$BUILD/vela" -case "$1" > "$1/log.vela" 2>&1 || { echo "vela failed in $1"; tail -20 "$1/log.vela"; exit 1; }
}

# The summaries of every step: counters exactly, the rest to a relative
# tolerance of the largest value of each line kind.
compareSummary() {  # of-log vela-log tol [skip-T]
    python3 - "$1" "$2" "$3" "${4:-}" <<'PY'
import re, sys
exact = ("Current number of parcels", "parcels absorbed", "parcels ejected", "new splash parcels", "parcels added")
close = ("injected mass", "patch: region0_to_wallFilmRegion_wallFilmFaces", "Current mass in system", "Linear momentum", "Linear kinetic energy", "mass introduced",
         "Temperature min/max", "added mass", "current mass", "min/max(mag(U))", "min/max(delta)",
         "coverage", "min/mean/max(T)")
num = re.compile(r"-?\d+\.?\d*(?:[eE][-+]?\d+)?")
def read(p):
    out = {k: [] for k in exact + close}
    for line in open(p):
        t = line.strip().lstrip("-").strip()
        for k in exact + close:
            if t.startswith(k):
                rest = t.split("=", 1)[1] if "=" in t else t.rsplit(":", 1)[1]
                out[k].append([float(x) for x in num.findall(rest)])
                break
    return out
a, b, tol = read(sys.argv[1]), read(sys.argv[2]), float(sys.argv[3])
ok = True
for k in exact + close:
    if sys.argv[4] and k == "min/mean/max(T)":
        continue
    if len(a[k]) != len(b[k]) or not a[k]:
        print(f"  summary {k}: {len(a[k])} vs {len(b[k])} lines  FAILED")
        ok = False
        continue
    if k in exact:
        bad = a[k] != b[k]
        print(f"  summary {k}: {'identical' if not bad else 'differs'} (last {a[k][-1]} vs {b[k][-1]})"
              f"{'  FAILED' if bad else ''}")
    else:
        scale = max(max(abs(x) for x in r) for r in a[k]) or 1.0
        d = max(abs(x - y) for r, q in zip(a[k], b[k]) for x, y in zip(r, q))
        bad = d > tol * scale
        print(f"  summary {k}: max |diff| = {d:.3e} (scale {scale:.3e}, rel {d / scale:.2e})"
              f"{'  FAILED' if bad else ''}")
    ok = ok and not bad
sys.exit(0 if ok else 1)
PY
}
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
        awk '{ d = $1 - $2; if (d < 0) d = -d; if (d > 1e-6 * $1) { bad = 1 } } END { exit bad }' ||
        { echo "  time steps differ  FAILED"; return 1; }
    echo "  time steps: $d1"
}
# The surfaceFilmModel and injectionModel counters of the cloud's
# OutputProperties.
compareCounters() {  # of-dir vela-dir
    python3 - "$1/uniform/lagrangian/reactingCloud1/reactingCloud1OutputProperties" \
        "$2/uniform/lagrangian/reactingCloud1/reactingCloud1OutputProperties" <<'PY'
import re, sys
def read(p):
    s = open(p).read()
    return {k: v for k, v in re.findall(r"\n\s*(nParcels\w+|parcelsAddedTotal|nInjections)\s+(\S+);", s)}
a, b = read(sys.argv[1]), read(sys.argv[2])
ok = bool(a) and a == b
print(f"  counters: {a}" + ("" if ok else f" vs {b}  FAILED"))
sys.exit(0 if ok else 1)
PY
}
compareCase() {  # of-case vela-case times...
    local a=$1 b=$2 ok=1
    shift 2
    for t in "$@"; do
        python3 "$FIELDS" "$b/$t/wallFilmRegion" "$a/$t/wallFilmRegion" 1e-6 Uf deltaf phi rhof muf sigmaf Tf Cp kappa ||
            ok=0
        python3 "$FIELDS" "$b/$t" "$a/$t" 1e-6 p p_rgh T rho || ok=0
        # The gas barely moves (|U| ~ 2e-5 m/s, driven by round-off level
        # density differences): its velocity agrees to ~1e-8 m/s only.
        python3 "$FIELDS" "$b/$t" "$a/$t" 2e-3 U || ok=0
        python3 "$CLOUD" "$a/$t/lagrangian/reactingCloud1" "$b/$t/lagrangian/reactingCloud1" 1e-6 \
            "positions,U,d,age,nParticle,T,mass0" || ok=0
        compareCounters "$a/$t" "$b/$t" || ok=0
    done
    compareTimes "$a" "$b" || ok=0
    compareSummary "$a/log.of" "$b/log.vela" 1e-6 || ok=0
    [ $ok = 1 ]
}

# The film injection cases: film fields at the film times, thermal film
# fields where the film is thicker than 1e-8 m (curv), the parcels and
# counters at the cloud times, the film's OutputProperties.
compareInj() {  # of-case vela-case film-times cloud-times thermalMask
    local a=$1 b=$2 ok=1 t
    for t in $3; do
        python3 "$FIELDS" "$b/$t/wallFilmRegion" "$a/$t/wallFilmRegion" 1e-6 Uf deltaf phi || ok=0
        if [ "$5" = mask ]; then
            python3 - "$a/$t/wallFilmRegion" "$b/$t/wallFilmRegion" <<'PY' || ok=0
import re, sys
def read(d, n):
    s = open(d + "/" + n).read()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\n?\d+\s*\n?\((.*?)\)\s*;", s, re.S)
    if m:
        return [float(x) for x in m.group(1).split()]
    return float(re.search(r"internalField\s+uniform\s+(\S+);", s).group(1))
d = read(sys.argv[1], "deltaf")
ok = True
for n in ("Tf", "rhof", "muf", "sigmaf", "Cp", "kappa"):
    x, y = read(sys.argv[1], n), read(sys.argv[2], n)
    if not isinstance(x, list):
        x = [x] * len(d)
    if not isinstance(y, list):
        y = [y] * len(d)
    cells = [i for i in range(len(d)) if d[i] > 1e-8]
    scale = max(abs(v) for v in x) or 1.0
    diff = max((abs(x[i] - y[i]) for i in cells), default=0.0)
    bad = diff > 1e-6 * scale
    print(f"  {n} (film thicker than 1e-8 m, {len(cells)} cells): max |diff| = {diff:.3e} (rel {diff / scale:.2e})"
          + ("  FAILED" if bad else ""))
    ok = ok and not bad
sys.exit(0 if ok else 1)
PY
        else
            python3 "$FIELDS" "$b/$t/wallFilmRegion" "$a/$t/wallFilmRegion" 1e-6 rhof muf sigmaf Tf Cp kappa || ok=0
        fi
        diff <(sed -n '/addedMassTotal/,$p' "$a/$t/uniform/regionModels/wallFilmRegion/wallFilmRegionOutputProperties") \
            <(sed -n '/addedMassTotal/,$p' "$b/$t/uniform/regionModels/wallFilmRegion/wallFilmRegionOutputProperties") ||
            { echo "  film OutputProperties differ  FAILED"; ok=0; }
    done
    for t in $4; do
        python3 "$FIELDS" "$b/$t" "$a/$t" 1e-6 p p_rgh T rho || ok=0
        python3 "$FIELDS" "$b/$t" "$a/$t" 2e-3 U || ok=0
        python3 "$CLOUD" "$a/$t/lagrangian/reactingCloud1" "$b/$t/lagrangian/reactingCloud1" 1e-6 \
            "positions,U,d,age,nParticle,T,mass0" || ok=0
        compareCounters "$a/$t" "$b/$t" || ok=0
    done
    compareTimes "$a" "$b" || ok=0
    if [ "$5" = mask ]; then compareSummary "$a/log.of" "$b/log.vela" 1e-6 skipT || ok=0; else
        compareSummary "$a/log.of" "$b/log.vela" 1e-6 || ok=0
    fi
    [ $ok = 1 ]
}

# The tutorial's mesh (Allrun.pre) with OpenFOAM's utilities.
base="$WORK/splashPanel"
rm -rf "$base"
cp -r "$TUT/lagrangian/reactingParcelFoam/splashPanel" "$base"
chmod -R u+w "$base"
rm -rf "$base"/log.* "$base/0" "$base"/0.[0-9]*
cp -r "$base/0.orig" "$base/0"
(cd "$base" && blockMesh > log.blockMesh 2>&1 && topoSet -dict system/wallFilmRegion.topoSet > log.topoSet 2>&1 &&
    extrudeToRegionMesh -overwrite > log.extrude 2>&1 &&
    topoSet -region wallFilmRegion -dict system/createWallFilmRegionPatches.topoSet > log.topoSet2 2>&1 &&
    createPatch -region wallFilmRegion -overwrite > log.createPatch 2>&1) ||
    { echo "mesh preparation failed"; exit 1; }
python3 - "$base" <<'PY'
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
rewrite(c + "/system/fvSolution", tight)
rewrite(c + "/system/wallFilmRegion/fvSolution", tight)
rewrite(c + "/system/controlDict", lambda s: re.sub(r"\nendTime\s+[^;]*;", "\nendTime 0.1;",
        re.sub(r"\nwriteInterval\s+[^;]*;", "\nwriteInterval 0.05;", s)))
rewrite(c + "/constant/reactingCloud1Properties",
        lambda s: s[: s.index("cloudFunctions")] + "cloudFunctions\n{\n}\n")
def inj(s):
    i = s.index("\n(", s.index("}")) + 1
    return s[:i] + """(
    (0.0512 0.0237 0.09) (1.5 0.5 -5) 0.001 1000 0.002 300 4200 (0 1 0) () (1) ()
    (0.0268 0.0141 0.09) (2 0.5 -6) 0.0008 1000 0.002 310 4200 (0 1 0) () (1) ()
    (0.0514 0.0239 0.03) (0 0 -1) 0.0004 1000 0.0005 300 4200 (0 1 0) () (1) ()
);
"""
rewrite(c + "/constant/parcelInjectionProperties", inj)
PY

mk() {  # name: copies the base case
    rm -rf "$WORK/$1"
    cp -r "$base" "$WORK/$1"
}
mk splash
runOF "$WORK/splash"
for c in splash cf adry; do
    rm -rf "$WORK/${c}_vela"
    cp -r "$WORK/splash" "$WORK/${c}_vela"
    rm -rf "$WORK/${c}_vela"/0.[0-9]* "$WORK/${c}_vela/log.of"
done
edit "$WORK/cf_vela/constant/reactingCloud1Properties" "re.sub(r'(\n\s*Cf\s+)0.6;', r'\g<1>0.6006;', s)"
edit "$WORK/adry_vela/constant/reactingCloud1Properties" "re.sub(r'(\n\s*Adry\s+)2630;', r'\g<1>2632.63;', s)"
for c in splash cf adry; do runVela "$WORK/${c}_vela"; done
grep -q "^VelaCFD .* vela (reactingParcelFoam)" "$WORK/splash_vela/log.vela" ||
    { echo "vela did not run reactingParcelFoam"; fail=1; }
grep -q "new splash parcels          = [1-9]" "$WORK/splash/log.of" ||
    { echo "OpenFOAM made no splash parcels: the case does not test splashing"; fail=1; }

echo "== splash (0 -> 0.1 s)"
if compareCase "$WORK/splash" "$WORK/splash_vela" 0.05 0.1; then echo "splash: PASS"; else
    echo "splash: FAIL"
    fail=1
fi

# Restart from OpenFOAM's 0.05 output.
mk restart
rm -rf "$WORK/restart/0"
cp -r "$WORK/splash/0.05" "$WORK/restart/"
edit "$WORK/restart/system/controlDict" "re.sub(r'\nstartFrom\s+[^;]*;', '\nstartFrom latestTime;', s)"
rm -rf "$WORK/restart_vela"
cp -r "$WORK/restart" "$WORK/restart_vela"
runOF "$WORK/restart"
runVela "$WORK/restart_vela"
echo "== restart (0.05 -> 0.1 s)"
if compareCase "$WORK/restart" "$WORK/restart_vela" 0.1; then echo "restart: PASS"; else
    echo "restart: FAIL"
    fail=1
fi

# The film's injection models.
FILMINJ='
    curvatureSeparationCoeffs
    {
        definedPatchRadii (("%s" 0));
    }
    drippingInjectionCoeffs
    {
        cloud           reactingCloud1;
        deltaStable     1e-4;
        particlesPerParcel 1;
        parcelDistribution
        {
            type        RosinRammler;
            RosinRammlerDistribution
            {
                minValue        5e-04;
                maxValue        0.0012;
                d               7.5e-05;
                n               0.5;
            }
        }
    }'
mk drip
edit "$WORK/drip/constant/g" "s.replace('(0 0 -9.81)', '(0 0 9.81)')"
edit "$WORK/drip/constant/surfaceFilmProperties" \
    "re.sub(r'injectionModels\\s*\\(\\s*\\);', 'injectionModels (curvatureSeparation drippingInjection);' + '''$(printf "$FILMINJ" side1)''', s)"
mk curv
edit "$WORK/curv/constant/surfaceFilmProperties" \
    "re.sub(r'injectionModels\\s*\\(\\s*\\);', 'injectionModels (curvatureSeparation);' + '''$(printf "$FILMINJ" region0_to_wallFilmRegion_wallFilmFaces)''', s)"
edit "$WORK/curv/system/controlDict" "re.sub(r'\\nendTime\\s+[^;]*;', '\\nendTime 0.028;', re.sub(r'\\nwriteInterval\\s+[^;]*;', '\\nwriteInterval 0.014;', s))"
runOF "$WORK/drip"
runOF "$WORK/curv"
for c in drip dripD curv curvOff; do
    src=${c%D}
    src=${src%Off}
    rm -rf "$WORK/${c}_vela"
    cp -r "$WORK/$src" "$WORK/${c}_vela"
    rm -rf "$WORK/${c}_vela"/0.[0-9]* "$WORK/${c}_vela/log.of"
done
edit "$WORK/dripD_vela/constant/surfaceFilmProperties" "s.replace('7.5e-05;', '7.50750e-05;')"
edit "$WORK/curvOff_vela/constant/surfaceFilmProperties" \
    "s.replace('definedPatchRadii', 'deltaByR1Min 1e6; definedPatchRadii')"
for c in drip dripD curv curvOff; do runVela "$WORK/${c}_vela"; done
grep -q "parcels ejected             = [1-9]" "$WORK/curv/log.of" ||
    { echo "OpenFOAM separated no film: the curv case does not test curvatureSeparation"; fail=1; }
echo "== drip (0 -> 0.1 s)"
if compareInj "$WORK/drip" "$WORK/drip_vela" "0.05 0.1" "0.05 0.1"; then echo "drip: PASS"; else
    echo "drip: FAIL"
    fail=1
fi
echo "== curv (0 -> 0.028 s)"
if compareInj "$WORK/curv" "$WORK/curv_vela" "0.028" "0.014 0.028" mask; then echo "curv: PASS"; else
    echo "curv: FAIL"
    fail=1
fi
for c in dripD curvOff; do
    echo "== must-fail control: $c"
    if [ $c = dripD ]; then args=("$WORK/drip" "$WORK/${c}_vela" "0.05 0.1" "0.05 0.1"); else
        args=("$WORK/curv" "$WORK/${c}_vela" "0.028" "0.014 0.028" mask)
    fi
    if compareInj "${args[@]}" > "$WORK/$c.compare" 2>&1; then
        cat "$WORK/$c.compare"
        echo "control $c: the comparison passed (it must fail)  FAIL"
        fail=1
    else
        grep FAILED "$WORK/$c.compare" | head -5
        echo "control $c: detected"
    fi
done

for c in cf adry; do
    echo "== must-fail control: $c"
    if compareCase "$WORK/splash" "$WORK/${c}_vela" 0.05 0.1 > "$WORK/$c.compare" 2>&1; then
        cat "$WORK/$c.compare"
        echo "control $c: the comparison passed (it must fail)  FAIL"
        fail=1
    else
        grep FAILED "$WORK/$c.compare" | head -5
        echo "control $c: detected"
    fi
done

# rivuletPanel: the film alone, with a function object in its region.
riv="$WORK/rivulet"
rm -rf "$riv" "$riv"_vela "$riv"_mu
cp -r "$TUT/lagrangian/reactingParcelFoam/rivuletPanel" "$riv"
chmod -R u+w "$riv"
rm -rf "$riv"/log.* "$riv/0"
cp -r "$riv/0.orig" "$riv/0"
(cd "$riv" && blockMesh > log.blockMesh 2>&1 && topoSet -dict system/wallFilmRegion.topoSet > log.topoSet 2>&1 &&
    extrudeToRegionMesh -overwrite > log.extrude 2>&1) || { echo "rivuletPanel mesh preparation failed"; exit 1; }
python3 - "$riv" <<'PY'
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
rewrite(c + "/system/fvSolution", tight)
rewrite(c + "/system/wallFilmRegion/fvSolution", tight)
rewrite(c + "/system/controlDict", lambda s: re.sub(r"\nendTime\s+[^;]*;", "\nendTime 0.03;",
        re.sub(r"\nwriteInterval\s+[^;]*;", "\nwriteInterval 0.03;", re.sub(r"\nwritePrecision\s+[^;]*;", "\nwritePrecision 17;", s))))
PY
cp -r "$riv" "$riv"_vela
cp -r "$riv" "$riv"_mu
edit "$riv"_mu/constant/surfaceFilmProperties "re.sub(r'(\n\s*mu0\s+)1e-3;', r'\g<1>1.001e-3;', s)"
runOF "$riv" "$PRELOAD"
runVela "$riv"_vela
runVela "$riv"_mu
compareRivulet() {  # vela-case
    local ok=1 ext=postProcessing/wallFilmRegion/fieldExtents/0/fieldExtents.dat
    python3 "$FIELDS" "$1/0.03/wallFilmRegion" "$riv/0.03/wallFilmRegion" 1e-10 Uf deltaf phi alpha || ok=0
    python3 "$FIELDS" "$1/0.03" "$riv/0.03" 1e-10 U p p_rgh T rho || ok=0
    if cmp -s "$riv/$ext" "$1/$ext"; then echo "  fieldExtents (region wallFilmRegion): identical"; else
        echo "  fieldExtents (region wallFilmRegion): differs  FAILED"
        ok=0
    fi
    local d1 d2
    d1=$(grep "^deltaT = " "$riv/log.of" | md5sum)
    d2=$(grep "^deltaT = " "$1/log.vela" | md5sum)
    [ "$d1" = "$d2" ] && echo "  time steps: identical" || { echo "  time steps differ  FAILED"; ok=0; }
    [ $ok = 1 ]
}
echo "== rivuletPanel (0 -> 0.03 s)"
if compareRivulet "$riv"_vela; then echo "rivuletPanel: PASS"; else
    echo "rivuletPanel: FAIL"
    fail=1
fi
echo "== must-fail control: rivuletPanel mu0 x1.001"
if compareRivulet "$riv"_mu > "$WORK/rivulet_mu.compare" 2>&1; then
    cat "$WORK/rivulet_mu.compare"
    echo "control mu0: the comparison passed (it must fail)  FAIL"
    fail=1
else
    grep FAILED "$WORK/rivulet_mu.compare" | head -5
    echo "control mu0: detected"
fi

[ $fail = 0 ] && echo "film cloud validation: PASS" || { echo "film cloud validation: FAIL"; exit 1; }
