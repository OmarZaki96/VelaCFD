#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's sets results, valueAverage file and
# reference refValue Function1 against a reference that OpenFOAM v2412's
# simpleFoam computed for the same case (OpenFOAM v1912, which CI installs,
# has none of these), stored in tests/functionObjects/data/v2412ReferenceSets.
#
# Case: the pitzDaily tutorial with a v2412 banner, 4 iterations written each
# iteration (v2412 sets store their results when they write), tight
# solver tolerances. Function objects:
#   cloudSet: sets, interpolationScheme cellPointFace, a cloud and a uniform
#             set; v2412 stores average/min/max/size(<set>,<field>) and, over
#             both sets, average(p) etc. as results;
#   avg:      valueAverage of cloudSet's average(p) (v2412 writes it to
#             avg/0/regionFunctionObject.dat);
#   refFov:   reference, refValue functionObjectValue (avg's average(p)Mean);
#   refSmp:   reference, refValue sample at a position;
#   refCst:   reference of U, refValue a constant vector;
#   coeffs:   forceCoeffs with writeFields (v2412 writes forceCoeff and
#             momentCoeff, no "<name>:" prefix);
#   bdry:     surfaces, boundaryData format (v2412 FoamFile headers);
#   ens:      ensightWrite of p (v2412: binary unless "format" is given);
#   binA, binB: binField singleDirectionUniformBin of forceCoeff (patch
#             normal/tangential parts, cumulative, geometric limits) and of
#             p and momentCoeff (given limits, two patches).
# Compared: the set files (v2412 writes one raw file per set with all its
# fields), regionFunctionObject.dat, the refFov, refSmp and refCst fields
# (1e-9 of their largest value), the "Reference value:" and valueAverage
# log lines, the bin files and the names of the coefficient fields.
#
# Must-fail control: refFov reads max(p) instead of average(p).
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference
# (the mesh is made by the given VelaCFD build in both runs).
#
# Usage: tests/functionObjects/v2412_reference_sets_results_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_reference_sets_results_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_reference_sets_results_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412ReferenceSets"
TOL=${VELA_V2412_REF_TOL:-1e-9}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact

TUT=""
for d in "${PITZ_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials "${FOAM_TUTORIALS:-}"; do
    if [ -n "$d" ] && [ -d "$d/incompressible/simpleFoam/pitzDaily" ]; then
        TUT=$d/incompressible/simpleFoam/pitzDaily
        break
    fi
done
[ -n "$TUT" ] || { echo "the pitzDaily tutorial was not found (set PITZ_TUTORIALS)"; exit 1; }

makeCase() {  # dir result-name
    rm -rf "${1:?}"
    cp -r "$TUT" "$1"
    chmod -R u+w "$1"
    rm -rf "$1"/log.* "$1/constant/polyMesh"
    python3 - "$1" "$2" <<'PY'
import re, sys
case, res = sys.argv[1], sys.argv[2]
p = case + '/system/controlDict'
s = open(p).read()
s = s.replace('Version:  v1912', 'Version:  v2412')
s = re.sub(r'\nfunctions\s*\{.*\}\s*\n', '\n', s, flags=re.S)
for k, v in (('endTime', '4'), ('writeInterval', '1'), ('writePrecision', '15')):
    s, n = re.subn(r'\n%s\s+[^;]*;' % k, '\n%s %s;' % (k, v), s)
    if n != 1:
        sys.exit('controlDict: no ' + k)
s += '''
functions
{
    cloudSet
    {
        type sets; libs (sampling); writeControl writeTime; interpolationScheme cellPointFace; setFormat raw;
        fields (p U);
        sets
        {
            pts { type cloud; axis xyz; points ((0.02 0.001 0) (0.12 -0.005 0) (0.25 0.01 0) (-0.01 0.02 0)); }
            line { type uniform; axis distance; start (0.05 -0.02 0); end (0.05 0.02 0); nPoints 7; }
        }
    }
    avg
    {
        type valueAverage; libs (fieldFunctionObjects); writeControl writeTime;
        functionObject cloudSet; fields (average(p) max(pts,p));
    }
    refFov
    {
        type reference; libs (fieldFunctionObjects); writeControl writeTime; field p; result refFov;
        refValue functionObjectValue; functionObject avg; functionObjectResult %sMean;
    }
    refSmp
    {
        type reference; libs (fieldFunctionObjects); writeControl writeTime; field p; result refSmp;
        refValue sample; position (0.1 0.001 0);
    }
    refCst
    {
        type reference; libs (fieldFunctionObjects); writeControl writeTime; field U; result refCst;
        refValue (1 0.5 0); scale 2;
    }
    coeffs
    {
        type forceCoeffs; libs (forces); writeControl writeTime; writeFields yes;
        patches (lowerWall upperWall); rho rhoInf; rhoInf 1; CofR (0.1 0 0);
        liftDir (0 1 0); dragDir (1 0 0); pitchAxis (0 0 1); magUInf 10; lRef 0.1; Aref 0.001;
    }
    binA
    {
        type binField; libs (fieldFunctionObjects); binModel singleDirectionUniformBin;
        fields (forceCoeff); patches (lowerWall); decomposePatchValues yes; CofR (0 0 0);
        binData { nBin 6; direction (1 0.2 0); cumulative yes; }
    }
    bdry
    {
        type surfaces; libs (sampling); writeControl writeTime; surfaceFormat boundaryData;
        interpolationScheme cell; fields (p U);
        surfaces { outlet { type patch; patches (outlet); interpolate false; } }
    }
    ens
    {
        type ensightWrite; libs (utilityFunctionObjects); writeControl writeTime; fields (p);
        patches (lowerWall);
    }
    binB
    {
        type binField; libs (fieldFunctionObjects); binModel singleDirectionUniformBin;
        fields (p momentCoeff); patches ("(lower|upper)Wall"); CofR (0.1 0 0);
        binData { nBin 4; direction (1 0 0); min 0; max 0.2; }
    }
}
''' % res
open(p, 'w').write(s)
p = case + '/system/fvSolution'
s = open(p).read()
s = re.sub(r'tolerance\s+[^;]*;', 'tolerance 1e-13;', s)
s = re.sub(r'relTol\s+[^;]*;', 'relTol 0;', s)
open(p, 'w').write(s)
PY
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed in $1"; exit 1; }
}

extract() {  # case out
    rm -rf "${2:?}"
    mkdir -p "$2"
    cp "$1"/postProcessing/cloudSet/4/*.xy "$2/"
    cp "$1/postProcessing/avg/0/regionFunctionObject.dat" "$2/"
    for f in refFov refSmp refCst; do
        awk '/^internalField/{p=1} p{print} /^\)/{if(p) exit}' "$1/4/$f" > "$2/$f"
    done
    grep -E "Reference value:|Mean:" "$1/log.run" > "$2/log.lines"
    cp "$1/postProcessing/binA/0/forceCoeffBin.dat" "$2/binA_forceCoeffBin.dat"
    for f in pBin momentCoeffBin; do cp "$1/postProcessing/binB/0/$f.dat" "$2/binB_$f.dat"; done
    # boundaryData: v2412 FoamFile headers; the location is the run's own
    # directory.
    for f in points 4/p 4/U; do
        sed -n '/^FoamFile/,$p' "$1/postProcessing/bdry/outlet/$f" | sed 's|location .*|location <case>;|' > "$2/bdry_$(echo $f | tr / _)"
    done
    # ensightWrite: v2412 writes binary files unless "format" says otherwise.
    # As text: "binary" or "ascii", then the text records and numbers.
    python3 - "$1/postProcessing/ens/data/00000004/p" "$2/ens_p" <<'PY'
import struct, sys
d = open(sys.argv[1], 'rb').read()
out = []
if b'\0' in d:
    out.append('binary')
    i = 0
    while i < len(d):
        r = d[i:i + 80]
        t = r.rstrip(b'\0 ')
        # the first record is the description ("<time>/p <scalar>")
        if len(r) == 80 and (i == 0 or t[:1].isalpha()) and all(32 <= c < 127 for c in t):
            out.append(t.decode().replace(' ', '_'))
            i += 80
            if t == b'part':
                out.append(str(struct.unpack('<i', d[i:i + 4])[0]))
                i += 4
        else:
            out.append('%.8e' % struct.unpack('<f', d[i:i + 4])[0])
            i += 4
else:
    out = ['ascii'] + d.decode().split()
open(sys.argv[2], 'w').write('\n'.join(out) + '\n')
PY
    # v2412 names the coefficient fields without the "coeffs:" prefix.
    (cd "$1/4" && ls | grep -E "Coeff" > "$2/coeffFields.lines")
}

compare() {  # ref dir
    python3 - "$1" "$2" "$TOL" <<'PY'
import os, re, sys
ref, got, tol = sys.argv[1], sys.argv[2], float(sys.argv[3])
num = r'-?\d+\.?\d*(?:[eE][-+]?\d+)?'
ok = True
for f in sorted(set(os.listdir(ref)) | set(os.listdir(got))):
    if not (os.path.exists(os.path.join(ref, f)) and os.path.exists(os.path.join(got, f))):
        print(f'  {f}: only in {"the reference" if os.path.exists(os.path.join(ref, f)) else "the run"}')
        ok = False
        continue
    a, b = open(os.path.join(ref, f)).read(), open(os.path.join(got, f)).read()
    if re.sub(num, 'N', a).split() != re.sub(num, 'N', b).split():
        print(f'  {f}: layout DIFFERS')
        ok = False
        continue
    na, nb = [float(x) for x in re.findall(num, a)], [float(x) for x in re.findall(num, b)]
    big = max((abs(x) for x in na), default=0)
    # Fields: relative to the largest value (round-off in near-zero cells).
    floor = big if f.startswith('ref') else 1e-6 * big
    d = max((abs(x - y) / max(abs(x), floor, 1e-300) for x, y in zip(na, nb)), default=0)
    # ensight files hold 32-bit floats: allow two units in the last place.
    good = d <= (max(tol, 2.5e-7) if f.startswith('ens_') else tol)
    ok &= good
    print(f'  {f}: max relative difference = {d:.2e} {"ok" if good else "FAIL"}')
sys.exit(0 if ok else 1)
PY
}

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    command -v simpleFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    c="$WORK/of"
    makeCase "$c" "average(p)"
    (cd "$c" && simpleFoam > log.run 2>&1) || { echo "OpenFOAM failed in $c"; exit 1; }
    extract "$c" "$REF"
    gzip -9 -n "$REF"/*
    echo "== reference written: $REF"
    exit 0
fi

run() {  # dir
    (cd "$1" && OMP_NUM_THREADS=${OMP_NUM_THREADS:-4} "$BUILD/vela" > log.run 2>&1) ||
        { echo "vela failed in $1"; tail -20 "$1/log.run"; exit 1; }
}

r="$WORK/reference"
rm -rf "${r:?}"
mkdir -p "$r"
for f in "$REF"/*.gz; do gunzip -c "$f" > "$r/$(basename "${f%.gz}")"; done
REF=$r

fail=0
echo "== v2412 sets results, valueAverage, reference (pitzDaily, simpleFoam)"
c="$WORK/case"
makeCase "$c" "average(p)"
run "$c"
extract "$c" "$c.out"
compare "$REF" "$c.out" || fail=1

echo "== must-fail control: refFov reads max(pts,p)"
c="$WORK/control"
makeCase "$c" "max(pts,p)"
run "$c"
extract "$c" "$c.out"
if compare "$REF" "$c.out"; then echo "control PASSED (must FAIL)"; fail=1; else echo "control FAILS as required"; fi

[ $fail = 0 ] && echo "v2412_reference_sets_results_validation: PASS" || { echo "v2412_reference_sets_results_validation: FAIL"; exit 1; }
