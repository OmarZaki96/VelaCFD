#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela reconstructPar` on a v2412 decomposed cloud with collision records
# (CompactIOFields: labelFieldField, vectorFieldField, some with "-0"
# entries) and -lagrangianFields, plus DimensionedFields (class
# volScalarField::Internal), against what v2412's reconstructPar wrote for
# the same processor files, stored gzipped in
# tests/utilities/data/reconstructParClouds2412 (CI has no v2412).
# The case: a 4x3x2 block decomposed by Vela onto 2 processors (simple);
# the script writes one parcel at the centre of each processor cell
# (barycentric (1 0 0 0) in the cell's first owned face's tet), with
# scalar, label and vector fields and collision records of varied lengths.
#   all      reconstructPar: the cloud files, the DimensionedFields, the log
#   select   then reconstructPar -lagrangianFields '(d collisionRecordsWallPRel)'
#            on a fresh copy: only those (and the coordinates) are written
#   binary   the "all" case with writeFormat binary and the processor clouds
#            rewritten in v2412's binary layout (clouds_to_binary2412.py),
#            plus a second cloud without particles (as parallel collision
#            runs leave a referredParticleCloud): both written in binary
#   redecompose  the reconstructed binary case decomposed again
#            (decomposePar -time 0.1): binary clouds, the empty cloud and the
#            DimensionedFields on each processor
#   redistribute  the binary case with the parcels off the cell centres
#            (barycentric (0.4 0.3 0.2 0.1)), put together by
#            redistributePar -reconstruct: v2412 locates every parcel again
#            in the whole mesh from its position (new barycentric
#            coordinates and tet), writes coordinates and positions as
#            Cloud<passivePositionParticle> and leaves out the empty cloud
#   collated  the "all" case without processor 1's parcels, reconstructed,
#            then decomposePar -fileHandler collated -copyUniform -force:
#            processors2/ with processor 1's cloud blocks as empty lists of
#            each file's class and the uniform/ files plain; then, with
#            processor0/1 directories holding an earlier time beside it,
#            reconstructPar -fileHandler collated -latestTime takes the
#            latest time of both (v2412's collated handler), processors2's
#            files then the processor directories' own
#   redistributeLinked  the redistribute case again, its root time now
#            written and each processor's uniform/ a link to it (as
#            decomposePar leaves it): the same files
# Must-fail controls: the select run without -lagrangianFields must FAIL
# (it writes every field), and so must reconstructPar on the redistribute
# case (it keeps the coordinates and writes the empty cloud).
# MAKE_REFERENCE=1 with v2412 sourced rewrites the reference.
#
# Usage: tests/utilities/reconstruct_par_clouds2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "reconstruct_par_clouds2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: reconstruct_par_clouds2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/reconstructParClouds2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
command -v python3 > /dev/null || { echo "needs python3"; exit 1; }

BANNER='/*--------------------------------*- C++ -*----------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\    /   O peration     | Version:  v2412                                 |
|   \\  /    A nd           | Website:  www.openfoam.com                      |
|    \\/     M anipulation  |                                                 |
\*---------------------------------------------------------------------------*/'

header() {  # class, location, object
    printf '%s\nFoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       %s;\n' "$BANNER" "$1"
    printf '    location    "%s";\n    object      %s;\n}\n\n' "$2" "$3"
}

make_case() {
    local d=$1
    mkdir -p "$d/system"
    { header dictionary system controlDict
      printf '%s\n' 'application icoUncoupledKinematicParcelFoam;' 'startFrom startTime;' 'startTime 0;' \
          'stopAt endTime;' 'endTime 0.1;' 'deltaT 0.1;' 'writeControl timeStep;' 'writeInterval 1;' \
          'writeFormat ascii;' 'writePrecision 6;' 'timeFormat general;' 'timePrecision 6;'; } > "$d/system/controlDict"
    { header dictionary system fvSchemes
      printf '%s\n' 'ddtSchemes { default Euler; }' 'gradSchemes { default Gauss linear; }' \
          'divSchemes { default none; }' 'laplacianSchemes { default Gauss linear corrected; }' \
          'interpolationSchemes { default linear; }' 'snGradSchemes { default corrected; }'; } > "$d/system/fvSchemes"
    { header dictionary system fvSolution; echo 'solvers { }'; } > "$d/system/fvSolution"
    { header dictionary system blockMeshDict
      cat << 'B'
vertices ((0 0 0) (4 0 0) (4 3 0) (0 3 0) (0 0 2) (4 0 2) (4 3 2) (0 3 2));
blocks (hex (0 1 2 3 4 5 6 7) (4 3 2) simpleGrading (1 1 1));
boundary ( walls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0) (3 7 6 2) (0 3 2 1) (4 5 6 7)); } );
B
    } > "$d/system/blockMeshDict"
    { header dictionary system decomposeParDict
      printf '%s\n' 'numberOfSubdomains 2;' 'method simple;' 'coeffs { n (2 1 1); }'; } > "$d/system/decomposeParDict"
    "$BUILD/vela" blockMesh -case "$d" > "$d/log.blockMesh"
    "$BUILD/vela" decomposePar -case "$d" > "$d/log.decomposePar"
    BANNER="$BANNER" python3 - "$d" << 'P'
import os, sys
d = sys.argv[1]
banner = os.environ["BANNER"]
def hdr(cls, loc, obj):
    return (banner + "\nFoamFile\n{\n    version     2.0;\n    format      ascii;\n"
            f"    class       {cls};\n    location    \"{loc}\";\n    object      {obj};\n}}\n"
            "// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //\n\n")
def ints(path):
    t = open(path).read()
    t = t[t.index("}", t.index("FoamFile")) + 1:]
    t = "\n".join(l for l in t.splitlines() if not l.strip().startswith("//"))
    i = t.index("(")
    return [int(x) for x in t[i + 1:t.rindex(")")].split()]
foot = "\n\n// ************************************************************************* //\n"
for p in range(2):
    pd = f"{d}/processor{p}"
    owner = ints(f"{pd}/constant/polyMesh/owner")
    nc = max(owner) + 1
    first = {}
    for f, c in enumerate(owner):
        first.setdefault(c, f)
    cells = sorted(first)
    loc = "0.1/lagrangian/kinematicCloud"
    out = f"{pd}/0.1/lagrangian/kinematicCloud"
    os.makedirs(out, exist_ok=True)
    os.makedirs(f"{pd}/0.1/uniform", exist_ok=True)
    n = len(cells)
    def lst(items):
        return f"\n{len(items)}\n(\n" + "\n".join(items) + "\n)\n"
    open(f"{out}/coordinates", "w").write(hdr("Cloud<basicKinematicCollidingParcel>", loc, "coordinates") +
        lst([f"(1 0 0 0) {c} {first[c]} 1" for c in cells]) + foot)
    k = [p * 100 + i for i in range(n)]
    open(f"{out}/d", "w").write(hdr("scalarField", loc, "d") + lst([f"{0.001 * (1 + (j % 7)):g}" for j in k]) + foot)
    open(f"{out}/origId", "w").write(hdr("labelField", loc, "origId") + lst([str(j) for j in k]) + foot)
    open(f"{out}/U", "w").write(hdr("vectorField", loc, "U") + lst([f"({j % 3} -{j % 5} {0.5 * j:g})" for j in k]) + foot)
    acc = []
    prel = []
    for j in k:
        m = j % 3
        acc.append(f"{m}(" + " ".join(str((j + q) % 2) for q in range(m)) + ")")
        prel.append(f"{m}(" + " ".join(f"(-0 {0.25 * q:g} -{j % 4})" for q in range(m)) + ")")
    open(f"{out}/collisionRecordsPairAccessed", "w").write(hdr("labelFieldField", loc, "collisionRecordsPairAccessed") + lst(acc) + foot)
    open(f"{out}/collisionRecordsWallPRel", "w").write(hdr("vectorFieldField", loc, "collisionRecordsWallPRel") + lst(prel) + foot)
    vals = " ".join(f"{0.1 * c:g}" for c in range(nc))
    open(f"{pd}/0.1/UCoeff", "w").write(hdr("volScalarField::Internal", "0.1", "UCoeff") +
        "dimensions      [1 0 0 0 0 0 0];\n\nvalue           uniform 0;\n" + foot)
    open(f"{pd}/0.1/UTrans", "w").write(hdr("volScalarField::Internal", "0.1", "UTrans") +
        f"dimensions      [1 1 -1 0 0 0 0];\n\nvalue           nonuniform List<scalar> {nc}({vals});\n" + foot)
P
}

recon() {  # case, args...
    local d=$1; shift
    if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
        (cd "$d" && reconstructPar "$@" > log.reconstructPar 2>&1)
    else
        (cd "$d" && "$BUILD/vela" reconstructPar "$@" > log.reconstructPar 2>&1)
    fi
}
redecompose() {  # case
    rm -rf "$1"/processor*
    if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
        (cd "$1" && decomposePar -time 0.1 > log.decomposePar 2>&1)
    else
        (cd "$1" && "$BUILD/vela" decomposePar -time 0.1 > log.decomposePar 2>&1)
    fi
}
# The processor files of the redecomposed case (one stream: name, then the
# file from FoamFile on).
procfiles() {
    (cd "$1" && for f in $(find processor*/0.1 -type f | grep -v /uniform/ | sort); do
        echo "== $f"; sed -n '/^FoamFile/,$p' "$f"; done)
}

# The written forms from FoamFile on (time directory files), and the log
# from the first time on.
FILES="lagrangian/kinematicCloud/coordinates lagrangian/kinematicCloud/positions lagrangian/kinematicCloud/d
lagrangian/kinematicCloud/origId lagrangian/kinematicCloud/U lagrangian/kinematicCloud/collisionRecordsPairAccessed
lagrangian/kinematicCloud/collisionRecordsWallPRel UCoeff UTrans lagrangian/referredParticleCloud/coordinates
lagrangian/referredParticleCloud/positions lagrangian/referredParticleCloud/d
lagrangian/referredParticleCloud/collisionRecordsPairAccessed"
listing() { (cd "$1/0.1" && find . -type f | grep -v '^./uniform' | sort); }
logbody() { sed -n '/^Time = /,$p' "$1/log.reconstructPar"; }

fh_collated() {  # case, tool, args...
    local d=$1 t=$2; shift 2
    if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
        (cd "$d" && "$t" -fileHandler collated "$@" > "log.$t" 2>&1)
    else
        (cd "$d" && "$BUILD/vela" "$t" -fileHandler collated "$@" > "log.$t" 2>&1)
    fi
}
collatedfiles() {  # case: the processors2 files, from FoamFile on
    (cd "$1" && for f in $(find processors2 -type f | sort); do
        echo "== $f"; sed -n '/^FoamFile/,$p' "$f"; done)
}

redistribute() {  # case
    if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
        (cd "$1" && mpirun --oversubscribe -np 2 redistributePar -reconstruct -parallel > log.redistributePar 2>&1)
    else
        (cd "$1" && "$BUILD/vela" redistributePar -reconstruct > log.redistributePar 2>&1)
    fi
}

rm -rf "$WORK/all" "$WORK/select" "$WORK/control" "$WORK/binary" "$WORK/redecompose" "$WORK/redistribute" \
    "$WORK/redistributeControl" "$WORK/collated" "$WORK/collatedRecon"
make_case "$WORK/all"
cp -r "$WORK/all" "$WORK/collated"
rm -rf "$WORK/collated/processor1/0.1/lagrangian"
recon "$WORK/collated"
rm -rf "$WORK"/collated/processor*
{ header dictionary 0.1/uniform time
  printf '%s\n\n' 'value           0.100000000000000006;' 'name            "0.1";' 'index           1;' \
      'deltaT          0.1;' 'deltaT0         0.1;'; } > "$WORK/collated/0.1/uniform/time"
fh_collated "$WORK/collated" decomposePar -copyUniform -force -time 0.1
cp -r "$WORK/collated" "$WORK/collatedRecon"
rm -rf "$WORK/collatedRecon/0.1"
for p in 0 1; do
    cp -r "$WORK/all/processor$p" "$WORK/collatedRecon/"
    mv "$WORK/collatedRecon/processor$p/0.1" "$WORK/collatedRecon/processor$p/0.05"
done
fh_collated "$WORK/collatedRecon" reconstructPar -latestTime
cp -r "$WORK/all" "$WORK/select"
cp -r "$WORK/all" "$WORK/control"
cp -r "$WORK/all" "$WORK/binary"
cp -r "$WORK/all" "$WORK/redistribute"
sed -i 's/^writeFormat ascii;/writeFormat binary;/' "$WORK/binary/system/controlDict" \
    "$WORK/redistribute/system/controlDict"
sed -i 's/^(1 0 0 0) /(0.4 0.3 0.2 0.1) /' "$WORK"/redistribute/processor*/0.1/lagrangian/kinematicCloud/coordinates
python3 "$HERE/clouds_to_binary2412.py" "$WORK/binary"
python3 "$HERE/clouds_to_binary2412.py" "$WORK/redistribute"
cp -r "$WORK/redistribute" "$WORK/redistributeControl"
redistribute "$WORK/redistribute"
(cd "$WORK/redistributeControl" && "$BUILD/vela" reconstructPar > log.reconstructPar 2>&1)
recon "$WORK/binary"
cp -r "$WORK/binary" "$WORK/redecompose"
redecompose "$WORK/redecompose"
recon "$WORK/all"
recon "$WORK/select" -lagrangianFields '(d collisionRecordsWallPRel)'
recon "$WORK/control"

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    rm -rf "$REF"; mkdir -p "$REF/all" "$REF/select" "$REF/binary" "$REF/redistribute"
    for m in all select binary redistribute; do
        for f in $FILES; do
            [ -f "$WORK/$m/0.1/$f" ] && sed -n '/^FoamFile/,$p' "$WORK/$m/0.1/$f" | gzip -9n > "$REF/$m/$(echo $f | tr / _).gz"
        done
        listing "$WORK/$m" | gzip -9n > "$REF/$m/listing.gz"
        [ $m = redistribute ] || logbody "$WORK/$m" | gzip -9n > "$REF/$m/log.gz"
    done
    procfiles "$WORK/redecompose" | gzip -9n > "$REF/redecompose.gz"
    collatedfiles "$WORK/collated" | gzip -9n > "$REF/collated.gz"
    (cd "$WORK/collatedRecon" && ls -d 0.* && find 0.1 -type f | sort &&
        for f in $(find 0.1 -type f | grep -v /uniform/ | sort); do sed -n '/^FoamFile/,$p' "$f"; done) |
        gzip -9n > "$REF/collatedRecon.gz"
    echo "reference written to $REF"
    exit 0
fi

compare() {  # case dir, mode -> 0 when identical
    local d=$1 m=$2 ok=0
    cmp -s <(listing "$d") <(zcat "$REF/$m/listing.gz") || { echo "  $m: the file listing differs"; ok=1; }
    for f in $FILES; do
        local r="$REF/$m/$(echo $f | tr / _).gz"
        [ -f "$r" ] || continue
        cmp -s <(sed -n '/^FoamFile/,$p' "$d/0.1/$f") <(zcat "$r") || { echo "  $m: 0.1/$f differs"; ok=1; }
    done
    [ ! -f "$REF/$m/log.gz" ] || cmp -s <(logbody "$d") <(zcat "$REF/$m/log.gz") || { echo "  $m: the log differs"; diff <(zcat "$REF/$m/log.gz") <(logbody "$d") | head -n 20; ok=1; }
    return $ok
}

fail=0
compare "$WORK/all" all || fail=1
compare "$WORK/select" select || fail=1
compare "$WORK/binary" binary || fail=1
compare "$WORK/redistribute" redistribute || fail=1
cmp -s <(procfiles "$WORK/redecompose") <(zcat "$REF/redecompose.gz") || { echo "  redecompose: the processor files differ"; fail=1; }
cmp -s <(collatedfiles "$WORK/collated") <(zcat "$REF/collated.gz") || { echo "  collated: the processors2 files differ"; fail=1; }
cmp -s <(cd "$WORK/collatedRecon" && ls -d 0.* && find 0.1 -type f | sort &&
    for f in $(find 0.1 -type f | grep -v /uniform/ | sort); do sed -n '/^FoamFile/,$p' "$f"; done) \
    <(zcat "$REF/collatedRecon.gz") || { echo "  collatedRecon: the reconstruction differs"; fail=1; }
# redistributeLinked: the root time exists, the processors' uniform/ link to it.
rm -rf "$WORK/redistributeLinked"
cp -r "$WORK/redistribute" "$WORK/redistributeLinked"
for d in "$WORK"/redistributeLinked/processor*/0.1; do
    rm -rf "$d/uniform"
    ln -s ../../0.1/uniform "$d/uniform"
done
redistribute "$WORK/redistributeLinked"
compare "$WORK/redistributeLinked" redistribute || fail=1
[ $fail = 0 ] || { echo "reconstruct_par_clouds2412_validation.sh: FAIL"; exit 1; }
echo "all, select, binary, redistribute(+Linked), redecompose and collated match v2412"
if compare "$WORK/control" select > /dev/null; then
    echo "FAIL: the control (no -lagrangianFields) matched the select reference"; exit 1
fi
if compare "$WORK/redistributeControl" redistribute > /dev/null; then
    echo "FAIL: the control (reconstructPar on the redistribute case) matched its reference"; exit 1
fi
echo "controls differ, as they must"
echo "reconstruct_par_clouds2412_validation.sh: PASS"
