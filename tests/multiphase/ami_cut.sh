#!/bin/bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Cut a meshed case with a conformal cyclicAMI pair (patches ami_master and
# ami_slave) on the plane x = x0: the internal faces whose centres lie
# within x0 +- halfWidth become the pair, oriented from the cells at
# x < x0. Every 0/ field gets a cyclicAMI entry for both halves. A
# conformal AMI still takes OpenFOAM v1912's AMI-only paths (no ddt flux
# correction on AMI faces, MULES limiting each half on its own, FaceCellWave
# transfer), which is what the gates exercise. Needs OpenFOAM's topoSet and
# createBaffles.
#
# Usage: ami_cut.sh <case> <x0> <halfWidth>
set -eu
c=$1
x0=$2
w=$3
lo=$(python3 -c "print($x0 - $w)")
hi=$(python3 -c "print($x0 + $w)")
cat > "$c/system/topoSetDict.ami" <<DICT
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions (
    { name amiF; type faceSet; action new; source boxToFace; sourceInfo { box ($lo -1e9 -1e9) ($hi 1e9 1e9); } }
    { name amiC; type cellSet; action new; source boxToCell; sourceInfo { box (-1e9 -1e9 -1e9) ($x0 1e9 1e9); } }
    { name amiZ; type faceZoneSet; action new; source setsToFaceZone; sourceInfo { faceSet amiF; cellSet amiC; } }
);
DICT
cat > "$c/system/createBafflesDict.ami" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object createBafflesDict; }
internalFacesOnly true;
baffles { ami { type faceZone; zoneName amiZ;
    patchPairs { type cyclicAMI; transform noOrdering; matchTolerance 0.0001; patchFields { } } } }
DICT
(cd "$c" && topoSet -dict system/topoSetDict.ami > log.topoSet.ami 2>&1 &&
    createBaffles -overwrite -dict system/createBafflesDict.ami > log.createBaffles.ami 2>&1) ||
    { echo "$c: AMI cut failed"; exit 1; }
grep -q ami_master "$c/constant/polyMesh/boundary" || { echo "$c: no AMI faces at x = $x0"; exit 1; }
for f in "$c"/0/*; do
    [ -f "$f" ] && grep -q boundaryField "$f" || continue
    for a in ami_master ami_slave; do
        foamDictionary -entry "boundaryField/$a" -set "{ type cyclicAMI; }" "$f" > /dev/null
    done
done
