#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Formulas that OpenFOAM changed from one version to the next, one small case
# each, against stored values of the version that has the changed one:
#
#   inlet14              OpenFOAM 14: with transonic, no pressure-gradient flux
#                        through a patch with fixed velocity and pressure.
#   reverseRate14        OpenFOAM 14: the equilibrium constant of a reversible
#                        reaction has no lower limit (13: 1.5e-8).
#   rhoLimits2606        v2606: buoyantSimpleFoam limits the density to rhoMin
#                        and rhoMax (v2412 only reads them).
#   rhoLimitsRegion1912  chtMultiRegionSimpleFoam does so in every version.
#   sorption2606         v2606: speciesSorption's allowDesorption, and the
#                        field adsorbedMass<specie> (v2412: absorbedMass).
#   variableHtc2606      v2606: variableHeatTransfer's Reynolds number takes the
#                        effective viscosity (v2412: the turbulent one).
#   cubic2606, cubic14   v2606 and OpenFOAM 14: the cubic scheme on graded
#                        meshes (the older form is exact only on uniform ones).
#   limitedCubic2606     v2606: the face value that limitedCubic and
#   limitedCubicV2606    limitedCubicV limit.
#   storedGradient2606   v2606: a gradient in fvSolution's cache is updated in
#                        place on a moving mesh (no iterations for
#                        iterativeGauss), v2412 computes a new one.
#   mappedInlet14        OpenFOAM 13/14: timeVaryingMappedFixedValue's dataDir,
#                        sample and fieldTable; 14: points per sample time.
#   swirlInlet14         OpenFOAM 13/14: swirlInletVelocity without a value
#                        entry starts from its own values; omega and rpm.
#   massOutlet14         flowRateOutletVelocity with massFlowRate and no value
#                        entry starts from the density field, not rhoOutlet.
#   matchedOutlet2412    matchedFlowRateOutletVelocity without a value entry
#                        starts from the flow of the inlet it follows.
#   matchedInletValue2412 the same with a value entry on the inlet, which
#                        then starts from its flow rate instead.
#   pressurePatches2412  buoyantPimpleFoam on a skewed mesh with one pressure
#                        correction: p_rgh's patches keep their values until
#                        the solve (the non-orthogonal correction sees them).
#   symmetryPatches13    the same in OpenFOAM 13 with symmetry patches, which
#                        take the cell values when p and p_rgh are assigned.
#   marshakStart2412     a P1 wall with MarshakRadiationFixedTemperature starts
#                        from 4 sigma Trad^4, not from its value entry.
#   fixedGradient2412    v2412, v2606: uniformFixedGradient without a value
#                        entry applies its gradient from the start.
#   particleForces2412   all particle forces of a kinematic cloud together, with
#                        cellPoint interpolation on a skewed mesh.
#   melting2212          icoReactingMultiphaseInterFoam's melting, whose sources
#   melting2006          changed in v2006 and in v2206.
#   evaporation2412      v2206 and later: the interface normals of that solver
#                        take phase fractions limited to 0 and 1.
#   coalDust2212         coalChemistryFoam with the rules of v2212: neither
#                        v2006's nor v2412's (wall distance across patches).
#   packing2212          MPPICFoam: the packing correction inside the particle
#                        move, from v2012.
#
# Must-fail controls: the cases of a changed formula with the older version's
# banner.
#
# Usage: tests/combustion/version_rules_validation.sh <build-dir> [work-dir]
set -eo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: version_rules_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)/version_rules
rm -rf "${WORK:?}"
mkdir -p "$WORK/data"
tar -xJf "$HERE/data/version_rules.tar.xz" -C "$WORK/data"
python3 -B "$HERE/version_rules.py" "$BUILD/vela" "$WORK/data" "$WORK"
