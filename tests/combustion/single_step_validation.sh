#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Combustion models of one reaction (EDM, infinitelyFastChemistry and
# diffusion) in the reacting solvers, and in OpenFOAM 13 fires, on a small
# methane flame (24 x 10 cells, four steps, tight solvers) against stored
# cell values of OpenFOAM v1912, v2412, 13 and 14
# (data/single_step.tar.xz: the cases, each with a `reference` file).
#
# They cover explicit and semi-implicit rates, local time stepping with Yref,
# two outer correctors, both energies, buoyancy, and three rules of
# OpenFOAM 13 and 14: the heat release is evaluated after the species (and
# its matrix updates the fuel's boundary conditions, so an entrainment patch
# keeps the inflow faces of the flux at that point), `active` is not read, and
# OpenFOAM 14 takes the coefficients in <model> before those in
# <model>Coeffs.
#
# EDM, PaSR and EDC also run with omega and LES models, whose epsilon is
# derived (EDC for one step: its flame is chaotic after that).
#
# Must-fail control: another model constant must change the fields.
#
# Usage: tests/combustion/single_step_validation.sh <build-dir> [work-dir]
set -eo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: single_step_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)/single_step
rm -rf "${WORK:?}"
mkdir -p "$WORK/data"
tar -xJf "$HERE/data/single_step.tar.xz" -C "$WORK/data"
python3 -B "$HERE/single_step.py" "$BUILD/vela" "$WORK/data" "$WORK"
