#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Settings a user changes in a fire case, on smallPoolFire2D with 16 x 16
# cells and a few steps, against stored cell values of OpenFOAM v1912, v2412,
# 13 and 14 (data/fire_settings.tar.xz: for each version a base case, and for
# each variant the files it changes and a `reference` file).
#
# They cover heated floors (externalWallHeatFluxTemperature,
# externalTemperature, lumpedMassWallTemperature), an adjustable time step,
# SIMPLErho, relaxation of the density and of the species, the dictionaries
# OpenFOAM 13 and 14 take turbulence coefficients from, dynamicKEqn, the
# scheme names of the viscous and species terms, a thermal wall function, a
# heRhoThermo mixture, and
# on two processors a turbulence field that bound() clips next to the
# processor boundary. The -flame cases are a small opposed-jet hydrogen flame
# with meanVelocityForce, limitMag and nonUnityLewisEddyDiffusivity's Sct.
# meanVelocityForce changes U after its last evaluation, so the values on the
# processor boundary are the ones from before it, in the old time levels of
# backward and Crank-Nicolson and in the restart files too. With a rotating
# zone OpenFOAM 13 evaluates U before the first step instead (the MRF case,
# which has its own mesh with periodic sides and a wall inside).
#
# The PaSR and heRhoThermo cases cover the heat release in the radiation
# (EhrrCoeff), heated floors and `consistent` in the other buoyant solver, and
# the -plume cases radiation in rhoReactingBuoyantFoam and through an fvOption.
#
# P1_restart_2ranks stops halfway and is restarted from files with the empty
# lists that OpenFOAM writes for patches without faces on a processor.
#
# backward_after_restart (the flame and the lid-driven cavity) goes on with
# backward from files that Euler steps wrote, so without old time levels.
#
# backward_adjustTimeStep runs OpenFOAM 13 and 14 with backward and an
# adjustable step: their first step already counts the deltaT of the
# controlDict as the step before it. The -backward case restarts v2412's fire
# from files with old levels (p_0, U_0, <specie>_0, ...), once more with
# another scheme for the compressibility alone (ddt(thermo:psi,p_rgh)), and
# with CrankNicolson from its ddt0(...) files.
#
# waterSpray adds droplets that evaporate in the fire (OpenFOAM 13; in 14 with
# P1 radiation, restarted with the droplets in flight; and in 13 with PaSR and
# heRhoThermo, which another solver runs).
# semiImplicit_EhrrCoeff has a semi-implicit reaction whose heat release
# radiates, and kOmegaSST_harmonic runs harmonic diffusion on two processors.
#
# The -settings cases are the ones v2412 (and v2606) treats differently from
# v1912: the dissipation rate behind the combustion model, taken from omega or
# from LES models, and the y+ of smooth walls below the laminar limit; and two
# for both: residualControl, and relaxation of one specie on the last outer
# iteration.
#
# The -jet, -rhojet, -room and -channel cases are SIMPLErho in reactingFoam
# (which ignores it), rhoReactingFoam, buoyantPimpleFoam and
# reactingParcelFoam (which read it), and
# buoyantKEpsilon with constant/g in a solver without a buoyancy term. The
# -rhojet restart starts from fields that a restarted backward run wrote: old
# levels of the species (<specie>_0) and of the temperature (T_0).
#
# v1912-flame starts from fields that v1912 wrote: P1 radiation next to a wall
# that takes the radiative flux qr, whose first step uses the qr of the file.
#
# Must-fail control: another heat transfer coefficient must change the fields.
#
# Usage: tests/combustion/fire_settings_validation.sh <build-dir> [work-dir]
set -eo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: fire_settings_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)/fire_settings
rm -rf "${WORK:?}"
mkdir -p "$WORK/data"
tar -xJf "$HERE/data/fire_settings.tar.xz" -C "$WORK/data"
python3 -B "$HERE/fire_settings.py" "$BUILD/vela" "$WORK/data" "$WORK"
