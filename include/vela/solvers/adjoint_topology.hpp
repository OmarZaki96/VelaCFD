// SPDX-License-Identifier: LicenseRef-VelaCFD
//
// State of adjointOptimisationFoam's porosity-based topology optimisation
// (OpenFOAM v2412 designVariables type topO): the design (one porosity
// value alpha per cell), its regularised (alphaTilda) and projected (beta)
// fields, and the nullSpace update method.
#pragma once

#include <array>
#include <memory>
#include <vector>

#include "vela/fv/function1.hpp"
#include "vela/fv/topo_interpolation.hpp"
#include "vela/solvers/adjoint_isqp.hpp"
#include "vela/solvers/adjoint_mma.hpp"
#include "vela/solvers/adjoint_optimisation.hpp"

namespace vela::solvers {

struct AdjointOptimisationSolver::TopO {
    // topOZones: cells of fixedPorousZones (with their values),
    // fixedZeroPorousZones and adjointPorousZones, and the cells next to
    // patches of type patch (IOcells).
    std::vector<std::vector<label>> fixedPorous, fixedZero, adjointPorous;
    std::vector<scalar> fixedPorousValues;
    std::vector<label> ioCells;
    // fieldRegularisation: Helmholtz filter (radius already divided by
    // 2 sqrt(3)) and the projection (sharpening) function.
    bool regularise = false, project = false, growFromWalls = false;
    // sensitivityTopO with an adjoint turbulence model: the adjoint
    // eikonal equation (includeDistance) and its controls.
    bool includeDistance = false;
    label eikonalIters = 1000;
    scalar eikonalTolerance = scalar(1e-6), eikonalEpsilon = scalar(0.1);
    scalar radius = 0, wallValue = 1, tolerance = scalar(1e-6);
    label iters = 500;
    fv::TopOInterpolationFunction interp;
    scalar betaMax = 0, maxInitChange = 0;
    bool maxInitChangeSet = false;
    // The design variables and the active ones.
    std::vector<scalar> alpha;
    std::vector<label> active;
    std::unique_ptr<fv::volScalarField> alphaTilda, beta;
    // nullSpace.
    bool solveDual = true, adaptiveStep = true, strictMaxDVChange = false;
    std::shared_ptr<Isqp> isqp;  // updateMethod ISQP (else nullSpace)
    label maxNewtonIters = 6000, maxLineSearchIters = 10, lastAcceleratedCycle = 20, counter = 0;
    scalar dualTolerance = scalar(1e-12), epsConstr = scalar(1e-3), epsPerturb = scalar(1e-2);
    scalar aJ = 1, aC = 1, maxDVChange = 0, targetConstraintReduction = scalar(0.5), bcMult = scalar(0.5), eps = 1;
    bool maxDVChangeSet = false;
    std::vector<scalar> mu, dualMu, l, dualL, u, dualU;
    std::vector<scalar> dMu, dDualMu, dL, dDualL, dU, dDualU;
    // Index subsets (flow constraints, lower bounds, upper bounds).
    std::array<std::vector<label>, 3> iTilda, iTildaEps, iHat, iRange;
    std::vector<scalar> correction;  // one value per cell
    // Level-set designs (designVariables type levelSet): alpha holds the
    // level-set values, aTilda their Helmholtz-filtered values, whose zero
    // iso-surface is the fluid-solid interface; signedDistances the signed
    // distance from it, mapped to beta = 1 - H(distance) by a smoothed
    // Heaviside (sigmoidalHeaviside of width dNB, or smoothHeaviside).
    bool levelSet = false, fixATildaValues = true, sigmoidal = true;
    scalar lowerBound = 0, upperBound = 0, dNB = 0;
    std::shared_ptr<fv::Function1<scalar>> heavisideB;
    std::unique_ptr<fv::volScalarField> aTilda, signedDistances;
    std::shared_ptr<Mma> mma;  // updateMethod MMA
    // levelSetDesignVariables::writeDesignVars: alpha is written with the
    // fields of the time of a design update.
    label alphaWriteIndex = -1;
};

}  // namespace vela::solvers
