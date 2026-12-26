// SPDX-License-Identifier: LicenseRef-VelaCFD
//
// The method of moving asymptotes (MMA, Svanberg 1987/2002) as OpenFOAM
// v2412's updateMethod MMA: per cycle, a convex separable approximation
// of the objective and the constraints around the current design, with
// moving asymptotes, solved by a primal-dual interior point (Newton)
// method with a residual-reducing line search.
#pragma once

#include <functional>
#include <memory>
#include <ostream>
#include <string>
#include <vector>

#include "vela/core/config.hpp"
#include "vela/fv/function1.hpp"
#include "vela/io/parser.hpp"

namespace vela::solvers {

// Solves A x = b (m x m, row major) by LU decomposition with implicit
// partial pivoting and one back-substitution (OpenFOAM's solve of a
// scalarSquareMatrix: LUDecompose, LUBacksubstitute).
std::vector<scalar> luSolve(std::vector<scalar> a, std::vector<scalar> b);

class Mma {
public:
    // One cycle's inputs: values and derivatives over all design variables,
    // the active ones and their bounds.
    struct Inputs {
        const std::vector<scalar>* x = nullptr;
        const std::vector<label>* active = nullptr;
        scalar objectiveValue = 0;
        const std::vector<scalar>* objectiveDerivatives = nullptr;
        const std::vector<scalar>* constraintValues = nullptr;
        const std::vector<std::vector<scalar>>* constraintDerivatives = nullptr;
        const std::vector<scalar>* lowerBounds = nullptr;
        const std::vector<scalar>* upperBounds = nullptr;
        double time = 0;  // for the penalty factor c(t)
    };

    // `coeffs`: updateMethod::coeffsDict("MMA"). `globalSum`: the design
    // variables are distributed (sums over all processes).
    void read(const io::Dictionary& coeffs, const Inputs& start, std::size_t nConstraints, bool globalSum);

    // MMA::computeCorrection: the correction of every design variable
    // (zero on the inactive ones).
    std::vector<scalar> computeCorrection(const Inputs& in, std::ostream& log);

    // MMA::writeData then updateMethod::writeData: the updateMethodDict
    // entries. `list` formats a scalar list entry value, `num` a scalar.
    std::string writeData(bool etaSet, scalar eta, const std::function<std::string(const std::vector<scalar>&)>& list,
                          const std::function<std::string(scalar)>& num) const;

    label counter() const { return counter_; }

private:
    using Field = std::vector<scalar>;

    void normalise();
    void initializeRho();
    void updateBounds();
    void initialize();
    void storeOldValues();
    void solveSubproblem(std::ostream& log);
    void computeNewtonDirection();
    scalar lineSearch();
    void updateSolution(scalar step);
    Field computeResiduals() const;
    Field p(const Field& derivs, scalar r, const Field& x) const;
    Field q(const Field& derivs, scalar r, const Field& x) const;
    Field gConstr(const Field& vars) const;
    Field bVec() const;
    Field pLamda() const;
    Field qLamda() const;
    Field activeOf(const Field& all) const;
    scalar gsum(scalar v) const;
    scalar cOfTime() const;

    // Settings.
    scalar alpha0_ = 1, zInit_ = 1, zetaInit_ = 1;
    bool boundRho_ = false, correctDVs_ = true, initializeEverySubproblem_ = false;
    label maxNewtonIters_ = 6000, maxLineSearchIters_ = 10;
    scalar asymDecr_ = 0.7, asymIncr_ = 1.2, sInit_ = 0.5, move_ = 0.5, raa0_ = 1e-5;
    scalar maxInitRhoMult_ = 0.1, dynamicRhoMult_ = 0.1;
    bool variableRho_ = false, normalise_ = false, continuousNormalisation_ = false;
    scalar cw_ = 1, dValue_ = 1;
    label lastNormalisationStep_ = 20;
    bool globalSum_ = false;
    std::shared_ptr<fv::Function1<scalar>> c_;
    bool cRead_ = false;

    // Persistent state.
    label counter_ = 0;
    Field x0_, x00_, xNew_, lower_, upper_, a_, b_, ksi_, Eta_;
    Field deltaX_, deltaEta_, deltaKsi_;
    scalar oldObjectiveValue_ = 0;
    Field oldCValues_;
    Field alpha_, y_, d_, rho_, lamda_, mu_, s_;
    Field deltaLamda_, deltaY_, deltaS_, deltaMu_;
    scalar z_ = 1, zeta_ = 1, eps_ = 1, deltaZ_ = 0, deltaZeta_ = 0;
    bool initialised_ = false;
    bool normSet_ = false;
    scalar jNorm_ = 0;
    Field cNorm_;
    Field correction_;

    // This cycle's inputs (active entries).
    double time_ = 0;
    scalar objectiveValue_ = 0;
    Field objDerivs_, cValues_, x_, xMin_, xMax_;
    std::vector<Field> cDerivs_;
    const std::vector<label>* active_ = nullptr;
};

}  // namespace vela::solvers
