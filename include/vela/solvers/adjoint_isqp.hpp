// SPDX-License-Identifier: LicenseRef-VelaCFD
//
// OpenFOAM v2412's ISQP update method: a quasi-Newton (limited-memory BFGS,
// optionally damped) model of the Lagrangian Hessian and, each cycle, the
// quadratic subproblem with linearised constraints and the design
// variables' bounds solved by a primal-dual interior-point Newton
// iteration (the Newton system reduced to the design-variable update and
// solved by preconditioned conjugate gradients).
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

class Isqp {
public:
    // What one cycle needs: values and derivatives over all design
    // variables, the active ones, and (both or neither) their bounds.
    struct Inputs {
        const std::vector<scalar>* x = nullptr;
        const std::vector<label>* active = nullptr;
        const std::vector<scalar>* objectiveDerivatives = nullptr;
        const std::vector<std::vector<scalar>>* constraintDerivatives = nullptr;
        const std::vector<scalar>* constraintValues = nullptr;
        const std::vector<scalar>* lowerBounds = nullptr;
        const std::vector<scalar>* upperBounds = nullptr;
        double time = 0;  // for the penalty factor c(t)
    };

    // `coeffs`: updateMethod::coeffsDict("ISQP"). `nVars` design variables,
    // `nActive` of them active, `nConstraints` constraints.
    void read(const io::Dictionary& coeffs, std::size_t nVars, std::size_t nActive, std::size_t nConstraints,
              bool bounds, std::ostream& log);

    // ISQP::computeCorrection: the correction of every design variable,
    // multiplied by `eta` in the first cycle and by etaHessian after.
    std::vector<scalar> computeCorrection(const Inputs& in, scalar eta, std::ostream& log);

    // The correction as finally applied (after the first cycle's scaling to
    // maxInitChange), kept for updateMethodDict.
    // (updateOldCorrection: also the correctionOld of the next cycle.)
    void setCorrection(const std::vector<scalar>& c) {
        correction_ = c;
        correctionOld_ = c;
    }

    // ISQP::writeData: the updateMethodDict entries. `list` formats a
    // scalar list entry value, `num` a scalar.
    std::string writeData(bool etaSet, scalar eta, const std::function<std::string(const std::vector<scalar>&)>& list,
                          const std::function<std::string(scalar)>& num) const;

    label counter() const { return counter_; }
    const std::vector<scalar>& lamdas() const { return lamdas_; }

private:
    using Field = std::vector<scalar>;

    // LBFGS.
    void updateVectors(const Field& derivatives, const Field& derivativesOld);
    void applyDamping(Field& y, Field& s);
    void pivot(std::vector<Field>& list, const Field& f) const;
    Field invHessianVectorProduct(const Field& v, label counter, const Field* diag = nullptr) const;
    Field hessianVectorProduct(const Field& v, label counter) const;
    Field hessianDiag() const;
    std::vector<scalar> lbfgsInverseM(label nSteps, scalar delta) const;

    // ISQP.
    void updateYS();
    void initialize();
    void zeroUpdates();
    void solveSubproblem(std::ostream& log);
    void computeNewtonDirection();
    void solveDeltaPEqn();
    void cgForDeltaP(const Field& FDx);
    Field matrixVectorProduct(const Field& v) const;
    Field preconVectorProduct(const Field& v, std::unique_ptr<Field>& precon) const;
    Field diagPreconditioner() const;
    Field shermanMorrisonPrecon(const Field& v) const;
    scalar lineSearch();
    void updateSolution(scalar step);
    Field computeResiduals() const;
    Field resFL() const;
    Field resFGs() const;
    Field resFlamda() const;
    Field resFls() const;
    Field resFus() const;
    Field resFlTilda() const;
    Field resFuTilda() const;
    Field resFExtraVars() const;
    Field resFz() const;
    Field activeOf(const Field& all) const;
    scalar cOfTime() const;

    // Settings.
    label nPrevSteps_ = 10;
    bool useSDamping_ = false, useYDamping_ = false;
    scalar etaHessian_ = 1;
    bool includeBounds_ = false, includeExtraVars_ = false;
    scalar epsMin_ = 1e-7;
    label maxNewtonIters_ = 1000, maxLineSearchIters_ = 10, maxDxIters_ = 1000;
    scalar relTol_ = 0.01;
    enum class Precon { diag, invHessian, ShermanMorrison } precon_ = Precon::diag;
    scalar cRed_ = 1;
    std::shared_ptr<fv::Function1<scalar>> c_;

    // Persistent state.
    label counter_ = 0;
    std::ostream* log_ = nullptr;  // during solveSubproblem
    bool debug_ = false;           // VELA_ISQP_DEBUG: OpenFOAM's ISQP debug lines
    std::vector<Field> y_, s_;
    Field derivativesOld_, correctionOld_, correction_;
    std::vector<Field> constraintDerivativesOld_;
    Field lamdas_;

    // This cycle's inputs.
    const Inputs* in_ = nullptr;
    Field objective_;          // objective derivatives over the active variables
    std::vector<Field> cAct_;  // constraint derivatives over the active variables
    Field cValues_, x_, xMin_, xMax_;
    double time_ = 0;

    // Subproblem unknowns and their updates.
    Field p_, gs_, lTilda_, ls_, uTilda_, us_, extraVars_, z_;
    Field deltaP_, deltaLamda_, deltaGs_, deltaLTilda_, deltaLs_, deltaUTilda_, deltaUs_, deltaExtraVars_, deltaZ_;
    scalar eps_ = 1;
};

}  // namespace vela::solvers
