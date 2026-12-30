// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#pragma once

// Bridges system/fvSchemes and system/fvSolution dictionaries to the fv and
// linalg settings structs, with OpenFOAM's lookup and default rules.

#include <functional>
#include <string>

#include "vela/fv/schemes.hpp"
#include "vela/io/dictionary.hpp"
#include "vela/linalg/solver.hpp"

namespace vela::fv {

// Scheme lookup by OpenFOAM term name ("div(phi,U)", "grad(p)", ...),
// falling back to each section's "default" entry.
class FvSchemes {
public:
    explicit FvSchemes(const io::Dictionary& dict) : dict_(&dict) {}

    GradScheme grad(const std::string& term) const;
    // The gradient a div scheme of `field` uses: its own named one
    // (linearUpwind <name>, looked up in gradSchemes, as every OpenFOAM
    // flavour does), else grad(<field>).
    GradScheme divGrad(const DivScheme& ds, const std::string& field) const {
        return grad(ds.interp.gradName.empty() ? "grad(" + field + ")" : ds.interp.gradName);
    }
    DivScheme div(const std::string& term) const;
    LaplacianScheme laplacian(const std::string& term) const;
    // -laplacian(gamma, U) of the viscous stress; gamma: "nuEff", "(rho*nuEff)", ...
    LaplacianScheme viscousLaplacian(const std::string& gamma, const std::string& U) const;
    SnGradScheme snGrad(const std::string& term) const;
    DdtScheme ddt(const std::string& term) const;
    // Text of an entry ("bounded Gauss linearUpwind grad(U)").
    std::string entry(const std::string& section, const std::string& term) const;

    const io::Dictionary& dict() const { return *dict_; }
    // The solver time, for schemes with time-varying coefficients
    // (OpenFOAM 13 CrankNicolson ocCoeff Function1).
    void setTimeSource(std::function<double()> t) { time_ = std::move(t); }

private:
    const io::Dictionary* dict_;
    std::function<double()> time_;
};

// Reads one fvSolution/solvers/<field> dictionary (OpenFOAM keywords and
// defaults: tolerance 1e-6, relTol 0, maxIter 1000, ...).
linalg::SolverControls solverControls(const io::Dictionary& dict);

// Relaxation factor of a field ("fields") or equation ("equations"), or a
// negative value if none applies (OpenFOAM relaxField/relaxEquation false).
// When `final` is set (last PIMPLE outer iteration) only "<name>Final" is
// looked up, so that iteration is unrelaxed unless a Final factor matches.
// The time at which Function1 relaxation factors (OpenFOAM v2412) are
// evaluated; the solvers set it every time step.
void setRelaxationTime(double t);
// A steady OpenFOAM 13/14 run: every iteration of the module's PIMPLE loop
// is its final one, so the equations take "<name>Final", then "default" or
// a matching pattern, before "<name>" (the linear solvers do not).
void setFoundationSteadyRelaxation(bool on);
// relaxFactor's `final` for an equation solved outside the module's loop
// (function objects), which takes "<name>" as given.
double relaxFactorAsNamed(const io::Dictionary& fvSolution, const std::string& kind, const std::string& name);
double relaxFactor(const io::Dictionary& fvSolution, const std::string& kind, const std::string& name,
                   bool final = false);

}  // namespace vela::fv
