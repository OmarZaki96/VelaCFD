// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM v2412 shape optimisation with updateMethod ISQP: the bounds of
// the volumetric B-splines design variables (the control point
// coordinates) and the ISQP correction over them.
#include <algorithm>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <vector>

#include "vela/parallel/comm.hpp"
#include "vela/solvers/adjoint_isqp.hpp"
#include "vela/solvers/adjoint_optimisation.hpp"

namespace vela::solvers {

namespace {

scalar comp(const Vec3& v, int d) { return d == 0 ? v.x : d == 1 ? v.y : v.z; }

}  // namespace

// designVariables::readBounds and volumetricBSplinesDesignVariables::
// readBounds: the bound keys of designVariables (carried over into
// meshMovement by the v2412 layout translation).
void AdjointOptimisationSolver::readShapeBounds(const io::Dictionary& mm) {
    nonOverlappingCPs_ = mm.getOrDefault<bool>("nonOverlappingCPs", false);
    updateBounds_ = mm.getOrDefault<bool>("updateBounds", true);
    const char* side[2] = {"lower", "upper"};
    for (int s = 0; s < 2; ++s) {
        ShapeBoundSpec& b = boundSpec_[s];
        const std::string n = side[s];
        if (mm.findEntry(n + "Bounds")) {
            b.list = mm.get<std::vector<scalar>>(n + "Bounds");
            b.hasList = true;
        } else if (mm.findEntry(n + "Bound")) {
            b.value = mm.get<scalar>(n + "Bound");
            b.hasScalar = true;
        }
        if (mm.findEntry(n + "CPBounds")) {
            const std::vector<scalar> v = mm.get<std::vector<scalar>>(n + "CPBounds");
            if (v.size() != 3) throw std::runtime_error("optimisationDict: " + n + "CPBounds is not a vector");
            b.cp = Vec3{v[0], v[1], v[2]};
            b.hasCP = true;
        }
    }
    boundsRead_ = true;
    // (with the morphing boxes already built, the bounds start now)
    if (!boxes_.empty()) initShapeBounds();
}

std::vector<scalar> AdjointOptimisationSolver::shapeDesignVariables() const {
    // noConstraint: the design variables are the control point coordinates.
    std::vector<scalar> x;
    for (const auto& box : boxes_)
        for (const Vec3& c : box.controlPoints()) x.insert(x.end(), {c.x, c.y, c.z});
    return x;
}

void AdjointOptimisationSolver::initShapeBounds() {
    boundsInit_ = true;
    const std::size_t nv = shapeDesignVariables().size();
    for (int s = 0; s < 2; ++s) {
        const ShapeBoundSpec& spec = boundSpec_[s];
        std::vector<scalar>& b = s == 0 ? dvLower_ : dvUpper_;
        b.clear();
        if (spec.hasList) {
            if (spec.list.size() != nv)
                throw std::runtime_error("optimisationDict: inconsistent dimensions for " +
                                         std::string(s == 0 ? "lower" : "upper") + "Bounds (" +
                                         std::to_string(spec.list.size()) + ") and design variables (" +
                                         std::to_string(nv) + ")");
            b = spec.list;
        } else if (spec.hasScalar) {
            b.assign(nv, spec.value);
        }
        // The control point bounds, else (nonOverlappingCPs) half the mean
        // control point spacing of each box direction about each point.
        const scalar sign = s == 0 ? -1 : 1;
        if (spec.hasCP) {
            b.resize(nv);
            for (std::size_t i = 0; i < nv; i += 3) {
                b[i] = spec.cp.x;
                b[i + 1] = spec.cp.y;
                b[i + 2] = spec.cp.z;
            }
        } else if (nonOverlappingCPs_) {
            b.assign(nv, 0);
            std::size_t at = 0;
            for (const auto& box : boxes_) {
                const std::vector<Vec3>& cps = box.controlPoints();
                scalar dist[3];
                for (int d = 0; d < 3; ++d) {
                    scalar lo = comp(cps[0], d), hi = lo;
                    for (const Vec3& c : cps) {
                        lo = std::min(lo, comp(c, d));
                        hi = std::max(hi, comp(c, d));
                    }
                    dist[d] = (hi - lo) / scalar(box.nCPsDir(d) - 1);
                }
                for (const Vec3& c : cps)
                    for (int d = 0; d < 3; ++d) b[at++] = comp(c, d) + sign * scalar(0.5) * dist[d];
            }
        }
    }
}

// noConstraint::updateBounds (after each design update, with
// nonOverlappingCPs and updateBounds): each bound halfway to the
// neighbouring control point of the moved box.
void AdjointOptimisationSolver::updateShapeBounds() {
    if (!nonOverlappingCPs_ || !updateBounds_ || dvLower_.empty() || dvUpper_.empty()) return;
    std::size_t passed = 0;
    for (const auto& box : boxes_) {
        const std::vector<Vec3>& cps = box.controlPoints();
        const label n[3] = {box.nCPsDir(0), box.nCPsDir(1), box.nCPsDir(2)};
        const auto at = [&](label cp, int d) { return passed + static_cast<std::size_t>(3 * cp + d); };
        // Interior points: both bounds, in every direction.
        for (label k = 1; k < n[2] - 1; ++k)
            for (label j = 1; j < n[1] - 1; ++j)
                for (label i = 1; i < n[0] - 1; ++i) {
                    const label cp = box.cpIndex(i, j, k);
                    for (int d = 0; d < 3; ++d) {
                        const label prev = box.cpIndex(i - (d == 0), j - (d == 1), k - (d == 2));
                        const label next = box.cpIndex(i + (d == 0), j + (d == 1), k + (d == 2));
                        dvLower_[at(cp, d)] = scalar(0.5) * (comp(cps[prev], d) + comp(cps[cp], d));
                        dvUpper_[at(cp, d)] = scalar(0.5) * (comp(cps[next], d) + comp(cps[cp], d));
                    }
                }
        // Points on the two faces normal to each box direction (v2412
        // visits indices 1 to n - 3 of the other directions): as v2412
        // updates them, only the lower bound along that direction, on its
        // last face.
        for (int b = 0; b < 3; ++b) {
            if (n[b] < 2) continue;
            label lo[3] = {1, 1, 1}, hi[3] = {n[0] - 2, n[1] - 2, n[2] - 2};
            lo[b] = n[b] - 1;
            hi[b] = n[b];
            for (label k = lo[2]; k < hi[2]; ++k)
                for (label j = lo[1]; j < hi[1]; ++j)
                    for (label i = lo[0]; i < hi[0]; ++i) {
                        const label cp = box.cpIndex(i, j, k);
                        const label prev = box.cpIndex(i - (b == 0), j - (b == 1), k - (b == 2));
                        dvLower_[at(cp, b)] = scalar(0.5) * (comp(cps[prev], b) + comp(cps[cp], b));
                    }
        }
        passed += static_cast<std::size_t>(3 * box.nCPs());
    }
}

// v2412 constructs ISQP with the update method, so its whole (zero)
// state is written at the first write time, before any update.
void AdjointOptimisationSolver::ensureShapeIsqp() {
    if (isqp_) return;
    if (!boundsInit_) initShapeBounds();
    const bool bounds = !dvLower_.empty() && !dvUpper_.empty();
    isqp_ = std::make_shared<Isqp>();
    isqp_->read(*isqpCoeffs_, shapeDesignVariables().size(), activeDesignVars_.size(),
                static_cast<std::size_t>(nConstraintValues()), bounds, log_);
}

std::vector<scalar> AdjointOptimisationSolver::shapeIsqpCorrection() {
    ensureShapeIsqp();
    const std::vector<scalar> x = shapeDesignVariables();
    const bool bounds = !dvLower_.empty() && !dvUpper_.empty();
    Isqp::Inputs in;
    in.x = &x;
    in.active = &activeDesignVars_;
    in.objectiveDerivatives = &objectiveSens_;
    in.constraintDerivatives = &constraintSens_;
    in.constraintValues = &constraintValues_;
    if (bounds) {
        in.lowerBounds = &dvLower_;
        in.upperBounds = &dvUpper_;
    }
    in.time = time_->value();
    return isqp_->computeCorrection(in, eta_, log_);
}

// volumetricBSplinesDesignVariables::writeData: the bounds after the design
// variables, and (writeBounds) each box's bounds as
// optimisation/controlPoints/<box><lower|upper>Bounds<time>.csv.
void AdjointOptimisationSolver::writeShapeBounds(std::string& file, const io::WriteOptions& o) const {
    const auto entry = [](const std::string& key) {
        std::string k = key;
        k.resize(std::max<std::size_t>(16, key.size() + 1), ' ');
        return k;
    };
    const std::string tn = time_->timeName();
    const char* names[2] = {"lowerBounds", "upperBounds"};
    for (int s = 0; s < 2; ++s) {
        const std::vector<scalar>& b = s == 0 ? dvLower_ : dvUpper_;
        if (b.empty()) continue;
        file += entry(names[s]) + v2412ScalarList(b, o, false) + ";\n";
        std::filesystem::create_directories(case_.dir() + "/optimisation/controlPoints");
        std::size_t passed = 0;
        for (const auto& box : boxes_) {
            const label nU = box.nCPsDir(0), nV = box.nCPsDir(1);
            std::string csv = "\"Points : 0\", \"Points : 1\", \"Points : 2\",\"i\", \"j\", \"k\"\n";
            for (label cp = 0; cp < box.nCPs(); ++cp) {
                const label k = cp / (nU * nV), j = (cp - k * nU * nV) / nU, i = cp - k * nU * nV - j * nU;
                const std::size_t a = passed + static_cast<std::size_t>(3 * cp);
                csv += num(b[a]) + ", " + num(b[a + 1]) + ", " + num(b[a + 2]) + ", " + std::to_string(i) + ", " +
                       std::to_string(j) + ", " + std::to_string(k) + "\n";
            }
            io::writeFileContents(case_.dir() + "/optimisation/controlPoints/" + box.name() + names[s] + tn + ".csv",
                                  csv, false);
            passed += static_cast<std::size_t>(3 * box.nCPs());
        }
    }
}

// designVariablesUpdate::checkConvergence: after a design update (and, with
// a fixed step, the primal solutions of the new design). True when a
// criterion is met with the constraints satisfied: the run stops.
bool AdjointOptimisationSolver::checkConvergenceV2412(const std::vector<scalar>& correction) {
    if (!convergence_.designVariables && !convergence_.objective) return false;
    constexpr scalar small = 1e-15;  // OpenFOAM's SMALL
    bool converged = false;
    if (convergence_.designVariables) {
        const std::vector<scalar> x = shapeDesignVariables();
        scalar mx = 0;
        for (label a : activeDesignVars_) {
            const auto i = static_cast<std::size_t>(a);
            mx = std::max(mx, std::abs(correction[i]) / (std::abs(x[i]) + small));
        }
        mx = parallel::max(mx);
        log_ << "Max. scaled correction of the design variables = " << num(mx) << "\n";
        if (mx < convergence_.designVariablesTol) {
            log_ << "\tDesign variables have converged \n";
            converged = true;
        }
    }
    if (convergence_.objective && objectiveOldSet_) {
        // (computeObjectiveValue: the update method keeps its constraint
        // values)
        const std::vector<scalar> constraints = constraintValues_;
        const scalar objective = objectiveAndConstraintValues();
        constraintValues_ = constraints;
        const scalar rel = std::abs(objective - objectiveOld_) / (std::abs(objectiveOld_) + small);
        log_ << "Relative change of the objective value = " << num(rel) << "\n";
        if (rel < convergence_.objectiveTol) {
            log_ << "\tObjective function has converged \n";
            converged = true;
        }
    }
    scalar feasibility = 0;
    for (scalar c : constraintValues_) feasibility += c >= 0 ? c : 0;
    log_ << "Feasibility = " << num(feasibility) << "\n";
    if (converged && feasibility < convergence_.feasibilityTol) {
        log_ << "Stopping criteria met and all constraints satisfied.\nOptimisation has converged, stopping ...\n\n";
        return true;
    }
    return false;
}

}  // namespace vela::solvers
