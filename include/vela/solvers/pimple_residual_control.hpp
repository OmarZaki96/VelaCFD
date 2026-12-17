// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// PIMPLE outer-corrector convergence control (`residualControl` in the
// PIMPLE dictionary), with the semantics of OpenFOAM v1912's pimpleControl:
//  - no check on the first outer iteration, nor once the last one
//    (nOuterCorrectors) is reached;
//  - before outer iteration k >= 2, every solved field with an entry
//    { tolerance; relTol; } is checked on the initial residual of its LAST
//    solve in this time step (vectors: the largest component): below
//    `tolerance`, or (from k = 3) below relTol times the initial residual
//    of its FIRST solve stored at k = 2;
//  - when all checked fields pass, iteration k is the final one
//    ("PIMPLE: iteration k"), after which the loop reports
//    "PIMPLE: converged in k iterations"; without convergence it stops
//    after nOuterCorrectors with "PIMPLE: not converged within ...".
#pragma once

#include <map>
#include <ostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "vela/io/dictionary.hpp"
#include "vela/linalg/solver.hpp"

namespace vela::solvers {

class PimpleResidualControl {
public:
    using Performance = std::map<std::string, std::vector<std::vector<linalg::SolverPerformance>>>;

    // `pimple`: the PIMPLE dictionary (read at every time step, as v1912).
    PimpleResidualControl(const io::Dictionary& pimple, label nOuter) : nOuter_(nOuter) {
        rc_ = pimple.findDict("residualControl");
        if (rc_ && rc_->empty()) rc_ = nullptr;
        if (rc_) {
            for (const io::Entry* e : rc_->entries()) {
                rc_->findEntry(e->keyword(), false, false);  // read, as v1912 reads them all
                if (!e->isDict())
                    throw std::runtime_error(rc_->path() + ": residual data for " + e->keyword() +
                                             " must be specified as a dictionary");
                Tol t;
                t.abs = e->dict().get<scalar>("tolerance");
                t.rel = e->dict().get<scalar>("relTol");
                tols_[e->keyword()] = t;
            }
        }
    }

    bool active() const { return rc_ != nullptr; }

    // v1912's "PIMPLE: max iterations = N" header lines (printed once).
    void logHeader(std::ostream& log) const {
        if (nOuter_ <= 1) return;
        if (!rc_) return;
        log << "PIMPLE: max iterations = " << nOuter_ << "\n";
        for (const io::Entry* e : rc_->entries()) {
            const Tol& t = tols_.at(e->keyword());
            log << "    field " << e->keyword() << "\t: relTol " << t.rel << ", tolerance " << t.abs << "\n";
        }
    }

    // Whether outer iteration `corr` (1-based, before it runs) is the
    // final one because the criteria are met. `perf`: this time step's
    // solves so far.
    bool satisfied(label corr, const Performance& perf) {
        if (corr == 1 || !rc_ || corr == nOuter_) return false;
        const bool storeIni = corr == 2;
        bool checked = false, achieved = true;
        for (const auto& [field, solves] : perf) {
            if (solves.empty()) continue;
            const io::Entry* e = rc_->findEntry(field, false, true, false);
            if (!e) continue;
            Tol& t = tols_[e->keyword()];
            const scalar first = maxInitial(solves.front()), last = maxInitial(solves.back());
            checked = true;
            const bool absCheck = last < t.abs;
            bool relCheck = false;
            if (storeIni) {
                t.initial = first;
            } else {
                relCheck = last / (t.initial + kRootVSmall) < t.rel;
            }
            achieved = achieved && (absCheck || relCheck);
        }
        return checked && achieved;
    }

private:
    // OpenFOAM's ROOTVSMALL.
    static constexpr scalar kRootVSmall = sizeof(scalar) == 8 ? scalar(1e-150) : scalar(1e-18);
    static scalar maxInitial(const std::vector<linalg::SolverPerformance>& cmpts) {
        scalar m = 0;
        for (const auto& c : cmpts) m = c.initialResidual > m ? c.initialResidual : m;
        return m;
    }
    struct Tol {
        scalar abs = 0, rel = 0, initial = 0;
    };
    const io::Dictionary* rc_ = nullptr;
    std::map<std::string, Tol> tols_;
    label nOuter_;
};

}  // namespace vela::solvers
