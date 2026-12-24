// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Advisory notice for steady runs that end before meeting residualControl
// (see vela/solvers/steady_residual_notice.hpp).

#include "vela/solvers/steady_residual_notice.hpp"

#include <algorithm>
#include <cstdio>

#include "vela/io/dictionary.hpp"

namespace vela::solvers {

namespace {
std::string sci(double x) {
    char b[32];
    std::snprintf(b, sizeof b, "%.2e", x);
    return b;
}
}  // namespace

void SteadyResidualHistory::record(const io::Dictionary* rc, const std::map<std::string, scalar>& residuals) {
    if (!rc) return;
    for (const auto& [field, res] : residuals) {
        const io::Entry* e = rc->findEntry(field);
        if (!e || !e->isStream()) continue;
        target_[field] = static_cast<double>(rc->get<scalar>(field));
        history_[field].push_back(static_cast<double>(res));
    }
}

void SteadyResidualHistory::report(std::ostream& log, const std::string& where) const {
    struct Unmet {
        std::string field;
        double last, target, earlier;
        std::size_t span;
    };
    std::vector<Unmet> unmet;
    for (const auto& [field, h] : history_) {
        const double target = target_.at(field);
        if (h.empty() || h.back() < target) continue;
        // The change over the last tenth of the run (at least one iteration).
        const std::size_t span = std::max<std::size_t>(1, h.size() / 10);
        const std::size_t i0 = h.size() > span ? h.size() - 1 - span : 0;
        unmet.push_back({field, h.back(), target, h[i0], h.size() - 1 - i0});
    }
    if (unmet.empty()) return;
    std::sort(unmet.begin(), unmet.end(),
              [](const Unmet& a, const Unmet& b) { return a.last / a.target > b.last / b.target; });
    log << "--> VelaCFD notice: the steady run reached its end time without meeting residualControl (" << where
        << "). Last initial residuals above their targets:\n";
    bool stalled = false;
    for (const Unmet& u : unmet) {
        log << "    " << u.field << " " << sci(u.last) << " (target " << sci(u.target);
        if (u.span > 0) {
            log << "; " << sci(u.earlier) << " " << u.span << (u.span == 1 ? " iteration" : " iterations")
                << " earlier";
            // Not falling over the last tenth of the run.
            if (u.last >= 0.95 * u.earlier) {
                log << ", not falling";
                stalled = true;
            }
        }
        log << ")";
        log << "\n";
    }
    log << "    The fields written are not converged. Run longer (a later endTime)";
    if (stalled)
        log << ", or solve the stalled fields more tightly (a smaller relTol, or a sequentialDILU/DIC preconditioner)";
    log << ".\n";
}

}  // namespace vela::solvers
