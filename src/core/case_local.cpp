// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/core/case_local.hpp"

#include <mutex>
#include <utility>

namespace vela {
namespace detail {

namespace {
struct Registry {
    std::mutex mutex;
    std::vector<std::pair<CaseLocalMaker, const void*>> entries;
};
Registry& registry() {
    static Registry r;
    return r;
}
}  // namespace

std::size_t registerCaseLocal(CaseLocalMaker make, const void* init) {
    Registry& r = registry();
    const std::lock_guard<std::mutex> lock(r.mutex);
    r.entries.emplace_back(make, init);
    return r.entries.size() - 1;
}

}  // namespace detail

CaseFrame::CaseFrame() {
    detail::Registry& r = detail::registry();
    const std::lock_guard<std::mutex> lock(r.mutex);
    slots_.reserve(r.entries.size());
    for (const auto& [make, init] : r.entries) slots_.push_back(make(init));
}

}  // namespace vela
