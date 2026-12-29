// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Per-kernel timing for VELA_PROFILE=2 (see memory.hpp).
#include <cxxabi.h>

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

#include "vela/core/env.hpp"
#include "vela/core/memory.hpp"

namespace vela {

namespace {
// Shortens a demangled type or function name: drops template arguments and
// parameter lists, keeping the enclosing function of a lambda.
std::string shortName(const char* mangled) {
    int status = 0;
    char* d = abi::__cxa_demangle(mangled, nullptr, nullptr, &status);
    std::string full = status == 0 && d ? d : mangled;
    std::free(d);
    std::string out;
    int angle = 0, paren = 0;
    for (char c : full) {
        if (c == '<') ++angle;
        if (c == '(') ++paren;
        if (angle == 0 && paren == 0) out += c;
        if (c == '>' && angle > 0) --angle;
        if (c == ')' && paren > 0) --paren;
    }
    // Nested lambda wrappers from nvcc (__nv_dl_wrapper_t) carry the useful
    // name in their template arguments; fall back to the full name then.
    if (out.find("vela::") == std::string::npos) out = full.substr(0, 200);
    return out;
}

struct Stat {
    long long count = 0;
    double seconds = 0;
    double maxSeconds = 0;
};
std::map<std::string, Stat>& stats() {
    static thread_local std::map<std::string, Stat> s;
    return s;
}
std::map<const char*, std::string>& nameCache() {
    static thread_local std::map<const char*, std::string> s;
    return s;
}
std::string& currentTag() {
    static thread_local std::string t;
    return t;
}
}  // namespace

namespace prof {
int level() {
    static const int l = [] {
        return static_cast<int>(env::integer("VELA_PROFILE", 0, 0));
    }();
    return l;
}

bool kernelTiming() { return level() >= 2; }

bool graphsDisabled() { return level() >= 3; }

ScopedTag::ScopedTag(std::string tag) {
    if (!kernelTiming()) return;
    active_ = true;
    previous_ = std::move(currentTag());
    currentTag() = std::move(tag);
}

ScopedTag::~ScopedTag() {
    if (active_) currentTag() = std::move(previous_);
}

void record(const char* name, double seconds) {
    auto& cache = nameCache();
    auto it = cache.find(name);
    if (it == cache.end()) it = cache.emplace(name, shortName(name)).first;
    const std::string& tag = currentTag();
    Stat& st = stats()[tag.empty() ? it->second : tag + ": " + it->second];
    ++st.count;
    st.seconds += seconds;
    if (seconds > st.maxSeconds) st.maxSeconds = seconds;
}

void report(std::ostream& os, double perDivisor, const char* perWhat, int top) {
    std::vector<std::pair<std::string, Stat>> v(stats().begin(), stats().end());
    std::sort(v.begin(), v.end(), [](const auto& a, const auto& b) { return a.second.seconds > b.second.seconds; });
    double total = 0;
    for (const auto& e : v) total += e.second.seconds;
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.4g", total);
    os << "Kernel timing (VELA_PROFILE=2; each operation waits for the device; total " << buf << " s):\n";
    os << "      total s   calls/" << perWhat << "   us/call    max us  name\n";
    for (int i = 0; i < static_cast<int>(v.size()) && i < top; ++i) {
        const Stat& st = v[i].second;
        char line[160];
        std::snprintf(line, sizeof(line), "    %9.4f %12.1f %9.1f %9.1f  ", st.seconds, st.count / perDivisor,
                      1e6 * st.seconds / static_cast<double>(st.count), 1e6 * st.maxSeconds);
        os << line << v[i].first << "\n";
    }
}
}  // namespace prof

}  // namespace vela
