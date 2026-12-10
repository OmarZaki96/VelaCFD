// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0

#include "time_selector.hpp"

#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <ostream>

namespace vela::utilities {

namespace {

bool equalish(double a, double b) { return std::abs(a - b) <= 1e-300; }  // OpenFOAM equal(): VSMALL

struct Range {
    enum Kind { none, single, ge, le, between, always } kind = none;
    double lo = 0, hi = 0;
    bool matches(double v) const {
        switch (kind) {
            case single:
                return equalish(v, lo);
            case ge:
                return v >= lo;
            case le:
                return v <= hi;
            case between:
                return v >= lo && v <= hi;
            case always:
                return true;
            default:
                return false;
        }
    }
};

bool readNumber(const std::string& s, double& v) {
    if (s.empty()) return false;
    char* end = nullptr;
    errno = 0;
    v = std::strtod(s.c_str(), &end);
    if (end == s.c_str() || errno == ERANGE) return false;
    while (*end == ' ' || *end == '\t' || *end == '\n' || *end == '\r') ++end;
    return *end == '\0';
}


// scalarRange::parse; false for an item OpenFOAM reports as bad.
bool parseRange(const std::string& item, Range& r) {
    r = Range{};
    const std::size_t colon = item.find(':');
    double a = 0, b = 0;
    if (colon == std::string::npos) {
        if (item.size() >= 4) {
            // The only Switch words of four or more letters.
            if (item == "true") return r.kind = Range::always, true;
            if (item == "false" || item == "none") return true;
        }
        if (readNumber(item, a)) r.kind = Range::single, r.lo = r.hi = a;
    } else if (item.find(':', colon + 1) != std::string::npos) {
        return false;
    } else if (colon == 0) {
        if (readNumber(item.substr(1), b)) r.kind = Range::le, r.hi = b;
    } else if (colon == item.size() - 1) {
        if (readNumber(item.substr(0, colon), a)) r.kind = Range::ge, r.lo = a;
    } else if (readNumber(item.substr(0, colon), a) && readNumber(item.substr(colon + 1), b)) {
        if (a > b) {
            r.kind = Range::none;
        } else if (equalish(a, b)) {
            r.kind = Range::single, r.lo = r.hi = a;
        } else {
            r.kind = Range::between, r.lo = a, r.hi = b;
        }
    }
    return r.kind != Range::none;
}

std::vector<Range> parseRanges(const std::string& text, std::ostream* info) {
    std::vector<Range> out;
    std::string item;
    auto flush = [&] {
        if (item.empty()) return;
        Range r;
        if (parseRange(item, r)) {
            out.push_back(r);
        } else if (info) {
            *info << "Bad scalar-range while parsing: \"" << item << "\"\n";
        }
        item.clear();
    };
    for (char c : text) {
        if (c == ' ' || c == ',' || c == ';') {
            flush();
        } else {
            item += c;
        }
    }
    flush();
    return out;
}

}  // namespace

std::vector<io::TimeDir> selectTimeDirs(const std::string& caseDir, const TimeOptions& o, std::ostream* info) {
    const std::vector<io::TimeDir> times = io::listTimes(caseDir);
    if (times.empty()) return times;
    std::vector<char> take(times.size(), 1);
    long zeroIdx = -1;
    for (std::size_t i = 0; i < times.size(); ++i) {
        if (times[i].value == 0) {
            zeroIdx = static_cast<long>(i);
            break;
        }
    }
    if (o.latest) take.assign(times.size(), 0);
    if (o.time) {
        const std::vector<Range> ranges = parseRanges(o.ranges, info);
        take.assign(times.size(), 0);
        for (std::size_t i = 0; i < times.size(); ++i)
            for (const Range& r : ranges) take[i] = take[i] || r.matches(times[i].value);
        for (const Range& r : ranges) {
            if (r.kind != Range::single) continue;
            // The nearest time (the first of equally near ones).
            long best = -1;
            double d = 1e15;
            for (std::size_t i = 0; i < times.size(); ++i) {
                const double diff = std::abs(times[i].value - r.lo);
                if (diff < d) d = diff, best = static_cast<long>(i);
            }
            if (best >= 0) take[static_cast<std::size_t>(best)] = 1;
        }
    }
    if (o.latest) take.back() = 1;
    if (zeroIdx >= 0) {
        if (o.noZero) {
            take[static_cast<std::size_t>(zeroIdx)] = 0;
        } else if (o.withZeroOption) {
            take[static_cast<std::size_t>(zeroIdx)] = o.withZero;
        }
    }
    std::vector<io::TimeDir> out;
    for (std::size_t i = 0; i < times.size(); ++i)
        if (take[i]) out.push_back(times[i]);
    return out;
}

}  // namespace vela::utilities
