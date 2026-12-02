// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Template implementations for values.hpp. Not to be included directly.
#pragma once

#include <type_traits>

namespace vela::io {
namespace detail {

template <class T>
bool fromCompound(const CompoundList& c, std::vector<T>& out) {
    if constexpr (std::is_arithmetic_v<T>) {
        if (c.nComponents != 1) return false;
        const std::size_t n = c.size();
        out.resize(n);
        for (std::size_t i = 0; i < n; ++i)
            out[i] = static_cast<T>(c.isLabel ? static_cast<double>(c.labels[i]) : c.data[i]);
        return true;
    } else if constexpr (std::is_same_v<T, Vec3>) {
        if (c.nComponents != 3 || c.isLabel) return false;
        const std::size_t n = c.size();
        out.resize(n);
        for (std::size_t i = 0; i < n; ++i)
            out[i] = Vec3(static_cast<scalar>(c.data[3 * i]), static_cast<scalar>(c.data[3 * i + 1]),
                          static_cast<scalar>(c.data[3 * i + 2]));
        return true;
    } else {
        return false;
    }
}

}  // namespace detail

template <class T>
void readValue(TokenStream& ts, std::vector<T>& v) {
    v.clear();
    // Optional type prefix, e.g. "List<word> 1(wall)".
    if (ts.peek().isWord() && ts.peek().text.compare(0, 5, "List<") == 0) ts.next();
    const Token& first = ts.peek();
    if (first.isCompound()) {
        const Token& t = ts.next();
        if (!detail::fromCompound(*t.compound, v))
            ts.error("cannot convert " + t.compound->typeName + " to the requested list type");
        return;
    }
    long long count = -1;
    if (first.isLabel()) {
        count = static_cast<long long>(ts.next().labelValue);
        if (count < 0) ts.error("negative list size");
    }
    const Token& open = ts.next();
    if (open.isPunct('{') && count >= 0) {
        T value{};
        readValue(ts, value);
        ts.expectPunct('}');
        v.assign(static_cast<std::size_t>(count), value);
        return;
    }
    if (!open.isPunct('(')) ts.error("expected '(' to start a list, found '" + open.toString() + "'");
    if (count >= 0) v.reserve(static_cast<std::size_t>(count));
    while (!ts.peek().isPunct(')')) {
        T value{};
        readValue(ts, value);
        v.push_back(std::move(value));
    }
    ts.next();  // ')'
    if (count >= 0 && static_cast<long long>(v.size()) != count)
        ts.error("list size mismatch: declared " + std::to_string(count) + ", found " + std::to_string(v.size()));
}

}  // namespace vela::io
