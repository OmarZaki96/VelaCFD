// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Typed reading of primitive entries ("1e-05", "(0 0 1)", "on", ...).
#pragma once

#include <array>
#include <cstdint>
#include <string>
#include <type_traits>
#include <vector>

#include "vela/core/config.hpp"
#include "vela/core/tensor.hpp"
#include "vela/core/vector.hpp"
#include "vela/io/token.hpp"

namespace vela::io {

// Cursor over a token list with error reporting.
class TokenStream {
public:
    TokenStream(const TokenList& tokens, std::string context) : toks_(&tokens), context_(std::move(context)) {}

    bool eof() const { return pos_ >= toks_->size(); }
    const Token& peek() const;
    const Token& next();
    std::size_t position() const { return pos_; }
    void seek(std::size_t p) { pos_ = p; }
    std::size_t remaining() const { return toks_->size() - pos_; }

    void expectPunct(char c);
    void expectEnd() const;
    [[noreturn]] void error(const std::string& msg) const;

private:
    const TokenList* toks_;
    std::size_t pos_ = 0;
    std::string context_;
};

// Physical dimensions [kg m s K mol A cd].
struct DimensionSet {
    std::array<double, 7> exponents{};

    bool operator==(const DimensionSet& o) const { return exponents == o.exponents; }
    bool operator!=(const DimensionSet& o) const { return !(*this == o); }
    bool dimensionless() const;
    // "[0 2 -1 0 0 0 0]"
    std::string toString() const;
};

// ---- readValue overloads -----------------------------------------------------

void readValue(TokenStream& ts, double& v);
void readValue(TokenStream& ts, float& v);
void readValue(TokenStream& ts, std::int32_t& v);
void readValue(TokenStream& ts, std::int64_t& v);
// `long` where it is a type of its own (32 bits on Windows): read as 64 bits.
template <class L, std::enable_if_t<std::is_same_v<L, long> && !std::is_same_v<long, std::int64_t> &&
                                        !std::is_same_v<long, std::int32_t>,
                                    int> = 0>
void readValue(TokenStream& ts, L& v) {
    std::int64_t x = 0;
    readValue(ts, x);
    v = static_cast<long>(x);
}
// Accepts on/off, yes/no, true/false, y/n, t/f, none, 0/1.
void readValue(TokenStream& ts, bool& v);
// Word or quoted string.
void readValue(TokenStream& ts, std::string& v);
void readValue(TokenStream& ts, DimensionSet& v);
// "(x y z)"
void readValue(TokenStream& ts, Vec3& v);
// (xx xy xz yy yz zz)
void readValue(TokenStream& ts, SymmTensor& v);

template <class T, std::size_t N>
void readValue(TokenStream& ts, std::array<T, N>& v) {
    ts.expectPunct('(');
    for (auto& x : v) readValue(ts, x);
    ts.expectPunct(')');
}

// Lists: "(a b c)", "N(a b c)", "N{a}" and List<T> compound tokens.
template <class T>
void readValue(TokenStream& ts, std::vector<T>& v);

// Parse a bool word. Returns false if `w` is not a recognised switch value.
bool parseSwitch(const std::string& w, bool& out);

// Parse dimensions from tokens starting at '[': either exponents
// "[0 2 -1 0 0 0 0]" (5 or 7 numbers) or units "[m^2/s]" / "[kg/m^3]".
DimensionSet readDimensions(TokenStream& ts);

// Read a "uniform X" / "nonuniform List<T> N(...)" field specification with
// nComponents per value. On return `uniform` tells which form was used and
// `values` holds 1 value (uniform) or N values, interleaved by component.
void readFieldValue(TokenStream& ts, int nComponents, bool& uniform, std::vector<double>& values);
// One value: a number (nComponents 1) or "(x y z ...)".
void readValueTuple(TokenStream& ts, int nComponents, std::vector<double>& out);

}  // namespace vela::io

#include "vela/io/values_impl.hpp"
