// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Exact floating-point expansion arithmetic (error-free sums and
// products) for the robust geometric predicates of Vela's Delaunay
// triangulations. An expansion is a sum of non-overlapping doubles stored
// in increasing magnitude; its sign is that of the last non-zero one.
#pragma once

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <vector>

namespace vela::utilities::delaunay::exact {

// An expansion's components: up to 48 kept inline (the predicates'
// expansions mostly fit), more on the heap.
class Exp {
public:
    Exp() = default;
    Exp(std::initializer_list<double> l) {
        for (double x : l) push_back(x);
    }
    Exp(const Exp& o) { assign(o); }
    Exp& operator=(const Exp& o) {
        if (this != &o) {
            n_ = 0;
            heap_.clear();
            assign(o);
        }
        return *this;
    }
    Exp(Exp&& o) noexcept : n_(o.n_), heap_(std::move(o.heap_)) {
        if (n_ <= kInline) std::copy(o.buf_, o.buf_ + n_, buf_);
        o.n_ = 0;
    }
    Exp& operator=(Exp&& o) noexcept {
        n_ = o.n_;
        heap_ = std::move(o.heap_);
        if (n_ <= kInline) std::copy(o.buf_, o.buf_ + n_, buf_);
        o.n_ = 0;
        return *this;
    }
    void reserve(std::size_t n) {
        if (n > kInline) heap_.reserve(n);
    }
    void push_back(double x) {
        if (n_ < kInline) {
            buf_[n_++] = x;
            return;
        }
        if (n_ == kInline) heap_.assign(buf_, buf_ + kInline);
        heap_.push_back(x);
        ++n_;
    }
    std::size_t size() const { return n_; }
    bool empty() const { return n_ == 0; }
    const double* data() const { return n_ <= kInline ? buf_ : heap_.data(); }
    double operator[](std::size_t i) const { return data()[i]; }
    const double* begin() const { return data(); }
    const double* end() const { return data() + n_; }

private:
    static constexpr std::size_t kInline = 48;
    void assign(const Exp& o) {
        for (double x : o) push_back(x);
    }
    std::size_t n_ = 0;
    double buf_[kInline];
    std::vector<double> heap_;
};

inline void twoSum(double a, double b, double& x, double& y) {
    x = a + b;
    const double bv = x - a;
    const double av = x - bv;
    y = (a - av) + (b - bv);
}

inline void twoProd(double a, double b, double& x, double& y) {
    x = a * b;
    y = std::fma(a, b, -x);
}

inline Exp grow(const Exp& e, double b) {
    Exp out;
    out.reserve(e.size() + 1);
    double q = b;
    for (double ei : e) {
        double s, h;
        twoSum(q, ei, s, h);
        if (h != 0) out.push_back(h);
        q = s;
    }
    if (q != 0 || out.empty()) out.push_back(q);
    return out;
}

// The sum of two expansions: their components merged by magnitude, then
// summed in one pass with zero elimination (Shewchuk 1997, fast expansion
// sum; exact with round-to-nearest-even).
inline Exp add(const Exp& e, const Exp& f) {
    if (e.empty()) return f;
    if (f.empty()) return e;
    Exp g;
    g.reserve(e.size() + f.size());
    std::size_t i = 0, j = 0;
    while (i < e.size() && j < f.size()) g.push_back(std::fabs(f[j]) < std::fabs(e[i]) ? f[j++] : e[i++]);
    while (i < e.size()) g.push_back(e[i++]);
    while (j < f.size()) g.push_back(f[j++]);
    if (g.size() == 1) return g;
    Exp out;
    out.reserve(g.size());
    double q = g[1] + g[0];
    double hh = g[0] - (q - g[1]);
    if (hh != 0) out.push_back(hh);
    for (std::size_t k = 2; k < g.size(); ++k) {
        double s;
        twoSum(q, g[k], s, hh);
        if (hh != 0) out.push_back(hh);
        q = s;
    }
    if (q != 0 || out.empty()) out.push_back(q);
    return out;
}

inline Exp scale(const Exp& e, double b) {
    Exp out;
    if (e.empty()) return out;
    double q, h;
    twoProd(e[0], b, q, h);
    if (h != 0) out.push_back(h);
    for (std::size_t i = 1; i < e.size(); ++i) {
        double t1, t0;
        twoProd(e[i], b, t1, t0);
        double q2;
        twoSum(q, t0, q2, h);
        if (h != 0) out.push_back(h);
        twoSum(t1, q2, q, h);
        if (h != 0) out.push_back(h);
    }
    if (q != 0 || out.empty()) out.push_back(q);
    return out;
}

inline Exp mul(const Exp& e, const Exp& f) {
    if (f.empty()) return Exp{0.0};
    Exp r = scale(e, f[0]);
    for (std::size_t i = 1; i < f.size(); ++i) r = add(r, scale(e, f[i]));
    return r;
}

inline Exp diff(double a, double b) {
    double x, y;
    twoSum(a, -b, x, y);
    if (y == 0) return Exp{x};
    return Exp{y, x};
}

inline int signOf(const Exp& e) {
    for (std::size_t i = e.size(); i-- > 0;)
        if (e[i] != 0) return e[i] > 0 ? 1 : -1;
    return 0;
}

}  // namespace vela::utilities::delaunay::exact
