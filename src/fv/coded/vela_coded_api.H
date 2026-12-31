// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// The part of the OpenFOAM programming interface that coded conditions,
// sources and function objects can use in VelaCFD. VelaCFD writes this
// header next to the generated source in <case>/dynamicCode/<name>/ and
// compiles the code with the system C++ compiler. The code runs on the
// host: a condition sees the patch geometry, the time and the adjacent cell
// values (the values it assigns are copied to the device); a source sees
// the cells and the equation; a function object sees the mesh, host copies
// of the fields of the run, and can set the time step and write fields.
//
// Written for VelaCFD from the documented behaviour of the interface; it is
// not OpenFOAM code. Anything not declared here does not compile, and
// VelaCFD reports the compiler's message.
#pragma once

#include <unistd.h>  // (OpenFOAM's POSIX sleep, usleep: codes call them unqualified)

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iterator>
#include <map>
#include <memory>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>
#if __has_include(<unistd.h>)
#include <unistd.h>  // sleep() in code written for OpenFOAM
#endif

#include "vela_coded_abi.h"

namespace Foam {

using scalar = double;
using label = int;
using direction = unsigned char;
// word: a string, also made from a label (word(i) in OpenFOAM code).
class word : public std::string {
public:
    using std::string::string;
    word() = default;
    word(const std::string& s) : std::string(s) {}
    word(std::string&& s) : std::string(std::move(s)) {}
    word(int i) : std::string(std::to_string(i)) {}
    word(long i) : std::string(std::to_string(i)) {}
    word(long long i) : std::string(std::to_string(i)) {}
};
// A path: a string with OpenFOAM's `/` join, name() and path().
class fileName : public std::string {
public:
    using std::string::string;
    fileName() = default;
    fileName(const std::string& s) : std::string(s) {}
    std::string name() const {
        const auto p = rfind('/');
        return p == npos ? std::string(*this) : substr(p + 1);
    }
    fileName path() const {
        const auto p = rfind('/');
        return p == npos ? fileName(".") : fileName(substr(0, p == 0 ? 1 : p));
    }
};
inline fileName operator/(const std::string& a, const std::string& b) {
    if (a.empty()) return fileName(b);
    if (b.empty()) return fileName(a);
    return fileName(a + "/" + b);
}
inline fileName operator/(const char* a, const std::string& b) { return std::string(a) / b; }
inline fileName operator/(const std::string& a, const char* b) { return a / std::string(b); }
inline bool mkDir(const fileName& d) {
    std::error_code e;
    std::filesystem::create_directories(std::filesystem::path(static_cast<const std::string&>(d)), e);
    return !e;
}
inline bool isDir(const fileName& d) { return std::filesystem::is_directory(static_cast<const std::string&>(d)); }
inline bool isFile(const fileName& f) { return std::filesystem::is_regular_file(static_cast<const std::string&>(f)); }
using Switch = bool;

constexpr scalar SMALL = 1e-15;
constexpr scalar VSMALL = 1e-300;
constexpr scalar ROOTVSMALL = 1e-150;
constexpr scalar GREAT = 1e15;
constexpr scalar VGREAT = 1e300;
constexpr scalar ROOTVGREAT = 1e150;

namespace constant {
namespace mathematical {
constexpr scalar pi = 3.14159265358979323846;
constexpr scalar twoPi = 2 * pi;
constexpr scalar piByTwo = 0.5 * pi;
constexpr scalar e = 2.71828182845904523536;
}  // namespace mathematical
}  // namespace constant
using constant::mathematical::pi;
using constant::mathematical::twoPi;

using std::acos;
using std::asin;
using std::atan;
using std::atan2;
using std::cbrt;
using std::cos;
using std::cosh;
using std::exp;
using std::log;
using std::log10;
using std::pow;
using std::sin;
using std::sinh;
using std::sqrt;
using std::tan;
using std::tanh;
inline scalar sqr(scalar x) { return x * x; }
inline scalar pow3(scalar x) { return x * sqr(x); }
inline scalar pow4(scalar x) { return sqr(sqr(x)); }
inline scalar pow5(scalar x) { return x * pow4(x); }
inline scalar pow6(scalar x) { return pow3(sqr(x)); }
inline scalar pow025(scalar x) { return std::sqrt(std::sqrt(x)); }
// OpenFOAM's Zero: constructs zero values and fields.
struct zero {};
inline constexpr zero Zero{};
inline scalar mag(scalar x) { return std::fabs(x); }
inline scalar magSqr(scalar x) { return x * x; }
inline scalar sign(scalar x) { return x >= 0 ? 1.0 : -1.0; }
inline scalar pos(scalar x) { return x >= 0 ? 1.0 : 0.0; }
inline scalar pos0(scalar x) { return x >= 0 ? 1.0 : 0.0; }
inline scalar neg(scalar x) { return x < 0 ? 1.0 : 0.0; }
inline scalar degToRad(scalar d) { return d * pi / 180; }
inline scalar radToDeg(scalar r) { return r * 180 / pi; }
template <class A, class B, class = std::enable_if_t<std::is_arithmetic_v<A> && std::is_arithmetic_v<B>>>
constexpr std::common_type_t<A, B> min(A a, B b) {
    return a < b ? a : b;
}
template <class A, class B, class = std::enable_if_t<std::is_arithmetic_v<A> && std::is_arithmetic_v<B>>>
constexpr std::common_type_t<A, B> max(A a, B b) {
    return a > b ? a : b;
}

// ------------------------------------------------------------------ vector
class vector {
public:
    enum components { X, Y, Z };
    static constexpr direction nComponents = 3;
    static const vector zero;
    static const vector one;

    vector() = default;
    constexpr vector(Foam::zero) {}
    constexpr vector(scalar x, scalar y, scalar z) : v_{x, y, z} {}

    scalar& x() { return v_[0]; }
    scalar& y() { return v_[1]; }
    scalar& z() { return v_[2]; }
    scalar x() const { return v_[0]; }
    scalar y() const { return v_[1]; }
    scalar z() const { return v_[2]; }
    scalar& operator[](direction d) { return v_[d]; }
    scalar operator[](direction d) const { return v_[d]; }
    scalar& component(direction d) { return v_[d]; }
    scalar component(direction d) const { return v_[d]; }
    scalar& replace(direction d, scalar s) { return v_[d] = s; }

    vector& operator+=(const vector& b) { return *this = vector(x() + b.x(), y() + b.y(), z() + b.z()); }
    vector& operator-=(const vector& b) { return *this = vector(x() - b.x(), y() - b.y(), z() - b.z()); }
    vector& operator*=(scalar s) { return *this = vector(x() * s, y() * s, z() * s); }
    vector& operator/=(scalar s) { return *this = vector(x() / s, y() / s, z() / s); }

private:
    scalar v_[3] = {0, 0, 0};
};
inline const vector vector::zero(0, 0, 0);
using point = vector;
inline const vector vector::one(1, 1, 1);

inline vector operator+(const vector& a, const vector& b) { return {a.x() + b.x(), a.y() + b.y(), a.z() + b.z()}; }
inline vector operator-(const vector& a, const vector& b) { return {a.x() - b.x(), a.y() - b.y(), a.z() - b.z()}; }
inline vector operator-(const vector& a) { return {-a.x(), -a.y(), -a.z()}; }
inline vector operator*(scalar s, const vector& a) { return {s * a.x(), s * a.y(), s * a.z()}; }
inline vector operator*(const vector& a, scalar s) { return {s * a.x(), s * a.y(), s * a.z()}; }
inline vector operator/(const vector& a, scalar s) { return {a.x() / s, a.y() / s, a.z() / s}; }
// Inner (&) and cross (^) products, as OpenFOAM.
inline scalar operator&(const vector& a, const vector& b) { return a.x() * b.x() + a.y() * b.y() + a.z() * b.z(); }
inline vector operator^(const vector& a, const vector& b) {
    return {a.y() * b.z() - a.z() * b.y(), a.z() * b.x() - a.x() * b.z(), a.x() * b.y() - a.y() * b.x()};
}
inline bool operator==(const vector& a, const vector& b) { return a.x() == b.x() && a.y() == b.y() && a.z() == b.z(); }
inline bool operator!=(const vector& a, const vector& b) { return !(a == b); }
inline scalar magSqr(const vector& a) { return a & a; }
inline scalar mag(const vector& a) { return std::sqrt(magSqr(a)); }
inline vector normalised(const vector& a) {
    const scalar m = mag(a);
    return m < ROOTVSMALL ? vector::zero : a / m;
}
inline vector cmptMultiply(const vector& a, const vector& b) { return {a.x() * b.x(), a.y() * b.y(), a.z() * b.z()}; }
inline vector cmptDivide(const vector& a, const vector& b) { return {a.x() / b.x(), a.y() / b.y(), a.z() / b.z()}; }
inline vector cmptMag(const vector& a) { return {std::fabs(a.x()), std::fabs(a.y()), std::fabs(a.z())}; }
inline scalar cmptMax(const vector& a) { return std::max(a.x(), std::max(a.y(), a.z())); }
inline scalar cmptMin(const vector& a) { return std::min(a.x(), std::min(a.y(), a.z())); }
inline scalar cmptSum(const vector& a) { return a.x() + a.y() + a.z(); }
inline vector max(const vector& a, const vector& b) {
    return {max(a.x(), b.x()), max(a.y(), b.y()), max(a.z(), b.z())};
}
inline vector min(const vector& a, const vector& b) {
    return {min(a.x(), b.x()), min(a.y(), b.y()), min(a.z(), b.z())};
}

// diagTensor (xx, yy, zz): scaling and output.
class diagTensor {
public:
    diagTensor() = default;
    constexpr diagTensor(Foam::zero) {}
    constexpr diagTensor(scalar xx, scalar yy, scalar zz) : v_{xx, yy, zz} {}
    scalar& xx() { return v_[0]; }
    scalar& yy() { return v_[1]; }
    scalar& zz() { return v_[2]; }
    scalar xx() const { return v_[0]; }
    scalar yy() const { return v_[1]; }
    scalar zz() const { return v_[2]; }
    scalar operator[](direction d) const { return v_[d]; }

private:
    scalar v_[3] = {0, 0, 0};
};
inline diagTensor operator*(scalar s, const diagTensor& t) { return {s * t.xx(), s * t.yy(), s * t.zz()}; }
inline diagTensor operator*(const diagTensor& t, scalar s) { return {t.xx() * s, t.yy() * s, t.zz() * s}; }
inline diagTensor operator/(const diagTensor& t, scalar s) { return {t.xx() / s, t.yy() / s, t.zz() / s}; }
inline diagTensor operator+(const diagTensor& a, const diagTensor& b) {
    return {a.xx() + b.xx(), a.yy() + b.yy(), a.zz() + b.zz()};
}
inline vector operator&(const diagTensor& t, const vector& v) {
    return {t.xx() * v.x(), t.yy() * v.y(), t.zz() * v.z()};
}

// ------------------------------------------------------------- output
// A tensor (row-major xx xy xz yx ...), and the spherical tensor I.
class tensor {
public:
    tensor() = default;
    tensor(scalar xx, scalar xy, scalar xz, scalar yx, scalar yy, scalar yz, scalar zx, scalar zy, scalar zz)
        : v_{xx, xy, xz, yx, yy, yz, zx, zy, zz} {}
    scalar xx() const { return v_[0]; }
    scalar xy() const { return v_[1]; }
    scalar xz() const { return v_[2]; }
    scalar yx() const { return v_[3]; }
    scalar yy() const { return v_[4]; }
    scalar yz() const { return v_[5]; }
    scalar zx() const { return v_[6]; }
    scalar zy() const { return v_[7]; }
    scalar zz() const { return v_[8]; }
    scalar operator[](int i) const { return v_[i]; }
    scalar& operator[](int i) { return v_[i]; }
    tensor T() const { return {v_[0], v_[3], v_[6], v_[1], v_[4], v_[7], v_[2], v_[5], v_[8]}; }
    static const tensor I;  // the identity
    static const tensor zero;

private:
    scalar v_[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
};
inline const tensor tensor::I(1, 0, 0, 0, 1, 0, 0, 0, 1);
inline const tensor tensor::zero{};
class sphericalTensor {
public:
    explicit constexpr sphericalTensor(scalar ii = 0) : ii_(ii) {}
    scalar ii() const { return ii_; }

private:
    scalar ii_;
};
inline const sphericalTensor I(1);
inline tensor operator+(const tensor& a, const tensor& b) {
    tensor r;
    for (int i = 0; i < 9; ++i) r[i] = a[i] + b[i];
    return r;
}
inline tensor operator-(const tensor& a, const tensor& b) {
    tensor r;
    for (int i = 0; i < 9; ++i) r[i] = a[i] - b[i];
    return r;
}
inline tensor operator-(const tensor& a) {
    tensor r;
    for (int i = 0; i < 9; ++i) r[i] = -a[i];
    return r;
}
inline tensor operator*(scalar s, const tensor& a) {
    tensor r;
    for (int i = 0; i < 9; ++i) r[i] = s * a[i];
    return r;
}
inline tensor operator*(const tensor& a, scalar s) { return s * a; }
inline tensor operator/(const tensor& a, scalar s) {
    tensor r;
    for (int i = 0; i < 9; ++i) r[i] = a[i] / s;
    return r;
}
// OpenFOAM: sphericalTensor -/+ tensor puts the value on the diagonal.
inline tensor operator-(const sphericalTensor& s, const tensor& t) {
    return {s.ii() - t.xx(), -t.xy(), -t.xz(), -t.yx(), s.ii() - t.yy(), -t.yz(), -t.zx(), -t.zy(), s.ii() - t.zz()};
}
inline tensor operator-(const tensor& t, const sphericalTensor& s) {
    return {t.xx() - s.ii(), t.xy(), t.xz(), t.yx(), t.yy() - s.ii(), t.yz(), t.zx(), t.zy(), t.zz() - s.ii()};
}
inline tensor operator+(const sphericalTensor& s, const tensor& t) {
    return {s.ii() + t.xx(), t.xy(), t.xz(), t.yx(), s.ii() + t.yy(), t.yz(), t.zx(), t.zy(), s.ii() + t.zz()};
}
inline tensor operator+(const tensor& t, const sphericalTensor& s) { return s + t; }
// Outer product.
inline tensor operator*(const vector& a, const vector& b) {
    return {a.x() * b.x(), a.x() * b.y(), a.x() * b.z(), a.y() * b.x(), a.y() * b.y(),
            a.y() * b.z(), a.z() * b.x(), a.z() * b.y(), a.z() * b.z()};
}
inline tensor sqr(const vector& a) { return a * a; }
inline vector operator&(const tensor& t, const vector& v) {
    return {t.xx() * v.x() + t.xy() * v.y() + t.xz() * v.z(), t.yx() * v.x() + t.yy() * v.y() + t.yz() * v.z(),
            t.zx() * v.x() + t.zy() * v.y() + t.zz() * v.z()};
}
inline vector operator&(const vector& v, const tensor& t) {
    return {v.x() * t.xx() + v.y() * t.yx() + v.z() * t.zx(), v.x() * t.xy() + v.y() * t.yy() + v.z() * t.zy(),
            v.x() * t.xz() + v.y() * t.yz() + v.z() * t.zz()};
}
// transform.H: rotations by an angle (radians) about the x, y and z axes,
// and transforming a vector by a tensor (T & v).
inline tensor Rx(scalar a) { return {1, 0, 0, 0, std::cos(a), -std::sin(a), 0, std::sin(a), std::cos(a)}; }
inline tensor Ry(scalar a) { return {std::cos(a), 0, std::sin(a), 0, 1, 0, -std::sin(a), 0, std::cos(a)}; }
inline tensor Rz(scalar a) { return {std::cos(a), -std::sin(a), 0, std::sin(a), std::cos(a), 0, 0, 0, 1}; }
inline vector transform(const tensor& t, const vector& v) { return t & v; }
inline vector operator&(const sphericalTensor& s, const vector& v) {
    return {s.ii() * v.x(), s.ii() * v.y(), s.ii() * v.z()};
}
inline scalar tr(const tensor& t) { return t.xx() + t.yy() + t.zz(); }
// OpenFOAM's tensor magnitude: the root of the sum of the squared
// components, in component order.
inline scalar magSqr(const tensor& t) {
    scalar r = 0;
    for (int i = 0; i < 9; ++i) r += t[i] * t[i];
    return r;
}
inline scalar mag(const tensor& t) { return std::sqrt(magSqr(t)); }

class symmTensor {
public:
    symmTensor() = default;
    symmTensor(scalar xx, scalar xy, scalar xz, scalar yy, scalar yz, scalar zz) : v_{xx, xy, xz, yy, yz, zz} {}
    scalar xx() const { return v_[0]; }
    scalar xy() const { return v_[1]; }
    scalar xz() const { return v_[2]; }
    scalar yy() const { return v_[3]; }
    scalar yz() const { return v_[4]; }
    scalar zz() const { return v_[5]; }
    scalar operator[](int i) const { return v_[i]; }
    scalar& operator[](int i) { return v_[i]; }

private:
    scalar v_[6] = {0, 0, 0, 0, 0, 0};
};
inline symmTensor symm(const tensor& t) {
    return {t.xx(), 0.5 * (t.xy() + t.yx()), 0.5 * (t.xz() + t.zx()), t.yy(), 0.5 * (t.yz() + t.zy()), t.zz()};
}
inline symmTensor twoSymm(const tensor& t) {
    return {2 * t.xx(), t.xy() + t.yx(), t.xz() + t.zx(), 2 * t.yy(), t.yz() + t.zy(), 2 * t.zz()};
}
// OpenFOAM's order of the terms (off-diagonal ones counted twice).
inline scalar magSqr(const symmTensor& t) {
    return t.xx() * t.xx() + 2 * t.xy() * t.xy() + 2 * t.xz() * t.xz() + t.yy() * t.yy() + 2 * t.yz() * t.yz() +
           t.zz() * t.zz();
}
inline scalar mag(const symmTensor& t) { return std::sqrt(magSqr(t)); }
inline scalar tr(const symmTensor& t) { return t.xx() + t.yy() + t.zz(); }
inline symmTensor operator*(scalar s, const symmTensor& t) {
    symmTensor r;
    for (int i = 0; i < 6; ++i) r[i] = s * t[i];
    return r;
}
inline symmTensor operator*(const symmTensor& t, scalar s) { return s * t; }
inline symmTensor operator+(const symmTensor& a, const symmTensor& b) {
    symmTensor r;
    for (int i = 0; i < 6; ++i) r[i] = a[i] + b[i];
    return r;
}
inline symmTensor operator-(const symmTensor& a, const symmTensor& b) {
    symmTensor r;
    for (int i = 0; i < 6; ++i) r[i] = a[i] - b[i];
    return r;
}
inline symmTensor operator-(const symmTensor& a) {
    symmTensor r;
    for (int i = 0; i < 6; ++i) r[i] = -a[i];
    return r;
}
inline tensor toTensor(const symmTensor& t) {
    return {t.xx(), t.xy(), t.xz(), t.xy(), t.yy(), t.yz(), t.xz(), t.yz(), t.zz()};
}
// Inner product of tensors: (a & b)_ij = a_i0 b_0j + a_i1 b_1j + a_i2 b_2j.
inline tensor operator&(const tensor& a, const tensor& b) {
    tensor r;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) r[3 * i + j] = a[3 * i] * b[j] + a[3 * i + 1] * b[3 + j] + a[3 * i + 2] * b[6 + j];
    return r;
}
inline tensor operator&(const symmTensor& a, const tensor& b) { return toTensor(a) & b; }
inline tensor operator&(const tensor& a, const symmTensor& b) { return a & toTensor(b); }
inline tensor operator&(const symmTensor& a, const symmTensor& b) { return toTensor(a) & toTensor(b); }
inline vector operator&(const symmTensor& t, const vector& v) { return toTensor(t) & v; }
// Double inner products, in OpenFOAM's order of the terms.
inline scalar operator&&(const tensor& a, const tensor& b) {
    scalar r = 0;
    for (int i = 0; i < 9; ++i) r += a[i] * b[i];
    return r;
}
inline scalar operator&&(const symmTensor& a, const symmTensor& b) {
    return a.xx() * b.xx() + 2 * a.xy() * b.xy() + 2 * a.xz() * b.xz() + a.yy() * b.yy() + 2 * a.yz() * b.yz() +
           a.zz() * b.zz();
}
inline scalar operator&&(const symmTensor& a, const tensor& b) { return toTensor(a) && b; }
inline scalar operator&&(const tensor& a, const symmTensor& b) { return a && toTensor(b); }

namespace detail {
inline VelaCodedContext*& context() {
    static thread_local VelaCodedContext* c = nullptr;
    return c;
}
}  // namespace detail

class Ostream {
public:
    explicit Ostream(bool masterOnly) : masterOnly_(masterOnly) {}
    // A stream into `sink` (#codeStream's os), scalars at `precision` digits.
    Ostream(std::string* sink, int precision) : masterOnly_(false), sink_(sink), precision_(precision) {}
    // A file (OFstream).
    struct File {};
    Ostream(File, const std::string& path)
        : masterOnly_(false), file_(std::make_shared<std::ofstream>(path)), fileName_(path) {
        if (!*file_) throw std::runtime_error("OFstream: cannot open " + path);
    }
    Ostream(const Ostream&) = delete;
    Ostream& operator=(const Ostream&) = delete;
    ~Ostream() {
        if (file_) flush();
    }
    const std::string& name() const { return fileName_; }
    template <class T>
    Ostream& operator<<(const T& x) {
        put(x);
        return *this;
    }
    Ostream& operator<<(Ostream& (*f)(Ostream&)) { return f(*this); }
    void flush() {
        const std::string s = buf_.str();
        buf_.str("");
        if (s.empty()) return;
        if (sink_) {
            *sink_ += s;
            return;
        }
        if (file_) {
            *file_ << s;
            file_->flush();
            return;
        }
        if (VelaCodedContext* c = detail::context(); c && c->log) c->log(s.c_str());
    }
    int precision() const { return precision_; }

private:
    void put(const vector& v) { buf_ << '(' << fmt(v.x()) << ' ' << fmt(v.y()) << ' ' << fmt(v.z()) << ')'; }
    void put(const diagTensor& t) { buf_ << '(' << fmt(t.xx()) << ' ' << fmt(t.yy()) << ' ' << fmt(t.zz()) << ')'; }
    void put(scalar s) { buf_ << fmt(s); }
    void put(float s) { buf_ << fmt(s); }
    template <class T>
    void put(const T& x) {
        buf_ << x;
    }
    std::string fmt(scalar s) const {
        char b[48];
        int p = precision_;
        if (file_) {
            // OpenFOAM's streams default to writePrecision digits.
            if (VelaCodedContext* c = detail::context(); c && c->writePrecision > 0) p = c->writePrecision;
        } else if (!sink_) {
            if (VelaCodedContext* c = detail::context(); c && c->infoPrecision > 0) p = c->infoPrecision;
        }
        std::snprintf(b, sizeof b, "%.*g", p, s);
        return b;
    }
    bool masterOnly_;
    std::string* sink_ = nullptr;
    std::shared_ptr<std::ofstream> file_;
    std::string fileName_;
    int precision_ = 6;
    std::ostringstream buf_;
};
inline Ostream& endl(Ostream& os) {
    os << '\n';
    os.flush();
    return os;
}
inline Ostream& flush(Ostream& os) {
    os.flush();
    return os;
}
// OpenFOAM's OFstream: a file written as the code streams into it.
class OFstream : public Ostream {
public:
    explicit OFstream(const fileName& path) : Ostream(Ostream::File{}, path) {}
};

// OpenFOAM's owning pointers and pointer lists.
template <class T>
class autoPtr {
public:
    autoPtr() = default;
    autoPtr(T* p) : p_(p) {}
    autoPtr(std::unique_ptr<T> p) : p_(std::move(p)) {}
    explicit operator bool() const { return p_ != nullptr; }
    T& operator*() const { return *check(); }
    autoPtr& operator=(T* p) {
        p_.reset(p);
        return *this;
    }
    T& operator()() const { return *check(); }
    T* operator->() const { return check(); }
    T& ref() { return *check(); }
    bool valid() const { return p_ != nullptr; }
    bool empty() const { return p_ == nullptr; }
    void reset(T* p = nullptr) { p_.reset(p); }
    void set(T* p) { p_.reset(p); }
    void clear() { p_.reset(); }
    T* ptr() { return p_.release(); }

private:
    T* check() const {
        if (!p_) throw std::runtime_error("autoPtr: object not allocated");
        return p_.get();
    }
    std::unique_ptr<T> p_;
};
template <class T>
class PtrList {
public:
    PtrList() = default;
    explicit PtrList(label n) { setSize(n); }
    label size() const { return static_cast<label>(v_.size()); }
    bool empty() const { return v_.empty(); }
    void setSize(label n) { v_.resize(static_cast<std::size_t>(n)); }
    void resize(label n) { setSize(n); }
    void clear() { v_.clear(); }
    bool set(label i) const { return v_.at(static_cast<std::size_t>(i)) != nullptr; }
    T* set(label i, T* p) {
        v_.at(static_cast<std::size_t>(i)).reset(p);
        return p;
    }
    void append(T* p) { v_.emplace_back(p); }
    T& operator[](label i) { return *at(i); }
    const T& operator[](label i) const { return *at(i); }

private:
    T* at(label i) const {
        T* p = v_.at(static_cast<std::size_t>(i)).get();
        if (!p) throw std::runtime_error("PtrList: element " + std::to_string(i) + " not set");
        return p;
    }
    std::vector<std::unique_ptr<T>> v_;
};
using wordList = std::vector<word>;
using scalarList = std::vector<scalar>;
using boolList = std::vector<bool>;

inline Ostream Info(true);
// OpenFOAM.com InfoErr (the master's standard error): written with Info.
inline Ostream& InfoErr = Info;
// Function-object logging (OpenFOAM's Log: Info when the object's `log` is on).
#define Log \
    if (this->log) ::Foam::Info
inline Ostream Pout(false);
inline Ostream Warning(true);

// FatalError: `FatalErrorInFunction << ... << exit(FatalError);` stops the
// run with the message (OpenFOAM's FOAM FATAL ERROR).
class error {
public:
    template <class T>
    error& operator<<(const T& x) {
        buf_ << x;
        return *this;
    }
    error& operator<<(Ostream& (*)(Ostream&)) {
        buf_ << '\n';
        return *this;
    }
    error& operator()(const char* function) {
        buf_.str("");
        function_ = function;
        return *this;
    }
    [[noreturn]] void raise() {
        const std::string m = buf_.str();
        buf_.str("");
        throw std::runtime_error("FatalError in " + function_ + ": " + m);
    }

private:
    std::ostringstream buf_;
    std::string function_;
};
inline error FatalError;
inline error FatalIOError;
struct errorExit {
    error* e;
};
inline errorExit exit(error& e, int = 1) { return {&e}; }
inline error& operator<<(error&, errorExit x) { x.e->raise(); }
inline Ostream& warningIn(const char* function) {
    Warning << "\n--> FOAM Warning : \n    From " << function << "\n";
    return Warning;
}
#define FatalErrorInFunction ::Foam::FatalError(__func__)
#define FatalIOErrorInFunction(ios) ::Foam::FatalIOError(__func__)
#define WarningInFunction ::Foam::warningIn(__func__)
inline constexpr char nl = '\n';
inline constexpr char tab = '\t';

// ------------------------------------------------------------------ Field
template <class T>
class Field;
using scalarField = Field<scalar>;
using vectorField = Field<vector>;
using pointField = Field<vector>;
using labelField = Field<label>;
using labelList = Field<label>;
template <class T>
using List = Field<T>;

template <class T>
class Field {
public:
    using value_type = T;

    Field() = default;
    explicit Field(label n) : v_(static_cast<std::size_t>(n), T{}) {}
    Field(label n, const T& v) : v_(static_cast<std::size_t>(n), v) {}
    Field(label n, Foam::zero) : v_(static_cast<std::size_t>(n), zeroValue()) {}
    Field(std::initializer_list<T> l) : v_(l) {}
    Field(std::vector<T> v) : v_(std::move(v)) {}
    template <class It, class = typename std::iterator_traits<It>::iterator_category>
    Field(It first, It last) : v_(first, last) {}
    // Patch type names (fvPatchField<T>::zeroGradientType() etc.).
    static word calculatedType() { return "calculated"; }
    static word zeroGradientType() { return "zeroGradient"; }

    label size() const { return static_cast<label>(v_.size()); }
    bool empty() const { return v_.empty(); }
    void setSize(label n) { v_.resize(static_cast<std::size_t>(n)); }
    void resize(label n) { v_.resize(static_cast<std::size_t>(n)); }
    void resize(label n, const T& v) { v_.resize(static_cast<std::size_t>(n), v); }
    T& operator[](label i) { return v_[static_cast<std::size_t>(i)]; }
    const T& operator[](label i) const { return v_[static_cast<std::size_t>(i)]; }
    T& first() { return v_.front(); }
    T& last() { return v_.back(); }
    const T& first() const { return v_.front(); }
    const T& last() const { return v_.back(); }
    auto begin() { return v_.begin(); }
    auto end() { return v_.end(); }
    auto begin() const { return v_.begin(); }
    auto end() const { return v_.end(); }
    T* data() { return v_.data(); }
    const T* data() const { return v_.data(); }
    // List::append of a value or of a list (which may be this one).
    void append(const T& x) { v_.push_back(x); }
    // std::vector forms (labelList is a Field<label>).
    void push_back(const T& x) { v_.push_back(x); }
    T& at(std::size_t i) { return v_.at(i); }
    const T& at(std::size_t i) const { return v_.at(i); }
    template <class... A>
    T& emplace_back(A&&... a) {
        return v_.emplace_back(std::forward<A>(a)...);
    }
    void reserve(label n) { v_.reserve(static_cast<std::size_t>(n)); }
    void clear() { v_.clear(); }
    T& back() { return v_.back(); }
    const T& back() const { return v_.back(); }
    T& front() { return v_.front(); }
    const T& front() const { return v_.front(); }
    bool operator==(const std::vector<T>& o) const { return v_ == o; }
    operator const std::vector<T>&() const { return v_; }
    void append(const Field& f) {
        const std::vector<T> copy = f.v_;
        v_.insert(v_.end(), copy.begin(), copy.end());
    }

    Field& operator=(const T& v) {
        std::fill(v_.begin(), v_.end(), v);
        return *this;
    }
    // OpenFOAM's forced assignment of patch values (fvPatchField::operator==).
    void operator==(const Field& v) {
        if (v.size() != size())
            throw std::runtime_error("Field sizes differ in operator ==: " + std::to_string(size()) + " and " +
                                     std::to_string(v.size()));
        v_ = v.v_;
    }
    void operator==(const T& v) { *this = v; }
    template <class U>
    Field& operator+=(const U& b) {
        return *this = *this + b;
    }
    template <class U>
    Field& operator-=(const U& b) {
        return *this = *this - b;
    }
    template <class U>
    Field& operator*=(const U& b) {
        return *this = *this * b;
    }
    template <class U>
    Field& operator/=(const U& b) {
        return *this = *this / b;
    }

    // Component of a vector field, and replacing one.
    Field<scalar> component(direction d) const {
        Field<scalar> r(size());
        for (label i = 0; i < size(); ++i) r[i] = (*this)[i].component(d);
        return r;
    }
    void replace(direction d, const Field<scalar>& s) {
        for (label i = 0; i < size(); ++i) (*this)[i].replace(d, s[i]);
    }
    void replace(direction d, scalar s) {
        for (label i = 0; i < size(); ++i) (*this)[i].replace(d, s);
    }

private:
    static T zeroValue() {
        if constexpr (std::is_arithmetic_v<T>)
            return T(0);
        else
            return T(Zero);
    }
    std::vector<T> v_;
};

// OpenFOAM's list output: N{v} when uniform, N(...) on one line up to 10
// values, else one value per line.
template <class T>
Ostream& operator<<(Ostream& os, const Field<T>& f) {
    const label n = f.size();
    bool uniform = n > 1;
    for (label i = 1; uniform && i < n; ++i) uniform = f[i] == f[0];
    if (uniform) {
        os << n << '{' << f[0] << '}';
    } else if (n <= 10) {
        os << n << '(';
        for (label i = 0; i < n; ++i) {
            if (i) os << ' ';
            os << f[i];
        }
        os << ')';
    } else {
        os << '\n' << n << '\n' << '(' << '\n';
        for (label i = 0; i < n; ++i) os << f[i] << '\n';
        os << ')' << '\n';
    }
    return os;
}

// SubField.H: the first n values of a field, from start (a copy here).
template <class T>
class SubField : public Field<T> {
public:
    SubField(const Field<T>& f, label n, label start = 0) : Field<T>(f.begin() + start, f.begin() + start + n) {}
};

// Component-wise products of fields and vectors.
inline Field<vector> cmptMultiply(const Field<vector>& f, const vector& b) {
    Field<vector> r(f.size());
    for (label i = 0; i < f.size(); ++i) r[i] = cmptMultiply(f[i], b);
    return r;
}
inline Field<vector> cmptMultiply(const vector& a, const Field<vector>& f) { return cmptMultiply(f, a); }
inline Field<vector> cmptMultiply(const Field<vector>& a, const Field<vector>& b) {
    if (a.size() != b.size()) throw std::runtime_error("Field sizes differ in cmptMultiply");
    Field<vector> r(a.size());
    for (label i = 0; i < a.size(); ++i) r[i] = cmptMultiply(a[i], b[i]);
    return r;
}

// Vector<Cmpt> of other component types (Vector<label> in blockMesh code),
// written (x y z).
template <class Cmpt>
class Vector {
public:
    Vector() = default;
    Vector(Cmpt x, Cmpt y, Cmpt z) : c_{x, y, z} {}
    Cmpt x() const { return c_[0]; }
    Cmpt y() const { return c_[1]; }
    Cmpt z() const { return c_[2]; }
    Cmpt operator[](direction d) const { return c_[d]; }
    Cmpt& operator[](direction d) { return c_[d]; }

private:
    Cmpt c_[3] = {};
};
template <class Cmpt>
Ostream& operator<<(Ostream& os, const Vector<Cmpt>& v) {
    return os << '(' << v.x() << ' ' << v.y() << ' ' << v.z() << ')';
}

// transformField.H: every vector of a field transformed by a tensor.
inline Field<vector> transform(const tensor& t, const Field<vector>& f) {
    Field<vector> r(f.size());
    for (label i = 0; i < f.size(); ++i) r[i] = t & f[i];
    return r;
}

// Field size check (OpenFOAM stops on mismatched sizes too).
template <class A, class B>
void checkSizes(const Field<A>& a, const Field<B>& b, const char* op) {
    if (a.size() != b.size())
        throw std::runtime_error(std::string("Field sizes differ in operator ") + op + ": " + std::to_string(a.size()) +
                                 " and " + std::to_string(b.size()));
}

// Whether X is a Field or derived from one (a volField's cell values): the
// field-and-value operators below must not take one as the value, so that
// volField * scalarField is the field product, as in OpenFOAM.
template <class T>
std::true_type isFieldTest(const Field<T>*);
std::false_type isFieldTest(...);
template <class X>
constexpr bool isFieldV = decltype(isFieldTest(static_cast<const X*>(nullptr)))::value;

#define VELA_CODED_BINARY(OP)                                                             \
    template <class A, class B>                                                           \
    auto operator OP(const Field<A>& a, const Field<B>& b) {                              \
        checkSizes(a, b, #OP);                                                            \
        Field<decltype(a[0] OP b[0])> r(a.size());                                        \
        for (label i = 0; i < a.size(); ++i) r[i] = a[i] OP b[i];                         \
        return r;                                                                         \
    }                                                                                     \
    template <class A, class B, class = decltype(std::declval<A>() OP std::declval<B>()), \
              class = std::enable_if_t<!isFieldV<B>>>                                     \
    auto operator OP(const Field<A>& a, const B& b) {                                     \
        Field<decltype(a[0] OP b)> r(a.size());                                           \
        for (label i = 0; i < a.size(); ++i) r[i] = a[i] OP b;                            \
        return r;                                                                         \
    }                                                                                     \
    template <class A, class B, class = decltype(std::declval<A>() OP std::declval<B>()), \
              class = std::enable_if_t<!isFieldV<A>>>                                     \
    auto operator OP(const A& a, const Field<B>& b) {                                     \
        Field<decltype(a OP b[0])> r(b.size());                                           \
        for (label i = 0; i < b.size(); ++i) r[i] = a OP b[i];                            \
        return r;                                                                         \
    }
VELA_CODED_BINARY(+)
VELA_CODED_BINARY(-)
VELA_CODED_BINARY(*)
VELA_CODED_BINARY(/)
VELA_CODED_BINARY(&)
VELA_CODED_BINARY(^)
VELA_CODED_BINARY(&&)
#undef VELA_CODED_BINARY

template <class A>
Field<A> operator-(const Field<A>& a) {
    Field<A> r(a.size());
    for (label i = 0; i < a.size(); ++i) r[i] = -a[i];
    return r;
}

#define VELA_CODED_UNARY(F)                                  \
    template <class A>                                       \
    auto F(const Field<A>& a) {                              \
        Field<decltype(F(a[0]))> r(a.size());                \
        for (label i = 0; i < a.size(); ++i) r[i] = F(a[i]); \
        return r;                                            \
    }
VELA_CODED_UNARY(mag)
VELA_CODED_UNARY(magSqr)
VELA_CODED_UNARY(sqr)
VELA_CODED_UNARY(sign)
VELA_CODED_UNARY(pos)
VELA_CODED_UNARY(pos0)
VELA_CODED_UNARY(neg)
VELA_CODED_UNARY(normalised)
VELA_CODED_UNARY(cmptMag)
VELA_CODED_UNARY(symm)
VELA_CODED_UNARY(twoSymm)
VELA_CODED_UNARY(tr)
#undef VELA_CODED_UNARY

#define VELA_CODED_STD_UNARY(F)                                   \
    inline Field<scalar> F(const Field<scalar>& a) {              \
        Field<scalar> r(a.size());                                \
        for (label i = 0; i < a.size(); ++i) r[i] = std::F(a[i]); \
        return r;                                                 \
    }
VELA_CODED_STD_UNARY(sqrt)
VELA_CODED_STD_UNARY(cbrt)
VELA_CODED_STD_UNARY(exp)
VELA_CODED_STD_UNARY(log)
VELA_CODED_STD_UNARY(log10)
VELA_CODED_STD_UNARY(sin)
VELA_CODED_STD_UNARY(cos)
VELA_CODED_STD_UNARY(tan)
VELA_CODED_STD_UNARY(asin)
VELA_CODED_STD_UNARY(acos)
VELA_CODED_STD_UNARY(atan)
VELA_CODED_STD_UNARY(sinh)
VELA_CODED_STD_UNARY(cosh)
VELA_CODED_STD_UNARY(tanh)
#undef VELA_CODED_STD_UNARY

inline Field<scalar> pow(const Field<scalar>& a, scalar e) {
    Field<scalar> r(a.size());
    for (label i = 0; i < a.size(); ++i) r[i] = std::pow(a[i], e);
    return r;
}
inline Field<scalar> atan2(const Field<scalar>& y, const Field<scalar>& x) {
    checkSizes(y, x, "atan2");
    Field<scalar> r(y.size());
    for (label i = 0; i < y.size(); ++i) r[i] = std::atan2(y[i], x[i]);
    return r;
}
template <class A, class B>
Field<A> max(const Field<A>& a, const B& b) {
    Field<A> r(a.size());
    for (label i = 0; i < a.size(); ++i) r[i] = max(a[i], b);
    return r;
}
template <class A, class B>
Field<A> min(const Field<A>& a, const B& b) {
    Field<A> r(a.size());
    for (label i = 0; i < a.size(); ++i) r[i] = min(a[i], b);
    return r;
}

// Local (this process) reductions.
template <class A>
A sum(const Field<A>& a) {
    A s{};
    for (label i = 0; i < a.size(); ++i) s = s + a[i];
    return s;
}
template <class A>
A max(const Field<A>& a) {
    A m = a.empty() ? A{} : a[0];
    for (label i = 1; i < a.size(); ++i) m = max(m, a[i]);
    return m;
}
template <class A>
A min(const Field<A>& a) {
    A m = a.empty() ? A{} : a[0];
    for (label i = 1; i < a.size(); ++i) m = min(m, a[i]);
    return m;
}
template <class A>
A average(const Field<A>& a) {
    return a.empty() ? A{} : sum(a) / scalar(a.size());
}

// Reductions over all processes of a decomposed run (every process must
// call them, as in OpenFOAM).
namespace detail {
inline void reduce(double* v, int n, int op) {
    if (VelaCodedContext* c = context(); c && c->reduce) c->reduce(v, n, op);
}
inline void reduce(scalar& s, int op) { reduce(&s, 1, op); }
inline void reduce(vector& v, int op) { reduce(&v.component(0), 3, op); }
}  // namespace detail
template <class A>
A gSum(const Field<A>& a) {
    A s = sum(a);
    detail::reduce(s, 0);
    return s;
}
template <class A>
A uniformValue(scalar s) {
    if constexpr (std::is_same_v<A, vector>)
        return vector(s, s, s);
    else
        return A(s);
}
template <class A>
A gMin(const Field<A>& a) {
    A m = a.empty() ? uniformValue<A>(VGREAT) : min(a);
    detail::reduce(m, 1);
    return m;
}
template <class A>
A gMax(const Field<A>& a) {
    A m = a.empty() ? uniformValue<A>(-VGREAT) : max(a);
    detail::reduce(m, 2);
    return m;
}
inline label returnReduceSize(label n) {
    scalar s = n;
    detail::reduce(s, 0);
    return static_cast<label>(s);
}
template <class A>
A gAverage(const Field<A>& a) {
    const label n = returnReduceSize(a.size());
    return n > 0 ? gSum(a) / scalar(n) : A{};
}
// Area-weighted patch average and sum helpers often written by hand.
template <class A>
A gSumProd(const Field<A>& a, const Field<scalar>& w) {
    return gSum(a * w);
}

// tmp<T>: OpenFOAM's reference-counted temporary, here a plain owner.
template <class T>
class tmp {
public:
    tmp(T* p) : v_(std::move(*p)) { delete p; }
    tmp(const T& v) : v_(v) {}
    tmp(T&& v) : v_(std::move(v)) {}
    // tmp<T>::New(args): a new T from the arguments.
    template <class... A>
    static tmp New(A&&... a) {
        return tmp(T(std::forward<A>(a)...));
    }
    const T& operator()() const { return v_; }
    T& ref() { return v_; }
    const T& cref() const { return v_; }
    operator const T&() const { return v_; }
    const T* operator->() const { return &v_; }
    T* operator->() { return &v_; }

private:
    T v_;
};

// boundBox(points, doReduce): the componentwise bounds of the points (of
// all processes when doReduce).
class boundBox {
public:
    explicit boundBox(const Field<vector>& pts, bool doReduce = true)
        : min_(VGREAT, VGREAT, VGREAT), max_(-VGREAT, -VGREAT, -VGREAT) {
        for (label i = 0; i < pts.size(); ++i)
            for (direction d = 0; d < 3; ++d) {
                min_[d] = std::min(min_[d], pts[i][d]);
                max_[d] = std::max(max_[d], pts[i][d]);
            }
        if (doReduce) {
            detail::reduce(min_, 1);
            detail::reduce(max_, 2);
        }
    }
    const vector& min() const { return min_; }
    const vector& max() const { return max_; }
    vector span() const { return max_ - min_; }
    vector centre() const { return 0.5 * (min_ + max_); }
    scalar mag() const { return Foam::mag(span()); }

private:
    vector min_, max_;
};

#define forAll(list, i) for (Foam::label i = 0; i < (list).size(); ++i)
#define forAllReverse(list, i) for (Foam::label i = (list).size() - 1; i >= 0; --i)

// ------------------------------------------------------------ time, patch
class Time {
public:
    explicit Time(const VelaCodedContext& c) : c_(&c), dt_(c.deltaT) {}
    scalar value() const { return c_->time; }
    // User time (crank angle in engine solvers).
    scalar timeToUserTime(scalar t) const { return c_->userTime ? c_->userTime(c_->host, t, 1) : t; }
    scalar userTimeToTime(scalar t) const { return c_->userTime ? c_->userTime(c_->host, t, 0) : t; }
    scalar timeOutputValue() const { return timeToUserTime(value()); }
    scalar userTimeValue() const { return timeToUserTime(value()); }
    scalar deltaTValue() const { return dt_; }
    scalar deltaT0Value() const { return c_->deltaT0; }
    scalar endTimeValue() const { return c_->endTime; }
    label timeIndex() const { return static_cast<label>(c_->timeIndex); }
    word timeName() const { return c_->timeName; }
    // The instances of the case's directories (IOobject instance).
    word constant() const { return "constant"; }
    word system() const { return "system"; }
    // OpenFOAM 13's Time::name() (the time directory's name).
    word name() const { return c_->timeName; }
    // The case directory (OpenFOAM's globalPath / path; serial runs).
    fileName globalPath() const { return c_->caseDir ? fileName(c_->caseDir) : fileName("."); }
    fileName path() const { return globalPath(); }
    fileName rootPath() const { return globalPath().path(); }
    word caseName() const { return globalPath().name(); }
    // Function objects: the time step of the next step (OpenFOAM's
    // Time::setDeltaT, adjusted to the write times with
    // adjustableRunTime). Code calls it through const_cast<Time&>.
    void setDeltaT(scalar dt, bool = true) {
        if (!c_->setDeltaT) throw std::runtime_error("setDeltaT: only function objects can change the time step");
        c_->setDeltaT(c_->host, dt);
        dt_ = dt;
    }
    // Function objects: writes the run's fields and ends it after this
    // time step. Code calls it through const_cast<Time&>.
    bool writeAndEnd() {
        if (!c_->writeAndEnd) throw std::runtime_error("writeAndEnd: only function objects can end the run");
        c_->writeAndEnd(c_->host);
        return true;
    }

private:
    const VelaCodedContext* c_;
    scalar dt_;
};

class uniformDimensionedScalarField;

// The run's registry as coded code sees it (mesh().thisDb(), io.db()):
// the time, and the uniformDimensionedScalarFields the code stored.
class objectRegistry {
public:
    explicit objectRegistry(const VelaCodedContext& c) : time_(c) {}
    const Time& time() const { return time_; }
    template <class F>
    F* getObjectPtr(const word& name) const;
    template <class F>
    const F* findObject(const word& name) const {
        return getObjectPtr<F>(name);
    }
    template <class F>
    bool foundObject(const word& name) const {
        return getObjectPtr<F>(name) != nullptr;
    }
    template <class F>
    F& lookupObjectRef(const word& name) const;
    template <class F>
    const F& lookupObject(const word& name) const {
        return lookupObjectRef<F>(name);
    }

private:
    Time time_;
};

class fvPatch {
public:
    explicit fvPatch(const VelaCodedContext& c) : name_(c.patchName ? c.patchName : "") {
        const label n = static_cast<label>(c.nFaces);
        Cf_.resize(n);
        Sf_.resize(n);
        magSf_.resize(n);
        deltaCoeffs_.resize(n);
        for (label i = 0; i < n; ++i) {
            Cf_[i] = vector(c.Cf[3 * i], c.Cf[3 * i + 1], c.Cf[3 * i + 2]);
            Sf_[i] = vector(c.Sf[3 * i], c.Sf[3 * i + 1], c.Sf[3 * i + 2]);
            magSf_[i] = c.magSf[i];
            deltaCoeffs_[i] = c.deltaCoeffs ? c.deltaCoeffs[i] : 0.0;
        }
    }
    // A patch of the mesh of a function object.
    fvPatch(word name, word type, vectorField Cf, vectorField Sf)
        : name_(std::move(name)), type_(std::move(type)), Cf_(std::move(Cf)), Sf_(std::move(Sf)) {
        magSf_.resize(Sf_.size());
        for (label i = 0; i < Sf_.size(); ++i) magSf_[i] = std::sqrt(Sf_[i] & Sf_[i]);
    }
    label size() const { return Cf_.size(); }
    const word& name() const { return name_; }
    const word& type() const { return type_; }
    const vectorField& Cf() const { return Cf_; }
    const vectorField& Sf() const { return Sf_; }
    const scalarField& magSf() const { return magSf_; }
    vectorField nf() const { return Sf_ / magSf_; }
    // 1/|d| between the face and the adjacent cell centre, as the mixed
    // condition uses it (boundary conditions only).
    const scalarField& deltaCoeffs() const { return deltaCoeffs_; }

private:
    word name_, type_;
    vectorField Cf_, Sf_;
    scalarField magSf_, deltaCoeffs_;
};

namespace detail {
template <class T>
T read(const double* p, label i) {
    if constexpr (std::is_same_v<T, scalar>) {
        return p[i];
    } else if constexpr (std::is_same_v<T, tensor> || std::is_same_v<T, symmTensor>) {
        constexpr int n = std::is_same_v<T, tensor> ? 9 : 6;
        T t;
        for (int k = 0; k < n; ++k) t[k] = p[n * i + k];
        return t;
    } else {
        return vector(p[3 * i], p[3 * i + 1], p[3 * i + 2]);
    }
}
template <class T>
void write(double* p, label i, const T& v) {
    if constexpr (std::is_same_v<T, scalar>) {
        p[i] = v;
    } else if constexpr (std::is_same_v<T, tensor> || std::is_same_v<T, symmTensor>) {
        constexpr int n = std::is_same_v<T, tensor> ? 9 : 6;
        for (int k = 0; k < n; ++k) p[n * i + k] = v[k];
    } else {
        p[3 * i] = v.x();
        p[3 * i + 1] = v.y();
        p[3 * i + 2] = v.z();
    }
}
template <class T>
Field<T> readField(const double* p, long n) {
    Field<T> f(static_cast<label>(n));
    if (p)
        for (label i = 0; i < f.size(); ++i) f[i] = read<T>(p, i);
    return f;
}
template <class T>
void writeField(double* p, const Field<T>& f) {
    if (p)
        for (label i = 0; i < f.size(); ++i) write<T>(p, i, f[i]);
}
}  // namespace detail

// Common part of the coded boundary conditions: the patch values
// themselves (as OpenFOAM's fvPatchField is a Field), the patch, the time
// and the adjacent cell values.
template <class T>
class codedPatchFieldBase : public Field<T> {
public:
    explicit codedPatchFieldBase(VelaCodedContext& c)
        : Field<T>(detail::readField<T>(c.value, c.nFaces)), c_(c), patch_(c), db_(c) {}
    const fvPatch& patch() const { return patch_; }
    const objectRegistry& db() const { return db_; }
    word internalFieldName() const { return c_.fieldName; }
    Field<T> patchInternalField() const { return detail::readField<T>(c_.internal, c_.nFaces); }
    // Normal gradient from the current values.
    Field<T> snGrad() const { return patch_.deltaCoeffs() * (*this - patchInternalField()); }
    bool updated() const { return false; }
    void updateCoeffs() {}

protected:
    VelaCodedContext& c_;

private:
    fvPatch patch_;
    objectRegistry db_;
};

// codedFixedValue: operator== sets the values.
template <class T>
class codedFixedValueBase : public codedPatchFieldBase<T> {
public:
    explicit codedFixedValueBase(VelaCodedContext& c) : codedPatchFieldBase<T>(c) {}
    // Assignment of the boundary values (OpenFOAM's forced assignment).
    void operator==(const Field<T>& v) {
        checkSizes(*this, v, "==");
        Field<T>::operator=(v);
    }
    void operator==(const T& v) { Field<T>::operator=(v); }
    void operator==(const tmp<Field<T>>& v) { *this == v(); }
    template <class A, class = std::enable_if_t<std::is_arithmetic_v<A> && std::is_same_v<T, scalar>>>
    void operator==(A v) {
        Field<T>::operator=(scalar(v));
    }
    void store() const { detail::writeField(this->c_.value, static_cast<const Field<T>&>(*this)); }
};

// codedMixed: the code sets refValue(), refGrad() and valueFraction().
template <class T>
class codedMixedBase : public codedPatchFieldBase<T> {
public:
    explicit codedMixedBase(VelaCodedContext& c)
        : codedPatchFieldBase<T>(c),
          refValue_(detail::readField<T>(c.refValue, c.nFaces)),
          refGrad_(detail::readField<T>(c.refGrad, c.nFaces)),
          valueFraction_(detail::readField<scalar>(c.valueFraction, c.nFaces)) {}
    Field<T>& refValue() { return refValue_; }
    Field<T>& refGrad() { return refGrad_; }
    scalarField& valueFraction() { return valueFraction_; }
    const Field<T>& refValue() const { return refValue_; }
    const Field<T>& refGrad() const { return refGrad_; }
    const scalarField& valueFraction() const { return valueFraction_; }
    void store() const {
        const label n = this->size();
        checkSizes(refValue_, Field<T>(n), "refValue =");
        checkSizes(refGrad_, Field<T>(n), "refGrad =");
        checkSizes(valueFraction_, scalarField(n), "valueFraction =");
        detail::writeField(this->c_.refValue, refValue_);
        detail::writeField(this->c_.refGrad, refGrad_);
        detail::writeField(this->c_.valueFraction, valueFraction_);
    }

private:
    Field<T> refValue_, refGrad_;
    scalarField valueFraction_;
};

template <class T>
using fixedValueFvPatchField = codedFixedValueBase<T>;
template <class T>
using mixedFvPatchField = codedMixedBase<T>;

// ------------------------------------------------- dimensions, volume fields
struct dimensionSet {
    double e[7] = {0, 0, 0, 0, 0, 0, 0};
    dimensionSet() = default;
    dimensionSet(double m, double l, double t, double T = 0, double n = 0, double I = 0, double J = 0)
        : e{m, l, t, T, n, I, J} {}
    explicit dimensionSet(const double* d) {
        if (d)
            for (int i = 0; i < 7; ++i) e[i] = d[i];
    }
};
inline dimensionSet operator*(const dimensionSet& a, const dimensionSet& b) {
    dimensionSet r;
    for (int i = 0; i < 7; ++i) r.e[i] = a.e[i] + b.e[i];
    return r;
}
inline dimensionSet operator/(const dimensionSet& a, const dimensionSet& b) {
    dimensionSet r;
    for (int i = 0; i < 7; ++i) r.e[i] = a.e[i] - b.e[i];
    return r;
}
inline dimensionSet pow(const dimensionSet& a, scalar p) {
    dimensionSet r;
    for (int i = 0; i < 7; ++i) r.e[i] = a.e[i] * p;
    return r;
}
inline dimensionSet sqr(const dimensionSet& a) { return a * a; }
inline dimensionSet pow2(const dimensionSet& a) { return a * a; }
inline dimensionSet pow3(const dimensionSet& a) { return a * a * a; }
inline dimensionSet pow4(const dimensionSet& a) { return a * a * a * a; }
inline const dimensionSet dimless(0, 0, 0);
inline const dimensionSet dimMass(1, 0, 0);
inline const dimensionSet dimLength(0, 1, 0);
inline const dimensionSet dimTime(0, 0, 1);
inline const dimensionSet dimTemperature(0, 0, 0, 1);
inline const dimensionSet dimArea(0, 2, 0);
inline const dimensionSet dimVolume(0, 3, 0);
inline const dimensionSet dimVelocity(0, 1, -1);
inline const dimensionSet dimAcceleration(0, 1, -2);
inline const dimensionSet dimDensity(1, -3, 0);
inline const dimensionSet dimPressure(1, -1, -2);
inline const dimensionSet dimKinematicPressure(0, 2, -2);

// A named value with dimensions (OpenFOAM's dimensioned<Type>); written as
// "name [dimensions] value".
template <class T>
class dimensioned {
public:
    dimensioned(word name, const dimensionSet& d, const T& v) : name_(std::move(name)), dims_(d), value_(v) {}
    dimensioned(word name, const T& v) : name_(std::move(name)), value_(v) {}
    // An unnamed dimensionless value.
    explicit dimensioned(const T& v) : name_("constant"), value_(v) {}
    // An unnamed value with dimensions (named by its value, as OpenFOAM).
    dimensioned(const dimensionSet& d, const T& v) : name_("constant"), dims_(d), value_(v) {}
    dimensioned(const dimensionSet& d, Foam::zero) : name_("0"), dims_(d), value_(Field<T>(1, Foam::zero{})[0]) {}
    dimensioned(word name, const dimensionSet& d, Foam::zero)
        : name_(std::move(name)), dims_(d), value_(Field<T>(1, Foam::zero{})[0]) {}
    const word& name() const { return name_; }
    const dimensionSet& dimensions() const { return dims_; }
    const T& value() const { return value_; }
    T& value() { return value_; }

private:
    word name_;
    dimensionSet dims_;
    T value_;
};
using dimensionedScalar = dimensioned<scalar>;
using dimensionedVector = dimensioned<vector>;

// OpenFOAM 14's named dimensions (Foam::dimensions): a dimension set that,
// called with values, makes a dimensioned value of them (one value: a
// scalar, three: a vector).
namespace dimensions {
struct namedDimension : dimensionSet {
    using dimensionSet::dimensionSet;
    dimensioned<scalar> operator()(scalar a) const { return dimensioned<scalar>(*this, a); }
    dimensioned<vector> operator()(scalar x, scalar y, scalar z) const {
        return dimensioned<vector>(*this, vector(x, y, z));
    }
    dimensioned<vector> operator()(const vector& v) const { return dimensioned<vector>(*this, v); }
};
inline const namedDimension dimless(0, 0, 0);
inline const namedDimension mass(1, 0, 0);
inline const namedDimension length(0, 1, 0);
inline const namedDimension time(0, 0, 1);
inline const namedDimension temperature(0, 0, 0, 1);
inline const namedDimension moles(0, 0, 0, 0, 1);
inline const namedDimension current(0, 0, 0, 0, 0, 1);
inline const namedDimension luminousIntensity(0, 0, 0, 0, 0, 0, 1);
inline const namedDimension area(0, 2, 0);
inline const namedDimension volume(0, 3, 0);
inline const namedDimension rate(0, 0, -1);
inline const namedDimension velocity(0, 1, -1);
inline const namedDimension momentum(1, 1, -1);
inline const namedDimension acceleration(0, 1, -2);
inline const namedDimension density(1, -3, 0);
inline const namedDimension momentumDensity(1, -2, -1);
inline const namedDimension force(1, 1, -2);
inline const namedDimension energy(1, 2, -2);
inline const namedDimension energyDensity(1, -1, -2);
inline const namedDimension specificEnergy(0, 2, -2);
inline const namedDimension kineticEnergy(1, 2, -2);
inline const namedDimension kineticEnergyDensity(1, -1, -2);
inline const namedDimension power(1, 2, -3);
inline const namedDimension powerDensity(1, -1, -3);
inline const namedDimension specificPower(0, 2, -3);
inline const namedDimension entropy(1, 2, -2, -1);
inline const namedDimension specificEntropy(0, 2, -2, -1);
inline const namedDimension heatCapacity(1, 2, -2, -1);
inline const namedDimension specificHeatCapacity(0, 2, -2, -1);
inline const namedDimension gasConstant(1, 2, -2, -1, -1);
inline const namedDimension pressure(1, -1, -2);
inline const namedDimension kinematicPressure(0, 2, -2);
inline const namedDimension compressibility(0, -2, 2);
inline const namedDimension kinematicViscosity(0, 2, -1);
inline const namedDimension dynamicViscosity(1, -1, -1);
inline const namedDimension kinematicDiffusivity(0, 2, -1);
inline const namedDimension dynamicDiffusivity(1, -1, -1);
inline const namedDimension thermalConductivity(1, 1, -3, -1);
inline const namedDimension turbulentKineticEnergy(0, 2, -2);
inline const namedDimension kinematicStress(0, 2, -2);
inline const namedDimension ReynoldsStress(0, 2, -2);
inline const namedDimension turbulentEpsilon(0, 2, -3);
inline const namedDimension turbulentOmega(0, 0, -1);
inline const namedDimension turbulentViscosity(0, 2, -1);
inline const namedDimension volumetricFlux(0, 3, -1);
inline const namedDimension volumetricFluxDensity(0, 1, -1);
inline const namedDimension massFlux(1, 0, -1);
inline const namedDimension massFluxDensity(1, -2, -1);
inline const namedDimension heatFlux(1, 2, -3);
inline const namedDimension heatFluxDensity(1, 0, -3);
inline const namedDimension charge(0, 0, 1, 0, 0, 1);
inline const namedDimension chargeDensity(0, -3, 1, 0, 0, 1);
}  // namespace dimensions
template <class T>
Ostream& operator<<(Ostream& os, const dimensioned<T>& d) {
    os << d.name() << ' ' << '[';
    for (int i = 0; i < 7; ++i) {
        if (i) os << ' ';
        os << d.dimensions().e[i];
    }
    os << ']' << ' ' << d.value();
    return os;
}

// Names a new field (OpenFOAM's IOobject; only the name is used).
class IOobject {
public:
    enum readOption { MUST_READ, MUST_READ_IF_MODIFIED, READ_IF_PRESENT, NO_READ };
    enum writeOption { AUTO_WRITE, NO_WRITE };
    enum registerOption { NO_REGISTER, REGISTER, LEGACY_REGISTER };  // v2412
    template <class... Rest>
    explicit IOobject(word name, const Rest&... rest) : name_(std::move(name)) {
        (take(rest), ...);
    }
    const word& name() const { return name_; }
    writeOption writeOpt() const { return w_; }
    // The registry given to the constructor (mesh().thisDb()).
    const objectRegistry& db() const {
        if (!db_) throw std::runtime_error("IOobject " + name_ + ": no registry given (mesh().thisDb())");
        return *db_;
    }
    // The instance (time or constant) when one was given.
    const word& instance() const { return instance_; }
    // name.group (name alone without a group).
    static word groupName(const word& name, const word& group) {
        return group.empty() ? name : word(name + "." + group);
    }

private:
    template <class X>
    void take(const X& x) {
        if constexpr (std::is_same_v<X, writeOption>)
            w_ = x;
        else if constexpr (std::is_same_v<X, objectRegistry>)
            db_ = &x;
        else if constexpr (std::is_convertible_v<const X&, std::string>)
            instance_ = word(std::string(x));
    }
    word name_, instance_;
    writeOption w_ = NO_WRITE;
    const objectRegistry* db_ = nullptr;
};

class fvMesh;

// The boundary values of a volume field, one Field per patch.
template <class T>
class GeometricBoundaryField {
public:
    GeometricBoundaryField() = default;
    explicit GeometricBoundaryField(std::vector<Field<T>> p) : p_(std::move(p)) {}
    label size() const { return static_cast<label>(p_.size()); }
    Field<T>& operator[](label i) { return p_.at(static_cast<std::size_t>(i)); }
    const Field<T>& operator[](label i) const { return p_.at(static_cast<std::size_t>(i)); }

private:
    std::vector<Field<T>> p_;
};
template <class T>
using fvPatchField = Field<T>;
// OpenFOAM's emptyFvPatchField, for isA<emptyFvPatchField<T>>(patchField):
// patch values of empty patches have no faces here, as in OpenFOAM.
template <class T>
class emptyFvPatchField {};
namespace detail {
template <class P>
struct isEmptyPatchType : std::false_type {};
template <class T>
struct isEmptyPatchType<emptyFvPatchField<T>> : std::true_type {};
}  // namespace detail
template <class P, class X>
bool isA(const X& x) {
    static_assert(detail::isEmptyPatchType<P>::value, "VelaCFD coded code: isA<> takes emptyFvPatchField<Type>");
    return x.size() == 0;
}
using fvPatchScalarField = Field<scalar>;
using fvPatchVectorField = Field<vector>;

// A volume field: the cell values (OpenFOAM's GeometricField; a Field of
// its cell values) and, in function objects, its boundary values.
template <class T>
class volField : public Field<T> {
public:
    using Boundary = GeometricBoundaryField<T>;
    // OpenFOAM's DimensionedField (cell values; lookupObject of an
    // Internal finds the registered field, e.g. an fvModel's source).
    using Internal = volField<T>;
    volField(Field<T> v, word name) : Field<T>(std::move(v)), name_(std::move(name)) {}
    volField(Field<T> v, word name, Boundary b, const dimensionSet& d, const fvMesh* mesh = nullptr)
        : Field<T>(std::move(v)), name_(std::move(name)), boundary_(std::move(b)), dims_(d), mesh_(mesh) {}
    volField(const volField&) = default;
    volField(volField&&) = default;
    // A copy under another name.
    volField(const IOobject& io, const volField& f)
        : Field<T>(f), name_(io.name()), boundary_(f.boundary_), dims_(f.dims_), mesh_(f.mesh_) {
        instance_ = io.instance();
    }
    volField(const word& name, const volField& f)
        : Field<T>(f), name_(name), boundary_(f.boundary_), dims_(f.dims_), mesh_(f.mesh_) {}
    // A uniform field on the mesh (defined after fvMesh).
    volField(const IOobject& io, const fvMesh& mesh, const dimensioned<T>& v);
    volField(const IOobject& io, const fvMesh& mesh, const dimensioned<T>& v, const word& patchType);
    // A field of zeros (OpenFOAM leaves the values unset) with patches of
    // the given type (calculated or zeroGradient).
    volField(const IOobject& io, const fvMesh& mesh, const dimensionSet& d,
             const word& patchType = "calculated");

    // volField::New: a new field on the mesh (OpenFOAM's tmp factory).
    static tmp<volField> New(const word& name, const fvMesh& mesh, const dimensioned<T>& v,
                             const word& patchType = "calculated");
    static tmp<volField> New(const word& name, const fvMesh& mesh, const dimensionSet& d,
                             const word& patchType = "calculated");

    // OpenFOAM's GeometricField::New(name, field): a copy under that name.
    static tmp<volField> New(const word& name, const volField& f) { return tmp<volField>(volField(name, f)); }
    const word& name() const { return name_; }
    const dimensionSet& dimensions() const { return dims_; }
    const fvMesh& mesh() const {
        if (!mesh_) throw std::runtime_error("field " + name_ + " has no mesh");
        return *mesh_;
    }
    bool hasMesh() const { return mesh_ != nullptr; }
    const fvMesh* meshPtr() const { return mesh_; }
    Field<T>& primitiveFieldRef() { return *this; }
    const Field<T>& primitiveField() const { return *this; }
    Field<T>& ref() { return *this; }
    const Field<T>& internalField() const { return *this; }
    const Field<T>& operator()() const { return *this; }
    const Boundary& boundaryField() const { return boundary_; }
    Boundary& boundaryFieldRef() { return boundary_; }
    // Assignment of values (cells and boundary); the name stays.
    volField& operator=(const volField& f) {
        if (this == &f) return *this;
        checkSizes(*this, f, "=");
        Field<T>::operator=(static_cast<const Field<T>&>(f));
        boundary_ = f.boundary_;
        dims_ = f.dims_;
        return *this;
    }
    volField& operator=(const Field<T>& v) {
        Field<T>::operator=(v);
        return *this;
    }
    volField& operator=(const T& v) {
        Field<T>::operator=(v);
        return *this;
    }
    volField& operator==(const volField& f) { return *this = f; }
    // gSum(w*field)/gSum(w) over the cells (OpenFOAM's
    // DimensionedField::weightedAverage).
    dimensioned<T> weightedAverage(const Field<scalar>& w) const {
        return dimensioned<T>("weightedAverage(" + name_ + ")", dims_,
                              gSum(w * static_cast<const Field<T>&>(*this)) / gSum(w));
    }
    // A field of the run (looked up): its cell values go back to the run
    // with correctBoundaryConditions() and write().
    void setRunField(bool r) { runField_ = r; }
    bool isRunField() const { return runField_; }
    void setMesh(const fvMesh* m) { mesh_ = m; }
    // Boundary values from the cell values: for a field of the run, its own
    // boundary conditions (the cell values are stored in the run first);
    // calculated values otherwise stay.
    void correctBoundaryConditions();
    // Hands a field the code made to the run (OpenFOAM's store()): later
    // calls find it with getObjectPtr/lookupObject, the function objects
    // after this one (surfaces, probes, ...) sample it, and
    // correctBoundaryConditions() evaluates its patches. It is not written
    // unless the code writes it.
    void store();
    // Writes the field to the current time directory: a field of the run
    // with its own boundary conditions (and its values stored in the run),
    // another field with calculated patches.
    bool write() const;
    word objectPath() const;

private:
    word name_;
    Boundary boundary_;
    dimensionSet dims_;
    // (constant: written there by write(), not in the time directory)
    word instance_;
    const fvMesh* mesh_ = nullptr;
    bool runField_ = false;
    word patchType_ = "calculated";

public:
    // IOobject::AUTO_WRITE: a stored field is written at the run's write
    // times (OpenFOAM's objectRegistry write).
    bool autoWrite_ = false;
};
using volScalarField = volField<scalar>;
using volVectorField = volField<vector>;
using volTensorField = volField<tensor>;
using volSymmTensorField = volField<symmTensor>;

namespace detail {
// Names of the fields this code stored (regIOobject::store), and of those
// with IOobject::AUTO_WRITE.
inline std::set<word>& codedStored() {
    static std::set<word> s;
    return s;
}
inline std::map<word, int>& codedAutoWrite() {  // name -> components
    static std::map<word, int> s;
    return s;
}
template <class T>
void syncStored(volField<T>& f);
}  // namespace detail

namespace detail {
template <class T>
constexpr int nComponents() {
    return std::is_same_v<T, scalar> ? 1 : std::is_same_v<T, tensor> ? 9 : std::is_same_v<T, symmTensor> ? 6 : 3;
}
}  // namespace detail

class polyPatch {
public:
    polyPatch(word name, word type, label size) : name_(std::move(name)), type_(std::move(type)), size_(size) {}
    // The patch of a coded PatchFunction1: its geometry and index.
    explicit polyPatch(const VelaCodedContext& c)
        : name_(c.patchName ? c.patchName : ""), size_(static_cast<label>(c.nFaces)), index_(c.patchIndex) {
        Cf_.resize(size_);
        Sf_.resize(size_);
        magSf_.resize(size_);
        for (label i = 0; i < size_; ++i) {
            Cf_[i] = vector(c.Cf[3 * i], c.Cf[3 * i + 1], c.Cf[3 * i + 2]);
            Sf_[i] = vector(c.Sf[3 * i], c.Sf[3 * i + 1], c.Sf[3 * i + 2]);
            magSf_[i] = c.magSf[i];
        }
    }
    const word& name() const { return name_; }
    const word& type() const { return type_; }
    label size() const { return size_; }
    label index() const { return index_; }
    const vectorField& faceCentres() const { return Cf_; }
    const vectorField& faceAreas() const { return Sf_; }
    const scalarField& magFaceAreas() const { return magSf_; }
    // patch_.boundaryMesh().mesh(): the mesh a coded PatchFunction1 looks
    // fields up in (its condition's own field, on this patch).
    struct BoundaryMeshRef {
        const fvMesh* mesh_;
        const fvMesh& mesh() const {
            if (!mesh_) throw std::runtime_error("this patch has no mesh to look fields up in");
            return *mesh_;
        }
    };
    BoundaryMeshRef boundaryMesh() const { return {mesh_}; }
    void setMesh(const fvMesh* m) { mesh_ = m; }

private:
    word name_, type_;
    label size_;
    label index_ = -1;
    vectorField Cf_, Sf_;
    scalarField magSf_;
    const fvMesh* mesh_ = nullptr;
};

class polyBoundaryMesh {
public:
    explicit polyBoundaryMesh(const VelaCodedContext& c) {
        for (int i = 0; i < c.nPatches; ++i)
            p_.emplace_back(c.patchNames[i], c.patchTypes[i], static_cast<label>(c.patchSize[i]));
    }
    label size() const { return static_cast<label>(p_.size()); }
    const polyPatch& operator[](label i) const { return p_.at(static_cast<std::size_t>(i)); }
    label findPatchID(const word& name) const {
        for (label i = 0; i < size(); ++i)
            if (p_[static_cast<std::size_t>(i)].name() == name) return i;
        return -1;
    }
    // OpenFOAM 13's name for findPatchID.
    label findIndex(const word& name) const { return findPatchID(name); }

private:
    std::vector<polyPatch> p_;
};

// A word or (quoted) regular expression (OpenFOAM's wordRe) and a list of
// them (wordRes): a regular expression matches whole names.
class wordRe : public word {
public:
    wordRe() = default;
    wordRe(const word& w, bool regex = false) : word(w), regex_(regex) {}
    wordRe(const char* w) : word(w) {}
    bool isPattern() const { return regex_; }
    bool match(const word& name) const { return regex_ ? std::regex_match(name, std::regex(*this)) : name == *this; }

private:
    bool regex_ = false;
};
class wordRes : public std::vector<wordRe> {
public:
    using std::vector<wordRe>::vector;
    label size() const { return static_cast<label>(std::vector<wordRe>::size()); }
    void resize(label n) { std::vector<wordRe>::resize(static_cast<std::size_t>(n)); }
    wordRe& operator[](label i) { return at(static_cast<std::size_t>(i)); }
    const wordRe& operator[](label i) const { return at(static_cast<std::size_t>(i)); }
    bool match(const word& name) const {
        for (const wordRe& w : *this)
            if (w.match(name)) return true;
        return false;
    }
    bool operator()(const word& name) const { return match(name); }
};

// A cell zone (OpenFOAM's cellZone): its cells, name and index in the
// mesh's cellZones.
class cellZone : public labelList {
public:
    cellZone(word name, labelList cells, label index)
        : labelList(std::move(cells)), name_(std::move(name)), index_(index) {}
    const word& name() const { return name_; }
    label index() const { return index_; }

private:
    word name_;
    label index_;
};

// The cell zones of a mesh, in the order of constant/polyMesh/cellZones.
class cellZoneMesh : public std::vector<cellZone> {
public:
    label size() const { return static_cast<label>(std::vector<cellZone>::size()); }
    const cellZone& operator[](label i) const { return at(static_cast<std::size_t>(i)); }
    label findZoneID(const word& name) const {
        for (label i = 0; i < size(); ++i)
            if ((*this)[i].name() == name) return i;
        return -1;
    }
    std::vector<word> names() const {
        std::vector<word> n;
        for (const cellZone& z : *this) n.push_back(z.name());
        return n;
    }
    // The cells of the zones whose names match, in increasing order
    // (OpenFOAM's ZoneMesh::selection, a bitSet).
    labelList selection(const wordRes& matcher) const {
        std::vector<char> on;
        for (const cellZone& z : *this) {
            if (!matcher.match(z.name())) continue;
            for (label c : z) {
                if (c >= static_cast<label>(on.size())) on.resize(static_cast<std::size_t>(c) + 1, 0);
                on[static_cast<std::size_t>(c)] = 1;
            }
        }
        labelList r;
        for (std::size_t c = 0; c < on.size(); ++c)
            if (on[c]) r.push_back(static_cast<label>(c));
        return r;
    }
    labelList selection(const word& name) const { return selection(wordRes{wordRe(name)}); }
};

// Addressed elements of a field (OpenFOAM's UIndirectList).
template <class T>
class UIndirectList {
public:
    UIndirectList(Field<T>& values, const labelList& addr) : v_(values), a_(addr) {}
    label size() const { return static_cast<label>(a_.size()); }
    bool empty() const { return a_.empty(); }
    T& operator[](label i) { return v_[a_.at(static_cast<std::size_t>(i))]; }
    const T& operator[](label i) const { return v_[a_.at(static_cast<std::size_t>(i))]; }
    UIndirectList& operator=(const T& x) {
        for (label i : a_) v_[i] = x;
        return *this;
    }
    UIndirectList& operator=(const Field<T>& x) {
        if (x.size() != size()) throw std::runtime_error("UIndirectList: assigning a field of another size");
        for (label i = 0; i < size(); ++i) (*this)[i] = x[i];
        return *this;
    }

private:
    Field<T>& v_;
    const labelList& a_;
};

// Patch field type names, for the patch type of a new field.
template <class T>
struct calculatedFvPatchField {
    static inline const word typeName{"calculated"};
};
template <class T>
struct zeroGradientFvPatchField {
    static inline const word typeName{"zeroGradient"};
};
// OpenFOAM v2412's names of the two patch types.
struct fvPatchFieldBase {
    static const word& calculatedType() {
        static const word w{"calculated"};
        return w;
    }
    static const word& zeroGradientType() {
        static const word w{"zeroGradient"};
        return w;
    }
};

// The mesh: cell centres and volumes, and for function objects the
// boundary and the fields of the run.
// A face field of the run (function objects): the values of all faces in
// OpenFOAM's numbering (internal faces, then each patch's faces; zero on
// empty patches). [facei] of an internal face as OpenFOAM; size() counts
// the internal faces.
class surfaceScalarField {
public:
    surfaceScalarField(Field<scalar> all, label nInternal, word name, const dimensionSet& d)
        : all_(std::move(all)), nInternal_(nInternal), name_(std::move(name)), dims_(d) {}
    const word& name() const { return name_; }
    const dimensionSet& dimensions() const { return dims_; }
    label size() const { return nInternal_; }
    scalar operator[](label f) const { return all_[f]; }
    const Field<scalar>& allFaces() const { return all_; }
    // Function objects: the values of each patch's faces (none on empty
    // patches), as OpenFOAM's boundaryField()[patchi].
    std::vector<Field<scalar>> boundaryField() const;

private:
    Field<scalar> all_;
    label nInternal_;
    word name_;
    dimensionSet dims_;
};
// OpenFOAM's slicedSurfaceScalarField, for its splice(): the values of all
// faces in face order.
class slicedSurfaceScalarField : public surfaceScalarField {
public:
    template <class... Rest>
    slicedSurfaceScalarField(const IOobject&, const surfaceScalarField& f, const Rest&...) : surfaceScalarField(f) {}
    Field<scalar> splice() const { return allFaces(); }
};
// constant/g (lookupObject<uniformDimensionedVectorField>("g")).
class uniformDimensionedVectorField {
public:
    uniformDimensionedVectorField(word name, const vector& v) : name_(std::move(name)), v_(v) {}
    const word& name() const { return name_; }
    const vector& value() const { return v_; }
    dimensionSet dimensions() const { return dimensionSet(0, 1, -2); }

private:
    word name_;
    vector v_;
};
// A uniform scalar the code makes and stores (regIOobject::store): later
// calls of the run find it with getObjectPtr/lookupObjectRef.
class uniformDimensionedScalarField {
public:
    uniformDimensionedScalarField(const IOobject& io, const dimensionSet& d, scalar v)
        : name_(io.name()), dims_(d), v_(v) {}
    uniformDimensionedScalarField(const IOobject& io, const dimensioned<scalar>& d)
        : name_(io.name()), dims_(d.dimensions()), v_(d.value()) {}
    const word& name() const { return name_; }
    const dimensionSet& dimensions() const { return dims_; }
    const scalar& value() const { return v_; }
    scalar& value() { return v_; }
    // The registry takes the object, which was made with new.
    void store();

private:
    word name_;
    dimensionSet dims_;
    scalar v_;
};
namespace detail {
inline std::map<word, std::unique_ptr<uniformDimensionedScalarField>>& uniformScalars() {
    static std::map<word, std::unique_ptr<uniformDimensionedScalarField>> m;
    return m;
}
}  // namespace detail
inline void uniformDimensionedScalarField::store() {
    auto& p = detail::uniformScalars()[name_];
    if (p.get() != this) p.reset(this);
}
// name [dimensions] value, as OpenFOAM writes a UniformDimensionedField.
inline Ostream& operator<<(Ostream& os, const uniformDimensionedScalarField& f) {
    os << f.name() << ' ' << '[';
    for (int i = 0; i < 7; ++i) {
        if (i) os << ' ';
        os << f.dimensions().e[i];
    }
    os << ']' << ' ' << f.value();
    return os;
}
template <class F>
F* objectRegistry::getObjectPtr(const word& name) const {
    static_assert(std::is_same_v<F, uniformDimensionedScalarField>,
                  "VelaCFD coded code finds only uniformDimensionedScalarFields in the registry (thisDb())");
    auto& m = detail::uniformScalars();
    const auto it = m.find(name);
    return it == m.end() ? nullptr : it->second.get();
}
template <class F>
F& objectRegistry::lookupObjectRef(const word& name) const {
    F* f = getObjectPtr<F>(name);
    if (!f) throw std::runtime_error("lookupObject: no uniformDimensionedScalarField " + name + " in this run");
    return *f;
}
// A faceZone: its faces (OpenFOAM's face labels) and flipMap.
class faceZone : public labelList {
public:
    faceZone(word name, labelList faces, boolList flip, label index)
        : labelList(std::move(faces)), name_(std::move(name)), flip_(std::move(flip)), index_(index) {}
    const word& name() const { return name_; }
    label index() const { return index_; }
    const boolList& flipMap() const { return flip_; }

private:
    word name_;
    boolList flip_;
    label index_;
};
class faceZoneMesh : public std::vector<faceZone> {
public:
    label findZoneID(const word& name) const {
        for (std::size_t i = 0; i < size(); ++i)
            if ((*this)[i].name() == name) return static_cast<label>(i);
        return -1;
    }
    using std::vector<faceZone>::operator[];
    const faceZone& operator[](const word& name) const {
        const label i = findZoneID(name);
        if (i < 0) throw std::runtime_error("faceZone " + name + " not found");
        return std::vector<faceZone>::operator[](static_cast<std::size_t>(i));
    }
    wordList names() const {
        wordList r;
        for (const faceZone& z : *this) r.push_back(z.name());
        return r;
    }
};

// The mesh's patches (OpenFOAM's fvBoundaryMesh): a list of fvPatch that
// also looks patches up by name.
class fvBoundaryMesh : public std::vector<fvPatch> {
public:
    label findPatchID(const word& name) const {
        for (std::size_t i = 0; i < size(); ++i)
            if ((*this)[i].name() == name) return static_cast<label>(i);
        return -1;
    }
    // OpenFOAM 13's name for findPatchID.
    label findIndex(const word& name) const { return findPatchID(name); }
};

class fvMesh {
public:
    explicit fvMesh(const VelaCodedContext& c)
        : c_(&c),
          C_(detail::readField<vector>(c.C, c.nCells), "C"),
          V_(detail::readField<scalar>(c.V, c.nCells)),
          time_(c),
          boundaryMesh_(c) {
        // Boundary values of C: the patch face centres (none on empty patches).
        std::vector<Field<vector>> cb;
        for (int p = 0; p < c.nPatches; ++p)
            cb.push_back(
                detail::readField<vector>(c.boundaryCf ? c.boundaryCf + 3 * c.patchStart[p] : nullptr, c.patchSize[p]));
        C_ = volVectorField(Field<vector>(C_), "C", GeometricBoundaryField<vector>(std::move(cb)), dimLength, this);
        C_.setMesh(this);
        for (int z = 0; z < c.nCellZones; ++z) {
            labelList cells;
            for (long k = c.cellZoneStart[z]; k < c.cellZoneStart[z + 1]; ++k)
                cells.push_back(static_cast<label>(c.cellZoneCells[k]));
            cellZones_.emplace_back(c.cellZoneNames[z], std::move(cells), z);
        }
        for (int z = 0; z < c.nFaceZones; ++z) {
            labelList faces;
            boolList flip;
            for (long k = c.faceZoneStart[z]; k < c.faceZoneStart[z + 1]; ++k) {
                faces.push_back(static_cast<label>(c.faceZoneFaces[k]));
                flip.push_back(c.faceZoneFlip[k] != 0);
            }
            faceZones_.emplace_back(c.faceZoneNames[z], std::move(faces), std::move(flip), z);
        }
        std::vector<Field<vector>> Cb;
        for (int i = 0; i < c.nPatches; ++i) {
            const long n = c.patchSize[i], o = c.patchStart[i];
            vectorField Cf = detail::readField<vector>(c.boundaryCf ? c.boundaryCf + 3 * o : nullptr, n);
            vectorField Sf = detail::readField<vector>(c.boundarySf ? c.boundarySf + 3 * o : nullptr, n);
            Cb.push_back(Cf);
            boundary_.emplace_back(c.patchNames[i], c.patchTypes[i], std::move(Cf), std::move(Sf));
        }
        C_ = volVectorField(Field<vector>(C_), "C", GeometricBoundaryField<vector>(std::move(Cb)), dimLength, this);
    }
    fvMesh(const fvMesh&) = delete;
    fvMesh& operator=(const fvMesh&) = delete;
    const volVectorField& C() const { return C_; }
    const scalarField& V() const { return V_; }
    const scalarField& Vsc() const { return V_; }
    label nCells() const { return C_.size(); }
    const Time& time() const { return time_; }
    // The registry of the run (IOobject(name, instance, mesh().thisDb())).
    const objectRegistry& thisDb() const {
        if (!db_) db_ = std::make_unique<objectRegistry>(*c_);
        return *db_;
    }
    const polyBoundaryMesh& boundaryMesh() const { return boundaryMesh_; }
    const fvBoundaryMesh& boundary() const { return boundary_; }
    const cellZoneMesh& cellZones() const { return cellZones_; }
    const faceZoneMesh& faceZones() const { return faceZones_; }
    label nFaces() const { return static_cast<label>(c_->nAllFaces); }
    label nInternalFaces() const { return static_cast<label>(c_->nInternalFaces); }
    // Face areas in OpenFOAM's face numbering (function objects).
    const surfaceScalarField& magSf() const {
        if (!magSf_) {
            if (!c_->magSfAll) throw std::runtime_error("magSf(): only in function objects");
            magSf_ = std::make_shared<surfaceScalarField>(detail::readField<scalar>(c_->magSfAll, c_->nAllFaces),
                                                          nInternalFaces(), "magSf", dimensionSet(0, 2, 0));
        }
        return *magSf_;
    }

    template <class F>
    bool foundObject(const word& name) const {
        return find<F>(name) != nullptr;
    }
    template <class F>
    const F& lookupObject(const word& name) const {
        const F* f = find<F>(name);
        if (!f) throw std::runtime_error("lookupObject: no " + typeName<F>() + " " + name + " in this run");
        return *f;
    }
    template <class F>
    F* getObjectPtr(const word& name) const {
        return find<F>(name);
    }
    template <class F>
    const F* findObject(const word& name) const {
        return find<F>(name);
    }

private:
    template <class F>
    static word typeName() {
        if constexpr (std::is_same_v<F, surfaceScalarField>) return "surfaceScalarField";
        if constexpr (std::is_same_v<F, uniformDimensionedVectorField>) return "uniformDimensionedVectorField";
        if constexpr (std::is_same_v<F, uniformDimensionedScalarField>) return "uniformDimensionedScalarField";
        if constexpr (std::is_same_v<F, volSymmTensorField>) return "volSymmTensorField";
        return std::is_same_v<F, volScalarField> ? "volScalarField" : "volVectorField";
    }
    template <class F>
    F* find(const word& name) const {
        if constexpr (std::is_same_v<F, uniformDimensionedScalarField>)
            return thisDb().getObjectPtr<F>(name);
        else if constexpr (std::is_same_v<F, surfaceScalarField> || std::is_same_v<F, uniformDimensionedVectorField>)
            return findOther<F>(name);
        else
            return findVol<F>(name);
    }
    template <class F>
    F* findOther(const word& name) const {
        const word key = typeName<F>() + ":" + name;
        for (auto& e : cache_)
            if (e.key == key) return static_cast<F*>(e.ptr.get());
        F* f = nullptr;
        if constexpr (std::is_same_v<F, surfaceScalarField>) {
            const double *faces = nullptr, *dims = nullptr;
            if (!c_->surfaceField || !c_->surfaceField(c_->host, name.c_str(), 1, &faces, &dims)) return nullptr;
            f = new F(detail::readField<scalar>(faces, c_->nAllFaces), nInternalFaces(), name, dimensionSet(dims));
        } else {
            if (name != "g" || !c_->g) return nullptr;
            f = new F(name, vector(c_->g[0], c_->g[1], c_->g[2]));
        }
        cache_.push_back({key, std::shared_ptr<void>(f, [](void* p) { delete static_cast<F*>(p); }), nullptr});
        return f;
    }
    template <class F>
    F* findVol(const word& name) const {
        static_assert(std::is_same_v<F, volScalarField> || std::is_same_v<F, volVectorField> ||
                          std::is_same_v<F, volSymmTensorField>,
                      "VelaCFD coded function objects look up volScalarField, volVectorField, "
                      "volSymmTensorField, surfaceScalarField and uniformDimensionedVectorField (g) only");
        if constexpr (std::is_same_v<F, volSymmTensorField>) {
            // Symmetric-tensor fields of the run (a Reynolds-stress model's
            // R, turbulenceFields, fieldAverage Prime2Mean) are not handed
            // to coded code; a missing one is null, as in OpenFOAM.
            int nc = 0;
            const double *cells = nullptr, *bnd = nullptr, *dims = nullptr;
            if (c_->lookupField && c_->lookupField(c_->host, name.c_str(), &nc, &cells, &bnd, &dims))
                throw std::runtime_error("coded function objects: symmetric-tensor field " + name +
                                         " of this run is not available to coded code");
            return nullptr;
        } else {
            return findVolOf<F>(name);
        }
    }
    template <class F>
    F* findVolOf(const word& name) const {
        using T = std::conditional_t<std::is_same_v<F, volScalarField>, scalar, vector>;
        const word key = typeName<F>() + ":" + name;
        for (auto& e : cache_)
            if (e.key == key) return static_cast<F*>(e.ptr.get());
        if (!c_->lookupField) return nullptr;
        int nc = 0;
        const double *cells = nullptr, *bnd = nullptr, *dims = nullptr;
        if (!c_->lookupField(c_->host, name.c_str(), &nc, &cells, &bnd, &dims)) return nullptr;
        if (nc != detail::nComponents<T>()) return nullptr;
        std::vector<Field<T>> b;
        for (int i = 0; i < c_->nPatches; ++i)
            b.push_back(detail::readField<T>(bnd ? bnd + nc * c_->patchStart[i] : nullptr, c_->patchSize[i]));
        auto* f = new F(detail::readField<T>(cells, c_->nCells), name, GeometricBoundaryField<T>(std::move(b)),
                        dimensionSet(dims), this);
        f->setRunField(true);
        std::function<void()> sync;
        if (detail::codedStored().count(name)) {
            // A field this code stored: OpenFOAM hands out the registered
            // object, so changes reach the run.
            f->autoWrite_ = detail::codedAutoWrite().count(name) > 0;
            sync = [f]() { detail::syncStored(*f); };
        }
        cache_.push_back({key, std::shared_ptr<void>(f, [](void* p) { delete static_cast<F*>(p); }), sync});
        return f;
    }

public:
    // regIOobject::store of a field the code made: registered in the run,
    // owned by this mesh's cache for the rest of the call.
    template <class F>
    F& adopt(F* f) const {
        static_assert(std::is_same_v<F, volScalarField> || std::is_same_v<F, volVectorField>,
                      "VelaCFD coded function objects store volScalarField and volVectorField only");
        f->setMesh(this);
        f->store();
        detail::codedStored().insert(f->name());
        if (f->autoWrite_) detail::codedAutoWrite()[f->name()] = detail::nComponents<typename F::value_type>();
        cache_.push_back({typeName<F>() + ":" + f->name(),
                          std::shared_ptr<void>(f, [](void* p) { delete static_cast<F*>(p); }),
                          [f]() { detail::syncStored(*f); }});
        return *f;
    }
    // After the code ran: stored fields' values go back to the run.
    void syncStored() const {
        for (auto& e : cache_)
            if (e.sync) e.sync();
    }
    // At a write time, before the code runs: OpenFOAM writes AUTO_WRITE
    // stored fields with the run's other fields (runTime.write()), before
    // the function objects execute, so with the values of the last call.
    void writeStored() const {
        for (const auto& [name, nc] : detail::codedAutoWrite()) {
            if (nc == 1) {
                if (volScalarField* f = findVolOf<volScalarField>(name)) f->write();
            } else if (volVectorField* f = findVolOf<volVectorField>(name)) {
                f->write();
            }
        }
    }

private:
    const VelaCodedContext* c_;
    volVectorField C_;
    scalarField V_;
    Time time_;
    polyBoundaryMesh boundaryMesh_;
    fvBoundaryMesh boundary_;
    cellZoneMesh cellZones_;
    faceZoneMesh faceZones_;
    mutable std::shared_ptr<surfaceScalarField> magSf_;
    mutable std::unique_ptr<objectRegistry> db_;
    struct Cached {
        word key;
        std::shared_ptr<void> ptr;
        std::function<void()> sync;
    };
    mutable std::vector<Cached> cache_;
};

template <class T>
volField<T>::volField(const IOobject& io, const fvMesh& mesh, const dimensioned<T>& v)
    : Field<T>(mesh.nCells(), v.value()), name_(io.name()), dims_(v.dimensions()), mesh_(&mesh) {
    autoWrite_ = io.writeOpt() == IOobject::AUTO_WRITE;
    std::vector<Field<T>> b;
    for (label i = 0; i < mesh.boundaryMesh().size(); ++i) b.emplace_back(mesh.boundaryMesh()[i].size(), v.value());
    boundary_ = Boundary(std::move(b));
}

template <class T>
volField<T>::volField(const IOobject& io, const fvMesh& mesh, const dimensioned<T>& v, const word& patchType)
    : volField(io, mesh, v) {
    patchType_ = patchType;
}

template <class T>
tmp<volField<T>> volField<T>::New(const word& name, const fvMesh& mesh, const dimensioned<T>& v,
                                  const word& patchType) {
    return tmp<volField<T>>(volField<T>(IOobject(name), mesh, v, patchType));
}
template <class T>
tmp<volField<T>> volField<T>::New(const word& name, const fvMesh& mesh, const dimensionSet& d,
                                  const word& patchType) {
    return tmp<volField<T>>(volField<T>(IOobject(name), mesh, d, patchType));
}

template <class T>
volField<T>::volField(const IOobject& io, const fvMesh& mesh, const dimensionSet& d, const word& patchType)
    : volField(io, mesh, dimensioned<T>(io.name(), d, Field<T>(1, Foam::zero{})[0])) {
    patchType_ = patchType;
}

namespace detail {
template <class T>
std::vector<double> flatBoundary(const VelaCodedContext& c, const GeometricBoundaryField<T>& bf, const word& name) {
    constexpr int nc = nComponents<T>();
    std::vector<double> bnd(static_cast<std::size_t>(nc * c.nBoundaryFaces), 0.0);
    for (int i = 0; i < c.nPatches && i < bf.size(); ++i) {
        if (bf[i].size() != c.patchSize[i])
            throw std::runtime_error("patch " + word(c.patchNames[i]) + " of " + name + " has " +
                                     std::to_string(bf[i].size()) + " values for " + std::to_string(c.patchSize[i]) +
                                     " faces");
        writeField(bnd.data() + nc * c.patchStart[i], bf[i]);
    }
    return bnd;
}
inline VelaCodedContext& foContext(const char* what) {
    VelaCodedContext* c = context();
    if (!c || !c->writeField) throw std::runtime_error(std::string(what) + ": only in function objects");
    return *c;
}
}  // namespace detail
inline std::vector<Field<scalar>> surfaceScalarField::boundaryField() const {
    VelaCodedContext& c = detail::foContext("surfaceScalarField::boundaryField()");
    if (!c.patchFaceStart) throw std::runtime_error("surfaceScalarField::boundaryField(): only in function objects");
    std::vector<Field<scalar>> b;
    for (int i = 0; i < c.nPatches; ++i) {
        Field<scalar> f(static_cast<label>(c.patchSize[i]));
        for (long k = 0; k < c.patchSize[i]; ++k) f[static_cast<label>(k)] = all_[static_cast<label>(c.patchFaceStart[i] + k)];
        b.push_back(std::move(f));
    }
    return b;
}

template <class T>
bool volField<T>::write() const {
    VelaCodedContext& c = detail::foContext("write()");
    if (this->size() != c.nCells) throw std::runtime_error("write(): field " + name_ + " is not a cell field");
    constexpr int nc = detail::nComponents<T>();
    std::vector<double> cells(static_cast<std::size_t>(nc * c.nCells));
    detail::writeField(cells.data(), static_cast<const Field<T>&>(*this));
    const std::vector<double> bnd = detail::flatBoundary(c, boundary_, name_);
    // mode: 1 a field of the run, 2 zeroGradient patches (evaluated by the
    // run), 0 calculated patches with the code's values.
    const int mode = runField_ ? 1 : patchType_ == "zeroGradient" ? 2 : 0;
    const word path = !runField_ && instance_ == "constant" ? word("constant/" + name_) : name_;
    return c.writeField(c.host, path.c_str(), nc, cells.data(), bnd.data(), dims_.e, mode) != 0;
}

// OpenFOAM's IOField: a plain list of values written as <instance>/<name>.
template <class T>
class IOField : public Field<T> {
public:
    IOField(const IOobject& io, const Field<T>& f) : Field<T>(f), io_(io) {}
    IOField(const IOobject& io, label n) : Field<T>(n), io_(io) {}
    const word& name() const { return io_.name(); }
    bool write() const {
        VelaCodedContext& c = detail::foContext("write()");
        if (!c.writeIOField) throw std::runtime_error("write(): IOField " + io_.name() + " cannot be written here");
        constexpr int nc = detail::nComponents<T>();
        std::vector<double> v(static_cast<std::size_t>(nc * this->size()));
        detail::writeField(v.data(), static_cast<const Field<T>&>(*this));
        return c.writeIOField(c.host, io_.instance().c_str(), io_.name().c_str(), nc, static_cast<long>(this->size()),
                              v.data()) != 0;
    }

private:
    IOobject io_;
};
using scalarIOField = IOField<scalar>;
using vectorIOField = IOField<vector>;
using tensorIOField = IOField<tensor>;

template <class T>
void volField<T>::correctBoundaryConditions() {
    if (!runField_) return;  // calculated patches keep their values
    VelaCodedContext& c = detail::foContext("correctBoundaryConditions()");
    constexpr int nc = detail::nComponents<T>();
    std::vector<double> cells(static_cast<std::size_t>(nc * c.nCells));
    detail::writeField(cells.data(), static_cast<const Field<T>&>(*this));
    std::vector<double> bnd(static_cast<std::size_t>(nc * c.nBoundaryFaces), 0.0);
    if (!c.storeField || !c.storeField(c.host, name_.c_str(), nc, cells.data(), bnd.data()))
        throw std::runtime_error("correctBoundaryConditions(): no field " + name_ + " in the run");
    for (int i = 0; i < c.nPatches && i < boundary_.size(); ++i)
        boundary_[i] = detail::readField<T>(bnd.data() + nc * c.patchStart[i], c.patchSize[i]);
}

template <class T>
void volField<T>::store() {
    if (runField_) return;  // already a field of the run
    VelaCodedContext& c = detail::foContext("store()");
    if (this->size() != c.nCells) throw std::runtime_error("store(): field " + name_ + " is not a cell field");
    if (!c.registerField) throw std::runtime_error("store(): not available here");
    constexpr int nc = detail::nComponents<T>();
    std::vector<double> cells(static_cast<std::size_t>(nc * c.nCells));
    detail::writeField(cells.data(), static_cast<const Field<T>&>(*this));
    if (!c.registerField(c.host, name_.c_str(), nc, cells.data(), dims_.e, patchType_.c_str()))
        throw std::runtime_error("store(): cannot register field " + name_ + " (a field of that name exists, or " +
                                 "patch type " + patchType_ + " is not calculated or zeroGradient)");
    runField_ = true;
}

template <class T>
void detail::syncStored(volField<T>& f) {
    f.correctBoundaryConditions();
}

template <class T>
word volField<T>::objectPath() const {
    VelaCodedContext* c = detail::context();
    return word(c && c->timeName ? c->timeName : "") + "/" + name_;
}

// fvc::grad of a field of the run (function objects): the run computes it
// from the field's values in the run, with the grad(<name>) scheme of
// fvSchemes and boundary values corrected by the patch normal gradient,
// as OpenFOAM's gaussGrad/leastSquares do. Changes the code made to its
// copy of the field are not seen.
namespace fvc {
template <class T>
auto grad(const volField<T>& f) {
    static_assert(std::is_same_v<T, scalar> || std::is_same_v<T, vector>,
                  "VelaCFD fvc::grad takes volScalarField and volVectorField");
    using R = std::conditional_t<std::is_same_v<T, scalar>, vector, tensor>;
    constexpr int nr = std::is_same_v<T, scalar> ? 3 : 9;
    VelaCodedContext& c = detail::foContext("fvc::grad");
    if (!c.gradField) throw std::runtime_error("fvc::grad: not available here");
    int nc = 0;
    const double *cells = nullptr, *bnd = nullptr;
    if (f.isRunField()) {
        if (!c.gradField(c.host, f.name().c_str(), &nc, &cells, &bnd) || nc != nr)
            throw std::runtime_error("fvc::grad: no field " + f.name() + " in this run");
    } else {
        // A field the code made: its own values, patches as calculated.
        if (f.size() != c.nCells || !c.gradValues)
            throw std::runtime_error("fvc::grad: field " + f.name() + " is not a cell field of this mesh");
        constexpr int nv = detail::nComponents<T>();
        std::vector<double> in(static_cast<std::size_t>(nv * c.nCells));
        detail::writeField(in.data(), static_cast<const Field<T>&>(f));
        const std::vector<double> b = detail::flatBoundary(c, f.boundaryField(), f.name());
        if (!c.gradValues(c.host, f.name().c_str(), nv, in.data(), b.data(), &cells, &bnd))
            throw std::runtime_error("fvc::grad: cannot take the gradient of " + f.name());
    }
    auto read = [](const double* p, long n) {
        Field<R> r(static_cast<label>(n));
        for (label i = 0; i < r.size(); ++i)
            for (int k = 0; k < nr; ++k) r[i][k] = p[nr * i + k];
        return r;
    };
    std::vector<Field<R>> b;
    for (int i = 0; i < c.nPatches; ++i) b.push_back(read(bnd + nr * c.patchStart[i], c.patchSize[i]));
    return volField<R>(read(cells, c.nCells), "grad(" + f.name() + ")", GeometricBoundaryField<R>(std::move(b)),
                       f.dimensions() / dimLength, f.meshPtr());
}
// Linear interpolation of a volume scalar field of the run to the faces
// (OpenFOAM's fvc::interpolate with a linear interpolation scheme).
inline surfaceScalarField interpolate(const volField<scalar>& f) {
    VelaCodedContext& c = detail::foContext("fvc::interpolate");
    const double *faces = nullptr, *dims = nullptr;
    if (!c.surfaceField || !c.surfaceField(c.host, f.name().c_str(), 0, &faces, &dims))
        throw std::runtime_error("fvc::interpolate: no field " + f.name() +
                                 " in this run (fvc::interpolate takes fields of the run)");
    return surfaceScalarField(detail::readField<scalar>(faces, c.nAllFaces), static_cast<label>(c.nInternalFaces),
                              "interpolate(" + f.name() + ")", dimensionSet(dims));
}
// The volume integral over the domain (all processes).
template <class T>
dimensioned<T> domainIntegrate(const volField<T>& f) {
    return dimensioned<T>("domainIntegrate(" + f.name() + ")", f.dimensions() * dimensionSet(0, 3, 0),
                          gSum(f.mesh().V() * static_cast<const Field<T>&>(f)));
}
}  // namespace fvc

// max/min of a volume field: over its cells and boundary values, on all
// processes (OpenFOAM's max(GeometricField), a dimensioned value).
template <class T>
dimensioned<T> max(const volField<T>& f) {
    T m = f.empty() ? uniformValue<T>(-VGREAT) : max(static_cast<const Field<T>&>(f));
    const auto& b = f.boundaryField();
    for (label i = 0; i < b.size(); ++i)
        if (!b[i].empty()) m = max(m, max(b[i]));
    detail::reduce(m, 2);
    return dimensioned<T>("max(" + f.name() + ")", f.dimensions(), m);
}
template <class T>
dimensioned<T> min(const volField<T>& f) {
    T m = f.empty() ? uniformValue<T>(VGREAT) : min(static_cast<const Field<T>&>(f));
    const auto& b = f.boundaryField();
    for (label i = 0; i < b.size(); ++i)
        if (!b[i].empty()) m = min(m, min(b[i]));
    detail::reduce(m, 1);
    return dimensioned<T>("min(" + f.name() + ")", f.dimensions(), m);
}

// ------------------------------------------------ volume field arithmetic
// Results take the values of the operation on the cells and on every
// boundary face (OpenFOAM's calculated patches), the dimensions of the
// operation and an expression name.
namespace detail {
template <class X>
struct isVol : std::false_type {};
template <class T>
struct isVol<volField<T>> : std::true_type {};
template <class X>
struct isDim : std::false_type {};
template <class T>
struct isDim<dimensioned<T>> : std::true_type {};
template <class X>
constexpr bool isPlain = std::is_arithmetic_v<X> || std::is_same_v<X, vector> || std::is_same_v<X, tensor> ||
                         std::is_same_v<X, sphericalTensor> || std::is_same_v<X, symmTensor>;

template <class X>
decltype(auto) val(const X& x) {
    if constexpr (isDim<X>::value)
        return x.value();
    else
        return (x);
}
template <class X>
dimensionSet dimsOf(const X& x) {
    if constexpr (isDim<X>::value || isVol<X>::value)
        return x.dimensions();
    else
        return dimless;
}
template <class X>
word nameOf(const X& x) {
    if constexpr (isDim<X>::value || isVol<X>::value) {
        return x.name();
    } else if constexpr (std::is_arithmetic_v<X>) {
        std::ostringstream os;
        os << x;
        return os.str();
    } else {
        return "vector";
    }
}
inline dimensionSet opDims(char op, const dimensionSet& a, const dimensionSet& b) {
    if (op == '*' || op == '&' || op == '^') return a * b;
    if (op == '/' || op == '|') return a / b;  // '|': the division of volume fields
    return a;
}
template <class X>
const fvMesh* meshOf(const X& x) {
    if constexpr (isVol<X>::value)
        return x.hasMesh() ? &x.mesh() : nullptr;
    else
        return nullptr;
}
}  // namespace detail

#define VELA_CODED_VOL_BINARY(OP, CH)                                                                         \
    template <class A, class B>                                                                               \
    auto operator OP(const volField<A>& a, const volField<B>& b) {                                            \
        using R = decltype(a[0] OP b[0]);                                                                     \
        const Field<A>& fa = a;                                                                               \
        const Field<B>& fb = b;                                                                               \
        std::vector<Field<R>> bf;                                                                             \
        for (label i = 0; i < a.boundaryField().size(); ++i)                                                  \
            bf.push_back(a.boundaryField()[i] OP b.boundaryField()[i]);                                       \
        return volField<R>(fa OP fb, "(" + a.name() + #CH + b.name() + ")",                                    \
                           GeometricBoundaryField<R>(std::move(bf)),                                          \
                           detail::opDims(#CH[0], a.dimensions(), b.dimensions()), a.meshPtr());              \
    }                                                                                                         \
    template <class A, class B, class = std::enable_if_t<detail::isPlain<B> || detail::isDim<B>::value>>       \
    auto operator OP(const volField<A>& a, const B& b) {                                                      \
        const auto& v = detail::val(b);                                                                       \
        using R = decltype(a[0] OP v);                                                                        \
        const Field<A>& fa = a;                                                                               \
        std::vector<Field<R>> bf;                                                                             \
        for (label i = 0; i < a.boundaryField().size(); ++i) bf.push_back(a.boundaryField()[i] OP v);         \
        return volField<R>(fa OP v, "(" + a.name() + #CH + detail::nameOf(b) + ")",                            \
                           GeometricBoundaryField<R>(std::move(bf)),                                          \
                           detail::opDims(#CH[0], a.dimensions(), detail::dimsOf(b)), a.meshPtr());           \
    }                                                                                                         \
    template <class A, class B, class = std::enable_if_t<detail::isPlain<A> || detail::isDim<A>::value>>       \
    auto operator OP(const A& a, const volField<B>& b) {                                                      \
        const auto& v = detail::val(a);                                                                       \
        using R = decltype(v OP b[0]);                                                                        \
        const Field<B>& fb = b;                                                                               \
        std::vector<Field<R>> bf;                                                                             \
        for (label i = 0; i < b.boundaryField().size(); ++i) bf.push_back(v OP b.boundaryField()[i]);         \
        return volField<R>(v OP fb, "(" + detail::nameOf(a) + #CH + b.name() + ")",                            \
                           GeometricBoundaryField<R>(std::move(bf)),                                          \
                           detail::opDims(#CH[0], detail::dimsOf(a), b.dimensions()), b.meshPtr());           \
    }
VELA_CODED_VOL_BINARY(+, +)
VELA_CODED_VOL_BINARY(-, -)
VELA_CODED_VOL_BINARY(*, *)
VELA_CODED_VOL_BINARY(/, |)
VELA_CODED_VOL_BINARY(&, &)
VELA_CODED_VOL_BINARY(^, ^)
VELA_CODED_VOL_BINARY(&&, &&)
#undef VELA_CODED_VOL_BINARY

template <class A>
volField<A> operator-(const volField<A>& a) {
    std::vector<Field<A>> bf;
    for (label i = 0; i < a.boundaryField().size(); ++i) bf.push_back(-a.boundaryField()[i]);
    return volField<A>(-static_cast<const Field<A>&>(a), "-" + a.name(), GeometricBoundaryField<A>(std::move(bf)),
                       a.dimensions(), a.meshPtr());
}

// Functions of volume fields; P: power of the dimensions (0: dimensionless).
#define VELA_CODED_VOL_UNARY(F, P)                                                                   \
    template <class A>                                                                               \
    auto F(const volField<A>& a) {                                                                   \
        const Field<A>& fa = a;                                                                      \
        using R = typename decltype(F(fa))::value_type;                                              \
        std::vector<Field<R>> bf;                                                                    \
        for (label i = 0; i < a.boundaryField().size(); ++i) bf.push_back(F(a.boundaryField()[i]));  \
        return volField<R>(F(fa), #F "(" + a.name() + ")", GeometricBoundaryField<R>(std::move(bf)), \
                           pow(a.dimensions(), P), a.meshPtr());                                     \
    }                                                                                                \
    template <class A>                                                                               \
    auto F(const tmp<volField<A>>& a) {                                                              \
        return F(a());                                                                               \
    }
VELA_CODED_VOL_UNARY(mag, 1)
VELA_CODED_VOL_UNARY(magSqr, 2)
VELA_CODED_VOL_UNARY(sqr, 2)
VELA_CODED_VOL_UNARY(sqrt, 0.5)
VELA_CODED_VOL_UNARY(cbrt, 1.0 / 3.0)
VELA_CODED_VOL_UNARY(exp, 0)
VELA_CODED_VOL_UNARY(log, 0)
VELA_CODED_VOL_UNARY(log10, 0)
VELA_CODED_VOL_UNARY(sin, 0)
VELA_CODED_VOL_UNARY(cos, 0)
VELA_CODED_VOL_UNARY(tan, 0)
VELA_CODED_VOL_UNARY(asin, 0)
VELA_CODED_VOL_UNARY(acos, 0)
VELA_CODED_VOL_UNARY(atan, 0)
VELA_CODED_VOL_UNARY(sinh, 0)
VELA_CODED_VOL_UNARY(cosh, 0)
VELA_CODED_VOL_UNARY(tanh, 0)
VELA_CODED_VOL_UNARY(sign, 0)
VELA_CODED_VOL_UNARY(pos, 0)
VELA_CODED_VOL_UNARY(pos0, 0)
VELA_CODED_VOL_UNARY(neg, 0)
VELA_CODED_VOL_UNARY(normalised, 0)
VELA_CODED_VOL_UNARY(symm, 1)
VELA_CODED_VOL_UNARY(twoSymm, 1)
VELA_CODED_VOL_UNARY(tr, 1)
#undef VELA_CODED_VOL_UNARY

inline volField<scalar> pow(const volField<scalar>& a, scalar e) {
    std::vector<Field<scalar>> bf;
    for (label i = 0; i < a.boundaryField().size(); ++i) bf.push_back(pow(a.boundaryField()[i], e));
    return volField<scalar>(pow(static_cast<const Field<scalar>&>(a), e), "pow(" + a.name() + ")",
                            GeometricBoundaryField<scalar>(std::move(bf)), pow(a.dimensions(), e), a.meshPtr());
}

// dimensioned values: arithmetic with values, dimensioned values and
// fields (Field results).
#define VELA_CODED_DIM_BINARY(OP, CH)                                                                        \
    template <class A, class B>                                                                              \
    auto operator OP(const dimensioned<A>& a, const dimensioned<B>& b) {                                     \
        using R = decltype(a.value() OP b.value());                                                          \
        return dimensioned<R>("(" + a.name() + #CH + b.name() + ")",                                          \
                              detail::opDims(#CH[0], a.dimensions(), b.dimensions()), a.value() OP b.value()); \
    }                                                                                                        \
    template <class A, class B, class = std::enable_if_t<detail::isPlain<B>>>                                 \
    auto operator OP(const dimensioned<A>& a, const B& b) {                                                  \
        using R = decltype(a.value() OP b);                                                                  \
        return dimensioned<R>("(" + a.name() + #CH + detail::nameOf(b) + ")", a.dimensions(), a.value() OP b); \
    }                                                                                                        \
    template <class A, class B, class = std::enable_if_t<detail::isPlain<A>>>                                 \
    auto operator OP(const A& a, const dimensioned<B>& b) {                                                  \
        using R = decltype(a OP b.value());                                                                  \
        const dimensionSet d = (#CH[0] == '|') ? dimless / b.dimensions() : b.dimensions();                  \
        return dimensioned<R>("(" + detail::nameOf(a) + #CH + b.name() + ")", d, a OP b.value());             \
    }                                                                                                        \
    template <class A, class B>                                                                              \
    auto operator OP(const dimensioned<A>& a, const Field<B>& b) {                                           \
        return a.value() OP b;                                                                               \
    }                                                                                                        \
    template <class A, class B>                                                                              \
    auto operator OP(const Field<A>& a, const dimensioned<B>& b) {                                           \
        return a OP b.value();                                                                               \
    }
VELA_CODED_DIM_BINARY(+, +)
VELA_CODED_DIM_BINARY(-, -)
VELA_CODED_DIM_BINARY(*, *)
VELA_CODED_DIM_BINARY(/, |)
VELA_CODED_DIM_BINARY(&, &)
VELA_CODED_DIM_BINARY(^, ^)
#undef VELA_CODED_DIM_BINARY
template <class A>
dimensioned<A> operator-(const dimensioned<A>& a) {
    return dimensioned<A>("-" + a.name(), a.dimensions(), -a.value());
}
inline dimensioned<scalar> sqr(const dimensioned<scalar>& a) {
    return dimensioned<scalar>("sqr(" + a.name() + ")", pow(a.dimensions(), 2), a.value() * a.value());
}
inline dimensioned<scalar> sqrt(const dimensioned<scalar>& a) {
    return dimensioned<scalar>("sqrt(" + a.name() + ")", pow(a.dimensions(), 0.5), std::sqrt(a.value()));
}
inline dimensioned<scalar> pow(const dimensioned<scalar>& a, scalar e) {
    return dimensioned<scalar>("pow(" + a.name() + ")", pow(a.dimensions(), e), std::pow(a.value(), e));
}
template <class A>
dimensioned<scalar> mag(const dimensioned<A>& a) {
    return dimensioned<scalar>("mag(" + a.name() + ")", a.dimensions(), mag(a.value()));
}

// Reductions with an operation object, as OpenFOAM's reduce(x, maxOp<T>()).
template <class T>
struct sumOp {};
// OpenFOAM's Pstream: the master process writes the files.
struct Pstream {
    static bool master() {
        VelaCodedContext* c = detail::context();
        return !c || c->rank == 0;
    }
    static bool parRun() { return false; }
};
struct UPstream : Pstream {};
template <class T>
struct minOp {};
template <class T>
struct maxOp {};
template <class T>
void reduce(T& v, sumOp<T>) {
    detail::reduce(v, 0);
}
template <class T>
void reduce(T& v, minOp<T>) {
    detail::reduce(v, 1);
}
template <class T>
void reduce(T& v, maxOp<T>) {
    detail::reduce(v, 2);
}
template <class T, class Op>
T returnReduce(T v, Op op) {
    reduce(v, op);
    return v;
}

// The equation of a field: diagonal and source of its matrix (source on
// the right-hand side, as OpenFOAM's fvMatrix::source()).
template <class T>
class fvMatrix {
public:
    explicit fvMatrix(const VelaCodedContext& c)
        : psi_(detail::readField<T>(c.psi, c.nCells), c.fieldName),
          source_(detail::readField<T>(c.source, c.nCells)),
          diag_(detail::readField<scalar>(c.diag, c.nCells)) {}
    const volField<T>& psi() const { return psi_; }
    Field<T>& source() { return source_; }
    scalarField& diag() { return diag_; }
    const Field<T>& source() const { return source_; }
    const scalarField& diag() const { return diag_; }
    void store(const VelaCodedContext& c) const {
        checkSizes(source_, psi_, "source");
        checkSizes(diag_, psi_, "diag");
        detail::writeField(c.source, source_);
        detail::writeField(c.diag, diag_);
    }

private:
    volField<T> psi_;
    Field<T> source_;
    scalarField diag_;
};
using fvScalarMatrix = fvMatrix<scalar>;
using fvVectorMatrix = fvMatrix<vector>;

template <class T>
class codedSourceBase {
public:
    explicit codedSourceBase(VelaCodedContext& c)
        : mesh_(c), cells_(static_cast<std::size_t>(c.nSelected)), V_(c.selectionVolume), c_(c) {
        for (long i = 0; i < c.nSelected; ++i) cells_[static_cast<std::size_t>(i)] = c.cells[i];
    }
    const fvMesh& mesh() const { return mesh_; }
    word name() const { return c_.patchName; }
    const labelList& cells() const { return cells_; }

protected:
    fvMesh mesh_;
    labelList cells_;
    scalar V_;
    VelaCodedContext& c_;
};

// ------------------------------------------------- coded function objects
// The function object's dictionary as codeRead sees it (scalar, label,
// word, Switch and vector entries).
// dictionary::entries(k1, v1, k2, v2, ...): keywords and values written as
// text, for dictionaryEntry in #codeStream output.
struct dictionaryEntryList {
    std::vector<std::pair<std::string, std::string>> kv;
};
template <class V>
std::string entryValueText(const V& v) {
    std::string t;
    {
        Ostream os(&t, 17);
        os << v;
        os.flush();
    }
    return t;
}
inline void addEntries(dictionaryEntryList&) {}
template <class K, class V, class... R>
void addEntries(dictionaryEntryList& l, const K& k, const V& v, const R&... rest) {
    l.kv.emplace_back(std::string(k), entryValueText(v));
    addEntries(l, rest...);
}

// OpenFOAM 14's #codeDict: the entries the code sets on `dict`, written
// out in order as dictionary entries (a later set of a keyword replaces it).
inline word name(const label i) { return std::to_string(i); }
class codeDictEntries {
public:
    void set(const word& key, const dictionaryEntryList& e) {
        std::string t = "\n{\n";
        for (const auto& [k, v] : e.kv) t += "    " + k + " " + v + ";\n";
        put(key, t + "}\n");
    }
    template <class V>
    void set(const word& key, const V& v) {
        put(key, " " + entryValueText(v) + ";\n");
    }
    template <class V>
    void add(const word& key, const V& v) {
        set(key, v);
    }
    void write(Ostream& os) const {
        std::string t;
        for (const auto& [k, v] : e_) t += k + v;
        os << t.c_str();
    }

private:
    void put(const word& key, const std::string& text) {
        for (auto& kv : e_)
            if (kv.first == key) {
                kv.second = text;
                return;
            }
        e_.emplace_back(key, text);
    }
    std::vector<std::pair<std::string, std::string>> e_;
};

class dictionary {
public:
    template <class... A>
    static dictionaryEntryList entries(const A&... a) {
        static_assert(sizeof...(A) % 2 == 0, "dictionary::entries takes keyword, value pairs");
        dictionaryEntryList l;
        addEntries(l, a...);
        return l;
    }
    explicit dictionary(const VelaCodedContext& c, word scope = "") : c_(&c), scope_(std::move(scope)) {}
    bool found(const word& key) const { return text(key) != nullptr || isDict(key); }
    bool isDict(const word& key) const {
        return c_->dictEntry && c_->dictEntry(c_->host, (scope_ + key + "/").c_str()) != nullptr;
    }
    // A sub-dictionary (entries looked up under it), or this dictionary.
    dictionary optionalSubDict(const word& key) const { return isDict(key) ? dictionary(*c_, scope_ + key + "/") : *this; }
    dictionary subDict(const word& key) const {
        if (!isDict(key)) throw std::runtime_error("keyword " + key + " is not a sub-dictionary");
        return dictionary(*c_, scope_ + key + "/");
    }
    dictionary subOrEmptyDict(const word& key) const { return dictionary(*c_, scope_ + key + "/"); }
    template <class T>
    T get(const word& key) const {
        const char* t = text(key);
        if (!t) throw std::runtime_error("keyword " + key + " is undefined in the function object's dictionary");
        return parse<T>(key, t);
    }
    template <class T>
    T getOrDefault(const word& key, const T& deflt) const {
        const char* t = text(key);
        return t ? parse<T>(key, t) : deflt;
    }
    template <class T>
    T lookupOrDefault(const word& key, const T& deflt) const {
        return getOrDefault<T>(key, deflt);
    }
    template <class T>
    bool readIfPresent(const word& key, T& v) const {
        const char* t = text(key);
        if (t) v = parse<T>(key, t);
        return t != nullptr;
    }
    template <class T>
    void readEntry(const word& key, T& v) const {
        v = get<T>(key);
    }

private:
    const char* text(const word& key) const {
        return c_->dictEntry ? c_->dictEntry(c_->host, (scope_ + key).c_str()) : nullptr;
    }
    template <class T>
    static T parse(const word& key, const std::string& t) {
        auto bad = [&]() { return std::runtime_error("entry " + key + ": cannot read \"" + t + "\""); };
        auto number = [&](const std::string& x) {
            char* end = nullptr;
            const double v = std::strtod(x.c_str(), &end);
            if (end == x.c_str() || *end) throw bad();
            return v;
        };
        if constexpr (std::is_same_v<T, bool>) {
            if (t == "on" || t == "yes" || t == "true" || t == "1" || t == "y" || t == "t") return true;
            if (t == "off" || t == "no" || t == "false" || t == "0" || t == "n" || t == "f" || t == "none")
                return false;
            throw bad();
        } else if constexpr (std::is_same_v<T, vector>) {
            std::istringstream is(t);
            std::string a, b, c;
            char o = 0, e = 0;
            if (!(is >> o) || o != '(' || !(is >> a >> b >> c)) throw bad();
            if (!c.empty() && c.back() == ')') {
                c.pop_back();
            } else if (!(is >> e) || e != ')') {
                throw bad();
            }
            return vector(number(a), number(b), number(c));
        } else if constexpr (std::is_same_v<T, wordRes>) {
            // ( a "b.*" ... ): quoted entries are regular expressions.
            wordRes r;
            std::size_t i = t.find('(');
            if (i == std::string::npos) throw bad();
            for (++i; i < t.size();) {
                const char ch = t[i];
                if (std::isspace(static_cast<unsigned char>(ch))) {
                    ++i;
                } else if (ch == ')') {
                    return r;
                } else if (ch == '"') {
                    const std::size_t e = t.find('"', i + 1);
                    if (e == std::string::npos) throw bad();
                    r.emplace_back(t.substr(i + 1, e - i - 1), true);
                    i = e + 1;
                } else {
                    std::size_t e = i;
                    while (e < t.size() && !std::isspace(static_cast<unsigned char>(t[e])) && t[e] != ')') ++e;
                    r.emplace_back(t.substr(i, e - i), false);
                    i = e;
                }
            }
            throw bad();
        } else if constexpr (std::is_same_v<T, wordRe>) {
            if (t.size() >= 2 && t.front() == '"' && t.back() == '"') return wordRe(t.substr(1, t.size() - 2), true);
            return wordRe(t, false);
        } else if constexpr (std::is_arithmetic_v<T>) {
            return static_cast<T>(number(t));
        } else {
            std::string w = t;
            if (w.size() >= 2 && w.front() == '"' && w.back() == '"') w = w.substr(1, w.size() - 2);
            return T(w);
        }
    }
    const VelaCodedContext* c_;
    word scope_;
};

// Base of a coded function object: mesh(), time_ and name() as in
// OpenFOAM's generated class; the generated code adds read(), execute(),
// write() and end(), and the codeData members.
// OpenFOAM's regIOobject::store(ptr): the run keeps the field (later calls
// find it with getObjectPtr/lookupObject).
class regIOobject {
public:
    template <class F>
    static F& store(F* p) {
        return p->mesh().adopt(p);
    }
};

class codedFunctionObjectBase {
public:
    explicit codedFunctionObjectBase(VelaCodedContext& c) : mesh_(std::make_unique<fvMesh>(c)), time_(c), c_(&c) {}
    virtual ~codedFunctionObjectBase() = default;
    const fvMesh& mesh() const { return *mesh_; }
    word name() const { return c_->patchName ? c_->patchName : ""; }
    // The codeContext sub-dictionary (empty when absent).
    dictionary codeContext() const { return dictionary(*c_, "codeContext/"); }
    // Function objects log (OpenFOAM's `log` switch, on by default).
    bool log = true;
    // New mesh, fields and time for each call.
    void refresh(VelaCodedContext& c) {
        c_ = &c;
        mesh_ = std::make_unique<fvMesh>(c);
        time_ = Time(c);
    }
    void syncStored() const { mesh_->syncStored(); }
    void writeStored() const {
        if (c_->writeTime) mesh_->writeStored();
    }

private:
    std::unique_ptr<fvMesh> mesh_;

protected:
    Time time_;
    VelaCodedContext* c_;
};

// Base of a coded motion solver (OpenFOAM's codedPoints0MotionSolver): the
// generated code is curPoints(), with mesh().time(), points0() and
// mesh().points() (the current points).
class codedMotionMesh {
public:
    explicit codedMotionMesh(const VelaCodedContext& c) : time_(c), c_(&c) {}
    const Time& time() const { return time_; }
    label nPoints() const { return static_cast<label>(c_->nPoints); }
    Field<vector> points() const { return detail::readField<vector>(c_->points, c_->nPoints); }

private:
    Time time_;
    const VelaCodedContext* c_;
};

class codedMotionSolverBase {
public:
    explicit codedMotionSolverBase(VelaCodedContext& c)
        : mesh_(c), points0_(detail::readField<vector>(c.points0, c.nPoints)), c_(&c) {}
    virtual ~codedMotionSolverBase() = default;
    const codedMotionMesh& mesh() const { return mesh_; }
    const Field<vector>& points0() const { return points0_; }
    void storePoints(const Field<vector>& p) const {
        if (p.size() != static_cast<label>(c_->nPoints))
            throw std::runtime_error("curPoints: " + std::to_string(p.size()) + " points returned, the mesh has " +
                                     std::to_string(c_->nPoints));
        detail::writeField(c_->newPoints, p);
    }

private:
    codedMotionMesh mesh_;
    Field<vector> points0_;
    VelaCodedContext* c_;
};

}  // namespace Foam

// #codeStream: runs the code with `os` writing into the text handed back
// through c->streamOut.
template <class F>
int velaCodedStreamRun(VelaCodedContext* c, F&& body) {
    if (c->abiVersion != VELA_CODED_ABI) return 2;
    Foam::detail::context() = c;
    try {
        std::string text;
        {
            Foam::Ostream os(&text, c->streamPrecision);
            body(os);
            os.flush();
        }
        c->streamOut(c->host, text.c_str());
        Foam::Info.flush();
        Foam::Pout.flush();
    } catch (const std::exception& e) {
        std::snprintf(c->error, static_cast<std::size_t>(c->errorSize), "%s", e.what());
        Foam::detail::context() = nullptr;
        return 1;
    }
    Foam::detail::context() = nullptr;
    return 0;
}

// coded Function1 (OpenFOAM's codedFunction1): the code is the body of
// value(x); it sees only its argument x.
namespace Foam {
template <class T>
class codedFunction1Base {
public:
    explicit codedFunction1Base(VelaCodedContext& c) : c_(&c) {}

protected:
    VelaCodedContext* c_;
};

// The dictionary of a coded PatchFunction1 (OpenFOAM.com's
// dictionaryContent): its entries, through VelaCFD.
// A named sub-dictionary written as #codeStream output.
class dictionaryEntry {
public:
    dictionaryEntry(const word& name, const dictionary&, const dictionaryEntryList& entries)
        : name_(name), entries_(entries) {}
    friend Ostream& operator<<(Ostream& os, const dictionaryEntry& e) {
        os << e.name_.c_str() << "\n{\n";
        for (const auto& [k, v] : e.entries_.kv) os << "    " << k.c_str() << " " << v.c_str() << ";\n";
        return os << "}\n";
    }

private:
    word name_;
    dictionaryEntryList entries_;
};

class dictionaryContent {
public:
    explicit dictionaryContent(const VelaCodedContext& c) : dict_(c) {}
    const dictionary& dict() const { return dict_; }

private:
    dictionary dict_;
};

// Function1<T>::New(key, dict[, db]) in coded PatchFunction1 code: a
// Function1 entry of the coded entry's dictionary, evaluated by VelaCFD.
template <class T>
class Function1 {
public:
    explicit Function1(word key) : key_(std::move(key)) {}
    static autoPtr<Function1> New(const word& key, const dictionary&) { return New(key); }
    template <class Db>
    static autoPtr<Function1> New(const word& key, const dictionary&, const Db&) {
        return New(key);
    }
    T value(const scalar x) const {
        VelaCodedContext* c = detail::context();
        double out[3] = {0, 0, 0};
        const int nc = detail::nComponents<T>();
        if (!c || !c->function1Value || !c->function1Value(c->host, key_.c_str(), nc, x, out))
            throw std::runtime_error("Function1 " + key_ + ": no such entry in the coded entry's dictionary");
        return detail::read<T>(out, 0);
    }
    const word& name() const { return key_; }

private:
    static autoPtr<Function1> New(const word& key) {
        VelaCodedContext* c = detail::context();
        double out[3];
        if (!c || !c->function1Value || !c->function1Value(c->host, key.c_str(), detail::nComponents<T>(), 0, out))
            throw std::runtime_error("Function1 " + key + ": no such entry in the coded entry's dictionary");
        return autoPtr<Function1>(std::make_unique<Function1>(key));
    }
    word key_;
};

// coded PatchFunction1 (OpenFOAM.com's codedPatchFunction1): the code is
// the body of value(x) and returns the patch's values; it sees the patch
// (patch(), patch_), the time and its dictionary.
template <class T>
class codedPatchFunction1Base : public dictionaryContent {
public:
    explicit codedPatchFunction1Base(VelaCodedContext& c)
        : dictionaryContent(c), patch_(c), c_(&c), mesh_(std::make_unique<fvMesh>(c)), db_(c) {
        patch_.setMesh(mesh_.get());
    }
    codedPatchFunction1Base(const codedPatchFunction1Base&) = delete;
    codedPatchFunction1Base& operator=(const codedPatchFunction1Base&) = delete;
    const polyPatch& patch() const { return patch_; }
    const objectRegistry& db() const { return db_; }
    const objectRegistry& whichDb() const { return db_; }
    const objectRegistry& obr() const { return db_; }
    const Time& time() const { return db_.time(); }

protected:
    polyPatch patch_;
    VelaCodedContext* c_;

private:
    std::unique_ptr<fvMesh> mesh_;
    objectRegistry db_;
};

// OpenFOAM 14's coded field function: evaluate() sets `field` at the
// locations C (cell centres, or face centres on a patch) at time t.
// (Dimensions are carried by the values but not checked against the
// field's.)
template <class T>
class codedFieldFunctionField : public Field<T> {
public:
    using Field<T>::Field;
    codedFieldFunctionField& operator=(const Field<T>& f) {
        checkSizes(static_cast<const Field<T>&>(*this), f, "=");
        Field<T>::operator=(f);
        return *this;
    }
    codedFieldFunctionField& operator=(const T& v) {
        for (label i = 0; i < this->size(); ++i) (*this)[i] = v;
        return *this;
    }
    codedFieldFunctionField& operator=(const dimensioned<T>& v) { return *this = v.value(); }
    codedFieldFunctionField& operator=(const tmp<Field<T>>& f) { return *this = f(); }
    // The field's values (OpenFOAM's internal-field accessors).
    Field<T>& primitiveFieldRef() { return *this; }
    Field<T>& ref() { return *this; }
    const Field<T>& primitiveField() const { return *this; }
};
template <class T>
class codedFieldFunctionBase {
public:
    explicit codedFieldFunctionBase(VelaCodedContext& c)
        : t("t", dimTime, static_cast<scalar>(c.time)),
          C(detail::readField<vector>(c.Cf, c.nFaces)),
          field(static_cast<label>(c.nFaces)) {}
    const dimensionedScalar t;
    const Field<vector> C;
    codedFieldFunctionField<T> field;
};
}  // namespace Foam
namespace Foam {

// The field of an OpenFOAM 14 coded field function (OpenFOAM's
// DimensionedField): values at the locations C, set by the code.
template <class T>
class codedDimensionedField : public Field<T> {
public:
    using Field<T>::Field;
    Field<T>& primitiveFieldRef() { return *this; }
    const Field<T>& primitiveField() const { return *this; }
    Field<T>& ref() { return *this; }
    codedDimensionedField& operator=(const Field<T>& v) {
        Field<T>::operator=(v);
        return *this;
    }
    codedDimensionedField& operator=(const tmp<Field<T>>& v) { return *this = v(); }
    codedDimensionedField& operator=(const T& v) {
        Field<T>::operator=(v);
        return *this;
    }
    codedDimensionedField& operator=(const dimensioned<T>& v) { return *this = v.value(); }
};
}  // namespace Foam

// OpenFOAM 14 coded field function: f(field, C, t) on c->nCells locations,
// the field read from and written to c->psi.
template <class T, class F>
int velaCodedFieldFunctionRun(VelaCodedContext* c, F f) {
    if (c->abiVersion != VELA_CODED_ABI) return 2;
    Foam::detail::context() = c;
    try {
        const auto n = static_cast<Foam::label>(c->nCells);
        Foam::codedDimensionedField<T> field(n);
        Foam::Field<Foam::vector> C(n);
        for (Foam::label i = 0; i < n; ++i) {
            C[i] = Foam::vector(c->C[3 * i], c->C[3 * i + 1], c->C[3 * i + 2]);
            if constexpr (std::is_same_v<T, Foam::scalar>)
                field[i] = c->psi[i];
            else
                field[i] = Foam::vector(c->psi[3 * i], c->psi[3 * i + 1], c->psi[3 * i + 2]);
        }
        const Foam::dimensionedScalar t("t", Foam::dimensions::time, static_cast<Foam::scalar>(c->time));
        f(field, C, t);
        if (field.size() != n) throw std::runtime_error("the code changed the size of the field");
        for (Foam::label i = 0; i < n; ++i) {
            if constexpr (std::is_same_v<T, Foam::scalar>) {
                c->psi[i] = field[i];
            } else {
                c->psi[3 * i] = field[i].x();
                c->psi[3 * i + 1] = field[i].y();
                c->psi[3 * i + 2] = field[i].z();
            }
        }
        Foam::Info.flush();
        Foam::Pout.flush();
    } catch (const std::exception& e) {
        std::snprintf(c->error, static_cast<std::size_t>(c->errorSize), "%s", e.what());
        Foam::detail::context() = nullptr;
        return 1;
    }
    Foam::detail::context() = nullptr;
    return 0;
}

// Coded Function1: value(x) with x = c->time, written to c->value
// (nComponents values).
template <class T, class F>
int velaCodedFunction1Run(VelaCodedContext* c, F f) {
    if (c->abiVersion != VELA_CODED_ABI) return 2;
    Foam::detail::context() = c;
    try {
        const T r = f(static_cast<Foam::scalar>(c->time));
        if constexpr (std::is_same_v<T, Foam::scalar>) {
            c->value[0] = r;
        } else {
            c->value[0] = r.x();
            c->value[1] = r.y();
            c->value[2] = r.z();
        }
        Foam::Info.flush();
        Foam::Pout.flush();
    } catch (const std::exception& e) {
        std::snprintf(c->error, static_cast<std::size_t>(c->errorSize), "%s", e.what());
        Foam::detail::context() = nullptr;
        return 1;
    }
    Foam::detail::context() = nullptr;
    return 0;
}

// Runs the generated code with error capture; used by the generated source.
// Body is the generated class: updateCoeffs() for conditions, addSup(),
// setValue() and correct() for sources.
template <class Body, class T>
int velaCodedRun(VelaCodedContext* c) {
    if (c->abiVersion != VELA_CODED_ABI) return 2;
    Foam::detail::context() = c;
    try {
        if constexpr (std::is_base_of_v<Foam::codedFunctionObjectBase, Body>) {
            if (c->kind == VELA_CODED_FO_READ) {
                auto b = std::make_unique<Body>(*c);
                const Foam::dictionary dict(*c);
                b->read(dict);
                *c->instance = b.release();
            } else if (c->kind == VELA_CODED_FO_DESTROY) {
                delete static_cast<Body*>(*c->instance);
                *c->instance = nullptr;
            } else {
                Body* b = static_cast<Body*>(*c->instance);
                if (!b) throw std::runtime_error("function object not constructed");
                b->refresh(*c);
                if (c->kind == VELA_CODED_FO_EXECUTE) {
                    b->writeStored();
                    b->execute();
                    b->syncStored();
                } else if (c->kind == VELA_CODED_FO_WRITE)
                    b->write();
                else
                    b->end();
            }
        } else if constexpr (std::is_base_of_v<Foam::codedSourceBase<T>, Body>) {
            Body b(*c);
            if (c->kind == VELA_CODED_CORRECT) {
                Foam::volField<T> f(Foam::detail::readField<T>(c->psi, c->nCells), c->fieldName);
                b.correct(f);
                Foam::checkSizes(static_cast<const Foam::Field<T>&>(f), Foam::detail::readField<T>(c->psi, c->nCells),
                                 "correct");
                Foam::detail::writeField(c->psi, static_cast<const Foam::Field<T>&>(f));
            } else {
                Foam::fvMatrix<T> eqn(*c);
                if (c->kind == VELA_CODED_ADD_SUP)
                    b.addSup(eqn, c->fieldIndex);
                else
                    b.setValue(eqn, c->fieldIndex);
                eqn.store(*c);
            }
        } else if constexpr (std::is_base_of_v<Foam::codedFieldFunctionBase<T>, Body>) {
            Body b(*c);
            b.evaluate();
            Foam::detail::writeField(c->value, static_cast<const Foam::Field<T>&>(b.field));
        } else if constexpr (std::is_base_of_v<Foam::codedMotionSolverBase, Body>) {
            const Body b(*c);
            const Foam::tmp<Foam::Field<Foam::vector>> p = b.curPoints();
            b.storePoints(p());
        } else if constexpr (std::is_base_of_v<Foam::codedPatchFunction1Base<T>, Body>) {
            const Body b(*c);
            const Foam::tmp<Foam::Field<T>> v = b.value(static_cast<Foam::scalar>(c->x));
            Foam::checkSizes(v(), Foam::Field<T>(static_cast<Foam::label>(c->nFaces)), "value");
            Foam::detail::writeField(c->value, v());
        } else if constexpr (std::is_base_of_v<Foam::codedFunction1Base<T>, Body>) {
            const Body b(*c);
            const T v = b.value(static_cast<Foam::scalar>(c->x));
            Foam::detail::write<T>(c->value, 0, v);
        } else {
            Body b(*c);
            b.updateCoeffs();
            b.store();
        }
        Foam::Info.flush();
        Foam::Pout.flush();
    } catch (const std::exception& e) {
        std::snprintf(c->error, static_cast<std::size_t>(c->errorSize), "%s", e.what());
        Foam::detail::context() = nullptr;
        return 1;
    }
    Foam::detail::context() = nullptr;
    return 0;
}
