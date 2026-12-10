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

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "vela_coded_abi.h"

namespace Foam {

using scalar = double;
using label = int;
using direction = unsigned char;
using word = std::string;
using fileName = std::string;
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

// ------------------------------------------------------------- output
namespace detail {
inline VelaCodedContext*& context() {
    static thread_local VelaCodedContext* c = nullptr;
    return c;
}
}  // namespace detail

class Ostream {
public:
    explicit Ostream(bool masterOnly) : masterOnly_(masterOnly) {}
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
        if (VelaCodedContext* c = detail::context(); c && c->log) c->log(s.c_str());
    }

private:
    void put(const vector& v) { buf_ << '(' << fmt(v.x()) << ' ' << fmt(v.y()) << ' ' << fmt(v.z()) << ')'; }
    void put(scalar s) { buf_ << fmt(s); }
    void put(float s) { buf_ << fmt(s); }
    template <class T>
    void put(const T& x) {
        buf_ << x;
    }
    static std::string fmt(scalar s) {
        char b[32];
        std::snprintf(b, sizeof b, "%.6g", s);
        return b;
    }
    bool masterOnly_;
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
inline Ostream Info(true);
inline Ostream Pout(false);
inline Ostream Warning(true);
inline constexpr char nl = '\n';
inline constexpr char tab = '\t';

// ------------------------------------------------------------------ Field
template <class T>
class Field;
using scalarField = Field<scalar>;
using vectorField = Field<vector>;
using labelList = std::vector<label>;

template <class T>
class Field {
public:
    using value_type = T;

    Field() = default;
    explicit Field(label n) : v_(static_cast<std::size_t>(n), T{}) {}
    Field(label n, const T& v) : v_(static_cast<std::size_t>(n), v) {}
    Field(std::initializer_list<T> l) : v_(l) {}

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

    Field& operator=(const T& v) {
        std::fill(v_.begin(), v_.end(), v);
        return *this;
    }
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
    std::vector<T> v_;
};

// Field size check (OpenFOAM stops on mismatched sizes too).
template <class A, class B>
void checkSizes(const Field<A>& a, const Field<B>& b, const char* op) {
    if (a.size() != b.size())
        throw std::runtime_error(std::string("Field sizes differ in operator ") + op + ": " + std::to_string(a.size()) +
                                 " and " + std::to_string(b.size()));
}

#define VELA_CODED_BINARY(OP)                                                             \
    template <class A, class B>                                                           \
    auto operator OP(const Field<A>& a, const Field<B>& b) {                              \
        checkSizes(a, b, #OP);                                                            \
        Field<decltype(a[0] OP b[0])> r(a.size());                                        \
        for (label i = 0; i < a.size(); ++i) r[i] = a[i] OP b[i];                         \
        return r;                                                                         \
    }                                                                                     \
    template <class A, class B, class = decltype(std::declval<A>() OP std::declval<B>())> \
    auto operator OP(const Field<A>& a, const B& b) {                                     \
        Field<decltype(a[0] OP b)> r(a.size());                                           \
        for (label i = 0; i < a.size(); ++i) r[i] = a[i] OP b;                            \
        return r;                                                                         \
    }                                                                                     \
    template <class A, class B, class = decltype(std::declval<A>() OP std::declval<B>())> \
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
    const T& operator()() const { return v_; }
    T& ref() { return v_; }
    const T& cref() const { return v_; }
    operator const T&() const { return v_; }
    const T* operator->() const { return &v_; }
    T* operator->() { return &v_; }

private:
    T v_;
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
    // Function objects: the time step of the next step (OpenFOAM's
    // Time::setDeltaT, adjusted to the write times with
    // adjustableRunTime). Code calls it through const_cast<Time&>.
    void setDeltaT(scalar dt, bool = true) {
        if (!c_->setDeltaT) throw std::runtime_error("setDeltaT: only function objects can change the time step");
        c_->setDeltaT(c_->host, dt);
        dt_ = dt;
    }

private:
    const VelaCodedContext* c_;
    scalar dt_;
};

class objectRegistry {
public:
    explicit objectRegistry(const VelaCodedContext& c) : time_(c) {}
    const Time& time() const { return time_; }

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
    if constexpr (std::is_same_v<T, scalar>)
        return p[i];
    else
        return vector(p[3 * i], p[3 * i + 1], p[3 * i + 2]);
}
template <class T>
void write(double* p, label i, const T& v) {
    if constexpr (std::is_same_v<T, scalar>) {
        p[i] = v;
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
    template <class... Rest>
    explicit IOobject(word name, const Rest&...) : name_(std::move(name)) {}
    const word& name() const { return name_; }

private:
    word name_;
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
using fvPatchScalarField = Field<scalar>;
using fvPatchVectorField = Field<vector>;

// A volume field: the cell values (OpenFOAM's GeometricField; a Field of
// its cell values) and, in function objects, its boundary values.
template <class T>
class volField : public Field<T> {
public:
    using Boundary = GeometricBoundaryField<T>;
    volField(Field<T> v, word name) : Field<T>(std::move(v)), name_(std::move(name)) {}
    volField(Field<T> v, word name, Boundary b, const dimensionSet& d)
        : Field<T>(std::move(v)), name_(std::move(name)), boundary_(std::move(b)), dims_(d) {}
    // A copy under another name.
    volField(const IOobject& io, const volField& f)
        : Field<T>(f), name_(io.name()), boundary_(f.boundary_), dims_(f.dims_) {}
    // A uniform field on the mesh (defined after fvMesh).
    volField(const IOobject& io, const fvMesh& mesh, const dimensioned<T>& v);

    const word& name() const { return name_; }
    const dimensionSet& dimensions() const { return dims_; }
    Field<T>& primitiveFieldRef() { return *this; }
    const Field<T>& primitiveField() const { return *this; }
    Field<T>& ref() { return *this; }
    const Field<T>& internalField() const { return *this; }
    const Boundary& boundaryField() const { return boundary_; }
    Boundary& boundaryFieldRef() { return boundary_; }
    volField& operator=(const Field<T>& v) {
        Field<T>::operator=(v);
        return *this;
    }
    volField& operator=(const T& v) {
        Field<T>::operator=(v);
        return *this;
    }
    // gSum(w*field)/gSum(w) over the cells (OpenFOAM's
    // DimensionedField::weightedAverage).
    dimensioned<T> weightedAverage(const Field<scalar>& w) const {
        return dimensioned<T>("weightedAverage(" + name_ + ")", dims_, gSum(w * static_cast<const Field<T>&>(*this)) / gSum(w));
    }
    // Writes the field to the current time directory (calculated patches).
    bool write() const;

private:
    word name_;
    Boundary boundary_;
    dimensionSet dims_;
};
using volScalarField = volField<scalar>;
using volVectorField = volField<vector>;

namespace detail {
template <class T>
constexpr int nComponents() {
    return std::is_same_v<T, scalar> ? 1 : 3;
}
}  // namespace detail

class polyPatch {
public:
    polyPatch(word name, word type, label size) : name_(std::move(name)), type_(std::move(type)), size_(size) {}
    const word& name() const { return name_; }
    const word& type() const { return type_; }
    label size() const { return size_; }

private:
    word name_, type_;
    label size_;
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

private:
    std::vector<polyPatch> p_;
};

// The mesh: cell centres and volumes, and for function objects the
// boundary and the fields of the run.
class fvMesh {
public:
    explicit fvMesh(const VelaCodedContext& c)
        : c_(&c),
          C_(detail::readField<vector>(c.C, c.nCells), "C"),
          V_(detail::readField<scalar>(c.V, c.nCells)),
          time_(c),
          boundaryMesh_(c) {
        std::vector<Field<vector>> Cb;
        for (int i = 0; i < c.nPatches; ++i) {
            const long n = c.patchSize[i], o = c.patchStart[i];
            vectorField Cf = detail::readField<vector>(c.boundaryCf ? c.boundaryCf + 3 * o : nullptr, n);
            vectorField Sf = detail::readField<vector>(c.boundarySf ? c.boundarySf + 3 * o : nullptr, n);
            Cb.push_back(Cf);
            boundary_.emplace_back(c.patchNames[i], c.patchTypes[i], std::move(Cf), std::move(Sf));
        }
        C_ = volVectorField(Field<vector>(C_), "C", GeometricBoundaryField<vector>(std::move(Cb)), dimLength);
    }
    const volVectorField& C() const { return C_; }
    const scalarField& V() const { return V_; }
    const scalarField& Vsc() const { return V_; }
    label nCells() const { return C_.size(); }
    const Time& time() const { return time_; }
    const polyBoundaryMesh& boundaryMesh() const { return boundaryMesh_; }
    const std::vector<fvPatch>& boundary() const { return boundary_; }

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
        return std::is_same_v<F, volScalarField> ? "volScalarField" : "volVectorField";
    }
    template <class F>
    F* find(const word& name) const {
        static_assert(std::is_same_v<F, volScalarField> || std::is_same_v<F, volVectorField>,
                      "VelaCFD coded function objects look up volScalarField and volVectorField only");
        using T = std::conditional_t<std::is_same_v<F, volScalarField>, scalar, vector>;
        const word key = typeName<F>() + ":" + name;
        for (auto& e : cache_)
            if (e.first == key) return static_cast<F*>(e.second.get());
        if (!c_->lookupField) return nullptr;
        int nc = 0;
        const double *cells = nullptr, *bnd = nullptr, *dims = nullptr;
        if (!c_->lookupField(c_->host, name.c_str(), &nc, &cells, &bnd, &dims)) return nullptr;
        if (nc != detail::nComponents<T>()) return nullptr;
        std::vector<Field<T>> b;
        for (int i = 0; i < c_->nPatches; ++i)
            b.push_back(detail::readField<T>(bnd ? bnd + nc * c_->patchStart[i] : nullptr, c_->patchSize[i]));
        auto* f = new F(detail::readField<T>(cells, c_->nCells), name, GeometricBoundaryField<T>(std::move(b)),
                        dimensionSet(dims));
        cache_.emplace_back(key, std::shared_ptr<void>(f, [](void* p) { delete static_cast<F*>(p); }));
        return f;
    }

    const VelaCodedContext* c_;
    volVectorField C_;
    scalarField V_;
    Time time_;
    polyBoundaryMesh boundaryMesh_;
    std::vector<fvPatch> boundary_;
    mutable std::vector<std::pair<word, std::shared_ptr<void>>> cache_;
};

template <class T>
volField<T>::volField(const IOobject& io, const fvMesh& mesh, const dimensioned<T>& v)
    : Field<T>(mesh.nCells(), v.value()), name_(io.name()), dims_(v.dimensions()) {
    std::vector<Field<T>> b;
    for (label i = 0; i < mesh.boundaryMesh().size(); ++i) b.emplace_back(mesh.boundaryMesh()[i].size(), v.value());
    boundary_ = Boundary(std::move(b));
}

template <class T>
bool volField<T>::write() const {
    VelaCodedContext* c = detail::context();
    if (!c || !c->writeField) throw std::runtime_error("write(): only function objects can write fields");
    if (this->size() != c->nCells) throw std::runtime_error("write(): field " + name_ + " is not a cell field");
    constexpr int nc = detail::nComponents<T>();
    std::vector<double> cells(static_cast<std::size_t>(nc * c->nCells)), bnd(static_cast<std::size_t>(nc * c->nBoundaryFaces), 0.0);
    detail::writeField(cells.data(), static_cast<const Field<T>&>(*this));
    for (int i = 0; i < c->nPatches && i < boundary_.size(); ++i) {
        if (boundary_[i].size() != c->patchSize[i])
            throw std::runtime_error("write(): patch " + word(c->patchNames[i]) + " of " + name_ + " has " +
                                     std::to_string(boundary_[i].size()) + " values for " +
                                     std::to_string(c->patchSize[i]) + " faces");
        detail::writeField(bnd.data() + nc * c->patchStart[i], boundary_[i]);
    }
    return c->writeField(c->host, name_.c_str(), nc, cells.data(), bnd.data(), dims_.e) != 0;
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
class dictionary {
public:
    explicit dictionary(const VelaCodedContext& c) : c_(&c) {}
    bool found(const word& key) const { return text(key) != nullptr; }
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
    const char* text(const word& key) const { return c_->dictEntry ? c_->dictEntry(c_->host, key.c_str()) : nullptr; }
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
        } else if constexpr (std::is_arithmetic_v<T>) {
            return static_cast<T>(number(t));
        } else {
            std::string w = t;
            if (w.size() >= 2 && w.front() == '"' && w.back() == '"') w = w.substr(1, w.size() - 2);
            return T(w);
        }
    }
    const VelaCodedContext* c_;
};

// Base of a coded function object: mesh(), time_ and name() as in
// OpenFOAM's generated class; the generated code adds read(), execute(),
// write() and end(), and the codeData members.
class codedFunctionObjectBase {
public:
    explicit codedFunctionObjectBase(VelaCodedContext& c) : mesh_(std::make_unique<fvMesh>(c)), time_(c), c_(&c) {}
    virtual ~codedFunctionObjectBase() = default;
    const fvMesh& mesh() const { return *mesh_; }
    word name() const { return c_->patchName ? c_->patchName : ""; }
    // New mesh, fields and time for each call.
    void refresh(VelaCodedContext& c) {
        c_ = &c;
        mesh_ = std::make_unique<fvMesh>(c);
        time_ = Time(c);
    }

private:
    std::unique_ptr<fvMesh> mesh_;

protected:
    Time time_;
    VelaCodedContext* c_;
};

}  // namespace Foam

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
                if (c->kind == VELA_CODED_FO_EXECUTE)
                    b->execute();
                else if (c->kind == VELA_CODED_FO_WRITE)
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
