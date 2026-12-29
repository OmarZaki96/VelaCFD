// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Dense linear algebra for the DMD function object, with the arithmetic of
// OpenFOAM v2412's own matrix library, so that its results are reproduced
// to the last bit:
// - complex numbers with OpenFOAM's operators (not std::complex's: its
//   division scales, OpenFOAM's divides by |c|^2);
// - row-major matrices with the loop orders of OpenFOAM's operator* (ikj),
//   operator& (A^H B, kij) and operator^ (A B^H, ijk);
// - Householder QR (economy or full, with or without column pivoting) and
//   the QR-based pseudo-inverse (MatrixTools::pinv);
// - the eigendecomposition of a real square matrix: Householder
//   tridiagonalisation + implicit QL when symmetric, Hessenberg reduction +
//   real Schur (Francis double shift) otherwise, as in EISPACK/JAMA.
// Always double precision, as OpenFOAM's scalar.
#pragma once

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <numeric>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace vela::functionObjects::dmd {

constexpr double kSmall = 1e-15;    // OpenFOAM SMALL (double)
constexpr double kVSmall = 1e-300;  // OpenFOAM VSMALL (double)
constexpr double kGreat = 1e15;     // OpenFOAM GREAT (double)

struct Cplx {
    double re = 0, im = 0;
    Cplx() = default;
    constexpr Cplx(double r, double i = 0) : re(r), im(i) {}
    double real() const { return re; }
    double imag() const { return im; }
    double magSqr() const { return re * re + im * im; }
    Cplx conjugate() const { return {re, -im}; }
    Cplx& operator+=(const Cplx& c) {
        re += c.re;
        im += c.im;
        return *this;
    }
    Cplx& operator-=(const Cplx& c) {
        re -= c.re;
        im -= c.im;
        return *this;
    }
    Cplx& operator/=(const Cplx& c);
    Cplx& operator*=(const Cplx& c);
    operator std::complex<double>() const { return {re, im}; }
};

inline Cplx operator+(const Cplx& a, const Cplx& b) { return {a.re + b.re, a.im + b.im}; }
inline Cplx operator-(const Cplx& a, const Cplx& b) { return {a.re - b.re, a.im - b.im}; }
inline Cplx operator-(const Cplx& a) { return {-a.re, -a.im}; }
inline Cplx operator*(const Cplx& a, const Cplx& b) { return {a.re * b.re - a.im * b.im, a.im * b.re + a.re * b.im}; }
inline Cplx operator*(const Cplx& c, double s) { return {s * c.re, s * c.im}; }
inline Cplx operator*(double s, const Cplx& c) { return {s * c.re, s * c.im}; }
inline Cplx operator/(const Cplx& a, const Cplx& b) {
    const double d = b.magSqr();
    return {(a.re * b.re + a.im * b.im) / d, (a.im * b.re - a.re * b.im) / d};
}
inline Cplx operator/(const Cplx& c, double s) { return {c.re / s, c.im / s}; }
inline Cplx& Cplx::operator/=(const Cplx& c) { return *this = *this / c; }
inline Cplx& Cplx::operator*=(const Cplx& c) { return *this = *this * c; }
inline bool operator==(const Cplx& a, const Cplx& b) { return a.re == b.re && a.im == b.im; }
inline double mag(double x) { return std::abs(x); }
inline double mag(const Cplx& c) { return std::hypot(c.re, c.im); }
inline double magSqr(double x) { return x * x; }
inline double magSqr(const Cplx& c) { return c.magSqr(); }
inline double conj(double x) { return x; }
inline Cplx conj(const Cplx& c) { return c.conjugate(); }
// OpenFOAM max(complex, complex): the one of larger magnitude (the second
// on ties).
inline const Cplx& cmax(const Cplx& a, const Cplx& b) { return a.magSqr() < b.magSqr() ? b : a; }
inline Cplx clog(const Cplx& c) {
    const std::complex<double> r = std::log(static_cast<std::complex<double>>(c));
    return {r.real(), r.imag()};
}
// OpenFOAM pow(complex, label): std::pow(std::complex<double>, int).
inline Cplx cpow(const Cplx& c, int n) {
    const std::complex<double> r = std::pow(static_cast<std::complex<double>>(c), n);
    return {r.real(), r.imag()};
}

template <class T>
struct Mat {
    long m = 0, n = 0;
    std::vector<T> v;
    Mat() = default;
    Mat(long rows, long cols) : m(rows), n(cols), v(static_cast<std::size_t>(rows * cols), T(0)) {}
    T& operator()(long i, long j) { return v[static_cast<std::size_t>(i * n + j)]; }
    const T& operator()(long i, long j) const { return v[static_cast<std::size_t>(i * n + j)]; }
    long size() const { return m * n; }
    bool empty() const { return v.empty(); }
    void clear() {
        m = n = 0;
        v.clear();
    }
    // Keeps the overlap, zero elsewhere (Matrix::resize).
    void resize(long rows, long cols) {
        if (rows == m && cols == n) return;
        Mat r(rows, cols);
        for (long i = 0; i < std::min(rows, m); ++i)
            for (long j = 0; j < std::min(cols, n); ++j) r(i, j) = (*this)(i, j);
        *this = std::move(r);
    }
    Mat transpose() const {
        Mat r(n, m);
        for (long i = 0; i < m; ++i)
            for (long j = 0; j < n; ++j) r(j, i) = (*this)(i, j);
        return r;
    }
    // Conjugate transpose (Matrix::T).
    Mat T_() const {
        Mat r(n, m);
        for (long i = 0; i < m; ++i)
            for (long j = 0; j < n; ++j) r(j, i) = conj((*this)(i, j));
        return r;
    }
    // Rows [r0, r0+rows), columns [c0, c0+cols); -1: to the end.
    Mat sub(long r0, long c0, long rows = -1, long cols = -1) const {
        if (rows < 0) rows = m - r0;
        if (cols < 0) cols = n - c0;
        Mat r(rows, cols);
        for (long i = 0; i < rows; ++i)
            for (long j = 0; j < cols; ++j) r(i, j) = (*this)(r0 + i, c0 + j);
        return r;
    }
    std::vector<T> diag() const {
        std::vector<T> d(static_cast<std::size_t>(std::min(m, n)));
        for (long i = 0; i < static_cast<long>(d.size()); ++i) d[static_cast<std::size_t>(i)] = (*this)(i, i);
        return d;
    }
    // Elements of magnitude below tol set to zero (Matrix::round).
    void round(double tol = kSmall) {
        for (T& x : v)
            if (mag(x) < tol) x = T(0);
    }
};

using RMat = Mat<double>;
using CMat = Mat<Cplx>;

// A*B (ikj).
template <class T>
Mat<T> mul(const Mat<T>& A, const Mat<T>& B) {
    Mat<T> C(A.m, B.n);
    for (long i = 0; i < C.m; ++i)
        for (long k = 0; k < B.m; ++k) {
            const T a = A(i, k);
            for (long j = 0; j < C.n; ++j) C(i, j) += a * B(k, j);
        }
    return C;
}
// A^H*B (OpenFOAM operator&, kij).
template <class T>
Mat<T> tmul(const Mat<T>& AT, const Mat<T>& B) {
    Mat<T> C(AT.n, B.n);
    for (long k = 0; k < B.m; ++k)
        for (long i = 0; i < C.m; ++i) {
            const T a = conj(AT(k, i));
            for (long j = 0; j < C.n; ++j) C(i, j) += a * B(k, j);
        }
    return C;
}
// A*B^H (OpenFOAM operator^, ijk).
template <class T>
Mat<T> mult(const Mat<T>& A, const Mat<T>& BT) {
    Mat<T> C(A.m, BT.m);
    for (long i = 0; i < C.m; ++i)
        for (long j = 0; j < C.n; ++j)
            for (long k = 0; k < BT.n; ++k) C(i, j) += A(i, k) * conj(BT(j, k));
    return C;
}

// Householder QR of A (OpenFOAM v2412 QRMatrix). full: Q is m x m and R
// m x n; economy: Q m x min(m,n), R min(m,n) x n. pivoting: column pivots
// in p (A P = Q R).
template <class T>
class QR {
public:
    QR(const Mat<T>& A, bool full, bool wantQ, bool pivoting) : wantQ_(wantQ) {
        sz_ = full ? A.m : std::min(A.m, A.n);
        Mat<T> AT = A.transpose();
        if (pivoting)
            decomposePivot(AT);
        else
            decompose(AT);
    }
    const Mat<T>& Q() const { return Q_; }
    const Mat<T>& R() const { return R_; }
    const std::vector<long>& p() const { return p_; }
    Mat<T> P() const {
        Mat<T> P(static_cast<long>(p_.size()), static_cast<long>(p_.size()));
        for (std::size_t j = 0; j < p_.size(); ++j) P(p_[j], static_cast<long>(j)) = T(1);
        return P;
    }
    // Back substitution of R X = rhs (QRMatrix::solve(RMatrix)).
    Mat<T> solve(const Mat<T>& rhs) const {
        const long mr = R_.m, nc = R_.n, pc = rhs.n;
        Mat<T> b(nc, pc);
        for (long i = 0; i < pc; ++i)
            for (long j = mr - 1; j > -1; --j) {
                T alpha = rhs(j, i);
                for (long k = j + 1; k < mr; ++k) alpha -= b(k, i) * R_(j, k);
                b(j, i) = alpha / R_(j, j);
            }
        return b;
    }

private:
    // Householder step on column k of A (row k of AT).
    void householder(Mat<T>& AT, long k, long n, long m, std::vector<T>& Rdiag) {
        double nrm = 0;
        for (long i = k; i < m; ++i) nrm = std::hypot(nrm, mag(AT(k, i)));
        if (nrm != 0.0) {
            // (OpenFOAM tests mag(AT(k,k)) < 0, never true: no sign flip.)
            for (long i = k; i < m; ++i) AT(k, i) = AT(k, i) / nrm;
            AT(k, k) += T(1);
            for (long j = k + 1; j < n; ++j) {
                T s(0);
                for (long i = k; i < m; ++i) s += conj(AT(k, i)) * AT(j, i);
                if (mag(AT(k, k)) > kSmall) s = s / (-AT(k, k));
                for (long i = k; i < m; ++i) AT(j, i) += s * AT(k, i);
            }
        }
        Rdiag[static_cast<std::size_t>(k)] = T(-nrm);
    }
    void decompose(Mat<T>& AT) {
        const long n = AT.m, m = AT.n;
        std::vector<T> Rdiag(static_cast<std::size_t>(n), T(0));
        for (long k = 0; k < n; ++k) householder(AT, k, n, m, Rdiag);
        calcQ(AT);
        calcR(AT, Rdiag);
    }
    void decomposePivot(Mat<T>& AT) {
        const long n = AT.m, m = AT.n, sz = std::min(m, n);
        p_.resize(static_cast<std::size_t>(n));
        std::iota(p_.begin(), p_.end(), 0L);
        std::vector<double> norms(static_cast<std::size_t>(n), 0.0);
        for (long k = 0; k < n; ++k)
            for (long i = 0; i < m; ++i) norms[static_cast<std::size_t>(k)] += magSqr(AT(k, i));
        std::vector<T> Rdiag(static_cast<std::size_t>(n), T(0));
        for (long k = 0; k < sz; ++k) {
            const auto it = norms.begin() + k;
            const long maxNormi = static_cast<long>(std::distance(it, std::max_element(it, norms.end())));
            if (mag(AT(k + maxNormi, k)) > kSmall && maxNormi != 0) {
                for (long i = 0; i < m; ++i) std::swap(AT(k, i), AT(k + maxNormi, i));
                std::swap(p_[static_cast<std::size_t>(k)], p_[static_cast<std::size_t>(k + maxNormi)]);
                std::swap(norms[static_cast<std::size_t>(k)], norms[static_cast<std::size_t>(k + maxNormi)]);
            }
            householder(AT, k, n, m, Rdiag);
            if (k < sz - 1)
                for (long q = k + 1; q < n; ++q) norms[static_cast<std::size_t>(q)] -= magSqr(AT(q, k));
        }
        calcQ(AT);
        calcR(AT, Rdiag);
    }
    void calcQ(const Mat<T>& AT) {
        if (!wantQ_) return;
        const long n = AT.m, m = AT.n;
        Mat<T> QT(sz_, m);
        for (long k = sz_ - 1; k >= 0; --k) {
            for (long i = 0; i < m; ++i) QT(k, i) = T(0);
            QT(k, k) = T(1);
            for (long j = k; j < sz_; ++j) {
                if (n > k && mag(AT(k, k)) > kSmall) {
                    T s(0);
                    for (long i = k; i < m; ++i) s += AT(k, i) * QT(j, i);
                    s = s / (-AT(k, k));
                    for (long i = k; i < m; ++i) QT(j, i) += s * conj(AT(k, i));
                }
            }
        }
        Q_ = QT.T_();
    }
    void calcR(const Mat<T>& AT, const std::vector<T>& d) {
        const long n = AT.m;
        R_ = Mat<T>(sz_, n);
        for (long i = 0; i < sz_; ++i)
            for (long j = 0; j < n; ++j) {
                if (i < j)
                    R_(i, j) = AT(j, i);
                else if (i == j)
                    R_(i, j) = d[static_cast<std::size_t>(i)];
            }
    }
    bool wantQ_;
    long sz_ = 0;
    Mat<T> Q_, R_;
    std::vector<long> p_;
};

// Moore-Penrose pseudo-inverse by QR with column pivoting (OpenFOAM v2412
// MatrixTools::pinv). warn: called with the warning text OpenFOAM prints.
template <class T, class Warn>
Mat<T> pinv(const Mat<T>& A, Warn warn, double tol = 1e-5) {
    if (A.empty()) throw std::runtime_error("pinv: empty matrix");
    if (A.size() == 1) {
        Mat<T> r(1, 1);
        if (!(A(0, 0) == T(0))) r(0, 0) = T(1) / (A(0, 0) + T(kVSmall));
        return r;
    }
    const QR<T> qr(A, true, true, true);
    const Mat<T>& R = qr.R();
    const Mat<T>& Q = qr.Q();
    long elemi = 0;
    for (int pass = 0; pass < 2;) {
        const std::vector<T> d = R.diag();
        elemi = static_cast<long>(
            std::distance(d.begin(), std::find_if(d.begin(), d.end(), [&](const T& x) { return tol > mag(x); })));
        if (elemi == 0) {
            if (pass == 0) {
                warn("The largest diagonal element magnitude is nearly zero. Tightening the tolerance.");
                tol = 1e-13;
                ++pass;
            } else {
                warn("The largest diagonal element magnitude is nearly zero. Returning a zero matrix.");
                return Mat<T>(A.n, A.m);
            }
        } else {
            pass += 2;
        }
    }
    const Mat<T> R1 = R.sub(0, 0, elemi);
    Mat<T> R2;
    if (R1.n < R1.m) {
        const Mat<T> C = tmul(R1, R1);
        const QR<T> s(C, true, true, false);
        R2 = s.solve(tmul(s.Q(), R1.T_()));
    } else {
        const Mat<T> C = mult(R1, R1);
        const QR<T> s(C, true, true, false);
        R2 = s.solve(tmul(s.Q(), R1));
    }
    R2.resize(R.m, R.n);
    return mult(mult(qr.P(), R2), Q);
}

// Eigendecomposition of a real square matrix (OpenFOAM v2412 EigenMatrix).
class Eigen {
public:
    // symmetric: tridiagonalisation + QL (eigenvalues ascending, orthonormal
    // vectors); otherwise Hessenberg + real Schur.
    Eigen(const RMat& A, bool symmetric);
    // OpenFOAM's EigenMatrix(A): symmetric when no pair differs by more
    // than SMALL.
    static bool isSymmetric(const RMat& A);
    const std::vector<double>& re() const { return d_; }
    const std::vector<double>& im() const { return e_; }
    const RMat& vectors() const { return V_; }
    CMat complexVectors() const;

private:
    void tred2();
    void tql2();
    void orthes();
    void hqr2();
    long n_;
    std::vector<double> d_, e_;
    RMat V_, H_;
};

}  // namespace vela::functionObjects::dmd
