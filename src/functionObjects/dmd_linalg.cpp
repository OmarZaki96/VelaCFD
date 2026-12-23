// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Eigendecomposition of a real square matrix with OpenFOAM v2412
// EigenMatrix's arithmetic (the EISPACK tred2/tql2 and orthes/hqr2
// algorithms in their JAMA form). Expressions keep OpenFOAM's operation
// order, so results agree to the bit.
#include "dmd_linalg.hpp"

namespace vela::functionObjects::dmd {

namespace {
const double eps = std::pow(2.0, -52.0);
}

Eigen::Eigen(const RMat& A, bool symmetric)
    : n_(A.n), d_(static_cast<std::size_t>(A.n), 0.0), e_(static_cast<std::size_t>(A.n), 0.0), V_(A.n, A.n) {
    if (n_ <= 0) throw std::runtime_error("EigenMatrix: input matrix has zero size");
    if (symmetric) {
        V_ = A;
        tred2();
        tql2();
    } else {
        H_ = A;
        orthes();
        hqr2();
    }
}

bool Eigen::isSymmetric(const RMat& A) {
    for (long n = 0; n < A.n - 1; ++n)
        for (long m = A.m - 1; n < m; --m)
            if (kSmall < std::abs(A(n, m) - A(m, n))) return false;
    return true;
}

CMat Eigen::complexVectors() const {
    CMat E(V_.n, V_.n);
    for (std::size_t k = 0; k < V_.v.size(); ++k) E.v[k] = Cplx(V_.v[k]);
    for (long i = 0; i < static_cast<long>(e_.size()); ++i) {
        if (std::abs(e_[static_cast<std::size_t>(i)]) > kVSmall) {
            for (long j = 0; j < E.m; ++j) {
                E(j, i) = Cplx(V_(j, i), V_(j, i + 1));
                E(j, i + 1) = E(j, i).conjugate();
            }
            ++i;
        }
    }
    return E;
}

// Householder reduction of a symmetric matrix to tridiagonal form: d the
// diagonal, e the subdiagonal (in e[1..n-1]), V the accumulated transform.
void Eigen::tred2() {
    const long n = n_;
    std::vector<double>& d = d_;
    std::vector<double>& e = e_;
    RMat& V = V_;
    auto D = [&](long i) -> double& { return d[static_cast<std::size_t>(i)]; };
    auto E = [&](long i) -> double& { return e[static_cast<std::size_t>(i)]; };
    for (long j = 0; j < n; ++j) D(j) = V(n - 1, j);
    for (long i = n - 1; i > 0; --i) {
        double scale = 0, h = 0;
        for (long k = 0; k < i; ++k) scale = scale + std::abs(D(k));
        if (scale == 0.0) {
            E(i) = D(i - 1);
            for (long j = 0; j < i; ++j) {
                D(j) = V(i - 1, j);
                V(i, j) = 0;
                V(j, i) = 0;
            }
        } else {
            for (long k = 0; k < i; ++k) {
                D(k) /= scale;
                h += D(k) * D(k);
            }
            double f = D(i - 1);
            double g = std::sqrt(h);
            if (f > 0) g = -g;
            E(i) = scale * g;
            h -= f * g;
            D(i - 1) = f - g;
            for (long j = 0; j < i; ++j) E(j) = 0;
            for (long j = 0; j < i; ++j) {
                f = D(j);
                V(j, i) = f;
                g = E(j) + V(j, j) * f;
                for (long k = j + 1; k <= i - 1; ++k) {
                    g += V(k, j) * D(k);
                    E(k) += V(k, j) * f;
                }
                E(j) = g;
            }
            f = 0;
            for (long j = 0; j < i; ++j) {
                E(j) /= h;
                f += E(j) * D(j);
            }
            const double hh = f / (2.0 * h);
            for (long j = 0; j < i; ++j) E(j) -= hh * D(j);
            for (long j = 0; j < i; ++j) {
                f = D(j);
                g = E(j);
                for (long k = j; k <= i - 1; ++k) V(k, j) -= (f * E(k) + g * D(k));
                D(j) = V(i - 1, j);
                V(i, j) = 0;
            }
        }
        D(i) = h;
    }
    for (long i = 0; i < n - 1; ++i) {
        V(n - 1, i) = V(i, i);
        V(i, i) = 1;
        const double h = D(i + 1);
        if (h != 0.0) {
            for (long k = 0; k <= i; ++k) D(k) = V(k, i + 1) / h;
            for (long j = 0; j <= i; ++j) {
                double g = 0;
                for (long k = 0; k <= i; ++k) g += V(k, i + 1) * V(k, j);
                for (long k = 0; k <= i; ++k) V(k, j) -= g * D(k);
            }
        }
        for (long k = 0; k <= i; ++k) V(k, i + 1) = 0;
    }
    for (long j = 0; j < n; ++j) {
        D(j) = V(n - 1, j);
        V(n - 1, j) = 0;
    }
    V(n - 1, n - 1) = 1;
    E(0) = 0;
}

// Implicit QL iterations on the tridiagonal form; eigenvalues sorted
// ascending with their vectors.
void Eigen::tql2() {
    const long n = n_;
    RMat& V = V_;
    auto D = [&](long i) -> double& { return d_[static_cast<std::size_t>(i)]; };
    auto E = [&](long i) -> double& { return e_[static_cast<std::size_t>(i)]; };
    for (long i = 1; i < n; ++i) E(i - 1) = E(i);
    E(n - 1) = 0;
    double f = 0, tst1 = 0;
    for (long l = 0; l < n; l++) {
        tst1 = std::max(tst1, std::abs(D(l)) + std::abs(E(l)));
        long m = l;
        while (m < n) {
            if (std::abs(E(m)) <= eps * tst1) break;
            ++m;
        }
        if (m > l) {
            do {
                double g = D(l);
                double p = (D(l + 1) - g) / (2.0 * E(l));
                double r = std::hypot(p, 1.0);
                if (p < 0) r = -r;
                D(l) = E(l) / (p + r);
                D(l + 1) = E(l) * (p + r);
                const double dl1 = D(l + 1);
                double h = g - D(l);
                for (long i = l + 2; i < n; ++i) D(i) -= h;
                f += h;
                p = D(m);
                double c = 1, c2 = c, c3 = c;
                const double el1 = E(l + 1);
                double s = 0, s2 = 0;
                for (long i = m - 1; i >= l; --i) {
                    c3 = c2;
                    c2 = c;
                    s2 = s;
                    g = c * E(i);
                    h = c * p;
                    r = std::hypot(p, E(i));
                    E(i + 1) = s * r;
                    s = E(i) / r;
                    c = p / r;
                    p = c * D(i) - s * g;
                    D(i + 1) = h + s * (c * g + s * D(i));
                    for (long k = 0; k < n; ++k) {
                        h = V(k, i + 1);
                        V(k, i + 1) = s * V(k, i) + c * h;
                        V(k, i) = c * V(k, i) - s * h;
                    }
                }
                p = -s * s2 * c3 * el1 * E(l) / dl1;
                E(l) = s * p;
                D(l) = c * p;
            } while (std::abs(E(l)) > eps * tst1);
        }
        D(l) = D(l) + f;
        E(l) = 0;
    }
    for (long i = 0; i < n - 1; ++i) {
        long k = i;
        double p = D(i);
        for (long j = i + 1; j < n; ++j)
            if (D(j) < p) {
                k = j;
                p = D(j);
            }
        if (k != i) {
            D(k) = D(i);
            D(i) = p;
            for (long j = 0; j < n; ++j) {
                p = V(j, i);
                V(j, i) = V(j, k);
                V(j, k) = p;
            }
        }
    }
}

// Householder reduction to upper Hessenberg form, with the transform in V.
void Eigen::orthes() {
    const long n = n_, low = 0, high = n - 1;
    RMat& H = H_;
    RMat& V = V_;
    std::vector<double> ort(static_cast<std::size_t>(n), 0.0);
    auto O = [&](long i) -> double& { return ort[static_cast<std::size_t>(i)]; };
    for (long m = low + 1; m <= high - 1; ++m) {
        double scale = 0;
        for (long i = m; i <= high; ++i) scale = scale + std::abs(H(i, m - 1));
        if (scale != 0.0) {
            double h = 0;
            for (long i = high; i >= m; --i) {
                O(i) = H(i, m - 1) / scale;
                h += O(i) * O(i);
            }
            double g = std::sqrt(h);
            if (O(m) > 0) g = -g;
            h -= O(m) * g;
            O(m) -= g;
            for (long j = m; j < n; ++j) {
                double f = 0;
                for (long i = high; i >= m; --i) f += O(i) * H(i, j);
                f /= h;
                for (long i = m; i <= high; ++i) H(i, j) -= f * O(i);
            }
            for (long i = 0; i <= high; ++i) {
                double f = 0;
                for (long j = high; j >= m; --j) f += O(j) * H(i, j);
                f /= h;
                for (long j = m; j <= high; ++j) H(i, j) -= f * O(j);
            }
            O(m) = scale * O(m);
            H(m, m - 1) = scale * g;
        }
    }
    for (long i = 0; i < n; ++i)
        for (long j = 0; j < n; ++j) V(i, j) = (i == j ? 1.0 : 0.0);
    for (long m = high - 1; m >= low + 1; --m) {
        if (H(m, m - 1) != 0.0) {
            for (long i = m + 1; i <= high; ++i) O(i) = H(i, m - 1);
            for (long j = m; j <= high; ++j) {
                double g = 0;
                for (long i = m; i <= high; ++i) g += O(i) * V(i, j);
                g = (g / O(m)) / H(m, m - 1);
                for (long i = m; i <= high; ++i) V(i, j) += g * O(i);
            }
        }
    }
}

// Real Schur form of the Hessenberg matrix by Francis double-shift QR,
// then back substitution for the eigenvectors (real and complex pairs).
void Eigen::hqr2() {
    const long nn = n_, low = 0, high = nn - 1;
    long n = nn - 1;
    RMat& H = H_;
    RMat& V = V_;
    auto D = [&](long i) -> double& { return d_[static_cast<std::size_t>(i)]; };
    auto E = [&](long i) -> double& { return e_[static_cast<std::size_t>(i)]; };
    double exshift = 0;
    double p = 0, q = 0, r = 0, s = 0, z = 0, t = 0, w = 0, x = 0, y = 0;
    double norm = 0;
    for (long i = 0; i < nn; ++i) {
        if ((i < low) || (i > high)) {
            D(i) = H(i, i);
            E(i) = 0;
        }
        for (long j = std::max(i - 1, 0L); j < nn; ++j) norm += std::abs(H(i, j));
    }
    long iter = 0;
    while (n >= low) {
        long l = n;
        while (l > low) {
            s = std::abs(H(l - 1, l - 1)) + std::abs(H(l, l));
            if (s == 0.0) s = norm;
            if (std::abs(H(l, l - 1)) < eps * s) break;
            l--;
        }
        if (l == n) {
            H(n, n) = H(n, n) + exshift;
            D(n) = H(n, n);
            E(n) = 0;
            --n;
            iter = 0;
        } else if (l == n - 1) {
            w = H(n, n - 1) * H(n - 1, n);
            p = (H(n - 1, n - 1) - H(n, n)) / 2.0;
            q = p * p + w;
            z = std::sqrt(std::abs(q));
            H(n, n) += exshift;
            H(n - 1, n - 1) += exshift;
            x = H(n, n);
            if (q >= 0) {
                if (p >= 0)
                    z = p + z;
                else
                    z = p - z;
                D(n - 1) = x + z;
                D(n) = D(n - 1);
                if (z != 0.0) D(n) = x - w / z;
                E(n - 1) = 0;
                E(n) = 0;
                x = H(n, n - 1);
                s = std::abs(x) + std::abs(z);
                p = x / s;
                q = z / s;
                r = std::sqrt(p * p + q * q);
                p /= r;
                q /= r;
                for (long j = n - 1; j < nn; ++j) {
                    z = H(n - 1, j);
                    H(n - 1, j) = q * z + p * H(n, j);
                    H(n, j) = q * H(n, j) - p * z;
                }
                for (long i = 0; i <= n; ++i) {
                    z = H(i, n - 1);
                    H(i, n - 1) = q * z + p * H(i, n);
                    H(i, n) = q * H(i, n) - p * z;
                }
                for (long i = low; i <= high; ++i) {
                    z = V(i, n - 1);
                    V(i, n - 1) = q * z + p * V(i, n);
                    V(i, n) = q * V(i, n) - p * z;
                }
            } else {
                D(n - 1) = x + p;
                D(n) = x + p;
                E(n - 1) = z;
                E(n) = -z;
            }
            n -= 2;
            iter = 0;
        } else {
            x = H(n, n);
            y = 0;
            w = 0;
            if (l < n) {
                y = H(n - 1, n - 1);
                w = H(n, n - 1) * H(n - 1, n);
            }
            if (iter == 10) {
                exshift += x;
                for (long i = low; i <= n; ++i) H(i, i) -= x;
                s = std::abs(H(n, n - 1)) + std::abs(H(n - 1, n - 2));
                x = 0.75 * s;
                y = 0.75 * s;
                w = -0.4375 * s * s;
            }
            if (iter == 30) {
                s = (y - x) / 2.0;
                s = s * s + w;
                if (s > 0) {
                    s = std::sqrt(s);
                    if (y < x) s = -s;
                    s = x - w / ((y - x) / 2.0 + s);
                    for (long i = low; i <= n; ++i) H(i, i) -= s;
                    exshift += s;
                    x = 0.964;
                    y = 0.964;
                    w = 0.964;
                }
            }
            iter += 1;
            long m = n - 2;
            while (m >= l) {
                z = H(m, m);
                r = x - z;
                s = y - z;
                p = (r * s - w) / H(m + 1, m) + H(m, m + 1);
                q = H(m + 1, m + 1) - z - r - s;
                r = H(m + 2, m + 1);
                s = std::abs(p) + std::abs(q) + std::abs(r);
                p /= s;
                q /= s;
                r /= s;
                if (m == l) break;
                if (std::abs(H(m, m - 1)) * (std::abs(q) + std::abs(r)) <
                    eps * (std::abs(p) * (std::abs(H(m - 1, m - 1)) + std::abs(z) + std::abs(H(m + 1, m + 1)))))
                    break;
                --m;
            }
            for (long i = m + 2; i <= n; ++i) {
                H(i, i - 2) = 0;
                if (i > m + 2) H(i, i - 3) = 0;
            }
            for (long k = m; k <= n - 1; ++k) {
                const bool notlast = (k != n - 1);
                if (k != m) {
                    p = H(k, k - 1);
                    q = H(k + 1, k - 1);
                    r = (notlast ? H(k + 2, k - 1) : 0.0);
                    x = std::abs(p) + std::abs(q) + std::abs(r);
                    if (x != 0.0) {
                        p /= x;
                        q /= x;
                        r /= x;
                    }
                }
                if (x == 0.0) break;
                s = std::sqrt(p * p + q * q + r * r);
                if (p < 0) s = -s;
                if (s != 0) {
                    if (k != m)
                        H(k, k - 1) = -s * x;
                    else if (l != m)
                        H(k, k - 1) = -H(k, k - 1);
                    p = p + s;
                    x = p / s;
                    y = q / s;
                    z = r / s;
                    q /= p;
                    r /= p;
                    for (long j = k; j < nn; ++j) {
                        p = H(k, j) + q * H(k + 1, j);
                        if (notlast) {
                            p += r * H(k + 2, j);
                            H(k + 2, j) -= p * z;
                        }
                        H(k, j) -= p * x;
                        H(k + 1, j) -= p * y;
                    }
                    for (long i = 0; i <= std::min(n, k + 3); ++i) {
                        p = x * H(i, k) + y * H(i, k + 1);
                        if (notlast) {
                            p += z * H(i, k + 2);
                            H(i, k + 2) -= p * r;
                        }
                        H(i, k) -= p;
                        H(i, k + 1) -= p * q;
                    }
                    for (long i = low; i <= high; ++i) {
                        p = x * V(i, k) + y * V(i, k + 1);
                        if (notlast) {
                            p += z * V(i, k + 2);
                            V(i, k + 2) -= p * r;
                        }
                        V(i, k) -= p;
                        V(i, k + 1) -= p * q;
                    }
                }
            }
        }
    }
    if (norm == 0.0) return;
    for (n = nn - 1; n >= 0; --n) {
        p = D(n);
        q = E(n);
        if (q == 0) {
            long l = n;
            H(n, n) = 1;
            for (long i = n - 1; i >= 0; --i) {
                w = H(i, i) - p;
                r = 0;
                for (long j = l; j <= n; ++j) r += H(i, j) * H(j, n);
                if (E(i) < 0.0) {
                    z = w;
                    s = r;
                } else {
                    l = i;
                    if (E(i) == 0.0) {
                        if (w != 0.0)
                            H(i, n) = -r / w;
                        else
                            H(i, n) = -r / (eps * norm);
                    } else {
                        x = H(i, i + 1);
                        y = H(i + 1, i);
                        q = (D(i) - p) * (D(i) - p) + E(i) * E(i);
                        t = (x * s - z * r) / q;
                        H(i, n) = t;
                        if (std::abs(x) > std::abs(z))
                            H(i + 1, n) = (-r - w * t) / x;
                        else
                            H(i + 1, n) = (-s - y * t) / z;
                    }
                    t = std::abs(H(i, n));
                    if ((eps * t) * t > 1)
                        for (long j = i; j <= n; ++j) H(j, n) /= t;
                }
            }
        } else if (q < 0) {
            long l = n - 1;
            if (std::abs(H(n, n - 1)) > std::abs(H(n - 1, n))) {
                H(n - 1, n - 1) = q / H(n, n - 1);
                H(n - 1, n) = -(H(n, n) - p) / H(n, n - 1);
            } else {
                const Cplx c = Cplx(0.0, -H(n - 1, n)) / Cplx(H(n - 1, n - 1) - p, q);
                H(n - 1, n - 1) = c.real();
                H(n - 1, n) = c.imag();
            }
            H(n, n - 1) = 0;
            H(n, n) = 1;
            for (long i = n - 2; i >= 0; --i) {
                double ra = 0, sa = 0, vr, vi;
                for (long j = l; j <= n; ++j) {
                    ra += H(i, j) * H(j, n - 1);
                    sa += H(i, j) * H(j, n);
                }
                w = H(i, i) - p;
                if (E(i) < 0.0) {
                    z = w;
                    r = ra;
                    s = sa;
                } else {
                    l = i;
                    if (E(i) == 0) {
                        const Cplx c = Cplx(-ra, -sa) / Cplx(w, q);
                        H(i, n - 1) = c.real();
                        H(i, n) = c.imag();
                    } else {
                        x = H(i, i + 1);
                        y = H(i + 1, i);
                        vr = (D(i) - p) * (D(i) - p) + E(i) * E(i) - q * q;
                        vi = 2.0 * (D(i) - p) * q;
                        if ((vr == 0.0) && (vi == 0.0))
                            vr = eps * norm * (std::abs(w) + std::abs(q) + std::abs(x) + std::abs(y) + std::abs(z));
                        const Cplx c = Cplx(x * r - z * ra + q * sa, x * s - z * sa - q * ra) / Cplx(vr, vi);
                        H(i, n - 1) = c.real();
                        H(i, n) = c.imag();
                        if (std::abs(x) > (std::abs(z) + std::abs(q))) {
                            H(i + 1, n - 1) = (-ra - w * H(i, n - 1) + q * H(i, n)) / x;
                            H(i + 1, n) = (-sa - w * H(i, n) - q * H(i, n - 1)) / x;
                        } else {
                            const Cplx c2 = Cplx(-r - y * H(i, n - 1), -s - y * H(i, n)) / Cplx(z, q);
                            H(i + 1, n - 1) = c2.real();
                            H(i + 1, n) = c2.imag();
                        }
                    }
                    t = std::max(std::abs(H(i, n - 1)), std::abs(H(i, n)));
                    if ((eps * t) * t > 1)
                        for (long j = i; j <= n; ++j) {
                            H(j, n - 1) /= t;
                            H(j, n) /= t;
                        }
                }
            }
        }
    }
    for (long i = 0; i < nn; ++i)
        if (i < low || i > high)
            for (long j = i; j < nn; ++j) V(i, j) = H(i, j);
    for (long j = nn - 1; j >= low; --j)
        for (long i = low; i <= high; ++i) {
            z = 0;
            for (long k = low; k <= std::min(j, high); ++k) z = z + V(i, k) * H(k, j);
            V(i, j) = z;
        }
}

}  // namespace vela::functionObjects::dmd
