// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fa/fa_operators.hpp"

#include <algorithm>
#include <cstdlib>
#include <memory>
#include <sstream>
#include <string>

#include "vela/core/memory.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/linalg/ldu_addressing.hpp"
#include "vela/linalg/ldu_matrix.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::fa {

std::vector<P3> divEdge(const FaMesh& m, const EdgeField<P3>& s) {
    std::vector<P3> r = edgeIntegrate(m, s);
    for (std::size_t i = 0; i < r.size(); ++i) {
        const P3& n = m.Nf[i];
        T33 t{};
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b)
                t[static_cast<std::size_t>(3 * a + b)] =
                    (a == b ? 1.0 : 0.0) - n[static_cast<std::size_t>(a)] * n[static_cast<std::size_t>(b)];
        r[i] = transform(t, r[i]);
    }
    return r;
}

AreaField<P3> gaussGrad(const AreaField<double>& f) {
    const FaMesh& m = *f.mesh;
    const EdgeField<double> fe = interpolate(f);
    EdgeField<P3> s(fe.size());
    for (std::size_t e = 0; e < s.size(); ++e) s[e] = m.Le[e] * fe[e];
    AreaField<P3> g(m, "grad(" + f.name + ")", f.dims, P3{0, 0, 0}, BcKind::ZeroGradient);
    g.internal = edgeIntegrate(m, s);
    g.evaluate();
    for (std::size_t p = 0; p < f.bf.size(); ++p) {
        if (f.coupled(p)) continue;
        for (std::size_t i = 0; i < f.bf[p].value.size(); ++i) {
            const P3 n = f.nHat(p, i);
            P3& gb = g.bf[p].value[i];
            gb = gb + n * (f.snGrad(p, i) - dot(n, gb));
        }
    }
    return g;
}

namespace {
// Symmetric tensor xx xy xz yy yz zz.
using S6 = std::array<double, 6>;
// SymmTensor::safeInv: directions with a negligible diagonal get 1 added
// before the inverse and taken off after.
S6 safeInv(const S6& t) {
    const auto det = [](const S6& a) {
        return a[0] * a[3] * a[5] + a[1] * a[4] * a[2] + a[2] * a[1] * a[4] - a[0] * a[4] * a[4] - a[1] * a[1] * a[5] -
               a[2] * a[3] * a[2];
    };
    const auto adjunctOver = [](const S6& a, double d) {
        return S6{(a[3] * a[5] - a[4] * a[4]) / d, (a[2] * a[4] - a[1] * a[5]) / d, (a[1] * a[4] - a[2] * a[3]) / d,
                  (a[0] * a[5] - a[2] * a[2]) / d, (a[1] * a[2] - a[0] * a[4]) / d, (a[0] * a[3] - a[1] * a[1]) / d};
    };
    const double sxx = t[0] * t[0], syy = t[3] * t[3], szz = t[5] * t[5];
    const double threshold = kSmall * (sxx + syy + szz);
    const bool small[3] = {sxx < threshold, syy < threshold, szz < threshold};
    constexpr int diag[3] = {0, 3, 5};
    if (small[0] || small[1] || small[2]) {
        S6 w = t;
        for (int k = 0; k < 3; ++k)
            if (small[k]) w[std::size_t(diag[k])] += 1;
        const double d = det(w);
        if (std::fabs(d) < kRootVSmall) return S6{};
        w = adjunctOver(w, d);
        for (int k = 0; k < 3; ++k)
            if (small[k]) w[std::size_t(diag[k])] -= 1;
        return w;
    }
    const double d = det(t);
    if (std::fabs(d) < kRootVSmall) return S6{};
    return adjunctOver(t, d);
}
void addSqrOver(S6& t, const P3& d, double m2) {
    t[0] += d[0] * d[0] / m2;
    t[1] += d[0] * d[1] / m2;
    t[2] += d[0] * d[2] / m2;
    t[3] += d[1] * d[1] / m2;
    t[4] += d[1] * d[2] / m2;
    t[5] += d[2] * d[2] / m2;
}
P3 innerOver(const S6& t, const P3& d, double m2) {
    return P3{(t[0] * d[0] + t[1] * d[1] + t[2] * d[2]) / m2, (t[1] * d[0] + t[3] * d[1] + t[4] * d[2]) / m2,
              (t[2] * d[0] + t[4] * d[1] + t[5] * d[2]) / m2};
}
// The given gradient's zeroGradient patches take the patch normal gradient
// (gaussGrad::correctBoundaryConditions).
void correctGradBoundary(const AreaField<double>& f, AreaField<P3>& g) {
    for (std::size_t p = 0; p < f.bf.size(); ++p) {
        if (f.coupled(p)) continue;
        for (std::size_t i = 0; i < f.bf[p].value.size(); ++i) {
            const P3 n = f.nHat(p, i);
            P3& gb = g.bf[p].value[i];
            gb = gb + n * (f.snGrad(p, i) - dot(n, gb));
        }
    }
}
}  // namespace

AreaField<P3> leastSquaresGrad(const AreaField<double>& f) {
    const FaMesh& m = *f.mesh;
    const std::size_t nf = m.Cf.size();
    const auto ni = static_cast<std::size_t>(m.nInternalEdges());
    const double minLenSqr = kSmall * kSmall;
    // faPatch::delta of a non-coupled patch: the edge normal part of the
    // edge centre minus the face centre.
    // Processor edges: the neighbouring face's centre minus this face's
    // (processorFaPatch::delta), with the neighbour's value (the patch value
    // after exchangeProcessor) in the difference below.
    const auto patchDelta = [&](std::size_t p, std::size_t i) {
        const std::size_t e = f.edgeOf(p, i);
        if (f.coupled(p)) return m.nbrCf[e] - m.Cf[f.edgeFace(p, i)];
        const P3 nHat = f.nHat(p, i);
        P3 pn = m.Ce[e] - m.Cf[f.edgeFace(p, i)];
        if (dot(pn, pn) < minLenSqr) pn = P3{0.57735 * kSmall, 0.57735 * kSmall, 0.57735 * kSmall};
        return nHat * dot(nHat, pn);
    };
    std::vector<S6> dd(nf, S6{});
    for (std::size_t e = 0; e < ni; ++e) {
        const auto o = std::size_t(m.owner[e]), n = std::size_t(m.neighbour[e]);
        const P3 d = m.Cf[n] - m.Cf[o];
        const double m2 = dot(d, d);
        if (m2 >= minLenSqr) {
            addSqrOver(dd[o], d, m2);
            addSqrOver(dd[n], d, m2);
        }
    }
    for (std::size_t p = 0; p < f.bf.size(); ++p)
        for (std::size_t i = 0; i < f.bf[p].value.size(); ++i) {
            const P3 d = patchDelta(p, i);
            const double m2 = dot(d, d);
            if (m2 >= minLenSqr) addSqrOver(dd[f.edgeFace(p, i)], d, m2);
        }
    std::vector<S6> inv(nf);
    for (std::size_t i = 0; i < nf; ++i) inv[i] = safeInv(dd[i]);

    AreaField<P3> g(m, "grad(" + f.name + ")", f.dims, P3{0, 0, 0}, BcKind::ZeroGradient);
    for (std::size_t e = 0; e < ni; ++e) {
        const auto o = std::size_t(m.owner[e]), n = std::size_t(m.neighbour[e]);
        const P3 d = m.Cf[n] - m.Cf[o];
        const double m2 = dot(d, d);
        P3 lsP{0, 0, 0}, lsN{0, 0, 0};
        if (m2 >= minLenSqr) {
            lsP = innerOver(inv[o], d, m2);
            lsN = innerOver(inv[n], d, m2) * -1.0;
        }
        const double delta = f.internal[n] - f.internal[o];
        g.internal[o] = g.internal[o] + lsP * delta;
        g.internal[n] = g.internal[n] - lsN * delta;
    }
    for (std::size_t p = 0; p < f.bf.size(); ++p)
        for (std::size_t i = 0; i < f.bf[p].value.size(); ++i) {
            const std::size_t c = f.edgeFace(p, i);
            const P3 d = patchDelta(p, i);
            const double m2 = dot(d, d);
            const P3 lsP = m2 >= minLenSqr ? innerOver(inv[c], d, m2) : P3{0, 0, 0};
            g.internal[c] = g.internal[c] + lsP * (f.bf[p].value[i] - f.internal[c]);
        }
    g.evaluate();
    correctGradBoundary(f, g);
    return g;
}

EdgeField<double> lnGradCorrection(const AreaField<double>& f, CorrGrad cg) {
    const FaMesh& m = *f.mesh;
    const AreaField<P3> g = cg == CorrGrad::leastSquares ? leastSquaresGrad(f) : gaussGrad(f);
    const EdgeField<P3> gi = interpolate(g);
    EdgeField<double> r(gi.size(), 0.0);
    for (std::size_t e = 0; e < r.size(); ++e) r[e] = dot(m.corrVecs[e], gi[e]);
    return r;
}

std::vector<P3> facGrad(const AreaField<double>& f) {
    const FaMesh& m = *f.mesh;
    const AreaField<P3> g = gaussGrad(f);
    std::vector<P3> r = g.internal;
    for (std::size_t i = 0; i < r.size(); ++i) r[i] = r[i] - m.Nf[i] * dot(m.Nf[i], r[i]);
    return r;
}

EdgeField<double> lnGrad(const AreaField<double>& f, bool corrected, CorrGrad cg) {
    const FaMesh& m = *f.mesh;
    EdgeField<double> r(static_cast<std::size_t>(m.nEdges()), 0.0);
    for (std::size_t e = 0; e < static_cast<std::size_t>(m.nInternalEdges()); ++e)
        r[e] = m.deltaCoeffs[e] * (f.internal[static_cast<std::size_t>(m.neighbour[e])] -
                                   f.internal[static_cast<std::size_t>(m.owner[e])]);
    for (std::size_t p = 0; p < f.bf.size(); ++p)
        for (std::size_t i = 0; i < f.bf[p].value.size(); ++i) r[f.edgeOf(p, i)] = f.snGrad(p, i);
    if (corrected && !m.orthogonal()) {
        const EdgeField<double> c = lnGradCorrection(f, cg);
        for (std::size_t e = 0; e < r.size(); ++e) r[e] += c[e];
    }
    return r;
}

std::vector<double> facLaplacian(const AreaField<double>& f, bool corrected, CorrGrad cg) {
    const FaMesh& m = *f.mesh;
    EdgeField<double> s = lnGrad(f, corrected, cg);
    for (std::size_t e = 0; e < s.size(); ++e) s[e] = s[e] * m.magLe[e];
    return divEdge(m, s);
}

EdgeField<double> lnGradLimited(const AreaField<double>& f, double coeff) {
    if (coeff >= 1) return lnGrad(f, true);
    EdgeField<double> r = lnGrad(f, false);
    if (coeff <= 0 || f.mesh->orthogonal()) return r;
    const EdgeField<double> c = lnGradCorrection(f);
    for (std::size_t e = 0; e < r.size(); ++e) {
        const double lim = std::min(coeff * std::fabs(r[e]) / ((1 - coeff) * std::fabs(c[e]) + kSmall), 1.0);
        r[e] += lim * c[e];
    }
    return r;
}

std::vector<double> facLaplacianLimited(const AreaField<double>& f, double coeff) {
    const FaMesh& m = *f.mesh;
    EdgeField<double> s = lnGradLimited(f, coeff);
    for (std::size_t e = 0; e < s.size(); ++e) s[e] = s[e] * m.magLe[e];
    return divEdge(m, s);
}

double lnGradLimitCoeff(const std::string& scheme) {
    std::istringstream is(scheme);
    std::vector<std::string> w;
    for (std::string t; is >> t;) w.push_back(t);
    if (w.size() == 1 && w[0] == "corrected") return 1;
    if (w.size() == 1 && w[0] == "uncorrected") return 0;
    if (w.empty() || w[0] != "limited") return -1;
    if (w.size() == 3 && w[1] != "corrected") return -1;
    if (w.size() != 2 && w.size() != 3) return -1;
    char* end = nullptr;
    const double c = std::strtod(w.back().c_str(), &end);
    if (!end || *end || c < 0 || c > 1) return -1;
    return c;
}

std::vector<double> facAverage(const AreaField<double>& f) {
    const FaMesh& m = *f.mesh;
    const EdgeField<double> fe = interpolate(f);
    std::vector<double> num(static_cast<std::size_t>(m.nFaces()), 0.0), den(num.size(), 0.0);
    const std::size_t ni = static_cast<std::size_t>(m.nInternalEdges());
    for (std::size_t e = 0; e < ni; ++e) {
        const double v = m.magLe[e] * fe[e];
        num[static_cast<std::size_t>(m.owner[e])] += v;
        num[static_cast<std::size_t>(m.neighbour[e])] += v;
        den[static_cast<std::size_t>(m.owner[e])] += m.magLe[e];
        den[static_cast<std::size_t>(m.neighbour[e])] += m.magLe[e];
    }
    for (std::size_t e = ni; e < fe.size(); ++e) {
        num[static_cast<std::size_t>(m.owner[e])] += m.magLe[e] * fe[e];
        den[static_cast<std::size_t>(m.owner[e])] += m.magLe[e];
    }
    for (std::size_t i = 0; i < num.size(); ++i) num[i] = num[i] / den[i];
    return num;
}

ConvectionScheme parseConvectionScheme(const std::string& text, const std::string& term, const char* app) {
    std::istringstream is(text);
    std::vector<std::string> w;
    for (std::string t; is >> t;) w.push_back(t);
    ConvectionScheme s;
    auto bad = [&] {
        io::refuse(app, "faSchemes " + term + " " + text + " (Gauss linear, upwind, Gamma or linearUpwind only)");
    };
    if (w.size() < 2 || w[0] != "Gauss") bad();
    if (w[1] == "linear" && w.size() == 2) {
        s.kind = ConvectionScheme::Kind::Linear;
    } else if (w[1] == "upwind" && w.size() == 2) {
        s.kind = ConvectionScheme::Kind::Upwind;
    } else if (w[1] == "linearUpwind" && w.size() <= 3) {
        // v1912's finite-area linearUpwindWeight ignores any further token.
        s.kind = ConvectionScheme::Kind::LinearUpwind;
    } else if (w[1] == "Gamma" && w.size() == 3) {
        s.kind = ConvectionScheme::Kind::Gamma;
        char* end = nullptr;
        const double k = std::strtod(w[2].c_str(), &end);
        if (!end || *end) bad();
        if (k < 0 || k > 1)
            io::refuse(app, "faSchemes " + term + ": Gamma coefficient " + w[2] + " (must be in [0, 1])");
        s.k = std::max(k / 2.0, kSmall);
    } else {
        bad();
    }
    return s;
}

namespace {

double stabilise(double s, double small) { return s >= 0 ? s + small : s - small; }

// The scheme's weight of one edge (GammaWeight / linearUpwindWeight).
double nvdWeight(const ConvectionScheme& s, double cdW, double flux, double phiP, double phiN, const P3& gradcP,
                 const P3& gradcN, const P3& d) {
    if (s.kind == ConvectionScheme::Kind::Gamma) {
        const double magd = mag(d);
        const P3 dHat = d / mag(d);
        const double gradf = (phiN - phiP) / magd;
        double gradcf, udW;
        if (flux > 0) {
            gradcf = dot(dHat, gradcP);
            udW = 1;
        } else {
            gradcf = dot(dHat, gradcN);
            udW = 0;
        }
        gradcf = stabilise(gradcf, kSmall);
        const double phict = 1 - 0.5 * gradf / gradcf;
        const double limiter = std::min(std::max(phict / s.k, 0.0), 1.0);
        return limiter * cdW + (1 - limiter) * udW;
    }
    double phif;
    if (flux > 0)
        phif = phiP + (1 - cdW) * dot(d, gradcP);
    else
        phif = phiN - cdW * dot(d, gradcN);
    phif = std::min(phif, std::max(phiN, phiP));
    phif = std::max(phif, std::min(phiN, phiP));
    return (phif - phiN) / stabilise(phiP - phiN, kSmall);
}

// faNVDscheme::weights with `vf` the limited scalar (psi or magSqr(psi)).
std::vector<double> nvdWeights(const ConvectionScheme& s, const EdgeField<double>& flux, const AreaField<double>& vf) {
    const FaMesh& m = *vf.mesh;
    std::vector<double> w = m.weights;
    const std::vector<P3> gradc = facGrad(vf);
    for (std::size_t e = 0; e < static_cast<std::size_t>(m.nInternalEdges()); ++e) {
        const std::size_t P = static_cast<std::size_t>(m.owner[e]);
        const std::size_t N = static_cast<std::size_t>(m.neighbour[e]);
        const P3& n = flux[e] > 0 ? m.Nf[P] : m.Nf[N];
        P3 d = m.Cf[N] - m.Cf[P];
        d = d - n * dot(n, d);
        d = d / (mag(d) / m.lPN[e]);
        w[e] = nvdWeight(s, w[e], flux[e], vf.internal[P], vf.internal[N], gradc[P], gradc[N], d);
    }
    if (!m.hasProcessorPatches()) return w;
    // Coupled patches (faNVDscheme): the same with the neighbour's centre,
    // normal, value and gradient, and the patch's lPN.
    const std::vector<P3> gradcN = m.neighbourValues(gradc);
    for (std::size_t p = 0; p < vf.bf.size(); ++p) {
        if (!vf.coupled(p)) continue;
        for (std::size_t i = 0; i < vf.bf[p].value.size(); ++i) {
            const std::size_t e = vf.edgeOf(p, i);
            const std::size_t P = static_cast<std::size_t>(m.owner[e]);
            const P3& n = flux[e] > 0 ? m.Nf[P] : m.nbrNf[e];
            P3 d = m.nbrCf[e] - m.Cf[P];
            d = d - n * dot(n, d);
            d = d / (mag(d) / m.procLPN[e]);
            w[e] = nvdWeight(s, w[e], flux[e], vf.pif(p, i), vf.bf[p].value[i], gradc[P], gradcN[e], d);
        }
    }
    return w;
}

}  // namespace

namespace {

// Weights of the schemes that do not look at the field.
std::vector<double> fixedWeights(const ConvectionScheme& s, const EdgeField<double>& flux, const FaMesh& m) {
    if (s.kind == ConvectionScheme::Kind::Linear) return m.weights;
    std::vector<double> w(flux.size());
    for (std::size_t e = 0; e < w.size(); ++e) w[e] = pos(flux[e]);
    return w;
}
bool isNvd(const ConvectionScheme& s) {
    return s.kind == ConvectionScheme::Kind::Gamma || s.kind == ConvectionScheme::Kind::LinearUpwind;
}

}  // namespace

std::vector<double> convectionWeights(const ConvectionScheme& s, const EdgeField<double>& flux,
                                      const AreaField<double>& psi) {
    return isNvd(s) ? nvdWeights(s, flux, psi) : fixedWeights(s, flux, *psi.mesh);
}

std::vector<double> convectionWeights(const ConvectionScheme& s, const EdgeField<double>& flux,
                                      const AreaField<P3>& psi) {
    if (!isNvd(s)) return fixedWeights(s, flux, *psi.mesh);
    // limiter(areaVectorField) = magSqr(psi), boundary values included.
    AreaField<double> ms(*psi.mesh, "magSqr(" + psi.name + ")", psi.dims, 0.0);
    for (std::size_t i = 0; i < ms.internal.size(); ++i) ms.internal[i] = magSqr(psi.internal[i]);
    for (std::size_t p = 0; p < ms.bf.size(); ++p)
        for (std::size_t i = 0; i < ms.bf[p].value.size(); ++i) ms.bf[p].value[i] = magSqr(psi.bf[p].value[i]);
    return nvdWeights(s, flux, ms);
}

void addConvectionCorrection(FaMatrix<double>&, const EdgeField<double>&, AreaField<double>&,
                             const std::vector<double>&) {
    // phi*interpolate(psi) - phi*euclidianInterpolate(psi) is exactly zero
    // for scalars (the same expression twice), so the source is unchanged.
}

void addConvectionCorrection(FaMatrix<P3>& a, const EdgeField<double>& phi, AreaField<P3>& psi,
                             const std::vector<double>& w) {
    const FaMesh& m = *psi.mesh;
    const EdgeField<P3> rot = interpolate(psi, w);
    EdgeField<P3> corr(rot.size(), P3{0, 0, 0});
    for (std::size_t e = 0; e < static_cast<std::size_t>(m.nInternalEdges()); ++e) {
        const P3 eu = w[e] * psi.internal[static_cast<std::size_t>(m.owner[e])] +
                      (1 - w[e]) * psi.internal[static_cast<std::size_t>(m.neighbour[e])];
        corr[e] = phi[e] * rot[e] - phi[e] * eu;
    }
    for (std::size_t p = 0; p < psi.bf.size(); ++p) {
        for (std::size_t i = 0; i < psi.bf[p].value.size(); ++i) {
            const std::size_t e = psi.edgeOf(p, i);
            // euclidianInterpolate: coupled patches w P + (1-w) N, others
            // the patch values (= the rotated interpolate's).
            const P3 eu = psi.coupled(p) ? w[e] * psi.pif(p, i) + (1.0 - w[e]) * psi.bf[p].value[i] : rot[e];
            corr[e] = phi[e] * rot[e] - phi[e] * eu;
        }
    }
    a.addSu(edgeIntegrate(m, corr));
}

void addNormalConvection(FaMatrix<double>&, const EdgeField<double>&, AreaField<double>&, const std::vector<double>&) {}

void addNormalConvection(FaMatrix<P3>& a, const EdgeField<double>& phi, AreaField<P3>& psi,
                         const std::vector<double>& w) {
    // fam::div for vectors (famDiv.C): M -= n*(n & facDiv(phi, psi)), the
    // normal part of the explicit divergence edgeIntegrate(phi interpolate(psi)).
    const FaMesh& m = *psi.mesh;
    const EdgeField<P3> pe = interpolate(psi, w);
    EdgeField<P3> fl(pe.size());
    for (std::size_t e = 0; e < pe.size(); ++e) fl[e] = phi[e] * pe[e];
    const std::vector<P3> v = edgeIntegrate(m, fl);
    for (std::size_t i = 0; i < v.size(); ++i) {
        const P3& n = m.Nf[i];
        a.source[i] = a.source[i] + m.S[i] * (n * dot(n, v[i]));
    }
}

FaMatrix<P3> famLaplacianLimited(const EdgeField<double>& gamma, AreaField<P3>& psi, double coeff) {
    FaMatrix<P3> a(psi);
    const FaMesh& m = *psi.mesh;
    std::vector<double> gms(gamma.size());
    for (std::size_t e = 0; e < gms.size(); ++e) gms[e] = gamma[e] * m.magLe[e];
    for (std::size_t e = 0; e < a.upper.size(); ++e) {
        a.upper[e] = m.deltaCoeffs[e] * gms[e];
        a.lower[e] = a.upper[e];
    }
    a.negSumDiag();
    const std::size_t ni = static_cast<std::size_t>(m.nInternalEdges());
    for (std::size_t p = 0; p < psi.bf.size(); ++p) {
        if (psi.bf[p].kind == BcKind::Empty) continue;
        const std::vector<P3> gic = psi.gradientInternalCoeffs(p);
        const std::vector<P3> gbc = psi.gradientBoundaryCoeffs(p);
        for (std::size_t i = 0; i < gic.size(); ++i) {
            const std::size_t e = psi.edgeOf(p, i);
            a.internalCoeffs[e - ni] = gms[e] * gic[i];
            a.boundaryCoeffs[e - ni] = -gms[e] * gbc[i];
        }
    }
    if (coeff <= 0 || m.orthogonal()) return a;
    // correctedLnGrad<vector>::correction: per component, corrVecs & the
    // interpolated Gauss gradient of the component field (calculated
    // patches holding the component of the patch values).
    EdgeField<P3> corr(static_cast<std::size_t>(m.nEdges()), P3{0, 0, 0});
    for (std::size_t c = 0; c < 3; ++c) {
        AreaField<double> f(m, psi.name + "_" + std::to_string(c), psi.dims, 0.0);
        for (std::size_t i = 0; i < f.internal.size(); ++i) f.internal[i] = psi.internal[i][c];
        for (std::size_t p = 0; p < f.bf.size(); ++p)
            for (std::size_t i = 0; i < f.bf[p].value.size(); ++i) f.bf[p].value[i] = psi.bf[p].value[i][c];
        const EdgeField<double> cc = lnGradCorrection(f);
        for (std::size_t e = 0; e < corr.size(); ++e) corr[e][c] = cc[e];
    }
    if (coeff < 1) {
        for (std::size_t e = 0; e < ni; ++e) {
            const P3 g = m.deltaCoeffs[e] * (psi.internal[static_cast<std::size_t>(m.neighbour[e])] -
                                             psi.internal[static_cast<std::size_t>(m.owner[e])]);
            const double lim = std::min(coeff * mag(g) / ((1 - coeff) * mag(corr[e]) + kSmall), 1.0);
            corr[e] = lim * corr[e];
        }
        for (std::size_t p = 0; p < psi.bf.size(); ++p)
            for (std::size_t i = 0; i < psi.bf[p].value.size(); ++i) {
                const std::size_t e = psi.edgeOf(p, i);
                const double lim = std::min(coeff * mag(psi.snGrad(p, i)) / ((1 - coeff) * mag(corr[e]) + kSmall), 1.0);
                corr[e] = lim * corr[e];
            }
    }
    EdgeField<P3> fc(corr.size());
    for (std::size_t e = 0; e < fc.size(); ++e) fc[e] = gms[e] * corr[e];
    const std::vector<P3> d = divEdge(m, fc);
    for (std::size_t i = 0; i < a.source.size(); ++i) a.source[i] = a.source[i] - m.S[i] * d[i];
    return a;
}

FaMatrix<double> famLaplacian(const EdgeField<double>& gamma, AreaField<double>& psi, bool corrected) {
    FaMatrix<double> a(psi);
    const FaMesh& m = *psi.mesh;
    std::vector<double> gms(gamma.size());
    for (std::size_t e = 0; e < gms.size(); ++e) gms[e] = gamma[e] * m.magLe[e];
    for (std::size_t e = 0; e < a.upper.size(); ++e) {
        a.upper[e] = m.deltaCoeffs[e] * gms[e];
        a.lower[e] = a.upper[e];
    }
    a.negSumDiag();
    const std::size_t ni = static_cast<std::size_t>(m.nInternalEdges());
    for (std::size_t p = 0; p < psi.bf.size(); ++p) {
        if (psi.bf[p].kind == BcKind::Empty) continue;
        const std::vector<double> gic = psi.gradientInternalCoeffs(p);
        const std::vector<double> gbc = psi.gradientBoundaryCoeffs(p);
        for (std::size_t i = 0; i < gic.size(); ++i) {
            const std::size_t e = psi.edgeOf(p, i);
            a.internalCoeffs[e - ni] = gms[e] * gic[i];
            a.boundaryCoeffs[e - ni] = -gms[e] * gbc[i];
        }
    }
    if (corrected && !m.orthogonal()) {
        const EdgeField<double> c = lnGradCorrection(psi);
        EdgeField<double> fc(c.size());
        for (std::size_t e = 0; e < fc.size(); ++e) fc[e] = gms[e] * c[e];
        const std::vector<double> d = divEdge(m, fc);
        for (std::size_t i = 0; i < a.source.size(); ++i) a.source[i] -= m.S[i] * d[i];
    }
    return a;
}

namespace {

// Halo of the area matrices of a decomposed run: slot k holds the
// neighbouring processor's value across the k-th processor edge.
class FaProcessorHalo : public linalg::HaloExchange {
public:
    explicit FaProcessorHalo(const FaMesh& m) : m_(m) {
        for (std::size_t e = static_cast<std::size_t>(m.nInternalEdges()); e < static_cast<std::size_t>(m.nEdges());
             ++e)
            if (m.coupled(e)) edges_.push_back(e);
    }
    void update(const scalar* x, scalar* halo) const override {
        std::vector<scalar> xs(static_cast<std::size_t>(m_.nFaces()));
        if (!xs.empty()) mem::copyBackendToHost(xs.data(), x, xs.size() * sizeof(scalar));
        const std::vector<double> nbr = m_.neighbourValues(std::vector<double>(xs.begin(), xs.end()));
        std::vector<scalar> h(edges_.size());
        for (std::size_t k = 0; k < edges_.size(); ++k) h[k] = static_cast<scalar>(nbr[edges_[k]]);
        if (!h.empty()) mem::copyHostToBackend(halo, h.data(), h.size() * sizeof(scalar));
    }
    const std::vector<std::size_t>& edges() const { return edges_; }

private:
    const FaMesh& m_;
    std::vector<std::size_t> edges_;
};

}  // namespace

struct FaMesh::SolveCache {
    const FaMesh* mesh = nullptr;
    label nFaces = 0;
    std::vector<label> owner, neighbour;
    std::shared_ptr<const linalg::HaloExchange> halo;
    std::vector<std::size_t> haloEdges;  // the processor edges, in edge order
    std::unique_ptr<linalg::LduAddressing> addr;
};

namespace {

// `iface`: per processor edge (in edge order), the coefficient of the
// neighbour's value in the owner face's row; `ifaceT` (default `iface`) the
// one the transposed products (PBiCG's Tmul) take across the edge:
// lduMatrix::Tmul's interfaceIntCoeffs, the faMatrix's internalCoeffs with
// the interface's sign.
linalg::SolverPerformance solveOne(const FaMesh& m, const std::vector<double>& diag, const std::vector<double>& upper,
                                   const std::vector<double>& lower, std::vector<double>& x,
                                   const std::vector<double>& b, const linalg::SolverControls& controls,
                                   const std::string& name, const std::vector<double>& iface = {},
                                   bool sumAMinusInterfaces = false, const std::vector<double>& ifaceT = {},
                                   double ifaceSign = 1.0) {
    // The addressing (and processor halo) is built once per mesh and kept
    // while the mesh's edges stay the same.
    std::shared_ptr<FaMesh::SolveCache>& cache = m.solveCache();
    const auto ni = static_cast<std::ptrdiff_t>(m.nInternalEdges());
    if (!cache || cache->mesh != &m || cache->nFaces != m.nFaces() ||
        cache->owner.size() != static_cast<std::size_t>(ni) ||
        !std::equal(cache->owner.begin(), cache->owner.end(), m.owner.begin()) || cache->neighbour != m.neighbour) {
        auto c = std::make_shared<FaMesh::SolveCache>();
        c->mesh = &m;
        c->nFaces = m.nFaces();
        c->owner.assign(m.owner.begin(), m.owner.begin() + ni);
        c->neighbour = m.neighbour;
        if (m.hasProcessorPatches()) {
            auto h = std::make_shared<FaProcessorHalo>(m);
            c->haloEdges = h->edges();
            c->halo = h;
            linalg::InterfaceAddressing ia;
            ia.nCoeffs = static_cast<label>(c->haloEdges.size());
            for (std::size_t k = 0; k < c->haloEdges.size(); ++k) {
                ia.coeff.push_back(static_cast<label>(k));
                ia.row.push_back(m.owner[c->haloEdges[k]]);
                ia.col.push_back(m.nFaces() + static_cast<label>(k));
            }
            c->addr = std::make_unique<linalg::LduAddressing>(m.nFaces(), c->owner, c->neighbour, std::move(ia));
            c->addr->setHaloExchange(c->halo);
        } else {
            c->addr = std::make_unique<linalg::LduAddressing>(m.nFaces(), c->owner, c->neighbour);
        }
        cache = std::move(c);
    }
    const bool halo = cache->halo != nullptr;
    const std::vector<std::size_t>& haloEdges = cache->haloEdges;
    const linalg::LduAddressing& addr = *cache->addr;
    linalg::LduMatrix A(addr);
    auto put = [](Span<scalar> dst, const std::vector<double>& src) {
        std::vector<scalar> s(src.begin(), src.end());
        if (!s.empty()) mem::copyHostToBackend(dst.data(), s.data(), s.size() * sizeof(scalar));
    };
    put(A.diag(), diag);
    std::vector<double> up = upper, lo = lower;
    if (halo) {
        for (std::size_t k = 0; k < haloEdges.size(); ++k) {
            up.push_back(iface[k]);
            lo.push_back(ifaceT.empty() ? iface[k] : ifaceT[k]);
        }
    }
    put(A.upper(), up);
    if (lower != upper || (halo && !ifaceT.empty() && ifaceT != iface)) put(A.lower(), lo);
    Array<scalar> xs(std::vector<scalar>(x.begin(), x.end()));
    Array<scalar> bs(std::vector<scalar>(b.begin(), b.end()));
    // lduMatrix::sumA: diag + internal coefficients - interface coefficients
    // (here +iface in the row products).
    Array<scalar> sumAIface;
    if (sumAMinusInterfaces && halo) {
        std::vector<scalar> sh(static_cast<std::size_t>(m.nFaces()), 0);
        for (std::size_t k = 0; k < haloEdges.size(); ++k)
            sh[static_cast<std::size_t>(m.owner[haloEdges[k]])] -= static_cast<scalar>(ifaceSign * iface[k]);
        sumAIface = Array<scalar>(sh);
        A.setSumAInterfaces(sumAIface.data());
    }
    // Decomposed: every processor takes the same solver, also one whose
    // area mesh has no processor edges (or no faces): its global sums must
    // pair with the others'.
    auto solver = controls.sequential && !halo && !parallel::active() ? linalg::makeSequentialSolver(controls)
                                                                      : linalg::makeSolver(controls);
    linalg::SolverPerformance perf = solver->solve(A, xs.span(), bs.cspan());
    perf.fieldName = name;
    perf.requireFinite();
    const std::vector<scalar> xh = xs.toHost();
    for (std::size_t i = 0; i < x.size(); ++i) x[i] = static_cast<double>(xh[i]);
    return perf;
}

}  // namespace

// v1912 faMatrix<scalar>::solve: the boundary sources of the non-coupled
// patches; processor patches couple implicitly (processorFaPatchScalarField
// subtracts coeffs*neighbour in the row products, so the neighbour's
// coefficient is -boundaryCoeffs).
template <>
std::vector<linalg::SolverPerformance> FaMatrix<double>::solve(const linalg::SolverControls& controls) {
    const FaMesh& m = *psi->mesh;
    const std::size_t ni = static_cast<std::size_t>(m.nInternalEdges());
    std::vector<double> d = diag;
    std::vector<double> b = source;
    std::vector<double> iface, ifaceT;
    for (std::size_t e = ni; e < static_cast<std::size_t>(m.nEdges()); ++e)
        d[static_cast<std::size_t>(m.owner[e])] += internalCoeffs[e - ni];
    for (std::size_t e = ni; e < static_cast<std::size_t>(m.nEdges()); ++e) {
        if (m.coupled(e)) {
            iface.push_back(-boundaryCoeffs[e - ni]);
            ifaceT.push_back(-internalCoeffs[e - ni]);
        } else {
            b[static_cast<std::size_t>(m.owner[e])] += boundaryCoeffs[e - ni];
        }
    }
    std::vector<double> x = psi->internal;
    std::vector<linalg::SolverPerformance> perfs{
        solveOne(m, d, upper, lower, x, b, controls, psi->name, iface, false, ifaceT)};
    psi->internal = x;
    psi->evaluate();
    return perfs;
}

// v1912 faMatrix<Type>::solve (vectors): addBoundarySource with couples
// (coupled patches add boundaryCoeffs times their stored neighbour values),
// then per component the interfaces add boundaryCoeffs times the
// neighbours' current values to the source once more, and the generic
// processorFaPatchField adds coeffs*neighbour in the row products (the
// neighbour's coefficient is +boundaryCoeffs). v2412's interfaces subtract
// (updateMatrixInterfaces with add, processorFaPatchField negating it):
// the current values come off the source again and the neighbour's
// coefficient is -boundaryCoeffs, as in a serial run; lduMatrix::sumA
// still takes the interface coefficients off.
template <>
std::vector<linalg::SolverPerformance> FaMatrix<P3>::solve(const linalg::SolverControls& controls) {
    const FaMesh& m = *psi->mesh;
    const std::size_t ni = static_cast<std::size_t>(m.nInternalEdges());
    std::vector<P3> src = source;
    for (std::size_t e = ni; e < static_cast<std::size_t>(m.nEdges()); ++e)
        src[static_cast<std::size_t>(m.owner[e])] +=
            m.coupled(e) ? cmptMultiply(boundaryCoeffs[e - ni], psi->boundaryValue(e)) : boundaryCoeffs[e - ni];
    std::vector<P3> fresh;
    if (m.hasProcessorPatches()) fresh = m.neighbourValues(psi->internal);
    const bool v2412 = io::esiVersion() >= 2412;
    std::vector<linalg::SolverPerformance> perfs;
    static const char* names[] = {"x", "y", "z"};
    for (std::size_t c = 0; c < 3; ++c) {
        std::vector<double> d = diag;
        for (std::size_t e = ni; e < static_cast<std::size_t>(m.nEdges()); ++e)
            d[static_cast<std::size_t>(m.owner[e])] += internalCoeffs[e - ni][c];
        std::vector<double> b(src.size()), x(src.size()), iface, ifaceT;
        for (std::size_t i = 0; i < src.size(); ++i) {
            b[i] = src[i][c];
            x[i] = psi->internal[i][c];
        }
        const double sgn = v2412 ? -1.0 : 1.0;
        for (std::size_t e = ni; e < static_cast<std::size_t>(m.nEdges()); ++e) {
            if (!m.coupled(e)) continue;
            b[static_cast<std::size_t>(m.owner[e])] += sgn * boundaryCoeffs[e - ni][c] * fresh[e][c];
            iface.push_back(sgn * boundaryCoeffs[e - ni][c]);
            ifaceT.push_back(sgn * internalCoeffs[e - ni][c]);
        }
        perfs.push_back(
            solveOne(m, d, upper, lower, x, b, controls, psi->name + names[c], iface, true, ifaceT, sgn));
        for (std::size_t i = 0; i < src.size(); ++i) psi->internal[i][c] = x[i];
    }
    psi->evaluate();
    return perfs;
}

}  // namespace vela::fa
