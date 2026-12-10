// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fa/fa_operators.hpp"

#include <algorithm>
#include <cstdlib>
#include <sstream>
#include <string>

#include "vela/core/memory.hpp"
#include "vela/io/notices.hpp"
#include "vela/linalg/ldu_addressing.hpp"
#include "vela/linalg/ldu_matrix.hpp"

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
        for (std::size_t i = 0; i < f.bf[p].value.size(); ++i) {
            const P3 n = f.nHat(p, i);
            P3& gb = g.bf[p].value[i];
            gb = gb + n * (f.snGrad(p, i) - dot(n, gb));
        }
    }
    return g;
}

EdgeField<double> lnGradCorrection(const AreaField<double>& f) {
    const FaMesh& m = *f.mesh;
    const AreaField<P3> g = gaussGrad(f);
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

EdgeField<double> lnGrad(const AreaField<double>& f, bool corrected) {
    const FaMesh& m = *f.mesh;
    EdgeField<double> r(static_cast<std::size_t>(m.nEdges()), 0.0);
    for (std::size_t e = 0; e < static_cast<std::size_t>(m.nInternalEdges()); ++e)
        r[e] = m.deltaCoeffs[e] * (f.internal[static_cast<std::size_t>(m.neighbour[e])] -
                                   f.internal[static_cast<std::size_t>(m.owner[e])]);
    for (std::size_t p = 0; p < f.bf.size(); ++p)
        for (std::size_t i = 0; i < f.bf[p].value.size(); ++i) r[f.edgeOf(p, i)] = f.snGrad(p, i);
    if (corrected && !m.orthogonal()) {
        const EdgeField<double> c = lnGradCorrection(f);
        for (std::size_t e = 0; e < r.size(); ++e) r[e] += c[e];
    }
    return r;
}

std::vector<double> facLaplacian(const AreaField<double>& f, bool corrected) {
    const FaMesh& m = *f.mesh;
    EdgeField<double> s = lnGrad(f, corrected);
    for (std::size_t e = 0; e < s.size(); ++e) s[e] = s[e] * m.magLe[e];
    return divEdge(m, s);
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
        const double cdW = w[e];
        const double phiP = vf.internal[P], phiN = vf.internal[N];
        if (s.kind == ConvectionScheme::Kind::Gamma) {
            const double magd = mag(d);
            const P3 dHat = d / mag(d);
            const double gradf = (phiN - phiP) / magd;
            double gradcf, udW;
            if (flux[e] > 0) {
                gradcf = dot(dHat, gradc[P]);
                udW = 1;
            } else {
                gradcf = dot(dHat, gradc[N]);
                udW = 0;
            }
            gradcf = stabilise(gradcf, kSmall);
            const double phict = 1 - 0.5 * gradf / gradcf;
            const double limiter = std::min(std::max(phict / s.k, 0.0), 1.0);
            w[e] = limiter * cdW + (1 - limiter) * udW;
        } else {
            double phif;
            if (flux[e] > 0)
                phif = phiP + (1 - cdW) * dot(d, gradc[P]);
            else
                phif = phiN - cdW * dot(d, gradc[N]);
            phif = std::min(phif, std::max(phiN, phiP));
            phif = std::max(phif, std::min(phiN, phiP));
            w[e] = (phif - phiN) / stabilise(phiP - phiN, kSmall);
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
    for (std::size_t e = static_cast<std::size_t>(m.nInternalEdges()); e < rot.size(); ++e)
        corr[e] = phi[e] * rot[e] - phi[e] * rot[e];
    a.addSu(edgeIntegrate(m, corr));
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

linalg::SolverPerformance solveOne(const FaMesh& m, const std::vector<double>& diag, const std::vector<double>& upper,
                                   const std::vector<double>& lower, std::vector<double>& x,
                                   const std::vector<double>& b, const linalg::SolverControls& controls,
                                   const std::string& name) {
    linalg::LduAddressing addr(m.nFaces(), std::vector<label>(m.owner.begin(), m.owner.begin() + m.nInternalEdges()),
                               m.neighbour);
    linalg::LduMatrix A(addr);
    auto put = [](Span<scalar> dst, const std::vector<double>& src) {
        std::vector<scalar> s(src.begin(), src.end());
        if (!s.empty()) mem::copyHostToBackend(dst.data(), s.data(), s.size() * sizeof(scalar));
    };
    put(A.diag(), diag);
    put(A.upper(), upper);
    if (lower != upper) put(A.lower(), lower);
    Array<scalar> xs(std::vector<scalar>(x.begin(), x.end()));
    Array<scalar> bs(std::vector<scalar>(b.begin(), b.end()));
    auto solver = linalg::makeSolver(controls);
    linalg::SolverPerformance perf = solver->solve(A, xs.span(), bs.cspan());
    perf.fieldName = name;
    const std::vector<scalar> xh = xs.toHost();
    for (std::size_t i = 0; i < x.size(); ++i) x[i] = static_cast<double>(xh[i]);
    return perf;
}

}  // namespace

template <>
std::vector<linalg::SolverPerformance> FaMatrix<double>::solve(const linalg::SolverControls& controls) {
    const FaMesh& m = *psi->mesh;
    const std::size_t ni = static_cast<std::size_t>(m.nInternalEdges());
    std::vector<double> d = diag;
    std::vector<double> b = source;
    for (std::size_t e = ni; e < static_cast<std::size_t>(m.nEdges()); ++e)
        d[static_cast<std::size_t>(m.owner[e])] += internalCoeffs[e - ni];
    for (std::size_t e = ni; e < static_cast<std::size_t>(m.nEdges()); ++e)
        b[static_cast<std::size_t>(m.owner[e])] += boundaryCoeffs[e - ni];
    std::vector<double> x = psi->internal;
    std::vector<linalg::SolverPerformance> perfs{solveOne(m, d, upper, lower, x, b, controls, psi->name)};
    psi->internal = x;
    psi->evaluate();
    return perfs;
}

template <>
std::vector<linalg::SolverPerformance> FaMatrix<P3>::solve(const linalg::SolverControls& controls) {
    const FaMesh& m = *psi->mesh;
    const std::size_t ni = static_cast<std::size_t>(m.nInternalEdges());
    std::vector<P3> src = source;
    for (std::size_t e = ni; e < static_cast<std::size_t>(m.nEdges()); ++e)
        src[static_cast<std::size_t>(m.owner[e])] += boundaryCoeffs[e - ni];
    std::vector<linalg::SolverPerformance> perfs;
    static const char* names[] = {"x", "y", "z"};
    for (std::size_t c = 0; c < 3; ++c) {
        std::vector<double> d = diag;
        for (std::size_t e = ni; e < static_cast<std::size_t>(m.nEdges()); ++e)
            d[static_cast<std::size_t>(m.owner[e])] += internalCoeffs[e - ni][c];
        std::vector<double> b(src.size()), x(src.size());
        for (std::size_t i = 0; i < src.size(); ++i) {
            b[i] = src[i][c];
            x[i] = psi->internal[i][c];
        }
        perfs.push_back(solveOne(m, d, upper, lower, x, b, controls, psi->name + names[c]));
        for (std::size_t i = 0; i < src.size(); ++i) psi->internal[i][c] = x[i];
    }
    psi->evaluate();
    return perfs;
}

}  // namespace vela::fa
