// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fa/fa_operators.hpp"

#include <string>

#include "vela/core/memory.hpp"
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
