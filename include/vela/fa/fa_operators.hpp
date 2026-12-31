// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Finite-area matrices (OpenFOAM v1912's faMatrix) and the implicit (fam)
// and explicit (fac) operators: Euler ddt, Gauss convection with linear
// interpolation, Gauss laplacian with corrected/uncorrected lnGrad, Gauss
// gradient, edge interpolation (vectors rotated through the edge frames),
// edge integration and divergence. Arithmetic follows v1912 operation for
// operation so results match OpenFOAM to round-off.
#pragma once

#include <cmath>
#include <string>
#include <vector>

#include "vela/fa/fa_fields.hpp"
#include "vela/linalg/solver.hpp"

namespace vela::fa {

template <class T>
struct FaMatrix {
    explicit FaMatrix(AreaField<T>& f)
        : psi(&f),
          diag(static_cast<std::size_t>(f.mesh->nFaces()), 0.0),
          upper(static_cast<std::size_t>(f.mesh->nInternalEdges()), 0.0),
          lower(static_cast<std::size_t>(f.mesh->nInternalEdges()), 0.0),
          source(static_cast<std::size_t>(f.mesh->nFaces()), zeroValue<T>()),
          internalCoeffs(static_cast<std::size_t>(f.mesh->nBoundaryEdges()), zeroValue<T>()),
          boundaryCoeffs(static_cast<std::size_t>(f.mesh->nBoundaryEdges()), zeroValue<T>()) {
        // faMatrix constructor: psi.boundaryFieldRef().updateCoeffs().
        f.updateCoeffs();
    }
    AreaField<T>* psi;
    std::vector<double> diag, upper, lower;
    std::vector<T> source;
    // Per boundary edge (edge index - nInternalEdges).
    std::vector<T> internalCoeffs, boundaryCoeffs;

    void negSumDiag() {
        const FaMesh& m = *psi->mesh;
        for (std::size_t e = 0; e < upper.size(); ++e) {
            diag[static_cast<std::size_t>(m.owner[e])] -= lower[e];
            diag[static_cast<std::size_t>(m.neighbour[e])] -= upper[e];
        }
    }
    FaMatrix& operator+=(const FaMatrix& b) {
        for (std::size_t i = 0; i < diag.size(); ++i) diag[i] += b.diag[i];
        for (std::size_t i = 0; i < upper.size(); ++i) upper[i] += b.upper[i];
        for (std::size_t i = 0; i < lower.size(); ++i) lower[i] += b.lower[i];
        for (std::size_t i = 0; i < source.size(); ++i) source[i] = source[i] + b.source[i];
        for (std::size_t i = 0; i < internalCoeffs.size(); ++i) {
            internalCoeffs[i] = internalCoeffs[i] + b.internalCoeffs[i];
            boundaryCoeffs[i] = boundaryCoeffs[i] + b.boundaryCoeffs[i];
        }
        return *this;
    }
    FaMatrix& operator-=(const FaMatrix& b) {
        for (std::size_t i = 0; i < diag.size(); ++i) diag[i] -= b.diag[i];
        for (std::size_t i = 0; i < upper.size(); ++i) upper[i] -= b.upper[i];
        for (std::size_t i = 0; i < lower.size(); ++i) lower[i] -= b.lower[i];
        for (std::size_t i = 0; i < source.size(); ++i) source[i] = source[i] - b.source[i];
        for (std::size_t i = 0; i < internalCoeffs.size(); ++i) {
            internalCoeffs[i] = internalCoeffs[i] - b.internalCoeffs[i];
            boundaryCoeffs[i] = boundaryCoeffs[i] - b.boundaryCoeffs[i];
        }
        return *this;
    }
    // fam += su (an area field): source -= S*su.
    void addSu(const std::vector<T>& su) {
        const FaMesh& m = *psi->mesh;
        for (std::size_t i = 0; i < source.size(); ++i) source[i] = source[i] - m.S[i] * su[i];
    }
    // fam == su: source += S*su.
    void addEqSu(const std::vector<T>& su) {
        const FaMesh& m = *psi->mesh;
        for (std::size_t i = 0; i < source.size(); ++i) source[i] = source[i] + m.S[i] * su[i];
    }
    // fam::Sp(sp, psi) added: diag += S*sp.
    void addSp(const std::vector<double>& sp) {
        const FaMesh& m = *psi->mesh;
        for (std::size_t i = 0; i < diag.size(); ++i) diag[i] += m.S[i] * sp[i];
    }
    // faMatrix::relax(alpha): diagonal dominance through the boundary
    // internal coefficients, then under-relaxation of the diagonal.
    void relax(double alpha) {
        if (alpha <= 0) return;
        const FaMesh& m = *psi->mesh;
        const std::size_t ni = upper.size();
        std::vector<double> D0 = diag;
        std::vector<double> sumOff(diag.size(), 0.0);
        for (std::size_t e = 0; e < ni; ++e) {
            sumOff[static_cast<std::size_t>(m.neighbour[e])] += std::fabs(lower[e]);
            sumOff[static_cast<std::size_t>(m.owner[e])] += std::fabs(upper[e]);
        }
        for (std::size_t p = 0; p < psi->bf.size(); ++p) {
            if (psi->bf[p].kind == BcKind::Empty) continue;
            if (psi->coupled(p)) {
                // Coupled: diagonal and off-diagonal contributions (first
                // component), the diagonal part removed again below.
                for (std::size_t i = 0; i < psi->bf[p].value.size(); ++i) {
                    const std::size_t e = psi->edgeOf(p, i);
                    const std::size_t c = static_cast<std::size_t>(m.owner[e]);
                    diag[c] += component(internalCoeffs[e - ni], 0);
                    sumOff[c] += std::fabs(component(boundaryCoeffs[e - ni], 0));
                }
                continue;
            }
            for (std::size_t i = 0; i < psi->bf[p].value.size(); ++i) {
                const std::size_t e = psi->edgeOf(p, i);
                const std::size_t c = static_cast<std::size_t>(m.owner[e]);
                T& ic = internalCoeffs[e - ni];
                const T ic0 = ic;
                ic = cmptMag(ic);
                sumOff[c] -= cmptMin(ic);
                ic = ic / alpha;
                source[c] = source[c] + cmptMultiply(ic - ic0, psi->internal[c]);
            }
        }
        for (std::size_t i = 0; i < diag.size(); ++i) {
            diag[i] = diag[i] > sumOff[i] ? diag[i] : sumOff[i];
            diag[i] /= alpha;
        }
        for (std::size_t p = 0; p < psi->bf.size(); ++p) {
            if (!psi->coupled(p)) continue;
            for (std::size_t i = 0; i < psi->bf[p].value.size(); ++i) {
                const std::size_t e = psi->edgeOf(p, i);
                diag[static_cast<std::size_t>(m.owner[e])] -= component(internalCoeffs[e - ni], 0);
            }
        }
        for (std::size_t i = 0; i < diag.size(); ++i) source[i] = source[i] + (diag[i] - D0[i]) * psi->internal[i];
    }
    // faMatrix::A(): (diag + cmptAv(internalCoeffs))/S.
    std::vector<double> A() const {
        const FaMesh& m = *psi->mesh;
        std::vector<double> d = diag;
        const std::size_t ni = upper.size();
        for (std::size_t e = ni; e < static_cast<std::size_t>(m.nEdges()); ++e)
            d[static_cast<std::size_t>(m.owner[e])] += cmptAv(internalCoeffs[e - ni]);
        for (std::size_t i = 0; i < d.size(); ++i) d[i] = d[i] / m.S[i];
        return d;
    }
    // faMatrix::H(): off-diagonal and source contributions, / S.
    std::vector<T> H() const {
        const FaMesh& m = *psi->mesh;
        const std::size_t ni = upper.size();
        const std::size_t ne = static_cast<std::size_t>(m.nEdges());
        std::vector<T> h(diag.size(), zeroValue<T>());
        for (int c = 0; c < nComponents<T>(); ++c) {
            std::vector<double> bd(diag.size(), 0.0);
            for (std::size_t e = ni; e < ne; ++e)
                bd[static_cast<std::size_t>(m.owner[e])] += component(internalCoeffs[e - ni], c);
            for (double& x : bd) x = -x;
            for (std::size_t e = ni; e < ne; ++e)
                bd[static_cast<std::size_t>(m.owner[e])] += cmptAv(internalCoeffs[e - ni]);
            for (std::size_t i = 0; i < h.size(); ++i) component(h[i], c) = bd[i] * component(psi->internal[i], c);
        }
        std::vector<T> lh(diag.size(), zeroValue<T>());
        for (std::size_t e = 0; e < ni; ++e) {
            const std::size_t l = static_cast<std::size_t>(m.owner[e]);
            const std::size_t u = static_cast<std::size_t>(m.neighbour[e]);
            lh[u] = lh[u] - lower[e] * psi->internal[l];
            lh[l] = lh[l] - upper[e] * psi->internal[u];
        }
        for (std::size_t i = 0; i < h.size(); ++i) h[i] = h[i] + (lh[i] + source[i]);
        // addBoundarySource: coupled patches times the neighbour values.
        for (std::size_t e = ni; e < ne; ++e) {
            const std::size_t c = static_cast<std::size_t>(m.owner[e]);
            h[c] = h[c] + (m.coupled(e) ? cmptMultiply(boundaryCoeffs[e - ni], psi->boundaryValue(e))
                                        : boundaryCoeffs[e - ni]);
        }
        for (std::size_t i = 0; i < h.size(); ++i) h[i] = h[i] / m.S[i];
        return h;
    }
    // operator&(faMatrix, psi): (A psi - b)/S with the boundary
    // coefficients (OpenFOAM's operation order).
    std::vector<T> residualPerArea() const {
        const FaMesh& m = *psi->mesh;
        const std::size_t ni = upper.size();
        const std::size_t ne = static_cast<std::size_t>(m.nEdges());
        std::vector<T> r(diag.size(), zeroValue<T>());
        for (int c = 0; c < nComponents<T>(); ++c) {
            std::vector<double> bd = diag;
            for (std::size_t e = ni; e < ne; ++e)
                bd[static_cast<std::size_t>(m.owner[e])] += component(internalCoeffs[e - ni], c);
            for (std::size_t i = 0; i < r.size(); ++i) component(r[i], c) = -bd[i] * component(psi->internal[i], c);
        }
        std::vector<T> lh(diag.size(), zeroValue<T>());
        for (std::size_t e = 0; e < ni; ++e) {
            const std::size_t l = static_cast<std::size_t>(m.owner[e]);
            const std::size_t u = static_cast<std::size_t>(m.neighbour[e]);
            lh[u] = lh[u] - lower[e] * psi->internal[l];
            lh[l] = lh[l] - upper[e] * psi->internal[u];
        }
        for (std::size_t i = 0; i < r.size(); ++i) r[i] = r[i] + (lh[i] + source[i]);
        for (std::size_t e = ni; e < ne; ++e) {
            const std::size_t c = static_cast<std::size_t>(m.owner[e]);
            r[c] = r[c] + (m.coupled(e) ? cmptMultiply(boundaryCoeffs[e - ni], psi->boundaryValue(e))
                                        : boundaryCoeffs[e - ni]);
        }
        for (std::size_t i = 0; i < r.size(); ++i) r[i] = r[i] / (-m.S[i]);
        return r;
    }
    // faMatrix::flux() (no face-flux correction): upper psi_N - lower psi_P
    // inside, internalCoeffs psi_P - boundaryCoeffs on the boundary.
    EdgeField<T> flux() const {
        const FaMesh& m = *psi->mesh;
        const std::size_t ni = upper.size();
        EdgeField<T> f(static_cast<std::size_t>(m.nEdges()), zeroValue<T>());
        for (std::size_t e = 0; e < ni; ++e)
            f[e] = upper[e] * psi->internal[static_cast<std::size_t>(m.neighbour[e])] -
                   lower[e] * psi->internal[static_cast<std::size_t>(m.owner[e])];
        for (std::size_t p = 0; p < psi->bf.size(); ++p) {
            if (psi->bf[p].kind == BcKind::Empty) continue;
            for (std::size_t i = 0; i < psi->bf[p].value.size(); ++i) {
                const std::size_t e = psi->edgeOf(p, i);
                f[e] = cmptMultiply(internalCoeffs[e - ni], psi->pif(p, i)) -
                       (psi->coupled(p) ? cmptMultiply(boundaryCoeffs[e - ni], psi->bf[p].value[i])
                                        : boundaryCoeffs[e - ni]);
            }
        }
        return f;
    }
    // Solves; psi is updated and its boundary conditions evaluated.
    std::vector<linalg::SolverPerformance> solve(const linalg::SolverControls& controls);
};

template <class T>
FaMatrix<T> operator+(FaMatrix<T> a, const FaMatrix<T>& b) {
    a += b;
    return a;
}
template <class T>
FaMatrix<T> operator-(FaMatrix<T> a, const FaMatrix<T>& b) {
    a -= b;
    return a;
}

// ---- explicit (fac) ----------------------------------------------------------

// edgeInterpolationScheme::interpolate with weights: scalars
// w P + (1-w) N, vectors rotated through the edge transformation tensors;
// boundary edges take the patch values.
template <class T>
EdgeField<T> interpolate(const AreaField<T>& f, const std::vector<double>& w) {
    const FaMesh& m = *f.mesh;
    EdgeField<T> r(static_cast<std::size_t>(m.nEdges()));
    for (std::size_t e = 0; e < static_cast<std::size_t>(m.nInternalEdges()); ++e) {
        const auto& tt = m.transforms[e];
        r[e] = transform(transposed(tt[0]),
                         w[e] * transform(tt[1], f.internal[static_cast<std::size_t>(m.owner[e])]) +
                             (1 - w[e]) * transform(tt[2], f.internal[static_cast<std::size_t>(m.neighbour[e])]));
    }
    for (std::size_t p = 0; p < f.bf.size(); ++p) {
        for (std::size_t i = 0; i < f.bf[p].value.size(); ++i) {
            const std::size_t e = f.edgeOf(p, i);
            if (f.coupled(p)) {
                // Coupled patches: the internal-edge formula with the
                // neighbour's value (processor patch values).
                const auto& tt = m.transforms[e];
                r[e] = transform(transposed(tt[0]), w[e] * transform(tt[1], f.pif(p, i)) +
                                                        (1 - w[e]) * transform(tt[2], f.bf[p].value[i]));
            } else {
                r[e] = f.bf[p].value[i];
            }
        }
    }
    return r;
}
template <class T>
EdgeField<T> interpolate(const AreaField<T>& f) {
    return interpolate(f, f.mesh->weights);
}

// fac::edgeIntegrate: sum over a face's edges (out of the owner), / S.
template <class T>
std::vector<T> edgeIntegrate(const FaMesh& m, const EdgeField<T>& s) {
    std::vector<T> r(static_cast<std::size_t>(m.nFaces()), zeroValue<T>());
    for (std::size_t e = 0; e < static_cast<std::size_t>(m.nInternalEdges()); ++e) {
        r[static_cast<std::size_t>(m.owner[e])] += s[e];
        r[static_cast<std::size_t>(m.neighbour[e])] -= s[e];
    }
    for (std::size_t e = static_cast<std::size_t>(m.nInternalEdges()); e < static_cast<std::size_t>(m.nEdges()); ++e)
        r[static_cast<std::size_t>(m.owner[e])] += s[e];
    for (std::size_t i = 0; i < r.size(); ++i) r[i] = r[i] / m.S[i];
    return r;
}
// fac::div of an edge field: edgeIntegrate, then projected on the surface
// (the projection leaves scalars alone).
inline std::vector<double> divEdge(const FaMesh& m, const EdgeField<double>& s) { return edgeIntegrate(m, s); }
std::vector<P3> divEdge(const FaMesh& m, const EdgeField<P3>& s);

// gaussGrad (Gauss linear) of a scalar field: the gradient with
// zeroGradient patches corrected to the patch normal gradient.
AreaField<P3> gaussGrad(const AreaField<double>& f);
// leastSquares (leastSquaresFaGrad) of a scalar field: per face the
// inverse of sum(d d/|d|^2) over its edges (OpenFOAM's failsafe inverse:
// a direction with no extent, the surface normal of a flat mesh, is left
// out), zeroGradient patches corrected to the patch normal gradient.
AreaField<P3> leastSquaresGrad(const AreaField<double>& f);
// The gradient scheme of lnGradCorr(<field>), the non-orthogonal correction.
enum class CorrGrad { gaussLinear, leastSquares };
// correctedLnGrad::correction: corrVecs & interpolate(grad f).
EdgeField<double> lnGradCorrection(const AreaField<double>& f, CorrGrad g = CorrGrad::gaussLinear);

// fac::grad (Gauss linear) of a scalar field: the Gauss gradient projected
// onto the surface (internal values; the boundary is zeroGradient).
std::vector<P3> facGrad(const AreaField<double>& f);
// fac::lnGrad with the corrected (or uncorrected) scheme, on every edge.
EdgeField<double> lnGrad(const AreaField<double>& f, bool corrected, CorrGrad g = CorrGrad::gaussLinear);
// fac::laplacian(f) (Gauss linear [un]corrected): internal values.
std::vector<double> facLaplacian(const AreaField<double>& f, bool corrected, CorrGrad g = CorrGrad::gaussLinear);
// lnGrad and laplacian with a limited scheme (limitedLnGrad): the
// non-orthogonal correction scaled by min(coeff |uncorrected| /
// ((1 - coeff) |correction| + SMALL), 1); coeff 1 is corrected, 0
// uncorrected.
EdgeField<double> lnGradLimited(const AreaField<double>& f, double coeff);
std::vector<double> facLaplacianLimited(const AreaField<double>& f, double coeff);
// The limit coefficient of an lnGrad scheme: corrected 1, uncorrected 0,
// "limited [corrected] <coeff>". -1 when the text is none of these.
double lnGradLimitCoeff(const std::string& scheme);
// fac::average(f) = average(linearEdgeInterpolate(f)): internal values.
std::vector<double> facAverage(const AreaField<double>& f);

// Convection interpolation schemes of finiteArea (div terms): linear,
// upwind and the NVD schemes Gamma k and linearUpwind.
struct ConvectionScheme {
    enum class Kind { Linear, Upwind, Gamma, LinearUpwind } kind = Kind::Linear;
    double k = 0;  // Gamma: max(k/2, SMALL)
};
// Parses "Gauss <scheme ...>"; refuses (io::refuse) other schemes.
ConvectionScheme parseConvectionScheme(const std::string& text, const std::string& term, const char* app);
// The scheme's interpolation weights for psi transported by `flux` (NVD
// schemes limit on psi, or on magSqr(psi) for vectors).
std::vector<double> convectionWeights(const ConvectionScheme& s, const EdgeField<double>& flux,
                                      const AreaField<double>& psi);
std::vector<double> convectionWeights(const ConvectionScheme& s, const EdgeField<double>& flux,
                                      const AreaField<P3>& psi);

// ---- implicit (fam) ----------------------------------------------------------

// Euler fam::ddt(psi): diag S/dt, source S/dt psi.oldTime.
template <class T>
FaMatrix<T> famDdtEuler(AreaField<T>& psi, double deltaT) {
    FaMatrix<T> a(psi);
    const FaMesh& m = *psi.mesh;
    const double rDeltaT = 1.0 / deltaT;
    for (std::size_t i = 0; i < a.diag.size(); ++i) {
        a.diag[i] = rDeltaT * m.S[i];
        a.source[i] = rDeltaT * psi.oldInternal[i] * m.S[i];
    }
    return a;
}

// Euler fam::ddt(rho, psi): diag S rho/dt, source S rho.oldTime psi.oldTime/dt.
template <class T>
FaMatrix<T> famDdtEuler(const std::vector<double>& rho, const std::vector<double>& rhoOld, AreaField<T>& psi,
                        double deltaT) {
    FaMatrix<T> a(psi);
    const FaMesh& m = *psi.mesh;
    const double rDeltaT = 1.0 / deltaT;
    for (std::size_t i = 0; i < a.diag.size(); ++i) {
        a.diag[i] = rDeltaT * rho[i] * m.S[i];
        a.source[i] = rDeltaT * rhoOld[i] * psi.oldInternal[i] * m.S[i];
    }
    return a;
}

// Gauss convection with interpolation weights `w` (linear: mesh weights).
template <class T>
FaMatrix<T> famDiv(const EdgeField<double>& phi, AreaField<T>& psi, const std::vector<double>& w) {
    FaMatrix<T> a(psi);
    const FaMesh& m = *psi.mesh;
    for (std::size_t e = 0; e < a.upper.size(); ++e) {
        a.lower[e] = -w[e] * phi[e];
        a.upper[e] = a.lower[e] + phi[e];
    }
    a.negSumDiag();
    const std::size_t ni = static_cast<std::size_t>(m.nInternalEdges());
    for (std::size_t p = 0; p < psi.bf.size(); ++p) {
        if (psi.bf[p].kind == BcKind::Empty) continue;
        if (psi.coupled(p)) {
            // coupledFaPatchField value coefficients with the scheme's weights.
            for (std::size_t i = 0; i < psi.bf[p].value.size(); ++i) {
                const std::size_t e = psi.edgeOf(p, i);
                a.internalCoeffs[e - ni] = phi[e] * (unitValue<T>() * w[e]);
                a.boundaryCoeffs[e - ni] = -phi[e] * (unitValue<T>() * (1.0 - w[e]));
            }
            continue;
        }
        const std::vector<T> vic = psi.valueInternalCoeffs(p);
        const std::vector<T> vbc = psi.valueBoundaryCoeffs(p);
        for (std::size_t i = 0; i < vic.size(); ++i) {
            const std::size_t e = psi.edgeOf(p, i);
            a.internalCoeffs[e - ni] = phi[e] * vic[i];
            a.boundaryCoeffs[e - ni] = -phi[e] * vbc[i];
        }
    }
    // fam += edgeIntegrate(flux - phi*euclidianInterpolate): zero for
    // scalars, the frame rotation's correction for vectors; for vectors
    // also fam::div's removal of the explicit divergence's normal part.
    addConvectionCorrection(a, phi, psi, w);
    // Vectors: the normal part of the explicit divergence is taken off.
    addNormalConvection(a, phi, psi, w);
    return a;
}
void addConvectionCorrection(FaMatrix<double>& a, const EdgeField<double>& phi, AreaField<double>& psi,
                             const std::vector<double>& w);
void addConvectionCorrection(FaMatrix<P3>& a, const EdgeField<double>& phi, AreaField<P3>& psi,
                             const std::vector<double>& w);
// fam::div's normal-divergence removal (vectors; nothing for scalars).
void addNormalConvection(FaMatrix<double>& a, const EdgeField<double>& phi, AreaField<double>& psi,
                         const std::vector<double>& w);
void addNormalConvection(FaMatrix<P3>& a, const EdgeField<double>& phi, AreaField<P3>& psi,
                         const std::vector<double>& w);

// Gauss laplacian of a scalar field with edge diffusivity `gamma`
// (nEdges values), corrected for non-orthogonality when `corrected` and
// the mesh is not orthogonal.
FaMatrix<double> famLaplacian(const EdgeField<double>& gamma, AreaField<double>& psi, bool corrected);
// Gauss laplacian of a vector field with a limited lnGrad scheme (v2412
// gaussLaplacianScheme<vector>): the uncorrected matrix per component, and
// the non-orthogonal correction of each component (limitedLnGrad: scaled by
// min(coeff |orthogonal lnGrad| / ((1 - coeff) |correction| + SMALL), 1)
// with vector magnitudes) taken off the source through fac::div.
FaMatrix<P3> famLaplacianLimited(const EdgeField<double>& gamma, AreaField<P3>& psi, double coeff);

}  // namespace vela::fa
