// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Coupled patches: cyclic ghost-cell geometry, periodic Poisson problems
// (convergence with the Krylov and GAMG solvers, so the interface entries go
// through DILU/DIC, Gauss-Seidel and agglomeration), gradients across the
// coupling, refusal of unsupported coupled types, and the halo hook of
// distributed matrices (a chain split in two halves gives the same products
// as the whole chain).
#include <cmath>
#include <memory>

#include "fv/fv_test_util.hpp"
#include "test_util.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/notices.hpp"
#include "vela/linalg/ldu_matrix.hpp"
#include "vela/linalg/preconditioners.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/models/ras.hpp"

using namespace vela;
using namespace vela::fv;
using vela::test::tol;

namespace {

// Box mesh with xMin/xMax coupled as a cyclic pair.
PolyMesh periodicBox(label nx, label ny, label nz) {
    PolyMesh m = makeBoxMesh(nx, ny, nz);
    for (Patch& p : m.patches) {
        if (p.name == "xMin" || p.name == "xMax") {
            p.type = "cyclic";
            p.coupling.neighbourPatch = p.name == "xMin" ? "xMax" : "xMin";
            p.coupling.transform = "translational";
        }
    }
    return m;
}

// Periodic in x (period 1), zero on the other boundaries.
scalar exact(const Vec3& x) {
    return std::sin(2 * test::pi * x.x) * std::sin(test::pi * x.y) * std::sin(test::pi * x.z) +
           std::cos(2 * test::pi * x.x) * std::sin(test::pi * x.y) * std::sin(test::pi * x.z) * 0.5;
}
scalar source(const Vec3& x) { return scalar(-(4 + 1 + 1) * test::pi * test::pi) * exact(x); }

std::vector<PatchFieldSpec<scalar>> specs(const test::Case& c) {
    std::vector<PatchFieldSpec<scalar>> s;
    for (const Patch& p : c.mesh->patches()) {  // fv numbering, like geo()
        PatchFieldSpec<scalar> ps;
        if (p.type == "cyclic") {
            ps.type = "cyclic";
        } else {
            ps.type = "fixedValue";
            for (label i = 0; i < p.size; ++i) ps.value.push_back(exact(c.geo().faceCentres[p.start + i]));
        }
        s.push_back(ps);
    }
    return s;
}

void testGeometry() {
    const label nx = 8, ny = 4, nz = 2;
    test::Case c(periodicBox(nx, ny, nz));
    const FvMesh& m = *c.mesh;
    CHECK(m.nGhosts() == 2 * ny * nz);
    const Couplings& cp = m.couplings();
    CHECK(!cp.weighted());
    CHECK(cp.transforms.empty());
    const FvMeshView v = m.view();
    // Cell centres including the ghosts (C of the view is backend memory).
    std::vector<Vec3> C(m.nCells() + m.nGhosts());
    mem::copyBackendToHost(C.data(), v.C, C.size() * sizeof(Vec3));
    const scalar h = scalar(1) / nx;
    for (label g = 0; g < cp.nGhosts; ++g) {
        CHECK_NEAR(cp.weight[g], 0.5, 1e-14);
        // xMin faces (first half of the ghosts) see the neighbour at -h,
        // xMax faces at +h.
        CHECK_NEAR(cp.delta[g].x, g < ny * nz ? -h : h, 1e-14);
        CHECK_NEAR(cp.delta[g].y, 0, 1e-14);
        const label o = c.poly.owner[cp.ghostFace[g]];
        CHECK_NEAR(C[o].x + cp.delta[g].x, C[m.nCells() + g].x, 1e-14);
        // One donor: the cell across the period.
        CHECK(cp.donorOffsets[g + 1] - cp.donorOffsets[g] == 1);
        const label d = cp.donorCells[cp.donorOffsets[g]];
        CHECK_NEAR(std::abs(C[d].x - C[o].x), 1 - h, 1e-12);
        CHECK_NEAR(C[d].y, C[o].y, 1e-14);
        CHECK_NEAR(C[d].z, C[o].z, 1e-14);
    }
    CHECK(v.nInternalFaces == m.nPolyInternalFaces() + cp.nGhosts);
}

double solvePeriodicPoisson(label n, const std::string& solver) {
    test::Case c(periodicBox(n, n, n));
    volScalarField phi(*c.ctx, "phi", std::vector<scalar>(c.mesh->nCells(), 0), specs(c));
    Array<scalar> f(test::cellValues<scalar>(c, source));
    linalg::SolverControls ctl;
    ctl.solver = solver;
    ctl.preconditioner = solver == "PCG" ? "GAMG" : "DIC";
    ctl.smoother = "GaussSeidel";
    ctl.tolerance = tol(1e-11, 1e-6);
    ctl.maxIter = 2000;
    auto eqn = fvm::laplacian(scalar(1), phi) == f;
    auto perf = eqn.solve(ctl);
    CHECK(perf.at(0).converged);
    return test::l2Error(c, phi.internalToHost(), test::cellValues<scalar>(c, exact));
}

void testPeriodicPoisson() {
    for (const char* s : {"PCG", "GAMG"}) {
        const double e1 = solvePeriodicPoisson(8, s), e2 = solvePeriodicPoisson(16, s);
        std::printf("periodic Poisson %-4s n=8 %.3e  n=16 %.3e  ratio %.2f\n", s, e1, e2, e1 / e2);
        CHECK(e1 / e2 > 3.5);
    }
}

// Gradient of a periodic field: cells next to the coupled faces are as
// accurate as interior cells.
void testGradientAcrossCyclic() {
    const label n = 16;
    test::Case c(periodicBox(n, 4, 4));
    auto f = [](const Vec3& x) { return std::sin(2 * test::pi * x.x); };
    std::vector<PatchFieldSpec<scalar>> s;
    for (const Patch& p : c.poly.patches) {
        PatchFieldSpec<scalar> ps;
        ps.type = p.type == "cyclic" ? "cyclic" : "zeroGradient";
        s.push_back(ps);
    }
    volScalarField phi(*c.ctx, "phi", test::cellValues<scalar>(c, f), s);
    const auto g = fvc::grad(phi).internalToHost();
    double errEdge = 0, errInner = 0;
    for (label i = 0; i < c.mesh->nCells(); ++i) {
        const Vec3& x = c.geo().cellCentres[i];
        const double e = std::abs(g[i].x - 2 * test::pi * std::cos(2 * test::pi * x.x));
        if (x.x < 1.0 / n || x.x > 1 - 1.0 / n) {
            errEdge = std::max(errEdge, e);
        } else {
            errInner = std::max(errInner, e);
        }
    }
    std::printf("grad across cyclic: max error next to coupled faces %.3e, inside %.3e\n", errEdge, errInner);
    CHECK(errEdge <= 1.01 * errInner);
}

void testRefusals() {
    for (const char* t : {"processor", "cyclicSlip"}) {
        PolyMesh m = makeBoxMesh(2, 2, 2);
        m.patches[0].type = t;
        bool refused = false;
        try {
            FvMesh fm(m);
        } catch (const io::UnsupportedError&) {
            refused = true;
        }
        CHECK(refused);
    }
    // A cyclicACMI without its neighbour and non-overlap patches is an error.
    {
        PolyMesh m = makeBoxMesh(2, 2, 2);
        m.patches[0].type = "cyclicACMI";
        bool threw = false;
        try {
            FvMesh fm(m);
        } catch (const std::exception&) {
            threw = true;
        }
        CHECK(threw);
    }
    // A cyclic whose neighbour does not exist is an error.
    PolyMesh m = periodicBox(2, 2, 2);
    m.patches[0].coupling.neighbourPatch = "nowhere";
    bool threw = false;
    try {
        FvMesh fm(m);
    } catch (const std::runtime_error&) {
        threw = true;
    }
    CHECK(threw);
}

// Quarter annulus about the x axis: x in [0, 1], radius in [0.5, 1], angle
// in [0, 90] degrees; the angle sides (zMin, zMax of the box) are a
// rotational cyclic pair.
PolyMesh sector(label nx, label nr, label nt) {
    PolyMesh m = makeBoxMesh(nx, nr, nt);
    for (Vec3& p : m.points) {
        const double r = 0.5 + 0.5 * p.y, t = 0.5 * test::pi * p.z;
        p = Vec3{p.x, scalar(r * std::cos(t)), scalar(r * std::sin(t))};
    }
    for (Patch& p : m.patches) {
        if (p.name == "zMin" || p.name == "zMax") {
            p.type = "cyclic";
            p.coupling.neighbourPatch = p.name == "zMin" ? "zMax" : "zMin";
            p.coupling.transform = "rotational";
            p.coupling.rotationAxis = Vec3{1, 0, 0};
            p.coupling.rotationCentre = Vec3{0, 0, 0};
        }
    }
    return m;
}

// Swirl about x: invariant under rotations about x, so across the
// rotational coupling the ghosts must hold the field at their own centres.
Vec3 swirl(const Vec3& x) {
    const scalar h = scalar(std::sin(test::pi * x.x));
    return Vec3{0, -x.z * h, x.y * h};
}

std::vector<PatchFieldSpec<Vec3>> swirlSpecs(const test::Case& c) {
    std::vector<PatchFieldSpec<Vec3>> s;
    for (const Patch& p : c.mesh->patches()) {
        PatchFieldSpec<Vec3> ps;
        if (p.type == "cyclic") {
            ps.type = "cyclic";
        } else {
            ps.type = "fixedValue";
            for (label i = 0; i < p.size; ++i) ps.value.push_back(swirl(c.geo().faceCentres[p.start + i]));
        }
        s.push_back(ps);
    }
    return s;
}

void testRotationalGhosts() {
    test::Case c(sector(4, 4, 6));
    const FvMesh& m = *c.mesh;
    CHECK(m.couplings().transforms.size() == 2);
    volVectorField U(*c.ctx, "U", test::cellValues<Vec3>(c, swirl), swirlSpecs(c));
    U.updateGhosts();
    const auto all = U.internal().toHost();
    std::vector<Vec3> C(m.nCells() + m.nGhosts());
    mem::copyBackendToHost(C.data(), m.view().C, C.size() * sizeof(Vec3));
    double err = 0;
    for (label g = 0; g < m.nGhosts(); ++g) {
        const Vec3 e = swirl(C[m.nCells() + g]);
        const Vec3 d = all[m.nCells() + g] - e;
        err = std::max(err, double(mag(d)));
    }
    std::printf("rotational cyclic: max ghost error %.3e\n", err);
    CHECK(err < tol(1e-12, 1e-5));
}

// Vector Poisson problem through the rotational coupling: the components
// are coupled across it, so this checks the segregated treatment converges
// to the coupled solution at second order.
double solveSwirlPoisson(label n) {
    test::Case c(sector(n, n, n));
    volVectorField U(*c.ctx, "U", std::vector<Vec3>(c.mesh->nCells(), Vec3{0, 0, 0}), swirlSpecs(c));
    std::vector<Vec3> f;
    for (const Vec3& x : c.geo().cellCentres) f.push_back(scalar(-test::pi * test::pi) * swirl(x));
    Array<Vec3> F(f);
    linalg::SolverControls ctl;
    ctl.solver = "PBiCGStab";
    ctl.preconditioner = "DILU";
    ctl.tolerance = tol(1e-12, 1e-6);
    ctl.maxIter = 2000;
    // The cross terms of the rotation are explicit: iterate like an outer
    // loop until the solution stops changing.
    for (int it = 0; it < 60; ++it) {
        auto eqn = fvm::laplacian(scalar(1), U) == F;
        eqn.solve(ctl);
    }
    const auto u = U.internalToHost();
    double e = 0, vol = 0;
    for (label i = 0; i < c.mesh->nCells(); ++i) {
        const double V = c.geo().cellVolumes[i];
        e += V * magSqr(u[i] - swirl(c.geo().cellCentres[i]));
        vol += V;
    }
    return std::sqrt(e / vol);
}

void testRotationalPoisson() {
    const double e1 = solveSwirlPoisson(6), e2 = solveSwirlPoisson(12);
    std::printf("rotational vector Poisson: n=6 %.3e  n=12 %.3e  ratio %.2f\n", e1, e2, e1 / e2);
    CHECK(e1 / e2 > 3.0);
}

// meshWave wall distance crosses the cyclic: the only wall is the first
// yMin face, so cells near x = 1 are closest to its periodic image.
void testWallDistanceAcrossCyclic() {
    const label nx = 8, ny = 4;
    PolyMesh m = periodicBox(nx, ny, 1);
    for (Patch& p : m.patches)
        if (p.name == "zMin" || p.name == "zMax") p.type = "empty";
    for (std::size_t i = 0; i < m.patches.size(); ++i) {
        if (m.patches[i].name != "yMin") continue;
        Patch rest = m.patches[i];
        rest.name = "yMinRest";
        rest.start += 1;
        rest.size -= 1;
        m.patches[i].type = "wall";
        m.patches[i].size = 1;
        m.patches.insert(m.patches.begin() + static_cast<long>(i) + 1, rest);
        break;
    }
    const MeshGeometry g = computeGeometry(m);
    const Couplings cp = buildCouplings(m, g);
    const scalar x0 = scalar(0.5) / nx;
    for (bool coupled : {true, false}) {
        const models::WallDistance d = models::meshWaveWallDistance(m, g, false, coupled ? &cp : nullptr);
        double maxErr = 0;
        for (label c = 0; c < m.nCells; ++c) {
            const Vec3& x = g.cellCentres[c];
            const scalar dx = std::min(std::abs(x.x - x0), std::abs(x.x - x0 - 1));
            maxErr = std::max(maxErr, double(std::abs(d.cells[c] - std::sqrt(dx * dx + x.y * x.y))));
        }
        if (coupled) {
            CHECK(maxErr < 1e-12);
        } else {
            CHECK(maxErr > 0.1);  // control: without the coupling the image is missed
        }
    }
}

// --- Halo hook ----------------------------------------------------------

// 1D chain of n cells (cells offset.. of the whole chain): -1 off the
// diagonal (interface coefficients included), diagonal 2 + 0.1 c.
// Periodic box with cyclicAMI on xMin/xMax, where the points of the x = 0
// plane are moved in y (and z) so the xMin faces no longer match the xMax
// faces: each ghost interpolates from several donors.
PolyMesh amiBox(label n) {
    PolyMesh m = makeBoxMesh(n, n, n);
    for (Vec3& x : m.points) {
        if (std::abs(x.x) < 1e-12) {
            x.y += scalar(0.3) / n * std::sin(test::pi * x.y) * std::sin(test::pi * x.z) * (1 + x.z);
            x.z += scalar(0.2) / n * std::sin(test::pi * x.z) * std::sin(test::pi * x.y);
        }
    }
    for (Patch& p : m.patches) {
        if (p.name == "xMin" || p.name == "xMax") {
            p.type = "cyclicAMI";
            p.coupling.neighbourPatch = p.name == "xMin" ? "xMax" : "xMin";
            p.coupling.transform = "translational";
            p.coupling.separation = {p.name == "xMin" ? scalar(-1) : scalar(1), 0, 0};
        }
    }
    return m;
}

// Overlap weights: conformal (each ghost's weights sum to 1), and the
// donors of a face are the cells whose faces it overlaps.
void testAmiWeights() {
    const label n = 6;
    test::Case c(amiBox(n));
    const Couplings& cp = c.mesh->couplings();
    CHECK(cp.nGhosts == 2 * n * n);
    CHECK(cp.weighted());
    label multi = 0;
    for (label g = 0; g < cp.nGhosts; ++g) {
        scalar sum = 0;
        for (label k = cp.donorOffsets[g]; k < cp.donorOffsets[g + 1]; ++k) {
            CHECK(cp.donorWeights[k] > 0);
            sum += cp.donorWeights[k];
        }
        CHECK_NEAR(sum, 1, tol(1e-12, 1e-6));
        if (cp.donorOffsets[g + 1] - cp.donorOffsets[g] > 1) ++multi;
        CHECK(cp.weight[g] > 0.3 && cp.weight[g] < 0.7);
    }
    CHECK(multi > cp.nGhosts / 2);
}

// Wall distance across a cyclicAMI: one wall face on yMin next to xMin; the
// cells near xMax find it through the AMI (its periodic image at x + 1).
void testWallDistanceAcrossAmi() {
    const label n = 6;
    PolyMesh m = amiBox(n);
    Vec3 wall{};
    for (std::size_t i = 0; i < m.patches.size(); ++i) {
        if (m.patches[i].name != "yMin") continue;
        Patch rest = m.patches[i];
        rest.name = "yMinRest";
        rest.start += 1;
        rest.size -= 1;
        m.patches[i].type = "wall";
        m.patches[i].size = 1;
        m.patches.insert(m.patches.begin() + static_cast<long>(i) + 1, rest);
        break;
    }
    const MeshGeometry g = computeGeometry(m);
    for (const Patch& p : m.patches)
        if (p.type == "wall") wall = g.faceCentres[p.start];
    CHECK(wall.x < scalar(0.5));
    const Couplings cp = buildCouplings(m, g);
    for (bool coupled : {true, false}) {
        const models::WallDistance d = models::meshWaveWallDistance(m, g, false, coupled ? &cp : nullptr);
        double maxErr = 0;
        for (label c = 0; c < m.nCells; ++c) {
            const Vec3& x = g.cellCentres[c];
            const scalar exact = std::min(mag(x - wall), mag(x - (wall + Vec3{1, 0, 0})));
            maxErr = std::max(maxErr, double(std::abs(d.cells[c] - exact)));
        }
        if (coupled) {
            CHECK(maxErr < tol(1e-12, 1e-5));
        } else {
            CHECK(maxErr > 0.1);  // control: without the coupling the image is missed
        }
    }
}

// Periodic Poisson across the non-matching faces converges with the mesh.
double solveAmiPoisson(label n) {
    test::Case c(amiBox(n));
    std::vector<PatchFieldSpec<scalar>> s;
    for (const Patch& p : c.mesh->patches()) {
        PatchFieldSpec<scalar> ps;
        if (p.type == "cyclicAMI") {
            ps.type = "cyclicAMI";
        } else {
            ps.type = "fixedValue";
            for (label i = 0; i < p.size; ++i) ps.value.push_back(exact(c.geo().faceCentres[p.start + i]));
        }
        s.push_back(ps);
    }
    volScalarField phi(*c.ctx, "phi", std::vector<scalar>(c.mesh->nCells(), 0), s);
    Array<scalar> f(test::cellValues<scalar>(c, source));
    linalg::SolverControls ctl;
    ctl.solver = "GAMG";
    ctl.smoother = "GaussSeidel";
    ctl.tolerance = 1e-11;
    ctl.maxIter = 2000;
    auto eqn = fvm::laplacian(scalar(1), phi) == f;
    CHECK(eqn.solve(ctl).at(0).converged);
    return test::l2Error(c, phi.internalToHost(), test::cellValues<scalar>(c, exact));
}

void testAmiPoisson() {
    const double e1 = solveAmiPoisson(8), e2 = solveAmiPoisson(16);
    std::printf("AMI periodic Poisson n=8 %.3e  n=16 %.3e  ratio %.2f\n", e1, e2, e1 / e2);
    CHECK(e1 < 0.05);
    CHECK(e1 / e2 > 1.8);
}

linalg::LduMatrix chain(const linalg::LduAddressing& addr, label n, label offset) {
    linalg::LduMatrix A(addr);
    std::vector<scalar> d(n), u(addr.nCoeffs(), -1);
    for (label c = 0; c < n; ++c) d[c] = 2 + scalar(0.1) * (c + offset);
    mem::copyHostToBackend(A.diag().data(), d.data(), n * sizeof(scalar));
    mem::copyHostToBackend(A.upper().data(), u.data(), u.size() * sizeof(scalar));
    return A;
}

// Halo of one half: the other half's cell next to the split.
class CopyExchange : public linalg::HaloExchange {
public:
    explicit CopyExchange(const scalar** other, label cell) : other_(other), cell_(cell) {}
    void update(const scalar*, scalar* halo) const override {
        mem::copyBackendToBackend(halo, *other_ + cell_, sizeof(scalar));
    }

private:
    const scalar** other_;
    label cell_;
};

void testHalo() {
    const label n = 10, h = 5;
    // Whole chain.
    std::vector<label> lo, up;
    for (label c = 0; c + 1 < n; ++c) {
        lo.push_back(c);
        up.push_back(c + 1);
    }
    linalg::LduAddressing full(n, lo, up);
    linalg::LduMatrix A = chain(full, n, 0);

    // Two halves; the split face becomes an interface entry to halo column h
    // (slot 0) in each half.
    std::vector<label> lh, uh;
    for (label c = 0; c + 1 < h; ++c) {
        lh.push_back(c);
        uh.push_back(c + 1);
    }
    linalg::InterfaceAddressing ia;
    ia.nCoeffs = 1;
    ia.coeff = {0};
    ia.row = {h - 1};  // left half: last cell
    ia.col = {h};
    linalg::InterfaceAddressing ib = ia;
    ib.row = {0};  // right half: first cell
    linalg::LduAddressing left(h, lh, uh, ia), right(h, lh, uh, ib);
    CHECK(left.nHalo() == 1);
    linalg::LduMatrix AL = chain(left, h, 0), AR = chain(right, h, h);

    std::vector<scalar> xh(n);
    for (label c = 0; c < n; ++c) xh[c] = std::sin(scalar(0.7) * c) + scalar(0.1) * c;
    Array<scalar> x(xh), y(n), xl(std::vector<scalar>(xh.begin(), xh.begin() + h)),
        xr(std::vector<scalar>(xh.begin() + h, xh.end())), yl(h), yr(h);
    const scalar* pl = xl.data();
    const scalar* pr = xr.data();
    // Without an exchange the halo cannot be filled.
    bool threw = false;
    try {
        AL.Amul(yl.span(), xl.cspan());
    } catch (const std::logic_error&) {
        threw = true;
    }
    CHECK(threw);
    left.setHaloExchange(std::make_shared<CopyExchange>(&pr, 0));
    right.setHaloExchange(std::make_shared<CopyExchange>(&pl, h - 1));

    A.Amul(y.span(), x.cspan());
    AL.Amul(yl.span(), xl.cspan());
    AR.Amul(yr.span(), xr.cspan());
    auto Y = y.toHost(), YL = yl.toHost(), YR = yr.toHost();
    for (label c = 0; c < h; ++c) {
        CHECK_NEAR(YL[c], Y[c], 1e-14);
        CHECK_NEAR(YR[c], Y[h + c], 1e-14);
    }

    // Residual, and a Jacobi sweep (halo values from the start of the sweep).
    Array<scalar> b(std::vector<scalar>(n, 1)), bl(std::vector<scalar>(h, 1)), br(std::vector<scalar>(h, 1));
    A.residual(y.span(), x.cspan(), b.cspan());
    AL.residual(yl.span(), xl.cspan(), bl.cspan());
    AR.residual(yr.span(), xr.cspan(), br.cspan());
    Y = y.toHost();
    YL = yl.toHost();
    YR = yr.toHost();
    for (label c = 0; c < h; ++c) {
        CHECK_NEAR(YL[c], Y[c], 1e-14);
        CHECK_NEAR(YR[c], Y[h + c], 1e-14);
    }
    Array<scalar> t(n), tl(h), tr(h);
    // Both halves sweep from the same state: exchange before either moves.
    Array<scalar> xl0 = xl.clone(), xr0 = xr.clone();
    pl = xl0.data();
    pr = xr0.data();
    linalg::jacobiSweep(A, x.span(), b.cspan(), scalar(0.8), t.span());
    linalg::jacobiSweep(AL, xl.span(), bl.cspan(), scalar(0.8), tl.span());
    linalg::jacobiSweep(AR, xr.span(), br.cspan(), scalar(0.8), tr.span());
    auto X = x.toHost(), XL = xl.toHost(), XR = xr.toHost();
    for (label c = 0; c < h; ++c) {
        CHECK_NEAR(XL[c], X[c], 1e-14);
        CHECK_NEAR(XR[c], X[h + c], 1e-14);
    }
}

// An internal field set with internal().assign() of the owned cells only
// (as some function objects did) gets its ghost slots back on the next
// ghost fill: the fill used to write past the array.
void testOwnedOnlyAssignKeepsGhosts() {
    const label n = 8;
    test::Case c(periodicBox(n, 2, 2));
    std::vector<PatchFieldSpec<scalar>> s;
    for (const Patch& p : c.poly.patches) {
        PatchFieldSpec<scalar> ps;
        ps.type = p.type == "cyclic" ? "cyclic" : "zeroGradient";
        s.push_back(ps);
    }
    volScalarField f(*c.ctx, "f", std::vector<scalar>(c.mesh->nCells(), 0), s);
    CHECK(c.ctx->nGhosts() > 0);
    std::vector<scalar> owned(static_cast<std::size_t>(c.mesh->nCells()));
    for (std::size_t i = 0; i < owned.size(); ++i) owned[i] = scalar(i);
    f.internal().assign(owned);
    f.updateGhosts();
    CHECK(f.internal().size() == c.ctx->nCellsWithGhosts());
    const std::vector<scalar> h = f.internal().toHost();
    for (std::size_t i = 0; i < owned.size(); ++i) CHECK(h[i] == owned[i]);
}

void run() {
    testOwnedOnlyAssignKeepsGhosts();
    testGeometry();
    testGradientAcrossCyclic();
    testRefusals();
    testRotationalGhosts();
    testAmiWeights();
    testWallDistanceAcrossCyclic();
    testWallDistanceAcrossAmi();
    testHalo();
    if (test::tol(1, 0) == 1) {  // double precision only
        testPeriodicPoisson();
        testRotationalPoisson();
        testAmiPoisson();
    }
}

}  // namespace

VELA_TEST_MAIN(run)
