// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Two-phase VOF solver (interFoam):
//  * fvc::reconstruct recovers a uniform vector from its face fluxes, with
//    the empty direction of a 2D mesh left at zero;
//  * a still, flat water layer stays still (gravity and pressure balance
//    in the p_rgh face fluxes), p is hydrostatic;
//  * a column of water collapsing in a closed tank (MULESCorr, interface
//    compression, surface tension): the phase volume is conserved, alpha
//    stays in [0, 1], and the run is repeatable bit for bit while a one-ULP
//    change of the water viscosity changes the bits (determinism gate).
// Field accuracy against OpenFOAM is checked by
// tests/multiphase/openfoam_validation.sh.
#include <algorithm>
#include <cmath>
#include <cstring>
#include <sstream>

#include "solver_test_util.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/solvers/inter.hpp"

using namespace vela;
using vela::test::header;
using vela::test::TempDir;
using vela::test::writeMesh;
using vela::test::writeText;

namespace {

void testReconstruct() {
    const PolyMesh pm = makeBoxMesh(5, 4, 1, {1, 2, 0.1});
    PolyMesh m = pm;
    m.patches.back().type = "empty";
    m.patches[m.patches.size() - 2].type = "empty";
    FvMesh fm(m);
    fv::FvContext ctx(fm);
    const Vec3 u{1.5, -0.25, 0};
    fv::volVectorField U(ctx, "U", u, "zeroGradient");
    const auto phi = fv::fvc::flux(U);
    const auto r = fv::fvc::reconstruct(phi);
    for (const Vec3& x : r.internalToHost()) {
        CHECK(std::abs(x.x - u.x) < vela::test::tol(1e-12, 1e-5));
        CHECK(std::abs(x.y - u.y) < vela::test::tol(1e-12, 1e-5));
        CHECK(std::abs(x.z) < vela::test::tol(1e-12, 1e-5));
    }
}

std::string num(double x) {
    char b[64];
    std::snprintf(b, sizeof(b), "%.17g", x);
    return b;
}

// 2D tank, nx x ny cells of size 0.584 x 0.584 (the damBreak tank), water
// below `level` and, with `column`, only left of `columnWidth`.
void writeTank(const std::string& c, bool open, double level, double columnWidth, double nuWater, double endTime) {
    const label n = 24;
    writeMesh(c, n, n, {0.584, 0.584, 0.0146},
              {{"walls", "wall"},
               {"walls", "wall"},
               {"walls", "wall"},
               {open ? "atmosphere" : "walls", open ? "patch" : "wall"},
               {"frontAndBack", "empty"},
               {"frontAndBack", "empty"}});
    writeText(c + "/system/controlDict", header("dictionary", "system", "controlDict") +
                                             "application interFoam;\nstartFrom startTime;\nstartTime 0;\n"
                                             "stopAt endTime;\nendTime " +
                                             num(endTime) +
                                             ";\ndeltaT 0.002;\nwriteControl timeStep;\nwriteInterval 1000;\n"
                                             "adjustTimeStep no;\nmaxCo 1;\nmaxAlphaCo 1;\n");
    writeText(c + "/system/fvSchemes",
              header("dictionary", "system", "fvSchemes") +
                  "ddtSchemes { default Euler; }\ngradSchemes { default Gauss linear; }\n"
                  "divSchemes { div(rhoPhi,U) Gauss linearUpwind grad(U); div(phi,alpha) Gauss vanLeer; "
                  "div(phirb,alpha) Gauss linear; div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear; }\n"
                  "laplacianSchemes { default Gauss linear corrected; }\n"
                  "interpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n");
    // alpha stays bounded only as far as the implicit (MULESCorr) predictor
    // and the flux are converged: a tolerance of 1e-6 leaves alpha up to
    // ~6e-4 above 1, so single precision also solves to 1e-8.
    const std::string tol = vela::test::tol(1, 0) == 1 ? "1e-12" : "1e-8";
    writeText(c + "/system/fvSolution",
              header("dictionary", "system", "fvSolution") +
                  "solvers\n{\n"
                  "    \"alpha.water.*\" { nAlphaCorr 2; nAlphaSubCycles 1; cAlpha 1; MULESCorr yes; "
                  "nLimiterIter 5; solver smoothSolver; smoother symGaussSeidel; tolerance " +
                  tol +
                  "; relTol 0; }\n"
                  "    \"pcorr.*\" { solver PCG; preconditioner DIC; tolerance " +
                  tol +
                  "; relTol 0; }\n"
                  "    p_rgh { solver PCG; preconditioner DIC; tolerance " +
                  tol +
                  "; relTol 0; }\n"
                  "    p_rghFinal { $p_rgh; relTol 0; }\n"
                  "    U { solver smoothSolver; smoother symGaussSeidel; tolerance " +
                  tol +
                  "; relTol 0; }\n}\n"
                  "PIMPLE { momentumPredictor no; nOuterCorrectors 1; nCorrectors 3; nNonOrthogonalCorrectors 0; " +
                  (open ? std::string() : std::string("pRefCell 0; pRefValue 0; ")) +
                  "}\n"
                  "relaxationFactors { equations { \".*\" 1; } }\n");
    writeText(c + "/constant/transportProperties", header("dictionary", "constant", "transportProperties") +
                                                       "phases (water air);\nwater { transportModel Newtonian; nu " +
                                                       num(nuWater) +
                                                       "; rho 1000; }\n"
                                                       "air { transportModel Newtonian; nu 1.48e-05; rho 1; }\n"
                                                       "sigma 0.07;\n");
    writeText(c + "/constant/g", header("uniformDimensionedVectorField", "constant", "g") +
                                     "dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n");
    writeText(c + "/constant/turbulenceProperties",
              header("dictionary", "constant", "turbulenceProperties") + "simulationType laminar;\n");
    const std::string top = open ? "atmosphere" : "walls";
    writeText(c + "/0/U",
              header("volVectorField", "0", "U") +
                  "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n"
                  "    walls { type noSlip; }\n" +
                  (open ? "    atmosphere { type pressureInletOutletVelocity; value uniform (0 0 0); }\n" : "") +
                  "    frontAndBack { type empty; }\n}\n");
    writeText(c + "/0/p_rgh", header("volScalarField", "0", "p_rgh") +
                                  "dimensions [1 -1 -2 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n"
                                  "    walls { type fixedFluxPressure; value uniform 0; }\n" +
                                  (open ? "    atmosphere { type totalPressure; p0 uniform 0; }\n" : "") +
                                  "    frontAndBack { type empty; }\n}\n");
    // alpha: 1 below the level (and left of the column width).
    std::string vals;
    const double h = 0.584 / n;
    for (label j = 0; j < n; ++j)
        for (label i = 0; i < n; ++i) {
            const double x = (i + 0.5) * h, y = (j + 0.5) * h;
            vals += (y < level && x < columnWidth) ? "1\n" : "0\n";
        }
    writeText(c + "/0/alpha.water",
              header("volScalarField", "0", "alpha.water") +
                  "dimensions [0 0 0 0 0 0 0];\ninternalField nonuniform List<scalar> " + std::to_string(n * n) +
                  "\n(\n" + vals + ")\n;\nboundaryField\n{\n    walls { type zeroGradient; }\n" +
                  (open ? "    atmosphere { type inletOutlet; inletValue uniform 0; value uniform 0; }\n" : "") +
                  "    frontAndBack { type empty; }\n}\n");
}

void testStillWater() {
    TempDir d("interStill");
    // The level lies on cell faces: a sharp, flat interface.
    writeTank(d.str(), true, 0.584 / 2, 1.0, 1e-6, 0.02);
    std::ostringstream log;
    solvers::InterSolver s(d.str(), log);
    CHECK(s.run() == 0);
    scalar umax = 0;
    for (const Vec3& u : s.U().internalToHost()) umax = std::max(umax, std::sqrt(dot(u, u)));
    CHECK(umax < vela::test::tol(1e-8, 1e-3));
    // Hydrostatic p. The atmosphere fixes p_rgh = 0, so p = rho_a g.h there
    // (ghRef = 0: p = -rho_a g H on top); at the bottom row
    // p = rho_w g (level - y) + rho_a g (H - level) - rho_a g H.
    const std::vector<scalar> p = s.pStatic().internalToHost();
    const double h = 0.584 / 24, y = 0.5 * h, level = 0.584 / 2;
    const double expect = 1000 * 9.81 * (level - y) + 9.81 * (0.584 - level) - 9.81 * 0.584;
    CHECK(std::abs(p[0] - expect) < vela::test::tol(1e-9, 1e-4) * expect);
}

struct Result {
    std::vector<scalar> alpha, p;
    std::vector<Vec3> U;
};

Result runColumn(const std::string& dir, double nuWater, scalar& v0, scalar& v1, scalar& amin, scalar& amax) {
    writeTank(dir, false, 0.3, 0.15, nuWater, 0.04);
    std::ostringstream log;
    solvers::InterSolver s(dir, log);
    v0 = s.phaseVolume();
    CHECK(s.run() == 0);
    v1 = s.phaseVolume();
    Result r{s.alpha1().internalToHost(), s.p().internalToHost(), s.U().internalToHost()};
    amin = *std::min_element(r.alpha.begin(), r.alpha.end());
    amax = *std::max_element(r.alpha.begin(), r.alpha.end());
    return r;
}

template <class T>
bool sameBits(const std::vector<T>& a, const std::vector<T>& b) {
    return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(T)) == 0);
}

void testCollapsingColumn() {
    TempDir d1("interColumn1"), d2("interColumn2"), d3("interColumn3");
    scalar v0, v1, amin, amax;
    const Result a = runColumn(d1.str(), 1e-6, v0, v1, amin, amax);
    // Conservation and boundedness (MULES).
    CHECK(std::abs(v1 - v0) < vela::test::tol(1e-10, 1e-5) * v0);
    CHECK(amin > -vela::test::tol(1e-9, 1e-4));
    CHECK(amax < 1 + vela::test::tol(1e-9, 1e-4));
    // The column has started to collapse.
    scalar umax = 0;
    for (const Vec3& u : a.U) umax = std::max(umax, std::sqrt(dot(u, u)));
    CHECK(umax > scalar(0.1));
    if (sizeof(scalar) != sizeof(double)) return;
    scalar w0, w1, bmin, bmax;
    const Result b = runColumn(d2.str(), 1e-6, w0, w1, bmin, bmax);
    CHECK(sameBits(a.alpha, b.alpha) && sameBits(a.p, b.p) && sameBits(a.U, b.U));
    const Result c = runColumn(d3.str(), std::nextafter(1e-6, 1.0), w0, w1, bmin, bmax);
    CHECK(!(sameBits(a.alpha, c.alpha) && sameBits(a.p, c.p) && sameBits(a.U, c.U)));
}

}  // namespace

static void run() {
    testReconstruct();
    testStillWater();
    testCollapsingColumn();
}

VELA_TEST_MAIN(run)
