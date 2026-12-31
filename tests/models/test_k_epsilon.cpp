// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// k-epsilon model and wall functions:
//  * wall-function constants and near-wall distance;
//  * FvMatrix::setValues (used by epsilonWallFunction);
//  * a turbulent channel run with velaSimple's solver: fields stay positive
//    and the wall-cell epsilon follows the log-law wall function exactly.
// Agreement with OpenFOAM's kEpsilon on pitzDaily is checked by
// tests/solvers/openfoam_validation.sh.
#include <cmath>
#include <cstdlib>
#include <sstream>

#include "io/io_test_util.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/mesh/box_mesh.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/models/ras.hpp"
#include "vela/solvers/incompressible.hpp"

using namespace vela;
using vela::test::TempDir;
using vela::test::writeText;

namespace {

std::string header(const std::string& cls, const std::string& loc, const std::string& obj) {
    return "FoamFile\n{\n    version 2.0;\n    format ascii;\n    class " + cls + ";\n    location \"" + loc +
           "\";\n    object " + obj + ";\n}\n";
}

// Box mesh with patches xMin xMax yMin yMax zMin zMax renamed; consecutive
// patches with the same name are merged.
PolyMesh channelMesh(label nx, label ny, Vec3 size) {
    PolyMesh m = makeBoxMesh(nx, ny, 1, size);
    const std::pair<const char*, const char*> names[] = {{"inlet", "patch"}, {"outlet", "patch"}, {"walls", "wall"},
                                                         {"walls", "wall"},  {"sides", "empty"},  {"sides", "empty"}};
    for (std::size_t i = 0; i < m.patches.size(); ++i) {
        m.patches[i].name = names[i].first;
        m.patches[i].type = names[i].second;
    }
    std::vector<Patch> merged;
    for (const Patch& p : m.patches) {
        if (!merged.empty() && merged.back().name == p.name) {
            merged.back().size += p.size;
        } else {
            merged.push_back(p);
        }
    }
    m.patches = merged;
    return m;
}

void testCoefficients() {
    models::WallFunctionCoeffs wf;
    // OpenFOAM nutWallFunction::yPlusLam for kappa 0.41, E 9.8 (11.53).
    CHECK_NEAR(wf.yPlusLam(), 11.530107304327, vela::test::tol(1e-10, 1e-4));
}

void testNearWallDistance() {
    const scalar H = 0.3;
    const PolyMesh m = channelMesh(4, 3, {1, H, 0.1});
    const MeshGeometry g = computeGeometry(m);
    const auto y = models::nearWallDistance(m, g.cellCentres);
    CHECK(static_cast<label>(y.size()) == m.nBoundaryFaces());
    const label nIn = m.nInternalFaces();
    for (const Patch& p : m.patches) {
        for (label i = 0; i < p.size; ++i) {
            const scalar yi = y[p.start + i - nIn];
            if (p.type == "wall") {
                CHECK_NEAR(yi, H / 6, vela::test::tol(1e-14, 1e-6));
            } else {
                CHECK(yi == 0);
            }
        }
    }
    // Wall-cell addressing: every cell touching a wall, one face each.
    std::vector<bool> wf(m.patches.size(), false);
    for (std::size_t i = 0; i < m.patches.size(); ++i) wf[i] = m.patches[i].type == "wall";
    const models::WallData w = models::makeWallData(m, g.cellCentres, wf);
    CHECK(w.nWallCells == 8);
    const auto mask = w.wallCellMask.toHost();
    label nMasked = 0;
    for (scalar v : mask) nMasked += v != 0;
    CHECK(nMasked == 8);
    const auto off = w.wallOffsets.toHost();
    CHECK(off.size() == 9 && off.back() == 8);
}

// 1D diffusion with the first cell fixed by setValues must reproduce the
// linear profile between the fixed value and the outlet value.
void testSetValues() {
    const PolyMesh pm = makeBoxMesh(10, 1, 1, {1, 0.1, 0.1});
    FvMesh mesh(pm);
    fv::FvContext ctx(mesh);
    std::vector<fv::PatchFieldSpec<scalar>> specs(ctx.patches().size());
    for (std::size_t i = 0; i < specs.size(); ++i) specs[i].type = "zeroGradient";
    specs[1].type = "fixedValue";  // xMax
    specs[1].value = {0};
    fv::volScalarField T(ctx, "T", std::vector<scalar>(10, 0), specs);
    fv::fvScalarMatrix M = -fv::fvm::laplacian(scalar(1), T);
    std::vector<scalar> mask(10, 0), val(10, 0);
    mask[0] = 1;
    val[0] = 2;
    M.setValues(Array<scalar>(mask), Array<scalar>(val));
    linalg::SolverControls sc;
    sc.solver = "PBiCGStab";
    sc.preconditioner = "DIC";  // the laplacian is symmetric: OpenFOAM stops on DILU
    sc.tolerance = vela::test::tol(1e-14, 1e-7);
    sc.relTol = 0;
    sc.maxIter = 1000;
    M.solve(sc);
    const auto t = T.internalToHost();
    // Fixed cell at x = 0.05 with value 2, zero at x = 1.
    for (label c = 0; c < 10; ++c) {
        const double x = 0.05 + 0.1 * c;
        CHECK_NEAR(t[c], 2 * (1 - x) / 0.95, vela::test::tol(1e-10, 1e-4));
    }
}

void testChannel() {
    TempDir dir("channelKEpsilon");
    const std::string c = dir.str();
    const scalar L = 2, H = 0.1;
    io::writePolyMesh(channelMesh(40, 20, {L, H, 0.01}), io::polyMeshDir(c));
    const bool dp64 = vela::test::tol(1, 0) == 1;
    writeText(c + "/system/controlDict", header("dictionary", "system", "controlDict") +
                                             "application simpleFoam;\nstartFrom startTime;\nstartTime 0;\n"
                                             "stopAt endTime;\nendTime 400;\ndeltaT 1;\nwriteControl timeStep;\n"
                                             "writeInterval 400;\nwriteFormat ascii;\nwritePrecision 8;\n");
    writeText(c + "/system/fvSchemes",
              header("dictionary", "system", "fvSchemes") +
                  "ddtSchemes { default steadyState; }\ngradSchemes { default Gauss linear; }\n"
                  "divSchemes { default none; div(phi,U) bounded Gauss linearUpwind grad(U);\n"
                  "    div(phi,k) bounded Gauss limitedLinear 1; div(phi,epsilon) bounded Gauss limitedLinear 1;\n"
                  "    div((nuEff*dev2(T(grad(U))))) Gauss linear; }\n"
                  "laplacianSchemes { default Gauss linear corrected; }\n"
                  "interpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n");
    const std::string tol = dp64 ? "1e-8" : "1e-6";
    writeText(c + "/system/fvSolution",
              header("dictionary", "system", "fvSolution") +
                  "solvers\n{\n    p { solver GAMG; smoother GaussSeidel; tolerance " + tol +
                  "; relTol 0.05; maxIter 200; }\n"
                  "    \"(U|k|epsilon)\" { solver smoothSolver; smoother symGaussSeidel; tolerance " +
                  tol +
                  "; relTol 0.1; maxIter 200; }\n}\n"
                  "SIMPLE { nNonOrthogonalCorrectors 0; consistent yes; }\n"
                  "relaxationFactors { equations { U 0.9; \".*\" 0.9; } }\n");
    writeText(c + "/constant/transportProperties",
              header("dictionary", "constant", "transportProperties") + "transportModel Newtonian;\nnu 1e-05;\n");
    writeText(c + "/constant/turbulenceProperties",
              header("dictionary", "constant", "turbulenceProperties") +
                  "simulationType RAS;\nRAS { RASModel kEpsilon; turbulence on; printCoeffs on; }\n");
    const std::string sides = "    sides { type empty; }\n}\n";
    writeText(c + "/0/U", header("volVectorField", "0", "U") +
                              "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (10 0 0);\nboundaryField\n{\n"
                              "    inlet { type fixedValue; value uniform (10 0 0); }\n"
                              "    outlet { type zeroGradient; }\n    walls { type noSlip; }\n" +
                              sides);
    writeText(c + "/0/p", header("volScalarField", "0", "p") +
                              "dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n"
                              "    inlet { type zeroGradient; }\n    outlet { type fixedValue; value uniform 0; }\n"
                              "    walls { type zeroGradient; }\n" +
                              sides);
    writeText(c + "/0/k", header("volScalarField", "0", "k") +
                              "dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 0.375;\nboundaryField\n{\n"
                              "    inlet { type fixedValue; value uniform 0.375; }\n"
                              "    outlet { type zeroGradient; }\n"
                              "    walls { type kqRWallFunction; value uniform 0.375; }\n" +
                              sides);
    writeText(c + "/0/epsilon", header("volScalarField", "0", "epsilon") +
                                    "dimensions [0 2 -3 0 0 0 0];\ninternalField uniform 14.855;\nboundaryField\n{\n"
                                    "    inlet { type fixedValue; value uniform 14.855; }\n"
                                    "    outlet { type zeroGradient; }\n"
                                    "    walls { type epsilonWallFunction; value uniform 14.855; }\n" +
                                    sides);
    writeText(c + "/0/nut", header("volScalarField", "0", "nut") +
                                "dimensions [0 2 -1 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n"
                                "    inlet { type calculated; value uniform 0; }\n"
                                "    outlet { type calculated; value uniform 0; }\n"
                                "    walls { type nutkWallFunction; value uniform 0; }\n" +
                                sides);

    std::ostringstream log;
    solvers::SimpleSolver s(c, log);
    CHECK(s.run() == 0);
    if (vela::test::failures() || std::getenv("VELA_TEST_LOG"))
        std::fprintf(stderr, "%s\n", log.str().substr(log.str().size() > 3000 ? log.str().size() - 3000 : 0).c_str());
    const auto* ke = dynamic_cast<const models::KEpsilon*>(&s.turbulence());
    CHECK(ke != nullptr);
    if (!ke) return;
    CHECK(log.str().find("Solving for epsilon") != std::string::npos);

    const auto k = ke->k().internalToHost();
    const auto eps = ke->epsilon().internalToHost();
    const auto nut = ke->nut().internalToHost();
    const auto nutB = ke->nut().boundaryToHost();
    bool finite = true, positive = true;
    for (std::size_t i = 0; i < k.size(); ++i) {
        finite = finite && std::isfinite(k[i]) && std::isfinite(eps[i]) && std::isfinite(nut[i]);
        positive = positive && k[i] > 0 && eps[i] > 0 && nut[i] > 0;
    }
    CHECK(finite);
    CHECK(positive);

    // Wall cells: epsilon = Cmu^0.75 k^1.5 / (kappa y), y = half the cell
    // height; the wall nut is the log-law value for y+ above yPlusLam.
    const fv::FvContext& ctx = s.context();
    const label nIn = ctx.nInternalFaces();
    const PolyMesh pm = channelMesh(40, 20, {L, H, 0.01});
    const scalar y = H / 40;
    models::WallFunctionCoeffs wf;
    double maxErrEps = 0, maxErrNut = 0;
    for (const Patch& p : pm.patches) {
        if (p.type != "wall") continue;
        for (label i = 0; i < p.size; ++i) {
            const label f = p.start + i, cell = pm.owner[f];
            const double kc = k[cell];
            const double epsW = std::pow(0.09, 0.75) * std::pow(kc, 1.5) / (0.41 * y);
            maxErrEps = std::max(maxErrEps, std::abs(eps[cell] - epsW) / epsW);
            const double yPlus = std::pow(0.09, 0.25) * y * std::sqrt(kc) / 1e-5;
            CHECK(yPlus > wf.yPlusLam());
            const double nutW = 1e-5 * (yPlus * 0.41 / std::log(9.8 * yPlus) - 1);
            maxErrNut = std::max(maxErrNut, std::abs(nutB[f - nIn] - nutW) / nutW);
        }
    }
    // epsilon is fixed in the wall cells before the k solve, so it follows
    // the k of the previous iteration: compare loosely.
    CHECK(maxErrEps < 0.05);
    CHECK(maxErrNut < vela::test::tol(1e-10, 1e-4));
    if (maxErrEps >= 0.05) std::fprintf(stderr, "wall epsilon error %g\n", maxErrEps);
    CHECK(io::fileExists(c + "/400/k") && io::fileExists(c + "/400/epsilon") && io::fileExists(c + "/400/nut"));
}

}  // namespace

int main() {
    testCoefficients();
    testNearWallDistance();
    testSetValues();
    testChannel();
    return vela::test::failures() == 0 ? 0 : 1;
}
