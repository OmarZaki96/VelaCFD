// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// k-omega SST model:
//  * meshWave wall distance;
//  * turbulent channel runs with velaSimple's solver (nutkWallFunction and
//    nutUBlendedWallFunction): fields stay positive, the wall-cell omega
//    follows the blended omegaWallFunction and the wall nut its law.
// Agreement with OpenFOAM's kOmegaSST on pitzDaily is checked by
// tests/solvers/openfoam_validation.sh.
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <sstream>

#include "io/io_test_util.hpp"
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

// meshWave wall distance in a channel between walls at y = 0 and y = H:
// cells get min(y, H - y), wall faces OpenFOAM's SMALL, and the other
// boundary faces the distance to the nearest wall-face centre.
void testWallDistance() {
    const scalar L = 1, H = 0.3;
    const label nx = 4, ny = 3;
    const PolyMesh m = channelMesh(nx, ny, {L, H, 0.1});
    const MeshGeometry g = computeGeometry(m);
    for (bool correctWalls : {true, false}) {
        const models::WallDistance d = models::meshWaveWallDistance(m, g, correctWalls);
        CHECK(static_cast<label>(d.cells.size()) == m.nCells);
        CHECK(static_cast<label>(d.boundary.size()) == m.nBoundaryFaces());
        for (label c = 0; c < m.nCells; ++c) {
            const scalar yc = g.cellCentres[c].y;
            CHECK_NEAR(d.cells[c], std::min(yc, H - yc), vela::test::tol(1e-14, 1e-6));
        }
        const label nIn = m.nInternalFaces();
        const scalar small = static_cast<scalar>(vela::test::tol(1e-15, 1e-6));
        for (const Patch& p : m.patches) {
            if (p.type == "empty") continue;
            for (label i = 0; i < p.size; ++i) {
                const label f = p.start + i;
                const scalar yb = d.boundary[f - nIn];
                if (p.type == "wall") {
                    CHECK(yb == small);
                } else {
                    const Vec3& cf = g.faceCentres[f];
                    const scalar dx = L / (2 * nx), dy = std::min(cf.y, H - cf.y);
                    CHECK_NEAR(yb, std::sqrt(dx * dx + dy * dy) + small, vela::test::tol(1e-14, 1e-6));
                }
            }
        }
    }
}

// blended = true: nutUBlendedWallFunction on the walls, else nutkWallFunction.
void testChannel(bool blended) {
    TempDir dir(blended ? "channelKOmegaSSTBlended" : "channelKOmegaSST");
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
                  "    div(phi,k) bounded Gauss limitedLinear 1; div(phi,omega) bounded Gauss limitedLinear 1;\n"
                  "    div((nuEff*dev2(T(grad(U))))) Gauss linear; }\n"
                  "laplacianSchemes { default Gauss linear corrected; }\nwallDist { method meshWave; }\n"
                  "interpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n");
    const std::string tol = dp64 ? "1e-8" : "1e-6";
    writeText(c + "/system/fvSolution",
              header("dictionary", "system", "fvSolution") +
                  "solvers\n{\n    p { solver GAMG; smoother GaussSeidel; tolerance " + tol +
                  "; relTol 0.05; maxIter 200; }\n"
                  "    \"(U|k|omega)\" { solver smoothSolver; smoother symGaussSeidel; tolerance " +
                  tol +
                  "; relTol 0.1; maxIter 200; }\n}\n"
                  "SIMPLE { nNonOrthogonalCorrectors 0; consistent yes; }\n"
                  "relaxationFactors { equations { U 0.9; \".*\" 0.9; } }\n");
    writeText(c + "/constant/transportProperties",
              header("dictionary", "constant", "transportProperties") + "transportModel Newtonian;\nnu 1e-05;\n");
    writeText(c + "/constant/turbulenceProperties",
              header("dictionary", "constant", "turbulenceProperties") +
                  "simulationType RAS;\nRAS { RASModel kOmegaSST; turbulence on; printCoeffs on; }\n");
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
    writeText(c + "/0/omega", header("volScalarField", "0", "omega") +
                                  "dimensions [0 0 -1 0 0 0 0];\ninternalField uniform 440;\nboundaryField\n{\n"
                                  "    inlet { type fixedValue; value uniform 440; }\n"
                                  "    outlet { type zeroGradient; }\n"
                                  "    walls { type omegaWallFunction; value uniform 440; }\n" +
                                  sides);
    writeText(c + "/0/nut", header("volScalarField", "0", "nut") +
                                "dimensions [0 2 -1 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n"
                                "    inlet { type calculated; value uniform 0; }\n"
                                "    outlet { type calculated; value uniform 0; }\n" +
                                std::string(blended ? "    walls { type nutUBlendedWallFunction; value uniform 0; }\n"
                                                    : "    walls { type nutkWallFunction; value uniform 0; }\n") +
                                sides);

    std::ostringstream log;
    solvers::SimpleSolver s(c, log);
    CHECK(s.run() == 0);
    if (vela::test::failures() || std::getenv("VELA_TEST_LOG"))
        std::fprintf(stderr, "%s\n", log.str().substr(log.str().size() > 3000 ? log.str().size() - 3000 : 0).c_str());
    const auto* ke = dynamic_cast<const models::KOmegaSST*>(&s.turbulence());
    CHECK(ke != nullptr);
    if (!ke) return;
    CHECK(log.str().find("Solving for omega") != std::string::npos);

    const auto k = ke->k().internalToHost();
    const auto eps = ke->omega().internalToHost();
    const auto nut = ke->nut().internalToHost();
    const auto nutB = ke->nut().boundaryToHost();
    const auto Uc = s.U().internalToHost();
    bool finite = true, positive = true;
    for (std::size_t i = 0; i < k.size(); ++i) {
        finite = finite && std::isfinite(k[i]) && std::isfinite(eps[i]) && std::isfinite(nut[i]);
        positive = positive && k[i] > 0 && eps[i] > 0 && nut[i] > 0;
    }
    CHECK(finite);
    CHECK(positive);

    // Wall cells: omega = sqrt(omegaVis^2 + omegaLog^2) (blended
    // omegaWallFunction), y = half the cell height; the wall nut is the
    // log-law value for y+ above yPlusLam.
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
            const double omegaVis = 6 * 1e-5 / (0.075 * y * y);
            const double omegaLog = std::sqrt(kc) / (std::pow(0.09, 0.25) * 0.41 * y);
            const double epsW = std::sqrt(omegaVis * omegaVis + omegaLog * omegaLog);
            maxErrEps = std::max(maxErrEps, std::abs(eps[cell] - epsW) / epsW);
            const double yPlus = std::pow(0.09, 0.25) * y * std::sqrt(kc) / 1e-5;
            CHECK(yPlus > wf.yPlusLam());
            if (blended) {
                // u_tau from nut_w satisfies the blended law (n = 4) to the
                // wall function's iteration tolerance.
                const double magUp = std::hypot(Uc[cell].x, Uc[cell].z), magGradU = magUp / y;
                const double ut = std::sqrt((nutB[f - nIn] + 1e-5) * magGradU);
                const double yp = y * ut / 1e-5;
                const double vis = magUp / yp, lg = 0.41 * magUp / std::log(9.8 * yp);
                const double utLaw = std::pow(std::pow(vis, 4) + std::pow(lg, 4), 0.25);
                maxErrNut = std::max(maxErrNut, std::abs(ut - utLaw) / utLaw);
            } else {
                const double nutW = 1e-5 * (yPlus * 0.41 / std::log(9.8 * yPlus) - 1);
                maxErrNut = std::max(maxErrNut, std::abs(nutB[f - nIn] - nutW) / nutW);
            }
        }
    }
    // omega is fixed in the wall cells before the k solve, so it follows
    // the k of the previous iteration: compare loosely.
    CHECK(maxErrEps < 0.05);
    CHECK(maxErrNut < (blended ? 2e-3 : vela::test::tol(1e-10, 1e-4)));
    if (maxErrNut >= 2e-3) std::fprintf(stderr, "wall nut error %g\n", maxErrNut);
    if (maxErrEps >= 0.05) std::fprintf(stderr, "wall omega error %g\n", maxErrEps);
    CHECK(io::fileExists(c + "/400/k") && io::fileExists(c + "/400/omega") && io::fileExists(c + "/400/nut"));
}

}  // namespace

int main() {
    testWallDistance();
    testChannel(false);
    testChannel(true);
    return vela::test::failures() == 0 ? 0 : 1;
}
