// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// End-to-end tests of the incompressible solvers on small generated cases:
//  * lid-driven cavity (PISO/PIMPLE) against OpenFOAM v1912 pimpleFoam
//    values on the same mesh (tight linear-solver tolerances, so the
//    comparison checks the discretisation and algorithm, not solver paths);
//  * pressure-driven plane Poiseuille flow (SIMPLE and SIMPLEC) against the
//    analytical profile.
#include <cstdlib>
#include <sstream>

#include "io/io_test_util.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/mesh/box_mesh.hpp"
#include "vela/solvers/incompressible.hpp"

using namespace vela;
using vela::test::TempDir;
using vela::test::writeText;

namespace {

std::string header(const std::string& cls, const std::string& loc, const std::string& obj) {
    return "FoamFile\n{\n    version 2.0;\n    format ascii;\n    class " + cls + ";\n    location \"" + loc +
           "\";\n    object " + obj + ";\n}\n";
}

// Box mesh with renamed / retyped patches written to <case>/constant/polyMesh.
void writeMesh(const std::string& caseDir, label nx, label ny, Vec3 size,
               const std::vector<std::pair<std::string, std::string>>& patches) {
    PolyMesh m = makeBoxMesh(nx, ny, 1, size);
    // Box patches: xMin xMax yMin yMax zMin zMax.
    for (std::size_t i = 0; i < m.patches.size(); ++i) {
        m.patches[i].name = patches[i].first;
        m.patches[i].type = patches[i].second;
    }
    // Merge consecutive patches with the same name (contiguous faces).
    std::vector<Patch> merged;
    for (const Patch& p : m.patches) {
        if (!merged.empty() && merged.back().name == p.name) {
            merged.back().size += p.size;
        } else {
            merged.push_back(p);
        }
    }
    m.patches = merged;
    io::writePolyMesh(m, io::polyMeshDir(caseDir));
}

const char* kCavityRef[] = {
    // cell, Ux, Uy, p   (OpenFOAM v1912 pimpleFoam, t = 0.1)
    "105 -0.0820165 0.0587811 -0.00823471",
    "215 -0.127 -0.198301 0.16035",
    "310 0.0235531 -0.00698733 -0.0276321",
    "390 0.850294 -0.000392534 -0.014695",
};

void testCavity() {
    TempDir dir("cavity");
    const std::string c = dir.str();
    // xMin, xMax, yMin: fixedWalls; yMax: movingWall (contiguous after
    // renaming only if fixed walls come first, so put the lid last).
    writeMesh(c, 20, 20, {0.1, 0.1, 0.01},
              {{"fixedWalls", "wall"},
               {"fixedWalls", "wall"},
               {"fixedWalls", "wall"},
               {"movingWall", "wall"},
               {"frontAndBack", "empty"},
               {"frontAndBack", "empty"}});
    writeText(c + "/system/controlDict", header("dictionary", "system", "controlDict") +
                                             "application pimpleFoam;\nstartFrom startTime;\nstartTime 0;\n"
                                             "stopAt endTime;\nendTime 0.1;\ndeltaT 0.005;\nwriteControl timeStep;\n"
                                             "writeInterval 20;\nwriteFormat ascii;\nwritePrecision 10;\n");
    writeText(c + "/system/fvSchemes",
              header("dictionary", "system", "fvSchemes") +
                  "ddtSchemes { default Euler; }\ngradSchemes { default Gauss linear; grad(p) Gauss linear; }\n"
                  "divSchemes { default none; div(phi,U) Gauss linear; div((nuEff*dev2(T(grad(U))))) Gauss linear; }\n"
                  "laplacianSchemes { default Gauss linear orthogonal; }\n"
                  "interpolationSchemes { default linear; }\nsnGradSchemes { default orthogonal; }\n");
    const bool dp64 = vela::test::tol(1, 0) == 1;
    const std::string tol = dp64 ? "1e-13" : "1e-6";
    const std::string maxIter = dp64 ? "5000" : "300";
    writeText(c + "/system/fvSolution",
              header("dictionary", "system", "fvSolution") +
                  "solvers\n{\n    p { solver PCG; preconditioner DIC; tolerance " + tol + "; relTol 0; maxIter " +
                  maxIter +
                  "; }\n"
                  "    pFinal { $p; }\n"
                  "    \"U|UFinal\" { solver smoothSolver; smoother symGaussSeidel; tolerance " +
                  tol + "; relTol 0; maxIter " + maxIter +
                  "; }\n}\n"
                  "PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; "
                  "pRefValue 0; }\n");
    writeText(c + "/constant/transportProperties",
              header("dictionary", "constant", "transportProperties") + "transportModel Newtonian;\nnu 0.01;\n");
    writeText(c + "/constant/turbulenceProperties",
              header("dictionary", "constant", "turbulenceProperties") + "simulationType laminar;\n");
    writeText(c + "/0/U", header("volVectorField", "0", "U") +
                              "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n"
                              "    movingWall { type fixedValue; value uniform (1 0 0); }\n"
                              "    fixedWalls { type noSlip; }\n    frontAndBack { type empty; }\n}\n");
    writeText(c + "/0/p", header("volScalarField", "0", "p") +
                              "dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n"
                              "    movingWall { type zeroGradient; }\n    fixedWalls { type zeroGradient; }\n"
                              "    frontAndBack { type empty; }\n}\n");

    std::ostringstream log;
    solvers::PimpleSolver s(c, log);
    CHECK(s.run() == 0);
    CHECK(std::abs(s.runTime().value() - 0.1) < 1e-12);
    const auto U = s.U().internalToHost();
    const auto p = s.p().internalToHost();
    const double tU = vela::test::tol(2e-6, 2e-4), tp = vela::test::tol(2e-6, 2e-3);
    for (const char* line : kCavityRef) {
        std::istringstream is(line);
        int cell;
        double ux, uy, pv;
        is >> cell >> ux >> uy >> pv;
        CHECK_NEAR(U[cell].x, ux, tU);
        CHECK_NEAR(U[cell].y, uy, tU);
        CHECK_NEAR(p[cell], pv, tp);
    }
    // Written at t = 0.1 (writeInterval 20 steps), restartable.
    CHECK(io::fileExists(c + "/0.1/U") && io::fileExists(c + "/0.1/p") && io::fileExists(c + "/0.1/phi"));
    CHECK(io::fileExists(c + "/0.1/uniform/time"));
    CHECK(log.str().find("PIMPLE: iteration 1") != std::string::npos);
    CHECK(log.str().find("DICPCG:  Solving for p") != std::string::npos);
}

// Plane Poiseuille flow between walls at y = 0 and y = H, driven by a fixed
// pressure drop: U = G/(2 nu) y (H - y), G = dp/L.
void testPoiseuille(bool consistent) {
    TempDir dir(consistent ? "poiseuilleC" : "poiseuille");
    const std::string c = dir.str();
    const double L = 1, H = 0.1, nu = 0.01, dp = 1;
    const label ny = 20;
    const bool dp64 = vela::test::tol(1, 0) == 1;
    const std::string endTime = dp64 ? "3000" : "600";
    writeMesh(c, 10, ny, {scalar(L), scalar(H), scalar(0.01)},
              {{"inlet", "patch"},
               {"outlet", "patch"},
               {"walls", "wall"},
               {"walls", "wall"},
               {"frontAndBack", "empty"},
               {"frontAndBack", "empty"}});
    writeText(c + "/system/controlDict", header("dictionary", "system", "controlDict") +
                                             "application simpleFoam;\nstartFrom startTime;\nstartTime 0;\n"
                                             "stopAt endTime;\nendTime " +
                                             endTime +
                                             ";\ndeltaT 1;\nwriteControl timeStep;\n"
                                             "writeInterval " +
                                             endTime + ";\nwriteFormat ascii;\nwritePrecision 8;\n");
    writeText(c + "/system/fvSchemes",
              header("dictionary", "system", "fvSchemes") +
                  "ddtSchemes { default steadyState; }\ngradSchemes { default Gauss linear; }\n"
                  "divSchemes { default none; div(phi,U) bounded Gauss linearUpwind grad(U);\n"
                  "    div((nuEff*dev2(T(grad(U))))) Gauss linear; }\n"
                  "laplacianSchemes { default Gauss linear corrected; }\n"
                  "interpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n");
    const std::string relax = consistent ? "relaxationFactors { equations { U 0.9; } }\n"
                                         : "relaxationFactors { fields { p 0.3; } equations { U 0.7; } }\n";
    // Single precision cannot reach tight residuals: fixed iteration count,
    // looser solver tolerances. (Uy is round-off noise, so only p is
    // under residual control.)
    const std::string lsTol = dp64 ? "1e-10; maxIter 1000" : "1e-5; maxIter 50";
    const std::string control = dp64 ? " residualControl { p 1e-6; }" : "";
    writeText(c + "/system/fvSolution", header("dictionary", "system", "fvSolution") +
                                            "solvers\n{\n    p { solver GAMG; smoother GaussSeidel; tolerance " +
                                            lsTol +
                                            "; relTol 0.05; }\n"
                                            "    U { solver smoothSolver; smoother symGaussSeidel; tolerance " +
                                            lsTol +
                                            "; relTol 0.1; }\n}\n"
                                            "SIMPLE { nNonOrthogonalCorrectors 0; consistent " +
                                            std::string(consistent ? "yes" : "no") + ";" + control + " }\n" + relax);
    writeText(c + "/constant/transportProperties",
              header("dictionary", "constant", "transportProperties") + "transportModel Newtonian;\nnu 0.01;\n");
    writeText(c + "/0/U", header("volVectorField", "0", "U") +
                              "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n"
                              "    inlet { type zeroGradient; }\n    outlet { type zeroGradient; }\n"
                              "    walls { type noSlip; }\n    frontAndBack { type empty; }\n}\n");
    writeText(c + "/0/p", header("volScalarField", "0", "p") +
                              "dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n"
                              "    inlet { type fixedValue; value uniform 1; }\n"
                              "    outlet { type fixedValue; value uniform 0; }\n"
                              "    walls { type zeroGradient; }\n    frontAndBack { type empty; }\n}\n");
    std::ostringstream log;
    solvers::SimpleSolver s(c, log);
    CHECK(s.run() == 0);
    if (dp64) {
        CHECK(log.str().find("SIMPLE solution converged in") != std::string::npos);
        CHECK(s.runTime().timeIndex() < 3000);
    }
    if (vela::test::failures() || std::getenv("VELA_TEST_LOG"))
        std::fprintf(stderr, "%s\n", log.str().substr(log.str().size() > 3000 ? log.str().size() - 3000 : 0).c_str());
    const auto U = s.U().internalToHost();
    const auto& Cc = s.context().mesh().hostGeometry().cellCentres;
    const double G = dp / L;
    double maxErr = 0, maxU = 0;
    for (std::size_t i = 0; i < U.size(); ++i) {
        const double y = Cc[i].y;
        const double exact = G / (2 * nu) * y * (H - y);
        maxErr = std::max(maxErr, std::abs(U[i].x - exact));
        maxU = std::max(maxU, exact);
        CHECK(std::abs(U[i].y) < vela::test::tol(1e-6, 1e-3) * maxU + 1e-9);
    }
    // Second-order scheme: wall cells carry an O(dy^2) error.
    CHECK(maxErr < vela::test::tol(5e-3, 2e-2) * maxU);
    if (maxErr >= vela::test::tol(5e-3, 2e-2) * maxU)
        std::fprintf(stderr, "Poiseuille max error %g of %g\n", maxErr, maxU);
    // Results are written at the convergence iteration (or the end time).
    CHECK(io::fileExists(c + "/" + s.runTime().timeName() + "/U"));
}

}  // namespace

int main() {
    testCavity();
    testPoiseuille(false);
    testPoiseuille(true);
    return vela::test::failures() == 0 ? 0 : 1;
}
