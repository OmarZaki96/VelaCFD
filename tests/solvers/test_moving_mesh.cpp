// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Moving meshes in pimpleFoam cases: a uniform stream through a channel
// whose mesh moves (solid-body translation; displacementLaplacian with its
// ends translated; velocityComponentLaplacian with its ends moving) must
// stay uniform with a uniform pressure (the mesh fluxes are the swept
// volumes, so a moving mesh adds no spurious sources), on every backend.
// The OpenFOAM comparisons are in openfoam_validation.sh.
#include <cmath>
#include <sstream>

#include "solver_test_util.hpp"
#include "vela/io/case.hpp"
#include "vela/solvers/incompressible.hpp"

using namespace vela;
using vela::test::header;
using vela::test::TempDir;
using vela::test::writeMesh;
using vela::test::writeText;

namespace {

void writeChannel(const std::string& c, const std::string& dynamicMeshDict) {
    writeMesh(c, 12, 4, {1.2, 0.4, 0.1},
              {{"inlet", "patch"},
               {"outlet", "patch"},
               {"bottom", "patch"},
               {"top", "patch"},
               {"frontAndBack", "empty"},
               {"frontAndBack", "empty"}});
    writeText(c + "/system/controlDict", header("dictionary", "system", "controlDict") +
                                             "application pimpleFoam;\nstartFrom startTime;\nstartTime 0;\n"
                                             "stopAt endTime;\nendTime 0.05;\ndeltaT 0.01;\nwriteControl timeStep;\n"
                                             "writeInterval 5;\nwriteFormat ascii;\nwritePrecision 12;\n");
    writeText(c + "/system/fvSchemes",
              header("dictionary", "system", "fvSchemes") +
                  "ddtSchemes { default Euler; }\ngradSchemes { default Gauss linear; }\n"
                  "divSchemes { default none; div(phi,U) Gauss linear; div((nuEff*dev2(T(grad(U))))) Gauss linear; }\n"
                  "laplacianSchemes { default Gauss linear corrected; }\n"
                  "interpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n");
    const bool dp64 = vela::test::tol(1, 0) == 1;
    const std::string tol = dp64 ? "1e-13" : "1e-7";
    writeText(c + "/system/fvSolution",
              header("dictionary", "system", "fvSolution") +
                  "solvers\n{\n    \"(p|pcorr).*\" { solver PCG; preconditioner DIC; tolerance " + tol +
                  "; relTol 0; maxIter 2000; }\n"
                  "    \"U.*\" { solver smoothSolver; smoother symGaussSeidel; tolerance " +
                  tol +
                  "; relTol 0; maxIter 2000; }\n"
                  "    \"cell(Displacement|MotionUx).*\" { solver PCG; preconditioner DIC; tolerance " +
                  tol +
                  "; relTol 0; maxIter 2000; }\n}\n"
                  "PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }\n");
    writeText(c + "/constant/transportProperties",
              header("dictionary", "constant", "transportProperties") + "transportModel Newtonian;\nnu 0.01;\n");
    writeText(c + "/constant/turbulenceProperties",
              header("dictionary", "constant", "turbulenceProperties") + "simulationType laminar;\n");
    writeText(c + "/constant/dynamicMeshDict",
              header("dictionary", "constant", "dynamicMeshDict") +
                  "dynamicFvMesh dynamicMotionSolverFvMesh;\nmotionSolverLibs (fvMotionSolvers);\n" + dynamicMeshDict);
    writeText(c + "/0/U", header("volVectorField", "0", "U") +
                              "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (1 0 0);\nboundaryField\n{\n"
                              "    inlet { type fixedValue; value uniform (1 0 0); }\n"
                              "    outlet { type zeroGradient; }\n"
                              "    \"(top|bottom)\" { type slip; }\n    frontAndBack { type empty; }\n}\n");
    writeText(c + "/0/p", header("volScalarField", "0", "p") +
                              "dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n"
                              "    inlet { type zeroGradient; }\n    outlet { type fixedValue; value uniform 0; }\n"
                              "    \"(top|bottom)\" { type zeroGradient; }\n    frontAndBack { type empty; }\n}\n");
}

void checkUniform(const std::string& name, const std::string& c, const std::string& logNeedle) {
    std::ostringstream log;
    solvers::PimpleSolver s(c, log);
    CHECK(s.run() == 0);
    const auto U = s.U().internalToHost();
    const auto p = s.p().internalToHost();
    double du = 0, dp = 0;
    for (const auto& u : U)
        du = std::max(du, std::abs(static_cast<double>(u.x) - 1) + std::abs(static_cast<double>(u.y)) +
                              std::abs(static_cast<double>(u.z)));
    for (const auto& v : p) dp = std::max(dp, std::abs(static_cast<double>(v)));
    const double t = vela::test::tol(1e-9, 2e-4);
    if (!(du < t && dp < t)) std::fprintf(stderr, "%s: max |U - (1 0 0)| = %g, max |p| = %g\n", name.c_str(), du, dp);
    CHECK(du < t);
    CHECK(dp < t);
    CHECK(log.str().find(logNeedle) != std::string::npos);
    CHECK(io::fileExists(c + "/0.05/polyMesh/points") && io::fileExists(c + "/0.05/meshPhi"));
}

// The whole mesh translating along and across the stream.
void testSolidBody() {
    TempDir dir("movingSolidBody");
    const std::string c = dir.str();
    writeChannel(
        c, "motionSolver solidBody;\ncellZone none;\nsolidBodyMotionFunction linearMotion;\nvelocity (0.3 0.2 0);\n");
    checkUniform("solidBody", c, "Mesh motion");
}

// displacementLaplacian: the inlet and outlet points translated along the
// stream, the slip walls' points free to slide; every point then moves
// with them.
void testDisplacementLaplacian() {
    TempDir dir("movingDisplacement");
    const std::string c = dir.str();
    writeChannel(c, "motionSolver displacementLaplacian;\ndisplacementLaplacianCoeffs { diffusivity uniform; }\n");
    writeText(c + "/0/pointDisplacement",
              header("pointVectorField", "0", "pointDisplacement") +
                  "dimensions [0 1 0 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n"
                  "    \"(inlet|outlet)\" { type uniformFixedValue; uniformValue table ((0 (0 0 0)) (1 (0.5 0 0))); }\n"
                  "    \"(top|bottom)\" { type slip; }\n    frontAndBack { type empty; }\n}\n");
    checkUniform("displacementLaplacian", c, "displacementLaplacian (diffusivity uniform), 2-D point correction");
    CHECK(io::fileExists(c + "/0.05/pointDisplacement") && io::fileExists(c + "/0.05/cellDisplacement"));
}

// velocityComponentLaplacian: the same with the point velocity's x
// component.
void testVelocityComponentLaplacian() {
    TempDir dir("movingVelocityComponent");
    const std::string c = dir.str();
    writeChannel(c, "motionSolver velocityComponentLaplacian;\ncomponent x;\ndiffusivity directional (1 2 0);\n");
    writeText(c + "/0/pointMotionUx",
              header("pointScalarField", "0", "pointMotionUx") +
                  "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n"
                  "    \"(inlet|outlet)\" { type uniformFixedValue; uniformValue constant 0.5; }\n"
                  "    \"(top|bottom)\" { type slip; }\n    frontAndBack { type empty; }\n}\n");
    checkUniform("velocityComponentLaplacian", c, "velocityComponentLaplacian (x, diffusivity directional)");
    CHECK(io::fileExists(c + "/0.05/pointMotionUx") && io::fileExists(c + "/0.05/cellMotionUx"));
}

}  // namespace

int main() {
    testSolidBody();
    testDisplacementLaplacian();
    testVelocityComponentLaplacian();
    return vela::test::failures() == 0 ? 0 : 1;
}
