// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Multi-region conduction on whatever device the build targets: a bar of
// two solid regions (conductivities 1 and 4) between 300 K and 400 K,
// coupled by the coupled-temperature condition. The steady solution is
// piecewise linear with the interface at (2*300 + 8*400)/10 = 380 K, which
// the finite-volume solution reproduces exactly. Field accuracy against
// OpenFOAM is checked by tests/cht/cht_validation.sh.
#include <cmath>
#include <cstdio>
#include <sstream>

#include "solver_test_util.hpp"
#include "vela/io/case.hpp"
#include "vela/mesh/box_mesh.hpp"
#include "vela/solvers/cht_multi_region.hpp"

using namespace vela;
using vela::test::header;
using vela::test::TempDir;
using vela::test::writeText;

namespace {

constexpr label nx = 10;

// Region mesh: nx cells over [x0, x0 + 0.5]; xMin/xMax patches named as
// given (mappedWall when `mapped` names the neighbour), the rest empty.
void writeRegion(const std::string& c, const std::string& region, scalar x0, const std::string& lo,
                 const std::string& hi, const std::string& nbr, bool coupledHigh) {
    PolyMesh m = makeBoxMesh(nx, 1, 1, {0.5, 0.1, 0.1}, {x0, 0, 0});
    io::writePolyMesh(m, io::polyMeshDir(c, region));
    // Boundary file: xMin, xMax, then the four sides as one empty patch.
    const Patch& pMin = m.patches[0];
    const Patch& pMax = m.patches[1];
    const label sideStart = m.patches[2].start;
    label sideSize = 0;
    for (std::size_t i = 2; i < m.patches.size(); ++i) sideSize += m.patches[i].size;
    auto entry = [&](const std::string& name, const Patch& p, bool mapped, const std::string& samplePatch) {
        std::string s = name + "\n{\n    type " + std::string(mapped ? "mappedWall" : "wall") + ";\n    nFaces " +
                        std::to_string(p.size) + ";\n    startFace " + std::to_string(p.start) + ";\n";
        if (mapped)
            s += "    sampleMode nearestPatchFace;\n    sampleRegion " + nbr + ";\n    samplePatch " + samplePatch +
                 ";\n";
        return s + "}\n";
    };
    const std::string other = nbr + "_to_" + region;
    std::string b = header("polyBoundaryMesh", "constant/" + region + "/polyMesh", "boundary") + "3\n(\n";
    b += entry(lo, pMin, !coupledHigh, other);
    b += entry(hi, pMax, coupledHigh, other);
    b += "sides\n{\n    type empty;\n    nFaces " + std::to_string(sideSize) + ";\n    startFace " +
         std::to_string(sideStart) + ";\n}\n)\n";
    writeText(io::polyMeshDir(c, region) + "/boundary", b);
}

void writeSolid(const std::string& c, const std::string& region, double kappa, const std::string& lo,
                const std::string& hi, const std::string& loT, const std::string& hiT) {
    char k[64];
    std::snprintf(k, sizeof(k), "%.17g", kappa);
    writeText(c + "/constant/" + region + "/thermophysicalProperties",
              header("dictionary", "constant/" + region, "thermophysicalProperties") +
                  "thermoType { type heSolidThermo; mixture pureMixture; transport constIso; thermo hConst; "
                  "equationOfState rhoConst; specie specie; energy sensibleEnthalpy; }\n"
                  "mixture { specie { molWeight 50; } transport { kappa " +
                  k + "; } thermodynamics { Hf 0; Cp 450; } equationOfState { rho 8000; } }\n");
    writeText(c + "/system/" + region + "/fvSchemes",
              header("dictionary", "system/" + region, "fvSchemes") +
                  "ddtSchemes { default steadyState; }\ngradSchemes { default Gauss linear; }\n"
                  "divSchemes { default none; }\nlaplacianSchemes { default Gauss linear corrected; }\n"
                  "interpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n");
    const std::string tol = vela::test::tol(1, 0) == 1 ? "1e-13" : "1e-7";
    writeText(c + "/system/" + region + "/fvSolution",
              header("dictionary", "system/" + region, "fvSolution") +
                  "solvers { h { solver PCG; preconditioner DIC; tolerance " + tol +
                  "; relTol 0; maxIter 1000; } }\nSIMPLE { nNonOrthogonalCorrectors 0; }\n");
    const std::string bf =
        "boundaryField\n{\n    " + lo + " " + loT + "\n    " + hi + " " + hiT + "\n    sides { type empty; }\n}\n";
    writeText(c + "/0/" + region + "/T", header("volScalarField", "0/" + region, "T") +
                                             "dimensions [0 0 0 1 0 0 0];\ninternalField uniform 300;\n" + bf);
    const std::string pb = "boundaryField\n{\n    " + lo + " { type calculated; value uniform 1e5; }\n    " + hi +
                           " { type calculated; value uniform 1e5; }\n    sides { type empty; }\n}\n";
    writeText(c + "/0/" + region + "/p", header("volScalarField", "0/" + region, "p") +
                                             "dimensions [1 -1 -2 0 0 0 0];\ninternalField uniform 1e5;\n" + pb);
}

void testTwoMaterialBar() {
    TempDir d("chtBar");
    const std::string c = d.str();
    writeRegion(c, "left", 0, "cold", "left_to_right", "right", true);
    writeRegion(c, "right", 0.5, "right_to_left", "hot", "left", false);
    const std::string coupled =
        "{ type compressible::turbulentTemperatureCoupledBaffleMixed; Tnbr T; kappaMethod solidThermo; "
        "value uniform 300; }";
    writeSolid(c, "left", 1, "cold", "left_to_right", "{ type fixedValue; value uniform 300; }", coupled);
    writeSolid(c, "right", 4, "right_to_left", "hot", coupled, "{ type fixedValue; value uniform 400; }");
    writeText(c + "/constant/regionProperties",
              header("dictionary", "constant", "regionProperties") + "regions ( fluid () solid (left right) );\n");
    writeText(c + "/system/controlDict", header("dictionary", "system", "controlDict") +
                                             "application chtMultiRegionSimpleFoam;\nstartFrom startTime;\n"
                                             "startTime 0;\nstopAt endTime;\nendTime 300;\ndeltaT 1;\n"
                                             "writeControl timeStep;\nwriteInterval 100000;\n");
    writeText(c + "/system/fvSchemes", header("dictionary", "system", "fvSchemes"));
    writeText(c + "/system/fvSolution", header("dictionary", "system", "fvSolution"));

    std::ostringstream log;
    solvers::ChtMultiRegionSimpleSolver s(c, log);
    CHECK(s.nRegions() == 2);
    CHECK(s.run() == 0);
    // Exact piecewise-linear profile: left 300 -> 380 over 0.5, right 380 -> 400.
    const std::vector<scalar> TL = s.T(0).internalToHost();
    const std::vector<scalar> TR = s.T(1).internalToHost();
    const double tol = vela::test::tol(1e-7, 2e-3);
    double err = 0;
    for (label i = 0; i < nx; ++i) {
        const double x = (i + 0.5) / nx * 0.5;
        err = std::max(err, std::abs(TL[static_cast<std::size_t>(i)] - (300 + 160 * x)));
        err = std::max(err, std::abs(TR[static_cast<std::size_t>(i)] - (380 + 40 * x)));
    }
    std::printf("  max error against the exact profile: %.3g K\n", err);
    CHECK(err < tol);
}

}  // namespace

static void run() { testTwoMaterialBar(); }

VELA_TEST_MAIN(run)
