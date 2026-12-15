// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// N-phase VOF solver (multiphaseInterFoam): three phases (water, oil, air)
// collapsing in a closed box. The phase fractions stay in [0, 1] and sum to
// one, each phase keeps its volume, the heavy phase sinks, and the run is
// repeatable bit for bit while a one-ULP change of the oil density changes
// the bits (determinism gate). Field accuracy against OpenFOAM is checked by
// tests/multiphase/multiphase_openfoam_validation.sh.
#include <algorithm>
#include <cmath>
#include <cstring>
#include <sstream>

#include "solver_test_util.hpp"
#include "vela/solvers/multiphase_inter.hpp"

using namespace vela;
using vela::test::header;
using vela::test::TempDir;
using vela::test::writeMesh;
using vela::test::writeText;

namespace {

const label nx = 12, ny = 12;

std::string num(double v) {
    std::ostringstream s;
    s.precision(17);
    s << v;
    return s.str();
}

// 0.4 x 0.4 m box: water in the lower left, a column of oil in the lower
// right, air above.
void writeBox(const std::string& c, const std::string& oilRho) {
    writeMesh(c, nx, ny, {0.4, 0.4, 0.01},
              {{"walls", "wall"},
               {"walls", "wall"},
               {"walls", "wall"},
               {"walls", "wall"},
               {"frontAndBack", "empty"},
               {"frontAndBack", "empty"}});
    writeText(c + "/system/controlDict", header("dictionary", "system", "controlDict") +
                                             "application multiphaseInterFoam;\nstartFrom startTime;\n"
                                             "startTime 0;\nstopAt endTime;\nendTime 0.02;\ndeltaT 0.001;\n"
                                             "writeControl timeStep;\nwriteInterval 100000;\nadjustTimeStep no;\n"
                                             "maxCo 0.5;\nmaxAlphaCo 0.5;\n");
    writeText(c + "/system/fvSchemes",
              header("dictionary", "system", "fvSchemes") +
                  "ddtSchemes { default Euler; }\ngradSchemes { default Gauss linear; }\n"
                  "divSchemes { div(rhoPhi,U) Gauss upwind; div(phi,alpha) Gauss vanLeer; "
                  "div(phirb,alpha) Gauss linear; div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear; }\n"
                  "laplacianSchemes { default Gauss linear corrected; }\n"
                  "interpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n");
    const std::string tol = vela::test::tol(1, 0) == 1 ? "1e-12" : "1e-7";
    writeText(c + "/system/fvSolution", header("dictionary", "system", "fvSolution") +
                                            "solvers\n{\n"
                                            "    \"alpha.*\" { nAlphaSubCycles 2; cAlpha 1; }\n"
                                            "    \"(p_rgh|pcorr).*\" { solver PCG; preconditioner DIC; tolerance " +
                                            tol +
                                            "; relTol 0; }\n"
                                            "    \"U.*\" { solver smoothSolver; smoother symGaussSeidel; tolerance " +
                                            tol +
                                            "; relTol 0; }\n}\n"
                                            "PIMPLE { momentumPredictor no; nOuterCorrectors 1; nCorrectors 2; pRefCell 0; pRefValue 0; "
                                            "nNonOrthogonalCorrectors 0; }\n");
    writeText(c + "/constant/g", header("uniformDimensionedVectorField", "constant", "g") +
                                     "dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n");
    writeText(c + "/constant/turbulenceProperties",
              header("dictionary", "constant", "turbulenceProperties") + "simulationType laminar;\n");
    writeText(c + "/constant/transportProperties",
              header("dictionary", "constant", "transportProperties") +
                  "phases\n(\n    water { transportModel Newtonian; nu 1e-06; rho 1000; }\n"
                  "    oil { transportModel Newtonian; nu 1e-06; rho " +
                  oilRho +
                  "; }\n    air { transportModel Newtonian; nu 1.48e-05; rho 1; }\n);\n"
                  "sigmas\n(\n    (air water) 0.07\n    (air oil) 0.05\n    (water oil) 0.03\n);\n");
    writeText(c + "/0/U", header("volVectorField", "0", "U") +
                              "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n"
                              "    walls { type noSlip; }\n    frontAndBack { type empty; }\n}\n");
    writeText(c + "/0/p_rgh", header("volScalarField", "0", "p_rgh") +
                                  "dimensions [1 -1 -2 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n"
                                  "    walls { type fixedFluxPressure; value uniform 0; }\n"
                                  "    frontAndBack { type empty; }\n}\n");
    std::string w, o, a;
    for (label j = 0; j < ny; ++j)
        for (label i = 0; i < nx; ++i) {
            const bool water = i < 5 && j < 6, oil = i >= 8 && j < 8;
            w += water ? "1\n" : "0\n";
            o += oil ? "1\n" : "0\n";
            a += (water || oil) ? "0\n" : "1\n";
        }
    const auto field = [&](const std::string& name, const std::string& vals) {
        writeText(c + "/0/" + name, header("volScalarField", "0", name) +
                                        "dimensions [0 0 0 0 0 0 0];\ninternalField nonuniform List<scalar> " +
                                        std::to_string(nx * ny) + "\n(\n" + vals +
                                        ")\n;\nboundaryField\n{\n    walls { type zeroGradient; }\n"
                                        "    frontAndBack { type empty; }\n}\n");
    };
    field("alpha.water", w);
    field("alpha.oil", o);
    field("alpha.air", a);
}

struct Result {
    std::vector<std::vector<scalar>> alpha;
    std::vector<scalar> p;
    std::vector<Vec3> U;
    std::vector<double> volume0, volume1;
};

std::vector<double> volumes(const solvers::MultiphaseInterSolver& s) {
    std::vector<double> v;
    for (label i = 0; i < s.nPhases(); ++i) {
        double sum = 0;
        for (scalar x : s.alpha(i).internalToHost()) sum += x;
        v.push_back(sum);
    }
    return v;
}

Result runBox(const std::string& dir, const std::string& oilRho) {
    writeBox(dir, oilRho);
    std::ostringstream log;
    solvers::MultiphaseInterSolver s(dir, log);
    CHECK(s.nPhases() == 3);
    Result r;
    r.volume0 = volumes(s);
    CHECK(s.run() == 0);
    r.volume1 = volumes(s);
    for (label i = 0; i < s.nPhases(); ++i) r.alpha.push_back(s.alpha(i).internalToHost());
    r.p = s.pStatic().internalToHost();
    r.U = s.U().internalToHost();
    return r;
}

template <class T>
bool sameBits(const std::vector<T>& a, const std::vector<T>& b) {
    return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(T)) == 0);
}

bool sameResult(const Result& a, const Result& b) {
    bool same = sameBits(a.p, b.p) && sameBits(a.U, b.U);
    for (std::size_t i = 0; i < a.alpha.size(); ++i) same = same && sameBits(a.alpha[i], b.alpha[i]);
    return same;
}

void testCollapsingColumns() {
    TempDir d1("mpInter1"), d2("mpInter2"), d3("mpInter3");
    const Result a = runBox(d1.str(), "500");
    const double tol = vela::test::tol(1e-9, 1e-4);
    const std::size_t nc = a.alpha[0].size();
    double maxSumErr = 0, mn = 1, mx = 0;
    for (std::size_t c = 0; c < nc; ++c) {
        double s = 0;
        for (const auto& al : a.alpha) {
            s += al[c];
            mn = std::min(mn, static_cast<double>(al[c]));
            mx = std::max(mx, static_cast<double>(al[c]));
        }
        maxSumErr = std::max(maxSumErr, std::abs(s - 1));
    }
    CHECK(maxSumErr < tol);
    CHECK(mn > -tol);
    CHECK(mx < 1 + tol);
    // Each phase keeps its volume (closed box).
    for (std::size_t i = 0; i < a.volume0.size(); ++i)
        CHECK(std::abs(a.volume1[i] - a.volume0[i]) < vela::test::tol(1e-8, 1e-3) * static_cast<double>(nc));
    // The columns collapse: water moves into the empty middle columns.
    double middle = 0;
    for (label j = 0; j < 2; ++j)
        for (label i = 5; i < 8; ++i) middle += a.alpha[0][static_cast<std::size_t>(j * nx + i)];
    CHECK(middle > 0.01);
    if (sizeof(scalar) != sizeof(double)) return;
    const Result b = runBox(d2.str(), "500");
    CHECK(sameResult(a, b));
    const Result c = runBox(d3.str(), num(std::nextafter(500.0, 600.0)));
    CHECK(!sameResult(a, c));
}

}  // namespace

static void run() { testCollapsingColumns(); }

VELA_TEST_MAIN(run)
