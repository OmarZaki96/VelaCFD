// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Function objects on a plane Poiseuille channel (SIMPLE): forces balance
// the pressure drop, the wall shear stress is G H/2, y+ follows from it, a
// passive scalar fed with 1 at the inlet fills the channel, and the
// postProcessing/ tables have OpenFOAM's layout. Comparisons with OpenFOAM
// itself are in openfoam_validation.sh.
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <sstream>

#include "io/io_test_util.hpp"
#include "vela/functionObjects/function_object.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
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

// OpenFOAM pads names to the column width, writePrecision + 8 (16 here).
std::string pad(const std::string& s, std::size_t n) { return s + std::string(n - s.size(), ' '); }

std::vector<std::string> lines(const std::string& path) {
    std::ifstream in(path);
    std::vector<std::string> out;
    for (std::string l; std::getline(in, l);) out.push_back(l);
    return out;
}

// Numbers of the last data row of a .dat file (parentheses removed).
std::vector<double> lastRow(const std::string& path) {
    const auto ls = lines(path);
    std::vector<double> v;
    if (ls.empty()) return v;
    std::string l = ls.back();
    for (char& ch : l) {
        if (ch == '(' || ch == ')' || ch == '\t') ch = ' ';
    }
    std::istringstream is(l);
    for (std::string t; is >> t;) {
        try {
            v.push_back(std::stod(t));
        } catch (...) {
        }
    }
    return v;
}

void writeChannel(const std::string& c, const std::string& functions) {
    PolyMesh m = makeBoxMesh(10, 20, 1, {1, 0.1, 0.01});
    const char* names[6][2] = {{"inlet", "patch"}, {"outlet", "patch"},       {"walls", "wall"},
                               {"walls", "wall"},  {"frontAndBack", "empty"}, {"frontAndBack", "empty"}};
    for (std::size_t i = 0; i < m.patches.size(); ++i) {
        m.patches[i].name = names[i][0];
        m.patches[i].type = names[i][1];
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
    io::writePolyMesh(m, io::polyMeshDir(c));
    writeText(c + "/system/controlDict", header("dictionary", "system", "controlDict") +
                                             "application simpleFoam;\nstartFrom startTime;\nstartTime 0;\n"
                                             "stopAt endTime;\nendTime 3000;\ndeltaT 1;\nwriteControl timeStep;\n"
                                             "writeInterval 3000;\nwriteFormat ascii;\nwritePrecision 8;\n"
                                             "functions\n{\n" +
                                             functions + "}\n");
    writeText(c + "/system/fvSchemes",
              header("dictionary", "system", "fvSchemes") +
                  "ddtSchemes { default steadyState; }\ngradSchemes { default Gauss linear; }\n"
                  "divSchemes { default none; div(phi,U) bounded Gauss linearUpwind grad(U);\n"
                  "    div(phi,s) bounded Gauss upwind; div((nuEff*dev2(T(grad(U))))) Gauss linear; }\n"
                  "laplacianSchemes { default Gauss linear corrected; }\n"
                  "interpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n");
    const bool dp64 = vela::test::tol(1, 0) == 1;
    const std::string lsTol = dp64 ? "1e-10; maxIter 1000" : "1e-5; maxIter 50";
    writeText(c + "/system/fvSolution",
              header("dictionary", "system", "fvSolution") +
                  "solvers\n{\n    p { solver GAMG; smoother GaussSeidel; tolerance " + lsTol +
                  "; relTol 0.05; }\n"
                  "    \"U|s\" { solver smoothSolver; smoother symGaussSeidel; tolerance " +
                  lsTol + "; relTol 0.1; }\n}\n" + "SIMPLE { nNonOrthogonalCorrectors 0; consistent yes;" +
                  (dp64 ? " residualControl { p 1e-7; }" : "") + " }\nrelaxationFactors { equations { U 0.9; } }\n");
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
    writeText(c + "/0/s", header("volScalarField", "0", "s") +
                              "dimensions [0 0 0 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n"
                              "    inlet { type fixedValue; value uniform 1; }\n"
                              "    outlet { type zeroGradient; }\n"
                              "    walls { type zeroGradient; }\n    frontAndBack { type empty; }\n}\n");
}

void testChannel() {
    TempDir dir("foChannel");
    const std::string c = dir.str();
    writeChannel(c,
                 "    walls1 { type forces; patches (walls); rho rhoInf; rhoInf 2; CofR (0 0 0); }\n"
                 "    all1 { type forces; patches (\".*\"); rho rhoInf; rhoInf 2; CofR (0.5 0.05 0); }\n"
                 "    coeffs { type forceCoeffs; patches (wall); rho rhoInf; rhoInf 2; CofR (0 0 0);\n"
                 "        dragDir (1 0 0); liftDir (0 1 0); magUInf 1; lRef 1; Aref 0.01; }\n"
                 "    s1 { type scalarTransport; field s; D 1e-3; }\n"
                 "    info { type solverInfo; fields (U p s); }\n"
                 "    res { type residuals; fields (p U); }\n"
                 "    yp { type yPlus; writeControl writeTime; }\n"
                 "    wss { type wallShearStress; writeControl writeTime; }\n"
                 "    off { type forces; enabled false; patches (walls); rho rhoInf; rhoInf 1; }\n"
                 "    unknown { type noSuchFunctionObject; }\n");
    std::ostringstream log;
    solvers::SimpleSolver s(c, log);
    CHECK(s.run() == 0);
    if (vela::test::failures() || std::getenv("VELA_TEST_LOG")) std::fprintf(stderr, "%s\n", log.str().c_str());
    CHECK(s.functionObjects() && s.functionObjects()->size() == 8);
    bool reported = false;
    for (const auto& n : io::notices().list()) {
        reported = reported || (n.kind == io::NoticeKind::ignored && n.key == "functions/unknown" &&
                                n.message.find("noSuchFunctionObject") != std::string::npos);
    }
    CHECK(reported);
    // Every keyword of the implemented function objects was read.
    for (const auto& n : io::notices().list()) {
        if (n.kind == io::NoticeKind::unread && n.key.rfind("functions/", 0) == 0) {
            std::fprintf(stderr, "unread: %s\n", n.key.c_str());
            CHECK(false);
        }
    }
    const std::string t = s.runTime().timeName();
    const std::string pp = c + "/postProcessing/";
    const bool dp64 = vela::test::tol(1, 0) == 1;

    // Walls: viscous force rho * (dp/L) H/2 * 2 walls * L * depth = 2e-3
    // along x (to the wall-gradient discretisation error), no pressure
    // force along x.
    const auto wf = lastRow(pp + "walls1/0/force.dat");
    CHECK(wf.size() == 10);
    if (wf.size() == 10) {
        CHECK_NEAR(wf[7], 2e-3, 1e-4);  // viscous x
        CHECK_NEAR(wf[4], 0, 1e-12);    // pressure x
        CHECK_NEAR(wf[1], wf[4] + wf[7], 1e-15);
    }
    // All patches: momentum balance, total force ~ 0.
    const auto af = lastRow(pp + "all1/0/force.dat");
    CHECK(af.size() == 10);
    if (af.size() == 10) CHECK_NEAR(af[1], 0, vela::test::tol(1e-7, 1e-5));
    // Cd = Fx / (0.5 rhoInf magUInf^2 Aref).
    const auto cf = lastRow(pp + "coeffs/0/coefficient.dat");
    CHECK(cf.size() == 13);
    if (cf.size() == 13 && wf.size() == 10) CHECK_NEAR(cf[1], wf[1] / (0.5 * 2 * 1 * 0.01), 1e-6);

    // Scalar fed with 1 at the inlet fills the channel.
    const auto sv = io::readField(c + "/" + t + "/s");
    double smin = 1e300;
    for (double v : sv.internal) smin = std::min(smin, v);
    CHECK_NEAR(smin, 1, vela::test::tol(1e-6, 1e-3));

    // Wall shear stress G H/2 = 0.05, y+ = (dy/2) sqrt(0.05)/nu.
    const auto wl = lines(pp + "wss/0/wallShearStress.dat");
    CHECK(wl.size() == 3);
    if (wl.size() == 3) {
        CHECK(wl[0] == "# Wall shear stress");
        CHECK(wl[1] ==
              "# " + pad("Time", 14) + "\t" + pad("patch", 16) + "\t" + pad("min", 16) + "\t" + pad("max", 16));
        const auto w = lastRow(pp + "wss/0/wallShearStress.dat");
        CHECK(w.size() == 7);
        if (w.size() == 7) {
            CHECK_NEAR(std::abs(w[1]), 0.05, 2e-3);
            CHECK_NEAR(std::abs(w[4]), 0.05, 2e-3);
        }
    }
    const auto y = lastRow(pp + "yp/0/yPlus.dat");
    CHECK(y.size() == 4);
    if (y.size() == 4) CHECK_NEAR(y[3], 0.0025 * std::sqrt(0.05) / 0.01, 2e-3);
    CHECK(io::fileExists(c + "/" + t + "/yPlus") && io::fileExists(c + "/" + t + "/wallShearStress"));

    // Table layouts.
    const auto fl = lines(pp + "walls1/0/force.dat");
    CHECK(fl.size() > 4);
    if (fl.size() > 4) {
        CHECK(fl[0] == "# " + pad("Force", 14));
        CHECK(fl[1] == "# " + pad("CofR", 14) + ": (0.00000000e+00 0.00000000e+00 0.00000000e+00)");
        CHECK(fl[2] == "#");
        CHECK(fl[3] == "# " + pad("Time", 14) +
                           "\t(total_x total_y total_z)\t(pressure_x pressure_y pressure_z)"
                           "\t(viscous_x viscous_y viscous_z)");
        CHECK(fl[4].rfind(pad("1", 16) + "\t(", 0) == 0);
    }
    const auto il = lines(pp + "info/0/solverInfo.dat");
    CHECK(il.size() > 2);
    if (il.size() > 2) {
        CHECK(il[1].find("\tU_solver") != std::string::npos && il[1].find("\tUx_initial") != std::string::npos &&
              il[1].find("\tU_converged") != std::string::npos && il[1].find("\tp_solver") != std::string::npos &&
              il[1].find("\ts_iters") != std::string::npos);
        CHECK(il[2].find("\tsmoothSolver\t") != std::string::npos && il[2].find("\tGAMG\t") != std::string::npos);
    }
    const auto rl = lines(pp + "res/0/residuals.dat");
    CHECK(rl.size() > 2 && rl[1].find("\tUx") != std::string::npos);
    CHECK(!io::fileExists(pp + "off"));
    if (dp64) CHECK(log.str().find("SIMPLE solution converged in") != std::string::npos);
}

// fieldMinMax, probes, surfaceFieldValue, fieldAverage, vorticity and Q on
// the same channel (pressure 1 at the inlet, 0 at the outlet).
void testFieldFunctions() {
    TempDir dir("foFields");
    const std::string c = dir.str();
    writeChannel(
        c,
        "    mm { type fieldMinMax; fields (p U); }\n"
        "    pr { type probes; fields (p U); probeLocations ((0.52 0.0525 0.005) (5 5 5)); }\n"
        "    prc { type probes; interpolationScheme cellPoint; fields (p); probeLocations ((0.52 0.0525 0.005)); }\n"
        "    out { type surfaceFieldValue; regionType patch; name outlet; operation sum; fields (phi);\n"
        "        writeFields false; }\n"
        "    in { type surfaceFieldValue; regionType patch; name inlet; operation areaAverage; fields (p U);\n"
        "        writeFields false; }\n"
        "    avg { type fieldAverage; writeControl writeTime;\n"
        "        fields ( p { mean on; prime2Mean on; base iteration; } U { mean on; prime2Mean on; } ); }\n"
        "    vort { type vorticity; writeControl writeTime; }\n"
        "    q { type Q; writeControl writeTime; }\n"
        "    ln { type sets; writeControl writeTime; setFormat raw; interpolationScheme cell; fields (p U);\n"
        "        sets ( l1 { type midPoint; axis x; start (0 0.0525 0.005); end (1 0.0525 0.005); } ); }\n"
        "    sl { type streamLine; writeControl writeTime; setFormat raw; fields (p U); trackForward true;\n"
        "        lifeTime 1000; nSubCycle 2;\n"
        "        seedSampleSet { type cloud; axis x; points ((0.05 0.0525 0.005)); } }\n"
        "    sf { type surfaces; writeControl writeTime; surfaceFormat raw; fields (p);\n"
        "        surfaces ( in { type patch; patches (inlet); }\n"
        "            cut { type plane; planeType pointAndNormal; triangulate false;\n"
        "                pointAndNormalDict { point (0.52 0 0); normal (1 0 0); } } ); }\n");
    std::ostringstream log;
    solvers::SimpleSolver s(c, log);
    CHECK(s.run() == 0);
    if (vela::test::failures() || std::getenv("VELA_TEST_LOG")) std::fprintf(stderr, "%s\n", log.str().c_str());
    for (const auto& n : io::notices().list()) {
        if (n.key.rfind("functions/", 0) == 0 && n.kind != io::NoticeKind::defaulted) {
            std::fprintf(stderr, "notice: %s %s\n", n.key.c_str(), n.message.c_str());
            CHECK(false);
        }
    }
    const std::string t = s.runTime().timeName();
    const std::string pp = c + "/postProcessing/";

    // p: 0 at the outlet, 1 at the inlet (boundary values count).
    const auto mm = lines(pp + "mm/0/fieldMinMax.dat");
    CHECK(mm.size() > 3);
    if (mm.size() > 3) {
        CHECK(mm[0] == "# Field minima and maxima");
        CHECK(mm[1] == "# " + pad("Time", 14) + "\t" + pad("field", 16) + "\t" + pad("min", 16) + "\t" +
                           pad("location(min)", 16) + "\t" + pad("max", 16) + "\t" + pad("location(max)", 16));
        CHECK(mm[2].rfind(pad("1", 16) + "\t" + pad("mag(U)", 16) + "\t", 0) == 0);
        CHECK(mm[3].rfind(pad("1", 16) + "\t" + pad("p", 16) + "\t", 0) == 0);
    }
    const auto pm = lastRow(pp + "mm/0/fieldMinMax.dat");
    CHECK(pm.size() == 9);
    if (pm.size() == 9) {
        CHECK_NEAR(pm[1], 0, 1e-12);
        CHECK_NEAR(pm[2], 1, 1e-12);  // outlet face centre x
        CHECK_NEAR(pm[5], 1, 1e-12);
        CHECK_NEAR(pm[6], 0, 1e-12);  // inlet face centre x
    }

    // Probe in the cell centred at x = 0.55: p = 0.45; the other point is
    // outside the mesh.
    const auto pl = lines(pp + "pr/0/p");
    CHECK(pl.size() > 4);
    if (pl.size() > 4) {
        CHECK(pl[0] == "# Probe 0 (0.52 0.0525 0.005)");
        CHECK(pl[1] == "# Probe 1 (5 5 5)  # Not Found");
        CHECK(pl[2] == "#" + std::string(9, ' ') + "Probe" + std::string(15, ' ') + "0" + std::string(15, ' ') + "1");
        CHECK(pl[3] == "#" + std::string(10, ' ') + "Time");
        double t0 = 0, p0 = 0, p1 = 0;
        CHECK(std::sscanf(pl.back().c_str(), "%lf %lf %lf", &t0, &p0, &p1) == 3);
        CHECK_NEAR(p0, 0.45, 1e-3);
        CHECK(p1 == -1e300);
    }
    // cellPoint: linear pressure interpolated exactly, p = 1 - x.
    const auto pc = lines(pp + "prc/0/p");
    CHECK(pc.size() > 3);
    if (pc.size() > 3) {
        double t0 = 0, p0 = 0;
        CHECK(std::sscanf(pc.back().c_str(), "%lf %lf", &t0, &p0) == 2);
        CHECK_NEAR(p0, 0.48, 1e-3);
    }
    // The flow in equals the flow out; the inlet pressure is 1.
    const auto fo = lastRow(pp + "out/0/surfaceFieldValue.dat");
    const auto fi = lastRow(pp + "in/0/surfaceFieldValue.dat");
    CHECK(fo.size() == 2 && fi.size() == 5);
    if (fi.size() == 5) CHECK_NEAR(fi[1], 1, 1e-12);
    if (fo.size() == 2) CHECK(fo[1] > 0);
    const auto sl = lines(pp + "out/0/surfaceFieldValue.dat");
    CHECK(sl.size() > 4 && sl[0] == "# Region type : patch outlet" && sl[1] == "# " + pad("Faces", 14) + ": 20" &&
          sl[4] == "# " + pad("Time", 14) + "\tsum(phi)");
    for (const char* f : {"pMean", "pPrime2Mean", "UMean", "UPrime2Mean", "vorticity", "Q"}) {
        CHECK(io::fileExists(c + "/" + t + "/" + f));
    }
    // Line along the channel: the 10 cell midpoints, p from 0.95 to 0.05.
    const auto ll = lines(pp + "ln/" + t + "/l1_p.xy");
    CHECK(ll.size() == 10);
    if (ll.size() == 10) {
        double x = 0, pv = 0;
        CHECK(std::sscanf(ll[0].c_str(), "%lf %lf", &x, &pv) == 2);
        CHECK_NEAR(x, 0.05, 1e-6);
        CHECK_NEAR(pv, 0.95, 1e-3);
        CHECK(ll[0].find(" \t") != std::string::npos);
    }
    CHECK(io::fileExists(pp + "ln/" + t + "/l1_U.xy"));
    // Stream line along the channel axis: from the seed to the outlet, two
    // steps per cell (10 cells, the seed in the first one's middle, so 1 +
    // 2 * 9 + 1 samples), ending on the outlet with p = 0.
    {
        std::vector<std::string> rows;
        for (const auto& l : lines(pp + "sets/sl/" + t + "/track0_p.xy")) {
            if (!l.empty()) rows.push_back(l);
        }
        CHECK(rows.size() == 21);
        if (!rows.empty()) {
            double x = 0, pv = 1;
            CHECK(std::sscanf(rows.back().c_str(), "%lf %lf", &x, &pv) == 2);
            CHECK_NEAR(x, 1.0, 1e-9);
            CHECK_NEAR(pv, 0.0, 1e-6);
            CHECK(std::sscanf(rows.front().c_str(), "%lf %lf", &x, &pv) == 2);
            CHECK_NEAR(x, 0.05, 1e-6);
            CHECK_NEAR(pv, 0.95, 1e-3);
        }
    }
    // Plane at x = 0.52 through the cells centred at x = 0.55: p = 0.45.
    {
        const auto cr = lines(pp + "sf/" + t + "/p_cut.raw");
        CHECK(cr.size() > 2);
        if (cr.size() > 2) {
            CHECK(cr[0].rfind("# p  FACE_DATA ", 0) == 0);
            double x = 0, y = 0, z = 0, pv = 0;
            CHECK(std::sscanf(cr[2].c_str(), "%lf %lf %lf %lf", &x, &y, &z, &pv) == 4);
            CHECK_NEAR(x, 0.52, 1e-6);
            CHECK_NEAR(pv, 0.45, 1e-3);
        }
    }
    // Inlet patch: p = 1 on every face.
    const auto sr = lines(pp + "sf/" + t + "/p_in.raw");
    CHECK(sr.size() > 2);
    if (sr.size() > 2) {
        CHECK(sr[0].rfind("# p  FACE_DATA ", 0) == 0);
        CHECK(sr[1] == "# x  y  z  p");
        double x = 1, y = 0, z = 0, pv = 0;
        CHECK(std::sscanf(sr[2].c_str(), "%lf %lf %lf %lf", &x, &y, &z, &pv) == 4);
        CHECK_NEAR(x, 0.0, 1e-9);
        CHECK_NEAR(pv, 1.0, 1e-6);
    }
    const auto up = io::readField(c + "/" + t + "/UPrime2Mean");
    CHECK(up.className == "volSymmTensorField" && up.nComponents == 6);
}

void testBadInput() {
    TempDir dir("foBad");
    const std::string c = dir.str();
    writeChannel(c, "    f { type forces; patches (noSuchPatch); rho rhoInf; rhoInf 1; }\n");
    std::ostringstream log;
    solvers::SimpleSolver s(c, log);
    bool threw = false;
    try {
        s.run();
    } catch (const std::exception& e) {
        threw = std::string(e.what()).find("noSuchPatch") != std::string::npos;
    }
    CHECK(threw);

    TempDir dir2("foBad2");
    writeChannel(dir2.str(), "    f { type forces; patches (walls); rho rho; }\n");
    solvers::SimpleSolver s2(dir2.str(), log);
    threw = false;
    try {
        s2.run();
    } catch (const std::exception& e) {
        threw = std::string(e.what()).find("rhoInf") != std::string::npos;
    }
    CHECK(threw);

    // Options that would change the numbers stop the run with a named error.
    TempDir dir3("foBad3");
    writeChannel(dir3.str(),
                 "    f { type forceCoeffs; patches (walls); rho rhoInf; rhoInf 1; directForceDensity yes; }\n");
    solvers::SimpleSolver s3(dir3.str(), log);
    std::string code;
    try {
        s3.run();
    } catch (const io::UnsupportedError& e) {
        code = e.code();
    }
    CHECK(code == "forcesDirectForceDensity");
}

}  // namespace

int main() {
    testChannel();
    io::notices().clear();
    testFieldFunctions();
    testBadInput();
    return vela::test::failures() == 0 ? 0 : 1;
}
