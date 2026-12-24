// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// fvOptions and MRF building blocks on a box mesh: selections (cellZone,
// cellSet file, points), source and constraint kernels, porosity axes, and
// the MRF Coriolis term and relative fluxes. The OpenFOAM comparisons are in
// tests/fvOptions/openfoam_validation.sh.

#include <filesystem>
#include <sstream>

#include "../io/io_test_util.hpp"
#include "vela/fv/fv_context.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/mrf.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/mesh/box_mesh.hpp"

using namespace vela;
using vela::test::TempDir;
using vela::test::writeText;

namespace {

const double kTol = vela::test::tol(1e-13, 1e-5);
const std::string hdr = "FoamFile { version 2.0; format ascii; class dictionary; object fvOptions; }\n";

struct Setup {
    TempDir dir{"fvoptions"};
    PolyMesh pm = makeBoxMesh(4, 2, 2, {1, 0.5, 0.5});
    io::MeshExtras extras;
    FvMesh mesh{pm};
    fv::FvContext ctx{mesh};
    std::ostringstream log;
    double t = 0;
    fv::OptionsHost host{ctx,
                         pm,
                         extras,
                         dir.str(),
                         "0",
                         log,
                         [this] { return t; },
                         [] { return false; },
                         [](double x) { return std::to_string(x); },
                         scalar(1e-3)};
    Setup() {
        io::Zone z;
        z.name = "zone";
        z.labels = {1, 5, 9, 13};  // the x-index 1 column
        extras.cellZones.push_back(z);
        writeText(dir / "constant/polyMesh/sets/s1",
                  "FoamFile { version 2.0; format ascii; class cellSet; object s1; }\n2 ( 2 3 )\n");
    }
};

void testSemiImplicitAndConstraint() {
    Setup s;
    writeText(s.dir / "constant/fvOptions",
              hdr +
                  "a { type vectorSemiImplicitSource; selectionMode cellZone; cellZone zone; volumeMode specific;\n"
                  "    injectionRateSuSp { U ((2 0 0) -3); } }\n"
                  "b { type vectorFixedValueConstraint; selectionMode cellSet; cellSet s1;\n"
                  "    fieldValues { U (0 1 0); } }\n"
                  "c { type vectorSemiImplicitSource; timeStart 5; duration 1; selectionMode all;\n"
                  "    volumeMode absolute; injectionRateSuSp { U ((1 1 1) 0); } }\n");
    fv::FvOptions opts(s.host);
    CHECK(opts.options().size() == 3);
    fv::volVectorField U(s.ctx, "U", Vec3{1, 0, 0}, "zeroGradient");
    fv::fvVectorMatrix M(U);
    opts.addSup(M);
    opts.constrain(M);
    const auto src = M.source().toHost();
    std::vector<scalar> D(s.ctx.nCells());
    mem::copyBackendToHost(D.data(), M.ldu().diag().data(), sizeof(scalar) * D.size());
    const auto& V = s.mesh.hostGeometry().cellVolumes;
    // Zone cell: Su = 2 V in x, Sp = -3 explicit: + V*(-3)*Ux.
    CHECK_NEAR(src[5].x, V[5] * 2 - 3 * V[5] * 1, kTol);
    CHECK_NEAR(D[5], 0, kTol);
    // Constrained cells: source = diag * value (diag 0 here), psi fixed.
    const auto u = U.internal().toHost();
    CHECK_NEAR(u[2].y, 1, 0);
    CHECK_NEAR(u[3].x, 0, 0);
    // Outside the time window the third source does nothing.
    CHECK_NEAR(src[0].x, 0, 0);
    s.t = 5.5;
    fv::fvVectorMatrix M2(U);
    opts.addSup(M2);
    const auto src2 = M2.source().toHost();
    double vol = 0;
    for (double v : V) vol += v;
    CHECK_NEAR(src2[0].y, V[0] / vol, kTol);
}

// An "options" sub-dictionary holds the options; the top-level entries are
// only macros expanded into them (the injection tutorial's layout).
void testOptionsSubDict() {
    Setup s;
    writeText(s.dir / "constant/fvOptions",
              hdr +
                  "injector { timeStart 0; duration 10; selectionMode cellZone; cellZone zone; }\n"
                  "options\n{\n    src { type vectorSemiImplicitSource; $injector; volumeMode specific;\n"
                  "        injectionRateSuSp { U ((2 0 0) 0); } }\n}\n");
    fv::FvOptions opts(s.host);
    CHECK(opts.options().size() == 1);
    fv::volVectorField U(s.ctx, "U", Vec3{1, 0, 0}, "zeroGradient");
    fv::fvVectorMatrix M(U);
    opts.addSup(M);
    const auto src = M.source().toHost();
    const auto& V = s.mesh.hostGeometry().cellVolumes;
    CHECK_NEAR(src[5].x, V[5] * 2, kTol);
    CHECK_NEAR(src[0].x, 0, 0);
}

void testLimitAndPoints() {
    Setup s;
    writeText(s.dir / "system/fvOptions",
              hdr + "lim { type limitVelocity; selectionMode points; points ((0.1 0.1 0.1)); max 2; }\n");
    fv::FvOptions opts(s.host);
    fv::volVectorField U(s.ctx, "U", Vec3{3, 4, 0}, "zeroGradient");
    opts.correct(U);
    const auto u = U.internal().toHost();
    CHECK_NEAR(mag(u[0]), 2, kTol);  // the cell containing the point
    CHECK_NEAR(mag(u[1]), 5, kTol);  // untouched
    CHECK(fv::options_detail::findCell(s.host, Vec3{0.9, 0.4, 0.4}) == 15);
    CHECK(fv::options_detail::findCell(s.host, Vec3{2, 0, 0}) == -1);
}

void testCoordinateSystem() {
    io::Dictionary d;
    d.setText("origin", "(0 0 0)");
    io::Dictionary r;
    r.setText("type", "axes");
    r.setText("e1", "(1 1 0)");
    r.setText("e2", "(0 0 2)");
    d.set("rotation", r);
    Vec3 o, e1, e2, e3;
    fv::options_detail::readCoordinateSystem(d, o, e1, e2, e3);
    CHECK_NEAR(e1.x, std::sqrt(0.5), kTol);
    CHECK_NEAR(e2.z, 1, kTol);
    CHECK_NEAR(e3.x, std::sqrt(0.5), kTol);
    CHECK_NEAR(e3.y, -std::sqrt(0.5), kTol);
}

void testMRF() {
    Setup s;
    writeText(s.dir / "constant/MRFProperties",
              hdr + "MRF1 { cellZone zone; origin (0 0 0); axis (0 0 2); omega 3; nonRotatingPatches (yMin); }\n");
    fv::MRFZoneList mrf(s.host);
    CHECK(!mrf.empty());
    fv::volVectorField U(s.ctx, "U", Vec3{1, 0, 0}, "zeroGradient");
    fv::fvVectorMatrix M(U);
    mrf.addCoriolis(M);
    const auto src = M.source().toHost();
    const auto& V = s.mesh.hostGeometry().cellVolumes;
    // -V * (Omega x U) = -V * (0 0 3) x (1 0 0) = -V (0 3 0).
    CHECK_NEAR(src[1].y, -3 * V[1], kTol);
    CHECK_NEAR(src[0].y, 0, 0);
    fv::surfaceScalarField phi(s.ctx, "phi", scalar(0));
    mrf.makeRelative(phi);
    const auto p = phi.toHost();
    const auto& g = s.mesh.hostGeometry();
    int nInternal = 0;
    for (label f = 0; f < s.pm.nInternalFaces(); ++f) {
        const bool inZone = s.pm.owner[f] % 4 == 1 || s.pm.neighbour[f] % 4 == 1;
        const scalar expect = inZone ? -dot(cross(Vec3{0, 0, 3}, g.faceCentres[f]), g.faceAreas[f]) : 0;
        CHECK_NEAR(p[f], expect, kTol);
        nInternal += inZone;
    }
    CHECK(nInternal > 0);
    // Rotating walls (zMin of the zone cells): flux 0; non-rotating (yMin):
    // relative flux.
    for (const Patch& pt : s.pm.patches) {
        for (label k = 0; k < pt.size; ++k) {
            const label f = pt.start + k;
            if (s.pm.owner[f] % 4 != 1) continue;
            const scalar rel = -dot(cross(Vec3{0, 0, 3}, g.faceCentres[f]), g.faceAreas[f]);
            CHECK_NEAR(p[f], pt.name == "yMin" ? rel : 0, kTol);
        }
    }
}

// scalarCodedSource: codeAddSup, codeSetValue and codeCorrect compiled at
// run time into <case>/dynamicCode.
void testCodedSource() {
    Setup s;
    s.t = 2;
    writeText(s.dir / "constant/fvOptions",
              hdr +
                  "c { type scalarCodedSource; selectionMode cellZone; cellZone zone; fields (T); name testSrc;\n"
                  "    codeAddSup #{ const scalarField& V = mesh_.V(); scalarField& S = eqn.source();\n"
                  "        forAll(cells_, k) { const label i = cells_[k];\n"
                  "            S[i] += V[i]*mesh().time().value(); eqn.diag()[i] += V[i]*eqn.psi()[i]; } #};\n"
                  "    codeSetValue #{ eqn.source()[0] = 7; #};\n"
                  "    codeCorrect #{ field[1] = 3*V_; #};\n"
                  "}\n");
    fv::FvOptions opts(s.host);
    fv::volScalarField T(s.ctx, "T", scalar(4), "zeroGradient");
    fv::fvScalarMatrix M(T);
    opts.addSup(M);
    const auto& V = s.mesh.hostGeometry().cellVolumes;
    auto src = M.source().toHost();
    std::vector<scalar> D(s.ctx.nCells());
    mem::copyBackendToHost(D.data(), M.ldu().diag().data(), sizeof(scalar) * D.size());
    CHECK_NEAR(src[5], 2 * V[5], kTol);  // zone cell
    CHECK_NEAR(D[5], 4 * V[5], kTol);
    CHECK_NEAR(src[6], 0, 0);  // outside the zone
    opts.constrain(M);
    src = M.source().toHost();
    CHECK_NEAR(src[0], 7, 0);
    opts.correct(T);
    const auto t = T.internal().toHost();
    CHECK_NEAR(t[1], 3 * (V[1] + V[5] + V[9] + V[13]), kTol);
    CHECK_NEAR(t[2], 4, 0);
    CHECK(std::filesystem::exists(std::filesystem::path(s.dir.str()) / "dynamicCode" / "_vela" / "testSrc" / "code.C"));
}

}  // namespace

static void run() {
    testCodedSource();
    testSemiImplicitAndConstraint();
    testOptionsSubDict();
    testLimitAndPoints();
    testCoordinateSystem();
    testMRF();
}

VELA_TEST_MAIN(run)
