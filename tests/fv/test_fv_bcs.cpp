// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Function1 entries, the derived boundary conditions (flow-rate, total
// pressure, turbulence inlets, uniformFixedValue, fixedMean, wedge) and the
// 0.2 scheme additions. The full behaviour is validated against OpenFOAM in
// tests/solvers/openfoam_validation.sh; these are fast unit checks.
#include <unistd.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <memory>
#include <stdexcept>

#include "fv/fv_test_util.hpp"
#include "test_util.hpp"
#include "vela/fv/derived_patch_fields.hpp"
#include "vela/fv/function1.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

using namespace vela;
using namespace vela::fv;

namespace {

io::Dictionary dict(const std::string& text) { return io::parseDictionary(text, "<test>"); }

template <class F>
bool throws(F f) {
    try {
        f();
    } catch (const std::exception&) {
        return true;
    }
    return false;
}

void testFunction1() {
    const io::Dictionary d = dict(
        "a 5; b constant (1 2 3); c table ((0 0) (2 4));"
        "d { type table; values ((0 1) (1 3)); }"
        "e sine; eCoeffs { amplitude 2; frequency 0.25; scale 1; level 1; }"
        "g polynomial ((1 0) (2 1) (3 2));"
        "v table ((0 (0 0 0)) (1 (2 4 6)));"
        "s table ((0 1) (1 2)); "
        "r { type linearRamp; start 1; duration 2; }"
        "q { type quarterCosineRamp; duration 1; }");
    CHECK_NEAR(Function1<scalar>::New("a", d)->value(7), 5, 0);
    CHECK(Function1<scalar>::New("a", d)->isConstant());
    const Vec3 b = Function1<Vec3>::New("b", d)->value(0);
    CHECK(b.x == 1 && b.y == 2 && b.z == 3);
    auto c = Function1<scalar>::New("c", d);
    CHECK_NEAR(c->value(1), 2, vela::test::tol(1e-14, 1e-5));
    CHECK_NEAR(c->value(-1), 0, 0);  // clamp
    CHECK_NEAR(c->value(5), 4, 0);
    CHECK_NEAR(Function1<scalar>::New("d", d)->value(0.25), 1.5, vela::test::tol(1e-14, 1e-5));
    // 2 sin(2 pi 0.25 t) + 1 at t = 1: 3.
    CHECK_NEAR(Function1<scalar>::New("e", d)->value(1), 3, vela::test::tol(1e-12, 1e-5));
    CHECK_NEAR(Function1<scalar>::New("g", d)->value(2), 1 + 4 + 12, vela::test::tol(1e-12, 1e-5));
    const Vec3 v = Function1<Vec3>::New("v", d)->value(0.5);
    CHECK_NEAR(v.x, 1, vela::test::tol(1e-14, 1e-5));
    CHECK_NEAR(v.z, 3, vela::test::tol(1e-14, 1e-5));
    auto r = Function1<scalar>::New("r", d);
    CHECK_NEAR(r->value(0), 0, 0);
    CHECK_NEAR(r->value(2), 0.5, vela::test::tol(1e-14, 1e-5));
    CHECK_NEAR(r->value(9), 1, 0);
    CHECK_NEAR(Function1<scalar>::New("q", d)->value(1), 1, vela::test::tol(1e-14, 1e-5));
    CHECK_NEAR(Function1<scalar>::NewOrDefault("missing", d, 7)->value(0), 7, 0);

    const io::Dictionary rep = dict("t table ((0 0) (1 1)); outOfBounds repeat;");
    CHECK_NEAR(Function1<scalar>::New("t", rep)->value(2.25), 0.25, vela::test::tol(1e-12, 1e-5));
    const io::Dictionary err = dict("t table ((0 0) (1 1)); outOfBounds error;");
    CHECK(throws([&] { Function1<scalar>::New("t", err)->value(2); }));
    CHECK(throws([&] { Function1<scalar>::New("x", dict("x csvFile;")); }));
    {
        // tableFile: the table read from a file (absolute path here).
        const std::string file = "/tmp/vela_test_tablefile_" + std::to_string(::getpid());
        {
            std::ofstream os(file);
            os << "(\n (0 (1 0 0))\n (10 (3 0.5 0))\n)\n";
        }
        const io::Dictionary tf = dict("u tableFile; uCoeffs { file \"" + file + "\"; }");
        const Vec3 v = Function1<Vec3>::New("u", tf)->value(2.5);
        CHECK_NEAR(v.x, 1.5, vela::test::tol(1e-12, 1e-5));
        CHECK_NEAR(v.y, 0.125, vela::test::tol(1e-12, 1e-5));
        std::remove(file.c_str());
        CHECK(throws([&] { Function1<scalar>::New("x", dict("x tableFile; xCoeffs { file \"/nonexistent/t\"; }")); }));
    }
    CHECK(throws([&] { Function1<scalar>::New("x", dict("x table ((1 0) (0 1));")); }));

    // OpenFOAM v2412 step (1 on the closed interval) and expression.
    const io::Dictionary st = dict(
        "s { type step; start 2; duration 3; }"
        "e { type expression; expression #{ (arg() < 60) ? 273 : 308 #}; }"
        "f { type expression; expression \"time() >= 1 && !(time() > 2) ? 2*time() : -1\"; }"
        "v { type expression; expression #{ vector(arg(), 2, 3) #}; }");
    auto sf = Function1<scalar>::New("s", st);
    CHECK_NEAR(sf->value(1.9), 0, 0);
    CHECK_NEAR(sf->value(2), 1, 0);
    CHECK_NEAR(sf->value(5), 1, 0);
    CHECK_NEAR(sf->value(5.1), 0, 0);
    auto ef = Function1<scalar>::New("e", st);
    CHECK_NEAR(ef->value(59.9), 273, 0);
    CHECK_NEAR(ef->value(60), 308, 0);
    auto ff = Function1<scalar>::New("f", st);
    CHECK_NEAR(ff->value(0.5), -1, 0);
    CHECK_NEAR(ff->value(1.5), 3, 0);
    CHECK_NEAR(ff->value(2.5), -1, 0);
    const Vec3 ev = Function1<Vec3>::New("v", st)->value(4);
    CHECK(ev.x == 4 && ev.y == 2 && ev.z == 3);
    CHECK(throws([&] { Function1<scalar>::New("v", st)->value(0); }));
}

// Box [0,1]^3, 4x3x2 cells: xMin is the inlet (outward normal -x), xMax
// the outlet. U uniform (1 2 0) gives inflow on xMin and outflow on xMax.
struct Setup {
    test::Case c{makeBoxMesh(4, 3, 2)};
    std::unique_ptr<volVectorField> U;
    std::unique_ptr<surfaceScalarField> phi;
    Setup() {
        U = std::make_unique<volVectorField>(*c.ctx, "U", Vec3{1, 2, 0}, "fixedValue");
        auto f = fvc::flux(*U);
        phi = std::make_unique<surfaceScalarField>(*c.ctx, "phi");
        phi->values() = f.values().clone();
        c.ctx->registry().add(*U);
        c.ctx->registry().add(*phi);
    }
    label patch(const std::string& n) const { return c.ctx->patchIndex(n); }
    template <class T>
    std::vector<PatchFieldSpec<T>> specs(const std::string& patchName, const std::string& text) const {
        std::vector<PatchFieldSpec<T>> s(c.poly.patches.size());
        const label i = patch(patchName);
        s[i].dict = std::make_shared<io::Dictionary>(dict(text));
        s[i].type = s[i].dict->template get<std::string>("type");
        return s;
    }
    template <class T>
    std::vector<T> patchValues(const VolField<T>& f, const std::string& n) const {
        const Patch& p = c.poly.patches[patch(n)];
        const auto b = f.boundaryToHost();
        return std::vector<T>(b.begin() + (p.start - c.ctx->nInternalFaces()),
                              b.begin() + (p.start - c.ctx->nInternalFaces() + p.size));
    }
};

void testInletConditions() {
    Setup s;
    // Flow rate 0.5 through the unit-area xMin patch: U = (0.5 0 0).
    volVectorField U2(*s.c.ctx, "U2", std::vector<Vec3>(s.c.mesh->nCells(), Vec3{0, 0, 0}),
                      s.specs<Vec3>("xMin", "type flowRateInletVelocity; volumetricFlowRate constant 0.5;"));
    for (const Vec3& u : s.patchValues(U2, "xMin")) {
        CHECK_NEAR(u.x, 0.5, vela::test::tol(1e-12, 1e-5));
        CHECK_NEAR(u.y, 0, vela::test::tol(1e-12, 1e-5));
    }
    // surfaceNormalFixedValue: refValue -2 on xMax (outward +x): U = (-2 0 0).
    volVectorField U3(*s.c.ctx, "U3", std::vector<Vec3>(s.c.mesh->nCells(), Vec3{0, 0, 0}),
                      s.specs<Vec3>("xMax", "type surfaceNormalFixedValue; refValue uniform -2;"));
    for (const Vec3& u : s.patchValues(U3, "xMax")) CHECK_NEAR(u.x, -2, vela::test::tol(1e-12, 1e-5));
    // uniformFixedValue follows the time through updateCoeffs().
    volVectorField U4(*s.c.ctx, "U4", std::vector<Vec3>(s.c.mesh->nCells(), Vec3{0, 0, 0}),
                      s.specs<Vec3>("xMin", "type uniformFixedValue; uniformValue table ((0 (0 0 0)) (2 (4 0 0)));"));
    CHECK_NEAR(s.patchValues(U4, "xMin")[0].x, 0, 0);
    s.c.ctx->registry().setTime(1);
    U4.correctBoundaryConditions();
    CHECK_NEAR(s.patchValues(U4, "xMin")[0].x, 2, vela::test::tol(1e-12, 1e-5));
    s.c.ctx->registry().setTime(0);

    // Turbulence inlets on the inflow patch xMin: |U|^2 = 5.
    volScalarField k(
        *s.c.ctx, "k", std::vector<scalar>(s.c.mesh->nCells(), 1),
        s.specs<scalar>("xMin", "type turbulentIntensityKineticEnergyInlet; intensity 0.1; value uniform 1;"));
    s.c.ctx->registry().add(k);
    k.correctBoundaryConditions();
    for (scalar v : s.patchValues(k, "xMin")) CHECK_NEAR(v, 1.5 * 0.01 * 5, vela::test::tol(1e-12, 1e-5));
    volScalarField eps(*s.c.ctx, "epsilon", std::vector<scalar>(s.c.mesh->nCells(), 1),
                       s.specs<scalar>("xMin",
                                       "type turbulentMixingLengthDissipationRateInlet; mixingLength 0.01; "
                                       "value uniform 1;"));
    eps.correctBoundaryConditions();
    const double kb = 0.075;
    for (scalar v : s.patchValues(eps, "xMin"))
        CHECK_NEAR(v, std::pow(0.09, 0.75) * std::pow(kb, 1.5) / 0.01, vela::test::tol(1e-10, 1e-5));
    volScalarField om(*s.c.ctx, "omega", std::vector<scalar>(s.c.mesh->nCells(), 1),
                      s.specs<scalar>("xMin",
                                      "type turbulentMixingLengthFrequencyInlet; mixingLength 0.01; "
                                      "value uniform 1;"));
    om.correctBoundaryConditions();
    for (scalar v : s.patchValues(om, "xMin"))
        CHECK_NEAR(v, std::sqrt(kb) / (std::pow(0.09, 0.25) * 0.01), vela::test::tol(1e-9, 1e-5));
    // On the outflow patch the same conditions are zero gradient.
    volScalarField k2(
        *s.c.ctx, "k2", std::vector<scalar>(s.c.mesh->nCells(), 3),
        s.specs<scalar>("xMax", "type turbulentIntensityKineticEnergyInlet; intensity 0.1; value uniform 1;"));
    k2.correctBoundaryConditions();
    for (scalar v : s.patchValues(k2, "xMax")) CHECK_NEAR(v, 3, vela::test::tol(1e-12, 1e-5));
    s.c.ctx->registry().remove("k");

    // Wrong field rank and missing settings are errors.
    CHECK(throws([&] {
        volScalarField bad(*s.c.ctx, "bad", std::vector<scalar>(s.c.mesh->nCells(), 0),
                           s.specs<scalar>("xMin", "type flowRateInletVelocity; volumetricFlowRate 1;"));
    }));
    CHECK(throws([&] {
        volVectorField bad(*s.c.ctx, "bad", std::vector<Vec3>(s.c.mesh->nCells(), Vec3{}),
                           s.specs<Vec3>("xMin", "type flowRateInletVelocity;"));
    }));
}

void testPressureConditions() {
    Setup s;
    // totalPressure: p0 on outflow, p0 - |U|^2/2 on inflow.
    auto spec = s.specs<scalar>("xMin", "type totalPressure; p0 uniform 10; value uniform 10;");
    {
        auto more = s.specs<scalar>("xMax", "type totalPressure; p0 uniform 10; value uniform 10;");
        spec[s.patch("xMax")] = more[s.patch("xMax")];
    }
    volScalarField p(*s.c.ctx, "p", std::vector<scalar>(s.c.mesh->nCells(), 0), spec);
    CHECK(!p.needReference());
    p.correctBoundaryConditions();
    for (scalar v : s.patchValues(p, "xMin")) CHECK_NEAR(v, 10 - 2.5, vela::test::tol(1e-12, 1e-5));
    for (scalar v : s.patchValues(p, "xMax")) CHECK_NEAR(v, 10, vela::test::tol(1e-12, 1e-5));
    // uniformTotalPressure: the same with p0 a Function1 of time (10 at t 0).
    volScalarField pu(*s.c.ctx, "pu", std::vector<scalar>(s.c.mesh->nCells(), 0),
                      s.specs<scalar>("xMin", "type uniformTotalPressure; p0 table ((0 10) (1 20));"));
    for (scalar v : s.patchValues(pu, "xMin")) CHECK_NEAR(v, 10, vela::test::tol(1e-12, 1e-5));
    pu.correctBoundaryConditions();
    for (scalar v : s.patchValues(pu, "xMin")) CHECK_NEAR(v, 10 - 2.5, vela::test::tol(1e-12, 1e-5));

    // fixedMean: cell values 3 scaled to the mean 1.
    volScalarField q(*s.c.ctx, "q", std::vector<scalar>(s.c.mesh->nCells(), 3),
                     s.specs<scalar>("xMax", "type fixedMean; meanValue constant 1; value uniform 0;"));
    q.correctBoundaryConditions();
    for (scalar v : s.patchValues(q, "xMax")) CHECK_NEAR(v, 1, vela::test::tol(1e-12, 1e-5));
    // ... and offset when the mean is far from the target (0 -> 2).
    volScalarField z(*s.c.ctx, "z", std::vector<scalar>(s.c.mesh->nCells(), 0),
                     s.specs<scalar>("xMax", "type fixedMean; meanValue 2; value uniform 0;"));
    z.correctBoundaryConditions();
    for (scalar v : s.patchValues(z, "xMax")) CHECK_NEAR(v, 2, vela::test::tol(1e-12, 1e-5));
    // ... and, without a value entry, evaluated at construction (OpenFOAM
    // 13): the face values are the scaled cell values before any update.
    volScalarField w(*s.c.ctx, "w", std::vector<scalar>(s.c.mesh->nCells(), 3),
                     s.specs<scalar>("xMax", "type fixedMean; meanValue constant 1;"));
    for (scalar v : s.patchValues(w, "xMax")) CHECK_NEAR(v, 1, vela::test::tol(1e-12, 1e-5));

    // pressureInletOutletVelocity: zero gradient on outflow, normal
    // component only on inflow.
    auto us = s.specs<Vec3>("xMin", "type pressureInletOutletVelocity; value uniform (0 0 0);");
    {
        auto more = s.specs<Vec3>("xMax", "type pressureInletOutletVelocity; value uniform (0 0 0);");
        us[s.patch("xMax")] = more[s.patch("xMax")];
    }
    volVectorField U(*s.c.ctx, "Uio", std::vector<Vec3>(s.c.mesh->nCells(), Vec3{1, 2, 0}), us);
    U.correctBoundaryConditions();
    for (const Vec3& u : s.patchValues(U, "xMin")) {
        CHECK_NEAR(u.x, 1, vela::test::tol(1e-12, 1e-5));
        CHECK_NEAR(u.y, 0, vela::test::tol(1e-12, 1e-5));
    }
    for (const Vec3& u : s.patchValues(U, "xMax")) CHECK_NEAR(u.y, 2, vela::test::tol(1e-12, 1e-5));
}

void testWedgeGeometry() {
    const double a = 2.5 * test::pi / 180;
    const Vec3 n{0, scalar(-std::sin(a)), scalar(std::cos(a))};
    Tensor fT, cT;
    wedgeTransforms(n, fT, cT);
    const Vec3 c = dot(fT, Vec3{0, 0, 1});
    CHECK_NEAR(c.y, n.y, vela::test::tol(1e-14, 1e-5));
    CHECK_NEAR(c.z, n.z, vela::test::tol(1e-14, 1e-5));
    // cellT rotates by the full wedge angle.
    CHECK_NEAR(cT.yy, std::cos(2 * a), vela::test::tol(1e-14, 1e-5));
    const Tensor R = rotationTensor(Vec3{1, 0, 0}, Vec3{0, 1, 0});
    const Vec3 r = dot(R, Vec3{1, 0, 0});
    CHECK_NEAR(r.y, 1, vela::test::tol(1e-14, 1e-5));
    CHECK_NEAR(r.x, 0, vela::test::tol(1e-14, 1e-5));
}

std::vector<scalar> spanToHost(Span<const scalar> s) {
    std::vector<scalar> h(static_cast<std::size_t>(s.size()));
    mem::copyBackendToHost(h.data(), s.data(), h.size() * sizeof(scalar));
    return h;
}

void testSchemes() {
    auto d = parseDivScheme("Gauss vanAlbada");
    CHECK(d.interp.kind == Interp::vanAlbada && d.interp.isTVD());
    CHECK(parseDivScheme("Gauss QUICK").interp.kind == Interp::QUICK);
    d = parseDivScheme("Gauss SFCDV");
    CHECK(d.interp.kind == Interp::SFCD && d.interp.vectorLimiter && d.interp.isTVD());
    CHECK(parseDivScheme("Gauss SuperBee").interp.kind == Interp::SuperBee);
    CHECK(parseDivScheme("Gauss UMISTV").interp.kind == Interp::UMIST);
    d = parseDivScheme("Gauss midPoint");
    CHECK(d.interp.kind == Interp::midPoint && !d.interp.isTVD());
    CHECK(throws([] { parseDivScheme("Gauss QUICK01"); }));  // no 01 form in OpenFOAM
    d = parseDivScheme("bounded Gauss linearUpwindV grad(U)");
    CHECK(d.interp.kind == Interp::linearUpwind && d.interp.vectorLimiter && d.interp.gradName == "grad(U)");
    const DdtScheme cn = parseDdtScheme("CrankNicolson 0.9");
    CHECK(cn.kind == DdtScheme::Kind::CrankNicolson && cn.psi == scalar(0.9));
    CHECK(throws([] { parseDdtScheme("CrankNicolson 2"); }));
    test::Case c(makeBoxMesh(2, 2, 2));
    volScalarField T(*c.ctx, "T", scalar(1));
    // First step: Euler. Second step: coef 1 + psi and the off-centred ddt0
    // of the first step, D = 1.9 (T - T0)/dt - 0.9 (T0 - T00)/dt0.
    T.storeOldTime();
    const scalar dt = 0.1;
    {
        auto M = fvm::ddt(T, dt, cn, dt);
        const auto dg = spanToHost(static_cast<const FvMatrix<scalar>&>(M).ldu().diag());
        const auto sr = M.source().toHost();
        const scalar V = c.ctx->mesh().hostGeometry().cellVolumes[0];
        CHECK_NEAR(dg[0], V / dt, vela::test::tol(1e-12, 1e-5));
        CHECK_NEAR(sr[0], V / dt * 1, vela::test::tol(1e-12, 1e-5));
    }
    T.internal() = Array<scalar>(std::vector<scalar>(static_cast<std::size_t>(c.ctx->nCells()), scalar(2)));
    T.storeOldTime();
    {
        auto M = fvm::ddt(T, dt, cn, dt);
        const auto dg = spanToHost(static_cast<const FvMatrix<scalar>&>(M).ldu().diag());
        const auto sr = M.source().toHost();
        const scalar V = c.ctx->mesh().hostGeometry().cellVolumes[0];
        CHECK_NEAR(dg[0], scalar(1.9) * V / dt, vela::test::tol(1e-12, 1e-5));
        CHECK_NEAR(sr[0], V * (scalar(1.9) / dt * 2 + scalar(0.9) * (2 - 1) / dt), vela::test::tol(1e-11, 1e-4));
        // As in OpenFOAM v1912, a second assembly in the same step (another
        // PIMPLE outer corrector) advances ddt0 again:
        // ddt0 = (T0 - T00)/dt0 - 0.9 ddt0 = 0.1/dt.
        auto M2 = fvm::ddt(T, dt, cn, dt);
        const auto sr2 = M2.source().toHost();
        CHECK_NEAR(sr2[0], V * (scalar(1.9) / dt * 2 + scalar(0.9) * scalar(0.1) / dt), vela::test::tol(1e-11, 1e-4));
    }
    // linearUpwindV is for vectors only.
    volVectorField U(*c.ctx, "U", Vec3{1, 0, 0}, "fixedValue");
    const auto phi = fvc::flux(U);
    CHECK(throws([&] { fvm::div(phi, T, parseDivScheme("Gauss linearUpwindV grad(T)")); }));
    // On a uniform field the limited correction vanishes: same matrix as upwind.
    auto a = fvm::div(phi, U, parseDivScheme("Gauss linearUpwindV grad(U)"));
    auto b = fvm::div(phi, U, parseDivScheme("Gauss upwind"));
    const auto ha = a.H().toHost(), hb = b.H().toHost();
    for (std::size_t i = 0; i < ha.size(); ++i) CHECK_NEAR(ha[i].x, hb[i].x, vela::test::tol(1e-12, 1e-5));
}

// codedFixedValue: the code is compiled with the system compiler into
// <case>/dynamicCode (here a temporary directory).
void testCodedFixedValue() {
    namespace fs = std::filesystem;
    const fs::path dir = fs::temp_directory_path() / ("vela_coded_test_" + std::to_string(::getpid()));
    fs::create_directories(dir);
    const std::string savedCase = io::notices().caseDir();
    io::notices().setCaseDir(dir.string());
    Setup s;
    s.c.ctx->registry().setTime(2);
    // Vector: Cf * t + adjacent cell value, using localCode and Info.
    volVectorField U(*s.c.ctx, "Uc", std::vector<Vec3>(s.c.mesh->nCells(), Vec3{0, 0, 3}),
                     s.specs<Vec3>("xMin",
                                   "type codedFixedValue; name testVector; value uniform (0 0 0);"
                                   "localCode #{ static scalar twice(scalar x) { return 2*x; } #};"
                                   "code #{ Info << \"coded \" << this->patch().name() << endl;"
                                   " operator==(this->patch().Cf()*this->db().time().value()"
                                   " + patchInternalField() + vector(twice(0.5), 0, 0)); #};"));
    U.correctBoundaryConditions();
    const Patch& p = s.c.poly.patches[s.patch("xMin")];
    const auto& g = s.c.mesh->hostGeometry();
    const auto vals = s.patchValues(U, "xMin");
    for (label i = 0; i < p.size; ++i) {
        const Vec3 cf = g.faceCentres[p.start + i];
        CHECK_NEAR(vals[i].x, 2 * cf.x + 1, vela::test::tol(1e-12, 1e-5));
        CHECK_NEAR(vals[i].y, 2 * cf.y, vela::test::tol(1e-12, 1e-5));
        CHECK_NEAR(vals[i].z, 2 * cf.z + 3, vela::test::tol(1e-12, 1e-5));
    }
    CHECK(fs::exists(dir / "dynamicCode" / "_vela" / "testVector" / "code.C"));

    // Scalar: the patch area through a reduction (the unit xMin face).
    volScalarField q(*s.c.ctx, "q", std::vector<scalar>(s.c.mesh->nCells(), 0),
                     s.specs<scalar>("xMin",
                                     "type codedFixedValue; name testScalar; value uniform 0;"
                                     "code #{ operator==(gSum(this->patch().magSf())); #};"));
    q.correctBoundaryConditions();
    for (scalar v : s.patchValues(q, "xMin")) CHECK_NEAR(v, 1, vela::test::tol(1e-12, 1e-5));

    // codedMixed: refValue, refGrad and valueFraction from the code; the
    // value is f*refValue + (1 - f)*(cell value + refGrad/deltaCoeffs).
    volScalarField m(*s.c.ctx, "m", std::vector<scalar>(s.c.mesh->nCells(), 2),
                     s.specs<scalar>("xMin",
                                     "type codedMixed; name testMixed; refValue uniform 0;"
                                     "refGradient uniform 0; valueFraction uniform 0; value uniform 0;"
                                     "code #{ this->refValue() = 10.0; this->refGrad() = 0*patch().deltaCoeffs();"
                                     " this->valueFraction() = 0.25; #};"));
    m.correctBoundaryConditions();
    for (scalar v : s.patchValues(m, "xMin")) CHECK_NEAR(v, 0.25 * 10 + 0.75 * 2, vela::test::tol(1e-12, 1e-5));

    // A size mismatch at run time and code that does not compile both stop.
    CHECK(throws([&] {
        volScalarField b(*s.c.ctx, "b", std::vector<scalar>(s.c.mesh->nCells(), 0),
                         s.specs<scalar>("xMin",
                                         "type codedFixedValue; name testSize; value uniform 0;"
                                         "code #{ operator==(scalarField(1, 1.0)); #};"));
        b.correctBoundaryConditions();
    }));
    CHECK(throws([&] {
        volScalarField b(*s.c.ctx, "b", std::vector<scalar>(s.c.mesh->nCells(), 0),
                         s.specs<scalar>("xMin",
                                         "type codedFixedValue; name testBad; value uniform 0;"
                                         "code #{ this is not C++ #};"));
    }));
    // VELA_ALLOW_SYSTEM_OPERATIONS=0 forbids coded conditions.
    ::setenv("VELA_ALLOW_SYSTEM_OPERATIONS", "0", 1);
    bool refused = false;
    try {
        volScalarField b(*s.c.ctx, "b", std::vector<scalar>(s.c.mesh->nCells(), 0),
                         s.specs<scalar>("xMin",
                                         "type codedFixedValue; name testScalar; value uniform 0;"
                                         "code #{ operator==(1.0); #};"));
    } catch (const io::UnsupportedError& e) {
        refused = e.code() == "coded";
    }
    CHECK(refused);
    ::unsetenv("VELA_ALLOW_SYSTEM_OPERATIONS");
    s.c.ctx->registry().setTime(0);
    io::notices().setCaseDir(savedCase);
    std::error_code ec;
    fs::remove_all(dir, ec);
}

void run() {
    testCodedFixedValue();
    testFunction1();
    testInletConditions();
    testPressureConditions();
    testWedgeGeometry();
    testSchemes();
}

}  // namespace

VELA_TEST_MAIN(run)
