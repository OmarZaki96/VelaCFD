// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// faSavageHutterFoam, the solver of OpenFOAM v1912's avalanche module
// (Rauter and Tukovic 2018). Per time step and outer iteration:
//   pb   = rho (g h & n) - rho xi (ndiv(phi2s, Us) & n)   [ - ngrad(pb h/2) & n
//          with pressureFeedback ], bounded below by 0;
//   Us:  ddt(h, Us) + xi div(phi2s, Us) + tauSc + Sp(tauSp, Us)
//          == gs h - grad(pb h / (2 rho)),
//        with the friction model's tauSc and tauSp (dry faces fixed at zero
//        with explicitDryAreas);
//   tau  = rho (tauSc + tauSp Us);  phis = interpolate(Us) & Le;
//   h:   ddt(h) + div(phis, h) == Sm - Sp(Sd/(h + SMALL), h),
//        phi2s = the h equation's flux, h bounded below by hmin;
//   hentrain: ddt(hentrain) == Sd - Sp(Sm/(hentrain + SMALL), hentrain).
// The outer loop runs until both initial residuals are below hResidualMax
// and UsResidualMax (after minCorrectors iterations, at most
// nOuterCorrectors), then once more without relaxation.
//
// v1912 facts this follows:
//   - finite-area backward ddt decides per field: the first step after the
//     start (whose old-old level is a copy of the old one) is Euler-like
//     (deltaT0 = GREAT = 1e15 in the coefficients), backward after that;
//     ddt(h, Us) uses the levels of Us for the test;
//   - flat relaxationFactors relax equations only (fields only for names
//     starting with p or rho), so h.relax() is a no-op there;
//   - h = max(h, hmin) leaves fixedValue patch values alone;
//   - the explicitDryAreas treatment (diag < 1e-8) sets the row's diagonal
//     to 1 and its source to zero and removes the face's column from the
//     other rows; the row's own off-diagonal coefficients stay;
//   - X_0 is written for the backward fields (their old-old level exists).

#include "vela/solvers/savage_hutter.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <ostream>
#include <stdexcept>

#include "fa_solver_common.hpp"
#include "vela/fa/fa_io.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"

namespace vela::solvers {

using namespace vela::fa;  // P3 operators
using namespace fa_common;

namespace {

constexpr const char* kApp = "faSavageHutterFoam";
constexpr double kGreat = 1.0e15;  // OpenFOAM's GREAT (double)

// A value of an area field: internal face (p < 0) or boundary value.
struct Ix {
    int p;
    std::size_t i;
};
template <class T>
T& at(AreaField<T>& f, Ix k) {
    return k.p < 0 ? f.internal[k.i] : f.bf[static_cast<std::size_t>(k.p)].value[k.i];
}
template <class T>
const T& at(const AreaField<T>& f, Ix k) {
    return k.p < 0 ? f.internal[k.i] : f.bf[static_cast<std::size_t>(k.p)].value[k.i];
}
// Every internal and boundary value of fields shaped like `f`.
template <class T, class Fn>
void forAllValues(const AreaField<T>& f, Fn fn) {
    for (std::size_t i = 0; i < f.internal.size(); ++i) fn(Ix{-1, i});
    for (std::size_t p = 0; p < f.bf.size(); ++p)
        for (std::size_t i = 0; i < f.bf[p].value.size(); ++i) fn(Ix{static_cast<int>(p), i});
}
inline double pos(double x) { return x > 0 ? 1.0 : 0.0; }  // OpenFOAM pos(): strictly positive

// A dimensioned coefficient of a dictionary ("name [dims] value", "[dims]
// value" or "value").
double coeff(const io::Dictionary& d, const std::string& key) { return readDimensionedDouble(d, key); }

// The finite-area backward ddt coefficients (backwardFaDdtScheme).
struct Backward {
    double rDeltaT, coefft, coefft00, coefft0;
    Backward(double deltaT, double deltaT0) {
        rDeltaT = 1.0 / deltaT;
        coefft = 1 + deltaT / (deltaT + deltaT0);
        coefft00 = deltaT * deltaT / (deltaT0 * (deltaT + deltaT0));
        coefft0 = coefft + coefft00;
    }
};

// fam::ddt(psi): Euler, or backward with the old-old level.
template <class T>
FaMatrix<T> famDdt(AreaField<T>& psi, const std::vector<T>& old, const std::vector<T>& oldOld, double dt, double dt0,
                   bool backward) {
    FaMatrix<T> a(psi);
    const FaMesh& m = *psi.mesh;
    if (!backward) {
        const double rDeltaT = 1.0 / dt;
        for (std::size_t i = 0; i < a.diag.size(); ++i) {
            a.diag[i] = rDeltaT * m.S[i];
            a.source[i] = rDeltaT * old[i] * m.S[i];
        }
        return a;
    }
    const Backward c(dt, dt0);
    for (std::size_t i = 0; i < a.diag.size(); ++i) {
        a.diag[i] = (c.coefft * c.rDeltaT) * m.S[i];
        a.source[i] = (c.rDeltaT * m.S[i]) * (c.coefft0 * old[i] - c.coefft00 * oldOld[i]);
    }
    return a;
}

// fam::ddt(rho, psi) with an area-field rho.
template <class T>
FaMatrix<T> famDdt(const std::vector<double>& rho, const std::vector<double>& rhoOld,
                   const std::vector<double>& rhoOldOld, AreaField<T>& psi, const std::vector<T>& old,
                   const std::vector<T>& oldOld, double dt, double dt0, bool backward) {
    FaMatrix<T> a(psi);
    const FaMesh& m = *psi.mesh;
    if (!backward) {
        const double rDeltaT = 1.0 / dt;
        for (std::size_t i = 0; i < a.diag.size(); ++i) {
            a.diag[i] = rDeltaT * rho[i] * m.S[i];
            a.source[i] = rDeltaT * rhoOld[i] * old[i] * m.S[i];
        }
        return a;
    }
    const Backward c(dt, dt0);
    for (std::size_t i = 0; i < a.diag.size(); ++i) {
        a.diag[i] = ((c.coefft * c.rDeltaT) * rho[i]) * m.S[i];
        a.source[i] =
            (c.rDeltaT * m.S[i]) * ((c.coefft0 * rhoOld[i]) * old[i] - (c.coefft00 * rhoOldOld[i]) * oldOld[i]);
    }
    return a;
}

// faMatrix *= scalar.
template <class T>
void scale(FaMatrix<T>& a, double s) {
    for (double& x : a.diag) x *= s;
    for (double& x : a.upper) x *= s;
    for (double& x : a.lower) x *= s;
    for (T& x : a.source) x = s * x;
    for (T& x : a.internalCoeffs) x = s * x;
    for (T& x : a.boundaryCoeffs) x = s * x;
}

// solution::fieldRelaxationFactor of faSolution: the "fields" sub-dictionary,
// or, in the flat (backward-compatible) form, only names starting with p or
// rho. 0 when not relaxed.
double fieldRelaxation(const io::Dictionary& faSolution, const std::string& field) {
    const io::Entry* r = faSolution.findEntry("relaxationFactors");
    if (!r || !r->isDict()) return 0;
    const io::Dictionary& d = r->dict();
    if (d.found("fields") || d.found("equations")) {
        const io::Entry* f = d.findEntry("fields");
        if (!f || !f->isDict()) return 0;
        if (f->dict().found(field)) return f->dict().get<double>(field);
        if (f->dict().found("default")) return f->dict().get<double>("default");
        return 0;
    }
    if (field.rfind("p", 0) != 0 && field.rfind("rho", 0) != 0) return 0;
    if (d.found(field)) return d.get<double>(field);
    return 0;
}

}  // namespace

// Friction, entrainment and deposition models.
struct SavageHutterSolver::Models {
    std::string friction, entrainment, deposition;
    double rho = 0, u0 = 0, h0 = 0;
    // Friction coefficients.
    double d = 0, rhop = 0, mus = 0, mu2 = 0, I0 = 0;                      // MuI
    double mu = 0, xiV = 0;                                                // Voellmy (mu, xi), kt (mu)
    double chi = 0;                                                        // kt
    double nMS = 0, gMS = 0;                                               // ManningStrickler
    double Cf = 0, gDW = 0;                                                // DarcyWeisbach
    double L = 0, beta = 0, zeta1 = 0, zeta2 = 0, zeta3 = 0, gammaPF = 0;  // PoliquenForterre
    // Entrainment coefficients.
    double eb = 0, htrigger = 0, tauc = 0, muMed = 0, relax = 1, kappa = 0;
    // Deposition coefficients.
    double ud = 0, ad = 0;
    AreaField<double> tauSp, Sm, Sd, muField;
    AreaField<P3> tauSc;
};

SavageHutterSolver::~SavageHutterSolver() = default;

SavageHutterSolver::SavageHutterSolver(const std::string& caseDir, std::ostream& log) : log_(log), case_(caseDir) {
    cpu0_ = cpuNow();
    const io::ControlDict& control = case_.control();
    precision_ = control.writePrecision;
    if (control.dict.found("functions")) {
        const io::Entry* f = control.dict.findEntry("functions");
        if (f && f->isDict() && !f->dict().keys().empty()) io::refuse(kApp, "function objects");
    }
    const io::TimeDir t0 = io::startTimeDir(case_.dataDir(), control);
    log_ << "Create time\n\n";
    time_ = startRunTime(case_, t0);
    log_ << "Create mesh for time = " << t0.name << "\n\n";
    // slopeMesh writes internal faces not sorted by owner; only the area
    // mesh is solved on.
    polyMesh_ = &case_.readMesh(false);
    mesh_ = std::make_unique<FaMesh>(FaMesh::read(case_.dataDir()));
    const FaMesh& m = *mesh_;
    if (m.hasProcessorPatches()) io::refuse(kApp, "decomposed cases");
    readSystemDict(case_, "faSchemes", faSchemes_);
    readSystemDict(case_, "faSolution", faSolution_);
    readSchemeDefaults(faSchemes_);
    readSolutionCommon(faSolution_);
    readSolutionCommon(case_.fvSolution());
    readSchemes();

    // readGravitationalAcceleration.H
    log_ << "\nReading g\n";
    {
        const std::string gFile = case_.constantDir() + "/g";
        static thread_local io::Dictionary gd;
        gd = io::readDictionary(gFile, case_.parseOptions());
        io::notices().watch(gd, gFile, {{"dimensions", io::UnreadLevel::silent}});
        g_ = gd.get<P3>("value");
    }

    // createFaFields.H
    log_ << "Reading field h\n";
    h_ = readAreaField<double>(case_.dataDir(), t0.name, "h", m);
    log_ << "Reading field Us\n";
    Us_ = readAreaField<P3>(case_.dataDir(), t0.name, "Us", m);
    for (const PatchField<double>& pf : h_.bf)
        if (pf.kind == BcKind::InletOutlet) io::refuse(kApp, "field h: inletOutlet patches");
    for (const PatchField<P3>& pf : Us_.bf)
        if (pf.kind == BcKind::InletOutlet) io::refuse(kApp, "field Us: inletOutlet patches");
    if (!readEdgeScalarField(case_.dataDir(), t0.name, "phis", m, phis_)) {
        const EdgeField<P3> Ue = interpolate(Us_);
        phis_.resize(Ue.size());
        for (std::size_t e = 0; e < Ue.size(); ++e) phis_[e] = dot(Ue[e], m.Le[e]);
    }
    if (!readEdgeScalarField(case_.dataDir(), t0.name, "phi2s", m, phi2s_)) {
        AreaField<P3> hU(m, "(h*Us)", Us_.dims, P3{0, 0, 0});
        forAllValues(hU, [&](Ix k) { at(hU, k) = at(h_, k) * at(Us_, k); });
        const EdgeField<P3> Ue = interpolate(hU);
        phi2s_.resize(Ue.size());
        for (std::size_t e = 0; e < Ue.size(); ++e) phi2s_[e] = dot(Ue[e], m.Le[e]);
    }
    // faceAreaNormals: the boundary values are the edge normals.
    n_ = AreaField<P3>(m, "faceAreaNormals", dimsOf({}), P3{0, 0, 0});
    n_.internal = m.Nf;
    for (std::size_t p = 0; p < n_.bf.size(); ++p)
        for (std::size_t i = 0; i < n_.bf[p].value.size(); ++i) n_.bf[p].value[i] = m.Ne[n_.edgeOf(p, i)];
    gn_ = AreaField<double>(m, "gn", dimsOf({0, 1, -2}), 0.0);
    gs_ = AreaField<P3>(m, "gs", dimsOf({0, 1, -2}), P3{0, 0, 0});
    forAllValues(gn_, [&](Ix k) {
        at(gn_, k) = dot(g_, at(n_, k));
        at(gs_, k) = g_ - at(gn_, k) * at(n_, k);
    });
    pb_ = AreaField<double>(m, "pb", dimsOf({1, -1, -2}), 0.0);
    tau_ = AreaField<P3>(m, "tau", dimsOf({1, -1, -2}), P3{0, 0, 0});
    if (io::fileExists(case_.dataDir() + "/" + t0.name + "/hentrain"))
        hentrain_ = readAreaField<double>(case_.dataDir(), t0.name, "hentrain", m);
    else
        hentrain_ = AreaField<double>(m, "hentrain", dimsOf({0, 1}), 0.0);

    // readTransportProperties.H
    {
        const std::string tpPath = case_.constantDir() + "/transportProperties";
        static thread_local io::Dictionary tp;
        tp = io::readDictionary(tpPath, case_.parseOptions());
        io::notices().watch(tp, tpPath);
        models_ = std::make_unique<Models>();
        Models& md = *models_;
        md.rho = coeff(tp, "rho");
        md.tauSp = AreaField<double>(m, "tauSp", dimsOf({0, 1, -1}), 0.0);
        md.tauSc = AreaField<P3>(m, "tauSc", dimsOf({0, 2, -2}), P3{0, 0, 0});
        md.Sm = AreaField<double>(m, "Sm", dimsOf({0, 1, -1}), 0.0);
        md.Sd = AreaField<double>(m, "Sd", dimsOf({0, 1, -1}), 0.0);
        md.muField = AreaField<double>(m, "mu", dimsOf({}), 0.0);
        auto sub = [&](const std::string& type) -> const io::Dictionary& {
            const io::Entry* e = tp.findEntry(type + "Coeffs");
            return e && e->isDict() ? e->dict() : tp;  // optionalSubDict
        };
        md.friction = tp.get<std::string>("frictionModel");
        log_ << "Selecting friction model " << md.friction << "\n";
        md.u0 = coeff(tp, "u0");
        md.h0 = coeff(tp, "h0");
        const io::Dictionary& fc = sub(md.friction);
        if (md.friction == "MuI") {
            md.d = coeff(fc, "d");
            md.rhop = coeff(fc, "rho_p");
            md.mus = coeff(fc, "mu_s");
            md.mu2 = coeff(fc, "mu_2");
            md.I0 = coeff(fc, "I_0");
        } else if (md.friction == "Voellmy") {
            md.mu = coeff(fc, "mu");
            md.xiV = coeff(fc, "xi");
        } else if (md.friction == "kt") {
            md.mu = coeff(fc, "mu");
            md.chi = coeff(fc, "chi");
        } else if (md.friction == "ManningStrickler") {
            md.nMS = coeff(fc, "n");
            md.gMS = coeff(fc, "g");
        } else if (md.friction == "DarcyWeisbach") {
            md.Cf = coeff(fc, "Cf");
            md.gDW = coeff(fc, "g");
        } else if (md.friction == "PoliquenForterre") {
            md.L = coeff(fc, "L");
            md.beta = coeff(fc, "beta");
            const double r = M_PI / 180.0;  // degToRad()
            md.zeta1 = coeff(fc, "zeta1") * r;
            md.zeta2 = coeff(fc, "zeta2") * r;
            md.zeta3 = coeff(fc, "zeta3") * r;
            md.gammaPF = coeff(fc, "gamma");
        } else {
            io::refuse(kApp, "frictionModel " + md.friction);
        }
        md.entrainment = tp.get<std::string>("entrainmentModel");
        log_ << "Selecting entrainment model " << md.entrainment << "\n";
        const io::Dictionary& ec = sub(md.entrainment);
        if (md.entrainment == "Erosionenergy") {
            md.eb = coeff(ec, "eb");
        } else if (md.entrainment == "Front") {
            md.htrigger = coeff(ec, "htrigger");
        } else if (md.entrainment == "Medina") {
            md.tauc = coeff(ec, "tauc");
            md.muMed = coeff(ec, "mu");
            md.relax = ec.getOrDefault<double>("relax", 1.0);
        } else if (md.entrainment == "Ramms") {
            md.kappa = coeff(ec, "kappa");
        } else if (md.entrainment != "entrainmentOff") {
            io::refuse(kApp, "entrainmentModel " + md.entrainment);
        }
        md.deposition = tp.get<std::string>("depositionModel");
        log_ << "Selecting deposition model " << md.deposition << "\n";
        const io::Dictionary& dc = sub(md.deposition);
        if (md.deposition == "Stoppingprofile") {
            md.ud = coeff(dc, "ud");
            md.ad = coeff(dc, "ad");
        } else if (md.deposition != "depositionOff") {
            io::refuse(kApp, "depositionModel " + md.deposition);
        }
        hmin_ = coeff(tp, "hmin");
        xi_ = coeff(tp, "xi");
        pressureFeedback_ = tp.get<bool>("pressureFeedback");
        explicitDryAreas_ = tp.get<bool>("explicitDryAreas");
        bindHeight_ = tp.getOrDefault<bool>("bindHeight", true);
        auto onOff = [](bool b) { return b ? "on" : "off"; };
        log_ << "Running with\n    hmin hmin [0 1 0 0 0 0 0] " << num(hmin_, precision_) << "\n    pressureFeedback is "
             << onOff(pressureFeedback_) << "\n    explicitDryAreas is " << onOff(explicitDryAreas_)
             << "\n    bindHeight is " << onOff(bindHeight_) << "\n\n";
    }

    // createFvFields.H: the basal pressure, and U, H and Pb written at the
    // start time.
    basalPressure();
    writeVolFields({"U", "H", "Pb"});

    // createTimeControls.H
    adjustTimeStep_ = control.dict.getOrDefault<bool>("adjustTimeStep", false);
    maxCo_ = control.dict.getOrDefault<double>("maxCo", 1.0);
    maxDeltaT_ = control.dict.getOrDefault<double>("maxDeltaT", kGreat);
}

void SavageHutterSolver::readSchemes() {
    auto ddt = [&](const char* t) {
        const std::string d = faScheme(faSchemes_, "ddtSchemes", t);
        if (d != "Euler" && d != "backward")
            io::refuse(kApp, std::string("faSchemes ") + t + " " + d + " (Euler or backward only)");
        return d == "backward";
    };
    backwardUsH_ = ddt("ddt(h,Us)");
    backwardH_ = ddt("ddt(h)");
    backwardHentrain_ = ddt("ddt(hentrain)");
    divH_ = parseConvectionScheme(faScheme(faSchemes_, "divSchemes", "div(phis,h)"), "div(phis,h)", kApp);
    divUs_ = parseConvectionScheme(faScheme(faSchemes_, "divSchemes", "div(phi2s,Us)"), "div(phi2s,Us)", kApp);
    // Gradients and edge interpolation: Gauss linear and linear only.
    for (const char* sec : {"gradSchemes", "interpolationSchemes"}) {
        const io::Entry* e = faSchemes_.findEntry(sec);
        if (!e || !e->isDict()) continue;
        const std::string allowed = std::string(sec) == "gradSchemes" ? "Gauss linear" : "linear";
        for (const std::string& k : e->dict().keys()) {
            const std::string v = io::toString(e->dict().lookupStream(k));
            if (v != allowed) io::refuse(kApp, std::string("faSchemes ") + sec + " " + k + " " + v);
        }
    }
}

// calcBasalstress.H
void SavageHutterSolver::basalPressure() {
    const FaMesh& m = *mesh_;
    const double rho = models_->rho;
    // ndiv(phi2s, Us): edgeIntegrate(phi2s * interpolate(Us)) projected on
    // the normals; the boundary takes the face values (extrapolated).
    const std::vector<double> w = convectionWeights(divUs_, phi2s_, Us_);
    const EdgeField<P3> Ue = interpolate(Us_, w);
    EdgeField<P3> fl(Ue.size());
    for (std::size_t e = 0; e < Ue.size(); ++e) fl[e] = phi2s_[e] * Ue[e];
    std::vector<P3> D = edgeIntegrate(m, fl);
    for (std::size_t i = 0; i < D.size(); ++i) D[i] = m.Nf[i] * dot(m.Nf[i], D[i]);
    const double s = -rho * xi_;
    forAllValues(pb_, [&](Ix k) {
        const P3& d = k.p < 0 ? D[k.i] : D[pb_.edgeFace(static_cast<std::size_t>(k.p), k.i)];
        at(pb_, k) = dot(s * d, at(n_, k));
    });
    if (pressureFeedback_) {
        // pb -= ngrad(pb*h/2) & n (Gauss linear gradient, normal part, the
        // boundary extrapolated).
        AreaField<double> q(m, "((pb*h)|2)", pb_.dims, 0.0);
        forAllValues(q, [&](Ix k) { at(q, k) = at(pb_, k) * at(h_, k) / 2.; });
        const AreaField<P3> gg = gaussGrad(q);
        std::vector<P3> G(gg.internal.size());
        for (std::size_t i = 0; i < G.size(); ++i) G[i] = m.Nf[i] * dot(m.Nf[i], gg.internal[i]);
        forAllValues(pb_, [&](Ix k) {
            const P3& gk = k.p < 0 ? G[k.i] : G[pb_.edgeFace(static_cast<std::size_t>(k.p), k.i)];
            at(pb_, k) -= dot(gk, at(n_, k));
        });
    }
    forAllValues(pb_, [&](Ix k) {
        at(pb_, k) += dot(rho * (g_ * at(h_, k)), at(n_, k));
        at(pb_, k) = std::max(at(pb_, k), 0.0);
    });
}

double SavageHutterSolver::courant(double& meanCoNum, double& velMag) const {
    const FaMesh& m = *mesh_;
    meanCoNum = 0;
    velMag = 0;
    const std::size_t ni = static_cast<std::size_t>(m.nInternalEdges());
    if (ni == 0) return 0;
    const EdgeField<P3> Ue = interpolate(Us_);
    const EdgeField<double> he = interpolate(h_);
    const EdgeField<double> gne = interpolate(gn_);
    double mx = -1e300, vm = -1e300, sum = 0, sumL = 0;
    for (std::size_t e = 0; e < ni; ++e) {
        const P3 nHat = m.Le[e] / m.magLe[e];
        const double speed = dot(xi_ * Ue[e], nHat) + std::sqrt(std::max(0.0, he[e] * gne[e]));
        vm = std::max(vm, speed);
        mx = std::max(mx, m.deltaCoeffs[e] * speed);
        sum += m.deltaCoeffs[e] * speed * m.magLe[e];
        sumL += m.magLe[e];
    }
    velMag = vm;
    meanCoNum = sum / sumL * time_->deltaT();
    return mx * time_->deltaT();
}

FaMatrix<P3> SavageHutterSolver::momentumEquation(double dt, double dt0, bool backward) {
    const FaMesh& m = *mesh_;
    Models& md = *models_;
    const std::size_t nf = static_cast<std::size_t>(m.nFaces());
    // Friction: tauSc = 0 for every model; tauSp per model, every value.
    forAllValues(md.tauSc, [&](Ix k) { at(md.tauSc, k) = P3{0, 0, 0}; });
    const double rho = md.rho, u0 = md.u0, h0 = md.h0;
    AreaField<double>& tauSp = md.tauSp;
    forAllValues(tauSp, [&](Ix k) {
        const double u = mag(at(Us_, k));
        const double h = at(h_, k), p = at(pb_, k);
        double t = 0;
        if (md.friction == "MuI") {
            const double gamma = 5. / 2. * u / (h + h0);
            const double I = gamma * md.d / (std::sqrt(p / md.rhop) + u0);
            const double mu = md.mus + (md.mu2 - md.mus) / (md.I0 / (I + kSmall) + 1.);
            at(md.muField, k) = mu;
            t += 1. / rho * p * mu * 1. / (u + u0);
        } else if (md.friction == "Voellmy") {
            const double lambda = rho * 9.81 / md.xiV;
            t += 1. / rho * p * md.mu * 1. / (u + u0);
            t += 1. / rho * lambda * u;
        } else if (md.friction == "kt") {
            const double lambda = 9.81 / md.chi;
            t += 1. / rho * p * md.mu * 1. / (u + u0);
            t += lambda * u / ((h + h0) * (h + h0));
        } else if (md.friction == "ManningStrickler") {
            t += md.nMS * md.nMS * md.gMS * (u + u0) / std::pow(h + h0, 1 / 3.);
        } else if (md.friction == "DarcyWeisbach") {
            t += md.Cf * md.gDW * u;
        } else {  // PoliquenForterre
            const double gn = dot(g_, at(n_, k));
            const double Fr = (u + u0) / std::sqrt((h + h0) * gn);
            const double hs = h * md.beta / Fr;
            const double muStop = std::tan(md.zeta1) + (std::tan(md.zeta2) - std::tan(md.zeta1)) / (1. + hs / md.L);
            const double muStart =
                std::tan(md.zeta3) + (std::tan(md.zeta2) - std::tan(md.zeta1)) * std::exp(-hs / md.L);
            double mu = muStop;
            if (k.p < 0 && Fr < md.beta) mu = std::pow(Fr / md.beta, md.gammaPF) * (muStop - muStart) + muStart;
            at(md.muField, k) = mu;
            t += 1. / rho * p * mu * 1. / (u + u0);
        }
        at(tauSp, k) = t;
    });

    // ddt(h, Us) + xi div(phi2s, Us) + tauSc + Sp(tauSp, Us) == gs h - grad(pb h/(2 rho))
    FaMatrix<P3> eqn =
        famDdt(h_.internal, h0_.internal, h00_.internal, Us_, Us0_.internal, Us00_.internal, dt, dt0, backward);
    {
        FaMatrix<P3> div = famDiv(phi2s_, Us_, convectionWeights(divUs_, phi2s_, Us_));
        if (xi_ != 1.0) scale(div, xi_);
        eqn += div;
    }
    eqn.addSu(md.tauSc.internal);
    eqn.addSp(tauSp.internal);
    {
        AreaField<double> q(m, "((pb*h)|(2*rho))", dimsOf({0, 2, -2}), 0.0);
        const double twoRho = 2. * rho;
        forAllValues(q, [&](Ix k) { at(q, k) = at(pb_, k) * at(h_, k) / twoRho; });
        const std::vector<P3> gq = facGrad(q);
        std::vector<P3> rhs(nf);
        for (std::size_t i = 0; i < nf; ++i) rhs[i] = gs_.internal[i] * h_.internal[i] - gq[i];
        eqn.addEqSu(rhs);
    }
    if (explicitDryAreas_) {
        label dry = 0;
        std::vector<char> isDry(nf, 0);
        for (std::size_t i = 0; i < nf; ++i)
            if (eqn.diag[i] < 1e-8) {
                isDry[i] = 1;
                eqn.diag[i] = 1;
                eqn.source[i] = P3{0, 0, 0};
                ++dry;
            }
        // The dry faces' columns: lower of the edges they own, upper of the
        // edges they neighbour (the forced value is zero, so the sources of
        // the other rows keep their values).
        for (std::size_t e = 0; e < eqn.upper.size(); ++e) {
            if (isDry[static_cast<std::size_t>(m.owner[e])]) eqn.lower[e] = 0.0;
            if (isDry[static_cast<std::size_t>(m.neighbour[e])]) eqn.upper[e] = 0.0;
        }
        if (dry > 0) log_ << "Number of dry cells = " << dry << "\n";
    }
    return eqn;
}

void SavageHutterSolver::writeVolFields(const std::vector<const char*>& names) {
    const FaMesh& m = *mesh_;
    const io::WriteOptions wo = case_.control().writeOptions();
    for (const char* n : names) {
        const std::string name(n);
        io::FieldData f;
        if (name == "U")
            f = volFieldFromArea(*polyMesh_, m, "U", dimsOf({0, 1, -1}), Us_.internal);
        else if (name == "H")
            f = volFieldFromArea(*polyMesh_, m, "H", dimsOf({0, 1}), h_.internal);
        else if (name == "Pb")
            f = volFieldFromArea(*polyMesh_, m, "Pb", dimsOf({1, -1, -2}), pb_.internal);
        io::writeField(case_.dataDir() + "/" + time_->timeName() + "/" + name, f, time_->timeName(), wo);
    }
}

void SavageHutterSolver::write() {
    const FaMesh& m = *mesh_;
    std::vector<io::FieldData> data;
    data.reserve(20);
    data.push_back(areaFieldData(h_));
    data.push_back(areaFieldData(Us_));
    data.push_back(edgeFieldData(m, "phis", dimsOf({0, 2, -1}), phis_));
    data.push_back(edgeFieldData(m, "phi2s", dimsOf({0, 3, -1}), phi2s_));
    data.push_back(areaFieldData(pb_));
    data.push_back(areaFieldData(tau_));
    data.push_back(areaFieldData(hentrain_));
    auto old = [&](auto f, const std::string& name) {
        f.name = name;
        data.push_back(areaFieldData(f));
    };
    if (backwardUsH_) old(Us0_, "Us_0");
    if (backwardUsH_ || backwardH_) old(h0_, "h_0");
    if (backwardHentrain_) old(hentrain0_, "hentrain_0");
    data.push_back(volFieldFromArea(*polyMesh_, m, "U", dimsOf({0, 1, -1}), Us_.internal));
    data.push_back(volFieldFromArea(*polyMesh_, m, "H", dimsOf({0, 1}), h_.internal));
    data.push_back(volFieldFromArea(*polyMesh_, m, "Hentrain", dimsOf({0, 1}), hentrain_.internal));
    data.push_back(volFieldFromArea(*polyMesh_, m, "Pb", dimsOf({1, -1, -2}), pb_.internal));
    data.push_back(volFieldFromArea(*polyMesh_, m, "Tau", dimsOf({1, -1, -2}), tau_.internal));
    std::vector<const io::FieldData*> ptrs;
    for (const io::FieldData& f : data) ptrs.push_back(&f);
    case_.writeTime(time_->value(), ptrs, time_->timeIndex(), time_->deltaT());
}

int SavageHutterSolver::run() {
    const FaMesh& m = *mesh_;
    Models& md = *models_;
    const std::size_t nf = static_cast<std::size_t>(m.nFaces());
    const std::size_t ne = static_cast<std::size_t>(m.nEdges());
    const linalg::SolverControls usControls = faSolverControls(faSolution_, "Us");
    const linalg::SolverControls hControls = faSolverControls(faSolution_, "h");
    const linalg::SolverControls heControls = faSolverControls(faSolution_, "hentrain");
    const double alphaUs = equationRelaxation(faSolution_, "Us");
    const double fieldAlphaH = fieldRelaxation(faSolution_, "h");
    log_ << "\nStarting time loop\n\n";
    auto readControls = [&](int& nCorr, int& minCorr, double& hResMax, double& UsResMax) {
        nCorr = faSolution_.getOrDefault<int>("nOuterCorrectors", 50);
        minCorr = faSolution_.getOrDefault<int>("minCorrectors", 3);
        hResMax = faSolution_.getOrDefault<double>("hResidualMax", 0.);
        UsResMax = faSolution_.getOrDefault<double>("UsResidualMax", 1);
    };
    int nCorr = 0, minCorr = 0;
    double hResidualMax = 0, UsResidualMax = 0;
    readControls(nCorr, minCorr, hResidualMax, UsResidualMax);
    log_ << "\nNumerical settings\n    max number of iterations " << nCorr << "\n    min number of iterations "
         << minCorr << "\n    TOL h " << num(hResidualMax, precision_) << "\n    TOL Us "
         << num(UsResidualMax, precision_) << "\n\n";
    const io::ControlDict& control = case_.control();
    auto courantLog = [&]() {
        double meanCoNum = 0, velMag = 0;
        const double coNum = courant(meanCoNum, velMag);
        log_ << "Courant Number mean: " << num(meanCoNum, precision_) << " max: " << num(coNum, precision_)
             << " velocity max magnitude: " << num(velMag, precision_) << "\n";
        return coNum;
    };
    if (!control.dict.found("initDeltaT"))
        throw std::runtime_error("controlDict: keyword initDeltaT is undefined (faSavageHutterFoam needs it)");
    if (control.dict.get<bool>("initDeltaT")) {
        log_ << "Initializing Delta T\n";
        const double coNum = courantLog();
        time_->setDeltaT(std::min(maxCo_ / (coNum + kSmall) * time_->deltaT(), maxDeltaT_));
    }
    bool scanned = false;
    while (time_->running()) {
        readControls(nCorr, minCorr, hResidualMax, UsResidualMax);
        const double coNum = courantLog();
        // setDeltaT.H
        if (adjustTimeStep_) {
            const double maxDeltaTFact = maxCo_ / (coNum + kSmall);
            const double deltaTFact = std::min(std::min(maxDeltaTFact, 1.0 + 0.1 * maxDeltaTFact), 1.2);
            time_->setDeltaT(std::min(deltaTFact * time_->deltaT(), maxDeltaT_));
            log_ << "deltaT = " << num(time_->deltaT(), precision_) << "\n";
        }
        time_->increment();
        ++stepsRun_;
        log_ << "Time = " << time_->timeName() << "\n\n";
        // Old-time levels: the first step after the start copies the old
        // level into the old-old one (Euler-like backward).
        auto shift = [&](auto& f, auto& f0, auto& f00) {
            f00 = stepsRun_ == 1 ? f : f0;
            f0 = f;
        };
        shift(Us_, Us0_, Us00_);
        shift(h_, h0_, h00_);
        shift(hentrain_, hentrain0_, hentrain00_);
        if (pbOld_) pb0_ = pb_;
        if (tauOld_) tau0_ = tau_;
        const double dt = time_->deltaT();
        const double dt0 = stepsRun_ == 1 ? kGreat : time_->deltaT0();
        bool final = false;
        for (int iCorr = 0;; ++iCorr) {
            basalPressure();
            FaMatrix<P3> UsEqn = momentumEquation(dt, dt0, backwardUsH_);
            if (!final) UsEqn.relax(alphaUs);
            double usRes = 0;
            for (const linalg::SolverPerformance& p : UsEqn.solve(usControls)) {
                log_ << p.str(precision_) << "\n";
                usRes += static_cast<double>(p.initialResidual) * static_cast<double>(p.initialResidual);
            }
            usRes = std::sqrt(usRes);
            forAllValues(tau_, [&](Ix k) { at(tau_, k) = (at(md.tauSc, k) + at(md.tauSp, k) * at(Us_, k)) * md.rho; });
            {
                const EdgeField<P3> Ue = interpolate(Us_);
                for (std::size_t e = 0; e < ne; ++e) phis_[e] = dot(Ue[e], m.Le[e]);
            }
            // Entrainment and deposition sources.
            AreaField<double>& Sm = md.Sm;
            AreaField<double>& Sd = md.Sd;
            if (md.entrainment == "Erosionenergy") {
                forAllValues(Sm, [&](Ix k) {
                    const double v = dot(at(tau_, k), at(Us_, k)) / md.eb / md.rho;
                    at(Sm, k) = std::min(v, at(hentrain_, k) / dt);
                });
            } else if (md.entrainment == "Front") {
                forAllValues(Sm, [&](Ix k) { at(Sm, k) = pos(at(h_, k) - md.htrigger) * at(hentrain_, k) / dt; });
            } else if (md.entrainment == "Ramms") {
                forAllValues(Sm, [&](Ix k) {
                    const double v = md.kappa * mag(at(Us_, k)) * pos(at(h_, k) - 1e-4);
                    at(Sm, k) = std::min(v, at(hentrain_, k) / dt);
                });
            } else if (md.entrainment == "Medina") {
                // pb.oldTime() and tau.oldTime(): created now as copies, then
                // shifted at each new step.
                if (!pbOld_) {
                    pb0_ = pb_;
                    pbOld_ = true;
                }
                if (!tauOld_) {
                    tau0_ = tau_;
                    tauOld_ = true;
                }
                forAllValues(Sm, [&](Ix k) {
                    const double taures = md.tauc + at(pb0_, k) * md.muMed;
                    const double eflag = pos(at(h_, k) - 1e-2);
                    const double magTau = mag(at(tau0_, k));
                    const double eflag2 = pos(magTau - taures);
                    const double hent = eflag * eflag2 * (magTau - taures) /
                                        (md.rho * std::max(at(gn_, k) * md.muMed - mag(at(gs_, k)), 1e-2));
                    double v = hent / dt * md.relax;
                    v = std::max(v, 0.0);
                    at(Sm, k) = std::min(v, at(hentrain_, k) / dt);
                });
            }
            if (md.deposition == "Stoppingprofile") {
                const double smallVel = kSmall;
                AreaField<double> q(m, "((pb*h)|(2*rho))", dimsOf({0, 2, -2}), 0.0);
                forAllValues(q, [&](Ix k) { at(q, k) = at(pb_, k) * at(h_, k) / (2. * md.rho); });
                const std::vector<P3> gq = facGrad(q);
                for (std::size_t i = 0; i < nf; ++i) {
                    const double a = std::pow(std::max(std::min(1.0 - mag(Us_.internal[i]) / md.ud, 1.0), 0.0), md.ad);
                    const P3& uo = Us0_.internal[i];
                    const double mo = mag(uo);
                    double hUddt = dot((-1.0 * tau_.internal[i]) / md.rho + gs_.internal[i] * h_.internal[i] - gq[i],
                                       uo / (mo + smallVel));
                    hUddt = std::min(hUddt, 0.0);
                    double v = -a / (mo + smallVel) * hUddt;
                    v = std::max(v, 0.0);
                    v = std::min(v, h_.internal[i] / dt);
                    if (mo < kVSmall) v = 0.0;
                    Sd.internal[i] = v;
                }
            }
            // h equation.
            const std::vector<double> hPrev = h_.internal;
            FaMatrix<double> hEqn = famDdt(h_, h0_.internal, h00_.internal, dt, dt0, backwardH_);
            hEqn += famDiv(phis_, h_, convectionWeights(divH_, phis_, h_));
            {
                std::vector<double> sp(nf);
                for (std::size_t i = 0; i < nf; ++i) sp[i] = Sd.internal[i] / (h_.internal[i] + kSmall);
                hEqn.addSp(sp);
                hEqn.addEqSu(Sm.internal);
            }
            double hRes = 0;
            {
                const std::vector<linalg::SolverPerformance> perf = hEqn.solve(hControls);
                for (const linalg::SolverPerformance& p : perf) log_ << p.str(precision_) << "\n";
                if (!perf.empty()) hRes = static_cast<double>(perf.front().initialResidual);
            }
            phi2s_ = hEqn.flux();
            if (!final && fieldAlphaH > 0)
                for (std::size_t i = 0; i < nf; ++i)
                    h_.internal[i] = hPrev[i] + fieldAlphaH * (h_.internal[i] - hPrev[i]);
            if (bindHeight_) {
                for (std::size_t i = 0; i < nf; ++i) h_.internal[i] = std::max(h_.internal[i], hmin_);
                for (PatchField<double>& pf : h_.bf)
                    if (pf.kind != BcKind::FixedValue)
                        for (double& v : pf.value) v = std::max(v, hmin_);
            }
            // hentrain equation.
            {
                FaMatrix<double> heEqn =
                    famDdt(hentrain_, hentrain0_.internal, hentrain00_.internal, dt, dt0, backwardHentrain_);
                std::vector<double> sp(nf);
                for (std::size_t i = 0; i < nf; ++i) sp[i] = Sm.internal[i] / (hentrain_.internal[i] + kSmall);
                heEqn.addSp(sp);
                heEqn.addEqSu(Sd.internal);
                for (const linalg::SolverPerformance& p : heEqn.solve(heControls)) log_ << p.str(precision_) << "\n";
            }
            h_.evaluate();
            Us_.evaluate();
            if (final) {
                if (hRes < hResidualMax && usRes < UsResidualMax)
                    log_ << "reached residual in h = " << num(hRes, precision_) << " < "
                         << num(hResidualMax, precision_) << " and in Us = " << num(usRes, precision_) << " < "
                         << num(UsResidualMax, precision_) << ", stopping loop!\n";
                else
                    log_ << "Reached maximum numbers of iterations, stopping loop!\n";
                break;
            }
            if ((hRes < hResidualMax && usRes < UsResidualMax && iCorr >= minCorr) || iCorr >= nCorr) final = true;
        }
        if (time_->writeTime()) write();
        reportNotices(log_, scanned);
        char buf[128];
        std::snprintf(buf, sizeof(buf), "ExecutionTime = %g s  ClockTime = %d s\n\n", cpuNow() - cpu0_, 0);
        log_ << buf;
    }
    log_ << "\nEnd\n\n";
    io::notices().printSummary(log_);
    return 0;
}

void SavageHutterSolver::postProcess(const std::vector<std::string>&) { io::refuse(kApp, "-postProcess"); }

}  // namespace vela::solvers
