// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/solvers/radiation.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/fv/patch_fields.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/linalg/solver.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/thermo/fluid_thermo.hpp"

namespace vela::solvers {

double stefanBoltzmann() {
    const double pi = 3.14159265358979323846;
    const double k = 1.38065e-23, h = 6.62607e-34, c = 2.99792e+08;
    const double hr = h / (2 * pi);
    return pi * pi * (k * k * k * k) / (60 * (hr * hr * hr) * (c * c));
}

void Radiation::correct(long long timeIndex, bool finalIter) {
    if (first_ || timeIndex % solverFreq_ == 0) {
        calculate(finalIter);
        first_ = false;
    }
}

void Radiation::logSolve(const std::vector<linalg::SolverPerformance>& perfs, std::ostream& log, int precision) const {
    if (logger_) {
        logger_(perfs);
        return;
    }
    for (const auto& perf : perfs) log << perf.str(precision) << "\n";
}

namespace {

// Marshak wall: refValue = 4 sigma Tw^4, refGrad = 0, valueFraction =
// 1/(1 + gamma deltaCoeffs/Ep), Ep = emissivity/(2 (2 - emissivity)).
void marshakKernel(label n, label start, label bstart, const FvMeshView m, const scalar* Tb, const scalar* Trad,
                   scalar gamma, scalar emissivity, scalar sigma, scalar* refValue, scalar* refGrad,
                   scalar* valueFraction) {
    const scalar Ep = emissivity / (scalar(2) * (scalar(2) - emissivity));
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const scalar T = Trad ? Trad[k] : Tb[bstart + k];
            const scalar T2 = T * T;
            refValue[k] = scalar(4) * sigma * (T2 * T2);
            refGrad[k] = scalar(0);
            valueFraction[k] = scalar(1) / (scalar(1) + gamma * m.deltaCoeffs[start + k] / Ep);
        });
}

// G equation, negated: -laplacian(gamma, G) + a G = 4 e sigma T^4 + E.
void gSourceKernel(fv::fvScalarMatrix& eqn, const scalar* T, scalar a, scalar e, scalar E, scalar sigma) {
    const fv::FvView v = eqn.context().view();
    scalar* diag = eqn.ldu().diag().data();
    scalar* src = eqn.source().data();
    parallel_for(
        eqn.context().nCells(), VELA_LAMBDA(label c) {
            const scalar T2 = T[c] * T[c];
            diag[c] += v.m.V[c] * a;
            src[c] += v.m.V[c] * (scalar(4) * (e * sigma * (T2 * T2)) + E);
        });
}

// qr = -gamma snGrad(G) on the faces of a mixed patch.
void qrKernel(label n, label start, label bstart, const FvMeshView m, const scalar* Gc, const scalar* refValue,
              const scalar* refGrad, const scalar* valueFraction, scalar gamma, scalar* qrB) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = start + k;
            const scalar sn = valueFraction[k] * (refValue[k] - Gc[m.owner[f]]) * m.deltaCoeffs[f] +
                              (scalar(1) - valueFraction[k]) * refGrad[k];
            qrB[bstart + k] = -gamma * sn;
        });
}

// Sh = Ru - fvm::Sp(4 Rp T^3/Cpv, he) - Rp T^3 (T - 4 he/Cpv), Ru = a G - E,
// Rp = 4 e sigma (right-hand side; the implicit part goes on the diagonal).
void shKernel(fv::fvScalarMatrix& E, thermo::ThermoProperties tp, const scalar* p, const scalar* T, const scalar* G,
              scalar a, scalar e, scalar Ecoeff, scalar sigma) {
    const fv::FvView v = E.context().view();
    scalar* diag = E.ldu().diag().data();
    scalar* src = E.source().data();
    const scalar* he = E.psi().internal().data();
    const scalar Rp = scalar(4) * e * sigma;
    parallel_for(
        E.context().nCells(), VELA_LAMBDA(label c) {
            const scalar Cpv = tp.Cpv(p[c], T[c]);
            const scalar T3 = T[c] * (T[c] * T[c]);
            const scalar V = v.m.V[c];
            diag[c] += V * (scalar(4) * Rp * T3 / Cpv);
            src[c] += V * (a * G[c] - Ecoeff);
            src[c] -= V * (Rp * T3 * (T[c] - scalar(4) * he[c] / Cpv));
        });
}

class P1 final : public Radiation {
public:
    P1(const fv::FvContext& ctx, const io::Case& c, const fv::FvSchemes& schemes, const std::string& startTime,
       thermo::FluidThermo& thermo, std::ostream& log, const io::Dictionary& dict, long long solverFreq);

    void addSh(fv::fvScalarMatrix& E) const override {
        const thermo::FluidThermo& th = thermo_;
        shKernel(E, th.properties(), th.p().internal().data(), th.T().internal().data(), G_->internal().data(), a_, e_,
                 E_, sigma_);
    }
    std::vector<io::FieldData> writeData() const override {
        std::vector<io::FieldData> out;
        out.push_back(toFieldData(*G_, Gdata_));
        out.push_back(toFieldData(*qr_, dimensions(1, 0, -3)));
        out.push_back(toFieldData(*aField_, dimensions(0, -1, 0)));
        return out;
    }
    const fv::volScalarField& qr() const override { return *qr_; }

protected:
    void calculate(bool finalIter) override;

private:
    struct Wall {
        label patch = -1;
        scalar emissivity = 1;
        Array<scalar> Trad;  // MarshakRadiationFixedTemperature
    };
    const fv::FvContext& ctx_;
    const io::Case& case_;
    const fv::FvSchemes& schemes_;
    thermo::FluidThermo& thermo_;
    std::ostream& log_;
    scalar a_ = 0, e_ = 0, E_ = 0, gamma_ = 0, sigma_ = 0;
    io::FieldData Gdata_;
    std::unique_ptr<fv::volScalarField> G_, qr_, aField_, gammaField_;
    std::vector<Wall> walls_;
    std::unique_ptr<linalg::LinearSolver> solver_, solverFinal_;
};

P1::P1(const fv::FvContext& ctx, const io::Case& c, const fv::FvSchemes& schemes, const std::string& startTime,
       thermo::FluidThermo& thermo, std::ostream& log, const io::Dictionary& dict, long long solverFreq)
    : Radiation(solverFreq), ctx_(ctx), case_(c), schemes_(schemes), thermo_(thermo), log_(log) {
    sigma_ = static_cast<scalar>(stefanBoltzmann());
    // Absorption and emission.
    const std::string ae = dict.getOrDefault<std::string>("absorptionEmissionModel", "none");
    if (ae != "constantAbsorptionEmission")
        io::refuse("radiation", "absorptionEmissionModel " + ae + " with P1 (constantAbsorptionEmission is supported)");
    const io::Dictionary* coeffs = dict.findDict("constantAbsorptionEmissionCoeffs");
    if (!coeffs) throw std::runtime_error("radiationProperties: constantAbsorptionEmissionCoeffs not found");
    a_ = fv::options_detail::readDimensionedScalar(*coeffs, "absorptivity");
    e_ = fv::options_detail::readDimensionedScalar(*coeffs, "emissivity");
    E_ = fv::options_detail::readDimensionedScalar(*coeffs, "E");
    for (const char* key : {"scatterModel", "sootModel"}) {
        const std::string m = dict.getOrDefault<std::string>(key, "none");
        if (m != "none") io::refuse("radiation", std::string(key) + " " + m + " (none is supported)");
    }
    // gammaRad = 1/(3 a + sigmaEff + a0) (no scattering; a0 = ROOTVSMALL).
    gamma_ = static_cast<scalar>(1.0 / (3.0 * static_cast<double>(a_) + 1e-150));
    gammaField_ = std::make_unique<fv::volScalarField>(ctx, "gammaRad", gamma_, "calculated");
    aField_ = std::make_unique<fv::volScalarField>(ctx, "a", a_, "calculated");
    qr_ = std::make_unique<fv::volScalarField>(ctx, "qr", scalar(0), "calculated");
    log_ << "Reading field G\n\n";
    Gdata_ = c.readField("G", startTime);
    G_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, Gdata_));

    // Walls: emissivity from constant/boundaryRadiationProperties.
    const std::string brp = c.constantDir() + "/boundaryRadiationProperties";
    io::Dictionary bdict;
    bool haveBrp = io::fileExists(brp);
    if (haveBrp) bdict = io::readDictionary(brp, c.parseOptions());
    const auto& patches = ctx.patches();
    for (label i = 0; i < G_->nPatches(); ++i) {
        const fv::PatchField<scalar>& pf = G_->patchField(i);
        const std::string t = pf.type();
        if (t != "MarshakRadiation" && t != "MarshakRadiationFixedTemperature") continue;
        const std::string& pname = patches[static_cast<std::size_t>(i)].name;
        Wall w;
        w.patch = i;
        const io::Dictionary* pd =
            haveBrp ? io::findPatchEntry(bdict, c.meshExtras().patches[static_cast<std::size_t>(i)]) : nullptr;
        if (!pd)
            throw std::runtime_error("G, patch " + pname + ": " + t +
                                     " needs the patch's emissivity in constant/boundaryRadiationProperties");
        const std::string mode = pd->getOrDefault<std::string>("type", "lookup");
        if (mode != "lookup")
            io::refuse("radiation", brp + ", patch " + pname + ": type " + mode + " (lookup is supported)");
        w.emissivity = static_cast<scalar>(pd->get<double>("emissivity"));
        if (pd->found("absorptivity")) pd->findEntry("absorptivity")->markUsed();
        if (t == "MarshakRadiationFixedTemperature") {
            const io::Dictionary& gd = Gdata_.patches[static_cast<std::size_t>(i)].dict;
            const std::vector<double> tr = io::readPatchEntry(gd, "Trad", 1, static_cast<std::size_t>(pf.size()));
            w.Trad.assign(std::vector<scalar>(tr.begin(), tr.end()));
        }
        walls_.push_back(std::move(w));
    }
    solver_ = linalg::makeSolver(fv::solverControls(io::solverDict(c.fvSolution(), "G")));
}

void P1::calculate(bool finalIter) {
    const FvMeshView m = ctx_.mesh().view();
    const fv::volScalarField& T = thermo_.T();
    for (Wall& w : walls_) {
        auto& mp = dynamic_cast<fv::MixedPatchField<scalar>&>(G_->patchField(w.patch));
        if (mp.size() == 0) continue;
        marshakKernel(mp.size(), mp.start(), mp.boundaryStart(), m, T.boundary().data(),
                      w.Trad.empty() ? nullptr : w.Trad.data(), gamma_, w.emissivity, sigma_, mp.refValue().data(),
                      mp.refGrad().data(), mp.valueFraction().data());
    }
    const fv::FvSchemes& schemes = schemes_;
    fv::fvScalarMatrix GEqn =
        fv::fvm::laplacian(*gammaField_, *G_, schemes.laplacian("laplacian(gammaRad,G)"), schemes.grad("grad(G)"));
    GEqn.negate();
    gSourceKernel(GEqn, T.internal().data(), a_, e_, E_, sigma_);
    if (finalIter && !solverFinal_)
        solverFinal_ = linalg::makeSolver(fv::solverControls(io::solverDict(case_.fvSolution(), "GFinal")));
    logSolve(GEqn.solve(finalIter ? *solverFinal_ : *solver_), log_, std::max(1, case_.control().writePrecision));
    // qr on the boundary: -gammaRad snGrad(G).
    const scalar* Gc = G_->internal().data();
    for (label i = 0; i < G_->nPatches(); ++i) {
        auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&G_->patchField(i));
        if (!mp || mp->size() == 0) continue;
        qrKernel(mp->size(), mp->start(), mp->boundaryStart(), m, Gc, mp->refValue().data(), mp->refGrad().data(),
                 mp->valueFraction().data(), gamma_, qr_->boundary().data());
    }
}

// ---------------------------------------------------------------------------
// fvDOM: finite-volume discrete ordinates.

// One ray: direction, solid-angle-averaged direction and solid angle.
struct RayGeometry {
    Vec3 d, dAve;
    double omega = 0;
};

// Ray set of OpenFOAM's fvDOM for nPhi azimuthal divisions per quadrant and
// nTheta polar divisions (3-D, 4 nPhi nTheta rays) or 4 nPhi rays in the
// x-y plane (2-D).
std::vector<RayGeometry> fvDOMRays(int nD, int nPhi, int nTheta) {
    const double pi = 3.14159265358979323846;
    std::vector<RayGeometry> rays;
    auto add = [&](double theta, double phi, double dTheta, double dPhi) {
        const double st = std::sin(theta), ct = std::cos(theta), sp = std::sin(phi), cp = std::cos(phi);
        RayGeometry r;
        r.d = Vec3(static_cast<scalar>(st * sp), static_cast<scalar>(st * cp), static_cast<scalar>(ct));
        const double sdp = std::sin(dPhi / 2.0);
        const double c = dTheta - std::cos(2.0 * theta) * std::sin(dTheta);
        r.dAve = Vec3(static_cast<scalar>(sp * sdp * c), static_cast<scalar>(cp * sdp * c),
                      static_cast<scalar>(0.5 * dPhi * std::sin(2.0 * theta) * std::sin(dTheta)));
        r.omega = 2.0 * st * std::sin(dTheta / 2.0) * dPhi;
        rays.push_back(r);
    };
    if (nD == 3) {
        const double dTheta = pi / nTheta, dPhi = pi / (2.0 * nPhi);
        for (int n = 1; n <= nTheta; ++n) {
            const double theta = (2 * n - 1) * dTheta / 2.0;
            for (int m = 1; m <= 4 * nPhi; ++m) add(theta, (2 * m - 1) * dPhi / 2.0, dTheta, dPhi);
        }
    } else {
        // 2-D: rays in the x-y plane, each with the solid angle dPhi.
        const double dPhi = pi / (2.0 * nPhi), theta = pi / 2.0;
        for (int m = 1; m <= 4 * nPhi; ++m) {
            const double phi = (2 * m - 1) * dPhi / 2.0;
            const double st = std::sin(theta), sp = std::sin(phi), cp = std::cos(phi);
            RayGeometry r;
            r.d =
                Vec3(static_cast<scalar>(st * sp), static_cast<scalar>(st * cp), static_cast<scalar>(std::cos(theta)));
            const double sdp = std::sin(dPhi / 2.0);
            r.dAve = Vec3(static_cast<scalar>(sp * sdp * 2.0), static_cast<scalar>(cp * sdp * 2.0), scalar(0));
            r.omega = dPhi;
            rays.push_back(r);
        }
    }
    return rays;
}

// greyDiffusiveRadiation on one patch for one ray. Rays leaving the domain
// (n.dAve > 0) are zero-gradient and add to qin; rays entering it take
// refValue = ((1 - emissivity) Ir + emissivity sigma Tw^4)/pi and add to
// qem. Both add Iw n.dAve to qr. Iw is the patch value before the solve,
// so the heat fluxes lag the intensities by one sweep, as in v1912.
// The incident flux Ir sums Iw n.dAve over every ray leaving the domain
// through the face, with the rays' current patch values (rays already
// solved in this sweep contribute their new values).
void greyDiffusiveKernel(label n, label start, label bstart, const FvMeshView m, Vec3 dAve, const scalar* Tb,
                         const scalar* Ib, label nRays, const scalar* const* rayIb, const Vec3* rayDAve,
                         scalar emissivity, scalar sigma, scalar* refValue, scalar* refGrad, scalar* valueFraction,
                         scalar* qr, scalar* qin, scalar* qem) {
    const scalar pi = scalar(3.14159265358979323846);
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = start + k;
            const label b = bstart + k;
            const Vec3 S = m.Sf[f];
            const scalar mag = m.magSf[f];
            const Vec3 nf(S.x / mag, S.y / mag, S.z / mag);
            const scalar nA = nf.x * dAve.x + nf.y * dAve.y + nf.z * dAve.z;
            const scalar Iw = Ib[b];
            qr[b] = Iw * nA;
            refGrad[k] = scalar(0);
            if (nA > 0) {
                valueFraction[k] = scalar(0);
                refValue[k] = scalar(0);
                qin[b] = Iw * nA;
                qem[b] = scalar(0);
            } else {
                scalar Ir = 0;
                if (emissivity != scalar(1)) {
                    for (label j = 0; j < nRays; ++j) {
                        const Vec3 d = rayDAve[j];
                        const scalar nAj = nf.x * d.x + nf.y * d.y + nf.z * d.z;
                        if (nAj > 0) Ir += rayIb[j][b] * nAj;
                    }
                }
                const scalar T2 = Tb[b] * Tb[b];
                valueFraction[k] = scalar(1);
                refValue[k] = ((scalar(1) - emissivity) * Ir + emissivity * sigma * (T2 * T2)) / pi;
                qin[b] = scalar(0);
                qem[b] = Iw * nA;
            }
        });
}

// Ray equation div(Ji, I) + a omega I = omega/pi (a sigma T^4 + E/4).
void raySourceKernel(fv::fvScalarMatrix& eqn, const scalar* T, scalar a, scalar E, scalar sigma, scalar omega) {
    const fv::FvView v = eqn.context().view();
    scalar* diag = eqn.ldu().diag().data();
    scalar* src = eqn.source().data();
    const scalar pi = scalar(3.14159265358979323846);
    parallel_for(
        eqn.context().nCells(), VELA_LAMBDA(label c) {
            const scalar T2 = T[c] * T[c];
            const scalar V = v.m.V[c];
            diag[c] += V * (a * omega);
            src[c] += V * (scalar(1) / pi * omega * (a * sigma * (T2 * T2) + E / scalar(4)));
        });
}

void accumulateKernel(label n, scalar* acc, const scalar* x, scalar w) {
    parallel_for(n, VELA_LAMBDA(label i) { acc[i] += w * x[i]; });
}
void fillKernel(label n, scalar* x, scalar v) {
    parallel_for(n, VELA_LAMBDA(label i) { x[i] = v; });
}

void faceDotKernel(label n, const Vec3* Sf, Vec3 d, scalar* J) {
    parallel_for(n, VELA_LAMBDA(label f) { J[f] = d.x * Sf[f].x + d.y * Sf[f].y + d.z * Sf[f].z; });
}

class FvDOM final : public Radiation {
public:
    FvDOM(const fv::FvContext& ctx, const io::Case& c, const fv::FvSchemes& schemes, const std::string& startTime,
          thermo::FluidThermo& thermo, std::ostream& log, const io::Dictionary& dict, long long solverFreq);

    // Sh = a G - E - Sp(4 Rp T^3/Cpv, he) - Rp T^3 (T - 4 he/Cpv) with
    // Rp = 4 a sigma: v1912's fvDOM uses the absorptivity for emission too.
    // The absorption field is set by the first solve: before it only -E
    // remains.
    void addSh(fv::fvScalarMatrix& E) const override {
        const thermo::FluidThermo& th = thermo_;
        const scalar a = solved_ ? a_ : scalar(0);
        shKernel(E, th.properties(), th.p().internal().data(), th.T().internal().data(), G_->internal().data(), a, a,
                 E_, sigma_);
    }
    std::vector<io::FieldData> writeData() const override {
        std::vector<io::FieldData> out;
        out.push_back(toFieldData(*G_, dimensions(1, 0, -3)));
        out.push_back(toFieldData(*qr_, dimensions(1, 0, -3)));
        out.push_back(toFieldData(*qin_, dimensions(1, 0, -3)));
        for (const Ray& r : rays_) out.push_back(toFieldData(*r.I, r.data));
        return out;
    }
    const fv::volScalarField& qr() const override { return *qr_; }

protected:
    void calculate(bool finalIter) override;

private:
    struct Ray {
        RayGeometry g;
        io::FieldData data;
        std::unique_ptr<fv::volScalarField> I;
        std::unique_ptr<fv::surfaceScalarField> J;
        Array<scalar> qr, qin, qem;  // boundary faces
    };
    struct Wall {
        label patch = -1;
        scalar emissivity = 1;
    };
    scalar correctRay(Ray& r, bool finalIter);

    const fv::FvContext& ctx_;
    const io::Case& case_;
    const fv::FvSchemes& schemes_;
    thermo::FluidThermo& thermo_;
    std::ostream& log_;
    scalar a_ = 0, e_ = 0, E_ = 0, sigma_ = 0;
    scalar tolerance_ = 0;
    int maxIter_ = 50;
    bool solved_ = false;
    std::vector<Ray> rays_;
    std::vector<Wall> walls_;
    std::unique_ptr<fv::volScalarField> G_, qr_, qin_, qem_;
    std::unique_ptr<linalg::LinearSolver> solver_;
    Array<const scalar*> rayIb_;  // the rays' boundary values
    Array<Vec3> rayDAve_;
};

FvDOM::FvDOM(const fv::FvContext& ctx, const io::Case& c, const fv::FvSchemes& schemes, const std::string& startTime,
             thermo::FluidThermo& thermo, std::ostream& log, const io::Dictionary& dict, long long solverFreq)
    : Radiation(solverFreq), ctx_(ctx), case_(c), schemes_(schemes), thermo_(thermo), log_(log) {
    sigma_ = static_cast<scalar>(stefanBoltzmann());
    const std::string ae = dict.getOrDefault<std::string>("absorptionEmissionModel", "none");
    if (ae != "constantAbsorptionEmission")
        io::refuse("radiation",
                   "absorptionEmissionModel " + ae + " with fvDOM (constantAbsorptionEmission is supported)");
    const io::Dictionary* coeffs = dict.findDict("constantAbsorptionEmissionCoeffs");
    if (!coeffs) throw std::runtime_error("radiationProperties: constantAbsorptionEmissionCoeffs not found");
    a_ = fv::options_detail::readDimensionedScalar(*coeffs, "absorptivity");
    e_ = fv::options_detail::readDimensionedScalar(*coeffs, "emissivity");
    E_ = fv::options_detail::readDimensionedScalar(*coeffs, "E");
    for (const char* key : {"scatterModel", "sootModel"}) {
        const std::string m = dict.getOrDefault<std::string>(key, "none");
        if (m != "none") io::refuse("radiation", std::string(key) + " " + m + " (none is supported)");
    }
    const io::Dictionary* fc = dict.findDict("fvDOMCoeffs");
    if (!fc) throw std::runtime_error("radiationProperties: fvDOMCoeffs not found");
    const int nPhi = static_cast<int>(fc->get<std::int64_t>("nPhi"));
    const int nTheta = static_cast<int>(fc->get<std::int64_t>("nTheta"));
    tolerance_ = static_cast<scalar>(fc->get<double>("tolerance"));
    maxIter_ = static_cast<int>(fc->get<std::int64_t>("maxIter"));
    for (const char* key : {"useSolarLoad", "useExternalBeam", "cacheDiv"}) {
        if (fc->getOrDefault<bool>(key, false)) io::refuse("radiation", std::string("fvDOMCoeffs ") + key + " true");
    }
    int nD = 0;
    for (int d = 0; d < 3; ++d) nD += ctx.solveDirection(d) ? 1 : 0;
    if (nD == 1 || (nD == 2 && ctx.solveDirection(2)))
        io::refuse("radiation", "fvDOM on a " + std::to_string(nD) +
                                    "-D mesh whose empty direction is not z (3-D meshes and x-y 2-D meshes are "
                                    "supported)");
    const std::vector<RayGeometry> geo = fvDOMRays(nD, nPhi, nTheta);
    log_ << "Selecting radiationModel fvDOM\nfvDOM : Allocated " << geo.size() << " rays\n";

    const label nB = ctx.nBoundaryFaces();
    auto makeB = [&](const char* name) {
        auto f = std::make_unique<fv::volScalarField>(ctx, name, scalar(0), "calculated");
        return f;
    };
    qr_ = makeB("qr");
    qin_ = makeB("qin");
    qem_ = makeB("qem");
    // G is not read (v1912 writes it with calculated patches).
    G_ = makeB("G");

    for (std::size_t i = 0; i < geo.size(); ++i) {
        Ray r;
        r.g = geo[i];
        const std::string name = "ILambda_" + std::to_string(i) + "_0";
        r.data = c.hasField(name, startTime) ? c.readField(name, startTime) : c.readField("IDefault", startTime);
        r.data.name = name;
        r.I = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, r.data));
        r.J = std::make_unique<fv::surfaceScalarField>(ctx, "Ji");
        faceDotKernel(ctx.nFaces(), ctx.mesh().view().Sf, r.g.dAve, r.J->values().data());
        r.qr = Array<scalar>(nB);
        r.qin = Array<scalar>(nB);
        r.qem = Array<scalar>(nB);
        fillKernel(nB, r.qr.data(), 0);
        fillKernel(nB, r.qin.data(), 0);
        fillKernel(nB, r.qem.data(), 0);
        rays_.push_back(std::move(r));
    }

    {
        std::vector<const scalar*> ptrs;
        std::vector<Vec3> dirs;
        for (const Ray& r : rays_) {
            ptrs.push_back(r.I->boundary().data());
            dirs.push_back(r.g.dAve);
        }
        rayIb_.assign(ptrs);
        rayDAve_.assign(dirs);
    }

    // Walls: emissivity from constant/boundaryRadiationProperties.
    const std::string brp = c.constantDir() + "/boundaryRadiationProperties";
    io::Dictionary bdict;
    const bool haveBrp = io::fileExists(brp);
    if (haveBrp) bdict = io::readDictionary(brp, c.parseOptions());
    const auto& patches = ctx.patches();
    const fv::volScalarField& I0 = *rays_.front().I;
    for (label i = 0; i < I0.nPatches(); ++i) {
        const std::string t = I0.patchField(i).type();
        if (t != "greyDiffusiveRadiation") continue;
        const std::string& pname = patches[static_cast<std::size_t>(i)].name;
        const io::Dictionary* pd =
            haveBrp ? io::findPatchEntry(bdict, c.meshExtras().patches[static_cast<std::size_t>(i)]) : nullptr;
        if (!pd)
            throw std::runtime_error("IDefault, patch " + pname +
                                     ": greyDiffusiveRadiation needs the patch's emissivity in "
                                     "constant/boundaryRadiationProperties");
        const std::string mode = pd->getOrDefault<std::string>("type", "lookup");
        if (mode != "lookup")
            io::refuse("radiation", brp + ", patch " + pname + ": type " + mode + " (lookup is supported)");
        Wall w;
        w.patch = i;
        w.emissivity = static_cast<scalar>(pd->get<double>("emissivity"));
        for (const char* k : {"absorptivity", "transmissivity"})
            if (pd->found(k)) pd->findEntry(k)->markUsed();
        walls_.push_back(w);
    }
    solver_ = linalg::makeSolver(fv::solverControls(io::solverDict(c.fvSolution(), "Ii")));
}

scalar FvDOM::correctRay(Ray& r, bool finalIter) {
    const FvMeshView m = ctx_.mesh().view();
    fv::volScalarField& I = *r.I;
    const scalar* Tb = thermo_.T().boundary().data();
    for (const Wall& w : walls_) {
        auto& mp = dynamic_cast<fv::MixedPatchField<scalar>&>(I.patchField(w.patch));
        if (mp.size() == 0) continue;
        greyDiffusiveKernel(mp.size(), mp.start(), mp.boundaryStart(), m, r.g.dAve, Tb, I.boundary().data(),
                            static_cast<label>(rays_.size()), rayIb_.data(), rayDAve_.data(), w.emissivity, sigma_,
                            mp.refValue().data(), mp.refGrad().data(), mp.valueFraction().data(), r.qr.data(),
                            r.qin.data(), r.qem.data());
    }
    const fv::DivScheme ds = schemes_.div("div(Ji,Ii_h)");
    const fv::GradScheme dg = schemes_.grad(ds.interp.gradName.empty() ? "grad(Ii_h)" : ds.interp.gradName);
    fv::fvScalarMatrix eqn = fv::fvm::div(*r.J, I, ds, dg);
    raySourceKernel(eqn, thermo_.T().internal().data(), a_, E_, sigma_, static_cast<scalar>(r.g.omega));
    const double alpha = fv::relaxFactor(case_.fvSolution(), "equations", I.name(), finalIter);
    if (alpha > 0) eqn.relax(static_cast<scalar>(alpha));
    const std::vector<linalg::SolverPerformance> perfs = eqn.solve(*solver_);
    logSolve(perfs, log_, std::max(1, case_.control().writePrecision));
    scalar res = 0;
    for (const auto& perf : perfs) res = std::max(res, perf.initialResidual);
    return res;
}

void FvDOM::calculate(bool finalIter) {
    solved_ = true;
    // A ray's residual is its initial residual scaled by omega/max(omega);
    // a ray below the tolerance is not solved again in this call.
    double omegaMax = 0;
    for (const Ray& r : rays_) omegaMax = std::max(omegaMax, r.g.omega);
    std::vector<char> converged(rays_.size(), 0);
    int radIter = 0;
    scalar maxResidual = 0;
    do {
        log_ << "Radiation solver iter: " << radIter << "\n";
        ++radIter;
        maxResidual = 0;
        for (std::size_t i = 0; i < rays_.size(); ++i) {
            if (converged[i]) continue;
            const scalar res = correctRay(rays_[i], finalIter) * static_cast<scalar>(rays_[i].g.omega / omegaMax);
            maxResidual = std::max(maxResidual, res);
            if (res < tolerance_) converged[i] = 1;
        }
    } while (maxResidual > tolerance_ && radIter < maxIter_);

    // G = sum omega I; qr, qin, qem = sums over the rays.
    const label nC = ctx_.nCells(), nB = ctx_.nBoundaryFaces();
    fillKernel(nC, G_->internal().data(), 0);
    fillKernel(nB, G_->boundary().data(), 0);
    for (scalar* q : {qr_->boundary().data(), qin_->boundary().data(), qem_->boundary().data()}) fillKernel(nB, q, 0);
    for (const Ray& r : rays_) {
        const scalar om = static_cast<scalar>(r.g.omega);
        accumulateKernel(nC, G_->internal().data(), r.I->internal().data(), om);
        accumulateKernel(nB, G_->boundary().data(), r.I->boundary().data(), om);
        accumulateKernel(nB, qr_->boundary().data(), r.qr.data(), 1);
        accumulateKernel(nB, qin_->boundary().data(), r.qin.data(), 1);
        accumulateKernel(nB, qem_->boundary().data(), r.qem.data(), 1);
    }
}

}  // namespace

std::unique_ptr<Radiation> Radiation::New(const fv::FvContext& ctx, const io::Case& c, const fv::FvSchemes& schemes,
                                          const std::string& startTime, thermo::FluidThermo& thermo,
                                          std::ostream& log) {
    const std::string file = c.constantDir() + "/radiationProperties";
    if (!io::fileExists(file)) return nullptr;
    static std::vector<std::unique_ptr<io::Dictionary>> keep;  // the notices watch the dictionary
    keep.push_back(std::make_unique<io::Dictionary>(io::readDictionary(file, c.parseOptions())));
    const io::Dictionary& d = *keep.back();
    const bool on = d.getOrDefault<bool>("radiation", true);
    std::string model = "none";
    d.readIfPresent("radiationModel", model);
    if (!on || model == "none") {
        log << "Radiation model not active: radiation off\nSelecting radiationModel none\n";
        return nullptr;
    }
    if (model != "P1" && model != "fvDOM")
        io::refuse("radiation", file + ": radiation model " + model + " (P1 and fvDOM are supported)");
    const long long freq = d.getOrDefault<std::int64_t>("solverFreq", 1);
    if (model == "fvDOM")
        return std::make_unique<FvDOM>(ctx, c, schemes, startTime, thermo, log, d, std::max<long long>(1, freq));
    log << "Selecting radiationModel " << model << "\n";
    return std::make_unique<P1>(ctx, c, schemes, startTime, thermo, log, d, std::max<long long>(1, freq));
}

}  // namespace vela::solvers
