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
#include "vela/parallel/comm.hpp"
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

// ---------------------------------------------------------------------------
// viewFactor: grey diffuse surface-to-surface radiation between the
// agglomerated (coarse) wall faces, with the view factors of OpenFOAM's
// faceAgglomerate and viewFactorsGen (constant[/<region>]/finalAgglom,
// globalFaceFaces, F).

// Reads a labelListList or scalarListList file (ascii).
std::vector<std::vector<double>> readListList(const std::string& path) {
    if (!io::fileExists(path))
        throw std::runtime_error(path +
                                 " not found: the viewFactor radiation model needs the files of OpenFOAM's "
                                 "faceAgglomerate and viewFactorsGen utilities");
    std::string text = io::readFileContents(path);
    const std::size_t h = text.find("FoamFile");
    if (h != std::string::npos) {
        const std::size_t open = text.find('{', h);
        const std::size_t close = text.find('}', open);
        const std::string header = text.substr(open, close - open);
        if (header.find("binary") != std::string::npos)
            io::refuse("radiation", path + ": binary format (write the view-factor files in ascii)");
        text = text.substr(close + 1);
    }
    const io::TokenList toks = io::tokenize(text, path);
    std::vector<std::vector<double>> out;
    std::size_t i = 0;
    auto isPunct = [&](char c) {
        return i < toks.size() && toks[i].type == io::Token::Type::Punctuation && toks[i].punct == c;
    };
    auto bad = [&]() { return std::runtime_error(path + ": not a list of lists"); };
    if (i < toks.size() && toks[i].type == io::Token::Type::Label) ++i;  // size
    if (!isPunct('(')) throw bad();
    ++i;
    while (!isPunct(')')) {
        if (i >= toks.size()) throw bad();
        std::vector<double> row;
        if (toks[i].type == io::Token::Type::Label) {
            const std::int64_t n = toks[i].labelValue;
            ++i;
            if (isPunct('{')) {  // n{value}
                ++i;
                const double v = toks[i].type == io::Token::Type::Label ? static_cast<double>(toks[i].labelValue)
                                                                        : toks[i].scalarValue;
                row.assign(static_cast<std::size_t>(n), v);
                i += 2;
                out.push_back(std::move(row));
                continue;
            }
        }
        if (!isPunct('(')) throw bad();
        ++i;
        while (!isPunct(')')) {
            if (i >= toks.size()) throw bad();
            const io::Token& t = toks[i];
            if (t.type == io::Token::Type::Label)
                row.push_back(static_cast<double>(t.labelValue));
            else if (t.type == io::Token::Type::Scalar)
                row.push_back(t.scalarValue);
            else
                throw bad();
            ++i;
        }
        ++i;
        out.push_back(std::move(row));
    }
    return out;
}

class ViewFactor final : public Radiation {
public:
    ViewFactor(const fv::FvContext& ctx, const io::Case& c, const std::string& startTime, thermo::FluidThermo& thermo,
               std::ostream& log, const io::Dictionary& dict, long long solverFreq);

    // The surface exchange adds no source to the gas.
    void addSh(fv::fvScalarMatrix& /*E*/) const override {}
    std::vector<io::FieldData> writeData() const override { return {toFieldData(*qr_, qrData_)}; }
    const fv::volScalarField& qr() const override { return *qr_; }

protected:
    void calculate(bool finalIter) override;

private:
    struct Wall {
        label patch = -1, bstart = 0, size = 0;
        std::vector<label> coarse;  // coarse face of each face
    };
    const fv::FvContext& ctx_;
    thermo::FluidThermo& thermo_;
    scalar sigma_ = 0;
    io::FieldData qrData_;
    std::unique_ptr<fv::volScalarField> qr_;
    std::vector<Wall> walls_;
    label n_ = 0;               // coarse faces
    std::vector<double> area_;  // per coarse face
    std::vector<double> F_;     // dense view factors (smoothed), row major
    std::vector<double> lu_;    // LU factors of the radiosity matrix
    std::vector<std::size_t> piv_;
    std::vector<double> faceArea_;  // per boundary face of the walls
};

ViewFactor::ViewFactor(const fv::FvContext& ctx, const io::Case& c, const std::string& startTime,
                       thermo::FluidThermo& thermo, std::ostream& log, const io::Dictionary& dict, long long solverFreq)
    : Radiation(solverFreq), ctx_(ctx), thermo_(thermo) {
    sigma_ = static_cast<scalar>(stefanBoltzmann());
    log << "Selecting radiationModel viewFactor\n";
    if (parallel::active())
        io::refuse("radiation", "viewFactor radiation in decomposed runs is not supported yet; run the case serially");
    for (const char* key : {"absorptionEmissionModel", "scatterModel", "sootModel"}) {
        const std::string m = dict.getOrDefault<std::string>(key, "none");
        if (m != "none") io::refuse("radiation", std::string(key) + " " + m + " with viewFactor (none is supported)");
    }
    bool smoothing = false;
    if (const io::Dictionary* vc = dict.findDict("viewFactorCoeffs")) {
        smoothing = vc->getOrDefault<bool>("smoothing", false);
        vc->getOrDefault<bool>("constantEmissivity", false);  // the emissivities are constant here either way
        for (const char* key : {"useSolarLoad"})
            if (vc->getOrDefault<bool>(key, false))
                io::refuse("radiation", std::string("viewFactorCoeffs ") + key + " true");
    }

    qrData_ = c.readField("qr", startTime);
    qr_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, qrData_));

    // Agglomeration: finalAgglom holds, per patch, the coarse face of
    // each face (empty for patches without radiation); coarse faces are
    // numbered patch by patch.
    const std::string dir = c.constantDir();
    const std::vector<std::vector<double>> agg = readListList(dir + "/finalAgglom");
    const auto& patches = ctx.patches();
    const label nInt = ctx.nInternalFaces();
    const auto& Sf = ctx.mesh().hostGeometry().faceAreas;
    const std::string brp = dir + "/boundaryRadiationProperties";
    io::Dictionary bdict;
    const bool haveBrp = io::fileExists(brp);
    if (haveBrp) bdict = io::readDictionary(brp, c.parseOptions());
    std::vector<double> epsArea;
    for (label i = 0; i < qr_->nPatches(); ++i) {
        const std::string& pname = patches[static_cast<std::size_t>(i)].name;
        const std::string t = qr_->patchField(i).type();
        const bool radiating = static_cast<std::size_t>(i) < agg.size() && !agg[static_cast<std::size_t>(i)].empty();
        if (t != "greyDiffusiveRadiationViewFactor") {
            if (radiating)
                throw std::runtime_error("qr, patch " + pname +
                                         ": the patch is agglomerated (finalAgglom) but its qr condition is " + t +
                                         " (greyDiffusiveRadiationViewFactor expected)");
            continue;
        }
        if (!radiating)
            throw std::runtime_error("qr, patch " + pname +
                                     ": greyDiffusiveRadiationViewFactor on a patch without agglomeration "
                                     "(run faceAgglomerate and viewFactorsGen)");
        const io::Dictionary& qd = qrData_.patches[static_cast<std::size_t>(i)].dict;
        for (const char* k : {"emissivityMode", "emissivity"})
            if (const io::Entry* e = qd.findEntry(k)) e->markUsed();
        if (qd.found("qro")) {
            const std::vector<double> qro =
                io::readPatchEntry(qd, "qro", 1, static_cast<std::size_t>(patches[static_cast<std::size_t>(i)].size));
            for (double v : qro)
                if (v != 0) io::refuse("radiation", "qr, patch " + pname + ": a non-zero external flux qro");
        }
        Wall w;
        w.patch = i;
        w.size = patches[static_cast<std::size_t>(i)].size;
        w.bstart = patches[static_cast<std::size_t>(i)].start - nInt;
        const std::vector<double>& a = agg[static_cast<std::size_t>(i)];
        if (static_cast<label>(a.size()) != w.size)
            throw std::runtime_error(dir + "/finalAgglom: patch " + pname + " has " + std::to_string(a.size()) +
                                     " entries for " + std::to_string(w.size) + " faces");
        // Emissivity of the wall (constant/boundaryRadiationProperties).
        const io::Dictionary* pd =
            haveBrp ? io::findPatchEntry(bdict, c.meshExtras().patches[static_cast<std::size_t>(i)]) : nullptr;
        if (!pd)
            throw std::runtime_error(
                "qr, patch " + pname +
                ": viewFactor needs the patch's emissivity in constant/boundaryRadiationProperties");
        const std::string mode = pd->getOrDefault<std::string>("type", "lookup");
        double eps = 1;
        if (mode == "lookup") {
            eps = pd->get<double>("emissivity");
            for (const char* k : {"absorptivity", "transmissivity"})
                if (pd->found(k)) pd->findEntry(k)->markUsed();
        } else if (mode == "opaqueDiffusive") {
            // solidAbsorption: the emissivity of the solid region behind
            // the wall (its radiationProperties).
            const io::Dictionary* wm = pd->findDict("wallAbsorptionEmissionModel");
            const std::string wt = wm ? wm->getOrDefault<std::string>("type", "") : "";
            if (wt != "solidAbsorption")
                io::refuse("radiation", brp + ", patch " + pname + ": wallAbsorptionEmissionModel " + wt +
                                            " (solidAbsorption is supported)");
            const std::string nbr = patches[static_cast<std::size_t>(i)].mapping.sampleRegion;
            if (nbr.empty())
                throw std::runtime_error(brp + ", patch " + pname +
                                         ": solidAbsorption needs a mapped wall to another region");
            const std::string root = dir.substr(0, dir.rfind('/'));
            const std::string file = root + "/" + nbr + "/radiationProperties";
            if (!io::fileExists(file))
                throw std::runtime_error(brp + ", patch " + pname + ": " + file + " not found (solidAbsorption)");
            const io::Dictionary sd = io::readDictionary(file, c.parseOptions());
            const std::string ae = sd.getOrDefault<std::string>("absorptionEmissionModel", "none");
            if (ae != "constantAbsorptionEmission")
                io::refuse("radiation", file + ": absorptionEmissionModel " + ae +
                                            " for solidAbsorption (constantAbsorptionEmission is supported)");
            eps =
                fv::options_detail::readDimensionedScalar(sd.subDict("constantAbsorptionEmissionCoeffs"), "emissivity");
        } else {
            io::refuse("radiation",
                       brp + ", patch " + pname + ": type " + mode + " (lookup and opaqueDiffusive are supported)");
        }
        if (!(eps > 0)) throw std::runtime_error(brp + ", patch " + pname + ": emissivity must be positive");
        label nc = 0;
        for (double v : a) {
            const label k = static_cast<label>(v);
            w.coarse.push_back(n_ + k);
            nc = std::max(nc, k + 1);
        }
        n_ += nc;
        area_.resize(static_cast<std::size_t>(n_), 0.0);
        epsArea.resize(static_cast<std::size_t>(n_), 0.0);
        for (label k = 0; k < w.size; ++k) {
            const double A = static_cast<double>(mag(Sf[static_cast<std::size_t>(w.bstart + nInt + k)]));
            const std::size_t I = static_cast<std::size_t>(w.coarse[static_cast<std::size_t>(k)]);
            area_[I] += A;
            epsArea[I] += A * eps;
            faceArea_.push_back(A);
        }
        walls_.push_back(std::move(w));
    }
    if (n_ == 0) throw std::runtime_error("viewFactor: no greyDiffusiveRadiationViewFactor patches in qr");

    // View factors of the coarse faces.
    const std::vector<std::vector<double>> Fr = readListList(dir + "/F");
    const std::vector<std::vector<double>> cols = readListList(dir + "/globalFaceFaces");
    if (static_cast<label>(Fr.size()) != n_ || static_cast<label>(cols.size()) != n_)
        throw std::runtime_error(dir + "/F: " + std::to_string(Fr.size()) + " rows for " + std::to_string(n_) +
                                 " agglomerated faces (rerun faceAgglomerate and viewFactorsGen)");
    const std::size_t N = static_cast<std::size_t>(n_);
    F_.assign(N * N, 0.0);
    for (std::size_t i = 0; i < N; ++i) {
        if (Fr[i].size() != cols[i].size()) throw std::runtime_error(dir + "/F and globalFaceFaces differ");
        double sum = 0;
        for (std::size_t k = 0; k < Fr[i].size(); ++k) {
            const std::size_t j = static_cast<std::size_t>(cols[i][k]);
            if (j >= N) throw std::runtime_error(dir + "/globalFaceFaces: face out of range");
            F_[i * N + j] += Fr[i][k];
            sum += Fr[i][k];
        }
        // smoothing: each row is scaled by 1 - (sum - 1)/(sum + 0.001)
        // (found by experiment against v1912), which brings its sum close
        // to 1.
        if (smoothing) {
            const double f = 1.0 - (sum - 1.0) / (sum + 0.001);
            for (std::size_t j = 0; j < N; ++j) F_[i * N + j] *= f;
        }
    }
    // Radiosity system for the net fluxes q: (delta_ij - F_ij (1 - e_j))/e_j
    // q_j = sigma (T_i^4 - sum_j F_ij T_j^4) (q leaving the wall);
    // LU-factorised once (constant emissivities).
    std::vector<double> eps(N);
    for (std::size_t i = 0; i < N; ++i) eps[i] = epsArea[i] / area_[i];
    lu_.assign(N * N, 0.0);
    for (std::size_t i = 0; i < N; ++i)
        for (std::size_t j = 0; j < N; ++j)
            lu_[i * N + j] = ((i == j ? 1.0 : 0.0) - F_[i * N + j] * (1.0 - eps[j])) / eps[j];
    piv_.resize(N);
    for (std::size_t k = 0; k < N; ++k) {
        std::size_t p = k;
        for (std::size_t i = k + 1; i < N; ++i)
            if (std::abs(lu_[i * N + k]) > std::abs(lu_[p * N + k])) p = i;
        piv_[k] = p;
        if (p != k)
            for (std::size_t j = 0; j < N; ++j) std::swap(lu_[k * N + j], lu_[p * N + j]);
        const double d = lu_[k * N + k];
        if (d == 0) throw std::runtime_error("viewFactor: singular radiosity matrix");
        for (std::size_t i = k + 1; i < N; ++i) {
            const double l = lu_[i * N + k] / d;
            lu_[i * N + k] = l;
            if (l != 0)
                for (std::size_t j = k + 1; j < N; ++j) lu_[i * N + j] -= l * lu_[k * N + j];
        }
    }
}

void ViewFactor::calculate(bool /*finalIter*/) {
    const std::size_t N = static_cast<std::size_t>(n_);
    // Area-weighted T^4 of the coarse faces.
    const std::vector<scalar> Tb = thermo_.T().boundary().toHost();
    std::vector<double> T4(N, 0.0);
    std::size_t fa = 0;
    for (const Wall& w : walls_) {
        for (label k = 0; k < w.size; ++k, ++fa) {
            const double T = static_cast<double>(Tb[static_cast<std::size_t>(w.bstart + k)]);
            const double T2 = T * T;
            T4[static_cast<std::size_t>(w.coarse[static_cast<std::size_t>(k)])] += faceArea_[fa] * (T2 * T2);
        }
    }
    for (std::size_t i = 0; i < N; ++i) T4[i] /= area_[i];
    std::vector<double> b(N);
    for (std::size_t i = 0; i < N; ++i) {
        double s = 0;
        for (std::size_t j = 0; j < N; ++j) s += F_[i * N + j] * T4[j];
        b[i] = static_cast<double>(sigma_) * (T4[i] - s);
    }
    for (std::size_t k = 0; k < N; ++k) {
        std::swap(b[k], b[piv_[k]]);
        for (std::size_t i = k + 1; i < N; ++i) b[i] -= lu_[i * N + k] * b[k];
    }
    for (std::size_t k = N; k-- > 0;) {
        double s = b[k];
        for (std::size_t j = k + 1; j < N; ++j) s -= lu_[k * N + j] * b[j];
        b[k] = s / lu_[k * N + k];
    }
    // qr is the flux into the wall.
    std::vector<scalar> qb = qr_->boundary().toHost();
    for (const Wall& w : walls_)
        for (label k = 0; k < w.size; ++k)
            qb[static_cast<std::size_t>(w.bstart + k)] =
                static_cast<scalar>(-b[static_cast<std::size_t>(w.coarse[static_cast<std::size_t>(k)])]);
    qr_->boundary().assign(qb);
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
    if (model != "P1" && model != "fvDOM" && model != "viewFactor")
        io::refuse("radiation", file + ": radiation model " + model + " (P1, fvDOM and viewFactor are supported)");
    const long long freq = d.getOrDefault<std::int64_t>("solverFreq", 1);
    if (model == "viewFactor")
        return std::make_unique<ViewFactor>(ctx, c, startTime, thermo, log, d, std::max<long long>(1, freq));
    if (model == "fvDOM")
        return std::make_unique<FvDOM>(ctx, c, schemes, startTime, thermo, log, d, std::max<long long>(1, freq));
    log << "Selecting radiationModel " << model << "\n";
    return std::make_unique<P1>(ctx, c, schemes, startTime, thermo, log, d, std::max<long long>(1, freq));
}

}  // namespace vela::solvers
