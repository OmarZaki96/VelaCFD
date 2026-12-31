// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/solvers/radiation.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <stdexcept>

#include "laser_dtrm.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fv_dicts.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/fvm.hpp"
#include "vela/fv/patch_fields.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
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
    if (sootOn_) correctSoot();
}

std::vector<io::FieldData> Radiation::writeData() const {
    std::vector<io::FieldData> out = modelWriteData();
    if (sootOn_) out.push_back(toFieldData(*sootField_, sootData_));
    return out;
}

void Radiation::initSoot(const fv::FvContext& ctx, const io::Case& c, const std::string& startTime,
                         const io::Dictionary& dict, std::ostream& log) {
    std::string model = "none";
    dict.readIfPresent("sootModel", model);
    if (model == "none") return;
    log << "Selecting sootModel " << model << "\n";
    if (model != "mixtureFractionSoot<gasHThermoPhysics>" && model != "mixtureFractionSoot<gasEThermoPhysics>")
        io::refuse("radiation", "sootModel " + model +
                                    " (none and mixtureFractionSoot<gasHThermoPhysics|gasEThermoPhysics> are "
                                    "supported)");
    // subOrEmptyDict: without the coefficients nuSoot is missing.
    io::Dictionary empty;
    const io::Dictionary* cd = dict.findDict("mixtureFractionSootCoeffs");
    if (!cd) cd = &empty;
    soot_.nuSoot = cd->get<double>("nuSoot");
    soot_.Wsoot = cd->get<double>("Wsoot");
    std::string map = cd->getOrDefault<std::string>("mappingField", "none");
    soot_.mappingField = map == "none" ? std::string() : map;
    sootData_ = c.readField("soot", startTime);
    sootField_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, sootData_));
    // v1912 assigns soot_ = expression: every patch takes the expression's
    // value except fixedValue, whose assignment is disabled.
    sootKeep_.assign(static_cast<std::size_t>(sootField_->nPatches()), 0);
    for (label i = 0; i < sootField_->nPatches(); ++i)
        sootKeep_[static_cast<std::size_t>(i)] = sootField_->patchField(i).type() == "fixedValue" ? 1 : 0;
    sootOn_ = true;
}

void Radiation::setSootSource(const fv::volScalarField& mapField, double sootMax, double mapFieldMax) {
    sootMap_ = &mapField;
    sootMax_ = sootMax;
    sootMapMax_ = mapFieldMax;
}

namespace {

// The solar calculator's local standard time in hours. v2412 and later wrap
// the elapsed time into one day (startTime + fmod(t/3600, 24)), which keeps
// the morning/afternoon azimuth branch right on later days; v1912 adds the
// elapsed hours as they are.
double solarHour(double startHour, double t) {
    return startHour + (io::esiSince(2412) ? std::fmod(t / 3600.0, 24.0) : t / 3600.0);
}

// The radiative wall flux qr of P1 and fvDOM. OpenFOAM reads it from the
// start time when the file is there (v1912's P1 since its patch release
// 200626), so a restart's first step sees the written qr (temperature walls
// use it before the radiation is solved again); else it starts at zero.
//
// viewFactorWalls (solarLoad): a greyDiffusiveRadiationViewFactor wall is a
// fixedValue there that only the viewFactor model drives; under solarLoad
// it keeps the value read (its qro is read and unused), as a calculated
// patch does.
std::unique_ptr<fv::volScalarField> startQr(const fv::FvContext& ctx, const io::Case& c, const std::string& startTime,
                                            bool read = true, bool viewFactorWalls = false) {
    if (read && c.hasField("qr", startTime)) {
        io::FieldData d = c.readField("qr", startTime);
        for (io::PatchFieldData& p : d.patches)
            if (viewFactorWalls && (p.type == "greyDiffusiveRadiationViewFactor" || p.type == "calculated")) {
                // (a viewFactor case's qro left on a calculated patch is
                // ignored as well)
                if (const io::Entry* q = p.dict.findEntry("qro")) q->markUsed();
                p.type = "calculated";
            }
        for (const io::PatchFieldData& p : d.patches)
            if (p.type != "calculated" && !fv::isConstraintPatchType(p.type))
                io::refuse("radiation", startTime + "/qr, patch " + p.name + ": type " + p.type +
                                            " (the radiation model reads qr from the start time; calculated "
                                            "patches are supported)");
        return std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, d));
    }
    return std::make_unique<fv::volScalarField>(ctx, "qr", scalar(0), "calculated");
}

// OpenFOAM Foundation radiation walls carry their emissivity in the field's
// condition (`emissivityMode lookup; emissivity uniform e;`), where v1912
// reads constant/boundaryRadiationProperties: the entries become a
// boundaryRadiationProperties "lookup" entry for the patch.
bool addFoundationWallEmissivity(io::Dictionary& bdict, const io::FieldData& fd) {
    if (!io::foundationDialect()) return false;
    bool added = false;
    for (const io::PatchFieldData& p : fd.patches) {
        const io::Entry* mode = p.dict.findEntry("emissivityMode");
        if (!mode) continue;
        mode->markUsed();
        const std::string m = p.dict.get<std::string>("emissivityMode");
        if (m != "lookup")
            io::refuse("radiation", fd.name + ", patch " + p.name + ": emissivityMode " + m +
                                        " (lookup, or constant/boundaryRadiationProperties, is supported)");
        const io::TokenList& t = p.dict.findEntry("emissivity")->stream();
        p.dict.findEntry("emissivity")->markUsed();
        // A decomposed run writes `nonuniform List<scalar> 0()` for a patch
        // without faces on the processor: any value will do there.
        const std::string text = io::toString(t);
        const bool none = t.size() > 0 && t[0].isWord("nonuniform") && text.size() > 3 &&
                          text.find_first_not_of("0() ", text.find('>') + 1) == std::string::npos;
        if (!none && (t.size() != 2 || !t[0].isWord("uniform")))
            io::refuse("radiation", fd.name + ", patch " + p.name + ": a non-uniform emissivity");
        const std::string value = none ? "1" : t[1].toString();
        if (bdict.findDict(p.name)) continue;
        io::Dictionary e;
        e.setText("type", "lookup");
        e.setText("emissivity", value);
        e.setText("absorptivity", value);
        bdict.set(p.name, std::move(e));
        added = true;
    }
    return added;
}

// soot = sootMax (mapField/mapFieldMax).
void sootKernel(label n, const scalar* map, scalar sootMax, scalar mapMax, scalar* soot) {
    parallel_for(n, VELA_LAMBDA(label i) { soot[i] = sootMax * (map[i] / mapMax); });
}
}  // namespace

void Radiation::correctSoot() {
    if (!sootMap_)
        io::refuse("radiation",
                   "sootModel mixtureFractionSoot with this solver (it needs a singleStepReactingMixture "
                   "thermo, as fireFoam's)");
    const scalar sm = static_cast<scalar>(sootMax_), mm = static_cast<scalar>(sootMapMax_);
    sootKernel(sootField_->context().nCells(), sootMap_->internal().data(), sm, mm, sootField_->internal().data());
    for (label i = 0; i < sootField_->nPatches(); ++i) {
        if (sootKeep_[static_cast<std::size_t>(i)]) continue;
        const fv::PatchField<scalar>& pf = sootField_->patchField(i);
        if (pf.size() == 0) continue;
        sootKernel(pf.size(), sootMap_->boundary().data() + pf.boundaryStart(), sm, mm,
                   sootField_->boundary().data() + pf.boundaryStart());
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

// OpenFOAM v2412 renamed the solar models (sunDirectionModel constant and
// tracking, sunLoadModel constant, fairWeather and theoreticalMaximum): the
// v1912 name of each.
std::string v1912SunModelName(const std::string& n, bool load = false) {
    if (!load) return n == "constant" ? "sunDirConstant" : n == "tracking" ? "sunDirTracking" : n;
    return n == "constant"             ? "sunLoadConstant"
           : n == "fairWeather"        ? "sunLoadFairWeatherConditions"
           : n == "theoreticalMaximum" ? "sunLoadTheoreticalMaximum"
                                       : n;
}

// scatterModel: sigmaEff = sigma (3 - C) for constantScatter (sigma and C
// from constantScatterCoeffs or the dictionary itself), 0 for none.
double readScatter(const io::Dictionary& dict) {
    const std::string m = dict.getOrDefault<std::string>("scatterModel", "none");
    if (m == "none") return 0;
    if (m != "constantScatter")
        io::refuse("radiation", "scatterModel " + m + " (none and constantScatter are supported)");
    const io::Dictionary* cd = dict.findDict("constantScatterCoeffs");
    if (!cd) cd = &dict;
    const double sigma = fv::options_detail::readDimensionedScalar(*cd, "sigma");
    const double C = fv::options_detail::readDimensionedScalar(*cd, "C");
    return sigma * (3.0 - C);
}

// Marshak wall: refValue = 4 sigma Tw^4, refGrad = 0, valueFraction =
// 1/(1 + gamma deltaCoeffs/Ep), Ep = emissivity/(2 (2 - emissivity)).
void marshakKernel(label n, label start, label bstart, const FvMeshView m, const scalar* Tb, const scalar* Trad,
                   scalar gamma, scalar emissivity, scalar sigma, scalar* refValue, scalar* refGrad,
                   scalar* valueFraction, const scalar* gammaB = nullptr) {
    const scalar Ep = emissivity / (scalar(2) * (scalar(2) - emissivity));
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const scalar T = Trad ? Trad[k] : Tb[bstart + k];
            const scalar T2 = T * T;
            const scalar g = gammaB ? gammaB[bstart + k] : gamma;
            refValue[k] = scalar(4) * sigma * (T2 * T2);
            refGrad[k] = scalar(0);
            valueFraction[k] = scalar(1) / (scalar(1) + g * m.deltaCoeffs[start + k] / Ep);
        });
}

// Start value of a Marshak patch: 4 sigma Trad^4, or 0 without Trad.
void marshakStartKernel(label n, label bstart, const scalar* Trad, scalar sigma, scalar* Gb) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const scalar T2 = Trad ? Trad[k] * Trad[k] : scalar(0);
            Gb[bstart + k] = scalar(4) * sigma * (T2 * T2);
        });
}

// G equation, negated: -laplacian(gamma, G) + a G = 4 e sigma T^4 + E.
void gSourceKernel(fv::fvScalarMatrix& eqn, const scalar* T, scalar a, scalar e, scalar E, scalar sigma,
                   const scalar* aDisp = nullptr, const scalar* EDisp = nullptr) {
    const fv::FvView v = eqn.context().view();
    scalar* diag = eqn.ldu().diag().data();
    scalar* src = eqn.source().data();
    parallel_for(
        eqn.context().nCells(), VELA_LAMBDA(label c) {
            const scalar T2 = T[c] * T[c];
            // a = aCont + aDisp, E = ECont + EDisp (cloud absorption).
            const scalar ac = aDisp ? a + aDisp[c] : a;
            const scalar Ec = EDisp ? E + EDisp[c] : E;
            diag[c] += v.m.V[c] * ac;
            src[c] += v.m.V[c] * (scalar(4) * (e * sigma * (T2 * T2)) + Ec);
        });
}

// The same with a (also e) and E per cell (greyMeanAbsorptionEmission).
void gSourceCellKernel(fv::fvScalarMatrix& eqn, const scalar* T, const scalar* a, const scalar* E, scalar sigma) {
    const fv::FvView v = eqn.context().view();
    scalar* diag = eqn.ldu().diag().data();
    scalar* src = eqn.source().data();
    parallel_for(
        eqn.context().nCells(), VELA_LAMBDA(label c) {
            const scalar T2 = T[c] * T[c];
            diag[c] += v.m.V[c] * a[c];
            src[c] += v.m.V[c] * (scalar(4) * (a[c] * sigma * (T2 * T2)) + (E ? E[c] : scalar(0)));
        });
}

// gammaRad = 1/(3 a + sigmaEff + a0) per cell.
void gammaRadKernel(label n, const scalar* a, scalar sigmaEff, scalar a0, scalar* gamma) {
    parallel_for(n, VELA_LAMBDA(label c) { gamma[c] = scalar(1) / (scalar(3) * a[c] + sigmaEff + a0); });
}

// Boundary values of a patch from the owner cells (extrapolatedCalculated).
void ownerValueKernel(label n, label start, label bstart, const FvMeshView m, const scalar* x, scalar* xB) {
    parallel_for(n, VELA_LAMBDA(label k) { xB[bstart + k] = x[m.owner[start + k]]; });
}

// qr = -gamma snGrad(G) on the faces of a mixed patch.
void qrKernel(label n, label start, label bstart, const FvMeshView m, const scalar* Gc, const scalar* refValue,
              const scalar* refGrad, const scalar* valueFraction, scalar gamma, scalar* qrB,
              const scalar* gammaB = nullptr) {
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const label f = start + k;
            const scalar sn = valueFraction[k] * (refValue[k] - Gc[m.owner[f]]) * m.deltaCoeffs[f] +
                              (scalar(1) - valueFraction[k]) * refGrad[k];
            qrB[bstart + k] = -(gammaB ? gammaB[bstart + k] : gamma) * sn;
        });
}

// Sh = Ru - fvm::Sp(4 Rp T^3/Cpv, he) - Rp T^3 (T - 4 he/Cpv), Ru = a G - E,
// Rp = 4 e sigma (right-hand side; the implicit part goes on the diagonal).
// Per-cell a (also used as e), and E, when given (greyMeanAbsorptionEmission);
// Cpv of the local mixture (OpenFOAM 13: as of the last thermo correct).
void shKernel(fv::fvScalarMatrix& E, thermo::FluidThermo::MixtureView mv, const scalar* p, const scalar* T,
              const scalar* G, scalar a, scalar e, scalar Ecoeff, scalar sigma, const scalar* aC = nullptr,
              const scalar* EC = nullptr, const scalar* storedCpv = nullptr) {
    const fv::FvView v = E.context().view();
    scalar* diag = E.ldu().diag().data();
    scalar* src = E.source().data();
    const scalar* he = E.psi().internal().data();
    parallel_for(
        E.context().nCells(), VELA_LAMBDA(label c) {
            const scalar ac = aC ? aC[c] : a;
            const scalar Rp = scalar(4) * (aC ? aC[c] : e) * sigma;
            const scalar Ec = EC ? EC[c] : Ecoeff;
            const scalar Cpv = storedCpv ? storedCpv[c] : mv.cell(c).Cpv(p[c], T[c]);
            const scalar T3 = T[c] * (T[c] * T[c]);
            const scalar V = v.m.V[c];
            diag[c] += V * (scalar(4) * Rp * T3 / Cpv);
            src[c] += V * (ac * G[c] - Ec);
            src[c] -= V * (Rp * T3 * (T[c] - scalar(4) * he[c] / Cpv));
        });
}

// greyMeanAbsorptionEmission (v1912): a = sum over the listed species of
// X_k p[atm] poly_k(T or 1/T), the polynomial of Tcommon's side; e = a;
// E = EhrrCoeff Qdot.
struct GreyMeanSpecie {
    int index = -1;
    int invTemp = 0;
    scalar Tcommon = 0;
    scalar lo[6] = {0, 0, 0, 0, 0, 0};
    scalar hi[6] = {0, 0, 0, 0, 0, 0};
};

void greyMeanAKernel(label nc, const scalar* p, const scalar* T, const scalar* const* Y, const scalar* W, int nY,
                     const GreyMeanSpecie* sp, int nSp, scalar* a) {
    const scalar atm = scalar(1.01325e5);
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            scalar ac = 0;
            for (int k = 0; k < nSp; ++k) {
                scalar invWt = 0;
                for (int s = 0; s < nY; ++s) invWt += Y[s][c] / W[s];
                const int i = sp[k].index;
                const scalar Xk = Y[i][c] / (W[i] * invWt);
                const scalar Xipi = Xk * (p[c] / atm);
                const scalar* b = T[c] < sp[k].Tcommon ? sp[k].lo : sp[k].hi;
                const scalar Ti = sp[k].invTemp ? scalar(1) / T[c] : T[c];
                ac += Xipi * (((((b[5] * Ti + b[4]) * Ti + b[3]) * Ti + b[2]) * Ti + b[1]) * Ti + b[0]);
            }
            a[c] = ac;
        });
}

// greyMeanAbsorptionEmissionCoeffs: the species' polynomials, the molar
// masses of all species and EhrrCoeff.
struct GreyMeanCoeffs {
    std::vector<GreyMeanSpecie> species;
    std::vector<scalar> W;
    scalar Ehrr = 0;
};
GreyMeanCoeffs readGreyMeanCoeffs(const io::Dictionary& dict, const thermo::FluidThermo& th);

// a of every cell from the species (greyMeanAKernel on the thermo's state).
void greyMeanA(const thermo::FluidThermo& th, label nc, const Array<scalar>& W, const Array<GreyMeanSpecie>& gm,
               scalar* a) {
    const label n = th.nSpecies();
    std::vector<const scalar*> Y;
    for (label i = 0; i < n; ++i) Y.push_back(th.Y(i).internal().data());
    Array<const scalar*> Yd;
    Yd.assign(Y);
    greyMeanAKernel(nc, th.p().internal().data(), th.T().internal().data(), Yd.data(), W.data(), static_cast<int>(n),
                    gm.data(), static_cast<int>(gm.size()), a);
}

void scaleKernel(label n, const scalar* x, scalar f, scalar* out);
void fillKernel(label n, scalar* x, scalar v);

class P1 final : public Radiation {
public:
    P1(const fv::FvContext& ctx, const io::Case& c, const fv::FvSchemes& schemes, const std::string& startTime,
       thermo::FluidThermo& thermo, std::ostream& log, const io::Dictionary& dict, long long solverFreq);

    // greyMeanAbsorptionEmission: Ru and Rp take a (= e) of the current
    // state and E = EhrrCoeff Qdot (v1912's aCont/eCont/ECont).
    void addSh(fv::fvScalarMatrix& E) const override {
        const thermo::FluidThermo& th = thermo_;
        if (greyMean_) {
            greyMeanA(th, ctx_.nCells(), W_, gm_, aSh_.data());
            shKernel(E, th.mixtureView(), th.p().internal().data(), th.T().internal().data(), G_->internal().data(), a_,
                     e_, E_, sigma_, aSh_.data(), emission(), th.storedCpv().empty() ? nullptr : th.storedCpv().data());
            return;
        }
        shKernel(E, th.mixtureView(), th.p().internal().data(), th.T().internal().data(), G_->internal().data(), a_, e_,
                 E_, sigma_, nullptr, nullptr, th.storedCpv().empty() ? nullptr : th.storedCpv().data());
    }
    std::vector<io::FieldData> modelWriteData() const override {
        std::vector<io::FieldData> out;
        out.push_back(toFieldData(*G_, Gdata_));
        out.push_back(toFieldData(*qr_, dimensions(1, 0, -3)));
        out.push_back(toFieldData(*aField_, dimensions(0, -1, 0)));
        return out;
    }
    const fv::volScalarField& qr() const override { return *qr_; }
    const std::vector<std::string>& cloudNames() const override { return cloudNames_; }
    const fv::volScalarField* incidentRadiation() const override { return G_.get(); }
    const fv::volScalarField* G() const override { return G_.get(); }
    // Public: holds device lambdas.
    void calculate(bool finalIter) override;

private:
    std::vector<std::string> cloudNames_;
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
    // E per cell: EhrrCoeff Qdot (zero without a heat release).
    const scalar* emission() const;

    scalar a_ = 0, e_ = 0, E_ = 0, gamma_ = 0, sigma_ = 0;
    double sigmaEff_ = 0;
    // greyMeanAbsorptionEmission: a (= e) per cell from the species at every
    // solve, gammaRad per cell, E = EhrrCoeff Qdot.
    bool greyMean_ = false;
    Array<GreyMeanSpecie> gm_;
    Array<scalar> W_;
    scalar Ehrr_ = 0;
    mutable Array<scalar> aSh_, EC_;
    // Decomposed runs with dispersed absorption: the processor-patch faces
    // (FvMesh numbering), see calculate().
    Array<label> procFaces_;
    bool procFacesSet_ = false;
    io::FieldData Gdata_;
    std::unique_ptr<fv::volScalarField> G_, qr_, aField_, gammaField_;
    std::vector<Wall> walls_;
    std::unique_ptr<linalg::LinearSolver> solver_, solverFinal_;
};

P1::P1(const fv::FvContext& ctx, const io::Case& c, const fv::FvSchemes& schemes, const std::string& startTime,
       thermo::FluidThermo& thermo, std::ostream& log, const io::Dictionary& dict, long long solverFreq)
    : Radiation(solverFreq), ctx_(ctx), case_(c), schemes_(schemes), thermo_(thermo), log_(log) {
    sigma_ = static_cast<scalar>(stefanBoltzmann());
    // Absorption and emission: constantAbsorptionEmission,
    // multiBandAbsorptionEmission, or binaryAbsorptionEmission of
    // constantAbsorptionEmission (model1) and cloudAbsorptionEmission (model2).
    std::size_t nBands = 1;
    const std::string ae = dict.getOrDefault<std::string>("absorptionEmissionModel", "none");
    const auto readConstant = [&](const io::Dictionary& d) {
        const io::Dictionary* coeffs = d.findDict("constantAbsorptionEmissionCoeffs");
        if (!coeffs) throw std::runtime_error("radiationProperties: constantAbsorptionEmissionCoeffs not found");
        a_ = fv::options_detail::readDimensionedScalar(*coeffs, "absorptivity");
        e_ = fv::options_detail::readDimensionedScalar(*coeffs, "emissivity");
        E_ = fv::options_detail::readDimensionedScalar(*coeffs, "E");
    };
    const auto readClouds = [&](const io::Dictionary& d, const std::string& key) {
        const io::Dictionary* coeffs = d.findDict(key);
        if (!coeffs) throw std::runtime_error("radiationProperties: " + key + " not found");
        return coeffs->get<std::vector<std::string>>("cloudNames");
    };
    if (ae == "constantAbsorptionEmission") {
        readConstant(dict);
    } else if (ae == "binaryAbsorptionEmission") {
        const io::Dictionary* b = dict.findDict("binaryAbsorptionEmissionCoeffs");
        if (!b) throw std::runtime_error("radiationProperties: binaryAbsorptionEmissionCoeffs not found");
        const io::Dictionary& m1 = b->subDict("model1");
        const io::Dictionary& m2 = b->subDict("model2");
        const std::string t1 = m1.get<std::string>("absorptionEmissionModel");
        const std::string t2 = m2.get<std::string>("absorptionEmissionModel");
        if (t1 != "constantAbsorptionEmission" || t2 != "cloudAbsorptionEmission")
            io::refuse("radiation", "binaryAbsorptionEmission of " + t1 + " and " + t2 +
                                        " (constantAbsorptionEmission and cloudAbsorptionEmission are supported)");
        readConstant(m1);
        cloudNames_ = readClouds(m2, "cloudAbsorptionEmissionCoeffs");
    } else if (ae == "multiBandAbsorptionEmission") {
        // P1 takes band 0: a = absorptivity[0], e = emissivity[0], E = 0.
        const io::Dictionary* coeffs = dict.findDict("multiBandAbsorptionEmissionCoeffs");
        if (!coeffs) throw std::runtime_error("radiationProperties: multiBandAbsorptionEmissionCoeffs not found");
        const std::vector<double> a = coeffs->get<std::vector<double>>("absorptivity");
        const std::vector<double> e = coeffs->get<std::vector<double>>("emissivity");
        if (a.empty() || e.empty())
            throw std::runtime_error("multiBandAbsorptionEmissionCoeffs: empty absorptivity or emissivity");
        a_ = static_cast<scalar>(a[0]);
        e_ = static_cast<scalar>(e[0]);
        nBands = a.size();
    } else if (ae == "greyMeanAbsorptionEmission") {
        GreyMeanCoeffs gc = readGreyMeanCoeffs(dict, thermo);
        gm_.assign(gc.species);
        W_.assign(gc.W);
        Ehrr_ = gc.Ehrr;
        greyMean_ = true;
        aSh_ = Array<scalar>(ctx.nCells());
        EC_ = Array<scalar>(ctx.nCells());
    } else {
        io::refuse("radiation", "absorptionEmissionModel " + ae +
                                    " with P1 (constantAbsorptionEmission, multiBandAbsorptionEmission, "
                                    "greyMeanAbsorptionEmission, and binaryAbsorptionEmission of "
                                    "constantAbsorptionEmission and cloudAbsorptionEmission are supported)");
    }
    // cloudScatter: v1912's ThermoCloud::sigmap() multiplies a zero field,
    // so no scattering; the clouds still take part (their radiation sums).
    const bool cloudScatter = dict.getOrDefault<std::string>("scatterModel", "none") == "cloudScatter";
    if (cloudScatter)
        for (const std::string& n : readClouds(dict, "cloudScatterCoeffs"))
            if (std::find(cloudNames_.begin(), cloudNames_.end(), n) == cloudNames_.end()) cloudNames_.push_back(n);
    // gammaRad = 1/(3 a + sigmaEff + a0), a0 = ROOTVSMALL.
    if (greyMean_ && !cloudNames_.empty())
        io::refuse("radiation", "greyMeanAbsorptionEmission with cloudScatter is not supported yet");
    const double sigmaEff = cloudScatter ? 0.0 : readScatter(dict);
    sigmaEff_ = sigmaEff;
    gamma_ = static_cast<scalar>(1.0 / (3.0 * static_cast<double>(a_) + sigmaEff + 1e-150));
    gammaField_ = std::make_unique<fv::volScalarField>(ctx, "gammaRad", gamma_, "calculated");
    aField_ = std::make_unique<fv::volScalarField>(ctx, "a", a_, "calculated");
    qr_ = startQr(ctx, c, startTime);
    log_ << "Reading field G\n\n";
    Gdata_ = c.readField("G", startTime);
    G_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, Gdata_));

    // Walls: emissivity from constant/boundaryRadiationProperties.
    const std::string brp = c.constantDir() + "/boundaryRadiationProperties";
    io::Dictionary bdict;
    bool haveBrp = io::fileExists(brp);
    if (haveBrp) bdict = io::readDictionary(brp, c.parseOptions());
    if (addFoundationWallEmissivity(bdict, Gdata_)) haveBrp = true;
    const auto& patches = ctx.patches();
    for (label i = 0; i < G_->nPatches(); ++i) {
        const fv::PatchField<scalar>& pf = G_->patchField(i);
        const std::string t = pf.type();
        if (t != "MarshakRadiation" && t != "MarshakRadiationFixedTemperature") continue;
        const std::string& pname = patches[static_cast<std::size_t>(i)].name;
        // The wall temperature's field name (OpenFOAM 13 and v2412 read it,
        // default T; v1912 always takes T).
        if (const io::Entry* te = Gdata_.patches[static_cast<std::size_t>(i)].dict.findEntry("T")) {
            te->markUsed();
            const std::string tn = Gdata_.patches[static_cast<std::size_t>(i)].dict.get<std::string>("T");
            if (tn != "T") io::refuse("radiation", "G, patch " + pname + ": " + t + " T " + tn + " (T is supported)");
        }
        Wall w;
        w.patch = i;
        const io::Dictionary* pd =
            haveBrp ? io::findPatchEntry(bdict, c.meshExtras().patches[static_cast<std::size_t>(i)]) : nullptr;
        if (!pd)
            throw std::runtime_error("G, patch " + pname + ": " + t +
                                     " needs the patch's emissivity in constant/boundaryRadiationProperties");
        // The patch's properties must have as many bands as the absorption
        // model (v1912 aborts otherwise); Marshak takes band 0's emissivity.
        const std::string mode = pd->getOrDefault<std::string>("type", "lookup");
        if (mode == "lookup") {
            if (nBands != 1)
                throw std::runtime_error(brp + ", patch " + pname +
                                         ": type lookup has 1 band and the absorption "
                                         "model " +
                                         std::to_string(nBands) + " (use opaqueDiffusive with multiBandAbsorption)");
            w.emissivity = static_cast<scalar>(pd->get<double>("emissivity"));
            if (pd->found("absorptivity")) pd->findEntry("absorptivity")->markUsed();
        } else if (mode == "opaqueDiffusive") {
            const io::Dictionary* wm = pd->findDict("wallAbsorptionEmissionModel");
            const std::string wt = wm ? wm->getOrDefault<std::string>("type", "") : "";
            if (wt != "multiBandAbsorption")
                io::refuse("radiation", brp + ", patch " + pname + ": wallAbsorptionEmissionModel " + wt +
                                            " with P1 (multiBandAbsorption is supported)");
            for (const io::Entry* x : wm->entries()) x->markUsed();
            const std::vector<double> e = wm->get<std::vector<double>>("emissivity");
            if (e.size() != nBands)
                throw std::runtime_error(brp + ", patch " + pname + ": " + std::to_string(e.size()) +
                                         " emissivities for " + std::to_string(nBands) + " bands");
            w.emissivity = static_cast<scalar>(e[0]);
        } else {
            io::refuse("radiation", brp + ", patch " + pname + ": type " + mode +
                                        " with P1 (lookup and opaqueDiffusive are supported)");
        }
        if (t == "MarshakRadiationFixedTemperature") {
            const io::Dictionary& gd = Gdata_.patches[static_cast<std::size_t>(i)].dict;
            const std::vector<double> tr = io::readPatchEntry(gd, "Trad", 1, static_cast<std::size_t>(pf.size()));
            w.Trad.assign(std::vector<scalar>(tr.begin(), tr.end()));
            // The patch starts from 4 sigma Trad^4 whatever its `value` says
            // (the first solve's non-orthogonal correction sees it).
            marshakStartKernel(pf.size(), pf.boundaryStart(), w.Trad.data(), sigma_, G_->boundary().data());
        } else if (!Gdata_.patches[static_cast<std::size_t>(i)].dict.found("value")) {
            marshakStartKernel(pf.size(), pf.boundaryStart(), nullptr, sigma_, G_->boundary().data());
        }
        walls_.push_back(std::move(w));
    }
    solver_ = linalg::makeSolver(fv::solverControls(io::solverDict(c.fvSolution(), "G")));
}

// a = aCont + aDisp per cell (the boundary keeps aCont: the clouds' ap()
// is zero there), gammaRad = 1/(3a + sigmaEff + a0).
void dispersedAbsorptionKernel(label n, scalar a0, const scalar* aD, scalar* ac, scalar* gc) {
    parallel_for(
        n, VELA_LAMBDA(label c) {
            const scalar a = a0 + aD[c];
            ac[c] = a;
            gc[c] = scalar(1) / ((scalar(3) * a + scalar(0)) + scalar(1e-150));
        });
}

const scalar* P1::emission() const {
    if (Qdot_)
        scaleKernel(ctx_.nCells(), Qdot_->internal().data(), Ehrr_, EC_.data());
    else
        fillKernel(ctx_.nCells(), EC_.data(), 0);
    return EC_.data();
}

void P1::calculate(bool finalIter) {
    const FvMeshView m = ctx_.mesh().view();
    const fv::volScalarField& T = thermo_.T();
    // greyMeanAbsorptionEmission: a from the species, its boundary values
    // from the owner cells (extrapolatedCalculated), gammaRad from a.
    const scalar* gammaB = nullptr;
    if (greyMean_) {
        scalar* a = aField_->internal().data();
        greyMeanA(thermo_, ctx_.nCells(), W_, gm_, a);
        const scalar a0 = sizeof(scalar) == sizeof(double) ? static_cast<scalar>(1e-150) : static_cast<scalar>(1e-18);
        gammaRadKernel(ctx_.nCells(), a, static_cast<scalar>(sigmaEff_), a0, gammaField_->internal().data());
        for (label i = 0; i < aField_->nPatches(); ++i) {
            const fv::PatchField<scalar>& pf = aField_->patchField(i);
            if (pf.size() == 0) continue;
            ownerValueKernel(pf.size(), pf.start(), pf.boundaryStart(), m, a, aField_->boundary().data());
            ownerValueKernel(pf.size(), pf.start(), pf.boundaryStart(), m, gammaField_->internal().data(),
                             gammaField_->boundary().data());
        }
        gammaB = gammaField_->boundary().data();
    }
    for (Wall& w : walls_) {
        auto& mp = dynamic_cast<fv::MixedPatchField<scalar>&>(G_->patchField(w.patch));
        if (mp.size() == 0) continue;
        marshakKernel(mp.size(), mp.start(), mp.boundaryStart(), m, T.boundary().data(),
                      w.Trad.empty() ? nullptr : w.Trad.data(), gamma_, w.emissivity, sigma_, mp.refValue().data(),
                      mp.refGrad().data(), mp.valueFraction().data(), gammaB);
    }
    const fv::FvSchemes& schemes = schemes_;
    const scalar* aD = aDisp_ ? aDisp_->data() : nullptr;
    const scalar* ED = EDisp_ ? EDisp_->data() : nullptr;
    if (aD)
        dispersedAbsorptionKernel(ctx_.nCells(), a_, aD, aField_->internal().data(), gammaField_->internal().data());
    if (aD && parallel::active() && !procFacesSet_) {
        procFacesSet_ = true;
        const Couplings& cp = ctx_.mesh().couplings();
        std::vector<label> f;
        for (std::size_t p = 0; p < cp.patchNeighbProc.size(); ++p)
            if (cp.patchNeighbProc[p] >= 0)
                for (label i = 0; i < ctx_.mesh().patches()[p].size; ++i)
                    f.push_back(ctx_.mesh().coupledFace(static_cast<label>(p), i));
        if (!f.empty()) procFaces_.assign(f);
    }
    fv::fvScalarMatrix GEqn =
        aD && procFaces_.size() > 0
            ? [&] {
                  // v1912: the clouds' ap() has zero processor-patch values
                  // and gammaRad is built from a without evaluating its
                  // boundary, so a processor face interpolates this side's
                  // gammaRad with 1/(3 aCont + sigmaEff + a0) (the patch
                  // value), not with the neighbour cell's.
                  const fv::LaplacianScheme ls = schemes.laplacian("laplacian(gammaRad,G)");
                  const bool harmonic = ls.harmonic;
                  fv::surfaceScalarField gf =
                      harmonic ? fv::fvc::interpolateHarmonic(*gammaField_) : fv::fvc::interpolate(*gammaField_);
                  const FvMeshView mv = ctx_.mesh().view();
                  const label* pf = procFaces_.data();
                  const scalar* g = gammaField_->internal().data();
                  scalar* v = gf.values().data();
                  const scalar gc = gamma_;
                  parallel_for(
                      procFaces_.size(), VELA_LAMBDA(label k) {
                          const label fi = pf[k];
                          const scalar w = mv.weights[fi];
                          const scalar gp = g[mv.owner[fi]];
                          v[fi] = harmonic ? 1 / ((scalar(1) - w) * (1 / gp) + w * (1 / gc))
                                           : w * gp + (scalar(1) - w) * gc;
                      });
                  return fv::fvm::laplacian(gf, *G_, ls, schemes.grad("grad(G)"));
              }()
            : fv::fvm::laplacian(*gammaField_, *G_, schemes.laplacian("laplacian(gammaRad,G)"), schemes.grad("grad(G)"));
    GEqn.negate();
    if (greyMean_)
        gSourceCellKernel(GEqn, T.internal().data(), aField_->internal().data(), emission(), sigma_);
    else
        gSourceKernel(GEqn, T.internal().data(), a_, e_, E_, sigma_, aD, ED);
    if (finalIter && !solverFinal_)
        solverFinal_ = linalg::makeSolver(fv::solverControls(io::solverDict(case_.fvSolution(), "GFinal")));
    logSolve(GEqn.solve(finalIter ? *solverFinal_ : *solver_), log_, std::max(1, case_.control().writePrecision));
    // qr on the boundary: -gammaRad snGrad(G).
    const scalar* Gc = G_->internal().data();
    for (label i = 0; i < G_->nPatches(); ++i) {
        auto* mp = dynamic_cast<fv::MixedPatchField<scalar>*>(&G_->patchField(i));
        if (!mp || mp->size() == 0) continue;
        qrKernel(mp->size(), mp->start(), mp->boundaryStart(), m, Gc, mp->refValue().data(), mp->refGrad().data(),
                 mp->valueFraction().data(), gamma_, qr_->boundary().data(), gammaB);
    }
}

// Sun altitude and direction from the calendar: Cooper's declination, an
// equation of time in minutes, the hour angle from the local standard time.
struct SunPosition {
    double sinBeta = 0;
    Vec3 dir;  // direction the sunlight travels (unit)
};

SunPosition sunPosition(double day, double hour, double meridian, double longitude, double latitude, Vec3 up,
                        Vec3 east) {
    const double pi = 3.14159265358979323846, deg = pi / 180.0;
    const double D = 6.24004 + 0.0172 * day;
    const double ET = -7.659 * std::sin(D) + 9.863 * std::sin(2.0 * D + 3.5932);
    const double decl = 23.45 * std::sin(360.0 * (284.0 + day) / 365.0 * deg) * deg;
    const double Hd = 15.0 * (hour + ET / 60.0 + (longitude - 15.0 * meridian) / 15.0 - 12.0);
    const double H = Hd * deg, L = latitude * deg;
    SunPosition sp;
    sp.sinBeta = std::cos(L) * std::cos(decl) * std::cos(H) + std::sin(L) * std::sin(decl);
    const double beta = std::asin(sp.sinBeta);
    double cphi = (sp.sinBeta * std::sin(L) - std::sin(decl)) / (std::cos(beta) * std::cos(L));
    cphi = std::max(-1.0, std::min(1.0, cphi));
    const double phi = std::acos(cphi);  // azimuth from south
    const Vec3 u = up / mag(up), e = east / mag(east);
    const Vec3 north = cross(u, e);
    const double toEast = Hd < 0 ? 1.0 : -1.0;  // morning: the sun is east
    const Vec3 towardSun = static_cast<scalar>(-std::cos(beta) * std::cos(phi)) * north +
                           static_cast<scalar>(toEast * std::cos(beta) * std::sin(phi)) * e +
                           static_cast<scalar>(sp.sinBeta) * u;
    sp.dir = -towardSun;
    return sp;
}

// v1912 solarCalculator::calculateBetaTheta + calculateSunDirection, operation
// for operation (the fvDOM beam picks the ray closest to the sun, and rays
// tie exactly, so the last bits of the direction matter).
SunPosition sunPositionV1912(double D, double LST, double meridian, double longitude, double latitude, Vec3 up,
                             Vec3 east) {
    const double pi = 3.14159265358979323846;
    const auto rad = [&](double d) { return d * pi / 180.0; };
    const double LSM = 15.0 * meridian;
    const double M = 6.24004 + 0.0172 * D;
    const double EOT = -7.659 * std::sin(M) + 9.863 * std::sin(2 * M + 3.5932);
    const double AST = LST + EOT / 60.0 + (longitude - LSM) / 15;
    const double delta = 23.45 * std::sin(rad((360 * (284 + D)) / 365));
    const double H = rad(15 * (AST - 12));
    const double L = rad(latitude);
    const double deltaRad = rad(delta);
    const double beta =
        std::max(std::asin(std::cos(L) * std::cos(deltaRad) * std::cos(H) + std::sin(L) * std::sin(deltaRad)), 1e-3);
    double theta = std::acos((std::sin(beta) * std::sin(L) - std::sin(deltaRad)) / (std::cos(beta) * std::cos(L)));
    if (H < 0) theta += 2 * (pi - theta);
    double v[3] = {std::cos(beta) * std::sin(theta), std::cos(beta) * std::cos(theta), -std::sin(beta)};
    const double m = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
    for (double& x : v) x /= m;
    // coordinateSystem("grid", 0, gridUp, gridEast): e3 = up, e1 = east made
    // normal to it, e2 = e3 ^ e1; the global vector is R & v, R_ij = e_j[i].
    const auto norm = [](Vec3 a) {
        const double am =
            std::sqrt(static_cast<double>(a.x) * a.x + static_cast<double>(a.y) * a.y + static_cast<double>(a.z) * a.z);
        return std::array<double, 3>{a.x / am, a.y / am, a.z / am};
    };
    const std::array<double, 3> e3 = norm(up);
    std::array<double, 3> e1 = norm(east);
    const double p13 = e1[0] * e3[0] + e1[1] * e3[1] + e1[2] * e3[2];
    for (int i = 0; i < 3; ++i) e1[static_cast<std::size_t>(i)] -= p13 * e3[static_cast<std::size_t>(i)];
    {
        const double m1 = std::sqrt(e1[0] * e1[0] + e1[1] * e1[1] + e1[2] * e1[2]);
        for (double& x : e1) x /= m1;
    }
    const std::array<double, 3> e2{e3[1] * e1[2] - e3[2] * e1[1], e3[2] * e1[0] - e3[0] * e1[2],
                                   e3[0] * e1[1] - e3[1] * e1[0]};
    SunPosition sp;
    sp.sinBeta = std::sin(beta);
    sp.dir = Vec3(static_cast<scalar>(e1[0] * v[0] + e2[0] * v[1] + e3[0] * v[2]),
                  static_cast<scalar>(e1[1] * v[0] + e2[1] * v[1] + e3[1] * v[2]),
                  static_cast<scalar>(e1[2] * v[0] + e2[2] * v[1] + e3[2] * v[2]));
    return sp;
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
    } else if (nD == 2 && (io::foundationDialect() || (io::esiSince(2006) && !(io::esiSince(2212) && !io::esiSince(2306))))) {
        // 2-D in OpenFOAM v2006 to v2206, v2306 and later, and 13: the 3-D
        // formulas with one polar division (dTheta = pi, theta = pi/2): each
        // ray's solid angle is 2 dPhi (v1912 and v2212 below use dPhi;
        // radiativeIntensityRay.C).
        const double dTheta = pi, dPhi = pi / (2.0 * nPhi);
        for (int m = 1; m <= 4 * nPhi; ++m) add(dTheta / 2.0, (2 * m - 1) * dPhi / 2.0, dTheta, dPhi);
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
// qem (refValue n.dAve). Both add Iw n.dAve to qr. Iw is the patch value before the solve,
// so the heat fluxes lag the intensities by one sweep, as in v1912.
// The incident flux Ir sums Iw n.dAve over every ray leaving the domain
// through the face, with the rays' current patch values (rays already
// solved in this sweep contribute their new values), as v1912. OpenFOAM
// Foundation (rayQin) instead sums each ray's qin as its own condition last
// stored it (Iw before that ray's solve), in ray order.
void greyDiffusiveKernel(label n, label start, label bstart, const FvMeshView m, Vec3 dAve, const scalar* Tb,
                         const scalar* Ib, label nRays, const scalar* const* rayIb, const Vec3* rayDAve,
                         const scalar* emissivityF, scalar sigma, scalar* refValue, scalar* refGrad,
                         scalar* valueFraction, scalar* qr, scalar* qin, scalar* qem, const scalar* isource,
                         const scalar* const* rayQin = nullptr) {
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
            const scalar emissivity = emissivityF[k];
            qr[b] = Iw * nA;
            refGrad[k] = scalar(0);
            if (nA > 0) {
                valueFraction[k] = scalar(0);
                refValue[k] = scalar(0);
                qin[b] = Iw * nA;
                qem[b] = scalar(0);
            } else {
                scalar Ir = 0;
                if (rayQin) {
                    for (label j = 0; j < nRays; ++j) Ir += rayQin[j][b];
                } else if (emissivity != scalar(1)) {
                    for (label j = 0; j < nRays; ++j) {
                        const Vec3 d = rayDAve[j];
                        const scalar nAj = nf.x * d.x + nf.y * d.y + nf.z * d.z;
                        if (nAj > 0) Ir += rayIb[j][b] * nAj;
                    }
                }
                const scalar T2 = Tb[b] * Tb[b];
                valueFraction[k] = scalar(1);
                // v2412 qRadExt: Isource + ((1 - e) Ir + e sigma Tw^4)/pi.
                refValue[k] = (isource ? isource[k] : scalar(0)) +
                              ((scalar(1) - emissivity) * Ir + emissivity * sigma * (T2 * T2)) / pi;
                qin[b] = scalar(0);
                qem[b] = refValue[k] * nA;
            }
        });
}

// wideBandDiffusiveRadiation on one patch for one ray and band, as v1912:
// rays leaving the wall into the domain (n.d < 0, n outward) take refValue =
// t Iext + ((1 - e) Ir + e sigma Tw^4)/pi (value fraction 1) and add
// refValue n.dAve to qem; the others are zero-gradient and add Iw n.dAve to
// qin. Every ray adds Iw n.dAve to qr. Ir sums Iw n.dAve of the band over
// the rays going into the wall (n.d > 0). Iext is the external (solar) beam
// on the ray closest to the sun. The fluxes add up over the bands.
void wideBandKernel(label n, label start, label bstart, const FvMeshView m, Vec3 d, Vec3 dAve, const scalar* Tb,
                    const scalar* Ib, label nRays, const scalar* const* rayIb, const Vec3* rayD, const Vec3* rayDAve,
                    scalar emissivity, scalar transmissivity, scalar Iext, scalar sigma, scalar* refValue,
                    scalar* refGrad, scalar* valueFraction, scalar* qr, scalar* qin, scalar* qem,
                    const scalar* EbB = nullptr) {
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
            qr[b] += Iw * nA;
            scalar Ir = 0;
            for (label j = 0; j < nRays; ++j) {
                const Vec3 dj = rayD[j];
                if (-(nf.x * dj.x + nf.y * dj.y + nf.z * dj.z) < scalar(0)) {
                    const Vec3 a = rayDAve[j];
                    Ir += rayIb[j][b] * (nf.x * a.x + nf.y * a.y + nf.z * a.z);
                }
            }
            refGrad[k] = scalar(0);
            if (-(nf.x * d.x + nf.y * d.y + nf.z * d.z) > scalar(0)) {
                const scalar T2 = Tb[b] * Tb[b];
                const scalar Eb = EbB ? EbB[b] : sigma * (T2 * T2);
                valueFraction[k] = scalar(1);
                refValue[k] = Iext * transmissivity + (Ir * (scalar(1) - emissivity) + emissivity * Eb) / pi;
                qem[b] += refValue[k] * nA;
            } else {
                valueFraction[k] = scalar(0);
                refValue[k] = scalar(0);
                qin[b] += Iw * nA;
            }
        });
}

// Ray equation div(Ji, I) + a omega I = omega/pi (a sigma T^4 + E/4), with
// the absorption coefficient a per cell (and E per cell when EC is given:
// greyMeanAbsorptionEmission).
void raySourceKernel(fv::fvScalarMatrix& eqn, const scalar* T, const scalar* a, scalar E, scalar sigma, scalar omega,
                     const scalar* EC = nullptr, const scalar* bLambda = nullptr) {
    const fv::FvView v = eqn.context().view();
    scalar* diag = eqn.ldu().diag().data();
    scalar* src = eqn.source().data();
    const scalar pi = scalar(3.14159265358979323846);
    parallel_for(
        eqn.context().nCells(), VELA_LAMBDA(label c) {
            const scalar Ec = EC ? EC[c] : E;
            const scalar T2 = T[c] * T[c];
            const scalar Eb = bLambda ? bLambda[c] : sigma * (T2 * T2);
            const scalar V = v.m.V[c];
            diag[c] += V * (a[c] * omega);
            src[c] += V * (scalar(1) / pi * omega * (a[c] * Eb + Ec / scalar(4)));
        });
}

// Fraction of the black-body emissive power below lambda T [um K]: the
// standard table of radiative heat transfer texts (as v1912's
// blackBodyEmission), linear between the points and clamped outside.
constexpr int kPlanckN = 97;
const double kPlanckX[kPlanckN] = {
    1000, 1100, 1200, 1300, 1400, 1500,  1600,  1700,  1800,  1900,  2000,  2100, 2200, 2300, 2400, 2500, 2600,
    2700, 2800, 2900, 3000, 3100, 3200,  3300,  3400,  3500,  3600,  3700,  3800, 3900, 4000, 4100, 4200, 4300,
    4400, 4500, 4600, 4700, 4800, 4900,  5000,  5100,  5200,  5300,  5400,  5500, 5600, 5700, 5800, 5900, 6000,
    6100, 6200, 6300, 6400, 6500, 6600,  6700,  6800,  6900,  7000,  7100,  7200, 7300, 7400, 7500, 7600, 7700,
    7800, 7900, 8000, 8100, 8200, 8300,  8400,  8500,  8600,  8700,  8800,  8900, 9000, 9100, 9200, 9300, 9400,
    9500, 9600, 9700, 9800, 9900, 10000, 12000, 15000, 20000, 30000, 40000, 50000};
const double kPlanckF[kPlanckN] = {
    0.00032, 0.00091, 0.00213, 0.00432, 0.00779, 0.01280, 0.01972, 0.02853, 0.03934, 0.05210, 0.06672, 0.08305, 0.10088,
    0.12002, 0.14025, 0.16135, 0.18311, 0.20535, 0.22788, 0.25055, 0.27322, 0.29576, 0.31809, 0.34009, 0.36172, 0.38290,
    0.40359, 0.42375, 0.44336, 0.46240, 0.48085, 0.49872, 0.51599, 0.53267, 0.54877, 0.56429, 0.57925, 0.59366, 0.60753,
    0.62088, 0.63372, 0.64606, 0.65794, 0.66935, 0.68033, 0.69087, 0.70101, 0.71076, 0.72012, 0.72913, 0.73778, 0.74610,
    0.75410, 0.76180, 0.76920, 0.77631, 0.78316, 0.78975, 0.79609, 0.80219, 0.80807, 0.81373, 0.81918, 0.82443, 0.82949,
    0.83436, 0.83906, 0.84359, 0.84796, 0.85218, 0.85625, 0.86017, 0.86396, 0.86762, 0.87115, 0.87456, 0.87786, 0.88105,
    0.88413, 0.88711, 0.88999, 0.89277, 0.89547, 0.89807, 0.90060, 0.90304, 0.90541, 0.90770, 0.90992, 0.91207, 0.91415,
    0.94505, 0.96893, 0.98555, 0.99529, 0.99792, 0.99890};

VELA_HD inline scalar planckFraction(scalar lambdaT, const scalar* X, const scalar* F) {
    const scalar x = scalar(1e6) * lambdaT;
    if (x < X[0]) return F[0];
    if (x >= X[kPlanckN - 1]) return F[kPlanckN - 1];
    int lo = 0, hi = 0;
    for (int i = 0; i < kPlanckN; ++i) {
        if (x >= X[i]) {
            lo = hi = i;
        } else {
            hi = i;
            break;
        }
    }
    if (lo == hi) return F[hi];
    return F[lo] + (F[hi] - F[lo]) * (x - X[lo]) / (X[hi] - X[lo]);
}

// The band's black-body emission sigma T^4 (f(l1 T) - f(l0 T)) per cell or
// boundary face (blackBodyEmission::EbDeltaLambdaT).
void bandEmissionKernel(label n, const scalar* T, scalar l0, scalar l1, scalar sigma, const scalar* X, const scalar* F,
                        scalar* Eb) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar T2 = T[i] * T[i];
            const scalar e = sigma * (T2 * T2);
            Eb[i] = e * (planckFraction(l1 * T[i], X, F) - planckFraction(l0 * T[i], X, F));
        });
}

// Rp = sum over the bands of 4 sigma a_j (f(l1 T) - f(l0 T)) (v1912's fvDOM::Rp
// for a banded absorption model).
void bandRpKernel(label n, const scalar* T, const scalar* const* a, const scalar* lim, int nBands, scalar sigma,
                  const scalar* X, const scalar* F, scalar* Rp) {
    parallel_for(
        n, VELA_LAMBDA(label c) {
            scalar r = 0;
            for (int j = 0; j < nBands; ++j) {
                const scalar d = planckFraction(lim[2 * j + 1] * T[c], X, F) - planckFraction(lim[2 * j] * T[c], X, F);
                const scalar t = scalar(4) * sigma * a[j][c] * d;
                r = j == 0 ? t : r + t;
            }
            Rp[c] = r;
        });
}

// wideBandAbsorptionEmission's E of a band: EhrrCoeff Qdot dLambda/total.
void bandHrrKernel(label n, const scalar* Q, scalar Ehrr, scalar dLambda, scalar total, scalar* E, bool add) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar e = Ehrr * Q[i] * dLambda / total;
            E[i] = add ? E[i] + e : e;
        });
}

void scaleKernel(label n, const scalar* x, scalar f, scalar* out) {
    parallel_for(n, VELA_LAMBDA(label i) { out[i] = f * x[i]; });
}

void accumulateKernel(label n, scalar* acc, const scalar* x, scalar w) {
    parallel_for(n, VELA_LAMBDA(label i) { acc[i] += w * x[i]; });
}
void fillKernel(label n, scalar* x, scalar v) {
    parallel_for(n, VELA_LAMBDA(label i) { x[i] = v; });
}
void addKernel(label n, scalar* acc, const scalar* x) {
    parallel_for(n, VELA_LAMBDA(label i) { acc[i] += x[i]; });
}

void faceDotKernel(label n, const Vec3* Sf, Vec3 d, scalar* J) {
    parallel_for(n, VELA_LAMBDA(label f) { J[f] = d.x * Sf[f].x + d.y * Sf[f].y + d.z * Sf[f].z; });
}

// Ru += a G_band - E and Rp += 4 sigma a for one band (v1912's fvDOM::Ru and
// Rp; the emission uses the absorption coefficient).
void bandSourceKernel(label n, scalar* Ru, scalar* Rp, const scalar* a, const scalar* G, scalar E, scalar sigma) {
    parallel_for(
        n, VELA_LAMBDA(label c) {
            Ru[c] += a[c] * G[c] - E;
            Rp[c] += scalar(4) * sigma * a[c];
        });
}

// Sh = Ru - fvm::Sp(4 Rp T^3/Cpv, he) - Rp T^3 (T - 4 he/Cpv) with Ru and Rp
// per cell (less E per cell when EC is given: greyMeanAbsorptionEmission's
// emission follows the current heat release); Cpv of the local mixture.
void shCellKernel(fv::fvScalarMatrix& E, thermo::FluidThermo::MixtureView mv, const scalar* p, const scalar* T,
                  const scalar* Ru, const scalar* Rp, const scalar* EC = nullptr, const scalar* storedCpv = nullptr) {
    const fv::FvView v = E.context().view();
    scalar* diag = E.ldu().diag().data();
    scalar* src = E.source().data();
    const scalar* he = E.psi().internal().data();
    parallel_for(
        E.context().nCells(), VELA_LAMBDA(label c) {
            const scalar Cpv = storedCpv ? storedCpv[c] : mv.cell(c).Cpv(p[c], T[c]);
            const scalar T3 = T[c] * (T[c] * T[c]);
            const scalar V = v.m.V[c];
            diag[c] += V * (scalar(4) * Rp[c] * T3 / Cpv);
            src[c] += V * (EC ? Ru[c] - EC[c] : Ru[c]);
            src[c] -= V * (Rp[c] * T3 * (T[c] - scalar(4) * he[c] / Cpv));
        });
}

// OpenFOAM's rotationTensor(n1, n2) applied to v (v1912 transform.H).
Vec3 rotateVec(const std::array<double, 3>& n1, const std::array<double, 3>& n2, const Vec3& v) {
    const double s = n1[0] * n2[0] + n1[1] * n2[1] + n1[2] * n2[2];
    const std::array<double, 3> n3{n1[1] * n2[2] - n1[2] * n2[1], n1[2] * n2[0] - n1[0] * n2[2],
                                   n1[0] * n2[1] - n1[1] * n2[0]};
    const double m3 = n3[0] * n3[0] + n3[1] * n3[1] + n3[2] * n3[2];
    double R[3][3];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            const double I = i == j ? 1.0 : 0.0;
            if (m3 > 1e-15)
                R[i][j] = s * I + (1 - s) * (n3[static_cast<std::size_t>(i)] * n3[static_cast<std::size_t>(j)]) / m3 +
                          (n2[static_cast<std::size_t>(i)] * n1[static_cast<std::size_t>(j)] -
                           n1[static_cast<std::size_t>(i)] * n2[static_cast<std::size_t>(j)]);
            else if (s < 0)
                R[i][j] = I + 2 * n1[static_cast<std::size_t>(i)] * n2[static_cast<std::size_t>(j)];
            else
                R[i][j] = I;
        }
    const double x = static_cast<double>(v.x), y = static_cast<double>(v.y), z = static_cast<double>(v.z);
    return Vec3(static_cast<scalar>(R[0][0] * x + R[0][1] * y + R[0][2] * z),
                static_cast<scalar>(R[1][0] * x + R[1][1] * y + R[1][2] * z),
                static_cast<scalar>(R[2][0] * x + R[2][1] * y + R[2][2] * z));
}

class FvDOM final : public Radiation {
public:
    FvDOM(const fv::FvContext& ctx, const io::Case& c, const fv::FvSchemes& schemes, const std::string& startTime,
          thermo::FluidThermo& thermo, std::ostream& log, const io::Dictionary& dict, long long solverFreq);

    // Sh = Ru - Sp(4 Rp T^3/Cpv, he) - Rp T^3 (T - 4 he/Cpv) with Ru = sum
    // over the bands of a G_band - E and Rp = sum 4 a sigma: v1912's fvDOM
    // uses the absorptivity for emission too. The absorption field is set by
    // the first solve: before it only -E remains.
    void addSh(fv::fvScalarMatrix& E) const override {
        const thermo::FluidThermo& th = thermo_;
        if (wideBand_) {
            // The emission of every band uses its share of the black body at
            // the current temperature (Rp) and of the heat release (E).
            bandRpKernel(ctx_.nCells(), th.T().internal().data(), aPtrs_.data(), bandLim_.data(),
                         static_cast<int>(nLambda_), sigma_, planckX_.data(), planckF_.data(), RpBand_.data());
            shCellKernel(E, th.mixtureView(), th.p().internal().data(), th.T().internal().data(), Ru_.data(),
                         RpBand_.data(), emission(-1), th.storedCpv().empty() ? nullptr : th.storedCpv().data());
            return;
        }
        shCellKernel(E, th.mixtureView(), th.p().internal().data(), th.T().internal().data(), Ru_.data(), Rp_.data(),
                     greyMean_ ? emission() : nullptr, th.storedCpv().empty() ? nullptr : th.storedCpv().data());
    }
    std::vector<io::FieldData> modelWriteData() const override {
        std::vector<io::FieldData> out;
        out.push_back(toFieldData(*G_, dimensions(1, 0, -3)));
        out.push_back(toFieldData(*qr_, dimensions(1, 0, -3)));
        out.push_back(toFieldData(*qin_, dimensions(1, 0, -3)));
        if (io::foundationDialect()) {
            // OpenFOAM 13 and 14 also write the emitted flux and the
            // absorption coefficient.
            out.push_back(toFieldData(*qem_, dimensions(1, 0, -3)));
            out.push_back(toFieldData(absorption(), dimensions(0, -1, 0)));
        }
        for (const Ray& r : rays_)
            for (std::size_t j = 0; j < r.I.size(); ++j) out.push_back(toFieldData(*r.I[j], r.data[j]));
        return out;
    }
    const fv::volScalarField& qr() const override { return *qr_; }
    const fv::volScalarField* G() const override { return G_.get(); }

protected:
    void calculate(bool finalIter) override;

private:
    struct Ray {
        RayGeometry g;
        std::vector<io::FieldData> data;                     // per band
        std::vector<std::unique_ptr<fv::volScalarField>> I;  // ILambda_<ray>_<band>
        std::unique_ptr<fv::surfaceScalarField> J;
        Array<scalar> qr, qin, qem;  // boundary faces
    };
    struct Wall {
        label patch = -1;
        bool wideBand = false;
        std::vector<scalar> emissivity, transmissivity;  // per band
        // Grey walls: the emissivity per face; solidAbsorption takes it
        // from the solid region behind the wall at every solve.
        Array<scalar> eFace;
        bool solid = false;
        // v2412 qRadExt/qRadExtDir: the external flux and its direction
        // (zero: each face's ray closest to its inward normal), and per
        // ray the intensity source qRadExt/|dAve| on the faces that ray
        // carries it (empty when the ray carries it on none).
        double qRadExt = 0;
        Vec3 qRadExtDir{0, 0, 0};
        std::vector<Array<scalar>> isource;
    };
    void setExternalSources();  // Wall::isource from the ray directions
    scalar correctRay(std::size_t ray, bool finalIter);
    // a of the last solve: the band's, its boundary the owner cell's value;
    // with several bands their mean weighted with the band widths, zero on
    // the boundary.
    fv::volScalarField absorption() const;
    void setDirections();        // J and the device copies of d, dAve
    void alignRays(bool first);  // external beam: rays turned to the sun
    std::size_t sunRay() const;  // the ray closest to the sun
    void updateSources();        // Ru, Rp
    // greyMeanAbsorptionEmission: E = EhrrCoeff Qdot per cell (into EC_).
    // wideBandAbsorptionEmission: band j's EhrrCoeff_j Qdot dLambda_j/total,
    // or (band -1) the sum over the bands.
    const scalar* emission(int band = 0) const;
    void readGreyMean(const io::Dictionary& dict);
    void readWideBand(const io::Dictionary& dict);

    const fv::FvContext& ctx_;
    const io::Case& case_;
    const fv::FvSchemes& schemes_;
    thermo::FluidThermo& thermo_;
    std::ostream& log_;
    label nLambda_ = 1;
    scalar E_ = 0, sigma_ = 0;
    std::vector<Array<scalar>> aBand_;  // absorption coefficient per band and cell
    scalar tolerance_ = 0;
    int maxIter_ = 50;
    bool solved_ = false;
    // greyMeanAbsorptionEmission: the species' coefficients, EhrrCoeff and
    // the emission scratch (the absorption goes into aBand_[0]).
    bool greyMean_ = false;
    Array<GreyMeanSpecie> gm_;
    Array<scalar> W_;
    scalar Ehrr_ = 0;
    mutable Array<scalar> EC_;
    // wideBandAbsorptionEmission: per band the species coefficients (gm_
    // holds nLambda_ x gmN_ entries), the wavelength limits [m], EhrrCoeff,
    // and the band's black-body emission per cell and boundary face.
    bool wideBand_ = false;
    int gmN_ = 0;
    std::vector<double> lim_, EhrrBand_;
    double totalWave_ = 0;
    Array<scalar> bandLim_, planckX_, planckF_;
    Array<const scalar*> aPtrs_;
    std::vector<Array<scalar>> bLambda_, bLambdaB_;
    mutable Array<scalar> RpBand_;
    std::vector<Ray> rays_;
    std::vector<Wall> walls_;
    std::unique_ptr<fv::volScalarField> G_, qr_, qin_, qem_;
    std::unique_ptr<linalg::LinearSolver> solver_;
    std::vector<Array<const scalar*>> rayIb_;  // per band: the rays' boundary values
    Array<const scalar*> rayQin_;              // OpenFOAM Foundation: the rays' stored qin
    Array<Vec3> rayD_, rayDAve_;
    Array<scalar> Ru_, Rp_, Gband_;
    // External beam (useExternalBeam, solarCalculatorCoeffs).
    bool beam_ = false, tracking_ = false;
    std::vector<double> spectral_;
    Vec3 sunDir_;
    double Edn_ = 0, interval_ = 0;
    long long updateIndex_ = 0;
    double day_ = 0, hour_ = 0, meridian_ = 0, longitude_ = 0, latitude_ = 0, A_ = 0, B_ = 0;
    Vec3 up_, east_;
};

FvDOM::FvDOM(const fv::FvContext& ctx, const io::Case& c, const fv::FvSchemes& schemes, const std::string& startTime,
             thermo::FluidThermo& thermo, std::ostream& log, const io::Dictionary& dict, long long solverFreq)
    : Radiation(solverFreq), ctx_(ctx), case_(c), schemes_(schemes), thermo_(thermo), log_(log) {
    sigma_ = static_cast<scalar>(stefanBoltzmann());
    const label nC = ctx.nCells();
    const std::string ae = dict.getOrDefault<std::string>("absorptionEmissionModel", "none");
    std::vector<std::vector<scalar>> aHost;
    if (ae == "greyMeanAbsorptionEmission") {
        // One band; the absorption is set from the species at every solve.
        readGreyMean(dict);
        aHost.assign(1, std::vector<scalar>(static_cast<std::size_t>(nC), scalar(0)));
    } else if (ae == "constantAbsorptionEmission") {
        const io::Dictionary* coeffs = dict.findDict("constantAbsorptionEmissionCoeffs");
        if (!coeffs) throw std::runtime_error("radiationProperties: constantAbsorptionEmissionCoeffs not found");
        const scalar a = fv::options_detail::readDimensionedScalar(*coeffs, "absorptivity");
        (void)fv::options_detail::readDimensionedScalar(*coeffs, "emissivity");
        E_ = fv::options_detail::readDimensionedScalar(*coeffs, "E");
        aHost.assign(1, std::vector<scalar>(static_cast<std::size_t>(nC), a));
    } else if (ae == "multiBandAbsorptionEmission") {
        // Uniform coefficients per band, no emission source; as every
        // non-wide-band model only band 0 absorbs (below).
        const io::Dictionary* coeffs = dict.findDict("multiBandAbsorptionEmissionCoeffs");
        if (!coeffs) throw std::runtime_error("radiationProperties: multiBandAbsorptionEmissionCoeffs not found");
        const std::vector<double> a = coeffs->get<std::vector<double>>("absorptivity");
        (void)coeffs->get<std::vector<double>>("emissivity");
        if (a.empty()) throw std::runtime_error("multiBandAbsorptionEmissionCoeffs: empty absorptivity");
        aHost.assign(a.size(), {});
        for (std::size_t j = 0; j < a.size(); ++j)
            aHost[j].assign(static_cast<std::size_t>(nC), static_cast<scalar>(a[j]));
    } else if (ae == "wideBandAbsorptionEmission") {
        // Bands with their own species coefficients, set at every solve.
        readWideBand(dict);
        aHost.assign(lim_.size() / 2, std::vector<scalar>(static_cast<std::size_t>(nC), scalar(0)));
    } else if (ae == "multiBandZoneAbsorptionEmission") {
        // Bands with uniform coefficients, replaced in the listed cellZones;
        // no emission source (v1912: ECont is zero, E is zero).
        const io::Dictionary* coeffs = dict.findDict("multiBandZoneAbsorptionEmissionCoeffs");
        if (!coeffs) throw std::runtime_error("radiationProperties: multiBandZoneAbsorptionEmissionCoeffs not found");
        const std::vector<double> a = coeffs->get<std::vector<double>>("absorptivity");
        (void)coeffs->get<std::vector<double>>("emissivity");
        if (a.empty()) throw std::runtime_error("multiBandZoneAbsorptionEmissionCoeffs: empty absorptivity");
        aHost.assign(a.size(), {});
        for (std::size_t j = 0; j < a.size(); ++j)
            aHost[j].assign(static_cast<std::size_t>(nC), static_cast<scalar>(a[j]));
        const io::Dictionary* zd = coeffs->findDict("zones");
        if (!zd) throw std::runtime_error("multiBandZoneAbsorptionEmissionCoeffs: zones not found");
        if (const io::Entry* em = zd->findEntry("emissivity")) em->markUsed();
        const io::Entry* ab = zd->findEntry("absorptivity");
        if (!ab) throw std::runtime_error("multiBandZoneAbsorptionEmissionCoeffs/zones: absorptivity not found");
        ab->markUsed();
        // ("zone" (a0 a1 ...)) pairs.
        const io::TokenList& tk = zd->lookupStream("absorptivity");
        std::size_t i = 0;
        auto punct = [&](char ch) {
            return i < tk.size() && tk[i].type == io::Token::Type::Punctuation && tk[i].punct == ch;
        };
        if (i < tk.size() && tk[i].type == io::Token::Type::Label) ++i;
        if (!punct('(')) throw std::runtime_error("multiBandZoneAbsorptionEmissionCoeffs/zones: bad absorptivity");
        ++i;
        while (i < tk.size() && !punct(')')) {
            if (tk[i].type != io::Token::Type::String && tk[i].type != io::Token::Type::Word)
                throw std::runtime_error("multiBandZoneAbsorptionEmissionCoeffs/zones: bad absorptivity");
            const std::string zn = tk[i].text;
            ++i;
            if (i < tk.size() && tk[i].type == io::Token::Type::Label) ++i;
            if (!punct('(')) throw std::runtime_error("multiBandZoneAbsorptionEmissionCoeffs/zones: bad absorptivity");
            ++i;
            std::vector<double> v;
            while (i < tk.size() && !punct(')')) {
                v.push_back(tk[i].type == io::Token::Type::Label ? static_cast<double>(tk[i].labelValue)
                                                                 : tk[i].scalarValue);
                ++i;
            }
            ++i;
            if (v.size() != a.size())
                throw std::runtime_error("multiBandZoneAbsorptionEmissionCoeffs/zones: zone " + zn + " has " +
                                         std::to_string(v.size()) + " bands");
            const io::Zone* z = nullptr;
            for (const auto& cz : c.meshExtras().cellZones)
                if (cz.name == zn) z = &cz;
            if (!z) throw std::runtime_error("multiBandZoneAbsorptionEmission: cannot find cellZone " + zn);
            for (label cell : z->labels)
                for (std::size_t j = 0; j < a.size(); ++j)
                    aHost[j][static_cast<std::size_t>(cell)] = static_cast<scalar>(v[j]);
        }
    } else {
        io::refuse("radiation", "absorptionEmissionModel " + ae +
                                    " with fvDOM (constantAbsorptionEmission, greyMeanAbsorptionEmission, "
                                    "multiBandAbsorptionEmission, multiBandZoneAbsorptionEmission and "
                                    "wideBandAbsorptionEmission are supported)");
    }
    nLambda_ = static_cast<label>(aHost.size());
    // v1912 quirk: fvDOM's absorptionEmission->correct(a, aLambda) is the
    // base class's (all but wideBandAbsorptionEmission), which sets only
    // aLambda[0]; the other bands keep the
    // zero field they were created with, so their gas neither absorbs nor
    // emits.
    for (std::size_t j = 1; j < aHost.size(); ++j) std::fill(aHost[j].begin(), aHost[j].end(), scalar(0));
    aBand_.resize(aHost.size());
    for (std::size_t j = 0; j < aHost.size(); ++j) aBand_[j].assign(aHost[j]);
    if (wideBand_) {
        std::vector<const scalar*> ap;
        for (const auto& a : aBand_) ap.push_back(a.data());
        aPtrs_.assign(ap);
        bLambda_.resize(aHost.size());
        bLambdaB_.resize(aHost.size());
        for (std::size_t j = 0; j < aHost.size(); ++j) {
            bLambda_[j] = Array<scalar>(nC);
            bLambdaB_[j] = Array<scalar>(ctx.nBoundaryFaces());
        }
        RpBand_ = Array<scalar>(nC);
    }
    // v1912's fvDOM constructs the scatter model but never uses it.
    (void)readScatter(dict);
    const io::Dictionary* fc = dict.findDict("fvDOMCoeffs");
    if (!fc) throw std::runtime_error("radiationProperties: fvDOMCoeffs not found");
    const int nPhi = static_cast<int>(fc->get<std::int64_t>("nPhi"));
    const int nTheta = static_cast<int>(fc->get<std::int64_t>("nTheta"));
    tolerance_ = static_cast<scalar>(fc->get<double>("tolerance"));
    maxIter_ = static_cast<int>(fc->get<std::int64_t>("maxIter"));
    for (const char* key : {"useSolarLoad", "cacheDiv"}) {
        if (fc->getOrDefault<bool>(key, false)) io::refuse("radiation", std::string("fvDOMCoeffs ") + key + " true");
    }
    int nD = 0;
    for (int d = 0; d < 3; ++d) nD += ctx.solveDirection(d) ? 1 : 0;
    if (nD == 1 || (nD == 2 && ctx.solveDirection(2)))
        io::refuse("radiation", "fvDOM on a " + std::to_string(nD) +
                                    "-D mesh whose empty direction is not z (3-D meshes and x-y 2-D meshes are "
                                    "supported)");
    beam_ = fc->getOrDefault<bool>("useExternalBeam", false);
    if (beam_) {
        // v1912 solarCalculator: the sun direction and the direct normal
        // irradiance of the beam that enters through transparent patches.
        if (nD != 3) throw std::runtime_error("fvDOMCoeffs: the external beam needs a 3-D mesh");
        spectral_ = fc->get<std::vector<double>>("spectralDistribution");
        double sum = 0;
        for (double v : spectral_) sum += v;
        for (double& v : spectral_) v /= sum;
        if (static_cast<label>(spectral_.size()) != nLambda_)
            throw std::runtime_error("fvDOMCoeffs: spectralDistribution has " + std::to_string(spectral_.size()) +
                                     " bands and the absorption model " + std::to_string(nLambda_));
        const io::Dictionary* sd = dict.findDict("solarCalculatorCoeffs");
        if (!sd) throw std::runtime_error("radiationProperties: solarCalculatorCoeffs not found");
        const std::string dirModel = v1912SunModelName(sd->get<std::string>("sunDirectionModel"));
        meridian_ = sd->get<double>("localStandardMeridian");
        day_ = sd->get<double>("startDay");
        hour_ = sd->get<double>("startTime");
        longitude_ = sd->get<double>("longitude");
        latitude_ = sd->get<double>("latitude");
        up_ = sd->get<Vec3>("gridUp");
        east_ = sd->get<Vec3>("gridEast");
        (void)sd->get<double>("C");
        const double t0 = ctx.registry().time();
        SunPosition sp;
        if (dirModel == "sunDirConstant") {
            sp = sunPositionV1912(day_, hour_, meridian_, longitude_, latitude_, up_, east_);
            if (sd->found("sunDirection")) {
                const Vec3 s = sd->get<Vec3>("sunDirection");
                sp.dir = s / mag(s);
            }
        } else if (dirModel == "sunDirTracking") {
            tracking_ = true;
            interval_ = sd->get<double>("sunTrackingUpdateInterval");
            sp = sunPositionV1912(day_ + t0 / 86400.0, solarHour(hour_, t0), meridian_, longitude_, latitude_, up_,
                                  east_);
        } else {
            io::refuse("radiation", "solarCalculatorCoeffs sunDirectionModel " + dirModel +
                                        " (sunDirConstant and sunDirTracking are supported)");
        }
        sunDir_ = sp.dir;
        const std::string lm = v1912SunModelName(sd->get<std::string>("sunLoadModel"), true);
        if (lm == "sunLoadConstant") {
            Edn_ = sd->get<double>("directSolarRad");
            if (sd->get<double>("diffuseSolarRad") > 0)
                throw std::runtime_error("solarCalculatorCoeffs: the fvDOM external beam needs diffuseSolarRad 0");
        } else if (lm == "sunLoadFairWeatherConditions") {
            const double cloud = sd->getOrDefault<double>("skyCloudCoverFraction", 0.0);
            A_ = sd->get<double>("A");
            B_ = sd->get<double>("B");
            if (sd->found("beta"))
                io::refuse("radiation", "solarCalculatorCoeffs beta (the altitude comes from the calendar)");
            Edn_ = (1.0 - 0.75 * std::pow(cloud, 3.0)) * A_ / std::exp(B_ / sp.sinBeta);
            (void)sd->get<double>("groundReflectivity");
        } else if (lm == "sunLoadTheoreticalMaximum") {
            Edn_ = sd->get<double>("Setrn") * sd->get<double>("SunPrime");
            (void)sd->get<double>("groundReflectivity");
        } else {
            io::refuse("radiation", "solarCalculatorCoeffs sunLoadModel " + lm);
        }
        // v1912 recomputes the irradiance with the fair-weather formula
        // whenever a tracked sun moves (A = 0 for the other loads).
        if (tracking_) Edn_ = A_ / std::exp(B_ / sp.sinBeta);
        for (const char* k : {"Setrn", "SunPrime", "A", "B", "groundReflectivity", "skyCloudCoverFraction",
                              "directSolarRad", "diffuseSolarRad", "sunDirection", "sunTrackingUpdateInterval"})
            if (const io::Entry* e = sd->findEntry(k)) e->markUsed();
    }
    const std::vector<RayGeometry> geo = fvDOMRays(nD, nPhi, nTheta);
    log_ << "Selecting radiationModel fvDOM\nfvDOM : Allocated " << geo.size() << " rays\n";

    const label nB = ctx.nBoundaryFaces();
    auto makeB = [&](const char* name) {
        auto f = std::make_unique<fv::volScalarField>(ctx, name, scalar(0), "calculated");
        return f;
    };
    qr_ = startQr(ctx, c, startTime);
    qin_ = makeB("qin");
    qem_ = makeB("qem");
    // G is not read (v1912 writes it with calculated patches).
    G_ = makeB("G");

    for (std::size_t i = 0; i < geo.size(); ++i) {
        Ray r;
        r.g = geo[i];
        for (label j = 0; j < nLambda_; ++j) {
            const std::string name = "ILambda_" + std::to_string(i) + "_" + std::to_string(j);
            io::FieldData data =
                c.hasField(name, startTime) ? c.readField(name, startTime) : c.readField("IDefault", startTime);
            data.name = name;
            r.I.push_back(std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, data)));
            r.data.push_back(std::move(data));
        }
        r.J = std::make_unique<fv::surfaceScalarField>(ctx, "Ji");
        r.qr = Array<scalar>(nB);
        r.qin = Array<scalar>(nB);
        r.qem = Array<scalar>(nB);
        fillKernel(nB, r.qr.data(), 0);
        fillKernel(nB, r.qin.data(), 0);
        fillKernel(nB, r.qem.data(), 0);
        rays_.push_back(std::move(r));
    }
    if (beam_) alignRays(true);
    setDirections();
    rayIb_.resize(static_cast<std::size_t>(nLambda_));
    for (label j = 0; j < nLambda_; ++j) {
        std::vector<const scalar*> ptrs;
        for (const Ray& r : rays_) ptrs.push_back(r.I[static_cast<std::size_t>(j)]->boundary().data());
        rayIb_[static_cast<std::size_t>(j)].assign(ptrs);
    }
    if (io::foundationDialect()) {
        std::vector<const scalar*> q;
        for (const Ray& r : rays_) q.push_back(r.qin.data());
        rayQin_.assign(q);
    }
    Ru_ = Array<scalar>(nC);
    Rp_ = Array<scalar>(nC);
    Gband_ = Array<scalar>(nC);
    updateSources();

    // Walls: emissivity (and transmissivity) from boundaryRadiationProperties.
    const std::string brp = c.constantDir() + "/boundaryRadiationProperties";
    io::Dictionary bdict;
    bool haveBrp = io::fileExists(brp);
    if (haveBrp) bdict = io::readDictionary(brp, c.parseOptions());
    for (const Ray& r : rays_)
        for (const io::FieldData& d : r.data)
            if (addFoundationWallEmissivity(bdict, d)) haveBrp = true;
    const auto& patches = ctx.patches();
    const fv::volScalarField& I0 = *rays_.front().I.front();
    for (label i = 0; i < I0.nPatches(); ++i) {
        const std::string t = I0.patchField(i).type();
        if (t != "greyDiffusiveRadiation" && t != "wideBandDiffusiveRadiation") continue;
        const std::string& pname = patches[static_cast<std::size_t>(i)].name;
        Wall w;
        w.patch = i;
        w.wideBand = t == "wideBandDiffusiveRadiation";
        if (!w.wideBand && nLambda_ != 1)
            throw std::runtime_error("IDefault, patch " + pname +
                                     ": greyDiffusiveRadiation with a non-grey absorption model (use "
                                     "wideBandDiffusiveRadiation)");
        if (!w.wideBand && beam_)
            io::refuse("radiation", "IDefault, patch " + pname +
                                        ": greyDiffusiveRadiation with useExternalBeam (wideBandDiffusiveRadiation "
                                        "is supported)");
        const io::Dictionary* pd =
            haveBrp ? io::findPatchEntry(bdict, c.meshExtras().patches[static_cast<std::size_t>(i)]) : nullptr;
        if (!pd)
            throw std::runtime_error("IDefault, patch " + pname + ": " + t +
                                     " needs the patch's entry in constant/boundaryRadiationProperties");
        const std::string mode = pd->getOrDefault<std::string>("type", "lookup");
        if (mode == "lookup") {
            if (nLambda_ != 1)
                throw std::runtime_error(brp + ", patch " + pname +
                                         ": type lookup has 1 band and the absorption "
                                         "model " +
                                         std::to_string(nLambda_) + " (use opaqueDiffusive with multiBandAbsorption)");
            const scalar e = static_cast<scalar>(pd->get<double>("emissivity"));
            const scalar tr = static_cast<scalar>(pd->getOrDefault<double>("transmissivity", 0.0));
            if (const io::Entry* x = pd->findEntry("absorptivity")) x->markUsed();
            w.emissivity.assign(static_cast<std::size_t>(nLambda_), e);
            w.transmissivity.assign(static_cast<std::size_t>(nLambda_), tr);
        } else if (mode == "opaqueDiffusive" && !w.wideBand) {
            // Grey: the wall model's emissivity (opaque: no transmission).
            const io::Dictionary* wm = pd->findDict("wallAbsorptionEmissionModel");
            const std::string wt = wm ? wm->getOrDefault<std::string>("type", "") : "";
            if (wt == "solidAbsorption") {
                if (patches[static_cast<std::size_t>(i)].mapping.sampleRegion.empty())
                    throw std::runtime_error(brp + ", patch " + pname +
                                             ": solidAbsorption needs a mapped wall to another region");
                w.solid = true;
                w.emissivity.assign(1, scalar(1));
            } else if (wt == "constantAbsorption") {
                wm->findEntry("absorptivity")->markUsed();
                w.emissivity.assign(1, static_cast<scalar>(wm->get<double>("emissivity")));
            } else {
                io::refuse("radiation", brp + ", patch " + pname + ": wallAbsorptionEmissionModel " + wt +
                                            " with greyDiffusiveRadiation (solidAbsorption and constantAbsorption "
                                            "are supported)");
            }
            w.transmissivity.assign(1, scalar(0));
        } else if (mode == "opaqueDiffusive" || mode == "opaqueReflective" || mode == "transparent") {
            if (!w.wideBand)
                io::refuse("radiation", brp + ", patch " + pname + ": type " + mode +
                                            " with greyDiffusiveRadiation (lookup is supported)");
            const io::Dictionary* wm = pd->findDict("wallAbsorptionEmissionModel");
            const std::string wt = wm ? wm->getOrDefault<std::string>("type", "") : "";
            if (wt != "multiBandAbsorption")
                io::refuse("radiation", brp + ", patch " + pname + ": wallAbsorptionEmissionModel " + wt +
                                            " with fvDOM (multiBandAbsorption is supported)");
            for (const io::Entry* x : wm->entries()) x->markUsed();
            if (const io::Entry* x = pd->findEntry("fd")) x->markUsed();
            const std::vector<double> e = wm->get<std::vector<double>>("emissivity");
            if (static_cast<label>(e.size()) != nLambda_)
                throw std::runtime_error(brp + ", patch " + pname + ": " + std::to_string(e.size()) +
                                         " emissivities for " + std::to_string(nLambda_) + " bands");
            for (double v : e) w.emissivity.push_back(static_cast<scalar>(v));
            w.transmissivity.assign(static_cast<std::size_t>(nLambda_), mode == "transparent" ? scalar(1) : scalar(0));
        } else {
            io::refuse("radiation", brp + ", patch " + pname + ": type " + mode +
                                        " (lookup, opaqueDiffusive, opaqueReflective and transparent are supported)");
        }
        if (!w.wideBand) {
            w.eFace = Array<scalar>(patches[static_cast<std::size_t>(i)].size);
            fillKernel(w.eFace.size(), w.eFace.data(), w.emissivity[0]);
            // External flux, from v2206 (v1912 has no such entries: they
            // are left unused there).
            const io::Dictionary& fd = rays_.front().data.front().patches[static_cast<std::size_t>(i)].dict;
            if (io::esiSince(2206)) {
                w.qRadExt = fd.getOrDefault<double>("qRadExt", 0.0);
                if (fd.found("qRadExtDir")) w.qRadExtDir = fd.get<Vec3>("qRadExtDir");
                // Every ray's field is read from the same file.
                for (const Ray& r : rays_)
                    for (const io::FieldData& d : r.data)
                        for (const char* key : {"qRadExt", "qRadExtDir"})
                            if (const io::Entry* x = d.patches[static_cast<std::size_t>(i)].dict.findEntry(key))
                                x->markUsed();
            }
        }
        walls_.push_back(std::move(w));
    }
    setExternalSources();
    solver_ = linalg::makeSolver(fv::solverControls(io::solverDict(c.fvSolution(), "Ii")));
}

// v2412 greyDiffusiveRadiation qRadExt > 0: the ray closest to qRadExtDir
// (largest qRadExtDir & d, the first on ties) carries qRadExt/|dAve| on
// every face of the wall; with a zero direction each face's ray closest to
// its inward normal (largest -n & d) carries it on that face.
void FvDOM::setExternalSources() {
    const auto& Sf = ctx_.mesh().hostGeometry().faceAreas;
    for (Wall& w : walls_) {
        w.isource.clear();
        if (!(w.qRadExt > 0)) continue;
        const auto& pf = rays_.front().I.front()->patchField(w.patch);
        const std::size_t nf = static_cast<std::size_t>(pf.size());
        const std::size_t f0 = static_cast<std::size_t>(pf.start());  // the FvMesh face numbering
        std::vector<std::vector<scalar>> src(rays_.size());
        auto best = [&](const Vec3& v) {
            std::size_t id = 0;
            scalar maxRay = -std::numeric_limits<scalar>::max();
            for (std::size_t r = 0; r < rays_.size(); ++r) {
                const scalar dir = dot(v, rays_[r].g.d);
                if (dir > maxRay) {
                    maxRay = dir;
                    id = r;
                }
            }
            return id;
        };
        auto add = [&](std::size_t r, std::size_t k) {
            if (src[r].empty()) src[r].assign(nf, scalar(0));
            src[r][k] += static_cast<scalar>(w.qRadExt) / mag(rays_[r].g.dAve);
        };
        if (mag(w.qRadExtDir) > 0) {
            const std::size_t r = best(w.qRadExtDir);
            for (std::size_t k = 0; k < nf; ++k) add(r, k);
        } else {
            for (std::size_t k = 0; k < nf; ++k) {
                const Vec3 S = Sf[f0 + k];
                const Vec3 n = S / mag(S);
                add(best(-n), k);
            }
        }
        w.isource.resize(rays_.size());
        for (std::size_t r = 0; r < rays_.size(); ++r)
            if (!src[r].empty()) w.isource[r].assign(src[r]);
    }
}

void FvDOM::setDirections() {
    std::vector<Vec3> ds, dAves;
    for (Ray& r : rays_) {
        faceDotKernel(ctx_.nFaces(), ctx_.mesh().view().Sf, r.g.dAve, r.J->values().data());
        ds.push_back(r.g.d);
        dAves.push_back(r.g.dAve);
    }
    rayD_.assign(ds);
    rayDAve_.assign(dAves);
}

std::size_t FvDOM::sunRay() const {
    std::size_t id = 0;
    double best = -1e300;
    for (std::size_t i = 0; i < rays_.size(); ++i) {
        const double v = static_cast<double>(dot(sunDir_, rays_[i].g.d));
        if (v > best) {
            best = v;
            id = i;
        }
    }
    return id;
}

// v1912 fvDOM::updateRaysDir: on the first call every ray is turned by the
// rotation taking y to the sun direction, then (every call) by the one taking
// the closest ray onto the sun direction.
void FvDOM::alignRays(bool first) {
    auto arr = [](const Vec3& v) {
        return std::array<double, 3>{static_cast<double>(v.x), static_cast<double>(v.y), static_cast<double>(v.z)};
    };
    const std::array<double, 3> s = arr(sunDir_);
    if (first) {
        const std::array<double, 3> y{0, 1, 0};
        for (Ray& r : rays_) {
            r.g.dAve = rotateVec(y, s, r.g.dAve);
            r.g.d = rotateVec(y, s, r.g.d);
        }
    }
    const std::size_t id = sunRay();
    const std::array<double, 3> dSun = arr(rays_[id].g.d);
    for (Ray& r : rays_) {
        r.g.dAve = rotateVec(dSun, s, r.g.dAve);
        r.g.d = rotateVec(dSun, s, r.g.d);
    }
    log_ << "Sun direction : (" << sunDir_.x << " " << sunDir_.y << " " << sunDir_.z << ")\nSun ray ID : " << id
         << "\n";
}

void FvDOM::updateSources() {
    const label nC = ctx_.nCells();
    fillKernel(nC, Ru_.data(), 0);
    fillKernel(nC, Rp_.data(), 0);
    for (label j = 0; j < nLambda_; ++j) {
        fillKernel(nC, Gband_.data(), 0);
        for (const Ray& r : rays_)
            accumulateKernel(nC, Gband_.data(), r.I[static_cast<std::size_t>(j)]->internal().data(),
                             static_cast<scalar>(r.g.omega));
        // Before the first solve the absorption field is zero (v1912).
        if (solved_)
            bandSourceKernel(nC, Ru_.data(), Rp_.data(), aBand_[static_cast<std::size_t>(j)].data(), Gband_.data(), E_,
                             sigma_);
        else {
            fillKernel(nC, Gband_.data(), -E_);
            addKernel(nC, Ru_.data(), Gband_.data());
        }
    }
}

scalar FvDOM::correctRay(std::size_t ray, bool finalIter) {
    Ray& r = rays_[ray];
    const FvMeshView m = ctx_.mesh().view();
    const label nB = ctx_.nBoundaryFaces();
    for (Array<scalar>* q : {&r.qr, &r.qin, &r.qem}) fillKernel(nB, q->data(), 0);
    const scalar* Tb = thermo_.T().boundary().data();
    const bool isSunRay = beam_ && sunRay() == ray;
    const double dAveMag = static_cast<double>(mag(r.g.dAve));
    scalar res = 0;
    for (label j = 0; j < nLambda_; ++j) {
        const std::size_t jj = static_cast<std::size_t>(j);
        fv::volScalarField& I = *r.I[jj];
        const scalar Iext = isSunRay ? static_cast<scalar>(Edn_ * spectral_[jj] / dAveMag) : scalar(0);
        for (const Wall& w : walls_) {
            auto& mp = dynamic_cast<fv::MixedPatchField<scalar>&>(I.patchField(w.patch));
            if (mp.size() == 0) continue;
            if (w.wideBand)
                wideBandKernel(mp.size(), mp.start(), mp.boundaryStart(), m, r.g.d, r.g.dAve, Tb, I.boundary().data(),
                               static_cast<label>(rays_.size()), rayIb_[jj].data(), rayD_.data(), rayDAve_.data(),
                               w.emissivity[jj], w.transmissivity[jj], Iext, sigma_, mp.refValue().data(),
                               mp.refGrad().data(), mp.valueFraction().data(), r.qr.data(), r.qin.data(), r.qem.data(),
                               wideBand_ ? bLambdaB_[jj].data() : nullptr);
            else
                greyDiffusiveKernel(mp.size(), mp.start(), mp.boundaryStart(), m, r.g.dAve, Tb, I.boundary().data(),
                                    static_cast<label>(rays_.size()), rayIb_[jj].data(), rayDAve_.data(),
                                    w.eFace.data(), sigma_, mp.refValue().data(), mp.refGrad().data(),
                                    mp.valueFraction().data(), r.qr.data(), r.qin.data(), r.qem.data(),
                                    w.isource.empty() || w.isource[ray].size() == 0 ? nullptr : w.isource[ray].data(),
                                    rayQin_.size() ? rayQin_.data() : nullptr);
        }
        const fv::DivScheme ds = schemes_.div("div(Ji,Ii_h)");
        const fv::GradScheme dg = schemes_.grad(ds.interp.gradName.empty() ? "grad(Ii_h)" : ds.interp.gradName);
        fv::fvScalarMatrix eqn = fv::fvm::div(*r.J, I, ds, dg);
        if (wideBand_)
            raySourceKernel(eqn, thermo_.T().internal().data(), aBand_[jj].data(), E_, sigma_,
                            static_cast<scalar>(r.g.omega), emission(static_cast<int>(j)), bLambda_[jj].data());
        else
            raySourceKernel(eqn, thermo_.T().internal().data(), aBand_[jj].data(), E_, sigma_,
                            static_cast<scalar>(r.g.omega), greyMean_ ? emission() : nullptr);
        const double alpha = fv::relaxFactor(case_.fvSolution(), "equations", I.name(), finalIter);
        if (alpha > 0) eqn.relax(static_cast<scalar>(alpha));
        const std::vector<linalg::SolverPerformance> perfs = eqn.solve(*solver_);
        logSolve(perfs, log_, std::max(1, case_.control().writePrecision));
        for (const auto& perf : perfs) res = std::max(res, perf.initialResidual);
    }
    return res;
}

GreyMeanCoeffs readGreyMeanCoeffs(const io::Dictionary& dict, const thermo::FluidThermo& th) {
    if (!th.multiComponent())
        throw std::runtime_error("greyMeanAbsorptionEmission: the model needs a multi-component thermo package");
    const io::Dictionary* coeffs = dict.findDict("greyMeanAbsorptionEmissionCoeffs");
    if (!coeffs) coeffs = &dict;
    const std::string table = coeffs->getOrDefault<std::string>("lookUpTableFileName", "none");
    if (table != "none")
        io::refuse("radiation", "greyMeanAbsorptionEmission with a lookUpTableFileName (none is supported)");
    GreyMeanCoeffs out;
    out.Ehrr = static_cast<scalar>(coeffs->get<double>("EhrrCoeff"));
    const std::vector<std::string>& species = th.settings().species;
    for (const std::string& key : coeffs->keys()) {
        const io::Dictionary* sd = coeffs->findDict(key);
        if (!sd) continue;
        const auto it = std::find(species.begin(), species.end(), key);
        if (it == species.end())
            throw std::runtime_error("greyMeanAbsorptionEmission: there is no lookup table and the specie " + key +
                                     " is not found");
        GreyMeanSpecie g;
        g.index = static_cast<int>(it - species.begin());
        g.Tcommon = static_cast<scalar>(sd->get<double>("Tcommon"));
        g.invTemp = sd->get<bool>("invTemp") ? 1 : 0;
        for (const char* k : {"Tlow", "Thigh"}) (void)sd->get<double>(k);
        const std::vector<double> lo = sd->get<std::vector<double>>("loTcoeffs");
        const std::vector<double> hi = sd->get<std::vector<double>>("hiTcoeffs");
        if (lo.size() != 6 || hi.size() != 6)
            throw std::runtime_error("greyMeanAbsorptionEmission, specie " + key + ": 6 coefficients expected");
        for (int i = 0; i < 6; ++i) {
            g.lo[i] = static_cast<scalar>(lo[static_cast<std::size_t>(i)]);
            g.hi[i] = static_cast<scalar>(hi[static_cast<std::size_t>(i)]);
        }
        out.species.push_back(g);
    }
    for (const thermo::ThermoProperties& p : th.settings().speciesProps) out.W.push_back(p.W);
    return out;
}

void FvDOM::readGreyMean(const io::Dictionary& dict) {
    GreyMeanCoeffs gc = readGreyMeanCoeffs(dict, thermo_);
    Ehrr_ = gc.Ehrr;
    gm_.assign(gc.species);
    W_.assign(gc.W);
    greyMean_ = true;
    EC_ = Array<scalar>(ctx_.nCells());
}

const scalar* FvDOM::emission(int band) const {
    const label nc = ctx_.nCells();
    if (!Qdot_) {
        fillKernel(nc, EC_.data(), 0);
    } else if (wideBand_) {
        const auto one = [&](std::size_t j, bool add) {
            bandHrrKernel(nc, Qdot_->internal().data(), static_cast<scalar>(EhrrBand_[j]),
                          static_cast<scalar>(lim_[2 * j + 1] - lim_[2 * j]), static_cast<scalar>(totalWave_),
                          EC_.data(), add);
        };
        if (band >= 0)
            one(static_cast<std::size_t>(band), false);
        else
            for (std::size_t j = 0; j < EhrrBand_.size(); ++j) one(j, j > 0);
    } else {
        scaleKernel(nc, Qdot_->internal().data(), Ehrr_, EC_.data());
    }
    return EC_.data();
}

void FvDOM::readWideBand(const io::Dictionary& dict) {
    const thermo::FluidThermo& th = thermo_;
    if (!th.multiComponent())
        throw std::runtime_error("wideBandAbsorptionEmission: the model needs a multi-component thermo package");
    const io::Dictionary* coeffs = dict.findDict("wideBandAbsorptionEmissionCoeffs");
    if (!coeffs) throw std::runtime_error("radiationProperties: wideBandAbsorptionEmissionCoeffs not found");
    const std::string table = coeffs->getOrDefault<std::string>("lookUpTableFileName", "none");
    if (table != "none")
        io::refuse("radiation", "wideBandAbsorptionEmission with a lookUpTableFileName (none is supported)");
    const std::vector<std::string>& species = th.settings().species;
    // Every sub-dictionary is a band. The species are named by band 0; as
    // v1912, band j's n-th species entry gives the coefficients of band 0's
    // n-th species.
    std::vector<int> index;
    std::vector<GreyMeanSpecie> all;
    for (const std::string& key : coeffs->keys()) {
        const io::Dictionary* bd = coeffs->findDict(key);
        if (!bd) continue;
        const std::vector<double> bl = bd->get<std::vector<double>>("bandLimits");
        if (bl.size() != 2) throw std::runtime_error("wideBandAbsorptionEmissionCoeffs/" + key + ": bad bandLimits");
        lim_.push_back(bl[0]);
        lim_.push_back(bl[1]);
        EhrrBand_.push_back(bd->get<double>("EhrrCoeff"));
        totalWave_ += bl[1] - bl[0];
        const io::Dictionary* sd = bd->findDict("species");
        if (!sd) throw std::runtime_error("wideBandAbsorptionEmissionCoeffs/" + key + ": species not found");
        const bool first = index.empty() && all.empty();
        std::size_t n = 0;
        for (const std::string& sk : sd->keys()) {
            const io::Dictionary* cd = sd->findDict(sk);
            if (!cd) continue;
            const auto it = std::find(species.begin(), species.end(), sk);
            if (first) {
                if (it == species.end())
                    throw std::runtime_error("wideBandAbsorptionEmission: there is no lookup table and the specie " +
                                             sk + " is not found");
                index.push_back(static_cast<int>(it - species.begin()));
            } else if (it == species.end() ||
                       std::find(index.begin(), index.end(), static_cast<int>(it - species.begin())) == index.end()) {
                throw std::runtime_error("wideBandAbsorptionEmission: specie " + sk + " is not in all the bands");
            }
            if (n >= index.size())
                throw std::runtime_error("wideBandAbsorptionEmission: band " + key + " has more species than band 0");
            GreyMeanSpecie g;
            g.index = index[n];
            g.Tcommon = static_cast<scalar>(cd->get<double>("Tcommon"));
            g.invTemp = cd->get<bool>("invTemp") ? 1 : 0;
            for (const char* k : {"Tlow", "Thigh"}) (void)cd->get<double>(k);
            const std::vector<double> lo = cd->get<std::vector<double>>("loTcoeffs");
            const std::vector<double> hi = cd->get<std::vector<double>>("hiTcoeffs");
            if (lo.size() != 6 || hi.size() != 6)
                throw std::runtime_error("wideBandAbsorptionEmission, specie " + sk + ": 6 coefficients expected");
            for (int i = 0; i < 6; ++i) {
                g.lo[i] = static_cast<scalar>(lo[static_cast<std::size_t>(i)]);
                g.hi[i] = static_cast<scalar>(hi[static_cast<std::size_t>(i)]);
            }
            all.push_back(g);
            ++n;
        }
        if (n != index.size())
            throw std::runtime_error("wideBandAbsorptionEmission: band " + key + " lists " + std::to_string(n) +
                                     " species and band 0 " + std::to_string(index.size()));
    }
    if (lim_.empty()) throw std::runtime_error("wideBandAbsorptionEmissionCoeffs: no bands");
    gmN_ = static_cast<int>(index.size());
    gm_.assign(all);
    std::vector<scalar> W;
    for (const thermo::ThermoProperties& p : th.settings().speciesProps) W.push_back(p.W);
    W_.assign(W);
    std::vector<scalar> lim(lim_.begin(), lim_.end());
    bandLim_.assign(lim);
    planckX_.assign(std::vector<scalar>(kPlanckX, kPlanckX + kPlanckN));
    planckF_.assign(std::vector<scalar>(kPlanckF, kPlanckF + kPlanckN));
    wideBand_ = true;
    EC_ = Array<scalar>(ctx_.nCells());
}

fv::volScalarField FvDOM::absorption() const {
    fv::volScalarField a(ctx_, "a", scalar(0), "calculated");
    if (!solved_) return a;
    const label nC = ctx_.nCells();
    if (wideBand_) {
        for (std::size_t j = 0; j < aBand_.size(); ++j)
            accumulateKernel(nC, a.internal().data(), aBand_[j].data(),
                             static_cast<scalar>((lim_[2 * j + 1] - lim_[2 * j]) / totalWave_));
        a.updateGhosts();
        return a;
    }
    a.setInternal(aBand_[0].toHost());
    a.updateGhosts();
    const FvMeshView m = ctx_.mesh().view();
    for (label i = 0; i < a.nPatches(); ++i) {
        const fv::PatchField<scalar>& pf = a.patchField(i);
        if (pf.isEmpty() || pf.size() == 0) continue;
        ownerValueKernel(pf.size(), pf.start(), pf.boundaryStart(), m, a.internal().data(), a.boundary().data());
    }
    a.evaluateCoupled();
    return a;
}

void FvDOM::calculate(bool finalIter) {
    solved_ = true;
    // solidAbsorption walls: the solid's emissivity behind the wall.
    for (Wall& w : walls_) {
        if (!w.solid) continue;
        const std::string& name = ctx_.patches()[static_cast<std::size_t>(w.patch)].name;
        if (!wallEmissivity_)
            throw std::runtime_error("radiation, patch " + name +
                                     ": solidAbsorption needs the solid region behind the wall (a pyrolysis region "
                                     "coupled to the gas)");
        const std::vector<double> e = wallEmissivity_(w.patch);
        w.eFace.assign(std::vector<scalar>(e.begin(), e.end()));
    }
    if (greyMean_) {
        // absorptionEmission->correct(a, aLambda): a into band 0.
        const thermo::FluidThermo& th = thermo_;
        const label n = th.nSpecies();
        std::vector<const scalar*> Y;
        for (label i = 0; i < n; ++i) Y.push_back(th.Y(i).internal().data());
        Array<const scalar*> Yd;
        Yd.assign(Y);
        greyMeanAKernel(ctx_.nCells(), th.p().internal().data(), th.T().internal().data(), Yd.data(), W_.data(),
                        static_cast<int>(n), gm_.data(), static_cast<int>(gm_.size()), aBand_[0].data());
    }
    if (wideBand_) {
        // wideBandAbsorptionEmission::correct sets every band; then
        // updateBlackBodyEmission: each band's share of sigma T^4.
        const thermo::FluidThermo& th = thermo_;
        const label n = th.nSpecies();
        std::vector<const scalar*> Y;
        for (label i = 0; i < n; ++i) Y.push_back(th.Y(i).internal().data());
        Array<const scalar*> Yd;
        Yd.assign(Y);
        const label nC = ctx_.nCells(), nB = ctx_.nBoundaryFaces();
        for (label j = 0; j < nLambda_; ++j) {
            const std::size_t jj = static_cast<std::size_t>(j);
            greyMeanAKernel(nC, th.p().internal().data(), th.T().internal().data(), Yd.data(), W_.data(),
                            static_cast<int>(n), gm_.data() + jj * static_cast<std::size_t>(gmN_), gmN_,
                            aBand_[jj].data());
            const scalar l0 = static_cast<scalar>(lim_[2 * jj]), l1 = static_cast<scalar>(lim_[2 * jj + 1]);
            bandEmissionKernel(nC, th.T().internal().data(), l0, l1, sigma_, planckX_.data(), planckF_.data(),
                               bLambda_[jj].data());
            bandEmissionKernel(nB, th.T().boundary().data(), l0, l1, sigma_, planckX_.data(), planckF_.data(),
                               bLambdaB_[jj].data());
        }
    }
    if (beam_ && tracking_) {
        // As v1912 the sun moves when the time passes the next multiple of
        // the update interval; the rays follow it.
        const double t = ctx_.registry().time();
        const long long index = static_cast<long long>(t / interval_);
        if (index > updateIndex_) {
            log_ << "Updating Sun position...\n";
            updateIndex_ = index;
            const SunPosition sp =
                sunPositionV1912(day_ + t / 86400.0, solarHour(hour_, t), meridian_, longitude_, latitude_, up_, east_);
            sunDir_ = sp.dir;
            Edn_ = A_ / std::exp(B_ / sp.sinBeta);
            alignRays(false);
            setDirections();
        }
    }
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
            const scalar res = correctRay(i, finalIter) * static_cast<scalar>(rays_[i].g.omega / omegaMax);
            maxResidual = std::max(maxResidual, res);
            if (res < tolerance_) converged[i] = 1;
        }
    } while (maxResidual > tolerance_ && radIter < maxIter_);

    // G = sum omega I (I the sum over the bands); qr, qin, qem = sums over
    // the rays.
    const label nC = ctx_.nCells(), nB = ctx_.nBoundaryFaces();
    fillKernel(nC, G_->internal().data(), 0);
    fillKernel(nB, G_->boundary().data(), 0);
    for (scalar* q : {qr_->boundary().data(), qin_->boundary().data(), qem_->boundary().data()}) fillKernel(nB, q, 0);
    Array<scalar> Ic(nC), Ib(nB);
    for (const Ray& r : rays_) {
        const scalar om = static_cast<scalar>(r.g.omega);
        fillKernel(nC, Ic.data(), 0);
        fillKernel(nB, Ib.data(), 0);
        for (const auto& I : r.I) {
            addKernel(nC, Ic.data(), I->internal().data());
            addKernel(nB, Ib.data(), I->boundary().data());
        }
        accumulateKernel(nC, G_->internal().data(), Ic.data(), om);
        accumulateKernel(nB, G_->boundary().data(), Ib.data(), om);
        accumulateKernel(nB, qr_->boundary().data(), r.qr.data(), 1);
        accumulateKernel(nB, qin_->boundary().data(), r.qin.data(), 1);
        accumulateKernel(nB, qem_->boundary().data(), r.qem.data(), 1);
    }
    updateSources();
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

// ---------------------------------------------------------------------------
// solarLoad: direct, diffuse and ground-reflected solar flux on the walls
// (behaviour decoded by experiment against v1912; see docs/heat-transfer.md).

// Splits a polygon into triangles as v1912's face::triangles does: start at
// the vertex with the largest internal angle (the first one on a tie); a
// quad becomes (s, s+1, s+2) and (s+2, s+3, s); a larger polygon is cut from
// there towards the vertex that best bisects that angle and both parts are
// split again. For warped faces the choice decides where rays hit, so the
// arithmetic follows v1912 operation for operation.
using Pt3 = std::array<double, 3>;
Pt3 sub3(const Pt3& a, const Pt3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
double dot3(const Pt3& a, const Pt3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
Pt3 cross3(const Pt3& a, const Pt3& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
Pt3 unit3(const Pt3& a) {
    const double m = std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]) + 1e-300;
    return {a[0] / m, a[1] / m, a[2] / m};
}
void splitPolygon(const std::vector<Pt3>& pts, const std::vector<int>& f, std::vector<std::array<int, 3>>& tris) {
    const std::size_t n = f.size();
    if (n < 3) return;
    if (n == 3) {
        tris.push_back({f[0], f[1], f[2]});
        return;
    }
    const auto P = [&](std::size_t i) -> const Pt3& { return pts[static_cast<std::size_t>(f[i % n])]; };
    std::vector<Pt3> edges(n);
    for (std::size_t i = 0; i < n; ++i) edges[i] = unit3(sub3(P(i + 1), P(i)));
    // Area normal: triangles fanned around the average point.
    Pt3 c{0, 0, 0};
    for (std::size_t i = 0; i < n; ++i)
        for (int k = 0; k < 3; ++k) c[static_cast<std::size_t>(k)] += P(i)[static_cast<std::size_t>(k)];
    for (double& x : c) x /= static_cast<double>(n);
    Pt3 an{0, 0, 0};
    for (std::size_t i = 0; i < n; ++i) {
        const Pt3 a = cross3(sub3(P(i + 1), P(i)), sub3(c, P(i)));
        for (std::size_t k = 0; k < 3; ++k) an[k] += 0.5 * a[k];
    }
    constexpr double pi = 3.14159265358979323846;
    double maxAngle = -1e300;
    std::size_t s = 0;
    for (std::size_t i = 0; i < n; ++i) {
        const Pt3& l = edges[(i + n - 1) % n];
        const Pt3& r = edges[i];
        const Pt3 en = cross3(r, l);
        const double ea = std::acos(std::max(-1.0, std::min(1.0, dot3(l, r))));
        const double angle = dot3(en, an) > 0 ? pi + ea : pi - ea;
        if (angle > maxAngle) {
            maxAngle = angle;
            s = i;
        }
    }
    if (n == 4) {
        tris.push_back({f[s], f[(s + 1) % 4], f[(s + 2) % 4]});
        tris.push_back({f[(s + 2) % 4], f[(s + 3) % 4], f[s]});
        return;
    }
    const double bisect = maxAngle / 2;
    const Pt3& rightEdge = edges[s];
    std::size_t idx = (s + 2) % n, minIdx = idx;
    double minDiff = pi;
    for (std::size_t i = 0; i + 3 < n; ++i) {
        const Pt3 e = unit3(sub3(P(idx), P(s)));
        const double a = std::acos(std::max(-1.0, std::min(1.0, dot3(e, rightEdge))));
        const double d = std::fabs(a - bisect);
        if (d < minDiff) {
            minDiff = d;
            minIdx = idx;
        }
        idx = (idx + 1) % n;
    }
    const std::size_t diff = minIdx > s ? minIdx - s : minIdx + n - s;
    std::vector<int> f1, f2;
    for (std::size_t i = 0; i <= diff; ++i) f1.push_back(f[(s + i) % n]);
    for (std::size_t i = 0; i < n - diff + 1; ++i) f2.push_back(f[(minIdx + i) % n]);
    splitPolygon(pts, f1, tris);
    splitPolygon(pts, f2, tris);
}

// Bounding-volume hierarchy of triangles for the shading rays.
class TriangleBVH {
public:
    void add(const Vec3& a, const Vec3& b, const Vec3& c, label owner) {
        tris_.push_back({toD(a), toD(b), toD(c), owner});
    }
    void build() {
        order_.resize(tris_.size());
        for (std::size_t i = 0; i < order_.size(); ++i) order_[i] = i;
        nodes_.clear();
        if (!tris_.empty()) buildNode(0, order_.size());
    }
    // Whether the ray o + t*d, t >= 0, crosses a triangle not owned by self.
    bool blocked(const std::array<double, 3>& o, const std::array<double, 3>& d, label self) const {
        if (nodes_.empty()) return false;
        std::vector<std::size_t> stack{0};
        while (!stack.empty()) {
            const Node& n = nodes_[stack.back()];
            stack.pop_back();
            if (!boxHit(n, o, d)) continue;
            if (n.left == npos) {
                for (std::size_t k = n.begin; k < n.end; ++k) {
                    const Tri& t = tris_[order_[k]];
                    if (t.owner == self) continue;
                    if (triHit(t, o, d) >= 0) return true;
                }
            } else {
                stack.push_back(n.left);
                stack.push_back(n.right);
            }
        }
        return false;
    }
    // Owner of the first triangle the ray o + t*d, 0 <= t <= tmax, crosses
    // (-1: none).
    label nearest(const std::array<double, 3>& o, const std::array<double, 3>& d, double tmax) const {
        if (nodes_.empty()) return -1;
        label best = -1;
        double bt = tmax;
        std::vector<std::size_t> stack{0};
        while (!stack.empty()) {
            const Node& n = nodes_[stack.back()];
            stack.pop_back();
            if (!boxHit(n, o, d)) continue;
            if (n.left == npos) {
                for (std::size_t k = n.begin; k < n.end; ++k) {
                    const Tri& t = tris_[order_[k]];
                    const double h = triHit(t, o, d);
                    if (h >= 0 && (h < bt || (best < 0 && h <= bt))) {
                        bt = h;
                        best = t.owner;
                    }
                }
            } else {
                stack.push_back(n.left);
                stack.push_back(n.right);
            }
        }
        return best;
    }

private:
    using P = std::array<double, 3>;
    struct Tri {
        P a, b, c;
        label owner;
    };
    static constexpr std::size_t npos = static_cast<std::size_t>(-1);
    struct Node {
        P lo, hi;
        std::size_t begin = 0, end = 0, left = npos, right = npos;
    };
    static P toD(const Vec3& v) {
        return {static_cast<double>(v.x), static_cast<double>(v.y), static_cast<double>(v.z)};
    }
    std::size_t buildNode(std::size_t b, std::size_t e) {
        Node n;
        n.begin = b;
        n.end = e;
        n.lo = {1e300, 1e300, 1e300};
        n.hi = {-1e300, -1e300, -1e300};
        for (std::size_t k = b; k < e; ++k)
            for (const P* p : {&tris_[order_[k]].a, &tris_[order_[k]].b, &tris_[order_[k]].c})
                for (int i = 0; i < 3; ++i) {
                    n.lo[i] = std::min(n.lo[i], (*p)[i]);
                    n.hi[i] = std::max(n.hi[i], (*p)[i]);
                }
        const std::size_t id = nodes_.size();
        nodes_.push_back(n);
        if (e - b > 8) {
            int axis = 0;
            for (int i = 1; i < 3; ++i)
                if (n.hi[i] - n.lo[i] > n.hi[axis] - n.lo[axis]) axis = i;
            const std::size_t mid = b + (e - b) / 2;
            auto key = [&](std::size_t k) {
                const Tri& t = tris_[k];
                return t.a[axis] + t.b[axis] + t.c[axis];
            };
            std::nth_element(order_.begin() + static_cast<std::ptrdiff_t>(b),
                             order_.begin() + static_cast<std::ptrdiff_t>(mid),
                             order_.begin() + static_cast<std::ptrdiff_t>(e),
                             [&](std::size_t x, std::size_t y) { return key(x) < key(y); });
            const std::size_t l = buildNode(b, mid);
            const std::size_t r = buildNode(mid, e);
            nodes_[id].left = l;
            nodes_[id].right = r;
        }
        return id;
    }
    static bool boxHit(const Node& n, const P& o, const P& d) {
        double t0 = 0, t1 = 1e300;
        for (int i = 0; i < 3; ++i) {
            if (d[i] == 0) {
                if (o[i] < n.lo[i] || o[i] > n.hi[i]) return false;
                continue;
            }
            double a = (n.lo[i] - o[i]) / d[i], b = (n.hi[i] - o[i]) / d[i];
            if (a > b) std::swap(a, b);
            // Widen a little so that rays along a box face are kept.
            const double w = 1e-9 * (std::abs(a) + std::abs(b) + 1);
            t0 = std::max(t0, a - w);
            t1 = std::min(t1, b + w);
            if (t0 > t1) return false;
        }
        return true;
    }
    // Ray parameter of the crossing, or -1.
    static double triHit(const Tri& t, const P& o, const P& d) {
        const P e1{t.b[0] - t.a[0], t.b[1] - t.a[1], t.b[2] - t.a[2]};
        const P e2{t.c[0] - t.a[0], t.c[1] - t.a[1], t.c[2] - t.a[2]};
        const P p{d[1] * e2[2] - d[2] * e2[1], d[2] * e2[0] - d[0] * e2[2], d[0] * e2[1] - d[1] * e2[0]};
        const double det = e1[0] * p[0] + e1[1] * p[1] + e1[2] * p[2];
        if (det == 0) return -1;
        const double inv = 1.0 / det;
        const P tv{o[0] - t.a[0], o[1] - t.a[1], o[2] - t.a[2]};
        const double u = (tv[0] * p[0] + tv[1] * p[1] + tv[2] * p[2]) * inv;
        // A little tolerance so that a ray through an edge shared by two
        // triangles is not missed by both through round-off.
        constexpr double eps = 1e-9;
        if (u < -eps || u > 1 + eps) return -1;
        const P q{tv[1] * e1[2] - tv[2] * e1[1], tv[2] * e1[0] - tv[0] * e1[2], tv[0] * e1[1] - tv[1] * e1[0]};
        const double v = (d[0] * q[0] + d[1] * q[1] + d[2] * q[2]) * inv;
        if (v < -eps || u + v > 1 + eps) return -1;
        const double tt = (e2[0] * q[0] + e2[1] * q[1] + e2[2] * q[2]) * inv;
        return tt >= 0 ? tt : -1;
    }
    std::vector<Tri> tris_;
    std::vector<std::size_t> order_;
    std::vector<Node> nodes_;
};

// E.source += V*Ru (an explicit energy source per cell, W/m^3).
void addCellSource(fv::fvScalarMatrix& E, const scalar* Ru) {
    const fv::FvView v = E.context().view();
    scalar* src = E.source().data();
    parallel_for(E.context().nCells(), VELA_LAMBDA(label c) { src[c] += v.m.V[c] * Ru[c]; });
}

class SolarLoad final : public Radiation {
public:
    // embedded: the solar part of viewFactor (useSolarLoad), which takes
    // only the direct (and reflected) flux of each band.
    SolarLoad(const fv::FvContext& ctx, const io::Case& c, std::ostream& log, const io::Dictionary& dict,
              long long solverFreq, bool embedded = false, const std::string& startTime = "");

    // EEqn += Ru: the sunlight absorbed by walls whose qr is not coupled
    // (v1912 deposits it in the wall's cell).
    void addSh(fv::fvScalarMatrix& E) const override {
        if (RuDev_.size() > 0) addCellSource(E, RuDev_.data());
    }
    std::vector<io::FieldData> modelWriteData() const override {
        std::vector<io::FieldData> out;
        out.push_back(toFieldData(*qr_, dimensions(1, 0, -3)));
        for (const auto& q : qprimary_) out.push_back(toFieldData(*q, dimensions(1, 0, -3)));
        for (const auto& q : qreflective_) out.push_back(toFieldData(*q, dimensions(1, 0, -3)));
        return out;
    }
    const fv::volScalarField& qr() const override { return *qr_; }

    // For viewFactor: brings the sun up to date (when it moved) and gives
    // the direct flux of a band (qprimaryRad_<band>).
    void update() { calculate(false); }
    std::size_t nBands() const { return spectral_.size(); }
    const fv::volScalarField& primary(std::size_t band) const { return *qprimary_[band]; }
    // The reflected sunlight of a band (qreflective_<band>); null without
    // reflected rays.
    const fv::volScalarField* reflective(std::size_t band) const {
        return qreflective_.empty() ? nullptr : qreflective_[band].get();
    }

protected:
    void calculate(bool finalIter) override;

private:
    enum class Load { constant, fairWeather, theoreticalMaximum };
    struct Surface {
        label patch = -1;
        bool coupled = false;  // qr set on the wall (solidCoupled mapped walls, wallCoupled walls), else the
                               // flux heats the wall's cell (Ru)
        bool opaque = true;    // transparent patches take only diffuse light and do not shade
        std::vector<double> absorptivity;  // per band
        std::vector<double> rSpec;         // specular reflectivity per band (opaqueReflective)
    };
    void updateSun(double t);
    void shade();
    void reflect(std::vector<std::vector<scalar>>& qref) const;

    const fv::FvContext& ctx_;
    std::ostream& log_;
    std::unique_ptr<fv::volScalarField> qr_;
    std::vector<std::unique_ptr<fv::volScalarField>> qprimary_;
    std::vector<double> spectral_;
    std::vector<Surface> surfaces_;
    Load load_ = Load::constant;
    double directRad_ = 0, diffuseRad_ = 0, A_ = 0, B_ = 0, C_ = 0, Setrn_ = 0, SunPrime_ = 0, rhoGround_ = 0;
    bool zeroGridUp_ = false;  // v2412/v2606 with a given sunDirection
    double day_ = 0, hour_ = 0, meridian_ = 0, longitude_ = 0, latitude_ = 0;
    Vec3 up_, east_;
    bool tracking_ = false, wallCoupled_ = false, solidCoupled_ = true;
    double interval_ = 0;
    long long updateIndex_ = 0;
    double startTime_ = 0;  // the run time when the model was built
    SunPosition sun_;
    double Edn_ = 0;
    TriangleBVH bvh_;
    std::vector<Vec3> faceCentre_, faceNormal_;  // boundary faces
    double rayStart_ = 0;                        // shading rays start this far from the face centre
    std::vector<char> lit_;                      // boundary faces
    bool computed_ = false;
    Array<scalar> RuDev_;          // W/m^3 per cell
    std::vector<label> faceCell_;  // boundary faces
    // Reflected rays (useReflectedRays, v1912 faceReflecting): the discrete
    // reflection directions, the surface the rays hit, the faces they
    // start from and the reflected flux of each band.
    bool reflect_ = false;
    std::vector<Vec3> discDirs_;
    TriangleBVH reflBvh_;
    std::vector<label> shootFaces_;   // boundary faces
    std::vector<int> surfaceOfFace_;  // boundary faces (-1: none)
    // Decomposed runs: this processor's first boundary face in the global
    // (rank-ordered) numbering of the searches, and every processor's
    // surfaceOfFace_ in that numbering.
    label bOff_ = 0;
    std::vector<int> surfGlobal_;
    double maxBounding_ = 0;
    std::vector<std::unique_ptr<fv::volScalarField>> qreflective_;
};

SolarLoad::SolarLoad(const fv::FvContext& ctx, const io::Case& c, std::ostream& log, const io::Dictionary& dict,
                     long long solverFreq, bool embedded, const std::string& startTime)
    : Radiation(solverFreq), ctx_(ctx), log_(log) {
    if (!embedded) log_ << "Selecting radiationModel solarLoad\n";
    if (!embedded)
        for (const char* key : {"absorptionEmissionModel", "scatterModel", "sootModel"}) {
            const std::string m = dict.getOrDefault<std::string>(key, "none");
            if (m != "none")
                io::refuse("radiation", std::string(key) + " " + m + " with solarLoad (none is supported)");
        }
    const io::Dictionary* sc = dict.findDict("solarLoadCoeffs");
    if (!sc) throw std::runtime_error("radiationProperties: solarLoadCoeffs not found");
    const io::Dictionary& d = *sc;
    for (const char* key : {"absorptionEmissionModel", "scatterModel", "sootModel"}) {
        const std::string m = d.getOrDefault<std::string>(key, "none");
        if (m != "none")
            io::refuse("radiation", std::string("solarLoadCoeffs ") + key + " " + m + " (none is supported)");
    }
    reflect_ = d.getOrDefault<bool>("useReflectedRays", false);
    label nPhi = 10, nTheta = 10;
    if (const io::Dictionary* rd = d.findDict("reflecting")) {
        nPhi = rd->getOrDefault<label>("nPhi", 10);
        nTheta = rd->getOrDefault<label>("nTheta", 10);
    } else if (reflect_) {
        throw std::runtime_error("solarLoadCoeffs: useReflectedRays needs a reflecting dictionary");
    }
    spectral_ = d.get<std::vector<double>>("spectralDistribution");
    if (spectral_.empty()) throw std::runtime_error("solarLoadCoeffs: empty spectralDistribution");
    double sum = 0;
    for (double v : spectral_) sum += v;
    for (double& v : spectral_) v /= sum;
    // Sun position.
    const std::string dirModel = v1912SunModelName(d.get<std::string>("sunDirectionModel"));
    meridian_ = d.get<double>("localStandardMeridian");
    day_ = d.get<double>("startDay");
    hour_ = d.get<double>("startTime");
    longitude_ = d.get<double>("longitude");
    latitude_ = d.get<double>("latitude");
    up_ = d.get<Vec3>("gridUp");
    east_ = d.get<Vec3>("gridEast");
    startTime_ = ctx.registry().time();
    if (dirModel == "sunDirConstant") {
        tracking_ = false;
    } else if (dirModel == "sunDirTracking") {
        tracking_ = true;
        interval_ = d.get<double>("sunTrackingUpdateInterval");
        // As v1912: the sun is tracked in transient runs only.
        const io::Dictionary* ddt = c.fvSchemes().findDict("ddtSchemes");
        if (ddt && ddt->found("default") && !ddt->lookupStream("default").empty() &&
            ddt->lookupStream("default").front().type == io::Token::Type::Word &&
            ddt->lookupStream("default").front().text == "steadyState")
            throw std::runtime_error("solarLoadCoeffs: sunDirTracking needs a transient case (ddtSchemes steadyState)");
    } else {
        io::refuse("radiation", "solarLoadCoeffs sunDirectionModel " + dirModel +
                                    " (sunDirConstant and sunDirTracking are supported)");
    }
    sun_ = sunPosition(day_, hour_, meridian_, longitude_, latitude_, up_, east_);
    if (!tracking_) {
        const Vec3 sd = d.get<Vec3>("sunDirection");
        sun_.dir = sd / mag(sd);
        // From v2212 (sky and ground terms in solarCalculator) OpenFOAM sets
        // the solarCalculator's gridUp only where it computes the sun
        // direction, so a given sunDirection leaves it zero: the sky and
        // ground terms then treat every face as a vertical wall (until
        // v2206 solarLoad keeps its own gridUp).
        zeroGridUp_ = io::esiSince(2212);
    }
    // Sun load.
    const std::string lm = v1912SunModelName(d.get<std::string>("sunLoadModel"), true);
    if (lm == "sunLoadConstant") {
        load_ = Load::constant;
        directRad_ = d.get<double>("directSolarRad");
        diffuseRad_ = d.get<double>("diffuseSolarRad");
    } else if (lm == "sunLoadFairWeatherConditions") {
        load_ = Load::fairWeather;
        if (d.found("beta")) io::refuse("radiation", "solarLoadCoeffs beta (the altitude comes from the calendar)");
        A_ = d.get<double>("A");
        B_ = d.get<double>("B");
        C_ = d.get<double>("C");
        rhoGround_ = d.get<double>("groundReflectivity");
    } else if (lm == "sunLoadTheoreticalMaximum") {
        load_ = Load::theoreticalMaximum;
        Setrn_ = d.get<double>("Setrn");
        SunPrime_ = d.get<double>("SunPrime");
        C_ = d.get<double>("C");
        rhoGround_ = d.get<double>("groundReflectivity");
    } else {
        io::refuse("radiation", "solarLoadCoeffs sunLoadModel " + lm +
                                    " (sunLoadConstant, sunLoadFairWeatherConditions and "
                                    "sunLoadTheoreticalMaximum are supported)");
    }
    wallCoupled_ = d.getOrDefault<bool>("wallCoupled", false);
    solidCoupled_ = d.getOrDefault<bool>("solidCoupled", true);
    for (const char* k : {"directSolarRad", "diffuseSolarRad", "A", "B", "C", "groundReflectivity", "Setrn", "SunPrime",
                          "sunDirection", "sunTrackingUpdateInterval"})
        if (const io::Entry* e = d.findEntry(k)) e->markUsed();

    // Surfaces: constant/boundaryRadiationProperties.
    const std::string brp = c.constantDir() + "/boundaryRadiationProperties";
    if (!io::fileExists(brp)) throw std::runtime_error("solarLoad needs " + brp);
    static thread_local std::vector<std::unique_ptr<io::Dictionary>> keep;  // the notices watch the dictionary
    keep.push_back(std::make_unique<io::Dictionary>(io::readDictionary(brp, c.parseOptions())));
    const io::Dictionary& bdict = *keep.back();
    const auto& patches = ctx.patches();
    const std::size_t nB = static_cast<std::size_t>(ctx.nBoundaryFaces());
    const label nInt = ctx.nInternalFaces();
    // Decomposed runs: this processor's mesh. Shading and reflected rays
    // search the opaque faces of every processor (v2412: a distributed
    // triangle surface), so the triangles and face data are gathered below
    // and boundary faces carry global ids (rank order) in the searches.
    const bool par = parallel::active();
    const PolyMesh pm = io::readPolyMesh(par ? c.meshDir() : c.constantDir() + "/polyMesh", nullptr, false);
    if (par) {
        const std::vector<long long> nBs = parallel::allGather(static_cast<long long>(nB));
        for (int r = 0; r < parallel::myRank(); ++r) bOff_ += static_cast<label>(nBs[static_cast<std::size_t>(r)]);
    }
    struct TriRec {
        Vec3 a, b, c;
        label owner;
        int reflecting;
    };
    std::vector<TriRec> triRecs;
    const label pmInt = pm.nInternalFaces();
    const auto& Cf = ctx.mesh().hostGeometry().faceCentres;
    const auto& Sf = ctx.mesh().hostGeometry().faceAreas;
    faceCentre_.assign(nB, Vec3{});
    faceNormal_.assign(nB, Vec3{});
    faceCell_.assign(nB, -1);
    surfaceOfFace_.assign(nB, -1);
    for (std::size_t i = 0; i < patches.size(); ++i) {
        const Patch& p = patches[i];
        if (p.type == "empty" || fv::isConstraintPatchType(p.type) || ctx.mesh().coupledPatch(static_cast<label>(i)))
            continue;
        const io::Dictionary* pd = io::findPatchEntry(bdict, c.meshExtras().patches[i]);
        if (!pd) throw std::runtime_error(brp + ": no entry for patch " + p.name + " (solarLoad needs every patch)");
        const std::string type = pd->getOrDefault<std::string>("type", "lookup");
        const io::Dictionary* wm = pd->findDict("wallAbsorptionEmissionModel");
        if (wm)
            for (const io::Entry* x : wm->entries()) x->markUsed();
        if (type != "opaqueDiffusive" && type != "opaqueReflective" && type != "transparent")
            io::refuse("radiation", brp + ", patch " + p.name + ": type " + type +
                                        " with solarLoad (transparent, opaqueDiffusive and opaqueReflective are "
                                        "supported)");
        const double fd = type == "opaqueReflective" ? pd->getOrDefault<double>("fd", 1.0) : 1.0;
        const std::string wt = wm ? wm->getOrDefault<std::string>("type", "") : "";
        if (wt != "multiBandAbsorption")
            io::refuse("radiation", brp + ", patch " + p.name + ": wallAbsorptionEmissionModel " + wt +
                                        " with solarLoad (multiBandAbsorption is supported)");
        Surface s;
        s.patch = static_cast<label>(i);
        const bool mapped = p.type == "mappedWall" || p.type == "mappedPatch";
        s.coupled = (mapped && solidCoupled_) || ((p.type == "wall" || p.type == "mappedWall") && wallCoupled_);
        s.opaque = type != "transparent";
        s.absorptivity = wm->get<std::vector<double>>("absorptivity");
        if (s.absorptivity.size() != spectral_.size())
            throw std::runtime_error(brp + ", patch " + p.name + ": " + std::to_string(s.absorptivity.size()) +
                                     " absorptivities for " + std::to_string(spectral_.size()) + " bands");
        for (double a : s.absorptivity) s.rSpec.push_back(type == "opaqueReflective" ? (1.0 - fd) * (1.0 - a) : 0.0);
        // As v1912 (band 0's properties): reflected rays start from the
        // absorbing faces that do not reflect specularly, and hit the
        // patches that reflect or absorb.
        const bool shoots = s.opaque && s.rSpec[0] == 0 && s.absorptivity[0] > 0;
        const bool reflecting = s.opaque && (s.rSpec[0] > 0 || s.absorptivity[0] > 0);
        surfaces_.push_back(std::move(s));
        // Shading surface: the opaque patches' faces, split into triangles.
        const Patch& pp = pm.patches[i];
        std::vector<std::array<int, 3>> tris;
        for (label k = 0; k < p.size; ++k) {
            const std::size_t b = static_cast<std::size_t>(p.start - nInt + k);
            const std::size_t f = static_cast<std::size_t>(p.start + k);
            faceCentre_[b] = Cf[f];
            faceNormal_[b] = Sf[f] / mag(Sf[f]);
            const label pf = pp.start + k;
            faceCell_[b] = pm.owner[static_cast<std::size_t>(pf)];
            surfaceOfFace_[b] = static_cast<int>(surfaces_.size() - 1);
            if (shoots) shootFaces_.push_back(static_cast<label>(b));
            if (type == "transparent") continue;
            const label nv = pm.faceSize(pf);
            const label* v = pm.face(pf);
            const auto pt = [&](label j) { return pm.points[static_cast<std::size_t>(v[j % nv])]; };
            const auto add = [&](const Vec3& x, const Vec3& y, const Vec3& z) {
                triRecs.push_back({x, y, z, static_cast<label>(b) + bOff_, reflecting ? 1 : 0});
            };
            // Split into triangles as v1912 (largest internal angle first),
            // which decides shadows and reflections on warped faces.
            std::vector<Pt3> fp(static_cast<std::size_t>(nv));
            std::vector<int> fi(static_cast<std::size_t>(nv));
            for (label j = 0; j < nv; ++j) {
                const Vec3 q = pt(j);
                fp[static_cast<std::size_t>(j)] = {static_cast<double>(q.x), static_cast<double>(q.y),
                                                   static_cast<double>(q.z)};
                fi[static_cast<std::size_t>(j)] = static_cast<int>(j);
            }
            tris.clear();
            splitPolygon(fp, fi, tris);
            for (const auto& tr : tris) add(pt(tr[0]), pt(tr[1]), pt(tr[2]));
        }
    }
    // v2212 and later: a faceZone with an entry of its own (no patch of
    // that name) in boundaryRadiationProperties takes part in the shading
    // (faceShading with boundaryRadiationProperties::faceZoneIds): its
    // opaque faces (transmissivity 0) block the direct beam. Its faces
    // receive no flux (only patch faces do).
    if (io::esiSince(2212)) {
        std::vector<char> opaquePatchFace(nB, 0);
        for (std::size_t b = 0; b < nB; ++b)
            opaquePatchFace[b] =
                surfaceOfFace_[b] >= 0 && surfaces_[static_cast<std::size_t>(surfaceOfFace_[b])].opaque;
        for (const io::Zone& z : c.meshExtras().faceZones) {
            const io::Entry* e = bdict.findEntry(z.name, false, false, false);
            if (!e || !e->isDict()) continue;
            bool patchName = false;
            for (const auto& pi : c.meshExtras().patches) patchName = patchName || pi.name == z.name;
            if (patchName) continue;
            const io::Dictionary& zd = e->dict();
            const std::string type = zd.get<std::string>("type");
            if (type != "opaqueDiffusive" && type != "opaqueReflective" && type != "transparent")
                io::refuse("radiation", brp + ", faceZone " + z.name + ": type " + type +
                                            " with solarLoad (transparent, opaqueDiffusive and opaqueReflective are "
                                            "supported)");
            for (const io::Entry* x : zd.entries()) {
                x->markUsed();
                if (x->isDict())
                    for (const io::Entry* y : x->dict().entries()) y->markUsed();
            }
            if (type == "transparent") continue;
            if (reflect_)
                io::refuse("radiation", brp + ", faceZone " + z.name + ": shading faceZones with reflected rays");
            for (const label pf : z.labels) {
                if (pf >= pmInt) {
                    const std::size_t b = static_cast<std::size_t>(pf - pmInt);
                    if (b < nB && opaquePatchFace[b]) continue;  // already a shading face
                    io::refuse("radiation", brp + ", faceZone " + z.name +
                                                ": a shading faceZone face on a transparent or non-radiating patch");
                }
                const label nv = pm.faceSize(pf);
                const label* v = pm.face(pf);
                const auto pt = [&](label j) { return pm.points[static_cast<std::size_t>(v[j % nv])]; };
                std::vector<Pt3> fp(static_cast<std::size_t>(nv));
                std::vector<int> fi(static_cast<std::size_t>(nv));
                for (label j = 0; j < nv; ++j) {
                    const Vec3 q = pt(j);
                    fp[static_cast<std::size_t>(j)] = {static_cast<double>(q.x), static_cast<double>(q.y),
                                                       static_cast<double>(q.z)};
                    fi[static_cast<std::size_t>(j)] = static_cast<int>(j);
                }
                std::vector<std::array<int, 3>> tris;
                splitPolygon(fp, fi, tris);
                for (const auto& tr : tris) triRecs.push_back({pt(tr[0]), pt(tr[1]), pt(tr[2]), label(-1), 0});
            }
        }
    }
    (void)pmInt;
    if (par) {
        triRecs = parallel::allGathervOf(triRecs);
        surfGlobal_ = parallel::allGathervOf(surfaceOfFace_);
    }
    for (const TriRec& t : triRecs) {
        bvh_.add(t.a, t.b, t.c, t.owner);
        if (t.reflecting) reflBvh_.add(t.a, t.b, t.c, t.owner);
    }
    bvh_.build();
    if (reflect_) reflBvh_.build();
    {
        // The whole mesh's bounding box (v2412 polyMesh::bounds is reduced).
        const scalar big = std::numeric_limits<scalar>::max();
        Vec3 lo{big, big, big}, hi{-big, -big, -big};
        for (const Vec3& x : pm.points) {
            lo = Vec3{std::min(lo.x, x.x), std::min(lo.y, x.y), std::min(lo.z, x.z)};
            hi = Vec3{std::max(hi.x, x.x), std::max(hi.y, x.y), std::max(hi.z, x.z)};
        }
        if (par) {
            lo = Vec3{parallel::min(lo.x), parallel::min(lo.y), parallel::min(lo.z)};
            hi = Vec3{parallel::max(hi.x), parallel::max(hi.y), parallel::max(hi.z)};
        }
        rayStart_ = 0.005 * static_cast<double>(mag(hi - lo));
        maxBounding_ = 5.0 * static_cast<double>(mag(hi - lo));
    }
    lit_.assign(nB, 0);
    if (reflect_) {
        // Discrete reflection directions (global axes), as v1912: 4 nPhi
        // azimuths times nTheta polar angles (2D meshes: 4 nPhi in the
        // plane).
        bool twoD = false;
        for (const Patch& p : patches) {
            if (p.type == "wedge") io::refuse("radiation", "solarLoad reflected rays on a wedge mesh");
            if (p.type == "empty" && p.size > 0) twoD = true;
        }
        if (par) twoD = parallel::any(twoD);
        const double pi = 3.14159265358979323846;
        const double dPhi = pi / (2.0 * static_cast<double>(nPhi)), dTheta = pi / static_cast<double>(nTheta);
        for (label n = 1; n <= (twoD ? 1 : nTheta); ++n)
            for (label m = 1; m <= 4 * nPhi; ++m) {
                const double th = twoD ? pi / 2 : (2.0 * static_cast<double>(n) - 1.0) * dTheta / 2.0;
                const double ph = (2.0 * static_cast<double>(m) - 1.0) * dPhi / 2.0;
                discDirs_.push_back(Vec3{static_cast<scalar>(std::sin(th) * std::sin(ph)),
                                         static_cast<scalar>(std::sin(th) * std::cos(ph)),
                                         static_cast<scalar>(std::cos(th))});
            }
        for (std::size_t b = 0; b < spectral_.size(); ++b)
            qreflective_.push_back(
                std::make_unique<fv::volScalarField>(ctx, "qreflective_" + std::to_string(b), scalar(0), "calculated"));
    }

    // qr is READ_IF_PRESENT in every version: a restart's walls (external
    // and coupled temperature conditions with qr) see the written flux on
    // the first step, before the load is calculated again.
    qr_ = startQr(ctx, c, startTime, !embedded && !startTime.empty(), true);
    for (std::size_t b = 0; b < spectral_.size(); ++b)
        qprimary_.push_back(
            std::make_unique<fv::volScalarField>(ctx, "qprimaryRad_" + std::to_string(b), scalar(0), "calculated"));
}

void SolarLoad::shade() {
    const std::array<double, 3> back{-static_cast<double>(sun_.dir.x), -static_cast<double>(sun_.dir.y),
                                     -static_cast<double>(sun_.dir.z)};
    long long potential = 0;
    std::fill(lit_.begin(), lit_.end(), 0);
    const auto& patches = ctx_.patches();
    const label nInt = ctx_.nInternalFaces();
    for (const Surface& s : surfaces_) {
        if (!s.opaque) continue;
        const Patch& p = patches[static_cast<std::size_t>(s.patch)];
        for (label k = 0; k < p.size; ++k) {
            const std::size_t b = static_cast<std::size_t>(p.start - nInt + k);
            const Vec3& n = faceNormal_[b];
            if (static_cast<double>(dot(sun_.dir, n)) <= 0) continue;
            ++potential;
            const Vec3& c = faceCentre_[b];
            // As v1912 the ray towards the sun starts a little way off the
            // face (half a percent of the mesh's bounding-box diagonal) and
            // any opaque face it crosses shades this one.
            const std::array<double, 3> o{static_cast<double>(c.x) + rayStart_ * back[0],
                                          static_cast<double>(c.y) + rayStart_ * back[1],
                                          static_cast<double>(c.z) + rayStart_ * back[2]};
            if (!bvh_.blocked(o, back, static_cast<label>(b) + bOff_)) lit_[b] = 1;
        }
    }
    if (parallel::active()) potential = parallel::sum(potential);
    log_ << "Number of 'potential' direct hits : " << potential << "\n";
}

// Specularly reflected sunlight (v1912 faceReflecting): each directly lit
// specular face reflects the sun into its nearest discrete direction; rays
// from the absorbing faces, back along each such direction, that first hit
// a face reflecting into that direction carry |qPrim| r a (dir . n).
void SolarLoad::reflect(std::vector<std::vector<scalar>>& qref) const {
    const std::size_t nB = lit_.size(), nb = spectral_.size();
    const Vec3 d = sun_.dir;
    std::vector<int> faceDir(nB, -1);
    std::vector<char> used(discDirs_.size(), 0);
    const auto& patches = ctx_.patches();
    const label nInt = ctx_.nInternalFaces();
    for (const Surface& s : surfaces_) {
        if (!(s.rSpec[0] > 0)) continue;
        const Patch& p = patches[static_cast<std::size_t>(s.patch)];
        for (label k = 0; k < p.size; ++k) {
            const std::size_t b = static_cast<std::size_t>(p.start - nInt + k);
            if (!lit_[b]) continue;
            const Vec3& n = faceNormal_[b];
            const Vec3 r = d + scalar(2) * dot(-d, n) * n;
            double dev = -1e300;
            int idx = -1;
            for (std::size_t i = 0; i < discDirs_.size(); ++i) {
                const double c = static_cast<double>(dot(r, discDirs_[i]));
                if (dev < c) {
                    dev = c;
                    idx = static_cast<int>(i);
                }
            }
            faceDir[b] = idx;
            if (idx >= 0) used[static_cast<std::size_t>(idx)] = 1;
        }
    }
    // Decomposed runs: the rays hit faces of any processor (global ids).
    std::vector<int> faceDirAll;
    if (parallel::active()) {
        faceDirAll = parallel::allGathervOf(faceDir);
        for (int i : faceDirAll)
            if (i >= 0) used[static_cast<std::size_t>(i)] = 1;
    }
    const std::vector<int>& dirOf = parallel::active() ? faceDirAll : faceDir;
    const std::vector<int>& surfOf = parallel::active() ? surfGlobal_ : surfaceOfFace_;
    for (label b : shootFaces_) {
        const std::size_t bb = static_cast<std::size_t>(b);
        const Surface& s = surfaces_[static_cast<std::size_t>(surfaceOfFace_[bb])];
        const Vec3& fc = faceCentre_[bb];
        const Vec3& nf = faceNormal_[bb];
        for (std::size_t i = 0; i < discDirs_.size(); ++i) {
            if (!used[i]) continue;
            const Vec3& dir = discDirs_[i];
            const double cosIn = static_cast<double>(dot(nf, dir));
            if (!(cosIn > 0)) continue;
            const std::array<double, 3> back{-static_cast<double>(dir.x), -static_cast<double>(dir.y),
                                             -static_cast<double>(dir.z)};
            const std::array<double, 3> o{static_cast<double>(fc.x) + 0.001 * back[0],
                                          static_cast<double>(fc.y) + 0.001 * back[1],
                                          static_cast<double>(fc.z) + 0.001 * back[2]};
            const label h = reflBvh_.nearest(o, back, maxBounding_ - 0.001);
            if (h < 0 || dirOf[static_cast<std::size_t>(h)] != static_cast<int>(i)) continue;
            const Surface& hs = surfaces_[static_cast<std::size_t>(surfOf[static_cast<std::size_t>(h)])];
            for (std::size_t j = 0; j < nb; ++j)
                qref[j][bb] += static_cast<scalar>(Edn_ * hs.rSpec[j] * spectral_[j] * s.absorptivity[j] * cosIn);
        }
    }
}

void SolarLoad::updateSun(double t) {
    // The calendar clock advances with the simulated time.
    const SunPosition sp =
        sunPosition(day_ + t / 86400.0, solarHour(hour_, t), meridian_, longitude_, latitude_, up_, east_);
    if (tracking_) sun_ = sp;
    switch (load_) {
        case Load::constant:
            Edn_ = directRad_;
            break;
        case Load::fairWeather:
            Edn_ = A_ / std::exp(B_ / sp.sinBeta);
            break;
        case Load::theoreticalMaximum:
            Edn_ = Setrn_ * SunPrime_;
            break;
    }
    if (!tracking_) sun_.sinBeta = sp.sinBeta;
}

void SolarLoad::calculate(bool /*finalIter*/) {
    const double t = ctx_.registry().time();
    // As v1912 the sun moves when the time passes the next multiple of the
    // update interval.
    const long long index = tracking_ ? static_cast<long long>(t / interval_) : 0;
    if (!computed_ && !(tracking_ && index > updateIndex_)) {
        // OpenFOAM places the sun when the model is built, at the start
        // time, and moves it at the first update past a multiple of the
        // interval, which in a run from a later time is the first step. A
        // fixed sun direction takes the calendar at time 0
        // (calculateBetaTheta's runTime is the time only when tracking):
        // the fair-weather irradiance does not depend on the start time.
        updateSun(tracking_ ? startTime_ : 0.0);
        shade();
    } else if (tracking_ && index > updateIndex_) {
        log_ << "Updating Sun position...\n";
        updateIndex_ = index;
        updateSun(t);
        shade();
    } else {
        return;  // the solar flux does not depend on the flow
    }
    computed_ = true;
    const std::size_t nB = static_cast<std::size_t>(ctx_.nBoundaryFaces());
    const std::size_t nb = spectral_.size();
    std::vector<scalar> qr(nB, scalar(0));
    std::vector<std::vector<scalar>> qp(nb, std::vector<scalar>(nB, scalar(0)));
    const auto& patches = ctx_.patches();
    const label nInt = ctx_.nInternalFaces();
    const Vec3 up = zeroGridUp_ ? Vec3(0, 0, 0) : up_ / mag(up_);
    // v1912 leaves the sun altitude at zero for a fixed sun direction under
    // the theoretical-maximum load (it is set only by sun tracking or the
    // fair-weather load), which drops the direct part of the ground term.
    const double sinB = load_ == Load::theoreticalMaximum && !tracking_ ? 0.0 : sun_.sinBeta;
    const auto& Vc = ctx_.mesh().hostGeometry().cellVolumes;
    const auto& Sf = ctx_.mesh().hostGeometry().faceAreas;
    std::vector<double> Ru(Vc.size(), 0.0);
    const Vec3 qPrim = scalar(Edn_) * sun_.dir;
    // v2606 subtracts the direct beam (qprimaryRad and the cell source)
    // where earlier versions add it.
    const double primSign = io::esiVersion() >= 2606 ? -1.0 : 1.0;
    // As v1912: the direct beam of every band on every lit face first, then
    // the diffuse sky and ground light.
    for (std::size_t j = 0; j < nb; ++j)
        for (const Surface& s : surfaces_) {
            if (s.coupled) continue;
            const Patch& p = patches[static_cast<std::size_t>(s.patch)];
            for (label k = 0; k < p.size; ++k) {
                const std::size_t b = static_cast<std::size_t>(p.start - nInt + k);
                if (!lit_[b]) continue;
                const std::size_t f = static_cast<std::size_t>(p.start + k);
                const std::size_t c = static_cast<std::size_t>(faceCell_[b]);
                Ru[c] += primSign * static_cast<double>(dot(qPrim, Sf[f])) * spectral_[j] * s.absorptivity[j] / Vc[c];
            }
        }
    for (const Surface& s : surfaces_) {
        const Patch& p = patches[static_cast<std::size_t>(s.patch)];
        double weight = 0;  // sum over bands of spectral fraction x absorptivity
        for (std::size_t j = 0; j < nb; ++j) weight += spectral_[j] * s.absorptivity[j];
        for (label k = 0; k < p.size; ++k) {
            const std::size_t b = static_cast<std::size_t>(p.start - nInt + k);
            const Vec3& n = faceNormal_[b];
            const double cosTheta = static_cast<double>(dot(sun_.dir, n));
            double q = 0;
            if (lit_[b]) {
                for (std::size_t j = 0; j < nb; ++j) {
                    const double v = primSign * Edn_ * cosTheta * spectral_[j] * s.absorptivity[j];
                    qp[j][b] = static_cast<scalar>(v);
                    q += v;
                }
            }
            // Diffuse sky and ground-reflected radiation.
            double diffuse = 0;
            if (load_ == Load::constant) {
                diffuse = diffuseRad_;
            } else {
                const double cosEps = -static_cast<double>(dot(n, up));
                const double Edh = C_ * Edn_;
                if (cosEps == 0) {
                    const double c = -cosTheta;
                    const double Y = c > -0.2 ? 0.55 + 0.437 * c + 0.313 * c * c : 0.45;
                    diffuse = Edh * Y;
                } else {
                    diffuse = Edh * (1.0 + cosEps) / 2.0;
                }
                diffuse += rhoGround_ * (Edn_ * sinB + Edh) * (1.0 - cosEps) / 2.0;
            }
            q += diffuse * weight;
            if (s.coupled) {
                qr[b] = static_cast<scalar>(q);
            } else {
                const std::size_t f = static_cast<std::size_t>(p.start + k);
                const std::size_t c = static_cast<std::size_t>(faceCell_[b]);
                const double area = static_cast<double>(mag(Sf[f]));
                for (std::size_t j = 0; j < nb; ++j) Ru[c] += diffuse * spectral_[j] * s.absorptivity[j] * area / Vc[c];
            }
        }
    }
    if (reflect_) {
        std::vector<std::vector<scalar>> qref(nb, std::vector<scalar>(nB, scalar(0)));
        reflect(qref);
        for (const Surface& s : surfaces_) {
            const Patch& p = patches[static_cast<std::size_t>(s.patch)];
            for (label k = 0; k < p.size; ++k) {
                const std::size_t b = static_cast<std::size_t>(p.start - nInt + k);
                const std::size_t f = static_cast<std::size_t>(p.start + k);
                const std::size_t c = static_cast<std::size_t>(faceCell_[b]);
                for (std::size_t j = 0; j < nb; ++j) {
                    if (s.coupled)
                        qr[b] += qref[j][b];
                    else
                        Ru[c] += static_cast<double>(qref[j][b]) * static_cast<double>(mag(Sf[f])) / Vc[c];
                }
            }
        }
        for (std::size_t j = 0; j < nb; ++j) qreflective_[j]->boundary().assign(qref[j]);
    }
    qr_->boundary().assign(qr);
    for (std::size_t j = 0; j < nb; ++j) qprimary_[j]->boundary().assign(qp[j]);
    RuDev_.assign(std::vector<scalar>(Ru.begin(), Ru.end()));
}

class ViewFactor final : public Radiation {
public:
    ViewFactor(const fv::FvContext& ctx, const io::Case& c, const std::string& startTime, thermo::FluidThermo& thermo,
               std::ostream& log, const io::Dictionary& dict, long long solverFreq);

    // The surface exchange adds no source to the gas (nor does the embedded
    // solar load: v1912 drops its cell source under viewFactor).
    void addSh(fv::fvScalarMatrix& /*E*/) const override {}
    std::vector<io::FieldData> modelWriteData() const override {
        std::vector<io::FieldData> out{toFieldData(*qr_, qrData_)};
        if (solar_) {
            std::vector<io::FieldData> s = solar_->writeData();
            for (std::size_t i = 1; i < s.size(); ++i) out.push_back(std::move(s[i]));  // not the solar qr
        }
        return out;
    }
    const fv::volScalarField& qr() const override { return *qr_; }

protected:
    void calculate(bool finalIter) override;

private:
    struct Wall {
        label patch = -1, bstart = 0, size = 0;
        std::vector<label> coarse;  // coarse face of each face
    };
    struct LU {
        std::vector<double> a;
        std::vector<std::size_t> piv;
    };
    LU factorise(const std::vector<double>& eps) const;
    void solve(const LU& lu, std::vector<double>& b) const;

    thermo::FluidThermo& thermo_;
    scalar sigma_ = 0;
    io::FieldData qrData_;
    std::unique_ptr<fv::volScalarField> qr_;
    std::vector<Wall> walls_;
    label n_ = 0;  // coarse faces (this processor's)
    // Decomposed runs: all processors' coarse faces, numbered in rank order
    // (OpenFOAM's globalIndex, as globalFaceFaces): this processor's are
    // off_ .. off_ + n_ - 1 of ng_. The radiosity system is the global one,
    // assembled and solved on every processor (OpenFOAM: on the master).
    label off_ = 0, ng_ = 0;
    std::size_t nBands_ = 1;
    std::vector<double> area_;      // per coarse face
    std::vector<double> F_;         // dense view factors (smoothed), row major
    std::vector<LU> lu_;            // radiosity matrix factors: one (band 0's) with constantEmissivity, else per band
    std::vector<double> faceArea_;  // per boundary face of the walls
    std::vector<double> qro_;       // external flux per boundary face of the walls
    std::unique_ptr<SolarLoad> solar_;
};

ViewFactor::ViewFactor(const fv::FvContext& ctx, const io::Case& c, const std::string& startTime,
                       thermo::FluidThermo& thermo, std::ostream& log, const io::Dictionary& dict, long long solverFreq)
    : Radiation(solverFreq), thermo_(thermo) {
    sigma_ = static_cast<scalar>(stefanBoltzmann());
    log << "Selecting radiationModel viewFactor\n";
    for (const char* key : {"absorptionEmissionModel", "scatterModel", "sootModel"}) {
        const std::string m = dict.getOrDefault<std::string>(key, "none");
        if (m != "none") io::refuse("radiation", std::string(key) + " " + m + " with viewFactor (none is supported)");
    }
    bool smoothing = false, constantEmissivity = false, useSolarLoad = false;
    if (const io::Dictionary* vc = dict.findDict("viewFactorCoeffs")) {
        smoothing = vc->getOrDefault<bool>("smoothing", false);
        constantEmissivity = vc->getOrDefault<bool>("constantEmissivity", false);
        const std::int64_t nb = vc->getOrDefault<std::int64_t>("nBands", 1);
        if (nb < 1) throw std::runtime_error("viewFactorCoeffs: nBands must be at least 1");
        nBands_ = static_cast<std::size_t>(nb);
        useSolarLoad = vc->getOrDefault<bool>("useSolarLoad", false);
    }
    if (useSolarLoad) {
        solar_ = std::make_unique<SolarLoad>(ctx, c, log, dict, 1, true);
        if (solar_->nBands() != nBands_)
            throw std::runtime_error("radiationProperties: the solar load has " + std::to_string(solar_->nBands()) +
                                     " bands (spectralDistribution) and viewFactor " + std::to_string(nBands_) +
                                     " (nBands)");
        log << "Creating Solar Load Model \n";
    }

    qrData_ = c.readField("qr", startTime);
    qr_ = std::make_unique<fv::volScalarField>(makeVolField<scalar>(ctx, qrData_));

    // Agglomeration: finalAgglom holds, per patch, the coarse face of
    // each face (empty for patches without radiation); coarse faces are
    // numbered patch by patch.
    const std::string dir = c.constantDir();
    // The agglomeration and view-factor files of this processor's faces
    // (decomposed: processor<N>/constant/<region>, from faceAgglomerate and
    // viewFactorsGen run with -parallel).
    const std::string fdir =
        parallel::active() ? c.dataDir() + "/constant" + (c.region().empty() ? "" : "/" + c.region()) : dir;
    // From v2212 it runs without one (viewFactorsGen does not agglomerate):
    // every face is then its own coarse face.
    std::vector<std::vector<double>> agg;
    if (!io::fileExists(fdir + "/finalAgglom") && io::esiSince(2212)) {
        for (const auto& p : ctx.patches()) {
            std::vector<double> id(static_cast<std::size_t>(p.size));
            for (std::size_t k = 0; k < id.size(); ++k) id[k] = static_cast<double>(k);
            agg.push_back(std::move(id));
        }
    } else {
        agg = readListList(fdir + "/finalAgglom");
    }
    const auto& patches = ctx.patches();
    const label nInt = ctx.nInternalFaces();
    const auto& Sf = ctx.mesh().hostGeometry().faceAreas;
    const std::string brp = dir + "/boundaryRadiationProperties";
    io::Dictionary bdict;
    const bool haveBrp = io::fileExists(brp);
    if (haveBrp) bdict = io::readDictionary(brp, c.parseOptions());
    std::vector<std::vector<double>> epsArea(nBands_);
    for (label i = 0; i < qr_->nPatches(); ++i) {
        const std::string& pname = patches[static_cast<std::size_t>(i)].name;
        const std::string t = qr_->patchField(i).type();
        // As v1912 the radiating walls are the patches in group
        // viewFactorWall (viewFactorsGen's view factors cover only those).
        const auto& groups = c.meshExtras().patches[static_cast<std::size_t>(i)].groups;
        if (std::find(groups.begin(), groups.end(), "viewFactorWall") == groups.end()) continue;
        if (t != "greyDiffusiveRadiationViewFactor")
            throw std::runtime_error("qr, patch " + pname +
                                     ": the patch is in group viewFactorWall but its qr "
                                     "condition is " +
                                     t + " (greyDiffusiveRadiationViewFactor expected)");
        const bool radiating = static_cast<std::size_t>(i) < agg.size() && !agg[static_cast<std::size_t>(i)].empty();
        if (!radiating && patches[static_cast<std::size_t>(i)].size > 0)
            throw std::runtime_error("qr, patch " + pname +
                                     ": viewFactorWall patch without agglomeration (run faceAgglomerate and "
                                     "viewFactorsGen)");
        const io::Dictionary& qd = qrData_.patches[static_cast<std::size_t>(i)].dict;
        for (const char* k : {"emissivityMode", "emissivity"})
            if (const io::Entry* e = qd.findEntry(k)) e->markUsed();
        const std::size_t psize = static_cast<std::size_t>(patches[static_cast<std::size_t>(i)].size);
        std::vector<double> qro(psize, 0.0);
        if (qd.found("qro")) qro = io::readPatchEntry(qd, "qro", 1, psize);
        qro_.insert(qro_.end(), qro.begin(), qro.end());
        Wall w;
        w.patch = i;
        w.size = patches[static_cast<std::size_t>(i)].size;
        w.bstart = patches[static_cast<std::size_t>(i)].start - nInt;
        const std::vector<double>& a = agg[static_cast<std::size_t>(i)];
        if (static_cast<label>(a.size()) != w.size)
            throw std::runtime_error(fdir + "/finalAgglom: patch " + pname + " has " + std::to_string(a.size()) +
                                     " entries for " + std::to_string(w.size) + " faces");
        // Emissivity of the wall in each band (constant/boundaryRadiationProperties).
        const io::Dictionary* pd =
            haveBrp ? io::findPatchEntry(bdict, c.meshExtras().patches[static_cast<std::size_t>(i)]) : nullptr;
        if (!pd)
            throw std::runtime_error(
                "qr, patch " + pname +
                ": viewFactor needs the patch's emissivity in constant/boundaryRadiationProperties");
        const std::string mode = pd->getOrDefault<std::string>("type", "lookup");
        std::vector<double> eps(nBands_, 1.0);
        if (mode == "lookup") {
            eps.assign(nBands_, pd->get<double>("emissivity"));
            for (const char* k : {"absorptivity", "transmissivity"})
                if (pd->found(k)) pd->findEntry(k)->markUsed();
        } else if (mode == "opaqueDiffusive" || mode == "opaqueReflective" || mode == "transparent") {
            if (mode == "opaqueReflective" && pd->found("fd")) pd->findEntry("fd")->markUsed();
            const io::Dictionary* wm = pd->findDict("wallAbsorptionEmissionModel");
            const std::string wt = wm ? wm->getOrDefault<std::string>("type", "") : "";
            if (wt == "solidAbsorption") {
                // The emissivity of the solid region behind the wall (its
                // radiationProperties).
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
                eps.assign(nBands_, fv::options_detail::readDimensionedScalar(
                                        sd.subDict("constantAbsorptionEmissionCoeffs"), "emissivity"));
            } else if (wt == "multiBandAbsorption") {
                const std::vector<double> e = wm->get<std::vector<double>>("emissivity");
                wm->findEntry("absorptivity")->markUsed();
                if (e.size() < nBands_)
                    throw std::runtime_error(brp + ", patch " + pname + ": " + std::to_string(e.size()) +
                                             " emissivities for " + std::to_string(nBands_) + " bands");
                eps.assign(e.begin(), e.begin() + static_cast<std::ptrdiff_t>(nBands_));
            } else if (wt == "constantAbsorption") {
                eps.assign(nBands_, wm->get<double>("emissivity"));
                wm->findEntry("absorptivity")->markUsed();
            } else {
                io::refuse("radiation", brp + ", patch " + pname + ": wallAbsorptionEmissionModel " + wt +
                                            " (solidAbsorption, multiBandAbsorption and constantAbsorption are "
                                            "supported)");
            }
        } else {
            io::refuse("radiation", brp + ", patch " + pname + ": type " + mode +
                                        " (lookup, opaqueDiffusive, opaqueReflective and transparent are supported)");
        }
        for (double e : eps)
            if (!(e > 0)) throw std::runtime_error(brp + ", patch " + pname + ": emissivity must be positive");
        label nc = 0;
        for (double v : a) {
            const label k = static_cast<label>(v);
            w.coarse.push_back(n_ + k);
            nc = std::max(nc, k + 1);
        }
        n_ += nc;
        area_.resize(static_cast<std::size_t>(n_), 0.0);
        for (auto& ea : epsArea) ea.resize(static_cast<std::size_t>(n_), 0.0);
        for (label k = 0; k < w.size; ++k) {
            const double A = static_cast<double>(mag(Sf[static_cast<std::size_t>(w.bstart + nInt + k)]));
            const std::size_t I = static_cast<std::size_t>(w.coarse[static_cast<std::size_t>(k)]);
            area_[I] += A;
            for (std::size_t bnd = 0; bnd < nBands_; ++bnd) epsArea[bnd][I] += A * eps[bnd];
            faceArea_.push_back(A);
        }
        walls_.push_back(std::move(w));
    }
    ng_ = n_;
    if (parallel::active()) {
        const std::vector<long long> counts = parallel::allGather(static_cast<long long>(n_));
        ng_ = 0;
        for (std::size_t r = 0; r < counts.size(); ++r) {
            if (static_cast<int>(r) == parallel::myRank()) off_ = ng_;
            ng_ += static_cast<label>(counts[r]);
        }
        area_ = parallel::allGathervOf(area_);
        for (auto& ea : epsArea) ea = parallel::allGathervOf(ea);
    }
    if (ng_ == 0) throw std::runtime_error("viewFactor: no patches in group viewFactorWall");

    // View factors of the coarse faces: this processor's rows, the
    // columns global (in a decomposed case, each processor's files from
    // viewFactorsGen -parallel).
    const std::vector<std::vector<double>> Fr = readListList(fdir + "/F");
    const std::vector<std::vector<double>> cols = readListList(fdir + "/globalFaceFaces");
    if (static_cast<label>(Fr.size()) != n_ || static_cast<label>(cols.size()) != n_)
        throw std::runtime_error(fdir + "/F: " + std::to_string(Fr.size()) + " rows for " + std::to_string(n_) +
                                 " agglomerated faces (rerun faceAgglomerate and viewFactorsGen)");
    const std::size_t N = static_cast<std::size_t>(ng_);
    std::vector<double> rows(static_cast<std::size_t>(n_) * N, 0.0);
    for (std::size_t i = 0; i < static_cast<std::size_t>(n_); ++i) {
        if (Fr[i].size() != cols[i].size()) throw std::runtime_error(fdir + "/F and globalFaceFaces differ");
        double sum = 0;
        for (std::size_t k = 0; k < Fr[i].size(); ++k) {
            const std::size_t j = static_cast<std::size_t>(cols[i][k]);
            if (j >= N) throw std::runtime_error(fdir + "/globalFaceFaces: face out of range");
            rows[i * N + j] += Fr[i][k];
            sum += Fr[i][k];
        }
        // smoothing: each row is scaled by 1 - (sum - 1)/(sum + 0.001)
        // (found by experiment against v1912), which brings its sum close
        // to 1.
        if (smoothing) {
            const double f = 1.0 - (sum - 1.0) / (sum + 0.001);
            for (std::size_t j = 0; j < N; ++j) rows[i * N + j] *= f;
        }
    }
    F_ = parallel::active() ? parallel::allGathervOf(rows) : std::move(rows);
    // Radiosity matrix of each band, LU-factorised once (the emissivities
    // do not change). As v1912, constantEmissivity uses band 0's matrix for
    // every band.
    for (std::size_t bnd = 0; bnd < (constantEmissivity ? 1 : nBands_); ++bnd) {
        std::vector<double> eps(N);
        for (std::size_t i = 0; i < N; ++i) eps[i] = epsArea[bnd][i] / area_[i];
        lu_.push_back(factorise(eps));
    }
}

// (delta_ij - F_ij (1 - e_j))/e_j with partial pivoting.
ViewFactor::LU ViewFactor::factorise(const std::vector<double>& eps) const {
    const std::size_t N = static_cast<std::size_t>(ng_);
    LU r;
    std::vector<double>& lu = r.a;
    lu.assign(N * N, 0.0);
    for (std::size_t i = 0; i < N; ++i)
        for (std::size_t j = 0; j < N; ++j)
            // From v2206 the self view factor is left out of the diagonal.
            lu[i * N + j] = i == j && io::esiSince(2206)
                                ? 1.0 / eps[j]
                                : ((i == j ? 1.0 : 0.0) - F_[i * N + j] * (1.0 - eps[j])) / eps[j];
    r.piv.resize(N);
    for (std::size_t k = 0; k < N; ++k) {
        std::size_t p = k;
        for (std::size_t i = k + 1; i < N; ++i)
            if (std::abs(lu[i * N + k]) > std::abs(lu[p * N + k])) p = i;
        r.piv[k] = p;
        if (p != k)
            for (std::size_t j = 0; j < N; ++j) std::swap(lu[k * N + j], lu[p * N + j]);
        const double d = lu[k * N + k];
        if (d == 0) throw std::runtime_error("viewFactor: singular radiosity matrix");
        for (std::size_t i = k + 1; i < N; ++i) {
            const double l = lu[i * N + k] / d;
            lu[i * N + k] = l;
            if (l != 0)
                for (std::size_t j = k + 1; j < N; ++j) lu[i * N + j] -= l * lu[k * N + j];
        }
    }
    return r;
}

void ViewFactor::solve(const LU& lu, std::vector<double>& b) const {
    const std::size_t N = static_cast<std::size_t>(ng_);
    for (std::size_t k = 0; k < N; ++k) {
        std::swap(b[k], b[lu.piv[k]]);
        for (std::size_t i = k + 1; i < N; ++i) b[i] -= lu.a[i * N + k] * b[k];
    }
    for (std::size_t k = N; k-- > 0;) {
        double s = b[k];
        for (std::size_t j = k + 1; j < N; ++j) s -= lu.a[k * N + j] * b[j];
        b[k] = s / lu.a[k * N + k];
    }
}

void ViewFactor::calculate(bool /*finalIter*/) {
    if (solar_) solar_->update();
    const std::size_t n = static_cast<std::size_t>(n_), N = static_cast<std::size_t>(ng_),
                      off = static_cast<std::size_t>(off_);
    // Area-weighted mean of this processor's coarse faces, then (decomposed)
    // every processor's in rank order.
    const auto global = [&](std::vector<double>&& local) {
        for (std::size_t i = 0; i < n; ++i) local[i] /= area_[off + i];
        return parallel::active() ? parallel::allGathervOf(local) : std::move(local);
    };
    // Area-weighted T^4 of the coarse faces.
    const std::vector<scalar> Tb = thermo_.T().boundary().toHost();
    std::vector<double> T4l(n, 0.0);
    std::size_t fa = 0;
    for (const Wall& w : walls_) {
        for (label k = 0; k < w.size; ++k, ++fa) {
            const double T = static_cast<double>(Tb[static_cast<std::size_t>(w.bstart + k)]);
            const double T2 = T * T;
            T4l[static_cast<std::size_t>(w.coarse[static_cast<std::size_t>(k)])] += faceArea_[fa] * (T2 * T2);
        }
    }
    const std::vector<double> T4 = global(std::move(T4l));
    // v2206 and later: the self view factor F_ii is left out, and each band
    // is solved on its own and the bands' fluxes summed.
    const bool v24 = io::esiSince(2206);
    std::vector<double> emit(N);  // sigma (T_i^4 - sum_j F_ij T_j^4)
    for (std::size_t i = 0; i < N; ++i) {
        double s = 0;
        for (std::size_t j = 0; j < N; ++j)
            if (!v24 || j != i) s += F_[i * N + j] * T4[j];
        emit[i] = static_cast<double>(sigma_) * (T4[i] - s);
    }
    // As v1912 every band emits the full sigma T^4, and the net flux q
    // (into the wall) carries over from band to band: each band adds its
    // right-hand side to the previous band's solution before the solve.
    std::vector<double> q(N, 0.0), qNet(v24 ? N : 0, 0.0);
    for (std::size_t bnd = 0; bnd < nBands_; ++bnd) {
        // External flux of the band: qro plus, with the solar load, the
        // band's direct sunlight.
        std::vector<double> hol(n, 0.0);
        std::vector<scalar> prim, refl;
        if (solar_) prim = solar_->primary(bnd).boundary().toHost();
        if (solar_ && solar_->reflective(bnd)) refl = solar_->reflective(bnd)->boundary().toHost();
        fa = 0;
        for (const Wall& w : walls_)
            for (label k = 0; k < w.size; ++k, ++fa) {
                double h = qro_[fa];
                if (solar_) h += static_cast<double>(prim[static_cast<std::size_t>(w.bstart + k)]);
                if (!refl.empty()) h += static_cast<double>(refl[static_cast<std::size_t>(w.bstart + k)]);
                hol[static_cast<std::size_t>(w.coarse[static_cast<std::size_t>(k)])] += faceArea_[fa] * h;
            }
        const std::vector<double> ho = global(std::move(hol));
        if (v24) std::fill(q.begin(), q.end(), 0.0);
        for (std::size_t i = 0; i < N; ++i) q[i] += ho[i] - emit[i];
        solve(lu_[lu_.size() == 1 ? 0 : bnd], q);
        if (v24)
            for (std::size_t i = 0; i < N; ++i) qNet[i] += q[i];
    }
    if (v24) q.swap(qNet);
    std::vector<scalar> qb = qr_->boundary().toHost();
    for (const Wall& w : walls_)
        for (label k = 0; k < w.size; ++k)
            qb[static_cast<std::size_t>(w.bstart + k)] =
                static_cast<scalar>(q[off + static_cast<std::size_t>(w.coarse[static_cast<std::size_t>(k)])]);
    qr_->boundary().assign(qb);
}

}  // namespace

namespace {
std::map<const fv::FvContext*, io::FieldData>& inactiveData() {
    static thread_local std::map<const fv::FvContext*, io::FieldData> m;
    return m;
}
}  // namespace

std::vector<io::FieldData> Radiation::inactiveWriteData(const fv::FvContext& ctx) {
    const auto it = inactiveData().find(&ctx);
    if (it == inactiveData().end()) return {};
    return {it->second};
}

std::unique_ptr<Radiation> Radiation::New(const fv::FvContext& ctx, const io::Case& c, const fv::FvSchemes& schemes,
                                          const std::string& startTime, thermo::FluidThermo& thermo,
                                          std::ostream& log) {
    const std::string file = c.constantDir() + "/radiationProperties";
    if (!io::fileExists(file)) return nullptr;
    static thread_local std::vector<std::unique_ptr<io::Dictionary>> keep;  // the notices watch the dictionary
    keep.push_back(std::make_unique<io::Dictionary>(io::readDictionary(file, c.parseOptions())));
    if (io::foundationDialect()) {
        // OpenFOAM 13 names: greyMeanCombustion is v1912's
        // greyMeanAbsorptionEmission (with EhrrCoeff Qdot), and the
        // mixtureFraction soot model v1912's mixtureFractionSoot.
        io::Dictionary& fd = *keep.back();
        const auto rename = [&](const char* key, const char* from, const char* to, const char* fromCoeffs,
                                const char* toCoeffs) {
            if (fd.getOrDefault<std::string>(key, "") != from) return;
            fd.setText(key, to);
            if (const io::Dictionary* cd = fd.findDict(fromCoeffs)) fd.set(toCoeffs, io::Dictionary(*cd));
        };
        rename("absorptionEmissionModel", "greyMeanCombustion", "greyMeanAbsorptionEmission",
               "greyMeanCombustionCoeffs", "greyMeanAbsorptionEmissionCoeffs");
        // OpenFOAM 14 renamed it greyMeanReaction (coefficients in a
        // greyMeanReactionCoeffs or greyMeanReaction dictionary).
        if (fd.getOrDefault<std::string>("absorptionEmissionModel", "") == "greyMeanReaction" &&
            !fd.findDict("greyMeanReactionCoeffs"))
            if (const io::Dictionary* cd = fd.findDict("greyMeanReaction"))
                fd.set("greyMeanReactionCoeffs", io::Dictionary(*cd));
        rename("absorptionEmissionModel", "greyMeanReaction", "greyMeanAbsorptionEmission", "greyMeanReactionCoeffs",
               "greyMeanAbsorptionEmissionCoeffs");
        rename("sootModel", "mixtureFraction", "mixtureFractionSoot<gasHThermoPhysics>", "mixtureFractionCoeffs",
               "mixtureFractionSootCoeffs");
    }
    const io::Dictionary& d = *keep.back();
    // OpenFOAM 13 never reads the switch: the radiation fvModel alone turns
    // the model on, so `radiation off;` there still radiates and a case
    // without the fvModel does not.
    const bool switchOn = d.getOrDefault<bool>("radiation", true);
    bool on = switchOn;
    if (io::foundationDialect()) {
        on = false;
        const std::string models = c.constantDir() + "/fvModels";
        if (io::fileExists(models)) {
            const io::Dictionary m = io::readDictionary(models, c.parseOptions());
            for (const std::string& k : m.keys())
                if (const io::Dictionary* e = m.findDict(k);
                    e && e->getOrDefault<std::string>("type", "") == "radiation")
                    on = true;
        }
    }
    std::string model = "none";
    d.readIfPresent("radiationModel", model);
    if (!on || model == "none") {
        log << "Radiation model not active: radiation off\nSelecting radiationModel none\n";
        if (!io::foundationDialect() && model == "P1" && c.hasField("G", startTime))
            {
        // Carried unchanged (OpenFOAM reads and writes it, but does not
        // solve it), so none of its entries count as unread.
        io::FieldData g = c.readField("G", startTime);
        for (const io::Entry* e : g.boundaryField.entries()) io::markAllUsed(*e);
        for (const io::Entry* e : g.extra.entries()) io::markAllUsed(*e);
        for (const io::PatchFieldData& pd : g.patches)
            for (const io::Entry* e : pd.dict.entries()) io::markAllUsed(*e);
        inactiveData()[&ctx] = std::move(g);
    }
        return nullptr;
    }
    if (model != "P1" && model != "fvDOM" && model != "viewFactor" && model != "solarLoad" && model != "laserDTRM")
        io::refuse("radiation", file + ": radiation model " + model +
                                    " (P1, fvDOM, viewFactor, solarLoad and laserDTRM are supported)");
    const long long freq = std::max<long long>(1, d.getOrDefault<std::int64_t>("solverFreq", 1));
    std::unique_ptr<Radiation> r;
    if (model == "laserDTRM")
        r = makeLaserDTRM(ctx, c, schemes, thermo, log, d, freq);
    else if (model == "solarLoad")
        r = std::make_unique<SolarLoad>(ctx, c, log, d, freq, false, startTime);
    else if (model == "viewFactor")
        r = std::make_unique<ViewFactor>(ctx, c, startTime, thermo, log, d, freq);
    else if (model == "fvDOM")
        r = std::make_unique<FvDOM>(ctx, c, schemes, startTime, thermo, log, d, freq);
    else {
        log << "Selecting radiationModel " << model << "\n";
        r = std::make_unique<P1>(ctx, c, schemes, startTime, thermo, log, d, freq);
    }
    r->initSoot(ctx, c, startTime, d, log);
    return r;
}

}  // namespace vela::solvers
