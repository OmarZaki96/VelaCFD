// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Kinematic particle cloud: the algorithm of OpenFOAM v1912's KinematicCloud
// and KinematicParcel, written from their documented behaviour.
#include "vela/lagrangian/kinematic_cloud.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <tuple>
#include <type_traits>

#include "buckets.hpp"
#include "vela/core/exec.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/lagrangian/cloud_files.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/parallel/processor_patches.hpp"

namespace vela::lagrangian {

namespace {

constexpr scalar kRootVSmallS = scalar(1e-150);
constexpr scalar kPi = scalar(3.14159265358979323846);

[[noreturn]] void refuse(const std::string& key, const std::string& msg) { io::refuse(key, msg); }

// Tokens of an OpenFOAM list file after its FoamFile header: numbers,
// words and the characters ( ) { }.
std::vector<std::string> listTokens(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot read " + path);
    std::stringstream ss;
    ss << in.rdbuf();
    std::string t = ss.str();
    std::string clean;
    for (std::size_t i = 0; i < t.size(); ++i) {
        if (t.compare(i, 2, "//") == 0) {
            while (i < t.size() && t[i] != '\n') ++i;
        } else if (t.compare(i, 2, "/*") == 0) {
            const std::size_t e = t.find("*/", i + 2);
            i = e == std::string::npos ? t.size() : e + 1;
        } else {
            clean += t[i];
        }
    }
    const std::size_t h = clean.find("FoamFile");
    if (h != std::string::npos) clean.erase(0, clean.find('}', h) + 1);
    std::vector<std::string> tok;
    std::string cur;
    for (char ch : clean) {
        if (std::isspace(static_cast<unsigned char>(ch)) || ch == '(' || ch == ')' || ch == '{' || ch == '}' ||
            ch == ';') {
            if (!cur.empty()) tok.push_back(cur), cur.clear();
            if (ch == '(' || ch == ')' || ch == '{' || ch == '}') tok.emplace_back(1, ch);
        } else {
            cur += ch;
        }
    }
    if (!cur.empty()) tok.push_back(cur);
    return tok;
}

// A list of n items of `width` numbers each (vectors in parentheses), as
// doubles; "N{item}" is expanded.
std::vector<double> readNumbers(const std::string& path, label n, int width) {
    const auto tok = listTokens(path);
    std::vector<double> out;
    std::size_t i = 0;
    const label size = std::stol(tok.at(i++));
    if (size != n)
        throw std::runtime_error(path + ": " + std::to_string(size) + " entries, expected " + std::to_string(n));
    const bool uniform = tok.at(i) == "{";
    ++i;
    std::vector<double> item;
    while (i < tok.size() && static_cast<label>(out.size()) < n * width) {
        const std::string& t = tok[i++];
        if (t == "(" || t == ")") continue;
        if (t == "}") break;
        item.push_back(std::stod(t));
        if (static_cast<int>(item.size()) == width) {
            if (uniform) {
                for (label k = 0; k < n; ++k) out.insert(out.end(), item.begin(), item.end());
                break;
            }
            out.insert(out.end(), item.begin(), item.end());
            item.clear();
        }
    }
    if (n > 0 && static_cast<label>(out.size()) != n * width) throw std::runtime_error(path + ": cannot read the list");
    return out;
}

// A list of n sub-lists (labelFieldField / vectorFieldField) of entries of
// `width` numbers each.
std::vector<std::vector<double>> readFieldField(const std::string& path, label n, int width) {
    const auto tok = listTokens(path);
    std::size_t i = 0;
    auto bad = [&]() { return std::runtime_error(path + ": cannot read the list of lists"); };
    if (tok.empty() || std::stol(tok[i++]) != n || tok.at(i++) != "(") throw bad();
    std::vector<std::vector<double>> out(static_cast<std::size_t>(n));
    for (label k = 0; k < n; ++k) {
        const long m = std::stol(tok.at(i++));
        auto& v = out[static_cast<std::size_t>(k)];
        if (tok.at(i) == "{") {
            ++i;
            std::vector<double> item;
            while (tok.at(i) != "}") {
                if (tok[i] != "(" && tok[i] != ")") item.push_back(std::stod(tok[i]));
                ++i;
            }
            ++i;
            for (long r = 0; r < m; ++r) v.insert(v.end(), item.begin(), item.end());
        } else {
            if (tok.at(i++) != "(") throw bad();
            while (static_cast<long>(v.size()) < m * width) {
                if (tok.at(i) != "(" && tok[i] != ")") v.push_back(std::stod(tok[i]));
                ++i;
            }
            while (tok.at(i) == ")" && width > 1 && i + 1 < tok.size() && tok[i + 1] == ")") ++i;
            if (tok.at(i++) != ")") throw bad();
        }
    }
    return out;
}

// Reads an OpenFOAM vectorField / List<vector> file (manualInjection
// positions).
std::vector<Vec3> readVectorList(const std::string& path) {
    const auto tok = listTokens(path);
    std::vector<double> v;
    if (!tok.empty() && tok[0] != "(") {
        // "N ( ... )" or "N{(...)}"
        const label n = std::stol(tok[0]);
        v = readNumbers(path, n, 3);
    } else {
        // "( ... )" without a size; what follows its closing parenthesis is
        // not read (OpenFOAM stops there: the column tutorial's file ends in
        // a malformed comment line).
        int depth = 0;
        for (const std::string& t : tok) {
            if (t == "(") {
                ++depth;
            } else if (t == ")") {
                if (--depth == 0) break;
            } else {
                v.push_back(std::stod(t));
            }
        }
        if (v.size() % 3 != 0) throw std::runtime_error(path + ": cannot read the list of vectors");
    }
    std::vector<Vec3> out;
    for (std::size_t k = 0; k + 2 < v.size(); k += 3)
        out.push_back({static_cast<scalar>(v[k]), static_cast<scalar>(v[k + 1]), static_cast<scalar>(v[k + 2])});
    return out;
}

int interpolationKind(const io::Dictionary* d, const std::string& field, const std::string& file) {
    if (!d || !d->findEntry(field)) return 0;
    const std::string t = d->get<std::string>(field);
    if (t == "cell") return 0;
    if (t == "cellPoint") return 1;
    refuse("interpolationSchemes",
           file + ": interpolation " + t + " of " + field + " is not supported yet (cell, cellPoint)");
}

// CdRe of the dense-suspension drag models (WenYu, ErgunWenYu,
// PlessisMasliyah).
VELA_HD inline scalar CdReWenYu(scalar Re) {
    if (Re > scalar(1000)) return scalar(0.44) * Re;
    return scalar(24) * (scalar(1) + scalar(0.15) * std::pow(Re, scalar(0.687)));
}

VELA_HD inline scalar CdReSphere(scalar Re) {
    if (Re > scalar(1000)) return scalar(0.424) * Re;
    return scalar(24) * (scalar(1) + scalar(1) / scalar(6) * std::pow(Re, scalar(2) / scalar(3)));
}

}  // namespace

KinematicCloud::KinematicCloud(const std::string& name, const io::Case& c, const TrackMesh& mesh, const Vec3& g,
                               std::ostream& log, const std::string& phase, bool mppic, CloudKind kind, bool spray)
    : name_(name), phase_(phase), case_(c), mesh_(mesh), g_(g), log_(log) {
    reacting_.kind = kind;
    reacting_.spray = spray;
    mppicCloud_ = mppic;
    colliding_ = !mppic && kind == CloudKind::kinematic;
    readProperties();
    parcels_.nY = reacting_.nY();
    parcels_.nSpray = reacting_.spray ? kSprayFields : 0;
    failed_ = Array<label>(1);
    if (reacting_.spray && active_ && !foundation_) {
        // SprayCloud: InjectionModelList::averageParcelMass (mass weighted;
        // OpenFOAM 13 logs none).
        double mass = 0, massTotal = 0;
        for (Injector& in : injectors_) {
            label nTotal = 0;
            if (in.type == 0)
                nTotal = static_cast<label>(in.positions.size());
            else if (in.type == 2)
                nTotal = in.duration > 0 ? static_cast<label>(std::floor(in.duration * in.parcelsPerSecond)) : 0;
            else if (in.type == 4)
                // parcelsToInject(0, timeEnd - SOI): the times in [0, max).
                nTotal = static_cast<label>(std::count_if(in.ipTime.begin(), in.ipTime.end(), [&](double t) {
                    return t >= 0.0 && t < in.duration - in.SOI;
                }));
            else if (in.type == 5)
                nTotal = taggedParcelsToInject(in, 0.0, in.duration - in.SOI);
            else
                refuse("injectionModels",
                       "constant/" + name_ + "Properties: patchInjection in a spray cloud is not supported yet");
            mass += in.massTotal * (in.massTotal / double(nTotal));
            massTotal += in.massTotal;
        }
        std::ostringstream os;
        os.precision(case_.control().writePrecision);
        os << mass / massTotal;
        log_ << "Average parcel mass: " << os.str() << "\n";
    }
}

KinematicCloud::~KinematicCloud() = default;

void HostParcels::append(const HostParcels& o, std::size_t k) {
    state.push_back(o.state[k]);
    U.push_back(o.U[k]);
    f.push_back(o.f[k]);
    angularMomentum.push_back(o.angularMomentum[k]);
    torque.push_back(o.torque[k]);
    UCorrect.push_back(o.UCorrect[k]);
    d.push_back(o.d[k]);
    rho.push_back(o.rho[k]);
    nParticle.push_back(o.nParticle[k]);
    age.push_back(o.age[k]);
    T.push_back(o.T[k]);
    Cp.push_back(o.Cp[k]);
    mass0.push_back(o.mass0[k]);
    nY = o.nY;
    for (int i = 0; i < o.nY; ++i) Y.push_back(o.Y[k * static_cast<std::size_t>(o.nY) + i]);
    nSpray = o.nSpray;
    for (int i = 0; i < o.nSpray; ++i) spray.push_back(o.spray[k * static_cast<std::size_t>(o.nSpray) + i]);
    origId.push_back(o.origId[k]);
    origProc.push_back(o.origProc[k]);
    typeId.push_back(o.typeId[k]);
    active.push_back(o.active[k]);
    nPair.push_back(o.nPair[k]);
    nWall.push_back(o.nWall[k]);
    for (int i = 0; i < kPairRecords; ++i) {
        pairId.push_back(o.pairId[k * kPairRecords + i]);
        pairData.push_back(o.pairData[k * kPairRecords + i]);
    }
    for (int i = 0; i < kWallRecords; ++i) {
        wallPRel.push_back(o.wallPRel[k * kWallRecords + i]);
        wallData.push_back(o.wallData[k * kWallRecords + i]);
    }
}

HostParcels ParcelArrays::download() const {
    HostParcels h;
    h.state = state.toHost();
    h.U = U.toHost();
    h.f = f.toHost();
    h.angularMomentum = angularMomentum.toHost();
    h.torque = torque.toHost();
    h.UCorrect = UCorrect.toHost();
    h.d = d.toHost();
    h.rho = rho.toHost();
    h.nParticle = nParticle.toHost();
    h.age = age.toHost();
    h.T = T.toHost();
    h.Cp = Cp.toHost();
    h.mass0 = mass0.toHost();
    h.Y = Y.toHost();
    h.nY = nY;
    h.spray = spray.toHost();
    h.nSpray = nSpray;
    h.origId = origId.toHost();
    h.origProc = origProc.toHost();
    h.typeId = typeId.toHost();
    h.active = active.toHost();
    h.nPair = nPair.toHost();
    h.pairId = pairId.toHost();
    h.pairData = pairData.toHost();
    h.nWall = nWall.toHost();
    h.wallPRel = wallPRel.toHost();
    h.wallData = wallData.toHost();
    return h;
}

void ParcelArrays::upload(const HostParcels& h) {
    state.assign(h.state);
    U.assign(h.U);
    f.assign(h.f);
    angularMomentum.assign(h.angularMomentum);
    torque.assign(h.torque);
    UCorrect.assign(h.UCorrect);
    d.assign(h.d);
    rho.assign(h.rho);
    nParticle.assign(h.nParticle);
    age.assign(h.age);
    T.assign(h.T);
    Cp.assign(h.Cp);
    mass0.assign(h.mass0);
    Y.assign(h.Y);
    nY = h.nY;
    spray.assign(h.spray);
    nSpray = h.nSpray;
    origId.assign(h.origId);
    origProc.assign(h.origProc);
    typeId.assign(h.typeId);
    active.assign(h.active);
    keep.assign(std::vector<label>(h.size(), 1));
    nPair.assign(h.nPair);
    pairId.assign(h.pairId);
    pairData.assign(h.pairData);
    nWall.assign(h.nWall);
    wallPRel.assign(h.wallPRel);
    wallData.assign(h.wallData);
}

namespace {

// dst becomes dst followed by the records idx[k] (stride values each) of src.
template <class T>
void appendRecords(Array<T>& dst, const Array<T>& src, const Array<label>& idx, label m, label stride) {
    const label n = dst.size();
    const label add = m * stride;
    if (add == 0) return;
    Array<T> out(n + add);
    if (n > 0) mem::copyBackendToBackend(out.data(), dst.data(), sizeof(T) * static_cast<std::size_t>(n));
    T* po = out.data() + n;
    const T* ps = src.data();
    const label* pi = idx.data();
    parallel_for(
        add, VELA_LAMBDA(label e) {
            const label k = e / stride, j = e - k * stride;
            po[e] = ps[pi[k] * stride + j];
        });
    dst = std::move(out);
}

}  // namespace

void ParcelArrays::appendKept(const ParcelArrays& o, const std::vector<label>& keepHost) {
    std::vector<label> sel;
    for (std::size_t k = 0; k < keepHost.size(); ++k)
        if (keepHost[k]) sel.push_back(static_cast<label>(k));
    const label m = static_cast<label>(sel.size());
    const label total = size() + m;
    if (m > 0) {
        if (size() == 0) {
            nY = o.nY;
            nSpray = o.nSpray;
        }
        const Array<label> idx(sel);
        appendRecords(state, o.state, idx, m, 1);
        appendRecords(U, o.U, idx, m, 1);
        appendRecords(f, o.f, idx, m, 1);
        appendRecords(angularMomentum, o.angularMomentum, idx, m, 1);
        appendRecords(torque, o.torque, idx, m, 1);
        appendRecords(UCorrect, o.UCorrect, idx, m, 1);
        appendRecords(d, o.d, idx, m, 1);
        appendRecords(rho, o.rho, idx, m, 1);
        appendRecords(nParticle, o.nParticle, idx, m, 1);
        appendRecords(age, o.age, idx, m, 1);
        appendRecords(T, o.T, idx, m, 1);
        appendRecords(Cp, o.Cp, idx, m, 1);
        appendRecords(mass0, o.mass0, idx, m, 1);
        appendRecords(Y, o.Y, idx, m, o.nY);
        appendRecords(spray, o.spray, idx, m, o.nSpray);
        appendRecords(origId, o.origId, idx, m, 1);
        appendRecords(origProc, o.origProc, idx, m, 1);
        appendRecords(typeId, o.typeId, idx, m, 1);
        appendRecords(active, o.active, idx, m, 1);
        appendRecords(nPair, o.nPair, idx, m, 1);
        appendRecords(pairId, o.pairId, idx, m, kPairRecords);
        appendRecords(pairData, o.pairData, idx, m, kPairRecords);
        appendRecords(nWall, o.nWall, idx, m, 1);
        appendRecords(wallPRel, o.wallPRel, idx, m, kWallRecords);
        appendRecords(wallData, o.wallData, idx, m, kWallRecords);
    }
    if (keep.size() != total) keep.resize(total);
    label* pk = keep.data();
    parallel_for(total, VELA_LAMBDA(label i) { pk[i] = 1; });
}

// A new parcel's host data (no collision state).
namespace {

// KinematicParcel::calcVelocity: drag (implicit coefficient Sp) and gravity
// (explicit), integrated over dt with the Euler (integ 0) or analytical
// scheme. Returns the velocity change, the explicit acceleration and Sp.
struct VelocityUpdate {
    Vec3 deltaU, ancp;
    scalar Sp;
};

// KinematicParcel::Re: rho |U - Uc| d / max(mu, ROOTVSMALL).
VELA_HD inline scalar parcelRe(scalar rho, const Vec3& Up, const Vec3& Uc, scalar d, scalar mu) {
    const Vec3 dU = Up - Uc;
    return rho * std::sqrt(dotOF(dU, dU)) * d / (mu > kRootVSmallS ? mu : kRootVSmallS);
}

// Re and muc: the Reynolds number and the viscosity the forces see (the
// carrier's for kinematic parcels, the surface values for thermo parcels);
// rhoc: the carrier density of the buoyancy.
VELA_HD inline VelocityUpdate calcVelocity(const Vec3& Up, const Vec3& Uc, scalar mass, scalar d, scalar rhoP,
                                           scalar rhoc, scalar muc, scalar Re, scalar dt, int dragModel, scalar ac,
                                           bool grav, const Vec3& g, int integ) {
    scalar Sp = 0;
    if (dragModel == 1) {
        Sp = Sp + mass * scalar(0.75) * muc * CdReSphere(Re) / (rhoP * (d * d));
    } else if (dragModel >= 2) {
        scalar f;
        if (dragModel == 2 && ac < scalar(0.8)) {
            f = (mass / rhoP) * (scalar(150) * (scalar(1) - ac) / ac + scalar(1.75) * Re) * muc / (ac * (d * d));
        } else if (dragModel <= 3) {
            f = (mass / rhoP) * scalar(0.75) * CdReWenYu(ac * Re) * muc * std::pow(ac, scalar(-2.65)) / (ac * (d * d));
        } else {
            const scalar cb = std::cbrt(scalar(1) - ac);
            const scalar c2 = cb * cb, q = scalar(1) - c2;
            const scalar A = scalar(26.8) * (ac * ac * ac) / (c2 * (scalar(1) - cb) * (q * q) + scalar(1e-15));
            const scalar B = (ac * ac) / (q * q);
            f = (mass / rhoP) * (A * (scalar(1) - ac) / ac + B * Re) * muc / (ac * (d * d));
        }
        Sp = Sp + f;
    }
    Vec3 Su{};
    if (grav) Su = Su + (mass * g) * (scalar(1) - rhoc / rhoP);
    const scalar massEff = mass;
    const Vec3 acp = (Sp * Uc + Vec3{}) / massEff;
    const Vec3 ancp = (Su + Vec3{}) / massEff;
    const scalar bcp = Sp / massEff;
    scalar dtEff;
    if (integ == 0) {
        dtEff = dt / (1 + bcp * dt);
    } else {
        const scalar bdt = bcp * dt;
        dtEff = (bdt < 0 ? -bdt : bdt) > kTrackSmall ? (1 - std::exp(-bcp * dt)) / bcp : dt;
    }
    const Vec3 deltaU = ((acp + ancp) - bcp * Up) * dtEff;
    return VelocityUpdate{deltaU, ancp, Sp};
}

// Everything the reacting sub-step reads besides the parcel (captured by
// value in the move kernel; the liquids live in device memory).
struct ReactingKernel {
    int kind = 0;  // CloudKind
    const scalar *Tc = nullptr, *Cpc = nullptr, *kappac = nullptr, *pc = nullptr;
    CarrierCell gas;
    const thermo::LiquidMixtureView* liq = nullptr;
    PhaseChangeSettings pcs;
    double TMin = 200, TMax = 5000, pMin = 1000, minParcelMass = 1e-15;
    bool constantVolume = false, heatTransfer = false;
    int integT = 0;
    int nY = 0, idG = -1, idL = -1, idS = -1;
    int offG = 0, offL = 0, offS = 0, nG = 0, nL = 0, nS = 0;
    // Coupled clouds: the carrier specie of each gas and liquid component.
    int gidG[kMaxSrcM] = {}, gidL[thermo::kMaxLiquids] = {};
    // SprayParcel: breakup model 0 none, 1 ReitzDiwakar (its coefficients).
    bool spray = false;
    int breakup = 0;
    // RanzMarshall BirdCorrection: the carrier specie of each liquid.
    bool bird = false;
    int cidL[thermo::kMaxLiquids] = {};
    double Cbag = 6, Cb = 0.785, Cstrip = 0.5, Cs = 10;
    // cellValueSourceCorrection: the corrected carrier temperature and heat
    // capacity of the parcel's cell (ReactingParcel::cellValueSourceCorrection).
    bool corrected = false;
    double TcCorr = 0, CpcCorr = 0;
};

struct ReactingStepResult {
    bool keep;
    double phaseChangeMass;  // np0 * mass evaporated
};

// A coupled parcel's sources of one sub-step, summed in OpenFOAM's order:
// mass per gas then liquid component (m), momentum (U, with the implicit
// coefficient UCoeff) and sensible enthalpy (hs, hsCoeff).
struct ReactingSources {
    double m[kMaxSrcM];
    Vec3 U;
    double UCoeff, hs, hsCoeff;
};

// One sub-step of ReactingMultiphaseParcel::calc / ReactingParcel::calc for
// an uncoupled cloud with cell interpolation: phase change, mass and
// diameter update, heat transfer, heat capacity, then the velocity.
VELA_HD inline ReactingStepResult reactingStep(const ReactingKernel& K, label cell, scalar dt, scalar rhoc0,
                                               const Vec3& Uc, scalar muc, scalar np0, scalar& d, scalar& rhoP,
                                               scalar& T, scalar& Cp, scalar* Y, Vec3& Up, int dragModel, scalar ac,
                                               bool grav, const Vec3& g, int integ, ReactingSources* S,
                                               const int* geomD) {
    const double pi = 3.14159265358979323846;
    ReactingStepResult res{true, 0};
    if (S) {
        for (int k = 0; k < kMaxSrcM; ++k) S->m[k] = 0;
        S->U = Vec3{0, 0, 0};
        S->UCoeff = 0;
        S->hs = 0;
        S->hsCoeff = 0;
    }
    const thermo::LiquidMixtureView& liq = *K.liq;
    // setCellValues (ThermoParcel, ReactingParcel).
    double Tc = K.corrected ? K.TcCorr : double(K.Tc[cell]);
    if (Tc < K.TMin) Tc = K.TMin;
    const double Cpc = K.corrected ? K.CpcCorr : double(K.Cpc[cell]);
    double pc = K.pc[cell];
    if (pc < K.pMin) pc = K.pMin;
    const double rhoc = rhoc0;
    const double d0 = d, T0 = T;
    const Vec3 U0 = Up;
    const double mass0 = double(rhoP) * (pi / 6.0 * (d0 * d0 * d0));
    SurfaceValues sv = surfaceValues(T0, Tc, rhoc, muc, K.kappac[cell], Cpc, K.TMin);
    // BirdCorrection: the molar flux terms of the phase change (NCpW) and
    // the emitted species' surface concentrations (Cs).
    double NCpW = 0;
    double Cs[kMaxCarrierSpecies];
    if (K.bird)
        for (int i = 0; i < K.gas.n; ++i) Cs[i] = 0;
    double Res = parcelRe(scalar(sv.rhos), U0, Uc, scalar(d0), scalar(sv.mus));
    const bool multi = K.kind == int(CloudKind::reactingMultiphase);
    // Liquid phase: its fraction of the parcel mass and its components.
    const double YPhase = multi ? double(Y[K.idL]) : 1.0;
    scalar* YL = Y + K.offL;
    double dMassPC[thermo::kMaxLiquids] = {};
    double Sh = 0;
    if (K.pcs.model != 0 && !(YPhase < kThermoSmall)) {
        double Yl[thermo::kMaxLiquids], X[thermo::kMaxLiquids];
        for (int i = 0; i < K.nL; ++i) Yl[i] = YL[i];
        liq.X(Yl, X);
        const double Tvap = liq.Tpt(X);
        if (!(T0 < Tvap)) {
            const double TMaxPC = liq.pvInvert(pc, X);
            const double Tdash = T0 < TMaxPC ? T0 : TMaxPC;
            const double Tsdash = sv.Ts < TMaxPC ? sv.Ts : TMaxPC;
            CarrierCell gas = K.gas;
            gas.cell = cell;
            phaseChangeCalculate(K.pcs, liq, gas, dt, Res, sv.mus / sv.rhos, d0, Tdash, Tsdash, pc, Tc, X, dMassPC);
            double tot = 0;
            for (int i = 0; i < K.nL; ++i) {
                const double cap = mass0 * YPhase * Yl[i];
                if (cap < dMassPC[i]) dMassPC[i] = cap;
                tot += dMassPC[i];
            }
            res.phaseChangeMass = double(np0) * tot;
            for (int k = 0; k < K.pcs.nActive; ++k) {
                const int lid = K.pcs.liqId[k];
                const double dh = phaseChangeDh(K.pcs, liq.p[lid], K.gas.sp[K.pcs.carrierId[k]], pc, Tdash);
                Sh -= dMassPC[lid] * dh / dt;
            }
            if (K.bird) {
                // Average molecular weight of the carrier (perfect gas).
                const double Wc = rhoc * K.pcs.RR * Tc / pc;
                for (int i = 0; i < K.nL; ++i) {
                    const int cid = K.cidL[i];
                    const thermo::ThermoProperties& sp = K.gas.sp[cid];
                    const double Cp = sp.Cp(scalar(pc), scalar(Tsdash));
                    const double W = sp.W;
                    const double Ni = dMassPC[i] / (pi * d0 * d0 * dt * W);
                    const double Dab = liq.p[i].D(pc, Tsdash, Wc);
                    NCpW += Ni * Cp * W;
                    Cs[cid] += Ni * d0 / (2.0 * Dab);
                }
            }
        }
    }
    double dMassTot = 0;
    for (int i = 0; i < K.nL; ++i) dMassTot += dMassPC[i];
    const double mass1 = mass0 - dMassTot;
    if (multi) {
        if (double(np0) * mass1 < K.minParcelMass) {
            res.keep = false;
            if (S) {
                // Absorb the parcel into the carrier: its components' mass,
                // momentum and HsEff(pc, T0).
                const double dm = double(np0) * mass0;
                const scalar* YG = Y + K.offG;
                double HsG = 0, HsL = 0;
                for (int i = 0; i < K.nG; ++i) {
                    S->m[i] = dm * double(Y[K.idG]) * double(YG[i]);
                    HsG += double(YG[i]) * double(K.gas.sp[K.gidG[i]].Hs(scalar(pc), scalar(T0)));
                }
                for (int i = 0; i < K.nL; ++i) {
                    S->m[K.nG + i] = dm * double(Y[K.idL]) * double(YL[i]);
                    HsL += double(YL[i]) * (liq.p[i].h(T0) - liq.p[i].h(298.15));
                }
                S->U = scalar(dm) * U0;
                const double HsEff = (double(Y[K.idG]) * HsG + double(Y[K.idL]) * HsL) + double(Y[K.idS]) * 0.0;
                S->hs = dm * HsEff;
                res.phaseChangeMass += double(np0) * mass1;
            }
            return res;
        }
        // updateMassFractions: per phase, then the phase fractions.
        const double mL0 = mass0 * double(Y[K.idL]);
        const double mL1 = mL0 - dMassTot;
        if (mL1 > kThermoRootVSmall)
            for (int i = 0; i < K.nL; ++i) YL[i] = scalar((double(YL[i]) * mL0 - dMassPC[i]) / mL1);
        const double mG = mass0 * double(Y[K.idG]), mS = mass0 * double(Y[K.idS]);
        double massNew = mG + mL1 + mS;
        if (massNew < kThermoRootVSmall) massNew = kThermoRootVSmall;
        double yg = mG / massNew, yl = mL1 / massNew, ys = mS / massNew;
        double ph[3];
        ph[K.idG] = yg;
        ph[K.idL] = yl;
        ph[K.idS] = ys;
        const double Yt = (ph[0] + ph[1]) + ph[2];
        for (int j = 0; j < 3; ++j) Y[j] = scalar(ph[j] / Yt);
    } else {
        if (mass1 > kThermoRootVSmall)
            for (int i = 0; i < K.nL; ++i) YL[i] = scalar((double(YL[i]) * mass0 - dMassPC[i]) / mass1);
        // Cp(Y, T0) before the size update (ReactingParcel).
        double cp = 0;
        for (int i = 0; i < K.nL; ++i) cp += double(YL[i]) * liq.p[i].Cp(T0);
        Cp = scalar(cp);
    }
    if (K.constantVolume)
        rhoP = scalar(mass1 / (pi / 6.0 * (d0 * d0 * d0)));
    else
        d = scalar(std::cbrt(mass1 / double(rhoP) * 6.0 / pi));
    if (!multi && double(np0) * mass1 < K.minParcelMass) {
        res.keep = false;
        if (S) {
            // ReactingParcel: absorb the parcel (Y as updated).
            const double dm = double(np0) * mass0;
            for (int i = 0; i < K.nL; ++i) {
                const double dmi = dm * double(YL[i]);
                S->m[i] = dmi;
                S->hs += dmi * double(K.gas.sp[K.gidL[i]].Hs(scalar(pc), scalar(T0)));
            }
            S->U = scalar(dm) * U0;
            res.phaseChangeMass += double(np0) * mass1;
        }
        return res;
    }
    if (K.bird) {
        // ReactingParcel::correctSurfaceValues at the surface temperature.
        double sumCs = 0;
        for (int i = 0; i < K.gas.n; ++i) sumCs += Cs[i];
        if (!(sumCs < kThermoSmall)) {
            const int n = K.gas.n;
            const double Tsv = sv.Ts;
            double Xinf[kMaxCarrierSpecies];
            double sx = 0;
            for (int i = 0; i < n; ++i) {
                Xinf[i] = double(K.gas.Y[i][cell]) / double(K.gas.sp[i].W);
                sx += Xinf[i];
            }
            for (int i = 0; i < n; ++i) Xinf[i] /= sx;
            double q = sumCs * K.pcs.RR * T0 / pc;
            if (q > 1.0) q = 1.0;
            const double Xsff = 1.0 - q;
            const double CsTot = pc / (K.pcs.RR * T0);
            double Xs[kMaxCarrierSpecies], Ys[kMaxCarrierSpecies];
            double sX = 0, sY = 0;
            for (int i = 0; i < n; ++i) {
                const double Csi = Cs[i] + Xsff * Xinf[i] * CsTot;
                Xs[i] = (2.0 * Csi + Xinf[i] * CsTot) / 3.0;
                Ys[i] = Xs[i] * double(K.gas.sp[i].W);
            }
            for (int i = 0; i < n; ++i) sX += Xs[i];
            for (int i = 0; i < n; ++i) Xs[i] /= sX;
            for (int i = 0; i < n; ++i) sY += Ys[i];
            for (int i = 0; i < n; ++i) Ys[i] /= sY;
            double rhos = 0, mus = 0, kappas = 0, Cps = 0, sumYiSqrtW = 0, sumYiCbrtW = 0;
            for (int i = 0; i < n; ++i) {
                const thermo::ThermoProperties& sp = K.gas.sp[i];
                const double W = sp.W;
                const double sqrtW = std::sqrt(W), cbrtW = std::cbrt(W);
                rhos += Xs[i] * W;
                mus += Ys[i] * sqrtW * double(sp.mu(scalar(pc), scalar(Tsv)));
                kappas += Ys[i] * cbrtW * double(sp.kappa(scalar(pc), scalar(Tsv)));
                Cps += Xs[i] * double(sp.Cp(scalar(pc), scalar(Tsv)));
                sumYiSqrtW += Ys[i] * sqrtW;
                sumYiCbrtW += Ys[i] * cbrtW;
            }
            if (Cps < kThermoRootVSmall) Cps = kThermoRootVSmall;
            rhos *= pc / (K.pcs.RR * Tsv);
            if (rhos < kThermoRootVSmall) rhos = kThermoRootVSmall;
            mus /= sumYiSqrtW;
            if (mus < kThermoRootVSmall) mus = kThermoRootVSmall;
            kappas /= sumYiCbrtW;
            if (kappas < kThermoRootVSmall) kappas = kThermoRootVSmall;
            sv.rhos = rhos;
            sv.mus = mus;
            sv.kappas = kappas;
            sv.Pr = Cps * mus / kappas;
        }
    }
    Res = parcelRe(scalar(sv.rhos), U0, Uc, d, scalar(sv.mus));
    const double htc = K.heatTransfer ? htcRanzMarshall(double(d), Res, sv.Pr, sv.kappas, NCpW, K.bird) : 0.0;
    const HeatTransferResult ht = heatTransfer(T0, double(Cp), double(d), double(rhoP), Tc, dt, htc, Sh, K.TMin, K.TMax,
                                               K.integT, K.heatTransfer);
    T = scalar(ht.T);
    if (multi) {
        // CpEff(pc, new T): the liquid phase only (gas and solid components
        // are refused for now).
        double cpl = 0;
        for (int i = 0; i < K.nL; ++i) cpl += double(YL[i]) * liq.p[i].Cp(double(T));
        Cp = scalar(double(Y[K.idL]) * cpl);
    } else {
        double cp = 0;
        for (int i = 0; i < K.nL; ++i) cp += double(YL[i]) * liq.p[i].Cp(T0);
        Cp = scalar(cp);
    }
    const VelocityUpdate vu = calcVelocity(Up, Uc, scalar(mass1), d, rhoP, scalar(rhoc), scalar(sv.mus), scalar(Res),
                                           dt, dragModel, ac, grav, g, integ);
    Up = Up + vu.deltaU;
    // calcVelocity: constrainDirection of the new velocity (2-D meshes).
    if (geomD[3] < 3) {
        if (geomD[0] == -1) Up.x = 0;
        if (geomD[1] == -1) Up.y = 0;
        if (geomD[2] == -1) Up.z = 0;
    }
    if (S) {
        // Mass lost to the carrier with its momentum and enthalpy (gas
        // components: no devolatilisation or surface reactions yet), then
        // the momentum and heat transfer. OpenFOAM's U0 is a reference to
        // the parcel velocity, so the mass carries the new velocity.
        Vec3 Ut{0, 0, 0};
        double hs = 0;
        for (int i = 0; i < K.nG; ++i) {
            const double dm = 0;
            S->m[i] = dm;
            Ut = Ut + scalar(dm) * Up;
            hs += dm * double(K.gas.sp[K.gidG[i]].Hs(scalar(pc), scalar(T0)));
        }
        for (int i = 0; i < K.nL; ++i) {
            const double dm = double(np0) * dMassPC[i];
            S->m[K.nG + i] = dm;
            Ut = Ut + scalar(dm) * Up;
            hs += dm * double(K.gas.sp[K.gidL[i]].Hs(scalar(pc), scalar(T0)));
        }
        // calcVelocity: dUTrans = -massEff*deltaUcp (constrained), Spu = dt*Sp.
        Vec3 dUTrans = Vec3{} - scalar(mass1) * (vu.deltaU - vu.ancp * dt);
        if (geomD[3] < 3) {
            if (geomD[0] == -1) dUTrans.x = 0;
            if (geomD[1] == -1) dUTrans.y = 0;
            if (geomD[2] == -1) dUTrans.z = 0;
        }
        S->U = Ut + np0 * dUTrans;
        S->UCoeff = double(np0) * double(dt * vu.Sp);
        S->hs = hs + double(np0) * ht.dhsTrans;
        S->hsCoeff = double(np0) * ht.Sph;
    }
    return res;
}

// SprayParcel::calc around ReactingParcel::calc: the liquids' properties
// at the cell pressure and the parcel temperature (and the maximum parcel
// temperature from the mixture's critical / boiling point), then after the
// reacting step the stripped mass, the new liquid properties, the diameter
// change of the density change, and the breakup model.
VELA_HD inline ReactingStepResult sprayStep(const ReactingKernel& K, label cell, scalar dt, scalar rhoc, const Vec3& Uc,
                                            scalar muc, scalar& np, scalar& d, scalar& rhoP, scalar& T, scalar& Cp,
                                            scalar* Y, scalar* sp, Vec3& Up, int dragModel, scalar ac, bool grav,
                                            const Vec3& g, int integ, ReactingSources* S, const int* geomD) {
    const double pi = 3.14159265358979323846;
    const thermo::LiquidMixtureView& liq = *K.liq;
    double pc = K.pc[cell];
    if (pc < K.pMin) pc = K.pMin;
    double Yl[thermo::kMaxLiquids] = {}, X[thermo::kMaxLiquids] = {};
    for (int i = 0; i < K.nL; ++i) Yl[i] = Y[K.offL + i];
    liq.X(Yl, X);
    double TMax = liq.Tc(X);
    const double T0 = T;
    if (liq.pv(pc, T0, X) >= pc * 0.999) TMax = liq.pvInvert(pc, X);
    Cp = scalar(liq.Cp(pc, T0, X));
    sp[spSigma] = scalar(liq.sigma(pc, T0, X));
    const double rho0 = double(scalar(liq.rho(pc, T0, X)));
    rhoP = scalar(rho0);
    const double dd0 = d;
    const double mass0 = rho0 * (pi / 6.0 * (dd0 * dd0 * dd0));
    sp[spMu] = scalar(liq.mu(pc, T0, X));
    ReactingKernel K2 = K;
    K2.TMax = TMax;
    const ReactingStepResult res =
        reactingStep(K2, cell, dt, rhoc, Uc, muc, np, d, rhoP, T, Cp, Y, Up, dragModel, ac, grav, g, integ, S, geomD);
    if (!res.keep) return res;
    {
        const double dd = d;
        const double mass = double(rhoP) * (pi / 6.0 * (dd * dd * dd));
        const double ms = sp[spMs];
        sp[spMs] = scalar(ms - ms * (mass0 - mass) / mass0);
    }
    const double T1 = T;
    for (int i = 0; i < K.nL; ++i) Yl[i] = Y[K.offL + i];
    liq.X(Yl, X);
    Cp = scalar(liq.Cp(pc, T1, X));
    const double sigma = double(scalar(liq.sigma(pc, T1, X)));
    sp[spSigma] = scalar(sigma);
    const double rho1 = double(scalar(liq.rho(pc, T1, X)));
    rhoP = scalar(rho1);
    sp[spMu] = scalar(liq.mu(pc, T1, X));
    d = scalar(double(d) * std::cbrt(rho0 / rho1));
    if (K.breakup == 1) {
        // calcBreakup: the gas at the average temperature, the momentum
        // relaxation time of the (coupled and non-coupled) forces, then
        // ReitzDiwakar::update.
        double Tc = K.corrected ? K.TcCorr : double(K.Tc[cell]);
        if (Tc < K.TMin) Tc = K.TMin;
        const double Wc = double(rhoc) * K.pcs.RR * Tc / pc;
        const double R = K.pcs.RR / Wc;
        const double Tav = (2.0 * double(T) + Tc) / 3.0;
        const double rhoAv = pc / (R * Tav);
        const double muAv = muc;
        const Vec3 Urel = Up - Uc;
        const double Urmag = std::sqrt(double(dotOF(Urel, Urel)));
        const double Re = double(parcelRe(scalar(rhoAv), Up, Uc, d, scalar(muAv)));
        const double dd = d;
        const double mass = rho1 * (pi / 6.0 * (dd * dd * dd));
        double SpC = 0;
        if (dragModel == 1) SpC = SpC + mass * 0.75 * muAv * double(CdReSphere(scalar(Re))) / (rho1 * (dd * dd));
        const double SpN = 0;
        sp[spTMom] = scalar(mass / (SpC + SpN + 1e-150));
        const double d1 = dd;
        double dn = dd;
        const double nuc = muAv / rhoAv;
        const double We = 0.5 * rhoAv * (Urmag * Urmag) * dn / sigma;
        const double Re2 = Urmag * dn / nuc;
        if (We > K.Cbag) {
            if (We > K.Cstrip * std::sqrt(Re2)) {
                const double a = 2.0 * K.Cstrip * sigma;
                const double dStrip = (a * a) / (rhoAv * (Urmag * Urmag * Urmag) * muAv);
                const double tauStrip = K.Cs * dn * std::sqrt(rho1 / rhoAv) / Urmag;
                const double fraction = dt / tauStrip;
                dn = (fraction * dStrip + dn) / (1.0 + fraction);
            } else {
                const double dBag = 2.0 * K.Cbag * sigma / (rhoAv * (Urmag * Urmag));
                const double tauBag = K.Cb * dn * std::sqrt(rho1 * dn / sigma);
                const double fraction = dt / tauBag;
                dn = (fraction * dBag + dn) / (1.0 + fraction);
            }
            const double q = d1 / dn;
            np = scalar(double(np) * (q * q * q));
        }
        d = scalar(dn);
    }
    return res;
}

}  // namespace

static void pushNewParcel(HostParcels& h, const TrackState& s, const Vec3& U, scalar d, scalar rho, scalar nP,
                          label oid, label tid) {
    h.state.push_back(s);
    h.U.push_back(U);
    h.f.push_back(Vec3{0, 0, 0});
    h.angularMomentum.push_back(Vec3{0, 0, 0});
    h.torque.push_back(Vec3{0, 0, 0});
    h.UCorrect.push_back(Vec3{0, 0, 0});
    h.d.push_back(d);
    h.rho.push_back(rho);
    h.nParticle.push_back(nP);
    h.age.push_back(0);
    h.T.push_back(0);
    h.Cp.push_back(0);
    h.mass0.push_back(0);
    h.Y.insert(h.Y.end(), static_cast<std::size_t>(h.nY), scalar(0));
    if (h.nSpray) {
        // SprayParcel's constructor: d0 = d, injector 1, tMom GREAT.
        scalar sp[kSprayFields] = {};
        sp[spD0] = d;
        sp[spInjector] = 1;
        sp[spTMom] = static_cast<scalar>(std::numeric_limits<scalar>::digits > 30 ? 1e15 : 1e6);  // GREAT
        h.spray.insert(h.spray.end(), sp, sp + kSprayFields);
    }
    h.origId.push_back(oid);
    h.origProc.push_back(static_cast<label>(parallel::active() ? parallel::myRank() : 0));
    h.typeId.push_back(tid);
    h.active.push_back(1);
    h.nPair.push_back(0);
    h.nWall.push_back(0);
    h.pairId.insert(h.pairId.end(), kPairRecords, -1);
    h.pairData.insert(h.pairData.end(), kPairRecords, Vec3{0, 0, 0});
    h.wallPRel.insert(h.wallPRel.end(), kWallRecords, Vec3{0, 0, 0});
    h.wallData.insert(h.wallData.end(), kWallRecords, Vec3{0, 0, 0});
}

bool KinematicCloud::needsPointValues(const std::string& field) const {
    if (field == "rho") return interpRho_ == 1;
    if (field == "U") return interpU_ == 1;
    if (field == "mu") return interpMu_ == 1;
    return false;
}

void KinematicCloud::setParcelThermo(HostParcels& h, std::size_t k) const {
    // ThermoCloud: T0, Cp0; ReactingCloud: Y = YMixture0, mass0 = mass;
    // ReactingMultiphaseCloud: the phases' Y0.
    const ReactingSettings& r = reacting_;
    h.T[k] = static_cast<scalar>(r.T0);
    h.Cp[k] = static_cast<scalar>(r.Cp0);
    const std::size_t nY = static_cast<std::size_t>(h.nY);
    scalar* Y = h.Y.data() + k * nY;
    if (r.kind == CloudKind::reacting) {
        for (std::size_t i = 0; i < r.phases[0].Y0.size(); ++i) Y[i] = static_cast<scalar>(r.phases[0].Y0[i]);
    } else {
        for (int j = 0; j < 3; ++j) Y[j] = static_cast<scalar>(r.YMixture0[static_cast<std::size_t>(j)]);
        for (int ph = 0; ph < 3; ++ph) {
            const CompositionPhase& p = r.phases[static_cast<std::size_t>(ph)];
            const int o = r.phaseOffset(ph);
            for (std::size_t i = 0; i < p.Y0.size(); ++i)
                Y[static_cast<std::size_t>(o) + i] = static_cast<scalar>(p.Y0[i]);
        }
    }
    const double d = h.d[k];
    h.mass0[k] = static_cast<scalar>(double(h.rho[k]) * (3.14159265358979323846 / 6.0 * (d * d * d)));
}

KinematicCloud::SprayLiquid KinematicCloud::sprayLiquid(double pc, double T) const {
    // liquidMixtureProperties Cp, rho, sigma and mu at the parcel's initial
    // composition (SprayCloud::setParcelThermoProperties).
    const thermo::LiquidMixtureView lv = thermo::mixtureView(reacting_.liquids);
    double Y[thermo::kMaxLiquids] = {}, X[thermo::kMaxLiquids] = {};
    const std::vector<double>& Y0 = reacting_.phases[0].Y0;
    for (std::size_t i = 0; i < Y0.size(); ++i) Y[i] = double(static_cast<scalar>(Y0[i]));
    lv.X(Y, X);
    SprayLiquid r;
    r.Cp = lv.Cp(pc, T, X);
    r.rho = lv.rho(pc, T, X);
    r.sigma = lv.sigma(pc, T, X);
    r.mu = lv.mu(pc, T, X);
    return r;
}

void KinematicCloud::setThermoCarrier(const Array<scalar>* T, const Array<scalar>* Cp, const Array<scalar>* kappa,
                                      const Array<scalar>* p, const std::vector<std::string>& species,
                                      const std::vector<thermo::ThermoProperties>& speciesProps,
                                      const std::vector<const Array<scalar>*>& Y) {
    Tc_ = T;
    Cpc_ = Cp;
    kappac_ = kappa;
    pc_ = p;
    if (species.size() > static_cast<std::size_t>(kMaxCarrierSpecies))
        refuse("species", "cloud " + name_ + ": more than " + std::to_string(kMaxCarrierSpecies) + " carrier species");
    nCarrier_ = static_cast<int>(species.size());
    carrierNames_ = species;
    carrierProps_.assign(speciesProps);
    carrierYFields_ = Y;
    carrierYPtrs_.clear();
    for (const Array<scalar>* a : Y) carrierYPtrs_.push_back(a->data());
    carrierY_.assign(carrierYPtrs_);
    mapCarrierSpecies(reacting_, species, "constant/" + name_ + "Properties");
    liquidView_.assign(std::vector<thermo::LiquidMixtureView>{thermo::mixtureView(reacting_.liquids)});
}

void KinematicCloud::readProperties() {
    const std::string file = case_.constantDir() + "/" + name_ + "Properties";
    io::ParseOptions po;
    po.caseDir = case_.dir();
    const io::Dictionary dict = io::readDictionary(file, po);
    const std::string rel = "constant/" + name_ + "Properties";
    // OpenFOAM Foundation: the cloud type (the solver picks the kind).
    if (const io::Entry* t = dict.findEntry("type")) {
        t->markUsed();
        foundation_ = true;
        if (parallel::active())
            refuse("parallel", rel + ": OpenFOAM 13 clouds in decomposed (-parallel) runs are not supported yet");
        // MomentumCloud: rndGen_(0), stdNormal_(rndGen_.generator()).
        rnd13_ = Random13(0);
        stdNormal13_ = rnd13_.generator();
    }
    const io::Dictionary& sol = dict.subDict("solution");
    active_ = sol.getOrDefault<bool>("active", true);
    if (!active_) {
        // OpenFOAM reads nothing else of an inactive cloud (no models).
        coupled_ = false;
        return;
    }
    coupled_ = sol.get<bool>("coupled");
    if (coupled_) {
        // sourceTerms schemes: U semiImplicit|explicit <relaxation>.
        const io::Dictionary& sch = sol.subDict("sourceTerms").subDict("schemes");
        const bool thermoCloud = reacting_.kind != CloudKind::kinematic;
        for (const std::string& k : sch.keys()) {
            if (thermoCloud && k == "radiation") continue;
            if (k != "U" && !(thermoCloud && (k == "rho" || k == "Yi" || k == "h")))
                refuse("sourceTerms", rel + ": source term scheme for " + k + " (a kinematic cloud has U only)");
            const io::TokenList& t = sch.lookupStream(k);
            const std::string scheme = t.empty() ? "" : io::toString(io::TokenList(t.begin(), t.begin() + 1));
            if (scheme != "semiImplicit" && scheme != "explicit")
                throw std::runtime_error(rel + ": sourceTerms schemes " + k + ": semiImplicit or explicit expected");
            const bool semi = scheme == "semiImplicit";
            const double coeff = t.size() > 1 ? std::stod(io::toString(io::TokenList(t.begin() + 1, t.end()))) : 1.0;
            if (k == "U") {
                semiImplicitU_ = semi;
                sourceCoeffU_ = coeff;
            } else if (k == "h") {
                semiImplicitH_ = semi;
                sourceCoeffH_ = coeff;
            } else if (k == "rho") {
                semiImplicitRho_ = semi;
                sourceCoeffRho_ = coeff;
            } else {
                semiImplicitYi_ = semi;
            }
        }
    }
    if (reacting_.kind != CloudKind::kinematic) {
        // OpenFOAM Foundation: constant/physicalProperties.
        const std::string tf = std::filesystem::exists(case_.constantDir() + "/thermophysicalProperties")
                                   ? "/thermophysicalProperties"
                                   : "/physicalProperties";
        const io::Dictionary thermoDict = io::readDictionary(case_.constantDir() + tf, po);
        reacting_ = readReactingSettings(reacting_.kind, dict, thermoDict, rel, reacting_.spray);
    }
    transient_ = sol.getOrDefault<bool>("transient", true);
    if (!transient_) refuse("transient", rel + ": steady-state clouds are not supported yet");
    cellValueSourceCorrection_ = coupled_ && sol.getOrDefault<bool>("cellValueSourceCorrection", false);
    if (cellValueSourceCorrection_) cellV_.assign(mesh_.geometry().cellVolumes);
    maxCo_ = static_cast<scalar>(sol.getOrDefault<double>("maxCo", 0.3));
    {
        const io::Dictionary* is = sol.findDict("interpolationSchemes");
        const std::string sfx = phase_.empty() ? "" : "." + phase_;
        interpRho_ = interpolationKind(is, "rho" + sfx, rel);
        interpU_ = interpolationKind(is, "U" + sfx, rel);
        // OpenFOAM Foundation names the carrier viscosity mu in every cloud.
        const std::string muName =
            reacting_.kind != CloudKind::kinematic && !(is && is->found("mu" + sfx)) ? "thermo:mu" : "mu";
        interpMu_ = interpolationKind(is, muName + sfx, rel);
        if (reacting_.kind != CloudKind::kinematic) {
            for (const char* f : {"T", "Cp", "kappa", "p"})
                if (interpolationKind(is, f, rel) != 0)
                    refuse("interpolationSchemes",
                           rel + ": thermo clouds support cell interpolation of " + std::string(f) + " only (for now)");
            if (interpRho_ != 0 || interpMu_ != 0)
                refuse("interpolationSchemes", rel + ": thermo clouds support cell interpolation of rho and mu only");
        }
        const io::Dictionary* ig = sol.findDict("integrationSchemes");
        const std::string u = ig ? ig->getOrDefault<std::string>("U", "Euler") : "Euler";
        if (u == "Euler")
            integration_ = 0;
        else if (u == "analytical")
            integration_ = 1;
        else
            refuse("integrationSchemes", rel + ": integration scheme " + u + " (Euler, analytical)");
    }
    {
        const io::Dictionary& cp = dict.subDict("constantProperties");
        rho0_ = static_cast<scalar>(cp.get<double>("rho0"));
        rhoMin_ = static_cast<scalar>(cp.getOrDefault<double>("rhoMin", 1e-15));
        parcelTypeId_ = cp.getOrDefault<label>("parcelTypeId", -1);
        alphaMax_ = static_cast<scalar>(cp.getOrDefault<double>("alphaMax", 1.0));
        for (const char* k : {"youngsModulus", "poissonsRatio", "minParcelMass", "constantVolume"}) cp.findEntry(k);
    }
    const io::Dictionary& sm = dict.subDict("subModels");
    {
        // particleForces: a list of names or sub-dictionaries.
        const io::Dictionary& pf = sm.subDict("particleForces");
        for (const std::string& k : pf.keys()) {
            int model = 0;
            if (k == "sphereDrag") model = 1;
            if (k == "ErgunWenYuDrag") model = 2;
            if (k == "WenYuDrag") model = 3;
            if (k == "PlessisMasliyahDrag") model = 4;
            if (model) {
                if (dragModel_) refuse("particleForces", rel + ": more than one drag force is not supported yet");
                dragModel_ = model;
                if (model >= 2) alphacName_ = pf.subDict(k).get<std::string>("alphac");
            } else if (k == "gravity") {
                gravity_ = true;
            } else {
                refuse("particleForces", rel + ": particle force " + k +
                                             " is not supported yet (sphereDrag, ErgunWenYuDrag, WenYuDrag, "
                                             "PlessisMasliyahDrag, gravity)");
            }
        }
    }
    auto noneModel = [&](const char* key) {
        const std::string v = sm.getOrDefault<std::string>(key, "none");
        if (v != "none") refuse(key, rel + ": " + key + " " + v + " is not supported yet (none)");
    };
    noneModel("dispersionModel");
    noneModel("surfaceFilmModel");
    noneModel("stochasticCollisionModel");
    if (!mppicCloud_) {
        // A CollidingCloud (DPMFoam, icoUncoupledKinematicParcelFoam); an
        // MPPIC cloud has no collision model.
        const std::string cm = sm.getOrDefault<std::string>("collisionModel", "none");
        if (cm == "pairCollision") {
            if (parallel::active())
                refuse("parallel", rel +
                                       ": pairCollision in decomposed (-parallel) runs is not supported yet "
                                       "(collisions with the parcels of neighbouring processors)");
            const io::Dictionary& cp = dict.subDict("constantProperties");
            collision_ = std::make_unique<PairCollision>(sm.subDict("pairCollisionCoeffs"), mesh_,
                                                         static_cast<scalar>(cp.get<double>("youngsModulus")),
                                                         static_cast<scalar>(cp.get<double>("poissonsRatio")), rel);
        } else if (cm != "none") {
            refuse("collisionModel", rel + ": collision model " + cm + " is not supported yet (none, pairCollision)");
        }
    }
    if (mppicCloud_ && parallel::active())
        refuse("parallel", rel + ": MPPIC clouds in decomposed (-parallel) runs are not supported yet");
    if (const io::Dictionary* cf = dict.findDict("cloudFunctions"); cf && !cf->keys().empty())
        refuse("cloudFunctions", rel + ": cloud functions are not supported yet");

    // Patch interaction.
    const PolyMesh& pm = mesh_.mesh();
    const std::size_t np = pm.patches.size();
    rulesHost_.assign(np, PatchRule{});
    groupNames_.clear();
    for (std::size_t i = 0; i < np; ++i) {
        const std::string& t = pm.patches[i].type;
        rulesHost_[i].wall = t == "wall";
        rulesHost_[i].constraint = t == "empty" || t == "processor" || t == "symmetry" || t == "symmetryPlane" ||
                                   t == "wedge" || t.rfind("cyclic", 0) == 0 || t.rfind("processor", 0) == 0;
        rulesHost_[i].transfer = t == "processor" ? 1 : 0;
        if (t == "processorCyclic")
            refuse("parallel", "cloud " + name_ + ": patch " + pm.patches[i].name +
                                   ": parcels crossing processorCyclic patches are not supported yet");
    }
    if (parallel::active()) procPatches_ = parallel::processorPatches(pm, case_.meshExtras());
    auto interactionKind = [&](const std::string& type, const std::string& where) {
        if (type == "rebound") return 2;
        if (type == "stick") return 1;
        if (type == "escape") return 0;
        if (type == "none") return 3;
        refuse(where, rel + ": interaction type " + type + " (rebound, stick, escape, none)");
    };
    const std::string pim = sm.get<std::string>("patchInteractionModel");
    if (pim == "standardWallInteraction") {
        interactionModel_ = pim;
        const io::Dictionary& cd = sm.subDict("standardWallInteractionCoeffs");
        const int kind = interactionKind(cd.get<std::string>("type"), "standardWallInteraction");
        scalar e = 1, mu = 0;
        if (kind == 2) {
            e = static_cast<scalar>(cd.getOrDefault<double>("e", 1.0));
            mu = static_cast<scalar>(cd.getOrDefault<double>("mu", 0.0));
        }
        // Statistics for every patch but the processor patches (which come
        // last); only walls are handled.
        for (std::size_t i = 0; i < np; ++i) {
            if (rulesHost_[i].transfer) continue;
            groupNames_.push_back(pm.patches[i].name);
            PatchRule& r = rulesHost_[i];
            r.group = static_cast<int>(i);
            if (!r.wall) continue;
            r.handled = 1;
            r.kind = kind;
            r.e = e;
            r.mu = mu;
        }
    } else if (pim == "localInteraction") {
        interactionModel_ = pim;
        const io::Dictionary& cd = sm.subDict("localInteractionCoeffs");
        if (cd.getOrDefault<bool>("writeFields", false))
            refuse("writeFields", rel + ": localInteraction writeFields is not supported yet");
        if (cd.getOrDefault<bool>("outputByInjectorId", false))
            refuse("outputByInjectorId", rel + ": localInteraction outputByInjectorId is not supported yet");
        const io::Entry* pe = cd.findEntry("patches");
        if (!pe || !pe->isStream()) throw std::runtime_error(rel + ": localInteractionCoeffs patches ( ... ) expected");
        const std::string text = io::toString(pe->stream());
        const auto a = text.find('('), b = text.rfind(')');
        if (a == std::string::npos || b == std::string::npos || b < a)
            throw std::runtime_error(rel + ": localInteractionCoeffs patches ( <patch> { type ...; } ... ) expected");
        const io::Dictionary list = io::parseDictionary(text.substr(a + 1, b - a - 1), cd.path() + "/patches");
        // patchInteractionDataList: one entry per item, in order; a patch
        // takes the first item that names it.
        for (const io::Entry* e : list.entries()) {
            if (!e->isDict()) continue;
            const io::Dictionary& d = e->dict();
            const int group = static_cast<int>(groupNames_.size());
            groupNames_.push_back(e->keyword());
            const int kind = interactionKind(d.get<std::string>("type"), "localInteraction");
            scalar ev = 1, muv = 0;
            if (kind == 2) {
                ev = static_cast<scalar>(d.get<double>("e"));
                muv = static_cast<scalar>(d.get<double>("mu"));
            } else {
                (void)d.getOrDefault<double>("e", 1.0);
                (void)d.getOrDefault<double>("mu", 0.0);
            }
            bool any = false;
            for (std::size_t i = 0; i < np; ++i) {
                if (!e->matches(pm.patches[i].name) && pm.patches[i].name != e->keyword()) continue;
                any = true;
                PatchRule& r = rulesHost_[i];
                if (r.handled) continue;
                r.handled = 1;
                r.kind = kind;
                r.e = ev;
                r.mu = muv;
                r.group = group;
            }
            if (!any)
                io::notices().approximated(rel, "localInteractionCoeffs/patches/" + e->keyword(),
                                           "no patch matches " + e->keyword() + " (ignored, as in OpenFOAM)");
        }
    } else if (pim != "none") {
        refuse("patchInteractionModel", rel + ": patch interaction model " + pim +
                                            " is not supported yet (standardWallInteraction, localInteraction, none)");
    }
    stickMass_.assign(groupNames_.size(), WriteSum{});
    escapeMass_.assign(groupNames_.size(), WriteSum{});
    stickN_.assign(groupNames_.size(), 0);
    escapeN_.assign(groupNames_.size(), 0);
    rules_.assign(rulesHost_);

    // Injection (the models' constructors run in dictionary order and the
    // size distributions of manualInjection draw from the cloud's random
    // numbers there).
    // KinematicCloud::rndGen: seeded with the processor number.
    rnd_.reset(parallel::active() ? static_cast<std::uint32_t>(parallel::myRank()) : 0u);
    const io::Dictionary& inj = sm.subDict("injectionModels");
    for (const std::string& k : inj.keys()) readInjector(rel, k, inj.subDict(k));
    if (mppicCloud_) mppic_ = std::make_unique<MPPIC>(dict, mesh_, rel, name_, g_, rnd_);
}

void KinematicCloud::move(ParcelArrays& P, scalar trackTime, bool /*injection*/, bool correct,
                          const Array<scalar>* trackTimes) {
    const label n = P.size();
    if (n == 0) return;
    const TrackMeshView m = mesh_.view();
    TrackState* st = P.state.data();
    Vec3* U = P.U.data();
    scalar* dP = P.d.data();
    scalar* rhoPcl = P.rho.data();
    // Thermo / reacting parcels.
    const bool thermoCloud = reacting_.kind != CloudKind::kinematic;
    ReactingKernel RK;
    int nSrcM = 0;
    scalar* Tp = nullptr;
    scalar* Cpp = nullptr;
    scalar* Yp = nullptr;
    scalar* pcMass = nullptr;
    if (thermoCloud) {
        if (!Tc_ || !Cpc_ || !kappac_ || !pc_)
            throw std::logic_error("cloud " + name_ + ": thermo carrier fields not set");
        const ReactingSettings& r = reacting_;
        RK.kind = int(r.kind);
        RK.Tc = Tc_->data();
        RK.Cpc = Cpc_->data();
        RK.kappac = kappac_->data();
        RK.pc = pc_->data();
        RK.gas.n = nCarrier_;
        RK.gas.sp = carrierProps_.data();
        {
            bool same = carrierYPtrs_.size() == carrierYFields_.size();
            for (std::size_t k = 0; same && k < carrierYFields_.size(); ++k)
                same = carrierYPtrs_[k] == carrierYFields_[k]->data();
            if (!same) {
                carrierYPtrs_.clear();
                for (const Array<scalar>* a : carrierYFields_) carrierYPtrs_.push_back(a->data());
                carrierY_.assign(carrierYPtrs_);
            }
        }
        RK.gas.Y = carrierY_.data();
        RK.liq = liquidView_.data();
        RK.pcs = r.phaseChange;
        RK.TMin = r.TMin;
        RK.TMax = r.TMax;
        RK.pMin = r.pMin;
        RK.minParcelMass = r.minParcelMass;
        RK.constantVolume = r.constantVolume;
        RK.heatTransfer = r.heatTransfer;
        RK.integT = r.integT;
        RK.nY = r.nY();
        RK.idG = r.idGas;
        RK.idL = r.idLiquid;
        RK.idS = r.idSolid;
        if (r.kind == CloudKind::reactingMultiphase) {
            RK.offG = r.phaseOffset(r.idGas);
            RK.offL = r.phaseOffset(r.idLiquid);
            RK.offS = r.phaseOffset(r.idSolid);
            RK.nG = static_cast<int>(r.phases[static_cast<std::size_t>(r.idGas)].names.size());
            RK.nS = static_cast<int>(r.phases[static_cast<std::size_t>(r.idSolid)].names.size());
        }
        RK.nL = r.idLiquid >= 0 ? static_cast<int>(r.phases[static_cast<std::size_t>(r.idLiquid)].names.size()) : 0;
        RK.spray = r.spray;
        RK.bird = r.heatTransfer && r.bird;
        if (RK.bird) {
            const CompositionPhase& lp = r.phases[static_cast<std::size_t>(r.idLiquid)];
            for (std::size_t k = 0; k < lp.names.size(); ++k) {
                RK.cidL[k] = lp.carrierIds[k];
                if (RK.cidL[k] < 0)
                    refuse("BirdCorrection", "cloud " + name_ + ": liquid " + lp.names[k] +
                                                 " is not a carrier specie (the Bird correction needs it)");
            }
        }
        RK.breakup = r.breakup;
        RK.Cbag = r.Cbag;
        RK.Cb = r.Cb;
        RK.Cstrip = r.Cstrip;
        RK.Cs = r.Cs;
        if (coupled_) {
            auto gids = [&](int ph, int* out, int nMax) {
                if (ph < 0) return 0;
                const CompositionPhase& c = r.phases[static_cast<std::size_t>(ph)];
                const int nn = static_cast<int>(c.names.size());
                if (nn > nMax) throw std::runtime_error("cloud " + name_ + ": too many parcel components");
                for (int k = 0; k < nn; ++k) {
                    const int gid = c.carrierIds[static_cast<std::size_t>(k)];
                    if (gid < 0)
                        refuse("coupled", "cloud " + name_ + ": parcel component " +
                                              c.names[static_cast<std::size_t>(k)] +
                                              " is not a carrier specie (a coupled cloud gives its mass to the "
                                              "carrier)");
                    out[k] = gid;
                }
                return nn;
            };
            const int ng = r.kind == CloudKind::reactingMultiphase ? gids(r.idGas, RK.gidG, kMaxSrcM) : 0;
            const int nl = gids(r.kind == CloudKind::reactingMultiphase ? r.idLiquid : 0, RK.gidL, thermo::kMaxLiquids);
            if (ng + nl > kMaxSrcM)
                refuse("coupled", "cloud " + name_ + ": more than " + std::to_string(kMaxSrcM) +
                                      " gas and liquid parcel components");
            nSrcM = ng + nl;
            std::vector<int> mg;
            for (int k = 0; k < ng; ++k) mg.push_back(RK.gidG[k]);
            for (int k = 0; k < nl; ++k) mg.push_back(RK.gidL[k]);
            srcMGid_.assign(mg);
        }
        Tp = P.T.data();
        Cpp = P.Cp.data();
        Yp = P.Y.data();
        if (parcelPhaseChange_.size() != n) parcelPhaseChange_.resize(n);
        pcMass = parcelPhaseChange_.data();
    }
    const int nYp = P.nY;
    scalar* age = P.age.data();
    label* active = P.active.data();
    label* keep = P.keep.data();
    if (P.fate.size() != n) P.fate.resize(n);
    label* fate = P.fate.data();
    if (P.sysEscape.size() != n) P.sysEscape.resize(n);
    label* sysEsc = P.sysEscape.data();
    if (P.sw.size() != n) P.sw.resize(n);
    label* swp = P.sw.data();
    const bool coupled = coupled_;
    if (correct && P.UCorrect.size() != n) throw std::logic_error("KinematicCloud::move: no velocity corrections");
    const Vec3* UCorr = correct ? P.UCorrect.data() : nullptr;
    if (coupled && P.srcN.size() != n) {
        P.srcN.resize(n);
        P.srcCell.resize(n * kSourceSlots);
        P.srcU.resize(n * kSourceSlots);
        P.srcSp.resize(n * kSourceSlots);
    }
    const bool hSrc = coupled && thermoCloud;
    if (hSrc && (P.srcH.size() != n * kSourceSlots || P.nSrcM != nSrcM)) {
        P.srcH.resize(n * kSourceSlots);
        P.srcHc.resize(n * kSourceSlots);
        P.srcM.resize(n * kSourceSlots * (nSrcM > 0 ? nSrcM : 1));
        P.nSrcM = nSrcM;
    }
    scalar* srcH = hSrc ? P.srcH.data() : nullptr;
    scalar* srcHc = hSrc ? P.srcHc.data() : nullptr;
    scalar* srcM = hSrc ? P.srcM.data() : nullptr;
    label* srcN = coupled ? P.srcN.data() : nullptr;
    label* srcCell = coupled ? P.srcCell.data() : nullptr;
    Vec3* srcU = coupled ? P.srcU.data() : nullptr;
    scalar* srcSp = coupled ? P.srcSp.data() : nullptr;
    scalar* nPcl = P.nParticle.data();
    scalar* sprayP = P.nSpray ? P.spray.data() : nullptr;
    const bool sprayCloud = thermoCloud && reacting_.spray;
    if (sprayCloud && (!sprayP || P.spray.size() != n * kSprayFields))
        throw std::logic_error("cloud " + name_ + ": spray parcel data missing");
    const scalar* L = mesh_.cellLengthScale().data();
    const PatchRule* rules = rules_.data();
    const scalar* rc = rho_->data();
    const Vec3* uc = U_->data();
    const scalar* mc = mu_->data();
    const scalar* rp = rhoP_ ? rhoP_->data() : nullptr;
    const Vec3* up = UP_ ? UP_->data() : nullptr;
    const scalar* mp = muP_ ? muP_->data() : nullptr;
    const int iR = interpRho_, iU = interpU_, iM = interpMu_, integ = integration_;
    const int dragModel = dragModel_;
    const bool grav = gravity_;
    const scalar* alc = alphac_ ? alphac_->data() : nullptr;
    const Vec3 g = g_;
    const scalar maxCo = maxCo_, rhoMin = rhoMin_;
    const int nGD = mesh_.nGeometricD();
    const int gd0 = mesh_.geometricD()[0], gd1 = mesh_.geometricD()[1], gd2 = mesh_.geometricD()[2];
    const Vec3 mid = mesh_.boundsMidpoint();
    label* failed = failed_.data();
    parallel_for(1, VELA_LAMBDA(label) { failed[0] = 0; });
    const scalar* tts = trackTimes ? trackTimes->data() : nullptr;
    // cellValueSourceCorrection: one thread moves the parcels in order,
    // adding their momentum to the cells as it goes.
    const bool seq = coupled && cellValueSourceCorrection_ && !correct;
    const scalar* Vc = seq ? cellV_.data() : nullptr;
    Vec3* utS = seq ? UTrans_.data() : nullptr;
    scalar* ucS = seq ? UCoeff_.data() : nullptr;
    const bool seqT = seq && thermoCloud;
    scalar* hsS = seqT ? hsTrans_.data() : nullptr;
    scalar* hcS = seqT ? hsCoeff_.data() : nullptr;
    scalar* rtS = seqT ? rhoTrans_.data() : nullptr;
    const int* mGid = seqT ? srcMGid_.data() : nullptr;
    const int nCarr = seqT ? static_cast<int>(nCarrier_) : 0;
    const label nCellsK = mesh_.mesh().nCells;
    parallel_for(
        seq ? 1 : n, VELA_LAMBDA(label j) {
            for (label i = seq ? 0 : j; i < (seq ? n : j + 1); ++i) {
                const scalar tTime = tts ? tts[i] : trackTime;
                fate[i] = 0;
                sysEsc[i] = 0;
                swp[i] = 0;
                if (!keep[i]) continue;
                TrackState s = st[i];
                Vec3 Up = U[i];
                // tpCorrectTrack: the parcel moves with (1 - stepFraction)
                // UCorrect, the stepFraction being 0 here.
                const Vec3 U0 = Up;
                if (correct) Up = UCorr[i];
                scalar d = dP[i], rhoP = rhoPcl[i];
                scalar Tpar = thermoCloud ? Tp[i] : scalar(0), Cppar = thermoCloud ? Cpp[i] : scalar(0);
                if (thermoCloud) pcMass[i] = 0;
                bool isActive = active[i] != 0;
                bool keepP = true;
                bool ok = true;
                label nSysEsc = 0;
                int nSrc = 0;
                const scalar np0 = nPcl[i];
                scalar npCur = np0;  // spray parcels: breakup changes nParticle
                for (int iter = 0; keepP && s.stepFraction < 1 && iter < 1000000; ++iter) {
                    const scalar sfrac = s.stepFraction;
                    const Vec3 sv = tTime * Up;
                    const scalar l = L[s.cell];
                    // deviationFromMeshCentre: 2-D meshes
                    Vec3 dev{};
                    if (nGD <= 2) {
                        const Vec3 pos = position(m, s) - mid;
                        if (gd0 == -1) dev.x = pos.x;
                        if (gd1 == -1) dev.y = pos.y;
                        if (gd2 == -1) dev.z = pos.z;
                    }
                    scalar f = 1 - s.stepFraction;
                    f = f < maxCo ? f : maxCo;
                    {
                        const scalar ms = std::sqrt(dotOF(sv, sv));
                        const scalar den = kTrackSmall * l > ms ? kTrackSmall * l : ms;
                        const scalar lim = maxCo * l / den;
                        f = f < lim ? f : lim;
                    }
                    if (isActive)
                        trackToFace(m, s, f * sv - dev, f, ok);
                    else
                        s.stepFraction += f;
                    if (!ok) break;
                    const scalar dt = (s.stepFraction - sfrac) * tTime;
                    // The forces are switched off in the corrector moves.
                    if (!correct && dt > kRootVSmallS) {
                        // setCellValues
                        label tri[3];
                        faceTriIs(m, s.cell, s.tetFace, s.tetPt, tri);
                        const Bary& y = s.y;
                        scalar rhoc =
                            iR == 0 ? rc[s.cell]
                                    : ((rc[s.cell] * y.a + rp[tri[0]] * y.b) + rp[tri[1]] * y.c) + rp[tri[2]] * y.d;
                        if (rhoc < rhoMin) rhoc = rhoMin;
                        Vec3 Uc = iU == 0
                                      ? uc[s.cell]
                                      : ((uc[s.cell] * y.a + up[tri[0]] * y.b) + up[tri[1]] * y.c) + up[tri[2]] * y.d;
                        const scalar muc =
                            iM == 0 ? mc[s.cell]
                                    : ((mc[s.cell] * y.a + mp[tri[0]] * y.b) + mp[tri[1]] * y.c) + mp[tri[2]] * y.d;
                        // cellValueSourceCorrection: Uc += UTrans/(rhoc V)
                        // (KinematicParcel)
                        if (seq && !thermoCloud) Uc = Uc + utS[s.cell] / (rhoc * Vc[s.cell]);
                        if (thermoCloud) {
                            // ReactingParcel::cellValueSourceCorrection: only
                            // once the cell holds transferred mass, the carrier
                            // density, velocity, heat capacity and temperature
                            // with the sources so far mixed in.
                            ReactingKernel KC = RK;
                            if (seqT) {
                                const label c = s.cell;
                                double added = 0, maxM = 0;
                                for (int k = 0; k < nCarr; ++k) {
                                    const double dm = rtS[static_cast<std::size_t>(k) * nCellsK + c];
                                    const double am = dm < 0 ? -dm : dm;
                                    if (am > maxM) maxM = am;
                                    added += dm;
                                }
                                if (!(maxM < 1e-150)) {
                                    double TcK = RK.Tc[c];
                                    if (TcK < RK.TMin) TcK = RK.TMin;
                                    double pcK = RK.pc[c];
                                    if (pcK < RK.pMin) pcK = RK.pMin;
                                    const double massCell = double(rhoc) * Vc[c];
                                    rhoc = scalar(double(rhoc) + added / Vc[c]);
                                    const double massCellNew = massCell + added;
                                    const Vec3 Um = Uc * scalar(massCell) + utS[c];
                                    Uc = Um / scalar(massCellNew);
                                    double CpEff = 0;
                                    for (int k = 0; k < nCarr; ++k)
                                        CpEff += double(rtS[static_cast<std::size_t>(k) * nCellsK + c]) / added *
                                                 double(RK.gas.sp[k].Cp(scalar(pcK), scalar(TcK)));
                                    const double Cpc = (massCell * double(RK.Cpc[c]) + added * CpEff) / massCellNew;
                                    TcK += double(hsS[c]) / (Cpc * massCellNew);
                                    if (TcK < RK.TMin) TcK = RK.TMin;
                                    KC.corrected = true;
                                    KC.TcCorr = TcK;
                                    KC.CpcCorr = Cpc;
                                }
                            }
                            ReactingSources src;
                            const int geomD[4] = {gd0, gd1, gd2, nGD};
                            const ReactingStepResult rr =
                                sprayCloud ? sprayStep(KC, s.cell, dt, rhoc, Uc, muc, npCur, d, rhoP, Tpar, Cppar,
                                                       Yp + static_cast<std::size_t>(i) * nYp,
                                                       sprayP + static_cast<std::size_t>(i) * kSprayFields, Up,
                                                       dragModel, alc ? alc[s.cell] : scalar(1), grav, g, integ,
                                                       coupled ? &src : nullptr, geomD)
                                           : reactingStep(KC, s.cell, dt, rhoc, Uc, muc, np0, d, rhoP, Tpar, Cppar,
                                                          Yp + static_cast<std::size_t>(i) * nYp, Up, dragModel,
                                                          alc ? alc[s.cell] : scalar(1), grav, g, integ,
                                                          coupled ? &src : nullptr, geomD);
                            pcMass[i] += scalar(rr.phaseChangeMass);
                            if (seqT) {
                                // Sources go to the cell as the parcel moves.
                                const label c = s.cell;
                                utS[c] += src.U;
                                ucS[c] += scalar(src.UCoeff);
                                hsS[c] += scalar(src.hs);
                                hcS[c] += scalar(src.hsCoeff);
                                for (int k = 0; k < nSrcM; ++k)
                                    rtS[static_cast<std::size_t>(mGid[k]) * nCellsK + c] += scalar(src.m[k]);
                            } else if (coupled) {
                                if (nSrc < kSourceSlots) {
                                    const label at = i * kSourceSlots + nSrc;
                                    srcCell[at] = s.cell;
                                    srcU[at] = src.U;
                                    srcSp[at] = scalar(src.UCoeff);
                                    srcH[at] = scalar(src.hs);
                                    srcHc[at] = scalar(src.hsCoeff);
                                    for (int k = 0; k < nSrcM; ++k) srcM[at * nSrcM + k] = scalar(src.m[k]);
                                }
                                ++nSrc;
                            }
                            if (gd0 == -1 && nGD < 3) Up.x = 0;
                            if (gd1 == -1 && nGD < 3) Up.y = 0;
                            if (gd2 == -1 && nGD < 3) Up.z = 0;
                            if (!rr.keep) {
                                keepP = false;
                                isActive = false;
                            }
                        } else {
                            // calc: calcVelocity
                            const scalar mass = rhoP * (kPi / scalar(6) * (d * d * d));
                            const VelocityUpdate vu =
                                calcVelocity(Up, Uc, mass, d, rhoP, rhoc, muc, parcelRe(rhoc, Up, Uc, d, muc), dt,
                                             dragModel, alc ? alc[s.cell] : scalar(1), grav, g, integ);
                            const Vec3 deltaU = vu.deltaU;
                            const Vec3 ancp = vu.ancp;
                            const scalar Sp = vu.Sp;
                            const scalar massEff = mass;
                            Up = Up + deltaU;
                            // constrainDirection: empty directions
                            if (gd0 == -1 && nGD < 3) Up.x = 0;
                            if (gd1 == -1 && nGD < 3) Up.y = 0;
                            if (gd2 == -1 && nGD < 3) Up.z = 0;
                            if (coupled) {
                                // Momentum transfer to the carrier (calc).
                                const Vec3 deltaUcp = deltaU - ancp * dt;
                                Vec3 dUTrans = Vec3{} - massEff * deltaUcp;
                                if (gd0 == -1 && nGD < 3) dUTrans.x = 0;
                                if (gd1 == -1 && nGD < 3) dUTrans.y = 0;
                                if (gd2 == -1 && nGD < 3) dUTrans.z = 0;
                                if (seq) {
                                    utS[s.cell] += np0 * dUTrans;
                                    ucS[s.cell] += np0 * (dt * Sp);
                                } else if (nSrc < kSourceSlots) {
                                    const label at = i * kSourceSlots + nSrc;
                                    srcCell[at] = s.cell;
                                    srcU[at] = np0 * dUTrans;
                                    srcSp[at] = np0 * (dt * Sp);
                                }
                                ++nSrc;
                            }
                        }  // kinematic parcel
                    }
                    if (!correct) age[i] += dt;  // tpCorrectTrack restores the age
                    if (isActive && onFace(s) && keepP) {
                        // hitFace
                        if (onInternalFace(m, s)) {
                            changeCell(m, s);
                        } else if (onBoundaryFace(m, s)) {
                            s.tetFace = s.face;
                            const label patch = m.facePatch[s.face - m.nInternalFaces];
                            const PatchRule r = rules[patch];
                            if (r.transfer == 1) {
                                // hitProcessorPatch: the move continues on
                                // the neighbouring processor.
                                swp[i] = 1;
                                break;
                            }
                            // KinematicParcel::hitPatch: a hit of a non-wall,
                            // non-constraint patch counts as an escape whatever
                            // the interaction model then does.
                            if (!r.wall && !r.constraint) ++nSysEsc;
                            int kind = r.handled ? r.kind : 3;
                            if (kind == 3) {
                                // Not handled: particle::hitFace's default.
                                if (r.constraint) {
                                    ok = false;  // symmetry, wedge, cyclic: not implemented
                                    break;
                                }
                                if (!r.wall) keepP = false;
                            } else if (kind == 0) {
                                keepP = false;
                                isActive = false;
                                Up = Vec3{};
                                fate[i] = 1 + 2 * r.group;
                            } else if (kind == 1) {
                                isActive = false;
                                Up = Vec3{};
                                fate[i] = 1 + 2 * r.group + 1;
                            } else {
                                const Vec3 nw = faceTriUnitNormal(m, s);
                                Vec3 Ut = Up;
                                const scalar Un = dotOF(Ut, nw);
                                const Vec3 Utan = Ut - Un * nw;
                                if (Un > 0) Ut = Ut - (scalar(1) + r.e) * Un * nw;
                                Ut = Ut - r.mu * Utan;
                                Up = Ut;
                            }
                        }
                    }
                }
                if (!ok) failed[0] = 1;
                if (coupled) {
                    if (!seq && nSrc > kSourceSlots) failed[0] = 2;
                    srcN[i] = seq ? 0 : (nSrc < kSourceSlots ? nSrc : kSourceSlots);
                }
                sysEsc[i] = nSysEsc;
                st[i] = s;
                dP[i] = d;
                rhoPcl[i] = rhoP;
                if (thermoCloud) {
                    Tp[i] = Tpar;
                    Cpp[i] = Cppar;
                }
                if (sprayCloud) nPcl[i] = npCur;
                U[i] = correct ? U0 + s.stepFraction * UCorr[i] : Up;
                active[i] = isActive ? 1 : 0;
                keep[i] = keepP ? 1 : 0;
            }
        });
    if (thermoCloud) {
        // PhaseChangeModel::addToPhaseChangeMass, in parcel order.
        const auto pm = parcelPhaseChange_.toHost();
        for (scalar v : pm) phaseChangeMass_.cur += double(v);
    }
    const label failCode = failed_.toHost()[0];
    if (failCode == 2)
        throw std::runtime_error("cloud " + name_ + ": a parcel crossed more than " + std::to_string(kSourceSlots) +
                                 " cells in one move (VelaCFD keeps that many momentum sources per parcel); reduce "
                                 "the time step or maxCo");
    if (coupled && !seq) accumulateSources(P);
    if (failCode)
        throw std::runtime_error("cloud " + name_ +
                                 ": particle tracking failed (a parcel reached a constraint patch, which is not "
                                 "supported yet, or the mesh topology is broken)");
    // Patch interaction statistics (PatchInteractionModel escapes, and the
    // interaction model's escape and stick counters), in parcel order.
    const auto fh = P.fate.toHost();
    const auto eh = P.sysEscape.toHost();
    bool anyFate = false;
    for (std::size_t k = 0; k < fh.size(); ++k) anyFate = anyFate || fh[k] != 0 || eh[k] != 0;
    if (anyFate) {
        const auto dh = P.d.toHost(), rh = P.rho.toHost(), nh = P.nParticle.toHost();
        // Decomposed runs: this processor's part, summed over all of them at
        // the next info().
        const bool par = parallel::active();
        if (par && pendingFates_.escapeN.size() != escapeN_.size()) {
            pendingFates_.escapeN.assign(escapeN_.size(), 0);
            pendingFates_.stickN.assign(escapeN_.size(), 0);
            pendingFates_.escapeMass.assign(escapeN_.size(), 0.0);
            pendingFates_.stickMass.assign(escapeN_.size(), 0.0);
        }
        label& escParcels = par ? pendingFates_.escapedParcels : escapedParcels_;
        double& escMass = par ? pendingFates_.escapedMass : escapedMass_.cur;
        for (std::size_t k = 0; k < fh.size(); ++k) {
            if (fh[k] == 0 && eh[k] == 0) continue;
            const double dm = double(nh[k]) * rh[k] * (kPi / 6 * double(dh[k]) * dh[k] * dh[k]);
            for (label j = 0; j < eh[k]; ++j) {
                ++escParcels;
                escMass += dm;
            }
            if (fh[k] == 0) continue;
            const auto g = static_cast<std::size_t>((fh[k] - 1) / 2);
            if ((fh[k] - 1) % 2 == 0) {
                ++(par ? pendingFates_.escapeN[g] : escapeN_[g]);
                (par ? pendingFates_.escapeMass[g] : escapeMass_[g].cur) += dm;
            } else {
                ++(par ? pendingFates_.stickN[g] : stickN_[g]);
                (par ? pendingFates_.stickMass[g] : stickMass_[g].cur) += dm;
            }
        }
    }
}

namespace {

// Entries by cell (CSR), each cell's entries in the given order.
void cellLists(const std::vector<label>& cellOf, label nCells, std::vector<label>& off, std::vector<label>& list,
               const std::vector<label>* entryOf = nullptr) {
    off.assign(static_cast<std::size_t>(nCells) + 1, 0);
    for (label c : cellOf) ++off[static_cast<std::size_t>(c) + 1];
    for (label c = 0; c < nCells; ++c) off[static_cast<std::size_t>(c) + 1] += off[static_cast<std::size_t>(c)];
    std::vector<label> fill(off.begin(), off.end() - 1);
    list.assign(cellOf.size(), 0);
    for (std::size_t k = 0; k < cellOf.size(); ++k)
        list[static_cast<std::size_t>(fill[static_cast<std::size_t>(cellOf[k])]++)] =
            entryOf ? (*entryOf)[k] : static_cast<label>(k);
}

}  // namespace

void KinematicCloud::accumulateSources(const ParcelArrays& P) {
    // KinematicParcel::calc adds each sub-step's source to its cell as the
    // parcels move one after the other: per cell, in parcel order and then
    // sub-step order.
    // The lists are built on the device: slot at = i*kSourceSlots + k (k <
    // srcN[i]) under cell srcCell[at], ascending slots per cell.
    const label nc = mesh_.mesh().nCells;
    {
        const label* sn = P.srcN.data();
        const label* sc = P.srcCell.data();
        detail::deviceBuckets(
            P.size() * kSourceSlots, nc,
            VELA_LAMBDA(label at) { return at % kSourceSlots < sn[at / kSourceSlots] ? sc[at] : label(-1); },
            srcOffsets_, srcList_, srcFill_, srcTot_);
    }
    const label* o = srcOffsets_.data();
    const label* l = srcList_.data();
    const Vec3* su = P.srcU.data();
    const scalar* sp = P.srcSp.data();
    Vec3* ut = UTrans_.data();
    scalar* uc = UCoeff_.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            for (label j = o[c]; j < o[c + 1]; ++j) {
                ut[c] += su[l[j]];
                uc[c] += sp[l[j]];
            }
        });
    if (P.srcH.size() && hsTrans_.size()) {
        const scalar* sh = P.srcH.data();
        const scalar* shc = P.srcHc.data();
        const scalar* sm = P.srcM.data();
        const int nm = P.nSrcM;
        const int* gid = srcMGid_.data();
        scalar* hs = hsTrans_.data();
        scalar* hc = hsCoeff_.data();
        scalar* rt = rhoTrans_.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                for (label j = o[c]; j < o[c + 1]; ++j) {
                    const label at = l[j];
                    for (int k = 0; k < nm; ++k) rt[static_cast<std::size_t>(gid[k]) * nc + c] += sm[at * nm + k];
                    hs[c] += sh[at];
                    hc[c] += shc[at];
                }
            });
    }
}

void KinematicCloud::resetThermoSources() {
    if (reacting_.kind == CloudKind::kinematic) return;
    const label nc = mesh_.mesh().nCells;
    const label nr = nc * static_cast<label>(nCarrier_);
    if (hsTrans_.size() != nc) {
        hsTrans_.resize(nc);
        hsCoeff_.resize(nc);
    }
    if (rhoTrans_.size() != nr) rhoTrans_.resize(nr);
    scalar* hs = hsTrans_.data();
    scalar* hc = hsCoeff_.data();
    scalar* rt = rhoTrans_.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            hs[c] = 0;
            hc[c] = 0;
        });
    parallel_for(nr, VELA_LAMBDA(label c) { rt[c] = 0; });
}

void KinematicCloud::theta(const Array<scalar>& V, Array<scalar>& out) const {
    const label nc = mesh_.mesh().nCells;
    if (out.size() != nc) out.resize(nc);
    const label n = parcels_.size();
    std::vector<label> off, list;
    {
        const auto st = parcels_.state.toHost();
        std::vector<label> cellOf(st.size());
        for (std::size_t k = 0; k < st.size(); ++k) cellOf[k] = st[k].cell;
        cellLists(cellOf, nc, off, list);
    }
    Array<label> offD, listD;
    offD.assign(off);
    listD.assign(list.empty() ? std::vector<label>{0} : list);
    const label* o = offD.data();
    const label* l = listD.data();
    const scalar* d = parcels_.d.data();
    const scalar* np = n ? parcels_.nParticle.data() : nullptr;
    const scalar* v = V.data();
    scalar* t = out.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            scalar sum = 0;
            for (label j = o[c]; j < o[c + 1]; ++j) {
                const scalar dj = d[l[j]];
                sum += np[l[j]] * (kPi / scalar(6) * (dj * dj * dj));
            }
            t[c] = sum / v[c];
        });
}

std::string KinematicCloud::collisionUName() const { return collision_ ? collision_->UName() : std::string(); }

namespace {

struct D3 {
    double x = 0, y = 0, z = 0;
};
D3 d3(const Vec3& v) { return D3{double(v.x), double(v.y), double(v.z)}; }
D3 operator+(D3 a, D3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
D3 operator-(D3 a, D3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
D3 operator*(double s, D3 a) { return {s * a.x, s * a.y, s * a.z}; }
double dot(D3 a, D3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
D3 cross(D3 a, D3 b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
double mag(D3 a) { return std::sqrt(dot(a, a)); }
D3 operator*(D3 a, double s) { return {a.x * s, a.y * s, a.z * s}; }
// OpenFOAM 13 normalised (zero below rootVSmall) and perpendicular (the
// unit vector along the smallest component, crossed with v).
D3 normalised13(D3 v) {
    const double s = mag(v);
    return s < 1e-150 ? D3{} : D3{v.x / s, v.y / s, v.z / s};
}
D3 perpendicular13(D3 v) {
    const double c[3] = {std::abs(v.x), std::abs(v.y), std::abs(v.z)};
    int k = 0;
    for (int i = 1; i < 3; ++i)
        if (c[i] < c[k]) k = i;
    D3 u;
    (k == 0 ? u.x : k == 1 ? u.y : u.z) = 1;
    return cross(u, v);
}
D3 coneNormalised(const D3v& v) { return normalised13(D3{v.x, v.y, v.z}); }
// triangle::areaNormal
D3 triAreaNormal(D3 a, D3 b, D3 c) { return 0.5 * cross(b - a, c - a); }

// face::areaNormal (a triangle directly, otherwise the triangles to the
// vertex average, which comes last).
D3 faceAreaNormal(const std::vector<D3>& p) {
    const std::size_t n = p.size();
    if (n == 3) return triAreaNormal(p[0], p[1], p[2]);
    D3 c;
    for (const D3& q : p) c = c + q;
    c = D3{c.x / double(n), c.y / double(n), c.z / double(n)};
    D3 s;
    for (std::size_t i = 0; i < n; ++i) s = s + triAreaNormal(p[i], p[(i + 1) % n], c);
    return s;
}

// face::triangles (SPLITTRIANGLE) for triangles and quadrilaterals: a quad
// is split from its most concave (largest internal angle) vertex.
// Returns positions into the face's vertex list, three per triangle.
std::vector<int> faceTriangles(const std::vector<D3>& p) {
    const int n = static_cast<int>(p.size());
    if (n == 3) return {0, 1, 2};
    std::vector<D3> e(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
        const D3 v = p[static_cast<std::size_t>((i + 1) % n)] - p[static_cast<std::size_t>(i)];
        const double m = mag(v) + 1e-300;
        e[static_cast<std::size_t>(i)] = D3{v.x / m, v.y / m, v.z / m};
    }
    const D3 nrm = faceAreaNormal(p);
    int start = 0;
    double maxAngle = -1e300;
    for (int i = 0; i < n; ++i) {
        const D3 l = e[static_cast<std::size_t>((i + n - 1) % n)], r = e[static_cast<std::size_t>(i)];
        const D3 en = cross(r, l);
        const double c = dot(l, r);
        const double ang = std::acos(std::max(-1.0, std::min(1.0, c)));
        const double angle = dot(en, nrm) > 0 ? 3.14159265358979323846 + ang : 3.14159265358979323846 - ang;
        if (angle > maxAngle) {
            maxAngle = angle;
            start = i;
        }
    }
    const int next = (start + 1) % n, split = (next + 1) % n;
    return {start, next, split, split, (split + 1) % n, start};
}

}  // namespace

double TimeFunction::value(double t) const {
    if (!table) return c;
    // TableBase::value: clamped ends, else the linear weights of the
    // interval findLower gives.
    if (t < x.front()) return y.front();
    if (t > x.back()) return y.back();
    // findLower(samples, t): the last index with samples[i] < t (-1: none).
    label i = -1;
    for (std::size_t k = 0; k < x.size(); ++k)
        if (x[k] < t) i = static_cast<label>(k);
    if (i == -1) return 1.0 * y.front();
    if (i == static_cast<label>(x.size()) - 1) return 1.0 * y.back();
    const auto I = static_cast<std::size_t>(i);
    const double w0 = (x[I + 1] - t) / (x[I + 1] - x[I]);
    const double w1 = 1.0 - w0;
    double v = w0 * y[I];
    v += w1 * y[I + 1];
    return v;
}

double TimeFunction::integrate13(double t1, double t2) const {
    if (!table) return c * (t2 - t1);
    const label ns = static_cast<label>(x.size());
    const auto X = [&](label i) { return x[static_cast<std::size_t>(i)]; };
    double sign = 1;
    if (t1 > t2) {
        std::swap(t1, t2);
        sign = -1;
    }
    // findLower: the last sample below the value (-1 if none).
    const auto findLower = [&](double v) {
        label r = -1;
        for (label k = 0; k < ns; ++k)
            if (X(k) < v) r = k;
        return r;
    };
    const label i1 = findLower(t1), i2 = findLower(t2);
    const label iClip1 = std::min(std::max(i1, label(0)), ns - 2);
    const label iClip2 = std::min(std::max(i2, label(0)), ns - 2);
    const label n = std::max(i2 - i1 + label(i1 == iClip1) + label(i2 == iClip2), label(1));
    std::vector<label> ind(static_cast<std::size_t>(n), -1);
    std::vector<double> w(static_cast<std::size_t>(n), 0.0);
    const auto at = [](auto& v, label i) -> auto& { return v[static_cast<std::size_t>(i)]; };
    if (i1 == -1) {
        at(ind, 0) = 0;
        at(w, 0) += sign * (X(0) - t1);
    }
    if (i2 == -1) {
        at(ind, 0) = 0;
        at(w, 0) -= sign * (X(0) - t2);
    }
    if (i1 == iClip1) {
        const double f = (t1 - X(i1)) / (X(i1 + 1) - X(i1));
        const double d = X(i1 + 1) - t1;
        at(ind, 0) = i1;
        at(w, 0) += sign * (1 - f) * d / 2;
        at(ind, 1) = i1 + 1;
        at(w, 1) += sign * (1 + f) * d / 2;
    }
    if (i1 != i2)
        for (label i = i1 + 1; i <= iClip2; ++i) {
            const double d = X(i + 1) - X(i);
            at(ind, i - iClip1) = i;
            at(w, i - iClip1) += sign * d / 2;
            at(ind, i - iClip1 + 1) = i + 1;
            at(w, i - iClip1 + 1) += sign * d / 2;
        }
    if (i2 == iClip2) {
        const double f = (t2 - X(i2)) / (X(i2 + 1) - X(i2));
        const double d = X(i2 + 1) - t2;
        at(ind, n - 2) = i2;
        at(w, n - 2) -= sign * (1 - f) * d / 2;
        at(ind, n - 1) = i2 + 1;
        at(w, n - 1) -= sign * (1 + f) * d / 2;
    }
    if (i1 == ns - 1) {
        at(ind, n - 1) = ns - 1;
        at(w, n - 1) -= sign * (t1 - X(ns - 1));
    }
    if (i2 == ns - 1) {
        at(ind, n - 1) = ns - 1;
        at(w, n - 1) += sign * (t2 - X(ns - 1));
    }
    double sum = 0;
    for (label i = 0; i < n; ++i) sum += at(w, i) * y[static_cast<std::size_t>(at(ind, i))];
    return sum;
}

double TimeFunction::integrate(double t1, double t2) const {
    if (!table) return c * (t2 - t1);
    // linearInterpolationWeights::integrationWeights.
    const label n = static_cast<label>(x.size());
    auto findLower = [&](double v, bool lessEq) {
        label r = -1;
        for (label k = 0; k < n; ++k)
            if (lessEq ? x[static_cast<std::size_t>(k)] <= v : x[static_cast<std::size_t>(k)] < v) r = k;
        return r;
    };
    const label i1 = findLower(t1, true), i2 = findLower(t2, false);
    if (i1 == -1 || i2 == n - 1)
        throw std::runtime_error(
            "table Function1: integrating outside the table is not implemented (OpenFOAM "
            "fails too)");
    const label m = i2 - i1 + 2;
    std::vector<double> w(static_cast<std::size_t>(m), 0.0);
    for (label i = i1 + 1; i <= i2; ++i) {
        const double dd = x[static_cast<std::size_t>(i + 1)] - x[static_cast<std::size_t>(i)];
        w[static_cast<std::size_t>(i - i1)] += 0.5 * dd;
        w[static_cast<std::size_t>(i + 1 - i1)] += 0.5 * dd;
    }
    auto pairW = [&](label i, double t, double& a, double& b) {
        const auto I = static_cast<std::size_t>(i);
        const double sv = (t - x[I]) / (x[I + 1] - x[I]);
        const double dd = x[I + 1] - t;
        a = dd * 0.5 * (1 - sv);
        b = dd * 0.5 * (1 + sv);
    };
    double a, b;
    pairW(i1, t1, a, b);
    w[0] += a;
    w[1] += b;
    pairW(i2, t2, a, b);
    w[static_cast<std::size_t>(i2 - i1)] += -a;
    w[static_cast<std::size_t>(i2 - i1 + 1)] += -b;
    double sum = w[0] * y[static_cast<std::size_t>(i1)];
    for (label k = 1; k < m; ++k) sum += w[static_cast<std::size_t>(k)] * y[static_cast<std::size_t>(i1 + k)];
    return sum;
}

namespace {

// A scalar Function1 entry of an injection model: `key constant v`, `key v`
// or `key table ((t v) ...)` (linear, clamped).
TimeFunction readTimeFunction(const io::Dictionary& d, const std::string& key, const std::string& rel) {
    TimeFunction f;
    std::vector<std::string> w;
    for (const io::Token& t : d.lookupStream(key)) w.push_back(io::toString(io::TokenList{t}));
    if (w.size() == 1) {
        f.c = std::stod(w[0]);
        return f;
    }
    if (w.size() == 2 && w[0] == "constant") {
        f.c = std::stod(w[1]);
        return f;
    }
    if (!w.empty() && w[0] == "table") {
        if (d.found("outOfBounds") && d.get<std::string>("outOfBounds") != "clamp")
            refuse("outOfBounds", rel + ": table outOfBounds other than clamp is not supported yet");
        if (d.found("interpolationScheme") && d.get<std::string>("interpolationScheme") != "linear")
            refuse("interpolationScheme", rel + ": table interpolation other than linear is not supported yet");
        std::vector<double> v;
        for (std::size_t k = 1; k < w.size(); ++k) {
            if (w[k] == "(" || w[k] == ")") continue;
            v.push_back(std::stod(w[k]));
        }
        if (v.size() < 2 || v.size() % 2)
            throw std::runtime_error(rel + ": " + key + ": a table of (time value) pairs expected");
        f.table = true;
        for (std::size_t k = 0; k < v.size(); k += 2) {
            f.x.push_back(v[k]);
            f.y.push_back(v[k + 1]);
        }
        return f;
    }
    refuse(key, rel + ": " + key + ": only constant and table Function1 entries are supported yet");
}

}  // namespace

label KinematicCloud::findCellAtPosition(Vec3& p) const {
    label c = mesh_.findCell(p);
    if (c < 0) {
        const label n = mesh_.findNearestCell(p);
        if (n >= 0) {
            p = p + scalar(1e-15) * (mesh_.geometry().cellCentres[static_cast<std::size_t>(n)] - p);
            c = mesh_.findCell(p);
            if (c == 0) c = -1;  // OpenFOAM's `celli > 0` check
        }
    }
    return c;
}

double KinematicCloud::globalSample01() {
    if (!parallel::active()) return rnd_.sample01();
    double v = 0;
    if (parallel::master()) v = rnd_.sample01();
    parallel::broadcastBytes(&v, sizeof(v));
    return v;
}

std::vector<label> KinematicCloud::findOwnedCells(std::vector<Vec3>& positions) const {
    const std::size_t n = positions.size();
    std::vector<label> cells(n, -1);
    for (std::size_t k = 0; k < n; ++k) cells[k] = mesh_.findCell(positions[k]);
    if (!parallel::active()) {
        for (std::size_t k = 0; k < n; ++k)
            if (cells[k] < 0) {
                const label c = findCellAtPosition(positions[k]);
                cells[k] = c >= 0 ? c : -2;
            }
        return cells;
    }
    const scalar me = static_cast<scalar>(parallel::myRank());
    auto own = [&]() {
        std::vector<scalar> r(n);
        for (std::size_t k = 0; k < n; ++k) r[k] = cells[k] >= 0 ? me : scalar(-1);
        if (n) parallel::max(r.data(), static_cast<int>(n));
        return r;
    };
    std::vector<scalar> r = own();
    for (std::size_t k = 0; k < n; ++k)
        if (r[k] != me) cells[k] = -1;
    // Last chance for the positions no processor holds: the nearest cell
    // centre of each processor, the position moved towards it by SMALL.
    bool retry = false;
    for (std::size_t k = 0; k < n; ++k) retry = retry || r[k] < 0;
    if (!retry) return cells;
    for (std::size_t k = 0; k < n; ++k) {
        if (r[k] >= 0) continue;
        const label c = mesh_.findNearestCell(positions[k]);
        if (c >= 0) {
            Vec3& p = positions[k];
            p = p + scalar(1e-15) * (mesh_.geometry().cellCentres[static_cast<std::size_t>(c)] - p);
            const label f = mesh_.findCell(p);
            cells[k] = f > 0 ? f : -1;  // OpenFOAM's `celli > 0` check
        }
    }
    std::vector<scalar> r2(n);
    for (std::size_t k = 0; k < n; ++k) r2[k] = r[k] < 0 && cells[k] >= 0 ? me : scalar(-1);
    parallel::max(r2.data(), static_cast<int>(n));
    for (std::size_t k = 0; k < n; ++k)
        if (r[k] < 0 && r2[k] != me) cells[k] = -1;
    // Positions no processor holds: -2 everywhere.
    for (std::size_t k = 0; k < n; ++k)
        if (r[k] < 0 && r2[k] < 0) cells[k] = -2;
    return cells;
}

void KinematicCloud::readConeNozzle(Injector& in, const std::string& rel, const io::Dictionary& d) {
    const std::string where = rel + ": " + in.name;
    const std::string im = d.get<std::string>("injectionMethod");
    if (im == "point")
        in.injectionMethod = 0;
    else if (im == "disc")
        in.injectionMethod = 1;
    else
        refuse("injectionMethod", where + ": injectionMethod " + im + " is not supported yet (point, disc)");
    const std::string ft = d.get<std::string>("flowType");
    if (ft == "constantVelocity") {
        in.flowType = 0;
        in.UMag = d.get<double>("UMag");
    } else if (ft == "flowRateAndDischarge") {
        in.flowType = 1;
        in.Cd = readTimeFunction(d, "Cd", where);
    } else {
        refuse("flowType",
               where + ": flowType " + ft + " is not supported yet (constantVelocity, flowRateAndDischarge)");
    }
    in.outerDiameter = d.get<double>("outerDiameter");
    in.innerDiameter = d.get<double>("innerDiameter");
    if (in.innerDiameter >= in.outerDiameter)
        throw std::runtime_error(where + ": the inner diameter must be less than the outer diameter");
    in.duration = d.get<double>("duration");
    in.parcelsPerSecond = d.get<double>("parcelsPerSecond");
    in.flowRateProfile = readTimeFunction(d, "flowRateProfile", where);
    in.thetaInner = readTimeFunction(d, "thetaInner", where);
    in.thetaOuter = readTimeFunction(d, "thetaOuter", where);
    {
        const Vec3 p = d.get<Vec3>("position"), dir = d.get<Vec3>("direction");
        in.position = D3v{double(p.x), double(p.y), double(p.z)};
        in.direction = D3v{double(dir.x), double(dir.y), double(dir.z)};
    }
    // direction_.normalise(), then a tangent from random vectors (x, y, z
    // drawn in order) until it is not parallel to the direction.
    D3v& n = in.direction;
    {
        const double m = std::sqrt(n.x * n.x + n.y * n.y + n.z * n.z);
        if (m < 1e-150)
            n = D3v{};
        else
            n = D3v{n.x / m, n.y / m, n.z / m};
    }
    D3v tangent;
    double magT = 0;
    while (magT < 1e-15) {
        // globalSample01<vector>: the master's x, y, z.
        D3v v;
        v.x = globalSample01();
        v.y = globalSample01();
        v.z = globalSample01();
        const double vd = v.x * n.x + v.y * n.y + v.z * n.z;
        tangent = D3v{v.x - vd * n.x, v.y - vd * n.y, v.z - vd * n.z};
        magT = std::sqrt(tangent.x * tangent.x + tangent.y * tangent.y + tangent.z * tangent.z);
    }
    in.tanVec1 = D3v{tangent.x / magT, tangent.y / magT, tangent.z / magT};
    const D3v& t1 = in.tanVec1;
    in.tanVec2 = D3v{n.y * t1.z - n.z * t1.y, n.z * t1.x - n.x * t1.z, n.x * t1.y - n.y * t1.x};
    in.volumeTotal = in.flowRateProfile.integrate(0.0, in.duration);
    if (in.injectionMethod == 0) {
        Vec3 p{static_cast<scalar>(in.position.x), static_cast<scalar>(in.position.y),
               static_cast<scalar>(in.position.z)};
        std::vector<Vec3> ps{p};
        in.injectorCell = findOwnedCells(ps)[0];  // -1: another processor's
        if (in.injectorCell == -2) throw std::runtime_error(where + ": cannot find the parcel injection cell");
        p = ps[0];
        in.position = D3v{double(p.x), double(p.y), double(p.z)};
    }
}

// OpenFOAM 13 coneInjection (ConeInjection: point or disc injection, a cone
// between thetaInner and thetaOuter, constantVelocity or
// flowRateAndDischarge velocity; Function1s of the time since SOI).
void KinematicCloud::readFoundationCone(Injector& in, const std::string& rel, const io::Dictionary& d) {
    const std::string where = rel + ": " + in.name;
    const std::string im = d.getOrDefault<std::string>("injectionMethod", "point");
    if (im == "point")
        in.injectionMethod = 0;
    else if (im == "disc")
        in.injectionMethod = 1;
    else
        throw std::runtime_error(where + ": injectionMethod must be either 'point' or 'disc'");
    // position and direction: constant vectors.
    for (const char* k : {"position", "direction"}) {
        const io::TokenList& t = d.lookupStream(k);
        if (t.empty() || !t[0].isPunct('('))
            refuse("coneInjection", where + ": a " + std::string(k) + " that varies in time is not supported yet");
    }
    {
        const Vec3 p = d.get<Vec3>("position"), dir = d.get<Vec3>("direction");
        in.position = D3v{double(p.x), double(p.y), double(p.z)};
        in.direction = D3v{double(dir.x), double(dir.y), double(dir.z)};
    }
    const std::string ft = d.getOrDefault<std::string>("flowType", "constantVelocity");
    if (ft == "constantVelocity") {
        in.flowType = 0;
        in.Umag13 = readTimeFunction(d, "Umag", where);
    } else if (ft == "flowRateAndDischarge") {
        in.flowType = 1;
        in.Cd = readTimeFunction(d, "Cd", where);
    } else if (ft == "pressureDrivenVelocity") {
        refuse("flowType", where + ": flowType pressureDrivenVelocity is not supported yet");
    } else {
        throw std::runtime_error(where +
                                 ": flowType must be either 'constantVelocity', 'pressureDrivenVelocity' or "
                                 "'flowRateAndDischarge'");
    }
    if (in.injectionMethod == 1 || in.flowType == 1) {
        in.innerDiameter = d.get<double>("dInner");
        in.outerDiameter = d.get<double>("dOuter");
    }
    in.duration = d.get<double>("duration");
    in.pps13 = readTimeFunction(d, "parcelsPerSecond", where);
    // readMassFlowRate: massFlowRate, or massTotal over the duration
    // (scaled by flowRateProfile's integral when one is given).
    if (d.found("nParticle")) {
        in.massFlowRate13f.c = std::numeric_limits<double>::quiet_NaN();
    } else if (d.found("massFlowRate")) {
        if (d.found("massTotal")) throw std::runtime_error(where + ": Cannot specify both massFlowRate and massTotal");
        in.massFlowRate13f = readTimeFunction(d, "massFlowRate", where);
    } else if (d.found("flowRateProfile")) {
        in.massFlowRate13f = readTimeFunction(d, "flowRateProfile", where);
        in.mScale13 = d.get<double>("massTotal") / in.massFlowRate13f.integrate13(0, in.duration);
    } else {
        in.massFlowRate13f.c = d.get<double>("massTotal") / in.duration;
    }
    // Cone angles: degrees, converted on reading.
    const double deg = 3.14159265358979323846 / 180;
    for (TimeFunction* f : {&in.thetaInner, &in.thetaOuter}) {
        *f = readTimeFunction(d, f == &in.thetaInner ? "thetaInner" : "thetaOuter", where);
        f->c *= deg;
        for (double& v : f->y) v *= deg;
    }
    if (in.injectionMethod == 0) {
        // setInjectionMethod and the constructor both call topoChange,
        // which locates the point with a particle (an id each time).
        Vec3 p{static_cast<scalar>(in.position.x), static_cast<scalar>(in.position.y),
               static_cast<scalar>(in.position.z)};
        in.injectorCell = findCellAtPosition(p);
        if (in.injectorCell < 0) throw std::runtime_error(where + ": Cannot find parcel injection cell");
        in.positions.assign(1, p);
        nextOrigId_ += 2;
    }
}

namespace {
// The numbers of a list entry after its size ("N(...)"; "N{v}" expanded to
// N items of `width` numbers).
// distributionModels::general::sample of v1912 for the draw y: the
// interval of the cumulative integral holding y, then x from the area under
// the linear pdf (a quadratic, or linear when the slope is tiny).
double sampleGeneral(const std::vector<double>& x, const std::vector<double>& p, const std::vector<double>& integral,
                     double y) {
    std::size_t n = 1;
    while (n + 1 < integral.size() && integral[n] <= y) ++n;
    const double k = (p[n] - p[n - 1]) / (x[n] - x[n - 1]);
    const double d = p[n - 1] - k * x[n - 1];
    const double alpha = y + x[n - 1] * (0.5 * k * x[n - 1] + d) - integral[n - 1];
    if (std::abs(k) > 1e-15) {
        const double pp = 2.0 * d / k;
        const double q = -2.0 * alpha / k;
        const double sqrtEr = std::sqrt(0.25 * pp * pp - q);
        const double x1 = -0.5 * pp + sqrtEr;
        const double x2 = -0.5 * pp - sqrtEr;
        return (x1 >= x[n - 1] && x1 <= x[n]) ? x1 : x2;
    }
    return alpha / d;
}

std::vector<double> listNumbers(const io::Entry& e, int width) {
    std::vector<double> v;
    bool uniform = false;
    long long n = -1;
    for (const io::Token& t : e.stream()) {
        double x;
        if (t.type == io::Token::Type::Label)
            x = static_cast<double>(t.labelValue);
        else if (t.type == io::Token::Type::Scalar)
            x = t.scalarValue;
        else {
            if (t.type == io::Token::Type::Punctuation && t.punct == '{') uniform = true;
            continue;
        }
        if (n < 0 && t.type == io::Token::Type::Label && v.empty()) {
            n = t.labelValue;
            continue;
        }
        v.push_back(x);
    }
    if (uniform && n > 0) {
        const std::vector<double> one(v.begin(), v.begin() + std::min<std::ptrdiff_t>(std::ptrdiff_t(v.size()), width));
        v.clear();
        for (long long k = 0; k < n; ++k) v.insert(v.end(), one.begin(), one.end());
    }
    return v;
}
}  // namespace

// InjectedParticleInjection (v1912): the particles of an injectedParticle
// cloud (extractEulerianParticles' output) in the start-time directory,
// injected again at their recorded times (relative to the first), positions
// (plus positionOffset), velocities and diameters. Each particle is one
// parcel of nParticle particles (parcel basis fixed). A restart takes the
// lists from the cloud's OutputProperties.
KinematicCloud::InjectedCloud KinematicCloud::readInjectedCloud(const std::string& rel, const std::string& injector,
                                                                const std::string& cloud, bool tags) {
    const io::TimeDir start = io::startTimeDir(case_.dir(), case_.control());
    const std::string timeDir = case_.dataDir() + "/" + start.name;
    io::ParseOptions po;
    po.caseDir = case_.dir();
    // initialise(): the injectedParticle cloud. Without
    // uniform/lagrangian/<cloud>/cloudProperties the cloud is in
    // coordinates form; with it, as its `geometry` (default positions).
    const std::string dir = timeDir + "/lagrangian/" + cloud;
    std::string geometry = "coordinates";
    const std::string cp = timeDir + "/uniform/lagrangian/" + cloud + "/cloudProperties";
    if (std::filesystem::exists(cp)) {
        const io::Dictionary c = io::readDictionary(cp, po);
        geometry = c.getOrDefault<std::string>("geometry", "positions");
        // Reading a cloud sets the (one, global) particle counter to its
        // particleCount: the parcels injected later take ids from there.
        if (const io::Dictionary* p0 = c.findDict("processor0"))
            nextOrigId_ = p0->getOrDefault<label>("particleCount", nextOrigId_);
        for (const io::Entry* e : c.entries()) markEntryTreeUsed(*e);
    }
    if (geometry != "coordinates" && geometry != "positions")
        throw std::runtime_error(cp + ": unknown geometry " + geometry);
    const std::string pf = dir + "/" + geometry;
    if (!std::filesystem::exists(pf)) throw std::runtime_error(rel + ": injector " + injector + ": cannot read " + pf);
    const auto n = static_cast<std::size_t>(std::stoll(cloudListTokens(pf).at(0)));
    const TrackMeshView view = mesh_.hostView();
    std::vector<Vec3> P(n);
    const auto nCells = static_cast<label>(mesh_.geometry().cellCentres.size());
    if (geometry == "coordinates") {
        const std::vector<double> co = readCloudNumbers(pf, n, 7);
        for (std::size_t k = 0; k < n; ++k) {
            TrackState st;
            st.y = Bary{static_cast<scalar>(co[7 * k]), static_cast<scalar>(co[7 * k + 1]),
                        static_cast<scalar>(co[7 * k + 2]), static_cast<scalar>(co[7 * k + 3])};
            st.cell = static_cast<label>(co[7 * k + 4]);
            st.tetFace = static_cast<label>(co[7 * k + 5]);
            st.tetPt = static_cast<label>(co[7 * k + 6]);
            if (st.cell < 0 || st.cell >= nCells || st.tetFace < 0 || st.tetFace >= mesh_.mesh().nFaces())
                throw std::runtime_error(pf + ": particle " + std::to_string(k) +
                                         " is in a cell or face this mesh does not have (a cloud written "
                                         "on another mesh?)");
            P[k] = position(view, st);
        }
    } else {
        // Pre-v1706 form: the position and a cell (what v1912 reads of
        // a cloud's positions file); located from the cell's centre.
        const std::vector<double> pc = readCloudNumbers(pf, n, 4);
        for (std::size_t k = 0; k < n; ++k) {
            const Vec3 x{static_cast<scalar>(pc[4 * k]), static_cast<scalar>(pc[4 * k + 1]),
                         static_cast<scalar>(pc[4 * k + 2])};
            const auto c = static_cast<label>(pc[4 * k + 3]);
            if (c < 0 || c >= nCells)
                throw std::runtime_error(pf + ": particle " + std::to_string(k) + ": no cell " + std::to_string(c));
            P[k] = position(view, locateFromCellCentre(mesh_, view, x, c));
        }
    }
    InjectedCloud ic;
    ic.P = std::move(P);
    ic.soi = readCloudNumbers(dir + "/soi", n, 1);
    ic.d = readCloudNumbers(dir + "/d", n, 1);
    ic.U = readCloudNumbers(dir + "/U", n, 3);
    if (tags) {
        const std::vector<double> t = readCloudNumbers(dir + "/tag", n, 1);
        for (double v : t) ic.tag.push_back(static_cast<label>(v));
    }
    return ic;
}

void KinematicCloud::readInjectedParticles(Injector& in, const std::string& rel, const io::Dictionary& d) {
    if (parallel::active())
        refuse("injectionModels", rel + ": injectedParticleInjection in a decomposed run is not supported yet");
    const std::string cloud = d.get<std::string>("cloud");
    const Vec3 offset = d.get<Vec3>("positionOffset");
    const bool ignoreOut = d.getOrDefault<bool>("ignoreOutOfBounds", false);
    const io::TimeDir start = io::startTimeDir(case_.dir(), case_.control());
    const std::string timeDir = case_.dataDir() + "/" + start.name;
    io::ParseOptions po;
    po.caseDir = case_.dir();
    // Restart: the model's lists (getModelProperty).
    const std::string op = timeDir + "/uniform/lagrangian/" + name_ + "/" + name_ + "OutputProperties";
    const io::Dictionary* saved = nullptr;
    io::Dictionary opd;
    if (std::filesystem::exists(op)) {
        opd = io::readDictionary(op, po);
        if (const io::Dictionary* im = opd.findDict("injectionModel"))
            if (const io::Dictionary* m = im->findDict(in.name))
                if (m->found("time")) saved = m;
    }
    if (saved) {
        in.ipTime = listNumbers(*saved->findEntry("time"), 1);
        const std::vector<double> pos = listNumbers(*saved->findEntry("position"), 3);
        in.diameters = listNumbers(*saved->findEntry("diameter"), 1);
        const std::vector<double> U = listNumbers(*saved->findEntry("U"), 3);
        in.ipVolume = listNumbers(*saved->findEntry("volume"), 1);
        in.ipCurrent = saved->getOrDefault<label>("currentParticlei", -1);
        const std::size_t n = in.ipTime.size();
        if (pos.size() != 3 * n || U.size() != 3 * n || in.diameters.size() != n || in.ipVolume.size() != n)
            throw std::runtime_error(op + ": injectionModel/" + in.name + ": inconsistent particle lists");
        for (std::size_t k = 0; k < n; ++k) {
            in.positions.push_back(Vec3{static_cast<scalar>(pos[3 * k]), static_cast<scalar>(pos[3 * k + 1]),
                                        static_cast<scalar>(pos[3 * k + 2])});
            in.ipU.push_back(Vec3{static_cast<scalar>(U[3 * k]), static_cast<scalar>(U[3 * k + 1]),
                                  static_cast<scalar>(U[3 * k + 2])});
        }
        in.volumeTotal = saved->getOrDefault<double>("volumeTotal", 0.0);
    } else {
        InjectedCloud ic = readInjectedCloud(rel, in.name, cloud, false);
        const std::size_t n = ic.P.size();
        const std::vector<Vec3>& P = ic.P;
        const std::vector<double>& soi = ic.soi;
        const std::vector<double>& dd = ic.d;
        const std::vector<double>& U = ic.U;
        std::vector<double> time(soi);
        if (n > 0) {
            const double minTime = *std::min_element(time.begin(), time.end());
            for (double& t : time) t -= minTime;
        }
        std::vector<std::size_t> order(n);
        for (std::size_t k = 0; k < n; ++k) order[k] = k;
        std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return time[a] < time[b]; });
        double sumVolume = 0;
        for (std::size_t k : order) {
            in.ipTime.push_back(time[k]);
            in.positions.push_back(P[k] + offset);
            in.diameters.push_back(dd[k]);
            in.ipU.push_back(Vec3{static_cast<scalar>(U[3 * k]), static_cast<scalar>(U[3 * k + 1]),
                                  static_cast<scalar>(U[3 * k + 2])});
            const double vol = dd[k] * dd[k] * dd[k] * 3.14159265358979323846 / 16.0;
            in.ipVolume.push_back(vol);
            sumVolume += vol;
        }
        in.volumeTotal = sumVolume;
        log_ << "    Read " << n << " particles\n";
    }
    // updateMesh: the cells of the positions (nudged towards the nearest
    // cell centre when outside); out-of-bounds particles are errors, or
    // dropped with ignoreOutOfBounds.
    std::vector<double> time, diameter, volume;
    std::vector<Vec3> positions, U;
    label nRejected = 0;
    for (std::size_t k = 0; k < in.ipTime.size(); ++k) {
        Vec3 p = in.positions[k];
        const label c = findCellAtPosition(p);
        if (c < 0) {
            if (!ignoreOut)
                throw std::runtime_error(rel + ": injector " + in.name + ": cannot find parcel injection cell for (" +
                                         std::to_string(p.x) + " " + std::to_string(p.y) + " " + std::to_string(p.z) +
                                         ")");
            ++nRejected;
            continue;
        }
        time.push_back(in.ipTime[k]);
        positions.push_back(p);
        in.cells.push_back(c);
        diameter.push_back(in.diameters[k]);
        U.push_back(in.ipU[k]);
        volume.push_back(in.ipVolume[k]);
    }
    in.ipTime = std::move(time);
    in.positions = std::move(positions);
    in.diameters = std::move(diameter);
    in.ipU = std::move(U);
    in.ipVolume = std::move(volume);
    if (nRejected > 0) log_ << "    " << nRejected << " particles ignored, out of bounds\n";
    in.duration = in.ipTime.empty() ? 0.0 : *std::max_element(in.ipTime.begin(), in.ipTime.end());
    in.massTotal = in.volumeTotal * double(rho0_);
}

void KinematicCloud::readInjectedParticleDistribution(Injector& in, const std::string& rel, const io::Dictionary& d) {
    if (parallel::active())
        refuse("injectionModels",
               rel + ": injectedParticleDistributionInjection in a decomposed run is not supported yet");
    const std::string cloud = d.get<std::string>("cloud");
    const Vec3 offset = d.get<Vec3>("positionOffset");
    const double binWidth = d.get<double>("binWidth");
    in.parcelsPerInjector = std::ceil(d.get<double>("parcelsPerInjector"));
    in.resampleSize = d.getOrDefault<label>("resampleSize", 100);
    const bool applyMassTotal = d.get<bool>("applyDistributionMassTotal");
    d.findEntry("ignoreOutOfBounds");  // read, but unused by v1912 here
    in.nParcelsInjected = in.parcelsAddedTotal;
    // A restart reads the injectors from the model's saved state, whose
    // size distributions v1912 cannot read back (it writes x and y, reads
    // `distribution`): refused rather than guessed.
    {
        const io::TimeDir start = io::startTimeDir(case_.dir(), case_.control());
        const std::string op =
            case_.dataDir() + "/" + start.name + "/uniform/lagrangian/" + name_ + "/" + name_ + "OutputProperties";
        if (std::filesystem::exists(op)) {
            io::ParseOptions po;
            po.caseDir = case_.dir();
            const io::Dictionary opd = io::readDictionary(op, po);
            if (const io::Dictionary* im = opd.findDict("injectionModel"))
                if (const io::Dictionary* m = im->findDict(in.name))
                    if (m->found("startTime"))
                        refuse("injectionModels",
                               rel + ": restarting injectedParticleDistributionInjection (injector " + in.name +
                                   ") is not supported (OpenFOAM v1912 cannot read back its own size distributions)");
        }
    }
    // initialise(): the cloud's particles grouped by tag.
    const InjectedCloud ic = readInjectedCloud(rel, in.name, cloud, true);
    const std::size_t n = ic.P.size();
    label maxTag = -1;
    for (label t : ic.tag) maxTag = std::max(maxTag, t);
    if (n > 0 && *std::min_element(ic.tag.begin(), ic.tag.end()) < 0)
        throw std::runtime_error(rel + ": injector " + in.name + ": negative particle tag in cloud " + cloud);
    const auto nTags = static_cast<std::size_t>(maxTag + 1);
    std::vector<double> tStart(nTags, 1e300), tEnd(nTags, -1e300);
    std::vector<std::vector<std::size_t>> members(nTags);
    for (std::size_t k = 0; k < n; ++k) {
        const auto g = static_cast<std::size_t>(ic.tag[k]);
        tStart[g] = std::min(ic.soi[k], tStart[g]);
        tEnd[g] = std::max(ic.soi[k], tEnd[g]);
        members[g].push_back(k);
    }
    constexpr double rootVSmall = 1e-300;
    double sumVolume = 0, minTime = 1e300;
    for (std::size_t g = 0; g < nTags; ++g) {
        const std::vector<std::size_t>& mem = members[g];
        const auto nParticle = static_cast<label>(mem.size());
        const double dTime = tEnd[g] - tStart[g];
        if (!(nParticle > 1 && dTime > rootVSmall)) continue;
        minTime = std::min(minTime, tStart[g]);
        Injector::Tagged tg;
        tg.start = tStart[g];
        tg.end = tEnd[g];
        // Resampled positions and velocities (Random::position<label>).
        for (label i = 0; i < in.resampleSize; ++i) {
            const label posi = std::min<label>(static_cast<label>(globalSample01() * double(nParticle)), nParticle - 1);
            const std::size_t k = mem[static_cast<std::size_t>(posi)];
            tg.positions.push_back(ic.P[k] + offset);
            tg.U.push_back(Vec3{static_cast<scalar>(ic.U[3 * k]), static_cast<scalar>(ic.U[3 * k + 1]),
                                static_cast<scalar>(ic.U[3 * k + 2])});
        }
        double sumPow3 = 0, dMin = 1e300, dMax = -1e300;
        for (std::size_t k : mem) {
            sumPow3 += ic.d[k] * ic.d[k] * ic.d[k];
            dMin = std::min(dMin, ic.d[k]);
            dMax = std::max(dMax, ic.d[k]);
        }
        const double volume = sumPow3 * 3.14159265358979323846 / 16.0;  // v1912's
        sumVolume += volume;
        tg.flowRate = volume / dTime;
        // distributionModels::general from the samples: bins of binWidth,
        // their left edges and counts, a piecewise linear pdf through them.
        const auto bin0 = static_cast<long long>(std::floor(dMin / binWidth));
        const auto bin1 = static_cast<long long>(std::ceil(dMax / binWidth));
        const long long nEntries = bin1 - bin0;
        if (nEntries < 2)
            throw std::runtime_error(rel + ": injector " + in.name + ": the diameters of tag " + std::to_string(g) +
                                     " fill fewer than two bins of binWidth (no size distribution)");
        tg.x.resize(static_cast<std::size_t>(nEntries));
        tg.y.assign(static_cast<std::size_t>(nEntries), 0.0);
        for (long long b = 0; b < nEntries; ++b) tg.x[static_cast<std::size_t>(b)] = double(bin0 + b) * binWidth;
        for (std::size_t k : mem) {
            const long long b = static_cast<long long>(std::floor(ic.d[k] / binWidth)) - bin0;
            if (b < 0 || b >= nEntries)
                throw std::runtime_error(rel + ": injector " + in.name + ": diameter " + std::to_string(ic.d[k]) +
                                         " is an exact multiple of binWidth at the top of the range (OpenFOAM "
                                         "v1912 writes past its bins there)");
            tg.y[static_cast<std::size_t>(b)] += 1;
        }
        const std::size_t ne = tg.x.size();
        tg.integral.assign(ne, 0.0);
        for (std::size_t i = 1; i < ne; ++i) {
            const double k = (tg.y[i] - tg.y[i - 1]) / (tg.x[i] - tg.x[i - 1] + rootVSmall);
            const double dd = tg.y[i - 1] - k * tg.x[i - 1];
            const double y1 = tg.x[i] * (0.5 * k * tg.x[i] + dd);
            const double y0 = tg.x[i - 1] * (0.5 * k * tg.x[i - 1] + dd);
            tg.integral[i] = (y1 - y0) + tg.integral[i - 1];
        }
        const double sumArea = tg.integral.back();
        for (std::size_t i = 0; i < ne; ++i) {
            tg.y[i] /= sumArea + rootVSmall;
            tg.integral[i] /= sumArea + rootVSmall;
        }
        in.tagged.push_back(std::move(tg));
    }
    for (Injector::Tagged& tg : in.tagged) {
        tg.start -= minTime;
        tg.end -= minTime;
    }
    in.volumeTotal = sumVolume;
    log_ << "    Read " << in.tagged.size() << " injectors with " << n << " total particles\n";
    in.duration = 0;
    for (std::size_t i = 0; i < in.tagged.size(); ++i)
        in.duration = i == 0 ? in.tagged[i].end : std::max(in.duration, in.tagged[i].end);
    if (applyMassTotal) {
        in.massTotal = in.volumeTotal * double(rho0_);
        std::ostringstream os;
        os.precision(case_.control().writePrecision);
        os << in.massTotal;
        log_ << "    Set mass to inject from distribution: " << os.str() << "\n";
    }
}

label KinematicCloud::taggedParcelsToInject(Injector& in, double t0, double t1) {
    (void)t0;
    in.nParcelsInjected += in.nParcelsInjected0;
    in.nParcelsInjected0 = 0;
    if (in.tagged.empty() || in.volumeTotal < 1e-300) return 0;
    double targetVolume = 0;
    for (const Injector::Tagged& tg : in.tagged)
        if (t1 > tg.start) targetVolume += tg.flowRate * (std::min(t1, tg.end) - tg.start);
    const auto targetParcels = static_cast<label>(
        std::round(double(in.tagged.size()) * in.parcelsPerInjector * targetVolume / in.volumeTotal));
    return targetParcels - in.nParcelsInjected;
}

double KinematicCloud::taggedVolumeToInject(const Injector& in, double t0, double t1) {
    double volume = 0;
    for (const Injector::Tagged& tg : in.tagged)
        if (t1 > tg.start && t1 <= tg.end) volume += tg.flowRate * (std::min(t1, tg.end) - t0);
    return volume;
}

void KinematicCloud::readInjector(const std::string& rel, const std::string& key, const io::Dictionary& d) {
    Injector in;
    in.name = key;
    const std::string type = d.get<std::string>("type");
    if (type == "manualInjection")
        in.type = 0;
    else if (type == "patchInjection")
        in.type = 1;
    else if (type == "coneNozzleInjection")
        in.type = 2;
    else if (type == "coneInjection" && foundation_)
        in.type = 3;
    else if (type == "injectedParticleInjection" && !foundation_)
        in.type = 4;
    else if (type == "injectedParticleDistributionInjection" && !foundation_)
        in.type = 5;
    else
        refuse("injectionModels", rel + ": injection model " + type +
                                      " is not supported yet (manualInjection, patchInjection, coneNozzleInjection, "
                                      "injectedParticleInjection, injectedParticleDistributionInjection)");
    if (foundation_ && in.type == 2)
        refuse("injectionModels", rel + ": OpenFOAM Foundation injection model " + type +
                                      " is not supported yet (manualInjection, patchInjection, coneInjection)");
    in.SOI = d.get<double>("SOI");
    in.minParticlesPerParcel = d.getOrDefault<double>("minParticlesPerParcel", 1.0);
    in.injectorId = d.getOrDefault<label>("injectorID", -1);
    in.massTotal = d.getOrDefault<double>("massTotal", 0.0);
    // OpenFOAM Foundation (v11+): uniformParcelSize instead of
    // parcelBasisType. Every parcel of a batch gets nParticle = mass/(size
    // sum(m_i/size_i)); with size = volume that is v1912's mass basis.
    std::string basis;
    // A positive nParticle without uniformParcelSize means uniformParcelSize
    // nParticle (OpenFOAM Foundation's InjectionModel default).
    const bool fixedN = d.found("nParticle") && d.get<double>("nParticle") > 0;
    if (!d.found("parcelBasisType") && (d.found("uniformParcelSize") || (foundation_ && fixedN))) {
        const std::string u = d.getOrDefault<std::string>("uniformParcelSize", "nParticle");
        if (u == "volume")
            basis = "mass";
        else if (u == "nParticle" && d.found("nParticle"))
            basis = "fixed";
        else
            refuse("parcelBasisType", rel + ": uniformParcelSize " + u +
                                          " is not supported yet (volume, or nParticle "
                                          "with a fixed nParticle)");
    } else {
        basis = d.get<std::string>("parcelBasisType");
    }
    if (basis == "mass")
        in.parcelBasis = 0;
    else if (basis == "number")
        in.parcelBasis = 1;
    else if (basis == "fixed") {
        in.parcelBasis = 2;
        in.nParticleFixed = d.get<double>("nParticle");
    } else
        refuse("parcelBasisType", rel + ": parcelBasisType " + basis);
    if (in.type == 4) {
        if (in.parcelBasis != 2)
            throw std::runtime_error(rel + ": injector " + key + ": parcel basis must be set to fixed");
        readInjectedParticles(in, rel, d);
        injectors_.push_back(std::move(in));
        return;
    }
    if (in.type == 5) {
        readInjectedParticleDistribution(in, rel, d);
        injectors_.push_back(std::move(in));
        return;
    }
    if (in.type != 2 && in.type != 3) in.U0 = d.get<Vec3>("U0");
    const io::Dictionary& sd = d.subDict("sizeDistribution");
    const std::string st = sd.get<std::string>("type");
    if (foundation_) {
        // distribution::New(dims, dict, sampleQ, owner.rndGen().generator()):
        // the generator is taken (one draw of the cloud's) whatever the type.
        const std::string ups = d.getOrDefault<std::string>("uniformParcelSize", "nParticle");
        const int sampleQ = ups == "volume" ? 3 : ups == "surfaceArea" ? 2 : 0;
        auto dist = std::make_shared<Distribution13>();
        dist->rnd = rnd13_.generator();
        if (sd.found("rndGenSeed")) dist->rnd = Random13(static_cast<std::uint64_t>(sd.get<label>("rndGenSeed")));
        const auto qOf = [&]() { return sampleQ - static_cast<int>(sd.get<double>("Q")); };
        if (st == "fixedValue") {
            dist->type = Distribution13::fixedValue;
            dist->value = sd.get<double>("value");
        } else if (st == "tabulatedDensity") {
            const int q = qOf();
            std::vector<double> num;
            {
                const std::string txt = io::toString(sd.lookupStream("distribution"));
                const char* c = txt.c_str();
                while (*c) {
                    char* e = nullptr;
                    const double v = std::strtod(c, &e);
                    if (e != c) {
                        num.push_back(v);
                        c = e;
                    } else {
                        ++c;
                    }
                }
            }
            if (num.size() < 4 || num.size() % 2)
                throw std::runtime_error(rel + ": " + key +
                                         ": tabulatedDensity distribution: (x density) pairs expected");
            std::vector<double> xs, ys;
            for (std::size_t i = 0; i < num.size(); i += 2) {
                xs.push_back(num[i]);
                ys.push_back(num[i + 1]);
            }
            dist->setTabulated(xs, ys, q);
        } else if (st == "RosinRammler") {
            if (qOf() != 0)
                refuse("sizeDistribution", rel + ": " + key +
                                               ": RosinRammler sampled for another size exponent than "
                                               "its Q (uniformParcelSize) is not supported yet");
            const double lo = sd.found("min") ? sd.get<double>("min") : sd.get<double>("minValue");
            const double hi = sd.found("max") ? sd.get<double>("max") : sd.get<double>("maxValue");
            dist->setRosinRammler(lo, hi, sd.get<double>("d"), sd.get<double>("n"));
        } else {
            refuse("sizeDistribution", rel + ": OpenFOAM Foundation size distribution " + st +
                                           " is not supported yet (fixedValue, tabulatedDensity, RosinRammler)");
        }
        in.dist13 = dist;
    } else if (st == "fixedValue") {
        in.sizeDist = 0;
        // Foundation: the value inline.
        in.dValue =
            sd.found("value") ? sd.get<double>("value") : sd.subDict("fixedValueDistribution").get<double>("value");
    } else if (st == "normal") {
        in.sizeDist = 1;
        const io::Dictionary& nd = sd.subDict("normalDistribution");
        // v2106+ spell these mu/sigma; the old names stay accepted.
        in.expectation = nd.found("mu") ? nd.get<double>("mu") : nd.get<double>("expectation");
        in.variance = nd.found("sigma") ? nd.get<double>("sigma") : nd.get<double>("variance");
        in.minValue = nd.get<double>("minValue");
        in.maxValue = nd.get<double>("maxValue");
        if (in.minValue < 0 || in.maxValue < in.minValue)
            throw std::runtime_error(rel + ": " + key + ": normal size distribution needs 0 <= minValue <= maxValue");
    } else if (st == "uniform") {
        in.sizeDist = 2;
        const io::Dictionary& ud = sd.subDict("uniformDistribution");
        in.minValue = ud.get<double>("minValue");
        in.maxValue = ud.get<double>("maxValue");
    } else if (st == "RosinRammler") {
        in.sizeDist = 3;
        const io::Dictionary& rd = sd.subDict("RosinRammlerDistribution");
        in.minValue = rd.get<double>("minValue");
        in.maxValue = rd.get<double>("maxValue");
        in.rrD = rd.get<double>("d");
        in.rrN = rd.get<double>("n");
        if (in.minValue < 0 || in.maxValue < in.minValue)
            throw std::runtime_error(rel + ": " + key + ": RosinRammler needs 0 <= minValue <= maxValue");
    } else {
        refuse("sizeDistribution",
               rel + ": size distribution " + st + " is not supported yet (fixedValue, normal, uniform, RosinRammler)");
    }
    if (in.type == 2) {
        readConeNozzle(in, rel, d);
        injectors_.push_back(std::move(in));
        return;
    }
    if (in.type == 3) {
        readFoundationCone(in, rel, d);
        injectors_.push_back(std::move(in));
        return;
    }
    if (in.type == 0) {
        in.positions = readVectorList(case_.constantDir() + "/" + d.get<std::string>("positionsFile"));
        const bool ignoreOut = d.getOrDefault<bool>("ignoreOutOfBounds", false);
        // updateMesh: the cells of the positions (-1: on another processor).
        std::vector<Vec3> keptPos;
        std::vector<Vec3> found = in.positions;
        const std::vector<label> fc = findOwnedCells(found);
        for (std::size_t k = 0; k < found.size(); ++k) {
            const Vec3 p = found[k];
            const label c = fc[k];
            if (c == -2) {
                if (!ignoreOut)
                    throw std::runtime_error(rel + ": cannot find parcel injection cell for position (" +
                                             std::to_string(p.x) + " " + std::to_string(p.y) + " " +
                                             std::to_string(p.z) + ")");
                continue;
            }
            keptPos.push_back(p);
            in.cells.push_back(c);
        }
        in.positions = keptPos;
        // OpenFOAM 13 locates each position with a particle constructed
        // for it, which takes a particle id: the injected parcels' origIds
        // start after them.
        if (foundation_) nextOrigId_ += static_cast<label>(in.positions.size());
        // The constructor samples one diameter per position.
        double v = 0;
        for (std::size_t k = 0; k < in.positions.size(); ++k) {
            in.diameters.push_back(sampleSize(in));
            v += std::pow(in.diameters.back(), 3);
        }
        in.volumeTotal = v * 3.14159265358979323846 / 6.0;
    } else if (foundation_) {
        readFoundationPatchInjection(in, rel, key, d);
    } else {
        in.duration = d.get<double>("duration");
        in.parcelsPerSecond = d.get<double>("parcelsPerSecond");
        // flowRateProfile: constant only.
        const io::TokenList& fr = d.lookupStream("flowRateProfile");
        std::vector<std::string> w;
        for (const io::Token& t : fr) w.push_back(io::toString(io::TokenList{t}));
        if (w.size() == 1)
            in.flowRate = std::stod(w[0]);
        else if (w.size() == 2 && w[0] == "constant")
            in.flowRate = std::stod(w[1]);
        else
            refuse("flowRateProfile", rel + ": " + key + ": flowRateProfile other than constant is not supported yet");
        const std::string patch = d.get<std::string>("patch");
        const PolyMesh& pm = mesh_.mesh();
        const Patch* pp = nullptr;
        for (const Patch& q : pm.patches)
            if (q.name == patch) pp = &q;
        if (!pp) throw std::runtime_error(rel + ": " + key + ": no patch " + patch);
        // patchInjectionBase::updateMesh: the patch faces' triangles and
        // their cumulative areas (starting with 0).
        in.triCumulative.push_back(0.0);
        for (label f = 0; f < pp->size; ++f) {
            const label gf = pp->start + f;
            const label* fv = pm.face(gf);
            std::vector<D3> pts;
            for (label k = 0; k < pm.faceSize(gf); ++k) pts.push_back(d3(pm.points[static_cast<std::size_t>(fv[k])]));
            if (pts.size() > 4)
                refuse("patch", rel + ": " + key + ": patch " + patch +
                                    " has faces with more than four vertices (not supported yet)");
            const std::vector<int> tri = faceTriangles(pts);
            for (std::size_t t = 0; t < tri.size(); t += 3) {
                in.triToFace.push_back(f);
                for (int j = 0; j < 3; ++j) in.triPts.push_back(fv[tri[t + static_cast<std::size_t>(j)]]);
                in.triCumulative.push_back(mag(
                    faceAreaNormal({pts[static_cast<std::size_t>(tri[t])], pts[static_cast<std::size_t>(tri[t + 1])],
                                    pts[static_cast<std::size_t>(tri[t + 2])]})));
            }
            in.cellOwners.push_back(pm.owner[static_cast<std::size_t>(gf)]);
        }
        for (std::size_t i = 1; i < in.triCumulative.size(); ++i) in.triCumulative[i] += in.triCumulative[i - 1];
        std::vector<double> magSf;
        for (label f = 0; f < pp->size; ++f) {
            const D3 a = d3(mesh_.geometry().faceAreas[static_cast<std::size_t>(pp->start + f)]);
            magSf.push_back(mag(a));
        }
        for (double m : magSf) in.patchArea += m;
        // sumTriMagSf: the processors' triangle areas, cumulative.
        {
            const double mine = in.triCumulative.back();
            std::vector<double> per{mine};
            if (parallel::active()) per = parallel::allGathervOf(std::vector<double>{mine});
            in.sumTriProc.assign(per.size() + 1, 0.0);
            for (std::size_t r = 0; r < per.size(); ++r) in.sumTriProc[r + 1] = in.sumTriProc[r] + per[r];
            if (parallel::active()) {
                double t = 0;
                for (double a : parallel::allGathervOf(std::vector<double>{in.patchArea})) t += a;
                in.patchArea = t;
            }
        }
        for (label f = 0; f < pp->size; ++f) {
            const D3 a = d3(mesh_.geometry().faceAreas[static_cast<std::size_t>(pp->start + f)]);
            const double m = magSf[static_cast<std::size_t>(f)];
            const D3 nrm{a.x / m, a.y / m, a.z / m};
            in.patchNormal.push_back(
                Vec3{static_cast<scalar>(nrm.x), static_cast<scalar>(nrm.y), static_cast<scalar>(nrm.z)});
        }
        in.volumeTotal = in.flowRate * in.duration;
    }
    injectors_.push_back(std::move(in));
}

namespace {

// A Function1 given as a number or `constant <number>` (others refused).
double constantFunction1(const io::Dictionary& d, const std::string& key, const std::string& where) {
    const io::TokenList& t = d.lookupStream(key);
    std::vector<std::string> w;
    for (const io::Token& k : t) w.push_back(io::toString(io::TokenList{k}));
    if (w.size() == 1) return std::stod(w[0]);
    if (w.size() == 2 && w[0] == "constant") return std::stod(w[1]);
    refuse(key, where + ": " + key + " other than a constant is not supported yet");
}

}  // namespace

void KinematicCloud::readFoundationPatchInjection(Injector& in, const std::string& rel, const std::string& key,
                                                  const io::Dictionary& d) {
    // PatchInjection (OpenFOAM 13): duration, a mass flow rate (or massTotal
    // over the duration), parcelsPerSecond; parcels placed on the patch's
    // face triangles by area.
    const std::string where = rel + ": " + key;
    in.duration = d.get<double>("duration");
    in.parcelsPerSecond = constantFunction1(d, "parcelsPerSecond", where);
    if (d.found("massFlowRate")) {
        in.massFlowRate13 = constantFunction1(d, "massFlowRate", where);
        // flowRateProfile is not read when the mass flow rate is given.
        if (const io::Entry* e = d.findEntry("flowRateProfile")) e->markUsed();
    } else if (d.found("massTotal")) {
        if (d.found("flowRateProfile")) {
            // massTotal/integral(profile) * profile: constant profiles only.
            const double p = constantFunction1(d, "flowRateProfile", where);
            in.massFlowRate13 = in.massTotal / (p * in.duration) * p;
        } else {
            in.massFlowRate13 = in.massTotal / in.duration;
        }
    } else if (in.parcelBasis != 2) {
        throw std::runtime_error(where + ": massFlowRate or massTotal expected");
    }
    const std::string patch = d.get<std::string>("patchName");
    const PolyMesh& pm = mesh_.mesh();
    const Patch* pp = nullptr;
    for (const Patch& q : pm.patches)
        if (q.name == patch) pp = &q;
    if (!pp) throw std::runtime_error(where + ": no patch " + patch);
    in.patchStart13 = pp->start;
    if (mesh_.nGeometricD() < 3)
        refuse("injectionModels", where + ": OpenFOAM Foundation patchInjection on a 2-D mesh is not supported yet");
    // patchInjectionBase::topoChange: cumulative areas of each face's tet
    // triangles (tetIndices::faceTri) and of the faces.
    const std::vector<label>& base = mesh_.tetBasePtIs();
    double patchArea = 0;
    for (label f = 0; f < pp->size; ++f) {
        const label gf = pp->start + f;
        const label* fv = pm.face(gf);
        const label n = pm.faceSize(gf);
        label b = base[static_cast<std::size_t>(gf)];
        if (b < 0) b = 0;
        std::vector<double> tri;
        double faceArea = 0;
        for (label t = 0; t < n - 2; ++t) {
            const label fp = (t + 1 + b) % n;
            const label op = fp == n - 1 ? 0 : fp + 1;
            const D3 A = d3(pm.points[static_cast<std::size_t>(fv[b])]);
            const D3 B = d3(pm.points[static_cast<std::size_t>(fv[fp])]);
            const D3 C = d3(pm.points[static_cast<std::size_t>(fv[op])]);
            faceArea += mag(0.5 * cross(B - A, C - A));
            tri.push_back(faceArea);
        }
        patchArea += faceArea;
        in.sumFaceArea13.push_back(patchArea);
        in.sumFaceTriArea13.push_back(std::move(tri));
    }
    in.patchArea = patchArea;
}

TrackState KinematicCloud::foundationPatchPosition(const Injector& in) {
    // findArea: the entry an area falls in of cumulative areas, searched
    // from the end, the area left measured from that entry's start.
    const auto findArea = [](const std::vector<double>& areas, double& area) -> label {
        for (std::size_t i = areas.size(); i > 0; --i)
            if (area >= areas[i - 1]) {
                area -= areas[i - 1];
                return static_cast<label>(i);
            }
        return 0;
    };
    double area = rnd13_.scalar01() * in.patchArea;
    const std::vector<double> proc{in.patchArea};
    findArea(proc, area);
    const label f = findArea(in.sumFaceArea13, area);
    const label t = findArea(in.sumFaceTriArea13[static_cast<std::size_t>(f)], area);
    // barycentric2D01: s then t, reflected into the triangle.
    double a = rnd13_.scalar01();
    double c = rnd13_.scalar01();
    if (a + c > 1) {
        a = 1 - a;
        c = 1 - c;
    }
    TrackState st;
    const label gf = in.patchStart13 + f;
    st.cell = mesh_.mesh().owner[static_cast<std::size_t>(gf)];
    st.y = Bary{0, static_cast<scalar>(1 - a - c), static_cast<scalar>(a), static_cast<scalar>(c)};
    st.tetFace = gf;
    st.tetPt = t + 1;
    st.face = gf;
    st.stepFraction = 0;
    return st;
}

double KinematicCloud::sampleSize(const Injector& in) {
    if (in.dist13) return in.dist13->sample();
    if (in.sizeDist == 0) return in.dValue;
    if (in.sizeDist == 3) {
        // distributionModels::RosinRammler::sample
        const double K = 1.0 - std::exp(-std::pow((in.maxValue - in.minValue) / in.rrD, in.rrN));
        const double y = rnd_.sample01();
        return in.minValue + in.rrD * std::pow(-std::log(1.0 - y * K), 1.0 / in.rrN);
    }
    // distributionModels::uniform::sample: Random::position(min, max).
    if (in.sizeDist == 2) return in.minValue + rnd_.sample01() * (in.maxValue - in.minValue);
    // distributionModels::normal::sample: a truncated normal through an
    // approximate inverse error function (a = 0.147).
    const double a = std::erf((in.minValue - in.expectation) / in.variance);
    const double b = std::erf((in.maxValue - in.expectation) / in.variance);
    const double y = rnd_.sample01() * (b - a) + a;
    constexpr double ka = 0.147;
    const double k = 2.0 / (3.14159265358979323846 * ka) + 0.5 * std::log(1.0 - y * y);
    const double h = std::log(1.0 - y * y) / ka;
    double x = std::sqrt(-k + std::sqrt(k * k - h));
    if (y < 0.0) x *= -1.0;
    x = x * in.variance + in.expectation;
    return std::min(std::max(x, in.minValue), in.maxValue);
}

void KinematicCloud::inject(double time, double deltaT) {
    // InjectionModelList::inject: each model in turn creates its parcels
    // one after the other (the random numbers are drawn here, on the host,
    // in OpenFOAM's order), each parcel then moves over its own Lagrangian
    // time step. The moves draw no random numbers, so all new parcels are
    // placed and moved together afterwards, in creation order.
    const double pi = 3.14159265358979323846;
    const label nGD = mesh_.nGeometricD();
    const int* gD = mesh_.geometricD();
    const Vec3 mid = mesh_.boundsMidpoint();
    HostParcels hn;
    hn.nY = parcels_.nY;
    hn.nSpray = parcels_.nSpray;
    std::vector<Vec3> pos;
    std::vector<scalar> lagDt, sf0;
    std::vector<label> directNew;  // placed by coordinates: not located
    std::vector<label> fromInjector, injAdded(injectors_.size(), 0);
    std::vector<scalar> pHost;  // the carrier pressure (spray parcels)
    for (std::size_t ii = 0; ii < injectors_.size(); ++ii) {
        Injector& in = injectors_[ii];
        // prepareForNextTimeStep
        label newParcels = 0;
        double newVolumeFraction = 0;
        bool valid = false;
        if (foundation_) {
            // OpenFOAM 13 InjectionModel::inject: the parcels and mass
            // between the times, the remainders deferred.
            const double t0 = (time - deltaT) - in.SOI, t1 = time - in.SOI;
            double nInj = 0, mInj = 0;
            if (in.type == 0) {
                // ManualInjection: everything at SOI.
                const bool now = 0.0 >= t0 && 0.0 < t1;
                nInj = now ? double(in.positions.size()) : 0.0;
                mInj = now ? in.massTotal : 0.0;
            } else if (in.type == 3) {
                // ConeInjection: the integrals of parcelsPerSecond and the
                // mass flow rate.
                if (t1 >= 0 && t0 < in.duration) {
                    const double a = std::max(t0, 0.0), b = std::min(t1, in.duration);
                    nInj = in.pps13.integrate13(a, b);
                    mInj = in.mScale13 * in.massFlowRate13f.integrate13(a, b);
                }
            } else if (t1 >= 0 && t0 < in.duration) {
                // PatchInjection: the integrals of the constant rates.
                const double a = std::max(t0, 0.0), b = std::min(t1, in.duration);
                nInj = (b - a) * in.parcelsPerSecond;
                mInj = (b - a) * in.massFlowRate13;
            }
            const double nRaw = nInj + in.nParcelsDeferred;
            newParcels = static_cast<label>(std::floor(nRaw));
            in.nParcelsDeferred = nRaw - double(newParcels);
            if (in.parcelBasis != 2) {
                const double mass = mInj + in.massDeferred;
                in.massDeferred = newParcels > 0 ? 0.0 : mass;
                in.foundationMass = mass;
                if (mass == 0) {
                    newParcels = 0;
                    in.nParcelsDeferred = 0;
                }
            }
            valid = newParcels > 0;
        } else if (time < in.SOI) {
            in.timeStep0 = time;
        } else {
            const double t0 = in.timeStep0 - in.SOI, t1 = time - in.SOI;
            double volume = 0;
            if (in.type == 0) {
                // ManualInjection: everything at SOI
                newParcels = (0.0 >= t0 && 0.0 < t1) ? static_cast<label>(in.positions.size()) : 0;
                volume = (0.0 >= t0 && 0.0 < t1) ? in.volumeTotal : 0.0;
            } else if (in.type == 4) {
                // InjectedParticleInjection: the particles with times in [t0, t1).
                for (std::size_t k = 0; k < in.ipTime.size(); ++k)
                    if (in.ipTime[k] >= t0 && in.ipTime[k] < t1) {
                        ++newParcels;
                        volume += in.ipVolume[k];
                    }
            } else if (in.type == 5) {
                newParcels = taggedParcelsToInject(in, t0, t1);
                volume = taggedVolumeToInject(in, t0, t1);
            } else if (in.type == 2) {
                // ConeNozzleInjection: parcelsPerSecond (no extra parcel),
                // the volume of the flow rate profile
                if (t0 >= 0.0 && t0 < in.duration) {
                    newParcels = static_cast<label>(std::floor((t1 - t0) * in.parcelsPerSecond));
                    volume = in.flowRateProfile.integrate(t0, t1);
                }
            } else if (t0 >= 0.0 && t0 < in.duration) {
                // PatchInjection: parcelsPerSecond, one more with the
                // probability of the remainder
                const double nParcels = (t1 - t0) * in.parcelsPerSecond;
                const double rndPos = 0.0 + globalSample01() * (1.0 - 0.0);
                newParcels = static_cast<label>(std::floor(nParcels));
                if (newParcels > 0 && nParcels - double(newParcels) > rndPos) ++newParcels;
                volume = in.flowRate * (t1 - t0);
            }
            newVolumeFraction = volume / (in.volumeTotal + 1e-150);
            if (newVolumeFraction > 0) {
                if (newParcels > 0) {
                    in.timeStep0 = time;
                    valid = true;
                }
            } else {
                in.timeStep0 = time;
            }
        }
        double delayed = 0, massAdded = 0;
        label added = 0;
        if (valid) {
            // timeEnd(): injectedParticleInjection's is the last particle's
            // time (not offset by SOI, as v1912).
            const double timeEnd = in.type == 0                     ? 1e-150
                                   : (in.type == 4 || in.type == 5) ? in.duration
                                                                    : in.SOI + in.duration;
            const double dur = std::max(0.0, std::min(deltaT, std::min(time - in.SOI, timeEnd - in.time0)));
            const double pad = std::max(0.0, in.SOI - in.time0);
            // OpenFOAM 13: injection across the step from time0 = time - deltaT.
            const double ft0 = time - deltaT;
            const double fdur =
                std::max(0.0, std::min(deltaT, std::min(time - in.SOI, (in.type == 0 ? in.SOI : timeEnd) - ft0)));
            const double fpad = std::max(0.0, in.SOI - ft0);
            const std::size_t firstNew = hn.size();
            for (label k = 0; k < newParcels; ++k) {
                const double timeInj =
                    foundation_ ? ft0 + fpad + fdur * k / newParcels : in.time0 + pad + dur * k / newParcels;
                Vec3 p;
                label cell;
                D3v coneNormal;
                bool direct = false;
                TrackState st13;
                double rCone = 0;
                D3 tanCone{};
                if (in.type == 3) {
                    // ConeInjection::setPositionAndCell.
                    if (in.injectionMethod == 0) {
                        p = in.positions[0];
                        cell = in.injectorCell;
                    } else {
                        const double beta = 2 * pi * rnd13_.scalar01();
                        const double frac = rnd13_.scalar01();
                        const D3 n = coneNormalised(in.direction);
                        const D3 t1v = normalised13(perpendicular13(n));
                        const D3 t2v = normalised13(cross(n, t1v));
                        tanCone = t1v * std::cos(beta) + t2v * std::sin(beta);
                        const double dd = std::sqrt((1 - frac) * (in.innerDiameter * in.innerDiameter) +
                                                    frac * (in.outerDiameter * in.outerDiameter));
                        const D3 q = D3{in.position.x, in.position.y, in.position.z} + dd / 2 * tanCone;
                        p = Vec3{static_cast<scalar>(q.x), static_cast<scalar>(q.y), static_cast<scalar>(q.z)};
                        cell = findCellAtPosition(p);
                        if (cell < 0) continue;
                        // findCellAtPosition located it with a particle.
                        ++nextOrigId_;
                    }
                } else if (foundation_ && in.type == 1) {
                    // On a patch face triangle: placed by its coordinates.
                    st13 = foundationPatchPosition(in);
                    cell = st13.cell;
                    direct = true;
                } else if (in.type == 0) {
                    p = in.positions[static_cast<std::size_t>(k)];
                    cell = in.cells[static_cast<std::size_t>(k)];
                    if (cell < 0) continue;  // another processor's
                } else if (in.type == 4) {
                    ++in.ipCurrent;
                    p = in.positions[static_cast<std::size_t>(in.ipCurrent)];
                    cell = in.cells[static_cast<std::size_t>(in.ipCurrent)];
                } else if (in.type == 5) {
                    // InjectedParticleDistributionInjection::setPositionAndCell:
                    // a random injector, a random sample of its positions.
                    auto position = [&](std::size_t n) {
                        const auto m = static_cast<label>(n);
                        return static_cast<std::size_t>(
                            std::min<label>(static_cast<label>(globalSample01() * double(m)), m - 1));
                    };
                    in.taggedCurrent = position(in.tagged.size());
                    in.sampleCurrent = position(static_cast<std::size_t>(in.resampleSize));
                    p = in.tagged[in.taggedCurrent].positions[in.sampleCurrent];
                    cell = findCellAtPosition(p);
                    if (cell < 0)
                        throw std::runtime_error("cloud " + name_ + ": injector " + in.name +
                                                 ": cannot find parcel injection cell for (" + std::to_string(p.x) +
                                                 " " + std::to_string(p.y) + " " + std::to_string(p.z) + ")");
                } else if (in.type == 2) {
                    // ConeNozzleInjection::setPositionAndCell
                    const double beta = 2.0 * pi * globalSample01();
                    const double cb = std::cos(beta), sb = std::sin(beta);
                    coneNormal = D3v{in.tanVec1.x * cb + in.tanVec2.x * sb, in.tanVec1.y * cb + in.tanVec2.y * sb,
                                     in.tanVec1.z * cb + in.tanVec2.z * sb};
                    if (in.injectionMethod == 0) {
                        p = Vec3{static_cast<scalar>(in.position.x), static_cast<scalar>(in.position.y),
                                 static_cast<scalar>(in.position.z)};
                        cell = in.injectorCell;
                        if (cell < 0) continue;  // another processor's
                    } else {
                        const double frac = globalSample01();
                        const double dr = in.outerDiameter - in.innerDiameter;
                        const double r = 0.5 * (in.innerDiameter + frac * dr);
                        p = Vec3{static_cast<scalar>(in.position.x + r * coneNormal.x),
                                 static_cast<scalar>(in.position.y + r * coneNormal.y),
                                 static_cast<scalar>(in.position.z + r * coneNormal.z)};
                        std::vector<Vec3> ps{p};
                        cell = findOwnedCells(ps)[0];
                        p = ps[0];
                        if (cell == -2)
                            throw std::runtime_error("cloud " + name_ + ": injector " + in.name +
                                                     ": cannot find the parcel injection cell");
                        if (cell < 0) continue;  // another processor's
                    }
                } else {
                    // patchInjectionBase::setPositionAndCell
                    const double areaFraction = 0.0 + globalSample01() * (in.patchArea - 0.0);
                    // The processor whose share of the patch area holds
                    // areaFraction (none beyond the last).
                    if (in.cellOwners.empty()) continue;
                    std::size_t proci = 0;
                    for (std::size_t i = in.sumTriProc.size(); i-- > 0;)
                        if (areaFraction >= in.sumTriProc[i]) {
                            proci = i;
                            break;
                        }
                    if (proci != static_cast<std::size_t>(parallel::active() ? parallel::myRank() : 0)) continue;
                    const double offset = in.sumTriProc[proci];
                    std::size_t tri = 0;
                    for (std::size_t i = in.triCumulative.size(); i-- > 0;)
                        if (areaFraction > in.triCumulative[i] + offset) {
                            tri = i;
                            break;
                        }
                    const auto facei = static_cast<std::size_t>(in.triToFace[tri]);
                    cell = in.cellOwners[facei];
                    const PolyMesh& pm = mesh_.mesh();
                    const D3 A = d3(pm.points[static_cast<std::size_t>(in.triPts[3 * tri])]);
                    const D3 B = d3(pm.points[static_cast<std::size_t>(in.triPts[3 * tri + 1])]);
                    const D3 C = d3(pm.points[static_cast<std::size_t>(in.triPts[3 * tri + 2])]);
                    // barycentric2D01(sample01(), sample01()): GCC evaluates
                    // the arguments right to left.
                    double t = rnd_.sample01();
                    double s = rnd_.sample01();
                    if (s + t > 1) {
                        s = 1 - s;
                        t = 1 - t;
                    }
                    const double b0 = 1 - s - t;
                    const D3 pf = (b0 * A + s * B) + t * C;
                    const double a = 0.1 + rnd_.sample01() * (0.5 - 0.1);
                    const D3 pc = d3(mesh_.geometry().cellCentres[static_cast<std::size_t>(cell)]);
                    const D3 n = d3(in.patchNormal[facei]);
                    const D3 dd = std::abs(dot(pf - pc, n)) * n;
                    const D3 q = pf - a * dd;
                    p = Vec3{static_cast<scalar>(q.x), static_cast<scalar>(q.y), static_cast<scalar>(q.z)};
                    if (!mesh_.insideCellTets(cell, p)) {
                        cell = mesh_.findCell(p);
                        if (cell < 0)
                            throw std::runtime_error(
                                "cloud " + name_ + ": injector " + in.name +
                                ": a patch injection point is in no cell's tets (OpenFOAM then picks a random "
                                "point in the face's cell, which is not supported yet)");
                    }
                }
                // constrainToMeshCentre (2-D)
                if (nGD <= 2) {
                    if (gD[0] == -1) p.x = mid.x;
                    if (gD[1] == -1) p.y = mid.y;
                    if (gD[2] == -1) p.z = mid.z;
                }
                const double dt = foundation_ ? timeInj - ft0 : time - timeInj;
                // setParcelThermoProperties: the density (spray parcels:
                // the liquids' at the cell pressure and T0).
                double rhoP = rho0_;
                SprayLiquid sl{};
                if (reacting_.spray) {
                    if (pHost.empty()) pHost = pc_->toHost();
                    sl = sprayLiquid(double(pHost[static_cast<std::size_t>(cell)]), reacting_.T0);
                    rhoP = sl.rho;
                }
                double dk;
                Vec3 U = in.U0;
                if (in.type == 2) {
                    // ConeNozzleInjection::setProperties: a direction in the
                    // cone, the velocity, then the size.
                    const double t = timeInj - in.SOI;
                    const double ti = in.thetaInner.value(t), to = in.thetaOuter.value(t);
                    const double coneAngle = (rnd_.sample01() * (to - ti) + ti) * pi / 180.0;
                    const double alpha = std::sin(coneAngle), dcorr = std::cos(coneAngle);
                    D3v dv{dcorr * in.direction.x, dcorr * in.direction.y, dcorr * in.direction.z};
                    dv.x += alpha * coneNormal.x;
                    dv.y += alpha * coneNormal.y;
                    dv.z += alpha * coneNormal.z;
                    const double mdv = std::sqrt(dv.x * dv.x + dv.y * dv.y + dv.z * dv.z);
                    if (mdv < 1e-150)
                        dv = D3v{};
                    else
                        dv = D3v{dv.x / mdv, dv.y / mdv, dv.z / mdv};
                    double Umag = in.UMag;
                    if (in.flowType == 1) {
                        const double Ao = 0.25 * pi * in.outerDiameter * in.outerDiameter;
                        const double Ai = 0.25 * pi * in.innerDiameter * in.innerDiameter;
                        const double massFlowRate = in.massTotal * in.flowRateProfile.value(t) / in.volumeTotal;
                        Umag = massFlowRate / (rhoP * in.Cd.value(t) * (Ao - Ai));
                    }
                    U = Vec3{static_cast<scalar>(Umag * dv.x), static_cast<scalar>(Umag * dv.y),
                             static_cast<scalar>(Umag * dv.z)};
                    dk = sampleSize(in);
                } else if (in.type == 3) {
                    // ConeInjection::setProperties: the angle from the axis
                    // and the tangent (disc: from the position), the
                    // velocity, then the size.
                    const double t = timeInj - in.SOI;
                    const D3 n = coneNormalised(in.direction);
                    const D3 pos0{in.position.x, in.position.y, in.position.z};
                    double theta;
                    D3 tanVec;
                    if (in.injectionMethod == 0) {
                        const double beta = 2 * pi * rnd13_.scalar01();
                        const double frac = rnd13_.scalar01();
                        const D3 t1v = normalised13(perpendicular13(n));
                        const D3 t2v = normalised13(cross(n, t1v));
                        tanVec = t1v * std::cos(beta) + t2v * std::sin(beta);
                        const double ti = in.thetaInner.value(t), to = in.thetaOuter.value(t);
                        theta = std::sqrt((1 - frac) * (ti * ti) + frac * (to * to));
                    } else {
                        const D3 rp = d3(p) - pos0;
                        const double r = std::sqrt(dot(rp, rp));
                        const double frac = (2 * r - in.innerDiameter) / (in.outerDiameter - in.innerDiameter);
                        tanVec = normalised13(rp);
                        theta = (1 - frac) * in.thetaInner.value(t) + frac * in.thetaOuter.value(t);
                    }
                    (void)rCone;
                    (void)tanCone;
                    const D3 dirVec = normalised13(std::cos(theta) * n + std::sin(theta) * tanVec);
                    double Umag;
                    if (in.flowType == 0) {
                        Umag = in.Umag13.value(t);
                    } else {
                        const double A =
                            0.25 * pi * (in.outerDiameter * in.outerDiameter - in.innerDiameter * in.innerDiameter);
                        Umag = in.mScale13 * in.massFlowRate13f.value(t) / (rhoP * in.Cd.value(t) * A);
                    }
                    U = Vec3{static_cast<scalar>(Umag * dirVec.x), static_cast<scalar>(Umag * dirVec.y),
                             static_cast<scalar>(Umag * dirVec.z)};
                    dk = sampleSize(in);
                } else if (in.type == 4) {
                    U = in.ipU[static_cast<std::size_t>(in.ipCurrent)];
                    dk = in.diameters[static_cast<std::size_t>(in.ipCurrent)];
                } else if (in.type == 5) {
                    const Injector::Tagged& tg = in.tagged[in.taggedCurrent];
                    U = tg.U[in.sampleCurrent];
                    dk = sampleGeneral(tg.x, tg.y, tg.integral, rnd_.sample01());
                    ++in.nParcelsInjected0;
                } else {
                    dk = in.type == 0 ? in.diameters[static_cast<std::size_t>(k)] : sampleSize(in);
                }
                if (nGD < 3) {
                    if (gD[0] == -1) U.x = 0;
                    if (gD[1] == -1) U.y = 0;
                    if (gD[2] == -1) U.z = 0;
                }
                // setNumberOfParticles
                const double vp = pi / 6.0 * (dk * dk * dk);
                double npart = in.nParticleFixed;
                if (in.parcelBasis == 0)
                    npart = (newVolumeFraction * (in.massTotal / rhoP) + in.delayedVolume) / (newParcels * vp);
                else if (in.parcelBasis == 1)
                    npart = in.massTotal / (rhoP * in.volumeTotal);
                // Foundation: the number of particles is set once the
                // batch is complete (setNumberOfParticles).
                if (foundation_) npart = in.parcelBasis == 2 ? in.nParticleFixed : 0.0;
                const label oid = nextOrigId_++;
                const scalar npS = static_cast<scalar>(npart);
                if (!foundation_ && npS < static_cast<scalar>(in.minParticlesPerParcel)) {
                    delayed += double(npS) * (pi / 6.0 * (dk * dk * dk));
                    continue;
                }
                ++added;
                if (!foundation_) massAdded += double(npS) * (rhoP * vp);
                TrackState st;
                st.cell = cell;
                st.y = Bary{scalar(1) - 3 * kTrackSmall, kTrackSmall, kTrackSmall, kTrackSmall};
                st.tetFace =
                    mesh_.cellFaces()[static_cast<std::size_t>(mesh_.cellOffsets()[static_cast<std::size_t>(cell)])];
                st.tetPt = 1;
                st.face = -1;
                st.stepFraction = 0;
                if (direct) st = st13;
                pushNewParcel(hn, st, U, static_cast<scalar>(dk), static_cast<scalar>(rhoP), npS, oid, in.injectorId);
                if (reacting_.kind != CloudKind::kinematic) setParcelThermo(hn, hn.size() - 1);
                if (reacting_.spray) {
                    // SprayCloud: the liquids' Cp, sigma and mu;
                    // checkParcelProperties: position0, d0, y0, yDot0 and
                    // the atomization model's liquid core (none: 0).
                    const std::size_t kk = hn.size() - 1;
                    hn.Cp[kk] = static_cast<scalar>(sl.Cp);
                    scalar* sp = hn.spray.data() + kk * kSprayFields;
                    sp[spSigma] = static_cast<scalar>(sl.sigma);
                    sp[spMu] = static_cast<scalar>(sl.mu);
                    sp[spD0] = static_cast<scalar>(dk);
                    sp[spY] = static_cast<scalar>(reacting_.y0);
                    sp[spYDot] = static_cast<scalar>(reacting_.yDot0);
                    sp[spLiquidCore] = 0;
                    sp[spPos0x] = p.x;
                    sp[spPos0y] = p.y;
                    sp[spPos0z] = p.z;
                }
                pos.push_back(p);
                directNew.push_back(direct ? 1 : 0);
                lagDt.push_back(static_cast<scalar>(dt));
                // checkParcelProperties: stepFraction = (carrierDt - lagrangianDt)/carrierDt
                // (Foundation: dt/trackTime, the part of the step already gone)
                sf0.push_back(static_cast<scalar>(foundation_ ? dt / deltaT : (deltaT - dt) / deltaT));
                fromInjector.push_back(static_cast<label>(ii));
            }
            if (foundation_) {
                // setNumberOfParticles: nParticle = mass/size/sum(m_i/size_i)
                // (uniformParcelSize volume), then the mass introduced.
                const auto vol = [&](std::size_t k) {
                    const double dd = double(hn.d[k]);
                    return pi / 6.0 * (dd * dd * dd);
                };
                if (in.parcelBasis != 2) {
                    double sum = 0;
                    for (std::size_t k = firstNew; k < hn.size(); ++k) sum += (double(hn.rho[k]) * vol(k)) / vol(k);
                    for (std::size_t k = firstNew; k < hn.size(); ++k)
                        hn.nParticle[k] = static_cast<scalar>(in.foundationMass / vol(k) / sum);
                }
                for (std::size_t k = firstNew; k < hn.size(); ++k)
                    massAdded += double(hn.nParticle[k]) * (double(hn.rho[k]) * vol(k));
            }
        }
        if (parallel::active()) {
            // returnReduce: the totals of all processors.
            double v[3] = {delayed, massAdded, double(added)};
            double t[3] = {0, 0, 0};
            const std::vector<double> all = parallel::allGathervOf(std::vector<double>(v, v + 3));
            for (std::size_t r = 0; r < all.size(); r += 3)
                for (int j = 0; j < 3; ++j) t[j] += all[r + static_cast<std::size_t>(j)];
            delayed = t[0];
            massAdded = t[1];
            added = static_cast<label>(t[2]);
        }
        in.delayedVolume = delayed;
        injAdded[ii] = added;
        in.parcelsAddedTotal += added;
        in.massInjected += massAdded;
        in.time0 = time;
        ++in.nInjections;
    }
    const label nNew = static_cast<label>(hn.size());
    if (nNew > 0) {
        // particle(mesh, position, celli): locate, tracking from the cell
        // centre to the position.
        Array<TrackState> S(hn.state);
        Array<Vec3> X(pos);
        Array<label> DN(directNew);
        TrackState* ps = S.data();
        const Vec3* px = X.data();
        const label* dn = DN.data();
        const TrackMeshView mv = mesh_.view();
        label* failed = failed_.data();
        parallel_for(1, VELA_LAMBDA(label) { failed[0] = 0; });
        parallel_for(
            nNew, VELA_LAMBDA(label i) {
                if (dn[i]) return;
                TrackState s = ps[i];
                bool ok = true;
                track(mv, s, px[i] - position(mv, s), 0, ok);
                if (!ok || onFace(s)) failed[0] = 1;
                ps[i] = s;
            });
        if (failed_.toHost()[0])
            throw std::runtime_error("cloud " + name_ +
                                     ": an injection position could not be reached from its cell centre "
                                     "(a position outside the mesh is not supported yet)");
        hn.state = S.toHost();
        for (std::size_t k = 0; k < hn.size(); ++k) hn.state[k].stepFraction = sf0[k];
        ParcelArrays np;
        np.upload(hn);
        Array<scalar> tt(lagDt);
        // Foundation: no move at injection (the motion takes the parcels
        // from their step fraction).
        if (!foundation_) move(np, 0, true, false, &tt);
        // Kept parcels join the cloud (typeId = injector id).
        // Kept parcels are appended on the device (no round trip of the
        // whole cloud).
        parcels_.appendKept(np, np.keep.toHost());
    }
    for (std::size_t ii = 0; ii < injectors_.size(); ++ii)
        if (injAdded[ii] > 0)
            log_ << "\nCloud: " << name_ << " injector: " << injectors_[ii].name << "\n    Added " << injAdded[ii]
                 << " new parcels\n\n";
}

void KinematicCloud::evolve(double time, double deltaT) {
    if (!active_) return;
    log_ << "\nSolving " << mesh_.nGeometricD() << "-D cloud " << name_ << "\n";
    if (coupled_) {
        // resetSourceTerms
        const label nc = mesh_.mesh().nCells;
        if (UTrans_.size() != nc) {
            UTrans_.resize(nc);
            UCoeff_.resize(nc);
        }
        Vec3* ut = UTrans_.data();
        scalar* uc = UCoeff_.data();
        parallel_for(
            nc, VELA_LAMBDA(label c) {
                ut[c] = Vec3{0, 0, 0};
                uc[c] = 0;
            });
        resetThermoSources();
    }
    if (foundation_) {
        // OpenFOAM 13 Cloud::changeTimeStep: the step fractions are reset
        // before the injection, which then starts new parcels part way
        // through the step.
        const label n = parcels_.size();
        if (n > 0) {
            TrackState* s = parcels_.state.data();
            parallel_for(n, VELA_LAMBDA(label i) { s[i].stepFraction = 0; });
        }
    }
    inject(time, deltaT);
    if (!collision_) {
        // KinematicCloud::motion: Cloud::move over the whole step.
        linearTrack(static_cast<scalar>(deltaT));
        if (mppic_) mppicMotion(static_cast<scalar>(deltaT));
    } else {
        // CollidingCloud::motion: move-collide sub-cycles.
        const label nSub = collision_->nSubCycles(parcels_, deltaT);
        if (nSub > 1) log_ << "    " << nSub << " move-collide subCycles\n";
        const scalar dt = static_cast<scalar>(nSub > 1 ? deltaT / static_cast<double>(nSub) : deltaT);
        for (label k = 0; k < nSub; ++k) {
            halfStep(dt);
            linearTrack(dt);
            collision_->collide(parcels_, dt, *Ub_);
            halfStep(dt);
        }
    }
    if (coupled_) {
        // scaleSources: the relaxation coefficient of the U source scheme.
        const scalar coeff = static_cast<scalar>(sourceCoeffU_);
        Vec3* ut = UTrans_.data();
        scalar* uc = UCoeff_.data();
        parallel_for(
            mesh_.mesh().nCells, VELA_LAMBDA(label c) {
                ut[c] *= coeff;
                uc[c] *= coeff;
            });
        if (hsTrans_.size()) {
            const scalar ch = static_cast<scalar>(sourceCoeffH_), cr = static_cast<scalar>(sourceCoeffRho_);
            scalar* hs = hsTrans_.data();
            scalar* hc = hsCoeff_.data();
            scalar* rt = rhoTrans_.data();
            const label nc = mesh_.mesh().nCells;
            const label nr = rhoTrans_.size();
            parallel_for(
                nc, VELA_LAMBDA(label c) {
                    hs[c] *= ch;
                    hc[c] *= ch;
                });
            parallel_for(nr, VELA_LAMBDA(label c) { rt[c] *= cr; });
        }
    }
    info();
}

void KinematicCloud::halfStep(scalar dt) {
    // CollidingParcel tpVelocityHalfStep: U += dt/2 f/m, L += dt/2 torque.
    const label n = parcels_.size();
    if (n == 0) return;
    Vec3* U = parcels_.U.data();
    Vec3* L = parcels_.angularMomentum.data();
    const Vec3* f = parcels_.f.data();
    const Vec3* T = parcels_.torque.data();
    const scalar* d = parcels_.d.data();
    const scalar* rho = parcels_.rho.data();
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar mass = rho[i] * (kPi / scalar(6) * (d[i] * d[i] * d[i]));
            U[i] += scalar(0.5) * dt * f[i] / mass;
            L[i] += scalar(0.5) * dt * T[i];
        });
}

void KinematicCloud::mppicMotion(scalar dt) {
    // MPPICCloud::motion after the linear track: damping and packing
    // corrections (computed without moving, then a corrector move), then
    // the isotropy model.
    if (mppic_->dampingActive()) {
        mppic_->updateAverages(parcels_);
        mppic_->dampingCorrection(parcels_, dt);
        linearTrack(dt, true);
    }
    if (mppic_->packingActive()) {
        mppic_->updateAverages(parcels_);
        mppic_->packingCorrection(parcels_, dt);
        linearTrack(dt, true);
    }
    if (mppic_->isotropyActive()) {
        mppic_->updateAverages(parcels_);
        mppic_->isotropy(parcels_, dt);
    }
}

namespace {

// The per-parcel data of HostParcels, field by field (count values of each
// per parcel), for packing parcels into bytes and back.
template <class F>
void forEachParcelField(HostParcels& h, F&& f) {
    f(h.state, 1);
    f(h.U, 1);
    f(h.f, 1);
    f(h.angularMomentum, 1);
    f(h.torque, 1);
    f(h.UCorrect, 1);
    f(h.d, 1);
    f(h.rho, 1);
    f(h.nParticle, 1);
    f(h.age, 1);
    f(h.T, 1);
    f(h.Cp, 1);
    f(h.mass0, 1);
    f(h.Y, h.nY);
    f(h.spray, h.nSpray);
    f(h.origId, 1);
    f(h.origProc, 1);
    f(h.typeId, 1);
    f(h.active, 1);
    f(h.nPair, 1);
    f(h.pairId, kPairRecords);
    f(h.pairData, kPairRecords);
    f(h.nWall, 1);
    f(h.wallPRel, kWallRecords);
    f(h.wallData, kWallRecords);
}

void packParcel(const HostParcels& h, std::size_t k, std::vector<unsigned char>& out) {
    forEachParcelField(const_cast<HostParcels&>(h), [&](auto& v, int count) {
        using T = typename std::decay_t<decltype(v)>::value_type;
        const auto* b = reinterpret_cast<const unsigned char*>(v.data() + k * static_cast<std::size_t>(count));
        out.insert(out.end(), b, b + sizeof(T) * static_cast<std::size_t>(count));
    });
}

void unpackParcel(const unsigned char*& in, HostParcels& h) {
    forEachParcelField(h, [&](auto& v, int count) {
        using T = typename std::decay_t<decltype(v)>::value_type;
        for (int j = 0; j < count; ++j) {
            T x;
            std::memcpy(&x, in, sizeof(T));
            in += sizeof(T);
            v.push_back(x);
        }
    });
}

}  // namespace

void KinematicCloud::transferParcels(scalar dt, bool correct) {
    const PolyMesh& pm = mesh_.mesh();
    // Neighbour processors in ascending order (one processor patch each).
    std::vector<std::size_t> order(procPatches_.size());
    for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
        return procPatches_[a].neighbProcNo < procPatches_[b].neighbProcNo;
    });
    auto patchOfFace = [&](label face) -> std::size_t {
        for (std::size_t i = 0; i < procPatches_.size(); ++i)
            if (face >= procPatches_[i].start && face < procPatches_[i].start + procPatches_[i].size) return i;
        throw std::logic_error("cloud " + name_ + ": a parcel left through a face of no processor patch");
    };
    for (int pass = 0;; ++pass) {
        if (pass > 100000) throw std::runtime_error("cloud " + name_ + ": parcels keep changing processor");
        // The parcels that stopped on a processor face, in parcel order, go
        // to their neighbour (the face index local to the patch); the others
        // stay in order (deleted ones are dropped).
        std::vector<std::vector<unsigned char>> out(procPatches_.size());
        std::vector<long long> nOut(procPatches_.size(), 0);
        const label n = parcels_.size();
        if (n > 0 && parcels_.sw.size() == n) {
            const std::vector<label> sw = parcels_.sw.toHost();
            const std::vector<label> keep = parcels_.keep.toHost();
            bool any = false;
            for (label k = 0; k < n; ++k)
                any = any || (sw[static_cast<std::size_t>(k)] && keep[static_cast<std::size_t>(k)]);
            if (any) {
                HostParcels h = parcels_.download();
                HostParcels stay;
                stay.nY = h.nY;
                stay.nSpray = h.nSpray;
                for (std::size_t k = 0; k < h.size(); ++k) {
                    if (!keep[k]) continue;
                    if (!sw[k]) {
                        stay.append(h, k);
                        continue;
                    }
                    const std::size_t i = patchOfFace(h.state[k].face);
                    TrackState& st = h.state[k];
                    st.face -= procPatches_[i].start;  // prepareForParallelTransfer
                    packParcel(h, k, out[i]);
                    ++nOut[i];
                }
                parcels_.upload(stay);
                parcels_.sw.resize(0);
            }
        }
        long long sent = 0;
        for (long long c : nOut) sent += c;
        if (!parallel::any(sent > 0)) break;
        // Counts, then the parcels.
        std::vector<long long> nIn(procPatches_.size(), 0);
        {
            parallel::Exchange ex;
            for (std::size_t i = 0; i < procPatches_.size(); ++i)
                ex.receive(procPatches_[i].neighbProcNo, 7441, &nIn[i], sizeof(long long));
            for (std::size_t i = 0; i < procPatches_.size(); ++i)
                ex.send(procPatches_[i].neighbProcNo, 7441, &nOut[i], sizeof(long long));
            ex.waitAll();
        }
        std::size_t perParcel = 0;
        {
            HostParcels probe;
            probe.nY = parcels_.nY;
            probe.nSpray = parcels_.nSpray;
            forEachParcelField(probe, [&](auto& v, int count) {
                using T = typename std::decay_t<decltype(v)>::value_type;
                perParcel += sizeof(T) * static_cast<std::size_t>(count);
            });
        }
        std::vector<std::vector<unsigned char>> in(procPatches_.size());
        {
            parallel::Exchange ex;
            for (std::size_t i = 0; i < procPatches_.size(); ++i) {
                in[i].resize(static_cast<std::size_t>(nIn[i]) * perParcel);
                if (nIn[i] > 0) ex.receive(procPatches_[i].neighbProcNo, 7442, in[i].data(), in[i].size());
            }
            for (std::size_t i = 0; i < procPatches_.size(); ++i)
                if (nOut[i] > 0) ex.send(procPatches_[i].neighbProcNo, 7442, out[i].data(), out[i].size());
            ex.waitAll();
        }
        // correctAfterParallelTransfer: the patch face, its cell, the tet
        // point counted from the other end of the (reversed) face, reflected.
        HostParcels R;
        R.nY = parcels_.nY;
        R.nSpray = parcels_.nSpray;
        for (std::size_t oi : order) {
            const unsigned char* p = in[oi].data();
            for (long long m = 0; m < nIn[oi]; ++m) {
                unpackParcel(p, R);
                TrackState& st = R.state.back();
                const label face = procPatches_[oi].start + st.face;
                st.face = face;
                st.tetFace = face;
                st.cell = pm.owner[static_cast<std::size_t>(face)];
                st.tetPt = pm.faceSize(face) - 1 - st.tetPt;
                reflect(st);
            }
        }
        if (R.size() == 0) continue;
        // The received parcels move on, then join the cloud at its end.
        ParcelArrays rp;
        rp.upload(R);
        move(rp, dt, false, correct);
        const std::vector<label> rsw = rp.sw.toHost();
        const std::vector<label> rkeep = rp.keep.toHost();
        std::vector<label> sw0 = parcels_.size() > 0 && parcels_.sw.size() == parcels_.size()
                                     ? parcels_.sw.toHost()
                                     : std::vector<label>(static_cast<std::size_t>(parcels_.size()), 0);
        if (parcels_.size() > 0) {
            // appendKept marks every parcel kept: drop the ones this move
            // deleted first.
            const std::vector<label> keep = parcels_.keep.toHost();
            if (std::find(keep.begin(), keep.end(), label(0)) != keep.end()) {
                const HostParcels h = parcels_.download();
                HostParcels kept;
                kept.nY = h.nY;
                kept.nSpray = h.nSpray;
                std::vector<label> swKept;
                for (std::size_t k = 0; k < keep.size(); ++k)
                    if (keep[k]) {
                        kept.append(h, k);
                        swKept.push_back(sw0[k]);
                    }
                parcels_.upload(kept);
                sw0 = std::move(swKept);
            }
        }
        std::vector<label> keepAll(rkeep.size(), 1);
        for (std::size_t k = 0; k < rkeep.size(); ++k) {
            keepAll[k] = rkeep[k];
            if (rkeep[k]) sw0.push_back(rsw[k]);
        }
        parcels_.appendKept(rp, keepAll);
        parcels_.sw.assign(sw0);
    }
}

void KinematicCloud::linearTrack(scalar dt, bool correct) {
    // Cloud::move from stepFraction 0 over dt, then the deleted parcels are
    // removed (keeping the order).
    const label n = parcels_.size();
    if (n == 0 && !parallel::active()) return;
    if (n > 0) {
        TrackState* s = parcels_.state.data();
        if (!foundation_) parallel_for(n, VELA_LAMBDA(label i) { s[i].stepFraction = 0; });
        move(parcels_, dt, false, correct);
    } else {
        parcels_.sw.resize(0);
    }
    if (parallel::active()) transferParcels(dt, correct);
    if (parcels_.size() == 0) return;
    const auto keep = parcels_.keep.toHost();
    bool any = false;
    for (label k : keep) any = any || !k;
    if (!any) return;
    const HostParcels h = parcels_.download();
    HostParcels kept;
    kept.nY = h.nY;
    kept.nSpray = h.nSpray;
    for (std::size_t k = 0; k < keep.size(); ++k)
        if (keep[k]) kept.append(h, k);
    parcels_.upload(kept);
}

double KinematicCloud::penetration(double fraction) const {
    // SprayCloud::penetration: the distance from the injection point within
    // which `fraction` of the parcel mass lies (interpolated between parcels
    // sorted by distance).
    label n = parcels_.size();
    if (!parallel::active() && n == 0) return 0.0;
    Array<Vec3> X(n);
    {
        const TrackMeshView m = mesh_.view();
        const TrackState* st = parcels_.state.data();
        Vec3* x = X.data();
        parallel_for(n, VELA_LAMBDA(label i) { x[i] = position(m, st[i]); });
    }
    const auto x = X.toHost();
    const auto nP = parcels_.nParticle.toHost(), d = parcels_.d.toHost(), rho = parcels_.rho.toHost();
    const auto sp = parcels_.spray.toHost();
    std::vector<double> mass(static_cast<std::size_t>(n)), dist(static_cast<std::size_t>(n));
    double mSum = 0;
    for (std::size_t k = 0; k < mass.size(); ++k) {
        const scalar m = nP[k] * (rho[k] * (kPi / 6 * (d[k] * d[k] * d[k])));
        const scalar* s0 = sp.data() + k * kSprayFields;
        const Vec3 dx = x[k] - Vec3{s0[spPos0x], s0[spPos0y], s0[spPos0z]};
        mass[k] = m;
        dist[k] = std::sqrt(double(dotOF(dx, dx)));
        mSum += mass[k];
    }
    if (parallel::active()) {
        // Every processor's masses and distances, in processor order; the
        // total mass is the sum of the processors' sums.
        const std::vector<double> sums = parallel::allGathervOf(std::vector<double>{mSum});
        mSum = 0;
        for (double v : sums) mSum += v;
        mass = parallel::allGathervOf(mass);
        dist = parallel::allGathervOf(dist);
        n = static_cast<label>(mass.size());
        if (n == 0) return 0.0;
    }
    std::vector<label> idx(static_cast<std::size_t>(n));
    for (label k = 0; k < n; ++k) idx[static_cast<std::size_t>(k)] = k;
    std::stable_sort(idx.begin(), idx.end(), [&](label a, label b) {
        return dist[static_cast<std::size_t>(a)] < dist[static_cast<std::size_t>(b)];
    });
    std::vector<double> sorted(dist.size());
    for (std::size_t k = 0; k < idx.size(); ++k) sorted[k] = dist[static_cast<std::size_t>(idx[k])];
    if (n == 1) return sorted.front();
    const double mLimit = fraction * mSum;
    if (mLimit > (mSum - mass[static_cast<std::size_t>(idx.back())])) return sorted.back();
    const double mThreshold = (1.0 - fraction) * mSum;
    double mCurrent = 0;
    label i0 = 0;
    for (label i = n - 1; i >= 0; --i) {
        mCurrent += mass[static_cast<std::size_t>(idx[static_cast<std::size_t>(i)])];
        if (mCurrent > mThreshold) {
            i0 = i;
            break;
        }
    }
    if (i0 == n - 1) return sorted.back();
    const auto I = static_cast<std::size_t>(i0);
    const double alpha = (mCurrent - mThreshold) / mass[static_cast<std::size_t>(idx[I])];
    return sorted[I] + alpha * (sorted[I + 1] - sorted[I]);
}

void KinematicCloud::reduceFates() const {
    // The patch interaction counts of all processors since the last info().
    if (!parallel::active()) return;
    const std::size_t ng = escapeN_.size();
    PendingFates& pf = pendingFates_;
    if (pf.escapeN.size() != ng) {
        pf.escapeN.assign(ng, 0);
        pf.stickN.assign(ng, 0);
        pf.escapeMass.assign(ng, 0.0);
        pf.stickMass.assign(ng, 0.0);
    }
    std::vector<double> v{double(pf.escapedParcels), pf.escapedMass};
    for (std::size_t g = 0; g < ng; ++g)
        v.insert(v.end(), {double(pf.escapeN[g]), pf.escapeMass[g], double(pf.stickN[g]), pf.stickMass[g]});
    const std::size_t m = v.size();
    const std::vector<double> all = parallel::allGathervOf(v);
    std::vector<double> t(m, 0.0);
    for (std::size_t r = 0; r + m <= all.size(); r += m)
        for (std::size_t j = 0; j < m; ++j) t[j] += all[r + j];
    auto& self = const_cast<KinematicCloud&>(*this);
    self.escapedParcels_ += static_cast<label>(t[0]);
    escapedMass_.cur += t[1];
    for (std::size_t g = 0; g < ng; ++g) {
        self.escapeN_[g] += static_cast<label>(t[2 + 4 * g]);
        escapeMass_[g].cur += t[3 + 4 * g];
        self.stickN_[g] += static_cast<label>(t[4 + 4 * g]);
        stickMass_[g].cur += t[5 + 4 * g];
    }
    pf = PendingFates{};
}

void KinematicCloud::info() const {
    reduceFates();
    const auto nP = parcels_.nParticle.toHost();
    const auto d = parcels_.d.toHost();
    const auto rho = parcels_.rho.toHost();
    const auto U = parcels_.U.toHost();
    const auto L = parcels_.angularMomentum.toHost();
    scalar mass = 0, nSum = 0, ke = 0, rke = 0;
    Vec3 mom{};
    for (std::size_t k = 0; k < nP.size(); ++k) {
        // KinematicCloud::massInSystem, linearMomentumOfSystem, ... with
        // OpenFOAM's operation order.
        const scalar m = rho[k] * (kPi / 6 * (d[k] * d[k] * d[k]));
        mass += nP[k] * m;
        nSum += nP[k];
        mom += nP[k] * m * U[k];
        ke += nP[k] * scalar(0.5) * m * dotOF(U[k], U[k]);
        const scalar moi = scalar(0.1) * m * (d[k] * d[k]);
        const Vec3 omega = L[k] / moi;
        rke += nP[k] * scalar(0.5) * moi * dotOF(omega, omega);
    }
    std::size_t nParcels = nP.size();
    double Tmin = 0, Tmax = 0, dm = -1e300;
    double s10[2] = {0, 0}, s32[2] = {0, 0};
    if (reacting_.kind != CloudKind::kinematic) {
        const auto T = parcels_.T.toHost();
        if (!T.empty()) {
            Tmin = *std::min_element(T.begin(), T.end());
            Tmax = *std::max_element(T.begin(), T.end());
        }
    }
    if (reacting_.spray) {
        for (std::size_t k = 0; k < nP.size(); ++k) {
            s10[0] += double(nP[k]) * double(d[k]);
            s10[1] += double(nP[k]);
            s32[0] += double(nP[k]) * std::pow(double(d[k]), 3);
            s32[1] += double(nP[k]) * std::pow(double(d[k]), 2);
        }
        for (scalar x : d) dm = std::max(dm, double(x));
    }
    if (parallel::active()) {
        // The processors' partial sums added in processor order; the
        // temperature extremes over the processors that hold parcels.
        const std::vector<double> loc{double(nP.size()),
                                      double(mass),
                                      double(nSum),
                                      double(mom.x),
                                      double(mom.y),
                                      double(mom.z),
                                      double(ke),
                                      double(rke),
                                      Tmin,
                                      Tmax,
                                      s10[0],
                                      s10[1],
                                      s32[0],
                                      s32[1],
                                      dm};
        const std::size_t m = loc.size();
        const std::vector<double> all = parallel::allGathervOf(loc);
        std::vector<double> t(m, 0.0);
        bool anyT = false;
        dm = -1e300;
        for (std::size_t r = 0; r + m <= all.size(); r += m) {
            for (std::size_t j = 0; j < 8; ++j) t[j] += all[r + j];
            for (std::size_t j = 10; j < 14; ++j) t[j] += all[r + j];
            dm = std::max(dm, all[r + 14]);
            if (all[r] > 0) {
                Tmin = anyT ? std::min(Tmin, all[r + 8]) : all[r + 8];
                Tmax = anyT ? std::max(Tmax, all[r + 9]) : all[r + 9];
                anyT = true;
            }
        }
        if (!anyT) Tmin = Tmax = 0;
        nParcels = static_cast<std::size_t>(t[0]);
        mass = scalar(t[1]);
        nSum = scalar(t[2]);
        mom = Vec3{scalar(t[3]), scalar(t[4]), scalar(t[5])};
        ke = scalar(t[6]);
        rke = scalar(t[7]);
        s10[0] = t[10];
        s10[1] = t[11];
        s32[0] = t[12];
        s32[1] = t[13];
    }
    const int p = case_.control().writePrecision;
    auto num = [p](double x) {
        std::ostringstream os;
        os.precision(p);
        os << x;
        return os.str();
    };
    auto vec = [&](const Vec3& v) { return "(" + num(v.x) + " " + num(v.y) + " " + num(v.z) + ")"; };
    const double magMom = std::sqrt(double(mom.x) * mom.x + double(mom.y) * mom.y + double(mom.z) * mom.z);
    log_ << "Cloud: " << name_ << "\n"
         << "    Current number of parcels       = " << nParcels << "\n"
         << "    Current mass in system          = " << num(mass) << "\n"
         << "    Linear momentum                 = " << vec(mom) << "\n"
         << "   |Linear momentum|                = " << num(magMom) << "\n"
         << "    Linear kinetic energy           = " << num(ke) << "\n"
         << "    Average particle per parcel     = " << num(nParcels == 0 ? 0.0 : nSum / double(nParcels)) << "\n";
    for (const Injector& in : injectors_)
        log_ << "    Injector " << in.name << ":\n"
             << "      - parcels added               = " << in.parcelsAddedTotal << "\n"
             << "      - mass introduced             = " << num(in.massInjected) << "\n";
    // v1912 InjectionModelList holds an unnamed NoInjection model when the
    // injectionModels dictionary is empty, and it reports like any other.
    if (injectors_.empty())
        log_ << "    Injector :\n"
             << "      - parcels added               = 0\n"
             << "      - mass introduced             = 0\n";
    log_ << "    Parcel fate: system (number, mass)\n"
         << "      - escape                      = " << escapedParcels_ << ", " << num(escapedMass_.total()) << "\n";
    for (std::size_t i = 0; i < groupNames_.size(); ++i) {
        // StandardWallInteraction and LocalInteraction word this differently.
        if (interactionModel_ == "localInteraction")
            log_ << "    Parcel fate: patch " << groupNames_[i] << " (number, mass)\n";
        else
            log_ << "    Parcel fate: patch (number, mass) " << groupNames_[i] << "\n";
        log_ << "      - escape                      = " << escapeN_[i] << ", " << num(escapeMass_[i].total()) << "\n"
             << "      - stick                       = " << stickN_[i] << ", " << num(stickMass_[i].total()) << "\n";
    }
    if (colliding_) log_ << "    Rotational kinetic energy       = " << num(rke) << "\n";
    if (reacting_.kind != CloudKind::kinematic) {
        // ThermoCloud::info (0, 0 without parcels), ReactingCloud and
        // ReactingMultiphaseCloud: the sub-models' transferred masses.
        log_ << "    Temperature min/max             = " << num(Tmin) << ", " << num(Tmax) << "\n"
             << "    Mass transfer phase change      = " << num(phaseChangeMass_.total()) << "\n";
        if (reacting_.kind == CloudKind::reactingMultiphase)
            log_ << "    Mass transfer devolatilisation  = 0\n"
                 << "    Mass transfer surface reaction  = 0\n";
    }
    if (reacting_.spray) {
        // SprayCloud::info: the mean diameters D10 and D32, the largest
        // diameter (micrometres) and the liquid penetration (95% of the mass).
        const double d32 = 1.0e+6 * s32[0] / std::max(s32[1], 1e-300);
        const double d10 = 1.0e+6 * s10[0] / std::max(s10[1], 1e-300);
        const double dMax = 1.0e+6 * std::max(0.0, dm);
        log_ << "    D10, D32, Dmax (mu)             = " << num(d10) << ", " << num(d32) << ", " << num(dMax) << "\n"
             << "    Liquid penetration 95% mass (m) = " << num(penetration(0.95)) << "\n";
    }
    if (mppic_) {
        // MPPICCloud::info: the extremes of theta and the fewest parcels a
        // cell would hold at the largest volume fraction.
        const auto st = parcels_.state.toHost();
        const auto& V = mesh_.geometry().cellVolumes;
        const std::size_t nc = V.size();
        std::vector<scalar> th(nc, 0);
        std::vector<label> occ(nc, 0);
        for (std::size_t k = 0; k < st.size(); ++k) {
            const auto c = static_cast<std::size_t>(st[k].cell);
            th[c] += nP[k] * (kPi / scalar(6) * (d[k] * d[k] * d[k]));
            ++occ[c];
        }
        scalar aMin = std::numeric_limits<scalar>::max(), aMax = -std::numeric_limits<scalar>::max();
        for (std::size_t c = 0; c < nc; ++c) {
            th[c] /= V[c];
            aMin = std::min(aMin, th[c]);
            aMax = std::max(aMax, th[c]);
        }
        log_ << "    Min cell volume fraction        = " << num(aMin) << "\n"
             << "    Max cell volume fraction        = " << num(aMax) << "\n";
        if (aMax >= scalar(1e-15)) {
            scalar nMin = scalar(1e15);  // GREAT
            for (std::size_t c = 0; c < nc; ++c)
                if (occ[c] > 0) nMin = std::min(nMin, occ[c] * aMax / th[c]);
            log_ << "    Min dense number of parcels     = " << num(nMin) << "\n";
        }
    }
    log_ << "\n";
}

namespace {

std::string fmt(double x, int prec) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*g", prec, x);
    return buf;
}

void header(std::ostream& os, const std::string& cls, const std::string& loc, const std::string& obj) {
    os << "/*--------------------------------*- C++ -*----------------------------------*\\\n"
          "  VelaCFD                                                                    \n"
          "\\*---------------------------------------------------------------------------*/\n"
          "FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       "
       << cls << ";\n    location    \"" << loc << "\";\n    object      " << obj
       << ";\n}\n// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //\n\n";
}

template <class T>
bool sameValue(const T& a, const T& b) {
    return a == b;
}
inline bool sameValue(const Vec3& a, const Vec3& b) { return a.x == b.x && a.y == b.y && a.z == b.z; }

template <class T, class F>
void writeList(const std::string& path, const std::string& cls, const std::string& loc, const std::string& obj,
               const std::vector<T>& v, F toStr, bool allowUniform = true) {
    std::ofstream os(path);
    header(os, cls, loc, obj);
    bool uniform = allowUniform && v.size() > 1;
    // List::uniform(): exactly equal values (not equal text).
    for (std::size_t k = 1; uniform && k < v.size(); ++k) uniform = sameValue(v[k], v[0]);
    if (uniform) {
        os << v.size() << "{" << toStr(v[0]) << "}\n";
    } else {
        os << "\n" << v.size() << "\n(\n";
        for (const T& x : v) os << toStr(x) << "\n";
        os << ")\n";
    }
    os << "\n\n// ************************************************************************* //\n";
}

}  // namespace

std::vector<Vec3> KinematicCloud::cartesianPositions(const std::vector<TrackState>& st) const {
    const TrackMesh& tm = mesh_;
    const PolyMesh& pm = tm.mesh();
    std::vector<Vec3> out;
    out.reserve(st.size());
    for (const TrackState& s : st) {
        const label* f = pm.face(s.tetFace);
        const label nfv = pm.faceSize(s.tetFace);
        label base = tm.tetBasePtIs()[static_cast<std::size_t>(s.tetFace)];
        if (base < 0) base = 0;
        label fp = (s.tetPt + base) % nfv, op = fp == nfv - 1 ? 0 : fp + 1;
        if (pm.owner[static_cast<std::size_t>(s.tetFace)] != s.cell) std::swap(fp, op);
        const Vec3 c = tm.geometry().cellCentres[static_cast<std::size_t>(s.cell)];
        const Vec3 b = pm.points[static_cast<std::size_t>(f[base])], v1 = pm.points[static_cast<std::size_t>(f[fp])],
                   v2 = pm.points[static_cast<std::size_t>(f[op])];
        out.push_back(Vec3{baryDot(c.x, b.x, v1.x, v2.x, s.y), baryDot(c.y, b.y, v1.y, v2.y, s.y),
                           baryDot(c.z, b.z, v1.z, v2.z, s.y)});
    }
    return out;
}

// v1912 KinematicCloud::writeObjects (what dataCloud and vtkCloud read):
// particle (origProc, origId; position), KinematicParcel, CollidingParcel,
// MPPICParcel, ThermoParcel, ReactingParcel (mass0 and the mass fractions,
// only when the cloud has parcels), ReactingMultiphaseParcel (the
// component fractions times their phase fraction; no mass0) and
// SprayParcel fields.
KinematicCloud::Objects KinematicCloud::objects() const {
    Objects o;
    const HostParcels h = parcels_.download();
    const std::size_t np = h.size();
    o.positions = cartesianPositions(h.state);
    auto dbl = [](const std::vector<scalar>& v) { return std::vector<double>(v.begin(), v.end()); };
    (void)np;
    o.labels.push_back({"origProc", h.origProc});
    o.labels.push_back({"origId", h.origId});
    o.labels.push_back({"active", h.active});
    o.labels.push_back({"typeId", h.typeId});
    o.scalars.push_back({"nParticle", dbl(h.nParticle)});
    o.scalars.push_back({"d", dbl(h.d)});
    o.scalars.push_back({"dTarget", std::vector<double>(np, 0.0)});
    o.vectors.push_back({"U", h.U});
    o.scalars.push_back({"rho", dbl(h.rho)});
    o.scalars.push_back({"age", dbl(h.age)});
    o.scalars.push_back({"tTurb", std::vector<double>(np, 0.0)});
    o.vectors.push_back({"UTurb", std::vector<Vec3>(np)});
    if (colliding_) {
        o.vectors.push_back({"f", h.f});
        o.vectors.push_back({"angularMomentum", h.angularMomentum});
        o.vectors.push_back({"torque", h.torque});
    }
    if (mppic_ || writeUCorrect_) o.vectors.push_back({"UCorrect", h.UCorrect});
    if (reacting_.kind != CloudKind::kinematic) {
        o.scalars.push_back({"T", dbl(h.T)});
        o.scalars.push_back({"Cp", dbl(h.Cp)});
        const std::size_t nY = static_cast<std::size_t>(h.nY);
        auto column = [&](std::size_t j) {
            std::vector<double> v(np);
            for (std::size_t k = 0; k < np; ++k) v[k] = h.Y[k * nY + j];
            return v;
        };
        if (reacting_.kind == CloudKind::reactingMultiphase) {
            if (np > 0)
                for (std::size_t ph = 0; ph < reacting_.phases.size(); ++ph) {
                    const CompositionPhase& p = reacting_.phases[ph];
                    const auto o0 = static_cast<std::size_t>(reacting_.phaseOffset(static_cast<int>(ph)));
                    const std::vector<double> phase = column(ph);
                    for (std::size_t i = 0; i < p.names.size(); ++i) {
                        std::vector<double> v = column(o0 + i);
                        for (std::size_t k = 0; k < np; ++k) v[k] = v[k] * phase[k];
                        o.scalars.push_back({"Y" + p.names[i] + p.stateLabel(), std::move(v)});
                    }
                }
        } else if (np > 0) {
            o.scalars.push_back({"mass0", dbl(h.mass0)});
            for (std::size_t ph = 0; ph < reacting_.phases.size(); ++ph) {
                const CompositionPhase& p = reacting_.phases[ph];
                const auto o0 = static_cast<std::size_t>(reacting_.phaseOffset(static_cast<int>(ph)));
                for (std::size_t i = 0; i < p.names.size(); ++i)
                    o.scalars.push_back({"Y" + p.names[i] + p.stateLabel(), column(o0 + i)});
            }
        }
    }
    if (reacting_.spray) {
        auto column = [&](int j) {
            std::vector<double> v(np);
            for (std::size_t k = 0; k < np; ++k) v[k] = h.spray[k * kSprayFields + static_cast<std::size_t>(j)];
            return v;
        };
        const std::pair<const char*, int> cols[] = {{"d0", spD0},           {"sigma", spSigma},
                                                    {"mu", spMu},           {"liquidCore", spLiquidCore},
                                                    {"KHindex", spKHindex}, {"y", spY},
                                                    {"yDot", spYDot},       {"tc", spTc},
                                                    {"ms", spMs},           {"injector", spInjector},
                                                    {"tMom", spTMom},       {"user", spUser}};
        for (const auto& [n, j] : cols) o.scalars.push_back({n, column(j)});
        std::vector<Vec3> p0(np);
        for (std::size_t k = 0; k < np; ++k)
            p0[k] = Vec3{h.spray[k * kSprayFields + spPos0x], h.spray[k * kSprayFields + spPos0y],
                         h.spray[k * kSprayFields + spPos0z]};
        o.vectors.push_back({"position0", std::move(p0)});
    }
    return o;
}

// KinematicCloud::nParcels, massInSystem, Dmax and Dij (cloudInfo).
KinematicCloud::Summary KinematicCloud::summary() const {
    const auto nP = parcels_.nParticle.toHost();
    const auto d = parcels_.d.toHost();
    const auto rho = parcels_.rho.toHost();
    Summary s;
    s.nParcels = static_cast<label>(nP.size());
    double dmax = -1e300, s1 = 0, s0 = 0, s3 = 0, s2 = 0;
    for (std::size_t k = 0; k < nP.size(); ++k) {
        const double dk = d[k], n = nP[k];
        s.mass += n * (double(rho[k]) * (kPi / 6 * (dk * dk * dk)));
        dmax = std::max(dmax, dk);
        s1 += n * std::pow(dk, 1.0);
        s0 += n * std::pow(dk, 0.0);
        s3 += n * std::pow(dk, 3.0);
        s2 += n * std::pow(dk, 2.0);
    }
    constexpr double kVSmall = 1e-300;
    s.Dmax = std::max(0.0, dmax);
    s.D10 = s1 / std::max(s0, kVSmall);
    s.D32 = s3 / std::max(s2, kVSmall);
    return s;
}

void KinematicCloud::write(const std::string& dir, int prec) const {
    const std::string loc = dir.substr(dir.find_last_of('/') + 1) + "/lagrangian/" + name_;
    const std::string out = dir + "/lagrangian/" + name_;
    std::filesystem::create_directories(out);
    const auto st = parcels_.state.toHost();
    const auto U = parcels_.U.toHost();
    const auto d = parcels_.d.toHost();
    const auto rho = parcels_.rho.toHost();
    const auto nP = parcels_.nParticle.toHost();
    const auto age = parcels_.age.toHost();
    const auto oid = parcels_.origId.toHost();
    const auto opr = parcels_.origProc.toHost();
    const auto tid = parcels_.typeId.toHost();
    const auto act = parcels_.active.toHost();
    const std::string cls = "Cloud<basicKinematicCollidingParcel>";
    auto vec = [prec](const Vec3& v) {
        return "(" + fmt(v.x, prec) + " " + fmt(v.y, prec) + " " + fmt(v.z, prec) + ")";
    };
    auto sc = [prec](scalar x) { return fmt(x, prec); };
    auto lb = [](label x) { return std::to_string(x); };
    // positions (Cartesian, with the cell) and coordinates (barycentric).
    {
        // positions need the Cartesian position: computed on the host.
        std::vector<std::string> pos;
        const std::vector<Vec3> xs = cartesianPositions(st);
        for (std::size_t k = 0; k < st.size(); ++k) pos.push_back(vec(xs[k]) + " " + std::to_string(st[k].cell));
        writeList(out + "/positions", cls, loc, "positions", pos, [](const std::string& x) { return x; });
        std::vector<std::string> co;
        for (const TrackState& s : st)
            co.push_back("(" + fmt(s.y.a, prec) + " " + fmt(s.y.b, prec) + " " + fmt(s.y.c, prec) + " " +
                         fmt(s.y.d, prec) + ") " + std::to_string(s.cell) + " " + std::to_string(s.tetFace) + " " +
                         std::to_string(s.tetPt));
        writeList(out + "/coordinates", cls, loc, "coordinates", co, [](const std::string& x) { return x; });
    }
    writeList(out + "/U", "vectorField", loc, "U", U, vec);
    writeList(out + "/d", "scalarField", loc, "d", d, sc);
    writeList(out + "/dTarget", "scalarField", loc, "dTarget", std::vector<scalar>(d.size(), 0), sc);
    writeList(out + "/rho", "scalarField", loc, "rho", rho, sc);
    writeList(out + "/nParticle", "scalarField", loc, "nParticle", nP, sc);
    writeList(out + "/age", "scalarField", loc, "age", age, sc);
    writeList(out + "/tTurb", "scalarField", loc, "tTurb", std::vector<scalar>(d.size(), 0), sc);
    writeList(out + "/UTurb", "vectorField", loc, "UTurb", std::vector<Vec3>(d.size()), vec);
    writeList(out + "/origId", "labelField", loc, "origId", oid, lb);
    writeList(out + "/origProcId", "labelField", loc, "origProcId", opr, lb);
    writeList(out + "/typeId", "labelField", loc, "typeId", tid, lb);
    writeList(out + "/active", "labelField", loc, "active", act, lb);
    if (reacting_.kind != CloudKind::kinematic) {
        // ThermoParcel T, Cp; ReactingParcel mass0 and the mass fractions:
        // Y<component><state> (multiphase: also Y<phase type> per phase).
        writeList(out + "/T", "scalarField", loc, "T", parcels_.T.toHost(), sc);
        writeList(out + "/Cp", "scalarField", loc, "Cp", parcels_.Cp.toHost(), sc);
        writeList(out + "/mass0", "scalarField", loc, "mass0", parcels_.mass0.toHost(), sc);
        const auto Yall = parcels_.Y.toHost();
        const std::size_t nY = static_cast<std::size_t>(parcels_.nY), np = d.size();
        auto column = [&](std::size_t j) {
            std::vector<scalar> v(np);
            for (std::size_t k = 0; k < np; ++k) v[k] = Yall[k * nY + j];
            return v;
        };
        const char* typeNames[3] = {"gas", "liquid", "solid"};
        for (std::size_t ph = 0; ph < reacting_.phases.size(); ++ph) {
            const CompositionPhase& p = reacting_.phases[ph];
            const int o = reacting_.phaseOffset(static_cast<int>(ph));
            if (reacting_.kind == CloudKind::reactingMultiphase) {
                const std::string n = std::string("Y") + typeNames[p.type];
                writeList(out + "/" + n, "scalarField", loc, n, column(ph), sc);
            }
            for (std::size_t i = 0; i < p.names.size(); ++i) {
                const std::string n = "Y" + p.names[i] + p.stateLabel();
                writeList(out + "/" + n, "scalarField", loc, n, column(static_cast<std::size_t>(o) + i), sc);
            }
        }
    }
    if (reacting_.spray) {
        // SprayParcel fields.
        const auto sp = parcels_.spray.toHost();
        const std::size_t np = d.size();
        auto column = [&](int j) {
            std::vector<scalar> v(np);
            for (std::size_t k = 0; k < np; ++k) v[k] = sp[k * kSprayFields + static_cast<std::size_t>(j)];
            return v;
        };
        const std::pair<const char*, int> cols[] = {{"d0", spD0},           {"liquidCore", spLiquidCore},
                                                    {"KHindex", spKHindex}, {"y", spY},
                                                    {"yDot", spYDot},       {"tc", spTc},
                                                    {"ms", spMs},           {"injector", spInjector},
                                                    {"tMom", spTMom},       {"user", spUser},
                                                    {"sigma", spSigma},     {"mu", spMu}};
        for (const auto& [n, j] : cols) writeList(out + "/" + n, "scalarField", loc, n, column(j), sc);
        std::vector<Vec3> p0(np);
        for (std::size_t k = 0; k < np; ++k)
            p0[k] =
                Vec3{sp[k * kSprayFields + spPos0x], sp[k * kSprayFields + spPos0y], sp[k * kSprayFields + spPos0z]};
        writeList(out + "/position0", "vectorField", loc, "position0", p0, vec);
    }
    const HostParcels h = parcels_.download();
    if (mppic_ || writeUCorrect_) writeList(out + "/UCorrect", "vectorField", loc, "UCorrect", h.UCorrect, vec);
    if (colliding_) {
        // CollidingParcel fields and collision records.
        writeList(out + "/f", "vectorField", loc, "f", h.f, vec);
        writeList(out + "/angularMomentum", "vectorField", loc, "angularMomentum", h.angularMomentum, vec);
        writeList(out + "/torque", "vectorField", loc, "torque", h.torque, vec);
        // One sub-list per parcel: N{v} when uniform (N > 1), N(...) on one
        // line up to 10 entries, else one entry per line.
        auto subList = [](const std::vector<std::string>& items, bool uniform) {
            const std::size_t n = items.size();
            if (n > 1 && uniform) return std::to_string(n) + "{" + items[0] + "}";
            std::string r = std::to_string(n);
            if (n <= 10) {
                r += "(";
                for (std::size_t k = 0; k < n; ++k) r += (k ? " " : "") + items[k];
                return r + ")";
            }
            r += "\n(\n";
            for (const auto& x : items) r += x + "\n";
            return r + ")";
        };
        auto records = [&](const char* name, const char* cls2, int slots, const std::vector<label>& count, auto item,
                           auto same) {
            std::vector<std::string> lines;
            for (std::size_t k = 0; k < h.size(); ++k) {
                std::vector<std::string> items;
                bool uniform = true;
                for (label i = 0; i < count[k]; ++i) {
                    items.push_back(item(k * static_cast<std::size_t>(slots) + static_cast<std::size_t>(i)));
                    if (i > 0)
                        uniform = uniform && same(k * static_cast<std::size_t>(slots) + static_cast<std::size_t>(i),
                                                  k * static_cast<std::size_t>(slots));
                }
                lines.push_back(subList(items, uniform));
            }
            writeList(out + "/" + name, cls2, loc, name, lines, [](const std::string& x) { return x; }, false);
        };
        auto zero = [](std::size_t) { return std::string("0"); };
        auto alwaysSame = [](std::size_t, std::size_t) { return true; };
        records("collisionRecordsPairAccessed", "labelFieldField", kPairRecords, h.nPair, zero, alwaysSame);
        records("collisionRecordsPairOrigProcOfOther", "labelFieldField", kPairRecords, h.nPair, zero, alwaysSame);
        records(
            "collisionRecordsPairOrigIdOfOther", "labelFieldField", kPairRecords, h.nPair,
            [&](std::size_t i) { return std::to_string(h.pairId[i]); },
            [&](std::size_t a, std::size_t b) { return h.pairId[a] == h.pairId[b]; });
        records(
            "collisionRecordsPairData", "vectorFieldField", kPairRecords, h.nPair,
            [&](std::size_t i) { return vec(h.pairData[i]); },
            [&](std::size_t a, std::size_t b) { return sameValue(h.pairData[a], h.pairData[b]); });
        records("collisionRecordsWallAccessed", "labelFieldField", kWallRecords, h.nWall, zero, alwaysSame);
        records(
            "collisionRecordsWallPRel", "vectorFieldField", kWallRecords, h.nWall,
            [&](std::size_t i) { return vec(h.wallPRel[i]); },
            [&](std::size_t a, std::size_t b) { return sameValue(h.wallPRel[a], h.wallPRel[b]); });
        records(
            "collisionRecordsWallData", "vectorFieldField", kWallRecords, h.nWall,
            [&](std::size_t i) { return vec(h.wallData[i]); },
            [&](std::size_t a, std::size_t b) { return sameValue(h.wallData[a], h.wallData[b]); });
    }

    if (parcels_.size() == 0) {
        // Cloud::writeObject writes no parcel files for an empty cloud (on
        // this processor); the uniform properties below still are.
        std::error_code ec;
        std::filesystem::remove_all(out, ec);
        std::filesystem::remove(dir + "/lagrangian", ec);  // only if empty
    }
    // uniform/lagrangian/<cloud>: particle count and sub-model state (read
    // back on restart).
    const std::string time = dir.substr(dir.find_last_of('/') + 1);
    const std::string uloc = time + "/uniform/lagrangian/" + name_;
    const std::string udir = dir + "/uniform/lagrangian/" + name_;
    std::filesystem::create_directories(udir);
    {
        std::ofstream os(udir + "/cloudProperties");
        header(os, "dictionary", uloc, "cloudProperties");
        // Every processor's particle count (each processor writes them all).
        const std::vector<long long> counts = parallel::active()
                                                  ? parallel::allGather(static_cast<long long>(nextOrigId_))
                                                  : std::vector<long long>{static_cast<long long>(nextOrigId_)};
        os << "geometry        coordinates;\n\n";
        for (std::size_t r = 0; r < counts.size(); ++r)
            os << "processor" << r << "\n{\n    particleCount   " << counts[r] << ";\n}\n\n";
        os << "\n// ************************************************************************* //\n";
    }
    {
        std::ofstream os(udir + "/" + name_ + "OutputProperties");
        header(os, "dictionary", uloc, name_ + "OutputProperties");
        if (!injectors_.empty()) {
            os << "injectionModel\n{\n";
            for (std::size_t k = 0; k < injectors_.size(); ++k) {
                const Injector& in = injectors_[k];
                os << "    " << in.name << "\n    {\n        volumeTotal     " << fmt(in.volumeTotal, prec)
                   << ";\n        massInjected    " << fmt(in.massInjected, prec) << ";\n        nInjections     "
                   << in.nInjections << ";\n        parcelsAddedTotal " << in.parcelsAddedTotal
                   << ";\n        timeStep0       " << fmt(in.timeStep0, prec) << ";\n";
                if (in.type == 4) {
                    // InjectedParticleInjection::info: the particle lists,
                    // written as v1912 writes a dictionary entry made from
                    // a list (its tokens one space apart).
                    auto key = [&](const std::string& k) {
                        os << "        " << k;
                        for (std::size_t i = k.size(); i < 16; ++i) os << ' ';
                        if (k.size() >= 16) os << ' ';
                    };
                    auto list = [&](const std::string& k, std::size_t n, auto item) {
                        key(k);
                        bool uniform = n > 1;
                        for (std::size_t i = 1; uniform && i < n; ++i) uniform = item(i) == item(0);
                        if (uniform) {
                            os << n << " { " << item(0) << " }";
                        } else {
                            os << n << " (";
                            for (std::size_t i = 0; i < n; ++i) os << " " << item(i);
                            os << " )";
                        }
                        os << ";\n";
                    };
                    auto vec = [&](const Vec3& v) {
                        return "( " + fmt(v.x, prec) + " " + fmt(v.y, prec) + " " + fmt(v.z, prec) + " )";
                    };
                    const std::size_t n = in.ipTime.size();
                    key("currentParticlei");
                    os << in.ipCurrent << ";\n";
                    list("time", n, [&](std::size_t i) { return fmt(in.ipTime[i], prec); });
                    list("position", n, [&](std::size_t i) { return vec(in.positions[i]); });
                    list("diameter", n, [&](std::size_t i) { return fmt(in.diameters[i], prec); });
                    list("U", n, [&](std::size_t i) { return vec(in.ipU[i]); });
                    list("volume", n, [&](std::size_t i) { return fmt(in.ipVolume[i], prec); });
                }
                if (in.type == 5) {
                    // InjectedParticleDistributionInjection::info.
                    auto key = [&](const std::string& k) {
                        os << "        " << k;
                        for (std::size_t i = k.size(); i < 16; ++i) os << ' ';
                        if (k.size() >= 16) os << ' ';
                    };
                    auto vec = [&](const Vec3& v) {
                        return "( " + fmt(v.x, prec) + " " + fmt(v.y, prec) + " " + fmt(v.z, prec) + " )";
                    };
                    // (a list of lists is never written in the uniform form)
                    auto items = [&](std::size_t n, auto item, bool canUniform = true) {
                        std::string r;
                        bool uniform = canUniform && n > 1;
                        for (std::size_t i = 1; uniform && i < n; ++i) uniform = item(i) == item(0);
                        if (uniform) return std::to_string(n) + " { " + item(0) + " }";
                        r = std::to_string(n) + " (";
                        for (std::size_t i = 0; i < n; ++i) r += " " + item(i);
                        return r + " )";
                    };
                    const std::vector<Injector::Tagged>& tg = in.tagged;
                    const std::size_t m = tg.size();
                    auto scalars = [&](const std::string& k, auto get) {
                        key(k);
                        os << items(m, [&](std::size_t i) { return fmt(get(tg[i]), prec); }) << ";\n";
                    };
                    auto vectors = [&](const std::string& k, auto get) {
                        key(k);
                        os << items(
                                  m,
                                  [&](std::size_t i) {
                                      const std::vector<Vec3>& v = get(tg[i]);
                                      return items(v.size(), [&](std::size_t j) { return vec(v[j]); });
                                  },
                                  false)
                           << ";\n";
                    };
                    scalars("startTime", [](const Injector::Tagged& t) { return t.start; });
                    scalars("endTime", [](const Injector::Tagged& t) { return t.end; });
                    vectors("position",
                            [](const Injector::Tagged& t) -> const std::vector<Vec3>& { return t.positions; });
                    scalars("volumeFlowRate", [](const Injector::Tagged& t) { return t.flowRate; });
                    vectors("U", [](const Injector::Tagged& t) -> const std::vector<Vec3>& { return t.U; });
                    for (std::size_t i = 0; i < m; ++i) {
                        os << "        distribution" << i << "\n        {\n";
                        auto line = [&](const char* k, const std::vector<double>& v) {
                            os << "            " << k << "               "
                               << items(v.size(), [&](std::size_t j) { return fmt(v[j], prec); }) << ";\n";
                        };
                        line("x", tg[i].x);
                        line("y", tg[i].y);
                        os << "        }\n";
                    }
                }
                os << "    }\n";
            }
            os << "}\n\n";
        }
        os << "patchInteractionModel\n{\n    escapedParcels  " << escapedParcels_ << ";\n    escapedMass     "
           << fmt(escapedMass_.total(), prec) << ";\n";
        if (!interactionModel_.empty()) {
            auto lists = [&](const char* key, auto get) {
                os << "        " << key;
                for (std::size_t k = std::string(key).size(); k < 16; ++k) os << ' ';
                os << groupNames_.size() << " (";
                for (std::size_t i = 0; i < groupNames_.size(); ++i) os << " 1 ( " << get(i) << " )";
                os << " );\n";
            };
            os << "    " << interactionModel_ << "\n    {\n";
            lists("nEscape", [&](std::size_t i) { return std::to_string(escapeN_[i]); });
            lists("massEscape", [&](std::size_t i) { return fmt(escapeMass_[i].total(), prec); });
            lists("nStick", [&](std::size_t i) { return std::to_string(stickN_[i]); });
            lists("massStick", [&](std::size_t i) { return fmt(stickMass_[i].total(), prec); });
            os << "    }\n";
        }
        os << "}\n\n";
        // phaseChangeModel none writes nothing (inactive model).
        if (reacting_.kind != CloudKind::kinematic && reacting_.phaseChange.model != 0)
            os << "phaseChangeModel\n{\n    mass            " << fmt(phaseChangeMass_.total(), prec) << ";\n}\n\n";
        os << "\n// ************************************************************************* //\n";
        phaseChangeMass_.fold();
        escapedMass_.fold();
        for (auto& m : escapeMass_) m.fold();
        for (auto& m : stickMass_) m.fold();
    }
    // Momentum coupling sources of the last evolve (zero if not coupled).
    {
        const std::vector<Vec3> ut = UTrans_.size() ? UTrans_.toHost() : std::vector<Vec3>{};
        const std::vector<scalar> uc = UCoeff_.size() ? UCoeff_.toHost() : std::vector<scalar>{};
        io::WriteOptions wo;
        wo.precision = prec;
        auto value = [&](const double* v, std::size_t n, int nc) {
            bool uniform = true;
            for (std::size_t k = nc; uniform && k < n * nc; ++k) uniform = v[k] == v[k % nc];
            std::string out;
            if (n == 0 || uniform) {
                out = "uniform ";
                if (nc == 3) out += "(";
                for (int j = 0; j < nc; ++j) {
                    if (j) out += " ";
                    io::appendScalar(out, n ? v[j] : 0.0, prec);
                }
                if (nc == 3) out += ")";
                return out;
            }
            out = std::string("nonuniform List<") + (nc == 3 ? "vector" : "scalar") + "> \n";
            io::appendScalarList(out, v, n, nc, wo);
            return out;
        };
        std::vector<double> utd(ut.size() * 3), ucd(uc.begin(), uc.end());
        for (std::size_t k = 0; k < ut.size(); ++k) {
            utd[3 * k] = ut[k].x;
            utd[3 * k + 1] = ut[k].y;
            utd[3 * k + 2] = ut[k].z;
        }
        const std::string vals[2] = {value(ucd.data(), uc.size(), 1), value(utd.data(), ut.size(), 3)};
        const std::tuple<std::string, std::string, std::string> fields[2] = {
            {"UCoeff", "volScalarField::Internal", "[1 0 0 0 0 0 0]"},
            {"UTrans", "volVectorField::Internal", "[1 1 -1 0 0 0 0]"}};
        auto writeField = [&](const std::string& n, const std::string& cls, const std::string& dims,
                              const std::string& val) {
            std::ofstream os(dir + "/" + name_ + ":" + n);
            header(os, cls, time, name_ + ":" + n);
            os << "dimensions      " << dims << ";\n\n\nvalue           " << val
               << ";\n\n\n// ************************************************************************* //\n";
        };
        for (int k = 0; k < 2; ++k) {
            const auto& [n, cls, dims] = fields[k];
            writeField(n, cls, dims, vals[k]);
        }
        if (reacting_.kind != CloudKind::kinematic) {
            // ThermoCloud: hsCoeff, hsTrans; ReactingCloud: rhoTrans_<specie>.
            const std::vector<scalar> hs = hsTrans_.size() ? hsTrans_.toHost() : std::vector<scalar>{};
            const std::vector<scalar> hc = hsCoeff_.size() ? hsCoeff_.toHost() : std::vector<scalar>{};
            const std::vector<scalar> rt = rhoTrans_.size() ? rhoTrans_.toHost() : std::vector<scalar>{};
            const std::vector<double> hsd(hs.begin(), hs.end()), hcd(hc.begin(), hc.end());
            writeField("hsCoeff", "volScalarField::Internal", "[1 2 -2 -1 0 0 0]", value(hcd.data(), hcd.size(), 1));
            writeField("hsTrans", "volScalarField::Internal", "[1 2 -2 0 0 0 0]", value(hsd.data(), hsd.size(), 1));
            const std::size_t nc = static_cast<std::size_t>(mesh_.mesh().nCells);
            for (std::size_t i = 0; i < carrierNames_.size(); ++i) {
                std::vector<double> r;
                if (rt.size() >= (i + 1) * nc) r.assign(rt.begin() + i * nc, rt.begin() + (i + 1) * nc);
                writeField("rhoTrans_" + carrierNames_[i], "volScalarField::Internal", "[1 0 0 0 0 0 0]",
                           value(r.data(), r.size(), 1));
            }
        }
    }
}

void KinematicCloud::readRestart(const std::string& timeDir) {
    // The injection models start their time0 at the start time.
    try {
        const double t0 = std::stod(std::filesystem::path(timeDir).filename().string());
        for (Injector& in : injectors_) in.time0 = t0;
    } catch (const std::exception&) {
    }
    const std::string dir = timeDir + "/lagrangian/" + name_;
    if (!std::filesystem::exists(dir + "/coordinates")) {
        if (std::filesystem::exists(dir + "/positions"))
            refuse("positions", dir +
                                    ": a cloud in the pre-v1706 positions format (no coordinates file) is not "
                                    "supported yet");
        // No parcels here (an empty cloud writes no parcel files).
        readRestartState(timeDir);
        return;
    }
    const auto tok = listTokens(dir + "/coordinates");
    const label n = tok.empty() ? 0 : std::stol(tok[0]);
    // coordinates: (a b c d) cell tetFace tetPt
    const auto co = readNumbers(dir + "/coordinates", n, 7);
    std::vector<TrackState> st(static_cast<std::size_t>(n));
    for (label k = 0; k < n; ++k) {
        const double* x = co.data() + 7 * k;
        TrackState& s = st[static_cast<std::size_t>(k)];
        s.y = Bary{scalar(x[0]), scalar(x[1]), scalar(x[2]), scalar(x[3])};
        s.cell = static_cast<label>(x[4]);
        s.tetFace = static_cast<label>(x[5]);
        s.tetPt = static_cast<label>(x[6]);
        s.face = -1;
        s.stepFraction = 0;
    }
    auto scalars = [&](const char* f) {
        const auto v = readNumbers(dir + "/" + f, n, 1);
        return std::vector<scalar>(v.begin(), v.end());
    };
    auto labels = [&](const char* f) {
        const auto v = readNumbers(dir + "/" + f, n, 1);
        std::vector<label> out;
        for (double x : v) out.push_back(static_cast<label>(x));
        return out;
    };
    auto vectors = [&](const char* f) {
        const auto v = readNumbers(dir + "/" + f, n, 3);
        std::vector<Vec3> out;
        for (label k = 0; k < n; ++k) out.push_back(Vec3{scalar(v[3 * k]), scalar(v[3 * k + 1]), scalar(v[3 * k + 2])});
        return out;
    };
    const auto U = vectors("U");
    const auto d = scalars("d"), rho = scalars("rho"), nP = scalars("nParticle"), age = scalars("age");
    const auto oid = labels("origId"), tid = labels("typeId"), act = labels("active");
    const auto opr =
        std::filesystem::exists(dir + "/origProcId") ? labels("origProcId") : std::vector<label>(oid.size(), 0);
    HostParcels h;
    h.nY = parcels_.nY;
    h.nSpray = parcels_.nSpray;
    for (label k = 0; k < n; ++k) {
        const auto K = static_cast<std::size_t>(k);
        pushNewParcel(h, st[K], U[K], d[K], rho[K], nP[K], oid[K], tid[K]);
        h.age.back() = age[K];
        h.active.back() = act[K];
        h.origProc.back() = opr[K];
    }
    auto has = [&](const char* f) { return std::filesystem::exists(dir + "/" + f); };
    if (reacting_.kind != CloudKind::kinematic) {
        // ThermoParcel T, Cp; ReactingParcel mass0 and the mass fractions
        // (the names write() uses).
        auto need = [&](const std::string& f) {
            if (!has(f.c_str())) throw std::runtime_error(dir + "/" + f + " not found (cloud " + name_ + ")");
            return scalars(f.c_str());
        };
        h.T = need("T");
        h.Cp = need("Cp");
        h.mass0 = need("mass0");
        const std::size_t nY = static_cast<std::size_t>(h.nY);
        auto setColumn = [&](std::size_t j, const std::vector<scalar>& v) {
            for (std::size_t k = 0; k < v.size(); ++k) h.Y[k * nY + j] = v[k];
        };
        const char* typeNames[3] = {"gas", "liquid", "solid"};
        for (std::size_t ph = 0; ph < reacting_.phases.size(); ++ph) {
            const CompositionPhase& p = reacting_.phases[ph];
            const int o = reacting_.phaseOffset(static_cast<int>(ph));
            if (reacting_.kind == CloudKind::reactingMultiphase)
                setColumn(ph, need(std::string("Y") + typeNames[p.type]));
            for (std::size_t i = 0; i < p.names.size(); ++i)
                setColumn(static_cast<std::size_t>(o) + i, need("Y" + p.names[i] + p.stateLabel()));
        }
    }
    if (reacting_.spray) {
        auto need = [&](const char* f) {
            if (!has(f)) throw std::runtime_error(dir + "/" + f + " not found (cloud " + name_ + ")");
            return scalars(f);
        };
        const std::pair<const char*, int> cols[] = {{"d0", spD0},           {"liquidCore", spLiquidCore},
                                                    {"KHindex", spKHindex}, {"y", spY},
                                                    {"yDot", spYDot},       {"tc", spTc},
                                                    {"ms", spMs},           {"injector", spInjector},
                                                    {"tMom", spTMom},       {"user", spUser},
                                                    {"sigma", spSigma},     {"mu", spMu}};
        for (const auto& [f, j] : cols) {
            const auto v = need(f);
            for (std::size_t k = 0; k < v.size(); ++k) h.spray[k * kSprayFields + static_cast<std::size_t>(j)] = v[k];
        }
        if (!has("position0")) throw std::runtime_error(dir + "/position0 not found (cloud " + name_ + ")");
        const auto p0 = vectors("position0");
        for (std::size_t k = 0; k < p0.size(); ++k) {
            h.spray[k * kSprayFields + spPos0x] = p0[k].x;
            h.spray[k * kSprayFields + spPos0y] = p0[k].y;
            h.spray[k * kSprayFields + spPos0z] = p0[k].z;
        }
    }
    if (has("f")) h.f = vectors("f");
    if (has("angularMomentum")) h.angularMomentum = vectors("angularMomentum");
    if (has("torque")) h.torque = vectors("torque");
    if (mppic_ && has("UCorrect")) h.UCorrect = vectors("UCorrect");
    if (has("collisionRecordsPairOrigIdOfOther") && has("collisionRecordsPairData")) {
        const auto ids = readFieldField(dir + "/collisionRecordsPairOrigIdOfOther", n, 1);
        const auto data = readFieldField(dir + "/collisionRecordsPairData", n, 3);
        for (std::size_t k = 0; k < ids.size(); ++k) {
            if (ids[k].size() > static_cast<std::size_t>(kPairRecords))
                throw std::runtime_error(dir + ": a parcel has more pair collision records than VelaCFD keeps");
            h.nPair[k] = static_cast<label>(ids[k].size());
            for (std::size_t r = 0; r < ids[k].size(); ++r) {
                h.pairId[k * kPairRecords + r] = static_cast<label>(ids[k][r]);
                h.pairData[k * kPairRecords + r] =
                    Vec3{scalar(data[k][3 * r]), scalar(data[k][3 * r + 1]), scalar(data[k][3 * r + 2])};
            }
        }
    }
    if (has("collisionRecordsWallPRel") && has("collisionRecordsWallData")) {
        const auto rel = readFieldField(dir + "/collisionRecordsWallPRel", n, 3);
        const auto data = readFieldField(dir + "/collisionRecordsWallData", n, 3);
        for (std::size_t k = 0; k < rel.size(); ++k) {
            const std::size_t m = rel[k].size() / 3;
            if (m > static_cast<std::size_t>(kWallRecords))
                throw std::runtime_error(dir + ": a parcel has more wall collision records than VelaCFD keeps");
            h.nWall[k] = static_cast<label>(m);
            for (std::size_t r = 0; r < m; ++r) {
                h.wallPRel[k * kWallRecords + r] =
                    Vec3{scalar(rel[k][3 * r]), scalar(rel[k][3 * r + 1]), scalar(rel[k][3 * r + 2])};
                h.wallData[k * kWallRecords + r] =
                    Vec3{scalar(data[k][3 * r]), scalar(data[k][3 * r + 1]), scalar(data[k][3 * r + 2])};
            }
        }
    }
    parcels_.upload(h);
    log_ << "Read " << n << " parcels of cloud " << name_ << "\n";

    readRestartState(timeDir);
}

void KinematicCloud::readRestartState(const std::string& timeDir) {
    // Particle count and sub-model state.
    io::ParseOptions po;
    po.caseDir = case_.dir();
    const std::string udir = timeDir + "/uniform/lagrangian/" + name_;
    if (std::filesystem::exists(udir + "/cloudProperties")) {
        const io::Dictionary cp = io::readDictionary(udir + "/cloudProperties", po);
        const std::string me = "processor" + std::to_string(parallel::active() ? parallel::myRank() : 0);
        if (const io::Dictionary* p0 = cp.findDict(me))
            nextOrigId_ = p0->getOrDefault<label>("particleCount", nextOrigId_);
    }
    if (std::filesystem::exists(udir + "/" + name_ + "OutputProperties")) {
        const io::Dictionary op = io::readDictionary(udir + "/" + name_ + "OutputProperties", po);
        if (const io::Dictionary* im = op.findDict("injectionModel"))
            for (Injector& in : injectors_)
                if (const io::Dictionary* m = im->findDict(in.name)) {
                    in.volumeTotal = m->getOrDefault<double>("volumeTotal", in.volumeTotal);
                    in.massInjected = m->getOrDefault<double>("massInjected", 0.0);
                    in.nInjections = static_cast<label>(m->getOrDefault<double>("nInjections", 0.0));
                    in.parcelsAddedTotal = static_cast<label>(m->getOrDefault<double>("parcelsAddedTotal", 0.0));
                    in.timeStep0 = m->getOrDefault<double>("timeStep0", 0.0);
                }
        if (const io::Dictionary* pc = op.findDict("phaseChangeModel"))
            phaseChangeMass_ = WriteSum{pc->getOrDefault<double>("mass", 0.0), 0.0};
        if (const io::Dictionary* pm = op.findDict("patchInteractionModel")) {
            escapedParcels_ = static_cast<label>(pm->getOrDefault<double>("escapedParcels", 0.0));
            escapedMass_ = WriteSum{pm->getOrDefault<double>("escapedMass", 0.0), 0.0};
            if (const io::Dictionary* sw = interactionModel_.empty() ? nullptr : pm->findDict(interactionModel_)) {
                // "N ( 1 ( v ) 1 ( v ) ... )": the values are every third
                // token after the size, one injector per patch.
                auto lists = [&](const char* key, auto& out) {
                    const io::Entry* e = sw->findEntry(key);
                    if (!e) return;
                    std::vector<double> v;
                    for (const io::Token& t : e->stream()) {
                        if (t.type == io::Token::Type::Label) v.push_back(static_cast<double>(t.labelValue));
                        if (t.type == io::Token::Type::Scalar) v.push_back(t.scalarValue);
                    }
                    // v = N, 1, v0, 1, v1, ...
                    for (std::size_t i = 0; i < out.size() && 2 + 2 * i < v.size(); ++i) {
                        if constexpr (std::is_same_v<std::decay_t<decltype(out[i])>, WriteSum>)
                            out[i] = WriteSum{v[2 + 2 * i], 0.0};
                        else
                            out[i] = static_cast<std::decay_t<decltype(out[i])>>(v[2 + 2 * i]);
                    }
                };
                lists("nEscape", escapeN_);
                lists("massEscape", escapeMass_);
                lists("nStick", stickN_);
                lists("massStick", stickMass_);
            }
        }
    }
}

}  // namespace vela::lagrangian
