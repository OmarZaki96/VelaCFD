// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Kinematic particle cloud: the algorithm of OpenFOAM v1912's KinematicCloud
// and KinematicParcel, written from their documented behaviour.
#include "vela/lagrangian/kinematic_cloud.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iterator>
#include <limits>
#include <map>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <tuple>
#include <type_traits>

#include "../functionObjects/vtk_xml.hpp"
#include "buckets.hpp"
#include "vela/core/exec.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/file_handler.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/lagrangian/cloud_files.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/parallel/processor_patches.hpp"
#include "vela/parallel/split_ncc.hpp"
#include "vela/utilities/cloud_files.hpp"

namespace vela::lagrangian {

namespace {

constexpr scalar kRootVSmallS = scalar(1e-150);
constexpr scalar kPi = scalar(3.14159265358979323846);

[[noreturn]] void refuse(const std::string& key, const std::string& msg) { io::refuse(key, msg); }

// Tokens of an OpenFOAM list file after its FoamFile header: numbers,
// words and the characters ( ) { }.
std::vector<std::string> listTokens(const std::string& path) {
    std::string t = cloudFileText(path);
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

// A positions file of barycentric records ((a b c d) cell tetFace tetPt,
// OpenFOAM Foundation's IOPosition), not the pre-v1706 ((x y z) cell): the
// first record's parenthesised tuple has four numbers.
bool barycentricPositionsFile(const std::string& path) {
    const std::vector<std::string> t = listTokens(path);
    // count ( ( a b c d ) ...
    if (t.size() < 4 || t[1] != "(") return false;
    if (t[2] != "(") return false;
    std::size_t k = 3, n = 0;
    while (k < t.size() && t[k] != ")") ++k, ++n;
    return n == 4;
}

// A number of a cloud file, as std::stod reads it (strtod) but accepting
// subnormal values (OpenFOAM writes e.g. 2e-323; std::stod throws on them).
// Not readOfScalar's ESI strtold: OpenFOAM v2412 reads these files'
// numbers as strtod does (MPPIC columnDyM's positions file differs in five
// numbers, which moves parcels by an ulp).
double cloudNumber(const std::string& t) {
    char* end = nullptr;
    const double d = std::strtod(t.c_str(), &end);
    if (t.empty() || end != t.c_str() + t.size()) throw std::invalid_argument("bad number '" + t + "'");
    return d;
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
        item.push_back(cloudNumber(t));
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
                if (tok[i] != "(" && tok[i] != ")") item.push_back(cloudNumber(tok[i]));
                ++i;
            }
            ++i;
            for (long r = 0; r < m; ++r) v.insert(v.end(), item.begin(), item.end());
        } else {
            if (tok.at(i++) != "(") throw bad();
            while (static_cast<long>(v.size()) < m * width) {
                if (tok.at(i) != "(" && tok[i] != ")") v.push_back(cloudNumber(tok[i]));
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
                v.push_back(cloudNumber(t));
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
                               std::ostream& log, const std::string& phase, bool mppic, CloudKind kind, bool spray,
                               const std::string& muName, bool colliding, const std::string& thermoPhase)
    : name_(name), phase_(phase), muName_(muName), thermoPhase_(thermoPhase), case_(c), mesh_(mesh), g_(g), log_(log) {
    reacting_.kind = kind;
    reacting_.spray = spray;
    mppicCloud_ = mppic;
    // colliding false: a plain KinematicCloud (uncoupledKinematicParcelFoam).
    colliding_ = colliding && !mppic && kind == CloudKind::kinematic;
    readProperties();
    parcels_.nY = reacting_.nY();
    parcels_.nSpray = reacting_.spray ? kSprayFields : 0;
    failed_ = Array<label>(3);  // move status: failure code, any patch fate, any parcel removed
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
            else if (0.0 < in.duration) {
                // PatchInjection::parcelsToInject(0, duration) (steady: (0,
                // 1)): draws the cloud's first random number (globalPosition:
                // the master's).
                const double nParcels = (transient_ ? in.duration : 1.0) * in.parcelsPerSecond;
                const double rndPos = 0.0 + globalSample01() * (1.0 - 0.0);
                nTotal = static_cast<label>(std::floor(nParcels));
                if (nTotal > 0 && nParcels - double(nTotal) > rndPos) ++nTotal;
            }
            mass += in.massTotal * (in.massTotal / double(nTotal));
            massTotal += in.massTotal;
        }
        std::ostringstream os;
        os.precision(case_.control().writePrecision);
        os << mass / massTotal;
        log_ << "Average parcel mass: " << os.str() << "\n";
        averageParcelMass_ = mass / massTotal;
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
    UTurb.push_back(o.UTurb[k]);
    tTurb.push_back(o.tTurb[k]);
    T.push_back(o.T[k]);
    Cp.push_back(o.Cp[k]);
    mass0.push_back(o.mass0[k]);
    canCombust.push_back(o.canCombust[k]);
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
    h.UTurb = UTurb.toHost();
    h.tTurb = tTurb.toHost();
    h.T = T.toHost();
    h.Cp = Cp.toHost();
    h.mass0 = mass0.toHost();
    h.canCombust = canCombust.toHost();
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

ParcelArrays ParcelArrays::copyRecords() const {
    ParcelArrays c;
    c.state = state.clone();
    c.U = U.clone();
    c.f = f.clone();
    c.angularMomentum = angularMomentum.clone();
    c.torque = torque.clone();
    c.UCorrect = UCorrect.clone();
    c.d = d.clone();
    c.rho = rho.clone();
    c.nParticle = nParticle.clone();
    c.age = age.clone();
    c.UTurb = UTurb.clone();
    c.tTurb = tTurb.clone();
    c.T = T.clone();
    c.Cp = Cp.clone();
    c.mass0 = mass0.clone();
    c.canCombust = canCombust.clone();
    c.Y = Y.clone();
    c.spray = spray.clone();
    c.origId = origId.clone();
    c.origProc = origProc.clone();
    c.typeId = typeId.clone();
    c.active = active.clone();
    c.nPair = nPair.clone();
    c.pairId = pairId.clone();
    c.pairData = pairData.clone();
    c.nWall = nWall.clone();
    c.wallPRel = wallPRel.clone();
    c.wallData = wallData.clone();
    c.nY = nY;
    c.nSpray = nSpray;
    return c;
}

void ParcelArrays::setRecords(ParcelArrays&& o) {
    state = std::move(o.state);
    U = std::move(o.U);
    f = std::move(o.f);
    angularMomentum = std::move(o.angularMomentum);
    torque = std::move(o.torque);
    UCorrect = std::move(o.UCorrect);
    d = std::move(o.d);
    rho = std::move(o.rho);
    nParticle = std::move(o.nParticle);
    age = std::move(o.age);
    UTurb = std::move(o.UTurb);
    tTurb = std::move(o.tTurb);
    T = std::move(o.T);
    Cp = std::move(o.Cp);
    mass0 = std::move(o.mass0);
    canCombust = std::move(o.canCombust);
    Y = std::move(o.Y);
    spray = std::move(o.spray);
    origId = std::move(o.origId);
    origProc = std::move(o.origProc);
    typeId = std::move(o.typeId);
    active = std::move(o.active);
    nPair = std::move(o.nPair);
    pairId = std::move(o.pairId);
    pairData = std::move(o.pairData);
    nWall = std::move(o.nWall);
    wallPRel = std::move(o.wallPRel);
    wallData = std::move(o.wallData);
    nY = o.nY;
    nSpray = o.nSpray;
    keep.resize(state.size());
    label* pk = keep.data();
    parallel_for(state.size(), VELA_LAMBDA(label k) { pk[k] = 1; });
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
    UTurb.assign(h.UTurb);
    tTurb.assign(h.tTurb);
    T.assign(h.T);
    Cp.assign(h.Cp);
    mass0.assign(h.mass0);
    canCombust.assign(h.canCombust);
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
        appendRecords(UTurb, o.UTurb, idx, m, 1);
        appendRecords(tTurb, o.tTurb, idx, m, 1);
        appendRecords(canCombust, o.canCombust, idx, m, 1);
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

void ParcelArrays::keepOnly(const std::vector<label>& keepHost) {
    // The records with keepHost[k] != 0, in order, gathered on the device
    // (the same arrays and values as download, drop, upload).
    std::vector<label> sel;
    for (std::size_t k = 0; k < keepHost.size(); ++k)
        if (keepHost[k]) sel.push_back(static_cast<label>(k));
    const label m = static_cast<label>(sel.size());
    const Array<label> idx(sel);
    const auto gather = [&](auto& a, label stride) {
        std::remove_reference_t<decltype(a)> out;
        appendRecords(out, a, idx, m, stride);
        a = std::move(out);
    };
    gather(state, 1);
    gather(U, 1);
    gather(f, 1);
    gather(angularMomentum, 1);
    gather(torque, 1);
    gather(UCorrect, 1);
    gather(d, 1);
    gather(rho, 1);
    gather(nParticle, 1);
    gather(age, 1);
    gather(UTurb, 1);
    gather(tTurb, 1);
    gather(T, 1);
    gather(Cp, 1);
    gather(mass0, 1);
    gather(canCombust, 1);
    gather(Y, nY);
    gather(spray, nSpray);
    gather(origId, 1);
    gather(origProc, 1);
    gather(typeId, 1);
    gather(active, 1);
    gather(nPair, 1);
    gather(pairId, kPairRecords);
    gather(pairData, kPairRecords);
    gather(nWall, 1);
    gather(wallPRel, kWallRecords);
    gather(wallData, kWallRecords);
    if (keep.size() != m) keep.resize(m);
    label* pk = keep.data();
    parallel_for(m, VELA_LAMBDA(label i) { pk[i] = 1; });
}

// A new parcel's host data (no collision state).
namespace {

// KinematicParcel::calcVelocity: drag (implicit coefficient Sp) and gravity
// (explicit), integrated over dt with the Euler (integ 0) or analytical
// scheme. Returns the velocity change, the explicit acceleration and Sp.
struct VelocityUpdate {
    Vec3 deltaU, ancp;
    scalar Sp;
    scalar massEff;  // the parcel mass and its added (virtual) mass
};

// The forces that depend on the carrier's velocity field around the parcel
// (pressureGradient, virtualMass, SaffmanMeiLiftForce) and the shape
// coefficients of nonSphereDrag.
struct FieldForces {
    bool pressureGradient = false, virtualMass = false, lift = false;
    bool coupled = true;                // false: no coupled forces (spray liquid core)
    scalar Cvm = 0;                     // virtual mass coefficient
    Vec3 DUcDt{}, curlUc{};             // at the parcel
    scalar a = 0, b = 0, c = 0, d = 0;  // nonSphereDrag (Haider and Levenspiel)
};

// Saffman-Mei shear lift coefficient (Mei 1992), Rew the shear Reynolds
// number rho |curl U| d^2 / mu.
VELA_HD inline scalar saffmanMeiCl(scalar rhoc, scalar magCurl, scalar d, scalar muc, scalar Re) {
    const scalar Rew = rhoc * magCurl * (d * d) / (muc + kRootVSmallS);
    const scalar beta = scalar(0.5) * (Rew / (Re + kRootVSmallS));
    const scalar alpha = scalar(0.3314) * std::sqrt(beta);
    const scalar f = (scalar(1) - alpha) * std::exp(scalar(-0.1) * Re) + alpha;
    const scalar Cld = Re < scalar(40) ? scalar(6.46) * f : scalar(6.46) * scalar(0.0524) * std::sqrt(beta * Re);
    return scalar(3) / (scalar(6.28318530717958647692) * std::sqrt(Rew + kRootVSmallS)) * Cld;
}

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
                                           bool grav, const Vec3& g, int integ, bool iface = false, scalar ifaceC = 0,
                                           const Vec3& gradAlpha = Vec3{}, scalar tomSigma = 0, int tomCont = 0,
                                           double small = 1e-15, const FieldForces& ff = FieldForces{}) {
    scalar Sp = 0;
    if (dragModel == 1) {
        Sp = Sp + mass * scalar(0.75) * muc * CdReSphere(Re) / (rhoP * (d * d));
    } else if (dragModel == 6) {
        // nonSphereDrag (Haider and Levenspiel 1989).
        const scalar cdre =
            scalar(24) * (scalar(1) + ff.a * std::pow(Re, ff.b)) + Re * ff.c / (scalar(1) + ff.d / (Re + kRootVSmallS));
        Sp = Sp + mass * scalar(0.75) * muc * cdre / (rhoP * (d * d));
    } else if (dragModel == 5) {
        // TomiyamaDrag (v2412): CdRe by contamination, at least the Eotvos
        // limit Re 8/3 Eo/(Eo + 4); Eo with the gravity along the parcel's
        // own velocity.
        const scalar f = scalar(1) + scalar(0.15) * std::pow(Re, scalar(0.687));
        scalar cdre = tomCont == 0   ? (scalar(16) * f < scalar(48) ? scalar(16) * f : scalar(48))
                      : tomCont == 1 ? (scalar(24) * f < scalar(72) ? scalar(24) * f : scalar(72))
                                     : scalar(24) * f;
        const scalar magU = std::sqrt(dotOF(Up, Up));
        const Vec3 dir = Up / (magU > kRootVSmallS ? magU : kRootVSmallS);
        const scalar gd = dotOF(g, dir);
        const scalar dr = rhoP - rhoc;
        const scalar Eo =
            (gd < 0 ? -gd : gd) * (dr < 0 ? -dr : dr) * (d * d) / (tomSigma > kRootVSmallS ? tomSigma : kRootVSmallS);
        const scalar lim = Re * scalar(8) / scalar(3) * Eo / (Eo + scalar(4));
        if (lim > cdre) cdre = lim;
        Sp = Sp + mass * scalar(0.75) * muc * cdre / (rhoP * (d * d));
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
    // InterfaceForce: C mass grad(alpha (1 - alpha)) at the parcel.
    if (iface) Su = Su + (ifaceC * mass) * gradAlpha;
    // The carrier's acceleration and shear: coupled forces, so the carrier
    // feels them too; the virtual mass also adds to the parcel's inertia.
    Vec3 Scp{};
    scalar massEff = mass;
    if (ff.coupled) {
        if (ff.pressureGradient) Scp = Scp + (mass * rhoc / rhoP) * ff.DUcDt;
        if (ff.virtualMass) Scp = Scp + ff.Cvm * ((mass * rhoc / rhoP) * ff.DUcDt);
        if (ff.lift) {
            const scalar Cl = saffmanMeiCl(rhoc, std::sqrt(dotOF(ff.curlUc, ff.curlUc)), d, muc, Re);
            Scp = Scp + (mass / rhoP * rhoc * Cl) * crossOF(Uc - Up, ff.curlUc);
        }
    }
    if (ff.virtualMass) massEff = massEff + mass * rhoc / rhoP * ff.Cvm;
    const Vec3 acp = (Sp * Uc + Scp) / massEff;
    const Vec3 ancp = (Su + Vec3{}) / massEff;
    const scalar bcp = Sp / massEff;
    scalar dtEff;
    if (integ == 0) {
        dtEff = dt / (1 + bcp * dt);
    } else {
        const scalar bdt = bcp * dt;
        dtEff = (bdt < 0 ? -bdt : bdt) > scalar(small) ? (1 - std::exp(-bcp * dt)) / bcp : dt;
    }
    const Vec3 deltaU = ((acp + ancp) - bcp * Up) * dtEff;
    return VelocityUpdate{deltaU, ancp, Sp, massEff};
}

// Everything the reacting sub-step reads besides the parcel (captured by
// value in the move kernel; the liquids live in device memory).
struct ReactingKernel {
    int kind = 0;    // CloudKind
    FieldForces ff;  // set per parcel
    // OpenFOAM 13 ThermoParcel::calc: Cp = composition().Cp(0, (1), p, T0)
    // after the heat transfer: for a solid phase 0, the carrier's FIRST
    // solid (properties()[0]). Negative: Cp kept (v1912).
    double thermoCp13 = -1;
    // ... for a liquid phase 0: Cp = liq->Cp(p, T0, X(thermoLiqY)).
    int thermoLiqN = 0;
    double thermoLiqY[thermo::kMaxLiquids] = {};
    // OpenFOAM 13 ReactingMultiphaseParcel: Cp = CpEff(T0) before the heat
    // transfer.
    bool cpEffAtT0 = false;
    // OpenFOAM 13/14: a multiphase parcel's new mass is what
    // updateMassFractions returns (the sum of the phases' new masses); the
    // ESI versions take mass0 less the losses.
    bool massFromPhases = false;
    // OpenFOAM's small for the temperature integrator (OpenFOAM 13/14: the
    // machine epsilon, v1912-v2606: 1e-15).
    double small = 1e-15;
    const scalar *Tc = nullptr, *Cpc = nullptr, *kappac = nullptr, *pc = nullptr;
    CarrierCell gas;
    const thermo::LiquidMixtureView* liq = nullptr;
    PhaseChangeSettings pcs;
    double TMin = 200, TMax = 5000, pMin = 1000, minParcelMass = 1e-15;
    bool constantVolume = false, heatTransfer = false;
    // volumeUpdateMethod updateRhoAndVol (OpenFOAM v2412).
    bool updateRhoAndVol = false;
    // The carrier density field (liquidEvapFuchsKnudsen: thermo.rho()).
    const scalar* rhoCell = nullptr;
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
    RanzMarshallNu rm;
    int cidL[thermo::kMaxLiquids] = {};
    double Cbag = 6, Cb = 0.785, Cstrip = 0.5, Cs = 10;
    double TABComega = 8, TABCmu = 5, TABtwoWeCrit = 12;
    int smdMethod = 2;
    double ETABk1 = 0.2, ETABk2 = 0.2, ETABWeTransition = 100, ETABAWe = 0;
    double PEB1 = 0.375, PEB2 = 0.2274;
    double KHB0 = 0.61, KHB1 = 40, KHCtau = 1, KHCRT = 0.1, KHmsLimit = 0.03, KHWeberLimit = 6;
    double SHF[29] = {};
    double avgParcelMass = 0;  // SprayCloud::averageParcelMass (ReitzKHRT)
    // Atomization (SprayParcel::calcAtomization): the model and its
    // coefficients, the time at the end of the step, the injectors' first
    // start and last end, the ambient pressure (the carrier's mean p) and the
    // cone nozzles' flow-rate profiles (volumeToInject).
    int atomization = 0;
    double BSB = 0, BSangle = 0, LISACl = 0, LISAcTau = 0, LISAExp = 0, LISADir[3] = {0, 0, 0};
    int LISASmd = 2;
    double curTime = 0, soi = 0, tEnd = 0, pAmbient = 0;
    static constexpr int kMaxInj = 4;
    int nInj = 0;
    const double *injX = nullptr, *injY = nullptr;
    int injOff[kMaxInj] = {}, injN[kMaxInj] = {}, injTable[kMaxInj] = {};
    double injC[kMaxInj] = {}, injDur[kMaxInj] = {};
    // cellValueSourceCorrection: the corrected carrier temperature and heat
    // capacity of the parcel's cell (ReactingParcel::cellValueSourceCorrection).
    bool corrected = false;
    double TcCorr = 0, CpcCorr = 0;
    // ReactingMultiphaseParcel: the solids (indexed by the solid component)
    // and the devolatilisation and surface reaction models.
    SolidProps sol[kMaxSolids] = {};
    CoalSettings coal;
    // ReactingHeterogeneousParcel: the heterogeneous reaction model and the
    // offset of the progress variables F in Y.
    HeterogeneousSettings het;
    int offF = 0;
    // Cloud radiation: the parcels' emissivity, Stefan-Boltzmann and the
    // incident radiation G of the cells.
    bool radiation = false;
    double epsilon0 = 0, sigma = 0;
    const scalar* G = nullptr;
};

struct ReactingStepResult {
    bool keep;
    double phaseChangeMass;                 // np0 * mass evaporated
    double devolMass = 0, surfaceMass = 0;  // np0 * mass devolatilised / reacted
    // Spray breakup that adds a child parcel (ReitzKHRT): its diameter,
    // the mass it takes from the parent and its momentum relaxation time.
    bool child = false;
    double dChild = 0, massChild = 0, tMomChild = 0;
};

// The sources of a sub-step in OpenFOAM's order (exact live accumulation):
// mass entries (carrier specie, mass, its enthalpy dm*hs; withU: also
// dm*U to UTrans), then the absorbed parcel's momentum and enthalpy
// (absorbed) or the momentum and heat transfer, then the radiation sums.
constexpr int kMaxSrcE = kMaxSrcM + 4;
struct SourceEvents {
    int n = 0;
    int gid[kMaxSrcE];
    double dm[kMaxSrcE], dmhs[kMaxSrcE];
    bool hasHs[kMaxSrcE];
    bool withU = true;
    bool absorbed = false;
    Vec3 Uabs;
    double hsAbs = 0;
    double radA = 0, radT4 = 0, radAT4 = 0;
};

// A coupled parcel's sources of one sub-step, summed in OpenFOAM's order:
// mass per gas then liquid component (m), momentum (U, with the implicit
// coefficient UCoeff) and sensible enthalpy (hs, hsCoeff).
struct ReactingSources {
    double m[kMaxSrcM];
    Vec3 U;
    double UCoeff, hs, hsCoeff;
    // Multiphase and thermo parcels: the same sources as events, for the
    // live (in-order) accumulation; dU and dhs: np0*dUTrans, np0*dhsTrans.
    bool exact = false;
    SourceEvents ev;
    Vec3 dU;
    double dhs = 0;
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
    double mass1 = mass0 - dMassTot;
    if (multi && K.massFromPhases) {
        // OpenFOAM 13/14: the sum of the phases' new masses (see the
        // ReactingMultiphase parcel below).
        mass1 = (mass0 * double(Y[K.idG]) + (mass0 * double(Y[K.idL]) - dMassTot)) + mass0 * double(Y[K.idS]);
        if (mass1 < kThermoRootVSmall) mass1 = kThermoRootVSmall;
    }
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
    const double htc = K.heatTransfer ? htcRanzMarshall(double(d), Res, sv.Pr, sv.kappas, NCpW, K.bird, K.rm) : 0.0;
    const HeatTransferResult ht = heatTransfer(T0, double(Cp), double(d), double(rhoP), Tc, dt, htc, Sh, K.TMin, K.TMax,
                                               K.integT, K.heatTransfer, false, 0, 0, 0, K.small);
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
                                           dt, dragModel, ac, grav, g, integ, false, 0, Vec3{}, 0, 0, K.small, K.ff);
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
        Vec3 dUTrans = Vec3{} - vu.massEff * (vu.deltaU - vu.ancp * dt);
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

// ReactingMultiphaseParcel::calc (one sub-step): phase change of the liquid
// phase, devolatilisation of the gas phase (constantRateDevolatilisation),
// the surface reaction of the solid carbon (COxidationKineticDiffusion-
// LimitedRate), the mass and diameter update, heat transfer (with cloud
// radiation), the heat capacity CpEff and the velocity. canCombust: the
// parcel's flag (0 not yet, 1 combusting, -1 never); parcelMass0 its
// injected mass.
VELA_HD inline ReactingStepResult multiphaseStep(const ReactingKernel& K, label cell, scalar dt, scalar rhoc0,
                                                 const Vec3& Uc, scalar muc, scalar np0, scalar& d, scalar& rhoP,
                                                 scalar& T, scalar& Cp, scalar* Y, Vec3& Up, int dragModel, scalar ac,
                                                 bool grav, const Vec3& g, int integ, ReactingSources* S,
                                                 const int* geomD, label& canCombust, double parcelMass0) {
    const double pi = 3.14159265358979323846;
    ReactingStepResult res{true, 0};
    if (S) {
        for (int k = 0; k < kMaxSrcM; ++k) S->m[k] = 0;
        S->U = Vec3{0, 0, 0};
        S->UCoeff = 0;
        S->hs = 0;
        S->hsCoeff = 0;
        S->exact = true;
        S->ev.n = 0;
        S->ev.withU = true;
        S->ev.absorbed = false;
        S->ev.radA = S->ev.radT4 = S->ev.radAT4 = 0;
        S->dU = Vec3{0, 0, 0};
        S->dhs = 0;
    }
    const thermo::LiquidMixtureView& liq = *K.liq;
    const CoalSettings& cs = K.coal;
    double Tc = K.corrected ? K.TcCorr : double(K.Tc[cell]);
    if (Tc < K.TMin) Tc = K.TMin;
    const double Cpc = K.corrected ? K.CpcCorr : double(K.Cpc[cell]);
    double pc = K.pc[cell];
    if (pc < K.pMin) pc = K.pMin;
    const double rhoc = rhoc0;
    const double d0 = d, T0 = T;
    const double mass0 = double(rhoP) * (pi / 6.0 * (d0 * d0 * d0));
    SurfaceValues sv = surfaceValues(T0, Tc, rhoc, muc, K.kappac[cell], Cpc, K.TMin);
    double NCpW = 0;
    double Cs[kMaxCarrierSpecies];
    if (K.bird)
        for (int i = 0; i < K.gas.n; ++i) Cs[i] = 0;
    double Res = parcelRe(scalar(sv.rhos), Up, Uc, scalar(d0), scalar(sv.mus));
    scalar* YG = Y + K.offG;
    scalar* YL = Y + K.offL;
    scalar* YS = Y + K.offS;
    double Sh = 0, dhsTrans = 0;

    // Phase change of the liquid phase.
    const double YPhase = double(Y[K.idL]);
    double dMassPC[thermo::kMaxLiquids] = {};
    // liquidEvapFuchsKnudsen (v2412) also condenses onto a dry parcel.
    const bool fk = K.pcs.model == 3;
    if (K.pcs.model != 0 && (fk || !(YPhase < kThermoSmall))) {
        double Yl[thermo::kMaxLiquids], X[thermo::kMaxLiquids];
        for (int i = 0; i < K.nL; ++i) Yl[i] = YL[i];
        liq.X(Yl, X);
        const double Tvap = fk ? 0.0 : liq.Tpt(X);
        if (!(T0 < Tvap)) {
            const double TMaxPC = liq.pvInvert(pc, X);
            const double Tdash = T0 < TMaxPC ? T0 : TMaxPC;
            const double Tsdash = sv.Ts < TMaxPC ? sv.Ts : TMaxPC;
            CarrierCell gas = K.gas;
            gas.cell = cell;
            if (fk) {
                const int lid = K.pcs.liqId[0], sid = K.pcs.solId;
                const double liqMass = YPhase * double(YL[lid]) * mass0;
                const double solMass = double(Y[K.idS]) * double(YS[sid]) * mass0;
                phaseChangeFuchsKnudsen(K.pcs, liq.p[lid], K.sol[sid].W, gas, double(K.rhoCell[cell]), dt, Res,
                                        sv.mus / sv.rhos, double(rhoP), d0, Tdash, Tsdash, pc, liqMass, solMass,
                                        dMassPC);
            } else {
                phaseChangeCalculate(K.pcs, liq, gas, dt, Res, sv.mus / sv.rhos, d0, Tdash, Tsdash, pc, Tc, X, dMassPC);
            }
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
                const double Wc = rhoc * K.pcs.RR * Tc / pc;
                for (int i = 0; i < K.nL; ++i) {
                    const int cid = K.cidL[i];
                    const thermo::ThermoProperties& sp = K.gas.sp[cid];
                    const double Cpi = sp.Cp(scalar(pc), scalar(Tsdash));
                    const double W = sp.W;
                    const double Ni = dMassPC[i] / (pi * d0 * d0 * dt * W);
                    const double Dab = liq.p[i].D(pc, Tsdash, Wc);
                    NCpW += Ni * Cpi * W;
                    Cs[cid] += Ni * d0 / (2.0 * Dab);
                }
            }
        }
    }

    // Devolatilisation (calcDevolatilisation, constantRateDevolatilisation).
    double dMassDV[kMaxSrcM] = {};
    label cc = canCombust;
    if (cs.noDevolBurns && cc != -1) cc = 1;
    if (cs.devol != 0 && !(T0 < cs.TDevol) && cc != -1) {
        bool done = true;
        for (int v = 0; v < cs.nVolatile; ++v) {
            const int id = cs.volatileGas[v];
            const double massVolatile0 = parcelMass0 * cs.YVolatile0[v];
            const double massVolatile = mass0 * (double(Y[K.idG]) * double(YG[id]));
            done = done && (massVolatile <= cs.residualCoeff * massVolatile0);
            const double r = dt * cs.A0[v] * massVolatile0;
            dMassDV[id] = r < massVolatile ? r : massVolatile;
        }
        if (done && cc != -1) cc = 1;
        double dMassTot = 0;
        for (int i = 0; i < K.nG; ++i) dMassTot += dMassDV[i];
        res.devolMass = double(np0) * dMassTot;
        Sh -= dMassTot * cs.LDevol / dt;
        if (K.bird) {
            double Wc = rhoc * K.pcs.RR * Tc / pc;
            if (Wc < kThermoSmall) Wc = kThermoSmall;
            const double c15 = std::cbrt(15.0) + std::cbrt(15.0);
            const double beta = c15 * c15;
            for (int i = 0; i < K.nG; ++i) {
                const int id = K.gidG[i];
                const thermo::ThermoProperties& sp = K.gas.sp[id];
                const double Cpi = sp.Cp(scalar(pc), scalar(sv.Ts));
                const double W = sp.W;
                const double Ni = dMassDV[i] / (pi * d0 * d0 * dt * W);
                const double Dab =
                    3.6059e-3 * std::pow(1.8 * sv.Ts, 1.75) * std::sqrt(1.0 / W + 1.0 / Wc) / (pc * beta);
                NCpW += Ni * Cpi * W;
                Cs[id] += Ni * d0 / (2.0 * Dab);
            }
        }
    }
    canCombust = cc;

    // Surface reaction (calcSurfaceReactions,
    // COxidationKineticDiffusionLimitedRate): C(s) + Sb O2 -> CO2.
    double dMassSRSolid[kMaxSolids] = {};
    double dmO2 = 0, dmCO2 = 0;
    if (cs.surface != 0 && cc == 1) {
        double hReaction = 0;
        const double fComb = double(Y[K.idS]) * double(YS[cs.CsLocal]);
        if (!(fComb < kThermoSmall)) {
            const double YO2 = K.gas.Y[cs.O2][cell];
            const double D0 = cs.C1 / d0 * std::pow(0.5 * (T0 + Tc), 0.75);
            const double Rk = cs.C2 * std::exp(-cs.E / (K.pcs.RR * Tc));
            const double Ap = pi * (d0 * d0);
            double dmC = Ap * rhoc * K.pcs.RR * Tc * YO2 / cs.WO2 * D0 * Rk / (D0 + Rk) * dt;
            const double cap = mass0 * fComb;
            dmC = cap < dmC ? cap : dmC;
            const double dOmega = dmC / cs.WC;
            dmO2 = dOmega * cs.Sb * cs.WO2;
            dmCO2 = dOmega * (cs.WC + cs.Sb * cs.WO2);
            dMassSRSolid[cs.CsLocal] += dOmega * cs.WC;
            const double HsC = K.sol[cs.CsLocal].Cp * (T0 - 298.15);
            hReaction = dmC * HsC - dmCO2 * cs.HcCO2;
        }
        double sS = 0;
        for (int i = 0; i < K.nS; ++i) sS += dMassSRSolid[i];
        res.surfaceMass = double(np0) * ((0.0 + 0.0) + sS);
        double xsi = T0 / K.TMax;
        if (xsi > 1.0) xsi = 1.0;
        const double coeff = (1.0 - xsi * xsi) * cs.hRetentionCoeff;
        Sh += coeff * hReaction / dt;
        dhsTrans += (1.0 - coeff) * hReaction;
    }

    // Mass update.
    double sG = 0, sL = 0, sSol = 0;
    for (int i = 0; i < K.nG; ++i) sG += dMassDV[i];
    for (int i = 0; i < K.nL; ++i) sL += dMassPC[i];
    for (int i = 0; i < K.nS; ++i) sSol += dMassSRSolid[i];
    // OpenFOAM 13/14: updateMassFractions returns the sum of the phases' new
    // masses, each mass0*YMix minus its losses, so it keeps any departure of
    // the phase fractions' sum from 1 (e.g. fractions read back from a
    // written time). v1912 to v2606: mass0 less the losses.
    double mass1 = ((mass0 - sG) - sL) - sSol;
    if (K.massFromPhases) {
        mass1 = ((mass0 * double(Y[K.idG]) - sG) + (mass0 * double(Y[K.idL]) - sL)) + (mass0 * double(Y[K.idS]) - sSol);
        if (mass1 < kThermoRootVSmall) mass1 = kThermoRootVSmall;
    }
    if (double(np0) * mass1 < K.minParcelMass) {
        res.keep = false;
        if (S) {
            // Absorb the parcel into the carrier: its gas and liquid
            // components, momentum and HsEff(pc, T0).
            const double dm = double(np0) * mass0;
            double HsG = 0, HsL = 0, HsS = 0;
            SourceEvents& ev = S->ev;
            for (int i = 0; i < K.nG; ++i) {
                const double m = dm * double(Y[K.idG]) * double(YG[i]);
                S->m[i] = m;
                ev.gid[ev.n] = K.gidG[i];
                ev.dm[ev.n] = m;
                ev.hasHs[ev.n] = false;
                ++ev.n;
                HsG += double(YG[i]) * double(K.gas.sp[K.gidG[i]].Hs(scalar(pc), scalar(T0)));
            }
            for (int i = 0; i < K.nL; ++i) {
                const double m = dm * double(Y[K.idL]) * double(YL[i]);
                S->m[K.nG + i] = m;
                ev.gid[ev.n] = K.gidL[i];
                ev.dm[ev.n] = m;
                ev.hasHs[ev.n] = false;
                ++ev.n;
                HsL += double(YL[i]) * (liq.p[i].h(T0) - liq.p[i].h(298.15));
            }
            for (int i = 0; i < K.nS; ++i) HsS += double(YS[i]) * K.sol[i].Cp * T0;
            ev.withU = false;
            ev.absorbed = true;
            ev.Uabs = scalar(dm) * Up;
            const double HsEff = (double(Y[K.idG]) * HsG + double(Y[K.idL]) * HsL) + double(Y[K.idS]) * HsS;
            ev.hsAbs = dm * HsEff;
            S->U = ev.Uabs;
            S->hs = ev.hsAbs;
            res.phaseChangeMass += double(np0) * mass1;
        }
        return res;
    }
    {
        // updateMassFractions: per phase, then the phase fractions.
        const double mG0 = mass0 * double(Y[K.idG]);
        const double mG1 = mG0 - sG;
        if (mG1 > kThermoRootVSmall)
            for (int i = 0; i < K.nG; ++i) YG[i] = scalar((double(YG[i]) * mG0 - dMassDV[i]) / mG1);
        const double mL0 = mass0 * double(Y[K.idL]);
        const double mL1 = mL0 - sL;
        if (mL1 > kThermoRootVSmall)
            for (int i = 0; i < K.nL; ++i) YL[i] = scalar((double(YL[i]) * mL0 - dMassPC[i]) / mL1);
        const double mS0 = mass0 * double(Y[K.idS]);
        const double mS1 = mS0 - sSol;
        if (mS1 > kThermoRootVSmall)
            for (int i = 0; i < K.nS; ++i) YS[i] = scalar((double(YS[i]) * mS0 - dMassSRSolid[i]) / mS1);
        double massNew = (mG1 + mL1) + mS1;
        if (massNew < kThermoRootVSmall) massNew = kThermoRootVSmall;
        double ph[3];
        ph[K.idG] = mG1 / massNew;
        ph[K.idL] = mL1 / massNew;
        ph[K.idS] = mS1 / massNew;
        // YMix as stored (single precision builds round here).
        double y[3];
        for (int j = 0; j < 3; ++j) y[j] = double(scalar(ph[j]));
        const double Yt = (y[0] + y[1]) + y[2];
        for (int j = 0; j < 3; ++j) Y[j] = scalar(y[j] / Yt);
    }
    if (K.cpEffAtT0) {
        // OpenFOAM 13: Cp_ = CpEff(pc, T0) of the updated composition before
        // the heat transfer (v1912 keeps the previous step's Cp).
        double cg = 0, cl = 0, csd = 0;
        for (int i = 0; i < K.nG; ++i) cg += double(YG[i]) * double(K.gas.sp[K.gidG[i]].Cp(scalar(pc), scalar(T0)));
        for (int i = 0; i < K.nL; ++i) cl += double(YL[i]) * liq.p[i].Cp(T0);
        for (int i = 0; i < K.nS; ++i) csd += double(YS[i]) * K.sol[i].Cp;
        Cp = scalar((double(Y[K.idG]) * cg + double(Y[K.idL]) * cl) + double(Y[K.idS]) * csd);
    }
    if (K.updateRhoAndVol) {
        // ReactingMultiphaseParcel::updatedDeltaVolume (v2412: its solid
        // term adds the solid MASS change, as v2412 does).
        double dVol = 0;
        for (int i = 0; i < K.nG; ++i) dVol -= dMassDV[i] / double(K.gas.sp[K.gidG[i]].rho(scalar(pc), scalar(T0)));
        for (int i = 0; i < K.nL; ++i) dVol -= dMassPC[i] / liq.p[i].rho(T0);
        double sumSolid = 0;
        for (int i = 0; i < K.nS; ++i) sumSolid += dMassSRSolid[i];
        dVol += sumSolid;
        const double rho1 = mass1 / (pi / 6.0 * (d0 * d0 * d0) + dVol);
        rhoP = scalar(rho1);
        d = scalar(std::cbrt(mass1 / double(rhoP) * 6.0 / pi));
    } else if (K.constantVolume)
        rhoP = scalar(mass1 / (pi / 6.0 * (d0 * d0 * d0)));
    else
        d = scalar(std::cbrt(mass1 / double(rhoP) * 6.0 / pi));
    if (K.bird) {
        // ReactingParcel::correctSurfaceValues.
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
    Res = parcelRe(scalar(sv.rhos), Up, Uc, d, scalar(sv.mus));
    const double htc = K.heatTransfer ? htcRanzMarshall(double(d), Res, sv.Pr, sv.kappas, NCpW, K.bird, K.rm) : 0.0;
    const double Gc = K.radiation ? double(K.G[cell]) : 0.0;
    const HeatTransferResult ht = heatTransfer(T0, double(Cp), double(d), double(rhoP), Tc, dt, htc, Sh, K.TMin, K.TMax,
                                               K.integT, K.heatTransfer, K.radiation, K.epsilon0, Gc, K.sigma, K.small);
    T = scalar(ht.T);
    {
        // CpEff(pc, T): the phases' heat capacities.
        const double Tn = double(T);
        double cg = 0, cl = 0, csd = 0;
        for (int i = 0; i < K.nG; ++i) cg += double(YG[i]) * double(K.gas.sp[K.gidG[i]].Cp(scalar(pc), scalar(Tn)));
        for (int i = 0; i < K.nL; ++i) cl += double(YL[i]) * liq.p[i].Cp(Tn);
        for (int i = 0; i < K.nS; ++i) csd += double(YS[i]) * K.sol[i].Cp;
        Cp = scalar((double(Y[K.idG]) * cg + double(Y[K.idL]) * cl) + double(Y[K.idS]) * csd);
    }
    const VelocityUpdate vu = calcVelocity(Up, Uc, scalar(mass1), d, rhoP, scalar(rhoc), scalar(sv.mus), scalar(Res),
                                           dt, dragModel, ac, grav, g, integ, false, 0, Vec3{}, 0, 0, K.small, K.ff);
    Up = Up + vu.deltaU;
    if (geomD[3] < 3) {
        if (geomD[0] == -1) Up.x = 0;
        if (geomD[1] == -1) Up.y = 0;
        if (geomD[2] == -1) Up.z = 0;
    }
    if (S) {
        // Mass lost to the carrier (gas, liquid, then the surface reaction's
        // carrier species) with its momentum (the new velocity: U0 is a
        // reference) and enthalpy, then the momentum and heat transfer.
        SourceEvents& ev = S->ev;
        Vec3 Ut{0, 0, 0};
        double hs = 0;
        auto add = [&](int gid, double dm) {
            const double h = dm * double(K.gas.sp[gid].Hs(scalar(pc), scalar(T0)));
            ev.gid[ev.n] = gid;
            ev.dm[ev.n] = dm;
            ev.dmhs[ev.n] = h;
            ev.hasHs[ev.n] = true;
            ++ev.n;
            Ut = Ut + scalar(dm) * Up;
            hs += h;
        };
        for (int i = 0; i < K.nG; ++i) {
            S->m[i] = double(np0) * dMassDV[i];
            add(K.gidG[i], S->m[i]);
        }
        for (int i = 0; i < K.nL; ++i) {
            S->m[K.nG + i] = double(np0) * dMassPC[i];
            add(K.gidL[i], S->m[K.nG + i]);
        }
        if (cs.surface != 0) {
            const int a = cs.O2 < cs.CO2 ? cs.O2 : cs.CO2, b = cs.O2 < cs.CO2 ? cs.CO2 : cs.O2;
            add(a, double(np0) * (a == cs.O2 ? -dmO2 : dmCO2));
            add(b, double(np0) * (b == cs.O2 ? -dmO2 : dmCO2));
        }
        Vec3 dUTrans = Vec3{} - vu.massEff * (vu.deltaU - vu.ancp * dt);
        if (geomD[3] < 3) {
            if (geomD[0] == -1) dUTrans.x = 0;
            if (geomD[1] == -1) dUTrans.y = 0;
            if (geomD[2] == -1) dUTrans.z = 0;
        }
        S->dU = np0 * dUTrans;
        S->U = Ut + S->dU;
        S->UCoeff = double(np0) * double(dt * vu.Sp);
        S->dhs = double(np0) * (dhsTrans + ht.dhsTrans);
        S->hs = hs + S->dhs;
        S->hsCoeff = double(np0) * ht.Sph;
        if (K.radiation) {
            const double ap = 0.25 * (pi * double(d) * double(d));
            const double T2 = T0 * T0, T4 = T2 * T2;
            ev.radA = dt * double(np0) * ap;
            ev.radT4 = dt * double(np0) * T4;
            ev.radAT4 = dt * double(np0) * ap * T4;
        }
    }
    return res;
}

// ReactingHeterogeneousParcel::calc: the heterogeneous reaction
// (MUCSheterogeneousRate) of a pure solid parcel, the solid mass and
// diameter (or density) update, heat transfer, the solids' heat capacity,
// then the velocity. A parcel below minParcelMass vanishes without
// sources.
VELA_HD inline ReactingStepResult heterogeneousStep(const ReactingKernel& K, label cell, scalar dt, scalar rhoc0,
                                                    const Vec3& Uc, scalar muc, scalar np0, scalar& d, scalar& rhoP,
                                                    scalar& T, scalar& Cp, scalar* Y, Vec3& Up, int dragModel,
                                                    scalar ac, bool grav, const Vec3& g, int integ, ReactingSources* S,
                                                    const int* geomD, label canCombust) {
    const double pi = 3.14159265358979323846;
    ReactingStepResult res{true, 0};
    if (S) {
        for (int k = 0; k < kMaxSrcM; ++k) S->m[k] = 0;
        S->U = Vec3{0, 0, 0};
        S->UCoeff = 0;
        S->hs = 0;
        S->hsCoeff = 0;
        S->exact = true;
        S->ev.n = 0;
        S->ev.withU = true;
        S->ev.absorbed = false;
        S->ev.radA = S->ev.radT4 = S->ev.radAT4 = 0;
        S->dU = Vec3{0, 0, 0};
        S->dhs = 0;
    }
    const HeterogeneousSettings& hs = K.het;
    double Tc = K.corrected ? K.TcCorr : double(K.Tc[cell]);
    if (Tc < K.TMin) Tc = K.TMin;
    const double Cpc = K.corrected ? K.CpcCorr : double(K.Cpc[cell]);
    double pc = K.pc[cell];
    if (pc < K.pMin) pc = K.pMin;
    const double rhoc = rhoc0;
    const double d0 = d, T0 = T;
    const double mass0 = double(rhoP) * (pi / 6.0 * (d0 * d0 * d0));
    const SurfaceValues sv = surfaceValues(T0, Tc, rhoc, muc, K.kappac[cell], Cpc, K.TMin);
    double Res = parcelRe(scalar(sv.rhos), Up, Uc, scalar(d0), scalar(sv.mus));
    scalar* YS = Y + K.offS;
    scalar* F = Y + K.offF;
    double Sh = 0, dhsTrans = 0;
    double dMassSolid[kMaxSolids] = {};
    double dmO2 = 0;
    if (hs.model != 0 && canCombust == 1) {
        double hReaction = 0;
        const double fComb = double(YS[hs.fuel]);
        const double Cb = fComb < kThermoSmall ? 0.0 : double(K.gas.Y[hs.O2][cell]) * rhoc / hs.WO2;
        if (!(fComb < kThermoSmall) && !(Cb < kThermoSmall)) {
            const double WFuel = K.sol[hs.fuel].W, WProd = K.sol[hs.prod].W;
            const double k = hs.A * std::exp(-hs.Ea / (K.pcs.RR * T0));
            const double Deff = hs.D12 * hs.epsilon / hs.gamma;
            const double Sc = (sv.mus / sv.rhos) / (hs.D12 + kThermoRootVSmall);
            const double alpha = (2.0 + 0.6 * std::sqrt(Res) * std::cbrt(Sc)) * hs.D12 / (d0 + kThermoRootVSmall);
            const double r = d0 / 2;
            const double f = F[hs.fuel];
            const double rhof = K.sol[hs.fuel].rho;
            const double deltaRho0 = (hs.nuOx / hs.nuFuel) * rhof / WFuel;
            const double c1f = std::cbrt(1 - f);
            const double dfdt = hs.Aeff * (Cb / deltaRho0) /
                                ((r / 3 / alpha + (r * r) * (1 / c1f - 1) / 3 / Deff) -
                                 (1 / (c1f * c1f)) * r / k / hs.sigma / hs.E / 3);
            F[hs.fuel] = scalar(double(F[hs.fuel]) + dfdt * dt);
            const double ri = r * c1f;
            const double dridt = -dfdt * (((r * r) * r) / 3) / (ri * ri);
            const double q02 = deltaRho0 * 4 * pi * (ri * ri) * dridt;
            const double dOmega = q02 * dt;
            const double Hc = K.sol[hs.prod].Hf - K.sol[hs.fuel].Hf;
            const double sFuel = hs.nuFuel / hs.nuOx;
            const double sProd = hs.nuProd / hs.nuOx;
            dmO2 += dOmega * hs.WO2;
            dMassSolid[hs.fuel] -= dOmega * WFuel * sFuel;
            dMassSolid[hs.prod] += dOmega * WProd * sProd;
            hReaction = -dOmega * WFuel * sFuel * Hc;
        }
        double sS = 0;
        for (int i = 0; i < K.nS; ++i) sS += dMassSolid[i];
        res.surfaceMass = double(np0) * sS;
        double xsi = T0 / K.TMax;
        if (xsi > 1.0) xsi = 1.0;
        const double coeff = (1.0 - xsi * xsi) * hs.hRetentionCoeff;
        Sh += coeff * hReaction / dt;
        dhsTrans += (1.0 - coeff) * hReaction;
    }
    double sSol = 0;
    for (int i = 0; i < K.nS; ++i) sSol += dMassSolid[i];
    const double mass1 = mass0 - sSol;
    if (double(np0) * mass1 < K.minParcelMass) {
        res.keep = false;
        return res;
    }
    if (mass1 > kThermoRootVSmall)
        for (int i = 0; i < K.nS; ++i) YS[i] = scalar((double(YS[i]) * mass0 - dMassSolid[i]) / mass1);
    if (K.constantVolume)
        rhoP = scalar(mass1 / (pi / 6.0 * (double(d) * double(d) * double(d))));
    else
        d = scalar(std::cbrt(mass1 / double(rhoP) * 6.0 / pi));
    Res = parcelRe(scalar(sv.rhos), Up, Uc, d, scalar(sv.mus));
    const double htc = K.heatTransfer ? htcRanzMarshall(double(d), Res, sv.Pr, sv.kappas, 0.0, K.bird, K.rm) : 0.0;
    const double Gc = K.radiation ? double(K.G[cell]) : 0.0;
    const HeatTransferResult ht = heatTransfer(T0, double(Cp), double(d), double(rhoP), Tc, dt, htc, Sh, K.TMin, K.TMax,
                                               K.integT, K.heatTransfer, K.radiation, K.epsilon0, Gc, K.sigma, K.small);
    T = scalar(ht.T);
    {
        double csd = 0;
        for (int i = 0; i < K.nS; ++i) csd += double(YS[i]) * K.sol[i].Cp;
        Cp = scalar(csd);
    }
    const VelocityUpdate vu = calcVelocity(Up, Uc, scalar(mass1), d, rhoP, scalar(rhoc), scalar(sv.mus), scalar(Res),
                                           dt, dragModel, ac, grav, g, integ, false, 0, Vec3{}, 0, 0, K.small, K.ff);
    Up = Up + vu.deltaU;
    if (geomD[3] < 3) {
        if (geomD[0] == -1) Up.x = 0;
        if (geomD[1] == -1) Up.y = 0;
        if (geomD[2] == -1) Up.z = 0;
    }
    if (S) {
        // The carrier's O2 (with the new velocity, U0 being a reference,
        // and its enthalpy at T0), then the momentum and heat transfer.
        SourceEvents& ev = S->ev;
        Vec3 Ut{0, 0, 0};
        double hsum = 0;
        if (hs.model != 0) {
            const double dm = double(np0) * dmO2;
            const double h = dm * double(K.gas.sp[hs.O2].Hs(scalar(pc), scalar(T0)));
            ev.gid[0] = hs.O2;
            ev.dm[0] = dm;
            ev.dmhs[0] = h;
            ev.hasHs[0] = true;
            ev.n = 1;
            Ut = scalar(dm) * Up;
            hsum = h;
        }
        Vec3 dUTrans = Vec3{} - vu.massEff * (vu.deltaU - vu.ancp * dt);
        if (geomD[3] < 3) {
            if (geomD[0] == -1) dUTrans.x = 0;
            if (geomD[1] == -1) dUTrans.y = 0;
            if (geomD[2] == -1) dUTrans.z = 0;
        }
        S->dU = np0 * dUTrans;
        S->U = Ut + S->dU;
        S->UCoeff = double(np0) * double(dt * vu.Sp);
        S->dhs = double(np0) * (dhsTrans + ht.dhsTrans);
        S->hs = hsum + S->dhs;
        S->hsCoeff = double(np0) * ht.Sph;
        if (K.radiation) {
            const double ap = 0.25 * (pi * double(d) * double(d));
            const double T2 = T0 * T0, T4 = T2 * T2;
            ev.radA = dt * double(np0) * ap;
            ev.radT4 = dt * double(np0) * T4;
            ev.radAT4 = dt * double(np0) * ap * T4;
        }
    }
    return res;
}

// ThermoParcel::calc: heat transfer (with cloud radiation) at constant Cp,
// then the velocity.
VELA_HD inline ReactingStepResult thermoStep(const ReactingKernel& K, label cell, scalar dt, scalar rhoc,
                                             const Vec3& Uc, scalar muc, scalar np0, scalar d, scalar rhoP, scalar& T,
                                             scalar& Cp, Vec3& Up, int dragModel, scalar ac, bool grav, const Vec3& g,
                                             int integ, ReactingSources* S, const int* geomD) {
    const double pi = 3.14159265358979323846;
    ReactingStepResult res{true, 0};
    double Tc = K.corrected ? K.TcCorr : double(K.Tc[cell]);
    if (Tc < K.TMin) Tc = K.TMin;
    const double Cpc = double(K.Cpc[cell]);
    const double T0 = T;
    const double mass0 = double(rhoP) * (pi / 6.0 * (double(d) * d * d));
    const SurfaceValues sv = surfaceValues(T0, Tc, rhoc, muc, K.kappac[cell], Cpc, K.TMin);
    const double Re = parcelRe(scalar(sv.rhos), Up, Uc, d, scalar(sv.mus));
    const double htc = K.heatTransfer ? htcRanzMarshall(double(d), Re, sv.Pr, sv.kappas, 0.0, K.bird, K.rm) : 0.0;
    const double Gc = K.radiation ? double(K.G[cell]) : 0.0;
    const HeatTransferResult ht =
        heatTransfer(T0, double(Cp), double(d), double(rhoP), Tc, dt, htc, 0.0, K.TMin, K.TMax, K.integT,
                     K.heatTransfer, K.radiation, K.epsilon0, Gc, K.sigma, K.small);
    T = scalar(ht.T);
    if (K.thermoCp13 >= 0) Cp = scalar(K.thermoCp13);
    if (K.thermoLiqN > 0) {
        double pc = K.pc[cell];
        if (pc < K.pMin) pc = K.pMin;
        double X[thermo::kMaxLiquids] = {};
        K.liq->X(K.thermoLiqY, X);
        Cp = scalar(K.liq->Cp(pc, T0, X));
    }
    const VelocityUpdate vu = calcVelocity(Up, Uc, scalar(mass0), d, rhoP, rhoc, scalar(sv.mus), scalar(Re), dt,
                                           dragModel, ac, grav, g, integ, false, 0, Vec3{}, 0, 0, K.small, K.ff);
    Up = Up + vu.deltaU;
    if (geomD[3] < 3) {
        if (geomD[0] == -1) Up.x = 0;
        if (geomD[1] == -1) Up.y = 0;
        if (geomD[2] == -1) Up.z = 0;
    }
    if (S) {
        for (int k = 0; k < kMaxSrcM; ++k) S->m[k] = 0;
        S->exact = true;
        S->ev.n = 0;
        S->ev.withU = true;
        S->ev.absorbed = false;
        Vec3 dUTrans = Vec3{} - vu.massEff * (vu.deltaU - vu.ancp * dt);
        if (geomD[3] < 3) {
            if (geomD[0] == -1) dUTrans.x = 0;
            if (geomD[1] == -1) dUTrans.y = 0;
            if (geomD[2] == -1) dUTrans.z = 0;
        }
        S->dU = np0 * dUTrans;
        S->U = S->dU;
        S->UCoeff = double(np0) * double(dt * vu.Sp);
        S->dhs = double(np0) * ht.dhsTrans;
        S->hs = S->dhs;
        S->hsCoeff = double(np0) * ht.Sph;
        S->ev.radA = S->ev.radT4 = S->ev.radAT4 = 0;
        if (K.radiation) {
            const double ap = 0.25 * (pi * double(d) * double(d));
            const double T2 = T0 * T0, T4 = T2 * T2;
            S->ev.radA = dt * double(np0) * ap;
            S->ev.radT4 = dt * double(np0) * T4;
            S->ev.radAT4 = dt * double(np0) * ap * T4;
        }
    }
    return res;
}

// TimeFunction::integrate on the device (linearInterpolationWeights::
// integrationWeights, each weight summed in the same order); bad when the
// interval leaves the table.
VELA_HD inline double tableIntegrate(const double* x, const double* y, int n, double t1, double t2, bool& bad) {
    int i1 = -1, i2 = -1;
    for (int k = 0; k < n; ++k) {
        if (x[k] <= t1) i1 = k;
        if (x[k] < t2) i2 = k;
    }
    if (i1 == -1 || i2 == n - 1) {
        bad = true;
        return 0;
    }
    const int m = i2 - i1 + 2;
    auto pairW = [&](int i, double t, double& a, double& b) {
        const double sv = (t - x[i]) / (x[i + 1] - x[i]);
        const double dd = x[i + 1] - t;
        a = dd * 0.5 * (1 - sv);
        b = dd * 0.5 * (1 + sv);
    };
    double a1, b1, a2, b2;
    pairW(i1, t1, a1, b1);
    pairW(i2, t2, a2, b2);
    double sum = 0;
    for (int k = 0; k < m; ++k) {
        double w = 0.0;
        int i = i1 + k - 1;
        if (i >= i1 + 1 && i <= i2) w += 0.5 * (x[i + 1] - x[i]);
        i = i1 + k;
        if (i >= i1 + 1 && i <= i2) w += 0.5 * (x[i + 1] - x[i]);
        if (k == 0) w += a1;
        if (k == 1) w += b1;
        if (k == i2 - i1) w += -a2;
        if (k == i2 - i1 + 1) w += -b2;
        if (k == 0)
            sum = w * y[i1];
        else
            sum += w * y[i1 + k];
    }
    return sum;
}

// InjectionModelList::volumeToInject: the cone nozzles' flow-rate profile
// integrals (0 outside [0, duration) of each).
VELA_HD inline double volumeToInject(const ReactingKernel& K, double t0, double t1, bool& bad) {
    double vol = 0.0;
    for (int j = 0; j < K.nInj; ++j) {
        double v = 0.0;
        if (t0 >= 0.0 && t0 < K.injDur[j])
            v = K.injTable[j] ? tableIntegrate(K.injX + K.injOff[j], K.injY + K.injOff[j], K.injN[j], t0, t1, bad)
                              : K.injC[j] * (t1 - t0);
        vol += v;
    }
    return vol;
}

// SprayParcel::calcAtomization for a liquid-core parcel: BlobsSheet (the
// core ends past the breakup length) or LISA (sheet thickness, wave growth,
// the ligament and drop sizes, the drop drawn at the breakup length).
VELA_HD inline void atomize(const ReactingKernel& K, scalar dt, scalar& d, scalar* sp, double rho, double mu,
                            double sigma, double rhoAv, const Vec3& Up, const Vec3& pos, double age, double pc,
                            double T, const double* X, CloudRandom* rnd, bool& bad) {
    const double pi = 3.14159265358979323846;
    const double Urel = std::sqrt(double(dotOF(Up, Up)));
    const double dx = double(pos.x) - double(sp[spPos0x]), dy = double(pos.y) - double(sp[spPos0y]),
                 dz = double(pos.z) - double(sp[spPos0z]);
    const double pWalk = std::sqrt((dx * dx + dy * dy) + dz * dz);
    double dd = d;
    double liquidCore = sp[spLiquidCore], tc = sp[spTc];
    if (K.atomization == 1) {
        const double a = rhoAv * Urel;
        const double lBU = K.BSB * std::sqrt(rho * sigma * dd * std::cos(K.BSangle * pi / 360.0) / (a * a));
        if (pWalk > lBU) liquidCore = 0.0;
        sp[spLiquidCore] = scalar(liquidCore);
        return;
    }
    // LISA
    const double t0 = (K.curTime - age) - K.soi > 0.0 ? (K.curTime - age) - K.soi : 0.0;
    const double te = K.tEnd - K.soi;
    const double t1 = t0 + double(dt) < te ? t0 + double(dt) : te;
    const double volFlowRate = volumeToInject(K, t0, t1, bad) / double(dt);
    // chi: flash boiling.
    double chi = 0.0;
    {
        const thermo::LiquidMixtureView& liq = *K.liq;
        const double pAmb = K.pAmbient;
        const double pv = liq.pv(pc, T, X);
        for (int i = 0; i < liq.n; ++i) {
            if (pv >= 0.999 * pAmb) {
                const thermo::LiquidProperties& L = liq.p[i];
                const double TBoil = L.pvInvert(pc);
                const double hl = L.hlL(pAmb, TBoil);
                const double iTp = L.hL(pAmb, T) - pAmb / L.rhoL(pAmb, T);
                const double iTb = L.hL(pAmb, TBoil) - pAmb / L.rhoL(pAmb, TBoil);
                chi += X[i] * (iTp - iTb) / hl;
            }
        }
        chi = chi > 0.0 ? chi : 0.0;
        chi = chi < 1.0 ? chi : 1.0;
    }
    if (volFlowRate < 1e-15) return;  // SMALL
    double tau = 0.0, dL = 0.0, k = 0.0;
    tc += double(dt);
    const double We = 0.5 * rhoAv * (Urel * Urel) * dd / sigma;
    const double nu = mu / rho;
    const double Q = rhoAv / rho;
    const double traveledTime = pWalk / Urel;
    const double h = dx * K.LISADir[0] + dy * K.LISADir[1] + dz * K.LISADir[2];
    const double delta = std::sqrt(pWalk * pWalk - h * h);
    const double hSheet = volFlowRate / (pi * delta * Urel);
    dd = dd < hSheet ? dd : hSheet;
    const double U2 = Urel * Urel, nu2 = nu * nu;
    if (We > 27.0 / 16.0) {
        double kPos = 0.0;
        double kNeg = Q * U2 * rho / sigma;
        double derivPos = std::sqrt(Q * U2);
        auto deriv = [&](double kk) {
            const double k2 = kk * kk, k3 = kk * k2, k4 = k2 * k2;
            return (8.0 * nu2 * k3 + Q * U2 * kk - 3.0 * sigma / 2.0 / rho * k2) /
                       std::sqrt(4.0 * nu2 * k4 + Q * U2 * k2 - sigma * k3 / rho) -
                   4.0 * nu * kk;
        };
        double derivNeg = deriv(kNeg);
        double kOld = 0.0;
        for (int i = 0; i < 40; i++) {
            k = kPos - (derivPos / ((derivNeg - derivPos) / (kNeg - kPos)));
            const double derivk = deriv(k);
            if (derivk > 0) {
                derivPos = derivk;
                kPos = k;
            } else {
                derivNeg = derivk;
                kNeg = k;
            }
            const double dk = k - kOld;
            if ((dk < 0 ? -dk : dk) / k < 1e-4) break;
            kOld = k;
        }
        const double k2 = k * k, k3 = k * k2, k4 = k2 * k2;
        const double omegaS = -2.0 * nu * k2 + std::sqrt(4.0 * nu2 * k4 + Q * U2 * k2 - sigma * k3 / rho);
        tau = K.LISAcTau / omegaS;
        dL = std::sqrt(8.0 * dd / k);
    } else {
        k = rhoAv * U2 / (2.0 * sigma);
        const double J = 0.5 * traveledTime * hSheet;
        const double U4 = U2 * U2;
        tau = std::pow(3.0 * K.LISAcTau, 2.0 / 3.0) * std::cbrt(J * sigma / ((Q * Q) * U4 * rho));
        dL = std::sqrt(4.0 * dd / k);
    }
    const double kL = 1.0 / (dL * std::sqrt(0.5 + 1.5 * mu / std::sqrt(rho * sigma * dL)));
    double dD = std::cbrt(3.0 * pi * (dL * dL) / kL);
    const double pRatio = K.pAmbient / 1.0e+5;
    dD = dD * std::pow(pRatio, K.LISAExp);
    dD = dD * (1.0 - chi * std::pow(pRatio, -0.135));
    const double lBU = K.LISACl * (Urel < 0 ? -Urel : Urel) * tau;
    if (pWalk > lBU) {
        double x = 0;
        if (K.LISASmd == 1) {
            double minValue = dd < dD / 10.0 ? dd : dD / 10.0;
            const double maxValue = dD;
            if (maxValue - minValue < 1e-15) minValue = dd / 10.0;
            const double range = maxValue - minValue;
            bool success = false;
            while (!success) {
                x = minValue + range * rnd->sample01();
                const double y = rnd->sample01();
                const double xx = std::pow(x / dD, 1.0);
                const double pr = xx * std::exp(-xx);
                if (y < pr) success = true;
            }
        } else {
            const double delta2 = dD / 1.;
            double minValue = dD / 10.0;
            const double maxValue = dD;
            if (maxValue - minValue < 1e-15) minValue = maxValue / 20.0;
            const double range = maxValue - minValue;
            const double nExp = 3;
            const double probFactorMin = std::exp(-std::pow(minValue / delta2, nExp));
            const double probFactorMax = std::exp(-std::pow(maxValue / delta2, nExp));
            const double probFactor = 1.0 / (probFactorMin - probFactorMax);
            const double yv = rnd->sample01();
            int kk = 0;
            bool success = false;
            while (!success && kk < 500) {
                const double xx = minValue + range * kk / 500;
                const double rrd = (probFactorMin - std::exp(-std::pow(xx / delta2, nExp))) * probFactor;
                if (rrd > yv) success = true;
                kk++;
            }
            x = minValue + range * (kk - 0.5) / 500.0;
        }
        liquidCore = 0.0;
        dd = x;
        tc = 0.0;
    }
    d = scalar(dd);
    sp[spLiquidCore] = scalar(liquidCore);
    sp[spTc] = scalar(tc);
}

// ReitzKHRT::update: Rayleigh-Taylor breakup once the RT waves have grown
// for tauRT, otherwise Kelvin-Helmholtz stripping towards the stable
// diameter; the stripped mass (ms) becomes a child parcel of diameter dc
// once it exceeds msLimit average parcel masses and the cubic for the
// parent diameter has a real root. Returns true with dChild and massChild
// (the total child mass) when a child is added.
VELA_HD inline bool khrtUpdate(const ReactingKernel& K, scalar dt, const Vec3& gv, scalar& d, scalar& np, scalar* sp,
                               double rho, double mu, double sigma, const Vec3& U, double rhoc, const Vec3& Urel,
                               double Urmag, double tMom, double& dChild, double& massChild) {
    const double pi = 3.14159265358979323846;
    const double VSMALL = 1e-300, GREAT = 1e15;
    bool addParcel = false;
    double dd = d;
    double nParticle = np;
    double tc = sp[spTc], ms = sp[spMs], KHindex = sp[spKHindex];
    const double d0 = sp[spD0];
    const double r = 0.5 * dd;
    const double d3 = dd * (dd * dd);
    const double d03 = d0 * (d0 * d0);
    const double rhopi6 = rho * pi / 6.0;
    double mass = nParticle * d3 * rhopi6;
    const double mass0 = nParticle * d03 * rhopi6;
    const double weGas = 0.5 * rhoc * (Urmag * Urmag) * dd / sigma;
    const double weLiquid = 0.5 * rho * (Urmag * Urmag) * dd / sigma;
    const double reLiquid = rho * Urmag * r / mu;
    const double ohnesorge = std::sqrt(weLiquid) / (reLiquid + VSMALL);
    const double taylor = ohnesorge * std::sqrt(weGas);
    const double ax = double(Urel.x) / tMom, ay = double(Urel.y) / tMom, az = double(Urel.z) / tMom;
    const double magU = std::sqrt(double(dotOF(U, U)));
    const double tx = double(U.x) / magU, ty = double(U.y) / magU, tz = double(U.z) / magU;
    const double gt = (double(gv.x) + ax) * tx + (double(gv.y) + ay) * ty + (double(gv.z) + az) * tz;
    const double omegaKH = (0.34 + 0.38 * std::pow(weGas, 1.5)) /
                           ((1.0 + ohnesorge) * (1.0 + 1.4 * std::pow(taylor, 0.6))) *
                           std::sqrt(sigma / (rho * (r * (r * r))));
    const double lambdaKH = 9.02 * r * (1.0 + 0.45 * std::sqrt(ohnesorge)) * (1.0 + 0.4 * std::pow(taylor, 0.7)) /
                            std::pow(1.0 + 0.865 * std::pow(weGas, 1.67), 0.6);
    const double tauKH = 3.726 * K.KHB1 * r / (omegaKH * lambdaKH);
    const double dc = 2.0 * K.KHB0 * lambdaKH;
    double helpVariable = gt * (rho - rhoc);
    helpVariable = helpVariable < 0 ? -helpVariable : helpVariable;
    const double omegaRT = std::sqrt(2.0 * std::pow(helpVariable, 1.5) / (3.0 * std::sqrt(3.0 * sigma) * (rhoc + rho)));
    const double KRT = std::sqrt(helpVariable / (3.0 * sigma + VSMALL));
    const double lambdaRT = 2.0 * pi * K.KHCRT / (KRT + VSMALL);
    if ((tc > 0) || (lambdaRT < dd)) tc += double(dt);
    const double tauRT = K.KHCtau / (omegaRT + VSMALL);
    if ((tc > tauRT) && (lambdaRT < dd)) {
        tc = -GREAT;
        const double nDrops = dd / lambdaRT;
        dd = std::cbrt(d3 / nDrops);
    } else if (dc < dd) {
        if (weGas > K.KHWeberLimit) {
            const double fraction = double(dt) / tauKH;
            dd = (fraction * dc + dd) / (1.0 + fraction);
            const double q = dd / d0;
            const double ms0 = mass0 * (1.0 - q * (q * q));
            ms += ms0;
            if (ms / K.avgParcelMass > K.KHmsLimit) {
                const double ae3 = 1.0, be3 = -dc, ce3 = 0.0;
                const double de3 = dd * dd * (dc - dd);
                const double b3 = be3 / (3.0 * ae3);
                const double qe3 = b3 * (b3 * b3) - be3 * ce3 / (6.0 * ae3 * ae3) + de3 / (2.0 * ae3);
                const double pe3 = (3.0 * ae3 * ce3 - be3 * be3) / (9.0 * ae3 * ae3);
                double D3 = qe3 * qe3 + pe3 * pe3 * pe3;
                if (!(D3 < 0)) {
                    D3 = std::sqrt(D3);
                    const double ue3 = std::cbrt(-qe3 + D3);
                    const double ve3 = std::cbrt(-qe3 - D3);
                    const double dParenDrops = ue3 + ve3 - be3 / 3.;
                    const double mc = nParticle * (dd * (dd * dd) - dParenDrops * (dParenDrops * dParenDrops));
                    const double nChildDrops = mc / (dc * (dc * dc));
                    if (nChildDrops >= nParticle) {
                        addParcel = true;
                        dd = dParenDrops;
                        ms = 0.0;
                        dChild = dc;
                        massChild = mc * rhopi6;
                        mass -= massChild;
                    }
                }
            }
        }
    } else if (KHindex < 0.5) {
        const double l2 = 2.0 * pi * Urmag / omegaKH;
        const double lengthScale = lambdaKH < l2 ? lambdaKH : l2;
        dd = std::cbrt(1.5 * dd * dd * lengthScale);
        ms = 0.0;
        KHindex = 1.0;
    }
    const double massDrop = dd * (dd * dd) * rhopi6;
    nParticle = mass / massDrop;
    d = scalar(dd);
    np = scalar(nParticle);
    sp[spTc] = scalar(tc);
    sp[spMs] = scalar(ms);
    sp[spKHindex] = scalar(KHindex);
    return addParcel;
}

// SHF::update (Schmehl): after the deformation time Cinit tChar plus the
// regime's breakup time the drop breaks; bag and multimode breakup draw
// the new size, shear breakup shrinks the drop to the critical size and
// sheds corePerc of the mass as a child parcel of a drawn size. The draws
// are rejection samples of x exp(-((x - mu)/sigma)^2/2) on [0, cDmax].
VELA_HD inline bool shfUpdate(const ReactingKernel& K, scalar dt, scalar& d, scalar& np, scalar* sp, double rho,
                              double mu, double sigma, double rhoc, double Urmag, CloudRandom* rnd, double& dChild,
                              double& massChild) {
    const double pi = 3.14159265358979323846, twoPi = 2.0 * pi;
    const double VSMALL = 1e-300;
    const double* c = K.SHF;
    const double weCorrCoeff = c[0], weBuCrit = c[1], weBuBag = c[2], weBuMM = c[3];
    const double ohnCoeffCrit = c[4], ohnCoeffBag = c[5], ohnCoeffMM = c[6];
    const double ohnExpCrit = c[7], ohnExpBag = c[8], ohnExpMM = c[9];
    const double cInit = c[10], c1 = c[11], c2 = c[12], c3 = c[13], cExp1 = c[14], cExp2 = c[15], cExp3 = c[16];
    const double weConst = c[17], weCrit1 = c[18], weCrit2 = c[19];
    const double coeffD = c[20], onExpD = c[21], weExpD = c[22], muD = c[23], sigmaD = c[24], d32Coeff = c[25];
    const double cDmaxBM = c[26], cDmaxS = c[27], corePerc = c[28];
    bool addChild = false;
    double dd = d;
    double nParticle = np;
    double tc = sp[spTc];
    const double d03 = dd * (dd * dd);
    const double rhopi6 = rho * pi / 6.0;
    const double mass0 = nParticle * rhopi6 * d03;
    double mass = mass0;
    const double weGas = 0.5 * rhoc * (Urmag * Urmag) * dd / sigma;
    const double weLiquid = 0.5 * rho * (Urmag * Urmag) * dd / sigma;
    const double reLiquid = 0.5 * Urmag * dd / mu;
    const double ohnesorge = std::sqrt(weLiquid) / (reLiquid + VSMALL);
    const double weGasCorr = weGas / (1.0 + weCorrCoeff * ohnesorge);
    const double tChar = dd / Urmag * std::sqrt(rho / rhoc);
    const double tFirst = cInit * tChar;
    double tCharSecond = 0;
    tc += double(dt);
    if (weGas > weConst) {
        if (weGas < weCrit1)
            tCharSecond = c1 * std::pow(weGas - weConst, cExp1);
        else if (weGas >= weCrit1 && weGas <= weCrit2)
            tCharSecond = c2 * std::pow(weGas - weConst, cExp2);
        else
            tCharSecond = c3 * std::pow(weGas - weConst, cExp3);
    }
    const double weC = weBuCrit * (1.0 + ohnCoeffCrit * std::pow(ohnesorge, ohnExpCrit));
    const double weB = weBuBag * (1.0 + ohnCoeffBag * std::pow(ohnesorge, ohnExpBag));
    const double weMM = weBuMM * (1.0 + ohnCoeffMM * std::pow(ohnesorge, ohnExpMM));
    const bool bag = weGas > weC && weGas < weB;
    const bool multimode = weGas >= weB && weGas <= weMM;
    const bool shear = weGas > weMM;
    const double tSecond = tCharSecond * tChar;
    const double tBreakUP = tFirst + tSecond;
    if (tc > tBreakUP) {
        const double d32 = coeffD * dd * std::pow(ohnesorge, onExpD) * std::pow(weGasCorr, weExpD);
        // One rejection sample (x on [0, cDmax], y on [0, 1]); size x^2 d05.
        auto draw = [&](double cDmax, double d05) {
            for (;;) {
                const double x = cDmax * rnd->sample01();
                const double dGuess = (x * x) * d05;
                const double yGuess = rnd->sample01();
                const double q = (x - muD) / sigmaD;
                const double p = x / (2.0 * std::sqrt(twoPi) * sigmaD) * std::exp(-0.5 * (q * q));
                if (yGuess < p) return dGuess;
            }
        };
        if (bag || multimode) {
            dd = draw(cDmaxBM, d32Coeff * d32);
            tc = 0.0;
        }
        if (shear) {
            const double dC = weConst * sigma / (rhoc * (Urmag * Urmag));
            const double d32Red = 4.0 * (d32 * dC) / (5.0 * dC - d32);
            dChild = draw(cDmaxS, d32Coeff * d32Red);
            dd = dC;
            massChild = corePerc * mass0;
            mass -= massChild;
            addChild = true;
            tc = 0.0;
        }
        nParticle = mass / (rhopi6 * (dd * (dd * dd)));
    }
    d = scalar(dd);
    np = scalar(nParticle);
    sp[spTc] = scalar(tc);
    return addChild;
}

// ETAB::update (the enhanced TAB model): with the distortion past 1 the
// drop shrinks to exp(-Kbr dtbu) r, Kbr = k1 omega (AWe We^4 + 1) up to
// WeTransition and k2 omega sqrt(We) above; nParticle keeps nParticle d^3.
VELA_HD inline void etabUpdate(const ReactingKernel& K, scalar dt, scalar& d, scalar& np, scalar* sp, double rho,
                               double mu, double sigma, double rhoc, double Urmag) {
    const double twoPi = 2.0 * 3.14159265358979323846;
    const double r = 0.5 * double(d), r2 = r * r, r3 = r * r2;
    const double dd = d;
    const double semiMass = double(np) * (dd * (dd * dd));
    const double rtd = 0.5 * K.TABCmu * mu / (rho * r2);
    const double omega2 = K.TABComega * sigma / (rho * r3) - rtd * rtd;
    double y = sp[spY], yDot = sp[spYDot];
    double dNew = dd;
    if (omega2 > 0) {
        const double omega = std::sqrt(omega2);
        const double romega = 1.0 / omega;
        const double We = rhoc * (Urmag * Urmag) * r / sigma;
        const double Wetmp = We / K.TABtwoWeCrit;
        const double y1 = y - Wetmp, y2 = yDot * romega;
        const double a = std::sqrt(y1 * y1 + y2 * y2);
        if (a + Wetmp > 1.0) {
            double phic = y1 / a;
            phic = phic < 1 ? phic : 1;
            phic = phic > -1 ? phic : -1;
            const double phit = std::acos(phic);
            double phi = phit;
            const double quad = -y2 / a;
            if (quad < 0) phi = twoPi - phit;
            double tb = 0;
            if ((y < 0 ? -y : y) < 1.0) {
                double theta = std::acos((1.0 - Wetmp) / a);
                if (theta < phi) {
                    if (twoPi - theta >= phi) theta = -theta;
                    theta += twoPi;
                }
                tb = (theta - phi) * romega;
                if (double(dt) > tb) {
                    y = 1.0;
                    yDot = -a * omega * std::sin(omega * tb + phi);
                }
            }
            if (double(dt) > tb) {
                const double We2 = We * We;
                double sqrtWe = K.ETABAWe * (We2 * We2) + 1.0;
                double Kbr = K.ETABk1 * omega * sqrtWe;
                if (We > K.ETABWeTransition) {
                    sqrtWe = std::sqrt(We);
                    Kbr = K.ETABk2 * omega * sqrtWe;
                }
                const double rWetmp = 1.0 / Wetmp;
                double cosdtbu = 1.0 - rWetmp;
                cosdtbu = cosdtbu < 1.0 ? cosdtbu : 1.0;
                cosdtbu = cosdtbu > -1.0 ? cosdtbu : -1.0;
                const double dtbu = romega * std::acos(cosdtbu);
                const double decay = std::exp(-Kbr * dtbu);
                const double rNew = decay * r;
                if (rNew < r) {
                    dNew = 2.0 * rNew;
                    y = 0.0;
                    yDot = 0.0;
                }
            }
        }
    } else {
        y = 0;
        yDot = 0;
    }
    d = scalar(dNew);
    sp[spY] = scalar(y);
    sp[spYDot] = scalar(yDot);
    const double dn = d;
    np = scalar(semiMass / (dn * (dn * dn)));
}

// PilchErdman::update: above the critical Weber number 12 (1 + 1.077
// Oh^1.6) the drop relaxes implicitly towards the stable diameter over the
// breakup time of its regime; nParticle keeps nParticle d^3 (unchanged
// when the drop is already stable).
VELA_HD inline void pilchErdmanUpdate(const ReactingKernel& K, scalar dt, scalar& d, scalar& np, double rho, double mu,
                                      double sigma, double rhoc, double Urmag) {
    const double dd = d;
    const double We = rhoc * (Urmag * Urmag) * dd / sigma;
    const double Oh = mu / std::sqrt(rho * dd * sigma);
    const double Wec = 12.0 * (1.0 + 1.077 * std::pow(Oh, 1.6));
    if (!(We > Wec)) return;
    double taubBar = 5.5;
    if (We < 2670) {
        if (We > 351)
            taubBar = 0.766 * std::pow(We - 12.0, 0.25);
        else if (We > 45)
            taubBar = 14.1 * std::pow(We - 12.0, 0.25);
        else if (We > 18)
            taubBar = 2.45 * std::pow(We - 12.0, 0.25);
        else if (We > 12)
            taubBar = 6.0 * std::pow(We - 12.0, -0.25);
        else
            taubBar = 1e15;  // GREAT
    }
    const double rho12 = std::sqrt(rhoc / rho);
    const double Vd = Urmag * rho12 * (K.PEB1 * taubBar + K.PEB2 * (taubBar * taubBar));
    double Vd1 = (1.0 - Vd / Urmag) * (1.0 - Vd / Urmag);
    Vd1 = Vd1 > 1e-15 ? Vd1 : 1e-15;  // SMALL
    const double dStable = Wec * sigma / (Vd1 * rhoc * (Urmag * Urmag));
    if (dd < dStable) return;
    const double semiMass = double(np) * (dd * (dd * dd));
    const double taub = taubBar * dd / (Urmag * rho12);
    const double frac = double(dt) / taub;
    const double dn = (dd + frac * dStable) / (1.0 + frac);
    d = scalar(dn);
    const double dq = d;
    np = scalar(semiMass / (dq * (dq * dq)));
}

// TAB::update: breakup when the distortion reaches 1 within the step; the
// new radius from the SMD method (method1: the inverse Rosin-Rammler table
// of the constructor; method2: an exponential distribution between
// min(d/2, 0.04 rs) and 4 rs, with v1912's range kept from before the
// small-range fallback), one random number per breakup; nParticle keeps
// nParticle d^3.
VELA_HD inline void tabUpdate(const ReactingKernel& K, scalar dt, scalar& d, scalar& np, scalar* sp, double rho,
                              double mu, double sigma, double rhoc, double Urmag, CloudRandom* rnd) {
    const double twoPi = 2.0 * 3.14159265358979323846;
    const double r = 0.5 * double(d), r2 = r * r, r3 = r * r2;
    const double dd = d;
    const double semiMass = double(np) * (dd * (dd * dd));
    const double rtd = 0.5 * K.TABCmu * mu / (rho * r2);
    const double omega2 = K.TABComega * sigma / (rho * r3) - rtd * rtd;
    double y = sp[spY], yDot = sp[spYDot];
    double dNew = dd;
    if (omega2 > 0) {
        const double omega = std::sqrt(omega2);
        const double We = rhoc * (Urmag * Urmag) * r / sigma;
        const double Wetmp = We / K.TABtwoWeCrit;
        const double y1 = y - Wetmp, y2 = yDot / omega;
        const double a = std::sqrt(y1 * y1 + y2 * y2);
        if (a + Wetmp > 1.0) {
            double phic = y1 / a;
            phic = phic < 1 ? phic : 1;
            phic = phic > -1 ? phic : -1;
            const double phit = std::acos(phic);
            double phi = phit;
            const double quad = -y2 / a;
            if (quad < 0) phi = twoPi - phit;
            double tb = 0;
            if ((y < 0 ? -y : y) < 1.0) {
                double coste = 1.0;
                if ((Wetmp - a < -1) && (yDot < 0)) coste = -1.0;
                double theta = std::acos((coste - Wetmp) / a);
                if (theta < phi) {
                    if (twoPi - theta >= phi) theta = -theta;
                    theta += twoPi;
                }
                tb = (theta - phi) / omega;
                if (double(dt) > tb) {
                    y = 1.0;
                    yDot = -a * omega * std::sin(omega * tb + phi);
                }
            }
            if (double(dt) > tb) {
                const double rs = r / (1.0 + (4.0 / 3.0) * (y * y) + rho * r3 / (8 * sigma) * (yDot * yDot));
                int n = 0;
                double rNew = 0.0;
                if (K.smdMethod == 1) {
                    const double xx0 = 12.0;
                    const double rrd100 =
                        1.0 / (1.0 - std::exp(-xx0) * (1.0 + xx0 + (xx0 * xx0) / 2.0 + (xx0 * (xx0 * xx0)) / 6.0));
                    bool found = false;
                    const double random = rnd->sample01();
                    while (!found && n < 99) {
                        const double xx = 0.12 * (n + 1);
                        const double rrd =
                            (1.0 - std::exp(-xx) * (1.0 + xx + (xx * xx) / 2.0 + (xx * (xx * xx)) / 6.0)) * rrd100;
                        if (rrd > random) found = true;
                        n++;
                    }
                    rNew = 0.04 * n * rs;
                } else {
                    const double delta = rs / 1.0;
                    double minValue = dd / 2.0 < 0.04 * rs ? dd / 2.0 : 0.04 * rs;
                    double maxValue = rs * 4.0;
                    const double range = maxValue - minValue;
                    if (maxValue - minValue < kThermoSmall) {
                        minValue = dd / 20.0;
                        maxValue = dd;
                    }
                    const double nExp = 3.5;
                    const double probFactorMin = std::exp(-std::pow(minValue / delta, nExp));
                    const double probFactorMax = std::exp(-std::pow(maxValue / delta, nExp));
                    const double probFactor = 1. / (probFactorMin - probFactorMax);
                    bool found = false;
                    const double random = rnd->sample01();
                    while (!found && n < 100) {
                        const double xx = minValue + range * n / 100;
                        const double rrd = (probFactorMin - std::exp(-std::pow(xx / delta, nExp))) * probFactor;
                        if (rrd > random) found = true;
                        n++;
                    }
                    rNew = minValue + range * (n - 0.5) / 100.0;
                }
                if (rNew < r) {
                    dNew = 2 * rNew;
                    y = 0;
                    yDot = 0;
                }
            }
        }
    } else {
        y = 0;
        yDot = 0;
    }
    d = scalar(dNew);
    sp[spY] = scalar(y);
    sp[spYDot] = scalar(yDot);
    const double dn = d;
    np = scalar(semiMass / (dn * (dn * dn)));
}

// SprayParcel::calc around ReactingParcel::calc: the liquids' properties
// at the cell pressure and the parcel temperature (and the maximum parcel
// temperature from the mixture's critical / boiling point), then after the
// reacting step the stripped mass, the new liquid properties, the diameter
// change of the density change, and the breakup model.
VELA_HD inline ReactingStepResult sprayStep(const ReactingKernel& K, label cell, scalar dt, scalar rhoc, const Vec3& Uc,
                                            scalar muc, scalar& np, scalar& d, scalar& rhoP, scalar& T, scalar& Cp,
                                            scalar* Y, scalar* sp, Vec3& Up, int dragModel, scalar ac, bool grav,
                                            const Vec3& g, int integ, ReactingSources* S, const int* geomD,
                                            CloudRandom* rnd, const Vec3& pos, double ageP, bool& bad) {
    const double pi = 3.14159265358979323846;
    const thermo::LiquidMixtureView& liq = *K.liq;
    // Liquid-core parcels feel no coupled forces (drag).
    const bool core = double(sp[spLiquidCore]) > 0.5;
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
    if (core) K2.ff.coupled = false;
    const ReactingStepResult res = reactingStep(K2, cell, dt, rhoc, Uc, muc, np, d, rhoP, T, Cp, Y, Up,
                                                core ? 0 : dragModel, ac, grav, g, integ, S, geomD);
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
    if (core) {
        // calcAtomization, then nParticle keeps the parcel's volume.
        const double d1 = d;
        if (K.atomization != 0) {
            double Tc = K.corrected ? K.TcCorr : double(K.Tc[cell]);
            if (Tc < K.TMin) Tc = K.TMin;
            const double Wc = double(rhoc) * K.pcs.RR * Tc / pc;
            const double R = K.pcs.RR / Wc;
            const double Tav = (2.0 * double(T) + Tc) / 3.0;
            const double rhoAv = pc / (R * Tav);
            atomize(K, dt, d, sp, rho1, double(sp[spMu]), sigma, rhoAv, Up, pos, ageP, pc, double(T), X, rnd, bad);
        }
        const double d2 = d;
        const double q = d1 / d2;
        np = scalar(double(np) * (q * (q * q)));
        return res;
    }
    if (K.breakup == 2 || K.breakup == 3) {
        // SprayParcel::solveTABEq (TAB: the distortion y and its rate).
        const double r = 0.5 * double(d), r2 = r * r, r3 = r * r2;
        const double rtd = 0.5 * K.TABCmu * double(sp[spMu]) / (rho1 * r2);
        const double omega2 = K.TABComega * sigma / (rho1 * r3) - rtd * rtd;
        if (omega2 > 0) {
            const double omega = std::sqrt(omega2);
            const Vec3 dU = Up - Uc;
            const double sg = sigma > kThermoRootVSmall ? sigma : kThermoRootVSmall;
            const double We = double(rhoc) * double(dotOF(dU, dU)) * r / sg / K.TABtwoWeCrit;
            const double y0 = double(sp[spY]) - We;
            const double yDot0 = double(sp[spYDot]) + y0 * rtd;
            const double c = std::cos(omega * double(dt)), s = std::sin(omega * double(dt));
            const double e = std::exp(-rtd * double(dt));
            const double yn = We + e * (y0 * c + (yDot0 / omega) * s);
            sp[spY] = scalar(yn);
            sp[spYDot] = scalar((We - double(scalar(yn))) * rtd + e * (yDot0 * c - omega * y0 * s));
        } else {
            sp[spY] = 0;
            sp[spYDot] = 0;
        }
    }
    if (K.breakup != 0) {
        // calcBreakup: the gas at the average temperature, the momentum
        // relaxation time of the (coupled and non-coupled) forces, then
        // the model's update.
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
        if (K.breakup == 2) {
            tabUpdate(K, dt, d, np, sp, rho1, double(sp[spMu]), sigma, rhoAv, Urmag, rnd);
            return res;
        }
        if (K.breakup == 3) {
            etabUpdate(K, dt, d, np, sp, rho1, double(sp[spMu]), sigma, rhoAv, Urmag);
            return res;
        }
        if (K.breakup == 4) {
            pilchErdmanUpdate(K, dt, d, np, rho1, double(sp[spMu]), sigma, rhoAv, Urmag);
            return res;
        }
        if (K.breakup == 5 || K.breakup == 6) {
            double dChild = 0, massChild = 0;
            const bool child = K.breakup == 5 ? khrtUpdate(K, dt, g, d, np, sp, rho1, double(sp[spMu]), sigma, Up,
                                                           rhoAv, Urel, Urmag, double(sp[spTMom]), dChild, massChild)
                                              : shfUpdate(K, dt, d, np, sp, rho1, double(sp[spMu]), sigma, rhoAv, Urmag,
                                                          rnd, dChild, massChild);
            if (child) {
                // The child parcel's momentum relaxation time (its own
                // diameter and mass, Re with the average gas density).
                const double ReC = rhoAv * Urmag * dChild / muAv;
                const double mC = rho1 * (pi / 6.0 * (dChild * dChild * dChild));
                double SpCc = 0;
                if (dragModel == 1)
                    SpCc = SpCc + mC * 0.75 * muAv * double(CdReSphere(scalar(ReC))) / (rho1 * (dChild * dChild));
                ReactingStepResult r2 = res;
                r2.child = true;
                r2.dChild = dChild;
                r2.massChild = massChild;
                r2.tMomChild = mC / (SpCc + 0);
                return r2;
            }
            return res;
        }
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
    h.UTurb.push_back(Vec3{0, 0, 0});
    h.tTurb.push_back(0);
    h.T.push_back(0);
    h.Cp.push_back(0);
    h.mass0.push_back(0);
    h.canCombust.push_back(0);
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
    if (field == "DUcDt") return (pressureGradient_ || virtualMass_) && interpDUcDt_ == 1;
    if (field == "curlUcDt") return lift_ && interpCurlUc_ == 1;
    if (field == "gradAlpha") return interface_ && interpGradAlpha_ == 1;
    return false;
}

void KinematicCloud::setParcelThermo(HostParcels& h, std::size_t k) const {
    // ThermoCloud: T0, Cp0; ReactingCloud: Y = YMixture0, mass0 = mass;
    // ReactingMultiphaseCloud: the phases' Y0.
    const ReactingSettings& r = reacting_;
    h.T[k] = static_cast<scalar>(r.T0);
    h.Cp[k] = static_cast<scalar>(r.Cp0);
    if (r.kind == CloudKind::thermo) return;  // ThermoCloud: T0, Cp0 only
    const std::size_t nY = static_cast<std::size_t>(h.nY);
    scalar* Y = h.Y.data() + k * nY;
    if (r.kind == CloudKind::reacting) {
        for (std::size_t i = 0; i < r.phases[0].Y0.size(); ++i) Y[i] = static_cast<scalar>(r.phases[0].Y0[i]);
    } else {
        // Heterogeneous: as multiphase (pure solid), progress variables F
        // zero, canCombust 1.
        if (r.kind == CloudKind::heterogeneous) h.canCombust[k] = 1;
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

// CompositionModel::rho (v2412): the components' densities weighted by
// their mole fractions in the initial composition.
double KinematicCloud::compositionRho(double p, double T) const {
    const ReactingSettings& r = reacting_;
    const std::vector<double>& YMix = r.YMixture0;
    double X[3][kMaxSrcM] = {};
    std::size_t n[3] = {0, 0, 0};
    double WInv = 0;
    const int ids[3] = {r.idGas, r.idLiquid, r.idSolid};
    for (int k = 0; k < 3; ++k) {
        const int id = ids[k];
        if (id < 0) continue;
        const CompositionPhase& ph = r.phases[static_cast<std::size_t>(id)];
        n[k] = ph.names.size();
        for (std::size_t i = 0; i < n[k]; ++i) {
            double W;
            if (k == 0)
                W = double(carrierPropsHost_[static_cast<std::size_t>(ph.carrierIds[i])].W);
            else if (k == 1)
                W = r.liquids.liquids[i].W;
            else
                W = r.solids[i].W;
            X[k][i] = YMix[static_cast<std::size_t>(id)] * ph.Y0[i] / W;
            WInv += X[k][i];
        }
    }
    for (int k = 0; k < 3; ++k)
        for (std::size_t i = 0; i < n[k]; ++i) X[k][i] /= (WInv + kThermoRootVSmall);
    double rho = 0;
    for (int k = 0; k < 3; ++k) {
        if (ids[k] < 0) continue;
        const CompositionPhase& ph = r.phases[static_cast<std::size_t>(ids[k])];
        for (std::size_t i = 0; i < n[k]; ++i) {
            double rhoi;
            if (k == 0)
                rhoi = double(carrierPropsHost_[static_cast<std::size_t>(ph.carrierIds[i])].rho(scalar(p), scalar(T)));
            else if (k == 1)
                rhoi = r.liquids.liquids[i].rho(T);
            else
                rhoi = r.solids[i].rho;
            rho += X[k][i] * rhoi;
        }
    }
    return rho;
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
    carrierPropsHost_ = speciesProps;
    carrierYFields_ = Y;
    carrierYPtrs_.clear();
    for (const Array<scalar>* a : Y) carrierYPtrs_.push_back(a->data());
    carrierY_.assign(carrierYPtrs_);
    mapCarrierSpecies(reacting_, species, "constant/" + name_ + "Properties", &speciesProps);
    liquidView_.assign(std::vector<thermo::LiquidMixtureView>{thermo::mixtureView(reacting_.liquids)});
    // The source fields exist (zero) before the first evolve: a steady
    // cloud evolves every calcFrequency iterations only.
    if (coupled_) resetSources();
    // ... unless the start time holds them (READ_IF_PRESENT) and
    // resetOnStartup is false: a restarted steady run uses the sources of
    // the last evolve until its next one. (Transient clouds reset them at
    // every evolve, before they are used.)
    if (coupled_ && !transient_ && !resetSourcesOnStartup_ && !startDir_.empty()) readSources(startDir_);
}

namespace {
// The values of a DimensionedField file ("value uniform x;", "value uniform
// (x y z);" or "value nonuniform List<T> n (...)"), n*width numbers; empty
// if the file does not exist.
std::vector<double> readDimensionedValues(const std::string& path, std::size_t n, int width) {
    std::ifstream is(path);
    if (!is) return {};
    std::string s((std::istreambuf_iterator<char>(is)), std::istreambuf_iterator<char>());
    std::size_t i = s.find("\nvalue");
    if (i == std::string::npos) throw std::runtime_error(path + ": no value entry");
    std::string rest = s.substr(i + 6);
    for (char& c : rest)
        if (c == '(' || c == ')' || c == ';') c = ' ';
    std::istringstream in(rest);
    std::string kind;
    in >> kind;
    std::vector<double> out;
    if (kind == "uniform") {
        std::vector<double> v(static_cast<std::size_t>(width));
        for (double& x : v) in >> x;
        for (std::size_t k = 0; k < n; ++k) out.insert(out.end(), v.begin(), v.end());
    } else {
        std::string type;
        std::size_t m = 0;
        in >> type >> m;
        if (m != n)
            throw std::runtime_error(path + ": " + std::to_string(m) + " values for " + std::to_string(n) + " cells");
        out.resize(n * static_cast<std::size_t>(width));
        for (double& x : out) in >> x;
    }
    if (!in) throw std::runtime_error(path + ": cannot read the values");
    return out;
}
}  // namespace

void KinematicCloud::readSources(const std::string& timeDir) {
    const std::size_t nc = static_cast<std::size_t>(mesh_.mesh().nCells);
    const std::string base = timeDir + "/" + name_ + ":";
    const auto ut = readDimensionedValues(base + "UTrans", nc, 3);
    if (!ut.empty()) {
        std::vector<Vec3> v(nc);
        for (std::size_t c = 0; c < nc; ++c)
            v[c] = Vec3{static_cast<scalar>(ut[3 * c]), static_cast<scalar>(ut[3 * c + 1]),
                        static_cast<scalar>(ut[3 * c + 2])};
        UTrans_.assign(v);
    }
    const auto toScalar = [](const std::vector<double>& d) { return std::vector<scalar>(d.begin(), d.end()); };
    const auto uc = readDimensionedValues(base + "UCoeff", nc, 1);
    if (!uc.empty()) UCoeff_.assign(toScalar(uc));
    if (reacting_.kind == CloudKind::kinematic) return;
    const auto hs = readDimensionedValues(base + "hsTrans", nc, 1);
    if (!hs.empty()) hsTrans_.assign(toScalar(hs));
    const auto hc = readDimensionedValues(base + "hsCoeff", nc, 1);
    if (!hc.empty()) hsCoeff_.assign(toScalar(hc));
    if (reacting_.radiation) {
        // ThermoCloud: the radiation sums are READ_IF_PRESENT too.
        if (radAreaP_.size() != static_cast<label>(nc)) resetRadiationSources();
        const std::array<std::pair<Array<scalar>*, const char*>, 3> radFields{
            {{&radAreaP_, "radAreaP"}, {&radT4_, "radT4"}, {&radAreaPT4_, "radAreaPT4"}}};
        for (const auto& [f, n] : radFields) {
            const auto v = readDimensionedValues(base + n, nc, 1);
            if (!v.empty()) f->assign(toScalar(v));
        }
    }
    if (static_cast<std::size_t>(rhoTrans_.size()) < carrierNames_.size() * nc) return;
    std::vector<scalar> rt = rhoTrans_.toHost();
    bool any = false;
    for (std::size_t i = 0; i < carrierNames_.size(); ++i) {
        const auto r = readDimensionedValues(base + "rhoTrans_" + carrierNames_[i], nc, 1);
        if (r.empty()) continue;
        std::copy(r.begin(), r.end(), rt.begin() + static_cast<std::ptrdiff_t>(i * nc));
        any = true;
    }
    if (any) rhoTrans_.assign(rt);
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
        // MomentumCloud: rndGen_(0), stdNormal_(rndGen_.generator()).
        Random13::setProcessor(parallel::myRank(), parallel::nRanks());
        rnd13_ = Random13(0);
        stdNormal13_ = rnd13_.generator();
    }
    const io::Dictionary& sol = dict.subDict("solution");
    active_ = sol.getOrDefault<bool>("active", true);
    if (!active_) {
        // cloudSolution: an inactive cloud reads nothing more (not coupled,
        // steady flags off, no submodels).
        if (const io::Dictionary* st = sol.findDict("sourceTerms")) st->findEntry("resetOnStartup");
        coupled_ = false;
        transient_ = false;
        return;
    }
    coupled_ = sol.get<bool>("coupled");
    if (coupled_) {
        // sourceTerms schemes: U semiImplicit|explicit <relaxation>.
        const io::Dictionary& sch = sol.subDict("sourceTerms").subDict("schemes");
        const bool thermoCloud = reacting_.kind != CloudKind::kinematic;
        for (const std::string& k : sch.keys()) {
            if (k != "U" && !(thermoCloud && (k == "rho" || k == "Yi" || k == "h" || k == "radiation")))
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
            } else if (k == "radiation") {
                // The radiation sums are only scaled and relaxed.
                sourceCoeffRad_ = coeff;
            } else {
                semiImplicitYi_ = semi;
            }
        }
    }
    if (reacting_.kind != CloudKind::kinematic) {
        // OpenFOAM Foundation: constant/physicalProperties.
        const std::string tf = !thermoPhase_.empty() ? "/physicalProperties." + thermoPhase_
                               : std::filesystem::exists(case_.constantDir() + "/thermophysicalProperties")
                                   ? "/thermophysicalProperties"
                                   : "/physicalProperties";
        const io::Dictionary thermoDict = io::readDictionary(case_.constantDir() + tf, po);
        reacting_ = readReactingSettings(reacting_.kind, dict, thermoDict, rel, reacting_.spray);
        reacting_.coal.noDevolBurns =
            foundation_ && reacting_.kind == CloudKind::reactingMultiphase && reacting_.coal.devol == 0;
        // OpenFOAM 13's ThermoCloud has the carrier's liquids too (its
        // parcelThermo: CloudFilmTransfer's liquid).
        if (foundation_ && reacting_.kind == CloudKind::thermo)
            if (const io::Dictionary* lq = thermoDict.findDict("liquids"))
                reacting_.liquids = thermo::readLiquidMixture(*lq);
    }
    // cloudSolution::read: transient tracking (default off) only in a
    // transient, non-LTS run; steady tracking evolves every calcFrequency
    // iterations (and at write times) over maxTrackTime.
    transient_ = sol.getOrDefault<bool>("transient", false);
    if (transient_) {
        const io::Dictionary* ddt = case_.fvSchemes().findDict("ddtSchemes");
        const std::string def =
            ddt && ddt->findEntry("default") ? io::toString(ddt->lookupStream("default")) : std::string();
        if (def.rfind("steadyState", 0) == 0 || def.rfind("localEuler", 0) == 0) {
            log_ << "--> cloud " << name_ << ": transient tracking is not supported for steady-state or LTS "
                 << "simulations, switching to steady state tracking.\n";
            transient_ = false;
        }
    }
    if (!transient_) {
        calcFrequency_ = sol.get<label>("calcFrequency");
        maxTrackTime_ = sol.get<double>("maxTrackTime");
        if (coupled_) resetSourcesOnStartup_ = sol.subDict("sourceTerms").get<bool>("resetOnStartup");
    }
    cellValueSourceCorrection_ = coupled_ && sol.getOrDefault<bool>("cellValueSourceCorrection", false);
    if (cellValueSourceCorrection_) cellV_.assign(mesh_.geometry().cellVolumes);
    // VELA_PARALLEL_CELL_VALUE_CORRECTION=1 (opt-in, not OpenFOAM's result):
    // the parcels move in parallel, each seeing the carrier corrected by the
    // sources as they stood at the start of the move instead of those of
    // the parcels moved before it in the same move.
    if (cellValueSourceCorrection_) {
        const char* e = std::getenv("VELA_PARALLEL_CELL_VALUE_CORRECTION");
        parallelCorrection_ = e && std::atoi(e) == 1;
        if (parallelCorrection_)
            io::notices().approximated(
                rel, "solution/cellValueSourceCorrection",
                "cloud " + name_ +
                    ": parcels move in parallel (VELA_PARALLEL_CELL_VALUE_CORRECTION=1); each parcel sees the "
                    "carrier corrected by the sources at the start of the move, not by the parcels moved before "
                    "it, so results differ from OpenFOAM's");
    }
    maxCo_ = static_cast<scalar>(sol.getOrDefault<double>("maxCo", 0.3));
    {
        const io::Dictionary* is = sol.findDict("interpolationSchemes");
        const std::string sfx = phase_.empty() ? "" : "." + phase_;
        const std::string tsfx = thermoPhase_.empty() ? sfx : "." + thermoPhase_;
        interpRho_ = interpolationKind(is, "rho" + tsfx, rel);
        interpU_ = interpolationKind(is, "U" + sfx, rel);
        // The carrier viscosity's field name (thermo:mu for a thermo's mu;
        // OpenFOAM Foundation names it mu in every cloud).
        const std::string mun = !muName_.empty()        ? muName_
                                : !thermoPhase_.empty() ? std::string("mu")
                                : reacting_.kind != CloudKind::kinematic && !(is && is->found("mu" + sfx)) ? "thermo:mu"
                                                                                                           : "mu";
        interpMu_ = interpolationKind(is, mun + tsfx, rel);
        interpGradAlpha_ = interpolationKind(is, "gradAlpha", rel);
        interpDUcDt_ = interpolationKind(is, "DUcDt", rel);
        interpCurlUc_ = interpolationKind(is, "curlUcDt", rel);
        if (reacting_.kind != CloudKind::kinematic) {
            for (const char* f : {"T", "Cp", "kappa", "p", "G"})
                if (interpolationKind(
                        is,
                        std::string(f) +
                            (thermoPhase_.empty() || std::string(f) == "p" || std::string(f) == "G" ? "" : tsfx),
                        rel) != 0)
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
        // v2412 ReactingMultiphaseCloud: without rho0 the parcel density
        // comes from the composition (CompositionModel::rho) at injection.
        rho0FromComposition_ = reacting_.kind == CloudKind::reactingMultiphase && !cp.found("rho0");
        rho0_ = rho0FromComposition_ ? scalar(-1) : static_cast<scalar>(cp.get<double>("rho0"));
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
            if (k == "TomiyamaDrag") model = 5;
            if (k == "nonSphereDrag") model = 6;
            if (model) {
                if (dragModel_) refuse("particleForces", rel + ": more than one drag force is not supported yet");
                dragModel_ = model;
                if (model == 5) {
                    // v2412 TomiyamaDrag: sigma and contamination pure,
                    // slight or full.
                    if (reacting_.kind != CloudKind::kinematic || mppicCloud_)
                        refuse("particleForces", rel + ": TomiyamaDrag is supported for kinematic clouds only");
                    const io::Dictionary& td = pf.subDict(k);
                    tomiyamaSigma_ = static_cast<scalar>(td.get<double>("sigma"));
                    const std::string ct = td.get<std::string>("contamination");
                    if (ct == "pure")
                        tomiyamaContamination_ = 0;
                    else if (ct == "slight")
                        tomiyamaContamination_ = 1;
                    else if (ct == "full")
                        tomiyamaContamination_ = 2;
                    else
                        refuse("particleForces", rel + ": TomiyamaDrag contamination " + ct + " (pure, slight, full)");
                } else if (model == 6) {
                    // Haider and Levenspiel's correlation in the sphericity.
                    const double phi = pf.subDict(k).get<double>("phi");
                    if (phi <= 0 || phi > 1)
                        throw std::runtime_error(rel + ": nonSphereDrag phi must be greater than 0 and at most 1");
                    nonSphere_[0] = static_cast<scalar>(std::exp(2.3288 - 6.4581 * phi + 2.4486 * (phi * phi)));
                    nonSphere_[1] = static_cast<scalar>(0.0964 + 0.5565 * phi);
                    nonSphere_[2] = static_cast<scalar>(
                        std::exp(4.9050 - 13.8944 * phi + 18.4222 * (phi * phi) - 10.2599 * (phi * phi * phi)));
                    nonSphere_[3] = static_cast<scalar>(
                        std::exp(1.4681 + 12.2584 * phi - 20.7322 * (phi * phi) + 15.8855 * (phi * phi * phi)));
                } else if (model >= 2)
                    alphacName_ = pf.subDict(k).get<std::string>("alphac");
            } else if (k == "gravity") {
                gravity_ = true;
            } else if (k == "pressureGradient" || k == "virtualMass" || k == "SaffmanMeiLiftForce") {
                // Each names its carrier velocity (default U).
                const io::Entry* e = pf.findEntry(k);
                const bool hasDict = e && e->isDict();
                const std::string un = hasDict ? pf.subDict(k).getOrDefault<std::string>("U", "U") : "U";
                if (!forceUName_.empty() && forceUName_ != un)
                    refuse("particleForces", rel + ": particle forces with different U fields are not supported yet");
                forceUName_ = un;
                if (k == "pressureGradient") pressureGradient_ = true;
                if (k == "SaffmanMeiLiftForce") lift_ = true;
                if (k == "virtualMass") {
                    virtualMass_ = true;
                    virtualMassC_ = static_cast<scalar>(pf.subDict(k).get<double>("Cvm"));
                }
            } else if (k == "interface") {
                // InterfaceForce (MPPICInterFoam): C mass grad(alpha (1 - alpha)).
                if (reacting_.kind != CloudKind::kinematic)
                    refuse("particleForces", rel + ": the interface force is supported for kinematic clouds only");
                const io::Dictionary& d = pf.subDict(k);
                interface_ = true;
                interfaceC_ = static_cast<scalar>(d.get<double>("C"));
                interfaceAlpha_ = d.get<std::string>("alpha");
            } else {
                refuse("particleForces", rel + ": particle force " + k +
                                             " is not supported yet (sphereDrag, ErgunWenYuDrag, WenYuDrag, "
                                             "PlessisMasliyahDrag, TomiyamaDrag, nonSphereDrag, gravity, "
                                             "pressureGradient, virtualMass, SaffmanMeiLiftForce, interface)");
            }
        }
    }
    auto noneModel = [&](const char* key) {
        const std::string v = sm.getOrDefault<std::string>(key, "none");
        if (v != "none") refuse(key, rel + ": " + key + " " + v + " is not supported yet (none)");
    };
    {
        const std::string dm = sm.getOrDefault<std::string>("dispersionModel", "none");
        if (dm == "stochasticDispersionRAS" || dm == "gradientDispersionRAS") {
            dispersion_ = true;
            gradientDispersion_ = dm == "gradientDispersionRAS";
        } else if (dm != "none") {
            refuse("dispersionModel",
                   rel + ": dispersionModel " + dm +
                       " is not supported yet (none, stochasticDispersionRAS, gradientDispersionRAS)");
        }
    }
    {
        // SurfaceFilmModel: none or thermoSurfaceFilm (ThermoSurfaceFilm;
        // the solver attaches the film region's patch).
        const std::string fm = sm.getOrDefault<std::string>("surfaceFilmModel", "none");
        // OpenFOAM 13: cloudFilmTransfer (CloudFilmTransfer, with the film
        // region's filmCloudTransfer fvModel), the same interactions.
        const bool of13Film = foundation_ && fm == "cloudFilmTransfer";
        if (fm == "thermoSurfaceFilm" || of13Film) {
            if (reacting_.kind == CloudKind::kinematic || (reacting_.kind == CloudKind::thermo && !of13Film))
                refuse("surfaceFilmModel", rel + ": " + fm + " needs a reacting cloud");
            film_.of13 = of13Film;
            film_.model = fm;
            const io::Dictionary& fc = sm.subDict(fm + "Coeffs");
            const std::string it = fc.get<std::string>("interactionType");
            film_.ejectedParcelType = fc.getOrDefault<label>("ejectedParcelType", -1);
            // v2412 (ThermoSurfaceFilm on a KinematicSurfaceFilm): read for
            // finite-area films (velocityFilmShell walls, see useAreaFilm).
            if (fc.found("injectionOffset")) film_.injectionOffset = fc.get<double>("injectionOffset");
            if (fc.found("minDiameter")) film_.minDiameter = fc.get<double>("minDiameter");
            if (fc.found("parcelTypes") && !fc.get<std::vector<label>>("parcelTypes").empty())
                refuse("surfaceFilmModel", rel + ": thermoSurfaceFilm parcelTypes is not supported yet");
            if (reacting_.spray) refuse("surfaceFilmModel", rel + ": " + fm + " in spray clouds is not supported yet");
            if (it == "absorb")
                film_.interaction = 0;
            else if (it == "bounce")
                film_.interaction = 1;
            else if (it == "splashBai")
                film_.interaction = 2;
            else
                throw std::runtime_error(rel + ": " + fm + ": unknown interactionType " + it +
                                         " (absorb, bounce, splashBai)");
            if (film_.of13 && reacting_.liquids.liquids.empty())
                throw std::runtime_error(rel + ": cloudFilmTransfer needs the parcels' liquids");
            if (film_.interaction == 2) {
                film_.deltaWet = fc.get<double>("deltaWet");
                film_.splashParcelType = fc.getOrDefault<label>("splashParcelType", -1);
                film_.parcelsPerSplash = fc.getOrDefault<int>("parcelsPerSplash", 2);
                // v2412 only: fixed splash diameter bounds.
                film_.dMinSplash = fc.getOrDefault<double>("dMinSplash", -1.0);
                film_.dMaxSplash = fc.getOrDefault<double>("dMaxSplash", -1.0);
                film_.Adry = fc.get<double>("Adry");
                film_.Awet = fc.get<double>("Awet");
                film_.Cf = fc.get<double>("Cf");
                if (film_.parcelsPerSplash < 1 || film_.parcelsPerSplash > kMaxSplash)
                    refuse("parcelsPerSplash", rel + ": parcelsPerSplash must be 1 to " + std::to_string(kMaxSplash));
                if (reacting_.liquids.liquids.empty())
                    throw std::runtime_error(rel +
                                             ": splashBai needs the carrier's liquids (thermophysicalProperties)");
            }
        } else if (fm == "kinematicSurfaceFilm") {
            // v2412 KinematicSurfaceFilm on the finite-area film of a
            // velocityFilmShell wall (the solver attaches it).
            const io::Dictionary& fc = sm.subDict("kinematicSurfaceFilmCoeffs");
            const std::string it = fc.get<std::string>("interactionType");
            film_.areaFilm = true;
            film_.model = fm;
            film_.ejectedParcelType = fc.getOrDefault<label>("ejectedParcelType", -1);
            film_.injectionOffset = fc.getOrDefault<double>("injectionOffset", 1.1);
            film_.minDiameter = fc.getOrDefault<double>("minDiameter", -1.0);
            if (fc.found("parcelTypes") && !fc.get<std::vector<label>>("parcelTypes").empty())
                refuse("surfaceFilmModel", rel + ": kinematicSurfaceFilm parcelTypes is not supported yet");
            if (it == "absorb")
                film_.interaction = 0;
            else if (it == "bounce")
                film_.interaction = 1;
            else if (it == "splashBai")
                refuse("surfaceFilmModel",
                       rel + ": kinematicSurfaceFilm splashBai is not supported yet (absorb, bounce)");
            else
                throw std::runtime_error(rel + ": kinematicSurfaceFilm: unknown interactionType " + it +
                                         " (absorb, bounce, splashBai)");
        } else if (fm != "none") {
            refuse("surfaceFilmModel",
                   rel + ": surfaceFilmModel " + fm + " is not supported yet (none, " +
                       (foundation_ ? "cloudFilmTransfer)" : "thermoSurfaceFilm, kinematicSurfaceFilm)"));
        }
    }
    noneModel("stochasticCollisionModel");
    if (reacting_.kind == CloudKind::kinematic && !colliding_ && !mppicCloud_) {
        // A plain KinematicCloud never reads the collision model.
        if (const io::Entry* e = sm.findEntry("collisionModel")) e->markUsed();
    } else if (!mppicCloud_) {
        // A CollidingCloud (DPMFoam, icoUncoupledKinematicParcelFoam); an
        // MPPIC cloud has no collision model.
        const std::string cm = sm.getOrDefault<std::string>("collisionModel", "none");
        if (cm == "pairCollision") {
            const io::Dictionary& cp = dict.subDict("constantProperties");
            collision_ = std::make_unique<PairCollision>(sm.subDict("pairCollisionCoeffs"), mesh_,
                                                         static_cast<scalar>(cp.get<double>("youngsModulus")),
                                                         static_cast<scalar>(cp.get<double>("poissonsRatio")), rel);
            collision_->setFoundation(foundation_);
        } else if (cm != "none") {
            refuse("collisionModel", rel + ": collision model " + cm + " is not supported yet (none, pairCollision)");
        }
    }
    if (!transient_ && (collision_ || mppicCloud_))
        refuse("transient", rel + ": steady-state tracking of colliding or MPPIC clouds is not supported yet");
    // The cloud's random numbers start here: the cloud functions are built
    // first (ParticleCollector's single-sector circles draw), then the
    // injection models (KinematicCloud's member order, then setModels).
    // KinematicCloud::rndGen: seeded with the processor number.
    rnd_.reset(parallel::active() ? static_cast<std::uint32_t>(parallel::myRank()) : 0u);
    if (const io::Dictionary* cf = dict.findDict("cloudFunctions")) {
        // CloudFunctionObjectList: one object per sub-dictionary, by type.
        // The post-processing ones only write files (parcel samples, patch
        // and face statistics, fields of their own) and do not change the
        // solution: they are reported as ignored. particleTrap moves
        // parcels and particleCollector can remove them: refused.
        const std::function<void(const io::Entry&)> markAll = [&](const io::Entry& e) {
            e.markUsed();
            if (e.isDict())
                for (const std::string& key : e.dict().keys())
                    if (const io::Entry* c = e.dict().findEntry(key)) markAll(*c);
        };
        postFns_.clear();
        tracksFn_.reset();
        faceFns_.clear();
        voidFraction_ = false;
        fluxFns_.clear();
        volumeFractionOn_ = false;
        collectors_.clear();
        erosionOn_ = false;
        collisionDensityOn_ = false;
        for (const std::string& name : cf->keys()) {
            const io::Dictionary* fd = cf->findDict(name);
            if (!fd) refuse("cloudFunctions", rel + ": cloudFunctions/" + name + " is not a dictionary");
            const std::string type = fd->get<std::string>("type");
            const bool removes = type == "particleCollector" && fd->getOrDefault<bool>("removeCollected", false);
            if (type == "particleTrap" || removes)
                refuse("cloudFunctions", rel + ": cloud function " + type + (removes ? " with removeCollected" : "") +
                                             " changes the parcels and is not supported yet");
            // OpenFOAM v2412 has no patchPostProcessing (it stops: Unknown
            // cloudFunctionObject type); its particlePostProcessing replaces it.
            if (type == "patchPostProcessing" && io::v2412Dialect() && !foundation_)
                throw std::runtime_error(rel + ": cloudFunctions/" + name +
                                         ": Unknown cloudFunctionObject type patchPostProcessing (OpenFOAM v2412 "
                                         "and later stop here). Use type particlePostProcessing, which v2412 "
                                         "has in its place.");
            if (type == "patchPostProcessing" || type == "particlePostProcessing") {
                const bool v2412 = type == "particlePostProcessing";
                // v2412's ParticleCollector-style selection: patches only.
                if (v2412 && fd->found("faceZones"))
                    refuse("cloudFunctions", rel + ": particlePostProcessing on faceZones is not supported yet");
                // PatchPostProcessing: maxStoredParcels (read as a scalar,
                // truncated), optional fields filter, patches (wordRes over
                // the patch names, in boundary order).
                // A CollidingCloud without a collision model tracks as a
                // plain one (its collision fields stay zero).
                if ((colliding_ && collision_) || mppicCloud_ || reacting_.kind == CloudKind::heterogeneous ||
                    (reacting_.spray && (reacting_.breakup == 5 || reacting_.breakup == 6)))
                    refuse("cloudFunctions", rel + ": " + type +
                                                 " of colliding, MPPIC, heterogeneous or "
                                                 "child-making spray clouds is not supported yet");
                PatchPostProcessingFn f;
                f.name = name;
                f.v2412 = v2412;
                f.maxStored = static_cast<label>(fd->get<double>("maxStoredParcels"));
                const auto readWordRes = [&](const std::string& key) {
                    std::vector<std::pair<bool, std::string>> out;
                    for (const io::Token& t : fd->lookupStream(key)) {
                        if (t.type == io::Token::Type::Word) out.emplace_back(false, t.text);
                        if (t.type == io::Token::Type::String) out.emplace_back(true, t.text);
                    }
                    return out;
                };
                if (fd->found("fields")) f.fields = readWordRes("fields");
                const auto pat = readWordRes("patches");
                const PolyMesh& pmesh = mesh_.mesh();
                for (std::size_t pi = 0; pi < pmesh.patches.size(); ++pi) {
                    const std::string& pn = pmesh.patches[pi].name;
                    for (const auto& [isRe, w] : pat)
                        if (isRe ? std::regex_match(pn, std::regex(w)) : pn == w) {
                            f.patches.push_back(static_cast<label>(pi));
                            break;
                        }
                }
                if (f.patches.empty()) log_ << "--> FOAM Warning : No matching patches found\n";
                f.times.resize(f.patches.size());
                f.data.resize(f.patches.size());
                if (const io::Entry* e = cf->findEntry(name)) markAll(*e);
                postFns_.push_back(std::move(f));
                continue;
            }
            if (type == "ReynoldsNumber" || type == "WeberNumber" || type == "NusseltNumber" ||
                type == "HeatTransferCoeff") {
                // Kinematic clouds: KinematicReynoldsNumber/WeberNumber;
                // thermo clouds: ThermoReynoldsNumber, NusseltNumber and
                // HeatTransferCoeff, and KinematicWeberNumber (thermo only)
                // or ReactingWeberNumber (reacting and spray clouds).
                const CloudKind k = reacting_.kind;
                const bool thermoK = k != CloudKind::kinematic;
                if (mppicCloud_ || !transient_ || k == CloudKind::reactingMultiphase || k == CloudKind::heterogeneous ||
                    (!thermoK && (type == "NusseltNumber" || type == "HeatTransferCoeff")))
                    refuse("cloudFunctions", rel + ": cloud function " + type +
                                                 " of this cloud type (multiphase, heterogeneous, MPPIC or steady "
                                                 "clouds; Nusselt numbers and heat transfer coefficients of "
                                                 "kinematic clouds) is not supported yet");
                if (type == "ReynoldsNumber") {
                    reOn_ = true;
                } else if (type == "NusseltNumber") {
                    nuOn_ = true;
                } else if (type == "HeatTransferCoeff") {
                    htcOn_ = true;
                } else {
                    weOn_ = true;
                    if (k == CloudKind::kinematic || k == CloudKind::thermo) weSigma_ = fd->get<double>("sigma");
                }
                if (const io::Entry* e = cf->findEntry(name)) markAll(*e);
                continue;
            }
            if (type == "particleTracks" && !tracksFn_ && !mppicCloud_ && !colliding_ &&
                (reacting_.kind == CloudKind::kinematic || reacting_.kind == CloudKind::thermo ||
                 reacting_.kind == CloudKind::reacting || reacting_.kind == CloudKind::reactingMultiphase) &&
                !reacting_.spray) {
                // ParticleTracks (one per cloud for now; the other parcel
                // types are reported as ignored below). Steady clouds sample
                // only in the evolves at write times (solution().output()).
                tracksFn_ = std::make_unique<ParticleTracksFn>();
                tracksFn_->name = name;
                tracksFn_->interval = fd->get<label>("trackInterval");
                tracksFn_->maxSamples = fd->get<label>("maxSamples");
                tracksFn_->resetOnWrite = fd->get<bool>("resetOnWrite");
                if (const io::Entry* e = cf->findEntry(name)) markAll(*e);
                continue;
            }
            if (type == "facePostProcessing" && transient_ && !mppicCloud_ && !colliding_ &&
                reacting_.kind != CloudKind::heterogeneous) {
                readFacePostProcessing(name, *fd);
                if (const io::Entry* e = cf->findEntry(name)) markAll(*e);
                continue;
            }
            if (type == "FreezeParticles" && transient_) {
                // v2412 FreezeParticles: every parcel is made inactive
                // before each evolve's injection (so a parcel moves only in
                // the step that injects it; inactive parcels keep their
                // place but their velocity is still solved).
                freezeParticles_ = true;
                if (const io::Entry* e = cf->findEntry(name)) markAll(*e);
                continue;
            }
            if (type == "voidFraction" && !voidFraction_ && !mppicCloud_ &&
                reacting_.kind != CloudKind::heterogeneous &&
                !(reacting_.spray && (reacting_.breakup == 5 || reacting_.breakup == 6))) {
                // VoidFraction: the <cloud>Theta field (no settings).
                voidFraction_ = true;
                if (const io::Entry* e = cf->findEntry(name)) markAll(*e);
                continue;
            }
            if (type == "particleCollector" && !mppicCloud_ && !colliding_ &&
                reacting_.kind != CloudKind::heterogeneous &&
                !(reacting_.spray && (reacting_.breakup == 5 || reacting_.breakup == 6))) {
                readParticleCollector(name, *fd);
                if (const io::Entry* e = cf->findEntry(name)) markAll(*e);
                continue;
            }
            if ((type == "particleErosion" || type == "patchCollisionDensity") && !mppicCloud_ && !colliding_ &&
                reacting_.kind != CloudKind::heterogeneous &&
                !(reacting_.spray && (reacting_.breakup == 5 || reacting_.breakup == 6)) &&
                !(type == "particleErosion" ? erosionOn_ : collisionDensityOn_)) {
                readWallHitFns(name, type, *fd);
                if (const io::Entry* e = cf->findEntry(name)) markAll(*e);
                continue;
            }
            if (type == "patchInteractionFields") {
                PatchInteractionFieldsFn f;
                f.name = name;
                const std::string rm = fd->getOrDefault<std::string>("resetMode", "none");
                if (rm == "none")
                    f.resetMode = 0;
                else if (rm == "timeStep")
                    f.resetMode = 1;
                else if (rm == "writeTime")
                    f.resetMode = 2;
                else
                    throw std::runtime_error(rel + ": cloud function " + name + ": resetMode " + rm +
                                             " (none, timeStep or writeTime)");
                const std::size_t nb = static_cast<std::size_t>(mesh_.mesh().nFaces() - mesh_.mesh().nInternalFaces());
                f.mass.assign(nb, 0.0);
                f.count.assign(nb, 0.0);
                pifFns_.push_back(std::move(f));
                if (const io::Entry* e = cf->findEntry(name)) markAll(*e);
                continue;
            }
            if (type == "particleHistogram") {
                if (fd->found("faceZones"))
                    refuse("cloudFunctions", rel + ": particleHistogram on faceZones is not supported yet (patches)");
                ParticleHistogramFn f;
                f.name = name;
                f.nBins = fd->get<label>("nBins");
                if (f.nBins < 1) throw std::runtime_error(rel + ": " + name + ": nBins must be at least 1");
                f.maxStored = fd->get<double>("maxStoredParcels");
                if (f.maxStored <= 0)
                    throw std::runtime_error(rel + ": " + name + ": maxStoredParcels must be positive");
                f.lo = fd->get<double>("min");
                f.hi = fd->get<double>("max");
                if (!(f.lo <= f.hi)) throw std::runtime_error(rel + ": " + name + ": invalid histogram range");
                // ParticleCollector-style patch selection: names in the
                // listed order (regular expressions expanded in patch order).
                const PolyMesh& pmh = mesh_.mesh();
                for (const io::Token& t : fd->lookupStream("patches")) {
                    if (t.type != io::Token::Type::Word && t.type != io::Token::Type::String) continue;
                    bool any = false;
                    for (std::size_t pi = 0; pi < pmh.patches.size(); ++pi) {
                        const std::string& pn = pmh.patches[pi].name;
                        if (t.type == io::Token::Type::String ? std::regex_match(pn, std::regex(t.text))
                                                              : pn == t.text) {
                            if (std::find(f.patches.begin(), f.patches.end(), static_cast<label>(pi)) ==
                                f.patches.end())
                                f.patches.push_back(static_cast<label>(pi));
                            any = true;
                        }
                    }
                    if (!any) throw std::runtime_error(rel + ": " + name + ": no patch " + t.text);
                }
                f.d.resize(f.patches.size());
                f.np.resize(f.patches.size());
                f.cumulative.assign(f.patches.size(), std::vector<double>(static_cast<std::size_t>(f.nBins), 0.0));
                histFns_.push_back(std::move(f));
                if (const io::Entry* e = cf->findEntry(name)) markAll(*e);
                continue;
            }
            if (type == "particleDose") {
                // v2412 ParticleDose: D += G[cell] deltaT per parcel, by list
                // position (the "D" list is shared by every particleDose).
                doseG_.push_back(fd->getOrDefault<std::string>("GName", "G"));
                if (const io::Entry* e = cf->findEntry(name)) markAll(*e);
                continue;
            }
            if (type == "particleZoneInfo") {
                if (!transient_)
                    refuse("cloudFunctions", rel + ": particleZoneInfo on a steady cloud is not supported yet");
                const std::string writer = fd->get<std::string>("writer");
                if (writer != "vtk")
                    refuse("cloudFunctions",
                           rel + ": particleZoneInfo writer " + writer + " is not supported yet (vtk)");
                if (fd->found("formatOptions"))
                    refuse("cloudFunctions", rel + ": particleZoneInfo formatOptions are not supported yet");
                if (zoneFns_.size() >= 32)
                    refuse("cloudFunctions", rel + ": more than 32 particleZoneInfo functions are not supported");
                ParticleZoneInfoFn f;
                f.name = name;
                f.zone = fd->get<std::string>("cellZone");
                f.maxIDs.assign(1, 0);
                zoneFns_.push_back(std::move(f));
                if (const io::Entry* e = cf->findEntry(name)) markAll(*e);
                continue;
            }
            if (foundation_ && (type == "numberFlux" || type == "volumeFlux" || type == "massFlux")) {
                FluxFn f;
                f.type = type;
                f.kind = type == "numberFlux" ? 0 : type == "volumeFlux" ? 1 : 2;
                f.write = fd->getOrDefault<bool>("write", true);
                fluxFns_.push_back(f);
                if (const io::Entry* e = cf->findEntry(name)) markAll(*e);
                continue;
            }
            if (foundation_ && type == "volumeFraction") {
                volumeFractionOn_ = true;
                if (const io::Entry* e = cf->findEntry(name)) markAll(*e);
                continue;
            }
            static const char* const kOutputOnly[] = {"patchPostProcessing",  "particleTracks",  "facePostProcessing",
                                                      "particleCollector",    "particleErosion", "voidFraction",
                                                      "patchCollisionDensity"};
            if (std::find(std::begin(kOutputOnly), std::end(kOutputOnly), type) == std::end(kOutputOnly))
                refuse("cloudFunctions", rel + ": unknown cloud function type " + type);
            if (const io::Entry* e = cf->findEntry(name)) markAll(*e);
            io::notices().ignored(*cf, name,
                                  type == "facePostProcessing" && !transient_
                                      ? std::string("cloud function facePostProcessing of a steady cloud (OpenFOAM "
                                                    "v1912 crashes writing it after the first evolve) is not written")
                                      : "cloud function " + type +
                                            " (post-processing output only, the solution is unchanged) is not "
                                            "written yet");
        }
    }

    // Patch interaction.
    const PolyMesh& pm = mesh_.mesh();
    const std::size_t np = pm.patches.size();
    {
        std::vector<char> sel(np, pifFns_.empty() ? 0 : 1);
        for (const PatchPostProcessingFn& f : postFns_)
            for (label pi : f.patches) sel[static_cast<std::size_t>(pi)] = 1;
        for (const ParticleHistogramFn& f : histFns_)
            for (label pi : f.patches) sel[static_cast<std::size_t>(pi)] = 1;
        if (!postHitsOn()) {
            postSel_ = Array<char>();
        } else {
            postSel_.assign(sel);
            postAny_.assign(std::vector<label>{0});
        }
    }
    if (!zoneFns_.empty()) {
        // ParticleZoneInfo: the cells of each function's cellZone.
        const std::string zf = io::polyMeshDir(case_.dataDir(), case_.region()) + "/cellZones";
        std::vector<std::pair<std::string, io::Dictionary>> zones;
        if (std::filesystem::exists(zf)) zones = io::readNamedDictListFile(zf);
        std::vector<unsigned> mask(static_cast<std::size_t>(pm.nCells), 0u);
        for (std::size_t k = 0; k < zoneFns_.size(); ++k) {
            const std::string& zn = zoneFns_[k].zone;
            const auto it = std::find_if(zones.begin(), zones.end(), [&](const auto& z) { return z.first == zn; });
            if (it == zones.end()) {
                std::string names;
                for (const auto& z : zones) names += (names.empty() ? "" : " ") + z.first;
                throw std::runtime_error("cloud " + name_ + ": " + zoneFns_[k].name + ": unable to find cellZone " +
                                         zn + " (cellZones: " + names + ")");
            }
            const io::TokenList& ts = it->second.lookupStream("cellLabels");
            const bool empty = ts.size() == 1 && ts[0].isLabel() && ts[0].labelValue == 0;
            if (!empty)
                for (std::int64_t c : it->second.get<std::vector<std::int64_t>>("cellLabels")) {
                    if (c < 0 || c >= pm.nCells)
                        throw std::runtime_error("cloud " + name_ + ": cellZone " + zn + " has cell " +
                                                 std::to_string(c) + " outside the mesh");
                    mask[static_cast<std::size_t>(c)] |= 1u << k;
                }
            log_ << "        Processing cellZone" << zn << " with id " << (it - zones.begin()) << "\n";
        }
        zoneMask_.assign(mask);
    }
    rulesHost_.assign(np, PatchRule{});
    groupNames_.clear();
    for (std::size_t i = 0; i < np; ++i) {
        const std::string& t = pm.patches[i].type;
        rulesHost_[i].wall = t == "wall";
        rulesHost_[i].constraint = t == "empty" || t == "processor" || t == "symmetry" || t == "symmetryPlane" ||
                                   t == "wedge" || t.rfind("cyclic", 0) == 0 || t.rfind("processor", 0) == 0;
        // particle::hitSymmetryPatch reflects U (a colliding parcel's force,
        // angular momentum and torque too: not done, refused on a hit).
        rulesHost_[i].symmetry = (t == "symmetry" || t == "symmetryPlane") && !colliding_;
        rulesHost_[i].transfer = t == "processor" || t == "processorCyclic" ? 1 : 0;
        // MPPIC averaging and packing models across the couple: not done.
        if (mppicCloud_ && (t == "cyclic" || t == "processorCyclic") && pm.patches[i].size > 0)
            refuse("patches", "cloud " + name_ + ": patch " + pm.patches[i].name + ": MPPIC parcels on " + t +
                                  " patches are not supported yet");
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
    auto readStandardWall = [&](const io::Dictionary& cd) {
        interactionModel_ = "standardWallInteraction";
        const int kind = interactionKind(cd.get<std::string>("type"), "standardWallInteraction");
        scalar e = 1, mu = 0, urMax = 0;
        if (kind == 2) {
            e = static_cast<scalar>(cd.getOrDefault<double>("e", 1.0));
            mu = static_cast<scalar>(cd.getOrDefault<double>("mu", 0.0));
        }
        // OpenFOAM v2412 and later (and OpenFOAM 13/14 do not have it).
        if (!io::foundationDialect() && io::esiVersion() >= 2412)
            urMax = static_cast<scalar>(cd.getOrDefault<double>("UrMax", 0.0));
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
            r.urMax = urMax;
        }
    };
    if (pim == "standardWallInteraction") {
        readStandardWall(sm.subDict("standardWallInteractionCoeffs"));
    } else if (pim == "multiInteraction") {
        // MultiInteraction: the sub-models in dictionary order. Supported:
        // standardWallInteraction (walls) and recycleInteraction (non-wall
        // outlet patches), which never act on the same patch.
        const io::Dictionary& md = sm.subDict("multiInteractionCoeffs");
        multiInteraction_ = true;
        md.getOrDefault<bool>("oneInteractionOnly", false);
        for (const io::Entry* e : md.entries()) {
            if (!e->isDict()) continue;
            const io::Dictionary& sd = e->dict();
            const std::string sub = sd.get<std::string>("patchInteractionModel");
            if (std::find(multiModels_.begin(), multiModels_.end(), sub) != multiModels_.end())
                refuse("multiInteraction", rel + ": multiInteraction with two " + sub + " models is not supported yet");
            const io::Dictionary& cd = sd.subDict(sub + "Coeffs");
            if (sub == "standardWallInteraction") {
                readStandardWall(cd);
                // OpenFOAM v2412 writes no file for a sub-model.
                sd.getOrDefault<bool>("writeToFile", false);
                cd.getOrDefault<bool>("writeToFile", false);
            } else if (sub == "recycleInteraction") {
                if (!transient_)
                    refuse("recycleInteraction", rel + ": recycleInteraction in a steady cloud is not supported yet");
                if (collision_ || mppicCloud_)
                    refuse("recycleInteraction",
                           rel + ": recycleInteraction with pair collisions or MPPIC is not supported yet");
                if (cd.getOrDefault<bool>("outputByInjectorId", false))
                    refuse("outputByInjectorId", rel + ": recycleInteraction outputByInjectorId is not supported yet");
                recycleFraction_ = cd.get<double>("recycleFraction");
                if (recycleFraction_ < 0 || recycleFraction_ > 1)
                    throw std::runtime_error(rel + ": recycleFraction must be in the range 0 to 1");
                // recyclePatches ((outlet inlet) ...)
                std::vector<std::string> w;
                for (const io::Token& t : cd.lookupStream("recyclePatches")) {
                    const std::string x = io::toString(io::TokenList{t});
                    if (x != "(" && x != ")") w.push_back(x);
                }
                if (w.empty() || w.size() % 2 != 0)
                    throw std::runtime_error(rel + ": recyclePatches ((outlet inlet) ...) expected");
                for (std::size_t k = 0; k < w.size(); k += 2) {
                    RecyclePair rp;
                    rp.out = w[k];
                    rp.in = w[k + 1];
                    label outIdx = -1;
                    for (std::size_t i = 0; i < np; ++i)
                        if (pm.patches[i].name == rp.out) outIdx = static_cast<label>(i);
                    if (outIdx < 0) throw std::runtime_error(rel + ": recyclePatches: no patch " + rp.out);
                    PatchRule& r = rulesHost_[static_cast<std::size_t>(outIdx)];
                    if (r.wall || r.constraint || r.transfer)
                        refuse("recyclePatches", rel + ": recycleInteraction from wall or constraint patch " + rp.out +
                                                     " is not supported yet");
                    if (r.recycle == 0) r.recycle = static_cast<int>(recycle_.size()) + 1;
                    rp.inlet.name = "recycleInteraction";
                    setPatchGeometry(rp.inlet, rel, "recycleInteraction", rp.in);
                    recycle_.push_back(std::move(rp));
                }
            } else {
                refuse("multiInteraction", rel + ": multiInteraction sub-model " + sub +
                                               " is not supported yet (standardWallInteraction, recycleInteraction)");
            }
            multiModels_.push_back(sub);
        }
        // RecycleInteraction sets keepParticle = true on every patch it does
        // not recycle from, so a standardWallInteraction escape before it
        // would keep the parcel.
        if (!md.getOrDefault<bool>("oneInteractionOnly", false) && multiModels_.size() == 2 &&
            multiModels_[0] == "standardWallInteraction")
            for (const PatchRule& r : rulesHost_)
                if (r.wall && r.handled && r.kind == 0)
                    refuse("multiInteraction", rel +
                                                   ": standardWallInteraction escape before recycleInteraction "
                                                   "(OpenFOAM then keeps the parcel) is not supported yet");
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
        const scalar urMaxL = !io::foundationDialect() && io::esiVersion() >= 2412
                                  ? static_cast<scalar>(cd.getOrDefault<double>("UrMax", 0.0))
                                  : scalar(0);
        // patchInteractionDataList: one entry per item, in order; a patch
        // takes the first item that names it.
        for (const io::Entry* e : list.entries()) {
            if (!e->isDict()) continue;
            const io::Dictionary& d = e->dict();
            const int group = static_cast<int>(groupNames_.size());
            groupNames_.push_back(e->keyword());
            const int kind = interactionKind(d.get<std::string>("type"), "localInteraction");
            // patchInteractionData: e and mu default to 1 and 0 for every type.
            const scalar ev = static_cast<scalar>(d.getOrDefault<double>("e", 1.0));
            const scalar muv = static_cast<scalar>(d.getOrDefault<double>("mu", 0.0));
            bool any = false;
            for (std::size_t i = 0; i < np; ++i) {
                if (!e->matches(pm.patches[i].name) && pm.patches[i].name != e->keyword()) continue;
                any = true;
                PatchRule& r = rulesHost_[i];
                if (r.handled) continue;
                if (io::foundationDialect() && r.constraint) {
                    // OpenFOAM 13/14 LocalInteraction: a constraint patch
                    // keeps its own behaviour unless the entry names its
                    // type in patchType (any other type is an error).
                    const std::string pt = d.getOrDefault<std::string>("patchType", "");
                    if (pt.empty()) continue;
                    if (pt != pm.patches[i].type)
                        refuse("patchType", rel + ": localInteraction patchType " + pt + " for patch " +
                                                pm.patches[i].name + " does not match its type " + pm.patches[i].type);
                }
                r.handled = 1;
                r.kind = kind;
                r.e = ev;
                r.mu = muv;
                r.urMax = urMaxL;
                r.group = group;
            }
            if (!any)
                io::notices().approximated(rel, "localInteractionCoeffs/patches/" + e->keyword(),
                                           "no patch matches " + e->keyword() + " (ignored, as in OpenFOAM)");
        }
        if (io::foundationDialect()) {
            // OpenFOAM 13/14 LocalInteraction keeps its counters per mesh
            // patch (the processor patches, which come last, excluded) and
            // writes them as lists of that size.
            foundationLocal_ = true;
            std::size_t nNP = np;
            while (nNP > 0 && (pm.patches[nNP - 1].type == "processor" || pm.patches[nNP - 1].type == "processorCyclic"))
                --nNP;
            groupNames_.clear();
            localActive_.assign(nNP, 0);
            for (std::size_t i = 0; i < nNP; ++i) {
                groupNames_.push_back(pm.patches[i].name);
                localActive_[i] = rulesHost_[i].handled ? 1 : 0;
                rulesHost_[i].group = static_cast<int>(i);
            }
        }
    } else if (pim != "none") {
        refuse("patchInteractionModel", rel + ": patch interaction model " + pim +
                                            " is not supported yet (standardWallInteraction, localInteraction, "
                                            "multiInteraction, none)");
    }
    interactionFile_.clear();
    if (pim == "standardWallInteraction" || pim == "localInteraction") {
        const io::Dictionary& cd = sm.subDict(pim + "Coeffs");
        if (cd.getOrDefault<bool>("writeToFile", false)) {
            if (!transient_) {
                io::notices().ignored(cd, "writeToFile",
                                      "the patch interaction file of a steady cloud is not written (OpenFOAM v1912 "
                                      "stops with \"File pointer not allocated\" at the second evolve)");
            } else {
                interactionFile_ =
                    case_.dir() + "/postProcessing/lagrangian/" + name_ + "/patchInteractionModel/" +
                    io::timeName(io::startTimeDir(case_.dataDir(), case_.control()).value, case_.control()) + "/" +
                    pim + ".dat";
                interactionHeader_ = false;
            }
        }
    }
    stickMass_.assign(groupNames_.size(), WriteSum{});
    escapeMass_.assign(groupNames_.size(), WriteSum{});
    stickN_.assign(groupNames_.size(), 0);
    escapeN_.assign(groupNames_.size(), 0);
    rules_.assign(rulesHost_);

    // Injection (the models' constructors run in dictionary order and the
    // size distributions of manualInjection draw from the cloud's random
    // numbers there).
    const io::Dictionary& inj = sm.subDict("injectionModels");
    for (const std::string& k : inj.keys()) readInjector(rel, k, inj.subDict(k));
    if (mppicCloud_) {
        mppic_ = std::make_unique<MPPIC>(dict, mesh_, rel, name_, g_, rnd_);
        if (foundation_) mppic_->setRandom13(&rnd13_);
        if (parallel::active()) mppic_->setProcessorPatches(procPatches_);
    }
}

bool KinematicCloud::exactSources() const {
    // Cloud radiation and the coal models accumulate their sources in
    // order (exact sums).
    const bool thermoCloud = reacting_.kind != CloudKind::kinematic;
    return coupled_ && thermoCloud &&
           (reacting_.radiation || reacting_.kind == CloudKind::thermo || reacting_.kind == CloudKind::heterogeneous ||
            (reacting_.kind == CloudKind::reactingMultiphase &&
             (reacting_.coal.devol != 0 || reacting_.coal.surface != 0)));
}

bool KinematicCloud::breakupDraws() const {
    return reacting_.kind != CloudKind::kinematic && reacting_.spray &&
           (reacting_.breakup == 2 || reacting_.breakup == 6 || reacting_.atomization == 2);
}

bool KinematicCloud::sequentialMove(bool correct) const {
    // One thread moves the parcels in order (OpenFOAM's), adding their
    // sources to the cells as it goes, when the carrier a parcel sees
    // includes the sources of the parcels before it
    // (cellValueSourceCorrection), when the parcels draw random numbers
    // (stochasticDispersionRAS, breakup), for steady clouds (whose parcels
    // cross too many cells for the per-parcel source slots) and when the
    // sources are summed in order (radiation, coal).
    if (correct) return false;
    const bool thermoCloud = reacting_.kind != CloudKind::kinematic;
    const bool kids = thermoCloud && reacting_.spray && (reacting_.breakup == 5 || reacting_.breakup == 6);
    // splashBai draws random numbers too (ThermoSurfaceFilm on a film), and
    // flux cloud functions sum the crossings in parcel order.
    const bool splash = film_.interaction == 2 && film_.patch >= 0;
    return (coupled_ && cellValueSourceCorrection_ && !parallelCorrection_) || dispersion_ || breakupDraws() || kids ||
           splash || (coupled_ && !transient_) || exactSources() || !fluxFns_.empty();
}

void KinematicCloud::move(ParcelArrays& P, scalar trackTime, bool injection, bool correct,
                          const Array<scalar>* trackTimes) {
    // A sequential move runs on the host (mem::HostScope; CUDA builds): one
    // CPU core moves the parcels in order far faster than one GPU thread.
    mem::HostScope onHost(sequentialMove(correct) && P.size() > 0);
    const int kPostHits = postSlots_, kTrackHits = trackSlots_, kWallHits = wallSlots_, kCollectHits = collectSlots_;
    const label n = P.size();
    if (n == 0) return;
    const TrackMeshView m = onHost.active() ? mesh_.hostView() : mesh_.view();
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
    scalar* dvMass = nullptr;
    scalar* srMass = nullptr;
    label* ccP = nullptr;
    const scalar* m0P = nullptr;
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
        RK.updateRhoAndVol = r.updateRhoAndVol;
        RK.rhoCell = rho_->data();
        RK.heatTransfer = r.heatTransfer;
        RK.integT = r.integT;
        RK.nY = r.nY();
        RK.idG = r.idGas;
        RK.idL = r.idLiquid;
        RK.idS = r.idSolid;
        RK.thermoCp13 = r.thermoCp13;
        RK.thermoLiqN = static_cast<int>(r.thermoLiquidY13.size());
        for (std::size_t k = 0; k < r.thermoLiquidY13.size(); ++k) RK.thermoLiqY[k] = r.thermoLiquidY13[k];
        RK.cpEffAtT0 = foundation_ && r.kind == CloudKind::reactingMultiphase;
        RK.massFromPhases = foundation_;
        RK.small = foundation_ || io::foundationLibraries() ? std::numeric_limits<double>::epsilon() : kThermoSmall;
        const bool multiLayout = r.kind == CloudKind::reactingMultiphase || r.kind == CloudKind::heterogeneous;
        if (multiLayout) {
            RK.offG = r.phaseOffset(r.idGas);
            RK.offL = r.phaseOffset(r.idLiquid);
            RK.offS = r.phaseOffset(r.idSolid);
            RK.nG = static_cast<int>(r.phases[static_cast<std::size_t>(r.idGas)].names.size());
            RK.nS = static_cast<int>(r.phases[static_cast<std::size_t>(r.idSolid)].names.size());
            if (RK.nG > kMaxSrcM || RK.nS > kMaxSolids)
                throw std::runtime_error("cloud " + name_ + ": too many gas or solid parcel components");
            // Gas components are carrier species (phaseProperties::setCarrierIds).
            const CompositionPhase& gp = r.phases[static_cast<std::size_t>(r.idGas)];
            for (int k = 0; k < RK.nG; ++k) {
                RK.gidG[k] = gp.carrierIds[static_cast<std::size_t>(k)];
                if (RK.gidG[k] < 0)
                    refuse("compositionModel", "cloud " + name_ + ": gas component " +
                                                   gp.names[static_cast<std::size_t>(k)] + " is not a carrier specie");
            }
            for (std::size_t k = 0; k < r.solids.size(); ++k) RK.sol[k] = r.solids[k];
            RK.coal = r.coal;
            RK.het = r.hetero;
            RK.offF = RK.offS + RK.nS;
        }
        RK.radiation = r.radiation;
        if (r.radiation) {
            if (!G_) throw std::logic_error("cloud " + name_ + ": radiation needs the incident radiation G");
            RK.epsilon0 = r.epsilon0;
            RK.sigma = sigma_;
            RK.G = G_->data();
        }
        RK.nL = r.idLiquid >= 0 ? static_cast<int>(r.phases[static_cast<std::size_t>(r.idLiquid)].names.size()) : 0;
        RK.spray = r.spray;
        RK.bird = r.heatTransfer && r.bird;
        RK.rm = r.ranzMarshall;
        if (RK.bird && r.idLiquid >= 0) {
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
        RK.TABComega = r.TABComega;
        RK.TABCmu = r.TABCmu;
        RK.TABtwoWeCrit = r.TABtwoWeCrit;
        RK.smdMethod = r.smdMethod;
        RK.ETABk1 = r.ETABk1;
        RK.ETABk2 = r.ETABk2;
        RK.ETABWeTransition = r.ETABWeTransition;
        RK.ETABAWe = r.ETABAWe;
        RK.PEB1 = r.PEB1;
        RK.PEB2 = r.PEB2;
        RK.KHB0 = r.KHB0;
        RK.KHB1 = r.KHB1;
        RK.KHCtau = r.KHCtau;
        RK.KHCRT = r.KHCRT;
        RK.KHmsLimit = r.KHmsLimit;
        RK.KHWeberLimit = r.KHWeberLimit;
        for (int i = 0; i < 29; ++i) RK.SHF[i] = r.SHF[i];
        RK.avgParcelMass = averageParcelMass_;
        RK.atomization = r.atomization;
        RK.BSB = r.BSB;
        RK.BSangle = r.BSangle;
        RK.LISACl = r.LISACl;
        RK.LISAcTau = r.LISAcTau;
        RK.LISAExp = r.LISAExp;
        for (int k = 0; k < 3; ++k) RK.LISADir[k] = r.LISADir[k];
        RK.LISASmd = r.LISASmd;
        if (r.atomization != 0) {
            // InjectionModelList timeStart/timeEnd and the cone nozzles'
            // flow-rate profiles.
            if (injectors_.size() > static_cast<std::size_t>(ReactingKernel::kMaxInj))
                refuse("atomizationModel", "cloud " + name_ + ": atomization with more than " +
                                               std::to_string(ReactingKernel::kMaxInj) + " injectors");
            std::vector<double> xs, ys;
            double soi = 1e15, tEnd = -1e15;
            RK.nInj = static_cast<int>(injectors_.size());
            for (std::size_t j = 0; j < injectors_.size(); ++j) {
                const Injector& in = injectors_[j];
                if (in.type != 2)
                    refuse("atomizationModel", "cloud " + name_ + ": atomization needs coneNozzleInjection injectors");
                soi = soi < in.SOI ? soi : in.SOI;
                tEnd = tEnd > in.SOI + in.duration ? tEnd : in.SOI + in.duration;
                RK.injOff[j] = static_cast<int>(xs.size());
                RK.injN[j] = static_cast<int>(in.flowRateProfile.x.size());
                RK.injTable[j] = in.flowRateProfile.table ? 1 : 0;
                RK.injC[j] = in.flowRateProfile.c;
                RK.injDur[j] = in.duration;
                xs.insert(xs.end(), in.flowRateProfile.x.begin(), in.flowRateProfile.x.end());
                ys.insert(ys.end(), in.flowRateProfile.y.begin(), in.flowRateProfile.y.end());
            }
            if (xs.empty()) {
                xs.push_back(0);
                ys.push_back(0);
            }
            if (injTabX_.size() != static_cast<label>(xs.size())) {
                injTabX_.assign(xs);
                injTabY_.assign(ys);
            }
            RK.injX = injTabX_.data();
            RK.injY = injTabY_.data();
            RK.soi = soi;
            RK.tEnd = tEnd;
            RK.curTime = curTime_;
            RK.pAmbient = pAmbient_;
        }
        RK.Cb = r.Cb;
        RK.Cstrip = r.Cstrip;
        RK.Cs = r.Cs;
        if (coupled_ && r.kind != CloudKind::thermo) {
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
            // Heterogeneous parcels give the carrier no components (only
            // the reaction's O2, as source events).
            const int nl =
                r.kind == CloudKind::heterogeneous
                    ? 0
                    : gids(r.kind == CloudKind::reactingMultiphase ? r.idLiquid : 0, RK.gidL, thermo::kMaxLiquids);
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
        if (multiLayout) {
            if (parcelDevol_.size() != n) parcelDevol_.resize(n);
            if (parcelSurface_.size() != n) parcelSurface_.resize(n);
            dvMass = parcelDevol_.data();
            srMass = parcelSurface_.data();
            ccP = P.canCombust.data();
            m0P = P.mass0.data();
        }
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
    // OpenFOAM v2412: the MPPIC damping and packing corrections inside each
    // tracking step (KinematicParcel::calcUCorrection), from the fields of
    // the step's start (prepareV2412).
    const MppicCorrView mpc = (!correct && mppicV2412()) ? mppic_->view2412() : MppicCorrView{};
    // v2412 keeps each parcel's last correction (KinematicParcel::UCorrect_,
    // written with the parcels).
    if (mpc.on() && P.UCorrect.size() != n) P.UCorrect.resize(n);
    Vec3* UCw = mpc.on() ? P.UCorrect.data() : nullptr;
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
    // OpenFOAM 13 MomentumCloud::patchData: the wall's tangential velocity
    // from U only on a static mesh.
    const bool wallVel = wallVel_ && !(foundation_ && mesh_.moving());
    const Vec3* wU1 = wallVel ? wallU1_.data() : nullptr;
    const Vec3* wU0 = wallVel ? wallU0_.data() : nullptr;
    const char* wFix = wallVel ? wallFix_.data() : nullptr;
    label* wHit = wallVel ? wallHit_.data() : nullptr;
    const scalar meshDt = static_cast<scalar>(meshDeltaT_);
    // ReynoldsNumber/WeberNumber/...: each parcel's last carrier values.
    scalar* lcP = nullptr;
    if (numbersOn() && !correct) {
        lastCarrier_.resize(kLastCarrier * n);
        if (n > 0) {
            scalar* l = lastCarrier_.data();
            parallel_for(n, VELA_HD_LAMBDA(label i) { l[kLastCarrier * i + kLastCarrier - 1] = 0; });
            lcP = l;
        }
    }
    const scalar* rc = rho_->data();
    const Vec3* uc = U_->data();
    const scalar* mc = mu_->data();
    const scalar* rp = rhoP_ ? rhoP_->data() : nullptr;
    const Vec3* up = UP_ ? UP_->data() : nullptr;
    const scalar* mp = muP_ ? muP_->data() : nullptr;
    const int iR = interpRho_, iU = interpU_, iM = interpMu_, integ = integration_;
    const int dragModel = dragModel_;
    const scalar tomSigma = tomiyamaSigma_;
    // OpenFOAM's small in the analytical integrator (OpenFOAM 13/14: the
    // machine epsilon).
    const double velSmall = foundation_ || io::foundationLibraries() ? std::numeric_limits<double>::epsilon() : 1e-15;
    const int tomCont = tomiyamaContamination_;
    const bool grav = gravity_;
    const bool iface = interface_;
    const scalar ifaceC = interfaceC_;
    const int iGA = interpGradAlpha_;
    if (iface && (!gradAlphaC_ || (iGA == 1 && !gradAlphaP_)))
        throw std::logic_error("cloud " + name_ + ": the interface force's grad(alpha (1 - alpha)) is not set");
    const Vec3* gac = iface ? gradAlphaC_->data() : nullptr;
    const Vec3* gap = iface && iGA == 1 ? gradAlphaP_->data() : nullptr;
    FieldForces ffK;
    ffK.pressureGradient = pressureGradient_;
    ffK.virtualMass = virtualMass_;
    ffK.Cvm = virtualMassC_;
    ffK.lift = lift_;
    ffK.a = nonSphere_[0];
    ffK.b = nonSphere_[1];
    ffK.c = nonSphere_[2];
    ffK.d = nonSphere_[3];
    const Vec3* duC = pressureGradient_ || virtualMass_ ? DUcDtC_.data() : nullptr;
    const Vec3* duP = duC && interpDUcDt_ == 1 ? DUcDtP_.data() : nullptr;
    const Vec3* cuC = lift_ ? curlUcC_.data() : nullptr;
    const Vec3* cuP = cuC && interpCurlUc_ == 1 ? curlUcP_.data() : nullptr;
    const scalar* alc = alphac_ ? alphac_->data() : nullptr;
    const Vec3 g = g_;
    const scalar maxCo = maxCo_, rhoMin = rhoMin_;
    const scalar sfEnd = sfEnd_;
    const int nGD = mesh_.nGeometricD();
    const int gd0 = mesh_.geometricD()[0], gd1 = mesh_.geometricD()[1], gd2 = mesh_.geometricD()[2];
    const Vec3 mid = mesh_.boundsMidpoint();
    label* failed = failed_.data();
    parallel_for(1, VELA_HD_LAMBDA(label) { failed[0] = failed[1] = failed[2] = 0; });
    const scalar* tts = trackTimes ? trackTimes->data() : nullptr;
    // Sequential moves (sequentialMove: one thread, the parcels in order)
    // add their sources to the cells as they go (live).
    const bool cvsc = coupled && cellValueSourceCorrection_ && !correct;
    const bool disp = dispersion_ && !correct;
    const bool brkRnd = breakupDraws() && !correct;
    const bool atomPos = thermoCloud && reacting_.spray && reacting_.atomization != 0;
    // Breakup that adds child parcels (ReitzKHRT): one thread, the children
    // recorded in creation order and moved after the parents.
    // ThermoSurfaceFilm: parcels hitting the film's patch; splashBai draws
    // random numbers and adds splash parcels (one thread, children as for
    // the breakup).
    const bool filmK = film_.interaction >= 0 && film_.patch >= 0 && !correct;
    const bool filmSplash = filmK && film_.interaction == 2;
    const bool kids =
        (thermoCloud && reacting_.spray && (reacting_.breakup == 5 || reacting_.breakup == 6) && !correct) ||
        filmSplash;
    const label childCap = kids ? n * (filmSplash ? film_.parcelsPerSplash : 1) + 256 : 0;
    if (kids) {
        childCount_.assign(std::vector<label>{0});
        if (childParent_.size() < childCap) {
            childParent_.resize(childCap);
            childState_.resize(childCap);
            childU_.resize(childCap);
            childT_.resize(childCap);
            childCp_.resize(childCap);
            childRho_.resize(childCap);
            childD_.resize(childCap);
            childNp_.resize(childCap);
            childMass0_.resize(childCap);
            childAge_.resize(childCap);
        }
        if (childY_.size() < childCap * P.nY) childY_.resize(childCap * P.nY);
        if (childSp_.size() < childCap * kSprayFields) childSp_.resize(childCap * kSprayFields);
    }
    label* cCount = kids ? childCount_.data() : nullptr;
    label* cPar = kids ? childParent_.data() : nullptr;
    TrackState* cSt = kids ? childState_.data() : nullptr;
    Vec3* cU = kids ? childU_.data() : nullptr;
    scalar* cT = kids ? childT_.data() : nullptr;
    scalar* cCp = kids ? childCp_.data() : nullptr;
    scalar* cRho = kids ? childRho_.data() : nullptr;
    scalar* cD = kids ? childD_.data() : nullptr;
    scalar* cNp = kids ? childNp_.data() : nullptr;
    scalar* cM0 = kids ? childMass0_.data() : nullptr;
    scalar* cY = kids ? childY_.data() : nullptr;
    scalar* cSp = kids ? childSp_.data() : nullptr;
    scalar* cAge = kids ? childAge_.data() : nullptr;
    // The film's patch data and the per-parcel film hits.
    if (filmK && filmFace_.size() < n) {
        filmFace_.resize(n);
        filmMass_.resize(n);
        filmPres_.resize(n);
        filmEnergy_.resize(n);
        filmMom_.resize(n);
    }
    label* fFace = filmK ? filmFace_.data() : nullptr;
    scalar* fMass = filmK ? filmMass_.data() : nullptr;
    scalar* fPres = filmK ? filmPres_.data() : nullptr;
    scalar* fEn = filmK ? filmEnergy_.data() : nullptr;
    Vec3* fMom = filmK ? filmMom_.data() : nullptr;
    const label* fKOfB = filmK ? filmKOfB_.data() : nullptr;
    const int fInt = film_.interaction;
    const scalar* fDelta = filmK ? filmDelta_.data() : nullptr;
    const Vec3* fUw = filmK ? filmUw_.data() : nullptr;
    const Vec3* fNf = filmK ? filmNf_.data() : nullptr;
    const Vec3* fCf = filmK ? filmCf_.data() : nullptr;
    const double fDeltaWet = film_.deltaWet, fAdry = film_.Adry, fAwet = film_.Awet, fCfc = film_.Cf;
    // v2412 KinematicSurfaceFilm::splashInteraction (finite-area and region
    // films alike): optional dMinSplash/dMaxSplash, and coeff1 sums from the
    // second parcel. Its dry/wet splash absorptions go through
    // KinematicSurfaceFilm::absorbInteraction, which gives the film no
    // energy (v1912's ThermoSurfaceFilm gave mass*hs).
    const bool fV2412 = filmK && (film_.areaFilm || (!film_.of13 && io::v2412Dialect()));
    const double fDMinS = fV2412 ? film_.dMinSplash : -1.0, fDMaxS = fV2412 ? film_.dMaxSplash : -1.0;
    const int fPps = film_.parcelsPerSplash;
    const bool fOf13 = filmK && film_.of13;
    // OpenFOAM 13 MomentumParcel::move limits the fraction as
    // maxCo/min(max(|s|/l, rootSmall), rootGreat) (v1912: maxCo l/max(small l, |s|)).
    const bool maxCo13 = foundation_;
    const thermo::LiquidMixtureView* fLiq = filmSplash || fOf13 ? liquidView_.data() : nullptr;
    const scalar* fPc = filmSplash || fOf13 ? pc_->data() : nullptr;
    const scalar* fM0 = filmSplash && P.mass0.size() == n ? P.mass0.data() : nullptr;
    const scalar childY0 = static_cast<scalar>(reacting_.y0), childYDot0 = static_cast<scalar>(reacting_.yDot0);
    const bool seq = sequentialMove(correct);
    const bool live = seq && coupled;
    const scalar* Vc = cvsc ? cellV_.data() : nullptr;
    Vec3* utS = live ? UTrans_.data() : nullptr;
    scalar* ucS = live ? UCoeff_.data() : nullptr;
    const bool seqT = live && thermoCloud;
    if (disp && (!kc_ || !epsc_))
        throw std::logic_error("cloud " + name_ + ": the carrier turbulence (k, epsilon) is not set");
    const scalar* kcP = disp ? kc_->data() : nullptr;
    const scalar* epP = disp ? epsc_->data() : nullptr;
    const bool gradDisp = disp && gradientDispersion_;
    if (gradDisp && !gradkc_)
        throw std::logic_error("cloud " + name_ + ": grad(k) of the carrier turbulence is not set");
    const Vec3* gkP = gradDisp ? gradkc_->data() : nullptr;
    const int nSolD = mesh_.nSolutionD();
    if (disp) {
        if (P.UTurb.size() != n || P.tTurb.size() != n)
            throw std::logic_error("cloud " + name_ + ": parcel dispersion state missing");
    }
    const bool rndK = disp || brkRnd || filmSplash;
    // OpenFOAM 13's splashBai draws from the cloud's generator (rnd13_).
    const bool rnd13K = filmSplash && film_.of13;
    if (rnd13K && (disp || brkRnd))
        throw std::logic_error("cloud " + name_ + ": cloudFilmTransfer splashBai with dispersion or breakup");
    if (rnd13K) {
        CloudRandom r;
        r.setState(rnd13_.state());
        rndDevice_.assign(std::vector<CloudRandom>{r});
    } else if (rndK) {
        rndDevice_.assign(std::vector<CloudRandom>{rnd_});
    }
    CloudRandom* rndD = rndK ? rndDevice_.data() : nullptr;
    // OpenFOAM 13 dispersion draws from the cloud's generator and its
    // standard normal (MomentumCloud rndGen, stdNormal).
    const bool disp13 = disp && foundation_;
    if (disp13) rnd13Device_.assign(std::vector<Random13>{rnd13_, stdNormal13_});
    Random13* r13D = disp13 ? rnd13Device_.data() : nullptr;
    Vec3* UTurbP = disp ? P.UTurb.data() : nullptr;
    scalar* tTurbP = disp ? P.tTurb.data() : nullptr;
    scalar* hsS = seqT ? hsTrans_.data() : nullptr;
    scalar* hcS = seqT ? hsCoeff_.data() : nullptr;
    scalar* rtS = seqT ? rhoTrans_.data() : nullptr;
    const int* mGid = seqT ? srcMGid_.data() : nullptr;
    // cellValueSourceCorrection reads the sources: the live sums (in order),
    // or with the parallel option the sums at the start of the move (no
    // parcel writes them during a parallel move).
    const bool cvscT = cvsc && thermoCloud;
    const Vec3* utR = cvsc ? UTrans_.data() : nullptr;
    const scalar* hsR = cvscT ? hsTrans_.data() : nullptr;
    const scalar* rtR = cvscT ? rhoTrans_.data() : nullptr;
    const int nCarrR = cvscT ? static_cast<int>(nCarrier_) : 0;
    // Parallel option: a parcel of rank r among the N parcels starting in
    // its cell (in parcel order) also sees r/N of the cell's sources of the
    // last step, an estimate of what the parcels before it add.
    const label nCellsR = mesh_.mesh().nCells;
    const bool parCorr = cvsc && !seq && parallelCorrection_ && prevUTrans_.size() == nCellsR;
    if (parCorr) {
        const TrackState* stC = P.state.data();
        detail::deviceBuckets(
            n, nCellsR, VELA_LAMBDA(label k) { return stC[k].cell; }, rankOff_, rankList_, rankFill_, rankTot_);
        if (rankFrac_.size() < n) rankFrac_.resize(n);
        const label* ro = rankOff_.data();
        const label* rl = rankList_.data();
        scalar* rf = rankFrac_.data();
        parallel_for(
            nCellsR, VELA_LAMBDA(label c) {
                const label b = ro[c], nIn = ro[c + 1] - b;
                for (label k = 0; k < nIn; ++k) rf[rl[b + k]] = scalar(k) / scalar(nIn);
            });
    }
    const scalar* rankF = parCorr ? rankFrac_.data() : nullptr;
    const Vec3* prU = parCorr ? prevUTrans_.data() : nullptr;
    const scalar* prHs = parCorr && cvscT && prevHsTrans_.size() > 0 ? prevHsTrans_.data() : nullptr;
    const scalar* prRt = parCorr && cvscT && prevRhoTrans_.size() > 0 ? prevRhoTrans_.data() : nullptr;
    const bool radSrc = seqT && reacting_.radiation;
    if (radSrc && radAreaP_.size() != mesh_.mesh().nCells) resetRadiationSources();
    scalar* raS = radSrc ? radAreaP_.data() : nullptr;
    scalar* rtS4 = radSrc ? radT4_.data() : nullptr;
    scalar* ratS = radSrc ? radAreaPT4_.data() : nullptr;
    const int kindK = int(reacting_.kind);
    const label nCellsK = mesh_.mesh().nCells;
    // patchPostProcessing: each parcel's hits of the selected patches (the
    // parcel state when it reaches the face), and whether any patch was hit.
    const bool postRec = postHitsOn() && !predicting_;
    if (postRec && (postHitN_.size() < n || postHit_.size() < n * kPostHits)) {
        postHitN_.resize(n);
        postHit_.resize(n * kPostHits);
        postHitY_.resize(n * kPostHits * (nYp > 0 ? nYp : 1));
    }
    label* phN = postRec ? postHitN_.data() : nullptr;
    PostHit* phR = postRec ? postHit_.data() : nullptr;
    scalar* phY = postRec ? postHitY_.data() : nullptr;
    const char* phSel = postRec ? postSel_.data() : nullptr;
    label* phAny = postRec ? postAny_.data() : nullptr;
    const label* ccAll = postRec && P.canCombust.size() == n ? P.canCombust.data() : nullptr;
    const scalar* phAge = P.age.data();
    if (phAny) parallel_for(1, VELA_HD_LAMBDA(label) { phAny[0] = 0; });
    // particleTracks: the parcels' running face counts (by origId) and the
    // samples of this move.
    const bool trRec = tracksFn_ && !correct && !predicting_ && (transient_ || steadyWrite_);
    if (trRec) {
        if (trN_.size() < n || trRec_.size() < n * kTrackHits) {
            trN_.resize(n);
            trRec_.resize(n * kTrackHits);
            trY_.resize(n * kTrackHits * (nYp > 0 ? nYp : 1));
        }
        const auto oid = P.origId.toHost();
        const auto opr = P.origProc.toHost();
        std::vector<label> c0(static_cast<std::size_t>(n));
        for (label k = 0; k < n; ++k) {
            // v1912 faceHitCounter_: by (origProc, origId), per processor.
            const auto it =
                tracksFn_->count.find(pairKey(opr[static_cast<std::size_t>(k)], oid[static_cast<std::size_t>(k)]));
            c0[static_cast<std::size_t>(k)] = it == tracksFn_->count.end() ? 0 : it->second;
        }
        trCount_.assign(c0);
    }
    // facePostProcessing: the zone faces each parcel crosses in this move
    // and its mass then (mass*nParticle), kFaceHits slots per parcel.
    const bool fpRec = !faceFns_.empty() && !correct && !predicting_ && transient_;
    if (fpRec && fhN_.size() < n) {
        fhN_.resize(n);
        fhFace_.resize(n * kFaceHits);
        fhMass_.resize(n * kFaceHits);
    }
    label* fhN = fpRec ? fhN_.data() : nullptr;
    label* fhF = fpRec ? fhFace_.data() : nullptr;
    scalar* fhM = fpRec ? fhMass_.data() : nullptr;
    const char* fSel = fpRec ? faceSel_.data() : nullptr;
    // voidFraction (postMove): live into theta_ for sequential moves, else
    // kSourceSlots slots per parcel (cell, dt*nParticle*volume).
    const bool vfRec = voidFraction_ && !correct && !predicting_;
    const bool vfLive = vfRec && seq;
    if (vfRec && theta_.size() != mesh_.mesh().nCells) theta_.assign(std::vector<scalar>(mesh_.mesh().nCells, 0));
    if (vfRec && !vfLive && vfN_.size() < n) {
        vfN_.resize(n);
        vfCell_.resize(n * kSourceSlots);
        vfVal_.resize(n * kSourceSlots);
    }
    // Flux cloud functions (OpenFOAM 13), summed live (sequential move).
    const bool flxRec = !fluxFns_.empty() && !correct && !predicting_ && seq;
    const int nFlx = flxRec ? static_cast<int>(fluxFns_.size()) : 0;
    const label nPolyF = mesh_.mesh().nFaces();
    if (flxRec && fluxAcc_.size() != static_cast<label>(nFlx) * nPolyF) {
        fluxAcc_.assign(std::vector<scalar>(static_cast<std::size_t>(nFlx) * static_cast<std::size_t>(nPolyF), 0));
    }
    scalar* flx = flxRec ? fluxAcc_.data() : nullptr;
    int flxKind[3] = {0, 0, 0};
    for (int q = 0; q < nFlx && q < 3; ++q) flxKind[q] = fluxFns_[std::size_t(q)].kind;
    const scalar dtFlx = static_cast<scalar>(evolveDeltaT_ > 0 ? evolveDeltaT_ : trackTime);
    scalar* vfT = vfLive ? theta_.data() : nullptr;
    label* vfN = vfRec && !vfLive ? vfN_.data() : nullptr;
    label* vfC = vfN ? vfCell_.data() : nullptr;
    scalar* vfV = vfN ? vfVal_.data() : nullptr;
    // particleErosion / patchCollisionDensity (postPatch).
    const bool whRec = (erosionOn_ || collisionDensityOn_) && !correct && !predicting_;
    if (whRec && (whN_.size() < n || whFace_.size() < n * kWallHits)) {
        whN_.resize(n);
        whFace_.resize(n * kWallHits);
        whQ_.resize(n * kWallHits);
        whC_.resize(n * kWallHits);
    }
    label* whN = whRec ? whN_.data() : nullptr;
    label* whF = whRec ? whFace_.data() : nullptr;
    scalar* whQ = whRec ? whQ_.data() : nullptr;
    char* whCnt = whRec ? whC_.data() : nullptr;
    const char* whSel = whRec ? whSel_.data() : nullptr;
    const bool cdOn = collisionDensityOn_;
    const scalar erP = static_cast<scalar>(erosionP_), erPsi = static_cast<scalar>(erosionPsi_),
                 erK = static_cast<scalar>(erosionK_), cdMin = static_cast<scalar>(cdMinSpeed_);
    // particleCollector (postMove): the sub-steps that may cross a
    // collector plane, kCollectHits slots per parcel.
    const bool pcRec = !collectors_.empty() && !correct && !predicting_;
    if (pcRec && (pcN_.size() < n || pcHit_.size() < n * kCollectHits)) {
        pcN_.resize(n);
        pcHit_.resize(n * kCollectHits);
    }
    label* pcN = pcRec ? pcN_.data() : nullptr;
    CollectHit* pcH = pcRec ? pcHit_.data() : nullptr;
    const label nPcPlanes = pcRec ? pcPlaneP_.size() : 0;
    const Vec3* pcPP = pcRec ? pcPlaneP_.data() : nullptr;
    const Vec3* pcPN = pcRec ? pcPlaneN_.data() : nullptr;
    const label* tidP = pcRec ? P.typeId.data() : nullptr;
    // particleZoneInfo (postMove): the sub-steps ending in a zone cell,
    // kSourceSlots slots per parcel.
    const bool zRec = !zoneFns_.empty() && !correct;
    if (zRec && (zN_.size() < n || zHit_.size() < n * kSourceSlots)) {
        zN_.resize(n);
        zHit_.resize(n * kSourceSlots);
    }
    label* zN = zRec ? zN_.data() : nullptr;
    ZoneHit* zH = zRec ? zHit_.data() : nullptr;
    const unsigned* zMask = zRec ? zoneMask_.data() : nullptr;
    const label* zOid = zRec ? P.origId.data() : nullptr;
    const label* zOpr = zRec ? P.origProc.data() : nullptr;
    label* trC = trRec ? trCount_.data() : nullptr;
    label* trNp = trRec ? trN_.data() : nullptr;
    PostHit* trR = trRec ? trRec_.data() : nullptr;
    scalar* trYp = trRec ? trY_.data() : nullptr;
    const label trInt = trRec ? tracksFn_->interval : 1, trMax = trRec ? tracksFn_->maxSamples : 0;
    const label* ccAll2 = trRec && P.canCombust.size() == n ? P.canCombust.data() : nullptr;
    parallel_for(
        seq ? 1 : n, VELA_HD_LAMBDA(label j) {
            for (label i = seq ? 0 : j; i < (seq ? n : j + 1); ++i) {
                const scalar tTime = tts ? tts[i] : trackTime;
                if (phN) phN[i] = 0;
                if (trNp) trNp[i] = 0;
                if (fhN) fhN[i] = 0;
                if (vfN) vfN[i] = 0;
                if (zN) zN[i] = 0;
                if (whN) whN[i] = 0;
                if (pcN) pcN[i] = 0;
                fate[i] = 0;
                sysEsc[i] = 0;
                swp[i] = 0;
                if (fFace) fFace[i] = -1;
                // The sub-model masses of this move (none for a parcel
                // removed before it).
                if (pcMass) pcMass[i] = 0;
                if (dvMass) {
                    dvMass[i] = 0;
                    srMass[i] = 0;
                }
                if (!keep[i]) continue;
                TrackState s = st[i];
                Vec3 Up = U[i];
                // tpCorrectTrack: the parcel moves with (1 - stepFraction)
                // UCorrect; the stepFraction is 0 here except for a parcel
                // that has just changed processor.
                const Vec3 U0 = Up;
                const scalar f0 = s.stepFraction;
                if (correct) Up = (scalar(1) - f0) * UCorr[i];
                scalar d = dP[i], rhoP = rhoPcl[i];
                scalar Tpar = thermoCloud ? Tp[i] : scalar(0), Cppar = thermoCloud ? Cpp[i] : scalar(0);
                if (thermoCloud) pcMass[i] = 0;
                if (dvMass) {
                    dvMass[i] = 0;
                    srMass[i] = 0;
                }
                label ccPar = ccP ? ccP[i] : 0;
                bool isActive = active[i] != 0;
                bool keepP = true;
                bool ok = true;
                bool atomBad = false;
                label nSysEsc = 0;
                int nSrc = 0;
                const scalar np0 = nPcl[i];
                scalar npCur = np0;  // spray parcels: breakup changes nParticle
                // Flux::accumulate: sign (owner == isPre ? 1 : -1) dPhi/deltaT.
                const auto flux = [&](bool isPre) {
                    const scalar vol = kPi / 6 * (d * d * d);
                    const scalar sg = (m.owner[s.face] == s.cell) == isPre ? scalar(1) : scalar(-1);
                    for (int q = 0; q < nFlx; ++q) {
                        const scalar dPhi = flxKind[q] == 0   ? npCur
                                            : flxKind[q] == 1 ? npCur * vol
                                                              : npCur * (rhoP * vol);
                        flx[static_cast<std::size_t>(q) * nPolyF + s.face] += sg * dPhi / dtFlx;
                    }
                };
                for (int iter = 0; keepP && s.stepFraction < sfEnd && iter < 1000000; ++iter) {
                    // CloudFunctionObjectList::postFace (Flux: boundary faces only).
                    if (flx && isActive && onFace(s) && onBoundaryFace(m, s)) flux(false);
                    const scalar sfrac = s.stepFraction;
                    const Vec3 pcStart = pcN ? position(m, s) : Vec3{};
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
                    scalar f = sfEnd - s.stepFraction;
                    f = f < maxCo ? f : maxCo;
                    if (maxCo13) {
                        // rootSmall = sqrt(DBL_EPSILON) = 2^-26, rootGreat = 2^26.
                        const scalar ms = std::sqrt(dotOF(sv, sv));
                        scalar r = ms / l;
                        r = r > scalar(1.4901161193847656e-08) ? r : scalar(1.4901161193847656e-08);
                        r = r < scalar(67108864.0) ? r : scalar(67108864.0);
                        const scalar lim = maxCo / r;
                        f = f < lim ? f : lim;
                    } else {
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
                        if (disp) {
                            // calcDispersion: StochasticDispersionRAS::update
                            const scalar cps = scalar(0.16432);
                            const scalar kk = kcP[s.cell];
                            const scalar ep = epP[s.cell] + kRootVSmallS;
                            Vec3 UT = UTurbP[i];
                            scalar tT = tTurbP[i];
                            const Vec3 ur = (Up - Uc) - UT;
                            const scalar UrelMag = std::sqrt(dotOF(ur, ur));
                            const scalar a1 = kk / ep;
                            const scalar a2 = cps * std::pow(kk, scalar(1.5)) / ep / (UrelMag + kTrackSmall);
                            const scalar tTurbLoc = a1 < a2 ? a1 : a2;
                            if (dt < tTurbLoc) {
                                tT += dt;
                                if (tT > tTurbLoc) {
                                    tT = 0;
                                    const scalar sigma = std::sqrt(2 * kk / scalar(3.0));
                                    CloudRandom& rg = rndD[0];
                                    if (gradDisp) {
                                        // GradientDispersionRAS: along -grad(k), a
                                        // signed normal sample in 2-D (no 'hole'
                                        // at the axis), its magnitude in 3-D.
                                        const Vec3 gk = gkP[s.cell];
                                        const scalar gm = std::sqrt(dotOF(gk, gk));
                                        const scalar gd = gm + kTrackSmall;
                                        const Vec3 dir{-gk.x / gd, -gk.y / gd, -gk.z / gd};
                                        const scalar gn = scalar(r13D ? standardNormal13(r13D[1]) : rg.GaussNormal());
                                        const scalar fac = nSolD == 2 ? gn : (gn < 0 ? -gn : gn);
                                        UT = (sigma * fac) * dir;
                                    } else {
                                        const scalar theta = scalar(r13D ? r13D[0].scalar01() : rg.sample01()) *
                                                             scalar(2 * 3.14159265358979323846);
                                        const scalar u = 2 * scalar(r13D ? r13D[0].scalar01() : rg.sample01()) - 1;
                                        const scalar a = std::sqrt(1 - u * u);
                                        const Vec3 dir{a * std::cos(theta), a * std::sin(theta), u};
                                        const scalar gn = scalar(r13D ? standardNormal13(r13D[1]) : rg.GaussNormal());
                                        UT = (sigma * (gn < 0 ? -gn : gn)) * dir;
                                        if (r13D) {
                                            // OpenFOAM 13: constrainDirection(solutionD).
                                            if (gd0 == -1) UT.x = 0;
                                            if (gd1 == -1) UT.y = 0;
                                            if (gd2 == -1) UT.z = 0;
                                        }
                                    }
                                }
                            } else {
                                tT = static_cast<scalar>(std::numeric_limits<scalar>::digits > 30 ? 1e15 : 1e6);
                                UT = Vec3{0, 0, 0};
                            }
                            UTurbP[i] = UT;
                            tTurbP[i] = tT;
                            Uc = Uc + UT;
                        }
                        // cellValueSourceCorrection: Uc += UTrans/(rhoc V)
                        // (KinematicParcel)
                        // (parallel option: plus rank/N of the last step's sources)
                        const scalar frR = rankF ? rankF[i] : scalar(0);
                        if (cvsc && !thermoCloud)
                            Uc = Uc + (prU ? utR[s.cell] + prU[s.cell] * frR : utR[s.cell]) / (rhoc * Vc[s.cell]);
                        if (lcP && !thermoCloud) {
                            scalar* l = lcP + kLastCarrier * i;
                            l[0] = rhoc;
                            l[1] = Uc.x;
                            l[2] = Uc.y;
                            l[3] = Uc.z;
                            l[4] = muc;
                            l[5] = 0;
                            l[6] = 0;
                            l[7] = 1;
                        }
                        // The carrier's acceleration and curl at the parcel.
                        FieldForces ff = ffK;
                        if (duC)
                            ff.DUcDt =
                                duP ? ((duC[s.cell] * y.a + duP[tri[0]] * y.b) + duP[tri[1]] * y.c) + duP[tri[2]] * y.d
                                    : duC[s.cell];
                        if (cuC)
                            ff.curlUc =
                                cuP ? ((cuC[s.cell] * y.a + cuP[tri[0]] * y.b) + cuP[tri[1]] * y.c) + cuP[tri[2]] * y.d
                                    : cuC[s.cell];
                        if (thermoCloud) {
                            // ReactingParcel::cellValueSourceCorrection: only
                            // once the cell holds transferred mass, the carrier
                            // density, velocity, heat capacity and temperature
                            // with the sources so far mixed in.
                            ReactingKernel KC = RK;
                            KC.ff = ff;
                            if (cvsc && kindK == int(CloudKind::thermo)) {
                                // ThermoParcel::cellValueSourceCorrection.
                                const label c = s.cell;
                                const scalar massCell = rhoc * Vc[c];
                                Uc = Uc + (prU ? utR[c] + prU[c] * frR : utR[c]) / massCell;
                                double TcK = RK.Tc[c];
                                if (TcK < RK.TMin) TcK = RK.TMin;
                                TcK += double((prHs ? hsR[c] + prHs[c] * frR : hsR[c]) / (RK.Cpc[c] * massCell));
                                if (TcK < RK.TMin) TcK = RK.TMin;
                                KC.corrected = true;
                                KC.TcCorr = TcK;
                                KC.CpcCorr = RK.Cpc[c];
                            } else if (cvsc) {
                                const label c = s.cell;
                                double added = 0, maxM = 0;
                                for (int k = 0; k < nCarrR; ++k) {
                                    const std::size_t kc = static_cast<std::size_t>(k) * nCellsK + c;
                                    const double dm = prRt ? rtR[kc] + prRt[kc] * frR : rtR[kc];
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
                                    const Vec3 Um = Uc * scalar(massCell) + (prU ? utR[c] + prU[c] * frR : utR[c]);
                                    Uc = Um / scalar(massCellNew);
                                    double CpEff = 0;
                                    for (int k = 0; k < nCarrR; ++k)
                                        CpEff += double(prRt ? rtR[static_cast<std::size_t>(k) * nCellsK + c] +
                                                                   prRt[static_cast<std::size_t>(k) * nCellsK + c] * frR
                                                             : rtR[static_cast<std::size_t>(k) * nCellsK + c]) /
                                                 added * double(RK.gas.sp[k].Cp(scalar(pcK), scalar(TcK)));
                                    const double Cpc = (massCell * double(RK.Cpc[c]) + added * CpEff) / massCellNew;
                                    TcK += double(prHs ? hsR[c] + prHs[c] * frR : hsR[c]) / (Cpc * massCellNew);
                                    if (TcK < RK.TMin) TcK = RK.TMin;
                                    KC.corrected = true;
                                    KC.TcCorr = TcK;
                                    KC.CpcCorr = Cpc;
                                }
                            }
                            if (lcP) {
                                // The trackingData after setCellValues and
                                // cellValueSourceCorrection.
                                scalar* l = lcP + kLastCarrier * i;
                                double TcL = KC.corrected ? KC.TcCorr : double(RK.Tc[s.cell]);
                                if (!KC.corrected && TcL < RK.TMin) TcL = RK.TMin;
                                l[0] = rhoc;
                                l[1] = Uc.x;
                                l[2] = Uc.y;
                                l[3] = Uc.z;
                                l[4] = muc;
                                l[5] = scalar(TcL);
                                l[6] = scalar(KC.corrected ? KC.CpcCorr : double(RK.Cpc[s.cell]));
                                l[7] = 1;
                            }
                            ReactingSources src;
                            const int geomD[4] = {gd0, gd1, gd2, nGD};
                            const ReactingStepResult rr =
                                kindK == int(CloudKind::thermo)
                                    ? thermoStep(KC, s.cell, dt, rhoc, Uc, muc, np0, d, rhoP, Tpar, Cppar, Up,
                                                 dragModel, alc ? alc[s.cell] : scalar(1), grav, g, integ,
                                                 coupled ? &src : nullptr, geomD)
                                : kindK == int(CloudKind::heterogeneous)
                                    ? heterogeneousStep(KC, s.cell, dt, rhoc, Uc, muc, np0, d, rhoP, Tpar, Cppar,
                                                        Yp + static_cast<std::size_t>(i) * nYp, Up, dragModel,
                                                        alc ? alc[s.cell] : scalar(1), grav, g, integ,
                                                        coupled ? &src : nullptr, geomD, ccPar)
                                : kindK == int(CloudKind::reactingMultiphase)
                                    ? multiphaseStep(KC, s.cell, dt, rhoc, Uc, muc, np0, d, rhoP, Tpar, Cppar,
                                                     Yp + static_cast<std::size_t>(i) * nYp, Up, dragModel,
                                                     alc ? alc[s.cell] : scalar(1), grav, g, integ,
                                                     coupled ? &src : nullptr, geomD, ccPar, double(m0P[i]))
                                : sprayCloud ? sprayStep(KC, s.cell, dt, rhoc, Uc, muc, npCur, d, rhoP, Tpar, Cppar,
                                                         Yp + static_cast<std::size_t>(i) * nYp,
                                                         sprayP + static_cast<std::size_t>(i) * kSprayFields, Up,
                                                         dragModel, alc ? alc[s.cell] : scalar(1), grav, g, integ,
                                                         coupled ? &src : nullptr, geomD, brkRnd ? rndD : nullptr,
                                                         atomPos ? position(m, s) : Vec3{}, double(age[i]), atomBad)
                                             : reactingStep(KC, s.cell, dt, rhoc, Uc, muc, np0, d, rhoP, Tpar, Cppar,
                                                            Yp + static_cast<std::size_t>(i) * nYp, Up, dragModel,
                                                            alc ? alc[s.cell] : scalar(1), grav, g, integ,
                                                            coupled ? &src : nullptr, geomD);
                            pcMass[i] += scalar(rr.phaseChangeMass);
                            if (rr.child && cCount) {
                                // SprayParcel::calcBreakup: the child is a copy
                                // of the parcel at this point with its own
                                // diameter, mass and spray state.
                                const label k = cCount[0]++;
                                if (k < childCap) {
                                    cPar[k] = i;
                                    cSt[k] = s;
                                    cU[k] = Up;
                                    cT[k] = Tpar;
                                    cCp[k] = Cppar;
                                    cRho[k] = rhoP;
                                    const double dC = rr.dChild;
                                    const double mC = double(rhoP) * (3.14159265358979323846 / 6.0 * (dC * dC * dC));
                                    cD[k] = scalar(dC);
                                    cM0[k] = scalar(mC);
                                    cNp[k] = scalar(rr.massChild / mC);
                                    for (int q = 0; q < nYp; ++q)
                                        cY[static_cast<std::size_t>(k) * nYp + q] =
                                            Yp[static_cast<std::size_t>(i) * nYp + q];
                                    scalar* csp = cSp + static_cast<std::size_t>(k) * kSprayFields;
                                    const scalar* psp = sprayP + static_cast<std::size_t>(i) * kSprayFields;
                                    for (int q = 0; q < kSprayFields; ++q) csp[q] = psp[q];
                                    csp[spD0] = scalar(dC);
                                    csp[spLiquidCore] = 0;
                                    csp[spKHindex] = 1;
                                    csp[spY] = childY0;
                                    csp[spYDot] = childYDot0;
                                    csp[spTc] = 0;
                                    csp[spMs] =
                                        -static_cast<scalar>(std::numeric_limits<scalar>::digits > 30 ? 1e15 : 1e6);
                                    csp[spTMom] = scalar(rr.tMomChild);
                                    csp[spUser] = 0;
                                }
                            }
                            if (dvMass) {
                                dvMass[i] += scalar(rr.devolMass);
                                srMass[i] += scalar(rr.surfaceMass);
                            }
                            if (seqT && coupled && src.exact) {
                                // In OpenFOAM's order.
                                const label c = s.cell;
                                const SourceEvents& ev = src.ev;
                                for (int k = 0; k < ev.n; ++k) {
                                    rtS[static_cast<std::size_t>(ev.gid[k]) * nCellsK + c] += scalar(ev.dm[k]);
                                    if (ev.withU) utS[c] += scalar(ev.dm[k]) * Up;
                                    if (ev.hasHs[k]) hsS[c] += scalar(ev.dmhs[k]);
                                }
                                if (ev.absorbed) {
                                    utS[c] += ev.Uabs;
                                    hsS[c] += scalar(ev.hsAbs);
                                } else {
                                    utS[c] += src.dU;
                                    ucS[c] += scalar(src.UCoeff);
                                    hsS[c] += scalar(src.dhs);
                                    hcS[c] += scalar(src.hsCoeff);
                                    if (raS) {
                                        raS[c] += scalar(ev.radA);
                                        rtS4[c] += scalar(ev.radT4);
                                        ratS[c] += scalar(ev.radAT4);
                                    }
                                }
                            } else if (seqT) {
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
                            // calcUCorrection (v2412), with the velocity
                            // before calc.
                            const Vec3 UCv = mpc.on() ? mppicCorrection(mpc, m, s, tri, Up, rhoP, dt) : Vec3{};
                            if (UCw) UCw[i] = UCv;
                            // calc: calcVelocity
                            const scalar mass = rhoP * (kPi / scalar(6) * (d * d * d));
                            Vec3 gA{};
                            if (iface)
                                gA = iGA == 0 ? gac[s.cell]
                                              : ((gac[s.cell] * y.a + gap[tri[0]] * y.b) + gap[tri[1]] * y.c) +
                                                    gap[tri[2]] * y.d;
                            const VelocityUpdate vu =
                                calcVelocity(Up, Uc, mass, d, rhoP, rhoc, muc, parcelRe(rhoc, Up, Uc, d, muc), dt,
                                             dragModel, alc ? alc[s.cell] : scalar(1), grav, g, integ, iface, ifaceC,
                                             gA, tomSigma, tomCont, velSmall, ff);
                            const Vec3 deltaU = vu.deltaU;
                            const Vec3 ancp = vu.ancp;
                            const scalar Sp = vu.Sp;
                            const scalar massEff = vu.massEff;
                            Up = Up + deltaU;
                            // constrainDirection: empty directions
                            if (gd0 == -1 && nGD < 3) Up.x = 0;
                            if (gd1 == -1 && nGD < 3) Up.y = 0;
                            if (gd2 == -1 && nGD < 3) Up.z = 0;
                            if (mpc.on()) Up = Up + UCv;
                            if (coupled) {
                                // Momentum transfer to the carrier (calc).
                                const Vec3 deltaUcp = deltaU - ancp * dt;
                                Vec3 dUTrans = Vec3{} - massEff * deltaUcp;
                                if (gd0 == -1 && nGD < 3) dUTrans.x = 0;
                                if (gd1 == -1 && nGD < 3) dUTrans.y = 0;
                                if (gd2 == -1 && nGD < 3) dUTrans.z = 0;
                                if (live) {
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
                    if (fhN && isActive && onFace(s) && fSel[s.face]) {
                        // CloudFunctionObjectList::postFace (FacePostProcessing).
                        const label h = fhN[i]++;
                        if (h < kFaceHits) {
                            fhF[i * kFaceHits + h] = s.face;
                            fhM[i * kFaceHits + h] = rhoP * (kPi / 6 * (d * d * d)) * npCur;
                        }
                    }
                    if (trC && isActive && onFace(s)) {
                        // CloudFunctionObjectList::postFace (ParticleTracks).
                        const label c = ++trC[i];
                        if (c % trInt == 0 && c / trInt < trMax) {
                            const label h = trNp[i]++;
                            if (h < kTrackHits) {
                                PostHit& rec = trR[i * kTrackHits + h];
                                rec.s = s;
                                rec.U = Up;
                                rec.UTurb = UTurbP ? UTurbP[i] : Vec3{};
                                rec.d = d;
                                rec.rho = rhoP;
                                rec.nParticle = npCur;
                                rec.age = phAge[i];
                                rec.tTurb = tTurbP ? tTurbP[i] : scalar(0);
                                rec.T = Tpar;
                                rec.Cp = Cppar;
                                rec.active = 1;
                                rec.canCombust = ccP ? ccPar : (ccAll2 ? ccAll2[i] : 0);
                                rec.patch = -1;
                                rec.parcel = i;
                                for (int q = 0; q < nYp; ++q)
                                    trYp[(static_cast<std::size_t>(i) * kTrackHits + h) * nYp + q] =
                                        Yp[static_cast<std::size_t>(i) * nYp + q];
                            }
                        }
                    }
                    if (vfT || vfN) {
                        // CloudFunctionObjectList::postMove (VoidFraction).
                        const scalar dv = dt * npCur * (kPi / 6 * (d * d * d));
                        if (vfT) {
                            vfT[s.cell] += dv;
                        } else {
                            const label h = vfN[i]++;
                            if (h < kSourceSlots) {
                                vfC[i * kSourceSlots + h] = s.cell;
                                vfV[i * kSourceSlots + h] = dv;
                            }
                        }
                    }
                    if (zN && zMask[s.cell]) {
                        // CloudFunctionObjectList::postMove (ParticleZoneInfo):
                        // the sub-step's end, in the cell it tracked in.
                        const label h = zN[i]++;
                        if (h < kSourceSlots) {
                            ZoneHit& rec = zH[i * kSourceSlots + h];
                            rec.position = position(m, s);
                            rec.dt = dt;
                            rec.d = d;
                            rec.mass = rhoP * (kPi / scalar(6.0) * (d * d * d));
                            rec.origId = zOid[i];
                            rec.origProc = zOpr[i];
                            rec.mask = zMask[s.cell];
                        }
                    }
                    if (pcN) {
                        // CloudFunctionObjectList::postMove (ParticleCollector):
                        // keep the sub-step if it may cross a collector plane
                        // (the exact test is made on the host).
                        const Vec3 pcEnd = position(m, s);
                        bool cross = false;
                        for (label q = 0; q < nPcPlanes && !cross; ++q) {
                            const Vec3 a = pcStart - pcPP[q], b = pcEnd - pcPP[q];
                            const scalar d1 = dotOF(pcPN[q], a), d2 = dotOF(pcPN[q], b);
                            const scalar tol = scalar(1e-9) * std::sqrt(dotOF(pcPN[q], pcPN[q])) *
                                               (std::sqrt(dotOF(a, a)) + std::sqrt(dotOF(b, b)));
                            cross = !((d1 > tol && d2 > tol) || (d1 < -tol && d2 < -tol));
                        }
                        if (cross) {
                            const label h = pcN[i]++;
                            if (h < kCollectHits) {
                                CollectHit& rec = pcH[i * kCollectHits + h];
                                rec.p0 = pcStart;
                                rec.p1 = pcEnd;
                                rec.U = Up;
                                rec.m = npCur * (rhoP * (kPi / scalar(6.0) * (d * d * d)));
                                rec.typeId = tidP[i];
                            }
                        }
                    }
                    if (isActive && onFace(s) && keepP) {
                        // CloudFunctionObjectList::preFace (Flux)
                        if (flx) flux(true);
                        // hitFace
                        if (onInternalFace(m, s)) {
                            changeCell(m, s);
                        } else if (onBoundaryFace(m, s)) {
                            s.tetFace = s.face;
                            const label patch = m.facePatch[s.face - m.nInternalFaces];
                            // particle::hitFace: OpenFOAM 13 non-conformal
                            // couples of the face's patch first.
                            if (m.nccOffsets) {
                                const int crossed = hitNonConformal(m, s, f * sv - dev, f, ok);
                                if (!ok) break;
                                if (crossed == 2) {
                                    // To the processor of the face hit.
                                    swp[i] = 2;
                                    break;
                                }
                                if (crossed == 1) continue;
                            }
                            const label pf = fKOfB ? fKOfB[s.face - m.nInternalFaces] : -1;
                            if (pf >= 0) {
                                // ThermoSurfaceFilm::transferParcel (consumes
                                // the interaction).
                                const Vec3 nf = fNf[pf];
                                const Vec3 Upw = fUw[pf];
                                const double kPiD = 3.14159265358979323846;
                                const scalar np = sprayCloud || fOf13 ? npCur : np0;
                                const scalar mass1 = rhoP * (kPi / scalar(6) * (d * d * d));
                                // absorbM: the absorbed mass (negative when a splash
                                // takes more than the parcel: mRatio = 0.2 + 0.9 rnd).
                                bool absorb = false;
                                scalar absorbM = 0;
                                if (fInt == 1) {
                                    // bounce
                                    const Vec3 Urel = Up - Upw;
                                    Up = Up - (scalar(2) * nf) * dotOF(Urel, nf);
                                } else if (fInt == 0) {
                                    absorb = true;
                                    absorbM = (fOf13 ? npCur : np) * mass1;
                                } else {
                                    // splashBai: dry or wet
                                    const bool dry = fDelta[pf] < scalar(fDeltaWet);
                                    const double pcc = fPc[s.cell];
                                    const double sigma = fLiq->p[0].sigmaL(pcc, Tpar);
                                    const double mu = fLiq->p[0].muL(pcc, Tpar);
                                    const double mTot = double(mass1) * np;
                                    const Vec3 Urel = Up - Upw;
                                    const Vec3 Un = nf * dotOF(Urel, nf);
                                    const Vec3 Ut = Urel - Un;
                                    const double La = double(rhoP) * sigma * d / (mu * mu);
                                    const double We = double(rhoP) * double(dotOF(Un, Un)) * d / sigma;
                                    const double Wec = (dry ? fAdry : fAwet) * std::pow(La, -0.183);
                                    double mRatio = -1;
                                    if (dry) {
                                        if (We < Wec) {
                                            absorb = true;
                                            absorbM = scalar(mTot);
                                        } else
                                            mRatio = 0.2 + 0.6 * (fOf13 ? rndD[0].sample01Of13() : rndD[0].sample01());
                                    } else if (We < 2) {
                                        {
                                            absorb = true;
                                            absorbM = scalar(mTot);
                                        }
                                    } else if (We < 20) {
                                        // bounce
                                        const scalar theta =
                                            scalar(0.5 * kPiD) - std::acos(dotOF(Up / std::sqrt(dotOF(Up, Up)), nf));
                                        const scalar eps =
                                            scalar(0.993) -
                                            theta * (scalar(1.76) - theta * (scalar(1.56) - theta * scalar(0.49)));
                                        Up = (-eps) * Un + scalar(5.0 / 7.0) * Ut;
                                    } else if (We < Wec) {
                                        {
                                            absorb = true;
                                            absorbM = scalar(mTot);
                                        }
                                    } else {
                                        mRatio = 0.2 + 0.9 * (fOf13 ? rndD[0].sample01Of13() : rndD[0].sample01());
                                    }
                                    if (mRatio >= 0) {
                                        // splashInteraction
                                        CloudRandom& rg = rndD[0];
                                        Vec3 t1{};
                                        if (fOf13) {
                                            // normalised(perpendicular(nf)): the unit
                                            // axis of nf's smallest magnitude (first on
                                            // ties) crossed with nf.
                                            Vec3 u{};
                                            const scalar ax = std::abs(nf.x), ay = std::abs(nf.y), az = std::abs(nf.z);
                                            if (ax <= ay && ax <= az)
                                                u.x = 1;
                                            else if (ay <= az)
                                                u.y = 1;
                                            else
                                                u.z = 1;
                                            t1 = crossOF(u, nf);
                                            const scalar magT = std::sqrt(dotOF(t1, t1));
                                            t1 = magT > 0 ? t1 / magT : Vec3{};
                                        }
                                        for (scalar magT = fOf13 ? scalar(1) : scalar(0); magT < kTrackSmall;) {
                                            Vec3 v;
                                            v.x = scalar(rg.sample01());
                                            v.y = scalar(rg.sample01());
                                            v.z = scalar(rg.sample01());
                                            t1 = v - dotOF(v, nf) * nf;
                                            magT = std::sqrt(dotOF(t1, t1));
                                            if (magT >= kTrackSmall) t1 = t1 / magT;
                                        }
                                        const Vec3 t2 = crossOF(nf, t1);
                                        const Vec3 posC = m.cellCentres[s.cell];
                                        const Vec3 posCf = fCf[pf];
                                        const double mSplash = mTot * mRatio;
                                        const double Ns = 5.0 * (We / Wec - 1.0);
                                        const double dBar = 1 / std::cbrt(6.0) * std::cbrt(mRatio / Ns) * d + 1e-150;
                                        const double dMax = fDMaxS > 0 ? fDMaxS : 0.9 * std::cbrt(mRatio) * d;
                                        const double dMin = fDMinS > 0 ? fDMinS : 0.1 * dMax;
                                        const double K = std::exp(-dMin / dBar) - std::exp(-dMax / dBar);
                                        double ESigmaSec = 0;
                                        double dNew[kMaxSplash], npNew[kMaxSplash];
                                        for (int q = 0; q < fPps; ++q) {
                                            const double yq = fOf13 ? rg.sample01Of13() : rg.sample01();
                                            dNew[q] = -dBar * std::log(std::exp(-dMin / dBar) - yq * K);
                                            npNew[q] = mRatio * np * (double(d) * d * d) /
                                                       (dNew[q] * dNew[q] * dNew[q]) / fPps;
                                            ESigmaSec += npNew[q] * sigma * (kPiD * dNew[q] * dNew[q]);
                                        }
                                        const double EKIn = 0.5 * mTot * double(dotOF(Un, Un));
                                        const double ESigmaIn = np * sigma * (kPiD * d * d);
                                        const double Ed0 = 0.8 * EKIn;
                                        const double Ed1 = double(np) * Wec / 12 * kPiD * sigma * (double(d) * d);
                                        const double Ed = Ed0 > Ed1 ? Ed0 : Ed1;
                                        const double EKs = EKIn + ESigmaIn - ESigmaSec - Ed;
                                        if (EKs <= 0) {
                                            {
                                                absorb = true;
                                                absorbM = scalar(mTot);
                                            }
                                        } else {
                                            const double logD = std::log(double(d));
                                            const double coeff2 = std::log(dNew[0]) - logD + 1e-150;
                                            double coeff1 = 0;
                                            for (int q = fV2412 ? 1 : 0; q < fPps; ++q) {
                                                const double l1 = std::log(dNew[q]) - logD;
                                                coeff1 += l1 * l1;
                                            }
                                            const double magUns0 = std::sqrt(2.0 * fPps * EKs / mSplash /
                                                                             (1.0 + coeff1 / (coeff2 * coeff2)));
                                            const Vec3 nfm = Vec3{} - nf;
                                            const Vec3 cfUt = scalar(fCfc) * Ut;
                                            const double magCfUt = std::sqrt(double(dotOF(cfUt, cfUt)));
                                            for (int q = 0; q < fPps; ++q) {
                                                // splashDirection
                                                const double phiSi =
                                                    2 * kPiD * (fOf13 ? rg.sample01Of13() : rg.sample01());
                                                // v1912 degToRad(x) = x pi/180; OpenFOAM 13
                                                // pi/180.0*x.
                                                const double thetaSi =
                                                    fOf13 ? kPiD / 180.0 * (rg.sample01Of13() * (50 - 5) + 5)
                                                          : (rg.sample01() * (50 - 5) + 5) * kPiD / 180;
                                                const scalar al = scalar(std::sin(thetaSi));
                                                const scalar dc = scalar(std::cos(thetaSi));
                                                const Vec3 nrm =
                                                    al * (t1 * scalar(std::cos(phiSi)) + t2 * scalar(std::sin(phiSi)));
                                                Vec3 dir = dc * nfm;
                                                dir += nrm;
                                                dir = dir / std::sqrt(dotOF(dir, dir));
                                                TrackState sc = s;
                                                const scalar fr =
                                                    scalar(0.5 * (fOf13 ? rg.sample01Of13() : rg.sample01()));
                                                bool okc = true;
                                                track(m, sc, fr * (posC - posCf), 0, okc);
                                                if (!okc) ok = false;
                                                Vec3 Uc2 = dir * scalar(magCfUt +
                                                                        magUns0 * (std::log(dNew[q]) - logD) / coeff2);
                                                if (gd0 == -1 && nGD < 3) Uc2.x = 0;
                                                if (gd1 == -1 && nGD < 3) Uc2.y = 0;
                                                if (gd2 == -1 && nGD < 3) Uc2.z = 0;
                                                const label k = cCount[0]++;
                                                if (k < childCap) {
                                                    cPar[k] = i;
                                                    cSt[k] = sc;
                                                    cU[k] = Uc2;
                                                    cT[k] = Tpar;
                                                    cCp[k] = Cppar;
                                                    cRho[k] = rhoP;
                                                    cD[k] = scalar(dNew[q]);
                                                    cNp[k] = scalar(npNew[q]);
                                                    cM0[k] = fM0 ? fM0[i] : mass1;
                                                    cAge[k] = age[i];
                                                    for (int w = 0; w < nYp; ++w)
                                                        cY[static_cast<std::size_t>(k) * nYp + w] =
                                                            Yp[static_cast<std::size_t>(i) * nYp + w];
                                                }
                                            }
                                            absorb = true;
                                            absorbM = scalar(mTot - mSplash);
                                        }
                                    }
                                }
                                if (absorb) {
                                    // absorbInteraction: the film's sources.
                                    const Vec3 Urel = Up - Upw;
                                    const Vec3 Un = nf * dotOF(Urel, nf);
                                    const Vec3 Ut = Urel - Un;
                                    fFace[i] = pf;
                                    fMass[i] = absorbM;
                                    if (fOf13) {
                                        // CloudFilmTransfer::absorbInteraction:
                                        // the whole relative momentum, the
                                        // liquid's sensible enthalpy hs(pc, T)
                                        // = h(T) - h(Tstd).
                                        const thermo::LiquidProperties& lq = fLiq->p[0];
                                        fMom[i] = absorbM * Urel;
                                        fPres[i] = 0;
                                        fEn[i] = absorbM * scalar(lq.h(double(Tpar)) - lq.h(298.15));
                                    } else {
                                        fMom[i] = absorbM * Ut;
                                        fPres[i] = absorbM * std::sqrt(dotOF(Un, Un));
                                        fEn[i] = (fV2412 && fInt == 2) ? scalar(0)
                                                                       : absorbM * (Cppar * (Tpar - scalar(298.15)));
                                    }
                                    keepP = false;
                                }
                                if (!ok) break;
                                continue;
                            }
                            const PatchRule r = rules[patch];
                            if (whN && (cdOn || whSel[patch])) {
                                // CloudFunctionObjectList::postPatch:
                                // ParticleErosion and PatchCollisionDensity,
                                // with KinematicCloud::patchData.
                                const Vec3 nw = faceTriUnitNormal(m, s);
                                Vec3 Uw = m.moving ? patchVelocity(m, s, meshDt) : Vec3{};
                                if (wallVel && r.wall && wFix[s.face - m.nInternalFaces]) {
                                    const label bf = s.face - m.nInternalFaces;
                                    wHit[0] = 1;
                                    const Vec3 w1 = wU1[bf], w0 = wU0[bf];
                                    const Vec3 Ub = lerpOF(w0, w1, currentTimeFraction(m, s));
                                    auto nn = [&nw](const Vec3& v) {
                                        return Vec3{nw.x * nw.x * v.x + nw.x * nw.y * v.y + nw.x * nw.z * v.z,
                                                    nw.y * nw.x * v.x + nw.y * nw.y * v.y + nw.y * nw.z * v.z,
                                                    nw.z * nw.x * v.x + nw.z * nw.y * v.y + nw.z * nw.z * v.z};
                                    };
                                    Uw = (nn(Uw) + Ub) - nn(Ub);
                                }
                                const Vec3 Ur = Up - Uw;
                                const scalar Un = dotOF(Ur, nw);
                                scalar dQ = 0;
                                bool hasQ = false;
                                if (whSel[patch] && !(Un < 0)) {
                                    const scalar magU = std::sqrt(dotOF(Ur, Ur));
                                    const Vec3 Ud = Ur / magU;
                                    const scalar alpha = scalar(1.57079632679489661923) - std::acos(dotOF(nw, Ud));
                                    const scalar mass = rhoP * (kPi / scalar(6.0) * (d * d * d));
                                    const scalar coeff = npCur * mass * (magU * magU) / (erP * erPsi * erK);
                                    if (std::tan(alpha) < erK / scalar(6.0)) {
                                        const scalar sa = std::sin(alpha);
                                        dQ = coeff * (std::sin(scalar(2.0) * alpha) - scalar(6.0) / erK * (sa * sa));
                                    } else {
                                        const scalar ca = std::cos(alpha);
                                        dQ = coeff * (erK * (ca * ca) / scalar(6.0));
                                    }
                                    hasQ = true;
                                }
                                const bool cnt = cdOn && Un > cdMin;
                                if (hasQ || cnt) {
                                    const label h = whN[i]++;
                                    if (h < kWallHits) {
                                        whF[i * kWallHits + h] = s.face;
                                        whQ[i * kWallHits + h] = hasQ ? dQ : scalar(0);
                                        whCnt[i * kWallHits + h] = static_cast<char>((hasQ ? 1 : 0) | (cnt ? 2 : 0));
                                    }
                                }
                            }
                            if (phN) {
                                // CloudFunctionObjectList::postPatch (before
                                // the patch interaction).
                                phAny[0] = 1;
                                if (phSel[patch]) {
                                    const label h = phN[i];
                                    if (h < kPostHits) {
                                        PostHit& rec = phR[i * kPostHits + h];
                                        rec.s = s;
                                        rec.U = Up;
                                        rec.UTurb = UTurbP ? UTurbP[i] : Vec3{};
                                        rec.d = d;
                                        rec.rho = rhoP;
                                        rec.nParticle = npCur;
                                        rec.age = phAge[i];
                                        rec.tTurb = tTurbP ? tTurbP[i] : scalar(0);
                                        rec.T = Tpar;
                                        rec.Cp = Cppar;
                                        rec.active = isActive ? 1 : 0;
                                        rec.canCombust = ccP ? ccPar : (ccAll ? ccAll[i] : 0);
                                        rec.patch = patch;
                                        rec.parcel = i;
                                        for (int q = 0; q < nYp; ++q)
                                            phY[(static_cast<std::size_t>(i) * kPostHits + h) * nYp + q] =
                                                Yp[static_cast<std::size_t>(i) * nYp + q];
                                    }
                                    phN[i] = h + 1;
                                }
                            }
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
                            if (r.recycle) {
                                // RecycleInteraction: removed here, re-injected
                                // at the inlet patch after the step.
                                keepP = false;
                                fate[i] = -r.recycle;
                                continue;
                            }
                            int kind = r.handled ? r.kind : 3;
                            if (kind == 3) {
                                // Not handled: particle::hitFace's default.
                                if (r.constraint && m.cycReceive && m.cycReceive[s.face - m.nInternalFaces] >= 0) {
                                    hitCyclic(m, s, Up);
                                    continue;
                                }
                                if (r.constraint && m.amiReceive && m.amiReceive[s.face - m.nInternalFaces] != -2) {
                                    // hitFace(s): the whole step's displacement (v2412's
                                    // AMI ray and fraction use it).
                                    if (!hitCyclicAMI(m, s, sv, ok, sv)) keepP = false;
                                    if (!ok) break;
                                    continue;
                                }
                                if (r.symmetry) {
                                    // particle::hitSymmetryPatch: U = (I - 2 nf nf) & U
                                    // with the face triangle's unit normal.
                                    const Vec3 nf = faceTriUnitNormal(m, s);
                                    const Vec3 n2{scalar(2.0) * nf.x, scalar(2.0) * nf.y, scalar(2.0) * nf.z};
                                    const scalar txx = 1 - n2.x * nf.x, txy = 0 - n2.x * nf.y, txz = 0 - n2.x * nf.z;
                                    const scalar tyx = 0 - n2.y * nf.x, tyy = 1 - n2.y * nf.y, tyz = 0 - n2.y * nf.z;
                                    const scalar tzx = 0 - n2.z * nf.x, tzy = 0 - n2.z * nf.y, tzz = 1 - n2.z * nf.z;
                                    Up =
                                        Vec3{txx * Up.x + txy * Up.y + txz * Up.z, tyx * Up.x + tyy * Up.y + tyz * Up.z,
                                             tzx * Up.x + tzy * Up.y + tzz * Up.z};
                                    continue;
                                }
                                if (r.constraint) {
                                    ok = false;  // wedge, cyclic: not implemented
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
                                // KinematicCloud::patchData: the wall's
                                // normal and velocity (its motion on a
                                // moving mesh; tangentially the fixed
                                // boundary velocity of the carrier).
                                const Vec3 nw = faceTriUnitNormal(m, s);
                                Vec3 Uw = m.moving ? patchVelocity(m, s, meshDt) : Vec3{};
                                if (wallVel && r.wall && wFix[s.face - m.nInternalFaces]) {
                                    const label bf = s.face - m.nInternalFaces;
                                    wHit[0] = 1;
                                    const Vec3 w1 = wU1[bf], w0 = wU0[bf];
                                    const Vec3 Ub = lerpOF(w0, w1, currentTimeFraction(m, s));
                                    auto nn = [&nw](const Vec3& v) {
                                        return Vec3{nw.x * nw.x * v.x + nw.x * nw.y * v.y + nw.x * nw.z * v.z,
                                                    nw.y * nw.x * v.x + nw.y * nw.y * v.y + nw.y * nw.z * v.z,
                                                    nw.z * nw.x * v.x + nw.z * nw.y * v.y + nw.z * nw.z * v.z};
                                    };
                                    Uw = (nn(Uw) + Ub) - nn(Ub);
                                }
                                // StandardWallInteraction rebound, relative to
                                // the wall.
                                Vec3 Ut = Up - Uw;
                                // v2412: a parcel moving with the (moving)
                                // wall, slower than UrMax relative to it, is
                                // removed.
                                if (r.urMax > 0 && dotOF(Uw, Uw) > 0 && sqrt(dotOF(Ut, Ut)) < r.urMax) {
                                    keepP = false;
                                    isActive = false;
                                    Up = Vec3{};
                                } else {
                                    const scalar Un = dotOF(Ut, nw);
                                    const Vec3 Utan = Ut - Un * nw;
                                    if (Un > 0) Ut = Ut - (scalar(1) + r.e) * Un * nw;
                                    Ut = Ut - r.mu * Utan;
                                    Up = Ut + Uw;
                                }
                            }
                        }
                    }
                }
                if (!ok) failed[0] = 1;
                if (atomBad) failed[0] = 3;
                if (coupled) {
                    if (!live && nSrc > kSourceSlots) failed[0] = 2;
                    srcN[i] = live ? 0 : (nSrc < kSourceSlots ? nSrc : kSourceSlots);
                }
                if (vfN && vfN[i] > kSourceSlots) failed[0] = 4;
                if (whN && whN[i] > kWallHits) failed[0] = 5;
                if (pcN && pcN[i] > kCollectHits) failed[0] = 6;
                if (zN && zN[i] > kSourceSlots) failed[0] = 7;
                sysEsc[i] = nSysEsc;
                st[i] = s;
                dP[i] = d;
                rhoPcl[i] = rhoP;
                if (thermoCloud) {
                    Tp[i] = Tpar;
                    Cpp[i] = Cppar;
                }
                if (ccP) ccP[i] = ccPar;
                if (sprayCloud) nPcl[i] = npCur;
                U[i] = correct ? U0 + (s.stepFraction - f0) * UCorr[i] : Up;
                active[i] = isActive ? 1 : 0;
                keep[i] = keepP ? 1 : 0;
            }
        });
    // The move's status in one copy: whether a parcel has a patch fate or
    // escaped (statistics below) and whether one was removed (linearTrack).
    parallel_for(
        n, VELA_HD_LAMBDA(label i) {
            if (fate[i] != 0 || sysEsc[i] != 0) failed[1] = 1;
            if (keep[i] == 0) failed[2] = 1;
        });
    if (thermoCloud) {
        // PhaseChangeModel::addToPhaseChangeMass, in parcel order.
        const auto pm = parcelPhaseChange_.toHost();
        for (scalar v : pm) phaseChangeMass_.cur += double(v);
        if (dvMass) {
            const auto dv = parcelDevol_.toHost(), sr = parcelSurface_.toHost();
            for (scalar v : dv) devolatilisationMass_.cur += double(v);
            for (scalar v : sr) surfaceReactionMass_.cur += double(v);
        }
    }
    const std::vector<label> status = failed_.toHost();
    const label failCode = status[0];
    lastMoveRemoved_ = status[2] != 0;
    if (failCode == 3)
        throw std::runtime_error("cloud " + name_ +
                                 ": the atomization's volumeToInject left the flowRateProfile table (OpenFOAM "
                                 "fails too)");
    if (failCode == 2)
        throw std::runtime_error("cloud " + name_ + ": a parcel crossed more than " + std::to_string(kSourceSlots) +
                                 " cells in one move (VelaCFD keeps that many momentum sources per parcel); reduce "
                                 "the time step or maxCo");
    if (failCode == 4)
        throw std::runtime_error("cloud " + name_ + ": a parcel made more than " + std::to_string(kSourceSlots) +
                                 " tracking sub-steps in one move (VelaCFD keeps that many voidFraction entries per "
                                 "parcel); reduce the time step or maxCo");
    if (failCode == 7)
        throw std::runtime_error("cloud " + name_ + ": a parcel made more than " + std::to_string(kSourceSlots) +
                                 " tracking sub-steps in a particleZoneInfo zone in one move (not supported); "
                                 "reduce the time step or maxCo");
    if (coupled && !live) accumulateSources(P);
    const auto maxCount = [n](const Array<label>& c) {
        const auto h = c.toHost();
        return static_cast<long long>(*std::max_element(h.begin(), h.begin() + n));
    };
    bool wallOver = false, collectOver = false;
    if (whN && maxCount(whN_) > kWallHits)
        wallOver = slotOverflow(SlotOverflow("cloud " + name_ + ": a parcel hit the boundary more than " +
                                                 std::to_string(kWallHits) +
                                                 " times in one move (particleErosion/patchCollisionDensity; not "
                                                 "supported)",
                                             2, maxCount(whN_)));
    if (vfN) accumulateTheta(n);
    if (pcN && maxCount(pcN_) > kCollectHits)
        collectOver =
            slotOverflow(SlotOverflow("cloud " + name_ + ": a parcel crossed particleCollector planes more than " +
                                          std::to_string(kCollectHits) + " times in one move (not supported)",
                                      3, maxCount(pcN_)));
    if (whN && !wallOver) collectWallHits(n);
    if (pcN && !collectOver) collectCollectorHits(n);
    if (zN) collectZoneHits(n);
    if (rnd13K)
        rnd13_.setState(rndDevice_.toHost()[0].state());
    else if (rndK)
        rnd_ = rndDevice_.toHost()[0];
    if (disp13) {
        const auto r13 = rnd13Device_.toHost();
        rnd13_ = r13[0];
        stdNormal13_ = r13[1];
    }
    if (failCode)
        throw std::runtime_error("cloud " + name_ +
                                 ": particle tracking failed (a parcel reached a wedge or cyclic patch, which is not "
                                 "supported yet, or the mesh topology is broken)");
    // Patch interaction statistics (PatchInteractionModel escapes, and the
    // interaction model's escape and stick counters), in parcel order.
    if (status[1] != 0 && !predicting_) {
        const auto fh = P.fate.toHost();
        const auto eh = P.sysEscape.toHost();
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
            if (fh[k] < 0) {
                // RecycleInteraction::correct: nParticle*mass().
                const auto a = static_cast<std::size_t>(-fh[k] - 1);
                const double m = double(nh[k]) * (double(rh[k]) * (kPi / 6 * (double(dh[k]) * dh[k] * dh[k])));
                if (par) {
                    PendingFates& pf = pendingFates_;
                    if (pf.recycleRemovedN.size() != recycle_.size()) {
                        pf.recycleRemovedN.assign(recycle_.size(), 0);
                        pf.recycleRemovedMass.assign(recycle_.size(), 0.0);
                    }
                    ++pf.recycleRemovedN[a];
                    pf.recycleRemovedMass[a] += m;
                } else {
                    ++recycle_[a].nRemoved;
                    recycle_[a].massRemoved.cur += m;
                }
                continue;
            }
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
    if (postRec && !correct) collectPostHits(P);
    if (lcP) captureLastCarrier(n);
    if (fpRec) {
        // The masses in parcel and crossing order (OpenFOAM's sums).
        const auto nh = fhN_.toHost();
        if (std::any_of(nh.begin(), nh.begin() + n, [](label c) { return c > 0; })) {
            const auto fc = fhFace_.toHost();
            const auto ms = fhMass_.toHost();
            for (label k = 0; k < n; ++k) {
                const label c = nh[static_cast<std::size_t>(k)];
                if (c > kFaceHits)
                    throw std::runtime_error("cloud " + name_ +
                                             ": a parcel crossed facePostProcessing zones more than " +
                                             std::to_string(kFaceHits) + " times in one move (not supported)");
                for (label h = 0; h < c; ++h) {
                    const std::size_t slot = static_cast<std::size_t>(k) * kFaceHits + static_cast<std::size_t>(h);
                    for (FacePostProcessingFn& f : faceFns_)
                        for (FacePostProcessingFn::Zone& z : f.zones) {
                            const auto it = z.index.find(fc[slot]);
                            if (it != z.index.end()) z.mass[static_cast<std::size_t>(it->second)] += double(ms[slot]);
                        }
                }
            }
        }
    }
    if (trRec) {
        const auto cnt = trCount_.toHost();
        const auto nh = trN_.toHost();
        const auto oid = P.origId.toHost();
        const auto opr = P.origProc.toHost();
        const auto tid = P.typeId.toHost();
        bool any = false;
        for (label k = 0; k < n; ++k) {
            tracksFn_->count[pairKey(opr[static_cast<std::size_t>(k)], oid[static_cast<std::size_t>(k)])] =
                cnt[static_cast<std::size_t>(k)];
            any = any || nh[static_cast<std::size_t>(k)] > 0;
        }
        if (any) {
            const auto rec = trRec_.toHost();
            const int nY = P.nY;
            const auto yh = nY > 0 ? trY_.toHost() : std::vector<scalar>();
            const std::vector<scalar> m0 = P.mass0.size() == n ? P.mass0.toHost() : std::vector<scalar>(n, 0);
            for (label k = 0; k < n; ++k) {
                const label c = nh[static_cast<std::size_t>(k)];
                if (c > kTrackHits &&
                    slotOverflow(SlotOverflow("cloud " + name_ + ": particleTracks sampled a parcel more than " +
                                                  std::to_string(kTrackHits) +
                                                  " times in one move (not supported; raise trackInterval)",
                                              1, *std::max_element(nh.begin(), nh.begin() + n))))
                    break;
                for (label h = 0; h < c; ++h) {
                    tracksFn_->samples.push_back(
                        rec[static_cast<std::size_t>(k) * kTrackHits + static_cast<std::size_t>(h)]);
                    tracksFn_->origId.push_back(oid[static_cast<std::size_t>(k)]);
                    tracksFn_->origProc.push_back(opr[static_cast<std::size_t>(k)]);
                    tracksFn_->typeId.push_back(tid[static_cast<std::size_t>(k)]);
                    tracksFn_->mass0.push_back(m0[static_cast<std::size_t>(k)]);
                    const std::size_t slot = static_cast<std::size_t>(k) * kTrackHits + static_cast<std::size_t>(h);
                    for (int q = 0; q < nY; ++q)
                        tracksFn_->Y.push_back(yh[slot * static_cast<std::size_t>(nY) + static_cast<std::size_t>(q)]);
                }
            }
        }
    }
    if (filmK) {
        // The absorbed parcels' film sources, in parcel order (taken by the
        // solver after the evolve), and the interaction counters.
        const auto ff = filmFace_.toHost();
        const auto fm = filmMass_.toHost(), fp = filmPres_.toHost(), fe = filmEnergy_.toHost();
        const auto fu = filmMom_.toHost();
        for (label i = 0; i < n; ++i) {
            const auto k = static_cast<std::size_t>(i);
            if (ff[k] < 0) continue;
            filmHits_.push_back(FilmHit{ff[k], double(fm[k]), double(fp[k]), double(fe[k]), fu[k]});
            ++filmTransferred_;
            filmMassTransferred_ += double(fm[k]);
        }
        if (filmSplash) filmSplashed_ += childCount_.toHost()[0];
    }
    if (kids) addChildren(P, trackTime, injection, correct);
}

void KinematicCloud::addChildren(ParcelArrays& P, scalar trackTime, bool injection, bool correct) {
    // The children a move recorded join the cloud after the parents (Cloud
    // ::addParticle appends) and move in the same step from the parent's
    // step fraction at the breakup, as OpenFOAM's move loop reaches them;
    // children made in an injection move are kept for the injection, which
    // adds them before their parent, unmoved.
    const label nc = childCount_.toHost()[0];
    if (nc == 0) return;
    const label cap = childParent_.size();
    if (nc > cap)
        throw std::runtime_error("cloud " + name_ + ": more than " + std::to_string(cap) +
                                 " breakup child parcels in one move");
    HostParcels ph = P.download();
    std::vector<label> keepH = P.keep.toHost();
    const auto par = childParent_.toHost();
    const auto cst = childState_.toHost();
    const auto cu = childU_.toHost();
    const auto ct = childT_.toHost(), ccp = childCp_.toHost(), crho = childRho_.toHost(), cd = childD_.toHost();
    const auto cnp = childNp_.toHost(), cm0 = childMass0_.toHost(), cy = childY_.toHost(), csp = childSp_.toHost();
    const auto ca = childAge_.toHost();
    HostParcels ch;
    ch.nY = ph.nY;
    ch.nSpray = ph.nSpray;
    const std::size_t nY = static_cast<std::size_t>(ph.nY), nS = static_cast<std::size_t>(ph.nSpray);
    for (label k = 0; k < nc; ++k) {
        const std::size_t kk = static_cast<std::size_t>(k);
        ch.append(ph, static_cast<std::size_t>(par[kk]));
        const std::size_t j = ch.size() - 1;
        ch.state[j] = cst[kk];
        ch.U[j] = cu[kk];
        ch.d[j] = cd[kk];
        ch.rho[j] = crho[kk];
        ch.nParticle[j] = cnp[kk];
        // Splash parcels are copies of their parent (its age, splashParcelType).
        const bool splashChild = film_.interaction == 2;
        ch.age[j] = splashChild ? ca[kk] : 0;
        if (splashChild && film_.splashParcelType >= 0) ch.typeId[j] = film_.splashParcelType;
        ch.T[j] = ct[kk];
        ch.Cp[j] = ccp[kk];
        ch.mass0[j] = cm0[kk];
        for (std::size_t q = 0; q < nY; ++q) ch.Y[j * nY + q] = cy[kk * nY + q];
        for (std::size_t q = 0; q < nS; ++q) ch.spray[j * nS + q] = csp[kk * kSprayFields + q];
        ch.origId[j] = (*origCounter_)++;
        ch.active[j] = 1;
    }
    if (injection) {
        if (pendingChildren_.nY != ch.nY || pendingChildren_.nSpray != ch.nSpray) {
            pendingChildren_ = HostParcels{};
            pendingChildren_.nY = ch.nY;
            pendingChildren_.nSpray = ch.nSpray;
        }
        for (std::size_t k = 0; k < ch.size(); ++k) pendingChildren_.append(ch, k);
        return;
    }
    ParcelArrays cp;
    cp.upload(ch);
    // The children's move sets the removal flag: keep the parents' too.
    const bool parentsRemoved = lastMoveRemoved_;
    move(cp, trackTime, false, correct);
    lastMoveRemoved_ = lastMoveRemoved_ || parentsRemoved;
    const HostParcels moved = cp.download();
    const auto keepC = cp.keep.toHost();
    for (std::size_t k = 0; k < moved.size(); ++k) {
        ph.append(moved, k);
        keepH.push_back(keepC[k]);
    }
    P.upload(ph);
    P.keep.assign(keepH);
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

void KinematicCloud::readWallHitFns(const std::string& name, const std::string& type, const io::Dictionary& fd) {
    const PolyMesh& pm = mesh_.mesh();
    const std::size_t nb = static_cast<std::size_t>(pm.nFaces() - pm.nInternalFaces());
    if (type == "particleErosion") {
        // ParticleErosion: p (required), psi and K (default 2); patches: a
        // wordRe list, unique and sorted.
        const io::Dictionary& cd = fd;  // CloudSubModelBase: coeffDict is the object's dictionary
        erosionP_ = cd.get<double>("p");
        erosionPsi_ = cd.getOrDefault<double>("psi", 2.0);
        erosionK_ = cd.getOrDefault<double>("K", 2.0);
        erosionPatch_.assign(pm.patches.size(), 0);
        for (const io::Token& t : cd.lookupStream("patches")) {
            if (t.type != io::Token::Type::Word && t.type != io::Token::Type::String) continue;
            bool any = false;
            for (std::size_t pi = 0; pi < pm.patches.size(); ++pi) {
                const std::string& pn = pm.patches[pi].name;
                if (t.type == io::Token::Type::String ? std::regex_match(pn, std::regex(t.text)) : pn == t.text) {
                    erosionPatch_[pi] = 1;
                    any = true;
                }
            }
            if (!any) log_ << "--> FOAM Warning : Cannot find any patch names matching " << t.text << "\n";
        }
        erosionQ_.assign(nb, 0.0);
        erosionOn_ = true;
    } else {
        // PatchCollisionDensity: minSpeed (default -1), every patch.
        cdMinSpeed_ = fd.getOrDefault<double>("minSpeed", -1.0);
        cd_.assign(nb, 0.0);
        cd0_.assign(nb, 0.0);
        collisionDensityOn_ = true;
    }
    (void)name;
    std::vector<char> sel(pm.patches.size(), 0);
    if (erosionOn_) sel = erosionPatch_;
    whSel_.assign(sel);
}

void KinematicCloud::collectWallHits(label n) {
    const int kWallHits = wallSlots_;
    // The hits in parcel and hit order (OpenFOAM's sums).
    const auto cnt = whN_.toHost();
    if (std::none_of(cnt.begin(), cnt.begin() + n, [](label c) { return c > 0; })) return;
    const auto fc = whFace_.toHost();
    const auto q = whQ_.toHost();
    const auto fl = whC_.toHost();
    const PolyMesh& pm = mesh_.mesh();
    const label nInt = pm.nInternalFaces();
    const auto& Sf = mesh_.geometry().faceAreas;
    for (label k = 0; k < n; ++k)
        for (label h = 0; h < cnt[static_cast<std::size_t>(k)]; ++h) {
            const std::size_t slot = static_cast<std::size_t>(k) * kWallHits + static_cast<std::size_t>(h);
            const label f = fc[slot];
            const std::size_t bf = static_cast<std::size_t>(f - nInt);
            if (fl[slot] & 1) erosionQ_[bf] += q[slot];
            if (fl[slot] & 2) {
                const Vec3& a = Sf[static_cast<std::size_t>(f)];
                const double magSf = std::sqrt(double(a.x) * a.x + double(a.y) * a.y + double(a.z) * a.z);
                cd_[bf] += 1 / magSf;
            }
        }
}

void KinematicCloud::accumulateTheta(label n) {
    // VoidFraction::postMove adds as the parcels move one after the other:
    // per cell, in parcel order and then sub-step order.
    const label nc = mesh_.mesh().nCells;
    const label* vn = vfN_.data();
    const label* vc = vfCell_.data();
    detail::deviceSlotBuckets(
        n, kSourceSlots, VELA_LAMBDA(label i) { return vn[i]; }, nc, VELA_LAMBDA(label at) { return vc[at]; }, vfOff_,
        vfList_, vfFill_, vfTot_);
    const label* o = vfOff_.data();
    const label* l = vfList_.data();
    const scalar* vv = vfVal_.data();
    scalar* t = theta_.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            for (label j = o[c]; j < o[c + 1]; ++j) t[c] += vv[l[j]];
        });
}

void KinematicCloud::parcelCellLists() const {
    const TrackState* st = parcels_.state.data();
    detail::deviceBuckets(
        parcels_.size(), mesh_.mesh().nCells, VELA_LAMBDA(label e) { return st[e].cell; }, pcOff_, pcList_, pcFill_,
        pcTot_);
}

const Array<scalar>& KinematicCloud::deviceCellVolumes() const {
    if (cellVDev_.size() != mesh_.mesh().nCells || mesh_.moving()) cellVDev_.assign(mesh_.geometry().cellVolumes);
    return cellVDev_;
}

void KinematicCloud::finishVolumeFraction() {
    // VolumeFraction::postEvolve: alpha = MomentumCloud::alpha(), nParticle
    // volume per cell (parcel order) over the cell volume.
    const label nc = mesh_.mesh().nCells;
    if (volumeFraction_.size() != nc) volumeFraction_ = Array<double>(nc);
    const label n = parcels_.size();
    parcelCellLists();
    const label* o = pcOff_.data();
    const label* l = pcList_.data();
    const scalar* np = n ? parcels_.nParticle.data() : nullptr;
    const scalar* d = n ? parcels_.d.data() : nullptr;
    const scalar* V = deviceCellVolumes().data();
    double* a = volumeFraction_.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            double s = 0.0;
            for (label j = o[c]; j < o[c + 1]; ++j) {
                const label k = l[j];
                s += double(np[k] * (kPi / 6 * (d[k] * d[k] * d[k])));
            }
            a[c] = s / double(V[c]);
        });
}

void KinematicCloud::finishTheta() {
    // VoidFraction::postEvolve: theta /= deltaT*V.
    const label nc = mesh_.mesh().nCells;
    if (theta_.size() != nc) theta_.assign(std::vector<scalar>(nc, 0));
    const scalar* pv = deviceCellVolumes().data();
    const scalar dT = static_cast<scalar>(evolveDeltaT_);
    scalar* t = theta_.data();
    parallel_for(nc, VELA_LAMBDA(label c) { t[c] /= dT * pv[c]; });
    thetaValid_ = true;
}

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
        detail::deviceSlotBuckets(
            P.size(), kSourceSlots, VELA_LAMBDA(label i) { return sn[i]; }, nc,
            VELA_LAMBDA(label at) { return sc[at]; }, srcOffsets_, srcList_, srcFill_, srcTot_);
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
    // A ThermoCloud has no mass sources.
    const label nr = reacting_.kind == CloudKind::thermo ? 0 : nc * static_cast<label>(nCarrier_);
    if (reacting_.radiation) resetRadiationSources();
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

void KinematicCloud::rhoEff(const Array<scalar>& V, Array<scalar>& out) const {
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
    const scalar* rp = n ? parcels_.rho.data() : nullptr;
    const scalar* np = n ? parcels_.nParticle.data() : nullptr;
    const scalar* v = V.data();
    scalar* t = out.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            // KinematicCloud::rhoEff: sum nParticle*mass in parcel order.
            scalar sum = 0;
            for (label j = o[c]; j < o[c + 1]; ++j) {
                const scalar dj = d[l[j]];
                sum += np[l[j]] * (rp[l[j]] * (kPi / scalar(6) * (dj * dj * dj)));
            }
            t[c] = sum / v[c];
        });
}

void KinematicCloud::theta(const Array<scalar>& V, Array<scalar>& out) const {
    const label nc = mesh_.mesh().nCells;
    if (out.size() != nc) out.resize(nc);
    const label n = parcels_.size();
    parcelCellLists();
    const label* o = pcOff_.data();
    const label* l = pcList_.data();
    const scalar* d = n ? parcels_.d.data() : nullptr;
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
// or `key table ((t v) ...)` (linear, clamped). With a crank-angle engine
// time (userScale = 6 rpm) the table times are in user time and converted
// to seconds, as OpenFOAM's TimeFunction1 (convertTimeBase) does.
TimeFunction readTimeFunction(const io::Dictionary& d, const std::string& key, const std::string& rel,
                              double userScale = 1) {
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
            f.x.push_back(userScale != 1 ? v[k] / userScale : v[k]);
            f.y.push_back(v[k + 1]);
        }
        return f;
    }
    refuse(key, rel + ": " + key + ": only constant and table Function1 entries are supported yet");
}

}  // namespace

void KinematicCloud::useAreaFilm() { film_.areaFilm = true; }

void KinematicCloud::attachFilm(const std::vector<std::string>& patchNames) {
    // The film's primary patches: their faces numbered on in the order
    // given (k), with their unit face normals and face centres.
    const PolyMesh& pm = mesh_.mesh();
    const label nIn = pm.nInternalFaces();
    std::vector<label> kOfB(static_cast<std::size_t>(pm.nFaces() - nIn), -1);
    std::vector<Vec3> nf, cf;
    filmFaces_.clear();
    film_.patch = -1;
    for (const std::string& patchName : patchNames) {
        label polyPatch = -1;
        for (std::size_t k = 0; k < pm.patches.size(); ++k)
            if (pm.patches[k].name == patchName) polyPatch = static_cast<label>(k);
        if (polyPatch < 0) throw std::logic_error("cloud " + name_ + ": attachFilm: no patch " + patchName);
        if (film_.patch < 0) film_.patch = polyPatch;
        const Patch& pp = pm.patches[static_cast<std::size_t>(polyPatch)];
        for (label f = 0; f < pp.size; ++f) {
            const auto gf = static_cast<std::size_t>(pp.start + f);
            kOfB[gf - static_cast<std::size_t>(nIn)] = static_cast<label>(filmFaces_.size());
            filmFaces_.push_back(pp.start + f);
            const Vec3 a = mesh_.geometry().faceAreas[gf];
            const scalar m = std::sqrt(dotOF(a, a));
            nf.push_back(a / m);
            cf.push_back(mesh_.geometry().faceCentres[gf]);
        }
    }
    filmKOfB_.assign(kOfB);
    filmNf_.assign(nf);
    filmCf_.assign(cf);
    filmDelta_.assign(std::vector<scalar>(filmFaces_.size(), scalar(0)));
    filmUw_.assign(std::vector<Vec3>(filmFaces_.size(), Vec3{}));
}

void KinematicCloud::setFilmState(const std::vector<scalar>& delta, const std::vector<Vec3>& Uw) {
    if (film_.patch < 0) throw std::logic_error("cloud " + name_ + ": setFilmState before attachFilm");
    if (delta.size() != static_cast<std::size_t>(filmNf_.size()) ||
        Uw.size() != static_cast<std::size_t>(filmNf_.size()))
        throw std::logic_error("cloud " + name_ + ": setFilmState: wrong patch size");
    filmDelta_.assign(delta);
    filmUw_.assign(Uw);
}

void KinematicCloud::setWallVelocity(const std::vector<Vec3>& Uw1, const std::vector<char>& fixesValue, bool lazyOld) {
    Array<Vec3> u;
    u.assign(Uw1);
    setWallVelocity(u, fixesValue, lazyOld);
}

void KinematicCloud::setWallVelocity(const Array<Vec3>& Uw1, const std::vector<char>& fixesValue, bool lazyOld) {
    // Called before each evolve. The old level: the previous call's values
    // once U.oldTime() exists (lazy: only after a wall hit asked for it).
    if (wallVel_ && wallHit_.size() && wallHit_.toHost()[0] != 0) wallOldCreated_ = true;
    wallLazy_ = lazyOld;
    Array<Vec3> u1 = Uw1.clone();
    if (wallPrevSet_ && (!wallLazy_ || wallOldCreated_))
        wallU0_ = std::move(wallU1_);  // the previous call's values
    else
        wallU0_ = u1.clone();
    wallU1_ = std::move(u1);
    if (fixesValue != wallFixHost_ || wallFix_.size() != label(fixesValue.size())) {
        wallFix_.assign(fixesValue);
        wallFixHost_ = fixesValue;
    }
    if (wallHit_.size() != 1) wallHit_ = Array<label>(1);
    label* h = wallHit_.data();
    parallel_for(1, VELA_LAMBDA(label) { h[0] = 0; });
    wallPrevSet_ = true;
    wallVel_ = true;
}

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

double KinematicCloud::globalScalar01_13() {
    // OpenFOAM 13 injectionModel::globalScalar01: the master draws, the
    // others take its value (their generators do not advance).
    if (!parallel::active()) return rnd13_.scalar01();
    double v = 0;
    if (parallel::master()) v = rnd13_.scalar01();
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

// ConeNozzleInjection: direction_.normalise(), then a tangent from random
// vectors (x, y, z drawn in order) until it is not parallel to the
// direction (at construction, or per parcel for a direction table).
void KinematicCloud::coneNozzleTangents(Injector& in) {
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
        // OpenFOAM v2606 names it Umag (UMag still read).
        in.UMag = io::esiVersion() >= 2606 && d.findEntry("Umag") ? d.get<double>("Umag") : d.get<double>("UMag");
    } else if (ft == "flowRateAndDischarge") {
        in.flowType = 1;
        in.Cd = readTimeFunction(d, "Cd", where, case_.userTimeScale());
    } else {
        refuse("flowType",
               where + ": flowType " + ft + " is not supported yet (constantVelocity, flowRateAndDischarge)");
    }
    in.outerDiameter = d.get<double>("outerDiameter");
    in.innerDiameter = d.get<double>("innerDiameter");
    if (in.innerDiameter >= in.outerDiameter)
        throw std::runtime_error(where + ": the inner diameter must be less than the outer diameter");
    in.duration = userToSeconds(d.get<double>("duration"));
    in.parcelsPerSecond = d.get<double>("parcelsPerSecond");
    in.flowRateProfile = readTimeFunction(d, "flowRateProfile", where, case_.userTimeScale());
    in.thetaInner = readTimeFunction(d, "thetaInner", where, case_.userTimeScale());
    in.thetaOuter = readTimeFunction(d, "thetaOuter", where, case_.userTimeScale());
    // position and direction: a vector, `constant <vector>` or (v2412) a
    // `table` of (time vector) pairs (a moving injector).
    auto vectorFunction = [&](const std::string& key, TimeFunction(&f)[3], D3v& v) {
        std::vector<std::string> w;
        for (const io::Token& t : d.lookupStream(key)) w.push_back(io::toString(io::TokenList{t}));
        if (w.empty() || w[0] != "table") {
            std::vector<double> num;
            for (const std::string& x : w)
                if (x != "(" && x != ")" && x != "constant") num.push_back(std::stod(x));
            if (num.size() != 3) throw std::runtime_error(where + ": " + key + ": a vector expected");
            v = D3v{num[0], num[1], num[2]};
            return false;
        }
        if (d.found("outOfBounds") && d.get<std::string>("outOfBounds") != "clamp")
            refuse("outOfBounds", where + ": table outOfBounds other than clamp is not supported yet");
        if (d.found("interpolationScheme") && d.get<std::string>("interpolationScheme") != "linear")
            refuse("interpolationScheme", where + ": table interpolation other than linear is not supported yet");
        std::vector<double> num;
        for (std::size_t k = 1; k < w.size(); ++k)
            if (w[k] != "(" && w[k] != ")") num.push_back(std::stod(w[k]));
        if (num.empty() || num.size() % 4)
            throw std::runtime_error(where + ": " + key + ": a table of (time (x y z)) entries expected");
        const double us = case_.userTimeScale();
        for (int c = 0; c < 3; ++c) f[c].table = true;
        for (std::size_t k = 0; k < num.size(); k += 4)
            for (int c = 0; c < 3; ++c) {
                f[c].x.push_back(us != 1 ? num[k] / us : num[k]);
                f[c].y.push_back(num[k + 1 + static_cast<std::size_t>(c)]);
            }
        return true;
    };
    in.movingPosition = vectorFunction("position", in.positionF, in.position);
    in.movingDirection = vectorFunction("direction", in.directionF, in.direction);
    in.writeT0 = in.movingPosition || in.movingDirection || io::v2412Dialect();
    if (in.movingPosition && in.injectionMethod == 1)
        refuse("injectionMethod", where + ": a moving disc injector (position table) is not supported yet");
    if (!in.movingDirection) coneNozzleTangents(in);
    in.volumeTotal = in.flowRateProfile.integrate(0.0, in.duration);
    if (in.injectionMethod == 0 && !in.movingPosition) {
        Vec3 p{static_cast<scalar>(in.position.x), static_cast<scalar>(in.position.y),
               static_cast<scalar>(in.position.z)};
        std::vector<Vec3> ps{p};
        in.injectorCell = findOwnedCells(ps)[0];  // -1: another processor's
        if (in.injectorCell == -2) throw std::runtime_error(where + ": cannot find the parcel injection cell");
        p = ps[0];
        in.position = D3v{double(p.x), double(p.y), double(p.z)};
    }
}

// OpenFOAM v1912 coneInjection (ConeInjection): injectors at the points of
// positionAxis, each parcel's direction at a random angle between
// thetaInner and thetaOuter from its injector's axis, speed Umag; the
// number of parcels follows the injected volume fraction of
// parcelsPerInjector per injector.
void KinematicCloud::readConeV1912(Injector& in, const std::string& rel, const io::Dictionary& d) {
    const std::string where = rel + ": " + in.name;
    // positionAxis: ((position) (axis)) pairs.
    std::vector<double> num;
    for (const io::Token& t : d.lookupStream("positionAxis")) {
        const std::string w = io::toString(io::TokenList{t});
        if (w == "(" || w == ")") continue;
        num.push_back(std::stod(w));
    }
    if (num.empty() || num.size() % 6)
        throw std::runtime_error(where + ": positionAxis: a list of ((position) (axis)) pairs expected");
    in.duration = userToSeconds(d.get<double>("duration"));
    in.parcelsPerInjector = d.get<double>("parcelsPerInjector");
    in.flowRateProfile = readTimeFunction(d, "flowRateProfile", where, case_.userTimeScale());
    in.coneUmag = readTimeFunction(d, "Umag", where, case_.userTimeScale());
    in.thetaInner = readTimeFunction(d, "thetaInner", where, case_.userTimeScale());
    in.thetaOuter = readTimeFunction(d, "thetaOuter", where, case_.userTimeScale());
    // The constructor: each axis normalised, a tangent from random vectors
    // (owner rndGen sample01<vector>: x, y, z) until not parallel to it.
    for (std::size_t i = 0; i < num.size(); i += 6) {
        D3v n{num[i + 3], num[i + 4], num[i + 5]};
        const double m = std::sqrt(n.x * n.x + n.y * n.y + n.z * n.z);
        n = m < 1e-150 ? D3v{} : D3v{n.x / m, n.y / m, n.z / m};
        D3v tangent;
        double magT = 0;
        while (magT < 1e-15) {
            D3v v;
            v.x = rnd_.sample01();
            v.y = rnd_.sample01();
            v.z = rnd_.sample01();
            const double vd = v.x * n.x + v.y * n.y + v.z * n.z;
            tangent = D3v{v.x - vd * n.x, v.y - vd * n.y, v.z - vd * n.z};
            magT = std::sqrt(tangent.x * tangent.x + tangent.y * tangent.y + tangent.z * tangent.z);
        }
        const D3v t1{tangent.x / magT, tangent.y / magT, tangent.z / magT};
        in.conePos.push_back(D3v{num[i], num[i + 1], num[i + 2]});
        in.coneAxis.push_back(n);
        in.coneTan1.push_back(t1);
        in.coneTan2.push_back(D3v{n.y * t1.z - n.z * t1.y, n.z * t1.x - n.x * t1.z, n.x * t1.y - n.y * t1.x});
    }
    in.volumeTotal = in.flowRateProfile.integrate(0.0, in.duration);
    // updateMesh: the injector cells.
    std::vector<Vec3> ps;
    for (const D3v& p : in.conePos)
        ps.push_back(Vec3{static_cast<scalar>(p.x), static_cast<scalar>(p.y), static_cast<scalar>(p.z)});
    in.coneCells = findOwnedCells(ps);  // -1: another processor's
    for (std::size_t i = 0; i < ps.size(); ++i) {
        if (in.coneCells[i] == -2) throw std::runtime_error(where + ": cannot find the parcel injection cell");
        in.conePos[i] = D3v{double(ps[i].x), double(ps[i].y), double(ps[i].z)};
        in.coneOrder.push_back(static_cast<label>(i));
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
    in.duration = transient_ ? d.get<double>("duration") : std::numeric_limits<double>::max();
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
        std::vector<Vec3> ps{p};
        in.injectorCell = findOwnedCells(ps)[0];
        if (in.injectorCell == -2) throw std::runtime_error(where + ": Cannot find parcel injection cell");
        in.positions.assign(1, ps[0]);
        // Only the processor that holds it constructs the particles.
        if (in.injectorCell >= 0) {
            (*origCounter_) += 2;
            if (foundation_) foundationLocateIds_ += 2;
        }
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
    const io::TimeDir start = io::startTimeDir(case_.dataDir(), case_.control());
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
            *origCounter_ = p0->getOrDefault<label>("particleCount", *origCounter_);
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
            auto c = static_cast<label>(pc[4 * k + 3]);
            // particle::locate: cell -1 (extractEulerianParticles writes
            // its positions without cells) is found with cellTree().findInside.
            if (c < 0) {
                c = mesh_.findCell(x, false);
                if (c < 0)
                    throw std::runtime_error(pf + ": particle " + std::to_string(k) +
                                             ": cell not found for its position");
            }
            if (c >= nCells)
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
    const io::TimeDir start = io::startTimeDir(case_.dataDir(), case_.control());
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
            // A sphere's volume: pi/6 in ESI since v2212, pi/16 before.
            const double vol = dd[k] * dd[k] * dd[k] * 3.14159265358979323846 / (io::esiSince(2212) ? 6.0 : 16.0);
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
    if (rho0FromComposition_) refuse("rho0", rel + ": injectedParticleInjection needs rho0");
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
        const io::TimeDir start = io::startTimeDir(case_.dataDir(), case_.control());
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
        // pi/6 (a sphere's volume) in ESI since v2212, pi/16 before.
        const double volume = sumPow3 * 3.14159265358979323846 / (io::esiSince(2212) ? 6.0 : 16.0);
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
    else if (type == "kinematicLookupTableInjection" || type == "thermoLookupTableInjection" ||
             type == "reactingLookupTableInjection" || type == "reactingMultiphaseLookupTableInjection") {
        in.type = 6;
        const CloudKind k = reacting_.kind;
        const bool ok = type == "kinematicLookupTableInjection" ||
                        (type == "thermoLookupTableInjection" && k != CloudKind::kinematic) ||
                        (type == "reactingLookupTableInjection" && k == CloudKind::reacting) ||
                        (type == "reactingMultiphaseLookupTableInjection" && k == CloudKind::reactingMultiphase);
        if (!ok || reacting_.spray)
            refuse("injectionModels", rel + ": injection model " + type + " is not supported for this cloud type");
        in.lookupFields = type[0] == 'k' ? 5 : type[0] == 't' ? 7 : type == "reactingLookupTableInjection" ? 8 : 11;
    } else if (type == "coneInjection" && foundation_) {
        in.type = 3;
    } else if (type == "coneInjection") {
        in.type = 7;
    } else if (type == "injectedParticleInjection" && !foundation_)
        in.type = 4;
    else if (type == "injectedParticleDistributionInjection" && !foundation_)
        in.type = 5;
    else
        refuse("injectionModels",
               rel + ": injection model " + type +
                   " is not supported yet (manualInjection, patchInjection, coneInjection, "
                   "coneNozzleInjection, injectedParticleInjection, injectedParticleDistributionInjection, "
                   "<kind>LookupTableInjection)");
    if (foundation_ && in.type == 2)
        refuse("injectionModels", rel + ": OpenFOAM Foundation injection model " + type +
                                      " is not supported yet (manualInjection, patchInjection, coneInjection)");
    if ((in.type == 4 || in.type == 5) && !transient_)
        refuse("injectionModels", rel + ": " + key + ": " + type + " in a steady cloud is not supported yet");
    in.minParticlesPerParcel = d.getOrDefault<double>("minParticlesPerParcel", 1.0);
    in.injectorId = d.getOrDefault<label>("injectorID", -1);
    if (!active_) {
    } else if (transient_) {
        in.SOI = userToSeconds(d.get<double>("SOI"));
        in.massTotal = foundation_ ? d.getOrDefault<double>("massTotal", 0.0) : d.get<double>("massTotal");
    } else {
        // Steady tracking: the mass flow rate (massTotal = its value now)
        // and an optional SOI (OpenFOAM 13 reads none).
        if (in.type == 2 || in.type == 7)
            refuse("injectionModels", rel + ": " + key + ": " + type + " in a steady cloud is not supported yet");
        if (foundation_ && in.type == 0)
            throw std::runtime_error(rel + ": " + key +
                                     ": The manualInjection injection model is not compatible with steady state "
                                     "solution");
        if (foundation_ && d.found("massTotal"))
            throw std::runtime_error(rel + ": " + key +
                                     ": Cannot specify the massTotal of a steady injection. Use massFlowRate instead.");
        in.massFlowRate = readTimeFunction(d, "massFlowRate", rel + ": " + key, case_.userTimeScale());
        in.massTotal = in.massFlowRate.value(userToSeconds(io::startTimeDir(case_.dataDir(), case_.control()).value));
        in.SOI = foundation_ ? 0.0 : userToSeconds(d.getOrDefault<double>("SOI", 0.0));
    }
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
    if (in.type == 6) {
        if (!transient_)
            refuse("injectionModels",
                   rel + ": " + key + ": lookup-table injection in a steady cloud is not supported yet");
        readLookupTable(in, rel, d);
        // OpenFOAM 13 reads parcelsPerSecond as a Function1 of time.
        if (foundation_) in.pps13 = readTimeFunction(d, "parcelsPerSecond", rel);
        injectors_.push_back(std::move(in));
        return;
    }
    if (in.type == 1) {
        const std::string vt = d.getOrDefault<std::string>("velocityType", "fixedValue");
        if (vt == "patchValue")
            in.velocityType = 1;
        else if (vt == "zeroGradient")
            in.velocityType = 2;
        else if (vt != "fixedValue")
            refuse("velocityType", rel + ": " + key + ": velocityType " + vt +
                                       " (fixedValue, patchValue and zeroGradient are supported)");
    }
    if (in.type != 2 && in.type != 3 && in.type != 7 && in.velocityType == 0) in.U0 = d.get<Vec3>("U0");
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
        } else if (st == "normal") {
            if (qOf() != 0)
                refuse("sizeDistribution", rel + ": " + key +
                                               ": normal sampled for another size exponent than "
                                               "its Q (uniformParcelSize) is not supported yet");
            const double lo = sd.found("min") ? sd.get<double>("min") : sd.get<double>("minValue");
            const double hi = sd.found("max") ? sd.get<double>("max") : sd.get<double>("maxValue");
            const double mu = sd.found("mu") ? sd.get<double>("mu") : sd.get<double>("expectation");
            dist->setNormal(lo, hi, mu, sd.get<double>("sigma"));
        } else {
            refuse("sizeDistribution", rel + ": OpenFOAM Foundation size distribution " + st +
                                           " is not supported yet (fixedValue, tabulatedDensity, RosinRammler, "
                                           "normal)");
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
        // ESI since v2112: lambda (or d), sampled by its own formula.
        in.rrV2412 = io::esiSince(2112) || rd.found("lambda");
        in.rrD = rd.found("lambda") ? rd.get<double>("lambda") : rd.get<double>("d");
        in.rrN = rd.get<double>("n");
        if (in.rrV2412 && (in.rrD < 1e-300 || in.rrN < 1e-300))
            throw std::runtime_error(rel + ": " + key + ": RosinRammler needs lambda > 0 and n > 0");
        if (in.minValue < 0 || in.maxValue < in.minValue)
            throw std::runtime_error(rel + ": " + key + ": RosinRammler needs 0 <= minValue <= maxValue");
    } else if (st == "general") {
        // distributionModels::general: the (x y) table, normalised, and its
        // cumulative integral (trapezoids).
        in.sizeDist = 4;
        const io::Dictionary& gd = sd.subDict("generalDistribution");
        std::vector<double> v;
        for (const io::Token& t : gd.lookupStream("distribution")) {
            const std::string w = io::toString(io::TokenList{t});
            if (w == "(" || w == ")") continue;
            v.push_back(std::stod(w));
        }
        if (v.size() < 4 || v.size() % 2)
            throw std::runtime_error(rel + ": " + key + ": general distribution: a list of (x y) pairs expected");
        for (std::size_t k = 0; k < v.size(); k += 2) {
            in.generalX.push_back(v[k]);
            in.generalY.push_back(v[k + 1]);
        }
        if (in.generalX.front() < 0 || in.generalX.back() < in.generalX.front())
            throw std::runtime_error(rel + ": " + key + ": general distribution needs 0 <= minValue <= maxValue");
        const double eps = 1e-150;  // ROOTVSMALL
        const std::size_t n = in.generalX.size();
        std::vector<double>& x = in.generalX;
        std::vector<double>& y = in.generalY;
        std::vector<double>& I = in.generalIntegral;
        // OpenFOAM v2412: `cumulative yes` gives P(x) in the second column
        // (from 0, non-decreasing), sampled by inverting it linearly.
        in.generalCumulative = !io::foundationDialect() && io::esiVersion() >= 2412 &&
                               gd.getOrDefault<bool>("cumulative", false);
        if (in.generalCumulative) {
            if (y.front() != 0)
                throw std::runtime_error(rel + ": " + key +
                                         ": a cumulative general distribution must start from zero");
            for (std::size_t i = 1; i < n; ++i)
                if (y[i] < y[i - 1] || x[i] <= x[i - 1])
                    throw std::runtime_error(rel + ": " + key +
                                             ": a cumulative general distribution must be non-decreasing in "
                                             "ascending x");
        }
        I.assign(n, 0.0);
        for (std::size_t i = 1; i < n; ++i) {
            const double k = (y[i] - y[i - 1]) / (x[i] - x[i - 1] + eps);
            const double dd = y[i - 1] - k * x[i - 1];
            const double y1 = x[i] * (0.5 * k * x[i] + dd);
            const double y0 = x[i - 1] * (0.5 * k * x[i - 1] + dd);
            const double area = y1 - y0;
            I[i] = in.generalCumulative ? y[i] : area + I[i - 1];
        }
        const double sumArea = I.back();
        for (std::size_t i = 0; i < n; ++i) {
            y[i] /= sumArea + eps;
            I[i] /= sumArea + eps;
        }
    } else {
        refuse("sizeDistribution", rel + ": size distribution " + st +
                                       " is not supported yet (fixedValue, normal, uniform, RosinRammler, general)");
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
    if (in.type == 7) {
        readConeV1912(in, rel, d);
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
        if (foundation_) {
            const TrackMeshView hv = mesh_.hostView();
            for (std::size_t k = 0; k < keptPos.size(); ++k) {
                TrackState s;
                if (in.cells[k] >= 0) {
                    bool outside = false;
                    s = locate13(mesh_, hv, keptPos[k], in.cells[k], outside);
                    if (outside)
                        throw std::runtime_error(rel + ": injection position " + std::to_string(k) +
                                                 " could not be reached from its cell centre");
                }
                in.states13.push_back(s);
            }
        }
        // OpenFOAM 13 locates each position with a particle constructed
        // for it, which takes a particle id: the injected parcels' origIds
        // start after them.
        // (Decomposed: the processor holding a position constructs it.)
        if (foundation_) {
            const auto nLocated =
                static_cast<label>(std::count_if(in.cells.begin(), in.cells.end(), [](label c) { return c >= 0; }));
            (*origCounter_) += nLocated;
            foundationLocateIds_ += nLocated;
        }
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
        in.duration = userToSeconds(d.get<double>("duration"));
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
        setPatchGeometry(in, rel, key, d.get<std::string>("patch"));
        in.volumeTotal = in.flowRate * in.duration;
    }
    injectors_.push_back(std::move(in));
}

void KinematicCloud::readLookupTable(Injector& in, const std::string& rel, const io::Dictionary& d) {
    // <kind>LookupTableInjection: inputFile (constant/, an IOList of
    // injectors: position, U, d, rho, mDot[, T, Cp[, Y[, YGas, YLiquid,
    // YSolid]]]), duration, parcelsPerSecond, randomise.
    const std::string file = case_.constantDir() + "/" + d.get<std::string>("inputFile");
    in.duration = userToSeconds(d.get<double>("duration"));
    in.parcelsPerSecond = d.get<double>("parcelsPerSecond");
    in.randomise = d.get<bool>("randomise");
    const std::vector<std::string> tok = listTokens(file);
    std::size_t i = 0;
    const auto bad = [&]() { return std::runtime_error(file + ": cannot read the injector list (" + in.name + ")"); };
    const auto need = [&](const char* t) {
        if (i >= tok.size() || tok[i] != t) throw bad();
        ++i;
    };
    const auto number = [&]() {
        if (i >= tok.size()) throw bad();
        try {
            return std::stod(tok[i++]);
        } catch (const std::exception&) {
            throw bad();
        }
    };
    const auto vec = [&]() {
        need("(");
        Vec3 v;
        v.x = static_cast<scalar>(number());
        v.y = static_cast<scalar>(number());
        v.z = static_cast<scalar>(number());
        need(")");
        return v;
    };
    // A scalarField: "(a b ...)", "N(a b ...)" or "N{a}".
    const auto field = [&]() {
        std::vector<double> f;
        label n = -1;
        if (i < tok.size() && tok[i] != "(") n = static_cast<label>(number());
        if (n >= 0 && i < tok.size() && tok[i] == "{") {
            ++i;
            const double v = number();
            need("}");
            f.assign(static_cast<std::size_t>(n), v);
            return f;
        }
        need("(");
        while (i < tok.size() && tok[i] != ")") f.push_back(number());
        need(")");
        if (n >= 0 && static_cast<label>(f.size()) != n) throw bad();
        return f;
    };
    if (!tok.empty() && tok[0] != "(") ++i;  // a leading size
    need("(");
    while (i < tok.size() && tok[i] != ")") {
        Injector::LookupEntry e;
        e.x = vec();
        e.U = vec();
        e.d = number();
        e.rho = number();
        e.mDot = number();
        if (in.lookupFields >= 7) {
            e.T = number();
            e.Cp = number();
        }
        if (in.lookupFields >= 8) e.Y = field();
        if (in.lookupFields == 11) {
            e.YGas = field();
            e.YLiquid = field();
            e.YSolid = field();
        }
        in.lookup.push_back(std::move(e));
    }
    need(")");
    {
        // updateMesh: findCellAtPosition (fatal outside the mesh); in a
        // decomposed run the processor holding the position injects there.
        std::vector<Vec3> ps;
        for (const Injector::LookupEntry& e : in.lookup) ps.push_back(e.x);
        const std::vector<label> cells = findOwnedCells(ps);
        for (std::size_t k = 0; k < cells.size(); ++k) {
            if (cells[k] == -2)
                throw std::runtime_error(rel + ": " + in.name + ": cannot find the parcel injection cell");
            in.lookup[k].x = ps[k];
            in.lookup[k].cell = cells[k];
        }
    }
    // OpenFOAM 13 locates each entry's position with a particle constructed
    // for it, which takes a particle id: the injected parcels' origIds start
    // after them.
    if (foundation_) {
        (*origCounter_) += static_cast<label>(in.lookup.size());
        foundationLocateIds_ += static_cast<label>(in.lookup.size());
    }
    // volumeTotal = sum(mDot/rho)*duration
    double v = 0;
    for (const Injector::LookupEntry& e : in.lookup) v += e.mDot / e.rho;
    in.volumeTotal = v * in.duration;
}

void KinematicCloud::setLookupProperties(const Injector& in, std::size_t entry, HostParcels& h, std::size_t k) const {
    // setProperties (U, d and rho are set with the new parcel): T, Cp[, Y[,
    // YGas, YLiquid, YSolid]] over setParcelThermoProperties' values, then
    // checkParcelProperties: the supplied composition sizes, mass0 = mass.
    const Injector::LookupEntry& e = in.lookup[entry];
    if (in.lookupFields < 7) return;
    h.T[k] = static_cast<scalar>(e.T);
    h.Cp[k] = static_cast<scalar>(e.Cp);
    if (in.lookupFields < 8) return;
    const ReactingSettings& r = reacting_;
    scalar* Y = h.Y.data() + k * static_cast<std::size_t>(h.nY);
    const auto check = [&](const std::vector<double>& got, std::size_t want, const char* what) {
        if (got.size() != want)
            throw std::runtime_error("cloud " + name_ + ": injector " + in.name + ": " + what +
                                     " supplied, but size is not compatible with parcel composition: " + what + "(" +
                                     std::to_string(got.size()) + ") vs required composition " + what + "(" +
                                     std::to_string(want) + ")");
    };
    if (in.lookupFields == 8) {
        check(e.Y, r.phases[0].Y0.size(), "YMixture");
        for (std::size_t i = 0; i < e.Y.size(); ++i) Y[i] = static_cast<scalar>(e.Y[i]);
    } else {
        check(e.Y, 3, "Y");
        const std::vector<double>* ph[3] = {&e.YGas, &e.YLiquid, &e.YSolid};
        const char* nm[3] = {"YGas", "YLiquid", "YSolid"};
        for (int j = 0; j < 3; ++j) {
            Y[j] = static_cast<scalar>(e.Y[static_cast<std::size_t>(j)]);
            const std::vector<double>& f = *ph[j];
            check(f, r.phases[static_cast<std::size_t>(j)].Y0.size(), nm[j]);
            const auto o = static_cast<std::size_t>(r.phaseOffset(j));
            for (std::size_t i = 0; i < f.size(); ++i) Y[o + i] = static_cast<scalar>(f[i]);
        }
    }
    const double d = h.d[k];
    h.mass0[k] = static_cast<scalar>(double(h.rho[k]) * (3.14159265358979323846 / 6.0 * (d * d * d)));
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
    // InjectionModel::readDuration: a steady cloud injects for ever.
    in.duration = transient_ ? d.get<double>("duration") : 1e300;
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
    // sumProcArea_: the cumulative patch areas of the processors.
    in.sumProcArea13.assign(1, patchArea);
    if (parallel::active()) {
        in.sumProcArea13 = parallel::allGathervOf(std::vector<double>{patchArea});
        for (std::size_t r = 1; r < in.sumProcArea13.size(); ++r) in.sumProcArea13[r] += in.sumProcArea13[r - 1];
    }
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
    double area = globalScalar01_13() * in.sumProcArea13.back();
    TrackState st;
    st.cell = -1;
    if (in.sumFaceArea13.empty()) return st;
    // The processor whose share of the patch area it falls in.
    if (findArea(in.sumProcArea13, area) != parallel::myRank()) return st;
    const label f = findArea(in.sumFaceArea13, area);
    const label t = findArea(in.sumFaceTriArea13[static_cast<std::size_t>(f)], area);
    // barycentric2D01: s then t, reflected into the triangle.
    double a = rnd13_.scalar01();
    double c = rnd13_.scalar01();
    if (a + c > 1) {
        a = 1 - a;
        c = 1 - c;
    }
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
    if (in.sizeDist == 4) {
        // distributionModels::general::sample: invert the piecewise-linear
        // cumulative distribution.
        const std::vector<double>& x = in.generalX;
        const std::vector<double>& yv = in.generalY;
        const std::vector<double>& I = in.generalIntegral;
        const double y = rnd_.sample01();
        std::size_t n = 1;
        while (I[n] <= y) ++n;  // as OpenFOAM: no bound check
        const double k = (yv[n] - yv[n - 1]) / (x[n] - x[n - 1]);
        const double dd = yv[n - 1] - k * x[n - 1];
        if (in.generalCumulative) return (y - dd) / k;
        const double alpha = y + x[n - 1] * (0.5 * k * x[n - 1] + dd) - I[n - 1];
        if (std::abs(k) > 1e-15) {
            const double p = 2.0 * dd / k;
            const double q = -2.0 * alpha / k;
            const double sqrtEr = std::sqrt(0.25 * p * p - q);
            const double x1 = -0.5 * p + sqrtEr;
            const double x2 = -0.5 * p - sqrtEr;
            return (x1 >= x[n - 1] && x1 <= x[n]) ? x1 : x2;
        }
        return alpha / dd;
    }
    if (in.sizeDist == 3) {
        // distributionModels::RosinRammler::sample
        if (in.rrV2412) {
            // v2412: the distribution truncated to [min, max] by its
            // cumulative values.
            const double u = rnd_.sample01();
            const double qMin = std::pow(in.minValue / in.rrD, in.rrN);
            const double qMax = std::pow(in.maxValue / in.rrD, in.rrN);
            const double r = 1.0 - std::exp(-qMax + qMin);
            return in.rrD * std::pow(qMin - std::log(1.0 - u * r), 1.0 / in.rrN);
        }
        const double K = 1.0 - std::exp(-std::pow((in.maxValue - in.minValue) / in.rrD, in.rrN));
        const double y = rnd_.sample01();
        return in.minValue + in.rrD * std::pow(-std::log(1.0 - y * K), 1.0 / in.rrN);
    }
    // distributionModels::uniform::sample: Random::position(min, max).
    if (in.sizeDist == 2) return in.minValue + rnd_.sample01() * (in.maxValue - in.minValue);
    if (io::esiSince(2112)) {
        // OpenFOAM v2412 (ESI since v2112) distributionModels::normal::sample: the standard
        // normal CDF between the bounds, inverted with Math::erfInv
        // (a = 0.147); mu and sigma are the mean and standard deviation.
        const double mu = in.expectation, sigma = in.variance;
        const double a = (in.minValue - mu) / sigma;
        const double b = (in.maxValue - mu) / sigma;
        const double aPhi = 0.5 * (1.0 + std::erf(a / std::sqrt(2.0)));
        const double bPhi = 0.5 * (1.0 + std::erf(b / std::sqrt(2.0)));
        const double u = rnd_.sample01();
        const double p = u * (bPhi - aPhi) + aPhi;
        const double y = 2.0 * p - 1.0;
        constexpr double ka = 0.147;
        const double k = 2.0 / (ka * 3.14159265358979323846) + 0.5 * std::log(1.0 - y * y);
        const double h = std::log(1.0 - y * y) / ka;
        double e = std::sqrt(-k + std::sqrt(k * k - h));
        if (y < 0) e = -e;
        const double x = mu + sigma * std::sqrt(2.0) * e;
        return std::min(std::max(x, in.minValue), in.maxValue);
    }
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

void KinematicCloud::setPatchGeometry(Injector& in, const std::string& rel, const std::string& key,
                                      const std::string& patch) {
    // patchInjectionBase: the patch faces' triangles, their cell owners and
    // normals, and the processors' shares of the area.
    const PolyMesh& pm = mesh_.mesh();
    const Patch* pp = nullptr;
    for (const Patch& q : pm.patches)
        if (q.name == patch) pp = &q;
    if (!pp) throw std::runtime_error(rel + ": " + key + ": no patch " + patch);
    in.patchBoundaryStart = pp->start - pm.nInternalFaces();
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
            in.triCumulative.push_back(
                mag(faceAreaNormal({pts[static_cast<std::size_t>(tri[t])], pts[static_cast<std::size_t>(tri[t + 1])],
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
}

Vec3 KinematicCloud::randomPointInCell(label cell) {
    // The fallback point of a patch injection: one draw picks a tet of the
    // cell's decomposition by volume, three more a uniform point in it. As in
    // OpenFOAM, the first tet carries no weight of its own and the last takes
    // whatever is left.
    const PolyMesh& pm = mesh_.mesh();
    const auto& offsets = mesh_.cellOffsets();
    const auto& faces = mesh_.cellFaces();
    const auto& bases = mesh_.tetBasePtIs();
    const auto c = static_cast<std::size_t>(cell);
    const D3 cc = d3(mesh_.geometry().cellCentres[c]);
    std::vector<std::array<D3, 3>> tets;
    for (label k = offsets[c]; k < offsets[c + 1]; ++k) {
        const label f = faces[static_cast<std::size_t>(k)];
        const label* fv = pm.face(f);
        const label n = pm.faceSize(f);
        const label base = std::max(bases[static_cast<std::size_t>(f)], label(0));
        for (label t = 1; t < n - 1; ++t) {
            label i = (t + base) % n, j = i == n - 1 ? 0 : i + 1;
            if (pm.owner[static_cast<std::size_t>(f)] != cell) std::swap(i, j);
            tets.push_back({d3(pm.points[static_cast<std::size_t>(fv[base])]),
                            d3(pm.points[static_cast<std::size_t>(fv[i])]),
                            d3(pm.points[static_cast<std::size_t>(fv[j])])});
        }
    }
    const double pick = rnd_.sample01();
    const double volume = mesh_.geometry().cellVolumes[c];
    std::size_t chosen = 0;
    double sum = 0;
    for (std::size_t i = 1; i < tets.size(); ++i) {
        const auto& [b, u, v] = tets[i];
        sum = i + 1 == tets.size() ? 1.0 : sum + std::abs((1.0 / 6.0) * dot(cross(b - cc, u - cc), v - cc)) / volume;
        if (sum > pick) {
            chosen = i;
            break;
        }
    }
    // Draw order: s, t, u from v2412 on; v1912's argument list is evaluated
    // from the right.
    double r[3];
    if (!foundation_ && io::v2412Dialect())
        for (int i = 0; i < 3; ++i) r[i] = rnd_.sample01();
    else
        for (int i = 2; i >= 0; --i) r[i] = rnd_.sample01();
    // Fold the unit cube onto the unit tetrahedron.
    auto [s, t, u] = std::array<double, 3>{r[0], r[1], r[2]};
    if (s + t > 1) {
        s = 1 - s;
        t = 1 - t;
    }
    if (s + t + u > 1) {
        const double old = u;
        if (t + u > 1) {
            u = 1 - s - t;
            t = 1 - old;
        } else {
            u = s + t + u - 1;
            s = 1 - t - old;
        }
    }
    const auto& [b, v1, v2] = tets[chosen];
    const D3 q = (((1 - s - t - u) * cc + s * b) + t * v1) + u * v2;
    return Vec3{static_cast<scalar>(q.x), static_cast<scalar>(q.y), static_cast<scalar>(q.z)};
}

bool KinematicCloud::patchInjectionPosition(Injector& in, Vec3& p, label& cell, bool sFirst, double fraction01) {
    // patchInjectionBase::setPositionAndCell (fraction01 given: its overload
    // with the area fraction, RecycleInteraction in parallel)
    const double areaFraction =
        fraction01 < 0 ? 0.0 + globalSample01() * (in.patchArea - 0.0) : fraction01 * in.patchArea;
    // The processor whose share of the patch area holds areaFraction (none
    // beyond the last).
    if (in.cellOwners.empty()) return false;
    std::size_t proci = 0;
    for (std::size_t i = in.sumTriProc.size(); i-- > 0;)
        if (areaFraction >= in.sumTriProc[i]) {
            proci = i;
            break;
        }
    if (proci != static_cast<std::size_t>(parallel::active() ? parallel::myRank() : 0)) return false;
    const double offset = in.sumTriProc[proci];
    std::size_t tri = 0;
    for (std::size_t i = in.triCumulative.size(); i-- > 0;)
        if (areaFraction > in.triCumulative[i] + offset) {
            tri = i;
            break;
        }
    const auto facei = static_cast<std::size_t>(in.triToFace[tri]);
    cell = in.cellOwners[facei];
    in.lastFace = static_cast<label>(facei);
    const PolyMesh& pm = mesh_.mesh();
    const D3 A = d3(pm.points[static_cast<std::size_t>(in.triPts[3 * tri])]);
    const D3 B = d3(pm.points[static_cast<std::size_t>(in.triPts[3 * tri + 1])]);
    const D3 C = d3(pm.points[static_cast<std::size_t>(in.triPts[3 * tri + 2])]);
    // barycentric2D01(sample01(), sample01()): GCC evaluates the arguments
    // right to left (t first); v2412's barycentric2D01(rnd) draws s first
    // (v2412 cases, or sFirst from the caller).
    double s = 0, t = 0;
    if (sFirst || io::esiSince(2006)) {
        s = rnd_.sample01();
        t = rnd_.sample01();
    } else {
        t = rnd_.sample01();
        s = rnd_.sample01();
    }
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
        if (cell < 0) {
            // Outside the domain (e.g. next to a side wall that leans over
            // the patch): a random point of the face's own cell instead.
            cell = in.cellOwners[facei];
            p = randomPointInCell(cell);
        }
    }
    return true;
}

void KinematicCloud::injectFromFilm() {
    // SurfaceFilmModel::inject (ThermoSurfaceFilm's parcel properties): on
    // each face of the film's patch with a parcel diameter, a parcel at
    // Cf - 1.1 max(d, delta) Sf/|Sf| in the face's cell (particle(mesh,
    // position, celli): tracked from the cell centre), with the cloud's
    // thermo properties (setParcelThermoProperties), then the film's d, U,
    // rho, nParticle = mass/(rho pi/6 d^3), T and Cp; kept if nParticle >
    // 0.001 (the particle counter advances either way). They are appended
    // after the parcels in flight and move over the whole step.
    if (film_.interaction < 0 || filmEject_.empty()) return;
    const PolyMesh& pm = mesh_.mesh();
    if (filmEject_.size() != filmFaces_.size())
        throw std::logic_error("cloud " + name_ + ": setFilmEjection: wrong patch size");
    const std::vector<scalar> dFilm = filmDelta_.toHost();
    const double pi = 3.14159265358979323846;
    HostParcels hn;
    hn.nY = parcels_.nY;
    hn.nSpray = parcels_.nSpray;
    std::vector<Vec3> pos;
    for (std::size_t j = 0; j < filmFaces_.size(); ++j) {
        const FilmEject& e = filmEject_[j];
        // OpenFOAM 13: the faces with ejected mass.
        if (film_.of13 ? !(e.mass > 0) : !(e.d > 0)) continue;
        const auto gf = static_cast<std::size_t>(filmFaces_[j]);
        const label cell = pm.owner[gf];
        const Vec3 Sf = mesh_.geometry().faceAreas[gf];
        const Vec3 Cf = mesh_.geometry().faceCentres[gf];
        const double magSf = std::sqrt(double(dotOF(Sf, Sf)));
        const double offset = std::max(e.d, double(dFilm[j]));
        const double o = (film_.areaFilm ? film_.injectionOffset : 1.1) * offset;
        const Vec3 p{static_cast<scalar>(double(Cf.x) - o * double(Sf.x) / magSf),
                     static_cast<scalar>(double(Cf.y) - o * double(Sf.y) / magSf),
                     static_cast<scalar>(double(Cf.z) - o * double(Sf.z) / magSf)};
        const label oid = (*origCounter_)++;
        const double vol = pi / 6.0 * (e.d * e.d * e.d);
        double np = e.mass / e.rho / vol;
        if (film_.areaFilm && film_.minDiameter != -1 && e.d < film_.minDiameter) np = 0;
        if (!(np > 0.001)) continue;
        TrackState st;
        st.cell = cell;
        st.y = Bary{scalar(1) - 3 * kTrackSmall, kTrackSmall, kTrackSmall, kTrackSmall};
        st.tetFace = mesh_.cellFaces()[static_cast<std::size_t>(mesh_.cellOffsets()[static_cast<std::size_t>(cell)])];
        st.tetPt = 1;
        st.face = -1;
        st.stepFraction = 1;  // checkParcelProperties with lagrangianDt 0
        const label tid = film_.ejectedParcelType >= 0 ? film_.ejectedParcelType : parcelTypeId_;
        pushNewParcel(hn, st, e.U, static_cast<scalar>(e.d), static_cast<scalar>(e.rho), static_cast<scalar>(np), oid,
                      tid);
        const std::size_t k = hn.size() - 1;
        if (reacting_.kind != CloudKind::kinematic) {
            setParcelThermo(hn, k);  // T0, Cp0, Y0; mass0 = mass (film d and rho)
            hn.T[k] = static_cast<scalar>(e.T);
            hn.Cp[k] = static_cast<scalar>(e.Cp);
        }
        pos.push_back(p);
        ++filmInjected_;
    }
    filmEject_.clear();
    const label nNew = static_cast<label>(hn.size());
    if (nNew == 0) return;
    Array<TrackState> S(hn.state);
    Array<Vec3> X(pos);
    {
        TrackState* ps = S.data();
        const Vec3* px = X.data();
        const TrackMeshView mv = mesh_.view();
        label* failed = failed_.data();
        parallel_for(1, VELA_LAMBDA(label) { failed[0] = 0; });
        parallel_for(
            nNew, VELA_LAMBDA(label i) {
                TrackState s = ps[i];
                bool ok = true;
                if (!locateFromCentre(mv, s, px[i], ok)) failed[0] = 1;
                s.stepFraction = 1;
                ps[i] = s;
            });
        if (failed_.toHost()[0])
            throw std::runtime_error("cloud " + name_ +
                                     ": a film parcel's position could not be reached from its cell centre "
                                     "(a position outside the mesh is not supported yet)");
    }
    hn.state = S.toHost();
    HostParcels all = parcels_.download();
    all.nY = hn.nY;
    all.nSpray = hn.nSpray;
    for (std::size_t k = 0; k < hn.size(); ++k) all.append(hn, k);
    parcels_.upload(all);
}

void KinematicCloud::inject(double time, double deltaT) {
    injectFromFilm();
    // InjectionModelList::inject: each model in turn creates its parcels
    // one after the other (the random numbers are drawn here, on the host,
    // in OpenFOAM's order), each parcel then moves over its own Lagrangian
    // time step. Without dispersion the moves draw no random numbers, so all
    // new parcels are placed and moved together afterwards, in creation
    // order.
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
    std::vector<scalar> pHost;         // the carrier pressure (spray parcels)
    std::vector<Vec3> UbHost, UcHost;  // patchInjection patchValue / zeroGradient velocities
    HostParcels keptNew;
    // Places the new parcels (particle(mesh, position, celli): tracking
    // from the cell centre to the position) and moves each over its own
    // Lagrangian time step; the kept ones are collected in keptNew.
    const auto flushInjected = [&]() {
        const label nNew = static_cast<label>(hn.size());
        if (nNew == 0) return;
        if (foundation_) {
            // OpenFOAM 13 tracking::locate (from the cell centre, tet by tet).
            const TrackMeshView hv = mesh_.hostView();
            for (label i = 0; i < nNew; ++i) {
                if (directNew[static_cast<std::size_t>(i)]) continue;
                TrackState& s = hn.state[static_cast<std::size_t>(i)];
                bool outside = false;
                s = locate13(mesh_, hv, pos[static_cast<std::size_t>(i)], s.cell, outside);
                if (outside)
                    throw std::runtime_error("cloud " + name_ +
                                             ": an injection position could not be reached from its cell centre "
                                             "(a position outside the mesh is not supported yet)");
            }
            std::fill(directNew.begin(), directNew.end(), 1);
        }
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
                // v2412 particle::locate (boundaryFail false): a position
                // outside the mesh leaves the parcel on the boundary face
                // the track from the centre reached, without a warning.
                const bool inside = locateFromCentre(mv, s, px[i], ok);
                if (!ok || (!inside && !mv.v2412)) failed[0] = 1;
                ps[i] = s;
            });
        if (failed_.toHost()[0])
            throw std::runtime_error("cloud " + name_ +
                                     ": an injection position could not be reached from its cell centre "
                                     "(a position outside the mesh is not supported yet)");
        hn.state = S.toHost();
        for (std::size_t k = 0; k < hn.size(); ++k) hn.state[k].stepFraction = sf0[k];
        pendingChildren_ = HostParcels{};
        pendingChildren_.nY = hn.nY;
        pendingChildren_.nSpray = hn.nSpray;
        // Foundation: no move at injection (the motion takes the parcels
        // from their step fraction), so the new parcels stay on the host.
        HostParcels moved;
        std::vector<label> kp;
        if (foundation_) {
            moved = hn;
            kp.assign(moved.size(), 1);
        } else {
            ParcelArrays np;
            np.upload(hn);
            Array<scalar> tt(lagDt);
            move(np, 0, true, false, &tt);
            moved = np.download();
            kp = np.keep.toHost();
        }
        keptNew.nY = moved.nY;
        keptNew.nSpray = moved.nSpray;
        // Breakup children of the injection moves join before the parcels
        // (one parcel per flush when there can be children).
        for (std::size_t k = 0; k < pendingChildren_.size(); ++k) keptNew.append(pendingChildren_, k);
        pendingChildren_ = HostParcels{};
        for (std::size_t k = 0; k < moved.size(); ++k)
            if (kp[k]) keptNew.append(moved, k);
        HostParcels empty;
        empty.nY = hn.nY;
        empty.nSpray = hn.nSpray;
        hn = empty;
        pos.clear();
        lagDt.clear();
        sf0.clear();
        directNew.clear();
    };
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
            } else if (in.type == 6) {
                // LookupTableInjection: the injectors times the integral of
                // parcelsPerSecond; the injectors' mDot over the time.
                if (t1 >= 0 && t0 < in.duration) {
                    const double a = std::max(t0, 0.0), b = std::min(t1, in.duration);
                    nInj = double(in.lookup.size()) * in.pps13.integrate13(a, b);
                    for (const Injector::LookupEntry& e : in.lookup) mInj += e.mDot * (b - a);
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
            } else if (in.type == 7) {
                // ConeInjection (v1912): ceil(n parcelsPerInjector V(0,
                // t1)/volumeTotal) less the parcels injected so far.
                if (t0 >= 0.0 && t0 < in.duration) {
                    const double frac = in.flowRateProfile.integrate(0.0, t1) / in.volumeTotal;
                    const auto target =
                        static_cast<label>(std::ceil(double(in.conePos.size()) * in.parcelsPerInjector * frac));
                    newParcels = target - in.parcelsAddedTotal;
                    volume = in.flowRateProfile.integrate(t0, t1);
                }
            } else if (in.type == 2) {
                // ConeNozzleInjection: parcelsPerSecond (no extra parcel),
                // the volume of the flow rate profile
                if (t0 >= 0.0 && t0 < in.duration) {
                    newParcels = static_cast<label>(std::floor((t1 - t0) * in.parcelsPerSecond));
                    volume = in.flowRateProfile.integrate(t0, t1);
                }
            } else if (in.type == 6) {
                // LookupTableInjection: parcelsPerSecond per injector, the
                // injectors' mDot/rho
                if (t0 >= 0.0 && t0 < in.duration) {
                    newParcels =
                        static_cast<label>(std::floor(double(in.lookup.size()) * (t1 - t0) * in.parcelsPerSecond));
                    for (const Injector::LookupEntry& e : in.lookup) volume += e.mDot / e.rho * (t1 - t0);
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
            // time (not offset by SOI, as v1912); manualInjection's is
            // ROOTVSMALL in v1912 and SOI + SMALL in v2412, which spreads the
            // parcels' injection times over 1e-15.
            const double manualEnd = io::esiSince(2112) ? in.SOI + 1e-15 : 1e-150;  // ESI since v2112
            const double timeEnd = in.type == 0                     ? manualEnd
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
                // LookupTableInjection: setPositionAndCell picks a random
                // injector (randomise) but setProperties always takes
                // parcelI*nInjectors/nParcels (as OpenFOAM v1912).
                std::size_t lookupEntry = 0;
                if (in.type == 6) {
                    const label nInj = static_cast<label>(in.lookup.size());
                    label posI = k * nInj / newParcels;
                    if (in.randomise && foundation_) {
                        // OpenFOAM 13 randomGenerator::sampleAB<label>(0, n)
                        posI = static_cast<label>(rnd13_.sample() % static_cast<std::uint64_t>(nInj));
                    } else if (in.randomise) {
                        // Random::position<label>(0, n - 1)
                        posI = std::min(static_cast<label>(rnd_.sample01() * double(nInj)), nInj - 1);
                    }
                    lookupEntry = static_cast<std::size_t>(k * nInj / newParcels);
                    p = in.lookup[static_cast<std::size_t>(posI)].x;
                    cell = in.lookup[static_cast<std::size_t>(posI)].cell;
                    if (cell < 0) continue;  // another processor's
                } else if (in.type == 3) {
                    if (!foundationConePosition(in, p, cell)) continue;
                } else if (foundation_ && in.type == 1) {
                    // On a patch face triangle: placed by its coordinates.
                    st13 = foundationPatchPosition(in);
                    cell = st13.cell;
                    if (cell < 0) continue;  // another processor's
                    direct = true;
                } else if (in.type == 0) {
                    p = in.positions[static_cast<std::size_t>(k)];
                    cell = in.cells[static_cast<std::size_t>(k)];
                    if (cell < 0) continue;  // another processor's
                    if (foundation_) {
                        st13 = in.states13[static_cast<std::size_t>(k)];
                        direct = true;
                    }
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
                } else if (in.type == 7) {
                    if (v2412Injection_ || io::esiSince(2112)) {
                        // ESI since v2112: rnd.shuffle(injectorOrder_) (Fisher-Yates
                        // from the end, Random::position<label>(0, i)).
                        for (label q = static_cast<label>(in.coneOrder.size()) - 1; q > 0; --q) {
                            const label j = std::min(static_cast<label>(rnd_.sample01() * double(q + 1)), q);
                            std::swap(in.coneOrder[static_cast<std::size_t>(j)],
                                      in.coneOrder[static_cast<std::size_t>(q)]);
                        }
                    }
                    const std::size_t i =
                        static_cast<std::size_t>(in.coneOrder[static_cast<std::size_t>(k) % in.conePos.size()]);
                    p = Vec3{static_cast<scalar>(in.conePos[i].x), static_cast<scalar>(in.conePos[i].y),
                             static_cast<scalar>(in.conePos[i].z)};
                    cell = in.coneCells[i];
                    if (cell < 0) continue;  // another processor's
                } else if (in.type == 2) {
                    // ConeNozzleInjection::setPositionAndCell
                    const double tn = timeInj - in.SOI;
                    if (in.movingDirection) {
                        in.direction =
                            D3v{in.directionF[0].value(tn), in.directionF[1].value(tn), in.directionF[2].value(tn)};
                        coneNozzleTangents(in);
                    }
                    const double beta = 2.0 * pi * globalSample01();
                    const double cb = std::cos(beta), sb = std::sin(beta);
                    coneNormal = D3v{in.tanVec1.x * cb + in.tanVec2.x * sb, in.tanVec1.y * cb + in.tanVec2.y * sb,
                                     in.tanVec1.z * cb + in.tanVec2.z * sb};
                    if (in.movingPosition) {
                        // v2412: the injector's place at this parcel's time,
                        // and its velocity since the previous parcel.
                        const D3v pn{in.positionF[0].value(tn), in.positionF[1].value(tn), in.positionF[2].value(tn)};
                        const D3v p0{in.positionF[0].value(in.t0), in.positionF[1].value(in.t0),
                                     in.positionF[2].value(in.t0)};
                        const double dtn = tn - in.t0;
                        if (dtn > 0) in.Uinjector = D3v{(pn.x - p0.x) / dtn, (pn.y - p0.y) / dtn, (pn.z - p0.z) / dtn};
                        in.t0 = tn;
                        p = Vec3{static_cast<scalar>(pn.x), static_cast<scalar>(pn.y), static_cast<scalar>(pn.z)};
                        std::vector<Vec3> ps{p};
                        cell = findOwnedCells(ps)[0];
                        p = ps[0];
                        if (cell == -2)
                            throw std::runtime_error("cloud " + name_ + ": injector " + in.name +
                                                     ": cannot find the parcel injection cell");
                        if (cell < 0) continue;  // another processor's
                    } else if (in.injectionMethod == 0) {
                        in.t0 = tn;
                        p = Vec3{static_cast<scalar>(in.position.x), static_cast<scalar>(in.position.y),
                                 static_cast<scalar>(in.position.z)};
                        cell = in.injectorCell;
                        if (cell < 0) continue;  // another processor's
                    } else {
                        in.t0 = tn;
                        // OpenFOAM v2606 samples the disc radius as
                        // sqrt(rnd) (uniform over the annulus' width
                        // fraction); v2412 and older take rnd itself.
                        const double rnd = globalSample01();
                        const double frac = io::esiVersion() >= 2606 ? std::sqrt(rnd) : rnd;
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
                    if (!patchInjectionPosition(in, p, cell)) continue;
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
                if (rho0FromComposition_) {
                    if (pHost.empty()) pHost = pc_->toHost();
                    rhoP = compositionRho(double(pHost[static_cast<std::size_t>(cell)]), reacting_.T0);
                }
                SprayLiquid sl{};
                if (reacting_.spray) {
                    if (pHost.empty()) pHost = pc_->toHost();
                    sl = sprayLiquid(double(pHost[static_cast<std::size_t>(cell)]), reacting_.T0);
                    rhoP = sl.rho;
                }
                double dk;
                Vec3 U = in.U0;
                if (in.type == 1 && in.velocityType == 1) {
                    if (!Ub_) throw std::logic_error("cloud " + name_ + ": no carrier boundary velocity");
                    if (UbHost.empty()) UbHost = Ub_->toHost();
                    U = UbHost[static_cast<std::size_t>(in.patchBoundaryStart + in.lastFace)];
                } else if (in.type == 1 && in.velocityType == 2) {
                    if (UcHost.empty()) UcHost = U_->toHost();
                    U = UcHost[static_cast<std::size_t>(cell)];
                }
                if (in.type == 6) {
                    const Injector::LookupEntry& e = in.lookup[lookupEntry];
                    U = e.U;
                    dk = e.d;
                    rhoP = e.rho;
                } else if (in.type == 2) {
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
                    if (in.movingPosition)
                        U = Vec3{static_cast<scalar>(Umag * dv.x + in.Uinjector.x),
                                 static_cast<scalar>(Umag * dv.y + in.Uinjector.y),
                                 static_cast<scalar>(Umag * dv.z + in.Uinjector.z)};
                    else
                        U = Vec3{static_cast<scalar>(Umag * dv.x), static_cast<scalar>(Umag * dv.y),
                                 static_cast<scalar>(Umag * dv.z)};
                    dk = sampleSize(in);
                } else if (in.type == 3) {
                    U = foundationConeVelocity(in, p, timeInj - in.SOI, rhoP);
                    dk = sampleSize(in);
                } else if (in.type == 7) {
                    // ConeInjection::setProperties (v1912): the cone angle,
                    // the azimuth, the velocity, then the size.
                    const std::size_t i =
                        static_cast<std::size_t>(in.coneOrder[static_cast<std::size_t>(k) % in.conePos.size()]);
                    const double t = timeInj - in.SOI;
                    const double ti = in.thetaInner.value(t), to = in.thetaOuter.value(t);
                    const double coneAngle = (ti + rnd_.sample01() * (to - ti)) * pi / 180.0;
                    const double alpha = std::sin(coneAngle), dcorr = std::cos(coneAngle);
                    const double beta = 2.0 * pi * rnd_.sample01();
                    const double cb = std::cos(beta), sb = std::sin(beta);
                    const D3v& a = in.coneAxis[i];
                    const D3v& t1 = in.coneTan1[i];
                    const D3v& t2 = in.coneTan2[i];
                    const D3v nrm{alpha * (t1.x * cb + t2.x * sb), alpha * (t1.y * cb + t2.y * sb),
                                  alpha * (t1.z * cb + t2.z * sb)};
                    D3v dv{dcorr * a.x + nrm.x, dcorr * a.y + nrm.y, dcorr * a.z + nrm.z};
                    const double mdv = std::sqrt(dv.x * dv.x + dv.y * dv.y + dv.z * dv.z);
                    dv = mdv < 1e-150 ? D3v{} : D3v{dv.x / mdv, dv.y / mdv, dv.z / mdv};
                    const double Umag = in.coneUmag.value(t);
                    U = Vec3{static_cast<scalar>(Umag * dv.x), static_cast<scalar>(Umag * dv.y),
                             static_cast<scalar>(Umag * dv.z)};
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
                const label oid = (*origCounter_)++;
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
                // v2412: particle(mesh, position, celli) starts at step
                // fraction 1, so on a moving mesh it is located in the moved
                // geometry; checkParcelProperties then sets the step
                // fraction (sf0).
                st.stepFraction = io::esiSince(2012) ? 1 : 0;  // ESI since v2012
                if (direct) st = st13;
                pushNewParcel(hn, st, U, static_cast<scalar>(dk), static_cast<scalar>(rhoP), npS, oid, newTypeId(in));
                // OpenFOAM 13/14 SprayCloud::checkParcelProperties: injector =
                // the injection model's index (v1912 keeps the constructor's 1).
                if (foundation_ && hn.nSpray)
                    hn.spray[(hn.size() - 1) * static_cast<std::size_t>(kSprayFields) + spInjector] =
                        static_cast<scalar>(ii);
                if (reacting_.kind != CloudKind::kinematic) setParcelThermo(hn, hn.size() - 1);
                if (in.type == 6) setLookupProperties(in, lookupEntry, hn, hn.size() - 1);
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
                    sp[spLiquidCore] = reacting_.atomization != 0 ? 1 : 0;  // initLiquidCore
                    // OpenFOAM 13/14 checkParcelProperties: injector = the
                    // injection model's index (v1912/v2412 keep the 1 of
                    // the SprayParcel constructor).
                    if (foundation_) sp[spInjector] = static_cast<scalar>(ii);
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
                // Dispersion and the TAB breakup draw random numbers in
                // the move: each parcel moves before the next is created
                // (OpenFOAM's order). OpenFOAM 13 does not move parcels at
                // injection: the batch stays together (setNumberOfParticles).
                if (!foundation_ && (dispersion_ || film_.interaction == 2 ||
                                     (reacting_.spray && (reacting_.breakup == 2 || reacting_.breakup == 5 ||
                                                          reacting_.breakup == 6 || reacting_.atomization == 2))))
                    flushInjected();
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
                    if (parallel::active()) {
                        // reduce(sumOp): the processors' sums, in double.
                        const std::vector<double> all = parallel::allGathervOf(std::vector<double>{sum});
                        sum = 0;
                        for (const double v : all) sum += v;
                    }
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
    flushInjected();
    if (keptNew.size() > 0) {
        // Kept parcels join the cloud (typeId = injector id), appended on
        // the device (no round trip of the whole cloud).
        ParcelArrays kn;
        kn.upload(keptNew);
        parcels_.appendKept(kn, std::vector<label>(keptNew.size(), 1));
    }
    for (std::size_t ii = 0; ii < injectors_.size(); ++ii)
        if (injAdded[ii] > 0)
            log_ << "\nCloud: " << name_ << " injector: " << injectors_[ii].name << "\n    Added " << injAdded[ii]
                 << " new parcels\n\n";
}

void KinematicCloud::resetRadiationSources() {
    const label nc = mesh_.mesh().nCells;
    if (radAreaP_.size() != nc) {
        radAreaP_.resize(nc);
        radT4_.resize(nc);
        radAreaPT4_.resize(nc);
    }
    scalar* a = radAreaP_.data();
    scalar* t = radT4_.data();
    scalar* at = radAreaPT4_.data();
    parallel_for(
        nc, VELA_LAMBDA(label c) {
            a[c] = 0;
            t[c] = 0;
            at[c] = 0;
        });
}

void KinematicCloud::resetSources() {
    // resetSourceTerms
    const label nc = mesh_.mesh().nCells;
    if (parallelCorrection_ && UTrans_.size() == nc) {
        // The parallel cellValueSourceCorrection estimates the sources of
        // the parcels before a parcel from the last step's totals.
        prevUTrans_ = UTrans_.clone();
        if (hsTrans_.size() > 0) prevHsTrans_ = hsTrans_.clone();
        if (rhoTrans_.size() > 0) prevRhoTrans_ = rhoTrans_.clone();
    }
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

namespace {

// f = f0 + k (f - f0), and f *= k (source relaxation and scaling).
void relaxArray(Array<scalar>& f, const Array<scalar>& f0, scalar k) {
    scalar* a = f.data();
    const scalar* a0 = f0.data();
    parallel_for(f.size(), VELA_LAMBDA(label i) { a[i] = a0[i] + k * (a[i] - a0[i]); });
}

void scaleArray(Array<scalar>& f, scalar k) {
    scalar* a = f.data();
    parallel_for(f.size(), VELA_LAMBDA(label i) { a[i] *= k; });
}

}  // namespace

void KinematicCloud::relaxSources() {
    // KinematicCloud::relax: field = field0 + coeff*(field - field0), with
    // field0 the sources before this evolve (U: UTrans, UCoeff; h: hsTrans,
    // hsCoeff; rho: rhoTrans).
    const SteadyState& c = *steadyCopy_;
    const label nc = mesh_.mesh().nCells;
    {
        const scalar k = static_cast<scalar>(sourceCoeffU_);
        Vec3* ut = UTrans_.data();
        scalar* uc = UCoeff_.data();
        const Vec3* ut0 = c.UTrans.data();
        const scalar* uc0 = c.UCoeff.data();
        parallel_for(
            nc, VELA_LAMBDA(label i) {
                ut[i] = ut0[i] + k * (ut[i] - ut0[i]);
                uc[i] = uc0[i] + k * (uc[i] - uc0[i]);
            });
    }
    if (hsTrans_.size()) {
        const scalar kh = static_cast<scalar>(sourceCoeffH_), kr = static_cast<scalar>(sourceCoeffRho_);
        scalar* hs = hsTrans_.data();
        scalar* hc = hsCoeff_.data();
        scalar* rt = rhoTrans_.data();
        const scalar* hs0 = c.hsTrans.data();
        const scalar* hc0 = c.hsCoeff.data();
        const scalar* rt0 = c.rhoTrans.data();
        parallel_for(
            nc, VELA_LAMBDA(label i) {
                hs[i] = hs0[i] + kh * (hs[i] - hs0[i]);
                hc[i] = hc0[i] + kh * (hc[i] - hc0[i]);
            });
        parallel_for(rhoTrans_.size(), VELA_LAMBDA(label i) { rt[i] = rt0[i] + kr * (rt[i] - rt0[i]); });
    }
    if (c.radAreaP.size() == nc) {
        // ThermoCloud::relaxSources: the radiation sums ("radiation").
        const scalar k = static_cast<scalar>(sourceCoeffRad_);
        const std::array<std::pair<Array<scalar>*, const Array<scalar>*>, 3> radFields{
            {{&radAreaP_, &c.radAreaP}, {&radT4_, &c.radT4}, {&radAreaPT4_, &c.radAreaPT4}}};
        for (const auto& [f, f0] : radFields) relaxArray(*f, *f0, k);
    }
}

// OpenFOAM 13 ConeInjection::setPositionAndCell: the point, or a random
// place on the disc; false where another processor (or none) holds it.
bool KinematicCloud::foundationConePosition(const Injector& in, Vec3& p, label& cell) {
    if (in.injectionMethod == 0) {
        p = in.positions[0];
        cell = in.injectorCell;
        return cell >= 0;
    }
    const double beta = 2 * 3.14159265358979323846 * globalScalar01_13();
    const double frac = globalScalar01_13();
    const D3 n = coneNormalised(in.direction);
    const D3 t1 = normalised13(perpendicular13(n));
    const D3 t2 = normalised13(cross(n, t1));
    const D3 tangent = t1 * std::cos(beta) + t2 * std::sin(beta);
    const double d =
        std::sqrt((1 - frac) * (in.innerDiameter * in.innerDiameter) + frac * (in.outerDiameter * in.outerDiameter));
    const D3 q = D3{in.position.x, in.position.y, in.position.z} + d / 2 * tangent;
    std::vector<Vec3> ps{Vec3{static_cast<scalar>(q.x), static_cast<scalar>(q.y), static_cast<scalar>(q.z)}};
    cell = findOwnedCells(ps)[0];
    p = ps[0];
    if (cell < 0) return false;
    // findCellAtPosition located it with a particle.
    ++(*origCounter_);
    return true;
}

// OpenFOAM 13 ConeInjection::setProperties, the velocity at the time t since
// SOI: the angle from the axis and the tangent (disc: from the position),
// then the magnitude.
Vec3 KinematicCloud::foundationConeVelocity(const Injector& in, const Vec3& p, double t, double rhoP) {
    const double pi = 3.14159265358979323846;
    const D3 n = coneNormalised(in.direction);
    double theta;
    D3 tangent;
    if (in.injectionMethod == 0) {
        const double beta = 2 * pi * rnd13_.scalar01();
        const double frac = rnd13_.scalar01();
        const D3 t1 = normalised13(perpendicular13(n));
        const D3 t2 = normalised13(cross(n, t1));
        tangent = t1 * std::cos(beta) + t2 * std::sin(beta);
        const double ti = in.thetaInner.value(t), to = in.thetaOuter.value(t);
        theta = std::sqrt((1 - frac) * (ti * ti) + frac * (to * to));
    } else {
        const D3 rp = d3(p) - D3{in.position.x, in.position.y, in.position.z};
        const double r = std::sqrt(dot(rp, rp));
        const double frac = (2 * r - in.innerDiameter) / (in.outerDiameter - in.innerDiameter);
        tangent = normalised13(rp);
        theta = (1 - frac) * in.thetaInner.value(t) + frac * in.thetaOuter.value(t);
    }
    const D3 dir = normalised13(std::cos(theta) * n + std::sin(theta) * tangent);
    double Umag;
    if (in.flowType == 0) {
        Umag = in.Umag13.value(t);
    } else {
        const double A = 0.25 * pi * (in.outerDiameter * in.outerDiameter - in.innerDiameter * in.innerDiameter);
        Umag = in.mScale13 * in.massFlowRate13f.value(t) / (rhoP * in.Cd.value(t) * A);
    }
    return Vec3{static_cast<scalar>(Umag * dir.x), static_cast<scalar>(Umag * dir.y),
                static_cast<scalar>(Umag * dir.z)};
}

// OpenFOAM 13 InjectionModel::injectSteadyState of a patchInjection or a
// coneInjection: the parcels of the first second (floor of parcelsPerSecond's
// integral), each placed on a patch face triangle or in the cone's injector,
// with the mass of the first second shared out by
// setNumberOfParticles; stepFraction 0. The parcels go straight into the
// cloud (located by their coordinates).
void KinematicCloud::injectSteadyFoundation(Injector& in, HostParcels& hn) {
    const double pi = 3.14159265358979323846;
    const bool cone = in.type == 3;
    const label nParcels =
        static_cast<label>(std::floor(cone ? in.pps13.integrate13(0, 1) : in.parcelsPerSecond * 1.0));
    const double mass = in.parcelBasis == 2 ? 0.0
                        : cone              ? in.mScale13 * in.massFlowRate13f.integrate13(0, 1)
                                            : in.massFlowRate13 * 1.0;
    const label nGD = mesh_.nGeometricD();
    const int* gD = mesh_.geometricD();
    const Vec3 mid = mesh_.boundsMidpoint();
    // setParcelThermoProperties: the density.
    std::vector<scalar> pHost;
    const auto rhoAt = [&](label cell) {
        if (!rho0FromComposition_) return static_cast<double>(rho0_);
        if (pHost.empty()) pHost = pc_->toHost();
        return static_cast<double>(compositionRho(double(pHost[static_cast<std::size_t>(cell)]), reacting_.T0));
    };
    const std::size_t firstNew = hn.size();
    label added = 0;
    for (label k = 0; k < nParcels; ++k) {
        TrackState st13;
        Vec3 U = in.U0;
        if (cone) {
            Vec3 p;
            label cell;
            if (!foundationConePosition(in, p, cell)) continue;
            // constrainPosition (2-D), then tracking::locate.
            if (nGD <= 2) {
                if (gD[0] == -1) p.x = mid.x;
                if (gD[1] == -1) p.y = mid.y;
                if (gD[2] == -1) p.z = mid.z;
            }
            bool outside = false;
            st13 = locate13(mesh_, mesh_.hostView(), p, cell, outside);
            if (outside)
                throw std::runtime_error("cloud " + name_ + ": injector " + in.name +
                                         ": its position could not be reached from its cell centre");
            U = foundationConeVelocity(in, p, 0, rhoAt(cell));
        } else {
            st13 = foundationPatchPosition(in);
            if (st13.cell < 0) continue;  // another processor's
        }
        const double dk = sampleSize(in);
        if (nGD < 3) {
            if (gD[0] == -1) U.x = 0;
            if (gD[1] == -1) U.y = 0;
            if (gD[2] == -1) U.z = 0;
        }
        const scalar npS = static_cast<scalar>(in.parcelBasis == 2 ? in.nParticleFixed : 0.0);
        pushNewParcel(hn, st13, U, static_cast<scalar>(dk), static_cast<scalar>(rhoAt(st13.cell)), npS,
                      (*origCounter_)++, newTypeId(in));
        if (reacting_.kind != CloudKind::kinematic) setParcelThermo(hn, hn.size() - 1);
        hn.state.back().stepFraction = 0;
        ++added;
    }
    const auto vol = [&](std::size_t k) {
        const double dd = double(hn.d[k]);
        return pi / 6.0 * (dd * dd * dd);
    };
    if (in.parcelBasis != 2) {
        double sum = 0;
        for (std::size_t k = firstNew; k < hn.size(); ++k) sum += (double(hn.rho[k]) * vol(k)) / vol(k);
        if (parallel::active()) {
            const std::vector<double> all = parallel::allGathervOf(std::vector<double>{sum});
            sum = 0;
            for (const double v : all) sum += v;
        }
        for (std::size_t k = firstNew; k < hn.size(); ++k) hn.nParticle[k] = static_cast<scalar>(mass / vol(k) / sum);
    }
    double massAdded = 0;
    for (std::size_t k = firstNew; k < hn.size(); ++k)
        massAdded += double(hn.nParticle[k]) * (double(hn.rho[k]) * vol(k));
    if (parallel::active()) {
        const std::vector<double> all = parallel::allGathervOf(std::vector<double>{massAdded, double(added)});
        massAdded = 0;
        added = 0;
        for (std::size_t r = 0; r + 1 < all.size(); r += 2) {
            massAdded += all[r];
            added += static_cast<label>(all[r + 1]);
        }
    }
    if (added > 0)
        log_ << "\nCloud: " << name_ << " injector: " << in.name << "\n    Added " << added << " new parcels\n\n";
    in.parcelsAddedTotal += added;
    in.massInjected += massAdded;
    ++in.nInjections;
}

void KinematicCloud::injectSteady(double time) {
    // InjectionModel::injectSteadyState: the parcels of the first second of
    // injection, each carrying an equal share of the mass flow rate; they
    // move with the rest of the cloud afterwards.
    const double pi = 3.14159265358979323846;
    const label nGD = mesh_.nGeometricD();
    const int* gD = mesh_.geometricD();
    const Vec3 mid = mesh_.boundsMidpoint();
    HostParcels hn;
    hn.nY = parcels_.nY;
    hn.nSpray = parcels_.nSpray;
    std::vector<Vec3> pos;
    std::vector<scalar> pHost;  // the carrier pressure (spray parcels)
    HostParcels hd;             // OpenFOAM 13 parcels, placed by their coordinates
    hd.nY = parcels_.nY;
    hd.nSpray = parcels_.nSpray;
    for (Injector& in : injectors_) {
        if (foundation_ && (in.type == 1 || in.type == 3)) {
            injectSteadyFoundation(in, hd);
            continue;
        }
        if (in.type != 0 && in.type != 1)
            throw std::logic_error("cloud " + name_ + ": injector " + in.name + " in a steady cloud");
        if (time < in.SOI) continue;
        in.massTotal = in.massFlowRate.value(time);
        in.time0 = 0;
        label added = 0;
        double massAdded = 0;
        // parcelsToInject(0, 1)
        label newParcels = 0;
        if (in.type == 0) {
            newParcels = static_cast<label>(in.positions.size());
        } else if (0.0 < in.duration) {
            const double nParcels = 1.0 * in.parcelsPerSecond;
            // rndGen().globalPosition: the master's draw.
            const double rndPos = 0.0 + globalSample01() * (1.0 - 0.0);
            newParcels = static_cast<label>(std::floor(nParcels));
            if (newParcels > 0 && nParcels - double(newParcels) > rndPos) ++newParcels;
        }
        for (label k = 0; k < newParcels; ++k) {
            const double frac = 1.0 / double(newParcels);
            Vec3 p;
            label cell;
            if (in.type == 0) {
                p = in.positions[static_cast<std::size_t>(k)];
                cell = in.cells[static_cast<std::size_t>(k)];
                if (cell < 0) continue;  // another processor's
            } else if (!patchInjectionPosition(in, p, cell)) {
                continue;
            }
            if (nGD <= 2) {
                if (gD[0] == -1) p.x = mid.x;
                if (gD[1] == -1) p.y = mid.y;
                if (gD[2] == -1) p.z = mid.z;
            }
            // setParcelThermoProperties (spray parcels: the liquids'
            // density at the cell pressure and T0), then setProperties.
            double rhoP = rho0_;
            if (rho0FromComposition_) {
                if (pHost.empty()) pHost = pc_->toHost();
                rhoP = compositionRho(double(pHost[static_cast<std::size_t>(cell)]), reacting_.T0);
            }
            SprayLiquid sl{};
            if (reacting_.spray) {
                if (pHost.empty()) pHost = pc_->toHost();
                sl = sprayLiquid(double(pHost[static_cast<std::size_t>(cell)]), reacting_.T0);
                rhoP = sl.rho;
            }
            const double dk = in.type == 0 ? in.diameters[static_cast<std::size_t>(k)] : sampleSize(in);
            Vec3 U = in.U0;
            if (nGD < 3) {
                if (gD[0] == -1) U.x = 0;
                if (gD[1] == -1) U.y = 0;
                if (gD[2] == -1) U.z = 0;
            }
            // setNumberOfParticles(1, frac, d, rho)
            const double vp = pi / 6.0 * (dk * dk * dk);
            double npart = in.nParticleFixed;
            if (in.parcelBasis == 0)
                npart = (frac * (in.massTotal / rhoP) + in.delayedVolume) / (1 * vp);
            else if (in.parcelBasis == 1)
                npart = in.massTotal / (rhoP * in.volumeTotal);
            const scalar npS = static_cast<scalar>(npart);
            TrackState st;
            st.cell = cell;
            st.y = Bary{scalar(1) - 3 * kTrackSmall, kTrackSmall, kTrackSmall, kTrackSmall};
            st.tetFace =
                mesh_.cellFaces()[static_cast<std::size_t>(mesh_.cellOffsets()[static_cast<std::size_t>(cell)])];
            st.tetPt = 1;
            st.face = -1;
            st.stepFraction = 0;
            pushNewParcel(hn, st, U, static_cast<scalar>(dk), static_cast<scalar>(rhoP), npS, (*origCounter_)++,
                          newTypeId(in));
            if (reacting_.kind != CloudKind::kinematic) setParcelThermo(hn, hn.size() - 1);
            if (reacting_.spray) {
                // SprayCloud: the liquids' Cp, sigma and mu;
                // checkParcelProperties: position0, d0, y0, yDot0, the
                // liquid core.
                const std::size_t kk = hn.size() - 1;
                hn.Cp[kk] = static_cast<scalar>(sl.Cp);
                scalar* sp = hn.spray.data() + kk * kSprayFields;
                sp[spSigma] = static_cast<scalar>(sl.sigma);
                sp[spMu] = static_cast<scalar>(sl.mu);
                sp[spD0] = static_cast<scalar>(dk);
                sp[spY] = static_cast<scalar>(reacting_.y0);
                sp[spYDot] = static_cast<scalar>(reacting_.yDot0);
                sp[spLiquidCore] = reacting_.atomization != 0 ? 1 : 0;  // initLiquidCore
                if (foundation_) sp[spInjector] = static_cast<scalar>(&in - injectors_.data());
                sp[spPos0x] = p.x;
                sp[spPos0y] = p.y;
                sp[spPos0z] = p.z;
            }
            pos.push_back(p);
            ++added;
            massAdded += double(npS) * (rhoP * vp);
        }
        // postInjectCheck: the totals of all processors.
        if (parallel::active()) {
            const std::vector<double> all = parallel::allGathervOf(std::vector<double>{massAdded, double(added)});
            massAdded = 0;
            added = 0;
            for (std::size_t r = 0; r + 1 < all.size(); r += 2) {
                massAdded += all[r];
                added += static_cast<label>(all[r + 1]);
            }
        }
        if (added > 0)
            log_ << "\nCloud: " << name_ << " injector: " << in.name << "\n    Added " << added << " new parcels\n\n";
        in.parcelsAddedTotal += added;
        in.massInjected += massAdded;
        in.time0 = time;
        ++in.nInjections;
    }
    if (hd.size() > 0) {
        HostParcels all = parcels_.download();
        all.nY = hd.nY;
        all.nSpray = hd.nSpray;
        for (std::size_t k = 0; k < hd.size(); ++k) all.append(hd, k);
        parcels_.upload(all);
    }
    appendNewParcels(hn, pos);
}

void KinematicCloud::appendNewParcels(HostParcels& hn, const std::vector<Vec3>& pos) {
    const label nNew = static_cast<label>(hn.size());
    if (nNew == 0) return;
    // particle(mesh, position, celli)
    Array<TrackState> S(hn.state);
    Array<Vec3> X(pos);
    TrackState* ps = S.data();
    const Vec3* px = X.data();
    const TrackMeshView mv = mesh_.view();
    label* failed = failed_.data();
    parallel_for(1, VELA_LAMBDA(label) { failed[0] = 0; });
    parallel_for(
        nNew, VELA_LAMBDA(label i) {
            TrackState s = ps[i];
            bool ok = true;
            // (v2412: a position outside the mesh stays on the boundary face.)
            const bool inside = locateFromCentre(mv, s, px[i], ok);
            if (!ok || (!inside && !mv.v2412)) failed[0] = 1;
            ps[i] = s;
        });
    if (failed_.toHost()[0])
        throw std::runtime_error("cloud " + name_ +
                                 ": an injection position could not be reached from its cell centre "
                                 "(a position outside the mesh is not supported yet)");
    hn.state = S.toHost();
    HostParcels all = parcels_.download();
    all.nY = hn.nY;
    all.nSpray = hn.nSpray;
    for (std::size_t k = 0; k < hn.size(); ++k) all.append(hn, k);
    parcels_.upload(all);
}

void KinematicCloud::steadyEvolve(double time) {
    // KinematicCloud::solve for steady tracking: storeState, preEvolve,
    // evolveCloud (resetSourceTerms, injectSteadyState, Cloud::move over
    // maxTrackTime), relaxSources, info, postEvolve, restoreState.
    steadyCopy_ = std::make_unique<SteadyState>();
    SteadyState& c = *steadyCopy_;
    c.parcels = parcels_.download();
    // The copy's generator is reseeded (Random(rnd, reset = true): seed
    // Pstream::myProcNo()), so every evolve after the first starts from the
    // seed; the first one continues the constructor's draws (a spray
    // cloud's averageParcelMass).
    c.rnd = CloudRandom(parallel::active() ? static_cast<std::uint32_t>(parallel::myRank()) : 0u);
    c.injectors = injectors_;
    // The injectors share their size distributions (and their generators):
    // the copy keeps their state by value.
    std::vector<std::shared_ptr<Distribution13>> distCopy(injectors_.size());
    for (std::size_t i = 0; i < injectors_.size(); ++i)
        if (injectors_[i].dist13) distCopy[i] = std::make_shared<Distribution13>(*injectors_[i].dist13);
    const auto restoreDists = [&] {
        for (std::size_t i = 0; i < injectors_.size() && i < distCopy.size(); ++i)
            if (distCopy[i] && injectors_[i].dist13) *injectors_[i].dist13 = *distCopy[i];
    };
    c.stickMass = stickMass_;
    c.escapeMass = escapeMass_;
    c.stickN = stickN_;
    c.escapeN = escapeN_;
    c.escapedParcels = escapedParcels_;
    c.escapedMass = escapedMass_;
    c.phaseChangeMass = phaseChangeMass_;
    c.devolatilisationMass = devolatilisationMass_;
    c.surfaceReactionMass = surfaceReactionMass_;
    const label nc = mesh_.mesh().nCells;
    if (coupled_) {
        if (UTrans_.size() != nc) resetSources();
        if (reacting_.kind != CloudKind::kinematic && hsTrans_.size() != nc) resetThermoSources();
        c.UTrans.assign(UTrans_.toHost());
        c.UCoeff.assign(UCoeff_.toHost());
        if (hsTrans_.size()) {
            c.hsTrans.assign(hsTrans_.toHost());
            c.hsCoeff.assign(hsCoeff_.toHost());
            c.rhoTrans.assign(rhoTrans_.toHost());
        }
        if (reacting_.radiation) {
            if (radAreaP_.size() != nc) resetRadiationSources();
            c.radAreaP.assign(radAreaP_.toHost());
            c.radT4.assign(radT4_.toHost());
            c.radAreaPT4.assign(radAreaPT4_.toHost());
        }
    }
    // storeState also clones the cloud functions. Their copy constructors
    // drop the .dat file and restart the time origin at 0; ParticleErosion's
    // copy has no Q field, so every evolve after the first creates a fresh
    // one (written at the previous write time, so cleared only now).
    if (!steadyFirst_ && erosionOn_) std::fill(erosionQ_.begin(), erosionQ_.end(), 0.0);
    const SteadyFnState fnCopy = storeSteadyFns();
    const std::vector<double> qCopy = erosionQ_;
    const label counter0 = *origCounter_;
    const CloudRandom rnd0 = rnd_;
    // OpenFOAM 13: the cloud evolves and restoreState takes back the
    // copy's sub-models (injectors, dispersion, ...) but not its generators:
    // the cloud's generator and standard normal carry on from one steady
    // evolve to the next (kept here only for an evolve started again).
    const Random13 rnd13Kept = rnd13_, stdNormal13Kept = stdNormal13_;
    steadyFirst_ = false;
    // A steady move tracks every parcel to the end of maxTrackTime, so the
    // cloud functions' per-parcel hit slots may overflow: the evolve then
    // starts again from the stored state with more slots (its log kept
    // aside until it succeeds).
    for (int attempt = 0;; ++attempt) {
        std::ostringstream evolveLog;
        std::streambuf* const logBuf = log_.rdbuf(evolveLog.rdbuf());
        try {
            log_ << "\nSolving " << mesh_.nGeometricD() << "-D cloud " << name_ << "\n";
            if (voidFraction_) theta_.assign(std::vector<scalar>(mesh_.mesh().nCells, 0));  // preEvolve
            if (coupled_) resetSources();
            injectSteady(time);
            deferOverflow_ = parallel::active();
            overflowNeed_.fill(0);
            linearTrack(static_cast<scalar>(maxTrackTime_));
            deferOverflow_ = false;
            if (parallel::active()) {
                // A slot overflow on any processor: all start again.
                long long need[4];
                for (int k = 0; k < 4; ++k) {
                    const auto all = parallel::allGather(overflowNeed_[static_cast<std::size_t>(k)]);
                    need[k] = *std::max_element(all.begin(), all.end());
                }
                int kind = -1;
                for (int k = 3; k >= 0; --k)
                    if (need[k] > 0) kind = k;
                if (kind >= 0) {
                    int* slots[] = {&postSlots_, &trackSlots_, &wallSlots_, &collectSlots_};
                    for (int k = 0; k < 4; ++k)
                        if (k != kind && need[k] > 0)
                            *slots[k] =
                                static_cast<int>(std::max<long long>(2LL * *slots[k], (long long)need[k] * 3 / 2));
                    throw SlotOverflow("cloud " + name_ + ": parcel hit slots overflowed", kind, (long long)need[kind]);
                }
            }
            if (coupled_) relaxSources();
            info();
            if (voidFraction_) finishTheta();
            log_.rdbuf(logBuf);
            log_ << evolveLog.str();
            break;
        } catch (const SlotOverflow& e) {
            deferOverflow_ = false;
            log_.rdbuf(logBuf);
            int* slots[] = {&postSlots_, &trackSlots_, &wallSlots_, &collectSlots_};
            int& cap = *slots[e.kind];
            if (attempt >= 8 || e.need > (1 << 16)) throw std::runtime_error(e.what());
            cap = static_cast<int>(std::max<long long>(2LL * cap, e.need + e.need / 2));
            parcels_.upload(c.parcels);
            rnd_ = rnd0;
            rnd13_ = rnd13Kept;
            stdNormal13_ = stdNormal13Kept;
            injectors_ = c.injectors;
            restoreDists();
            stickMass_ = c.stickMass;
            escapeMass_ = c.escapeMass;
            stickN_ = c.stickN;
            escapeN_ = c.escapeN;
            escapedParcels_ = c.escapedParcels;
            escapedMass_ = c.escapedMass;
            phaseChangeMass_ = c.phaseChangeMass;
            devolatilisationMass_ = c.devolatilisationMass;
            surfaceReactionMass_ = c.surfaceReactionMass;
            *origCounter_ = counter0;
            if (tracksFn_) *tracksFn_ = fnCopy.tracks;
            faceFns_ = fnCopy.faces;
            collectors_ = fnCopy.collectors;
            cd_ = fnCopy.cd;
            erosionQ_ = qCopy;
            for (PatchPostProcessingFn& f : postFns_) {
                f.header.clear();
                for (auto& t : f.times) t.clear();
                for (auto& v : f.data) v.clear();
            }
        }
    }
    // postEvolve (the cloud functions write at write times), then
    // restoreState also returns them to their stored (empty) state.
    if (steadyWrite_) writeFnsAtWrite(time);
    restoreSteadyFns(fnCopy);
    for (PatchPostProcessingFn& f : postFns_) {
        f.header.clear();
        for (auto& t : f.times) t.clear();
        for (auto& v : f.data) v.clear();
    }
    // restoreState: the parcels, the random numbers and the sub-models
    // (injectors, patch interaction, phase change) as before the evolve;
    // OpenFOAM's particle counter restarts at 0.
    parcels_.upload(c.parcels);
    rnd_ = c.rnd;
    injectors_ = c.injectors;
    restoreDists();
    stickMass_ = c.stickMass;
    escapeMass_ = c.escapeMass;
    stickN_ = c.stickN;
    escapeN_ = c.escapeN;
    escapedParcels_ = c.escapedParcels;
    escapedMass_ = c.escapedMass;
    phaseChangeMass_ = c.phaseChangeMass;
    devolatilisationMass_ = c.devolatilisationMass;
    surfaceReactionMass_ = c.surfaceReactionMass;
    *origCounter_ = 0;
    steadyCopy_.reset();
}

namespace {

// a = n zeros, set on the device.
void zeroedOnDevice(Array<scalar>& a, label n) {
    if (a.size() != n) a = Array<scalar>(n);
    scalar* p = a.data();
    parallel_for(n, VELA_LAMBDA(label i) { p[i] = 0; });
}

}  // namespace

void KinematicCloud::evolve(double time, double deltaT, long long timeIndex, bool writeTime) {
    // cloudSolution::canEvolve
    if (!active_) return;
    // (OpenFOAM 13: solveThisStep only, write times are not special.)
    if (timeIndex >= 0 && (!writeTime || io::foundationDialect()) && timeIndex % calcFrequency_ != 0) return;
    curInfoTime_ = time;
    evolveDeltaT_ = deltaT;
    if ((needsDUcDt() && DUcDtC_.size() == 0) || (needsCurlUc() && curlUcC_.size() == 0))
        refuse("particleForces",
               "cloud " + name_ +
                   ": pressureGradient, virtualMass and SaffmanMeiLiftForce are not supported in this "
                   "solver yet");
    if (!transient_) {
        steadyWrite_ = writeTime;
        curTime_ = time;
        steadyEvolve(time);
        return;
    }
    log_ << "\nSolving " << mesh_.nGeometricD() << "-D cloud " << name_ << "\n";
    // cellValueSourceCorrection's cell masses use the current cell volumes
    // (a moving mesh's, after mesh.update()).
    if (cellValueSourceCorrection_ && mesh_.moving()) cellV_.assign(mesh_.geometry().cellVolumes);
    curTime_ = time;
    // A new trackingData each evolve: zero carrier values until a parcel
    // sets them.
    tdRhoc_ = tdMuc_ = tdTc_ = tdCpc_ = 0;
    tdUc_ = Vec3{0, 0, 0};
    // Zeroed on the device (preEvolve).
    if (voidFraction_) zeroedOnDevice(theta_, mesh_.mesh().nCells);
    if (!fluxFns_.empty()) {
        // Flux::preEvolve
        zeroedOnDevice(fluxAcc_, label(fluxFns_.size()) * mesh_.mesh().nFaces());
        fluxValid_ = true;
    }
    if (reacting_.spray && reacting_.atomization != 0 && pc_) {
        // ThermoCloud::preEvolve: pAmbient = the mean carrier pressure.
        const auto ph = pc_->toHost();
        double sum = 0;
        for (scalar v : ph) sum += double(v);
        pAmbient_ = ph.empty() ? 0.0 : sum / double(ph.size());
    }
    if (coupled_) resetSources();
    if (foundation_) {
        // OpenFOAM 13 Cloud::changeTimeStep: the step fractions are reset
        // before the injection, which then starts new parcels part way
        // through the step.
        const label n = parcels_.size();
        if (n > 0) {
            TrackState* s = parcels_.state.data();
            parallel_for(
                n, VELA_LAMBDA(label i) {
                    s[i].stepFraction = 0;
                    resetBehind(s[i]);
                });
        }
    }
    if (film_.interaction >= 0 && film_.patch < 0)
        throw std::logic_error("cloud " + name_ + ": thermoSurfaceFilm without a surface film region");
    // OpenFOAM v2412 KinematicCloud::preEvolve: the MPPIC averages and the
    // damping and packing fields from the parcels before the injection.
    if (mppicV2412()) mppic_->prepareV2412(parcels_, static_cast<scalar>(deltaT));
    if (freezeParticles_) {
        const label n = parcels_.size();
        if (n > 0) {
            label* act = parcels_.active.data();
            parallel_for(n, VELA_LAMBDA(label i) { act[i] = 0; });
        }
    }
    zoneTime_ = time;
    inject(time, deltaT);
    if (!collision_) {
        // KinematicCloud::motion: Cloud::move over the whole step.
        if (mppic_ && foundation_) {
            foundationMppicMotion(static_cast<scalar>(deltaT));
        } else {
            linearTrack(static_cast<scalar>(deltaT));
            if (mppicV2412()) {
                // v2412: only the isotropy model acts after the move.
                if (mppic_->isotropyActive()) {
                    mppic_->updateAverages(parcels_);
                    mppic_->isotropy(parcels_, static_cast<scalar>(deltaT));
                }
            } else if (mppic_) {
                mppicMotion(static_cast<scalar>(deltaT));
            }
        }
    } else {
        // CollidingCloud::motion: move-collide sub-cycles.
        // PairCollision::nSubCycles: the pair and wall models' counts are
        // each reduced with max over the processors (a processor without
        // parcels counts 1).
        label nSub = collision_->nSubCycles(parcels_, deltaT);
        if (parallel::active()) nSub = static_cast<label>(parallel::max(static_cast<scalar>(nSub)));
        if (nSub > 1) log_ << "    " << nSub << " move-collide subCycles\n";
        const scalar dt = static_cast<scalar>(nSub > 1 ? deltaT / static_cast<double>(nSub) : deltaT);
        // OpenFOAM 13 tracks each sub-cycle over its range of the step's
        // fraction (k/n to (k+1)/n) with the whole step's track time.
        // On a moving mesh each v1912 sub-cycle tracks through its part of
        // the mesh motion (particle::stepFractionSpan, from the sub-cycle
        // times as Time::subCycle and operator++ accumulate them); OpenFOAM
        // 13's step fractions already are the mesh motion's.
        const bool spans = nSub > 1 && mesh_.moving() && !foundation_;
        const double meshDt0 = meshDeltaT_;
        double tSub = time - deltaT;
        // The time value the sub-cycles' moves see (Time::subCycle).
        double tZone = time - deltaT;
        if (mesh_.moving()) collision_->meshMoved();
        collision_->resetStatus();
        for (label k = 0; k < nSub; ++k) {
            if (spans) {
                const double dts = deltaT / static_cast<double>(nSub);
                tSub = tSub + dts;
                mesh_.setStepFractionSpan(static_cast<scalar>(((tSub - dts) - (time - deltaT)) / deltaT),
                                          static_cast<scalar>(dts / deltaT));
                meshDeltaT_ = dts;
            }
            if (nSub > 1) tZone = tZone + deltaT / static_cast<double>(nSub);
            zoneTime_ = nSub > 1 ? tZone : time;
            halfStep(dt);
            if (foundation_) {
                sfEnd_ = static_cast<scalar>(static_cast<double>(k + 1) / static_cast<double>(nSub));
                linearTrack(static_cast<scalar>(deltaT));
                sfEnd_ = 1;
            } else {
                linearTrack(dt);
            }
            // The tangential overlaps grow by USlip times the time's deltaT:
            // the sub-cycle's in v1912 (subCycleTime), the whole step's in
            // OpenFOAM 13 (no sub-cycle time).
            collision_->collide(parcels_, foundation_ ? static_cast<scalar>(deltaT) : dt, *Ub_);
            halfStep(dt);
        }
        collision_->checkStatus();
        if (spans) {
            mesh_.setStepFractionSpan(0, 1);
            meshDeltaT_ = meshDt0;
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
        if (radAreaP_.size() == mesh_.mesh().nCells && sourceCoeffRad_ != 1) {
            // ThermoCloud::scaleSources: the radiation sums.
            const scalar cr = static_cast<scalar>(sourceCoeffRad_);
            for (Array<scalar>* f : {&radAreaP_, &radT4_, &radAreaPT4_}) scaleArray(*f, cr);
        }
    }
    infoWriteTime_ = writeTime;
    info();
    infoWriteTime_ = false;
    // postEvolve: the patch interaction model first.
    recycleParcels();
    if (voidFraction_) finishTheta();
    if (volumeFractionOn_) finishVolumeFraction();
    if (numbersOn() && writeTime) dimensionlessNumbers();
    if (!doseG_.empty()) {
        // ParticleDose::postEvolve: the list keeps its values by position
        // (resized to the parcel count, new entries 0).
        if (doseFields_.size() != doseG_.size())
            throw std::logic_error("cloud " + name_ + ": particleDose: the carrier fields were not set");
        const label n = parcels_.size();
        dose_.resize(static_cast<std::size_t>(n), 0.0);
        const auto st = parcels_.state.toHost();
        for (const std::vector<double>& G : doseFields_)
            for (label i = 0; i < n; ++i)
                dose_[static_cast<std::size_t>(i)] +=
                    G[static_cast<std::size_t>(st[static_cast<std::size_t>(i)].cell)] * deltaT;
    }
    // postEvolve: the cloud functions write at write times.
    if (writeTime) writeFnsAtWrite(time);
}

void KinematicCloud::captureLastCarrier(label n) {
    // The parcels move in order: the trackingData keeps the values of the
    // last one that set them.
    if (n <= 0) return;
    const auto l = lastCarrier_.toHost();
    for (label i = n - 1; i >= 0; --i) {
        const std::size_t k = kLastCarrier * static_cast<std::size_t>(i);
        if (l[k + kLastCarrier - 1] == 0) continue;
        tdRhoc_ = l[k];
        tdUc_ = Vec3{l[k + 1], l[k + 2], l[k + 3]};
        tdMuc_ = l[k + 4];
        tdTc_ = l[k + 5];
        tdCpc_ = l[k + 6];
        return;
    }
}

void KinematicCloud::dimensionlessNumbers() {
    if (reacting_.kind != CloudKind::kinematic) {
        thermoNumbers();
        return;
    }
    // KinematicParcel::Re = rhoc |U - Uc| d / max(muc, ROOTVSMALL) and
    // We = rhoc |U - Uc|^2 d / max(sigma, ROOTVSMALL), with the
    // trackingData's carrier values (shared by all parcels).
    const auto U = parcels_.U.toHost();
    const auto d = parcels_.d.toHost();
    const double rootVSmall = 1e-150;
    reField_.assign(U.size(), 0);
    weField_.assign(U.size(), 0);
    for (std::size_t k = 0; k < U.size(); ++k) {
        const Vec3 dU = U[k] - tdUc_;
        const scalar m2 = dotOF(dU, dU);
        reField_[k] = static_cast<scalar>(tdRhoc_ * std::sqrt(m2) * d[k] / std::max<double>(tdMuc_, rootVSmall));
        weField_[k] = static_cast<scalar>(tdRhoc_ * m2 * d[k] / std::max(weSigma_, rootVSmall));
    }
}

void KinematicCloud::thermoNumbers() {
    // ThermoReynoldsNumber, NusseltNumber, HeatTransferCoeff: the parcel's
    // surface values (ThermoParcel::calcSurfaceValues) from the
    // trackingData's Tc, rhoc and Cpc and the carrier viscosity and
    // conductivity in the parcel's cell (cell interpolation), Re with the
    // trackingData's Uc; RanzMarshall Nu = 2 + 0.6 Re^(1/2) Pr^(1/3) (no
    // heat transfer model: 0), htc = Nu kappas/d (no Bird correction).
    // WeberNumber: reacting clouds rhoc |U - Uc|^2 d / sigma with the
    // carrier interpolated at the parcel and the liquids' sigma at
    // max(p, pMin) and the parcel's T and composition; thermo clouds the
    // kinematic form.
    const ReactingSettings& r = reacting_;
    const auto U = parcels_.U.toHost();
    const auto d = parcels_.d.toHost();
    const auto T = parcels_.T.toHost();
    const auto st = parcels_.state.toHost();
    const std::size_t n = U.size();
    reField_.assign(n, 0);
    weField_.assign(n, 0);
    nuField_.assign(n, 0);
    htcField_.assign(n, 0);
    if (n == 0) return;
    const auto mu = mu_->toHost();
    const auto kappa = kappac_->toHost();
    const double rootVSmall = 1e-150;
    const double tc = tdTc_, rhoc = tdRhoc_, cpc = tdCpc_;
    for (std::size_t k = 0; k < n; ++k) {
        const label c = st[k].cell;
        const SurfaceValues sv = surfaceValues(double(T[k]), tc, rhoc, double(mu[static_cast<std::size_t>(c)]),
                                               double(kappa[static_cast<std::size_t>(c)]), cpc, r.TMin);
        const Vec3 dU = U[k] - tdUc_;
        const double Re = sv.rhos * std::sqrt(double(dotOF(dU, dU))) * double(d[k]) / std::max(sv.mus, rootVSmall);
        reField_[k] = static_cast<scalar>(Re);
        // (the function objects' v2412 form: pow, also for v1912 cases)
        RanzMarshallNu rm = r.ranzMarshall;
        rm.general = true;
        const double Nu = r.heatTransfer ? rm(Re, sv.Pr) : 0.0;
        nuField_[k] = static_cast<scalar>(Nu);
        htcField_[k] = static_cast<scalar>(Nu * sv.kappas / double(d[k]));
    }
    if (!weOn_) return;
    if (r.kind == CloudKind::thermo) {
        for (std::size_t k = 0; k < n; ++k) {
            const Vec3 dU = U[k] - tdUc_;
            weField_[k] =
                static_cast<scalar>(rhoc * double(dotOF(dU, dU)) * double(d[k]) / std::max(weSigma_, rootVSmall));
        }
        return;
    }
    if (r.liquids.names.empty())
        throw std::runtime_error("cloud " + name_ + ": WeberNumber needs the liquids' properties");
    const auto rho = rho_->toHost();
    const auto Uc = U_->toHost();
    const auto p = pc_->toHost();
    std::vector<Vec3> Up;
    if (interpU_ == 1) Up = UP_->toHost();
    const auto Y = parcels_.Y.toHost();
    const std::size_t nY = Y.size() / n;
    const TrackMeshView m = mesh_.hostView();
    const thermo::LiquidMixtureView lv = thermo::mixtureView(r.liquids);
    const std::size_t nL = r.phases[0].Y0.size();
    for (std::size_t k = 0; k < n; ++k) {
        const TrackState& s = st[k];
        const auto c = static_cast<std::size_t>(s.cell);
        Vec3 Ui = Uc[c];
        if (interpU_ == 1) {
            label tri[3];
            faceTriIs(m, s.cell, s.tetFace, s.tetPt, tri);
            const Bary& y = s.y;
            Ui = ((Uc[c] * y.a + Up[static_cast<std::size_t>(tri[0])] * y.b) +
                  Up[static_cast<std::size_t>(tri[1])] * y.c) +
                 Up[static_cast<std::size_t>(tri[2])] * y.d;
        }
        const double pc = std::max(double(p[c]), r.pMin);
        double Yl[thermo::kMaxLiquids] = {}, X[thermo::kMaxLiquids] = {};
        for (std::size_t i = 0; i < nL; ++i) Yl[i] = double(Y[k * nY + i]);
        lv.X(Yl, X);
        const double sigma = lv.sigma(pc, double(T[k]), X);
        const Vec3 dU = U[k] - Ui;
        weField_[k] = static_cast<scalar>(double(rho[c]) * double(dotOF(dU, dU)) * double(d[k]) / sigma);
    }
}

KinematicCloud::SteadyFnState KinematicCloud::storeSteadyFns() const {
    SteadyFnState c;
    if (tracksFn_) c.tracks = *tracksFn_;
    c.faces = faceFns_;
    c.collectors = collectors_;
    c.cd = cd_;
    c.cd0 = cd0_;
    c.cdTime0 = cdTime0_;
    return c;
}

void KinematicCloud::restoreSteadyFns(const SteadyFnState& c) {
    // restoreState: the copies made before the evolve (ParticleTracks: its
    // counters; the face and collector sums; PatchCollisionDensity's fields
    // and time origin). The collectors' outputProperties entries belong to
    // the cloud and are kept.
    if (tracksFn_) *tracksFn_ = c.tracks;
    faceFns_ = c.faces;
    for (FacePostProcessingFn& f : faceFns_) {
        f.timeOld = 0;
        for (auto& z : f.zones) z.file.clear();
    }
    for (std::size_t k = 0; k < collectors_.size(); ++k) {
        ParticleCollectorFn r = c.collectors[k];
        r.propTotal = collectors_[k].propTotal;
        r.propRate = collectors_[k].propRate;
        r.hasProps = collectors_[k].hasProps;
        r.timeOld = 0;
        r.file.clear();
        collectors_[k] = std::move(r);
    }
    cd_ = c.cd;
    cd0_ = c.cd0;
    cdTime0_ = c.cdTime0;
}

void KinematicCloud::writeFnsAtWrite(double time) {
    writePostFns(time);
    // PatchInteractionFields::write: the fields as they stand. Its resets
    // (resetMode timeStep or writeTime) zero the internal field only, so
    // the boundary values (the hits) always accumulate.
    for (PatchInteractionFieldsFn& f : pifFns_) {
        f.massOut = f.mass;
        f.countOut = f.count;
        f.ready = true;
    }
    if (!histFns_.empty()) writeHistograms(time);
    if (!zoneFns_.empty()) writeZoneFns(time);
    if (tracksFn_) writeTracks(time);
    if (!faceFns_.empty()) writeFaceFns(time);
    if (!collectors_.empty()) writeCollectors(time);
    if (collisionDensityOn_) {
        // PatchCollisionDensity::write: the density and its rate since the
        // last write (or the start).
        cdOut_ = cd_;
        cdRate_.resize(cd_.size());
        for (std::size_t k = 0; k < cd_.size(); ++k) cdRate_[k] = (cd_[k] - cd0_[k]) / (time - cdTime0_);
        cd0_ = cd_;
        cdTime0_ = time;
        cdReady_ = true;
    }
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

bool KinematicCloud::mppicV2412() const {
    // OpenFOAM v2412 folds MPPICCloud into KinematicCloud (the corrections
    // act inside the move); a thermo cloud keeps v1912's MPPIC motion.
    return mppic_ && !foundation_ && !collision_ && reacting_.kind == CloudKind::kinematic && io::v2412Dialect();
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

void KinematicCloud::foundationMppicPredictorOnDevice(scalar dt) {
    // foundationMppicMotion's predictor in a serial run, on the device: the
    // same values as its host form (which a decomposed run keeps, since its
    // corrections are gathered across processors), without copying the
    // cloud and the momentum sources to the host and back.
    ParcelArrays saved = parcels_.copyRecords();
    const CloudRandom rndSaved = rnd_;
    const Random13 rnd13Saved = rnd13_;
    const label n0 = saved.size();
    {
        // Each parcel's processor and index (OpenFOAM's id); the copy is a
        // new cloud whose first move resets every step fraction.
        TrackState* ps = parcels_.state.data();
        label* pp = parcels_.origProc.data();
        label* pi = parcels_.origId.data();
        parallel_for(
            n0, VELA_LAMBDA(label k) {
                pp[k] = 0;
                pi[k] = k;
                ps[k].stepFraction = 0;
            });
        parcels_.keep.resize(n0);
        label* pk = parcels_.keep.data();
        parallel_for(n0, VELA_LAMBDA(label k) { pk[k] = 1; });
        if (mppic_->packingActive()) mppic_->storeOwnerAlpha(parcels_);
    }
    // The copy's sources start as the cloud's and are thrown away after.
    Array<Vec3> UTransSaved = UTrans_.clone();
    Array<scalar> UCoeffSaved = UCoeff_.clone();
    const bool hadSources = UTrans_.size() > 0;
    predicting_ = true;
    try {
        linearTrack(dt);
    } catch (...) {
        predicting_ = false;
        throw;
    }
    predicting_ = false;
    if (hadSources) {
        UTrans_ = std::move(UTransSaved);
        UCoeff_ = std::move(UCoeffSaved);
    }
    mppic_->updateAverages(parcels_);
    const label n = parcels_.size();
    // dU = packing correction (or 0), plus the damping correction.
    Array<Vec3> dU(n);
    {
        Vec3* pd = dU.data();
        parallel_for(n, VELA_LAMBDA(label i) { pd[i] = Vec3{0, 0, 0}; });
    }
    if (mppic_->packingActive()) {
        mppic_->packingCorrection(parcels_, dt);
        if (n > 0) dU = parcels_.UCorrect.clone();
    }
    if (mppic_->dampingActive()) {
        mppic_->dampingCorrection(parcels_, dt);
        Vec3* pd = dU.data();
        const Vec3* pc = parcels_.UCorrect.data();
        parallel_for(n, VELA_LAMBDA(label i) { pd[i] = pd[i] + pc[i]; });
    }
    // Back to the parcels they belong to (by index; the predicted copy only
    // loses parcels, so each index is there once at most).
    Array<Vec3> corr(n0);
    {
        Vec3* pc = corr.data();
        parallel_for(n0, VELA_LAMBDA(label k) { pc[k] = Vec3{0, 0, 0}; });
        const label* pp = parcels_.origProc.data();
        const label* pi = parcels_.origId.data();
        const Vec3* pd = dU.data();
        parallel_for(
            n, VELA_LAMBDA(label i) {
                const label id = pi[i];
                if (pp[i] == 0 && id >= 0 && id < n0) pc[id] = pd[i];
            });
    }
    parcels_.setRecords(std::move(saved));
    {
        Vec3* pu = parcels_.U.data();
        const Vec3* pc = corr.data();
        parallel_for(n0, VELA_LAMBDA(label k) { pu[k] = pu[k] + pc[k]; });
    }
    rnd_ = rndSaved;
    rnd13_ = rnd13Saved;
}

void KinematicCloud::foundationMppicMotion(scalar dt) {
    // OpenFOAM 13 MPPICCloud::motion: a copy of the cloud makes a predictor
    // move (its sources, statistics, cloud functions and random draws are
    // thrown away); the damping and packing corrections, both from the
    // averages of the predicted parcels, are added to the velocities the
    // parcels had before it; then the real (corrector) move from the
    // original state, and the isotropy model.
    if ((mppic_->dampingActive() || mppic_->packingActive()) && !parallel::active()) {
        foundationMppicPredictorOnDevice(dt);
    } else if (mppic_->dampingActive() || mppic_->packingActive()) {
        const HostParcels saved = parcels_.download();
        const CloudRandom rndSaved = rnd_;
        const Random13 rnd13Saved = rnd13_;
        const std::size_t n0 = saved.size();
        {
            // Tag each parcel with its processor and index (OpenFOAM's id).
            HostParcels tagged = saved;
            const label me = parallel::active() ? parallel::myRank() : 0;
            // The copy is a new cloud whose first move resets every step
            // fraction (Cloud::changeTimeStep): injected parcels move the
            // whole step in the predictor.
            for (std::size_t k = 0; k < n0; ++k) {
                tagged.origProc[k] = me;
                tagged.origId[k] = static_cast<label>(k);
                tagged.state[k].stepFraction = 0;
            }
            parcels_.upload(tagged);
            if (mppic_->packingActive()) mppic_->storeOwnerAlpha(parcels_);
        }
        // The copy's sources start as the cloud's (they feed its
        // cellValueSourceCorrection) and are thrown away afterwards.
        const std::vector<Vec3> UTransSaved = UTrans_.size() ? UTrans_.toHost() : std::vector<Vec3>();
        const std::vector<scalar> UCoeffSaved = UCoeff_.size() ? UCoeff_.toHost() : std::vector<scalar>();
        predicting_ = true;
        try {
            linearTrack(dt);
        } catch (...) {
            predicting_ = false;
            throw;
        }
        predicting_ = false;
        if (!UTransSaved.empty()) {
            UTrans_.assign(UTransSaved);
            UCoeff_.assign(UCoeffSaved);
        }
        mppic_->updateAverages(parcels_);
        const label n = parcels_.size();
        std::vector<Vec3> dU(static_cast<std::size_t>(n), Vec3{0, 0, 0});
        if (mppic_->packingActive()) {
            mppic_->packingCorrection(parcels_, dt);
            if (n > 0) dU = parcels_.UCorrect.toHost();
        }
        if (mppic_->dampingActive()) {
            mppic_->dampingCorrection(parcels_, dt);
            if (n > 0) {
                const auto d = parcels_.UCorrect.toHost();
                for (label i = 0; i < n; ++i) dU[std::size_t(i)] = dU[std::size_t(i)] + d[std::size_t(i)];
            }
        }
        // Back to the parcels they belong to (by processor and index).
        struct Corr {
            label proc, id;
            Vec3 dU;
        };
        std::vector<Corr> mine;
        {
            const auto pr = n > 0 ? parcels_.origProc.toHost() : std::vector<label>();
            const auto id = n > 0 ? parcels_.origId.toHost() : std::vector<label>();
            for (label i = 0; i < n; ++i)
                mine.push_back(Corr{pr[std::size_t(i)], id[std::size_t(i)], dU[std::size_t(i)]});
        }
        const std::vector<Corr> all = parallel::active() ? parallel::allGathervOf(mine) : mine;
        const label me = parallel::active() ? parallel::myRank() : 0;
        HostParcels h = saved;
        std::vector<Vec3> corr(n0, Vec3{0, 0, 0});
        for (const Corr& c : all)
            if (c.proc == me && c.id >= 0 && std::size_t(c.id) < n0) corr[std::size_t(c.id)] = c.dU;
        for (std::size_t k = 0; k < n0; ++k) h.U[k] = h.U[k] + corr[k];
        parcels_.upload(h);
        rnd_ = rndSaved;
        rnd13_ = rnd13Saved;
    }
    linearTrack(dt);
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
    f(h.UTurb, 1);
    f(h.tTurb, 1);
    f(h.T, 1);
    f(h.Cp, 1);
    f(h.mass0, 1);
    f(h.Y, h.nY);
    f(h.canCombust, 1);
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
    const parallel::DecomposedNcc* ncc = nccTransfer_;
    const int me = parallel::myRank();
    // The processors parcels go to and come from, in ascending order: the
    // processor-patch neighbours (one patch each), or every other processor
    // with non-conformal couples (a ray may hit a face of any of them).
    std::vector<int> peers;
    if (ncc) {
        for (int r = 0; r < parallel::nRanks(); ++r)
            if (r != me) peers.push_back(r);
    } else {
        // (processorCyclic patches add more patches to the same processor)
        for (const auto& p : procPatches_) peers.push_back(p.neighbProcNo);
        std::sort(peers.begin(), peers.end());
        peers.erase(std::unique(peers.begin(), peers.end()), peers.end());
    }
    auto peerOf = [&](int rank) -> std::size_t {
        return static_cast<std::size_t>(std::lower_bound(peers.begin(), peers.end(), rank) - peers.begin());
    };
    auto patchOfFace = [&](label face) -> std::size_t {
        for (std::size_t i = 0; i < procPatches_.size(); ++i)
            if (face >= procPatches_[i].start && face < procPatches_[i].start + procPatches_[i].size) return i;
        throw std::logic_error("cloud " + name_ + ": a parcel left through a face of no processor patch");
    };
    // The receiving patch: the one to the sending processor with the same
    // tag (0 for the processor patch, the cyclic pair's for processorCyclic).
    auto patchOfRank = [&](int rank, int tag) -> std::size_t {
        for (std::size_t i = 0; i < procPatches_.size(); ++i)
            if (procPatches_[i].neighbProcNo == rank && procPatches_[i].tag == tag) return i;
        throw std::logic_error("cloud " + name_ + ": a parcel came from a processor without a processor patch");
    };
    std::size_t perParcel = sizeof(label);  // the transfer kind first
    {
        HostParcels probe;
        probe.nY = parcels_.nY;
        probe.nSpray = parcels_.nSpray;
        forEachParcelField(probe, [&](auto& v, int count) {
            using T = typename std::decay_t<decltype(v)>::value_type;
            perParcel += sizeof(T) * static_cast<std::size_t>(count);
        });
    }
    for (int pass = 0;; ++pass) {
        if (pass > 100000) throw std::runtime_error("cloud " + name_ + ": parcels keep changing processor");
        // The parcels that stopped on a processor face (kind 1, the face
        // index local to the patch) or whose couple ray hit a face of another
        // processor (kind 2, the face of the whole mesh), in parcel order, go
        // there in one message per processor; the others stay in order
        // (deleted ones are dropped).
        std::vector<std::vector<unsigned char>> out(peers.size());
        std::vector<long long> nOut(peers.size(), 0);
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
                // RecycleInteraction::correct: the parcels removed at a
                // recycle patch in this pass, in parcel order.
                std::vector<label> fate;
                if (!recycle_.empty()) {
                    fate = parcels_.fate.toHost();
                    recycled_.nY = h.nY;
                    recycled_.nSpray = h.nSpray;
                }
                for (std::size_t k = 0; k < h.size(); ++k) {
                    if (!keep[k]) {
                        if (!fate.empty() && fate[k] < 0) {
                            recycled_.append(h, k);
                            recycledPair_.push_back(static_cast<int>(-fate[k] - 1));
                        }
                        continue;
                    }
                    if (!sw[k]) {
                        stay.append(h, k);
                        continue;
                    }
                    TrackState& st = h.state[k];
                    int rank = 0;
                    label kind = sw[k];
                    if (kind == 2) {
                        // prepareForNonConformalCyclicTransfer: the face and
                        // the position travel as they are.
                        const label g = st.face;
                        rank = ncc->ownerRankOf(g);
                    } else {
                        const std::size_t i = patchOfFace(st.face);
                        st.face -= procPatches_[i].start;  // prepareForParallelTransfer
                        rank = procPatches_[i].neighbProcNo;
                        kind = 1 + 4 * procPatches_[i].tag;  // the patch pair travels with it
                    }
                    const std::size_t d = peerOf(rank);
                    const auto* kb = reinterpret_cast<const unsigned char*>(&kind);
                    out[d].insert(out[d].end(), kb, kb + sizeof(label));
                    packParcel(h, k, out[d]);
                    ++nOut[d];
                }
                parcels_.upload(stay);
                parcels_.sw.resize(0);
            }
        }
        long long sent = 0;
        for (long long c : nOut) sent += c;
        if (!parallel::any(sent > 0)) break;
        // Counts, then the parcels.
        std::vector<long long> nIn(peers.size(), 0);
        {
            parallel::Exchange ex;
            for (std::size_t i = 0; i < peers.size(); ++i) ex.receive(peers[i], 7441, &nIn[i], sizeof(long long));
            for (std::size_t i = 0; i < peers.size(); ++i) ex.send(peers[i], 7441, &nOut[i], sizeof(long long));
            ex.waitAll();
        }
        std::vector<std::vector<unsigned char>> in(peers.size());
        {
            parallel::Exchange ex;
            for (std::size_t i = 0; i < peers.size(); ++i) {
                in[i].resize(static_cast<std::size_t>(nIn[i]) * perParcel);
                if (nIn[i] > 0) ex.receive(peers[i], 7442, in[i].data(), in[i].size());
            }
            for (std::size_t i = 0; i < peers.size(); ++i)
                if (nOut[i] > 0) ex.send(peers[i], 7442, out[i].data(), out[i].size());
            ex.waitAll();
        }
        // In processor order: correctAfterParallelTransfer (the patch face,
        // its cell, the tet point counted from the other end of the reversed
        // face, reflected) or correctAfterNonConformalCyclicTransfer (located
        // from the hit face's cell, left on the face).
        HostParcels R;
        R.nY = parcels_.nY;
        R.nSpray = parcels_.nSpray;
        const TrackMeshView hv = ncc ? mesh_.hostView() : TrackMeshView{};
        for (std::size_t oi = 0; oi < peers.size(); ++oi) {
            const unsigned char* p = in[oi].data();
            for (long long m = 0; m < nIn[oi]; ++m) {
                label kind = 0;
                std::memcpy(&kind, p, sizeof(label));
                p += sizeof(label);
                unpackParcel(p, R);
                TrackState& st = R.state.back();
                if (kind == 2) {
                    const label lf = ncc->localFaceOf(st.face);
                    if (lf < 0)
                        throw std::logic_error("cloud " + name_ + ": a couple parcel came to the wrong processor");
                    const Vec3 pos{st.y.b, st.y.c, st.y.d};
                    bool ok = true;
                    locate13(hv, st, pos, pm.owner[static_cast<std::size_t>(lf)], ok);
                    if (!ok)
                        throw std::runtime_error("cloud " + name_ +
                                                 ": a parcel crossing a couple could not be located");
                    st.face = st.tetFace;
                    continue;
                }
                const std::size_t pi = patchOfRank(peers[oi], static_cast<int>((kind - 1) / 4));
                if (const Tensor* T = mesh_.processorRotation(procPatches_[pi].patchi)) {
                    // correctAfterParallelTransfer: transformProperties(forwardT)
                    Vec3& U = R.U.back();
                    U = Vec3{T->xx * U.x + T->xy * U.y + T->xz * U.z, T->yx * U.x + T->yy * U.y + T->yz * U.z,
                             T->zx * U.x + T->zy * U.y + T->zz * U.z};
                }
                const label face = procPatches_[pi].start + st.face;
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
                const std::vector<label> fate = recycle_.empty() ? std::vector<label>{} : parcels_.fate.toHost();
                for (std::size_t k = 0; k < keep.size(); ++k)
                    if (keep[k]) {
                        kept.append(h, k);
                        swKept.push_back(sw0[k]);
                    } else if (k < fate.size() && fate[k] < 0) {
                        // RecycleInteraction::correct (see the first pass).
                        recycled_.nY = h.nY;
                        recycled_.nSpray = h.nSpray;
                        recycled_.append(h, k);
                        recycledPair_.push_back(static_cast<int>(-fate[k] - 1));
                    }
                parcels_.upload(kept);
                sw0 = std::move(swKept);
            }
        }
        std::vector<label> keepAll(rkeep.size(), 1);
        const std::vector<label> rfate = recycle_.empty() ? std::vector<label>{} : rp.fate.toHost();
        const bool anyRecycled = std::any_of(rfate.begin(), rfate.end(), [](label f) { return f < 0; });
        const HostParcels rh = anyRecycled ? rp.download() : HostParcels{};
        for (std::size_t k = 0; k < rkeep.size(); ++k) {
            keepAll[k] = rkeep[k];
            if (rkeep[k]) {
                sw0.push_back(rsw[k]);
            } else if (anyRecycled && k < rfate.size() && rfate[k] < 0) {
                // A received parcel that reached a recycle patch.
                recycled_.nY = rh.nY;
                recycled_.nSpray = rh.nSpray;
                recycled_.append(rh, k);
                recycledPair_.push_back(static_cast<int>(-rfate[k] - 1));
            }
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
    lastMoveRemoved_ = false;
    if (n > 0) {
        TrackState* s = parcels_.state.data();
        if (!foundation_)
            parallel_for(
                n, VELA_LAMBDA(label i) {
                    s[i].stepFraction = 0;
                    resetBehind(s[i]);
                });
        move(parcels_, dt, false, correct);
    } else {
        parcels_.sw.resize(0);
    }
    // Parcels received from other processors move on here: their removal
    // flags are not in the move status.
    if (parallel::active()) transferParcels(dt, correct);
    if (parcels_.size() == 0) return;
    if (!parallel::active() && !lastMoveRemoved_) return;
    const auto keep = parcels_.keep.toHost();
    if (recycle_.empty()) {
        parcels_.keepOnly(keep);
        return;
    }
    const HostParcels h = parcels_.download();
    HostParcels kept;
    kept.nY = h.nY;
    kept.nSpray = h.nSpray;
    std::vector<label> fate;
    if (!recycle_.empty()) {
        fate = parcels_.fate.toHost();
        recycled_.nY = h.nY;
        recycled_.nSpray = h.nSpray;
    }
    for (std::size_t k = 0; k < keep.size(); ++k) {
        if (keep[k]) {
            kept.append(h, k);
        } else if (!fate.empty() && fate[k] < 0) {
            // RecycleInteraction: a copy of the parcel as it hit the outlet.
            recycled_.append(h, k);
            recycledPair_.push_back(static_cast<int>(-fate[k] - 1));
        }
    }
    parcels_.upload(kept);
}

void KinematicCloud::recycleParcels() {
    // RecycleInteraction::postEvolve (serial): per recyclePatches entry, its
    // parcels in removal order go to a random point of the inlet patch
    // (patchInjectionBase::setPositionAndCell, relocated from the cell
    // centre) with nParticle *= recycleFraction and the carrier velocity
    // of their cell; they join the cloud at its end.
    if (parallel::active()) {
        recycleParcelsDecomposed();
        return;
    }
    if (recycled_.size() == 0) return;
    const std::vector<Vec3> Uc = U_->toHost();
    HostParcels hn;
    hn.nY = recycled_.nY;
    hn.nSpray = recycled_.nSpray;
    std::vector<Vec3> pos;
    for (std::size_t a = 0; a < recycle_.size(); ++a) {
        RecyclePair& rp = recycle_[a];
        for (std::size_t k = 0; k < recycled_.size(); ++k) {
            if (recycledPair_[k] != static_cast<int>(a)) continue;
            Vec3 p{};
            label cell = -1;
            if (!patchInjectionPosition(rp.inlet, p, cell, true))
                throw std::runtime_error("cloud " + name_ + ": recycleInteraction: inlet patch " + rp.in +
                                         " has no faces");
            hn.append(recycled_, k);
            TrackState& st = hn.state.back();
            st.cell = cell;
            st.y = Bary{scalar(1) - 3 * kTrackSmall, kTrackSmall, kTrackSmall, kTrackSmall};
            st.tetFace =
                mesh_.cellFaces()[static_cast<std::size_t>(mesh_.cellOffsets()[static_cast<std::size_t>(cell)])];
            st.tetPt = 1;
            st.face = -1;
            const std::size_t j = hn.size() - 1;
            hn.nParticle[j] = static_cast<scalar>(double(hn.nParticle[j]) * recycleFraction_);
            hn.U[j] = Uc[static_cast<std::size_t>(cell)];
            ++rp.nInjected;
            const double d = hn.d[j];
            rp.massInjected.cur += double(hn.nParticle[j]) * (double(hn.rho[j]) * (kPi / 6 * (d * d * d)));
            pos.push_back(p);
        }
    }
    recycled_ = HostParcels{};
    recycledPair_.clear();
    appendNewParcels(hn, pos);
}

void KinematicCloud::recycleParcelsDecomposed() {
    // RecycleInteraction::postEvolve (parallel): per recyclePatches entry,
    // each of this processor's parcels in removal order draws fraction01
    // (its own random stream) and goes to the processor whose share of the
    // inlet patch area holds it (whichProc). The receivers take them in
    // processor order, each placed with that fraction (setPositionAndCell's
    // overload, their own random stream for the point), nParticle *=
    // recycleFraction, the carrier velocity; they join the cloud at its end.
    // Collective.
    std::vector<unsigned char> out;
    for (std::size_t a = 0; a < recycle_.size(); ++a) {
        RecyclePair& rp = recycle_[a];
        for (std::size_t k = 0; k < recycled_.size(); ++k) {
            if (recycledPair_[k] != static_cast<int>(a)) continue;
            const double fraction01 = rnd_.sample01();
            const double areaFraction = fraction01 * rp.inlet.patchArea;
            int to = 0;
            for (std::size_t i = rp.inlet.sumTriProc.size(); i-- > 0;)
                if (areaFraction >= rp.inlet.sumTriProc[i]) {
                    to = static_cast<int>(i);
                    break;
                }
            const label al = static_cast<label>(a);
            const auto* b = reinterpret_cast<const unsigned char*>(&al);
            out.insert(out.end(), b, b + sizeof(label));
            b = reinterpret_cast<const unsigned char*>(&to);
            out.insert(out.end(), b, b + sizeof(int));
            b = reinterpret_cast<const unsigned char*>(&fraction01);
            out.insert(out.end(), b, b + sizeof(double));
            packParcel(recycled_, k, out);
        }
    }
    const int nY = parcels_.nY, nSpray = parcels_.nSpray;
    recycled_ = HostParcels{};
    recycledPair_.clear();
    const std::vector<unsigned char> all = parallel::allGathervOf(out);
    if (all.empty()) return;
    const int me = parallel::myRank();
    const std::vector<Vec3> Uc = U_->toHost();
    PendingFates& pf = pendingFates_;
    pf.recycleInjectedN.resize(recycle_.size(), 0);
    pf.recycleInjectedMass.resize(recycle_.size(), 0.0);
    HostParcels R;
    R.nY = nY;
    R.nSpray = nSpray;
    HostParcels hn;
    hn.nY = nY;
    hn.nSpray = nSpray;
    std::vector<Vec3> pos;
    const unsigned char* p = all.data();
    const unsigned char* end = all.data() + all.size();
    while (p < end) {
        label a = 0;
        int to = 0;
        double fraction01 = 0;
        std::memcpy(&a, p, sizeof(label));
        p += sizeof(label);
        std::memcpy(&to, p, sizeof(int));
        p += sizeof(int);
        std::memcpy(&fraction01, p, sizeof(double));
        p += sizeof(double);
        unpackParcel(p, R);
        if (to != me) continue;
        RecyclePair& rp = recycle_[static_cast<std::size_t>(a)];
        Vec3 x{};
        label cell = -1;
        if (!patchInjectionPosition(rp.inlet, x, cell, true, fraction01))
            throw std::logic_error("cloud " + name_ +
                                   ": recycleInteraction: a parcel came to a processor without "
                                   "that part of inlet patch " +
                                   rp.in);
        hn.append(R, R.size() - 1);
        TrackState& st = hn.state.back();
        st.cell = cell;
        st.y = Bary{scalar(1) - 3 * kTrackSmall, kTrackSmall, kTrackSmall, kTrackSmall};
        st.tetFace = mesh_.cellFaces()[static_cast<std::size_t>(mesh_.cellOffsets()[static_cast<std::size_t>(cell)])];
        st.tetPt = 1;
        st.face = -1;
        const std::size_t j = hn.size() - 1;
        hn.nParticle[j] = static_cast<scalar>(double(hn.nParticle[j]) * recycleFraction_);
        hn.U[j] = Uc[static_cast<std::size_t>(cell)];
        const double d = hn.d[j];
        ++pf.recycleInjectedN[static_cast<std::size_t>(a)];
        pf.recycleInjectedMass[static_cast<std::size_t>(a)] +=
            double(hn.nParticle[j]) * (double(hn.rho[j]) * (kPi / 6 * (d * d * d)));
        pos.push_back(x);
    }
    appendNewParcels(hn, pos);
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
    const std::size_t nr = recycle_.size();
    pf.recycleRemovedN.resize(nr, 0);
    pf.recycleInjectedN.resize(nr, 0);
    pf.recycleRemovedMass.resize(nr, 0.0);
    pf.recycleInjectedMass.resize(nr, 0.0);
    std::vector<double> v{double(pf.escapedParcels), pf.escapedMass};
    for (std::size_t g = 0; g < ng; ++g)
        v.insert(v.end(), {double(pf.escapeN[g]), pf.escapeMass[g], double(pf.stickN[g]), pf.stickMass[g]});
    for (std::size_t i = 0; i < nr; ++i)
        v.insert(v.end(), {double(pf.recycleRemovedN[i]), pf.recycleRemovedMass[i], double(pf.recycleInjectedN[i]),
                           pf.recycleInjectedMass[i]});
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
    // RecycleInteraction::info: listCombineGather of every processor's counts.
    for (std::size_t i = 0; i < nr; ++i) {
        const std::size_t o = 2 + 4 * ng + 4 * i;
        RecyclePair& rp = self.recycle_[i];
        rp.nRemoved += static_cast<label>(t[o]);
        rp.massRemoved.cur += t[o + 1];
        rp.nInjected += static_cast<label>(t[o + 2]);
        rp.massInjected.cur += t[o + 3];
    }
    pf = PendingFates{};
}

KinematicCloud::FilmCounts KinematicCloud::filmCountsTotal() const {
    FilmCounts c;
    c.transferred = filmTransferred_;
    c.injected = filmInjected_;
    c.splashed = filmSplashed_;
    c.mass = filmMassTransferred_;
    if (parallel::active()) {
        c.transferred = static_cast<label>(parallel::sum(static_cast<long long>(c.transferred)));
        c.injected = static_cast<label>(parallel::sum(static_cast<long long>(c.injected)));
        c.splashed = static_cast<label>(parallel::sum(static_cast<long long>(c.splashed)));
        c.mass = static_cast<double>(parallel::sum(static_cast<scalar>(c.mass)));
    }
    c.transferred += filmTransferred0_;
    c.injected += filmInjected0_;
    c.splashed += filmSplashed0_;
    c.mass += filmMassTransferred0_;
    return c;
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
    // v2412 SurfaceFilmModel::info also gives the mass absorbed (v1912 and
    // OpenFOAM 13's cloudFilmTransfer do not).
    const FilmCounts fc = film_.interaction >= 0 ? filmCountsTotal() : FilmCounts{};
    if (film_.interaction >= 0 && (film_.areaFilm || (!film_.of13 && io::v2412Dialect())))
        log_ << "    Surface film:\n      - parcels absorbed            = " << fc.transferred
             << "\n      - mass absorbed               = " << num(fc.mass)
             << "\n      - parcels ejected             = " << fc.injected
             << "\n      - new splash parcels          = " << fc.splashed << "\n";
    else if (film_.interaction >= 0)
        log_ << "    Surface film:\n      - parcels absorbed            = " << fc.transferred
             << "\n      - parcels ejected             = " << fc.injected
             << "\n      - new splash parcels          = " << fc.splashed << "\n";
    log_ << "    Parcel fate: system (number, mass)\n"
         << "      - escape                      = " << escapedParcels_ << ", " << num(escapedMass_.total()) << "\n";
    auto groupLines = [&]() {
        if (foundationLocal_) {
            // OpenFOAM 13/14 LocalInteraction::info: the patches with an
            // interaction.
            for (std::size_t i = 0; i < groupNames_.size(); ++i) {
                if (!localActive_[i]) continue;
                log_ << "    Parcel fate (number, mass)      : patch " << groupNames_[i] << "\n"
                     << "      - escape                      = " << escapeN_[i] << ", "
                     << num(escapeMass_[i].total()) << "\n"
                     << "      - stick                       = " << stickN_[i] << ", " << num(stickMass_[i].total())
                     << "\n";
            }
            return;
        }
        for (std::size_t i = 0; i < groupNames_.size(); ++i) {
            // StandardWallInteraction and LocalInteraction word this differently.
            if (interactionModel_ == "localInteraction")
                log_ << "    Parcel fate: patch " << groupNames_[i] << " (number, mass)\n";
            else
                log_ << "    Parcel fate: patch (number, mass) " << groupNames_[i] << "\n";
            log_ << "      - escape                      = " << escapeN_[i] << ", " << num(escapeMass_[i].total())
                 << "\n"
                 << "      - stick                       = " << stickN_[i] << ", " << num(stickMass_[i].total())
                 << "\n";
        }
    };
    if (!multiInteraction_) {
        groupLines();
    } else {
        // MultiInteraction::info: each sub-model reports the escaped parcels
        // of the shared base properties (set by the MultiInteraction at a
        // write, before them), then its own counters.
        if (infoWriteTime_) {
            escapedParcelsW_ = escapedParcels_;
            escapedMassW_ = escapedMass_.total();
        }
        for (const std::string& m : multiModels_) {
            log_ << "Patch interaction model " << m << ":\n"
                 << "    Parcel fate: system (number, mass)\n"
                 << "      - escape                      = " << escapedParcelsW_ << ", " << num(escapedMassW_) << "\n";
            if (m != "recycleInteraction") {
                groupLines();
                continue;
            }
            for (const RecyclePair& rp : recycle_)
                log_ << "    Parcel fate: patch " << rp.out << " (number, mass)\n"
                     << "      - removed    = " << rp.nRemoved << ", " << num(rp.massRemoved.total()) << "\n";
            for (const RecyclePair& rp : recycle_)
                log_ << "    Parcel fate: patch " << rp.in << " (number, mass)\n"
                     << "      - injected   = " << rp.nInjected << ", " << num(rp.massInjected.total()) << "\n";
            if (infoWriteTime_)
                for (RecyclePair& rp : recycle_) {
                    rp.nRemovedW = rp.nRemoved;
                    rp.nInjectedW = rp.nInjected;
                    rp.massRemovedW = rp.massRemoved.total();
                    rp.massInjectedW = rp.massInjected.total();
                    rp.massRemoved.fold();
                    rp.massInjected.fold();
                }
        }
    }
    if (!interactionFile_.empty()) {
        // PatchInteractionModel::info: writeFile columns (charWidth =
        // writePrecision + 8), scalars in scientific notation.
        const int wp = case_.control().writePrecision;
        const int cw = wp + 8;
        std::filesystem::create_directories(std::filesystem::path(interactionFile_).parent_path());
        std::ofstream fo(interactionFile_, interactionHeader_ ? std::ios::app : std::ios::trunc);
        const auto pad = [](const std::string& x, int w) {
            return x.size() < static_cast<std::size_t>(w) ? x + std::string(static_cast<std::size_t>(w) - x.size(), ' ')
                                                          : x;
        };
        const auto sci = [wp](double x) {
            char buf[64];
            std::snprintf(buf, sizeof(buf), "%.*e", wp, x);
            return std::string(buf);
        };
        if (!interactionHeader_) {
            fo << "# Particle patch interaction\n# " << pad("Model", cw - 2) << ": " << interactionModel_ << "\n# "
               << pad("Time", cw - 2);
            for (const char* c : {"escapedParcels", "escapedMass"}) fo << "\t" << pad(c, cw);
            for (const std::string& g : groupNames_)
                for (const char* c : {"_nEscape_0", "_massEscape_0", "_nStick_0", "_massStick_0"})
                    fo << "\t" << pad(g + c, cw);
            fo << "\n";
            interactionHeader_ = true;
        }
        fo << pad(io::timeName(curInfoTime_, case_.control()), cw) << "\t" << escapedParcels_ << "\t"
           << sci(escapedMass_.total());
        for (std::size_t i = 0; i < groupNames_.size(); ++i)
            fo << "\t" << escapeN_[i] << "\t" << sci(escapeMass_[i].total()) << "\t" << stickN_[i] << "\t"
               << sci(stickMass_[i].total());
        fo << "\n";
    }
    if (colliding_) log_ << "    Rotational kinetic energy       = " << num(rke) << "\n";
    if (reacting_.kind != CloudKind::kinematic) {
        // ThermoCloud::info (0, 0 without parcels), ReactingCloud and
        // ReactingMultiphaseCloud: the sub-models' transferred masses.
        const auto T = parcels_.T.toHost();
        double Tmin = 0, Tmax = 0;
        if (!T.empty()) {
            Tmin = *std::min_element(T.begin(), T.end());
            Tmax = *std::max_element(T.begin(), T.end());
        }
        if (parallel::active()) {
            // The extremes over every processor holding parcels.
            const bool any = parallel::sum((long long)(T.empty() ? 0 : 1)) > 0;
            const double lo = parallel::min(T.empty() ? 1e300 : Tmin);
            const double hi = parallel::max(T.empty() ? -1e300 : Tmax);
            Tmin = any ? lo : 0.0;
            Tmax = any ? hi : 0.0;
            // Sub-model masses: the stored value plus every processor's
            // accumulation since the last write.
            for (WriteSum* w : {&phaseChangeMass_, &devolatilisationMass_, &surfaceReactionMass_})
                w->reduce(parallel::sum(static_cast<scalar>(w->cur)));
        }
        log_ << "    Temperature min/max             = " << num(Tmin) << ", " << num(Tmax) << "\n";
        if (reacting_.kind != CloudKind::thermo)
            log_ << "    Mass transfer phase change      = " << num(phaseChangeMass_.total()) << "\n";
        if (reacting_.kind == CloudKind::reactingMultiphase)
            log_ << "    Mass transfer devolatilisation  = " << num(devolatilisationMass_.total()) << "\n";
        if (reacting_.kind == CloudKind::reactingMultiphase || reacting_.kind == CloudKind::heterogeneous)
            log_ << "    Mass transfer surface reaction  = " << num(surfaceReactionMass_.total()) << "\n";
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
        if (parallel::active()) {  // gMin, gMax
            aMin = parallel::min(aMin);
            aMax = parallel::max(aMax);
        }
        log_ << "    Min cell volume fraction        = " << num(aMin) << "\n"
             << "    Max cell volume fraction        = " << num(aMax) << "\n";
        if (aMax >= scalar(1e-15)) {
            scalar nMin = scalar(1e15);  // GREAT
            for (std::size_t c = 0; c < nc; ++c)
                if (occ[c] > 0) nMin = std::min(nMin, occ[c] * aMax / th[c]);
            if (parallel::active()) nMin = parallel::min(nMin);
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
          "FoamFile\n{\n    version     2.0;\n    format      ascii;\n"
       << (io::esiSince(2106) ? "    arch        \"LSB;label=32;scalar=64\";\n" : "") << "    class       " << cls
       << ";\n    location    \"" << loc << "\";\n    object      " << obj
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
    // Cloud::writePositions writes "N\n(\n...\n)\n" per particle; IOFields
    // go through UList::writeList: "N{v}" for two or more equal values,
    // "N(a b)" on one line up to one entry or (contiguous types) ten,
    // else "\nN\n(\n...\n)\n". allowUniform false marks the non-contiguous
    // lists of lists (collision records).
    const bool positions = obj == "positions" || obj == "coordinates";
    bool uniform = !positions && allowUniform && v.size() > 1;
    // List::uniform(): exactly equal values (not equal text).
    for (std::size_t k = 1; uniform && k < v.size(); ++k) uniform = sameValue(v[k], v[0]);
    const bool oneLine = !positions && (v.size() <= 1 || (allowUniform && v.size() <= 10));
    if (uniform) {
        os << v.size() << "{" << toStr(v[0]) << "}";
    } else if (oneLine) {
        os << v.size() << "(";
        for (std::size_t k = 0; k < v.size(); ++k) os << (k ? " " : "") << toStr(v[k]);
        os << ")";
    } else {
        os << (positions ? "" : "\n") << v.size() << "\n(\n";
        for (const T& x : v) os << toStr(x) << "\n";
        os << ")\n";
    }
    os << "\n\n// ************************************************************************* //\n";
}

}  // namespace

namespace {

// OpenFOAM's Ostream text of a scalar list (UList::writeList, ASCII).
std::string foamScalarList(const scalar* v, int n, int prec) {
    std::string o;
    bool uniform = n > 1;
    for (int k = 1; uniform && k < n; ++k) uniform = v[k] == v[0];
    if (uniform) return std::to_string(n) + "{" + fmt(v[0], prec) + "}";
    if (n <= 10) {
        o = std::to_string(n) + "(";
        for (int k = 0; k < n; ++k) o += (k ? " " : "") + fmt(v[k], prec);
        return o + ")";
    }
    o = "\n" + std::to_string(n) + "\n(\n";
    for (int k = 0; k < n; ++k) o += fmt(v[k], prec) + "\n";
    return o + ")\n";
}

bool postFieldSelected(const PatchPostProcessingFn& f, const std::string& name) {
    if (f.fields.empty()) return true;
    for (const auto& [isRe, w] : f.fields)
        if (isRe ? std::regex_match(name, std::regex(w)) : name == w) return true;
    return false;
}

}  // namespace

// writeProperties of the parcel types (particle, Kinematic, Thermo,
// Reacting, ReactingMultiphase), names only for the header.
std::string KinematicCloud::postRecord(const PatchPostProcessingFn& f, const PostHit& h, const scalar* Y, int nY,
                                       label origId, label typeId, scalar mass0, label origProc) const {
    // namesOnly when Y is null (the header).
    const bool names = Y == nullptr && nY < 0;
    const int prec = case_.control().writePrecision;
    std::string o;
    auto num = [&](scalar x) { return fmt(x, prec); };
    auto vec = [&](const Vec3& v) { return "(" + num(v.x) + " " + num(v.y) + " " + num(v.z) + ")"; };
    auto vname = [](const std::string& n, int nc) {
        std::string r = "(";
        for (int i = 0; i < nc; ++i) r += (i ? " " : "") + n + std::to_string(i);
        return r + ")";
    };
    auto prop = [&](const std::string& n, const std::string& value, int nc) {
        if (!postFieldSelected(f, n)) return;
        o += " ";
        o += names ? (nc == 1 ? n : vname(n, nc)) : value;
    };
    auto field = [&](const std::string& n, const scalar* v, int cnt) {
        if (!postFieldSelected(f, n)) return;
        o += " ";
        if (names) {
            o += "N(";
            if (cnt == 0) o += n;
            for (int i = 0; i < cnt; ++i) o += (i ? " " : "") + n + std::to_string(i);
            o += ")";
        } else {
            o += foamScalarList(v, cnt, prec);
        }
    };
    const TrackState& s = h.s;
    std::string pos;
    if (!names) {
        // particle::position(): the barycentric point in its tet.
        const TrackMesh& tm = mesh_;
        Vec3 x;
        if (tm.moving()) {
            x = position(tm.hostView(), s);
        } else {
            const PolyMesh& pm = tm.mesh();
            const label* fv = pm.face(s.tetFace);
            const label nfv = pm.faceSize(s.tetFace);
            label base = tm.tetBasePtIs()[static_cast<std::size_t>(s.tetFace)];
            if (base < 0) base = 0;
            label fp = (s.tetPt + base) % nfv, op = fp == nfv - 1 ? 0 : fp + 1;
            if (pm.owner[static_cast<std::size_t>(s.tetFace)] != s.cell) std::swap(fp, op);
            const Vec3 c = tm.geometry().cellCentres[static_cast<std::size_t>(s.cell)];
            const Vec3 b = pm.points[static_cast<std::size_t>(fv[base])],
                       v1 = pm.points[static_cast<std::size_t>(fv[fp])],
                       v2 = pm.points[static_cast<std::size_t>(fv[op])];
            x = Vec3{baryDot(c.x, b.x, v1.x, v2.x, s.y), baryDot(c.y, b.y, v1.y, v2.y, s.y),
                     baryDot(c.z, b.z, v1.z, v2.z, s.y)};
        }
        pos = vec(x);
    }
    if (foundation_ && !reacting_.spray && (reacting_.kind != CloudKind::kinematic || !colliding_)) {
        // OpenFOAM 13: the parcel's own output (operator<<) after the
        // parcel type's fixed property list; no field selection.
        if (names) {
            o = "(coordinatesa coordinatesb coordinatesc coordinatesd) celli tetFacei tetPti facei stepFraction "
                "behind nBehind origProc origId moving typeId nParticle d dTarget  (Ux Uy Uz) rho age tTurb "
                "(UTurbx UTurby UTurbz)";
            if (reacting_.kind != CloudKind::kinematic) o += " T Cp";
            if (reacting_.kind == CloudKind::reacting || reacting_.kind == CloudKind::reactingMultiphase)
                o += " nPhases(Y1..YN)";
            if (reacting_.kind == CloudKind::reactingMultiphase)
                o += " mass0 nGas(Y1..YN) nLiquid(Y1..YN) nSolid(Y1..YN)";
            return o;
        }
        o = "(" + num(s.y.a) + " " + num(s.y.b) + " " + num(s.y.c) + " " + num(s.y.d) + ") " + std::to_string(s.cell) +
            " " + std::to_string(s.tetFace) + " " + std::to_string(s.tetPt) + " " + std::to_string(s.face) + " " +
            num(s.stepFraction) + " 0 0 " + std::to_string(origProc) + " " + std::to_string(origId) + " " +
            (h.active ? "true" : "false") + " " + std::to_string(typeId) + " " + num(h.nParticle) + " " + num(h.d) +
            " " + num(0) + " " + vec(h.U) + " " + num(h.rho) + " " + num(h.age) + " " + num(h.tTurb) + " " +
            vec(h.UTurb);
        if (reacting_.kind == CloudKind::kinematic) return o;
        o += " " + num(h.T) + " " + num(h.Cp);
        if (reacting_.kind == CloudKind::thermo) return o;
        if (reacting_.kind != CloudKind::reactingMultiphase) {
            const int n = static_cast<int>(reacting_.phases.empty() ? 0 : reacting_.phases[0].names.size());
            o += " " + foamScalarList(Y, n, prec);
            return o;
        }
        o += " " + foamScalarList(Y, 3, prec) + " " + num(mass0);
        const int ids[3] = {reacting_.idGas, reacting_.idLiquid, reacting_.idSolid};
        for (int k = 0; k < 3; ++k) {
            const int ph = ids[k];
            const int cnt = static_cast<int>(reacting_.phases[static_cast<std::size_t>(ph)].names.size());
            o += " " + foamScalarList(Y + reacting_.phaseOffset(ph), cnt, prec);
        }
        return o;
    }
    prop("coordinates", names ? "" : "(" + num(s.y.a) + " " + num(s.y.b) + " " + num(s.y.c) + " " + num(s.y.d) + ")",
         4);
    prop("position", pos, 3);
    prop("celli", std::to_string(s.cell), 1);
    prop("tetFacei", std::to_string(s.tetFace), 1);
    prop("tetPti", std::to_string(s.tetPt), 1);
    prop("facei", std::to_string(s.face), 1);
    prop("stepFraction", names ? "" : num(s.stepFraction), 1);
    prop("origProc", std::to_string(origProc), 1);
    prop("origId", std::to_string(origId), 1);
    prop("active", std::to_string(h.active), 1);
    prop("typeId", std::to_string(typeId), 1);
    prop("nParticle", names ? "" : num(h.nParticle), 1);
    prop("d", names ? "" : num(h.d), 1);
    prop("dTarget", names ? "" : num(0), 1);
    prop("U", names ? "" : vec(h.U), 3);
    prop("rho", names ? "" : num(h.rho), 1);
    prop("age", names ? "" : num(h.age), 1);
    prop("tTurb", names ? "" : num(h.tTurb), 1);
    prop("UTurb", names ? "" : vec(h.UTurb), 3);
    // v2412 KinematicParcel adds the (MPPIC) velocity correction, zero in
    // the clouds these functions run on.
    if (f.v2412) prop("UCorrect", names ? "" : vec(Vec3{0, 0, 0}), 3);
    if (colliding_) {
        // CollidingParcel: force, angular momentum and torque (zero without
        // a collision model, the only colliding case these functions run).
        prop("f", names ? "" : vec(Vec3{0, 0, 0}), 3);
        prop("angularMomentum", names ? "" : vec(Vec3{0, 0, 0}), 3);
        prop("torque", names ? "" : vec(Vec3{0, 0, 0}), 3);
    }
    if (reacting_.kind == CloudKind::kinematic) return o;
    prop("T", names ? "" : num(h.T), 1);
    prop("Cp", names ? "" : num(h.Cp), 1);
    if (reacting_.kind == CloudKind::thermo) return o;
    prop("mass0", names ? "" : num(mass0), 1);
    if (reacting_.kind != CloudKind::reactingMultiphase) {
        // ReactingParcel: Y = the fractions of its one phase.
        field("Y", Y, static_cast<int>(reacting_.phases.empty() ? 0 : reacting_.phases[0].names.size()));
        return o;
    }
    // ReactingMultiphaseParcel: Y = the phase fractions (gas, liquid,
    // solid), then each phase's own fractions.
    field("Y", Y, 3);
    const char* tn[3] = {"YGas", "YLiquid", "YSolid"};
    const int ids[3] = {reacting_.idGas, reacting_.idLiquid, reacting_.idSolid};
    for (int k = 0; k < 3; ++k) {
        const int ph = ids[k];
        const int cnt = static_cast<int>(reacting_.phases[static_cast<std::size_t>(ph)].names.size());
        field(tn[k], Y ? Y + reacting_.phaseOffset(ph) : nullptr, cnt);
    }
    prop("canCombust", std::to_string(h.canCombust), 1);
    return o;
}

bool KinematicCloud::slotOverflow(const SlotOverflow& e) {
    // Decomposed steady evolves: every processor must start the evolve
    // again together, so the overflow waits for steadyEvolve's check.
    if (!deferOverflow_) throw e;
    long long& need = overflowNeed_[static_cast<std::size_t>(e.kind)];
    need = std::max(need, e.need);
    return true;
}

void KinematicCloud::collectPostHits(const ParcelArrays& P) {
    const int kPostHits = postSlots_;
    // CloudFunctionObjectList::postPatch in OpenFOAM's order: the parcels in
    // order, each parcel's hits in turn. The header is set at the first hit
    // of any patch.
    const label n = P.size();
    if (postAny_.toHost()[0] == 0) return;
    for (PatchPostProcessingFn& f : postFns_)
        if (f.header.empty()) f.header = postRecord(f, PostHit{}, nullptr, -1, 0, 0, 0);
    const auto cnt = postHitN_.toHost();
    bool any = false;
    for (label i = 0; i < n; ++i) any = any || cnt[static_cast<std::size_t>(i)] > 0;
    if (!any) return;
    const auto rec = postHit_.toHost();
    const int nY = P.nY;
    const auto Yh = postHitY_.toHost();
    const auto oid = P.origId.toHost();
    const auto tid = P.typeId.toHost();
    const auto oproc = P.origProc.toHost();
    // OpenFOAM 13 separates the processor and the record with a blank.
    const std::string me = std::to_string(parallel::myRank()) + (foundation_ ? " " : "");
    const std::vector<scalar> m0 = P.mass0.size() == n ? P.mass0.toHost() : std::vector<scalar>(n, 0);
    for (label i = 0; i < n; ++i) {
        const label c = cnt[static_cast<std::size_t>(i)];
        if (c > kPostHits &&
            slotOverflow(SlotOverflow("cloud " + name_ + ": a parcel hit the patchPostProcessing patches more than " +
                                          std::to_string(kPostHits) + " times in one move (not supported)",
                                      0, *std::max_element(cnt.begin(), cnt.begin() + n))))
            return;
        for (label k = 0; k < c; ++k) {
            const std::size_t slot = static_cast<std::size_t>(i) * kPostHits + static_cast<std::size_t>(k);
            const PostHit& h = rec[slot];
            const scalar* y = nY > 0 ? Yh.data() + slot * static_cast<std::size_t>(nY) : nullptr;
            static const scalar none = 0;
            // patchInteractionFields: nParticle mass and a count on the face.
            if (!pifFns_.empty()) {
                const double dd = h.d;
                const double mass =
                    double(h.nParticle) * (double(h.rho) * (3.14159265358979323846 / 6.0 * (dd * dd * dd)));
                const std::size_t bf = static_cast<std::size_t>(h.s.face - mesh_.mesh().nInternalFaces());
                for (PatchInteractionFieldsFn& f : pifFns_) {
                    f.mass[bf] += mass;
                    f.count[bf] += 1;
                }
            }
            for (ParticleHistogramFn& f : histFns_) {
                const auto it = std::find(f.patches.begin(), f.patches.end(), h.patch);
                if (it == f.patches.end()) continue;
                const std::size_t lp = static_cast<std::size_t>(it - f.patches.begin());
                if (!(double(f.d[lp].size()) < f.maxStored)) continue;
                f.d[lp].push_back(h.d);
                f.np[lp].push_back(h.nParticle);
            }
            for (PatchPostProcessingFn& f : postFns_) {
                const auto it = std::find(f.patches.begin(), f.patches.end(), h.patch);
                if (it == f.patches.end()) continue;
                const std::size_t lp = static_cast<std::size_t>(it - f.patches.begin());
                if (static_cast<label>(f.data[lp].size()) >= f.maxStored) continue;
                f.times[lp].push_back(curTime_);
                f.data[lp].push_back(me + postRecord(f, h, y ? y : &none, nY, oid[static_cast<std::size_t>(i)],
                                                     tid[static_cast<std::size_t>(i)], m0[static_cast<std::size_t>(i)],
                                                     oproc[static_cast<std::size_t>(i)]));
            }
        }
    }
}

void KinematicCloud::writeHistograms(double time) {
    // ParticleHistogram::write: per patch the stored diameters and
    // nParticle (gathered in processor order) binned in nBins equal bins
    // of [min, max] (label((d - min)/delta), so slightly below min counts
    // in the first bin), the counts accumulated over the writes; written
    // by the master as <patch>.dat (writeFile layout), then cleared.
    const int prec = case_.control().writePrecision;
    const std::size_t cw = static_cast<std::size_t>(prec + 8);
    auto sci = [prec](double v) {
        char b[64];
        std::snprintf(b, sizeof b, "%.*e", prec, v);
        return std::string(b);
    };
    auto pad = [](std::string t, std::size_t w) {
        if (t.size() < w) t.resize(w, ' ');
        return t;
    };
    for (ParticleHistogramFn& f : histFns_) {
        const double delta = (f.hi - f.lo) / double(f.nBins);
        std::vector<double> edges(static_cast<std::size_t>(f.nBins) + 1);
        edges[0] = f.lo;
        for (label i = 0; i < f.nBins; ++i) edges[static_cast<std::size_t>(i) + 1] = f.lo + double(i + 1) * delta;
        const std::string dir = case_.dir() + "/postProcessing/lagrangian/" + name_ + "/" + f.name + "/" +
                                io::timeName(time, case_.control());
        for (std::size_t lp = 0; lp < f.patches.size(); ++lp) {
            std::vector<double> d = f.d[lp], np = f.np[lp];
            if (parallel::active()) {
                d = parallel::allGathervOf(d);
                np = parallel::allGathervOf(np);
            }
            f.d[lp].clear();
            f.np[lp].clear();
            if (parallel::active() && !parallel::master()) continue;
            std::vector<double> n(static_cast<std::size_t>(f.nBins), 0.0);
            std::vector<double>& cum = f.cumulative[lp];
            for (std::size_t j = 0; j < d.size(); ++j) {
                const auto bin = static_cast<label>((d[j] - f.lo) / delta);
                if (bin >= 0 && bin < f.nBins) {
                    n[static_cast<std::size_t>(bin)] += np[j];
                    cum[static_cast<std::size_t>(bin)] += np[j];
                }
            }
            std::filesystem::create_directories(dir);
            const std::string pn = mesh_.mesh().patches[static_cast<std::size_t>(f.patches[lp])].name;
            std::string path = dir + "/" + pn + ".dat";
            if (std::filesystem::exists(path))
                path = dir + "/" + pn + "_" + io::timeName(time, case_.control()) + ".dat";
            std::ofstream os(path);
            os << "# " << pad("nBin", cw - 2) << ": " << f.nBins << "\n";
            os << "# " << pad("min", cw - 2) << ": " << sci(f.lo) << "\n";
            os << "# " << pad("max", cw - 2) << ": " << sci(f.hi) << "\n";
            os << "#\n";
            os << "# " << pad("dEdge1", cw - 2) << "\tdEdge2\tnParticles\tnParticlesCumulative\n";
            for (std::size_t j = 0; j < n.size(); ++j)
                os << sci(edges[j]) << '\t' << sci(edges[j + 1]) << '\t' << sci(n[j]) << '\t' << sci(cum[j]) << "\n";
        }
    }
}

void KinematicCloud::collectZoneHits(label n) {
    // ParticleZoneInfo::postMove records, combined as its postEvolve
    // combines them (parcel and sub-step order): a new parcel starts with
    // time0 = the time value + dt, age dt, d0 and mass0; later records add
    // their dt to the age and replace the position, d and mass.
    const auto cnt = zN_.toHost();
    if (std::none_of(cnt.begin(), cnt.begin() + n, [](label c) { return c > 0; })) return;
    const auto hits = zHit_.toHost();
    for (label k = 0; k < n; ++k)
        for (label h = 0; h < cnt[static_cast<std::size_t>(k)]; ++h) {
            const ZoneHit& r = hits[static_cast<std::size_t>(k) * kSourceSlots + static_cast<std::size_t>(h)];
            for (std::size_t fi = 0; fi < zoneFns_.size(); ++fi) {
                if (!(r.mask & (1u << fi))) continue;
                ParticleZoneInfoFn& f = zoneFns_[fi];
                const long long key = pairKey(r.origProc, r.origId);
                const auto it = f.index.find(key);
                if (it == f.index.end()) {
                    ParticleZoneInfoFn::Rec q;
                    q.origId = r.origId;
                    q.origProc = r.origProc;
                    q.position = r.position;
                    q.time0 = zoneTime_ + double(r.dt);
                    q.age = double(r.dt);
                    q.d0 = q.d = double(r.d);
                    q.mass0 = q.mass = double(r.mass);
                    f.index.emplace(key, f.data.size());
                    f.data.push_back(q);
                    if (r.origProc >= static_cast<label>(f.maxIDs.size()))
                        f.maxIDs.resize(static_cast<std::size_t>(r.origProc) + 1, 0);
                    label& mx = f.maxIDs[static_cast<std::size_t>(r.origProc)];
                    mx = std::max(mx, r.origId);
                } else {
                    ParticleZoneInfoFn::Rec& q = f.data[it->second];
                    q.age += double(r.dt);
                    q.position = r.position;
                    q.d = double(r.d);
                    q.mass = double(r.mass);
                }
            }
        }
}

void KinematicCloud::writeZoneFns(double time) {
    // ParticleZoneInfo::write: <time>/zoneParticles.vtp (the vtk coordSet
    // writer: the positions as points, the values as point data, binary)
    // and <time>/particles.dat (writeFile layout), every parcel recorded so
    // far in the order they first entered the zone.
    const int prec = case_.control().writePrecision;
    const std::size_t cw = static_cast<std::size_t>(prec + 8);
    auto sci = [prec](double v) {
        char b[64];
        std::snprintf(b, sizeof b, "%.*e", prec, v);
        return std::string(b);
    };
    auto pad = [](std::string t, std::size_t w) {
        if (t.size() < w) t.resize(w, ' ');
        return t;
    };
    const std::string tn = io::timeName(time, case_.control());
    using R = ParticleZoneInfoFn::Rec;
    for (ParticleZoneInfoFn& f : zoneFns_) {
        f.hasProps = true;
        // The list written: serial, this rank's records in the order they
        // first entered the zone. Decomposed (ParticleZoneInfo::write): the
        // records binned by (origProc, origID), every rank's bins combined
        // on the master (particleInfoCombineOp: the earliest time0 keeps
        // time0, d0 and mass0, the ages add, the record ending latest gives
        // position, d and mass), in origProc then origID order; only the
        // master writes. Combined in rank order (OpenFOAM's tree gather is
        // the same for two ranks).
        std::vector<R> list = f.data;
        std::vector<label> maxIDs = f.maxIDs;
        if (parallel::active()) {
            const int nr = parallel::nRanks();
            std::vector<label> mine(static_cast<std::size_t>(nr), 0);
            for (std::size_t r = 0; r < f.maxIDs.size() && r < mine.size(); ++r) mine[r] = f.maxIDs[r];
            const std::vector<label> allMax = parallel::allGathervOf(mine);
            maxIDs.assign(static_cast<std::size_t>(nr), 0);
            for (std::size_t k = 0; k < allMax.size(); ++k)
                maxIDs[k % static_cast<std::size_t>(nr)] =
                    std::max(maxIDs[k % static_cast<std::size_t>(nr)], allMax[k]);
            std::vector<int> counts;
            const std::vector<R> all = parallel::allGathervOf(f.data, &counts);
            list.clear();
            if (parallel::master()) {
                std::vector<std::vector<R>> bins(static_cast<std::size_t>(nr));
                for (int r = 0; r < nr; ++r)
                    bins[static_cast<std::size_t>(r)].resize(
                        static_cast<std::size_t>(maxIDs[static_cast<std::size_t>(r)]) + 1);
                std::size_t at = 0;
                for (int c : counts)
                    for (int j = 0; j < c; ++j, ++at) {
                        const R& p2 = all[at];
                        if (p2.origProc < 0 || p2.origProc >= nr || p2.origId < 0 ||
                            p2.origId > maxIDs[static_cast<std::size_t>(p2.origProc)])
                            continue;
                        R& p1 = bins[static_cast<std::size_t>(p2.origProc)][static_cast<std::size_t>(p2.origId)];
                        if (p1.origId == -1) {
                            p1 = p2;
                            continue;
                        }
                        if (p2.time0 < p1.time0) {
                            p1.time0 = p2.time0;
                            p1.d0 = p2.d0;
                            p1.mass0 = p2.mass0;
                        }
                        p1.age += p2.age;
                        if ((p1.time0 + p1.age) < (p2.time0 + p2.age)) {
                            p1.position = p2.position;
                            p1.d = p2.d;
                            p1.mass = p2.mass;
                        }
                    }
                for (const auto& b : bins)
                    for (const R& q : b)
                        if (q.origId != -1) list.push_back(q);
            }
        }
        f.propData = parallel::active() && !parallel::master() ? std::vector<R>{} : list;
        f.propMaxIDs = parallel::active() && !parallel::master() ? std::vector<label>{} : maxIDs;
        if (parallel::active() && !parallel::master()) continue;
        const std::string dir = case_.dir() + "/postProcessing/lagrangian/" + name_ + "/" + f.name + "/" + tn;
        std::filesystem::create_directories(dir);
        std::string path = dir + "/particles.dat";
        if (std::filesystem::exists(path)) path = dir + "/particles_" + tn + ".dat";
        std::ofstream os(path);
        {
            std::ofstream vs(dir + "/zoneParticles.vtp");
            const bool A = false;
            vs << "<?xml version='1.0'?>\n<!-- time='" << tn
               << "' -->\n<VTKFile type='PolyData' version='0.1' byte_order='LittleEndian' header_type='UInt64'>\n"
                  "  <PolyData>\n";
            functionObjects::vtkxml::writeTimeValue(vs, "    ", time, A, prec);
            vs << "    <Piece NumberOfPoints='" << list.size() << "'>\n";
            std::vector<Vec3> pts;
            for (const auto& q : list) pts.push_back(q.position);
            functionObjects::vtkxml::writePoints(vs, pts, A, prec);
            vs << "      <PointData>\n";
            auto ints = [&](const char* nm, auto get) {
                std::vector<std::int32_t> v;
                for (const auto& q : list) v.push_back(static_cast<std::int32_t>(get(q)));
                functionObjects::vtkxml::openArray(vs, "Int32", nm, 1, A);
                functionObjects::vtkxml::writeData(vs, v, A, prec);
                vs << "        </DataArray>\n";
            };
            auto floats = [&](const char* nm, auto get) {
                std::vector<float> v;
                for (const auto& q : list) v.push_back(static_cast<float>(get(q)));
                functionObjects::vtkxml::openArray(vs, "Float32", nm, 1, A);
                functionObjects::vtkxml::writeData(vs, v, A, prec);
                vs << "        </DataArray>\n";
            };
            ints("origID", [](const R& q) { return q.origId; });
            ints("origProc", [](const R& q) { return q.origProc; });
            floats("time0", [](const R& q) { return q.time0; });
            floats("age", [](const R& q) { return q.age; });
            floats("d0", [](const R& q) { return q.d0; });
            floats("d", [](const R& q) { return q.d; });
            floats("mass0", [](const R& q) { return q.mass0; });
            floats("mass", [](const R& q) { return q.mass; });
            vs << "      </PointData>\n    </Piece>\n  </PolyData>\n</VTKFile>\n";
        }
        os << "# " << pad("cellZone", cw - 2) << ": " << f.zone << "\n";
        os << "# " << pad("time", cw - 2) << ": " << sci(time) << "\n";
        os << "#\n";
        os << "# " << pad("origID", cw - 2) << "\torigProc\t(x y z)\ttime0\tage\td0\td\tmass0\tmass\n";
        for (const auto& q : list)
            os << q.origId << ' ' << q.origProc << " (" << sci(q.position.x) << ' ' << sci(q.position.y) << ' '
               << sci(q.position.z) << ") " << sci(q.time0) << ' ' << sci(q.age) << ' ' << sci(q.d0) << ' ' << sci(q.d)
               << ' ' << sci(q.mass0) << ' ' << sci(q.mass) << "\n";
    }
}

void KinematicCloud::writePostFns(double time) {
    // PatchPostProcessing::write: <patch>.post per patch, sorted by time.
    // Decomposed: the processors' entries gathered on the master in
    // processor order (its own header line), which writes the file.
    const int prec = case_.control().writePrecision;
    for (PatchPostProcessingFn& f : postFns_) {
        if (parallel::active()) {
            for (std::size_t lp = 0; lp < f.patches.size(); ++lp) {
                f.times[lp] = parallel::allGathervOf(f.times[lp]);
                std::vector<char> bytes;
                for (const std::string& line : f.data[lp]) {
                    bytes.insert(bytes.end(), line.begin(), line.end());
                    bytes.push_back('\0');
                }
                const std::vector<char> all = parallel::allGathervOf(bytes);
                f.data[lp].clear();
                std::size_t b = 0;
                for (std::size_t e = 0; e < all.size(); ++e)
                    if (all[e] == '\0') {
                        f.data[lp].emplace_back(all.begin() + static_cast<std::ptrdiff_t>(b),
                                                all.begin() + static_cast<std::ptrdiff_t>(e));
                        b = e + 1;
                    }
            }
            if (!parallel::master()) {
                for (std::size_t lp = 0; lp < f.patches.size(); ++lp) {
                    f.times[lp].clear();
                    f.data[lp].clear();
                }
                continue;
            }
        }
        const std::string dir = case_.dir() + "/postProcessing/lagrangian/" + name_ + "/" + f.name + "/" +
                                io::timeName(time, case_.control());
        std::filesystem::create_directories(dir);
        // OpenFOAM 13 writes the parcel type's property list as the header
        // even when no parcel has hit (v1912 only once one has).
        if (foundation_ && f.header.empty()) f.header = postRecord(f, PostHit{}, nullptr, -1, 0, 0, 0);
        for (std::size_t lp = 0; lp < f.patches.size(); ++lp) {
            const std::string& pn = mesh_.mesh().patches[static_cast<std::size_t>(f.patches[lp])].name;
            std::ofstream os(dir + "/" + pn + (f.v2412 ? ".dat" : ".post"));
            if (f.v2412) {
                // writeFile::writeCommented ("#", then "Time" left-aligned
                // in writePrecision + 6 characters), then the header as a
                // quoted string (it starts with its separator).
                std::string t = "Time";
                t.resize(std::max<std::size_t>(t.size(), static_cast<std::size_t>(prec + 6)), ' ');
                os << "# " << t << " currentProc";
                if (!f.header.empty()) os << " \"" << f.header << "\"";
                os << "\n";
            } else {
                os << "# Time currentProc " << f.header << "\n";
            }
            std::vector<std::size_t> idx(f.times[lp].size());
            for (std::size_t k = 0; k < idx.size(); ++k) idx[k] = k;
            std::stable_sort(idx.begin(), idx.end(),
                             [&](std::size_t a, std::size_t b) { return f.times[lp][a] < f.times[lp][b]; });
            for (std::size_t k : idx) {
                if (f.v2412) {
                    // writeFile streams are scientific.
                    char t[64];
                    std::snprintf(t, sizeof t, "%.*e", prec, f.times[lp][k]);
                    os << t << '\t' << f.data[lp][k] << "\n";
                } else {
                    os << fmt(f.times[lp][k], prec) << ' ' << f.data[lp][k] << "\n";
                }
            }
            f.times[lp].clear();
            f.data[lp].clear();
        }
    }
}

void KinematicCloud::readFacePostProcessing(const std::string& name, const io::Dictionary& fd) {
    // FacePostProcessing: surfaceFormat, resetOnWrite, log, faceZones (names
    // not found are skipped); the zones' sizes and areas (coupled faces
    // counted on their owner side), the log file's header.
    FacePostProcessingFn f;
    f.name = name;
    f.surfaceFormat = fd.get<std::string>("surfaceFormat");
    f.resetOnWrite = fd.get<bool>("resetOnWrite");
    f.log = fd.get<bool>("log");
    const int prec = case_.control().writePrecision;
    f.precision = prec;
    if (f.surfaceFormat != "none" && f.surfaceFormat != "vtk")
        refuse("cloudFunctions", "cloud " + name_ + ": " + name + ": surfaceFormat " + f.surfaceFormat +
                                     " is not supported yet (vtk, none)");
    if (const io::Dictionary* fo = fd.findDict("formatOptions"))
        if (const io::Dictionary* v = fo->findDict("vtk")) {
            f.ascii = v->getOrDefault<std::string>("format", "binary") == "ascii";
            f.precision = v->getOrDefault<int>("precision", prec);
        }
    // OpenFOAM 13's surfaceWriter: writeFormat in the function's dictionary,
    // ASCII by default.
    if (foundation_) f.ascii = fd.getOrDefault<std::string>("writeFormat", "ascii") != "binary";
    const double t0 = userToSeconds(io::startTimeDir(case_.dataDir(), case_.control()).value);
    f.timeOld = t0;
    io::MeshExtras extras;
    const PolyMesh pmFull = io::readPolyMesh(io::polyMeshDir(case_.dataDir()), &extras, false);
    const PolyMesh& pm = mesh_.mesh();
    const std::vector<Vec3>& Sf = mesh_.geometry().faceAreas;
    for (const std::string& zn : fd.get<std::vector<std::string>>("faceZones")) {
        const io::Zone* zone = nullptr;
        for (const io::Zone& z : extras.faceZones)
            if (z.name == zn) zone = &z;
        if (!zone) continue;
        FacePostProcessingFn::Zone z;
        z.name = zn;
        z.faces = zone->labels;
        const std::size_t nf = z.faces.size();
        z.mass.assign(nf, 0.0);
        z.massTotal.assign(nf, 0.0);
        z.massFlowRate.assign(nf, 0.0);
        for (std::size_t j = 0; j < nf; ++j) z.index.emplace(z.faces[j], static_cast<label>(j));
        std::size_t nfAll = nf;
        if (parallel::active()) {
            long long all = 0;
            for (long long c : parallel::allGathervOf(std::vector<long long>{static_cast<long long>(nf)})) all += c;
            nfAll = static_cast<std::size_t>(all);
        }
        log_ << "        " << zn << " faces: " << nfAll << "\n";
        double area = 0;
        for (label fi : z.faces) {
            if (fi >= pm.nInternalFaces()) {
                // Coupled patches: the owner side only.
                const Patch* pp = nullptr;
                for (const Patch& q : pm.patches)
                    if (fi >= q.start && fi < q.start + q.size) pp = &q;
                const io::PatchInfo* info =
                    pp ? &extras.patches[static_cast<std::size_t>(pp - pm.patches.data())] : nullptr;
                if (info && info->type == "processor") {
                    // coupledPolyPatch::owner(): the lower processor.
                    if (info->dict.getOrDefault<label>("myProcNo", 0) >
                        info->dict.getOrDefault<label>("neighbProcNo", 0))
                        continue;
                } else if (info && (info->type == "cyclic" || info->type == "cyclicAMI")) {
                    if (info->type != "cyclic")
                        refuse("cloudFunctions", "cloud " + name_ + ": " + name + ": faceZone " + zn + " on a " +
                                                     info->type + " patch is not supported yet");
                    // cyclicPolyPatch::owner(): the patch listed first of the pair.
                    const std::string nb = info->dict.getOrDefault<std::string>("neighbourPatch", "");
                    label nbIndex = -1;
                    for (std::size_t q = 0; q < pm.patches.size(); ++q)
                        if (pm.patches[q].name == nb) nbIndex = static_cast<label>(q);
                    if (static_cast<label>(pp - pm.patches.data()) > nbIndex) continue;
                }
            }
            const Vec3 a = Sf[static_cast<std::size_t>(fi)];
            area += double(std::sqrt(double(a.x) * a.x + double(a.y) * a.y + double(a.z) * a.z));
        }
        // faceZone::operator(): the faces, reversed where flipped
        // (face::reverseFace keeps the first point); the local points in
        // the order of first appearance.
        std::unordered_map<label, label> local;
        for (std::size_t j = 0; j < nf; ++j) {
            const label fi = z.faces[j];
            const label* v = pmFull.face(fi);
            const label nv = pmFull.faceSize(fi);
            const bool flip = j < zone->flipMap.size() && zone->flipMap[j];
            for (label q = 0; q < nv; ++q) {
                const label pt = flip ? v[(nv - q) % nv] : v[q];
                auto it = local.find(pt);
                if (it == local.end()) {
                    it = local.emplace(pt, static_cast<label>(z.points.size())).first;
                    z.points.push_back(pmFull.points[static_cast<std::size_t>(pt)]);
                }
                z.conn.push_back(it->second);
            }
            z.offsets.push_back(static_cast<label>(z.conn.size()));
        }
        if (parallel::active()) {
            // returnReduce: the faces and the area of all processors.
            const std::vector<double> a = parallel::allGathervOf(std::vector<double>{area});
            area = 0;
            for (double v : a) area += v;
        }
        if (f.log && parallel::master()) {
            const std::string dir = case_.dir() + "/postProcessing/lagrangian/" + name_ + "/" + name + "/" +
                                    io::timeName(t0, case_.control());
            std::filesystem::create_directories(dir);
            z.file = dir + "/facePostProcessing_" + zn + ".dat";
            std::ofstream os(z.file);
            os << "# Source    : facePostProcessing\n# Face zone : " << zn << "\n# Faces     : " << nfAll
               << "\n# Area      : " << fmt(area, prec) << "\n# Time\tmass\tmassFlowRate\n";
        }
        f.zones.push_back(std::move(z));
    }
    // The faces any function watches (device lookup by mesh face).
    std::vector<char> sel(static_cast<std::size_t>(pm.nFaces()), 0);
    for (const FacePostProcessingFn& g : faceFns_)
        for (const auto& z : g.zones)
            for (label fi : z.faces) sel[static_cast<std::size_t>(fi)] = 1;
    for (const auto& z : f.zones)
        for (label fi : z.faces) sel[static_cast<std::size_t>(fi)] = 1;
    faceSel_.assign(sel);
    faceFns_.push_back(std::move(f));
}

namespace {

// A cloud function object's surface as OpenFOAM v1912's vtk surfaceWriter
// writes it (XML PolyData, Float32 points and cell fields, the
// connectivity size header scaled by sizeof(label) as v1912 does).
void writeSurfaceVtp(const std::string& path, const std::string& comment, const std::vector<Vec3>& points,
                     const std::vector<label>& conn, const std::vector<label>& offsets,
                     const std::vector<std::pair<const char*, const std::vector<double>*>>& fields, bool ascii,
                     int precision) {
    namespace vx = vela::functionObjects::vtkxml;
    std::ofstream os(path);
    const char* fm = ascii ? "ascii" : "binary";
    os << "<?xml version='1.0'?>\n<!-- " << comment
       << " -->\n<VTKFile type='PolyData' version='0.1' byte_order='LittleEndian' "
          "header_type='UInt64'>\n  <PolyData>\n    <Piece NumberOfPoints='"
       << points.size() << "' NumberOfPolys='" << offsets.size()
       << "'>\n      <Points>\n        <DataArray type='Float32' Name='Points' "
          "NumberOfComponents='3' format='"
       << fm << "'>\n";
    std::vector<float> xyz;
    for (const Vec3& x : points) {
        xyz.push_back(static_cast<float>(x.x));
        xyz.push_back(static_cast<float>(x.y));
        xyz.push_back(static_cast<float>(x.z));
    }
    vx::writeData(os, xyz, ascii, precision);
    os << "        </DataArray>\n      </Points>\n      <Polys>\n        <DataArray type='Int32' "
          "Name='connectivity' format='"
       << fm << "'>\n";
    vx::writeData(os, std::vector<std::int32_t>(conn.begin(), conn.end()), ascii, precision, sizeof(std::int32_t));
    os << "        </DataArray>\n        <DataArray type='Int32' Name='offsets' format='" << fm << "'>\n";
    vx::writeData(os, std::vector<std::int32_t>(offsets.begin(), offsets.end()), ascii, precision);
    os << "        </DataArray>\n      </Polys>\n      <CellData>\n";
    for (const auto& [nm, v] : fields) {
        os << "        <DataArray type='Float32' Name='" << nm << "' format='" << fm << "'>\n";
        vx::writeData(os, std::vector<float>(v->begin(), v->end()), ascii, precision);
        os << "        </DataArray>\n";
    }
    os << "      </CellData>\n    </Piece>\n  </PolyData>\n</VTKFile>\n";
}

// The same surface as OpenFOAM 13's vtk surfaceWriter writes it: legacy VTK
// (vtkWritePolyData, title sampleSurface), float points and cell fields.
// ASCII values at the default stream precision (6), separated by blanks
// with a line break after value 0 + 10k (OpenFOAM's (i > 0 && i % 10 == 0));
// binary data as big-endian 32-bit words, then a newline.
void writeSurfaceVtk13(const std::string& path, const std::vector<Vec3>& points, const std::vector<label>& conn,
                       const std::vector<label>& offsets,
                       const std::vector<std::pair<const char*, const std::vector<double>*>>& fields, bool ascii) {
    std::ofstream os(path, std::ios::binary);
    os << "# vtk DataFile Version 2.0\nsampleSurface\n" << (ascii ? "ASCII" : "BINARY") << "\n";
    const auto put = [&](const auto& vals) {
        if (!ascii) {
            for (const auto v : vals) {
                std::uint32_t w;
                if constexpr (std::is_floating_point_v<std::decay_t<decltype(v)>>) {
                    const float f = static_cast<float>(v);
                    std::memcpy(&w, &f, 4);
                } else {
                    const std::int32_t i = static_cast<std::int32_t>(v);
                    std::memcpy(&w, &i, 4);
                }
                const char b[4] = {char(w >> 24), char(w >> 16), char(w >> 8), char(w)};
                os.write(b, 4);
            }
            os << "\n";
            return;
        }
        std::size_t i = 0;
        for (const auto v : vals) {
            if constexpr (std::is_floating_point_v<std::decay_t<decltype(v)>>)
                os << static_cast<float>(v);
            else
                os << v;
            os << ((i > 0 && i % 10 == 0) ? '\n' : ' ');
            ++i;
        }
        os << "\n";
    };
    os << "DATASET POLYDATA\nPOINTS " << points.size() << " float\n";
    std::vector<double> xyz;
    xyz.reserve(3 * points.size());
    for (const Vec3& p : points) {
        xyz.push_back(p.x);
        xyz.push_back(p.y);
        xyz.push_back(p.z);
    }
    put(xyz);
    if (!offsets.empty()) {
        std::vector<long long> data;
        label b = 0;
        for (label e : offsets) {
            data.push_back(e - b);
            for (label k = b; k < e; ++k) data.push_back(conn[static_cast<std::size_t>(k)]);
            b = e;
        }
        os << "POLYGONS " << offsets.size() << ' ' << data.size() << "\n";
        put(data);
    }
    if (!fields.empty()) {
        os << "CELL_DATA " << offsets.size() << "\nFIELD attributes " << fields.size() << "\n";
        for (const auto& [name, v] : fields) {
            os << name << " 1 " << v->size() << " float\n";
            put(*v);
        }
    }
}

// FacePostProcessing::write in a decomposed run: the zone surface merged on
// the master (globalMeshData::mergePoints of the zone patch). Each processor
// contributes its zone points in local order; copies of one point on several
// processors (bit-identical coordinates) become one point, kept by the copy
// with the lowest (processor, local point) label. The points are numbered
// processor by processor in local order, skipping the non-kept copies, and
// the faces and per-face values follow in processor order.
struct MergedZone {
    std::vector<Vec3> points;
    std::vector<label> conn, offsets;
    std::vector<double> massTotal, massFlowRate;
};

MergedZone mergeZoneAcrossProcessors(const FacePostProcessingFn::Zone& z) {
    std::vector<double> xyz;
    xyz.reserve(3 * z.points.size());
    for (const Vec3& p : z.points) {
        xyz.push_back(double(p.x));
        xyz.push_back(double(p.y));
        xyz.push_back(double(p.z));
    }
    std::vector<int> nPts, nFaces;
    const std::vector<double> allXyz = parallel::allGathervOf(xyz, &nPts);
    const std::vector<label> allConn = parallel::allGathervOf(z.conn);
    const std::vector<label> allOffsets = parallel::allGathervOf(z.offsets, &nFaces);
    MergedZone m;
    m.massTotal = parallel::allGathervOf(z.massTotal);
    m.massFlowRate = parallel::allGathervOf(z.massFlowRate);
    if (!parallel::master()) return m;
    const std::size_t nAll = allXyz.size() / 3;
    // Keeper of each point: the first copy in (processor, local) order.
    std::map<std::array<double, 3>, std::size_t> first;
    std::vector<std::size_t> keeper(nAll);
    for (std::size_t g = 0; g < nAll; ++g) {
        const std::array<double, 3> key{allXyz[3 * g], allXyz[3 * g + 1], allXyz[3 * g + 2]};
        keeper[g] = first.emplace(key, g).first->second;
    }
    std::vector<label> compact(nAll, -1);
    for (std::size_t g = 0; g < nAll; ++g)
        if (keeper[g] == g) {
            compact[g] = static_cast<label>(m.points.size());
            m.points.push_back(Vec3{scalar(allXyz[3 * g]), scalar(allXyz[3 * g + 1]), scalar(allXyz[3 * g + 2])});
        }
    std::size_t pointOffset = 0, faceAt = 0, connAt = 0;
    for (std::size_t r = 0; r < nFaces.size(); ++r) {
        label start = 0;
        for (int f = 0; f < nFaces[r]; ++f, ++faceAt) {
            const label end = allOffsets[faceAt];
            for (label q = start; q < end; ++q, ++connAt)
                m.conn.push_back(compact[keeper[pointOffset + static_cast<std::size_t>(allConn[connAt])]]);
            m.offsets.push_back(static_cast<label>(m.conn.size()));
            start = end;
        }
        pointOffset += static_cast<std::size_t>(nPts[r]) / 3;
    }
    return m;
}

}  // namespace

namespace {

// A nested list of numbers as OpenFOAM reads List<...> entries: "( ... )"
// with optional size prefixes ("2(...)", "2{...}" uniform).
struct NumTree {
    bool leaf = false;
    double value = 0;
    std::vector<NumTree> items;
};

NumTree parseNumTree(const io::TokenList& t, std::size_t& i, const std::string& where) {
    NumTree n;
    if (i >= t.size()) throw std::runtime_error(where + ": unexpected end of list");
    if ((t[i].type == io::Token::Type::Label || t[i].type == io::Token::Type::Scalar) &&
        !(i + 1 < t.size() && (t[i + 1].isPunct('(') || t[i + 1].isPunct('{')))) {
        n.leaf = true;
        n.value = t[i].number();
        ++i;
        return n;
    }
    std::size_t count = 0;
    bool counted = false;
    if (t[i].type == io::Token::Type::Label) {
        count = static_cast<std::size_t>(t[i].labelValue);
        counted = true;
        ++i;
    }
    if (i < t.size() && t[i].isPunct('{')) {
        ++i;
        const NumTree v = parseNumTree(t, i, where);
        if (i >= t.size() || !t[i].isPunct('}')) throw std::runtime_error(where + ": '}' expected");
        ++i;
        n.items.assign(counted ? count : 0, v);
        return n;
    }
    if (i >= t.size() || !t[i].isPunct('(')) throw std::runtime_error(where + ": '(' expected");
    ++i;
    while (i < t.size() && !t[i].isPunct(')')) n.items.push_back(parseNumTree(t, i, where));
    if (i >= t.size()) throw std::runtime_error(where + ": ')' expected");
    ++i;
    return n;
}

Vec3 treeVec(const NumTree& n, const std::string& where) {
    if (n.leaf || n.items.size() != 3 || !n.items[0].leaf || !n.items[1].leaf || !n.items[2].leaf)
        throw std::runtime_error(where + ": a vector (x y z) expected");
    return Vec3{static_cast<scalar>(n.items[0].value), static_cast<scalar>(n.items[1].value),
                static_cast<scalar>(n.items[2].value)};
}

scalar magOF(const Vec3& v) { return std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z); }

// face::areaNormal (central decomposition, centre point last).
Vec3 faceAreaNormal(const std::vector<label>& f, const std::vector<Vec3>& p) {
    const std::size_t n = f.size();
    if (n == 3) return scalar(0.5) * crossOF(p[f[1]] - p[f[0]], p[f[2]] - p[f[0]]);
    Vec3 c{};
    for (std::size_t k = 0; k < n; ++k) c += p[f[k]];
    c /= static_cast<scalar>(n);
    Vec3 a{};
    for (std::size_t k = 0; k < n; ++k) {
        const Vec3& x = p[f[k]];
        const Vec3& y = k < n - 1 ? p[f[k + 1]] : p[f[0]];
        a += scalar(0.5) * crossOF(y - x, c - x);
    }
    return a;
}

// face::centre (area-weighted triangle centres about the point average).
Vec3 faceCentreOF(const std::vector<label>& f, const std::vector<Vec3>& p) {
    const std::size_t n = f.size();
    if (n == 3) return (scalar(1.0) / scalar(3.0)) * ((p[f[0]] + p[f[1]]) + p[f[2]]);
    Vec3 c{};
    for (std::size_t k = 0; k < n; ++k) c += p[f[k]];
    c /= static_cast<scalar>(n);
    scalar sumA = 0;
    Vec3 sumAc{};
    for (std::size_t k = 0; k < n; ++k) {
        const Vec3& x = p[f[k]];
        const Vec3& y = p[f[(k + 1) % n]];
        const Vec3 ttc = (x + y) + c;
        const scalar ta = magOF(crossOF(x - c, y - c));
        sumA += ta;
        sumAc += ta * ttc;
    }
    return sumA > scalar(1e-300) ? sumAc / (scalar(3.0) * sumA) : c;
}

}  // namespace

void KinematicCloud::readParticleCollector(const std::string& name, const io::Dictionary& fd) {
    // ParticleCollector (v1912): the polygons or circle sectors, their
    // areas and the log file's header.
    ParticleCollectorFn f;
    f.name = name;
    const std::string where = "cloud " + name_ + ": " + name;
    f.parcelType = fd.getOrDefault<label>("parcelType", -1);
    (void)fd.get<bool>("removeCollected");  // true is refused above
    f.resetOnWrite = fd.get<bool>("resetOnWrite");
    f.log = fd.get<bool>("log");
    f.negate = fd.get<bool>("negateParcelsOppositeNormal");
    f.surfaceFormat = fd.get<std::string>("surfaceFormat");
    const int prec = case_.control().writePrecision;
    f.precision = prec;
    if (f.surfaceFormat != "none" && f.surfaceFormat != "vtk")
        refuse("cloudFunctions", where + ": surfaceFormat " + f.surfaceFormat + " is not supported yet (vtk, none)");
    if (const io::Dictionary* fo = fd.findDict("formatOptions"))
        if (const io::Dictionary* v = fo->findDict("vtk")) {
            f.ascii = v->getOrDefault<std::string>("format", "binary") == "ascii";
            f.precision = v->getOrDefault<int>("precision", prec);
        }
    // OpenFOAM 13's surfaceWriter: writeFormat in the function's dictionary,
    // ASCII by default.
    if (foundation_) f.ascii = fd.getOrDefault<std::string>("writeFormat", "ascii") != "binary";
    const double t0 = userToSeconds(io::startTimeDir(case_.dataDir(), case_.control()).value);
    f.timeOld = t0;
    const std::string mode = fd.get<std::string>("mode");
    const auto readTree = [&](const std::string& key) {
        std::size_t i = 0;
        return parseNumTree(fd.lookupStream(key), i, where + ": " + key);
    };
    if (mode == "polygon" || mode == "polygonWithNormal") {
        f.mode = 0;
        const NumTree polys = readTree("polygons");
        std::vector<std::vector<Vec3>> pts;
        for (const NumTree& e : polys.items) {
            const NumTree& pl = mode == "polygon" ? e : (e.items.size() == 2 ? e.items[0] : e);
            std::vector<Vec3> q;
            for (const NumTree& v : pl.items) q.push_back(treeVec(v, where + ": polygons"));
            if (q.size() < 3) throw std::runtime_error(where + ": polygons must consist of at least 3 points");
            pts.push_back(std::move(q));
            if (mode == "polygonWithNormal") {
                if (e.items.size() != 2) throw std::runtime_error(where + ": polygons: (points normal) pairs expected");
                const Vec3 nn = treeVec(e.items[1], where + ": polygons");
                const scalar mn = magOF(nn);
                f.normal.push_back(mn < scalar(1e-300) ? Vec3{} : nn / mn);  // normalised
            }
        }
        for (const auto& q : pts) {
            std::vector<label> face;
            for (const Vec3& x : q) {
                face.push_back(static_cast<label>(f.points.size()));
                f.points.push_back(x);
            }
            f.area.push_back(magOF(faceAreaNormal(face, f.points)));
            f.faces.push_back(std::move(face));
        }
        if (mode == "polygon") {
            std::size_t i = 0;
            const Vec3 n0 = treeVec(parseNumTree(fd.lookupStream("normal"), i, where + ": normal"), where);
            f.normal.assign(f.faces.size(), n0);
        }
    } else if (mode == "concentricCircle") {
        f.mode = 1;
        std::size_t i = 0;
        const Vec3 n0 = treeVec(parseNumTree(fd.lookupStream("normal"), i, where + ": normal"), where);
        f.normal.assign(1, n0);
        i = 0;
        f.origin = treeVec(parseNumTree(fd.lookupStream("origin"), i, where + ": origin"), where);
        for (const NumTree& r : readTree("radius").items) f.radius.push_back(r.value);
        f.nSector = fd.get<label>("nSector");
        label nS = f.nSector;
        Vec3 refDir{};
        if (f.nSector > 1) {
            i = 0;
            refDir = treeVec(parseNumTree(fd.lookupStream("refDir"), i, where + ": refDir"), where);
            refDir = refDir - n0 * dotOF(n0, refDir);
            const scalar mr = magOF(refDir);
            refDir = mr < scalar(1e-300) ? Vec3{} : refDir / mr;
        } else {
            // Four quadrants; the reference direction from the cloud's
            // random numbers (sample01<vector>, until not along the normal).
            nS = 4;
            Vec3 tangent{};
            scalar magTangent = 0;
            while (magTangent < scalar(1e-15)) {
                Vec3 v;
                v.x = static_cast<scalar>(rnd_.sample01());
                v.y = static_cast<scalar>(rnd_.sample01());
                v.z = static_cast<scalar>(rnd_.sample01());
                tangent = v - dotOF(v, n0) * n0;
                magTangent = magOF(tangent);
            }
            refDir = tangent / magTangent;
        }
        // coordSystem::cylindrical(origin, normal, refDir): axes E3_E1.
        const Vec3 ax1 = n0 / magOF(n0);
        Vec3 ax2 = refDir - dotOF(ax1, refDir) * ax1;
        ax2 = ax2 / magOF(ax2);
        f.e1 = ax2;
        f.e2 = crossOF(ax1, ax2);
        f.e3 = ax1;
        double dTheta = 5.0;
        const double dThetaSector = 360.0 / double(nS);
        const label intervalPerSector = std::max<label>(1, static_cast<label>(std::ceil(dThetaSector / dTheta)));
        dTheta = dThetaSector / double(intervalPerSector);
        const label nPointPerSector = intervalPerSector + 1;
        const label nPointPerRadius = nS * (nPointPerSector - 1);
        const auto ring = [&](label i) { return i == nPointPerRadius ? label(0) : i; };  // fcIndex(i - 1)
        const auto global = [&](double r, double th) {
            const Vec3 l{static_cast<scalar>(r * std::cos(th)), static_cast<scalar>(r * std::sin(th)), 0};
            const Vec3 g{(f.e1.x * l.x + f.e2.x * l.y) + f.e3.x * l.z, (f.e1.y * l.x + f.e2.y * l.y) + f.e3.y * l.z,
                         (f.e1.z * l.x + f.e2.z * l.y) + f.e3.z * l.z};
            return g + f.origin;
        };
        f.points.push_back(f.origin);
        for (double r : f.radius)
            for (label k = 0; k < nPointPerRadius; ++k)
                f.points.push_back(global(r, (double(k) * dTheta) * M_PI / 180.0));
        for (std::size_t radI = 0; radI < f.radius.size(); ++radI)
            for (label secI = 0; secI < nS; ++secI) {
                std::vector<label> face;
                if (radI == 0) {
                    face.push_back(0);
                    for (label k = 0; k < nPointPerSector; ++k)
                        face.push_back(ring(k + secI * (nPointPerSector - 1)) + 1);
                } else {
                    const label offset = static_cast<label>(radI - 1) * nPointPerRadius + 1;
                    for (label k = 0; k < nPointPerSector; ++k)
                        face.push_back(offset + ring(k + secI * (nPointPerSector - 1)));
                    for (label k = nPointPerSector - 1; k >= 0; --k)
                        face.push_back(offset + nPointPerRadius + ring(k + secI * (nPointPerSector - 1)));
                }
                f.area.push_back(magOF(faceAreaNormal(face, f.points)));
                f.faces.push_back(std::move(face));
            }
    } else {
        throw std::runtime_error(where + ": unknown mode " + mode +
                                 " (available: polygon, polygonWithNormal, concentricCircle)");
    }
    const std::size_t nf = f.faces.size();
    f.mass.assign(nf, 0.0);
    f.massTotal.assign(nf, 0.0);
    f.massFlowRate.assign(nf, 0.0);
    if (f.log && parallel::master()) {
        // makeLogFile: <start>/particleCollector.dat with the geometry.
        const std::string dir =
            case_.dir() + "/postProcessing/lagrangian/" + name_ + "/" + name + "/" + io::timeName(t0, case_.control());
        std::filesystem::create_directories(dir);
        f.file = dir + "/particleCollector.dat";
        std::ofstream os(f.file);
        double sumA = 0;
        for (double a : f.area) sumA += a;
        os << "# Source     : particleCollector\n# Bins       : " << nf << "\n# Total area : " << fmt(sumA, prec)
           << "\n# Geometry   :\n#\tBin\t(Centre_x Centre_y Centre_z)\tArea\n";
        for (std::size_t k = 0; k < nf; ++k) {
            const Vec3 c = faceCentreOF(f.faces[k], f.points);
            os << "#\t" << k << "\t(" << fmt(c.x, prec) << " " << fmt(c.y, prec) << " " << fmt(c.z, prec) << ")\t"
               << fmt(f.area[k], prec) << "\n";
        }
        os << "#\n# Output format:\n";
        for (std::size_t k = 0; k < nf; ++k)
            os << "#\tTime\tbin_" << k << "\tmass[" << k << "]\tmassFlowRate[" << k << "]\n";
    }
    collectors_.push_back(std::move(f));
    // The planes the device test uses (a point and the normal of each
    // polygon; the circles' plane).
    std::vector<Vec3> pp, pn;
    for (const ParticleCollectorFn& c : collectors_) {
        if (c.mode == 0) {
            for (std::size_t k = 0; k < c.faces.size(); ++k) {
                pp.push_back(c.points[c.faces[k][0]]);
                pn.push_back(c.normal[k]);
            }
        } else {
            pp.push_back(c.origin);
            pn.push_back(c.normal[0]);
        }
    }
    pcPlaneP_.assign(pp);
    pcPlaneN_.assign(pn);
}

void KinematicCloud::collectCollectorHits(label n) {
    const int kCollectHits = collectSlots_;
    // ParticleCollector::postMove in parcel and sub-step order.
    const auto cnt = pcN_.toHost();
    if (std::none_of(cnt.begin(), cnt.begin() + n, [](label c) { return c > 0; })) return;
    const auto hits = pcHit_.toHost();
    for (label k = 0; k < n; ++k)
        for (label h = 0; h < cnt[static_cast<std::size_t>(k)]; ++h) {
            const CollectHit& r = hits[static_cast<std::size_t>(k) * kCollectHits + static_cast<std::size_t>(h)];
            for (ParticleCollectorFn& f : collectors_) {
                if (f.parcelType != -1 && f.parcelType != r.typeId) continue;
                std::vector<label> hitFaces;
                if (f.mode == 0) {
                    for (std::size_t fi = 0; fi < f.faces.size(); ++fi) {
                        const std::vector<label>& face = f.faces[fi];
                        const Vec3& pf = f.points[face[0]];
                        const scalar d1 = dotOF(f.normal[fi], r.p0 - pf);
                        const scalar d2 = dotOF(f.normal[fi], r.p1 - pf);
                        if (signOF(d1) == signOF(d2)) continue;
                        const Vec3 pI = r.p0 + (d1 / (d1 - d2)) * (r.p1 - r.p0);
                        const Vec3 an = faceAreaNormal(face, f.points);
                        bool inside = true;
                        for (std::size_t i = 0; i < face.size() && inside; ++i) {
                            const Vec3& a = f.points[face[i]];
                            const Vec3& b = f.points[face[(i + 1) % face.size()]];
                            const Vec3 tn = scalar(0.5) * crossOF(a - pI, b - pI);
                            if (dotOF(an, tn) < 0) inside = false;
                        }
                        if (inside) hitFaces.push_back(static_cast<label>(fi));
                    }
                } else {
                    const Vec3& n0 = f.normal[0];
                    const scalar d1 = dotOF(n0, r.p0 - f.origin);
                    const scalar d2 = dotOF(n0, r.p1 - f.origin);
                    if (signOF(d1) == signOF(d2)) continue;
                    const Vec3 g = (r.p0 + (d1 / (d1 - d2)) * (r.p1 - r.p0)) - f.origin;
                    const scalar lx = (f.e1.x * g.x + f.e1.y * g.y) + f.e1.z * g.z;
                    const scalar ly = (f.e2.x * g.x + f.e2.y * g.y) + f.e2.z * g.z;
                    const scalar rr = std::hypot(lx, ly);
                    if (rr < f.radius.back()) {
                        std::size_t radI = 0;
                        while (rr > f.radius[radI]) ++radI;
                        label secI;
                        if (f.nSector == 1) {
                            secI = 4 * static_cast<label>(radI);
                        } else {
                            const scalar theta = std::atan2(ly, lx) + scalar(M_PI);
                            secI = f.nSector * static_cast<label>(radI) +
                                   static_cast<label>(std::floor(scalar(f.nSector) * theta / scalar(2 * M_PI)));
                        }
                        hitFaces.push_back(secI);
                    }
                }
                for (label fi : hitFaces) {
                    double m = r.m;
                    if (f.negate) {
                        const scalar Un =
                            dotOF(r.U, f.mode == 0 ? f.normal[static_cast<std::size_t>(fi)] : f.normal[0]);
                        if (Un < 0) m = -m;
                    }
                    f.mass[static_cast<std::size_t>(fi)] += m;
                    if (f.nSector == 1 && f.mode == 1)
                        for (int q = 1; q <= 3; ++q) f.mass[static_cast<std::size_t>(fi + q)] += m;
                }
            }
        }
}

void KinematicCloud::writeCollectors(double time) {
    // ParticleCollector::write.
    const int prec = case_.control().writePrecision;
    const std::string tn = io::timeName(time, case_.control());
    const auto stored = [prec](double v) { return std::strtod(fmt(v, prec).c_str(), nullptr); };
    for (ParticleCollectorFn& f : collectors_) {
        const double elapsed = time - f.timeOld;
        f.totalTime += elapsed;
        const double alpha = (f.totalTime - elapsed) / f.totalTime;
        const double beta = elapsed / f.totalTime;
        const std::size_t nf = f.faces.size();
        for (std::size_t k = 0; k < nf; ++k) {
            f.massFlowRate[k] = alpha * f.massFlowRate[k] + beta * f.mass[k] / elapsed;
            f.massTotal[k] += f.mass[k];
        }
        log_ << "particleCollector output:\n";
        std::vector<double> tot(nf, 0.0), rate(nf, 0.0);
        if (f.hasProps && f.propTotal.size() == nf) tot = f.propTotal;
        if (f.hasProps && f.propRate.size() == nf) rate = f.propRate;
        double sumT = 0, sumR = 0;
        std::ofstream os;
        if (!f.file.empty()) os.open(f.file, std::ios::app);
        // Decomposed: Pstream::gatherList over the tree, so a processor
        // sums the values of its subtree (ranks r .. r + 2^tz(r) - 1; the
        // master all of them) in rank order.
        std::vector<double> allT, allR;
        long long sub0 = 0, sub1 = 1;
        if (parallel::active()) {
            allT = parallel::allGathervOf(f.massTotal);
            allR = parallel::allGathervOf(f.massFlowRate);
            const long long r = parallel::myRank(), np = parallel::nRanks();
            sub0 = r;
            sub1 = r == 0 ? np : std::min(np, r + (r & -r));
        }
        const auto procSum = [&](const std::vector<double>& all, std::size_t k, double own) {
            if (!parallel::active()) return own;
            double v = 0;
            for (long long q = sub0; q < sub1; ++q) v += all[static_cast<std::size_t>(q) * nf + k];
            return v;
        };
        for (std::size_t k = 0; k < nf; ++k) {
            tot[k] += procSum(allT, k, f.massTotal[k]);
            rate[k] += procSum(allR, k, f.massFlowRate[k]);
            sumT += tot[k];
            sumR += rate[k];
            if (os) os << tn << "\t" << k << "\t" << fmt(tot[k], prec) << "\t" << fmt(rate[k], prec) << "\n";
        }
        // Info writes at writePrecision.
        log_ << "    sum(total mass) = " << fmt(sumT, prec) << "\n    sum(average mass flow rate) = " << fmt(sumR, prec)
             << "\n\n";
        if (f.surfaceFormat == "vtk" && parallel::master()) {
            const std::string dir = case_.dir() + "/postProcessing/lagrangian/" + name_ + "/" + f.name + "/" + tn;
            std::filesystem::create_directories(dir);
            std::vector<label> conn, offsets;
            for (const auto& face : f.faces) {
                conn.insert(conn.end(), face.begin(), face.end());
                offsets.push_back(static_cast<label>(conn.size()));
            }
            if (foundation_)
                writeSurfaceVtk13(dir + "/collector.vtk", f.points, conn, offsets,
                                  {{"massFlowRate", &rate}, {"massTotal", &tot}}, f.ascii);
            else
                writeSurfaceVtp(dir + "/collector.vtp", "collector", f.points, conn, offsets,
                                {{"massFlowRate", &rate}, {"massTotal", &tot}}, f.ascii, f.precision);
        }
        // setModelProperty: the dictionary keeps the values as text.
        f.hasProps = true;
        f.propTotal.assign(nf, 0.0);
        f.propRate.assign(nf, 0.0);
        if (f.resetOnWrite) {
            f.timeOld = time;
            f.totalTime = 0;
        } else {
            for (std::size_t k = 0; k < nf; ++k) {
                f.propTotal[k] = stored(tot[k]);
                f.propRate[k] = stored(rate[k]);
            }
        }
        std::fill(f.mass.begin(), f.mass.end(), 0.0);
        std::fill(f.massTotal.begin(), f.massTotal.end(), 0.0);
        std::fill(f.massFlowRate.begin(), f.massFlowRate.end(), 0.0);
    }
}

void KinematicCloud::writeFaceFns(double time) {
    // FacePostProcessing::write: the running mean mass flow rate and the
    // total per face, the zone sums to the log and the .dat file, the
    // per-face values to <time>/<zone>.vtp.
    const int prec = case_.control().writePrecision;
    const std::string tn = io::timeName(time, case_.control());
    for (FacePostProcessingFn& f : faceFns_) {
        const double elapsed = time - f.timeOld;
        f.totalTime += elapsed;
        const double alpha = (f.totalTime - elapsed) / f.totalTime;
        const double beta = elapsed / f.totalTime;
        for (auto& z : f.zones)
            for (std::size_t j = 0; j < z.mass.size(); ++j) {
                z.massFlowRate[j] = alpha * z.massFlowRate[j] + beta * z.mass[j] / elapsed;
                z.massTotal[j] += z.mass[j];
            }
        log_ << "facePostProcessing output:\n";
        for (auto& z : f.zones) {
            // Decomposed: the processors' per-face values gathered on the
            // master in processor order and summed there.
            const std::vector<double> mt = parallel::active() ? parallel::allGathervOf(z.massTotal) : z.massTotal;
            const std::vector<double> mr = parallel::active() ? parallel::allGathervOf(z.massFlowRate) : z.massFlowRate;
            double sm = 0, sr = 0;
            for (double v : mt) sm += v;
            for (double v : mr) sr += v;
            log_ << "    " << z.name << ": total mass = " << fmt(sm, prec)
                 << "; average mass flow rate = " << fmt(sr, prec) << "\n";
            if (!z.file.empty()) {
                std::ofstream os(z.file, std::ios::app);
                os << tn << "\t" << fmt(sm, prec) << "\t" << fmt(sr, prec) << "\n";
            }
        }
        log_ << "\n";
        if (f.surfaceFormat == "vtk") {
            const std::string dir = case_.dir() + "/postProcessing/lagrangian/" + name_ + "/" + f.name + "/" + tn;
            std::filesystem::create_directories(dir);
            for (auto& z : f.zones) {
                const auto write = [&](const std::vector<Vec3>& pts, const std::vector<label>& conn,
                                       const std::vector<label>& offsets, const std::vector<double>& mt,
                                       const std::vector<double>& mr) {
                    if (foundation_)
                        writeSurfaceVtk13(dir + "/" + z.name + ".vtk", pts, conn, offsets,
                                          {{"massTotal", &mt}, {"massFlowRate", &mr}}, f.ascii);
                    else
                        writeSurfaceVtp(dir + "/" + z.name + ".vtp", z.name, pts, conn, offsets,
                                        {{"massTotal", &mt}, {"massFlowRate", &mr}}, f.ascii, f.precision);
                };
                if (!parallel::active()) {
                    write(z.points, z.conn, z.offsets, z.massTotal, z.massFlowRate);
                    continue;
                }
                MergedZone m = mergeZoneAcrossProcessors(z);
                if (parallel::master()) write(m.points, m.conn, m.offsets, m.massTotal, m.massFlowRate);
            }
        }
        if (f.resetOnWrite) {
            for (auto& z : f.zones) std::fill(z.massFlowRate.begin(), z.massFlowRate.end(), 0.0);
            f.timeOld = time;
            f.totalTime = 0;
        }
        for (auto& z : f.zones) std::fill(z.mass.begin(), z.mass.end(), 0.0);
    }
}

std::string KinematicCloud::particleCountEntries() const {
    // Cloud::writeCloudUniformProperties: every processor's particle count
    // (listCombineGather + scatter), one processorN dictionary each.
    std::vector<long long> n{static_cast<long long>(*origCounter_)};
    if (parallel::active()) n = parallel::allGathervOf(n);
    std::string o;
    for (std::size_t i = 0; i < n.size(); ++i)
        o += "processor" + std::to_string(i) + "\n{\n    particleCount   " + std::to_string(n[i]) + ";\n}\n\n";
    return o;
}

void KinematicCloud::writeTracks(double time) {
    // ParticleTracks::write: "<cloud>Tracks", a bare clone of the cloud
    // holding the samples (the cloud's own fields), then cleared when
    // resetOnWrite.
    ParticleTracksFn& f = *tracksFn_;
    const int prec = case_.control().writePrecision;
    const std::string tn = io::timeName(time, case_.control());
    const std::string cname = name_ + "Tracks";
    const std::string dir = case_.dataDir() + "/" + tn;
    const std::string loc = tn + "/lagrangian/" + cname;
    const std::string out = dir + "/lagrangian/" + cname;
    const std::string cls = reacting_.kind == CloudKind::kinematic  ? "Cloud<basicKinematicParcel>"
                            : reacting_.kind == CloudKind::thermo   ? "Cloud<basicThermoParcel>"
                            : reacting_.kind == CloudKind::reacting ? "Cloud<basicReactingParcel>"
                                                                    : "Cloud<basicReactingMultiphaseParcel>";
    const std::size_t np = f.samples.size();
    auto vec = [prec](const Vec3& v) {
        return "(" + fmt(v.x, prec) + " " + fmt(v.y, prec) + " " + fmt(v.z, prec) + ")";
    };
    auto sc = [prec](scalar x) { return fmt(x, prec); };
    auto lb = [](label x) { return std::to_string(x); };
    if (np > 0) {
        std::filesystem::create_directories(out);
        const TrackMesh& tm = mesh_;
        const PolyMesh& pm = tm.mesh();
        std::vector<std::string> pos, co;
        std::vector<Vec3> U, UT;
        std::vector<scalar> d, rho, nP, age, tT, T, Cp;
        std::vector<label> act;
        for (const PostHit& h : f.samples) {
            const TrackState& s = h.s;
            Vec3 x;
            if (tm.moving()) {
                x = position(tm.hostView(), s);
            } else {
                const label* fv = pm.face(s.tetFace);
                const label nfv = pm.faceSize(s.tetFace);
                label base = tm.tetBasePtIs()[static_cast<std::size_t>(s.tetFace)];
                if (base < 0) base = 0;
                label fp = (s.tetPt + base) % nfv, op = fp == nfv - 1 ? 0 : fp + 1;
                if (pm.owner[static_cast<std::size_t>(s.tetFace)] != s.cell) std::swap(fp, op);
                const Vec3 c = tm.geometry().cellCentres[static_cast<std::size_t>(s.cell)];
                const Vec3 b = pm.points[static_cast<std::size_t>(fv[base])],
                           v1 = pm.points[static_cast<std::size_t>(fv[fp])],
                           v2 = pm.points[static_cast<std::size_t>(fv[op])];
                x = Vec3{baryDot(c.x, b.x, v1.x, v2.x, s.y), baryDot(c.y, b.y, v1.y, v2.y, s.y),
                         baryDot(c.z, b.z, v1.z, v2.z, s.y)};
            }
            pos.push_back(vec(x) + " " + std::to_string(s.cell));
            co.push_back("(" + fmt(s.y.a, prec) + " " + fmt(s.y.b, prec) + " " + fmt(s.y.c, prec) + " " +
                         fmt(s.y.d, prec) + ") " + std::to_string(s.cell) + " " + std::to_string(s.tetFace) + " " +
                         std::to_string(s.tetPt));
            U.push_back(h.U);
            UT.push_back(h.UTurb);
            d.push_back(h.d);
            rho.push_back(h.rho);
            nP.push_back(h.nParticle);
            age.push_back(h.age);
            tT.push_back(h.tTurb);
            T.push_back(h.T);
            Cp.push_back(h.Cp);
            act.push_back(h.active);
        }
        auto ident = [](const std::string& x) { return x; };
        if (foundation_) {
            // OpenFOAM 13: positions holds the barycentric coordinates.
            writeList(out + "/positions", "IOPosition", loc, "positions", co, ident);
        } else {
            writeList(out + "/positions", cls, loc, "positions", pos, ident);
            writeList(out + "/coordinates", cls, loc, "coordinates", co, ident);
        }
        writeList(out + "/U", "vectorField", loc, "U", U, vec);
        writeList(out + "/d", "scalarField", loc, "d", d, sc);
        writeList(out + "/dTarget", "scalarField", loc, "dTarget", std::vector<scalar>(np, 0), sc);
        writeList(out + "/rho", "scalarField", loc, "rho", rho, sc);
        writeList(out + "/nParticle", "scalarField", loc, "nParticle", nP, sc);
        writeList(out + "/age", "scalarField", loc, "age", age, sc);
        writeList(out + "/tTurb", "scalarField", loc, "tTurb", tT, sc);
        writeList(out + "/UTurb", "vectorField", loc, "UTurb", UT, vec);
        writeList(out + "/origId", "labelField", loc, "origId", f.origId, lb);
        writeList(out + "/origProcId", "labelField", loc, "origProcId", f.origProc, lb);
        writeList(out + "/typeId", "labelField", loc, "typeId", f.typeId, lb);
        writeList(out + "/active", "labelField", loc, "active", act, lb);
        if (reacting_.kind != CloudKind::kinematic) {
            writeList(out + "/T", "scalarField", loc, "T", T, sc);
            writeList(out + "/Cp", "scalarField", loc, "Cp", Cp, sc);
        }
        if (reacting_.kind == CloudKind::reacting) {
            // ReactingParcel: mass0 (v1912 only; OpenFOAM 13 keeps it in
            // the multiphase parcel) and Y<component><state> of its phase.
            if (!foundation_) writeList(out + "/mass0", "scalarField", loc, "mass0", f.mass0, sc);
            const std::size_t nY = f.Y.size() / np;
            const CompositionPhase& p = reacting_.phases[0];
            for (std::size_t i = 0; i < p.names.size() && i < nY; ++i) {
                std::vector<scalar> v(np);
                for (std::size_t k = 0; k < np; ++k) v[k] = f.Y[k * nY + i];
                const std::string nn = "Y" + p.names[i] + p.stateLabel();
                writeList(out + "/" + nn, "scalarField", loc, nn, v, sc);
            }
        }
        if (reacting_.kind == CloudKind::reactingMultiphase) {
            // The tracks cloud is a bare clone of the reacting cloud: its
            // composition fields too (as KinematicCloud::write).
            writeList(out + "/mass0", "scalarField", loc, "mass0", f.mass0, sc);
            const std::size_t nY = f.samples.empty() ? 0 : f.Y.size() / np;
            auto column = [&](std::size_t j) {
                std::vector<scalar> v(np);
                for (std::size_t k = 0; k < np; ++k) v[k] = f.Y[k * nY + j];
                return v;
            };
            const char* typeNames[3] = {"gas", "liquid", "solid"};
            for (std::size_t ph = 0; ph < reacting_.phases.size(); ++ph) {
                const CompositionPhase& p = reacting_.phases[ph];
                const int o = reacting_.phaseOffset(static_cast<int>(ph));
                const std::string n = std::string("Y") + typeNames[p.type];
                writeList(out + "/" + n, "scalarField", loc, n, column(ph), sc);
                for (std::size_t i = 0; i < p.names.size(); ++i) {
                    const std::string nn = "Y" + p.names[i] + p.stateLabel();
                    std::vector<scalar> v = column(static_cast<std::size_t>(o) + i);
                    const std::vector<scalar> yp = column(ph);
                    for (std::size_t k = 0; k < np; ++k) v[k] = v[k] * yp[k];
                    writeList(out + "/" + nn, "scalarField", loc, nn, v, sc);
                }
            }
        }
    }
    const std::string udir = dir + "/uniform/lagrangian/" + cname;
    std::filesystem::create_directories(udir);
    std::ofstream os(udir + "/cloudProperties");
    header(os, "dictionary", tn + "/uniform/lagrangian/" + cname, "cloudProperties");
    os << "geometry        coordinates;\n\n"
       << particleCountEntries()
       << "\n// ************************************************************************* //\n";
    if (f.resetOnWrite) {
        f.samples.clear();
        f.origId.clear();
        f.origProc.clear();
        f.typeId.clear();
        f.mass0.clear();
        f.Y.clear();
    }
}

namespace {

// A field of a cloud function object (VoidFraction's <cloud>Theta,
// ParticleErosion's <cloud>Q, PatchCollisionDensity's fields): calculated
// patches with the values `boundary` (per boundary face; empty: 0),
// constraint patches their own type.
void writeCloudFnField(const std::string& dir, const std::string& name, const PolyMesh& pm,
                       const std::array<double, 7>& dims, const std::vector<double>& internal,
                       const std::vector<double>& boundary, int prec, bool binary = false) {
    io::FieldData f;
    f.name = name;
    f.className = "volScalarField";
    f.nComponents = 1;
    f.dimensions.exponents = {dims[0], dims[1], dims[2], dims[3], dims[4], dims[5], dims[6]};
    f.internalUniform = false;
    f.internal = internal;
    const label nInt = pm.nInternalFaces();
    for (const Patch& p : pm.patches) {
        const std::string& t = p.type;
        const bool constraint = t == "empty" || t == "symmetryPlane" || t == "symmetry" || t == "wedge" ||
                                t == "cyclic" || t == "cyclicAMI" || t == "cyclicACMI" || t == "cyclicPeriodicAMI" ||
                                t == "cyclicSlip" || t == "processor" || t == "processorCyclic";
        io::PatchFieldData pd;
        pd.name = p.name;
        pd.type = constraint ? t : "calculated";
        pd.hasValue = pd.type == "calculated" || pd.type == "cyclicAMI" || pd.type == "cyclicACMI" ||
                      pd.type == "cyclicPeriodicAMI" || pd.type == "processor" || pd.type == "processorCyclic";
        const label size = t == "empty" ? 0 : p.size;
        if (pd.hasValue) {
            if (boundary.empty()) {
                pd.valueUniform = true;
                pd.value = {0.0};
            } else {
                pd.valueUniform = false;
                for (label k = 0; k < size; ++k)
                    pd.value.push_back(boundary[static_cast<std::size_t>(p.start - nInt + k)]);
            }
        }
        f.patches.push_back(std::move(pd));
    }
    io::WriteOptions wo;
    wo.precision = prec;
    wo.binary = binary;
    io::writeField(dir + "/" + name, f, dir.substr(dir.find_last_of('/') + 1), wo);
}

// A Flux cloud function's surfaceScalarField (values per PolyMesh face):
// calculated patches, constraint patches their own type, all with values.
void writeCloudFluxField(const std::string& dir, const std::string& name, const PolyMesh& pm,
                         const std::array<double, 7>& dims, const std::vector<double>& faces, int prec) {
    io::FieldData f;
    f.name = name;
    f.className = "surfaceScalarField";
    f.nComponents = 1;
    f.dimensions.exponents = {dims[0], dims[1], dims[2], dims[3], dims[4], dims[5], dims[6]};
    f.internalUniform = false;
    const label nInt = pm.nInternalFaces();
    f.internal.assign(faces.begin(), faces.begin() + nInt);
    for (const Patch& p : pm.patches) {
        const std::string& t = p.type;
        const bool constraint = t == "empty" || t == "symmetryPlane" || t == "symmetry" || t == "wedge" ||
                                t == "cyclic" || t == "cyclicAMI" || t == "cyclicACMI" || t == "cyclicPeriodicAMI" ||
                                t == "cyclicSlip" || t == "processor" || t == "processorCyclic";
        io::PatchFieldData pd;
        pd.name = p.name;
        pd.type = constraint ? t : "calculated";
        pd.hasValue = true;
        pd.valueUniform = false;
        const label size = t == "empty" ? 0 : p.size;
        for (label k = 0; k < size; ++k) pd.value.push_back(faces[static_cast<std::size_t>(p.start + k)]);
        f.patches.push_back(std::move(pd));
    }
    io::WriteOptions wo;
    wo.precision = prec;
    io::writeField(dir + "/" + name, f, dir.substr(dir.find_last_of('/') + 1), wo);
}

// The values of a cloud function object's field at the start time (per
// boundary face; patches without a value entry keep `out`'s).
void readCloudFnBoundary(const std::string& path, const PolyMesh& pm, std::vector<double>& out) {
    const io::FieldData f = io::readField(path);
    const label nInt = pm.nInternalFaces();
    for (const Patch& p : pm.patches) {
        const io::Dictionary* d = f.boundaryField.findDict(p.name);
        if (!d || !d->found("value") || p.type == "empty") continue;
        const auto v = io::readPatchEntry(*d, "value", 1, static_cast<std::size_t>(p.size));
        for (label k = 0; k < p.size; ++k)
            out[static_cast<std::size_t>(p.start - nInt + k)] = v[static_cast<std::size_t>(k)];
    }
}

}  // namespace

std::vector<Vec3> KinematicCloud::cartesianPositions(const std::vector<TrackState>& st) const {
    const TrackMesh& tm = mesh_;
    const PolyMesh& pm = tm.mesh();
    std::vector<Vec3> out;
    out.reserve(st.size());
    // On a moving mesh: particle::position() in the tet at the particle's
    // step fraction between the old and new points. A colliding cloud's
    // last move (the velocity half step) leaves every step fraction 0, so
    // its positions are in the old geometry.
    const TrackMeshView hv = tm.moving() ? tm.hostView() : TrackMeshView{};
    for (const TrackState& s : st) {
        if (tm.moving()) {
            TrackState s1 = s;
            if (colliding_) s1.stepFraction = 0;
            out.push_back(position(hv, s1));
            continue;
        }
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
    // v2412 KinematicParcel writes UCorrect for every cloud (zero outside MPPIC).
    if (mppic_ || writeUCorrect_ || io::v2412Dialect())
        o.vectors.push_back({"UCorrect", h.UCorrect.size() == np ? h.UCorrect : std::vector<Vec3>(np)});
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

std::vector<std::string> KinematicCloud::cloudFunctionCellFields() const {
    if (!volumeFractionOn_) return {};
    return {name_ + ":alpha"};
}

std::vector<std::string> KinematicCloud::cloudFunctionFaceFields() const {
    std::vector<std::string> out;
    for (const FluxFn& f : fluxFns_) out.push_back(name_ + ":" + f.type);
    return out;
}

bool KinematicCloud::cloudFunctionCells(const std::string& fieldName, std::vector<double>& cells) const {
    if (!volumeFractionOn_ || fieldName != name_ + ":alpha" || volumeFraction_.size() != mesh_.mesh().nCells)
        return false;
    cells = volumeFraction_.toHost();
    return true;
}

bool KinematicCloud::cloudFunctionCells(const std::string& fieldName, Array<scalar>& cells) const {
    const label nc = mesh_.mesh().nCells;
    if (!volumeFractionOn_ || fieldName != name_ + ":alpha" || volumeFraction_.size() != nc) return false;
    if (cells.size() != nc) cells = Array<scalar>(nc);
    const double* a = volumeFraction_.data();
    scalar* o = cells.data();
    parallel_for(nc, VELA_LAMBDA(label c) { o[c] = static_cast<scalar>(a[c]); });
    return true;
}

bool KinematicCloud::cloudFunctionFaces(const std::string& fieldName, const Array<label>& polyFace,
                                        Array<scalar>& faces) const {
    const label nF = mesh_.mesh().nFaces(), n = polyFace.size();
    for (std::size_t q = 0; q < fluxFns_.size(); ++q) {
        if (fieldName != name_ + ":" + fluxFns_[q].type) continue;
        if (fluxValid_ && fluxAcc_.size() < label(q + 1) * nF) return false;
        if (faces.size() != n) faces = Array<scalar>(n);
        scalar* o = faces.data();
        if (!fluxValid_) {
            parallel_for(n, VELA_LAMBDA(label k) { o[k] = 0; });
            return true;
        }
        const scalar* acc = fluxAcc_.data() + std::ptrdiff_t(q) * nF;
        const label* pf = polyFace.data();
        parallel_for(n, VELA_LAMBDA(label k) { o[k] = static_cast<scalar>(double(acc[pf[k]])); });
        return true;
    }
    return false;
}

bool KinematicCloud::cloudFunctionFaces(const std::string& fieldName, std::vector<double>& faces) const {
    const std::size_t nF = std::size_t(mesh_.mesh().nFaces());
    for (std::size_t q = 0; q < fluxFns_.size(); ++q) {
        if (fieldName != name_ + ":" + fluxFns_[q].type) continue;
        if (!fluxValid_) {
            faces.assign(nF, 0.0);
            return true;
        }
        const auto acc = fluxAcc_.toHost();
        if (acc.size() < (q + 1) * nF) return false;
        faces.assign(acc.begin() + std::ptrdiff_t(q * nF), acc.begin() + std::ptrdiff_t((q + 1) * nF));
        return true;
    }
    return false;
}

void KinematicCloud::write(const std::string& dir, int prec) const {
    {
        const PolyMesh& pm = mesh_.mesh();
        const std::vector<double> zero(static_cast<std::size_t>(pm.nCells), 0.0);
        if (voidFraction_ && thetaValid_) {
            const auto th = theta_.toHost();
            writeCloudFnField(dir, name_ + "Theta", pm, {0, 0, 0, 0, 0, 0, 0},
                              std::vector<double>(th.begin(), th.end()), {}, prec);
        }
        if (volumeFractionOn_ && volumeFraction_.size() == pm.nCells) {
            // calculated boundary values: the cell values (extrapolatedCalculated alpha).
            const std::vector<double> vf = volumeFraction_.toHost();
            std::vector<double> bv(static_cast<std::size_t>(pm.nFaces() - pm.nInternalFaces()));
            for (std::size_t b = 0; b < bv.size(); ++b)
                bv[b] = vf[std::size_t(pm.owner[std::size_t(pm.nInternalFaces()) + b])];
            writeCloudFnField(dir, name_ + ":alpha", pm, {0, 0, 0, 0, 0, 0, 0}, vf, bv, prec);
        }
        if (fluxValid_) {
            const auto acc = fluxAcc_.toHost();
            const std::size_t nF = std::size_t(pm.nFaces());
            for (std::size_t q = 0; q < fluxFns_.size(); ++q) {
                if (!fluxFns_[q].write || acc.size() < (q + 1) * nF) continue;
                const int k = fluxFns_[q].kind;
                const std::array<double, 7> dims = k == 0   ? std::array<double, 7>{0, 0, -1, 0, 0, 0, 0}
                                                   : k == 1 ? std::array<double, 7>{0, 3, -1, 0, 0, 0, 0}
                                                            : std::array<double, 7>{1, 0, -1, 0, 0, 0, 0};
                std::vector<double> v(acc.begin() + std::ptrdiff_t(q * nF), acc.begin() + std::ptrdiff_t((q + 1) * nF));
                writeCloudFluxField(dir, name_ + ":" + fluxFns_[q].type, pm, dims, v, prec);
            }
        }
        // ParticleErosion: the internal field is zeroed at every evolve.
        if (erosionOn_) writeCloudFnField(dir, name_ + "Q", pm, {0, 3, 0, 0, 0, 0, 0}, zero, erosionQ_, prec);
        if (collisionDensityOn_ && cdReady_) {
            writeCloudFnField(dir, name_ + ":collisionDensity", pm, {0, -2, 0, 0, 0, 0, 0}, zero, cdOut_, prec);
            writeCloudFnField(dir, name_ + ":collisionDensityRate", pm, {0, -2, -1, 0, 0, 0, 0}, zero, cdRate_, prec);
        }
        const bool bin = case_.control().writeFormat == "binary";
        for (const PatchInteractionFieldsFn& f : pifFns_) {
            if (!f.ready) continue;
            writeCloudFnField(dir, name_ + ":" + f.name + ":mass", pm, {1, 0, 0, 0, 0, 0, 0}, zero, f.massOut, prec,
                              bin);
            writeCloudFnField(dir, name_ + ":" + f.name + ":count", pm, {0, 0, 0, 0, 0, 0, 0}, zero, f.countOut, prec,
                              bin);
        }
    }
    const std::string loc = dir.substr(dir.find_last_of('/') + 1) + "/lagrangian/" + name_;
    const std::string out = dir + "/lagrangian/" + name_;
    std::filesystem::create_directories(out);
    if (!doseG_.empty() && !dose_.empty() && dose_.size() == static_cast<std::size_t>(parcels_.size()))
        writeList(out + "/D", "scalarField", loc, "D", dose_, [prec](double x) { return fmt(x, prec); });
    // writeFormat binary: the parcel files are written as text with every
    // digit, then rewritten in binary (below).
    const bool binary = case_.control().writeFormat == "binary";
    const int listPrec = binary ? 17 : prec;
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
    // (kinematicParcelFoam's basicKinematicCloud: basicKinematicParcel.)
    const std::string cls =
        writeUCorrect_ && !colliding_ ? "Cloud<basicKinematicParcel>" : "Cloud<basicKinematicCollidingParcel>";
    auto vec = [listPrec](const Vec3& v) {
        return "(" + fmt(v.x, listPrec) + " " + fmt(v.y, listPrec) + " " + fmt(v.z, listPrec) + ")";
    };
    auto sc = [listPrec](scalar x) { return fmt(x, listPrec); };
    auto lb = [](label x) { return std::to_string(x); };
    // positions (Cartesian, with the cell) and coordinates (barycentric).
    {
        // positions need the Cartesian position: computed on the host.
        std::vector<std::string> co;
        for (const TrackState& s : st)
            co.push_back("(" + fmt(s.y.a, listPrec) + " " + fmt(s.y.b, listPrec) + " " + fmt(s.y.c, listPrec) + " " +
                         fmt(s.y.d, listPrec) + ") " + std::to_string(s.cell) + " " + std::to_string(s.tetFace) + " " +
                         std::to_string(s.tetPt));
        if (foundation_) {
            // OpenFOAM 13: positions holds the barycentric coordinates.
            writeList(out + "/positions", "IOPosition", loc, "positions", co, [](const std::string& x) { return x; });
        } else {
            std::vector<std::string> pos;
            const std::vector<Vec3> xs = cartesianPositions(st);
            for (std::size_t k = 0; k < st.size(); ++k) pos.push_back(vec(xs[k]) + " " + std::to_string(st[k].cell));
            writeList(out + "/positions", cls, loc, "positions", pos, [](const std::string& x) { return x; });
            writeList(out + "/coordinates", cls, loc, "coordinates", co, [](const std::string& x) { return x; });
        }
    }
    writeList(out + "/U", "vectorField", loc, "U", U, vec);
    writeList(out + "/d", "scalarField", loc, "d", d, sc);
    writeList(out + "/dTarget", "scalarField", loc, "dTarget", std::vector<scalar>(d.size(), 0), sc);
    writeList(out + "/rho", "scalarField", loc, "rho", rho, sc);
    writeList(out + "/nParticle", "scalarField", loc, "nParticle", nP, sc);
    writeList(out + "/age", "scalarField", loc, "age", age, sc);
    writeList(out + "/tTurb", "scalarField", loc, "tTurb", parcels_.tTurb.toHost(), sc);
    writeList(out + "/UTurb", "vectorField", loc, "UTurb", parcels_.UTurb.toHost(), vec);
    if (reOn_ && reField_.size() == U.size()) writeList(out + "/Re", "scalarField", loc, "Re", reField_, sc);
    if (weOn_ && weField_.size() == U.size()) writeList(out + "/We", "scalarField", loc, "We", weField_, sc);
    if (nuOn_ && nuField_.size() == U.size()) writeList(out + "/Nu", "scalarField", loc, "Nu", nuField_, sc);
    if (htcOn_ && htcField_.size() == U.size()) writeList(out + "/htc", "scalarField", loc, "htc", htcField_, sc);
    writeList(out + "/origId", "labelField", loc, "origId", oid, lb);
    writeList(out + "/origProcId", "labelField", loc, "origProcId", opr, lb);
    writeList(out + "/typeId", "labelField", loc, "typeId", tid, lb);
    writeList(out + "/active", "labelField", loc, "active", act, lb);
    if (reacting_.kind != CloudKind::kinematic) {
        // ThermoParcel T, Cp; ReactingParcel mass0 and the mass fractions:
        // Y<component><state> (multiphase: also Y<phase type> per phase).
        writeList(out + "/T", "scalarField", loc, "T", parcels_.T.toHost(), sc);
        writeList(out + "/Cp", "scalarField", loc, "Cp", parcels_.Cp.toHost(), sc);
        // OpenFOAM 13's ReactingParcel has no mass0 (its multiphase and
        // spray parcels do).
        if (reacting_.kind != CloudKind::thermo &&
            !(foundation_ && reacting_.kind == CloudKind::reacting && !reacting_.spray))
            writeList(out + "/mass0", "scalarField", loc, "mass0", parcels_.mass0.toHost(), sc);
        const auto Yall = parcels_.Y.toHost();
        const std::size_t nY = static_cast<std::size_t>(parcels_.nY), np = d.size();
        auto column = [&](std::size_t j) {
            std::vector<scalar> v(np);
            for (std::size_t k = 0; k < np; ++k) v[k] = Yall[k * nY + j];
            return v;
        };
        const char* typeNames[3] = {"gas", "liquid", "solid"};
        if (reacting_.kind == CloudKind::heterogeneous) {
            // ReactingHeterogeneousParcel: F<i> (v1912 fills each file with
            // the last parcel's value), then Y<solid> (no state label).
            const int oF = reacting_.phaseOffset(reacting_.idSolid) +
                           static_cast<int>(reacting_.phases[static_cast<std::size_t>(reacting_.idSolid)].names.size());
            for (int i = 0; i < reacting_.hetero.nF && np > 0; ++i) {
                const std::string n = "F" + std::to_string(i);
                const scalar last = column(static_cast<std::size_t>(oF + i)).back();
                writeList(out + "/" + n, "scalarField", loc, n, std::vector<scalar>(np, last), sc);
            }
            const CompositionPhase& p = reacting_.phases[static_cast<std::size_t>(reacting_.idSolid)];
            const int o = reacting_.phaseOffset(reacting_.idSolid);
            for (std::size_t i = 0; i < p.names.size(); ++i) {
                const std::string n = "Y" + p.names[i];
                writeList(out + "/" + n, "scalarField", loc, n, column(static_cast<std::size_t>(o) + i), sc);
            }
        }
        for (std::size_t ph = 0; reacting_.kind != CloudKind::heterogeneous && ph < reacting_.phases.size(); ++ph) {
            const CompositionPhase& p = reacting_.phases[ph];
            const int o = reacting_.phaseOffset(static_cast<int>(ph));
            if (reacting_.kind == CloudKind::reactingMultiphase) {
                const std::string n = std::string("Y") + typeNames[p.type];
                writeList(out + "/" + n, "scalarField", loc, n, column(ph), sc);
            }
            for (std::size_t i = 0; i < p.names.size(); ++i) {
                // Multiphase parcels write each component's fraction of the
                // whole parcel (in-phase fraction times the phase fraction).
                const std::string n = "Y" + p.names[i] + p.stateLabel();
                std::vector<scalar> v = column(static_cast<std::size_t>(o) + i);
                if (reacting_.kind == CloudKind::reactingMultiphase) {
                    const std::vector<scalar> yp = column(ph);
                    for (std::size_t k = 0; k < np; ++k) v[k] = v[k] * yp[k];
                }
                writeList(out + "/" + n, "scalarField", loc, n, v, sc);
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
        for (const auto& [n, j] : cols) {
            // OpenFOAM 13/14's SprayParcel has no user field.
            if (j == spUser && io::foundationDialect()) continue;
            writeList(out + "/" + n, "scalarField", loc, n, column(j), sc);
        }
        std::vector<Vec3> p0(np);
        for (std::size_t k = 0; k < np; ++k)
            p0[k] =
                Vec3{sp[k * kSprayFields + spPos0x], sp[k * kSprayFields + spPos0y], sp[k * kSprayFields + spPos0z]};
        writeList(out + "/position0", "vectorField", loc, "position0", p0, vec);
    }
    const HostParcels h = parcels_.download();
    if (mppic_ || writeUCorrect_ || io::v2412Dialect()) {
        const std::size_t nw = h.U.size();
        writeList(out + "/UCorrect", "vectorField", loc, "UCorrect",
                  h.UCorrect.size() == nw ? h.UCorrect : std::vector<Vec3>(nw), vec);
    }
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
        records(
            "collisionRecordsPairOrigProcOfOther", "labelFieldField", kPairRecords, h.nPair,
            [&](std::size_t i) { return std::to_string(pairKeyProc(h.pairId[i])); },
            [&](std::size_t a, std::size_t b) { return pairKeyProc(h.pairId[a]) == pairKeyProc(h.pairId[b]); });
        records(
            "collisionRecordsPairOrigIdOfOther", "labelFieldField", kPairRecords, h.nPair,
            [&](std::size_t i) { return std::to_string(pairKeyId(h.pairId[i])); },
            [&](std::size_t a, std::size_t b) { return pairKeyId(h.pairId[a]) == pairKeyId(h.pairId[b]); });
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

    // The collated file handler writes a block for every processor, so a
    // processor without parcels writes empty lists.
    const bool collated = parallel::active() && io::fileHandler::settings().kind == io::fileHandler::Kind::collated;
    if (binary) binaryCloudFiles(out, loc);
    if (collision_ && collated) {
        // PairCollision's InteractionLists hold the referred parcels in a
        // cloud "referredParticleCloud" (emptied after each collision step):
        // empty lists of the parcel's files.
        const std::string rname = "referredParticleCloud";
        const std::string rout = dir + "/lagrangian/" + rname;
        std::filesystem::create_directories(rout);
        io::WriteOptions o;
        o.binary = binary;
        for (const auto& e : std::filesystem::directory_iterator(out)) {
            const std::string obj = e.path().filename().string();
            if (!utilities::cloud::supported(utilities::cloud::fileClass(e.path().string()), obj)) continue;
            const auto l = utilities::cloud::readList(e.path().string());
            utilities::cloud::writeList(rout + "/" + obj, utilities::cloud::emptyLike(l),
                                        dir.substr(dir.find_last_of('/') + 1) + "/lagrangian/" + rname, o);
        }
    }
    if (parcels_.size() == 0 && !collated) {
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
        os << "geometry        coordinates;\n\n"
           << particleCountEntries()
           << "\n// ************************************************************************* //\n";
    }
    if (collision_) {
        // The referred-parcel cloud's uniform properties: the same
        // particle counts (particle::particleCount_ is one counter for all
        // clouds of a processor).
        const std::string rloc = time + "/uniform/lagrangian/referredParticleCloud";
        const std::string rdir = dir + "/uniform/lagrangian/referredParticleCloud";
        std::filesystem::create_directories(rdir);
        std::ofstream os(rdir + "/cloudProperties");
        header(os, "dictionary", rloc, "cloudProperties");
        os << "geometry        coordinates;\n\n"
           << particleCountEntries()
           << "\n// ************************************************************************* //\n";
    }
    const FilmCounts fc = film_.interaction >= 0 ? filmCountsTotal() : FilmCounts{};
    {
        std::ofstream os(udir + "/" + name_ + "OutputProperties");
        header(os, "dictionary", uloc, name_ + "OutputProperties");
        // Steady clouds write the sub-model state of the restored copy
        // (empty: storeState/restoreState discard what the evolve recorded).
        if (transient_) {
            if (foundation_ && !injectors_.empty()) {
                // OpenFOAM 13 InjectionModel::info at write times.
                os << "injectionModel\n{\n";
                for (const Injector& in : injectors_)
                    os << "    " << in.name << "\n    {\n        massInjected    " << fmt(in.massInjected, prec)
                       << ";\n        nParcelsInjected " << in.parcelsAddedTotal << ";\n        massDeferred    "
                       << fmt(in.massDeferred, prec) << ";\n        nParcelsDeferred " << fmt(in.nParcelsDeferred, prec)
                       << ";\n    }\n";
                os << "}\n\n";
            } else if (!injectors_.empty() || !staleInjectors_.empty()) {
                os << "injectionModel\n{\n";
                auto entry = [&](const std::string& name, double vol, double mass, label nInj, label added,
                                 double ts0) {
                    os << "    " << name << "\n    {\n        volumeTotal     " << fmt(vol, prec)
                       << ";\n        massInjected    " << fmt(mass, prec) << ";\n        nInjections     " << nInj
                       << ";\n        parcelsAddedTotal " << added << ";\n        timeStep0       " << fmt(ts0, prec)
                       << ";\n";
                };
                // The restored entries first (dictionary order), then new ones.
                for (const StaleInjector& si : staleInjectors_) {
                    entry(si.name, si.volumeTotal, si.massInjected, si.nInjections, si.parcelsAddedTotal, si.timeStep0);
                    os << "    }\n";
                }
                for (const Injector& in : injectors_) {
                    entry(in.name, in.volumeTotal, in.massInjected, in.nInjections, in.parcelsAddedTotal, in.timeStep0);
                    if (in.type == 2 && in.writeT0) os << "        t0              " << fmt(in.t0, prec) << ";\n";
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
            if (film_.interaction >= 0 && film_.areaFilm)
                os << "surfaceFilmModel\n{\n    " << film_.model << "\n    {\n        nParcelsTransferred "
                   << fc.transferred << ";\n        nParcelsInjected " << fc.injected << ";\n        massTransferred "
                   << fmt(fc.mass, prec) << ";\n        nParcelsSplashed " << fc.splashed << ";\n    }\n}\n\n";
            else if (film_.interaction >= 0 && !film_.of13 && io::v2412Dialect())
                os << "surfaceFilmModel\n{\n    thermoSurfaceFilm\n    {\n        nParcelsTransferred "
                   << fc.transferred << ";\n        nParcelsInjected " << fc.injected << ";\n        massTransferred "
                   << fmt(fc.mass, prec) << ";\n        nParcelsSplashed " << fc.splashed << ";\n    }\n}\n\n";
            else if (film_.interaction >= 0)
                os << (film_.of13 ? "surfaceFilm" : "surfaceFilmModel") << "\n{\n    "
                   << (film_.of13 ? "cloudFilmTransfer" : "thermoSurfaceFilm")
                   << "\n    {\n        nParcelsTransferred " << fc.transferred << ";\n        nParcelsInjected "
                   << fc.injected << ";\n        nParcelsSplashed " << fc.splashed << ";\n    }\n}\n\n";
            if (foundation_ && foundationLocal_) {
                // OpenFOAM 13/14 LocalInteraction::info: one entry per patch
                // ("N { v }" when all are equal).
                auto list = [&](const char* key, auto get) {
                    os << "        " << key;
                    for (std::size_t k = std::string(key).size(); k < 16; ++k) os << ' ';
                    const std::size_t n = groupNames_.size();
                    bool same = true;
                    for (std::size_t i = 1; i < n; ++i) same = same && get(i) == get(0);
                    if (n > 0 && same) {
                        os << n << " { " << get(0) << " };\n";
                    } else {
                        os << n << " (";
                        for (std::size_t i = 0; i < n; ++i) os << (i ? " " : "") << get(i);
                        os << ");\n";
                    }
                };
                os << "patchInteractionModel\n{\n    " << interactionModel_ << "\n    {\n";
                list("nEscape", [&](std::size_t i) { return std::to_string(escapeN_[i]); });
                list("massEscape", [&](std::size_t i) { return fmt(escapeMass_[i].total(), prec); });
                list("nStick", [&](std::size_t i) { return std::to_string(stickN_[i]); });
                list("massStick", [&](std::size_t i) { return fmt(stickMass_[i].total(), prec); });
                os << "    }\n}\n\n";
            } else if (foundation_) {
                // OpenFOAM 13 StandardWallInteraction::info: the totals.
                if (!interactionModel_.empty()) {
                    label ne = 0, ns = 0;
                    double me = 0, ms = 0;
                    for (std::size_t i = 0; i < escapeN_.size(); ++i) {
                        ne += escapeN_[i];
                        ns += stickN_[i];
                        me += escapeMass_[i].total();
                        ms += stickMass_[i].total();
                    }
                    os << "patchInteractionModel\n{\n    " << interactionModel_ << "\n    {\n        nEscape         "
                       << ne << ";\n        massEscape      " << fmt(me, prec) << ";\n        nStick          " << ns
                       << ";\n        massStick       " << fmt(ms, prec) << ";\n    }\n}\n\n";
                }
            } else if (!interactionModel_.empty() || multiInteraction_) {
                // patchInteractionModel none is inactive: OpenFOAM's
                // CloudSubModelBase::writeTime() is false, nothing is stored.
                os << "patchInteractionModel\n{\n    escapedParcels  " << escapedParcels_ << ";\n    escapedMass     "
                   << fmt(escapedMass_.total(), prec) << ";\n";
                auto modelLists = [&]() {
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
                };
                for (const std::string& m :
                     multiInteraction_ ? multiModels_ : std::vector<std::string>{interactionModel_}) {
                    if (m.empty()) continue;
                    if (m != "recycleInteraction") {
                        modelLists();
                        continue;
                    }
                    // RecycleInteraction: one list per recyclePatches entry with
                    // one injector (the totals at the write's info()).
                    auto rlists = [&](const char* key, auto get) {
                        os << "        " << key;
                        for (std::size_t k = std::string(key).size(); k < 16; ++k) os << ' ';
                        os << recycle_.size() << " (";
                        for (const RecyclePair& rp : recycle_) os << " 1 ( " << get(rp) << " )";
                        os << " );\n";
                    };
                    os << "    recycleInteraction\n    {\n";
                    rlists("nRemoved", [](const RecyclePair& rp) { return std::to_string(rp.nRemovedW); });
                    rlists("massRemoved", [&](const RecyclePair& rp) { return fmt(rp.massRemovedW, prec); });
                    rlists("nInjected", [](const RecyclePair& rp) { return std::to_string(rp.nInjectedW); });
                    rlists("massInjected", [&](const RecyclePair& rp) { return fmt(rp.massInjectedW, prec); });
                    os << "    }\n";
                }
                os << "}\n\n";
            }
            // phaseChangeModel none writes nothing (inactive model).
            if (reacting_.kind != CloudKind::kinematic && reacting_.kind != CloudKind::thermo &&
                reacting_.phaseChange.model != 0)
                os << "phaseChangeModel\n{\n    mass            " << fmt(phaseChangeMass_.total(), prec) << ";\n}\n\n";
            if (reacting_.kind == CloudKind::reactingMultiphase) {
                if (reacting_.coal.devol != 0)
                    os << "devolatilisationModel\n{\n    mass            " << fmt(devolatilisationMass_.total(), prec)
                       << ";\n}\n\n";
                if (reacting_.coal.surface != 0)
                    os << "surfaceReactionModel\n{\n    mass            " << fmt(surfaceReactionMass_.total(), prec)
                       << ";\n}\n\n";
            }
            if (reacting_.kind == CloudKind::heterogeneous && reacting_.hetero.model != 0)
                os << "heterogeneousReactionModel\n{\n    mass            " << fmt(surfaceReactionMass_.total(), prec)
                   << ";\n}\n\n";
        }
        {
            // ParticleCollector's model properties (set at its writes). The
            // cloud functions keep the real cloud as their owner, so steady
            // clouds keep these too.
            const bool zoneProps =
                std::any_of(zoneFns_.begin(), zoneFns_.end(), [](const auto& z) { return z.hasProps; });
            if (zoneProps ||
                std::any_of(collectors_.begin(), collectors_.end(), [](const auto& c) { return c.hasProps; })) {
                os << "cloudFunctionObject\n{\n";
                const auto list = [&](const std::vector<double>& v) {
                    std::string t = std::to_string(v.size());
                    const bool uniform =
                        !v.empty() && std::all_of(v.begin(), v.end(), [&](double x) { return x == v[0]; });
                    if (uniform) return t + " { " + fmt(v[0], prec) + " }";
                    t += " (";
                    for (double x : v) t += " " + fmt(x, prec);
                    return t + " )";
                };
                for (const ParticleCollectorFn& c : collectors_)
                    if (c.hasProps)
                        os << "    " << c.name << "\n    {\n        massTotal       " << list(c.propTotal)
                           << ";\n        massFlowRate    " << list(c.propRate) << ";\n    }\n";
                // ParticleZoneInfo: data (the particleInfo list) and maxIDs,
                // as dictionary entries made from lists (tokens one space
                // apart; a list of particleInfo is never uniform).
                for (const ParticleZoneInfoFn& z : zoneFns_) {
                    if (!z.hasProps) continue;
                    auto vec = [&](const Vec3& v) {
                        return "( " + fmt(v.x, prec) + " " + fmt(v.y, prec) + " " + fmt(v.z, prec) + " )";
                    };
                    os << "    " << z.name << "\n    {\n        data            " << z.propData.size() << " (";
                    for (const auto& q : z.propData)
                        os << " " << q.origId << " " << q.origProc << " " << vec(q.position) << " "
                           << fmt(q.time0, prec) << " " << fmt(q.age, prec) << " " << fmt(q.d0, prec) << " "
                           << fmt(q.d, prec) << " " << fmt(q.mass0, prec) << " " << fmt(q.mass, prec);
                    const std::vector<label>& mx = z.propMaxIDs;
                    os << " );\n        maxIDs          " << mx.size();
                    const bool uniform =
                        mx.size() > 1 && std::all_of(mx.begin(), mx.end(), [&](label x) { return x == mx[0]; });
                    if (uniform) {
                        os << " { " << mx[0] << " }";
                    } else {
                        os << " (";
                        for (label x : mx) os << " " << x;
                        os << " )";
                    }
                    os << ";\n    }\n";
                }
                os << "}\n\n";
            }
        }
        os << "\n// ************************************************************************* //\n";
        phaseChangeMass_.fold();
        devolatilisationMass_.fold();
        surfaceReactionMass_.fold();
        escapedMass_.fold();
        for (auto& m : escapeMass_) m.fold();
        for (auto& m : stickMass_) m.fold();
        filmTransferred0_ = fc.transferred;
        filmMassTransferred0_ = fc.mass;
        filmMassTransferred_ = 0;
        filmSplashed0_ = fc.splashed;
        filmInjected0_ = fc.injected;
        filmTransferred_ = 0;
        filmSplashed_ = 0;
        filmInjected_ = 0;
    }
    // OpenFOAM writes no parcel files for an empty cloud (but the collated
    // handler writes empty lists).
    if (parcels_.size() == 0 && !collated) {
        std::filesystem::remove_all(out);
        std::error_code ec;
        std::filesystem::remove(dir + "/lagrangian", ec);  // only if now empty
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
            // (v2412 DimensionedField: one blank line after the dimensions.)
            os << "dimensions      " << dims << (io::v2412Dialect() ? ";\n\n" : ";\n\n\n") << "value           " << val
               << ";\n\n\n// ************************************************************************* //\n";
        };
        for (int k = 0; k < 2; ++k) {
            const auto& [n, cls, dims] = fields[k];
            writeField(n, cls, dims, vals[k]);
        }
        // v2412 KinematicCloud: the mass the parcels hand to the carrier
        // (transferToCarrier; no Vela cloud does, so it stays zero).
        if (io::v2412Dialect())
            writeField("rhokTrans", "volScalarField::Internal", "[1 0 0 0 0 0 0]", value(nullptr, 0, 1));
        if (reacting_.kind != CloudKind::kinematic) {
            // ThermoCloud: hsCoeff, hsTrans; ReactingCloud: rhoTrans_<specie>.
            const std::vector<scalar> hs = hsTrans_.size() ? hsTrans_.toHost() : std::vector<scalar>{};
            const std::vector<scalar> hc = hsCoeff_.size() ? hsCoeff_.toHost() : std::vector<scalar>{};
            const std::vector<scalar> rt = rhoTrans_.size() ? rhoTrans_.toHost() : std::vector<scalar>{};
            const std::vector<double> hsd(hs.begin(), hs.end()), hcd(hc.begin(), hc.end());
            writeField("hsCoeff", "volScalarField::Internal", "[1 2 -2 -1 0 0 0]", value(hcd.data(), hcd.size(), 1));
            writeField("hsTrans", "volScalarField::Internal", "[1 2 -2 0 0 0 0]", value(hsd.data(), hsd.size(), 1));
            const std::size_t nc = static_cast<std::size_t>(mesh_.mesh().nCells);
            if (reacting_.radiation) {
                // ThermoCloud radiation sums (AUTO_WRITE).
                const std::tuple<const Array<scalar>*, const char*, const char*> rf[3] = {
                    {&radAreaP_, "radAreaP", "[0 2 0 0 0 0 0]"},
                    {&radAreaPT4_, "radAreaPT4", "[0 2 0 4 0 0 0]"},
                    {&radT4_, "radT4", "[0 0 0 4 0 0 0]"}};
                for (const auto& [a, n, dims] : rf) {
                    const std::vector<scalar> v = a->size() ? a->toHost() : std::vector<scalar>{};
                    const std::vector<double> vd(v.begin(), v.end());
                    writeField(n, "volScalarField::Internal", dims, value(vd.data(), vd.size(), 1));
                }
            }
            for (std::size_t i = 0; reacting_.kind != CloudKind::thermo && i < carrierNames_.size(); ++i) {
                std::vector<double> r;
                if (rt.size() >= (i + 1) * nc) r.assign(rt.begin() + i * nc, rt.begin() + (i + 1) * nc);
                writeField("rhoTrans_" + carrierNames_[i], "volScalarField::Internal", "[1 0 0 0 0 0 0]",
                           value(r.data(), r.size(), 1));
            }
        }
    }
}

void KinematicCloud::readRestart(const std::string& timeDir) {
    startDir_ = timeDir;
    // The injection models start their time0 at the start time.
    try {
        // <time> or <time>/<region>.
        const std::filesystem::path td(timeDir);
        const std::string tn = td.filename().string();
        const bool region =
            !tn.empty() && !(std::isdigit(static_cast<unsigned char>(tn[0])) || tn[0] == '-' || tn[0] == '.');
        const double t0 = userToSeconds(std::stod(region ? td.parent_path().filename().string() : tn));
        for (Injector& in : injectors_) in.time0 = t0;
        cdTime0_ = t0;  // PatchCollisionDensity time0
    } catch (const std::exception&) {
    }
    // ParticleErosion's Q (READ_IF_PRESENT) and PatchCollisionDensity's
    // density (read if present) continue from the start time.
    if (erosionOn_ && std::filesystem::exists(timeDir + "/" + name_ + "Q"))
        readCloudFnBoundary(timeDir + "/" + name_ + "Q", mesh_.mesh(), erosionQ_);
    for (PatchInteractionFieldsFn& f : pifFns_) {
        // READ_IF_PRESENT
        const std::string b = timeDir + "/" + name_ + ":" + f.name + ":";
        if (std::filesystem::exists(b + "mass")) readCloudFnBoundary(b + "mass", mesh_.mesh(), f.mass);
        if (std::filesystem::exists(b + "count")) readCloudFnBoundary(b + "count", mesh_.mesh(), f.count);
    }
    if (collisionDensityOn_ && std::filesystem::exists(timeDir + "/" + name_ + ":collisionDensity")) {
        readCloudFnBoundary(timeDir + "/" + name_ + ":collisionDensity", mesh_.mesh(), cd_);
        cd0_ = cd_;
    }
    const std::string dir = timeDir + "/lagrangian/" + name_;
    // coordinates (v1706 and later): (a b c d) cell tetFace tetPt. OpenFOAM
    // Foundation (13) writes the same barycentric records as `positions`
    // (IOPosition); the pre-v1706 positions file holds (x y z) cell.
    std::string coordFile = dir + "/coordinates";
    if (!std::filesystem::exists(coordFile)) {
        if (std::filesystem::exists(dir + "/positions")) {
            if (!barycentricPositionsFile(dir + "/positions"))
                refuse("positions", dir +
                                        ": a cloud in the pre-v1706 positions format (no coordinates file) is not "
                                        "supported yet");
            coordFile = dir + "/positions";
        } else {
            // No parcels here (an empty cloud writes no parcel files).
            readRestartUniform(timeDir);
            return;
        }
    }
    const auto tok = listTokens(coordFile);
    const label n = tok.empty() ? 0 : std::stol(tok[0]);
    const auto co = readNumbers(coordFile, n, 7);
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
    if (has("tTurb")) h.tTurb = scalars("tTurb");
    if (has("UTurb")) h.UTurb = vectors("UTurb");
    if (reacting_.kind != CloudKind::kinematic) {
        // ThermoParcel T, Cp; ReactingParcel mass0 and the mass fractions
        // (the names write() uses).
        auto need = [&](const std::string& f) {
            if (!has(f.c_str())) throw std::runtime_error(dir + "/" + f + " not found (cloud " + name_ + ")");
            return scalars(f.c_str());
        };
        h.T = need("T");
        h.Cp = need("Cp");
        // OpenFOAM 13/14 reacting parcels keep no mass0 (only the multiphase
        // parcel writes it): start it from the parcel mass.
        if (reacting_.kind == CloudKind::reacting && foundation_ && !has("mass0")) {
            h.mass0.resize(h.T.size());
            for (std::size_t k = 0; k < h.mass0.size(); ++k) {
                const double dk = double(h.d[k]);
                h.mass0[k] = static_cast<scalar>(double(h.rho[k]) * (3.14159265358979323846 / 6.0 * (dk * dk * dk)));
            }
        } else if (reacting_.kind != CloudKind::thermo) {
            h.mass0 = need("mass0");
        }
        const std::size_t nY = static_cast<std::size_t>(h.nY);
        auto setColumn = [&](std::size_t j, const std::vector<scalar>& v) {
            for (std::size_t k = 0; k < v.size(); ++k) h.Y[k * nY + j] = v[k];
        };
        const char* typeNames[3] = {"gas", "liquid", "solid"};
        if (reacting_.kind == CloudKind::heterogeneous) {
            // Pure solid parcels; v1912 reads F0 only (nF 1), and the
            // parcels burn (canCombust 1).
            const std::size_t np = h.T.size();
            for (std::size_t k = 0; k < np; ++k) {
                h.Y[k * nY + static_cast<std::size_t>(reacting_.idSolid)] = 1;
                h.canCombust[k] = 1;
            }
            const CompositionPhase& p = reacting_.phases[static_cast<std::size_t>(reacting_.idSolid)];
            const int o = reacting_.phaseOffset(reacting_.idSolid);
            if (reacting_.hetero.nF > 0) setColumn(static_cast<std::size_t>(o) + p.names.size(), need("F0"));
            for (std::size_t i = 0; i < p.names.size(); ++i)
                setColumn(static_cast<std::size_t>(o) + i, need("Y" + p.names[i]));
        }
        for (std::size_t ph = 0; reacting_.kind != CloudKind::heterogeneous && ph < reacting_.phases.size(); ++ph) {
            const CompositionPhase& p = reacting_.phases[ph];
            const int o = reacting_.phaseOffset(static_cast<int>(ph));
            if (reacting_.kind == CloudKind::reactingMultiphase)
                setColumn(ph, need(std::string("Y") + typeNames[p.type]));
            for (std::size_t i = 0; i < p.names.size(); ++i) {
                std::vector<scalar> v = need("Y" + p.names[i] + p.stateLabel());
                if (reacting_.kind == CloudKind::reactingMultiphase)
                    for (std::size_t k = 0; k < v.size(); ++k) {
                        const scalar den = h.Y[k * nY + ph] + kRootVSmallS;
                        v[k] = den > 0 ? v[k] / den : scalar(0);
                    }
                setColumn(static_cast<std::size_t>(o) + i, v);
            }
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
            // OpenFOAM 13/14's SprayParcel has no user field (it stays 0).
            if (j == spUser && io::foundationDialect()) continue;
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
        const auto procs = has("collisionRecordsPairOrigProcOfOther")
                               ? readFieldField(dir + "/collisionRecordsPairOrigProcOfOther", n, 1)
                               : std::vector<std::vector<double>>{};
        const auto data = readFieldField(dir + "/collisionRecordsPairData", n, 3);
        for (std::size_t k = 0; k < ids.size(); ++k) {
            if (ids[k].size() > static_cast<std::size_t>(kPairRecords))
                throw std::runtime_error(dir + ": a parcel has more pair collision records than VelaCFD keeps");
            h.nPair[k] = static_cast<label>(ids[k].size());
            for (std::size_t r = 0; r < ids[k].size(); ++r) {
                const label proc = k < procs.size() && r < procs[k].size() ? static_cast<label>(procs[k][r]) : 0;
                h.pairId[k * kPairRecords + r] = pairKey(proc, static_cast<label>(ids[k][r]));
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

    readRestartUniform(timeDir);
}

void KinematicCloud::readRestartUniform(const std::string& timeDir) {
    // The totals of the evaporated, devolatilised and reacted mass.
    const auto readMassTotals = [&](const io::Dictionary& op) {
        if (const io::Dictionary* pc = op.findDict("phaseChangeModel"))
            phaseChangeMass_ = WriteSum{pc->getOrDefault<double>("mass", 0.0), 0.0};
        if (const io::Dictionary* dv = op.findDict("devolatilisationModel"))
            devolatilisationMass_ = WriteSum{dv->getOrDefault<double>("mass", 0.0), 0.0};
        if (const io::Dictionary* sr = op.findDict(
                reacting_.kind == CloudKind::heterogeneous ? "heterogeneousReactionModel" : "surfaceReactionModel"))
            surfaceReactionMass_ = WriteSum{sr->getOrDefault<double>("mass", 0.0), 0.0};
    };
    // Particle count and sub-model state.
    io::ParseOptions po;
    po.caseDir = case_.dir();
    const std::string udir = timeDir + "/uniform/lagrangian/" + name_;
    if (std::filesystem::exists(udir + "/cloudProperties")) {
        const io::Dictionary cp = io::readDictionary(udir + "/cloudProperties", po);
        const std::string me = "processor" + std::to_string(parallel::active() ? parallel::myRank() : 0);
        if (const io::Dictionary* p0 = cp.findDict(me))
            *origCounter_ =
                p0->getOrDefault<label>("particleCount", *origCounter_) + (foundation_ ? foundationLocateIds_ : 0);
    }
    if (foundation_ && std::filesystem::exists(udir + "/" + name_ + "OutputProperties")) {
        // OpenFOAM 13: the injection models' state, and the film transfer
        // counts (the patch interaction counts are read from the model's
        // base dictionary, where they are never written: they restart at 0).
        const io::Dictionary op = io::readDictionary(udir + "/" + name_ + "OutputProperties", po);
        if (const io::Dictionary* im = op.findDict("injectionModel"))
            for (Injector& in : injectors_)
                if (const io::Dictionary* m = im->findDict(in.name)) {
                    in.massInjected = m->getOrDefault<double>("massInjected", 0.0);
                    in.parcelsAddedTotal = static_cast<label>(m->getOrDefault<double>("nParcelsInjected", 0.0));
                    in.massDeferred = m->getOrDefault<double>("massDeferred", 0.0);
                    in.nParcelsDeferred = m->getOrDefault<double>("nParcelsDeferred", 0.0);
                }
        // OpenFOAM 13/14 LocalInteraction reads its per-patch lists back
        // (getModelProperty) and adds the new counts to them.
        if (const io::Dictionary* pmd = foundationLocal_ ? op.findDict("patchInteractionModel") : nullptr)
            if (const io::Dictionary* li = pmd->findDict(interactionModel_)) {
                auto values = [&](const char* key) {
                    std::vector<double> v;
                    bool brace = false;
                    if (const io::Entry* e = li->findEntry(key))
                        for (const io::Token& t : e->stream()) {
                            if (t.isPunct('{')) brace = true;
                            if (t.type == io::Token::Type::Label) v.push_back(static_cast<double>(t.labelValue));
                            if (t.type == io::Token::Type::Scalar) v.push_back(t.scalarValue);
                        }
                    std::vector<double> out(groupNames_.size(), 0.0);
                    if (v.empty()) return out;
                    for (std::size_t i = 0; i < out.size(); ++i)
                        out[i] = brace ? (v.size() > 1 ? v[1] : 0.0) : (1 + i < v.size() ? v[1 + i] : 0.0);
                    return out;
                };
                const auto ne = values("nEscape"), me = values("massEscape");
                const auto ns = values("nStick"), ms = values("massStick");
                for (std::size_t i = 0; i < groupNames_.size(); ++i) {
                    escapeN_[i] = static_cast<label>(ne[i]);
                    escapeMass_[i] = WriteSum{me[i], 0.0};
                    stickN_[i] = static_cast<label>(ns[i]);
                    stickMass_[i] = WriteSum{ms[i], 0.0};
                }
            }
        if (const io::Dictionary* sf = op.findDict("surfaceFilm"))
            if (const io::Dictionary* t = sf->findDict("cloudFilmTransfer")) {
                filmTransferred0_ = static_cast<label>(t->getOrDefault<double>("nParcelsTransferred", 0.0));
                filmInjected0_ = static_cast<label>(t->getOrDefault<double>("nParcelsInjected", 0.0));
                filmSplashed0_ = static_cast<label>(t->getOrDefault<double>("nParcelsSplashed", 0.0));
            }
        readMassTotals(op);
    } else if (std::filesystem::exists(udir + "/" + name_ + "OutputProperties")) {
        const io::Dictionary op = io::readDictionary(udir + "/" + name_ + "OutputProperties", po);
        if (const io::Dictionary* im = op.findDict("injectionModel")) {
            staleInjectors_.clear();
            for (const std::string& key : im->keys()) {
                const io::Dictionary* m = im->findDict(key);
                if (!m) continue;
                bool configured = false;
                for (const Injector& in : injectors_) configured = configured || in.name == key;
                if (configured) continue;
                StaleInjector si;
                si.name = key;
                si.volumeTotal = m->getOrDefault<double>("volumeTotal", 0.0);
                si.massInjected = m->getOrDefault<double>("massInjected", 0.0);
                si.nInjections = static_cast<label>(m->getOrDefault<double>("nInjections", 0.0));
                si.parcelsAddedTotal = static_cast<label>(m->getOrDefault<double>("parcelsAddedTotal", 0.0));
                si.timeStep0 = m->getOrDefault<double>("timeStep0", 0.0);
                staleInjectors_.push_back(si);
            }
        }
        if (const io::Dictionary* im = op.findDict("injectionModel"))
            for (Injector& in : injectors_)
                if (const io::Dictionary* m = im->findDict(in.name)) {
                    // ESI: the injection base class reads volumeTotal, but
                    // every model except the two that restart from their saved
                    // particle lists sets it again in its constructor, so the
                    // file's (rounded) value is not used.
                    if (in.type == 4 || in.type == 5)
                        in.volumeTotal = m->getOrDefault<double>("volumeTotal", in.volumeTotal);
                    in.massInjected = m->getOrDefault<double>("massInjected", 0.0);
                    in.nInjections = static_cast<label>(m->getOrDefault<double>("nInjections", 0.0));
                    in.parcelsAddedTotal = static_cast<label>(m->getOrDefault<double>("parcelsAddedTotal", 0.0));
                    in.timeStep0 = m->getOrDefault<double>("timeStep0", 0.0);
                    if (in.type == 2) in.t0 = m->getOrDefault<double>("t0", 0.0);
                }
        if (const io::Dictionary* sf = op.findDict("surfaceFilmModel"))
            if (const io::Dictionary* t = sf->findDict(film_.model)) {
                filmMassTransferred0_ = t->getOrDefault<double>("massTransferred", 0.0);
                filmTransferred0_ = static_cast<label>(t->getOrDefault<double>("nParcelsTransferred", 0.0));
                filmInjected0_ = static_cast<label>(t->getOrDefault<double>("nParcelsInjected", 0.0));
                filmSplashed0_ = static_cast<label>(t->getOrDefault<double>("nParcelsSplashed", 0.0));
            }
        readMassTotals(op);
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
            escapedParcelsW_ = escapedParcels_;
            escapedMassW_ = escapedMass_.total();
            if (const io::Dictionary* rd = recycle_.empty() ? nullptr : pm->findDict("recycleInteraction")) {
                // "N ( 1 ( v ) ... )": one injector per recyclePatches entry.
                auto values = [&](const char* key) {
                    std::vector<double> v;
                    if (const io::Entry* e = rd->findEntry(key))
                        for (const io::Token& t : e->stream()) {
                            if (t.type == io::Token::Type::Label) v.push_back(static_cast<double>(t.labelValue));
                            if (t.type == io::Token::Type::Scalar) v.push_back(t.scalarValue);
                        }
                    std::vector<double> out(recycle_.size(), 0.0);
                    for (std::size_t i = 0; i < out.size() && 2 + 2 * i < v.size(); ++i) out[i] = v[2 + 2 * i];
                    return out;
                };
                const auto nr = values("nRemoved"), mr = values("massRemoved");
                const auto ni = values("nInjected"), mi = values("massInjected");
                for (std::size_t i = 0; i < recycle_.size(); ++i) {
                    RecyclePair& rp = recycle_[i];
                    rp.nRemoved = rp.nRemovedW = static_cast<label>(nr[i]);
                    rp.nInjected = rp.nInjectedW = static_cast<label>(ni[i]);
                    rp.massRemoved = WriteSum{mr[i], 0.0};
                    rp.massInjected = WriteSum{mi[i], 0.0};
                    rp.massRemovedW = mr[i];
                    rp.massInjectedW = mi[i];
                }
            }
        }
        if (const io::Dictionary* cfo = op.findDict("cloudFunctionObject"))
            for (ParticleZoneInfoFn& z : zoneFns_)
                if (const io::Dictionary* d = cfo->findDict(z.name)) {
                    // ParticleZoneInfo: restarts with the stored particles
                    // when maxIDs has one entry per processor.
                    // Decomposed: only the master reads them (it wrote the
                    // combined list; the others' are empty).
                    if (parallel::active() && !parallel::master()) continue;
                    const io::Entry* me = d->findEntry("maxIDs");
                    const io::Entry* de = d->findEntry("data");
                    if (!me || !de) continue;
                    std::size_t i = 0;
                    const NumTree mt = parseNumTree(me->stream(), i, z.name + ": maxIDs");
                    const std::size_t nProcs = parallel::active() ? static_cast<std::size_t>(parallel::nRanks()) : 1u;
                    if (mt.items.size() != nProcs) {
                        log_ << "--> FOAM Warning : " << z.name
                             << ": case restarted with a different number of processors. Restarting particle "
                                "statistics.\n";
                        continue;
                    }
                    z.maxIDs.clear();
                    for (const auto& it : mt.items) z.maxIDs.push_back(static_cast<label>(it.value));
                    // data: N ( origID origProc ( x y z ) time0 age d0 d mass0
                    // mass ... ), read token by token (a label before a "("
                    // is not a list size here).
                    const io::TokenList& ts = de->stream();
                    std::size_t k = 0;
                    const std::string where = z.name + ": data";
                    auto number = [&]() {
                        if (k >= ts.size() ||
                            (ts[k].type != io::Token::Type::Label && ts[k].type != io::Token::Type::Scalar))
                            throw std::runtime_error(where + ": number expected");
                        return ts[k++].number();
                    };
                    auto punct = [&](char c) {
                        if (k >= ts.size() || !ts[k].isPunct(c))
                            throw std::runtime_error(where + ": '" + std::string(1, c) + "' expected");
                        ++k;
                    };
                    const auto count = static_cast<std::size_t>(number());
                    punct('(');
                    z.data.clear();
                    z.index.clear();
                    for (std::size_t p = 0; p < count; ++p) {
                        ParticleZoneInfoFn::Rec q;
                        q.origId = static_cast<label>(number());
                        q.origProc = static_cast<label>(number());
                        punct('(');
                        const double x = number(), y = number(), zc = number();
                        punct(')');
                        q.position = Vec3{static_cast<scalar>(x), static_cast<scalar>(y), static_cast<scalar>(zc)};
                        q.time0 = number();
                        q.age = number();
                        q.d0 = number();
                        q.d = number();
                        q.mass0 = number();
                        q.mass = number();
                        z.index.emplace(pairKey(q.origProc, q.origId), z.data.size());
                        z.data.push_back(q);
                    }
                    punct(')');
                    z.hasProps = true;
                }
        if (const io::Dictionary* cfo = op.findDict("cloudFunctionObject"))
            for (ParticleCollectorFn& c : collectors_)
                if (const io::Dictionary* d = cfo->findDict(c.name)) {
                    const auto values = [&](const char* key) {
                        std::vector<double> v;
                        if (const io::Entry* e = d->findEntry(key)) {
                            std::size_t i = 0;
                            const NumTree t = parseNumTree(e->stream(), i, c.name + ": " + key);
                            for (const NumTree& x : t.items) v.push_back(x.value);
                        }
                        return v;
                    };
                    c.propTotal = values("massTotal");
                    c.propRate = values("massFlowRate");
                    c.hasProps = true;
                }
    }
}

}  // namespace vela::lagrangian
