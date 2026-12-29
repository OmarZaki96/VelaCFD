// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/lagrangian/cloud13.hpp"

#include <algorithm>
#include <cctype>
#include <cfloat>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <functional>
#include <limits>
#include <stdexcept>

#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/token.hpp"
#include "vela/io/writer.hpp"
#include "vela/lagrangian/point_interpolation.hpp"
#include "vela/lagrangian/track_mesh.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/mesh/poly_mesh.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::lagrangian {

namespace {

// OpenFOAM 13's double constants.
constexpr scalar kVGreat = DBL_MAX / 10;
constexpr scalar kVSmall = DBL_MIN;
constexpr scalar kSmall = DBL_EPSILON;
const scalar kRootVSmall = std::sqrt(DBL_MIN);
const scalar kRootGreat = std::sqrt(1.0 / DBL_EPSILON);
const scalar kRootSmall = std::sqrt(DBL_EPSILON);
constexpr int kMaxNTracksBehind = 48;
constexpr scalar kPi = 3.14159265358979323846;

// The states of the particles (Particle::state); patch states follow.
constexpr int kComplete = 0, kInCell = 1, kOnInternalFace = 2, kOnPatch0 = 3, kToBeRemoved = -1;

[[noreturn]] void refuse(const std::string& what) { io::refuse("Lagrangian", what); }

std::uint32_t rot(std::uint32_t x, int k) { return (x << k) | (x >> (32 - k)); }

// A number with an optional OpenFOAM 13 unit ("0.02 [mm]").
scalar readWithUnits(const io::Dictionary& d, const std::string& key, const std::string& where) {
    const std::string s = io::toString(d.lookupStream(key));
    char* end = nullptr;
    const scalar v = std::strtod(s.c_str(), &end);
    if (end == s.c_str()) throw std::runtime_error(where + "/" + key + ": a number expected");
    std::string rest(end);
    rest.erase(std::remove_if(rest.begin(), rest.end(), [](char c) { return c == ' ' || c == '\t'; }), rest.end());
    if (rest.empty() || rest == "[m]" || rest == "[s]" || rest == "[]") return v;
    if (rest == "[mm]") return v * 1e-3;
    if (rest == "[um]" || rest == "[μm]") return v * 1e-6;
    if (rest == "[cm]") return v * 1e-2;
    if (rest == "[ms]") return v * 1e-3;
    refuse(where + "/" + key + ": the unit " + rest + " is not supported yet ([m], [cm], [mm], [um], [s], [ms])");
}

// setConstraintTypes entries (`cyclic { type cyclic; }`, ...): conditions
// for patch types this mesh does not have (every patch other than patch,
// wall and empty is refused), which OpenFOAM reads only for such patches.
void markConstraintTypesRead(const io::Dictionary& bf) {
    std::function<void(const io::Dictionary&)> all = [&](const io::Dictionary& d) {
        for (const io::Entry* e : d.entries()) {
            e->markUsed();
            if (e->isDict()) all(e->dict());
        }
    };
    for (const io::Entry* e : bf.entries()) {
        if (e->used() || !e->isDict()) continue;
        const io::Entry* t = e->dict().findEntry("type");
        if (t && t->isStream() && e->dict().get<std::string>("type") == e->keyword()) {
            e->markUsed();
            all(e->dict());
        }
    }
}

}  // namespace

namespace {

// OpenFOAM's writeEntry: the keyword padded to 16 columns, the value.
std::string entryOf13(int indent, const std::string& key, const std::string& value) {
    std::string t(static_cast<std::size_t>(indent), ' ');
    t += key;
    t.append(key.size() < 15 ? 16 - key.size() : 1, ' ');
    return t + value + ";\n";
}
// writeKeyword for a sub-dictionary written after it (the padding kept).
std::string keywordOf13(int indent, const std::string& key) {
    std::string t(static_cast<std::size_t>(indent), ' ');
    t += key;
    t.append(key.size() < 15 ? 16 - key.size() : 1, ' ');
    return t + "\n";
}
std::string scalarOf13(double v, int precision) {
    std::string t;
    io::appendScalar(t, v, precision);
    return t;
}
// writeEntry(os, Function1) of a constant: a dictionary with type and value.
std::string constantFunction1Of13(int indent, const std::string& key, const std::string& value) {
    const std::string in(static_cast<std::size_t>(indent), ' ');
    return keywordOf13(indent, key) + in + "{\n" + entryOf13(indent + 4, "type", "constant") +
           entryOf13(indent + 4, "value", value) + in + "}\n";
}

}  // namespace

std::uint32_t openfoamStringHash(const std::string& str, std::uint32_t seed) {
    const auto* k = reinterpret_cast<const unsigned char*>(str.data());
    std::size_t n = str.size();
    std::uint32_t a, b, c;
    a = b = c = 0xdeadbeefU + static_cast<std::uint32_t>(n) + seed;
    auto word = [&](std::size_t i) {
        return static_cast<std::uint32_t>(k[i]) + (static_cast<std::uint32_t>(k[i + 1]) << 8) +
               (static_cast<std::uint32_t>(k[i + 2]) << 16) + (static_cast<std::uint32_t>(k[i + 3]) << 24);
    };
    std::size_t i = 0;
    while (n > 12) {
        a += word(i);
        b += word(i + 4);
        c += word(i + 8);
        a -= c;
        a ^= rot(c, 4);
        c += b;
        b -= a;
        b ^= rot(a, 6);
        a += c;
        c -= b;
        c ^= rot(b, 8);
        b += a;
        a -= c;
        a ^= rot(c, 16);
        c += b;
        b -= a;
        b ^= rot(a, 19);
        a += c;
        c -= b;
        c ^= rot(b, 4);
        b += a;
        n -= 12;
        i += 12;
    }
    if (n == 0) return c;
    unsigned char t[12] = {};
    for (std::size_t j = 0; j < n; ++j) t[j] = k[i + j];
    auto tw = [&](int j) {
        return static_cast<std::uint32_t>(t[j]) + (static_cast<std::uint32_t>(t[j + 1]) << 8) +
               (static_cast<std::uint32_t>(t[j + 2]) << 16) + (static_cast<std::uint32_t>(t[j + 3]) << 24);
    };
    a += tw(0);
    b += tw(4);
    c += tw(8);
    c ^= b;
    c -= rot(b, 14);
    a ^= c;
    a -= rot(c, 11);
    b ^= a;
    b -= rot(a, 25);
    c ^= b;
    c -= rot(b, 16);
    a ^= c;
    a -= rot(c, 4);
    b ^= a;
    b -= rot(a, 14);
    c ^= b;
    c -= rot(b, 24);
    return c;
}

// The text of an OpenFOAM file after its FoamFile header, without comments.
std::string fileBody13(const std::string& t) {
    std::string s;
    s.reserve(t.size());
    for (std::size_t i = 0; i < t.size();) {
        if (t.compare(i, 2, "//") == 0) {
            while (i < t.size() && t[i] != '\n') ++i;
            continue;
        }
        if (t.compare(i, 2, "/*") == 0) {
            const std::size_t e = t.find("*/", i + 2);
            i = e == std::string::npos ? t.size() : e + 2;
            continue;
        }
        s += t[i++];
    }
    if (const std::size_t h = s.find("FoamFile"); h != std::string::npos) {
        std::size_t i = s.find('{', h);
        for (int depth = 0; i < s.size(); ++i) {
            if (s[i] == '{') ++depth;
            if (s[i] == '}' && --depth == 0) break;
        }
        s.erase(0, i + 1);
    }
    return s;
}

Value13 parseValue13(const std::string& s, std::size_t& i, const std::string& where) {
    auto ws = [&]() {
        while (i < s.size() && std::isspace(static_cast<unsigned char>(s[i]))) ++i;
    };
    ws();
    if (i >= s.size()) throw std::runtime_error(where + ": unexpected end of the file");
    if (s[i] == '(') {
        ++i;
        Value13 v;
        v.list = true;
        for (;;) {
            ws();
            if (i >= s.size()) throw std::runtime_error(where + ": unterminated list");
            if (s[i] == ')') {
                ++i;
                return v;
            }
            v.items.push_back(parseValue13(s, i, where));
        }
    }
    const char* b = s.c_str() + i;
    char* e = nullptr;
    const double x = std::strtod(b, &e);
    if (e == b) throw std::runtime_error(where + ": a number expected at \"" + s.substr(i, 20) + "\"");
    const bool integer = std::all_of(b, static_cast<const char*>(e), [](char ch) { return std::isdigit(static_cast<unsigned char>(ch)) || ch == '-'; });
    i = static_cast<std::size_t>(e - s.c_str());
    std::size_t k = i;
    while (k < s.size() && std::isspace(static_cast<unsigned char>(s[k]))) ++k;
    if (integer && k < s.size() && (s[k] == '(' || s[k] == '{')) {
        const std::size_t n = static_cast<std::size_t>(x);
        i = k;
        if (s[k] == '(') {
            Value13 v = parseValue13(s, i, where);
            if (v.items.size() != n) throw std::runtime_error(where + ": a list of " + std::to_string(n) + " values holds " + std::to_string(v.items.size()));
            return v;
        }
        ++i;
        const Value13 one = parseValue13(s, i, where);
        ws();
        if (i >= s.size() || s[i] != '}') throw std::runtime_error(where + ": '}' expected");
        ++i;
        Value13 v;
        v.list = true;
        v.items.assign(n, one);
        return v;
    }
    Value13 v;
    v.x = x;
    return v;
}

Cloud13::Cloud13(const std::string& cloudName, const io::Case& c, const PolyMesh& mesh, const MeshGeometry& geometry,
                 const TrackMesh& trackMesh, scalar nu, const std::string& startTime)
    : name_(cloudName), mesh_(mesh), geometry_(geometry), trackMesh_(trackMesh), nu_(nu) {
    view_ = trackMesh_.hostView();
    cellLengthScale_.resize(geometry_.cellVolumes.size());
    for (std::size_t i = 0; i < cellLengthScale_.size(); ++i)
        cellLengthScale_[i] = std::abs(std::cbrt(geometry_.cellVolumes[i]));
    setupParallel(c);
    readModels(c);
    readFields(c, startTime);
    if (UcCellPoint_)
        pointInterp_ =
            std::make_unique<PointInterpolation>(mesh_, geometry_, parallel::active() ? &c.meshExtras() : nullptr);
    if (pointInterp_ && pointInterp_->hasConstraintPatches())
        refuse("cellPoint interpolation of the carrier velocity on a mesh with symmetry or wedge patches");
}

Cloud13::Cloud13(const std::string& cloudName, const io::Case& c, const PolyMesh& mesh, const MeshGeometry& geometry,
                 const TrackMesh& trackMesh, const std::string& startTime, const Vec3& g)
    : name_(cloudName), mesh_(mesh), geometry_(geometry), trackMesh_(trackMesh), parcel_(true), g_(g) {
    view_ = trackMesh_.hostView();
    cellLengthScale_.resize(geometry_.cellVolumes.size());
    for (std::size_t i = 0; i < cellLengthScale_.size(); ++i)
        cellLengthScale_[i] = std::abs(std::cbrt(geometry_.cellVolumes[i]));
    setupParallel(c);
    readModels(c);
    readFields(c, startTime);
    if (UcCellPoint_)
        pointInterp_ =
            std::make_unique<PointInterpolation>(mesh_, geometry_, parallel::active() ? &c.meshExtras() : nullptr);
    if (pointInterp_ && pointInterp_->hasConstraintPatches())
        refuse("cellPoint interpolation of the carrier velocity on a mesh with symmetry or wedge patches");
    patchIsWall_.resize(mesh_.patches.size());
    for (std::size_t pi = 0; pi < mesh_.patches.size(); ++pi) patchIsWall_[pi] = mesh_.patches[pi].type == "wall";
    // cellPointLagrangianAccumulator: the cells of each point in ascending
    // order (primitiveMesh::pointCells), weighted by 1/|point - centre|.
    const label nc = static_cast<label>(geometry_.cellVolumes.size());
    std::vector<std::vector<label>> cellPoints(static_cast<std::size_t>(nc));
    for (label f = 0; f < mesh_.nFaces(); ++f) {
        const label n = mesh_.faceSize(f);
        const label* fp = mesh_.face(f);
        for (label c2 : {mesh_.owner[static_cast<std::size_t>(f)],
                         f < mesh_.nInternalFaces() ? mesh_.neighbour[static_cast<std::size_t>(f)] : label(-1)}) {
            if (c2 < 0) continue;
            auto& cp = cellPoints[static_cast<std::size_t>(c2)];
            for (label k = 0; k < n; ++k) cp.push_back(fp[k]);
        }
    }
    pointCells_.assign(static_cast<std::size_t>(mesh_.nPoints()), {});
    for (label ci = 0; ci < nc; ++ci) {
        auto& cp = cellPoints[static_cast<std::size_t>(ci)];
        std::sort(cp.begin(), cp.end());
        cp.erase(std::unique(cp.begin(), cp.end()), cp.end());
        for (label pt : cp) pointCells_[static_cast<std::size_t>(pt)].push_back(ci);
    }
    pointCellWeights_.resize(pointCells_.size());
    std::vector<double> pointWeights(pointCells_.size(), 0.0);
    for (std::size_t pt = 0; pt < pointCells_.size(); ++pt) {
        auto& w = pointCellWeights_[pt];
        w.resize(pointCells_[pt].size());
        for (std::size_t k = 0; k < w.size(); ++k) {
            const Vec3 dx = mesh_.points[pt] - geometry_.cellCentres[static_cast<std::size_t>(pointCells_[pt][k])];
            w[k] = 1 / std::sqrt(dotOF(dx, dx));
            pointWeights[pt] += w[k];
        }
    }
    // (syncPointList plusEqOp: the weights of every processor's cells.)
    if (shared_) shared_->sum(pointWeights, 1);
    for (std::size_t pt = 0; pt < pointCells_.size(); ++pt)
        for (scalar& x : pointCellWeights_[pt]) x /= pointWeights[pt];
    pointAccumulating_.assign(pointCells_.size(), -1);
    carrierSu_.assign(static_cast<std::size_t>(nc), Vec3{});
}

Cloud13::~Cloud13() = default;

void Cloud13::setupParallel(const io::Case& c) {
    // randomGenerator::seed::x(false): the non-global generators are offset
    // by the processor.
    Random13::setProcessor(parallel::active() ? parallel::myRank() : 0, parallel::active() ? parallel::nRanks() : 1);
    procPatchOf_.assign(mesh_.patches.size(), -1);
    if (!parallel::active()) return;
    procPatches_ = parallel::processorPatches(mesh_, c.meshExtras());
    for (std::size_t k = 0; k < procPatches_.size(); ++k) {
        if (procPatches_[k].referPatch >= 0)
            refuse("processorCyclic patch " + mesh_.patches[static_cast<std::size_t>(procPatches_[k].patchi)].name +
                   " in a decomposed run");
        procPatchOf_[static_cast<std::size_t>(procPatches_[k].patchi)] = static_cast<int>(k);
    }
    shared_ = std::make_unique<parallel::SharedPoints>(mesh_, procPatches_);
    pointShared_.assign(static_cast<std::size_t>(mesh_.nPoints()), 0);
    for (label pt : shared_->points()) pointShared_[static_cast<std::size_t>(pt)] = 1;
}

// processorLagrangianPatch initEvaluate/evaluate: the particles on each
// processor patch go to the neighbour (patch-local face, coordinates,
// tet triangle and every field) and are removed here; the received ones,
// patch after patch, are appended in the face's owner cell
// (tracking::outProcessor: faceTri mirrored, coordinates reflected).
void Cloud13::crossProcessors() {
    if (procPatches_.empty()) return;
    std::vector<std::vector<Particle>> send(procPatches_.size());
    for (Particle& p : p_) {
        if (p.state < kOnPatch0) continue;
        const int k = procPatchOf_[static_cast<std::size_t>(p.state - kOnPatch0)];
        if (k < 0) continue;
        Particle q = p;
        q.cell = -1;
        q.face -= procPatches_[static_cast<std::size_t>(k)].start;
        send[static_cast<std::size_t>(k)].push_back(q);
        p.state = kToBeRemoved;
    }
    std::vector<long long> nSend(procPatches_.size()), nRecv(procPatches_.size());
    {
        parallel::Exchange ex;
        for (std::size_t k = 0; k < procPatches_.size(); ++k) {
            nSend[k] = static_cast<long long>(send[k].size());
            ex.receive(procPatches_[k].neighbProcNo, 7100 + procPatches_[k].tag, &nRecv[k], sizeof(long long));
            ex.send(procPatches_[k].neighbProcNo, 7100 + procPatches_[k].tag, &nSend[k], sizeof(long long));
        }
        ex.waitAll();
    }
    std::vector<std::vector<Particle>> recv(procPatches_.size());
    {
        parallel::Exchange ex;
        for (std::size_t k = 0; k < procPatches_.size(); ++k) {
            recv[k].resize(static_cast<std::size_t>(nRecv[k]));
            if (nRecv[k] > 0)
                ex.receive(procPatches_[k].neighbProcNo, 7200 + procPatches_[k].tag, recv[k].data(),
                           recv[k].size() * sizeof(Particle));
            if (nSend[k] > 0)
                ex.send(procPatches_[k].neighbProcNo, 7200 + procPatches_[k].tag, send[k].data(),
                        send[k].size() * sizeof(Particle));
        }
        ex.waitAll();
    }
    for (std::size_t k = 0; k < procPatches_.size(); ++k) {
        const parallel::ProcessorPatch& pp = procPatches_[k];
        for (Particle q : recv[k]) {
            q.face += pp.start;
            q.cell = mesh_.owner[static_cast<std::size_t>(q.face)];
            q.faceTri = mesh_.faceSize(q.face) - 1 - q.faceTri;
            TrackState s;
            s.y = q.y;
            reflect(s);
            q.y = s.y;
            q.state = kInCell;
            p_.push_back(q);
        }
    }
}

void Cloud13::readModels(const io::Case& c) {
    const io::ParseOptions& po = c.parseOptions();
    const std::string cdir = c.constantDir() + "/Lagrangian/" + name_;
    const std::string sdir = c.dir() + "/system/Lagrangian/" + name_;
    // physicalProperties: the density ratio (incompressible carrier).
    if (!parcel_) {
        const std::string f = cdir + "/physicalProperties";
        static thread_local io::Dictionary d;
        d = io::readDictionary(f, po);
        io::notices().watch(d, f, {});
        rhoByRhoc_ = readWithUnits(d, "rhoByRhoc", f);
    }
    // LagrangianSchemes.
    {
        const std::string f = sdir + "/LagrangianSchemes";
        static thread_local io::Dictionary d;
        d = io::readDictionary(f, po);
        io::notices().watch(d, f, {});
        const std::string tracking = d.get<std::string>("tracking");
        if (tracking != "linear") refuse(f + ": tracking " + tracking + " is not supported yet (linear)");
        const io::Dictionary& ddt = d.subDict("ddtSchemes");
        for (const std::string& k : ddt.keys()) {
            const std::string s = ddt.get<std::string>(k);
            if (s != "Euler") refuse(f + ": ddtSchemes/" + k + " " + s + " is not supported yet (Euler)");
        }
        const io::Dictionary& sp = d.subDict("SpSchemes");
        for (const std::string& k : sp.keys()) {
            const std::string s = sp.get<std::string>(k);
            if (parcel_ && k == "Sp(D,Uc)") {
                // The carrier's drag source: explicit only (an implicit one
                // goes into the carrier matrix's diagonal).
                if (s != "explicit") refuse(f + ": SpSchemes/" + k + " " + s + " is not supported yet (explicit)");
                continue;
            }
            if (s != "implicit" && s != "none")
                refuse(f + ": SpSchemes/" + k + " " + s + " is not supported yet (implicit)");
        }
        const io::Dictionary& in = d.subDict("interpolationSchemes");
        for (const std::string& k : in.keys()) {
            const std::string s = in.get<std::string>(k);
            if (k == "Uc") {
                if (s != "cell" && s != "cellPoint")
                    refuse(f + ": interpolationSchemes/Uc " + s + " is not supported yet (cell, cellPoint)");
                UcCellPoint_ = s == "cellPoint";
            } else if (k == "default") {
                if (!in.found("Uc")) {
                    if (s != "cell" && s != "cellPoint")
                        refuse(f + ": interpolationSchemes/default " + s + " is not supported yet (cell, cellPoint)");
                    UcCellPoint_ = s == "cellPoint";
                }
            } else if (s != "cell") {
                refuse(f + ": interpolationSchemes/" + k + " " + s + " is not supported yet (cell)");
            }
        }
        if (d.found("averagingSchemes") && !d.subDict("averagingSchemes").empty())
            refuse(f + ": averagingSchemes are not supported yet");
        if (d.found("accumulationSchemes")) {
            const io::Dictionary& ac = d.subDict("accumulationSchemes");
            if (!parcel_ && !ac.empty()) refuse(f + ": accumulationSchemes are not supported yet");
            for (const std::string& k : ac.keys()) {
                const std::string s = ac.get<std::string>(k);
                if (s != "cellPoint")
                    refuse(f + ": accumulationSchemes/" + k + " " + s + " is not supported yet (cellPoint)");
            }
        }
    }
    // LagrangianSolution.
    {
        const std::string f = sdir + "/LagrangianSolution";
        static thread_local io::Dictionary d;
        d = io::readDictionary(f, po);
        io::notices().watch(d, f, {});
        maxTimeStepFraction_ = d.get<double>("maxTimeStepFraction");
        maxCellLengthScaleFraction_ = d.get<double>("maxCellLengthScaleFraction");
        nCorrectors_ = d.get<int>("nCorrectors");
        if (!parcel_ && d.found("outerCorrectors")) refuse(f + ": outerCorrectors (a cloud fvModel setting)");
        if (parcel_ && d.found("outerCorrectors") && d.get<bool>("outerCorrectors"))
            refuse(f + ": outerCorrectors on (the cloud solved in every PIMPLE iteration) is not supported yet");
        if (parcel_ && nCorrectors_ != 0) refuse(f + ": nCorrectors " + std::to_string(nCorrectors_) + " (0)");
    }
    // LagrangianModels.
    {
        const std::string f = cdir + "/LagrangianModels";
        static thread_local io::Dictionary d;
        d = io::readDictionary(f, po);
        io::notices().watch(d, f, {});
        for (const std::string& k : d.keys()) {
            if (!d.isDict(k)) continue;
            const io::Dictionary& m = d.subDict(k);
            const std::string type = m.get<std::string>("type");
            if (type == "patchInjection") {
                Injection in;
                in.name = k;
                in.patch = m.get<std::string>("patch");
                for (std::size_t pi = 0; pi < mesh_.patches.size(); ++pi)
                    if (mesh_.patches[pi].name == in.patch) in.patchIndex = static_cast<label>(pi);
                if (in.patchIndex < 0) throw std::runtime_error(f + "/" + k + ": patch " + in.patch + " not found");
                in.numberRate = std::shared_ptr<fv::Function1<scalar>>(fv::Function1<scalar>::New("numberRate", m));
                if (!in.numberRate->integrable())
                    refuse(f + "/" + k + "/numberRate: " + in.numberRate->type() + " (needs an integral)");
                // randomGenerator(name, stateDict, seed(modelName), global): no
                // stored state at the start of a run.
                const std::uint64_t seed = openfoamStringHash(k);
                in.global = Random13(seed);
                const std::uint64_t off = Random13::procOffset();
                Random13::procOffset() = 0;
                in.global = Random13(seed);
                Random13::procOffset() = off;
                in.local = Random13(seed);
                in.globalStart = in.global;
                in.localStart = in.local;
                // Cumulative areas of the patch faces and their triangles
                // (tetIndices(owner, face, tri + 1).faceTri().mag()).
                const Patch& p = mesh_.patches[static_cast<std::size_t>(in.patchIndex)];
                in.start = p.start;
                in.faceSumArea.assign(static_cast<std::size_t>(p.size), 0);
                in.faceTriSumArea.resize(static_cast<std::size_t>(p.size));
                for (label pf = 0; pf < p.size; ++pf) {
                    const label face = p.start + pf;
                    const label n = mesh_.faceSize(face);
                    auto& tri = in.faceTriSumArea[static_cast<std::size_t>(pf)];
                    tri.resize(static_cast<std::size_t>(n - 2));
                    scalar sum = 0;
                    for (label t = 0; t < n - 2; ++t) {
                        TrackState s;
                        s.cell = mesh_.owner[static_cast<std::size_t>(face)];
                        s.tetFace = face;
                        s.tetPt = t + 1;
                        label ti[3];
                        faceTriIs(view_, s.cell, face, t + 1, ti);
                        const Vec3& a = view_.points[ti[0]];
                        const Vec3& b = view_.points[ti[1]];
                        const Vec3& cc = view_.points[ti[2]];
                        const Vec3 ar = scalar(0.5) * crossOF(b - a, cc - a);
                        sum += std::sqrt(dotOF(ar, ar));
                        tri[static_cast<std::size_t>(t)] = sum;
                    }
                    in.faceSumArea[static_cast<std::size_t>(pf)] = sum;
                }
                for (std::size_t pf = 1; pf < in.faceSumArea.size(); ++pf) in.faceSumArea[pf] += in.faceSumArea[pf - 1];
                // The cumulative sum over the processors (maxEqOp gather of
                // each processor's total, -vGreat unset).
                {
                    const scalar mine = in.faceSumArea.empty() ? 0 : in.faceSumArea.back();
                    std::vector<scalar> per = parallel::active() ? parallel::allGatherv(std::vector<scalar>{mine})
                                                                 : std::vector<scalar>{mine};
                    for (std::size_t q = 1; q < per.size(); ++q) per[q] += per[q - 1];
                    in.procSumArea = per;
                }
                modelStates_.push_back({k, 1, injections_.size()});
                injections_.push_back(std::move(in));
            } else if (type == "SchillerNaumannDrag") {
                drag_ = true;
                modelOrder_.push_back(1);
                modelStates_.push_back({k, 0, 0});
            } else if (parcel_ && type == "gravity") {
                gravity_ = true;
                modelOrder_.push_back(0);
                modelStates_.push_back({k, 0, 0});
            } else if (parcel_ && type == "turbulentDispersion") {
                // randomGenerator("rndGen", stateDict, name, false): seeded by
                // the model's name (no stored state at the start of a run).
                turbDisp_ = true;
                turbDispName_ = k;
                Cmu75_ = std::pow(m.getOrDefault<double>("Cmu", 0.09), 0.75);
                maxDiscreteEddies_ = m.getOrDefault<int>("maxDiscreteEddies", 32);
                turbRnd_ = Random13(openfoamStringHash(k));
                turbRndStart_ = turbRnd_;
                modelOrder_.push_back(2);
                modelStates_.push_back({k, 2, 0});
            } else {
                refuse(f + "/" + k + ": Lagrangian model " + type + " is not supported yet (patchInjection, " +
                       (parcel_ ? "gravity, turbulentDispersion, " : "") + "SchillerNaumannDrag)");
            }
        }
    }
}

void Cloud13::readFields(const io::Case& c, const std::string& startTime) {
    if (turbDisp_ && !drag_)
        throw std::runtime_error("Lagrangian cloud " + name_ + ": turbulentDispersion needs a drag model");
    const io::ParseOptions& po = c.parseOptions();
    const std::string dir = c.dataDir() + "/" + startTime + "/Lagrangian/" + name_;
    bool restart = false;
    if (io::fileExists(dir + "/coordinates") || io::fileExists(dir + "/coordinates.gz")) {
        // (decomposePar writes empty topology files for a cloud without
        // particles: no restart.)
        const std::string t = io::readFileContents(dir + "/coordinates");
        std::size_t b = t.find("// * * *");
        b = b == std::string::npos ? 0 : t.find('\n', b);
        if (b != std::string::npos) b = t.find_first_not_of(" \t\r\n", b);
        const bool empty = b != std::string::npos && t.compare(b, 1, "0") == 0 &&
                           (b + 1 >= t.size() || !std::isdigit(static_cast<unsigned char>(t[b + 1])));
        restart = !empty;
    }
    // U: the patch conditions and the injected velocity.
    {
        const std::string f = dir + "/U";
        static thread_local io::Dictionary d;
        d = io::readDictionary(f, po);
        io::notices().watch(d, f,
                            {{"dimensions", io::UnreadLevel::silent}, {"internalField", io::UnreadLevel::silent}});
        const io::Dictionary& bf = d.subDict("boundaryField");
        patchU_.assign(mesh_.patches.size(), PatchVelocity{});
        for (std::size_t pi = 0; pi < mesh_.patches.size(); ++pi) {
            const Patch& p = mesh_.patches[pi];
            // exact name, then patch groups, then regex keys
            const io::Dictionary* e =
                pi < c.meshExtras().patches.size() ? io::findPatchEntry(bf, c.meshExtras().patches[pi]) : nullptr;
            if (!e) {
                if (p.type == "empty") continue;
                // (setConstraintTypes: processor patches take the processor
                // condition.)
                if (p.type == "processor") {
                    patchU_[pi].type = 3;
                    continue;
                }
                throw std::runtime_error(f + ": boundaryField: no condition for patch " + p.name);
            }
            const io::Dictionary& pd = *e;
            const std::string type = pd.get<std::string>("type");
            if (p.type == "empty" && type == "empty") continue;
            if (p.type == "processor" && type == "processor") {
                patchU_[pi].type = 3;
                continue;
            }
            patchEntries_["U"].resize(mesh_.patches.size());
            if (type == "reboundVelocity") {
                const scalar e = pd.get<double>("e"), mu = pd.get<double>("mu");
                patchEntries_["U"][pi] = [e, mu](int prec) {
                    return entryOf13(8, "type", "reboundVelocity") + entryOf13(8, "e", scalarOf13(e, prec)) +
                           entryOf13(8, "mu", scalarOf13(mu, prec));
                };
            } else {
                patchEntries_["U"][pi] = [type](int) { return entryOf13(8, "type", type); };
            }
            if (type == "escapeVelocity") {
                patchU_[pi].type = 0;
            } else if (type == "reboundVelocity") {
                patchU_[pi].type = 1;
                patchU_[pi].e = pd.get<double>("e");
                patchU_[pi].mu = pd.get<double>("mu");
            } else if (type == "stickVelocity") {
                patchU_[pi].type = 2;
            } else {
                refuse(f + ": boundaryField/" + p.name + ": " + type +
                       " is not supported yet (escapeVelocity, reboundVelocity, stickVelocity)");
            }
            if (p.type != "patch" && p.type != "wall")
                refuse(f + ": patch " + p.name + " of type " + p.type + " (patch and wall patches only)");
        }
        markConstraintTypesRead(bf);
        const io::Dictionary& src = d.subDict("sources");
        for (Injection& in : injections_) {
            const io::Entry* e = src.findEntry(in.name);
            if (!e || !e->isDict()) throw std::runtime_error(f + ": sources: no source for injection " + in.name);
            const std::string type = e->dict().get<std::string>("type");
            if (type == "carrier") {
                in.carrierU = true;
                if (e->dict().found("fieldc") && e->dict().get<std::string>("fieldc") != "U")
                    refuse(f + ": sources/" + in.name + "/fieldc " + e->dict().get<std::string>("fieldc"));
                in.sources["U"] = [](int) { return entryOf13(8, "type", "carrier"); };
            } else if (type == "uniformFixedValue" || type == "fixedValue") {
                in.carrierU = false;
                if (type == "fixedValue") {
                    in.U = e->dict().get<Vec3>("value");
                } else {
                    // A Function1: "uniformValue (u v w);" or, as OpenFOAM
                    // writes it, "uniformValue { type constant; value ...; }".
                    std::unique_ptr<fv::Function1<Vec3>> f1(fv::Function1<Vec3>::New("uniformValue", e->dict()));
                    if (f1->type() != "constant")
                        refuse(f + "/sources/" + in.name + ": uniformValue " + f1->type() +
                               " is not supported yet (constant)");
                    in.U = f1->value(0);
                }
                const Vec3 U = in.U;
                in.sources["U"] = [type, U](int prec) {
                    const std::string v =
                        "(" + scalarOf13(U.x, prec) + " " + scalarOf13(U.y, prec) + " " + scalarOf13(U.z, prec) + ")";
                    return entryOf13(8, "type", type) + (type == "fixedValue"
                                                             ? entryOf13(8, "value", v)
                                                             : constantFunction1Of13(8, "uniformValue", v));
                };
            } else {
                refuse(f + ": sources/" + in.name + ": " + type + " is not supported yet (carrier)");
            }
        }
    }
    // Parcel clouds: number (flowRateNumber) and rho (the injected value);
    // the size distribution is sampled for the number's exponent.
    int sampleQ = 0;
    auto calculatedPatches = [&](const io::Dictionary& d, const std::string& f) {
        const io::Dictionary& bf = d.subDict("boundaryField");
        for (std::size_t pi = 0; pi < mesh_.patches.size(); ++pi) {
            const Patch& p = mesh_.patches[pi];
            const io::Dictionary* e =
                pi < c.meshExtras().patches.size() ? io::findPatchEntry(bf, c.meshExtras().patches[pi]) : nullptr;
            if (!e) continue;
            const std::string type = e->get<std::string>("type");
            if (type != "calculated" && type != "empty" && !(type == "processor" && p.type == "processor"))
                refuse(f + ": boundaryField/" + p.name + ": " + type + " is not supported yet (calculated)");
        }
        markConstraintTypesRead(bf);
    };
    if (parcel_) {
        {
            const std::string f = dir + "/number";
            static thread_local io::Dictionary d;
            d = io::readDictionary(f, po);
            io::notices().watch(d, f,
                                {{"dimensions", io::UnreadLevel::silent}, {"internalField", io::UnreadLevel::silent}});
            calculatedPatches(d, f);
            const io::Dictionary& src = d.subDict("sources");
            for (Injection& in : injections_) {
                const io::Entry* e = src.findEntry(in.name);
                if (!e || !e->isDict()) throw std::runtime_error(f + ": sources: no source for injection " + in.name);
                const io::Dictionary& sd = e->dict();
                const std::string type = sd.get<std::string>("type");
                if (type != "flowRateNumber")
                    refuse(f + ": sources/" + in.name + ": " + type + " is not supported yet (flowRateNumber)");
                const std::string us = sd.get<std::string>("uniformSize");
                if (us == "number")
                    in.uniformSize = 0;
                else if (us == "surfaceArea")
                    in.uniformSize = 2;
                else if (us == "volume")
                    in.uniformSize = 3;
                else if (us == "mass")
                    in.uniformSize = 4;
                else
                    throw std::runtime_error(f + "/sources/" + in.name + ": uniformSize " + us +
                                             " (number, surfaceArea, volume, mass)");
                const bool vol = sd.found("volumetricFlowRate"), mass = sd.found("massFlowRate");
                if (vol == mass)
                    throw std::runtime_error(f + "/sources/" + in.name +
                                             ": one of volumetricFlowRate and massFlowRate expected");
                in.massFlowRate = mass;
                const std::string key = mass ? "massFlowRate" : "volumetricFlowRate";
                // "0.004 [kg/s]": the units are the SI ones.
                std::string v = io::toString(sd.lookupStream(key));
                if (const auto b = v.find('['); b != std::string::npos) {
                    const auto e2 = v.find(']', b);
                    // (decomposePar writes "[ kg / s]".)
                    std::string u = v.substr(b + 1, e2 - b - 1);
                    u.erase(std::remove_if(u.begin(), u.end(), [](char ch) { return ch == ' ' || ch == '\t'; }),
                            u.end());
                    if (u != (mass ? "kg/s" : "m^3/s"))
                        refuse(f + "/sources/" + in.name + "/" + key + ": the unit [" + u + "]");
                    v = v.substr(0, b) + v.substr(e2 + 1);
                }
                static thread_local io::Dictionary fd;
                fd = io::parseDictionary(key + " " + v + ";\n", f + "/sources/" + in.name);
                in.flowRate = std::shared_ptr<fv::Function1<scalar>>(fv::Function1<scalar>::New(key, fd));
                if (!in.flowRate->integrable())
                    refuse(f + "/sources/" + in.name + "/" + key + ": " + in.flowRate->type() + " (needs an integral)");
                sampleQ = in.uniformSize == 4 ? 3 : in.uniformSize;
                if (in.flowRate->type() != "constant")
                    refuse(f + "/sources/" + in.name + "/" + key + ": " + in.flowRate->type() +
                           " (written as OpenFOAM 13 writes it for constant only)");
                {
                    const scalar rate = in.flowRate->value(0);
                    in.sources["number"] = [us, key, rate](int prec) {
                        return entryOf13(8, "type", "flowRateNumber") + entryOf13(8, "uniformSize", us) +
                               constantFunction1Of13(8, key, scalarOf13(rate, prec));
                    };
                }
            }
        }
        {
            const std::string f = dir + "/rho";
            static thread_local io::Dictionary d;
            d = io::readDictionary(f, po);
            io::notices().watch(d, f,
                                {{"dimensions", io::UnreadLevel::silent}, {"internalField", io::UnreadLevel::silent}});
            calculatedPatches(d, f);
            const io::Dictionary& src = d.subDict("sources");
            for (Injection& in : injections_) {
                const io::Entry* e = src.findEntry(in.name);
                if (!e || !e->isDict()) throw std::runtime_error(f + ": sources: no source for injection " + in.name);
                const io::Dictionary& sd = e->dict();
                const std::string type = sd.get<std::string>("type");
                if (type == "fixedValue") {
                    in.rho = readWithUnits(sd, "value", f + "/sources/" + in.name);
                    const scalar r = in.rho;
                    in.sources["rho"] = [r](int prec) {
                        return entryOf13(8, "type", "fixedValue") + entryOf13(8, "value", scalarOf13(r, prec));
                    };
                } else if (type == "uniformFixedValue") {
                    std::unique_ptr<fv::Function1<scalar>> f1(fv::Function1<scalar>::New("uniformValue", sd));
                    if (f1->type() != "constant")
                        refuse(f + "/sources/" + in.name + ": uniformValue " + f1->type() +
                               " is not supported yet (constant)");
                    in.rho = f1->value(0);
                    const scalar r = in.rho;
                    in.sources["rho"] = [r](int prec) {
                        return entryOf13(8, "type", "uniformFixedValue") +
                               constantFunction1Of13(8, "uniformValue", scalarOf13(r, prec));
                    };
                } else {
                    refuse(f + ": sources/" + in.name + ": " + type +
                           " is not supported yet (fixedValue, uniformFixedValue)");
                }
            }
        }
    }
    // d: the injected size.
    {
        const std::string f = dir + "/d";
        static thread_local io::Dictionary d;
        d = io::readDictionary(f, po);
        io::notices().watch(d, f,
                            {{"dimensions", io::UnreadLevel::silent}, {"internalField", io::UnreadLevel::silent}});
        const io::Dictionary& bf = d.subDict("boundaryField");
        for (std::size_t pi = 0; pi < mesh_.patches.size(); ++pi) {
            const Patch& p = mesh_.patches[pi];
            const io::Dictionary* e =
                pi < c.meshExtras().patches.size() ? io::findPatchEntry(bf, c.meshExtras().patches[pi]) : nullptr;
            if (!e) continue;
            const std::string type = e->get<std::string>("type");
            if (type != "calculated" && type != "empty" && !(type == "processor" && p.type == "processor"))
                refuse(f + ": boundaryField/" + p.name + ": " + type + " is not supported yet (calculated)");
        }
        markConstraintTypesRead(bf);
        const io::Dictionary& src = d.subDict("sources");
        for (Injection& in : injections_) {
            const io::Entry* e = src.findEntry(in.name);
            if (!e || !e->isDict()) throw std::runtime_error(f + ": sources: no source for injection " + in.name);
            const io::Dictionary& sd = e->dict();
            const std::string type = sd.get<std::string>("type");
            if (type == "distribution" || (parcel_ && type == "distributionDiameter")) {
                const io::Dictionary& dd = sd.subDict("distribution");
                const std::string dt = dd.get<std::string>("type");
                const std::string where = f + "/sources/" + in.name + "/distribution";
                // distribution::New(dims, dict, sampleQ 0, seed("d:" + source)).
                in.dDistribution = true;
                in.dist.rnd = Random13(openfoamStringHash("d:" + in.name));
                // A stored generator state (written with the field, and by
                // decomposePar into every processor's file) continues as it is.
                if (dd.found("rndGen"))
                    in.dist.rnd.setState(static_cast<std::uint64_t>(dd.get<std::int64_t>("rndGen")));
                if (dt == "RosinRammler") {
                    if (readWithUnits(dd, "Q", where) != 0)
                        refuse(where + ": a RosinRammler size distribution with Q not 0");
                    in.dist.setRosinRammler(readWithUnits(dd, "min", where), readWithUnits(dd, "max", where),
                                            readWithUnits(dd, "d", where), readWithUnits(dd, "n", where));
                } else if (dt == "fixedValue") {
                    in.dist.type = Distribution13::fixedValue;
                    in.dist.value = readWithUnits(dd, "value", where);
                } else if (dt == "normal") {
                    // distributionDiameter: sampled for the parcel number's
                    // exponent (uniformSize volume: 3).
                    const int Q = static_cast<int>(readWithUnits(dd, "Q", where));
                    in.dist.setNormal(readWithUnits(dd, "min", where), readWithUnits(dd, "max", where),
                                      readWithUnits(dd, "mu", where), readWithUnits(dd, "sigma", where), sampleQ - Q,
                                      dd.getOrDefault<int>("level", 16));
                } else {
                    refuse(where + ": distribution " + dt + " is not supported yet (RosinRammler, fixedValue, normal)");
                }
                in.distStart = in.dist;
                // distribution::write: type, Q, the parameters (SI), the
                // state; unintegrable ones the level when not 16.
                std::vector<std::pair<std::string, scalar>> par;
                if (dt == "RosinRammler") {
                    par = {{"Q", 0},
                           {"min", readWithUnits(dd, "min", where)},
                           {"max", readWithUnits(dd, "max", where)},
                           {"d", readWithUnits(dd, "d", where)},
                           {"n", readWithUnits(dd, "n", where)}};
                } else if (dt == "fixedValue") {
                    par = {{"value", in.dist.value}};
                } else {
                    par = {{"Q", readWithUnits(dd, "Q", where)},
                           {"min", readWithUnits(dd, "min", where)},
                           {"max", readWithUnits(dd, "max", where)},
                           {"mu", readWithUnits(dd, "mu", where)},
                           {"sigma", readWithUnits(dd, "sigma", where)}};
                }
                const int level = dt == "normal" ? dd.getOrDefault<int>("level", 16) : 16;
                in.sources["d"] = [type, dt, par, level](int prec) {
                    std::string t = entryOf13(8, "type", type) + keywordOf13(8, "distribution") + "        {\n" +
                                    entryOf13(12, "type", dt);
                    for (const auto& [k, v] : par) t += entryOf13(12, k, scalarOf13(v, prec));
                    if (level != 16) t += entryOf13(12, "level", std::to_string(level));
                    // The generator's state, filled in when written.
                    t += entryOf13(12, "rndGen", "@rndGen@");
                    return t + "        }\n";
                };
            } else if (type == "uniformFixedValue" || type == "fixedValue") {
                in.dDistribution = false;
                in.d = readWithUnits(sd, type == "fixedValue" ? "value" : "uniformValue", f + "/sources/" + in.name);
                const scalar dv = in.d;
                in.sources["d"] = [type, dv](int prec) {
                    return entryOf13(8, "type", type) +
                           (type == "fixedValue" ? entryOf13(8, "value", scalarOf13(dv, prec))
                                                 : constantFunction1Of13(8, "uniformValue", scalarOf13(dv, prec)));
                };
            } else {
                refuse(f + ": sources/" + in.name + ": " + type + " is not supported yet (distribution, fixedValue)");
            }
        }
    }
    readModelStates(c, dir);
    if (restart) readParticles(dir);
}

// The models' stored states (stateModel::stateDict): uniform/<model>State,
// decomposed merged with processorUniform/<model>State. A missing entry
// keeps the generator seeded from the model's name.
void Cloud13::readModelStates(const io::Case& c, const std::string& dir) {
    const io::ParseOptions& po = c.parseOptions();
    for (const ModelState& m : modelStates_) {
        if (m.kind == 0) continue;
        std::vector<std::string> files = {dir + "/uniform/" + m.name + "State"};
        if (parallel::active()) files.push_back(dir + "/processorUniform/" + m.name + "State");
        for (const std::string& f : files) {
            if (!io::fileExists(f)) continue;
            static thread_local io::Dictionary d;
            d = io::readDictionary(f, po);
            io::notices().watch(d, f, {});
            auto state = [&](const std::string& k, Random13& r) {
                if (d.found(k)) r.setState(static_cast<std::uint64_t>(d.get<std::int64_t>(k)));
            };
            if (m.kind == 1) {
                Injection& in = injections_[m.injection];
                if (d.found("numberDeferred")) in.numberDeferred = d.get<double>("numberDeferred");
                state("globalRndGen", in.global);
                state("localRndGen", in.local);
                in.globalStart = in.global;
                in.localStart = in.local;
            } else if (m.kind == 2) {
                state("rndGen", turbRnd_);
                turbRndStart_ = turbRnd_;
            }
        }
    }
}

// A restart: the particles of the start time (LagrangianMesh: coordinates,
// cell, face, faceTri; the fields the cloud solves), in file order, each
// complete at the start of the step.
void Cloud13::readParticles(const std::string& dir) {
    auto read = [&](const std::string& obj, bool field, std::size_t n, std::size_t width) {
        const std::string f = dir + "/" + obj;
        if (!io::fileExists(f) && !io::fileExists(f + ".gz"))
            refuse(f + ": a restart needs the particles' " + obj);
        const std::string s = fileBody13(io::readFileContents(f));
        std::size_t i = 0;
        std::vector<Value13> items;
        if (field) {
            i = s.find("internalField");
            if (i == std::string::npos) throw std::runtime_error(f + ": no internalField");
            i += 13;
            while (i < s.size() && std::isspace(static_cast<unsigned char>(s[i]))) ++i;
            if (s.compare(i, 7, "uniform") == 0) {
                i += 7;
                items.assign(n, parseValue13(s, i, f));
            } else if (s.compare(i, 10, "nonuniform") == 0) {
                i = s.find_first_of(" \t\n", s.find("List<", i));
                items = parseValue13(s, i, f).items;
            } else {
                throw std::runtime_error(f + ": internalField uniform or nonuniform expected");
            }
        } else {
            items = parseValue13(s, i, f).items;
        }
        if (n != std::size_t(-1) && items.size() != n)
            throw std::runtime_error(f + ": " + std::to_string(items.size()) + " values for " + std::to_string(n) +
                                     " particles");
        std::vector<std::vector<double>> v(items.size());
        for (std::size_t k = 0; k < items.size(); ++k) {
            const Value13& it = items[k];
            if (width == 1 && !it.list) {
                v[k] = {it.x};
                continue;
            }
            if (!it.list || it.items.size() != width)
                throw std::runtime_error(f + ": value " + std::to_string(k) + " has the wrong size");
            for (const Value13& x : it.items) v[k].push_back(x.x);
        }
        return v;
    };
    const auto y = read("coordinates", false, std::size_t(-1), 4);
    const std::size_t n = y.size();
    const auto cell = read("cell", false, n, 1), face = read("face", false, n, 1), tri = read("faceTri", false, n, 1);
    const auto U = read("U", true, n, 3), d = read("d", true, n, 1);
    std::vector<std::vector<double>> age, number, rho, fT, tT, Ut;
    if (io::fileExists(dir + "/age") || io::fileExists(dir + "/age.gz")) age = read("age", true, n, 1);
    if (parcel_) {
        number = read("number", true, n, 1);
        rho = read("rho", true, n, 1);
        if (turbDisp_) {
            fT = read("fractionTurb", true, n, 1);
            tT = read("tTurb", true, n, 1);
            Ut = read("Uturb", true, n, 3);
        }
    }
    const label nc = static_cast<label>(geometry_.cellVolumes.size());
    p_.clear();
    p_.reserve(n);
    for (std::size_t k = 0; k < n; ++k) {
        Particle p;
        p.y = Bary{scalar(y[k][0]), scalar(y[k][1]), scalar(y[k][2]), scalar(y[k][3])};
        p.cell = static_cast<label>(cell[k][0]);
        p.face = static_cast<label>(face[k][0]);
        p.faceTri = static_cast<label>(tri[k][0]);
        if (p.cell < 0 || p.cell >= nc || p.face < 0 || p.face >= mesh_.nFaces())
            throw std::runtime_error(dir + ": particle " + std::to_string(k) + " is outside the mesh");
        p.U = Vec3{scalar(U[k][0]), scalar(U[k][1]), scalar(U[k][2])};
        p.d = d[k][0];
        if (!age.empty()) p.age = age[k][0];
        if (parcel_) {
            p.number = number[k][0];
            p.rho = rho[k][0];
            if (turbDisp_) {
                p.fractionTurb = fT[k][0];
                p.tTurb = tT[k][0];
                p.Uturb = Vec3{scalar(Ut[k][0]), scalar(Ut[k][1]), scalar(Ut[k][2])};
            }
        }
        p_.push_back(p);
    }
}

// CarrierField::interpolate: the cellPoint (or cell) values of the end and
// the start of the step at the particle, blended by its fraction.
Vec3 Cloud13::interpolateUc(const Particle& p) const {
    auto at = [&](const std::vector<Vec3>& cellValues, const std::vector<Vec3>& pointValues) {
        const Vec3 cv = cellValues[static_cast<std::size_t>(p.cell)];
        if (!UcCellPoint_) return cv;
        label tri[3];
        faceTriIs(view_, p.cell, p.face, p.faceTri, tri);
        Vec3 v = p.y.a * cv;
        const Vec3 b = p.y.b * pointValues[static_cast<std::size_t>(tri[0])];
        const Vec3 cc = p.y.c * pointValues[static_cast<std::size_t>(tri[1])];
        const Vec3 dd = p.y.d * pointValues[static_cast<std::size_t>(tri[2])];
        v = {v.x + b.x, v.y + b.y, v.z + b.z};
        v = {v.x + cc.x, v.y + cc.y, v.z + cc.z};
        v = {v.x + dd.x, v.y + dd.y, v.z + dd.z};
        return v;
    };
    const Vec3 u = at(Uh_, UP_);
    const Vec3 u0 = at(U0h_, U0P_);
    const Vec3 a = (1 - p.fraction) * u0;
    const Vec3 b = p.fraction * u;
    return {a.x + b.x, a.y + b.y, a.z + b.z};
}

// A carrier scalar with the cell scheme, blended from its old-time value
// (here the same) by the particle's fraction, as CarrierField::interpolate.
scalar Cloud13::cellValue(const std::vector<scalar>& v, const Particle& p) const {
    const scalar c = v[static_cast<std::size_t>(p.cell)];
    return (1 - p.fraction) * c + p.fraction * c;
}

// tracking::toFace with toStationaryTri (OpenFOAM 13): returns the fraction
// of the displacement not done when a face is hit, -1 when the track ended
// inside the cell.
scalar Cloud13::trackToFace(Particle& p, const Vec3& displacement, scalar fraction) const {
    scalar f = 1;
    int nBehind = 0;
    scalar behind = 0;
    while (nBehind < kMaxNTracksBehind) {
        TrackState s;
        s.y = p.y;
        s.cell = p.cell;
        s.tetFace = p.face;
        s.tetPt = p.faceTri;
        Vec3 A, B, C, D;
        tetGeometry(view_, s, A, B, C, D);
        const Vec3 ab = B - A, ac = C - A, ad = D - A, bc = C - B, bd = D - B;
        const scalar detA = dotOF(ab, crossOF(ac, ad));
        const Vec3 T0 = crossOF(bd, bc), T1 = crossOF(ac, ad), T2 = crossOF(ad, ab), T3 = crossOF(ab, ac);
        const Vec3 x1 = f * displacement;
        const scalar fr = f * fraction;
        const Bary y0 = p.y;
        Bary Tx1;
        Tx1.a = dotOF(x1, T0);
        Tx1.b = dotOF(x1, T1);
        Tx1.c = dotOF(x1, T2);
        Tx1.d = dotOF(x1, T3);
        int iH = -1;
        scalar muH = detA > kVSmall ? 1 / detA : kVGreat;
        for (int i = 0; i < 4; ++i) {
            if (Tx1[i] < -kVSmall && Tx1[i] < -std::abs(detA) * kSmall) {
                const scalar mu = -y0[i] / Tx1[i];
                if (0 <= mu && mu < muH) {
                    iH = i;
                    muH = mu;
                }
            }
        }
        if (iH == -1 && muH == kVGreat) {
            p.fraction += fr;
            return -1;
        }
        Bary yH;
        yH.a = y0.a + muH * Tx1.a;
        yH.b = y0.b + muH * Tx1.b;
        yH.c = y0.c + muH * Tx1.c;
        yH.d = y0.d + muH * Tx1.d;
        for (int i = 0; i < 4; ++i) yH.set(i, i == iH ? scalar(0) : std::max(scalar(0), yH[i]));
        if (iH == -1) {
            scalar sum = yH.a;
            sum += yH.b;
            sum += yH.c;
            sum += yH.d;
            yH.a /= sum;
            yH.b /= sum;
            yH.c /= sum;
            yH.d /= sum;
        }
        p.y = yH;
        p.fraction += fr * muH * detA;
        if (muH * detA < kSmall || nBehind > 0) {
            behind += (fr != 0 ? fr : 1) * muH * detA;
            if (behind > kRootSmall) {
                behind = 0;
                nBehind = 0;
            } else {
                ++nBehind;
            }
        }
        const scalar g = iH != -1 ? 1 - muH * detA : 0;
        f *= g;
        if (iH == -1) return -1;
        if (iH == 0) return f;
        // changeFaceTri: the next tet of the cell.
        s.y = p.y;
        if (!changeTet(view_, s, iH)) throw std::runtime_error("Lagrangian cloud " + name_ + ": tracking failed");
        p.y = s.y;
        p.face = s.tetFace;
        p.faceTri = s.tetPt;
    }
    p.fraction += f * fraction;
    return -1;
}

// kinematicParticle::calculate (drag) and cloudAge::calculate for the
// particles `sub` over their sub-step times.
void Cloud13::calculate(std::vector<label>& sub, double dt) {
    std::vector<Vec3> U0(sub.size());
    std::vector<scalar> deltaT(sub.size());
    for (std::size_t k = 0; k < sub.size(); ++k) {
        const Particle& p = p_[static_cast<std::size_t>(sub[k])];
        U0[k] = p.U;
        deltaT[k] = (p.fraction - p.fraction0) * dt;
    }
    for (int corr = 0; corr <= nCorrectors_; ++corr) {
        const bool final = corr == nCorrectors_;
        for (std::size_t k = 0; k < sub.size(); ++k) {
            Particle& p = p_[static_cast<std::size_t>(sub[k])];
            const scalar d3 = p.d * (p.d * p.d);
            const scalar v = kPi * d3 / 6;
            // allSu = Su deltaT + deltaTSu, allSp = Sp deltaT + deltaTSp.
            Vec3 Su{}, allSu;
            scalar Sp = 0;
            if (drag_) {
                const Vec3 Uc = interpolateUc(p);
                const Vec3 dU = Uc - p.U;
                const scalar Re = std::sqrt(dotOF(dU, dU)) * p.d / nu_;
                const scalar CdRe = (Re - 1000 < 0 ? scalar(1) : scalar(0)) * 24 * (1 + 0.15 * std::pow(Re, 0.687)) +
                                    (Re - 1000 >= 0 ? scalar(1) : scalar(0)) * 0.44 * Re;
                const scalar D = CdRe * (kPi / 8) * p.d * (nu_ / rhoByRhoc_);
                Su = -1 * (D * Uc);
                Sp = D;
            }
            const Vec3 vU0 = v * U0[k];
            allSu = {Su.x * deltaT[k] - vU0.x, Su.y * deltaT[k] - vU0.y, Su.z * deltaT[k] - vU0.z};
            const scalar allSp = Sp * deltaT[k] + v;
            p.U = {-(allSu.x / allSp), -(allSu.y / allSp), -(allSu.z / allSp)};
            if (final && age_) p.age = p.age + deltaT[k];
        }
    }
}

// parcel::calculate with the models' calculate before it (turbulent
// dispersion) for the particles `sub` over their sub-step times: the
// particles' momentum equations (gravity, drag, dispersion, in model order;
// Euler, implicit drag) and their carrier momentum sources, accumulated.
void Cloud13::calculateParcels(std::vector<label>& sub, double dt) {
    if (sub.empty()) {
        // (The accumulation's point synchronisation is collective.)
        if (shared_) accumulate(sub, {});
        return;
    }
    const std::size_t n = sub.size();
    std::vector<scalar> deltaT(n), D(n), m(n);
    std::vector<Vec3> U0(n), Uc(n), avgUturb(n, Vec3{});
    for (std::size_t k = 0; k < n; ++k) {
        const Particle& p = p_[static_cast<std::size_t>(sub[k])];
        U0[k] = p.U;
        deltaT[k] = (p.fraction - p.fraction0) * dt;
        Uc[k] = interpolateUc(p);
        const scalar rhoc = cellValue(rhoc_, p), muc = muc_[static_cast<std::size_t>(p.cell)];
        if (drag_) {
            // SchillerNaumannDrag for a coupledToFluid cloud: D = CdRe(Re)
            // pi/8 d muc, Re = |Uc - U| d/nuc, nuc = muc/rhoc.
            const Vec3 dU = Uc[k] - p.U;
            const scalar nuc = muc / rhoc;
            const scalar Re = std::sqrt(dotOF(dU, dU)) * p.d / nuc;
            const scalar CdRe = (Re - 1000 < 0 ? scalar(1) : scalar(0)) * 24 * (1 + 0.15 * std::pow(Re, 0.687)) +
                                (Re - 1000 >= 0 ? scalar(1) : scalar(0)) * 0.44 * Re;
            D[k] = CdRe * (kPi / 8) * p.d * muc;
        }
        m[k] = kPi * (p.d * (p.d * p.d)) / 6 * p.rho;
    }
    // turbulentDispersion::calculate: the eddies over the sub-step, one
    // generator pair per particle seeded from the model's generator.
    if (turbDisp_) {
        for (std::size_t k = 0; k < n; ++k) {
            Particle& p = p_[static_cast<std::size_t>(sub[k])];
            const scalar fractionTurb0 = p.fractionTurb;
            const Vec3 Uturb0 = p.Uturb;
            const scalar kc = cellValue(kc_, p), epsc = cellValue(epsc_, p);
            const Vec3 dU = p.U - Uc[k];
            const scalar magUrel = std::sqrt(dotOF(dU, dU));
            scalar tTurb = std::min(kc / std::max(epsc, kRootVSmall),
                                    Cmu75_ * kc * std::sqrt(kc) / std::max(epsc * magUrel, kRootVSmall));
            scalar magUturb = std::sqrt(2.0 / 3.0 * kc);
            if (p.state >= kOnPatch0 && patchIsWall_[static_cast<std::size_t>(p.state - kOnPatch0)]) {
                tTurb = kRootVSmall;
                magUturb = 0;
            }
            p.tTurb = tTurb;
            // sampleAB<label>(labelMin, labelMax) with 32-bit labels: labelMin
            // + the next output (the range wraps to -1).
            auto seed = [&]() {
                const std::int64_t l = std::int64_t(INT32_MIN) + static_cast<std::int64_t>(turbRnd_.sample());
                return static_cast<std::uint64_t>(l);
            };
            Random13 rnd(seed());
            Random13 stdNormal(seed());
            auto rndDir = [&]() {
                const scalar theta = rnd.scalar01() * (2 * kPi);
                const scalar z = 2 * rnd.scalar01() - 1;
                const scalar r = std::sqrt(1 - z * z);
                const scalar s = standardNormal13(stdNormal);
                return Vec3{s * (r * std::cos(theta)), s * (r * std::sin(theta)), s * z};
            };
            const scalar Dt = std::max(deltaT[k], kRootVSmall);
            scalar t = 0;
            Vec3& avg = avgUturb[k];
            if (fractionTurb0 < 1) {
                t += tTurb * (1 - fractionTurb0);
                const scalar w = std::min(t / Dt, scalar(1));
                avg = {avg.x + w * Uturb0.x, avg.y + w * Uturb0.y, avg.z + w * Uturb0.z};
            }
            const scalar nEddies = Dt / tTurb;
            if (nEddies < maxDiscreteEddies_) {
                while (t < Dt) {
                    const Vec3 dir = rndDir();
                    p.Uturb = {dir.x * magUturb, dir.y * magUturb, dir.z * magUturb};
                    const scalar w = (std::min(t + tTurb, Dt) - t) / Dt;
                    avg = {avg.x + w * p.Uturb.x, avg.y + w * p.Uturb.y, avg.z + w * p.Uturb.z};
                    t += tTurb;
                }
                p.fractionTurb = 1 - (t - Dt) / tTurb;
            } else {
                const Vec3 dir = rndDir();
                p.Uturb = {dir.x * magUturb, dir.y * magUturb, dir.z * magUturb};
                const scalar w = (Dt - t) / Dt * std::sqrt(nEddies / 3);
                const scalar sx = standardNormal13(stdNormal), sy = standardNormal13(stdNormal),
                             sz = standardNormal13(stdNormal);
                avg = {avg.x + (w * sx) * magUturb, avg.y + (w * sy) * magUturb, avg.z + (w * sz) * magUturb};
                p.fractionTurb = 1;
            }
        }
        // rndGen_.start(!final): final (nCorrectors 0).
        turbRndStart_ = turbRnd_;
    }
    // The particles' momentum equations and the carrier's sources.
    std::vector<Vec3> carrier(n);
    for (std::size_t k = 0; k < n; ++k) {
        Particle& p = p_[static_cast<std::size_t>(sub[k])];
        const scalar rhoc = cellValue(rhoc_, p);
        Vec3 Su{};
        scalar Sp = 0;
        for (int model : modelOrder_) {
            if (model == 0 && gravity_) {
                const scalar f = 1 - rhoc / p.rho;
                const Vec3 mg = m[k] * g_;
                Su = {Su.x + mg.x * f, Su.y + mg.y * f, Su.z + mg.z * f};
            } else if (model == 1) {
                const Vec3 DUc = D[k] * Uc[k];
                Su = {Su.x + DUc.x, Su.y + DUc.y, Su.z + DUc.z};
                Sp = 0 - D[k];
            } else if (model == 2 && turbDisp_) {
                const Vec3 Da = D[k] * avgUturb[k];
                Su = {Su.x + Da.x, Su.y + Da.y, Su.z + Da.z};
            }
        }
        // Ddt(deltaT, m, U) == source: Su and Sp change sign; deltaTSp m,
        // deltaTSu -m0 U0; U = -allSu/allSp.
        const Vec3 SuE = Vec3{} - Su;
        const scalar SpE = 0 - Sp;
        const Vec3 mU0 = m[k] * U0[k];
        const Vec3 allSu = {SuE.x * deltaT[k] - mU0.x, SuE.y * deltaT[k] - mU0.y, SuE.z * deltaT[k] - mU0.z};
        const scalar allSp = SpE * deltaT[k] + m[k];
        p.U = {-(allSu.x / allSp), -(allSu.y / allSp), -(allSu.z / allSp)};
        // The carrier: noDdt == sourceProxy(Uc): drag D Uc - D U (U solved),
        // dispersion D avgUturb; times number; allDiagonalSu = Su deltaT.
        Vec3 Sc{};
        for (int model : modelOrder_) {
            if (model == 1) {
                const Vec3 DUc = D[k] * Uc[k], DU = D[k] * p.U;
                Sc = {Sc.x + DUc.x, Sc.y + DUc.y, Sc.z + DUc.z};
                Sc = {Sc.x - DU.x, Sc.y - DU.y, Sc.z - DU.z};
            } else if (model == 2 && turbDisp_) {
                const Vec3 Da = D[k] * avgUturb[k];
                Sc = {Sc.x + Da.x, Sc.y + Da.y, Sc.z + Da.z};
            }
        }
        const Vec3 ScE = Vec3{} - Sc;
        carrier[k] = {(ScE.x * p.number) * deltaT[k], (ScE.y * p.number) * deltaT[k], (ScE.z * p.number) * deltaT[k]};
        if (age_) p.age = p.age + deltaT[k];
    }
    accumulate(sub, carrier);
}

// cellPointLagrangianAccumulator::accumulate: each particle's value goes to
// its cell by the barycentric weight of the cell centre and to the points
// of its tet's face triangle by theirs; the points' sums then go to the
// points' cells by the inverse-distance weights, points in the order first
// touched.
void Cloud13::accumulate(const std::vector<label>& sub, const std::vector<Vec3>& values) {
    for (std::size_t k = 0; k < sub.size(); ++k) {
        const Particle& p = p_[static_cast<std::size_t>(sub[k])];
        Vec3& c = carrierSu_[static_cast<std::size_t>(p.cell)];
        const Vec3 v = p.y.a * values[k];
        c = {c.x + v.x, c.y + v.y, c.z + v.z};
    }
    std::vector<label> points;
    std::vector<Vec3> pointValues;
    for (std::size_t k = 0; k < sub.size(); ++k) {
        const Particle& p = p_[static_cast<std::size_t>(sub[k])];
        label tri[3];
        faceTriIs(view_, p.cell, p.face, p.faceTri, tri);
        for (int j = 0; j < 3; ++j) {
            const auto pt = static_cast<std::size_t>(tri[j]);
            if (pointAccumulating_[pt] == -1) {
                pointAccumulating_[pt] = static_cast<label>(points.size());
                points.push_back(tri[j]);
                pointValues.push_back(Vec3{});
            }
            Vec3& pv = pointValues[static_cast<std::size_t>(pointAccumulating_[pt])];
            const Vec3 v = p.y[j + 1] * values[k];
            pv = {pv.x + v.x, pv.y + v.y, pv.z + v.z};
        }
    }
    if (shared_) {
        // cellPointLagrangianAddressor::sync + syncPointList plusEqOp: the
        // shared points any processor accumulated to, with the sums of all.
        const std::size_t np = static_cast<std::size_t>(mesh_.nPoints());
        std::vector<char> touched(np, 0);
        std::vector<double> sums(3 * np, 0.0);
        for (std::size_t a = 0; a < points.size(); ++a) {
            const auto pt = static_cast<std::size_t>(points[a]);
            if (!pointShared_[pt]) continue;
            touched[pt] = 1;
            sums[3 * pt] = pointValues[a].x;
            sums[3 * pt + 1] = pointValues[a].y;
            sums[3 * pt + 2] = pointValues[a].z;
        }
        shared_->orFlags(touched);
        shared_->sum(sums, 3);
        for (label pt : shared_->points()) {
            const auto u = static_cast<std::size_t>(pt);
            if (!touched[u]) continue;
            if (pointAccumulating_[u] == -1) {
                pointAccumulating_[u] = static_cast<label>(points.size());
                points.push_back(pt);
                pointValues.push_back(Vec3{});
            }
            pointValues[static_cast<std::size_t>(pointAccumulating_[u])] = {static_cast<scalar>(sums[3 * u]),
                                                                            static_cast<scalar>(sums[3 * u + 1]),
                                                                            static_cast<scalar>(sums[3 * u + 2])};
        }
    }
    for (std::size_t a = 0; a < points.size(); ++a) {
        const auto pt = static_cast<std::size_t>(points[a]);
        for (std::size_t j = 0; j < pointCells_[pt].size(); ++j) {
            Vec3& c = carrierSu_[static_cast<std::size_t>(pointCells_[pt][j])];
            const Vec3 v = pointCellWeights_[pt][j] * pointValues[a];
            c = {c.x + v.x, c.y + v.y, c.z + v.z};
        }
    }
    for (label pt : points) pointAccumulating_[static_cast<std::size_t>(pt)] = -1;
}

// LagrangianMesh::partitionBin: the complete particles of the previous
// partition stay first; the others are sorted by group, stably; removed
// particles are dropped.
std::vector<Cloud13::Values> Cloud13::values() const {
    std::vector<Values> v(p_.size());
    for (std::size_t i = 0; i < p_.size(); ++i) v[i] = {p_[i].U, p_[i].d, p_[i].age};
    return v;
}

// The particles [begin, end) (those whose group is patch, if group is
// given) to the patch observers.
void Cloud13::notify(label patch, std::size_t begin, std::size_t end, const std::vector<int>* group) const {
    if (observers_.empty()) return;
    std::vector<Values> v;
    for (std::size_t i = begin; i < end; ++i)
        if (!group || (*group)[i] == kOnPatch0 + patch) v.push_back({p_[i].U, p_[i].d, p_[i].age});
    // (Decomposed: every process calls the observers, which synchronise.)
    if (v.empty() && !parallel::active()) return;
    for (const PatchObserver& f : observers_) f(patch, v);
}

void Cloud13::partition() {
    std::stable_partition(p_.begin(), p_.end(), [](const Particle& p) { return p.state == kComplete; });
    std::stable_partition(std::find_if(p_.begin(), p_.end(), [](const Particle& p) { return p.state != kComplete; }),
                          p_.end(), [](const Particle& p) { return p.state == kInCell || p.state == kOnInternalFace; });
    // Patch groups in patch order, then the removed ones.
    auto it = std::find_if(p_.begin(), p_.end(), [](const Particle& p) {
        return p.state != kComplete && p.state != kInCell && p.state != kOnInternalFace;
    });
    std::stable_sort(it, p_.end(), [](const Particle& a, const Particle& b) {
        const int ga = a.state < 0 ? std::numeric_limits<int>::max() : a.state;
        const int gb = b.state < 0 ? std::numeric_limits<int>::max() : b.state;
        return ga < gb;
    });
    p_.erase(std::remove_if(p_.begin(), p_.end(), [](const Particle& p) { return p.state == kToBeRemoved; }), p_.end());
}

void Cloud13::inject(double t, double dt, long long timeIndex) {
    const double t1 = t, t0 = t1 - dt;
    for (Injection& in : injections_) {
        // restartableRandomGenerator::start(repeat).
        if (in.timeIndex == timeIndex) {
            in.local = in.localStart;
            in.global = in.globalStart;
        } else {
            in.localStart = in.local;
            in.globalStart = in.global;
        }
        in.timeIndex = timeIndex;
        const scalar number = in.numberRate->integrate(t0, t1) + in.numberDeferred;
        const label n = static_cast<label>(std::floor(number));
        in.numberDeferred = number - static_cast<scalar>(n);
        std::vector<scalar> fraction(static_cast<std::size_t>(std::max<label>(n, 0)));
        for (auto& f : fraction) f = in.global.scalar01();
        std::vector<scalar> area(fraction.size());
        const scalar total = in.procSumArea.back();
        for (auto& a : area) a = in.global.scalar01() * total;
        auto findVolume = [](const std::vector<scalar>& volumes, scalar& volume) {
            label i0 = -1, i1 = static_cast<label>(volumes.size()) - 1;
            while (i0 + 1 != i1) {
                const label i = (i0 + i1) / 2;
                (volume < volumes[static_cast<std::size_t>(i)] ? i1 : i0) = i;
            }
            if (i0 != -1) volume -= volumes[static_cast<std::size_t>(i0)];
            return i1;
        };
        const std::size_t first = p_.size();
        const label me = parallel::active() ? parallel::myRank() : 0;
        for (std::size_t k = 0; k < area.size(); ++k) {
            if (findVolume(in.procSumArea, area[k]) != me) continue;
            const label pf = findVolume(in.faceSumArea, area[k]);
            const label face = in.start + pf;
            const label tri = findVolume(in.faceTriSumArea[static_cast<std::size_t>(pf)], area[k]);
            scalar s = in.local.scalar01(), r = in.local.scalar01();
            if (s + r > 1) {
                s = 1 - s;
                r = 1 - r;
            }
            Particle p;
            p.y = Bary{0, 1 - s - r, s, r};
            p.cell = mesh_.owner[static_cast<std::size_t>(face)];
            p.face = face;
            p.faceTri = tri + 1;
            p.fraction = fraction[k];
            p.state = kInCell;
            p_.push_back(p);
        }
        // The field sources: the velocity (carrier) and the size.
        if (in.dDistribution) {
            if (in.distTimeIndex == timeIndex)
                in.dist = in.distStart;
            else
                in.distStart = in.dist;
            in.distTimeIndex = timeIndex;
        }
        for (std::size_t k = first; k < p_.size(); ++k) {
            Particle& p = p_[k];
            p.U = in.carrierU ? interpolateUc(p) : in.U;
            p.d = in.dDistribution ? in.dist.sample() : in.d;
            p.age = 0;
        }
        if (parcel_ && (first < p_.size() || parallel::active())) {
            // flowRateNumber: number = M/size/sum(m/size) (or the volume's),
            // size the parcels' uniform measure; the dispersion state starts
            // from fractionTurb vGreat, tTurb and Uturb NaN.
            const scalar flow = in.flowRate->integrate(t0, t1);
            std::vector<scalar> size(p_.size() - first), amount(p_.size() - first);
            scalar sum = 0;
            for (std::size_t k = first; k < p_.size(); ++k) {
                Particle& p = p_[k];
                p.rho = in.rho;
                const scalar v = kPi * (p.d * (p.d * p.d)) / 6;
                const scalar m = v * p.rho;
                scalar sz = 1;
                if (in.uniformSize == 2)
                    sz = kPi * (p.d * p.d);
                else if (in.uniformSize == 3)
                    sz = v;
                else if (in.uniformSize == 4)
                    sz = m;
                size[k - first] = sz;
                amount[k - first] = in.massFlowRate ? m : v;
                sum += amount[k - first] / sz;
            }
            // (sum of a Lagrangian field: gSum over the processors.)
            if (parallel::active()) sum = parallel::sum(sum);
            for (std::size_t k = first; k < p_.size(); ++k) {
                Particle& p = p_[k];
                p.number = flow / size[k - first] / sum;
                p.fractionTurb = kVGreat;
                p.tTurb = std::numeric_limits<scalar>::quiet_NaN();
                const scalar nan = std::numeric_limits<scalar>::quiet_NaN();
                p.Uturb = {nan, nan, nan};
            }
        }
        notify(in.patchIndex, first, p_.size());
    }
}

void Cloud13::solve(double t, double dt, long long timeIndex, const Array<Vec3>& U, const Array<Vec3>& UB,
                    const Array<Vec3>& U0, const Array<Vec3>& U0B) {
    if (parcel_) throw std::logic_error("Lagrangian cloud " + name_ + ": a parcel cloud is solved by its fvModel");
    U_ = &U;
    U0_ = &U0;
    Uh_ = U.toHost();
    U0h_ = U0.toHost();
    if (pointInterp_) {
        Array<Vec3> up, up0;
        pointInterp_->interpolate(U, UB, up);
        pointInterp_->interpolate(U0, U0B, up0);
        UP_ = up.toHost();
        U0P_ = up0.toHost();
    }
    solveSteps(t, dt, timeIndex);
}

void Cloud13::solveCoupled(double t, double dt, long long timeIndex, const Array<Vec3>& U, const Array<Vec3>& UB,
                           const Array<scalar>& rho, const Array<scalar>& mu, const Array<scalar>* k,
                           const Array<scalar>* epsilon) {
    if (!parcel_) throw std::logic_error("Lagrangian cloud " + name_ + ": not a parcel cloud");
    // fvModel correct at the first PIMPLE iteration: the carrier's old-time
    // values are its current ones.
    U_ = &U;
    U0_ = &U;
    Uh_ = U.toHost();
    U0h_ = Uh_;
    if (pointInterp_) {
        Array<Vec3> up;
        pointInterp_->interpolate(U, UB, up);
        UP_ = up.toHost();
        U0P_ = UP_;
    }
    rhoc_ = rho.toHost();
    muc_ = mu.toHost();
    if (turbDisp_) {
        if (!k || !epsilon)
            refuse("turbulentDispersion of cloud " + name_ + " without a carrier turbulence model with k and epsilon");
        kc_ = k->toHost();
        epsc_ = epsilon->toHost();
    }
    std::fill(carrierSu_.begin(), carrierSu_.end(), Vec3{});
    solveSteps(t, dt, timeIndex);
}

// Tracks the particles `sub` (cloud::track): to completion over the rest of
// the step, at most maxTimeStepFraction of it and maxCellLengthScaleFraction
// of the cell's length scale; the state is the end state or the face hit.
void Cloud13::trackSub(std::vector<label>& sub, double dt) {
    for (label i : sub) {
        Particle& p = p_[static_cast<std::size_t>(i)];
        int endState = kComplete;
        scalar deltaFraction = 1 - p.fraction;
        const Vec3 displacement = static_cast<scalar>(dt) * p.U;
        if (maxTimeStepFraction_ < 1 && deltaFraction > maxTimeStepFraction_) {
            endState = kInCell;
            deltaFraction = maxTimeStepFraction_;
        }
        if (maxCellLengthScaleFraction_ < kRootGreat) {
            const scalar maxD = maxCellLengthScaleFraction_ * cellLengthScale_[static_cast<std::size_t>(p.cell)] /
                                std::max(std::sqrt(dotOF(displacement, displacement)), kRootVSmall);
            if (deltaFraction > maxD) {
                endState = kInCell;
                deltaFraction = maxD;
            }
        }
        p.fraction0 = p.fraction;
        const scalar g = trackToFace(p, deltaFraction * displacement, deltaFraction);
        if (g < 0) {
            p.state = endState;
        } else if (p.face < mesh_.nInternalFaces()) {
            p.state = kOnInternalFace;
        } else {
            p.state = kOnPatch0 + mesh_.whichPatch(p.face);
        }
    }
}

void Cloud13::solveSteps(double t, double dt, long long timeIndex) {
    // All particles start the step at fraction 0; the models inject; the
    // stuck particles (the states kept from the last step) go back to their
    // patch groups, with their patch velocity (stickVelocity: the patch's,
    // zero on a static mesh).
    for (Particle& p : p_) p.fraction = 0;
    inject(t, dt, timeIndex);
    bool stored = false;
    for (Particle& p : p_) {
        if (p.stored >= kOnPatch0) {
            p.state = p.stored;
            stored = true;
        } else {
            p.state = kInCell;
        }
        p.stored = -2;
    }
    if (stored) {
        partition();
        for (Particle& p : p_)
            if (p.state >= kOnPatch0 && patchU_[static_cast<std::size_t>(p.state - kOnPatch0)].type == 2) p.U = Vec3{};
    }
    std::vector<label> sub;
    std::vector<int> group(p_.size());
    for (int iter = 0;; ++iter) {
        bool incomplete = false;
        for (const Particle& p : p_) incomplete = incomplete || p.state != kComplete;
        if (parallel::active()) incomplete = parallel::any(incomplete);
        if (!incomplete) break;
        if (iter > 100000) throw std::runtime_error("Lagrangian cloud " + name_ + ": particles do not complete");
        // The groups of the last partition.
        group.resize(p_.size());
        for (std::size_t i = 0; i < p_.size(); ++i) group[i] = p_[i].state;
        // Internal tracking and calculation.
        sub.clear();
        for (std::size_t i = 0; i < p_.size(); ++i)
            if (group[i] == kInCell || group[i] == kOnInternalFace) sub.push_back(static_cast<label>(i));
        trackSub(sub, dt);
        if (parcel_)
            calculateParcels(sub, dt);
        else
            calculate(sub, dt);
        // Boundary tracking and calculation (the particles in patch groups:
        // stuck ones), patch by patch; a particle completing keeps its patch
        // state for the next step, the others stay in the patch's group.
        std::vector<long long> patchCount(mesh_.patches.size(), 0);
        for (std::size_t i = 0; i < p_.size(); ++i)
            if (group[i] >= kOnPatch0) ++patchCount[static_cast<std::size_t>(group[i] - kOnPatch0)];
        if (parallel::active()) {
            std::vector<scalar> c(patchCount.size());
            for (std::size_t k = 0; k < c.size(); ++k) c[k] = static_cast<scalar>(patchCount[k]);
            if (!c.empty()) parallel::sum(c.data(), static_cast<int>(c.size()));
            for (std::size_t k = 0; k < c.size(); ++k) patchCount[k] = static_cast<long long>(c[k]);
        }
        for (label pi = 0; pi < static_cast<label>(mesh_.patches.size()); ++pi) {
            // (subMeshGlobalSizes: a patch's group is visited on every
            // processor when any has particles in it.)
            if (patchCount[static_cast<std::size_t>(pi)] <= 0) continue;
            sub.clear();
            for (std::size_t i = 0; i < p_.size(); ++i)
                if (group[i] == kOnPatch0 + pi) sub.push_back(static_cast<label>(i));
            trackSub(sub, dt);
            for (label i : sub) {
                Particle& p = p_[static_cast<std::size_t>(i)];
                if (p.state == kComplete)
                    p.stored = kOnPatch0 + pi;
                else
                    p.state = kOnPatch0 + pi;
            }
            if (parcel_)
                calculateParcels(sub, dt);
            else
                calculate(sub, dt);
        }
        partition();
        std::vector<int> crossed;
        if (!observers_.empty()) {
            crossed.resize(p_.size());
            for (std::size_t i = 0; i < p_.size(); ++i) crossed[i] = p_[i].state;
        }
        // Cross the faces: internal faces into the next cell; patch faces
        // by the velocity condition.
        for (Particle& p : p_) {
            if (p.state == kOnInternalFace) {
                const label own = mesh_.owner[static_cast<std::size_t>(p.face)];
                p.cell = p.cell == own ? mesh_.neighbour[static_cast<std::size_t>(p.face)] : own;
                TrackState s;
                s.y = p.y;
                reflect(s);
                p.y = s.y;
                p.state = kInCell;
            } else if (p.state >= kOnPatch0) {
                const PatchVelocity& pv = patchU_[static_cast<std::size_t>(p.state - kOnPatch0)];
                if (pv.type == 3) {
                    // processor: crossProcessors below
                } else if (pv.type == 0) {
                    p.state = kToBeRemoved;
                } else if (pv.type == 2) {
                    // stickVelocity: the patch velocity; the particle stays on
                    // the patch.
                    p.U = Vec3{};
                } else {
                    TrackState s;
                    s.y = p.y;
                    s.cell = p.cell;
                    s.tetFace = p.face;
                    s.tetPt = p.faceTri;
                    Vec3 A, B, C, D;
                    tetGeometry(view_, s, A, B, C, D);
                    const Vec3 a = scalar(0.5) * crossOF(C - B, D - B);
                    const scalar ma = std::sqrt(dotOF(a, a));
                    const Vec3 np = ma > 0 ? Vec3{a.x / ma, a.y / ma, a.z / ma} : Vec3{};
                    const Vec3 Ur = p.U;  // a stationary wall: Up = 0
                    const scalar UReln = dotOF(Ur, np);
                    const Vec3 nU = UReln * np;
                    const Vec3 URelt = Ur - nU;
                    const Vec3 en = (pv.e * UReln) * np;
                    const Vec3 tt = (1 - pv.mu) * URelt;
                    const Vec3 up = Vec3{} - en;
                    p.U = {up.x + tt.x, up.y + tt.y, up.z + tt.z};
                    p.state = kInCell;
                }
            }
        }
        if (!observers_.empty())
            for (label pi = 0; pi < static_cast<label>(mesh_.patches.size()); ++pi) notify(pi, 0, p_.size(), &crossed);
        crossProcessors();
        partition();
    }
}

void Cloud13::write(const std::string& timeDir, const std::string& timeName, double, int precision) const {
    const std::string dir = timeDir + "/Lagrangian/" + name_;
    std::filesystem::create_directories(dir);
    io::WriteOptions wo;
    wo.precision = precision;
    const std::string loc = timeName + "/Lagrangian/" + name_;
    const std::size_t n = p_.size();
    // HashPtrTable iteration (128 buckets, hash & 127; a bucket's latest
    // insertion first).
    std::vector<std::size_t> sourceOrder(injections_.size());
    for (std::size_t i = 0; i < sourceOrder.size(); ++i) sourceOrder[i] = i;
    std::stable_sort(sourceOrder.begin(), sourceOrder.end(), [&](std::size_t a, std::size_t b) {
        const std::uint32_t ha = openfoamStringHash(injections_[a].name) & 127u;
        const std::uint32_t hb = openfoamStringHash(injections_[b].name) & 127u;
        return ha != hb ? ha < hb : a > b;
    });
    // OpenFOAM's list output (UList operator<<): N{v} for more than one
    // equal value, N(a b ...) for fewer than 11, else one value per line.
    using Item = std::vector<double>;
    auto item = [&](const Item& v) {
        std::string t;
        if (v.size() == 1) {
            io::appendScalar(t, v[0], precision);
            return t;
        }
        t += "(";
        for (std::size_t k = 0; k < v.size(); ++k) {
            if (k) t += " ";
            io::appendScalar(t, v[k], precision);
        }
        return t + ")";
    };
    auto labelItem = [](label v) { return std::to_string(v); };
    auto list = [&](const std::vector<std::string>& items) {
        bool uniform = items.size() > 1;
        for (const std::string& it : items) uniform = uniform && it == items[0];
        if (uniform) return std::to_string(items.size()) + "{" + items[0] + "}";
        if (items.size() < 11) {
            std::string t = std::to_string(items.size()) + "(";
            for (std::size_t k = 0; k < items.size(); ++k) t += (k ? " " : "") + items[k];
            return t + ")";
        }
        std::string t = "\n" + std::to_string(items.size()) + "\n(";
        for (const std::string& it : items) t += "\n" + it;
        return t + "\n)\n";
    };
    auto ioField = [&](const std::string& cls, const std::string& obj, const std::vector<std::string>& items) {
        const std::string s = io::fileHeader(cls, loc, obj, wo) + list(items) + io::fileFooter();
        io::writeFileContents(dir + "/" + obj, s, false);
    };
    auto labels = [&](const std::string& obj, auto get) {
        std::vector<std::string> items;
        for (const Particle& p : p_) items.push_back(labelItem(get(p)));
        ioField("labelField", obj, items);
    };
    labels("cell", [](const Particle& p) { return p.cell; });
    labels("face", [](const Particle& p) { return p.face; });
    labels("faceTri", [](const Particle& p) { return p.faceTri; });
    {
        std::vector<std::string> items;
        for (const Particle& p : p_) items.push_back(item({p.y.a, p.y.b, p.y.c, p.y.d}));
        ioField("barycentricField", "coordinates", items);
    }
    // Field::writeEntry: uniform for equal values, else the list.
    auto field = [&](const std::string& obj, const std::string& dims, bool vector, auto get) {
        std::vector<std::string> items;
        for (const Particle& p : p_) {
            const Vec3 v = get(p);
            items.push_back(vector ? item({v.x, v.y, v.z}) : item({v.x}));
        }
        bool uniform = n > 0;
        for (const std::string& it : items) uniform = uniform && it == items[0];
        std::string s = io::fileHeader(vector ? "LagrangianVectorField" : "LagrangianScalarField", loc, obj, wo) +
                        "dimensions      " + dims + ";\n\ninternalField   ";
        s += uniform ? "uniform " + items[0]
                     : std::string("nonuniform List<") + (vector ? "vector" : "scalar") + "> " + list(items);
        // GeometricField operator<<: the boundary field over the mesh's
        // patches, then the sources (HashPtrTable order).
        s += ";\n\nboundaryField\n{\n";
        const auto pe = patchEntries_.find(obj);
        for (std::size_t pi = 0; pi < mesh_.patches.size(); ++pi) {
            const Patch& pt = mesh_.patches[pi];
            std::string body;
            if (pe != patchEntries_.end() && pi < pe->second.size() && pe->second[pi])
                body = pe->second[pi](precision);
            else
                body = entryOf13(8, "type", pt.type == "patch" || pt.type == "wall" ? "calculated" : pt.type);
            s += "    " + pt.name + "\n    {\n" + body + "    }\n";
        }
        s += "}\n";
        if (!injections_.empty()) {
            s += "\nsources\n{\n";
            for (const std::size_t i : sourceOrder) {
                const Injection& in = injections_[i];
                std::string body;
                if (const auto it = in.sources.find(obj); it != in.sources.end()) {
                    body = it->second(precision);
                    if (const auto r = body.find("@rndGen@"); r != std::string::npos)
                        body.replace(r, 8, std::to_string(in.dist.rnd.state()));
                } else {
                    // Sources the models give: cloudAge zero, the
                    // turbulent dispersion state max and NaN.
                    body = entryOf13(8, "type", obj == "age" ? "zero" : obj == "fractionTurb" ? "max" : "NaN");
                }
                s += "    " + in.name + "\n    {\n" + body + "    }\n";
            }
            s += "}\n";
        }
        s += io::fileFooter();
        io::writeFileContents(dir + "/" + obj, s, false);
    };
    field("U", "[0 1 -1 0 0 0 0]", true, [](const Particle& p) { return p.U; });
    field("d", "[0 1 0 0 0 0 0]", false, [](const Particle& p) { return Vec3{p.d, 0, 0}; });
    if (age_) field("age", "[0 0 1 0 0 0 0]", false, [](const Particle& p) { return Vec3{p.age, 0, 0}; });
    if (parcel_) {
        field("number", "[]", false, [](const Particle& p) { return Vec3{p.number, 0, 0}; });
        field("rho", "[1 -3 0 0 0 0 0]", false, [](const Particle& p) { return Vec3{p.rho, 0, 0}; });
        if (turbDisp_) {
            field("fractionTurb", "[]", false, [](const Particle& p) { return Vec3{p.fractionTurb, 0, 0}; });
            field("tTurb", "[0 0 1 0 0 0 0]", false, [](const Particle& p) { return Vec3{p.tTurb, 0, 0}; });
            field("Uturb", "[0 1 -1 0 0 0 0]", true, [](const Particle& p) { return p.Uturb; });
        }
    }
    // The models' state dictionaries: uniform/<model>State, and decomposed
    // the per-process part (the local generators) in
    // processorUniform/<model>State (OpenFOAM 13's stateModel).
    const bool par = parallel::active();
    const std::string udir = dir + "/uniform", pdir = dir + "/processorUniform";
    std::filesystem::create_directories(udir);
    if (par) std::filesystem::create_directories(pdir);
    for (const ModelState& m : modelStates_) {
        std::string global, local;
        if (m.kind == 1) {
            const Injection& in = injections_[m.injection];
            global = entryOf13(0, "numberDeferred", scalarOf13(in.numberDeferred, precision)) +
                     entryOf13(0, "globalRndGen", std::to_string(in.global.state()));
            local = entryOf13(0, "localRndGen", std::to_string(in.local.state()));
        } else if (m.kind == 2) {
            local = entryOf13(0, "rndGen", std::to_string(turbRnd_.state()));
        }
        const std::string name = m.name + "State";
        io::writeFileContents(udir + "/" + name,
                              io::fileHeader("dictionary", loc + "/uniform", name, wo) + global +
                                  (par ? std::string() : local) + io::fileFooter(),
                              false);
        if (par)
            io::writeFileContents(
                pdir + "/" + name,
                io::fileHeader("dictionary", loc + "/processorUniform", name, wo) + local + io::fileFooter(), false);
    }
}

}  // namespace vela::lagrangian
