// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela PDRsetFields`: OpenFOAM v1912's PDRsetFields. Reads obstacle
// dictionaries (system/PDRsetFieldsDict obsFileDir/obsFileNames), places
// each obstacle at its group locations (with the cumulative 1e-10 shift
// v1912 applies to every placed copy), trims it to the PDRblock bounds,
// writes the obstacles as VTK/Obstacles.vtp, adds negative and positive
// block-block and block-cylinder intersection blocks, accumulates the
// porosity / area blockage / drag / count arrays on the i-j-k grid of
// system/PDRblockMeshDict and writes the PDRFoam fields of the time
// directory, the blocked face and cell sets and system/PDRMeshDict.
//
// The arithmetic follows v1912 statement by statement (including its
// order-dependent scratch matrices, the stale cylinder face blockage of
// earlier obstacles, the edge-drag index asymmetries and the cuboid upper
// trim that shrinks by the overhang measured from the obstacle origin),
// because PDRFoam cases are compared against fields OpenFOAM produced.
#include "vela/utilities/pdr_set_fields.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../functionObjects/vtk_xml.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/utilities/pdr_block_mesh.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "PDRsetFields";
constexpr double kFloatSmall = 1.0e-10;  // PDRsetFields.H floatSMALL
constexpr double kVSmall = 1.0e-300;
constexpr double kGreat = 1.0e15;
constexpr double kPi = 3.14159265358979323846;
constexpr double kTwoPi = 2.0 * kPi;

constexpr double kDefaultK = 0.00015;
constexpr double kDefaultEps = 1e-5;
constexpr double kDefaultT = 300;
constexpr double kDefaultP = 100000;
constexpr double kDefaultSu = 0.5;
constexpr double kDefaultLobs = 0.1;
constexpr double kDefaultEp = 0.01;
constexpr double kMinAbForSize = 0.002;
constexpr double kMaxVbForSize = 0.9;
constexpr double kMinCountForSize = 0.05;

[[noreturn]] void fatal(const std::string& msg) { throw std::runtime_error(msg); }

bool equalV(double a, double b) { return std::abs(a - b) <= kVSmall; }

// ---------------------------------------------------------------------------
// Parameters (PDRsetFieldsDict).

struct Params {
    // v2412: the ground and outer patch names (patchNames { ground ..;
    // outer ..; }); v1912 writes seaGround and outer.
    std::string groundName = "seaGround", outerName = "outer";
    std::string obsDir;
    std::vector<std::string> obsFiles;
    std::string timeName = "0";
    std::string uPatchBc = "fixedValue;value uniform (0 0 0)";
    bool twoD = false, yCyclic = false, deluge = false, newFields = true, noIntersectN = true;
    bool blockedFacesWallFn = false, outerOrthog = false;
    int nFacesToBlockC = 6, nPairsToBlockC = 3, overlaps = 7;
    double gridPointTol = 0.02, cbR = 0.035, cbS = 0.08, cdR = 1.2, cdS = 2.0, congMaxBetav = 1.0;
    double minOverlapVol = 0, minOverlapArea = 0, minWidth = 0.001, emptyLobsFac = 1.0, outerCombFac = 1.0;
    double obsExpand = 0, defGratingSlatW = 0.005, blockedCellPoros = 0.05, blockedFacePar = 0.95;
    double maxCR = 1e30, blockageNoCT = 0.95;
};

// ---------------------------------------------------------------------------
// Small value types.

struct V3 {
    double v[3] = {0, 0, 0};
    double& operator[](int i) { return v[i]; }
    double operator[](int i) const { return v[i]; }
};
V3 mk(double a, double b, double c) {
    V3 r;
    r.v[0] = a;
    r.v[1] = b;
    r.v[2] = c;
    return r;
}

struct Sym {  // symmTensor xx xy xz yy yz zz
    double xx = 0, xy = 0, xz = 0, yy = 0, yz = 0, zz = 0;
};
struct Sym2 {  // symmTensor2D
    double xx = 0, xy = 0, yy = 0;
};
struct B3 {
    bool v[3] = {false, false, false};
    bool& operator[](int i) { return v[i]; }
    bool operator[](int i) const { return v[i]; }
};
struct L3 {
    label v[3] = {-1, -1, -1};
    label& operator[](int i) { return v[i]; }
    label operator[](int i) const { return v[i]; }
};
struct U3 {
    unsigned v[3] = {0, 0, 0};
};

template <class T>
struct Ijk {
    label n[3] = {0, 0, 0};
    std::vector<T> d;
    void resize(label a, label b, label c, const T& val = T()) {
        n[0] = a;
        n[1] = b;
        n[2] = c;
        d.assign(static_cast<std::size_t>(a * b * c), val);
    }
    T& operator()(label i, label j, label k) { return d[static_cast<std::size_t>(i + n[0] * (j + n[1] * k))]; }
    const T& operator()(label i, label j, label k) const {
        return d[static_cast<std::size_t>(i + n[0] * (j + n[1] * k))];
    }
    T& operator()(const L3& c) { return (*this)(c[0], c[1], c[2]); }
    const T& operator()(const L3& c) const { return (*this)(c[0], c[1], c[2]); }
};

template <class T>
struct Square {
    label n = 0;
    std::vector<T> d;
    void resize(label m) {
        n = m;
        d.assign(static_cast<std::size_t>(m * m), T());
    }
    void zero() { std::fill(d.begin(), d.end(), T()); }
    T& operator()(label i, label j) { return d[static_cast<std::size_t>(i * n + j)]; }
    const T& operator()(label i, label j) const { return d[static_cast<std::size_t>(i * n + j)]; }
};

// One direction of the PDRblock grid (PDRblock::location).
struct Axis {
    std::vector<double> p;
    label nPoints() const { return static_cast<label>(p.size()); }
    label nCells() const { return nPoints() - 1; }
    double operator[](label i) const { return p[static_cast<std::size_t>(i)]; }
    double first() const { return p.front(); }
    double last() const { return p.back(); }
    double width(label i) const { return (*this)[i + 1] - (*this)[i]; }
    double C(label i) const {
        if (i == -1) return first() - 0.5 * ((*this)[1] - first());
        if (i > 1 && i == nPoints() - 1) return last() + 0.5 * (last() - (*this)[nPoints() - 2]);
        if (i >= nPoints() - 1) return last() + 0.5 * (last() - (*this)[nPoints() - 2]);
        return 0.5 * ((*this)[i + 1] + (*this)[i]);
    }
    // Last index whose point is < v (-1 if none).
    label findLower(double v) const {
        return static_cast<label>(std::lower_bound(p.begin(), p.end(), v) - p.begin()) - 1;
    }
    label findCell(double v) const {
        if (p.empty()) return -1;
        if (equalV(v, first())) return 0;
        if (equalV(v, last())) return nCells() - 1;
        if (v < first() || v > last()) return -1;
        return findLower(v);
    }
    label findIndex(double v, double tol) const {
        if (p.empty()) return -1;
        if (std::abs(v - first()) <= tol) return 0;
        if (std::abs(v - last()) <= tol) return nPoints() - 1;
        if (v < first() || v > last()) return -1;
        double delta = kGreat;
        for (label i = 0; i < nPoints(); ++i) {
            const double diff = std::abs(v - (*this)[i]);
            if (diff <= tol) return i;
            if (delta < diff) break;
            delta = diff;
        }
        return -2;
    }
    double clip(double v) const {
        if (v < first()) return first();
        if (last() < v) return last();
        return v;
    }
};

struct Block {
    Axis g[3];
    double minEdge = 0;
    V3 bbMin, bbMax;
    label size(int c) const { return g[c].nCells(); }
    double V(label i, label j, label k) const { return g[0].width(i) * g[1].width(j) * g[2].width(k); }
    double width(label i, label j, label k) const { return std::cbrt(V(i, j, k)); }
};

// ---------------------------------------------------------------------------
// Obstacles (PDRobstacle).

enum ObsType {
    kNone = 0,
    kCuboid1 = 1,
    kCylinder = 2,
    kLouver = 5,
    kCuboid = 6,
    kWallBeam = 7,
    kGrating = 8,
    kRectPatch = 16,
    kDiagBeam = 22,
    kIgnore = 200
};

struct Obstacle {
    label groupId = 0;
    int typeId = 0;
    int orient = 0;
    double sortBias = 0;
    V3 pt, span;
    double wa = 0;  // also slat_width, blowoff_press
    double wb = 0;  // also blowoff_time
    double vbkge = 0, xbkge = 0, ybkge = 0, zbkge = 0;
    int blowoffType = 0;  // also inlet_dirn
    std::string identifier;

    double& dia() { return span[0]; }
    double& theta() { return span[1]; }
    double& len() { return span[2]; }
    double dia() const { return span[0]; }
    double theta() const { return span[1]; }
    double len() const { return span[2]; }
    bool isCylinder() const { return typeId == kCylinder || typeId == kDiagBeam; }
    double key() const { return pt[0] + sortBias; }
};

bool isBoxType(int t) {
    return t == kCuboid1 || t == kLouver || t == kCuboid || t == kWallBeam || t == kGrating || t == kRectPatch;
}

double obstacleVolume(const Obstacle& o) {
    switch (o.typeId) {
        case kCylinder:
            return 0.25 * kPi * (o.dia() * o.dia()) * o.len();
        case kDiagBeam:
            return o.wa * o.wb * o.len();
        case kCuboid1:
        case kLouver:
        case kCuboid:
        case kWallBeam:
        case kGrating:
            return o.span[0] * o.span[1] * o.span[2] * o.vbkge;
        default:
            return 0;
    }
}

void scaleObstacle(Obstacle& o, double f) {
    if (f <= 0) return;
    o.sortBias *= f;
    if (o.typeId == kCylinder) {
        for (int c = 0; c < 3; ++c) o.pt[c] *= f;
        o.dia() *= f;
        o.len() *= f;
    } else if (o.typeId == kDiagBeam) {
        for (int c = 0; c < 3; ++c) o.pt[c] *= f;
        o.len() *= f;
        o.wa *= f;
        o.wb *= f;
    } else if (isBoxType(o.typeId)) {
        for (int c = 0; c < 3; ++c) {
            o.pt[c] *= f;
            o.span[c] *= f;
        }
        if (o.typeId == kGrating) o.wa *= f;
    }
}

bool tooSmall(const Obstacle& o, double w) {
    if (w <= 0) return false;
    if (o.typeId == kCylinder) return 0.25 * o.dia() * std::sqrt(kPi) <= w;
    if (o.typeId == kDiagBeam)
        return (o.len() <= w && o.wa <= w) || (o.len() <= w && o.wb <= w) || (o.wa <= w && o.wb <= w);
    if (isBoxType(o.typeId)) {
        const V3& s = o.span;
        return (s[0] <= w && s[1] <= w) || (s[1] <= w && s[2] <= w) || (s[2] <= w && s[0] <= w);
    }
    return false;
}

enum Trim { kUnknown, kInside, kOutside, kMixed };

Trim trimObstacle(Obstacle& o, const V3& lo, const V3& hi) {
    if (!o.typeId) return kUnknown;
    Trim vt = kUnknown;
    if (o.typeId == kCylinder) {
        const double rad = 0.5 * o.dia();
        int e1 = 0, e2 = 1, e3 = 2;
        if (o.orient == 0) {
            e1 = 1;
            e2 = 2;
            e3 = 0;
        } else if (o.orient == 1) {
            e1 = 2;
            e2 = 0;
            e3 = 1;
        } else {
            o.orient = 2;
        }
        V3& pt = o.pt;
        if (pt[e1] + rad <= lo[e1] || pt[e2] + rad <= lo[e2] || pt[e3] + o.len() <= lo[e3] || pt[e1] - rad >= hi[e1] ||
            pt[e2] - rad >= hi[e2] || pt[e3] >= hi[e3])
            return kOutside;
        vt = kInside;
        if (pt[e3] < lo[e3]) {
            vt = kMixed;
            o.len() -= lo[e3] - pt[e3];
            pt[e3] = lo[e3];
        }
        if (pt[e3] + o.len() > hi[e3]) {
            vt = kMixed;
            o.len() = hi[e3] - pt[e3];
        }
        if (pt[e1] - rad < lo[e1] || pt[e1] + rad > hi[e1] || pt[e2] - rad < lo[e2] || pt[e2] + rad > hi[e2])
            vt = kMixed;
    } else if (o.typeId == kDiagBeam) {
        // never trimmed
    } else if (isBoxType(o.typeId)) {
        for (int c = 0; c < 3; ++c)
            if (o.pt[c] + o.span[c] < lo[c] || o.pt[c] > hi[c]) return kOutside;
        vt = kInside;
        for (int c = 0; c < 3; ++c) {
            if (o.pt[c] < lo[c]) {
                vt = kMixed;
                if (o.span[c] > 0) o.span[c] -= lo[c] - o.pt[c];
                o.pt[c] = lo[c];
            }
            if (o.pt[c] + o.span[c] > hi[c]) {
                vt = kMixed;
                o.span[c] -= hi[c] - o.pt[c];  // v1912: overhang measured from the origin
            }
        }
    }
    return vt;
}

// word::validate: drop characters a word may not hold.
std::string validWord(const std::string& s) {
    std::string out;
    for (char c : s) {
        if (std::isspace(static_cast<unsigned char>(c)) || c == '"' || c == '\'' || c == '/' || c == ';' || c == '{' ||
            c == '}')
            continue;
        out += c;
    }
    return out;
}

std::string fmtNum(double v, int precision) {
    std::ostringstream os;
    os.precision(precision);
    os << v;
    return os.str();
}

int directionOf(const io::Dictionary& d, const std::string& where) {
    const std::string w = d.get<std::string>("direction");
    if (w == "x") return 0;
    if (w == "y") return 1;
    if (w == "z") return 2;
    fatal(where + ": direction '" + w + "' is not one of x, y, z");
}

V3 getV3(const io::Dictionary& d, const std::string& key) {
    const std::vector<double> v = d.get<std::vector<double>>(key);
    if (v.size() != 3) fatal("entry '" + key + "' must be a vector (x y z)");
    return mk(v[0], v[1], v[2]);
}

double clip01(double v) { return std::min(std::max(v, 0.0), 1.0); }

void readPorosities(Obstacle& o, const io::Dictionary& d) {
    o.vbkge = 1 - clip01(d.getOrDefault<double>("porosity", 0.0));
    V3 b = mk(1, 1, 1);
    if (d.found("porosities")) {
        b = getV3(d, "porosities");
        for (int c = 0; c < 3; ++c) b[c] = 1 - clip01(b[c]);
    }
    o.xbkge = b[0];
    o.ybkge = b[1];
    o.zbkge = b[2];
}

// One "<type> { ... }" obstacle entry (PDRobstacle::read).
Obstacle readObstacle(const std::string& type, const io::Dictionary& d, int prec) {
    Obstacle o;
    if (d.found("name")) o.identifier = d.get<std::string>("name");
    auto setAll1 = [&] { o.xbkge = o.ybkge = o.zbkge = o.vbkge = 1; };
    if (type == "cyl" || type == "cylinder") {
        o.typeId = kCylinder;
        setAll1();
        o.pt = getV3(d, "point");
        o.len() = d.get<double>("length");
        o.dia() = d.get<double>("diameter");
        o.orient = directionOf(d, type);
        o.sortBias = o.orient == 0 ? o.len() : 0.5 * o.dia();
    } else if (type == "diag" || type == "diagbeam") {
        o.typeId = kDiagBeam;
        setAll1();
        o.pt = getV3(d, "point");
        o.len() = d.get<double>("length");
        o.dia() = 0;
        o.theta() = 0;
        o.orient = directionOf(d, type);
        double angle = d.get<double>("angle");
        while (angle > 180) angle -= 180;
        while (angle < 0) angle += 180;
        const std::vector<double> w = d.get<std::vector<double>>("width");
        if (w.size() != 2) fatal(type + ": width must be a pair (wa wb)");
        for (double x : w)
            if (x != std::floor(x))
                fatal(type + ": width " + fmtNum(x, prec) +
                      " is not a label (v1912 reads diagonal beam widths as a labelPair)");
        label wa = static_cast<label>(w[0]), wb = static_cast<label>(w[1]);
        if (angle > 89) {
            angle -= 90;
            std::swap(wa, wb);
        }
        o.theta() = angle * (kPi / 180.0);
        o.wa = wa;
        o.wb = wb;
        const double ct = std::cos(o.theta()), st = std::sin(o.theta());
        if (o.orient == 0)
            o.sortBias = o.len();
        else if (o.orient == 1)
            o.sortBias = 0.5 * (o.wa * st + o.wb * ct);
        else
            o.sortBias = 0.5 * (o.wa * ct + o.wb * st);
        if (angle < 1) {
            std::cout << "... changed diag-beam to box\n";
            if (o.orient == 0)
                o.span = mk(o.len(), o.wa, o.wb);
            else if (o.orient == 1)
                o.span = mk(o.wb, o.len(), o.wa);
            else
                o.span = mk(o.wa, o.wb, o.len());
            V3 adj = mk(-0.5 * o.span[0], -0.5 * o.span[1], -0.5 * o.span[2]);
            adj[o.orient] = 0;
            for (int c = 0; c < 3; ++c) o.pt[c] -= adj[c];
            o.typeId = kCuboid;
            o.sortBias = 0;
            setAll1();
            o.blowoffType = 0;
        }
    } else if (type == "box" || type == "wallbeam") {
        o.typeId = kCuboid;
        setAll1();
        o.pt = getV3(d, "point");
        o.span = getV3(d, "size");
        readPorosities(o, d);
        if (type == "wallbeam") {
            o.typeId = kWallBeam;
            setAll1();
        }
    } else if (type == "grating" || type == "grate") {
        o.typeId = kGrating;
        setAll1();
        o.pt = getV3(d, "point");
        o.span = getV3(d, "size");
        readPorosities(o, d);
        o.wa = d.getOrDefault<double>("slats", 0.0);
        if (equalV(o.span[0], 0))
            o.orient = 0;
        else if (equalV(o.span[1], 0))
            o.orient = 1;
        else
            o.orient = 2;
    } else if (type == "louver" || type == "louvre") {
        o.typeId = kLouver;
        setAll1();
        o.pt = getV3(d, "point");
        o.span = getV3(d, "size");
        readPorosities(o, d);
        const double press = d.get<double>("pressure");
        o.wa = press * 1e5;
        o.wb = d.getOrDefault<double>("time", 0.0);
        o.blowoffType = static_cast<int>(d.getOrDefault<label>("type", 2));
        if (o.blowoffType == 1) {
            std::cout << "Louver : blowoff-type 1 not yet implemented.\n";
            if (o.wb != 0) std::cout << "Louver : has blowoff time set, not set to blow off cell-by-cell\n";
        } else if ((o.blowoffType == 1 || o.blowoffType == 2) && press > 0) {
            if (press > 10)
                std::cout << "Blowoff pressure (" << fmtNum(press, prec) << ") too high for blowoff type "
                          << o.blowoffType << "\n";
        } else {
            std::cout << "Problem with blowoff parameters\n"
                      << "Pressure[bar] " << fmtNum(press, prec) << " Blowoff type " << o.blowoffType
                      << ", blowoff pressure " << fmtNum(o.wa, prec) << "\n";
        }
        if (o.blowoffType > 0 && validWord(o.identifier.substr(0, o.identifier.find_first_of(" \t\n\v\f\r"))).empty())
            io::refuse(kTool, "a louver without a 'name' (its blowoff patch would have an empty name)");
    } else if (type == "patch") {
        o.typeId = kRectPatch;
        const std::string w = validWord(o.identifier);
        if (w.empty()) fatal("RECT_PATCH without a patch name");
        if (w.size() != o.identifier.size())
            fatal("RECT_PATCH stripped invalid characters from patch name: " + o.identifier);
        setAll1();
        o.pt = getV3(d, "point");
        o.span = getV3(d, "size");
        const std::string dir = d.get<std::string>("direction");
        static const std::map<std::string, int> dirs = {{"-x", -1}, {"-y", -2}, {"-z", -3}, {"_x", -1},
                                                        {"_y", -2}, {"_z", -3}, {"+x", 1},  {"+y", 2},
                                                        {"+z", 3},  {"x", 1},   {"y", 2},   {"z", 3}};
        const auto it = dirs.find(dir);
        if (it == dirs.end()) fatal("patch: unknown direction '" + dir + "'");
        o.blowoffType = it->second;
    } else {
        fatal("Unknown obstacle type: " + type +
              "\nValid types:\n9(box cyl cylinder diag diagbeam grate grating louver louvre patch wallbeam)");
    }
    return o;
}

// "obstacles ( type { ... } ... );" as (type, dictionary) pairs.
std::vector<std::pair<std::string, io::Dictionary>> readObstacleList(const io::Dictionary& dict,
                                                                     const std::string& where) {
    const io::TokenList& toks = dict.lookupStream("obstacles");
    std::vector<std::pair<std::string, io::Dictionary>> out;
    std::size_t i = 0;
    if (i < toks.size() && toks[i].isLabel()) ++i;
    if (i >= toks.size() || !toks[i].isPunct('(')) fatal(where + ": obstacles must be a list");
    for (++i; i < toks.size() && !toks[i].isPunct(')');) {
        const std::string type = toks[i].toString();
        ++i;
        if (i >= toks.size() || !toks[i].isPunct('{')) fatal(where + ": obstacle " + type + ": expected '{'");
        std::string body;
        int depth = 0;
        for (; i < toks.size(); ++i) {
            if (toks[i].isPunct('{') && depth++ == 0) continue;
            if (toks[i].isPunct('}') && --depth == 0) break;
            body += toks[i].toString() + " ";
        }
        ++i;
        out.emplace_back(type, io::parseDictionary(body, where));
    }
    return out;
}

double readObstacleFiles(const Params& pars, const V3& lo, const V3& hi, std::vector<Obstacle>& blocks,
                         std::vector<Obstacle>& cylinders, int prec) {
    double totVolume = 0;
    label nOutside = 0, nProtruding = 0;
    double shift = pars.obsExpand;
    if (!pars.obsFiles.empty()) std::cout << "Reading obstacle files\n";
    label maxGroup = -1;
    for (const std::string& name : pars.obsFiles) {
        std::cout << "    file: " << name << "\n";
        const std::string path = (fs::path(pars.obsDir) / name).string();
        if (!io::fileExists(path)) fatal("cannot open obstacle file " + path);
        const io::Dictionary input = io::readDictionary(path);
        const double scaleFactor = input.getOrDefault<double>("scale", 0.0);
        const label verbose = input.getOrDefault<label>("verbose", 0);
        for (const io::Entry* e : input.entries()) {
            if (!e->isDict()) continue;
            const io::Dictionary& d = e->dict();
            if (!d.getOrDefault<bool>("enabled", true)) continue;
            label groupId = 0;
            if (d.readIfPresent("groupId", groupId))
                maxGroup = std::max(maxGroup, groupId);
            else
                groupId = ++maxGroup;
            std::vector<V3> pts;
            if (d.found("locations")) {
                const std::vector<Vec3> raw = d.get<std::vector<Vec3>>("locations");
                for (const Vec3& p : raw) pts.push_back(mk(p.x, p.y, p.z));
            }
            if (pts.empty()) pts.push_back(V3());
            std::vector<Obstacle> input1;
            for (const auto& [type, od] : readObstacleList(d, path + ":" + e->keyword()))
                input1.push_back(readObstacle(type, od, prec));
            label nCyl = 0;
            for (Obstacle& o : input1) {
                o.groupId = groupId;
                scaleObstacle(o, scaleFactor);
                if (o.isCylinder()) ++nCyl;
            }
            if (verbose) {
                std::cout << "Read " << input1.size() << " obstacles (" << nCyl << " cylinders) with " << pts.size()
                          << " locations\n";
                if (verbose > 1) io::refuse(kTool, "verbose > 1 in an obstacle file (prints obstacle lists)");
            }
            for (const Obstacle& scan : input1) {
                if (tooSmall(scan, pars.minWidth)) continue;
                for (const V3& origin : pts) {
                    shift += kFloatSmall;
                    const double shift2 = shift * 2.0;
                    Obstacle o = scan;
                    for (int c = 0; c < 3; ++c) o.pt[c] += origin[c];
                    if (scan.typeId == kCylinder) {
                        for (int c = 0; c < 3; ++c) o.pt[c] -= shift;
                        o.len() += shift2;
                        o.dia() -= kFloatSmall;
                        const Trim vt = trimObstacle(o, lo, hi);
                        if (vt == kOutside) {
                            ++nOutside;
                            continue;
                        }
                        if (vt == kMixed) ++nProtruding;
                        o.sortBias = o.orient == 0 ? o.len() : 0.5 * o.dia();
                        totVolume += obstacleVolume(o);
                        cylinders.push_back(o);
                    } else if (scan.typeId == kDiagBeam) {
                        for (int c = 0; c < 3; ++c) o.pt[c] -= shift;
                        o.len() += shift2;
                        o.wa += shift2;
                        o.wb += shift2;
                        totVolume += obstacleVolume(o);
                        cylinders.push_back(o);
                    } else if (isBoxType(scan.typeId)) {
                        if (o.typeId == kGrating && o.wa <= 0) o.wa = pars.defGratingSlatW;
                        for (int c = 0; c < 3; ++c) {
                            o.pt[c] -= shift;
                            o.span[c] += shift2;
                        }
                        const Trim vt = trimObstacle(o, lo, hi);
                        if (vt == kOutside) {
                            ++nOutside;
                            continue;
                        }
                        if (vt == kMixed) ++nProtruding;
                        totVolume += obstacleVolume(o);
                        blocks.push_back(o);
                    }
                }
            }
        }
        if (nOutside || nProtruding)
            std::cout << "Warning: " << nOutside << " obstacles outside domain, " << nProtruding
                      << " obstacles partly outside domain\n";
    }
    std::cout << "Number of obstacles: " << (blocks.size() + cylinders.size()) << " (" << cylinders.size()
              << " cylinders)\n";
    return totVolume;
}

// ---------------------------------------------------------------------------
// VTK surface of the obstacles (PDRobstacle::surface/generateVtk).

struct Surf {
    std::vector<V3> pts;
    std::vector<std::vector<std::int32_t>> faces;
};

const std::int32_t kBoxFaces[6][4] = {{0, 4, 7, 3}, {1, 2, 6, 5}, {0, 1, 5, 4},
                                      {3, 7, 6, 2}, {0, 3, 2, 1}, {4, 5, 6, 7}};

std::vector<V3> boxPoints(const V3& a, const V3& b) {
    return {mk(a[0], a[1], a[2]), mk(b[0], a[1], a[2]), mk(b[0], b[1], a[2]), mk(a[0], b[1], a[2]),
            mk(a[0], a[1], b[2]), mk(b[0], a[1], b[2]), mk(b[0], b[1], b[2]), mk(a[0], b[1], b[2])};
}

Surf obstacleSurface(const Obstacle& o) {
    Surf s;
    auto boxFaces = [&] {
        for (const auto& f : kBoxFaces) s.faces.emplace_back(f, f + 4);
    };
    if (o.typeId == kCuboid1 || o.typeId == kCuboid) {
        V3 hi;
        for (int c = 0; c < 3; ++c) hi[c] = o.pt[c] + o.span[c];
        s.pts = boxPoints(o.pt, hi);
        boxFaces();
    } else if (o.typeId == kDiagBeam) {
        V3 a, b;
        if (o.orient == 0) {
            a = mk(0, -0.5 * o.wa, -0.5 * o.wb);
            b = mk(o.len(), 0.5 * o.wa, 0.5 * o.wb);
        } else if (o.orient == 1) {
            a = mk(-0.5 * o.wb, 0, -0.5 * o.wa);
            b = mk(0.5 * o.wb, o.len(), 0.5 * o.wa);
        } else {
            a = mk(-0.5 * o.wa, -0.5 * o.wb, 0);
            b = mk(0.5 * o.wa, 0.5 * o.wb, o.len());
        }
        // quaternion(axis e_orient, theta).R(), then R & p + origin
        double R[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
        if (std::abs(o.theta()) >= kVSmall) {
            const double w = std::cos(0.5 * o.theta());
            double v[3] = {0, 0, 0};
            v[o.orient] = std::sin(0.5 * o.theta());
            const double w2 = w * w, x2 = v[0] * v[0], y2 = v[1] * v[1], z2 = v[2] * v[2];
            const double txy = 2 * v[0] * v[1], twz = 2 * w * v[2], txz = 2 * v[0] * v[2];
            const double twy = 2 * w * v[1], tyz = 2 * v[1] * v[2], twx = 2 * w * v[0];
            const double M[3][3] = {{w2 + x2 - y2 - z2, txy - twz, txz + twy},
                                    {txy + twz, w2 - x2 + y2 - z2, tyz - twx},
                                    {txz - twy, tyz + twx, w2 - x2 - y2 + z2}};
            std::memcpy(R, M, sizeof(R));
        }
        for (const V3& p : boxPoints(a, b)) {
            V3 q;
            for (int r = 0; r < 3; ++r) q[r] = R[r][0] * p[0] + R[r][1] * p[1] + R[r][2] * p[2] + o.pt[r];
            s.pts.push_back(q);
        }
        boxFaces();
    } else if (o.typeId == kCylinder) {
        constexpr int nDiv = 12;
        V3 org = o.pt;
        int e1 = 0, e2 = 1, e3 = 2;
        if (o.orient == 0) {
            e1 = 1;
            e2 = 2;
            e3 = 0;
        } else if (o.orient == 1) {
            e1 = 2;
            e2 = 0;
            e3 = 1;
        }
        s.pts.assign(2 * nDiv, org);
        org[e3] += o.len();
        for (int i = nDiv; i < 2 * nDiv; ++i) s.pts[static_cast<std::size_t>(i)] = org;
        const double radius = 0.5 * o.dia();
        for (int i = 0; i < nDiv; ++i) {
            const double angle = (i * kTwoPi) / nDiv;
            const double sn = radius * std::sin(angle), cs = radius * std::cos(angle);
            s.pts[static_cast<std::size_t>(i)][e1] += sn;
            s.pts[static_cast<std::size_t>(i)][e2] += cs;
            s.pts[static_cast<std::size_t>(nDiv + i)][e1] += sn;
            s.pts[static_cast<std::size_t>(nDiv + i)][e2] += cs;
        }
        for (int f = 0; f < nDiv; ++f) {
            const int a = f, d = (f + 1) % nDiv;
            s.faces.push_back({a, a + nDiv, d + nDiv, d});
        }
        std::vector<std::int32_t> f1(nDiv), f2(nDiv);
        f1[0] = 0;
        for (int i = 1; i < nDiv; ++i) f1[static_cast<std::size_t>(i)] = nDiv - i;
        for (int i = 0; i < nDiv; ++i) f2[static_cast<std::size_t>(i)] = nDiv + i;
        s.faces.push_back(f1);
        s.faces.push_back(f2);
    } else if (o.typeId == kRectPatch) {
        s.pts.assign(4, o.span);
        s.pts[0] = V3();
        const int dir = o.blowoffType;
        if (dir == -1 || dir == 1) {
            for (V3& p : s.pts) p[0] = 0;
            s.pts[1][2] = 0;
            s.pts[3][1] = 0;
        } else if (dir == -2 || dir == 2) {
            for (V3& p : s.pts) p[1] = 0;
            s.pts[1][0] = 0;
            s.pts[3][2] = 0;
        } else {
            for (V3& p : s.pts) p[2] = 0;
            s.pts[1][1] = 0;
            s.pts[3][0] = 0;
        }
        s.faces.push_back({0, 1, 2, 3});
    }
    return s;
}

void writeObstacleVtk(const fs::path& dir, const std::vector<Obstacle>& blocks,
                      const std::vector<Obstacle>& cylinders) {
    fs::create_directories(dir);
    const fs::path file = dir / "Obstacles.vtp";
    std::ostringstream os;
    os << "<?xml version='1.0'?>\n<!-- surface -->\n"
       << "<VTKFile type='PolyData' version='0.1' byte_order='LittleEndian' header_type='UInt64'>\n"
       << "  <PolyData>\n";
    std::int32_t pieceId = 0;
    auto add = [&](const std::vector<Obstacle>& list) {
        for (const Obstacle& o : list) {
            const Surf s = obstacleSurface(o);
            if (s.faces.empty()) continue;
            const std::size_t nf = s.faces.size();
            os << "    <Piece NumberOfPoints='" << s.pts.size() << "' NumberOfPolys='" << nf << "'>\n"
               << "      <Points>\n"
               << "        <DataArray type='Float32' Name='Points' NumberOfComponents='3' format='binary'>\n";
            std::vector<float> xyz;
            for (const V3& p : s.pts)
                for (int c = 0; c < 3; ++c) xyz.push_back(static_cast<float>(p[c]));
            functionObjects::vtkxml::writeData(os, xyz, false, 8);
            os << "        </DataArray>\n      </Points>\n      <Polys>\n";
            std::vector<std::int32_t> conn, offs;
            for (const auto& f : s.faces) {
                conn.insert(conn.end(), f.begin(), f.end());
                offs.push_back(static_cast<std::int32_t>(conn.size()));
            }
            // v1912 writes the connectivity byte count four times too large.
            {
                const std::uint64_t n = conn.size() * sizeof(std::int32_t);
                const std::uint64_t claimed = 4 * n;
                std::vector<unsigned char> bytes(sizeof(claimed) + n);
                std::memcpy(bytes.data(), &claimed, sizeof(claimed));
                std::memcpy(bytes.data() + sizeof(claimed), conn.data(), n);
                os << "        <DataArray type='Int32' Name='connectivity' format='binary'>\n"
                   << functionObjects::vtkxml::base64(bytes) << "\n        </DataArray>\n";
            }
            os << "        <DataArray type='Int32' Name='offsets' format='binary'>\n";
            functionObjects::vtkxml::writeData(os, offs, false, 8);
            os << "        </DataArray>\n      </Polys>\n      <CellData>\n";
            const std::pair<const char*, std::int32_t> data[3] = {
                {"group", static_cast<std::int32_t>(o.groupId)}, {"type", o.typeId}, {"obstacle", pieceId}};
            for (const auto& [name, val] : data) {
                os << "        <DataArray type='Int32' Name='" << name << "' format='binary'>\n";
                functionObjects::vtkxml::writeData(os, std::vector<std::int32_t>(nf, val), false, 8);
                os << "        </DataArray>\n";
            }
            os << "      </CellData>\n    </Piece>\n";
            ++pieceId;
        }
    };
    add(blocks);
    add(cylinders);
    os << "  </PolyData>\n</VTKFile>\n";
    // v1912's writer opens the file lazily: no pieces, empty file.
    std::ofstream(file, std::ios::binary) << (pieceId ? os.str() : std::string());
    std::cout << "Wrote " << pieceId << " obstacles (VTK) to " << '"' << (dir / "Obstacles").string() << '"' << "\n";
}

// ---------------------------------------------------------------------------
// One- and two-dimensional overlaps (PDRutils).

// Fraction of each cell of `g` covered by [xmin, xmax]; cmin/cmax first and
// last cells touched, cfmin/cfmax the cells whose centre-to-centre ("face")
// cells hold the ends.
void oneDOverlap(double xmin, double xmax, const Axis& g, std::vector<double>& olap, int& cmin, int& cmax, int& cfmin,
                 int& cfmax) {
    std::fill(olap.begin(), olap.end(), 0.0);
    if (static_cast<label>(olap.size()) < g.nPoints()) fatal("The overlap scratch array is too small");
    if (xmax <= g.first() || g.last() <= xmin) {
        cmin = 0;
        cmax = -1;
        cfmin = 1;
        cfmax = -2;
        return;
    }
    xmin = g.clip(xmin);
    xmax = g.clip(xmax);
    cmin = static_cast<int>(g.findCell(xmin));
    cmax = static_cast<int>(g.findCell(xmax));
    for (int i = cmin; i <= cmax; ++i) olap[static_cast<std::size_t>(i)] = 1.0;
    if (cmax == cmin) {
        olap[static_cast<std::size_t>(cmax)] = (xmax - xmin) / g.width(cmax);
    } else {
        if (g[cmin] < xmin) olap[static_cast<std::size_t>(cmin)] = (g[cmin + 1] - xmin) / g.width(cmin);
        if (xmax < g[cmax + 1]) olap[static_cast<std::size_t>(cmax)] = (xmax - g[cmax]) / g.width(cmax);
    }
    const int last = static_cast<int>(g.nCells()) - 1;
    cfmin = xmin < g.C(cmin) ? cmin : std::min(cmin + 1, last);
    cfmax = xmax < g.C(cmax) ? cmax : std::min(cmax + 1, last);
}

void twoDOverlap(const std::vector<double>& a, label amin, label amax, const std::vector<double>& b, label bmin,
                 label bmax, Square<double>& ab) {
    amin = std::max<label>(0, amin - 1);
    bmin = std::max<label>(0, bmin - 1);
    amax = std::min<label>(static_cast<label>(a.size()) - 1, amax + 1);
    bmax = std::min<label>(static_cast<label>(b.size()) - 1, bmax + 1);
    for (label i = amin; i <= amax; ++i)
        for (label j = bmin; j <= bmax; ++j) ab(i, j) = a[static_cast<std::size_t>(i)] * b[static_cast<std::size_t>(j)];
}

double sectorAngle(double dxa, double dya, double dxb, double dyb) {
    double angle = std::atan2(dyb, dxb) - std::atan2(dya, dxa);
    if (angle < -1.0E-10) angle += kTwoPi;
    return angle;
}

// Overlap of the circle (xc, yc, rad) with the rectangle [x1,x2]x[y1,y2] as
// a fraction of the rectangle (PDRutils::inters_cy).
double intersCircle(double xc, double yc, double rad, double x1, double x2, double y1, double y2, double& perim,
                    double& xProjEdge, double& yProjEdge, double& xOverlap, double& yOverlap) {
    double area = 0;
    double xi[6][2] = {}, yi[6][2] = {}, xa[6][2] = {}, ya[6][2] = {};
    double dx[6], dy[6];
    double xlo = kGreat, xhi = -kGreat, ylo = kGreat, yhi = -kGreat;
    const double dx1 = x1 - xc, dx2 = x2 - xc, dy1 = y1 - yc, dy2 = y2 - yc;
    const double dx1s = dx1 * dx1, dx2s = dx2 * dx2, dy1s = dy1 * dy1, dy2s = dy2 * dy2;
    const double r2 = rad * rad;
    dx[1] = dx1;
    dy[1] = dy1;
    dx[2] = dx1;
    dy[2] = dy2;
    dx[3] = dx2;
    dy[3] = dy2;
    dx[4] = dx2;
    dy[4] = dy1;
    dx[0] = dx2;
    dy[0] = dy1;
    dx[5] = dx1;
    dy[5] = dy1;
    xa[2][0] = xa[1][1] = -rad;
    ya[2][0] = ya[1][1] = 0.0;
    xa[3][0] = xa[2][1] = 0.0;
    ya[3][0] = ya[2][1] = rad;
    xa[4][0] = xa[3][1] = rad;
    ya[4][0] = ya[3][1] = 0.0;
    xa[1][0] = xa[4][1] = 0.0;
    ya[1][0] = ya[4][1] = -rad;
    int arc[6] = {};
    arc[1] = (dx1 < -rad && dy1 < -rad) ? 1 : 0;
    arc[2] = (dx1 < -rad && dy2 > rad) ? 1 : 0;
    arc[3] = (dx2 > rad && dy2 > rad) ? 1 : 0;
    arc[4] = (dx2 > rad && dy1 < -rad) ? 1 : 0;
    int vin[6];
    vin[1] = dx1s + dy1s <= r2;
    vin[2] = dx1s + dy2s <= r2;
    vin[3] = dx2s + dy2s <= r2;
    vin[4] = dx2s + dy1s <= r2;
    vin[0] = vin[4];
    vin[5] = vin[1];
    const int nIn = vin[1] + vin[2] + vin[3] + vin[4];
    int nInt[6] = {};
    double del;
    if (dx1s <= r2) {  // side x = x1
        del = std::sqrt(r2 - dx1s);
        if (-del <= dy2 && del >= dy1) {
            xi[1][0] = xi[1][1] = dx1;
            if (-del > dy1) {
                yi[1][0] = -del;
                nInt[1]++;
                if (dx1 > 0.0) {
                    xa[4][1] = dx1;
                    ya[4][1] = -del;
                    arc[4] = 1;
                } else {
                    xa[1][1] = dx1;
                    ya[1][1] = -del;
                    arc[1] = 1;
                }
            }
            if (del < dy2) {
                yi[1][nInt[1]] = del;
                nInt[1]++;
                if (dx1 > 0.0) {
                    xa[3][0] = dx1;
                    ya[3][0] = del;
                    arc[3] = 1;
                } else {
                    xa[2][0] = dx1;
                    ya[2][0] = del;
                    arc[2] = 1;
                }
            }
        }
    }
    if (dy2s <= r2) {  // side y = y2
        del = std::sqrt(r2 - dy2s);
        if (-del <= dx2 && del >= dx1) {
            yi[2][0] = yi[2][1] = dy2;
            if (-del > dx1) {
                xi[2][0] = -del;
                nInt[2]++;
                if (dy2 > 0.0) {
                    xa[2][1] = -del;
                    ya[2][1] = dy2;
                    arc[2] = 1;
                } else {
                    xa[1][1] = -del;
                    ya[1][1] = dy2;
                    arc[1] = 1;
                }
            }
            if (del < dx2) {
                xi[2][nInt[2]] = del;
                nInt[2]++;
                if (dy2 > 0.0) {
                    xa[3][0] = del;
                    ya[3][0] = dy2;
                    arc[3] = 1;
                } else {
                    xa[4][0] = del;
                    ya[4][0] = dy2;
                    arc[4] = 1;
                }
            }
        }
    }
    if (dx2s <= r2) {  // side x = x2
        del = std::sqrt(r2 - dx2s);
        if (-del <= dy2 && del >= dy1) {
            xi[3][0] = xi[3][1] = dx2;
            if (del < dy2) {
                yi[3][0] = del;
                nInt[3]++;
                if (dx2 > 0.0) {
                    xa[3][1] = dx2;
                    ya[3][1] = del;
                    arc[3] = 1;
                } else {
                    xa[2][1] = dx2;
                    ya[2][1] = del;
                    arc[2] = 1;
                }
            }
            if (-del > dy1) {
                yi[3][nInt[3]] = -del;
                nInt[3]++;
                if (dx2 > 0.0) {
                    xa[4][0] = dx2;
                    ya[4][0] = -del;
                    arc[4] = 1;
                } else {
                    xa[1][0] = dx2;
                    ya[1][0] = -del;
                    arc[1] = 1;
                }
            }
        }
    }
    if (dy1s <= r2) {  // side y = y1
        del = std::sqrt(r2 - dy1s);
        if (-del <= dx2 && del >= dx1) {
            yi[4][0] = yi[4][1] = dy1;
            if (del < dx2) {
                xi[4][0] = del;
                nInt[4]++;
                if (dy1 > 0.0) {
                    xa[3][1] = del;
                    ya[3][1] = dy1;
                    arc[3] = 1;
                } else {
                    xa[4][1] = del;
                    ya[4][1] = dy1;
                    arc[4] = 1;
                }
            }
            if (-del > dx1) {
                xi[4][nInt[4]] = -del;
                nInt[4]++;
                if (dy1 > 0.0) {
                    xa[2][0] = -del;
                    ya[2][0] = dy1;
                    arc[2] = 1;
                } else {
                    xa[1][0] = -del;
                    ya[1][0] = dy1;
                    arc[1] = 1;
                }
            }
        }
    }
    nInt[0] = nInt[4];
    nInt[5] = nInt[1];
    yi[0][0] = yi[0][1] = dy1;
    xi[0][0] = xi[4][0];
    xi[0][1] = xi[4][1];
    xi[5][0] = xi[5][1] = dx1;
    yi[5][0] = yi[1][0];
    yi[5][1] = yi[1][1];
    switch (nIn) {
        case 0: {
            area = r2 * kPi;
            perim = kTwoPi * rad;
            bool none = true;
            for (int n = 1; n < 5; ++n) {
                if (nInt[n] == 2) {
                    none = false;
                    const double angle = sectorAngle(xi[n][1], yi[n][1], xi[n][0], yi[n][0]);
                    area -= angle * r2 * 0.5;
                    perim -= angle * rad;
                    area += (-(yi[n][1] - yi[n][0]) * xi[n][0] + (xi[n][1] - xi[n][0]) * yi[n][0]) / 2.0;
                }
            }
            if (none && (dx1 > 0 || dx2 < 0 || dy1 > 0 || dy2 < 0)) {
                perim = xProjEdge = yProjEdge = 0.0;
                xOverlap = yOverlap = 0.0;
                return 0.0;
            }
            break;
        }
        case 1: {
            int n = 1;
            while (!vin[n]) n++;
            const double angle = sectorAngle(xi[n - 1][0], yi[n - 1][0], xi[n][0], yi[n][0]);
            area = angle * r2 * 0.5;
            perim = angle * rad;
            area -= (-(xi[n][0] - dx[n]) * dy[n] + (xi[n - 1][0] - dx[n]) * dy[n] + (yi[n][0] - dy[n]) * dx[n] -
                     (yi[n - 1][0] - dy[n]) * dx[n]) /
                    2.0;
            break;
        }
        case 2: {
            int n = 1;
            while (!(vin[n] && vin[n + 1])) n++;
            const double angle = sectorAngle(xi[n - 1][0], yi[n - 1][0], xi[n + 1][0], yi[n + 1][0]);
            area = angle * r2 * 0.5;
            perim = angle * rad;
            area += ((xi[n + 1][0] - dx[n + 1]) * dy[n + 1] - (xi[n - 1][0] - dx[n]) * dy[n] -
                     (yi[n + 1][0] - dy[n + 1]) * dx[n + 1] + (yi[n - 1][0] - dy[n]) * dx[n] +
                     (dx[n + 1] - dx[n]) * dy[n] - (dy[n + 1] - dy[n]) * dx[n]) /
                    2.0;
            if (n == 1)
                xlo = dx1;
            else if (n == 2)
                yhi = dy2;
            else if (n == 3)
                xhi = dx2;
            else if (n == 4)
                ylo = dy1;
            break;
        }
        case 3: {
            int n = 1;
            while (vin[n]) n++;
            const int o = (n + 2) % 4;
            const double angle = sectorAngle(xi[n][0], yi[n][0], xi[n - 1][0], yi[n - 1][0]);
            area = angle * r2 * 0.5;
            perim = angle * rad;
            area += (-(xi[n][0] - dx[n + 1]) * dy[n + 1] + (xi[n - 1][0] - dx[n - 1]) * dy[n - 1] +
                     (yi[n][0] - dy[n + 1]) * dx[n + 1] - (yi[n - 1][0] - dy[n - 1]) * dx[n - 1] +
                     (dx[o] - dx[n + 1]) * dy[o] - (dx[o] - dx[n - 1]) * dy[o] - (dy[o] - dy[n + 1]) * dx[o] +
                     (dy[o] - dy[n - 1]) * dx[o]) /
                    2.0;
            xlo = dx1;
            yhi = dy2;
            xhi = dx2;
            ylo = dy1;
            break;
        }
        default: {  // whole rectangle
            xOverlap = yOverlap = 1.0;
            perim = xProjEdge = yProjEdge = 0.0;
            return 1.0;
        }
    }
    if (area < 0.0) area = 0.0;
    area /= ((x2 - x1) * (y2 - y1));
    xProjEdge = (ya[1][1] - ya[1][0]) * arc[1] + (ya[2][1] - ya[2][0]) * arc[2] + (ya[3][0] - ya[3][1]) * arc[3] +
                (ya[4][0] - ya[4][1]) * arc[4];
    yProjEdge = (xa[1][0] - xa[1][1]) * arc[1] + (xa[2][1] - xa[2][0]) * arc[2] + (xa[3][1] - xa[3][0]) * arc[3] +
                (xa[4][0] - xa[4][1]) * arc[4];
    if (arc[1]) {
        xlo = std::min(xlo, xa[1][1]);
        xhi = std::max(xhi, xa[1][0]);
        ylo = std::min(ylo, ya[1][0]);
        yhi = std::max(yhi, ya[1][1]);
    }
    if (arc[2]) {
        xlo = std::min(xlo, xa[2][0]);
        xhi = std::max(xhi, xa[2][1]);
        ylo = std::min(ylo, ya[2][0]);
        yhi = std::max(yhi, ya[2][1]);
    }
    if (arc[3]) {
        xlo = std::min(xlo, xa[3][0]);
        xhi = std::max(xhi, xa[3][1]);
        ylo = std::min(ylo, ya[3][1]);
        yhi = std::max(yhi, ya[3][0]);
    }
    if (arc[4]) {
        xlo = std::min(xlo, xa[4][1]);
        xhi = std::max(xhi, xa[4][0]);
        ylo = std::min(ylo, ya[4][1]);
        yhi = std::max(yhi, ya[4][0]);
    }
    xOverlap = (xhi - xlo) / (x2 - x1);
    yOverlap = (yhi - ylo) / (y2 - y1);
    return area;
}

// Blockage of x-direction flow by the circle on the rectangle: the
// circle/rectangle intersection projected on y (PDRutils::l_blockage).
double lineBlockage(double xc, double yc, double rad, double x1, double x2, double y1, double y2, double& count,
                    double& drag, double& centre) {
    double xi = 0.0, lb, lb1, lb2, del;
    bool within = true;
    if (xc < x1)
        xi = x1;
    else if (xc > x2)
        xi = x2;
    if (xi == 0.0) {
        del = rad;
    } else {
        del = rad * rad - (xi - xc) * (xi - xc);
        del = del < 0.0 ? 0.0 : std::sqrt(del);
    }
    if (yc + del > y2) {
        lb2 = y2;
        within = false;
    } else {
        lb2 = yc + del;
    }
    if (yc - del < y1) {
        lb1 = y1;
        within = false;
    } else {
        lb1 = yc - del;
    }
    lb = (lb2 - lb1) / (y2 - y1);
    centre = (lb2 + lb1) * 0.5;
    if (lb < 0.0) lb = 0.0;
    if (within && lb > 0.0) {
        count = 1.0;
        if (xc - rad < x1) count -= 0.5;
        if (xc + rad > x2) count -= 0.5;
    } else {
        count = 0.0;
    }
    drag = lb * 1.2;
    if (lb > 0.99) {
        count = -1000.0;
        drag = 1000.0;
    }
    return lb;
}

// Overlap of the angled rectangle (diagonal beam) with the cell
// (PDRutils::inters_db).
double intersBeam(double xc, double yc, double theta, double wa, double wb, double x1, double x2, double y1, double y2,
                  double& count, Sym2& vdrag, double& perim, double& xLblk, double& yLblk, double& xCentre,
                  double& yCentre) {
    double xi[6][2] = {}, yi[6][2] = {};
    const double m = std::tan(theta), cth = std::cos(theta), sth = std::sin(theta);
    const double was = wa * sth * 0.5, wac = wa * cth * 0.5, wbs = wb * sth * 0.5, wbc = wb * cth * 0.5;
    const double waos = wa / sth * 0.5, waoc = wa / cth * 0.5, wbos = wb / sth * 0.5, wboc = wb / cth * 0.5;
    double xb[6], yb[6];
    const double dx1 = x1 - xc, dx2 = x2 - xc, dy1 = y1 - yc, dy2 = y2 - yc;
    count = 0;
    xb[1] = -wac - wbs;
    yb[1] = -was + wbc;
    xb[3] = wac + wbs;
    yb[3] = was - wbc;
    xb[2] = wac - wbs;
    yb[2] = was + wbc;
    xb[4] = -wac + wbs;
    yb[4] = -was - wbc;
    auto mn = [](double a, double b) { return std::min(a, b); };
    auto mx = [](double a, double b) { return std::max(a, b); };
    if (xb[1] < dx1) {
        yi[1][0] = mn(mx(mx(dx1 * m - wboc, -dx1 / m - waos), dy1), dy2);
        yi[1][1] = mn(mx(mn(dx1 * m + wboc, -dx1 / m + waos), dy1), dy2);
    } else {
        yi[1][1] = dy1;
        yi[1][0] = dy2;
        if (yb[1] > dy1 && yb[1] < dy2) count += 0.25;
    }
    if (xb[3] > dx2) {
        yi[3][1] = mn(mx(mx(dx2 * m - wboc, -dx2 / m - waos), dy1), dy2);
        yi[3][0] = mn(mx(mn(dx2 * m + wboc, -dx2 / m + waos), dy1), dy2);
    } else {
        yi[3][0] = dy1;
        yi[3][1] = dy2;
        if (yb[3] > dy1 && yb[3] < dy2) count += 0.25;
    }
    if (yb[2] > dy2) {
        xi[2][0] = mn(mx(mx(dy2 / m - wbos, -dy2 * m - waoc), dx1), dx2);
        xi[2][1] = mn(mx(mn(dy2 / m + wbos, -dy2 * m + waoc), dx1), dx2);
    } else {
        xi[2][0] = dx2;
        xi[2][1] = dx1;
        if (xb[2] > dx1 && xb[2] < dx2) count += 0.25;
    }
    if (yb[4] < dy1) {
        xi[4][1] = mn(mx(mx(dy1 / m - wbos, -dy1 * m - waoc), dx1), dx2);
        xi[4][0] = mn(mx(mn(dy1 / m + wbos, -dy1 * m + waoc), dx1), dx2);
    } else {
        xi[4][1] = dx2;
        xi[4][0] = dx1;
        if (xb[4] > dx1 && xb[4] < dx2) count += 0.25;
    }
    yi[0][0] = yi[0][1] = dy1;
    xi[0][0] = xi[4][0];
    xi[0][1] = xi[4][1];
    xi[5][0] = xi[5][1] = dx1;
    yi[5][0] = yi[1][0];
    yi[5][1] = yi[1][1];
    double xp1 = mn(xi[2][0], xi[4][1]);
    if (yb[1] > dy1 && yb[1] < dy2) xp1 = mn(xp1, xb[1]);
    xp1 = mx(xp1, dx1);
    double yp2 = mx(yi[1][1], yi[3][0]);
    if (xb[2] > dx1 && xb[2] < dx2) yp2 = mx(yp2, yb[2]);
    yp2 = mn(yp2, dy2);
    double xp2 = mx(xi[2][1], xi[4][0]);
    if (yb[3] > dy1 && yb[3] < dy2) xp2 = mx(xp2, xb[3]);
    xp2 = mn(xp2, dx2);
    double yp1 = mn(yi[1][0], yi[3][1]);
    if (xb[4] > dx1 && xb[4] < dx2) yp1 = mn(yp1, yb[4]);
    yp1 = mx(yp1, dy1);
    xLblk = (xp2 - xp1) / (x2 - x1);
    if (xLblk < 0.0) {
        xLblk = 0.0;
        count = 0.0;
    }
    yLblk = (yp2 - yp1) / (y2 - y1);
    if (yLblk < 0.0) {
        yLblk = 0.0;
        count = 0.0;
    }
    xCentre = xc + (xp2 + xp1) * 0.5;
    yCentre = yc + (yp2 + yp1) * 0.5;
    double lpa = 0, lpb = 0;
    perim = 0.0;
    double area = (xp2 - xp1) * (yp2 - yp1);
    auto corner = [&](double ddx, double ddy, double& lp) {
        if (ddx * ddy > 0.0) {
            area -= ddx * ddy * 0.5;
            const double len = std::hypot(ddx, ddy);
            lp += len * 0.5;
            perim += len;
        }
    };
    {
        double dyy = mx(0.0, mn(yb[1], yi[1][0]) - yp1);
        double dxx = mn(xb[4], xi[0][1]) - xp1;
        corner(dxx, dyy, lpa);
        dxx = mx(0.0, mn(xb[2], xi[2][0]) - xp1);
        dyy = yp2 - mx(yb[1], yi[1][1]);
        corner(dxx, dyy, lpb);
        dyy = mx(0.0, yp2 - mx(yb[3], yi[3][0]));
        dxx = xp2 - mx(xb[2], xi[2][1]);
        corner(dxx, dyy, lpa);
        dxx = mx(0.0, xp2 - mx(xb[4], xi[4][0]));
        dyy = mn(yb[3], yi[3][1]) - yp1;
        corner(dxx, dyy, lpb);
    }
    vdrag.xx = lpa * cth * cth + lpb * sth * sth;
    vdrag.xy = lpa * cth * sth - lpb * sth * cth;
    vdrag.yy = lpa * sth * sth + lpb * cth * cth;
    return area / ((x2 - x1) * (y2 - y1));
}

// Scratch matrices kept across obstacles, as v1912 keeps them (entries a
// call does not overwrite still hold an earlier obstacle's values).
struct Scratch {
    std::vector<double> overlap[3];
    Square<double> ab, perim, aL, bL, acL, bcL, count;
    Square<Sym2> drag;
};

// Proportion of each 2-D cell overlapped by the circle (dia > 0) or the
// angled rectangle (PDRutils::circle_overlap).
void circleOverlap(double ac, double bc, double dia, double theta, double wa, double wb, const Axis& ag, label amin,
                   label amax, const Axis& bg, label bmin, label bmax, Scratch& s) {
    double count = 0, aLblk = 0, bLblk = 0, perim = 0, dummy = 0;
    Sym2 vdrag;
    amin = std::max<label>(0, amin);
    bmin = std::max<label>(0, bmin);
    amax = std::min<label>(amax, ag.nCells() - 1);
    bmax = std::min<label>(bmax, bg.nCells() - 1);
    for (label ia = amin; ia <= amax; ++ia) {
        const double a1 = ag[ia], a2 = ag[ia + 1], af1 = ag.C(ia - 1), af2 = ag.C(ia);
        for (label ib = bmin; ib <= bmax; ++ib) {
            const double b1 = bg[ib], b2 = bg[ib + 1], bf1 = bg.C(ib - 1), bf2 = bg.C(ib);
            Sym2& cd = s.drag(ia, ib);
            if (dia > 0.0) {
                s.ab(ia, ib) = intersCircle(ac, bc, 0.5 * dia, a1, a2, b1, b2, perim, dummy, dummy, bLblk, aLblk);
                cd.xx = cd.yy = 4.0 * s.ab(ia, ib) * (a2 - a1) * (b2 - b1) / dia / kPi;
                cd.xy = 0;
                s.count(ia, ib) = perim / (kPi * dia);
                const double area = (a2 - a1) * (b2 - b1);
                const double rat = dia * dia / area - 1.5;
                if (rat > 0.0) {
                    const double da = ac - 0.5 * (a1 + a2), db = bc - 0.5 * (b1 + b2);
                    const double dc = std::hypot(da, db);
                    const double rat1 = std::min(std::max((dc / std::sqrt(area) - 0.3) * 1.4, 0.0), 1.0);
                    const double drg = std::hypot(cd.xx, cd.yy);
                    cd.xx = drg * (1.0 - rat1) + drg * da * da / dc / dc * rat1;
                    cd.yy = drg * (1.0 - rat1) + drg * db * db / dc / dc * rat1;
                    cd.xy = drg * da * db / dc / dc * rat1;
                }
            } else {
                s.ab(ia, ib) =
                    intersBeam(ac, bc, theta, wa, wb, a1, a2, b1, b2, count, cd, perim, aLblk, bLblk, dummy, dummy);
                s.count(ia, ib) = perim / (wa + wb) * 0.5;
            }
            s.acL(ia, ib) = aLblk;
            s.bcL(ia, ib) = bLblk;
            s.perim(ia, ib) = perim;
            if (dia > 0.0) {
                if (ac >= af1 && ac < af2)
                    s.aL(ia, ib) = lineBlockage(ac, bc, 0.5 * dia, af1, af2, b1, b2, count, dummy, dummy);
                intersCircle(ac, bc, 0.5 * dia, af1, af2, b1, b2, perim, count, dummy, dummy, dummy);
            } else {
                intersBeam(ac, bc, theta, wa, wb, af1, af2, b1, b2, count, vdrag, dummy, aLblk, bLblk, dummy, dummy);
                s.aL(ia, ib) = aLblk;
            }
            if (dia > 0.0) {
                if (bc >= bf1 && bc < bf2)
                    s.bL(ia, ib) = lineBlockage(bc, ac, 0.5 * dia, bf1, bf2, a1, a2, count, vdrag.yy, dummy);
                intersCircle(ac, bc, 0.5 * dia, a1, a2, bf1, bf2, perim, dummy, count, dummy, dummy);
            } else {
                intersBeam(ac, bc, theta, wa, wb, a1, a2, bf1, bf2, count, vdrag, dummy, aLblk, bLblk, dummy, dummy);
                s.bL(ia, ib) = bLblk;
            }
        }
    }
}

double comblk(double a, double b) { return a < 0 ? -a * b : a * b; }

bool hasMinSize(const V3& s, const Params& p) {
    return s[0] * s[1] * s[2] > p.minOverlapVol &&
           (s[0] * s[1] > p.minOverlapArea || s[1] * s[2] > p.minOverlapArea || s[2] * s[0] > p.minOverlapArea);
}

// Stable order of obstacles by pt.x + sortBias (sortedOrder).
std::vector<label> sortedOrder(const std::vector<Obstacle>& v, label begin, label end) {
    std::vector<label> idx(static_cast<std::size_t>(end - begin));
    for (label i = 0; i < end - begin; ++i) idx[static_cast<std::size_t>(i)] = i;
    std::stable_sort(idx.begin(), idx.end(), [&](label a, label b) {
        return v[static_cast<std::size_t>(begin + a)].key() < v[static_cast<std::size_t>(begin + b)].key();
    });
    return idx;
}

// Negative (or, for triple intersections, positive) blocks cancelling the
// double-counted overlap of each pair of blocks in [begin, end).
double blockOverlap(std::vector<Obstacle>& blocks, label begin, label end, double multiplier, const Params& pars) {
    const label n = end - begin;
    double tot = 0;
    if (n < 2) return 0;
    const std::vector<label> order = sortedOrder(blocks, begin, end);
    std::vector<Obstacle> add;
    for (label i1 = 0; i1 < n - 1; ++i1) {
        const Obstacle& b1 = blocks[static_cast<std::size_t>(begin + order[static_cast<std::size_t>(i1)])];
        V3 max1;
        for (int c = 0; c < 3; ++c) max1[c] = b1.pt[c] + b1.span[c];
        for (label i2 = i1 + 1; i2 < n; ++i2) {
            const Obstacle& b2 = blocks[static_cast<std::size_t>(begin + order[static_cast<std::size_t>(i2)])];
            V3 max2;
            for (int c = 0; c < 3; ++c) max2[c] = b2.pt[c] + b2.span[c];
            if (max1[0] <= b2.pt[0]) break;
            if (max1[1] <= b2.pt[1] || max1[2] <= b2.pt[2] || max2[1] <= b1.pt[1] || max2[2] <= b1.pt[2] ||
                b1.vbkge * b2.vbkge <= 0)
                continue;
            Obstacle o;
            for (int c = 0; c < 3; ++c) {
                o.pt[c] = std::max(b1.pt[c], b2.pt[c]);
                o.span[c] = std::min(max1[c], max2[c]) - o.pt[c];
            }
            o.vbkge = -comblk(b1.vbkge, b2.vbkge) * multiplier;
            o.xbkge = -comblk(b1.xbkge, b2.xbkge) * multiplier;
            o.ybkge = -comblk(b1.ybkge, b2.ybkge) * multiplier;
            o.zbkge = -comblk(b1.zbkge, b2.zbkge) * multiplier;
            o.typeId = 81 + static_cast<int>(15 * multiplier);
            if (hasMinSize(o.span, pars)) {
                tot -= obstacleVolume(o);
                add.push_back(o);
            }
        }
    }
    blocks.insert(blocks.end(), add.begin(), add.end());
    return tot;
}

// Negative blocks for the overlap of blocks in [begin, end) with cylinders
// and diagonal beams (block_cylinder_overlap).
double blockCylinderOverlap(std::vector<Obstacle>& blocks, label begin, label end, const std::vector<Obstacle>& cyls,
                            const Params& pars) {
    const label nBlock = end - begin, nCyl = static_cast<label>(cyls.size());
    double tot = 0;
    if (!nBlock || !nCyl) return 0;
    double area = 0, aL = 0, bL = 0, dummy = 0, aC = 0, bC = 0;
    Sym2 dum2;
    const std::vector<label> bOrder = sortedOrder(blocks, begin, end);
    const std::vector<label> cOrder = sortedOrder(cyls, 0, nCyl);
    std::vector<Obstacle> add;
    for (label i1 = 0; i1 < nBlock; ++i1) {
        const Obstacle& b1 = blocks[static_cast<std::size_t>(begin + bOrder[static_cast<std::size_t>(i1)])];
        V3 max1;
        for (int c = 0; c < 3; ++c) max1[c] = b1.pt[c] + b1.span[c];
        label i2 = 0;
        while (i2 < nCyl - 1 && cyls[static_cast<std::size_t>(cOrder[static_cast<std::size_t>(i2)])].key() < b1.key())
            ++i2;
        for (; i2 < nCyl; ++i2) {
            const Obstacle& c2 = cyls[static_cast<std::size_t>(cOrder[static_cast<std::size_t>(i2)])];
            Obstacle o;
            // Cross-section axes (a, b) and the axis c of the cylinder.
            int a, b, c;
            if (c2.orient == 2) {
                a = 0;
                b = 1;
                c = 2;
            } else if (c2.orient == 1) {
                a = 2;
                b = 0;
                c = 1;
            } else {
                a = 1;
                b = 2;
                c = 0;
            }
            if (b1.pt[c] > c2.pt[c] + c2.len() || c2.pt[c] > max1[c]) continue;
            if (c2.dia() == 0.0) {
                area = intersBeam(c2.pt[a], c2.pt[b], c2.theta(), c2.wa, c2.wb, b1.pt[a], max1[a], b1.pt[b], max1[b],
                                  dummy, dum2, dummy, aL, bL, aC, bC);
            } else {
                area = intersCircle(c2.pt[a], c2.pt[b], 0.5 * c2.dia(), b1.pt[a], max1[a], b1.pt[b], max1[b], dummy,
                                    dummy, dummy, dummy, dummy);
                bL = lineBlockage(c2.pt[a], c2.pt[b], 0.5 * c2.dia(), b1.pt[a], max1[a], b1.pt[b], max1[b], dummy,
                                  dummy, bC);
                aL = lineBlockage(c2.pt[b], c2.pt[a], 0.5 * c2.dia(), b1.pt[b], max1[b], b1.pt[a], max1[a], dummy,
                                  dummy, aC);
            }
            if (equalV(area, 0)) continue;
            const double ratio = std::sqrt(area / aL / bL);
            aL *= b1.span[a] * ratio;
            bL *= b1.span[b] * ratio;
            o.pt[a] = aC - 0.5 * aL;
            o.pt[b] = bC - 0.5 * bL;
            o.pt[c] = std::max(b1.pt[c], c2.pt[c]);
            o.span[a] = aL;
            o.span[b] = bL;
            o.span[c] = std::min(max1[c], c2.pt[c] + c2.len()) - o.pt[c];
            o.vbkge = o.xbkge = o.ybkge = o.zbkge = -1.0;
            o.typeId = kIgnore;
            if (hasMinSize(o.span, pars)) {
                tot -= obstacleVolume(o);
                add.push_back(o);
            }
        }
    }
    blocks.insert(blocks.end(), add.begin(), add.end());
    return tot;
}

// ---------------------------------------------------------------------------
// Blockage arrays (PDRarrays).

double& comp(Sym& t, int i, int j) {
    if (i > j) std::swap(i, j);
    if (i == 0) return j == 0 ? t.xx : j == 1 ? t.xy : t.xz;
    if (i == 1) return j == 1 ? t.yy : t.yz;
    return t.zz;
}

struct PatchDef {
    std::string name;
    label type = 0;
    double blowoffPress = 0, blowoffTime = 0;
};

struct Arrays {
    const Block* blk = nullptr;
    const Params* pars = nullptr;
    Ijk<double> vBlock, surf, obsSize, obsCount;
    Ijk<V3> areaBlockS, areaBlockR, faceBlock, alongBlock, betaiInv1, subCount, gratingCount, dragR;
    Ijk<B3> dirnBlock, holeInFace;
    Ijk<Sym> dragS;
    Ijk<L3> facePatch;
    Scratch s;

    void reset(const Block& b, const Params& p) {
        blk = &b;
        pars = &p;
        const label nx = b.size(0), ny = b.size(1), nz = b.size(2);
        const label maxDim = std::max({nx, ny, nz}) + 2;
        vBlock.resize(nx, ny, nz, 0.0);
        surf.resize(nx, ny, nz, 0.0);
        areaBlockS.resize(nx, ny, nz);
        areaBlockR.resize(nx, ny, nz);
        dirnBlock.resize(nx, ny, nz);
        faceBlock.resize(nx + 1, ny + 1, nz + 1);
        alongBlock.resize(nx, ny, nz);
        betaiInv1.resize(nx, ny, nz);
        obsCount.resize(nx, ny, nz, 0.0);
        subCount.resize(nx, ny, nz);
        gratingCount.resize(nx, ny, nz);
        dragS.resize(nx, ny, nz);
        dragR.resize(nx, ny, nz);
        obsSize.resize(nx, ny, nz, 0.0);
        for (auto& l : s.overlap) l.assign(static_cast<std::size_t>(maxDim), 0.0);
        for (Square<double>* m : {&s.ab, &s.perim, &s.aL, &s.bL, &s.acL, &s.bcL, &s.count}) m->resize(maxDim);
        s.drag.resize(maxDim);
        facePatch.resize(nx + 1, ny + 1, nz + 1);
        holeInFace.resize(nx + 1, ny + 1, nz + 1);
    }

    void addC(double& a, bool& blocked, double b, double f = 1.0) const {
        a += b * f;
        if (b > pars->blockageNoCT) blocked = true;
    }
    void addF(double& a, double b, bool isHole) const {
        if (a > 0.0)
            a = 1.0 - (1.0 - a) * (1.0 - b);
        else if (b < pars->blockedFacePar || isHole)
            a += b;
        else
            a = b;
    }

    void addCylinder(const Obstacle& obs);
    void addBlockage(const Obstacle& obs, std::vector<PatchDef>& patches, int volumeSign);
    void summary(int prec) const;
};

void Arrays::addCylinder(const Obstacle& obs) {
    if (equalV(obs.vbkge, 0)) return;
    const Params& P = *pars;
    double radA, radB;
    if (obs.typeId == kCylinder) {
        radA = radB = 0.5 * obs.dia();
    } else {
        radA = 0.5 * (obs.wa * std::cos(obs.theta()) + obs.wb * std::sin(obs.theta()));
        radB = 0.5 * (obs.wa * std::sin(obs.theta()) + obs.wb * std::cos(obs.theta()));
    }
    int a, b, c;  // cross-section axes and the cylinder axis
    if (obs.orient == 2) {
        a = 0;
        b = 1;
        c = 2;
    } else if (obs.orient == 0) {
        a = 1;
        b = 2;
        c = 0;
    } else if (obs.orient == 1) {
        a = 2;
        b = 0;
        c = 1;
    } else {
        std::cout << "Unexpected orientation " << obs.orient << "\n";
        return;
    }
    int cmin[3], cmax[3], cfmin[3], cfmax[3];
    oneDOverlap(obs.pt[a] - radA, obs.pt[a] + radA, blk->g[a], s.overlap[a], cmin[a], cmax[a], cfmin[a], cfmax[a]);
    oneDOverlap(obs.pt[b] - radB, obs.pt[b] + radB, blk->g[b], s.overlap[b], cmin[b], cmax[b], cfmin[b], cfmax[b]);
    oneDOverlap(obs.pt[c], obs.pt[c] + obs.len(), blk->g[c], s.overlap[c], cmin[c], cmax[c], cfmin[c], cfmax[c]);
    circleOverlap(obs.pt[a], obs.pt[b], obs.dia(), obs.theta(), obs.wa, obs.wb, blk->g[a], cmin[a], cfmax[a], blk->g[b],
                  cmin[b], cfmax[b], s);
    const Axis &ga = blk->g[a], &gb = blk->g[b], &gc = blk->g[c];
    const std::vector<double>& ovc = s.overlap[c];
    const bool zAxis = c == 2;
    // v1912: the z-aligned loop runs to the end-face cell cfmax, x/y-aligned
    // ones to cmax; the z one guards its end terms with two_d and uses cmin/cmax
    // for the end counts where x/y use cfmin/cfmax.
    const int cLast = zAxis ? cfmax[c] : cmax[c];
    label ijk[3];
    auto at = [&](label ia, label ib, label ic) {
        ijk[a] = ia;
        ijk[b] = ib;
        ijk[c] = ic;
        return L3{{ijk[0], ijk[1], ijk[2]}};
    };
    for (label ia = cmin[a]; ia <= cfmax[a]; ++ia) {
        for (label ib = cmin[b]; ib <= cfmax[b]; ++ib) {
            const double ab = s.ab(ia, ib);
            for (label ic = cmin[c]; ic <= cLast; ++ic) {
                const L3 x = at(ia, ib, ic);
                const double ov = ovc[static_cast<std::size_t>(ic)];
                const double volBlock = ab * ov;
                vBlock(x) += volBlock;
                surf(x) += s.perim(ia, ib) * ov * gc.width(ic);
                const bool endSurf =
                    zAxis ? (!P.twoD && (ic == cmin[c] || ic == cmax[c])) : (ic == cmin[c] || ic == cmax[c]);
                if (endSurf) {
                    const double f = cmin[c] == cmax[c] ? 2.0 : 1.0;
                    surf(x) += ab * ga.width(ia) * gb.width(ib) * f;
                }
                const double temp = s.count(ia, ib) * ov;
                obsCount(x) += temp;
                subCount(x)[c] += temp;
                if (zAxis) {
                    if (!P.twoD && (ic == cmin[c] || ic == cmax[c])) {
                        const double f = cmin[c] == cmax[c] ? 2.0 : 1.0;
                        subCount(x)[c] -= temp * f / 2.0;
                    }
                } else if (ic == cfmin[c] || ic == cfmax[c]) {
                    const double f = cfmin[c] == cfmax[c] ? 2.0 : 1.0;
                    subCount(x)[c] -= temp * f / 2.0;
                }
                const double blockA = s.acL(ia, ib) * ov, blockB = s.bcL(ia, ib) * ov;
                const Sym2& cd = s.drag(ia, ib);
                if (ab < P.blockedFacePar) {
                    if (obs.typeId == kCylinder) {
                        dragR(x)[a] += cd.xx * ov / ga.width(ia) / gb.width(ib);
                        dragR(x)[b] += cd.yy * ov / ga.width(ia) / gb.width(ib);
                        addC(areaBlockR(x)[a], dirnBlock(x)[a], blockA, 1.0);
                        addC(areaBlockR(x)[b], dirnBlock(x)[b], blockB, 1.0);
                    } else {
                        comp(dragS(x), a, a) += cd.xx * ov / ga.width(ia) / gb.width(ib);
                        comp(dragS(x), b, b) += cd.yy * ov / ga.width(ia) / gb.width(ib);
                        addC(areaBlockS(x)[a], dirnBlock(x)[a], blockA, 1.0);
                        addC(areaBlockS(x)[b], dirnBlock(x)[b], blockB, 1.0);
                    }
                }
                betaiInv1(x)[a] += volBlock / (1.0 - blockA + kFloatSmall);
                betaiInv1(x)[b] += volBlock / (1.0 - blockB + kFloatSmall);
                betaiInv1(x)[c] += volBlock / (1.0 - ab + kFloatSmall);
                comp(dragS(x), a, b) += cd.xy * ov / ga.width(ia) / gb.width(ib);
                addF(faceBlock(x)[a], s.aL(ia, ib) * ov, holeInFace(x)[a]);
                addF(faceBlock(x)[b], s.bL(ia, ib) * ov, holeInFace(x)[b]);
            }
            if (cmin[c] == cmax[c]) {
                const L3 x = at(ia, ib, cfmax[c]);
                addF(faceBlock(x)[c], ab, holeInFace(x)[c]);
            } else {
                const L3 x = at(ia, ib, cmin[c] + 1);
                addF(faceBlock(x)[c], ab, holeInFace(x)[c]);
                if (cmax[c] > cmin[c] + 1) {
                    const L3 y = at(ia, ib, cmax[c]);
                    addF(faceBlock(y)[c], ab, holeInFace(y)[c]);
                }
            }
            for (label ic = cmin[c] + 1; ic < cmax[c]; ++ic) alongBlock(at(ia, ib, ic))[c] += ab;
            const L3 lo = at(ia, ib, cmin[c]);
            const L3 hi = at(ia, ib, cmax[c]);
            comp(dragS(lo), c, c) += ab * ga.width(ia) * gb.width(ib) / 2.0;
            comp(dragS(hi), c, c) += ab * ga.width(ia) * gb.width(ib) / 2.0;
            addC(areaBlockS(lo)[c], dirnBlock(lo)[c], ab, 0.5);
            addC(areaBlockS(hi)[c], dirnBlock(hi)[c], ab, 0.5);
        }
    }
}

void Arrays::addBlockage(const Obstacle& obs, std::vector<PatchDef>& patches, int volumeSign) {
    if (equalV(obs.vbkge, 0) || (volumeSign < 0 && obs.vbkge >= 0) || (volumeSign > 0 && obs.vbkge < 0)) return;
    const Params& P = *pars;
    const Axis &xg = blk->g[0], &yg = blk->g[1], &zg = blk->g[2];
    const std::vector<double>&xo = s.overlap[0], &yo = s.overlap[1], &zo = s.overlap[2];
    label patchNum = 2;  // LAST_PREDEFINED
    int indir = 0;
    const bool isPatch = (obs.typeId == kLouver && obs.blowoffType > 0) || obs.typeId == kRectPatch;
    if (isPatch) {
        const std::string name = validWord(obs.identifier.substr(0, obs.identifier.find_first_of(" \t\n\v\f\r")));
        patchNum = -1;
        for (std::size_t i = 1; i < patches.size(); ++i)
            if (patches[i].name == name) {
                patchNum = static_cast<label>(i);
                break;
            }
        if (patchNum < 1) {
            patchNum = static_cast<label>(patches.size());
            patches.push_back(PatchDef{name});
        }
        PatchDef& p = patches[static_cast<std::size_t>(patchNum)];
        if (obs.typeId == kRectPatch) {
            indir = obs.blowoffType;
            p.type = 0;
        } else {
            p.type = obs.blowoffType;
            p.blowoffPress = obs.wa;
            p.blowoffTime = obs.wb;
            // (zero thickness: v1912 below 1e-5, v2412 below 0.01)
            const double thin = io::v2412Dialect() ? 0.01 : 1e-5;
            if (obs.span[0] < thin)
                indir = 1;
            else if (obs.span[1] < thin)
                indir = 2;
            else if (obs.span[2] < thin)
                indir = 3;
            else
                fatal("Blowoff panel should have zero thickness");
        }
    }
    int cxmin, cxmax, cfxmin, cfxmax, cymin, cymax, cfymin, cfymax, czmin, czmax, cfzmin, cfzmax;
    oneDOverlap(obs.pt[0], obs.pt[0] + obs.span[0], xg, s.overlap[0], cxmin, cxmax, cfxmin, cfxmax);
    oneDOverlap(obs.pt[1], obs.pt[1] + obs.span[1], yg, s.overlap[1], cymin, cymax, cfymin, cfymax);
    oneDOverlap(obs.pt[2], obs.pt[2] + obs.span[2], zg, s.overlap[2], czmin, czmax, cfzmin, cfzmax);
    if (cxmax < 0 || cymax < 0 || czmax < 0) return;  // v1912 indexes outside its arrays here
    twoDOverlap(xo, cxmin, cxmax, yo, cymin, cymax, s.ab);
    const double vbkge = obs.vbkge, xbkge = obs.xbkge, ybkge = obs.ybkge, zbkge = obs.zbkge;
    const double dfx = cxmin == cxmax ? 0.5 : 1.0, dfy = cymin == cymax ? 0.5 : 1.0, dfz = czmin == czmax ? 0.5 : 1.0;
    auto ov = [](const std::vector<double>& v, label i) { return v[static_cast<std::size_t>(i)]; };
    for (label ix = cxmin; ix <= cfxmax; ix++) {
        const double xov = ov(xo, ix);
        for (label iy = cymin; iy <= cfymax; iy++) {
            const double yov = ov(yo, iy);
            for (label iz = czmin; iz <= cfzmax; iz++) {
                const double zov = ov(zo, iz);
                if (isPatch &&
                    ((indir == -1 && ix == cfxmin) || (indir == 1 && ix == cfxmax) || (indir == -2 && iy == cfymin) ||
                     (indir == 2 && iy == cfymax) || (indir == -3 && iz == cfzmin) || (indir == 3 && iz == cfzmax))) {
                    if (indir == -1 || indir == 1) {
                        if (yov * zov > P.blockedFacePar) facePatch(ix, iy, iz)[0] = patchNum;
                    } else if (indir == -2 || indir == 2) {
                        if (zov * xov > P.blockedFacePar) facePatch(ix, iy, iz)[1] = patchNum;
                    } else if (indir == -3 || indir == 3) {
                        if (xov * yov > P.blockedFacePar) facePatch(ix, iy, iz)[2] = patchNum;
                    }
                }
                const double volBlock = s.ab(ix, iy) * zov * vbkge;
                vBlock(ix, iy, iz) += volBlock;
                const label idx[3] = {ix, iy, iz};
                const label lo[3] = {cxmin, cymin, czmin}, hi[3] = {cxmax, cymax, czmax};
                const double faceFrac[3] = {yov * zov * xbkge, zov * xov * ybkge, xov * yov * zbkge};
                for (int c = 0; c < 3; ++c) {
                    const label cf = c == 0 ? cfxmax : c == 1 ? cfymax : cfzmax;
                    if ((idx[c] > lo[c] && idx[c] <= hi[c]) || (lo[c] == hi[c] && idx[c] == cf)) {
                        const double temp = faceFrac[c];
                        if (volumeSign < 0) holeInFace(ix, iy, iz)[c] = true;
                        addF(faceBlock(ix, iy, iz)[c], temp, holeInFace(ix, iy, iz)[c]);
                        if (temp > P.blockedFacePar && !holeInFace(ix, iy, iz)[c] && !isPatch)
                            facePatch(ix, iy, iz)[c] = 2;  // WALL_PATCH
                    }
                }
                // Blockage running right through the cell goes to along_block.
                const double bk[3] = {xbkge, ybkge, zbkge};
                for (int c = 0; c < 3; ++c) {
                    const double area = faceFrac[c];
                    if (idx[c] < lo[c] || idx[c] > hi[c]) {
                    } else if (idx[c] > lo[c] && idx[c] < hi[c] && bk[c] >= 1.0) {
                        alongBlock(ix, iy, iz)[c] += area;
                        betaiInv1(ix, iy, iz)[c] += volBlock / (1.0 - area + kFloatSmall);
                    } else if (idx[c] == lo[c] || idx[c] == hi[c]) {
                        const double f = lo[c] == hi[c] ? 1.0 : 0.5;
                        addC(areaBlockS(ix, iy, iz)[c], dirnBlock(ix, iy, iz)[c], area, f);
                        const double cellArea = c == 0   ? yg.width(iy) * zg.width(iz)
                                                : c == 1 ? zg.width(iz) * xg.width(ix)
                                                         : xg.width(ix) * yg.width(iy);
                        surf(ix, iy, iz) += f * area * cellArea;
                        betaiInv1(ix, iy, iz)[c] += volBlock / (1.0 - area + kFloatSmall);
                        if (obs.typeId == kGrating && obs.orient == c) {
                            const double t = area * std::sqrt(cellArea) / obs.wa - 1.0;
                            if (t > 0.0) gratingCount(ix, iy, iz)[c] += t;
                        }
                    }
                }
            }
        }
    }
    if (obs.typeId == kRectPatch) return;
    auto edgeTemp = [&](double olap25) { return (P.noIntersectN && vbkge < 0.334) ? 0.0 : olap25 * vbkge; };
    for (label ix = cxmin; ix <= cxmax; ix++) {
        double olap25 = 0.25 * ov(xo, ix);
        const double temp = edgeTemp(olap25);
        obsCount(ix, cymin, czmin) += temp;
        obsCount(ix, cymax, czmin) += temp;
        obsCount(ix, cymin, czmax) += temp;
        obsCount(ix, cymax, czmax) += temp;
        subCount(ix, cymin, czmin)[0] += temp;
        subCount(ix, cymax, czmin)[0] += temp;
        subCount(ix, cymin, czmax)[0] += temp;
        subCount(ix, cymax, czmax)[0] += temp;
        olap25 *= 2.0;
        dragS(ix, cymin, czmin).yy += ov(zo, czmin) * dfz * olap25 * ybkge / yg.width(cymin);
        dragS(ix, cymax, czmin).yy += ov(zo, czmin) * dfz * olap25 * ybkge / yg.width(cymax);
        dragS(ix, cymin, czmax).yy += ov(zo, czmax) * dfz * olap25 * ybkge / yg.width(cymin);
        dragS(ix, cymax, czmax).yy += ov(zo, czmax) * dfz * olap25 * ybkge / yg.width(cymax);
        dragS(ix, cymin, czmin).zz += ov(yo, cymin) * dfy * olap25 * zbkge / zg.width(czmin);
        dragS(ix, cymax, czmin).zz += ov(yo, cymax) * dfy * olap25 * zbkge / zg.width(czmin);
        dragS(ix, cymin, czmax).zz += ov(yo, cymin) * dfy * olap25 * zbkge / zg.width(czmax);
        dragS(ix, cymax, czmax).zz += ov(yo, cymax) * dfy * olap25 * zbkge / zg.width(czmax);
        if (xbkge < 1.0)
            for (label iy = cymin + 1; iy < cymax; iy++)
                for (label iz = czmin + 1; iz < czmax; iz++) dragS(ix, iy, iz).xx = xbkge / xg.width(ix);
    }
    for (label iy = cymin; iy <= cymax; iy++) {
        double olap25 = 0.25 * ov(yo, iy);
        const double temp = edgeTemp(olap25);
        obsCount(cxmin, iy, czmin) += temp;
        obsCount(cxmax, iy, czmin) += temp;
        obsCount(cxmin, iy, czmax) += temp;
        obsCount(cxmax, iy, czmax) += temp;
        subCount(cxmin, iy, czmin)[1] += temp;
        subCount(cxmax, iy, czmin)[1] += temp;
        subCount(cxmin, iy, czmax)[1] += temp;
        subCount(cxmax, iy, czmax)[1] += temp;
        olap25 *= 2.0;
        if (iy > cymin && iy < cymax) {
            // v1912 index asymmetries kept on purpose
            dragS(cxmin, iy, czmin).zz += ov(xo, cxmin) * dfx * olap25 * zbkge / zg.width(czmin);
            dragS(cxmax, iy, czmin).zz += ov(xo, cxmin) * dfx * olap25 * zbkge / zg.width(czmin);
            dragS(cxmin, iy, czmax).zz += ov(xo, cxmax) * dfx * olap25 * zbkge / zg.width(czmax);
            dragS(cxmax, iy, czmax).zz += ov(xo, cxmax) * dfx * olap25 * zbkge / zg.width(czmax);
        }
        dragS(cxmin, iy, czmin).xx += ov(zo, czmin) * dfz * olap25 * xbkge / xg.width(cxmin);
        dragS(cxmax, iy, czmin).xx += ov(zo, czmax) * dfz * olap25 * xbkge / xg.width(cxmax);
        dragS(cxmin, iy, czmax).xx += ov(zo, czmin) * dfz * olap25 * xbkge / xg.width(cxmin);
        dragS(cxmax, iy, czmax).xx += ov(zo, czmax) * dfz * olap25 * xbkge / xg.width(cxmax);
        if (ybkge < 1.0)
            for (label iz = czmin + 1; iz < czmax; iz++)
                for (label ix = cxmin + 1; ix < cxmax; ix++) dragS(ix, iy, iz).yy = ybkge / yg.width(iy);
    }
    for (label iz = czmin; iz <= czmax; iz++) {
        double olap25 = 0.25 * ov(zo, iz);
        const double temp = edgeTemp(olap25);
        obsCount(cxmin, cymin, iz) += temp;
        obsCount(cxmin, cymax, iz) += temp;
        obsCount(cxmax, cymin, iz) += temp;
        obsCount(cxmax, cymax, iz) += temp;
        subCount(cxmin, cymin, iz)[2] += temp;
        subCount(cxmin, cymax, iz)[2] += temp;
        subCount(cxmax, cymin, iz)[2] += temp;
        subCount(cxmax, cymax, iz)[2] += temp;
        olap25 *= 2.0;
        if (iz > czmin && iz < czmax) {
            dragS(cxmin, cymin, iz).xx += ov(yo, cymin) * dfy * olap25 * xbkge / xg.width(cxmin);
            dragS(cxmax, cymin, iz).xx += ov(yo, cymin) * dfy * olap25 * xbkge / xg.width(cxmax);
            dragS(cxmin, cymax, iz).xx += ov(yo, cymax) * dfy * olap25 * xbkge / xg.width(cxmin);
            dragS(cxmax, cymax, iz).xx += ov(yo, cymax) * dfy * olap25 * xbkge / xg.width(cxmax);
            dragS(cxmin, cymin, iz).yy += ov(xo, cxmin) * dfx * olap25 * ybkge / yg.width(cymin);
            dragS(cxmax, cymin, iz).yy += ov(xo, cxmax) * dfx * olap25 * ybkge / yg.width(cymin);
            dragS(cxmin, cymax, iz).yy += ov(xo, cxmin) * dfx * olap25 * ybkge / yg.width(cymax);
            dragS(cxmax, cymax, iz).yy += ov(xo, cxmax) * dfx * olap25 * ybkge / yg.width(cymax);
        }
        if (zbkge < 1.0)
            for (label ix = cxmin + 1; ix < cxmax; ix++)
                for (label iy = cymin + 1; iy < cymax; iy++) dragS(ix, iy, iz).zz = zbkge / zg.width(iz);
    }
}

std::string fmtV(const V3& v, int p) {
    return "(" + fmtNum(v[0], p) + " " + fmtNum(v[1], p) + " " + fmtNum(v[2], p) + ")";
}

void Arrays::summary(int prec) const {
    double totArea = 0, totCount = 0, totVol = 0;
    V3 totBlock, totDrag;
    for (label k = 0; k < blk->size(2); ++k)
        for (label j = 0; j < blk->size(1); ++j)
            for (label i = 0; i < blk->size(0); ++i) {
                totVol += vBlock(i, j, k) * blk->V(i, j, k);
                totArea += surf(i, j, k);
                totCount += std::max(0.0, obsCount(i, j, k));
                totDrag[0] += std::max(0.0, dragS(i, j, k).xx);
                totDrag[1] += std::max(0.0, dragS(i, j, k).yy);
                totDrag[2] += std::max(0.0, dragS(i, j, k).zz);
                for (int c = 0; c < 3; ++c) {
                    totBlock[c] += std::max(0.0, areaBlockS(i, j, k)[c]);
                    totBlock[c] += std::max(0.0, areaBlockR(i, j, k)[c]);
                }
            }
    std::cout << "\nVolume blockage: " << fmtNum(totVol, prec) << "\nTotal drag:  " << fmtV(totDrag, prec)
              << "\nTotal count: " << fmtNum(totCount, prec) << "\nTotal area blockage: " << fmtV(totBlock, prec)
              << "\nTotal surface area: " << fmtNum(totArea, prec) << "\n";
}

// ---------------------------------------------------------------------------
// Mesh to i-j-k addressing (PDRmeshArrays).

struct MeshIndex {
    std::vector<L3> cellIndex, faceIndex;
    std::vector<int> faceOrient;
    label nCells() const { return static_cast<label>(cellIndex.size()); }
};

MeshIndex classifyMesh(const PolyMesh& mesh, const Block& blk, double relTol, int prec) {
    const bool v24 = io::v2412Dialect();
    std::cout << "Mesh\n  nPoints:" << mesh.nPoints() << "  nCells:" << mesh.nCells << "  nFaces:" << mesh.nFaces()
              << "\nPDRblock\n";
    if (v24) {
        // (v2412: the block's sizes too)
        const label nx = blk.size(0), ny = blk.size(1), nz = blk.size(2);
        std::cout << "  nPoints:" << (nx + 1) * (ny + 1) * (nz + 1) << "  nCells:" << nx * ny * nz
                  << "  nFaces:" << nx * ny * (nz + 1) + nx * (ny + 1) * nz + (nx + 1) * ny * nz
                  << "\n  min-edge:" << fmtNum(blk.minEdge, prec) << "\nClassifying ijk indexing... \n";
    } else {
        std::cout << "  minEdgeLen:" << fmtNum(blk.minEdge, prec) << "\n";
    }
    const double tol = relTol * blk.minEdge;
    std::vector<L3> pointIndex(static_cast<std::size_t>(mesh.nPoints()));
    for (label p = 0; p < mesh.nPoints(); ++p) {
        const Vec3& x = mesh.points[static_cast<std::size_t>(p)];
        const double xyz[3] = {x.x, x.y, x.z};
        L3 r;
        bool ok = true;
        for (int c = 0; c < 3 && ok; ++c) {
            r[c] = blk.g[c].findIndex(xyz[c], tol);
            if (r[c] < 0) ok = false;
        }
        if (!ok) r = L3{{-1, -1, -1}};
        pointIndex[static_cast<std::size_t>(p)] = r;
    }
    static const char* names[] = {"x", "y", "z"};
    MeshIndex mi;
    const MeshGeometry geo = computeGeometry(mesh);
    auto cellIndexOf = [&](label c) {
        const Vec3& x = geo.cellCentres[static_cast<std::size_t>(c)];
        const double xyz[3] = {x.x, x.y, x.z};
        L3 r;
        bool inside = true;
        for (int d = 0; d < 3; ++d)
            if (!(blk.bbMin[d] <= xyz[d] && xyz[d] <= blk.bbMax[d])) inside = false;
        if (inside) {
            for (int d = 0; d < 3; ++d) r[d] = blk.g[d].findLower(xyz[d]);
        }
        return r;
    };
    auto good = [](const L3& r) { return r[0] >= 0 && r[1] >= 0 && r[2] >= 0; };
    std::vector<L3> cellIdx(static_cast<std::size_t>(mesh.nCells));
    for (label c = 0; c < mesh.nCells; ++c) cellIdx[static_cast<std::size_t>(c)] = cellIndexOf(c);
    mi.faceIndex.resize(static_cast<std::size_t>(mesh.nFaces()));
    mi.faceOrient.resize(static_cast<std::size_t>(mesh.nFaces()));
    for (label f = 0; f < mesh.nFaces(); ++f) {
        if (v24) {
            // v2412: a face between cells outside the block (an outer
            // region) gets no index.
            const label own = mesh.owner[static_cast<std::size_t>(f)];
            const label nei = f < mesh.nInternalFaces() ? mesh.neighbour[static_cast<std::size_t>(f)] : own;
            if (!good(cellIdx[static_cast<std::size_t>(own)]) && !good(cellIdx[static_cast<std::size_t>(nei)])) {
                mi.faceIndex[static_cast<std::size_t>(f)] = L3{};
                mi.faceOrient[static_cast<std::size_t>(f)] = 0;
                continue;
            }
        }
        label lo[3], hi[3];
        for (int c = 0; c < 3; ++c) {
            lo[c] = std::numeric_limits<label>::max();
            hi[c] = std::numeric_limits<label>::min();
        }
        const label* fv = mesh.face(f);
        for (label k = 0; k < mesh.faceSize(f); ++k)
            for (int c = 0; c < 3; ++c) {
                lo[c] = std::min(lo[c], pointIndex[static_cast<std::size_t>(fv[k])][c]);
                hi[c] = std::max(hi[c], pointIndex[static_cast<std::size_t>(fv[k])][c]);
            }
        int inPlane = 0, nPlane = 0;
        for (int c = 0; c < 3; ++c) {
            if (lo[c] < 0)
                fatal("Face " + std::to_string(f) + " contains non-grid point in " + names[c] + "-direction");
            if (lo[c] == hi[c]) {
                inPlane = c;
                ++nPlane;
            } else if (lo[c] + 1 != hi[c]) {
                fatal("Face " + std::to_string(f) + " not in " + names[c] + "-plane");
            }
        }
        if (nPlane != 1) fatal("Face " + std::to_string(f) + " not in an x/y/z plane?");
        mi.faceOrient[static_cast<std::size_t>(f)] = inPlane;
        mi.faceIndex[static_cast<std::size_t>(f)] = L3{{lo[0], lo[1], lo[2]}};
    }
    mi.cellIndex.resize(static_cast<std::size_t>(mesh.nCells));
    std::vector<char> found(static_cast<std::size_t>(blk.size(0) * blk.size(1) * blk.size(2)), 0);
    for (label c = 0; c < mesh.nCells; ++c) {
        const L3 r = cellIdx[static_cast<std::size_t>(c)];
        mi.cellIndex[static_cast<std::size_t>(c)] = r;
        if (r[0] >= 0 && r[1] >= 0 && r[2] >= 0)
            found[static_cast<std::size_t>(r[0] + blk.size(0) * (r[1] + blk.size(1) * r[2]))] = 1;
    }
    for (std::size_t i = 0; i < found.size(); ++i)
        if (!found[i]) {
            const label n0 = blk.size(0), n1 = blk.size(1), ii = static_cast<label>(i);
            fatal("No cell found for (" + std::to_string(ii % n0) + " " + std::to_string((ii / n0) % n1) + " " +
                  std::to_string(ii / (n0 * n1)) + ") indexing");
        }
    return mi;
}

// ---------------------------------------------------------------------------
// Output files, laid out as v1912's hand-written PDRsetFields streams.

struct Writer {
    std::string out;
    int level = 0;
    int prec = 8;
    std::string ind() const { return std::string(static_cast<std::size_t>(4 * level), ' '); }
    std::string num(double v) const { return fmtNum(v, prec); }
    void begin(const std::string& name) {
        out += ind() + name + "\n" + ind() + "{\n";
        ++level;
    }
    void end() {
        --level;
        out += ind() + "}\n";
    }
    void key(const std::string& k) {
        out += ind() + k;
        const int n = std::max(1, 16 - static_cast<int>(k.size()));
        out += std::string(static_cast<std::size_t>(n), ' ');
    }
    void entry(const std::string& k, const std::string& v) {
        key(k);
        out += v + ";\n";
    }
};

std::string symStr(const Sym& t, int p) {
    return "(" + fmtNum(t.xx, p) + " " + fmtNum(t.xy, p) + " " + fmtNum(t.xz, p) + " " + fmtNum(t.yy, p) + " " +
           fmtNum(t.yz, p) + " " + fmtNum(t.zz, p) + ")";
}

std::string noteOf(const std::string& object) {
    static const std::map<std::string, std::string> notes = {{"Aw", "surface area per unit volume"},
                                                             {"Bv", "area blockage"},
                                                             {"B", "area blockage"},
                                                             {"Blong", "longitudinal blockage"},
                                                             {"Ep", "1/Lobs"}};
    const auto it = notes.find(object);
    return it == notes.end() ? std::string() : it->second;
}

std::string header(const std::string& location, const std::string& cls, const std::string& object) {
    std::string h = "/*--------------------------------*- C++ -*----------------------------------*\\\n";
    h += "  VelaCFD (OpenFOAM-compatible case file)\n";
    h += "\\*---------------------------------------------------------------------------*/\n";
    h += "FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       " + cls + ";\n";
    const std::string note = noteOf(object);
    if (!note.empty()) h += "    note        \"" + note + "\";\n";
    if (!location.empty()) h += "    location    \"" + location + "\";\n";
    h += "    object      " + object + ";\n}\n";
    h += "// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //\n\n";
    return h;
}

void writeFile(const fs::path& path, const std::string& text) {
    std::ofstream os(path, std::ios::binary);
    if (!os) fatal("cannot write " + path.string());
    os << text;
}

struct FieldOut {
    const Params* pars;
    const MeshIndex* mi;
    const std::vector<PatchDef>* patches;
    fs::path dir;  // <case>/<time>
};

// Boundary entries after "outer" (tail_field).
template <class Fmt>
void tailField(Writer& w, const FieldOut& fo, const std::string& deflt, const std::string& wallBc) {
    const Params& P = *fo.pars;
    auto wallEntry = [&](const std::string& name) {
        w.begin(name);
        w.key("type");
        w.out += wallBc + ";\n";
        w.entry("value", "uniform " + deflt);
        w.end();
    };
    wallEntry(P.groundName);
    for (std::size_t i = 0; i < fo.patches->size(); ++i) {
        const PatchDef& p = (*fo.patches)[i];
        if (i == 0) {
            w.begin(p.name);
            if (P.blockedFacesWallFn) {
                w.key("type");
                w.out += wallBc + ";\n";
                w.entry("value", "uniform " + deflt);
            } else {
                w.entry("type", "zeroGradient");
            }
            w.end();
        } else if (p.type == 0) {
            wallEntry(p.name);
        } else {
            wallEntry(p.name + "Wall");
            w.begin(p.name + "Cyclic_half0");
            w.entry("type", "cyclic");
            w.end();
            w.begin(p.name + "Cyclic_half1");
            w.entry("type", "cyclic");
            w.end();
        }
    }
    if (P.yCyclic) {
        w.begin("Cyclic_half0");
        w.entry("type", "cyclic");
        w.end();
        w.begin("Cyclic_half1");
        w.entry("type", "cyclic");
        w.end();
    } else {
        w.begin("ySymmetry");
        w.entry("type", "symmetryPlane");
        w.end();
    }
    if (P.twoD) {
        w.begin("z_boundaries");
        w.entry("type", "empty");
        w.end();
    }
    if (P.outerOrthog) {
        w.begin("outer_inner");
        w.entry("type", "cyclicAMI");
        w.entry("neighbourPatch", "inner_outer");
        w.end();
        w.begin("inner_outer");
        w.entry("type", "cyclicAMI");
        w.entry("neighbourPatch", "outer_inner");
        w.end();
    }
}

struct Fmt {};

void finishField(Writer& w, const FieldOut& fo, const std::string& name, const std::string& deflt,
                 const std::string& wallBc, bool calculatedOuter) {
    w.begin("boundaryField");
    w.begin(fo.pars->outerName);
    if (calculatedOuter) {
        w.entry("type", "calculated");
    } else {
        w.entry("type", "inletOutlet");
        w.entry("inletValue", "uniform " + deflt);
    }
    w.entry("value", "uniform " + deflt);
    w.end();
    tailField<Fmt>(w, fo, deflt, wallBc);
    w.end();
    w.out += io::fileFooter();
    writeFile(fo.dir / name, w.out);
}

// Internal field values: `value(cell)` for cells inside the PDRblock, the
// default text elsewhere.
void writeNonuniform(const FieldOut& fo, const std::string& name, const char* cls, const char* listType,
                     const std::string& dims, const std::string& deflt, const std::string& wallBc,
                     const std::function<std::string(const L3&)>& value) {
    Writer w;
    w.out = header("", cls, name);
    w.entry("dimensions", dims);
    w.out += "\n";
    w.key("internalField");
    w.out += std::string("nonuniform List<") + listType + ">\n" + std::to_string(fo.mi->nCells()) + "\n(\n";
    for (const L3& c : fo.mi->cellIndex) {
        if (std::min({c[0], c[1], c[2]}) < 0)
            w.out += deflt;
        else
            w.out += value(c);
        w.out += "\n";
    }
    w.out += ");\n\n";
    finishField(w, fo, name, deflt, wallBc, false);
}

void writeScalar(const FieldOut& fo, const std::string& name, const Ijk<double>& f, double deflt, double lo, double hi,
                 const std::string& dims) {
    writeNonuniform(fo, name, "volScalarField", "scalar", dims, fmtNum(deflt, 8), "zeroGradient", [&](const L3& c) {
        double v = f(c);
        if (v < lo)
            v = lo;
        else if (hi < v)
            v = hi;
        return fmtNum(v, 8);
    });
}

void writeSym(const FieldOut& fo, const std::string& name, const Ijk<Sym>& f, const Sym& deflt,
              const std::string& dims) {
    writeNonuniform(fo, name, "volSymmTensorField", "symmTensor", dims, symStr(deflt, 8), "zeroGradient",
                    [&](const L3& c) { return symStr(f(c), 8); });
}

void writeSymV(const FieldOut& fo, const std::string& name, const Ijk<V3>& f, const Sym& deflt,
               const std::string& dims) {
    writeNonuniform(fo, name, "volSymmTensorField", "symmTensor", dims, symStr(deflt, 8), "zeroGradient",
                    [&](const L3& c) {
                        Sym t;
                        t.xx = f(c)[0];
                        t.yy = f(c)[1];
                        t.zz = f(c)[2];
                        return symStr(t, 8);
                    });
}

void writeUniform(const FieldOut& fo, const std::string& name, double deflt, const std::string& wallBc,
                  const std::string& dims) {
    Writer w;
    w.out = header("", "volScalarField", name);
    w.entry("dimensions", dims);
    w.out += "\n";
    w.entry("internalField", "uniform " + fmtNum(deflt, 8));
    w.out += "\n";
    finishField(w, fo, name, fmtNum(deflt, 8), wallBc, name == "alphat" || name == "mut" || name == "nut");
}

void writePU(const FieldOut& fo) {
    const Params& P = *fo.pars;
    const std::vector<PatchDef>& patches = *fo.patches;
    {
        Writer w;
        // (v2412 writes U, v1912 Ubet)
        const std::string uName = io::v2412Dialect() ? "U" : "Ubet";
        w.out = header("", "volVectorField", uName);
        w.entry("dimensions", "[0 1 -1 0 0 0 0]");
        w.out += "\n";
        w.entry("internalField", "uniform (0 0 0)");
        w.out += "\n";
        w.begin("boundaryField");
        w.begin(P.outerName);
        w.entry("type", "inletOutlet");
        w.entry("inletValue", "uniform (0 0 0)");
        w.end();
        w.begin(P.groundName);
        w.entry("type", "zeroGradient");
        w.end();
        for (std::size_t i = 0; i < 3; ++i) {
            w.begin(patches[i].name);
            w.entry("type", P.uPatchBc);
            w.end();
        }
        for (std::size_t i = 3; i < patches.size(); ++i) {
            const PatchDef& p = patches[i];
            if (p.type == 0) {
                w.begin(p.name);
                w.entry("type", "timeVaryingMappedFixedValue");
                w.entry("fileName", "\"<case>/" + p.name + ".dat\"");
                w.entry("outOfBounds", "clamp");
                w.entry("value", "uniform (0 0 0)");
                w.end();
            } else {
                w.begin(p.name + "Wall");
                w.entry("type", "activePressureForceBaffleVelocity");
                w.entry("cyclicPatch", p.name + "Cyclic_half0");
                w.entry("openFraction", "0");
                w.entry("openingTime", fmtNum(p.blowoffTime, 8));
                if (io::v2412Dialect()) w.entry("minThresholdValue", fmtNum(p.blowoffPress, 8));
                w.entry("maxOpenFractionDelta", "0.1");
                w.entry("forceBased", "false");
                w.entry("opening", "true");
                w.entry("value", "uniform (0 0 0)");
                w.end();
                w.begin(p.name + "Cyclic_half0");
                w.entry("type", "cyclic");
                w.entry("value", "uniform (0 0 0)");
                w.end();
                w.begin(p.name + "Cyclic_half1");
                w.entry("type", "cyclic");
                w.entry("value", "uniform (0 0 0)");
                w.end();
            }
        }
        if (P.yCyclic) {
            w.begin("yCyclic_half0");
            w.entry("type", "cyclic");
            w.end();
            w.begin("yCyclic_half1");
            w.entry("type", "cyclic");
            w.end();
        } else {
            w.begin("ySymmetry");
            w.entry("type", "symmetryPlane");
            w.end();
        }
        if (P.outerOrthog) {
            w.begin("outer_inner");
            w.entry("type", "cyclicAMI");
            w.entry("neighbourPatch", "inner_outer");
            w.end();
            w.begin("inner_outer");
            w.entry("type", "cyclicAMI");
            w.entry("neighbourPatch", "outer_inner");
            // v1912 leaves this block open: the next endBlock closes it and
            // boundaryField is never closed.
        }
        w.end();
        w.out += io::fileFooter();
        writeFile(fo.dir / uName, w.out);
    }
    {
        Writer w;
        const std::string deflt = fmtNum(kDefaultP, 8);
        w.out = header("", "volScalarField", "p");
        w.entry("dimensions", "[1 -1 -2 0 0 0 0]");
        w.out += "\n";
        w.entry("internalField", "uniform " + deflt);
        w.out += "\n";
        w.begin("boundaryField");
        w.begin(P.outerName);
        w.entry("type", "waveTransmissive");
        w.entry("gamma", "1.3");
        w.entry("fieldInf", deflt);
        w.entry("lInf", "5");
        w.entry("value", "uniform " + deflt);
        w.end();
        tailField<Fmt>(w, fo, deflt, "zeroGradient;\n\trho\trho");
        w.end();
        w.out += io::fileFooter();
        writeFile(fo.dir / "p", w.out);
    }
}

// labelList as `os << list` writes it (short lists on one line).
std::string labelListText(const std::vector<label>& v) {
    std::string s;
    if (v.size() > 1) {
        bool uniform = true;
        for (std::size_t i = 1; i < v.size() && uniform; ++i) uniform = v[i] == v[0];
        if (uniform) return std::to_string(v.size()) + "{" + std::to_string(v[0]) + "}";
    }
    if (v.size() <= 10) {
        s = std::to_string(v.size()) + "(";
        for (std::size_t i = 0; i < v.size(); ++i) s += (i ? " " : "") + std::to_string(v[i]);
        return s + ")";
    }
    s = "\n" + std::to_string(v.size()) + "\n(\n";
    for (label x : v) s += std::to_string(x) + "\n";
    return s + ")\n";
}

std::string wordListText(const std::vector<std::string>& v) {
    if (v.size() <= 10) {
        std::string s = std::to_string(v.size()) + "(";
        for (std::size_t i = 0; i < v.size(); ++i) s += (i ? " " : "") + v[i];
        return s + ")";
    }
    std::string s = "\n" + std::to_string(v.size()) + "\n(\n";
    for (const std::string& x : v) s += x + "\n";
    return s + ")\n";
}

double avgSurround(const Square<double>& m, label i, label j) {
    return (m(i, j) + m(i, j + 1) + m(i, j + 2) + m(i + 1, j) + m(i + 1, j + 2) + m(i + 2, j) + m(i + 2, j + 1) +
            m(i + 2, j + 2)) /
           8.0;
}

void calcDrag(const Params& P, double brs, double brr, bool blocked, double surrBr, double surrDr, double& drags,
              double& dragr, double count, double& cbdi) {
    double br = brr + brs;
    if (count > 1.0) br /= std::sqrt(count);
    const double alpha = br < 0.99 ? (1.0 - 0.5 * br) / (1.0 - br) / (1.0 - br) : kGreat;
    const double expon = br > 0.0 ? std::min(std::max((surrBr / br - 0.25) * 4.0 / 3.0, 0.0), 1.0) : 0.0;
    const double alphaR = std::pow(alpha, 0.5 + 0.5 * expon);
    const double alphaS = std::pow(alpha, expon);
    dragr *= alphaR;
    drags *= std::pow(alphaS, 1.09);
    cbdi = P.cbR * P.cdR * dragr + P.cbS * P.cdS * drags;
    if (cbdi < 0.0) cbdi = 0.0;
    drags = drags * P.cdS + dragr * P.cdR;
    if (drags < 0.0) drags = 0.0;
    if (surrDr * 0.25 > drags) {
        drags = surrDr * 0.25;
        cbdi = drags * (P.cbR + P.cbS) * 0.5;
    }
    if (blocked) {
        cbdi = 0.0;
        drags = 0.0;
        dragr = 0.0;
    }
}

void calculateAndWrite(Arrays& arr, const MeshIndex& mi, const PolyMesh& mesh, const fs::path& caseDir,
                       std::vector<PatchDef>& patches) {
    const Params& P = *arr.pars;
    const Block& B = *arr.blk;
    const label nx = B.size(0), ny = B.size(1), nz = B.size(2);
    const label xdim = nx + 1, ydim = ny + 1, zdim = nz + 1;
    const double maxCT = P.maxCR * P.cbR;
    std::cout << "Calculating fields\n";
    Ijk<V3> cbdi;
    cbdi.resize(nx, ny, nz);
    const label sx = xdim + 2, sy = ydim + 2, sz = zdim + 2;
    const label maxDim = std::max({sx, sy, sz});
    Square<double> nb, nd;
    nb.resize(maxDim);
    nd.resize(maxDim);
    // x-direction drag
    for (label ix = 0; ix < nx; ++ix) {
        for (label iy = 0; iy < ny; ++iy)
            for (label iz = 0; iz <= zdim; ++iz) {
                const label izz = iz == 0 ? 0 : iz == zdim ? zdim - 2 : iz - 1;
                nb(iy + 1, iz) = arr.areaBlockS(ix, iy, izz)[0] + arr.areaBlockR(ix, iy, izz)[0];
                nd(iy + 1, iz) = arr.dragS(ix, iy, izz).xx * P.cdS + arr.dragR(ix, iy, izz)[0] * P.cdR;
            }
        for (label iz = 0; iz < sz; ++iz) {
            if (P.yCyclic) {
                nb(0, iz) = nb(ny, iz);
                nd(0, iz) = nd(ny, iz);
                nb(ydim, iz) = nb(1, iz);
                nd(ydim, iz) = nd(1, iz);
            } else {
                nb(0, iz) = nb(1, iz);
                nd(0, iz) = nd(1, iz);
                nb(ydim, iz) = nb(ny, iz);
                nd(ydim, iz) = nd(ny, iz);
            }
        }
        for (label iy = 0; iy < ny; ++iy)
            for (label iz = 0; iz < nz; ++iz)
                calcDrag(P, arr.areaBlockS(ix, iy, iz)[0], arr.areaBlockR(ix, iy, iz)[0], arr.dirnBlock(ix, iy, iz)[0],
                         avgSurround(nb, iy, iz), avgSurround(nd, iy, iz), arr.dragS(ix, iy, iz).xx,
                         arr.dragR(ix, iy, iz)[0], arr.obsCount(ix, iy, iz), cbdi(ix, iy, iz)[0]);
    }
    nb.zero();
    nd.zero();
    // y-direction drag
    for (label iy = 0; iy < ny; ++iy) {
        for (label iz = 0; iz < nz; ++iz)
            for (label ix = 0; ix <= xdim; ++ix) {
                const label ixx = ix == 0 ? 0 : ix == xdim ? xdim - 2 : ix - 1;
                nb(iz + 1, ix) = arr.areaBlockS(ixx, iy, iz)[1] + arr.areaBlockR(ixx, iy, iz)[1];
                nd(iz + 1, ix) = arr.dragS(ixx, iy, iz).yy * P.cdS + arr.dragR(ixx, iy, iz)[1] * P.cdR;
            }
        for (label ix = 0; ix < sx; ++ix) {
            nb(0, ix) = nb(1, ix);
            nd(0, ix) = nd(1, ix);
            nb(zdim, ix) = nb(nz, ix);
            nd(zdim, ix) = nd(nz, ix);
        }
        for (label iz = 0; iz < nz; ++iz)
            for (label ix = 0; ix < nx; ++ix)
                calcDrag(P, arr.areaBlockS(ix, iy, iz)[1], arr.areaBlockR(ix, iy, iz)[1], arr.dirnBlock(ix, iy, iz)[1],
                         avgSurround(nb, iz, ix), avgSurround(nd, iz, ix), arr.dragS(ix, iy, iz).yy,
                         arr.dragR(ix, iy, iz)[1], arr.obsCount(ix, iy, iz), cbdi(ix, iy, iz)[1]);
    }
    nb.zero();
    nd.zero();
    // z-direction drag
    for (label iz = 0; iz < nz; ++iz) {
        for (label ix = 0; ix < nx; ++ix)
            for (label iy = 0; iy <= ydim; ++iy) {
                const label iyy = P.yCyclic ? (iy == 0      ? ydim - 2
                                               : iy == ydim ? 0
                                                            : iy - 1)
                                            : (iy == 0      ? 0
                                               : iy == ydim ? ydim - 2
                                                            : iy - 1);
                nb(ix + 1, iy) = arr.areaBlockS(ix, iyy, iz)[2] + arr.areaBlockR(ix, iyy, iz)[2];
                nd(ix + 1, iy) = arr.dragS(ix, iyy, iz).zz * P.cdS + arr.dragR(ix, iyy, iz)[2] * P.cdR;
            }
        for (label iy = 0; iy < sy; ++iy) {
            nb(0, iy) = nb(1, iy);
            nd(0, iy) = nd(1, iy);
            nb(xdim, iy) = nb(nx, iy);
            nd(xdim, iy) = nd(nx, iy);
        }
        for (label ix = 0; ix < nx; ++ix)
            for (label iy = 0; iy < ny; ++iy)
                calcDrag(P, arr.areaBlockS(ix, iy, iz)[2], arr.areaBlockR(ix, iy, iz)[2], arr.dirnBlock(ix, iy, iz)[2],
                         avgSurround(nb, ix, iy), avgSurround(nd, ix, iy), arr.dragS(ix, iy, iz).zz,
                         arr.dragR(ix, iy, iz)[2], arr.obsCount(ix, iy, iz), cbdi(ix, iy, iz)[2]);
    }
    for (label iz = 0; iz < nz; ++iz)
        for (label ix = 0; ix < nx; ++ix)
            for (label iy = 0; iy < ny; ++iy) {
                const double dx = B.g[0].width(ix), dy = B.g[1].width(iy), dz = B.g[2].width(iz);
                const double vol = B.V(ix, iy, iz), size = B.width(ix, iy, iz);
                Sym& ds = arr.dragS(ix, iy, iz);
                ds.xy *= P.cdS;
                ds.xz *= P.cdS;
                ds.yz *= P.cdS;
                if (ds.xx > P.maxCR) ds.xx = P.maxCR;
                if (ds.yy > P.maxCR) ds.yy = P.maxCR;
                if (ds.zz > P.maxCR) ds.zz = P.maxCR;
                for (int c = 0; c < 3; ++c)
                    if (cbdi(ix, iy, iz)[c] > maxCT) cbdi(ix, iy, iz)[c] = maxCT;
                arr.surf(ix, iy, iz) /= vol;
                const V3& s = arr.areaBlockS(ix, iy, iz);
                const V3& r = arr.areaBlockR(ix, iy, iz);
                const V3& g = arr.gratingCount(ix, iy, iz);
                const V3& sc = arr.subCount(ix, iy, iz);
                const double vb = arr.vBlock(ix, iy, iz), n = arr.obsCount(ix, iy, iz);
                if ((s[0] + r[0] < kMinAbForSize && s[1] + r[1] < kMinAbForSize && s[2] + r[2] < kMinAbForSize) ||
                    vb > kMaxVbForSize || n + (g[0] + g[1] + g[2]) < kMinCountForSize || arr.surf(ix, iy, iz) <= 0.0) {
                    arr.obsSize(ix, iy, iz) = size * P.emptyLobsFac;
                } else {
                    double nn = n - sc[0] + g[0];
                    if (nn < 1.0) nn = 1.0;
                    double lobsMax = (s[0] + r[0]) / nn * std::sqrt(dy * dz);
                    nn = n - sc[1] + g[1];
                    if (nn < 1.0) nn = 1.0;
                    double lobs = (s[1] + r[1]) / nn * std::sqrt(dz * dx);
                    if (lobs > lobsMax) lobsMax = lobs;
                    nn = n - sc[2] + g[2];
                    if (nn < 1.0) nn = 1.0;
                    lobs = (s[2] + r[2]) / nn * std::sqrt(dx * dy);
                    if (lobs > lobsMax) lobsMax = lobs;
                    arr.obsSize(ix, iy, iz) = lobsMax;
                }
                double& v = arr.vBlock(ix, iy, iz);
                if (v < 0)
                    v = 0;
                else if (v > 1)
                    v = 1;
                for (int c = 0; c < 3; ++c)
                    if (arr.subCount(ix, iy, iz)[c] < 0) arr.subCount(ix, iy, iz)[c] = 0;
                v = 1.0 - v;  // now porosity
            }

    // Blocked faces (write_blocked_face_list).
    Ijk<U3> nBlocked;
    nBlocked.resize(xdim, ydim, zdim);
    std::map<label, std::set<label>> used;
    std::cout << "Number of patches: " << patches.size() << "\n";
    const label cd[3] = {nx, ny, nz};
    for (label f = 0; f < static_cast<label>(mi.faceIndex.size()); ++f) {
        const L3& fi = mi.faceIndex[static_cast<std::size_t>(f)];
        if (std::min({fi[0], fi[1], fi[2]}) < 0) continue;
        const int o = mi.faceOrient[static_cast<std::size_t>(f)];
        const double val = arr.faceBlock(fi)[o];
        const label patchId = arr.facePatch(fi)[o];
        const int t1 = (o + 1) % 3, t2 = (o + 2) % 3;
        if (val > P.blockedFacePar && fi[t1] < cd[t1] && fi[t2] < cd[t2]) {
            if (fi[o] < cd[o]) {
                ++nBlocked(fi).v[o];
                arr.subCount(fi)[o] = arr.obsCount(fi);
            }
            if (fi[o] > 0) {
                L3 m = fi;
                m[o] -= 1;
                ++nBlocked(m).v[o];
                arr.subCount(m)[o] = arr.obsCount(m);
            }
        }
        if (patchId > 0)
            used[patchId].insert(f);
        else if (val > P.blockedFacePar)
            used[0].insert(f);
    }
    const fs::path setsDir = caseDir / "constant" / "polyMesh" / "sets";
    fs::create_directories(setsDir);
    for (std::size_t i = 0; i < patches.size(); ++i) {
        const std::string& name = patches[i].name;
        std::vector<label> faces;
        const auto it = used.find(static_cast<label>(i));
        if (it != used.end()) faces.assign(it->second.begin(), it->second.end());
        writeFile(setsDir / (name + "Set"),
                  header("polyMesh/sets", "faceSet", name) + "\n" + labelListText(faces) + "\n" + io::fileFooter());
    }
    {
        Writer w;
        w.out = header("system", "dictionary", "PDRMeshDict");
        w.entry("blockedCells", "blockedCellsSet");
        w.out += "\nblockedFaces\n(\n";
        std::vector<std::string> panels;
        for (const PatchDef& p : patches) {
            if (p.type == 0)
                w.out += "    (" + p.name + "Set " + p.name + ")\n";
            else if (p.type > 0)
                panels.push_back(p.name + "Set");
        }
        w.out += ");\n\n";
        w.begin("coupledFaces");
        for (const PatchDef& p : patches)
            if (p.type > 0) {
                w.begin(p.name + "Set");
                if (io::v2412Dialect()) {
                    w.entry("wallPatch", p.name + "Wall");
                    w.entry("cyclicMasterPatch", p.name + "Cyclic_half0");
                } else {
                    w.entry("wallPatchName", p.name + "Wall");
                    w.entry("cyclicMasterPatchName", p.name);
                }
                w.end();
            }
        w.end();
        w.out += "\n";
        w.entry("defaultPatch", "blockedFaces");
        w.out += io::fileFooter();
        writeFile(caseDir / "system" / "PDRMeshDict", w.out);
        writeFile(caseDir / "panelList", wordListText(panels) + ";\n");
    }
    // Blocked cells (write_blockedCellsSet).
    {
        std::vector<label> cells;
        for (label c = 0; c < mi.nCells(); ++c) {
            const L3& ci = mi.cellIndex[static_cast<std::size_t>(c)];
            if (std::min({ci[0], ci[1], ci[2]}) < 0) continue;
            if (arr.vBlock(ci) < P.blockedCellPoros) {
                cells.push_back(c);
                continue;
            }
            const U3& b = nBlocked(ci);
            const label nFaces = static_cast<label>(b.v[0] + b.v[1] + b.v[2]);
            label nPairs = 0;
            if (nFaces > 1)
                for (int k = 0; k < 3; ++k)
                    if (b.v[k] > 1) ++nPairs;
            if (nFaces >= P.nFacesToBlockC || nPairs >= P.nPairsToBlockC) cells.push_back(c);
        }
        writeFile(setsDir / "blockedCellsSet", header("constant/polyMesh/sets", "cellSet", "blockedCellsSet") +
                                                   labelListText(cells) + ";\n" + io::fileFooter());
    }
    (void)mesh;
    FieldOut fo{&P, &mi, &patches, caseDir / P.timeName};
    writeScalar(fo, "betav", arr.vBlock, 1, 0, P.congMaxBetav, "[0 0 0 0 0 0 0]");
    for (label iz = 0; iz < nz; ++iz)
        for (label ix = 0; ix < nx; ++ix)
            for (label iy = 0; iy < ny; ++iy) {
                const double vol = B.V(ix, iy, iz);
                V3& sc = arr.subCount(ix, iy, iz);
                const double nmin = std::min({sc[0], sc[1], sc[2]});
                sc[0] -= nmin;
                sc[1] -= nmin;
                sc[2] -= nmin;
                arr.obsCount(ix, iy, iz) -= nmin;
                if (P.newFields) {
                    const double c23 = std::pow(vol, 2.0 / 3.0);
                    arr.obsCount(ix, iy, iz) /= c23;
                    for (int c = 0; c < 3; ++c) sc[c] /= c23;
                }
            }
    std::cout << "Writing field files\n";
    const std::string dimless = "[0 0 0 0 0 0 0]", invL = "[0 -1 0 0 0 0 0]";
    writeScalar(fo, "Lobs", arr.obsSize, kDefaultLobs, 0, 10, "[0 1 0 0 0 0 0]");
    writeScalar(fo, "Aw", arr.surf, 0, 0, 1000, invL);
    writeSym(fo, "CR", arr.dragS, Sym(), invL);
    writeSymV(fo, "CT", cbdi, Sym(), invL);
    writeScalar(fo, P.newFields ? "Nv" : "N", arr.obsCount, 0, 0, 1000, dimless);
    writeSymV(fo, P.newFields ? "nsv" : "ns", arr.subCount, Sym(), dimless);
    for (Sym& t : arr.dragS.d) t = Sym();
    for (label ix = 0; ix < nx; ++ix)
        for (label iy = 0; iy < ny; ++iy)
            for (label iz = 0; iz < nz; ++iz) {
                V3 eff;
                const V3& s = arr.areaBlockS(ix, iy, iz);
                const V3& r = arr.areaBlockR(ix, iy, iz);
                for (int c = 0; c < 3; ++c) eff[c] = s[c] * P.cdS / P.cdR + r[c];
                if (P.newFields)
                    for (int c = 0; c < 3; ++c) eff[c] /= B.width(ix, iy, iz);
                for (int c = 0; c < 3; ++c)
                    if (arr.dirnBlock(ix, iy, iz)[c] || eff[c] < 0) eff[c] = 0;
                Sym& ds = arr.dragS(ix, iy, iz);
                ds.xx = eff[0];
                ds.yy = eff[1];
                ds.zz = eff[2];
                for (int c = 0; c < 3; ++c) cbdi(ix, iy, iz)[c] = 1.0 / (arr.betaiInv1(ix, iy, iz)[c] + 1.0);
                if (cbdi(ix, iy, iz)[2] < 0 || cbdi(ix, iy, iz)[2] > 1.0)
                    std::cout << "--> FOAM Warning : beta_i problem. z-betai_inv1="
                              << fmtNum(arr.betaiInv1(ix, iy, iz)[2], 8) << " beta_i=" << fmtNum(cbdi(ix, iy, iz)[2], 8)
                              << "\n";
                arr.obsSize(ix, iy, iz) = 0.001 / arr.obsSize(ix, iy, iz);
                arr.obsCount(ix, iy, iz) = 1.0;
            }
    writeSym(fo, P.newFields ? "Bv" : "B", arr.dragS, Sym(), dimless);
    Sym I;
    I.xx = I.yy = I.zz = 1;
    writeSymV(fo, "betai", cbdi, I, dimless);
    writeSymV(fo, "Blong", arr.alongBlock, Sym(), dimless);
    writeScalar(fo, "Ep", arr.obsSize, kDefaultEp, 0, 10, invL);
    writeUniform(fo, "b", 1.0, "zeroGradient", dimless);
    writeUniform(fo, "k", kDefaultK, "kqRWallFunction", "[0 2 -2 0 0 0 0]");
    writeUniform(fo, "epsilon", kDefaultEps, "epsilonWallFunction", "[0 2 -3 0 0 0 0]");
    writeUniform(fo, "ft", 0, "zeroGradient", dimless);
    writeUniform(fo, "Su", kDefaultSu, "zeroGradient", "[0 1 -1 0 0 0 0]");
    writeUniform(fo, "T", kDefaultT, "zeroGradient", "[0 0 0 1 0 0 0]");
    writeUniform(fo, "Tu", kDefaultT, "zeroGradient", "[0 0 0 1 0 0 0]");
    writeUniform(fo, "Xi", 1, "zeroGradient", dimless);
    writeUniform(fo, "Xp", 1, "zeroGradient", dimless);
    writeUniform(fo, "GRxp", 0, "zeroGradient", "[0 0 -1 0 0 0 0]");
    writeUniform(fo, "GRep", 0, "zeroGradient", "[0 -1 -1 0 0 0 0]");
    writeUniform(fo, "RPers", 0, "zeroGradient", "[0 0 -1 0 0 0 0]");
    writePU(fo);
    writeUniform(fo, "alphat", 0, "nutkWallFunction", "[1 -1 -1 0 0 0 0]");
    // (v2412: the kinematic nut)
    if (io::v2412Dialect())
        writeUniform(fo, "nut", 0, "nutkWallFunction", "[0 2 -1 0 0 0 0]");
    else
        writeUniform(fo, "mut", 0, "mutkWallFunction", "[1 -1 -1 0 0 0 0]");
    if (equalV(P.outerCombFac, 1))
        writeUniform(fo, "combustFlag", 1, "zeroGradient", dimless);
    else
        writeScalar(fo, "combustFlag", arr.obsCount, P.outerCombFac, 0, 1, dimless);
    if (P.deluge) {
        writeUniform(fo, "H2OPS", 0, "zeroGradient", dimless);
        writeUniform(fo, "AIR", 0, "zeroGradient", dimless);
        writeUniform(fo, "Ydefault", 0, "zeroGradient", dimless);
        writeUniform(fo, "eRatio", 1, "zeroGradient", dimless);
        writeUniform(fo, "sprayFlag", 1, "zeroGradient", dimless);
    }
}

std::string expandPath(std::string s, const std::string& caseDir) {
    auto rep = [&](const std::string& tag, const std::string& val) {
        for (std::size_t p; (p = s.find(tag)) != std::string::npos;) s.replace(p, tag.size(), val);
    };
    rep("<case>", caseDir);
    rep("<system>", caseDir + "/system");
    rep("<constant>", caseDir + "/constant");
    rep("$FOAM_CASE", caseDir);
    rep("${FOAM_CASE}", caseDir);
    if (s.find('$') != std::string::npos) io::refuse(kTool, "environment variables in obsFileDir/obsFileNames");
    if (!s.empty() && s[0] == '~') io::refuse(kTool, "'~' in obsFileDir/obsFileNames");
    return s;
}

Params readParams(const io::Dictionary& d, const std::string& caseDir) {
    Params p;
    for (const char* k : {"legacyMeshSpec", "legacyObsSpec"})
        if (d.getOrDefault<bool>(k, false))
            io::refuse(kTool, std::string(k) + " (legacy mesh/obstacle tables) is not supported");
    if (io::v2412Dialect()) {
        p.groundName = "ground";
        if (d.isDict("patchNames")) {
            const io::Dictionary& pn = d.subDict("patchNames");
            pn.readIfPresent("ground", p.groundName);
            pn.readIfPresent("outer", p.outerName);
        }
    }
    d.readIfPresent("two_d", p.twoD);
    d.readIfPresent("yCyclic", p.yCyclic);
    d.readIfPresent("deluge", p.deluge);
    d.readIfPresent("newFields", p.newFields);
    d.readIfPresent("noIntersectN", p.noIntersectN);
    d.readIfPresent("blockedFacesWallFn", p.blockedFacesWallFn);
    p.outerOrthog = d.found("outer_orthog");
    label v = 0;
    if (d.readIfPresent("nFacesToBlockC", v)) p.nFacesToBlockC = static_cast<int>(v);
    if (d.readIfPresent("nPairsToBlockC", v)) p.nPairsToBlockC = static_cast<int>(v);
    if (d.readIfPresent("overlaps", v)) p.overlaps = static_cast<int>(v);
    d.readIfPresent("gridPointTol", p.gridPointTol);
    d.readIfPresent("Cb_r", p.cbR);
    d.readIfPresent("Cb_s", p.cbS);
    d.readIfPresent("Cd_r", p.cdR);
    d.readIfPresent("Cd_s", p.cdS);
    d.readIfPresent("congRegionMaxBetav", p.congMaxBetav);
    d.readIfPresent("min_overlap_vol", p.minOverlapVol);
    d.readIfPresent("min_overlap_area", p.minOverlapArea);
    d.readIfPresent("min_width", p.minWidth);
    d.readIfPresent("empty_lobs_fac", p.emptyLobsFac);
    d.readIfPresent("outerCombFac", p.outerCombFac);
    d.readIfPresent("obs_expand", p.obsExpand);
    d.readIfPresent("def_grating_slat_w", p.defGratingSlatW);
    d.readIfPresent("blockedCellPoros", p.blockedCellPoros);
    d.readIfPresent("blockedFacePar", p.blockedFacePar);
    d.readIfPresent("maxCR", p.maxCR);
    d.readIfPresent("blockageNoCT", p.blockageNoCT);
    if (d.found("UPatchBc")) {
        std::string s = d.get<std::string>("UPatchBc");
        const auto b = s.find_first_not_of(" \t\n\r\f\v");
        const auto e = s.find_last_not_of(" \t\n\r\f\v");
        p.uPatchBc = b == std::string::npos ? std::string() : s.substr(b, e - b + 1);
    }
    p.obsDir = expandPath(d.get<std::string>("obsFileDir"), caseDir);
    for (std::string f : d.get<std::vector<std::string>>("obsFileNames")) p.obsFiles.push_back(expandPath(f, caseDir));
    return p;
}

}  // namespace

int runPDRsetFields(const std::vector<std::string>& argv) {
    try {
        std::string caseDir = ".", dictPath, timeName = "0";
        bool dryRun = false;
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-dict" && i + 1 < argv.size()) {
                dictPath = argv[++i];
            } else if (s == "-time" && i + 1 < argv.size()) {
                timeName = argv[++i];
            } else if (s == "-dry-run") {
                dryRun = true;
            } else if (s == "-legacy") {
                io::refuse(kTool, "-legacy (legacy obstacle tables) is not supported");
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela PDRsetFields [-case <dir>] [-dict <file>] [-time <name>] [-dry-run]\n"
                             "Blockage, drag and flame-wrinkling fields for PDRFoam from the obstacle\n"
                             "dictionaries of system/PDRsetFieldsDict, as OpenFOAM's PDRsetFields does.\n";
                return 0;
            } else if (s == "-parallel") {
                io::refuse(kTool, "-parallel (PDRsetFields is serial only)");
            } else {
                throw std::runtime_error("unknown option " + s + " (vela PDRsetFields -help)");
            }
        }
        caseDir = fs::absolute(caseDir).lexically_normal().string();
        if (!caseDir.empty() && caseDir.back() == '/') caseDir.pop_back();
        const io::ControlDict control = io::readControlDict(caseDir);
        const int prec = control.writePrecision;
        std::cout << "Create time\n\n";
        std::string shown = "PDRsetFieldsDict";
        if (dictPath.empty())
            dictPath = (fs::path(caseDir) / "system" / "PDRsetFieldsDict").string();
        else if (fs::path(dictPath).is_relative())
            dictPath = (fs::path(caseDir) / dictPath).string();
        std::cout << "Reading " << shown << "\n\n";
        io::ParseOptions popts;
        popts.caseDir = caseDir;
        const io::Dictionary dict = io::readDictionary(dictPath, popts);
        Params pars = readParams(dict, caseDir);
        pars.timeName = timeName;

        std::vector<PatchDef> patches = {{"blockedFaces"}, {"mergingFaces"}, {"wallFaces"}};
        Block blk;
        {
            const io::Dictionary bd =
                io::readDictionary((fs::path(caseDir) / "system" / "PDRblockMeshDict").string(), popts);
            // (v2412 meshes an outer region around the PDRblock, whose
            // cells are classified outside the block.)
            if (bd.found("outer") && !io::v2412Dialect()) io::refuse(kTool, "an 'outer' region in PDRblockMeshDict");
            const auto grid = readPDRblockGrid(bd, prec);
            if (io::v2412Dialect()) std::cout << pdrOuterReport(bd, prec);
            blk.minEdge = kGreat;
            for (int c = 0; c < 3; ++c) {
                blk.g[c].p = grid[static_cast<std::size_t>(c)];
                blk.bbMin[c] = blk.g[c].first();
                blk.bbMax[c] = blk.g[c].last();
                for (label i = 0; i < blk.g[c].nCells(); ++i) blk.minEdge = std::min(blk.minEdge, blk.g[c].width(i));
                if (blk.g[c].nCells() < 2) io::refuse(kTool, "a PDRblock direction with fewer than 2 cells");
            }
        }
        std::vector<Obstacle> obstacles, cylinders;
        const double volObstacles = readObstacleFiles(pars, blk.bbMin, blk.bbMax, obstacles, cylinders, prec);
        writeObstacleVtk(fs::path(caseDir) / "VTK", obstacles, cylinders);
        if (dryRun) {
            std::cout << "\ndry-run: stopping after reading/writing obstacles\n\nEnd\n\n";
            return 0;
        }
        // Mesh checks before anything is written into the case.
        for (const io::TimeDir& t : io::listTimes(caseDir))
            if (fs::exists(fs::path(caseDir) / t.name / "polyMesh"))
                io::refuse(kTool, "a polyMesh in time directory " + t.name);
        if (!fs::is_directory(fs::path(caseDir) / pars.timeName))
            io::refuse(kTool, "a missing time directory " + pars.timeName + " (create it, e.g. from 0.orig)");

        const label nOrig = static_cast<label>(obstacles.size());
        label interBegin = nOrig, interEnd = nOrig;
        double volSubtract = 0;
        label int1 = 0, int2 = 0, int3 = 0;
        (void)int3;
        if (pars.overlaps % 2 > 0) {
            std::cout << "    block/cylinder intersections\n";
            const label n0 = static_cast<label>(obstacles.size());
            volSubtract += blockCylinderOverlap(obstacles, 0, nOrig, cylinders, pars);
            const label n = static_cast<label>(obstacles.size()) - n0;
            interEnd += n;
            int1 += n;
        }
        if (pars.overlaps % 4 > 1) {
            std::cout << "    block/block intersections\n";
            const label n0 = static_cast<label>(obstacles.size());
            volSubtract += blockOverlap(obstacles, 0, nOrig, 1.0, pars);
            const label n = static_cast<label>(obstacles.size()) - n0;
            interEnd += n;
            int2 += n;
        }
        if (pars.overlaps % 8 > 3) {
            std::cout << "    triple intersections\n";
            const label n0 = static_cast<label>(obstacles.size());
            volSubtract += blockOverlap(obstacles, interBegin, interEnd, 1.0 / 3.0, pars);
            const label n = static_cast<label>(obstacles.size()) - n0;
            interEnd += n;
            int3 += n;
        }
        Arrays arr;
        arr.reset(blk, pars);
        std::cout << "Apply blockage\n";
        if (nOrig) {
            std::cout << "    negative blocks: " << nOrig << "\n";
            for (label i = 0; i < nOrig; ++i) arr.addBlockage(obstacles[static_cast<std::size_t>(i)], patches, -1);
        }
        if (interEnd > interBegin) {
            std::cout << "    blocks " << (interEnd - interBegin) << "\n";
            for (label i = interBegin; i < interEnd; ++i)
                arr.addBlockage(obstacles[static_cast<std::size_t>(i)], patches, 0);
        }
        if (nOrig) {
            std::cout << "    positive blocks: " << nOrig << "\n";
            for (label i = 0; i < nOrig; ++i) arr.addBlockage(obstacles[static_cast<std::size_t>(i)], patches, 1);
        }
        if (!cylinders.empty()) {
            std::cout << "    cylinders: " << cylinders.size() << "\n";
            for (const Obstacle& o : cylinders) arr.addCylinder(o);
        }
        arr.summary(prec);

        const PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(caseDir), nullptr, false);
        io::TimeDir start{control.startTime, io::timeName(control.startTime, control)};
        if (!io::listTimes(caseDir).empty()) start = io::startTimeDir(caseDir, control);
        std::cout << "Create polyMesh for time = " << start.name << "\n\n";
        const MeshIndex mi = classifyMesh(mesh, blk, pars.gridPointTol, prec);
        calculateAndWrite(arr, mi, mesh, fs::path(caseDir), patches);

        auto w6 = [](label n) {
            std::string s = std::to_string(n);
            return std::string(s.size() < 6 ? 6 - s.size() : 0, ' ') + s;
        };
        std::cout << "\n"
                  << w6(nOrig) << " blocks and " << cylinders.size() << " cylinders/diagonal blocks\n"
                  << w6(int2) << " intersections amongst blocks\n"
                  << w6(int1) << " intersections between blocks and cyl/beams\n"
                  << w6(int1) << "/3 triple intersections\n"  // v1912 prints the block/cylinder count here
                  << "Volume of obstacles read in: " << fmtNum(volObstacles, prec)
                  << ", volume of intersections: " << fmtNum(volSubtract, prec) << "\n\nAfter corrections:\n";
        arr.summary(prec);
        std::cout << "\n\nEnd\n\n";
        return 0;
    } catch (const std::exception& e) {
        std::cout.flush();
        std::cerr << "--> VelaCFD FATAL ERROR (vela PDRsetFields):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

}  // namespace vela::utilities
