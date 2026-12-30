// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela createNonConformalCouples`: OpenFOAM 13's createNonConformalCouples
// (serial, stationary meshes). Adds a nonConformalCyclic (or, between
// regions, nonConformalMappedWall) pair and the nonConformalError patches
// for each couple, intersects the original patches (non_conformal13.cpp),
// stitches each region's mesh to check it and writes the boundaries and
// the polyFaces of the non-conformal patches (and, with -fields, the fields).
#include "vela/utilities/create_non_conformal_couples.hpp"

#include <fstream>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

#include "field_files.hpp"
#include "non_conformal13.hpp"
#include "poly_faces.hpp"
#include "primitive_patch.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"
#include "vela/io/file_handler.hpp"
#include "vela/utilities/foam_hash.hpp"
#include "vela/utilities/per_processor.hpp"
#include "vela/utilities/reconstruct_par_mesh.hpp"

namespace vela::utilities {

#ifdef VELA_SINGLE_PRECISION

// The patch intersection reproduces OpenFOAM 13's double-precision geometry
// bit for bit; with a float scalar it cannot.
int runCreateNonConformalCouples(const std::vector<std::string>&) {
    std::cerr << "--> VelaCFD FATAL ERROR (vela createNonConformalCouples):\n"
              << "createNonConformalCouples is not supported in single-precision builds (VELA_SINGLE_PRECISION); "
                 "use a double-precision build\n";
    return 2;
}

std::string nonConformalStitchLog13(const std::string& caseDir, const std::string& regionPath,
                                    const std::string& timeName, int, const std::string& tool) {
    const std::string pmDir = io::meshInstanceDir(caseDir, regionPath, timeName);
    for (const auto& [pn, d] : io::readNamedDictListFile(pmDir + "/boundary"))
        if (d.get<std::string>("type").rfind("nonConformal", 0) == 0)
            io::refuse(tool, "non-conformal couples in single-precision builds (VELA_SINGLE_PRECISION)");
    return {};
}

#else

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "createNonConformalCouples";

using nc13::Couple;
using nc13::Part;
using nc13::V3;

// One nonConformalCyclic couple: its original patches, their primitive
// patches and their intersection.
struct NcCouple {
    // Owner side 0, neighbour side 1: region and original patch.
    std::array<std::size_t, 2> region{};
    std::array<label, 2> patch{-1, -1};
    bool mapped = false;  // nonConformalMappedWall (else nonConformalCyclic)
    nc13::Patch src, tgt;
    nc13::Intersection ict;
    bool intersected = false;
    // The non-conformal patches' faces: poly face, area, centre.
    std::array<std::vector<label>, 2> faces;
    std::array<std::vector<V3>, 2> ncSf, ncCf;
};

// A non-conformal patch of a region: couple k, side.
using NcPatch = std::pair<std::size_t, int>;

std::uint64_t edgeKey(label a, label b) {
    if (a > b) std::swap(a, b);
    return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(a)) << 32) | static_cast<std::uint32_t>(b);
}

// face::edgeDirection: 1 when the face runs a -> b, -1 when b -> a, else 0.
int edgeDirection(const label* f, label n, label a, label b) {
    for (label i = 0; i < n; ++i) {
        const label prev = f[(i + n - 1) % n], next = f[(i + 1) % n];
        if (f[i] == a) {
            if (prev == b) return -1;
            if (next == b) return 1;
            return 0;
        }
        if (f[i] == b) {
            if (prev == a) return 1;
            if (next == a) return -1;
            return 0;
        }
    }
    return 0;
}

// edge::compare.
int compareEdges(label a0, label a1, label b0, label b1) {
    if (a0 == b0 && a1 == b1) return 1;
    if (a0 == b1 && a1 == b0) return -1;
    return 0;
}

struct Stats {
    double min = 0, average = 0, max = 0;
};
Stats stats(const std::vector<double>& v) {
    Stats s;
    if (v.empty()) return s;
    s.min = s.max = v[0];
    double sum = 0;
    for (double x : v) {
        s.min = std::min(s.min, x);
        s.max = std::max(s.max, x);
        sum += x;
    }
    s.average = sum / static_cast<double>(v.size());
    return s;
}

// A couple as createNonConformalCouples reads it.
struct CoupleSpec {
    std::array<std::string, 2> regions, patches, names;
    bool mapped = false;  // nonConformalMappedWall
    // Per side: the patch fields of the new patch (fields only).
    std::array<io::Dictionary, 2> patchFields;
    std::string moveUpdate = "always";
    // cyclicTransform: none, rotational (axis normalised, angle in radians)
    // or translational.
    std::string transformType = "none";
    V3 axis{}, centre{}, separation{};
    double angle = 0;
};

constexpr double kPi = 3.14159265358979323846;
// unitDegrees: degrees -> radians multiplies by pi/180.
constexpr double kDegToRad = kPi / 180;

std::string numberText(double v, int precision) {
    std::ostringstream os;
    os << std::setprecision(precision) << v;
    return os.str();
}
std::string vectorText(const V3& v, int precision) {
    return "(" + numberText(v.x, precision) + " " + numberText(v.y, precision) + " " + numberText(v.z, precision) + ")";
}

// cyclicTransform::write entries (precision 16) for side `owner`, whose
// transform is the couple's (owner) or its inverse.
std::vector<std::pair<std::string, std::string> > transformEntries(const CoupleSpec& c, bool owner) {
    std::vector<std::pair<std::string, std::string> > e = {{"transformType", c.transformType}};
    if (c.transformType == "rotational") {
        e.emplace_back("rotationAxis", vectorText(c.axis, 16));
        e.emplace_back("rotationCentre", vectorText(c.centre, 16));
        e.emplace_back("rotationAngle", numberText((owner ? c.angle : -c.angle) / kDegToRad, 16));
    } else if (c.transformType == "translational") {
        e.emplace_back("separation", vectorText(owner ? c.separation : -c.separation, 16));
    }
    return e;
}

// cyclicTransform::str: the transformation in the intersection log.
std::string transformStr(const CoupleSpec& c) {
    if (c.transformType == "rotational")
        return "axis=" + vectorText(c.axis, 6) + ", centre=" + vectorText(c.centre, 6) +
               ", angle=" + numberText(c.angle / kDegToRad, 6);
    if (c.transformType == "translational") return "separation=" + vectorText(c.separation, 6);
    return "";
}

nc13::Transformer transformerOf(const CoupleSpec& c) {
    if (c.transformType == "rotational") return nc13::rotationTransformer(c.axis, c.centre, c.angle);
    if (c.transformType == "translational") return nc13::translationTransformer(c.separation);
    return {};
}

std::string wordOf(const io::Dictionary& d, const std::string& key, const std::string& where) {
    const io::TokenList& t = d.lookupStream(key);
    if (t.size() != 1 || !t[0].isWord()) throw std::runtime_error(where + ": " + key + " is not a word");
    return t[0].text;
}

V3 vectorOf(const io::Dictionary& d, const std::string& key, const std::string& where) {
    std::vector<double> v;
    for (const io::Token& t : d.lookupStream(key)) {
        if (t.isPunct('(') || t.isPunct(')')) continue;
        if (t.isLabel())
            v.push_back(static_cast<double>(t.labelValue));
        else if (t.type == io::Token::Type::Scalar)
            v.push_back(t.scalarValue);
        else
            throw std::runtime_error(where + ": " + key + " is not a vector");
    }
    if (v.size() != 3) throw std::runtime_error(where + ": " + key + " is not a vector");
    return V3{v[0], v[1], v[2]};
}

double scalarOf(const io::Dictionary& d, const std::string& key, const std::string& where) {
    const io::TokenList& t = d.lookupStream(key);
    if (t.size() != 1 || !(t[0].isLabel() || t[0].type == io::Token::Type::Scalar))
        io::refuse(kTool, where + ": " + key + " with units or an expression");
    return t[0].isLabel() ? static_cast<double>(t[0].labelValue) : t[0].scalarValue;
}

std::array<std::string, 2> wordPair(const io::Dictionary& d, const std::string& key, const std::string& where) {
    std::vector<std::string> w;
    for (const io::Token& t : d.lookupStream(key))
        if (t.isWord()) w.push_back(t.text);
    if (w.size() != 2) throw std::runtime_error(where + ": " + key + " is not a pair of words");
    return {w[0], w[1]};
}

// createNonConformalCouplesDict: the nonConformalCouples sub-dictionary
// (or the top level), one couple per dictionary entry, in order. Refuses
// what is not ported: transformed mapped walls, per-patch settings beyond
// moveUpdate. `fields`: the dictionary's fields switch.
std::vector<CoupleSpec> readCoupleSpecs(const io::Dictionary& top, const std::string& path,
                                        const std::string& regionName, bool& fields) {
    fields = top.getOrDefault<bool>("fields", false);
    const io::Dictionary& couples = top.isDict("nonConformalCouples") ? *top.findDict("nonConformalCouples") : top;
    std::vector<CoupleSpec> specs;
    for (const io::Entry* e : couples.entries()) {
        if (!e->isDict()) continue;
        const io::Dictionary& d = e->dict();
        const std::string where = path + ": " + e->keyword();
        CoupleSpec c;
        for (const std::string& k : d.keys()) {
            if (k == "patches" || k == "owner" || k == "neighbour" || k == "names" || k == "moveUpdate" ||
                k == "region" || k == "regions" || k == "type")
                continue;
            if (k == "transform" || k == "transformType" || k == "rotationAxis" || k == "rotationCentre" ||
                k == "rotationAngle" || k == "separation" || k == "separationVector")
                continue;
            io::refuse(kTool, where + ": the " + k + " entry");
        }
        if (d.found("region") && d.found("regions"))
            throw std::runtime_error(where +
                                     ": Regions should be specified either by a \"region\" entry with a "
                                     "single region name (for in-region cyclics), or by a \"regions\" "
                                     "entry with a pair of names (for inter-region mapped walls)");
        const bool havePatches = d.found("patches");
        if (havePatches == (d.found("owner") || d.found("neighbour")))
            throw std::runtime_error(where +
                                     ": Patches should be specified with either a single \"patches\" entry "
                                     "with a pair of patch names, or with two sub-dictionaries named "
                                     "\"owner\" and \"neighbour\"");
        if (havePatches) {
            c.regions = d.found("region")
                            ? std::array<std::string, 2>{wordOf(d, "region", where), wordOf(d, "region", where)}
                        : d.found("regions") ? wordPair(d, "regions", where)
                                             : std::array<std::string, 2>{regionName, regionName};
            c.patches = wordPair(d, "patches", where);
            c.names = d.found("names") ? wordPair(d, "names", where)
                                       : std::array<std::string, 2>{e->keyword() + "_on_" + c.patches[0],
                                                                    e->keyword() + "_on_" + c.patches[1]};
        } else {
            for (int side = 0; side < 2; ++side) {
                const io::Dictionary* sd = d.findDict(side == 0 ? "owner" : "neighbour");
                if (!sd)
                    throw std::runtime_error(where + ": no " + (side == 0 ? "owner" : "neighbour") + " dictionary");
                for (const std::string& k : sd->keys())
                    if (k != "patch" && k != "name" && k != "region" && k != "patchFields")
                        io::refuse(kTool, where + ": the " + k + " entry of a couple side");
                c.regions[static_cast<std::size_t>(side)] =
                    sd->found("region") ? wordOf(*sd, "region", where) : regionName;
                c.patches[static_cast<std::size_t>(side)] = wordOf(*sd, "patch", where);
                if (const io::Dictionary* pf = sd->findDict("patchFields"))
                    c.patchFields[static_cast<std::size_t>(side)] = *pf;
            }
            for (int side = 0; side < 2; ++side) {
                const io::Dictionary* sd = d.findDict(side == 0 ? "owner" : "neighbour");
                c.names[static_cast<std::size_t>(side)] =
                    sd->found("name") ? wordOf(*sd, "name", where)
                                      : e->keyword() + "_on_" + c.patches[static_cast<std::size_t>(side)];
            }
        }
        // cyclicTransform(dict, true): transformType (or transform), none by default.
        {
            const char* tk = d.found("transformType") ? "transformType" : d.found("transform") ? "transform" : nullptr;
            c.transformType = tk ? wordOf(d, tk, where) : "none";
            if (c.transformType == "rotational") {
                c.axis = nc13::normalised(vectorOf(d, "rotationAxis", where));
                c.centre = vectorOf(d, "rotationCentre", where);
                if (!d.found("rotationAngle")) io::refuse(kTool, where + ": a rotation without rotationAngle");
                c.angle = scalarOf(d, "rotationAngle", where) * kDegToRad;
            } else if (c.transformType == "translational") {
                const char* sk = d.found("separation") ? "separation" : "separationVector";
                if (!d.found(sk)) io::refuse(kTool, where + ": a translation without separation");
                c.separation = vectorOf(d, sk, where);
            } else if (c.transformType != "none") {
                io::refuse(kTool, where + ": transformType " + c.transformType);
            }
        }
        {
            const std::string type = d.found("type")                ? wordOf(d, "type", where)
                                     : c.regions[0] == c.regions[1] ? "nonConformalCyclic"
                                                                    : "nonConformalMappedWall";
            if (type != "nonConformalCyclic" && type != "nonConformalMappedWall")
                io::refuse(kTool, where + ": couple type " + type);
            c.mapped = type == "nonConformalMappedWall";
            if (!c.mapped && c.regions[0] != c.regions[1])
                throw std::runtime_error(where + ": a nonConformalCyclic between regions");
            if (c.mapped && c.transformType != "none")
                io::refuse(kTool, where + ": a transformed nonConformalMappedWall");
            if (c.mapped && d.found("moveUpdate")) io::refuse(kTool, where + ": moveUpdate of a mapped wall");
        }
        if (d.found("moveUpdate")) {
            c.moveUpdate = wordOf(d, "moveUpdate", where);
            if (c.moveUpdate != "always" && c.moveUpdate != "detect" && c.moveUpdate != "never")
                throw std::runtime_error(where + ": unknown moveUpdate " + c.moveUpdate);
        }
        specs.push_back(c);
    }
    return specs;
}

// syncTools across the region's cyclic patches (single process): the
// coupled patch (all cyclic faces, patch order), each coupled point's and
// edge's copies on the other side with the transformation that brings the
// copy's values to it. A value syncs as globalMeshData::syncData does: the
// copy with the lowest coupled-patch index (the master) combines its own
// value with the others' (transformed), every copy takes the result back.
struct CyclicSync {
    nc13::Patch cpp;
    std::unordered_map<label, label> cppPointOf;         // mesh point -> coupled point
    std::unordered_map<std::uint64_t, label> cppEdgeOf;  // mesh edge -> coupled edge
    std::vector<nc13::Transformer> transforms;           // per pair: neighbour side -> owner side
    // Per coupled point/edge: the other copies (index, transform, forward:
    // the copy is on the neighbour side, its values reach this one by the
    // transform, else by its inverse).
    struct Copy {
        label index;
        std::size_t transform;
        bool forward;
    };
    std::vector<std::vector<Copy> > pointCopies, edgeCopies;
    bool empty() const { return cpp.size() == 0; }

    template <class T, class Combine, class Transform>
    void sync(std::vector<T>& vals, const std::vector<std::vector<Copy> >& copies, Combine cop, Transform top) const {
        const std::vector<T> orig = vals;
        for (std::size_t i = 0; i < copies.size(); ++i) {
            if (copies[i].empty()) continue;
            bool master = true;
            for (const Copy& c : copies[i]) master = master && c.index > static_cast<label>(i);
            if (!master) continue;
            T elem = orig[i];
            std::vector<Copy> sorted = copies[i];
            std::sort(sorted.begin(), sorted.end(), [](const Copy& a, const Copy& b) { return a.index < b.index; });
            for (const Copy& c : sorted) {
                T v = orig[static_cast<std::size_t>(c.index)];
                top(v, transforms[c.transform], c.forward);
                cop(elem, v);
            }
            vals[i] = elem;
            for (const Copy& c : sorted) {
                T v = elem;
                top(v, transforms[c.transform], !c.forward);
                vals[static_cast<std::size_t>(c.index)] = v;
            }
        }
    }
};

CyclicSync cyclicSync(const PolyMesh& mesh, const std::vector<V3>& pts, const std::vector<std::string>& types,
                      const std::vector<io::PatchInfo>& infos) {
    CyclicSync cs;
    std::vector<std::vector<label> > faces;
    std::vector<std::pair<label, label> > pairs;  // owner, neighbour patch
    for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
        if (types[p] == "processor" || types[p] == "processorCyclic" || types[p] == "cyclicAMI" ||
            types[p] == "cyclicACMI")
            io::refuse(kTool, "original patches next to " + types[p] + " patches");
        if (types[p] != "cyclic" && types[p] != "cyclicSlip") continue;
        const Patch& pp = mesh.patches[p];
        for (label f = pp.start; f < pp.start + pp.size; ++f)
            faces.emplace_back(mesh.face(f), mesh.face(f) + mesh.faceSize(f));
        const std::string nbr = infos[p].dict.getOrDefault<std::string>("neighbourPatch", "");
        for (std::size_t q = p + 1; q < mesh.patches.size(); ++q)
            if (mesh.patches[q].name == nbr) pairs.emplace_back(static_cast<label>(p), static_cast<label>(q));
    }
    if (faces.empty()) return cs;
    cs.cpp = nc13::makePatch(faces, pts);
    for (std::size_t i = 0; i < cs.cpp.meshPoints.size(); ++i)
        cs.cppPointOf[cs.cpp.meshPoints[i]] = static_cast<label>(i);
    for (std::size_t e = 0; e < cs.cpp.edges.size(); ++e)
        cs.cppEdgeOf[edgeKey(cs.cpp.meshPoints[static_cast<std::size_t>(cs.cpp.edges[e][0])],
                             cs.cpp.meshPoints[static_cast<std::size_t>(cs.cpp.edges[e][1])])] = static_cast<label>(e);
    cs.pointCopies.assign(cs.cpp.meshPoints.size(), {});
    cs.edgeCopies.assign(cs.cpp.edges.size(), {});
    for (const auto& [a, b] : pairs) {
        const Patch& pa = mesh.patches[static_cast<std::size_t>(a)];
        const Patch& pb = mesh.patches[static_cast<std::size_t>(b)];
        if (pa.size != pb.size)
            throw std::runtime_error("cyclic patches " + pa.name + " and " + pb.name + " differ in size");
        // The transformation taking the neighbour's points onto the owner's
        // (the owner's cyclicTransform or its inverse, whichever fits).
        const io::Dictionary& d = infos[static_cast<std::size_t>(a)].dict;
        const std::string tt = d.getOrDefault<std::string>("transformType", "none");
        nc13::Transformer tr;
        if (tt == "rotational") {
            auto vec = [&](const char* k) {
                const auto v = d.get<std::vector<double> >(k);
                return V3{v.at(0), v.at(1), v.at(2)};
            };
            const double ang = d.get<double>("rotationAngle") * kDegToRad;
            const nc13::Transformer t1 = nc13::rotationTransformer(vec("rotationAxis"), vec("rotationCentre"), ang);
            const nc13::Transformer t2 = nc13::rotationTransformer(vec("rotationAxis"), vec("rotationCentre"), -ang);
            double e1 = 0, e2 = 0;
            for (label i = 0; i < pa.size; ++i) {
                const label fa = pa.start + i, fb = pb.start + i;
                const label n = mesh.faceSize(fa);
                for (label k = 0; k < n; ++k) {
                    const V3& xa = pts[static_cast<std::size_t>(mesh.face(fa)[k])];
                    const V3& xb = pts[static_cast<std::size_t>(mesh.face(fb)[(n - k) % n])];
                    e1 = std::max(e1, nc13::mag(t1.transformPosition(xb) - xa));
                    e2 = std::max(e2, nc13::mag(t2.transformPosition(xb) - xa));
                }
            }
            tr = e1 <= e2 ? t1 : t2;
        } else if (tt == "translational") {
            io::refuse(kTool, "original patches next to a translational cyclic");
        } else {
            io::refuse(kTool, "original patches next to a cyclic of transformType " + tt);
        }
        const std::size_t ti = cs.transforms.size();
        cs.transforms.push_back(tr);
        // Face i of the owner matches face i of the neighbour, the points in
        // reverse order from the first.
        std::map<std::pair<label, label>, char> seen;
        for (label i = 0; i < pa.size; ++i) {
            const label fa = pa.start + i, fb = pb.start + i;
            const label n = mesh.faceSize(fa);
            if (mesh.faceSize(fb) != n) throw std::runtime_error("cyclic faces differ in size");
            for (label k = 0; k < n; ++k) {
                const label qa = cs.cppPointOf.at(mesh.face(fa)[k]);
                const label qb = cs.cppPointOf.at(mesh.face(fb)[(n - k) % n]);
                if (qa == qb) io::refuse(kTool, "a cyclic point that is its own image");
                if (seen.emplace(std::make_pair(qa, qb), 1).second) {
                    cs.pointCopies[static_cast<std::size_t>(qa)].push_back({qb, ti, true});
                    cs.pointCopies[static_cast<std::size_t>(qb)].push_back({qa, ti, false});
                }
                const label ka = (k + 1) % n, kb = (n - ka) % n;
                const label ea = cs.cppEdgeOf.at(edgeKey(mesh.face(fa)[k], mesh.face(fa)[ka]));
                const label eb = cs.cppEdgeOf.at(edgeKey(mesh.face(fb)[(n - k) % n], mesh.face(fb)[kb]));
                if (seen.emplace(std::make_pair(-1 - ea, eb), 1).second) {
                    cs.edgeCopies[static_cast<std::size_t>(ea)].push_back({eb, ti, true});
                    cs.edgeCopies[static_cast<std::size_t>(eb)].push_back({ea, ti, false});
                }
            }
        }
    }
    for (const auto& v : cs.pointCopies)
        if (v.size() > 1) io::refuse(kTool, "a point coupled to more than one cyclic image");
    for (const auto& v : cs.edgeCopies)
        if (v.size() > 1) io::refuse(kTool, "an edge coupled to more than one cyclic image");
    return cs;
}

// fvMeshStitcher::connect (stationary, single process): the stitched face
// areas and centres, then OpenFOAM 13's openness and projected volume
// fraction lines.
void stitch(const PolyMesh& mesh, const std::vector<V3>& pts, const std::vector<std::string>& types,
            std::vector<NcCouple>& couples, const std::vector<NcPatch>& ncPatches, const std::vector<label>& ownerOrig,
            const std::vector<label>& allOrig, const CyclicSync& cs, std::ostream& log) {
    const label nF = mesh.nFaces(), nIF = mesh.nInternalFaces(), nC = mesh.nCells;
    std::vector<V3> fA(static_cast<std::size_t>(nF)), fC(static_cast<std::size_t>(nF));
    for (label f = 0; f < nF; ++f) {
        std::vector<V3> ps;
        for (label i = 0; i < mesh.faceSize(f); ++i) ps.push_back(pts[static_cast<std::size_t>(mesh.face(f)[i])]);
        nc13::faceAreaAndCentre(ps, fA[static_cast<std::size_t>(f)], fC[static_cast<std::size_t>(f)]);
    }
    // primitiveMesh::makeCellCentresAndVols (volumes only).
    std::vector<double> V(static_cast<std::size_t>(nC), 0.0);
    {
        std::vector<V3> cEst(static_cast<std::size_t>(nC));
        std::vector<label> nCF(static_cast<std::size_t>(nC), 0);
        for (label f = 0; f < nF; ++f) {
            cEst[static_cast<std::size_t>(mesh.owner[f])] += fC[static_cast<std::size_t>(f)];
            ++nCF[static_cast<std::size_t>(mesh.owner[f])];
        }
        for (label f = 0; f < nIF; ++f) {
            cEst[static_cast<std::size_t>(mesh.neighbour[f])] += fC[static_cast<std::size_t>(f)];
            ++nCF[static_cast<std::size_t>(mesh.neighbour[f])];
        }
        for (label c = 0; c < nC; ++c)
            cEst[static_cast<std::size_t>(c)] =
                cEst[static_cast<std::size_t>(c)] / static_cast<double>(nCF[static_cast<std::size_t>(c)]);
        for (label f = 0; f < nF; ++f) {
            const std::size_t o = static_cast<std::size_t>(mesh.owner[f]);
            V[o] += dot(fA[static_cast<std::size_t>(f)], fC[static_cast<std::size_t>(f)] - cEst[o]);
        }
        for (label f = 0; f < nIF; ++f) {
            const std::size_t n = static_cast<std::size_t>(mesh.neighbour[f]);
            V[n] += dot(fA[static_cast<std::size_t>(f)], cEst[n] - fC[static_cast<std::size_t>(f)]);
        }
        for (double& v : V) v *= (1.0 / 3.0);
    }
    std::vector<V3> Sf = fA, Cf = fC;
    auto addTo = [&](label f, const Part& p) {
        Part q(Sf[static_cast<std::size_t>(f)], Cf[static_cast<std::size_t>(f)]);
        q += p;
        Sf[static_cast<std::size_t>(f)] = q.area;
        Cf[static_cast<std::size_t>(f)] = q.centre;
    };

    // The boundary of the owner original patches.
    std::vector<std::vector<label> > obFaces;
    for (label p : ownerOrig) {
        const Patch& pp = mesh.patches[static_cast<std::size_t>(p)];
        for (label f = pp.start; f < pp.start + pp.size; ++f)
            obFaces.emplace_back(mesh.face(f), mesh.face(f) + mesh.faceSize(f));
    }
    const nc13::Patch ob = nc13::makePatch(obFaces, pts);
    std::unordered_map<std::uint64_t, label> obEdgeOf;
    for (std::size_t e = 0; e < ob.edges.size(); ++e)
        obEdgeOf[edgeKey(ob.meshPoints[static_cast<std::size_t>(ob.edges[e][0])],
                         ob.meshPoints[static_cast<std::size_t>(ob.edges[e][1])])] = static_cast<label>(e);
    auto obMeshEdge = [&](label e) {
        const auto& ed = ob.edges[static_cast<std::size_t>(e)];
        return std::array<label, 2>{ob.meshPoints[static_cast<std::size_t>(ed[0])],
                                    ob.meshPoints[static_cast<std::size_t>(ed[1])]};
    };
    // Per owner original patch: its patch and edge parts.
    std::map<label, const nc13::Patch*> ownerPatch;
    std::map<label, std::vector<Part> > patchEdgeParts;
    for (const auto& [k, side] : ncPatches) {
        const NcCouple& c = couples[k];
        if (side != 0 || ownerPatch.count(c.patch[0])) continue;
        ownerPatch[c.patch[0]] = &c.src;
        patchEdgeParts[c.patch[0]].assign(c.src.edges.size(), Part());
    }
    auto patchEdgeObEdge = [&](const nc13::Patch& pp, std::size_t e, int& sign) {
        const label a = pp.meshPoints[static_cast<std::size_t>(pp.edges[e][0])];
        const label b = pp.meshPoints[static_cast<std::size_t>(pp.edges[e][1])];
        const label obe = obEdgeOf.at(edgeKey(a, b));
        const auto me = obMeshEdge(obe);
        sign = compareEdges(a, b, me[0], me[1]);
        return obe;
    };

    // intersectNonConformalCyclic / intersectNonConformalMappedWall, in
    // patch order.
    for (const auto& [k, side] : ncPatches) {
        NcCouple& c = couples[k];
        {
            const bool owner = side == 0;
            const auto& faceOther = owner ? c.ict.srcLocalTgtFaces : c.ict.tgtLocalSrcFaces;
            const auto& cpls = owner ? c.ict.srcCouples : c.ict.tgtCouples;
            std::vector<std::array<label, 3> > idx;
            for (std::size_t f = 0; f < faceOther.size(); ++f)
                for (std::size_t i = 0; i < faceOther[f].size(); ++i) {
                    std::array<label, 3> x{static_cast<label>(f), faceOther[f][i], static_cast<label>(i + 1)};
                    if (!owner) std::swap(x[0], x[1]);
                    idx.push_back(x);
                }
            std::sort(idx.begin(), idx.end());
            const label start = mesh.patches[static_cast<std::size_t>(c.patch[static_cast<std::size_t>(side)])].start;
            auto& faces = c.faces[static_cast<std::size_t>(side)];
            auto& ncSf = c.ncSf[static_cast<std::size_t>(side)];
            auto& ncCf = c.ncCf[static_cast<std::size_t>(side)];
            for (const auto& x : idx) {
                const label origFacei = x[owner ? 0 : 1];
                const Couple& cp = cpls[static_cast<std::size_t>(origFacei)][static_cast<std::size_t>(x[2] - 1)];
                const Part& pThis = cp;
                const Part& pOther = owner ? cp.nbr : static_cast<const Part&>(cp);
                Part origP(Sf[static_cast<std::size_t>(origFacei + start)],
                           Cf[static_cast<std::size_t>(origFacei + start)]);
                origP -= pThis;
                Sf[static_cast<std::size_t>(origFacei + start)] = origP.area;
                Cf[static_cast<std::size_t>(origFacei + start)] = origP.centre;
                faces.push_back(origFacei + start);
                ncSf.push_back(pOther.area);
                ncCf.push_back(pOther.centre);
            }
            if (owner) {
                for (std::size_t f = 0; f < c.ict.srcErrorParts.size(); ++f)
                    addTo(static_cast<label>(f) + start, c.ict.srcErrorParts[f]);
                auto& pep = patchEdgeParts[c.patch[0]];
                for (std::size_t e = 0; e < c.ict.srcEdgeParts.size(); ++e) pep[e] += c.ict.srcEdgeParts[e];
            }
        }
    }

    // calculateOwnerOrigBoundaryEdgeParts (single process: the parts summed
    // in the boundary edge's direction, the area averaged).
    std::vector<label> obN(ob.edges.size(), 0);
    std::vector<Part> obParts(ob.edges.size());
    for (label p : ownerOrig) {
        const nc13::Patch& pp = *ownerPatch[p];
        const auto& pep = patchEdgeParts[p];
        for (std::size_t e = 0; e < pep.size(); ++e) {
            int sign = 0;
            const label obe = patchEdgeObEdge(pp, e, sign);
            ++obN[static_cast<std::size_t>(obe)];
            obParts[static_cast<std::size_t>(obe)] += sign > 0 ? pep[e] : -pep[e];
        }
    }
    // The boundary's point indices (the lowest over cyclic copies) orient
    // its edges; the counts and parts sum over the edges' cyclic copies.
    std::vector<label> obPointIndex(ob.meshPoints.size());
    for (std::size_t i = 0; i < obPointIndex.size(); ++i) obPointIndex[i] = static_cast<label>(i);
    std::vector<label> obEdgeCpp(ob.edges.size(), -1);
    if (!cs.empty()) {
        std::vector<label> cppIdx(cs.cpp.meshPoints.size(), std::numeric_limits<label>::max());
        for (std::size_t i = 0; i < obPointIndex.size(); ++i)
            if (auto it = cs.cppPointOf.find(ob.meshPoints[i]); it != cs.cppPointOf.end())
                cppIdx[static_cast<std::size_t>(it->second)] = obPointIndex[i];
        cs.sync(
            cppIdx, cs.pointCopies, [](label& a, label b) { a = std::min(a, b); },
            [](label&, const nc13::Transformer&, bool) {});
        for (std::size_t i = 0; i < obPointIndex.size(); ++i)
            if (auto it = cs.cppPointOf.find(ob.meshPoints[i]); it != cs.cppPointOf.end())
                obPointIndex[i] = cppIdx[static_cast<std::size_t>(it->second)];
        for (std::size_t e = 0; e < ob.edges.size(); ++e) {
            const auto me = obMeshEdge(static_cast<label>(e));
            if (auto it = cs.cppEdgeOf.find(edgeKey(me[0], me[1])); it != cs.cppEdgeOf.end()) obEdgeCpp[e] = it->second;
        }
    }
    auto obFlip = [&](std::size_t e) {
        return obPointIndex[static_cast<std::size_t>(ob.edges[e][0])] >
               obPointIndex[static_cast<std::size_t>(ob.edges[e][1])];
    };
    for (std::size_t e = 0; e < obParts.size(); ++e)
        if (obFlip(e)) obParts[e] = -obParts[e];
    auto partTransform = [](Part& p, const nc13::Transformer& t, bool forward) {
        if (dot(p.area, p.area) == 0) return;
        if (forward) {
            p.area = t.rotates ? t.dotT(p.area) : p.area;
            p.centre = t.transformPosition(p.centre);
        } else {
            p.area = t.invTransform(p.area);
            p.centre = t.invTransformPosition(p.centre);
        }
    };
    if (!cs.empty()) {
        std::vector<label> cppN(cs.cpp.edges.size(), 0);
        std::vector<Part> cppP(cs.cpp.edges.size());
        for (std::size_t e = 0; e < ob.edges.size(); ++e)
            if (obEdgeCpp[e] >= 0) {
                cppN[static_cast<std::size_t>(obEdgeCpp[e])] = obN[e];
                cppP[static_cast<std::size_t>(obEdgeCpp[e])] = obParts[e];
            }
        cs.sync(cppN, cs.edgeCopies, [](label& a, label b) { a += b; }, [](label&, const nc13::Transformer&, bool) {});
        cs.sync(cppP, cs.edgeCopies, [](Part& a, const Part& b) { a += b; }, partTransform);
        for (std::size_t e = 0; e < ob.edges.size(); ++e)
            if (obEdgeCpp[e] >= 0) {
                obN[e] = cppN[static_cast<std::size_t>(obEdgeCpp[e])];
                obParts[e] = cppP[static_cast<std::size_t>(obEdgeCpp[e])];
            }
    }
    for (std::size_t e = 0; e < obParts.size(); ++e) {
        if (obN[e] != 0) obParts[e].area = obParts[e].area / static_cast<double>(obN[e]);
        if (obFlip(e)) obParts[e] = -obParts[e];
    }
    // The error of each patch edge goes to its faces.
    for (label p : ownerOrig) {
        const nc13::Patch& pp = *ownerPatch[p];
        const label start = mesh.patches[static_cast<std::size_t>(p)].start;
        const auto& pep = patchEdgeParts[p];
        for (std::size_t e = 0; e < pep.size(); ++e) {
            int sign = 0;
            const label obe = patchEdgeObEdge(pp, e, sign);
            Part errorP = pep[e];
            errorP -= sign > 0 ? obParts[static_cast<std::size_t>(obe)] : -obParts[static_cast<std::size_t>(obe)];
            for (label pf : pp.edgeFaces[e]) {
                const auto& lf = pp.localFaces[static_cast<std::size_t>(pf)];
                const int s = edgeDirection(lf.data(), static_cast<label>(lf.size()), pp.edges[e][0], pp.edges[e][1]);
                addTo(pf + start, s > 0 ? errorP : -errorP);
            }
        }
    }
    // applyOwnerOrigBoundaryEdgeParts.
    {
        std::vector<char> isOwnerOrig(mesh.patches.size(), 0);
        for (label p : ownerOrig) isOwnerOrig[static_cast<std::size_t>(p)] = 1;
        std::unordered_map<label, std::vector<label> > pointFaces;
        for (label q : ob.meshPoints) pointFaces[q];
        for (label f = 0; f < nF; ++f)
            for (label i = 0; i < mesh.faceSize(f); ++i) {
                auto it = pointFaces.find(mesh.face(f)[i]);
                if (it != pointFaces.end()) it->second.push_back(f);
            }
        auto isOrig = [&](label f) {
            if (f < nIF) return false;
            return isOwnerOrig[static_cast<std::size_t>(mesh.whichPatch(f))] != 0;
        };
        // Each edge's original faces, counted over its cyclic copies.
        std::vector<std::vector<label> > obEdgeFaces(ob.edges.size());
        std::vector<label> obNOrig(ob.edges.size(), 0);
        for (std::size_t e = 0; e < ob.edges.size(); ++e) {
            const auto me = obMeshEdge(static_cast<label>(e));
            for (label f : pointFaces[me[0]]) {
                const auto& fb = pointFaces[me[1]];
                if (std::find(fb.begin(), fb.end(), f) == fb.end()) continue;
                if (edgeDirection(mesh.face(f), mesh.faceSize(f), me[0], me[1]) != 0) obEdgeFaces[e].push_back(f);
            }
            for (label f : obEdgeFaces[e]) obNOrig[e] += isOrig(f) ? 1 : 0;
        }
        if (!cs.empty()) {
            std::vector<label> cppN(cs.cpp.edges.size(), 0);
            for (std::size_t e = 0; e < ob.edges.size(); ++e)
                if (obEdgeCpp[e] >= 0) cppN[static_cast<std::size_t>(obEdgeCpp[e])] = obNOrig[e];
            cs.sync(
                cppN, cs.edgeCopies, [](label& a, label b) { a += b; }, [](label&, const nc13::Transformer&, bool) {});
            for (std::size_t e = 0; e < ob.edges.size(); ++e)
                if (obEdgeCpp[e] >= 0) obNOrig[e] = cppN[static_cast<std::size_t>(obEdgeCpp[e])];
        }
        for (std::size_t e = 0; e < ob.edges.size(); ++e) {
            const auto me = obMeshEdge(static_cast<label>(e));
            const std::vector<label>& edgeFaces = obEdgeFaces[e];
            const label nOrig = obNOrig[e];
            const Part& P = obParts[e];
            if (nOrig == 0) continue;
            if (nOrig == 1) {
                for (label f : edgeFaces)
                    if (isOrig(f)) {
                        const int s = edgeDirection(mesh.face(f), mesh.faceSize(f), me[0], me[1]);
                        addTo(f, s > 0 ? P : -P);
                        break;
                    }
            } else if (nOrig == 2) {
                for (label f : edgeFaces) {
                    if (isOrig(f)) continue;
                    if (f >= nIF && types[static_cast<std::size_t>(mesh.whichPatch(f))] == "empty")
                        io::refuse(kTool, "a non-conformal patch edge on an empty patch");
                    const int s = edgeDirection(mesh.face(f), mesh.faceSize(f), me[0], me[1]);
                    addTo(f, s < 0 ? P : -P);
                }
            } else {
                io::refuse(kTool, "the original patches' boundary is not manifold");
            }
        }
    }
    // stabiliseOrigPatchFaces: every original patch.
    for (label p : allOrig) {
        const Patch& pp = mesh.patches[static_cast<std::size_t>(p)];
        for (label f = pp.start; f < pp.start + pp.size; ++f) {
            const V3& a = fA[static_cast<std::size_t>(f)];
            const V3& c = fC[static_cast<std::size_t>(f)];
            V3& sf = Sf[static_cast<std::size_t>(f)];
            V3 dSfHat;
            if (dot(sf, a) >= 0) {
                dSfHat = nc13::normalised(a);
            } else {
                dSfHat = dot(sf, sf) * a - dot(sf, a) * sf;
                if (dot(dSfHat, a) <= 0) {
                    const double m[3] = {std::fabs(a.x), std::fabs(a.y), std::fabs(a.z)};
                    int k = 0;
                    for (int j = 1; j < 3; ++j)
                        if (m[j] < m[k]) k = j;
                    V3 u{};
                    u[k] = 1;
                    dSfHat = nc13::cross(u, a);
                }
                dSfHat = nc13::normalised(nc13::normalised(dSfHat) + nc13::normalised(a));
            }
            addTo(f, Part(nc13::kSmall * nc13::mag(a) * dSfHat, c));
        }
    }

    // openness and projected volume fraction (fvc::surfaceIntegrate /
    // surfaceSum: internal faces, then each patch; empty patches have no
    // faces).
    std::vector<V3> I(static_cast<std::size_t>(nC)), S(static_cast<std::size_t>(nC));
    std::vector<double> J(static_cast<std::size_t>(nC), 0.0);
    auto cmptMag = [](const V3& v) { return V3{std::fabs(v.x), std::fabs(v.y), std::fabs(v.z)}; };
    for (label f = 0; f < nIF; ++f) {
        const std::size_t o = static_cast<std::size_t>(mesh.owner[f]), n = static_cast<std::size_t>(mesh.neighbour[f]);
        const V3& s = Sf[static_cast<std::size_t>(f)];
        const double sc = dot(s, Cf[static_cast<std::size_t>(f)]);
        I[o] += s;
        I[n] -= s;
        S[o] += cmptMag(s);
        S[n] += cmptMag(s);
        J[o] += sc;
        J[n] -= sc;
    }
    auto boundaryFace = [&](label cell, const V3& s, const V3& cf) {
        const std::size_t o = static_cast<std::size_t>(cell);
        I[o] += s;
        S[o] += cmptMag(s);
        J[o] += dot(s, cf);
    };
    for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
        if (types[p] == "empty") continue;
        const Patch& pp = mesh.patches[p];
        for (label f = pp.start; f < pp.start + pp.size; ++f)
            boundaryFace(mesh.owner[f], Sf[static_cast<std::size_t>(f)], Cf[static_cast<std::size_t>(f)]);
    }
    for (const auto& [k, side] : ncPatches) {
        const NcCouple& c = couples[k];
        const std::size_t sd = static_cast<std::size_t>(side);
        for (std::size_t i = 0; i < c.faces[sd].size(); ++i)
            boundaryFace(mesh.owner[c.faces[sd][i]], c.ncSf[sd][i], c.ncCf[sd][i]);
    }
    // polyMesh::nSolutionD: empty directions knocked out.
    int nSolutionD = 3;
    {
        V3 emptyDir{};
        bool anyEmpty = false;
        for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
            const Patch& pp = mesh.patches[p];
            if (types[p] != "empty" || pp.size == 0) continue;
            anyEmpty = true;
            V3 sum{};
            for (label f = pp.start; f < pp.start + pp.size; ++f) sum += cmptMag(fA[static_cast<std::size_t>(f)]);
            emptyDir += sum;
        }
        if (anyEmpty) {
            emptyDir = emptyDir / nc13::mag(emptyDir);
            for (int d = 0; d < 3; ++d)
                if (emptyDir[d] > 1e-6) --nSolutionD;
        }
    }
    std::vector<double> o(static_cast<std::size_t>(nC)), pvf(static_cast<std::size_t>(nC));
    for (std::size_t c = 0; c < o.size(); ++c) {
        const V3 Ic = I[c] / V[c];
        const double cb = std::cbrt(V[c]);
        o[c] = nc13::mag(Ic) * V[c] / std::max(nc13::mag(S[c]), nc13::kSmall * (cb * cb));
        pvf[c] = std::fabs(J[c] / V[c] / static_cast<double>(nSolutionD) - 1);
    }
    log << "fvMeshStitcher: Connecting\n";
    const Stats so = stats(o);
    log << "    Cell min/average/max openness = " << so.min << '/' << so.average << '/' << so.max << '\n';
    if (so.max > nc13::rootSmall())
        throw std::runtime_error("Maximum openness of " + std::to_string(so.max) + " is not tolerable");
    const Stats sp = stats(pvf);
    log << "    Cell min/average/max projected volume fraction = " << sp.min << '/' << sp.average << '/' << sp.max
        << '\n';
    if (sp.max > 0.3) io::refuse(kTool, "the projected volume fraction warning");
}

// A region taking part in the couples.
struct Region {
    std::string name;
    fs::path path;  // empty for region0
    std::string pmDir;
    PolyMesh mesh;
    io::MeshExtras extras;
    std::vector<V3> pts;
    std::vector<std::string> types;
    std::vector<NcPatch> ncPatches;
    std::vector<label> ownerOrig, allOrig;
    std::unordered_map<label, V3> pointNormal;
    CyclicSync cs;  // the cyclics the original patches touch
    std::ostringstream log;
};

// The faces of a region's patch p.
std::vector<std::vector<label> > patchFaces(const Region& rg, label p) {
    std::vector<std::vector<label> > fs;
    const auto& pp = rg.mesh.patches[static_cast<std::size_t>(p)];
    for (label f = pp.start; f < pp.start + pp.size; ++f)
        fs.emplace_back(rg.mesh.face(f), rg.mesh.face(f) + rg.mesh.faceSize(f));
    return fs;
}

// A region's original patches (the owner ones: cyclic couples first, then
// mapped walls, each patch once) and the cyclics they touch.
void prepareRegion(Region& rg, const std::vector<NcCouple>& couples) {
    auto addOnce = [](std::vector<label>& v, label p) {
        if (std::find(v.begin(), v.end(), p) == v.end()) v.push_back(p);
    };
    for (bool mapped : {false, true})
        for (const auto& [k, side] : rg.ncPatches)
            if (side == 0 && couples[k].mapped == mapped) addOnce(rg.ownerOrig, couples[k].patch[0]);
    for (const auto& [k, side] : rg.ncPatches) addOnce(rg.allOrig, couples[k].patch[static_cast<std::size_t>(side)]);
    // Edges the original patches share with cyclic patches are
    // synchronised across them.
    std::vector<char> onOrig(static_cast<std::size_t>(rg.mesh.nPoints()), 0);
    for (label p : rg.allOrig) {
        const Patch& pp = rg.mesh.patches[static_cast<std::size_t>(p)];
        for (label f = pp.start; f < pp.start + pp.size; ++f)
            for (label i = 0; i < rg.mesh.faceSize(f); ++i) onOrig[static_cast<std::size_t>(rg.mesh.face(f)[i])] = 1;
    }
    bool touches = false;
    for (std::size_t p = 0; p < rg.mesh.patches.size(); ++p) {
        if (rg.types[p].find("yclic") == std::string::npos && rg.types[p].find("rocessor") == std::string::npos)
            continue;
        const Patch& pp = rg.mesh.patches[p];
        for (label f = pp.start; f < pp.start + pp.size; ++f)
            for (label i = 0; i < rg.mesh.faceSize(f); ++i)
                if (onOrig[static_cast<std::size_t>(rg.mesh.face(f)[i])]) touches = true;
    }
    if (touches) rg.cs = cyclicSync(rg.mesh, rg.pts, rg.types, rg.extras.patches);
}

// nonConformalBoundary: point normals of the owner original patches'
// boundary.
void pointNormals(Region& rg) {
    std::vector<std::vector<label> > obFaces;
    for (label p : rg.ownerOrig)
        for (auto& f : patchFaces(rg, p)) obFaces.push_back(std::move(f));
    const nc13::Patch ob = nc13::makePatch(obFaces, rg.pts);
    std::vector<V3> pn(ob.localPoints.size());
    for (std::size_t f = 0; f < ob.size(); ++f) {
        const V3 n = nc13::normalised(ob.faceAreas[f]);
        for (label q : ob.localFaces[f]) pn[static_cast<std::size_t>(q)] += n;
    }
    if (!rg.cs.empty()) {
        const CyclicSync& cs = rg.cs;
        std::vector<V3> cppN(cs.cpp.meshPoints.size());
        for (std::size_t q = 0; q < pn.size(); ++q)
            if (auto it = cs.cppPointOf.find(ob.meshPoints[q]); it != cs.cppPointOf.end())
                cppN[static_cast<std::size_t>(it->second)] = pn[q];
        cs.sync(
            cppN, cs.pointCopies, [](V3& a, const V3& b) { a += b; },
            [](V3& v, const nc13::Transformer& t, bool forward) {
                v = forward ? (t.rotates ? t.dotT(v) : v) : t.invTransform(v);
            });
        for (std::size_t q = 0; q < pn.size(); ++q)
            if (auto it = cs.cppPointOf.find(ob.meshPoints[q]); it != cs.cppPointOf.end())
                pn[q] = cppN[static_cast<std::size_t>(it->second)];
    }
    for (std::size_t q = 0; q < pn.size(); ++q)
        rg.pointNormal[ob.meshPoints[q]] = pn[q] / (nc13::mag(pn[q]) + nc13::kVSmall);
}

}  // namespace

// -parallel (OpenFOAM 14): the processor meshes merged into one (a scratch
// case, as reconstructParMesh merges them) and coupled there as a serial run
// does, which gives OpenFOAM's report (its couplings and statistics are of
// the whole couple). Each processor mesh is then kept as it is with the new
// patches added: the couples' sides and error patches after its own
// patches, its processor patches, then a nonConformalProcessorCyclic patch
// for every other processor that holds faces of the other side of a couple
// (OpenFOAM's order: owner side to higher processors, neighbour side to
// higher, neighbour side to lower, owner side to lower). Its polyFaces get
// each coupling whose own side's face is on the processor: on the couple's
// side patch when the other side's face is there too, else on the patch
// through to the other side's processor, in the serial couplings' order.
int createNonConformalCouplesParallel(const std::vector<std::string>& argv) {
    if (launcherRank() != 0) return 0;
    std::string caseDir = ".";
    std::vector<std::string> serial;
    for (std::size_t i = 0; i < argv.size(); ++i) {
        const std::string& a = argv[i];
        if (a == "-parallel") continue;
        if (a == "-case" && i + 1 < argv.size()) {
            caseDir = argv[++i];
            continue;
        }
        if (a == "-region" || a == "-mesh" || a == "-fields" || a == "-noOverwrite")
            io::refuse(kTool, "-parallel with " + a);
        serial.push_back(a);
    }
    fs::path work;
    try {
        fs::path root = fs::absolute(caseDir).lexically_normal();
        if (root.filename().empty()) root = root.parent_path();
        const io::ControlDict control = io::readControlDict(root.string());
        if (io::foundationVersion() < 14) io::refuse(kTool, "-parallel in an OpenFOAM 13 case");
        if (io::fileHandler::hasCollated(root.string())) io::refuse(kTool, "-parallel with collated processor data");
        label nProcs = 0;
        while (fs::is_directory(root / ("processor" + std::to_string(nProcs)))) ++nProcs;
        if (nProcs == 0) throw std::runtime_error("-parallel: no processor directories in " + root.string());
        const auto procMesh = [&](const fs::path& c, label p) {
            return c / ("processor" + std::to_string(p)) / "constant" / "polyMesh";
        };
        for (label p = 0; p < nProcs; ++p)
            if (fs::exists(procMesh(root, p).parent_path() / "fvMesh"))
                io::refuse(kTool, "-parallel on processor meshes that already have polyFaces");
        // The merged case.
        work = root / ".velacreateNonConformalCouplesParallel";
        const fs::path merged = work / "merged";
        fs::remove_all(work);
        fs::create_directories(merged / "constant");
        fs::copy(root / "system", merged / "system", fs::copy_options::recursive);
        for (const auto& e : fs::directory_iterator(root / "constant")) {
            const std::string n = e.path().filename().string();
            if (n == "polyMesh" || n == "fvMesh") continue;
            fs::copy(e.path(), merged / "constant" / n, fs::copy_options::recursive);
        }
        {
            // The merged mesh is written in binary: the merge keeps every
            // point (its tolerance is finer than any ASCII precision).
            std::ofstream cd(merged / "system/controlDict", std::ios::app);
            cd << "\nwriteFormat     binary;\n";
        }
        for (label p = 0; p < nProcs; ++p) {
            fs::create_directories(procMesh(merged, p));
            fs::copy(procMesh(root, p), procMesh(merged, p), fs::copy_options::recursive);
        }
        {
            std::ostringstream sink;
            std::streambuf* old = std::cout.rdbuf(sink.rdbuf());
            int rc = 0;
            try {
                rc = runReconstructParMesh({"-case", merged.string(), "-constant"});
            } catch (...) {
                std::cout.rdbuf(old);
                throw;
            }
            std::cout.rdbuf(old);
            if (rc != 0) throw std::runtime_error("-parallel: merging the processor meshes failed");
        }
        // Each merged face's processor and face there.
        std::vector<label> faceProc, faceLocal;
        for (label p = 0; p < nProcs; ++p) {
            const std::vector<label> fa = io::readSetLabels((procMesh(merged, p) / "faceProcAddressing").string());
            for (std::size_t f = 0; f < fa.size(); ++f) {
                const label g = std::abs(fa[f]) - 1;
                if (g < 0) continue;
                if (static_cast<std::size_t>(g) >= faceProc.size()) faceProc.resize(g + 1, -1), faceLocal.resize(g + 1, -1);
                // (A processor face is on two processors; only the boundary
                // faces of the original patches are looked up.)
                if (faceProc[static_cast<std::size_t>(g)] < 0) {
                    faceProc[static_cast<std::size_t>(g)] = p;
                    faceLocal[static_cast<std::size_t>(g)] = static_cast<label>(f);
                }
            }
        }
        for (label p = 0; p < nProcs; ++p) fs::remove_all(merged / ("processor" + std::to_string(p)));
        std::vector<std::string> sargs = {"-case", merged.string()};
        sargs.insert(sargs.end(), serial.begin(), serial.end());
        const int rc = runCreateNonConformalCouples(sargs);
        if (rc != 0) {
            fs::remove_all(work);
            return rc;
        }
        // The serial run's new patches and polyFaces.
        io::MeshExtras mx;
        const PolyMesh mm = io::readPolyMesh((merged / "constant/polyMesh").string(), &mx);
        const auto ncFaces = readNonConformalPolyFaces((merged / "constant/fvMesh/polyFaces").string());
        std::vector<io::PatchInfo> newInfos;
        for (std::size_t q = 0; q < mx.patches.size(); ++q) {
            const std::string& t = mx.patches[q].type;
            if (t == "nonConformalCyclic" || t == "nonConformalError") newInfos.push_back(mx.patches[q]);
            else if (t.rfind("nonConformal", 0) == 0) io::refuse(kTool, "-parallel with " + t + " patches");
        }
        // The couples: owner side first, as the serial run adds them.
        struct Pair {
            std::string name[2], orig[2];
        };
        std::vector<Pair> pairs;
        for (const io::PatchInfo& in : newInfos) {
            if (in.type != "nonConformalCyclic") continue;
            const std::string nbr = in.dict.get<std::string>("neighbourPatch");
            bool seen = false;
            for (const Pair& pr : pairs) seen = seen || pr.name[1] == in.name;
            if (seen) continue;
            Pair pr;
            pr.name[0] = in.name;
            pr.name[1] = nbr;
            pr.orig[0] = in.dict.get<std::string>("originalPatch");
            for (const io::PatchInfo& o : newInfos)
                if (o.name == nbr) pr.orig[1] = o.dict.get<std::string>("originalPatch");
            pairs.push_back(pr);
        }
        // Per processor: its mesh, and which original patches it has faces of.
        std::vector<PolyMesh> meshes(static_cast<std::size_t>(nProcs));
        std::vector<io::MeshExtras> extras(static_cast<std::size_t>(nProcs));
        for (label p = 0; p < nProcs; ++p)
            meshes[static_cast<std::size_t>(p)] = io::readPolyMesh(procMesh(root, p).string(), &extras[static_cast<std::size_t>(p)]);
        auto has = [&](label p, const std::string& patch) {
            for (const Patch& pp : meshes[static_cast<std::size_t>(p)].patches)
                if (pp.name == patch) return pp.size > 0;
            return false;
        };
        io::WriteOptions mwo = control.writeOptions();
        mwo.precision = std::max(10, mwo.precision);
        mwo.pointsMinPrecision = 0;
        for (label p = 0; p < nProcs; ++p) {
            PolyMesh& mesh = meshes[static_cast<std::size_t>(p)];
            io::MeshExtras& ex = extras[static_cast<std::size_t>(p)];
            const label nF = mesh.nFaces();
            std::size_t nOwn = 0;
            while (nOwn < mesh.patches.size() && mesh.patches[nOwn].type != "processor" &&
                   mesh.patches[nOwn].type != "processorCyclic")
                ++nOwn;
            const label ncStart = nOwn < mesh.patches.size() ? mesh.patches[nOwn].start : nF;
            std::vector<Patch> patches(mesh.patches.begin(), mesh.patches.begin() + static_cast<std::ptrdiff_t>(nOwn));
            std::vector<io::PatchInfo> infos(ex.patches.begin(), ex.patches.begin() + static_cast<std::ptrdiff_t>(nOwn));
            for (const io::PatchInfo& in : newInfos) {
                Patch np;
                np.name = in.name;
                np.type = in.type;
                np.start = ncStart;
                np.size = 0;
                patches.push_back(np);
                infos.push_back(in);
            }
            for (std::size_t q = nOwn; q < mesh.patches.size(); ++q) {
                patches.push_back(mesh.patches[q]);
                infos.push_back(ex.patches[q]);
            }
            // The poly faces of each new patch on this processor.
            std::map<std::string, std::vector<label>> faces;
            for (const Pair& pr : pairs) {
                const auto a = ncFaces.find(pr.name[0]), b = ncFaces.find(pr.name[1]);
                if (a == ncFaces.end() || b == ncFaces.end() || a->second.size() != b->second.size())
                    throw std::runtime_error("-parallel: the couple " + pr.name[0] + " has unmatched faces");
                const std::vector<label>* side[2] = {&a->second, &b->second};
                // procBoundary<p>to<q>through<name>: the side's faces on p
                // whose other side is on q.
                auto procName = [&](label q, int s) {
                    return "procBoundary" + std::to_string(p) + "to" + std::to_string(q) + "through" + pr.name[s];
                };
                for (int s = 0; s < 2; ++s)
                    for (std::size_t k = 0; k < side[s]->size(); ++k) {
                        const auto g = static_cast<std::size_t>((*side[s])[k]);
                        const auto go = static_cast<std::size_t>((*side[1 - s])[k]);
                        if (g >= faceProc.size() || go >= faceProc.size() || faceProc[g] < 0 || faceProc[go] < 0)
                            throw std::runtime_error("-parallel: a coupled face is on no processor");
                        if (faceProc[g] != p) continue;
                        const label q = faceProc[go];
                        faces[q == p ? pr.name[s] : procName(q, s)].push_back(faceLocal[g]);
                    }
                const bool hasSide[2] = {has(p, pr.orig[0]), has(p, pr.orig[1])};
                auto append = [&](int s, bool higher) {
                    if (!hasSide[s]) return;
                    for (label q = 0; q < nProcs; ++q) {
                        if (!(higher ? q > p : q < p) || !has(q, pr.orig[1 - s])) continue;
                        Patch np;
                        np.name = procName(q, s);
                        np.type = "nonConformalProcessorCyclic";
                        np.start = nF;
                        np.size = 0;
                        io::PatchInfo in;
                        in.name = np.name;
                        in.type = np.type;
                        const std::string& tagName = p < q ? pr.name[s] : pr.name[1 - s];
                        const std::vector<std::pair<std::string, std::string>> e = {
                            {"type", np.type},
                            {"matchTolerance", "0.0001"},
                            {"myProcNo", std::to_string(p)},
                            {"neighbProcNo", std::to_string(q)},
                            {"referPatch", pr.name[s]},
                            {"tag", std::to_string(foamStringHash(tagName) % 32768u)},
                            {"originalPatch", pr.orig[s]}};
                        for (const auto& [k2, v] : e) in.dict.set(k2, io::TokenList{io::Token::makeWord(v)});
                        in.constructed = true;
                        patches.push_back(np);
                        infos.push_back(in);
                    }
                };
                append(0, true);
                append(1, true);
                append(1, false);
                append(0, false);
            }
            for (const auto& [n, f] : faces) {
                bool known = false;
                for (const Patch& pp : patches) known = known || pp.name == n;
                if (!known) throw std::runtime_error("-parallel: coupled faces of processor " + std::to_string(p) +
                                                     " on no patch (" + n + ")");
            }
            mesh.patches = patches;
            ex.patches = infos;
            ex.topoChangeNote = true;
            const fs::path outDir = procMesh(root, p);
            const std::string location = "constant/polyMesh";
            io::writePolyMesh(mesh, outDir.string(), mwo, &ex, location);
            // OpenFOAM 14 writes the changed mesh without the decomposition's
            // addressing.
            for (const char* n : {"cellProcAddressing", "faceProcAddressing", "pointProcAddressing",
                                  "boundaryProcAddressing"}) {
                std::error_code ec;
                fs::remove(outDir / n, ec);
                fs::remove(outDir / (std::string(n) + ".gz"), ec);
            }
            const std::pair<const std::vector<io::Zone>*, std::array<const char*, 3>> zl[] = {
                {&ex.cellZones, {"cellZones", "cellZoneList", "cellLabels"}},
                {&ex.faceZones, {"faceZones", "faceZoneList", "faceLabels"}},
                {&ex.pointZones, {"pointZones", "pointZoneList", "pointLabels"}}};
            for (const auto& [zs, n] : zl)
                if (!zs->empty()) io::writeZones(*zs, (outDir / n[0]).string(), n[1], n[2], mwo, location, true);
            std::vector<PolyFacesPatch> pf;
            for (const Patch& pp : patches) {
                std::string type;
                for (const io::PatchInfo& in : ex.patches)
                    if (in.name == pp.name) type = in.type;
                PolyFacesPatch e{pp.name, type.empty() ? pp.type : type, nullptr};
                if (auto it = faces.find(pp.name); it != faces.end()) e.faces = &it->second;
                else if (type == "nonConformalCyclic" || type == "nonConformalProcessorCyclic") {
                    static const std::vector<label> none;
                    e.faces = &none;
                }
                pf.push_back(e);
            }
            fs::create_directories(outDir.parent_path() / "fvMesh");
            io::writeFileContents((outDir.parent_path() / "fvMesh/polyFaces").string(),
                                  polyFacesText(pf, "constant/fvMesh", mwo), mwo.compress);
        }
        fs::remove_all(work);
        std::cout << "Finalising parallel run\n";
    } catch (const std::exception& e) {
        std::error_code ec;
        if (!work.empty()) fs::remove_all(work, ec);
        std::cerr << "--> VelaCFD FATAL ERROR (vela createNonConformalCouples):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

int runCreateNonConformalCouples(const std::vector<std::string>& argv) {
    std::string caseDir = ".", region, dictPath, meshName;
    bool overwrite = true, fields = false;
    std::vector<std::string> args;
    // An OpenFOAM 13 utility: its file forms whatever the case looks like.
    io::setFoundationDialect(true);
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-region" && i + 1 < argv.size()) {
                region = argv[++i];
            } else if (s == "-dict" && i + 1 < argv.size()) {
                dictPath = argv[++i];
            } else if (s == "-mesh" && i + 1 < argv.size()) {
                meshName = argv[++i];
            } else if (s == "-overwrite") {
            } else if (s == "-parallel") {
                return createNonConformalCouplesParallel(argv);
            } else if (s == "-fields") {
                fields = true;
            } else if (s == "-noOverwrite") {
                overwrite = false;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela createNonConformalCouples [-case <dir>] [-region <name>] [-noOverwrite]\n"
                             "       [-fields] [-dict <file>] [<patch1> <patch2>]\n"
                             "Create non-conformal cyclic couples between patches, as OpenFOAM 13's\n"
                             "createNonConformalCouples does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                args.push_back(s);
            }
        }
        if (!args.empty() && args.size() != 2)
            throw std::runtime_error("expected two patch names (vela createNonConformalCouples -help)");
        // -mesh <name>: the meshes in constant/meshes/<name>; OpenFOAM 13
        // adds the patches but does not stitch meshes in a sub-directory (no
        // intersections, no polyFaces).
        if (!meshName.empty() && fields) io::refuse(kTool, "-fields with -mesh");
        const fs::path root(caseDir);
        const fs::path regionPath = region.empty() ? fs::path() : fs::path(region);
        const std::string regionName = region.empty() ? std::string("region0") : region;
        const io::ControlDict control = io::readControlDict(caseDir);
        io::WriteOptions wo = control.writeOptions();
        const StartTime start = startTimeOf(control, caseDir);
        std::cout << "Create time\n\n";
        // The couples: the two patches given, or createNonConformalCouplesDict.
        std::vector<CoupleSpec> specs;
        if (!args.empty()) {
            CoupleSpec c;
            c.regions = {regionName, regionName};
            c.patches = {args[0], args[1]};
            c.names = {"nonConformalCyclic_on_" + args[0], "nonConformalCyclic_on_" + args[1]};
            specs.push_back(c);
        } else {
            std::string shown = "createNonConformalCouplesDict";
            if (!dictPath.empty()) {
                fs::path dp(dictPath);
                if (fs::is_directory(dp.is_absolute() ? dp : root / dp)) dp /= "createNonConformalCouplesDict";
                shown = dp.string();
            }
            const fs::path sp(shown);
            const std::string path = !dictPath.empty() && sp.has_parent_path()
                                         ? (sp.is_absolute() ? sp : root / sp).string()
                                         : (root / "system" / regionPath / sp).string();
            std::cout << "Reading \"" << shown << "\"\n\n";
            specs = readCoupleSpecs(io::readDictionary(path), path, regionName, fields);
        }
        if (specs.empty()) io::refuse(kTool, "a dictionary without couples");

        // The regions, in order of first appearance in the couples.
        std::vector<std::unique_ptr<Region> > regions;
        // Under -mesh, regions without a mesh there are skipped (their
        // couples are not stitched, so OpenFOAM 13 loads them optionally).
        constexpr std::size_t kMissing = static_cast<std::size_t>(-1);
        std::vector<std::string> missing;
        auto regionOf = [&](const std::string& name) {
            for (std::size_t r = 0; r < regions.size(); ++r)
                if (regions[r]->name == name) return r;
            if (std::find(missing.begin(), missing.end(), name) != missing.end()) return kMissing;
            auto rg = std::make_unique<Region>();
            rg->name = name;
            if (!meshName.empty()) rg->path = fs::path("meshes") / meshName;
            if (name != "region0") rg->path /= name;
            rg->pmDir = io::meshInstanceDir(caseDir, rg->path.string(), start.name);
            if (!meshName.empty()) {
                std::error_code ec;
                const fs::path b = fs::path(rg->pmDir) / "boundary";
                if (!fs::exists(b, ec) && !fs::exists(fs::path(b.string() + ".gz"), ec)) {
                    missing.push_back(name);
                    return kMissing;
                }
            }
            for (const auto& [pn, d] : io::readNamedDictListFile((fs::path(rg->pmDir) / "boundary").string())) {
                const std::string t = d.get<std::string>("type");
                if (t.rfind("nonConformal", 0) == 0) io::refuse(kTool, "a mesh that already has non-conformal patches");
                if (t == "processor" || t == "processorCyclic") io::refuse(kTool, "decomposed meshes");
            }
            rg->mesh = io::readPolyMesh(rg->pmDir, &rg->extras);
            const std::vector<PPoint> ptsD = readMeshPointsDouble(rg->pmDir);
            rg->pts.resize(ptsD.size());
            for (std::size_t i = 0; i < ptsD.size(); ++i) rg->pts[i] = V3{ptsD[i][0], ptsD[i][1], ptsD[i][2]};
            rg->types.resize(rg->mesh.patches.size());
            for (std::size_t p = 0; p < rg->mesh.patches.size(); ++p)
                rg->types[p] = p < rg->extras.patches.size() ? rg->extras.patches[p].type : rg->mesh.patches[p].type;
            regions.push_back(std::move(rg));
            return regions.size() - 1;
        };
        auto patchIndex = [&](const Region& rg, const std::string& n) {
            for (std::size_t p = 0; p < rg.mesh.patches.size(); ++p)
                if (rg.mesh.patches[p].name == n) return static_cast<label>(p);
            throw std::runtime_error("Cannot find patch " + n + " in region " + rg.name);
        };
        std::vector<NcCouple> couples(specs.size());
        for (std::size_t k = 0; k < specs.size(); ++k) {
            NcCouple& c = couples[k];
            c.mapped = specs[k].mapped;
            for (std::size_t side = 0; side < 2; ++side) {
                c.region[side] = regionOf(specs[k].regions[side]);
                c.patch[side] =
                    c.region[side] == kMissing ? -1 : patchIndex(*regions[c.region[side]], specs[k].patches[side]);
            }
            if (c.region[0] != kMissing && c.region[0] == c.region[1] && c.patch[0] == c.patch[1])
                io::refuse(kTool, "a patch coupled to itself");
        }
        if (regions.empty()) {
            std::cout << "Nothing to be done\n\nEnd\n\n";
            return 0;
        }
        // Each region's non-conformal patches: per couple, the owner side,
        // then the neighbour side. The owner original patches: cyclic
        // couples first, then mapped walls, each patch once.
        for (std::size_t k = 0; k < couples.size(); ++k)
            for (int side = 0; side < 2; ++side)
                if (const std::size_t r = couples[k].region[static_cast<std::size_t>(side)]; r != kMissing)
                    regions[r]->ncPatches.emplace_back(k, side);
        for (auto& rgp : regions) prepareRegion(*rgp, couples);
        for (auto& rgp : regions) pointNormals(*rgp);

        // -fields: the volume fields of the start time, as OpenFOAM 13
        // lists them while reading (IOobjectList order per class).
        if (fields) {
            std::cout << "Reading geometric fields\n\n";
            // Per region; with several regions each line carries the
            // region's padded name, and so does the closing line.
            std::size_t width = 0;
            for (const auto& rg : regions) width = std::max(width, rg->name.size());
            ++width;
            for (const auto& rg : regions) {
                const fs::path tdir = root / start.name / rg->path;
                for (const auto& [name, fc] : foundationFields(tdir))
                    if (kindOf(fc.second) != FieldKind::vol)
                        io::refuse(kTool, (tdir / fc.first).string() + ": " + fc.second + " (only volume fields yet)");
                std::ostringstream os;
                std::streambuf* old = std::cout.rdbuf(os.rdbuf());
                try {
                    printFoundationFieldReads(tdir, rg->extras.patches);
                } catch (...) {
                    std::cout.rdbuf(old);
                    throw;
                }
                std::cout.rdbuf(old);
                if (regions.size() == 1) {
                    std::cout << os.str();
                } else {
                    const std::string prefix = rg->name + std::string(width - rg->name.size(), ' ');
                    std::istringstream in(os.str());
                    for (std::string line; std::getline(in, line);) std::cout << prefix << line << "\n";
                }
            }
            std::cout << (regions.size() == 1 ? std::string() : std::string(width, ' ')) << "\n";
        }

        for (const CoupleSpec& c : specs) {
            std::cout << "Adding " << (c.mapped ? "nonConformalMappedWall" : "nonConformalCyclic")
                      << " interfaces between patches: \n    (" << c.patches[0] << ' ' << c.patches[1]
                      << ")\nIn regions: \n    (" << c.regions[0] << ' ' << c.regions[1] << ")\nNamed:\n    ("
                      << c.names[0] << ' ' << c.names[1] << ")\nWith transform: \n";
            for (const auto& [k, v] : transformEntries(c, true))
                std::cout << "    " << k << std::string(k.size() < 15 ? 16 - k.size() : 1, ' ') << v << ";\n";
            std::cout << "\n";
        }
        if (meshName.empty()) {
            // Per region: the intersections not done yet, in patch order, then
            // the stitch.
            auto shownName = [&](const NcCouple& c, std::size_t side) {
                const std::string& rn = regions[c.region[side]]->name;
                const std::string& pn = specs[static_cast<std::size_t>(&c - couples.data())].patches[side];
                return c.mapped || rn != "region0" ? pn + " in region " + rn : pn;
            };
            for (auto& rgp : regions) {
                Region& rg = *rgp;
                // (OpenFOAM 13's Time sets the output precision to writePrecision)
                rg.log.precision(wo.precision);
                for (const auto& [k, side] : rg.ncPatches) {
                    NcCouple& cpl = couples[k];
                    if (cpl.intersected) continue;
                    cpl.intersected = true;
                    const Region& r0 = *regions[cpl.region[0]];
                    const Region& r1 = *regions[cpl.region[1]];
                    cpl.src = nc13::makePatch(patchFaces(r0, cpl.patch[0]), r0.pts);
                    cpl.tgt = nc13::makePatch(patchFaces(r1, cpl.patch[1]), r1.pts);
                    std::vector<V3> pn(cpl.src.localPoints.size());
                    for (std::size_t q = 0; q < pn.size(); ++q) pn[q] = r0.pointNormal.at(cpl.src.meshPoints[q]);
                    const nc13::Transformer tr = transformerOf(specs[k]);
                    const bool moves = tr.rotates || tr.translates;
                    cpl.ict.update(cpl.src, pn, cpl.tgt, shownName(cpl, 0), shownName(cpl, 1), rg.log, "",
                                   moves ? &tr : nullptr, transformStr(specs[k]));
                }
                stitch(rg.mesh, rg.pts, rg.types, couples, rg.ncPatches, rg.ownerOrig, rg.allOrig, rg.cs, rg.log);
            }
            if (regions.size() == 1) {
                std::cout << regions[0]->log.str() << "\n";
            } else {
                // Each region's lines prefixed by its name, padded.
                std::size_t width = 0;
                for (const auto& rg : regions) width = std::max(width, rg->name.size());
                ++width;
                for (const auto& rg : regions) {
                    const std::string prefix = rg->name + std::string(width - rg->name.size(), ' ');
                    std::istringstream in(rg->log.str());
                    for (std::string line; std::getline(in, line);) std::cout << prefix << line << "\n";
                }
                std::cout << std::string(width, ' ') << "\n";
            }
        }

        std::string timeName = start.name;
        if (!overwrite) timeName = io::timeName(start.value + control.deltaT, control);
        std::cout << "Writing mesh to " << timeName << "\n\n";
        for (std::size_t ri = 0; ri < regions.size(); ++ri) {
            Region& rg = *regions[ri];
            PolyMesh& mesh = rg.mesh;
            io::MeshExtras& extras = rg.extras;
            // -fields: the fields as read on the original patches.
            std::vector<std::pair<std::string, io::FieldData> > fieldList;
            const std::size_t nOrigPatches = mesh.patches.size();
            const std::vector<io::PatchInfo> origInfos = extras.patches;
            if (fields) {
                std::vector<label> sizes;
                for (const auto& patch : mesh.patches) sizes.push_back(patch.size);
                const fs::path tdir = root / start.name / rg.path;
                for (const auto& [fname, fc] : foundationFields(tdir)) {
                    fieldList.emplace_back(
                        fname, io::readField((tdir / fc.first).string(), &extras.patches, &sizes, mesh.nCells));
                    fieldList.back().second.name = fname;
                    // (OpenFOAM 14 evaluates pressureInletOutletVelocity
                    // without a value on the original faces.)
                    io::FieldData& f = fieldList.back().second;
                    if (f.nComponents == 3)
                        evaluateUnsetPatchValues(f, f.internalValues(static_cast<std::size_t>(mesh.nCells)), 3, mesh,
                                                 wo, (tdir / fc.first).string(), kTool, "pressureInletOutletVelocity");
                }
            }
            // The new patches: the couples' sides, then the error patches,
            // all empty.
            const label nF = mesh.nFaces();
            auto addPatch = [&](const std::string& name, const std::string& type,
                                const std::vector<std::string>& groups, const std::string& groupsText,
                                const std::vector<std::pair<std::string, std::string> >& entries) {
                Patch p;
                p.name = name;
                p.type = type;
                p.start = nF;
                p.size = 0;
                mesh.patches.push_back(p);
                io::PatchInfo info;
                info.name = name;
                info.type = type;
                info.groups = groups;
                info.dict.setText("type", type);
                if (!groupsText.empty()) info.dict.setText("inGroups", groupsText);
                // (verbatim: the transform entries carry 16 digits)
                for (const auto& [k, v] : entries) info.dict.set(k, io::TokenList{io::Token::makeWord(v)});
                extras.patches.resize(mesh.patches.size() - 1);
                extras.patches.push_back(info);
            };
            std::map<std::string, NcPatch> ncOf;
            for (const auto& [k, side] : rg.ncPatches) {
                const CoupleSpec& c = specs[k];
                const std::size_t s = static_cast<std::size_t>(side);
                ncOf[c.names[s]] = {k, side};
                if (c.mapped) {
                    addPatch(c.names[s], "nonConformalMappedWall", {"wall", "mapped"},
                             "List<word> \n2\n(\nwall\nmapped\n)\n",
                             {{"originalPatch", c.patches[s]},
                              {"neighbourRegion", c.regions[1 - s]},
                              {"neighbourPatch", c.names[1 - s]},
                              {"transformType", "none"},
                              {"owner", side == 0 ? "true" : "false"}});
                    continue;
                }
                std::vector<std::pair<std::string, std::string> > e = {{"matchTolerance", "0.0001"},
                                                                       {"neighbourPatch", c.names[1 - s]}};
                for (auto& kv : transformEntries(c, side == 0)) e.push_back(kv);
                e.emplace_back("originalPatch", c.patches[s]);
                if (c.moveUpdate != "always") e.emplace_back("moveUpdate", c.moveUpdate);
                addPatch(c.names[s], "nonConformalCyclic", {"nonConformalCyclic"}, "List<word> 1(nonConformalCyclic)",
                         e);
            }
            std::vector<label> errorDone;
            for (const auto& [k, side] : rg.ncPatches) {
                const label p = couples[k].patch[static_cast<std::size_t>(side)];
                if (std::find(errorDone.begin(), errorDone.end(), p) != errorDone.end()) continue;
                errorDone.push_back(p);
                const std::string& pn = specs[k].patches[static_cast<std::size_t>(side)];
                // (OpenFOAM 14 puts the error patches in no group.)
                const bool v14 = io::foundationVersion() >= 14;
                addPatch("nonConformalError_on_" + pn, "nonConformalError",
                         v14 ? std::vector<std::string>{} : std::vector<std::string>{"nonConformalError"},
                         v14 ? "" : "List<word> 1(nonConformalError)", {{"originalPatch", pn}});
            }
            extras.topoChangeNote = true;

            fs::path outDir = rg.pmDir;
            std::string location = fs::relative(fs::path(rg.pmDir), root).lexically_normal().string();
            if (!overwrite) {
                outDir = root / timeName / rg.path / "polyMesh";
                location = (fs::path(timeName) / rg.path / "polyMesh").string();
            }
            io::WriteOptions mwo = wo;
            mwo.precision = std::max(10, wo.precision);
            mwo.pointsMinPrecision = 0;
            io::writePolyMesh(mesh, outDir.string(), mwo, &extras, location);
            const std::pair<const std::vector<io::Zone>*, std::array<const char*, 3> > zl[] = {
                {&extras.cellZones, {"cellZones", "cellZoneList", "cellLabels"}},
                {&extras.faceZones, {"faceZones", "faceZoneList", "faceLabels"}},
                {&extras.pointZones, {"pointZones", "pointZoneList", "pointLabels"}}};
            for (const auto& [zs, n] : zl)
                if (!zs->empty()) io::writeZones(*zs, (outDir / n[0]).string(), n[1], n[2], mwo, location, true);

            if (meshName.empty()) {
                // fvMesh/polyFaces: the poly faces of the non-conformal patches.
                const fs::path fvDir = outDir.parent_path() / "fvMesh";
                const std::string fvLocation = (fs::path(location).parent_path() / "fvMesh").string();
                std::vector<PolyFacesPatch> pf;
                for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
                    PolyFacesPatch e{mesh.patches[p].name, extras.patches[p].type, nullptr};
                    if (auto it = ncOf.find(e.name); it != ncOf.end())
                        e.faces = &couples[it->second.first].faces[static_cast<std::size_t>(it->second.second)];
                    pf.push_back(e);
                }
                const std::string text = polyFacesText(pf, fvLocation, mwo);
                fs::create_directories(fvDir);
                io::writeFileContents((fvDir / "polyFaces").string(), text, mwo.compress);
            }

            // -fields: every field rewritten (OpenFOAM 13's written forms),
            // the new patches with their constraint type or the couple's
            // patchFields entry; at the mesh's precision (OpenFOAM 13 raises
            // the default precision before writing the meshes).
            if (fields) {
                const fs::path fdir = root / timeName / rg.path;
                const std::string flocation = rg.path.empty() ? timeName : (fs::path(timeName) / rg.path).string();
                fs::create_directories(fdir);
                for (auto& [name, f] : fieldList) {
                    const int nc = f.nComponents;
                    const std::string where = (root / start.name / rg.path / name).string();
                    const std::vector<double> internal = f.internalValues(static_cast<std::size_t>(mesh.nCells));
                    io::FieldData o = f;
                    o.patches.clear();
                    for (std::size_t p = 0; p < nOrigPatches; ++p) {
                        const Patch& pp = mesh.patches[p];
                        std::vector<double> pi;
                        for (label i = 0; i < pp.size; ++i) {
                            const label c = mesh.owner[static_cast<std::size_t>(pp.start + i)];
                            for (int k = 0; k < nc; ++k) pi.push_back(internal[static_cast<std::size_t>(c * nc + k)]);
                        }
                        bool owner = true;
                        if (const io::Entry* e = origInfos[p].dict.findEntry("neighbourPatch", false, false))
                            if (e->isStream() && !e->stream().empty())
                                for (std::size_t q = 0; q < nOrigPatches; ++q)
                                    if (mesh.patches[q].name == e->stream()[0].text) owner = p < q;
                        io::PatchFieldData pd = f.patches[p];
                        writtenForm(pd, pi, nc, pp.size, owner, mwo, where + ": patch " + pp.name, kTool);
                        o.patches.push_back(std::move(pd));
                    }
                    for (std::size_t p = nOrigPatches; p < mesh.patches.size(); ++p) {
                        const std::string& pn = mesh.patches[p].name;
                        const std::string& type = extras.patches[p].type;
                        io::PatchFieldData pd;
                        pd.name = pn;
                        pd.type = type;
                        pd.dict.setText("type", type);
                        if (auto it = ncOf.find(pn); it != ncOf.end()) {
                            const auto [k, side] = it->second;
                            const io::Dictionary& pfs = specs[k].patchFields[static_cast<std::size_t>(side)];
                            const auto& ncFaces = couples[k].faces[static_cast<std::size_t>(side)];
                            if (pfs.isDict(name)) {
                                // The entry as OpenFOAM 13 constructs and
                                // writes it on the patch's stitched faces.
                                pd.dict = pfs.subDict(name);
                                pd.type = wordOf(pd.dict, "type", where + ": patch " + pn);
                                if (const io::Entry* v = pd.dict.findEntry("value", false, false)) {
                                    pd.hasValue = true;
                                    pd.valueUniform = false;
                                    pd.value = io::readPatchEntry(pd.dict, "value", nc, ncFaces.size());
                                    (void)v;
                                }
                                std::vector<double> pi;
                                for (label f : ncFaces) {
                                    const label c = mesh.owner[static_cast<std::size_t>(f)];
                                    for (int q = 0; q < nc; ++q)
                                        pi.push_back(internal[static_cast<std::size_t>(c * nc + q)]);
                                }
                                writtenForm(pd, pi, nc, static_cast<label>(ncFaces.size()), side == 0, mwo,
                                            where + ": patch " + pn, kTool);
                            } else if (type == "nonConformalMappedWall") {
                                // (a calculated field whose values OpenFOAM 13 leaves as constructed)
                                io::refuse(kTool, where + ": patch " + pn + " without a patchFields entry");
                            }
                        }
                        o.patches.push_back(std::move(pd));
                    }
                    io::writeField((fdir / name).string(), o, flocation, mwo);
                }
            }
        }
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela createNonConformalCouples):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

std::string nonConformalStitchLog13(const std::string& caseDir, const std::string& regionPath,
                                    const std::string& timeName, int precision, const std::string& tool) {
    const std::string pmDir = io::meshInstanceDir(caseDir, regionPath, timeName);
    const auto boundary = io::readNamedDictListFile((fs::path(pmDir) / "boundary").string());
    std::vector<std::string> names;
    for (const auto& [pn, d] : boundary) names.push_back(pn);
    auto indexOf = [&](const std::string& n) {
        for (std::size_t p = 0; p < names.size(); ++p)
            if (names[p] == n) return static_cast<label>(p);
        throw std::runtime_error(pmDir + "/boundary: no patch " + n);
    };
    bool any = false;
    for (const auto& [pn, d] : boundary) {
        const std::string t = d.get<std::string>("type");
        if (t.rfind("nonConformal", 0) != 0) continue;
        any = true;
        if (t != "nonConformalCyclic" && t != "nonConformalError")
            io::refuse(tool, "a mesh with " + t + " patches (only nonConformalCyclic couples are stitched yet)");
    }
    if (!any) return {};
    // The couples: per owner nonConformalCyclic patch (the lower index of
    // the pair), in patch order; the stitcher's patches in patch order.
    Region rg;
    rg.name = "region0";
    rg.pmDir = pmDir;
    std::vector<NcCouple> couples;
    std::vector<CoupleSpec> specs;
    std::vector<std::pair<label, std::size_t> > coupleOf;  // owner NC patch -> couple
    for (std::size_t p = 0; p < boundary.size(); ++p) {
        const io::Dictionary& d = boundary[p].second;
        if (d.get<std::string>("type") != "nonConformalCyclic") continue;
        const label nbr = indexOf(d.get<std::string>("neighbourPatch"));
        if (nbr < static_cast<label>(p)) continue;
        const io::Dictionary& nd = boundary[static_cast<std::size_t>(nbr)].second;
        NcCouple c;
        c.patch = {indexOf(d.get<std::string>("originalPatch")), indexOf(nd.get<std::string>("originalPatch"))};
        CoupleSpec sp;
        sp.patches = {names[static_cast<std::size_t>(c.patch[0])], names[static_cast<std::size_t>(c.patch[1])]};
        const std::string where = pmDir + "/boundary: " + names[p];
        sp.transformType = d.getOrDefault<std::string>("transformType", "none");
        if (sp.transformType == "rotational") {
            sp.axis = vectorOf(d, "rotationAxis", where);
            sp.centre = vectorOf(d, "rotationCentre", where);
            sp.angle = scalarOf(d, "rotationAngle", where) * kDegToRad;
        } else if (sp.transformType == "translational") {
            sp.separation = vectorOf(d, "separation", where);
        } else if (sp.transformType != "none") {
            io::refuse(tool, where + ": transformType " + sp.transformType);
        }
        coupleOf.emplace_back(static_cast<label>(p), couples.size());
        coupleOf.emplace_back(nbr, couples.size());
        couples.push_back(std::move(c));
        specs.push_back(std::move(sp));
    }
    for (std::size_t p = 0; p < boundary.size(); ++p)
        for (std::size_t j = 0; j < coupleOf.size(); ++j)
            if (coupleOf[j].first == static_cast<label>(p))
                rg.ncPatches.emplace_back(coupleOf[j].second, static_cast<int>(j % 2));
    rg.mesh = io::readPolyMesh(pmDir, &rg.extras);
    const std::vector<PPoint> ptsD = readMeshPointsDouble(pmDir);
    rg.pts.resize(ptsD.size());
    for (std::size_t i = 0; i < ptsD.size(); ++i) rg.pts[i] = V3{ptsD[i][0], ptsD[i][1], ptsD[i][2]};
    rg.types.resize(rg.mesh.patches.size());
    for (std::size_t p = 0; p < rg.mesh.patches.size(); ++p)
        rg.types[p] = p < rg.extras.patches.size() ? rg.extras.patches[p].type : rg.mesh.patches[p].type;
    prepareRegion(rg, couples);
    pointNormals(rg);
    rg.log.precision(precision);
    for (const auto& [k, side] : rg.ncPatches) {
        NcCouple& cpl = couples[k];
        if (cpl.intersected) continue;
        cpl.intersected = true;
        cpl.src = nc13::makePatch(patchFaces(rg, cpl.patch[0]), rg.pts);
        cpl.tgt = nc13::makePatch(patchFaces(rg, cpl.patch[1]), rg.pts);
        std::vector<V3> pn(cpl.src.localPoints.size());
        for (std::size_t q = 0; q < pn.size(); ++q) pn[q] = rg.pointNormal.at(cpl.src.meshPoints[q]);
        const nc13::Transformer tr = transformerOf(specs[k]);
        const bool moves = tr.rotates || tr.translates;
        cpl.ict.update(cpl.src, pn, cpl.tgt, specs[k].patches[0], specs[k].patches[1], rg.log, "",
                       moves ? &tr : nullptr, transformStr(specs[k]));
    }
    stitch(rg.mesh, rg.pts, rg.types, couples, rg.ncPatches, rg.ownerOrig, rg.allOrig, rg.cs, rg.log);
    return rg.log.str();
}

#endif  // VELA_SINGLE_PRECISION

}  // namespace vela::utilities
