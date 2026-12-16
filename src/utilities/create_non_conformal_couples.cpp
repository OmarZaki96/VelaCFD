// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela createNonConformalCouples`: OpenFOAM 13's createNonConformalCouples
// (serial, stationary meshes). Adds a nonConformalCyclic pair and the
// nonConformalError patches for each couple, intersects the original
// patches (non_conformal13.cpp), stitches the mesh to check it and writes
// the boundary and the polyFaces of the non-conformal patches.
#include "vela/utilities/create_non_conformal_couples.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

#include "field_files.hpp"
#include "non_conformal13.hpp"
#include "primitive_patch.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "createNonConformalCouples";

using nc13::Couple;
using nc13::Part;
using nc13::V3;

// One nonConformalCyclic couple: its original patches, their primitive
// patches and their intersection.
struct NcCouple {
    label srcPatch = -1, tgtPatch = -1;
    nc13::Patch src, tgt;
    nc13::Intersection ict;
    // The non-conformal patches' faces: poly face, area, centre.
    std::vector<label> ownFaces, nbrFaces;
    std::vector<V3> ownSf, ownCf, nbrSf, nbrCf;
};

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
    std::array<std::string, 2> patches, names;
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
std::vector<std::pair<std::string, std::string>> transformEntries(const CoupleSpec& c, bool owner) {
    std::vector<std::pair<std::string, std::string>> e = {{"transformType", c.transformType}};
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
// what is not ported: fields, regions, mapped walls, transformations,
// per-patch settings beyond moveUpdate.
std::vector<CoupleSpec> readCoupleSpecs(const io::Dictionary& top, const std::string& path,
                                        const std::string& regionName) {
    if (const io::Entry* e = top.findEntry("fields"); e && e->isStream()) {
        const io::TokenList& t = e->stream();
        if (t.size() != 1 || !(t[0].isWord("no") || t[0].isWord("false") || t[0].isWord("off") || t[0].isWord("n") ||
                               t[0].isWord("none") || (t[0].isLabel() && t[0].labelValue == 0)))
            io::refuse(kTool, path + ": fields (the non-conformal patch conditions are not written yet)");
    }
    const io::Dictionary& couples = top.isDict("nonConformalCouples") ? *top.findDict("nonConformalCouples") : top;
    std::vector<CoupleSpec> specs;
    for (const io::Entry* e : couples.entries()) {
        if (!e->isDict()) continue;
        const io::Dictionary& d = e->dict();
        const std::string where = path + ": " + e->keyword();
        CoupleSpec c;
        for (const std::string& k : d.keys()) {
            if (k == "patches" || k == "owner" || k == "neighbour" || k == "names" || k == "moveUpdate" ||
                k == "region" || k == "type")
                continue;
            if (k == "transform" || k == "transformType" || k == "rotationAxis" || k == "rotationCentre" ||
                k == "rotationAngle" || k == "separation" || k == "separationVector")
                continue;
            io::refuse(kTool, where + ": the " + k + " entry");
        }
        if (d.found("regions")) io::refuse(kTool, where + ": couples between regions");
        if (d.found("region") && wordOf(d, "region", where) != regionName)
            io::refuse(kTool, where + ": a couple in another region");
        if (d.found("type") && wordOf(d, "type", where) != "nonConformalCyclic")
            io::refuse(kTool, where + ": couple type " + wordOf(d, "type", where));
        const bool havePatches = d.found("patches");
        if (havePatches == (d.found("owner") || d.found("neighbour")))
            throw std::runtime_error(where +
                                     ": Patches should be specified with either a single \"patches\" entry "
                                     "with a pair of patch names, or with two sub-dictionaries named "
                                     "\"owner\" and \"neighbour\"");
        if (havePatches) {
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
                    if (k != "patch" && k != "name" && k != "region")
                        io::refuse(kTool, where + ": the " + k + " entry of a couple side");
                if (sd->found("region") && wordOf(*sd, "region", where) != regionName)
                    io::refuse(kTool, where + ": couples between regions");
                c.patches[static_cast<std::size_t>(side)] = wordOf(*sd, "patch", where);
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
        if (d.found("moveUpdate")) {
            c.moveUpdate = wordOf(d, "moveUpdate", where);
            if (c.moveUpdate != "always" && c.moveUpdate != "detect" && c.moveUpdate != "never")
                throw std::runtime_error(where + ": unknown moveUpdate " + c.moveUpdate);
        }
        specs.push_back(c);
    }
    return specs;
}

// fvMeshStitcher::connect (stationary, single process): the stitched face
// areas and centres, then OpenFOAM 13's openness and projected volume
// fraction lines.
void stitch(const PolyMesh& mesh, const std::vector<V3>& pts, const std::vector<std::string>& types,
            std::vector<NcCouple>& couples, std::ostream& log) {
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

    // The owner original patches (one per couple, in patch order) and the
    // boundary they make.
    std::vector<label> ownerOrig;
    for (const NcCouple& c : couples)
        if (std::find(ownerOrig.begin(), ownerOrig.end(), c.srcPatch) == ownerOrig.end())
            ownerOrig.push_back(c.srcPatch);
    std::vector<std::vector<label>> obFaces;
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
    std::map<label, std::vector<Part>> patchEdgeParts;
    for (NcCouple& c : couples) {
        if (ownerPatch.count(c.srcPatch)) continue;
        ownerPatch[c.srcPatch] = &c.src;
        patchEdgeParts[c.srcPatch].assign(c.src.edges.size(), Part());
    }
    auto patchEdgeObEdge = [&](const nc13::Patch& pp, std::size_t e, int& sign) {
        const label a = pp.meshPoints[static_cast<std::size_t>(pp.edges[e][0])];
        const label b = pp.meshPoints[static_cast<std::size_t>(pp.edges[e][1])];
        const label obe = obEdgeOf.at(edgeKey(a, b));
        const auto me = obMeshEdge(obe);
        sign = compareEdges(a, b, me[0], me[1]);
        return obe;
    };

    // intersectNonConformalCyclic, owner then neighbour of each couple.
    for (NcCouple& c : couples) {
        const label srcStart = mesh.patches[static_cast<std::size_t>(c.srcPatch)].start;
        const label tgtStart = mesh.patches[static_cast<std::size_t>(c.tgtPatch)].start;
        for (int side = 0; side < 2; ++side) {
            const bool owner = side == 0;
            const auto& faceOther = owner ? c.ict.srcLocalTgtFaces : c.ict.tgtLocalSrcFaces;
            const auto& cpls = owner ? c.ict.srcCouples : c.ict.tgtCouples;
            std::vector<std::array<label, 3>> idx;
            for (std::size_t f = 0; f < faceOther.size(); ++f)
                for (std::size_t i = 0; i < faceOther[f].size(); ++i) {
                    std::array<label, 3> x{static_cast<label>(f), faceOther[f][i], static_cast<label>(i + 1)};
                    if (!owner) std::swap(x[0], x[1]);
                    idx.push_back(x);
                }
            std::sort(idx.begin(), idx.end());
            const label start = owner ? srcStart : tgtStart;
            auto& faces = owner ? c.ownFaces : c.nbrFaces;
            auto& ncSf = owner ? c.ownSf : c.nbrSf;
            auto& ncCf = owner ? c.ownCf : c.nbrCf;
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
                    addTo(static_cast<label>(f) + srcStart, c.ict.srcErrorParts[f]);
                auto& pep = patchEdgeParts[c.srcPatch];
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
    for (std::size_t e = 0; e < obParts.size(); ++e) {
        const bool flip = ob.edges[e][0] > ob.edges[e][1];
        if (flip) obParts[e] = -obParts[e];
        if (obN[e] != 0) obParts[e].area = obParts[e].area / static_cast<double>(obN[e]);
        if (flip) obParts[e] = -obParts[e];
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
        std::unordered_map<label, std::vector<label>> pointFaces;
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
        for (std::size_t e = 0; e < ob.edges.size(); ++e) {
            const auto me = obMeshEdge(static_cast<label>(e));
            std::vector<label> edgeFaces;
            for (label f : pointFaces[me[0]]) {
                const auto& fb = pointFaces[me[1]];
                if (std::find(fb.begin(), fb.end(), f) == fb.end()) continue;
                if (edgeDirection(mesh.face(f), mesh.faceSize(f), me[0], me[1]) != 0) edgeFaces.push_back(f);
            }
            label nOrig = 0;
            for (label f : edgeFaces) nOrig += isOrig(f) ? 1 : 0;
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
    std::vector<label> allOrig;
    for (const NcCouple& c : couples)
        for (label p : {c.srcPatch, c.tgtPatch})
            if (std::find(allOrig.begin(), allOrig.end(), p) == allOrig.end()) allOrig.push_back(p);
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
    for (const NcCouple& c : couples) {
        for (std::size_t k = 0; k < c.ownFaces.size(); ++k)
            boundaryFace(mesh.owner[c.ownFaces[k]], c.ownSf[k], c.ownCf[k]);
        for (std::size_t k = 0; k < c.nbrFaces.size(); ++k)
            boundaryFace(mesh.owner[c.nbrFaces[k]], c.nbrSf[k], c.nbrCf[k]);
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

}  // namespace

int runCreateNonConformalCouples(const std::vector<std::string>& argv) {
    std::string caseDir = ".", region, dictPath;
    bool overwrite = true;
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
            } else if (s == "-overwrite") {
            } else if (s == "-noOverwrite") {
                overwrite = false;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela createNonConformalCouples [-case <dir>] [-region <name>] [-noOverwrite]\n"
                             "       [-dict <file>] [<patch1> <patch2>]\n"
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
        const fs::path root(caseDir);
        const fs::path regionPath = region.empty() ? fs::path() : fs::path(region);
        const std::string regionName = region.empty() ? std::string("region0") : region;
        const io::ControlDict control = io::readControlDict(caseDir);
        io::WriteOptions wo = control.writeOptions();
        const StartTime start = startTimeOf(control, caseDir);
        std::cout << "Create time\n\n";
        const std::string pmDir = io::meshInstanceDir(caseDir, region, start.name);
        for (const auto& [name, d] : io::readNamedDictListFile((fs::path(pmDir) / "boundary").string())) {
            const std::string t = d.get<std::string>("type");
            if (t.rfind("nonConformal", 0) == 0) io::refuse(kTool, "a mesh that already has non-conformal patches");
            if (t == "processor" || t == "processorCyclic") io::refuse(kTool, "decomposed meshes");
        }
        io::MeshExtras extras;
        PolyMesh mesh = io::readPolyMesh(pmDir, &extras);
        const std::vector<PPoint> ptsD = readMeshPointsDouble(pmDir);
        std::vector<V3> pts(ptsD.size());
        for (std::size_t i = 0; i < ptsD.size(); ++i) pts[i] = V3{ptsD[i][0], ptsD[i][1], ptsD[i][2]};
        std::vector<std::string> types(mesh.patches.size());
        for (std::size_t p = 0; p < mesh.patches.size(); ++p)
            types[p] = p < extras.patches.size() ? extras.patches[p].type : mesh.patches[p].type;
        auto patchIndex = [&](const std::string& n) {
            for (std::size_t p = 0; p < mesh.patches.size(); ++p)
                if (mesh.patches[p].name == n) return static_cast<label>(p);
            throw std::runtime_error("Cannot find patch " + n);
        };
        // The couples: the two patches given, or createNonConformalCouplesDict.
        std::vector<CoupleSpec> specs;
        if (!args.empty()) {
            CoupleSpec c;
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
            specs = readCoupleSpecs(io::readDictionary(path), path, regionName);
        }
        if (specs.empty()) io::refuse(kTool, "a dictionary without couples");
        std::vector<NcCouple> couples(specs.size());
        for (std::size_t k = 0; k < specs.size(); ++k) {
            couples[k].srcPatch = patchIndex(specs[k].patches[0]);
            couples[k].tgtPatch = patchIndex(specs[k].patches[1]);
            if (couples[k].srcPatch == couples[k].tgtPatch) io::refuse(kTool, "a patch coupled to itself");
        }
        // Edges the original patches share with coupled patches would be
        // synchronised across them (not ported).
        {
            std::vector<char> onOrig(static_cast<std::size_t>(mesh.nPoints()), 0);
            for (const NcCouple& c : couples)
                for (label p : {c.srcPatch, c.tgtPatch}) {
                    const Patch& pp = mesh.patches[static_cast<std::size_t>(p)];
                    for (label f = pp.start; f < pp.start + pp.size; ++f)
                        for (label i = 0; i < mesh.faceSize(f); ++i)
                            onOrig[static_cast<std::size_t>(mesh.face(f)[i])] = 1;
                }
            for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
                const std::string& t = types[p];
                if (t.find("yclic") == std::string::npos) continue;
                const Patch& pp = mesh.patches[p];
                for (label f = pp.start; f < pp.start + pp.size; ++f)
                    for (label i = 0; i < mesh.faceSize(f); ++i)
                        if (onOrig[static_cast<std::size_t>(mesh.face(f)[i])])
                            io::refuse(kTool, "original patches that touch the coupled patch " + pp.name);
            }
        }
        auto faces = [&](label p) {
            std::vector<std::vector<label>> fs;
            const auto& pp = mesh.patches[static_cast<std::size_t>(p)];
            for (label f = pp.start; f < pp.start + pp.size; ++f)
                fs.emplace_back(mesh.face(f), mesh.face(f) + mesh.faceSize(f));
            return fs;
        };
        // nonConformalBoundary: point normals of the owner original
        // patches' boundary (each patch once, in couple order).
        std::vector<label> ownerOrig;
        for (const NcCouple& c : couples)
            if (std::find(ownerOrig.begin(), ownerOrig.end(), c.srcPatch) == ownerOrig.end())
                ownerOrig.push_back(c.srcPatch);
        std::unordered_map<label, V3> meshPointNormal;
        {
            std::vector<std::vector<label>> obFaces;
            for (label p : ownerOrig)
                for (auto& f : faces(p)) obFaces.push_back(std::move(f));
            const nc13::Patch ob = nc13::makePatch(obFaces, pts);
            std::vector<V3> pn(ob.localPoints.size());
            for (std::size_t f = 0; f < ob.size(); ++f) {
                const V3 n = nc13::normalised(ob.faceAreas[f]);
                for (label q : ob.localFaces[f]) pn[static_cast<std::size_t>(q)] += n;
            }
            for (std::size_t q = 0; q < pn.size(); ++q)
                meshPointNormal[ob.meshPoints[q]] = pn[q] / (nc13::mag(pn[q]) + nc13::kVSmall);
        }

        for (const CoupleSpec& c : specs) {
            std::cout << "Adding nonConformalCyclic interfaces between patches: \n    (" << c.patches[0] << ' '
                      << c.patches[1] << ")\nIn regions: \n    (" << regionName << ' ' << regionName
                      << ")\nNamed:\n    (" << c.names[0] << ' ' << c.names[1] << ")\nWith transform: \n";
            for (const auto& [k, v] : transformEntries(c, true))
                std::cout << "    " << k << std::string(k.size() < 15 ? 16 - k.size() : 1, ' ') << v << ";\n";
            std::cout << "\n";
        }
        // The intersections, in patch order of the owner patches.
        for (std::size_t k = 0; k < couples.size(); ++k) {
            NcCouple& cpl = couples[k];
            cpl.src = nc13::makePatch(faces(cpl.srcPatch), pts);
            cpl.tgt = nc13::makePatch(faces(cpl.tgtPatch), pts);
            std::vector<V3> pn(cpl.src.localPoints.size());
            for (std::size_t q = 0; q < pn.size(); ++q) pn[q] = meshPointNormal.at(cpl.src.meshPoints[q]);
            const nc13::Transformer tr = transformerOf(specs[k]);
            const bool moves = tr.rotates || tr.translates;
            cpl.ict.update(cpl.src, pn, cpl.tgt, specs[k].patches[0], specs[k].patches[1], std::cout, "",
                           moves ? &tr : nullptr, transformStr(specs[k]));
        }
        stitch(mesh, pts, types, couples, std::cout);
        std::cout << "\n";

        // The new patches: the couple, then the error patches, all empty.
        const label nF = mesh.nFaces();
        auto addPatch = [&](const std::string& name, const std::string& type,
                            std::vector<std::pair<std::string, std::string>> entries) {
            Patch p;
            p.name = name;
            p.type = type;
            p.start = nF;
            p.size = 0;
            mesh.patches.push_back(p);
            io::PatchInfo info;
            info.name = name;
            info.type = type;
            info.groups = {type};
            info.dict.setText("type", type);
            info.dict.setText("inGroups", "List<word> 1(" + type + ")");
            // (verbatim: the transform entries carry 16 digits)
            for (const auto& [k, v] : entries) info.dict.set(k, io::TokenList{io::Token::makeWord(v)});
            extras.patches.resize(mesh.patches.size() - 1);
            extras.patches.push_back(info);
        };
        for (const CoupleSpec& c : specs)
            for (int side = 0; side < 2; ++side) {
                std::vector<std::pair<std::string, std::string>> e = {{"matchTolerance", "0.0001"},
                                                                      {"neighbourPatch", c.names[1 - side]}};
                for (auto& kv : transformEntries(c, side == 0)) e.push_back(kv);
                e.emplace_back("originalPatch", c.patches[side]);
                if (c.moveUpdate != "always") e.emplace_back("moveUpdate", c.moveUpdate);
                addPatch(c.names[side], "nonConformalCyclic", e);
            }
        std::vector<std::string> errorDone;
        for (const CoupleSpec& c : specs)
            for (const std::string& p : c.patches) {
                if (std::find(errorDone.begin(), errorDone.end(), p) != errorDone.end()) continue;
                errorDone.push_back(p);
                addPatch("nonConformalError_on_" + p, "nonConformalError", {{"originalPatch", p}});
            }
        extras.topoChangeNote = true;

        std::string timeName = start.name;
        fs::path outDir = pmDir;
        std::string location = fs::relative(fs::path(pmDir), root).lexically_normal().string();
        if (!overwrite) {
            timeName = io::timeName(start.value + control.deltaT, control);
            outDir = root / timeName / regionPath / "polyMesh";
            location = (fs::path(timeName) / regionPath / "polyMesh").string();
        }
        std::cout << "Writing mesh to " << timeName << "\n\n";
        io::WriteOptions mwo = wo;
        mwo.precision = std::max(10, wo.precision);
        mwo.pointsMinPrecision = 0;
        io::writePolyMesh(mesh, outDir.string(), mwo, &extras, location);
        const std::pair<const std::vector<io::Zone>*, std::array<const char*, 3>> zl[] = {
            {&extras.cellZones, {"cellZones", "cellZoneList", "cellLabels"}},
            {&extras.faceZones, {"faceZones", "faceZoneList", "faceLabels"}},
            {&extras.pointZones, {"pointZones", "pointZoneList", "pointLabels"}}};
        for (const auto& [zs, n] : zl)
            if (!zs->empty()) io::writeZones(*zs, (outDir / n[0]).string(), n[1], n[2], mwo, location, true);

        // fvMesh/polyFaces: the poly faces of the non-conformal patches.
        const fs::path fvDir = outDir.parent_path() / "fvMesh";
        const std::string fvLocation = (fs::path(location).parent_path() / "fvMesh").string();
        std::string text = io::fileHeader("surfaceLabelField", fvLocation, "polyFaces", mwo);
        text += "dimensions      [];\n\ninternalField   uniform -1;\n\nboundaryField\n{\n";
        auto labels = [&](const std::vector<label>& v) {
            std::string out = "nonuniform List<label> ";
            if (mwo.binary) {
                // (32-bit labels; an empty list has no parentheses.)
                out += "\n" + std::to_string(v.size()) + "\n";
                if (!v.empty()) {
                    out += "(";
                    for (label x : v) {
                        const std::int32_t y = static_cast<std::int32_t>(x);
                        out.append(reinterpret_cast<const char*>(&y), sizeof y);
                    }
                    out += ")";
                }
                return out + ";";
            }
            bool uniform = v.size() > 1;
            for (label x : v) uniform = uniform && x == v[0];
            if (uniform) return out + std::to_string(v.size()) + "{" + std::to_string(v[0]) + "};";
            if (v.size() <= 10) {
                out += std::to_string(v.size()) + "(";
                for (std::size_t i = 0; i < v.size(); ++i) out += (i ? " " : "") + std::to_string(v[i]);
                return out + ");";
            }
            out += "\n" + std::to_string(v.size()) + "\n(\n";
            for (label x : v) out += std::to_string(x) + "\n";
            return out + ")\n;";
        };
        for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
            const std::string& name = mesh.patches[p].name;
            const std::string& type = extras.patches[p].type;
            text += "    " + name + "\n    {\n";
            if (type.rfind("nonConformal", 0) != 0) {
                text += "        type            polyFaces;\n    }\n";
                continue;
            }
            const std::vector<label> none;
            const std::vector<label>* v = &none;
            for (std::size_t k = 0; k < specs.size(); ++k) {
                if (name == specs[k].names[0]) v = &couples[k].ownFaces;
                if (name == specs[k].names[1]) v = &couples[k].nbrFaces;
            }
            text += "        type            nonConformalPolyFaces;\n        patchType       " + type +
                    ";\n        size            " + std::to_string(v->size()) + ";\n        value           " +
                    labels(*v) + "\n    }\n";
        }
        text += "}\n" + io::fileFooter();
        fs::create_directories(fvDir);
        io::writeFileContents((fvDir / "polyFaces").string(), text, mwo.compress);
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela createNonConformalCouples):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
