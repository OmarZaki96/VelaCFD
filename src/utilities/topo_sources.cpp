// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// topoSet sources. Inclusion rules, matched against OpenFOAM v1912's
// setFields on meshes with cell centres exactly on the source boundaries:
//  - boxes and rotated boxes include their boundary;
//  - spheres and cylinders exclude it (the outer radius, the inner radius
//    when one is given, and the cylinder end planes).
#include "vela/utilities/topo_sources.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <iostream>
#include <limits>
#include <map>
#include <regex>
#include <sstream>
#include <stdexcept>

#include "field_files.hpp"
#include "mesh_quality.hpp"
#include "vela/lagrangian/random.hpp"
#ifndef VELA_SINGLE_PRECISION
#include "foam_octree.hpp"
#include "tri_surface_io.hpp"
#endif
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/values.hpp"
#include "vela/models/ras.hpp"

namespace vela::utilities {

namespace {

struct NameMatcher {
    std::string text;  // as OpenFOAM prints it ("walls" or "\"wal.*\"")
    bool regex = false;
    std::regex re;
    std::string literal;
    bool matches(const std::string& s) const { return regex ? std::regex_match(s, re) : s == literal; }
};

// A word or a list of words / quoted regular expressions ("wordRes").
std::vector<NameMatcher> readNames(const io::Dictionary& dict, const std::string& key) {
    const io::TokenList& toks = dict.lookupStream(key);
    std::vector<NameMatcher> out;
    auto add = [&](const io::Token& t) {
        NameMatcher m;
        if (t.type == io::Token::Type::String) {
            m.regex = true;
            m.re = std::regex(t.text);
            m.text = "\"" + t.text + "\"";
        } else if (t.isWord()) {
            m.literal = t.text;
            m.text = t.text;
        } else {
            throw std::runtime_error(dict.path() + "/" + key + ": expected a name, found '" + t.toString() + "'");
        }
        out.push_back(std::move(m));
    };
    std::size_t i = 0;
    if (i < toks.size() && toks[i].isLabel()) ++i;  // optional list size
    if (i < toks.size() && toks[i].isPunct('(')) {
        for (++i; i < toks.size() && !toks[i].isPunct(')'); ++i) add(toks[i]);
    } else {
        for (; i < toks.size(); ++i) add(toks[i]);
    }
    return out;
}

// First of `keys` found in the dictionary (OpenFOAM's older spellings).
std::string firstKey(const io::Dictionary& dict, std::initializer_list<const char*> keys) {
    for (const char* k : keys)
        if (dict.found(k)) return k;
    std::string list;
    for (const char* k : keys) list += std::string(list.empty() ? "" : " or ") + "'" + k + "'";
    throw std::runtime_error("Entry " + list + " not found in dictionary \"" + dict.path() + "\"");
}

std::string namesText(const std::vector<NameMatcher>& names) {
    std::string s = std::to_string(names.size()) + "(";
    for (std::size_t i = 0; i < names.size(); ++i) s += (i ? " " : "") + names[i].text;
    return s + ")";
}

// v2412 warnings after an "Adding ..." line (raw lines, printed by the
// caller after the source's message).
std::string g_afterMessage;

// polyMesh::findCell(p) (CELL_TETS): indexedOctree::findInside on the
// mesh's cell tree (points' bounds extended at random by 1e-4 with seed
// 261782, then by ROOTVSMALL; levels 8, leaf 10, duplicity 5).
label meshFindCell(const PolyMesh& mesh, const MeshGeometry& geo, const Vec3& p) {
#ifdef VELA_SINGLE_PRECISION
    (void)mesh;
    (void)geo;
    (void)p;
    io::refuse("topoSet", "cell search in single-precision builds");
#else
    const auto cells = quality::cellFaces(mesh);
    const auto base = quality::faceBasePoints(mesh, geo);
    if (mesh.nCells == 0 || mesh.points.empty()) return -1;
    octree::Box bb{mesh.points[0], mesh.points[0]};
    for (const Vec3& q : mesh.points) {
        bb.min = Vec3{std::min(bb.min.x, q.x), std::min(bb.min.y, q.y), std::min(bb.min.z, q.z)};
        bb.max = Vec3{std::max(bb.max.x, q.x), std::max(bb.max.y, q.y), std::max(bb.max.z, q.z)};
    }
    {
        lagrangian::CloudRandom rnd(261782);
        Vec3 span = bb.max - bb.min;
        const double minSpan = 1e-4 * mag(span);
        span = Vec3{std::max(span.x, minSpan), std::max(span.y, minSpan), std::max(span.z, minSpan)};
        const double a0 = rnd.sample01(), a1 = rnd.sample01(), a2 = rnd.sample01();
        const double b0 = rnd.sample01(), b1 = rnd.sample01(), b2 = rnd.sample01();
        const double rootVSmall = 1.0e-150;  // ROOTVSMALL
        bb.min = Vec3{bb.min.x - 1e-4 * a0 * span.x - rootVSmall, bb.min.y - 1e-4 * a1 * span.y - rootVSmall,
                      bb.min.z - 1e-4 * a2 * span.z - rootVSmall};
        bb.max = Vec3{bb.max.x + 1e-4 * b0 * span.x + rootVSmall, bb.max.y + 1e-4 * b1 * span.y + rootVSmall,
                      bb.max.z + 1e-4 * b2 * span.z + rootVSmall};
    }
    std::vector<octree::Box> cellBb(static_cast<std::size_t>(mesh.nCells));
    for (label c = 0; c < mesh.nCells; ++c) {
        octree::Box cb{Vec3{1e300, 1e300, 1e300}, Vec3{-1e300, -1e300, -1e300}};
        for (label f : cells[static_cast<std::size_t>(c)])
            for (label k = 0; k < mesh.faceSize(f); ++k) {
                const Vec3& q = mesh.points[static_cast<std::size_t>(mesh.face(f)[k])];
                cb.min = Vec3{std::min(cb.min.x, q.x), std::min(cb.min.y, q.y), std::min(cb.min.z, q.z)};
                cb.max = Vec3{std::max(cb.max.x, q.x), std::max(cb.max.y, q.y), std::max(cb.max.z, q.z)};
            }
        cellBb[static_cast<std::size_t>(c)] = cb;
    }
    octree::Tree tree;
    tree.build(
        bb, mesh.nCells,
        [&](label c, const octree::Box& box) {
            const octree::Box& cb = cellBb[static_cast<std::size_t>(c)];
            return cb.max.x >= box.min.x && cb.min.x <= box.max.x && cb.max.y >= box.min.y && cb.min.y <= box.max.y &&
                   cb.max.z >= box.min.z && cb.min.z <= box.max.z;
        },
        8, 10, 5.0);
    return tree.findInside(p, [&](label c) { return quality::pointInCellTets(mesh, geo, cells, base, c, p); });
#endif
}

// Face pairs (fa, fb) of non-empty cyclic/cyclicSlip patches: face i of a
// patch faces face i of its neighbour patch.
std::vector<std::pair<label, label>> cyclicFacePairs(const PolyMesh& mesh) {
    std::vector<std::pair<label, label>> out;
    for (const Patch& a : mesh.patches) {
        if (a.size == 0 || (a.type != "cyclic" && a.type != "cyclicSlip")) continue;
        const auto it = std::find_if(mesh.patches.begin(), mesh.patches.end(),
                                     [&](const Patch& q) { return q.name == a.coupling.neighbourPatch; });
        if (it == mesh.patches.end() || it->size != a.size) continue;
        for (label i = 0; i < a.size; ++i) out.emplace_back(a.start + i, it->start + i);
    }
    return out;
}

// v2412 polyBoundaryMesh::patchSet + patchToFace/patchToCell warnings for
// names matching no patch: one per unmatched name, then the list.
void esiPatchWarnings(const std::vector<NameMatcher>& names, const PolyMesh& mesh, const TopoContext& ctx,
                      bool anyFound) {
    bool groups = false;
    if (ctx.extras)
        for (const auto& pi : ctx.extras->patches) groups = groups || !pi.groups.empty();
    for (const auto& n : names) {
        bool hit = false;
        for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
            hit = hit || n.matches(mesh.patches[p].name);
            if (groups && ctx.extras && p < ctx.extras->patches.size())
                for (const auto& g : ctx.extras->patches[p].groups) hit = hit || n.matches(g);
        }
        if (!hit)
            g_afterMessage += std::string("--> VelaCFD Warning:\n    Cannot find any patch ") +
                              (groups ? "or group names" : "names") + " matching " +
                              (n.regex ? n.text.substr(1, n.text.size() - 2) : n.text) + "\n";
    }
    if (anyFound) return;
    std::string flat = "(", valid = "(";
    for (std::size_t i = 0; i < names.size(); ++i) flat += (i ? " " : "") + names[i].text;
    for (std::size_t p = 0; p < mesh.patches.size(); ++p) valid += (p ? " " : "") + mesh.patches[p].name;
    g_afterMessage +=
        "--> VelaCFD Warning:\n    Cannot find any patches matching " + flat + ")\nValid names: " + valid + ")\n";
}

std::vector<std::string> readSetNames(const io::Dictionary& dict) {
    if (dict.found("sets")) return dict.get<std::vector<std::string>>("sets");
    return {dict.get<std::string>("set")};
}

std::string listText(const std::vector<std::string>& names) {
    std::string s = std::to_string(names.size()) + "(";
    for (std::size_t i = 0; i < names.size(); ++i) s += (i ? " " : "") + names[i];
    return s + ")";
}

std::vector<label> readSet(const TopoContext& ctx, const std::string& name) {
    const std::string path = ctx.polyMeshDir + "/sets/" + name;
    if (!io::fileExists(path) && !io::fileExists(path + ".gz"))
        throw std::runtime_error("cannot find file \"" + path + "\"");
    return io::readSetLabels(path);
}

void markLabels(const std::vector<label>& labels, std::vector<char>& selected, const char* what) {
    for (label l : labels) {
        if (l < 0 || static_cast<std::size_t>(l) >= selected.size())
            throw std::runtime_error(std::string(what) + " label " + std::to_string(l) + " out of range 0.." +
                                     std::to_string(selected.size()) + "");
        selected[static_cast<std::size_t>(l)] = 1;
    }
}

struct Box {
    Vec3 min, max;
    bool contains(const Vec3& p) const {
        return p.x >= min.x && p.x <= max.x && p.y >= min.y && p.y <= max.y && p.z >= min.z && p.z <= max.z;
    }
};

std::vector<Box> readBoxes(const io::Dictionary& dict) {
    std::vector<Box> boxes;
    if (dict.found("boxes")) {
        const auto pts = dict.get<std::vector<Vec3>>("boxes");
        if (pts.size() % 2) throw std::runtime_error(dict.path() + "/boxes: expected pairs of points (min max)");
        for (std::size_t i = 0; i < pts.size(); i += 2) boxes.push_back({pts[i], pts[i + 1]});
    } else if (dict.found("box")) {
        io::TokenStream ts(dict.lookupStream("box"), dict.path() + "/box");
        Box b;
        io::readValue(ts, b.min);
        io::readValue(ts, b.max);
        ts.expectEnd();
        boxes.push_back(b);
    } else {
        boxes.push_back({dict.get<Vec3>(std::string_view("min")), dict.get<Vec3>(std::string_view("max"))});
    }
    return boxes;
}

std::string boxesText(const std::vector<Box>& boxes) {
    std::string s = std::to_string(boxes.size()) + "(";
    for (std::size_t i = 0; i < boxes.size(); ++i)
        s += (i ? " " : "") + formatVector(boxes[i].min) + " " + formatVector(boxes[i].max);
    return s + ")";
}

void warn(const std::string& msg) { std::cerr << "--> VelaCFD Warning: " << msg << "\n"; }

const std::vector<std::string>& cellSources() {
    static const std::vector<std::string> v = {"boxToCell",          "rotatedBoxToCell",
                                               "sphereToCell",       "cylinderToCell",
                                               "labelToCell",        "cellToCell",
                                               "zoneToCell",         "nearestToCell",
                                               "fieldToCell",        "nbrToCell",
                                               "faceToCell",         "pointToCell",
                                               "regionToCell",       "regionsToCell",
                                               "boundaryToCell",     "patchToCell",
                                               "shapeToCell",        "targetVolumeToCell",
                                               "faceZoneToCell",     "searchableSurfaceToCell",
                                               "clipPlaneToCell",    "cylinderAnnulusToCell",
                                               "patchDistanceToCell"};
    return v;
}
const std::vector<std::string>& faceSources() {
    static const std::vector<std::string> v = {"boxToFace",      "patchToFace",  "labelToFace",    "faceToFace",
                                               "zoneToFace",     "normalToFace", "cellToFace",     "pointToFace",
                                               "boundaryToFace", "sphereToFace", "cylinderToFace", "regionToFace",
                                               "clipPlaneToFace"};
    return v;
}

}  // namespace

namespace {
int g_numberPrecision = 6;
}

void setFormatNumberPrecision(int digits) { g_numberPrecision = digits > 0 ? digits : 6; }

std::string formatNumber(double v) {
    if (v == 0) return "0";
    char buf[64];
    std::snprintf(buf, sizeof buf, "%.*g", g_numberPrecision, v);
    return buf;
}

std::string formatVector(const Vec3& v) {
    return "(" + formatNumber(v.x) + " " + formatNumber(v.y) + " " + formatNumber(v.z) + ")";
}

// OpenFOAM's face::areaNormal: direct for a triangle, else the sum of the
// triangles to the vertex average.
Vec3 faceAreaNormal(const PolyMesh& mesh, label f) {
    const label b = mesh.faceOffsets[f], e = mesh.faceOffsets[f + 1], np = e - b;
    auto P = [&](label q) { return mesh.points[static_cast<std::size_t>(mesh.faceVertices[q])]; };
    if (np == 3) return 0.5 * cross(P(b + 1) - P(b), P(b + 2) - P(b));
    Vec3 c{0, 0, 0};
    for (label q = b; q < e; ++q) c = c + P(q);
    c = (1.0 / static_cast<double>(np)) * c;
    Vec3 n{0, 0, 0};
    for (label q = b; q < e; ++q) {
        const Vec3 a = P(q), nx = P(q + 1 < e ? q + 1 : b);
        n = n + 0.5 * cross(nx - a, c - a);
    }
    return n;
}

// A labelList as OpenFOAM's Info prints it.
std::string labelListText(const std::vector<label>& v) {
    std::ostringstream os;
    const std::size_t n = v.size();
    bool uniform = n > 1;
    for (std::size_t i = 1; i < n && uniform; ++i) uniform = v[i] == v[0];
    if (uniform) {
        os << n << "{" << v[0] << "}";
    } else if (n <= 10) {
        os << n << "(";
        for (std::size_t i = 0; i < n; ++i) os << (i ? " " : "") << v[i];
        os << ")";
    } else {
        os << "\n" << n << "\n(\n";
        for (label x : v) os << x << "\n";
        os << ")";
    }
    return os.str();
}

const std::vector<std::string>& pointSources() {
    static const std::vector<std::string> v = {"boxToPoint",  "labelToPoint",   "pointToPoint",
                                               "zoneToPoint", "nearestToPoint", "cellToPoint",
                                               "faceToPoint", "sphereToPoint",  "cylinderToPoint"};
    return v;
}

std::vector<std::string> supportedTopoSources() {
    std::vector<std::string> all = cellSources();
    all.insert(all.end(), faceSources().begin(), faceSources().end());
    all.insert(all.end(), pointSources().begin(), pointSources().end());
    return all;
}

SetKind topoSourceKind(const std::string& type) {
    for (const auto& s : cellSources())
        if (s == type) return SetKind::cell;
    for (const auto& s : faceSources())
        if (s == type) return SetKind::face;
    for (const auto& s : pointSources())
        if (s == type) return SetKind::point;
    std::string list;
    for (const auto& s : supportedTopoSources()) list += (list.empty() ? "" : ", ") + s;
    io::refuse("topoSet", "source " + type + " is not supported yet. Supported: " + list);
}

namespace {

// sphereToFace/Point, cylinderToFace/Point.
std::string sphereCylinderSource(const std::string& type, const io::Dictionary& dict, const TopoContext& ctx,
                                 SetKind kind, std::vector<char>& selected) {
    const PolyMesh& mesh = *ctx.mesh;
    const MeshGeometry& geo = *ctx.geometry;
    // Face centres or points inside the sphere / between the cylinder's
    // end planes (OpenFOAM's strict comparisons, innerRadius 0 = none).
    if (dict.found("transform")) io::refuse("topoSet", type + " with a transform");
    const bool face = kind == SetKind::face;
    const std::vector<Vec3>& pos = face ? geo.faceCentres : mesh.points;
    const double r = dict.get<double>("radius");
    const double ri = dict.getOrDefault<double>("innerRadius", 0.0);
    const double r2 = r * r, ri2 = ri > 0 ? ri * ri : -1;
    const bool esi = io::esiSince(2206);  // (cylinderToPoint message, since v2206)
    if (type[0] == 's') {
        const Vec3 o = dict.get<Vec3>(std::string_view(firstKey(dict, {"origin", "centre"})));
        for (std::size_t i = 0; i < pos.size(); ++i) {
            const double d2 = magSqr(pos[i] - o);
            if (d2 < r2 && d2 > ri2) selected[i] = 1;
        }
        std::string s = std::string("Adding ") + (face ? "faces" : "points") +
                        " within sphere, origin = " + formatVector(o) + ", radius = " + formatNumber(r);
        if (ri > 0) s += ", innerRadius = " + formatNumber(ri);
        return s;
    }
    const Vec3 p1 = dict.get<Vec3>(std::string_view(firstKey(dict, {"point1", "p1"})));
    const Vec3 p2 = dict.get<Vec3>(std::string_view(firstKey(dict, {"point2", "p2"})));
    const Vec3 axis = p2 - p1;
    const double L2 = magSqr(axis);
    for (std::size_t i = 0; i < pos.size(); ++i) {
        const Vec3 d = pos[i] - p1;
        const double m = dot(d, axis);
        if (m <= 0 || m >= L2) continue;
        const double d2 = dot(d, d) - m * m / L2;
        if (d2 < r2 && d2 > ri2) selected[i] = 1;
    }
    if (!face && esi) {
        std::string s = "Adding points within cylinder, with point1 = " + formatVector(p1) +
                        ", point2 = " + formatVector(p2) + ", radius = " + formatNumber(r);
        if (ri > 0) s += ", inner radius = " + formatNumber(ri);
        return s;
    }
    // (v1912 cylinderToPoint reports faces too.)
    std::string s = "Adding faces with centre within cylinder, with p1 = " + formatVector(p1) +
                    ", p2 = " + formatVector(p2) + ", radius = " + formatNumber(r);
    if (ri > 0) s += ", innerRadius = " + formatNumber(ri);
    return s;
}

std::string applyPointSource(const std::string& type, const io::Dictionary& dict, const TopoContext& ctx,
                             std::vector<char>& selected) {
    const PolyMesh& mesh = *ctx.mesh;
    if (type == "sphereToPoint" || type == "cylinderToPoint")
        return sphereCylinderSource(type, dict, ctx, SetKind::point, selected);
    if (type == "boxToPoint") {
        const auto boxes = readBoxes(dict);
        for (std::size_t i = 0; i < selected.size(); ++i)
            for (const auto& b : boxes)
                if (b.contains(mesh.points[i])) {
                    selected[i] = 1;
                    break;
                }
        return "Adding points that are within boxes " + boxesText(boxes) + " ...";
    }
    if (type == "labelToPoint") {
        markLabels(dict.get<std::vector<label>>("value"), selected, "point");
        return "Adding points mentioned in dictionary ...";
    }
    if (type == "pointToPoint") {
        const auto names = readSetNames(dict);
        for (const auto& n : names) markLabels(readSet(ctx, n), selected, "point");
        return "Adding all elements of pointSet " + listText(names);
    }
    if (type == "zoneToPoint") {
        const auto names = readNames(dict, firstKey(dict, {"zones", "zone", "name"}));
        std::string s = "Adding all points of point zones " + namesText(names) + " ...";
        bool any = false;
        for (const auto& z : ctx.extras->pointZones) {
            bool hit = false;
            for (const auto& n : names) hit = hit || n.matches(z.name);
            if (!hit) continue;
            any = true;
            s += "\nFound matching zone " + z.name + " with " + std::to_string(z.labels.size()) + " points.";
            markLabels(z.labels, selected, "point");
        }
        if (!any) warn("Cannot find any pointZone matching " + namesText(names));
        return s;
    }
    if (type == "nearestToPoint") {
        const auto pts = dict.get<std::vector<Vec3>>("points");
        for (const Vec3& p : pts) {
            label best = -1;
            double bestD = std::numeric_limits<double>::max();
            for (label i = 0; i < mesh.nPoints(); ++i) {
                const double d = magSqr(mesh.points[i] - p);
                if (d < bestD) {
                    bestD = d;
                    best = i;
                }
            }
            if (best >= 0) selected[best] = 1;
        }
        std::string s = "Adding points nearest to " + std::to_string(pts.size()) + "(";
        for (std::size_t i = 0; i < pts.size(); ++i) s += (i ? " " : "") + formatVector(pts[i]);
        return s + ")";
    }
    if (type == "cellToPoint" || type == "faceToPoint") {
        const bool cells = type == "cellToPoint";
        const auto names = readSetNames(dict);
        const std::string option = dict.getOrDefault<std::string>("option", "all");
        if (option != "all") throw std::runtime_error(dict.path() + "/option: " + option + " (all)");
        std::vector<char> in(static_cast<std::size_t>(cells ? mesh.nCells : mesh.nFaces()), 0);
        for (const auto& n : names) markLabels(readSet(ctx, n), in, cells ? "cell" : "face");
        for (label f = 0; f < mesh.nFaces(); ++f) {
            const bool hit =
                cells ? (in[mesh.owner[f]] || (f < mesh.nInternalFaces() && in[mesh.neighbour[f]])) : in[f] != 0;
            if (!hit) continue;
            for (label k = 0; k < mesh.faceSize(f); ++k) selected[mesh.face(f)[k]] = 1;
        }
        // (OpenFOAM 13/14 name the one set read: cellToPoint, faceToPoint)
        if (io::foundationDialect() && names.size() == 1)
            return cells ? "Adding from " + names[0] + " ..." : "Adding points from face in faceSet " + names[0] + " ...";
        return cells ? "Adding points in cellSet " + listText(names)
                     : "Adding points from face in faceSet " + listText(names);
    }
    io::refuse("topoSet", "source " + type + " is not supported yet");
}

}  // namespace

std::string applyTopoSource(const std::string& type, const io::Dictionary& dict, const TopoContext& ctx,
                            std::vector<char>& selected) {
    const PolyMesh& mesh = *ctx.mesh;
    const MeshGeometry& geo = *ctx.geometry;
    const std::vector<Vec3>& centres = ctx.cellCentres ? *ctx.cellCentres : geo.cellCentres;
    const label nCells = mesh.nCells;
    const label nFaces = mesh.nFaces();
    const SetKind kind = topoSourceKind(type);
    selected.assign(static_cast<std::size_t>(kind == SetKind::cell   ? nCells
                                             : kind == SetKind::face ? nFaces
                                                                     : mesh.nPoints()),
                    0);
    if (kind == SetKind::point) return applyPointSource(type, dict, ctx, selected);

    if (type == "boxToCell" || type == "boxToFace") {
        const auto boxes = readBoxes(dict);
        const auto& pts = kind == SetKind::cell ? centres : geo.faceCentres;
        for (std::size_t i = 0; i < selected.size(); ++i)
            for (const auto& b : boxes)
                if (b.contains(pts[i])) {
                    selected[i] = 1;
                    break;
                }
        // (OpenFOAM 13's boxToCell says "center", its boxToFace "centre".)
        return std::string("Adding ") + (kind == SetKind::cell ? "cells" : "faces") +
               (kind == SetKind::cell && io::foundationDialect() ? " with center within boxes "
                                                                 : " with centre within boxes ") +
               boxesText(boxes);
    }
    if (type == "rotatedBoxToCell") {
        const Vec3 o = dict.get<Vec3>(std::string_view("origin"));
        const Vec3 i = dict.get<Vec3>(std::string_view("i"));
        const Vec3 j = dict.get<Vec3>(std::string_view("j"));
        const Vec3 k = dict.get<Vec3>(std::string_view("k"));
        const Vec3 jk = cross(j, k), ki = cross(k, i), ij = cross(i, j);
        const double vol = dot(i, jk);
        if (vol == 0) throw std::runtime_error(dict.path() + ": i, j and k do not span a volume");
        for (label c = 0; c < nCells; ++c) {
            const Vec3 d = centres[c] - o;
            const double a = dot(d, jk) / vol, b = dot(d, ki) / vol, e = dot(d, ij) / vol;
            if (a >= 0 && a <= 1 && b >= 0 && b <= 1 && e >= 0 && e <= 1) selected[c] = 1;
        }
        return "Adding cells with centre within rotated box";
    }
    if (type == "sphereToCell") {
        const Vec3 o = dict.get<Vec3>(std::string_view(firstKey(dict, {"origin", "centre"})));
        const double r = dict.get<double>("radius");
        const double ri = dict.getOrDefault<double>("innerRadius", 0.0);
        const double r2 = r * r, ri2 = ri * ri;
        // closed: the cells on the surface too (OpenFOAM Foundation's sphere
        // zone, used for its fvModels).
        const bool closed = dict.getOrDefault<bool>("closed", false);
        for (label c = 0; c < nCells; ++c) {
            const double d2 = magSqr(centres[c] - o);
            if ((d2 < r2 || (closed && d2 == r2)) && (ri <= 0 || d2 > ri2)) selected[c] = 1;
        }
        std::string s = "Adding cells within sphere, origin = " + formatVector(o) + ", radius = " + formatNumber(r);
        if (ri > 0) s += ", innerRadius = " + formatNumber(ri);
        return s;
    }
    if (type == "cylinderToCell" || (type == "cylinderAnnulusToCell" && !io::foundationDialect())) {
        // point1/point2 (v2012+) or p1/p2; since v2206 cylinderToCell also
        // takes outerRadius for radius, and cylinderAnnulusToCell is
        // cylinderToCell. Before, cylinderAnnulusToCell was its own class
        // (outerRadius, innerRadius) with the same selection.
        const Vec3 p1 = dict.get<Vec3>(std::string_view(firstKey(dict, {"point1", "p1"})));
        const Vec3 p2 = dict.get<Vec3>(std::string_view(firstKey(dict, {"point2", "p2"})));
        const double r = io::esiSince(2206)
                             ? dict.get<double>(std::string_view(firstKey(dict, {"radius", "outerRadius"})))
                             : dict.get<double>(type == "cylinderAnnulusToCell" ? "outerRadius" : "radius");
        const double ri = dict.getOrDefault<double>("innerRadius", 0.0);
        const Vec3 axis = p2 - p1;
        const double L2 = magSqr(axis);
        // (v2606 takes the distance from the axis as |d x axis|^2/|axis|^2.)
        const bool cross2606 = io::esiVersion() >= 2606;
        for (label c = 0; c < nCells; ++c) {
            const Vec3 d = centres[c] - p1;
            const double s = dot(d, axis);
            if (s <= 0 || s >= L2) continue;
            const double d2 = cross2606 ? magSqr(cross(d, axis)) / L2 : magSqr(d) - s * s / L2;
            if (d2 < r * r && (ri <= 0 || d2 > ri * ri)) selected[c] = 1;
        }
        std::string s = "Adding cells with centre within cylinder, with p1 = " + formatVector(p1) +
                        ", p2 = " + formatVector(p2) + ", radius = " + formatNumber(r);
        if (ri > 0) s += ", innerRadius = " + formatNumber(ri);
        return s;
    }
    if (type == "patchDistanceToCell" && io::esiVersion() >= 2606) {
        // OpenFOAM v2606: cells whose patchWave distance (the meshWave wall
        // distance from the named patches, walls corrected) lies in
        // [minDistance, distance].
        const auto names = readNames(dict, dict.found("patches") ? "patches" : "patch");
        const double dist = dict.get<double>("distance");
        const double minDist = dict.getOrDefault<double>("minDistance", 0.0);
        if (dist < 0 || minDist < 0) throw std::runtime_error(dict.path() + ": negative distance");
        if (minDist > dist)
            throw std::runtime_error(dict.path() + ": minDistance (" + formatNumber(minDist) +
                                     ") must not exceed distance (" + formatNumber(dist) + ")");
        std::string flat = "(";
        for (std::size_t i = 0; i < names.size(); ++i) flat += (i ? " " : "") + names[i].text;
        flat += ")";
        std::string msg = "Adding cells within distance [" + formatNumber(minDist) + ", " + formatNumber(dist) +
                          "] from patches: " + flat + " ...";
        PolyMesh marked = mesh;
        label nPatches = 0, nPatchFaces = 0;
        for (std::size_t p = 0; p < marked.patches.size(); ++p) {
            Patch& patch = marked.patches[p];
            bool hit = false;
            for (const auto& n : names) {
                hit = hit || n.matches(patch.name);
                if (ctx.extras && p < ctx.extras->patches.size())
                    for (const auto& g : ctx.extras->patches[p].groups) hit = hit || n.matches(g);
            }
            if (hit) {
                patch.type = "wall";
                ++nPatches;
                nPatchFaces += patch.size;
            } else if (isWallPatchType(patch.type)) {
                patch.type = "patch";
            }
        }
        esiPatchWarnings(names, mesh, ctx, nPatches > 0);
        if (nPatches == 0) return msg;
        msg += "\nComputing distance from " + std::to_string(nPatches) + " patch(es) with " +
               std::to_string(nPatchFaces) + " faces total ...";
        const models::WallDistance wd = models::meshWaveWallDistance(marked, geo, true);
        for (label c = 0; c < nCells; ++c) {
            const double d = wd.cells[static_cast<std::size_t>(c)];
            if (d >= minDist && d <= dist) selected[c] = 1;
        }
        return msg;
    }
    if (type == "searchableSurfaceToCell") {
        // Cells whose centre the closed analytic surface encloses (OpenFOAM
        // v2412's getVolumeType of box, sphere and cylinder).
        if (dict.found("transform")) io::refuse("topoSet", dict.path() + ": searchableSurfaceToCell transform");
        std::string st =
            dict.found("surfaceType") ? dict.get<std::string>("surfaceType") : dict.get<std::string>("surface");
        if (st.rfind("searchable", 0) == 0 && st.size() > 10)
            st = std::string(1, static_cast<char>(std::tolower(static_cast<unsigned char>(st[10])))) + st.substr(11);
        std::string full;
        if (st == "cylinder") {
            const Vec3 p1 = dict.get<Vec3>(std::string_view("point1"));
            const Vec3 p2 = dict.get<Vec3>(std::string_view("point2"));
            const double r = dict.get<double>("radius");
            const Vec3 dir = p2 - p1;
            const double magDir = std::sqrt(magSqr(dir));
            const Vec3 unit = dir / static_cast<scalar>(magDir);
            for (label c = 0; c < nCells; ++c) {
                Vec3 v = centres[c] - p1;
                const double par = dot(v, unit);
                if (par < 0 || par > magDir) continue;
                v = v - static_cast<scalar>(par) * unit;
                if (std::sqrt(magSqr(v)) <= r) selected[c] = 1;
            }
            full = "searchableCylinder";
        } else if (st == "sphere") {
            const Vec3 o = dict.get<Vec3>(std::string_view(firstKey(dict, {"origin", "centre"})));
            const double r = dict.get<double>("radius");
            const double r2 = r * r;
            for (label c = 0; c < nCells; ++c)
                if (magSqr(centres[c] - o) <= r2) selected[c] = 1;
            full = "searchableSphere";
        } else if (st == "box") {
            const Vec3 lo = dict.get<Vec3>(std::string_view("min"));
            const Vec3 hi = dict.get<Vec3>(std::string_view("max"));
            for (label c = 0; c < nCells; ++c) {
                const Vec3& p = centres[c];
                if (p.x >= lo.x && p.x <= hi.x && p.y >= lo.y && p.y <= hi.y && p.z >= lo.z && p.z <= hi.z)
                    selected[c] = 1;
            }
            full = "searchableBox";
        } else if (st == "triSurfaceMesh" || st == "closedTriSurfaceMesh") {
            // A closed triangulated surface from constant/triSurface: the
            // nearest triangle's side (triSurfaceMesh::getVolumeType).
#ifdef VELA_SINGLE_PRECISION
            io::refuse("topoSet", dict.path() + ": searchableSurfaceToCell " + st +
                                      " in a single-precision build (the surface search needs double precision)");
#else
            const std::string file = dict.getOrDefault<std::string>("surfaceName", ctx.caseName);
            namespace fs = std::filesystem;
            fs::path root = fs::path(ctx.polyMeshDir).parent_path();
            while (!root.empty() && root.has_relative_path() && !fs::is_directory(root / "system"))
                root = root.parent_path();
            const TriSurfaceData d = readTriSurface((root / "constant" / "triSurface" / file).string(), "topoSet");
            const std::vector<char> in = triSurfaceCalcInside(d, centres, "topoSet");
            for (label c = 0; c < nCells; ++c)
                if (in[static_cast<std::size_t>(c)]) selected[c] = 1;
            full = st;
#endif
        } else {
            io::refuse("topoSet", dict.path() + ": searchableSurfaceToCell surfaceType " + st +
                                      " (box, sphere, cylinder and triSurfaceMesh are supported)");
        }
        const std::string name = dict.getOrDefault<std::string>("surfaceName", ctx.caseName);
        return "Adding cells enclosed by surface '" + (name.empty() ? std::string("surface") : name) +
               "' (type: " + full + ") ...";
    }
    if (type == "sphereToFace" || type == "cylinderToFace")
        return sphereCylinderSource(type, dict, ctx, kind, selected);
    if (type == "clipPlaneToCell" || type == "clipPlaneToFace") {
        // v2412: cell (face) centres strictly above the plane.
        if (dict.found("transform")) io::refuse("topoSet", type + " with a transform");
        const Vec3 pt = dict.get<Vec3>(std::string_view("point"));
        const Vec3 nrm = dict.get<Vec3>(std::string_view("normal"));
        const bool cellKind = kind == SetKind::cell;
        const auto& pts = cellKind ? centres : geo.faceCentres;
        for (std::size_t i = 0; i < selected.size(); ++i)
            if (dot(pts[i] - pt, nrm) > 0) selected[i] = 1;
        return std::string("Adding ") + (cellKind ? "cells" : "faces") + " with centres above plane at " +
               formatVector(pt) + " with normal " + formatVector(nrm);
    }
    if (type == "shapeToCell") {
        // cellShape model hex: six quadrilaterals on eight points and twelve
        // edges (other models and splitHex are not matched yet).
        const std::string shape = dict.get<std::string>("shape");
        if (shape != "hex") io::refuse("topoSet", "shapeToCell shape " + shape + " (only hex)");
        std::vector<std::vector<label>> cf(static_cast<std::size_t>(nCells));
        for (label f = 0; f < nFaces; ++f) {
            cf[static_cast<std::size_t>(mesh.owner[f])].push_back(f);
            if (f < mesh.nInternalFaces()) cf[static_cast<std::size_t>(mesh.neighbour[f])].push_back(f);
        }
        for (label c = 0; c < nCells; ++c) {
            const auto& fs = cf[static_cast<std::size_t>(c)];
            if (fs.size() != 6) continue;
            std::vector<label> pts;
            std::vector<std::pair<label, label>> edges;
            bool quads = true;
            for (label f : fs) {
                if (mesh.faceSize(f) != 4) {
                    quads = false;
                    break;
                }
                for (label i = 0; i < 4; ++i) {
                    const label a = mesh.face(f)[i], b = mesh.face(f)[(i + 1) % 4];
                    pts.push_back(a);
                    edges.emplace_back(std::min(a, b), std::max(a, b));
                }
            }
            if (!quads) continue;
            std::sort(pts.begin(), pts.end());
            std::sort(edges.begin(), edges.end());
            if (std::unique(pts.begin(), pts.end()) - pts.begin() == 8 &&
                std::unique(edges.begin(), edges.end()) - edges.begin() == 12)
                selected[static_cast<std::size_t>(c)] = 1;
        }
        return "Adding all " + shape + " cells ...";
    }
    if (type == "targetVolumeToCell") {
        // Bisect a plane (fixed normal through the origin) until the cells
        // with centres below it hold just under the target volume.
        const double vol = dict.get<double>("volume");
        if (vol < 0) throw std::runtime_error(dict.path() + "/volume: must be >= 0");
        const Vec3 normal = dict.get<Vec3>(std::string_view("normal"));
        const std::string maskName = dict.getOrDefault<std::string>("set", "");
        double total = 0;
        for (label c = 0; c < nCells; ++c) total += geo.cellVolumes[static_cast<std::size_t>(c)];
        std::string s =
            "Adding cells up to target volume " + formatNumber(vol) + " out of total volume " + formatNumber(total);
        if (vol <= 0) return s;
        std::vector<char> mask(static_cast<std::size_t>(nCells), 1);
        label nTot = nCells;
        if (!maskName.empty()) {
            s += "\nOperating on subset defined by cellSet " + maskName;
            std::fill(mask.begin(), mask.end(), 0);
            const auto labels = readSet(ctx, maskName);
            markLabels(labels, mask, "cell");
            nTot = static_cast<label>(std::count(mask.begin(), mask.end(), 1));
        }
        const std::vector<Vec3>& cc = geo.cellCentres;
        std::vector<char> sel(static_cast<std::size_t>(nCells), 0);
        auto selectCells = [&](double comp) {
            label n = 0;
            for (label c = 0; c < nCells; ++c) {
                const bool in =
                    mask[static_cast<std::size_t>(c)] && dot(cc[static_cast<std::size_t>(c)], normal) < comp;
                sel[static_cast<std::size_t>(c)] = in;
                n += in;
            }
            return n;
        };
        auto volumeOf = [&]() {
            double v = 0;
            for (label c = 0; c < nCells; ++c)
                if (sel[static_cast<std::size_t>(c)]) v += geo.cellVolumes[static_cast<std::size_t>(c)];
            return v;
        };
        // boundBox::points() corners (hex order); OpenFOAM only lowers the
        // minimum when a corner does not raise the maximum.
        Vec3 lo = mesh.points.empty() ? Vec3{} : mesh.points[0], hi = lo;
        for (const Vec3& q : mesh.points) {
            lo = {std::min(lo.x, q.x), std::min(lo.y, q.y), std::min(lo.z, q.z)};
            hi = {std::max(hi.x, q.x), std::max(hi.y, q.y), std::max(hi.z, q.z)};
        }
        const Vec3 corners[8] = {{lo.x, lo.y, lo.z}, {hi.x, lo.y, lo.z}, {hi.x, hi.y, lo.z}, {lo.x, hi.y, lo.z},
                                 {lo.x, lo.y, hi.z}, {hi.x, lo.y, hi.z}, {hi.x, hi.y, hi.z}, {lo.x, hi.y, hi.z}};
        double maxComp = -1e300, minComp = 1e300;  // -GREAT, GREAT
        for (const Vec3& q : corners) {
            const double c = dot(q, normal);
            if (c > maxComp)
                maxComp = c;
            else if (c < minComp)
                minComp = c;
        }
        if (selectCells(maxComp) != nTot)
            io::refuse("topoSet", "targetVolumeToCell whose bounding plane does not select every cell");
        double low = minComp, high = maxComp;
        const double tolerance = 1e-15 * 100 * (maxComp - minComp);  // SMALL*100
        while (high - low > tolerance) {
            const double mid = 0.5 * (low + high);
            const label nSel = selectCells(mid);
            const double v = volumeOf();
            if (v < vol) {
                low = mid;
                if (nSel == selectCells(high)) break;
            } else {
                high = mid;
                if (nSel == selectCells(low)) break;
            }
        }
        label nSel = selectCells(high);
        double v = volumeOf();
        if (!(v < vol)) {
            nSel = selectCells(low);
            v = volumeOf();
            if (!(v < vol)) io::refuse("topoSet", "targetVolumeToCell that does not converge onto a plane");
        }
        for (label c = 0; c < nCells; ++c)
            if (sel[static_cast<std::size_t>(c)]) selected[static_cast<std::size_t>(c)] = 1;
        return s + "\nSelected " + std::to_string(nSel) + " with actual volume " + formatNumber(v);
    }
    if (type == "faceZoneToCell") {
        if (io::esiVersion() < 2412) io::refuse("topoSet", "faceZoneToCell in the v1912 dialect");
        const auto names = readNames(dict, firstKey(dict, {"zones", "zone", "name"}));
        const std::string option = dict.get<std::string>("option");
        if (option != "front" && option != "back" && option != "both")
            throw std::runtime_error(dict.path() + "/option: " + option + " (front, back or both)");
        std::string flat = "(";
        for (std::size_t i = 0; i < names.size(); ++i) flat += (i ? " " : "") + names[i].text;
        flat += ")";
        std::string s = "Adding all " + option + " cells of face zones " + flat + " ...";
        bool any = false;
        for (const auto& z : ctx.extras->faceZones) {
            bool hit = false;
            for (const auto& n : names) hit = hit || n.matches(z.name);
            if (!hit) continue;
            any = true;
            // front = the side the face points to: neighbour, or owner when flipped.
            auto side = [&](bool front) {
                label count = 0;
                for (std::size_t k = 0; k < z.labels.size(); ++k) {
                    const label f = z.labels[k];
                    const bool fl = k < z.flipMap.size() && z.flipMap[k];
                    const label nb = f < mesh.nInternalFaces() ? mesh.neighbour[f] : -1;
                    const label c = (front != fl) ? nb : mesh.owner[f];
                    ++count;
                    if (c >= 0 && c < nCells) selected[static_cast<std::size_t>(c)] = 1;
                }
                return count;
            };
            s += "\nUsing matching zone " + z.name;
            if (option == "front") s += " [front] cells:";
            if (option == "back") s += " : [back] cells:";
            if (option == "both") s += " : [front/back] cells:";
            if (option != "back") s += " " + std::to_string(side(true));
            if (option != "front") s += " " + std::to_string(side(false));
        }
        if (!any) {
            std::string valid = "(";
            for (std::size_t i = 0; i < ctx.extras->faceZones.size(); ++i)
                valid += (i ? " " : "") + ctx.extras->faceZones[i].name;
            g_afterMessage += "--> VelaCFD Warning:\n    Cannot find any faceZone matching " + flat +
                              "\nValid names: " + valid + ")\n";
        }
        return s;
    }
    if (type == "regionToFace") {
        // The faces of the set (or zone) edge-connected to the one whose
        // centre is nearest nearPoint.
        const Vec3 near = dict.get<Vec3>(std::string_view("nearPoint"));
        std::string name;
        bool isZone = false;
        std::vector<label> ids;
        if (dict.found("set")) {
            name = dict.get<std::string>("set");
            ids = readSet(ctx, name);
            std::sort(ids.begin(), ids.end());
            ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
        } else {
            if (io::esiVersion() < 2412) dict.get<std::string>("set");
            name = dict.get<std::string>("zone");
            isZone = true;
            const auto& zones = ctx.extras->faceZones;
            const auto it = std::find_if(zones.begin(), zones.end(), [&](const io::Zone& z) { return z.name == name; });
            if (it == zones.end()) throw std::runtime_error("cannot find faceZone " + name);
            ids = it->labels;
        }
        std::string s = std::string("Adding all faces of connected region of ") + (isZone ? "zone " : "set ") + name +
                        " starting from point " + formatVector(near) + " ...\nLoading subset " + name +
                        " to delimit search region.";
        if (ids.empty()) io::refuse("topoSet", "regionToFace on an empty set");
        std::size_t best = 0;
        double bestD = 0;
        for (std::size_t i = 0; i < ids.size(); ++i) {
            const double d2 = magSqr(geo.faceCentres[static_cast<std::size_t>(ids[i])] - near);
            if (i == 0 || d2 < bestD) {
                bestD = d2;
                best = i;
            }
        }
        s += "\nFound nearest face at " + formatVector(geo.faceCentres[static_cast<std::size_t>(ids[best])]) +
             " on processor 0 face " + std::to_string(best) + " distance " + formatNumber(std::sqrt(bestD));
        // Edge-connected flood fill over the set's faces; cyclic points are
        // merged with their partners (coupled edges carry the wave).
        std::vector<label> rep(static_cast<std::size_t>(mesh.nPoints()));
        for (label q = 0; q < mesh.nPoints(); ++q) rep[static_cast<std::size_t>(q)] = q;
        auto prep = [&](label x) {
            while (rep[static_cast<std::size_t>(x)] != x)
                x = rep[static_cast<std::size_t>(x)] = rep[static_cast<std::size_t>(rep[static_cast<std::size_t>(x)])];
            return x;
        };
        for (const auto& [fa, fb] : cyclicFacePairs(mesh)) {
            const label m = mesh.faceSize(fa);
            if (mesh.faceSize(fb) != m) continue;
            for (label j = 0; j < m; ++j) {
                const label pa = prep(mesh.face(fa)[j]), pb = prep(mesh.face(fb)[(m - j) % m]);
                if (pa != pb) rep[static_cast<std::size_t>(std::max(pa, pb))] = std::min(pa, pb);
            }
        }
        std::map<std::pair<label, label>, std::vector<std::size_t>> edgeFaces;
        for (std::size_t i = 0; i < ids.size(); ++i) {
            const label f = ids[i];
            const label m = mesh.faceSize(f);
            for (label k = 0; k < m; ++k) {
                const label a = prep(mesh.face(f)[k]), b = prep(mesh.face(f)[(k + 1) % m]);
                edgeFaces[{std::min(a, b), std::max(a, b)}].push_back(i);
            }
        }
        std::vector<char> seen(ids.size(), 0);
        std::vector<std::size_t> stack{best};
        seen[best] = 1;
        while (!stack.empty()) {
            const std::size_t i = stack.back();
            stack.pop_back();
            const label f = ids[i];
            const label m = mesh.faceSize(f);
            for (label k = 0; k < m; ++k) {
                const label a = prep(mesh.face(f)[k]), b = prep(mesh.face(f)[(k + 1) % m]);
                for (std::size_t j : edgeFaces[{std::min(a, b), std::max(a, b)}])
                    if (!seen[j]) {
                        seen[j] = 1;
                        stack.push_back(j);
                    }
            }
        }
        for (std::size_t i = 0; i < ids.size(); ++i)
            if (seen[i]) selected[static_cast<std::size_t>(ids[i])] = 1;
        return s;
    }
    if (type == "labelToCell" || type == "labelToFace") {
        markLabels(dict.get<std::vector<label>>("value"), selected, kind == SetKind::cell ? "cell" : "face");
        return std::string("Adding ") + (kind == SetKind::cell ? "cells" : "faces") + " mentioned in dictionary ...";
    }
    if (type == "cellToCell" || type == "faceToFace") {
        const auto names = readSetNames(dict);
        for (const auto& n : names) markLabels(readSet(ctx, n), selected, kind == SetKind::cell ? "cell" : "face");
        return std::string("Adding all elements of ") + (kind == SetKind::cell ? "cellSet " : "faceSet ") +
               listText(names);
    }
    if (type == "zoneToCell" || type == "zoneToFace") {
        const auto names = readNames(dict, firstKey(dict, {"zones", "zone", "name"}));
        const auto& zones = kind == SetKind::cell ? ctx.extras->cellZones : ctx.extras->faceZones;
        const char* what = kind == SetKind::cell ? "cell" : "face";
        std::string s = std::string("Adding all ") + what + "s of " + what + " zones " + namesText(names) + " ...";
        bool any = false;
        for (const auto& z : zones) {
            bool hit = false;
            for (const auto& n : names) hit = hit || n.matches(z.name);
            if (!hit) continue;
            any = true;
            s += "\nFound matching zone " + z.name + " with " + std::to_string(z.labels.size()) + " " + what + "s.";
            markLabels(z.labels, selected, what);
        }
        if (!any) warn(std::string("Cannot find any ") + what + "Zone matching " + namesText(names));
        return s;
    }
    if (type == "nearestToCell") {
        const auto pts = dict.get<std::vector<Vec3>>("points");
        for (const Vec3& p : pts) {
            label best = -1;
            double bestD = std::numeric_limits<double>::max();
            for (label c = 0; c < nCells; ++c) {
                const double d = magSqr(geo.cellCentres[c] - p);
                if (d < bestD) {
                    bestD = d;
                    best = c;
                }
            }
            if (best >= 0) selected[best] = 1;
        }
        std::string s = "Adding cells nearest to " + std::to_string(pts.size()) + "(";
        for (std::size_t i = 0; i < pts.size(); ++i) s += (i ? " " : "") + formatVector(pts[i]);
        return s + ")";
    }
    if (type == "nbrToCell") {
        const label n = dict.get<label>("neighbours");
        std::vector<label> count(static_cast<std::size_t>(nCells), 0);
        for (label f = 0; f < mesh.nInternalFaces(); ++f) {
            ++count[mesh.owner[f]];
            ++count[mesh.neighbour[f]];
        }
        for (label c = 0; c < nCells; ++c)
            if (count[c] <= n) selected[c] = 1;
        return "Adding cells with only " + std::to_string(n) + " or fewer neighbouring cells ...";
    }
    if (type == "fieldToCell") {
        const std::string name = dict.get<std::string>("field");
        const double lo = dict.get<double>("min"), hi = dict.get<double>("max");
        const io::FieldData f = io::readField(ctx.timeDir + "/" + name);
        if (f.nComponents != 1 && f.nComponents != 3)
            io::refuse("topoSet", "fieldToCell on " + f.className + " " + name + " (scalar and vector fields are)");
        const auto v = f.internalValues(static_cast<std::size_t>(nCells));
        double fmin = std::numeric_limits<double>::max(), fmax = -fmin;
        for (label c = 0; c < nCells; ++c) {
            double x = v[c * f.nComponents];
            if (f.nComponents == 3) {
                x = std::sqrt(v[3 * c] * v[3 * c] + v[3 * c + 1] * v[3 * c + 1] + v[3 * c + 2] * v[3 * c + 2]);
            }
            fmin = std::min(fmin, x);
            fmax = std::max(fmax, x);
            if (x >= lo && x <= hi) selected[c] = 1;
        }
        // OpenFOAM prints the field range first (pGreat/-pGreat for an empty mesh).
        return "Field min:" + formatNumber(nCells ? fmin : 1e15) + " max:" + formatNumber(nCells ? fmax : -1e15) +
               "\nAdding all cells with value of field " + name + " within range " + formatNumber(lo) + ".." +
               formatNumber(hi);
    }
    if (type == "faceToCell") {
        const auto names = readSetNames(dict);
        const std::string option = dict.get<std::string>("option");
        if (option != "owner" && option != "neighbour" && option != "any" && option != "all")
            throw std::runtime_error(dict.path() + "/option: " + option + " (owner, neighbour, any or all)");
        std::vector<char> faces(static_cast<std::size_t>(nFaces), 0);
        for (const auto& n : names) markLabels(readSet(ctx, n), faces, "face");
        const label nInt = mesh.nInternalFaces();
        if (option == "all") {
            std::vector<char> any(selected.size(), 0), missing(selected.size(), 0);
            for (label f = 0; f < nFaces; ++f) {
                const label o = mesh.owner[f];
                (faces[f] ? any[o] : missing[o]) = 1;
                if (f < nInt) (faces[f] ? any[mesh.neighbour[f]] : missing[mesh.neighbour[f]]) = 1;
            }
            for (label c = 0; c < nCells; ++c) selected[c] = any[c] && !missing[c];
        } else {
            for (label f = 0; f < nFaces; ++f) {
                if (!faces[f]) continue;
                if (option == "owner" || option == "any") selected[mesh.owner[f]] = 1;
                if ((option == "neighbour" || option == "any") && f < nInt) selected[mesh.neighbour[f]] = 1;
            }
        }
        return "Adding cells according to faceSet " + listText(names);
    }
    if (type == "boundaryToFace") {
        for (label f = mesh.nInternalFaces(); f < nFaces; ++f) selected[f] = 1;
        return "Adding all boundary faces ...";
    }
    if (type == "boundaryToCell") {
        for (label f = mesh.nInternalFaces(); f < nFaces; ++f) selected[mesh.owner[f]] = 1;
        return "Adding all boundary cells ...";
    }
    if (type == "patchToFace") {
        const auto names = readNames(dict, firstKey(dict, {"patches", "patch", "name"}));
        std::string s = "Adding all faces of patches " + namesText(names) + " ...";
        bool any = false;
        std::string found;
        for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
            const Patch& patch = mesh.patches[p];
            bool hit = false;
            for (const auto& n : names) {
                hit = hit || n.matches(patch.name);
                if (ctx.extras && p < ctx.extras->patches.size())
                    for (const auto& g : ctx.extras->patches[p].groups) hit = hit || n.matches(g);
            }
            if (!hit) continue;
            any = true;
            for (label f = 0; f < patch.size; ++f) selected[patch.start + f] = 1;
            found += "Found matching patch " + patch.name + " with " + std::to_string(patch.size) + " faces";
            found += io::esiSince(2306) ? "\n" : ".\n";
        }
        if (io::esiVersion() >= 2412) {  // (not dated: polyBoundaryMesh::patchSet)
            // v2412: the missing-name warnings come before the matches.
            esiPatchWarnings(names, mesh, ctx, any);
            std::istringstream in(found);
            for (std::string l; std::getline(in, l);) g_afterMessage += "    " + l + "\n";
        } else if (!found.empty()) {
            found.pop_back();
            s += "\n" + found;
        }
        if (io::esiVersion() < 2412 && !any) warn("Cannot find any patch matching " + namesText(names));
        return s;
    }
    if (type == "patchToCell") {
        // The owner cells of the faces of the matching patches (names or groups).
        const auto names = readNames(dict, firstKey(dict, {"patches", "patch", "name"}));
        std::string s = "Adding cells associated with patches " + namesText(names) + " ...";
        bool any = false;
        std::string found;
        for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
            const Patch& patch = mesh.patches[p];
            bool hit = false;
            for (const auto& n : names) {
                hit = hit || n.matches(patch.name);
                if (ctx.extras && p < ctx.extras->patches.size())
                    for (const auto& g : ctx.extras->patches[p].groups) hit = hit || n.matches(g);
            }
            if (!hit) continue;
            any = true;
            for (label f = 0; f < patch.size; ++f) selected[static_cast<std::size_t>(mesh.owner[patch.start + f])] = 1;
            found += "Found matching patch " + patch.name + " with " + std::to_string(patch.size) + " faces";
            found += io::esiSince(2306) ? "\n" : ".\n";
        }
        if (io::esiVersion() >= 2412) {  // (not dated: polyBoundaryMesh::patchSet)
            // v2412: the missing-name warnings come before the matches.
            esiPatchWarnings(names, mesh, ctx, any);
            std::istringstream in(found);
            for (std::string l; std::getline(in, l);) g_afterMessage += "    " + l + "\n";
        } else if (!found.empty()) {
            found.pop_back();
            s += "\n" + found;
        }
        if (io::esiVersion() < 2412 && !any) warn("Cannot find any patch matching " + namesText(names));
        return s;
    }
    if (type == "normalToFace") {
        Vec3 n = dict.get<Vec3>(std::string_view("normal"));
        const double tol = dict.get<double>("cos");
        const double m = mag(n);
        if (m == 0) throw std::runtime_error(dict.path() + "/normal: zero vector");
        const Vec3 nOrig = n;
        n = n / m;
        for (label f = 0; f < nFaces; ++f) {
            const Vec3& a = geo.faceAreas[f];
            const double am = mag(a);
            if (am == 0) continue;
            if (std::abs(1.0 - dot(a / am, n)) < tol) selected[f] = 1;
        }
        return "Adding faces according to normal being aligned with " + formatVector(nOrig) + " (to within " +
               formatNumber(tol) + ") ...";
    }
    if (type == "cellToFace") {
        const auto names = readSetNames(dict);
        const std::string option = dict.get<std::string>("option");
        const bool outside = option == "outside" && io::esiSince(2212);
        if (option != "all" && option != "both" && !outside)
            throw std::runtime_error(dict.path() + "/option: " + option +
                                     (io::esiSince(2212) ? " (all, both or outside)" : " (all or both)"));
        std::vector<char> cells(static_cast<std::size_t>(nCells), 0);
        for (const auto& n : names) markLabels(readSet(ctx, n), cells, "cell");
        // Whether the cell across each boundary face is in the set (coupled
        // patches only: cyclic face i faces neighbour-patch face i).
        const label nInt = mesh.nInternalFaces();
        std::vector<char> neiIn(static_cast<std::size_t>(nFaces - nInt), 0);
        std::vector<char> coupled(static_cast<std::size_t>(nFaces - nInt), 0);
        if (option != "all") {
            for (const Patch& a : mesh.patches) {
                if (a.size == 0) continue;
                if (a.type == "cyclic" || a.type == "cyclicSlip") {
                    const auto it = std::find_if(mesh.patches.begin(), mesh.patches.end(),
                                                 [&](const Patch& q) { return q.name == a.coupling.neighbourPatch; });
                    if (it == mesh.patches.end() || it->size != a.size)
                        io::refuse("topoSet", "cellToFace across cyclic patch " + a.name);
                    for (label i = 0; i < a.size; ++i) {
                        coupled[static_cast<std::size_t>(a.start + i - nInt)] = 1;
                        neiIn[static_cast<std::size_t>(a.start + i - nInt)] = cells[mesh.owner[it->start + i]];
                    }
                } else if (a.type == "cyclicAMI" || a.type == "cyclicACMI" || a.type == "processor" ||
                           a.type == "processorCyclic" || a.type == "nonConformalCyclic") {
                    io::refuse("topoSet", "cellToFace " + option + " across " + a.type + " patch " + a.name);
                }
            }
        }
        for (label f = 0; f < nFaces; ++f) {
            const bool o = cells[mesh.owner[f]];
            const bool internal = f < nInt;
            if (option == "all") {
                if (o || (internal && cells[mesh.neighbour[f]])) selected[f] = 1;
            } else if (option == "both") {
                if (internal ? o && cells[mesh.neighbour[f]] : o && coupled[f - nInt] && neiIn[f - nInt])
                    selected[f] = 1;
            } else {
                if (o != (internal ? cells[mesh.neighbour[f]] != 0 : neiIn[f - nInt] != 0)) selected[f] = 1;
            }
        }
        if (io::foundationDialect() && names.size() == 1)
            return "Adding faces according to cellSet " + names[0] + " ...";
        return "Adding faces according to cellSet " + listText(names);
    }
    if (type == "regionToCell" || type == "regionsToCell") {
        // The connected regions (through internal faces, within the cells of
        // `set` when given) holding the inside points.
        std::vector<char> subset(static_cast<std::size_t>(nCells), 1);
        std::string setName;
        if (dict.found("set")) {
            setName = dict.get<std::string>("set");
            std::fill(subset.begin(), subset.end(), 0);
            markLabels(readSet(ctx, setName), subset, "cell");
        }
        if (dict.getOrDefault<label>("nErode", 0) != 0) io::refuse("topoSet", type + " with nErode");
        std::vector<label> parent(static_cast<std::size_t>(nCells));
        for (label c = 0; c < nCells; ++c) parent[c] = c;
        auto find = [&](label x) {
            while (parent[x] != x) x = parent[x] = parent[parent[x]];
            return x;
        };
        for (label f = 0; f < mesh.nInternalFaces(); ++f) {
            const label a = mesh.owner[f], b = mesh.neighbour[f];
            if (subset[a] && subset[b]) parent[find(a)] = find(b);
        }
        for (const auto& [fa, fb] : cyclicFacePairs(mesh)) {
            const label a = mesh.owner[fa], b = mesh.owner[fb];
            if (subset[a] && subset[b]) parent[find(a)] = find(b);
        }
        const auto pts = dict.get<std::vector<Vec3>>("insidePoints");
        std::vector<char> roots(static_cast<std::size_t>(nCells), 0);
        if (type == "regionsToCell") {
            // regionsToCell: the first cell of the subset holding the
            // point (tet decomposition); regions from regionSplit with the
            // faces between subset and non-subset cells blocked.
            for (const Patch& pt : mesh.patches)
                if (pt.size > 0 && (pt.type == "cyclic" || pt.type == "cyclicAMI" || pt.type == "cyclicACMI" ||
                                    pt.type == "cyclicSlip" || pt.type == "processor" || pt.type == "processorCyclic" ||
                                    pt.type == "nonConformalCyclic"))
                    io::refuse("topoSet", type + " on a mesh with coupled patches");
            const auto cellsF = quality::cellFaces(mesh);
            const auto base = quality::faceBasePoints(mesh, geo);
            std::vector<label> rp(static_cast<std::size_t>(nCells));
            for (label c = 0; c < nCells; ++c) rp[c] = c;
            auto rfind = [&](label x) {
                while (rp[x] != x) x = rp[x] = rp[rp[x]];
                return x;
            };
            for (label f = 0; f < mesh.nInternalFaces(); ++f) {
                const label a = mesh.owner[f], b = mesh.neighbour[f];
                if (subset[a] == subset[b]) rp[rfind(a)] = rfind(b);
            }
            for (const auto& [fa, fb] : cyclicFacePairs(mesh)) {
                const label a = mesh.owner[fa], b = mesh.owner[fb];
                if (subset[a] == subset[b]) rp[rfind(a)] = rfind(b);
            }
            std::vector<label> number(static_cast<std::size_t>(nCells), -1);
            label nRegions = 0;
            for (label c = 0; c < nCells; ++c) {
                const label r = rfind(c);
                if (number[r] < 0) number[r] = nRegions++;
            }
            std::string s =
                "Adding all cells of connected region containing points " + std::to_string(pts.size()) + "(";
            for (std::size_t i = 0; i < pts.size(); ++i) s += (i ? " " : "") + formatVector(pts[i]);
            s += ") ...";
            if (!setName.empty() && setName != "none")
                s += "\nLoading subset " + setName + " to delimit search region.";
            std::vector<char> keep(static_cast<std::size_t>(nRegions), 0);
            for (const Vec3& p : pts) {
                label cell = -1;
                for (label c = 0; c < nCells && cell < 0; ++c)
                    if (subset[c] && quality::pointInCellTets(mesh, geo, cellsF, base, c, p)) cell = c;
                if (cell < 0) io::refuse("topoSet", type + ": point " + formatVector(p) + " not in the mesh");
                const label r = number[rfind(cell)];
                keep[r] = 1;
                s += "\nFound location " + formatVector(p) + " in cell " + std::to_string(cell) +
                     " on processor 0 in global region " + std::to_string(r) + " out of " + std::to_string(nRegions) +
                     " regions.";
            }
            for (label c = 0; c < nCells; ++c)
                if (subset[c] && keep[number[rfind(c)]]) selected[c] = 1;
            return s;
        }
        // polyMesh::findCell over the whole mesh (a point outside the
        // subset selects nothing).
        const auto cellsF = quality::cellFaces(mesh);
        const auto base = quality::faceBasePoints(mesh, geo);
        std::vector<label> found;
        for (const Vec3& p : pts) {
            // regionsToCell: the first subset cell holding p (tets).
            label best = -1;
            if (type == "regionsToCell") {
                for (label c = 0; c < nCells && best < 0; ++c)
                    if (subset[c] && quality::pointInCellTets(mesh, geo, cellsF, base, c, p)) best = c;
            } else {
                best = meshFindCell(mesh, geo, p);
            }
            if (best < 0) io::refuse("topoSet", type + ": point " + formatVector(p) + " not in the mesh");
            found.push_back(best);
            roots[find(best)] = 1;
        }
        for (label c = 0; c < nCells; ++c)
            if (subset[c] && roots[find(c)]) selected[c] = 1;
        std::string s = "Adding all cells of connected region containing points " + std::to_string(pts.size()) + "(";
        for (std::size_t i = 0; i < pts.size(); ++i) s += (i ? " " : "") + formatVector(pts[i]);
        s += ")";
        if (type == "regionToCell") {
            // OpenFOAM also reports the regions (regionSplit: cells joined
            // across faces whose two cells are both in or both out of the
            // set, numbered in order of their first cell).
            std::vector<label> rp(static_cast<std::size_t>(nCells));
            for (label c = 0; c < nCells; ++c) rp[c] = c;
            auto rfind = [&](label x) {
                while (rp[x] != x) x = rp[x] = rp[rp[x]];
                return x;
            };
            for (label f = 0; f < mesh.nInternalFaces(); ++f) {
                const label a = mesh.owner[f], b = mesh.neighbour[f];
                if (subset[a] == subset[b]) rp[rfind(a)] = rfind(b);
            }
            for (const auto& [fa, fb] : cyclicFacePairs(mesh)) {
                const label a = mesh.owner[fa], b = mesh.owner[fb];
                if (subset[a] == subset[b]) rp[rfind(a)] = rfind(b);
            }
            std::vector<label> number(static_cast<std::size_t>(nCells), -1);
            label nRegions = 0;
            for (label c = 0; c < nCells; ++c) {
                const label r = rfind(c);
                if (number[r] < 0) number[r] = nRegions++;
            }
            s += " ...";
            if (!setName.empty())
                s += std::string(io::esiSince(2406) ? "\nLoading cellSet " : "\nLoading subset ") + setName +
                     " to delimit search region.";
            for (std::size_t k = 0; k < pts.size(); ++k) {
                const Vec3& p = pts[k];
                const label best = found[k];
                s += "\nFound location " + formatVector(p) + " in cell " + std::to_string(best) +
                     " on processor 0 in global region " + std::to_string(number[rfind(best)]) + " out of " +
                     std::to_string(nRegions) + " regions.";
            }
        }
        return s;
    }
    if (type == "pointToCell" || type == "pointToFace") {
        const auto names = readSetNames(dict);
        const std::string option = dict.get<std::string>("option");
        std::vector<char> pts(static_cast<std::size_t>(mesh.nPoints()), 0);
        for (const auto& n : names) markLabels(readSet(ctx, n), pts, "point");
        // Per face: whether any / all of its points are in the set, and
        // whether one of its edges has both points in it.
        auto faceTest = [&](label f, const std::string& opt) {
            const label* v = mesh.face(f);
            const label n = mesh.faceSize(f);
            bool any = false, all = true, edge = false;
            for (label k = 0; k < n; ++k) {
                const bool a = pts[v[k]] != 0;
                any = any || a;
                all = all && a;
                edge = edge || (a && pts[v[(k + 1) % n]]);
            }
            return opt == "any" ? any : opt == "all" ? all : edge;
        };
        if (type == "pointToFace") {
            if (option != "any" && option != "all" && option != "edge")
                throw std::runtime_error(dict.path() + "/option: " + option + " (any, all or edge)");
            for (label f = 0; f < nFaces; ++f)
                if (faceTest(f, option)) selected[f] = 1;
            return "Adding faces according to pointSet " + listText(names);
        }
        if (option != "any" && option != "edge")
            throw std::runtime_error(dict.path() + "/option: " + option + " (any or edge)");
        for (label f = 0; f < nFaces; ++f) {
            if (!faceTest(f, option)) continue;
            selected[mesh.owner[f]] = 1;
            if (f < mesh.nInternalFaces()) selected[mesh.neighbour[f]] = 1;
        }
        return "Adding cells according to pointSet " + listText(names);
    }
    io::refuse("topoSet", "source " + type + " is not supported yet");
}

std::string removingMessage(const std::string& type, std::string line) {
    // The first line that starts with "Adding" (fieldToCell prints the field range first).
    std::size_t at = 0;
    while (line.compare(at, 6, "Adding") != 0) {
        at = line.find('\n', at);
        if (at == std::string::npos) return line;
        ++at;
    }
    line.replace(at, 6, "Removing");
    // regionToFace reports cells when removing.
    if (type == "regionToFace") {
        const auto pos = line.find("Removing all faces of connected");
        if (pos != std::string::npos) line.replace(pos + 13, 5, "cells");
    }
    // OpenFOAM v1912's labelToFace drops a word when removing.
    if (type == "labelToFace") {
        const auto pos = line.find(" mentioned in dictionary");
        if (pos != std::string::npos) line.replace(pos, 24, " mentioned dictionary");
    }
    return line;
}

std::string takeAfterMessage() {
    std::string out;
    out.swap(g_afterMessage);
    return out;
}

std::string esi2412Message(std::string line) {
    // OpenFOAM v2412 rewords most source messages: set and zone lists as
    // "<kind> sets: (a b)", single names as "<kind> set: a", "Using zone",
    // no period after "Found matching patch", "centres within cylinder".
    static const std::vector<std::pair<std::regex, std::string>> rules = [] {
        std::vector<std::pair<std::regex, std::string>> r;
        auto add = [&](const char* a, const char* b) { r.emplace_back(std::regex(a), b); };
        add(R"(^((?:Adding|Removing) all elements of )(cell|face|point)Set \d+\((.*)\)$)", "$1$2 sets: ($3)");
        add(R"(^((?:Adding|Removing) (?:cells|faces) according to )(cell|face|point)Set \d+\((.*)\)$)",
            "$1$2 sets: ($3)");
        add(R"(^((?:Adding|Removing) points in )cellSet \d+\((.*)\)$)", "$1cell sets: ($2)");
        add(R"(^(Adding|Removing) points from face in faceSet \d+\((.*)\)$)", "$1 face points in face sets: ($2)");
        add(R"(^((?:Adding|Removing) all (?:cells|faces|points) of (?:cell|face|point) zones) \d+\((.*)\) \.\.\.$)",
            "$1: ($2) ...");
        add(R"(^Found matching zone (.*) with (\d+) (cells|faces|points)\.$)", "Using zone $1 with $2 $3");
        add(R"(^((?:Adding|Removing) all faces of patches) \d+\((.*)\) \.\.\.$)", "$1: ($2) ...");
        add(R"(^((?:Adding|Removing) cells associated with patches) \d+\((.*)\) \.\.\.$)", "$1: ($2) ...");
        add(R"(^(Found matching patch .* with \d+ faces)\.$)", "$1");
        add(R"(^((?:Adding|Removing) all (?:cells|faces|points) from )(cell|face|point)Set (\S+)(.*)$)",
            "$1$2 set: $3$4");
        add(R"(^(.*orientation pointing (?:away from|into) )cellSet (\S+) \.\.\.$)", "$1cell set: $2 ...");
        add(R"(^((?:Adding|Removing) all faces from )faceZone (\S+) \.\.\.$)", "$1face zone: $2 ...");
        add(R"(^((?:Adding|Removing) (?:cells|faces)) with centre within cylinder, with p1 = (.*), p2 = (.*), radius = (\S+?)(?:, innerRadius = (.*))?$)",
            "$1 with centres within cylinder, with point1 = $2, point2 = $3, radius = $4");
        return r;
    }();
    std::string out;
    std::size_t at = 0;
    while (at <= line.size()) {
        const std::size_t nl = line.find('\n', at);
        std::string one = line.substr(at, nl == std::string::npos ? std::string::npos : nl - at);
        std::smatch m;
        std::string inner;
        // The cylinder's inner radius keeps its value under a new name.
        if (std::regex_search(one, m, std::regex(R"(, innerRadius = (.*)$)")) &&
            one.find("within cylinder") != std::string::npos)
            inner = ", inner radius = " + m[1].str();
        for (const auto& [re, fmt] : rules) {
            if (std::regex_search(one, re)) one = std::regex_replace(one, re, fmt);
        }
        out += one + inner;
        if (nl == std::string::npos) break;
        out += '\n';
        at = nl + 1;
    }
    return out;
}

std::string foundation13Message(std::string line) {
    // OpenFOAM 13 (its topoSetSources library) words some source messages
    // its own way: single set, zone and patch names, "centre = ... and
    // radius", point1/point2, "center within rotated box ", "or less".
    static const std::vector<std::pair<std::regex, std::string>> rules = [] {
        std::vector<std::pair<std::regex, std::string>> r;
        auto add = [&](const char* a, const char* b) { r.emplace_back(std::regex(a), b); };
        add(R"(^((?:Adding|Removing) cells) within sphere, origin = (.*), radius = (\S+)$)",
            "$1 with centre within sphere, with centre = $2 and radius = $3");
        add(R"(^((?:Adding|Removing) cells with centre within cylinder), with p1 = (.*), p2 = (.*), radius = (\S+)$)",
            "$1, with point1 = $2, point2 = $3 and radius = $4");
        add(R"(^((?:Adding|Removing) cells) with centre within rotated box$)", "$1 with center within rotated box ");
        add(R"(^((?:Adding|Removing) cells with only \d+) or fewer neighbouring cells \.\.\.$)",
            "$1 or less neighbouring cells ...");
        add(R"(^((?:Adding|Removing) all faces of) patches 1\((\S+)\) \.\.\.$)", "$1 patch $2 ...");
        add(R"(^((?:Adding|Removing) (?:cells|faces) according to (?:cell|face|point)Set) 1\((\S+)\)$)", "$1 $2 ...");
        add(R"(^((?:Adding|Removing) all (cell|face|point)s of) (?:cell|face|point) zones 1\((\S+)\) \.\.\.$)",
            "$1 $2Zone $3 ...");
        return r;
    }();
    std::string out;
    std::size_t at = 0;
    while (at <= line.size()) {
        const std::size_t nl = line.find('\n', at);
        std::string one = line.substr(at, nl == std::string::npos ? std::string::npos : nl - at);
        for (const auto& [re, fmt] : rules)
            if (std::regex_search(one, re)) one = std::regex_replace(one, re, fmt);
        out += one;
        if (nl == std::string::npos) break;
        out += '\n';
        at = nl + 1;
    }
    return out;
}

bool isZoneSource(const std::string& type) {
    return type == "setToCellZone" || type == "setToFaceZone" || type == "setsToFaceZone" ||
           type == "faceZoneToFaceZone" || type == "setToPointZone" || type == "planeToFaceZone" ||
           type == "setAndNormalToFaceZone" || type == "cellToFaceZone";
}

std::string applyZoneSource(const std::string& type, const io::Dictionary& dict, const TopoContext& ctx, SetKind kind,
                            bool subtract, const std::vector<char>& current, std::vector<char>& selected,
                            std::vector<char>& flip, std::vector<std::string>* warnings, std::vector<label>* order) {
    const PolyMesh& mesh = *ctx.mesh;
    const std::size_t n = static_cast<std::size_t>(kind == SetKind::cell   ? mesh.nCells
                                                   : kind == SetKind::face ? mesh.nFaces()
                                                                           : mesh.nPoints());
    selected.assign(n, 0);
    flip.assign(n, 0);
    const char* what = kind == SetKind::cell ? "cell" : kind == SetKind::face ? "face" : "point";
    const std::string verb = subtract ? "Removing" : "Adding";
    if ((type == "setToCellZone" && kind == SetKind::cell) || (type == "setToPointZone" && kind == SetKind::point) ||
        (type == "setToFaceZone" && kind == SetKind::face)) {
        const std::string set = dict.get<std::string>(
            kind == SetKind::face ? (io::foundationDialect() && !dict.found("faceSet") ? "set" : "faceSet") : "set");
        markLabels(readSet(ctx, set), selected, what);
        return verb + " all " + what + "s from " + what + "Set " + set + " ...";
    }
    if (type == "setsToFaceZone" && kind == SetKind::face) {
        const std::string faceSet = dict.get<std::string>("faceSet");
        const std::string cellSet = dict.get<std::string>("cellSet");
        const bool flipAll = dict.getOrDefault<bool>("flip", false);
        if (subtract) io::refuse("topoSet", "setsToFaceZone with action subtract");
        std::vector<char> cells(static_cast<std::size_t>(mesh.nCells), 0);
        markLabels(readSet(ctx, cellSet), cells, "cell");
        std::vector<label> faces = readSet(ctx, faceSet);
        // The faceSet as read (a labelHashSet sized 2N, filled in file
        // order), walked in hash order: the order of the orientation
        // warnings.
        faces = labelHashSetOrder(faces, static_cast<label>(2 * faces.size()));
        if (order) *order = faces;
        for (label f : faces) {
            if (f < 0 || static_cast<std::size_t>(f) >= n)
                throw std::runtime_error("face label " + std::to_string(f) + " out of range");
            selected[static_cast<std::size_t>(f)] = 1;
            if (current[static_cast<std::size_t>(f)]) continue;  // keeps its orientation
            const label own = mesh.owner[f];
            const bool ownIn = cells[static_cast<std::size_t>(own)] != 0;
            bool flipped = !ownIn;
            if (f < mesh.nInternalFaces()) {
                const label nei = mesh.neighbour[f];
                const bool neiIn = cells[static_cast<std::size_t>(nei)] != 0;
                flipped = !ownIn && neiIn;
                if (ownIn == neiIn && warnings)
                    warnings->push_back("One of owner or neighbour of internal face " + std::to_string(f) +
                                        " should be in cellSet " + cellSet +
                                        " to be able to determine orientation.\nFace:" + std::to_string(f) +
                                        " own:" + std::to_string(own) + " OwnInCellSet:" + (ownIn ? "1" : "0") +
                                        " nei:" + std::to_string(nei) + " NeiInCellSet:" + (neiIn ? "1" : "0"));
            }
            if (flipAll) flipped = !flipped;
            flip[static_cast<std::size_t>(f)] = flipped ? 1 : 0;
        }
        return "Adding all faces from faceSet " + faceSet + "; orientation pointing " +
               (flipAll ? "into" : "away from") + " cellSet " + cellSet + " ...";
    }
    if (type == "faceZoneToFaceZone" && kind == SetKind::face) {
        const std::string zn = dict.get<std::string>("zone");
        const auto& zones = ctx.extras->faceZones;
        const auto it = std::find_if(zones.begin(), zones.end(), [&](const io::Zone& z) { return z.name == zn; });
        if (it == zones.end()) throw std::runtime_error("cannot find faceZone " + zn);
        for (std::size_t k = 0; k < it->labels.size(); ++k) {
            selected[static_cast<std::size_t>(it->labels[k])] = 1;
            if (k < it->flipMap.size() && it->flipMap[k]) flip[static_cast<std::size_t>(it->labels[k])] = 1;
        }
        return verb + " all faces from faceZone " + zn + " ...";
    }
    if (type == "cellToFaceZone" && kind == SetKind::face) {
        // OpenFOAM v2412: the faces on the outside of the cells, oriented
        // away from them (into them with flip). Only the last set's faces
        // count (each set restarts the selection); new faces are appended.
        if (io::esiVersion() < 2412) io::refuse("topoSet", "cellToFaceZone in the v1912 dialect");
        if (subtract) io::refuse("topoSet", "cellToFaceZone with action subtract");
        std::vector<std::string> names;
        bool isZone = false;
        if (dict.found("sets")) {
            names = dict.get<std::vector<std::string>>("sets");
        } else if (dict.found("zones")) {
            names = dict.get<std::vector<std::string>>("zones");
            isZone = true;
        } else if (dict.found("zone") && !dict.found("set")) {
            names = {dict.get<std::string>("zone")};
            isZone = true;
        } else {
            names = {dict.get<std::string>("set")};
        }
        const bool flipIn = dict.getOrDefault<bool>("flip", false);
        const label nInt = mesh.nInternalFaces();
        std::vector<char> neiIn(static_cast<std::size_t>(mesh.nFaces() - nInt), 0);
        std::vector<label> partner(static_cast<std::size_t>(mesh.nFaces() - nInt), -1);
        for (const Patch& a : mesh.patches) {
            if (a.size == 0) continue;
            if (a.type == "cyclic" || a.type == "cyclicSlip") {
                const auto it = std::find_if(mesh.patches.begin(), mesh.patches.end(),
                                             [&](const Patch& q) { return q.name == a.coupling.neighbourPatch; });
                if (it == mesh.patches.end() || it->size != a.size)
                    io::refuse("topoSet", "cellToFaceZone across cyclic patch " + a.name);
                for (label i = 0; i < a.size; ++i)
                    partner[static_cast<std::size_t>(a.start + i - nInt)] = it->start + i;
            } else if (a.type == "cyclicAMI" || a.type == "cyclicACMI" || a.type == "processor" ||
                       a.type == "processorCyclic" || a.type == "nonConformalCyclic") {
                io::refuse("topoSet", "cellToFaceZone across " + a.type + " patch " + a.name);
            }
        }
        for (const auto& name : names) {
            std::vector<char> cells(static_cast<std::size_t>(mesh.nCells), 0);
            if (isZone) {
                const auto& zones = ctx.extras->cellZones;
                const auto it =
                    std::find_if(zones.begin(), zones.end(), [&](const io::Zone& z) { return z.name == name; });
                if (it == zones.end()) throw std::runtime_error("cannot find cellZone " + name);
                markLabels(it->labels, cells, "cell");
            } else {
                markLabels(readSet(ctx, name), cells, "cell");
            }
            std::fill(selected.begin(), selected.end(), 0);
            std::fill(flip.begin(), flip.end(), 0);
            for (label f = 0; f < mesh.nFaces(); ++f) {
                const bool o = cells[static_cast<std::size_t>(mesh.owner[f])] != 0;
                bool nb = false;
                if (f < nInt) {
                    nb = cells[static_cast<std::size_t>(mesh.neighbour[f])] != 0;
                } else {
                    const label q = partner[static_cast<std::size_t>(f - nInt)];
                    if (q >= 0) nb = cells[static_cast<std::size_t>(mesh.owner[q])] != 0;
                }
                if (o == nb) continue;
                selected[static_cast<std::size_t>(f)] = 1;
                flip[static_cast<std::size_t>(f)] = (o ? flipIn : !flipIn) ? 1 : 0;
            }
        }
        std::string flat = "(";
        for (std::size_t i = 0; i < names.size(); ++i) flat += (i ? " " : "") + names[i];
        return std::string("Adding all faces on outside of cell ") + (isZone ? "zones:" : "sets: ") + flat +
               "); orientation pointing " + (flipIn ? "into" : "away from") + " cell sets";
    }
    if (type == "setAndNormalToFaceZone" && kind == SetKind::face) {
        // New faces are oriented along `normal` (face::areaNormal); faces
        // already in the zone keep their orientation.
        const std::string faceSet = dict.get<std::string>("faceSet");
        const Vec3 normal = dict.get<Vec3>(std::string_view("normal"));
        for (label f : readSet(ctx, faceSet)) {
            if (f < 0 || static_cast<std::size_t>(f) >= n)
                throw std::runtime_error("face label " + std::to_string(f) + " out of range");
            selected[static_cast<std::size_t>(f)] = 1;
            flip[static_cast<std::size_t>(f)] = dot(faceAreaNormal(mesh, f), normal) > 0 ? 0 : 1;
        }
        return verb + " all faces from face set: " + faceSet + " ...";
    }
    if (type == "planeToFaceZone" && kind == SetKind::face) {
        // OpenFOAM v2412: the faces between cells whose centres lie on
        // either side of the plane, oriented away from the side above it
        // (flip = owner above). A subtract re-orients the faces it keeps
        // the same way (flip holds every face's value).
        const Vec3 point = dict.get<Vec3>(std::string_view("point"));
        const Vec3 normal = dict.get<Vec3>(std::string_view("normal"));
        const std::string option = dict.getOrDefault<std::string>("option", "all");
        if (option != "all" && option != "closest")
            throw std::runtime_error("planeToFaceZone: unknown option " + option + " (all, closest)");
        for (const Patch& p : mesh.patches)
            if (p.size > 0 &&
                (p.type == "cyclic" || p.type == "cyclicAMI" || p.type == "cyclicACMI" || p.type == "cyclicSlip" ||
                 p.type == "processor" || p.type == "processorCyclic" || p.type == "nonConformalCyclic"))
                io::refuse("topoSet", "planeToFaceZone on a mesh with coupled patches");
        const MeshGeometry& geo = *ctx.geometry;
        const std::vector<Vec3>& centres = ctx.cellCentres ? *ctx.cellCentres : geo.cellCentres;
        std::vector<char> above(static_cast<std::size_t>(mesh.nCells), 0);
        for (label c = 0; c < mesh.nCells; ++c)
            above[static_cast<std::size_t>(c)] = dot(centres[static_cast<std::size_t>(c)] - point, normal) > 0;
        std::vector<label> faces;
        for (label f = 0; f < mesh.nInternalFaces(); ++f)
            if (above[static_cast<std::size_t>(mesh.owner[f])] != above[static_cast<std::size_t>(mesh.neighbour[f])])
                faces.push_back(f);
        std::string line =
            verb + " faces that form a plane at " + formatVector(point) + " with normal " + formatVector(normal);
        if (option == "closest") {
            // Edge-connected regions numbered in face order (PatchTools::markZones).
            std::map<std::pair<label, label>, std::vector<std::size_t>> edgeFaces;
            for (std::size_t k = 0; k < faces.size(); ++k) {
                const label f = faces[k];
                const label b = mesh.faceOffsets[f], e = mesh.faceOffsets[f + 1];
                for (label q = b; q < e; ++q) {
                    const label a = mesh.faceVertices[q], c = mesh.faceVertices[q + 1 < e ? q + 1 : b];
                    edgeFaces[{std::min(a, c), std::max(a, c)}].push_back(k);
                }
            }
            std::vector<label> region(faces.size(), -1);
            label nRegions = 0;
            for (std::size_t s0 = 0; s0 < faces.size(); ++s0) {
                if (region[s0] >= 0) continue;
                std::vector<std::size_t> stack{s0};
                region[s0] = nRegions;
                while (!stack.empty()) {
                    const std::size_t k = stack.back();
                    stack.pop_back();
                    const label f = faces[k];
                    const label b = mesh.faceOffsets[f], e = mesh.faceOffsets[f + 1];
                    for (label q = b; q < e; ++q) {
                        const label a = mesh.faceVertices[q], c = mesh.faceVertices[q + 1 < e ? q + 1 : b];
                        for (std::size_t o : edgeFaces[{std::min(a, c), std::max(a, c)}])
                            if (region[o] < 0) {
                                region[o] = nRegions;
                                stack.push_back(o);
                            }
                    }
                }
                ++nRegions;
            }
            std::vector<label> nFacesOf(static_cast<std::size_t>(nRegions), 0);
            std::vector<double> w(static_cast<std::size_t>(nRegions), 0);
            std::vector<Vec3> wc(static_cast<std::size_t>(nRegions), Vec3{0, 0, 0});
            for (std::size_t k = 0; k < faces.size(); ++k) {
                const std::size_t r = static_cast<std::size_t>(region[k]);
                ++nFacesOf[r];
                const double a = std::sqrt(magSqr(geo.faceAreas[static_cast<std::size_t>(faces[k])]));
                w[r] += a;
                wc[r] = wc[r] + a * geo.faceCentres[static_cast<std::size_t>(faces[k])];
            }
            std::ostringstream os;
            os << "\n    Found " << nRegions << " contiguous regions with " << labelListText(nFacesOf) << " faces";
            label best = -1;
            double bestD = 0;
            for (label r = 0; r < nRegions; ++r) {
                const Vec3 c = (1.0 / w[static_cast<std::size_t>(r)]) * wc[static_cast<std::size_t>(r)];
                const double d = std::sqrt(magSqr(c - point));
                if (best < 0 || d < bestD) {
                    best = r;
                    bestD = d;
                }
            }
            if (best < 0) io::refuse("topoSet", "planeToFaceZone option closest with no faces on the plane");
            os << "\n    Selecting region " << best << " with " << nFacesOf[static_cast<std::size_t>(best)]
               << " faces as the closest to point " << formatVector(point);
            line += os.str();
            std::vector<label> kept;
            for (std::size_t k = 0; k < faces.size(); ++k)
                if (region[k] == best) kept.push_back(faces[k]);
            faces.swap(kept);
        }
        for (label f : faces) selected[static_cast<std::size_t>(f)] = 1;
        for (label f = 0; f < mesh.nFaces(); ++f)
            flip[static_cast<std::size_t>(f)] = above[static_cast<std::size_t>(mesh.owner[f])];
        return line;
    }
    io::refuse("topoSet", "source " + type + " for a " + what + " zone");
}

}  // namespace vela::utilities
