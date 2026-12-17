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
#include <iostream>
#include <limits>
#include <regex>
#include <stdexcept>

#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/values.hpp"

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
    static const std::vector<std::string> v = {"boxToCell",    "rotatedBoxToCell", "sphereToCell",  "cylinderToCell",
                                               "labelToCell",  "cellToCell",       "zoneToCell",    "nearestToCell",
                                               "fieldToCell",  "nbrToCell",        "faceToCell",    "pointToCell",
                                               "regionToCell", "regionsToCell",    "boundaryToCell"};
    return v;
}
const std::vector<std::string>& faceSources() {
    static const std::vector<std::string> v = {"boxToFace",  "patchToFace", "labelToFace",
                                               "faceToFace", "zoneToFace",  "normalToFace",
                                               "cellToFace", "pointToFace", "boundaryToFace"};
    return v;
}

}  // namespace

std::string formatNumber(double v) {
    if (v == 0) return "0";
    char buf[64];
    std::snprintf(buf, sizeof buf, "%.6g", v);
    return buf;
}

std::string formatVector(const Vec3& v) {
    return "(" + formatNumber(v.x) + " " + formatNumber(v.y) + " " + formatNumber(v.z) + ")";
}

const std::vector<std::string>& pointSources() {
    static const std::vector<std::string> v = {"boxToPoint",     "labelToPoint", "pointToPoint", "zoneToPoint",
                                               "nearestToPoint", "cellToPoint",  "faceToPoint"};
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

std::string applyPointSource(const std::string& type, const io::Dictionary& dict, const TopoContext& ctx,
                             std::vector<char>& selected) {
    const PolyMesh& mesh = *ctx.mesh;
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
    if (type == "cylinderToCell") {
        // point1/point2 (v2012+) or p1/p2
        const Vec3 p1 = dict.get<Vec3>(std::string_view(firstKey(dict, {"point1", "p1"})));
        const Vec3 p2 = dict.get<Vec3>(std::string_view(firstKey(dict, {"point2", "p2"})));
        const double r = dict.get<double>("radius");
        const double ri = dict.getOrDefault<double>("innerRadius", 0.0);
        const Vec3 axis = p2 - p1;
        const double L2 = magSqr(axis);
        for (label c = 0; c < nCells; ++c) {
            const Vec3 d = centres[c] - p1;
            const double s = dot(d, axis);
            if (s <= 0 || s >= L2) continue;
            const double d2 = magSqr(d) - s * s / L2;
            if (d2 < r * r && (ri <= 0 || d2 > ri * ri)) selected[c] = 1;
        }
        std::string s = "Adding cells with centre within cylinder, with p1 = " + formatVector(p1) +
                        ", p2 = " + formatVector(p2) + ", radius = " + formatNumber(r);
        if (ri > 0) s += ", innerRadius = " + formatNumber(ri);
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
            s += "\nFound matching patch " + patch.name + " with " + std::to_string(patch.size) + " faces.";
        }
        if (!any) warn("Cannot find any patch matching " + namesText(names));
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
        if (option != "all" && option != "both")
            throw std::runtime_error(dict.path() + "/option: " + option + " (all or both)");
        std::vector<char> cells(static_cast<std::size_t>(nCells), 0);
        for (const auto& n : names) markLabels(readSet(ctx, n), cells, "cell");
        for (label f = 0; f < nFaces; ++f) {
            const bool o = cells[mesh.owner[f]];
            if (option == "all") {
                if (o || (f < mesh.nInternalFaces() && cells[mesh.neighbour[f]])) selected[f] = 1;
            } else if (f < mesh.nInternalFaces() && o && cells[mesh.neighbour[f]]) {
                selected[f] = 1;
            }
        }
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
        const auto pts = dict.get<std::vector<Vec3>>("insidePoints");
        std::vector<char> roots(static_cast<std::size_t>(nCells), 0);
        for (const Vec3& p : pts) {
            label best = -1;
            double bestD = std::numeric_limits<double>::max();
            for (label c = 0; c < nCells; ++c) {
                if (!subset[c]) continue;  // overset meshes overlap: search the subset only
                const double d = magSqr(geo.cellCentres[c] - p);
                if (d < bestD) {
                    bestD = d;
                    best = c;
                }
            }
            if (best < 0) {
                warn("Point " + formatVector(p) + " is not inside the mesh or the cells of the set");
                continue;
            }
            roots[find(best)] = 1;
        }
        for (label c = 0; c < nCells; ++c)
            if (subset[c] && roots[find(c)]) selected[c] = 1;
        std::string s = "Adding all cells of connected region containing points " + std::to_string(pts.size()) + "(";
        for (std::size_t i = 0; i < pts.size(); ++i) s += (i ? " " : "") + formatVector(pts[i]);
        return s + ")";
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
    // OpenFOAM v1912's labelToFace drops a word when removing.
    if (type == "labelToFace") {
        const auto pos = line.find(" mentioned in dictionary");
        if (pos != std::string::npos) line.replace(pos, 24, " mentioned dictionary");
    }
    return line;
}

bool isZoneSource(const std::string& type) {
    return type == "setToCellZone" || type == "setToFaceZone" || type == "setsToFaceZone" ||
           type == "faceZoneToFaceZone" || type == "setToPointZone";
}

std::string applyZoneSource(const std::string& type, const io::Dictionary& dict, const TopoContext& ctx, SetKind kind,
                            bool subtract, const std::vector<char>& current, std::vector<char>& selected,
                            std::vector<char>& flip, std::vector<std::string>* warnings) {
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
        const std::string set = dict.get<std::string>(kind == SetKind::face ? "faceSet" : "set");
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
        std::sort(faces.begin(), faces.end());
        faces.erase(std::unique(faces.begin(), faces.end()), faces.end());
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
    io::refuse("topoSet", "source " + type + " for a " + what + " zone");
}

}  // namespace vela::utilities
