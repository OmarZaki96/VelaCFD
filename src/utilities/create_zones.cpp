// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela createZones`: OpenFOAM 13's createZones (system/createZonesDict),
// matched black-box:
//  - each top-level entry is a zone generator (its `type`, or the entry's
//    name when it has none); its zone is named by `name` (default: the
//    entry) and replaces a zone of the same name and kind, or is appended;
//    later generators see the zones of earlier ones;
//  - generators nest: an entry `<zone>;` or a dictionary without `type`
//    looks up an existing zone, a dictionary with `type` generates one
//    (not stored); volume generators take sub-zones from `zone` or `zones`;
//  - generators: box (min/max, box, boxes), sphere, cylinder, annulus
//    (cell centres, face centres or points by zoneType; select inside or
//    outside), containsPoints, lookup, face (cellFaces all, inner, outer,
//    outerInternal), plane (include all or closest), point, union,
//    difference, surface (triSurface OBJ/STL, plate);
//  - the zone lists are written in OpenFOAM 13's form, those that are not
//    empty.
#include "vela/utilities/create_zones.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <regex>
#include <stdexcept>

#include "tri_surface_io.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/geometry.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "createZones";

void warn(const std::string& m) { std::cerr << "--> VelaCFD Warning (vela createZones): " << m << "\n"; }

enum class ZT { point, cell, face, all };

// A generated zone set: any of a point, cell and face zone.
struct ZoneSet {
    std::optional<std::vector<label>> points, cells, faces;
    std::vector<bool> flip;  // faces: per zone face when oriented
    bool oriented = false;
};

struct Ctx {
    const PolyMesh* mesh = nullptr;
    const MeshGeometry* geo = nullptr;
    io::MeshExtras* extras = nullptr;
    std::vector<std::vector<label>> cellFaces;
    std::string caseDir;
};

std::vector<label> indices(const std::vector<char>& sel) {
    std::vector<label> r;
    for (std::size_t i = 0; i < sel.size(); ++i)
        if (sel[i]) r.push_back(static_cast<label>(i));
    return r;
}

std::vector<double> numbers(const io::TokenList& ts) {
    std::vector<double> v;
    for (const io::Token& t : ts)
        if (t.isNumber()) v.push_back(t.isLabel() ? double(t.labelValue) : t.scalarValue);
    return v;
}

std::vector<Vec3> points3(const io::TokenList& ts, const std::string& where) {
    const std::vector<double> v = numbers(ts);
    if (v.size() % 3 != 0) throw std::runtime_error(where + ": expected points");
    std::vector<Vec3> p;
    for (std::size_t i = 0; i < v.size(); i += 3)
        p.push_back(Vec3{static_cast<scalar>(v[i]), static_cast<scalar>(v[i + 1]), static_cast<scalar>(v[i + 2])});
    return p;
}

Vec3 vec(const io::Dictionary& d, const char* key) {
    const auto p = points3(d.lookupStream(key), d.path() + "/" + key);
    if (p.size() != 1) throw std::runtime_error(d.path() + "/" + key + ": expected a vector");
    return p[0];
}

bool hasCoupled(const PolyMesh& m) {
    for (const Patch& p : m.patches)
        if (p.type == "cyclic" || p.type == "cyclicAMI" || p.type == "cyclicACMI" || p.type == "processor" ||
            p.type == "processorCyclic" || p.type == "cyclicSlip" || p.type == "nonConformalCyclic")
            return true;
    return false;
}

ZoneSet generate(const std::string& name, const io::Dictionary& dict, const std::string& type, Ctx& c);

// zoneGeneratorList(mesh, dict): the entries of `dict` that are generators
// (dictionaries; empty entries `<zone>;` look a zone up).
struct Sub {
    std::string name;
    const io::Dictionary* dict = nullptr;  // null: lookup by name
    std::string type;                      // "lookup" when dict has no type
};

std::vector<Sub> subGenerators(const io::Dictionary& dict) {
    std::vector<Sub> r;
    for (const io::Entry* e : dict.entries()) {
        if (e->isDict()) {
            const io::Dictionary& sd = e->dict();
            r.push_back(Sub{e->keyword(), &sd, sd.found("type") ? sd.get<std::string>("type") : "lookup"});
        } else if (e->stream().empty()) {
            r.push_back(Sub{e->keyword(), nullptr, "lookup"});
        }
    }
    return r;
}

ZoneSet runSub(const Sub& s, Ctx& c) {
    if (!s.dict) {
        io::Dictionary d;
        d.setName(s.name);
        return generate(s.name, d, "lookup", c);
    }
    return generate(s.name, *s.dict, s.type, c);
}

// The `zone`/`zones` sub-generators of a volume generator.
std::vector<Sub> volumeSubs(const io::Dictionary& dict) {
    if (dict.found("zone") && dict.found("zones"))
        throw std::runtime_error(dict.path() + ": both zone and zones specified");
    if (dict.found("zone")) {
        if (dict.isDict("zone")) {
            const io::Dictionary& sd = dict.subDict("zone");
            return {Sub{"zone", &sd, sd.get<std::string>("type")}};
        }
        return {Sub{dict.get<std::string>("zone"), nullptr, "lookup"}};
    }
    if (dict.found("zones")) return subGenerators(dict.subDict("zones"));
    return {};
}

ZT zoneTypeOf(const io::Dictionary& d, bool allowAll) {
    if (!d.found("zoneType")) {
        if (allowAll) return ZT::all;
        throw std::runtime_error(d.path() + ": zoneType (point, cell or face) is missing");
    }
    const std::string t = d.get<std::string>("zoneType");
    if (t == "point") return ZT::point;
    if (t == "cell") return ZT::cell;
    if (t == "face") return ZT::face;
    if (t == "all" && allowAll) return ZT::all;
    throw std::runtime_error(d.path() + ": unknown zoneType " + t);
}

template <class Contains>
ZoneSet volumeGenerate(const io::Dictionary& d, Ctx& c, Contains contains) {
    const ZT zt = zoneTypeOf(d, false);
    const std::string sel = d.getOrDefault<std::string>("select", "inside");
    if (sel != "inside" && sel != "outside") throw std::runtime_error(d.path() + ": select must be inside or outside");
    const bool inside = sel == "inside";
    const auto test = [&](const Vec3& p) { return contains(p) == inside; };
    const std::vector<Sub> subs = volumeSubs(d);
    const std::vector<Vec3>& pts = zt == ZT::point  ? c.mesh->points
                                   : zt == ZT::cell ? c.geo->cellCentres
                                                    : c.geo->faceCentres;
    ZoneSet zs;
    std::vector<char> selected(pts.size(), 0);
    if (subs.empty()) {
        for (std::size_t i = 0; i < pts.size(); ++i) selected[i] = test(pts[i]);
        if (zt == ZT::point) zs.points = indices(selected);
        if (zt == ZT::cell) zs.cells = indices(selected);
        if (zt == ZT::face) zs.faces = indices(selected);
        return zs;
    }
    if (zt != ZT::face) {
        for (const Sub& s : subs) {
            const ZoneSet sub = runSub(s, c);
            const auto& l = zt == ZT::point ? sub.points : sub.cells;
            if (!l)
                throw std::runtime_error(d.path() + ": zone " + s.name + " is not a " +
                                         (zt == ZT::point ? "point" : "cell") + " zone");
            for (label i : *l)
                if (test(pts[static_cast<std::size_t>(i)])) selected[static_cast<std::size_t>(i)] = 1;
        }
        if (zt == ZT::point)
            zs.points = indices(selected);
        else
            zs.cells = indices(selected);
        return zs;
    }
    bool oriented = true;
    std::vector<char> flip;
    for (const Sub& s : subs) {
        const ZoneSet sub = runSub(s, c);
        if (!sub.faces) throw std::runtime_error(d.path() + ": zone " + s.name + " is not a face zone");
        const auto& l = *sub.faces;
        if (oriented && sub.oriented) {
            flip.resize(pts.size(), 0);
            for (std::size_t k = 0; k < l.size(); ++k)
                if (test(pts[static_cast<std::size_t>(l[k])])) {
                    selected[static_cast<std::size_t>(l[k])] = 1;
                    flip[static_cast<std::size_t>(l[k])] = sub.flip[k];
                }
        } else {
            oriented = false;
            flip.clear();
            for (label i : l)
                if (test(pts[static_cast<std::size_t>(i)])) selected[static_cast<std::size_t>(i)] = 1;
        }
    }
    zs.faces = indices(selected);
    if (oriented) {
        zs.oriented = true;
        for (label f : *zs.faces) zs.flip.push_back(flip[static_cast<std::size_t>(f)] != 0);
    }
    return zs;
}

// A zone of the mesh by name (zoneType restricts the kind).
ZoneSet lookupZone(const std::string& zname, const io::Dictionary& d, Ctx& c) {
    const ZT zt = zoneTypeOf(d, true);
    auto find = [&](std::vector<io::Zone>& zones) -> io::Zone* {
        for (io::Zone& z : zones)
            if (z.name == zname) return &z;
        return nullptr;
    };
    ZoneSet zs;
    bool found = false;
    if (zt == ZT::point || zt == ZT::all) {
        if (io::Zone* z = find(c.extras->pointZones)) {
            zs.points = z->labels;
            found = true;
        }
    }
    if (zt == ZT::cell || zt == ZT::all) {
        if (io::Zone* z = find(c.extras->cellZones)) {
            zs.cells = z->labels;
            found = true;
        }
    }
    if (zt == ZT::face || zt == ZT::all) {
        if (io::Zone* z = find(c.extras->faceZones)) {
            zs.faces = z->labels;
            zs.oriented = z->oriented;
            if (z->oriented) {
                zs.flip = z->flipMap;
                zs.flip.resize(z->labels.size(), false);
            }
            found = true;
        }
    }
    if (zt == ZT::all && zname == "all")
        throw std::runtime_error(d.path() + ": zoneType not specified or set to all for zone all");
    if (!found) throw std::runtime_error(d.path() + ": cannot find zone " + zname);
    return zs;
}

// Union (diff false) or difference (diff true) of the sub-generators.
ZoneSet unionGenerate(const io::Dictionary& d, Ctx& c, bool diff) {
    const ZT zt = zoneTypeOf(d, true);
    const PolyMesh& m = *c.mesh;
    std::vector<char> sp, sc, sf, flip;
    bool anyFlip = false;  // flipMap.size() != 0
    const std::vector<Sub> subs = subGenerators(d);
    for (std::size_t i = 0; i < subs.size(); ++i) {
        const ZoneSet zs = runSub(subs[i], c);
        const char sel = diff ? (i == 0) : 1;
        if (zt == ZT::point || (zt == ZT::all && zs.points)) {
            if (!zs.points) throw std::runtime_error(d.path() + ": " + subs[i].name + " is not a point zone");
            sp.resize(static_cast<std::size_t>(m.nPoints()), 0);
            for (label p : *zs.points) sp[static_cast<std::size_t>(p)] = sel;
        }
        if (zt == ZT::cell || (zt == ZT::all && zs.cells)) {
            if (!zs.cells) throw std::runtime_error(d.path() + ": " + subs[i].name + " is not a cell zone");
            sc.resize(static_cast<std::size_t>(m.nCells), 0);
            for (label p : *zs.cells) sc[static_cast<std::size_t>(p)] = sel;
        }
        if (zt == ZT::face || (zt == ZT::all && zs.faces)) {
            if (!zs.faces) throw std::runtime_error(d.path() + ": " + subs[i].name + " is not a face zone");
            const bool oriented = zs.oriented;
            if (sel) {
                if (!oriented && anyFlip) {
                    warn("faceZone " + subs[i].name +
                         " is not oriented so the resulting faceZone will not be oriented");
                    flip.clear();
                    anyFlip = false;
                }
            }
            sf.resize(static_cast<std::size_t>(m.nFaces()), 0);
            if (oriented) {
                flip.resize(static_cast<std::size_t>(m.nFaces()), 0);
                anyFlip = true;
                for (std::size_t k = 0; k < zs.faces->size(); ++k) {
                    const auto f = static_cast<std::size_t>((*zs.faces)[k]);
                    sf[f] = sel;
                    flip[f] = zs.flip[k];
                }
            } else {
                for (label f : *zs.faces) sf[static_cast<std::size_t>(f)] = sel;
            }
        }
    }
    ZoneSet r;
    if (!sp.empty()) r.points = indices(sp);
    if (!sc.empty()) r.cells = indices(sc);
    if (!sf.empty()) {
        r.faces = indices(sf);
        if (anyFlip) {
            r.oriented = true;
            for (label f : *r.faces) r.flip.push_back(flip[static_cast<std::size_t>(f)] != 0);
        }
    }
    return r;
}

ZoneSet faceGenerate(const io::Dictionary& d, Ctx& c) {
    const PolyMesh& m = *c.mesh;
    const std::string mode = d.getOrDefault<std::string>("cellFaces", "all");
    if (mode != "all" && mode != "inner" && mode != "outer" && mode != "outerInternal")
        throw std::runtime_error(d.path() + ": cellFaces must be all, inner, outer or outerInternal");
    std::vector<char> sel(static_cast<std::size_t>(m.nFaces()), 0), flip(sel.size(), 0);
    for (const Sub& s : subGenerators(d)) {
        const ZoneSet zs = runSub(s, c);
        if (zs.points) io::refuse(kTool, d.path() + ": a point zone in a face generator (OpenFOAM: not implemented)");
        if (zs.cells) {
            std::vector<char> in(static_cast<std::size_t>(m.nCells), 0);
            for (label x : *zs.cells) in[static_cast<std::size_t>(x)] = 1;
            if (mode == "all") {
                for (label x : *zs.cells)
                    for (label f : c.cellFaces[static_cast<std::size_t>(x)]) sel[static_cast<std::size_t>(f)] = 1;
            } else {
                if (hasCoupled(m))
                    io::refuse(kTool, d.path() + ": cellFaces " + mode + " on a mesh with coupled patches");
                for (label f = 0; f < m.nInternalFaces(); ++f) {
                    const bool o = in[static_cast<std::size_t>(m.owner[f])];
                    const bool n = in[static_cast<std::size_t>(m.neighbour[f])];
                    if (mode == "inner") {
                        if (o && n) sel[static_cast<std::size_t>(f)] = 1;
                    } else if (o && !n) {
                        sel[static_cast<std::size_t>(f)] = 1;
                        flip[static_cast<std::size_t>(f)] = 0;
                    } else if (!o && n) {
                        sel[static_cast<std::size_t>(f)] = 1;
                        flip[static_cast<std::size_t>(f)] = 1;
                    }
                }
                if (mode == "outer")
                    for (label f = m.nInternalFaces(); f < m.nFaces(); ++f)
                        if (in[static_cast<std::size_t>(m.owner[f])]) sel[static_cast<std::size_t>(f)] = 1;
            }
        }
        if (zs.faces)
            io::refuse(kTool, d.path() +
                                  ": a face zone in a face generator is not supported (OpenFOAM 13 "
                                  "selects the faces numbered by the zone faces' points)");
    }
    ZoneSet r;
    r.faces = indices(sel);
    r.oriented = true;
    for (label f : *r.faces) r.flip.push_back(flip[static_cast<std::size_t>(f)] != 0);
    return r;
}

ZoneSet pointGenerate(const io::Dictionary& d, Ctx& c, const std::string& zoneName) {
    const PolyMesh& m = *c.mesh;
    std::vector<char> sel(static_cast<std::size_t>(m.nPoints()), 0);
    auto facePoints = [&](label f) {
        const label* fv = m.face(f);
        for (label k = 0; k < m.faceSize(f); ++k) sel[static_cast<std::size_t>(fv[k])] = 1;
    };
    for (const Sub& s : subGenerators(d)) {
        const ZoneSet zs = runSub(s, c);
        // A point zone of the same name is not added (OpenFOAM 13's check
        // is on the zone name).
        if (zs.points && s.name != zoneName)
            for (label p : *zs.points) sel[static_cast<std::size_t>(p)] = 1;
        if (zs.cells)
            for (label x : *zs.cells)
                for (label f : c.cellFaces[static_cast<std::size_t>(x)]) facePoints(f);
        if (zs.faces)
            for (label f : *zs.faces) facePoints(f);
    }
    ZoneSet r;
    r.points = indices(sel);
    return r;
}

// The cell containing p (the face-plane test on the nearest cells first),
// or -1.
label findCell(const Ctx& c, const Vec3& p) {
    const PolyMesh& m = *c.mesh;
    std::vector<label> order(static_cast<std::size_t>(m.nCells));
    std::iota(order.begin(), order.end(), 0);
    const auto& cc = c.geo->cellCentres;
    auto d2 = [&](label x) {
        const Vec3 d = cc[static_cast<std::size_t>(x)] - p;
        return dot(d, d);
    };
    std::stable_sort(order.begin(), order.end(), [&](label a, label b) { return d2(a) < d2(b); });
    for (label x : order) {
        bool inside = true;
        for (label f : c.cellFaces[static_cast<std::size_t>(x)]) {
            Vec3 n = c.geo->faceAreas[static_cast<std::size_t>(f)];
            if (m.owner[f] != x) n = Vec3{-n.x, -n.y, -n.z};
            if (dot(p - c.geo->faceCentres[static_cast<std::size_t>(f)], n) > 0) {
                inside = false;
                break;
            }
        }
        if (inside) return x;
    }
    return -1;
}

// plane: the faces between cells on either side of the plane, flipped
// when the owner is above it; `include closest` keeps the edge-connected
// region whose area-weighted centre is nearest the point.
ZoneSet planeGenerate(const io::Dictionary& d, Ctx& c) {
    const PolyMesh& m = *c.mesh;
    if (hasCoupled(m)) io::refuse(kTool, d.path() + ": plane zones on a mesh with coupled patches");
    const Vec3 pt = vec(d, "point"), nrm = vec(d, "normal");
    const std::string inc = d.getOrDefault<std::string>("include", "all");
    if (inc != "all" && inc != "closest") throw std::runtime_error(d.path() + ": include must be all or closest");
    std::vector<char> above(static_cast<std::size_t>(m.nCells));
    for (label x = 0; x < m.nCells; ++x)
        above[static_cast<std::size_t>(x)] = dot(c.geo->cellCentres[static_cast<std::size_t>(x)] - pt, nrm) > 0;
    std::vector<label> faces;
    for (label f = 0; f < m.nInternalFaces(); ++f)
        if (above[static_cast<std::size_t>(m.owner[f])] != above[static_cast<std::size_t>(m.neighbour[f])])
            faces.push_back(f);
    if (inc == "closest" && !faces.empty()) {
        // Edge-connected regions, numbered by their first face.
        std::vector<label> parent(faces.size());
        std::iota(parent.begin(), parent.end(), 0);
        std::function<label(label)> root = [&](label x) {
            while (parent[static_cast<std::size_t>(x)] != x)
                x = parent[static_cast<std::size_t>(x)] =
                    parent[static_cast<std::size_t>(parent[static_cast<std::size_t>(x)])];
            return x;
        };
        std::map<std::pair<label, label>, label> edgeFace;
        for (std::size_t k = 0; k < faces.size(); ++k) {
            const label f = faces[k];
            const label* fv = m.face(f);
            const label n = m.faceSize(f);
            for (label j = 0; j < n; ++j) {
                label a = fv[j], b = fv[(j + 1) % n];
                if (a > b) std::swap(a, b);
                auto [it, ins] = edgeFace.emplace(std::make_pair(a, b), static_cast<label>(k));
                if (!ins) {
                    const label ra = root(static_cast<label>(k)), rb = root(it->second);
                    if (ra != rb) parent[static_cast<std::size_t>(std::max(ra, rb))] = std::min(ra, rb);
                }
            }
        }
        std::map<label, label> regionOf;
        std::vector<label> region(faces.size());
        for (std::size_t k = 0; k < faces.size(); ++k) {
            const label r = root(static_cast<label>(k));
            auto it = regionOf.emplace(r, static_cast<label>(regionOf.size())).first;
            region[k] = it->second;
        }
        const std::size_t nr = regionOf.size();
        std::vector<double> magA(nr, 0);
        std::vector<Vec3> cen(nr, Vec3{0, 0, 0});
        std::vector<label> nf(nr, 0);
        for (std::size_t k = 0; k < faces.size(); ++k) {
            const auto f = static_cast<std::size_t>(faces[k]);
            const Vec3& a = c.geo->faceAreas[f];
            const double ma = std::sqrt(dot(a, a));
            const auto r = static_cast<std::size_t>(region[k]);
            magA[r] += ma;
            cen[r] = cen[r] + ma * c.geo->faceCentres[f];
            ++nf[r];
        }
        std::size_t best = 0;
        double bestD = std::numeric_limits<double>::max();
        for (std::size_t r = 0; r < nr; ++r) {
            const Vec3 cr = (1.0 / magA[r]) * cen[r];
            const Vec3 dv = cr - pt;
            const double dd = std::sqrt(dot(dv, dv));
            if (dd < bestD) {
                bestD = dd;
                best = r;
            }
        }
        std::cout << "    Found " << nr << " contiguous regions with " << nr << "(";
        for (std::size_t r = 0; r < nr; ++r) std::cout << (r ? " " : "") << nf[r];
        std::cout << ") faces\n    Selecting region " << best << " with " << nf[best]
                  << " faces as the closest to point (" << pt.x << " " << pt.y << " " << pt.z << ")\n";
        std::vector<label> kept;
        for (std::size_t k = 0; k < faces.size(); ++k)
            if (static_cast<std::size_t>(region[k]) == best) kept.push_back(faces[k]);
        faces.swap(kept);
    }
    ZoneSet r;
    r.faces = faces;
    r.oriented = true;
    for (label f : faces) r.flip.push_back(above[static_cast<std::size_t>(m.owner[f])] != 0);
    return r;
}

// Segment-surface intersection: the nearest hit's surface normal sign
// along d, or 0 when the segment misses.
struct Surface {
    std::vector<std::array<Vec3, 3>> tris;
    bool plate = false;
    Vec3 origin{}, span{};
    int normalDir = -1;
};

Surface readSurface(const io::Dictionary& d, const Ctx& c) {
    Surface s;
    const std::string type = d.get<std::string>("surface");
    if (type == "plate" || type == "searchablePlate") {
        s.plate = true;
        s.origin = vec(d, "origin");
        s.span = vec(d, "span");
        const double sp[3] = {s.span.x, s.span.y, s.span.z};
        int nz = 0;
        for (int k = 0; k < 3; ++k)
            if (sp[k] < 1e-300 && sp[k] > -1e-300) {
                s.normalDir = k;
                ++nz;
            }
        if (nz != 1) throw std::runtime_error(d.path() + ": plate span must have exactly one zero component");
        return s;
    }
    if (type != "triSurface" && type != "triSurfaceMesh")
        io::refuse(kTool, d.path() + ": surface " + type + " (triSurface and plate are supported)");
    const std::string file = d.get<std::string>("file");
    fs::path path = fs::path(c.caseDir) / "constant" / "geometry" / file;
    if (!fs::exists(path)) path = fs::path(c.caseDir) / "constant" / "triSurface" / file;
    if (!fs::exists(path)) throw std::runtime_error(d.path() + ": surface file " + file + " not found");
    const std::string raw = io::readFileContents(path.string());
    const std::string ext = path.extension().string();
    TriSurfaceData t;
    if (ext == ".obj")
        t = readObjSurface(raw, path.string(), kTool);
    else if (ext == ".stl")
        t = readStlSurface(raw, path.string(), kTool);
    else
        io::refuse(kTool, d.path() + ": surface format " + ext + " (obj and stl are supported)");
    for (const auto& f : t.faces) {
        std::array<Vec3, 3> tri;
        for (int k = 0; k < 3; ++k) {
            const auto& p = t.points[static_cast<std::size_t>(f[static_cast<std::size_t>(k)])];
            tri[static_cast<std::size_t>(k)] =
                Vec3{static_cast<scalar>(p[0]), static_cast<scalar>(p[1]), static_cast<scalar>(p[2])};
        }
        s.tris.push_back(tri);
    }
    return s;
}

// Nearest intersection of segment a-b with the surface: its normal, or
// nothing.
std::optional<Vec3> findLine(const Surface& s, const Vec3& a, const Vec3& b) {
    const Vec3 d = b - a;
    if (s.plate) {
        const int k = s.normalDir;
        const double ak = k == 0 ? a.x : k == 1 ? a.y : a.z;
        const double dk = k == 0 ? d.x : k == 1 ? d.y : d.z;
        const double ok = k == 0 ? s.origin.x : k == 1 ? s.origin.y : s.origin.z;
        if (dk == 0) return std::nullopt;
        const double t = (ok - ak) / dk;
        if (t < 0 || t > 1) return std::nullopt;
        const Vec3 p = a + t * d;
        const double pp[3] = {p.x, p.y, p.z}, o[3] = {s.origin.x, s.origin.y, s.origin.z},
                     sp[3] = {s.span.x, s.span.y, s.span.z};
        for (int j = 0; j < 3; ++j) {
            if (j == k) continue;
            if (pp[j] < o[j] || pp[j] > o[j] + sp[j]) return std::nullopt;
        }
        return Vec3{k == 0 ? scalar(1) : scalar(0), k == 1 ? scalar(1) : scalar(0), k == 2 ? scalar(1) : scalar(0)};
    }
    double bestT = std::numeric_limits<double>::max();
    std::optional<Vec3> n;
    for (const auto& tri : s.tris) {
        const Vec3 e1 = tri[1] - tri[0], e2 = tri[2] - tri[0];
        const Vec3 pv = cross(d, e2);
        const double det = dot(e1, pv);
        if (std::abs(det) < 1e-300) continue;
        const double inv = 1.0 / det;
        const Vec3 tv = a - tri[0];
        const double u = dot(tv, pv) * inv;
        if (u < 0 || u > 1) continue;
        const Vec3 qv = cross(tv, e1);
        const double v = dot(d, qv) * inv;
        if (v < 0 || u + v > 1) continue;
        const double t = dot(e2, qv) * inv;
        if (t < 0 || t > 1) continue;
        if (t < bestT) {
            bestT = t;
            n = cross(e1, e2);
        }
    }
    return n;
}

ZoneSet surfaceGenerate(const io::Dictionary& d, Ctx& c) {
    const PolyMesh& m = *c.mesh;
    if (hasCoupled(m)) io::refuse(kTool, d.path() + ": surface zones on a mesh with coupled patches");
    const Surface s = readSurface(d, c);
    const double tol = d.getOrDefault<double>("tol", 1e-10);
    const auto& cc = c.geo->cellCentres;
    std::vector<int> side(static_cast<std::size_t>(m.nCells), 0);
    for (label f = 0; f < m.nInternalFaces(); ++f) {
        const Vec3 o = cc[static_cast<std::size_t>(m.owner[f])], n = cc[static_cast<std::size_t>(m.neighbour[f])];
        const Vec3 on = o - n;
        const auto hit = findLine(s, o + tol * on, n - tol * on);
        if (!hit) continue;
        const bool sign = dot(*hit, n - o) < 0;
        side[static_cast<std::size_t>(m.owner[f])] = sign ? -1 : 1;
        side[static_cast<std::size_t>(m.neighbour[f])] = sign ? 1 : -1;
    }
    ZoneSet r;
    r.faces.emplace();
    r.oriented = true;
    for (label f = 0; f < m.nInternalFaces(); ++f) {
        const int os = side[static_cast<std::size_t>(m.owner[f])], ns = side[static_cast<std::size_t>(m.neighbour[f])];
        if ((os == 1 && ns == -1) || (os == -1 && ns == 1)) {
            r.faces->push_back(f);
            r.flip.push_back(ns > os);
        }
    }
    return r;
}

// A patch name selected by an OpenFOAM wordRe (a regular expression when it
// has one's characters).
bool wordReMatch(const std::string& pattern, const std::string& name) {
    if (pattern == name) return true;
    if (pattern.find_first_of(".*+?[]()|^$\\{}") == std::string::npos) return false;
    try {
        return std::regex_match(name, std::regex(pattern));
    } catch (const std::regex_error&) {
        return false;
    }
}

// OpenFOAM 13 zoneGenerators::cylinderHeadPoints (multiValveEngine): the
// points above (along the piston axis) the lowest point shared by a static
// patch and a liner patch. Static patches: the non-constraint patches that
// are neither sliding nor the piston's or a valve's.
ZoneSet cylinderHeadGenerate(const io::Dictionary& d, Ctx& c) {
    io::ParseOptions po;
    po.caseDir = c.caseDir;
    const io::Dictionary dm = io::readDictionary(c.caseDir + "/constant/dynamicMeshDict", po);
    const io::Dictionary* mv = dm.findDict("mover");
    if (!mv || mv->getOrDefault<std::string>("type", "") != "multiValveEngine")
        throw std::runtime_error(d.path() + ": cylinderHeadPoints needs the multiValveEngine mover");
    const PolyMesh& m = *c.mesh;
    auto patchSet = [&](const std::vector<std::string>& names) {
        std::vector<char> in(m.patches.size(), 0);
        for (std::size_t p = 0; p < m.patches.size(); ++p)
            for (const std::string& n : names)
                if (wordReMatch(n, m.patches[p].name)) in[p] = 1;
        return in;
    };
    const std::vector<char> liner = patchSet(mv->get<std::vector<std::string>>("linerPatches"));
    const std::vector<char> sliding = patchSet(mv->get<std::vector<std::string>>("slidingPatches"));
    const io::Dictionary* pd = mv->findDict("piston");
    if (!pd) throw std::runtime_error(mv->path() + ": no piston dictionary");
    const Vec3 axis = pd->get<Vec3>("axis");
    std::vector<std::string> moving = pd->get<std::vector<std::string>>("patches");
    if (const io::Dictionary* vd = mv->findDict("valves"))
        for (const io::Entry* e : vd->entries())
            if (e->isDict()) {
                const auto v = e->dict().get<std::vector<std::string>>("patches");
                moving.insert(moving.end(), v.begin(), v.end());
            }
    const std::vector<char> movingSet = patchSet(moving);
    std::vector<char> head(static_cast<std::size_t>(m.nPoints()), 0), lin(head.size(), 0);
    for (std::size_t p = 0; p < m.patches.size(); ++p) {
        const bool st = !io::isConstraintPatchType(m.patches[p].type) && !sliding[p] && !movingSet[p];
        if (!st && !liner[p]) continue;
        for (label f = m.patches[p].start; f < m.patches[p].start + m.patches[p].size; ++f)
            for (label k = 0; k < m.faceSize(f); ++k) {
                const auto q = static_cast<std::size_t>(m.face(f)[k]);
                if (st) head[q] = 1;
                if (liner[p]) lin[q] = 1;
            }
    }
    double minZ = std::numeric_limits<double>::max();  // OpenFOAM great
    bool found = false;
    for (std::size_t q = 0; q < head.size(); ++q)
        if (head[q] && lin[q]) {
            minZ = std::min(minZ, double(dot(axis, m.points[q])));
            found = true;
        }
    if (!found) minZ = -1e15;  // -great: every point
    ZoneSet r;
    r.points.emplace();
    for (label q = 0; q < m.nPoints(); ++q)
        if (dot(axis, m.points[q]) > minZ) r.points->push_back(q);
    return r;
}

ZoneSet generate(const std::string& name, const io::Dictionary& d, const std::string& type, Ctx& c) {
    const std::string zoneName = d.getOrDefault<std::string>("name", name);
    // moveUpdate: see changedMoveUpdateZones (only a top-level generator's
    // flag is used, as OpenFOAM 13's zoneGeneratorList::movePoints).
    d.findEntry("moveUpdate");
    if (type == "lookup") return lookupZone(zoneName, d, c);
    if (type == "box") {
        std::vector<std::pair<Vec3, Vec3>> boxes;
        if (d.found("min")) {
            boxes.emplace_back(vec(d, "min"), vec(d, "max"));
        } else {
            const auto p = points3(d.lookupStream(d.found("box") ? "box" : "boxes"), d.path());
            if (p.size() % 2) throw std::runtime_error(d.path() + ": a box needs two points");
            for (std::size_t i = 0; i < p.size(); i += 2) boxes.emplace_back(p[i], p[i + 1]);
        }
        return volumeGenerate(d, c, [&](const Vec3& q) {
            for (const auto& [lo, hi] : boxes)
                if (q.x >= lo.x && q.x <= hi.x && q.y >= lo.y && q.y <= hi.y && q.z >= lo.z && q.z <= hi.z) return true;
            return false;
        });
    }
    if (type == "sphere") {
        const Vec3 ce = vec(d, "centre");
        const double r = d.get<double>("radius"), r2 = r * r;
        return volumeGenerate(d, c, [&](const Vec3& q) {
            const Vec3 dv = ce - q;
            return dot(dv, dv) <= r2;
        });
    }
    if (type == "cylinder" || type == "annulus") {
        const Vec3 p1 = vec(d, "point1"), p2 = vec(d, "point2");
        const Vec3 ax = p2 - p1;
        const double magAx2 = dot(ax, ax);
        double ro2, ri2 = -1;
        if (type == "cylinder") {
            const double r = d.get<double>("radius");
            ro2 = r * r;
        } else {
            const double ro = d.get<double>("outerRadius"), ri = d.get<double>("innerRadius");
            ro2 = ro * ro;
            ri2 = ri * ri;
        }
        const bool ann = type == "annulus";
        return volumeGenerate(d, c, [&](const Vec3& q) {
            const Vec3 dv = q - p1;
            const double magda = dot(dv, ax);
            if (magda > 0 && magda < magAx2) {
                const double d2 = dot(dv, dv) - magda * magda / magAx2;
                if (ann ? (d2 < ro2 && d2 > ri2) : d2 < ro2) return true;
            }
            return false;
        });
    }
    if (type == "containsPoints") {
        ZoneSet r;
        r.cells.emplace();
        for (const Vec3& p : points3(d.lookupStream("points"), d.path() + "/points")) {
            const label x = findCell(c, p);
            if (x >= 0)
                r.cells->push_back(x);
            else
                warn("Unable to find cell that contains point (" + std::to_string(p.x) + " " + std::to_string(p.y) +
                     " " + std::to_string(p.z) + ")");
        }
        return r;
    }
    if (type == "face") return faceGenerate(d, c);
    if (type == "plane") return planeGenerate(d, c);
    if (type == "point") return pointGenerate(d, c, zoneName);
    if (type == "union") return unionGenerate(d, c, false);
    if (type == "difference") return unionGenerate(d, c, true);
    if (type == "surface") return surfaceGenerate(d, c);
    if (type == "cylinderHeadPoints") return cylinderHeadGenerate(d, c);
    io::refuse(kTool, d.path() + ": zone generator " + type +
                          " (box, sphere, cylinder, annulus, containsPoints, lookup, face, plane, point, union, "
                          "difference, surface and cylinderHeadPoints are supported)");
    return {};
}

// zoneSet::store: replace a zone of the same name or append.
void store(std::vector<io::Zone>& zones, io::Zone z) {
    for (io::Zone& e : zones)
        if (e.name == z.name) {
            e = std::move(z);
            return;
        }
    zones.push_back(std::move(z));
}

}  // namespace

void applyZoneGenerators(const PolyMesh& mesh, io::MeshExtras& extras, const io::Dictionary& dict,
                         const std::string& caseDir, const std::string& dictPath) {
    const MeshGeometry geo = computeGeometry(mesh);
    Ctx c;
    c.mesh = &mesh;
    c.geo = &geo;
    c.extras = &extras;
    c.caseDir = caseDir;
    c.cellFaces.resize(static_cast<std::size_t>(mesh.nCells));
    for (label f = 0; f < mesh.nFaces(); ++f) {
        c.cellFaces[static_cast<std::size_t>(mesh.owner[f])].push_back(f);
        if (f < mesh.nInternalFaces()) c.cellFaces[static_cast<std::size_t>(mesh.neighbour[f])].push_back(f);
    }
    // OpenFOAM's cells() lists each cell's faces in face order.
    for (auto& cf : c.cellFaces) std::sort(cf.begin(), cf.end());
    for (const io::Entry* e : dict.entries()) {
        const std::string& key = e->keyword();
        if (key == "FoamFile") continue;
        ZoneSet zs;
        std::string zoneName = key;
        if (e->isDict()) {
            const io::Dictionary& sd = e->dict();
            zoneName = sd.getOrDefault<std::string>("name", key);
            // moveUpdate: zones that follow a moving mesh (static here).
            sd.findEntry("moveUpdate");
            zs = generate(key, sd, sd.found("type") ? sd.get<std::string>("type") : key, c);
        } else if (e->stream().empty()) {
            io::refuse(kTool, dictPath + ": a top-level generator entry without a dictionary (" + key + ";)");
        } else {
            continue;
        }
        if (zs.points) store(extras.pointZones, io::Zone{zoneName, "pointZone", *zs.points, {}, true});
        if (zs.cells) store(extras.cellZones, io::Zone{zoneName, "cellZone", *zs.cells, {}, true});
        if (zs.faces) store(extras.faceZones, io::Zone{zoneName, "faceZone", *zs.faces, zs.flip, zs.oriented});
    }
}

std::vector<std::string> changedMoveUpdateZones(const PolyMesh& mesh, const io::MeshExtras& extras,
                                                const io::Dictionary& dict, const std::string& caseDir) {
    std::vector<std::string> changed;
    std::optional<MeshGeometry> geo;
    Ctx c;
    io::MeshExtras tmp = extras;
    for (const io::Entry* e : dict.entries()) {
        if (!e->isDict()) continue;
        const io::Dictionary& sd = e->dict();
        if (!sd.getOrDefault<bool>("moveUpdate", false)) continue;
        if (!geo) {
            geo = computeGeometry(mesh);
            c.mesh = &mesh;
            c.geo = &*geo;
            c.extras = &tmp;
            c.caseDir = caseDir;
            c.cellFaces.resize(static_cast<std::size_t>(mesh.nCells));
            for (label f = 0; f < mesh.nFaces(); ++f) {
                c.cellFaces[static_cast<std::size_t>(mesh.owner[f])].push_back(f);
                if (f < mesh.nInternalFaces()) c.cellFaces[static_cast<std::size_t>(mesh.neighbour[f])].push_back(f);
            }
            for (auto& cf : c.cellFaces) std::sort(cf.begin(), cf.end());
        }
        const std::string zoneName = sd.getOrDefault<std::string>("name", e->keyword());
        const ZoneSet zs = generate(e->keyword(), sd, sd.found("type") ? sd.get<std::string>("type") : e->keyword(), c);
        auto differs = [&](const std::vector<io::Zone>& zones, const std::optional<std::vector<label>>& now) {
            if (!now) return false;
            for (const io::Zone& z : zones)
                if (z.name == zoneName) return z.labels != *now;
            return true;
        };
        if (differs(extras.pointZones, zs.points) || differs(extras.cellZones, zs.cells) ||
            differs(extras.faceZones, zs.faces))
            changed.push_back(zoneName);
    }
    return changed;
}

int runCreateZones(const std::vector<std::string>& argv) {
    std::string caseDir = ".", dictPath;
    bool clear = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-dict" && i + 1 < argv.size()) {
                dictPath = argv[++i];
            } else if (s == "-clear") {
                clear = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela createZones [-case <dir>] [-dict <file>] [-clear]\n"
                             "Generate cell, face and point zones from system/createZonesDict, as OpenFOAM 13's\n"
                             "createZones does.\n";
                return 0;
            } else if (s == "-region" || s == "-mesh" || s == "-fvMesh" || s == "-zonesGenerator" || s == "-parallel") {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                throw std::runtime_error("unknown option " + s + " (vela createZones -help)");
            }
        }
        if (dictPath.empty())
            dictPath = (fs::path(caseDir) / "system" / "createZonesDict").string();
        else if (fs::path(dictPath).is_relative())
            dictPath = (fs::path(caseDir) / dictPath).string();
        // OpenFOAM 13 runs without a system/controlDict (tutorials that keep
        // a controlDict.orig): default write options then.
        std::string timeName = "constant";
        io::WriteOptions wo;
        if (fs::exists(fs::path(caseDir) / "system" / "controlDict")) {
            const io::ControlDict control = io::readControlDict(caseDir);
            if (!io::listTimes(caseDir).empty()) timeName = io::startTimeDir(caseDir, control).name;
            wo = control.writeOptions();
        } else if (!io::listTimes(caseDir).empty()) {
            timeName = io::listTimes(caseDir).front().name;
        }
        std::cout << "Create mesh for time = " << timeName << "\n\n";
        const std::string pmDir = io::polyMeshDir(caseDir);
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(pmDir, &extras);
        if (clear) {
            extras.cellZones.clear();
            extras.faceZones.clear();
            extras.pointZones.clear();
        }
        std::cout << "Reading \"" << fs::path(dictPath).filename().string() << "\"\n\n";
        applyZoneGenerators(mesh, extras, io::readDictionary(dictPath), caseDir, dictPath);
        const fs::path pm(pmDir);
        if (!extras.pointZones.empty())
            io::writeZones(extras.pointZones, (pm / "pointZones").string(), "pointZoneList", "pointLabels", wo,
                           "constant/polyMesh", true);
        if (!extras.cellZones.empty())
            io::writeZones(extras.cellZones, (pm / "cellZones").string(), "cellZoneList", "cellLabels", wo,
                           "constant/polyMesh", true);
        if (!extras.faceZones.empty())
            io::writeZones(extras.faceZones, (pm / "faceZones").string(), "faceZoneList", "faceLabels", wo,
                           "constant/polyMesh", true);
        std::cout << "End\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela createZones):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
