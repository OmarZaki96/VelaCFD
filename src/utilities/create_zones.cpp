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
#include "vela/utilities/set_waves.hpp"
#include "vela/utilities/per_processor.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <optional>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>

#include "../fv/coded/coded_library.hpp"
#include "field_files.hpp"
#include "searchable_surface_line.hpp"
#include "tri_surface_io.hpp"
#include "vela/fv/foundation_waves.hpp"
#include "vela/fv/level_set13.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/values.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/utilities/set_waves.hpp"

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

// The face each cyclic (or cyclicSlip) face is coupled to, matched in order
// with the neighbour patch's faces; -1 elsewhere. Other couplings are
// refused (`what` names the selection for the message).
std::vector<label> cyclicPartners(const PolyMesh& m, const std::string& what) {
    std::vector<label> partner(static_cast<std::size_t>(m.nFaces()), -1);
    for (const Patch& p : m.patches) {
        if (p.type == "cyclic" || p.type == "cyclicSlip") {
            const auto it = std::find_if(m.patches.begin(), m.patches.end(),
                                         [&](const Patch& q) { return q.name == p.coupling.neighbourPatch; });
            if (it == m.patches.end() || it->size != p.size)
                throw std::runtime_error(what + ": cyclic " + p.name + " has no matching neighbour patch");
            for (label i = 0; i < p.size; ++i) partner[static_cast<std::size_t>(p.start + i)] = it->start + i;
        } else if (p.type == "cyclicAMI" || p.type == "cyclicACMI" || p.type == "processor" ||
                   p.type == "processorCyclic" || p.type == "nonConformalCyclic") {
            io::refuse(kTool, what + " on a mesh with " + p.type + " patches");
        }
    }
    return partner;
}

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

// intersection: the elements every sub-generator selects (a zone type is
// produced when any sub-generator gives it, but only elements counted by all
// of them survive); an oriented face takes the last oriented flip.
ZoneSet intersectionGenerate(const io::Dictionary& d, Ctx& c) {
    const ZT zt = zoneTypeOf(d, true);
    const PolyMesh& m = *c.mesh;
    std::vector<label> np, nc, nf;
    std::vector<char> flip;
    const std::vector<Sub> subs = subGenerators(d);
    for (const Sub& s : subs) {
        const ZoneSet zs = runSub(s, c);
        if (zt == ZT::point || (zt == ZT::all && zs.points)) {
            np.resize(static_cast<std::size_t>(m.nPoints()), 0);
            if (zs.points)
                for (label x : *zs.points) ++np[static_cast<std::size_t>(x)];
        }
        if (zt == ZT::cell || (zt == ZT::all && zs.cells)) {
            nc.resize(static_cast<std::size_t>(m.nCells), 0);
            if (zs.cells)
                for (label x : *zs.cells) ++nc[static_cast<std::size_t>(x)];
        }
        if (zt == ZT::face || (zt == ZT::all && zs.faces)) {
            nf.resize(static_cast<std::size_t>(m.nFaces()), 0);
            if (zs.faces) {
                if (zs.oriented) flip.resize(static_cast<std::size_t>(m.nFaces()), 0);
                for (std::size_t k = 0; k < zs.faces->size(); ++k) {
                    const auto f = static_cast<std::size_t>((*zs.faces)[k]);
                    ++nf[f];
                    if (zs.oriented) flip[f] = zs.flip[k];
                }
            }
        }
        if ((zt == ZT::point && !zs.points) || (zt == ZT::cell && !zs.cells) || (zt == ZT::face && !zs.faces))
            io::refuse(kTool, d.path() + ": " + s.name +
                                  " does not give the zone type selected (OpenFOAM 13 "
                                  "dereferences a missing zone)");
    }
    const label n = static_cast<label>(subs.size());
    auto all = [n](const std::vector<label>& cnt) {
        std::vector<label> r;
        for (std::size_t i = 0; i < cnt.size(); ++i)
            if (cnt[i] == n) r.push_back(static_cast<label>(i));
        return r;
    };
    ZoneSet r;
    if (!np.empty()) r.points = all(np);
    if (!nc.empty()) r.cells = all(nc);
    if (!nf.empty()) {
        r.faces = all(nf);
        if (!flip.empty()) {
            r.oriented = true;
            for (label f : *r.faces) r.flip.push_back(flip[static_cast<std::size_t>(f)] != 0);
        }
    }
    return r;
}

// remove: deletes the named zones (the others keep their order).
ZoneSet removeGenerate(const io::Dictionary& d, Ctx& c) {
    auto names = [&](const char* one, const char* many) {
        std::vector<std::string> w;
        if (d.found(one))
            w.push_back(d.get<std::string>(one));
        else if (d.found(many))
            w = d.get<std::vector<std::string>>(many);
        return w;
    };
    auto drop = [](std::vector<io::Zone>& zl, const std::vector<std::string>& w) {
        for (const std::string& n : w)
            zl.erase(std::remove_if(zl.begin(), zl.end(), [&](const io::Zone& z) { return z.name == n; }), zl.end());
    };
    drop(c.extras->pointZones, names("pointZone", "pointZones"));
    drop(c.extras->cellZones, names("cellZone", "cellZones"));
    drop(c.extras->faceZones, names("faceZone", "faceZones"));
    return ZoneSet();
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
                const std::vector<label> partner = cyclicPartners(m, d.path() + ": cellFaces " + mode);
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
                for (label f = m.nInternalFaces(); f < m.nFaces(); ++f) {
                    const auto fi = static_cast<std::size_t>(f);
                    const bool o = in[static_cast<std::size_t>(m.owner[f])];
                    if (partner[fi] < 0) {
                        if (mode == "outer" && o) sel[fi] = 1;
                        continue;
                    }
                    // (a cyclic face: the cell across the couple)
                    const bool n = in[static_cast<std::size_t>(m.owner[static_cast<std::size_t>(partner[fi])])];
                    if (mode == "inner") {
                        if (o && n) sel[fi] = 1;
                    } else if (o && !n) {
                        sel[fi] = 1;
                        flip[fi] = 0;
                    } else if (!o && n) {
                        sel[fi] = 1;
                        flip[fi] = 1;
                    }
                }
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
    // Cyclic patches (faces matched in order with the neighbour patch's)
    // take the neighbour cell's centre across the couple, moved by the
    // translation between the two faces; other couplings are refused.
    const std::vector<label> partner = cyclicPartners(m, d.path() + ": plane zones");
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
    bool coupledFaces = false;
    {
        std::vector<char> on(static_cast<std::size_t>(m.nFaces()), 0);
        for (label fl = m.nInternalFaces(); fl < m.nFaces(); ++fl) {
            const auto f = static_cast<std::size_t>(fl);
            if (partner[f] < 0) continue;
            const auto g = static_cast<std::size_t>(partner[f]);
            const Vec3 &af = c.geo->faceAreas[f], &ag = c.geo->faceAreas[g];
            const double cosA = dot(af, ag) / std::sqrt(dot(af, af) * dot(ag, ag));
            if (cosA > -1 + 1e-6) io::refuse(kTool, d.path() + ": plane zones across a rotational cyclic");
            // (the neighbour cell's centre moved across the couple)
            const Vec3 nbr = c.geo->cellCentres[static_cast<std::size_t>(m.owner[g])] +
                             (c.geo->faceCentres[f] - c.geo->faceCentres[g]);
            if (above[static_cast<std::size_t>(m.owner[f])] != (dot(nbr - pt, nrm) > 0)) on[f] = on[g] = 1;
        }
        for (label f = m.nInternalFaces(); f < m.nFaces(); ++f)
            if (on[static_cast<std::size_t>(f)]) {
                faces.push_back(f);
                coupledFaces = true;
            }
    }
    if (inc == "closest" && coupledFaces)
        io::refuse(kTool, d.path() + ": include closest with plane faces on cyclic patches");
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
    // searchableSurfaces::disk and ::cylinder (in double precision).
    enum class Shape { none, disk, cylinder } shape = Shape::none;
    std::array<double, 3> o{}, n{}, p1{}, p2{}, axis{};
    double radius = 0, magDir = 0;
};

using D3a = std::array<double, 3>;
D3a d3(const Vec3& v) { return {double(v.x), double(v.y), double(v.z)}; }
D3a sub3(const D3a& a, const D3a& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
D3a add3(const D3a& a, const D3a& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
D3a mul3(double s, const D3a& a) { return {s * a[0], s * a[1], s * a[2]}; }
double dot3(const D3a& a, const D3a& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
D3a cross3(const D3a& a, const D3a& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
double mag3(const D3a& a) { return std::sqrt(dot3(a, a)); }
D3a div3(const D3a& a, double s) { return {a[0] / s, a[1] / s, a[2] / s}; }
Vec3 vec3(const D3a& a) {
    return Vec3{static_cast<scalar>(a[0]), static_cast<scalar>(a[1]), static_cast<scalar>(a[2])};
}
constexpr double kVSmall = 1e-300, kRootVSmall = 1e-150, kVGreat = 1e300;

// disk::findLine: a hit when start and end are on different sides (sign:
// >= 0 positive) and the start's distance from the axis is within the
// radius; the normal is the disk's.
std::optional<Vec3> diskLine(const Surface& s, const D3a& a, const D3a& b) {
    const double parallel = dot3(sub3(a, s.o), s.n);
    const double pe = dot3(sub3(b, s.o), s.n);
    if ((parallel >= 0) == (pe >= 0)) return std::nullopt;
    D3a v = sub3(sub3(a, s.o), mul3(parallel, s.n));
    const double magV = mag3(v);
    if (magV <= s.radius) return vec3(s.n);
    return std::nullopt;
}

// cylinder::findLine (findLineAll's near hit, else its far one) and
// getNormal at the hit.
std::optional<Vec3> cylinderLine(const Surface& s, const D3a& start, const D3a& end) {
    const D3a& u = s.axis;
    auto radius2 = [&](const D3a& pt) {
        const D3a x = cross3(sub3(pt, s.p1), u);
        return dot3(x, x);
    };
    const D3a point1Start = sub3(start, s.p1), point2Start = sub3(start, s.p2), point1End = sub3(end, s.p1);
    const double s1 = dot3(point1Start, u), s2 = dot3(point1End, u);
    if ((s1 < 0 && s2 < 0) || (s1 > s.magDir && s2 > s.magDir)) return std::nullopt;
    D3a V = sub3(end, start);
    const double magV = mag3(V);
    if (magV < kRootVSmall) return std::nullopt;
    V = div3(V, magV);
    double tPoint1, tPoint2, tNear = kVGreat, tFar = kVGreat;
    const double sq = s.radius * s.radius;
    {
        const double sv = dot3(V, u);
        if (std::abs(sv) > kVSmall) {
            tPoint1 = -s1 / sv;
            tPoint2 = -dot3(point2Start, u) / sv;
            if (tPoint2 < tPoint1) std::swap(tPoint1, tPoint2);
            if (tPoint1 > magV || tPoint2 < 0) return std::nullopt;
            if (tPoint1 >= 0 && tPoint1 <= magV && radius2(add3(start, mul3(tPoint1, V))) <= sq) tNear = tPoint1;
            if (tPoint2 >= 0 && tPoint2 <= magV && radius2(add3(start, mul3(tPoint2, V))) <= sq) {
                if (tNear <= 1)
                    tFar = tPoint2;
                else
                    tNear = tPoint2;
            }
        } else {
            tPoint1 = -kVGreat;
            tPoint2 = kVGreat;
        }
    }
    const D3a x = cross3(point1Start, u), y = cross3(V, u);
    const double qa = dot3(y, y), qb = 2 * dot3(x, y), qc = dot3(x, x) - sq;
    const double disc = qb * qb - 4 * qa * qc;
    auto insert = [&](double t) {
        if (t < tNear) {
            tFar = tNear;
            tNear = t;
        } else if (t < tFar) {
            tFar = t;
        }
    };
    if (disc < 0) return std::nullopt;
    if (disc < kRootVSmall) {
        if (std::abs(qa) > kRootVSmall) {
            const double t1 = -qb / (2 * qa);
            if (t1 >= 0 && t1 <= magV && t1 >= tPoint1 && t1 <= tPoint2)
                insert(t1);
            else
                return std::nullopt;
        } else if (qc > 0) {
            return std::nullopt;
        }
    } else {
        if (std::abs(qa) > kRootVSmall) {
            const double sqrtDisc = std::sqrt(disc);
            double t1 = (-qb - sqrtDisc) / (2 * qa), t2 = (-qb + sqrtDisc) / (2 * qa);
            if (t2 < t1) std::swap(t1, t2);
            if (t1 >= 0 && t1 <= magV && t1 >= tPoint1 && t1 <= tPoint2) insert(t1);
            if (t2 >= 0 && t2 <= magV && t2 >= tPoint1 && t2 <= tPoint2) insert(t2);
        } else if (qc > 0) {
            return std::nullopt;
        }
    }
    double t;
    if (tNear >= 0 && tNear <= magV)
        t = tNear;
    else if (tFar >= 0 && tFar <= magV)
        t = tFar;
    else
        return std::nullopt;
    const D3a hit = add3(start, mul3(t, V));
    D3a v = sub3(hit, s.p1);
    const double parallel = dot3(v, u);
    v = sub3(v, mul3(parallel, u));
    const double mv = mag3(v);
    const double r = s.radius;
    if (parallel <= 0) return (mv - r) < std::abs(parallel) ? vec3(mul3(-1, u)) : vec3(div3(v, mv));
    if (parallel <= 0.5 * s.magDir) return (mv >= r || (r - mv) < parallel) ? vec3(div3(v, mv)) : vec3(mul3(-1, u));
    if (parallel <= s.magDir) return (mv >= r || (r - mv) < (s.magDir - parallel)) ? vec3(div3(v, mv)) : vec3(u);
    return (mv - r) < (parallel - s.magDir) ? vec3(u) : vec3(div3(v, mv));
}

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
    if (type == "disk" || type == "searchableDisk") {
        s.shape = Surface::Shape::disk;
        s.o = d3(vec(d, "origin"));
        const D3a nn = d3(vec(d, "normal"));
        s.n = div3(nn, mag3(nn));
        s.radius = d.get<double>("radius");
        return s;
    }
    if (type == "cylinder" || type == "searchableCylinder") {
        s.shape = Surface::Shape::cylinder;
        s.p1 = d3(vec(d, "point1"));
        s.p2 = d3(vec(d, "point2"));
        s.magDir = mag3(sub3(s.p2, s.p1));
        s.axis = div3(sub3(s.p2, s.p1), s.magDir);
        s.radius = d.get<double>("radius");
        return s;
    }
    if (type != "triSurface" && type != "triSurfaceMesh")
        io::refuse(kTool, d.path() + ": surface " + type + " (triSurface, plate, disk and cylinder are supported)");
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
    if (s.shape == Surface::Shape::disk) return diskLine(s, d3(a), d3(b));
    if (s.shape == Surface::Shape::cylinder) return cylinderLine(s, d3(a), d3(b));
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
    if (type == "hemisphere") {
        // OpenFOAM 14 zoneGenerators::hemisphere: inside the sphere and on
        // the side of the centre that (axis - centre) points to (axis is
        // read as a point).
        const Vec3 ce = vec(d, "centre"), ax = vec(d, "axis");
        const double r = d.get<double>("radius"), r2 = r * r;
        const Vec3 dir = ax - ce;
        return volumeGenerate(d, c, [&](const Vec3& q) {
            const Vec3 dv = q - ce;
            return dot(dv, dv) <= r2 && dot(dv, dir) >= 0;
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
    if (type == "patch") {
        // polyBoundaryMesh::patchSet(dict): `patch` or `patches`, names,
        // groups or quoted regular expressions; faces in face order.
        const io::TokenList& ts = d.lookupStream(d.found("patch") ? "patch" : "patches");
        std::vector<std::pair<bool, std::string>> names;  // (regex, text)
        for (const io::Token& t : ts) {
            if (t.type == io::Token::Type::String)
                names.emplace_back(true, t.text);
            else if (t.isWord())
                names.emplace_back(false, t.text);
        }
        auto match = [&](const std::string& n) {
            for (const auto& [re, text] : names)
                if (re ? std::regex_match(n, std::regex(text)) : n == text) return true;
            return false;
        };
        const PolyMesh& m = *c.mesh;
        std::vector<char> sel(static_cast<std::size_t>(m.nFaces()), 0);
        for (std::size_t p = 0; p < m.patches.size(); ++p) {
            bool hit = match(m.patches[p].name);
            if (c.extras && p < c.extras->patches.size())
                for (const std::string& g : c.extras->patches[p].groups) hit = hit || match(g);
            if (!hit) continue;
            for (label k = 0; k < m.patches[p].size; ++k) sel[static_cast<std::size_t>(m.patches[p].start + k)] = 1;
        }
        ZoneSet r;
        r.faces = indices(sel);
        r.flip.assign(r.faces->size(), false);
        r.oriented = true;
        return r;
    }
    if (type == "normal") {
        // Faces of the sub-generator whose unit normal is within `tol` of
        // `normal` (|1 - n.normal| < tol).
        const std::vector<Sub> subs = subGenerators(d);
        if (subs.empty()) throw std::runtime_error(d.path() + ": normal needs a zone generator");
        const ZoneSet sub = runSub(subs.front(), c);
        if (!sub.faces) throw std::runtime_error(d.path() + ": zone " + subs.front().name + " is not a face zone");
        Vec3 n = vec(d, "normal");
        n = n / mag(n);
        const double tol = d.get<double>("tol");
        ZoneSet r;
        r.faces.emplace();
        for (label f : *sub.faces) {
            const Vec3& a = c.geo->faceAreas[static_cast<std::size_t>(f)];
            const Vec3 fn = a / mag(a);
            if (std::abs(1 - dot(fn, n)) < tol) r.faces->push_back(f);
        }
        r.flip.assign(r.faces->size(), false);
        r.oriented = true;
        return r;
    }
    if (type == "face") return faceGenerate(d, c);
    if (type == "plane") return planeGenerate(d, c);
    if (type == "point") return pointGenerate(d, c, zoneName);
    if (type == "union") return unionGenerate(d, c, false);
    if (type == "intersection") return intersectionGenerate(d, c);
    if (type == "remove") return removeGenerate(d, c);
    if (type == "difference") return unionGenerate(d, c, true);
    if (type == "surface") return surfaceGenerate(d, c);
    if (type == "cylinderHeadPoints") return cylinderHeadGenerate(d, c);
    io::refuse(kTool,
               d.path() + ": zone generator " + type +
                   " (box, sphere, hemisphere, cylinder, annulus, containsPoints, lookup, face, patch, normal, plane, "
                   "point, union, intersection, remove, "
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

SurfaceLine searchableSurfaceLine(const io::Dictionary& d, const std::string& caseDir) {
    Ctx c;
    c.caseDir = caseDir;
    auto s = std::make_shared<Surface>(readSurface(d, c));
    return [s](const Vec3& a, const Vec3& b) { return findLine(*s, a, b); };
}

bool writeOptionalEntries(const std::string& caseDir) {
    const fs::path cd = fs::path(caseDir) / "system" / "controlDict";
    if (!fs::exists(cd)) return false;
    const io::Dictionary d = io::readDictionary(cd.string());
    const io::Dictionary* is = d.findDict("InfoSwitches");
    return is && is->getOrDefault<double>("writeOptionalEntries", 0) != 0;
}

namespace {

// OpenFOAM 14's "surfaces" field function: a value inside each surface, a
// default elsewhere, blended in the cells (patch faces) the surface cuts by
// the fraction of the cell volume (face area) inside it. The fraction comes
// from the signed distance of the points to the surface (negative inside):
// the part of the element where that distance, linear along each edge, is
// negative.
struct InsideShape {
    enum class Kind { sphere, cylinder, box, plane } kind;
    D3a a{}, b{};  // sphere centre / cylinder point1 / box min / plane point; cylinder point2 / box max / normal
    double r = 0;
    D3a lo{}, hi{};  // bounds (a plane: none)
    bool bounded = true;
};

InsideShape readInsideShape(const io::Dictionary& d) {
    InsideShape s;
    const std::string type = d.get<std::string>("type");
    auto v = [&](const char* k) { return d3(d.get<Vec3>(k)); };
    if (type == "sphere") {
        s.kind = InsideShape::Kind::sphere;
        s.a = v("centre");
        s.r = d.get<double>("radius");
        s.lo = sub3(s.a, {s.r, s.r, s.r});
        s.hi = add3(s.a, {s.r, s.r, s.r});
    } else if (type == "cylinder") {
        s.kind = InsideShape::Kind::cylinder;
        s.a = v("point1");
        s.b = v("point2");
        s.r = d.get<double>("radius");
        for (int k = 0; k < 3; ++k) {
            s.lo[k] = std::min(s.a[k], s.b[k]) - s.r;
            s.hi[k] = std::max(s.a[k], s.b[k]) + s.r;
        }
    } else if (type == "box") {
        s.kind = InsideShape::Kind::box;
        s.a = v("min");
        s.b = v("max");
        s.lo = s.a;
        s.hi = s.b;
    } else if (type == "plane") {
        s.kind = InsideShape::Kind::plane;
        s.a = v("point");
        const D3a n = v("normal");
        s.b = div3(n, mag3(n));
        s.bounded = false;
    } else {
        io::refuse("fieldFunction", d.path() + ": a surfaces field function surface of type '" + type +
                                        "' (sphere, cylinder, box and plane are supported)");
    }
    return s;
}

// Signed distance from x to the shape's surface, negative inside.
double signedDistance(const InsideShape& s, const D3a& x) {
    switch (s.kind) {
        case InsideShape::Kind::sphere: {
            // (the distance to the nearest point on the sphere; inside where
            // the square distance to the centre is at most the radius squared)
            const D3a n = sub3(x, s.a);
            const double magN = mag3(n);
            const D3a hit = magN < kRootVSmall ? add3(s.a, D3a{s.r, 0, 0}) : add3(s.a, mul3(s.r, div3(n, magN)));
            const double dist = mag3(sub3(x, hit));
            return dot3(n, n) <= s.r * s.r ? -dist : dist;
        }
        case InsideShape::Kind::plane:
            return dot3(sub3(x, s.a), s.b);
        case InsideShape::Kind::box: {
            double out = 0, in = -kVGreat;
            for (int k = 0; k < 3; ++k) {
                const double e = std::max(s.a[k] - x[k], x[k] - s.b[k]);  // > 0 outside this slab
                if (e > 0) out += e * e;
                in = std::max(in, e);
            }
            return out > 0 ? std::sqrt(out) : in;
        }
        case InsideShape::Kind::cylinder: {
            // OpenFOAM 14's nearest point on a finite cylinder: beyond an end,
            // the end disc; between the ends, the wall or the end disc on the
            // nearer half's side, whichever is closer. Inside: within the ends
            // and the radius.
            const D3a ax = sub3(s.b, s.a);
            const double len = mag3(ax);
            const D3a u = div3(ax, len);
            D3a v = sub3(x, s.a);
            const double t = dot3(v, u);
            v = sub3(v, mul3(t, u));
            const double magV = mag3(v);
            v = magV < kRootVSmall ? D3a{0, 0, 0} : div3(v, magV);
            const bool inside = t >= 0 && t <= len && magV <= s.r;
            D3a hit;
            if (t <= 0) {
                hit = add3(s.a, mul3(std::min(magV, s.r), v));
            } else if (t >= len) {
                hit = add3(s.b, mul3(std::min(magV, s.r), v));
            } else {
                D3a wall;
                if (magV < kRootVSmall) {
                    D3a e = cross3(D3a{1, 0, 0}, u);
                    if (mag3(e) < 1e-15) e = cross3(D3a{0, 1, 0}, u);
                    wall = add3(x, mul3(s.r, div3(e, mag3(e))));
                } else {
                    wall = add3(x, mul3(s.r - magV, v));
                }
                const D3a end = add3(t < 0.5 * len ? s.a : s.b, mul3(std::min(magV, s.r), v));
                const D3a dw = sub3(x, wall), de = sub3(x, end);
                hit = dot3(dw, dw) < dot3(de, de) ? wall : end;
            }
            const double dist = mag3(sub3(x, hit));
            return inside ? -dist : dist;
        }
    }
    return kVGreat;
}

// Point distances; points whose neighbourhood (the longest edge through
// them) misses the shape's bounds are far outside.
std::vector<double> pointDistances(const InsideShape& s, const PolyMesh& m, const std::vector<label>* pointsOnly) {
    std::vector<double> len(m.points.size(), -kVGreat);
    for (label f = 0; f < m.nFaces(); ++f) {
        const label n = m.faceSize(f);
        const label* fv = m.face(f);
        for (label i = 0; i < n; ++i) {
            const label p = fv[i], q = fv[(i + 1) % n];
            const double l =
                mag3(sub3(d3(m.points[static_cast<std::size_t>(p)]), d3(m.points[static_cast<std::size_t>(q)])));
            len[static_cast<std::size_t>(p)] = std::max(len[static_cast<std::size_t>(p)], l);
            len[static_cast<std::size_t>(q)] = std::max(len[static_cast<std::size_t>(q)], l);
        }
    }
    std::vector<double> d(m.points.size(), 1e150);
    auto one = [&](std::size_t p) {
        const D3a x = d3(m.points[p]);
        if (s.bounded)
            for (int k = 0; k < 3; ++k)
                if (x[k] + len[p] < s.lo[k] || x[k] - len[p] > s.hi[k]) return;
        d[p] = signedDistance(s, x);
    };
    if (pointsOnly)
        for (label p : *pointsOnly) one(static_cast<std::size_t>(p));
    else
        for (std::size_t p = 0; p < d.size(); ++p) one(p);
    return d;
}

// The part of face f where d < 0, its vertices in the face's order (the
// face's own points and the crossings of its edges), with the crossings'
// edge keys (-1 for the face's own points).
struct ClippedFace {
    std::vector<D3a> pts;
    std::vector<std::pair<label, label>> key;
};
// The inside (d < 0) part of a face: one piece for each run of inside
// points between two crossings, so that inside corners that only touch
// across the face are separate pieces (as OpenFOAM 14 cuts a face: the
// inside side is the separated one). A face wholly inside is one piece.
std::vector<ClippedFace> clipFace(const PolyMesh& m, label f, const std::vector<double>& d) {
    std::vector<ClippedFace> out;
    const label n = m.faceSize(f);
    const label* fv = m.face(f);
    const auto dd = [&](label i) { return d[static_cast<std::size_t>(fv[i % n])]; };
    const auto xx = [&](label i) { return d3(m.points[static_cast<std::size_t>(fv[i % n])]); };
    label s0 = 0;
    while (s0 < n && dd(s0) < 0) ++s0;
    if (s0 == n) {
        ClippedFace c;
        for (label i = 0; i < n; ++i) {
            c.pts.push_back(xx(i));
            c.key.push_back({-1, -1});
        }
        out.push_back(std::move(c));
        return out;
    }
    ClippedFace* cur = nullptr;
    for (label k = 0; k < n; ++k) {
        const label i = s0 + k;
        const double dp = dd(i), dq = dd(i + 1);
        if (dp < 0 && cur) {
            cur->pts.push_back(xx(i));
            cur->key.push_back({-1, -1});
        }
        if ((dp < 0) != (dq < 0)) {
            const label p = fv[i % n], q = fv[(i + 1) % n];
            const D3a xp = xx(i), xq = xx(i + 1);
            const double w = dp / (dp - dq);
            if (!cur) {
                out.emplace_back();
                cur = &out.back();
            }
            cur->pts.push_back(add3(xp, mul3(w, sub3(xq, xp))));
            cur->key.push_back({std::min(p, q), std::max(p, q)});
            if (dp < 0) cur = nullptr;  // (the run ends at this crossing)
        }
    }
    return out;
}

D3a meanPoint(const std::vector<D3a>& p) {
    D3a m{0, 0, 0};
    for (const D3a& x : p) m = add3(m, x);
    return div3(m, double(p.size()));
}

// Area vector of a polygon from triangles on each edge and `base`.
D3a fanArea(const std::vector<D3a>& p, const D3a& base) {
    D3a a{0, 0, 0};
    for (std::size_t i = 0; i < p.size(); ++i) {
        const D3a& p0 = p[i];
        const D3a& p1 = p[(i + 1) % p.size()];
        a = add3(a, mul3(0.5, cross3(sub3(p1, p0), sub3(base, p0))));
    }
    return a;
}

// The cap's area vector and centre: triangles on the edges of all of its
// loops (a cell can be cut in more than one) and the mean of all their
// points, the centre weighted by each triangle's area projected on the
// cap's area vector.
std::pair<D3a, D3a> capAreaAndCentre(const std::vector<std::vector<D3a>>& loops) {
    D3a base{0, 0, 0};
    std::size_t np = 0;
    for (const auto& p : loops)
        for (const D3a& x : p) base = add3(base, x), ++np;
    base = div3(base, double(np));
    D3a area{0, 0, 0};
    for (const auto& p : loops) area = add3(area, fanArea(p, base));
    const double a2 = dot3(area, area);
    if (a2 <= kVSmall) return {area, base};
    D3a c{0, 0, 0};
    for (const auto& p : loops)
        for (std::size_t i = 0; i < p.size(); ++i) {
            const D3a& p0 = p[i];
            const D3a& p1 = p[(i + 1) % p.size()];
            const D3a t = mul3(0.5, cross3(sub3(p1, p0), sub3(base, p0)));
            c = add3(c, mul3(dot3(area, t) / a2 / 3, add3(add3(p0, p1), base)));
        }
    return {area, c};
}

// Fraction of each cell's volume where d < 0, as OpenFOAM 14 measures it:
// the pyramids from the average of the cell's face centres to each face's
// (uncut) centre, over that face's area where d < 0, plus the pyramid to
// the cap (the surface where d = 0 inside the cell), over the cell volume.
std::vector<double> cellInsideFractions(const PolyMesh& m, const std::vector<double>& d) {
    const MeshGeometry g = computePolyGeometry(m);
    std::vector<std::vector<label>> cellFaces(static_cast<std::size_t>(m.nCells));
    for (label f = 0; f < m.nFaces(); ++f) {
        cellFaces[static_cast<std::size_t>(m.owner[static_cast<std::size_t>(f)])].push_back(f);
        if (f < m.nInternalFaces())
            cellFaces[static_cast<std::size_t>(m.neighbour[static_cast<std::size_t>(f)])].push_back(f);
    }
    std::vector<double> frac(static_cast<std::size_t>(m.nCells), 0.0);
    for (label c = 0; c < m.nCells; ++c) {
        const auto& cf = cellFaces[static_cast<std::size_t>(c)];
        int nIn = 0, nAll = 0;
        for (label f : cf)
            for (label i = 0; i < m.faceSize(f); ++i) {
                ++nAll;
                nIn += d[static_cast<std::size_t>(m.face(f)[i])] < 0;
            }
        if (nIn == 0) continue;
        if (nIn == nAll) {
            frac[static_cast<std::size_t>(c)] = 1;
            continue;
        }
        D3a avg{0, 0, 0};
        for (label f : cf) avg = add3(avg, d3(g.faceCentres[static_cast<std::size_t>(f)]));
        avg = div3(avg, double(cf.size()));
        double vIn = 0;
        // Cap edges: from the entry crossing to the exit crossing reversed.
        std::map<std::pair<label, label>, std::pair<label, label>> next;
        std::map<std::pair<label, label>, D3a> at;
        for (label f : cf) {
            const bool own = m.owner[static_cast<std::size_t>(f)] == c;
            std::vector<D3a> all;
            for (label i = 0; i < m.faceSize(f); ++i)
                all.push_back(d3(m.points[static_cast<std::size_t>(m.face(f)[i])]));
            for (ClippedFace& cl : clipFace(m, f, d)) {
                if (cl.pts.size() >= 3) {
                    const D3a a = fanArea(cl.pts, meanPoint(all));  // (the face's own orientation)
                    vIn += (own ? 1 : -1) * dot3(a, sub3(d3(g.faceCentres[static_cast<std::size_t>(f)]), avg)) / 3;
                }
                if (!own) {
                    std::reverse(cl.pts.begin(), cl.pts.end());
                    std::reverse(cl.key.begin(), cl.key.end());
                }
                // In the clipped polygon (outward), a crossing followed by a
                // crossing is a straight cut A -> B; the cap runs B -> A.
                const std::size_t n = cl.pts.size();
                for (std::size_t i = 0; i < n; ++i) {
                    const std::size_t j = (i + 1) % n;
                    if (cl.key[i].first < 0 || cl.key[j].first < 0) continue;
                    next[cl.key[j]] = cl.key[i];
                    at[cl.key[j]] = cl.pts[j];
                    at[cl.key[i]] = cl.pts[i];
                }
            }
        }
        // Chain the cap edges into loops.
        std::set<std::pair<label, label>> done;
        std::vector<std::vector<D3a>> loops;
        for (const auto& kv : next) {
            if (done.count(kv.first)) continue;
            std::vector<D3a> loop;
            auto k = kv.first;
            while (!done.count(k)) {
                done.insert(k);
                loop.push_back(at[k]);
                const auto it = next.find(k);
                if (it == next.end()) break;
                k = it->second;
            }
            if (loop.size() >= 3) loops.push_back(std::move(loop));
        }
        if (!loops.empty()) {
            const auto [area, centre] = capAreaAndCentre(loops);
            vIn += dot3(area, sub3(centre, avg)) / 3;
        }
        frac[static_cast<std::size_t>(c)] = vIn / double(g.cellVolumes[static_cast<std::size_t>(c)]);
    }
    return frac;
}

}  // namespace

namespace {
// A Function2 of OpenFOAM 14's atmosphericBoundaryLayerProperties (z0,
// zGround): constant values only.
double ablConstant(const io::Dictionary& d, const std::string& key, const std::string& where) {
    const io::Entry* e = d.findEntry(key);
    if (!e) io::refuse("fieldFunction", where + ": " + key + " is missing");
    std::vector<io::Token> t(e->stream().begin(), e->stream().end());
    if (t.size() == 2 && t[0].isWord() && (t[0].text == "constant" || t[0].text == "uniform") && t[1].isNumber())
        return t[1].number();
    if (t.size() == 1 && t[0].isNumber()) return t[0].number();
    io::refuse("fieldFunction", where + ": " + key + " is not a constant (only constant Function2s are supported)");
    return 0;
}

// OpenFOAM 14's atmospheric boundary layer (constant/
// atmosphericBoundaryLayerProperties): U, k, epsilon or z0 at the cell
// centres or a patch's face centres.
std::vector<double> atmosphericBoundaryLayerValues(const std::string& caseDir, const std::string& region,
                                                   const std::string& path, const io::Dictionary& spec,
                                                   const std::string& type, int nComp, const PolyMesh& mesh,
                                                   label start, label size, bool onPatch) {
    if (const io::Entry* e = spec.findEntry("libs")) e->markUsed();
    const bool isU = type == "atmosphericBoundaryLayerVelocity";
    const bool isK = type == "atmosphericBoundaryLayerTurbulentKineticEnergy";
    const bool isEps = type == "atmosphericBoundaryLayerTurbulentEpsilon";
    const bool isZ0 = type == "atmosphericBoundaryLayerZ0";  // the nut wall function's z0
    const bool isZGround = type == "atmosphericBoundaryLayerZGround";
    if (!isU && !isK && !isEps && !isZ0 && !isZGround)
        io::refuse("fieldFunction", path + ": field function " + type + " is not supported");
    if (nComp != (isU ? 3 : 1)) io::refuse("fieldFunction", path + ": " + type + " on a field of the wrong type");
    io::ParseOptions popts;
    popts.caseDir = caseDir;
    fs::path file = fs::path(caseDir) / "constant" / region / "atmosphericBoundaryLayerProperties";
    // (a processor directory reads the case's constant, which decomposePar
    // does not copy)
    if (!fs::exists(file) && fs::path(caseDir).lexically_normal().filename().string().rfind("processor", 0) == 0)
        file = fs::path(caseDir).lexically_normal().parent_path() / "constant" / region /
               "atmosphericBoundaryLayerProperties";
    if (!fs::exists(file)) io::refuse("fieldFunction", path + ": " + type + " needs " + file.string());
    const io::Dictionary d = io::readDictionary(file.string(), popts);
    const std::string where = file.string();
    const auto unit = [&](const char* key) {
        const std::vector<double> v = d.get<std::vector<double>>(key);
        if (v.size() != 3) throw std::runtime_error(where + ": " + key + " must be a vector");
        const double m = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
        if (m < 1e-15) throw std::runtime_error(where + ": magnitude of " + key + " must be greater than zero");
        return std::array<double, 3>{v[0] / m, v[1] / m, v[2] / m};
    };
    const std::array<double, 3> flowDir = unit("flowDir"), zDir = unit("zDir");
    const double kappa = d.getOrDefault<double>("kappa", 0.41);
    const double Cmu = d.getOrDefault<double>("Cmu", 0.09);
    const double Uref = d.get<double>("Uref");
    const double Zref = d.get<double>("Zref");
    const double z0 = ablConstant(d, "z0", where);
    const double zGround = ablConstant(d, "zGround", where);
    const bool offset = d.found("Ulower");
    const double Ulower = d.getOrDefault<double>("Ulower", 0);
    const double kLower = d.getOrDefault<double>("kLower", 0);
    const double epsilonLower = d.getOrDefault<double>("epsilonLower", 0);
    const double Ustar = kappa * Uref / std::log((Zref + z0) / z0);
    const MeshGeometry geo = computeGeometry(mesh);
    const auto n = static_cast<std::size_t>(size);
    std::vector<double> v(n * static_cast<std::size_t>(nComp));
    for (std::size_t i = 0; i < n; ++i) {
        const Vec3 x = onPatch ? geo.faceCentres[static_cast<std::size_t>(start) + i] : geo.cellCentres[i];
        const double z = zDir[0] * x.x + zDir[1] * x.y + zDir[2] * x.z;
        const double zmg = z - zGround;
        if (isU) {
            // flowDir*Un (+ flowDir*Ulower), as OpenFOAM 14 forms it.
            const double Un = (Ustar / kappa) * std::log(std::max(z - zGround + z0, z0) / z0);
            for (std::size_t k = 0; k < 3; ++k)
                v[3 * i + k] = offset ? flowDir[k] * Un + flowDir[k] * Ulower : flowDir[k] * Un;
        } else if (isK) {
            const double kv = Ustar * Ustar / std::sqrt(Cmu);
            v[i] = offset ? (zmg >= 0 ? kv : kLower) : kv;
        } else if (isEps) {
            const double ev = Ustar * Ustar * Ustar / (kappa * (zmg + z0));
            v[i] = offset ? (zmg >= 0 ? ev : epsilonLower) : ev;
        } else {
            v[i] = isZ0 ? z0 : zGround;
        }
    }
    return v;
}
}  // namespace

void registerZonalInternalField() {
    io::setInternalFieldFunction([](const std::string& path, const io::Dictionary& spec, int nComp,
                                    const std::string& patch, std::vector<double>& values) {
        // <case>/<time>/<field> or <case>/<time>/<region>/<field>.
        const fs::path file(path);
        fs::path caseDir = file.parent_path().parent_path();
        std::string region;
        std::error_code ec;
        if (!fs::is_directory(caseDir / "constant", ec)) {
            region = file.parent_path().filename().string();
            caseDir = caseDir.parent_path();
        }
        // (OpenFOAM 14's wave field functions: the waves at the file's time.)
        const std::string type = spec.getOrDefault<std::string>("type", "zonal");
        // The atmospheric boundary layer as a patch value (the inlet's
        // condition), and its z0/zGround (the rough-wall nut condition).
        if (type.rfind("atmosphericBoundaryLayer", 0) == 0 &&
            (!patch.empty() || type == "atmosphericBoundaryLayerZ0" || type == "atmosphericBoundaryLayerZGround")) {
            const PolyMesh mesh = io::readPolyMesh((caseDir / "constant" / region / "polyMesh").string());
            label start = 0, size = mesh.nCells;
            if (!patch.empty()) {
                const auto it = std::find_if(mesh.patches.begin(), mesh.patches.end(),
                                             [&](const Patch& p) { return p.name == patch; });
                if (it == mesh.patches.end()) throw std::runtime_error(path + ": no patch " + patch + " in the mesh");
                start = it->start;
                size = it->size;
            }
            values = atmosphericBoundaryLayerValues(caseDir.string(), region, path, spec, type, nComp, mesh, start,
                                                    size, !patch.empty());
            return;
        }
        if (type == "atmosphericBoundaryLayerVelocity" || type == "atmosphericBoundaryLayerTurbulentKineticEnergy" ||
            type == "atmosphericBoundaryLayerTurbulentEpsilon" || type == "atmosphericBoundaryLayerWallCoeffs") {
            // OpenFOAM 14's atmospheric boundary layer field functions: the
            // log-law profiles of constant/atmosphericBoundaryLayerProperties
            // at the cell centres (Richards and Hoxey's neutral layer).
            // (atmosphericBoundaryLayerWallCoeffs is Vela's own: z0, Cmu and
            // kappa on a patch's faces, for nutAtmosphericBoundaryLayerWallFunction.)
            const bool coeffs = type == "atmosphericBoundaryLayerWallCoeffs";
            const bool vel = type == "atmosphericBoundaryLayerVelocity" || coeffs;
            if (coeffs && patch.empty()) throw std::runtime_error(path + ": " + type + " is for patch faces only");
            if (nComp != (vel ? 3 : 1))
                throw std::runtime_error(path + ": " + type + " needs a " + (vel ? "vector" : "scalar") + " field");
            fs::path propsFile = caseDir / "constant" / region / "atmosphericBoundaryLayerProperties";
            // A processor case reads the case's own constant directory, as
            // OpenFOAM does for every file but the mesh.
            if (!fs::exists(propsFile) && caseDir.filename().string().rfind("processor", 0) == 0)
                propsFile = caseDir.parent_path() / "constant" / region / "atmosphericBoundaryLayerProperties";
            const io::Dictionary props = io::readDictionary(propsFile.string());
            auto vec = [&](const char* k) {
                const std::vector<double> v = props.get<std::vector<double>>(k);
                if (v.size() != 3) throw std::runtime_error(propsFile.string() + ": " + k + " must be a vector");
                const double m = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
                if (m < 1e-15) throw std::runtime_error(propsFile.string() + ": " + k + " must not be zero");
                return std::array<double, 3>{v[0] / m, v[1] / m, v[2] / m};
            };
            // A Function2 of the flow-direction and cross coordinates; only
            // constant values are supported.
            auto constant2 = [&](const char* k) {
                using T = io::Token::Type;
                const io::TokenList& toks = props.lookupStream(k);
                auto num = [](const io::Token& t) { return t.type == T::Label ? double(t.labelValue) : t.scalarValue; };
                auto isNum = [](const io::Token& t) { return t.type == T::Label || t.type == T::Scalar; };
                if (toks.size() == 1 && isNum(toks[0])) return num(toks[0]);
                if (toks.size() == 2 && toks[0].type == T::Word && toks[0].text == "constant" && isNum(toks[1]))
                    return num(toks[1]);
                io::refuse("fieldFunction",
                           propsFile.string() + ": " + k + " other than a constant value is not supported yet");
                return 0.0;
            };
            const auto n = vec("flowDir"), zd = vec("zDir");
            const double kappa = props.getOrDefault<double>("kappa", 0.41);
            const double Cmu = props.getOrDefault<double>("Cmu", 0.09);
            const double Uref = props.get<double>("Uref"), Zref = props.get<double>("Zref");
            const double z0 = constant2("z0"), zGround = constant2("zGround");
            const bool offset = props.found("Ulower");
            const double Ulower = props.getOrDefault<double>("Ulower", 0.0);
            const double kLower = props.getOrDefault<double>("kLower", 0.0);
            const double epsLower = props.getOrDefault<double>("epsilonLower", 0.0);
            const double Ustar = kappa * Uref / std::log((Zref + z0) / z0);
            // (cell centres, or the patch's face centres for a patch value)
            const PolyMesh mesh = io::readPolyMesh((caseDir / "constant" / region / "polyMesh").string());
            std::vector<Vec3> centres;
            if (patch.empty()) {
                centres = computePolyGeometry(mesh).cellCentres;
            } else {
                const auto it = std::find_if(mesh.patches.begin(), mesh.patches.end(),
                                             [&](const Patch& p) { return p.name == patch; });
                // (a boundaryField entry for a patch the mesh lacks: OpenFOAM
                // ignores it, so no values)
                if (it == mesh.patches.end()) {
                    values.clear();
                    return;
                }
                for (label f = it->start; f < it->start + it->size; ++f) {
                    Vec3 fc, fa;
                    faceCentreAndArea(mesh, f, fc, fa);
                    centres.push_back(fc);
                }
            }
            values.clear();
            for (const auto& x : centres) {
                double c[3];
                for (int k = 0; k < 3; ++k) c[k] = double(FieldTraits<Vec3>::cmpt(x, k));
                const double z = zd[0] * c[0] + zd[1] * c[1] + zd[2] * c[2];
                const double zmg = z - zGround;
                if (coeffs) {
                    values.push_back(z0);
                    values.push_back(Cmu);
                    values.push_back(kappa);
                } else if (vel) {
                    const double Un = Ustar / kappa * std::log(std::max(zmg + z0, z0) / z0) + (offset ? Ulower : 0.0);
                    for (int k = 0; k < 3; ++k) values.push_back(n[k] * Un);
                } else if (type == "atmosphericBoundaryLayerTurbulentKineticEnergy") {
                    const double k = Ustar * Ustar / std::sqrt(Cmu);
                    values.push_back(offset && zmg < 0 ? kLower : k);
                } else {
                    const double e = Ustar * Ustar * Ustar / (kappa * (zmg + z0));
                    values.push_back(offset && zmg < 0 ? epsLower : e);
                }
            }
            return;
        }
        if (type == "coded") {
            // OpenFOAM 14's coded field function: `evaluate` sets `field` from
            // the cell centres (or the patch's face centres) C and the time t.
            if (nComp != 1 && nComp != 3)
                throw std::runtime_error(path +
                                         ": a coded field function is supported for scalar and vector "
                                         "fields only");
            const PolyMesh mesh = io::readPolyMesh((caseDir / "constant" / region / "polyMesh").string());
            std::vector<double> C;
            if (patch.empty()) {
                const MeshGeometry g = computePolyGeometry(mesh);
                for (const auto& x : g.cellCentres)
                    for (int k = 0; k < 3; ++k) C.push_back(double(FieldTraits<Vec3>::cmpt(x, k)));
            } else {
                const auto it = std::find_if(mesh.patches.begin(), mesh.patches.end(),
                                             [&](const Patch& p) { return p.name == patch; });
                if (it == mesh.patches.end()) throw std::runtime_error(path + ": no patch " + patch + " in the mesh");
                for (label f = it->start; f < it->start + it->size; ++f) {
                    Vec3 fc, fa;
                    faceCentreAndArea(mesh, f, fc, fa);
                    for (int k = 0; k < 3; ++k) C.push_back(double(FieldTraits<Vec3>::cmpt(fc, k)));
                }
            }
            fv::coded::Source src;
            src.kind = fv::coded::Source::Kind::fieldFunction;
            const std::string fieldName = file.filename().string();
            if (!spec.readIfPresent("name", src.name))
                src.name = fieldName + "_" + (patch.empty() ? "internalField" : patch);
            src.fieldType = nComp == 1 ? "scalar" : "vector";
            src.code = fv::coded::codeEntry(spec, "evaluate");
            src.codeInclude = fv::coded::codeEntry(spec, "codeInclude");
            src.localCode = fv::coded::codeEntry(spec, "localCode");
            if (src.code.empty()) throw std::runtime_error(path + ": a coded field function needs `evaluate`");
            if (spec.found("update"))
                io::notices().ignored(spec, "update",
                                      "the field is set once from `evaluate`; VelaCFD does not update it in time");
            io::notices().ignored(spec, "codeOptions",
                                  "VelaCFD compiles the code against its own interface header; compiler options for "
                                  "OpenFOAM libraries do not apply");
            io::notices().ignored(spec, "codeLibs", "VelaCFD does not link OpenFOAM libraries into coded code");
            src.where = path + (patch.empty() ? std::string("/internalField") : "/boundaryField/" + patch + "/value");
            src.caseDir = caseDir.string();
            const fv::coded::EntryFunction entry = fv::coded::load(src, std::cout);
            const long n = static_cast<long>(C.size() / 3);
            values.assign(static_cast<std::size_t>(n * nComp), 0.0);
            VelaCodedContext c{};
            c.kind = VELA_CODED_PATCH_FUNCTION1;
            c.nComponents = nComp;
            c.nFaces = n;
            c.Cf = C.data();
            c.value = values.data();
            c.patchIndex = -1;
            c.patchName = patch.c_str();
            c.fieldName = fieldName.c_str();
            const std::string timeName = file.parent_path().filename().string() == region && !region.empty()
                                             ? file.parent_path().parent_path().filename().string()
                                             : file.parent_path().filename().string();
            double t = 0;
            try {
                t = std::stod(timeName);
            } catch (const std::exception&) {
            }
            fv::coded::run(entry, c, src.where, t, 0, 0, 0, timeName);
            return;
        }
        if (type == "surfaces") {
            const PolyMesh mesh = io::readPolyMesh((caseDir / "constant" / region / "polyMesh").string());
            const auto nc = static_cast<std::size_t>(nComp);
            auto readValue = [&](const io::Dictionary& d, const std::string& key) {
                io::TokenStream ts(d.lookupStream(key), d.sourceName() + ": " + d.path() + "/" + key);
                std::vector<double> v;
                io::readValueTuple(ts, nComp, v);
                ts.expectEnd();
                return v;
            };
            label start = 0, size = mesh.nCells;
            if (!patch.empty()) {
                const auto it = std::find_if(mesh.patches.begin(), mesh.patches.end(),
                                             [&](const Patch& p) { return p.name == patch; });
                if (it == mesh.patches.end()) throw std::runtime_error(path + ": no patch " + patch + " in the mesh");
                start = it->start;
                size = it->size;
            }
            const std::vector<double> def = readValue(spec, "defaultValue");
            values.resize(static_cast<std::size_t>(size) * nc);
            for (std::size_t i = 0; i < values.size(); ++i) values[i] = def[i % nc];
            for (const io::Entry* e : spec.subDict("surfaces").entries()) {
                if (!e->isDict()) continue;
                const InsideShape shape = readInsideShape(e->dict());
                const std::vector<double> v = readValue(e->dict(), "value");
                std::vector<double> frac;
                if (patch.empty()) {
                    frac = cellInsideFractions(mesh, pointDistances(shape, mesh, nullptr));
                } else {
                    std::vector<label> pts;
                    for (label f = start; f < start + size; ++f)
                        for (label i = 0; i < mesh.faceSize(f); ++i) pts.push_back(mesh.face(f)[i]);
                    const std::vector<double> dist = pointDistances(shape, mesh, &pts);
                    for (label f = start; f < start + size; ++f) {
                        std::vector<D3a> all;
                        for (label i = 0; i < mesh.faceSize(f); ++i)
                            all.push_back(d3(mesh.points[static_cast<std::size_t>(mesh.face(f)[i])]));
                        // (OpenFOAM 14: the cut area over the face's area.)
                        Vec3 fc, fa;
                        faceCentreAndArea(mesh, f, fc, fa);
                        D3a cut{0, 0, 0};
                        for (const ClippedFace& cl : clipFace(mesh, f, dist))
                            cut = add3(cut, fanArea(cl.pts, meanPoint(all)));
                        int nIn = 0;
                        for (label i = 0; i < mesh.faceSize(f); ++i)
                            nIn += dist[static_cast<std::size_t>(mesh.face(f)[i])] < 0;
                        const double whole = std::max(mag3(d3(fa)), kRootVSmall);
                        frac.push_back(nIn == mesh.faceSize(f) ? mag3(d3(fa)) / whole
                                       : nIn == 0              ? 0
                                                               : mag3(cut) / whole);
                    }
                }
                for (std::size_t i = 0; i < frac.size(); ++i)
                    for (std::size_t k = 0; k < nc; ++k) {
                        double& x = values[i * nc + k];
                        x += frac[i] * (v[k] - x);
                    }
            }
            return;
        }
        if (type != "zonal") {
            if (!patch.empty()) io::refuse("fieldFunction", path + ": a " + type + " patch value function");
            double t = 0;
            try {
                t = std::stod(file.parent_path().filename().string() == region && !region.empty()
                                  ? file.parent_path().parent_path().filename().string()
                                  : file.parent_path().filename().string());
            } catch (const std::exception&) {
                io::refuse("fieldFunction", path + ": a " + type + " field outside a time directory");
            }
            const std::string liquid = spec.found("liquid") ? spec.lookupStream("liquid").front().text : "";
            if (!evaluateWaveFieldFunction(caseDir.string(), region, t, type, liquid, nComp, values))
                io::refuse("fieldFunction", path + ": internalField of type '" + type + "'");
            return;
        }
        const fs::path meshDir = caseDir / "constant" / region / "polyMesh";
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(meshDir.string(), &extras);
        const auto nc = static_cast<std::size_t>(nComp);
        const auto readValue = [&](const io::Dictionary& d, const std::string& key) {
            io::TokenStream ts(d.lookupStream(key), d.sourceName() + ": " + d.path() + "/" + key);
            // OpenFOAM 14 writes the value back with its dimensions
            // (`defaultValue [] 0;`): skip them.
            if (!ts.eof() && ts.peek().type == io::Token::Type::Punctuation && ts.peek().punct == '[') {
                while (!ts.eof() && !(ts.peek().type == io::Token::Type::Punctuation && ts.peek().punct == ']'))
                    ts.next();
                if (!ts.eof()) ts.next();
            }
            std::vector<double> v;
            io::readValueTuple(ts, nComp, v);
            ts.expectEnd();
            return v;
        };
        // The internal field (cells), or a patch's faces.
        label start = 0, size = mesh.nCells;
        if (!patch.empty()) {
            const auto it =
                std::find_if(mesh.patches.begin(), mesh.patches.end(), [&](const Patch& p) { return p.name == patch; });
            if (it == mesh.patches.end()) throw std::runtime_error(path + ": no patch " + patch + " in the mesh");
            start = it->start;
            size = it->size;
        }
        const std::string ftype = spec.found("type") ? spec.get<std::string>("type") : "";
        if (ftype == "waveAlpha" || ftype == "waveVelocity") {
            // OpenFOAM 14's wave field functions: setWaves' cell values
            // (levelSetFraction / levelSetAverage of constant/waveProperties)
            // at the field's time.
            if (!patch.empty()) throw std::logic_error("wave field functions set internal fields only");
            namespace w13 = vela::fv::waves13;
            if (spec.found("libs")) spec.lookupStream("libs");
            const bool liquid = ftype == "waveAlpha" ? spec.getOrDefault<bool>("liquid", true) : true;
            io::ParseOptions popts;
            popts.caseDir = caseDir.string();
            const io::Dictionary gDict = io::readDictionary((caseDir / "constant" / "g").string(), popts);
            const std::vector<double> gv = gDict.get<std::vector<double>>("value");
            if (gv.size() != 3) throw std::runtime_error((caseDir / "constant" / "g").string() + ": expected a vector");
            const io::Dictionary props =
                io::readDictionary((caseDir / "constant" / region / "waveProperties").string(), popts);
            std::ostringstream log;
            const w13::WaveSuperposition waves(props, w13::P3{gv[0], gv[1], gv[2]}, log, 6);
            const double t = std::stod(file.parent_path().parent_path() == caseDir
                                           ? file.parent_path().filename().string()
                                           : file.parent_path().parent_path().filename().string());
            const MeshGeometry geo = computeGeometry(mesh);
            const w13::WaveMesh wm(mesh, geo);
            std::vector<w13::P3> cc;
            cc.reserve(static_cast<std::size_t>(mesh.nCells));
            for (label c = 0; c < mesh.nCells; ++c)
                cc.push_back(w13::toP(geo.cellCentres[static_cast<std::size_t>(c)]));
            const std::vector<double> h = waves.height(t, cc), hp = waves.height(t, wm.points);
            values.clear();
            if (ftype == "waveAlpha") {
                if (nComp != 1) throw std::runtime_error(path + ": waveAlpha sets a scalar field");
                values = w13::cellFraction(wm, h, hp, !liquid);
            } else {
                if (nComp != 3) throw std::runtime_error(path + ": waveVelocity sets a vector field");
                const std::vector<w13::P3> U = w13::cellAverage(wm, h, hp, waves.UGas(t, cc), waves.UGas(t, wm.points),
                                                                waves.ULiquid(t, cc), waves.ULiquid(t, wm.points));
                for (const w13::P3& u : U) values.insert(values.end(), {u.x, u.y, u.z});
            }
            return;
        }
        const std::vector<double> def = readValue(spec, "defaultValue");
        values.resize(static_cast<std::size_t>(size) * nc);
        for (std::size_t i = 0; i < values.size(); ++i) values[i] = def[i % nc];
        if (const io::Dictionary* zones = spec.findDict("zones")) {
            for (const io::Entry* e : zones->entries()) {
                if (!e->isDict()) continue;
                const io::Dictionary& zd = e->dict();
                // Zonal: the generator's own zoneType if it has one, else
                // cells (faces for a patch field).
                const GeneratedZone g = generateZone(mesh, extras, e->keyword(), zd, caseDir.string(),
                                                     zd.found("zoneType") ? nullptr
                                                     : patch.empty()      ? "cell"
                                                                          : "face");
                const std::vector<double> v = readValue(zd, "value");
                const auto set = [&](label i) {
                    for (std::size_t k = 0; k < nc; ++k) values[static_cast<std::size_t>(i) * nc + k] = v[k];
                };
                if (patch.empty() && g.hasCells)
                    for (const label c : g.cells) set(c);
                if (!patch.empty() && g.hasFaces)
                    for (const label f : g.faces)
                        if (f >= start && f < start + size) set(f - start);
            }
        }
    });
}

GeneratedZone generateZone(const PolyMesh& mesh, io::MeshExtras& extras, const std::string& name,
                           const io::Dictionary& dict, const std::string& caseDir, const char* defaultZoneType,
                           const std::string& defaultsName) {
    if (!defaultsName.empty()) {
        // zoneGenerator's constructor: name, then moveUpdate.
        if (!dict.found("name")) std::cout << "Default: name " << name << " in \"" << defaultsName << "\"\n";
        if (!dict.found("moveUpdate")) std::cout << "Default: moveUpdate false in \"" << defaultsName << "\"\n";
    }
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
    for (auto& cf : c.cellFaces) std::sort(cf.begin(), cf.end());
    io::Dictionary d(dict);
    if (defaultZoneType) d.setText("zoneType", defaultZoneType);
    GeneratedZone g;
    g.type = d.found("type") ? d.get<std::string>("type") : "lookup";
    const ZoneSet zs = generate(name, d, g.type, c);
    if (zs.cells) {
        g.hasCells = true;
        g.cells = *zs.cells;
    }
    if (zs.faces) {
        g.hasFaces = true;
        g.faces = *zs.faces;
    }
    return g;
}

std::vector<std::pair<label, bool>> surfaceLineSelection(const PolyMesh& mesh, const MeshGeometry& geo,
                                                         const io::Dictionary& dict, const std::string& caseDir) {
    if (hasCoupled(mesh))
        io::refuse("createBaffles", dict.path() + ": surface selections on a mesh with coupled patches");
    Ctx c;
    c.mesh = &mesh;
    c.geo = &geo;
    c.caseDir = caseDir;
    const Surface s = readSurface(dict, c);
    std::vector<std::pair<label, bool>> sel;
    for (label f = 0; f < mesh.nInternalFaces(); ++f) {
        const Vec3 a = geo.cellCentres[static_cast<std::size_t>(mesh.owner[f])];
        const Vec3 b = geo.cellCentres[static_cast<std::size_t>(mesh.neighbour[f])];
        const auto hit = findLine(s, a, b);
        if (hit) sel.emplace_back(f, dot(*hit, b - a) < 0);
    }
    return sel;
}

std::vector<label> generateFaceZone(const PolyMesh& mesh, io::MeshExtras& extras, const io::Dictionary& dict,
                                    const std::string& caseDir, std::string& type) {
    GeneratedZone g = generateZone(mesh, extras, "zone", dict, caseDir, "face");
    if (!g.hasFaces) throw std::runtime_error(dict.path() + ": the zone generator made no face zone");
    type = g.type;
    return g.faces;
}

io::Zone generateFaceZone(const PolyMesh& mesh, const io::MeshExtras& extras, const io::Dictionary& dict,
                          const std::string& name, const std::string& caseDir) {
    // generatedZoneSet::read with a zone type: zoneType added to the copy;
    // the zone keeps its flips and orientation.
    const MeshGeometry geo = computeGeometry(mesh);
    io::MeshExtras ex = extras;
    Ctx c;
    c.mesh = &mesh;
    c.geo = &geo;
    c.extras = &ex;
    c.caseDir = caseDir;
    c.cellFaces.resize(static_cast<std::size_t>(mesh.nCells));
    for (label f = 0; f < mesh.nFaces(); ++f) {
        c.cellFaces[static_cast<std::size_t>(mesh.owner[f])].push_back(f);
        if (f < mesh.nInternalFaces()) c.cellFaces[static_cast<std::size_t>(mesh.neighbour[f])].push_back(f);
    }
    for (auto& cf : c.cellFaces) std::sort(cf.begin(), cf.end());
    io::Dictionary d = dict;
    if (!d.found("zoneType")) d.setText("zoneType", "face");
    const std::string zoneName = d.getOrDefault<std::string>("name", name);
    const ZoneSet zs = generate(name, d, d.get<std::string>("type"), c);
    if (!zs.faces) throw std::runtime_error(dict.path() + ": not a face zone");
    return io::Zone{zoneName, "faceZone", *zs.faces, zs.flip, zs.oriented};
}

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
        } else if (e->stream().empty() && key == "print") {
            // OpenFOAM 14's print generator (`print;`): the zones made so far,
            // in the log only.
            std::map<std::string, std::array<long, 3>> sizes;  // points, faces, cells
            for (const io::Zone& z : extras.pointZones) sizes[z.name][0] = long(z.labels.size());
            for (const io::Zone& z : extras.faceZones) sizes[z.name][1] = long(z.labels.size());
            for (const io::Zone& z : extras.cellZones) sizes[z.name][2] = long(z.labels.size());
            for (const auto& [name, n] : sizes) {
                std::string what;
                if (n[0]) what += " " + std::to_string(n[0]) + " points";
                if (n[1]) what += (what.empty() ? "" : " and") + std::string(" ") + std::to_string(n[1]) + " faces";
                if (n[2]) what += (what.empty() ? "" : " and") + std::string(" ") + std::to_string(n[2]) + " cells";
                std::cout << "Zone '" << name << "' has" << (what.empty() ? std::string(" 0 cells") : what) << "\n";
            }
            std::cout << "\n";
            continue;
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
    std::string caseDir = ".", dictPath, region;
    bool clear = false, parallelRun = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-dict" && i + 1 < argv.size()) {
                dictPath = argv[++i];
            } else if (s == "-region" && i + 1 < argv.size()) {
                region = argv[++i];
            } else if (s == "-clear") {
                clear = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela createZones [-case <dir>] [-region <name>] [-dict <file>] [-clear]\n"
                             "Generate cell, face and point zones from system/createZonesDict, as OpenFOAM 13's\n"
                             "createZones does.\n";
                return 0;
            } else if (s == "-parallel") {
                parallelRun = true;
            } else if (s == "-mesh" || s == "-fvMesh" || s == "-zonesGenerator") {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                throw std::runtime_error("unknown option " + s + " (vela createZones -help)");
            }
        }
        // systemDict: -dict as given (a directory gets the name appended;
        // a bare name is looked up in system/[<region>/]), else
        // system/[<region>/]createZonesDict.
        std::string shownDict = "createZonesDict";
        if (!dictPath.empty()) {
            fs::path dp(dictPath);
            if (fs::is_directory(dp.is_absolute() ? dp : fs::path(caseDir) / dp)) dp /= "createZonesDict";
            shownDict = dp.string();
        }
        {
            const fs::path shown(shownDict);
            if (!dictPath.empty() && shown.has_parent_path())
                dictPath = (shown.is_absolute() ? shown : fs::path(caseDir) / shown).string();
            else
                dictPath = (fs::path(caseDir) / "system" / region / shown).string();
        }
        // -parallel: each processor's zones from its own cells, faces and
        // points, as OpenFOAM's createZones -parallel makes them. That is
        // the decomposition of the serial zones for the generators that
        // look at one element at a time; those that walk or count across
        // the mesh (orient, flip, plane regions, face from cells,
        // containsPoints, surface orientation, ...) are refused.
        if (parallelRun) {
            static const std::set<std::string> local = {
                "box",       "sphere", "cylinder",     "annulus",       "hemisphere",     "truncatedCone",
                "patch",     "patchCells", "nearPatchCells", "normal",  "point",          "cell",
                "union",     "intersection", "difference", "invert",    "remove",         "clear",
                "write",     "set",    "insideSurface", "points",       "cellZone",       "faceZone", "pointZone",
                "triSurface", "triSurfaceMesh"};
            std::function<void(const io::Dictionary&)> scan = [&](const io::Dictionary& d) {
                for (const io::Entry* e : d.entries()) {
                    if (!e->isDict()) continue;
                    const io::Dictionary& g = e->dict();
                    if (const io::Entry* t = g.findEntry("type"); t && !t->isDict()) {
                        const std::string type = g.get<std::string>("type");
                        if (!local.count(type))
                            io::refuse(kTool, "-parallel with zone generator " + e->keyword() + " of type " + type);
                    }
                    scan(g);
                }
            };
            scan(io::readDictionary(dictPath));
            std::vector<std::string> args = argv;
            return runPerProcessor(kTool, args, runCreateZones);
        }
        // OpenFOAM 13 runs without a system/controlDict (tutorials that keep
        // a controlDict.orig): default write options then.
        std::string timeName = "constant";
        io::WriteOptions wo;
        std::cout << "Create time\n\n";
        if (fs::exists(fs::path(caseDir) / "system" / "controlDict")) printTimeDefaults(caseDir);
        if (fs::exists(fs::path(caseDir) / "system" / "controlDict")) {
            const io::ControlDict control = io::readControlDict(caseDir);
            if (!io::listTimes(caseDir).empty()) {
                timeName = io::startTimeDir(caseDir, control).name;
            } else {
                // No time directory: the start time (constant/ counts as
                // time 0 for firstTime and latestTime).
                std::ostringstream o;
                o << (control.startFrom == "startTime" ? control.startTime : 0.0);
                timeName = o.str();
            }
            wo = control.writeOptions();
        } else if (!io::listTimes(caseDir).empty()) {
            timeName = io::listTimes(caseDir).front().name;
        }
        std::cout << "Create mesh " << (region.empty() ? std::string() : region + " ") << "for time = " << timeName
                  << "\n\n";
        const std::string pmDir = io::polyMeshDir(caseDir, region);
        const std::string location = (fs::path("constant") / region / "polyMesh").string();
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(pmDir, &extras);
        if (clear) {
            extras.cellZones.clear();
            extras.faceZones.clear();
            extras.pointZones.clear();
        }
        std::cout << "Reading \"" << shownDict << "\"\n\n";
        applyZoneGenerators(mesh, extras, io::readDictionary(dictPath), caseDir, dictPath);
        const fs::path pm(pmDir);
        if (!extras.pointZones.empty())
            io::writeZones(extras.pointZones, (pm / "pointZones").string(), "pointZoneList", "pointLabels", wo,
                           location, true);
        if (!extras.cellZones.empty())
            io::writeZones(extras.cellZones, (pm / "cellZones").string(), "cellZoneList", "cellLabels", wo, location,
                           true);
        if (!extras.faceZones.empty())
            io::writeZones(extras.faceZones, (pm / "faceZones").string(), "faceZoneList", "faceLabels", wo, location,
                           true);
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela createZones):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
