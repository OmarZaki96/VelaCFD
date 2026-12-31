// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela extrudeToRegionMesh`: OpenFOAM v1912's extrudeToRegionMesh
// (system/extrudeToRegionMeshDict) for faceZones, matched black-box:
//  - the zone faces (zone by zone, in zone order; flipped members reversed)
//    form a patch: local points by first use, edges numbered as OpenFOAM's
//    PrimitivePatch numbers them (per face, its new shared edges by lowest
//    neighbouring face, then all open edges face by face);
//  - each zone face becomes nLayers cells (cell = face*nLayers + layer).
//    Points: the patch points, then for every point region its layers. A
//    point region is a face corner, joined with the corners of the same
//    point across edges between two faces of one zone (oneD: no joins,
//    nonManifold yes: joins across every two-face edge); its direction is
//    the normalised sum of the unit normals of its faces;
//  - faces are added bottom (reversed, to the bottom patch), then the layer
//    faces face by face, then the side faces edge by edge (and the further
//    faces of edges with several patches), then numbered as polyTopoChange
//    numbers them: internal faces in upper-triangular order, boundary faces
//    patch by patch in the order they were added;
//  - the region's patches: the mesh's patches, the coupling patches
//    (<mesh>_to_<region>_<zone>[_top|_bottom] mappedWall, or <zone>_top),
//    <zone>_side or oneDEmptyPatch, inter-zone
//    nonuniformTransformCyclic pairs; empty ones dropped. A side face goes
//    to the patch of the first (lowest) boundary face on its mesh edge that
//    is not extruded, else to the zone's side patch;
//  - mappedWall offsets: patch face centre (face::centre) minus the region
//    face centre (primitiveMesh); the main mesh gets the negated lists;
//  - adaptMesh: zone faces move to the bottom coupling patch (flipped
//    internal faces reversed, owned by their neighbour); for internal zones
//    a copy of each face is added to the top patch. Faces are renumbered as
//    above (modified faces keep their place in their new patch, added faces
//    come last), zones sorted, empty patches dropped.
// Mesh fields are not touched (as in OpenFOAM).
#include "vela/utilities/extrude_to_region_mesh.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

#include "field_files.hpp"
#include "vela/io/case.hpp"
#include "vela/io/lexer.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/utilities/patch_entries.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "extrudeToRegionMesh";

using P3 = std::array<double, 3>;
P3 add(const P3& a, const P3& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
P3 sub(const P3& a, const P3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
P3 scale(double s, const P3& a) { return {s * a[0], s * a[1], s * a[2]}; }
P3 divide(const P3& a, double s) { return {a[0] / s, a[1] / s, a[2] / s}; }
P3 cross(const P3& a, const P3& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
double mag(const P3& a) { return std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]); }

using Face = std::vector<label>;

Face reverseFace(const Face& f) {
    Face r(f.size());
    if (f.empty()) return r;
    r[0] = f[0];
    for (std::size_t i = 1; i < f.size(); ++i) r[i] = f[f.size() - i];
    return r;
}

// face::areaNormal: a triangle directly, else triangles about the point
// average (centre last).
P3 areaNormal(const Face& f, const std::vector<P3>& p) {
    const std::size_t n = f.size();
    auto P = [&](std::size_t i) -> const P3& { return p[static_cast<std::size_t>(f[i])]; };
    if (n == 3) return scale(0.5, cross(sub(P(1), P(0)), sub(P(2), P(0))));
    P3 c{0, 0, 0};
    for (std::size_t i = 0; i < n; ++i) c = add(c, P(i));
    c = divide(c, static_cast<double>(n));
    P3 s{0, 0, 0};
    for (std::size_t i = 0; i < n; ++i) {
        const P3& a = P(i);
        const P3& b = P(i + 1 < n ? i + 1 : 0);
        s = add(s, scale(0.5, cross(sub(b, a), sub(c, a))));
    }
    return s;
}

P3 unitNormal(const Face& f, const std::vector<P3>& p) {
    const P3 n = areaNormal(f, p);
    const double s = mag(n);
    return s < 1e-150 ? P3{0, 0, 0} : divide(n, s);
}

// face::centre (used for the extruded patch's faces).
P3 faceCentrePatch(const Face& f, const std::vector<P3>& p) {
    const std::size_t n = f.size();
    auto P = [&](std::size_t i) -> const P3& { return p[static_cast<std::size_t>(f[i])]; };
    if (n == 3) return scale(1.0 / 3.0, add(add(P(0), P(1)), P(2)));
    P3 c{0, 0, 0};
    for (std::size_t i = 0; i < n; ++i) c = add(c, P(i));
    c = divide(c, static_cast<double>(n));
    double sumA = 0;
    P3 sumAc{0, 0, 0};
    for (std::size_t i = 0; i < n; ++i) {
        const P3& a = P(i);
        const P3& b = P(i + 1 < n ? i + 1 : 0);
        const P3 ttc = add(add(a, b), c);
        const double ta = mag(cross(sub(a, c), sub(b, c)));
        sumA += ta;
        sumAc = add(sumAc, scale(ta, ttc));
    }
    if (sumA > 1e-300) return divide(sumAc, 3.0 * sumA);
    return c;
}

// primitiveMesh face centre (used for the region mesh's faces).
P3 faceCentreMesh(const Face& f, const std::vector<P3>& p) {
    const std::size_t n = f.size();
    auto P = [&](std::size_t i) -> const P3& { return p[static_cast<std::size_t>(f[i])]; };
    if (n == 3) return scale(1.0 / 3.0, add(add(P(0), P(1)), P(2)));
    P3 c = P(0);
    for (std::size_t i = 1; i < n; ++i) c = add(c, P(i));
    c = divide(c, static_cast<double>(n));
    double sumA = 0;
    P3 sumAc{0, 0, 0};
    for (std::size_t i = 0; i < n; ++i) {
        const P3& a = P(i);
        const P3& b = P(i + 1 < n ? i + 1 : 0);
        const P3 cc = add(add(a, b), c);
        const double area = mag(cross(sub(b, a), sub(c, a)));
        sumA += area;
        sumAc = add(sumAc, scale(area, cc));
    }
    if (sumA < 1e-150) return c;
    return divide(scale(1.0 / 3.0, sumAc), sumA);
}

struct OutPatch {
    std::string name, type;
    io::Dictionary dict;  // the source entry (cloned patches) or extra entries
    bool cloned = false;
};

// addPatch<PatchType>: an existing patch of that name is reused when it is
// of the type (any type is a polyPatch), else it is an error.
label addPatch(std::vector<OutPatch>& patches, const std::string& name, const std::string& type,
               const io::Dictionary& extra = io::Dictionary()) {
    for (std::size_t i = 0; i < patches.size(); ++i)
        if (patches[i].name == name) {
            if (type == "patch" || patches[i].type == type) return static_cast<label>(i);
            throw std::runtime_error("Already have patch " + name + " but of type " + patches[i].type);
        }
    OutPatch p;
    p.name = name;
    p.type = type;
    p.dict = extra;
    patches.push_back(std::move(p));
    return static_cast<label>(patches.size()) - 1;
}

// A mesh under construction, as polyTopoChange holds it: faces in the
// order added, each with owner, neighbour (-1) and patch (-1 internal).
struct TopoFaces {
    std::vector<Face> faces;
    std::vector<label> own, nei, patch;
    void add(Face f, label o, label n, label p) {
        faces.push_back(std::move(f));
        own.push_back(o);
        nei.push_back(n);
        patch.push_back(p);
    }
};

// polyTopoChange's face numbering: internal faces cell by cell (each
// cell's faces to higher cells, by that cell; the cell's faces are its
// owned then its neighboured faces, in face order), then the boundary
// faces patch by patch in face order. Returns old -> new.
std::vector<label> faceOrder(const TopoFaces& t, label nCells, label nPatches, std::vector<label>& patchStarts,
                             std::vector<label>& patchSizes) {
    const std::size_t nF = t.faces.size();
    std::vector<std::vector<label>> cellFaces(static_cast<std::size_t>(nCells));
    for (std::size_t f = 0; f < nF; ++f) cellFaces[static_cast<std::size_t>(t.own[f])].push_back(static_cast<label>(f));
    for (std::size_t f = 0; f < nF; ++f)
        if (t.nei[f] >= 0) cellFaces[static_cast<std::size_t>(t.nei[f])].push_back(static_cast<label>(f));
    std::vector<label> oldToNew(nF, -1);
    label next = 0;
    for (label c = 0; c < nCells; ++c) {
        const std::vector<label>& cf = cellFaces[static_cast<std::size_t>(c)];
        std::vector<std::pair<label, std::size_t>> nb;
        for (std::size_t i = 0; i < cf.size(); ++i) {
            const std::size_t f = static_cast<std::size_t>(cf[i]);
            if (t.nei[f] < 0) continue;
            const label other = t.nei[f] == c ? t.own[f] : t.nei[f];
            if (c < other) nb.emplace_back(other, i);
        }
        std::stable_sort(nb.begin(), nb.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        for (const auto& [o, i] : nb) oldToNew[static_cast<std::size_t>(cf[i])] = next++;
    }
    patchSizes.assign(static_cast<std::size_t>(nPatches), 0);
    patchStarts.assign(static_cast<std::size_t>(nPatches), 0);
    for (std::size_t f = 0; f < nF; ++f)
        if (t.patch[f] >= 0) ++patchSizes[static_cast<std::size_t>(t.patch[f])];
    label s = next;
    for (std::size_t p = 0; p < patchSizes.size(); ++p) {
        patchStarts[p] = s;
        s += patchSizes[p];
    }
    std::vector<label> work = patchStarts;
    for (std::size_t f = 0; f < nF; ++f)
        if (t.patch[f] >= 0) oldToNew[f] = work[static_cast<std::size_t>(t.patch[f])]++;
    for (std::size_t f = 0; f < nF; ++f)
        if (oldToNew[f] < 0) throw std::runtime_error("internal error: face " + std::to_string(f) + " not numbered");
    return oldToNew;
}

std::vector<P3> readPointsDouble(const fs::path& dir) {
    std::string resolved;
    io::Lexer lx(io::readFileContents((dir / "points").string(), &resolved), resolved);
    io::FileHeader h;
    if (!io::readHeader(lx, h)) lx.error("missing FoamFile header");
    const std::vector<double> xyz = lx.readScalarList(3);
    std::vector<P3> pts(xyz.size() / 3);
    for (std::size_t i = 0; i < pts.size(); ++i) pts[i] = {xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]};
    return pts;
}

void writeLabels(const fs::path& path, const std::string& object, const std::string& location, const std::string& note,
                 const std::vector<label>& v, const io::WriteOptions& opts) {
    std::string s = io::fileHeader("labelList", location, object, opts, note);
    // (v2412 writes a labelIOList: a blank line before the size. Seen in
    // v2212's and v2406's output too; earlier releases not checked.)
    if (!io::foundationDialect() && io::esiSince(2212))
        io::appendLabelIOList(s, v.data(), v.size(), opts);
    else
        io::appendLabelList(s, v.data(), v.size(), opts);
    s += io::fileFooter();
    io::writeFileContents(path.string(), s, opts.compress);
}

// Field<vector>::writeEntry: "uniform (x y z)" when all equal, else
// "nonuniform List<vector> N(...)" (one line up to 10 entries).
std::string vectorFieldText(const std::vector<P3>& v, int precision, bool binary) {
    auto vec = [&](const P3& a) {
        std::string s = "(";
        for (int k = 0; k < 3; ++k) {
            if (k) s += ' ';
            io::appendScalar(s, a[static_cast<std::size_t>(k)], precision);
        }
        return s + ")";
    };
    bool uniform = !v.empty();
    for (const P3& a : v)
        if (a != v[0]) uniform = false;
    if (uniform) return "uniform " + vec(v[0]);
    std::string s = "nonuniform List<vector> ";
    if (binary) {
        // Binary: "\nN\n(<raw doubles>)" (no line break before the ';').
        s += "\n" + std::to_string(v.size()) + "\n";
        if (v.empty()) return s;
        s += "(";
        s.append(reinterpret_cast<const char*>(v.data()), v.size() * sizeof(P3));
        return s + ")";
    }
    if (v.size() <= 10) {
        s += std::to_string(v.size()) + "(";
        for (std::size_t i = 0; i < v.size(); ++i) s += (i ? " " : "") + vec(v[i]);
        return s + ")";
    }
    s += "\n" + std::to_string(v.size()) + "\n(\n";
    for (const P3& a : v) s += vec(a) + "\n";
    return s + ")\n";
}

// Multi-line (or binary) entry values are put in the boundary file after it
// is written, in place of these placeholders (the boundary writer indents
// every line).
std::vector<std::string> gRawValues;
std::string rawPlaceholder(std::string text) {
    gRawValues.push_back(std::move(text));
    return "@@VELA_RAW_" + std::to_string(gRawValues.size() - 1) + "@@";
}

// (`uniformOffset`: OpenFOAM v2412 writes a mappedWall whose offsets agree
// to round-off with their average as that uniform offset.)
io::PatchInfo entryFor(const OutPatch& p, const std::string& sampleRegion, const std::string& sampleMode,
                       const std::vector<P3>* offsets, int precision, bool binary, const P3* uniformOffset = nullptr) {
    if (p.cloned) {
        io::Dictionary d = p.dict;
        d.setText("type", p.type);
        return patchEntry(p.name, d, kTool);
    }
    io::PatchInfo info;
    info.name = p.name;
    info.type = p.type;
    info.dict.setText("type", p.type);
    if (p.type == "mappedWall") {
        info.groups = {"wall"};
        info.dict.setText("inGroups", "1(wall)");
        info.dict.setText("sampleMode", sampleMode);
        info.dict.setText("sampleRegion", sampleRegion);
        info.dict.setText("samplePatch", p.name);
        // (A constructed mappedWall is in the wall group only, v1912 and
        // v2412 alike: only one read from a boundary file adds mappedPatch.)
        info.constructed = true;
        if (uniformOffset) {
            info.dict.setText("offsetMode", "uniform");
            std::string v = "(";
            for (std::size_t k = 0; k < 3; ++k) {
                if (k) v += ' ';
                io::appendScalar(v, (*uniformOffset)[k], precision);
            }
            // (At the write precision: the boundary writer would reformat it.)
            io::TokenList one;
            one.push_back(io::Token::makeWord(rawPlaceholder(v + ")"), 0));
            info.dict.set("offset", std::move(one));
            return info;
        }
        info.dict.setText("offsetMode", "nonuniform");
        io::TokenList one;
        one.push_back(io::Token::makeWord(
            rawPlaceholder(vectorFieldText(offsets ? *offsets : std::vector<P3>(), precision, binary)), 0));
        info.dict.set("offsets", std::move(one));
    } else if (p.type == "empty" || p.type == "wedge") {
        info.groups = {p.type};
        info.dict.setText("inGroups", "1(" + p.type + ")");
    } else if (p.type == "nonuniformTransformCyclic") {
        info.groups = {p.type};
        info.dict.setText("inGroups", "1(" + p.type + ")");
        info.dict.setText("matchTolerance", "0.0001");
        info.dict.setText("transform", "noOrdering");
        info.dict.setText("neighbourPatch", p.dict.get<std::string>("neighbourPatch"));
    }
    return info;
}

bool coupledType(const std::string& t) {
    return t == "cyclic" || t == "cyclicSlip" || t == "nonuniformTransformCyclic" || t == "cyclicAMI" ||
           t == "cyclicACMI" || t == "cyclicPeriodicAMI" || t == "processor" || t == "processorCyclic";
}

struct OutMesh {
    std::vector<P3> pts;
    std::vector<Face> faces;
    std::vector<label> own, nei;
    label nCells = 0;
    std::vector<label> patchStart, patchSize;  // per entry of `patches`
};

// (`of13`: OpenFOAM 13 writes no empty zone files and leaves sets alone.)
void writeMesh(const OutMesh& m, const std::vector<io::PatchInfo>& entries, const io::MeshExtras* zones,
               const fs::path& meshDir, const std::string& location, const io::WriteOptions& wo, bool of13 = false) {
    PolyMesh pm;
    pm.nCells = m.nCells;
    for (const P3& x : m.pts)
        pm.points.emplace_back(static_cast<scalar>(x[0]), static_cast<scalar>(x[1]), static_cast<scalar>(x[2]));
    pm.faceOffsets.push_back(0);
    for (const Face& f : m.faces) {
        pm.faceVertices.insert(pm.faceVertices.end(), f.begin(), f.end());
        pm.faceOffsets.push_back(static_cast<label>(pm.faceVertices.size()));
    }
    pm.owner = m.own;
    pm.neighbour = m.nei;
    io::MeshExtras ox;
    ox.topoChangeNote = of13;
    if (zones) {
        ox.cellZones = zones->cellZones;
        ox.faceZones = zones->faceZones;
        ox.pointZones = zones->pointZones;
    }
    for (std::size_t p = 0; p < entries.size(); ++p) {
        Patch np;
        np.name = entries[p].name;
        np.type = entries[p].type;
        np.start = m.patchStart[p];
        np.size = m.patchSize[p];
        pm.patches.push_back(np);
        ox.patches.push_back(entries[p]);
    }
    std::error_code ec;
    fs::create_directories(meshDir, ec);
    if (!of13) fs::remove_all(meshDir / "sets", ec);
    for (const char* f : {"pointProcAddressing", "faceProcAddressing", "cellProcAddressing", "boundaryProcAddressing"})
        fs::remove(meshDir / f, ec);
    // The points in double precision (PolyMesh may hold single precision).
    io::writePolyMesh(pm, meshDir.string(), wo, &ox, location);
    {
        const std::string bf = (meshDir / "boundary").string();
        std::string text = io::readFileContents(bf);
        for (std::size_t k = 0; k < gRawValues.size(); ++k) {
            const std::string key = "@@VELA_RAW_" + std::to_string(k) + "@@";
            const std::size_t at = text.find(key);
            if (at != std::string::npos) text.replace(at, key.size(), gRawValues[k]);
        }
        io::writeFileContents(bf, text, false);
    }
    {
        std::string s = io::fileHeader("vectorField", location, "points", wo);
        std::vector<double> xyz;
        xyz.reserve(3 * m.pts.size());
        for (const P3& x : m.pts) xyz.insert(xyz.end(), x.begin(), x.end());
        const std::size_t at = s.size();
        io::appendScalarList(s, xyz.data(), m.pts.size(), 3, wo);
        // (OpenFOAM 13 and v2412 put a blank line before the size; v2212
        // and v2406 too.)
        if (of13 || (!io::foundationDialect() && io::esiSince(2212))) io::foundationListGap(s, at, wo.binary);
        s += io::fileFooter();
        io::writeFileContents((meshDir / "points").string(), s, wo.compress);
    }
    if (of13) return;
    if (ox.cellZones.empty())
        io::writeZones({}, (meshDir / "cellZones").string(), "regIOobject", "cellLabels", wo, location);
    if (ox.faceZones.empty())
        io::writeZones({}, (meshDir / "faceZones").string(), "regIOobject", "faceLabels", wo, location);
    if (ox.pointZones.empty())
        io::writeZones({}, (meshDir / "pointZones").string(), "regIOobject", "pointLabels", wo, location);
}

// PrimitivePatch edges: per face, new shared edges by lowest neighbour
// face, then the open edges face by face.
void primitivePatchEdges(const std::vector<Face>& lf, std::size_t nP, std::vector<std::array<label, 2>>& edges,
                         std::vector<std::vector<label>>& edgeFaces) {
    const std::size_t nF = lf.size();
    std::vector<std::vector<label>> faceEdges(nF);
    std::vector<std::vector<label>> pointFaces(nP);
    for (std::size_t f = 0; f < nF; ++f)
        for (label v : lf[f]) {
            auto& pf = pointFaces[static_cast<std::size_t>(v)];
            if (pf.empty() || pf.back() != static_cast<label>(f)) pf.push_back(static_cast<label>(f));
        }
    auto faceEdge = [&](std::size_t f, std::size_t i) {
        const Face& F = lf[f];
        return std::array<label, 2>{F[i], F[(i + 1) % F.size()]};
    };
    auto sameEdge = [](const std::array<label, 2>& a, const std::array<label, 2>& b) {
        return (a[0] == b[0] && a[1] == b[1]) || (a[0] == b[1] && a[1] == b[0]);
    };
    for (std::size_t f = 0; f < nF; ++f) faceEdges[f].assign(lf[f].size(), -1);
    for (std::size_t f = 0; f < nF; ++f) {
        const std::size_t ne = lf[f].size();
        std::vector<std::vector<label>> neiFaces(ne), edgeOfNei(ne);
        for (std::size_t i = 0; i < ne; ++i) {
            if (faceEdges[f][i] >= 0) continue;
            const auto e = faceEdge(f, i);
            for (label g : pointFaces[static_cast<std::size_t>(e[0])]) {
                if (g <= static_cast<label>(f)) continue;
                const std::size_t ug = static_cast<std::size_t>(g);
                for (std::size_t j = 0; j < lf[ug].size(); ++j)
                    if (sameEdge(faceEdge(ug, j), e)) {
                        neiFaces[i].push_back(g);
                        edgeOfNei[i].push_back(static_cast<label>(j));
                    }
            }
        }
        while (true) {
            std::size_t best = ne;
            label minNei = static_cast<label>(nF);
            for (std::size_t i = 0; i < ne; ++i)
                if (!neiFaces[i].empty() && neiFaces[i][0] < minNei) {
                    best = i;
                    minNei = neiFaces[i][0];
                }
            if (best == ne) break;
            const label e = static_cast<label>(edges.size());
            edges.push_back(faceEdge(f, best));
            faceEdges[f][best] = e;
            std::vector<label> ef{static_cast<label>(f)};
            for (std::size_t k = 0; k < neiFaces[best].size(); ++k) {
                faceEdges[static_cast<std::size_t>(neiFaces[best][k])][static_cast<std::size_t>(edgeOfNei[best][k])] =
                    e;
                ef.push_back(neiFaces[best][k]);
            }
            edgeFaces.push_back(std::move(ef));
            neiFaces[best].clear();
        }
    }
    for (std::size_t f = 0; f < nF; ++f)
        for (std::size_t i = 0; i < lf[f].size(); ++i)
            if (faceEdges[f][i] < 0) {
                faceEdges[f][i] = static_cast<label>(edges.size());
                edges.push_back(faceEdge(f, i));
                edgeFaces.push_back({static_cast<label>(f)});
            }
}

// Per patch edge the mesh faces on its mesh edge (ascending); an edge on a
// coupled patch is refused.
std::vector<std::vector<label>> meshFacesOnEdges(const std::vector<Face>& meshFaces,
                                                 const std::vector<label>& meshPoints,
                                                 const std::vector<std::array<label, 2>>& edges,
                                                 const std::vector<label>& facePatch, const io::MeshExtras& extras,
                                                 const PolyMesh& pm) {
    const std::size_t nE = edges.size();
    std::vector<std::vector<label>> meshEdgeFaces(nE);
    std::unordered_map<label, std::vector<label>> pf;
    std::set<label> wanted(meshPoints.begin(), meshPoints.end());
    for (std::size_t f = 0; f < meshFaces.size(); ++f)
        for (label v : meshFaces[f])
            if (wanted.count(v)) pf[v].push_back(static_cast<label>(f));
    for (std::size_t e = 0; e < nE; ++e) {
        const label a = meshPoints[static_cast<std::size_t>(edges[e][0])];
        const label b = meshPoints[static_cast<std::size_t>(edges[e][1])];
        for (label f : pf[a]) {
            const Face& F = meshFaces[static_cast<std::size_t>(f)];
            for (std::size_t i = 0; i < F.size(); ++i) {
                const label x = F[i], y = F[(i + 1) % F.size()];
                if ((x == a && y == b) || (x == b && y == a)) {
                    if (meshEdgeFaces[e].empty() || meshEdgeFaces[e].back() != f) meshEdgeFaces[e].push_back(f);
                    break;
                }
            }
        }
        for (label f : meshEdgeFaces[e]) {
            const label p = facePatch[static_cast<std::size_t>(f)];
            if (p >= 0 && coupledType(extras.patches[static_cast<std::size_t>(p)].type))
                io::refuse(kTool, "an extruded zone that touches coupled patch " +
                                      pm.patches[static_cast<std::size_t>(p)].name);
        }
    }
    return meshEdgeFaces;
}

// Point regions: face corners joined across manifold edges; numbered by
// first appearance.
void pointRegions(const std::vector<Face>& lf, const std::vector<std::array<label, 2>>& edges,
                  const std::vector<std::vector<label>>& edgeFaces, const std::vector<char>& nonManifold,
                  std::vector<Face>& pointRegion, std::vector<label>& regionPoint) {
    const std::size_t nF = lf.size();
    std::vector<label> slotStart(nF + 1, 0);
    for (std::size_t f = 0; f < nF; ++f) slotStart[f + 1] = slotStart[f] + static_cast<label>(lf[f].size());
    std::vector<label> parent(static_cast<std::size_t>(slotStart[nF]));
    std::iota(parent.begin(), parent.end(), 0);
    auto findRoot = [&](label x) {
        while (parent[static_cast<std::size_t>(x)] != x) {
            parent[static_cast<std::size_t>(x)] = parent[static_cast<std::size_t>(parent[static_cast<std::size_t>(x)])];
            x = parent[static_cast<std::size_t>(x)];
        }
        return x;
    };
    auto slotOf = [&](label f, label v) {
        const Face& F = lf[static_cast<std::size_t>(f)];
        const auto it = std::find(F.begin(), F.end(), v);
        return slotStart[static_cast<std::size_t>(f)] + static_cast<label>(it - F.begin());
    };
    for (std::size_t e = 0; e < edges.size(); ++e) {
        if (nonManifold[e]) continue;
        const auto& ef = edgeFaces[e];
        for (std::size_t k = 1; k < ef.size(); ++k)
            for (label v : edges[e]) {
                const label a = findRoot(slotOf(ef[0], v)), b = findRoot(slotOf(ef[k], v));
                if (a != b) parent[static_cast<std::size_t>(std::max(a, b))] = std::min(a, b);
            }
    }
    pointRegion.assign(nF, Face());
    regionPoint.clear();
    std::unordered_map<label, label> rootToRegion;
    for (std::size_t f = 0; f < nF; ++f)
        for (std::size_t fp = 0; fp < lf[f].size(); ++fp) {
            const label r = findRoot(slotStart[f] + static_cast<label>(fp));
            auto [it, isNew] = rootToRegion.emplace(r, static_cast<label>(regionPoint.size()));
            if (isNew) regionPoint.push_back(0);
            pointRegion[f].push_back(it->second);
            regionPoint[static_cast<std::size_t>(it->second)] = lf[f][fp];
        }
}

// The region mesh as createShellMesh adds it (points, cells and faces in
// add order). faceToFace: -(f+1) bottom, f+1 layer faces, 0 side faces;
// faceToEdge: the patch edge of a side face, else -1.
void shellMesh(const std::vector<Face>& lf, const std::vector<P3>& localPts,
               const std::vector<std::array<label, 2>>& edges, const std::vector<std::vector<label>>& edgeFaces,
               const std::vector<std::vector<label>>& edgePatches, const std::vector<Face>& pointRegion,
               const std::vector<label>& regionPoint, const std::vector<P3>& regionNormal, label nL,
               const std::function<P3(const P3&, const P3&, label)>& layerPoint, const std::vector<label>& bottomPatch,
               const std::vector<label>& topPatch, const std::vector<label>& zoneID, OutMesh& rm, TopoFaces& tf,
               std::vector<label>* faceToFace = nullptr, std::vector<label>* faceToEdge = nullptr,
               std::vector<label>* pointToPoint = nullptr) {
    const std::size_t nF = lf.size(), nP = localPts.size(), nR = regionPoint.size();
    auto cellOf = [&](label f, label l) { return f * nL + l; };
    auto addedPoint = [&](label r, label l) { return static_cast<label>(nP) + r * nL + l; };
    rm.nCells = static_cast<label>(nF) * nL;
    rm.pts = localPts;
    if (pointToPoint) {
        pointToPoint->resize(nP);
        std::iota(pointToPoint->begin(), pointToPoint->end(), 0);
    }
    for (std::size_t r = 0; r < nR; ++r)
        for (label l = 1; l <= nL; ++l) {
            rm.pts.push_back(layerPoint(localPts[static_cast<std::size_t>(regionPoint[r])], regionNormal[r], l));
            if (pointToPoint) pointToPoint->push_back(regionPoint[r]);
        }
    auto note = [&](label ff, label fe) {
        if (faceToFace) faceToFace->push_back(ff);
        if (faceToEdge) faceToEdge->push_back(fe);
    };
    for (std::size_t f = 0; f < nF; ++f) {
        tf.add(reverseFace(lf[f]), cellOf(static_cast<label>(f), 0), -1,
               bottomPatch[static_cast<std::size_t>(zoneID[f])]);
        note(-static_cast<label>(f) - 1, -1);
    }
    for (std::size_t f = 0; f < nF; ++f)
        for (label l = 0; l < nL; ++l) {
            Face nf(lf[f].size());
            for (std::size_t fp = 0; fp < nf.size(); ++fp) nf[fp] = addedPoint(pointRegion[f][fp], l);
            const bool last = l == nL - 1;
            tf.add(nf, cellOf(static_cast<label>(f), l), last ? -1 : cellOf(static_cast<label>(f), l + 1),
                   last ? topPatch[static_cast<std::size_t>(zoneID[f])] : -1);
            note(static_cast<label>(f) + 1, -1);
        }
    auto sideFaces = [&](std::size_t e, label face, label nbrFace, label patch) {
        const Face& f = lf[static_cast<std::size_t>(face)];
        const label n = static_cast<label>(f.size());
        const auto& ed = edges[e];
        label fp0 = static_cast<label>(std::find(f.begin(), f.end(), ed[0]) - f.begin());
        label fp1 = (fp0 + 1) % n;
        if (f[static_cast<std::size_t>(fp1)] != ed[1]) {
            fp1 = fp0;
            fp0 = (fp1 - 1 + n) % n;
        }
        const label r0 = pointRegion[static_cast<std::size_t>(face)][static_cast<std::size_t>(fp0)];
        const label r1 = pointRegion[static_cast<std::size_t>(face)][static_cast<std::size_t>(fp1)];
        for (label l = 0; l < nL; ++l) {
            Face nf(4);
            if (l == 0) {
                nf = {f[static_cast<std::size_t>(fp0)], f[static_cast<std::size_t>(fp1)], addedPoint(r1, 0),
                      addedPoint(r0, 0)};
            } else {
                nf = {addedPoint(r0, l - 1), addedPoint(r1, l - 1), addedPoint(r1, l), addedPoint(r0, l)};
            }
            if (f[static_cast<std::size_t>(fp0)] != ed[0]) std::rotate(nf.begin(), nf.begin() + 1, nf.end());
            label o = cellOf(face, l), nb = -1;
            if (nbrFace >= 0) {
                nb = cellOf(nbrFace, l);
                if (o > nb) {
                    std::swap(o, nb);
                    nf = reverseFace(nf);
                }
            }
            tf.add(nf, o, nb, nbrFace >= 0 ? -1 : patch);
            note(0, static_cast<label>(e));
        }
    };
    for (std::size_t e = 0; e < edges.size(); ++e) {
        const auto& ef = edgeFaces[e];
        const auto& ep = edgePatches[e];
        if (ep.empty()) {
            if (ef.size() != 2) throw std::runtime_error("internal error: edge without side patches");
            sideFaces(e, ef[0], ef[1], -1);
        } else {
            sideFaces(e, ef[0], -1, ep[0]);
        }
    }
    for (std::size_t e = 0; e < edges.size(); ++e) {
        const auto& ep = edgePatches[e];
        for (std::size_t i = 1; i < ep.size(); ++i) sideFaces(e, edgeFaces[e][i], -1, ep[i]);
    }
}

// Numbers the faces of `t` as polyTopoChange does into `m` (faces, owner,
// neighbour); returns add order -> new face.
std::vector<label> numberFaces(const TopoFaces& t, OutMesh& m, label nPatches, std::vector<label>& start,
                               std::vector<label>& size) {
    const std::vector<label> order = faceOrder(t, m.nCells, nPatches, start, size);
    const std::size_t n = t.faces.size();
    m.faces.assign(n, Face());
    m.own.assign(n, -1);
    label nInternal = 0;
    for (std::size_t f = 0; f < n; ++f) {
        const std::size_t k = static_cast<std::size_t>(order[f]);
        m.faces[k] = t.faces[f];
        m.own[k] = t.own[f];
        if (t.nei[f] >= 0) ++nInternal;
    }
    m.nei.assign(static_cast<std::size_t>(nInternal), -1);
    for (std::size_t f = 0; f < n; ++f)
        if (t.nei[f] >= 0) m.nei[static_cast<std::size_t>(order[f])] = t.nei[f];
    return order;
}

// ---------------------------------------------------------------------------
// OpenFOAM 13 (Foundation) extrudeToRegionMesh: faceZones and/or patches,
// the extrudeModel sub-dictionary, intrude, and the coupling patch names and
// types from the dictionary; no inter-zone patches, no offsets, no
// addressing files.

// face::areaAndCentre (OpenFOAM 13) in double precision.
std::pair<P3, P3> areaAndCentre13(const Face& f, const std::vector<P3>& p) {
    const std::size_t n = f.size();
    auto P = [&](std::size_t i) -> const P3& { return p[static_cast<std::size_t>(f[i])]; };
    if (n == 3)
        return {scale(1.0 / 2.0, cross(sub(P(1), P(0)), sub(P(2), P(0)))),
                scale(1.0 / 3.0, add(add(P(0), P(1)), P(2)))};
    P3 avg{0, 0, 0};
    for (std::size_t i = 0; i < n; ++i) avg = add(avg, P(i));
    avg = divide(avg, static_cast<double>(n));
    P3 sumA{0, 0, 0};
    for (std::size_t i = 0; i < n; ++i) sumA = add(sumA, cross(sub(P((i + 1) % n), P(i)), sub(avg, P(i))));
    const double magA = mag(sumA);
    const P3 hat = magA > 1e-300 ? divide(sumA, magA) : P3{0, 0, 0};
    double sumAn = 0;
    P3 sumAnc{0, 0, 0};
    for (std::size_t i = 0; i < n; ++i) {
        const P3 a = cross(sub(P((i + 1) % n), P(i)), sub(avg, P(i)));
        const P3 c = add(add(P(i), P((i + 1) % n)), avg);
        const double an = a[0] * hat[0] + a[1] * hat[1] + a[2] * hat[2];
        sumAn += an;
        sumAnc = add(sumAnc, scale(an, c));
    }
    return {scale(1.0 / 2.0, sumA), sumAn > 1e-300 ? divide(scale(1.0 / 3.0, sumAnc), sumAn) : avg};
}

// face::area (OpenFOAM 13; the same sums as areaAndCentre).
P3 area13(const Face& f, const std::vector<P3>& p) { return areaAndCentre13(f, p).first; }

// Patch types the plain OpenFOAM 13 utility constructs as their own class;
// any other name (filmWall, mappedFilmSurface, ...) is a generic patch.
bool known13(const std::string& t) {
    static const std::set<std::string> k = {"patch",   "wall",   "empty",      "symmetry",           "symmetryPlane",
                                            "wedge",   "mapped", "mappedWall", "mappedExtrudedWall", "mappedInternal",
                                            "internal"};
    return k.count(t) > 0;
}
bool unsupportedNew13(const std::string& t) {
    static const std::set<std::string> k = {"cyclic",
                                            "cyclicSlip",
                                            "nonuniformTransformCyclic",
                                            "cyclicAMI",
                                            "cyclicACMI",
                                            "cyclicPeriodicAMI",
                                            "processor",
                                            "processorCyclic",
                                            "mappedPatch",
                                            "overset",
                                            "nonConformalCyclic",
                                            "nonConformalMapped",
                                            "nonConformalError",
                                            "mappedExtruded"};
    return k.count(t) > 0;
}

ExtrudedRegionCells gLastRegionCells;

int runExtrudeToRegionMesh13(const std::vector<std::string>& argv) {
    gLastRegionCells = {};
    std::string caseDir = ".", region, dictPath;
    bool overwrite = true, deprecatedOverwrite = false;
    for (std::size_t i = 0; i < argv.size(); ++i) {
        const std::string& s = argv[i];
        auto value = [&]() -> std::string {
            if (i + 1 >= argv.size()) throw std::runtime_error(s + " needs a value");
            return argv[++i];
        };
        if (s == "-case")
            caseDir = value();
        else if (s == "-region")
            region = value();
        else if (s == "-dict")
            dictPath = value();
        else if (s == "-noOverwrite")
            overwrite = false;
        else if (s == "-overwrite")
            deprecatedOverwrite = true;
        else if (!s.empty() && s[0] == '-')
            io::refuse(kTool, s + " is not supported yet with OpenFOAM 13 cases");
        else
            throw std::runtime_error("unexpected argument " + s + " (vela extrudeToRegionMesh -help)");
    }
    const fs::path root(caseDir);
    const io::ControlDict control = io::readControlDict(caseDir);
    io::WriteOptions wo = control.writeOptions();
    wo.pointsMinPrecision = 0;
    const std::string regionName = region.empty() ? "region0" : region;
    const fs::path regionDir = region.empty() ? fs::path() : fs::path(region);
    const std::string startName = io::timeName(control.startTime, control);
    std::cout << "Create time\n\n"
              << "Create mesh " << (region.empty() ? std::string() : region + " ") << "for time = " << startName
              << "\n\n";
    if (deprecatedOverwrite)
        std::cout << "Deprecated option 'overwrite' specified, this is now the default behaviour\n\n";

    // systemDict: -dict (a directory gets the name appended), else
    // system/[<region>/]extrudeToRegionMeshDict.
    std::string shownDict = "extrudeToRegionMeshDict";
    fs::path dictFile = root / "system" / regionDir / "extrudeToRegionMeshDict";
    if (!dictPath.empty()) {
        fs::path dp(dictPath);
        if (fs::is_directory(dp.is_absolute() ? dp : root / dp)) dp /= "extrudeToRegionMeshDict";
        shownDict = dp.string();
        if (dp.has_parent_path())
            dictFile = dp.is_absolute() ? dp : root / dp;
        else
            dictFile = root / "system" / regionDir / dp;
    }
    std::cout << "Reading \"" << shownDict << "\"\n\n";
    io::ParseOptions po;
    po.caseDir = caseDir;
    const io::Dictionary dict = io::readDictionary(dictFile.string(), po);

    const std::string shell = dict.get<std::string>("region");
    const bool intrude = dict.getOrDefault<bool>("intrude", false);
    if (shell == regionName)
        throw std::runtime_error("Cannot extrude into same region as mesh.\nMesh region : " + regionName +
                                 "\nShell region : " + shell);

    // The sources: faceZones, faceSets, patches (in that order).
    enum class Src { zone, set, patch };
    std::vector<std::string> zoneNames;
    std::vector<Src> zoneSrc;
    {
        const std::pair<Src, const char*> keys[] = {
            {Src::zone, "faceZones"}, {Src::set, "faceSets"}, {Src::patch, "patches"}};
        for (const auto& [src, key] : keys) {
            if (!dict.found(key)) continue;
            const std::string k(key);
            const std::string cap = std::string(1, static_cast<char>(std::toupper(k[0]))) + k.substr(1);
            if (dict.found("opposite" + cap) || dict.found(k + "Shadow"))
                io::refuse(kTool, "opposite" + cap + " (extrusion between two zones) is not supported yet");
            if (src == Src::set) io::refuse(kTool, "faceSets (only faceZones and patches are supported)");
            for (const std::string& n : dict.get<std::vector<std::string>>(key)) {
                zoneNames.push_back(n);
                zoneSrc.push_back(src);
            }
        }
    }
    const std::size_t nZones = zoneNames.size();
    std::cout << "\nExtruding:\n";
    for (std::size_t z = 0; z < nZones; ++z)
        std::cout << "    From " << (zoneSrc[z] == Src::zone ? "faceZone" : "patch") << " \"" << zoneNames[z] << "\"\n";
    std::cout << "\n";

    const bool oneD = dict.getOrDefault<bool>("oneD", false);
    bool oneDNonManifold = false;
    std::string oneDType = "empty";
    if (oneD) {
        oneDNonManifold = dict.getOrDefault<bool>("nonManifold", false);
        oneDType = dict.get<std::string>("oneDPolyPatchType");
        if (oneDType == "wedge")
            io::refuse(kTool,
                       "oneDPolyPatchType wedge (OpenFOAM rejects the side faces of extruded columns as "
                       "wedge patches unless they form a wedge)");
        std::cout << "Extruding as 1D columns with sides in patch type " << oneDType
                  << (oneDNonManifold ? " and connected points (except on non-manifold areas).\n"
                                      : " and duplicated points (overlapping volumes).\n");
    }

    // extrudeModel::New: an extrudeModel sub-dictionary with its type, or
    // a word and an optional <type>Coeffs sub-dictionary.
    std::string model;
    const io::Dictionary* modelDict = nullptr;
    if (const io::Dictionary* md = dict.findDict("extrudeModel")) {
        model = md->get<std::string>("type");
        modelDict = md;
    } else {
        model = dict.get<std::string>("extrudeModel");
        const io::Dictionary* c = dict.findDict(model + "Coeffs");
        modelDict = c ? c : &dict;
    }
    std::cout << "Selecting extrudeModel " << model << "\n";
    if (model != "linearNormal" && model != "linearDirection")
        io::refuse(kTool, "extrudeModel " + model + " (linearNormal and linearDirection are supported)");
    const label nLayers = modelDict->get<label>("nLayers");
    const double ratio = modelDict->get<double>("expansionRatio");
    if (nLayers < 1) io::refuse(kTool, "nLayers below 1");
    constexpr double kSmall = 2.220446049250313e-16;  // OpenFOAM 13 small
    auto sumThickness = [nLayers, ratio](label layer) {
        if (std::abs(1.0 - ratio) < kSmall) return static_cast<double>(layer) / static_cast<double>(nLayers);
        return (1.0 - std::pow(ratio, static_cast<double>(layer))) /
               (1.0 - std::pow(ratio, static_cast<double>(nLayers)));
    };
    std::function<P3(const P3&, const P3&, label)> layerPoint;
    if (model == "linearNormal") {
        const double t = modelDict->get<double>("thickness");
        if (t <= 0) throw std::runtime_error("thickness should be positive : " + std::to_string(t));
        const double first = modelDict->getOrDefault<double>("firstCellThickness", 0.0);
        if (first >= t) throw std::runtime_error("firstCellThickness is larger than thickness");
        std::vector<double> lp(static_cast<std::size_t>(nLayers));
        if (first > 0) {
            lp[0] = first;
            for (label l = 1; l < nLayers; ++l) lp[static_cast<std::size_t>(l)] = (t - lp[0]) * sumThickness(l) + lp[0];
        } else {
            for (label l = 0; l < nLayers; ++l) lp[static_cast<std::size_t>(l)] = t * sumThickness(l + 1);
        }
        layerPoint = [lp](const P3& p, const P3& n, label layer) {
            if (layer == 0) return p;
            return add(p, scale(lp[static_cast<std::size_t>(layer - 1)], n));
        };
    } else {
        const Vec3 d = modelDict->get<Vec3>("direction");
        P3 dir{static_cast<double>(d.x), static_cast<double>(d.y), static_cast<double>(d.z)};
        dir = divide(dir, mag(dir));
        const double t = modelDict->get<double>("thickness");
        if (t <= 0) throw std::runtime_error("thickness should be positive : " + std::to_string(t));
        layerPoint = [sumThickness, dir, t](const P3& p, const P3&, label layer) {
            return add(p, scale(t * sumThickness(layer), dir));
        };
    }
    const bool adaptMesh = dict.get<bool>("adaptMesh");

    // The mesh: in the start time if it has one there, else constant.
    std::string oldInstance = "constant";
    if (io::fileExists((root / startName / regionDir / "polyMesh" / "faces").string())) oldInstance = startName;
    const std::string meshInstance =
        overwrite ? oldInstance : io::timeName(control.startTime + control.deltaT, control);
    std::cout << "Writing meshes to " << meshInstance << "\n\n";
    const fs::path meshDir = root / oldInstance / regionDir / "polyMesh";
    io::MeshExtras extras;
    const PolyMesh pm = io::readPolyMesh(meshDir.string(), &extras, false);
    const std::vector<P3> pts = readPointsDouble(meshDir);
    const label nMeshFaces = pm.nFaces(), nMeshInternal = pm.nInternalFaces();
    std::vector<Face> meshFaces(static_cast<std::size_t>(nMeshFaces));
    for (label f = 0; f < nMeshFaces; ++f) {
        const label* v = pm.face(f);
        meshFaces[static_cast<std::size_t>(f)].assign(v, v + pm.faceSize(f));
    }
    std::vector<label> facePatch(static_cast<std::size_t>(nMeshFaces), -1);
    for (std::size_t p = 0; p < pm.patches.size(); ++p) {
        if (extras.patches[p].type == "processor" || extras.patches[p].type == "processorCyclic")
            io::refuse(kTool, "a decomposed mesh (processor patch " + pm.patches[p].name + ")");
        for (label i = 0; i < pm.patches[p].size; ++i)
            facePatch[static_cast<std::size_t>(pm.patches[p].start + i)] = static_cast<label>(p);
    }

    // The faces to extrude, in source order.
    std::vector<label> extrudeMeshFaces, zoneID;
    std::vector<char> zoneFlip;
    for (std::size_t z = 0; z < nZones; ++z) {
        if (zoneSrc[z] == Src::zone) {
            const io::Zone* fz = nullptr;
            for (const io::Zone& k : extras.faceZones)
                if (k.name == zoneNames[z]) fz = &k;
            if (!fz) throw std::runtime_error("Cannot find zone " + zoneNames[z]);
            for (std::size_t j = 0; j < fz->labels.size(); ++j) {
                extrudeMeshFaces.push_back(fz->labels[j]);
                zoneID.push_back(static_cast<label>(z));
                zoneFlip.push_back(j < fz->flipMap.size() && fz->flipMap[j] ? 1 : 0);
            }
        } else {
            std::size_t p = pm.patches.size();
            for (std::size_t k = 0; k < pm.patches.size(); ++k)
                if (pm.patches[k].name == zoneNames[z]) p = k;
            if (p == pm.patches.size()) throw std::runtime_error("Cannot find patch " + zoneNames[z]);
            for (label i = 0; i < pm.patches[p].size; ++i) {
                extrudeMeshFaces.push_back(pm.patches[p].start + i);
                zoneID.push_back(static_cast<label>(z));
                zoneFlip.push_back(0);
            }
        }
    }
    const std::size_t nF = extrudeMeshFaces.size();
    if (nF == 0) io::refuse(kTool, "nothing to extrude (empty zones/patches)");
    std::vector<Face> zoneFaces(nF);
    for (std::size_t k = 0; k < nF; ++k) {
        const Face& mf = meshFaces[static_cast<std::size_t>(extrudeMeshFaces[k])];
        zoneFaces[k] = (intrude != static_cast<bool>(zoneFlip[k])) ? reverseFace(mf) : mf;
    }
    // calcZoneIsInternal.
    std::vector<int> conn(nZones, 0);  // 0 unset, 1 boundary, 2 internal, 3 error
    for (std::size_t k = 0; k < nF; ++k) {
        int& c = conn[static_cast<std::size_t>(zoneID[k])];
        const int y = extrudeMeshFaces[k] < nMeshInternal ? 2 : 1;
        if (c == 0)
            c = y;
        else if (c != y)
            c = 3;
    }
    std::vector<char> isInternal(nZones, 0);
    for (std::size_t z = 0; z < nZones; ++z) {
        if (conn[z] == 3)
            throw std::runtime_error("Zone " + zoneNames[z] +
                                     " contains both internal and boundary faces. This is not allowed.");
        isInternal[z] = conn[z] == 2;
    }
    {
        std::set<label> seen;
        for (std::size_t k = 0; k < nF; ++k) {
            const label f = extrudeMeshFaces[k];
            if (!seen.insert(f).second) io::refuse(kTool, "face " + std::to_string(f) + " extruded twice");
            if (adaptMesh && zoneFlip[k] && f >= nMeshInternal)
                io::refuse(kTool, "flipped boundary faces in zone " + zoneNames[static_cast<std::size_t>(zoneID[k])] +
                                      " with adaptMesh (OpenFOAM leaves them in place and adds a duplicate)");
            const label p = facePatch[static_cast<std::size_t>(f)];
            if (p >= 0 && coupledType(extras.patches[static_cast<std::size_t>(p)].type))
                io::refuse(kTool, "extruding faces of coupled patch " + pm.patches[static_cast<std::size_t>(p)].name);
        }
    }

    // The patch: local points by first use, PrimitivePatch edges.
    std::vector<label> meshPoints;
    std::vector<Face> lf(nF);
    {
        std::unordered_map<label, label> toLocal;
        for (std::size_t f = 0; f < nF; ++f)
            for (label v : zoneFaces[f]) {
                auto [it, isNew] = toLocal.emplace(v, static_cast<label>(meshPoints.size()));
                if (isNew) meshPoints.push_back(v);
                lf[f].push_back(it->second);
            }
    }
    const std::size_t nP = meshPoints.size();
    std::vector<P3> localPts(nP);
    for (std::size_t i = 0; i < nP; ++i) localPts[i] = pts[static_cast<std::size_t>(meshPoints[i])];
    std::vector<std::array<label, 2>> edges;
    std::vector<std::vector<label>> edgeFaces;
    primitivePatchEdges(lf, nP, edges, edgeFaces);
    const std::size_t nE = edges.size();
    std::cout << "extrudePatch : faces:" << nF << " points:" << nP << " edges:" << nE << "\n\n";

    // Per patch edge the mesh faces on its mesh edge (ascending).
    std::vector<std::vector<label>> meshEdgeFaces =
        meshFacesOnEdges(meshFaces, meshPoints, edges, facePatch, extras, pm);
    const std::set<label> extrudeSet(extrudeMeshFaces.begin(), extrudeMeshFaces.end());
    auto findUncovered = [&](std::size_t e) -> label {
        for (label f : meshEdgeFaces[e]) {
            const label p = facePatch[static_cast<std::size_t>(f)];
            if (p >= 0 && !coupledType(extras.patches[static_cast<std::size_t>(p)].type) && !extrudeSet.count(f))
                return f;
        }
        return -1;
    };

    // Region patches: the mesh's patches (empty), then coupling.
    std::vector<OutPatch> regionPatches;
    for (std::size_t p = 0; p < pm.patches.size(); ++p) {
        OutPatch op;
        op.name = pm.patches[p].name;
        op.type = extras.patches[p].type;
        op.dict = extras.patches[p].dict;
        op.cloned = true;
        regionPatches.push_back(std::move(op));
    }
    std::vector<OutPatch> meshPatches = regionPatches;
    auto words = [&](const char* k) {
        std::vector<std::string> w;
        if (dict.found(k)) w = dict.get<std::vector<std::string>>(k);
        if (!w.empty() && w.size() < nZones)
            throw std::runtime_error(std::string(k) + " has fewer entries than there are zones");
        return w;
    };
    auto addCoupling = [&](std::vector<OutPatch>& list, bool isShell, const std::string& myName,
                           const std::string& nbrName, std::vector<label>& top, std::vector<label>& bottom) {
        std::cout << "Adding coupling patches:\n\npatchID\tpatch\ttype\n-------\t-----\t----\n";
        std::vector<std::string> patchNames = words("patchNames"), regionPatchNames = words("regionPatchNames");
        if (isShell) patchNames.swap(regionPatchNames);
        const std::vector<std::string> patchTypes = words(isShell ? "regionPatchTypes" : "patchTypes");
        std::vector<std::string> oppNames = words("oppositePatchNames"),
                                 regionOppNames = words("regionOppositePatchNames");
        if (isShell) oppNames.swap(regionOppNames);
        const std::vector<std::string> oppTypes = words(isShell ? "regionOppositePatchTypes" : "oppositePatchType");
        const std::size_t n0 = list.size();
        top.assign(nZones, -1);
        bottom.assign(nZones, -1);
        auto add = [&](const std::string& name, const std::string& type, const io::Dictionary& d) {
            if (name.empty()) io::refuse(kTool, "a coupling patch without a name");
            for (std::size_t i = 0; i < list.size(); ++i)
                if (list[i].name == name) {
                    if (list[i].type == type && known13(type)) return static_cast<label>(i);
                    throw std::runtime_error("Already have patch " + name + " but of type " +
                                             (known13(list[i].type) ? list[i].type : std::string("genericPatch")));
                }
            if (unsupportedNew13(type)) io::refuse(kTool, "a coupling patch of type " + type);
            OutPatch p;
            p.name = name;
            p.type = type;
            p.dict = d;
            list.push_back(std::move(p));
            const label id = static_cast<label>(list.size()) - 1;
            std::cout << id << '\t' << name << '\t' << (known13(type) ? type : std::string("genericPatch")) << '\n';
            return id;
        };
        for (std::size_t z = 0; z < nZones; ++z) {
            const std::string prefix = myName + "_to_" + nbrName + "_", nbrPrefix = nbrName + "_to_" + myName + "_";
            std::string bottomName, bottomNbr, topName, topNbr;
            if (isInternal[z]) {
                bottomName = prefix + zoneNames[z] + "_bottom";
                bottomNbr = nbrPrefix + zoneNames[z] + "_bottom";
                topName = prefix + zoneNames[z] + "_top";
                topNbr = nbrPrefix + zoneNames[z] + "_top";
            } else {
                bottomName = prefix + zoneNames[z];
                bottomNbr = nbrPrefix + zoneNames[z];
                topName = zoneNames[z] + "_top";
            }
            if (!patchNames.empty()) bottomName = patchNames[z];
            if (!regionPatchNames.empty()) bottomNbr = regionPatchNames[z];
            if (!oppNames.empty()) topName = oppNames[z];
            if (!regionOppNames.empty()) topNbr = regionOppNames[z];
            const bool bothMapped = isInternal[z] != 0;
            const bool bottomMapped = bothMapped || !(intrude && isShell);
            const bool topMapped = bothMapped || intrude;
            const bool bottomExtruded = !isShell && intrude;
            const bool topExtruded = !bottomExtruded;
            auto mappedDict = [&](const std::string& nbrPatch, bool extruded) {
                io::Dictionary d;
                d.setText("neighbourRegion", nbrName);
                if (nbrPatch.empty()) io::refuse(kTool, "a mapped coupling patch without a neighbour patch name");
                d.setText("neighbourPatch", nbrPatch);
                if (extruded) d.setText("isExtrudedRegion", isShell ? "true" : "false");
                return d;
            };
            const io::Dictionary bd =
                bottomMapped ? mappedDict(!intrude ? bottomNbr : topNbr, bottomExtruded) : io::Dictionary();
            bottom[z] = add(bottomName,
                            !patchTypes.empty() ? patchTypes[z]
                            : !bottomMapped     ? "patch"
                            : !bottomExtruded   ? "mappedWall"
                                                : "mappedExtrudedWall",
                            bd);
            if (!isShell && !bothMapped) continue;
            const io::Dictionary td =
                topMapped ? mappedDict(!intrude ? topNbr : bottomNbr, topExtruded) : io::Dictionary();
            top[z] = add(topName,
                         !oppTypes.empty() ? oppTypes[z]
                         : !topMapped      ? "patch"
                         : !topExtruded    ? "mappedWall"
                                           : "mappedExtrudedWall",
                         td);
        }
        std::cout << "Added " << list.size() - n0 << " inter-region patches.\n\n";
    };
    std::vector<label> regionTop, regionBottom, meshTop, meshBottom;
    addCoupling(regionPatches, true, shell, regionName, regionTop, regionBottom);
    if (adaptMesh) addCoupling(meshPatches, false, regionName, shell, meshTop, meshBottom);

    // Side faces: counts per zone on perimeter edges with no uncovered
    // boundary face.
    std::vector<label> zoneSideN(nZones, 0);
    for (std::size_t e = 0; e < nE; ++e) {
        if (edgeFaces[e].size() == 2) continue;
        if (findUncovered(e) == -1)
            for (label f : edgeFaces[e]) ++zoneSideN[static_cast<std::size_t>(zoneID[static_cast<std::size_t>(f)])];
    }
    std::cout << "Adding patches for sides on zones:\n\npatchID\tpatch\n-------\t-----\n";
    std::vector<label> zoneSidePatch(nZones, std::numeric_limits<label>::min());
    {
        const std::size_t n0 = regionPatches.size();
        for (std::size_t z = 0; z < nZones; ++z) {
            std::string name;
            if (oneD) {
                if (oneDType != "empty") throw std::runtime_error("Type " + oneDType + " does not exist ");
                name = "oneDEmptyPatch";
                zoneSidePatch[z] = addPatch(regionPatches, name, "empty");
            } else if (zoneSideN[z] > 0) {
                name = zoneNames[z] + "_side";
                for (const OutPatch& q : regionPatches)
                    if (q.name == name && q.type != "patch")
                        throw std::runtime_error("Already have patch " + name + " but of type " + q.type);
                zoneSidePatch[z] = addPatch(regionPatches, name, "patch");
            } else {
                continue;
            }
            std::cout << zoneSidePatch[z] << '\t' << name << '\n';
        }
        std::cout << "Added " << regionPatches.size() - n0 << " zone-side patches.\n\n";
    }
    std::cout << "Adding processor or cyclic patches:\n\npatchID\tpatch\n-------\t-----\nAdded 0 coupled "
                 "patches.\n\n";

    // Side patches per edge (per edge face) and the non-manifold edges.
    std::vector<std::vector<label>> edgePatches(nE);
    std::vector<char> nonManifold(nE, 0);
    for (std::size_t e = 0; e < nE; ++e) {
        const auto& ef = edgeFaces[e];
        auto& ep = edgePatches[e];
        if (oneD) {
            for (label f : ef)
                ep.push_back(zoneSidePatch[static_cast<std::size_t>(zoneID[static_cast<std::size_t>(f)])]);
            if (!oneDNonManifold || ef.size() != 2) nonManifold[e] = 1;
        } else if (ef.size() == 2) {
            // Internal edge.
        } else {
            const label f = findUncovered(e);
            if (f != -1) {
                ep.assign(ef.size(), facePatch[static_cast<std::size_t>(f)]);
            } else {
                for (label g : ef)
                    ep.push_back(zoneSidePatch[static_cast<std::size_t>(zoneID[static_cast<std::size_t>(g)])]);
            }
            nonManifold[e] = 1;
        }
    }

    // Point regions and their normals.
    std::vector<Face> pointRegion;
    std::vector<label> regionPoint;
    pointRegions(lf, edges, edgeFaces, nonManifold, pointRegion, regionPoint);
    const std::size_t nR = regionPoint.size();
    constexpr double kRootSmall = 1.4901161193847656e-08;  // sqrt(small)
    std::vector<P3> regionNormal(nR, P3{0, 0, 0});
    for (std::size_t f = 0; f < nF; ++f) {
        const P3 c = areaAndCentre13(zoneFaces[f], pts).second;
        const P3 fa = area13(zoneFaces[f], pts);
        const double ma = mag(fa);
        const P3 n = ma > 1e-300 ? divide(fa, ma) : P3{0, 0, 0};
        for (std::size_t fp = 0; fp < zoneFaces[f].size(); ++fp) {
            const P3& p = pts[static_cast<std::size_t>(zoneFaces[f][fp])];
            const P3 v = add(scale(kRootSmall, sub(p, c)), scale(1 - kRootSmall, n));
            P3& s = regionNormal[static_cast<std::size_t>(pointRegion[f][fp])];
            s = add(s, v);
        }
    }
    for (P3& n : regionNormal) n = divide(n, mag(n));

    // The region mesh, as createShellMesh adds it.
    OutMesh rm;
    TopoFaces tf;
    shellMesh(lf, localPts, edges, edgeFaces, edgePatches, pointRegion, regionPoint, regionNormal, nLayers, layerPoint,
              regionBottom, regionTop, zoneID, rm, tf);
    // Region cell f*nLayers + l comes from extruded face f.
    gLastRegionCells.region = shell;
    gLastRegionCells.parents.resize(nF * static_cast<std::size_t>(nLayers));
    for (std::size_t f = 0; f < nF; ++f)
        for (label l = 0; l < nLayers; ++l)
            gLastRegionCells.parents[f * static_cast<std::size_t>(nLayers) + static_cast<std::size_t>(l)] =
                pm.owner[static_cast<std::size_t>(extrudeMeshFaces[f])];
    std::vector<label> rStart, rSize;
    numberFaces(tf, rm, static_cast<label>(regionPatches.size()), rStart, rSize);
    std::vector<io::PatchInfo> rEntries;
    auto entry13 = [&](const OutPatch& p, const std::string& meshName) {
        io::Dictionary d = p.dict;
        d.setText("type", p.type);
        if (p.cloned) return patchEntry(p.name, d, kTool, false, meshName);
        io::Dictionary full;
        full.setText("type", p.type);
        for (const io::Entry* e : p.dict.entries()) full.set(e->keyword(), e->stream());
        return patchEntry(p.name, full, kTool, false, meshName);
    };
    for (std::size_t p = 0; p < regionPatches.size(); ++p) {
        if (rSize[p] == 0) {
            std::cout << "Deleting patch " << p << " name:" << regionPatches[p].name << "\n";
            continue;
        }
        rEntries.push_back(entry13(regionPatches[p], shell));
        rm.patchStart.push_back(rStart[p]);
        rm.patchSize.push_back(rSize[p]);
    }
    {
        const fs::path rDir = root / meshInstance / shell / "polyMesh";
        const std::string loc = meshInstance + "/" + shell + "/polyMesh";
        std::cout << "Writing mesh " << shell << " to \"" << meshInstance << "\"\n\n";
        writeMesh(rm, rEntries, nullptr, rDir, loc, wo, true);
    }

    // Baffles in the original mesh.
    if (adaptMesh) {
        TopoFaces mt;
        std::vector<label> faceMap;  // new face (in add order) -> old face
        std::vector<char> flipFlux;
        for (label f = 0; f < nMeshFaces; ++f) {
            const std::size_t uf = static_cast<std::size_t>(f);
            mt.add(meshFaces[uf], pm.owner[uf], f < nMeshInternal ? pm.neighbour[uf] : -1, facePatch[uf]);
            faceMap.push_back(f);
            flipFlux.push_back(0);
        }
        for (std::size_t k = 0; k < nF; ++k) {
            const std::size_t f = static_cast<std::size_t>(extrudeMeshFaces[k]);
            const std::size_t z = static_cast<std::size_t>(zoneID[k]);
            if (!zoneFlip[k]) {
                mt.nei[f] = -1;
                mt.patch[f] = meshBottom[z];
            } else if (static_cast<label>(f) < nMeshInternal) {
                mt.faces[f] = reverseFace(meshFaces[f]);
                mt.own[f] = pm.neighbour[f];
                mt.nei[f] = -1;
                mt.patch[f] = meshBottom[z];
                flipFlux[f] = 1;
            }
        }
        for (std::size_t k = 0; k < nF; ++k) {
            const std::size_t f = static_cast<std::size_t>(extrudeMeshFaces[k]);
            const std::size_t z = static_cast<std::size_t>(zoneID[k]);
            if (!zoneFlip[k]) {
                if (static_cast<label>(f) < nMeshInternal) {
                    mt.add(reverseFace(meshFaces[f]), pm.neighbour[f], -1, meshTop[z]);
                    faceMap.push_back(static_cast<label>(f));
                    flipFlux.push_back(1);
                }
            } else {
                mt.add(meshFaces[f], pm.owner[f], -1, meshTop[z]);
                faceMap.push_back(static_cast<label>(f));
                flipFlux.push_back(0);
            }
        }
        OutMesh mm;
        mm.pts = pts;
        mm.nCells = pm.nCells;
        std::vector<label> mStart, mSize;
        const std::vector<label> mOrder = numberFaces(mt, mm, static_cast<label>(meshPatches.size()), mStart, mSize);
        // Zones (faceZone/Zone::topoChange): a new face is in a zone when
        // the face it maps from is; an oriented zone flips with the flux.
        io::MeshExtras zones;
        zones.cellZones = extras.cellZones;
        zones.pointZones = extras.pointZones;
        for (auto* zl : {&zones.cellZones, &zones.pointZones})
            for (io::Zone& z : *zl) {
                std::sort(z.labels.begin(), z.labels.end());
                z.labels.erase(std::unique(z.labels.begin(), z.labels.end()), z.labels.end());
            }
        zones.faceZones = extras.faceZones;
        for (io::Zone& z : zones.faceZones) {
            std::unordered_map<label, bool> local;
            for (std::size_t j = 0; j < z.labels.size(); ++j)
                local.emplace(z.labels[j], j < z.flipMap.size() && z.flipMap[j]);
            std::map<label, bool> next;
            for (std::size_t f = 0; f < mt.faces.size(); ++f) {
                const auto it = local.find(faceMap[f]);
                if (it == local.end()) continue;
                next.emplace(mOrder[f], flipFlux[f] ? !it->second : it->second);
            }
            z.labels.clear();
            z.flipMap.clear();
            for (const auto& [l, fl] : next) {
                z.labels.push_back(l);
                if (z.oriented) z.flipMap.push_back(fl);
            }
        }
        std::vector<io::PatchInfo> mEntries;
        for (std::size_t p = 0; p < meshPatches.size(); ++p) {
            if (mSize[p] == 0) {
                std::cout << "Deleting patch " << p << " name:" << meshPatches[p].name << "\n";
                continue;
            }
            mEntries.push_back(entry13(meshPatches[p], regionName));
            mm.patchStart.push_back(mStart[p]);
            mm.patchSize.push_back(mSize[p]);
        }
        const fs::path mDir = root / meshInstance / regionDir / "polyMesh";
        const std::string loc = (fs::path(meshInstance) / regionDir / "polyMesh").string();
        std::cout << "Writing mesh " << regionName << " to \"" << meshInstance << "\"\n\n";
        writeMesh(mm, mEntries, &zones, mDir, loc, wo, true);
    }
    std::cout << "End\n\n";
    return 0;
}
}  // namespace

const ExtrudedRegionCells& extrudeToRegionMeshLastCells() { return gLastRegionCells; }

int runExtrudeToRegionMesh(const std::vector<std::string>& argv) {
    if (io::foundationDialect()) {
        try {
            return runExtrudeToRegionMesh13(argv);
        } catch (const std::exception& e) {
            std::cerr << "--> VelaCFD FATAL ERROR (vela extrudeToRegionMesh):\n" << e.what() << "\n";
            return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
        }
    }
    std::string caseDir = ".", region, dictPath;
    bool overwrite = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            auto value = [&]() -> std::string {
                if (i + 1 >= argv.size()) throw std::runtime_error(s + " needs a value");
                return argv[++i];
            };
            if (s == "-case")
                caseDir = value();
            else if (s == "-region")
                region = value();
            else if (s == "-dict")
                dictPath = value();
            else if (s == "-overwrite")
                overwrite = true;
            else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela extrudeToRegionMesh [-case <dir>] [-region <name>] [-dict <file>] "
                             "[-overwrite]\n"
                             "Create a region mesh by extruding faceZones (internal or boundary faces), as\n"
                             "OpenFOAM's extrudeToRegionMesh does (system/extrudeToRegionMeshDict).\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela extrudeToRegionMesh -help)");
            }
        }
        const fs::path root(caseDir);
        const io::ControlDict control = io::readControlDict(caseDir);
        io::WriteOptions wo = control.writeOptions();
        wo.pointsMinPrecision = 0;
        const std::string regionName = region.empty() ? "region0" : region;
        const fs::path regionDir = region.empty() ? fs::path() : fs::path(region);

        // The dictionary: -dict, else system/[<region>/]extrudeToRegionMeshDict.
        fs::path dictFile = dictPath.empty()
                                ? root / "system" / regionDir / "extrudeToRegionMeshDict"
                                : (fs::path(dictPath).is_absolute() ? fs::path(dictPath) : root / dictPath);
        if (!dictPath.empty() && fs::is_directory(dictFile)) dictFile /= "extrudeToRegionMeshDict";
        io::ParseOptions po;
        po.caseDir = caseDir;
        const io::Dictionary dict = io::readDictionary(dictFile.string(), po);

        const std::string model = dict.get<std::string>("extrudeModel");
        const label nLayers = dict.getOrDefault<label>("nLayers", 1);
        const double ratio = dict.getOrDefault<double>("expansionRatio", 1.0);
        const io::Dictionary* cptr = dict.findDict(model + "Coeffs");
        const io::Dictionary& coeffs = cptr ? *cptr : dict;
        std::cout << "Create time\n\nCreate mesh for time = " << io::timeName(control.startTime, control)
                  << "\n\nSelecting extrudeModel " << model << "\n";
        // (extrudeModel DebugInfo is on in every ESI etc/controlDict from v2006.)
        const bool modelInfo = !io::foundationDialect() && io::esiSince(2006);
        if (modelInfo) {
            // (extrudeModel's DebugInfo: on in v2412's etc/controlDict.)
            // (Kept alive: findDict points into it.)
            const io::Dictionary control2412 = io::readDictionary((root / "system" / "controlDict").string(), po);
            if (const io::Dictionary* ds = control2412.findDict("DebugSwitches"))
                if (ds->found("extrudeModel")) io::refuse(kTool, "DebugSwitches extrudeModel");
            io::Dictionary shown = coeffs;
            spaceDictEntries(shown, control.writeOptions(), false);
            std::string t;
            io::writeDictionary(t, shown, 4, control.writeOptions());
            std::cout << "Selected extrudeModel for " << (model == "wedge" ? std::string("sector") : model)
                      << " using coeffs \n{\n"
                      << t << "}\n\n";
        }
        if (nLayers < 1) throw std::runtime_error("nLayers should be at least 1");
        auto sumThickness = [&](label layer) {
            if (std::abs(1.0 - ratio) < 1e-15) return static_cast<double>(layer) / static_cast<double>(nLayers);
            return (1.0 - std::pow(ratio, static_cast<double>(layer))) /
                   (1.0 - std::pow(ratio, static_cast<double>(nLayers)));
        };
        std::function<P3(const P3&, const P3&, label)> layerPoint;
        if (model == "linearNormal") {
            const double t = coeffs.get<double>("thickness");
            const double first = coeffs.getOrDefault<double>("firstCellThickness", 0.0);
            if (t <= 0) throw std::runtime_error("thickness should be positive : " + std::to_string(t));
            std::vector<double> lp(static_cast<std::size_t>(nLayers));
            if (nLayers > 1 && first > 0) {
                if (t <= first) throw std::runtime_error("firstCellThickness leave no room for further layers");
                lp[0] = first;
                for (label l = 1; l < nLayers; ++l)
                    lp[static_cast<std::size_t>(l)] = (t - lp[0]) * sumThickness(l) + lp[0];
            } else {
                for (label l = 0; l < nLayers; ++l) lp[static_cast<std::size_t>(l)] = t * sumThickness(l + 1);
            }
            layerPoint = [lp](const P3& p, const P3& n, label layer) {
                if (layer <= 0) return p;
                return add(p, scale(lp[static_cast<std::size_t>(layer - 1)], n));
            };
        } else if (model == "linearDirection") {
            const Vec3 d = coeffs.get<Vec3>("direction");
            P3 dir{static_cast<double>(d.x), static_cast<double>(d.y), static_cast<double>(d.z)};
            const double dm = mag(dir);
            dir = dm < 1e-150 ? P3{0, 0, 0} : divide(dir, dm);
            const double t = coeffs.get<double>("thickness");
            if (t <= 0) throw std::runtime_error("thickness should be positive : " + std::to_string(t));
            layerPoint = [&sumThickness, dir, t](const P3& p, const P3&, label layer) {
                return add(p, scale(t * sumThickness(layer), dir));
            };
        } else {
            io::refuse(kTool, "extrudeModel " + model + " (linearNormal and linearDirection are supported)");
        }

        const std::string shell = dict.get<std::string>("region");
        if (!dict.found("faceZones"))
            io::refuse(kTool, "faceSets (only faceZones are supported; make a faceZone with topoSet setsToFaceZone)");
        if (dict.found("faceSets"))
            throw std::runtime_error(
                "Please supply faces to extrude either through 'faceZones' or 'faceSets' entry. Found both.");
        if (dict.found("faceZonesShadow")) io::refuse(kTool, "faceZonesShadow");
        const auto zoneNames = dict.get<std::vector<std::string>>("faceZones");
        const std::string sampleMode = dict.get<std::string>("sampleMode");
        static const std::set<std::string> modes = {"nearestCell",       "nearestPatchFace", "nearestPatchFaceAMI",
                                                    "nearestPatchPoint", "nearestFace",      "nearestOnlyCell"};
        if (!modes.count(sampleMode)) throw std::runtime_error("unknown sampleMode " + sampleMode);
        const bool oneD = dict.get<bool>("oneD");
        bool oneDNonManifold = false;
        std::string oneDType = "empty";
        if (oneD) {
            oneDNonManifold = dict.getOrDefault<bool>("nonManifold", false);
            oneDType = dict.get<std::string>("oneDPolyPatchType");
            if (oneDType == "wedge")
                io::refuse(kTool,
                           "oneDPolyPatchType wedge (OpenFOAM v1912 rejects the side faces of extruded "
                           "columns as wedge patches unless they form a wedge)");
            if (oneDType != "empty") throw std::runtime_error("Type " + oneDType + " does not exist ");
        }
        const bool adaptMesh = dict.get<bool>("adaptMesh");
        std::cout << "Extruding zones " << zoneNames.size() << "(";
        for (std::size_t i = 0; i < zoneNames.size(); ++i) std::cout << (i ? " " : "") << zoneNames[i];
        std::cout << ") on mesh " << regionName << " into shell mesh " << shell << "\n";
        if (shell == regionName)
            throw std::runtime_error("Cannot extrude into same region as mesh.\nMesh region : " + regionName +
                                     "\nShell region : " + shell);
        if (oneD)
            std::cout << "Extruding as 1D columns with sides in patch type " << oneDType
                      << (oneDNonManifold ? " and connected points (except on non-manifold areas).\n"
                                          : " and duplicated points (overlapping volumes).\n");

        // The mesh: in the start time if it has one there, else constant.
        const std::string startName = io::timeName(control.startTime, control);
        std::string oldInstance = "constant";
        if (io::fileExists((root / startName / regionDir / "polyMesh" / "faces").string())) oldInstance = startName;
        const fs::path meshDir = root / oldInstance / regionDir / "polyMesh";
        io::MeshExtras extras;
        const PolyMesh pm = io::readPolyMesh(meshDir.string(), &extras, false);
        const std::vector<P3> pts = readPointsDouble(meshDir);
        const label nMeshFaces = pm.nFaces(), nMeshInternal = pm.nInternalFaces();
        std::vector<Face> meshFaces(static_cast<std::size_t>(nMeshFaces));
        for (label f = 0; f < nMeshFaces; ++f) {
            const label* v = pm.face(f);
            meshFaces[static_cast<std::size_t>(f)].assign(v, v + pm.faceSize(f));
        }
        std::vector<label> facePatch(static_cast<std::size_t>(nMeshFaces), -1);
        for (std::size_t p = 0; p < pm.patches.size(); ++p) {
            if (extras.patches[p].type == "processor" || extras.patches[p].type == "processorCyclic")
                io::refuse(kTool, "a decomposed mesh (processor patch " + pm.patches[p].name + ")");
            for (label i = 0; i < pm.patches[p].size; ++i)
                facePatch[static_cast<std::size_t>(pm.patches[p].start + i)] = static_cast<label>(p);
        }

        // Dummy system/[<region>/]<shell>/fv* files (OpenFOAM looks them up
        // relative to the mesh's region).
        {
            const fs::path sysDir = root / "system" / regionDir / shell;
            std::error_code ec;
            fs::create_directories(sysDir, ec);
            if (!fs::exists(sysDir / "fvSchemes")) {
                std::cout << "Writing dummy \"" << shell << "/fvSchemes\"\n";
                std::string text =
                    io::fileHeader("dictionary", (fs::path("system") / regionDir / shell).string(), "fvSchemes", wo);
                // (v2412 puts a blank line between the dictionaries; v2212
                // and v2406 too.)
                const char* sep = !io::foundationDialect() && io::esiSince(2212) ? "\n" : "";
                text +=
                    std::string("divSchemes\n{\n}\n") + sep + "gradSchemes\n{\n}\n" + sep + "laplacianSchemes\n{\n}\n";
                text += io::fileFooter();
                io::writeFileContents((sysDir / "fvSchemes").string(), text, false);
            }
            if (!fs::exists(sysDir / "fvSolution")) {
                std::cout << "Writing dummy \"" << shell << "/fvSolution\"\n";
                std::string text =
                    io::fileHeader("dictionary", (fs::path("system") / regionDir / shell).string(), "fvSolution", wo);
                text += io::fileFooter();
                io::writeFileContents((sysDir / "fvSolution").string(), text, false);
            }
        }
        const std::string meshInstance =
            overwrite ? oldInstance : io::timeName(control.startTime + control.deltaT, control);
        std::cout << "Writing meshes to " << meshInstance << "\n\n";

        // The faces to extrude.
        const std::size_t nZones = zoneNames.size();
        std::vector<label> meshZoneID(nZones);
        std::vector<char> isInternal(nZones, 0);
        std::vector<label> extrudeMeshFaces, zoneID;
        std::vector<char> zoneFlip;
        std::vector<Face> zoneFaces;
        for (std::size_t i = 0; i < nZones; ++i) {
            label z = -1;
            for (std::size_t k = 0; k < extras.faceZones.size(); ++k)
                if (extras.faceZones[k].name == zoneNames[i]) z = static_cast<label>(k);
            if (z < 0) throw std::runtime_error("Cannot find zone " + zoneNames[i]);
            meshZoneID[i] = z;
            const io::Zone& fz = extras.faceZones[static_cast<std::size_t>(z)];
            for (std::size_t j = 0; j < fz.labels.size(); ++j) {
                const label f = fz.labels[j];
                const bool flip = j < fz.flipMap.size() && fz.flipMap[j];
                extrudeMeshFaces.push_back(f);
                zoneID.push_back(static_cast<label>(i));
                zoneFlip.push_back(flip ? 1 : 0);
                const Face& mf = meshFaces[static_cast<std::size_t>(f)];
                zoneFaces.push_back(flip ? reverseFace(mf) : mf);
                if (f < nMeshInternal) isInternal[i] = 1;
            }
        }
        for (std::size_t i = 0; i < nZones; ++i)
            std::cout << "Zone " << zoneNames[i] << (isInternal[i] ? " has internal faces\n" : " has boundary faces\n");
        {
            std::set<label> seen;
            for (std::size_t k = 0; k < extrudeMeshFaces.size(); ++k) {
                const label f = extrudeMeshFaces[k];
                if (static_cast<bool>(isInternal[static_cast<std::size_t>(zoneID[k])]) != (f < nMeshInternal))
                    throw std::runtime_error("Zone " + zoneNames[static_cast<std::size_t>(zoneID[k])] +
                                             " is not consistently all internal or all boundary faces.");
                if (!seen.insert(f).second)
                    io::refuse(kTool, "face " + std::to_string(f) + " in more than one extruded zone (or twice)");
                if (adaptMesh && zoneFlip[k] && f >= nMeshInternal)
                    io::refuse(kTool, "flipped boundary faces in zone " +
                                          zoneNames[static_cast<std::size_t>(zoneID[k])] +
                                          " with adaptMesh (OpenFOAM leaves them in place and adds a duplicate)");
                const label p = facePatch[static_cast<std::size_t>(f)];
                if (p >= 0 && coupledType(extras.patches[static_cast<std::size_t>(p)].type))
                    io::refuse(kTool,
                               "extruding faces of coupled patch " + pm.patches[static_cast<std::size_t>(p)].name);
            }
        }
        const std::size_t nF = zoneFaces.size();
        if (nF == 0) io::refuse(kTool, "empty face zones");

        // The patch: local points by first use, PrimitivePatch edges.
        std::vector<label> meshPoints;
        std::vector<Face> lf(nF);
        {
            std::unordered_map<label, label> toLocal;
            for (std::size_t f = 0; f < nF; ++f)
                for (label v : zoneFaces[f]) {
                    auto [it, isNew] = toLocal.emplace(v, static_cast<label>(meshPoints.size()));
                    if (isNew) meshPoints.push_back(v);
                    lf[f].push_back(it->second);
                }
        }
        const std::size_t nP = meshPoints.size();
        std::vector<P3> localPts(nP);
        for (std::size_t i = 0; i < nP; ++i) localPts[i] = pts[static_cast<std::size_t>(meshPoints[i])];
        std::vector<std::array<label, 2>> edges;
        std::vector<std::vector<label>> edgeFaces;
        primitivePatchEdges(lf, nP, edges, edgeFaces);
        const std::size_t nE = edges.size();
        std::cout << "extrudePatch : faces:" << nF << " points:" << nP << " edges:" << nE << "\n\n";

        // Per patch edge the mesh faces on its mesh edge (ascending).
        const std::vector<std::vector<label>> meshEdgeFaces =
            meshFacesOnEdges(meshFaces, meshPoints, edges, facePatch, extras, pm);
        const std::set<label> extrudeSet(extrudeMeshFaces.begin(), extrudeMeshFaces.end());
        auto findUncovered = [&](std::size_t e) -> label {
            for (label f : meshEdgeFaces[e])
                if (facePatch[static_cast<std::size_t>(f)] >= 0 && !extrudeSet.count(f)) return f;
            return -1;
        };

        // Min and max zone per edge.
        std::vector<label> minZone(nE), maxZone(nE);
        for (std::size_t e = 0; e < nE; ++e) {
            minZone[e] = std::numeric_limits<label>::max();
            maxZone[e] = std::numeric_limits<label>::min();
            for (label f : edgeFaces[e]) {
                minZone[e] = std::min(minZone[e], zoneID[static_cast<std::size_t>(f)]);
                maxZone[e] = std::max(maxZone[e], zoneID[static_cast<std::size_t>(f)]);
            }
        }

        // Region patches: the mesh's (non-processor) patches, then coupling.
        std::vector<OutPatch> regionPatches;
        for (std::size_t p = 0; p < pm.patches.size(); ++p) {
            OutPatch op;
            op.name = pm.patches[p].name;
            op.type = extras.patches[p].type;
            op.dict = extras.patches[p].dict;
            op.cloned = true;
            regionPatches.push_back(std::move(op));
        }
        std::vector<OutPatch> meshPatches = regionPatches;
        auto addCoupling = [&](std::vector<OutPatch>& list, std::vector<label>& top, std::vector<label>& bottom) {
            std::cout << "Adding coupling patches:\n\npatchID\tpatch\ttype\n-------\t-----\t----\n";
            const std::size_t n0 = list.size();
            top.assign(nZones, -1);
            bottom.assign(nZones, -1);
            for (std::size_t z = 0; z < nZones; ++z) {
                const std::string inter = regionName + "_to_" + shell + "_" + zoneNames[z];
                if (isInternal[z]) {
                    top[z] = addPatch(list, inter + "_top", "mappedWall");
                    bottom[z] = addPatch(list, inter + "_bottom", "mappedWall");
                } else {
                    top[z] = addPatch(list, zoneNames[z] + "_top", "patch");
                    bottom[z] = addPatch(list, inter, "mappedWall");
                }
                for (label q : {top[z], bottom[z]})
                    std::cout << q << '\t' << list[static_cast<std::size_t>(q)].name << '\t'
                              << list[static_cast<std::size_t>(q)].type << '\n';
            }
            std::cout << "Added " << list.size() - n0 << " inter-region patches.\n\n";
        };
        std::vector<label> regionTop, regionBottom, meshTop, meshBottom;
        addCoupling(regionPatches, regionTop, regionBottom);
        if (adaptMesh) addCoupling(meshPatches, meshTop, meshBottom);

        // Counts of side and inter-zone faces.
        std::vector<label> zoneSidePatch(nZones, 0), zoneZoneMin(nZones * nZones, 0), zoneZoneMax(nZones * nZones, 0);
        for (std::size_t e = 0; e < nE; ++e) {
            const auto& ef = edgeFaces[e];
            if (ef.size() == 2) {
                if (minZone[e] != maxZone[e])
                    ++zoneZoneMin[static_cast<std::size_t>(minZone[e]) * nZones + static_cast<std::size_t>(maxZone[e])];
            } else if (findUncovered(e) == -1) {
                ++zoneSidePatch[static_cast<std::size_t>(minZone[e])];
            }
        }
        std::cout << "Adding patches for sides on zones:\n\npatchID\tpatch\n-------\t-----\n";
        {
            const std::size_t n0 = regionPatches.size();
            for (std::size_t z = 0; z < nZones; ++z) {
                if (oneD) {
                    const std::string name = oneDType == "empty" ? "oneDEmptyPatch" : "oneDWedgePatch";
                    zoneSidePatch[z] = addPatch(regionPatches, name, oneDType);
                    std::cout << zoneSidePatch[z] << '\t' << name << '\n';
                } else if (zoneSidePatch[z] > 0) {
                    const std::string name = zoneNames[z] + "_side";
                    zoneSidePatch[z] = addPatch(regionPatches, name, "patch");
                    std::cout << zoneSidePatch[z] << '\t' << name << '\n';
                }
            }
            std::cout << "Added " << regionPatches.size() - n0 << " zone-side patches.\n\n";
        }
        std::cout << "Adding inter-zone patches:\n\npatchID\tpatch\n-------\t-----\n";
        {
            const std::size_t n0 = regionPatches.size();
            if (!oneD)
                for (std::size_t a = 0; a < nZones; ++a)
                    for (std::size_t b = a; b < nZones; ++b) {
                        const std::size_t idx = a * nZones + b;
                        if (zoneZoneMin[idx] <= 0) continue;
                        const std::string minToMax = zoneNames[a] + "_to_" + zoneNames[b];
                        const std::string maxToMin = zoneNames[b] + "_to_" + zoneNames[a];
                        io::Dictionary d1, d2;
                        d1.setText("neighbourPatch", maxToMin);
                        d2.setText("neighbourPatch", minToMax);
                        zoneZoneMin[idx] = addPatch(regionPatches, minToMax, "nonuniformTransformCyclic", d1);
                        std::cout << zoneZoneMin[idx] << '\t' << minToMax << '\n';
                        zoneZoneMax[idx] = addPatch(regionPatches, maxToMin, "nonuniformTransformCyclic", d2);
                        std::cout << zoneZoneMax[idx] << '\t' << maxToMin << '\n';
                    }
            std::cout << "Added " << regionPatches.size() - n0 << " inter-zone patches.\n\n";
        }
        std::cout << "Adding processor or cyclic patches:\n\npatchID\tpatch\n-------\t-----\nAdded 0 coupled "
                     "patches.\n\n";

        // Side patches per edge (per edge face) and the non-manifold edges.
        std::vector<std::vector<label>> edgePatches(nE);
        std::vector<char> nonManifold(nE, 0);
        for (std::size_t e = 0; e < nE; ++e) {
            const auto& ef = edgeFaces[e];
            auto& ep = edgePatches[e];
            if (oneD) {
                for (label f : ef)
                    ep.push_back(zoneSidePatch[static_cast<std::size_t>(zoneID[static_cast<std::size_t>(f)])]);
                if (!oneDNonManifold || ef.size() != 2) nonManifold[e] = 1;
            } else if (ef.size() == 2) {
                const label z0 = zoneID[static_cast<std::size_t>(ef[0])], z1 = zoneID[static_cast<std::size_t>(ef[1])];
                if (z0 != z1) {
                    const std::size_t idx = static_cast<std::size_t>(std::min(z0, z1)) * nZones +
                                            static_cast<std::size_t>(std::max(z0, z1));
                    if (z0 < z1)
                        ep = {zoneZoneMin[idx], zoneZoneMax[idx]};
                    else
                        ep = {zoneZoneMax[idx], zoneZoneMin[idx]};
                    nonManifold[e] = 1;
                }
            } else {
                const label f = findUncovered(e);
                if (f != -1) {
                    ep.assign(ef.size(), facePatch[static_cast<std::size_t>(f)]);
                } else {
                    for (label g : ef) {
                        const label z = zoneID[static_cast<std::size_t>(g)];
                        if (static_cast<label>(z) != minZone[e] && zoneSidePatch[static_cast<std::size_t>(z)] == 0)
                            io::refuse(kTool, "an edge shared by more than two extruded faces of different zones");
                        ep.push_back(zoneSidePatch[static_cast<std::size_t>(z)]);
                    }
                }
                nonManifold[e] = 1;
            }
        }

        // Point regions: face corners joined across manifold edges; numbered
        // by first appearance.
        std::vector<Face> pointRegion;
        std::vector<label> regionPoint;
        pointRegions(lf, edges, edgeFaces, nonManifold, pointRegion, regionPoint);
        const std::size_t nR = regionPoint.size();
        std::vector<P3> regionNormal(nR, P3{0, 0, 0});
        for (std::size_t f = 0; f < nF; ++f) {
            const P3 n = unitNormal(zoneFaces[f], pts);
            for (label r : pointRegion[f])
                regionNormal[static_cast<std::size_t>(r)] = add(regionNormal[static_cast<std::size_t>(r)], n);
        }
        for (P3& n : regionNormal) n = divide(n, mag(n));

        // The region mesh, as createShellMesh adds it.
        OutMesh rm;
        TopoFaces tf;
        std::vector<label> faceToFace, faceToEdge, pointToPoint, cellToFace(static_cast<std::size_t>(nF) * nLayers);
        shellMesh(lf, localPts, edges, edgeFaces, edgePatches, pointRegion, regionPoint, regionNormal, nLayers,
                  layerPoint, regionBottom, regionTop, zoneID, rm, tf, &faceToFace, &faceToEdge, &pointToPoint);
        for (std::size_t c = 0; c < cellToFace.size(); ++c) cellToFace[c] = static_cast<label>(c) / nLayers;
        // Number the faces as polyTopoChange does.
        std::vector<label> rStart, rSize;
        const std::vector<label> rOrder = numberFaces(tf, rm, static_cast<label>(regionPatches.size()), rStart, rSize);
        const std::size_t nRF = tf.faces.size();
        std::vector<label> rFaceToFace(nRF), rFaceToEdge(nRF);
        for (std::size_t f = 0; f < nRF; ++f) {
            rFaceToFace[static_cast<std::size_t>(rOrder[f])] = faceToFace[f];
            rFaceToEdge[static_cast<std::size_t>(rOrder[f])] = faceToEdge[f];
        }

        // mappedWall offsets: patch face centre minus region face centre.
        std::vector<std::vector<P3>> offsets(regionPatches.size());
        for (std::size_t p = 0; p < regionPatches.size(); ++p) {
            if (regionPatches[p].type != "mappedWall" || regionPatches[p].cloned) continue;
            for (label i = 0; i < rSize[p]; ++i) {
                const std::size_t rf = static_cast<std::size_t>(rStart[p] + i);
                const label pf = std::abs(rFaceToFace[rf]) - 1;
                const P3 pc = faceCentrePatch(zoneFaces[static_cast<std::size_t>(pf)], pts);
                offsets[p].push_back(sub(pc, faceCentreMesh(rm.faces[rf], rm.pts)));
            }
        }
        // v2012 on: a mappedWall whose offsets all lie within 10*SMALL of the
        // region patch's bounding-box span from their average (gAverage)
        // gets that uniform offset; top patches of every zone first, then
        // the bottom ones, logged per mesh.
        std::vector<char> uniform(regionPatches.size(), 0);
        std::vector<P3> avgOffset(regionPatches.size(), P3{0, 0, 0});
        auto offsetText = [&](const P3& v) {
            std::string t = "(";
            for (std::size_t k = 0; k < 3; ++k) {
                if (k) t += ' ';
                io::appendScalar(t, v[k], wo.precision);
            }
            return t + ")";
        };
        // (gAverage of sign*offsets: the sum starts at +0.)
        auto averageOf = [](const std::vector<P3>& o, double sign) {
            P3 sum{0, 0, 0};
            for (const P3& x : o)
                for (std::size_t k = 0; k < 3; ++k) sum[k] += sign * x[k];
            P3 avg;
            for (std::size_t k = 0; k < 3; ++k) avg[k] = sum[k] / static_cast<double>(o.size());
            return avg;
        };
        // (The uniformity check is in OpenFOAM from v2012.)
        const bool uniformOffsets = !io::foundationDialect() && io::esiSince(2012);
        if (uniformOffsets) {
            for (std::size_t p = 0; p < regionPatches.size(); ++p) {
                if (regionPatches[p].type != "mappedWall" || regionPatches[p].cloned) continue;
                const std::vector<P3>& o = offsets[p];
                if (o.empty()) io::refuse(kTool, "an empty coupling patch " + regionPatches[p].name);
                const P3 avg = averageOf(o, 1.0);
                double merge = 0;
                for (const P3& x : o) {
                    const P3 d = sub(x, avg);
                    merge = std::max(merge, d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
                }
                P3 lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
                for (label i = 0; i < rSize[p]; ++i)
                    for (label v : rm.faces[static_cast<std::size_t>(rStart[p] + i)])
                        for (std::size_t k = 0; k < 3; ++k) {
                            lo[k] = std::min(lo[k], rm.pts[static_cast<std::size_t>(v)][k]);
                            hi[k] = std::max(hi[k], rm.pts[static_cast<std::size_t>(v)][k]);
                        }
                double tol = 0;
                for (std::size_t k = 0; k < 3; ++k) {
                    const double c = 10 * 1e-15 * (hi[k] - lo[k]);
                    tol += c * c;
                }
                uniform[p] = merge < tol;
                avgOffset[p] = avg;
            }
            auto logMesh = [&](const std::string& meshName, const std::vector<OutPatch>& list,
                               const std::vector<label>& top, const std::vector<label>& bottom, double sign) {
                for (const std::vector<label>* side : {&top, &bottom})
                    for (label q : *side) {
                        if (q < 0) continue;
                        const OutPatch& op = list[static_cast<std::size_t>(q)];
                        if (op.type != "mappedWall") continue;
                        std::size_t rp = 0;
                        while (rp < regionPatches.size() && regionPatches[rp].name != op.name) ++rp;
                        if (rp == regionPatches.size()) continue;
                        std::cout << "Adding on " << meshName << " coupling patch " << op.name << " with ";
                        if (uniform[rp])
                            std::cout << "uniform offset " << offsetText(averageOf(offsets[rp], sign)) << "\n";
                        else
                            std::cout << "non-uniform offset\n";
                    }
            };
            logMesh(shell, regionPatches, regionTop, regionBottom, 1.0);
            for (std::size_t p = 0; p < regionPatches.size(); ++p)
                if (rSize[p] == 0) std::cout << "Deleting patch " << p << " name:" << regionPatches[p].name << "\n";
            if (adaptMesh) logMesh(regionName, meshPatches, meshTop, meshBottom, -1.0);
        }
        // Drop empty patches and write the region mesh.
        std::vector<io::PatchInfo> rEntries;
        for (std::size_t p = 0; p < regionPatches.size(); ++p) {
            if (rSize[p] == 0) {
                if (!uniformOffsets) std::cout << "Deleting patch " << p << " name:" << regionPatches[p].name << "\n";
                continue;
            }
            rEntries.push_back(entryFor(regionPatches[p], regionName, sampleMode, &offsets[p], wo.precision, wo.binary,
                                        uniform[p] ? &avgOffset[p] : nullptr));
            rm.patchStart.push_back(rStart[p]);
            rm.patchSize.push_back(rSize[p]);
        }
        {
            const fs::path rDir = root / meshInstance / shell / "polyMesh";
            const std::string loc = meshInstance + "/" + shell + "/polyMesh";
            std::cout << "Writing mesh " << shell << " to \"" << meshInstance << "\"\n\n";
            writeMesh(rm, rEntries, nullptr, rDir, loc, wo);
            writeLabels(rDir / "cellToPatchFaceAddressing", "cellToPatchFaceAddressing", loc,
                        "cell to patch face addressing", cellToFace, wo);
            writeLabels(rDir / "faceToPatchFaceAddressing", "faceToPatchFaceAddressing", loc,
                        "front/back face + turning index to patch face addressing", rFaceToFace, wo);
            writeLabels(rDir / "faceToPatchEdgeAddressing", "faceToPatchEdgeAddressing", loc,
                        "side face to patch edge addressing", rFaceToEdge, wo);
            writeLabels(rDir / "pointToPatchPointAddressing", "pointToPatchPointAddressing", loc,
                        "point to patch point addressing", pointToPoint, wo);
        }
        if (io::fileExists((meshDir / "patchFaceCentres").string()))
            io::refuse(kTool, "patchFaceCentres in the mesh (extruded geometric properties)");

        // Baffles in the original mesh.
        if (adaptMesh) {
            // Zone membership per face/cell/point (one zone each, as
            // polyTopoChange holds them).
            for (const auto* zl : {&extras.cellZones, &extras.pointZones, &extras.faceZones}) {
                std::set<label> seen;
                for (const io::Zone& z : *zl)
                    for (label l : z.labels)
                        if (!seen.insert(l).second)
                            io::refuse(kTool, "an element in more than one zone (zone " + z.name + ") with adaptMesh");
            }
            TopoFaces mt;
            std::vector<label> fZone(static_cast<std::size_t>(nMeshFaces), -1);
            std::vector<char> fZoneFlip(static_cast<std::size_t>(nMeshFaces), 0);
            for (std::size_t z = 0; z < extras.faceZones.size(); ++z) {
                const io::Zone& fz = extras.faceZones[z];
                for (std::size_t j = 0; j < fz.labels.size(); ++j) {
                    fZone[static_cast<std::size_t>(fz.labels[j])] = static_cast<label>(z);
                    fZoneFlip[static_cast<std::size_t>(fz.labels[j])] = j < fz.flipMap.size() && fz.flipMap[j];
                }
            }
            for (label f = 0; f < nMeshFaces; ++f) {
                const std::size_t uf = static_cast<std::size_t>(f);
                mt.add(meshFaces[uf], pm.owner[uf], f < nMeshInternal ? pm.neighbour[uf] : -1, facePatch[uf]);
            }
            for (std::size_t k = 0; k < nF; ++k) {
                const std::size_t f = static_cast<std::size_t>(extrudeMeshFaces[k]);
                const std::size_t z = static_cast<std::size_t>(zoneID[k]);
                if (!zoneFlip[k]) {
                    mt.nei[f] = -1;
                    mt.patch[f] = meshBottom[z];
                    fZone[f] = meshZoneID[z];
                    fZoneFlip[f] = 0;
                } else if (static_cast<label>(f) < nMeshInternal) {
                    mt.faces[f] = reverseFace(meshFaces[f]);
                    mt.own[f] = pm.neighbour[f];
                    mt.nei[f] = -1;
                    mt.patch[f] = meshBottom[z];
                    fZone[f] = meshZoneID[z];
                    fZoneFlip[f] = 0;
                }
            }
            for (std::size_t k = 0; k < nF; ++k) {
                const std::size_t f = static_cast<std::size_t>(extrudeMeshFaces[k]);
                const std::size_t z = static_cast<std::size_t>(zoneID[k]);
                if (!zoneFlip[k]) {
                    if (static_cast<label>(f) < nMeshInternal) {
                        mt.add(reverseFace(meshFaces[f]), pm.neighbour[f], -1, meshTop[z]);
                        fZone.push_back(-1);
                        fZoneFlip.push_back(0);
                    }
                } else {
                    mt.add(meshFaces[f], pm.owner[f], -1, meshTop[z]);
                    fZone.push_back(-1);
                    fZoneFlip.push_back(0);
                }
            }
            std::vector<label> mStart, mSize;
            const std::vector<label> mOrder =
                faceOrder(mt, pm.nCells, static_cast<label>(meshPatches.size()), mStart, mSize);
            OutMesh mm;
            mm.pts = pts;
            mm.nCells = pm.nCells;
            const std::size_t nMF = mt.faces.size();
            mm.faces.resize(nMF);
            mm.own.resize(nMF);
            label nMI = 0;
            for (std::size_t f = 0; f < nMF; ++f) {
                const std::size_t n = static_cast<std::size_t>(mOrder[f]);
                mm.faces[n] = mt.faces[f];
                mm.own[n] = mt.own[f];
                if (mt.nei[f] >= 0) ++nMI;
            }
            mm.nei.resize(static_cast<std::size_t>(nMI));
            for (std::size_t f = 0; f < nMF; ++f)
                if (mt.nei[f] >= 0) mm.nei[static_cast<std::size_t>(mOrder[f])] = mt.nei[f];
            io::MeshExtras zones;
            zones.cellZones = extras.cellZones;
            zones.pointZones = extras.pointZones;
            for (auto* zl : {&zones.cellZones, &zones.pointZones})
                for (io::Zone& z : *zl) std::sort(z.labels.begin(), z.labels.end());
            zones.faceZones = extras.faceZones;
            for (io::Zone& z : zones.faceZones) {
                z.labels.clear();
                z.flipMap.clear();
            }
            {
                std::vector<std::pair<label, std::size_t>> members;
                for (std::size_t f = 0; f < nMF; ++f)
                    if (fZone[f] >= 0) members.emplace_back(mOrder[f], f);
                std::sort(members.begin(), members.end());
                for (const auto& [n, f] : members) {
                    io::Zone& z = zones.faceZones[static_cast<std::size_t>(fZone[f])];
                    z.labels.push_back(n);
                    z.flipMap.push_back(fZoneFlip[f] != 0);
                }
            }
            // mappedWall offsets (the region's, negated), empty patches dropped.
            std::vector<std::vector<P3>> mOffsets(meshPatches.size());
            auto findRegionPatch = [&](const std::string& n) -> std::size_t {
                for (std::size_t p = 0; p < regionPatches.size(); ++p)
                    if (regionPatches[p].name == n) return p;
                return regionPatches.size();
            };
            for (std::size_t z = 0; z < nZones; ++z)
                for (label q : {meshTop[z], meshBottom[z]}) {
                    const std::size_t uq = static_cast<std::size_t>(q);
                    if (meshPatches[uq].type != "mappedWall") continue;
                    const std::size_t rp = findRegionPatch(meshPatches[uq].name);
                    if (rp == regionPatches.size()) continue;
                    mOffsets[uq].clear();
                    for (const P3& o : offsets[rp]) mOffsets[uq].push_back(scale(-1.0, o));
                }
            std::vector<io::PatchInfo> mEntries;
            for (std::size_t p = 0; p < meshPatches.size(); ++p) {
                if (mSize[p] == 0) {
                    std::cout << "Deleting patch " << p << " name:" << meshPatches[p].name << "\n";
                    continue;
                }
                std::size_t rp = 0;
                while (rp < regionPatches.size() && regionPatches[rp].name != meshPatches[p].name) ++rp;
                const bool uni = rp < regionPatches.size() && uniform[rp] && meshPatches[p].type == "mappedWall" &&
                                 !meshPatches[p].cloned;
                const P3 mAvg = uni ? averageOf(offsets[rp], -1.0) : P3{0, 0, 0};
                mEntries.push_back(entryFor(meshPatches[p], shell, sampleMode, &mOffsets[p], wo.precision, wo.binary,
                                            uni ? &mAvg : nullptr));
                mm.patchStart.push_back(mStart[p]);
                mm.patchSize.push_back(mSize[p]);
            }
            const fs::path mDir = root / meshInstance / regionDir / "polyMesh";
            const std::string loc = (fs::path(meshInstance) / regionDir / "polyMesh").string();
            std::cout << "Writing mesh " << regionName << " to \"" << meshInstance << "\"\n\n";
            writeMesh(mm, mEntries, &zones, mDir, loc, wo);
        }
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela extrudeToRegionMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
