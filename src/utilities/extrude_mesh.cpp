// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela extrudeMesh`: OpenFOAM v1912's extrudeMesh (system/extrudeMeshDict)
// for `constructFrom patch`, matched black-box:
//  - the faces of the source patches are extruded into nLayers cells each
//    (cell = face * nLayers + layer); the points are the patch points in
//    order of first use, then for each of them its layers 1..nLayers;
//  - internal faces (layer tops and sides between neighbouring patch faces)
//    are in upper-triangular order;
//  - the patches are the source mesh's: the original faces (reversed) go
//    to exposedPatchName, the last layer's faces to the face's own patch,
//    and the side faces of an edge to the patch of the source mesh's other
//    boundary face on that edge.
#include "vela/utilities/extrude_mesh.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <functional>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <tuple>

#include "vela/io/case.hpp"
#include "vela/io/lexer.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/geometry.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "extrudeMesh";
constexpr double kPi = 3.14159265358979323846;

struct D3 {
    double x = 0, y = 0, z = 0;
};
D3 operator+(D3 a, D3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
D3 operator-(D3 a, D3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
D3 operator*(double s, D3 a) { return {s * a.x, s * a.y, s * a.z}; }
double dot(D3 a, D3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
D3 cross(D3 a, D3 b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
double mag(D3 a) { return std::sqrt(dot(a, a)); }
D3 unit(D3 a) {
    const double m = mag(a);
    return m > 0 ? (1 / m) * a : a;
}

// Area vector of a polygon, as OpenFOAM computes it (triangles about the
// average point; a triangle directly).
D3 areaVector(const std::vector<D3>& p) {
    if (p.size() == 3) return 0.5 * cross(p[1] - p[0], p[2] - p[0]);
    D3 c;
    for (const D3& q : p) c = c + q;
    c = (1.0 / static_cast<double>(p.size())) * c;
    D3 a;
    for (std::size_t i = 0; i < p.size(); ++i) a = a + cross(p[i] - c, p[(i + 1) % p.size()] - c);
    return 0.5 * a;
}

}  // namespace

int runExtrudeMesh(const std::vector<std::string>& argv) {
    std::string caseDir = ".", dictPath;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-dict" && i + 1 < argv.size()) {
                dictPath = argv[++i];
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela extrudeMesh [-case <dir>] [-dict <file>]\n"
                             "Extrude the faces of patches of another case into layers of cells\n"
                             "(system/extrudeMeshDict), as OpenFOAM's extrudeMesh does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela extrudeMesh -help)");
            }
        }
        const fs::path root(caseDir);
        if (dictPath.empty())
            dictPath = (root / "system" / "extrudeMeshDict").string();
        else if (fs::path(dictPath).is_relative())
            dictPath = (root / dictPath).string();
        io::ParseOptions po;
        po.caseDir = caseDir;
        const io::Dictionary dict = io::readDictionary(dictPath, po);

        const std::string from = dict.get<std::string>("constructFrom");
        if (from != "patch") io::refuse(kTool, "constructFrom " + from);
        if (dict.getOrDefault<bool>("mergeFaces", false)) io::refuse(kTool, "mergeFaces true");
        if (dict.getOrDefault<double>("mergeTol", 0.0) != 0) io::refuse(kTool, "mergeTol other than 0");
        std::string src = dict.get<std::string>("sourceCase");
        if (src == "$FOAM_CASE" || src == "${FOAM_CASE}") src = caseDir;
        if (fs::path(src).is_relative()) src = (root / src).string();
        // The mesh is written in the case's format but at the source case's
        // writePrecision (points too: no 10-digit minimum).
        io::WriteOptions wo = io::readControlDict(caseDir).writeOptions();
        wo.precision = io::readControlDict(src).writeOptions().precision;
        wo.pointsMinPrecision = 0;
        const auto sourcePatches = dict.get<std::vector<std::string>>("sourcePatches");
        const std::string exposed = dict.get<std::string>("exposedPatchName");
        const bool flip = dict.getOrDefault<bool>("flipNormals", false);
        const std::string model = dict.get<std::string>("extrudeModel");
        // The model's coefficients: <model>Coeffs (sectorCoeffs for wedge), else
        // the dictionary itself.
        const std::string coeffsName = (model == "wedge" ? std::string("sector") : model) + "Coeffs";
        const io::Dictionary* coeffsPtr = dict.findDict(coeffsName);
        const io::Dictionary& coeffs = coeffsPtr ? *coeffsPtr : dict;
        // The wedge model always makes one layer.
        const label nLayers = model == "wedge" ? 1 : dict.getOrDefault<label>("nLayers", 1);
        const double ratio = dict.getOrDefault<double>("expansionRatio", 1.0);

        std::cout << "Create time\n\nCreate mesh for time = 0\n\nSelecting extrudeModel " << model << "\n";
        io::MeshExtras extras;
        const std::string srcMeshDir = io::polyMeshDir(src);
        const PolyMesh mesh = io::readPolyMesh(srcMeshDir, &extras);
        // Points in double precision (Vec3 may be single).
        std::vector<D3> pts;
        {
            std::string resolved;
            io::Lexer lx(io::readFileContents((fs::path(srcMeshDir) / "points").string(), &resolved), resolved);
            io::FileHeader h;
            if (!io::readHeader(lx, h)) lx.error("missing FoamFile header");
            const std::vector<double> xyz = lx.readScalarList(3);
            for (std::size_t i = 0; i + 2 < xyz.size(); i += 3) pts.push_back({xyz[i], xyz[i + 1], xyz[i + 2]});
        }
        auto patchIndex = [&](const std::string& n) -> label {
            for (std::size_t p = 0; p < mesh.patches.size(); ++p)
                if (mesh.patches[p].name == n) return static_cast<label>(p);
            return -1;
        };
        const label exposedPatch = patchIndex(exposed);
        if (exposedPatch < 0) throw std::runtime_error("Cannot find patch " + exposed + " in the source mesh.");

        // The extruded faces, their source patches and local points.
        std::vector<label> faces, facePatch;
        for (const std::string& sp : sourcePatches) {
            const label p = patchIndex(sp);
            if (p < 0) throw std::runtime_error("Cannot find patch " + sp + " in the source mesh.");
            for (label i = 0; i < mesh.patches[static_cast<std::size_t>(p)].size; ++i) {
                faces.push_back(mesh.patches[static_cast<std::size_t>(p)].start + i);
                facePatch.push_back(p);
            }
        }
        const std::size_t nF = faces.size();
        std::map<label, label> localOf;
        std::vector<label> localPoints;
        std::vector<std::vector<label>> lf(nF);  // faces in local points
        for (std::size_t f = 0; f < nF; ++f) {
            const label* v = mesh.face(faces[f]);
            std::vector<label> gv(v, v + mesh.faceSize(faces[f]));
            if (flip) std::reverse(gv.begin() + 1, gv.end());
            for (label g : gv) {
                auto [it, added] = localOf.emplace(g, static_cast<label>(localPoints.size()));
                if (added) localPoints.push_back(g);
                lf[f].push_back(it->second);
            }
        }
        const std::size_t nP = localPoints.size();
        // Point normals: the normalised sum of the unit face normals.
        std::vector<D3> normals(nP);
        for (std::size_t f = 0; f < nF; ++f) {
            std::vector<D3> fp;
            for (label q : lf[f]) fp.push_back(pts[static_cast<std::size_t>(localPoints[static_cast<std::size_t>(q)])]);
            const D3 n = unit(areaVector(fp));
            for (label q : lf[f]) normals[static_cast<std::size_t>(q)] = normals[static_cast<std::size_t>(q)] + n;
        }
        for (D3& n : normals) n = unit(n);

        // The layers' points.
        std::vector<D3> outPts(nP);
        for (std::size_t i = 0; i < nP; ++i) outPts[i] = pts[static_cast<std::size_t>(localPoints[i])];
        std::function<D3(const D3&, const D3&, label)> layerPoint;
        auto sumThickness = [&](label k) {
            if (ratio == 1) return static_cast<double>(k) / static_cast<double>(nLayers);
            return (1 - std::pow(ratio, static_cast<double>(k))) / (1 - std::pow(ratio, static_cast<double>(nLayers)));
        };
        if (model == "linearNormal") {
            const double t = coeffs.get<double>("thickness");
            layerPoint = [&, t](const D3& p, const D3& n, label k) { return p + (t * sumThickness(k)) * n; };
        } else if (model == "linearDirection") {
            const Vec3 d = coeffs.get<Vec3>("direction");
            const D3 dir = unit({d.x, d.y, d.z});
            const double t = coeffs.get<double>("thickness");
            layerPoint = [&, t, dir](const D3& p, const D3&, label k) { return p + (t * sumThickness(k)) * dir; };
        } else if (model == "wedge") {
            // Points first lose their normal component, then turn about the
            // axis by -angle/2 (layer 0) and angle/2 (layer 1).
            const Vec3 o = coeffs.get<Vec3>("point"), ax = coeffs.get<Vec3>("axis");
            const D3 origin{o.x, o.y, o.z}, axis = unit({ax.x, ax.y, ax.z});
            const double angle = coeffs.get<double>("angle") * M_PI / 180.0;
            for (const D3& n : normals)
                if (std::abs(n.x * axis.x + n.y * axis.y + n.z * axis.z) > 1e-6)
                    io::refuse(kTool, "a wedge whose patch is not parallel to the axis");
            layerPoint = [&, origin, axis, angle](const D3& p, const D3& n, label k) {
                // (The normal component is taken about the global origin, not
                // about `point`.)
                D3 d = p - (p.x * n.x + p.y * n.y + p.z * n.z) * n - origin;
                const double th = -0.5 * angle + angle * sumThickness(k);
                // Rodrigues rotation of d about axis by th.
                const double c = std::cos(th), sn = std::sin(th);
                const D3 kxd{axis.y * d.z - axis.z * d.y, axis.z * d.x - axis.x * d.z, axis.x * d.y - axis.y * d.x};
                const double kd = axis.x * d.x + axis.y * d.y + axis.z * d.z;
                return origin + c * d + sn * kxd + (kd * (1 - c)) * axis;
            };
        } else {
            io::refuse(kTool, "extrudeModel " + model);
        }
        std::cout << "Extruding patches " << sourcePatches.size() << " on mesh \"" << src << "\"\n";
        for (std::size_t i = 0; i < nP; ++i)
            for (label k = 1; k <= nLayers; ++k) outPts.push_back(layerPoint(outPts[i], normals[i], k));
        if (model == "wedge") {
            for (std::size_t i = 0; i < nP; ++i) outPts[i] = layerPoint(outPts[i], normals[i], 0);
            // OpenFOAM then collapses edges shorter than a fraction of the
            // bounding box (points on the axis): refuse such meshes.
            D3 lo = outPts[0], hi = outPts[0];
            for (const D3& q : outPts) {
                lo = {std::min(lo.x, q.x), std::min(lo.y, q.y), std::min(lo.z, q.z)};
                hi = {std::max(hi.x, q.x), std::max(hi.y, q.y), std::max(hi.z, q.z)};
            }
            const double tol = 1e-4 * mag(hi - lo);
            for (std::size_t i = 0; i < nP; ++i)
                for (label k = 0; k < nLayers; ++k)
                    if (mag(outPts[static_cast<std::size_t>(k == 0 ? static_cast<label>(i) : static_cast<label>(nP) + static_cast<label>(i) * nLayers + k - 1)] -
                            outPts[static_cast<std::size_t>(static_cast<label>(nP) + static_cast<label>(i) * nLayers + k)]) < tol)
                        io::refuse(kTool, "a wedge with points on its axis (OpenFOAM collapses those edges)");
        }
        auto P = [&](label local, label layer) -> label {
            return layer == 0 ? local
                              : static_cast<label>(nP) + local * nLayers + (layer - 1);
        };
        auto C = [&](std::size_t f, label layer) { return static_cast<label>(f) * nLayers + layer; };

        // Patch edges: (a, b) sorted -> faces using it (with a -> b in face order).
        std::map<std::pair<label, label>, std::vector<std::tuple<std::size_t, label, label>>> edges;
        for (std::size_t f = 0; f < nF; ++f)
            for (std::size_t k = 0; k < lf[f].size(); ++k) {
                const label a = lf[f][k], b = lf[f][(k + 1) % lf[f].size()];
                edges[{std::min(a, b), std::max(a, b)}].emplace_back(f, a, b);
            }
        // Other boundary faces of the source mesh by edge (global points).
        std::map<std::pair<label, label>, label> edgePatch;
        {
            std::vector<bool> extruded(static_cast<std::size_t>(mesh.nFaces()), false);
            for (label f : faces) extruded[static_cast<std::size_t>(f)] = true;
            for (std::size_t p = 0; p < mesh.patches.size(); ++p)
                for (label i = 0; i < mesh.patches[p].size; ++i) {
                    const label f = mesh.patches[p].start + i;
                    if (extruded[static_cast<std::size_t>(f)]) continue;
                    const label* v = mesh.face(f);
                    const label n = mesh.faceSize(f);
                    for (label k = 0; k < n; ++k) {
                        const label a = v[k], b = v[(k + 1) % n];
                        edgePatch.emplace(std::make_pair(std::min(a, b), std::max(a, b)), static_cast<label>(p));
                    }
                }
        }

        // Source faces (not extruded) by edge: side faces take their face zone.
        std::map<std::pair<label, label>, std::vector<label>> edgeFaces;
        {
            std::vector<bool> extruded(static_cast<std::size_t>(mesh.nFaces()), false);
            for (label f : faces) extruded[static_cast<std::size_t>(f)] = true;
            for (label f = 0; f < mesh.nFaces(); ++f) {
                if (extruded[static_cast<std::size_t>(f)]) continue;
                const label* v = mesh.face(f);
                const label n = mesh.faceSize(f);
                for (label k = 0; k < n; ++k) {
                    const label a = v[k], b = v[(k + 1) % n];
                    edgeFaces[{std::min(a, b), std::max(a, b)}].push_back(f);
                }
            }
        }
        std::vector<bool> zoned(static_cast<std::size_t>(mesh.nFaces()), false);
        for (const io::Zone& z : extras.faceZones)
            for (label f : z.labels) zoned[static_cast<std::size_t>(f)] = true;
        // The source face a side face on local edge (a, b) takes its zone from:
        // the one non-extruded face on that edge (none when there are several).
        auto sideSource = [&](label a, label b) -> label {
            const label ga = localPoints[static_cast<std::size_t>(a)], gb = localPoints[static_cast<std::size_t>(b)];
            const auto it = edgeFaces.find({std::min(ga, gb), std::max(ga, gb)});
            if (it == edgeFaces.end()) return -1;
            if (it->second.size() == 1) return it->second[0];
            for (label f : it->second)
                if (zoned[static_cast<std::size_t>(f)])
                    io::refuse(kTool, "a face zone on an edge shared by several faces next to the extruded patches");
            return -1;
        };
        struct OutFace {
            label owner, neighbour;
            std::vector<label> v;
            label source = -1;  // source face whose face zone this face takes
            bool toggle = false;  // its zone flip is the source face's flip toggled
        };
        // Side faces: toggled when the source face's owner is not the cell
        // under the side face's owner, and again for flipNormals.
        auto sideToggle = [&](label sf, std::size_t f) {
            return sf >= 0 && ((mesh.owner[static_cast<std::size_t>(sf)] !=
                                mesh.owner[static_cast<std::size_t>(faces[f])]) != flip);
        };
        std::vector<OutFace> internal;
        std::vector<std::vector<OutFace>> byPatch(mesh.patches.size());
        auto quad = [&](label a, label b, label k) {
            return std::vector<label>{P(a, k), P(b, k), P(b, k + 1), P(a, k + 1)};
        };
        for (std::size_t f = 0; f < nF; ++f) {
            for (label k = 0; k + 1 < nLayers; ++k) {
                std::vector<label> v;
                for (label q : lf[f]) v.push_back(P(q, k + 1));
                internal.push_back({C(f, k), C(f, k + 1), v});
            }
        }
        for (const auto& [key, users] : edges) {
            if (users.size() > 2) io::refuse(kTool, "an edge shared by more than two extruded faces");
            if (users.size() == 2) {
                auto u0 = users[0], u1 = users[1];
                if (std::get<0>(u1) < std::get<0>(u0)) std::swap(u0, u1);
                const auto [f1, a, b] = u0;
                const std::size_t f2 = std::get<0>(u1);
                const label sf = sideSource(a, b);
                const bool t = sideToggle(sf, f1);
                for (label k = 0; k < nLayers; ++k) internal.push_back({C(f1, k), C(f2, k), quad(a, b, k), sf, t});
            }
        }
        std::sort(internal.begin(), internal.end(), [](const OutFace& x, const OutFace& y) {
            return std::tie(x.owner, x.neighbour) < std::tie(y.owner, y.neighbour);
        });
        // Boundary faces.
        for (std::size_t f = 0; f < nF; ++f) {
            std::vector<label> top;
            for (label q : lf[f]) top.push_back(P(q, nLayers));
            byPatch[static_cast<std::size_t>(facePatch[f])].push_back({C(f, nLayers - 1), -1, top, faces[f]});
        }
        for (std::size_t f = 0; f < nF; ++f) {
            std::vector<label> bottom{lf[f][0]};
            for (std::size_t k = lf[f].size() - 1; k > 0; --k) bottom.push_back(lf[f][k]);
            byPatch[static_cast<std::size_t>(exposedPatch)].push_back({C(f, 0), -1, bottom, faces[f], true});
        }
        for (std::size_t f = 0; f < nF; ++f)
            for (std::size_t e = 0; e < lf[f].size(); ++e) {
                const label a = lf[f][e], b = lf[f][(e + 1) % lf[f].size()];
                if (edges.at({std::min(a, b), std::max(a, b)}).size() != 1) continue;
                const label ga = localPoints[static_cast<std::size_t>(a)], gb = localPoints[static_cast<std::size_t>(b)];
                const auto it = edgePatch.find({std::min(ga, gb), std::max(ga, gb)});
                if (it == edgePatch.end()) throw std::runtime_error("open edge of the extruded patches");
                const label sf = sideSource(a, b);
                const bool t = sideToggle(sf, f);
                for (label k = 0; k < nLayers; ++k)
                    byPatch[static_cast<std::size_t>(it->second)].push_back({C(f, k), -1, quad(a, b, k), sf, t});
            }

        PolyMesh out;
        out.nCells = static_cast<label>(nF) * nLayers;
        for (const D3& p : outPts)
            out.points.emplace_back(static_cast<scalar>(p.x), static_cast<scalar>(p.y), static_cast<scalar>(p.z));
        out.faceOffsets.push_back(0);
        std::vector<std::pair<label, bool>> outSource;
        auto add = [&](const OutFace& of) {
            outSource.emplace_back(of.source, of.toggle);
            out.faceVertices.insert(out.faceVertices.end(), of.v.begin(), of.v.end());
            out.faceOffsets.push_back(static_cast<label>(out.faceVertices.size()));
            out.owner.push_back(of.owner);
            if (of.neighbour >= 0) out.neighbour.push_back(of.neighbour);
        };
        for (const OutFace& of : internal) add(of);
        io::MeshExtras ox;
        for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
            Patch np = mesh.patches[p];
            np.start = out.nFaces();
            np.size = static_cast<label>(byPatch[p].size());
            for (const OutFace& of : byPatch[p]) add(of);
            io::PatchInfo info = extras.patches[p];
            const bool extrudedSide = static_cast<label>(p) == exposedPatch ||
                                      std::find(facePatch.begin(), facePatch.end(), static_cast<label>(p)) != facePatch.end();
            if (model == "wedge" && extrudedSide) {
                // The wedge's two sides become plain wedge patches.
                np.type = "wedge";
                info = io::PatchInfo{};
                info.name = np.name;
                info.type = "wedge";
                info.dict.setText("type", "wedge");
                info.dict.setText("inGroups", "1(wedge)");
            }
            out.patches.push_back(np);
            ox.patches.push_back(info);
        }
        // Zones. Cells take the zones of their source face's owner cell, the
        // layers of a point that of the point; faces that of their source face
        // (tops and bottoms: the extruded face; sides: the one other face on the
        // edge), with the flip rules above (bottoms toggle). Labels sorted.
        for (const io::Zone& z : extras.cellZones) {
            std::vector<bool> in(static_cast<std::size_t>(mesh.nCells), false);
            for (label c : z.labels) in[static_cast<std::size_t>(c)] = true;
            io::Zone nz{z.name, z.type, {}, {}};
            for (std::size_t f = 0; f < nF; ++f)
                if (in[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(faces[f])])])
                    for (label k = 0; k < nLayers; ++k) nz.labels.push_back(C(f, k));
            std::sort(nz.labels.begin(), nz.labels.end());
            ox.cellZones.push_back(std::move(nz));
        }
        for (const io::Zone& z : extras.pointZones) {
            std::set<label> in(z.labels.begin(), z.labels.end());
            io::Zone nz{z.name, z.type, {}, {}};
            for (std::size_t i = 0; i < nP; ++i)
                if (in.count(localPoints[i])) {
                    nz.labels.push_back(static_cast<label>(i));
                    for (label k = 1; k <= nLayers; ++k) nz.labels.push_back(P(static_cast<label>(i), k));
                }
            std::sort(nz.labels.begin(), nz.labels.end());
            ox.pointZones.push_back(std::move(nz));
        }
        {
            std::vector<std::pair<label, bool>> zoneOf(static_cast<std::size_t>(mesh.nFaces()), {-1, false});
            for (std::size_t zi = 0; zi < extras.faceZones.size(); ++zi) {
                const io::Zone& z = extras.faceZones[zi];
                for (std::size_t i = 0; i < z.labels.size(); ++i)
                    zoneOf[static_cast<std::size_t>(z.labels[i])] = {static_cast<label>(zi),
                                                                     i < z.flipMap.size() && z.flipMap[i]};
                ox.faceZones.push_back({z.name, z.type, {}, {}});
            }
            for (label f = 0; f < out.nFaces(); ++f) {
                const auto [sf, toggle] = outSource[static_cast<std::size_t>(f)];
                if (sf < 0) continue;
                const auto [zi, fl] = zoneOf[static_cast<std::size_t>(sf)];
                if (zi < 0) continue;
                io::Zone& nz = ox.faceZones[static_cast<std::size_t>(zi)];
                nz.labels.push_back(f);
                nz.flipMap.push_back(fl != toggle);
            }
        }
        const fs::path outDir = root / "constant" / "polyMesh";
        std::cout << "Writing mesh to \"" << outDir.string() << "\"\n\nEnd\n";
        io::writePolyMesh(out, outDir.string(), wo, &ox, "constant/polyMesh");
        if (ox.cellZones.empty())
            io::writeZones({}, (outDir / "cellZones").string(), "regIOobject", "cellLabels", wo, "constant/polyMesh");
        if (ox.faceZones.empty())
            io::writeZones({}, (outDir / "faceZones").string(), "regIOobject", "faceLabels", wo, "constant/polyMesh");
        if (ox.pointZones.empty())
            io::writeZones({}, (outDir / "pointZones").string(), "regIOobject", "pointLabels", wo, "constant/polyMesh");
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela extrudeMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
