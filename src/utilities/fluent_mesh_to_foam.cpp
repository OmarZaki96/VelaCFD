// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela fluentMeshToFoam`: converts an ASCII Fluent mesh (.msh) as OpenFOAM
// v1912's fluentMeshToFoam does.
//
// Reading (v1912's lexer, for well-formed files): sections are "(<index>"
// at the top level. 2 = grid dimension; 10/13/12 = points/faces/cells,
// whose header "(0 1 n ...)" declares the count and "(zone start end type
// [elementType|ND])" opens a group (hexadecimal, except a point group's
// number of components); 39/45 = zone names "(id type name)" with a
// DECIMAL id; everything else (comments, headers, periodic and tree
// sections) is skipped by bracket counting. Faces are "[n] v0 v1 .. c0 c1"
// lines: the first cell read is OpenFOAM's neighbour, the second its owner
// (-1 on the boundary). Binary sections (20xx, 30xx) are refused.
//
// Conversion:
//  - cell faces: all faces a cell owns, then all it neighbours, in face
//    order; 3-D shapes are recognised by matching the model faces (tet
//    0 1 2 3, hex 0 2 4 3 5 1, pyramid 0 1 2 3 4, prism 0 2 3 4 1) onto the
//    cell's faces seen from outside (the owner's as written, the
//    neighbour's reversed): the first face of the right size fixes its
//    points, each next model face takes the first unused face of that size
//    that, in some rotation, agrees with the points fixed so far in at least
//    two places;
//  - 2-D meshes are extruded in -z (front plane at +t/2, back at -t/2; t
//    from -2D or 2% of the bounding-box diagonal) into prisms and hexahedra
//    with v1912's edge-chaining rules, plus an empty frontAndBackPlanes
//    patch;
//  - boundary faces are turned round, the mesh is built from the shapes
//    (shape_mesh.hpp), then each face zone becomes a patch (by type:
//    patch, wall, symmetry) unless its type is internal or its first face
//    is an internal face; leftover boundary faces go to default_wall;
//  - -writeSets: a faceSet per face zone, a cellSet per cell zone (when
//    there is more than one); -writeZones: per cell zone a cellZone and a
//    faceZone of the faces between its cells, plus
//    polyMesh/boundaryAdjacentCellZones (when more than one cell zone).
#include "vela/utilities/fluent_mesh_to_foam.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>

#include "fluent_reader.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"
#include "vela/utilities/shape_mesh.hpp"

namespace fs = std::filesystem;

namespace vela::utilities {

namespace {

using fluent::Face;
using fluent::Fluent;
using fluent::Group;

[[noreturn]] void fail(const std::string& msg) { throw std::runtime_error("fluentMeshToFoam: " + msg); }

Face reversed(const Face& f) { return Face(f.rbegin(), f.rend()); }

// The cell's faces seen from outside it.
std::vector<Face> localFaces(label cell, const std::vector<label>& faceLabels, const Fluent& m) {
    std::vector<Face> out;
    for (label fl : faceLabels) {
        const auto fi = static_cast<std::size_t>(fl);
        if (m.owner[fi] == cell)
            out.push_back(m.faces[fi]);
        else if (m.neighbour[fi] == cell)
            out.push_back(reversed(m.faces[fi]));
        else
            fail("face " + std::to_string(fl) + " does not belong to cell " + std::to_string(cell));
    }
    return out;
}

CellShape shape3D(label cell, const std::vector<label>& faceLabels, const Fluent& m, label type) {
    static const int order[7][6] = {{-1, -1, -1, -1, -1, -1}, {-1, -1, -1, -1, -1, -1}, {0, 1, 2, 3, -1, -1},
                                    {-1, -1, -1, -1, -1, -1}, {0, 2, 4, 3, 5, 1},       {0, 1, 2, 3, 4, -1},
                                    {0, 2, 3, 4, 1, -1}};
    CellShape c;
    c.model = type == 2 ? CellModel::tet : type == 4 ? CellModel::hex : type == 5 ? CellModel::pyr : CellModel::prism;
    const std::size_t nPoints = type == 2 ? 4 : type == 4 ? 8 : type == 5 ? 5 : 6;
    c.v.assign(nPoints, -1);
    // Model faces from a shape whose point i is i.
    CellShape id = c;
    for (std::size_t i = 0; i < nPoints; ++i) id.v[i] = static_cast<label>(i);
    const auto model = shapeFaces(id);
    if (faceLabels.size() != model.size())
        fail("cell " + std::to_string(cell) + " has " + std::to_string(faceLabels.size()) + " faces, its model " +
             std::to_string(model.size()));
    const auto faces = localFaces(cell, faceLabels, m);
    std::vector<bool> used(faces.size(), false);
    const Face& first = model[static_cast<std::size_t>(order[type][0])];
    bool found = false;
    for (std::size_t f = 0; f < faces.size() && !found; ++f)
        if (faces[f].size() == first.size()) {
            found = true;
            used[f] = true;
            for (std::size_t k = 0; k < first.size(); ++k) c.v[static_cast<std::size_t>(first[k])] = faces[f][k];
        }
    if (!found) fail("cell " + std::to_string(cell) + ": cannot find a match for the first model face");
    for (std::size_t mf = 1; mf < model.size(); ++mf) {
        const Face& cur = model[static_cast<std::size_t>(order[type][mf])];
        found = false;
        for (std::size_t f = 0; f < faces.size() && !found; ++f) {
            if (used[f] || faces[f].size() != cur.size()) continue;
            Face lab = faces[f];
            for (std::size_t rot = 0; rot < lab.size(); ++rot) {
                std::size_t nMatched = 0;
                for (std::size_t k = 0; k < lab.size(); ++k)
                    if (c.v[static_cast<std::size_t>(cur[k])] == lab[k]) ++nMatched;
                if (nMatched >= 2) {
                    found = true;
                    for (std::size_t k = 0; k < lab.size(); ++k) c.v[static_cast<std::size_t>(cur[k])] = lab[k];
                    used[f] = true;
                    break;
                }
                std::rotate(lab.begin(), lab.begin() + 1, lab.end());
            }
        }
        if (!found) fail("cell " + std::to_string(cell) + ": cannot find a match for model face " + std::to_string(mf));
    }
    return c;
}

// extrudedTriangleCellShape / extrudedQuadCellShape.
CellShape shape2D(label cell, const std::vector<label>& faceLabels, const Fluent& m, label type, label off,
                  std::vector<Face>& frontAndBack) {
    const std::size_t n = type == 1 ? 3 : 4;
    if (faceLabels.size() != n)
        fail("trying to create a " + std::string(type == 1 ? "triangle" : "quad") + " with " +
             std::to_string(faceLabels.size()) + " faces");
    for (label fl : faceLabels)
        if (m.faces[static_cast<std::size_t>(fl)].size() != 2)
            fail("face " + std::to_string(fl) + " does not have 2 vertices");
    const auto e = localFaces(cell, faceLabels, m);
    const auto ci = static_cast<std::size_t>(cell);
    CellShape c;
    if (type == 1) {
        std::size_t o = 0;
        if (e[0][1] == e[1][0])
            o = 1;
        else if (e[0][1] == e[2][0])
            o = 2;
        else
            fail("problem with edge matching in cell " + std::to_string(cell));
        frontAndBack[2 * ci] = {e[0][0], e[o][1], e[0][1]};
        frontAndBack[2 * ci + 1] = {e[0][0] + off, e[0][1] + off, e[o][1] + off};
        c.model = CellModel::prism;
        c.v = {e[0][0], e[0][1], e[o][1], e[0][0] + off, e[0][1] + off, e[o][1] + off};
        return c;
    }
    std::size_t o = 0;
    for (std::size_t k = 1; k <= 3 && o == 0; ++k)
        if (e[0][0] != e[k][1] && e[0][1] != e[k][0]) o = k;
    if (o == 0) fail("problem with edge matching in cell " + std::to_string(cell));
    frontAndBack[2 * ci] = {e[0][0], e[o][1], e[o][0], e[0][1]};
    frontAndBack[2 * ci + 1] = {e[0][0] + off, e[0][1] + off, e[o][0] + off, e[o][1] + off};
    c.model = CellModel::hex;
    c.v = {e[0][0], e[0][1], e[o][0], e[o][1], e[0][0] + off, e[0][1] + off, e[o][0] + off, e[o][1] + off};
    return c;
}

std::string patchKind(const std::string& t) {
    static const char* inout[] = {"pressure",        "pressure-inlet",  "inlet-vent",  "intake-fan",
                                  "pressure-outlet", "exhaust-fan",     "outlet-vent", "pressure-far-field",
                                  "velocity-inlet",  "mass-flow-inlet", "outflow"};
    for (const char* k : inout)
        if (t == k) return "patch";
    if (t == "wall") return "wall";
    if (t == "symmetry" || t == "axis") return "symmetry";
    for (const char* k : {"interior", "interface", "internal", "solid", "fan", "radiator", "porous-jump", ""})
        if (t == k) return "internal";
    fail("fluent patch type " + t + " not recognised");
}

}  // namespace

int runFluentMeshToFoam(const std::vector<std::string>& argv) {
    std::string caseDir = ".", mshFile;
    double scale = 1, thickness = 0;
    bool haveThickness = false, writeSets = false, writeZones = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            auto value = [&]() -> double {
                if (i + 1 >= argv.size()) fail("option " + s + " needs a value");
                char* end = nullptr;
                const double v = std::strtod(argv[++i].c_str(), &end);
                if (*end) fail("option " + s + ": bad number " + argv[i]);
                return v;
            };
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-scale") {
                scale = value();
            } else if (s == "-2D") {
                thickness = value();
                haveThickness = true;
            } else if (s == "-writeSets") {
                writeSets = true;
            } else if (s == "-writeZones") {
                writeZones = true;
            } else if (s == "-help" || s == "--help") {
                std::cout << "Usage: vela fluentMeshToFoam [-case dir] [-scale factor] [-2D thickness] [-writeSets] "
                             "[-writeZones] <file.msh>\n"
                             "Convert an ASCII Fluent mesh into constant/polyMesh, as OpenFOAM's fluentMeshToFoam "
                             "does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse("fluentMeshToFoam", "option " + s);
            } else if (mshFile.empty()) {
                mshFile = s;
            } else {
                fail("more than one mesh file given");
            }
        }
        if (mshFile.empty()) fail("no mesh file given");
        const io::ControlDict control = io::readControlDict(caseDir);
        Fluent m = fluent::readFluent(mshFile, fluent::ReadOptions{"fluentMeshToFoam"});
        const label nCells = static_cast<label>(m.cellType.size());
        if (nCells == 0) fail("no cells read from " + mshFile);

        static const int nModelFaces[7] = {-1, 3, 4, 4, 6, 5, 5};
        std::vector<std::vector<label>> cellFaces(static_cast<std::size_t>(nCells));
        for (label c = 0; c < nCells; ++c) {
            const label t = m.cellType[static_cast<std::size_t>(c)];
            if (t == 7) io::refuse("fluentMeshToFoam", "polyhedral cells (v1912 converts shapes only)");
            if (t < 1 || t > 6) fail("unrecognised cell shape " + std::to_string(t));
        }
        for (const auto* side : {&m.owner, &m.neighbour})
            for (std::size_t f = 0; f < side->size(); ++f) {
                const label c = (*side)[f];
                if (c < 0) continue;
                if (c >= nCells) fail("face " + std::to_string(f) + " names cell " + std::to_string(c + 1));
                auto& cf = cellFaces[static_cast<std::size_t>(c)];
                if (static_cast<int>(cf.size()) == nModelFaces[m.cellType[static_cast<std::size_t>(c)]])
                    fail("cell " + std::to_string(c) + " has more faces than its shape");
                cf.push_back(static_cast<label>(f));
            }

        std::vector<CellShape> shapes(static_cast<std::size_t>(nCells));
        std::vector<Face> frontAndBack;
        std::cout << "dimension of grid: " << m.dim << "\n";
        if (m.dim == 2) {
            if (!haveThickness) {
                Vec3 lo = m.points.at(0), hi = lo;
                for (const Vec3& p : m.points) {
                    lo = {std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
                    hi = {std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
                }
                const Vec3 d = hi - lo;
                thickness = 0.02 * std::sqrt(d.x * d.x + d.y * d.y + d.z * d.z);
            }
            std::cout << "Grid is 2-D. Extruding in z-direction by: " << thickness << "\n";
            const double z = thickness / 2;
            const auto off = static_cast<label>(m.points.size());
            std::vector<Vec3> pts;
            pts.reserve(2 * m.points.size());
            for (const Vec3& p : m.points) pts.push_back(Vec3(p.x, p.y, z));
            for (const Vec3& p : m.points) pts.push_back(Vec3(p.x, p.y, -z));
            frontAndBack.assign(2 * static_cast<std::size_t>(nCells), Face());
            for (label c = 0; c < nCells; ++c) {
                const label t = m.cellType[static_cast<std::size_t>(c)];
                if (t != 1 && t != 3) fail("2-D cell type " + std::to_string(t));
                shapes[static_cast<std::size_t>(c)] =
                    shape2D(c, cellFaces[static_cast<std::size_t>(c)], m, t, off, frontAndBack);
            }
            for (Face& f : m.faces) {
                if (f.size() != 2) fail("a 2-D face defined with " + std::to_string(f.size()) + " points");
                f = {f[0], f[1], f[1] + off, f[0] + off};
            }
            m.points = std::move(pts);
        } else {
            for (label c = 0; c < nCells; ++c) {
                const label t = m.cellType[static_cast<std::size_t>(c)];
                if (t != 2 && t != 4 && t != 5 && t != 6) fail("unrecognised 3-D cell shape: " + std::to_string(t));
                shapes[static_cast<std::size_t>(c)] = shape3D(c, cellFaces[static_cast<std::size_t>(c)], m, t);
            }
        }
        for (std::size_t f = 0; f < m.faces.size(); ++f)
            if (m.owner[f] == -1) std::reverse(m.faces[f].begin(), m.faces[f].end());
        for (Vec3& p : m.points) p = Vec3(p.x * scale, p.y * scale, p.z * scale);

        PolyMesh mesh = shapeMesh(m.points, shapes, {}, "defaultFaces", "empty", nullptr);
        const label nInt = mesh.nInternalFaces(), nFaces = mesh.nFaces();

        // Patches from the face zones (and frontAndBackPlanes).
        struct NamedFaces {
            std::string name, type;
            std::vector<Face> faces;
        };
        std::vector<NamedFaces> groups;
        for (const Group& g : m.faceGroups) {
            const auto it = m.zones.find(g.zone);
            const std::string type = it != m.zones.end() ? it->second.first : "";
            const std::string name = it != m.zones.end() ? it->second.second : "";
            std::cout << "Creating patch " << groups.size() << " for zone: " << g.zone << " type: " << type
                      << " name: " << name << "\n";
            if (type.empty()) std::cout << "Patch " << g.zone << ": Faces are defined but not created as a zone.\n";
            NamedFaces nf{name, patchKind(type), {}};
            for (label f = g.start - 1; f < g.end; ++f) {
                const Face& face = m.faces.at(static_cast<std::size_t>(f));
                if (face.size() != 3 && face.size() != 4) fail("unrecognised face shape");
                nf.faces.push_back(face);
            }
            groups.push_back(std::move(nf));
        }
        if (m.dim == 2) groups.push_back({"frontAndBackPlanes", "empty", frontAndBack});

        std::vector<std::vector<label>> pointFaces(mesh.points.size());
        for (label f = 0; f < nFaces; ++f)
            for (label k = 0; k < mesh.faceSize(f); ++k)
                pointFaces[static_cast<std::size_t>(mesh.face(f)[k])].push_back(f);
        auto findFace = [](const PolyMesh& pm, const std::vector<std::vector<label>>& pf, const Face& f) {
            for (label mf : pf[static_cast<std::size_t>(f[0])]) {
                const Face cand(pm.face(mf), pm.face(mf) + pm.faceSize(mf));
                if (sameFace(f, cand)) return mf;
            }
            fail("cannot find a single face in the mesh which uses the vertices of a zone face");
        };
        std::vector<label> facePatch(static_cast<std::size_t>(nFaces - nInt), -1);
        std::vector<Patch> newPatches;
        for (const NamedFaces& g : groups) {
            if (g.faces.empty()) continue;
            std::vector<label> meshFaces;
            for (const Face& f : g.faces) meshFaces.push_back(findFace(mesh, pointFaces, f));
            if (g.type != "internal" && meshFaces[0] >= nInt) {
                for (label f : meshFaces) {
                    if (f < nInt) fail("face " + std::to_string(f) + " on new patch " + g.name + " is not external");
                    auto& fp = facePatch[static_cast<std::size_t>(f - nInt)];
                    if (fp != -1) fail("face " + std::to_string(f) + " on new patch " + g.name + " is repatched twice");
                    fp = static_cast<label>(newPatches.size());
                }
                std::cout << "Adding new patch " << g.name << " of type " << g.type << " as patch " << newPatches.size()
                          << "\n";
                Patch p;
                p.name = g.name;
                p.type = g.type;
                newPatches.push_back(p);
            } else {
                std::cout << "Patch " << g.name
                          << " is internal to the mesh  and is not being added to the boundary.\n";
            }
        }
        {
            std::size_t nDefault = 0;
            for (label& fp : facePatch)
                if (fp == -1) {
                    fp = static_cast<label>(newPatches.size());
                    ++nDefault;
                }
            if (nDefault) {
                std::cout << "--> Warning: fluent mesh has " << nDefault
                          << " undefined boundary faces. Adding undefined faces to new patch `default_wall`\n";
                Patch p;
                p.name = "default_wall";
                p.type = "wall";
                newPatches.push_back(p);
            }
        }
        PolyMesh out = repatchBoundary(mesh, facePatch, newPatches, false);

        const std::string outDir = io::polyMeshDir(caseDir);
        const std::string location = "constant/polyMesh";
        io::WriteOptions wo = control.writeOptions();
        wo.precision = std::max(10, wo.precision > 0 ? wo.precision : 6);
        removeMeshFiles(outDir);
        const std::string setsDir = (fs::path(outDir) / "sets").string();

        std::vector<std::vector<label>> outPointFaces(out.points.size());
        for (label f = 0; f < out.nFaces(); ++f)
            for (label k = 0; k < out.faceSize(f); ++k)
                outPointFaces[static_cast<std::size_t>(out.face(f)[k])].push_back(f);
        if (writeSets)
            for (const NamedFaces& g : groups) {
                std::vector<label> labels;
                for (const Face& f : g.faces) labels.push_back(findFace(out, outPointFaces, f));
                std::cout << "Writing patch " << g.name << " of size " << g.faces.size() << " to faceSet\n";
                // A zone without a name section: v1912 cannot write the set
                // (its file name is the sets directory) and goes on.
                if (!g.name.empty()) writeMeshSet(setsDir, "faceSet", g.name, labels, wo, location);
            }

        io::MeshExtras ox;
        // Patches made by polyPatch::New: wall and constraint types carry
        // their type as group, written as a plain list.
        for (const Patch& p : out.patches) {
            io::PatchInfo info;
            info.name = p.name;
            info.type = p.type;
            info.dict.setText("type", p.type);
            if (p.type != "patch") info.dict.setText("inGroups", "1(" + p.type + ")");
            ox.patches.push_back(std::move(info));
        }
        const bool zones = writeZones && m.cellGroups.size() > 1;
        if (zones) {
            std::vector<std::vector<std::string>> adjacent;
            for (const Patch& p : out.patches) adjacent.push_back({p.name});
            for (const Group& g : m.cellGroups) {
                const auto it = m.zones.find(g.zone);
                const std::string name = it != m.zones.end() ? it->second.second : "";
                std::vector<bool> inZone(static_cast<std::size_t>(nCells), false);
                io::Zone cz;
                cz.name = name;
                cz.type = "cellZone";
                for (label c = g.start - 1; c < g.end; ++c) {
                    cz.labels.push_back(c);
                    inZone[static_cast<std::size_t>(c)] = true;
                }
                io::Zone fz;
                fz.name = name;
                fz.type = "faceZone";
                for (label f = 0; f < out.nInternalFaces(); ++f)
                    if (inZone[static_cast<std::size_t>(out.owner[static_cast<std::size_t>(f)])] &&
                        inZone[static_cast<std::size_t>(out.neighbour[static_cast<std::size_t>(f)])])
                        fz.labels.push_back(f);
                fz.flipMap.assign(fz.labels.size(), false);
                for (std::size_t p = 0; p < out.patches.size(); ++p) {
                    const Patch& pp = out.patches[p];
                    for (label f = pp.start; f < pp.start + pp.size; ++f)
                        if (inZone[static_cast<std::size_t>(out.owner[static_cast<std::size_t>(f)])]) {
                            adjacent[p].push_back(name);
                            break;
                        }
                }
                ox.cellZones.push_back(std::move(cz));
                ox.faceZones.push_back(std::move(fz));
            }
            std::string s;
            for (const auto& l : adjacent) {
                for (const auto& w : l) s += w + " ";
                s += "\n";
            }
            io::writeFileContents((fs::path(outDir) / "boundaryAdjacentCellZones").string(), s, false);
        }
        std::cout << "\nWriting mesh... to \"" << location << "\"  done.\n";
        io::writePolyMesh(out, outDir, wo, &ox, location);
        if (ox.cellZones.empty())
            io::writeZones({}, (fs::path(outDir) / "cellZones").string(), "regIOobject", "cellLabels", wo, location);
        if (ox.faceZones.empty())
            io::writeZones({}, (fs::path(outDir) / "faceZones").string(), "regIOobject", "faceLabels", wo, location);
        io::writeZones({}, (fs::path(outDir) / "pointZones").string(), "regIOobject", "pointLabels", wo, location);
        if (writeSets) {
            if (m.cellGroups.size() > 1) {
                std::cout << "Writing cell sets\n";
                for (const Group& g : m.cellGroups) {
                    const auto it = m.zones.find(g.zone);
                    std::vector<label> labels;
                    for (label c = g.start - 1; c <= g.end - 1; ++c) labels.push_back(c);
                    writeMeshSet(setsDir, "cellSet", it != m.zones.end() ? it->second.second : "", labels, wo,
                                 location);
                }
            } else {
                std::cout << "Only one cell group: no set written\n";
            }
        }
        std::cout << "\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela fluentMeshToFoam):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
