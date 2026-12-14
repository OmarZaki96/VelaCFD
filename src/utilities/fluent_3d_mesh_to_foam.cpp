// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela fluent3DMeshToFoam`: converts a 3-D ASCII Fluent mesh face by face,
// as OpenFOAM v1912's fluent3DMeshToFoam does:
//  - faces whose owner is missing (boundary faces, written with the cell on
//    the "neighbour" side) or larger than the neighbour are flipped (first
//    point kept, the rest reversed; not with -cubit) and their cells
//    swapped; such faces are marked flipped in face zones;
//  - each face group with a zone section becomes a patch when its FIRST
//    face is a boundary face or its type is wall or fan, a faceZone
//    otherwise (interior zones too), unless -ignoreFaceGroups names it; a
//    boundary group without a zone section becomes patch FaceGroup<id>;
//  - patch types: wall -> wall, symmetry/axis -> symmetry, every other type
//    -> patch; names made unique with _1, _2, ...; each cell group whose
//    name is not in -ignoreCellGroups becomes a cellZone;
//  - an internal group that is a patch (a baffle) gets the face once for
//    each side;
//  - the mesh is assembled like polyTopoChange: faces added as faceZone
//    faces, patch faces, then the remaining internal faces; internal faces
//    numbered cell by cell in increasing neighbour order (ties in order of
//    addition), patch faces patch by patch in order of addition. All points
//    are kept, scaled by -scale.
// Refused: hanging nodes (face trees), fan zones (OpenFOAM's oldCyclic) and
// binary sections.
#include "vela/utilities/fluent_3d_mesh_to_foam.hpp"

#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <numeric>
#include <set>
#include <stdexcept>

#include "fluent_reader.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/utilities/shape_mesh.hpp"

namespace fs = std::filesystem;

namespace vela::utilities {

namespace {

using fluent::Face;

[[noreturn]] void fail(const std::string& msg) { throw std::runtime_error("fluent3DMeshToFoam: " + msg); }

// face::flip / face::reverseFace: first point kept, the others reversed.
Face flipped(const Face& f) {
    Face r(f.size());
    if (f.empty()) return r;
    r[0] = f[0];
    for (std::size_t i = 1; i < f.size(); ++i) r[i] = f[f.size() - i];
    return r;
}

void uniquify(std::string& name, std::set<std::string>& used) {
    if (used.insert(name).second) return;
    std::cout << "    name " << name << " already used";
    const std::string base = name;
    int i = 1;
    do {
        name = base + "_" + std::to_string(i++);
    } while (used.count(name));
    used.insert(name);
    std::cout << ", changing to " << name << "\n";
}

// A word list option: "(a b c)" or a single word.
std::set<std::string> wordSet(const std::string& s) {
    std::set<std::string> out;
    const io::TokenList t = io::tokenize(s, "option");
    for (const auto& tok : t)
        if (tok.isWord() || tok.isString()) out.insert(tok.text);
    return out;
}

struct NewFace {
    Face f;
    label own = -1, nei = -1, patch = -1, zone = -1;
    bool flip = false;
};

}  // namespace

int runFluent3DMeshToFoam(const std::vector<std::string>& argv) {
    std::string caseDir = ".", mshFile;
    double scale = 1.0;
    bool cubit = false;
    std::set<std::string> ignoreCellGroups, ignoreFaceGroups;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            auto value = [&]() -> const std::string& {
                if (i + 1 >= argv.size()) fail("option " + s + " needs a value");
                return argv[++i];
            };
            if (s == "-case") {
                caseDir = value();
            } else if (s == "-scale") {
                const std::string& v = value();
                char* end = nullptr;
                scale = std::strtod(v.c_str(), &end);
                if (*end || v.empty()) fail("option -scale: bad number " + v);
            } else if (s == "-ignoreCellGroups") {
                ignoreCellGroups = wordSet(value());
            } else if (s == "-ignoreFaceGroups") {
                ignoreFaceGroups = wordSet(value());
            } else if (s == "-cubit") {
                cubit = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela fluent3DMeshToFoam [-case <dir>] [-scale <f>] [-ignoreCellGroups '(names)']\n"
                             "                               [-ignoreFaceGroups '(names)'] [-cubit] <file.msh>\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                fail("unknown option " + s);
            } else {
                if (!mshFile.empty()) fail("more than one mesh file given");
                mshFile = s;
            }
        }
        if (mshFile.empty()) fail("no mesh file given");
        if (cubit)
            std::cout << "\nAssuming Cubit generated file (incorrect face orientation; hexadecimal zoneIDs).\n\n";
        const io::ControlDict control = io::readControlDict(caseDir);
        fluent::ReadOptions ro{"fluent3DMeshToFoam"};
        ro.polygons = true;
        ro.hexZoneIds = cubit;
        ro.refuseFaceTree = true;
        fluent::Fluent m = fluent::readFluent(mshFile, ro);
        if (m.dim != 3) fail("Mesh is not 3D, dimension of grid: " + std::to_string(m.dim));
        const label nCells = static_cast<label>(m.cellType.size());
        for (Vec3& p : m.points) p = Vec3(scale * p.x, scale * p.y, scale * p.z);
        const std::size_t nF = m.faces.size();
        for (std::size_t f = 0; f < nF; ++f)
            if (m.faces[f].empty()) fail("face " + std::to_string(f + 1) + " was declared but not read");

        // Pre-filtering: boundary faces and wrongly oriented internal faces.
        std::vector<bool> fm(nF, false);
        for (std::size_t f = 0; f < nF; ++f) {
            if (m.owner[f] == -1 || (m.neighbour[f] != -1 && m.owner[f] > m.neighbour[f])) {
                fm[f] = true;
                if (!cubit) m.faces[f] = flipped(m.faces[f]);
                std::swap(m.owner[f], m.neighbour[f]);
            }
        }

        auto zoneOf = [&](label id) -> const std::pair<std::string, std::string>& {
            const auto it = m.zones.find(id);
            if (it == m.zones.end()) fail("no zone section for zone " + std::to_string(id));
            return it->second;
        };

        std::vector<std::size_t> cellZoneGroups;
        for (std::size_t g = 0; g < m.cellGroups.size(); ++g)
            if (!ignoreCellGroups.count(zoneOf(m.cellGroups[g].zone).second)) cellZoneGroups.push_back(g);

        std::vector<std::size_t> patchGroups, faceZoneGroups;
        for (std::size_t g = 0; g < m.faceGroups.size(); ++g) {
            const label id = m.faceGroups[g].zone;
            const label start = m.faceGroups[g].start - 1;
            if (start < 0 || static_cast<std::size_t>(start) >= nF) fail("face group outside the faces");
            const auto it = m.zones.find(id);
            if (it != m.zones.end()) {
                const std::string& type = it->second.first;
                if (m.neighbour[start] == -1 || type == "wall" || type == "fan") {
                    patchGroups.push_back(g);
                } else if (!ignoreFaceGroups.count(it->second.second)) {
                    faceZoneGroups.push_back(g);
                }
            } else if (m.neighbour[start] == -1) {
                m.zones[id] = {"unknown", "FaceGroup" + std::to_string(id)};
                patchGroups.push_back(g);
                std::cout << "Created patch " << g << " for unknown FaceGroup " << id << ".\n";
            } else {
                std::cerr << "--> VelaCFD Warning: Unknown FaceGroup " << id << " not in a zone\n";
            }
        }

        // Patches.
        std::vector<Patch> patches;
        std::set<std::string> used;
        for (std::size_t p = 0; p < patchGroups.size(); ++p) {
            const label id = m.faceGroups[patchGroups[p]].zone;
            std::string name = m.zones[id].second;
            const std::string& type = m.zones[id].first;
            std::cout << "Creating patch " << p << " for zone: " << id << " name: " << name << " type: " << type
                      << "\n";
            uniquify(name, used);
            if (type == "fan") io::refuse("fluent3DMeshToFoam", "fan zone " + name + " (OpenFOAM's oldCyclic patch)");
            Patch pp;
            pp.name = name;
            pp.type = type == "wall" ? "wall" : (type == "symmetry" || type == "axis") ? "symmetry" : "patch";
            patches.push_back(pp);
        }
        std::vector<io::Zone> cellZones, faceZones;
        used.clear();
        for (std::size_t z = 0; z < cellZoneGroups.size(); ++z) {
            const label id = m.cellGroups[cellZoneGroups[z]].zone;
            std::string name = m.zones[id].second;
            std::cout << "Creating cellZone " << z << " name: " << name << " type: " << m.zones[id].first << "\n";
            uniquify(name, used);
            io::Zone cz;
            cz.name = name;
            cz.type = "cellZone";
            cellZones.push_back(cz);
        }
        used.clear();
        for (std::size_t z = 0; z < faceZoneGroups.size(); ++z) {
            const label id = m.faceGroups[faceZoneGroups[z]].zone;
            std::string name = m.zones[id].second;
            std::cout << "Creating faceZone " << z << " name: " << name << " type: " << m.zones[id].first << "\n";
            uniquify(name, used);
            io::Zone fz;
            fz.name = name;
            fz.type = "faceZone";
            faceZones.push_back(fz);
        }

        // Cells to zones (a later group wins, as modifyCell does).
        std::vector<label> cellZone(static_cast<std::size_t>(nCells), -1);
        for (std::size_t z = 0; z < cellZoneGroups.size(); ++z) {
            const fluent::Group& g = m.cellGroups[cellZoneGroups[z]];
            for (label c = g.start - 1; c <= g.end - 1; ++c) {
                if (c < 0 || c >= nCells) fail("cell group outside the cells");
                cellZone[static_cast<std::size_t>(c)] = static_cast<label>(z);
            }
        }

        // Faces in polyTopoChange's order of addition.
        std::vector<NewFace> added;
        bool warned = false;
        auto outside = [&](std::size_t f, const char* what) {
            if (m.owner[f] >= nCells || m.neighbour[f] >= nCells) {
                if (!warned) {
                    std::cerr << "--> VelaCFD Warning: Ignoring " << what << " face " << f
                              << " since owner or neighbour is outside the cells.\n    Suppressing future warnings.\n";
                    warned = true;
                }
                return true;
            }
            return false;
        };
        for (std::size_t z = 0; z < faceZoneGroups.size(); ++z) {
            const fluent::Group& g = m.faceGroups[faceZoneGroups[z]];
            for (label f = g.start - 1; f <= g.end - 1; ++f) {
                const auto fi = static_cast<std::size_t>(f);
                if (!outside(fi, "internal")) {
                    if (m.neighbour[fi] == -1) fail("face zone face " + std::to_string(f) + " is a boundary face");
                    added.push_back({m.faces[fi], m.owner[fi], m.neighbour[fi], -1, static_cast<label>(z), fm[fi]});
                }
                m.owner[fi] = -1;
            }
        }
        for (std::size_t p = 0; p < patchGroups.size(); ++p) {
            const fluent::Group& g = m.faceGroups[patchGroups[p]];
            const bool baffle = m.neighbour[static_cast<std::size_t>(g.start - 1)] != -1;
            for (label f = g.start - 1; f <= g.end - 1; ++f) {
                const auto fi = static_cast<std::size_t>(f);
                if (!outside(fi, "patch")) {
                    if (m.owner[fi] < 0) fail("patch face " + std::to_string(f) + " has no cell");
                    added.push_back({m.faces[fi], m.owner[fi], -1, static_cast<label>(p), -1, false});
                    if (baffle) {
                        if (m.neighbour[fi] < 0) fail("baffle face " + std::to_string(f) + " has no second cell");
                        added.push_back({flipped(m.faces[fi]), m.neighbour[fi], -1, static_cast<label>(p), -1, false});
                    }
                }
                m.owner[fi] = -1;
            }
        }
        for (std::size_t f = 0; f < nF; ++f) {
            if (m.owner[f] == -1) continue;
            if (m.neighbour[f] == -1)
                fail("Attempt of add internal face " + std::to_string(f) + " which is a boundary face");
            if (outside(f, "internal")) continue;
            added.push_back({m.faces[f], m.owner[f], m.neighbour[f], -1, -1, false});
        }

        // polyTopoChange::getFaceOrder.
        const std::size_t nA = added.size();
        std::vector<std::vector<label>> cellFaces(static_cast<std::size_t>(nCells));
        for (std::size_t f = 0; f < nA; ++f) {
            cellFaces[static_cast<std::size_t>(added[f].own)].push_back(static_cast<label>(f));
            if (added[f].nei >= 0) cellFaces[static_cast<std::size_t>(added[f].nei)].push_back(static_cast<label>(f));
        }
        std::vector<label> newOf(nA, -1);
        label next = 0;
        for (label c = 0; c < nCells; ++c) {
            const auto& cf = cellFaces[static_cast<std::size_t>(c)];
            std::vector<label> nbr(cf.size(), -1);
            for (std::size_t i = 0; i < cf.size(); ++i) {
                const NewFace& nf = added[static_cast<std::size_t>(cf[i])];
                if (nf.nei == -1) continue;
                const label other = nf.nei == c ? nf.own : nf.nei;
                if (c < other) nbr[i] = other;
            }
            std::vector<std::size_t> order(cf.size());
            std::iota(order.begin(), order.end(), std::size_t(0));
            std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return nbr[a] < nbr[b]; });
            for (std::size_t i : order)
                if (nbr[i] != -1) newOf[static_cast<std::size_t>(cf[i])] = next++;
        }
        const label nInternal = next;
        std::vector<label> patchSize(patches.size(), 0);
        for (const NewFace& nf : added)
            if (nf.patch >= 0) ++patchSize[static_cast<std::size_t>(nf.patch)];
        {
            label s = nInternal;
            for (std::size_t p = 0; p < patches.size(); ++p) {
                patches[p].start = s;
                patches[p].size = patchSize[p];
                s += patchSize[p];
            }
            std::vector<label> work(patches.size());
            for (std::size_t p = 0; p < patches.size(); ++p) work[p] = patches[p].start;
            for (std::size_t f = 0; f < nA; ++f)
                if (added[f].patch >= 0) newOf[f] = work[static_cast<std::size_t>(added[f].patch)]++;
        }
        for (std::size_t f = 0; f < nA; ++f)
            if (newOf[f] < 0) fail("internal face between cell " + std::to_string(added[f].own) + " and itself");

        PolyMesh out;
        out.points = m.points;
        out.nCells = nCells;
        std::vector<std::size_t> oldOf(nA);
        for (std::size_t f = 0; f < nA; ++f) oldOf[static_cast<std::size_t>(newOf[f])] = f;
        out.faceOffsets.push_back(0);
        for (std::size_t k = 0; k < nA; ++k) {
            const NewFace& nf = added[oldOf[k]];
            out.faceVertices.insert(out.faceVertices.end(), nf.f.begin(), nf.f.end());
            out.faceOffsets.push_back(static_cast<label>(out.faceVertices.size()));
            out.owner.push_back(nf.own);
            if (static_cast<label>(k) < nInternal) out.neighbour.push_back(nf.nei);
        }
        out.patches = patches;
        for (std::size_t k = 0; k < nA; ++k) {
            const NewFace& nf = added[oldOf[k]];
            if (nf.zone >= 0) {
                faceZones[static_cast<std::size_t>(nf.zone)].labels.push_back(static_cast<label>(k));
                faceZones[static_cast<std::size_t>(nf.zone)].flipMap.push_back(nf.flip);
            }
        }
        for (label c = 0; c < nCells; ++c)
            if (cellZone[static_cast<std::size_t>(c)] >= 0)
                cellZones[static_cast<std::size_t>(cellZone[static_cast<std::size_t>(c)])].labels.push_back(c);

        io::MeshExtras ox;
        for (const Patch& p : out.patches) {
            io::PatchInfo info;
            info.name = p.name;
            info.type = p.type;
            info.dict.setText("type", p.type);
            if (p.type != "patch") info.dict.setText("inGroups", "1(" + p.type + ")");
            ox.patches.push_back(std::move(info));
        }
        ox.cellZones = cellZones;
        ox.faceZones = faceZones;

        const std::string outDir = io::polyMeshDir(caseDir);
        const std::string location = "constant/polyMesh";
        io::WriteOptions wo = control.writeOptions();
        wo.precision = std::max(10, wo.precision > 0 ? wo.precision : 6);
        removeMeshFiles(outDir);
        std::cout << "\nWriting mesh to \"" << location << "\"\n";
        io::writePolyMesh(out, outDir, wo, &ox, location);
        if (ox.cellZones.empty())
            io::writeZones({}, (fs::path(outDir) / "cellZones").string(), "regIOobject", "cellLabels", wo, location);
        if (ox.faceZones.empty())
            io::writeZones({}, (fs::path(outDir) / "faceZones").string(), "regIOobject", "faceLabels", wo, location);
        io::writeZones({}, (fs::path(outDir) / "pointZones").string(), "regIOobject", "pointLabels", wo, location);
        std::cout << "\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela fluent3DMeshToFoam):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
