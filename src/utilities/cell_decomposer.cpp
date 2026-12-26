// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// OpenFOAM v2412's cellDecomposer function object (fieldFunctionObjects) as
// `vela postProcess -func <name>` runs it on a mesh without time
// directories: every cell is split into tetrahedra (decomposeType
// faceCentre: one point per cell centre and per face centre, a tet per face
// edge) and the result is written as the region `mapRegion` of the case.
// Written fresh from the behaviour of tetDecomposer and polyTopoChange.
#include "cell_decomposer.hpp"

#include <algorithm>
#include <filesystem>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "topo_change.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/geometry.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "postProcess";

// The tet decomposition of every cell (tetDecomposer FACE_CENTRE_TRIS on a
// mesh whose cells and faces are all decomposed), compacted as
// polyTopoChange::makeMesh does without cell or point ordering.
PolyMesh tetDecompose(const PolyMesh& mesh) {
    const MeshGeometry g = computeGeometry(mesh);
    const label nC = mesh.nCells, nF = mesh.nFaces(), nInt = mesh.nInternalFaces();
    PolyMesh ext;  // the old mesh with the added points and cells
    ext.points = mesh.points;
    ext.patches = mesh.patches;
    std::vector<label> cellPoint(static_cast<std::size_t>(nC)), facePoint(static_cast<std::size_t>(nF));
    for (label c = 0; c < nC; ++c) {
        cellPoint[static_cast<std::size_t>(c)] = static_cast<label>(ext.points.size());
        ext.points.push_back(g.cellCentres[static_cast<std::size_t>(c)]);
    }
    for (label f = 0; f < nF; ++f) {
        facePoint[static_cast<std::size_t>(f)] = static_cast<label>(ext.points.size());
        ext.points.push_back(g.faceCentres[static_cast<std::size_t>(f)]);
    }
    // Cell faces: owned faces, then neighboured ones (primitiveMesh::cells).
    std::vector<std::vector<label> > cells(static_cast<std::size_t>(nC));
    for (label f = 0; f < nF; ++f)
        cells[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])].push_back(f);
    for (label f = 0; f < nInt; ++f)
        cells[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])].push_back(f);
    // The tet of each face edge, from the owner and from the neighbour side.
    std::vector<std::vector<label> > ownCells(static_cast<std::size_t>(nF)), neiCells(static_cast<std::size_t>(nF));
    for (label f = 0; f < nF; ++f) {
        ownCells[static_cast<std::size_t>(f)].assign(static_cast<std::size_t>(mesh.faceSize(f)), -1);
        neiCells[static_cast<std::size_t>(f)].assign(static_cast<std::size_t>(mesh.faceSize(f)), -1);
    }
    label nCells = nC;
    for (label c = 0; c < nC; ++c) {
        bool first = true;
        for (label f : cells[static_cast<std::size_t>(c)]) {
            auto& added = mesh.owner[static_cast<std::size_t>(f)] == c ? ownCells[static_cast<std::size_t>(f)]
                                                                       : neiCells[static_cast<std::size_t>(f)];
            for (label& a : added) {
                a = first ? c : nCells++;
                first = false;
            }
        }
    }
    ext.nCells = nCells;
    std::vector<label> facePatch(static_cast<std::size_t>(nF), -1);
    for (std::size_t p = 0; p < mesh.patches.size(); ++p)
        for (label i = 0; i < mesh.patches[p].size; ++i)
            facePatch[static_cast<std::size_t>(mesh.patches[p].start + i)] = static_cast<label>(p);

    // polyTopoChange's faces: the old ones (modified), then the added ones.
    std::vector<TopoFace> faces(static_cast<std::size_t>(nF));
    auto makeFace = [](std::vector<label> v, label own, label nei, label patch, label master) {
        if (own == nei) throw std::runtime_error("cellDecomposer: face between a cell and itself");
        TopoFace t;
        if (nei == -1 || own < nei) {
            t.v = std::move(v);
            t.own = own;
            t.nei = nei;
        } else {
            t.v = {v[0], v[2], v[1]};  // face::reverseFace of a triangle
            t.own = nei;
            t.nei = own;
        }
        t.patch = patch;
        t.master = master;
        return t;
    };
    for (label f = 0; f < nF; ++f) {
        const label own = mesh.owner[static_cast<std::size_t>(f)];
        const label nei = f < nInt ? mesh.neighbour[static_cast<std::size_t>(f)] : -1;
        const label* v = mesh.face(f);
        const label n = mesh.faceSize(f);
        const auto& aOwn = ownCells[static_cast<std::size_t>(f)];
        const auto& aNei = neiCells[static_cast<std::size_t>(f)];
        const label fc = facePoint[static_cast<std::size_t>(f)];
        for (label fp = 0; fp < n; ++fp) {
            const label next = (fp + 1) % n, prev = (fp + n - 1) % n;
            const std::size_t k = static_cast<std::size_t>(fp);
            TopoFace t = makeFace({v[fp], v[next], fc}, aOwn[k], aNei[k], facePatch[static_cast<std::size_t>(f)], f);
            if (fp == 0)
                faces[static_cast<std::size_t>(f)] = std::move(t);
            else
                faces.push_back(std::move(t));
            faces.push_back(makeFace({v[fp], cellPoint[static_cast<std::size_t>(own)], fc},
                                     aOwn[static_cast<std::size_t>(prev)], aOwn[k], -1, -1));
            if (nei >= 0)
                faces.push_back(makeFace({v[fp], fc, cellPoint[static_cast<std::size_t>(nei)]},
                                         aNei[static_cast<std::size_t>(prev)], aNei[k], -1, -1));
        }
    }
    // The faces between the tets of a cell around its edges.
    for (label c = 0; c < nC; ++c) {
        std::map<std::pair<label, label>, label> edgeFace;
        for (label f : cells[static_cast<std::size_t>(c)]) {
            const label* v = mesh.face(f);
            const label n = mesh.faceSize(f);
            const bool owned = mesh.owner[static_cast<std::size_t>(f)] == c;
            for (label fp = 0; fp < n; ++fp) {
                const label p0 = v[fp], p1 = v[(fp + 1) % n];
                const std::pair<label, label> e{std::min(p0, p1), std::max(p0, p1)};
                const auto it = edgeFace.find(e);
                if (it == edgeFace.end()) {
                    edgeFace.emplace(e, f);
                    continue;
                }
                const label of = it->second;
                const label* ov = mesh.face(of);
                const label on = mesh.faceSize(of);
                label ofp = 0;
                while (ofp < on && ov[ofp] != p0) ++ofp;
                if (ofp == on) throw std::runtime_error("cellDecomposer: edge not on its face");
                if (ov[(ofp + 1) % on] == p1) {
                } else if (ov[(ofp + on - 1) % on] == p1) {
                    ofp = (ofp + on - 1) % on;
                } else {
                    throw std::runtime_error("cellDecomposer: problem with an edge of cell " + std::to_string(c));
                }
                const label cp = cellPoint[static_cast<std::size_t>(c)];
                std::vector<label> tri = owned ? std::vector<label>{p0, p1, cp} : std::vector<label>{p1, p0, cp};
                const label thisTet =
                    (owned ? ownCells : neiCells)[static_cast<std::size_t>(f)][static_cast<std::size_t>(fp)];
                const bool otherOwned = mesh.owner[static_cast<std::size_t>(of)] == c;
                const label otherTet =
                    (otherOwned ? ownCells : neiCells)[static_cast<std::size_t>(of)][static_cast<std::size_t>(ofp)];
                faces.push_back(makeFace(std::move(tri), otherTet, thisTet, -1, f));
            }
        }
    }
    return changeMesh(ext, faces, std::vector<char>(static_cast<std::size_t>(nCells), 0),
                      std::vector<char>(ext.points.size(), 0))
        .mesh;
}

}  // namespace

bool isCellDecomposerOnly(const std::string& caseDir, const std::vector<std::string>& funcNames) {
    if (funcNames.empty()) return false;
    for (const std::string& name : funcNames) {
        const fs::path p = fs::path(caseDir) / "system" / name;
        std::error_code ec;
        if (!fs::is_regular_file(p, ec)) return false;
        try {
            const io::Dictionary file = io::readDictionary(p.string());
            const io::Dictionary* sub = file.findDict(name);
            const io::Dictionary& d = sub ? *sub : file;
            if (!d.found("type") || d.get<std::string>("type") != "cellDecomposer") return false;
        } catch (const std::exception&) {
            return false;
        }
    }
    return true;
}

int runCellDecomposer(const std::string& caseDir, const std::vector<std::string>& funcNames) {
    if (io::esiVersion() < 2412 || io::foundationDialect())
        io::refuse(kTool, "function object cellDecomposer outside v2412");
    std::cout << "--> FOAM Warning : \n"
                 "    From static Foam::instantList Foam::timeSelector::select0(Foam::Time&, const "
                 "Foam::argList&)\n"
                 "    in file db/Time/timeSelector.C at line 284\n"
                 "    No time specified or available, selecting 'constant'\n"
                 "Create mesh for time = constant\n\n";
    const io::Case c(caseDir);
    const io::ControlDict& control = c.control();
    const io::WriteOptions wo = control.writeOptions();
    io::MeshExtras extras;
    const PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(caseDir), &extras);
    if (!extras.cellZones.empty() || !extras.faceZones.empty() || !extras.pointZones.empty())
        io::refuse(kTool, "cellDecomposer on a mesh with zones");
    for (const io::PatchInfo& p : extras.patches)
        if (p.type.rfind("cyclic", 0) == 0 || p.type.rfind("processor", 0) == 0 || p.type == "nonConformalCyclic")
            io::refuse(kTool, "cellDecomposer on a mesh with coupled patch " + p.name);
    for (const std::string& name : funcNames) {
        const io::Dictionary file = io::readDictionary((fs::path(caseDir) / "system" / name).string());
        const io::Dictionary* sub = file.findDict(name);
        const io::Dictionary& top = sub ? *sub : file;
        const io::Dictionary& d = top.findDict("cellDecomposerCoeffs") ? *top.findDict("cellDecomposerCoeffs") : top;
        const std::string region = d.get<std::string>("mapRegion");
        if (!d.found("fields")) throw std::runtime_error("cellDecomposer " + name + ": missing entry fields");
        if (!d.get<std::vector<std::string> >("fields").empty())
            io::refuse(kTool, "cellDecomposer fields (mapping fields to the tet mesh)");
        const std::string mode = d.get<std::string>("selectionMode");
        if (mode != "all") io::refuse(kTool, "cellDecomposer selectionMode " + mode);
        if (d.found("decomposeType") && d.get<std::string>("decomposeType") != "faceCentre")
            io::refuse(kTool, "cellDecomposer decomposeType " + d.get<std::string>("decomposeType"));
        std::cout << name << ":\n    Decomposing cells to region " << region << "\n    - selecting all cells\n";
        const PolyMesh tets = tetDecompose(mesh);
        const fs::path outDir = fs::path(caseDir) / "constant" / region / "polyMesh";
        std::error_code ec;
        fs::create_directories(outDir, ec);
        std::cout << "    Writing decomposed mesh to \"constant/" << region << "\"\n";
        io::MeshExtras outExtras;
        outExtras.patches = extras.patches;
        io::writePolyMesh(tets, outDir.string(), wo, &outExtras, "constant/" + region + "/polyMesh");
        // fvMeshTools::createDummyFvMeshFiles.
        const fs::path sysDir = fs::path(caseDir) / "system" / region;
        fs::create_directories(sysDir, ec);
        if (!fs::exists(sysDir / "fvSchemes")) {
            std::cout << "Writing dummy \"" << region << "/fvSchemes\"\n";
            std::string text = io::fileHeader("dictionary", "system/" + region, "fvSchemes", wo);
            text += "divSchemes\n{\n}\n\ngradSchemes\n{\n}\n\nlaplacianSchemes\n{\n}\n";
            text += io::fileFooter();
            io::writeFileContents((sysDir / "fvSchemes").string(), text, false);
        }
        if (!fs::exists(sysDir / "fvSolution")) {
            std::cout << "Writing dummy \"" << region << "/fvSolution\"\n";
            std::string text = io::fileHeader("dictionary", "system/" + region, "fvSolution", wo);
            text += io::fileFooter();
            io::writeFileContents((sysDir / "fvSolution").string(), text, false);
        }
    }
    std::cout << "Time = constant\n\nReading fields:\n\nExecuting functionObjects\n";
    for (const std::string& name : funcNames)
        std::cout << "cellDecomposer " << name << " execute:\n    none\n\ncellDecomposer " << name
                  << " write:\n    none\n\n";
    std::cout << "\nEnd\n\n";
    return 0;
}

}  // namespace vela::utilities
