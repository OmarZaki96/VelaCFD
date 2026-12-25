// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela autoPatch [-overwrite] [-noOverwrite] <featureAngle>`: OpenFOAM v1912's autoPatch,
// matched black-box:
//  - all boundary faces (patch order) form one PrimitivePatch; an edge is a
//    feature edge when it does not have exactly two faces, or when the dot
//    product of the two face unit normals, rounded to float, is below
//    cos(featureAngle) (every edge when that cosine is >= 0.9999);
//  - from the lowest face without a patch, a flood fill that does not cross
//    feature edges makes patch "auto<i>" (names of existing patches
//    skipped), type patch;
//  - the old patches stay, empty, before the new ones; boundary faces keep
//    their order within each patch; the mesh is written to the next time
//    (start time + deltaT) or over the old one with -overwrite, with empty
//    zone files.
// Coupled patches keep their entries but lose every face to the auto
// patches, as in OpenFOAM; processor patches are refused.
#include "vela/utilities/auto_patch.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <sstream>
#include <stdexcept>

#include "field_files.hpp"
#include "primitive_patch.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {
constexpr const char* kTool = "autoPatch";
}  // namespace

int runAutoPatch(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    const std::string region;
    bool noOverwrite = false;
    bool overwrite = false;
    std::vector<std::string> args;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-noOverwrite") {
                noOverwrite = true;
            } else if (s == "-overwrite") {
                overwrite = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela autoPatch [-case <dir>] [-overwrite] <featureAngle>\n"
                             "Divide the external faces into patches at feature edges, as OpenFOAM's\n"
                             "autoPatch does.\n";
                return 0;
            } else if (s.size() > 1 && s[0] == '-' && !std::isdigit(static_cast<unsigned char>(s[1]))) {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                args.push_back(s);
            }
        }
        if (args.size() != 1) throw std::runtime_error("expected <featureAngle> (vela autoPatch -help)");
        const io::TokenList tok = io::tokenize(args[0], "featureAngle");
        if (tok.size() != 1 || !tok[0].isNumber())
            throw std::runtime_error("cannot read featureAngle '" + args[0] + "'");
        const double featureAngle = tok[0].number();

        const fs::path root(caseDir);
        // OpenFOAM 13 overwrites by default; -noOverwrite writes the mesh to
        // the next time.
        if (io::isFoundationCase(caseDir))
            overwrite = !noOverwrite;
        else if (noOverwrite)
            io::refuse(kTool, "-noOverwrite outside OpenFOAM 13 cases");
        const fs::path regionPath = region.empty() ? fs::path() : fs::path(region);
        const io::ControlDict control = io::readControlDict(caseDir);
        const io::WriteOptions wo = control.writeOptions();
        io::TimeDir start{control.startTime, io::timeName(control.startTime, control)};
        {
            // OpenFOAM's Time: the startTime value itself (startFrom startTime).
            const StartTime s0 = startTimeOf(control, caseDir);
            start = io::TimeDir{s0.value, s0.name};
        }
        std::error_code ec;
        for (const io::TimeDir& td : io::listTimes(caseDir))
            if (fs::exists(root / td.name / regionPath / "polyMesh" / "faces", ec) ||
                fs::exists(root / td.name / regionPath / "polyMesh" / "faces.gz", ec))
                io::refuse(kTool, "a mesh in a time directory (" + td.name + "/polyMesh)");
        std::cout << "Create time\n\n";
        printOptimisationSwitches(control, kTool);
        std::cout << "Create polyMesh " << (region.empty() ? "" : region + " ") << "for time = " << start.name
                  << "\n\n";
        const std::string pmDir = io::polyMeshDir(caseDir, region);
        io::MeshExtras extras;
        PolyMesh mesh = io::readPolyMesh(pmDir, &extras, false);
        for (const Patch& p : mesh.patches)
            if (p.type == "processor" || p.type == "processorCyclic")
                io::refuse(kTool, "coupled patch " + p.name + " (type " + p.type + ")");
        if (extras.patches.size() != mesh.patches.size()) {
            extras.patches.resize(mesh.patches.size());
            for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
                extras.patches[p].name = mesh.patches[p].name;
                extras.patches[p].type = mesh.patches[p].type;
            }
        }
        const std::vector<PPoint> pts = readMeshPointsDouble(pmDir);
        std::cout << "Mesh read in = 0 s\n\n\n";

        const double minCos = std::cos(featureAngle * M_PI / 180.0);
        std::cout.precision(control.writePrecision);  // Info precision
        std::cout << "Feature:" << featureAngle << "\nminCos :" << minCos << "\n\n";

        const label nInternal = mesh.nInternalFaces();
        const label nBoundary = mesh.nBoundaryFaces();
        std::vector<std::vector<label>> bFaces(static_cast<std::size_t>(nBoundary));
        for (label b = 0; b < nBoundary; ++b) {
            const label* v = mesh.face(nInternal + b);
            bFaces[static_cast<std::size_t>(b)].assign(v, v + mesh.faceSize(nInternal + b));
        }
        const PrimitivePatch pp(bFaces);
        std::vector<PPoint> normals(bFaces.size());
        for (std::size_t f = 0; f < bFaces.size(); ++f) normals[f] = faceUnitNormal(bFaces[f], pts);
        std::vector<char> feature(pp.edges.size(), 0);
        for (std::size_t e = 0; e < pp.edges.size(); ++e) {
            if (minCos >= 0.9999) {
                feature[e] = 1;
                continue;
            }
            const std::vector<label>& ef = pp.edgeFaces[e];
            if (ef.size() != 2) {
                feature[e] = 1;
                continue;
            }
            const PPoint& a = normals[static_cast<std::size_t>(ef[0])];
            const PPoint& b = normals[static_cast<std::size_t>(ef[1])];
            const float cosAng = static_cast<float>(a[0] * b[0] + a[1] * b[1] + a[2] * b[2]);
            if (static_cast<double>(cosAng) < minCos) feature[e] = 1;
        }

        std::vector<std::string> names;
        for (const Patch& p : mesh.patches) names.push_back(p.name);
        const std::size_t nOld = names.size();
        std::vector<label> patchOf(bFaces.size(), -1);
        label suffix = 0;
        for (;;) {
            const auto it = std::find(patchOf.begin(), patchOf.end(), -1);
            if (it == patchOf.end()) break;
            std::string name;
            do {
                name = "auto" + std::to_string(suffix++);
            } while (std::find(names.begin(), names.end(), name) != names.end());
            const label pid = static_cast<label>(names.size());
            names.push_back(name);
            std::vector<label> stack{static_cast<label>(it - patchOf.begin())};
            patchOf[static_cast<std::size_t>(stack[0])] = pid;
            std::size_t nVisited = 0;
            while (!stack.empty()) {
                const label f = stack.back();
                stack.pop_back();
                ++nVisited;
                for (label e : pp.faceEdges[static_cast<std::size_t>(f)]) {
                    if (feature[static_cast<std::size_t>(e)]) continue;
                    for (label g : pp.edgeFaces[static_cast<std::size_t>(e)])
                        if (patchOf[static_cast<std::size_t>(g)] == -1) {
                            patchOf[static_cast<std::size_t>(g)] = pid;
                            stack.push_back(g);
                        }
                }
            }
            std::cout << "Assigned " << nVisited << " faces to patch " << name << "\n\n";
        }

        // Old patches (now empty) first, then the new ones.
        std::vector<Patch> patches = mesh.patches;
        std::vector<io::PatchInfo> infos = extras.patches;
        for (std::size_t p = nOld; p < names.size(); ++p) {
            Patch np;
            np.name = names[p];
            np.type = "patch";
            patches.push_back(np);
            io::PatchInfo info;
            info.name = names[p];
            info.type = "patch";
            infos.push_back(info);
        }
        std::vector<std::vector<label>> faces(patches.size());
        for (label b = 0; b < nBoundary; ++b)
            faces[static_cast<std::size_t>(patchOf[static_cast<std::size_t>(b)])].push_back(b + nInternal);

        PolyMesh out;
        out.points = mesh.points;
        out.nCells = mesh.nCells;
        std::vector<label> newIndex(static_cast<std::size_t>(mesh.nFaces()), -1);
        std::vector<label> oldOf;
        oldOf.reserve(static_cast<std::size_t>(mesh.nFaces()));
        // Internal faces in upper-triangular order (by owner, then neighbour).
        for (label f = 0; f < nInternal; ++f) oldOf.push_back(f);
        std::stable_sort(oldOf.begin(), oldOf.end(), [&](label a, label b) {
            const auto ua = static_cast<std::size_t>(a), ub = static_cast<std::size_t>(b);
            if (mesh.owner[ua] != mesh.owner[ub]) return mesh.owner[ua] < mesh.owner[ub];
            return mesh.neighbour[ua] < mesh.neighbour[ub];
        });
        for (std::size_t p = 0; p < patches.size(); ++p) {
            patches[p].start = static_cast<label>(oldOf.size());
            patches[p].size = static_cast<label>(faces[p].size());
            for (label f : faces[p]) oldOf.push_back(f);
        }
        out.faceOffsets.push_back(0);
        out.owner.reserve(oldOf.size());
        for (std::size_t nf = 0; nf < oldOf.size(); ++nf) {
            const label f = oldOf[nf];
            newIndex[static_cast<std::size_t>(f)] = static_cast<label>(nf);
            const label* v = mesh.face(f);
            out.faceVertices.insert(out.faceVertices.end(), v, v + mesh.faceSize(f));
            out.faceOffsets.push_back(static_cast<label>(out.faceVertices.size()));
            out.owner.push_back(mesh.owner[static_cast<std::size_t>(f)]);
            if (f < nInternal) out.neighbour.push_back(mesh.neighbour[static_cast<std::size_t>(f)]);
        }
        out.patches = patches;
        extras.patches = infos;
        for (io::Zone& z : extras.faceZones)
            for (label& f : z.labels) f = newIndex[static_cast<std::size_t>(f)];

        fs::path outDir;
        std::string location;
        if (overwrite) {
            outDir = pmDir;
            location = (fs::path("constant") / regionPath / "polyMesh").string();
        } else {
            const std::string timeName = io::timeName(start.value + control.deltaT, control);
            outDir = root / timeName / regionPath / "polyMesh";
            location = (fs::path(timeName) / regionPath / "polyMesh").string();
        }
        io::writePolyMesh(out, outDir.string(), wo, &extras, location);
        if (extras.cellZones.empty())
            io::writeZones({}, (outDir / "cellZones").string(), "regIOobject", "cellLabels", wo, location);
        if (extras.faceZones.empty())
            io::writeZones({}, (outDir / "faceZones").string(), "regIOobject", "faceLabels", wo, location);
        if (extras.pointZones.empty())
            io::writeZones({}, (outDir / "pointZones").string(), "regIOobject", "pointLabels", wo, location);
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela autoPatch):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
