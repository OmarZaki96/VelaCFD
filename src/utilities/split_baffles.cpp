// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela splitBaffles`: OpenFOAM 13's splitBaffles, matched black-box.
// The points shared by the two sides of baffles are duplicated
// (duplicate_points.hpp, the same rules as v1912's mergeOrSplitBaffles
// -split) over the points of every patch that is not coupled; faces,
// cells, patches and zones keep their numbering. Only the mesh is written:
// back into its own directory, or with -noOverwrite into startTime +
// deltaT; points at writePrecision; zone files only for zones that exist
// (OpenFOAM 13's form), and snappyHexMesh's pointLevel extended to the
// new points. No set is written. -fields (update the fields) is
// refused.
#include "vela/utilities/split_baffles.hpp"

#include <array>
#include <filesystem>
#include <iostream>
#include <stdexcept>

#include "duplicate_points.hpp"
#include "field_files.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "splitBaffles";

bool coupledPatch(const std::string& t) {
    return t.rfind("cyclic", 0) == 0 || t.rfind("processor", 0) == 0 || t == "nonConformalCyclic" ||
           t == "nonConformalProcessorCyclic" || t == "nonuniformTransformCyclic";
}

}  // namespace

int runSplitBaffles(const std::vector<std::string>& argv) {
    std::string caseDir = ".", region, meshName;
    bool overwrite = true;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-region" && i + 1 < argv.size()) {
                region = argv[++i];
            } else if (s == "-mesh" && i + 1 < argv.size()) {
                meshName = argv[++i];
            } else if (s == "-overwrite") {
                // Deprecated in OpenFOAM 13: overwriting is the default.
            } else if (s == "-noOverwrite") {
                overwrite = false;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela splitBaffles [-case <dir>] [-region <name>] [-noOverwrite]\n"
                             "Duplicate the points the two sides of baffles share, as OpenFOAM 13's\n"
                             "splitBaffles does (the mesh is overwritten unless -noOverwrite).\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela splitBaffles -help)");
            }
        }
        const fs::path root(caseDir);
        // -mesh <name>: constant/meshes/<name>[/<region>]/polyMesh.
        fs::path regionPath = region.empty() ? fs::path() : fs::path(region);
        if (!meshName.empty()) regionPath = fs::path("meshes") / meshName / regionPath;
        const io::ControlDict control = io::readControlDict(caseDir);
        io::WriteOptions wo = control.writeOptions();
        wo.pointsMinPrecision = 0;  // points at writePrecision
        const StartTime start = startTimeOf(control, caseDir);
        std::cout << "Create time\n\n";
        std::cout << "Create mesh" << (region.empty() ? std::string() : " " + region) << " for time = " << start.name
                  << "\n\n";

        const std::string pmDir = io::meshInstanceDir(caseDir, regionPath.string(), start.name);
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(pmDir, &extras);
        for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
            const std::string& t = p < extras.patches.size() ? extras.patches[p].type : mesh.patches[p].type;
            if (t == "processor" || t == "processorCyclic") io::refuse(kTool, "decomposed meshes");
        }

        // Candidates: the points of every patch that is not coupled.
        std::vector<char> cand(static_cast<std::size_t>(mesh.nPoints()), 0);
        for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
            const Patch& pp = mesh.patches[p];
            const std::string& t = p < extras.patches.size() ? extras.patches[p].type : pp.type;
            if (coupledPatch(t) || coupledPatch(pp.type)) continue;
            for (label f = pp.start; f < pp.start + pp.size; ++f)
                for (label i = 0; i < mesh.faceSize(f); ++i) cand[static_cast<std::size_t>(mesh.face(f)[i])] = 1;
        }
        std::vector<label> pointMap;
        const PolyMesh out = duplicateBafflePoints(mesh, cand, pointMap, cyclicFacePairs(mesh, cand, kTool));

        fs::path outDir = pmDir;
        std::string timeName = start.name;
        std::string location = fs::relative(fs::path(pmDir), root).lexically_normal().string();
        if (!overwrite) {
            timeName = io::timeName(start.value + control.deltaT, control);
            outDir = root / timeName / regionPath / "polyMesh";
            location = (fs::path(timeName) / regionPath / "polyMesh").string();
        }
        std::cout << "Writing mesh to time " << timeName << "\n";
        extras.topoChangeNote = true;  // (always through polyTopoChange)
        io::writePolyMesh(out, outDir.string(), wo, &extras, location);
        // OpenFOAM 13's zone files; none for an empty list.
        const std::pair<const std::vector<io::Zone>*, std::array<const char*, 3>> zl[] = {
            {&extras.cellZones, {"cellZones", "cellZoneList", "cellLabels"}},
            {&extras.faceZones, {"faceZones", "faceZoneList", "faceLabels"}},
            {&extras.pointZones, {"pointZones", "pointZoneList", "pointLabels"}}};
        for (const auto& [zs, n] : zl)
            if (!zs->empty()) io::writeZones(*zs, (outDir / n[0]).string(), n[1], n[2], wo, location, true);
        // snappyHexMesh's point levels follow the points: a duplicate takes
        // its original's level.
        const fs::path levelIn = fs::path(pmDir) / "pointLevel";
        if (fs::exists(levelIn) || fs::exists(levelIn.string() + ".gz")) {
            std::vector<label> level = io::readSetLabels(levelIn.string());
            if (static_cast<label>(level.size()) != mesh.nPoints())
                io::refuse(kTool, levelIn.string() + ": not sized to the points");
            level.reserve(pointMap.size());
            for (std::size_t p = level.size(); p < pointMap.size(); ++p)
                level.push_back(level[static_cast<std::size_t>(pointMap[p])]);
            std::string text = io::fileHeader("labelList", location, "pointLevel", wo);
            text += "\n";
            io::appendLabelList(text, level.data(), level.size(), wo);
            text += "\n" + io::fileFooter();
            io::writeFileContents((outDir / "pointLevel").string(), text, wo.compress);
        }
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela splitBaffles):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
