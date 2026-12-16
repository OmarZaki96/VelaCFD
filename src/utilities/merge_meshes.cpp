// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela mergeMeshes`: appends the mesh of a second case to the mesh of a
// master case, as OpenFOAM's mergeMeshes does (no stitching):
//  - points: master then added; cells: master then added;
//  - internal faces: master then added;
//  - patches: the master's, then the added mesh's patches that the master
//    does not have; a patch of the same name and type is shared (the
//    master's entry kept), one of the same name but another type is added
//    as <name>_<added case directory name>. Each patch holds the master's
//    faces, then the added ones. Patches without faces are kept;
//  - zones: the master's, then the added mesh's new names; members
//    renumbered and sorted (flips follow);
//  - fields are not touched. The mesh goes to <start + deltaT> of the
//    master, or its constant with -overwrite, points at writePrecision.

#include "vela/utilities/merge_meshes.hpp"

#include <algorithm>
#include <cstdio>
#include <filesystem>
#include <iostream>
#include <map>
#include <stdexcept>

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

constexpr const char* kTool = "mergeMeshes";

struct Source {
    PolyMesh mesh;
    io::MeshExtras extras;
    std::vector<double> xyz;  // points in double precision
    bool overset = false;
};

// A patch dictionary as mergePolyMesh prints it (polyPatch::write re-read
// as a dictionary): "\n{\n", entries "    <keyword padded to 16><tokens
// separated by spaces>;", "}\n". Sub-dictionaries and compound lists are
// refused.
std::string printedPatchDict(const io::Dictionary& d, int precision, const char* tool) {
    std::string s = "\n{\n";
    for (const io::Entry* e : d.entries()) {
        if (e->isDict()) io::refuse(tool, "patch entry " + e->keyword() + " is a dictionary (its log form)");
        std::string line = "    " + e->keyword();
        line += std::string(e->keyword().size() < 16 ? 16 - e->keyword().size() : 1, ' ');
        bool first = true;
        for (const io::Token& t : e->stream()) {
            std::string v;
            if (t.isWord() && t.text.rfind("List<", 0) != 0) {
                v = t.text;
            } else if (t.isString()) {
                v = "\"" + t.text + "\"";
            } else if (t.isLabel()) {
                v = std::to_string(t.labelValue);
            } else if (t.isScalar()) {
                char buf[64];
                std::snprintf(buf, sizeof(buf), "%.*g", precision, t.scalarValue);
                v = buf;
            } else if (t.isPunct()) {
                v = std::string(1, t.punct);
            } else {
                io::refuse(tool, "patch entry " + e->keyword() + " (its log form)");
            }
            line += (first ? "" : " ") + v;
            first = false;
        }
        s += line + ";\n";
    }
    return s + "}\n";
}

// OpenFOAM's wordList output: N(a b) up to 10 entries, else one per line.
std::string wordListText(const std::vector<std::string>& w) {
    std::string s;
    if (w.size() <= 10) {
        s = std::to_string(w.size()) + "(";
        for (std::size_t i = 0; i < w.size(); ++i) s += (i ? " " : "") + w[i];
        return s + ")";
    }
    s = "\n" + std::to_string(w.size()) + "\n(\n";
    for (const std::string& x : w) s += x + "\n";
    return s + ")\n";
}

// Reads the mesh of `caseDir` (region `region`), refusing time-directory meshes.
Source readCase(const fs::path& caseDir, const std::string& region) {
    Source s;
    for (const auto& e : fs::directory_iterator(caseDir)) {
        if (!e.is_directory()) continue;
        const std::string n = e.path().filename().string();
        if (n == "constant" || n == "system" || n.rfind("processor", 0) == 0) continue;
        const fs::path pm = region.empty() ? e.path() / "polyMesh" : e.path() / region / "polyMesh";
        if (fs::exists(pm / "points") || fs::exists(pm / "faces"))
            io::refuse(kTool, "a mesh in time directory " + n + " of " + caseDir.string());
    }
    const std::string dir = io::polyMeshDir(caseDir.string(), region);
    s.mesh = io::readPolyMesh(dir, &s.extras);
    std::string resolved;
    io::Lexer lx(io::readFileContents((fs::path(dir) / "points").string(), &resolved), resolved);
    io::FileHeader h;
    if (!io::readHeader(lx, h)) lx.error("missing FoamFile header");
    s.xyz = lx.readScalarList(3);
    io::ParseOptions po;
    po.caseDir = caseDir.string();
    s.overset = oversetLoaded(io::readDictionary((caseDir / "system" / "controlDict").string(), po));
    return s;
}

}  // namespace

int runMergeMeshes(const std::vector<std::string>& argv) {
    std::string masterRegion, addRegion, resultTime;
    std::vector<std::string> cases;
    bool overwrite = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-overwrite") {
                overwrite = true;
            } else if (s == "-masterRegion" && i + 1 < argv.size()) {
                masterRegion = argv[++i];
            } else if (s == "-addRegion" && i + 1 < argv.size()) {
                addRegion = argv[++i];
            } else if (s == "-resultTime" && i + 1 < argv.size()) {
                resultTime = argv[++i];
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela mergeMeshes [-overwrite] [-masterRegion <name>] [-addRegion <name>]\n"
                             "                        [-resultTime <time>] <masterCase> <addCase>\n"
                             "Append the mesh of <addCase> to the mesh of <masterCase>, as OpenFOAM's\n"
                             "mergeMeshes does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                cases.push_back(s);
            }
        }
        if (cases.size() != 2) throw std::runtime_error("expected <masterCase> <addCase> (vela mergeMeshes -help)");
        const fs::path masterDir(cases[0]), addDir(cases[1]);
        std::string addName = fs::path(cases[1]).lexically_normal().filename().string();
        if (addName.empty()) addName = fs::path(cases[1]).lexically_normal().parent_path().filename().string();
        if (addName.empty() || addName == "." || addName == "..")
            addName = fs::absolute(addDir).lexically_normal().filename().string();

        const io::ControlDict control = io::readControlDict(masterDir.string());
        // mergeMeshes' getRootCase: cleaned; "" or "." -> the working
        // directory; a relative path ending in ".." -> made absolute.
        auto rootCase = [](const std::string& c) {
            std::string p = fs::path(c).lexically_normal().string();
            while (p.size() > 1 && p.back() == '/') p.pop_back();
            if (p.empty() || p == ".") {
                std::string a = fs::path(absolutePath(".")).lexically_normal().string();
                while (a.size() > 1 && a.back() == '/') a.pop_back();
                return a;
            }
            if (p[0] != '/' && fs::path(p).filename() == "..") {
                std::string a = fs::path(absolutePath(".") + "/" + p).lexically_normal().string();
                while (a.size() > 1 && a.back() == '/') a.pop_back();
                return a;
            }
            return p;
        };
        std::cout << "Master:      \"" << rootCase(cases[0]) << "\"  region "
                  << (masterRegion.empty() ? "region0" : masterRegion) << "\nmesh to add: \"" << rootCase(cases[1])
                  << "\"  region " << (addRegion.empty() ? "region0" : addRegion) << "\n\nCreate Times\n";
        const io::ControlDict addControl = io::readControlDict(addDir.string());
        printOptimisationSwitches(control, kTool);
        printOptimisationSwitches(addControl, kTool);
        std::cout << "Reading master mesh for time = " << startTimeOf(control, masterDir.string()).name
                  << "\nCreate mesh\n\n";
        const Source M = readCase(masterDir, masterRegion);
        std::cout << "Reading mesh to add for time = " << startTimeOf(addControl, addDir.string()).name
                  << "\nCreate mesh\n\n";
        const Source A = readCase(addDir, addRegion);
        const label nPm = static_cast<label>(M.mesh.points.size());
        const label nCm = M.mesh.nCells;

        PolyMesh out;
        out.nCells = M.mesh.nCells + A.mesh.nCells;
        std::vector<double> xyz = M.xyz;
        xyz.insert(xyz.end(), A.xyz.begin(), A.xyz.end());
        for (std::size_t i = 0; i + 2 < xyz.size(); i += 3)
            out.points.emplace_back(static_cast<scalar>(xyz[i]), static_cast<scalar>(xyz[i + 1]),
                                    static_cast<scalar>(xyz[i + 2]));
        out.faceOffsets.push_back(0);
        std::vector<label> mFace(static_cast<std::size_t>(M.mesh.nFaces())),
            aFace(static_cast<std::size_t>(A.mesh.nFaces()));
        auto add = [&](const PolyMesh& m, label f, label pOff, label cOff, bool internal) {
            const label* v = m.face(f);
            for (label k = 0; k < m.faceSize(f); ++k) out.faceVertices.push_back(v[k] + pOff);
            out.faceOffsets.push_back(static_cast<label>(out.faceVertices.size()));
            out.owner.push_back(m.owner[static_cast<std::size_t>(f)] + cOff);
            if (internal) out.neighbour.push_back(m.neighbour[static_cast<std::size_t>(f)] + cOff);
            return out.nFaces() - 1;
        };
        for (label f = 0; f < M.mesh.nInternalFaces(); ++f)
            mFace[static_cast<std::size_t>(f)] = add(M.mesh, f, 0, 0, true);
        for (label f = 0; f < A.mesh.nInternalFaces(); ++f)
            aFace[static_cast<std::size_t>(f)] = add(A.mesh, f, nPm, nCm, true);

        // Patches: master's, then the added mesh's new ones.
        const std::size_t nMp = M.mesh.patches.size();
        std::vector<long> addTarget(A.mesh.patches.size(), -1);  // output patch of each added patch
        struct OutPatch {
            std::string name, type;
            const io::PatchInfo* info;
            bool overset;
            const Patch* src;  // the patch as read, for the log
        };
        std::string clashLog;
        std::vector<OutPatch> patches;
        for (std::size_t p = 0; p < nMp; ++p)
            patches.push_back(
                {M.mesh.patches[p].name, M.mesh.patches[p].type, &M.extras.patches[p], M.overset, &M.mesh.patches[p]});
        for (std::size_t q = 0; q < A.mesh.patches.size(); ++q) {
            const Patch& ap = A.mesh.patches[q];
            std::string name = ap.name;
            for (std::size_t p = 0; p < nMp; ++p)
                if (M.mesh.patches[p].name == ap.name) {
                    if (M.mesh.patches[p].type == ap.type)
                        addTarget[q] = static_cast<long>(p);
                    else {
                        name = ap.name + "_" + addName;
                        clashLog += "label patchIndex(const polyPatch& p) : Patch " + std::to_string(q) + " named " +
                                    ap.name + " in mesh " + addName +
                                    " already exists, but patch types  do not match.\nCreating a composite name as " +
                                    name + "\n";
                    }
                    break;
                }
            if (addTarget[q] >= 0) continue;
            for (std::size_t p = 0; p < patches.size(); ++p)
                if (patches[p].name == name) io::refuse(kTool, "two patches named " + name + " after renaming");
            addTarget[q] = static_cast<long>(patches.size());
            patches.push_back({name, ap.type, &A.extras.patches[q], A.overset, &ap});
        }
        io::MeshExtras ox;
        for (std::size_t p = 0; p < patches.size(); ++p) {
            Patch np;
            np.name = patches[p].name;
            np.type = patches[p].type;
            np.start = out.nFaces();
            if (p < nMp) {
                const Patch& mp = M.mesh.patches[p];
                if (mp.type == "cyclic" || mp.type == "cyclicAMI" || mp.type == "processor")
                    io::refuse(kTool, "coupled patch " + mp.name);
                for (label i = 0; i < mp.size; ++i)
                    mFace[static_cast<std::size_t>(mp.start + i)] = add(M.mesh, mp.start + i, 0, 0, false);
            }
            for (std::size_t q = 0; q < A.mesh.patches.size(); ++q) {
                if (addTarget[q] != static_cast<long>(p)) continue;
                const Patch& ap = A.mesh.patches[q];
                if (ap.type == "cyclic" || ap.type == "cyclicAMI" || ap.type == "processor")
                    io::refuse(kTool, "coupled patch " + ap.name);
                for (label i = 0; i < ap.size; ++i)
                    aFace[static_cast<std::size_t>(ap.start + i)] = add(A.mesh, ap.start + i, nPm, nCm, false);
            }
            np.size = out.nFaces() - np.start;
            io::Dictionary d = patches[p].info->dict;
            d.setText("type", patches[p].type);
            // Libraries load globally: either controlDict's overset library counts.
            io::PatchInfo info = patchEntry(np.name, d, kTool, M.overset || A.overset);
            out.patches.push_back(np);
            ox.patches.push_back(info);
        }

        // Zones.
        auto mergeZones = [&](const std::vector<io::Zone>& mz, const std::vector<io::Zone>& az,
                              const std::vector<label>& mMap, const std::vector<label>& aMap, label aOff,
                              std::vector<io::Zone>& dst) {
            std::vector<std::vector<std::pair<label, bool>>> members;
            for (const io::Zone& z : mz) {
                dst.push_back({z.name, z.type, {}, {}});
                members.emplace_back();
            }
            auto put = [&](const io::Zone& z, const std::vector<label>& map, label off) {
                std::size_t k = 0;
                while (k < dst.size() && dst[k].name != z.name) ++k;
                if (k == dst.size()) {
                    dst.push_back({z.name, z.type, {}, {}});
                    members.emplace_back();
                }
                for (std::size_t i = 0; i < z.labels.size(); ++i) {
                    const label l = z.labels[i];
                    const label n = map.empty() ? l + off : map[static_cast<std::size_t>(l)];
                    members[k].emplace_back(n, i < z.flipMap.size() && z.flipMap[i]);
                }
            };
            for (const io::Zone& z : mz) put(z, mMap, 0);
            for (const io::Zone& z : az) put(z, aMap, aOff);
            for (std::size_t k = 0; k < dst.size(); ++k) {
                std::sort(members[k].begin(), members[k].end());
                const bool faces = dst[k].type == "faceZone";
                for (const auto& [l, f] : members[k]) {
                    dst[k].labels.push_back(l);
                    if (faces) dst[k].flipMap.push_back(f);
                }
            }
        };
        mergeZones(M.extras.pointZones, A.extras.pointZones, {}, {}, nPm, ox.pointZones);
        mergeZones(M.extras.faceZones, A.extras.faceZones, mFace, aFace, 0, ox.faceZones);
        mergeZones(M.extras.cellZones, A.extras.cellZones, {}, {}, nCm, ox.cellZones);

        // Write.
        // The master's format, at the precision of the controlDict read last
        // (the added case's), as OpenFOAM's global default precision.
        io::WriteOptions wo = control.writeOptions();
        wo.precision = io::readControlDict(addDir.string()).writeOptions().precision;
        wo.pointsMinPrecision = 0;
        const fs::path regionPath = masterRegion.empty() ? fs::path() : fs::path(masterRegion);
        std::string timeName, location;
        fs::path outDir;
        if (overwrite) {
            timeName = startTimeOf(control, masterDir.string()).name;
            outDir = fs::path(io::polyMeshDir(masterDir.string(), masterRegion));
            location = (fs::path("constant") / regionPath / "polyMesh").string();
        } else {
            const double t = resultTime.empty() ? startTimeOf(control, masterDir.string()).value + control.deltaT
                                                : std::stod(resultTime);
            timeName = io::timeName(t, control);
            outDir = masterDir / timeName / regionPath / "polyMesh";
            location = (fs::path(timeName) / regionPath / "polyMesh").string();
        }
        // mergePolyMesh's log: addMesh (name clashes), then merge().
        {
            const int prec = addControl.writePrecision;
            std::vector<std::string> names;
            for (const OutPatch& op : patches) names.push_back(op.name);
            std::string dicts = "\n" + std::to_string(patches.size()) + "\n(\n";
            if (patches.size() <= 1) io::refuse(kTool, "a merged mesh with fewer than two patches (its log form)");
            for (const OutPatch& op : patches) {
                Patch src = *op.src;
                src.type = op.type;
                io::Dictionary d = op.info->dict;
                d.setText("type", op.type);
                const io::PatchInfo written = patchEntry(op.name, d, kTool, M.overset || A.overset);
                dicts += printedPatchDict(io::writtenPatchDict(src, &written), prec, kTool) + "\n";
            }
            dicts += ")\n";
            auto zoneNames = [](const std::vector<io::Zone>& z) {
                std::vector<std::string> n;
                for (const io::Zone& x : z) n.push_back(x.name);
                return n;
            };
            std::cout << "Writing combined mesh to " << timeName << "\n"
                      << clashLog << "patch names: " << wordListText(names) << "\npatch dicts: " << dicts << "\n"
                      << "point zone names: " << wordListText(zoneNames(ox.pointZones)) << "\n"
                      << "face zone names: " << wordListText(zoneNames(ox.faceZones)) << "\n"
                      << "cell zone names: " << wordListText(zoneNames(ox.cellZones)) << "\n";
            if (patches.size() != nMp) std::cout << "Copying old patches\nAdding new patches. \n";
            if (ox.pointZones.size() > M.extras.pointZones.size()) std::cout << "Adding new pointZones.\n";
            if (ox.cellZones.size() > M.extras.cellZones.size()) std::cout << "Adding new cellZones.\n";
            if (ox.faceZones.size() > M.extras.faceZones.size()) std::cout << "Adding new faceZones.\n";
            std::cout << "Reordering processor patches last\nEnd\n\n";
        }
        io::writePolyMesh(out, outDir.string(), wo, &ox, location);
        if (ox.cellZones.empty())
            io::writeZones({}, (outDir / "cellZones").string(), "regIOobject", "cellLabels", wo, location);
        if (ox.faceZones.empty())
            io::writeZones({}, (outDir / "faceZones").string(), "regIOobject", "faceLabels", wo, location);
        if (ox.pointZones.empty())
            io::writeZones({}, (outDir / "pointZones").string(), "regIOobject", "pointLabels", wo, location);
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela mergeMeshes):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
