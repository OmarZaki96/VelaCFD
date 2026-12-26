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
#include <cctype>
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

// OpenFOAM 13's list option values: "(a b)" or "N(a b)" of words or quoted
// names, or of tuples "((a b) (c d))"; each element's items.
std::vector<std::vector<std::string>> listOption13(const std::string& v, std::size_t tupleSize) {
    std::vector<std::string> toks;
    std::string cur;
    auto flush = [&] {
        if (!cur.empty()) toks.push_back(cur);
        cur.clear();
    };
    for (std::size_t i = 0; i < v.size(); ++i) {
        const char c = v[i];
        if (c == '"') {
            flush();
            std::size_t j = v.find('"', i + 1);
            if (j == std::string::npos) throw std::runtime_error("unterminated string in " + v);
            toks.push_back("\"" + v.substr(i + 1, j - i - 1));
            i = j;
        } else if (c == '(' || c == ')') {
            flush();
            toks.push_back(std::string(1, c));
        } else if (std::isspace(static_cast<unsigned char>(c))) {
            flush();
        } else {
            cur += c;
        }
    }
    flush();
    std::size_t k = 0;
    if (k < toks.size() && !toks[k].empty() && std::isdigit(static_cast<unsigned char>(toks[k][0]))) ++k;
    if (k >= toks.size() || toks[k] != "(" || toks.back() != ")") throw std::runtime_error("bad list " + v);
    std::vector<std::vector<std::string>> out;
    auto item = [](const std::string& t) { return t[0] == '"' ? t.substr(1) : t; };
    for (++k; k + 1 < toks.size();) {
        if (tupleSize == 1) {
            if (toks[k] == "(" || toks[k] == ")") throw std::runtime_error("bad list " + v);
            out.push_back({item(toks[k++])});
            continue;
        }
        if (toks[k] != "(") throw std::runtime_error("bad tuple list " + v);
        std::vector<std::string> t;
        for (++k; k < toks.size() && toks[k] != ")"; ++k) t.push_back(item(toks[k]));
        if (t.size() != tupleSize) throw std::runtime_error("bad tuple in " + v);
        out.push_back(t);
        ++k;
    }
    return out;
}

// OpenFOAM 13's mergeMeshes: -mesh/-region pick the mesh that receives the
// others (-addMeshes, -addRegions, -addMeshRegions, -addCases,
// -addCaseMeshes, -addCaseRegions, -addCaseMeshRegions), merged without
// stitching by mergePolyMesh + polyTopoChange: points and cells appended,
// a patch reused when one of the same name and type exists (else a new
// one, "<name>_<case name>" on a name clash), internal faces in
// upper-triangular order (per cell, the faces it masters by neighbour),
// boundary faces patch by patch in face order. Overwrites unless
// -noOverwrite. Zones are refused.
int runMergeMeshes13(const std::vector<std::string>& argv) {
    std::string caseDir = ".", meshName, region;
    bool noOverwrite = false, overwriteOpt = false;
    struct Add {
        fs::path caseDir;  // empty: this case
        std::string mesh, region;
    };
    // The option lists in OpenFOAM 13's order: -addMeshRegions, then
    // -addMeshes, then -addRegions; -addCaseMeshRegions, then -addCases,
    // -addCaseMeshes, -addCaseRegions.
    std::vector<Add> addMR, addM, addR, caseMR, caseC, caseM, caseR;
    for (std::size_t i = 0; i < argv.size(); ++i) {
        const std::string& s = argv[i];
        const bool more = i + 1 < argv.size();
        if (s == "-case" && more) {
            caseDir = argv[++i];
        } else if (s == "-mesh" && more) {
            meshName = argv[++i];
        } else if (s == "-region" && more) {
            region = argv[++i];
        } else if (s == "-noOverwrite") {
            noOverwrite = true;
        } else if (s == "-overwrite") {
            overwriteOpt = true;
        } else if (s == "-addMeshes" && more) {
            for (const auto& t : listOption13(argv[++i], 1)) addM.push_back({{}, t[0], ""});
        } else if (s == "-addRegions" && more) {
            for (const auto& t : listOption13(argv[++i], 1)) addR.push_back({{}, "", t[0]});
        } else if (s == "-addMeshRegions" && more) {
            for (const auto& t : listOption13(argv[++i], 2)) addMR.push_back({{}, t[0], t[1]});
        } else if (s == "-addCases" && more) {
            for (const auto& t : listOption13(argv[++i], 1)) caseC.push_back({t[0], "", ""});
        } else if (s == "-addCaseMeshes" && more) {
            for (const auto& t : listOption13(argv[++i], 2)) caseM.push_back({t[0], t[1], ""});
        } else if (s == "-addCaseRegions" && more) {
            for (const auto& t : listOption13(argv[++i], 2)) caseR.push_back({t[0], "", t[1]});
        } else if (s == "-addCaseMeshRegions" && more) {
            for (const auto& t : listOption13(argv[++i], 3)) caseMR.push_back({t[0], t[1], t[2]});
        } else if (!s.empty() && s[0] == '-') {
            io::refuse(kTool, s + " is not supported yet with OpenFOAM 13 cases");
        } else {
            throw std::runtime_error("unexpected argument " + s + " (vela mergeMeshes -help)");
        }
    }
    std::vector<Add> adds = addMR, caseAdds = caseMR;
    adds.insert(adds.end(), addM.begin(), addM.end());
    adds.insert(adds.end(), addR.begin(), addR.end());
    for (const auto* v : {&caseC, &caseM, &caseR}) caseAdds.insert(caseAdds.end(), v->begin(), v->end());
    const io::ControlDict control = io::readControlDict(caseDir);
    const StartTime s0 = startTimeOf(control, caseDir);
    std::cout << "Create time\n\n";
    printOptimisationSwitches(control, kTool);
    std::cout << "Create mesh " << (region.empty() ? std::string() : region + " ") << "for time = " << s0.name
              << "\n\n";
    if (overwriteOpt) std::cout << "Deprecated option 'overwrite' specified, this is now the default behaviour\n\n";
    auto localOf = [](const std::string& mesh, const std::string& rg) {
        fs::path p = mesh.empty() ? fs::path() : fs::path("meshes") / mesh;
        if (!rg.empty() && rg != "region0") p /= rg;
        return p;
    };
    struct Mesh13 {
        PolyMesh mesh;
        io::MeshExtras extras;
        std::vector<double> xyz;
        std::string caseName;
    };
    auto readMesh = [&](const fs::path& cdir, const fs::path& local) {
        for (const io::TimeDir& td : io::listTimes(cdir.string()))
            if (fs::exists(cdir / td.name / local / "polyMesh" / "faces"))
                io::refuse(kTool, "a mesh in time directory " + td.name + " of " + cdir.string());
        Mesh13 m;
        const std::string dir = (cdir / "constant" / local / "polyMesh").string();
        m.mesh = io::readPolyMesh(dir, &m.extras);
        if (!m.extras.cellZones.empty() || !m.extras.faceZones.empty() || !m.extras.pointZones.empty())
            io::refuse(kTool, "zones in a merged mesh (OpenFOAM 13 form not ported)");
        std::string resolved;
        io::Lexer lx(io::readFileContents((fs::path(dir) / "points").string(), &resolved), resolved);
        io::FileHeader h;
        if (!io::readHeader(lx, h)) lx.error("missing FoamFile header");
        m.xyz = lx.readScalarList(3);
        m.caseName = fs::absolute(cdir).lexically_normal().filename().string();
        if (m.caseName.empty()) m.caseName = fs::absolute(cdir).lexically_normal().parent_path().filename().string();
        return m;
    };
    const fs::path root(caseDir);
    const fs::path masterLocal = localOf(meshName, region);
    std::vector<Mesh13> meshes;
    meshes.push_back(readMesh(root, masterLocal));
    const std::string absCase = absolutePath(root);
    for (const Add& a : adds) {
        const std::string rg = a.region.empty() ? "region0" : a.region;
        const fs::path shown = (a.mesh.empty() ? fs::path() : fs::path("meshes") / a.mesh) / rg;
        std::cout << "Reading polyMesh \"" << shown.string() << "\"\n";
        meshes.push_back(readMesh(root, localOf(a.mesh, a.region)));
        std::cout << "Adding mesh \"" << (fs::path(absCase) / s0.name / shown).string() << "\"\n";
    }
    for (const Add& a : caseAdds) {
        const std::string rg = a.region.empty() ? "region0" : a.region;
        const fs::path shownLocal = (a.mesh.empty() ? fs::path() : fs::path("meshes") / a.mesh) / rg;
        // OpenFOAM 13's Time for the added case keeps the path as given
        // (path()/name(), cleaned), relative or not.
        std::string ac = a.caseDir.lexically_normal().generic_string();
        while (ac.size() > 1 && ac.back() == '/') ac.pop_back();
        if (ac.empty()) ac = ".";
        std::cout << "Reading polyMesh for case \"" << (fs::path(ac) / "constant" / shownLocal).string() << "\"\n";
        meshes.push_back(readMesh(a.caseDir, localOf(a.mesh, a.region)));
        // (a case's Time without its controlDict starts at 0)
        std::cout << "Adding mesh \"" << (fs::path(ac) / "0" / shownLocal).string() << "\"\n";
    }
    std::cout << "\nMerging all meshes\n";

    // mergePolyMesh: the patch list (names and types), each mesh's faces.
    std::vector<std::string> pNames, pTypes;
    std::vector<io::PatchInfo> pInfos;
    std::vector<Patch> pFirst;
    for (std::size_t p = 0; p < meshes[0].mesh.patches.size(); ++p) {
        pNames.push_back(meshes[0].mesh.patches[p].name);
        pTypes.push_back(meshes[0].mesh.patches[p].type);
        pInfos.push_back(meshes[0].extras.patches[p]);
        pFirst.push_back(meshes[0].mesh.patches[p]);
    }
    std::vector<double> xyz;
    std::vector<std::vector<label>> faces;
    std::vector<label> own, nei, regionOf;
    label nCells = 0, nPoints = 0;
    for (std::size_t k = 0; k < meshes.size(); ++k) {
        const Mesh13& m = meshes[k];
        std::vector<label> patchIdx(m.mesh.patches.size());
        for (std::size_t p = 0; p < m.mesh.patches.size(); ++p) {
            const Patch& pp = m.mesh.patches[p];
            if (pp.type == "processor" || pp.type == "processorCyclic") io::refuse(kTool, "processor patch " + pp.name);
            if (k == 0) {
                patchIdx[p] = static_cast<label>(p);
                continue;
            }
            bool nameFound = false;
            label found = -1;
            for (std::size_t q = 0; q < pNames.size() && found < 0; ++q)
                if (pNames[q] == pp.name) {
                    if (pTypes[q] == pp.type)
                        found = static_cast<label>(q);
                    else
                        nameFound = true;
                }
            if (found < 0) {
                found = static_cast<label>(pNames.size());
                std::string name = pp.name;
                if (nameFound) {
                    name += "_" + m.caseName;
                    std::cout << "label patchIndex(const polyPatch& p) : Patch " << p << " named " << pp.name
                              << " in mesh " << m.caseName << " already exists, but patch types  do not match.\n"
                              << "Creating a composite name as " << name << "\n";
                }
                pNames.push_back(name);
                pTypes.push_back(pp.type);
                pInfos.push_back(m.extras.patches[p]);
                pFirst.push_back(pp);
            }
            patchIdx[p] = found;
        }
        xyz.insert(xyz.end(), m.xyz.begin(), m.xyz.end());
        for (label f = 0; f < m.mesh.nFaces(); ++f) {
            std::vector<label> fv(m.mesh.face(f), m.mesh.face(f) + m.mesh.faceSize(f));
            for (label& v : fv) v += nPoints;
            faces.push_back(std::move(fv));
            own.push_back(m.mesh.owner[static_cast<std::size_t>(f)] + nCells);
            if (f < m.mesh.nInternalFaces()) {
                nei.push_back(m.mesh.neighbour[static_cast<std::size_t>(f)] + nCells);
                regionOf.push_back(-1);
            } else {
                nei.push_back(-1);
                regionOf.push_back(patchIdx[static_cast<std::size_t>(m.mesh.whichPatch(f))]);
            }
        }
        nPoints += static_cast<label>(m.xyz.size() / 3);
        nCells += m.mesh.nCells;
    }
    // polyTopoChange::getFaceOrder.
    const std::size_t nF = faces.size();
    std::vector<std::vector<label>> cellFaces(static_cast<std::size_t>(nCells));
    for (std::size_t f = 0; f < nF; ++f) {
        cellFaces[static_cast<std::size_t>(own[f])].push_back(static_cast<label>(f));
        if (nei[f] >= 0) cellFaces[static_cast<std::size_t>(nei[f])].push_back(static_cast<label>(f));
    }
    std::vector<label> newOrder;  // new -> old
    newOrder.reserve(nF);
    for (label c = 0; c < nCells; ++c) {
        std::vector<std::pair<label, label>> nb;  // (neighbour, face)
        for (label f : cellFaces[static_cast<std::size_t>(c)]) {
            const std::size_t fu = static_cast<std::size_t>(f);
            if (nei[fu] < 0) continue;
            const label other = nei[fu] == c ? own[fu] : nei[fu];
            if (c < other) nb.emplace_back(other, f);
        }
        std::stable_sort(nb.begin(), nb.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        for (const auto& x : nb) newOrder.push_back(x.second);
    }
    const label nInternal = static_cast<label>(newOrder.size());
    std::vector<label> pSize(pNames.size(), 0);
    for (std::size_t f = 0; f < nF; ++f)
        if (regionOf[f] >= 0) ++pSize[static_cast<std::size_t>(regionOf[f])];
    for (std::size_t p = 0; p < pNames.size(); ++p)
        for (std::size_t f = 0; f < nF; ++f)
            if (regionOf[f] == static_cast<label>(p)) newOrder.push_back(static_cast<label>(f));
    PolyMesh out;
    out.nCells = nCells;
    for (std::size_t i = 0; i + 2 < xyz.size(); i += 3)
        out.points.emplace_back(static_cast<scalar>(xyz[i]), static_cast<scalar>(xyz[i + 1]),
                                static_cast<scalar>(xyz[i + 2]));
    out.faceOffsets.push_back(0);
    for (std::size_t i = 0; i < newOrder.size(); ++i) {
        const std::size_t f = static_cast<std::size_t>(newOrder[i]);
        for (label v : faces[f]) out.faceVertices.push_back(v);
        out.faceOffsets.push_back(static_cast<label>(out.faceVertices.size()));
        out.owner.push_back(own[f]);
        if (static_cast<label>(i) < nInternal) out.neighbour.push_back(nei[f]);
    }
    io::MeshExtras ox;
    ox.topoChangeNote = true;  // (the polyTopoChange owner note)
    label start = nInternal;
    for (std::size_t p = 0; p < pNames.size(); ++p) {
        Patch np = pFirst[p];
        np.name = pNames[p];
        np.start = start;
        np.size = pSize[p];
        start += np.size;
        if (np.type == "cyclic" || np.type == "cyclicAMI" || np.type == "nonConformalCyclic")
            io::refuse(kTool, "coupled patch " + np.name);
        out.patches.push_back(np);
        ox.patches.push_back(pInfos[p]);
    }
    io::WriteOptions wo = control.writeOptions();
    wo.pointsMinPrecision = 0;
    std::string timeName = "constant";
    fs::path outDir = root / "constant" / masterLocal / "polyMesh";
    if (noOverwrite) {
        timeName = io::timeName(s0.value + control.deltaT, control);
        outDir = root / timeName / masterLocal / "polyMesh";
    }
    std::cout << "Writing mesh to \"" << timeName << "\"\n";
    io::writePolyMesh(out, outDir.string(), wo, &ox, (fs::path(timeName) / masterLocal / "polyMesh").string());
    std::cout << "End\n\n";
    return 0;
}

}  // namespace

int runMergeMeshes(const std::vector<std::string>& argv) {
    std::string masterRegion, addRegion, resultTime;
    std::vector<std::string> cases;
    bool overwrite = false;
    try {
        {
            std::string c = ".";
            bool of13Opts = false;
            for (std::size_t i = 0; i < argv.size(); ++i) {
                if (argv[i] == "-case" && i + 1 < argv.size()) c = argv[i + 1];
                for (const char* o : {"-addMeshes", "-addRegions", "-addMeshRegions", "-addCases", "-addCaseMeshes",
                                      "-addCaseRegions", "-addCaseMeshRegions", "-mesh", "-noOverwrite"})
                    if (argv[i] == o) of13Opts = true;
            }
            if (of13Opts || io::isFoundationCase(c)) return runMergeMeshes13(argv);
        }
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
