// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela createExternalCoupledPatchGeometry <patchGroup>`: writes the
// patchPoints and patchFaces files of an externalCoupled group, as OpenFOAM
// v1912's utility does:
//  - regions: -region <name>, or -regions '(a b ...)', else region0; they
//    are sorted, and the group directory is <commsDir>/<regions joined by
//    '_'>/<patchGroup> (the region part left out for region0 alone);
//  - per region, the patches whose name matches the patch group (a word,
//    or a regular expression in double quotes), or if none does, the
//    patches of the matching groups; in patch order;
//  - per patch "<header>\n<n>\n(\n<items, one per line>\n)\n\n" with the
//    header "// Patch: <region> <patch>": the patch points in order of first
//    use in its faces (at writePrecision) and the faces in those local
//    numbers.
// On an OpenFOAM 13/14 case the argument is a field name instead: the
// field's externalCoupled patches (externalCoupled, externalCoupledTemperature)
// write <commsDir>[/<region>]/patchPoints and patchFaces, with the commsDir
// of the first one, per patch "# Patch: <patch>\n<n>\n(\n...\n)\n\n".
#include "vela/utilities/create_external_coupled_patch_geometry.hpp"

#include <algorithm>
#include <filesystem>
#include <iostream>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/lexer.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "createExternalCoupledPatchGeometry";

std::vector<double> readPointsDouble(const fs::path& dir) {
    std::string resolved;
    io::Lexer lx(io::readFileContents((dir / "points").string(), &resolved), resolved);
    io::FileHeader h;
    if (!io::readHeader(lx, h)) lx.error("missing FoamFile header");
    return lx.readScalarList(3);
}

// A list of words in OpenFOAM's "(a b c)" form (or a single word).
std::vector<std::string> wordList(const std::string& s) {
    std::string t = s;
    for (char& c : t)
        if (c == '(' || c == ')' || c == '"') c = ' ';
    std::istringstream is(t);
    std::vector<std::string> out;
    for (std::string w; is >> w;) out.push_back(w);
    return out;
}

std::string num(double v, int precision) {
    std::string s;
    io::appendScalar(s, v, precision);
    return s;
}

bool externalCoupledType(const std::string& t) { return t == "externalCoupled" || t == "externalCoupledTemperature"; }

// OpenFOAM 13/14: `createExternalCoupledPatchGeometry <fieldName>`.
int runFoundation(const std::vector<std::string>& argv) {
    std::string caseDir = ".", region, field;
    for (std::size_t i = 0; i < argv.size(); ++i) {
        const std::string& s = argv[i];
        auto value = [&]() -> std::string {
            if (i + 1 >= argv.size()) throw std::runtime_error(s + " needs a value");
            return argv[++i];
        };
        if (s == "-case") {
            caseDir = value();
        } else if (s == "-region") {
            region = value();
        } else if (s == "-help" || s == "-h" || s == "--help") {
            std::cout << "Usage: vela createExternalCoupledPatchGeometry [-case <dir>] [-region <name>] <fieldName>\n"
                         "Write the geometry of a field's externalCoupled patches, as OpenFOAM 13/14's\n"
                         "createExternalCoupledPatchGeometry does.\n";
            return 0;
        } else if (!s.empty() && s[0] == '-') {
            io::refuse(kTool, s + " is not supported yet");
        } else if (field.empty()) {
            field = s;
        } else {
            throw std::runtime_error("unexpected argument " + s);
        }
    }
    if (field.empty()) throw std::runtime_error("missing the fieldName argument");
    if (region == "region0") region.clear();
    const fs::path root(caseDir);
    const io::ControlDict control = io::readControlDict(caseDir);
    const int prec = control.writeOptions().precision;
    const std::string time = io::timeName(control.startTime, control);
    std::cout << "Create time\n\n"
              << "Create mesh " << (region.empty() ? "" : region + " ") << "for time = " << time << "\n\n";
    const fs::path meshDir = root / "constant" / region / "polyMesh";
    io::MeshExtras extras;
    const PolyMesh mesh = io::readPolyMesh(meshDir.string(), &extras, false);
    fs::path fieldPath = root / time / region / field;
    if (!fs::exists(fieldPath) && fs::exists(fieldPath.string() + ".gz")) fieldPath += ".gz";
    if (!fs::exists(fieldPath)) {
        std::cout << "Field " << field << " not found\n\nEnd\n\n";
        return 0;
    }
    const io::FieldData fd = io::readField(fieldPath.string(), &extras.patches);
    if (io::fieldComponents(fd.className) == 0) {
        std::cout << "Field " << field << " not found\n\nEnd\n\n";
        return 0;
    }
    std::vector<std::size_t> coupled;
    for (std::size_t p = 0; p < fd.patches.size() && p < mesh.patches.size(); ++p)
        if (externalCoupledType(fd.patches[p].type)) coupled.push_back(p);
    if (coupled.empty()) {
        std::cout << "Field " << field << " found, but does not have any externalCoupled boundary conditions\n\nEnd\n\n";
        return 0;
    }
    std::cout << "Generating external coupled geometry for field " << field << "\n";
    // A patch's directory: its commsDir (with $FOAM_CASE expanded), then the
    // region. Every patch makes its own; the first one's gets the files.
    auto baseDir = [&](const io::Dictionary& d) {
        std::string comms = d.get<std::string>("commsDir");
        for (const char* var : {"${FOAM_CASE}", "$FOAM_CASE", "<case>"}) {
            const std::size_t i = comms.find(var);
            if (i != std::string::npos)
                comms.replace(i, std::string(var).size(), fs::absolute(root).lexically_normal().string());
        }
        std::string ds = (fs::path(comms) / (region.empty() ? "." : region)).lexically_normal().string();
        while (ds.size() > 1 && ds.back() == '/') ds.pop_back();
        return fs::path(ds);
    };
    for (std::size_t p : coupled) fs::create_directories(baseDir(fd.patches[p].dict));
    const io::Dictionary& first = fd.patches[coupled[0]].dict;
    const fs::path dir = baseDir(first);
    const bool log = first.getOrDefault<bool>("log", false);
    if (log)
        std::cout << "writing collated patch points to: \"" << (dir / "patchPoints").string() << "\"\n"
                  << "writing collated patch faces to: \"" << (dir / "patchFaces").string() << "\"\n";
    const std::vector<double> xyz = readPointsDouble(meshDir);
    std::string pts, fcs;
    for (std::size_t p : coupled) {
        const Patch& pp = mesh.patches[p];
        std::unordered_map<label, label> local;
        std::vector<label> order;
        std::string faces;
        for (label f = pp.start; f < pp.start + pp.size; ++f) {
            const label* v = mesh.face(f);
            const label nv = mesh.faceSize(f);
            faces += std::to_string(nv) + "(";
            for (label j = 0; j < nv; ++j) {
                auto [it, added] = local.emplace(v[j], static_cast<label>(order.size()));
                if (added) order.push_back(v[j]);
                faces += (j ? " " : "") + std::to_string(it->second);
            }
            faces += ")\n";
        }
        const std::string header = "# Patch: " + pp.name + "\n";
        pts += header + std::to_string(order.size()) + "\n(\n";
        for (label q : order) {
            const std::size_t k = 3 * static_cast<std::size_t>(q);
            pts += "(" + num(xyz[k], prec) + " " + num(xyz[k + 1], prec) + " " + num(xyz[k + 2], prec) + ")\n";
        }
        pts += ")\n\n";
        fcs += header + std::to_string(pp.size) + "\n(\n" + faces + ")\n\n";
    }
    io::writeFileContents((dir / "patchPoints").string(), pts, false);
    io::writeFileContents((dir / "patchFaces").string(), fcs, false);
    // The patch conditions go out of scope: each removes the lock file.
    for (std::size_t p : coupled) {
        if (!fd.patches[p].dict.getOrDefault<bool>("log", false)) continue;
        std::cout << "externalCoupled: removing lock file\n";
    }
    std::error_code ec;
    fs::remove(dir / "OpenFOAM.lock", ec);
    std::cout << "\nEnd\n\n";
    return 0;
}

}  // namespace

int runCreateExternalCoupledPatchGeometry(const std::vector<std::string>& argv) {
    std::string caseDir = ".", commsDir, group;
    std::vector<std::string> regions;
    bool haveRegion = false;
    try {
        if (io::foundationDialect()) return runFoundation(argv);
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            auto value = [&]() -> std::string {
                if (i + 1 >= argv.size()) throw std::runtime_error(s + " needs a value");
                return argv[++i];
            };
            if (s == "-case") {
                caseDir = value();
            } else if (s == "-region") {
                regions = {value()};
                haveRegion = true;
            } else if (s == "-regions") {
                const std::vector<std::string> r = wordList(value());
                if (!haveRegion) regions = r;
            } else if (s == "-commsDir") {
                commsDir = value();
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela createExternalCoupledPatchGeometry [-case <dir>] [-region <name>]\n"
                             "       [-regions '(a b)'] [-commsDir <dir>] <patchGroup>\n"
                             "Write the patch points and faces of an externalCoupled group, as OpenFOAM's\n"
                             "createExternalCoupledPatchGeometry does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else if (group.empty()) {
                group = s;
            } else {
                throw std::runtime_error("unexpected argument " + s);
            }
        }
        if (group.empty()) throw std::runtime_error("missing the patchGroup argument");
        if (regions.empty()) regions = {"region0"};
        std::stable_sort(regions.begin(), regions.end());
        const fs::path root(caseDir);
        const fs::path comms = commsDir.empty() ? root / "comms" : fs::path(commsDir);
        std::string composite;
        if (!(regions.size() == 1 && regions[0] == "region0"))
            for (std::size_t i = 0; i < regions.size(); ++i) composite += (i ? "_" : "") + regions[i];
        // A word, or (quoted) a regular expression.
        const bool isRegex = group.size() >= 2 && group.front() == '"' && group.back() == '"';
        if (isRegex) group = group.substr(1, group.size() - 2);
        const std::regex re(isRegex ? group : std::string("x"));
        auto matches = [&](const std::string& n) { return isRegex ? std::regex_match(n, re) : n == group; };
        fs::path dir = comms / composite / group;
        dir = dir.lexically_normal();
        std::string ds = dir.string();
        while (ds.size() > 1 && ds.back() == '/') ds.pop_back();
        dir = fs::path(ds);
        fs::create_directories(dir);
        const io::ControlDict control = io::readControlDict(caseDir);
        const int prec = control.writeOptions().precision;
        const std::string shown = isRegex ? "\"" + group + "\"" : group;
        std::string pts = "// Group: " + shown + "\n", fcs = "// Group: " + shown + "\n";
        std::cout << "externalCoupled: writing geometry to \"" << dir.string() << "\"\n";
        for (const std::string& r : regions) {
            const fs::path rdir = r == "region0" ? fs::path() : fs::path(r);
            std::cout << "Create mesh " << r << " for time = " << io::timeName(control.startTime, control) << "\n\n";
            const fs::path meshDir = root / "constant" / rdir / "polyMesh";
            io::MeshExtras extras;
            const PolyMesh mesh = io::readPolyMesh(meshDir.string(), &extras, false);
            const std::vector<double> xyz = readPointsDouble(meshDir);
            // Patches whose name matches; if none, those of matching groups.
            std::vector<char> chosen(mesh.patches.size(), 0);
            bool any = false;
            for (std::size_t p = 0; p < mesh.patches.size(); ++p)
                if (matches(mesh.patches[p].name)) chosen[p] = any = true;
            if (!any)
                for (std::size_t p = 0; p < mesh.patches.size(); ++p)
                    for (const std::string& g : extras.patches[p].groups)
                        if (matches(g)) chosen[p] = 1;
            for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
                if (!chosen[p]) continue;
                const Patch& pp = mesh.patches[p];
                std::unordered_map<label, label> local;
                std::vector<label> order;
                std::string faces;
                for (label f = pp.start; f < pp.start + pp.size; ++f) {
                    const label* v = mesh.face(f);
                    const label nv = mesh.faceSize(f);
                    faces += std::to_string(nv) + "(";
                    for (label j = 0; j < nv; ++j) {
                        auto [it, added] = local.emplace(v[j], static_cast<label>(order.size()));
                        if (added) order.push_back(v[j]);
                        faces += (j ? " " : "") + std::to_string(it->second);
                    }
                    faces += ")\n";
                }
                const std::string header = "// Patch: " + r + " " + pp.name + "\n";
                pts += header + std::to_string(order.size()) + "\n(\n";
                for (label q : order) {
                    const std::size_t k = 3 * static_cast<std::size_t>(q);
                    pts += "(" + num(xyz[k], prec) + " " + num(xyz[k + 1], prec) + " " + num(xyz[k + 2], prec) + ")\n";
                }
                pts += ")\n\n";
                fcs += header + std::to_string(pp.size) + "\n(\n" + faces + ")\n\n";
                std::cout << "externalCoupled: mesh " << r << ", patch " << pp.name << ": writing " << order.size()
                          << " points to \"" << (dir / "patchPoints").string() << "\"\n"
                          << "externalCoupled: mesh " << r << ", patch " << pp.name << ": writing " << pp.size
                          << " faces to \"" << (dir / "patchFaces").string() << "\"\n";
            }
        }
        io::writeFileContents((dir / "patchPoints").string(), pts, false);
        io::writeFileContents((dir / "patchFaces").string(), fcs, false);
        std::cout << "\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela createExternalCoupledPatchGeometry):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
