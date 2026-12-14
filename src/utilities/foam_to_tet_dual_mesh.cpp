// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela foamToTetDualMesh`: OpenFOAM v1912's foamToTetDualMesh. The case
// holds a second mesh, constant/tetDualMesh/polyMesh, whose
// pointDualAddressing file gives, for every one of its points, the cell
// (index + 1 > 0) or boundary face (-(face + 1) < 0) of the case's mesh
// that point stands for, or 0 for none. Every vol field of the selected time
// is converted into a point field of the tetDualMesh: a point takes its
// cell's value, its face's boundary value as reading the field leaves it,
// or zero. The point fields go to <time>/tetDualMesh/, with calculated
// patches (constraint patches keep their type).
//
// Times: the first time after constant by default, -time <t> the nearest,
// -latestTime the last, -constant allows constant itself.
//
// Refused where v1912 reads outside its fields or its result is not plain
// copying: a point mapped to a face of an empty patch (v1912 reads past the
// zero-size patch field), coupled patches on either mesh, symmetry or wedge
// patches on the tetDualMesh with non-scalar fields (their point patch
// fields transform the copied values), -region, controlDict libs.
#include "vela/utilities/foam_to_tet_dual_mesh.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>

#include "field_files.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/utilities/foam_hash.hpp"

namespace vela::utilities {

namespace {

namespace fs = std::filesystem;
constexpr const char* kTool = "foamToTetDualMesh";

#include "patch_field_types.inc"

// Patch field types v1912's foamToTetDualMesh knows: libfiniteVolume's
// (patchSummary's base list without generic); it loads no other library.
bool knownPatchType(const std::string& cls, const std::string& type) {
    for (const ClassTypes& c : patchFieldTypes()) {
        if (cls != c.cls) continue;
        std::istringstream in(c.base);
        std::string t;
        while (in >> t)
            if (t == type && t != "generic") return true;
    }
    return false;
}

void fatal(const std::string& msg, int line) {
    std::cout.flush();
    std::cerr << "\n\n--> FOAM FATAL ERROR: \n"
              << msg << "\n\n    From function int main(int, char**)\n"
              << "    in file foamToTetDualMesh.C at line " << line << ".\n\nFOAM exiting\n\n";
}

bool fileExists(const fs::path& p) {
    std::error_code ec;
    return fs::exists(p, ec) || fs::exists(fs::path(p.string() + ".gz"), ec);
}

// fileName::isBackup: "~" at the end, or extension bak/BAK/old/save.
bool isBackup(const std::string& s) {
    if (s.empty()) return false;
    if (s.back() == '~') return true;
    const auto dot = s.rfind('.');
    if (dot == std::string::npos || dot == 0) return false;
    const std::string ext = s.substr(dot + 1);
    return ext == "bak" || ext == "BAK" || ext == "old" || ext == "save";
}

struct Kind {
    const char* vol;
    const char* point;
    const char* type;
    int nc;
};
constexpr Kind kKinds[] = {{"volScalarField", "pointScalarField", "scalar", 1},
                           {"volVectorField", "pointVectorField", "vector", 3},
                           {"volSphericalTensorField", "pointSphericalTensorField", "sphericalTensor", 1},
                           {"volSymmTensorField", "pointSymmTensorField", "symmTensor", 6},
                           {"volTensorField", "pointTensorField", "tensor", 9}};

}  // namespace

int runFoamToTetDualMesh(const std::vector<std::string>& argv) {
    try {
        std::string caseDir = ".";
        bool latest = false, withConstant = false, hasTime = false;
        double timeValue = 0;
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-time" && i + 1 < argv.size()) {
                hasTime = true;
                timeValue = std::stod(argv[++i]);
            } else if (s == "-latestTime") {
                latest = true;
            } else if (s == "-constant") {
                withConstant = true;
            } else if (s == "-noZero" || s == "-overwrite") {
                // Accepted and unused, as in v1912.
            } else if (s == "-region") {
                io::refuse(kTool, "-region (only the default region is converted)");
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela foamToTetDualMesh [-case <dir>] [-time <t>] [-latestTime] [-constant]\n"
                             "Convert polyMesh results to tetDualMesh.\n";
                return 0;
            } else {
                throw std::runtime_error("foamToTetDualMesh: unknown argument " + s);
            }
        }

        io::Case c(caseDir);
        refuseControlDictLibs(caseDir, kTool, c.parseOptions());
        std::cout << "Create time\n\n";

        // Times as Time::findTimes lists them: constant, then numeric times.
        std::vector<io::TimeDir> times{{0.0, "constant"}};
        for (const io::TimeDir& t : io::listTimes(caseDir)) times.push_back(t);
        std::size_t startTime = 0;
        if (hasTime) {
            long nearest = -1;
            double best = 1e300;  // GREAT
            for (std::size_t i = 1; i < times.size(); ++i) {
                const double diff = std::fabs(times[i].value - timeValue);
                if (diff < best) best = diff, nearest = static_cast<long>(i);
            }
            if (nearest < 0) io::refuse(kTool, "-time with no time directories (v1912 indexes before its list)");
            startTime = static_cast<std::size_t>(nearest);
        }
        if (latest) startTime = times.size() - 1;
        if (!withConstant && startTime + 1 < times.size() && times[startTime].name == "constant") ++startTime;
        const std::string timeName = times[startTime].name;

        // polyMesh::findInstance: the selected time, then earlier ones, then constant.
        auto meshInstance = [&](const std::string& sub) {
            for (std::size_t i = startTime + 1; i-- > 0;) {
                const fs::path d = fs::path(caseDir) / times[i].name / sub / "polyMesh";
                if (fileExists(d / "faces")) return d;
            }
            return fs::path(caseDir) / "constant" / sub / "polyMesh";
        };

        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(meshInstance("").string(), &extras);
        for (const Patch& p : mesh.patches)
            if (isCoupledPatchType(p.type)) io::refuse(kTool, "coupled patch " + p.name + " (" + p.type + ")");
        std::cout << "Create mesh for time = " << timeName << "\n\n";

        std::cout << "Create tetDualMesh for time = " << timeName << "\n\n";
        const fs::path tetDir = meshInstance("tetDualMesh");
        io::MeshExtras tetExtras;
        const PolyMesh tet = io::readPolyMesh(tetDir.string(), &tetExtras, false);
        for (const Patch& p : tet.patches)
            if (isCoupledPatchType(p.type))
                io::refuse(kTool, "coupled patch " + p.name + " (" + p.type + ") on the tetDualMesh");

        const fs::path mapPath = tetDir / "pointDualAddressing";
        const std::vector<label> map = io::readSetLabels(mapPath.string());
        if (static_cast<label>(map.size()) != tet.nPoints()) {
            fatal("Size " + std::to_string(map.size()) + " of addressing map \"" +
                      fs::absolute(mapPath).lexically_normal().string() + "\"" +
                      " differs from number of points in mesh " + std::to_string(tet.nPoints()),
                  192);
            return 1;
        }

        // Owning patch of every boundary face of the mesh.
        const label nInternal = mesh.nInternalFaces();
        std::vector<int> facePatch(static_cast<std::size_t>(mesh.nBoundaryFaces()), -1);
        for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi)
            for (label f = 0; f < mesh.patches[pi].size; ++f)
                facePatch[static_cast<std::size_t>(mesh.patches[pi].start - nInternal + f)] = static_cast<int>(pi);

        label nCells = 0, nPatchFaces = 0, nUnmapped = 0;
        for (const label index : map) {
            if (index > 0) {
                if (index - 1 >= mesh.nCells) io::refuse(kTool, "pointDualAddressing names a cell past the mesh");
                ++nCells;
            } else if (index == 0) {
                ++nUnmapped;
            } else {
                const label facei = -index - 1;
                if (facei < nInternal) {
                    fatal("Face " + std::to_string(facei) + " from index " + std::to_string(index) +
                              " is not a boundary face. nInternalFaces:" + std::to_string(nInternal),
                          222);
                    return 1;
                }
                if (facei >= mesh.nFaces()) io::refuse(kTool, "pointDualAddressing names a face past the mesh");
                const Patch& p =
                    mesh.patches[static_cast<std::size_t>(facePatch[static_cast<std::size_t>(facei - nInternal)])];
                if (p.type == "empty")
                    io::refuse(kTool, "point mapped to face " + std::to_string(facei) + " of empty patch " + p.name +
                                          " (v1912 reads past the empty patch field)");
                ++nPatchFaces;
            }
        }
        std::cout << "tetDualMesh points : " << tet.nPoints() << " of which mapped to\n"
                  << "    cells       : " << nCells << "\n"
                  << "    patch faces : " << nPatchFaces << "\n"
                  << "    not mapped  : " << nUnmapped << "\n\n";

        // IOobjectList(mesh, time): every file with a FoamFile header, in
        // HashTable(128) order; lookupClass copies them into a table sized
        // for the whole list.
        const fs::path timeDir = fs::path(caseDir) / timeName;
        std::vector<std::string> names;
        std::map<std::string, std::string> cls;
        std::error_code ec;
        for (const auto& e : fs::directory_iterator(timeDir, ec)) {
            if (!e.is_regular_file(ec)) continue;
            std::string n = e.path().filename().string();
            if (n.empty() || n[0] == '.' || isBackup(n)) continue;
            if (n.size() > 3 && n.compare(n.size() - 3, 3, ".gz") == 0) n.resize(n.size() - 3);
            const std::string k = fieldClass((timeDir / n).string());
            if (k.empty() || cls.count(n)) continue;
            cls[n] = k;
            names.push_back(n);
        }
        std::sort(names.begin(), names.end());
        FoamHashOrder all(128);
        for (const std::string& n : names) all.insert(n);
        const std::vector<std::string> allOrder = all.keys();

        const io::WriteOptions wo = c.control().writeOptions();
        std::vector<label> sizes;
        for (const Patch& p : mesh.patches) sizes.push_back(p.size);
        const fs::path outDir = timeDir / "tetDualMesh";
        const std::string location = timeName + "/tetDualMesh";

        for (const Kind& kind : kKinds) {
            FoamHashOrder subset(std::max<std::size_t>(8, allOrder.size()));
            for (const std::string& n : allOrder)
                if (cls[n] == kind.vol) subset.insert(n);
            const std::vector<std::string> fields = subset.keys();
            if (kind.nc > 1 || std::string(kind.type) != "scalar") {
                for (const Patch& p : tet.patches)
                    if (!fields.empty() && kind.nc > 1 &&
                        (p.type == "symmetryPlane" || p.type == "symmetry" || p.type == "wedge"))
                        io::refuse(kTool, std::string(kind.vol) + " fields with " + p.type + " patch " + p.name +
                                              " on the tetDualMesh (its point patch field transforms the values)");
            }
            for (const std::string& name : fields) {
                std::cout << "Converting " << kind.vol << ' ' << name << "\n";
                const std::string path = (timeDir / name).string();
                io::FieldData f = io::readField(path, &extras.patches, &sizes, mesh.nCells, c.parseOptions());
                const std::size_t nc = static_cast<std::size_t>(kind.nc);
                const std::vector<double> cellValues = f.internalValues(static_cast<std::size_t>(mesh.nCells));
                for (const io::PatchFieldData& pd : f.patches)
                    if (!knownPatchType(kind.vol, pd.type))
                        io::refuse(kTool, path + ": patch " + pd.name + " type " + pd.type +
                                              " (v1912's foamToTetDualMesh loads only libfiniteVolume and fails"
                                              " on it as an unknown patchField type)");
                rewritePatchesAsRead(f, cellValues, kind.nc, mesh, wo, path, kTool, name);

                // Patch values as constructing the field leaves them: the
                // value entry, or what the patch type evaluates to on reading.
                std::vector<std::vector<double>> patchValues(mesh.patches.size());
                for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
                    const Patch& mp = mesh.patches[pi];
                    const std::string& type = f.patches[pi].type;
                    std::vector<double>& pv = patchValues[pi];
                    pv = f.patchValues(pi, static_cast<std::size_t>(mp.size));
                    if (!pv.empty() || mp.size == 0) continue;
                    const bool copiesCells =
                        type == "zeroGradient" || (kind.nc == 1 && (type == "slip" || type == "symmetry" ||
                                                                    type == "symmetryPlane" || type == "wedge"));
                    if (copiesCells) {
                        for (label i = 0; i < mp.size; ++i) {
                            const auto o = static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(mp.start + i)]);
                            pv.insert(pv.end(), cellValues.begin() + static_cast<std::ptrdiff_t>(o * nc),
                                      cellValues.begin() + static_cast<std::ptrdiff_t>((o + 1) * nc));
                        }
                    } else if (type == "noSlip") {
                        pv.assign(static_cast<std::size_t>(mp.size) * nc, 0.0);
                    }
                }

                std::vector<double> values(map.size() * nc, 0.0);
                for (std::size_t pt = 0; pt < map.size(); ++pt) {
                    const label index = map[pt];
                    const double* src = nullptr;
                    if (index > 0) {
                        src = &cellValues[static_cast<std::size_t>(index - 1) * nc];
                    } else if (index < 0) {
                        const label facei = -index - 1;
                        const std::size_t pi =
                            static_cast<std::size_t>(facePatch[static_cast<std::size_t>(facei - nInternal)]);
                        const std::size_t local = static_cast<std::size_t>(facei - mesh.patches[pi].start);
                        if (patchValues[pi].size() < (local + 1) * nc)
                            io::refuse(kTool, "point mapped to patch " + mesh.patches[pi].name + " of " + name + " (" +
                                                  f.patches[pi].type + ": its value is not a copy of the cells)");
                        src = &patchValues[pi][local * nc];
                    }
                    if (src) std::copy(src, src + nc, values.begin() + static_cast<std::ptrdiff_t>(pt * nc));
                }

                std::string out = io::fileHeader(kind.point, location, name, wo);
                out += "dimensions      " + f.dimensions.toString() + ";\n\n\n";
                // A long list starts and ends on lines of its own ("List<T> \nN\n(...)\n;").
                std::string entry = entryText(values, kind.nc, kind.type, wo);
                const std::string head = "nonuniform List<" + std::string(kind.type) + "> ";
                if (entry.rfind(head, 0) == 0 && entry.find('\n') != std::string::npos &&
                    std::isdigit(static_cast<unsigned char>(entry[head.size()])))
                    entry.insert(head.size(), "\n"), entry += "\n";
                out += "internalField   " + entry + ";\n\n";
                out += "boundaryField\n{\n";
                for (const Patch& p : tet.patches) {
                    const bool constraint =
                        p.type == "empty" || p.type == "symmetryPlane" || p.type == "symmetry" || p.type == "wedge";
                    out += "    " + p.name + "\n    {\n        type            " +
                           (constraint ? p.type : std::string("calculated")) + ";\n    }\n";
                }
                out += "}\n" + io::fileFooter();
                fs::create_directories(outDir);
                io::writeFileContents((outDir / name).string(), out, wo.compress);
            }
        }
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela foamToTetDualMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
