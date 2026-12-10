// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela refinementLevel`: OpenFOAM v1912's refinementLevel, matched
// black-box:
//  - cell volumes sorted (stable); a bin starts at the first volume above
//    1.1 times the current bin's lowest; each bin is written as cellSet
//    vol<i> (labelHashSet order);
//  - level = (number of bins - 1 - bin); <startTime>/refinementLevel is
//    written as a volScalarField (dimensions 1/s, as OpenFOAM's), patches
//    calculated with the owner cells' values (constraint patches keep their
//    type);
//  - cells with a neighbour two or more levels finer are raised one level,
//    sweeping the cells in order until nothing changes; they go to cellSet
//    refCells.
#include "vela/utilities/refinement_level.hpp"

#include <algorithm>
#include <filesystem>
#include <iostream>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>

#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/geometry.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "refinementLevel";

// Iteration order of an OpenFOAM labelHashSet constructed with `requested`
// buckets and filled in `inserted` order (repeats ignored): identity hash,
// power-of-two capacity (at least 8), new entries at the head of their
// bucket, doubled once size/capacity exceeds 0.8.
std::vector<label> hashSetOrder(const std::vector<label>& inserted, label requested) {
    auto canonical = [](label n) -> std::size_t {
        std::size_t c = 8;
        while (c < static_cast<std::size_t>(n)) c *= 2;
        return c;
    };
    std::size_t cap = canonical(requested);
    std::vector<std::vector<label>> table(cap);
    std::set<label> seen;
    auto rehash = [&](std::size_t newCap) {
        std::vector<std::vector<label>> nt(newCap);
        for (const auto& bucket : table)
            for (label k : bucket) {
                auto& b = nt[static_cast<std::size_t>(k) & (newCap - 1)];
                b.insert(b.begin(), k);
            }
        table.swap(nt);
        cap = newCap;
    };
    for (label k : inserted) {
        if (!seen.insert(k).second) continue;
        auto& b = table[static_cast<std::size_t>(k) & (cap - 1)];
        b.insert(b.begin(), k);
        if (static_cast<double>(seen.size()) / static_cast<double>(cap) > 0.8) rehash(canonical(static_cast<label>(2 * cap)));
    }
    std::vector<label> out;
    for (const auto& bucket : table) out.insert(out.end(), bucket.begin(), bucket.end());
    return out;
}

std::string header(const std::string& cls, const std::string& location, const std::string& object,
                   const io::WriteOptions& wo) {
    std::string s = io::fileHeader(cls, location, object, wo);
    if (const std::size_t a = s.find("    arch "); a != std::string::npos) s.erase(a, s.find('\n', a) + 1 - a);
    return s;
}

void writeCellSet(const fs::path& setsDir, const std::string& name, const std::vector<label>& keys,
                  const io::WriteOptions& wo) {
    std::string body;
    if (keys.size() <= 10) {
        body = std::to_string(keys.size()) + "(";
        for (std::size_t i = 0; i < keys.size(); ++i) body += (i ? " " : "") + std::to_string(keys[i]);
        body += ")";
    } else {
        body = "\n" + std::to_string(keys.size()) + "\n(\n";
        for (label k : keys) body += std::to_string(k) + "\n";
        body += ")\n";
    }
    fs::create_directories(setsDir);
    io::WriteOptions ascii = wo;
    ascii.binary = false;
    io::writeFileContents((setsDir / name).string(), header("cellSet", "constant/polyMesh/sets", name, ascii) + body +
                                                         io::fileFooter(),
                          wo.compress);
}

}  // namespace

int runRefinementLevel(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela refinementLevel [-case <dir>]\n"
                             "Determine the refinement levels of a refined cartesian mesh from its cell\n"
                             "volumes, as OpenFOAM's refinementLevel does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela refinementLevel -help)");
            }
        }
        const fs::path root(caseDir);
        const io::ControlDict control = io::readControlDict(caseDir);
        const io::WriteOptions wo = control.writeOptions();
        io::TimeDir start{control.startTime, io::timeName(control.startTime, control)};
        if (!io::listTimes(caseDir).empty()) start = io::startTimeDir(caseDir, control);
        std::error_code ec;
        for (const io::TimeDir& td : io::listTimes(caseDir))
            if (fs::exists(root / td.name / "polyMesh" / "faces", ec) ||
                fs::exists(root / td.name / "polyMesh" / "faces.gz", ec))
                io::refuse(kTool, "a mesh in a time directory (" + td.name + "/polyMesh)");
        std::cout << "Create time\n\nCreate polyMesh for time = " << start.name << "\n\n";
        const std::string pmDir = io::polyMeshDir(caseDir);
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(pmDir, &extras, false);
        for (const Patch& p : mesh.patches)
            if (p.type != "patch" && p.type != "wall" && p.type != "empty" && p.type != "symmetryPlane" &&
                p.type != "symmetry" && p.type != "wedge")
                io::refuse(kTool, "patch " + p.name + " of type " + p.type);
        std::cout << "Dividing cells into bins depending on cell volume.\nThis will correspond to refinement levels "
                     "for a mesh with only 2x2x2 refinement\nThe upper range for every bin is always 1.1 times the "
                     "lower range to allow for some truncation error.\n\n";
        std::cout.precision(6);
        const MeshGeometry geo = computeGeometry(mesh);
        const std::size_t nCells = static_cast<std::size_t>(mesh.nCells);
        if (nCells == 0) io::refuse(kTool, "a mesh without cells");
        std::vector<std::size_t> order(nCells);
        std::iota(order.begin(), order.end(), std::size_t{0});
        std::stable_sort(order.begin(), order.end(),
                         [&](std::size_t a, std::size_t b) { return geo.cellVolumes[a] < geo.cellVolumes[b]; });
        std::vector<std::vector<label>> bins(1);
        std::vector<double> lower{static_cast<double>(geo.cellVolumes[order[0]])};
        std::vector<double> upper{1.1 * lower.back()};
        for (std::size_t i = 0; i < nCells; ++i) {
            const double v = geo.cellVolumes[order[i]];
            if (v > upper.back()) {
                std::cout << "Collected " << bins.back().size() << " elements in bin " << lower.back() << " .. "
                          << upper.back() << "\n";
                bins.emplace_back();
                lower.push_back(v);
                upper.push_back(1.1 * lower.back());
                std::cout << "Creating new bin " << lower.back() << " .. " << upper.back() << "\n";
            }
            bins.back().push_back(static_cast<label>(order[i]));
        }
        std::cout << "\nVolume bins:\n";
        const fs::path setsDir = fs::path(pmDir) / "sets";
        for (std::size_t b = 0; b < bins.size(); ++b) {
            const std::string name = "vol" + std::to_string(b);
            std::cout << "    " << lower[b] << " .. " << upper[b] << "  : writing " << bins[b].size()
                      << " cells to cellSet " << name << "\n";
            writeCellSet(setsDir, name, hashSetOrder(bins[b], static_cast<label>(bins[b].size())), wo);
        }

        std::vector<label> level(nCells, 0);
        for (std::size_t b = 0; b < bins.size(); ++b)
            for (label c : bins[b]) level[static_cast<std::size_t>(c)] = static_cast<label>(bins.size() - b - 1);
        std::vector<double> internal(level.begin(), level.end());
        std::vector<std::vector<double>> patchValues(mesh.patches.size());
        for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
            std::cout << "Setting field for patch \n";
            const Patch& pt = mesh.patches[p];
            for (label k = 0; k < pt.size; ++k)
                patchValues[p].push_back(internal[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(pt.start + k)])]);
        }
        std::cout << "Determined current refinement level and writing to refinementLevel (as volScalarField; for "
                     "post processing)\n\"region0/refinementLevel\" (as labelIOList; for meshing)\n\n";
        {
            auto valueText = [&](const std::vector<double>& vals) {
                bool same = !vals.empty();
                for (double x : vals) same = same && x == vals[0];
                if (same || vals.empty()) {
                    std::ostringstream os;
                    os.precision(control.writePrecision);
                    os << "uniform " << (vals.empty() ? 0.0 : vals[0]) << ";\n";
                    return os.str();
                }
                std::string r = "nonuniform List<scalar> \n";
                io::appendScalarList(r, vals.data(), vals.size(), 1, wo);
                if (wo.binary) {
                    while (!r.empty() && r.back() == '\n') r.pop_back();
                } else if (r.back() != '\n') {
                    r += '\n';
                }
                return r + ";\n";
            };
            std::string t = io::fileHeader("volScalarField", start.name, "refinementLevel", wo);
            const std::size_t a = t.find("    arch ");
            if (a != std::string::npos) {
                const std::string archLine = t.substr(a, t.find('\n', a) + 1 - a);
                t.erase(a, archLine.size());
                if (wo.binary) {
                    const std::size_t c = t.find("    class ");
                    if (c != std::string::npos) t.insert(t.find('\n', c) + 1, archLine);
                }
            }
            t += "dimensions      [0 0 -1 0 0 0 0];\n\n\ninternalField   " + valueText(internal) + "\nboundaryField\n{\n";
            for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
                const Patch& pt = mesh.patches[p];
                const bool constraint = pt.type != "patch" && pt.type != "wall";
                t += "    " + pt.name + "\n    {\n        type            " +
                     (constraint ? pt.type : std::string("calculated")) + ";\n";
                if (!constraint) t += "        value           " + valueText(patchValues[p]);
                t += "    }\n";
            }
            t += "}\n" + io::fileFooter();
            fs::create_directories(root / start.name);
            io::writeFileContents((root / start.name / "refinementLevel").string(), t, wo.compress);
        }

        // 2:1 limit: raise cells with a neighbour two or more levels above.
        std::vector<std::vector<label>> cellCells(nCells);
        for (label f = 0; f < mesh.nInternalFaces(); ++f) {
            const label o = mesh.owner[static_cast<std::size_t>(f)], n = mesh.neighbour[static_cast<std::size_t>(f)];
            cellCells[static_cast<std::size_t>(o)].push_back(n);
            cellCells[static_cast<std::size_t>(n)].push_back(o);
        }
        std::vector<label> refCells;
        std::set<label> inRef;
        for (;;) {
            const std::size_t old = inRef.size();
            for (std::size_t c = 0; c < nCells; ++c)
                for (label n : cellCells[c])
                    if (level[static_cast<std::size_t>(n)] > level[c] + 1) {
                        if (inRef.insert(static_cast<label>(c)).second) refCells.push_back(static_cast<label>(c));
                        ++level[c];
                        break;
                    }
            if (inRef.size() == old) break;
            std::cout << "Added an additional " << inRef.size() - old << " cells to satisfy 1:2 refinement level\n";
        }
        if (!refCells.empty()) {
            std::cout << "Collected " << refCells.size()
                      << " cells that need to be refined to get closer to overall 2:1 refinement level limit\n"
                         "Written cells to be refined to cellSet refCells\n\n";
            writeCellSet(setsDir, "refCells", hashSetOrder(refCells, 100), wo);
            std::cout << "After refinement this tool can be run again to see if the 2:1 limit is observed all over "
                         "the mesh\n\n";
        } else {
            std::cout << "All cells in the mesh observe the 2:1 refinement level limit\n\n";
        }
        std::cout << "\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela refinementLevel):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
