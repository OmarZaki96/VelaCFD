// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela splitMeshRegions -cellZones|-cellZonesOnly [-overwrite]`: OpenFOAM's
// splitMeshRegions, as v1912 writes it:
//  - regions: with -cellZones the cells connected without crossing a cell
//    zone boundary, numbered from the lowest cell; with -cellZonesOnly one
//    region per cell zone. A region takes its zone's name, else domain<i>;
//  - interfaces (region pairs sharing faces) are numbered in the order of
//    OpenFOAM's 128-bucket hash table of edges; each adds two mappedWall
//    patches <a>_to_<b> and <b>_to_<a> after the original patches;
//  - each region is a subset of the mesh (as subsetMesh): its faces of the
//    original patches, then its side of every interface, pointing out of
//    it; patches without faces are removed;
//  - volume fields of the start time are mapped, interface patches are
//    calculated with value 0; constant/cellToRegion and
//    <time>/cellToRegion hold the region of every cell.
#include "vela/utilities/split_mesh_regions.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>

#include "field_files.hpp"
#include "mesh_subset.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/utilities/foam_hash.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

// Bob Jenkins' lookup3 hashword (public domain), as OpenFOAM's Hasher.
std::uint32_t rot(std::uint32_t x, int k) { return (x << k) | (x >> (32 - k)); }

std::uint32_t hashWord(std::uint32_t k, std::uint32_t seed) {
    std::uint32_t a = 0xdeadbeefu + (1u << 2) + seed, b = a, c = a;
    a += k;
    c ^= b;
    c -= rot(b, 14);
    a ^= c;
    a -= rot(c, 11);
    b ^= a;
    b -= rot(a, 25);
    c ^= b;
    c -= rot(b, 16);
    a ^= c;
    a -= rot(c, 4);
    b ^= a;
    b -= rot(a, 14);
    c ^= b;
    c -= rot(b, 24);
    return c;
}

// Region pairs in OpenFOAM's iteration order of an edge hash table with
// 128 buckets: by bucket, the latest inserted first within a bucket.
// OpenFOAM 14's printTable: columns right-aligned to their widest entry,
// two spaces apart, dashes under the heading.
template <std::size_t N>
void printTable(const std::vector<std::array<std::string, N>>& table) {
    std::array<std::size_t, N> w{};
    for (const auto& row : table)
        for (std::size_t j = 0; j < N; ++j) w[j] = std::max(w[j], row[j].size());
    for (std::size_t i = 0; i < table.size(); ++i) {
        if (i == 1) {
            for (std::size_t j = 0; j < N; ++j) std::cout << (j ? "  " : "") << std::string(w[j], '-');
            std::cout << '\n';
        }
        for (std::size_t j = 0; j < N; ++j)
            std::cout << (j ? "  " : "") << std::string(w[j] - table[i][j].size(), ' ') << table[i][j];
        std::cout << '\n';
    }
}

std::vector<std::pair<label, label>> hashOrder(const std::vector<std::pair<label, label>>& inserted) {
    constexpr std::uint32_t kBuckets = 128;
    if (inserted.size() > kBuckets)
        io::refuse("splitMeshRegions", "more than 128 interfaces between regions are not supported yet");
    std::vector<std::vector<std::pair<label, label>>> buckets(kBuckets);
    for (const auto& e : inserted) {
        const std::uint32_t h =
            hashWord(static_cast<std::uint32_t>(e.second), hashWord(static_cast<std::uint32_t>(e.first), 0));
        buckets[h % kBuckets].push_back(e);
    }
    std::vector<std::pair<label, label>> out;
    for (auto& b : buckets) out.insert(out.end(), b.rbegin(), b.rend());
    return out;
}

void writeLabels(const fs::path& path, const std::string& location, const std::vector<label>& v,
                 const io::WriteOptions& wo) {
    std::string s = io::fileHeader("labelList", location, path.filename().string(), wo);
    if (!io::foundationDialect() && io::esiVersion() >= 2412)
        io::appendLabelIOList(s, v.data(), v.size(), wo);  // (v2412: UList::writeList's layout)
    else if (!wo.binary && v.size() > 1 && std::all_of(v.begin(), v.end(), [&](label x) { return x == v[0]; }))
        s += std::to_string(v.size()) + "{" + std::to_string(v[0]) + "}\n";  // OpenFOAM's uniform list
    else {
        if (io::foundationVersion() >= 14 && !wo.binary) s += '\n';  // (OpenFOAM 14: a blank line first)
        io::appendLabelList(s, v.data(), v.size(), wo);
    }
    s += io::fileFooter();
    io::writeFileContents(path.string(), s, wo.compress);
}

}  // namespace

namespace {
bool& privateAddressing() {
    static bool on = false;
    return on;
}
}  // namespace

void setSplitMeshRegionsPrivateAddressing(bool on) { privateAddressing() = on; }

int runSplitMeshRegions(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    bool cellZones = false, cellZonesOnly = false, overwrite = false, noOverwrite = false;
    std::string defaultRegionName;  // OpenFOAM Foundation's -defaultRegionName
    // OpenFOAM 14: -cellZones takes the zones to split off ("all", or a
    // list); the cells of other zones go with the unzoned cells.
    std::vector<std::string> zoneList;
    bool zoneListGiven = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-cellZones") {
                cellZones = true;
                if (i + 1 < argv.size() && !argv[i + 1].empty() && argv[i + 1][0] != '-') {
                    zoneListGiven = true;
                    std::string w;
                    for (char ch : argv[++i] + " ") {
                        if (ch == ' ' || ch == '\t' || ch == '(' || ch == ')' || ch == '"') {
                            if (!w.empty()) zoneList.push_back(w);
                            w.clear();
                        } else {
                            w += ch;
                        }
                    }
                }
            } else if (s == "-cellZonesOnly") {
                cellZonesOnly = true;
            } else if (s == "-overwrite") {
                overwrite = true;
            } else if (s == "-noOverwrite") {
                noOverwrite = true;
            } else if ((s == "-defaultRegionName" || s == "-defaultRegion") && i + 1 < argv.size()) {
                defaultRegionName = argv[++i];
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela splitMeshRegions -cellZones|-cellZonesOnly [-overwrite] [-defaultRegionName "
                             "<name>]\n"
                             "       [-case <dir>]\n"
                             "Split the mesh into regions (one per cell zone) with mappedWall patches between\n"
                             "them, as OpenFOAM's splitMeshRegions does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse("splitMeshRegions", s + " is not supported yet");
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela splitMeshRegions -help)");
            }
        }
        if (!cellZones && !cellZonesOnly)
            io::refuse("splitMeshRegions", "regions other than cell zones (-cellZones, -cellZonesOnly)");
        // (OpenFOAM 13 overwrites unless -noOverwrite.)
        if (io::isFoundationCase(caseDir)) overwrite = !noOverwrite;
        if (noOverwrite && !io::isFoundationCase(caseDir))
            io::refuse("splitMeshRegions", "-noOverwrite is not an option of this OpenFOAM version");

        const fs::path root(caseDir);
        const io::ControlDict control = io::readControlDict(caseDir);
        io::WriteOptions wo = control.writeOptions();
        wo.pointsMinPrecision = 0;
        // Without time directories, firstTime and latestTime pick constant/,
        // whose fields are written as time 0.
        const double t0 = control.startFrom == "startTime" ? control.startTime : 0.0;
        io::TimeDir start{t0, io::timeName(t0, control)};
        {
            // OpenFOAM's Time: the startTime value itself (startFrom startTime).
            const StartTime s0 = startTimeOf(control, caseDir);
            start = io::TimeDir{s0.value, s0.name};
        }
        std::cout << "Create time\n\n";
        printOptimisationSwitches(control, "splitMeshRegions");
        std::cout << "Create mesh for time = " << start.name << "\n\n";
        // OpenFOAM 13 overwrites by default (-noOverwrite to write a new
        // time); -overwrite is deprecated there.
        if (io::foundationDialect()) {
            if (overwrite)
                std::cout << "Deprecated option 'overwrite' specified, this is now the default behaviour\n\n";
            overwrite = !noOverwrite;
        }
        // Without overwriting, OpenFOAM advances the time by deltaT
        // (runTime++) and writes the region meshes and fields there.
        const double tOut = overwrite ? start.value : start.value + control.deltaT;
        const io::TimeDir out = overwrite ? start : io::TimeDir{tOut, io::timeName(tOut, control)};
        // OpenFOAM v2412: the full log (interface patches, the steps of
        // every region).
        const bool esi2412 = !io::foundationDialect() && io::esiVersion() >= 2412;
        // OpenFOAM 14: tables of regions and interfaces, every step named.
        const bool of14log = io::foundationVersion() >= 14;
        if (of14log) std::cout << "Creating single patch per inter-region interface\n\n";
        if (esi2412) {
            std::cout << "Creating single patch per inter-region interface.\n\n";
            if (cellZonesOnly)
                std::cout << "Using current cellZones to split mesh into regions. This requires all cells to be in "
                             "one and only one cellZone.\n\n";
            else
                std::cout << "Trying to match regions to existing cell zones.\n\n";
        }

        const std::string pmDir = io::polyMeshDir(caseDir);
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(pmDir, &extras);
        const label nCells = mesh.nCells, nInternal = mesh.nInternalFaces();

        std::vector<char> skipZone(extras.cellZones.size(), 0);
        std::vector<std::size_t> zoneOrder;
        if (zoneListGiven) {
            if (!io::isFoundationCase(caseDir))
                throw std::runtime_error("unexpected argument after -cellZones (vela splitMeshRegions -help)");
            // Region i is the i-th listed zone ("all": every zone in order).
            std::vector<std::size_t> order;
            for (const std::string& n : zoneList) {
                if (n == "all") {
                    order.clear();
                    for (std::size_t z = 0; z < extras.cellZones.size(); ++z) order.push_back(z);
                    break;
                }
                std::size_t z = 0;
                while (z < extras.cellZones.size() && extras.cellZones[z].name != n) ++z;
                if (z == extras.cellZones.size()) throw std::runtime_error("Cell zone '" + n + "' not found.");
                if (std::find(order.begin(), order.end(), z) == order.end()) order.push_back(z);
            }
            std::fill(skipZone.begin(), skipZone.end(), 1);
            for (std::size_t z : order) skipZone[z] = 0;
            zoneOrder = order;
            // (OpenFOAM 14's default name of unzoned regions.)
            if (defaultRegionName.empty()) defaultRegionName = "region";
        }

        // Zone of every cell.
        std::vector<label> zoneOf(static_cast<std::size_t>(nCells), -1);
        for (std::size_t z = 0; z < extras.cellZones.size(); ++z)
            for (label c : extras.cellZones[z].labels) {
                if (skipZone[z]) break;
                if (zoneOf[static_cast<std::size_t>(c)] >= 0)
                    io::refuse("splitMeshRegions", "cells in more than one cell zone");
                zoneOf[static_cast<std::size_t>(c)] = static_cast<label>(z);
            }

        // Regions.
        std::vector<label> region(static_cast<std::size_t>(nCells), -1);
        label nRegions = 0;
        if (zoneListGiven) {
            // OpenFOAM 14: one region per listed zone, whatever its
            // connectivity, then one for the cells outside them all.
            std::vector<label> idx(extras.cellZones.size(), -1);
            for (std::size_t i = 0; i < zoneOrder.size(); ++i) idx[zoneOrder[i]] = static_cast<label>(i);
            const label nz = static_cast<label>(zoneOrder.size());
            bool unzoned = false;
            for (label c = 0; c < nCells; ++c) {
                const label z = zoneOf[static_cast<std::size_t>(c)];
                region[static_cast<std::size_t>(c)] = z >= 0 ? idx[static_cast<std::size_t>(z)] : nz;
                unzoned = unzoned || z < 0;
            }
            nRegions = nz + (unzoned ? 1 : 0);
            if (nRegions == 1) {
                std::cout << "Only one region identified. Doing nothing.\n\nEnd\n\n";
                return 0;
            }
        } else if (cellZonesOnly) {
            for (label c = 0; c < nCells; ++c) {
                if (zoneOf[static_cast<std::size_t>(c)] < 0)
                    io::refuse("splitMeshRegions", "-cellZonesOnly with cells outside every cell zone");
                region[static_cast<std::size_t>(c)] = zoneOf[static_cast<std::size_t>(c)];
            }
            nRegions = static_cast<label>(extras.cellZones.size());
        } else {
            std::vector<std::vector<label>> nbrs(static_cast<std::size_t>(nCells));
            for (label f = 0; f < nInternal; ++f) {
                const label o = mesh.owner[static_cast<std::size_t>(f)],
                            n = mesh.neighbour[static_cast<std::size_t>(f)];
                if (zoneOf[static_cast<std::size_t>(o)] != zoneOf[static_cast<std::size_t>(n)]) continue;
                nbrs[static_cast<std::size_t>(o)].push_back(n);
                nbrs[static_cast<std::size_t>(n)].push_back(o);
            }
            for (label c = 0; c < nCells; ++c) {
                if (region[static_cast<std::size_t>(c)] >= 0) continue;
                std::vector<label> stack{c};
                region[static_cast<std::size_t>(c)] = nRegions;
                while (!stack.empty()) {
                    const label x = stack.back();
                    stack.pop_back();
                    for (label y : nbrs[static_cast<std::size_t>(x)])
                        if (region[static_cast<std::size_t>(y)] < 0) {
                            region[static_cast<std::size_t>(y)] = nRegions;
                            stack.push_back(y);
                        }
                }
                ++nRegions;
            }
        }
        // (Coupled faces across two regions are inter-region interfaces in
        // OpenFOAM: not decoded.)
        for (const Patch& p : mesh.patches) {
            if (p.coupling.neighbourPatch.empty() || p.type.rfind("cyclic", 0) != 0) continue;
            for (const Patch& q : mesh.patches) {
                if (q.name != p.coupling.neighbourPatch) continue;
                if (q.size != p.size) io::refuse("splitMeshRegions", "coupled patch " + p.name + " of another size");
                for (label i = 0; i < p.size; ++i)
                    if (region[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(p.start + i)])] !=
                        region[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(q.start + i)])])
                        io::refuse("splitMeshRegions", "coupled patch " + p.name + " faces between two regions");
            }
        }
        std::vector<label> regionZone(static_cast<std::size_t>(nRegions), -1),
            regionCells(static_cast<std::size_t>(nRegions), 0);
        for (label c = 0; c < nCells; ++c) {
            regionZone[static_cast<std::size_t>(region[static_cast<std::size_t>(c)])] =
                zoneOf[static_cast<std::size_t>(c)];
            ++regionCells[static_cast<std::size_t>(region[static_cast<std::size_t>(c)])];
        }
        if (zoneListGiven)
            for (std::size_t i = 0; i < zoneOrder.size(); ++i) regionZone[i] = static_cast<label>(zoneOrder[i]);
        std::vector<std::string> names;
        for (label r = 0; r < nRegions; ++r) {
            const label z = regionZone[static_cast<std::size_t>(r)];
            for (label q = 0; q < r; ++q)
                if (z >= 0 && regionZone[static_cast<std::size_t>(q)] == z)
                    io::refuse("splitMeshRegions", "cell zone " + extras.cellZones[static_cast<std::size_t>(z)].name +
                                                       " in more than one connected region");
            names.push_back(z >= 0 ? extras.cellZones[static_cast<std::size_t>(z)].name : "domain" + std::to_string(r));
        }
        // OpenFOAM Foundation's -defaultRegionName: the regions outside every
        // cell zone are <name>1, <name>2, ... in region order, or <name> when
        // there is only one (v1912: domain<region index>).
        if (zoneListGiven) {
            for (label r = 0; r < nRegions; ++r)
                if (regionZone[static_cast<std::size_t>(r)] < 0) names[static_cast<std::size_t>(r)] = defaultRegionName;
        } else if (!defaultRegionName.empty()) {
            const auto nUnzoned = std::count(regionZone.begin(), regionZone.end(), label(-1));
            label k = 1;
            for (label r = 0; r < nRegions; ++r)
                if (regionZone[static_cast<std::size_t>(r)] < 0)
                    names[static_cast<std::size_t>(r)] = nUnzoned == 1 && defaultRegionName != "region"
                                                             ? defaultRegionName
                                                             : defaultRegionName + std::to_string(k++);
        }
        if (!of14log) std::cout << "\nNumber of regions:" << nRegions << "\n\n";
        if (of14log) {
            std::vector<std::array<std::string, 3>> table{{"Region", "nCells", "cellZone"}};
            for (label r = 0; r < nRegions; ++r) {
                const label z = regionZone[static_cast<std::size_t>(r)];
                table.push_back({names[static_cast<std::size_t>(r)],
                                 std::to_string(regionCells[static_cast<std::size_t>(r)]),
                                 z >= 0 ? extras.cellZones[static_cast<std::size_t>(z)].name : std::string("<none>")});
            }
            printTable(table);
            std::cout << "\n";
        }

        // Region of every cell.
        writeLabels(root / "constant" / "cellToRegion", "constant", region, wo);
        // (objectPath: the case's absolute path.)
        const std::string casePath = [&] {
            std::string a = fs::absolute(root).lexically_normal().string();
            while (a.size() > 1 && a.back() == '/') a.pop_back();
            return a;
        }();
        if (esi2412)
            std::cout << "Writing region per cell file (for manual decomposition) to \"" << casePath
                      << "/constant/cellToRegion\"\n\n";
        {
            io::FieldData f;
            f.name = "cellToRegion";
            // (OpenFOAM 14: an internal field, without patches.)
            const bool internalOnly = io::foundationVersion() >= 14;
            f.className = internalOnly ? "volScalarField::Internal" : "volScalarField";
            f.nComponents = 1;
            f.internalUniform = false;
            for (label r : region) f.internal.push_back(static_cast<double>(r));
            for (std::size_t q = 0; q < mesh.patches.size() && !internalOnly; ++q) {
                io::PatchFieldData pd;
                pd.name = mesh.patches[q].name;
                pd.type = io::isConstraintPatchType(mesh.patches[q].type) ? mesh.patches[q].type : "zeroGradient";
                pd.dict.setText("type", pd.type);
                f.patches.push_back(std::move(pd));
            }
            fs::create_directories(root / start.name);
            io::writeField((root / start.name / "cellToRegion").string(), f, start.name, wo);
            if (of14log)
                std::cout << "Writing region index per cell as a labelList to \"constant/cellToRegion\"\n\n"
                             "Writing region index per cell as a volScalarField::Internal to \""
                          << start.name << "/cellToRegion\"\n\n";
            if (esi2412)
                std::cout << "Writing region per cell as volScalarField to \"" << casePath << "/" << start.name
                          << "/cellToRegion\"\n\n";
        }
        if (!of14log) std::cout << "Region\tCells\n------\t-----\n";
        for (label r = 0; r < nRegions && !of14log; ++r)
            std::cout << r << '\t' << regionCells[static_cast<std::size_t>(r)] << '\n';
        if (!of14log) std::cout << "\nRegion\tZone\tName\n------\t----\t----\n";
        for (label r = 0; r < nRegions && !of14log; ++r) {
            const label z = regionZone[static_cast<std::size_t>(r)];
            // (v2412: the region's zones as a list.)
            if (esi2412)
                std::cout << r << '\t' << (z >= 0 ? "(" + std::to_string(z) + ")" : std::string("()")) << '\t'
                          << names[static_cast<std::size_t>(r)] << '\n';
            else
                std::cout << r << '\t' << z << '\t' << names[static_cast<std::size_t>(r)] << '\n';
        }

        // Interfaces.
        std::vector<std::pair<label, label>> inserted;
        std::map<std::pair<label, label>, label> faceCount;
        for (label f = 0; f < nInternal; ++f) {
            const label a = region[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])];
            const label b = region[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])];
            if (a == b) continue;
            const std::pair<label, label> k{std::min(a, b), std::max(a, b)};
            if (faceCount[k]++ == 0) inserted.push_back(k);
        }
        const auto interfaces = hashOrder(inserted);
        std::map<std::pair<label, label>, label> interfaceIndex;
        if (!of14log)
            std::cout << "\nSizes of interfaces between regions:\n\nInterface\tRegion\tRegion\tFaces\n"
                         "---------\t------\t------\t-----\n";
        std::vector<std::array<std::string, 4>> itable{{"Interface", "Owner Region", "Neighbour Region", "nFaces"}};
        for (std::size_t i = 0; i < interfaces.size(); ++i) {
            interfaceIndex[interfaces[i]] = static_cast<label>(i);
            const std::string& a = names[static_cast<std::size_t>(interfaces[i].first)];
            const std::string& b = names[static_cast<std::size_t>(interfaces[i].second)];
            if (of14log)
                itable.push_back({a + "_to_" + b, a, b, std::to_string(faceCount[interfaces[i]])});
            else
                std::cout << i << "\t\t" << interfaces[i].first << '\t' << interfaces[i].second << '\t'
                          << faceCount[interfaces[i]] << '\n';
        }
        if (of14log && !interfaces.empty()) {
            printTable(itable);
            std::cout << "\n";
        }

        // Fields of the start time.
        const fs::path tdir = root / start.name;
        std::vector<std::pair<std::string, io::FieldData>> fields;
        std::vector<label> sizes;
        for (const auto& patch : mesh.patches) sizes.push_back(patch.size);
        for (const auto& [name, cls] : fieldsIn(tdir)) {
            // (OpenFOAM 14 maps no internal fields: its cellToRegion stays.)
            if (io::foundationVersion() >= 14 && cls.size() > 10 && cls.compare(cls.size() - 10, 10, "::Internal") == 0)
                continue;
            if (kindOf(cls) != FieldKind::vol)
                io::refuse("splitMeshRegions",
                           (tdir / name).string() + ": " + cls + " (only volume fields are split yet)");
            fields.emplace_back(name, io::readField((tdir / name).string(), &extras.patches, &sizes, nCells));
        }
        // v2412: the fields per class (ReadFields: names sorted), the
        // interface patches added (named twice), mapped per class.
        static const char* const kVolClasses[] = {"volScalarField", "volVectorField", "volSphericalTensorField",
                                                  "volSymmTensorField", "volTensorField"};
        std::vector<std::string> fieldOrder;
        if (esi2412) {
            std::map<std::string, std::string> clsOf;
            for (const auto& [name, f] : fields) clsOf[name] = f.className;
            std::cout << "\n";
            for (const char* cls : kVolClasses) {
                std::string line;
                for (const auto& [name, c] : clsOf)
                    if (c == cls) {
                        line += " " + name;
                        fieldOrder.push_back(name);
                    }
                if (!line.empty()) std::cout << "Reading " << cls << ":" << line << "\n";
            }
            std::cout << "\n\nAdding patches\n\n\nAdding patches\n\n";
            for (std::size_t i = 0; i < interfaces.size(); ++i) {
                const std::string& a = names[static_cast<std::size_t>(interfaces[i].first)];
                const std::string& b = names[static_cast<std::size_t>(interfaces[i].second)];
                for (const auto& p : mesh.patches)
                    if (p.name == a + "_to_" + b || p.name == b + "_to_" + a)
                        io::refuse("splitMeshRegions", "interface patch " + p.name + " already in the mesh");
                const std::size_t at = mesh.patches.size() + 2 * i;
                std::cout << "For interface between region " << a << " and " << b << " added patches\n    " << at
                          << '\t' << a << "_to_" << b << "\n    " << at + 1 << '\t' << b << "_to_" << a << '\n';
            }
        } else if (of14log) {
            // ReadFields: per class, the names in the order of a table the
            // size of the time directory's object list (lookupClass).
            // (The object list is filled in directory (readdir) order.)
            std::size_t nObjects = 0;
            FoamHashOrder all(128);
            {
                const std::map<std::string, std::string> known = fieldsIn(tdir);
                std::error_code ec;
                for (const auto& e : fs::directory_iterator(tdir, ec)) {
                    const std::string n = e.path().filename().string();
                    if (!e.is_regular_file(ec)) continue;
                    // (every object with a header counts towards the size)
                    if (!known.count(n)) {
                        std::ifstream in(e.path());
                        std::string head(512, '\0');
                        in.read(head.data(), static_cast<std::streamsize>(head.size()));
                        if (head.find("FoamFile") != std::string::npos) ++nObjects;
                        continue;
                    }
                    ++nObjects;
                    all.insert(n);
                }
            }
            std::map<std::string, std::string> clsOf;
            for (const auto& [name, f] : fields) clsOf[name] = f.className;
            std::cout << "Reading geometric fields\n";
            for (const char* cls : kVolClasses) {
                FoamHashOrder ofClass(nObjects);
                for (const std::string& n : all.keys())
                    if (clsOf.count(n) && clsOf[n] == cls) ofClass.insert(n);
                for (const std::string& n : ofClass.keys()) {
                    std::cout << "    Reading " << cls << ' ' << n << '\n';
                    fieldOrder.push_back(n);
                }
            }
            std::cout << "\n" << (interfaces.empty() ? "No interfaces to add\n\n" : "Adding interface patches\n\n");
        } else {
            for (const auto& [name, f] : fields) fieldOrder.push_back(name);
        }

        const std::size_t nOrigPatches = mesh.patches.size();
        for (label r = 0; r < nRegions; ++r) {
            const std::string& rname = names[static_cast<std::size_t>(r)];
            if (of14log)
                std::cout << "Creating mesh for region '" << rname << "':\n    Mapping fields\n";
            else
                std::cout << "\nRegion " << r << "\n-------- \nCreating mesh for region " << r << ' ' << rname << '\n';
            if (esi2412) {
                // (fvMeshTools::createDummyFvMeshFiles, verbose.)
                for (const char* f : {"fvSchemes", "fvSolution"})
                    if (!fs::exists(root / "system" / rname / f))
                        std::cout << "Writing dummy \"" << rname << "/" << f << "\"\n";
                std::cout << "Mapping fields\n";
            }
            std::vector<char> keep(static_cast<std::size_t>(nCells), 0);
            for (label c = 0; c < nCells; ++c)
                keep[static_cast<std::size_t>(c)] = region[static_cast<std::size_t>(c)] == r;
            MeshSubset sub;
            subsetCells(mesh, keep, sub);
            auto& faces = sub.faces;
            for (std::size_t q = 0; q < nOrigPatches; ++q) {
                SubsetPatch sp;
                sp.patch = mesh.patches[q];
                sp.info = extras.patches[q];
                sp.orig = static_cast<int>(q);
                sp.patch.start = static_cast<label>(faces.size());
                for (label i = 0; i < mesh.patches[q].size; ++i) {
                    const label f = mesh.patches[q].start + i;
                    if (keep[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])])
                        faces.push_back({f, false});
                }
                sp.patch.size = static_cast<label>(faces.size()) - sp.patch.start;
                // OpenFOAM 13 mappedInternal writes its neighbourRegion only
                // when it is not the patch's own region.
                if (io::foundationDialect() && sp.info.type == "mappedInternal" &&
                    sp.info.dict.getOrDefault<std::string>("neighbourRegion", "") == rname)
                    sp.info.dict.remove("neighbourRegion");
                if (sp.patch.size > 0) sub.patches.push_back(sp);
            }
            // This region's side of each of its interfaces: <me>_to_<other>.
            for (const auto& [a, b] : interfaces) {
                if (a != r && b != r) continue;
                const label other = a == r ? b : a;
                SubsetPatch sp;
                sp.patch.name = rname + "_to_" + names[static_cast<std::size_t>(other)];
                sp.patch.type = "mappedWall";
                sp.patch.start = static_cast<label>(faces.size());
                sp.firstExposed = sp.patch.start;
                for (label f = 0; f < nInternal; ++f) {
                    const label o = region[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(f)])];
                    const label n = region[static_cast<std::size_t>(mesh.neighbour[static_cast<std::size_t>(f)])];
                    if (o == r && n == other)
                        faces.push_back({f, false});
                    else if (n == r && o == other)
                        faces.push_back({f, true});
                }
                sp.patch.size = static_cast<label>(faces.size()) - sp.patch.start;
                sp.info.name = sp.patch.name;
                sp.info.type = sp.patch.type;
                sp.info.dict.setText("type", "mappedWall");
                if (io::foundationDialect()) {
                    // OpenFOAM 13/14's mappedWall: groups wall and mapped, the
                    // neighbour region and patch, no transform.
                    sp.info.groups = {"wall", "mapped"};
                    sp.info.dict.setText("inGroups", "List<word> 2(wall mapped)");
                    sp.info.dict.setText("neighbourRegion", names[static_cast<std::size_t>(other)]);
                    sp.info.dict.setText("neighbourPatch", names[static_cast<std::size_t>(other)] + "_to_" + rname);
                    sp.info.dict.setText("transformType", "none");
                } else {
                    sp.info.groups = {"wall"};
                    sp.info.dict.setText("inGroups", "1(wall)");
                    sp.info.dict.setText("sampleMode", "nearestPatchFace");
                    sp.info.dict.setText("sampleRegion", names[static_cast<std::size_t>(other)]);
                    sp.info.dict.setText("samplePatch", names[static_cast<std::size_t>(other)] + "_to_" + rname);
                }
                sp.info.constructed = true;
                sub.patches.push_back(sp);
            }
            finishSubset(mesh, extras, sub);
            // Zone members in new-label order (flipMap following).
            for (auto* zl : {&sub.extras.cellZones, &sub.extras.pointZones})
                for (io::Zone& z : *zl) std::sort(z.labels.begin(), z.labels.end());
            for (io::Zone& z : sub.extras.faceZones) {
                std::vector<std::pair<label, bool>> m;
                for (std::size_t i = 0; i < z.labels.size(); ++i) m.emplace_back(z.labels[i], z.flipMap[i]);
                std::sort(m.begin(), m.end());
                for (std::size_t i = 0; i < m.size(); ++i) {
                    z.labels[i] = m[i].first;
                    z.flipMap[i] = m[i].second;
                }
            }

            const std::string meshInstance = overwrite ? std::string("constant") : out.name;
            const fs::path meshDir = root / meshInstance / rname / "polyMesh";
            const std::string location = meshInstance + "/" + rname + "/polyMesh";
            fs::create_directories(meshDir);
            // (OpenFOAM 14 writes the region meshes with the older note form.)
            if (io::foundationVersion() >= 14) sub.extras.topoChangeNote = true;
            io::writePolyMesh(sub.mesh, meshDir.string(), wo, &sub.extras, location);
            if (sub.extras.cellZones.empty())
                io::writeZones({}, (meshDir / "cellZones").string(), "regIOobject", "cellLabels", wo, location);
            // (OpenFOAM 14 writes neither empty face/point zone files nor the
            // addressing back to the base mesh.)
            const bool of14 = io::foundationVersion() >= 14;
            if (sub.extras.faceZones.empty() && !of14)
                io::writeZones({}, (meshDir / "faceZones").string(), "regIOobject", "faceLabels", wo, location);
            if (sub.extras.pointZones.empty() && !of14)
                io::writeZones({}, (meshDir / "pointZones").string(), "regIOobject", "pointLabels", wo, location);
            if (!of14) writeLabels(meshDir / "pointRegionAddressing", location, sub.pointMap, wo);
            std::vector<label> faceAddr, boundaryAddr;
            for (const SubsetFace& nf : sub.faces) faceAddr.push_back(nf.flip ? -(nf.orig + 1) : nf.orig + 1);
            for (const SubsetPatch& sp : sub.patches) boundaryAddr.push_back(sp.orig);
            if (of14 && privateAddressing())
                writeLabels(meshDir / ".velaCellRegionAddressing", location, sub.cellMap, wo);
            if (!of14) {
                writeLabels(meshDir / "faceRegionAddressing", location, faceAddr, wo);
                writeLabels(meshDir / "cellRegionAddressing", location, sub.cellMap, wo);
                writeLabels(meshDir / "boundaryRegionAddressing", location, boundaryAddr, wo);
            }

            // A region without its own system/<region> files gets empty ones.
            const fs::path sysDir = root / "system" / rname;
            fs::create_directories(sysDir);
            if (!fs::exists(sysDir / "fvSchemes")) {
                io::Dictionary d;
                for (const char* k : {"divSchemes", "gradSchemes", "laplacianSchemes"}) d.set(k, io::Dictionary());
                std::string text = io::fileHeader("dictionary", "system/" + rname, "fvSchemes", wo);
                if (esi2412)  // (v2412: a blank line between the dictionaries)
                    text += "divSchemes\n{\n}\n\ngradSchemes\n{\n}\n\nlaplacianSchemes\n{\n}\n";
                else
                    io::writeDictionary(text, d, 0, wo);
                text += io::fileFooter();
                io::writeFileContents((sysDir / "fvSchemes").string(), text, false);
            }
            if (!fs::exists(sysDir / "fvSolution")) {
                std::string text = io::fileHeader("dictionary", "system/" + rname, "fvSolution", wo);
                text += io::fileFooter();
                io::writeFileContents((sysDir / "fvSolution").string(), text, false);
            }

            const fs::path fdir = root / out.name / rname;
            fs::create_directories(fdir);
            for (const std::string& name : fieldOrder) {
                const io::FieldData& f =
                    std::find_if(fields.begin(), fields.end(), [&](const auto& x) { return x.first == name; })->second;
                if (of14log)
                    std::cout << "        Mapping " << f.className << ' ' << name << '\n';
                else
                    std::cout << "Mapping field " << name << '\n';
                io::FieldData o = subsetField(f, mesh, sub, (tdir / name).string(), wo, "splitMeshRegions", true);
                // OpenFOAM 13 adds the interface patches to the whole mesh
                // first (fvMesh::addPatch: extrapolatedCalculated), then
                // zeroes them.
                if (io::foundationDialect())
                    for (std::size_t i = 0; i < sub.patches.size() && i < o.patches.size(); ++i)
                        if (sub.patches[i].orig < 0 && o.patches[i].type == "calculated") {
                            o.patches[i].type = "extrapolatedCalculated";
                            o.patches[i].dict.setText("type", "extrapolatedCalculated");
                        }
                io::writeField((fdir / name).string(), o, out.name + "/" + rname, wo);
            }
            if (of14log) std::cout << "    Deleting empty patches\n    Writing new mesh\n\n";
            if (esi2412) {
                std::cout << "Deleting empty patches\nWriting new mesh\nWriting addressing to base mesh\n";
                for (const char* k : {"point", "face", "cell", "boundary"})
                    std::cout << "Writing map " << k << "RegionAddressing from region" << r << ' '
                              << (std::string(k) == "boundary" ? "boundary" : std::string(k) + "s")
                              << " back to base mesh.\n";
            }
        }
        std::cout << (esi2412 || of14log ? "End\n\n" : "\nEnd\n\n");
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela splitMeshRegions):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
