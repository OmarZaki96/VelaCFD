// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela splitMeshRegions -cellZones|-cellZonesOnly -overwrite`: OpenFOAM's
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
#include <cstdint>
#include <filesystem>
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
    if (!wo.binary && v.size() > 1 && std::all_of(v.begin(), v.end(), [&](label x) { return x == v[0]; }))
        s += std::to_string(v.size()) + "{" + std::to_string(v[0]) + "}\n";  // OpenFOAM's uniform list
    else
        io::appendLabelList(s, v.data(), v.size(), wo);
    s += io::fileFooter();
    io::writeFileContents(path.string(), s, wo.compress);
}

}  // namespace

int runSplitMeshRegions(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    bool cellZones = false, cellZonesOnly = false, overwrite = false;
    std::string defaultRegionName;  // OpenFOAM Foundation's -defaultRegionName
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-cellZones") {
                cellZones = true;
            } else if (s == "-cellZonesOnly") {
                cellZonesOnly = true;
            } else if (s == "-overwrite") {
                overwrite = true;
            } else if (s == "-defaultRegionName" && i + 1 < argv.size()) {
                defaultRegionName = argv[++i];
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout
                    << "Usage: vela splitMeshRegions -cellZones|-cellZonesOnly -overwrite [-defaultRegionName <name>]\n"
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
        if (!overwrite) io::refuse("splitMeshRegions", "writing to a new time (use -overwrite)");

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

        const std::string pmDir = io::polyMeshDir(caseDir);
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(pmDir, &extras);
        const label nCells = mesh.nCells, nInternal = mesh.nInternalFaces();

        // Zone of every cell.
        std::vector<label> zoneOf(static_cast<std::size_t>(nCells), -1);
        for (std::size_t z = 0; z < extras.cellZones.size(); ++z)
            for (label c : extras.cellZones[z].labels) {
                if (zoneOf[static_cast<std::size_t>(c)] >= 0)
                    io::refuse("splitMeshRegions", "cells in more than one cell zone");
                zoneOf[static_cast<std::size_t>(c)] = static_cast<label>(z);
            }

        // Regions.
        std::vector<label> region(static_cast<std::size_t>(nCells), -1);
        label nRegions = 0;
        if (cellZonesOnly) {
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
        std::vector<label> regionZone(static_cast<std::size_t>(nRegions), -1),
            regionCells(static_cast<std::size_t>(nRegions), 0);
        for (label c = 0; c < nCells; ++c) {
            regionZone[static_cast<std::size_t>(region[static_cast<std::size_t>(c)])] =
                zoneOf[static_cast<std::size_t>(c)];
            ++regionCells[static_cast<std::size_t>(region[static_cast<std::size_t>(c)])];
        }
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
        if (!defaultRegionName.empty()) {
            const auto nUnzoned = std::count(regionZone.begin(), regionZone.end(), label(-1));
            label k = 1;
            for (label r = 0; r < nRegions; ++r)
                if (regionZone[static_cast<std::size_t>(r)] < 0)
                    names[static_cast<std::size_t>(r)] = nUnzoned == 1 && defaultRegionName != "region"
                                                             ? defaultRegionName
                                                             : defaultRegionName + std::to_string(k++);
        }
        std::cout << "\nNumber of regions:" << nRegions << "\n\n";

        // Region of every cell.
        writeLabels(root / "constant" / "cellToRegion", "constant", region, wo);
        {
            io::FieldData f;
            f.name = "cellToRegion";
            f.className = "volScalarField";
            f.nComponents = 1;
            f.internalUniform = false;
            for (label r : region) f.internal.push_back(static_cast<double>(r));
            for (std::size_t q = 0; q < mesh.patches.size(); ++q) {
                io::PatchFieldData pd;
                pd.name = mesh.patches[q].name;
                pd.type = io::isConstraintPatchType(mesh.patches[q].type) ? mesh.patches[q].type : "zeroGradient";
                pd.dict.setText("type", pd.type);
                f.patches.push_back(std::move(pd));
            }
            fs::create_directories(root / start.name);
            io::writeField((root / start.name / "cellToRegion").string(), f, start.name, wo);
        }
        std::cout << "Region\tCells\n------\t-----\n";
        for (label r = 0; r < nRegions; ++r) std::cout << r << '\t' << regionCells[static_cast<std::size_t>(r)] << '\n';
        std::cout << "\nRegion\tZone\tName\n------\t----\t----\n";
        for (label r = 0; r < nRegions; ++r)
            std::cout << r << '\t' << regionZone[static_cast<std::size_t>(r)] << '\t'
                      << names[static_cast<std::size_t>(r)] << '\n';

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
        std::cout << "\nSizes of interfaces between regions:\n\nInterface\tRegion\tRegion\tFaces\n"
                     "---------\t------\t------\t-----\n";
        for (std::size_t i = 0; i < interfaces.size(); ++i) {
            interfaceIndex[interfaces[i]] = static_cast<label>(i);
            std::cout << i << "\t\t" << interfaces[i].first << '\t' << interfaces[i].second << '\t'
                      << faceCount[interfaces[i]] << '\n';
        }

        // Fields of the start time.
        const fs::path tdir = root / start.name;
        std::vector<std::pair<std::string, io::FieldData>> fields;
        std::vector<label> sizes;
        for (const auto& patch : mesh.patches) sizes.push_back(patch.size);
        for (const auto& [name, cls] : fieldsIn(tdir)) {
            if (kindOf(cls) != FieldKind::vol)
                io::refuse("splitMeshRegions",
                           (tdir / name).string() + ": " + cls + " (only volume fields are split yet)");
            fields.emplace_back(name, io::readField((tdir / name).string(), &extras.patches, &sizes, nCells));
        }

        const std::size_t nOrigPatches = mesh.patches.size();
        for (label r = 0; r < nRegions; ++r) {
            const std::string& rname = names[static_cast<std::size_t>(r)];
            std::cout << "\nRegion " << r << "\n-------- \nCreating mesh for region " << r << ' ' << rname << '\n';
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
                sp.info.groups = {"wall"};
                sp.info.dict.setText("type", "mappedWall");
                sp.info.dict.setText("inGroups", "1(wall)");
                sp.info.dict.setText("sampleMode", "nearestPatchFace");
                sp.info.dict.setText("sampleRegion", names[static_cast<std::size_t>(other)]);
                sp.info.dict.setText("samplePatch", names[static_cast<std::size_t>(other)] + "_to_" + rname);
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

            const fs::path meshDir = root / "constant" / rname / "polyMesh";
            const std::string location = "constant/" + rname + "/polyMesh";
            fs::create_directories(meshDir);
            io::writePolyMesh(sub.mesh, meshDir.string(), wo, &sub.extras, location);
            if (sub.extras.cellZones.empty())
                io::writeZones({}, (meshDir / "cellZones").string(), "regIOobject", "cellLabels", wo, location);
            if (sub.extras.faceZones.empty())
                io::writeZones({}, (meshDir / "faceZones").string(), "regIOobject", "faceLabels", wo, location);
            if (sub.extras.pointZones.empty())
                io::writeZones({}, (meshDir / "pointZones").string(), "regIOobject", "pointLabels", wo, location);
            writeLabels(meshDir / "pointRegionAddressing", location, sub.pointMap, wo);
            std::vector<label> faceAddr, boundaryAddr;
            for (const SubsetFace& nf : sub.faces) faceAddr.push_back(nf.flip ? -(nf.orig + 1) : nf.orig + 1);
            for (const SubsetPatch& sp : sub.patches) boundaryAddr.push_back(sp.orig);
            writeLabels(meshDir / "faceRegionAddressing", location, faceAddr, wo);
            writeLabels(meshDir / "cellRegionAddressing", location, sub.cellMap, wo);
            writeLabels(meshDir / "boundaryRegionAddressing", location, boundaryAddr, wo);

            // A region without its own system/<region> files gets empty ones.
            const fs::path sysDir = root / "system" / rname;
            fs::create_directories(sysDir);
            if (!fs::exists(sysDir / "fvSchemes")) {
                io::Dictionary d;
                for (const char* k : {"divSchemes", "gradSchemes", "laplacianSchemes"}) d.set(k, io::Dictionary());
                std::string text = io::fileHeader("dictionary", "system/" + rname, "fvSchemes", wo);
                io::writeDictionary(text, d, 0, wo);
                text += io::fileFooter();
                io::writeFileContents((sysDir / "fvSchemes").string(), text, false);
            }
            if (!fs::exists(sysDir / "fvSolution")) {
                std::string text = io::fileHeader("dictionary", "system/" + rname, "fvSolution", wo);
                text += io::fileFooter();
                io::writeFileContents((sysDir / "fvSolution").string(), text, false);
            }

            const fs::path fdir = root / start.name / rname;
            fs::create_directories(fdir);
            for (const auto& [name, f] : fields) {
                std::cout << "Mapping field " << name << '\n';
                io::FieldData o = subsetField(f, mesh, sub, (tdir / name).string(), wo, "splitMeshRegions", true);
                io::writeField((fdir / name).string(), o, start.name + "/" + rname, wo);
            }
        }
        std::cout << "\nEnd\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela splitMeshRegions):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
