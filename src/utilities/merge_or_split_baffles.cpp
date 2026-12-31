// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela mergeOrSplitBaffles`: the merge mode of OpenFOAM v1912's
// mergeOrSplitBaffles, matched black-box:
//  - two boundary faces with the same points (a baffle) become one internal
//    face, owned by the lower of their cells and taking that cell's face;
//  - internal faces are written upper-triangular (by owner, then
//    neighbour); the boundary faces left keep their order and patches that
//    lose all their faces stay, with no faces;
//  - the labels of all the merged faces are written to the faceSet
//    duplicateFaces of the mesh read (constant/polyMesh/sets), as text
//    in the iteration order of a label hash set (growing from one bucket,
//    faces inserted in ascending order: fits every probe);
//  - face zones keep the merged face where its owner-side face was (with
//    that face's flip); labels are renumbered and sorted;
//  - points, cells and cell/point zones are unchanged; points are written
//    at writePrecision;
//  - the mesh and the volume fields go to startTime + deltaT, or with
//    -overwrite back into constant and the start time; a patch value on
//    an emptied patch is written `nonuniform 0()` (binary: `nonuniform 0`).
// -detectOnly writes only the faceSet. -split duplicates the points the
// two sides of baffles share (duplicate_points.hpp) over the points of all
// patches, writes the mesh and fields as above, removes the sets and
// processor addressing of the mesh written and writes the old and new
// labels of every duplicated point to the pointSet duplicatedPoints there.
#include "vela/utilities/merge_or_split_baffles.hpp"

#include <algorithm>
#include <filesystem>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>

#include "duplicate_points.hpp"
#include "field_files.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "mergeOrSplitBaffles";

// Foam::HashSet<label> iteration order: power-of-two buckets indexed by the
// label, new entries at the head of their bucket, doubling once more than
// 80% full.
std::vector<label> hashSetOrder(const std::vector<label>& inserted, std::size_t capacity) {
    std::vector<std::vector<label>> buckets(capacity);
    std::set<label> seen;
    for (label k : inserted) {
        if (!seen.insert(k).second) continue;
        auto& b = buckets[static_cast<std::size_t>(k) & (buckets.size() - 1)];
        b.insert(b.begin(), k);
        if (static_cast<double>(seen.size()) / static_cast<double>(buckets.size()) > 0.8) {
            std::vector<std::vector<label>> nb(2 * buckets.size());
            for (const auto& ob : buckets)
                for (label x : ob) {
                    auto& t = nb[static_cast<std::size_t>(x) & (nb.size() - 1)];
                    t.insert(t.begin(), x);
                }
            buckets = std::move(nb);
        }
    }
    std::vector<label> out;
    for (const auto& b : buckets) out.insert(out.end(), b.begin(), b.end());
    return out;
}

bool coupledPatchType(const std::string& t) {
    return t.rfind("cyclic", 0) == 0 || t.rfind("processor", 0) == 0 || t == "nonConformalCyclic";
}

}  // namespace

int runMergeOrSplitBaffles(const std::vector<std::string>& argv) {
    std::string caseDir = ".", region;
    bool noOverwrite = false;
    bool overwrite = false, detectOnly = false, split = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-region" && i + 1 < argv.size()) {
                region = argv[++i];
            } else if (s == "-noOverwrite") {
                noOverwrite = true;
            } else if (s == "-overwrite") {
                overwrite = true;
            } else if (s == "-detectOnly") {
                detectOnly = true;
            } else if (s == "-split") {
                split = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout
                    << "Usage: vela mergeOrSplitBaffles [-case <dir>] [-region <name>] [-overwrite] [-noOverwrite] "
                       "[-detectOnly] [-split]\n"
                       "Merge pairs of boundary faces with the same points (baffles) into internal faces,\n"
                       "as OpenFOAM's mergeOrSplitBaffles does (-detectOnly: only write the faceSet\n"
                       "duplicateFaces; -split: duplicate the points the two sides of baffles share).\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela mergeOrSplitBaffles -help)");
            }
        }
        const fs::path root(caseDir);
        // OpenFOAM 13 overwrites by default; -noOverwrite writes the mesh to
        // the next time.
        if (io::isFoundationCase(caseDir))
            overwrite = !noOverwrite;
        else if (noOverwrite)
            io::refuse(kTool, "-noOverwrite outside OpenFOAM 13 cases");
        const fs::path regionPath = region.empty() ? fs::path() : fs::path(region);
        const io::ControlDict control = io::readControlDict(caseDir);
        io::WriteOptions wo = control.writeOptions();
        wo.pointsMinPrecision = 0;  // the mesh is written at writePrecision
        io::TimeDir start{control.startTime, io::timeName(control.startTime, control)};
        {
            // OpenFOAM's Time: the startTime value itself (startFrom startTime).
            const StartTime s0 = startTimeOf(control, caseDir);
            start = io::TimeDir{s0.value, s0.name};
        }
        std::cout << "Create time\n\n";
        printOptimisationSwitches(control, kTool);
        std::cout << "Create mesh for time = " << start.name << "\n\n";

        const std::string pmDir = io::polyMeshDir(caseDir, region);
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(pmDir, &extras);
        const label nInternal = mesh.nInternalFaces();
        const label nFaces = mesh.nFaces();

        // Internal faces must already be upper-triangular (the order
        // OpenFOAM writes them back in).
        for (label f = 1; f < nInternal; ++f) {
            const auto a = std::make_pair(mesh.owner[static_cast<std::size_t>(f - 1)],
                                          mesh.neighbour[static_cast<std::size_t>(f - 1)]);
            const auto b =
                std::make_pair(mesh.owner[static_cast<std::size_t>(f)], mesh.neighbour[static_cast<std::size_t>(f)]);
            if (!(a < b)) io::refuse(kTool, "internal faces that are not in upper-triangular order");
        }

        // Volume fields of the start time.
        const fs::path tdir = root / start.name / regionPath;
        std::vector<std::pair<std::string, io::FieldData>> fields;
        std::vector<label> sizes;
        for (const auto& patch : mesh.patches) sizes.push_back(patch.size);
        std::error_code ec;
        std::vector<std::pair<std::string, std::string>> fieldFiles;
        if (!detectOnly && fs::is_directory(tdir, ec)) {
            for (const auto& [name, cls] : fieldsIn(tdir)) {
                if (kindOf(cls) != FieldKind::vol)
                    io::refuse(kTool, (tdir / name).string() + ": " + cls + " (only volume fields yet)");
                fieldFiles.emplace_back(name, cls);
            }
            // ReadFields: type by type (scalar, vector, sphericalTensor,
            // symmTensor, tensor), names sorted within a type.
            auto rank = [](const std::string& c) {
                static const char* order[] = {"volScalarField", "volVectorField", "volSphericalTensorField",
                                              "volSymmTensorField", "volTensorField"};
                for (int i = 0; i < 5; ++i)
                    if (c == order[i]) return i;
                return 5;
            };
            std::stable_sort(fieldFiles.begin(), fieldFiles.end(),
                             [&](const auto& a, const auto& b) { return rank(a.second) < rank(b.second); });
            for (const auto& [name, cls] : fieldFiles) std::cout << "Reading " << cls << ": " << name << "\n";
        }

        PolyMesh out;
        io::MeshExtras ox;
        std::vector<std::vector<label>> keptFaces;  // per patch, local indices kept
        std::vector<label> pointMap;                // -split: new -> old point
        if (split) {
            if (detectOnly) io::refuse(kTool, "-split with -detectOnly");
            std::cout << "Topologically splitting duplicate surfaces, i.e. duplicating points internal to duplicate "
                         "surfaces\n\n";
            // Candidates: the points of every patch.
            std::vector<char> cand(static_cast<std::size_t>(mesh.nPoints()), 0);
            for (label f = nInternal; f < nFaces; ++f)
                for (label i = 0; i < mesh.faceSize(f); ++i) cand[static_cast<std::size_t>(mesh.face(f)[i])] = 1;
            out = duplicateBafflePoints(mesh, cand, pointMap, cyclicFacePairs(mesh, cand, kTool));
            ox = extras;
            keptFaces.assign(mesh.patches.size(), {});
            for (std::size_t p = 0; p < mesh.patches.size(); ++p)
                for (label k = 0; k < mesh.patches[p].size; ++k) keptFaces[p].push_back(k);
        } else {
            // Duplicate boundary faces: the same set of points.
            if (!detectOnly) std::cout << "Merging duplicate faces\n\n";
            std::map<std::vector<label>, std::vector<label>> byPoints;
            for (label f = nInternal; f < nFaces; ++f) {
                const label* v = mesh.face(f);
                std::vector<label> key(v, v + mesh.faceSize(f));
                std::sort(key.begin(), key.end());
                byPoints[key].push_back(f);
            }
            std::vector<label> patchOf(static_cast<std::size_t>(nFaces), -1);
            for (std::size_t p = 0; p < mesh.patches.size(); ++p)
                for (label k = 0; k < mesh.patches[p].size; ++k)
                    patchOf[static_cast<std::size_t>(mesh.patches[p].start + k)] = static_cast<label>(p);
            std::vector<std::pair<label, label>> pairs;  // (lower face, higher face)
            for (const auto& [key, fs_] : byPoints) {
                if (fs_.size() < 2) continue;
                if (fs_.size() > 2) io::refuse(kTool, "more than two boundary faces with the same points");
                for (label f : fs_)
                    if (coupledPatchType(
                            mesh.patches[static_cast<std::size_t>(patchOf[static_cast<std::size_t>(f)])].type))
                        io::refuse(kTool, "duplicate faces on coupled patches");
                if (mesh.owner[static_cast<std::size_t>(fs_[0])] == mesh.owner[static_cast<std::size_t>(fs_[1])])
                    io::refuse(kTool, "duplicate faces of the same cell");
                pairs.emplace_back(std::min(fs_[0], fs_[1]), std::max(fs_[0], fs_[1]));
            }
            std::sort(pairs.begin(), pairs.end());

            // The faceSet of the merged faces, beside the mesh read.
            {
                std::vector<label> ins;
                for (const auto& [a, b] : pairs) {
                    ins.push_back(a);
                    ins.push_back(b);
                }
                std::sort(ins.begin(), ins.end());
                const std::vector<label> order = hashSetOrder(ins, 1);
                const fs::path setsDir = fs::path(pmDir) / "sets";
                std::cout << "Writing " << order.size() << " duplicate faces to faceSet "
                          << fs::absolute(setsDir / "duplicateFaces").lexically_normal() << "\n\n";
                fs::create_directories(setsDir, ec);
                const std::string loc = (fs::path("constant") / regionPath / "polyMesh" / "sets").string();
                std::string s = io::fileHeader("faceSet", loc, "duplicateFaces", wo);
                io::WriteOptions so = wo;
                so.binary = false;  // OpenFOAM writes set labels as text
                const std::size_t ats = s.size();
                io::appendLabelList(s, order.data(), order.size(), so);
                // (v2412 HashSet::writeList: a long list after a blank line, a
                // short one ended at its bracket.)
                if (!io::foundationDialect() && io::esiVersion() >= 2412) {
                    io::foundationListGap(s, ats, false);
                    if (order.size() <= 10 && s.back() == '\n') s.pop_back();
                }
                s += io::fileFooter();
                io::writeFileContents((setsDir / "duplicateFaces").string(), s, wo.compress);
            }
            if (detectOnly) return 0;  // OpenFOAM stops here, without "End"

            // The merged faces: owner-side (kept) and other-side faces.
            std::vector<label> mergedWith(static_cast<std::size_t>(nFaces), -1);  // other face -> kept face
            std::vector<char> kept(static_cast<std::size_t>(nFaces), 0);
            struct IFace {
                label owner, neighbour, src;  // src: the face whose vertices it takes
            };
            std::vector<IFace> internal;
            for (label f = 0; f < nInternal; ++f)
                internal.push_back(
                    {mesh.owner[static_cast<std::size_t>(f)], mesh.neighbour[static_cast<std::size_t>(f)], f});
            for (const auto& [a, b] : pairs) {
                const label ca = mesh.owner[static_cast<std::size_t>(a)], cb = mesh.owner[static_cast<std::size_t>(b)];
                const label k = ca < cb ? a : b, o = ca < cb ? b : a;
                kept[static_cast<std::size_t>(k)] = 1;
                mergedWith[static_cast<std::size_t>(o)] = k;
                internal.push_back({std::min(ca, cb), std::max(ca, cb), k});
            }
            std::sort(internal.begin(), internal.end(), [](const IFace& x, const IFace& y) {
                return std::make_pair(x.owner, x.neighbour) < std::make_pair(y.owner, y.neighbour);
            });
            for (std::size_t i = 1; i < internal.size(); ++i)
                if (internal[i].owner == internal[i - 1].owner && internal[i].neighbour == internal[i - 1].neighbour)
                    io::refuse(kTool, "two internal faces between the same cells");

            out.points = mesh.points;
            out.nCells = mesh.nCells;
            out.faceOffsets.push_back(0);
            std::vector<label> newFace(static_cast<std::size_t>(nFaces), -1);
            auto pushFace = [&](label f) {
                const label* v = mesh.face(f);
                out.faceVertices.insert(out.faceVertices.end(), v, v + mesh.faceSize(f));
                out.faceOffsets.push_back(static_cast<label>(out.faceVertices.size()));
            };
            for (const IFace& fc : internal) {
                newFace[static_cast<std::size_t>(fc.src)] = static_cast<label>(out.owner.size());
                pushFace(fc.src);
                out.owner.push_back(fc.owner);
                out.neighbour.push_back(fc.neighbour);
            }
            keptFaces.assign(mesh.patches.size(), {});  // per patch, local indices kept
            for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
                Patch np = mesh.patches[p];
                np.start = static_cast<label>(out.owner.size());
                for (label k = 0; k < mesh.patches[p].size; ++k) {
                    const label f = mesh.patches[p].start + k;
                    if (kept[static_cast<std::size_t>(f)] || mergedWith[static_cast<std::size_t>(f)] >= 0) continue;
                    keptFaces[p].push_back(k);
                    newFace[static_cast<std::size_t>(f)] = static_cast<label>(out.owner.size());
                    pushFace(f);
                    out.owner.push_back(mesh.owner[static_cast<std::size_t>(f)]);
                }
                np.size = static_cast<label>(out.owner.size()) - np.start;
                out.patches.push_back(np);
            }

            ox = extras;
            for (io::Zone& z : ox.faceZones) {
                std::set<label> members(z.labels.begin(), z.labels.end());
                std::vector<std::pair<label, bool>> v;
                for (std::size_t i = 0; i < z.labels.size(); ++i) {
                    const label f = z.labels[i];
                    const label k = f >= 0 && f < nFaces ? mergedWith[static_cast<std::size_t>(f)] : -1;
                    if (k >= 0) {
                        // The other side of a merged face: dropped, unless its
                        // kept face is not in the zone.
                        if (!members.count(k))
                            io::refuse(kTool, "face zone " + z.name + " holds only one side of a baffle");
                        continue;
                    }
                    v.emplace_back(newFace[static_cast<std::size_t>(f)], i < z.flipMap.size() && z.flipMap[i]);
                }
                std::sort(v.begin(), v.end());
                z.labels.clear();
                z.flipMap.clear();
                for (const auto& [f, flip] : v) {
                    z.labels.push_back(f);
                    z.flipMap.push_back(flip);
                }
            }
        }

        for (const auto& [name, cls] : fieldFiles) {
            const std::string path = (tdir / name).string();
            const io::FieldData f = io::readField(path, &extras.patches, &sizes, mesh.nCells);
            const int nc = f.nComponents;
            const char* ltype = nc == 1 ? "scalar" : nc == 3 ? "vector" : nc == 6 ? "symmTensor" : "tensor";
            const std::vector<double> cellValues = f.internalValues(static_cast<std::size_t>(mesh.nCells));
            io::FieldData o = f;
            for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
                const Patch& op = mesh.patches[p];
                io::PatchFieldData& pd = o.patches[p];
                // As OpenFOAM reads and writes it back on the original faces.
                std::vector<double> pi;
                for (label i = 0; i < op.size; ++i) {
                    const label c = mesh.owner[static_cast<std::size_t>(op.start + i)];
                    for (int k = 0; k < nc; ++k) pi.push_back(cellValues[static_cast<std::size_t>(c * nc + k)]);
                }
                bool owner = true;
                if (const io::Entry* e = extras.patches[p].dict.findEntry("neighbourPatch", false, false))
                    if (e->isStream() && !e->stream().empty())
                        for (std::size_t q = 0; q < mesh.patches.size(); ++q)
                            if (mesh.patches[q].name == e->stream()[0].text) owner = p < q;
                writtenForm(pd, pi, nc, op.size, owner, wo, path + ": patch " + op.name, kTool, name);
                spaceIfGeneric(pd, f.className, {}, wo);
                const auto& keep = keptFaces[p];
                if (static_cast<label>(keep.size()) == op.size) continue;
                // A patch that loses all its faces (merged baffles): every
                // per-face entry an empty list.
                if (keep.empty()) {
                    emptyPatchEntries(pd, nc, wo);
                    continue;
                }
                // A patch that lost faces: its per-face entries keep the
                // values of the faces left.
                const io::Dictionary src = pd.dict;
                for (const io::Entry* e : src.entries()) {
                    if (e->isDict()) continue;
                    const io::TokenList& t = e->stream();
                    if (t.empty() || !(t[0].isWord("nonuniform") || t[0].isWord("uniform"))) continue;
                    if (e->keyword() != "value")
                        io::refuse(kTool, path + ": patch " + op.name + ": entry " + e->keyword() +
                                              " on a patch that loses faces");
                    // The values as read (the dictionary text may now be binary).
                    const std::size_t n = static_cast<std::size_t>(op.size) * static_cast<std::size_t>(nc);
                    const std::vector<double> full =
                        pd.value.size() == n
                            ? pd.value
                            : io::readPatchEntry(f.patches[p].dict, "value", nc, static_cast<std::size_t>(op.size));
                    if (full.size() != n)
                        io::refuse(kTool, path + ": patch " + op.name + ": value of a patch that loses faces");
                    std::vector<double> v;
                    for (label k : keep)
                        for (int c = 0; c < nc; ++c) v.push_back(full[static_cast<std::size_t>(k * nc + c)]);
                    // Dictionary text is ASCII (exact digits); the field writer
                    // writes it in the case's format.
                    io::WriteOptions to = wo;
                    if (to.binary) {
                        to.binary = false;
                        to.precision = 0;
                    }
                    pd.dict.setText("value", v.empty() ? std::string(wo.binary ? "nonuniform 0" : "nonuniform 0()")
                                                       : entryText(v, nc, ltype, to));
                    pd.value = v;
                    pd.valueUniform = false;
                    // OpenFOAM's binary empty list is `0`: written as the text.
                    if (v.empty() && wo.binary) pd.valueInPlace = true;
                }
            }
            fields.emplace_back(name, std::move(o));
        }

        // Write.
        fs::path outDir;
        std::string location, timeName;
        if (overwrite) {
            outDir = pmDir;
            timeName = start.name;
            location = (fs::path("constant") / regionPath / "polyMesh").string();
        } else {
            timeName = io::timeName(start.value + control.deltaT, control);
            outDir = root / timeName / regionPath / "polyMesh";
            location = (fs::path(timeName) / regionPath / "polyMesh").string();
        }
        std::cout << "Writing mesh to time " << timeName << "\n";
        io::writePolyMesh(out, outDir.string(), wo, &ox, location);
        if (ox.cellZones.empty())
            io::writeZones({}, (outDir / "cellZones").string(), "regIOobject", "cellLabels", wo, location);
        if (ox.faceZones.empty())
            io::writeZones({}, (outDir / "faceZones").string(), "regIOobject", "faceLabels", wo, location);
        if (ox.pointZones.empty())
            io::writeZones({}, (outDir / "pointZones").string(), "regIOobject", "pointLabels", wo, location);
        const fs::path fdir = root / timeName / regionPath;
        fs::create_directories(fdir, ec);
        for (const auto& [name, fld] : fields)
            io::writeField((fdir / name).string(), fld, regionPath.empty() ? timeName : (fs::path(timeName) / regionPath).string(), wo);
        if (split) {
            // The sets and processor addressing of the mesh written are
            // removed; the duplicated points (both labels) go to a pointSet.
            fs::remove_all(outDir / "sets", ec);
            for (const char* n :
                 {"pointProcAddressing", "faceProcAddressing", "cellProcAddressing", "boundaryProcAddressing"}) {
                fs::remove(outDir / n, ec);
                fs::remove(outDir / (std::string(n) + ".gz"), ec);
            }
            std::vector<label> count(static_cast<std::size_t>(mesh.nPoints()), 0), ins;
            for (std::size_t p = 0; p < pointMap.size(); ++p) {
                const label o = pointMap[p];
                if (++count[static_cast<std::size_t>(o)] > 1) {
                    ins.push_back(o);
                    ins.push_back(static_cast<label>(p));
                }
            }
            const std::vector<label> order = foamLabelHashOrder(ins, 100);
            std::cout << "Writing " << order.size() << " duplicated points to pointSet "
                      << fs::absolute(outDir / "sets" / "duplicatedPoints").lexically_normal() << "\n\n";
            fs::create_directories(outDir / "sets", ec);
            std::string st = io::fileHeader("pointSet", location + "/sets", "duplicatedPoints", wo);
            io::WriteOptions so = wo;
            so.binary = false;  // OpenFOAM writes set labels as text
            const std::size_t atst = st.size();
            io::appendLabelList(st, order.data(), order.size(), so);
            // (v2412 HashSet::writeList: a long list after a blank line, a
            // short one ended at its bracket.)
            if (!io::foundationDialect() && io::esiVersion() >= 2412) {
                io::foundationListGap(st, atst, false);
                if (order.size() <= 10 && st.back() == '\n') st.pop_back();
            }
            st += io::fileFooter();
            io::writeFileContents((outDir / "sets" / "duplicatedPoints").string(), st, wo.compress);
        }
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela mergeOrSplitBaffles):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
