// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela removeFaces`: OpenFOAM v1912's removeFaces utility (the removeFaces
// engine with minCos 2, i.e. no angle check):
//  - compatibleRemoves: the faceSet's faces join their two cells into
//    regions (master = lowest cell); then every internal face between two
//    cells of one region is removed (written to the faceSet
//    compatibleRemoves in labelHashSet order).
//  - edges: an edge whose faces all go, or that keeps exactly two faces
//    that are both internal and between the same pair of regions or both on
//    one patch, is removed; points left with no or two edges go.
//  - faces left connected across removed edges are merged: the merged face
//    walks the outer edge loop of their patch (PrimitivePatch numbering),
//    starts at the face holding the loop's first edge in loop direction and
//    takes that face's label, patch and zone; the others are removed into
//    it. Other faces touching removed cells, edges or points lose the
//    removed points and get the region masters as owner/neighbour
//    (reversed when the owner would be the higher cell).
//  - volume fields are mapped as polyTopoChange's mappers do: merged cells
//    and merged patch faces average with weights 1/n (master first, then the
//    others by old label), the rest copy.
// Refused: coupled patches, the "not merging faces across patch boundary
// edge" case (its warning needs OpenFOAM's edge numbering), surface and
// point fields, per-face patch entries other than `value` on patches whose
// faces merge.

#include "vela/utilities/remove_faces.hpp"

#include <algorithm>
#include <filesystem>
#include <functional>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>

#include "field_files.hpp"
#include "primitive_patch.hpp"
#include "topo_change.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/geometry.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

#ifdef VELA_SINGLE_PRECISION
int runRemoveFaces(const std::vector<std::string>& /*argv*/) {
    std::cerr << "--> VelaCFD FATAL ERROR (vela removeFaces):\nunsupported [removeFaces]: single-precision builds "
                 "(VELA_SINGLE_PRECISION)\n";
    return 2;
}
#else
namespace {

constexpr const char* kTool = "removeFaces";

// The faceSet file order of a labelHashSet built from a list.
std::vector<label> readSetHashOrder(const std::string& path) {
    const std::vector<label> labels = io::readSetLabels(path);
    // topoSet read: HashTable capacity max(128, pow2 >= 2n), newest first.
    std::size_t cap = 128;
    while (cap < 2 * labels.size()) cap *= 2;
    std::vector<std::vector<label> > buckets(cap);
    std::set<label> seen;
    for (label f : labels) {
        if (!seen.insert(f).second) continue;
        auto& b = buckets[static_cast<std::size_t>(f) & (cap - 1)];
        b.insert(b.begin(), f);
    }
    std::vector<label> out;
    for (const auto& b : buckets) out.insert(out.end(), b.begin(), b.end());
    return out;
}

[[noreturn]] void fatal(const std::string& msg) { throw std::runtime_error(msg); }

}  // namespace

int runRemoveFaces(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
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
                std::cout << "Usage: vela removeFaces [-case <dir>] [-overwrite] [-noOverwrite] <faceSet>\n"
                             "Remove the faces of a faceSet by combining the cells on both sides, as\n"
                             "OpenFOAM's removeFaces does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, "option " + s);
            } else {
                args.push_back(s);
            }
        }
        if (args.size() != 1)
            throw std::runtime_error("Wrong number of arguments, expected 1 found " + std::to_string(args.size()));
        const std::string setName = args[0];
        const fs::path root(caseDir);
        // OpenFOAM 13 overwrites by default; -noOverwrite writes the mesh to
        // the next time.
        if (io::isFoundationCase(caseDir))
            overwrite = !noOverwrite;
        else if (noOverwrite)
            io::refuse(kTool, "-noOverwrite outside OpenFOAM 13 cases");
        const io::ControlDict control = io::readControlDict(caseDir);
        io::WriteOptions wo = control.writeOptions();
        wo.pointsMinPrecision = 0;
        io::TimeDir start{control.startTime, io::timeName(control.startTime, control)};
        {
            // OpenFOAM's Time: the startTime value itself (startFrom startTime).
            const StartTime s0 = startTimeOf(control, caseDir);
            start = io::TimeDir{s0.value, s0.name};
        }
        std::cout << "Create time\n\n";
        printOptimisationSwitches(control, kTool);
        std::cout << "Create mesh for time = " << start.name << "\n\n";

        std::string inst = "constant";
        for (const io::TimeDir& t : io::listTimes(caseDir))
            if (t.value <= start.value && fs::exists(root / t.name / "polyMesh" / "faces")) inst = t.name;
        const std::string pmDir = (root / inst / "polyMesh").string();
        if (!fs::exists(fs::path(pmDir) / "points")) io::refuse(kTool, "points in another instance than the faces");
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(pmDir, &extras);
        const std::vector<PPoint> pts = readMeshPointsDouble(pmDir);
        for (const Patch& p : mesh.patches)
            if (isCoupledPatchType(p.type)) io::refuse(kTool, p.type + " patch " + p.name);
        const label nF = mesh.nFaces(), nIF = mesh.nInternalFaces(), nC = mesh.nCells;
        const auto nP = static_cast<label>(pts.size());
        auto internal = [&](label f) { return f < nIF; };
        auto own = [&](label f) { return mesh.owner[static_cast<std::size_t>(f)]; };
        auto nei = [&](label f) { return mesh.neighbour[static_cast<std::size_t>(f)]; };
        std::vector<label> patchOf(static_cast<std::size_t>(nF), -1);
        for (std::size_t p = 0; p < mesh.patches.size(); ++p)
            for (label i = 0; i < mesh.patches[p].size; ++i)
                patchOf[static_cast<std::size_t>(mesh.patches[p].start + i)] = static_cast<label>(p);

        const std::vector<label> candidates = readSetHashOrder((fs::path(pmDir) / "sets" / setName).string());
        std::cout << "Read " << candidates.size() << " faces to remove\n\n";

        // ---- compatibleRemoves ---------------------------------------------
        std::vector<std::vector<label> > cellCells(static_cast<std::size_t>(nC));
        for (label f = 0; f < nIF; ++f) {
            cellCells[static_cast<std::size_t>(own(f))].push_back(nei(f));
            cellCells[static_cast<std::size_t>(nei(f))].push_back(own(f));
        }
        std::vector<label> cellRegion(static_cast<std::size_t>(nC), -1), regionMaster(static_cast<std::size_t>(nC), -1);
        label nRegions = 0;
        std::function<void(label, label, label)> changeCellRegion = [&](label c, label oldR, label newR) {
            std::vector<label> stack{c};
            while (!stack.empty()) {
                const label x = stack.back();
                stack.pop_back();
                if (cellRegion[static_cast<std::size_t>(x)] != oldR) continue;
                cellRegion[static_cast<std::size_t>(x)] = newR;
                for (label y : cellCells[static_cast<std::size_t>(x)]) stack.push_back(y);
            }
        };
        for (label f : candidates) {
            if (f < 0 || f >= nF) fatal("Face " + std::to_string(f) + " out of range");
            if (!internal(f)) fatal("Not internal face:" + std::to_string(f));
            const label o = own(f), n = nei(f);
            const label r0 = cellRegion[static_cast<std::size_t>(o)], r1 = cellRegion[static_cast<std::size_t>(n)];
            if (r0 == -1) {
                if (r1 == -1) {
                    cellRegion[static_cast<std::size_t>(o)] = nRegions;
                    cellRegion[static_cast<std::size_t>(n)] = nRegions;
                    regionMaster[static_cast<std::size_t>(nRegions)] = o;
                    ++nRegions;
                } else {
                    cellRegion[static_cast<std::size_t>(o)] = r1;
                    regionMaster[static_cast<std::size_t>(r1)] =
                        std::min(o, regionMaster[static_cast<std::size_t>(r1)]);
                }
            } else if (r1 == -1) {
                cellRegion[static_cast<std::size_t>(n)] = r0;
            } else if (r0 != r1) {
                label kept, freed;
                if (r0 < r1) {
                    changeCellRegion(n, r1, r0);
                    kept = r0;
                    freed = r1;
                } else {
                    changeCellRegion(o, r0, r1);
                    kept = r1;
                    freed = r0;
                }
                const label m0 = regionMaster[static_cast<std::size_t>(r0)],
                            m1 = regionMaster[static_cast<std::size_t>(r1)];
                regionMaster[static_cast<std::size_t>(freed)] = -1;
                regionMaster[static_cast<std::size_t>(kept)] = std::min(m0, m1);
            }
        }
        regionMaster.resize(static_cast<std::size_t>(nRegions));
        {
            std::vector<label> nCells(static_cast<std::size_t>(nRegions), 0);
            for (label c = 0; c < nC; ++c) {
                const label r = cellRegion[static_cast<std::size_t>(c)];
                if (r == -1) continue;
                ++nCells[static_cast<std::size_t>(r)];
                if (c < regionMaster[static_cast<std::size_t>(r)])
                    fatal("Not lowest numbered : cell:" + std::to_string(c) + " region:" + std::to_string(r) +
                          " regionmaster:" + std::to_string(regionMaster[static_cast<std::size_t>(r)]));
            }
            for (label r = 0; r < nRegions; ++r)
                if (nCells[static_cast<std::size_t>(r)] == 1)
                    fatal("Region " + std::to_string(r) + " has only 1 cells in it");
        }
        std::vector<label> facesToRemove;
        for (label f = 0; f < nIF; ++f) {
            const label r = cellRegion[static_cast<std::size_t>(own(f))];
            if (r != -1 && r == cellRegion[static_cast<std::size_t>(nei(f))]) facesToRemove.push_back(f);
        }
        std::cout << "Original faces to be removed:" << candidates.size()
                  << "\nNew faces to be removed:" << facesToRemove.size() << "\n\n";
        const std::string setsLoc = inst + "/polyMesh/sets";
        std::cout << "Writing new faces to be removed to faceSet \"" << setsLoc << "/compatibleRemoves\"\n";
        {
            io::WriteOptions o = wo;
            o.binary = false;
            const fs::path dir = fs::path(pmDir) / "sets";
            fs::create_directories(dir);
            const std::vector<label> order =
                labelHashSetOrder(facesToRemove, 2 * static_cast<label>(facesToRemove.size()));
            std::string s = io::fileHeader("faceSet", setsLoc, "compatibleRemoves", o);
            io::appendLabelList(s, order.data(), order.size(), o);
            s += io::fileFooter();
            io::writeFileContents((dir / "compatibleRemoves").string(), s, false);
        }

        // ---- volume fields of the start time --------------------------------
        const fs::path tdir = root / start.name;
        std::vector<label> sizes;
        for (const Patch& p : mesh.patches) sizes.push_back(p.size);
        std::vector<std::pair<std::string, std::string> > fieldFiles;
        {
            std::error_code ec;
            const std::vector<std::string> order = {"volScalarField", "volVectorField", "volSphericalTensorField",
                                                    "volSymmTensorField", "volTensorField"};
            std::map<std::string, std::string> all;
            if (fs::is_directory(tdir, ec)) all = fieldsIn(tdir);
            for (const auto& [name, cls] : all)
                if (kindOf(cls) == FieldKind::surface) io::refuse(kTool, (tdir / name).string() + ": " + cls);
            for (const std::string& cls : order)
                for (const auto& [name, c] : all)
                    if (c == cls) {
                        if (cls == "volSphericalTensorField") io::refuse(kTool, (tdir / name).string() + ": " + cls);
                        fieldFiles.emplace_back(name, cls);
                        std::cout << "Reading " << cls << ": " << name << "\n";
                    }
        }

        // ---- removeFaces::setRefinement --------------------------------------
        std::vector<char> removedFace(static_cast<std::size_t>(nF), 0);
        for (label f : facesToRemove) removedFace[static_cast<std::size_t>(f)] = 1;
        // Mesh edges (own numbering; only counts and adjacency are used).
        std::map<std::pair<label, label>, label> edgeOf;
        std::vector<std::array<label, 2> > edges;
        std::vector<std::vector<label> > faceEdges(static_cast<std::size_t>(nF)), edgeFaces;
        for (label f = 0; f < nF; ++f) {
            const label* v = mesh.face(f);
            const label n = mesh.faceSize(f);
            for (label i = 0; i < n; ++i) {
                const label a = v[i], b = v[(i + 1) % n];
                const auto key = std::make_pair(std::min(a, b), std::max(a, b));
                auto [it, added] = edgeOf.emplace(key, static_cast<label>(edges.size()));
                if (added) {
                    edges.push_back({key.first, key.second});
                    edgeFaces.emplace_back();
                }
                faceEdges[static_cast<std::size_t>(f)].push_back(it->second);
                auto& ef = edgeFaces[static_cast<std::size_t>(it->second)];
                if (ef.empty() || ef.back() != f) ef.push_back(f);
            }
        }
        const auto nE = static_cast<label>(edges.size());
        std::vector<label> nFacesPerEdge(static_cast<std::size_t>(nE), -1);
        for (label f : facesToRemove)
            for (label e : faceEdges[static_cast<std::size_t>(f)]) {
                label& c = nFacesPerEdge[static_cast<std::size_t>(e)];
                if (c == -1)
                    c = static_cast<label>(edgeFaces[static_cast<std::size_t>(e)].size()) - 1;
                else
                    --c;
            }
        for (label e = 0; e < nE; ++e) {
            if (nFacesPerEdge[static_cast<std::size_t>(e)] != -1) continue;
            const auto n = static_cast<label>(edgeFaces[static_cast<std::size_t>(e)].size());
            if (n > 2)
                nFacesPerEdge[static_cast<std::size_t>(e)] = n;
            else if (n < 2)
                fatal("Problem : edge has too few face neighbours");
        }
        for (label e = 0; e < nE; ++e) {
            if (nFacesPerEdge[static_cast<std::size_t>(e)] != 2) continue;
            label f0 = -1, f1 = -1;
            for (label f : edgeFaces[static_cast<std::size_t>(e)]) {
                if (removedFace[static_cast<std::size_t>(f)]) continue;
                if (f0 == -1) {
                    f0 = f;
                } else {
                    f1 = f;
                    break;
                }
            }
            if (!internal(f0) && !internal(f1)) {
                if (patchOf[static_cast<std::size_t>(f0)] != patchOf[static_cast<std::size_t>(f1)])
                    io::refuse(kTool, "faces " + std::to_string(f0) + " and " + std::to_string(f1) +
                                          " meet across a patch boundary edge (OpenFOAM warns with its own "
                                          "edge numbering)");
            } else if (internal(f0) != internal(f1)) {
                fatal(
                    "Problem : edge would have one boundary face and one internal face using it.\n"
                    "Your remove pattern is probably incorrect.");
            } else {
                const label a0 = cellRegion[static_cast<std::size_t>(own(f0))],
                            b0 = cellRegion[static_cast<std::size_t>(nei(f0))];
                const label a1 = cellRegion[static_cast<std::size_t>(own(f1))],
                            b1 = cellRegion[static_cast<std::size_t>(nei(f1))];
                const bool same = (a0 == a1 && b0 == b1) || (a0 == b1 && b0 == a1);
                if (!same) nFacesPerEdge[static_cast<std::size_t>(e)] = 3;
            }
        }
        for (label e = 0; e < nE; ++e)
            if (nFacesPerEdge[static_cast<std::size_t>(e)] == 1) fatal("Problem : edge would get 1 face using it only");
        std::vector<char> edgeRemoved(static_cast<std::size_t>(nE), 0);
        for (label e = 0; e < nE; ++e) {
            const label c = nFacesPerEdge[static_cast<std::size_t>(e)];
            if (c == 0 || c == 2) edgeRemoved[static_cast<std::size_t>(e)] = 1;
        }
        // Face regions: faces connected across edges that keep 0..2 faces.
        std::vector<label> faceRegion(static_cast<std::size_t>(nF), -1);
        label nFaceRegions = 0;
        for (label startF = 0; startF < nF; ++startF) {
            if (faceRegion[static_cast<std::size_t>(startF)] != -1 || removedFace[static_cast<std::size_t>(startF)])
                continue;
            label n = 0;
            std::vector<label> stack{startF};
            while (!stack.empty()) {
                const label f = stack.back();
                stack.pop_back();
                if (faceRegion[static_cast<std::size_t>(f)] != -1 || removedFace[static_cast<std::size_t>(f)]) continue;
                faceRegion[static_cast<std::size_t>(f)] = nFaceRegions;
                ++n;
                for (label e : faceEdges[static_cast<std::size_t>(f)]) {
                    const label c = nFacesPerEdge[static_cast<std::size_t>(e)];
                    if (c >= 0 && c <= 2)
                        for (label g : edgeFaces[static_cast<std::size_t>(e)]) stack.push_back(g);
                }
            }
            if (n == 1)
                faceRegion[static_cast<std::size_t>(startF)] = -2;
            else
                ++nFaceRegions;
        }
        // Points: those left with no or two edges go.
        std::vector<label> nEdgesPerPoint(static_cast<std::size_t>(nP), 0);
        for (const auto& e : edges) {
            ++nEdgesPerPoint[static_cast<std::size_t>(e[0])];
            ++nEdgesPerPoint[static_cast<std::size_t>(e[1])];
        }
        for (label e = 0; e < nE; ++e)
            if (edgeRemoved[static_cast<std::size_t>(e)]) {
                --nEdgesPerPoint[static_cast<std::size_t>(edges[static_cast<std::size_t>(e)][0])];
                --nEdgesPerPoint[static_cast<std::size_t>(edges[static_cast<std::size_t>(e)][1])];
            }
        std::vector<char> pointRemoved(static_cast<std::size_t>(nP), 0);
        for (label p = 0; p < nP; ++p) {
            const label c = nEdgesPerPoint[static_cast<std::size_t>(p)];
            if (c == 1) fatal("Problem : point would get 1 edge using it only. pointi:" + std::to_string(p));
            if (c == 0 || c == 2) pointRemoved[static_cast<std::size_t>(p)] = 1;
        }
        // Affected faces.
        std::vector<std::vector<label> > cellFaces(static_cast<std::size_t>(nC)),
            pointFaces(static_cast<std::size_t>(nP));
        for (label f = 0; f < nF; ++f) {
            cellFaces[static_cast<std::size_t>(own(f))].push_back(f);
            if (internal(f)) cellFaces[static_cast<std::size_t>(nei(f))].push_back(f);
            for (label k = 0; k < mesh.faceSize(f); ++k)
                pointFaces[static_cast<std::size_t>(mesh.face(f)[k])].push_back(f);
        }
        std::vector<char> affected(static_cast<std::size_t>(nF), 0);
        std::vector<char> cellRemoved(static_cast<std::size_t>(nC), 0);
        auto masterOf = [&](label c) {
            const label r = cellRegion[static_cast<std::size_t>(c)];
            return r == -1 ? c : regionMaster[static_cast<std::size_t>(r)];
        };
        for (label c = 0; c < nC; ++c)
            if (masterOf(c) != c) {
                cellRemoved[static_cast<std::size_t>(c)] = 1;
                for (label f : cellFaces[static_cast<std::size_t>(c)]) affected[static_cast<std::size_t>(f)] = 1;
            }
        for (label f : facesToRemove) affected[static_cast<std::size_t>(f)] = 1;
        for (label e = 0; e < nE; ++e)
            if (edgeRemoved[static_cast<std::size_t>(e)])
                for (label f : edgeFaces[static_cast<std::size_t>(e)]) affected[static_cast<std::size_t>(f)] = 1;
        for (label p = 0; p < nP; ++p)
            if (pointRemoved[static_cast<std::size_t>(p)])
                for (label f : pointFaces[static_cast<std::size_t>(p)]) affected[static_cast<std::size_t>(f)] = 1;

        // The faces as polyTopoChange holds them.
        std::vector<TopoFace> tf(static_cast<std::size_t>(nF));
        for (label f = 0; f < nF; ++f) {
            TopoFace& t = tf[static_cast<std::size_t>(f)];
            t.v.assign(mesh.face(f), mesh.face(f) + mesh.faceSize(f));
            t.own = own(f);
            t.nei = internal(f) ? nei(f) : -1;
            t.patch = patchOf[static_cast<std::size_t>(f)];
            t.master = f;
        }
        for (label f : facesToRemove) {
            tf[static_cast<std::size_t>(f)].removed = true;
            affected[static_cast<std::size_t>(f)] = 0;
        }
        auto modFace = [&](label f, std::vector<label> v, label o, label n) {
            TopoFace& t = tf[static_cast<std::size_t>(f)];
            if (n == -1 || o < n) {
                t.v = std::move(v);
                t.own = o;
                t.nei = n;
            } else {
                std::reverse(v.begin() + 1, v.end());
                t.v = std::move(v);
                t.own = n;
                t.nei = o;
            }
        };
        // Merge sets of faces (new face -> old faces, master first).
        std::map<label, std::vector<label> > mergedInto;
        std::vector<std::vector<label> > regionFaces(static_cast<std::size_t>(nFaceRegions));
        for (label f = 0; f < nF; ++f)
            if (faceRegion[static_cast<std::size_t>(f)] >= 0)
                regionFaces[static_cast<std::size_t>(faceRegion[static_cast<std::size_t>(f)])].push_back(f);
        for (const std::vector<label>& rFaces : regionFaces) {
            if (rFaces.size() <= 1) fatal("Region contains only one face");
            std::vector<std::vector<label> > pf;
            for (label f : rFaces) pf.emplace_back(mesh.face(f), mesh.face(f) + mesh.faceSize(f));
            const PrimitivePatch pp(pf);
            const std::vector<std::vector<label> > loops = pp.edgeLoops();
            if (loops.size() != 1)
                fatal("Cannot merge faces into single face since outside vertices do not form single loop but form " +
                      std::to_string(loops.size()) + " loops instead.");
            const std::vector<label>& loop = loops[0];
            label masterIndex = -1;
            bool reverseLoop = false;
            for (std::size_t i = 0; i < pp.localFaces.size() && masterIndex == -1; ++i) {
                const std::vector<label>& lf = pp.localFaces[i];
                const auto n = static_cast<label>(lf.size());
                label i0 = -1, i1 = -1;
                for (label k = 0; k < n; ++k) {
                    if (lf[static_cast<std::size_t>(k)] == loop[0]) i0 = k;
                    if (lf[static_cast<std::size_t>(k)] == loop[1] && i1 == -1) i1 = k;
                }
                if (i0 == -1 || i1 == -1) continue;
                if (i1 == (i0 + 1) % n) {
                    masterIndex = static_cast<label>(i);
                    reverseLoop = false;
                } else if (i1 == (i0 + n - 1) % n) {
                    masterIndex = static_cast<label>(i);
                    reverseLoop = true;
                }
            }
            if (masterIndex == -1) fatal("Problem");
            const label f = rFaces[static_cast<std::size_t>(masterIndex)];
            std::vector<label> v;
            for (label lp : loop) {
                const label p = pp.meshPoints[static_cast<std::size_t>(lp)];
                if (!pointRemoved[static_cast<std::size_t>(p)]) v.push_back(p);
            }
            if (reverseLoop) std::reverse(v.begin(), v.end());
            modFace(f, v, masterOf(own(f)), internal(f) ? masterOf(nei(f)) : -1);
            std::vector<label> set{f};
            for (std::size_t i = 0; i < rFaces.size(); ++i)
                if (static_cast<label>(i) != masterIndex) {
                    tf[static_cast<std::size_t>(rFaces[i])].removed = true;
                    set.push_back(rFaces[i]);
                }
            std::sort(set.begin() + 1, set.end());
            mergedInto[f] = set;
            for (label g : rFaces) affected[static_cast<std::size_t>(g)] = 0;
        }
        for (label f = 0; f < nF; ++f) {
            if (!affected[static_cast<std::size_t>(f)]) continue;
            std::vector<label> v;
            for (label k = 0; k < mesh.faceSize(f); ++k) {
                const label p = mesh.face(f)[k];
                if (!pointRemoved[static_cast<std::size_t>(p)]) v.push_back(p);
            }
            modFace(f, v, masterOf(own(f)), internal(f) ? masterOf(nei(f)) : -1);
        }
        // polyTopoChange::compact refuses faces left with < 3 points.
        for (label f = 0; f < nF; ++f)
            if (!tf[static_cast<std::size_t>(f)].removed && tf[static_cast<std::size_t>(f)].v.size() < 3)
                fatal("Created illegal face at position:" + std::to_string(f) + " when filtering removed points");
        if (!extras.faceZones.empty() || !extras.pointZones.empty())
            io::refuse(kTool, "a mesh with face or point zones");

        PolyMesh base;
        base.nCells = nC;
        for (const PPoint& p : pts) base.points.push_back(Vec3{p[0], p[1], p[2]});
        base.patches = mesh.patches;
        TopoResult r = changeMesh(base, tf, cellRemoved, pointRemoved);

        io::MeshExtras ox;
        ox.patches = extras.patches;
        // Cell zones: the kept cells, renumbered.
        std::vector<label> newCell(static_cast<std::size_t>(nC), -1);
        for (std::size_t i = 0; i < r.cellMap.size(); ++i)
            newCell[static_cast<std::size_t>(r.cellMap[i])] = static_cast<label>(i);
        for (const io::Zone& z : extras.cellZones) {
            io::Zone nz = z;
            nz.labels.clear();
            for (label c : z.labels)
                if (newCell[static_cast<std::size_t>(c)] >= 0)
                    nz.labels.push_back(newCell[static_cast<std::size_t>(c)]);
            ox.cellZones.push_back(nz);
        }

        // ---- field mapping ---------------------------------------------------
        // Cell merge sets: master first, then the others by old label.
        std::vector<std::vector<label> > cellSources(r.cellMap.size());
        for (std::size_t i = 0; i < r.cellMap.size(); ++i) cellSources[i] = {r.cellMap[i]};
        for (label c = 0; c < nC; ++c)
            if (cellRemoved[static_cast<std::size_t>(c)])
                cellSources[static_cast<std::size_t>(newCell[static_cast<std::size_t>(masterOf(c))])].push_back(c);
        // A mapper interpolates (0 + w*x over the set) once anything of its
        // kind was merged; otherwise it copies.
        const bool cellInterp = std::any_of(cellRemoved.begin(), cellRemoved.end(), [](char x) { return x != 0; });
        const bool faceInterp = !mergedInto.empty();
        // cellMapper weights merged cells by the old cell volumes
        // (w = V/sumV, summed in set order); faces use 1/n.
        const MeshGeometry geo = computeGeometry(mesh);
        auto mapValues = [&geo](const std::vector<double>& src, const std::vector<std::vector<label> >& from, int nc,
                                bool interp, bool volumeWeighted) {
            std::vector<double> out(from.size() * static_cast<std::size_t>(nc));
            for (std::size_t i = 0; i < from.size(); ++i) {
                std::vector<double> w(from[i].size(), 1.0 / static_cast<double>(from[i].size()));
                if (volumeWeighted && from[i].size() > 1) {
                    double sumV = 0;
                    for (std::size_t j = 0; j < from[i].size(); ++j) {
                        w[j] = static_cast<double>(geo.cellVolumes[static_cast<std::size_t>(from[i][j])]);
                        sumV += w[j];
                    }
                    if (sumV > 1e-300)
                        for (double& x : w) x /= sumV;
                    else
                        std::fill(w.begin(), w.end(), 1.0 / static_cast<double>(from[i].size()));
                }
                for (int k = 0; k < nc; ++k) {
                    auto at = [&](label o) {
                        return src[static_cast<std::size_t>(o) * static_cast<std::size_t>(nc) +
                                   static_cast<std::size_t>(k)];
                    };
                    double s = 0.0;
                    if (interp)
                        for (std::size_t j = 0; j < from[i].size(); ++j) s += w[j] * at(from[i][j]);
                    else
                        s = at(from[i][0]);
                    out[i * static_cast<std::size_t>(nc) + static_cast<std::size_t>(k)] = s;
                }
            }
            return out;
        };
        std::vector<std::pair<std::string, io::FieldData> > fields;
        for (const auto& [name, cls] : fieldFiles) {
            const std::string path = (tdir / name).string();
            const io::FieldData f = io::readField(path, &extras.patches, &sizes, nC);
            const int nc = f.nComponents;
            const char* ltype = nc == 1 ? "scalar" : nc == 3 ? "vector" : nc == 6 ? "symmTensor" : "tensor";
            const std::vector<double> cellValues = f.internalValues(static_cast<std::size_t>(nC));
            io::FieldData o = f;
            {
                std::vector<double> v = mapValues(cellValues, cellSources, nc, cellInterp, true);
                if (allSame(v, nc)) {
                    v.resize(static_cast<std::size_t>(nc));
                    o.internalUniform = true;
                } else {
                    o.internalUniform = false;
                }
                o.internal = v;
            }
            for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
                const Patch& op = mesh.patches[p];
                const Patch& np = r.mesh.patches[p];
                io::PatchFieldData& pd = o.patches[p];
                std::vector<double> pi;
                for (label i = 0; i < op.size; ++i) {
                    const label c = own(op.start + i);
                    for (int k = 0; k < nc; ++k) pi.push_back(cellValues[static_cast<std::size_t>(c * nc + k)]);
                }
                writtenForm(pd, pi, nc, op.size, true, wo, path + ": patch " + op.name, kTool, name);
                spaceIfGeneric(pd, f.className, {}, wo);
                // New patch face -> old patch faces.
                std::vector<std::vector<label> > from;
                bool identity = np.size == op.size;
                for (label i = 0; i < np.size; ++i) {
                    const label old = r.faceMap[static_cast<std::size_t>(np.start + i)];
                    std::vector<label> s{old - op.start};
                    if (auto it = mergedInto.find(old); it != mergedInto.end()) {
                        s.clear();
                        for (label g : it->second) s.push_back(g - op.start);
                    }
                    if (s.size() != 1 || s[0] != i) identity = false;
                    from.push_back(s);
                }
                if (identity && !faceInterp) continue;
                const io::Dictionary src = pd.dict;
                for (const io::Entry* e : src.entries()) {
                    if (e->isDict()) continue;
                    const io::TokenList& t = e->stream();
                    if (t.empty() || !(t[0].isWord("nonuniform") || t[0].isWord("uniform"))) continue;
                    if (e->keyword() != "value") {
                        if (identity) continue;
                        io::refuse(kTool, path + ": patch " + op.name + ": entry " + e->keyword() +
                                              " on a patch whose faces merge");
                    }
                    const std::size_t n = static_cast<std::size_t>(op.size) * static_cast<std::size_t>(nc);
                    const std::vector<double> full =
                        pd.value.size() == n
                            ? pd.value
                            : io::readPatchEntry(pd.dict, "value", nc, static_cast<std::size_t>(op.size));
                    if (full.size() != n) io::refuse(kTool, path + ": patch " + op.name + ": value size");
                    const std::vector<double> v = mapValues(full, from, nc, faceInterp, false);
                    io::WriteOptions to = wo;
                    if (to.binary) {
                        to.binary = false;
                        to.precision = 0;
                    }
                    pd.dict.setText("value", v.empty() ? std::string(wo.binary ? "nonuniform 0" : "nonuniform 0()")
                                                       : entryText(v, nc, ltype, to));
                    pd.value = v;
                    pd.valueUniform = false;
                    if (v.empty() && wo.binary) pd.valueInPlace = true;
                }
            }
            fields.emplace_back(name, std::move(o));
        }

        // ---- write -----------------------------------------------------------
        const std::string timeName = overwrite ? start.name : io::timeName(start.value + control.deltaT, control);
        const std::string meshInst = overwrite ? inst : timeName;
        const fs::path outDir = root / meshInst / "polyMesh";
        const std::string location = meshInst + "/polyMesh";
        std::cout << "Writing mesh to time " << timeName << "\n";
        fs::create_directories(outDir);
        io::writePolyMesh(r.mesh, outDir.string(), wo, &ox, location);
        if (ox.cellZones.empty())
            io::writeZones({}, (outDir / "cellZones").string(), "regIOobject", "cellLabels", wo, location);
        io::writeZones({}, (outDir / "faceZones").string(), "regIOobject", "faceLabels", wo, location);
        io::writeZones({}, (outDir / "pointZones").string(), "regIOobject", "pointLabels", wo, location);
        const fs::path fdir = root / timeName;
        fs::create_directories(fdir);
        for (const auto& [name, fld] : fields) io::writeField((fdir / name).string(), fld, timeName, wo);
        // topoSet::removeFiles: the sets of the written mesh instance.
        std::error_code ec;
        fs::remove_all(outDir / "sets", ec);
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela removeFaces):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}
#endif

}  // namespace vela::utilities
