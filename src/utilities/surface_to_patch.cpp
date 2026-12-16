// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela surfaceToPatch <surface>`: OpenFOAM v1912's surfaceToPatch. Every
// boundary face (or every face of -faceSet) takes the patch named after the
// region of the nearest surface triangle (boundaryMesh::getNearest):
//  - the triangles go into two bins by the sign of their unit normal
//    against (3 2 1) (|sign| < 1e-5 in both); in each bin the triangle
//    nearest the face centre within |tol * mesh bounding-box span| counts;
//  - with a hit in both bins: when the two normals agree in sign with the
//    face's, the nearer, else (both within 1% of the face's size) the one
//    whose normal agrees, else the nearer; distances are compared
//    TRUNCATED TO INTEGERS (OpenFOAM stores them in labels), so the
//    second bin wins ties;
//  - the surface regions are patches in region order (the surface's names
//    when every region is used, else patch<i>), added to the mesh as type
//    patch where it has none of that name;
//  - faces without a triangle in reach are written to the faceSet
//    unmatchedFaces (constant/polyMesh/sets); when anything changed the
//    mesh goes to start + deltaT with the boundary faces regrouped by patch
//    (old order within a patch) and empty zone files.
// Nearest-triangle ties between triangles that would give different
// results, distances at an integer or at the search radius, and coupled
// patches are refused.
#include "vela/utilities/surface_to_patch.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>

#ifndef VELA_SINGLE_PRECISION
#include "foam_octree.hpp"
#include "foam_tri_geometry.hpp"
#endif
#include "field_files.hpp"
#include "primitive_patch.hpp"
#include "tri_surface_io.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

#ifdef VELA_SINGLE_PRECISION
int runSurfaceToPatch(const std::vector<std::string>& /*argv*/) {
    std::cerr
        << "--> VelaCFD FATAL ERROR (vela surfaceToPatch):\nunsupported [surfaceToPatch]: single-precision builds "
           "(VELA_SINGLE_PRECISION)\n";
    return 2;
}
#else
namespace {

constexpr const char* kTool = "surfaceToPatch";

using P3 = std::array<double, 3>;
P3 sub(const P3& a, const P3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
P3 mul(double s, const P3& a) { return {s * a[0], s * a[1], s * a[2]}; }
double dot(const P3& a, const P3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
double mag(const P3& a) { return std::sqrt(dot(a, a)); }

std::string vecText(const P3& v) {
    std::ostringstream o;
    o.precision(6);
    o << '(' << v[0] << ' ' << v[1] << ' ' << v[2] << ')';
    return o.str();
}

}  // namespace

int runSurfaceToPatch(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    std::string setName;
    double searchTol = 1e-3;
    std::vector<std::string> args;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-faceSet" && i + 1 < argv.size()) {
                setName = argv[++i];
            } else if (s == "-tol" && i + 1 < argv.size()) {
                searchTol = std::stod(argv[++i]);
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela surfaceToPatch [-case <dir>] [-faceSet <name>] [-tol <fraction>] <surface>\n"
                             "Give boundary faces the patch of the nearest surface region, as OpenFOAM's\n"
                             "surfaceToPatch does.\n";
                return 0;
            } else if (s.size() > 1 && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                args.push_back(s);
            }
        }
        if (args.size() != 1) throw std::runtime_error("expected <surface> (vela surfaceToPatch -help)");
        const std::string surfName = args[0];
        const std::string surfPath =
            fs::path(surfName).is_absolute() ? surfName : (fs::path(caseDir) / surfName).string();

        const fs::path root(caseDir);
        const io::ControlDict control = io::readControlDict(caseDir);
        io::WriteOptions wo = control.writeOptions();
        wo.pointsMinPrecision = 0;
        io::TimeDir start{control.startTime, io::timeName(control.startTime, control)};
        {
            // OpenFOAM's Time: the startTime value itself (startFrom startTime).
            const StartTime s0 = startTimeOf(control, caseDir);
            start = io::TimeDir{s0.value, s0.name};
        }
        std::error_code ec;
        for (const io::TimeDir& td : io::listTimes(caseDir))
            if (fs::exists(root / td.name / "polyMesh" / "faces", ec) ||
                fs::exists(root / td.name / "polyMesh" / "faces.gz", ec))
                io::refuse(kTool, "a mesh in a time directory (" + td.name + "/polyMesh)");
        std::ostream& os = std::cout;
        os.precision(6);
        os << "Create time\n\nCreate polyMesh for time = " << start.name << "\n\n";
        const std::string pmDir = io::polyMeshDir(caseDir);
        io::MeshExtras extras;
        PolyMesh mesh = io::readPolyMesh(pmDir, &extras, false);
        for (const Patch& p : mesh.patches)
            if (isCoupledPatchType(p.type)) io::refuse(kTool, "coupled patch " + p.name + " (type " + p.type + ")");
        if (extras.patches.size() != mesh.patches.size()) {
            extras.patches.resize(mesh.patches.size());
            for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
                extras.patches[p].name = mesh.patches[p].name;
                extras.patches[p].type = mesh.patches[p].type;
            }
        }
        const std::vector<PPoint> pts = readMeshPointsDouble(pmDir);
        const label nInternal = mesh.nInternalFaces();
        const label nBoundary = mesh.nBoundaryFaces();

        os << "Reading surface from \"" << surfName << "\" ...\n";
        if (!setName.empty())
            os << "Repatching only the faces in faceSet " << setName << " according to nearest surface triangle ...\n";
        else
            os << "Patching all boundary faces according to nearest surface triangle ...\n";
        P3 bbMin{1e300, 1e300, 1e300}, bbMax{-1e300, -1e300, -1e300};
        for (const PPoint& p : pts)
            for (int d = 0; d < 3; ++d) {
                bbMin[d] = std::min(bbMin[d], p[d]);
                bbMax[d] = std::max(bbMax[d], p[d]);
            }
        const P3 searchSpan = mul(searchTol, sub(bbMax, bbMin));
        os << "All boundary faces further away than " << searchTol << " of mesh bounding box " << vecText(bbMin) << ' '
           << vecText(bbMax) << " will keep their patch label ...\n";
        os << "Before patching:\n    patch\tsize\n";
        for (const Patch& p : mesh.patches) os << "    " << p.name << '\t' << p.size << "\n";
        os << "\n";

        // boundaryMesh::readTriSurface: faces sorted by region.
        const TriSurfaceData surf = readTriSurface(surfPath, kTool);
        if (surf.faces.empty()) io::refuse(kTool, "an empty surface");
        std::vector<label> order(surf.faces.size());
        std::iota(order.begin(), order.end(), 0);
        std::stable_sort(order.begin(), order.end(), [&](label a, label b) {
            return surf.region[static_cast<std::size_t>(a)] < surf.region[static_cast<std::size_t>(b)];
        });
        std::vector<int> usedRegions;
        for (label t : order) {
            const int r = surf.region[static_cast<std::size_t>(t)];
            if (usedRegions.empty() || usedRegions.back() != r) usedRegions.push_back(r);
        }
        const std::vector<std::string> surfNames = patchNames(surf);
        std::vector<std::string> bNames(usedRegions.size());
        for (std::size_t i = 0; i < usedRegions.size(); ++i) {
            if (surfNames.size() == usedRegions.size())
                bNames[i] = surfNames[i];
            else
                bNames[i] = "patch" + std::to_string(i);
        }
        std::vector<int> regionToB(surfNames.size() + 1, -1);
        for (std::size_t i = 0; i < usedRegions.size(); ++i)
            regionToB[static_cast<std::size_t>(usedRegions[i])] = static_cast<int>(i);
        for (std::size_t i = 0; i < usedRegions.size(); ++i)
            os << "Surface region " << usedRegions[i] << " becomes boundary patch " << i << " with name " << bNames[i]
               << "\n";

        // addPatch: reuse a patch of that name, else append one of type patch.
        std::vector<label> patchMap(bNames.size());
        const std::size_t nOld = mesh.patches.size();
        std::vector<Patch> patches = mesh.patches;
        for (std::size_t i = 0; i < bNames.size(); ++i) {
            label id = -1;
            for (std::size_t p = 0; p < patches.size(); ++p)
                if (patches[p].name == bNames[i]) id = static_cast<label>(p);
            if (id == -1) {
                id = static_cast<label>(patches.size());
                Patch np;
                np.name = bNames[i];
                np.type = "patch";
                patches.push_back(np);
                io::PatchInfo info;
                info.name = bNames[i];
                info.type = "patch";
                extras.patches.push_back(info);
                os << "Created patch " << bNames[i] << " at " << id << "\n";
            } else {
                os << "Reusing patch " << bNames[i] << " at " << id << "\n";
            }
            patchMap[i] = id;
        }

        // getNearest
        std::vector<P3> sp(surf.points.begin(), surf.points.end());
        std::vector<P3> ns(surf.faces.size());
        std::vector<label> leftIds, rightIds;
        for (label t : order) {
            const auto& tri = surf.faces[static_cast<std::size_t>(t)];
            const std::vector<label> f{tri[0], tri[1], tri[2]};
            ns[static_cast<std::size_t>(t)] = faceUnitNormal(f, surf.points);
            const P3& n = ns[static_cast<std::size_t>(t)];
            const double sign = n[0] * 3 + n[1] * 2 + n[2] * 1;
            if (sign > -1e-5) rightIds.push_back(t);
            if (sign < 1e-5) leftIds.push_back(t);
        }
        // Both octrees over the bounding box of the surface points, widened
        // asymmetrically by 1e-6 of its average dimension (maxLevel 10).
        std::vector<Vec3> tp(sp.size());
        for (std::size_t k = 0; k < sp.size(); ++k) tp[k] = Vec3{sp[k][0], sp[k][1], sp[k][2]};
        octree::Box overall{Vec3{1e300, 1e300, 1e300}, Vec3{-1e300, -1e300, -1e300}};
        {
            std::vector<char> used(tp.size(), 0);
            for (const auto& t : surf.faces)
                for (int v : t) used[static_cast<std::size_t>(v)] = 1;
            for (std::size_t k = 0; k < tp.size(); ++k) {
                if (!used[k]) continue;
                overall.min = Vec3{std::min(overall.min.x, tp[k].x), std::min(overall.min.y, tp[k].y),
                                   std::min(overall.min.z, tp[k].z)};
                overall.max = Vec3{std::max(overall.max.x, tp[k].x), std::max(overall.max.y, tp[k].y),
                                   std::max(overall.max.z, tp[k].z)};
            }
            const Vec3 span = overall.max - overall.min;
            const double tol = 1e-6 * ((span.x + span.y + span.z) / 3);
            overall.min = Vec3{overall.min.x - tol, overall.min.y - tol, overall.min.z - tol};
            overall.max = Vec3{overall.max.x + 2 * tol, overall.max.y + 2 * tol, overall.max.z + 2 * tol};
        }
        auto triOf = [&](label t) -> const std::array<int, 3>& { return surf.faces[static_cast<std::size_t>(t)]; };
        auto buildTree = [&](octree::Tree& tree, const std::vector<label>& ids) {
            tree.build(
                overall, static_cast<label>(ids.size()),
                [&](label k, const octree::Box& b) {
                    const auto& f = triOf(ids[static_cast<std::size_t>(k)]);
                    return trigeom::triOverlapsBox(tp[static_cast<std::size_t>(f[0])],
                                                   tp[static_cast<std::size_t>(f[1])],
                                                   tp[static_cast<std::size_t>(f[2])], b);
                },
                10, 10, 3.0);
        };
        octree::Tree leftTree, rightTree;
        buildTree(leftTree, leftIds);
        buildTree(rightTree, rightIds);
        const double searchDimSqr = dot(searchSpan, searchSpan);
        std::vector<label> nearest(static_cast<std::size_t>(nBoundary), -1);
        auto patchOfTri = [&](label t) {
            return patchMap[static_cast<std::size_t>(
                regionToB[static_cast<std::size_t>(surf.region[static_cast<std::size_t>(t)])])];
        };
        for (label b = 0; b < nBoundary; ++b) {
            const label fi = nInternal + b;
            const label* v = mesh.face(fi);
            const std::vector<label> f(v, v + mesh.faceSize(fi));
            PPoint ctrA, areaA;
            meshFaceCentreArea(f, pts, ctrA, areaA);
            const P3 ctr = ctrA;
            const Vec3 ctrV{ctr[0], ctr[1], ctr[2]};
            const double area = mag(areaA);
            P3 nn = areaA;
            for (double& c : nn) c /= area;
            double typDim = -1e15;
            for (label q : f) typDim = std::max(typDim, mag(sub(pts[static_cast<std::size_t>(q)], ctr)));
            // indexedOctree::findNearest within searchDimSqr; the distance as
            // OpenFOAM stores it (a label).
            auto pick = [&](const octree::Tree& tree, const std::vector<label>& ids, label& id, long long& dist,
                            double& sign) {
                id = -1;
                if (tree.empty()) return false;
                Vec3 bestP{};
                const label k =
                    tree.findNearest(ctrV, searchDimSqr,
                                     [&](const std::vector<label>& shapes, const Vec3& smp, double& best, label& bi) {
                                         for (label s2 : shapes) {
                                             const auto& t = triOf(ids[static_cast<std::size_t>(s2)]);
                                             const Vec3 np = trigeom::triNearest(
                                                 tp[static_cast<std::size_t>(t[0])], tp[static_cast<std::size_t>(t[1])],
                                                 tp[static_cast<std::size_t>(t[2])], smp);
                                             const Vec3 d = np - smp;
                                             const double dd = std::sqrt(d.x * d.x + d.y * d.y + d.z * d.z);
                                             if (dd * dd < best) {
                                                 best = dd * dd;
                                                 bi = s2;
                                                 bestP = np;
                                             }
                                         }
                                     });
                if (k < 0) return false;
                id = ids[static_cast<std::size_t>(k)];
                const Vec3 d = bestP - ctrV;
                dist = static_cast<long long>(std::sqrt(d.x * d.x + d.y * d.y + d.z * d.z));
                sign = dot(nn, ns[static_cast<std::size_t>(id)]);
                return true;
            };
            label rId = -1, lId = -1;
            long long ri = 0, li = 0;
            double rSign = 0, lSign = 0;
            const bool rHit = pick(rightTree, rightIds, rId, ri, rSign);
            const bool lHit = pick(leftTree, leftIds, lId, li, lSign);
            label chosen = -1;
            if (rHit && lHit) {
                if ((rSign > 0 && lSign > 0) || (rSign < 0 && lSign < 0)) {
                    chosen = ri < li ? rId : lId;
                } else {
                    const double td = typDim * 1e-2;
                    if (static_cast<double>(ri) < td && static_cast<double>(li) < td)
                        chosen = rSign > 0 ? rId : lId;
                    else
                        chosen = ri < li ? rId : lId;
                }
            } else if (rHit) {
                chosen = rId;
            } else if (lHit) {
                chosen = lId;
            }
            nearest[static_cast<std::size_t>(b)] = chosen;
        }

        // unmatchedFaces
        {
            std::vector<label> unmatched;
            for (label b = 0; b < nBoundary; ++b)
                if (nearest[static_cast<std::size_t>(b)] == -1) unmatched.push_back(nInternal + b);
            os << "Writing all " << unmatched.size() << " unmatched faces to faceSet unmatchedFaces\n";
            const fs::path setsDir = fs::path(pmDir) / "sets";
            fs::create_directories(setsDir, ec);
            io::WriteOptions so = wo;
            so.binary = false;
            std::string text = io::fileHeader("faceSet", "constant/polyMesh/sets", "unmatchedFaces", wo);
            io::appendLabelList(text, unmatched.data(), unmatched.size(), so);
            text += io::fileFooter();
            io::writeFileContents((setsDir / "unmatchedFaces").string(), text, wo.compress);
        }

        std::vector<label> newPatch(static_cast<std::size_t>(nBoundary));
        for (std::size_t p = 0; p < nOld; ++p)
            for (label k = 0; k < mesh.patches[p].size; ++k)
                newPatch[static_cast<std::size_t>(mesh.patches[p].start + k - nInternal)] = static_cast<label>(p);
        std::vector<label> candidates;
        if (!setName.empty()) {
            const std::string setPath = (fs::path(pmDir) / "sets" / setName).string();
            const std::vector<label> labels = io::readSetLabels(setPath);
            os << "Read " << labels.size() << " faces to repatch ...\n";
            for (label f : labels) {
                if (f < nInternal || f >= mesh.nFaces())
                    io::refuse(kTool, "faceSet " + setName + " with a face that is not a boundary face");
                candidates.push_back(f - nInternal);
            }
        } else {
            for (label b = 0; b < nBoundary; ++b) candidates.push_back(b);
        }
        long nChanged = 0;
        std::vector<char> done(static_cast<std::size_t>(nBoundary), 0);
        const std::vector<label> oldPatch = newPatch;
        for (label b : candidates) {
            const label t = nearest[static_cast<std::size_t>(b)];
            if (t == -1 || done[static_cast<std::size_t>(b)]) continue;
            done[static_cast<std::size_t>(b)] = 1;
            const label pid = patchOfTri(t);
            if (pid != oldPatch[static_cast<std::size_t>(b)]) {
                newPatch[static_cast<std::size_t>(b)] = pid;
                ++nChanged;
            }
        }
        os << "Changed " << nChanged << " boundary faces.\n\n";
        if (nChanged > 0) {
            std::vector<std::vector<label> > faces(patches.size());
            for (label b = 0; b < nBoundary; ++b)
                faces[static_cast<std::size_t>(newPatch[static_cast<std::size_t>(b)])].push_back(b + nInternal);
            PolyMesh out;
            out.points = mesh.points;
            out.nCells = mesh.nCells;
            std::vector<label> newIndex(static_cast<std::size_t>(mesh.nFaces()), -1);
            std::vector<label> oldOf;
            for (label f = 0; f < nInternal; ++f) oldOf.push_back(f);
            for (std::size_t p = 0; p < patches.size(); ++p) {
                patches[p].start = static_cast<label>(oldOf.size());
                patches[p].size = static_cast<label>(faces[p].size());
                for (label f : faces[p]) oldOf.push_back(f);
            }
            out.faceOffsets.push_back(0);
            for (std::size_t nf = 0; nf < oldOf.size(); ++nf) {
                const label f = oldOf[nf];
                newIndex[static_cast<std::size_t>(f)] = static_cast<label>(nf);
                const label* fv = mesh.face(f);
                out.faceVertices.insert(out.faceVertices.end(), fv, fv + mesh.faceSize(f));
                out.faceOffsets.push_back(static_cast<label>(out.faceVertices.size()));
                out.owner.push_back(mesh.owner[static_cast<std::size_t>(f)]);
                if (f < nInternal) out.neighbour.push_back(mesh.neighbour[static_cast<std::size_t>(f)]);
            }
            out.patches = patches;
            for (io::Zone& z : extras.faceZones)
                for (label& f : z.labels) f = newIndex[static_cast<std::size_t>(f)];
            os << "After patching:\n    patch\tsize\n";
            for (const Patch& p : patches) os << "    " << p.name << '\t' << p.size << "\n";
            os << "\n";
            const double tNew = start.value + control.deltaT;
            const std::string timeName = io::timeName(tNew, control);
            os << "Writing modified mesh to time " << tNew << "\n";
            const fs::path outDir = root / timeName / "polyMesh";
            const std::string location = timeName + "/polyMesh";
            io::writePolyMesh(out, outDir.string(), wo, &extras, location);
            if (extras.cellZones.empty())
                io::writeZones({}, (outDir / "cellZones").string(), "regIOobject", "cellLabels", wo, location);
            if (extras.faceZones.empty())
                io::writeZones({}, (outDir / "faceZones").string(), "regIOobject", "faceLabels", wo, location);
            if (extras.pointZones.empty())
                io::writeZones({}, (outDir / "pointZones").string(), "regIOobject", "pointLabels", wo, location);
        }
        os << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela surfaceToPatch):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

#endif  // VELA_SINGLE_PRECISION

}  // namespace vela::utilities
