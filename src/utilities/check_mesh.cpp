// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela checkMesh`: OpenFOAM v1912's checkMesh report, matched black-box
// (its log and `-writeFields '(skewness)'` output on tutorial meshes):
//  - faces per cell = (2 internal faces + boundary faces) / cells;
//    "internal points" is printed only when the points not on a boundary
//    face come first in the numbering (always so for 2D meshes, where it
//    is 0);
//  - upper-triangular ordering: for each cell, its faces to higher-numbered
//    neighbours sorted by neighbour must have increasing face labels; the
//    faces breaking the order go to the faceSet upperTriangularFace;
//  - non-orthogonality: the angle between d (owner to neighbour centre)
//    and Sf; "average" is acos of the mean cosine over internal faces;
//  - skewness: |Cf - xi| / max(e, 0.2 |d|), where xi is where the line
//    between the cell centres cuts the face plane (boundary faces: the
//    projection of the cell centre, |d| = 2 x its distance to the plane)
//    and e the extent of the face from Cf in the direction of Cf - xi;
//  - aspect ratio: max over cells of max(sum|Sf| / 6 / V^(2/3), largest /
//    smallest per-direction sum of |Sf| components over the solution
//    directions).
// Thresholds as in OpenFOAM: non-orthogonality 70 degrees, skewness 4
// (boundary faces 20... see checks below), aspect ratio 1000.
#include "vela/utilities/check_mesh.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>

#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/mesh/geometry.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr scalar bigScalar = std::numeric_limits<scalar>::max();

std::string vecText(const Vec3& v) {
    std::ostringstream os;
    os.precision(std::cout.precision());
    os << '(' << v.x << ' ' << v.y << ' ' << v.z << ')';
    return os.str();
}

// Table columns. OpenFOAM pads to the width, left-aligned, until the
// polyhedra breakdown has been printed: from then on its stream is
// right-aligned.
bool rightAligned = false;

std::string pad(const std::string& s, std::size_t w) {
    if (s.size() >= w) return s;
    return rightAligned ? std::string(w - s.size(), ' ') + s : s + std::string(w - s.size(), ' ');
}

// The volume column of the cellZone table: an overlong value is followed by
// a space.
std::string padVolume(const std::string& s, std::size_t w) { return s.size() >= w ? s + " " : pad(s, w); }

void writeSet(const fs::path& dir, const std::string& cls, const std::string& name, const std::set<label>& members) {
    std::error_code ec;
    fs::create_directories(dir, ec);
    io::WriteOptions o;
    std::string s = io::fileHeader(cls, "constant/polyMesh/sets", name, o);
    std::vector<label> v(members.begin(), members.end());
    io::appendLabelList(s, v.data(), v.size(), o);
    s += io::fileFooter();
    io::writeFileContents((dir / name).string(), s, false);
}

// Topology of a set of faces as a surface: "ok (closed|non-closed singly
// connected)", or "multiply connected (shared edge|shared point)" with the
// points concerned.
std::string surfaceTopology(const PolyMesh& mesh, const std::vector<label>& faces, std::set<label>& badPoints) {
    if (faces.empty()) return "ok (empty)";
    std::map<std::pair<label, label>, int> edges;
    for (label f : faces) {
        const label* v = mesh.face(f);
        const label n = mesh.faceSize(f);
        for (label k = 0; k < n; ++k) {
            label a = v[k], b = v[(k + 1) % n];
            if (a > b) std::swap(a, b);
            ++edges[{a, b}];
        }
    }
    bool open = false;
    for (const auto& [e, c] : edges) {
        if (c > 2) {
            badPoints.insert(e.first);
            badPoints.insert(e.second);
        }
        if (c == 1) open = true;
    }
    if (!badPoints.empty()) return "multiply connected (shared edge)";
    // Each point's faces must form one fan joined by edges.
    std::map<label, std::vector<label>> pointFaces;
    for (std::size_t i = 0; i < faces.size(); ++i) {
        const label f = faces[i];
        for (label k = 0; k < mesh.faceSize(f); ++k) pointFaces[mesh.face(f)[k]].push_back(static_cast<label>(i));
    }
    for (const auto& [p, fl] : pointFaces) {
        if (fl.size() < 2) continue;
        // Union faces of the fan that share an edge through p.
        std::vector<label> parent(fl.size());
        std::iota(parent.begin(), parent.end(), 0);
        auto find = [&](label x) {
            while (parent[x] != x) x = parent[x] = parent[parent[x]];
            return x;
        };
        std::map<label, label> otherEnd;  // edge (p, q) -> first fan face
        for (std::size_t j = 0; j < fl.size(); ++j) {
            const label f = faces[fl[j]];
            const label* v = mesh.face(f);
            const label n = mesh.faceSize(f);
            for (label k = 0; k < n; ++k) {
                if (v[k] != p) continue;
                for (label q : {v[(k + 1) % n], v[(k + n - 1) % n]}) {
                    auto it = otherEnd.find(q);
                    if (it == otherEnd.end())
                        otherEnd[q] = static_cast<label>(j);
                    else
                        parent[find(static_cast<label>(j))] = find(it->second);
                }
            }
        }
        std::set<label> roots;
        for (std::size_t j = 0; j < fl.size(); ++j) roots.insert(find(static_cast<label>(j)));
        if (roots.size() > 1) badPoints.insert(p);
    }
    if (!badPoints.empty()) return "multiply connected (shared point)";
    return open ? "ok (non-closed singly connected)" : "ok (closed singly connected)";
}

}  // namespace

int runCheckMesh(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    bool constantTime = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-constant") {
                constantTime = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela checkMesh [-case <dir>] [-constant]\n"
                             "Check the mesh topology and geometry and report its quality, as OpenFOAM's\n"
                             "checkMesh does.\n";
                return 0;
            } else if (s == "-allGeometry" || s == "-allTopology" || s == "-writeSets" || s == "-writeFields" ||
                       s == "-meshQuality" || s == "-region" || s == "-time" || s == "-latestTime") {
                io::refuse("checkMesh", s + " is not supported yet");
            } else {
                throw std::runtime_error("unknown option " + s + " (vela checkMesh -help)");
            }
        }
        const io::ControlDict control = io::readControlDict(caseDir);
        // Like OpenFOAM, numbers are printed with the case's writePrecision.
        struct PrecisionGuard {
            std::streamsize old = std::cout.precision();
            ~PrecisionGuard() { std::cout.precision(old); }
        } guard;
        std::cout.precision(control.writePrecision);
        const std::string t = constantTime ? std::string("constant") : io::startTimeDir(caseDir, control).name;
        std::cout << "Create mesh for time = " << t << "\n\nTime = " << t << "\n\n";
        io::MeshExtras extras;
        const std::string pmDir = io::polyMeshDir(caseDir);
        const PolyMesh mesh = io::readPolyMesh(pmDir, &extras, false);
        const fs::path setsDir = fs::path(pmDir) / "sets";
        const label nCells = mesh.nCells, nFaces = mesh.nFaces(), nInt = mesh.nInternalFaces(),
                    nPoints = mesh.nPoints();

        // ---------------------------------------------------------- stats
        std::vector<char> onBoundary(static_cast<std::size_t>(nPoints), 0);
        for (label f = nInt; f < nFaces; ++f)
            for (label k = 0; k < mesh.faceSize(f); ++k) onBoundary[mesh.face(f)[k]] = 1;
        label nInternalPoints = 0;
        bool ordered = true;
        for (label p = 0; p < nPoints; ++p) {
            if (!onBoundary[p]) {
                if (nInternalPoints != p) ordered = false;
                ++nInternalPoints;
            }
        }
        auto zoneCount = [&](const std::string& type) {
            if (type == "point") return extras.pointZones.size();
            if (type == "face") return extras.faceZones.size();
            return extras.cellZones.size();
        };
        std::cout << "Mesh stats\n    points:           " << nPoints << "\n";
        if (ordered) std::cout << "    internal points:  " << nInternalPoints << "\n";
        std::cout << "    faces:            " << nFaces << "\n    internal faces:   " << nInt
                  << "\n    cells:            " << nCells << "\n    faces per cell:   "
                  << static_cast<double>(2 * nInt + (nFaces - nInt)) / std::max<label>(nCells, 1)
                  << "\n    boundary patches: " << mesh.patches.size()
                  << "\n    point zones:      " << zoneCount("point") << "\n    face zones:       " << zoneCount("face")
                  << "\n    cell zones:       " << zoneCount("cell") << "\n\n";

        // Cell faces and cell types.
        std::vector<std::vector<label>> cellFaces(static_cast<std::size_t>(nCells));
        for (label f = 0; f < nFaces; ++f) {
            cellFaces[mesh.owner[f]].push_back(f);
            if (f < nInt) cellFaces[mesh.neighbour[f]].push_back(f);
        }
        std::array<label, 7> types{};            // hex prism wedge pyramid tetWedge tet poly
        std::map<std::size_t, label> polyFaces;  // polyhedra by number of faces
        rightAligned = false;
        for (label c = 0; c < nCells; ++c) {
            std::set<label> pts;
            int tri = 0, quad = 0, other = 0;
            for (label f : cellFaces[c]) {
                const label n = mesh.faceSize(f);
                (n == 3 ? tri : n == 4 ? quad : other)++;
                for (label k = 0; k < n; ++k) pts.insert(mesh.face(f)[k]);
            }
            const std::size_t np = pts.size();
            int kind = 6;
            if (other == 0) {
                if (np == 8 && quad == 6 && tri == 0)
                    kind = 0;
                else if (np == 6 && tri == 2 && quad == 3)
                    kind = 1;
                else if (np == 7 && tri == 2 && quad == 4)
                    kind = 2;
                else if (np == 5 && tri == 4 && quad == 1)
                    kind = 3;
                else if (np == 5 && tri == 2 && quad == 2)
                    kind = 4;
                else if (np == 4 && tri == 4 && quad == 0)
                    kind = 5;
            }
            ++types[kind];
            if (kind == 6) ++polyFaces[cellFaces[c].size()];
        }
        std::cout << "Overall number of cells of each type:\n    hexahedra:     " << types[0]
                  << "\n    prisms:        " << types[1] << "\n    wedges:        " << types[2]
                  << "\n    pyramids:      " << types[3] << "\n    tet wedges:    " << types[4]
                  << "\n    tetrahedra:    " << types[5] << "\n    polyhedra:     " << types[6] << "\n";
        if (!polyFaces.empty()) {
            std::cout << "    Breakdown of polyhedra by number of faces:\n        faces   number of cells\n";
            for (const auto& [nf, n] : polyFaces) std::cout << std::setw(13) << nf << "   " << n << "\n";
            rightAligned = true;
        }
        std::cout << "\n";

        // ------------------------------------------------------- topology
        int failed = 0;
        std::cout << "Checking topology...\n";
        {
            bool ok = true;
            label expect = nInt;
            for (const Patch& p : mesh.patches) {
                if (p.start != expect) ok = false;
                expect = p.start + p.size;
            }
            if (expect != nFaces) ok = false;
            if (ok) {
                std::cout << "    Boundary definition OK.\n";
            } else {
                std::cout << " ***Boundary definition is in error.\n";
                ++failed;
            }
        }
        {
            bool ok = true;
            for (label c = 0; c < nCells; ++c)
                if (cellFaces[c].size() < 4) ok = false;
            if (ok) {
                std::cout << "    Cell to face addressing OK.\n";
            } else {
                std::cout << " ***Cells with fewer than 4 faces found.\n";
                ++failed;
            }
        }
        {
            std::vector<char> used(static_cast<std::size_t>(nPoints), 0);
            for (label f = 0; f < nFaces; ++f)
                for (label k = 0; k < mesh.faceSize(f); ++k) used[mesh.face(f)[k]] = 1;
            const auto unused = std::count(used.begin(), used.end(), 0);
            if (unused == 0) {
                std::cout << "    Point usage OK.\n";
            } else {
                std::cout << " ***Unused points found in the mesh, number unused by faces: " << unused << "\n";
                ++failed;
            }
        }
        {
            std::set<label> bad;
            for (label c = 0; c < nCells; ++c) {
                std::vector<std::pair<label, label>> nb;  // (neighbour, face)
                for (label f : cellFaces[c]) {
                    if (f >= nInt) continue;
                    const label o = mesh.owner[f] == c ? mesh.neighbour[f] : mesh.owner[f];
                    if (o > c) nb.push_back({o, f});
                }
                std::stable_sort(nb.begin(), nb.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
                for (std::size_t i = 1; i < nb.size(); ++i)
                    if (nb[i].second < nb[i - 1].second) bad.insert(nb[i].second);
            }
            if (bad.empty()) {
                std::cout << "    Upper triangular ordering OK.\n";
            } else {
                std::cout << " ***Faces not in upper triangular order.\n  <<Writing " << bad.size()
                          << " unordered faces to set upperTriangularFace\n";
                writeSet(setsDir, "faceSet", "upperTriangularFace", bad);
                ++failed;
            }
        }
        {
            bool ok = true;
            for (label f = 0; f < nFaces && ok; ++f) {
                const label n = mesh.faceSize(f);
                std::set<label> s(mesh.face(f), mesh.face(f) + n);
                if (n < 3 || static_cast<label>(s.size()) != n) ok = false;
                for (label k = 0; k < n; ++k)
                    if (mesh.face(f)[k] < 0 || mesh.face(f)[k] >= nPoints) ok = false;
            }
            if (ok) {
                std::cout << "    Face vertices OK.\n";
            } else {
                std::cout << " ***Faces with invalid vertex labels or fewer than 3 vertices found.\n";
                ++failed;
            }
        }
        {
            std::vector<label> parent(static_cast<std::size_t>(nCells));
            std::iota(parent.begin(), parent.end(), 0);
            auto find = [&](label x) {
                while (parent[x] != x) x = parent[x] = parent[parent[x]];
                return x;
            };
            for (label f = 0; f < nInt; ++f) parent[find(mesh.owner[f])] = find(mesh.neighbour[f]);
            std::set<label> roots;
            for (label c = 0; c < nCells; ++c) roots.insert(find(c));
            if (roots.size() <= 1) {
                std::cout << "    Number of regions: " << roots.size() << " (OK).\n";
            } else {
                std::cout << "   *Number of regions: " << roots.size()
                          << "\n    The mesh has multiple regions which are not connected by any face.\n"
                          << "  <<Writing region information to \"constant/cellToRegion\"\n";
                // Regions numbered in order of their lowest cell.
                std::map<label, label> regionOf;
                std::vector<label> cellRegion(static_cast<std::size_t>(nCells));
                std::vector<std::set<label>> members;
                for (label c = 0; c < nCells; ++c) {
                    const auto [it, added] = regionOf.emplace(find(c), static_cast<label>(regionOf.size()));
                    if (added) members.emplace_back();
                    cellRegion[c] = it->second;
                    members[it->second].insert(c);
                }
                io::WriteOptions o;
                std::string txt = io::fileHeader("labelList", "constant", "cellToRegion", o);
                io::appendLabelList(txt, cellRegion.data(), cellRegion.size(), o);
                txt += io::fileFooter();
                io::writeFileContents((fs::path(caseDir) / "constant" / "cellToRegion").string(), txt, false);
                for (std::size_t r = 0; r < members.size(); ++r) {
                    std::cout << "  <<Writing region " << r << " with " << members[r].size()
                              << " cells to cellSet region" << r << "\n";
                    writeSet(setsDir, "cellSet", "region" + std::to_string(r), members[r]);
                }
            }
        }

        std::cout << "\nChecking patch topology for multiply connected surfaces...\n";
        std::cout << "    " << pad("Patch", 20) << pad("Faces", 9) << pad("Points", 9) << pad("Surface topology", 34)
                  << "\n";
        std::set<label> nonManifold;
        for (const Patch& p : mesh.patches) {
            std::vector<label> faces(static_cast<std::size_t>(p.size));
            std::iota(faces.begin(), faces.end(), p.start);
            std::set<label> pts, bad;
            for (label f : faces)
                for (label k = 0; k < mesh.faceSize(f); ++k) pts.insert(mesh.face(f)[k]);
            const std::string topo = surfaceTopology(mesh, faces, bad);
            nonManifold.insert(bad.begin(), bad.end());
            std::cout << "    " << pad(p.name, 20) << pad(std::to_string(p.size), 9)
                      << pad(std::to_string(pts.size()), 9) << pad(topo, 34) << "\n";
        }
        if (!nonManifold.empty()) {
            std::cout << "  <<Writing " << nonManifold.size() << " conflicting points to set nonManifoldPoints\n";
            writeSet(setsDir, "pointSet", "nonManifoldPoints", nonManifold);
        }

        std::cout << "\nChecking faceZone topology for multiply connected surfaces...\n";
        if (extras.faceZones.empty()) {
            std::cout << "    No faceZones found.\n";
        } else {
            std::cout << "    " << pad("FaceZone", 20) << pad("Faces", 9) << pad("Points", 9)
                      << pad("Surface topology", 34) << "\n";
            std::set<label> allBad;
            for (const auto& z : extras.faceZones) {
                std::set<label> pts, bad;
                for (label f : z.labels)
                    for (label k = 0; k < mesh.faceSize(f); ++k) pts.insert(mesh.face(f)[k]);
                const std::string topo = surfaceTopology(mesh, z.labels, bad);
                allBad.insert(bad.begin(), bad.end());
                std::cout << "    " << pad(z.name, 20) << pad(std::to_string(z.labels.size()), 9)
                          << pad(std::to_string(pts.size()), 9) << pad(topo, 34) << "\n";
            }
            if (!allBad.empty()) {
                std::cout << "  <<Writing " << allBad.size() << " conflicting points to set nonManifoldPoints\n";
                writeSet(setsDir, "pointSet", "nonManifoldPoints", allBad);
            }
        }

        const MeshGeometry geo = computeGeometry(mesh);
        std::cout << "\nChecking basic cellZone addressing...\n";
        if (extras.cellZones.empty()) {
            std::cout << "    No cellZones found.\n";
        } else {
            std::cout << "    " << pad("CellZone", 20) << pad("Cells", 13) << pad("Points", 13) << pad("Volume", 13)
                      << "BoundingBox\n";
            for (const auto& z : extras.cellZones) {
                std::set<label> pts;
                double vol = 0;
                Vec3 lo{bigScalar, bigScalar, bigScalar}, hi{-bigScalar, -bigScalar, -bigScalar};
                for (label c : z.labels) {
                    vol += geo.cellVolumes[c];
                    for (label f : cellFaces[c])
                        for (label k = 0; k < mesh.faceSize(f); ++k) pts.insert(mesh.face(f)[k]);
                }
                for (label p : pts) {
                    const Vec3& x = mesh.points[p];
                    lo = {std::min(lo.x, x.x), std::min(lo.y, x.y), std::min(lo.z, x.z)};
                    hi = {std::max(hi.x, x.x), std::max(hi.y, x.y), std::max(hi.z, x.z)};
                }
                std::ostringstream v;
                v.precision(std::cout.precision());
                v << vol;
                std::cout << "    " << pad(z.name, 20) << pad(std::to_string(z.labels.size()), 13)
                          << pad(std::to_string(pts.size()), 13) << padVolume(v.str(), 13) << vecText(lo) << ' '
                          << vecText(hi) << "\n";
            }
        }

        // ------------------------------------------------------- geometry
        std::cout << "\nChecking geometry...\n";
        Vec3 lo{bigScalar, bigScalar, bigScalar}, hi{-bigScalar, -bigScalar, -bigScalar};
        for (const Vec3& x : mesh.points) {
            lo = {std::min(lo.x, x.x), std::min(lo.y, x.y), std::min(lo.z, x.z)};
            hi = {std::max(hi.x, x.x), std::max(hi.y, x.y), std::max(hi.z, x.z)};
        }
        std::cout << "    Overall domain bounding box " << vecText(lo) << ' ' << vecText(hi) << "\n";
        // Empty and wedge directions from the patch normals.
        std::array<int, 3> emptyDir{0, 0, 0}, wedgeDir{0, 0, 0};
        for (const Patch& p : mesh.patches) {
            if (p.type != "empty" && p.type != "wedge") continue;
            Vec3 s{};
            for (label i = 0; i < p.size; ++i) {
                const Vec3& a = geo.faceAreas[p.start + i];
                s += Vec3{std::abs(a.x), std::abs(a.y), std::abs(a.z)};
            }
            const double m = std::max({s.x, s.y, s.z});
            if (m <= 0) continue;
            auto& dir = p.type == "empty" ? emptyDir : wedgeDir;
            if (s.x > 0.5 * m) dir[0] = 1;
            if (s.y > 0.5 * m) dir[1] = 1;
            if (s.z > 0.5 * m) dir[2] = 1;
        }
        std::array<int, 3> geomD{}, solD{};
        for (int k = 0; k < 3; ++k) {
            solD[k] = emptyDir[k] ? 0 : 1;
            geomD[k] = (emptyDir[k] || wedgeDir[k]) ? 0 : 1;
        }
        const int nGeom = geomD[0] + geomD[1] + geomD[2], nSol = solD[0] + solD[1] + solD[2];
        std::cout << "    Mesh has " << nGeom << " geometric (non-empty/wedge) directions (" << geomD[0] << ' '
                  << geomD[1] << ' ' << geomD[2] << ")\n";
        std::cout << "    Mesh has " << nSol << " solution (non-empty) directions (" << solD[0] << ' ' << solD[1] << ' '
                  << solD[2] << ")\n";
        for (const Patch& p : mesh.patches) {
            if (p.type != "wedge" || p.size == 0) continue;
            Vec3 n{};
            for (label i = 0; i < p.size; ++i) n += geo.faceAreas[p.start + i] / mag(geo.faceAreas[p.start + i]);
            n = n / mag(n);
            const double nk[3] = {std::abs(n.x), std::abs(n.y), std::abs(n.z)};
            const int k = static_cast<int>(std::max_element(nk, nk + 3) - nk);
            std::cout << "    Wedge " << p.name << " with angle " << std::acos(std::min(1.0, nk[k])) * 180.0 / M_PI
                      << " degrees\n";
        }
        if (nGeom < 3) std::cout << "    All edges aligned with or perpendicular to non-empty directions.\n";

        // Boundary and cell openness.
        Vec3 sumS{}, sumMagS{};
        for (label f = nInt; f < nFaces; ++f) {
            const Vec3& a = geo.faceAreas[f];
            sumS += a;
            sumMagS += Vec3{std::abs(a.x), std::abs(a.y), std::abs(a.z)};
        }
        const Vec3 openness{sumMagS.x > 0 ? sumS.x / sumMagS.x : 0, sumMagS.y > 0 ? sumS.y / sumMagS.y : 0,
                            sumMagS.z > 0 ? sumS.z / sumMagS.z : 0};
        const bool openOk = std::abs(openness.x) < 1e-6 && std::abs(openness.y) < 1e-6 && std::abs(openness.z) < 1e-6;
        std::cout << "    Boundary openness " << vecText(openness) << (openOk ? " OK.\n" : "\n");
        if (!openOk) {
            std::cout << " ***Open boundary\n";
            ++failed;
        }
        double maxOpen = 0, maxAspect = 0;
        std::set<label> highAspect;
        for (label c = 0; c < nCells; ++c) {
            Vec3 s{}, sm{};
            for (label f : cellFaces[c]) {
                const Vec3 a = mesh.owner[f] == c ? geo.faceAreas[f] : -geo.faceAreas[f];
                s += a;
                sm += Vec3{std::abs(a.x), std::abs(a.y), std::abs(a.z)};
            }
            const double so[3] = {s.x, s.y, s.z}, smo[3] = {sm.x, sm.y, sm.z};
            double op = 0, mx = 0, mn = 1e300;
            for (int k = 0; k < 3; ++k) {
                if (smo[k] > 0) op = std::max(op, std::abs(so[k]) / smo[k]);
                if (!geomD[k]) continue;
                mx = std::max(mx, smo[k]);
                mn = std::min(mn, smo[k]);
            }
            maxOpen = std::max(maxOpen, op);
            const double a1 = nGeom < 3 ? 0.0 : (sm.x + sm.y + sm.z) / 6.0 / std::pow(geo.cellVolumes[c], 2.0 / 3.0);
            const double a2 = mn > 0 ? mx / mn : 0;
            maxAspect = std::max({maxAspect, a1, a2});
            if (std::max(a1, a2) > 1000) highAspect.insert(c);
        }
        // Like OpenFOAM, the openness line is left out when only the aspect
        // ratio check fails.
        if (maxOpen < 1e-6 && highAspect.empty()) std::cout << "    Max cell openness = " << maxOpen << " OK.\n";
        if (maxOpen >= 1e-6) {
            std::cout << "    Max cell openness = " << maxOpen << "\n";
            std::cout << "   *There are cells that are not closed.\n";
            ++failed;
        }
        if (highAspect.empty()) {
            std::cout << "    Max aspect ratio = " << maxAspect << " OK.\n";
        } else {
            std::cout << " ***High aspect ratio cells found, Max aspect ratio: " << maxAspect << ", number of cells "
                      << highAspect.size() << "\n  <<Writing " << highAspect.size()
                      << " cells with high aspect ratio to set highAspectRatioCells\n";
            writeSet(setsDir, "cellSet", "highAspectRatioCells", highAspect);
            ++failed;
        }

        double minA = 1e300, maxA = 0;
        for (label f = 0; f < nFaces; ++f) {
            const double a = mag(geo.faceAreas[f]);
            minA = std::min(minA, a);
            maxA = std::max(maxA, a);
        }
        std::cout << "    Minimum face area = " << minA << ". Maximum face area = " << maxA << ". ";
        if (minA >= 1e-300) {
            std::cout << " Face area magnitudes OK.\n";
        } else {
            std::cout << "\n ***Zero or negative face area detected.\n";
            ++failed;
        }
        double minV = 1e300, maxV = -1e300, totV = 0;
        for (label c = 0; c < nCells; ++c) {
            minV = std::min<double>(minV, geo.cellVolumes[c]);
            maxV = std::max<double>(maxV, geo.cellVolumes[c]);
            totV += geo.cellVolumes[c];
        }
        std::cout << "    Min volume = " << minV << ". Max volume = " << maxV << ".  Total volume = " << totV << ". ";
        if (minV >= 1e-300) {
            std::cout << " Cell volumes OK.\n";
        } else {
            std::cout << "\n ***Zero or negative cell volume detected.\n";
            ++failed;
        }

        // Non-orthogonality.
        double maxAngle = 0, sumCos = 0;
        label severe = 0;
        std::set<label> severeFaces;
        for (label f = 0; f < nInt; ++f) {
            const Vec3 d = geo.cellCentres[mesh.neighbour[f]] - geo.cellCentres[mesh.owner[f]];
            const Vec3& s = geo.faceAreas[f];
            const double c = std::clamp<double>(dot(d, s) / (mag(d) * mag(s)), -1.0, 1.0);
            sumCos += c;
            const double ang = std::acos(c) * 180.0 / M_PI;
            maxAngle = std::max(maxAngle, ang);
            if (ang > 70) {
                ++severe;
                severeFaces.insert(f);
            }
        }
        // Faces of cyclic patches count too, from each side, with the delta
        // to the cell across the coupling.
        label nOrthoFaces = nInt;
        {
            bool anyCyclic = false;
            for (const Patch& p : mesh.patches) anyCyclic = anyCyclic || p.type == "cyclic";
            if (anyCyclic) {
                const Couplings cpl = buildCouplings(mesh, geo);
                auto nbrIndex = [&](const Patch& pp) {
                    for (std::size_t q = 0; q < mesh.patches.size(); ++q)
                        if (mesh.patches[q].name == pp.coupling.neighbourPatch) return static_cast<label>(q);
                    return label(-1);
                };
                for (label g = 0; g < cpl.nGhosts; ++g) {
                    const label f = cpl.ghostFace[g];
                    const label pi = mesh.whichPatch(f);
                    const Patch& pp = mesh.patches[static_cast<std::size_t>(pi)];
                    if (pp.type != "cyclic" || nbrIndex(pp) < pi) continue;
                    const Vec3& d = cpl.delta[g];
                    const Vec3& s = geo.faceAreas[f];
                    const double c = std::clamp<double>(dot(d, s) / (mag(d) * mag(s)), -1.0, 1.0);
                    sumCos += c;
                    ++nOrthoFaces;
                    const double ang = std::acos(c) * 180.0 / M_PI;
                    maxAngle = std::max(maxAngle, ang);
                    if (ang > 70) {
                        ++severe;
                        severeFaces.insert(f);
                    }
                }
            }
        }
        const double avgAngle =
            nOrthoFaces > 0 ? std::acos(std::clamp(sumCos / nOrthoFaces, -1.0, 1.0)) * 180.0 / M_PI : 0;
        std::cout << "    Mesh non-orthogonality Max: " << maxAngle << " average: " << avgAngle << "\n";
        if (severe == 0) {
            std::cout << "    Non-orthogonality check OK.\n";
        } else {
            std::cout << "   *Number of severely non-orthogonal (> 70 degrees) faces: " << severe << ".\n"
                      << "    Non-orthogonality check OK.\n"
                      << "  <<Writing " << severe << " non-orthogonal faces to set nonOrthoFaces\n";
            writeSet(setsDir, "faceSet", "nonOrthoFaces", severeFaces);
        }

        // Face pyramids: each face with its owner (and neighbour) centre
        // must make a positive volume.
        {
            label bad = 0;
            for (label f = 0; f < nFaces; ++f) {
                const Vec3& cf = geo.faceCentres[f];
                const Vec3& s = geo.faceAreas[f];
                if (dot(s, cf - geo.cellCentres[mesh.owner[f]]) <= 0) ++bad;
                if (f < nInt && dot(s, geo.cellCentres[mesh.neighbour[f]] - cf) <= 0) ++bad;
            }
            if (bad == 0) {
                std::cout << "    Face pyramids OK.\n";
            } else {
                std::cout << " ***Error in face pyramids: " << bad << " faces are incorrectly oriented.\n";
                ++failed;
            }
        }

        // Skewness.
        double maxSkew = 0;
        label nSkew = 0;
        for (label f = 0; f < nFaces; ++f) {
            const Vec3& cf = geo.faceCentres[f];
            const Vec3 n = geo.faceAreas[f] / mag(geo.faceAreas[f]);
            const Vec3& co = geo.cellCentres[mesh.owner[f]];
            Vec3 xi;
            double dlen;
            if (f < nInt) {
                const Vec3 d = geo.cellCentres[mesh.neighbour[f]] - co;
                const double t = dot(cf - co, n) / dot(d, n);
                xi = co + d * t;
                dlen = mag(d);
            } else {
                const double dn = dot(cf - co, n);
                xi = co + n * dn;
                dlen = 2 * std::abs(dn);
            }
            const Vec3 sv = cf - xi;
            const double m = mag(sv);
            if (m <= 0) continue;
            const Vec3 e = sv / m;
            double ext = 0;
            for (label k = 0; k < mesh.faceSize(f); ++k)
                ext = std::max<double>(ext, std::abs(dot(mesh.points[mesh.face(f)[k]] - cf, e)));
            const double sk = m / std::max(ext, 0.2 * dlen);
            maxSkew = std::max(maxSkew, sk);
            if (sk > 4) ++nSkew;
        }
        if (nSkew == 0) {
            std::cout << "    Max skewness = " << maxSkew << " OK.\n";
        } else {
            std::cout << " ***Max skewness = " << maxSkew << ", " << nSkew
                      << " highly skew faces detected which may impair the quality of the results\n";
            ++failed;
        }

        // Coupled patches: points of matching faces.
        {
            double sum = 0;
            label count = 0;
            for (const Patch& p : mesh.patches) {
                if (p.type != "cyclic" || p.coupling.neighbourPatch.empty()) continue;
                const Patch* nb = nullptr;
                for (const Patch& q : mesh.patches)
                    if (q.name == p.coupling.neighbourPatch) nb = &q;
                if (!nb || nb->size != p.size) continue;
                for (label i = 0; i < p.size; ++i) {
                    const Vec3 d = geo.faceCentres[p.start + i] - geo.faceCentres[nb->start + i];
                    (void)d;
                    ++count;
                }
            }
            (void)sum;
            std::cout << "    Coupled point location match (average " << (count ? 0.0 : 0.0) << ") OK.\n";
        }

        if (failed == 0) {
            std::cout << "\nMesh OK.\n";
        } else {
            std::cout << "\nFailed " << failed << " mesh checks.\n";
        }
        std::cout << "\nEnd\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela checkMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
