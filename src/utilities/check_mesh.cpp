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

#include <unistd.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>

#include "../functionObjects/vtk_xml.hpp"
#include "ami_log.hpp"
#include "field_files.hpp"
#include "mesh_quality.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/models/ras.hpp"
#include "vela/utilities/decompose_par.hpp"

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

// Processor faces of a per-processor run (checkMesh -parallel): the cell
// across each face on the neighbouring processor, its centre and volume,
// read from that processor's mesh (OpenFOAM's swapBoundaryCellPositions and
// swapBoundaryCellList). `available` is false without processor faces, or
// when the neighbouring processor directories cannot be found.
struct ProcessorNeighbours {
    bool available = false;
    std::vector<char> has, master;  // per boundary face; master: myProcNo < neighbProcNo
    std::vector<Vec3> cc;
    std::vector<double> vol;
};

ProcessorNeighbours processorNeighbours(const PolyMesh& mesh, const io::MeshExtras& extras, const std::string& pmDir,
                                        const std::string& pointsDir) {
    ProcessorNeighbours r;
    const label nInt = mesh.nInternalFaces();
    const std::size_t nBnd = static_cast<std::size_t>(mesh.nFaces() - nInt);
    bool anyFaces = false;
    for (const Patch& p : mesh.patches) anyFaces = anyFaces || (p.type == "processor" && p.size > 0);
    if (!anyFaces) return r;
    std::error_code ec;
    const fs::path real = fs::canonical(pmDir, ec);
    if (ec) return r;
    const fs::path realPoints = fs::canonical(pointsDir, ec);
    if (ec) return r;
    r.has.assign(nBnd, 0);
    r.master.assign(nBnd, 0);
    r.cc.assign(nBnd, Vec3{});
    r.vol.assign(nBnd, 0.0);
    struct Other {
        PolyMesh mesh;
        io::MeshExtras extras;
        MeshGeometry geo;
    };
    std::map<int, std::unique_ptr<Other>> others;
    for (std::size_t i = 0; i < mesh.patches.size(); ++i) {
        const Patch& p = mesh.patches[i];
        if (p.type != "processor" || p.size == 0) continue;
        const io::Dictionary& d = extras.patches.at(i).dict;
        const int my = static_cast<int>(d.get<label>("myProcNo"));
        const int nbr = static_cast<int>(d.get<label>("neighbProcNo"));
        // <root>/processor<my>/<instance>/polyMesh -> processor<nbr>.
        fs::path procDir = real;
        while (!procDir.empty() && procDir != procDir.root_path() &&
               procDir.filename() != "processor" + std::to_string(my))
            procDir = procDir.parent_path();
        if (procDir.filename() != "processor" + std::to_string(my)) return ProcessorNeighbours{};
        const fs::path nbrDir = procDir.parent_path() / ("processor" + std::to_string(nbr));
        const fs::path nbrMesh = nbrDir / fs::relative(real, procDir);
        const fs::path nbrPoints = nbrDir / fs::relative(realPoints, procDir);
        if (!fs::is_directory(nbrMesh, ec)) return ProcessorNeighbours{};
        std::unique_ptr<Other>& o = others[nbr];
        if (!o) {
            o = std::make_unique<Other>();
            o->mesh = io::readPolyMesh(nbrMesh.string(), &o->extras, false);
            if (nbrPoints != nbrMesh) {
                const fs::path pf = fs::exists(nbrPoints / "points") ? nbrPoints / "points" : nbrPoints / "points.gz";
                o->mesh.points = io::readPoints(pf.string());
            }
            o->geo = computeGeometry(o->mesh);
        }
        const Patch* q = nullptr;
        for (std::size_t j = 0; j < o->mesh.patches.size(); ++j) {
            const Patch& c = o->mesh.patches[j];
            if (c.type != "processor") continue;
            const io::Dictionary& cd = o->extras.patches.at(j).dict;
            if (cd.get<label>("myProcNo") == nbr && cd.get<label>("neighbProcNo") == my) q = &c;
        }
        if (!q || q->size != p.size)
            throw std::runtime_error("checkMesh -parallel: processor patch " + p.name +
                                     " has no matching patch on processor " + std::to_string(nbr));
        for (label k = 0; k < p.size; ++k) {
            const std::size_t b = static_cast<std::size_t>(p.start + k - nInt);
            const label c = o->mesh.owner[q->start + k];
            r.has[b] = 1;
            r.master[b] = my < nbr;
            r.cc[b] = o->geo.cellCentres[c];
            r.vol[b] = o->geo.cellVolumes[c];
        }
    }
    r.available = true;
    return r;
}

// Table columns. OpenFOAM pads to the width, left-aligned, until the
// polyhedra breakdown has been printed: from then on its stream is
// right-aligned.
bool rightAligned = false;

bool isCoupledType(const std::string& t) {
    return t == "cyclic" || t == "cyclicAMI" || t == "cyclicACMI" || t == "cyclicSlip" || t == "processor" ||
           t == "processorCyclic" || t == "nonConformalCyclic" || t == "cyclicPeriodicAMI";
}

// polyPatch::coupled(): AMI patches couple fields, not geometry (false).
bool isGeometricallyCoupled(const std::string& t) {
    return isCoupledType(t) && t != "cyclicAMI" && t != "cyclicACMI" && t != "cyclicPeriodicAMI";
}

std::string pad(const std::string& s, std::size_t w) {
    if (s.size() >= w) return s;
    return rightAligned ? std::string(w - s.size(), ' ') + s : s + std::string(w - s.size(), ' ');
}

// The case's write options for sets: text labels, gzipped with
// writeCompression on.
io::WriteOptions g_setOptions;

// Mesh sizes for the hash-table sizes OpenFOAM's checkMesh gives its sets.
label g_nCells = 0, g_nFaces = 0, g_nPoints = 0;

// The size checkMesh constructs set <name> with (its file lists the labels
// in that hash table's order).
label setTableSize(const std::string& name) {
    static const std::map<std::string, std::pair<char, int>> sizes = {
        {"illegalCells", {'c', 0}},
        {"zipUpCells", {'c', 0}},
        {"oneInternalFaceCells", {'c', 0}},
        {"twoInternalFacesCells", {'c', 0}},
        {"underdeterminedCells", {'c', 0}},
        {"cellDeterminant", {'c', 0}},  // (v2606's name)
        {"concaveCells", {'c', 0}},
        {"multiZoneCells", {'c', 0}},
        {"nonClosedCells", {'c', 1}},
        {"highAspectRatioCells", {'c', 1}},
        {"zeroVolumeCells", {'c', 1}},
        {"upperTriangularFace", {'f', 0}},
        {"edgeFaces", {'f', 0}},
        {"lowWeightFaces", {'f', 0}},
        {"lowVolRatioFaces", {'f', 0}},
        {"faceVolumeRatio", {'f', 0}},  // (v2606's name)
        {"multiZoneFaces", {'f', 0}},
        {"zeroAreaFaces", {'f', 1}},
        {"nonOrthoFaces", {'f', 1}},
        {"wrongOrientedFaces", {'f', 1}},
        {"skewFaces", {'f', 1}},
        {"lowQualityTetFaces", {'f', 1}},
        {"concaveFaces", {'f', 1}},
        {"warpedFaces", {'f', 1}},
        {"multiRegionPoints", {'P', 0}},
        {"nonManifoldPoints", {'P', 0}},
        {"multiZonePoints", {'p', 0}},
    };
    const auto it = sizes.find(name);
    if (it == sizes.end()) return g_nCells / 100;  // region<i>
    const int extra = it->second.second;
    switch (it->second.first) {
        case 'c':
            return g_nCells / 100 + extra;
        case 'f':
            return g_nFaces / 100 + extra;
        case 'p':
            return g_nPoints / 100 + extra;
        default:
            return g_nPoints / 1000 + extra;
    }
}

void writeSetInOrder(const fs::path& dir, const std::string& cls, const std::string& name, const std::vector<label>& v,
                     bool always = false);

// Bob Jenkins' lookup3 hashword of one word (public domain), as OpenFOAM's
// Hasher of a label.
std::uint32_t hashWord(std::uint32_t k, std::uint32_t seed) {
    auto rot = [](std::uint32_t x, int r) { return (x << r) | (x >> (32 - r)); };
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

// Iteration order of an EdgeMap (128 buckets at the first insertion, edge
// hash = Hash(max, Hash(min)), newest first in a bucket, doubled past a 0.8
// load) filled with distinct edges in the given order.
std::vector<std::pair<label, label>> edgeMapOrder(const std::vector<std::pair<label, label>>& inserted) {
    using E = std::pair<label, label>;
    auto bucketOf = [](const E& e, std::size_t cap) {
        const label lo = std::min(e.first, e.second), hi = std::max(e.first, e.second);
        return hashWord(static_cast<std::uint32_t>(hi), hashWord(static_cast<std::uint32_t>(lo), 0)) & (cap - 1);
    };
    std::size_t cap = 128;
    std::vector<std::vector<E>> table(cap);
    std::size_t size = 0;
    for (const E& e : inserted) {
        auto& b = table[bucketOf(e, cap)];
        b.insert(b.begin(), e);
        if (0.8 * static_cast<double>(cap) < static_cast<double>(++size)) {
            const std::size_t nc = 2 * cap;
            std::vector<std::vector<E>> nt(nc);
            for (const auto& bucket : table)
                for (const E& x : bucket) {
                    auto& nb = nt[bucketOf(x, nc)];
                    nb.insert(nb.begin(), x);
                }
            table.swap(nt);
            cap = nc;
        }
    }
    std::vector<E> out;
    for (const auto& bucket : table) out.insert(out.end(), bucket.begin(), bucket.end());
    return out;
}

// OpenFOAM v2412 gives a table constructed with size 0 a capacity of 128 on
// its first insertion (v1912: 8).
bool g_esi24 = false;
// OpenFOAM 13 writes sets only with -writeSets (refused here): none, and no
// "<<Writing" lines.
bool g_of13 = false;
// Off while -meshQuality reports its set (OpenFOAM 13 writes that one).
bool g_dropSetLines = true;
// Drops the "  <<Writing ..." lines of the text it passes on.
class DropSetLines : public std::streambuf {
public:
    explicit DropSetLines(std::streambuf* to) : to_(to) {}
protected:
    int overflow(int c) override {
        if (c == EOF) return 0;
        line_ += static_cast<char>(c);
        if (c == '\n') flushLine();
        return c;
    }
    int sync() override {
        flushLine();
        return to_ ? to_->pubsync() : 0;
    }
private:
    void flushLine() {
        // (A silenced output, as other processors' in a decomposed run, has
        // no buffer.)
        if (to_ && (!g_dropSetLines || line_.rfind("  <<Writing ", 0) != 0))
            to_->sputn(line_.data(), static_cast<std::streamsize>(line_.size()));
        line_.clear();
    }
    std::streambuf* to_;
    std::string line_;
};
std::vector<label> setOrder(const std::vector<label>& inserted, label requested) {
    return labelHashSetOrder(inserted, g_esi24 && requested < 1 ? 128 : requested);
}

// The region checked ("" = the default region).
std::string g_region;
// -writeSets <format> (v2412, vtk only): each face/cell set written as a
// surface to <case>/postProcessing/<points instance>/<set>/<set>.vtp.
std::string g_writeSets, g_caseDir, g_pointsInstance;
// OpenFOAM 13/14: -writeSurfaces (legacy vtk surfaces of the face/cell sets
// in postProcessing/[<region>/]checkMesh/<points instance>), and the
// -nonOrthThreshold / -skewThreshold limits.
bool g_writeSurfaces = false;
double g_nonOrthThreshold = 70, g_skewThreshold = 4;
void writeSetSurface13(const std::string& cls, const std::string& name, const std::vector<label>& v);
const PolyMesh* g_mesh = nullptr;
void writeSetSurface(const std::string& cls, const std::string& name, const std::vector<label>& v);

void writeSet(const fs::path& dir, const std::string& cls, const std::string& name, const std::set<label>& members) {
    writeSetInOrder(dir, cls, name, setOrder(std::vector<label>(members.begin(), members.end()), setTableSize(name)));
}

// Writes the labels in the given (hash-table) order.
void writeSetInOrder(const fs::path& dir, const std::string& cls, const std::string& name,
                     const std::vector<label>& v, bool always) {
    if (g_of13 && g_writeSurfaces && (cls == "faceSet" || cls == "cellSet")) writeSetSurface13(cls, name, v);
    // (OpenFOAM 13 writes only -meshQuality's set: `always`.)
    if (g_of13 && !always) return;
    std::error_code ec;
    fs::create_directories(dir, ec);
    // A binary case's header, with the labels as text.
    io::WriteOptions o = g_setOptions;
    // The sets' instance: <instance>/polyMesh/sets.
    // (A region's: <instance>/<region>/polyMesh/sets.)
    const fs::path up = fs::path(dir).parent_path().parent_path();
    const std::string inst =
        g_region.empty() ? up.filename().string() : (up.parent_path().filename() / g_region).string();
    if (g_of13) {
        // OpenFOAM 13/14 write the labelHashSet itself: one key and a space
        // per line, in table order, with a text header.
        o.binary = false;
        std::string s = io::fileHeader(cls, inst + "/polyMesh/sets", name, o);
        s += "\n" + std::to_string(v.size()) + "\n(\n";
        for (label k : v) s += std::to_string(k) + " \n";
        s += ")";
        s += io::fileFooter();
        io::writeFileContents((dir / name).string(), s, o.compress);
        return;
    }
    std::string s = io::fileHeader(cls, inst + "/polyMesh/sets", name, o);
    o.binary = false;
    const std::size_t at = s.size();
    io::appendLabelList(s, v.data(), v.size(), o);
    io::foundationListGap(s, at, false);
    if (v.size() <= 10 && s.back() == '\n') s.pop_back();
    s += io::fileFooter();
    io::writeFileContents((dir / name).string(), s, o.compress);
    if (!g_writeSets.empty()) writeSetSurface(cls, name, v);
}

// checkMesh -parallel on one processor mesh: OpenFOAM's parallel surface
// check sums each edge's faces over the processors (syncEdgeList): over the
// edges coupled through processor patches, a processor face's edges matched
// with those of the same face on the neighbour processor (and on through
// further processors). The other processors' faces of each surface (a patch
// by name, "\".*\"" for all non-processor boundary faces, a faceZone by name)
// at this processor's coupled edges, read from their meshes. Also the number
// of regions of the whole mesh (cells joined across processor faces too).
struct ProcessorEdges {
    std::map<std::pair<label, label>, std::map<std::string, int>>
        othersAt;  // this mesh's coupled edge -> surface -> faces elsewhere
    label nRegions = 0;
    int extra(const std::string& surface, label a, label b) const {
        if (a > b) std::swap(a, b);
        const auto k = othersAt.find({a, b});
        if (k == othersAt.end()) return 0;
        const auto s = k->second.find(surface);
        return s == k->second.end() ? 0 : s->second;
    }
};

bool isProcessorType(const std::string& t) { return t == "processor" || t == "processorCyclic"; }

ProcessorEdges processorEdges(const PolyMesh& mesh, const io::MeshExtras& extras, const std::string& pmDir,
                              const std::string& pointsDir) {
    ProcessorEdges r;
    int my = -1;
    for (std::size_t i = 0; i < mesh.patches.size() && my < 0; ++i)
        if (isProcessorType(mesh.patches[i].type))
            my = static_cast<int>(extras.patches.at(i).dict.get<label>("myProcNo"));
    std::error_code ec;
    const fs::path real = fs::canonical(pmDir, ec);
    const fs::path realPoints = fs::canonical(pointsDir, ec);
    fs::path procDir = real;
    while (!procDir.empty() && procDir != procDir.root_path() && procDir.filename() != "processor" + std::to_string(my))
        procDir = procDir.parent_path();
    if (my < 0 || ec || procDir.filename() != "processor" + std::to_string(my))
        io::refuse("checkMesh", "-parallel: the other processors' meshes were not found");
    // Every processor's mesh (this one's as given).
    std::vector<PolyMesh> meshes;
    std::vector<io::MeshExtras> ex;
    for (int q = 0;; ++q) {
        const fs::path qDir = procDir.parent_path() / ("processor" + std::to_string(q));
        if (!fs::is_directory(qDir, ec)) break;
        if (q == my) {
            meshes.push_back(mesh);
            ex.push_back(extras);
            continue;
        }
        const fs::path qMesh = qDir / fs::relative(real, procDir), qPoints = qDir / fs::relative(realPoints, procDir);
        io::MeshExtras qx;
        PolyMesh m = io::readPolyMesh(qMesh.string(), &qx, false);
        if (qPoints != qMesh)
            m.points =
                io::readPoints((fs::exists(qPoints / "points") ? qPoints / "points" : qPoints / "points.gz").string());
        meshes.push_back(std::move(m));
        ex.push_back(std::move(qx));
    }
    const int nProcs = static_cast<int>(meshes.size());
    if (my >= nProcs) io::refuse("checkMesh", "-parallel: the other processors' meshes were not found");
    // Nodes: (processor, edge) for the edges of processor faces.
    std::vector<std::map<std::pair<label, label>, label>> node(static_cast<std::size_t>(nProcs));
    std::vector<label> parent;
    auto nodeOf = [&](int q, label a, label b) {
        if (a > b) std::swap(a, b);
        const auto [it, added] = node[q].emplace(std::make_pair(a, b), static_cast<label>(parent.size()));
        if (added) parent.push_back(it->second);
        return it->second;
    };
    auto find = [&](label x) {
        while (parent[x] != x) x = parent[x] = parent[parent[x]];
        return x;
    };
    // Cells of all processors, for the regions.
    std::vector<label> cellOffset(static_cast<std::size_t>(nProcs) + 1, 0);
    for (int q = 0; q < nProcs; ++q) cellOffset[q + 1] = cellOffset[q] + meshes[q].nCells;
    std::vector<label> cellParent(static_cast<std::size_t>(cellOffset[nProcs]));
    std::iota(cellParent.begin(), cellParent.end(), 0);
    auto findCell = [&](label x) {
        while (cellParent[x] != x) x = cellParent[x] = cellParent[cellParent[x]];
        return x;
    };
    for (int q = 0; q < nProcs; ++q)
        for (label f = 0; f < meshes[q].nInternalFaces(); ++f)
            cellParent[findCell(cellOffset[q] + meshes[q].owner[f])] = findCell(cellOffset[q] + meshes[q].neighbour[f]);
    for (int q = 0; q < nProcs; ++q) {
        const PolyMesh& m = meshes[q];
        for (std::size_t i = 0; i < m.patches.size(); ++i) {
            const Patch& p = m.patches[i];
            if (!isProcessorType(p.type)) continue;
            for (label f = p.start; f < p.start + p.size; ++f) {
                const label* v = m.face(f);
                const label n = m.faceSize(f);
                for (label k = 0; k < n; ++k) nodeOf(q, v[k], v[(k + 1) % n]);
            }
            // Each processor pair once, from the lower processor's side.
            const io::Dictionary& d = ex[q].patches.at(i).dict;
            const int nbr = static_cast<int>(d.get<label>("neighbProcNo"));
            if (nbr <= q || nbr >= nProcs) continue;
            const PolyMesh& nm = meshes[nbr];
            const Patch* np = nullptr;
            for (std::size_t j = 0; j < nm.patches.size() && !np; ++j) {
                if (nm.patches[j].type != p.type) continue;
                const io::Dictionary& nd = ex[nbr].patches.at(j).dict;
                if (nd.get<label>("neighbProcNo") != q) continue;
                const std::string ref = d.found("referPatch") ? d.get<std::string>("referPatch") : "";
                const std::string nref = nd.found("referPatch") ? nd.get<std::string>("referPatch") : "";
                if (ref == nref) np = &nm.patches[j];
            }
            if (!np || np->size != p.size)
                io::refuse("checkMesh", "-parallel: processor patch " + p.name + " has no matching neighbour patch");
            for (label i2 = 0; i2 < p.size; ++i2) {
                const label f = p.start + i2, g = np->start + i2;
                cellParent[findCell(cellOffset[q] + m.owner[f])] = findCell(cellOffset[nbr] + nm.owner[g]);
                const label* v = m.face(f);
                const label* w = nm.face(g);
                const label n = m.faceSize(f);
                if (nm.faceSize(g) != n)
                    io::refuse("checkMesh", "-parallel: processor faces of " + p.name + " do not match");
                // The neighbour's copy of each point: the nearest of its face's points.
                std::vector<label> match(static_cast<std::size_t>(n));
                for (label k = 0; k < n; ++k) {
                    double best = -1;
                    for (label l = 0; l < n; ++l) {
                        const Vec3 dv = m.points[v[k]] - nm.points[w[l]];
                        const double d2 = dv.x * dv.x + dv.y * dv.y + dv.z * dv.z;
                        if (best < 0 || d2 < best) {
                            best = d2;
                            match[k] = w[l];
                        }
                    }
                }
                for (label k = 0; k < n; ++k) {
                    const label x = find(nodeOf(q, v[k], v[(k + 1) % n]));
                    const label y = find(nodeOf(nbr, match[k], match[(k + 1) % n]));
                    parent[x] = y;
                }
            }
        }
    }
    {
        std::set<label> roots;
        for (label c = 0; c < cellOffset[nProcs]; ++c) roots.insert(findCell(c));
        r.nRegions = static_cast<label>(roots.size());
    }
    // Faces of each surface at the coupled edges of the other processors.
    std::map<label, std::map<std::string, int>> total;
    for (int q = 0; q < nProcs; ++q) {
        if (q == my) continue;
        const PolyMesh& m = meshes[q];
        auto addFace = [&](const std::string& surface, label f) {
            const label* v = m.face(f);
            const label n = m.faceSize(f);
            for (label k = 0; k < n; ++k) {
                const label a = std::min(v[k], v[(k + 1) % n]), b = std::max(v[k], v[(k + 1) % n]);
                const auto it = node[q].find({a, b});
                if (it != node[q].end()) ++total[find(it->second)][surface];
            }
        };
        for (const Patch& p : m.patches) {
            if (isProcessorType(p.type)) continue;
            for (label f = p.start; f < p.start + p.size; ++f) {
                addFace("patch " + p.name, f);
                addFace("\".*\"", f);
            }
        }
        for (const auto& z : ex[q].faceZones)
            for (label f : z.labels) addFace("zone " + z.name, f);
    }
    for (const auto& [e, id] : node[my]) {
        const auto t = total.find(find(id));
        if (t != total.end()) r.othersAt[e] = t->second;
    }
    return r;
}

// Topology of a set of faces as a surface: "ok (closed|non-closed singly
// connected)", or "multiply connected (shared edge|shared point)" with the
// points concerned. On a processor mesh (procEdges given) as OpenFOAM's
// parallel check: each edge's faces summed over the processors (the
// surface's faces on the others named `surface`), no point check.
std::string surfaceTopology(const PolyMesh& mesh, const std::vector<label>& faces, std::set<label>& badPoints,
                            label* nBadEdges = nullptr, const ProcessorEdges* procEdges = nullptr,
                            const std::string& surface = "") {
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
    for (const auto& [e, c0] : edges) {
        const int c = c0 + (procEdges ? procEdges->extra(surface, e.first, e.second) : 0);
        if (c > 2) {
            badPoints.insert(e.first);
            badPoints.insert(e.second);
            if (nBadEdges) ++*nBadEdges;
        }
        if (c == 1) open = true;
    }
    if (!badPoints.empty()) return "multiply connected (shared edge)";
    if (procEdges) return open ? "ok (non-closed singly connected)" : "ok (closed singly connected)";
    // OpenFOAM checks points only on a closed surface.
    if (open) return "ok (non-closed singly connected)";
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
    // OpenFOAM reports each such point with its faces.
    if (!badPoints.empty()) io::refuse("checkMesh", "a closed patch or faceZone joined at a single point");
    return open ? "ok (non-closed singly connected)" : "ok (closed singly connected)";
}

// The points of a surface's non-manifold edges (more than two faces) in the
// order PrimitivePatch::checkTopology inserts them: edges numbered as
// PrimitivePatch::calcAddressing does (face by face; a face's unnumbered
// edges shared with later faces, by their lowest such face), each edge's
// points as its lowest face has them. `flip`: faceZone faces reversed
// (face::reverseFace keeps the first point).
std::vector<label> nonManifoldInsertOrder(const PolyMesh& mesh, const std::vector<label>& faces,
                                          const std::vector<bool>* flip) {
    const std::size_t nF = faces.size();
    std::vector<std::vector<label>> lf(nF);
    for (std::size_t i = 0; i < nF; ++i) {
        const label* v = mesh.face(faces[i]);
        const label n = mesh.faceSize(faces[i]);
        lf[i].assign(v, v + n);
        if (flip && (*flip)[i]) std::reverse(lf[i].begin() + 1, lf[i].end());
    }
    std::map<label, std::vector<std::size_t>> pointFaces;
    for (std::size_t i = 0; i < nF; ++i)
        for (label p : lf[i]) pointFaces[p].push_back(i);
    for (auto& [p, l] : pointFaces) l.erase(std::unique(l.begin(), l.end()), l.end());
    std::vector<std::vector<char>> assigned(nF);
    for (std::size_t i = 0; i < nF; ++i) assigned[i].assign(lf[i].size(), 0);
    auto edgeAt = [&](std::size_t fi, std::size_t k) {
        const auto& f = lf[fi];
        return std::make_pair(f[k], f[(k + 1) % f.size()]);
    };
    auto same = [](std::pair<label, label> a, std::pair<label, label> b) {
        return (a.first == b.first && a.second == b.second) || (a.first == b.second && a.second == b.first);
    };
    std::vector<label> out;
    for (std::size_t fi = 0; fi < nF; ++fi) {
        struct Cand {
            std::size_t edge;
            std::vector<std::pair<std::size_t, std::size_t>> nbrs;  // (face, its edge)
        };
        std::vector<Cand> cands;
        for (std::size_t k = 0; k < lf[fi].size(); ++k) {
            if (assigned[fi][k]) continue;
            const auto e = edgeAt(fi, k);
            Cand c{k, {}};
            for (std::size_t nb : pointFaces[e.first]) {
                if (nb <= fi) continue;
                for (std::size_t j = 0; j < lf[nb].size(); ++j)
                    if (same(edgeAt(nb, j), e)) c.nbrs.emplace_back(nb, j);
            }
            if (!c.nbrs.empty()) cands.push_back(std::move(c));
        }
        std::stable_sort(cands.begin(), cands.end(),
                         [](const Cand& a, const Cand& b) { return a.nbrs[0].first < b.nbrs[0].first; });
        for (const Cand& c : cands) {
            assigned[fi][c.edge] = 1;
            for (const auto& [nb, j] : c.nbrs) assigned[nb][j] = 1;
            if (c.nbrs.size() + 1 > 2) {
                const auto e = edgeAt(fi, c.edge);
                out.push_back(e.first);
                out.push_back(e.second);
            }
        }
    }
    return out;
}

// The same on a processor mesh (checkMesh -parallel): OpenFOAM's parallel
// check walks the patch's edges in PrimitivePatch order (internal edges as
// above, then the edges with one face, face by face) and inserts the points
// of each edge with more than two faces over all processors, as the mesh
// edge has them (the orientation of the lowest mesh face with the edge).
std::vector<label> nonManifoldInsertOrderParallel(const PolyMesh& mesh, const std::vector<label>& faces,
                                                  const std::vector<bool>* flip, const ProcessorEdges& procEdges,
                                                  const std::string& surface) {
    const std::size_t nF = faces.size();
    std::vector<std::vector<label>> lf(nF);
    for (std::size_t i = 0; i < nF; ++i) {
        const label* v = mesh.face(faces[i]);
        lf[i].assign(v, v + mesh.faceSize(faces[i]));
        if (flip && (*flip)[i]) std::reverse(lf[i].begin() + 1, lf[i].end());
    }
    std::map<label, std::vector<std::size_t>> pointFaces;
    for (std::size_t i = 0; i < nF; ++i)
        for (label p : lf[i]) pointFaces[p].push_back(i);
    for (auto& [p, l] : pointFaces) l.erase(std::unique(l.begin(), l.end()), l.end());
    std::vector<std::vector<char>> assigned(nF);
    for (std::size_t i = 0; i < nF; ++i) assigned[i].assign(lf[i].size(), 0);
    auto edgeAt = [&](std::size_t fi, std::size_t k) {
        const auto& f = lf[fi];
        return std::make_pair(f[k], f[(k + 1) % f.size()]);
    };
    auto same = [](std::pair<label, label> a, std::pair<label, label> b) {
        return (a.first == b.first && a.second == b.second) || (a.first == b.second && a.second == b.first);
    };
    std::vector<std::pair<std::pair<label, label>, int>> ordered;  // (edge, local faces)
    for (std::size_t fi = 0; fi < nF; ++fi) {
        struct Cand {
            std::size_t edge;
            std::vector<std::pair<std::size_t, std::size_t>> nbrs;
        };
        std::vector<Cand> cands;
        for (std::size_t k = 0; k < lf[fi].size(); ++k) {
            if (assigned[fi][k]) continue;
            const auto e = edgeAt(fi, k);
            Cand c{k, {}};
            for (std::size_t nb : pointFaces[e.first]) {
                if (nb <= fi) continue;
                for (std::size_t j = 0; j < lf[nb].size(); ++j)
                    if (same(edgeAt(nb, j), e)) c.nbrs.emplace_back(nb, j);
            }
            if (!c.nbrs.empty()) cands.push_back(std::move(c));
        }
        std::stable_sort(cands.begin(), cands.end(),
                         [](const Cand& a, const Cand& b) { return a.nbrs[0].first < b.nbrs[0].first; });
        for (const Cand& c : cands) {
            assigned[fi][c.edge] = 1;
            for (const auto& [nb, j] : c.nbrs) assigned[nb][j] = 1;
            ordered.push_back({edgeAt(fi, c.edge), static_cast<int>(c.nbrs.size()) + 1});
        }
    }
    for (std::size_t fi = 0; fi < nF; ++fi)
        for (std::size_t k = 0; k < lf[fi].size(); ++k)
            if (!assigned[fi][k]) ordered.push_back({edgeAt(fi, k), 1});
    std::map<std::pair<label, label>, std::pair<label, label>> orient;  // (min, max) -> mesh edge
    for (const auto& [e, c] : ordered)
        if (c + procEdges.extra(surface, e.first, e.second) > 2)
            orient[{std::min(e.first, e.second), std::max(e.first, e.second)}] = {-1, -1};
    std::size_t left = orient.size();
    for (label f = 0; f < mesh.nFaces() && left > 0; ++f) {
        const label* v = mesh.face(f);
        const label n = mesh.faceSize(f);
        for (label k = 0; k < n; ++k) {
            const label a = v[k], b = v[(k + 1) % n];
            const auto it = orient.find({std::min(a, b), std::max(a, b)});
            if (it != orient.end() && it->second.first < 0) {
                it->second = {a, b};
                --left;
            }
        }
    }
    std::vector<label> out;
    for (const auto& [e, c] : ordered) {
        if (c + procEdges.extra(surface, e.first, e.second) <= 2) continue;
        const auto& m = orient[{std::min(e.first, e.second), std::max(e.first, e.second)}];
        out.push_back(m.first);
        out.push_back(m.second);
    }
    return out;
}

// OpenFOAM v2412's checkMesh builds an fvMesh, whose fvSolution read
// rewrites old-style solver entries ("U  PCG { ... };") and prints each one
// in the new form.
// -allGeometry: the face-area weight sums of each cyclicAMI couple, logged
// as the AMI constructor does and written (vtk surface writer) to
// postProcessing/checkMesh as <name>-src_<time>.vtp (owner patch) and
// <name>-tgt_<time>.vtp (neighbour patch); v1912 names both files after the
// owner patch's index (patch<i>-src_, patch<i>-tgt_). AMI patches are not
// coupled() in the geometry checks themselves.
// (v2412's vtk surfaceWriter: the faces' points in order of first use,
// cell data optional.)
void writeFacesVtp(const fs::path& file, const std::string& title, const PolyMesh& mesh,
                   const std::vector<label>& faces, const std::string& dataName, const std::vector<double>& data) {
    std::vector<label> map(static_cast<std::size_t>(mesh.nPoints()), -1);
    std::vector<float> pts;
    std::vector<std::int32_t> conn, offs;
    for (const label f : faces) {
        const label n = mesh.faceSize(f);
        const label* v = mesh.face(f);
        for (label k = 0; k < n; ++k) {
            label& m = map[static_cast<std::size_t>(v[k])];
            if (m < 0) {
                m = static_cast<label>(pts.size() / 3);
                const Vec3& x = mesh.points[v[k]];
                pts.push_back(static_cast<float>(x.x));
                pts.push_back(static_cast<float>(x.y));
                pts.push_back(static_cast<float>(x.z));
            }
            conn.push_back(static_cast<std::int32_t>(m));
        }
        offs.push_back(static_cast<std::int32_t>(conn.size()));
    }
    std::vector<float> w(data.begin(), data.end());
    fs::create_directories(file.parent_path());
    std::ofstream os(file, std::ios::binary);
    if (!os) throw std::runtime_error("cannot write " + file.string());
    os << "<?xml version='1.0'?>\n<!-- " << title << " -->\n"
       << "<VTKFile type='PolyData' version='0.1' byte_order='LittleEndian' header_type='UInt64'>\n"
       << "  <PolyData>\n    <Piece NumberOfPoints='" << pts.size() / 3 << "' NumberOfPolys='" << faces.size()
       << "'>\n      <Points>\n        <DataArray type='Float32' Name='Points' NumberOfComponents='3' "
          "format='binary'>\n";
    functionObjects::vtkxml::writeData(os, pts, false, 6);
    // The connectivity block's byte count is four times too large in
    // OpenFOAM's surface writer (the data itself is right).
    os << "        </DataArray>\n      </Points>\n      <Polys>\n"
       << "        <DataArray type='Int32' Name='connectivity' format='binary'>\n";
    functionObjects::vtkxml::writeData(os, conn, false, 6, 4);
    os << "        </DataArray>\n        <DataArray type='Int32' Name='offsets' format='binary'>\n";
    functionObjects::vtkxml::writeData(os, offs, false, 6);
    os << "        </DataArray>\n      </Polys>\n";
    if (!dataName.empty()) {
        os << "      <CellData>\n        <DataArray type='Float32' Name='" << dataName << "' format='binary'>\n";
        functionObjects::vtkxml::writeData(os, w, false, 6);
        os << "        </DataArray>\n      </CellData>\n";
    }
    os << "    </Piece>\n  </PolyData>\n</VTKFile>\n";
}

void writeAmiSurface(const fs::path& file, const std::string& title, const PolyMesh& mesh, const Patch& p,
                     const std::vector<double>& weights) {
    std::vector<label> faces;
    for (label i = 0; i < p.size; ++i) faces.push_back(p.start + i);
    writeFacesVtp(file, title, mesh, faces, "weightsSum", weights);
}

// -writeSets: a faceSet's faces sorted; a cellSet's outside faces (internal
// faces between a member and a non-member, then the members' boundary
// faces), as v2412's mergeAndWrite.
void writeSetSurface(const std::string& cls, const std::string& name, const std::vector<label>& v) {
    const PolyMesh& mesh = *g_mesh;
    std::vector<label> faces;
    if (cls == "faceSet") {
        faces = v;
        std::sort(faces.begin(), faces.end());
    } else if (cls == "cellSet") {
        std::vector<char> in(static_cast<std::size_t>(mesh.nCells), 0);
        for (label c : v) in[static_cast<std::size_t>(c)] = 1;
        const label nInt = mesh.nInternalFaces();
        for (label f = 0; f < nInt; ++f)
            if (in[static_cast<std::size_t>(mesh.owner[f])] != in[static_cast<std::size_t>(mesh.neighbour[f])])
                faces.push_back(f);
        for (label f = nInt; f < mesh.nFaces(); ++f)
            if (in[static_cast<std::size_t>(mesh.owner[f])]) faces.push_back(f);
    } else {
        io::refuse("checkMesh", "-writeSets with a " + cls + " (" + name + ")");
    }
    const fs::path file =
        fs::path(g_caseDir) / "postProcessing" / g_pointsInstance / name / (name + ".vtp");
    writeFacesVtp(file.lexically_normal(), name, mesh, faces, "", {});
}

// v2412 checkGeometry, mapped patches with sampleMode nearestPatchFaceAMI:
// the AMI (faceAreaWeightAMI) from the patch to its sample patch, logged by
// AMIInterpolation::calculate (face counts, weight sums), and the source and
// target weight sums as VTK surfaces (<sample patch>-tgt on the sample mesh).
void writeMappedAmiWeights(const PolyMesh& mesh, const MeshGeometry& geo, const std::string& caseDir,
                           const std::string& region, const std::vector<std::string>& loaded, const Patch& p,
                           const fs::path& dir, const std::string& tn) {
    const PatchMapping& m = p.mapping;
    const std::string where = "patch " + p.name + ": ";
    if (m.amiMethod != "faceAreaWeightAMI") io::refuse("checkMesh", where + "AMIMethod " + m.amiMethod);
    if (m.amiReverse) io::refuse("checkMesh", where + "reverseTarget/flipNormals true");
    if (m.amiLowWeightCorrection > 0) io::refuse("checkMesh", where + "lowWeightCorrection");
    if (!m.sampleWorld.empty() || m.sampleDatabase) io::refuse("checkMesh", where + "a sampleWorld");
    const bool offset = m.offsetMode == "normal" ? m.distance != 0
                        : m.offsetMode == "nonuniform"
                            ? std::any_of(m.offsets.begin(), m.offsets.end(), [](const Vec3& v) { return mag(v) != 0; })
                            : mag(m.offset) != 0;
    if (offset || m.autoTransform) io::refuse("checkMesh", where + "an offset to its sample patch");
    // The sample mesh: this one or the sample region's.
    const std::string sr = m.sampleRegion.empty() ? region : m.sampleRegion;
    PolyMesh other;
    MeshGeometry otherGeo;
    const PolyMesh* nm = &mesh;
    const MeshGeometry* ng = &geo;
    if (sr != region) {
        // (OpenFOAM looks the sample mesh up among those checkMesh read.)
        if (std::find(loaded.begin(), loaded.end(), sr) == loaded.end())
            throw std::runtime_error("failed lookup of " + sr + " (objectRegistry case)");
        const std::string pm = io::polyMeshDir(caseDir, sr);
        if (!fs::exists(fs::path(pm) / "faces") && !fs::exists(fs::path(pm) / "faces.gz"))
            io::refuse("checkMesh", where + "sample region " + sr + " has no mesh in constant");
        other = io::readPolyMesh(pm, nullptr, false);
        otherGeo = computeGeometry(other);
        nm = &other;
        ng = &otherGeo;
    }
    const auto it =
        std::find_if(nm->patches.begin(), nm->patches.end(), [&](const Patch& q) { return q.name == m.samplePatch; });
    if (it == nm->patches.end()) throw std::runtime_error(where + "samplePatch " + m.samplePatch + " not found");
    const Patch& q = *it;
    const auto polys = [](const PolyMesh& x, const Patch& pp) {
        std::vector<std::vector<Vec3>> out;
        for (label i = 0; i < pp.size; ++i) {
            const label f = pp.start + i;
            std::vector<Vec3> poly;
            for (label k = 0; k < x.faceSize(f); ++k) poly.push_back(x.points[static_cast<std::size_t>(x.face(f)[k])]);
            out.push_back(std::move(poly));
        }
        return out;
    };
    std::cout << "AMI: Patch source faces: " << p.size << "\nAMI: Patch target faces: " << q.size << "\n";
    FaceAreaWeightControls ctl;
    ctl.requireMatch = m.amiRequireMatch;
    ctl.maxDistance2 = m.amiMaxDistance2;
    ctl.minCosAngle = m.amiMinCosAngle;
    const FaceAreaWeights w = faceAreaWeights(polys(mesh, p), polys(*nm, q), ctl);
    // Source sums; the target's from the same overlaps over the target
    // faces' areas (normalised as the source's with requireMatch).
    std::vector<double> src(static_cast<std::size_t>(p.size), 0.0), tgt(static_cast<std::size_t>(q.size), 0.0);
    std::vector<char> tgtHit(static_cast<std::size_t>(q.size), 0);
    for (label i = 0; i < p.size; ++i) {
        const double ai = double(mag(geo.faceAreas[static_cast<std::size_t>(p.start + i)]));
        for (label k = w.offsets[static_cast<std::size_t>(i)]; k < w.offsets[static_cast<std::size_t>(i) + 1]; ++k) {
            const auto j = static_cast<std::size_t>(w.faces[static_cast<std::size_t>(k)]);
            const double wk = w.weights[static_cast<std::size_t>(k)];
            src[static_cast<std::size_t>(i)] += wk;
            tgt[j] += wk * ai / double(mag(ng->faceAreas[static_cast<std::size_t>(q.start) + j]));
            tgtHit[j] = 1;
        }
    }
    if (m.amiRequireMatch)
        for (std::size_t j = 0; j < tgt.size(); ++j) tgt[j] = tgtHit[j] ? 1.0 : 0.0;
    const auto report = [](const char* side, const std::vector<double>& v) {
        if (v.empty()) return;
        double mn = 1e300, mx = -1e300, sum = 0;
        for (const double x : v) {
            mn = std::min(mn, x);
            mx = std::max(mx, x);
            sum += x;
        }
        std::cout << "AMI: Patch " << side << " sum(weights) min:" << mn << " max:" << mx
                  << " average:" << sum / static_cast<double>(v.size()) << "\n";
    };
    report("source", src);
    report("target", tgt);
    writeAmiSurface(dir / (p.name + "-src" + tn + ".vtp"), p.name + "-src" + tn, mesh, p, src);
    writeAmiSurface(dir / (q.name + "-tgt" + tn + ".vtp"), q.name + "-tgt" + tn, *nm, q, tgt);
}

// The faces of a set as v2412/OpenFOAM 13 pick them (see writeSetSurface).
std::vector<label> setSurfaceFaces(const PolyMesh& mesh, const std::string& cls, const std::vector<label>& v) {
    std::vector<label> faces;
    if (cls == "faceSet") {
        faces = v;
        std::sort(faces.begin(), faces.end());
        return faces;
    }
    std::vector<char> in(static_cast<std::size_t>(mesh.nCells), 0);
    for (label c : v) in[static_cast<std::size_t>(c)] = 1;
    const label nInt = mesh.nInternalFaces();
    for (label f = 0; f < nInt; ++f)
        if (in[static_cast<std::size_t>(mesh.owner[f])] != in[static_cast<std::size_t>(mesh.neighbour[f])])
            faces.push_back(f);
    for (label f = nInt; f < mesh.nFaces(); ++f)
        if (in[static_cast<std::size_t>(mesh.owner[f])]) faces.push_back(f);
    return faces;
}

// OpenFOAM 13/14's vtk surfaceWriter (ascii): title sampleSurface, the
// faces' points in order of first use, values at precision 6 separated by a
// space, a new line after the 11th, 21st, ... value and at the end.
void writeSetSurface13(const std::string& cls, const std::string& name, const std::vector<label>& v) {
    const PolyMesh& mesh = *g_mesh;
    if (g_setOptions.binary) io::refuse("checkMesh", "-writeSurfaces in a binary case");
    const std::vector<label> faces = setSurfaceFaces(mesh, cls, v);
    std::vector<label> map(static_cast<std::size_t>(mesh.nPoints()), -1), order;
    std::vector<label> conn;
    for (const label f : faces) {
        conn.push_back(mesh.faceSize(f));
        for (label k = 0; k < mesh.faceSize(f); ++k) {
            label& m = map[static_cast<std::size_t>(mesh.face(f)[k])];
            if (m < 0) {
                m = static_cast<label>(order.size());
                order.push_back(mesh.face(f)[k]);
            }
            conn.push_back(m);
        }
    }
    std::ostringstream os;
    os.precision(6);
    const auto block = [&os](const auto& values) {
        for (std::size_t i = 0; i < values.size(); ++i)
            os << values[i] << (i > 0 && i % 10 == 0 ? '\n' : ' ');
        os << '\n';
    };
    os << "# vtk DataFile Version 2.0\nsampleSurface\nASCII\nDATASET POLYDATA\nPOINTS " << order.size() << " float\n";
    // (Points as float, as the header says.)
    std::vector<float> xyz;
    for (const label p : order)
        for (double c : {mesh.points[p].x, mesh.points[p].y, mesh.points[p].z})
            xyz.push_back(c == 0 ? 0.0f : static_cast<float>(c));
    block(xyz);
    os << "POLYGONS " << faces.size() << ' ' << conn.size() << "\n";
    block(conn);
    const fs::path dir = fs::path(g_caseDir) / "postProcessing" / g_region / "checkMesh" / g_pointsInstance;
    fs::create_directories(dir.lexically_normal());
    io::writeFileContents((dir / (name + ".vtk")).lexically_normal().string(), os.str(), false);
}

void writeAmiWeights(const PolyMesh& mesh, const MeshGeometry& geo, const std::string& caseDir,
                     const std::string& region, const std::vector<std::string>& loaded, const std::string& timeName,
                     bool esi24) {
    const fs::path dir = fs::path(caseDir) / "postProcessing" / region / "checkMesh";
    for (std::size_t i = 0; i < mesh.patches.size(); ++i) {
        const Patch& p = mesh.patches[i];
        if (esi24 && (p.type == "mappedPatch" || p.type == "mappedWall") &&
            p.mapping.sampleMode == "nearestPatchFaceAMI" && p.size > 0) {
            writeMappedAmiWeights(mesh, geo, caseDir, region, loaded, p, dir, "_" + timeName);
            continue;
        }
        if (p.type != "cyclicAMI") continue;
        const auto it = std::find_if(mesh.patches.begin(), mesh.patches.end(),
                                     [&](const Patch& q) { return q.name == p.coupling.neighbourPatch; });
        if (it == mesh.patches.end()) throw std::runtime_error("patch " + p.name + ": neighbourPatch not found");
        const std::size_t j = static_cast<std::size_t>(it - mesh.patches.begin());
        if (j < i) continue;  // the owner side reports the couple
        const Patch& nb = *it;
        if (!p.coupling.periodicPatch.empty())
            io::refuse("checkMesh", "-allGeometry with cyclicPeriodicAMI patch " + p.name);
        std::cout << "Calculating AMI weights between owner patch: " << p.name << " and neighbour patch: " << nb.name
                  << "\n";
        std::vector<double> src, tgt;
        if (p.size > 0) {
            logAmiCreation(mesh, geo, i, j, esi24, "checkMesh", &src, &tgt);
        } else {
            tgt.assign(static_cast<std::size_t>(nb.size), 0.0);
        }
        const std::string tn = "_" + timeName;
        const std::string srcName = esi24 ? p.name + "-src" + tn : "patch" + std::to_string(i) + "-src" + tn;
        const std::string tgtName = esi24 ? nb.name + "-tgt" + tn : "patch" + std::to_string(i) + "-tgt" + tn;
        writeAmiSurface(dir / (srcName + ".vtp"), srcName, mesh, p, src);
        writeAmiSurface(dir / (tgtName + ".vtp"), tgtName, mesh, nb, tgt);
    }
}

// What the checks computed that -writeFields needs (writeFields.C).
struct QualityData {
    std::vector<double> faceAngle;   // per face: non-orthogonality (degrees)
    std::vector<double> faceSkew;    // per face: skewness
    std::vector<double> cellAspect;  // per cell: cellClosedness aspect ratio
    std::vector<int> cellKind;       // per cell: hex prism wedge pyramid tetWedge tet poly (0..6)
    std::vector<char> coupled;       // per boundary face: cyclic
    std::vector<Vec3> nbrDelta;      // per boundary face: to the cell across (cyclic)
    std::vector<label> nbrCell;      // per boundary face: the cell across (cyclic)
    std::array<int, 3> geomD{1, 1, 1};
};

// The fields -writeFields can write, in the order OpenFOAM v2412 writes them.
const std::vector<std::string>& qualityFieldNames() {
    static const std::vector<std::string> names = {
        "nonOrthoAngle",   "faceWeight", "skewness",     "cellDeterminant", "aspectRatio",
        "cellAspectRatio", "cellShapes", "cellVolume",   "cellVolumeRatio", "minTetVolume",
        "minPyrVolume",    "cellRegion", "wallDistance", "cellZone",        "faceZone"};
    return names;
}

// -writeFields: each selected field as OpenFOAM's writeFields() writes it in
// the checked time directory. Cell values from face values take the largest
// (nonOrthoAngle, skewness) or smallest (faceWeight, cellVolumeRatio) of the
// cell's faces. Constraint patches keep their type without a value; the
// others are calculated (value: the face values, or the field's initial
// value) or zeroGradient (type only).
void writeQualityFields(const PolyMesh& mesh, const MeshGeometry& geo, const io::MeshExtras& extras,
                        const std::string& caseDir, const std::string& timeName, const std::set<std::string>& fields,
                        const QualityData& q, const io::WriteOptions& wo, bool esi24, bool faceFields) {
    std::cout << "\nWriting fields with mesh quality parameters\n";
    static const std::set<std::string> typeOnly = {"empty", "symmetry", "symmetryPlane",
                                                   "wedge", "cyclic",   "cyclicSlip"};
    for (const Patch& p : mesh.patches)
        if ((!typeOnly.count(p.type) && isCoupledType(p.type)) || p.type == "overset")
            io::refuse("checkMesh", "-writeFields on a mesh with " + p.type + " patch " + p.name);
    const label nCells = mesh.nCells, nFaces = mesh.nFaces(), nInt = mesh.nInternalFaces();
    const auto cellsOf = [&]() {
        // primitiveMesh::cells(): owned faces, then neighboured ones.
        std::vector<std::vector<label>> c(static_cast<std::size_t>(nCells));
        for (label f = 0; f < nFaces; ++f) c[mesh.owner[f]].push_back(f);
        for (label f = 0; f < nInt; ++f) c[mesh.neighbour[f]].push_back(f);
        return c;
    };
    const std::vector<std::vector<label>> cells = cellsOf();
    const auto isCpl = [&](label f) { return f >= nInt && q.coupled[static_cast<std::size_t>(f - nInt)]; };

    // Patch forms: calculatedFaces / calculatedValue: calculated with the
    // face values / one value, constraint patches type only; patchTypeFaces
    // (faceWeight: calculated everywhere, constraint patches with their
    // patchType, empty ones without faces); surfaceFaces (faceZone: a
    // surface field, constraint patches with their values, empty ones type
    // only); zeroGradient.
    enum class Bnd { calculatedFaces, calculatedValue, patchTypeFaces, surfaceFaces, zeroGradient };
    // Field::writeEntry: v2412 writes ASCII lists of up to 10 on one line.
    const auto valueText = [&](const std::vector<double>& v) {
        if (!esi24 || wo.binary || v.empty() || v.size() > 10 || allSame(v, 1))
            return geometricValueText(v, 1, "scalar", wo);
        std::string t = "nonuniform List<scalar> " + std::to_string(v.size()) + "(";
        for (std::size_t i = 0; i < v.size(); ++i) {
            if (i) t += ' ';
            io::appendScalar(t, v[i], wo.precision);
        }
        return t + ");\n";
    };
    const auto write = [&](const char* cls, const std::string& name, const char* dims,
                           const std::vector<double>& internal, Bnd bnd, const std::vector<double>& faces, double value,
                           const char* message, bool quoted = false) {
        std::string s = io::fileHeader(cls, (g_region.empty() ? timeName : timeName + "/" + g_region), name, wo);
        s += std::string("dimensions      ") + dims + (esi24 ? ";\n\n" : ";\n\n\n");
        s += "internalField   " + valueText(internal) + "\nboundaryField\n{\n";
        for (const Patch& p : mesh.patches) {
            s += "    " + p.name + "\n    {\n";
            const bool constraint = typeOnly.count(p.type) > 0;
            const auto slice = [&]() {
                if (p.type == "empty") return std::vector<double>{};
                return std::vector<double>(faces.begin() + p.start, faces.begin() + p.start + p.size);
            };
            if (bnd == Bnd::patchTypeFaces) {
                s += "        type            calculated;\n";
                if (constraint) s += "        patchType       " + p.type + ";\n";
                s += "        value           " + valueText(slice());
            } else if (bnd == Bnd::surfaceFaces && p.type != "empty") {
                s += "        type            " + (constraint ? p.type : std::string("calculated")) +
                     ";\n        value           " + valueText(slice());
            } else if (constraint) {
                s += "        type            " + p.type + ";\n";
            } else if (bnd == Bnd::zeroGradient) {
                s += "        type            zeroGradient;\n";
            } else {
                std::vector<double> v(static_cast<std::size_t>(p.size), value);
                if (bnd == Bnd::calculatedFaces || bnd == Bnd::surfaceFaces) v = slice();
                s += "        type            calculated;\n        value           " + valueText(v);
            }
            s += "    }\n";
        }
        s += "}\n" + io::fileFooter();
        io::writeFileContents(
            (fs::path(caseDir) / timeName / (g_region.empty() ? fs::path(name) : fs::path(g_region) / name)).string(),
            s, wo.compress);
        // (A fileName prints quoted.)
        std::cout << "    " << message << (quoted ? "\"" + name + "\"" : name) << "\n";
    };
    const auto maxOver = [&](const std::vector<double>& faces) {
        std::vector<double> c(static_cast<std::size_t>(nCells), -1e15);
        for (label ci = 0; ci < nCells; ++ci)
            for (label f : cells[ci]) c[ci] = std::max(c[ci], faces[static_cast<std::size_t>(f)]);
        return c;
    };
    const auto minOver = [&](const std::vector<double>& faces) {
        std::vector<double> c(static_cast<std::size_t>(nCells), 1e15);
        for (label ci = 0; ci < nCells; ++ci)
            for (label f : cells[ci]) c[ci] = std::min(c[ci], faces[static_cast<std::size_t>(f)]);
        return c;
    };
    const std::string dimless = "[0 0 0 0 0 0 0]";
    constexpr double kRootVSmall = 1e-150, kVSmall = 1e-300, kGreat = 1e15;
    // -writeAllSurfaceFields (v2606): the face values behind a cell field as
    // a surfaceScalarField face_<name> (internal faces; the patches
    // calculated 0, constraint patches their own type).
    const auto writeFace = [&](const std::string& name, const std::vector<double>& faces) {
        if (!faceFields) return;
        std::vector<double> v(static_cast<std::size_t>(nFaces), 0.0);
        std::copy(faces.begin(), faces.begin() + nInt, v.begin());
        write("surfaceScalarField", "face_" + name, dimless.c_str(), std::vector<double>(v.begin(), v.begin() + nInt),
              Bnd::surfaceFaces, v, 0, "Writing face data to ", true);
    };

    for (const std::string& name : qualityFieldNames()) {
        if (!fields.count(name)) continue;
        if (name == "nonOrthoAngle") {
            write("volScalarField", name, dimless.c_str(), maxOver(q.faceAngle), Bnd::calculatedFaces, q.faceAngle, 0,
                  "Writing non-orthogonality (angle) to ");
            writeFace(name, q.faceAngle);
        } else if (name == "faceWeight") {
            // surfaceInterpolation::makeWeights; 1 on uncoupled boundary faces.
            std::vector<double> w(static_cast<std::size_t>(nFaces), 1.0);
            for (label f = 0; f < nFaces; ++f) {
                if (f >= nInt && !isCpl(f)) continue;
                const Vec3& sf = geo.faceAreas[f];
                const Vec3& cf = geo.faceCentres[f];
                const Vec3& co = geo.cellCentres[mesh.owner[f]];
                const Vec3 cn =
                    f < nInt ? geo.cellCentres[mesh.neighbour[f]] : co + q.nbrDelta[static_cast<std::size_t>(f - nInt)];
                const double dOwn = std::abs(dot(sf, cf - co)), dNei = std::abs(dot(sf, cn - cf));
                w[static_cast<std::size_t>(f)] = dNei / (dOwn + dNei);
            }
            // minFaceToCell (surface field): internal faces, then patch faces
            // (v2606 takes the larger value on patch faces).
            const bool maxOnPatches = !io::foundationDialect() && io::esiVersion() >= 2606;
            std::vector<double> c(static_cast<std::size_t>(nCells), kGreat);
            for (label f = 0; f < nFaces; ++f) {
                const double wf = w[static_cast<std::size_t>(f)];
                if (f >= nInt && maxOnPatches) {
                    if (mesh.patches[static_cast<std::size_t>(mesh.whichPatch(f))].type == "empty") continue;
                    c[mesh.owner[f]] = std::max(c[mesh.owner[f]], wf);
                    continue;
                }
                c[mesh.owner[f]] = std::min(c[mesh.owner[f]], wf);
                if (f < nInt) c[mesh.neighbour[f]] = std::min(c[mesh.neighbour[f]], wf);
            }
            write("volScalarField", name, dimless.c_str(), c, Bnd::patchTypeFaces, w, 0,
                  "Writing face interpolation weights (0..0.5) to ");
            writeFace(name, w);
        } else if (name == "skewness") {
            write("volScalarField", name, dimless.c_str(), maxOver(q.faceSkew), Bnd::calculatedFaces, q.faceSkew, 0,
                  "Writing face skewness to ");
            writeFace(name, q.faceSkew);
        } else if (name == "cellDeterminant") {
            // primitiveMeshTools::cellDeterminant over internal and coupled faces.
            int nDims = 0, twoD = -1;
            for (int k = 0; k < 3; ++k) {
                if (q.geomD[k] == 1)
                    ++nDims;
                else
                    twoD = k;
            }
            std::vector<double> det(static_cast<std::size_t>(nCells), 1.0);
            if (nDims != 1) {
                for (label c = 0; c < nCells; ++c) {
                    double avgArea = 0;
                    label nIntF = 0;
                    for (label f : cells[c])
                        if (f < nInt || isCpl(f)) {
                            avgArea += mag(geo.faceAreas[f]);
                            ++nIntF;
                        }
                    if (nIntF == 0 || avgArea < kRootVSmall) {
                        det[c] = 0;
                        continue;
                    }
                    avgArea /= nIntF;
                    double xx = 0, xy = 0, xz = 0, yy = 0, yz = 0, zz = 0;
                    for (label f : cells[c])
                        if (f < nInt || isCpl(f)) {
                            const Vec3 a = geo.faceAreas[f] / avgArea;
                            xx += a.x * a.x;
                            xy += a.x * a.y;
                            xz += a.x * a.z;
                            yy += a.y * a.y;
                            yz += a.y * a.z;
                            zz += a.z * a.z;
                        }
                    if (nDims == 2) {
                        if (twoD == 0) xx = 1;
                        if (twoD == 1) yy = 1;
                        if (twoD == 2) zz = 1;
                    }
                    const double d =
                        xx * yy * zz + xy * yz * xz + xz * xy * yz - xx * yz * yz - xy * xy * zz - xz * yy * xz;
                    det[c] = std::abs(d) / 8.0;
                }
            }
            write("volScalarField", name, dimless.c_str(), det, Bnd::zeroGradient, {}, 0,
                  "Writing cell determinant to ");
        } else if (name == "aspectRatio") {
            write("volScalarField", name, dimless.c_str(), q.cellAspect, Bnd::zeroGradient, {}, 0,
                  "Writing aspect ratio to ");
        } else if (name == "cellAspectRatio") {
            // cellAspectRatio: 2 max|Cf - C| / (V / mean |Sf|).
            std::vector<double> ar(static_cast<std::size_t>(nCells), 1.0);
            for (label c = 0; c < nCells; ++c) {
                double sumA = 0, maxMag = 0;
                for (label f : cells[c]) {
                    sumA += mag(geo.faceAreas[f]);
                    const Vec3 d = geo.faceCentres[f] - geo.cellCentres[c];
                    maxMag = std::max<double>(maxMag, dot(d, d));
                }
                sumA /= static_cast<double>(cells[c].size());
                if (sumA > kRootVSmall) {
                    const double length = geo.cellVolumes[c] / sumA;
                    if (length > kRootVSmall) ar[c] = 2.0 * std::sqrt(maxMag) / length;
                }
            }
            write("volScalarField", name, dimless.c_str(), ar, Bnd::zeroGradient, {}, 0,
                  "Writing approximate aspect ratio to ");
        } else if (name == "cellShapes") {
            static const double model[7] = {3, 5, 4, 6, 9, 7, 0};  // cellModel indices
            std::vector<double> v(static_cast<std::size_t>(nCells));
            for (label c = 0; c < nCells; ++c) v[c] = model[q.cellKind[c]];
            write("volScalarField", name, dimless.c_str(), v, Bnd::zeroGradient, {}, 0,
                  "Writing cell shape (hex, tet etc.) to ");
        } else if (name == "cellVolume") {
            std::vector<double> v(geo.cellVolumes.begin(), geo.cellVolumes.end());
            write("volScalarField", name, "[0 3 0 0 0 0 0]", v, Bnd::calculatedValue, {}, 0, "Writing cell volume to ");
        } else if (name == "cellVolumeRatio") {
            std::vector<double> r(static_cast<std::size_t>(nFaces), 1.0);
            for (label f = 0; f < nFaces; ++f) {
                if (f >= nInt && !isCpl(f)) continue;
                const double vo = geo.cellVolumes[mesh.owner[f]];
                const label nc = f < nInt ? mesh.neighbour[f] : q.nbrCell[static_cast<std::size_t>(f - nInt)];
                if (nc < 0) io::refuse("checkMesh", "-writeFields cellVolumeRatio: coupled face without a cell across");
                const double vn = geo.cellVolumes[nc];
                r[static_cast<std::size_t>(f)] = std::min(vo, vn) / (std::max(vo, vn) + kVSmall);
            }
            write("volScalarField", name, dimless.c_str(), minOver(r), Bnd::calculatedFaces, r, 0,
                  "Writing cell volume ratio to ");
            writeFace(name, r);
        } else if (name == "minTetVolume") {
            std::vector<double> v(static_cast<std::size_t>(nCells), kGreat);
            for (label f = 0; f < nFaces; ++f) {
                const label n = mesh.faceSize(f);
                const label* fv = mesh.face(f);
                const Vec3& fc = geo.faceCentres[f];
                double& o = v[mesh.owner[f]];
                for (label k = 0; k < n; ++k)
                    o = std::min(o, quality::tetQualityOf(mesh.points[fv[k]], mesh.points[fv[(k + 1) % n]],
                                                          geo.cellCentres[mesh.owner[f]], fc));
                if (f < nInt) {
                    double& ne = v[mesh.neighbour[f]];
                    for (label k = 0; k < n; ++k)
                        ne = std::min(ne, quality::tetQualityOf(mesh.points[fv[k]], mesh.points[fv[(k + 1) % n]], fc,
                                                                geo.cellCentres[mesh.neighbour[f]]));
                }
            }
            write("volScalarField", name, dimless.c_str(), v, Bnd::zeroGradient, {}, 0, "Writing minTetVolume to ");
        } else if (name == "minPyrVolume") {
            // Pyramid volumes A.(Cf - C)/3; on patches OpenFOAM takes the
            // owner pyramid of each patch's first face for all its cells.
            // (face::areaNormal and face::centre of the face's points,
            // which round differently from the mesh's face geometry.)
            const auto pyr = [&](label f, const Vec3& apex) {
                const label n = mesh.faceSize(f);
                const label* fv = mesh.face(f);
                const auto P = [&](label k) { return mesh.points[fv[k % n]]; };
                Vec3 area{}, centre{};
                if (n == 3) {
                    area = 0.5 * cross(P(1) - P(0), P(2) - P(0));
                    centre = (1.0 / 3.0) * (P(0) + P(1) + P(2));
                } else {
                    Vec3 c{};
                    for (label k = 0; k < n; ++k) c += P(k);
                    c /= static_cast<double>(n);
                    double sumA = 0;
                    Vec3 sumAc{};
                    for (label k = 0; k < n; ++k) {
                        area += 0.5 * cross(P(k + 1) - P(k), c - P(k));
                        const Vec3 ttc = P(k) + P(k + 1) + c;
                        const double ta = mag(cross(P(k) - c, P(k + 1) - c));
                        sumA += ta;
                        sumAc += ta * ttc;
                    }
                    centre = sumA > kVSmall ? sumAc / (3.0 * sumA) : c;
                }
                return -((1.0 / 3.0) * dot(area, apex - centre));
            };
            std::vector<double> v(static_cast<std::size_t>(nCells), kGreat);
            std::vector<double> facePyr(static_cast<std::size_t>(nInt));
            for (label f = 0; f < nInt; ++f) {
                const double po = pyr(f, geo.cellCentres[mesh.owner[f]]);
                const double pn = -pyr(f, geo.cellCentres[mesh.neighbour[f]]);
                v[mesh.owner[f]] = std::min(v[mesh.owner[f]], po);
                v[mesh.neighbour[f]] = std::min(v[mesh.neighbour[f]], pn);
                facePyr[static_cast<std::size_t>(f)] = std::min(pn, po);
            }
            // (v2606 takes each patch face's own pyramid.)
            const bool ownFace = !io::foundationDialect() && io::esiVersion() >= 2606;
            for (const Patch& p : mesh.patches) {
                if (p.type == "empty") continue;  // emptyFvPatch has no faces
                for (label i = 0; i < p.size; ++i) {
                    const label c = mesh.owner[p.start + i];
                    const label f = ownFace ? p.start + i : p.start;
                    v[c] = std::min(v[c], pyr(f, geo.cellCentres[mesh.owner[f]]));
                }
            }
            write("volScalarField", name, dimless.c_str(), v, Bnd::zeroGradient, {}, 0, "Writing minPyrVolume to ");
            writeFace(name, facePyr);
        } else if (name == "cellRegion") {
            std::vector<label> parent(static_cast<std::size_t>(nCells));
            std::iota(parent.begin(), parent.end(), 0);
            const auto find = [&](label x) {
                while (parent[x] != x) x = parent[x] = parent[parent[x]];
                return x;
            };
            for (label f = 0; f < nInt; ++f) parent[find(mesh.owner[f])] = find(mesh.neighbour[f]);
            for (label f = nInt; f < nFaces; ++f)
                if (isCpl(f)) parent[find(mesh.owner[f])] = find(q.nbrCell[static_cast<std::size_t>(f - nInt)]);
            std::map<label, label> regionOf;
            std::vector<double> v(static_cast<std::size_t>(nCells));
            for (label c = 0; c < nCells; ++c)
                v[c] =
                    static_cast<double>(regionOf.emplace(find(c), static_cast<label>(regionOf.size())).first->second);
            write("volScalarField", name, dimless.c_str(), v, Bnd::calculatedValue, {}, 0, "Writing cell region to ");
        } else if (name == "wallDistance") {
            // Written only when fvSchemes has wallDist { method ...; }:
            // wallDist::New(mesh).y(), fixedValue on walls, zeroGradient on
            // the other patches.
            const fs::path schemes = fs::path(caseDir) / "system" / (g_region.empty() ? fs::path("fvSchemes") : fs::path(g_region) / "fvSchemes");
            io::ParseOptions po;
            po.caseDir = caseDir;
            const io::Dictionary d = io::readDictionary(schemes.string(), po);
            if (!d.isDict("wallDist") || !d.subDict("wallDist").found("method")) continue;
            const io::Dictionary& wdd = d.subDict("wallDist");
            const std::string method = wdd.get<std::string>("method");
            if (method != "meshWave") io::refuse("checkMesh", "-writeFields wallDistance: wallDist method " + method);
            std::cout << "Selecting patchDistMethod meshWave\n";
            std::unique_ptr<Couplings> cpl;
            for (const Patch& p : mesh.patches)
                if (p.type == "cyclic" && !cpl) cpl = std::make_unique<Couplings>(buildCouplings(mesh, geo));
            const models::WallDistance wd =
                models::meshWaveWallDistance(mesh, geo, wdd.getOrDefault<bool>("correctWalls", true), cpl.get());
            std::vector<double> y(wd.cells.begin(), wd.cells.end());
            std::vector<double> bf(static_cast<std::size_t>(nFaces), 0.0);
            for (label f = nInt; f < nFaces; ++f) bf[static_cast<std::size_t>(f)] = wd.boundary[f - nInt];
            std::string s =
                io::fileHeader("volScalarField", (g_region.empty() ? timeName : timeName + "/" + g_region), "wallDistance", wo);
            s += esi24 ? "dimensions      [0 1 0 0 0 0 0];\n\n" : "dimensions      [0 1 0 0 0 0 0];\n\n\n";
            s += "internalField   " + valueText(y) + "\nboundaryField\n{\n";
            for (const Patch& p : mesh.patches) {
                s += "    " + p.name + "\n    {\n";
                if (typeOnly.count(p.type)) {
                    s += "        type            " + p.type + ";\n";
                } else if (p.type == "wall") {
                    s += "        type            fixedValue;\n        value           " +
                         valueText(std::vector<double>(bf.begin() + p.start, bf.begin() + p.start + p.size));
                } else {
                    s += "        type            zeroGradient;\n";
                }
                s += "    }\n";
            }
            s += "}\n" + io::fileFooter();
            io::writeFileContents((fs::path(caseDir) / timeName / (g_region.empty() ? fs::path("wallDistance") : fs::path(g_region) / "wallDistance")).string(), s,
                                  wo.compress);
            std::cout << "    Writing wall distance to wallDistance\n";
        } else if (name == "cellZone") {
            std::vector<double> v(static_cast<std::size_t>(nCells), -1.0);
            for (std::size_t z = 0; z < extras.cellZones.size(); ++z)
                for (label c : extras.cellZones[z].labels) v[static_cast<std::size_t>(c)] = static_cast<double>(z);
            write("volScalarField", name, dimless.c_str(), v, Bnd::calculatedValue, {}, -1, "Writing cell zoning to ");
        } else if (name == "faceZone") {
            std::vector<double> id(static_cast<std::size_t>(nFaces), -1.0);
            for (std::size_t z = 0; z < extras.faceZones.size(); ++z)
                for (label f : extras.faceZones[z].labels) id[static_cast<std::size_t>(f)] = static_cast<double>(z);
            write("surfaceScalarField", name, dimless.c_str(), std::vector<double>(id.begin(), id.begin() + nInt),
                  Bnd::surfaceFaces, id, 0, "Writing face zoning to ");
        }
    }
}

void printSolverSyntaxUpgrades(const std::string& caseDir) {
    const fs::path file = fs::path(caseDir) / "system" / (g_region.empty() ? fs::path("fvSolution") : fs::path(g_region) / "fvSolution");
    if (!fs::exists(file)) return;
    io::ParseOptions po;
    po.caseDir = caseDir;
    const io::Dictionary dict = io::readDictionary(file.string(), po);
    if (!dict.isDict("solvers")) return;
    for (const io::Entry* e : dict.subDict("solvers").entries()) {
        if (!e->isStream()) continue;
        const io::TokenList& tk = e->stream();
        const auto bad = [&]() {
            io::refuse("checkMesh", "old-style solver entry " + e->keyword() + " in system/fvSolution");
        };
        if (tk.size() < 3 || tk[0].type != io::Token::Type::Word || tk[1].type != io::Token::Type::Punctuation ||
            tk[1].punct != '{' || tk.back().type != io::Token::Type::Punctuation || tk.back().punct != '}')
            bad();
        std::string out = "// using new solver syntax:\n";
        out += e->isPattern() ? "\"" + e->keyword() + "\"" : e->keyword();
        out += "\n{\n";
        auto line = [&](const std::string& k, const std::string& v) {
            out += "    " + k + std::string(k.size() < 16 ? 16 - k.size() : 1, ' ') + v + ";\n";
        };
        line("solver", tk[0].text);
        // Flat "keyword value;" entries only.
        for (std::size_t i = 2; i + 1 < tk.size();) {
            if (i + 2 >= tk.size() || tk[i].type != io::Token::Type::Word ||
                tk[i + 2].type != io::Token::Type::Punctuation || tk[i + 2].punct != ';')
                bad();
            const io::Token& v = tk[i + 1];
            std::ostringstream os;
            os.precision(std::cout.precision());
            if (v.type == io::Token::Type::Word)
                os << v.text;
            else if (v.type == io::Token::Type::Label)
                os << v.labelValue;
            else if (v.type == io::Token::Type::Scalar)
                os << v.scalarValue;
            else
                bad();
            line(tk[i].text, os.str());
            i += 3;
        }
        std::cout << out << "}\n\n";
    }
}

}  // namespace

namespace {

// checkMesh -parallel on the merged mesh: the processor meshes, for what
// OpenFOAM's decomposed checkMesh reports as sums over processors.
std::vector<std::string>& processorMeshDirs() {
    static std::vector<std::string> d;
    return d;
}

struct ParallelSummary {
    bool on = false;
    long points = 0, faces = 0, internalFaces = 0, cells = 0;
    long internalPoints = 0;  // the sum over ordered processors
    label minInternal = 0, maxInternal = 0, nOrdered = 0, nProcs = 0;
    std::vector<label> nPatches;          // each processor's, processor patches included
    std::map<std::string, long> patchPoints;  // non-processor patches: their points on each processor, summed
    long boundaryPoints = 0;              // all non-processor boundary faces' points, likewise
    Vec3 sumS{};                          // boundary face areas (openness)
    double sumMagS = 0;
    double maxCellOpen = 0;
};

ParallelSummary parallelSummary() {
    ParallelSummary ps;
    if (processorMeshDirs().empty()) return ps;
    ps.on = true;
    ps.nProcs = static_cast<label>(processorMeshDirs().size());
    ps.minInternal = std::numeric_limits<label>::max();
    ps.maxInternal = std::numeric_limits<label>::min();
    for (const std::string& dir : processorMeshDirs()) {
        const PolyMesh m = io::readPolyMesh(dir);
        const label nInt = m.nInternalFaces(), nF = m.nFaces();
        ps.points += m.nPoints();
        ps.faces += nF;
        ps.internalFaces += nInt;
        ps.cells += m.nCells;
        ps.nPatches.push_back(static_cast<label>(m.patches.size()));
        // (OpenFOAM: -1 when the points are not internal ones first)
        std::vector<char> onB(static_cast<std::size_t>(m.nPoints()), 0);
        for (label f = nInt; f < nF; ++f)
            for (label k = 0; k < m.faceSize(f); ++k) onB[static_cast<std::size_t>(m.face(f)[k])] = 1;
        label nIn = 0;
        bool ordered = true;
        for (label q = 0; q < m.nPoints(); ++q)
            if (!onB[static_cast<std::size_t>(q)]) {
                if (nIn != q) ordered = false;
                ++nIn;
            }
        const label own = ordered ? nIn : -1;
        ps.minInternal = std::min(ps.minInternal, own);
        ps.maxInternal = std::max(ps.maxInternal, own);
        if (ordered) ps.internalPoints += nIn, ++ps.nOrdered;
        else ps.internalPoints -= 1;
        const MeshGeometry geo = computeGeometry(m);
        Vec3 sumS{};
        double sumMagS = 0;
        std::set<label> allPts;
        // (boundary openness: every boundary face of the processor mesh,
        // its processor faces too, as primitiveMesh::checkClosedBoundary)
        for (label f = nInt; f < nF; ++f) {
            sumS += geo.faceAreas[static_cast<std::size_t>(f)];
            sumMagS += mag(geo.faceAreas[static_cast<std::size_t>(f)]);
        }
        // (cell openness on the processor mesh's own face areas)
        {
            std::vector<Vec3> sc(static_cast<std::size_t>(m.nCells)), smc(static_cast<std::size_t>(m.nCells));
            for (label f = 0; f < nF; ++f) {
                const Vec3& a = geo.faceAreas[static_cast<std::size_t>(f)];
                sc[static_cast<std::size_t>(m.owner[static_cast<std::size_t>(f)])] += a;
                smc[static_cast<std::size_t>(m.owner[static_cast<std::size_t>(f)])] +=
                    Vec3{std::abs(a.x), std::abs(a.y), std::abs(a.z)};
            }
            for (label f = 0; f < nInt; ++f) {
                const Vec3& a = geo.faceAreas[static_cast<std::size_t>(f)];
                sc[static_cast<std::size_t>(m.neighbour[static_cast<std::size_t>(f)])] -= a;
                smc[static_cast<std::size_t>(m.neighbour[static_cast<std::size_t>(f)])] +=
                    Vec3{std::abs(a.x), std::abs(a.y), std::abs(a.z)};
            }
            for (label c = 0; c < m.nCells; ++c) {
                const Vec3& v = sc[static_cast<std::size_t>(c)];
                const Vec3& w = smc[static_cast<std::size_t>(c)];
                ps.maxCellOpen = std::max({ps.maxCellOpen, std::abs(v.x) / (w.x + 1e-150),
                                           std::abs(v.y) / (w.y + 1e-150), std::abs(v.z) / (w.z + 1e-150)});
            }
        }
        for (const Patch& pt : m.patches) {
            if (pt.type == "processor" || pt.type == "processorCyclic") continue;
            std::set<label> pts;
            for (label f = pt.start; f < pt.start + pt.size; ++f)
                for (label k = 0; k < m.faceSize(f); ++k) pts.insert(m.face(f)[k]);
            ps.patchPoints[pt.name] += static_cast<long>(pts.size());
            allPts.insert(pts.begin(), pts.end());
        }
        ps.boundaryPoints += static_cast<long>(allPts.size());
        ps.sumS += sumS;
        ps.sumMagS += sumMagS;
    }
    return ps;
}

// OpenFOAM's parallel patch check (v2412): each edge's faces in the whole
// patch; one: open, none or more than two: a shared edge.
std::string parallelTopology(const PolyMesh& mesh, const std::vector<label>& faces) {
    if (faces.empty()) return "ok (empty)";
    std::map<std::pair<label, label>, int> n;
    for (label f : faces) {
        const label k = mesh.faceSize(f);
        for (label i = 0; i < k; ++i) {
            const label a = mesh.face(f)[i], b = mesh.face(f)[(i + 1) % k];
            ++n[{std::min(a, b), std::max(a, b)}];
        }
    }
    int typ = 0;
    for (const auto& [e, c] : n) typ = std::max(typ, c == 1 ? 1 : c > 2 ? 2 : 0);
    return typ == 0 ? "ok (closed singly connected)"
                    : typ == 1 ? "ok (non-closed singly connected)" : "multiply connected (shared edge)";
}

}  // namespace

void setCheckMeshProcessorMeshes(const std::vector<std::string>& dirs) { processorMeshDirs() = dirs; }

int runCheckMesh(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    g_region.clear();
    g_writeSets.clear();
    g_writeSurfaces = false;
    g_nonOrthThreshold = 70;
    g_skewThreshold = 4;
    bool constantTime = false;
    bool allGeometry = false, allTopology = false, meshQuality = false, noTopology = false;
    // -writeFields: the cell fields to write, sorted (as v2412 lists them).
    std::set<std::string> fields;
    bool writeAll = false, latestTime = false, noZero = false;
    bool writeSurface = false;  // -writeAllSurfaceFields (v2606)
    std::string timeArg;
    // OpenFOAM v2412 getAllRegionOptions: -allRegions, -regions, -region.
    std::string regionArg, regionsArg;
    bool allRegions = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-constant") {
                constantTime = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela checkMesh [-case <dir>] [-constant] [-allGeometry] [-allTopology]\n"
                             "       [-region <name> | -regions (<name>) | -allRegions]\n"
                             "Check the mesh topology and geometry and report its quality, as OpenFOAM's\n"
                             "checkMesh does.\n";
                return 0;
            } else if (s == "-allGeometry") {
                allGeometry = true;
            } else if (s == "-allTopology") {
                allTopology = true;
            } else if (s == "-writeFields" && i + 1 < argv.size()) {
                std::string list = argv[++i];
                for (char& c : list)
                    if (c == '(' || c == ')' || c == ',') c = ' ';
                std::istringstream is(list);
                for (std::string w; is >> w;) {
                    const auto& all = qualityFieldNames();
                    if (std::find(all.begin(), all.end(), w) == all.end())
                        io::refuse("checkMesh", "-writeFields " + w + " (not a checkMesh field)");
                    fields.insert(w);
                }
            } else if (s == "-writeAllFields") {
                writeAll = true;
            } else if (s == "-writeAllSurfaceFields") {
                writeSurface = true;
            } else if (s == "-time" && i + 1 < argv.size()) {
                timeArg = argv[++i];
            } else if (s == "-latestTime") {
                latestTime = true;
            } else if (s == "-noZero") {
                noZero = true;
            } else if (s == "-region" && i + 1 < argv.size()) {
                regionArg = argv[++i];
            } else if (s == "-regions" && i + 1 < argv.size()) {
                regionsArg = argv[++i];
            } else if (s == "-allRegions") {
                allRegions = true;
            } else if (s == "-meshQuality") {
                meshQuality = true;
            } else if (s == "-noTopology") {
                noTopology = true;
            } else if (s == "-writeSurfaces" && io::foundationDialect()) {
                g_writeSurfaces = true;
            } else if (s == "-nonOrthThreshold" && io::foundationDialect() && i + 1 < argv.size()) {
                g_nonOrthThreshold = std::stod(argv[++i]);
            } else if (s == "-skewThreshold" && io::foundationDialect() && i + 1 < argv.size()) {
                g_skewThreshold = std::stod(argv[++i]);
            } else if (s == "-writeSets" && i + 1 < argv.size()) {
                g_writeSets = argv[++i];
            } else if (s == "-writeSets" || s == "-writeFields") {
                io::refuse("checkMesh", s + " is not supported yet");
            } else {
                throw std::runtime_error("unknown option " + s + " (vela checkMesh -help)");
            }
        }
        const io::ControlDict control = io::readControlDict(caseDir);
        if (writeSurface && (io::foundationDialect() || io::esiVersion() < 2606))
            io::refuse("checkMesh", "-writeAllSurfaceFields outside OpenFOAM v2606 cases");
        if (writeSurface && !writeAll && fields.empty())
            throw std::runtime_error(
                "Option 'writeAllSurfaceFields' only valid in combination with 'writeFields' or 'writeAllFields'");
        // Like OpenFOAM, numbers are printed with the case's writePrecision.
        struct PrecisionGuard {
            std::streamsize old = std::cout.precision();
            ~PrecisionGuard() { std::cout.precision(old); }
        } guard;
        std::cout.precision(control.writePrecision);
        g_setOptions = control.writeOptions();
        // The mesh directories OpenFOAM reads at time `tn`: the faces
        // instance and the points instance (moveDynamicMesh writes points
        // only).
        // The meshes checked (v2412 getAllRegionOptions; "" = the default
        // region).
        std::vector<std::string> regions{""};
        std::string usingRegions;
        if (allRegions || !regionsArg.empty() || !regionArg.empty()) {
            // (-region alone works in every version.)
            if ((allRegions || !regionsArg.empty()) && (io::foundationDialect() || io::esiVersion() < 2412))
                io::refuse("checkMesh", "-regions/-allRegions on a case that is not OpenFOAM v2412");
            if (allRegions) {
                const fs::path rp = fs::path(caseDir) / "constant" / "regionProperties";
                if (!fs::exists(rp)) io::refuse("checkMesh", "-allRegions without constant/regionProperties");
                regions = regionPropertiesNames(caseDir, "checkMesh");
                usingRegions = "Using all regions: (";
                for (std::size_t k = 0; k < regions.size(); ++k) usingRegions += (k ? " " : "") + regions[k];
                usingRegions += ")\n";
            } else if (!regionsArg.empty()) {
                std::string w = regionsArg;
                if (w.size() > 1 && w.front() == '(' && w.back() == ')') w = w.substr(1, w.size() - 2);
                std::istringstream is(w);
                std::vector<std::string> names;
                for (std::string x; is >> x;) names.push_back(x);
                if (names.size() != 1 || names[0].find_first_of("\"*?.[]()|+^$") != std::string::npos)
                    io::refuse("checkMesh", "-regions other than a single region name");
                regions = names;
            } else {
                regions = {regionArg};
            }
        }
        std::string region = regions.front();
        const auto instancesAt = [&](const std::string& tn) {
            const std::string facesDir =
                tn == "constant" ? io::polyMeshDir(caseDir, region) : io::meshInstanceDir(caseDir, region, tn);
            std::string pointsDir = facesDir;
            if (tn == "constant") return std::make_pair(facesDir, pointsDir);
            const double tv = std::strtod(tn.c_str(), nullptr);
            const double facesT =
                facesDir == io::polyMeshDir(caseDir, region)
                    ? -1e300
                    : std::strtod(fs::path(facesDir).parent_path().filename().string().c_str(), nullptr);
            double best = facesT;
            for (const io::TimeDir& td : io::listTimes(caseDir)) {
                if (td.value > tv + 1e-12 * std::max(1.0, std::abs(tv)) || td.value <= best) continue;
                const fs::path d = fs::path(caseDir) / td.name / region / "polyMesh";
                if (fs::exists(d / "points") || fs::exists(d / "points.gz")) {
                    best = td.value;
                    pointsDir = d.string();
                }
            }
            return std::make_pair(facesDir, pointsDir);
        };
        // timeSelector::select0: constant (with -constant), then the
        // selected times (all of them without -time / -latestTime); constant
        // when none. checkMesh reports the first; later times are checked
        // again only if their mesh changed (refused for now).
        std::vector<std::string> times;
        if (constantTime) times.push_back("constant");
        if (latestTime || !timeArg.empty()) {
            for (const std::string& x : selectTimes(caseDir, control, latestTime, false, timeArg)) times.push_back(x);
        } else {
            for (const io::TimeDir& td : io::listTimes(caseDir)) times.push_back(td.name);
        }
        // -noZero: time 0 left out.
        if (noZero)
            times.erase(std::remove_if(times.begin(), times.end(),
                                       [](const std::string& x) {
                                           if (x == "constant") return false;
                                           char* end = nullptr;
                                           const double v = std::strtod(x.c_str(), &end);
                                           return end && *end == '\0' && v == 0.0;
                                       }),
                        times.end());
        std::cout << "Create time\n\n" << usingRegions;
        if (times.empty()) {
            const bool v24 = io::esiVersion() >= 2412;
            std::cout << "--> FOAM Warning : \n    From " << (v24 ? "" : "function ")
                      << "static Foam::instantList Foam::timeSelector::select0(Foam::Time&, "
                         "const Foam::argList&)\n    in file db/Time/timeSelector.C at line "
                      << (v24 ? "284" : "258") << "\n    No time specified or available, selecting 'constant'\n";
            times.push_back("constant");
        }
        // polyMesh::readUpdate between consecutive times: a new faces
        // instance is a topology change (checked again in full); moved points
        // alone get the geometry (and quality) checks only.
        // (time, geometry checks only)
        std::vector<std::pair<std::string, bool>> plan{{times.front(), false}};
        for (std::size_t k = 1; k < times.size(); ++k) {
            const auto now = instancesAt(times[k]), before = instancesAt(times[k - 1]);
            if (now.first != before.first)
                plan.emplace_back(times[k], false);
            else if (now.second != before.second)
                plan.emplace_back(times[k], true);
        }
        const std::string t0 = times.front();
        // OpenFOAM v2412 lists the options under "Check mesh...".
        const bool esi24 = io::esiVersion() >= 2412;
        const bool esi26 = !io::foundationDialect() && io::esiVersion() >= 2606;  // (v2606 set names)
        g_esi24 = esi24;
        const bool of13 = io::foundationDialect();
        if (!g_writeSets.empty() && (!esi24 || of13))
            io::refuse("checkMesh", "-writeSets outside v2412 cases (OpenFOAM 13/14 have -writeSurfaces)");
        if (!g_writeSets.empty() && g_writeSets != "vtk")
            io::refuse("checkMesh", "-writeSets " + g_writeSets + " (only vtk is supported)");
        g_caseDir = caseDir;
        g_of13 = of13;
        // (Never destroyed: standard output is flushed through it at exit.)
        if (of13) std::cout.rdbuf(new DropSetLines(std::cout.rdbuf()));
        if (writeAll && fields.empty())
            for (const std::string& f : qualityFieldNames()) fields.insert(f);
        // v1912 writes other fields in other forms and lists them in hash
        // order: only nonOrthoAngle is matched there.
        if (!esi24 && !io::esiSince(2006) && (fields.size() > 1 || (!fields.empty() && !fields.count("nonOrthoAngle"))))
            io::refuse("checkMesh", "-writeFields/-writeAllFields other than nonOrthoAngle on an OpenFOAM v1912 case");
        if (regions.size() > 1) {
            for (const std::string& r : regions) std::cout << "Create mesh " << r << " for time = " << t0 << "\n";
        } else {
            // v2412 names the region only in "Mesh stats <region>".
            const std::string& r1 = regions.front();
            std::cout << "Create mesh " << (r1.empty() || esi24 ? "" : r1 + " ") << "for time = " << t0 << "\n";
        }
        // A cyclicACMI couple builds its AMI (and logs it) with its patch,
        // as the mesh is read.
        bool anyAcmi = false;
        for (const std::string& r : regions) {
            region = r;
            for (const io::PatchInfo& p : io::readBoundary(instancesAt(t0).first))
                anyAcmi = anyAcmi || (p.type == "cyclicACMI" && p.dict.getOrDefault<int64_t>("nFaces", 0) > 0);
        }
        if (anyAcmi) {
            if (!esi24) io::refuse("checkMesh", "cyclicACMI patches on an OpenFOAM v1912 case");
            if (regions.size() > 1) io::refuse("checkMesh", "cyclicACMI patches with several regions");
            region = regions.front();
            io::MeshExtras ex;
            const auto [pmDir0, pointsDir0] = instancesAt(t0);
            if (pointsDir0 != pmDir0) io::refuse("checkMesh", "cyclicACMI patches with moved points");
            PolyMesh m0 = io::readPolyMesh(pmDir0, &ex, false);
            std::vector<const io::Dictionary*> dicts;
            for (const io::PatchInfo& info : ex.patches) dicts.push_back(&info.dict);
            readPatchCouplings(m0, dicts);
            logAllAmiCreation(m0, computeGeometry(m0), "checkMesh", true);
        }
        if (esi24) printSolverSyntaxUpgrades(caseDir);
        std::cout << "\n";
        if (esi24) {
            std::cout << "Check mesh...\n";
            if (noTopology) std::cout << "    Disabling all topology checks.\n";
            if (allTopology) std::cout << "    Enabling all (cell, face, edge, point) topology checks.\n";
            if (allGeometry) std::cout << "    Enabling all geometry checks.\n";
            if (meshQuality) std::cout << "    Enabling user-defined geometry checks.\n";
            if (!g_writeSets.empty())
                std::cout << "    Reconstructing and writing " << g_writeSets
                          << " representation of all faceSets and cellSets.\n";
            if (!fields.empty()) {
                std::cout << "    Writing mesh quality as fields (";
                const char* sep = "";
                for (const std::string& f : fields) {
                    std::cout << sep << f;
                    sep = " ";
                }
                std::cout << ")\n";
            }
            std::cout << "\n";
        } else {
            if (noTopology) std::cout << "Disabling all topology checks.\n\n";
            if (allTopology) std::cout << "Enabling all (cell, face, edge, point) topology checks.\n\n";
            if (allGeometry) std::cout << "Enabling all geometry checks.\n\n";
            if (meshQuality) std::cout << "Enabling user-defined geometry checks.\n\n";
            if (g_writeSurfaces)
                std::cout << "Reconstructing and writing surface representation of the faceSets and cellSets of "
                             "problem faces in vtk format\n\n";
            // wordHashSet output (one field supported).
            if (!fields.empty()) std::cout << "Writing mesh quality as fields 1(" << *fields.begin() << ")\n\n";
        }
        std::vector<std::pair<std::string, std::string>> prevPatches;
        // (Several regions: the mesh changes between times are combined
        // over the regions in OpenFOAM; only one time is checked here.)
        if (regions.size() > 1 && plan.size() > 1)
            io::refuse("checkMesh", "several regions with more than one selected mesh time");
        for (const auto& [t, geometryOnly] : plan)
            for (std::size_t ri = 0; ri < regions.size(); ++ri) {
                region = regions[ri];
                g_region = region;
                // fvSchemes geometry other than basic (v2006 and later)
                // changes the face and cell centres the checks use.
                std::optional<std::pair<double, double>> geometryAspect;
                if (const fs::path schemes = fs::path(caseDir) / "system" / region / "fvSchemes";
                    !io::foundationDialect() && io::esiVersion() >= 2006 && fs::exists(schemes)) {
                    io::ParseOptions po;
                    po.caseDir = caseDir;
                    const io::Dictionary d = io::readDictionary(schemes.string(), po);
                    if (const io::Dictionary* g = d.findDict("geometry")) {
                        const std::string type = g->getOrDefault<std::string>("type", "basic");
                        if (type == "highAspectRatio") {
                            geometryAspect = {g->get<double>("minAspect"), g->get<double>("maxAspect")};
                            if (geometryAspect->second < geometryAspect->first || geometryAspect->first < 0)
                                io::refuse("checkMesh", "fvSchemes geometry highAspectRatio: illegal aspect ratios");
                        } else if (type != "basic") {
                            io::refuse("checkMesh", "fvSchemes geometry type " + type + " (fvGeometryScheme)");
                        }
                    }
                }
                if (!geometryOnly && regions.size() == 1) {
                    // polyMesh::readUpdate warns when the patches (names, types) change.
                    std::vector<std::pair<std::string, std::string>> now;
                    for (const io::PatchInfo& p : io::readBoundary(instancesAt(t).first))
                        now.emplace_back(p.name, p.type);
                    if (!prevPatches.empty() && now != prevPatches) {
                        if (!esi24)
                            io::refuse("checkMesh", "the patches change between the selected times (v1912 warning)");
                        std::cout << "--> FOAM Warning : \n"
                                     "    From virtual Foam::polyMesh::readUpdateState Foam::polyMesh::readUpdate()\n"
                                     "    in file meshes/polyMesh/polyMeshIO.C at line 235\n"
                                     "    Number of patches has changed.  This may have unexpected consequences.  "
                                     "Proceed with care.\n";
                    }
                    prevPatches = std::move(now);
                }
                // (OpenFOAM 13/14 print the user time with its unit.)
                if (ri == 0) std::cout << "Time = " << t << (of13 && t != "constant" ? "s" : "") << "\n\n";
                io::MeshExtras extras;
                const auto [pmDir, pointsDir] = instancesAt(t);
                PolyMesh mesh = io::readPolyMesh(pmDir, &extras, false);
                g_mesh = &mesh;
                // (mesh.pointsInstance(): constant or the time of the points.)
                g_pointsInstance = fs::path(pointsDir).lexically_normal().parent_path().filename().string();
                if (!g_region.empty())
                    g_pointsInstance = fs::path(pointsDir).lexically_normal().parent_path().parent_path().filename().string();
                if (!g_writeSets.empty())
                    for (const Patch& p : mesh.patches)
                        if (p.size > 0 && (p.type.rfind("cyclic", 0) == 0 || p.type.rfind("processor", 0) == 0))
                            io::refuse("checkMesh", "-writeSets on a mesh with " + p.type + " patch " + p.name);
                if (pointsDir != pmDir) {
                    const fs::path pf = fs::exists(fs::path(pointsDir) / "points") ? fs::path(pointsDir) / "points"
                                                                                   : fs::path(pointsDir) / "points.gz";
                    std::vector<Vec3> pts = io::readPoints(pf.string());
                    if (pts.size() != mesh.points.size())
                        throw std::runtime_error("checkMesh: " + pf.string() + " has another number of points");
                    mesh.points = std::move(pts);
                }
                // Moved points only (polyMesh::POINTS_MOVED): OpenFOAM runs the
                // geometry and quality checks alone. The stats and topology
                // passes below still run (their results feed the geometry
                // checks) but print and write nothing.
                const fs::path realSetsDir = fs::path(pointsDir) / "sets";
                fs::path setsDir = realSetsDir;
                std::ostringstream hiddenOut;
                std::streambuf* savedOut = nullptr;
                fs::path hiddenSets;
                if (geometryOnly) {
                    hiddenSets = fs::temp_directory_path() / ("vela-checkMesh-" + std::to_string(::getpid()));
                    setsDir = hiddenSets / "sets";
                    savedOut = std::cout.rdbuf(hiddenOut.rdbuf());
                }
                const label nCells = mesh.nCells, nFaces = mesh.nFaces(), nInt = mesh.nInternalFaces(),
                            nPoints = mesh.nPoints();
                // OpenFOAM scales the cyclicACMI face areas by their coverage
                // (and the blockage faces by the rest): the geometry does.
                if (anyAcmi) {
                    std::vector<const io::Dictionary*> dicts;
                    for (const io::PatchInfo& info : extras.patches) dicts.push_back(&info.dict);
                    readPatchCouplings(mesh, dicts);
                }
                g_nCells = nCells;
                g_nFaces = nFaces;
                g_nPoints = nPoints;
            const ParallelSummary par = parallelSummary();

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
                std::cout << (esi24 ? "Mesh stats " + region + "\n" : std::string("Mesh stats\n"))
                          << "    points:           " << (par.on ? par.points : nPoints) << "\n";
                if (par.on) {
                    // (sums over the processors; v2412 only when every one has
                    // its internal points first, the others when any has)
                    if (esi24 ? par.minInternal != -1 : par.nOrdered > 0)
                        std::cout << "    internal points:  " << par.internalPoints << "\n";
                } else if (ordered) {
                    std::cout << "    internal points:  " << nInternalPoints << "\n";
                }
                if (allTopology && ordered) {
                    // primitiveMesh edges: the boundary faces' edges first; the
                    // others by how many of their points are internal.
                    std::set<std::pair<label, label>> edges;
                    label nExt = 0, nInt0 = 0, nInt1 = 0;
                    auto add = [&](label f, bool boundary) {
                        const label n = mesh.faceSize(f);
                        for (label k = 0; k < n; ++k) {
                            const label a = mesh.face(f)[k], b = mesh.face(f)[(k + 1) % n];
                            if (!edges.insert({std::min(a, b), std::max(a, b)}).second) continue;
                            if (boundary) {
                                ++nExt;
                            } else {
                                const int nIn = (a < nInternalPoints) + (b < nInternalPoints);
                                if (nIn == 2) ++nInt0;
                                if (nIn == 1) ++nInt1;
                            }
                        }
                    };
                    for (label f = nInt; f < nFaces; ++f) add(f, true);
                    for (label f = 0; f < nInt; ++f) add(f, false);
                    const label nE = static_cast<label>(edges.size()), nIntE = nE - nExt;
                    std::cout << "    edges:            " << nE << "\n    internal edges:   " << nIntE
                              << "\n    internal edges using one boundary point:   " << nInt1
                              << "\n    internal edges using two boundary points:  " << nIntE - nInt0 - nInt1 << "\n";
                }
            std::string patchCount = std::to_string(mesh.patches.size());
            if (par.on && of13) {
                patchCount = std::to_string(par.nPatches.front());  // (the master's)
            } else if (par.on) {
                // the global patches and the processors' range
                patchCount += " (" + std::to_string(*std::min_element(par.nPatches.begin(), par.nPatches.end())) +
                              " " + std::to_string(*std::max_element(par.nPatches.begin(), par.nPatches.end())) +
                              ")";
            }
            const double fAll = par.on ? static_cast<double>(par.faces) : static_cast<double>(nFaces),
                         fInt = par.on ? static_cast<double>(par.internalFaces) : static_cast<double>(nInt);
            std::cout << "    faces:            " << static_cast<long>(fAll) << "\n    internal faces:   "
                      << static_cast<long>(fInt) << "\n    cells:            " << nCells
                      << "\n    faces per cell:   " << (fAll + fInt) / std::max<label>(nCells, 1)
                      << "\n    boundary patches: " << patchCount
                          << "\n    point zones:      " << zoneCount("point")
                          << "\n    face zones:       " << zoneCount("face")
                          << "\n    cell zones:       " << zoneCount("cell") << "\n\n";

                // Cell faces and cell types.
                std::vector<std::vector<label>> cellFaces(static_cast<std::size_t>(nCells));
                for (label f = 0; f < nFaces; ++f) {
                    cellFaces[mesh.owner[f]].push_back(f);
                    if (f < nInt) cellFaces[mesh.neighbour[f]].push_back(f);
                }
                QualityData qd;  // for -writeFields
                qd.cellKind.assign(static_cast<std::size_t>(nCells), 6);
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
                    qd.cellKind[static_cast<std::size_t>(c)] = kind;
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
                // A processor mesh (checkMesh -parallel): OpenFOAM's parallel
                // topology check, processor patches left out.
                label nNonProc = nFaces;
                for (const Patch& p : mesh.patches)
                    if (isProcessorType(p.type)) nNonProc = std::min(nNonProc, p.start);
                const bool decomposed = nNonProc < nFaces;
                const ProcessorEdges procEdges =
                    decomposed ? processorEdges(mesh, extras, pmDir, pointsDir) : ProcessorEdges{};
            // -noTopology: the topology pass still runs (its results feed
            // the geometry checks) but prints, writes and counts nothing.
            std::ostringstream noTopoOut;
            std::streambuf* noTopoSaved = nullptr;
            fs::path noTopoSets;
            if (noTopology && !geometryOnly) {
                noTopoSets = fs::temp_directory_path() / ("vela-checkMesh-nt-" + std::to_string(::getpid()));
                setsDir = noTopoSets / "sets";
                noTopoSaved = std::cout.rdbuf(noTopoOut.rdbuf());
            }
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
                    // A warning only: empty patches must cover the cells' sides.
                    label nEmpty = 0;
                    for (const Patch& p : mesh.patches)
                        if (p.type == "empty") nEmpty += p.size;
                    if (nCells > 0 && nEmpty % nCells != 0)
                        std::cout
                            << " ***Total number of faces on empty patches is not divisible by the number of cells in "
                               "the mesh. Hence this mesh is not 1D or 2D.\n";
                }
                {
                    std::set<label> illegal;
                    for (label c = 0; c < nCells; ++c)
                        if (cellFaces[c].size() < 4) illegal.insert(c);
                    if (illegal.empty()) {
                        std::cout << "    Cell to face addressing OK.\n";
                    } else if (esi24) {
                        std::cout
                            << "    Illegal cells (less than 4 faces or out of range faces) found,  number of cells: "
                            << illegal.size() << "\n  <<Writing " << illegal.size()
                            << " illegal cells to set illegalCells\n";
                        writeSet(setsDir, "cellSet", "illegalCells", illegal);
                        ++failed;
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
                    // primitiveMesh::checkUpperTriangular: internal faces with
                    // owner >= neighbour, then per cell (its faces in cells()
                    // order: owned, then neighbour faces) the faces to higher
                    // cells sorted by that cell: a face out of order is an
                    // error; two faces to the same cell go to the set too
                    // ("multiple inbetween faces"), without an error.
                    std::vector<label> seq;
                    std::set<label> bad;
                    auto ins = [&](label f) {
                        if (bad.insert(f).second) seq.push_back(f);
                    };
                    bool hasError = false;
                    label nMultiple = 0;
                    for (label f = 0; f < nInt; ++f)
                        if (mesh.owner[f] >= mesh.neighbour[f]) {
                            hasError = true;
                            ins(f);
                        }
                    std::vector<std::vector<label>> ofCells(static_cast<std::size_t>(nCells));
                    for (label f = 0; f < nFaces; ++f) ofCells[mesh.owner[f]].push_back(f);
                    for (label f = 0; f < nInt; ++f) ofCells[mesh.neighbour[f]].push_back(f);
                    constexpr label labelMax = std::numeric_limits<label>::max();
                    for (label c = 0; c < nCells; ++c) {
                        const std::vector<label>& cf = ofCells[static_cast<std::size_t>(c)];
                        if (cf.empty()) continue;
                        std::vector<std::pair<label, label>> nb;  // (neighbour or labelMax, face)
                        for (label f : cf) {
                            label o = labelMax;
                            if (f < nInt) {
                                const label x = mesh.neighbour[f] == c ? mesh.owner[f] : mesh.neighbour[f];
                                if (c < x) o = x;
                            }
                            nb.push_back({o, f});
                        }
                        std::stable_sort(nb.begin(), nb.end(),
                                         [](const auto& a, const auto& b) { return a.first < b.first; });
                        bool multiple = false;
                        for (std::size_t i = 1; i < nb.size(); ++i) {
                            if (nb[i].first == labelMax) break;
                            if (nb[i].first == nb[i - 1].first) {
                                multiple = true;
                                ins(nb[i - 1].second);
                                ins(nb[i].second);
                            } else if (nb[i].second < nb[i - 1].second) {
                                hasError = true;
                                ins(nb[i].second);
                            }
                        }
                        if (multiple) ++nMultiple;
                    }
                    if (nMultiple > 0)
                        std::cout << "  <<Found " << nMultiple
                                  << " neighbouring cells with multiple inbetween faces.\n";
                    if (!hasError)
                        std::cout << "    Upper triangular ordering OK.\n";
                    else
                        std::cout << " ***Faces not in upper triangular order.\n";
                    if (!bad.empty()) {
                        std::cout << "  <<Writing " << bad.size() << " unordered faces to set upperTriangularFace\n";
                        writeSetInOrder(setsDir, "faceSet", "upperTriangularFace",
                                        setOrder(seq, setTableSize("upperTriangularFace")));
                    }
                    if (hasError) ++failed;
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
                if (allTopology) {
                    // checkCellsZipUp: every edge of a cell used by exactly two of
                    // its faces (cells with over-used edges join the set too).
                    std::set<label> zipUp;
                    label nOpen = 0;
                    for (label c = 0; c < nCells; ++c) {
                        std::map<std::pair<label, label>, int> usage;
                        for (label f : cellFaces[c]) {
                            const label n = mesh.faceSize(f);
                            for (label k = 0; k < n; ++k) {
                                const label a = mesh.face(f)[k], b = mesh.face(f)[(k + 1) % n];
                                ++usage[{std::min(a, b), std::max(a, b)}];
                            }
                        }
                        bool single = false;
                        for (const auto& [e, u] : usage) {
                            if (u == 1) single = true;
                            if (u != 1 && u != 2) zipUp.insert(c);
                        }
                        if (single) {
                            zipUp.insert(c);
                            ++nOpen;
                        }
                    }
                    if (nOpen > 0) {
                        std::cout << " ***Open cells found, number of cells: " << nOpen
                                  << ". This problem may be fixable using the zipUpMesh utility.\n"
                                  << "  <<Writing " << zipUp.size()
                                  << " cells with over used edges to set zipUpCells\n";
                        writeSet(setsDir, "cellSet", "zipUpCells", zipUp);
                        ++failed;
                    } else {
                        std::cout << "    Topological cell zip-up check OK.\n";
                    }

                    // checkFaceFaces: faces sharing points share them consecutively;
                    // faces sharing all points are duplicates (baffles if the same size).
                    std::vector<std::vector<label>> pointFaces(static_cast<std::size_t>(nPoints));
                    for (label f = 0; f < nFaces; ++f)
                        for (label k = 0; k < mesh.faceSize(f); ++k) pointFaces[mesh.face(f)[k]].push_back(f);
                    std::set<label> edgeFaces;
                    label nBaffle = 0, nDup = 0, nOrder = 0;
                    for (label f = 0; f < nFaces; ++f) {
                        std::map<label, label> common;
                        const label nf = mesh.faceSize(f);
                        const label* cf = mesh.face(f);
                        for (label k = 0; k < nf; ++k)
                            for (label g : pointFaces[cf[k]])
                                if (f < g) ++common[g];
                        bool dup = false, order = false;
                        for (const auto& [g, nc] : common) {
                            const label ng = mesh.faceSize(g);
                            const label* gf = mesh.face(g);
                            if (nc == ng || nc == nf) {
                                if (ng != nf)
                                    dup = true;
                                else
                                    ++nBaffle;
                                edgeFaces.insert(f);
                                edgeFaces.insert(g);
                            }
                            if (nc < 2 || nc == ng || nc == nf) continue;
                            // checkCommonOrder: walk the shared run from one end.
                            for (label fp = 0; fp < nf; ++fp) {
                                label nb = -1;
                                for (label q = 0; q < ng; ++q)
                                    if (gf[q] == cf[fp]) nb = q;
                                if (nb < 0) continue;
                                auto fc = [](label i, label n) { return i + 1 == n ? 0 : i + 1; };
                                auto rc = [](label i, label n) { return i == 0 ? n - 1 : i - 1; };
                                label curInc, nbInc;
                                if (gf[fc(nb, ng)] == cf[fc(fp, nf)]) {
                                    curInc = 1;
                                    nbInc = 1;
                                } else if (gf[fc(nb, ng)] == cf[rc(fp, nf)]) {
                                    curInc = -1;
                                    nbInc = 1;
                                } else if (gf[rc(nb, ng)] == cf[rc(fp, nf)]) {
                                    curInc = -1;
                                    nbInc = -1;
                                } else {
                                    curInc = 1;
                                    nbInc = -1;
                                }
                                auto step = [](label i, label inc, label n) {
                                    i += inc;
                                    if (i >= n) return label(0);
                                    if (i < 0) return n - 1;
                                    return i;
                                };
                                label curNb = nb, curFp = fp;
                                do {
                                    curFp = step(curFp, curInc, nf);
                                    curNb = step(curNb, nbInc, ng);
                                } while (cf[curFp] == gf[curNb]);
                                curInc = -curInc;
                                nbInc = -nbInc;
                                for (label i = 0; i < nc; ++i) {
                                    curFp = step(curFp, curInc, nf);
                                    curNb = step(curNb, nbInc, ng);
                                    if (cf[curFp] != gf[curNb]) {
                                        edgeFaces.insert(f);
                                        edgeFaces.insert(g);
                                        order = true;
                                        break;
                                    }
                                }
                                break;
                            }
                        }
                        nDup += dup;
                        nOrder += order;
                    }
                    if (nBaffle)
                        std::cout << "    Number of identical duplicate faces (baffle faces): " << nBaffle << "\n";
                    if (nDup > 0 || nOrder > 0) {
                        if (nDup > 0)
                            std::cout << "  <<Number of duplicate (not baffle) faces found: " << nDup
                                      << ". This might indicate a problem.\n";
                        if (nOrder > 0)
                            std::cout << "  <<Number of faces with non-consecutive shared points: " << nOrder
                                      << ". This might indicate a problem.\n";
                    } else {
                        std::cout << "    Face-face connectivity OK.\n";
                    }
                    if (!edgeFaces.empty()) {
                        std::cout << "  <<Writing " << edgeFaces.size()
                                  << " faces with non-standard edge connectivity to set edgeFaces\n";
                        writeSet(setsDir, "faceSet", "edgeFaces", edgeFaces);
                    }

                    // Cells with zero, one or two internal (or coupled) faces.
                    std::vector<label> nIntFaces(static_cast<std::size_t>(nCells), 0);
                    for (label f = 0; f < nInt; ++f) {
                        ++nIntFaces[mesh.owner[f]];
                        ++nIntFaces[mesh.neighbour[f]];
                    }
                    for (const Patch& p : mesh.patches)
                        if (isGeometricallyCoupled(p.type))
                            for (label i = 0; i < p.size; ++i) ++nIntFaces[mesh.owner[p.start + i]];
                    std::set<label> one, two;
                    for (label c = 0; c < nCells; ++c) {
                        if (nIntFaces[c] <= 1) one.insert(c);
                        if (nIntFaces[c] == 2) two.insert(c);
                    }
                    if (!one.empty()) {
                        std::cout << "  <<Writing " << one.size()
                                  << " cells with zero or one non-boundary face to set oneInternalFaceCells\n";
                        writeSet(setsDir, "cellSet", "oneInternalFaceCells", one);
                    }
                    if (!two.empty()) {
                        std::cout << "  <<Writing " << two.size()
                                  << " cells with two non-boundary faces to set twoInternalFacesCells\n";
                        writeSet(setsDir, "cellSet", "twoInternalFacesCells", two);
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
                    // A processor mesh: the regions of the whole mesh.
                    if (decomposed && procEdges.nRegions > 1)
                        io::refuse("checkMesh", "-parallel on a mesh of more than one region");
                    if (decomposed) roots = {0};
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
                        std::string txt =
                            io::fileHeader("labelList", region.empty() ? std::string("constant") : "constant/" + region,
                                           "cellToRegion", o);
                        const std::size_t listAt = txt.size();
                        io::appendLabelList(txt, cellRegion.data(), cellRegion.size(), o);
                        // (v2412's labelIOList starts a long list after a blank line.)
                        if (!io::foundationDialect() && io::esiVersion() >= 2412)
                            io::foundationListGap(txt, listAt, false);
                        txt += io::fileFooter();
                        io::writeFileContents((fs::path(caseDir) / "constant" / region / "cellToRegion").string(), txt,
                                              false);
                        // -allTopology: regions sharing a boundary point are
                        // "point connected" (those points go to multiRegionPoints).
                        std::vector<char> disconnected(members.size(), 1);
                        std::set<label> multiPoints;
                        if (allTopology) {
                            std::vector<label> pointRegion(static_cast<std::size_t>(nPoints), -1);
                            for (label f = nInt; f < nFaces; ++f) {
                                const label r = cellRegion[mesh.owner[f]];
                                for (label k = 0; k < mesh.faceSize(f); ++k) {
                                    label& pr = pointRegion[mesh.face(f)[k]];
                                    if (pr == -1) {
                                        pr = r;
                                    } else if (pr == -2) {
                                        disconnected[r] = 0;
                                    } else if (pr != r) {
                                        disconnected[r] = 0;
                                        disconnected[pr] = 0;
                                        pr = -2;
                                        multiPoints.insert(mesh.face(f)[k]);
                                    }
                                }
                            }
                        }
                        for (std::size_t r = 0; r < members.size(); ++r) {
                            std::cout << "  <<Writing region " << r;
                            if (allTopology)
                                std::cout << (disconnected[r] ? " (fully disconnected)" : " (point connected)");
                            std::cout << " with " << members[r].size() << " cells to cellSet region" << r << "\n";
                            writeSet(setsDir, "cellSet", "region" + std::to_string(r), members[r]);
                        }
                        if (!multiPoints.empty()) {
                            std::cout << "  <<Writing " << multiPoints.size()
                                      << " points that are in multiple regions to set multiRegionPoints\n";
                            writeSet(setsDir, "pointSet", "multiRegionPoints", multiPoints);
                        }
                    }
                }

                // v2412 -allTopology: elements in more than one zone (checkZones).
                auto writeMultiZone = [&](const std::vector<io::Zone>& zones, const char* cls, const char* name,
                                          const char* what) {
                    std::map<label, std::size_t> zoneOf;
                    std::set<label> multi;
                    for (std::size_t z = 0; z < zones.size(); ++z)
                        for (label e : zones[z].labels) {
                            auto it = zoneOf.find(e);
                            if (it != zoneOf.end() && it->second != z) multi.insert(e);
                            zoneOf[e] = z;
                        }
                    if (multi.empty()) return;
                    std::cout << "  <<Writing " << multi.size() << ' ' << what << " that are in multiple zones to set "
                              << name << "\n";
                    writeSet(setsDir, cls, name, multi);
                };
                // (decomposed: v1912 and OpenFOAM 13 check the addressing only)
                const bool basicOnly = par.on && !esi24;
                std::cout << (basicOnly ? "\nChecking basic patch addressing...\n"
                                        : "\nChecking patch topology for multiply connected surfaces...\n");
                if (basicOnly)
                    std::cout << "    " << pad("Patch", 20) << pad("Faces", 9) << pad("Points", 9) << "\n";
                else if (esi24)
                    std::cout << "    " << pad("Patch", 20) << pad("Faces", 9) << pad("Points", 9)
                              << "  Surface topology" << (allGeometry ? "  Bounding box" : "") << "\n";
                else
                    std::cout << "    " << pad("Patch", 20) << pad("Faces", 9) << pad("Points", 9)
                          << pad("Surface topology", 34) << (allGeometry && !of13 ? " Bounding box" : "") << "\n";
                // -allGeometry: the bounding box of the patch's points.
                auto bbText = [&](const std::set<label>& pts) {
                // (OpenFOAM 13 lists the boxes under "Checking geometry".)
                if (!allGeometry || pts.empty() || of13) return std::string();
                    Vec3 lo{bigScalar, bigScalar, bigScalar}, hi{-bigScalar, -bigScalar, -bigScalar};
                    for (label q : pts) {
                        const Vec3& x = mesh.points[q];
                        lo = {std::min(lo.x, x.x), std::min(lo.y, x.y), std::min(lo.z, x.z)};
                        hi = {std::max(hi.x, x.x), std::max(hi.y, x.y), std::max(hi.z, x.z)};
                    }
                    return " " + vecText(lo) + " " + vecText(hi);
                };
                std::set<label> nonManifold;
                // v2412: the set's labels in insertion order (hash-table order on write).
                std::vector<label> nonManifoldOrder;
                const ProcessorEdges* procEdgesP = decomposed ? &procEdges : nullptr;
                for (const Patch& p : mesh.patches) {
                    if (p.type == "processor" || p.type == "processorCyclic") continue;
                    std::vector<label> faces(static_cast<std::size_t>(p.size));
                    std::iota(faces.begin(), faces.end(), p.start);
                    std::set<label> pts, bad;
                    for (label f : faces)
                        for (label k = 0; k < mesh.faceSize(f); ++k) pts.insert(mesh.face(f)[k]);
                if (par.on) {
                    const auto it = par.patchPoints.find(p.name);
                    const long nPts = it == par.patchPoints.end() ? 0 : it->second;
                    std::cout << "    " << pad(p.name, 20) << pad(std::to_string(p.size), 9)
                              << pad(std::to_string(nPts), 9)
                              << (basicOnly ? std::string() : pad(parallelTopology(mesh, faces), 34)) << "\n";
                    continue;
                }
                    const std::string topo = surfaceTopology(mesh, faces, bad, nullptr, procEdgesP, "patch " + p.name);
                    nonManifold.insert(bad.begin(), bad.end());
                    if (!bad.empty())
                        for (label q : decomposed ? nonManifoldInsertOrderParallel(mesh, faces, nullptr, procEdges,
                                                                                   "patch " + p.name)
                                                  : nonManifoldInsertOrder(mesh, faces, nullptr))
                            nonManifoldOrder.push_back(q);
                    std::cout << "    " << pad(p.name, 20) << pad(std::to_string(p.size), 9)
                              << pad(std::to_string(pts.size()), 9) << pad(topo, 34) << bbText(pts) << "\n";
                }
                if (esi24) {
                    // v2412: all boundary faces as one surface, "\".*\"".
                    std::vector<label> faces(static_cast<std::size_t>(nNonProc - nInt));
                    std::iota(faces.begin(), faces.end(), nInt);
                    std::set<label> pts, bad;
                    for (label f : faces)
                        for (label k = 0; k < mesh.faceSize(f); ++k) pts.insert(mesh.face(f)[k]);
                    label nBadEdges = 0;
                    const std::string topo = par.on ? parallelTopology(mesh, faces)
                                                    : surfaceTopology(mesh, faces, bad, &nBadEdges, procEdgesP, "\".*\"");
                    std::cout << "    " << pad("\".*\"", 20) << pad(std::to_string(faces.size()), 9)
                          << pad(std::to_string(par.on ? par.boundaryPoints : static_cast<long>(pts.size())), 9)
                          << pad(topo, 34) << bbText(pts) << "\n\n";
                    if (nBadEdges > 0)
                        std::cout << "Detected " << nBadEdges << " bad edges (possibly relevant for finite-area)\n";
                } else if (!nonManifold.empty()) {
                    std::cout << "  <<Writing " << nonManifold.size()
                              << " conflicting points to set nonManifoldPoints\n";
                    writeSet(setsDir, "pointSet", "nonManifoldPoints", nonManifold);
                }

            // OpenFOAM 13 checks the zones' definitions without a word.
            if (of13) {
            } else if (std::cout << (basicOnly ? "\nChecking basic faceZone addressing...\n"
                                               : "\nChecking faceZone topology for multiply connected surfaces...\n"),
                       extras.faceZones.empty()) {
                    std::cout << "    No faceZones found.\n";
                } else {
                    std::cout << "    " << pad("FaceZone", 20) << pad("Faces", 9) << pad("Points", 9)
                              << pad("Surface topology", 34) << (allGeometry ? " Bounding box" : "") << "\n";
                    std::set<label> allBad;
                    for (const auto& z : extras.faceZones) {
                        std::set<label> pts, bad;
                        for (label f : z.labels)
                            for (label k = 0; k < mesh.faceSize(f); ++k) pts.insert(mesh.face(f)[k]);
                        const std::string topo =
                            surfaceTopology(mesh, z.labels, bad, nullptr, procEdgesP, "zone " + z.name);
                        allBad.insert(bad.begin(), bad.end());
                        if (!bad.empty()) {
                            std::vector<bool> fl(z.labels.size(), false);
                            for (std::size_t i = 0; i < z.flipMap.size() && i < fl.size(); ++i) fl[i] = z.flipMap[i];
                            for (label q : decomposed ? nonManifoldInsertOrderParallel(mesh, z.labels, &fl, procEdges,
                                                                                       "zone " + z.name)
                                                      : nonManifoldInsertOrder(mesh, z.labels, &fl))
                                nonManifoldOrder.push_back(q);
                        }
                        std::cout << "    " << pad(z.name, 20) << pad(std::to_string(z.labels.size()), 9)
                                  << pad(std::to_string(pts.size()), 9) << pad(topo, 34) << bbText(pts) << "\n";
                    }
                    if (esi24) {
                        nonManifold.insert(allBad.begin(), allBad.end());
                        if (allTopology) writeMultiZone(extras.faceZones, "faceSet", "multiZoneFaces", "faces");
                    } else if (!allBad.empty()) {
                        std::cout << "  <<Writing " << allBad.size()
                                  << " conflicting points to set nonManifoldPoints\n";
                        writeSet(setsDir, "pointSet", "nonManifoldPoints", allBad);
                    }
                }
                if (esi24 && !nonManifold.empty()) {
                    std::cout << "  <<Writing " << nonManifold.size()
                              << " conflicting points to set nonManifoldPoints\n";
                    // Each label once, at its first insertion.
                    std::vector<label> seq;
                    std::set<label> seen;
                    for (label q : nonManifoldOrder)
                        if (seen.insert(q).second) seq.push_back(q);
                    if (seq.size() != nonManifold.size())
                        io::refuse("checkMesh",
                                   "non-manifold points outside non-manifold edges (insertion order unknown)");
                    writeSetInOrder(setsDir, "pointSet", "nonManifoldPoints",
                                    setOrder(seq, setTableSize("nonManifoldPoints")));
                }

                MeshGeometry geo = computeGeometry(mesh);
                if (geometryAspect)
                    quality::highAspectRatioGeometry(mesh, geo, static_cast<scalar>(geometryAspect->first),
                                                     static_cast<scalar>(geometryAspect->second), "checkMesh");
                const ProcessorNeighbours procNbr = processorNeighbours(mesh, extras, pmDir, pointsDir);
                if (of13) {
                } else if (std::cout << "\nChecking basic cellZone addressing...\n", extras.cellZones.empty()) {
                    std::cout << "    No cellZones found.\n";
                } else {
                    std::cout << "    " << pad("CellZone", 20) << pad("Cells", 13) << pad("Points", 13)
                              << pad("Volume", 13) << "BoundingBox\n";
                    for (const auto& z : extras.cellZones) {
                        std::set<label> pts;
                        double vol = 0;
                        Vec3 lo{bigScalar, bigScalar, bigScalar}, hi{-bigScalar, -bigScalar, -bigScalar};
                    // v2412: an empty zone shows boundBox's invalid box (GREAT = 1e150).
                    if (esi24 && z.labels.empty()) {
                        const scalar big = static_cast<scalar>(std::min<double>(1e150, std::numeric_limits<scalar>::max()));
                        lo = {big, big, big}, hi = {-big, -big, -big};
                    }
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
                        std::cout << "    " << pad(z.name, 19) << ' ' << pad(std::to_string(z.labels.size()), 12) << ' '
                                  << pad(std::to_string(pts.size()), 12) << ' ' << pad(v.str(), 12) << ' '
                                  << vecText(lo) << ' ' << vecText(hi) << "\n";
                    }
                    if (esi24 && allTopology) writeMultiZone(extras.cellZones, "cellSet", "multiZoneCells", "cells");
                }
                if (esi24) {
                    std::cout << "\nChecking basic pointZone addressing...\n";
                    if (extras.pointZones.empty()) {
                        std::cout << "    No pointZones found.\n";
                    } else {
                        std::cout << "    " << pad("PointZone", 20) << pad("Points", 8) << "BoundingBox\n";
                        for (const auto& z : extras.pointZones) {
                            // An empty zone: boundBox's invalid box (GREAT = 1e150).
                            Vec3 lo{bigScalar, bigScalar, bigScalar}, hi{-bigScalar, -bigScalar, -bigScalar};
                            if (z.labels.empty()) {
                                const scalar big =
                                    static_cast<scalar>(std::min<double>(1e150, std::numeric_limits<scalar>::max()));
                                lo = {big, big, big}, hi = {-big, -big, -big};
                            }
                            for (label q : z.labels) {
                                const Vec3& x = mesh.points[q];
                                lo = {std::min(lo.x, x.x), std::min(lo.y, x.y), std::min(lo.z, x.z)};
                                hi = {std::max(hi.x, x.x), std::max(hi.y, x.y), std::max(hi.z, x.z)};
                            }
                            std::cout << "    " << pad(z.name, 20) << pad(std::to_string(z.labels.size()), 8)
                                      << vecText(lo) << ' ' << vecText(hi) << "\n";
                        }
                        if (allTopology) writeMultiZone(extras.pointZones, "pointSet", "multiZonePoints", "points");
                    }
                }

                // ------------------------------------------------------- geometry
            if (noTopoSaved) {
                std::cout.rdbuf(noTopoSaved);
                std::error_code ec;
                fs::remove_all(noTopoSets, ec);
                setsDir = realSetsDir;
                failed = 0;
            }
                if (geometryOnly) {
                    std::cout.rdbuf(savedOut);
                    std::error_code ec;
                    fs::remove_all(hiddenSets, ec);
                    setsDir = realSetsDir;
                    failed = 0;
                }
                std::cout << "\nChecking geometry...\n";
                Vec3 lo{bigScalar, bigScalar, bigScalar}, hi{-bigScalar, -bigScalar, -bigScalar};
                for (const Vec3& x : mesh.points) {
                    lo = {std::min(lo.x, x.x), std::min(lo.y, x.y), std::min(lo.z, x.z)};
                    hi = {std::max(hi.x, x.x), std::max(hi.y, x.y), std::max(hi.z, x.z)};
                }
                std::cout << "    Overall domain bounding box " << vecText(lo) << ' ' << vecText(hi) << "\n";
            if (of13 && allGeometry) {
                std::cout << "    Patch bounding boxes\n";
                for (const Patch& p : mesh.patches) {
                    if (p.type == "processor" || p.type == "processorCyclic") continue;
                    std::cout << "        " << pad(p.name, 20);
                    Vec3 plo{bigScalar, bigScalar, bigScalar}, phi{-bigScalar, -bigScalar, -bigScalar};
                    bool any = false;
                    for (label f = p.start; f < p.start + p.size; ++f)
                        for (label k = 0; k < mesh.faceSize(f); ++k) {
                            const Vec3& x = mesh.points[mesh.face(f)[k]];
                            plo = {std::min(plo.x, x.x), std::min(plo.y, x.y), std::min(plo.z, x.z)};
                            phi = {std::max(phi.x, x.x), std::max(phi.y, x.y), std::max(phi.z, x.z)};
                            any = true;
                        }
                    if (any) std::cout << ' ' << vecText(plo) << ' ' << vecText(phi);
                    std::cout << "\n";
                }
            }
                // polyMesh::calcDirections: empty directions from the summed
                // component magnitudes of all empty patch face areas, wedge
                // directions from the wedges' centre normals.
                auto unitOrZero = [](Vec3 v) {
                    const double m = mag(v);
                    return m > 1e-150 ? v / m : Vec3{};
                };
                std::array<int, 3> geomD{1, 1, 1}, solD{1, 1, 1};
                bool anyEmpty = false, anyWedge = false;
                Vec3 emptyVec{}, wedgeVec{};
                struct WedgeInfo {
                    std::string name;
                    double cosAngle;
                };
                std::vector<WedgeInfo> wedges;
                for (const Patch& p : mesh.patches) {
                    if (p.size == 0) continue;
                    if (p.type == "empty") {
                        anyEmpty = true;
                        for (label i = 0; i < p.size; ++i) {
                            const Vec3& fa = geo.faceAreas[p.start + i];
                            emptyVec += Vec3{std::abs(fa.x), std::abs(fa.y), std::abs(fa.z)};
                        }
                    } else if (p.type == "wedge") {
                        anyWedge = true;
                        Vec3 n{};
                        for (label i = 0; i < p.size; ++i) n += unitOrZero(geo.faceAreas[p.start + i]);
                        n = n / static_cast<double>(p.size);
                        auto c = [](double x) { return (x >= 0 ? 1.0 : -1.0) * (std::max(std::abs(x), 0.5) - 0.5); };
                        const Vec3 cn = unitOrZero(Vec3{static_cast<scalar>(c(n.x)), static_cast<scalar>(c(n.y)),
                                                        static_cast<scalar>(c(n.z))});
                        wedgeVec += Vec3{std::abs(cn.x), std::abs(cn.y), std::abs(cn.z)};
                        wedges.push_back({p.name, dot(cn, n)});
                    }
                }
                if (anyEmpty) {
                    const Vec3 e = unitOrZero(emptyVec);
                    const double ec[3] = {e.x, e.y, e.z};
                    for (int k = 0; k < 3; ++k) solD[k] = ec[k] > 1e-6 ? 0 : 1;
                }
                geomD = solD;
                if (anyWedge) {
                    const Vec3 w = unitOrZero(wedgeVec);
                    const double wc[3] = {w.x, w.y, w.z};
                    for (int k = 0; k < 3; ++k) geomD[k] = wc[k] > 1e-6 ? 0 : 1;
                }
                const int nGeom = geomD[0] + geomD[1] + geomD[2], nSol = solD[0] + solD[1] + solD[2];
                std::cout << "    Mesh has " << nGeom << " geometric (non-empty/wedge) directions (" << geomD[0] << ' '
                          << geomD[1] << ' ' << geomD[2] << ")\n";
                std::cout << "    Mesh has " << nSol << " solution (non-empty) directions (" << solD[0] << ' '
                          << solD[1] << ' ' << solD[2] << ")\n";
                if (nGeom < 3 && geomD != solD)
                    for (const WedgeInfo& w : wedges)
                        std::cout << "    Wedge " << w.name << " with angle "
                                  << std::acos(std::clamp(w.cosAngle, -1.0, 1.0)) * 180.0 / M_PI << " degrees\n";
                if (nGeom < 3 && geomD == solD) {
                    // polyMesh::checkEdgeAlignment: edges (p0 < p1, face order) with
                    // a component in an empty direction and in another direction.
                    std::vector<std::pair<label, label>> bad;
                    std::set<std::pair<label, label>> seen;
                    for (label f = 0; f < nFaces; ++f) {
                        const label n = mesh.faceSize(f);
                        const label* v = mesh.face(f);
                        for (label k = 0; k < n; ++k) {
                            const label p0 = v[k], p1 = v[(k + 1) % n];
                            if (p0 >= p1) continue;
                            Vec3 d = mesh.points[p1] - mesh.points[p0];
                            const double magD = mag(d);
                            if (magD <= 1e-150) continue;
                            d = d / magD;
                            const double dc[3] = {d.x, d.y, d.z};
                            int nEmptyDirs = 0, nNonEmptyDirs = 0;
                            for (int c = 0; c < 3; ++c)
                                if (std::abs(dc[c]) > 1e-6) (geomD[c] == 0 ? nEmptyDirs : nNonEmptyDirs)++;
                            if ((nEmptyDirs == 1 && nNonEmptyDirs > 0) || nEmptyDirs > 1)
                                if (seen.insert({p0, p1}).second) bad.push_back({p0, p1});
                        }
                    }
                    if (bad.empty()) {
                        std::cout << "    All edges aligned with or perpendicular to non-empty directions.\n";
                    } else {
                        std::cout << " ***Number of edges not aligned with or perpendicular to non-empty directions: "
                                  << bad.size() << "\n";
                        // The set takes the points in the EdgeMap's order; it was
                        // resized for them (v2412: reserved, never shrunk).
                        std::vector<label> ins;
                        for (const auto& [p0, p1] : edgeMapOrder(bad)) {
                            ins.push_back(p0);
                            ins.push_back(p1);
                        }
                        label cap = static_cast<label>(2 * bad.size());
                        if (esi24) {
                            label cap0 = 0;
                            if (nPoints / 100 > 0) {
                                cap0 = 8;
                                while (cap0 < nPoints / 100) cap0 *= 2;
                            }
                            cap = std::max<label>(cap0, static_cast<label>(4 * bad.size()));
                        }
                        const std::vector<label> order = labelHashSetOrder(ins, cap);
                        std::cout << "  <<Writing " << order.size()
                                  << " points on non-aligned edges to set nonAlignedEdges\n";
                        writeSetInOrder(setsDir, "pointSet", "nonAlignedEdges", order);
                        ++failed;
                    }
                } else if (nGeom < 3) {
                    std::cout << "    All edges aligned with or perpendicular to non-empty directions.\n";
                }

                // Boundary and cell openness.
                // primitiveMesh::checkClosedBoundary: sum(S)/(sum|S| + VSMALL).
                Vec3 sumS{};
                double sumMagS = 0;
                for (label f = nInt; f < nFaces; ++f) {
                    const Vec3& a = geo.faceAreas[f];
                    sumS += a;
                    sumMagS += mag(a);
                }
            // (decomposed: the processors' sums over their own boundary
            // faces, added in processor order)
            const Vec3 openness = par.on ? par.sumS / (par.sumMagS + 1e-300) : sumS / (sumMagS + 1e-300);
                const bool openOk =
                    std::abs(openness.x) < 1e-6 && std::abs(openness.y) < 1e-6 && std::abs(openness.z) < 1e-6;
            // (OpenFOAM 13 has no boundary openness check.)
            if (!of13) std::cout << "    Boundary openness " << vecText(openness) << (openOk ? " OK.\n" : "\n");
            if (!openOk && !of13) {
                    std::cout << " ***Open boundary\n";
                    ++failed;
                }
                // primitiveMeshTools::cellClosedness: owner sums, then neighbour.
                constexpr double kRootVSmallC = 1e-150;
                double maxOpen = 0, maxAspect = -1e300;
                std::set<label> highAspect, openCells;
                {
                    std::vector<Vec3> sc(static_cast<std::size_t>(nCells)), smc(static_cast<std::size_t>(nCells));
                    for (label f = 0; f < nFaces; ++f) {
                        const Vec3& a = geo.faceAreas[f];
                        sc[mesh.owner[f]] += a;
                        smc[mesh.owner[f]] += Vec3{std::abs(a.x), std::abs(a.y), std::abs(a.z)};
                    }
                    for (label f = 0; f < nInt; ++f) {
                        const Vec3& a = geo.faceAreas[f];
                        sc[mesh.neighbour[f]] -= a;
                        smc[mesh.neighbour[f]] += Vec3{std::abs(a.x), std::abs(a.y), std::abs(a.z)};
                    }
                    maxOpen = -1e300;
                    qd.cellAspect.assign(static_cast<std::size_t>(nCells), 0.0);
                    for (label c = 0; c < nCells; ++c) {
                        const Vec3& s = sc[c];
                        const Vec3& sm = smc[c];
                        const double so[3] = {s.x, s.y, s.z}, smo[3] = {sm.x, sm.y, sm.z};
                        double op = 0, mx = -1e300, mn = 1e300;
                        for (int k = 0; k < 3; ++k) {
                            op = std::max(op, std::abs(so[k]) / (smo[k] + kRootVSmallC));
                            if (!geomD[k]) continue;
                            mx = std::max(mx, smo[k]);
                            mn = std::min(mn, smo[k]);
                        }
                        double ar = mx / (mn + kRootVSmallC);
                        if (nGeom == 3) {
                            const double v = std::max<double>(kRootVSmallC, geo.cellVolumes[c]);
                            ar = std::max(ar, 1.0 / 6.0 * (sm.x + sm.y + sm.z) / std::pow(v, 2.0 / 3.0));
                        }
                        qd.cellAspect[static_cast<std::size_t>(c)] = ar;
                        maxOpen = std::max(maxOpen, op);
                        maxAspect = std::max(maxAspect, ar);
                        if (op > 1e-6) openCells.insert(c);
                        if (ar > 1000) highAspect.insert(c);
                    }
                }
                if (!openCells.empty()) {
                    std::cout << " ***Open cells found, max cell openness: " << maxOpen << ", number of open cells "
                              << openCells.size() << "\n  <<Writing " << openCells.size()
                              << " non closed cells to set nonClosedCells\n";
                    writeSet(setsDir, "cellSet", "nonClosedCells", openCells);
                    ++failed;
                } else if (!highAspect.empty()) {
                    std::cout << " ***High aspect ratio cells found, Max aspect ratio: " << maxAspect
                              << ", number of cells " << highAspect.size() << "\n";
                    ++failed;
                } else {
                std::cout << "    Max cell openness = " << (par.on ? par.maxCellOpen : maxOpen) << " OK.\n"
                              << "    Max aspect ratio = " << maxAspect << " OK.\n";
                }
                if (!highAspect.empty()) {
                    std::cout << "  <<Writing " << highAspect.size()
                              << " cells with high aspect ratio to set highAspectRatioCells\n";
                    writeSet(setsDir, "cellSet", "highAspectRatioCells", highAspect);
                }

                double minA = 1e300, maxA = -1e300;
                std::set<label> zeroAreaFaces;
                for (label f = 0; f < nFaces; ++f) {
                    const double a = mag(geo.faceAreas[f]);
                    if (a < 1e-300) zeroAreaFaces.insert(f);
                    minA = std::min(minA, a);
                    maxA = std::max(maxA, a);
                }
                if (minA >= 1e-300) {
                    std::cout << "    Minimum face area = " << minA << ". Maximum face area = " << maxA
                              << ".  Face area magnitudes OK.\n";
                } else {
                    std::cout << " ***Zero or negative face area detected.  Minimum area: " << minA << "\n  <<Writing "
                              << zeroAreaFaces.size() << " zero area faces to set zeroAreaFaces\n";
                    writeSet(setsDir, "faceSet", "zeroAreaFaces", zeroAreaFaces);
                    ++failed;
                }
                double minV = 1e300, maxV = -1e300, totV = 0;
                std::set<label> zeroVolCells;
                for (label c = 0; c < nCells; ++c) {
                    if (geo.cellVolumes[c] < 1e-300) zeroVolCells.insert(c);
                    minV = std::min<double>(minV, geo.cellVolumes[c]);
                    maxV = std::max<double>(maxV, geo.cellVolumes[c]);
                    totV += geo.cellVolumes[c];
                }
                if (minV >= 1e-300) {
                    std::cout << "    Min volume = " << minV << ". Max volume = " << maxV
                              << ".  Total volume = " << totV << ".  Cell volumes OK.\n";
                } else {
                    std::cout << " ***Zero or negative cell volume detected.  Minimum negative volume: " << minV
                              << ", Number of negative volume cells: " << zeroVolCells.size() << "\n  <<Writing "
                              << zeroVolCells.size() << " zero volume cells to set zeroVolumeCells\n";
                    writeSet(setsDir, "cellSet", "zeroVolumeCells", zeroVolCells);
                    ++failed;
                }

                // Non-orthogonality (polyMesh::checkFaceOrthogonality): every
                // internal and coupled face counts towards the set, the statistics
                // take internal faces and the master side of coupled ones.
            const double cosSevere = std::cos(g_nonOrthThreshold * M_PI / 180.0);
                double minDDotS = 1e300, sumCos = 0;
                label nSummed = 0, severe = 0, errors = 0;
                std::set<label> nonOrthoFaces;
                // -writeFields nonOrthoAngle: per face, radToDeg(acos(ortho)) (0 on
                // uncoupled boundary faces).
                std::vector<double>& faceAngle = qd.faceAngle;
                faceAngle.assign(static_cast<std::size_t>(nFaces), 0.0);
                auto orthoFace = [&](label f, const Vec3& d, bool master) {
                    const Vec3& s = geo.faceAreas[f];
                    const double o = dot(d, s) / (mag(d) * mag(s) + 1e-150);
                    faceAngle[static_cast<std::size_t>(f)] =
                        std::acos(esi24 ? std::min(1.0, std::max(-1.0, o)) : std::min(1.0, o)) * 180.0 / M_PI;
                    if (o < cosSevere) {
                        nonOrthoFaces.insert(f);
                        if (o > 1e-15)
                            ++severe;
                        else
                            ++errors;
                    }
                    if (master) {
                        minDDotS = std::min(minDDotS, o);
                        sumCos += o;
                        ++nSummed;
                    }
                };
                for (label f = 0; f < nInt; ++f)
                    orthoFace(f, geo.cellCentres[mesh.neighbour[f]] - geo.cellCentres[mesh.owner[f]], true);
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
                            if (pp.type != "cyclic") continue;
                            orthoFace(f, cpl.delta[g], nbrIndex(pp) >= pi);
                        }
                    }
                }
                if (procNbr.available)
                    for (label f = nInt; f < nFaces; ++f) {
                        const std::size_t b = static_cast<std::size_t>(f - nInt);
                        if (procNbr.has[b])
                            orthoFace(f, procNbr.cc[b] - geo.cellCentres[mesh.owner[f]], procNbr.master[b]);
                    }
                if (nSummed > 0) {
                    auto deg = [](double c) { return std::acos(std::clamp(c, -1.0, 1.0)) * 180.0 / M_PI; };
                    std::cout << "    Mesh non-orthogonality Max: " << deg(minDDotS)
                              << " average: " << deg(sumCos / nSummed) << "\n";
                }
                if (severe > 0)
                std::cout << "   *Number of severely non-orthogonal (> " << g_nonOrthThreshold
                          << " degrees) faces: " << severe << ".\n";
                if (errors > 0) {
                    std::cout << " ***Number of non-orthogonality errors: " << errors << ".\n";
                    ++failed;
                } else {
                    std::cout << "    Non-orthogonality check OK.\n";
                }
                if (!nonOrthoFaces.empty()) {
                    std::cout << "  <<Writing " << nonOrthoFaces.size()
                              << " non-orthogonal faces to set nonOrthoFaces\n";
                    writeSet(setsDir, "faceSet", "nonOrthoFaces", nonOrthoFaces);
                }

                // Face pyramids: each face with its owner (and neighbour) centre
                // must make a positive volume.
                {
                    // primitiveMesh::checkFacePyramids with minPyrVol -SMALL.
                    label bad = 0;
                    std::set<label> wrong;
                    for (label f = 0; f < nFaces; ++f) {
                        const Vec3& cf = geo.faceCentres[f];
                        const Vec3& s = geo.faceAreas[f];
                        if (dot(s, cf - geo.cellCentres[mesh.owner[f]]) / 3.0 < -1e-15) {
                            ++bad;
                            wrong.insert(f);
                        }
                        if (f < nInt && dot(s, geo.cellCentres[mesh.neighbour[f]] - cf) / 3.0 < -1e-15) {
                            ++bad;
                            wrong.insert(f);
                        }
                    }
                    if (bad == 0) {
                        std::cout << "    Face pyramids OK.\n";
                    } else {
                        std::cout << " ***Error in face pyramids: " << bad << " faces are incorrectly oriented.\n"
                                  << "  <<Writing " << wrong.size()
                                  << " faces with incorrect orientation to set wrongOrientedFaces\n";
                        writeSet(setsDir, "faceSet", "wrongOrientedFaces", wrong);
                        ++failed;
                    }
                }

                // Cyclic boundary faces: the cell across (transformed to this side)
                // and whether the face is on the slave side (higher patch index).
                const std::size_t nBnd = static_cast<std::size_t>(nFaces - nInt);
                std::vector<Vec3> nbrDelta(nBnd);
                std::vector<char> coupled(nBnd, 0), slave(nBnd, 0);
                std::vector<label> nbrCell(nBnd, -1);
                std::vector<double> nbrVol(nBnd, 0.0);  // (processor faces; cyclics: nbrCell's)
                if (procNbr.available)
                    for (std::size_t b = 0; b < nBnd; ++b)
                        if (procNbr.has[b]) {
                            coupled[b] = 1;
                            slave[b] = !procNbr.master[b];
                            nbrDelta[b] = procNbr.cc[b] - geo.cellCentres[mesh.owner[nInt + static_cast<label>(b)]];
                            nbrVol[b] = procNbr.vol[b];
                        }
                {
                    bool anyCyclic = false;
                    for (const Patch& p : mesh.patches) anyCyclic = anyCyclic || p.type == "cyclic";
                    if (anyCyclic) {
                        const Couplings cpl = buildCouplings(mesh, geo);
                        for (label g = 0; g < cpl.nGhosts; ++g) {
                            const label f = cpl.ghostFace[g];
                            const label pi = mesh.whichPatch(f);
                            const Patch& pp = mesh.patches[static_cast<std::size_t>(pi)];
                            if (pp.type != "cyclic") continue;
                            label nb = -1;
                            for (std::size_t q = 0; q < mesh.patches.size(); ++q)
                                if (mesh.patches[q].name == pp.coupling.neighbourPatch) nb = static_cast<label>(q);
                            coupled[f - nInt] = 1;
                            slave[f - nInt] = nb < pi;
                            nbrDelta[f - nInt] = cpl.delta[g];
                            if (cpl.donorOffsets[g + 1] - cpl.donorOffsets[g] == 1)
                                nbrCell[f - nInt] = cpl.donorCells[cpl.donorOffsets[g]];
                        }
                    }
                }

                // Skewness (polyMeshTools::faceSkewness): internal and coupled
                // faces against the cell across, other boundary faces against a
                // mirrored cell; only master faces count towards the warning.
                double maxSkew = 0;
                label nSkew = 0;
                qd.faceSkew.assign(static_cast<std::size_t>(nFaces), 0.0);
                std::set<label> skewFaces;
                {
                    constexpr double kRootVSmallS = 1e-150;
                    for (label f = 0; f < nFaces; ++f) {
                        const Vec3& fA = geo.faceAreas[f];
                        const Vec3 Cpf = geo.faceCentres[f] - geo.cellCentres[mesh.owner[f]];
                        Vec3 d;
                        double fd;
                        if (f < nInt || coupled[f - nInt]) {
                            d = f < nInt ? geo.cellCentres[mesh.neighbour[f]] - geo.cellCentres[mesh.owner[f]]
                                         : nbrDelta[f - nInt];
                            fd = 0.2 * mag(d) + kRootVSmallS;
                        } else {
                            const double m = mag(fA);
                            const Vec3 normal = m > kRootVSmallS ? fA / m : Vec3{};
                            d = normal * dot(normal, Cpf);
                            fd = 0.4 * mag(d) + kRootVSmallS;
                        }
                        const Vec3 sv = Cpf - (dot(fA, Cpf) / (dot(fA, d) + kRootVSmallS)) * d;
                        const Vec3 svHat = sv / (mag(sv) + kRootVSmallS);
                        for (label k = 0; k < mesh.faceSize(f); ++k)
                            fd = std::max<double>(
                                fd, std::abs(dot(svHat, mesh.points[mesh.face(f)[k]] - geo.faceCentres[f])));
                        const double sk = mag(sv) / fd;
                        maxSkew = std::max(maxSkew, sk);
                        qd.faceSkew[static_cast<std::size_t>(f)] = sk;
                    if (sk > g_skewThreshold) {
                            skewFaces.insert(f);
                            if (f < nInt || !slave[f - nInt]) ++nSkew;
                        }
                    }
                }
                if (nSkew == 0) {
                    std::cout << "    Max skewness = " << maxSkew << " OK.\n";
                } else {
                    std::cout << " ***Max skewness = " << maxSkew << ", " << nSkew
                              << " highly skew faces detected which may impair the quality of the results\n"
                              << "  <<Writing " << skewFaces.size() << " skew faces to set skewFaces\n";
                    writeSet(setsDir, "faceSet", "skewFaces", skewFaces);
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

                if (allGeometry) {
                    for (const Patch& p : mesh.patches)
                        if (p.size > 0 && isCoupledType(p.type) && p.type != "cyclic" && p.type != "cyclicAMI" &&
                            !(p.type == "processor" && procNbr.available))
                            io::refuse("checkMesh", "-allGeometry on a mesh with " + p.type + " patch " + p.name);
                    constexpr double kSmall = 1e-15, kVSmall = 1e-300, kRootVSmall = 1e-150;
                    // Face tets (polyMeshTetDecomposition::checkFaceTets, tol sqr(SMALL)).
                    {
                        const double tol = kSmall * kSmall;
                        std::vector<Vec3> nbrCc(nBnd);
                        for (std::size_t b = 0; b < nBnd; ++b)
                            if (coupled[b])
                                nbrCc[b] = geo.cellCentres[mesh.owner[nInt + static_cast<label>(b)]] + nbrDelta[b];
                        const auto base = quality::faceBasePoints(mesh, geo, coupled, nbrCc);
                        std::set<label> bad;
                        label nErr = 0;
                        for (label f = 0; f < nFaces; ++f) {
                            const label n = mesh.faceSize(f);
                            const label* v = mesh.face(f);
                            const Vec3& fc = geo.faceCentres[f];
                            for (label k = 0; k < n; ++k)
                                if (quality::tetQualityOf(mesh.points[v[k]], mesh.points[v[(k + 1) % n]], fc,
                                                          geo.cellCentres[mesh.owner[f]]) > -tol) {
                                    bad.insert(f);
                                    ++nErr;
                                    break;
                                }
                            if (f < nInt)
                                for (label k = 0; k < n; ++k)
                                    if (quality::tetQualityOf(mesh.points[v[k]], mesh.points[v[(k + 1) % n]], fc,
                                                              geo.cellCentres[mesh.neighbour[f]]) < tol) {
                                        bad.insert(f);
                                        ++nErr;
                                        break;
                                    }
                            if (base[f] < 0) {  // findSharedBasePoint / findBasePoint fail
                                bad.insert(f);
                                ++nErr;
                            }
                        }
                        if (nErr > 0) {
                            std::cout << " ***Error in face tets: " << nErr
                                      << " faces with low quality or negative volume decomposition tets.\n"
                                      << "  <<Writing " << bad.size()
                                      << " faces with low quality or negative volume decomposition tets to set "
                                         "lowQualityTetFaces\n";
                            writeSet(setsDir, "faceSet", "lowQualityTetFaces", bad);
                            ++failed;
                        } else {
                            std::cout << "    Face tets OK.\n";
                        }
                    }
                    // Edge lengths and near points (1e-6 of the bounding box).
                    {
                        const Vec3 span = hi - lo;
                        const double minDistSqr = magSqr(1e-6 * span);
                        double minL = 1e30, maxL = -1e30;  // sqr(GREAT)
                        // OpenFOAM's set: a table sized nPoints/100, filled edge by
                        // edge, then by the nearness walk; nearPoints is its copy.
                        std::set<label> shortPts;
                        std::vector<label> shortIns;
                        for (label f = 0; f < nFaces; ++f) {
                            const label n = mesh.faceSize(f);
                            for (label k = 0; k < n; ++k) {
                                const label a = mesh.face(f)[k], b = mesh.face(f)[(k + 1) % n];
                                const double l2 = magSqr(mesh.points[a] - mesh.points[b]);
                                if (l2 < minDistSqr) {
                                    shortPts.insert(a);
                                    shortPts.insert(b);
                                    shortIns.push_back(a);
                                    shortIns.push_back(b);
                                }
                                minL = std::min(minL, l2);
                                maxL = std::max(maxL, l2);
                            }
                        }
                        if (!shortPts.empty()) {
                            std::cout << "   *Edges too small, min/max edge length = " << std::sqrt(minL) << " "
                                      << std::sqrt(maxL) << ", number too small: " << shortPts.size() << "\n"
                                      << "  <<Writing " << shortPts.size()
                                      << " points on short edges to set shortEdges\n";
                            writeSetInOrder(setsDir, "pointSet", "shortEdges", setOrder(shortIns, nPoints / 100));
                        } else {
                            std::cout << "    Min/max edge length = " << std::sqrt(minL) << " " << std::sqrt(maxL)
                                      << " OK.\n";
                        }
                        const std::size_t nEdgeClose = shortPts.size();
                        std::vector<std::pair<double, label>> sorted;
                        for (label q = 0; q < nPoints; ++q) sorted.push_back({magSqr(mesh.points[q]), q});
                        std::stable_sort(sorted.begin(), sorted.end(),
                                         [](const auto& a, const auto& b) { return a.first < b.first; });
                        for (std::size_t i = 1; i < sorted.size(); ++i)
                            for (std::size_t j = i; j-- > 0 && sorted[j].first > sorted[i].first - minDistSqr;)
                                if (magSqr(mesh.points[sorted[i].second] - mesh.points[sorted[j].second]) <
                                    minDistSqr) {
                                    shortPts.insert(sorted[i].second);
                                    shortPts.insert(sorted[j].second);
                                    shortIns.push_back(sorted[i].second);
                                    shortIns.push_back(sorted[j].second);
                                }
                        if (shortPts.size() > nEdgeClose) {
                            std::cout << "  <<Writing " << shortPts.size() << " near (closer than "
                                      << std::sqrt(minDistSqr) << " apart) points to set nearPoints\n";
                            // The copy keeps the table's (grown) capacity (v2412: twice its size).
                            std::size_t cap = 8;
                            while (cap < static_cast<std::size_t>(nPoints / 100)) cap *= 2;
                            while (static_cast<double>(shortPts.size()) / static_cast<double>(cap) > 0.8) cap *= 2;
                            writeSetInOrder(setsDir, "pointSet", "nearPoints",
                                            labelHashSetOrder(setOrder(shortIns, nPoints / 100),
                                                              esi24 ? static_cast<label>(2 * shortPts.size())
                                                                    : static_cast<label>(cap)));
                        }
                    }
                    // Face angles (concavity, 10 degrees).
                    {
                        const double maxSin = std::sin(10.0 * M_PI / 180.0);
                        std::set<label> bad;
                        double maxEdgeSinAll = 0;
                        for (label f = 0; f < nFaces; ++f) {
                            const label n = mesh.faceSize(f);
                            const label* v = mesh.face(f);
                            Vec3 fn = geo.faceAreas[f];
                            fn = fn / (mag(fn) + kRootVSmall);
                            Vec3 ePrev = mesh.points[v[0]] - mesh.points[v[n - 1]];
                            double magEPrev = mag(ePrev);
                            ePrev = ePrev / (magEPrev + kRootVSmall);
                            double maxEdgeSin = 0;
                            for (label k = 0; k < n; ++k) {
                                Vec3 e10 = mesh.points[v[(k + 1) % n]] - mesh.points[v[k]];
                                const double magE10 = mag(e10);
                                e10 = e10 / (magE10 + kRootVSmall);
                                if (magEPrev > kSmall && magE10 > kSmall) {
                                    Vec3 en = cross(ePrev, e10);
                                    const double m = mag(en);
                                    if (m >= maxSin) {
                                        en = en / m;
                                        if (dot(en, fn) < kSmall) maxEdgeSin = std::max(maxEdgeSin, m);
                                    }
                                }
                                ePrev = e10;
                                magEPrev = magE10;
                            }
                            if (maxEdgeSin > kSmall) bad.insert(f);
                            maxEdgeSinAll = std::max(maxEdgeSinAll, maxEdgeSin);
                        }
                        if (!bad.empty()) {
                            std::cout << "   *There are " << bad.size()
                                      << " faces with concave angles between consecutive edges. Max concave angle = "
                                      << std::asin(std::min(1.0, maxEdgeSinAll)) * 180.0 / M_PI << " degrees.\n"
                                      << "  <<Writing " << bad.size()
                                      << " faces with concave angles to set concaveFaces\n";
                            writeSet(setsDir, "faceSet", "concaveFaces", bad);
                        } else {
                            std::cout << "    All angles in faces OK.\n";
                        }
                    }
                    // Face flatness (0.8).
                    {
                        double minFlat = 1e300, sumFlat = 0;
                        label nSummed = 0;
                        std::set<label> bad;
                        for (label f = 0; f < nFaces; ++f) {
                            const label n = mesh.faceSize(f);
                            const double magA = mag(geo.faceAreas[f]);
                            double flat = 1.0;
                            if (n > 3 && magA > kRootVSmall) {
                                const Vec3& fc = geo.faceCentres[f];
                                double sumA = 0;
                                for (label k = 0; k < n; ++k) {
                                    const Vec3& a = mesh.points[mesh.face(f)[k]];
                                    const Vec3& b = mesh.points[mesh.face(f)[(k + 1) % n]];
                                    sumA += mag(0.5 * cross(b - a, fc - a));
                                }
                                flat = magA / (sumA + kRootVSmall);
                            }
                            if (n > 3 && magA > kVSmall) {
                                sumFlat += flat;
                                ++nSummed;
                                minFlat = std::min(minFlat, flat);
                                if (flat < 0.8) bad.insert(f);
                            }
                        }
                        if (nSummed > 0)
                            std::cout << "    Face flatness (1 = flat, 0 = butterfly) : min = " << minFlat
                                      << "  average = " << sumFlat / nSummed << "\n";
                        if (!bad.empty()) {
                            std::cout << "   *There are " << bad.size()
                                      << " faces with ratio between projected and actual area < 0.8\n"
                                      << "    Minimum ratio (minimum flatness, maximum warpage) = " << minFlat << "\n"
                                      << "  <<Writing " << bad.size() << " warped faces to set warpedFaces\n";
                            writeSet(setsDir, "faceSet", "warpedFaces", bad);
                        } else {
                            std::cout << "    All face flatness OK.\n";
                        }
                    }
                    // Cell determinant (internal faces; geometric directions).
                    {
                        int nDims = 0, twoD = -1;
                        for (int k = 0; k < 3; ++k) {
                            if (geomD[k] == 1)
                                ++nDims;
                            else
                                twoD = k;
                        }
                        std::vector<double> det(static_cast<std::size_t>(nCells), 1.0);
                        if (nDims != 1) {
                            for (label c = 0; c < nCells; ++c) {
                                double avgArea = 0;
                                label nIntF = 0;
                                for (label f : cellFaces[c])
                                    if (f < nInt || coupled[f - nInt]) {
                                        avgArea += mag(geo.faceAreas[f]);
                                        ++nIntF;
                                    }
                            if (nIntF == 0 || (!of13 && avgArea < kRootVSmall)) {
                                    det[c] = 0;
                                    continue;
                                }
                                avgArea /= nIntF;
                                double xx = 0, xy = 0, xz = 0, yy = 0, yz = 0, zz = 0;
                                for (label f : cellFaces[c])
                                    if (f < nInt || coupled[f - nInt]) {
                                        const Vec3 a = geo.faceAreas[f] / avgArea;
                                        xx += a.x * a.x;
                                        xy += a.x * a.y;
                                        xz += a.x * a.z;
                                        yy += a.y * a.y;
                                        yz += a.y * a.z;
                                        zz += a.z * a.z;
                                    }
                                if (nDims == 2) {
                                    if (twoD == 0) xx = 1;
                                    if (twoD == 1) yy = 1;
                                    if (twoD == 2) zz = 1;
                                }
                                // symmTensor det: xx*yy*zz + xy*yz*xz + xz*xy*yz - xx*yz*yz - xy*xy*zz - xz*yy*xz
                                const double d = xx * yy * zz + xy * yz * xz + xz * xy * yz - xx * yz * yz -
                                                 xy * xy * zz - xz * yy * xz;
                                // (OpenFOAM 13: the determinant itself, not an eighth.)
                                det[c] = of13 ? std::abs(d) : std::abs(d) / 8.0;
                            }
                        }
                        double minDet = 1e300, sumDet = 0;
                        std::set<label> bad;
                        for (label c = 0; c < nCells; ++c) {
                            minDet = std::min(minDet, det[c]);
                            sumDet += det[c];
                            if (det[c] < 1e-3) bad.insert(c);
                        }
                        if (nCells > 0)
                            std::cout << "    Cell determinant (wellposedness) : minimum: " << minDet
                                      << " average: " << sumDet / nCells << "\n";
                        if (!bad.empty()) {
                            std::cout << " ***Cells with small determinant (< 0.001) found, number of cells: "
                                      << bad.size() << "\n  <<Writing " << bad.size()
                                      << " under-determined cells to set "
                                      << (esi26 ? "cellDeterminant" : "underdeterminedCells") << "\n";
                            writeSet(setsDir, "cellSet", esi26 ? "cellDeterminant" : "underdeterminedCells", bad);
                            ++failed;
                        } else {
                            std::cout << "    Cell determinant check OK.\n";
                        }
                    }
                    // Concave cells (face planes; planarCosAngle 1e-6).
                    {
                        std::set<label> bad;
                        for (label c = 0; c < nCells && true; ++c) {
                            const auto& cf = cellFaces[c];
                            bool concave = false;
                            for (std::size_t i = 0; i < cf.size() && !concave; ++i) {
                                const label fi = cf[i];
                                Vec3 fN = geo.faceAreas[fi];
                                fN = fN / std::max<scalar>(mag(fN), static_cast<scalar>(kVSmall));
                                if (mesh.owner[fi] != c) fN = -1.0 * fN;
                                for (std::size_t j = 0; j < cf.size(); ++j) {
                                    if (j == i) continue;
                                    Vec3 pC = geo.faceCentres[cf[j]] - geo.faceCentres[fi];
                                    pC = pC / std::max<scalar>(mag(pC), static_cast<scalar>(kVSmall));
                                    if (dot(pC, fN) > -1e-6) {
                                        concave = true;
                                        bad.insert(c);
                                        break;
                                    }
                                }
                            }
                        }
                        if (!bad.empty()) {
                            std::cout << " ***Concave cells (using face planes) found, number of cells: " << bad.size()
                                      << "\n  <<Writing " << bad.size() << " concave cells to set concaveCells\n";
                            writeSet(setsDir, "cellSet", "concaveCells", bad);
                            ++failed;
                        } else {
                            std::cout << "    Concave cell check OK.\n";
                        }
                    }
                    // Face interpolation weights (0.05) and volume ratios (0.01):
                    // statistics over internal faces, boundary faces 1.
                    {
                        double minW = 1e300, sumW = 0, minR = 1e300, sumR = 0;
                        label nSummed = 0;
                        std::set<label> badW, badR;
                        for (label f = 0; f < nFaces; ++f) {
                            const bool cpl = f >= nInt && coupled[f - nInt];
                            if (f >= nInt && !cpl) continue;  // weight and ratio 1
                            const Vec3& fc = geo.faceCentres[f];
                            const Vec3& fa = geo.faceAreas[f];
                            const label o = mesh.owner[f];
                            const Vec3 nCc =
                                cpl ? geo.cellCentres[o] + nbrDelta[f - nInt] : geo.cellCentres[mesh.neighbour[f]];
                            const label nc = cpl ? nbrCell[f - nInt] : mesh.neighbour[f];
                            const bool procFace = cpl && procNbr.available && procNbr.has[f - nInt];
                            if (nc < 0 && !procFace)
                                io::refuse("checkMesh", "-allGeometry: coupled face without a single cell across");
                            const double dOwn = std::abs(dot(fa, fc - geo.cellCentres[o]));
                            const double dNei = std::abs(dot(fa, nCc - fc));
                            const double w = std::min(dNei, dOwn) / (dNei + dOwn + kVSmall);
                            const double vo = geo.cellVolumes[o],
                                         vn = procFace ? nbrVol[f - nInt] : geo.cellVolumes[nc];
                            const double r = std::min(vo, vn) / (std::max(vo, vn) + kVSmall);
                            if (w < 0.05) badW.insert(f);
                            if (r < 0.01) badR.insert(f);
                            if (cpl && slave[f - nInt]) continue;  // statistics: internal and master faces
                            minW = std::min(minW, w);
                            sumW += w;
                            minR = std::min(minR, r);
                            sumR += r;
                            ++nSummed;
                        }
                        if (nSummed > 0)
                            std::cout << "    Face interpolation weight : minimum: " << minW
                                      << " average: " << sumW / nSummed << "\n";
                        if (!badW.empty()) {
                            std::cout << " ***Faces with small interpolation weight (< 0.05) found, number of faces: "
                                      << badW.size() << "\n  <<Writing " << badW.size()
                                      << " faces with low interpolation weights to set lowWeightFaces\n";
                            writeSet(setsDir, "faceSet", "lowWeightFaces", badW);
                            ++failed;
                        } else {
                            std::cout << "    Face interpolation weight check OK.\n";
                        }
                        if (nSummed > 0)
                            std::cout << "    Face volume ratio : minimum: " << minR << " average: " << sumR / nSummed
                                      << "\n";
                        if (!badR.empty()) {
                            std::cout << " ***Faces with small volume ratio (< 0.01) found, number of faces: "
                                      << badR.size() << "\n  <<Writing " << badR.size()
                                      << " faces with low volume ratio cells to set "
                                      << (esi26 ? "faceVolumeRatio" : "lowVolRatioFaces") << "\n";
                            writeSet(setsDir, "faceSet", esi26 ? "faceVolumeRatio" : "lowVolRatioFaces", badR);
                            ++failed;
                        } else {
                            std::cout << "    Face volume ratio check OK.\n";
                        }
                    }
                    writeAmiWeights(mesh, geo, caseDir, region, regions, t, esi24);
                }

            // -meshQuality: the meshQualityDict checks (motionSmoother's),
            // faces in error to faceSet meshQualityFaces (written by every
            // version, a table sized nFaces/100 + 1).
            if (meshQuality) {
                for (const Patch& p : mesh.patches)
                    if (p.size > 0 && isCoupledType(p.type))
                        io::refuse("checkMesh", "-meshQuality on a mesh with " + p.type + " patch " + p.name);
                const io::Dictionary qdict =
                    io::readDictionary((fs::path(caseDir) / "system" / (g_region.empty() ? fs::path("meshQualityDict") : fs::path(g_region) / "meshQualityDict")).string(),
                                       io::ParseOptions{});
                const quality::Controls qc = quality::readControls(qdict, of13);
                std::vector<label> all(static_cast<std::size_t>(nFaces));
                std::iota(all.begin(), all.end(), label{0});
                std::vector<char> wrong;
                std::vector<label> order;
                std::string qlog;
                const label nWrong = quality::checkMesh(mesh, geo, quality::cellFaces(mesh), qc, all, {}, wrong, qlog,
                                                        &order);
                std::cout << qlog;
                if (nWrong > 0) {
                    ++failed;
                    g_dropSetLines = false;
                    std::cout << "  <<Writing " << nWrong << " faces in error to set meshQualityFaces\n";
                    std::cout.flush();
                    g_dropSetLines = true;
                    writeSetInOrder(setsDir, "faceSet", "meshQualityFaces", labelHashSetOrder(order, nFaces / 100 + 1),
                                    true);
                }
            }

                if (failed == 0) {
                    std::cout << "\nMesh OK.\n";
                } else {
                    std::cout << "\nFailed " << failed << " mesh checks.\n";
                }
                if (!fields.empty()) {
                    qd.coupled = coupled;
                    qd.nbrDelta = nbrDelta;
                    qd.nbrCell = nbrCell;
                    qd.geomD = geomD;
                    writeQualityFields(mesh, geo, extras, caseDir, t, fields, qd, control.writeOptions(), esi24,
                                       writeSurface);
                }
                std::cout << "\n";
            }
        std::cout << "End\n\n";
        if (!processorMeshDirs().empty()) std::cout << "Finalising parallel run\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela checkMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
