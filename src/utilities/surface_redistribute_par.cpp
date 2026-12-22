// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela surfaceRedistributePar <surface> <follow|frozen> -parallel`:
// OpenFOAM v1912's surfaceRedistributePar on a decomposed case, matched
// black-box without MPI (the processors are the case's processor<N>
// directories):
//  - the undecomposed surface constant/triSurface/<surface> starts on the
//    master;
//  - follow: each processor's mesh bounding box, grown by
//    treeBoundBox::extend with a fresh Random(653213) on every processor,
//    and then by 1e-4 of its half span, selects the triangles that overlap
//    it (bounding boxes, then a vertex inside, then triangle against box);
//    each processor keeps those triangles in surface order with their points
//    in order of first use; -keepNonMapped leaves the master every triangle
//    no other processor took;
//  - frozen: the master keeps the whole surface, the others get none;
//  - every processor writes processor<N>/constant/triSurface/<surface>
//    (sorted by region, at the case's writePrecision) and <surface>Dict
//    (distributionType, mergeDistance, bounds).
// Refused: already decomposed surfaces, the independent and distributed
// types (they decompose the triangles with decomposeParDict).
#include "vela/utilities/surface_redistribute_par.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>
#include <stdexcept>

#ifndef VELA_SINGLE_PRECISION
#include "foam_tri_geometry.hpp"
#endif
#include "tri_surface_io.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/lagrangian/random.hpp"
#include "vela/utilities/topo_sources.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

#ifdef VELA_SINGLE_PRECISION
int runSurfaceRedistributePar(const std::vector<std::string>& /*args*/) {
    std::cerr << "--> VelaCFD FATAL ERROR (vela surfaceRedistributePar):\nunsupported [surfaceRedistributePar]: "
                 "single-precision builds (VELA_SINGLE_PRECISION)\n";
    return 2;
}
#else

namespace {

constexpr const char* kTool = "surfaceRedistributePar";
constexpr double kRootVGreat = 1e150;  // OpenFOAM's ROOTVGREAT (inverted / great boxes)

struct BBox {
    Vec3 min{kRootVGreat, kRootVGreat, kRootVGreat}, max{-kRootVGreat, -kRootVGreat, -kRootVGreat};
    void add(const Vec3& p) {
        min = {std::min(min.x, p.x), std::min(min.y, p.y), std::min(min.z, p.z)};
        max = {std::max(max.x, p.x), std::max(max.y, p.y), std::max(max.z, p.z)};
    }
    std::string text() const { return formatVector(min) + " " + formatVector(max); }
    // As a token stream writes it in a dictionary entry: "( x y z ) ( x y z )".
    std::string tokens() const {
        auto v = [](const Vec3& p) {
            return "( " + formatNumber(p.x) + " " + formatNumber(p.y) + " " + formatNumber(p.z) + " )";
        };
        return v(min) + " " + v(max);
    }
};

Vec3 toVec(const std::array<double, 3>& p) { return {p[0], p[1], p[2]}; }

BBox surfaceBox(const TriSurfaceData& s) {
    BBox b;
    for (const auto& p : s.points) b.add(toVec(p));
    return b;
}

// The faces with `include` set, their points in order of first use.
TriSurfaceData subset(const TriSurfaceData& s, const std::vector<char>& include) {
    TriSurfaceData out;
    out.regionNames = s.regionNames;
    std::vector<int> map(s.points.size(), -1);
    for (std::size_t f = 0; f < s.faces.size(); ++f) {
        if (!include[f]) continue;
        std::array<int, 3> t{};
        for (int k = 0; k < 3; ++k) {
            int& m = map[static_cast<std::size_t>(s.faces[f][k])];
            if (m < 0) {
                m = static_cast<int>(out.points.size());
                out.points.push_back(s.points[static_cast<std::size_t>(s.faces[f][k])]);
            }
            t[k] = m;
        }
        out.faces.push_back(t);
        out.region.push_back(s.region[f]);
    }
    return out;
}

// distributedTriSurfaceMesh::overlappingSurface for one box.
std::vector<char> overlapping(const TriSurfaceData& s, const BBox& bb) {
    const Vec3 mid = 0.5 * (bb.min + bb.max);
    const Vec3 half = (1.0 + 1.0e-4) * (bb.max - mid);
    octree::Box box;
    box.min = mid - half;
    box.max = mid + half;
    std::vector<char> inc(s.faces.size(), 0);
    for (std::size_t f = 0; f < s.faces.size(); ++f) {
        const auto& t = s.faces[f];
        inc[f] = trigeom::triOverlapsBox(toVec(s.points[static_cast<std::size_t>(t[0])]),
                                         toVec(s.points[static_cast<std::size_t>(t[1])]),
                                         toVec(s.points[static_cast<std::size_t>(t[2])]), box)
                     ? 1
                     : 0;
    }
    return inc;
}

void writeStats(const std::vector<TriSurfaceData>& surfs, const std::vector<BBox>* meshBb) {
    for (std::size_t p = 0; p < surfs.size(); ++p) {
        std::cout << "processor" << p << "\n";
        if (meshBb) std::cout << "\tMesh bounds          : " << (*meshBb)[p].text() << "\n";
        std::cout << "\tSurface bounding box : " << surfaceBox(surfs[p]).text() << "\n"
                  << "\tTriangles            : " << surfs[p].faces.size() << "\n"
                  << "\tVertices             : " << surfs[p].points.size() << "\n";
    }
    std::cout << "\n";
}

}  // namespace

int runSurfaceRedistributePar(const std::vector<std::string>& args) {
    std::string caseDir = ".";
    std::vector<std::string> pos;
    bool parallel = false, keepNonMapped = false;
    try {
        for (std::size_t i = 0; i < args.size(); ++i) {
            const std::string& s = args[i];
            if (s == "-case" && i + 1 < args.size()) {
                caseDir = args[++i];
            } else if (s == "-parallel") {
                parallel = true;
            } else if (s == "-keepNonMapped") {
                keepNonMapped = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela surfaceRedistributePar <surface> <follow|frozen> -parallel\n"
                             "                                  [-keepNonMapped] [-case <dir>]\n"
                             "Give every processor of a decomposed case the triangles of\n"
                             "constant/triSurface/<surface> that overlap its mesh, as OpenFOAM's\n"
                             "surfaceRedistributePar does (processor<N>/constant/triSurface).\n";
                return 0;
            } else if (s == "-decomposeParDict" || s == "-roots" || s == "-region") {
                io::refuse(kTool, s + " is not supported yet");
            } else if (!s.empty() && s[0] == '-') {
                throw std::runtime_error("unknown option " + s + " (vela surfaceRedistributePar -help)");
            } else {
                pos.push_back(s);
            }
        }
        if (pos.size() != 2) throw std::runtime_error("expected <surface> <distributionType>");
        const std::string surfName = pos[0], distType = pos[1];
        if (distType != "follow" && distType != "independent" && distType != "distributed" && distType != "frozen")
            throw std::runtime_error(distType + " is not in enumeration: 4 ( follow independent distributed frozen )");

        std::cout << "Create time\n\nReading surface from " << '"' << surfName << "\"\n\nUsing distribution method "
                  << distType << "\n\n"
                  << (keepNonMapped ? "Preserving surface outside of mesh bounds.\n\n"
                                    : "Removing surface outside of mesh bounds.\n\n");
        if (!parallel)
            throw std::runtime_error("Please run this program on the decomposed case. It will read surface " +
                                     surfName + " and decompose it such that it overlaps the mesh bounding box.");
        if (distType == "independent" || distType == "distributed")
            io::refuse(kTool, "distribution type " + distType + " (decomposes the triangles)");

        // The processors: numberOfSubdomains of system/decomposeParDict, as
        // a parallel OpenFOAM run checks it.
        std::error_code ec;
        const fs::path dpd = fs::path(caseDir) / "system" / "decomposeParDict";
        if (!io::fileExists(dpd.string()))
            throw std::runtime_error("Cannot read decomposeParDict from " + dpd.string());
        const label nSub = io::readDictionary(dpd.string()).get<label>("numberOfSubdomains");
        if (nSub < 1) throw std::runtime_error(dpd.string() + ": numberOfSubdomains must be positive");
        const std::size_t nProcs = static_cast<std::size_t>(nSub);
        for (std::size_t p = 0; p < nProcs; ++p)
            if (!fs::is_directory(fs::path(caseDir) / ("processor" + std::to_string(p)), ec))
                throw std::runtime_error("processor" + std::to_string(p) + " is missing (numberOfSubdomains " +
                                         std::to_string(nProcs) + ")");
        const io::ControlDict control = io::readControlDict(caseDir);

        std::vector<BBox> meshBb(nProcs);
        if (distType == "follow") {
            const std::string p0 = (fs::path(caseDir) / "processor0").string();
            std::string timeName = "0";
            const auto times = io::listTimes(p0);
            if (!times.empty()) timeName = io::startTimeDir(p0, control).name;
            std::cout << "Create polyMesh for time = " << timeName << "\n\n";
            for (std::size_t p = 0; p < nProcs; ++p) {
                const std::string pm =
                    io::polyMeshDir((fs::path(caseDir) / ("processor" + std::to_string(p))).string());
                const PolyMesh mesh = io::readPolyMesh(pm, nullptr, false);
                BBox b;
                for (const Vec3& x : mesh.points) b.add(x);
                // treeBoundBox::extend(Random(653213), 1e-3), a fresh
                // generator on every processor.
                lagrangian::CloudRandom rnd(653213);
                const double s = 1e-3;
                Vec3 span = b.max - b.min;
                const double minSpan = s * mag(span);
                span = {std::max(span.x, minSpan), std::max(span.y, minSpan), std::max(span.z, minSpan)};
                const double r0 = rnd.sample01(), r1 = rnd.sample01(), r2 = rnd.sample01();
                b.min = b.min - Vec3{(s * r0) * span.x, (s * r1) * span.y, (s * r2) * span.z};
                const double r3 = rnd.sample01(), r4 = rnd.sample01(), r5 = rnd.sample01();
                b.max = b.max + Vec3{(s * r3) * span.x, (s * r4) * span.y, (s * r5) * span.z};
                meshBb[p] = b;
            }
        }

        const fs::path local = fs::path("processor0") / "constant" / "triSurface" / surfName;
        if (io::fileExists((fs::path(caseDir) / local).string()))
            io::refuse(kTool, "an already decomposed surface (" + local.string() + ")");
        const fs::path global = fs::path(caseDir) / "constant" / "triSurface" / surfName;
        if (!io::fileExists(global.string())) throw std::runtime_error("cannot find surface " + global.string());
        const std::string caseName = fs::absolute(caseDir).lexically_normal().filename().string().empty()
                                         ? fs::absolute(caseDir).lexically_normal().parent_path().filename().string()
                                         : fs::absolute(caseDir).lexically_normal().filename().string();
        std::cout << "Loading undecomposed surface \"" << caseName << "/constant/triSurface/" << surfName
                  << "\" on master only\n";
        const TriSurfaceData master = readTriSurface(global.string(), kTool);

        std::vector<TriSurfaceData> surfs(nProcs);
        surfs[0] = master;
        for (std::size_t p = 1; p < nProcs; ++p) surfs[p].regionNames = master.regionNames;
        // The dictionary bounds before redistribution: the master holds all.
        std::vector<BBox> dictBb(nProcs);
        dictBb[0].min = {-kRootVGreat, -kRootVGreat, -kRootVGreat};
        dictBb[0].max = {kRootVGreat, kRootVGreat, kRootVGreat};

        const bool follow = distType == "follow";
        std::cout << "Before redistribution:\n";
        writeStats(surfs, follow ? &meshBb : nullptr);
        std::cout << "Redistributing surface\n\n";
        if (follow) {
            std::vector<std::vector<char> > send(nProcs);
            for (std::size_t p = 0; p < nProcs; ++p) send[p] = overlapping(master, meshBb[p]);
            if (keepNonMapped) {
                std::vector<char> inc(master.faces.size(), 1);
                for (std::size_t p = 1; p < nProcs; ++p)
                    for (std::size_t f = 0; f < inc.size(); ++f)
                        if (send[p][f]) inc[f] = 0;
                for (std::size_t f = 0; f < inc.size(); ++f)
                    if (send[0][f]) inc[f] = 1;
                send[0] = inc;
            }
            for (std::size_t p = 0; p < nProcs; ++p) surfs[p] = subset(master, send[p]);
            dictBb = meshBb;
        }
        std::cout << "\n";
        std::cout << "After redistribution:\n";
        writeStats(surfs, follow ? &meshBb : nullptr);

        std::cout << "Writing surface.\n\n";
        io::WriteOptions wo = control.writeOptions();
        wo.binary = false;
        for (std::size_t p = 0; p < nProcs; ++p) {
            const fs::path dir = fs::path(caseDir) / ("processor" + std::to_string(p)) / "constant" / "triSurface";
            fs::create_directories(dir, ec);
            writeTriSurface(surfs[p], (dir / surfName).string(), true, control.writePrecision);
            std::string d = io::fileHeader("dictionary", "constant/triSurface", surfName + "Dict", wo);
            d += "distributionType " + distType + ";\n\nmergeDistance   1e-15;\n\nbounds          1 " + "( " +
                 dictBb[p].tokens() + " );\n";
            d += io::fileFooter();
            io::writeFileContents((dir / (surfName + "Dict")).string(), d, false);
        }
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cout.flush();
        std::cerr << "--> VelaCFD FATAL ERROR (vela surfaceRedistributePar):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

#endif  // VELA_SINGLE_PRECISION

}  // namespace vela::utilities
