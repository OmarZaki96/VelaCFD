// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// surfaceCheck as OpenFOAM v1912 runs it: statistics, region sizes, illegal
// (degenerate or duplicate) triangles, a triangle-quality histogram, edge
// lengths, nearby points, open and multiply connected edges, connected parts
// and consistently oriented zones. Parts and zones are written as
// <base>.vtp (binary XML PolyData) and <base>_<i>.obj / <base>_normal_<i>.obj
// like OpenFOAM writes them.

#include "vela/utilities/surface_check.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../functionObjects/vtk_xml.hpp"
#include "primitive_patch.hpp"
#include "tri_surface_io.hpp"
#include "vela/io/notices.hpp"

namespace vela::utilities {

namespace {

constexpr const char* kTool = "vela surfaceCheck";
constexpr double kSmall = 1e-15, kVSmall = 1e-300, kGreat = 1e15;
const double kRootVSmall = std::sqrt(1e-300);

using P3 = std::array<double, 3>;

P3 sub(const P3& a, const P3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
double dot(const P3& a, const P3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
P3 cross(const P3& a, const P3& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
double mag(const P3& a) { return std::sqrt(dot(a, a)); }

std::string num(double v) {
    char buf[64];
    std::snprintf(buf, sizeof buf, "%.6g", v);
    return buf;
}
std::string vec(const P3& v) { return "(" + num(v[0]) + " " + num(v[1]) + " " + num(v[2]) + ")"; }

std::string triText(const std::array<int, 3>& f, int region) {
    return "((" + std::to_string(f[0]) + " " + std::to_string(f[1]) + " " + std::to_string(f[2]) + ") " +
           std::to_string(region) + ")";
}

// Foam::labelList written to a file (Ostream operator<<, ASCII).
std::string labelListText(const std::vector<label>& l) {
    std::string s;
    if (l.size() <= 10) {
        s = std::to_string(l.size()) + "(";
        for (std::size_t i = 0; i < l.size(); ++i) s += (i ? " " : "") + std::to_string(l[i]);
        return s + ")";
    }
    s = "\n" + std::to_string(l.size()) + "\n(\n";
    for (label v : l) s += std::to_string(v) + "\n";
    return s + ")\n";
}

struct Surface {
    TriSurfaceData s;
    std::vector<std::string> names;
    PrimitivePatch pp{std::vector<std::vector<label>>{}};
    std::vector<P3> localPoints;
};

// triangle::quality (via circumRadius).
double triQuality(const P3& a, const P3& b, const P3& c) {
    const double d1 = dot(sub(c, a), sub(b, a));
    const P3 cb = sub(c, b);
    const double d2 = dot(P3{-cb[0], -cb[1], -cb[2]}, sub(b, a));
    const double d3 = dot(sub(c, a), sub(c, b));
    const double denom = d2 * d3 + d3 * d1 + d1 * d2;
    double cr;
    if (std::fabs(denom) < kVSmall) {
        cr = kGreat;
    } else {
        const double x = (d1 + d2) * (d2 + d3) * (d3 + d1) / denom;
        cr = 0.5 * std::sqrt(std::min(kGreat, std::max(0.0, x)));
    }
    if (cr < kRootVSmall) return kSmall;
    const P3 n = cross(sub(b, a), sub(c, a));
    const double area = mag(P3{0.5 * n[0], 0.5 * n[1], 0.5 * n[2]});
    return area / (cr * cr * 3.0 * std::sqrt(3.0) / 4.0);
}

void validTriWarning(int line, const std::string& msg) {
    std::cout << "--> FOAM Warning : \n    From function static bool Foam::triSurfaceTools::validTri(const "
                 "Foam::triSurface&, Foam::label, bool)\n    in file triSurface/triSurfaceTools/triSurfaceTools.C at "
                 "line "
              << line << "\n    " << msg << "\n";
}

// triSurfaceTools::validTri.
bool validTri(const Surface& S, std::size_t fi, bool verbose) {
    const auto& f = S.s.faces[fi];
    const int region = S.s.region[fi];
    auto coords = [&] {
        return "3(" + vec(S.s.points[static_cast<std::size_t>(f[0])]) + " " +
               vec(S.s.points[static_cast<std::size_t>(f[1])]) + " " + vec(S.s.points[static_cast<std::size_t>(f[2])]) +
               ")";
    };
    if (f[0] == f[1] || f[0] == f[2] || f[1] == f[2]) {
        if (verbose)
            validTriWarning(2728, "triangle " + std::to_string(fi) + " uses non-unique vertices " + triText(f, region) +
                                      " coords:" + coords());
        return false;
    }
    for (label nbr : S.pp.faceFaces[fi]) {
        if (nbr <= static_cast<label>(fi)) continue;
        const auto& g = S.s.faces[static_cast<std::size_t>(nbr)];
        auto in = [&](int v) { return v == g[0] || v == g[1] || v == g[2]; };
        if (in(f[0]) && in(f[1]) && in(f[2])) {
            if (verbose)
                validTriWarning(2762, "triangle " + std::to_string(fi) + " vertices " + triText(f, region) +
                                          " has the same vertices as triangle " + std::to_string(nbr) + " vertices " +
                                          triText(g, S.s.region[static_cast<std::size_t>(nbr)]) +
                                          " coords:" + coords());
            return false;
        }
    }
    return true;
}

// Zones flood-filled from the lowest unzoned face across non-border edges
// (triSurface::markZones, PatchTools::markZones).
int markZones(const PrimitivePatch& pp, const std::vector<char>& border, std::vector<int>& zone) {
    const std::size_t nF = pp.faceEdges.size();
    zone.assign(nF, -1);
    int z = 0;
    for (std::size_t start = 0;; ++z) {
        while (start < nF && zone[start] != -1) ++start;
        if (start >= nF) break;
        zone[start] = z;
        std::vector<label> changed{static_cast<label>(start)};
        while (!changed.empty()) {
            std::vector<label> next;
            for (label f : changed)
                for (label e : pp.faceEdges[static_cast<std::size_t>(f)]) {
                    if (border[static_cast<std::size_t>(e)]) continue;
                    for (label g : pp.edgeFaces[static_cast<std::size_t>(e)])
                        if (zone[static_cast<std::size_t>(g)] == -1) {
                            zone[static_cast<std::size_t>(g)] = z;
                            next.push_back(g);
                        }
                }
            changed.swap(next);
        }
    }
    return z;
}

// face::edgeDirection: +1 when e runs along the face, -1 against, 0 absent.
int edgeDirection(const std::vector<label>& f, const std::array<label, 2>& e) {
    const std::size_t n = f.size();
    for (std::size_t i = 0; i < n; ++i) {
        if (f[i] != e[0]) continue;
        if (f[(i + 1) % n] == e[1]) return 1;
        if (f[(i + n - 1) % n] == e[1]) return -1;
        return 0;
    }
    return 0;
}

std::string fileNamePath(const std::string& f) {
    const std::size_t slash = f.find_last_of('/');
    if (slash == std::string::npos) return ".";
    if (slash == 0) return "/";
    return f.substr(0, slash);
}
std::string fileNameName(const std::string& f) {
    const std::size_t slash = f.find_last_of('/');
    return slash == std::string::npos ? f : f.substr(slash + 1);
}
// fileName::ext / lessExt (no extension when the dot leads the name).
std::string extOf(const std::string& name) {
    const std::size_t dot = name.find_last_of("./");
    if (dot == std::string::npos || dot == 0 || name[dot] == '/') return "";
    return name.substr(dot + 1);
}
std::string lessExt(const std::string& name) {
    const std::size_t dot = name.find_last_of("./");
    if (dot == std::string::npos || dot == 0 || name[dot] == '/') return name;
    return name.substr(0, dot);
}
std::string joinPath(const std::string& a, const std::string& b) { return a.empty() ? b : a + "/" + b; }

// vtk surfaceWriter (binary XML PolyData) of the whole surface with one
// integer cell field.
std::string writeZoning(const Surface& S, const std::vector<int>& zone, const std::string& field,
                        const std::string& outBase) {
    const std::string file = outBase + ".vtp";
    std::ofstream os(file, std::ios::binary);
    if (!os) throw std::runtime_error("cannot write " + file);
    std::vector<float> pts;
    for (const auto& p : S.s.points)
        for (double c : p) pts.push_back(static_cast<float>(c));
    std::vector<std::int32_t> conn, offs, vals(zone.begin(), zone.end());
    for (const auto& f : S.s.faces) {
        for (int v : f) conn.push_back(v);
        offs.push_back(static_cast<std::int32_t>(conn.size()));
    }
    os << "<?xml version='1.0'?>\n<!-- " << lessExt(fileNameName(outBase)) << " -->\n"
       << "<VTKFile type='PolyData' version='0.1' byte_order='LittleEndian' header_type='UInt64'>\n"
       << "  <PolyData>\n    <Piece NumberOfPoints='" << S.s.points.size() << "' NumberOfPolys='" << S.s.faces.size()
       << "'>\n      <Points>\n        <DataArray type='Float32' Name='Points' NumberOfComponents='3' "
          "format='binary'>\n";
    functionObjects::vtkxml::writeData(os, pts, false, 6);
    os << "        </DataArray>\n      </Points>\n      <Polys>\n"
       << "        <DataArray type='Int32' Name='connectivity' format='binary'>\n";
    {
        // OpenFOAM v1912 gives the connectivity block a byte count four times
        // too large (the data itself is right).
        const std::uint64_t n = conn.size() * sizeof(std::int32_t), header = 4 * n;
        std::vector<unsigned char> bytes(sizeof(header) + n);
        std::memcpy(bytes.data(), &header, sizeof(header));
        if (n > 0) std::memcpy(bytes.data() + sizeof(header), conn.data(), n);
        os << functionObjects::vtkxml::base64(bytes) << "\n";
    }
    os << "        </DataArray>\n        <DataArray type='Int32' Name='offsets' format='binary'>\n";
    functionObjects::vtkxml::writeData(os, offs, false, 6);
    os << "        </DataArray>\n      </Polys>\n      <CellData>\n"
       << "        <DataArray type='Int32' Name='" << field << "' format='binary'>\n";
    functionObjects::vtkxml::writeData(os, vals, false, 6);
    os << "        </DataArray>\n      </CellData>\n    </Piece>\n  </PolyData>\n</VTKFile>\n";
    std::cout << "Wrote zoning to \"" << file << "\"\n\n";
    return file;
}

// triSurface::subsetMesh of each zone, written as OBJ.
void writeParts(const Surface& S, int nZones, const std::vector<int>& zone, const std::string& outBase) {
    for (int z = 0; z < nZones; ++z) {
        TriSurfaceData sub;
        sub.regionNames = S.names;
        std::vector<int> map(S.s.points.size(), -1);
        for (std::size_t f = 0; f < S.s.faces.size(); ++f) {
            if (zone[f] != z) continue;
            // triSurface::subsetMeshMap: points in order of first use.
            std::array<int, 3> t{};
            for (std::size_t k = 0; k < 3; ++k) {
                const std::size_t v = static_cast<std::size_t>(S.s.faces[f][k]);
                if (map[v] < 0) {
                    map[v] = static_cast<int>(sub.points.size());
                    sub.points.push_back(S.s.points[v]);
                }
                t[k] = map[v];
            }
            sub.faces.push_back(t);
            sub.region.push_back(S.s.region[f]);
        }
        const std::string name = outBase + "_" + std::to_string(z) + ".obj";
        std::cout << "writing part " << z << " size " << sub.faces.size() << " to \"" << name << "\"\n";
        writeTriSurface(sub, name, false, 6);
    }
}

}  // namespace

int runSurfaceCheck(const std::vector<std::string>& argv) {
    try {
        std::string input;
        bool splitNonManifold = false, blockMesh = false;
        long outputThreshold = 10;
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            auto value = [&]() -> const std::string& {
                if (i + 1 >= argv.size()) throw std::runtime_error(s + " needs a value");
                return argv[++i];
            };
            if (s == "-splitNonManifold") {
                splitNonManifold = true;
            } else if (s == "-verbose") {
                // Accepted and unused, as in OpenFOAM v1912.
            } else if (s == "-blockMesh") {
                blockMesh = true;
            } else if (s == "-outputThreshold") {
                const std::string v = value();
                std::size_t used = 0;
                try {
                    outputThreshold = std::stol(v, &used);
                } catch (const std::exception&) {
                    used = 0;
                }
                if (used == 0 || used != v.size()) throw std::runtime_error("cannot read -outputThreshold " + v);
            } else if (s == "-checkSelfIntersection") {
                io::refuse(kTool, "-checkSelfIntersection");
            } else if (s == "-writeSets") {
                io::refuse(kTool, "-writeSets");
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela surfaceCheck [-blockMesh] [-splitNonManifold] [-outputThreshold <n>]\n"
                             "                         [-verbose] <surface>\n"
                             "Check the geometric and topological quality of a surface, as OpenFOAM's\n"
                             "surfaceCheck does (same report and files).\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, "option " + s);
            } else if (input.empty()) {
                input = s;
            } else {
                throw std::runtime_error("unexpected argument " + s);
            }
        }
        if (input.empty()) throw std::runtime_error("expected the input surface file");

        std::cout << "Reading surface from \"" << input << "\" ...\n\n";
        Surface S;
        S.s = readTriSurface(input, kTool);
        S.names = patchNames(S.s);
        {
            std::vector<std::vector<label>> faces(S.s.faces.size());
            for (std::size_t f = 0; f < S.s.faces.size(); ++f)
                faces[f] = {S.s.faces[f][0], S.s.faces[f][1], S.s.faces[f][2]};
            S.pp = PrimitivePatch(faces);
            for (label mp : S.pp.meshPoints) S.localPoints.push_back(S.s.points[static_cast<std::size_t>(mp)]);
        }
        const std::size_t nFaces = S.s.faces.size();
        std::cout << "Statistics:\n";
        writeTriSurfaceStats(S.s, std::cout);
        std::cout << "\n";

        std::string base = fileNameName(input);
        const std::string fileType = extOf(base);
        base = lessExt(base);
        if (fileType == "gz") base = lessExt(base);
        const std::string path = fileNamePath(input);

        if (blockMesh) {
            P3 lo{kGreat * 1e135, kGreat * 1e135, kGreat * 1e135}, hi{-lo[0], -lo[1], -lo[2]};
            for (const auto& p : S.s.points)
                for (int k = 0; k < 3; ++k) lo[k] = std::min(lo[k], p[k]), hi[k] = std::max(hi[k], p[k]);
            const P3 corners[8] = {{lo[0], lo[1], lo[2]}, {hi[0], lo[1], lo[2]}, {hi[0], hi[1], lo[2]},
                                   {lo[0], hi[1], lo[2]}, {lo[0], lo[1], hi[2]}, {hi[0], lo[1], hi[2]},
                                   {hi[0], hi[1], hi[2]}, {lo[0], hi[1], hi[2]}};
            std::cout << "// blockMeshDict info\n\nvertices\n(\n";
            for (const P3& c : corners) std::cout << "    " << vec(c) << "\n";
            std::cout << ");\n\nblocks\n(\n    hex (0 1 2 3 4 5 6 7) (10 10 10) simpleGrading (1 1 1)\n);\n\n"
                      << "edges\n();\npatches\n();\n\n// end blockMeshDict info\n\n";
        }

        {
            std::vector<long> regionSize(S.names.size(), 0);
            for (int r : S.s.region) ++regionSize[static_cast<std::size_t>(r)];
            std::cout << "Region\tSize\n------\t----\n";
            for (std::size_t r = 0; r < S.names.size(); ++r) std::cout << S.names[r] << '\t' << regionSize[r] << "\n";
            std::cout << "\n\n";
        }

        {
            std::vector<label> illegal;
            for (std::size_t f = 0; f < nFaces; ++f)
                if (!validTri(S, f, false)) illegal.push_back(static_cast<label>(f));
            if (!illegal.empty()) {
                std::cout << "Surface has " << illegal.size() << " illegal triangles.\n";
                if (outputThreshold > 0) {
                    for (std::size_t i = 0; i < illegal.size(); ++i) {
                        validTri(S, static_cast<std::size_t>(illegal[i]), true);
                        if (static_cast<long>(i) >= outputThreshold) {
                            std::cout << "Suppressing further warning messages. Use -outputThreshold to increase "
                                         "number of warnings.\n";
                            break;
                        }
                    }
                    std::ofstream str("illegalFaces");
                    std::cout << "Dumping conflicting face labels to \"illegalFaces\"\n"
                                 "Paste this into the input for surfaceSubset\n";
                    str << labelListText(illegal);
                }
            } else {
                std::cout << "Surface has no illegal triangles.\n";
            }
            std::cout << "\n";
        }

        {
            std::vector<double> q(nFaces, 0.0);
            for (std::size_t f = 0; f < nFaces; ++f) {
                const auto& t = S.s.faces[f];
                if (t[0] == t[1] || t[0] == t[2] || t[1] == t[2]) continue;
                q[f] =
                    triQuality(S.s.points[static_cast<std::size_t>(t[0])], S.s.points[static_cast<std::size_t>(t[1])],
                               S.s.points[static_cast<std::size_t>(t[2])]);
            }
            const int nBins = 20;
            std::vector<long> bins(nBins, 0);
            const double binDist = nBins / (1.0 - 0.0);
            for (double v : q) {
                long index;
                if (std::fabs(v - 0.0) < kSmall) {
                    index = 0;
                } else if (v >= 1.0 - kSmall) {
                    index = nBins - 1;
                } else {
                    index = static_cast<long>((v - 0.0) * binDist);
                    if (index < 0 || index >= nBins)
                        io::refuse(kTool, "a triangle quality outside 0 .. 1 (OpenFOAM warns)");
                }
                ++bins[static_cast<std::size_t>(index)];
            }
            std::cout << "Triangle quality (equilateral=1, collapsed=0):\n";
            const double dist = (1.0 - 0.0) / 20.0;
            double lo = 0;
            for (int b = 0; b < nBins; ++b) {
                std::cout << "    " << num(lo) << " .. " << num(lo + dist) << "  : "
                          << num(1.0 / static_cast<double>(nFaces) *
                                 static_cast<double>(bins[static_cast<std::size_t>(b)]))
                          << "\n";
                lo += dist;
            }
            std::cout << "\n";
            std::size_t iMin = 0, iMax = 0;
            for (std::size_t f = 1; f < nFaces; ++f) {
                if (q[f] < q[iMin]) {
                    iMin = f;
                } else if (q[iMax] < q[f]) {
                    iMax = f;
                }
            }
            std::cout << "    min " << num(q[iMin]) << " for triangle " << iMin << "\n    max " << num(q[iMax])
                      << " for triangle " << iMax << "\n\n";
            if (q[iMin] < kSmall) {
                std::cout << "--> FOAM Warning : \n    From function int main(int, char**)\n    in file "
                             "surfaceCheck.C at line 593\n    Minimum triangle quality is "
                          << num(q[iMin]) << ". This might give problems in self-intersection testing later on.\n";
            }
            if (outputThreshold > 0) {
                std::vector<label> bad;
                for (std::size_t f = 0; f < nFaces; ++f)
                    if (q[f] < 1e-11) bad.push_back(static_cast<label>(f));
                if (!bad.empty()) {
                    std::ofstream str("badFaces");
                    std::cout << "Dumping bad quality faces to \"badFaces\"\nPaste this into the input for "
                                 "surfaceSubset\n\n\n";
                    str << labelListText(bad);
                }
            }
        }

        const auto& edges = S.pp.edges;
        {
            std::vector<double> len(edges.size());
            for (std::size_t e = 0; e < edges.size(); ++e)
                len[e] = mag(sub(S.localPoints[static_cast<std::size_t>(edges[e][1])],
                                 S.localPoints[static_cast<std::size_t>(edges[e][0])]));
            std::size_t iMin = 0, iMax = 0;
            for (std::size_t e = 1; e < edges.size(); ++e) {
                if (len[e] < len[iMin]) {
                    iMin = e;
                } else if (len[iMax] < len[e]) {
                    iMax = e;
                }
            }
            auto pts = [&](std::size_t e) {
                return vec(S.localPoints[static_cast<std::size_t>(edges[e][0])]) +
                       vec(S.localPoints[static_cast<std::size_t>(edges[e][1])]);
            };
            std::cout << "Edges:\n    min " << num(len[iMin]) << " for edge " << iMin << " points " << pts(iMin)
                      << "\n    max " << num(len[iMax]) << " for edge " << iMax << " points " << pts(iMax) << "\n\n";
        }

        {
            P3 lo{1e150, 1e150, 1e150}, hi{-1e150, -1e150, -1e150};
            for (const auto& p : S.localPoints)
                for (int k = 0; k < 3; ++k) lo[k] = std::min(lo[k], p[k]), hi[k] = std::max(hi[k], p[k]);
            const P3 span = sub(hi, lo);
            const double smallDim = 1e-6 * mag(span);
            std::cout << "Checking for points less than 1e-6 of bounding box (" << vec(span) << " metre) apart.\n";
            std::vector<double> mags(S.localPoints.size());
            for (std::size_t i = 0; i < mags.size(); ++i) mags[i] = mag(S.localPoints[i]);
            std::vector<std::size_t> order(mags.size());
            std::iota(order.begin(), order.end(), std::size_t{0});
            std::stable_sort(order.begin(), order.end(),
                             [&](std::size_t a, std::size_t b) { return mags[a] < mags[b]; });
            long nClose = 0;
            for (std::size_t i = 1; i < order.size(); ++i) {
                const std::size_t pti = order[i], prev = order[i - 1];
                const double d = mag(sub(S.localPoints[pti], S.localPoints[prev]));
                if (d >= smallDim) continue;
                label edgei = -1;
                for (label pe : S.pp.pointEdges[pti]) {
                    const auto& e = edges[static_cast<std::size_t>(pe)];
                    if (e[0] == static_cast<label>(prev) || e[1] == static_cast<label>(prev)) {
                        edgei = pe;
                        break;
                    }
                }
                if (nClose < outputThreshold) {
                    std::cout << (edgei == -1 ? "    close unconnected points " : "    small edge between points ")
                              << pti << ' ' << vec(S.localPoints[pti]) << " and " << prev << ' '
                              << vec(S.localPoints[prev]) << " distance:" << num(d) << "\n";
                } else if (nClose == outputThreshold) {
                    std::cout << "Suppressing further warning messages. Use -outputThreshold to increase number of "
                                 "warnings.\n";
                }
                ++nClose;
            }
            std::cout << "Found " << nClose << " nearby points.\n\n";
        }

        const auto& edgeFaces = S.pp.edgeFaces;
        {
            std::size_t nOpen = 0, nMult = 0, nProblem = 0;
            for (const auto& ef : edgeFaces)
                if (ef.size() == 1) ++nOpen, ++nProblem;
            for (const auto& ef : edgeFaces)
                if (ef.size() > 2) ++nMult, nProblem += ef.size();
            if (nOpen || nMult) {
                std::cout << "Surface is not closed since not all edges (" << edgeFaces.size()
                          << ") connected to two faces:\n    connected to one face : " << nOpen
                          << "\n    connected to >2 faces : " << nMult << "\nConflicting face labels:" << nProblem
                          << "\n";
            } else {
                std::cout << "Surface is closed. All edges connected to two faces.\n";
            }
            std::cout << "\n";
        }

        const std::string outBase = joinPath(path, base);
        {
            std::vector<char> border(edges.size(), 0);
            if (splitNonManifold)
                for (std::size_t e = 0; e < edges.size(); ++e) border[e] = edgeFaces[e].size() > 2;
            std::vector<int> zone;
            const int nZones = markZones(S.pp, border, zone);
            std::cout << "Number of unconnected parts : " << nZones << "\n";
            if (nZones > 1 && outputThreshold > 0) {
                std::cout << "Splitting surface into parts ...\n\n";
                writeZoning(S, zone, "zone", outBase);
                if (nZones > outputThreshold) std::cout << "Limiting number of files to " << outputThreshold << "\n";
                writeParts(S, static_cast<int>(std::min<long>(outputThreshold, nZones)), zone, outBase);
            }
        }

        {
            // PatchTools::checkOrientation: edges whose two faces run along it
            // the same way, and edges with more than two faces.
            std::vector<char> border(edges.size(), 0);
            for (std::size_t e = 0; e < edges.size(); ++e) {
                const auto& ef = edgeFaces[e];
                if (ef.size() == 2) {
                    if (edgeDirection(S.pp.localFaces[static_cast<std::size_t>(ef[0])], edges[e]) ==
                        edgeDirection(S.pp.localFaces[static_cast<std::size_t>(ef[1])], edges[e]))
                        border[e] = 1;
                } else if (ef.size() != 1) {
                    border[e] = 1;
                }
            }
            std::vector<int> zone;
            const int nZones = markZones(S.pp, border, zone);
            std::cout << "\nNumber of zones (connected area with consistent normal) : " << nZones << "\n";
            if (nZones > 1) {
                std::cout << "More than one normal orientation.\n";
                if (outputThreshold > 0) {
                    writeZoning(S, zone, "normal", outBase);
                    if (nZones > outputThreshold)
                        std::cout << "Limiting number of files to " << outputThreshold << "\n";
                    writeParts(S, static_cast<int>(std::min<long>(outputThreshold, nZones)), zone, outBase + "_normal");
                }
            }
            std::cout << "\n";
        }

        std::cout << "\nEnd\n\n" << std::flush;
        return 0;
    } catch (const std::exception& e) {
        std::cout.flush();
        std::cerr << "--> VelaCFD FATAL ERROR (" << kTool << "):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

}  // namespace vela::utilities
