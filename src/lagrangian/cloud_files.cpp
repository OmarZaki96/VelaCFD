// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/lagrangian/cloud_files.hpp"

#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>

#include "vela/io/case.hpp"
#include "vela/io/parser.hpp"
#include "vela/lagrangian/tracking.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/utilities/cloud_files.hpp"

namespace vela::lagrangian {

namespace {
constexpr double kSmall = 1e-15;
constexpr double kRootVSmall = 1e-150;
struct D3 {
    double x = 0, y = 0, z = 0;
};
D3 d3(const Vec3& v) { return {double(v.x), double(v.y), double(v.z)}; }
Vec3 v3(const D3& v) { return Vec3{static_cast<scalar>(v.x), static_cast<scalar>(v.y), static_cast<scalar>(v.z)}; }
D3 operator+(const D3& a, const D3& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
D3 operator-(const D3& a, const D3& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
D3 operator*(double s, const D3& a) { return {s * a.x, s * a.y, s * a.z}; }
D3 operator/(const D3& a, double s) { return {a.x / s, a.y / s, a.z / s}; }
double dot(const D3& a, const D3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
D3 cross(const D3& a, const D3& b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
double mag(const D3& a) { return std::sqrt(dot(a, a)); }
D3 normalised(const D3& a) {
    const double s = mag(a);
    return s < kRootVSmall ? D3{} : a / s;
}
}  // namespace

std::string cloudNumber(double x, int prec) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*g", prec, x);
    return buf;
}

void writeFoamHeader(std::ostream& os, const std::string& cls, const std::string& loc, const std::string& obj) {
    os << "/*--------------------------------*- C++ -*----------------------------------*\\\n"
          "  VelaCFD                                                                    \n"
          "\\*---------------------------------------------------------------------------*/\n"
          "FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       "
       << cls << ";\n    location    \"" << loc << "\";\n    object      " << obj
       << ";\n}\n// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //\n\n";
}

void writeCloudList(const std::string& path, const std::string& cls, const std::string& loc, const std::string& obj,
                    const std::vector<std::string>& items, bool allowUniform) {
    std::ofstream os(path);
    writeFoamHeader(os, cls, loc, obj);
    // As OpenFOAM: positions as Cloud::writePositions ("N\n(\n...)"), other
    // fields as UList::writeList ("N{v}" when equal, "N(a b)" on one line up
    // to one entry or, for contiguous types, ten; allowUniform false marks
    // a non-contiguous list).
    const bool positions = obj == "positions" || obj == "coordinates";
    bool uniform = !positions && allowUniform && items.size() > 1;
    for (std::size_t k = 1; uniform && k < items.size(); ++k) uniform = items[k] == items[0];
    const bool oneLine = !positions && (items.size() <= 1 || (allowUniform && items.size() <= 10));
    if (uniform) {
        os << items.size() << "{" << items[0] << "}";
    } else if (oneLine) {
        os << items.size() << "(";
        for (std::size_t k = 0; k < items.size(); ++k) os << (k ? " " : "") << items[k];
        os << ")";
    } else {
        os << (positions ? "" : "\n") << items.size() << "\n(\n";
        for (const auto& x : items) os << x << "\n";
        os << ")\n";
    }
    os << "\n\n// ************************************************************************* //\n";
}

std::string cloudFileText(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("cannot read " + path);
    std::stringstream ss;
    ss << in.rdbuf();
    std::string t = ss.str();
    // A binary list (writeFormat binary): its text form.
    const std::size_t ff = t.find("FoamFile");
    const std::size_t close = ff == std::string::npos ? ff : t.find('}', ff);
    if (close != std::string::npos) {
        const std::string h = t.substr(ff, close - ff);
        const std::size_t f = h.find("format");
        if (f != std::string::npos && h.find("binary", f) != std::string::npos &&
            h.find("binary", f) < h.find(';', f)) {
            const utilities::cloud::ListFile l = utilities::cloud::readList(path);
            io::WriteOptions o;
            o.precision = 0;  // shortest text that reads back exactly
            t = utilities::cloud::listText(l, "", o);
        }
    }
    return t;
}

void binaryCloudFiles(const std::string& dir, const std::string& location) {
    io::WriteOptions o;
    o.binary = true;
    for (const auto& e : std::filesystem::directory_iterator(dir)) {
        if (!e.is_regular_file()) continue;
        const std::string path = e.path().string();
        const std::string cls = utilities::cloud::fileClass(path);
        if (!utilities::cloud::supported(cls, e.path().filename().string())) continue;
        const utilities::cloud::ListFile l = utilities::cloud::readList(path);
        utilities::cloud::writeList(path, l, location, o);
    }
}

std::vector<std::string> cloudListTokens(const std::string& path) {
    const std::string t = cloudFileText(path);
    std::string clean;
    for (std::size_t i = 0; i < t.size(); ++i) {
        if (t.compare(i, 2, "//") == 0) {
            while (i < t.size() && t[i] != '\n') ++i;
        } else if (t.compare(i, 2, "/*") == 0) {
            const std::size_t e = t.find("*/", i + 2);
            i = e == std::string::npos ? t.size() : e + 1;
        } else {
            clean += t[i];
        }
    }
    const std::size_t h = clean.find("FoamFile");
    if (h != std::string::npos) clean.erase(0, clean.find('}', h) + 1);
    std::vector<std::string> tok;
    std::string cur;
    for (char ch : clean) {
        if (std::isspace(static_cast<unsigned char>(ch)) || ch == '(' || ch == ')' || ch == '{' || ch == '}' ||
            ch == ';') {
            if (!cur.empty()) tok.push_back(cur), cur.clear();
            if (ch == '(' || ch == ')' || ch == '{' || ch == '}') tok.emplace_back(1, ch);
        } else {
            cur += ch;
        }
    }
    if (!cur.empty()) tok.push_back(cur);
    return tok;
}

double readOfScalar(const std::string& t) {
    // An integer token is read as a label: "-0" is +0.
    if (!t.empty() && t.find_first_not_of("0123456789", t[0] == '-' || t[0] == '+' ? 1 : 0) == std::string::npos &&
        t.size() < 10)
        return static_cast<double>(std::stoll(t));
    std::size_t used = 0;
    // OpenFOAM 13 reads with strtod (v1912: strtold, then rounded to
    // double, which can differ in the last bit).
    if (io::foundationDialect()) {
        char* end = nullptr;
        const double d = std::strtod(t.c_str(), &end);
        if (t.empty() || end != t.c_str() + t.size()) throw std::runtime_error("bad number '" + t + "'");
        return d;
    }
    const long double v = std::stold(t, &used);
    if (used != t.size()) throw std::runtime_error("bad number '" + t + "'");
    return static_cast<double>(v);
}

std::vector<double> readCloudNumbers(const std::string& path, std::size_t n, int width) {
    if (n == 0 && !std::filesystem::exists(path)) return {};
    const auto tok = cloudListTokens(path);
    std::vector<double> out;
    std::size_t i = 0;
    const std::size_t size = static_cast<std::size_t>(std::stoll(tok.at(i++)));
    if (size != n)
        throw std::runtime_error(path + ": " + std::to_string(size) + " entries, expected " + std::to_string(n));
    const bool uniform = tok.at(i) == "{";
    ++i;
    std::vector<double> item;
    const std::size_t want = n * static_cast<std::size_t>(width);
    while (i < tok.size() && out.size() < want) {
        const std::string& t = tok[i++];
        if (t == "(" || t == ")") continue;
        if (t == "}") break;
        item.push_back(readOfScalar(t));
        if (static_cast<int>(item.size()) == width) {
            if (uniform) {
                for (std::size_t k = 0; k < n; ++k) out.insert(out.end(), item.begin(), item.end());
                break;
            }
            out.insert(out.end(), item.begin(), item.end());
            item.clear();
        }
    }
    if (out.size() != want) throw std::runtime_error(path + ": cannot read the list");
    return out;
}

TrackState locate13(const TrackMesh& mesh, const TrackMeshView& movingView, const Vec3& pos, label cell,
                    bool& onBoundary, bool* inCell) {
    // tracking::locate tracks at stepFraction 1: in the current mesh.
    TrackMeshView view = movingView;
    view.moving = false;
    const auto& co = mesh.cellOffsets();
    const auto& cf = mesh.cellFaces();
    const PolyMesh& pm = mesh.mesh();
    const Vec3 disp = pos - mesh.geometry().cellCentres[static_cast<std::size_t>(cell)];
    auto start = [&](label face, label tetPt) {
        TrackState s;
        s.cell = cell;
        s.y = Bary{1, 0, 0, 0};
        s.tetFace = face;
        s.tetPt = tetPt;
        s.face = -1;
        s.stepFraction = 0;
        return s;
    };
    scalar minF = std::numeric_limits<scalar>::max();
    label minFace = -1, minTet = -1;
    for (label k = co[static_cast<std::size_t>(cell)]; k < co[static_cast<std::size_t>(cell) + 1]; ++k) {
        const label face = cf[static_cast<std::size_t>(k)];
        for (label tp = 1; tp < pm.faceSize(face) - 1; ++tp) {
            TrackState s = start(face, tp);
            int tetTri = -1;
            bool ok = true;
            const scalar f = trackToTri(view, s, disp, 0, tetTri, ok);
            if (!ok) throw std::runtime_error("a particle could not be located (broken mesh topology)");
            if (tetTri == -1) {
                onBoundary = false;
                if (inCell) *inCell = true;
                s.stepFraction = 0;
                return s;
            }
            if (f < minF) {
                minF = f;
                minFace = face;
                minTet = tp;
            }
        }
    }
    // Slightly outside the cell: on from the tet that got furthest.
    if (inCell) *inCell = false;
    TrackState s = start(minFace, minTet);
    bool ok = true;
    track(view, s, disp, 0, ok);
    if (!ok) throw std::runtime_error("a particle could not be located (broken mesh topology)");
    onBoundary = onFace(s);
    s.stepFraction = 0;
    s.face = -1;
    return s;
}

TrackState locateFromCellCentre(const TrackMesh& mesh, const TrackMeshView& view, const Vec3& pos, label cell) {
    const auto& co = mesh.cellOffsets();
    const auto& cf = mesh.cellFaces();
    TrackState s;
    s.cell = cell;
    s.y = Bary{scalar(1) - 3 * scalar(kSmall), scalar(kSmall), scalar(kSmall), scalar(kSmall)};
    s.tetFace = cf[static_cast<std::size_t>(co[static_cast<std::size_t>(cell)])];
    s.tetPt = 1;
    s.face = -1;
    s.stepFraction = 0;
    bool ok = true;
    if (view.v2412) {
        // OpenFOAM v2412 locate: no tangential/normal retry on a boundary
        // face (the particle stays where its track ended).
        locateV2412(view, s, pos, ok);
        if (!ok) throw std::runtime_error("a particle could not be located (broken mesh topology)");
        return s;
    }
    track(view, s, pos - position(view, s), 0, ok);
    if (!ok) throw std::runtime_error("a particle could not be located (broken mesh topology)");
    if (!onFace(s)) return s;
    // On a boundary face: track the part tangential to the face first,
    // then the normal part (direction: the patch face normal).
    const PolyMesh& pm = mesh.mesh();
    const label* f = pm.face(s.face);
    const label nf = pm.faceSize(s.face);
    // face::areaNormal (central decomposition), then unitNormal.
    D3 an;
    if (nf == 3) {
        const D3 a = d3(pm.points[static_cast<std::size_t>(f[0])]), b = d3(pm.points[static_cast<std::size_t>(f[1])]),
                 c = d3(pm.points[static_cast<std::size_t>(f[2])]);
        an = 0.5 * cross(b - a, c - a);
    } else {
        D3 centre;
        for (label k = 0; k < nf; ++k) centre = centre + d3(pm.points[static_cast<std::size_t>(f[k])]);
        centre = centre / double(nf);
        for (label k = 0; k < nf; ++k) {
            const D3 a = d3(pm.points[static_cast<std::size_t>(f[k])]);
            const D3 b = d3(pm.points[static_cast<std::size_t>(f[k < nf - 1 ? k + 1 : 0])]);
            an = an + 0.5 * cross(b - a, centre - a);
        }
    }
    const D3 dir = normalised(an);
    const D3 n = dir / mag(dir);
    // From the cell the first track ended in (OpenFOAM's celli_).
    const D3 sv = d3(pos) - d3(mesh.geometry().cellCentres[static_cast<std::size_t>(s.cell)]);
    const D3 sN = dot(sv, n) * n;
    const D3 sT = sv - sN;
    s.y = Bary{1, 0, 0, 0};
    s.tetFace = cf[static_cast<std::size_t>(co[static_cast<std::size_t>(s.cell)])];
    s.tetPt = 1;
    s.face = -1;
    track(view, s, v3(sT), 0, ok);
    track(view, s, v3(sN), 0, ok);
    if (!ok) throw std::runtime_error("a particle could not be located (broken mesh topology)");
    return s;
}

void markEntryTreeUsed(const io::Entry& e) {
    e.markUsed();
    if (e.isDict())
        for (const io::Entry* x : e.dict().entries()) markEntryTreeUsed(*x);
}

label readParticleCount(const std::string& caseDir, const std::string& timeDir, const std::string& cloud) {
    const std::string up = timeDir + "/uniform/lagrangian/" + cloud + "/cloudProperties";
    if (!io::fileExists(up)) return 0;
    io::ParseOptions po;
    po.caseDir = caseDir;
    const io::Dictionary d = io::readDictionary(up, po);
    // A decomposed run: this processor's count under its own name.
    const std::string key = "processor" + std::to_string(parallel::active() ? parallel::myRank() : 0);
    if (const io::Dictionary* p0 = d.findDict(key)) return p0->getOrDefault<label>("particleCount", 0);
    return 0;
}

void writeCloudProperties(const std::string& timeDir, const std::string& cloud, label particleCount) {
    const std::string time = timeDir.substr(timeDir.find_last_of('/') + 1);
    const std::string udir = timeDir + "/uniform/lagrangian/" + cloud;
    std::filesystem::create_directories(udir);
    std::ofstream os(udir + "/cloudProperties");
    writeFoamHeader(os, "dictionary", time + "/uniform/lagrangian/" + cloud, "cloudProperties");
    if (!parallel::active()) {
        if (!io::foundationDialect()) os << "geometry        coordinates;\n\n";
        os << "processor0\n{\n    particleCount   " << particleCount
           << ";\n}\n\n\n// ************************************************************************* //\n";
        return;
    }
    // Decomposed: every processor's count, in each processor's file.
    const std::vector<long long> counts = parallel::allGather(static_cast<long long>(particleCount));
    // (OpenFOAM 13 writes no geometry entry.)
    if (!io::foundationDialect()) os << "geometry        coordinates;\n\n";
    for (std::size_t q = 0; q < counts.size(); ++q)
        os << (q ? "\n" : "") << "processor" << q << "\n{\n    particleCount   " << counts[q] << ";\n}\n";
    os << "\n\n// ************************************************************************* //\n";
}

bool positionsAreBarycentric(const std::string& path) {
    std::ifstream in(path);
    std::string head(2048, '\0');
    in.read(head.data(), static_cast<std::streamsize>(head.size()));
    head.resize(static_cast<std::size_t>(in.gcount()));
    const auto f = head.find("FoamFile");
    const auto e = head.find('}', f == std::string::npos ? 0 : f);
    if (f == std::string::npos || e == std::string::npos) return false;
    std::istringstream hs(head.substr(f, e - f));
    std::string w;
    while (hs >> w)
        if (w == "class") return (hs >> w) && w == "IOPosition;";
    return false;
}

}  // namespace vela::lagrangian
