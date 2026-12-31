// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "meshed_surface_io.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

#include "tri_surface_io.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"

namespace vela::utilities::msurf {

namespace fs = std::filesystem;

// Extension of a surface file name, a trailing .gz ignored.
std::string extOf(std::string name) {
    name = fs::path(name).filename().string();
    if (name.size() > 3 && name.compare(name.size() - 3, 3, ".gz") == 0) name.resize(name.size() - 3);
    const auto dot = name.rfind('.');
    return dot == std::string::npos ? "" : name.substr(dot + 1);
}

// Name without directory and extension (OpenFOAM's fileName::nameLessExt).
std::string stemOf(const std::string& path) {
    const std::string name = fs::path(path).filename().string();
    const auto dot = name.rfind('.');
    return dot == std::string::npos ? name : name.substr(0, dot);
}

namespace {

void sortByZone(MeshedSurface& s) {
    std::vector<std::size_t> order(s.faces.size());
    for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return s.zone[a] < s.zone[b]; });
    std::vector<std::vector<int>> f;
    std::vector<int> z;
    for (std::size_t i : order) {
        f.push_back(std::move(s.faces[i]));
        z.push_back(s.zone[i]);
    }
    s.faces = std::move(f);
    s.zone = std::move(z);
}

// OpenFOAM's word::validate: drop whitespace, quotes and the characters a
// word may not hold.
std::string validWord(const std::string& s) {
    std::string w;
    for (char c : s) {
        if (std::isspace(static_cast<unsigned char>(c)) || c == '"' || c == '\'' || c == '/' || c == ';' || c == '{' ||
            c == '}')
            continue;
        w.push_back(c);
    }
    return w;
}

}  // namespace

MeshedSurface readMeshedObj(const std::string& text, const std::string& file, const char* tool) {
    const bool esi2412 = !io::foundationDialect() && io::esiVersion() >= 2412;
    MeshedSurface s;
    std::map<std::string, int> lookup;
    int zoneId = -1;
    std::istringstream is(text);
    std::string raw;
    auto nextLine = [&](std::string& line) {
        // Skips empty and comment lines.
        while (std::getline(is, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (!line.empty() && line[0] != '#') return true;
        }
        line.clear();
        return false;
    };
    while (nextLine(raw)) {
        std::string line = raw;
        while (!line.empty() && line.back() == '\\') {
            line.pop_back();
            std::string more;
            nextLine(more);
            line += more;
        }
        std::vector<std::string> t;
        {
            std::istringstream ls(line);
            std::string w;
            while (ls >> w) t.push_back(w);
        }
        if (t.size() < 2) continue;
        const std::string cmd = validWord(t[0]);
        if (cmd == "v") {
            if (t.size() < 4) io::refuse(tool, file + ": vertex line with fewer than 3 coordinates");
            std::array<double, 3> p{};
            for (int k = 0; k < 3; ++k) {
                const char* b = t[static_cast<std::size_t>(k) + 1].c_str();
                char* end = nullptr;
                // v2412: readScalar (strtold, rounded to double); v1912: strtod.
                p[static_cast<std::size_t>(k)] =
                    esi2412 ? static_cast<double>(std::strtold(b, &end)) : std::strtod(b, &end);
                if (end == b || *end != '\0') io::refuse(tool, file + ": cannot read vertex coordinate " + b);
            }
            s.points.push_back(p);
        } else if (cmd == "g") {
            const std::string nm = validWord(t[1]);
            auto it = lookup.find(nm);
            if (it == lookup.end()) {
                it = lookup.emplace(nm, static_cast<int>(s.zoneNames.size())).first;
                s.zoneNames.push_back(nm);
            }
            zoneId = it->second;
        } else if (cmd == "f") {
            if (zoneId < 0) {
                zoneId = 0;
                lookup.emplace("zone0", 0);
                s.zoneNames.push_back("zone0");
            }
            std::vector<int> f;
            for (std::size_t k = 1; k < t.size(); ++k) {
                const std::string idx = t[k].substr(0, t[k].find('/'));
                char* end = nullptr;
                const long v = std::strtol(idx.c_str(), &end, 10);
                if (idx.empty() || *end != '\0') io::refuse(tool, file + ": cannot read face vertex " + t[k]);
                if (v < 1) io::refuse(tool, file + ": relative or zero face vertex " + t[k] + " is not supported");
                f.push_back(static_cast<int>(v - 1));
            }
            if (f.size() >= 3) {
                s.faces.push_back(std::move(f));
                s.zone.push_back(zoneId);
            }
        }
    }
    for (const auto& f : s.faces)
        for (int v : f)
            if (static_cast<std::size_t>(v) >= s.points.size())
                io::refuse(tool, file + ": face vertex " + std::to_string(v + 1) + " out of range");
    sortByZone(s);
    return s;
}

namespace {

// A whitespace-separated reader of a legacy VTK file, with the line-wise
// reads vtkUnstructuredReader also makes.
struct VtkCursor {
    const std::string& t;
    std::size_t pos = 0;
    std::string file;
    const char* tool;
    void skipSpace() {
        while (pos < t.size() && std::isspace(static_cast<unsigned char>(t[pos]))) ++pos;
    }
    bool atEnd() {
        skipSpace();
        return pos >= t.size();
    }
    std::string token() {
        skipSpace();
        const std::size_t b = pos;
        while (pos < t.size() && !std::isspace(static_cast<unsigned char>(t[pos]))) ++pos;
        return t.substr(b, pos - b);
    }
    std::string line() {
        const std::size_t b = pos;
        while (pos < t.size() && t[pos] != '\n') ++pos;
        std::string l = t.substr(b, pos - b);
        if (pos < t.size()) ++pos;
        return l;
    }
    double number() {
        const std::string w = token();
        char* end = nullptr;
        // A token without '.', 'e' or 'E' is a label in OpenFOAM's stream
        // ("-0" reads as +0).
        if (w.find_first_of(".eE") == std::string::npos) {
            const long l = std::strtol(w.c_str(), &end, 10);
            if (!w.empty() && *end == '\0') return static_cast<double>(l);
        }
        const long double v = std::strtold(w.c_str(), &end);
        if (w.empty() || *end != '\0') io::refuse(tool, file + ": cannot read the number " + w);
        return static_cast<double>(v);
    }
    long integer() {
        const std::string w = token();
        char* end = nullptr;
        const long v = std::strtol(w.c_str(), &end, 10);
        if (w.empty() || *end != '\0') io::refuse(tool, file + ": cannot read the integer " + w);
        return v;
    }
    std::vector<long> integers(long n) {
        if (n < 0) io::refuse(tool, file + ": negative count");
        std::vector<long> v(static_cast<std::size_t>(n));
        for (long& x : v) x = integer();
        return v;
    }
    void skipNumbers(long n, const std::string& type) {
        static const std::set<std::string> numeric = {"int",   "unsigned_int", "long",     "unsigned_long",
                                                      "float", "double",       "vtkIdType"};
        if (!numeric.count(type)) io::refuse(tool, file + ": VTK data of type " + type);
        for (long i = 0; i < n; ++i) number();
    }
};

bool isWordStart(const std::string& w) {
    return !w.empty() && !std::isdigit(static_cast<unsigned char>(w[0])) && w[0] != '-' && w[0] != '+' && w[0] != '.';
}

}  // namespace

MeshedSurface readMeshedVtk(const std::string& text, const std::string& file, const char* tool, bool readRegions) {
    VtkCursor c{text, 0, file, tool};
    c.line();  // header
    c.line();  // title
    std::string dataType = c.line();
    while (!dataType.empty() && std::isspace(static_cast<unsigned char>(dataType.back()))) dataType.pop_back();
    if (dataType != "ASCII") io::refuse(tool, file + ": VTK data type " + dataType + " (only ASCII is read)");
    MeshedSurface s;
    long nLines = 0, wanted = -1;
    bool cellData = false;
    while (!c.atEnd()) {
        const std::size_t mark = c.pos;
        const std::string tag = c.token();
        if (!isWordStart(tag)) {
            // vtkUnstructuredReader stops at the first token that is not a word.
            c.pos = mark;
            break;
        }
        if (tag == "DATASET") {
            const std::string g = c.token();
            if (g != "POLYDATA") io::refuse(tool, file + ": VTK DATASET " + g);
            wanted = -1;
        } else if (tag == "POINTS") {
            const long n = c.integer();
            const std::string ty = c.token();
            if (ty != "float" && ty != "double")
                throw std::runtime_error(file + ": Expected 'float' entry but found " + ty);
            s.points.resize(static_cast<std::size_t>(n));
            for (auto& p : s.points)
                for (double& x : p) x = c.number();
        } else if (tag == "POLYGONS" || tag == "TRIANGLE_STRIPS") {
            const long nf = c.integer();
            const std::vector<long> v = c.integers(c.integer());
            std::size_t e = 0;
            auto at = [&](std::size_t i) -> int {
                if (i >= v.size()) io::refuse(tool, file + ": truncated " + tag);
                return static_cast<int>(v[i]);
            };
            for (long i = 0; i < nf; ++i) {
                const int nv = at(e++);
                if (tag == "POLYGONS") {
                    std::vector<int> f;
                    for (int k = 0; k < nv; ++k) f.push_back(at(e++));
                    s.faces.push_back(std::move(f));
                } else {
                    // First triangle as listed, then (prev, prev-prev, next).
                    std::vector<int> f{at(e), at(e + 1), at(e + 2)};
                    e += 3;
                    s.faces.push_back(f);
                    for (int k = 1; k < nv - 2; ++k) {
                        s.faces.push_back({at(e - 1), at(e - 2), at(e)});
                        ++e;
                    }
                }
            }
        } else if (tag == "LINES") {
            const long n = c.integer();
            c.integers(c.integer());
            nLines += n;
        } else if (tag == "POINT_DATA" || tag == "CELL_DATA") {
            cellData = tag == "CELL_DATA";
            wanted =
                tag == "POINT_DATA" ? static_cast<long>(s.points.size()) : static_cast<long>(s.faces.size()) + nLines;
            const long n = c.integer();
            if (n != wanted)
                throw std::runtime_error(file + ": Reading " + tag + " : expected " + std::to_string(wanted) +
                                         " but read " + std::to_string(n));
        } else if (tag == "FIELD") {
            c.token();
            const long nArrays = c.integer();
            for (long i = 0; i < nArrays; ++i) {
                const std::string name = c.token();
                const long nComp = c.integer(), nTuples = c.integer();
                const std::string ty = c.token();
                const bool region = name == "region" || name == "STLSolidLabeling";
                if (region && readRegions && cellData && nLines == 0 && nComp == 1 &&
                    nTuples == static_cast<long>(s.faces.size())) {
                    // Polygon regions (readRegions: zones without names).
                    s.zone.resize(s.faces.size());
                    int nz = 0;
                    for (int& z : s.zone) {
                        z = static_cast<int>(c.number());
                        if (z < 0) io::refuse(tool, file + ": negative VTK region");
                        nz = std::max(nz, z + 1);
                    }
                    s.zoneNames.assign(static_cast<std::size_t>(nz), "");
                    continue;
                }
                if (wanted != -1 && nTuples != wanted)
                    throw std::runtime_error(file + ": Expected " + std::to_string(wanted) + " tuples but only have " +
                                             std::to_string(nTuples));
                if (region) {
                    // Face zones by region id: one zone (all 0) is the
                    // default zone0; anything else is refused.
                    c.skipNumbers(0, ty);
                    // (From v2206, checked against v2212 and v2406; other
                    // versions' zone naming not checked.)
                    bool allZero = nComp == 1 && !io::foundationDialect() && io::esiSince(2206);
                    for (long k = 0; k < nTuples * nComp; ++k)
                        if (c.number() != 0) allZero = false;
                    if (!allZero || wanted != static_cast<long>(s.faces.size()) + nLines)
                        io::refuse(tool, file + ": VTK region field " + name + " with more than one region");
                    continue;
                }
                c.skipNumbers(nTuples * nComp, ty);
            }
        } else if (tag == "SCALARS" || tag == "VECTORS" || tag == "NORMALS") {
            std::istringstream ls(c.line());
            std::string name, ty, extra;
            ls >> name >> ty;
            if (tag == "SCALARS") {
                if (ls >> extra && extra != "1") io::refuse(tool, file + ": VTK SCALARS with " + extra + " components");
                if (name == "region" || name == "STLSolidLabeling")
                    io::refuse(tool, file + ": VTK region field " + name);
                if (c.token() != "LOOKUP_TABLE") io::refuse(tool, file + ": SCALARS without LOOKUP_TABLE");
                c.token();
            }
            c.skipNumbers(tag == "SCALARS" ? wanted : 3 * wanted, ty);
        } else if (tag == "TEXTURE_COORDINATES") {
            std::istringstream ls(c.line());
            std::string name;
            long dim = 0;
            ls >> name >> dim;
            for (long i = 0; i < dim * static_cast<long>(s.points.size()); ++i) c.number();
        } else {
            io::refuse(tool, file + ": VTK tag " + tag);
        }
    }
    if (!c.atEnd()) io::refuse(tool, file + ": unread VTK content after the last tag");
    for (const auto& f : s.faces)
        for (int v : f)
            if (v < 0 || static_cast<std::size_t>(v) >= s.points.size())
                io::refuse(tool, file + ": face vertex " + std::to_string(v) + " out of range");
    if (s.zone.size() != s.faces.size()) {
        s.zone.assign(s.faces.size(), 0);
        s.zoneNames = {"zone0"};
    } else
        for (std::size_t z = 0; z < s.zoneNames.size(); ++z) s.zoneNames[z] = "zone" + std::to_string(z);
    return s;
}

// STL as MeshedSurface reads it: the vertex occurrences merged as
// OpenFOAM's mergePoints does (squared distance from the origin, the
// squares in single and their sum in double precision, tolerance 1e-13 ASCII / 1e-14 binary), points numbered in
// order of that distance (stable), a merged point keeping its last occurrence.
MeshedSurface readMeshedStl(const std::string& raw, const std::string& file, const char* tool) {
    StlTriangles st = readStlTriangles(raw, file, tool, true);
    const std::size_t n = st.tris.size() * 3;
    std::vector<std::array<float, 3>> pts(n);
    for (std::size_t f = 0; f < st.tris.size(); ++f)
        for (std::size_t m = 0; m < 3; ++m)
            pts[3 * f + m] = {st.tris[f][3 * m], st.tris[f][3 * m + 1], st.tris[f][3 * m + 2]};
    MeshedSurface s;
    std::vector<int> pointMap(n, -1);
    if (n > 0 && !io::foundationDialect() && io::esiVersion() >= 2412) {
        // v2412's mergePoints: distances from the component-wise minimum
        // point (float differences squared in double), sorted (stable); a
        // point merges into the first earlier-sorted point within the
        // tolerance; unique points numbered by their first occurrence.
        std::array<float, 3> o = pts[0];
        for (const auto& p : pts)
            for (std::size_t k = 0; k < 3; ++k) o[k] = std::min(o[k], p[k]);
        std::vector<double> d2(n);
        for (std::size_t i = 0; i < n; ++i) {
            const double dx = static_cast<double>(pts[i][0] - o[0]), dy = static_cast<double>(pts[i][1] - o[1]),
                         dz = static_cast<double>(pts[i][2] - o[2]);
            d2[i] = dx * dx + dy * dy + dz * dz;
        }
        std::vector<std::size_t> order(n);
        for (std::size_t i = 0; i < n; ++i) order[i] = i;
        std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return d2[a] < d2[b]; });
        const double tol = st.ascii ? 1e-13 : 1e-14;
        const double tolSqr = tol * tol;
        std::vector<std::size_t> group(n);  // sub-map: group id per point
        std::size_t nGroups = 0;
        for (std::size_t si = 0; si < n; ++si) {
            const std::size_t pi = order[si];
            const auto& p = pts[pi];
            const double sortedTol =
                2 * tol *
                (std::abs(static_cast<double>(p[0] - o[0])) + std::abs(static_cast<double>(p[1] - o[1])) +
                 std::abs(static_cast<double>(p[2] - o[2])));
            bool matched = false;
            for (std::size_t sj = si; sj-- > 0 && std::abs(d2[order[sj]] - d2[pi]) <= sortedTol;) {
                const auto& q = pts[order[sj]];
                const double dx = static_cast<double>(p[0] - q[0]), dy = static_cast<double>(p[1] - q[1]),
                             dz = static_cast<double>(p[2] - q[2]);
                if (dx * dx + dy * dy + dz * dz <= tolSqr) {
                    group[pi] = group[order[sj]];
                    matched = true;
                    break;
                }
            }
            if (!matched) group[pi] = nGroups++;
        }
        int next = 0;
        std::vector<int> groupId(nGroups, -1);
        for (std::size_t i = 0; i < n; ++i)
            if (groupId[group[i]] < 0) groupId[group[i]] = next++;
        for (std::size_t i = 0; i < n; ++i) pointMap[i] = groupId[group[i]];
        s.points.resize(static_cast<std::size_t>(next));
        for (std::size_t i = 0; i < n; ++i)
            s.points[static_cast<std::size_t>(pointMap[i])] = {pts[i][0], pts[i][1], pts[i][2]};
    } else if (n > 0) {
        const std::array<float, 3> o{0, 0, 0};  // mergePoints compares about the origin
        std::vector<double> mag2(n);
        for (std::size_t i = 0; i < n; ++i) {
            const float dx = pts[i][0] - o[0], dy = pts[i][1] - o[1], dz = pts[i][2] - o[2];
            const float a = dx * dx, b = dy * dy, c = dz * dz;  // squares in float, summed in double
            mag2[i] = static_cast<double>(a) + static_cast<double>(b) + static_cast<double>(c);
        }
        std::vector<std::size_t> order(n);
        for (std::size_t i = 0; i < n; ++i) order[i] = i;
        std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return mag2[a] < mag2[b]; });
        const double tol = st.ascii ? 1e-13 : 1e-14;
        const double tolSqr = tol * tol;
        int next = 0;
        pointMap[order[0]] = next++;
        for (std::size_t si = 1; si < n; ++si) {
            const std::size_t pi = order[si];
            const auto& p = pts[pi];
            const double sortedTol =
                2 * tol *
                (std::abs(static_cast<double>(p[0] - o[0])) + std::abs(static_cast<double>(p[1] - o[1])) +
                 std::abs(static_cast<double>(p[2] - o[2])));
            int eq = -1;
            for (std::size_t sj = si; sj-- > 0 && std::abs(mag2[order[sj]] - mag2[pi]) <= sortedTol;) {
                const auto& q = pts[order[sj]];
                const double dx = static_cast<double>(p[0]) - q[0], dy = static_cast<double>(p[1]) - q[1],
                             dz = static_cast<double>(p[2]) - q[2];
                if (dx * dx + dy * dy + dz * dz <= tolSqr) {
                    eq = pointMap[order[sj]];
                    break;
                }
            }
            pointMap[pi] = eq >= 0 ? eq : next++;
        }
        s.points.resize(static_cast<std::size_t>(next));
        for (std::size_t i = 0; i < n; ++i)
            s.points[static_cast<std::size_t>(pointMap[i])] = {pts[i][0], pts[i][1], pts[i][2]};
    }
    for (std::size_t f = 0; f < st.tris.size(); ++f) {
        s.faces.push_back({pointMap[3 * f], pointMap[3 * f + 1], pointMap[3 * f + 2]});
        s.zone.push_back(st.region[f]);
    }
    s.zoneNames = st.names;
    for (std::size_t i = 0; i < s.zoneNames.size(); ++i)
        if (s.zoneNames[i].empty()) s.zoneNames[i] = st.ascii ? "solid" : "zone" + std::to_string(i);
    sortByZone(s);
    return s;
}

namespace {

std::string dateTime() {
    const std::time_t t = std::time(nullptr);
    char buf[32];
    std::strftime(buf, sizeof buf, "%Y-%m-%dT%H:%M:%S", std::localtime(&t));
    return buf;
}

}  // namespace

void writeMeshedObj(const std::string& path, const MeshedSurface& s, int precision) {
    std::vector<std::size_t> sizes(s.zoneNames.size(), 0);
    for (int z : s.zone) ++sizes[static_cast<std::size_t>(z)];
    std::ostringstream os;
    os << std::setprecision(precision);
    os << "# Wavefront OBJ file written " << dateTime() << "\no " << stemOf(path)
       << "\n\n# points : " << s.points.size() << "\n# faces  : " << s.faces.size()
       << "\n# zones  : " << s.zoneNames.size() << "\n";
    for (std::size_t z = 0; z < s.zoneNames.size(); ++z)
        os << "#   " << z << "  " << s.zoneNames[z] << "  (nFaces: " << sizes[z] << ")\n";
    os << "\n# <points count=\"" << s.points.size() << "\">\n";
    for (const std::array<double, 3>& p : s.points) os << "v " << p[0] << ' ' << p[1] << ' ' << p[2] << '\n';
    os << "# </points>\n\n# <faces count=\"" << s.faces.size() << "\">\n";
    std::size_t fi = 0;
    for (std::size_t z = 0; z < s.zoneNames.size(); ++z) {
        if (!s.zoneNames[z].empty()) os << "g " << s.zoneNames[z] << '\n';
        for (std::size_t k = 0; k < sizes[z]; ++k, ++fi) {
            os << 'f';
            for (int v : s.faces[fi]) os << ' ' << v + 1;
            os << '\n';
        }
    }
    os << "# </faces>\n";
    std::ofstream out(path, std::ios::binary);
    if (!out) throw std::runtime_error("Cannot open file for writing " + path);
    out << os.str();
}

void writeMeshedStlAscii(const std::string& path, const MeshedSurface& s, int precision) {
    using P = std::array<double, 3>;
    std::vector<std::size_t> sizes(s.zoneNames.size(), 0);
    for (int z : s.zone) ++sizes[static_cast<std::size_t>(z)];
    std::ostringstream os;
    os << std::setprecision(precision);
    std::size_t fi = 0;
    for (std::size_t z = 0; z < s.zoneNames.size(); ++z) {
        os << "solid " << s.zoneNames[z] << '\n';
        for (std::size_t k = 0; k < sizes[z]; ++k, ++fi) {
            const std::vector<int>& f = s.faces[fi];
            const P& a = s.points[static_cast<std::size_t>(f[0])];
            const P& b = s.points[static_cast<std::size_t>(f[1])];
            const P& c = s.points[static_cast<std::size_t>(f[2])];
            // triangle::unitNormal: 0.5*((b - a) ^ (c - a)), zero below ROOTVSMALL.
            const P u{b[0] - a[0], b[1] - a[1], b[2] - a[2]}, v{c[0] - a[0], c[1] - a[1], c[2] - a[2]};
            P n{0.5 * (u[1] * v[2] - u[2] * v[1]), 0.5 * (u[2] * v[0] - u[0] * v[2]),
                0.5 * (u[0] * v[1] - u[1] * v[0])};
            const double m = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
            if (m < 1e-150)
                n = {0, 0, 0};
            else
                n = {n[0] / m, n[1] / m, n[2] / m};
            for (std::size_t fp = 1; fp + 1 < f.size(); ++fp) {
                os << " facet normal " << n[0] << ' ' << n[1] << ' ' << n[2] << "\n  outer loop\n";
                for (int vi : {f[0], f[fp], f[fp + 1]}) {
                    const P& p = s.points[static_cast<std::size_t>(vi)];
                    os << "   vertex " << p[0] << ' ' << p[1] << ' ' << p[2] << '\n';
                }
                os << "  endloop\n endfacet\n";
            }
        }
        os << "endsolid " << s.zoneNames[z] << '\n';
    }
    std::ofstream out(path, std::ios::binary);
    if (!out) throw std::runtime_error("Cannot open file for writing " + path);
    out << os.str();
}

}  // namespace vela::utilities::msurf
