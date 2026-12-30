// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela snappyHexMeshConfig`: OpenFOAM 13's snappyHexMeshConfig. Surfaces
// in constant/geometry (or the -surface file) are classified as the
// external boundary, walls, cell zones, rotating zones or baffles, and the
// mesh configuration files are written with the same text and log as
// OpenFOAM 13. Behaviour follows OpenFOAM 13's source (read, not copied):
//  - surfaces listed in readDir's HashSet order (128 buckets), ".gz" and
//    ".orig" taken off, extensions stl, stlb, obj, vtk;
//  - a surface is closed when every edge has exactly two triangles, its
//    parts are the edge-connected triangle sets;
//  - the external surface is closed, in one part, has more than one
//    region (or -closedDomain) and its bounding box, inflated by 1e-4 of
//    its diagonal, contains all surfaces; it is swapped to the front;
//  - numbers are written at writePrecision, files with OpenFOAM 13's
//    layout (the line number of the disabled boundary list is reported).
// VTK surfaces, near-coincident (but not equal) surface points, degenerate
// and duplicate triangles are refused.

#include "vela/utilities/snappy_hex_mesh_config.hpp"

#include <dirent.h>
#include <sys/stat.h>

#include <algorithm>
#include <array>
#include <cerrno>
#include <cfloat>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "tri_surface_io.hpp"
#include "vela/core/config.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/utilities/foam_hash.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "snappyHexMeshConfig";
[[noreturn]] void refuse(const std::string& msg) { io::refuse(kTool, msg); }

using V = std::array<double, 3>;
using L3 = std::array<long, 3>;

// ---------------------------------------------------------------------------
// Numbers and vectors as an OpenFOAM stream writes them.

int gPrec = 6;

std::string num(double v) {
    std::ostringstream os;
    os << std::setprecision(gPrec) << v;
    return os.str();
}
std::string vec(const V& v) { return "(" + num(v[0]) + " " + num(v[1]) + " " + num(v[2]) + ")"; }
std::string lvec(const L3& v) {
    return "(" + std::to_string(v[0]) + " " + std::to_string(v[1]) + " " + std::to_string(v[2]) + ")";
}

struct BoundBox {
    V min{0, 0, 0}, max{0, 0, 0};
    V span() const { return {max[0] - min[0], max[1] - min[1], max[2] - min[2]}; }
    double mag() const {
        const V s = span();
        return std::sqrt(s[0] * s[0] + s[1] * s[1] + s[2] * s[2]);
    }
    double volume() const {
        const V s = span();
        return s[0] * s[1] * s[2];
    }
    double minDim() const {
        const V s = span();
        return std::min(s[0], std::min(s[1], s[2]));
    }
    bool contains(const V& p) const {
        for (int i = 0; i < 3; ++i)
            if (p[i] < min[i] || p[i] > max[i]) return false;
        return true;
    }
    bool contains(const BoundBox& b) const { return contains(b.min) && contains(b.max); }
    void inflate(double s) {
        const double e = s * mag();
        for (int i = 0; i < 3; ++i) {
            min[i] -= e;
            max[i] += e;
        }
    }
    std::string str() const { return vec(min) + " " + vec(max); }
};

// ---------------------------------------------------------------------------
// Option values: OpenFOAM's argList wraps a list option in brackets until it
// is one level deeper than the element type, then reads the list.

struct Node {
    bool isList = false;
    enum Kind { Word, Label, Scalar } kind = Word;
    std::string text;
    long label = 0;
    double scalar = 0;
    std::vector<Node> items;
};

struct Fatal : std::runtime_error {
    using std::runtime_error::runtime_error;
};

std::vector<std::string> tokenize(const std::string& s, const std::string& opt) {
    std::vector<std::string> out;
    std::size_t i = 0;
    while (i < s.size()) {
        const char c = s[i];
        if (std::isspace(static_cast<unsigned char>(c))) {
            ++i;
        } else if (c == '(' || c == ')') {
            out.emplace_back(1, c);
            ++i;
        } else if (c == '"' || c == '\'' || c == '{' || c == '}' || c == ';' || c == '[' || c == ']') {
            refuse("option -" + opt + ": the character '" + std::string(1, c) + "' is not supported");
        } else {
            std::size_t j = i;
            while (j < s.size() && !std::isspace(static_cast<unsigned char>(s[j])) && s[j] != '(' && s[j] != ')' &&
                   s[j] != ';')
                ++j;
            out.push_back(s.substr(i, j - i));
            i = j;
        }
    }
    return out;
}

Node atom(const std::string& t, const std::string& opt) {
    Node n;
    n.text = t;
    const char c0 = t[0];
    const bool numeric = std::isdigit(static_cast<unsigned char>(c0)) || c0 == '-' || c0 == '+' || c0 == '.';
    if (!numeric) {
        n.kind = Node::Word;
        return n;
    }
    char* end = nullptr;
    errno = 0;
    const long l = std::strtol(t.c_str(), &end, 10);
    if (*end == '\0' && errno == 0) {
        n.kind = Node::Label;
        n.label = l;
        n.scalar = static_cast<double>(l);
        return n;
    }
    const double d = std::strtod(t.c_str(), &end);
    if (*end != '\0') throw Fatal("option -" + opt + ": cannot read '" + t + "'");
    n.kind = Node::Scalar;
    n.scalar = d;
    return n;
}

Node parseNode(const std::vector<std::string>& tk, std::size_t& i, const std::string& opt) {
    if (i >= tk.size()) throw Fatal("option -" + opt + ": unexpected end of input");
    if (tk[i] == "(") {
        Node n;
        n.isList = true;
        ++i;
        while (true) {
            if (i >= tk.size()) throw Fatal("option -" + opt + ": missing ')'");
            if (tk[i] == ")") {
                ++i;
                return n;
            }
            n.items.push_back(parseNode(tk, i, opt));
        }
    }
    if (tk[i] == ")") throw Fatal("option -" + opt + ": unexpected ')'");
    return atom(tk[i++], opt);
}

int bracketLevel(const std::string& s) {
    int level = 0, maxLevel = 0;
    for (char c : s) {
        if (c == '(')
            ++level;
        else if (c == ')')
            --level;
        maxLevel = std::max(maxLevel, level);
    }
    return maxLevel;
}

// The elements of a list option whose element type has `elementLevel`
// bracket levels (word 0, vector or Tuple2 1, Tuple3<vector,..> 2).
std::vector<Node> readListOption(const std::string& opt, std::string s, int elementLevel) {
    while (bracketLevel(s) < elementLevel + 1) s = "(" + s + ")";
    const std::vector<std::string> tk = tokenize(s, opt);
    std::size_t i = 0;
    const Node n = parseNode(tk, i, opt);
    if (!n.isList) throw Fatal("option -" + opt + ": expected a list");
    return n.items;
}

Node readSingle(const std::string& opt, const std::string& s) {
    const std::vector<std::string> tk = tokenize(s, opt);
    std::size_t i = 0;
    Node n = parseNode(tk, i, opt);
    if (i != tk.size()) throw Fatal("option -" + opt + ": too many values in '" + s + "'");
    return n;
}

std::string asWord(const Node& n, const std::string& opt) {
    if (n.isList || n.kind != Node::Word) throw Fatal("option -" + opt + ": expected a word");
    return n.text;
}
long asLabel(const Node& n, const std::string& opt) {
    if (n.isList || n.kind != Node::Label) throw Fatal("option -" + opt + ": expected an integer");
    return n.label;
}
double asScalar(const Node& n, const std::string& opt) {
    if (n.isList || n.kind == Node::Word) throw Fatal("option -" + opt + ": expected a number");
    return n.scalar;
}
V asVector(const Node& n, const std::string& opt) {
    if (!n.isList || n.items.size() != 3) throw Fatal("option -" + opt + ": expected a vector (x y z)");
    return {asScalar(n.items[0], opt), asScalar(n.items[1], opt), asScalar(n.items[2], opt)};
}
L3 asLabelVector(const Node& n, const std::string& opt) {
    if (!n.isList || n.items.size() != 3) throw Fatal("option -" + opt + ": expected (nx ny nz)");
    return {asLabel(n.items[0], opt), asLabel(n.items[1], opt), asLabel(n.items[2], opt)};
}
const Node& tupleItem(const Node& n, std::size_t k, std::size_t size, const std::string& opt) {
    if (!n.isList || n.items.size() != size) throw Fatal("option -" + opt + ": wrong number of tuple entries");
    return n.items[k];
}

std::vector<std::string> wordListOption(const std::string& opt, const std::string& s) {
    std::vector<std::string> out;
    for (const Node& n : readListOption(opt, s, 0)) out.push_back(asWord(n, opt));
    return out;
}

// ---------------------------------------------------------------------------
// Surfaces.

enum class SurfaceType { Wall, External, CellZone, RotatingZone, Baffle };
const char* typeName(SurfaceType t) {
    switch (t) {
        case SurfaceType::Wall:
            return "wall";
        case SurfaceType::External:
            return "external";
        case SurfaceType::CellZone:
            return "cellZone";
        case SurfaceType::RotatingZone:
            return "rotatingZone";
        case SurfaceType::Baffle:
            return "baffle";
    }
    return "";
}

struct MeshingSurface {
    std::string file;  // file name without its directory
    std::string name;  // file name without its extension
    SurfaceType type = SurfaceType::Wall;
    BoundBox bb;
    bool closed = false;
    int nParts = 0;
    std::vector<std::string> regions;
    std::vector<std::string> inletRegions;
    std::vector<std::string> outletRegions;
};

std::string extOf(const std::string& name) {
    const std::size_t dot = name.rfind('.');
    const std::size_t slash = name.rfind('/');
    if (dot == std::string::npos || dot == 0 || (slash != std::string::npos && dot < slash)) return "";
    if (slash != std::string::npos && dot == slash + 1) return "";
    return name.substr(dot + 1);
}
std::string lessExt(const std::string& name) {
    const std::string e = extOf(name);
    return e.empty() ? name : name.substr(0, name.size() - e.size() - 1);
}
bool isSurfaceExt(const std::string& name) {
    const std::string e = extOf(name);
    return e == "stl" || e == "stlb" || e == "obj" || e == "vtk";
}

// OpenFOAM 13's triSurface OBJ reader: groups numbered by first
// appearance (faces before the first group join group 0), "patch0" when
// there is no group, polygons split as fans about their first vertex,
// records other than v, g and f ignored.
TriSurfaceData readObj13(const std::string& text, const std::string& file) {
    TriSurfaceData s;
    std::map<std::string, int> groups;
    int groupId = 0;
    std::istringstream is(text);
    std::string line;
    while (std::getline(is, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty() || line[0] == '#') continue;
        if (line.back() == '\\') refuse(file + ": OBJ line continuations are not supported");
        std::istringstream ls(line);
        std::string cmd;
        ls >> cmd;
        if (cmd == "v") {
            std::string t[3];
            ls >> t[0] >> t[1] >> t[2];
            V p{};
            for (int k = 0; k < 3; ++k) {
                char* end = nullptr;
                p[k] = std::strtod(t[k].c_str(), &end);
                if (t[k].empty() || *end != '\0') refuse(file + ": cannot read vertex coordinate '" + t[k] + "'");
            }
            s.points.push_back(p);
        } else if (cmd == "g") {
            std::string g;
            ls >> g;
            if (g.empty()) refuse(file + ": OBJ group without a name");
            auto it = groups.find(g);
            if (it == groups.end()) {
                it = groups.emplace(g, static_cast<int>(s.regionNames.size())).first;
                s.regionNames.push_back(g);
            }
            groupId = it->second;
        } else if (cmd == "f") {
            std::vector<int> vs;
            std::string spec;
            while (ls >> spec) {
                const std::string idx = spec.substr(0, spec.find('/'));
                char* end = nullptr;
                const long v = std::strtol(idx.c_str(), &end, 10);
                if (idx.empty() || *end != '\0' || v < 1 || v > static_cast<long>(s.points.size()))
                    refuse(file + ": face vertex '" + spec + "' is not supported");
                vs.push_back(static_cast<int>(v - 1));
            }
            for (std::size_t k = 1; k + 1 < vs.size(); ++k) {
                s.faces.push_back({vs[0], vs[k], vs[k + 1]});
                s.region.push_back(groupId);
            }
        }
    }
    if (s.regionNames.empty()) s.regionNames.push_back("patch0");
    return s;
}

MeshingSurface loadSurface(const std::string& path) {
    MeshingSurface m;
    m.file = fs::path(path).filename().string();
    m.name = lessExt(m.file);
    std::string ext = extOf(m.file);
    if (ext == "gz") ext = extOf(lessExt(m.file));
    if (ext == "vtk") refuse(m.file + ": VTK surfaces are not supported yet");
    if (ext != "obj" && ext != "stl" && ext != "stlb")
        refuse(m.file + ": surface format ." + ext + " is not supported");
    std::string raw;
    try {
        raw = io::readFileContents(path);
    } catch (const std::exception&) {
        throw Fatal("Cannot read file " + path);
    }
    TriSurfaceData s = ext == "obj" ? readObj13(raw, m.file) : readStlSurface(raw, m.file, kTool, true);
    for (std::size_t i = 0; i < s.regionNames.size(); ++i)
        if (s.regionNames[i].empty()) s.regionNames[i] = "patch" + std::to_string(i);
    if (s.faces.empty()) refuse(m.file + ": a surface without triangles");

    // triSurface::cleanup: points within DBL_EPSILON merged, degenerate and
    // duplicate triangles removed. Only exact duplicates are merged here;
    // anything else that cleanup would change is refused.
    const std::size_t np = s.points.size();
    std::vector<std::size_t> order(np);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
        return s.points[a] != s.points[b] ? s.points[a] < s.points[b] : a < b;
    });
    std::vector<int> merged(np);
    for (std::size_t k = 0; k < np; ++k) {
        const std::size_t p = order[k];
        merged[p] = (k > 0 && s.points[order[k - 1]] == s.points[p]) ? merged[order[k - 1]] : static_cast<int>(p);
    }
    {
        std::vector<std::size_t> byX(np);
        std::iota(byX.begin(), byX.end(), 0);
        std::sort(byX.begin(), byX.end(),
                  [&](std::size_t a, std::size_t b) { return s.points[a][0] < s.points[b][0]; });
        for (std::size_t a = 0; a < np; ++a)
            for (std::size_t b = a + 1; b < np && s.points[byX[b]][0] - s.points[byX[a]][0] <= DBL_EPSILON; ++b) {
                const V& p = s.points[byX[a]];
                const V& q = s.points[byX[b]];
                if (p == q) continue;
                const double d2 =
                    (p[0] - q[0]) * (p[0] - q[0]) + (p[1] - q[1]) * (p[1] - q[1]) + (p[2] - q[2]) * (p[2] - q[2]);
                if (d2 <= DBL_EPSILON * DBL_EPSILON) refuse(m.file + ": points closer than the merge tolerance");
            }
    }
    std::set<std::array<int, 3>> seen;
    for (auto& f : s.faces) {
        for (int& v : f) v = merged[static_cast<std::size_t>(v)];
        if (f[0] == f[1] || f[1] == f[2] || f[0] == f[2]) refuse(m.file + ": degenerate triangles");
        std::array<int, 3> key = f;
        std::sort(key.begin(), key.end());
        if (!seen.insert(key).second) refuse(m.file + ": duplicate triangles");
    }

    // Bounding box of all points.
    m.bb.min = m.bb.max = s.points[0];
    for (const V& p : s.points)
        for (int i = 0; i < 3; ++i) {
            m.bb.min[i] = std::min(m.bb.min[i], p[i]);
            m.bb.max[i] = std::max(m.bb.max[i], p[i]);
        }

    // Closed: every edge used by exactly two triangles. Parts: triangles
    // connected through edges.
    std::map<std::pair<int, int>, std::vector<int>> edgeFaces;
    for (std::size_t f = 0; f < s.faces.size(); ++f)
        for (int k = 0; k < 3; ++k) {
            int a = s.faces[f][k], b = s.faces[f][(k + 1) % 3];
            if (a > b) std::swap(a, b);
            edgeFaces[{a, b}].push_back(static_cast<int>(f));
        }
    m.closed = true;
    std::vector<int> parent(s.faces.size());
    std::iota(parent.begin(), parent.end(), 0);
    auto root = [&](int x) {
        while (parent[x] != x) x = parent[x] = parent[parent[x]];
        return x;
    };
    for (const auto& [e, fs2] : edgeFaces) {
        if (fs2.size() != 2) m.closed = false;
        for (std::size_t k = 1; k < fs2.size(); ++k) parent[root(fs2[k])] = root(fs2[0]);
    }
    std::set<int> roots;
    for (std::size_t f = 0; f < s.faces.size(); ++f) roots.insert(root(static_cast<int>(f)));
    m.nParts = static_cast<int>(roots.size());

    m.regions = s.regionNames;
    for (const std::string& r : m.regions)
        if (r.compare(0, 5, "inlet") == 0) m.inletRegions.push_back(r);
    for (const std::string& r : m.regions)
        if (r.compare(0, 6, "outlet") == 0) m.outletRegions.push_back(r);
    return m;
}

void mergeBoundingBoxes(BoundBox& a, const BoundBox& b) {
    if (a.volume() == 0) {
        a = b;
        return;
    }
    for (int i = 0; i < 3; ++i) {
        a.min[i] = std::min(a.min[i], b.min[i]);
        a.max[i] = std::max(a.max[i], b.max[i]);
    }
}

std::string joinComma(const std::vector<std::string>& w) {
    std::string s;
    for (std::size_t i = 0; i < w.size(); ++i) s += (i ? ", " : "") + w[i];
    return s;
}

std::string warning(const std::string& function, const std::string& file, int line, const std::string& msg) {
    return std::string(io::foamWarningHead()) + "\n    From function " + function + "\n    in file " + file + " at line " +
           std::to_string(line) + "\n    " + msg + "\n";
}

struct SurfaceList {
    std::vector<MeshingSurface> s;
    BoundBox bb, rzbb;
};

bool regionsValid(const std::vector<std::string>& specified, const std::vector<std::string>& regions,
                  const std::string& opt) {
    if (specified.empty()) return false;
    for (const std::string& r : specified)
        if (std::find(regions.begin(), regions.end(), r) == regions.end())
            throw Fatal("Region '" + r + "' specified with the '" + opt +
                        "' option\ndoes not match any regions in the external surface");
    return true;
}

void setSurfaceTypes(SurfaceList& l, const std::vector<std::string>& names, SurfaceType type) {
    for (const std::string& n : names) {
        const std::string surface = lessExt(n);
        const std::string tn = typeName(type);
        bool match = false;
        for (MeshingSurface& m : l.s) {
            if (surface != m.name) continue;
            if (!m.closed && (type == SurfaceType::RotatingZone || type == SurfaceType::CellZone))
                throw Fatal("Argument to '-" + tn + "' contains the " + tn + " '" + surface +
                            "'\nwhich is not a closed surface.");
            m.type = type;
            match = true;
            break;
        }
        if (!match)
            throw Fatal("Argument to '-" + tn + "' contains the " + tn + " '" + surface +
                        "'\nwhich does not correspond to any surfaces.");
    }
}

// ---------------------------------------------------------------------------
// Case files: OpenFOAM 13's header (16 lines, so line numbers in the log
// are those of the written file) and indentation helpers.

struct CaseFile {
    std::ostringstream os;
    int level = 0;
    CaseFile(const std::string& location, const std::string& object) {
        os << "/*--------------------------------*- C++ -*----------------------------------*\\\n"
              "  VelaCFD "
           << versionString
           << "\n"
              "  GPU-native finite-volume CFD\n"
              "  OpenFOAM-compatible case file\n"
              "  written by vela snappyHexMeshConfig\n"
              "\n"
              "\\*---------------------------------------------------------------------------*/\n"
              "FoamFile\n{\n    format      ascii;\n    class       dictionary;\n    location    \""
           << location << "\";\n    object      " << object
           << ";\n}\n"
              "// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //\n\n";
    }
    std::string ind() const { return std::string(static_cast<std::size_t>(4 * level), ' '); }
    int lineNumber() const {
        const std::string t = os.str();
        return 1 + static_cast<int>(std::count(t.begin(), t.end(), '\n'));
    }
    void beginDict(const std::string& name = "") {
        if (!name.empty()) os << ind() << name << "\n";
        os << ind() << "{\n";
        ++level;
    }
    void endDict(bool newline = true) {
        --level;
        os << ind() << "}\n";
        if (newline) os << "\n";
    }
    void beginList(const std::string& name = "") {
        if (!name.empty()) os << ind() << name << "\n";
        os << ind() << "(\n";
        ++level;
    }
    void endList(bool newline = true) {
        --level;
        os << ind() << ");\n";
        if (newline) os << "\n";
    }
    // A primitive entry: keyword padded to 16 columns.
    void entry(const std::string& key, const std::string& value) {
        std::string k = ind() + key;
        const int pad = std::max(1, 16 - static_cast<int>(key.size()));
        os << k << std::string(static_cast<std::size_t>(pad), ' ') << value << ";\n";
    }
    void write(const fs::path& path) {
        os << "\n\n// ************************************************************************* //\n";
        std::error_code ec;
        fs::create_directories(path.parent_path(), ec);
        std::ofstream f(path, std::ios::binary);
        if (!f) throw Fatal("cannot write " + path.string());
        f << os.str();
    }
};

const std::vector<std::string> kCartesianPatches = {"xMin", "xMax", "yMin", "yMax", "zMin", "zMax"};
const std::vector<std::string> kCylindricalPatches = {"zMin", "zMax"};

using PatchOpts = std::map<std::string, std::pair<std::string, std::string>>;

std::pair<std::string, std::string> readPatchOption(const PatchOpts& opts, const std::string& option) {
    const auto& p = opts.at(option);
    static const std::set<std::string> constraint = {
        "processor",  "nonConformalCyclic",          "wedge",    "processorCyclic", "nonConformalError", "empty",
        "cyclicSlip", "nonConformalProcessorCyclic", "internal", "symmetry",        "symmetryPlane",     "cyclic"};
    if (!(constraint.count(p.second) || p.second == "wall" || p.second == "patch"))
        throw Fatal("Argument to '-" + option +
                    " should be of the form '(<name> <type>)'\n"
                    "where <type> must be a generic \"patch\", \"wall\" or a constraint condition:\n\n\n12\n(\n"
                    "processor\nnonConformalCyclic\nwedge\nprocessorCyclic\nnonConformalError\nempty\ncyclicSlip\n"
                    "nonConformalProcessorCyclic\ninternal\nsymmetry\nsymmetryPlane\ncyclic\n)\n");
    return p;
}

int order(double s) { return static_cast<int>(std::round(std::log10(std::fabs(s)))); }
double roundingScale(double s) { return s == 0 ? 0 : std::pow(10.0, order(s) - 1); }
double roundDown(double x, double s) { return std::floor(x / s) * s; }
double roundUp(double x, double s) { return std::ceil(x / s) * s; }
void roundBoundingBox(BoundBox& bb, double s, std::ostream& log) {
    log << "Rounding bounding box to multiples of " << num(s) << "\n";
    for (int i = 0; i < 3; ++i) {
        bb.min[i] = roundDown(bb.min[i], s);
        bb.max[i] = roundUp(bb.max[i], s);
    }
}
bool isEven(const L3& v) { return v[0] % 2 == 0 && v[1] % 2 == 0 && v[2] % 2 == 0; }
long cmptMin(const L3& v) { return std::min(v[0], std::min(v[1], v[2])); }

void writeDefaultPatch(CaseFile& f, const PatchOpts& opts, std::ostream& log) {
    std::pair<std::string, std::string> dp{"background", "internal"};
    if (opts.count("defaultPatch")) dp = readPatchOption(opts, "defaultPatch");
    f.beginDict("defaultPatch");
    f.os << f.ind() << "name " << dp.first << ";\n" << f.ind() << "type " << dp.second << ";\n";
    f.endDict();
    log << "\nAdding defaultPatch '" << dp.first << "' of type '" << dp.second << "'\n";
}

// Opens the boundary list (or its disabled form) as blockMesh*Configuration
// does; returns false when the list is disabled.
bool beginBoundary(CaseFile& f, const PatchOpts& opts, const std::vector<std::string>& patches, bool clearBoundary,
                   std::ostream& log) {
    bool enable = clearBoundary;
    for (const std::string& p : patches) {
        if (enable) break;
        enable = opts.count(p + "Patch") > 0;
    }
    if (!enable) {
        f.os << "// delete \"-disabled\" to enable boundary settings\n";
        log << "\nNote: The boundary list in blockMeshDict is disabled\n"
               "To enable, open the file and edit line number "
            << f.lineNumber() << "\n\n";
    }
    f.beginList(enable ? "boundary" : "boundary-disabled");
    return enable;
}

void writeVertex(CaseFile& f, const std::string& x, const std::string& y, const std::string& z) {
    const std::string b = "$!backgroundMesh/";
    f.os << f.ind() << "(" << b << x << " " << b << y << " " << b << z << ")\n";
}

// blockMeshCartesianConfiguration.
std::string cartesianBlockMesh(BoundBox bb, bool boundsOpt, L3 nCells, long minDimCells, long refineFactor,
                               const PatchOpts& opts, bool clearBoundary, std::ostream& log) {
    log << "Surface bounding box is " << bb.str() << "\n";
    const double rf = roundingScale(bb.minDim());
    if (!boundsOpt) roundBoundingBox(bb, rf, log);
    auto cellsOf = [&] {
        const V s = bb.span();
        return L3{static_cast<long>(s[0] / rf), static_cast<long>(s[1] / rf), static_cast<long>(s[2] / rf)};
    };
    if (nCells == L3{0, 0, 0}) {
        nCells = cellsOf();
        if (!isEven(nCells) && cmptMin(nCells) > 20 && !boundsOpt) {
            roundBoundingBox(bb, 2 * rf, log);
            nCells = cellsOf();
        }
        if (cmptMin(nCells) < 10)
            for (long& c : nCells) c *= 2;
        else if (cmptMin(nCells) > 20)
            for (long& c : nCells) c /= 2;
    }
    log << "Bounding box is now " << bb.str() << "\n";
    if (minDimCells > 0) {
        const double m = static_cast<double>(cmptMin(nCells)) / static_cast<double>(minDimCells);
        for (long& c : nCells) c = static_cast<long>(std::round(static_cast<double>(c) / m));
    }
    for (long& c : nCells) c *= refineFactor;
    log << "Using background mesh nCells " << lvec(nCells) << "\n";

    CaseFile f("system", "blockMeshDict");
    f.os << "backgroundMesh\n{\n";
    f.level = 1;
    f.entry("xMin", num(bb.min[0]));
    f.entry("xMax", num(bb.max[0]));
    f.entry("yMin", num(bb.min[1]));
    f.entry("yMax", num(bb.max[1]));
    f.entry("zMin", num(bb.min[2]));
    f.entry("zMax", num(bb.max[2]));
    f.entry("xCells", std::to_string(nCells[0]));
    f.entry("yCells", std::to_string(nCells[1]));
    f.entry("zCells", std::to_string(nCells[2]));
    f.level = 0;
    f.os << "}\n\nconvertToMeters 1;\n\n";

    writeDefaultPatch(f, opts, log);
    beginBoundary(f, opts, kCartesianPatches, clearBoundary, log);
    const std::vector<std::string> faces = {"(0 3 7 4)", "(1 5 6 2)", "(0 4 5 1)",
                                            "(3 2 6 7)", "(0 1 2 3)", "(4 7 6 5)"};
    for (std::size_t i = 0; i < kCartesianPatches.size(); ++i) {
        const bool found = opts.count(kCartesianPatches[i] + "Patch") > 0;
        if (clearBoundary && !found) continue;
        std::pair<std::string, std::string> p{kCartesianPatches[i], "patch"};
        if (found) p = readPatchOption(opts, kCartesianPatches[i] + "Patch");
        f.os << f.ind() << p.first << " { type " << p.second << "; faces ( " << faces[i] << " ); }\n";
        log << "Adding patch '" << p.first << "' of type '" << p.second << "'\n";
    }
    f.endList();

    f.beginList("vertices");
    writeVertex(f, "xMin", "yMin", "zMin");
    writeVertex(f, "xMax", "yMin", "zMin");
    writeVertex(f, "xMax", "yMax", "zMin");
    writeVertex(f, "xMin", "yMax", "zMin");
    writeVertex(f, "xMin", "yMin", "zMax");
    writeVertex(f, "xMax", "yMin", "zMax");
    writeVertex(f, "xMax", "yMax", "zMax");
    writeVertex(f, "xMin", "yMax", "zMax");
    f.endList();

    f.beginList("blocks");
    f.os << f.ind() << "hex (0 1 2 3 4 5 6 7)\n" << f.ind() << "(\n";
    ++f.level;
    f.os << f.ind() << "$!backgroundMesh/xCells\n"
         << f.ind() << "$!backgroundMesh/yCells\n"
         << f.ind() << "$!backgroundMesh/zCells\n";
    --f.level;
    f.os << f.ind() << ")\n" << f.ind() << "simpleGrading (1 1 1)\n";
    f.endList();

    f.beginList("edges");
    f.endList();
    f.beginList("mergePatchPairs");
    f.endList(false);
    return f.os.str();
}

// blockMeshCylindricalConfiguration.
std::string cylindricalBlockMesh(BoundBox bb, BoundBox rzbb, bool boundsOpt, L3 nCells, long refineFactor,
                                 const PatchOpts& opts, bool clearBoundary, std::ostream& log) {
    const V mid{0.5 * (bb.min[0] + bb.max[0]), 0.5 * (bb.min[1] + bb.max[1]), 0.5 * (bb.min[2] + bb.max[2])};
    const double m = bb.mag();
    const double rootSmall = std::sqrt(DBL_EPSILON);
    if (!(std::fabs(mid[0] / m) < rootSmall && std::fabs(mid[1] / m) < rootSmall))
        throw Fatal(
            "Attempting to create a cylindrical background mesh\n"
            "but the geometry bounds are not aligned with the z-axis.");
    bool rotatingZonesOpt = true;
    if (rzbb.volume() == 0) {
        rotatingZonesOpt = false;
        log << warning(
            "Foam::blockMeshCylindricalConfiguration::blockMeshCylindricalConfiguration(const "
            "Foam::fileName&, const Foam::fileName&, const Foam::Time&, const Foam::meshingSurfaceList&, "
            "const bool&, const Foam::Vector<int>&, Foam::label, const Foam::HashTable<Foam::Pair<Foam::word> "
            ">&, bool)",
            "blockMeshCylindricalConfiguration.C", 445,
            "Creating a cylindrical background mesh without a rotatingZone specified by the "
            "'-rotatingZones' option.\n");
        for (int i = 0; i < 3; ++i) {
            rzbb.min[i] = 0.4 * bb.min[i];
            rzbb.max[i] = 0.4 * bb.max[i];
        }
    }

    if (nCells == L3{0, 0, 0}) {
        const long boxCells = 5, radialCells = 15;
        const V s = bb.span();
        nCells = {boxCells, radialCells, static_cast<long>(2.0 * static_cast<double>(radialCells) * s[2] / s[0])};
    }
    const double rf = roundingScale(0.01 * bb.minDim());
    if (!boundsOpt || rotatingZonesOpt) {
        const double pi = 3.14159265358979323846;
        const double expansion = 1.0 / std::cos((45.0 / static_cast<double>(nCells[0])) * pi / 180.0);
        auto inflate = [&](BoundBox& b) {
            for (int i = 0; i < 2; ++i) {
                b.min[i] = expansion * b.min[i];
                b.max[i] = expansion * b.max[i];
            }
        };
        if (!boundsOpt) {
            inflate(bb);
            roundBoundingBox(bb, rf, log);
        }
        if (rotatingZonesOpt) {
            inflate(rzbb);
            roundBoundingBox(rzbb, rf, log);
        }
    }
    const double radBox = std::ceil(0.3 * rzbb.max[0] / rf) * rf;
    for (long& c : nCells) c *= refineFactor;

    CaseFile f("system", "blockMeshDict");
    const double radOut = bb.max[0];
    const double radIn = rzbb.max[0];
    const long inCells =
        static_cast<long>(std::ceil((radIn - radBox) * static_cast<double>(nCells[1]) / (radOut - radBox)));
    const long outCells = nCells[1] - inCells;
    f.beginDict("backgroundMesh");
    const std::string i = f.ind();
    f.os << i << "radOut     " << num(radOut) << ";\n"
         << i << "radIn      " << num(radIn) << ";\n"
         << i << "radBox     " << num(radBox) << ";\n\n"
         << i << "zMin       " << num(bb.min[2]) << ";\n"
         << i << "zMax       " << num(bb.max[2]) << ";\n\n"
         << i << "boxCells   " << nCells[0] << ";\n"
         << i << "inCells    " << inCells << ";\n"
         << i << "outCells   " << outCells << ";\n"
         << i << "zCells     " << nCells[2] << ";\n\n"
         << i << "outGrading 2.0;\n\n"
         << i << "radOutN    #neg $radOut;\n"
         << i << "radInN     #neg $radIn;\n"
         << i << "radBoxN    #neg $radBox;\n";
    f.endDict();
    f.os << "convertToMeters 1;\n\n";

    writeDefaultPatch(f, opts, log);
    beginBoundary(f, opts, kCylindricalPatches, clearBoundary, log);
    static const char* zFaces[2][9] = {
        {"(0 1 2 3)", "(0 4 5 1)", "(1 5 6 2)", "(2 6 7 3)", "(3 7 4 0)", "(4 8 9 5)", "(5 9 10 6)", "(6 10 11 7)",
         "(7 11 8 4)"},
        {"(12 13 14 15)", "(12 16 17 13)", "(13 17 18 14)", "(14 18 19 15)", "(15 19 16 12)", "(16 20 21 17)",
         "(17 21 22 18)", "(18 22 23 19)", "(19 23 20 16)"}};
    for (std::size_t k = 0; k < kCylindricalPatches.size(); ++k) {
        const bool found = opts.count(kCylindricalPatches[k] + "Patch") > 0;
        if (clearBoundary && !found) continue;
        std::pair<std::string, std::string> p{kCylindricalPatches[k], "patch"};
        if (found) p = readPatchOption(opts, kCylindricalPatches[k] + "Patch");
        f.beginDict(p.first);
        f.os << f.ind() << "type " << p.second << ";\n";
        f.beginList("faces");
        for (const char* fc : zFaces[k]) f.os << f.ind() << fc << "\n";
        f.endList(false);
        f.endDict(k != 1);
    }
    f.endList();

    f.beginDict("geometry");
    double zMin = roundDown(bb.min[2], 10);
    double zMax = roundUp(bb.max[2], 10);
    const double span = zMax - zMin;
    zMax += span;
    zMin -= span;
    const char* geometries[2] = {"rotatingZone", "outer"};
    const char* dims[2] = {"radIn", "radOut"};
    for (int g = 0; g < 2; ++g) {
        f.beginDict(geometries[g]);
        f.os << f.ind() << "type cylinder;\n"
             << f.ind() << "point1 (0 0 " << num(zMin) << ");\n"
             << f.ind() << "point2 (0 0 " << num(zMax) << ");\n"
             << f.ind() << "radius $!backgroundMesh/" << dims[g] << ";\n";
        f.endDict();
    }
    f.endDict();

    f.beginList("vertices");
    auto projected = [&](const std::string& x, const std::string& y, const std::string& z, const std::string& surf) {
        f.os << f.ind() << "project\n";
        writeVertex(f, x, y, z);
        f.os << f.ind() << "(" << surf << ")\n\n";
    };
    for (const std::string& dir : kCylindricalPatches) {
        writeVertex(f, "radBoxN", "radBoxN", dir);
        writeVertex(f, "radBox", "radBoxN", dir);
        writeVertex(f, "radBox", "radBox", dir);
        writeVertex(f, "radBoxN", "radBox", dir);
        f.os << "\n";
        projected("radInN", "radInN", dir, "rotatingZone");
        projected("radIn", "radInN", dir, "rotatingZone");
        projected("radIn", "radIn", dir, "rotatingZone");
        projected("radInN", "radIn", dir, "rotatingZone");
        projected("radOutN", "radOutN", dir, "outer");
        projected("radOut", "radOutN", dir, "outer");
        projected("radOut", "radOut", dir, "outer");
        projected("radOutN", "radOut", dir, "outer");
    }
    f.endList();

    f.os << "boxMesh\n";
    writeVertex(f, "boxCells", "boxCells", "zCells");
    f.os << "simpleGrading (1 1 1);\n\ninMesh\n";
    writeVertex(f, "boxCells", "inCells", "zCells");
    f.os << "simpleGrading (1 1 1);\n\noutMesh\n";
    writeVertex(f, "boxCells", "outCells", "zCells");
    f.os << "simpleGrading (1 $!backgroundMesh/outGrading 1);\n\n";

    f.beginList("blocks");
    const std::string b = f.ind();
    f.os << b << "hex (0 1 2 3 12 13 14 15) $boxMesh\n\n"
         << b << "hex (1 0 4 5 13 12 16 17) $inMesh\n"
         << b << "hex (0 3 7 4 12 15 19 16) $inMesh\n"
         << b << "hex (2 1 5 6 14 13 17 18) $inMesh\n"
         << b << "hex (3 2 6 7 15 14 18 19) $inMesh\n\n"
         << b << "hex (5 4  8  9 17 16 20 21) $outMesh\n"
         << b << "hex (4 7 11  8 16 19 23 20) $outMesh\n"
         << b << "hex (6 5  9 10 18 17 21 22) $outMesh\n"
         << b << "hex (7 6 10 11 19 18 22 23) $outMesh\n";
    f.endList();

    f.beginList("edges");
    const std::string e = f.ind();
    f.os << e << "project  4  5  (rotatingZone)\n"
         << e << "project  5  6  (rotatingZone)\n"
         << e << "project  6  7  (rotatingZone)\n"
         << e << "project  7  4  (rotatingZone)\n"
         << e << "project 16 17  (rotatingZone)\n"
         << e << "project 17 18  (rotatingZone)\n"
         << e << "project 18 19  (rotatingZone)\n"
         << e << "project 19 16  (rotatingZone)\n\n"
         << e << "project  8  9  (outer)\n"
         << e << "project  9 10  (outer)\n"
         << e << "project 10 11  (outer)\n"
         << e << "project 11  8  (outer)\n"
         << e << "project 20 21  (outer)\n"
         << e << "project 21 22  (outer)\n"
         << e << "project 22 23  (outer)\n"
         << e << "project 23 20  (outer)\n";
    f.endList();
    f.os << "mergePatchPairs\n(\n);\n";
    return f.os.str();
}

struct SnappyOptions {
    long refinementLevel = 2;
    std::vector<std::pair<std::string, long>> surfaceLevels, refinementRegions, layers;
    struct Box {
        V min, max;
        long level;
    };
    std::vector<Box> refinementBoxes;
    struct Dist {
        std::string surface;
        double dist;
        long level;
    };
    std::vector<Dist> refinementDists;
    bool explicitFeatures = false;
    double firstLayerThickness = 0;
    double layerExpansionRatio = 1.2;
    bool insidePointsOpt = false;
    std::vector<V> insidePoints;
    long nCellsBetweenLevels = 3;
};

void writePatchInfo(CaseFile& f, const std::string& type, const std::string& group = "") {
    if (group.empty()) {
        f.os << f.ind() << "patchInfo { type " << type << "; }\n";
    } else {
        f.beginDict("patchInfo");
        f.os << f.ind() << "type " << type << ";\n" << f.ind() << "inGroups (" << group << ");\n";
        f.endDict(false);
    }
}

void writeLevel(CaseFile& f, long l) { f.os << f.ind() << "level (" << l << " " << l << ");\n"; }

void writeRegionsRefinement(CaseFile& f, const SnappyOptions& o, const std::vector<std::string>& inlets,
                            const std::vector<std::string>& outlets) {
    if (inlets.empty() && outlets.empty()) return;
    f.os << "\n";
    f.beginDict("regions");
    auto region = [&](const std::string& regionName, const std::vector<std::string>& regions) {
        if (regions.empty()) return;
        if (regions.size() == 1)
            f.os << f.ind() << regions[0] << "\n";
        else
            f.os << f.ind() << "\"" << regionName << ".*\"\n";
        f.beginDict();
        writeLevel(f, o.refinementLevel);
        std::string group = regionName;
        if (regions.size() == 1 && regions[0] == regionName) group.clear();
        writePatchInfo(f, "patch", group);
        f.endDict(false);
    };
    region("inlet", inlets);
    region("outlet", outlets);
    f.endDict(false);
}

std::string snappyHexMeshDict(const SurfaceList& sl, const SnappyOptions& o) {
    CaseFile f("system", "snappyHexMeshDict");
    f.os << "#includeEtc \"caseDicts/mesh/generation/snappyHexMeshDict.cfg\"\n\n";
    f.entry("castellatedMesh", "on");
    f.os << "\n";
    f.entry("snap", "on");
    f.os << "\n";
    f.entry("addLayers", o.layers.empty() ? "off" : "on");
    f.os << "\n";

    f.beginDict("geometry");
    for (std::size_t i = 0; i < sl.s.size(); ++i) {
        const MeshingSurface& m = sl.s[i];
        if (i != 0) f.os << "\n";
        f.beginDict(m.name);
        f.os << f.ind() << "type triSurface;\n" << f.ind() << "file \"" << m.file << "\";\n";
        if (!m.inletRegions.empty() || !m.outletRegions.empty()) {
            f.beginDict("regions");
            for (const std::string& r : m.inletRegions) {
                const std::string patch = (r == "<inletRegion>" || m.inletRegions.size() == 1) ? "inlet" : r;
                f.os << f.ind() << r << " { name " << patch << "; }\n";
            }
            for (const std::string& r : m.outletRegions) {
                const std::string patch = (r == "<outletRegion>" || m.outletRegions.size() == 1) ? "outlet" : r;
                f.os << f.ind() << r << " { name " << patch << "; }\n";
            }
            f.endDict(false);
        }
        f.endDict(false);
    }
    for (std::size_t i = 0; i < o.refinementBoxes.size(); ++i) {
        f.os << "\n";
        f.beginDict("box" + std::to_string(i));
        f.os << f.ind() << "type box;\n"
             << f.ind() << "min " << vec(o.refinementBoxes[i].min) << ";\n"
             << f.ind() << "max " << vec(o.refinementBoxes[i].max) << ";\n";
        f.endDict();
    }
    f.endDict();

    f.beginDict("castellatedMeshControls");
    f.beginList("features");
    if (o.explicitFeatures)
        for (const MeshingSurface& m : sl.s) f.os << f.ind() << "{ file \"" << m.name << ".eMesh\"; level 1; }\n";
    f.endList();

    f.beginDict("refinementSurfaces");
    for (std::size_t i = 0; i < sl.s.size(); ++i) {
        const MeshingSurface& m = sl.s[i];
        if (i != 0) f.os << "\n";
        f.beginDict(m.name);
        long rl = o.refinementLevel;
        for (const auto& [n, l] : o.surfaceLevels)
            if (n == m.name) {
                rl = l;
                break;
            }
        writeLevel(f, rl);
        switch (m.type) {
            case SurfaceType::Wall:
                writePatchInfo(f, "wall");
                writeRegionsRefinement(f, o, m.inletRegions, m.outletRegions);
                break;
            case SurfaceType::External:
                writePatchInfo(f, "wall", "externalWall");
                writeRegionsRefinement(f, o, m.inletRegions, m.outletRegions);
                break;
            case SurfaceType::CellZone:
            case SurfaceType::RotatingZone:
                f.os << f.ind() << "faceZone " << m.name << ";\n"
                     << f.ind() << "cellZone " << m.name << ";\n"
                     << f.ind() << "mode inside;\n";
                break;
            case SurfaceType::Baffle:
                writePatchInfo(f, "wall");
                f.os << f.ind() << "faceZone " << m.name << ";\n" << f.ind() << "faceType boundary;\n";
                break;
        }
        f.endDict(false);
    }
    f.endDict();

    auto region = [&](const std::string& name, long level) {
        f.beginDict(name);
        f.os << f.ind() << "mode    inside;\n" << f.ind() << "level   " << level << ";\n";
        f.endDict(false);
    };
    if (o.refinementRegions.empty() && o.refinementBoxes.empty() && o.refinementDists.empty()) {
        f.os << f.ind() << "// delete \"-disabled\" below to enable refinementRegions\n";
        f.beginDict("refinementRegions-disabled");
        region("<surface>", o.refinementLevel);
        f.endDict();
    } else {
        f.beginDict("refinementRegions");
        for (const auto& [n, l] : o.refinementRegions) region(n, l);
        for (std::size_t i = 0; i < o.refinementBoxes.size(); ++i)
            region("box" + std::to_string(i), o.refinementBoxes[i].level);
        for (const auto& d : o.refinementDists) {
            f.beginDict(d.surface);
            f.os << f.ind() << "mode    distance;\n"
                 << f.ind() << "levels   ((" << num(d.dist) << " " << d.level << "));\n";
            f.endDict(false);
        }
        f.endDict();
    }
    if (o.insidePointsOpt) {
        f.beginList("insidePoints");
        for (const V& p : o.insidePoints) f.os << f.ind() << vec(p) << "\n";
        f.endList();
    } else {
        f.os << f.ind() << "insidePoint " << vec(o.insidePoints[0]) << ";\n";
    }
    f.os << f.ind() << "nCellsBetweenLevels " << o.nCellsBetweenLevels << ";\n";
    f.endDict();

    f.beginDict("snapControls");
    f.os << f.ind() << "explicitFeatureSnap    " << (o.explicitFeatures ? "on" : "off") << ";\n"
         << f.ind() << "implicitFeatureSnap    " << (o.explicitFeatures ? "off" : "on") << ";\n";
    f.endDict();

    f.beginDict("addLayersControls");
    f.beginDict("layers");
    if (o.layers.empty()) {
        for (const MeshingSurface& m : sl.s)
            if (m.type == SurfaceType::Wall || m.type == SurfaceType::External || m.type == SurfaceType::Baffle)
                f.os << f.ind() << "\"" << m.name << ".*\" { nSurfaceLayers 0; }\n";
    } else {
        for (const auto& [n, l] : o.layers) f.os << f.ind() << "\"" << n << ".*\" { nSurfaceLayers " << l << "; }\n";
    }
    f.endDict();
    const bool relativeSizes = o.firstLayerThickness == 0;
    const std::string i = f.ind();
    f.os << i << "relativeSizes       "
         << (relativeSizes ? "on; // off, usually with firstLayerThickness"
                           : "off; // on, usually with finalLayerThickness")
         << "\n"
         << i << "expansionRatio      " << num(o.layerExpansionRatio) << ";\n"
         << i << "finalLayerThickness" << (relativeSizes ? " " : "-disabled ") << "0.5;\n"
         << i << "minThickness        " << num(relativeSizes ? 0.001 : 0.5 * o.firstLayerThickness) << ";\n"
         << i << "firstLayerThickness" << (relativeSizes ? "-disabled " : " ") << num(o.firstLayerThickness) << ";\n"
         << i << "maxThicknessToMedialRatio-disabled 0.3;\n";
    f.endDict();

    f.os << "// delete \"-disabled\" to output mesh data, e.g. for layers\n";
    f.beginList("writeFlags-disabled");
    f.os << f.ind() << "scalarLevels\n" << f.ind() << "layerSets\n" << f.ind() << "layerFields\n";
    f.endList();
    f.os << "mergeTolerance 1e-6;";
    return f.os.str();
}

std::string surfaceFeaturesDict(const SurfaceList& sl) {
    CaseFile f("system", "surfaceFeaturesDict");
    f.beginList("surfaces");
    for (const MeshingSurface& m : sl.s) f.os << f.ind() << "\"" << m.file << "\"\n";
    f.endList();
    f.os << "includedAngle   150;\n\n";
    f.beginDict("subsetFeatures");
    f.os << f.ind() << "nonManifoldEdges yes;\n" << f.ind() << "openEdges        yes;\n";
    f.endDict();
    f.beginDict("trimFeatures");
    f.os << f.ind() << "minElem         0;\n" << f.ind() << "minLen          0;\n";
    f.endDict();
    f.os << "writeObj        yes;";
    return f.os.str();
}

std::string meshQualityDict() {
    CaseFile f("system", "meshQualityDict");
    f.os << "#includeEtc \"caseDicts/mesh/generation/meshQualityDict.cfg\"\n\n"
            "//- minFaceWeight (0 -> 0.5)\n//minFaceWeight 0.02;";
    return f.os.str();
}

// Foam::readDir(dir, file) as OpenFOAM 13 returns it: the names (variant
// extensions .gz/.orig taken off) in a HashSet<fileName> of 128 buckets,
// filled in directory order.
std::vector<std::string> readDir13(const std::string& dir) {
    FoamHashOrder set(128);
    DIR* d = ::opendir(dir.c_str());
    if (!d) return {};
    while (const dirent* e = ::readdir(d)) {
        std::string name = e->d_name;
        if (name.empty() || name[0] == '.') continue;
        const std::string ext = extOf(name);
        if (name.back() == '~' || ext == "bak" || ext == "BAK" || ext == "old" || ext == "save") continue;
        struct stat st {};
        if (::stat((dir + "/" + name).c_str(), &st) != 0 || !S_ISREG(st.st_mode)) continue;
        if (ext == "gz" || ext == "orig") name = lessExt(name);
        set.insert(name);
    }
    ::closedir(d);
    return set.keys();
}

const std::set<std::string> kBoolOptions = {
    "rm", "cylindricalBackground", "noBackground", "clearBoundary", "explicitFeatures", "closedDomain"};
const std::set<std::string> kValueOptions = {"region",
                                             "surface",
                                             "nCells",
                                             "minDimCells",
                                             "bounds",
                                             "refineBackground",
                                             "refinementLevel",
                                             "surfaceLevels",
                                             "refinementRegions",
                                             "refinementBoxes",
                                             "refinementDists",
                                             "defaultPatch",
                                             "xMinPatch",
                                             "xMaxPatch",
                                             "yMinPatch",
                                             "yMaxPatch",
                                             "zMinPatch",
                                             "zMaxPatch",
                                             "layers",
                                             "firstLayerThickness",
                                             "layerExpansionRatio",
                                             "cellZones",
                                             "rotatingZones",
                                             "baffles",
                                             "insidePoint",
                                             "insidePoints",
                                             "nCellsBetweenLevels",
                                             "inletRegions",
                                             "outletRegions"};

}  // namespace

int runSnappyHexMeshConfig(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    try {
        std::map<std::string, std::string> opt;
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela snappyHexMeshConfig [options]\n"
                             "Write blockMeshDict, snappyHexMeshDict, surfaceFeaturesDict and\n"
                             "meshQualityDict for the surfaces in constant/geometry, as OpenFOAM 13's\n"
                             "snappyHexMeshConfig does (same options).\n";
                return 0;
            }
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
                continue;
            }
            if (s.size() < 2 || s[0] != '-') throw Fatal("Wrong number of arguments, expected 0 found 1");
            const std::string name = s.substr(1);
            if (kBoolOptions.count(name)) {
                opt[name] = "";
            } else if (kValueOptions.count(name)) {
                if (i + 1 >= argv.size()) throw Fatal("option -" + name + " needs a value");
                opt[name] = argv[++i];
            } else {
                refuse("option " + s + " is not supported");
            }
        }
        auto found = [&](const std::string& k) { return opt.count(k) > 0; };

        io::setFoundationDialect(true);
        const io::ControlDict control = io::readControlDict(caseDir);
        gPrec = control.writePrecision;
        const fs::path root(caseDir);
        std::ostringstream log;
        log << "Create time\n\n";

        std::string dir = "system";
        if (found("region")) {
            const std::string region = asWord(readSingle("region", opt["region"]), "region");
            dir = "system/" + region;
            std::error_code ec;
            fs::create_directories(root / dir, ec);
        }

        if (found("rm")) {
            log << "Deleting mesh configuration files in '" << dir << "'\n";
            int count = 0;
            for (const char* d : {"snappyHexMeshDict", "blockMeshDict", "meshQualityDict", "surfaceFeaturesDict"}) {
                std::error_code ec;
                if (fs::remove(root / dir / d, ec)) {
                    log << "+ " << d << "\n";
                    ++count;
                }
            }
            if (count == 0) log << "+ No files to delete\n";
            log << "\nEnd\n\n";
            std::cout << log.str();
            return 0;
        }

        log << "Writing mesh configuration files to '" << dir << "'\n\n";

        std::vector<std::string> surfacePaths;
        if (found("surface")) {
            surfacePaths.push_back((root / opt["surface"]).string());
        } else {
            std::string gdir = "constant/geometry";
            if (!fs::is_directory(root / gdir) && fs::is_directory(root / "constant/triSurface"))
                gdir = "constant/triSurface";
            for (const std::string& n : readDir13((root / gdir).string()))
                if (isSurfaceExt(n)) surfacePaths.push_back((root / gdir / n).string());
            if (surfacePaths.empty())
                throw Fatal("No surface geometry files found in " + gdir + "\nor provided using the '-surface' option");
        }

        std::vector<std::string> cellZones, rotatingZones, baffles, inletRegions, outletRegions;
        if (found("cellZones")) cellZones = wordListOption("cellZones", opt["cellZones"]);
        if (found("rotatingZones")) rotatingZones = wordListOption("rotatingZones", opt["rotatingZones"]);
        if (found("baffles")) baffles = wordListOption("baffles", opt["baffles"]);

        BoundBox bounds;
        if (found("bounds")) {
            const std::vector<Node> b = readListOption("bounds", opt["bounds"], 1);
            if (b.size() != 2)
                throw Fatal(
                    "Argument to '-bounds' should be of the form '(<min> <max>)'\n"
                    "with the <min> and <max> bounds of a bounding box");
            bounds.min = asVector(b[0], "bounds");
            bounds.max = asVector(b[1], "bounds");
            log << "Bounding box specified by '-bounds' option: " << bounds.str() << "\n";
        }
        if (found("inletRegions")) inletRegions = wordListOption("inletRegions", opt["inletRegions"]);
        if (found("outletRegions")) outletRegions = wordListOption("outletRegions", opt["outletRegions"]);
        const bool closedDomain = found("closedDomain");

        // meshingSurfaceList
        SurfaceList sl;
        for (const std::string& p : surfacePaths) {
            sl.s.push_back(loadSurface(p));
            mergeBoundingBoxes(sl.bb, sl.s.back().bb);
        }
        std::size_t externalID = 0;
        for (std::size_t i = 0; i < sl.s.size(); ++i) {
            MeshingSurface& m = sl.s[i];
            BoundBox inflated = m.bb;
            inflated.inflate(1e-4);
            if (m.closed && m.nParts == 1 && (closedDomain || m.regions.size() != 1) && inflated.contains(sl.bb)) {
                externalID = i;
                m.type = SurfaceType::External;
                if (regionsValid(inletRegions, m.regions, "-inletRegions")) m.inletRegions = inletRegions;
                if (regionsValid(outletRegions, m.regions, "-outletRegions")) m.outletRegions = outletRegions;
                if (m.inletRegions.empty() && m.outletRegions.empty() && !closedDomain) {
                    m.inletRegions.push_back("<inletRegion>");
                    m.outletRegions.push_back("<outletRegion>");
                }
            }
        }
        if (externalID != 0) std::swap(sl.s[0], sl.s[externalID]);
        if (!rotatingZones.empty()) setSurfaceTypes(sl, rotatingZones, SurfaceType::RotatingZone);
        if (!baffles.empty()) setSurfaceTypes(sl, baffles, SurfaceType::Baffle);
        for (const MeshingSurface& m : sl.s)
            if (m.type == SurfaceType::RotatingZone) mergeBoundingBoxes(sl.rzbb, m.bb);
        if (cellZones.empty()) {
            for (std::size_t i = 0; i < sl.s.size(); ++i) {
                MeshingSurface& m = sl.s[i];
                if (m.type == SurfaceType::External || m.type == SurfaceType::RotatingZone || m.nParts != 1 ||
                    !m.closed)
                    continue;
                for (std::size_t j = 0; j < sl.s.size(); ++j)
                    if (i != j && m.bb.contains(sl.s[j].bb)) m.type = SurfaceType::CellZone;
            }
        } else {
            setSurfaceTypes(sl, cellZones, SurfaceType::CellZone);
        }

        log << "Case contains the following surface geometry files:\n";
        for (const MeshingSurface& m : sl.s) {
            log << "+ " << m.name << "\n"
                << "  + File: \"" << m.file << "\"\n"
                << "  + Bounding box: " << m.bb.str() << "\n"
                << "  + " << (m.closed ? "Closed" : "Open") << " surface\n";
            switch (m.type) {
                case SurfaceType::External:
                    log << "  + External boundary surface\n";
                    if (!m.inletRegions.empty()) log << "  + Inlet regions: " << joinComma(m.inletRegions) << "\n";
                    if (!m.outletRegions.empty()) log << "  + Outlet regions: " << joinComma(m.outletRegions) << "\n";
                    break;
                case SurfaceType::Wall:
                    log << "  + Wall boundary surface\n";
                    break;
                case SurfaceType::CellZone:
                    log << "  + Cell zone surface\n";
                    break;
                case SurfaceType::RotatingZone:
                    log << "  + Rotating zone surface\n";
                    break;
                case SurfaceType::Baffle:
                    log << "  + Baffle wall surface\n";
                    break;
            }
        }
        log << "\n";
        if (bounds.volume() != 0) {
            if (bounds.contains(sl.bb))
                log << "Specified bounding box contains the overall bounding box\n";
            else
                log << warning("void Foam::meshingSurfaceList::setBounds(const Foam::boundBox&)",
                               "meshingSurfaceList.C", 296,
                               "Specified bounding box does not contain the overall bounding box");
            if (bounds.mag() > 1.5 * sl.bb.mag()) {
                log << "Specified bounding box is > (1.5 * overall bounding box)\n"
                       "**Assuming this is an external flow**\n";
                sl.s[0].type = SurfaceType::Wall;
            }
            log << "\n";
            sl.bb = bounds;
        }

        L3 nCells{0, 0, 0};
        if (found("nCells")) nCells = asLabelVector(readSingle("nCells", opt["nCells"]), "nCells");
        const long minDimCells =
            found("minDimCells") ? asLabel(readSingle("minDimCells", opt["minDimCells"]), "minDimCells") : 0;
        const long refineFactor =
            found("refineBackground")
                ? asLabel(readSingle("refineBackground", opt["refineBackground"]), "refineBackground")
                : 1;
        PatchOpts patchOpts;
        std::vector<std::string> patchNames = kCartesianPatches;
        patchNames.push_back("default");
        for (const std::string& p : patchNames) {
            const std::string o = p + "Patch";
            if (!found(o)) continue;
            const std::vector<std::string> w = wordListOption(o, opt[o]);
            if (w.size() != 2)
                throw Fatal("Argument to option '-" + o + "' is " + opt[o] +
                            "\nIt should be of the form \"<name> <type>\"");
            patchOpts[o] = {w[0], w[1]};
        }
        const bool clearBoundary = found("clearBoundary");

        std::vector<std::pair<std::string, std::string>> files;  // name, text
        if (!found("noBackground")) {
            if (found("cylindricalBackground"))
                files.emplace_back("blockMeshDict", cylindricalBlockMesh(sl.bb, sl.rzbb, found("bounds"), nCells,
                                                                         refineFactor, patchOpts, clearBoundary, log));
            else
                files.emplace_back("blockMeshDict", cartesianBlockMesh(sl.bb, found("bounds"), nCells, minDimCells,
                                                                       refineFactor, patchOpts, clearBoundary, log));
        }

        SnappyOptions so;
        if (found("refinementLevel"))
            so.refinementLevel = asLabel(readSingle("refinementLevel", opt["refinementLevel"]), "refinementLevel");
        auto pairs = [&](const std::string& o) {
            std::vector<std::pair<std::string, long>> out;
            if (!found(o)) return out;
            for (const Node& n : readListOption(o, opt[o], 1))
                out.emplace_back(asWord(tupleItem(n, 0, 2, o), o), asLabel(tupleItem(n, 1, 2, o), o));
            return out;
        };
        so.surfaceLevels = pairs("surfaceLevels");
        so.refinementRegions = pairs("refinementRegions");
        if (found("refinementBoxes"))
            for (const Node& n : readListOption("refinementBoxes", opt["refinementBoxes"], 2))
                so.refinementBoxes.push_back({asVector(tupleItem(n, 0, 3, "refinementBoxes"), "refinementBoxes"),
                                              asVector(tupleItem(n, 1, 3, "refinementBoxes"), "refinementBoxes"),
                                              asLabel(tupleItem(n, 2, 3, "refinementBoxes"), "refinementBoxes")});
        if (found("refinementDists"))
            for (const Node& n : readListOption("refinementDists", opt["refinementDists"], 1))
                so.refinementDists.push_back({asWord(tupleItem(n, 0, 3, "refinementDists"), "refinementDists"),
                                              asScalar(tupleItem(n, 1, 3, "refinementDists"), "refinementDists"),
                                              asLabel(tupleItem(n, 2, 3, "refinementDists"), "refinementDists")});
        so.explicitFeatures = found("explicitFeatures");
        so.layers = pairs("layers");
        if (found("firstLayerThickness"))
            so.firstLayerThickness =
                asScalar(readSingle("firstLayerThickness", opt["firstLayerThickness"]), "firstLayerThickness");
        if (found("layerExpansionRatio"))
            so.layerExpansionRatio =
                asScalar(readSingle("layerExpansionRatio", opt["layerExpansionRatio"]), "layerExpansionRatio");
        if (found("insidePoint") && found("insidePoints"))
            throw Fatal("Options '-insidePoint' and '-insidePoints' cannot both be selected");
        if (found("insidePoints")) {
            for (const Node& n : readListOption("insidePoints", opt["insidePoints"], 1))
                so.insidePoints.push_back(asVector(n, "insidePoints"));
            so.insidePointsOpt = true;
        } else {
            so.insidePoints.push_back(found("insidePoint")
                                          ? asVector(readSingle("insidePoint", opt["insidePoint"]), "insidePoint")
                                          : V{0, 0, 0});
        }
        if (found("nCellsBetweenLevels"))
            so.nCellsBetweenLevels =
                asLabel(readSingle("nCellsBetweenLevels", opt["nCellsBetweenLevels"]), "nCellsBetweenLevels");

        if (so.explicitFeatures) files.emplace_back("surfaceFeaturesDict", surfaceFeaturesDict(sl));
        files.emplace_back("snappyHexMeshDict", snappyHexMeshDict(sl, so));
        files.emplace_back("meshQualityDict", meshQualityDict());

        for (auto& [name, text] : files) {
            // The header's location is that of the system directory.
            const std::string from = "location    \"system\";";
            const std::size_t at = text.find(from);
            if (at != std::string::npos && dir != "system")
                text.replace(at, from.size(), "location    \"" + dir + "\";");
            CaseFile out("", "");
            out.os.str("");
            out.os << text;
            out.write(root / dir / name);
        }
        log << "\nEnd\n\n";
        std::cout << log.str();
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela snappyHexMeshConfig):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

}  // namespace vela::utilities
