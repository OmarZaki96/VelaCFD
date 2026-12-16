// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela surfaceFeatureConvert [-scale f] <input> <output>`: OpenFOAM
// v1912's surfaceFeatureConvert (edgeMesh conversion), matched black-box:
//  - .eMesh input: the points list, then the edges list (ASCII);
//  - .obj input (OBJedgeFormat): lines without comments ('#') or empty
//    ones, '\' continues a line; "v x y z" points, "l a b c ..." a chain of
//    edges, "f a b" (two vertices only) one edge; points no edge uses are
//    dropped (the others keep their order);
//  - output .eMesh (class featureEdgeMesh, ASCII, a note with the date,
//    location = the output's directory), .obj or legacy .vtk, numbers at 6
//    significant digits (VTK coordinates in single precision);
//  - -scale multiplies the points when > 0.
#include <algorithm>
#include <array>
#include <cctype>
#include <cstdlib>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "meshed_surface_io.hpp"
#include "vela/io/lexer.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/utilities/surface_convert.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "surfaceFeatureConvert";
using P3 = std::array<double, 3>;
using E2 = std::array<long, 2>;

struct EdgeMesh {
    std::vector<P3> points;
    std::vector<E2> edges;
};

std::string dateTime() {
    const std::time_t t = std::time(nullptr);
    char buf[32];
    std::strftime(buf, sizeof buf, "%Y-%m-%dT%H:%M:%S", std::localtime(&t));
    return buf;
}

// Foam::readScalar / readLabel of a whole string (strtold; trailing
// whitespace allowed).
double wholeScalar(const std::string& s, const std::string& file) {
    char* end = nullptr;
    const long double v = std::strtold(s.c_str(), &end);
    while (end && *end && std::isspace(static_cast<unsigned char>(*end))) ++end;
    if (end == s.c_str() || (end && *end)) io::refuse(kTool, file + ": cannot read number '" + s + "'");
    return static_cast<double>(v);
}

long wholeLabel(const std::string& s, const std::string& file) {
    char* end = nullptr;
    const long v = std::strtol(s.c_str(), &end, 10);
    while (end && *end && std::isspace(static_cast<unsigned char>(*end))) ++end;
    if (end == s.c_str() || (end && *end)) io::refuse(kTool, file + ": cannot read vertex '" + s + "'");
    return v;
}

EdgeMesh readObjEdges(const std::string& file) {
    std::ifstream is(file);
    if (!is.good()) throw std::runtime_error("Cannot read file \"" + file + "\"");
    auto getLineNoComment = [&]() {
        std::string line;
        do {
            if (!std::getline(is, line)) line.clear();
        } while ((line.empty() || line[0] == '#') && is.good());
        return line;
    };
    std::vector<P3> pts;
    std::vector<E2> edges;
    std::vector<long> used;
    while (is.good()) {
        std::string line = getLineNoComment();
        while (!line.empty() && line.back() == '\\') {
            line.pop_back();
            line += getLineNoComment();
        }
        std::vector<std::string> tok;
        {
            std::size_t i = 0;
            while (i < line.size()) {
                while (i < line.size() && std::isspace(static_cast<unsigned char>(line[i]))) ++i;
                if (i >= line.size()) break;
                std::size_t j = i;
                while (j < line.size() && !std::isspace(static_cast<unsigned char>(line[j]))) ++j;
                tok.push_back(line.substr(i, j - i));
                i = j;
            }
        }
        if (tok.size() < 2) continue;
        std::string cmd;
        for (char c : tok[0])
            if (c != '"' && c != '\'' && c != '/' && c != ';' && c != '{' && c != '}') cmd.push_back(c);
        auto vertices = [&]() {
            std::vector<long> v;
            for (std::size_t k = 1; k < tok.size(); ++k) {
                const auto slash = tok[k].find('/');
                v.push_back(wholeLabel(slash != std::string::npos ? tok[k].substr(0, slash) : tok[k], file) - 1);
            }
            for (long x : v)
                if (x < 0 || x >= static_cast<long>(pts.size()))
                    io::refuse(kTool, file + ": vertex " + std::to_string(x + 1) + " out of range");
            return v;
        };
        auto addChain = [&](const std::vector<long>& v) {
            for (std::size_t i = 1; i < v.size(); ++i) {
                edges.push_back({v[i - 1], v[i]});
                used[static_cast<std::size_t>(v[i - 1])] = v[i - 1];
                used[static_cast<std::size_t>(v[i])] = v[i];
            }
        };
        if (cmd == "v") {
            if (tok.size() < 4) io::refuse(kTool, file + ": vertex line with fewer than 3 coordinates");
            pts.push_back({wholeScalar(tok[1], file), wholeScalar(tok[2], file), wholeScalar(tok[3], file)});
            used.push_back(-1);
        } else if (cmd == "l") {
            addChain(vertices());
        } else if (cmd == "f") {
            const std::vector<long> v = vertices();
            if (v.size() == 2) addChain(v);
        }
    }
    EdgeMesh m;
    long nUsed = 0;
    for (std::size_t i = 0; i < pts.size(); ++i)
        if (used[i] >= 0) {
            used[i] = nUsed++;
            m.points.push_back(pts[i]);
        }
    for (E2& e : edges) e = {used[static_cast<std::size_t>(e[0])], used[static_cast<std::size_t>(e[1])]};
    m.edges = std::move(edges);
    return m;
}

EdgeMesh readEMesh(const std::string& file) {
    if (!io::fileExists(file)) throw std::runtime_error("Cannot read file \"" + file + "\"");
    const io::TokenList toks = io::tokenize(io::readFileContents(file), file);
    std::size_t i = 0;
    if (i < toks.size() && toks[i].isWord("FoamFile")) {
        int depth = 0;
        for (++i; i < toks.size(); ++i) {
            if (toks[i].isWord("binary")) io::refuse(kTool, file + ": binary edgeMesh files are not supported yet");
            if (toks[i].isPunct('{')) ++depth;
            if (toks[i].isPunct('}') && --depth == 0) {
                ++i;
                break;
            }
        }
    }
    auto bad = [&]() -> void { throw std::runtime_error("cannot read " + file); };
    auto readTuples = [&](std::size_t n, auto&& take) {
        if (i < toks.size() && toks[i].isNumber()) ++i;
        if (i >= toks.size() || !toks[i].isPunct('(')) bad();
        for (++i; i < toks.size() && !toks[i].isPunct(')');) {
            if (!toks[i].isPunct('(') || i + n + 1 >= toks.size() || !toks[i + n + 1].isPunct(')')) bad();
            for (std::size_t k = 1; k <= n; ++k)
                if (!toks[i + k].isNumber()) bad();
            take(i + 1);
            i += n + 2;
        }
        if (i >= toks.size()) bad();
        ++i;
    };
    EdgeMesh m;
    readTuples(
        3, [&](std::size_t j) { m.points.push_back({toks[j].number(), toks[j + 1].number(), toks[j + 2].number()}); });
    readTuples(2, [&](std::size_t j) {
        m.edges.push_back({static_cast<long>(toks[j].number()), static_cast<long>(toks[j + 1].number())});
    });
    for (const E2& e : m.edges)
        for (long v : e)
            if (v < 0 || v >= static_cast<long>(m.points.size()))
                io::refuse(kTool, file + ": edge vertex " + std::to_string(v) + " out of range");
    return m;
}

std::string vec(const P3& p) {
    std::ostringstream os;
    os.precision(6);
    os << '(' << p[0] << ' ' << p[1] << ' ' << p[2] << ')';
    return os.str();
}

void writeStats(const EdgeMesh& m) {
    P3 lo{1e150, 1e150, 1e150}, hi{-1e150, -1e150, -1e150};
    for (const P3& p : m.points)
        for (int k = 0; k < 3; ++k) {
            lo[k] = std::min(lo[k], p[k]);
            hi[k] = std::max(hi[k], p[k]);
        }
    std::cout << "points      : " << m.points.size() << "\nedges       : " << m.edges.size()
              << "\nboundingBox : " << vec(lo) << ' ' << vec(hi) << "\n";
}

// A List of contiguous items as OFstream writes it: on one line when
// it has at most 10 entries, else "\nN\n(\n...\n)\n".
template <class Item>
void writeList(std::ostream& os, const std::vector<Item>& v, const std::function<std::string(const Item&)>& f) {
    if (v.size() <= 10) {
        os << v.size() << '(';
        for (std::size_t i = 0; i < v.size(); ++i) os << (i ? " " : "") << f(v[i]);
        os << ')';
    } else {
        os << '\n' << v.size() << "\n(\n";
        for (const Item& x : v) os << f(x) << '\n';
        os << ")\n";
    }
}

void writeEMesh(const std::string& path, const EdgeMesh& m) {
    std::ostringstream os;
    const std::string loc = fs::path(path).parent_path().string();
    os << "/*--------------------------------*- C++ -*----------------------------------*\\\n"
          "  VelaCFD (OpenFOAM-compatible case file)\n"
          "\\*---------------------------------------------------------------------------*/\n"
          "FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       featureEdgeMesh;\n"
          "    note        \"written "
       << dateTime() << "\";\n    location    \"" << loc << "\";\n    object      "
       << fs::path(path).filename().string()
       << ";\n}\n// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //\n\n\n// points:\n";
    writeList<P3>(os, m.points, vec);
    os << "\n\n// edges:\n";
    writeList<E2>(os, m.edges,
                  [](const E2& e) { return "(" + std::to_string(e[0]) + " " + std::to_string(e[1]) + ")"; });
    os << "\n// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //\n";
    std::ofstream out(path, std::ios::binary);
    if (!out) throw std::runtime_error("Cannot open file for writing " + path);
    out << os.str();
}

void writeObjEdges(const std::string& path, const EdgeMesh& m) {
    std::ostringstream os;
    os.precision(6);
    os << "# Wavefront OBJ file written " << dateTime() << "\no " << msurf::stemOf(path)
       << "\n\n# points : " << m.points.size() << "\n# lines  : " << m.edges.size() << "\n\n# <points count=\""
       << m.points.size() << "\">\n";
    for (const P3& p : m.points) os << "v " << p[0] << ' ' << p[1] << ' ' << p[2] << '\n';
    os << "# </points>\n\n# <edges count=\"" << m.edges.size() << "\">\n";
    for (const E2& e : m.edges) os << "l " << e[0] + 1 << ' ' << e[1] + 1 << '\n';
    os << "# </edges>\n";
    std::ofstream out(path, std::ios::binary);
    if (!out) throw std::runtime_error("Cannot open file for writing " + path);
    out << os.str();
}

void writeVtkEdges(const std::string& path, const EdgeMesh& m) {
    std::ostringstream os;
    os.precision(6);
    os << "# vtk DataFile Version 2.0\nfeatureEdgeMesh written " << dateTime() << "\nASCII\n\nDATASET POLYDATA\nPOINTS "
       << m.points.size() << " double\n";
    for (const P3& p : m.points)
        os << static_cast<float>(p[0]) << ' ' << static_cast<float>(p[1]) << ' ' << static_cast<float>(p[2]) << '\n';
    os << "LINES " << m.edges.size() << ' ' << 3 * m.edges.size() << '\n';
    for (const E2& e : m.edges) os << "2 " << e[0] << ' ' << e[1] << '\n';
    std::ofstream out(path, std::ios::binary);
    if (!out) throw std::runtime_error("Cannot open file for writing " + path);
    out << os.str();
}

std::string plainExt(const std::string& name) {
    const std::string f = fs::path(name).filename().string();
    const auto dot = f.rfind('.');
    return dot == std::string::npos ? "" : f.substr(dot + 1);
}

}  // namespace

int runSurfaceFeatureConvert(const std::vector<std::string>& argv) {
    try {
        std::vector<std::string> files;
        std::string scale;
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& a = argv[i];
            const bool more = i + 1 < argv.size();
            if (a == "-help" || a == "-h" || a == "--help") {
                std::cout << "Usage: vela surfaceFeatureConvert [-scale <factor>] <input> <output>\n"
                             "Convert between edgeMesh formats (.eMesh, .obj; also .vtk out), as OpenFOAM's\n"
                             "surfaceFeatureConvert does.\n";
                return 0;
            }
            if (a == "-scale" && more) {
                scale = argv[++i];
            } else if (a == "-case" && more) {
                ++i;
            } else if (a.size() > 1 && a[0] == '-') {
                io::refuse(kTool, a + " is not supported yet");
            } else {
                files.push_back(a);
            }
        }
        if (files.size() != 2) throw std::runtime_error("expected <input> <output> (vela surfaceFeatureConvert -help)");
        const std::string in = files[0], out = files[1];
        if (in == out) throw std::runtime_error("Output file \"" + out + "\" would overwrite input file.");
        const std::string inExt = plainExt(in), outExt = plainExt(out);
        if (inExt != "eMesh" && inExt != "obj")
            io::refuse(kTool, "reading edge format ." + inExt + " is not supported yet (only .eMesh and .obj)");
        if (outExt != "eMesh" && outExt != "obj" && outExt != "vtk")
            io::refuse(kTool, "writing edge format ." + outExt + " is not supported yet (only .eMesh, .obj, .vtk)");
        EdgeMesh m = inExt == "obj" ? readObjEdges(in) : readEMesh(in);
        std::cout.precision(6);
        std::cout << "\nRead edgeMesh \"" << in << "\"\n";
        writeStats(m);
        std::cout << "\n\nwriting \"" << out << "\"";
        double f = 0;
        if (!scale.empty()) {
            const io::TokenList t = io::tokenize(scale, "-scale");
            if (t.size() != 1 || !t[0].isNumber()) throw std::runtime_error("-scale: cannot read '" + scale + "'");
            f = t[0].number();
        }
        if (f > 0) {
            std::cout << " with scaling " << f << "\n";
            if (f != 1)
                for (P3& p : m.points)
                    for (double& x : p) x *= f;
        } else {
            std::cout << " without scaling\n";
        }
        if (outExt == "eMesh")
            writeEMesh(out, m);
        else if (outExt == "obj")
            writeObjEdges(out, m);
        else
            writeVtkEdges(out, m);
        writeStats(m);
        std::cout << "\nEnd\n\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela surfaceFeatureConvert):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
}

}  // namespace vela::utilities
