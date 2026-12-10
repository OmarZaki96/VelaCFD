// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Fluent mesh reader (see fluent_reader.hpp).
#include "fluent_reader.hpp"

#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>

#include "vela/io/notices.hpp"

namespace vela::utilities::fluent {

namespace {

struct Scanner {
    std::string tool;
    ReadOptions opt;
    std::string s;
    std::size_t pos = 0;
    long line() const { return 1 + static_cast<long>(std::count(s.begin(), s.begin() + static_cast<long>(pos), '\n')); }
    [[noreturn]] void error(const std::string& msg) const {
        throw std::runtime_error(tool + ": " + msg + " (line " + std::to_string(line()) + ")");
    }
    void skipSpace() {
        while (pos < s.size() && std::isspace(static_cast<unsigned char>(s[pos]))) ++pos;
    }
    bool atEnd() {
        skipSpace();
        return pos >= s.size();
    }
    void expect(char c) {
        skipSpace();
        if (pos >= s.size() || s[pos] != c) error(std::string("expected '") + c + "'");
        ++pos;
    }
    bool peek(char c) {
        skipSpace();
        return pos < s.size() && s[pos] == c;
    }
    std::string token() {
        skipSpace();
        const std::size_t b = pos;
        while (pos < s.size() && !std::isspace(static_cast<unsigned char>(s[pos])) && s[pos] != '(' && s[pos] != ')')
            ++pos;
        if (b == pos) error("expected a value");
        return s.substr(b, pos - b);
    }
    // Skips to the bracket closing the one already opened.
    void skipToClose() {
        int depth = 1;
        while (pos < s.size() && depth > 0) {
            if (s[pos] == '(') ++depth;
            if (s[pos] == ')') --depth;
            ++pos;
        }
        if (depth > 0) error("unbalanced brackets");
    }
    // Tokens of "( ... )" (already positioned at the '('), flat.
    std::vector<std::string> list() {
        expect('(');
        std::vector<std::string> t;
        while (!peek(')')) {
            if (pos >= s.size()) error("unexpected end of file");
            t.push_back(token());
        }
        ++pos;
        return t;
    }
    // The lines of a data block "( ... )", already positioned at the '('.
    std::vector<std::string> blockLines() {
        expect('(');
        const std::size_t b = pos;
        const std::size_t e = s.find(')', b);
        if (e == std::string::npos) error("unterminated data block");
        pos = e + 1;
        std::vector<std::string> lines;
        std::istringstream is(s.substr(b, e - b));
        std::string l;
        while (std::getline(is, l))
            if (l.find_first_not_of(" \t\r\f") != std::string::npos) lines.push_back(l);
        return lines;
    }
};

label hex(const std::string& t, const Scanner& sc) {
    char* end = nullptr;
    const long v = std::strtol(t.c_str(), &end, 16);
    if (t.empty() || *end) sc.error("bad hexadecimal number '" + t + "'");
    return static_cast<label>(v);
}

label dec(const std::string& t, const Scanner& sc) {
    char* end = nullptr;
    const long v = std::strtol(t.c_str(), &end, 10);
    if (t.empty() || *end) sc.error("bad number '" + t + "'");
    return static_cast<label>(v);
}

std::vector<std::string> words(const std::string& l) {
    std::istringstream is(l);
    std::vector<std::string> w;
    std::string t;
    while (is >> t) w.push_back(t);
    return w;
}

bool isDeclaration(const std::vector<std::string>& h) { return h.size() >= 3 && h[0] == "0" && h[1] == "1"; }

void readPoints(Scanner& sc, Fluent& m) {
    const auto h = sc.list();
    if (isDeclaration(h)) {
        m.points.resize(static_cast<std::size_t>(hex(h[2], sc)));
        std::cout << "Number of points: " << m.points.size() << "\n";
        sc.expect(')');
        return;
    }
    if (h.size() < 4) sc.error("bad point group header");
    const label start = hex(h[1], sc), end = hex(h[2], sc);
    const label nd = h.size() > 4 ? dec(h[4], sc) : 3;
    if (!sc.peek('(')) {
        sc.expect(')');
        return;
    }
    std::cout << "Reading points\n";
    label i = start - 1;
    for (const std::string& l : sc.blockLines()) {
        const auto w = words(l);
        if (static_cast<label>(w.size()) < (nd == 2 ? 2 : 3)) sc.error("short point line '" + l + "'");
        if (i < 0 || i >= static_cast<label>(m.points.size())) sc.error("point index beyond the declared count");
        Vec3 p{std::strtod(w[0].c_str(), nullptr), std::strtod(w[1].c_str(), nullptr), 0.0};
        if (nd != 2) p.z = std::strtod(w[2].c_str(), nullptr);
        m.points[static_cast<std::size_t>(i++)] = p;
    }
    if (i != end) std::cout << "problem with reading points: last point read " << i << "\n";
    sc.expect(')');
}

void readFaces(Scanner& sc, Fluent& m) {
    const auto h = sc.list();
    if (isDeclaration(h)) {
        const auto n = static_cast<std::size_t>(hex(h[2], sc));
        m.faces.resize(n);
        m.owner.assign(n, -1);
        m.neighbour.assign(n, -1);
        std::cout << "number of faces: " << n << "\n";
        sc.expect(')');
        return;
    }
    if (h.size() < 5) sc.error("bad face group header");
    Group g{hex(h[0], sc), hex(h[1], sc), hex(h[2], sc)};
    const label elemType = hex(h[4], sc);
    if (!sc.opt.polygons && elemType != 0 && elemType != 2 && elemType != 3 && elemType != 4)
        io::refuse(sc.tool, "face element type " + std::to_string(elemType) +
                                " (polygonal faces; v1912 reads only lines, triangles and quads)");
    m.faceGroups.push_back(g);
    label i = g.start - 1;
    std::cout << (elemType == 0 || (sc.opt.polygons && elemType > 4) ? "Reading mixed faces\n"
                                                                     : "Reading uniform faces\n");
    for (const std::string& l : sc.blockLines()) {
        const auto w = words(l);
        std::size_t k = 0;
        label n = elemType;
        if (elemType == 0 || (sc.opt.polygons && elemType > 4)) {
            n = hex(w.at(k++), sc);
            if (n < 2 || (!sc.opt.polygons && n > 4))
                io::refuse(sc.tool,
                           "a face with " + std::to_string(n) + " points (v1912 converts lines, triangles and quads)");
        }
        if (w.size() != k + static_cast<std::size_t>(n) + 2) sc.error("bad face line '" + l + "'");
        if (i < 0 || i >= static_cast<label>(m.faces.size())) sc.error("face index beyond the declared count");
        Face f(static_cast<std::size_t>(n));
        for (auto& v : f) {
            v = hex(w[k++], sc) - 1;
            if (v < 0 || v >= static_cast<label>(m.points.size())) sc.error("face point out of range");
        }
        const auto fi = static_cast<std::size_t>(i++);
        m.faces[fi] = std::move(f);
        m.neighbour[fi] = hex(w[k++], sc) - 1;
        m.owner[fi] = hex(w[k++], sc) - 1;
    }
    if (i != g.end) std::cout << "problem with reading fluentFaces: last fluentFaces read " << i << "\n";
    sc.expect(')');
}

void readCells(Scanner& sc, Fluent& m) {
    const auto h = sc.list();
    if (isDeclaration(h)) {
        m.cellType.assign(static_cast<std::size_t>(hex(h[2], sc)), 0);
        std::cout << "Number of cells: " << m.cellType.size() << "\n";
        sc.expect(')');
        return;
    }
    if (h.size() < 4) sc.error("bad cell group header");
    Group g{hex(h[0], sc), hex(h[1], sc), hex(h[2], sc)};
    // TGrid writes no element type: triangles in 2-D, tetrahedra in 3-D.
    const label elemType = h.size() > 4 ? hex(h[4], sc) : (m.dim == 2 ? 1 : 2);
    m.cellGroups.push_back(g);
    if (g.start < 1 || g.end > static_cast<label>(m.cellType.size())) sc.error("cell group beyond the declared count");
    if (elemType != 0)
        for (label c = g.start - 1; c < g.end; ++c) m.cellType[static_cast<std::size_t>(c)] = elemType;
    if (!sc.peek('(')) {
        sc.expect(')');
        return;
    }
    std::cout << "Reading mixed cells\n";
    label c = g.start - 1;
    for (const std::string& l : sc.blockLines())
        for (const std::string& t : words(l)) {
            if (c < 0 || c >= static_cast<label>(m.cellType.size())) sc.error("cell index beyond the declared count");
            m.cellType[static_cast<std::size_t>(c++)] = dec(t, sc);
        }
    // foamMeshToFluent writes an empty "()" after the cell types.
    while (sc.peek('(')) {
        ++sc.pos;
        sc.skipToClose();
    }
    sc.expect(')');
}

void readZone(Scanner& sc, Fluent& m) {
    const auto h = sc.list();
    if (h.size() < 3) sc.error("bad zone header");
    const label id = sc.opt.hexZoneIds ? hex(h[0], sc) : dec(h[0], sc);  // decimal, unlike the zone ids elsewhere
    m.zones[id] = {h[1], h[2]};
    std::cout << "Read zone:" << id << " name:" << h[2] << " patchTypeID:" << h[1] << "\n";
    while (sc.peek('(')) {
        ++sc.pos;
        sc.skipToClose();
    }
    sc.expect(')');
}

}  // namespace

Fluent readFluent(const std::string& file, const ReadOptions& opt) {
    std::ifstream in(file, std::ios::binary);
    if (!in) throw std::runtime_error(opt.tool + ": file " + file + " not found");
    Scanner sc;
    sc.tool = opt.tool;
    sc.opt = opt;
    sc.s.assign(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
    Fluent m;
    while (!sc.atEnd()) {
        if (sc.s[sc.pos] != '(') {
            ++sc.pos;  // v1912 ignores stray characters at the top level
            continue;
        }
        ++sc.pos;
        sc.skipSpace();
        const std::size_t b = sc.pos;
        while (sc.pos < sc.s.size() && std::isdigit(static_cast<unsigned char>(sc.s[sc.pos]))) ++sc.pos;
        const std::string idx = sc.s.substr(b, sc.pos - b);
        if (idx.empty()) {
            sc.skipToClose();
            continue;
        }
        if (idx.size() == 4 && (idx[0] == '2' || idx[0] == '3') && idx[1] == '0')
            io::refuse(sc.tool, "binary section (" + idx + " (v1912 reads ASCII Fluent meshes only)");
        if (idx == "2") {
            m.dim = dec(sc.token(), sc);
            std::cout << "Dimension of grid: " << m.dim << "\n";
            sc.expect(')');
        } else if (idx == "10") {
            readPoints(sc, m);
        } else if (idx == "13") {
            readFaces(sc, m);
        } else if (idx == "12") {
            readCells(sc, m);
        } else if (idx == "59" && sc.opt.refuseFaceTree) {
            io::refuse(sc.tool, "hanging nodes (face tree section 59; v1912 zips the cells up afterwards)");
        } else if (idx == "39" || idx == "45") {
            readZone(sc, m);
        } else {
            sc.skipToClose();  // comments, headers and unknown sections
        }
    }
    std::cout << "\n\nFINISHED LEXING\n\n\n";
    return m;
}

}  // namespace vela::utilities::fluent
