// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// cfMesh's FMS surface format; see fms_io.hpp.
#include "fms_io.hpp"

#include <cctype>
#include <cstdlib>
#include <sstream>
#include <stdexcept>

#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"

namespace vela::utilities {

namespace {

// Tokens of an FMS file: numbers and words, and the punctuation ( ) { }.
struct Lexer {
    const std::string& s;
    std::size_t i = 0;
    std::string file;
    explicit Lexer(const std::string& text, std::string f) : s(text), file(std::move(f)) {}
    void skip() {
        for (;;) {
            while (i < s.size() && std::isspace(static_cast<unsigned char>(s[i]))) ++i;
            if (s.compare(i, 2, "//") == 0) {
                while (i < s.size() && s[i] != '\n') ++i;
            } else if (s.compare(i, 2, "/*") == 0) {
                const std::size_t e = s.find("*/", i + 2);
                i = e == std::string::npos ? s.size() : e + 2;
            } else {
                return;
            }
        }
    }
    bool atEnd() {
        skip();
        return i >= s.size();
    }
    std::string next() {
        skip();
        if (i >= s.size()) throw std::runtime_error(file + ": unexpected end of file");
        const char c = s[i];
        if (c == '(' || c == ')' || c == '{' || c == '}') {
            ++i;
            return std::string(1, c);
        }
        const std::size_t b = i;
        while (i < s.size() && !std::isspace(static_cast<unsigned char>(s[i])) && s[i] != '(' && s[i] != ')' &&
               s[i] != '{' && s[i] != '}')
            ++i;
        return s.substr(b, i - b);
    }
    void expect(const std::string& t) {
        const std::string got = next();
        if (got != t) throw std::runtime_error(file + ": expected '" + t + "', found '" + got + "'");
    }
    long size() {
        const std::string t = next();
        char* end = nullptr;
        const long n = std::strtol(t.c_str(), &end, 10);
        if (end == t.c_str() || *end != '\0' || n < 0)
            throw std::runtime_error(file + ": expected a list size, found '" + t + "'");
        return n;
    }
    double number() {
        const std::string t = next();
        char* end = nullptr;
        const double v = std::strtod(t.c_str(), &end);
        if (end == t.c_str() || *end != '\0') throw std::runtime_error(file + ": expected a number, found '" + t + "'");
        return v;
    }
    // "N(" or "N{": returns true for a uniform list ({}).
    bool open() {
        const std::string t = next();
        if (t == "{") return true;
        if (t != "(") throw std::runtime_error(file + ": expected '(', found '" + t + "'");
        return false;
    }
};

template <class Read>
void readList(Lexer& lx, Read readOne) {
    const long n = lx.size();
    if (lx.open()) {
        // Uniform list: one value, n times.
        readOne(n, true);
        lx.expect("}");
        return;
    }
    readOne(n, false);
    lx.expect(")");
}

}  // namespace

FmsSurface readFms(const std::string& path, const char* tool) {
    if (!io::fileExists(path)) throw std::runtime_error("Cannot read " + path);
    const std::string text = io::readFileContents(path);
    Lexer lx(text, path);
    FmsSurface out;
    TriSurfaceData& s = out.surface;
    readList(lx, [&](long n, bool uniform) {
        if (uniform) throw std::runtime_error(path + ": uniform patch list");
        for (long k = 0; k < n; ++k) {
            s.regionNames.push_back(lx.next());
            out.patchTypes.push_back(lx.next());
        }
    });
    auto point = [&]() {
        lx.expect("(");
        std::array<double, 3> p{lx.number(), lx.number(), lx.number()};
        lx.expect(")");
        return p;
    };
    readList(lx, [&](long n, bool uniform) {
        if (uniform) {
            s.points.assign(static_cast<std::size_t>(n), point());
            return;
        }
        for (long k = 0; k < n; ++k) s.points.push_back(point());
    });
    auto tri = [&]() {
        lx.expect("(");
        lx.expect("(");
        std::array<int, 3> f{static_cast<int>(lx.size()), static_cast<int>(lx.size()), static_cast<int>(lx.size())};
        lx.expect(")");
        const int r = static_cast<int>(lx.size());
        lx.expect(")");
        return std::make_pair(f, r);
    };
    readList(lx, [&](long n, bool uniform) {
        for (long k = 0; k < (uniform ? 1 : n); ++k) {
            const auto [f, r] = tri();
            for (long q = 0; q < (uniform ? n : 1); ++q) {
                s.faces.push_back(f);
                s.region.push_back(r);
            }
        }
    });
    for (std::size_t f = 0; f < s.faces.size(); ++f) {
        for (int q : s.faces[f])
            if (q < 0 || static_cast<std::size_t>(q) >= s.points.size())
                throw std::runtime_error(path + ": triangle " + std::to_string(f) + " uses a point out of range");
        if (s.region[f] < 0 || static_cast<std::size_t>(s.region[f]) >= s.regionNames.size())
            throw std::runtime_error(path + ": triangle " + std::to_string(f) + " is in a patch out of range");
    }
    if (lx.atEnd()) return out;
    readList(lx, [&](long n, bool uniform) {
        for (long k = 0; k < (uniform ? 1 : n); ++k) {
            lx.expect("(");
            const std::array<int, 2> e{static_cast<int>(lx.size()), static_cast<int>(lx.size())};
            lx.expect(")");
            for (long q = 0; q < (uniform ? n : 1); ++q) out.featureEdges.push_back(e);
        }
    });
    for (int k = 0; k < 3 && !lx.atEnd(); ++k) {
        const long n = lx.size();
        if (n != 0) io::refuse(tool, path + ": point, face and edge subsets in FMS files");
        lx.open();
        lx.expect(")");
    }
    return out;
}

namespace {

// OpenFOAM's list output: up to 10 entries of a contiguous type on one line
// ("N(a b)"), otherwise "\nN\n(\na\nb\n)\n"; an empty list is "0()".
template <class Item>
void writeList(std::ostream& os, std::size_t n, bool contiguous, Item item) {
    if (n <= 1 || (contiguous && n <= 10)) {
        os << n << '(';
        for (std::size_t k = 0; k < n; ++k) {
            if (k) os << ' ';
            item(k);
        }
        os << ')';
        return;
    }
    os << '\n' << n << "\n(\n";
    for (std::size_t k = 0; k < n; ++k) {
        item(k);
        os << '\n';
    }
    os << ")\n";
}

}  // namespace

std::string fmsText(const FmsSurface& s) {
    std::ostringstream os;
    os.precision(6);
    const TriSurfaceData& t = s.surface;
    writeList(os, t.regionNames.size(), false, [&](std::size_t k) {
        os << '\n' << t.regionNames[k] << ' ' << s.patchTypes[k];
    });
    os << '\n';
    writeList(os, t.points.size(), true, [&](std::size_t k) {
        os << '(' << t.points[k][0] << ' ' << t.points[k][1] << ' ' << t.points[k][2] << ')';
    });
    os << '\n';
    writeList(os, t.faces.size(), true, [&](std::size_t k) {
        os << "((" << t.faces[k][0] << ' ' << t.faces[k][1] << ' ' << t.faces[k][2] << ") "
           << (k < t.region.size() ? t.region[k] : 0) << ')';
    });
    os << '\n';
    writeList(os, s.featureEdges.size(), true,
              [&](std::size_t k) { os << '(' << s.featureEdges[k][0] << ' ' << s.featureEdges[k][1] << ')'; });
    os << "\n0()\n0()\n0()";
    return os.str();
}

TriSurfaceData readSurfaceV2412(const std::string& path, const char* tool) {
    TriSurfaceData s = readTriSurface(path, tool);
    if (surfaceExt(path) == "obj") return s;
    // triSurface (v2412) numbers the merged STL points by first appearance;
    // readTriSurface numbers them by distance from the origin, as v1912.
    std::vector<int> renum(s.points.size(), -1);
    std::vector<std::array<double, 3>> pts;
    for (auto& f : s.faces)
        for (int& q : f) {
            int& r = renum[static_cast<std::size_t>(q)];
            if (r < 0) {
                r = static_cast<int>(pts.size());
                pts.push_back(s.points[static_cast<std::size_t>(q)]);
            }
            q = r;
        }
    s.points.swap(pts);
    return s;
}

}  // namespace vela::utilities
