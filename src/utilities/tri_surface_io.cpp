// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Reading triangulated surfaces (OBJ, STL) as OpenFOAM v1912's triSurface
// does; see tri_surface_io.hpp.
#include "tri_surface_io.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <map>
#include <sstream>

#include "vela/io/notices.hpp"

namespace vela::utilities {

namespace {

struct D3 {
    double x = 0, y = 0, z = 0;
};
D3 operator-(D3 a, D3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }

std::vector<std::string> splitWs(const std::string& line) {
    std::vector<std::string> t;
    std::istringstream is(line);
    std::string w;
    while (is >> w) t.push_back(w);
    return t;
}

std::string lower(std::string s) {
    for (char& c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return s;
}

// Merges STL vertex occurrences (3 per triangle) into points.
TriSurfaceData mergeStl(const std::vector<std::array<D3, 3>>& tris, std::vector<int> region,
                        std::vector<std::string> names) {
    const std::size_t n = tris.size() * 3;
    std::vector<D3> all(n);
    for (std::size_t f = 0; f < tris.size(); ++f)
        for (std::size_t m = 0; m < 3; ++m) all[3 * f + m] = tris[f][m];
    std::vector<double> key(n);
    for (std::size_t i = 0; i < n; ++i) key[i] = all[i].x * all[i].x + all[i].y * all[i].y + all[i].z * all[i].z;
    std::vector<std::size_t> order(n);
    for (std::size_t i = 0; i < n; ++i) order[i] = i;
    std::sort(order.begin(), order.end(),
              [&](std::size_t a, std::size_t b) { return key[a] < key[b] || (key[a] == key[b] && a < b); });
    constexpr double tol = 1e-13;
    const double tsq = tol * tol;
    std::vector<std::size_t> rep(n);
    for (std::size_t s = 0; s < n; ++s) {
        const std::size_t i = order[s];
        std::size_t eq = n;
        for (std::size_t j = s; j-- > 0;) {
            const std::size_t pj = order[j];
            if (!(std::abs(key[pj] - key[i]) <= tsq)) break;
            const D3 d = all[i] - all[pj];
            if (d.x * d.x + d.y * d.y + d.z * d.z <= tsq) {
                eq = pj;
                break;
            }
        }
        rep[i] = eq == n ? i : rep[eq];
    }
    TriSurfaceData out;
    std::vector<int> lab(n, -1);
    for (std::size_t i = 0; i < n; ++i) {
        const std::size_t r = rep[i];
        if (lab[r] < 0) {
            lab[r] = static_cast<int>(out.points.size());
            out.points.push_back({all[i].x, all[i].y, all[i].z});
        }
        out.points[static_cast<std::size_t>(lab[r])] = {all[i].x, all[i].y, all[i].z};
    }
    for (std::size_t f = 0; f < tris.size(); ++f)
        out.faces.push_back({lab[rep[3 * f]], lab[rep[3 * f + 1]], lab[rep[3 * f + 2]]});
    out.region = std::move(region);
    out.regionNames = std::move(names);
    return out;
}

}  // namespace

TriSurfaceData readObjSurface(const std::string& text, const std::string& file, const char* kTool) {
    TriSurfaceData s;
    std::map<std::string, int> names;
    int cur = -1;
    bool facesBeforeGroup = false;
    std::istringstream is(text);
    std::string line;
    while (std::getline(is, line)) {
        const std::vector<std::string> t = splitWs(line);
        if (t.empty() || t[0][0] == '#') continue;
        if (t[0] == "v") {
            if (t.size() < 4) io::refuse(kTool, file + ": vertex line with fewer than 3 coordinates");
            double c[3];
            for (int k = 0; k < 3; ++k) {
                const char* b = t[static_cast<std::size_t>(k) + 1].c_str();
                char* end = nullptr;
                const long double v = std::strtold(b, &end);
                if (end == b || *end != '\0') io::refuse(kTool, file + ": cannot read vertex coordinate " + b);
                c[k] = static_cast<double>(v);
            }
            s.points.push_back({c[0], c[1], c[2]});
        } else if (t[0] == "g") {
            const std::string nm = t.size() > 1 ? t[1] : "";
            if (facesBeforeGroup) io::refuse(kTool, file + ": faces before the first group");
            auto it = names.find(nm);
            if (it == names.end()) {
                it = names.emplace(nm, static_cast<int>(s.regionNames.size())).first;
                s.regionNames.push_back(nm);
            }
            cur = it->second;
        } else if (t[0] == "o") {
            continue;
        } else if (t[0] == "f") {
            std::vector<int> vs;
            for (std::size_t k = 1; k < t.size(); ++k) {
                const std::string idx = t[k].substr(0, t[k].find('/'));
                char* end = nullptr;
                const long v = std::strtol(idx.c_str(), &end, 10);
                if (idx.empty() || *end != '\0' || v == 0)
                    io::refuse(kTool, file + ": cannot read face vertex " + t[k]);
                const long n = static_cast<long>(s.points.size());
                const long i = v > 0 ? v - 1 : n + v;
                if (i < 0 || i >= n) io::refuse(kTool, file + ": face vertex " + t[k] + " out of range");
                vs.push_back(static_cast<int>(i));
            }
            if (vs.size() != 3)
                io::refuse(kTool, file + ": a face with " + std::to_string(vs.size()) +
                                      " vertices (only triangles are supported)");
            if (cur < 0) {
                facesBeforeGroup = true;
                if (s.regionNames.empty()) s.regionNames.push_back("");
                cur = 0;
            }
            s.faces.push_back({vs[0], vs[1], vs[2]});
            s.region.push_back(cur);
        } else {
            io::refuse(kTool, file + ": OBJ record '" + t[0] + "' is not supported");
        }
    }
    // Faces stably sorted by region.
    std::vector<std::size_t> order(s.faces.size());
    for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
    std::stable_sort(order.begin(), order.end(),
                     [&](std::size_t a, std::size_t b) { return s.region[a] < s.region[b]; });
    std::vector<std::array<int, 3>> f;
    std::vector<int> r;
    for (std::size_t i : order) {
        f.push_back(s.faces[i]);
        r.push_back(s.region[i]);
    }
    s.faces = std::move(f);
    s.region = std::move(r);
    return s;
}

StlTriangles readStlTriangles(const std::string& raw, const std::string& file, const char* kTool, bool attributeZones) {
    StlTriangles out;
    std::vector<int>& region = out.region;
    std::vector<std::string>& names = out.names;
    const bool ascii = raw.size() >= 5 && lower(raw.substr(0, 5)) == "solid" &&
                       raw.substr(0, std::min<std::size_t>(raw.size(), 1000)).find("facet") != std::string::npos;
    out.ascii = ascii;
    if (ascii) {
        std::map<std::string, int> idx;
        int cur = -1;
        std::vector<std::array<float, 3>> vs;
        std::istringstream is(raw);
        std::string line;
        while (std::getline(is, line)) {
            const std::vector<std::string> t = splitWs(line);
            if (t.empty()) continue;
            const std::string k = lower(t[0]);
            if (k == "solid") {
                const std::string nm = t.size() > 1 ? t[1] : "";
                auto it = idx.find(nm);
                if (it == idx.end()) {
                    it = idx.emplace(nm, static_cast<int>(names.size())).first;
                    names.push_back(nm);
                }
                cur = it->second;
            } else if (k == "vertex") {
                if (t.size() < 4) io::refuse(kTool, file + ": vertex line with fewer than 3 coordinates");
                std::array<float, 3> c{};
                for (std::size_t m = 0; m < 3; ++m) {
                    const char* b = t[m + 1].c_str();
                    char* end = nullptr;
                    const double v = std::strtod(b, &end);
                    if (end == b || *end != '\0') io::refuse(kTool, file + ": cannot read vertex coordinate " + b);
                    c[m] = static_cast<float>(v);
                }
                vs.push_back(c);
            } else if (k == "endloop") {
                if (vs.size() != 3)
                    io::refuse(kTool, file + ": a facet with " + std::to_string(vs.size()) + " vertices");
                if (cur < 0) io::refuse(kTool, file + ": facet outside a solid");
                out.tris.push_back(
                    {vs[0][0], vs[0][1], vs[0][2], vs[1][0], vs[1][1], vs[1][2], vs[2][0], vs[2][1], vs[2][2]});
                region.push_back(cur);
                vs.clear();
            }
        }
    } else {
        if (raw.size() < 84) io::refuse(kTool, file + ": not an STL file");
        std::uint32_t n = 0;
        std::memcpy(&n, raw.data() + 80, 4);
        if (raw.size() < 84 + 50 * static_cast<std::size_t>(n)) io::refuse(kTool, file + ": truncated binary STL");
        std::map<std::uint16_t, int> zoneOf;
        if (!attributeZones) names.push_back("");
        for (std::uint32_t i = 0; i < n; ++i) {
            const char* p = raw.data() + 84 + 50 * static_cast<std::size_t>(i);
            float v[12];
            std::memcpy(v, p, 48);
            std::uint16_t attr = 0;
            std::memcpy(&attr, p + 48, 2);
            out.tris.push_back({v[3], v[4], v[5], v[6], v[7], v[8], v[9], v[10], v[11]});
            if (attributeZones) {
                auto it = zoneOf.find(attr);
                if (it == zoneOf.end()) {
                    it = zoneOf.emplace(attr, static_cast<int>(names.size())).first;
                    names.push_back("");
                }
                region.push_back(it->second);
            } else {
                if (attr != 0) io::refuse(kTool, file + ": binary STL with facet attributes");
                region.push_back(0);
            }
        }
    }
    return out;
}

TriSurfaceData readStlSurface(const std::string& raw, const std::string& file, const char* kTool) {
    StlTriangles st = readStlTriangles(raw, file, kTool);
    std::vector<std::array<D3, 3>> tris;
    for (const auto& t : st.tris) tris.push_back({D3{t[0], t[1], t[2]}, D3{t[3], t[4], t[5]}, D3{t[6], t[7], t[8]}});
    return mergeStl(tris, std::move(st.region), std::move(st.names));
}

}  // namespace vela::utilities
