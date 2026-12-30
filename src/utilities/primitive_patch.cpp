// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "primitive_patch.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <stdexcept>
#include <unordered_map>

#include "vela/io/lexer.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities {

namespace {

PPoint add(const PPoint& a, const PPoint& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
PPoint sub(const PPoint& a, const PPoint& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
PPoint scale(double s, const PPoint& a) { return {s * a[0], s * a[1], s * a[2]}; }
PPoint divide(const PPoint& a, double s) { return {a[0] / s, a[1] / s, a[2] / s}; }
PPoint cross(const PPoint& a, const PPoint& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
double mag(const PPoint& a) { return std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]); }

}  // namespace

PrimitivePatch::PrimitivePatch(const std::vector<std::vector<label>>& faces, bool withFaceFaces) {
    const std::size_t nF = faces.size();
    localFaces.resize(nF);
    {
        std::unordered_map<label, label> toLocal;
        for (std::size_t f = 0; f < nF; ++f) {
            localFaces[f].reserve(faces[f].size());
            for (label v : faces[f]) {
                auto [it, isNew] = toLocal.emplace(v, static_cast<label>(meshPoints.size()));
                if (isNew) meshPoints.push_back(v);
                localFaces[f].push_back(it->second);
            }
        }
    }
    meshPoints.shrink_to_fit();
    const std::size_t nP = meshPoints.size();
    std::size_t nFaceEdges = 0;
    for (const auto& F : localFaces) nFaceEdges += F.size();
    // (each internal edge is shared by two faces)
    edges.reserve(nFaceEdges / 2 + 1);
    edgeFaces.reserve(nFaceEdges / 2 + 1);
    std::vector<std::vector<label>> pointFaces(nP);
    {
        std::vector<label> n(nP, 0);
        for (const auto& F : localFaces)
            for (label v : F) ++n[static_cast<std::size_t>(v)];
        for (std::size_t p = 0; p < nP; ++p) pointFaces[p].reserve(static_cast<std::size_t>(n[p]));
    }
    for (std::size_t f = 0; f < nF; ++f)
        for (label v : localFaces[f]) pointFaces[static_cast<std::size_t>(v)].push_back(static_cast<label>(f));
    auto faceEdge = [&](std::size_t f, std::size_t i) {
        const auto& F = localFaces[f];
        return std::array<label, 2>{F[i], F[(i + 1) % F.size()]};
    };
    auto same = [](const std::array<label, 2>& a, const std::array<label, 2>& b) {
        return (a[0] == b[0] && a[1] == b[1]) || (a[0] == b[1] && a[1] == b[0]);
    };
    faceEdges.resize(nF);
    if (withFaceFaces) faceFaces.resize(nF);
    for (std::size_t f = 0; f < nF; ++f) faceEdges[f].assign(localFaces[f].size(), -1);
    for (std::size_t f = 0; f < nF; ++f) {
        const std::size_t ne = localFaces[f].size();
        std::vector<std::vector<label>> nei(ne), neiEdge(ne);
        std::size_t nNeighbours = 0;
        for (std::size_t i = 0; i < ne; ++i) {
            if (faceEdges[f][i] >= 0) continue;
            const auto e = faceEdge(f, i);
            bool found = false;
            for (label g : pointFaces[static_cast<std::size_t>(e[0])]) {
                if (g <= static_cast<label>(f)) continue;
                const std::size_t ug = static_cast<std::size_t>(g);
                for (std::size_t j = 0; j < localFaces[ug].size(); ++j)
                    if (same(faceEdge(ug, j), e)) {
                        found = true;
                        nei[i].push_back(g);
                        neiEdge[i].push_back(static_cast<label>(j));
                        if (withFaceFaces) {
                            faceFaces[f].push_back(g);
                            faceFaces[ug].push_back(static_cast<label>(f));
                        }
                    }
            }
            if (found) ++nNeighbours;
        }
        for (std::size_t n = 0; n < nNeighbours; ++n) {
            std::size_t best = ne;
            label minNei = static_cast<label>(nF);
            for (std::size_t i = 0; i < ne; ++i)
                if (!nei[i].empty() && nei[i][0] < minNei) {
                    best = i;
                    minNei = nei[i][0];
                }
            if (best == ne) break;
            const label e = static_cast<label>(edges.size());
            edges.push_back(faceEdge(f, best));
            faceEdges[f][best] = e;
            std::vector<label> ef;
            ef.reserve(nei[best].size() + 1);
            ef.push_back(static_cast<label>(f));
            for (std::size_t k = 0; k < nei[best].size(); ++k) {
                faceEdges[static_cast<std::size_t>(nei[best][k])][static_cast<std::size_t>(neiEdge[best][k])] = e;
                ef.push_back(nei[best][k]);
            }
            edgeFaces.push_back(std::move(ef));
            nei[best].clear();
            neiEdge[best].clear();
        }
    }
    nInternalEdges = static_cast<label>(edges.size());
    std::vector<std::vector<label>>().swap(pointFaces);
    for (std::size_t f = 0; f < nF; ++f)
        for (std::size_t i = 0; i < localFaces[f].size(); ++i)
            if (faceEdges[f][i] < 0) {
                faceEdges[f][i] = static_cast<label>(edges.size());
                edges.push_back(faceEdge(f, i));
                edgeFaces.push_back({static_cast<label>(f)});
            }
    pointEdges.resize(nP);
    {
        std::vector<label> n(nP, 0);
        for (const auto& E : edges)
            for (label v : E) ++n[static_cast<std::size_t>(v)];
        for (std::size_t p = 0; p < nP; ++p) pointEdges[p].reserve(static_cast<std::size_t>(n[p]));
    }
    for (std::size_t e = 0; e < edges.size(); ++e)
        for (label v : edges[e]) pointEdges[static_cast<std::size_t>(v)].push_back(static_cast<label>(e));
}

std::vector<std::vector<label>> PrimitivePatch::edgeLoops() const {
    std::vector<std::vector<label>> loops;
    const std::size_t nE = edges.size(), nI = static_cast<std::size_t>(nInternalEdges);
    if (nE == nI) return loops;
    std::vector<label> loopNumber(nE - nI, -1);
    while (true) {
        label cur = -1;
        for (std::size_t e = nI; e < nE; ++e)
            if (loopNumber[e - nI] == -1) {
                cur = static_cast<label>(e);
                break;
            }
        if (cur < 0) break;
        std::vector<label> loop;
        label v = edges[static_cast<std::size_t>(cur)][0];
        do {
            loop.push_back(v);
            loopNumber[static_cast<std::size_t>(cur) - nI] = static_cast<label>(loops.size());
            const auto& ed = edges[static_cast<std::size_t>(cur)];
            v = ed[0] == v ? ed[1] : ed[0];
            cur = -1;
            for (label e : pointEdges[static_cast<std::size_t>(v)])
                if (static_cast<std::size_t>(e) >= nI && loopNumber[static_cast<std::size_t>(e) - nI] == -1) {
                    cur = e;
                    break;
                }
        } while (cur != -1);
        loops.push_back(std::move(loop));
    }
    return loops;
}

PPoint faceAreaNormal(const std::vector<label>& f, const std::vector<PPoint>& p) {
    const std::size_t n = f.size();
    auto P = [&](std::size_t i) -> const PPoint& { return p[static_cast<std::size_t>(f[i])]; };
    if (n == 3) return scale(0.5, cross(sub(P(1), P(0)), sub(P(2), P(0))));
    PPoint c{0, 0, 0};
    for (std::size_t i = 0; i < n; ++i) c = add(c, P(i));
    c = divide(c, static_cast<double>(n));
    PPoint s{0, 0, 0};
    for (std::size_t i = 0; i < n; ++i) {
        const PPoint& a = P(i);
        const PPoint& b = P(i + 1 < n ? i + 1 : 0);
        s = add(s, scale(0.5, cross(sub(b, a), sub(c, a))));
    }
    return s;
}

PPoint faceUnitNormal(const std::vector<label>& f, const std::vector<PPoint>& p) {
    const PPoint n = faceAreaNormal(f, p);
    const double s = mag(n);
    return s < 1e-150 ? PPoint{0, 0, 0} : divide(n, s);
}

PPoint faceCentreOf(const std::vector<label>& f, const std::vector<PPoint>& p) {
    const std::size_t n = f.size();
    auto P = [&](std::size_t i) -> const PPoint& { return p[static_cast<std::size_t>(f[i])]; };
    if (n == 3) return scale(1.0 / 3.0, add(add(P(0), P(1)), P(2)));
    PPoint c{0, 0, 0};
    for (std::size_t i = 0; i < n; ++i) c = add(c, P(i));
    c = divide(c, static_cast<double>(n));
    double sumA = 0;
    PPoint sumAc{0, 0, 0};
    for (std::size_t i = 0; i < n; ++i) {
        const PPoint& a = P(i);
        const PPoint& b = P(i + 1 < n ? i + 1 : 0);
        const PPoint ttc = add(add(a, b), c);
        const double ta = mag(cross(sub(a, c), sub(b, c)));
        sumA += ta;
        sumAc = add(sumAc, scale(ta, ttc));
    }
    if (sumA > 1e-300) return divide(sumAc, 3.0 * sumA);
    return c;
}

void meshFaceCentreArea(const std::vector<label>& f, const std::vector<PPoint>& p, PPoint& centre, PPoint& area) {
    const std::size_t n = f.size();
    auto P = [&](std::size_t i) -> const PPoint& { return p[static_cast<std::size_t>(f[i])]; };
    if (n == 3) {
        centre = scale(1.0 / 3.0, add(add(P(0), P(1)), P(2)));
        area = scale(0.5, cross(sub(P(1), P(0)), sub(P(2), P(0))));
        return;
    }
    PPoint c = P(0);
    for (std::size_t i = 1; i < n; ++i) c = add(c, P(i));
    c = divide(c, static_cast<double>(n));
    PPoint sumN{0, 0, 0}, sumAc{0, 0, 0};
    double sumA = 0;
    for (std::size_t i = 0; i < n; ++i) {
        const PPoint& a = P(i);
        const PPoint& b = P(i + 1 < n ? i + 1 : 0);
        const PPoint cc = add(add(a, b), c);
        const PPoint nn = cross(sub(b, a), sub(c, a));
        const double ar = mag(nn);
        sumN = add(sumN, nn);
        sumA += ar;
        sumAc = add(sumAc, scale(ar, cc));
    }
    if (sumA < 1e-150) {
        centre = c;
        area = {0, 0, 0};
        return;
    }
    centre = divide(scale(1.0 / 3.0, sumAc), sumA);
    area = scale(0.5, sumN);
}

namespace {

double dot(const PPoint& a, const PPoint& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

void splitFace(const std::vector<label>& f, const std::vector<PPoint>& p, std::vector<std::array<label, 3>>& out) {
    const std::size_t n = f.size();
    if (n < 3) throw std::runtime_error("cannot triangulate a face with fewer than 3 points");
    if (n == 3) {
        out.push_back({f[0], f[1], f[2]});
        return;
    }
    auto P = [&](std::size_t i) -> const PPoint& { return p[static_cast<std::size_t>(f[i])]; };
    auto fc = [&](std::size_t i) { return i + 1 < n ? i + 1 : 0; };
    std::vector<PPoint> edges(n);
    for (std::size_t i = 0; i < n; ++i) {
        PPoint v = sub(P(fc(i)), P(i));
        edges[i] = divide(v, mag(v) + 1e-300);
    }
    // mostConcaveAngle
    const PPoint an = faceAreaNormal(f, p);
    std::size_t start = 0;
    double maxAngle = -1e300;
    for (std::size_t i = 0; i < n; ++i) {
        const PPoint& le = edges[i == 0 ? n - 1 : i - 1];
        const PPoint& re = edges[i];
        const PPoint en = cross(re, le);
        const double c = dot(le, re);
        const double ang = std::acos(std::max(-1.0, std::min(1.0, c)));
        const double angle = dot(en, an) > 0 ? M_PI + ang : M_PI - ang;
        if (angle > maxAngle) {
            maxAngle = angle;
            start = i;
        }
    }
    if (n == 4) {
        const std::size_t next = fc(start), split = fc(next);
        out.push_back({f[start], f[next], f[split]});
        out.push_back({f[split], f[fc(split)], f[start]});
        return;
    }
    const double bisect = maxAngle / 2;
    const PPoint rightEdge = edges[start];
    std::size_t index = fc(fc(start)), minIndex = index;
    double minDiff = M_PI;
    for (std::size_t i = 0; i + 3 < n; ++i) {
        PPoint se = sub(P(index), P(start));
        se = divide(se, mag(se) + 1e-300);
        const double a = std::acos(std::max(-1.0, std::min(1.0, dot(se, rightEdge))));
        const double d = std::fabs(a - bisect);
        if (d < minDiff) {
            minDiff = d;
            minIndex = index;
        }
        index = fc(index);
    }
    const std::size_t diff = minIndex > start ? minIndex - start : minIndex + n - start;
    std::vector<label> f1, f2;
    index = start;
    for (std::size_t i = 0; i < diff + 1; ++i, index = fc(index)) f1.push_back(f[index]);
    index = minIndex;
    for (std::size_t i = 0; i < n - diff + 1; ++i, index = fc(index)) f2.push_back(f[index]);
    splitFace(f1, p, out);
    splitFace(f2, p, out);
}

}  // namespace

void faceTriangles(const std::vector<label>& f, const std::vector<PPoint>& p, std::vector<std::array<label, 3>>& out) {
    splitFace(f, p, out);
}

std::vector<PPoint> readMeshPointsDouble(const std::string& polyMeshDir) {
    std::string resolved;
    io::Lexer lx(io::readFileContents(polyMeshDir + "/points", &resolved), resolved);
    io::FileHeader h;
    if (!io::readHeader(lx, h)) lx.error("missing FoamFile header");
    const std::vector<double> xyz = lx.readScalarList(3);
    std::vector<PPoint> pts(xyz.size() / 3);
    for (std::size_t i = 0; i < pts.size(); ++i) pts[i] = {xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]};
    return pts;
}

bool isCoupledPatchType(const std::string& t) {
    return t == "cyclic" || t == "cyclicSlip" || t == "nonuniformTransformCyclic" || t == "cyclicAMI" ||
           t == "cyclicACMI" || t == "cyclicPeriodicAMI" || t == "processor" || t == "processorCyclic";
}

std::vector<std::vector<label>> readLabelListListFile(const std::string& path) {
    std::string resolved;
    const std::string text = io::readFileContents(path, &resolved);
    // Drop comments and the FoamFile header, then read tokens.
    std::string s;
    for (std::size_t i = 0; i < text.size(); ++i) {
        if (text.compare(i, 2, "//") == 0) {
            while (i < text.size() && text[i] != '\n') ++i;
            s += '\n';
        } else if (text.compare(i, 2, "/*") == 0) {
            const std::size_t e = text.find("*/", i + 2);
            if (e == std::string::npos) break;
            i = e + 1;
            s += ' ';
        } else {
            s += text[i];
        }
    }
    const std::size_t h = s.find("FoamFile");
    if (h != std::string::npos) {
        const std::size_t e = s.find('}', h);
        if (e == std::string::npos) throw std::runtime_error(resolved + ": bad FoamFile header");
        s.erase(0, e + 1);
    }
    if (s.find("binary") != std::string::npos || s.find('\0') != std::string::npos)
        throw std::runtime_error(resolved + ": only ASCII lists can be read");
    std::size_t pos = 0;
    auto skip = [&]() {
        while (pos < s.size() && std::isspace(static_cast<unsigned char>(s[pos]))) ++pos;
    };
    auto readInt = [&]() -> long {
        skip();
        std::size_t used = 0;
        const long v = std::stol(s.substr(pos, 24), &used);
        pos += used;
        return v;
    };
    auto expect = [&](char c) {
        skip();
        if (pos >= s.size() || s[pos] != c)
            throw std::runtime_error(resolved + ": expected '" + std::string(1, c) + "'");
        ++pos;
    };
    auto readList = [&]() {
        const long n = readInt();
        std::vector<label> v;
        skip();
        if (pos < s.size() && s[pos] == '{') {
            ++pos;
            v.assign(static_cast<std::size_t>(n), static_cast<label>(readInt()));
            expect('}');
            return v;
        }
        expect('(');
        for (long i = 0; i < n; ++i) v.push_back(static_cast<label>(readInt()));
        expect(')');
        return v;
    };
    const long n = readInt();
    expect('(');
    std::vector<std::vector<label>> out;
    for (long i = 0; i < n; ++i) out.push_back(readList());
    expect(')');
    return out;
}

namespace {
template <class T, class Fmt>
void appendInnerImpl(std::string& out, const std::vector<T>& v, Fmt fmt, bool v1912Layout = false) {
    const bool uniform = v.size() > 1 && std::all_of(v.begin(), v.end(), [&](const T& x) { return x == v[0]; });
    // (OpenFOAM v1912 opens a multi-line list with a newline and ends it with
    // one, so long inner lists stand between blank lines.)
    if (v1912Layout && !uniform && v.size() > 10) out += "\n";
    out += std::to_string(v.size());
    if (uniform) {
        out += "{";
        fmt(out, v[0]);
        out += "}\n";
    } else if (v.size() <= 10) {
        out += "(";
        for (std::size_t i = 0; i < v.size(); ++i) {
            if (i) out += " ";
            fmt(out, v[i]);
        }
        out += ")\n";
    } else {
        out += "\n(\n";
        for (const T& x : v) {
            fmt(out, x);
            out += "\n";
        }
        out += v1912Layout ? ")\n\n" : ")\n";
    }
}
}  // namespace

void appendInnerList(std::string& out, const std::vector<label>& v, bool v1912Layout) {
    appendInnerImpl(out, v, [](std::string& o, label x) { o += std::to_string(x); }, v1912Layout);
}

void appendInnerList(std::string& out, const std::vector<double>& v, int precision, bool v1912Layout) {
    appendInnerImpl(out, v, [precision](std::string& o, double x) { io::appendScalar(o, x, precision); }, v1912Layout);
}

}  // namespace vela::utilities
