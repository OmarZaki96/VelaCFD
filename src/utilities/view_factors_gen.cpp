// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela viewFactorsGen`: OpenFOAM v1912's viewFactorsGen (view factors
// between the agglomerated faces written by faceAgglomerate), matched
// black-box, serial:
//  - patches: the one named viewFactorWall, then the viewFactorWall group
//    (ascending); each agglomeration is one coarse face, numbered by first
//    appearance on its patch; its polygon is the outline loop of its fine
//    faces (area and centre as polyMesh computes them); the ray point is
//    the fine face centre (face::centre) or fine point nearest to it;
//  - rays from coarse face i to j (j != i) when d.Ai < 0 and d.Aj > 0
//    (d = cj - ci), from ci + 0.001d to ci + 0.999d, against the
//    triangulated patches (face::triangles), first hit (ties: the later
//    triangle), triangle tolerance 1e-10; no hit = visible; a hit on i's own agglomeration is
//    re-shot from the hit point h (h + 0.01(e - h) .. h + 1.01(e - h)) up
//    to 10 times, visible when it then hits j's agglomeration; visible
//    pairs from the re-shots follow the direct ones;
//  - 3-D: Fij = sum over fine faces of cosI cosJ |dAi||dAj| / (pi r^2),
//    divided by |Ai|; 2-D (empty patches): the crossed-strings formula on
//    the coarse faces;
//  - writes constant/[<region>/]{F, globalFaceFaces, visibleFaceFaces,
//    mapDist} and, with writeViewFactorMatrix, <time>/[<region>/]
//    viewFactorField (sum of F per coarse face on its fine faces).
#include "vela/utilities/view_factors_gen.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>

#include "primitive_patch.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "viewFactorsGen";

PPoint add(const PPoint& a, const PPoint& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
PPoint sub(const PPoint& a, const PPoint& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
PPoint scale(double s, const PPoint& a) { return {s * a[0], s * a[1], s * a[2]}; }
PPoint cross(const PPoint& a, const PPoint& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
double dot(const PPoint& a, const PPoint& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
double mag(const PPoint& a) { return std::sqrt(dot(a, a)); }
PPoint divide(const PPoint& a, double s) { return {a[0] / s, a[1] / s, a[2] / s}; }

struct Tri {
    PPoint a, b, c;
    PPoint lo, hi;  // bounding box, widened
    label agg;
};

struct Hit {
    bool hit = false;
    PPoint point{0, 0, 0};
    label agg = -1;
};

// First intersection of the segment start..end with the triangles, as
// OpenFOAM's octree search finds it: triangles in order, each tested
// (half-ray test, tolerance 1e-10, distance <= 1) against the segment from
// start to the nearest hit so far, a later hit replacing it (so on ties the
// later triangle wins).
Hit findLine(const std::vector<Tri>& tris, const PPoint& start, const PPoint& end) {
    const double tol = 1e-10;
    PPoint lo, hi;
    for (std::size_t k = 0; k < 3; ++k) {
        lo[k] = std::min(start[k], end[k]);
        hi[k] = std::max(start[k], end[k]);
    }
    Hit best;
    PPoint nearest = end;
    for (const Tri& t : tris) {
        if (t.hi[0] < lo[0] || t.lo[0] > hi[0] || t.hi[1] < lo[1] || t.lo[1] > hi[1] || t.hi[2] < lo[2] ||
            t.lo[2] > hi[2])
            continue;
        const PPoint dir = sub(nearest, start);
        const PPoint e1 = sub(t.b, t.a), e2 = sub(t.c, t.a);
        const PPoint pv = cross(dir, e2);
        const double det = dot(e1, pv);
        if (det > -1e-150 && det < 1e-150) continue;
        const double inv = 1.0 / det;
        const PPoint tv = sub(start, t.a);
        const double u = dot(tv, pv) * inv;
        if (u < -tol || u > 1.0 + tol) continue;
        const PPoint qv = cross(tv, e1);
        const double v = dot(dir, qv) * inv;
        if (v < -tol || u + v > 1.0 + tol) continue;
        const double s = dot(e2, qv) * inv;
        if (s < -tol || s > 1) continue;
        nearest = add(add(t.a, scale(u, e1)), scale(v, e2));
        best.hit = true;
        best.point = nearest;
        best.agg = t.agg;
    }
    return best;
}

double viewFactorFij(const PPoint& i, const PPoint& j, const PPoint& dAi, const PPoint& dAj) {
    const PPoint r = sub(i, j);
    const double rMag = mag(r);
    if (rMag <= 1e-15) return 0;
    const double dAiMag = mag(dAi), dAjMag = mag(dAj);
    const PPoint ni = divide(dAi, dAiMag), nj = divide(dAj, dAjMag);
    const double cosJ = std::fabs(dot(nj, r)) / rMag;
    const double cosI = std::fabs(dot(ni, r)) / rMag;
    return (cosI * cosJ * dAjMag * dAiMag) / ((rMag * rMag) * M_PI);
}

// --- v2412: CGAL's segment-triangle test (Simple_cartesian<double>) ------

// orientation(p, q, r, s): sign of the 3x3 determinant of q-p, r-p, s-p,
// expanded as CGAL does.
int orient3(const PPoint& p, const PPoint& q, const PPoint& r, const PPoint& s) {
    const double a00 = q[0] - p[0], a01 = r[0] - p[0], a02 = s[0] - p[0];
    const double a10 = q[1] - p[1], a11 = r[1] - p[1], a12 = s[1] - p[1];
    const double a20 = q[2] - p[2], a21 = r[2] - p[2], a22 = s[2] - p[2];
    const double m01 = a00 * a11 - a10 * a01;
    const double m02 = a00 * a21 - a20 * a01;
    const double m12 = a10 * a21 - a20 * a11;
    const double d = m01 * a22 - m02 * a12 + m12 * a02;
    return d > 0 ? 1 : (d < 0 ? -1 : 0);
}

// The segment p..q against an axis-aligned box (CGAL's bounded segment
// test, without static filters).
bool segmentHitsBox(const PPoint& p, const PPoint& q, const PPoint& bmin, const PPoint& bmax) {
    auto inside = [&](const PPoint& x) {
        return x[0] >= bmin[0] && x[0] <= bmax[0] && x[1] >= bmin[1] && x[1] <= bmax[1] && x[2] >= bmin[2] &&
               x[2] <= bmax[2];
    };
    if (inside(p) || inside(q)) return true;
    // Per axis: the entry (t/d min) and exit (t/d max) parameters.
    double tmn[3], dmn[3], tmx[3], dmx[3];
    for (int k = 0; k < 3; ++k) {
        if (q[k] >= p[k]) {
            if (p[k] > bmax[k]) return false;
            if (q[k] < bmin[k]) return false;
            if (bmax[k] > q[k]) {
                tmx[k] = 1;
                dmx[k] = 1;
            } else {
                tmx[k] = bmax[k] - p[k];
                dmx[k] = q[k] - p[k];
            }
            tmn[k] = bmin[k] - p[k];
            dmn[k] = q[k] - p[k];
        } else {
            if (q[k] > bmax[k]) return false;
            if (p[k] < bmin[k]) return false;
            if (bmin[k] < q[k]) {
                tmx[k] = 1;
                dmx[k] = 1;
            } else {
                tmx[k] = p[k] - bmin[k];
                dmx[k] = p[k] - q[k];
            }
            tmn[k] = p[k] - bmax[k];
            dmn[k] = p[k] - q[k];
        }
        tmn[k] = std::max(0.0, tmn[k]);
    }
    double tmin = tmn[0], dmin = dmn[0], tmax = tmx[0], dmax = dmx[0];
    const bool xs = p[0] != q[0], ys = p[1] != q[1];
    if (ys && xs) {
        if (dmx[1] * tmin > dmin * tmx[1]) return false;
        if (dmax * tmn[1] > dmn[1] * tmax) return false;
    }
    if (!xs || (ys && dmin * tmn[1] > dmn[1] * tmin)) {
        tmin = tmn[1];
        dmin = dmn[1];
    }
    if (!xs || (ys && dmx[1] * tmax > dmax * tmx[1])) {
        tmax = tmx[1];
        dmax = dmx[1];
    }
    if ((xs || ys) && p[2] != q[2]) {
        if (dmx[2] * tmin > dmin * tmx[2]) return false;
        if (dmax * tmn[2] > dmn[2] * tmax) return false;
    }
    return true;
}

// A coplanar segment against a triangle in their common plane (closed),
// in the coordinate plane where the triangle's projection is largest.
bool coplanarSegmentHitsTriangle(const PPoint& p, const PPoint& q, const PPoint& a, const PPoint& b, const PPoint& c) {
    const PPoint n = cross(sub(b, a), sub(c, a));
    int drop = 0;
    for (int k = 1; k < 3; ++k)
        if (std::fabs(n[static_cast<std::size_t>(k)]) > std::fabs(n[static_cast<std::size_t>(drop)])) drop = k;
    const int u = (drop + 1) % 3, w = (drop + 2) % 3;
    auto o2 = [&](const PPoint& x, const PPoint& y, const PPoint& z) {
        const double d = (y[static_cast<std::size_t>(u)] - x[static_cast<std::size_t>(u)]) *
                             (z[static_cast<std::size_t>(w)] - x[static_cast<std::size_t>(w)]) -
                         (y[static_cast<std::size_t>(w)] - x[static_cast<std::size_t>(w)]) *
                             (z[static_cast<std::size_t>(u)] - x[static_cast<std::size_t>(u)]);
        return d > 0 ? 1 : (d < 0 ? -1 : 0);
    };
    const int s = o2(a, b, c);
    auto inTri = [&](const PPoint& x) { return o2(a, b, x) * s >= 0 && o2(b, c, x) * s >= 0 && o2(c, a, x) * s >= 0; };
    if (inTri(p) || inTri(q)) return true;
    auto segs = [&](const PPoint& x1, const PPoint& x2, const PPoint& y1, const PPoint& y2) {
        return o2(x1, x2, y1) * o2(x1, x2, y2) <= 0 && o2(y1, y2, x1) * o2(y1, y2, x2) <= 0;
    };
    return segs(p, q, a, b) || segs(p, q, b, c) || segs(p, q, c, a);
}

// CGAL's Segment_3/Triangle_3 intersection: non-empty when the closed
// segment p..q meets the closed triangle abc.
bool segmentHitsTriangle(const PPoint& p, const PPoint& q, const PPoint& a, const PPoint& b, const PPoint& c) {
    const int op = orient3(a, b, c, p), oq = orient3(a, b, c, q);
    auto side = [&](const PPoint& x, const PPoint& y) {
        return orient3(x, y, a, b) <= 0 && orient3(x, y, b, c) <= 0 && orient3(x, y, c, a) <= 0;
    };
    if (op > 0) return oq > 0 ? false : side(p, q);
    if (op < 0) return oq < 0 ? false : side(q, p);
    if (oq > 0) return side(q, p);
    if (oq < 0) return side(p, q);
    return coplanarSegmentHitsTriangle(p, q, a, b, c);
}

// v2412's two-line-integral quadrature over one pair of edges.
double gaussQuad2LI(const std::vector<double>& w, const std::vector<double>& gp, double magSi, double magSj,
                    const PPoint& di, const PPoint& dj, const PPoint& ci, const PPoint& cj, double cosij, double alpha,
                    int gi) {
    const double small = 1e-15;
    double dIntFij = 0;
    if (gi == 0) {
        PPoint r = sub(ci, cj);
        if (mag(r) < small) r = scale(alpha * magSi, di);
        dIntFij = std::max(cosij * std::log(dot(r, r)) * magSi * magSj, 0.0);
    } else {
        const std::size_t n = w.size();
        std::vector<PPoint> pi(n), pj(n);
        for (std::size_t i = 0; i < n; ++i) pi[i] = add(ci, scale(gp[i] * (magSi / 2), di));
        for (std::size_t i = 0; i < n; ++i) pj[i] = add(cj, scale(gp[i] * (magSj / 2), dj));
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) {
                PPoint r = sub(pi[i], pj[j]);
                if (mag(r) < small) r = scale(alpha * magSi, di);
                dIntFij += cosij * w[i] * w[j] * std::log(dot(r, r));
            }
        dIntFij *= (magSi / 2) * (magSj / 2);
    }
    return dIntFij;
}

std::string listListFile(const std::string& cls, const std::string& loc, const std::string& obj,
                         const io::WriteOptions& o, const std::string& body) {
    return io::fileHeader(cls, loc, obj, o) + body + io::fileFooter();
}

}  // namespace

int runViewFactorsGen(const std::vector<std::string>& argv) {
    std::string caseDir = ".", region;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            auto value = [&]() -> std::string {
                if (i + 1 >= argv.size()) throw std::runtime_error(s + " needs a value");
                return argv[++i];
            };
            if (s == "-case")
                caseDir = value();
            else if (s == "-region")
                region = value();
            else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela viewFactorsGen [-case <dir>] [-region <name>]\n"
                             "Compute view factors between the agglomerated faces of the viewFactorWall patches\n"
                             "(after vela faceAgglomerate), as OpenFOAM's viewFactorsGen does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela viewFactorsGen -help)");
            }
        }
        const fs::path root(caseDir);
        const fs::path regionDir = region.empty() ? fs::path() : fs::path(region);
        const fs::path constDir = root / "constant" / regionDir;
        io::ParseOptions po;
        po.caseDir = caseDir;
        const io::Dictionary dict = io::readDictionary((constDir / "viewFactorsDict").string(), po);
        const bool writeViewFactors = dict.getOrDefault<bool>("writeViewFactorMatrix", false);
        const bool dumpRays = dict.getOrDefault<bool>("dumpRays", false);
        // OpenFOAM v2412 and later (CGAL build): every face is its own coarse
        // face without a finalAgglom, rays are blocked by any wall triangle,
        // and close pairs use the two-line-integral (2LI) view factors.
        const bool v24 = io::v2412Dialect();
        const label maxDynListLength = dict.getOrDefault<label>("maxDynListLength", v24 ? 1000000000 : 100000);
        const double intTol = dict.getOrDefault<double>("intTol", 1e-2);
        const double distTol = dict.getOrDefault<double>("distTol", 8);
        const double alpha2LI = dict.getOrDefault<double>("alpha", 0.21);
        const double gaussQuadTol = dict.getOrDefault<double>("GaussQuadTol", 0.01);
        const io::ControlDict control = io::readControlDict(caseDir);
        const io::WriteOptions wo = control.writeOptions();
        if (wo.binary) io::refuse(kTool, "writeFormat binary");
        const int prec = wo.precision > 0 ? wo.precision : 6;

        const fs::path meshDir = constDir / "polyMesh";
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(meshDir.string(), &extras, false);
        const std::vector<PPoint> pts = readMeshPointsDouble(meshDir.string());
        const std::size_t nPatches = mesh.patches.size();
        std::vector<std::vector<label>> finalAgglom;
        if (v24 && !fs::exists(constDir / "finalAgglom")) {
            for (const auto& pt : mesh.patches) {
                std::vector<label> id(static_cast<std::size_t>(pt.size));
                for (std::size_t k = 0; k < id.size(); ++k) id[k] = static_cast<label>(k);
                finalAgglom.push_back(std::move(id));
            }
        } else {
            finalAgglom = readLabelListListFile((constDir / "finalAgglom").string());
        }
        if (finalAgglom.size() != nPatches) throw std::runtime_error("finalAgglom: wrong number of patches");
        for (std::size_t p = 0; p < nPatches; ++p) {
            if (finalAgglom[p].size() != static_cast<std::size_t>(mesh.patches[p].size))
                throw std::runtime_error("finalAgglom: wrong size for patch " + mesh.patches[p].name);
            for (label a : finalAgglom[p])
                if (a < 0 || a >= mesh.patches[p].size)
                    throw std::runtime_error("agglomeration on patch " + std::to_string(p) + " is out of range");
        }
        for (std::size_t p = 0; p < nPatches; ++p)
            if (isCoupledPatchType(extras.patches[p].type) && mesh.patches[p].size > 0)
                io::refuse(kTool, "coupled patch " + mesh.patches[p].name + " (agglomeration sync)");
        for (std::size_t p = 0; p < nPatches; ++p)
            if (extras.patches[p].type == "wedge") io::refuse(kTool, "wedge patches");

        auto faceOf = [&](label f) {
            const label* v = mesh.face(f);
            return std::vector<label>(v, v + mesh.faceSize(f));
        };

        // viewFactorWall patches.
        // (v2412: the patch named viewFactorWall alone if there is one.)
        std::vector<std::size_t> vfPatches;
        for (std::size_t p = 0; p < nPatches; ++p)
            if (mesh.patches[p].name == "viewFactorWall") vfPatches.push_back(p);
        const bool namedOnly = v24 && !vfPatches.empty();
        for (std::size_t p = 0; p < nPatches && !namedOnly; ++p) {
            if (mesh.patches[p].name == "viewFactorWall") continue;
            for (const std::string& g : extras.patches[p].groups)
                if (g == "viewFactorWall") {
                    vfPatches.push_back(p);
                    break;
                }
        }

        // Coarse faces (agglomerations) of every patch, by first appearance:
        // coarse patch starts count all patches.
        std::vector<std::vector<label>> patchFaceMap(nPatches);  // coarse face -> agglomeration
        std::vector<label> coarseStart(nPatches);
        {
            label c = 0;
            for (std::size_t p = 0; p < nPatches; ++p) {
                coarseStart[p] = c;
                if (mesh.patches[p].size == 0) continue;
                const label nAgg = *std::max_element(finalAgglom[p].begin(), finalAgglom[p].end()) + 1;
                std::vector<char> seen(static_cast<std::size_t>(nAgg), 0);
                for (label a : finalAgglom[p])
                    if (!seen[static_cast<std::size_t>(a)]) {
                        seen[static_cast<std::size_t>(a)] = 1;
                        patchFaceMap[p].push_back(a);
                    }
                c += static_cast<label>(patchFaceMap[p].size());
            }
        }
        auto coarseToFine = [&](std::size_t p) {
            const label nAgg = *std::max_element(finalAgglom[p].begin(), finalAgglom[p].end()) + 1;
            std::vector<std::vector<label>> c2f(static_cast<std::size_t>(nAgg));
            for (std::size_t i = 0; i < finalAgglom[p].size(); ++i)
                c2f[static_cast<std::size_t>(finalAgglom[p][i])].push_back(static_cast<label>(i));
            return c2f;
        };

        label nCoarse = 0;
        for (std::size_t p : vfPatches) nCoarse += static_cast<label>(patchFaceMap[p].size());
        std::cout << "\nTotal number of coarse faces: " << nCoarse << "\n";

        // Per coarse face (compact order): ray point, area vector, global
        // agglomeration id, patch, fine centres and areas.
        std::vector<PPoint> Cf, Sf;
        std::vector<label> aggId, patchOf;
        std::vector<std::vector<PPoint>> fineCf, fineSf;
        // v2412's polygon for the 2LI view factors: the points of the patch
        // face whose index is the coarse face's (the face itself when not
        // agglomerated).
        std::vector<std::vector<PPoint>> polyPts;
        for (std::size_t p : vfPatches) {
            if (mesh.patches[p].size == 0) continue;
            const auto c2f = coarseToFine(p);
            const label start = mesh.patches[p].start;
            label coarseI = 0;
            for (label agg : patchFaceMap[p]) {
                {
                    std::vector<PPoint> pp;
                    for (label v : faceOf(start + coarseI)) pp.push_back(pts[static_cast<std::size_t>(v)]);
                    polyPts.push_back(std::move(pp));
                    ++coarseI;
                }
                const std::vector<label>& fine = c2f[static_cast<std::size_t>(agg)];
                std::vector<std::vector<label>> faces;
                for (label f : fine) faces.push_back(faceOf(start + f));
                PrimitivePatch upp(faces);
                const auto loops = upp.edgeLoops();
                if (loops.size() != 1)
                    throw std::runtime_error(
                        "agglomeration does not create a single, non-manifold face for "
                        "agglomeration " +
                        std::to_string(agg) + " on patch " + std::to_string(p));
                std::vector<label> poly;
                for (label l : loops[0]) poly.push_back(upp.meshPoints[static_cast<std::size_t>(l)]);
                PPoint cc, ca;
                meshFaceCentreArea(poly, pts, cc, ca);
                // Snap to the nearest fine face centre or fine point.
                PPoint cf = cc;
                double dist = 1e300;
                auto consider = [&](const PPoint& q) {
                    const double d = mag(sub(q, cc));
                    if (d < dist) {
                        dist = d;
                        cf = q;
                    }
                };
                for (const auto& f : faces) consider(faceCentreOf(f, pts));
                for (label mp : upp.meshPoints) consider(pts[static_cast<std::size_t>(mp)]);
                Cf.push_back(cf);
                Sf.push_back(ca);
                aggId.push_back(agg + coarseStart[p]);
                patchOf.push_back(static_cast<label>(p));
                std::vector<PPoint> fc, fs;
                for (const auto& f : faces) {
                    PPoint c, a;
                    meshFaceCentreArea(f, pts, c, a);
                    fc.push_back(c);
                    fs.push_back(a);
                }
                fineCf.push_back(std::move(fc));
                fineSf.push_back(std::move(fs));
            }
        }

        // Triangulated viewFactorWall patches (ascending patch order).
        std::vector<Tri> tris;
        {
            std::vector<std::size_t> inc = vfPatches;
            std::sort(inc.begin(), inc.end());
            for (std::size_t p : inc) {
                const label start = mesh.patches[p].start;
                for (label i = 0; i < mesh.patches[p].size; ++i) {
                    std::vector<std::array<label, 3>> tt;
                    faceTriangles(faceOf(start + i), pts, tt);
                    for (const auto& t : tt) {
                        Tri tr;
                        tr.a = pts[static_cast<std::size_t>(t[0])];
                        tr.b = pts[static_cast<std::size_t>(t[1])];
                        tr.c = pts[static_cast<std::size_t>(t[2])];
                        double ext = 0;
                        for (std::size_t k = 0; k < 3; ++k) {
                            tr.lo[k] = std::min({tr.a[k], tr.b[k], tr.c[k]});
                            tr.hi[k] = std::max({tr.a[k], tr.b[k], tr.c[k]});
                            ext = std::max(ext, tr.hi[k] - tr.lo[k]);
                        }
                        for (std::size_t k = 0; k < 3; ++k) {
                            tr.lo[k] -= 1e-6 * ext;
                            tr.hi[k] += 1e-6 * ext;
                        }
                        tr.agg = finalAgglom[p][static_cast<std::size_t>(i)] + coarseStart[p];
                        tris.push_back(tr);
                    }
                }
            }
        }

        std::vector<std::vector<label>> visible(static_cast<std::size_t>(nCoarse));
        if (!v24) {
            // Rays.
            struct Ray {
                PPoint start, end;
                label from, to, fromAgg, toAgg;
            };
            std::vector<Ray> rays;
            for (label i = 0; i < nCoarse; ++i)
                for (label j = 0; j < nCoarse; ++j) {
                    if (i == j) continue;
                    const auto si = static_cast<std::size_t>(i), sj = static_cast<std::size_t>(j);
                    const PPoint d = sub(Cf[sj], Cf[si]);
                    if (dot(d, Sf[si]) < 0. && dot(d, Sf[sj]) > 0) {
                        rays.push_back(
                            {add(Cf[si], scale(0.001, d)), add(Cf[si], scale(0.999, d)), i, j, aggId[si], aggId[sj]});
                        if (static_cast<label>(rays.size()) > maxDynListLength)
                            throw std::runtime_error("Dynamic list need from capacity.Actual size maxDynListLength : " +
                                                     std::to_string(maxDynListLength));
                    }
                }
            std::vector<label> rayStart, rayEnd;
            std::vector<std::size_t> redo;
            std::vector<Hit> hits(rays.size());
            for (std::size_t r = 0; r < rays.size(); ++r) {
                hits[r] = findLine(tris, rays[r].start, rays[r].end);
                if (!hits[r].hit) {
                    rayStart.push_back(rays[r].from);
                    rayEnd.push_back(rays[r].to);
                } else if (hits[r].agg == rays[r].fromAgg) {
                    redo.push_back(r);
                }
            }
            for (int iter = 0; iter < 10 && !redo.empty(); ++iter) {
                std::vector<std::size_t> next;
                for (std::size_t r : redo) {
                    const Hit& h = hits[r];
                    if (!h.hit) continue;
                    if (h.agg == rays[r].fromAgg) {
                        const PPoint d = sub(rays[r].end, h.point);
                        next.push_back(r);
                        hits[r] = findLine(tris, add(h.point, scale(0.01, d)), add(h.point, scale(1.01, d)));
                    } else if (h.agg == rays[r].toAgg) {
                        rayStart.push_back(rays[r].from);
                        rayEnd.push_back(rays[r].to);
                    }
                }
                redo = std::move(next);
            }
            for (std::size_t k = 0; k < rayStart.size(); ++k)
                visible[static_cast<std::size_t>(rayStart[k])].push_back(rayEnd[k]);
        } else {
            // v2412 with CGAL: a ray from ci + intTol d to ci + (1 - intTol) d
            // is blocked by any wall triangle it meets (bounding box, then
            // the triangle, closed); no re-shots.
            struct BoxTri {
                PPoint a, b, c, lo, hi;
            };
            std::vector<BoxTri> bt;
            bt.reserve(tris.size());
            for (const Tri& t : tris) {
                BoxTri b{t.a, t.b, t.c, {}, {}};
                for (std::size_t q = 0; q < 3; ++q) {
                    b.lo[q] = std::min({t.a[q], t.b[q], t.c[q]});
                    b.hi[q] = std::max({t.a[q], t.b[q], t.c[q]});
                }
                bt.push_back(b);
            }
            label nRays = 0;
            for (label i = 0; i < nCoarse; ++i)
                for (label j = 0; j < nCoarse; ++j) {
                    if (i == j) continue;
                    const auto si = static_cast<std::size_t>(i), sj = static_cast<std::size_t>(j);
                    const PPoint d = sub(Cf[sj], Cf[si]);
                    const PPoint nd = divide(d, mag(d));
                    const PPoint nA = divide(Sf[si], mag(Sf[si]));
                    const PPoint nB = divide(Sf[sj], mag(Sf[sj]));
                    if (!(dot(nd, nA) < 0 && dot(nd, nB) > 0)) continue;
                    const PPoint e = add(Cf[si], scale(1 - intTol, d));
                    const PPoint st{Cf[si][0] + intTol * d[0], Cf[si][1] + intTol * d[1], Cf[si][2] + intTol * d[2]};
                    if (++nRays > maxDynListLength)
                        throw std::runtime_error("Dynamic list need from capacity.Actual size maxDynListLength : " +
                                                 std::to_string(maxDynListLength));
                    bool blocked = false;
                    for (const BoxTri& t : bt)
                        if (segmentHitsBox(st, e, t.lo, t.hi) && segmentHitsTriangle(st, e, t.a, t.b, t.c)) {
                            blocked = true;
                            break;
                        }
                    if (!blocked) visible[si].push_back(j);
                }
        }

        if (dumpRays) {
            std::string s;
            label vert = 0;
            for (label i = 0; i < nCoarse; ++i)
                for (label j : visible[static_cast<std::size_t>(i)]) {
                    for (const PPoint* q : {&Cf[static_cast<std::size_t>(i)], &Cf[static_cast<std::size_t>(j)]}) {
                        s += "v ";
                        io::appendScalar(s, (*q)[0], prec);
                        s += ' ';
                        io::appendScalar(s, (*q)[1], prec);
                        s += ' ';
                        io::appendScalar(s, (*q)[2], prec);
                        s += '\n';
                        ++vert;
                    }
                    s += "l " + std::to_string(vert - 1) + ' ' + std::to_string(vert) + '\n';
                }
            std::ofstream((root / "allVisibleFaces.obj").string()) << s;
        }

        // Solution directions: empty patches remove theirs.
        PPoint emptyDirVec{0, 0, 0};
        bool anyEmpty = false;
        for (std::size_t p = 0; p < nPatches; ++p) {
            if (extras.patches[p].type != "empty") continue;
            for (label f = mesh.patches[p].start; f < mesh.patches[p].start + mesh.patches[p].size; ++f) {
                anyEmpty = true;
                const PPoint n = faceUnitNormal(faceOf(f), pts);
                for (std::size_t k = 0; k < 3; ++k) emptyDirVec[k] += std::fabs(n[k]);
            }
        }
        PPoint emptyDir{0, 0, 0};
        int nEmptyDirs = 0;
        if (anyEmpty) {
            const double m = mag(emptyDirVec);
            for (std::size_t k = 0; k < 3; ++k)
                if (emptyDirVec[k] / m > 1e-6) {
                    emptyDir[k] = 1.0;
                    ++nEmptyDirs;
                }
        }
        if (nEmptyDirs > 1) io::refuse(kTool, "1-D meshes");

        std::cout << "\nCalculating view factors...\n";
        std::vector<std::vector<double>> F(static_cast<std::size_t>(nCoarse));
        if (nEmptyDirs == 0 && v24) {
            // v2412: far pairs (any fine-face pair farther than distTol mean
            // equivalent radii) use the area integral (2AI) over fine faces;
            // the others the two line integrals (2LI) over the polygons'
            // edges, Gauss order raised until the change is below
            // GaussQuadTol.
            std::vector<std::vector<double>> gw(5), gp(5);
            gp[0] = {0};
            gw[0] = {2};
            gp[1] = {1 / std::sqrt(3.0), -1 / std::sqrt(3.0)};
            gw[1] = {1, 1};
            gp[2] = {0, std::sqrt(3.0 / 5.0), -std::sqrt(3.0 / 5.0)};
            gw[2] = {8.0 / 9.0, 5.0 / 9.0, 5.0 / 9.0};
            {
                const double a = std::sqrt(3.0 / 7.0 - (2.0 / 7.0) * std::sqrt(6.0 / 5.0));
                const double b = std::sqrt(3.0 / 7.0 + (2.0 / 7.0) * std::sqrt(6.0 / 5.0));
                gp[3] = {a, -a, b, -b};
                const double wa = (18.0 + std::sqrt(30.0)) / 36.0, wb = (18.0 - std::sqrt(30.0)) / 36.0;
                gw[3] = {wa, wa, wb, wb};
            }
            {
                const double a = (1.0 / 3.0) * std::sqrt(5.0 - 2.0 * std::sqrt(10.0 / 7.0));
                const double b = (1.0 / 3.0) * std::sqrt(5.0 + 2.0 * std::sqrt(10.0 / 7.0));
                gp[4] = {0, a, -a, b, -b};
                const double wa = (322.0 + 13.0 * std::sqrt(70.0)) / 900.0;
                const double wb = (322.0 - 13.0 * std::sqrt(70.0)) / 900.0;
                gw[4] = {128.0 / 225.0, wa, wa, wb, wb};
            }
            const int maxQuadOrder = 5;
            for (std::size_t i = 0; i < F.size(); ++i) {
                PPoint Ai{0, 0, 0};
                for (const PPoint& a : fineSf[i]) Ai = add(Ai, a);
                const double magAi = mag(Ai);
                const std::vector<PPoint>& lp = polyPts[i];
                for (label jl : visible[i]) {
                    const auto j = static_cast<std::size_t>(jl);
                    const std::vector<PPoint>& rp = polyPts[j];
                    bool far = false;
                    for (std::size_t a = 0; a < fineSf[i].size(); ++a) {
                        const double dAi = std::sqrt(mag(fineSf[i][a]) / M_PI);
                        for (std::size_t b = 0; b < fineSf[j].size(); ++b) {
                            const double dAj = std::sqrt(mag(fineSf[j][b]) / M_PI);
                            if (mag(sub(fineCf[i][a], fineCf[j][b])) / ((dAi + dAj) / 2) > distTol) far = true;
                        }
                    }
                    double Fij = 0;
                    if (far) {
                        for (std::size_t a = 0; a < fineSf[i].size(); ++a)
                            for (std::size_t b = 0; b < fineSf[j].size(); ++b)
                                Fij += viewFactorFij(fineCf[i][a], fineCf[j][b], fineSf[i][a], fineSf[j][b]);
                        Fij /= magAi;
                    } else {
                        const std::size_t nl = lp.size(), nr = rp.size();
                        double old = 0;
                        for (int gi = 0; gi < maxQuadOrder; ++gi) {
                            double sum = 0;
                            for (std::size_t a = 0; a < nl; ++a) {
                                const PPoint& pa0 = lp[a == 0 ? nl - 1 : a - 1];
                                const PPoint si = sub(lp[a], pa0);
                                const PPoint ci = divide(add(lp[a], pa0), 2);
                                for (std::size_t b = 0; b < nr; ++b) {
                                    const PPoint& pb0 = rp[b == 0 ? nr - 1 : b - 1];
                                    const PPoint sj = sub(rp[b], pb0);
                                    const PPoint cj = divide(add(rp[b], pb0), 2);
                                    const double magSi = mag(si), magSj = mag(sj);
                                    const double cosij = dot(si, sj) / (magSi * magSj);
                                    const PPoint di = divide(si, magSi), dj = divide(sj, magSj);
                                    const int order = mag(sub(ci, cj)) < 1e-15 ? 0 : gi;
                                    sum +=
                                        gaussQuad2LI(gw[static_cast<std::size_t>(gi)], gp[static_cast<std::size_t>(gi)],
                                                     magSi, magSj, di, dj, ci, cj, cosij, alpha2LI, order);
                                }
                            }
                            const double err = std::fabs(sum) > 1e-150 ? (sum - old) / sum : 0;
                            if ((std::fabs(err) < gaussQuadTol && gi > 0) || gi == maxQuadOrder - 1) {
                                Fij = sum / magAi / 4 / M_PI;
                                break;
                            }
                            old = sum;
                        }
                    }
                    F[i].push_back(Fij);
                }
            }
        } else if (nEmptyDirs == 0) {
            for (std::size_t i = 0; i < F.size(); ++i) {
                double Ai[3] = {0, 0, 0};
                for (const PPoint& a : fineSf[i])
                    for (std::size_t k = 0; k < 3; ++k) Ai[k] += a[k];
                const double magAi = std::sqrt(Ai[0] * Ai[0] + Ai[1] * Ai[1] + Ai[2] * Ai[2]);
                for (label j : visible[i]) {
                    const auto sj = static_cast<std::size_t>(j);
                    double Fij = 0;
                    for (std::size_t a = 0; a < fineSf[i].size(); ++a)
                        for (std::size_t b = 0; b < fineSf[sj].size(); ++b)
                            Fij += viewFactorFij(fineCf[i][a], fineCf[sj][b], fineSf[i][a], fineSf[sj][b]);
                    F[i].push_back(Fij / magAi);
                }
            }
        } else {
            PPoint lo = pts.empty() ? PPoint{0, 0, 0} : pts[0], hi = lo;
            for (const PPoint& q : pts)
                for (std::size_t k = 0; k < 3; ++k) {
                    lo[k] = std::min(lo[k], q[k]);
                    hi[k] = std::max(hi[k], q[k]);
                }
            const double wideBy2 = dot(sub(hi, lo), emptyDir) * 2.0;
            for (std::size_t i = 0; i < F.size(); ++i) {
                const PPoint& Ai = Sf[i];
                const PPoint& Ci = Cf[i];
                const PPoint Ain = divide(Ai, mag(Ai));
                const PPoint R1i = add(Ci, scale(mag(Ai) / wideBy2, cross(Ain, emptyDir)));
                const PPoint R2i = sub(Ci, scale(mag(Ai) / wideBy2, cross(Ain, emptyDir)));
                for (label j : visible[i]) {
                    const PPoint& Aj = Sf[static_cast<std::size_t>(j)];
                    const PPoint& Cj = Cf[static_cast<std::size_t>(j)];
                    const PPoint Ajn = divide(Aj, mag(Aj));
                    const PPoint R1j = add(Cj, scale(mag(Aj) / wideBy2, cross(Ajn, emptyDir)));
                    const PPoint R2j = sub(Cj, scale(mag(Aj) / wideBy2, cross(Ajn, emptyDir)));
                    const double d1 = mag(sub(R1i, R2j)), d2 = mag(sub(R2i, R1j));
                    const double s1 = mag(sub(R1i, R1j)), s2 = mag(sub(R2i, R2j));
                    F[i].push_back(std::fabs((d1 + d2) - (s1 + s2)) / (4.0 * mag(Ai) / wideBy2));
                }
            }
        }

        std::cout << "Writing view factor matrix...\n";
        const std::string loc = (fs::path("constant") / regionDir).string();
        auto outerList = [&](auto&& appendOne) {
            std::string body = "\n" + std::to_string(nCoarse) + "\n(\n";
            for (std::size_t i = 0; i < static_cast<std::size_t>(nCoarse); ++i) {
                if (!v24) {
                    appendOne(body, i);
                    continue;
                }
                // v2412 writes a multi-line inner list with a newline before
                // it and one more after it.
                std::string one;
                appendOne(one, i);
                if (one.find('\n') + 1 < one.size())
                    body += "\n" + one + "\n";
                else
                    body += one;
            }
            return body + ")\n";
        };
        io::writeFileContents(
            (constDir / "F").string(),
            listListFile("scalarListList", loc, "F", wo,
                         outerList([&](std::string& b, std::size_t i) { appendInnerList(b, F[i], prec); })),
            false);

        if (writeViewFactors) {
            io::FieldData f;
            f.name = "viewFactorField";
            f.className = "volScalarField";
            f.nComponents = 1;
            f.internalUniform = true;
            f.internal = {0.0};
            std::vector<std::vector<double>> pv(nPatches);
            for (std::size_t p = 0; p < nPatches; ++p)
                pv[p].assign(static_cast<std::size_t>(mesh.patches[p].size), 0.0);
            std::size_t compact = 0;
            for (std::size_t p : vfPatches) {
                if (mesh.patches[p].size == 0) continue;
                const auto c2f = coarseToFine(p);
                for (label agg : patchFaceMap[p]) {
                    double sum = 0;
                    for (double x : F[compact]) sum += x;
                    for (label fine : c2f[static_cast<std::size_t>(agg)]) pv[p][static_cast<std::size_t>(fine)] = sum;
                    ++compact;
                }
            }
            for (std::size_t p = 0; p < nPatches; ++p) {
                io::PatchFieldData pd;
                pd.name = mesh.patches[p].name;
                const std::string& t = extras.patches[p].type;
                if (io::isConstraintPatchType(t)) {
                    pd.type = t;
                    pd.dict.setText("type", t);
                } else {
                    pd.type = "calculated";
                    pd.dict.setText("type", "calculated");
                    pd.hasValue = true;
                    pd.valueUniform = false;
                    pd.value = pv[p];
                }
                f.patches.push_back(std::move(pd));
            }
            const io::TimeDir td = io::startTimeDir(caseDir, control);
            fs::create_directories(root / td.name / regionDir);
            io::writeField((root / td.name / regionDir / "viewFactorField").string(), f,
                           (fs::path(td.name) / regionDir).string(), wo);
        }

        const std::string ffBody = outerList([&](std::string& b, std::size_t i) { appendInnerList(b, visible[i]); });
        io::writeFileContents((constDir / "globalFaceFaces").string(),
                              listListFile("labelListList", loc, "globalFaceFaces", wo, ffBody), false);
        if (!v24)
            io::writeFileContents((constDir / "visibleFaceFaces").string(),
                                  listListFile("labelListList", loc, "visibleFaceFaces", wo, ffBody), false);
        {
            std::vector<label> ident(static_cast<std::size_t>(nCoarse));
            for (std::size_t i = 0; i < ident.size(); ++i) ident[i] = static_cast<label>(i);
            std::string body;
            if (v24) {
                // v2412's mapDistribute layout: the sub and construct maps
                // as one-line lists, then three flags.
                std::string id = std::to_string(nCoarse) + "(";
                for (std::size_t i = 0; i < ident.size(); ++i) id += (i ? " " : "") + std::to_string(ident[i]);
                id += ")";
                // (v2606: no blank lines between the maps, the two flip
                // flags as words.)
                const bool v26 = io::esiVersion() >= 2606;
                const std::string gap = v26 ? "\n" : "\n\n";
                body = std::to_string(nCoarse) + gap + "1\n(\n" + id + "\n)" + gap + "1\n(\n" + id + "\n)\n" +
                       (v26 ? "n n 0" : "0 0 0") + "\n\n0()\n0()";
            } else {
                body = "\n" + std::to_string(nCoarse) + "\n1(";
                appendInnerList(body, ident);
                body += ")\n1(";
                appendInnerList(body, ident);
                body += ")\n0 0\n\n0()\n0()\n";
            }
            io::writeFileContents((constDir / "mapDist").string(),
                                  listListFile("mapDistribute", loc, "mapDist", wo, body), false);
        }
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela viewFactorsGen):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
