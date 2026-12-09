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
        const label maxDynListLength = dict.getOrDefault<label>("maxDynListLength", 100000);
        const io::ControlDict control = io::readControlDict(caseDir);
        const io::WriteOptions wo = control.writeOptions();
        if (wo.binary) io::refuse(kTool, "writeFormat binary");
        const int prec = wo.precision > 0 ? wo.precision : 6;

        const fs::path meshDir = constDir / "polyMesh";
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(meshDir.string(), &extras, false);
        const std::vector<PPoint> pts = readMeshPointsDouble(meshDir.string());
        const std::size_t nPatches = mesh.patches.size();
        const std::vector<std::vector<label>> finalAgglom = readLabelListListFile((constDir / "finalAgglom").string());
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
        std::vector<std::size_t> vfPatches;
        for (std::size_t p = 0; p < nPatches; ++p)
            if (mesh.patches[p].name == "viewFactorWall") vfPatches.push_back(p);
        for (std::size_t p = 0; p < nPatches; ++p) {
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
        for (std::size_t p : vfPatches) {
            if (mesh.patches[p].size == 0) continue;
            const auto c2f = coarseToFine(p);
            const label start = mesh.patches[p].start;
            for (label agg : patchFaceMap[p]) {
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

        std::vector<std::vector<label>> visible(static_cast<std::size_t>(nCoarse));
        for (std::size_t k = 0; k < rayStart.size(); ++k)
            visible[static_cast<std::size_t>(rayStart[k])].push_back(rayEnd[k]);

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
        if (nEmptyDirs == 0) {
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
            for (std::size_t i = 0; i < static_cast<std::size_t>(nCoarse); ++i) appendOne(body, i);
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
        io::writeFileContents((constDir / "visibleFaceFaces").string(),
                              listListFile("labelListList", loc, "visibleFaceFaces", wo, ffBody), false);
        {
            std::vector<label> ident(static_cast<std::size_t>(nCoarse));
            for (std::size_t i = 0; i < ident.size(); ++i) ident[i] = static_cast<label>(i);
            std::string body = "\n" + std::to_string(nCoarse) + "\n1(";
            appendInnerList(body, ident);
            body += ")\n1(";
            appendInnerList(body, ident);
            body += ")\n0 0\n\n0()\n0()\n";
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
