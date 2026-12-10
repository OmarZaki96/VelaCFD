// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#include "vela/fa/fa_mesh.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <stdexcept>

#include "../utilities/primitive_patch.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/values.hpp"
#include "vela/io/writer.hpp"

namespace fs = std::filesystem;

namespace vela::fa {

namespace {

[[noreturn]] void unsupported(const std::string& what) { throw std::runtime_error("finiteArea: unsupported: " + what); }

T33 frame(const P3& E, const P3& from, const P3& n, bool fromE) {
    P3 il = fromE ? E - from : from - E;
    il -= n * dot(n, il);
    il = il / mag(il);
    const P3 kl = n;
    const P3 jl = cross(kl, il);
    return tensorRows(il, jl, kl);
}

}  // namespace

FaMesh::FaMesh(const std::vector<P3>& meshPointCoords, const std::vector<std::vector<label>>& areaFaces,
               std::vector<label> labels, std::vector<FaPatch> bnd, bool emptyEdges)
    : faceLabels(std::move(labels)), patches(std::move(bnd)) {
    const utilities::PrimitivePatch pp(areaFaces);
    meshPoints = pp.meshPoints;
    points.resize(meshPoints.size());
    for (std::size_t i = 0; i < meshPoints.size(); ++i)
        points[i] = meshPointCoords[static_cast<std::size_t>(meshPoints[i])];
    faces = pp.localFaces;
    ppEdges = pp.edges;
    nPpInternalEdges = pp.nInternalEdges;
    nInternalEdges_ = pp.nInternalEdges;

    for (const FaPatch& p : patches) {
        if (p.type != "patch" && p.type != "symmetry" && p.type != "empty")
            unsupported("faPatch type " + p.type + " (patch " + p.name + ")");
        if (p.type == "empty" && p.size() > 0 && !emptyEdges) unsupported("empty faPatch " + p.name + " with edges");
    }
    // Edges: internal PrimitivePatch edges, then each patch's edges.
    const label nPp = static_cast<label>(ppEdges.size());
    std::vector<int> used(static_cast<std::size_t>(nPp), 0);
    for (label e = 0; e < nInternalEdges_; ++e) {
        edges.push_back(ppEdges[static_cast<std::size_t>(e)]);
        owner.push_back(pp.edgeFaces[static_cast<std::size_t>(e)][0]);
        neighbour.push_back(pp.edgeFaces[static_cast<std::size_t>(e)][1]);
    }
    for (FaPatch& p : patches) {
        p.start = static_cast<label>(edges.size());
        for (label e : p.edgeLabels) {
            if (e < nInternalEdges_ || e >= nPp)
                throw std::runtime_error("faBoundary: patch " + p.name + " lists edge " + std::to_string(e) +
                                         ", not a boundary edge of the area mesh");
            if (used[static_cast<std::size_t>(e)]++)
                throw std::runtime_error("faBoundary: edge " + std::to_string(e) + " is in more than one patch");
            edges.push_back(ppEdges[static_cast<std::size_t>(e)]);
            owner.push_back(pp.edgeFaces[static_cast<std::size_t>(e)][0]);
        }
    }
    if (static_cast<label>(edges.size()) != nPp)
        throw std::runtime_error("faBoundary: " + std::to_string(nPp - static_cast<label>(edges.size())) +
                                 " boundary edges of the area mesh are in no patch");
    for (const auto& ef : pp.edgeFaces)
        if (ef.size() > 2) unsupported("area mesh edges shared by more than two faces");

    pointFaces.assign(points.size(), {});
    for (std::size_t f = 0; f < faces.size(); ++f)
        for (label p : faces[f]) pointFaces[static_cast<std::size_t>(p)].push_back(static_cast<label>(f));

    calcPointNormals();
    calcGeometry();
}

label FaMesh::findPatch(const std::string& name) const {
    for (std::size_t i = 0; i < patches.size(); ++i)
        if (patches[i].name == name) return static_cast<label>(i);
    return -1;
}

void FaMesh::calcPointNormals() {
    const std::size_t np = points.size();
    pointNormals.assign(np, P3{0, 0, 0});
    std::vector<char> internal(np, 1);
    for (std::size_t e = static_cast<std::size_t>(nPpInternalEdges); e < ppEdges.size(); ++e) {
        internal[static_cast<std::size_t>(ppEdges[e][0])] = 0;
        internal[static_cast<std::size_t>(ppEdges[e][1])] = 0;
    }
    auto contribution = [&](std::size_t p, const P3& a, const P3& b) {
        const P3 d1 = a - points[p];
        const P3 d2 = b - points[p];
        const P3 c = cross(d1, d2);
        const P3 n = c / (mag(c) + kSmall);
        const double sinAlpha = mag(cross(d1, d2)) / (mag(d1) * mag(d2));
        const double w = sinAlpha / (mag(d1) * mag(d2));
        pointNormals[p] += w * n;
    };
    // Internal points first, then boundary points (independent sums).
    for (int pass = 0; pass < 2; ++pass) {
        for (std::size_t p = 0; p < np; ++p) {
            if ((pass == 0) != (internal[p] != 0)) continue;
            std::vector<std::vector<label>> ring;
            for (label f : pointFaces[p]) ring.push_back(faces[static_cast<std::size_t>(f)]);
            const utilities::PrimitivePatch cur(ring);
            const auto loops = cur.edgeLoops();
            if (loops.empty()) unsupported("area mesh point without a boundary loop around it");
            const std::vector<label>& loop = loops[0];
            if (pass == 0) {
                const std::size_t n = loop.size();
                for (std::size_t i = 0; i < n; ++i) {
                    const std::size_t j = i + 1 == n ? 0 : i + 1;
                    contribution(p, points[static_cast<std::size_t>(cur.meshPoints[static_cast<std::size_t>(loop[i])])],
                                 points[static_cast<std::size_t>(cur.meshPoints[static_cast<std::size_t>(loop[j])])]);
                }
            } else {
                std::vector<label> seq;
                long curLabel = -1;
                for (std::size_t i = 0; i < loop.size(); ++i) {
                    const label mp = cur.meshPoints[static_cast<std::size_t>(loop[i])];
                    if (mp == static_cast<label>(p))
                        curLabel = static_cast<long>(i);
                    else if (curLabel != -1)
                        seq.push_back(mp);
                }
                for (long i = 0; i < curLabel; ++i)
                    seq.push_back(cur.meshPoints[static_cast<std::size_t>(loop[static_cast<std::size_t>(i)])]);
                for (std::size_t i = 0; i + 1 < seq.size(); ++i)
                    contribution(p, points[static_cast<std::size_t>(seq[i])],
                                 points[static_cast<std::size_t>(seq[i + 1])]);
            }
        }
    }
    for (P3& n : pointNormals) n = n / mag(n);
}

void FaMesh::calcGeometry() {
    const std::size_t nf = faces.size(), ne = edges.size(), ni = static_cast<std::size_t>(nInternalEdges_);
    std::vector<utilities::PPoint> pts(points.begin(), points.end());
    S.resize(nf);
    Cf.resize(nf);
    Nf.resize(nf);
    for (std::size_t f = 0; f < nf; ++f) {
        const utilities::PPoint a = utilities::faceAreaNormal(faces[f], pts);
        S[f] = mag(P3(a));
        Cf[f] = utilities::faceCentreOf(faces[f], pts);
        Nf[f] = utilities::faceUnitNormal(faces[f], pts);
    }
    auto vec = [&](std::size_t e) {
        return points[static_cast<std::size_t>(edges[e][1])] - points[static_cast<std::size_t>(edges[e][0])];
    };
    Ce.resize(ne);
    magLe.resize(ne);
    Ne.resize(ne);
    for (std::size_t e = 0; e < ne; ++e) {
        const P3& a = points[static_cast<std::size_t>(edges[e][0])];
        const P3& b = points[static_cast<std::size_t>(edges[e][1])];
        Ce[e] = 0.5 * (a + b);
        magLe[e] = mag(vec(e));
        const P3 v = vec(e);
        const double s = mag(v);
        const P3 u = s < kRootVSmall ? P3{0, 0, 0} : v / s;
        P3 n =
            pointNormals[static_cast<std::size_t>(edges[e][0])] + pointNormals[static_cast<std::size_t>(edges[e][1])];
        n -= u * dot(u, n);
        Ne[e] = n;
    }
    for (std::size_t e = 0; e < ne; ++e) Ne[e] = Ne[e] / mag(Ne[e]);
    Le.resize(ne);
    for (std::size_t e = 0; e < ne; ++e) {
        P3 l = cross(vec(e), Ne[e]);
        l = l * -signOf(dot(l, Cf[static_cast<std::size_t>(owner[e])] - Ce[e]));
        l = l * (magLe[e] / mag(l));
        Le[e] = l;
    }

    // Skew correction vectors (v1912 edgeInterpolation; kept only when the
    // largest |skewCorr|/lPN reaches 0.1).
    {
        std::vector<P3> sc(ne, P3{0, 0, 0});
        double skewCoeff = 0;
        for (std::size_t e = 0; e < ni; ++e) {
            const P3& P = Cf[static_cast<std::size_t>(owner[e])];
            const P3& N = Cf[static_cast<std::size_t>(neighbour[e])];
            const P3& Sp = points[static_cast<std::size_t>(edges[e][0])];
            const P3 ev = vec(e);
            const double alpha =
                -(dot(cross(N - P, Sp - P), cross(N - P, ev))) / dot(cross(N - P, ev), cross(N - P, ev));
            const P3 E = Sp + alpha * ev;
            sc[e] = Ce[e] - E;
        }
        for (std::size_t e = 0; e < ni; ++e) {
            const double dPN = mag(Ce[e] - sc[e] - Cf[static_cast<std::size_t>(owner[e])]) +
                               mag(Cf[static_cast<std::size_t>(neighbour[e])] - Ce[e] + sc[e]);
            const double r = mag(sc[e]) / mag(dPN);
            if (e == 0 || r > skewCoeff) skewCoeff = r;
        }
        if (ni > 0 && skewCoeff >= 0.1) skewCorr = std::move(sc);
    }
    auto skewVec = [&](std::size_t e) { return skew() ? skewCorr[e] : P3{0, 0, 0}; };

    weights.assign(ne, 1.0);
    lPN.assign(ni, 0.0);
    deltaCoeffs.assign(ne, 0.0);
    for (std::size_t e = 0; e < ni; ++e) {
        const P3 sv = skewVec(e);
        const double lPE = mag(Ce[e] - sv - Cf[static_cast<std::size_t>(owner[e])]);
        const double lEN = mag(Cf[static_cast<std::size_t>(neighbour[e])] - Ce[e] + sv);
        weights[e] = lEN / (lPE + lEN);
        lPN[e] = lPE + lEN;
    }
    for (std::size_t e = 0; e < ni; ++e) {
        P3 edgeNormal = normalised(cross(Le[e], vec(e)));
        P3 unitDelta = Cf[static_cast<std::size_t>(neighbour[e])] - Cf[static_cast<std::size_t>(owner[e])];
        unitDelta -= edgeNormal * dot(edgeNormal, unitDelta);
        unitDelta = normalised(unitDelta);
        const P3 sv = skewVec(e);
        const double lPE = mag(Ce[e] - sv - Cf[static_cast<std::size_t>(owner[e])]);
        const double lEN = mag(Cf[static_cast<std::size_t>(neighbour[e])] - Ce[e] + sv);
        const double dPN = lPE + lEN;
        edgeNormal = normalised(Le[e]);
        deltaCoeffs[e] = 1.0 / std::max(dPN * dot(unitDelta, edgeNormal), 0.05 * dPN);
    }
    for (std::size_t e = ni; e < ne; ++e) {
        const P3 eN = Le[e] / magLe[e];
        const P3 delta = eN * dot(eN, Ce[e] - Cf[static_cast<std::size_t>(owner[e])]);
        deltaCoeffs[e] = 1.0 / dot(eN, delta);
    }

    // Non-orthogonal correction vectors (dropped when the largest
    // non-orthogonality is below 0.1 degree).
    {
        std::vector<P3> cv(ne, P3{0, 0, 0});
        double nonOrth = 0;
        for (std::size_t e = 0; e < ni; ++e) {
            P3 edgeNormal = normalised(cross(Le[e], vec(e)));
            P3 unitDelta = Cf[static_cast<std::size_t>(neighbour[e])] - Cf[static_cast<std::size_t>(owner[e])];
            unitDelta -= edgeNormal * dot(edgeNormal, unitDelta);
            unitDelta = normalised(unitDelta);
            edgeNormal = normalised(Le[e]);
            const double dc = 1.0 / dot(unitDelta, edgeNormal);
            cv[e] = edgeNormal - dc * unitDelta;
            double sinAlpha = dc * mag(cv[e]);
            sinAlpha = std::max(-1.0, std::min(sinAlpha, 1.0));
            const double a = std::asin(sinAlpha) * 180.0 / M_PI;
            if (e == 0 || a > nonOrth) nonOrth = a;
        }
        if (ni > 0 && !(nonOrth < 0.1)) corrVecs = std::move(cv);
    }

    transforms.assign(ne, {identity(), identity(), identity()});
    for (std::size_t e = 0; e < ne; ++e) {
        const P3 E = Ce[e] - skewVec(e);
        const std::size_t P = static_cast<std::size_t>(owner[e]);
        transforms[e][0] = frame(E, Cf[P], Ne[e], true);
        transforms[e][1] = frame(E, Cf[P], Nf[P], true);
        if (e < ni) {
            const std::size_t N = static_cast<std::size_t>(neighbour[e]);
            transforms[e][2] = frame(E, Cf[N], Nf[N], false);
        }
    }
}

std::vector<label> readFaceLabels(const std::string& path) { return io::readSetLabels(path); }

std::vector<FaPatch> readFaBoundary(const std::string& path) {
    std::vector<FaPatch> out;
    for (auto& [name, d] : io::readNamedDictListFile(path)) {
        FaPatch p;
        p.name = name;
        p.type = d.get<std::string>("type");
        p.edgeLabels = d.get<std::vector<label>>("edgeLabels");
        p.ngbPolyPatchIndex = d.get<label>("ngbPolyPatchIndex");
        out.push_back(std::move(p));
    }
    return out;
}

namespace {

// OpenFOAM's ASCII List<label> layout: "N(a b ..)" up to 10 entries, else
// "\nN\n(\na\nb\n)\n".
void appendLabels(std::string& out, const std::vector<label>& v) {
    if (v.size() <= 10) {
        out += std::to_string(v.size()) + "(";
        for (std::size_t i = 0; i < v.size(); ++i) out += (i ? " " : "") + std::to_string(v[i]);
        out += ")";
        return;
    }
    out += "\n" + std::to_string(v.size()) + "\n(\n";
    for (label x : v) out += std::to_string(x) + "\n";
    out += ")\n";
}

}  // namespace

void writeFaMeshFiles(const std::string& faMeshDir, const std::vector<label>& faceLabels,
                      const std::vector<FaPatch>& patches) {
    fs::create_directories(faMeshDir);
    const io::WriteOptions opts;
    std::string fl = io::fileHeader("labelList", "constant/faMesh", "faceLabels", opts);
    appendLabels(fl, faceLabels);
    fl += "\n\n// ************************************************************************* //\n";
    io::writeFileContents((fs::path(faMeshDir) / "faceLabels").string(), fl, false);

    std::string fb = io::fileHeader("faBoundaryMesh", "constant/faMesh", "faBoundary", opts);
    fb += std::to_string(patches.size()) + "\n(\n";
    for (const FaPatch& p : patches) {
        fb += "    " + p.name + "\n    {\n";
        fb += "        type            " + p.type + ";\n";
        fb += "        edgeLabels      List<label> ";
        appendLabels(fb, p.edgeLabels);
        fb += ";\n";
        fb += "        ngbPolyPatchIndex " + std::to_string(p.ngbPolyPatchIndex) + ";\n";
        fb += "    }\n";
    }
    fb += ")\n\n// ************************************************************************* //\n";
    io::writeFileContents((fs::path(faMeshDir) / "faBoundary").string(), fb, false);
}

FaMesh FaMesh::read(const std::string& caseDir, bool emptyEdges) {
    const std::string polyDir = io::polyMeshDir(caseDir);
    const PolyMesh mesh = io::readPolyMesh(polyDir, nullptr, false);
    const auto pts = utilities::readMeshPointsDouble(polyDir);
    const fs::path faDir = fs::path(caseDir) / "constant" / "faMesh";
    if (!fs::exists(faDir / "faceLabels"))
        throw std::runtime_error("finiteArea: " + (faDir / "faceLabels").string() + " not found (run makeFaMesh)");
    std::vector<label> labels = readFaceLabels((faDir / "faceLabels").string());
    std::vector<FaPatch> patches = readFaBoundary((faDir / "faBoundary").string());
    std::vector<std::vector<label>> faces;
    faces.reserve(labels.size());
    for (label f : labels) {
        if (f < mesh.nInternalFaces() || f >= mesh.nFaces())
            throw std::runtime_error("faceLabels: face " + std::to_string(f) + " is not a boundary face");
        faces.emplace_back(mesh.face(f), mesh.face(f) + mesh.faceSize(f));
    }
    std::vector<P3> p3(pts.begin(), pts.end());
    return FaMesh(p3, faces, std::move(labels), std::move(patches), emptyEdges);
}

}  // namespace vela::fa
