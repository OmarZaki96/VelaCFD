// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela makeFaMesh`: OpenFOAM v1912's makeFaMesh. constant/faMesh/
// faMeshDefinition names the polyMesh patches whose faces form the
// finite-area mesh (`polyMeshPatches`) and the area patches
// (`boundary { <name> { type; ownerPolyPatch; neighbourPolyPatch; } }`):
//  - faceLabels: the faces of the listed patches, patch by patch in
//    ascending patch order;
//  - the faces form a PrimitivePatch (OpenFOAM edge numbering); each
//    boundary edge of it is given the first area patch (dictionary order)
//    whose owner/neighbour polyMesh patches are the patches of the two
//    boundary faces on that mesh edge (either order); edges without one go
//    to an extra `undefined` patch (type patch, ngbPolyPatchIndex -1);
//  - written: constant/faMesh/faceLabels and constant/faMesh/faBoundary
//    (area patches with edges only, in order: type, edgeLabels,
//    ngbPolyPatchIndex).
// system/faSchemes and system/faSolution must exist (faMesh reads them).
// Mesh edges with more than two boundary faces, -region and area patch
// types other than patch/symmetry/empty/wedge are refused.
//
// `vela checkFaMesh`: OpenFOAM v1912's checkFaMesh on that area mesh:
// point/edge/face counts of the faces in faceLabels, min/max face areas
// (face::mag), edge lengths (internal edges printed as OpenFOAM prints a
// dimensioned field minimum; all edges without those of empty patches)
// and componentwise min/max face unit normals.
#include "vela/utilities/make_fa_mesh.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#include "mesh_edges.hpp"
#include "primitive_patch.hpp"
#include "vela/io/case.hpp"
#include "vela/io/lexer.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "makeFaMesh";

struct FaPatch {
    std::string name, type;
    label own = -1, ngb = -1;
    std::vector<label> edges;
};

label findPatch(const PolyMesh& m, const std::string& name) {
    for (std::size_t i = 0; i < m.patches.size(); ++i)
        if (m.patches[i].name == name) return static_cast<label>(i);
    return -1;
}

// UList<label>::writeEntry in ASCII: "List<label> " before non-empty
// lists, short lists inline, else one entry per line.
std::string labelListEntry(const std::vector<label>& v, const io::WriteOptions& wo) {
    std::string s;
    if (!v.empty()) s += "List<label> ";
    if (wo.binary || v.size() <= 10) {
        std::vector<std::int32_t> w(v.begin(), v.end());
        io::appendLabelList(s, w.data(), w.size(), wo);
        if (!s.empty() && s.back() == '\n') s.pop_back();
        return s;
    }
    s += "\n" + std::to_string(v.size()) + "\n(\n";
    for (label x : v) s += std::to_string(x) + "\n";
    s += ")\n";
    return s;
}

std::string vecStr(const PPoint& v) {
    std::ostringstream s;
    s.precision(6);
    s << "(" << v[0] << " " << v[1] << " " << v[2] << ")";
    return s.str();
}

}  // namespace

int runCheckFaMesh(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela checkFaMesh [-case <dir>]\n"
                             "Print the statistics of the finite-area mesh (constant/faMesh), as\n"
                             "OpenFOAM's checkFaMesh does.\n";
                return 0;
            } else {
                io::refuse("checkFaMesh", "option " + s);
            }
        }
        const fs::path root(caseDir);
        const io::ControlDict control = io::readControlDict(caseDir);
        io::TimeDir start{control.startTime, io::timeName(control.startTime, control)};
        if (!io::listTimes(caseDir).empty()) start = io::startTimeDir(caseDir, control);
        std::ostream& os = std::cout;
        os.precision(6);
        os << "Create time\n\nCreate mesh for time = " << start.name << "\n\n";
        for (const io::TimeDir& t : io::listTimes(caseDir))
            if (t.value <= start.value && fs::exists(root / t.name / "polyMesh" / "faces"))
                io::refuse("checkFaMesh", "a mesh in time directory " + t.name);
        const PolyMesh mesh = io::readPolyMesh((root / "constant" / "polyMesh").string(), nullptr, false);
        for (const char* f : {"faSchemes", "faSolution"})
            if (!fs::exists(root / "system" / f))
                throw std::runtime_error(std::string("cannot find file \"") + (root / "system" / f).string() + "\"");
        if (!fs::exists(root / "constant" / "faMesh" / "faBoundary") &&
            !fs::exists(root / "constant" / "faMesh" / "faBoundary.gz"))
            throw std::runtime_error("cannot find file \"" + (root / "constant" / "faMesh" / "faBoundary").string() +
                                     "\"");
        std::vector<label> faceLabels;
        {
            std::string resolved;
            io::Lexer lx(io::readFileContents((root / "constant" / "faMesh" / "faceLabels").string(), &resolved),
                         resolved);
            io::FileHeader h;
            if (!io::readHeader(lx, h)) lx.error("missing FoamFile header");
            for (std::int64_t v : lx.readLabelList()) {
                if (v < 0 || v >= mesh.nFaces()) throw std::runtime_error("faceLabels: face out of range");
                faceLabels.push_back(static_cast<label>(v));
            }
        }
        // Edges of empty area patches (emptyFaPatchField has no values).
        std::vector<label> emptyEdges;
        {
            std::string resolved;
            io::Lexer lx(io::readFileContents((root / "constant" / "faMesh" / "faBoundary").string(), &resolved),
                         resolved);
            io::FileHeader h;
            if (!io::readHeader(lx, h)) lx.error("missing FoamFile header");
            if (h.format == "binary") io::refuse("checkFaMesh", "a binary faBoundary");
            io::Token t;
            if (!lx.next(t)) lx.error("unexpected end of file");
            if (t.type == io::Token::Type::Label && !lx.next(t)) lx.error("unexpected end of file");
            if (!(t.type == io::Token::Type::Punctuation && t.punct == '(')) lx.error("expected '('");
            for (;;) {
                if (!lx.next(t)) lx.error("unterminated list");
                if (t.type == io::Token::Type::Punctuation && t.punct == ')') break;
                const std::string name = t.text;
                io::Token open;
                if (!lx.next(open) || !(open.type == io::Token::Type::Punctuation && open.punct == '{'))
                    lx.error("expected '{' after '" + name + "'");
                io::Dictionary d(name);
                io::parseDictionaryBody(lx, d, io::ParseOptions{}, (root / "constant" / "faMesh").string(), '}');
                if (d.get<std::string>("type") != "empty") continue;
                std::vector<label> labels;
                const io::TokenList& ts = d.lookupStream("edgeLabels");
                for (const io::Token& k : ts) {
                    if (k.type == io::Token::Type::Compound && k.compound) {
                        if (!k.compound->isLabel) io::refuse("checkFaMesh", "edgeLabels that are not labels");
                        labels.insert(labels.end(), k.compound->labels.begin(), k.compound->labels.end());
                    }
                }
                if (labels.empty()) {
                    std::vector<std::int64_t> raw;
                    for (const io::Token& k : ts)
                        if (k.type == io::Token::Type::Label) raw.push_back(k.labelValue);
                    bool uniform = false;
                    for (const io::Token& k : ts)
                        uniform = uniform || (k.type == io::Token::Type::Punctuation && k.punct == '{');
                    if (uniform) io::refuse("checkFaMesh", "uniform edgeLabels lists");
                    for (std::size_t i = 1; i < raw.size(); ++i) labels.push_back(static_cast<label>(raw[i]));
                }
                emptyEdges.insert(emptyEdges.end(), labels.begin(), labels.end());
            }
        }
        std::vector<std::vector<label>> faces;
        for (label f : faceLabels) faces.emplace_back(mesh.face(f), mesh.face(f) + mesh.faceSize(f));
        const PrimitivePatch pp(faces);
        std::vector<char> isEmptyEdge(pp.edges.size(), 0);
        for (label e : emptyEdges) {
            if (e < 0 || static_cast<std::size_t>(e) >= pp.edges.size())
                throw std::runtime_error("faBoundary: edge label out of range");
            isEmptyEdge[static_cast<std::size_t>(e)] = 1;
        }
        std::vector<PPoint> lp(pp.nPoints());
        for (std::size_t i = 0; i < lp.size(); ++i) {
            const Vec3& q = mesh.points[static_cast<std::size_t>(pp.meshPoints[i])];
            lp[i] = {q.x, q.y, q.z};
        }
        const std::size_t nE = pp.edges.size(), nI = static_cast<std::size_t>(pp.nInternalEdges);
        if (faceLabels.empty() || nI == 0) io::refuse("checkFaMesh", "an area mesh without faces or internal edges");
        os << "Time = " << start.name << "\n\n";
        os << "Number of points: " << pp.nPoints() << "\nNumber of internal edges: " << nI
           << "\nNumber of edges: " << nE << "\nNumber of faces: " << faceLabels.size() << "\n\n";
        double sMin = 1e300, sMax = -1e300;
        PPoint nMin{1e300, 1e300, 1e300}, nMax{-1e300, -1e300, -1e300};
        for (const auto& f : pp.localFaces) {
            const PPoint a = faceAreaNormal(f, lp);
            const double m = std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
            sMin = std::min(sMin, m);
            sMax = std::max(sMax, m);
            const PPoint n = faceUnitNormal(f, lp);
            for (int k = 0; k < 3; ++k) {
                nMin[static_cast<std::size_t>(k)] =
                    std::min(nMin[static_cast<std::size_t>(k)], n[static_cast<std::size_t>(k)]);
                nMax[static_cast<std::size_t>(k)] =
                    std::max(nMax[static_cast<std::size_t>(k)], n[static_cast<std::size_t>(k)]);
            }
        }
        double iMin = 1e300, iMax = -1e300, aMin = 1e300, aMax = -1e300;
        for (std::size_t e = 0; e < nE; ++e) {
            const PPoint& a = lp[static_cast<std::size_t>(pp.edges[e][0])];
            const PPoint& b = lp[static_cast<std::size_t>(pp.edges[e][1])];
            const double d0 = b[0] - a[0], d1 = b[1] - a[1], d2 = b[2] - a[2];
            const double len = std::sqrt(d0 * d0 + d1 * d1 + d2 * d2);
            if (e < nI) {
                iMin = std::min(iMin, len);
                iMax = std::max(iMax, len);
            }
            if (isEmptyEdge[e]) continue;
            aMin = std::min(aMin, len);
            aMax = std::max(aMax, len);
        }
        os << "Face area:  min = " << sMin << " max = " << sMax
           << "\nInternal edge length: min = min(magLe) [0 1 0 0 0 0 0] " << iMin
           << "\n max = max(magLe) [0 1 0 0 0 0 0] " << iMax << "\nEdge length: min = " << aMin << "\n max = " << aMax
           << "\nFace area normals:  min = " << vecStr(nMin) << " max = " << vecStr(nMax) << "\n\n\nEnd\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela checkFaMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

int runMakeFaMesh(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela makeFaMesh [-case <dir>]\n"
                             "Make the finite-area mesh (constant/faMesh) from faMeshDefinition, as\n"
                             "OpenFOAM's makeFaMesh does.\n";
                return 0;
            } else {
                io::refuse(kTool, "option " + s);
            }
        }
        const fs::path root(caseDir);
        const io::ControlDict control = io::readControlDict(caseDir);
        io::WriteOptions wo = control.writeOptions();
        io::TimeDir start{control.startTime, io::timeName(control.startTime, control)};
        if (!io::listTimes(caseDir).empty()) start = io::startTimeDir(caseDir, control);
        std::ostream& os = std::cout;
        os << "Create time\n\nCreate mesh for time = " << start.name << "\n\n";
        for (const io::TimeDir& t : io::listTimes(caseDir))
            if (t.value <= start.value && fs::exists(root / t.name / "polyMesh" / "faces"))
                io::refuse(kTool, "a mesh in time directory " + t.name + " (faMesh is written to constant)");
        // No upper-triangular check: OpenFOAM reads such meshes (sphereTransport).
        const PolyMesh mesh = io::readPolyMesh((root / "constant" / "polyMesh").string(), nullptr, false);

        io::ParseOptions po;
        po.caseDir = caseDir;
        const io::Dictionary def = io::readDictionary((root / "constant" / "faMesh" / "faMeshDefinition").string(), po);
        const std::vector<std::string> polyPatches = def.get<std::vector<std::string>>("polyMeshPatches");
        const io::Dictionary& bnd = def.subDict("boundary");
        std::vector<FaPatch> fa;
        for (const io::Entry* e : bnd.entries()) {
            if (!e->isDict()) throw std::runtime_error("boundary entry " + e->keyword() + " is not a dictionary");
            const io::Dictionary& d = e->dict();
            FaPatch p;
            p.name = e->keyword();
            p.type = d.get<std::string>("type");
            if (p.type != "patch" && p.type != "symmetry" && p.type != "empty" && p.type != "wedge")
                io::refuse(kTool, "area patch type " + p.type);
            const std::string own = d.get<std::string>("ownerPolyPatch");
            p.own = findPatch(mesh, own);
            if (p.own < 0) throw std::runtime_error("neighbourPolyPatch " + own + " does not exist");
            const std::string nei = d.get<std::string>("neighbourPolyPatch");
            p.ngb = findPatch(mesh, nei);
            if (p.ngb < 0) throw std::runtime_error("neighbourPolyPatch " + nei + " does not exist");
            fa.push_back(p);
        }
        std::vector<label> ids;
        for (const std::string& n : polyPatches) {
            const label id = findPatch(mesh, n);
            if (id < 0) throw std::runtime_error("Patch " + n + " does not exist");
            ids.push_back(id);
        }
        std::sort(ids.begin(), ids.end());
        std::vector<label> faceLabels;
        for (label id : ids) {
            const Patch& p = mesh.patches[static_cast<std::size_t>(id)];
            for (label i = 0; i < p.size; ++i) faceLabels.push_back(p.start + i);
        }

        os << "Create faMesh ... ";
        for (const char* f : {"faSchemes", "faSolution"})
            if (!fs::exists(root / "system" / f))
                throw std::runtime_error(std::string("cannot find file \"") + (root / "system" / f).string() + "\"");
        std::vector<std::vector<label>> faces;
        for (label f : faceLabels) faces.emplace_back(mesh.face(f), mesh.face(f) + mesh.faceSize(f));
        const PrimitivePatch pp(faces);
        os << "Done\n";

        // Boundary faces per mesh edge (ascending faces).
        const MeshEdges me = meshEdges(mesh);
        std::unordered_map<std::uint64_t, label> edgeOf;
        for (std::size_t e = 0; e < me.edges.size(); ++e)
            edgeOf[edgeKey(me.edges[e][0], me.edges[e][1])] = static_cast<label>(e);
        std::vector<std::vector<label>> edgeBFaces(me.edges.size());
        for (label f = mesh.nInternalFaces(); f < mesh.nFaces(); ++f)
            for (label e : me.faceEdges[static_cast<std::size_t>(f)])
                edgeBFaces[static_cast<std::size_t>(e)].push_back(f);
        const std::size_t nE = pp.edges.size(), nI = static_cast<std::size_t>(pp.nInternalEdges);
        std::vector<label> bndPatch(nE - nI, -1);
        for (std::size_t e = nI; e < nE; ++e) {
            const label a = pp.meshPoints[static_cast<std::size_t>(pp.edges[e][0])];
            const label b = pp.meshPoints[static_cast<std::size_t>(pp.edges[e][1])];
            const auto it = edgeOf.find(edgeKey(a, b));
            if (it == edgeOf.end()) throw std::runtime_error("area edge without a mesh edge");
            const auto& bf = edgeBFaces[static_cast<std::size_t>(it->second)];
            if (bf.size() > 2) io::refuse(kTool, "a mesh edge with more than two boundary faces");
            label pid[2] = {-1, -1};
            for (std::size_t k = 0; k < bf.size(); ++k) pid[k] = mesh.whichPatch(bf[k]);
            for (std::size_t q = 0; q < fa.size(); ++q)
                if ((pid[0] == fa[q].own && pid[1] == fa[q].ngb) || (pid[1] == fa[q].own && pid[0] == fa[q].ngb)) {
                    bndPatch[e - nI] = static_cast<label>(q);
                    break;
                }
        }
        FaPatch undefined;
        undefined.name = "undefined";
        undefined.type = "patch";
        for (std::size_t i = 0; i < bndPatch.size(); ++i) {
            const label e = static_cast<label>(nI + i);
            if (bndPatch[i] >= 0)
                fa[static_cast<std::size_t>(bndPatch[i])].edges.push_back(e);
            else
                undefined.edges.push_back(e);
        }
        fa.push_back(undefined);

        os << "Add faPatches ... Done\nWrite finite area mesh ... \nEnd\n";
        const fs::path dir = root / "constant" / "faMesh";
        {
            std::string s = io::fileHeader("labelList", "constant/faMesh", "faceLabels", wo) + "\n";
            std::vector<std::int32_t> w(faceLabels.begin(), faceLabels.end());
            io::appendLabelList(s, w.data(), w.size(), wo);
            s += "\n\n" + io::fileFooter();
            io::writeFileContents((dir / "faceLabels").string(), s, wo.compress);
        }
        {
            std::size_t n = 0;
            for (const FaPatch& p : fa) n += p.edges.empty() ? 0 : 1;
            std::string s = io::fileHeader("faBoundaryMesh", "constant/faMesh", "faBoundary", wo);
            s += std::to_string(n) + "\n(\n";
            for (const FaPatch& p : fa) {
                if (p.edges.empty()) continue;
                s += "    " + p.name + "\n    {\n";
                std::string t = "        type";
                t.resize(24, ' ');
                s += t + p.type + ";\n";
                t = "        edgeLabels";
                t.resize(24, ' ');
                s += t + labelListEntry(p.edges, wo) + ";\n";
                s += "        ngbPolyPatchIndex " + std::to_string(p.ngb) + ";\n    }\n";
            }
            s += ")\n\n" + io::fileFooter();
            io::writeFileContents((dir / "faBoundary").string(), s, wo.compress);
        }
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela makeFaMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
