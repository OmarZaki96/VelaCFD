// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela extrude2DMesh`: OpenFOAM v1912's extrude2DMesh. A two-dimensional
// mesh (a polyMesh whose faces are all edges, "polyMesh2D", or the polygon
// surface ./MeshedSurface.obj, "MeshedSurface") is extruded into nLayers
// layers of cells with system/extrude2DMeshDict:
//  - MeshedSurface: the surface's polygons are the cells; its edges (in
//    PrimitivePatch numbering) the faces: an internal edge is owned by the
//    first of its faces that runs along it (PatchTools::edgeOwner), the
//    internal faces are ordered face by face by their higher neighbour, and
//    the open edges form patch "default" in the iteration order of
//    OpenFOAM's EdgeMap (an edge hashes its two labels, lower first);
//  - points: every layer 0..nLayers holds every 2-D point moved by the
//    extrude model (linearDirection, sector, wedge; the surface normal is
//    zero), in order;
//  - faces: the side faces of the internal then the patch faces, layer by
//    layer, as (f0 f1 f1' f0'); then the faces between layers and the back
//    (layer 0, reversed) and front faces, walking each cell's faces from
//    its first one; patches "front" and "back" of patchType are appended;
//  - polyTopoChange orders the faces (owner > neighbour is kept, as
//    OpenFOAM does), and the edge collapser's pass finds nothing to merge
//    (meshes with edges below 1e-4 of the smallest bounding-box span, such
//    as wedges touching the axis, are refused) but drops unused points;
//  - the mesh goes to start + deltaT, or with -overwrite to constant.
// Zones, existing front/back patches and other extrude models are refused.
#include "vela/utilities/extrude_2d_mesh.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

#include "field_files.hpp"
#include "meshed_surface_io.hpp"
#include "primitive_patch.hpp"
#include "topo_change.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/utilities/foam_hash.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

#ifdef VELA_SINGLE_PRECISION
int runExtrude2DMesh(const std::vector<std::string>& /*argv*/) {
    std::cerr << "--> VelaCFD FATAL ERROR (vela extrude2DMesh):\nunsupported [extrude2DMesh]: single-precision builds "
                 "(VELA_SINGLE_PRECISION)\n";
    return 2;
}
#else
namespace {

constexpr const char* kTool = "extrude2DMesh";

using D3 = std::array<double, 3>;

// Hash<label>(k, seed): lookup3 over the label's four bytes.
std::uint32_t hashLabel(label k, std::uint32_t seed) {
    const std::int32_t v = static_cast<std::int32_t>(k);
    std::string bytes(4, '\0');
    for (int i = 0; i < 4; ++i) bytes[static_cast<std::size_t>(i)] = static_cast<char>((v >> (8 * i)) & 0xff);
    return foamStringHash(bytes, seed);
}

std::uint32_t hashEdge(label a, label b) {
    if (a < b) return hashLabel(b, hashLabel(a, 0));
    return hashLabel(a, hashLabel(b, 0));
}

// Keys of an OpenFOAM EdgeMap (default capacity 128) in iteration order.
std::vector<std::array<label, 2> > edgeMapOrder(const std::vector<std::array<label, 2> >& inserted) {
    std::vector<std::vector<std::array<label, 2> > > table(128);
    std::size_t size = 0;
    auto bucket = [&](const std::array<label, 2>& e) { return hashEdge(e[0], e[1]) & (table.size() - 1); };
    for (const auto& e : inserted) {
        auto& ch = table[bucket(e)];
        ch.insert(ch.begin(), e);
        if (static_cast<double>(++size) / static_cast<double>(table.size()) > 0.8) {
            std::vector<std::vector<std::array<label, 2> > > old(table.size() * 2);
            old.swap(table);
            for (const auto& o : old)
                for (const auto& k : o) {
                    auto& to = table[bucket(k)];
                    to.insert(to.begin(), k);
                }
        }
    }
    std::vector<std::array<label, 2> > out;
    for (const auto& ch : table) out.insert(out.end(), ch.begin(), ch.end());
    return out;
}

// A token as OpenFOAM's Info prints it (precision 6).
std::string tokenText(const io::Token& t) {
    switch (t.type) {
        case io::Token::Type::Word:
            return t.text;
        case io::Token::Type::Label:
            return std::to_string(t.labelValue);
        case io::Token::Type::Scalar: {
            std::ostringstream os;
            os.precision(6);
            os << t.scalarValue;
            return os.str();
        }
        case io::Token::Type::Punctuation:
            if (t.punct == '(' || t.punct == ')') return std::string(1, t.punct);
            break;
        default:
            break;
    }
    io::refuse(kTool, "an extrude model coefficient that is not a word, number or list of numbers");
}

// dictionary operator<< of a coefficient dictionary of plain entries.
std::string coeffsText(const io::Dictionary& d) {
    std::string out = "\n{\n";
    for (const io::Entry* e : d.entries()) {
        if (e->isDict() || e->isPattern() || e->quoted())
            io::refuse(kTool, "a sub-dictionary or pattern in the extrude model coefficients");
        std::string line = "    " + e->keyword();
        line +=
            std::string(static_cast<std::size_t>(std::max<long>(1, 16 - static_cast<long>(e->keyword().size()))), ' ');
        const io::TokenList& tl = e->stream();
        for (std::size_t i = 0; i < tl.size(); ++i) line += (i ? " " : "") + tokenText(tl[i]);
        out += line + ";\n";
    }
    return out + "}\n";
}

D3 operator+(const D3& a, const D3& b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
D3 operator-(const D3& a, const D3& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
D3 operator*(double s, const D3& a) { return {s * a[0], s * a[1], s * a[2]}; }
double dot(const D3& a, const D3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
double mag(const D3& a) { return std::sqrt(dot(a, a)); }
D3 cross(const D3& a, const D3& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
// vector::normalise: divide by the magnitude when above ROOTVSMALL.
D3 normalised(D3 v) {
    const double m = mag(v);
    if (m > 1e-150) v = {v[0] / m, v[1] / m, v[2] / m};
    return v;
}

D3 readVector(const io::Dictionary& d, const std::string& key) {
    const auto v = d.get<std::vector<double> >(key);
    if (v.size() != 3) throw std::runtime_error("entry " + key + ": expected a vector");
    return {v[0], v[1], v[2]};
}

// The two-dimensional mesh: points, 2-point faces, owner/neighbour, patches.
struct Mesh2D {
    std::vector<D3> points;
    std::vector<std::array<label, 2> > faces;
    std::vector<label> owner, neighbour;
    label nCells = 0;
    std::vector<Patch> patches;
    std::vector<io::PatchInfo> infos;
};

Mesh2D fromSurface(const msurf::MeshedSurface& s) {
    std::vector<std::vector<label> > faces(s.faces.size());
    for (std::size_t f = 0; f < s.faces.size(); ++f) faces[f].assign(s.faces[f].begin(), s.faces[f].end());
    const PrimitivePatch pp(faces);
    const std::size_t nE = pp.edges.size();
    const label nInt = pp.nInternalEdges;
    for (std::size_t e = 0; e < nE; ++e) {
        const std::size_t n = pp.edgeFaces[e].size();
        if (static_cast<label>(e) < nInt ? n != 2 : n != 1)
            io::refuse(kTool, "a surface edge with " + std::to_string(n) + " faces (OpenFOAM aborts)");
    }
    auto runsAlong = [&](const std::vector<label>& f, label a, label b) {
        const auto it = std::find(f.begin(), f.end(), a);
        if (it == f.end()) return false;
        const auto nx = std::next(it) == f.end() ? f.begin() : std::next(it);
        return *nx == b;
    };
    // PatchTools::edgeOwner.
    std::vector<label> owner(nE, -1);
    for (std::size_t e = 0; e < nE; ++e) {
        const auto& ef = pp.edgeFaces[e];
        if (ef.size() == 1) {
            owner[e] = ef[0];
            continue;
        }
        for (label f : ef)
            if (runsAlong(pp.localFaces[static_cast<std::size_t>(f)], pp.edges[e][0], pp.edges[e][1])) {
                owner[e] = f;
                break;
            }
        if (owner[e] < 0) io::refuse(kTool, "an inconsistently oriented surface (OpenFOAM aborts)");
    }
    // flipFaceOrder: faces along the edge as the owner runs it.
    std::vector<std::array<label, 2> > f2(nE);
    for (std::size_t e = 0; e < nE; ++e) {
        const auto& ed = pp.edges[e];
        if (!runsAlong(pp.localFaces[static_cast<std::size_t>(owner[e])], ed[0], ed[1]))
            io::refuse(kTool, "a face flip in patchToPoly2DMesh (OpenFOAM prints uninitialised labels)");
        f2[e] = {pp.meshPoints[static_cast<std::size_t>(ed[0])], pp.meshPoints[static_cast<std::size_t>(ed[1])]};
    }
    std::vector<label> nbr(static_cast<std::size_t>(nInt), -1);
    for (label e = 0; e < nInt; ++e) {
        const auto& ef = pp.edgeFaces[static_cast<std::size_t>(e)];
        nbr[static_cast<std::size_t>(e)] = owner[static_cast<std::size_t>(e)] == ef[0] ? ef[1] : ef[0];
    }
    // internalFaceOrder.
    std::vector<label> oldToNew(nE, -1);
    label next = 0;
    for (std::size_t f = 0; f < pp.faceEdges.size(); ++f) {
        std::vector<std::pair<label, label> > nb;  // (neighbour face, edge)
        for (label e : pp.faceEdges[f]) {
            if (e >= nInt) continue;
            label other = nbr[static_cast<std::size_t>(e)];
            if (other == static_cast<label>(f)) other = owner[static_cast<std::size_t>(e)];
            if (static_cast<label>(f) < other) nb.emplace_back(other, e);
        }
        std::stable_sort(nb.begin(), nb.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        for (const auto& [o, e] : nb) oldToNew[static_cast<std::size_t>(e)] = next++;
    }
    Mesh2D m;
    m.points = s.points;
    m.nCells = static_cast<label>(s.faces.size());
    m.faces.assign(nE, {0, 0});
    m.owner.assign(nE, -1);
    m.neighbour.assign(static_cast<std::size_t>(nInt), -1);
    for (std::size_t e = 0; e < nE; ++e) {
        const label to = oldToNew[e] >= 0 ? oldToNew[e] : static_cast<label>(e);
        m.faces[static_cast<std::size_t>(to)] = f2[e];
        m.owner[static_cast<std::size_t>(to)] = owner[e];
        if (static_cast<label>(e) < nInt) m.neighbour[static_cast<std::size_t>(to)] = nbr[e];
    }
    // The open edges, in EdgeMap order, owned by their face.
    std::vector<std::array<label, 2> > open;
    for (std::size_t e = static_cast<std::size_t>(nInt); e < nE; ++e) open.push_back(pp.edges[e]);
    std::map<std::array<label, 2>, std::size_t> edgeIndex;
    for (std::size_t e = static_cast<std::size_t>(nInt); e < nE; ++e) edgeIndex[pp.edges[e]] = e;
    const auto order = edgeMapOrder(open);
    for (std::size_t i = 0; i < order.size(); ++i) {
        const std::size_t e = edgeIndex.at(order[i]);
        const std::size_t to = static_cast<std::size_t>(nInt) + i;
        m.faces[to] = {pp.meshPoints[static_cast<std::size_t>(order[i][0])],
                       pp.meshPoints[static_cast<std::size_t>(order[i][1])]};
        m.owner[to] = owner[e];
    }
    Patch p;
    p.name = "default";
    p.type = "patch";
    p.start = nInt;
    p.size = static_cast<label>(nE) - nInt;
    m.patches.push_back(p);
    io::PatchInfo info;
    info.name = "default";
    info.type = "patch";
    info.dict.setText("type", "patch");
    m.infos.push_back(info);
    return m;
}

}  // namespace

int runExtrude2DMesh(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    bool noOverwrite = false;
    bool overwrite = false;
    std::string format;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-noOverwrite") {
                noOverwrite = true;
            } else if (s == "-overwrite") {
                overwrite = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela extrude2DMesh [-case <dir>] [-overwrite] [-noOverwrite] "
                             "<polyMesh2D|MeshedSurface>\n"
                             "Extrude a two-dimensional mesh into a three-dimensional one "
                             "(system/extrude2DMeshDict), as OpenFOAM's extrude2DMesh does.\n";
                return 0;
            } else if (!s.empty() && s[0] != '-' && format.empty()) {
                format = s;
            } else {
                io::refuse(kTool, s + " is not supported yet");
            }
        }
        if (format.empty()) throw std::runtime_error("Wrong number of arguments, expected 1 found 0");
        if (format != "polyMesh2D" && format != "MeshedSurface")
            throw std::runtime_error(format + " is not in enumeration: 2 ( polyMesh2D MeshedSurface )");
        const fs::path root(caseDir);
        // OpenFOAM 13 overwrites by default; -noOverwrite writes the mesh to
        // the next time.
        if (io::isFoundationCase(caseDir))
            overwrite = !noOverwrite;
        else if (noOverwrite)
            io::refuse(kTool, "-noOverwrite outside OpenFOAM 13 cases");
        const io::ControlDict control = io::readControlDict(caseDir);
        io::WriteOptions wo = control.writeOptions();
        wo.pointsMinPrecision = 0;  // polyMesh::write at writePrecision
        const StartTime startT = startTimeOf(control, caseDir);
        const std::string startName = startT.name;
        std::error_code ec;
        for (const auto& e : fs::directory_iterator(root, ec)) {
            if (!e.is_directory()) continue;
            const std::string n = e.path().filename().string();
            if (n.rfind("processor", 0) == 0) io::refuse(kTool, "a decomposed case (" + n + ")");
            if (n == "constant" || n == "system") continue;
            if (fs::exists(e.path() / "polyMesh", ec)) io::refuse(kTool, "a mesh in time directory " + n);
        }
        std::cout << "Create time\n\n";
        printOptimisationSwitches(control, kTool);
        std::cout << "Extruding from " << format << " at time " << startName << "\n";

        io::ParseOptions po;
        po.caseDir = caseDir;
        const io::Dictionary dict = io::readDictionary((root / "system" / "extrude2DMeshDict").string(), po);
        const std::string model = dict.get<std::string>("extrudeModel");
        std::cout << "Selecting extrudeModel " << model << "\n";
        if (model != "linearDirection" && model != "sector" && model != "wedge")
            io::refuse(kTool, "extrudeModel " + model + " (linearDirection, sector and wedge are supported)");
        const std::string typeName = model == "wedge" ? "sector" : model;
        const io::Dictionary* coeffsPtr = dict.findDict(typeName + "Coeffs");
        if (!coeffsPtr) io::refuse(kTool, "extrude model coefficients outside " + typeName + "Coeffs");
        const io::Dictionary& coeffs = *coeffsPtr;
        label nLayers = dict.getOrDefault<label>("nLayers", 1);
        const double ratio = dict.getOrDefault<double>("expansionRatio", 1.0);
        std::cout << "Selected extrudeModel for " << typeName << " using coeffs " << coeffsText(coeffs) << "\n";
        if (nLayers < 1) io::refuse(kTool, "nLayers below 1");
        if (model == "wedge" && nLayers != 1)
            io::refuse(kTool, "a wedge with nLayers other than 1 (OpenFOAM warns and uses 1)");
        const std::string patchType = dict.get<std::string>("patchType");
        const std::set<std::string> grouped{"empty", "wedge", "symmetryPlane", "symmetry", "wall"};
        if (patchType != "patch" && !grouped.count(patchType))
            io::refuse(kTool, "patchType " + patchType + " (patch, wall, empty, wedge, symmetry, symmetryPlane)");
        auto sumThickness = [&](label layer) {
            if (std::abs(1.0 - ratio) < 1e-15) return static_cast<double>(layer) / static_cast<double>(nLayers);
            return (1.0 - std::pow(ratio, static_cast<double>(layer))) /
                   (1.0 - std::pow(ratio, static_cast<double>(nLayers)));
        };
        std::function<D3(const D3&, label)> movePoint;
        if (model == "linearDirection") {
            const D3 dir = normalised(readVector(coeffs, "direction"));
            const double t = coeffs.get<double>("thickness");
            if (t <= 0) throw std::runtime_error("thickness should be positive : " + std::to_string(t));
            movePoint = [=](const D3& p, label layer) { return p + (t * sumThickness(layer)) * dir; };
        } else {
            const D3 ref = coeffs.found("point") ? readVector(coeffs, "point") : readVector(coeffs, "axisPt");
            const D3 axis = normalised(readVector(coeffs, "axis"));
            const double angle = coeffs.get<double>("angle") * M_PI / 180.0;  // degToRad
            movePoint = [=](const D3& p, label layer) {
                double slice;
                if (nLayers == 1)
                    slice = layer == 0 ? -angle / 2.0 : angle / 2.0;
                else
                    slice = angle * sumThickness(layer);
                D3 d = p - ref;
                d = d - dot(axis, d) * axis;
                const double dMag = mag(d);
                const D3 edgePt = p - d;
                D3 r = edgePt;
                if (dMag > 1e-300) {
                    const D3 n = cross({d[0] / dMag, d[1] / dMag, d[2] / dMag}, axis);
                    const D3 add = std::cos(slice) * d - (std::sin(slice) * mag(d)) * n;
                    r = r + add;
                }
                return r;
            };
        }

        // The two-dimensional mesh.
        Mesh2D m;
        if (format == "MeshedSurface") {
            // Read from the working directory, as OpenFOAM does.
            const std::string in = "MeshedSurface.obj";
            if (!fs::exists(in)) throw std::runtime_error("Cannot read file \"" + in + "\"");
            m = fromSurface(msurf::readMeshedObj(io::readFileContents(in), in, kTool));
            std::cout << "Flipping face order if necessary.\nCalculating neighbours.\nConstructing patches.\n";
        } else {
            const std::string pmDir = io::polyMeshDir(caseDir);
            io::MeshExtras extras;
            const PolyMesh pm = io::readPolyMesh(pmDir, &extras, false);
            for (const auto* zl : {&extras.cellZones, &extras.faceZones, &extras.pointZones})
                for (const io::Zone& z : *zl) io::refuse(kTool, "a mesh with zones (zone " + z.name + ")");
            for (label f = 0; f < pm.nFaces(); ++f)
                if (pm.faceSize(f) != 2)
                    throw std::runtime_error("Face " + std::to_string(f) + " size " + std::to_string(pm.faceSize(f)) +
                                             " is not of size 2: mesh is not a valid two-dimensional mesh");
            for (const Patch& p : pm.patches)
                if (isCoupledPatchType(p.type) || p.type == "empty" || p.type == "wedge")
                    io::refuse(kTool, p.type + " patch " + p.name);
            const std::vector<PPoint> pts = readMeshPointsDouble(pmDir);
            m.points.assign(pts.begin(), pts.end());
            m.nCells = pm.nCells;
            for (label f = 0; f < pm.nFaces(); ++f) {
                const label* v = pm.face(f);
                m.faces.push_back({v[0], v[1]});
            }
            m.owner = pm.owner;
            m.neighbour = pm.neighbour;
            m.patches = pm.patches;
            m.infos = extras.patches;
        }
        for (const Patch& p : m.patches)
            if (p.name == "front" || p.name == "back") io::refuse(kTool, "an existing patch " + p.name);
        const label nP = static_cast<label>(m.points.size());
        const label nC = m.nCells;
        const label nF = static_cast<label>(m.faces.size());
        const label nInt = static_cast<label>(m.neighbour.size());
        const label frontPatch = static_cast<label>(m.patches.size()), backPatch = frontPatch + 1;
        std::cout << "Adding patch front at index " << frontPatch << " for front faces.\n\n";
        std::cout << "Adding patch back at index " << backPatch << " for back faces.\n\n";
        for (const char* nm : {"front", "back"}) {
            Patch p;
            p.name = nm;
            p.type = patchType;
            m.patches.push_back(p);
            io::PatchInfo info;
            info.name = nm;
            info.type = patchType;
            info.dict.setText("type", patchType);
            if (grouped.count(patchType)) info.dict.setText("inGroups", "1(" + patchType + ")");
            m.infos.push_back(info);
        }

        // Points, layer by layer.
        std::vector<D3> pts;
        pts.reserve(static_cast<std::size_t>(nP * (nLayers + 1)));
        for (label layer = 0; layer <= nLayers; ++layer) {
            for (const D3& p : m.points) pts.push_back(movePoint(p, layer));
            std::cout << "Added " << nP << " points to layer " << layer << "\n";
        }

        // Faces, in the order extrude2DMesh adds them.
        std::vector<TopoFace> faces;
        auto addFace = [&](std::vector<label> v, label own, label nei, label patch) {
            TopoFace t;
            t.v = std::move(v);
            t.own = own;
            t.nei = nei;
            t.patch = patch;
            t.master = static_cast<label>(faces.size());
            faces.push_back(std::move(t));
        };
        auto side = [&](label f, label layer) {
            const label c = layer * nP, n = c + nP;
            const auto& e = m.faces[static_cast<std::size_t>(f)];
            return std::vector<label>{e[0] + c, e[1] + c, e[1] + n, e[0] + n};
        };
        for (label layer = 0; layer < nLayers; ++layer)
            for (label f = 0; f < nInt; ++f)
                addFace(side(f, layer), m.owner[static_cast<std::size_t>(f)] + layer * nC,
                        m.neighbour[static_cast<std::size_t>(f)] + layer * nC, -1);
        for (std::size_t pi = 0; pi + 2 < m.patches.size(); ++pi)
            for (label layer = 0; layer < nLayers; ++layer)
                for (label f = m.patches[pi].start; f < m.patches[pi].start + m.patches[pi].size; ++f)
                    addFace(side(f, layer), m.owner[static_cast<std::size_t>(f)] + layer * nC, -1,
                            static_cast<label>(pi));
        // primitiveMesh::cells: owned faces, then neighboured ones.
        std::vector<std::vector<label> > cells(static_cast<std::size_t>(nC));
        for (label f = 0; f < nF; ++f)
            cells[static_cast<std::size_t>(m.owner[static_cast<std::size_t>(f)])].push_back(f);
        for (label f = 0; f < nInt; ++f)
            cells[static_cast<std::size_t>(m.neighbour[static_cast<std::size_t>(f)])].push_back(f);
        auto loopOf = [&](label c) {
            const auto& cf = cells[static_cast<std::size_t>(c)];
            if (cf.size() < 3) io::refuse(kTool, "a cell with fewer than three faces");
            std::vector<label> loop(cf.size());
            label nextFace = cf[0];
            const auto& f = m.faces[static_cast<std::size_t>(nextFace)];
            label nextPoint;
            if (m.owner[static_cast<std::size_t>(nextFace)] == c) {
                loop[0] = f[0];
                nextPoint = f[1];
            } else {
                loop[0] = f[1];
                nextPoint = f[0];
            }
            for (std::size_t i = 1; i < loop.size(); ++i) {
                loop[i] = nextPoint;
                for (label g : cf) {
                    if (g == nextFace) continue;
                    const auto& h = m.faces[static_cast<std::size_t>(g)];
                    if (h[0] == nextPoint) {
                        nextPoint = h[1];
                        nextFace = g;
                        break;
                    } else if (h[1] == nextPoint) {
                        nextPoint = h[0];
                        nextFace = g;
                        break;
                    }
                }
            }
            return loop;
        };
        for (label c = 0; c < nC; ++c) {
            std::vector<label> loop = loopOf(c);
            for (label layer = 0; layer + 1 < nLayers; ++layer) {
                for (label& v : loop) v += nP;
                addFace(loop, c + layer * nC, c + layer * nC + nC, -1);
            }
        }
        for (label c = 0; c < nC; ++c) {
            std::vector<label> loop = loopOf(c);
            std::vector<label> back{loop[0]};  // face::reverseFace
            for (std::size_t i = loop.size() - 1; i > 0; --i) back.push_back(loop[i]);
            addFace(back, c, -1, backPatch);
            for (label& v : loop) v += nP * nLayers;
            addFace(loop, c + (nLayers - 1) * nC, -1, frontPatch);
        }

        // polyTopoChange::changeMesh on the extruded cells and points.
        PolyMesh base;
        base.nCells = nC * nLayers;
        for (const D3& p : pts)
            base.points.push_back(
                Vec3{static_cast<scalar>(p[0]), static_cast<scalar>(p[1]), static_cast<scalar>(p[2])});
        base.patches = m.patches;
        TopoResult r = changeMesh(base, faces, std::vector<char>(static_cast<std::size_t>(base.nCells), 0),
                                  std::vector<char>(pts.size(), 0));

        // edgeCollapser: edges below 1e-4 of the smallest span would merge.
        D3 lo = pts[0], hi = pts[0];
        for (const D3& q : pts)
            for (int k = 0; k < 3; ++k) {
                lo[static_cast<std::size_t>(k)] =
                    std::min(lo[static_cast<std::size_t>(k)], q[static_cast<std::size_t>(k)]);
                hi[static_cast<std::size_t>(k)] =
                    std::max(hi[static_cast<std::size_t>(k)], q[static_cast<std::size_t>(k)]);
            }
        const double mergeDim = 1e-4 * std::min({hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]});
        std::set<std::pair<label, label> > edges;
        for (label f = 0; f < r.mesh.nFaces(); ++f) {
            const label* v = r.mesh.face(f);
            const label n = r.mesh.faceSize(f);
            for (label i = 0; i < n; ++i) {
                const label a = v[i], b = v[(i + 1) % n];
                edges.insert({std::min(a, b), std::max(a, b)});
            }
        }
        for (const auto& [a, b] : edges) {
            const label pa = r.pointMap[static_cast<std::size_t>(a)], pb = r.pointMap[static_cast<std::size_t>(b)];
            if (mag(pts[static_cast<std::size_t>(pa)] - pts[static_cast<std::size_t>(pb)]) < mergeDim)
                io::refuse(kTool, "edges shorter than 1e-4 of the mesh's smallest span (OpenFOAM collapses them)");
        }
        const label nPoints = static_cast<label>(r.mesh.points.size());
        std::cout << "            Uncollapsed edges = 0 / " << edges.size() << "\n    Number of points : " << nPoints
                  << "\n    Not visited      : 0\n    Not collapsed    : " << nPoints
                  << "\n    Collapsed        : 0\n\nCollapsing 0 cells\n";
        // The collapser's polyTopoChange drops points no face uses (keeping
        // the order); points are written from the exact (double) values.
        {
            std::vector<label> newIndex(r.mesh.points.size(), -1);
            for (label v : r.mesh.faceVertices) newIndex[static_cast<std::size_t>(v)] = 0;
            std::vector<Vec3> kept;
            for (std::size_t i = 0; i < newIndex.size(); ++i) {
                if (newIndex[i] < 0) continue;
                newIndex[i] = static_cast<label>(kept.size());
                const D3& q = pts[static_cast<std::size_t>(r.pointMap[i])];
                kept.push_back(Vec3{q[0], q[1], q[2]});
            }
            for (label& v : r.mesh.faceVertices) v = newIndex[static_cast<std::size_t>(v)];
            r.mesh.points = std::move(kept);
        }

        const std::string outTime =
            overwrite ? std::string("constant") : io::timeName(startT.value + control.deltaT, control);
        std::cout << "\nWriting extruded mesh to time = " << (overwrite ? startName : outTime) << "\n\n";
        const fs::path outDir = overwrite ? fs::path(io::polyMeshDir(caseDir)) : root / outTime / "polyMesh";
        const std::string location = overwrite ? "constant/polyMesh" : outTime + "/polyMesh";
        io::MeshExtras ox;
        ox.patches = m.infos;
        io::writePolyMesh(r.mesh, outDir.string(), wo, &ox, location);
        io::writeZones({}, (outDir / "cellZones").string(), "regIOobject", "cellLabels", wo, location);
        io::writeZones({}, (outDir / "faceZones").string(), "regIOobject", "faceLabels", wo, location);
        io::writeZones({}, (outDir / "pointZones").string(), "regIOobject", "pointLabels", wo, location);
        fs::remove_all(outDir / "sets", ec);  // topoSet::removeFiles
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela extrude2DMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}
#endif

}  // namespace vela::utilities
