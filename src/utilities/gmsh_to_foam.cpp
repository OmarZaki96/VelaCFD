// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela gmshToFoam <file.msh>`: OpenFOAM v1912's gmshToFoam. Reads an
// ASCII Gmsh mesh (format 1, 2 or 4.1) and writes constant/polyMesh:
//  - nodes in file order (format 4: stored at node tag - 1, numbered in
//    file order, as v1912 does);
//  - 3-D elements (tet 4, pyramid 7, prism 6, hex 5) become cells, each in
//    the cellZone of its physical volume; prisms and hexes found inside out
//    (a face whose normal points at the cell centre) are flipped unless
//    -keepOrientation (v1912 flips a prism by swapping only its bottom
//    triangle's last two points);
//  - 2-D elements (tri 2, quad 3) of each physical surface become a patch,
//    in order of first appearance. The mesh is first built with every
//    outside face in "defaultFaces"; each 2-D element then moves the
//    outside face that uses its vertices (searched from its first point)
//    into its patch, or, when only an internal face matches, goes into the
//    faceZone of the same index (flipped); "defaultFaces" is dropped when
//    it ends up empty. Patches keep v1912's empty ones and physicalType;
//  - names from $PhysicalNames (patch<i>, cellZone_<i>, faceZone_<i>
//    otherwise); a cellSet and faceSet per zone; points at 10 digits at
//    least.
#include "vela/utilities/gmsh_to_foam.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"
#include "vela/utilities/shape_mesh.hpp"

namespace fs = std::filesystem;

namespace vela::utilities {

namespace {

constexpr int kLine = 1, kTri = 2, kQuad = 3, kTet = 4, kHex = 5, kPrism = 6, kPyr = 7;

struct Reader {
    std::ifstream in;
    long lineNo = 0;
    bool getLine(std::string& s) {
        if (!std::getline(in, s)) return false;
        ++lineNo;
        if (!s.empty() && s.back() == '\r') s.pop_back();
        return true;
    }
    std::string need(const std::string& what) {
        std::string s;
        if (!getLine(s)) throw std::runtime_error("gmshToFoam: unexpected end of file reading " + what);
        return s;
    }
    [[noreturn]] void fail(const std::string& msg) const {
        throw std::runtime_error("gmshToFoam: " + msg + " (line " + std::to_string(lineNo) + ")");
    }
};

std::string firstWord(const std::string& line) {
    std::istringstream is(line);
    std::string w;
    is >> w;
    return w;
}

template <class T>
T readNum(std::istringstream& is, const Reader& r, const char* what) {
    T v{};
    if (!(is >> v)) r.fail(std::string("could not read ") + what);
    return v;
}

// word::validate: drop whitespace, quotes, '/', ';', '{' and '}'.
std::string validWord(const std::string& s) {
    std::string o;
    for (char c : s)
        if (!std::isspace(static_cast<unsigned char>(c)) && c != '"' && c != '\'' && c != '/' && c != ';' && c != '{' &&
            c != '}')
            o += c;
    return o;
}

// An OpenFOAM string token: "..." with backslash escapes.
std::string readQuoted(std::istringstream& is, const Reader& r) {
    char c;
    if (!(is >> c) || c != '"') r.fail("expected a quoted physical name");
    std::string s;
    bool esc = false;
    while (is.get(c)) {
        if (esc) {
            if (c != '"' && c != '\\') s += '\\';
            s += c;
            esc = false;
        } else if (c == '\\') {
            esc = true;
        } else if (c == '"') {
            return s;
        } else {
            s += c;
        }
    }
    r.fail("unterminated physical name");
}

struct Gmsh {
    double version = 1;
    bool keepOrientation = false;
    std::vector<Vec3> points;
    std::map<label, label> mshToFoam;
    std::vector<CellShape> cells;
    std::vector<label> patchToPhys;
    std::vector<std::vector<std::vector<label>>> patchFaces;
    std::map<label, label> physToPatch, physToZone;
    std::vector<label> zoneToPhys;
    std::vector<std::vector<label>> zoneCells;
    std::map<label, std::string> physicalNames;
    std::map<label, label> surfToPhys, volToPhys;

    label renumber(label l, const Reader& r) const {
        auto it = mshToFoam.find(l);
        if (it == mshToFoam.end()) r.fail("node " + std::to_string(l) + " not found");
        return it->second;
    }

    void addFace(label regPhys, std::vector<label> f) {
        auto it = physToPatch.find(regPhys);
        label p;
        if (it != physToPatch.end()) {
            p = it->second;
        } else {
            p = static_cast<label>(patchFaces.size());
            patchFaces.emplace_back();
            patchToPhys.push_back(regPhys);
            std::cout << "Mapping region " << regPhys << " to Foam patch " << p << "\n";
            physToPatch[regPhys] = p;
        }
        patchFaces[static_cast<std::size_t>(p)].push_back(std::move(f));
    }

    void storeCellInZone(label regPhys, label celli) {
        auto it = physToZone.find(regPhys);
        if (it != physToZone.end()) {
            zoneCells[static_cast<std::size_t>(it->second)].push_back(celli);
            return;
        }
        const label z = static_cast<label>(zoneCells.size());
        zoneCells.emplace_back(1, celli);
        zoneToPhys.push_back(regPhys);
        std::cout << "Mapping region " << regPhys << " to Foam cellZone " << z << "\n";
        physToZone[regPhys] = z;
    }

    // correctOrientation: no face of the shape may point at its centre.
    bool correctOrientation(const CellShape& c) const {
        const Vec3 cc = shapeCentre(c, points);
        for (const auto& f : shapeFaces(c))
            if (dot(points[static_cast<std::size_t>(f[0])] - cc, faceAreaNormal(f, points)) < 0) return false;
        return true;
    }

    void addCell(int type, label regPhys, std::vector<label> v) {
        const label celli = static_cast<label>(cells.size());
        storeCellInZone(regPhys, celli);
        CellShape c;
        c.model = type == kTet     ? CellModel::tet
                  : type == kPyr   ? CellModel::pyr
                  : type == kPrism ? CellModel::prism
                                   : CellModel::hex;
        c.v = std::move(v);
        if (!keepOrientation && (type == kPrism || type == kHex) && !correctOrientation(c)) {
            std::vector<label> o = c.v;
            if (type == kPrism) {
                std::cout << "Inverting prism " << celli << "\n";
                c.v = {o[0], o[2], o[1], o[3], o[4], o[5]};
            } else {
                std::cout << "Inverting hex " << celli << "\n";
                c.v = {o[4], o[5], o[6], o[7], o[0], o[1], o[2], o[3]};
            }
        }
        cells.push_back(std::move(c));
    }

    static int nodesOf(int type) {
        switch (type) {
            case kLine:
                return 2;
            case kTri:
                return 3;
            case kQuad:
                return 4;
            case kTet:
                return 4;
            case kPyr:
                return 5;
            case kPrism:
                return 6;
            case kHex:
                return 8;
            default:
                return -1;
        }
    }

    // One element: its nodes from `is` (the tags already read).
    void element(int type, label regPhys, std::istringstream& is, const Reader& r) {
        const int n = nodesOf(type);
        std::vector<label> v(static_cast<std::size_t>(n));
        for (int i = 0; i < n; ++i) v[static_cast<std::size_t>(i)] = readNum<label>(is, r, "element node");
        if (type == kLine) return;
        for (label& x : v) x = renumber(x, r);
        if (type == kTri || type == kQuad)
            addFace(regPhys, std::move(v));
        else
            addCell(type, regPhys, std::move(v));
    }
};

void readMeshFormat(Reader& r, Gmsh& g) {
    std::istringstream is(r.need("$MeshFormat"));
    g.version = readNum<double>(is, r, "format version");
    const int ascii = readNum<int>(is, r, "file type");
    std::cout << "Read format version " << g.version << "  ascii " << ascii << "\n";
    if (ascii != 0) io::refuse("gmshToFoam", "binary .msh files (OpenFOAM's gmshToFoam reads ASCII only)");
    if (firstWord(r.need("$EndMeshFormat")) != "$EndMeshFormat") r.fail("did not find $EndMeshFormat");
}

void readPhysicalNames(Reader& r, Gmsh& g) {
    std::istringstream h(r.need("$PhysicalNames"));
    const label n = readNum<label>(h, r, "number of physical names");
    for (label i = 0; i < n; ++i) {
        const std::string line = r.need("$PhysicalNames");
        const auto nSpaces = std::count(line.begin(), line.end(), ' ');
        std::istringstream is(line);
        label region;
        if (nSpaces == 1) {
            region = readNum<label>(is, r, "physical region");
        } else if (nSpaces == 2) {
            (void)readNum<label>(is, r, "physical dimension");
            region = readNum<label>(is, r, "physical region");
        } else {
            continue;  // v1912 skips names with spaces
        }
        g.physicalNames[region] = validWord(readQuoted(is, r));
    }
    if (firstWord(r.need("$EndPhysicalNames")) != "$EndPhysicalNames") r.fail("did not find $EndPhysicalNames");
}

void readEntities(Reader& r, Gmsh& g) {
    std::istringstream h(r.need("$Entities"));
    const label nPoints = readNum<label>(h, r, "entity counts");
    const label nCurves = readNum<label>(h, r, "entity counts");
    const label nSurfaces = readNum<label>(h, r, "entity counts");
    const label nVolumes = readNum<label>(h, r, "entity counts");
    for (label i = 0; i < nPoints + nCurves; ++i) r.need("$Entities");
    auto group = [&](std::map<label, label>& m, const char* kind) {
        std::istringstream is(r.need("$Entities"));
        const label id = readNum<label>(is, r, "entity tag");
        for (int j = 0; j < 6; ++j) (void)readNum<double>(is, r, "bounding box");
        const label nTags = readNum<label>(is, r, "number of physical tags");
        if (nTags > 1) r.fail(std::string("cannot interpret multiple physical ") + kind + " of one entity");
        // With no physical tag v1912 reads the next number (the count of
        // bounding entities) as the physical id.
        m[id] = readNum<label>(is, r, "physical tag");
    };
    for (label i = 0; i < nSurfaces; ++i) group(g.surfToPhys, "surfaces");
    for (label i = 0; i < nVolumes; ++i) group(g.volToPhys, "volumes");
    if (firstWord(r.need("$EndEntities")) != "$EndEntities") r.fail("did not find $EndEntities");
}

void endNodes(Reader& r) {
    const std::string t = firstWord(r.need("$EndNodes"));
    if (t != "$ENDNOD" && t != "$EndNodes") r.fail("did not find $ENDNOD tag");
}

void readNodes(Reader& r, Gmsh& g) {
    std::istringstream h(r.need("$Nodes"));
    if (g.version < 4.0) {
        const label n = readNum<label>(h, r, "number of nodes");
        g.points.resize(static_cast<std::size_t>(n));
        for (label i = 0; i < n; ++i) {
            std::istringstream is(r.need("$Nodes"));
            const label tag = readNum<label>(is, r, "node tag");
            Vec3& p = g.points[static_cast<std::size_t>(i)];
            p.x = readNum<double>(is, r, "x");
            p.y = readNum<double>(is, r, "y");
            p.z = readNum<double>(is, r, "z");
            g.mshToFoam[tag] = i;
        }
    } else {
        const label nEntities = readNum<label>(h, r, "number of node blocks");
        const label n = readNum<label>(h, r, "number of nodes");
        g.points.resize(static_cast<std::size_t>(n));
        label pointi = 0;
        for (label e = 0; e < nEntities; ++e) {
            std::istringstream is(r.need("$Nodes"));
            (void)readNum<label>(is, r, "entity dimension");
            (void)readNum<label>(is, r, "entity tag");
            (void)readNum<label>(is, r, "parametric flag");
            const label nNodes = readNum<label>(is, r, "number of nodes");
            std::vector<label> ids(static_cast<std::size_t>(nNodes));
            for (label k = 0; k < nNodes; ++k) {
                std::istringstream ls(r.need("$Nodes"));
                ids[static_cast<std::size_t>(k)] = readNum<label>(ls, r, "node tag");
            }
            for (label k = 0; k < nNodes; ++k) {
                std::istringstream ls(r.need("$Nodes"));
                const label tag = ids[static_cast<std::size_t>(k)];
                if (tag < 1 || tag > n)
                    io::refuse("gmshToFoam",
                               "node tags beyond the node count (OpenFOAM v1912 stores node t at "
                               "point t-1)");
                Vec3& p = g.points[static_cast<std::size_t>(tag - 1)];
                p.x = readNum<double>(ls, r, "x");
                p.y = readNum<double>(ls, r, "y");
                p.z = readNum<double>(ls, r, "z");
                g.mshToFoam[tag] = pointi++;
            }
        }
    }
    std::cout << "Vertices read: " << g.mshToFoam.size() << "\n";
    endNodes(r);
}

void readElements(Reader& r, Gmsh& g) {
    std::istringstream h(r.need("$Elements"));
    if (g.version < 4.0) {
        const label n = readNum<label>(h, r, "number of elements");
        for (label i = 0; i < n; ++i) {
            std::istringstream is(r.need("$Elements"));
            (void)readNum<label>(is, r, "element number");
            const int type = readNum<int>(is, r, "element type");
            label regPhys = 0;
            if (g.version >= 2) {
                const label nTags = readNum<label>(is, r, "number of tags");
                if (nTags <= 0)
                    io::refuse("gmshToFoam", "elements without tags (OpenFOAM v1912 leaves their region undefined)");
                regPhys = readNum<label>(is, r, "physical tag");
                for (label k = 1; k < nTags; ++k) (void)readNum<label>(is, r, "tag");
            } else {
                regPhys = readNum<label>(is, r, "physical region");
                (void)readNum<label>(is, r, "elementary region");
                (void)readNum<label>(is, r, "number of nodes");
            }
            if (Gmsh::nodesOf(type) < 0) {
                std::cout << "Unhandled element " << type << " at line " << r.lineNo << "\n";
                continue;
            }
            g.element(type, regPhys, is, r);
        }
    } else {
        const label nEntities = readNum<label>(h, r, "number of element blocks");
        for (label e = 0; e < nEntities; ++e) {
            std::istringstream is(r.need("$Elements"));
            const label dim = readNum<label>(is, r, "entity dimension");
            const label id = readNum<label>(is, r, "entity tag");
            const int type = readNum<int>(is, r, "element type");
            const label nElem = readNum<label>(is, r, "number of elements");
            label regPhys = 0;
            if (dim == 2 || dim == 3) {
                const auto& m = dim == 2 ? g.surfToPhys : g.volToPhys;
                auto it = m.find(id);
                if (it == m.end()) r.fail("entity " + std::to_string(id) + " not in $Entities");
                regPhys = it->second;
            }
            if (Gmsh::nodesOf(type) < 0)
                io::refuse("gmshToFoam",
                           "element type " + std::to_string(type) +
                               " (higher-order or point elements): OpenFOAM v1912 does not skip their lines and "
                               "misreads the rest of the file");
            for (label k = 0; k < nElem; ++k) {
                std::istringstream ls(r.need("$Elements"));
                (void)readNum<label>(ls, r, "element tag");
                g.element(type, regPhys, ls, r);
            }
        }
    }
    const std::string t = firstWord(r.need("$EndElements"));
    if (t != "$ENDELM" && t != "$EndElements") r.fail("did not find $ENDELM tag");
    if (g.cells.empty())
        throw std::runtime_error(
            "gmshToFoam: no cells read (hex=5, prism=6, pyramid=7, tet=4); perhaps the 3-D "
            "elements were not exported?");
    std::cout << "Cells:\n    total: " << g.cells.size() << "\n\n";
}

bool skipSection(Reader& r) {
    std::string line;
    do {
        if (!r.getLine(line)) return false;
    } while (line.size() < 4 || line.substr(0, 4) != "$End");
    return true;
}

void writeSet(const fs::path& dir, const char* cls, const std::string& name, std::vector<label> labels,
              io::WriteOptions o) {
    o.binary = false;
    std::sort(labels.begin(), labels.end());
    labels.erase(std::unique(labels.begin(), labels.end()), labels.end());
    std::error_code ec;
    fs::create_directories(dir, ec);
    std::string s = io::fileHeader(cls, "constant/polyMesh/sets", name, o);
    io::appendLabelList(s, labels.data(), labels.size(), o);
    s += io::fileFooter();
    io::writeFileContents((dir / name).string(), s, false);
}

}  // namespace

int runGmshToFoam(const std::vector<std::string>& argv) {
    std::string caseDir = ".", mshFile, region;
    bool keepOrientation = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-region" && i + 1 < argv.size()) {
                region = argv[++i];
            } else if (s == "-keepOrientation") {
                keepOrientation = true;
            } else if (s == "-help" || s == "--help") {
                std::cout << "Usage: vela gmshToFoam [-case dir] [-region name] [-keepOrientation] <file.msh>\n"
                             "Convert an ASCII Gmsh .msh file into constant/polyMesh, as OpenFOAM's gmshToFoam does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse("gmshToFoam", "option " + s);
            } else if (mshFile.empty()) {
                mshFile = s;
            } else {
                throw std::runtime_error("gmshToFoam: more than one .msh file given");
            }
        }
        if (mshFile.empty()) throw std::runtime_error("gmshToFoam: no .msh file given");
        // OpenFOAM resolves a relative file name from the working directory.
        Reader r;
        r.in.open(mshFile);
        if (!r.in) throw std::runtime_error("gmshToFoam: cannot open " + mshFile);
        const io::ControlDict control = io::readControlDict(caseDir);

        Gmsh g;
        g.keepOrientation = keepOrientation;
        std::string line;
        while (r.getLine(line)) {
            if (line.empty()) break;  // v1912 stops at the first empty line
            const std::string tag = firstWord(line);
            if (tag == "$MeshFormat") {
                readMeshFormat(r, g);
            } else if (tag == "$PhysicalNames") {
                readPhysicalNames(r, g);
            } else if (tag == "$Entities") {
                readEntities(r, g);
            } else if (tag == "$NOD" || tag == "$Nodes") {
                readNodes(r, g);
            } else if (tag == "$ELM" || tag == "$Elements") {
                readElements(r, g);
            } else {
                std::cout << "Skipping tag " << tag << " at line " << r.lineNo << "\n";
                if (!skipSection(r)) break;
            }
        }
        if (g.cells.empty()) throw std::runtime_error("gmshToFoam: no cells read from " + mshFile);

        // Stage 1: every outside face in defaultFaces, the named patches
        // empty.
        std::vector<ShapePatch> sp(g.patchFaces.size());
        for (std::size_t p = 0; p < sp.size(); ++p) {
            auto it = g.physicalNames.find(g.patchToPhys[p]);
            sp[p].name = it != g.physicalNames.end() ? it->second : "patch" + std::to_string(p);
            sp[p].type = "patch";
            sp[p].physicalType = "patch";
            std::cout << "Patch " << p << " gets name " << sp[p].name << "\n";
        }
        io::MeshExtras extras;
        PolyMesh mesh = shapeMesh(g.points, g.cells, sp, "defaultFaces", "patch", &extras);
        if (mesh.patches.size() != sp.size() + 1) throw std::runtime_error("gmshToFoam: the mesh has no outside faces");
        const Patch& def = mesh.patches.back();

        // Stage 2: repatch.
        const label nFaces = mesh.nFaces(), nInt = mesh.nInternalFaces();
        std::vector<label> facePatch(static_cast<std::size_t>(nFaces), -1);
        for (label f = def.start; f < def.start + def.size; ++f)
            facePatch[static_cast<std::size_t>(f)] = static_cast<label>(sp.size());
        // pointFaces of the outside patch and of the whole mesh, ascending.
        std::vector<std::vector<label>> ppPointFaces(mesh.points.size()), pointFaces(mesh.points.size());
        for (label f = 0; f < nFaces; ++f)
            for (label k = 0; k < mesh.faceSize(f); ++k) {
                const auto v = static_cast<std::size_t>(mesh.face(f)[k]);
                pointFaces[v].push_back(f);
                if (f >= def.start) ppPointFaces[v].push_back(f);
            }
        auto matches = [&](label f, const std::vector<label>& meshF) {
            std::size_t nMatched = 0;
            for (label k = 0; k < mesh.faceSize(f); ++k)
                if (std::find(meshF.begin(), meshF.end(), mesh.face(f)[k]) != meshF.end()) ++nMatched;
            return nMatched == meshF.size();
        };
        std::vector<std::vector<label>> zoneFaces(sp.size());
        for (std::size_t p = 0; p < g.patchFaces.size(); ++p) {
            std::cout << "Finding faces of patch " << p << "\n";
            for (const auto& f : g.patchFaces[p]) {
                label found = -1;
                const auto& ppf = ppPointFaces[static_cast<std::size_t>(f[0])];
                if (ppf.empty())
                    std::cout << "--> Warning: not using gmsh face since zero vertex is not on boundary of polyMesh\n";
                for (label mf : ppf)
                    if (matches(mf, f)) {
                        found = mf;
                        break;
                    }
                if (found >= 0) {
                    facePatch[static_cast<std::size_t>(found)] = static_cast<label>(p);
                    continue;
                }
                for (label mf : pointFaces[static_cast<std::size_t>(f[0])])
                    if (matches(mf, f)) {
                        found = mf;
                        break;
                    }
                if (found >= 0)
                    zoneFaces[p].push_back(found);
                else
                    std::cout << "--> Warning: could not match a gmsh face to any interior or exterior face\n";
            }
        }
        // polyTopoChange: boundary faces grouped by patch, in face order;
        // unused points removed (the rest keep their order).
        PolyMesh out;
        out.nCells = mesh.nCells;
        std::vector<label> faceOrder;
        for (label f = 0; f < nInt; ++f) faceOrder.push_back(f);
        std::vector<label> starts, sizes;
        for (std::size_t p = 0; p <= sp.size(); ++p) {
            starts.push_back(static_cast<label>(faceOrder.size()));
            for (label f = nInt; f < nFaces; ++f)
                if (facePatch[static_cast<std::size_t>(f)] == static_cast<label>(p)) faceOrder.push_back(f);
            sizes.push_back(static_cast<label>(faceOrder.size()) - starts.back());
        }
        std::vector<label> pointMap(mesh.points.size(), -1);
        for (label f : faceOrder)
            for (label k = 0; k < mesh.faceSize(f); ++k) pointMap[static_cast<std::size_t>(mesh.face(f)[k])] = 0;
        for (std::size_t i = 0; i < pointMap.size(); ++i)
            if (pointMap[i] == 0) {
                pointMap[i] = static_cast<label>(out.points.size());
                out.points.push_back(mesh.points[i]);
            }
        out.faceOffsets.push_back(0);
        for (label f : faceOrder) {
            for (label k = 0; k < mesh.faceSize(f); ++k)
                out.faceVertices.push_back(pointMap[static_cast<std::size_t>(mesh.face(f)[k])]);
            out.faceOffsets.push_back(static_cast<label>(out.faceVertices.size()));
            out.owner.push_back(mesh.owner[static_cast<std::size_t>(f)]);
        }
        out.neighbour = mesh.neighbour;
        io::MeshExtras ox;
        for (std::size_t p = 0; p <= sp.size(); ++p) {
            if (p == sp.size() && sizes[p] == 0) break;  // empty defaultFaces removed
            Patch np = mesh.patches[p];
            np.start = starts[p];
            np.size = sizes[p];
            out.patches.push_back(np);
            ox.patches.push_back(extras.patches[p]);
        }
        const fs::path root(caseDir);
        const std::string regionPath = region.empty() ? "" : region;
        const fs::path outDir = fs::path(io::polyMeshDir(caseDir, region));
        const fs::path setsDir = outDir / "sets";
        io::WriteOptions wo = control.writeOptions();
        wo.precision = std::max(10, wo.precision > 0 ? wo.precision : 6);
        for (std::size_t z = 0; z < g.zoneCells.size(); ++z) {
            if (g.zoneCells[z].empty()) continue;
            auto it = g.physicalNames.find(g.zoneToPhys[z]);
            io::Zone cz;
            cz.name = it != g.physicalNames.end() ? it->second : "cellZone_" + std::to_string(z);
            cz.type = "cellZone";
            cz.labels = g.zoneCells[z];
            std::cout << "Writing zone " << z << " to cellZone " << cz.name << " and cellSet\n";
            ox.cellZones.push_back(std::move(cz));
        }
        for (std::size_t z = 0; z < zoneFaces.size(); ++z) {
            if (zoneFaces[z].empty()) continue;
            auto it = g.physicalNames.find(g.patchToPhys[z]);
            io::Zone fz;
            fz.name = it != g.physicalNames.end() ? it->second : "faceZone_" + std::to_string(z);
            fz.type = "faceZone";
            fz.labels = zoneFaces[z];
            fz.flipMap.assign(fz.labels.size(), true);
            std::cout << "Writing zone " << z << " to faceZone " << fz.name << " and faceSet\n";
            ox.faceZones.push_back(std::move(fz));
        }
        {
            std::error_code ec;
            for (const char* f :
                 {"points", "faces", "owner", "neighbour", "boundary", "cellZones", "faceZones", "pointZones", "sets"})
                for (const std::string& suffix : {std::string(), std::string(".gz")})
                    fs::remove_all(outDir / (std::string(f) + suffix), ec);
            fs::create_directories(outDir, ec);
        }
        const std::string location = (fs::path("constant") / regionPath / "polyMesh").string();
        io::writePolyMesh(out, outDir.string(), wo, &ox, location);
        if (ox.cellZones.empty())
            io::writeZones({}, (outDir / "cellZones").string(), "regIOobject", "cellLabels", wo, location);
        if (ox.faceZones.empty())
            io::writeZones({}, (outDir / "faceZones").string(), "regIOobject", "faceLabels", wo, location);
        io::writeZones({}, (outDir / "pointZones").string(), "regIOobject", "pointLabels", wo, location);
        for (const io::Zone& z : ox.cellZones) writeSet(setsDir, "cellSet", z.name, z.labels, wo);
        for (const io::Zone& z : ox.faceZones) writeSet(setsDir, "faceSet", z.name, z.labels, wo);
        (void)root;
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela gmshToFoam):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
