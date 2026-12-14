// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela ansysToFoam`: converts an ANSYS input file (as exported from
// I-DEAS) as OpenFOAM v1912's ansysToFoam does.
//
// Lines are read only when they match v1912's lexer rules exactly (any
// other line is ignored):
//   N, <node>, x, y, z                    node (numbers from 1)
//   EN, <elem>, n0, .., n7                8-node element; repeated nodes
//                                         make tets (2=3, 4=5=6=7),
//                                         pyramids (4=5=6=7) and prisms
//                                         (2=3, 6=7)
//   SFE, <elem>, <face>, NAME, i, value   face <face> of <elem> into
//                                         patch<int(value)>
//   ET, <type>, <name>                    names element type <type>
//   TYPE, <type>                          type of the elements that follow
// ANSYS face numbers map to model faces by the number of faces of the
// cell (4: 3 2 0 - 1, 5: 0 4 3 - 2 1, 6: 4 2 1 3 0 5; pyramids use the
// prism row). Patches patch1..patchN (type patch, or as an existing
// boundary file says) get the SFE faces that are on the outside; every
// SFE set also becomes a faceZone, and each named element type a
// cellZone. Faces in no patch go to defaultFaces (empty).
#include "vela/utilities/ansys_to_foam.hpp"

#include <algorithm>
#include <array>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <regex>
#include <stdexcept>

#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"
#include "vela/utilities/shape_mesh.hpp"

namespace fs = std::filesystem;

namespace vela::utilities {

namespace {

using Face = std::vector<label>;

[[noreturn]] void fail(const std::string& msg) { throw std::runtime_error("ansysToFoam: " + msg); }

struct Element {
    label id;
    std::array<label, 8> n;
    label type;
};

}  // namespace

int runAnsysToFoam(const std::vector<std::string>& argv) {
    std::string caseDir = ".", file;
    double scale = 1;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-scale" && i + 1 < argv.size()) {
                char* end = nullptr;
                scale = std::strtod(argv[++i].c_str(), &end);
                if (*end) fail("bad -scale value " + argv[i]);
            } else if (s == "-help" || s == "--help") {
                std::cout << "Usage: vela ansysToFoam [-case dir] [-scale factor] <file.ans>\n"
                             "Convert an ANSYS input mesh into constant/polyMesh, as OpenFOAM's ansysToFoam does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse("ansysToFoam", "option " + s);
            } else if (file.empty()) {
                file = s;
            } else {
                fail("more than one input file given");
            }
        }
        if (file.empty()) fail("no ANSYS input file given");
        const io::ControlDict control = io::readControlDict(caseDir);
        std::ifstream in(file);
        if (!in) fail("file " + file + " not found");

        const std::string sp = "[ \\t\\f\\r]*", cs = "," + sp, lab = "([1-9][0-9]*)",
                          fl = "([-+]?(?:(?:[0-9]*\\.[0-9]+|[0-9]+\\.?)(?:[eE][-+]?[0-9]+)?|[0-9]+[eE][-+]?[0-9]+))",
                          id = "([_A-Za-z][_A-Za-z0-9]*)";
        const std::regex reNode("^" + sp + "N" + cs + lab + cs + fl + cs + fl + cs + fl + sp + "$");
        std::string en = "^" + sp + "EN" + cs + lab;
        for (int k = 0; k < 8; ++k) en += cs + lab;
        const std::regex reElem(en + sp + "$");
        const std::regex reFace("^" + sp + "SFE" + cs + lab + cs + lab + cs + id + cs + "([0-9]+)" + cs + fl + sp +
                                "$");
        const std::regex reET("^" + sp + "ET" + cs + lab + cs + id + sp + "$");
        const std::regex reType("^" + sp + "TYPE" + cs + lab + sp + "$");

        std::vector<Vec3> points;
        std::vector<label> pointIds;
        label maxNode = 0, maxElem = 0, currentType = -1;
        std::vector<Element> elems;
        std::vector<std::vector<std::pair<label, label>>> patchCellFaces;  // (element, face)
        std::map<label, std::string> cellTypes;
        std::string line;
        std::smatch m;
        auto num = [](const std::string& s) { return std::strtod(s.c_str(), nullptr); };
        auto lbl = [](const std::string& s) { return static_cast<label>(std::stol(s)); };
        while (std::getline(in, line)) {
            if (std::regex_match(line, m, reNode)) {
                const label id = lbl(m[1]);
                maxNode = std::max(maxNode, id);
                pointIds.push_back(id);
                points.push_back(Vec3(num(m[2]), num(m[3]), num(m[4])));
            } else if (std::regex_match(line, m, reElem)) {
                Element e{lbl(m[1]), {}, currentType};
                for (int k = 0; k < 8; ++k) e.n[static_cast<std::size_t>(k)] = lbl(m[static_cast<std::size_t>(k + 2)]);
                maxElem = std::max(maxElem, e.id);
                elems.push_back(e);
            } else if (std::regex_match(line, m, reFace)) {
                if (m[3].length() != 4)
                    io::refuse("ansysToFoam", "SFE label '" + m[3].str() +
                                                  "' (v1912 reads exactly four characters there and misreads others)");
                const auto patch = static_cast<label>(num(m[5]));
                if (patch < 1) fail("SFE set number below 1 in '" + line + "'");
                if (patch > static_cast<label>(patchCellFaces.size()))
                    patchCellFaces.resize(static_cast<std::size_t>(patch));
                patchCellFaces[static_cast<std::size_t>(patch - 1)].push_back({lbl(m[1]), lbl(m[2])});
            } else if (std::regex_match(line, m, reET)) {
                std::cout << "Read typeName " << m[2] << " for type " << m[1] << "\n";
                cellTypes[lbl(m[1])] = m[2];
            } else if (std::regex_match(line, m, reType)) {
                currentType = lbl(m[1]);
            }
        }
        if (elems.empty()) fail("no elements read from " + file);

        std::cout << "Creating points\n";
        for (Vec3& p : points) p = Vec3(scale * p.x, scale * p.y, scale * p.z);
        std::vector<label> pointMap(static_cast<std::size_t>(maxNode + 1), -1);
        for (std::size_t i = 0; i < pointIds.size(); ++i)
            pointMap[static_cast<std::size_t>(pointIds[i])] = static_cast<label>(i);
        std::cout << "Creating cells\n";
        std::vector<label> cellMap(static_cast<std::size_t>(maxElem + 1), -1);
        for (std::size_t i = 0; i < elems.size(); ++i)
            cellMap[static_cast<std::size_t>(elems[i].id)] = static_cast<label>(i);
        auto pm = [&](label n) {
            if (n > maxNode || pointMap[static_cast<std::size_t>(n)] < 0)
                fail("element uses undefined node " + std::to_string(n));
            return pointMap[static_cast<std::size_t>(n)];
        };
        std::vector<CellShape> shapes;
        for (const Element& e : elems) {
            const auto& l = e.n;
            CellShape c;
            if (l[2] == l[3] && l[4] == l[5] && l[5] == l[6] && l[6] == l[7]) {
                c.model = CellModel::tet;
                c.v = {pm(l[0]), pm(l[1]), pm(l[2]), pm(l[4])};
            } else if (l[4] == l[5] && l[5] == l[6] && l[6] == l[7]) {
                c.model = CellModel::pyr;
                c.v = {pm(l[0]), pm(l[1]), pm(l[2]), pm(l[3]), pm(l[4])};
            } else if (l[2] == l[3] && l[6] == l[7]) {
                c.model = CellModel::prism;
                c.v = {pm(l[0]), pm(l[1]), pm(l[2]), pm(l[4]), pm(l[5]), pm(l[6])};
            } else {
                c.model = CellModel::hex;
                for (label n : l) c.v.push_back(pm(n));
            }
            shapes.push_back(std::move(c));
        }

        // The cells' faces of every SFE set.
        static const int faceIndex[7][6] = {
            {-1, -1, -1, -1, -1, -1}, {-1, -1, -1, -1, -1, -1}, {-1, -1, -1, -1, -1, -1}, {-1, -1, -1, -1, -1, -1},
            {3, 2, 0, -1, 1, -1},     {0, 4, 3, -1, 2, 1},      {4, 2, 1, 3, 0, 5}};
        std::cout << "Creating boundary patches\n";
        std::vector<std::vector<Face>> boundary(patchCellFaces.size());
        std::vector<std::string> names(patchCellFaces.size());
        for (std::size_t p = 0; p < patchCellFaces.size(); ++p) {
            for (const auto& [elem, face] : patchCellFaces[p]) {
                if (elem > maxElem || cellMap[static_cast<std::size_t>(elem)] < 0)
                    fail("SFE names undefined element " + std::to_string(elem));
                const CellShape& c = shapes[static_cast<std::size_t>(cellMap[static_cast<std::size_t>(elem)])];
                const auto faces = shapeFaces(c);
                const int k = face >= 1 && face <= 6 ? faceIndex[faces.size()][face - 1] : -1;
                if (k < 0 || static_cast<std::size_t>(k) >= faces.size())
                    io::refuse("ansysToFoam", "face " + std::to_string(face) + " of a " + std::to_string(faces.size()) +
                                                  "-face element (v1912 reads outside its face table)");
                boundary[p].push_back(faces[static_cast<std::size_t>(k)]);
            }
            names[p] = "patch" + std::to_string(p + 1);
        }

        // Which faces are outside: a mesh with every outside face in one patch.
        const PolyMesh dummy = shapeMesh(points, shapes, {}, "defaultFaces", "empty", nullptr);
        auto pointFacesOf = [](const PolyMesh& mesh) {
            std::vector<std::vector<label>> pf(mesh.points.size());
            for (label f = 0; f < mesh.nFaces(); ++f)
                for (label k = 0; k < mesh.faceSize(f); ++k) pf[static_cast<std::size_t>(mesh.face(f)[k])].push_back(f);
            return pf;
        };
        auto findFace = [](const PolyMesh& mesh, const std::vector<std::vector<label>>& pf, const Face& f) {
            for (label mf : pf[static_cast<std::size_t>(f[0])])
                if (sameFace(f, Face(mesh.face(mf), mesh.face(mf) + mesh.faceSize(mf)))) return mf;
            fail("cannot find a face matching an SFE face");
        };
        const auto dummyPF = pointFacesOf(dummy);
        std::vector<ShapePatch> patches(boundary.size());
        for (std::size_t p = 0; p < boundary.size(); ++p) {
            patches[p].name = names[p];
            patches[p].type = "patch";
            for (const Face& f : boundary[p])
                if (findFace(dummy, dummyPF, f) >= dummy.nInternalFaces()) patches[p].faces.push_back(f);
            std::cout << "Patch " << p << " named " << names[p] << ": " << boundary[p].size() << " faces\n";
        }

        // preservePatchTypes: entries of an existing boundary file.
        std::string defaultType = "empty";
        const std::string outDir = io::polyMeshDir(caseDir);
        if (fs::exists(fs::path(outDir) / "boundary"))
            io::refuse("ansysToFoam",
                       "an existing constant/polyMesh/boundary (v1912 keeps its patch types; remove "
                       "the old mesh first)");
        std::cout << "\nDefault patch type set to " << defaultType << "\n";

        io::MeshExtras extras;
        const PolyMesh mesh = shapeMesh(points, shapes, patches, "defaultFaces", defaultType, &extras);
        const auto meshPF = pointFacesOf(mesh);
        for (std::size_t p = 0; p < boundary.size(); ++p) {
            if (boundary[p].empty()) continue;
            io::Zone z;
            z.name = names[p];
            z.type = "faceZone";
            for (const Face& f : boundary[p]) z.labels.push_back(findFace(mesh, meshPF, f));
            z.flipMap.assign(z.labels.size(), false);
            std::cout << "Creating faceZone " << z.name << " with " << z.labels.size() << " faces\n";
            extras.faceZones.push_back(std::move(z));
        }
        for (const auto& [type, name] : cellTypes) {
            io::Zone z;
            z.name = name;
            z.type = "cellZone";
            for (std::size_t i = 0; i < elems.size(); ++i)
                if (elems[i].type == type) z.labels.push_back(static_cast<label>(i));
            std::cout << "Creating cellZone " << name << " with " << z.labels.size() << " cells\n";
            extras.cellZones.push_back(std::move(z));
        }

        io::WriteOptions wo = control.writeOptions();
        wo.precision = std::max(10, wo.precision > 0 ? wo.precision : 6);
        std::cout << "Writing polyMesh\n";
        removeMeshFiles(outDir);
        io::writePolyMesh(mesh, outDir, wo, &extras, "constant/polyMesh");
        std::cout << "\nEnd\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela ansysToFoam):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
