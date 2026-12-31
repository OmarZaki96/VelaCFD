// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela splitCells`: OpenFOAM v1912's splitCells.
//
//  - Candidates: every cell (or the cells of -set), visited in the order of
//    OpenFOAM's label hash set "cellsToCut" (sized nCells/100, all cells
//    inserted again each pass, cut cells erased).
//  - Per cell, the first cell edge whose two faces make an angle larger
//    than the feature angle cuts it: a hexahedron into two prisms through
//    the edge (unless -geometry), any other cell by the plane through the
//    edge, normal to edge x half the face normals tilted by 0.01 of it
//    (edge cuts within -tol of an end snap to it).
//  - cellCuts drops loops that do not fit the ones kept before them;
//    meshCutter and polyTopoChange split the rest. Each pass writes the
//    cellSet cutSet (to the mesh's instance) and the mesh (to the next time,
//    or over the original with -overwrite); passes stop when no cell is cut.
//
// Coupled patches, elements in two zones and meshes outside constant are
// refused.

#include "vela/utilities/split_cells.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <set>
#include <stdexcept>

#include "field_files.hpp"
#include "mesh_cutter.hpp"
#include "topo_change.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "splitCells";

double parseScalar(const std::string& s, const std::string& what) {
    std::size_t pos = 0;
    double v = 0;
    try {
        v = std::stod(s, &pos);
    } catch (const std::exception&) {
        pos = 0;
    }
    if (pos == 0 || pos != s.size()) throw std::runtime_error(what + ": cannot read \"" + s + "\" as a number");
    return v;
}

// Foam::HashSet<label> iteration order through inserts and erases:
// power-of-two buckets indexed by the key (capacity 0 until the first
// insert, then at least 8), new keys at the head of their bucket, doubling
// once more than 80% full (bucket by bucket, each key to the head of its new
// bucket); erase keeps the others in place.
class LabelHashSet {
public:
    explicit LabelHashSet(label requested) { buckets_.resize(canonical(requested)); }
    static std::size_t canonical(label n) {
        if (n < 1) return 0;
        std::size_t c = 8;
        while (c < static_cast<std::size_t>(n)) c *= 2;
        return c;
    }
    std::size_t capacity() const { return buckets_.size(); }
    std::size_t size() const { return keys_.size(); }
    void resize(std::size_t cap) {
        std::vector<std::vector<label>> nb(cap);
        for (const auto& ob : buckets_)
            for (label x : ob) {
                auto& t = nb[static_cast<std::size_t>(x) & (cap - 1)];
                t.insert(t.begin(), x);
            }
        buckets_ = std::move(nb);
    }
    void clear() {
        for (auto& b : buckets_) b.clear();
        keys_.clear();
    }
    bool insert(label k) {
        if (keys_.count(k)) return false;
        if (buckets_.empty()) resize(canonical(2));
        keys_.insert(k);
        auto& b = buckets_[static_cast<std::size_t>(k) & (buckets_.size() - 1)];
        b.insert(b.begin(), k);
        if (static_cast<double>(keys_.size()) / static_cast<double>(buckets_.size()) > 0.8) resize(2 * buckets_.size());
        return true;
    }
    void erase(label k) {
        if (!keys_.erase(k)) return;
        auto& b = buckets_[static_cast<std::size_t>(k) & (buckets_.size() - 1)];
        b.erase(std::find(b.begin(), b.end(), k));
    }
    std::vector<label> order() const {
        std::vector<label> out;
        for (const auto& b : buckets_) out.insert(out.end(), b.begin(), b.end());
        return out;
    }

private:
    std::vector<std::vector<label>> buckets_;
    std::set<label> keys_;
};

}  // namespace

int runSplitCells(const std::vector<std::string>& argv) {
    std::string caseDir = ".", setName;
    bool noOverwrite = false;
    bool overwrite = false, haveSet = false, geometry = false;
    double edgeTol = 0.2;
    std::vector<std::string> positional;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            if (s == "-case" && i + 1 < argv.size()) {
                caseDir = argv[++i];
            } else if (s == "-set" && i + 1 < argv.size()) {
                setName = argv[++i];
                haveSet = true;
            } else if (s == "-tol" && i + 1 < argv.size()) {
                edgeTol = parseScalar(argv[++i], "-tol");
            } else if (s == "-geometry") {
                geometry = true;
            } else if (s == "-noOverwrite") {
                noOverwrite = true;
            } else if (s == "-overwrite") {
                overwrite = true;
            } else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout
                    << "Usage: vela splitCells [-case <dir>] [-overwrite] [-noOverwrite] [-set <name>] [-geometry] "
                       "[-tol <scalar>] <edgeAngle>\n"
                       "Split cells with flat faces, as OpenFOAM's splitCells does.\n";
                return 0;
            } else if (s.size() > 1 && s[0] == '-' &&
                       !(std::isdigit(static_cast<unsigned char>(s[1])) || s[1] == '.')) {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                positional.push_back(s);
            }
        }
        if (positional.size() != 1)
            throw std::runtime_error("expected 1 argument (edgeAngle), found " + std::to_string(positional.size()));
        const double featureAngle = parseScalar(positional[0], "edgeAngle");
        const double kPi = 3.14159265358979323846;
        const double minCos = std::cos(featureAngle * (kPi / 180.0));
        const double minSin = std::sin(featureAngle * (kPi / 180.0));

        const fs::path root(caseDir);
        // OpenFOAM 13 overwrites by default; -noOverwrite writes the mesh to
        // the next time.
        if (io::isFoundationCase(caseDir))
            overwrite = !noOverwrite;
        else if (noOverwrite)
            io::refuse(kTool, "-noOverwrite outside OpenFOAM 13 cases");
        const io::ControlDict control = io::readControlDict(caseDir);
        const io::WriteOptions wo = control.writeOptions();
        const StartTime startT = startTimeOf(control, caseDir);
        const std::string startName = startT.name;
        std::error_code ec;
        for (const auto& e : fs::directory_iterator(root, ec)) {
            if (!e.is_directory()) continue;
            const std::string n = e.path().filename().string();
            if (n == "constant" || n == "system") continue;
            if (fs::exists(e.path() / "polyMesh" / "points", ec) || fs::exists(e.path() / "polyMesh" / "faces", ec))
                io::refuse(kTool, "a mesh in time directory " + n);
        }
        std::cout << "Create time\n\n";
        printOptimisationSwitches(control, kTool);
        std::cout << "Create polyMesh for time = " << startName << "\n\n";
        const std::string pmDir = io::polyMeshDir(caseDir);
        io::MeshExtras extras;
        PolyMesh mesh = io::readPolyMesh(pmDir, &extras);
        for (const Patch& p : mesh.patches)
            if (p.type == "processor" || p.type == "processorCyclic" || p.type == "cyclic" || p.type == "cyclicAMI" ||
                p.type == "cyclicACMI" || p.type == "cyclicSlip" || p.type == "cyclicPeriodicAMI" ||
                p.type == "nonConformalCyclic")
                io::refuse(kTool, p.type + " patch " + p.name);
        // Zones: an element in two zones of a kind would leave all but the
        // first (polyTopoChange keeps one zone per element).
        for (const auto* zl : {&extras.cellZones, &extras.faceZones, &extras.pointZones}) {
            std::set<label> seen;
            for (const io::Zone& z : *zl)
                for (label x : z.labels)
                    if (!seen.insert(x).second) io::refuse(kTool, "an element in two zones (zone " + z.name + ")");
        }

        std::cout << "Trying to split cells with internal angles > feature angle\n\n"
                  << "featureAngle      : " << io::timeName(featureAngle) << "\n"
                  << "edge snapping tol : " << io::timeName(edgeTol) << "\n";
        if (haveSet)
            std::cout << "candidate cells   : cellSet \"" << setName << "\"\n";
        else
            std::cout << "candidate cells   : all cells\n";
        if (geometry)
            std::cout << "hex cuts          : geometric; using edge tolerance\n";
        else
            std::cout << "hex cuts          : topological; cut to opposite edge\n";
        std::cout << "\n";

        LabelHashSet cellsToCut(mesh.nCells / 100);
        if (haveSet) {
            const fs::path setPath = fs::path(pmDir) / "sets" / setName;
            if (!fs::exists(setPath, ec) && !fs::exists(setPath.string() + ".gz", ec))
                throw std::runtime_error("cannot find cellSet " + setPath.string());
            const std::vector<label> labels = io::readSetLabels(setPath.string());
            // cellSet read: a default (128) table grown to twice the list
            // size, filled in file order; then copied into cellsToCut.
            LabelHashSet read(128);
            if (2 * labels.size() > read.capacity())
                read.resize(LabelHashSet::canonical(static_cast<label>(2 * labels.size())));
            for (label c : labels) {
                if (c < 0 || c >= mesh.nCells) throw std::runtime_error("cellSet " + setName + ": cell out of range");
                read.insert(c);
            }
            if (cellsToCut.capacity() == 0)
                cellsToCut.resize(read.capacity());
            else
                cellsToCut.clear();
            for (label c : read.order()) cellsToCut.insert(c);
        }

        const std::string meshLocation = "constant/polyMesh";
        double time = control.startTime;
        std::string timeName = startName;
        std::string instance = "constant";
        std::string previousInstance = "constant";
        for (;;) {
            if (!haveSet)
                for (label c = 0; c < mesh.nCells; ++c) cellsToCut.insert(c);
            cutter::SplitPass sp;
            try {
                sp = cutter::splitCellsPass(mesh, cellsToCut.order(), minCos, minSin, geometry, edgeTol);
            } catch (const std::runtime_error& e) {
                io::refuse(kTool, std::string("these cuts (") + e.what() + ")");
            }

            // cutSet, in the order of its hash set.
            LabelHashSet cutSet(static_cast<label>(sp.cutCells.size()));
            for (label c : sp.cutCells) cutSet.insert(c);
            const std::vector<label> cutOrder = cutSet.order();
            const std::string setsLocation = instance + "/polyMesh/sets";
            // The log names the instance Time::findInstance gives: the time
            // before when the accumulated time is below the value of its own
            // name (the set itself goes to the current one).
            std::string shown = instance;
            if (!overwrite && instance == timeName && time < std::strtod(timeName.c_str(), nullptr))
                shown = previousInstance;
            std::cout << "Writing " << cutOrder.size() << " cells to cut to cellSet \"" << shown
                      << "/polyMesh/sets/cutSet\"\n\n";
            {
                const fs::path setsDir = root / setsLocation;
                fs::create_directories(setsDir, ec);
                io::WriteOptions so = wo;
                so.binary = false;
                std::string text = io::fileHeader("cellSet", setsLocation, "cutSet", wo);
                io::appendLabelList(text, cutOrder.data(), cutOrder.size(), so);
                text += io::fileFooter();
                io::writeFileContents((setsDir / "cutSet").string(), text, wo.compress);
            }
            for (const std::string& w : sp.warnings)
                std::cout << "--> FOAM Warning : \n"
                          << "    From function bool Foam::cellCuts::validLoop(Foam::label, const Foam::labelList&, "
                             "const Foam::scalarField&, Foam::Map<Foam::edge>&, Foam::labelList&) const\n"
                          << "    in file meshCut/cellCuts/cellCuts.C at line 2135\n"
                          << "    " << w << "\n";
            std::cout << "Actually cut cells:" << sp.nLoops << "\n\n";
            if (sp.nLoops == 0) break;
            for (label c = 0; c < mesh.nCells; ++c)
                if (sp.looped[static_cast<std::size_t>(c)]) cellsToCut.erase(c);

            std::cout << "Morphing ...\n";
            if (!overwrite) {
                time += control.deltaT;
                timeName = io::timeName(time, control);
            }
            const cutter::CutResult& cut = sp.cut;
            PolyMesh ext = mesh;
            for (const Vec3& q : cut.newPoints) ext.points.push_back(q);
            ext.nCells = mesh.nCells + static_cast<label>(cut.addedCellMaster.size());
            std::vector<TopoFace> tf(cut.faces.size());
            for (std::size_t i = 0; i < cut.faces.size(); ++i) {
                const auto& cf = cut.faces[i];
                tf[i].v = cf.v;
                tf[i].own = cf.own;
                tf[i].nei = cf.nei;
                tf[i].patch = cf.patch;
                tf[i].master = cf.master;
            }
            TopoResult r = changeMesh(ext, tf, std::vector<char>(static_cast<std::size_t>(ext.nCells), 0),
                                      std::vector<char>(ext.points.size(), 0));
            // meshCutter's zones: an added cell in its master's zone, faces
            // (kept, changed or split) in their old face's zone with its flip
            // (also when turned round), loop faces and added points in none.
            {
                const label nOldC = mesh.nCells;
                const label nOldP = mesh.nPoints();
                std::vector<int> cz(static_cast<std::size_t>(nOldC), -1);
                for (std::size_t z = 0; z < extras.cellZones.size(); ++z)
                    for (label c : extras.cellZones[z].labels) cz[static_cast<std::size_t>(c)] = static_cast<int>(z);
                for (io::Zone& z : extras.cellZones) z.labels.clear();
                for (std::size_t c = 0; c < r.cellMap.size(); ++c) {
                    label o = r.cellMap[c];
                    if (o >= nOldC) o = cut.addedCellMaster[static_cast<std::size_t>(o - nOldC)];
                    if (cz[static_cast<std::size_t>(o)] >= 0)
                        extras.cellZones[static_cast<std::size_t>(cz[static_cast<std::size_t>(o)])].labels.push_back(
                            static_cast<label>(c));
                }
                std::vector<int> fz(static_cast<std::size_t>(mesh.nFaces()), -1);
                std::vector<char> ff(static_cast<std::size_t>(mesh.nFaces()), 0);
                for (std::size_t z = 0; z < extras.faceZones.size(); ++z) {
                    const io::Zone& zz = extras.faceZones[z];
                    for (std::size_t i = 0; i < zz.labels.size(); ++i) {
                        fz[static_cast<std::size_t>(zz.labels[i])] = static_cast<int>(z);
                        ff[static_cast<std::size_t>(zz.labels[i])] = i < zz.flipMap.size() && zz.flipMap[i];
                    }
                }
                for (io::Zone& z : extras.faceZones) {
                    z.labels.clear();
                    z.flipMap.clear();
                }
                for (std::size_t f = 0; f < r.faceMap.size(); ++f) {
                    const label o = r.faceMap[f];
                    if (o < 0 || fz[static_cast<std::size_t>(o)] < 0) continue;
                    io::Zone& z = extras.faceZones[static_cast<std::size_t>(fz[static_cast<std::size_t>(o)])];
                    z.labels.push_back(static_cast<label>(f));
                    z.flipMap.push_back(ff[static_cast<std::size_t>(o)] != 0);
                }
                std::vector<int> pz(static_cast<std::size_t>(nOldP), -1);
                for (std::size_t z = 0; z < extras.pointZones.size(); ++z)
                    for (label p : extras.pointZones[z].labels) pz[static_cast<std::size_t>(p)] = static_cast<int>(z);
                for (io::Zone& z : extras.pointZones) z.labels.clear();
                for (std::size_t p = 0; p < r.pointMap.size(); ++p) {
                    const label o = r.pointMap[p];
                    if (o < nOldP && pz[static_cast<std::size_t>(o)] >= 0)
                        extras.pointZones[static_cast<std::size_t>(pz[static_cast<std::size_t>(o)])].labels.push_back(
                            static_cast<label>(p));
                }
            }
            mesh = std::move(r.mesh);
            std::cout << "Remaining:" << cellsToCut.size() << "\n";

            // Write the mesh.
            fs::path outDir;
            std::string location;
            if (overwrite) {
                outDir = pmDir;
                location = meshLocation;
            } else {
                previousInstance = instance;
                instance = timeName;
                outDir = root / timeName / "polyMesh";
                location = timeName + "/polyMesh";
            }
            std::cout << "Writing refined morphMesh to time " << timeName << "\n";
            io::MeshExtras ox = extras;
            io::WriteOptions mo = wo;
            mo.pointsMinPrecision = 0;
            io::writePolyMesh(mesh, outDir.string(), mo, &ox, location);
            if (ox.cellZones.empty())
                io::writeZones({}, (outDir / "cellZones").string(), "regIOobject", "cellLabels", mo, location);
            if (ox.faceZones.empty())
                io::writeZones({}, (outDir / "faceZones").string(), "regIOobject", "faceLabels", mo, location);
            if (ox.pointZones.empty())
                io::writeZones({}, (outDir / "pointZones").string(), "regIOobject", "pointLabels", mo, location);
        }
        std::cout << "End\n\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela splitCells):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
