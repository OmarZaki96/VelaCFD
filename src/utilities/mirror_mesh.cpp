// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela mirrorMesh`: OpenFOAM v1912's mirrorMesh (mirror the mesh about a
// plane and join it to the original), matched black-box:
//  - plane (system/mirrorMeshDict or -dict): planeType pointAndNormal
//    (point/basePoint, normal/normalVector), planeEquation (a b c d) or
//    embeddedPoints; the normal is normalised;
//  - points: the originals, then for each point at distance |alpha| >
//    planeTolerance from the plane its mirror p + 2 alpha n (alpha =
//    ((o - p).n)/(n.n)); points within the tolerance are moved onto the
//    plane (p + alpha n) and shared by both halves;
//  - faces: per cell its owned internal faces, then the boundary faces of
//    the cell that lie on the plane (their mirror is the face itself: they
//    become internal); then the mirrored internal faces (first point kept,
//    the rest reversed); then per patch its remaining faces and their
//    mirrors; patches keep their order (a patch left without faces is kept);
//  - cells: originals, then mirrors; owner = lower cell of a face;
//  - zones are dropped (empty zone files), fields untouched; written to
//    constant (-overwrite) or the next time.
#include "vela/utilities/mirror_mesh.hpp"

#include <cmath>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <stdexcept>

#include "field_files.hpp"
#include "primitive_patch.hpp"
#include "vela/io/case.hpp"
#include "vela/io/mesh_io.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

constexpr const char* kTool = "mirrorMesh";

PPoint toP(const Vec3& v) { return {static_cast<double>(v.x), static_cast<double>(v.y), static_cast<double>(v.z)}; }
double dot(const PPoint& a, const PPoint& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
double mag(const PPoint& a) { return std::sqrt(dot(a, a)); }

// dictionary::getCompat: an old keyword (v1612) is read with OpenFOAM's
// warning naming the dictionary by its file's absolute path.
Vec3 getCompat(const io::Dictionary& d, const char* key, const char* old, const std::string& dictName) {
    if (d.found(key)) return d.get<Vec3>(key);
    if (d.found(old))
        std::cout << "--> FOAM IOWarning :\n    Found [v1612] '" << old << "' entry instead of '" << key
                  << "' in dictionary \"" << dictName << "\" \n\n    This keyword is deemed to be 36 months old.\n\n";
    return d.get<Vec3>(old);
}

// OpenFOAM 13 (of13): the <type>Dict sub-dictionary is optional (entries
// may sit beside planeType) and a plane equation's point is -d n/|n|.
void readPlane(const io::Dictionary& dict, PPoint& origin, PPoint& normal, const std::string& dictFile, bool of13) {
    // OpenFOAM 14: without planeType the plane's own entries say which form
    // it is (exactly one of a/b/c/d, point1/2/3, point/normal), read from
    // the dictionary itself.
    std::string type;
    bool inferred = false;
    if (of13 && !dict.found("planeType")) {
        const bool eq = dict.found("a") || dict.found("b") || dict.found("c") || dict.found("d");
        const bool emb = dict.found("point1") || dict.found("point2") || dict.found("point3");
        const bool pn = dict.found("point") || dict.found("basePoint") || dict.found("normal") ||
                        dict.found("normalVector");
        if (eq + emb + pn != 1) dict.get<std::string>("planeType");  // OpenFOAM's error: no planeType
        type = eq ? "planeEquation" : emb ? "embeddedPoints" : "pointAndNormal";
        inferred = true;
    } else {
        type = dict.get<std::string>("planeType");
    }
    if (of13) {
        const io::Dictionary* sd = inferred ? nullptr : dict.findDict(type + "Dict");
        const io::Dictionary& d = sd ? *sd : dict;
        if (type == "planeEquation") {
            const double a = d.get<double>("a"), b = d.get<double>("b"), c = d.get<double>("c"),
                         dd = d.get<double>("d");
            const double m = std::sqrt(a * a + b * b + c * c);
            if (!(m > 0)) throw std::runtime_error("Plane normal has zero length.");
            normal = {a / m, b / m, c / m};
            if (!(m > std::fabs(dd) * 1e-300)) io::refuse(kTool, "a plane equation whose point is at infinity");
            origin = {-dd / m * normal[0], -dd / m * normal[1], -dd / m * normal[2]};
            return;
        }
        if (type == "pointAndNormal") {
            if (!d.found("point") || !d.found("normal"))
                io::refuse(kTool, "the old basePoint/normalVector keywords in an OpenFOAM 13 case");
            origin = toP(d.get<Vec3>("point"));
            normal = toP(d.get<Vec3>("normal"));
            const double m = mag(normal);
            if (m < 1e-300) throw std::runtime_error("Plane normal has zero length.");
            for (double& c : normal) c /= m;
            return;
        }
        if (type != "embeddedPoints")
            throw std::runtime_error("Invalid plane type: " + type +
                                     "\nValid options include: planeEquation, embeddedPoints and pointAndNormal");
        if (!sd) io::refuse(kTool, "embeddedPoints without an embeddedPointsDict");
    }
    if (type == "planeEquation") {
        const io::Dictionary* d = dict.findDict("planeEquationDict");
        if (!d) throw std::runtime_error("mirrorMeshDict: no planeEquationDict");
        const double a = d->get<double>("a"), b = d->get<double>("b"), c = d->get<double>("c"),
                     dd = d->get<double>("d");
        const double vs = 1e-300;
        if (std::fabs(a) > vs)
            origin = {-dd / a, 0, 0};
        else if (std::fabs(b) > vs)
            origin = {0, -dd / b, 0};
        else if (std::fabs(c) > vs)
            origin = {0, 0, -dd / c};
        else
            throw std::runtime_error("At least one plane coefficient must have a value");
        normal = {a, b, c};
    } else if (type == "embeddedPoints") {
        const io::Dictionary* d = dict.findDict("embeddedPointsDict");
        if (!d) throw std::runtime_error("mirrorMeshDict: no embeddedPointsDict");
        const PPoint p1 = toP(d->get<Vec3>("point1")), p2 = toP(d->get<Vec3>("point2")),
                     p3 = toP(d->get<Vec3>("point3"));
        for (std::size_t k = 0; k < 3; ++k) origin[k] = (p1[k] + p2[k] + p3[k]) / 3;
        const PPoint l12{p1[0] - p2[0], p1[1] - p2[1], p1[2] - p2[2]};
        const PPoint l23{p2[0] - p3[0], p2[1] - p3[1], p2[2] - p3[2]};
        const PPoint l31{p3[0] - p1[0], p3[1] - p1[1], p3[2] - p1[2]};
        if (mag(l12) < 1e-300 || mag(l23) < 1e-300 || mag(l31) < 1e-300)
            throw std::runtime_error("embeddedPointsDict: bad points");
        normal = {l12[1] * l23[2] - l12[2] * l23[1], l12[2] * l23[0] - l12[0] * l23[2],
                  l12[0] * l23[1] - l12[1] * l23[0]};
    } else if (type == "pointAndNormal") {
        const io::Dictionary* d = dict.findDict("pointAndNormalDict");
        if (!d) throw std::runtime_error("mirrorMeshDict: no pointAndNormalDict");
        const std::string name = absolutePath(dictFile) + ".pointAndNormalDict";
        origin = toP(getCompat(*d, "point", "basePoint", name));
        normal = toP(getCompat(*d, "normal", "normalVector", name));
    } else {
        throw std::runtime_error("Invalid plane type: " + type +
                                 "\nValid options: (planeEquation embeddedPoints pointAndNormal)");
    }
    const double m = mag(normal);
    if (m < 1e-300) throw std::runtime_error("Plane normal has zero length.");
    for (double& c : normal) c /= m;
}

}  // namespace

int runMirrorMesh(const std::vector<std::string>& argv) {
    std::string caseDir = ".", dictPath, meshName, region;
    bool overwrite = false, noOverwrite = false;
    try {
        for (std::size_t i = 0; i < argv.size(); ++i) {
            const std::string& s = argv[i];
            auto value = [&]() -> std::string {
                if (i + 1 >= argv.size()) throw std::runtime_error(s + " needs a value");
                return argv[++i];
            };
            if (s == "-case")
                caseDir = value();
            else if (s == "-dict")
                dictPath = value();
            else if (s == "-overwrite")
                overwrite = true;
            else if (s == "-noOverwrite")
                noOverwrite = true;
            else if (s == "-mesh")
                meshName = value();
            else if (s == "-region")
                region = value();
            else if (s == "-help" || s == "-h" || s == "--help") {
                std::cout << "Usage: vela mirrorMesh [-case <dir>] [-dict <file>] [-overwrite]\n"
                             "Mirror the mesh about the plane of system/mirrorMeshDict, as OpenFOAM's mirrorMesh "
                             "does.\n";
                return 0;
            } else if (!s.empty() && s[0] == '-') {
                io::refuse(kTool, s + " is not supported yet");
            } else {
                throw std::runtime_error("unexpected argument " + s + " (vela mirrorMesh -help)");
            }
        }
        const fs::path root(caseDir);
        // OpenFOAM 13: -mesh, -region and -noOverwrite (overwriting is the
        // default); the mesh is constant/[meshes/<mesh>/][<region>/]polyMesh.
        const bool of13 = io::isFoundationCase(caseDir);
        if (!of13 && (noOverwrite || !meshName.empty() || !region.empty()))
            io::refuse(kTool, "-noOverwrite, -mesh and -region outside OpenFOAM 13 cases");
        const bool deprecatedOverwrite = of13 && overwrite;
        if (of13) overwrite = !noOverwrite;
        fs::path meshPath;
        if (!meshName.empty()) meshPath = fs::path("meshes") / meshName;
        if (!region.empty()) meshPath /= region;
        fs::path dictFile = root / "system" / "mirrorMeshDict";
        if (!dictPath.empty()) {
            dictFile = fs::path(dictPath).is_absolute() ? fs::path(dictPath) : root / dictPath;
            // OpenFOAM 13: a bare file name is a dictionary in system/.
            if (of13 && fs::path(dictPath).filename() == fs::path(dictPath) && !fs::exists(dictFile))
                dictFile = root / "system" / (region.empty() ? fs::path() : fs::path(region)) / dictPath;
            if (fs::is_directory(dictFile)) dictFile /= "mirrorMeshDict";
        }
        const io::ControlDict control = io::readControlDict(caseDir);
        std::cout << "Create time\n\n";
        printOptimisationSwitches(control, kTool);
        if (deprecatedOverwrite)
            std::cout << "Deprecated option 'overwrite' specified, this is now the default behaviour\n\n";
        if (of13) {
            // systemDictIO: the -dict as given (a directory gets the name).
            std::string shown = "mirrorMeshDict";
            if (!dictPath.empty())
                shown = fs::is_directory(dictPath[0] == '/' ? fs::path(dictPath) : root / dictPath)
                            ? (fs::path(dictPath) / "mirrorMeshDict").string()
                            : dictPath;
            if (dictPath.empty() && !region.empty()) dictFile = root / "system" / region / "mirrorMeshDict";
            std::cout << "Reading \"" << shown << "\"\n\n";
        } else if (io::esiVersion() >= 2412) {
            // (v2412: the dictionary's file name, so -dict's name)
            std::cout << "Reading " << dictFile.filename().string() << "\n\n";
        } else {
            std::cout << "Reading mirrorMeshDict\n\n";
        }
        io::ParseOptions po;
        po.caseDir = caseDir;
        const io::Dictionary dict = io::readDictionary(dictFile.string(), po);
        PPoint origin, n;
        readPlane(dict, origin, n, dictFile.string(), of13);
        const double planeTol = dict.get<double>("planeTolerance");

        const std::string meshDir = io::polyMeshDir(caseDir, meshPath.string());
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(meshDir, &extras, false);
        if (fs::exists(fs::path(meshDir) / "cellLevel") || fs::exists(fs::path(meshDir) / "pointLevel"))
            io::refuse(kTool, "hexRef8 refinement data (cellLevel/pointLevel)");
        // (OpenFOAM 14 leaves the zone files as they were: the original
        // cells, faces and points.)
        if (of13 && io::foundationVersion() < 14 &&
            (!extras.cellZones.empty() || !extras.faceZones.empty() || !extras.pointZones.empty()))
            io::refuse(kTool, "zones in an OpenFOAM 13 case (the mirrored mesh drops them)");
        const std::vector<PPoint> oldPts = readMeshPointsDouble(meshDir);
        const label nOldPoints = mesh.nPoints(), nOldFaces = mesh.nFaces(), nOldInternal = mesh.nInternalFaces();
        const label nOldCells = mesh.nCells;

        // Info prints at the controlDict's writePrecision.
        std::cout << std::setprecision(control.writePrecision);
        if (!of13)
            std::cout << "Mirroring mesh at origin:(" << origin[0] << ' ' << origin[1] << ' ' << origin[2]
                      << ") normal:(" << n[0] << ' ' << n[1] << ' ' << n[2] << ")\n";
        // Points.
        std::vector<PPoint> pts(oldPts);
        std::vector<label> mirrorPoint(static_cast<std::size_t>(nOldPoints));
        const double denom = dot(n, n) >= 0 ? dot(n, n) + 1e-300 : dot(n, n) - 1e-300;
        for (label p = 0; p < nOldPoints; ++p) {
            const PPoint& q = oldPts[static_cast<std::size_t>(p)];
            const double alpha =
                ((origin[0] - q[0]) * n[0] + (origin[1] - q[1]) * n[1] + (origin[2] - q[2]) * n[2]) / denom;
            if (std::fabs(alpha) > planeTol) {
                pts.push_back({q[0] + 2.0 * alpha * n[0], q[1] + 2.0 * alpha * n[1], q[2] + 2.0 * alpha * n[2]});
                mirrorPoint[static_cast<std::size_t>(p)] = static_cast<label>(pts.size() - 1);
            } else {
                // A point on the plane is not mirrored. OpenFOAM's "adjust
                // plane location" writes to the next free slot, not to the
                // point, so the point stays as read.
                mirrorPoint[static_cast<std::size_t>(p)] = p;
            }
        }
        std::cout << "Mirroring points. Old points: " << nOldPoints << " New points: " << pts.size() << "\n";

        auto faceOf = [&](label f) {
            const label* v = mesh.face(f);
            return std::vector<label>(v, v + mesh.faceSize(f));
        };
        auto mirrored = [&](const std::vector<label>& f) {
            std::vector<label> m(f.size());
            m[0] = mirrorPoint[static_cast<std::size_t>(f[0])];
            for (std::size_t i = 1; i < f.size(); ++i) m[i] = mirrorPoint[static_cast<std::size_t>(f[f.size() - i])];
            return m;
        };

        // Faces per cell: owned internal faces, then on-plane boundary faces.
        std::vector<std::vector<label>> cellFaces(static_cast<std::size_t>(nOldCells));
        for (label f = 0; f < nOldInternal; ++f) cellFaces[static_cast<std::size_t>(mesh.owner[f])].push_back(f);
        std::vector<char> inserted(static_cast<std::size_t>(nOldFaces), 0);
        std::cout << "Mirroring faces. Old faces: " << nOldFaces;
        for (const Patch& pp : mesh.patches) {
            // polyPatch::coupled(): cyclic and processor families (cyclicAMI
            // says false).
            if (pp.type == "cyclic" || pp.type == "cyclicSlip" || pp.type == "nonuniformTransformCyclic" ||
                pp.type == "processor" || pp.type == "processorCyclic")
                std::cout << "--> FOAM Warning : \n    From function Foam::mirrorFvMesh::mirrorFvMesh(const "
                             "Foam::IOobject&, const Foam::IOdictionary&)\n    in file mirrorFvMesh.C at line 190\n"
                             "    Found coupled patch "
                          << pp.name
                          << "\n    Mirroring faces on coupled patches destroys the ordering. This might be fixed by "
                             "running a dummy createPatch afterwards.\n";
            for (label f = pp.start; f < pp.start + pp.size; ++f) {
                const std::vector<label> of = faceOf(f);
                std::vector<label> mf(of.size());
                for (std::size_t i = 0; i < of.size(); ++i) mf[i] = mirrorPoint[static_cast<std::size_t>(of[i])];
                if (of == mf) {
                    cellFaces[static_cast<std::size_t>(mesh.owner[f])].push_back(f);
                    inserted[static_cast<std::size_t>(f)] = 1;
                }
            }
        }
        std::vector<std::vector<label>> newFaces;
        std::vector<label> master(static_cast<std::size_t>(nOldFaces), -1),
            mirror(static_cast<std::size_t>(nOldFaces), -1);
        for (const auto& cf : cellFaces)
            for (label f : cf) {
                master[static_cast<std::size_t>(f)] = static_cast<label>(newFaces.size());
                newFaces.push_back(faceOf(f));
            }
        for (label f = 0; f < nOldInternal; ++f) {
            mirror[static_cast<std::size_t>(f)] = static_cast<label>(newFaces.size());
            newFaces.push_back(mirrored(faceOf(f)));
        }
        std::vector<label> pStart(mesh.patches.size()), pSize(mesh.patches.size(), 0);
        for (std::size_t p = 0; p < mesh.patches.size(); ++p) {
            const Patch& pp = mesh.patches[p];
            pStart[p] = static_cast<label>(newFaces.size());
            for (label f = pp.start; f < pp.start + pp.size; ++f)
                if (!inserted[static_cast<std::size_t>(f)]) {
                    master[static_cast<std::size_t>(f)] = static_cast<label>(newFaces.size());
                    newFaces.push_back(faceOf(f));
                }
            for (label f = pp.start; f < pp.start + pp.size; ++f) {
                if (!inserted[static_cast<std::size_t>(f)]) {
                    mirror[static_cast<std::size_t>(f)] = static_cast<label>(newFaces.size());
                    newFaces.push_back(mirrored(faceOf(f)));
                } else {
                    mirror[static_cast<std::size_t>(f)] = master[static_cast<std::size_t>(f)];
                }
            }
            pSize[p] = static_cast<label>(newFaces.size()) - pStart[p];
        }
        std::cout << " New faces: " << newFaces.size() << "\n";
        // OpenFOAM 13 drops the patches left without faces.
        std::vector<std::size_t> kept;
        for (std::size_t p = 0; p < mesh.patches.size(); ++p)
            if (!of13 || pSize[p] > 0) kept.push_back(p);
        std::cout << "Mirroring patches. Old patches: " << mesh.patches.size() << " New patches: " << kept.size()
                  << "\n";
        std::cout << (of13 ? "Mirroring cells.  Old cells: " : "Mirroring cells. Old cells: ") << nOldCells
                  << " New cells: " << 2 * nOldCells << "\n";

        // Owner/neighbour from the cells (originals, then mirrors): the
        // first cell to list a face owns it.
        const std::size_t nF = newFaces.size();
        std::vector<label> own(nF, -1), nei(nF, -1);
        auto addCell = [&](label c, label f) {
            if (own[static_cast<std::size_t>(f)] == -1)
                own[static_cast<std::size_t>(f)] = c;
            else
                nei[static_cast<std::size_t>(f)] = c;
        };
        std::vector<std::vector<label>> oldCellFaces(static_cast<std::size_t>(nOldCells));
        for (label f = 0; f < nOldFaces; ++f) {
            oldCellFaces[static_cast<std::size_t>(mesh.owner[f])].push_back(f);
            if (f < nOldInternal) oldCellFaces[static_cast<std::size_t>(mesh.neighbour[f])].push_back(f);
        }
        // OpenFOAM's cell face lists: the order only decides ownership,
        // which is the lowest cell either way.
        for (label c = 0; c < nOldCells; ++c)
            for (label f : oldCellFaces[static_cast<std::size_t>(c)]) addCell(c, master[static_cast<std::size_t>(f)]);
        for (label c = 0; c < nOldCells; ++c)
            for (label f : oldCellFaces[static_cast<std::size_t>(c)])
                addCell(nOldCells + c, mirror[static_cast<std::size_t>(f)]);

        PolyMesh out;
        out.nCells = 2 * nOldCells;
        out.points.reserve(pts.size());
        for (const PPoint& q : pts)
            out.points.push_back(Vec3{static_cast<scalar>(q[0]), static_cast<scalar>(q[1]), static_cast<scalar>(q[2])});
        out.faceOffsets.push_back(0);
        label nInternal = 0;
        for (std::size_t f = 0; f < nF; ++f) {
            for (label v : newFaces[f]) out.faceVertices.push_back(v);
            out.faceOffsets.push_back(static_cast<label>(out.faceVertices.size()));
            out.owner.push_back(own[f]);
            if (nei[f] >= 0) {
                if (static_cast<label>(f) != nInternal)
                    throw std::runtime_error("mirrored mesh: internal faces are not first");
                out.neighbour.push_back(nei[f]);
                ++nInternal;
            }
        }
        io::MeshExtras ox;
        for (std::size_t p : kept) {
            Patch np = mesh.patches[p];
            np.start = pStart[p];
            np.size = pSize[p];
            out.patches.push_back(np);
            ox.patches.push_back(extras.patches[p]);
        }

        // OpenFOAM builds the new mesh before writing it; cyclic halves that
        // no longer match in size (one half merged on the plane) abort there.
        for (std::size_t p = 0; p < out.patches.size(); ++p) {
            if (out.patches[p].type != "cyclic") continue;
            const io::Entry* e = ox.patches[p].dict.findEntry("neighbourPatch");
            if (!e || e->stream().empty()) continue;
            const std::string nb = e->stream().front().toString();
            for (const Patch& q : out.patches)
                if (q.name == nb && q.size != out.patches[p].size)
                    io::refuse(kTool, "cyclic patch " + out.patches[p].name +
                                          " whose halves differ in size after "
                                          "mirroring (OpenFOAM aborts)");
        }
        io::WriteOptions wo = control.writeOptions();
        wo.precision = std::max(10, wo.precision > 0 ? wo.precision : 6);
        std::string location;
        fs::path outDir;
        if (overwrite) {
            outDir = meshDir;
            location = (fs::path("constant") / meshPath / "polyMesh").string();
        } else {
            const std::string tname = io::timeName(control.startTime + control.deltaT, control);
            outDir = root / tname / meshPath / "polyMesh";
            location = (fs::path(tname) / meshPath / "polyMesh").string();
        }
        std::cout << "Mirroring cell shapes.\n\nCreating new mesh\nWriting mirrored mesh\n";
        fs::create_directories(outDir);
        io::writePolyMesh(out, outDir.string(), wo, &ox, location);
        if (!of13) {  // (OpenFOAM 13 writes no empty zone files)
            io::writeZones({}, (outDir / "cellZones").string(), "regIOobject", "cellLabels", wo, location);
            io::writeZones({}, (outDir / "faceZones").string(), "regIOobject", "faceLabels", wo, location);
            io::writeZones({}, (outDir / "pointZones").string(), "regIOobject", "pointLabels", wo, location);
        }
        std::cout << (of13 ? "End\n" : "End\n\n");
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela mirrorMesh):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
