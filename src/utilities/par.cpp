// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// `vela decomposePar` and `vela reconstructPar`: OpenFOAM's utilities for
// splitting a case into processor<N>/ directories and joining the fields
// back. Layout and values follow OpenFOAM v1912 (see decomposition.cpp for
// the mesh): processor patches of volume fields hold the cell value across
// the face, surface fields change sign on the neighbour side, patch entries
// that are lists (value, refValue, inletValue, gradient, ...) are split
// face by face, sets and zones keep the members on each processor, and
// <time>/uniform/ is copied.
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <map>
#include <memory>
#include <regex>
#include <set>
#include <stdexcept>

#include "decomposition.hpp"
#include "field_files.hpp"
#include "par_hooks.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/file_handler.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/values.hpp"
#include "vela/io/writer.hpp"
#include "vela/lagrangian/track_mesh.hpp"
#include "vela/lagrangian/tracking.hpp"
#include "vela/utilities/cloud_files.hpp"
#include "vela/utilities/decompose_par.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

// The numbers of an entry ((a b c), tensors, scalars), or `def` if absent.
std::vector<double> entryNumbers(const io::Dictionary& d, const std::string& key, std::vector<double> def,
                                 std::size_t n, const std::string& where, const char* tool) {
    const io::Entry* e = d.findEntry(key, false, false);
    if (!e) {
        if (def.empty()) throw std::runtime_error(where + ": entry '" + key + "' missing");
        return def;
    }
    if (!e->isStream()) throw std::runtime_error(where + ": entry '" + key + "' is not a value");
    std::vector<double> v;
    for (const io::Token& t : e->stream()) {
        if (t.isNumber())
            v.push_back(t.number());
        else if (!t.isPunct('(') && !t.isPunct(')'))
            io::refuse(tool, where + ": entry '" + key + "' is not a plain value");
    }
    if (v.size() != n) throw std::runtime_error(where + ": entry '" + key + "' has the wrong size");
    return v;
}

std::string numbersText(const std::vector<double>& v, int precision) {
    std::string s;
    if (v.size() > 1) s += "(";
    for (std::size_t i = 0; i < v.size(); ++i) {
        if (i) s += " ";
        io::appendScalar(s, v[i], precision);
    }
    if (v.size() > 1) s += ")";
    return s;
}

bool switchValue(const io::Dictionary& d, const std::string& key, bool def) {
    const io::Entry* e = d.findEntry(key, false, false);
    if (!e || !e->isStream() || e->stream().empty()) return def;
    const io::Token& t = e->stream()[0];
    if (t.isNumber()) return t.number() != 0;
    const std::string& w = t.text;
    return w == "true" || w == "on" || w == "yes" || w == "y" || w == "t";
}

// sixDoFRigidBodyDisplacementPointPatchVectorField (libsixDoFRigidBodyMotion)
// as v1912 writes it after reading it with a value: rho [rhoInf] [g], the
// motion state, the body, restraints, constraints and solver (initialPoints
// and value follow, per processor).
io::Dictionary sixDoFPointForm(const io::Dictionary& d, int prec, const std::string& where, const char* tool) {
    using V = std::vector<double>;
    const V zero3{0, 0, 0}, eye{1, 0, 0, 0, 1, 0, 0, 0, 1};
    io::Dictionary out;
    out.setText("type", "sixDoFRigidBodyDisplacement");
    if (const io::Entry* e = d.findEntry("patchType", false, false)) out.set("patchType", e->stream());
    const std::string rho = d.getOrDefault<std::string>("rho", "rho");
    out.setText("rho", rho);
    if (rho == "rhoInf") out.setText("rhoInf", numbersText(entryNumbers(d, "rhoInf", {}, 1, where, tool), prec));
    if (d.findEntry("g", false, false)) out.setText("g", numbersText(entryNumbers(d, "g", {}, 3, where, tool), prec));
    const V com = d.findEntry("initialCentreOfMass", false, false)
                      ? entryNumbers(d, "initialCentreOfMass", {}, 3, where, tool)
                      : entryNumbers(d, "centreOfMass", {}, 3, where, tool);
    const V orientation = entryNumbers(d, "orientation", eye, 9, where, tool);
    const V q0 = d.findEntry("initialOrientation", false, false)
                     ? entryNumbers(d, "initialOrientation", {}, 9, where, tool)
                     : orientation;
    const double mass = entryNumbers(d, "mass", {}, 1, where, tool)[0];
    V inertia = entryNumbers(d, "momentOfInertia", {}, 3, where, tool);
    V cofr = d.findEntry("centreOfRotation", false, false) ? entryNumbers(d, "centreOfRotation", {}, 3, where, tool)
                                                           : entryNumbers(d, "centreOfMass", zero3, 3, where, tool);
    // Restraints and constraints (dictionary entries only, in order).
    io::Dictionary restraints, constraints;
    bool anyRestraint = false, anyConstraint = false;
    V initialCofR = com;
    if (const io::Dictionary* rd = d.findDict("restraints")) {
        for (const io::Entry* e : rd->entries()) {
            if (!e->isDict()) continue;
            const io::Dictionary& r = e->dict();
            const std::string t = r.get<std::string>("sixDoFRigidBodyMotionRestraint");
            const std::string w = where + ": restraint " + e->keyword();
            io::Dictionary o;
            o.setText("sixDoFRigidBodyMotionRestraint", t);
            auto num = [&](const char* k, std::size_t n) {
                o.setText(k, numbersText(entryNumbers(r, k, {}, n, w, tool), prec));
            };
            auto unitAxis = [&](const char* k) {
                V a = entryNumbers(r, k, {}, 3, w, tool);
                const double m = std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
                if (m > 1e-300)
                    for (double& x : a) x /= m;
                o.setText(k, numbersText(a, prec));
            };
            if (t == "linearSpring") {
                num("anchor", 3);
                num("refAttachmentPt", 3);
                num("stiffness", 1);
                num("damping", 1);
                num("restLength", 1);
            } else if (t == "linearDamper" || t == "sphericalAngularDamper") {
                num("coeff", 1);
            } else if (t == "linearAxialAngularSpring" || t == "sphericalAngularSpring") {
                o.setText("referenceOrientation",
                          numbersText(entryNumbers(r, "referenceOrientation", eye, 9, w, tool), prec));
                if (t == "linearAxialAngularSpring") unitAxis("axis");
                num("stiffness", 1);
                num("damping", 1);
            } else if (t == "linearSpringDamper") {
                num("refAttachmentPt", 3);
                const double psi = entryNumbers(r, "psi", {1.0}, 1, w, tool)[0];
                o.setText("psi", numbersText({psi}, prec));
                num("wn", 1);
                num("restLength", 1);
                num("numberOfChains", 1);
                // v1912 writes psi a second time when it is not 1 (a duplicate key).
                if (psi != 1.0) io::refuse(tool, w + ": linearSpringDamper psi other than 1 (written twice)");
                const double frelax = entryNumbers(r, "frelax", {0.8}, 1, w, tool)[0];
                if (frelax != 0.8) o.setText("frelax", numbersText({frelax}, prec));
            } else {
                io::refuse(tool, w + ": sixDoF restraint " + t);
            }
            restraints.set(e->keyword(), o);
            anyRestraint = true;
        }
    }
    if (const io::Dictionary* cd = d.findDict("constraints")) {
        for (const io::Entry* e : cd->entries()) {
            if (!e->isDict()) continue;
            const io::Dictionary& c = e->dict();
            const std::string t = c.get<std::string>("sixDoFRigidBodyMotionConstraint");
            const std::string w = where + ": constraint " + e->keyword();
            io::Dictionary o;
            o.setText("sixDoFRigidBodyMotionConstraint", t);
            auto centre = [&] {
                const V cr = entryNumbers(c, "centreOfRotation", com, 3, w, tool);
                initialCofR = cr;
                o.setText("centreOfRotation", numbersText(cr, prec));
            };
            auto unit = [&](const char* k, bool normalise) {
                V a = entryNumbers(c, k, {}, 3, w, tool);
                const double m = std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
                if (normalise && m > 1e-300)
                    for (double& x : a) x /= m;
                o.setText(k, numbersText(a, prec));
            };
            if (t == "line") {
                centre();
                unit("direction", true);
            } else if (t == "point") {
                centre();
            } else if (t == "plane") {
                centre();
                unit("normal", false);
            } else if (t == "axis") {
                unit("axis", true);
            } else if (t != "orientation") {
                io::refuse(tool, w + ": sixDoF constraint " + t);
            }
            constraints.set(e->keyword(), o);
            anyConstraint = true;
        }
    }
    if (d.findDict("constraints") || d.findDict("restraints")) {
        // Parallel axes: inertia about the centre of rotation.
        const V R{com[0] - initialCofR[0], com[1] - initialCofR[1], com[2] - initialCofR[2]};
        const double m2 = R[0] * R[0] + R[1] * R[1] + R[2] * R[2];
        if (m2 > 1e-300) {
            for (int i = 0; i < 3; ++i) inertia[i] += mass * (m2 - R[i] * R[i]);
            if (!d.findEntry("centreOfRotation", false, false)) cofr = initialCofR;
        }
    }
    out.setText("centreOfRotation", numbersText(cofr, prec));
    out.setText("orientation", numbersText(orientation, prec));
    out.setText("velocity", numbersText(entryNumbers(d, "velocity", zero3, 3, where, tool), prec));
    out.setText("acceleration", numbersText(entryNumbers(d, "acceleration", zero3, 3, where, tool), prec));
    out.setText("angularMomentum", numbersText(entryNumbers(d, "angularMomentum", zero3, 3, where, tool), prec));
    out.setText("torque", numbersText(entryNumbers(d, "torque", zero3, 3, where, tool), prec));
    out.setText("centreOfMass", numbersText(com, prec));
    out.setText("initialOrientation", numbersText(q0, prec));
    out.setText("mass", numbersText({mass}, prec));
    out.setText("momentOfInertia", numbersText(inertia, prec));
    out.setText("accelerationRelaxation",
                numbersText(entryNumbers(d, "accelerationRelaxation", {1.0}, 1, where, tool), prec));
    out.setText("accelerationDamping",
                numbersText(entryNumbers(d, "accelerationDamping", {1.0}, 1, where, tool), prec));
    out.setText("report", switchValue(d, "report", false) ? "1" : "0");
    if (anyRestraint) out.set("restraints", restraints);
    if (anyConstraint) out.set("constraints", constraints);
    const io::Dictionary* sd = d.findDict("solver");
    if (!sd) throw std::runtime_error(where + ": sub-dictionary 'solver' missing");
    out.set("solver", *sd);
    return out;
}

// The top-level entries a GeometricField writes besides its values.
io::Dictionary orientedOnly(const io::Dictionary& extra) {
    io::Dictionary d;
    if (const io::Entry* e = extra.findEntry("oriented", false, false); e && e->isStream())
        d.set("oriented", e->stream());
    return d;
}

// Point patch field types decomposePar's libraries define (OpenFOAM,
// finiteVolume, meshTools, dynamicMesh); others are read as generic.
const std::set<std::string>& realPointPatchTypes() {
    static const std::set<std::string> s = {"calculated",
                                            "codedFixedValue",
                                            "cyclic",
                                            "cyclicACMI",
                                            "cyclicAMI",
                                            "cyclicSlip",
                                            "empty",
                                            "exprValue",
                                            "fixedNormalSlip",
                                            "fixedValue",
                                            "nonuniformTransformCyclic",
                                            "processor",
                                            "processorCyclic",
                                            "slip",
                                            "solidBodyMotionDisplacement",
                                            "symmetry",
                                            "symmetryPlane",
                                            "timeVaryingUniformFixedValue",
                                            "value",
                                            "wedge",
                                            "zeroGradient"};
    return s;
}

// The ones deriving from valuePointPatchField (write a value entry).
const std::set<std::string>& valuePointPatchTypes() {
    static const std::set<std::string> s = {"codedFixedValue",
                                            "exprValue",
                                            "fixedValue",
                                            "solidBodyMotionDisplacement",
                                            "timeVaryingUniformFixedValue",
                                            "value"};
    return s;
}

io::WriteOptions asciiOpts(const io::ControlDict& c) {
    io::WriteOptions o = c.writeOptions();
    return o;
}

void writeLabelList(const fs::path& path, const char* cls, const std::string& object, const std::string& location,
                    const std::vector<label>& v, const io::WriteOptions& opts) {
    std::string s = io::fileHeader(cls, location, object, opts);
    io::appendLabelList(s, v.data(), v.size(), opts);
    s += io::fileFooter();
    io::writeFileContents(path.string(), s, opts.compress);
}

void copyDir(const fs::path& from, const fs::path& to) {
    std::error_code ec;
    fs::create_directories(to, ec);
    fs::copy(from, to, fs::copy_options::recursive | fs::copy_options::overwrite_existing, ec);
    if (ec) throw std::runtime_error("cannot copy " + from.string() + " to " + to.string() + ": " + ec.message());
}

// DimensionedFields of a time directory (class vol<Type>Field::Internal):
// name -> class.
std::map<std::string, std::string> internalFieldsIn(const fs::path& dir) {
    std::map<std::string, std::string> out;
    std::error_code ec;
    for (const auto& e : fs::directory_iterator(dir, ec)) {
        if (!e.is_regular_file(ec)) continue;
        std::string name = e.path().filename().string();
        if (name.size() > 3 && name.compare(name.size() - 3, 3, ".gz") == 0) name.resize(name.size() - 3);
        const std::string cls = fieldClass((dir / name).string());
        const std::string suffix = "::Internal";
        if (cls.size() > suffix.size() && cls.rfind("vol", 0) == 0 &&
            cls.compare(cls.size() - suffix.size(), suffix.size(), suffix) == 0 &&
            io::fieldComponents(cls.substr(0, cls.size() - suffix.size())) > 0)
            out[name] = cls;
    }
    return out;
}

struct Args {
    std::string caseDir = ".";
    std::string dict;
    std::string time;
    bool latest = false, noZero = false, withZero = false, force = false, noSets = false, newTimes = false,
         cellDist = false, copyUniform = false;
    std::vector<std::string> fields;
};

bool parseArgs(const std::vector<std::string>& args, Args& a, const char* tool, bool decompose) {
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string& s = args[i];
        auto value = [&]() -> std::string {
            if (i + 1 >= args.size()) throw std::runtime_error(s + " needs a value");
            return args[++i];
        };
        if (s == "-case")
            a.caseDir = value();
        else if (s == "-decomposeParDict" && decompose)
            a.dict = value();
        else if (s == "-time")
            a.time = value();
        else if (s == "-latestTime")
            a.latest = true;
        else if (s == "-noZero")
            a.noZero = true;
        else if (s == "-force" && decompose)
            a.force = true;
        else if (s == "-withZero" && !decompose)
            a.withZero = true;
        else if (s == "-cellDist" && decompose)
            a.cellDist = true;
        else if (s == "-copyUniform" && decompose)
            a.copyUniform = true;  // <time>/uniform is copied in any case
        else if (s == "-noSets" && decompose)
            a.noSets = true;
        else if (s == "-newTimes" && !decompose)
            a.newTimes = true;
        else if (s == "-fields" && !decompose) {
            std::string v = value();
            for (char& ch : v)
                if (ch == '(' || ch == ')') ch = ' ';
            std::size_t p = 0;
            while (p < v.size()) {
                while (p < v.size() && v[p] == ' ') ++p;
                const std::size_t e = std::min(v.find(' ', p), v.size());
                if (e > p) a.fields.push_back(v.substr(p, e - p));
                p = e;
            }
        } else if (s == "-help" || s == "-h" || s == "--help") {
            if (decompose)
                std::cout << "Usage: vela decomposePar [-case <dir>] [-decomposeParDict <file>] [-force]\n"
                             "                         [-time <ranges>] [-latestTime] [-noZero] [-noSets] [-cellDist]\n"
                             "Split the mesh and fields into processor<N>/ (system/decomposeParDict: method\n"
                             "simple, hierarchical or manual).\n";
            else
                std::cout << "Usage: vela reconstructPar [-case <dir>] [-time <ranges>] [-latestTime] [-noZero]\n"
                             "                           [-withZero] [-newTimes] [-fields '(U p)']\n"
                             "Join the processor<N>/ fields of every time except 0 (or the selected ones) into\n"
                             "the case.\n";
            return false;
        } else {
            throw std::runtime_error(std::string("unknown option ") + s + " (vela " + tool + " -help)");
        }
    }
    return true;
}

}  // namespace

// ------------------------------------------------------------- decomposePar

int runDecomposePar(const std::vector<std::string>& argv) { return runDecomposeParWith(argv, nullptr); }

int runDecomposeParWith(const std::vector<std::string>& argv, const ParHooks* hooks) {
    Args a;
    const char* tool = hooks ? hooks->tool : "decomposePar";
    try {
        if (!parseArgs(argv, a, "decomposePar", true)) return 0;
        const fs::path root(a.caseDir);
        const io::ControlDict control = io::readControlDict(a.caseDir);
        const std::string dictPath = a.dict.empty() ? (root / "system/decomposeParDict").string() : a.dict;
        const io::Dictionary dict = io::readDictionary(dictPath);
        const int nProcs = dict.get<int>("numberOfSubdomains");
        if (nProcs < 1) throw std::runtime_error(dictPath + ": numberOfSubdomains must be at least 1");
        for (const char* k :
             {"constraints", "preservePatches", "preserveFaceZones", "preserveBaffles", "singleProcessorFaceSets"}) {
            if (dict.found(k)) io::refuse(tool, std::string(k) + " in decomposeParDict");
        }
        std::error_code ec;
        if (fs::exists(root / "processor0", ec) || io::fileHandler::hasCollated(a.caseDir)) {
            if (!a.force) {
                throw std::runtime_error(
                    "Case is already decomposed with processor directories; use -force to "
                    "remove them first");
            }
            for (const auto& e : fs::directory_iterator(root, ec)) {
                const std::string n = e.path().filename().string();
                if (n.rfind("processor", 0) == 0 && e.is_directory()) fs::remove_all(e.path(), ec);
            }
        }

        std::cout << "Create mesh\n\nCalculating distribution of cells\n";
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(a.caseDir), &extras);
        const MeshGeometry geo = computeGeometry(mesh);
        std::string method;
        if (hooks) {
            // Methods whose split VelaCFD reproduces exactly.
            const std::string m = dict.get<std::string>("method");
            if (m != "simple" && m != "hierarchical" && m != "manual") io::refuse(tool, "method " + m);
        }
        const std::vector<label> cellProc =
            decomposeCells(dict, a.caseDir, mesh, geo, nProcs, method, hooks != nullptr);
        std::cout << "Selecting decompositionMethod " << method << " [" << nProcs << "]\n\n";
        if (method == "scotch") {
            std::cout << "Note: approximated [method scotch]: the split is balanced and valid but not the cells "
                         "OpenFOAM's scotch would choose\n\n";
        }
        std::cout << "Finished decomposition\n\nDistributing cells to processors\n\nConstructing processor meshes\n";
        const std::vector<ProcMesh> procs = splitMesh(mesh, extras, cellProc, nProcs);
        if (a.cellDist) {
            const io::WriteOptions o = asciiOpts(control);
            const std::string t = io::startTimeDir(a.caseDir, control).name;
            io::FieldData f;
            f.name = "cellDist";
            f.className = "volScalarField";
            f.nComponents = 1;
            f.internalUniform = false;
            for (label c : cellProc) f.internal.push_back(static_cast<double>(c));
            for (const Patch& pp : mesh.patches) {
                io::PatchFieldData pd;
                pd.name = pp.name;
                pd.type = io::isConstraintPatchType(pp.type) ? pp.type : "zeroGradient";
                pd.dict.setText("type", pd.type);
                f.patches.push_back(std::move(pd));
            }
            std::error_code e2;
            fs::create_directories(root / t, e2);
            io::writeField((root / t / "cellDist").string(), f, t, o);
            std::cout << "\nWrote decomposition as volScalarField to cellDist for visualization.\n";
            writeLabelList(root / "constant/cellDecomposition", "labelList", "cellDecomposition", "constant", cellProc,
                           o);
            std::cout << "Wrote decomposition to \"" << (root / "constant/cellDecomposition").string()
                      << "\" for use in manual decomposition.\n";
        }

        io::WriteOptions opts = asciiOpts(control);
        // redistributePar raises the precision before writing.
        if (hooks && hooks->minPrecision > 0 && opts.precision > 0)
            opts.precision = std::max(opts.precision, hooks->minPrecision);
        const std::string loc = "constant/polyMesh";
        // v2412 point patches (constant/polyMesh/pointMesh/boundary, from
        // surfaceMeshExtract): each processor gets the mesh's patches, the
        // meshPoint patches restricted to its points, then its processor
        // patches. As v2412's meshPointPatch mapping, each kept constraint
        // becomes one constraint (1) of the same direction.
        std::vector<io::PointBoundaryPatch> pointPatches;
        const fs::path pointBoundary = root / "constant/polyMesh/pointMesh/boundary";
        if (fs::exists(pointBoundary, ec)) pointPatches = io::readPointMeshBoundary(pointBoundary.string());
        std::size_t totalProcFaces = 0, maxCells = 0;
        for (int p = 0; p < nProcs; ++p) {
            const ProcMesh& pm = procs[p];
            const fs::path dir = root / ("processor" + std::to_string(p));
            const fs::path pmDir = dir / "constant/polyMesh";
            io::writePolyMesh(pm.mesh, pmDir.string(), opts, &pm.extras);
            writeLabelList(pmDir / "cellProcAddressing", "labelList", "cellProcAddressing", loc, pm.cellAddr, opts);
            writeLabelList(pmDir / "pointProcAddressing", "labelList", "pointProcAddressing", loc, pm.pointAddr, opts);
            std::vector<label> fpa;
            for (const auto& f : pm.faces) fpa.push_back(f.flip ? -(f.orig + 1) : f.orig + 1);
            writeLabelList(pmDir / "faceProcAddressing", "labelList", "faceProcAddressing", loc, fpa, opts);
            writeLabelList(pmDir / "boundaryProcAddressing", "labelList", "boundaryProcAddressing", loc, pm.patchAddr,
                           opts);
            if (!pointPatches.empty()) {
                std::vector<label> local(static_cast<std::size_t>(mesh.nPoints()), -1);
                for (std::size_t k = 0; k < pm.pointAddr.size(); ++k)
                    local[static_cast<std::size_t>(pm.pointAddr[k])] = static_cast<label>(k);
                std::vector<io::PointBoundaryPatch> out;
                std::vector<label> addr;
                for (std::size_t q = 0; q < pm.mesh.patches.size(); ++q) {
                    if (pm.patchAddr[q] < 0) continue;
                    const std::string& name = pm.mesh.patches[q].name;
                    std::size_t j = 0;
                    while (j < pointPatches.size() && pointPatches[j].name != name) ++j;
                    if (j == pointPatches.size())
                        throw std::runtime_error(pointBoundary.string() + ": no point patch " + name);
                    out.push_back(pointPatches[j]);
                    addr.push_back(static_cast<label>(j));
                }
                for (std::size_t j = 0; j < pointPatches.size(); ++j) {
                    const io::PointBoundaryPatch& sp = pointPatches[j];
                    if (!sp.meshPoint) continue;
                    io::PointBoundaryPatch lp;
                    lp.name = sp.name;
                    lp.meshPoint = true;
                    for (std::size_t k = 0; k < sp.meshPoints.size(); ++k) {
                        const label l = local[static_cast<std::size_t>(sp.meshPoints[k])];
                        if (l < 0) continue;
                        lp.meshPoints.push_back(l);
                        lp.constraints.emplace_back(1, sp.constraints[k].second);
                    }
                    out.push_back(std::move(lp));
                    addr.push_back(static_cast<label>(j));
                }
                for (std::size_t q = 0; q < pm.mesh.patches.size(); ++q) {
                    if (pm.patchAddr[q] >= 0) continue;
                    io::PointBoundaryPatch lp;
                    lp.name = pm.mesh.patches[q].name;
                    lp.dict.setText("type", pm.mesh.patches[q].type);
                    lp.dict.setText("inGroups", "1(" + pm.mesh.patches[q].type + ")");
                    out.push_back(std::move(lp));
                    addr.push_back(-1);
                }
                const fs::path ppDir = pmDir / "pointMesh";
                fs::create_directories(ppDir, ec);
                io::writePointMeshBoundary((ppDir / "boundary").string(), out, opts);
                writeLabelList(ppDir / "boundaryProcAddressing", "labelList", "boundaryProcAddressing",
                               "constant/polyMesh/pointMesh", addr, opts);
            }
            std::cout << "\nProcessor " << p << "\n    Number of cells = " << pm.mesh.nCells << "\n";
            std::size_t nProcFaces = 0, nProcPatches = 0;
            for (std::size_t q = 0; q < pm.mesh.patches.size(); ++q) {
                if (pm.patchAddr[q] >= 0) continue;
                const Patch& pp = pm.mesh.patches[q];
                std::cout << "    Number of faces shared with processor "
                          << pm.extras.patches[q].dict.get<std::string>("neighbProcNo") << " = " << pp.size << "\n";
                nProcFaces += static_cast<std::size_t>(pp.size);
                ++nProcPatches;
            }
            std::cout << "    Number of processor patches = " << nProcPatches
                      << "\n    Number of processor faces = " << nProcFaces
                      << "\n    Number of boundary faces = " << pm.mesh.nBoundaryFaces() - nProcFaces << "\n";
            totalProcFaces += nProcFaces;
            maxCells = std::max(maxCells, pm.cellAddr.size());
        }
        std::cout << "\nNumber of processor faces = " << totalProcFaces / 2 << "\nMax number of cells = " << maxCells
                  << "\n";
        if (hooks && hooks->meshesWritten) hooks->meshesWritten(mesh, extras, cellProc, procs);

        // Sets.
        const fs::path setsDir = fs::path(io::polyMeshDir(a.caseDir)) / "sets";
        if (!a.noSets && fs::is_directory(setsDir, ec)) {
            for (const auto& e : fs::directory_iterator(setsDir, ec)) {
                if (!e.is_regular_file()) continue;
                std::string name = e.path().filename().string();
                if (name.size() > 3 && name.compare(name.size() - 3, 3, ".gz") == 0) name.resize(name.size() - 3);
                const std::string cls = fieldClass((setsDir / name).string());
                if (cls != "cellSet" && cls != "faceSet" && cls != "pointSet") continue;
                const auto labels = io::readSetLabels((setsDir / name).string());
                for (int p = 0; p < nProcs; ++p) {
                    const ProcMesh& pm = procs[p];
                    std::map<label, label> back;
                    if (cls == "cellSet")
                        for (std::size_t i = 0; i < pm.cellAddr.size(); ++i)
                            back[pm.cellAddr[i]] = static_cast<label>(i);
                    else if (cls == "pointSet")
                        for (std::size_t i = 0; i < pm.pointAddr.size(); ++i)
                            back[pm.pointAddr[i]] = static_cast<label>(i);
                    else
                        for (std::size_t i = 0; i < pm.faces.size(); ++i)
                            back.emplace(pm.faces[i].orig, static_cast<label>(i));
                    std::vector<label> out;
                    for (label l : labels) {
                        auto it = back.find(l);
                        if (it != back.end()) out.push_back(it->second);
                    }
                    std::sort(out.begin(), out.end());
                    const fs::path d = root / ("processor" + std::to_string(p)) / "constant/polyMesh/sets";
                    fs::create_directories(d, ec);
                    writeLabelList(d / name, cls.c_str(), name, "constant/polyMesh/sets", out, opts);
                }
            }
        }

        // Fields.
        const std::vector<std::string> libNames = controlDictLibNames(root, a.caseDir);
        for (const std::string& t : selectTimes(a.caseDir, control, a.latest, a.noZero, a.time)) {
            std::cout << "\nTime = " << t << "\n\n";
            const fs::path tdir = root / t;
            setFunction1Time(t == "constant" ? 0.0 : std::stod(t));
            for (const auto& [name, cls] : fieldsIn(tdir, true)) {
                if (a.cellDist && name == "cellDist") continue;  // written by this run
                const FieldKind kind = kindOf(cls);
                if (hooks && hooks->skipPointFields && kind == FieldKind::point) continue;
                const std::string path = (tdir / name).string();
                std::vector<label> sizes;
                for (const auto& patch : mesh.patches) sizes.push_back(patch.size);
                const long long nValues = kind == FieldKind::vol       ? mesh.nCells
                                          : kind == FieldKind::surface ? mesh.nInternalFaces()
                                                                       : mesh.nPoints();
                io::ParseOptions po;
                po.caseDir = a.caseDir;
                // Point fields also hold the meshPoint patches (after the
                // mesh's patches here).
                std::vector<io::PatchInfo> pointInfos;
                const bool withMeshPoints = kind == FieldKind::point && !pointPatches.empty();
                if (withMeshPoints) {
                    pointInfos = extras.patches;
                    for (const io::PointBoundaryPatch& bp : pointPatches) {
                        if (!bp.meshPoint) continue;
                        io::PatchInfo info;
                        info.name = bp.name;
                        info.type = "meshPoint";
                        pointInfos.push_back(info);
                    }
                }
                io::FieldData f = io::readField(path, withMeshPoints ? &pointInfos : &extras.patches,
                                                kind == FieldKind::point ? nullptr : &sizes, nValues, po);
                if (!(hooks && hooks->field) && kind != FieldKind::surface) {
                    // Types a controlDict library defines are constructed as
                    // themselves (their written form): only point
                    // uniformFixedValue (fvMotionSolvers) is decoded.
                    for (std::size_t q = 0; q < f.patches.size(); ++q) {
                        if (q >= mesh.patches.size()) break;  // meshPoint patches: as read
                        if (kind == FieldKind::point && f.patches[q].type == "uniformFixedValue" &&
                            !f.patches[q].hasValue && mesh.patches[q].type != "empty" &&
                            libraryPatchType(cls, "uniformFixedValue", libNames) == LibraryPatchType::library) {
                            // uniformFixedValuePointPatchField without a value evaluates
                            // in its constructor: its points of the internal field take
                            // f(t), patch by patch (empty point patches have no points).
                            const std::vector<double> v =
                                evaluateFunction1(f.patches[q].dict, "uniformValue", f.nComponents, tool,
                                                  path + ": patch " + f.patches[q].name);
                            std::vector<double> in = f.internalValues(static_cast<std::size_t>(nValues));
                            const Patch& mp = mesh.patches[q];
                            for (label fi = mp.start; fi < mp.start + mp.size; ++fi)
                                for (label k = 0; k < mesh.faceSize(fi); ++k)
                                    for (int c = 0; c < f.nComponents; ++c)
                                        in[static_cast<std::size_t>(mesh.face(fi)[k]) * f.nComponents + c] = v[c];
                            f.internal = std::move(in);
                            f.internalUniform = false;
                        }
                        if (kind == FieldKind::point) {
                            // pointPatchField::New: a field type that does not match a
                            // constraint patch's type is replaced by the constraint type.
                            static const std::set<std::string> constraint = {
                                "empty",     "symmetryPlane",  "symmetry",
                                "wedge",     "cyclic",         "cyclicSlip",
                                "cyclicAMI", "cyclicACMI",     "nonuniformTransformCyclic",
                                "processor", "processorCyclic"};
                            io::PatchFieldData& pd = f.patches[q];
                            const std::string& meshType = mesh.patches[q].type;
                            const io::Entry* pte = pd.dict.findEntry("patchType", false, false);
                            const bool samePatchType = pte && pte->isStream() && pte->stream().size() == 1 &&
                                                       pte->stream()[0].text == meshType;
                            if (constraint.count(meshType) && pd.type != meshType && !samePatchType) {
                                pd.type = meshType;
                                pd.dict = io::Dictionary();
                                pd.dict.setText("type", meshType);
                                pd.hasValue = false;
                                pd.value.clear();
                                pd.valueInPlace = false;
                            }
                        }
                        const std::string& pt = f.patches[q].type;
                        if (kind == FieldKind::point && pt == "solidBodyMotionDisplacement") continue;
                        const LibraryPatchType how = libraryPatchType(cls, pt, libNames);
                        if (how == LibraryPatchType::unknown)
                            io::refuse(tool, path + ": patch type " + pt +
                                                 " with controlDict libs whose patch field types are not known");
                        if (how == LibraryPatchType::library && kind == FieldKind::point &&
                            pt == "sixDoFRigidBodyDisplacement" && !f.patches[q].hasValue)
                            io::refuse(tool, path + ": patch " + f.patches[q].name +
                                                 ": sixDoFRigidBodyDisplacement without a value (its constructor "
                                                 "solves a motion step)");
                        if (how == LibraryPatchType::library && kind == FieldKind::point && pt != "uniformFixedValue" &&
                            pt != "sixDoFRigidBodyDisplacement")
                            io::refuse(tool,
                                       path + ": patch type " + pt +
                                           " (a controlDict library defines it; its written form is not decoded)");
                    }
                }
                if (!(hooks && hooks->field) && kind == FieldKind::vol) {
                    // decomposePar reads finiteVolume patch types as themselves
                    // (library types stay generic, as read).
                    const auto original = f.internalValues(static_cast<std::size_t>(mesh.nCells));
                    rewritePatchesAsRead(f, original, f.nComponents, mesh, opts, path, tool, f.name);
                    decomposeLibraryForms(f, path, mesh, opts, libNames, tool);
                }
                if (hooks && hooks->field) hooks->field(f, kind, path, mesh, extras);
                const int nc = f.nComponents;
                const auto internal = f.internalValues(static_cast<std::size_t>(nValues));
                // Full per-face values of the original patches, and their list entries.
                std::vector<std::vector<double>> pv(mesh.patches.size());
                std::vector<std::vector<ListEntry>> le(mesh.patches.size());
                std::vector<std::vector<std::vector<double>>> lv(mesh.patches.size());
                if (kind != FieldKind::point) {
                    for (std::size_t q = 0; q < mesh.patches.size(); ++q) {
                        const auto n = static_cast<std::size_t>(mesh.patches[q].size);
                        if (f.patches[q].hasValue && f.patches[q].type != "empty") pv[q] = f.patchValues(q, n);
                        le[q] = listEntries(f.patches[q].dict, tool);
                        for (const auto& e : le[q])
                            lv[q].push_back(io::readPatchEntry(f.patches[q].dict, e.key, e.nc, n));
                    }
                } else {
                    for (std::size_t q = 0; q < f.patches.size(); ++q)
                        if (!(f.patches[q].type == "sixDoFRigidBodyDisplacement" && !(hooks && hooks->field) &&
                              libraryPatchType(cls, f.patches[q].type, libNames) == LibraryPatchType::library) &&
                            (!listEntries(f.patches[q].dict, tool).empty() ||
                             (f.patches[q].hasValue && !f.patches[q].valueUniform)))
                            io::refuse(tool, path + ": point field with per-point patch values");
                }
                for (int p = 0; p < nProcs; ++p) {
                    const ProcMesh& pm = procs[p];
                    io::FieldData out = f;
                    // A new GeometricField: dimensions, oriented, internalField
                    // and boundaryField only (other top-level entries are dropped).
                    out.extra = orientedOnly(f.extra);
                    out.patches.clear();
                    out.internalUniform = false;
                    out.internal.clear();
                    if (kind == FieldKind::vol) {
                        for (label c : pm.cellAddr)
                            for (int k = 0; k < nc; ++k) out.internal.push_back(internal[c * nc + k]);
                    } else if (kind == FieldKind::point) {
                        for (label q : pm.pointAddr)
                            for (int k = 0; k < nc; ++k) out.internal.push_back(internal[q * nc + k]);
                    } else {
                        for (label fi = 0; fi < pm.mesh.nInternalFaces(); ++fi)
                            for (int k = 0; k < nc; ++k) out.internal.push_back(internal[pm.faces[fi].orig * nc + k]);
                    }
                    bool meshPointsAdded = false;
                    for (std::size_t q = 0; q < pm.mesh.patches.size(); ++q) {
                        const Patch& pp = pm.mesh.patches[q];
                        if (withMeshPoints && !meshPointsAdded && pm.patchAddr[q] < 0) {
                            // v2412 pointBoundaryMesh order: the meshPoint patches
                            // before the processor patches, as read.
                            for (std::size_t j = mesh.patches.size(); j < f.patches.size(); ++j)
                                out.patches.push_back(f.patches[j]);
                            meshPointsAdded = true;
                        }
                        io::PatchFieldData pd;
                        pd.name = pp.name;
                        pd.valueUniform = false;
                        const label orig = pm.patchAddr[q];
                        if (orig >= 0) {
                            const io::PatchFieldData& src = f.patches[orig];
                            pd.type = src.type;
                            pd.dict = src.dict;
                            pd.typeInPlace = src.typeInPlace;
                            if (kind == FieldKind::point) {
                                pd.hasValue = src.hasValue;
                                pd.value = src.value;
                                pd.valueUniform = src.valueUniform;
                                if (src.type == "uniformFixedValue" && !(hooks && hooks->field) &&
                                    libraryPatchType(cls, src.type, libNames) == LibraryPatchType::library) {
                                    // uniformFixedValuePointPatchField: value = f(t)
                                    // (written before its Function1).
                                    const std::string where = path + ": patch " + pp.name;
                                    const std::vector<double> v =
                                        evaluateFunction1(src.dict, "uniformValue", nc, tool, where);
                                    io::Dictionary out;
                                    out.setText("type", src.type);
                                    if (const io::Entry* e = src.dict.findEntry("patchType", false, false))
                                        out.set("patchType", e->stream());
                                    const char* lt = nc == 1   ? "scalar"
                                                     : nc == 3 ? "vector"
                                                     : nc == 6 ? "symmTensor"
                                                               : "tensor";
                                    out.setText("value",
                                                dictFieldText(pp.size > 0 ? v : std::vector<double>{}, nc, lt, opts));
                                    writeFunction1(src.dict, "uniformValue", nc, out, tool, where);
                                    pd.dict = std::move(out);
                                    pd.hasValue = true;
                                    pd.valueInPlace = true;
                                } else if (src.type == "sixDoFRigidBodyDisplacement" && !(hooks && hooks->field) &&
                                           libraryPatchType(cls, src.type, libNames) == LibraryPatchType::library) {
                                    // The body, then initialPoints (the patch's initial local
                                    // points, mapped) and value, both per processor point.
                                    const std::string where = path + ": patch " + pp.name;
                                    io::Dictionary out = sixDoFPointForm(src.dict, opts.precision, where, tool);
                                    const PolyMesh& om = mesh;
                                    const Patch& op = om.patches[orig];
                                    // Local points (first use over the faces) of a face range.
                                    auto localPoints = [](const PolyMesh& m, const Patch& pa) {
                                        std::vector<label> lp;
                                        std::map<label, label> seen;
                                        for (label fi = pa.start; fi < pa.start + pa.size; ++fi)
                                            for (label k = 0; k < m.faceSize(fi); ++k) {
                                                const label v = m.face(fi)[k];
                                                if (seen.emplace(v, static_cast<label>(lp.size())).second)
                                                    lp.push_back(v);
                                            }
                                        return std::pair{lp, seen};
                                    };
                                    const auto oPts = localPoints(om, op);
                                    const std::vector<label>& oLocal = oPts.first;
                                    const std::map<label, label>& oIndex = oPts.second;
                                    const auto pPts = localPoints(pm.mesh, pp);
                                    const std::vector<label>& pLocal = pPts.first;
                                    std::vector<label> map;  // proc local point -> original local point
                                    for (label v : pLocal) map.push_back(oIndex.at(pm.pointAddr[v]));
                                    auto mapped = [&](const std::string& key) -> std::vector<double> {
                                        // A list over the original patch's points, or uniform.
                                        const std::vector<double> all =
                                            io::readPatchEntry(src.dict, key, 3, static_cast<label>(oLocal.size()));
                                        std::vector<double> v;
                                        for (label i : map)
                                            for (int k = 0; k < 3; ++k)
                                                v.push_back(all[static_cast<std::size_t>(i) * 3 + k]);
                                        return v;
                                    };
                                    std::vector<double> ip;
                                    if (src.dict.findEntry("initialPoints", false, false)) {
                                        ip = mapped("initialPoints");
                                    } else {
                                        for (label v : pLocal) {
                                            const auto& x = om.points[static_cast<std::size_t>(pm.pointAddr[v])];
                                            ip.push_back(double(x.x));
                                            ip.push_back(double(x.y));
                                            ip.push_back(double(x.z));
                                        }
                                    }
                                    out.setText("initialPoints", dictFieldText(ip, 3, "vector", opts));
                                    out.setText("value", dictFieldText(mapped("value"), 3, "vector", opts));
                                    pd.dict = std::move(out);
                                    pd.hasValue = true;
                                    pd.valueInPlace = true;
                                } else if (!realPointPatchTypes().count(src.type)) {
                                    // genericPointPatchField: every entry as read, in place.
                                    pd.valueInPlace = src.hasValue && pd.dict.found("value");
                                } else if (!valuePointPatchTypes().count(src.type)) {
                                    // Not a valuePointPatchField: no value entry.
                                    pd.hasValue = false;
                                    pd.value.clear();
                                } else if (pp.size == 0 && src.hasValue) {
                                    // A real value patch field without points: an empty list.
                                    pd.value.clear();
                                    pd.valueUniform = false;
                                }
                            } else if (src.type == "empty") {
                                // Empty patches hold no values (surface fields write `nonuniform 0()`).
                                pd.hasValue = src.hasValue;
                            } else {
                                const label o0 = mesh.patches[orig].start;
                                std::vector<label> local;
                                for (label i = 0; i < pp.size; ++i) local.push_back(pm.faces[pp.start + i].orig - o0);
                                if (src.hasValue) {
                                    pd.hasValue = true;
                                    for (label i : local)
                                        for (int k = 0; k < nc; ++k) pd.value.push_back(pv[orig][i * nc + k]);
                                }
                                for (std::size_t e = 0; e < le[orig].size(); ++e) {
                                    const int enc = le[orig][e].nc;
                                    std::vector<double> v;
                                    for (label i : local)
                                        for (int k = 0; k < enc; ++k) v.push_back(lv[orig][e][i * enc + k]);
                                    pd.dict.setText(le[orig][e].key, listText(v, enc, le[orig][e].type, opts));
                                }
                                if (pp.size == 0) {
                                    // Field entries of a patch without faces on this
                                    // processor are empty lists, uniform ones too; a generic
                                    // (library) patch field writes its uniform entries as read.
                                    const char* empty = opts.binary ? "nonuniform 0" : "nonuniform 0()";
                                    // (redistributePar: types no known library defines.)
                                    const bool generic =
                                        !finiteVolumeTypes().count(pd.type) &&
                                        (hooks && hooks->field ? !anyLibraryPatchType(f.className, pd.type)
                                                               : libraryPatchType(f.className, pd.type, libNames) !=
                                                                     LibraryPatchType::library);
                                    std::vector<std::string> keys;
                                    for (const io::Entry* e : pd.dict.entries())
                                        if (e->isStream() && !e->stream().empty() && e->keyword() != "value" &&
                                            ((!generic && e->stream()[0].isWord("uniform")) ||
                                             e->stream()[0].isWord("nonuniform")))
                                            keys.push_back(e->keyword());
                                    for (const std::string& k : keys) pd.dict.setText(k, empty);
                                    // fixedNormalInletOutletVelocity's normalVelocity patch field.
                                    if (const io::Entry* nv = pd.dict.findEntry("normalVelocity", false, false);
                                        pd.type == "fixedNormalInletOutletVelocity" && nv && nv->isDict() &&
                                        nv->dict().findEntry("value", false, false)) {
                                        io::Dictionary nd = nv->dict();
                                        nd.setText("value", empty);
                                        pd.dict.set("normalVelocity", nd);
                                    }
                                }
                                // Types writing their value in place (fanPressure): the
                                // dict's value entry holds this processor's values.
                                if (src.valueInPlace && src.hasValue && pd.dict.found("value")) {
                                    pd.valueInPlace = true;
                                    const char* lt = nc == 1   ? "scalar"
                                                     : nc == 3 ? "vector"
                                                     : nc == 6 ? "symmTensor"
                                                               : "tensor";
                                    pd.dict.setText("value", pp.size > 0   ? entryText(pd.value, nc, lt, opts)
                                                             : opts.binary ? "nonuniform 0"
                                                                           : "nonuniform 0()");
                                }
                                if (hooks && hooks->procPatch) hooks->procPatch(pd, src, p, pp.size, opts);
                            }
                        } else {
                            pd.type = pp.type;
                            pd.dict.setText("type", pp.type);
                            if (kind != FieldKind::point) {
                                pd.hasValue = true;
                                for (label i = 0; i < pp.size; ++i) {
                                    const ProcFace& pf = pm.faces[pp.start + i];
                                    if (kind == FieldKind::vol) {
                                        // processor: the cell across; processorCyclic: this side's
                                        // own cell, as v1912 decomposePar writes.
                                        const label c = pp.type == "processor" || (hooks && hooks->procCyclicNeighbour)
                                                            ? pf.otherCell
                                                            : mesh.owner[pf.orig];
                                        for (int k = 0; k < nc; ++k) pd.value.push_back(internal[c * nc + k]);
                                    } else if (pp.type == "processor") {
                                        const double s = pf.flip ? -1.0 : 1.0;
                                        for (int k = 0; k < nc; ++k) pd.value.push_back(s * internal[pf.orig * nc + k]);
                                    } else {
                                        // processorCyclic: the cyclic face's own value.
                                        const label rp = pm.referPatch[q];
                                        const label i0 = pf.orig - mesh.patches[rp].start;
                                        if (pv[rp].empty())
                                            throw std::runtime_error(path + ": cyclic patch without values");
                                        for (int k = 0; k < nc; ++k) pd.value.push_back(pv[rp][i0 * nc + k]);
                                    }
                                }
                            }
                        }
                        out.patches.push_back(std::move(pd));
                    }
                    if (withMeshPoints && !meshPointsAdded)
                        for (std::size_t j = mesh.patches.size(); j < f.patches.size(); ++j)
                            out.patches.push_back(f.patches[j]);
                    const fs::path pdir = root / ("processor" + std::to_string(p)) / t;
                    fs::create_directories(pdir, ec);
                    io::writeField((pdir / name).string(), out, t, opts);
                }
            }
            // DimensionedFields (vol<Type>Field::Internal): the cell values.
            for (const auto& [name, cls] : internalFieldsIn(tdir)) {
                const io::FieldData f = io::readField((tdir / name).string(), nullptr, nullptr, mesh.nCells);
                const auto all = f.internalValues(static_cast<std::size_t>(mesh.nCells));
                const int nc = f.nComponents;
                for (int p = 0; p < nProcs; ++p) {
                    io::FieldData out = f;
                    out.internal.clear();
                    out.internalUniform = false;
                    for (label c : procs[p].cellAddr)
                        for (int k = 0; k < nc; ++k) out.internal.push_back(all[c * nc + k]);
                    const fs::path pdir = root / ("processor" + std::to_string(p)) / t;
                    fs::create_directories(pdir, ec);
                    io::writeField((pdir / name).string(), out, t, opts);
                }
            }
            // Clouds (lagrangianFieldDecomposer): each processor takes the
            // particles of its cells, in the order of its cells and, within
            // a cell, of the cloud; the tet face becomes the processor's
            // face and the tet point is reversed where the face's
            // orientation relative to the cell differs (particle::procTetPt).
            for (const auto& e : fs::directory_iterator(tdir / "lagrangian", ec)) {
                if (!e.is_directory(ec)) continue;
                const std::string cloudName = e.path().filename().string();
                const fs::path cdir = e.path();
                if (!io::fileExists((cdir / "coordinates").string())) {
                    if (io::fileExists((cdir / "positions").string()))
                        io::refuse(tool, (cdir / "positions").string() + " without coordinates (pre-v1712 clouds)");
                    continue;
                }
                std::cout << "Identified lagrangian data set: " << cloudName << "\n";
                const cloud::ListFile coords = cloud::readList((cdir / "coordinates").string());
                const std::size_t np = coords.size();
                std::vector<std::vector<std::size_t>> inCell(static_cast<std::size_t>(mesh.nCells));
                for (std::size_t k = 0; k < np; ++k) {
                    const long long c = coords.l[3 * k];
                    if (c < 0 || c >= mesh.nCells)
                        throw std::runtime_error((cdir / "coordinates").string() + ": illegal cell number " +
                                                 std::to_string(c) + " for particle " + std::to_string(k));
                    inCell[static_cast<std::size_t>(c)].push_back(k);
                }
                std::vector<std::pair<std::string, cloud::ListFile>> others;
                {
                    std::vector<fs::path> files;
                    for (const auto& fe : fs::directory_iterator(cdir, ec))
                        if (fe.is_regular_file(ec)) files.push_back(fe.path());
                    std::sort(files.begin(), files.end());
                    for (const fs::path& f : files) {
                        const std::string n = f.filename().string();
                        if (n == "coordinates") continue;
                        if (n == "positions") continue;  // v1912 writes coordinates only
                        const std::string cls = fieldClass(f.string());
                        if (!cloud::supported(cls, n)) io::refuse(tool, f.string() + ": cloud file of class " + cls);
                        others.emplace_back(n, cloud::readList(f.string()));
                        if (others.back().second.size() != np)
                            throw std::runtime_error(f.string() + ": " + std::to_string(others.back().second.size()) +
                                                     " values for " + std::to_string(np) + " particles");
                    }
                }
                for (int p = 0; p < nProcs; ++p) {
                    const ProcMesh& pm = procs[p];
                    // global face -> processor face (the first holding it)
                    std::map<label, label> faceOf;
                    for (std::size_t pf = 0; pf < pm.faces.size(); ++pf)
                        faceOf.emplace(pm.faces[pf].orig, static_cast<label>(pf));
                    std::vector<std::size_t> order;
                    cloud::ListFile pc = cloud::emptyLike(coords);
                    for (std::size_t pcell = 0; pcell < pm.cellAddr.size(); ++pcell) {
                        for (std::size_t k : inCell[static_cast<std::size_t>(pm.cellAddr[pcell])]) {
                            order.push_back(k);
                            const label gc = static_cast<label>(coords.l[3 * k]);
                            const label gf = static_cast<label>(coords.l[3 * k + 1]);
                            const label pt = static_cast<label>(coords.l[3 * k + 2]);
                            const auto it = faceOf.find(gf);
                            if (it == faceOf.end())
                                throw std::runtime_error("cloud " + cloudName + ": face lookup failure");
                            const label pf = it->second;
                            const bool sameSide =
                                (mesh.owner[gf] == gc) == (pm.mesh.owner[pf] == static_cast<label>(pcell));
                            for (int q = 0; q < 4; ++q) pc.s.push_back(coords.s[4 * k + q]);
                            pc.l.push_back(static_cast<long long>(pcell));
                            pc.l.push_back(pf);
                            pc.l.push_back(sameSide ? pt : pm.mesh.faceSize(pf) - 1 - pt);
                        }
                    }
                    if (order.empty()) continue;  // no particles: no cloud directory
                    const fs::path pdir = root / ("processor" + std::to_string(p)) / t / "lagrangian" / cloudName;
                    fs::create_directories(pdir, ec);
                    const std::string loc = t + "/lagrangian/" + cloudName;
                    cloud::writeList((pdir / "coordinates").string(), pc, loc, opts);
                    for (const auto& [n, lf] : others) {
                        cloud::ListFile part = cloud::emptyLike(lf);
                        for (std::size_t k : order) cloud::appendElement(part, lf, k);
                        cloud::writeList((pdir / n).string(), part, loc, opts);
                    }
                }
            }
            if (fs::is_directory(tdir / "uniform", ec))
                for (int p = 0; p < nProcs; ++p)
                    copyDir(tdir / "uniform", root / ("processor" + std::to_string(p)) / t / "uniform");
            for (int p = 0; p < nProcs; ++p) std::cout << "Processor " << p << ": field transfer\n";
        }
        if (io::fileHandler::settings().kind == io::fileHandler::Kind::collated) {
            // -fileHandler collated: processors<n>/ (one file per object)
            // instead of the processor<N>/ directories.
            auto procDir = [&](int p) { return (root / ("processor" + std::to_string(p))).string(); };
            io::fileHandler::collateSerial(a.caseDir, nProcs, procDir);
            for (int p = 0; p < nProcs; ++p) fs::remove_all(procDir(p), ec);
        }
        std::cout << "\nEnd\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela " << tool << "):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

// ------------------------------------------------------------ reconstructPar

int runReconstructPar(const std::vector<std::string>& argv) { return runReconstructParWith(argv, nullptr); }

int runReconstructParWith(const std::vector<std::string>& argv, const ParHooks* hooks) {
    Args a;
    const char* tool = hooks ? hooks->tool : "reconstructPar";
    try {
        if (!parseArgs(argv, a, "reconstructPar", false)) return 0;
        const fs::path root(a.caseDir);
        std::error_code ec;
        // Collated processors<n>[_a-b] directories (any -fileHandler, as
        // OpenFOAM reads either): every processor's files staged in a
        // processor directory first.
        struct Stage {
            ~Stage() { io::fileHandler::endStage(); }
        } stage;
        int nProcs = 0;
        if (io::fileHandler::hasCollated(a.caseDir)) {
            nProcs = io::fileHandler::nProcessors(a.caseDir);
            io::fileHandler::beginStage(a.caseDir, nProcs);
        } else {
            while (fs::is_directory(root / ("processor" + std::to_string(nProcs)), ec)) ++nProcs;
        }
        if (nProcs == 0) throw std::runtime_error("No processor* directories found in " + a.caseDir);
        auto procDir = [&](int p) { return fs::path(io::fileHandler::processorDir(a.caseDir, p)); };
        io::MeshExtras extras;
        const PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(a.caseDir), &extras);
        struct Proc {
            PolyMesh mesh;
            io::MeshExtras extras;
            std::vector<label> cellAddr, pointAddr, faceAddr, patchAddr;
        };
        std::vector<Proc> procs(static_cast<std::size_t>(nProcs));
        for (int p = 0; p < nProcs; ++p) {
            const std::string d = (procDir(p) / "constant/polyMesh").string();
            procs[p].mesh = io::readPolyMesh(d, &procs[p].extras, false);
            procs[p].cellAddr = io::readSetLabels(d + "/cellProcAddressing");
            procs[p].faceAddr = io::readSetLabels(d + "/faceProcAddressing");
            procs[p].pointAddr = io::readSetLabels(d + "/pointProcAddressing");
            procs[p].patchAddr = io::readSetLabels(d + "/boundaryProcAddressing");
        }
        std::cout << "Reconstructing fields for mesh region0\n";
        const io::ControlDict control = io::readControlDict(a.caseDir);
        const io::WriteOptions opts = control.writeOptions();
        // Times: those of processor0.
        const fs::path p0 = procDir(0);
        std::vector<std::string> times;
        {
            const auto all = io::listTimes(p0.string());
            if (a.latest) {
                if (!all.empty()) times.push_back(all.back().name);
            } else if (!a.time.empty()) {
                io::ControlDict c0 = control;
                times = selectTimes(p0.string(), c0, false, false, a.time);
            } else {
                // v1912 leaves 0/ out unless -withZero (-noZero wins).
                for (const auto& t : all)
                    if (t.value != 0 || (a.withZero && !a.noZero)) times.push_back(t.name);
            }
        }
        if (times.empty()) std::cout << "No times selected\n";
        // The whole mesh's tets, for the reconstructed clouds' positions.
        std::unique_ptr<MeshGeometry> trackGeo;
        std::unique_ptr<lagrangian::TrackMesh> track;
        // Processor meshes written to time directories (redistributePar
        // between processor counts): the mesh each processor has at a time
        // (its addressing into the undecomposed mesh).
        std::map<std::string, std::unique_ptr<Proc>> instances;
        auto procAtTime = [&](int p, const std::string& t) -> const Proc& {
            const std::string inst = io::meshInstanceDir(procDir(p).string(), "", t);
            if (fs::path(inst).parent_path().filename() == "constant") return procs[static_cast<std::size_t>(p)];
            auto it = instances.find(inst);
            if (it == instances.end()) {
                auto pr = std::make_unique<Proc>();
                pr->mesh = io::readPolyMesh(inst, &pr->extras, false);
                pr->cellAddr = io::readSetLabels(inst + "/cellProcAddressing");
                pr->faceAddr = io::readSetLabels(inst + "/faceProcAddressing");
                pr->pointAddr = io::readSetLabels(inst + "/pointProcAddressing");
                pr->patchAddr = io::readSetLabels(inst + "/boundaryProcAddressing");
                it = instances.emplace(inst, std::move(pr)).first;
            }
            return *it->second;
        };
        for (const std::string& t : times) {
            if (a.newTimes && fs::is_directory(root / t, ec)) continue;
            std::cout << "\nTime = " << t << "\n\n";
            const fs::path tdir = root / t;
            setFunction1Time(t == "constant" ? 0.0 : std::stod(t));
            fs::create_directories(tdir, ec);
            for (const auto& [name, cls] : fieldsIn(p0 / t, true)) {
                if (!a.fields.empty() && std::find(a.fields.begin(), a.fields.end(), name) == a.fields.end()) continue;
                const FieldKind kind = kindOf(cls);
                if (hooks && hooks->skipPointFields && kind == FieldKind::point) continue;
                const int nc = io::fieldComponents(cls);
                const std::size_t nValues =
                    static_cast<std::size_t>(kind == FieldKind::vol       ? mesh.nCells
                                             : kind == FieldKind::surface ? mesh.nInternalFaces()
                                                                          : mesh.nPoints());
                io::FieldData out;
                out.internal.assign(nValues * nc, 0.0);
                out.internalUniform = false;
                const std::size_t nPatches = mesh.patches.size();
                std::vector<io::PatchFieldData> pds(nPatches);
                std::vector<bool> haveDict(nPatches, false);
                std::vector<std::vector<ListEntry>> le(nPatches);
                std::vector<std::vector<std::vector<double>>> lv(nPatches);
                // Face count of the patch on the first processor holding it
                // (whose patch field the reconstructed one is cloned from).
                std::vector<label> firstSize(nPatches, -1);
                for (std::size_t q = 0; q < nPatches; ++q) {
                    pds[q].name = mesh.patches[q].name;
                    pds[q].valueUniform = false;
                }
                for (int p = 0; p < nProcs; ++p) {
                    const Proc& pr = procAtTime(p, t);
                    std::vector<label> sizes;
                    for (const auto& patch : pr.mesh.patches) sizes.push_back(patch.size);
                    const std::string path = (procDir(p) / t / name).string();
                    // A processor without cells (redistributed onto more
                    // processors) may have no fields.
                    if (pr.mesh.nCells == 0 && !io::fileExists(path)) continue;
                    if (!io::fileExists(path)) throw std::runtime_error("missing " + path);
                    const long long nv = kind == FieldKind::vol       ? pr.mesh.nCells
                                         : kind == FieldKind::surface ? pr.mesh.nInternalFaces()
                                                                      : pr.mesh.nPoints();
                    const io::FieldData f =
                        io::readField(path, &pr.extras.patches, kind == FieldKind::point ? nullptr : &sizes, nv);
                    if (p == 0) {
                        out.name = f.name;
                        out.className = f.className;
                        out.nComponents = f.nComponents;
                        out.dimensions = f.dimensions;
                        out.extra = orientedOnly(f.extra);
                    }
                    const auto in = f.internalValues(static_cast<std::size_t>(nv));
                    if (kind == FieldKind::vol) {
                        for (std::size_t i = 0; i < pr.cellAddr.size(); ++i)
                            for (int k = 0; k < nc; ++k) out.internal[pr.cellAddr[i] * nc + k] = in[i * nc + k];
                    } else if (kind == FieldKind::point) {
                        for (std::size_t i = 0; i < pr.pointAddr.size(); ++i)
                            for (int k = 0; k < nc; ++k) out.internal[pr.pointAddr[i] * nc + k] = in[i * nc + k];
                    } else {
                        // A negative entry: the face flipped (renumberMesh);
                        // the value changes sign (every surface field, as
                        // v1912's reconstructFvSurfaceField does).
                        for (label i = 0; i < pr.mesh.nInternalFaces(); ++i) {
                            const label fa = pr.faceAddr[i];
                            const label g = std::abs(fa) - 1;
                            const double sgn = fa < 0 ? -1.0 : 1.0;
                            for (int k = 0; k < nc; ++k) out.internal[g * nc + k] = sgn * in[i * nc + k];
                        }
                    }
                    for (std::size_t q = 0; q < pr.mesh.patches.size(); ++q) {
                        const Patch& pp = pr.mesh.patches[q];
                        const label orig = q < pr.patchAddr.size() ? pr.patchAddr[q] : -1;
                        const io::PatchFieldData& src = f.patches[q];
                        if (orig < 0) {
                            // Surface fields: the owner side holds the internal face value.
                            if (kind == FieldKind::surface && pp.type == "processor") {
                                const auto v = f.patchValues(q, static_cast<std::size_t>(pp.size));
                                for (label i = 0; i < pp.size; ++i) {
                                    const label g = pr.faceAddr[pp.start + i];
                                    if (g > 0)
                                        for (int k = 0; k < nc; ++k) out.internal[(g - 1) * nc + k] = v[i * nc + k];
                                }
                            } else if (kind == FieldKind::surface && pp.type == "processorCyclic") {
                                const auto v = f.patchValues(q, static_cast<std::size_t>(pp.size));
                                std::string refer;
                                pr.extras.patches[q].dict.readIfPresent("referPatch", refer);
                                for (std::size_t r = 0; r < nPatches; ++r) {
                                    if (mesh.patches[r].name != refer) continue;
                                    auto& dst = pds[r];
                                    if (dst.value.empty())
                                        dst.value.assign(static_cast<std::size_t>(mesh.patches[r].size) * nc, 0.0);
                                    for (label i = 0; i < pp.size; ++i) {
                                        const label g = std::abs(pr.faceAddr[pp.start + i]) - 1 - mesh.patches[r].start;
                                        for (int k = 0; k < nc; ++k) dst.value[g * nc + k] = v[i * nc + k];
                                    }
                                }
                            }
                            continue;
                        }
                        auto& dst = pds[orig];
                        if (firstSize[orig] < 0) firstSize[orig] = pp.size;
                        const auto n = static_cast<std::size_t>(mesh.patches[orig].size);
                        if (!haveDict[orig] && (pp.size > 0 || p == nProcs - 1)) {
                            haveDict[orig] = true;
                            const bool hadValue = !dst.value.empty();
                            std::vector<double> keep = dst.value;
                            dst.type = src.type;
                            dst.dict = src.dict;
                            dst.hasValue = src.hasValue || hadValue;
                            if (kind == FieldKind::point) {
                                dst.value = src.value;
                                dst.valueUniform = src.valueUniform;
                            } else if (src.type == "empty") {
                                dst.value.clear();  // surface fields keep `value nonuniform 0()`
                            } else {
                                dst.value = hadValue ? keep : std::vector<double>(dst.hasValue ? n * nc : 0, 0.0);
                                le[orig] = listEntries(src.dict, "reconstructPar");
                                for (const auto& e : le[orig]) lv[orig].push_back(std::vector<double>(n * e.nc, 0.0));
                            }
                        }
                        if (kind == FieldKind::point || pp.size == 0 || dst.type == "empty") continue;
                        const label o0 = mesh.patches[orig].start;
                        const auto v =
                            src.hasValue ? f.patchValues(q, static_cast<std::size_t>(pp.size)) : std::vector<double>();
                        if (dst.value.size() < n * nc && src.hasValue)
                            dst.value.assign(n * nc, 0.0), dst.hasValue = true;
                        for (label i = 0; i < pp.size; ++i) {
                            const label g = std::abs(pr.faceAddr[pp.start + i]) - 1 - o0;
                            if (src.hasValue)
                                for (int k = 0; k < nc; ++k) dst.value[g * nc + k] = v[i * nc + k];
                        }
                        for (std::size_t e = 0; e < le[orig].size(); ++e) {
                            const int enc = le[orig][e].nc;
                            const auto ev =
                                io::readPatchEntry(src.dict, le[orig][e].key, enc, static_cast<std::size_t>(pp.size));
                            for (label i = 0; i < pp.size; ++i) {
                                const label g = std::abs(pr.faceAddr[pp.start + i]) - 1 - o0;
                                for (int k = 0; k < enc; ++k) lv[orig][e][g * enc + k] = ev[i * enc + k];
                            }
                        }
                    }
                }
                for (std::size_t q = 0; q < nPatches; ++q) {
                    // uniformFixedValue's constant uniformValue (a PatchFunction1
                    // ConstantField) read on a patch without faces is Zero.
                    if (firstSize[q] == 0 && pds[q].type == "uniformFixedValue")
                        if (const io::Entry* e = pds[q].dict.findEntry("uniformValue", false, false);
                            e && e->isStream() && !e->stream().empty() && e->stream()[0].isWord("constant")) {
                            io::TokenList z = e->stream();
                            for (io::Token& tk : z)
                                if (tk.isNumber()) tk = io::Token::makeLabel(0);
                            pds[q].dict.set("uniformValue", z);
                        }
                    for (std::size_t e = 0; e < le[q].size(); ++e)
                        pds[q].dict.setText(le[q][e].key, listText(lv[q][e], le[q][e].nc, le[q][e].type, opts));
                    if (pds[q].type.empty()) {
                        pds[q].type = mesh.patches[q].type == "empty" ? "empty" : "calculated";
                        pds[q].dict.setText("type", pds[q].type);
                    }
                    if (pds[q].type != "empty") pds[q].hasValue = pds[q].hasValue && !pds[q].value.empty();
                }
                out.patches = std::move(pds);
                if (hooks && hooks->field) hooks->field(out, kind, (tdir / name).string(), mesh, extras);
                std::cout << "    Reconstructing " << cls << " " << name << "\n";
                io::writeField((tdir / name).string(), out, t, opts);
            }
            // DimensionedFields (vol<Type>Field::Internal): the cell values.
            for (const auto& [name, cls] : internalFieldsIn(p0 / t)) {
                if (!a.fields.empty() && std::find(a.fields.begin(), a.fields.end(), name) == a.fields.end()) continue;
                io::FieldData out;
                for (int p = 0; p < nProcs; ++p) {
                    const Proc& pr = procAtTime(p, t);
                    const std::string path = (procDir(p) / t / name).string();
                    if (pr.mesh.nCells == 0 && !io::fileExists(path)) continue;
                    if (!io::fileExists(path)) throw std::runtime_error("missing " + path);
                    const io::FieldData f = io::readField(path, nullptr, nullptr, pr.mesh.nCells);
                    const int nc = f.nComponents;
                    if (p == 0) {
                        out = f;
                        out.internal.assign(static_cast<std::size_t>(mesh.nCells) * nc, 0.0);
                        out.internalUniform = false;
                    }
                    const auto in = f.internalValues(static_cast<std::size_t>(pr.mesh.nCells));
                    for (std::size_t i = 0; i < pr.cellAddr.size(); ++i)
                        for (int k = 0; k < nc; ++k) out.internal[pr.cellAddr[i] * nc + k] = in[i * nc + k];
                }
                std::cout << "    Reconstructing " << cls << " " << name << "\n";
                io::writeField((tdir / name).string(), out, t, opts);
            }
            // Clouds (lagrangianReconstructor): the particles of processor
            // 0, 1, ... in turn; cell and tet face mapped to the whole mesh,
            // the tet point reversed where the face's orientation relative
            // to the cell differs (particle::procTetPt); the barycentric
            // coordinates kept. positions is recomputed on the whole mesh.
            std::set<std::string> clouds;
            for (int p = 0; p < nProcs; ++p)
                for (const auto& e : fs::directory_iterator(procDir(p) / t / "lagrangian", ec))
                    if (e.is_directory(ec)) clouds.insert(e.path().filename().string());
            for (const std::string& cloudName : clouds) {
                bool any = false;
                for (int p = 0; p < nProcs && !any; ++p)
                    any = io::fileExists((procDir(p) / t / "lagrangian" / cloudName / "coordinates").string());
                if (!any) continue;
                std::cout << "Reconstructing lagrangian fields for cloud " << cloudName << "\n";
                const std::string loc = t + "/lagrangian/" + cloudName;
                const fs::path outDir = tdir / "lagrangian" / cloudName;
                fs::create_directories(outDir, ec);
                cloud::ListFile coords;
                bool haveCoords = false;
                std::vector<std::string> names;  // other files, in order of first appearance
                std::map<std::string, cloud::ListFile> joined;
                for (int p = 0; p < nProcs; ++p) {
                    const fs::path cdir = procDir(p) / t / "lagrangian" / cloudName;
                    const std::string cpath = (cdir / "coordinates").string();
                    if (io::fileExists(cpath)) {
                        cloud::ListFile c = cloud::readList(cpath);
                        if (!haveCoords) {
                            coords = cloud::emptyLike(c);
                            haveCoords = true;
                        }
                        const Proc& pr = procAtTime(p, t);
                        for (std::size_t k = 0; k < c.size(); ++k) {
                            const label pc = static_cast<label>(c.l[3 * k]), pf = static_cast<label>(c.l[3 * k + 1]);
                            const label pt = static_cast<label>(c.l[3 * k + 2]);
                            const label gc = pr.cellAddr[pc];
                            const label gf = std::abs(pr.faceAddr[pf]) - 1;
                            const bool sameSide = (mesh.owner[gf] == gc) == (pr.mesh.owner[pf] == pc);
                            for (int q = 0; q < 4; ++q) coords.s.push_back(c.s[4 * k + q]);
                            coords.l.push_back(gc);
                            coords.l.push_back(gf);
                            coords.l.push_back(sameSide ? pt : mesh.faceSize(gf) - 1 - pt);
                        }
                    }
                    std::vector<fs::path> files;
                    for (const auto& e : fs::directory_iterator(cdir, ec))
                        if (e.is_regular_file(ec)) files.push_back(e.path());
                    std::sort(files.begin(), files.end());
                    for (const fs::path& f : files) {
                        std::string n = f.filename().string();
                        if (n == "coordinates" || n == "positions") continue;
                        const std::string cls = fieldClass(f.string());
                        if (!cloud::supported(cls, n)) {
                            io::refuse(tool, f.string() + ": cloud file of class " + cls);
                        }
                        cloud::ListFile part = cloud::readList(f.string());
                        auto it = joined.find(n);
                        if (it == joined.end()) {
                            names.push_back(n);
                            it = joined.emplace(n, cloud::emptyLike(part)).first;
                        }
                        for (std::size_t k = 0; k < part.size(); ++k) cloud::appendElement(it->second, part, k);
                    }
                }
                cloud::writeList((outDir / "coordinates").string(), coords, loc, opts);
                // positions: the points on the whole mesh, with the cell
                {
                    if (!track) {
                        trackGeo = std::make_unique<MeshGeometry>(computeGeometry(mesh));
                        track = std::make_unique<lagrangian::TrackMesh>(mesh, *trackGeo);
                    }
                    const lagrangian::TrackMeshView view = track->hostView();
                    cloud::ListFile pos;
                    pos.kind = cloud::ListFile::Kind::positions;
                    pos.cls = coords.cls;
                    pos.object = "positions";
                    pos.nScalar = 3;
                    pos.nLabel = 1;
                    for (std::size_t k = 0; k < coords.size(); ++k) {
                        lagrangian::TrackState st;
                        st.y = {static_cast<scalar>(coords.s[4 * k]), static_cast<scalar>(coords.s[4 * k + 1]),
                                static_cast<scalar>(coords.s[4 * k + 2]), static_cast<scalar>(coords.s[4 * k + 3])};
                        st.cell = static_cast<label>(coords.l[3 * k]);
                        st.tetFace = static_cast<label>(coords.l[3 * k + 1]);
                        st.tetPt = static_cast<label>(coords.l[3 * k + 2]);
                        const Vec3 x = lagrangian::position(view, st);
                        pos.s.push_back(x.x);
                        pos.s.push_back(x.y);
                        pos.s.push_back(x.z);
                        pos.l.push_back(st.cell);
                    }
                    cloud::writeList((outDir / "positions").string(), pos, loc, opts);
                }
                for (const std::string& n : names) {
                    std::cout << "    reconstructing " << joined[n].cls << " " << n << "\n";
                    cloud::writeList((outDir / n).string(), joined[n], loc, opts);
                }
            }
            if (fs::is_directory(p0 / t / "uniform", ec)) copyDir(p0 / t / "uniform", tdir / "uniform");
        }
        std::cout << "\nEnd\n";
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela " << tool << "):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

}  // namespace vela::utilities
