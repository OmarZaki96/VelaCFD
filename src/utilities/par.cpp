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
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <memory>
#include <optional>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

#include "decomposition.hpp"
#include "field_files.hpp"
#include "par_hooks.hpp"
#include "poly_faces.hpp"
#include "primitive_patch.hpp"
#include "refinement_history.hpp"
#include "vela/fa/fa_mesh.hpp"
#include "vela/io/case.hpp"
#include "vela/io/field_io.hpp"
#include "vela/io/file_handler.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/values.hpp"
#include "vela/io/writer.hpp"
#include "vela/lagrangian/cloud_files.hpp"
#include "vela/lagrangian/track_mesh.hpp"
#include "vela/lagrangian/tracking.hpp"
#include "vela/mesh/coupling.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/solvers/incompressible.hpp"
#include "vela/utilities/cloud_files.hpp"
#include "vela/utilities/decompose_par.hpp"
#include "vela/utilities/foam_hash.hpp"
#include "vela/utilities/foam_to_vtk.hpp"
#include "vela/utilities/reconstruct_par_mesh.hpp"
#include "vela/utilities/topo_sources.hpp"

namespace vela::utilities {

namespace fs = std::filesystem;

namespace {

// A mesh field written into a cloud folder (MPPIC's <cloud>:theta, a
// volScalarField): decomposePar and reconstructPar read cloud fields by
// their IOField classes only and leave it out.
bool meshFieldInCloudDir(const std::string& cls) {
    const bool field = cls.size() > 5 && cls.compare(cls.size() - 5, 5, "Field") == 0;
    return field && (cls.rfind("vol", 0) == 0 || cls.rfind("surface", 0) == 0 || cls.rfind("point", 0) == 0);
}

// OpenFOAM 13 system/controlDict userTime: its type ("" without one), and
// the unit "Time = " prints (CAD for the engine user time, else s).
std::string of13UserTimeType(const std::string& caseDir) {
    const io::ControlDict c = io::readControlDict(caseDir);
    const io::Dictionary* u = c.dict.findDict("userTime");
    return u ? u->getOrDefault<std::string>("type", "") : std::string();
}
std::string of13TimeUnit(const std::string& caseDir) { return of13UserTimeType(caseDir) == "engine" ? "CAD" : "s"; }
// "Selecting userTime <type>" once per Time made: the case's, then each
// processor's.
void of13UserTimeLog(const std::string& caseDir, int nProcs) {
    const std::string t = of13UserTimeType(caseDir);
    if (t.empty()) return;
    for (int i = 0; i <= nProcs; ++i) std::cout << "Selecting userTime " << t << "\n";
}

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
    // (OpenFOAM 13/14 have no oriented entry: a file's is dropped.)
    if (const io::Entry* e = extra.findEntry("oriented", false, false); e && e->isStream() && !io::foundationDialect())
        d.set("oriented", e->stream());
    // OpenFOAM 13 fields keep their `sources` (fvFieldSources: the values
    // of fluid added by fvModels), which the solver needs. They are written
    // as read (OpenFOAM writes each source's Function1 in its own form).
    if (io::foundationDialect())
        if (const io::Entry* e = extra.findEntry("sources", false, false); e && e->isDict())
            d.set("sources", e->dict());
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
    io::appendLabelIOList(s, v.data(), v.size(), opts);
    s += io::fileFooter();
    io::writeFileContents(path.string(), s, opts.compress);
}

// A v2412 pointMesh/boundary's extra (meshPoint) point patches: the ones
// after the mesh's own patches, with their points and constraints.
struct ExtraPointPatch {
    std::string name;
    std::vector<label> points;
    std::vector<std::pair<int, PPoint>> constraints;
};

std::vector<ExtraPointPatch> readExtraPointPatches(const fs::path& file, const std::vector<Patch>& own,
                                                   const std::string& tool) {
    std::set<std::string> names;
    for (const Patch& p : own) names.insert(p.name);
    std::vector<ExtraPointPatch> out;
    for (auto& [name, d] : io::readNamedDictListFile(file.string())) {
        if (names.count(name)) continue;
        const std::string type = d.getOrDefault<std::string>("type", "");
        if (type != "meshPoint") io::refuse(tool, file.string() + ": point patch " + name + " of type " + type);
        ExtraPointPatch x;
        x.name = name;
        // (List<label> N(...) reads as a compound list; List<pointConstraint>
        // as its tokens: N ( (n (x y z)) ... ) or N{(n (x y z))}.)
        const io::TokenList& mp = d.lookupStream("meshPoints");
        if (mp.size() != 1 || !mp[0].compound || !mp[0].compound->isLabel)
            io::refuse(tool, file.string() + ": point patch " + name + ": meshPoints not a List<label>");
        for (auto v : mp[0].compound->labels) x.points.push_back(static_cast<label>(v));
        const io::TokenList& ct = d.lookupStream("constraints");
        if (!ct.empty() && ct[0].isCompound() && ct[0].compound->elementType == "pointConstraint") {
            // (binary: a 4-component compound of count, x, y, z)
            const std::vector<double>& v = ct[0].compound->data;
            for (std::size_t k = 0; k + 3 < v.size(); k += 4)
                x.constraints.push_back({static_cast<int>(v[k]), PPoint{v[k + 1], v[k + 2], v[k + 3]}});
            if (x.constraints.size() != x.points.size())
                io::refuse(tool,
                           file.string() + ": point patch " + name + ": meshPoints and constraints differ in size");
            out.push_back(std::move(x));
            continue;
        }
        std::vector<double> nums;
        bool uniform = false;
        std::size_t i = 0;
        if (i < ct.size() && ct[i].isWord("List<pointConstraint>")) ++i;
        if (i >= ct.size() || ct[i].type != io::Token::Type::Label)
            io::refuse(tool, file.string() + ": point patch " + name + ": constraints not a List<pointConstraint>");
        const auto n = static_cast<std::size_t>(ct[i++].labelValue);
        if (i < ct.size() && ct[i].isPunct('{')) uniform = true;
        for (; i < ct.size(); ++i) {
            if (ct[i].type == io::Token::Type::Label)
                nums.push_back(static_cast<double>(ct[i].labelValue));
            else if (ct[i].type == io::Token::Type::Scalar)
                nums.push_back(ct[i].scalarValue);
        }
        if (nums.size() != (uniform ? 4 : 4 * n))
            io::refuse(tool, file.string() + ": point patch " + name + ": constraints not as written by OpenFOAM");
        for (std::size_t k = 0; k < n; ++k) {
            const std::size_t o = uniform ? 0 : 4 * k;
            x.constraints.push_back({static_cast<int>(nums[o]), PPoint{nums[o + 1], nums[o + 2], nums[o + 3]}});
        }
        if (x.constraints.size() != x.points.size())
            io::refuse(tool, file.string() + ": point patch " + name + ": meshPoints and constraints differ in size");
        out.push_back(std::move(x));
    }
    return out;
}

// A processor's pointMesh/boundary and boundaryProcAddressing (v2412
// decomposePar): the mesh's own point patches, then each extra meshPoint
// patch with the points this processor holds (in the patch's order, their
// constraints rebuilt from the directions alone: (1 n)), then the processor
// patches; written at IOstream::minPrecision(10).
void writePointBoundary2412(const fs::path& dir, const std::string& location, const ProcMesh& pm,
                            const std::vector<ExtraPointPatch>& extra, int precision, const io::WriteOptions& opts,
                            const std::string& tool) {
    std::unordered_map<label, label> lookup;
    for (std::size_t i = 0; i < pm.pointAddr.size(); ++i) lookup[pm.pointAddr[i]] = static_cast<label>(i);
    auto groupsText = [](const std::vector<std::string>& g) {
        std::string t;
        if (g.empty()) return t;
        t = "        inGroups        " + std::to_string(g.size()) + "(";
        for (std::size_t i = 0; i < g.size(); ++i) t += (i ? " " : "") + g[i];
        return t + ");\n";
    };
    std::string body;
    std::size_t n = 0;
    std::vector<label> addr;
    auto ownPatches = [&](bool processor) {
        for (std::size_t q = 0; q < pm.mesh.patches.size(); ++q) {
            const bool isProc = pm.patchAddr[q] < 0;
            if (isProc != processor) continue;
            const io::PatchInfo& pi = pm.extras.patches[q];
            if (!processor && pi.type != "patch" && pi.type != "wall")
                io::refuse(tool, "a pointMesh/boundary with a " + pi.type + " patch (" + pi.name +
                                     "): its point patch form is not checked");
            if (processor && pi.type != "processor")
                io::refuse(tool, "a pointMesh/boundary with a " + pi.type + " patch (" + pi.name + ")");
            // (wallPolyPatch is always in the wall group)
            std::vector<std::string> groups = processor ? std::vector<std::string>{"processor"} : pi.groups;
            if (pi.type == "wall" && std::find(groups.begin(), groups.end(), "wall") == groups.end())
                groups.push_back("wall");
            body += "    " + pi.name + "\n    {\n        type            " + pi.type + ";\n" + groupsText(groups) +
                    "    }\n";
            addr.push_back(processor ? -1 : static_cast<label>(n));
            ++n;
        }
    };
    ownPatches(false);
    for (const ExtraPointPatch& x : extra) {
        std::vector<label> pts;
        std::vector<std::pair<int, PPoint>> cons;
        for (std::size_t i = 0; i < x.points.size(); ++i)
            if (const auto it = lookup.find(x.points[i]); it != lookup.end()) {
                pts.push_back(it->second);
                cons.push_back({1, x.constraints[i].second});
            }
        body += meshPointPatchText(x.name, pts, cons, precision);
        addr.push_back(static_cast<label>(n));
        ++n;
    }
    ownPatches(true);
    std::error_code ec;
    fs::create_directories(dir, ec);
    std::string s = io::fileHeader("pointBoundaryMesh", location, "boundary", opts);
    s += std::to_string(n) + "\n(\n" + body + ")" + io::fileFooter();
    io::writeFileContents((dir / "boundary").string(), s, false);
    writeLabelList(dir / "boundaryProcAddressing", "labelList", "boundaryProcAddressing", location, addr, opts);
}

// DebugSwitches pointBoundaryMesh (v2412): the patches of a point mesh as
// pointBoundaryMesh reports them.
void printPointPatchList(const std::string& head, const std::vector<std::pair<std::string, std::string>>& list) {
    std::cout << head;
    for (std::size_t i = 0; i < list.size(); ++i)
        std::cout << "    index:" << i << " patch:" << list[i].first << " type:" << list[i].second << "\n";
}

// v2412 decomposePar's processor point mesh: built from the processor's
// poly patches, the extra meshPoint patches added (findPatchID reports each
// missing name) and moved before the processor patches.
void printProcPointMesh2412(const ProcMesh& pm, const std::vector<ExtraPointPatch>& extra) {
    std::vector<std::pair<std::string, std::string>> all, own, procs;
    for (std::size_t q = 0; q < pm.mesh.patches.size(); ++q) {
        const io::PatchInfo& pi = pm.extras.patches[q];
        all.push_back({pi.name, pi.type});
        (pm.patchAddr[q] < 0 ? procs : own).push_back({pi.name, pi.type});
    }
    printPointPatchList(
        "pointBoundaryMesh::pointBoundaryMesh(const pointMesh&, const polyBoundaryMesh&): constructed "
        "pointBoundaryMesh:\n",
        all);
    for (const ExtraPointPatch& x : extra) {
        std::cout << "label pointBoundaryMesh::findPatchID(const word&) const Patch named " << x.name
                  << " not found.  Available patch names: " << all.size() << "(";
        for (std::size_t i = 0; i < all.size(); ++i) std::cout << (i ? " " : "") << all[i].first;
        std::cout << ")\n";
        all.push_back({x.name, "meshPoint"});
        own.push_back({x.name, "meshPoint"});
    }
    own.insert(own.end(), procs.begin(), procs.end());
    printPointPatchList("pointBoundaryMesh::reorder(const labelUList&, const bool): reordered pointBoundaryMesh:\n",
                        own);
}

// The same mesh read back from its pointMesh/boundary file.
void printReadPointMesh2412(const std::vector<std::pair<std::string, std::string>>& list) {
    const std::string head =
        "pointBoundaryMesh::pointBoundaryMesh(const IOobject&, const pointMesh&, const polyBoundaryMesh&): ";
    printPointPatchList(head + "Constructing from boundary file \"constant/polyMesh/pointMesh/boundary\"\n" + head +
                            "constructed pointBoundaryMesh:\n",
                        list);
}

void copyDir(const fs::path& from, const fs::path& to) {
    std::error_code ec;
    // A processor's uniform/ linked to the root's ("../../<time>/uniform",
    // as decomposePar makes it): already in place.
    if (fs::exists(to, ec) && fs::equivalent(from, to, ec)) return;
    fs::create_directories(to, ec);
    const fs::path src = fs::is_symlink(from, ec) ? fs::canonical(from, ec) : from;
    fs::copy(src, to, fs::copy_options::recursive | fs::copy_options::overwrite_existing, ec);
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

// decomposePar's DimensionedFields (vol<Type>Field::Internal) of a time
// directory: each processor takes the values of its cells.
void decomposeInternalFields(const fs::path& tdir, const PolyMesh& mesh, const std::vector<ProcMesh>& procs,
                             const fs::path& root, const fs::path& rel, const std::string& location,
                             const io::WriteOptions& opts) {
    std::error_code ec;
    for (const auto& [name, cls] : internalFieldsIn(tdir)) {
        const io::FieldData f = io::readField((tdir / name).string(), nullptr, nullptr, mesh.nCells);
        const auto all = f.internalValues(static_cast<std::size_t>(mesh.nCells));
        const int nc = f.nComponents;
        for (std::size_t p = 0; p < procs.size(); ++p) {
            io::FieldData out = f;
            out.internal.clear();
            out.internalUniform = false;
            for (label c : procs[p].cellAddr)
                for (int k = 0; k < nc; ++k) out.internal.push_back(all[c * nc + k]);
            const fs::path pdir = root / ("processor" + std::to_string(p)) / rel;
            fs::create_directories(pdir, ec);
            io::writeField((pdir / name).string(), out, location, opts);
        }
    }
}

// reconstructPar -lagrangianFields: the cloud fields to reconstruct (empty:
// all; positions and coordinates are always written).
std::vector<std::string> gLagrangianFields;

struct Args {
    std::string caseDir = ".";
    std::string dict;
    std::string time;
    bool latest = false, noZero = false, withZero = false, force = false, noSets = false, newTimes = false,
         cellDist = false;
    // OpenFOAM 13 decomposePar options.
    bool cellProc = false, copyZero = false, copyUniform = false, noFields = false, fieldsOnly = false;
    // OpenFOAM 13 reconstructPar options.
    bool rm = false, noLagrangian = false, constant = false;
    std::vector<std::string> fields, lagrangianFields;
    // OpenFOAM 13 regions: -region, -allRegions (a pass per region).
    std::string region;
    bool regionOption = false, allRegions = false, regionPass = false;
    // -allRegions -newTimes (OpenFOAM 13): the times the case had before
    // the first region pass, so that every region reconstructs the same.
    std::optional<std::set<std::string>> existingTimes;
    // OpenFOAM v2412 -allRegions: also link <time>/uniform (first region).
    bool rootUniform = false;
    // OpenFOAM v2412 -no-finite-area.
    bool noFiniteArea = false;
    // OpenFOAM v2412 decomposePar -dry-run.
    bool dryRun = false;
};

bool parseArgs(const std::vector<std::string>& args, Args& a, const char* tool, bool decompose) {
    // OpenFOAM 13 -mesh <name>: the mesh in constant/meshes/<name>[/<region>]
    // (and its fields in <time>/meshes/<name>[/<region>]), handled as that
    // region path.
    std::string meshName;
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string& s = args[i];
        if (s == "-mesh" && io::foundationDialect()) {
            if (i + 1 >= args.size()) throw std::runtime_error(s + " needs a value");
            meshName = args[++i];
            continue;
        }
        auto value = [&]() -> std::string {
            if (i + 1 >= args.size()) throw std::runtime_error(s + " needs a value");
            return args[++i];
        };
        if (s == "-case")
            a.caseDir = value();
        else if (s == "-region") {
            a.region = value();
            a.regionOption = true;
        } else if (s == "-vela-region")
            a.region = value();
        else if (s == "-allRegions")
            a.allRegions = true;
        else if (s == "-vela-root-uniform")
            a.rootUniform = true;
        else if (s == "-vela-region-pass")
            a.regionPass = true;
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
        else if (s == "-dry-run" && decompose && !io::foundationDialect() && io::esiVersion() >= 2412)
            a.dryRun = true;
        else if (s == "-cellProc" && decompose && io::foundationDialect())
            a.cellProc = true;
        else if (s == "-copyZero" && decompose && io::foundationDialect())
            a.copyZero = true;
        else if (s == "-copyUniform" && decompose)
            a.copyUniform = true;
        else if (s == "-noFields" && io::foundationDialect())
            a.noFields = true;
        else if (s == "-cellProc" && !decompose && io::foundationDialect())
            a.cellProc = true;
        else if (s == "-rm" && !decompose && io::foundationDialect())
            a.rm = true;
        else if (s == "-noLagrangian" && !decompose && io::foundationDialect())
            a.noLagrangian = true;
        else if ((s == "-noLagrangian" || (s == "-no-lagrangian" && io::esiSince(2112))) && !decompose &&
                 !io::foundationDialect())
            a.noLagrangian = true;
        else if (s == "-noSets" && !decompose && io::foundationDialect())
            a.noSets = true;
        else if (s == "-constant" && !decompose && io::foundationDialect())
            a.constant = true;
        else if (s == "-fields" && decompose && (io::foundationDialect() || io::esiVersion() >= 2412))
            a.fieldsOnly = true;
        else if (s == "-no-finite-area" && decompose && io::esiSince(2112))
            a.noFiniteArea = true;
        else if ((s == "-noSets" || (s == "-no-sets" && io::esiSince(2112))) && decompose)
            a.noSets = true;
        else if (s == "-newTimes" && !decompose)
            a.newTimes = true;
        // (function objects are not run by either utility)
        else if (s == "-noFunctionObjects") {
        } else if (s == "-lagrangianFields" && !decompose && !io::foundationDialect() && io::esiVersion() >= 2412) {
            std::string v = value();
            for (char& ch : v)
                if (ch == '(' || ch == ')' || ch == '\n' || ch == '\t') ch = ' ';
            gLagrangianFields.clear();
            std::size_t p = 0;
            while (p < v.size()) {
                while (p < v.size() && v[p] == ' ') ++p;
                const std::size_t e = std::min(v.find(' ', p), v.size());
                if (e > p) {
                    std::string w = v.substr(p, e - p);
                    // (A shell line continuation inside the quotes leaves a
                    // "\" word, which v2412 matches against no field.)
                    const bool continuation = w.find_first_not_of('\\') == std::string::npos;
                    if (!continuation && w.find_first_of("\"'.*+?[]{}|^$\\") != std::string::npos)
                        io::refuse(tool, "-lagrangianFields with a regular expression (" + w + ")");
                    if (!continuation) gLagrangianFields.push_back(w);
                }
                p = e;
            }
            // (An empty selection selects no cloud field.)
            if (gLagrangianFields.empty()) gLagrangianFields.push_back(std::string());
        } else if (s == "-vela-existing-times" && !decompose) {
            std::set<std::string> set;
            std::stringstream ss(value());
            for (std::string t; std::getline(ss, t, ',');)
                if (!t.empty()) set.insert(t);
            a.existingTimes = set;
        } else if ((s == "-fields" || (s == "-lagrangianFields" && io::foundationDialect())) && !decompose) {
            std::vector<std::string>& into = s == "-fields" ? a.fields : a.lagrangianFields;
            if (s != "-fields" && a.noLagrangian)
                throw std::runtime_error("Cannot specify noLagrangian and lagrangianFields options together.");
            std::string v = value();
            for (char& ch : v)
                if (ch == '(' || ch == ')') ch = ' ';
            std::size_t p = 0;
            while (p < v.size()) {
                while (p < v.size() && v[p] == ' ') ++p;
                const std::size_t e = std::min(v.find(' ', p), v.size());
                if (e > p) into.push_back(v.substr(p, e - p));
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
                             "                           [-withZero] [-newTimes] [-fields '(U p)'] [-lagrangianFields "
                             "'(d U)']\n"
                             "Join the processor<N>/ fields of every time except 0 (or the selected ones) into\n"
                             "the case.\n";
            return false;
        } else {
            throw std::runtime_error(std::string("unknown option ") + s + " (vela " + tool + " -help)");
        }
    }
    if (!meshName.empty()) {
        if (a.allRegions) io::refuse(tool, "-mesh with -allRegions");
        a.region = "meshes/" + meshName + (a.region.empty() ? std::string() : "/" + a.region);
        a.regionOption = true;
    }
    return true;
}

// A v2412 processor field's table Function1s ("<key> table;" and its
// <key>Coeffs values) written again in v2412's form (the list layout is
// lost on reading): the values' component count from the first row.
// OpenFOAM 13's table Function1 dictionaries of a reconstructed patch
// field written as the patch field writes them (the values one row per
// line, as decomposePar wrote them): read back from the processor files
// they would otherwise write inline.
void rewriteTableFunction1s13(io::Dictionary& d, const io::WriteOptions& opts, const char* tool,
                              const std::string& where) {
    std::vector<std::string> keys;
    for (const io::Entry* e : d.entries()) {
        if (!e->isDict()) continue;
        std::string ty;
        if (e->dict().readIfPresent("type", ty) && ty == "table") keys.push_back(e->keyword());
    }
    for (const std::string& k : keys) {
        const io::Entry* ve = d.findDict(k)->findEntry("values", false, false);
        if (!ve || !ve->isStream()) continue;
        const io::TokenList& t = ve->stream();
        std::size_t i = 0;
        if (i < t.size() && t[i].isLabel()) ++i;
        int nc = 0;
        if (i + 3 < t.size() && t[i].isPunct('(') && t[i + 1].isPunct('(') && t[i + 2].isNumber()) {
            if (t[i + 3].isNumber()) {
                nc = 1;
            } else if (t[i + 3].isPunct('(')) {
                for (std::size_t j = i + 4; j < t.size() && t[j].isNumber(); ++j) ++nc;
            }
        }
        if (nc == 0) continue;  // (written form already, or not a list)
        io::Dictionary out;
        writeFunction1Of13(d, k, nc, out, opts, tool, where);
        d.set(k, out.findEntry(k, false, false)->dict());
    }
}

void rewriteTableFunction1s2412(io::Dictionary& d, const io::WriteOptions& opts, const char* tool,
                                const std::string& where) {
    std::vector<std::string> keys;
    for (const io::Entry* e : d.entries())
        if (e->isStream() && e->stream().size() == 1 && e->stream()[0].isWord("table") &&
            d.findDict(e->keyword() + "Coeffs"))
            keys.push_back(e->keyword());
    for (const std::string& k : keys) {
        const io::Dictionary* C = d.findDict(k + "Coeffs");
        const io::Entry* ve = C->findEntry("values", false, false);
        if (!ve || !ve->isStream()) continue;
        const io::TokenList& t = ve->stream();
        std::size_t i = 0;
        if (i < t.size() && t[i].isLabel()) ++i;
        int nc = 0;
        if (i + 3 < t.size() && t[i].isPunct('(') && t[i + 1].isPunct('(') && t[i + 2].isNumber()) {
            if (t[i + 3].isNumber()) {
                nc = 1;
            } else if (t[i + 3].isPunct('(')) {
                for (std::size_t j = i + 4; j < t.size() && t[j].isNumber(); ++j) ++nc;
            }
        }
        if (nc == 0) io::refuse(tool, where + ": " + k + " table values");
        io::Dictionary out;
        writeFunction1(d, k, nc, out, tool, where, &opts);
        for (const io::Entry* e : out.entries()) {
            if (e->isDict())
                d.set(e->keyword(), e->dict());
            else
                d.set(e->keyword(), e->stream());
        }
    }
}

// The iteration order of an OpenFOAM v2412 HashSet<label> (identity hash,
// power-of-two capacity, new keys at the head of their bucket, doubled past
// a 0.8 load factor and rehashed bucket by bucket) after inserting `keys` in
// order into a set constructed with capacity `initial`.
std::vector<label> hashSetOrder(const std::vector<label>& keys, label initial) {
    auto canonical = [](label n) -> label {
        if (n < 1) return 0;
        if (n <= 8) return 8;
        if (n > (1 << 28)) return 1 << 29;
        label c = 1;
        while (c < n) c <<= 1;
        return c;
    };
    label cap = canonical(initial);
    std::vector<std::vector<label>> table(static_cast<std::size_t>(cap));  // each chain head first
    std::size_t size = 0;
    auto rehash = [&](label newCap) {
        newCap = canonical(newCap);
        if (newCap == cap) return;
        std::vector<std::vector<label>> next(static_cast<std::size_t>(newCap));
        for (const auto& chain : table)
            for (label k : chain) {
                auto& b = next[static_cast<std::size_t>(static_cast<unsigned>(k) & static_cast<unsigned>(newCap - 1))];
                b.insert(b.begin(), k);
            }
        table = std::move(next);
        cap = newCap;
    };
    for (label k : keys) {
        if (!cap) rehash(128);
        auto& b = table[static_cast<std::size_t>(static_cast<unsigned>(k) & static_cast<unsigned>(cap - 1))];
        b.insert(b.begin(), k);
        ++size;
        if (0.8 * static_cast<double>(cap) < static_cast<double>(size) && cap < (1 << 29)) rehash(2 * cap);
    }
    std::vector<label> out;
    out.reserve(keys.size());
    for (const auto& chain : table) out.insert(out.end(), chain.begin(), chain.end());
    return out;
}

// HashTable::writeKeys: up to 10 keys on one line ("N(a b)"), else
// "\nN\n(\na\n...)\n"; never binary.
void writeKeysAscii(std::string& s, const std::vector<label>& keys) {
    if (keys.size() <= 10) {
        s += std::to_string(keys.size()) + "(";
        for (std::size_t i = 0; i < keys.size(); ++i) s += (i ? " " : "") + std::to_string(keys[i]);
        s += ")";
        return;
    }
    s += "\n" + std::to_string(keys.size()) + "\n(\n";
    for (label k : keys) s += std::to_string(k) + "\n";
    s += ")\n";
}

// -allRegions: the regions of controlDict's regionSolvers, in order.
std::vector<std::string> regionSolverNames(const std::string& caseDir) {
    io::ParseOptions po;
    po.caseDir = caseDir;
    const io::Dictionary cd = io::readDictionary((fs::path(caseDir) / "system" / "controlDict").string(), po);
    const io::Dictionary* rs = cd.findDict("regionSolvers");
    if (!rs) throw std::runtime_error("keyword regionSolvers is undefined in system/controlDict (-allRegions)");
    std::vector<std::string> names = rs->keys();
    if (names.empty()) throw std::runtime_error("regionSolvers in system/controlDict is empty (-allRegions)");
    return names;
}

std::vector<std::string> splitLines(const std::string& text) {
    std::vector<std::string> out;
    std::size_t p = 0;
    while (p < text.size()) {
        const std::size_t e = text.find('\n', p);
        if (e == std::string::npos) {
            out.push_back(text.substr(p));
            break;
        }
        out.push_back(text.substr(p, e - p));
        p = e + 1;
    }
    return out;
}

// One pass per region with its output captured; OpenFOAM 13 runs the
// regions side by side, so the log is put together as it prints it: the
// header once, each region's mesh, then per time each region's fields,
// region lines prefixed by the region name padded to the longest name plus
// one, the others (blank lines between regions, Time, End) by spaces.
int runRegionPasses(const std::vector<std::string>& argv, const Args& a, bool decompose) {
    const std::vector<std::string> names = regionSolverNames(a.caseDir);
    std::size_t width = 0;
    for (const std::string& n : names) width = std::max(width, n.size());
    ++width;
    std::vector<std::vector<std::string>> logs;
    for (std::size_t r = 0; r < names.size(); ++r) {
        std::vector<std::string> args;
        for (const std::string& x : argv)
            if (x != "-allRegions") args.push_back(x);
        args.push_back("-vela-region");
        args.push_back(names[r]);
        // (The first pass checks and clears processor directories.)
        if (r > 0) args.push_back("-vela-region-pass");
        std::ostringstream buf;
        std::streambuf* old = std::cout.rdbuf(buf.rdbuf());
        int rc = 0;
        try {
            rc = decompose ? runDecomposeParWith(args, nullptr) : runReconstructParWith(args, nullptr);
        } catch (...) {
            std::cout.rdbuf(old);
            throw;
        }
        std::cout.rdbuf(old);
        if (rc != 0) {
            std::cout << buf.str();
            return rc;
        }
        logs.push_back(splitLines(buf.str()));
    }
    const std::string glob(width, ' ');
    auto pre = [&](std::size_t r) { return names[r] + std::string(width - names[r].size(), ' '); };
    auto find = [](const std::vector<std::string>& L, const std::string& head, std::size_t from = 0) {
        for (std::size_t i = from; i < L.size(); ++i)
            if (L[i].rfind(head, 0) == 0) return i;
        return L.size();
    };
    // (-fields: no mesh lines, the header ends at the first time.)
    // (The header ends at the first region's mesh lines, or at the first
    // time when no mesh is decomposed or reconstructed.)
    const std::string meshHead = decompose ? "Calculating distribution of cells" : "Reconstructing meshes";
    const std::size_t headerEnd = std::min(find(logs[0], meshHead), find(logs[0], "Time = "));
    for (std::size_t i = 0; i < headerEnd; ++i) std::cout << logs[0][i] << "\n";
    // Per region: [mesh lines], then the time segments up to End.
    std::vector<std::vector<std::vector<std::string>>> segs(names.size());
    bool anyRebuilt = false;
    for (std::size_t r = 0; r < names.size(); ++r) {
        const auto& L = logs[r];
        const std::size_t first = find(L, "Time = ");
        const std::size_t end = find(L, "End", first);
        if (decompose && !a.fieldsOnly) {
            const std::size_t m0 = find(L, "Calculating distribution of cells");
            if (m0 >= first || first == L.size() || !L[first - 1].empty())
                throw std::runtime_error("unexpected decomposePar log of region " + names[r]);
            for (std::size_t i = m0; i + 1 < first; ++i) std::cout << pre(r) << L[i] << "\n";
            std::cout << glob << "\n";
        } else if (!decompose) {
            // Rebuilt meshes: a blank line after each but the last region,
            // and one more when any region was rebuilt.
            const std::size_t m0 = find(L, meshHead);
            if (m0 < first) {
                if (!L[first - 1].empty())
                    throw std::runtime_error("unexpected reconstructPar log of region " + names[r]);
                for (std::size_t i = m0; i + 1 < first; ++i) std::cout << pre(r) << L[i] << "\n";
                if (r + 1 < names.size()) std::cout << glob << "\n";
                anyRebuilt = true;
            }
            if (r + 1 == names.size() && anyRebuilt) std::cout << glob << "\n";
        }
        for (std::size_t i = first; i < end;) {
            std::size_t next = find(L, "Time = ", i + 1);
            next = std::min(next, end);
            segs[r].emplace_back(L.begin() + static_cast<long>(i), L.begin() + static_cast<long>(next));
            i = next;
        }
    }
    for (std::size_t r = 1; r < names.size(); ++r)
        if (segs[r].size() != segs[0].size())
            throw std::runtime_error("regions " + names[0] + " and " + names[r] + " have different times");
    for (std::size_t k = 0; k < segs[0].size(); ++k) {
        std::cout << glob << segs[0][k][0] << "\n" << glob << "\n";
        for (std::size_t r = 0; r < names.size(); ++r) {
            const auto& S = segs[r][k];
            if (S.size() == 2 && S[1].empty()) continue;  // (-noFields: nothing for the region)
            if (S.size() < 3 || !S[1].empty() || !S.back().empty())
                throw std::runtime_error("unexpected log of region " + names[r] + " at " + S[0]);
            for (std::size_t i = 2; i + 1 < S.size(); ++i) {
                // OpenFOAM 13/14 collect a region's uniform directory after
                // all regions (below), not in the region's own pass.
                if (io::foundationDialect() && (S[i] == "Collecting uniform files" ||
                                                (S[i].empty() && i + 1 < S.size() && S[i + 1] == "Collecting uniform files")))
                    continue;
                std::cout << pre(r) << S[i] << "\n";
            }
            std::cout << glob << "\n";
        }
        // OpenFOAM 13/14: then the time's own uniform directory and each
        // region's, in region order: reconstructPar copies processor0's
        // into the case, decomposePar links (or with -copyUniform or a
        // distributed case copies) the case's into every processor.
        if (io::foundationDialect()) {
            const std::string& head = segs[0][k][0];
            std::string t = head.substr(std::string("Time = ").size());
            for (const char* u : {"CAD", "s"})
                if (t.size() > std::strlen(u) && t.compare(t.size() - std::strlen(u), std::strlen(u), u) == 0) {
                    t.resize(t.size() - std::strlen(u));
                    break;
                }
            const fs::path root(a.caseDir);
            std::error_code ec;
            int nProcs = 0;
            while (fs::is_directory(root / ("processor" + std::to_string(nProcs)), ec)) ++nProcs;
            bool copy = a.copyUniform;
            if (decompose && !copy) {
                io::ParseOptions po;
                po.caseDir = a.caseDir;
                const fs::path dd = root / "system" / "decomposeParDict";
                if (io::fileExists(dd.string()))
                    copy = io::readDictionary(dd.string(), po).getOrDefault<bool>("distributed", false);
            }
            // rel: "" for the time's own directory, else the region's.
            auto uniform = [&](const std::string& rel, const std::string& prefix) {
                const fs::path from = rel.empty() ? fs::path(t) / "uniform" : fs::path(t) / rel / "uniform";
                if (t.empty()) return;
                if (!decompose) {
                    if (!fs::is_directory(root / "processor0" / from, ec)) return;
                    std::cout << prefix << "Collecting uniform files\n" << glob << "\n";
                    copyDir(root / "processor0" / from, root / from);
                    return;
                }
                if (!fs::is_directory(root / from, ec)) return;
                std::cout << prefix << "Distributing uniform files\n" << glob << "\n";
                for (int p = 0; p < nProcs; ++p) {
                    const fs::path pt = root / ("processor" + std::to_string(p)) / from;
                    fs::create_directories(pt.parent_path(), ec);
                    if (fs::exists(pt, ec) || fs::is_symlink(pt, ec)) continue;
                    if (copy)
                        copyDir(root / from, pt);
                    else
                        fs::create_directory_symlink((rel.empty() ? fs::path("../..") : fs::path("../../..")) / from,
                                                     pt, ec);
                }
            };
            uniform("", glob);
            for (std::size_t r = 0; r < names.size(); ++r) uniform(names[r], pre(r));
        }
    }
    std::cout << glob << "End\n" << glob << "\n";
    return 0;
}

// OpenFOAM v2412 -allRegions: constant/regionProperties' regions, region
// types in sorted order, each type's regions as listed.
}  // namespace

std::vector<std::string> regionPropertiesNames(const std::string& caseDir, const std::string& tool) {
    const fs::path file = fs::path(caseDir) / "constant" / "regionProperties";
    if (!io::fileExists(file.string())) io::refuse(tool, "-allRegions without constant/regionProperties");
    io::ParseOptions po;
    po.caseDir = caseDir;
    const io::Dictionary d = io::readDictionary(file.string(), po);
    std::map<std::string, std::vector<std::string>> byType;
    const io::TokenList& t = d.lookupStream("regions");
    std::size_t i = 0;
    auto expect = [&](char c) {
        if (i >= t.size() || !t[i].isPunct(c))
            throw std::runtime_error(file.string() + ": cannot read the regions list");
        ++i;
    };
    expect('(');
    while (i < t.size() && !t[i].isPunct(')')) {
        if (!t[i].isStringOrWord()) throw std::runtime_error(file.string() + ": cannot read the regions list");
        const std::string type = t[i++].text;
        expect('(');
        std::vector<std::string>& names = byType[type];
        names.clear();
        while (i < t.size() && !t[i].isPunct(')')) {
            if (!t[i].isStringOrWord()) throw std::runtime_error(file.string() + ": cannot read the regions list");
            names.push_back(t[i++].text);
        }
        expect(')');
    }
    expect(')');
    std::vector<std::string> out;
    for (const auto& [type, names] : byType) out.insert(out.end(), names.begin(), names.end());
    if (out.empty()) io::refuse(tool, "-allRegions with no regions in constant/regionProperties");
    return out;
}

namespace {

// OpenFOAM v2412 -allRegions with no constant/regionProperties: a warning,
// then the default region alone.
int runDefaultRegion2412(const std::vector<std::string>& argv, bool decompose) {
    std::vector<std::string> args;
    for (const std::string& x : argv)
        if (x != "-allRegions") args.push_back(x);
    std::ostringstream buf;
    std::streambuf* old = std::cout.rdbuf(buf.rdbuf());
    int rc = 0;
    try {
        rc = decompose ? runDecomposeParWith(args, nullptr) : runReconstructParWith(args, nullptr);
    } catch (...) {
        std::cout.rdbuf(old);
        throw;
    }
    std::cout.rdbuf(old);
    std::string out = buf.str();
    const std::string ct = "Create time\n\n";
    const std::size_t k = out.find(ct);
    if (k != std::string::npos) out.insert(k + ct.size(), "Warning: No regionProperties, assume default region\n\n");
    std::cout << out;
    return rc;
}

// OpenFOAM v2412 decomposes the regions one after the other: the header
// once ("Using all regions: (a b)"), each region's pass from "Decomposing
// mesh <region>" on, then End.
int decomposeAllRegions2412(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    for (std::size_t i = 0; i + 1 < argv.size(); ++i)
        if (argv[i] == "-case") caseDir = argv[i + 1];
    if (!fs::exists(fs::path(caseDir) / "constant" / "regionProperties"))
        return runDefaultRegion2412(argv, true);
    const std::vector<std::string> names = regionPropertiesNames(caseDir, "decomposePar");
    std::string header, body;
    for (std::size_t r = 0; r < names.size(); ++r) {
        std::vector<std::string> args;
        for (const std::string& x : argv)
            if (x != "-allRegions") args.push_back(x);
        args.push_back("-vela-region");
        args.push_back(names[r]);
        if (r == 0 && names.size() > 1) args.push_back("-vela-root-uniform");
        std::ostringstream buf;
        std::streambuf* old = std::cout.rdbuf(buf.rdbuf());
        int rc = 0;
        try {
            rc = runDecomposeParWith(args, nullptr);
        } catch (...) {
            std::cout.rdbuf(old);
            throw;
        }
        std::cout.rdbuf(old);
        const std::string out = buf.str();
        if (rc != 0) {
            std::cout << header << body << out;
            return rc;
        }
        const std::string head = "\n\nDecomposing mesh";
        const std::string tail = "\nEnd\n\n";
        const std::size_t h = out.find(head);
        if (h == std::string::npos || out.size() < tail.size() ||
            out.compare(out.size() - tail.size(), tail.size(), tail) != 0)
            throw std::runtime_error("unexpected decomposePar log of region " + names[r]);
        if (r == 0) {
            header = out.substr(0, h);
            const std::size_t u = header.find("Using region: ");
            if (u != std::string::npos) header.erase(u);
            header += "Using all regions: (";
            for (std::size_t k = 0; k < names.size(); ++k) header += (k ? " " : "") + names[k];
            header += ")\n";
        }
        body += out.substr(h, out.size() - tail.size() - h);
    }
    std::cout << header << body << "\nEnd\n\n";
    return 0;
}

// Constructing a v2412 mesh with cyclicACMI patches builds their AMIs
// (cyclicAMIPolyPatch::resetAMI, owner side) and logs the face-area weight
// sums and the coverage. Only a couple without source faces (which logs
// its creation line alone) is matched: Vela's overlap areas give v2412's
// source sums, but its target sums differ on partly covered faces
// (oscillatingInletACMI2D: two faces at 0.2 where the overlaps cover them).
void acmiCreationLog2412(const PolyMesh& mesh) {
    for (std::size_t i = 0; i < mesh.patches.size(); ++i) {
        const Patch& src = mesh.patches[i];
        if (src.type != "cyclicACMI") continue;
        const auto it = std::find_if(mesh.patches.begin(), mesh.patches.end(),
                                     [&](const Patch& q) { return q.name == src.coupling.neighbourPatch; });
        if (it == mesh.patches.end()) continue;
        if (static_cast<std::size_t>(it - mesh.patches.begin()) < i) continue;  // the owner side builds it
        // The weight-sum and coverage lines are left out (the decomposition
        // itself does not depend on them).
        if (src.size > 0)
            io::notices().approximated("constant/polyMesh/boundary", src.name,
                                       "decomposePar's AMI weight-sum and coverage log lines for cyclicACMI patch " +
                                           src.name + " are not written (the decomposition is the same)");
        std::cout << "AMI: Creating AMI for source:" << src.name << " and target:" << it->name << "\n";
    }
}

// The line a dictionary starts on as OpenFOAM counts it
// (dictionary::startLineNumber: its first entry's, a sub-dictionary's
// first entry's for a dictionary entry), entries in `skip` left out.
int dictStartLine(const io::Dictionary& d, const std::set<std::string>& skip = {}) {
    for (const io::Entry* e : d.entries()) {
        if (skip.count(e->keyword())) continue;
        if (e->isDict() && !e->dict().empty()) return dictStartLine(e->dict());
        return e->line();
    }
    return -1;
}

// codedBase::updateLibrary's report when a processor's Time first loads a
// coded library: a coded patch field (codedFixedValue, codedMixed; its
// dictionary without type and value, named <file>/boundaryField/<patch>)
// or a coded Function1 inside one (the whole sub-dictionary, named
// .../<patch>/<keyword>; "CodedField" for uniformFixedValue's
// PatchFunction1, "CodedFunction1" for the flow rates' Function1).
// proc -1: decomposePar's single Time.
// (Without a compiled library in <case>/dynamicCode, v2412 compiles it
// there, reporting wmake's output: a notice, the log leaves that out.)
void codedPatchLog2412(const io::FieldData& f, const std::string& path, int proc,
                       std::map<int, std::set<std::string>>& seen, const fs::path& root, const char* tool) {
    const std::string file = fs::absolute(path).lexically_normal().string();
    const auto compiled = [&](const std::string& name) {
        std::error_code ec;
        const fs::path plat = root / "dynamicCode" / "platforms";
        if (!fs::is_directory(plat, ec)) return false;
        for (const auto& pe : fs::directory_iterator(plat, ec)) {
            if (!fs::is_directory(pe.path() / "lib", ec)) continue;
            for (const auto& le : fs::directory_iterator(pe.path() / "lib", ec)) {
                const std::string n = le.path().filename().string();
                if (n.rfind("lib" + name + "_", 0) == 0 && n.size() > 3 && n.compare(n.size() - 3, 3, ".so") == 0)
                    return true;
            }
        }
        return false;
    };
    for (const io::PatchFieldData& pd : f.patches) {
        const std::string where = file + "/boundaryField/" + pd.name;
        if (pd.type == "codedFixedValue" || pd.type == "codedMixed") {
            std::string name;
            if (!pd.dict.readIfPresent("name", name)) pd.dict.readIfPresent("redirectType", name);
            io::Dictionary code = pd.dict;
            code.remove("type");
            code.remove("value");
            if (!seen[proc].insert(name + "\n" + code.toString()).second) continue;
            if (!compiled(name))
                io::notices().approximated(where, "coded library " + name,
                                           "not compiled in dynamicCode/: OpenFOAM compiles it here and logs "
                                           "wmake's output, left out of this log (the written files are the same)");
            std::cout << "Using dynamicCode for patch " << pd.name << " on field " << f.name << " at line "
                      << dictStartLine(pd.dict, {"type", "value"}) << " in \"" << where << "\"\n";
            continue;
        }
        for (const io::Entry* e : pd.dict.entries()) {
            if (!e->isDict()) continue;
            std::string type;
            if (!e->dict().readIfPresent("type", type) || type != "coded") continue;
            const char* what = nullptr;
            if (pd.type == "uniformFixedValue" && e->keyword() == "uniformValue") what = "CodedField";
            if ((pd.type == "flowRateInletVelocity" || pd.type == "flowRateOutletVelocity") &&
                (e->keyword() == "massFlowRate" || e->keyword() == "volumetricFlowRate"))
                what = "CodedFunction1";
            if (!what) io::refuse(tool, where + ": a coded " + e->keyword() + " in " + pd.type);
            // (decomposePar evaluates them: the user's code runs.)
            if (proc < 0) io::refuse(tool, where + ": a coded " + e->keyword() + " (decomposePar runs its code)");
            std::string name;
            e->dict().readIfPresent("name", name);
            if (!seen[proc].insert(std::string(what) + name + "\n" + e->dict().toString()).second) continue;
            if (!compiled(name))
                io::notices().approximated(where, "coded library " + name,
                                           "not compiled in dynamicCode/: OpenFOAM compiles it here and logs "
                                           "wmake's output, left out of this log (the written files are the same)");
            std::cout << "Using dynamicCode for " << what << " " << name << " at line " << dictStartLine(e->dict())
                      << " in \"" << where << "/" << e->keyword() << "\"\n";
        }
    }
}

// An entry of a list of lists re-read and re-written as OpenFOAM does:
// labels as they are; a scalar component without a decimal point or an
// exponent is read as a label ("-0" becomes 0), any other is written back
// at the write precision.
std::string rewriteListEntry(const std::string& x, bool labels, int precision) {
    if (labels) return x;
    static const std::regex number(R"([-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?)");
    std::string out;
    std::size_t last = 0;
    for (auto it = std::sregex_iterator(x.begin(), x.end(), number); it != std::sregex_iterator(); ++it) {
        const std::smatch& m = *it;
        const auto pos = static_cast<std::size_t>(m.position(0));
        // The list size before "(" is a label too.
        const std::size_t end = pos + static_cast<std::size_t>(m.length(0));
        out += x.substr(last, pos - last);
        const std::string tok = m.str(0);
        if (end < x.size() && x[end] == '(') {
            out += tok;
        } else if (tok.find_first_of(".eE") == std::string::npos) {
            out += std::to_string(std::stoll(tok));
        } else {
            io::appendScalar(out, std::strtod(tok.c_str(), nullptr), precision);
        }
        last = end;
    }
    return out + x.substr(last);
}

// A CompactIOField (collision records, class <type>FieldField) as
// written in ASCII: N ( <item> ... ), each item a list "n(...)" or a
// uniform "n{...}"; the items, verbatim.
std::vector<std::string> compactFieldItems(const fs::path& f, const char* tool) {
    const std::string text = io::readFileContents(f.string());
    std::size_t i = text.find("FoamFile");
    if (i == std::string::npos) throw std::runtime_error(f.string() + ": no FoamFile header");
    i = text.find('}', i);
    auto skip = [&] {
        for (;;) {
            while (i < text.size() && std::isspace(static_cast<unsigned char>(text[i]))) ++i;
            if (text.compare(i, 2, "//") == 0) {
                i = text.find('\n', i);
                if (i == std::string::npos) i = text.size();
            } else {
                break;
            }
        }
    };
    ++i;
    skip();
    std::size_t j = i;
    while (j < text.size() && std::isdigit(static_cast<unsigned char>(text[j]))) ++j;
    if (j == i) throw std::runtime_error(f.string() + ": no list size");
    const std::size_t n = std::stoul(text.substr(i, j - i));
    i = j;
    skip();
    std::vector<std::string> items;
    if (i < text.size() && text[i] == '{') io::refuse(tool, f.string() + ": a uniform list of cloud field lists");
    if (i >= text.size() || text[i] != '(') throw std::runtime_error(f.string() + ": expected '('");
    ++i;
    for (std::size_t k = 0; k < n; ++k) {
        skip();
        const std::size_t b = i;
        while (i < text.size() && std::isdigit(static_cast<unsigned char>(text[i]))) ++i;
        if (i >= text.size() || (text[i] != '(' && text[i] != '{'))
            throw std::runtime_error(f.string() + ": item " + std::to_string(k) + " is not a list");
        const char open = text[i], close = open == '(' ? ')' : '}';
        int depth = 0;
        for (; i < text.size(); ++i) {
            if (text[i] == open) ++depth;
            if (text[i] == close && --depth == 0) break;
        }
        if (i >= text.size()) throw std::runtime_error(f.string() + ": unterminated item");
        ++i;
        // (OpenFOAM reads "-0" as the label 0 and writes it back as 0.)
        std::string item = text.substr(b, i - b);
        for (std::size_t q = 0; q + 1 < item.size(); ++q) {
            const auto numChar = [](char ch) {
                return std::isalnum(static_cast<unsigned char>(ch)) || ch == '.' || ch == '-' || ch == '+';
            };
            if (item[q] == '-' && item[q + 1] == '0' && (q == 0 || !numChar(item[q - 1])) &&
                (q + 2 >= item.size() || !numChar(item[q + 2])))
                item.erase(q, 1);
        }
        items.push_back(std::move(item));
    }
    return items;
}

// A CompactIOField's ASCII body as v2412 writes it: never uniform, one
// item on one line, more one per line.
std::string compactFieldText(const std::vector<std::string>& items) {
    if (items.size() <= 1) return std::to_string(items.size()) + "(" + (items.empty() ? "" : items[0]) + ")";
    std::string body = "\n" + std::to_string(items.size()) + "\n(\n";
    for (const std::string& x : items) body += x + "\n";
    return body + ")\n";
}

// UList::writeList of a cloud IOField: N{v} for equal items, short lists on
// one line.
std::string cloudListText(const std::vector<std::string>& items) {
    const std::size_t m = items.size();
    bool uniform = m > 1;
    for (std::size_t k = 1; uniform && k < m; ++k) uniform = items[k] == items[0];
    if (uniform) return std::to_string(m) + "{" + items[0] + "}";
    if (m <= 10) {
        std::string s = std::to_string(m) + "(";
        for (std::size_t k = 0; k < m; ++k) s += (k ? " " : "") + items[k];
        return s + ")";
    }
    std::string s = "\n" + std::to_string(m) + "\n(\n";
    for (const std::string& x : items) s += x + "\n";
    return s + ")\n";
}

// decomposeCloud2412 for a binary cloud, with the cloud file library (the
// same particle order and tet face/point renumbering).
void decomposeBinaryCloud2412(const fs::path& cloudDir, const std::string& cloud, const PolyMesh& mesh,
                              const std::vector<ProcMesh>& procs, const fs::path& root, const fs::path& rel,
                              const io::WriteOptions& opts, const char* tool) {
    io::WriteOptions bo = opts;
    bo.binary = true;
    bo.compress = false;
    const fs::path coordsPath = cloudDir / "coordinates";
    const cloud::ListFile co = cloud::readList(coordsPath.string());
    if (co.kind != cloud::ListFile::Kind::coordinates || co.nScalar != 4 || co.nLabel != 3)
        io::refuse(tool, coordsPath.string() + ": coordinates not decoded");
    const std::size_t n = co.size();
    std::vector<std::vector<std::size_t>> inCell(static_cast<std::size_t>(mesh.nCells));
    for (std::size_t k = 0; k < n; ++k) {
        const long long c = co.l[3 * k];
        if (c < 0 || c >= mesh.nCells)
            throw std::runtime_error(coordsPath.string() + ": illegal cell number for particle " + std::to_string(k));
        inCell[static_cast<std::size_t>(c)].push_back(k);
    }
    std::vector<cloud::ListFile> fields;
    for (const auto& e : fs::directory_iterator(cloudDir)) {
        const std::string name = e.path().filename().string();
        if (!e.is_regular_file() || name == "coordinates" || name == "positions") continue;
        const std::string cls = cloud::fileClass(e.path().string());
        if (cls.rfind("Cloud<", 0) == 0 || meshFieldInCloudDir(cls)) continue;
        if (!cloud::supported(cls, name)) io::refuse(tool, e.path().string() + ": cloud field class " + cls);
        cloud::ListFile f = cloud::readList(e.path().string());
        if (f.size() != n) throw std::runtime_error(e.path().string() + ": not one value per particle");
        f.object = name;
        fields.push_back(std::move(f));
    }
    const std::string loc = (rel / "lagrangian" / cloud).generic_string();
    for (std::size_t p = 0; p < procs.size(); ++p) {
        const ProcMesh& pm = procs[p];
        std::map<label, label> firstFace;
        for (std::size_t i = 0; i < pm.faces.size(); ++i) firstFace.emplace(pm.faces[i].orig, static_cast<label>(i));
        cloud::ListFile out = cloud::emptyLike(co);
        out.cls = "Cloud<passiveParticle>";
        out.object = "coordinates";
        std::vector<std::size_t> picked;
        for (std::size_t pc = 0; pc < pm.cellAddr.size(); ++pc) {
            const label c = pm.cellAddr[pc];
            for (std::size_t k : inCell[static_cast<std::size_t>(c)]) {
                const label f = static_cast<label>(co.l[3 * k + 1]);
                label tp = static_cast<label>(co.l[3 * k + 2]);
                const auto it = firstFace.find(f);
                if (it == firstFace.end())
                    throw std::runtime_error("Face lookup failure for particle " + std::to_string(k));
                const label pf = it->second;
                const bool own = mesh.owner[static_cast<std::size_t>(f)] == c;
                const bool procOwn = pm.mesh.owner[static_cast<std::size_t>(pf)] == static_cast<label>(pc);
                if (own != procOwn) tp = pm.mesh.faceSize(pf) - 1 - tp;
                for (int j = 0; j < 4; ++j) out.s.push_back(co.s[4 * k + static_cast<std::size_t>(j)]);
                out.l.insert(out.l.end(),
                             {static_cast<long long>(pc), static_cast<long long>(pf), static_cast<long long>(tp)});
                picked.push_back(k);
            }
        }
        // (A processor without particles gets no cloud directory.)
        if (picked.empty()) continue;
        const fs::path dir = root / ("processor" + std::to_string(p)) / rel / "lagrangian" / cloud;
        fs::create_directories(dir);
        cloud::writeList((dir / "coordinates").string(), out, loc, bo);
        for (const cloud::ListFile& f : fields) {
            cloud::ListFile part = cloud::emptyLike(f);
            part.object = f.object;
            for (std::size_t k : picked) cloud::appendElement(part, f, k);
            cloud::writeList((dir / f.object).string(), part, loc, bo);
        }
    }
}

// v2412 decomposePar's lagrangian clouds (lagrangianFieldDecomposer): the
// particles of each processor cell in cell order (file order within a
// cell), their tet face renumbered to the first processor face of the
// same original face and the tet point mirrored when the face's owner
// side differs (particle::procTetPt), written in coordinates form; every
// IOField of the cloud picked in the same order. ASCII clouds only.
// OpenFOAM 14's Lagrangian clouds (<time>/Lagrangian/<cloud>): a cloud
// with no particles yet (no coordinates, uniform fields, as a case starts)
// gives every processor empty particle lists: the geometry files (cell,
// face, faceTri, coordinates) and each field with an empty internal field,
// its boundary conditions spelled out for the processor's patches and its
// sources kept.
void decomposeLagrangian14(const fs::path& dir, const std::vector<ProcMesh>& procs, const fs::path& root,
                           const fs::path& rel, const io::WriteOptions& opts, const char* tool) {
    std::vector<fs::path> clouds;
    for (const auto& e : fs::directory_iterator(dir))
        if (e.is_directory()) clouds.push_back(e.path());
    std::sort(clouds.begin(), clouds.end());
    static const std::map<std::string, std::pair<std::string, int>> classes = {
        {"LagrangianScalarField", {"scalar", 1}},
        {"LagrangianVectorField", {"vector", 3}},
        {"LagrangianSymmTensorField", {"symmTensor", 6}},
        {"LagrangianTensorField", {"tensor", 9}},
        {"LagrangianSphericalTensorField", {"sphericalTensor", 1}}};
    for (const fs::path& cdir : clouds) {
        const std::string cloud = cdir.filename().string();
        for (const char* g : {"coordinates", "positions", "cell", "face", "faceTri"})
            if (fs::exists(cdir / g))
                io::refuse(tool, "OpenFOAM 14 Lagrangian cloud " + cloud + " with particles (" + (cdir / g).string() +
                                     ") is not supported yet");
        std::vector<fs::path> files;
        for (const auto& e : fs::directory_iterator(cdir))
            if (e.is_regular_file()) files.push_back(e.path());
        std::sort(files.begin(), files.end());
        std::cout << "Identified Lagrangian data set: \"" << cloud << "\"\n";
        const std::string loc = (rel / "Lagrangian" / cloud).generic_string();
        for (std::size_t p = 0; p < procs.size(); ++p) {
            const fs::path out = root / ("processor" + std::to_string(p)) / rel / "Lagrangian" / cloud;
            fs::create_directories(out);
            for (const auto& [obj, cls] :
                 std::vector<std::pair<std::string, std::string>>{{"face", "labelField"},
                                                                  {"coordinates", "barycentricField"},
                                                                  {"cell", "labelField"},
                                                                  {"faceTri", "labelField"}})
                io::writeFileContents((out / obj).string(),
                                      io::fileHeader(cls, loc, obj, opts) + "0()" + io::fileFooter(), false);
        }
        for (const fs::path& f : files) {
            io::FileHeader header;
            const io::Dictionary d = io::readDictionary(f.string(), {}, &header);
            const auto it = classes.find(header.className);
            if (it == classes.end()) continue;
            const auto& [type, nc] = it->second;
            io::TokenStream its(d.lookupStream("internalField"), f.string() + ": internalField");
            bool uniform = true;
            std::vector<double> v;
            io::readFieldValue(its, nc, uniform, v);
            if (!uniform || !its.eof())
                io::refuse(tool, f.string() + ": a non-uniform OpenFOAM 14 Lagrangian field is not supported yet");
            io::TokenStream dts(d.lookupStream("dimensions"), f.string() + ": dimensions");
            const std::string dims = io::readDimensions(dts).toString();
            const io::Dictionary& bf = d.subDict("boundaryField");
            for (std::size_t p = 0; p < procs.size(); ++p) {
                io::Dictionary outBf;
                for (const io::PatchInfo& pi : procs[p].extras.patches) {
                    if (pi.type == "processor" || pi.type == "processorCyclic") {
                        io::Dictionary pp;
                        pp.setText("type", pi.type);
                        outBf.set(pi.name, pp);
                        continue;
                    }
                    const io::Dictionary* pd = io::findPatchEntry(bf, pi);
                    if (!pd) throw std::runtime_error(f.string() + ": no boundary condition for patch " + pi.name);
                    outBf.set(pi.name, *pd);
                }
                std::string s = io::fileHeader(header.className, loc, f.filename().string(), opts);
                s += "dimensions      " + dims + ";\n\n";
                s += "internalField   nonuniform List<" + type + "> 0();\n\n";
                s += "boundaryField\n{\n";
                io::writeDictionary(s, outBf, 4, opts);
                s += "}\n";
                if (d.findDict("sources")) {
                    // As the sources write themselves: entries with units
                    // keep them ("0.1 [ um]"), uniformFixedValue's
                    // uniformValue in its Function1 dictionary form.
                    io::ParseOptions keep;
                    keep.caseDir = root.string();
                    keep.keepUnits = true;
                    const io::Dictionary raw = io::readDictionary(f.string(), keep);
                    io::Dictionary src = raw.subDict("sources");
                    for (const io::Entry* e : raw.subDict("sources").entries()) {
                        if (!e->isDict()) continue;
                        const io::Dictionary& sd = e->dict();
                        if (sd.getOrDefault<std::string>("type", "") != "uniformFixedValue") continue;
                        io::Dictionary out = sd;
                        out.remove("uniformValue");
                        writeFunction1Of13(d.subDict("sources").subDict(e->keyword()), "uniformValue", nc, out, opts,
                                           tool, f.string() + ": sources/" + e->keyword());
                        src.set(e->keyword(), out);
                    }
                    std::string text;
                    io::writeDictionary(text, src, 4, opts);
                    // A unit as OpenFOAM writes it: "[ kg / s]".
                    static const std::regex unitRe(R"(\[\s*([A-Za-z%][^\]\[]*?)\s*\])");
                    std::string fixed;
                    std::sregex_iterator it(text.begin(), text.end(), unitRe), endIt;
                    std::size_t last = 0;
                    for (; it != endIt; ++it) {
                        fixed += text.substr(last, static_cast<std::size_t>(it->position()) - last);
                        std::string u = (*it)[1].str(), spaced;
                        for (char ch : u) {
                            if (ch == '/' || ch == '*') {
                                spaced += std::string(" ") + ch + " ";
                            } else if (ch != ' ') {
                                spaced += ch;
                            } else if (!spaced.empty() && spaced.back() != ' ') {
                                spaced += ' ';
                            }
                        }
                        std::string norm;
                        for (char ch : spaced)
                            if (!(ch == ' ' && (norm.empty() || norm.back() == ' '))) norm += ch;
                        while (!norm.empty() && norm.back() == ' ') norm.pop_back();
                        fixed += "[ " + norm + "]";
                        last = static_cast<std::size_t>(it->position() + it->length());
                    }
                    fixed += text.substr(last);
                    // (writeEntry of a Function1: its keyword padded as an
                    // entry's, the dictionary on the next lines.)
                    static const std::regex f1Re(R"((\n +)uniformValue\n)");
                    fixed = std::regex_replace(fixed, f1Re, "$1uniformValue    \n");
                    s += "\nsources\n{\n" + fixed + "}\n";
                }
                s += io::fileFooter();
                const fs::path out = root / ("processor" + std::to_string(p)) / rel / "Lagrangian" / cloud;
                io::writeFileContents((out / f.filename()).string(), s, false);
            }
        }
    }
}

void decomposeCloud2412(const fs::path& cloudDir, const std::string& cloud, const PolyMesh& mesh,
                        const std::vector<ProcMesh>& procs, const fs::path& root, const fs::path& rel,
                        const io::WriteOptions& opts, const char* tool, bool of13 = false) {
    const auto asciiHeader = [&](const fs::path& f) {
        const std::string head = io::readFileContents(f.string()).substr(0, 4096);
        return !std::regex_search(head, std::regex(R"(format\s+binary)"));
    };
    // (OpenFOAM 13: the barycentric coordinates are the "positions" file,
    // class IOPosition; lagrangianFieldDecomposer hands the particles out
    // in the complete cloud's order.)
    const fs::path coords = cloudDir / (of13 ? "positions" : "coordinates");
    if (!fs::exists(coords)) io::refuse(tool, cloudDir.string() + ": a cloud without coordinates (positions only)");
    if (of13 && !asciiHeader(coords)) io::refuse(tool, "binary cloud files (" + coords.string() + ")");
    if (!asciiHeader(coords)) {
        decomposeBinaryCloud2412(cloudDir, cloud, mesh, procs, root, rel, opts, tool);
        return;
    }
    const auto tok = lagrangian::cloudListTokens(coords.string());
    if (tok.empty()) throw std::runtime_error(coords.string() + ": no particle list");
    const auto n = static_cast<std::size_t>(std::stoll(tok.at(0)));
    const std::vector<double> co = lagrangian::readCloudNumbers(coords.string(), n, 7);
    std::vector<std::vector<std::size_t>> inCell(static_cast<std::size_t>(mesh.nCells));
    for (std::size_t k = 0; k < n; ++k) {
        const double c = co[7 * k + 4];
        if (c < 0 || c >= double(mesh.nCells))
            throw std::runtime_error(coords.string() + ": illegal cell number for particle " + std::to_string(k));
        inCell[static_cast<std::size_t>(c)].push_back(k);
    }
    // The cloud's fields: IOField classes and their component counts.
    static const std::map<std::string, int> fieldClasses = {{"labelField", 1},      {"scalarField", 1},
                                                            {"vectorField", 3},     {"sphericalTensorField", 1},
                                                            {"symmTensorField", 6}, {"tensorField", 9}};
    struct CloudField {
        std::string name, cls;
        int nc = 1;
        std::vector<double> v;
    };
    std::vector<CloudField> cloudFields;
    // Compact field fields (collision records, <type>FieldField): one list
    // per particle, copied verbatim.
    struct CompactField {
        std::string name, cls;
        std::vector<std::string> items;
    };
    std::vector<CompactField> compactFields;
    for (const auto& e : fs::directory_iterator(cloudDir)) {
        const std::string name = e.path().filename().string();
        if (!e.is_regular_file() || name == "coordinates" || name == "positions") continue;
        const std::string text = io::readFileContents(e.path().string()).substr(0, 4096);
        std::smatch m;
        if (!std::regex_search(text, m, std::regex(R"(class\s+([^;\s]+)\s*;)"))) continue;
        const std::string cls = m[1].str();
        const auto it = fieldClasses.find(cls);
        if (it == fieldClasses.end() && cls.size() > 5 && cls.compare(cls.size() - 5, 5, "Field") == 0 &&
            fieldClasses.count(cls.substr(0, cls.size() - 5))) {
            if (!asciiHeader(e.path())) io::refuse(tool, "binary cloud files (" + e.path().string() + ")");
            std::vector<std::string> items = compactFieldItems(e.path(), tool);
            for (std::string& x : items) x = rewriteListEntry(x, cls == "labelFieldField", opts.precision);
            if (items.size() != n) throw std::runtime_error(e.path().string() + ": not one list per particle");
            compactFields.push_back({name, cls, std::move(items)});
            continue;
        }
        if (it == fieldClasses.end()) {
            if (cls.rfind("Cloud<", 0) == 0 || meshFieldInCloudDir(cls)) continue;
            io::refuse(tool, e.path().string() + ": cloud field class " + cls);
        }
        if (!asciiHeader(e.path())) io::refuse(tool, "binary cloud files (" + e.path().string() + ")");
        const auto ft = lagrangian::cloudListTokens(e.path().string());
        if (ft.empty() || std::stoll(ft.at(0)) != static_cast<long long>(n))
            throw std::runtime_error(e.path().string() + ": not one value per particle");
        cloudFields.push_back({name, cls, it->second, lagrangian::readCloudNumbers(e.path().string(), n, it->second)});
    }
    const auto num = [&](double x) {
        std::string s;
        io::appendScalar(s, x, opts.precision);
        return s;
    };
    const auto item = [&](const CloudField& f, std::size_t k) {
        if (f.cls == "labelField") return std::to_string(static_cast<long long>(f.v[k]));
        if (f.nc == 1) return num(f.v[k]);
        std::string s = "(";
        for (int j = 0; j < f.nc; ++j) s += (j ? " " : "") + num(f.v[k * static_cast<std::size_t>(f.nc) + j]);
        return s + ")";
    };
    const auto listText = cloudListText;
    const std::string loc = (rel / "lagrangian" / cloud).generic_string();
    for (std::size_t p = 0; p < procs.size(); ++p) {
        const ProcMesh& pm = procs[p];
        std::map<label, label> firstFace;
        for (std::size_t i = 0; i < pm.faces.size(); ++i) firstFace.emplace(pm.faces[i].orig, static_cast<label>(i));
        std::vector<std::size_t> picked;
        std::string body;
        // The particles on this processor with their processor cell: by
        // processor cell (v2412) or in file order (OpenFOAM 13).
        std::vector<std::pair<std::size_t, std::size_t>> order;
        if (of13) {
            std::vector<long long> pcOf(static_cast<std::size_t>(mesh.nCells), -1);
            for (std::size_t pc = 0; pc < pm.cellAddr.size(); ++pc)
                pcOf[static_cast<std::size_t>(pm.cellAddr[pc])] = static_cast<long long>(pc);
            for (std::size_t k = 0; k < n; ++k) {
                const long long pc = pcOf[static_cast<std::size_t>(co[7 * k + 4])];
                if (pc >= 0) order.emplace_back(static_cast<std::size_t>(pc), k);
            }
        } else {
            for (std::size_t pc = 0; pc < pm.cellAddr.size(); ++pc)
                for (std::size_t k : inCell[static_cast<std::size_t>(pm.cellAddr[pc])]) order.emplace_back(pc, k);
        }
        for (const auto& [pc, k] : order) {
            const label c = pm.cellAddr[pc];
            {
                const label f = static_cast<label>(co[7 * k + 5]);
                label tp = static_cast<label>(co[7 * k + 6]);
                const auto it = firstFace.find(f);
                if (it == firstFace.end())
                    throw std::runtime_error("Face lookup failure for particle " + std::to_string(k));
                const label pf = it->second;
                const bool own = mesh.owner[static_cast<std::size_t>(f)] == c;
                const bool procOwn = pm.mesh.owner[static_cast<std::size_t>(pf)] == static_cast<label>(pc);
                if (own != procOwn) tp = pm.mesh.faceSize(pf) - 1 - tp;
                body += "(" + num(co[7 * k]) + " " + num(co[7 * k + 1]) + " " + num(co[7 * k + 2]) + " " +
                        num(co[7 * k + 3]) + ") " + std::to_string(pc) + " " + std::to_string(pf) + " " +
                        std::to_string(tp) + "\n";
                picked.push_back(k);
            }
        }
        // (A processor without particles gets no cloud directory.)
        if (picked.empty()) continue;
        const fs::path out = root / ("processor" + std::to_string(p)) / rel / "lagrangian" / cloud;
        fs::create_directories(out);
        const std::string cname = of13 ? "positions" : "coordinates";
        std::string s = io::fileHeader(of13 ? "IOPosition" : "Cloud<passiveParticle>", loc, cname, opts);
        s += std::to_string(picked.size()) + "\n(\n" + body + ")\n" + io::fileFooter();
        io::writeFileContents((out / cname).string(), s, false);
        for (const CloudField& f : cloudFields) {
            std::vector<std::string> items;
            items.reserve(picked.size());
            for (std::size_t k : picked) items.push_back(item(f, k));
            std::string t = io::fileHeader(f.cls, loc, f.name, opts);
            t += listText(items) + io::fileFooter();
            io::writeFileContents((out / f.name).string(), t, false);
        }
        for (const CompactField& f : compactFields) {
            std::vector<std::string> items;
            items.reserve(picked.size());
            for (std::size_t k : picked) items.push_back(f.items[k]);
            io::writeFileContents((out / f.name).string(),
                                  io::fileHeader(f.cls, loc, f.name, opts) + compactFieldText(items) + io::fileFooter(),
                                  false);
        }
    }
}

// v2412 reconstructPar's lagrangian cloud (lagrangianReconstructor): the
// particles of processor 0, 1, ... in file order, cell and tet face mapped
// to the complete mesh (tet point mirrored where the face's owner side
// differs: particle::procTetPt), written as coordinates and as positions
// (the barycentric point in the complete mesh's tet); then each IOField of
// the cloud named on the first processor that has the cloud, by type
// (label, scalar, vector, sphericalTensor, symmTensor, tensor), names
// sorted, values concatenated over the processors. ASCII clouds only.
#ifndef VELA_SINGLE_PRECISION
// reconstructCloud2412 for a binary cloud: the particles joined in
// processor order (cell, tet face and tet point renumbered as for ASCII),
// positions from the joined coordinates, every field (and compact field
// field) joined in the same order. A cloud without particles is written
// empty, as v2412 does.
bool reconstructBinaryCloud2412(const std::string& cloud, const PolyMesh& mesh,
                                const std::vector<fs::path>& procCloudDirs,
                                const std::vector<const PolyMesh*>& procMeshes,
                                const std::vector<const std::vector<label>*>& cellAddr,
                                const std::vector<const std::vector<label>*>& faceAddr,
                                const std::map<std::string, std::string>& named, const fs::path& outDir,
                                const std::string& loc, const io::WriteOptions& opts, const char* tool) {
    std::error_code ec;
    io::WriteOptions bo = opts;
    bo.binary = true;
    bo.compress = false;
    const MeshGeometry geo = computeGeometry(mesh);
    const lagrangian::TrackMesh tm(mesh, geo);
    const lagrangian::TrackMeshView view = tm.hostView();
    cloud::ListFile coords, positions;
    bool haveCoords = false;
    for (std::size_t p = 0; p < procCloudDirs.size(); ++p) {
        const fs::path cf = procCloudDirs[p] / "coordinates";
        if (!fs::exists(cf, ec)) continue;
        const cloud::ListFile in = cloud::readList(cf.string());
        if (in.kind != cloud::ListFile::Kind::coordinates || in.nScalar != 4 || in.nLabel != 3)
            io::refuse(tool, cf.string() + ": coordinates not decoded");
        if (!haveCoords) {
            coords = cloud::emptyLike(in);
            coords.cls = "Cloud<passivePositionParticle>";
            positions = coords;
            positions.kind = cloud::ListFile::Kind::positions;
            positions.object = "positions";
            positions.nScalar = 3;
            positions.nLabel = 1;
            haveCoords = true;
        }
        const PolyMesh& pm = *procMeshes[p];
        for (std::size_t k = 0; k < in.size(); ++k) {
            const label pc = static_cast<label>(in.l[3 * k]);
            const label pf = static_cast<label>(in.l[3 * k + 1]);
            label tp = static_cast<label>(in.l[3 * k + 2]);
            if (pc < 0 || pf < 0 || pc >= pm.nCells || static_cast<std::size_t>(pf) >= faceAddr[p]->size())
                io::refuse(tool, cf.string() + ": a particle outside the processor mesh");
            const label c = (*cellAddr[p])[static_cast<std::size_t>(pc)];
            const label fa = (*faceAddr[p])[static_cast<std::size_t>(pf)];
            const label f = (fa < 0 ? -fa : fa) - 1;
            const bool procOwn = pm.owner[static_cast<std::size_t>(pf)] == pc;
            const bool own = mesh.owner[static_cast<std::size_t>(f)] == c;
            if (own != procOwn) tp = mesh.faceSize(f) - 1 - tp;
            lagrangian::TrackState st;
            st.y.a = in.s[4 * k];
            st.y.b = in.s[4 * k + 1];
            st.y.c = in.s[4 * k + 2];
            st.y.d = in.s[4 * k + 3];
            st.cell = c;
            st.tetFace = f;
            st.tetPt = tp;
            const Vec3 x = lagrangian::position(view, st);
            for (int j = 0; j < 4; ++j) coords.s.push_back(in.s[4 * k + static_cast<std::size_t>(j)]);
            coords.l.insert(coords.l.end(),
                            {static_cast<long long>(c), static_cast<long long>(f), static_cast<long long>(tp)});
            positions.s.insert(positions.s.end(), {x.x, x.y, x.z});
            positions.l.push_back(static_cast<long long>(c));
        }
    }
    if (!haveCoords) return false;
    std::cout << "Reconstructing lagrangian fields for cloud " << cloud << "\n\n";
    fs::create_directories(outDir);
    coords.object = "coordinates";
    // (IOPosition writes only a cloud with particles; v2412's uncollated
    // handler then skips the file, its master-writing handlers do not.)
    const bool skipEmpty = coords.size() == 0 && io::fileHandler::settings().kind == io::fileHandler::Kind::uncollated;
    if (!skipEmpty) {
        cloud::writeList((outDir / "coordinates").string(), coords, loc, bo);
        cloud::writeList((outDir / "positions").string(), positions, loc, bo);
    }
    static const char* types[] = {"labelField",           "scalarField",     "vectorField",
                                  "sphericalTensorField", "symmTensorField", "tensorField"};
    for (const char* type : types) {
        for (const bool compact : {false, true}) {
            bool any = false;
            for (const auto& [name, cls] : named) {
                const bool isCompact = cls == std::string(type) + "Field" || cls == std::string(type) + "CompactField";
                if (compact ? !isCompact : cls != type) continue;
                if (!gLagrangianFields.empty() &&
                    std::find(gLagrangianFields.begin(), gLagrangianFields.end(), name) == gLagrangianFields.end())
                    continue;
                if (!any)
                    std::cout << "    Reconstructing lagrangian " << type << (compact ? "CompactFields" : "s")
                              << "\n\n";
                any = true;
                std::cout << "        " << name << "\n";
                cloud::ListFile out;
                bool started = false;
                for (const fs::path& d : procCloudDirs) {
                    const fs::path f = d / name;
                    if (!fs::exists(f, ec)) continue;
                    const cloud::ListFile in = cloud::readList(f.string());
                    if (!started) {
                        out = cloud::emptyLike(in);
                        started = true;
                    }
                    for (std::size_t k = 0; k < in.size(); ++k) cloud::appendElement(out, in, k);
                }
                if (!started) continue;
                out.object = name;
                cloud::writeList((outDir / name).string(), out, loc, bo);
            }
            if (any) std::cout << "\n";
        }
    }
    return true;
}
#endif

bool reconstructCloud2412(const std::string& cloud, const PolyMesh& mesh, const std::vector<fs::path>& procCloudDirs,
                          const std::vector<const PolyMesh*>& procMeshes,
                          const std::vector<const std::vector<label>*>& cellAddr,
                          const std::vector<const std::vector<label>*>& faceAddr, const fs::path& outDir,
                          const std::string& loc, const io::WriteOptions& opts, const char* tool) {
#ifdef VELA_SINGLE_PRECISION
    (void)cloud, (void)mesh, (void)procCloudDirs, (void)procMeshes, (void)cellAddr, (void)faceAddr, (void)outDir,
        (void)loc, (void)opts;
    io::refuse(tool, "lagrangian clouds in single-precision builds (VELA_SINGLE_PRECISION)");
    return false;
#else
    std::error_code ec;
    const auto asciiHeader = [&](const fs::path& f) {
        const std::string head = io::readFileContents(f.string()).substr(0, 4096);
        return !std::regex_search(head, std::regex(R"(format\s+binary)"));
    };
    const auto classOf = [&](const fs::path& f) {
        const std::string text = io::readFileContents(f.string()).substr(0, 4096);
        std::smatch m;
        if (!std::regex_search(text, m, std::regex(R"(class\s+([^;\s]+)\s*;)"))) return std::string();
        return m[1].str();
    };
    // Fields named on the first processor whose cloud has coordinates.
    static const std::vector<std::pair<std::string, int>> fieldClasses = {
        {"labelField", 1},           {"scalarField", 1},     {"vectorField", 3},
        {"sphericalTensorField", 1}, {"symmTensorField", 6}, {"tensorField", 9}};
    std::map<std::string, std::string> named;  // name -> class
    bool found = false;
    for (const fs::path& d : procCloudDirs) {
        if (!fs::is_directory(d, ec)) continue;
        if (!fs::exists(d / "coordinates", ec)) {
            if (fs::exists(d / "positions", ec))
                io::refuse(tool, d.string() + ": a cloud without coordinates (positions only)");
            continue;
        }
        for (const auto& e : fs::directory_iterator(d, ec)) {
            const std::string name = e.path().filename().string();
            if (!e.is_regular_file(ec) || name == "coordinates" || name == "positions") continue;
            const std::string cls = classOf(e.path());
            if (cls.empty() || cls.rfind("Cloud<", 0) == 0 || meshFieldInCloudDir(cls)) continue;
            bool known = false;
            for (const auto& fc : fieldClasses)
                known = known || fc.first == cls || fc.first + "Field" == cls || fc.first + "CompactField" == cls;
            if (!known) io::refuse(tool, e.path().string() + ": cloud field class " + cls);
            named[name] = cls;
        }
        found = true;
        break;
    }
    if (!found) return false;
    // Binary clouds: read and written with the cloud file library (v2412's
    // binary layout is v1912's).
    {
        fs::path first;
        for (const fs::path& d : procCloudDirs)
            if (fs::exists(d / "coordinates", ec)) {
                first = d / "coordinates";
                break;
            }
        if (!first.empty() && !asciiHeader(first))
            return reconstructBinaryCloud2412(cloud, mesh, procCloudDirs, procMeshes, cellAddr, faceAddr, named, outDir,
                                              loc, opts, tool);
    }
    const auto fieldFieldItems = [&](const fs::path& f) { return compactFieldItems(f, tool); };
    const auto num = [&](double x) {
        std::string s;
        io::appendScalar(s, x, opts.precision);
        return s;
    };
    const MeshGeometry geo = computeGeometry(mesh);
    const lagrangian::TrackMesh tm(mesh, geo);
    const lagrangian::TrackMeshView view = tm.hostView();
    std::string coordBody, posBody;
    std::size_t total = 0;
    std::vector<std::size_t> counts(procCloudDirs.size(), 0);
    for (std::size_t p = 0; p < procCloudDirs.size(); ++p) {
        const fs::path coords = procCloudDirs[p] / "coordinates";
        if (!fs::exists(coords, ec)) continue;
        if (!asciiHeader(coords)) io::refuse(tool, "binary cloud files (" + coords.string() + ")");
        const auto tok = lagrangian::cloudListTokens(coords.string());
        if (tok.empty()) throw std::runtime_error(coords.string() + ": no particle list");
        const auto n = static_cast<std::size_t>(std::stoll(tok.at(0)));
        const std::vector<double> co = lagrangian::readCloudNumbers(coords.string(), n, 7);
        const PolyMesh& pm = *procMeshes[p];
        for (std::size_t k = 0; k < n; ++k) {
            const label pc = static_cast<label>(co[7 * k + 4]);
            const label pf = static_cast<label>(co[7 * k + 5]);
            label tp = static_cast<label>(co[7 * k + 6]);
            if (pc < 0 || pf < 0 || pc >= pm.nCells || static_cast<std::size_t>(pf) >= faceAddr[p]->size())
                io::refuse(tool, coords.string() + ": a particle outside the processor mesh");
            const label c = (*cellAddr[p])[static_cast<std::size_t>(pc)];
            const label fa = (*faceAddr[p])[static_cast<std::size_t>(pf)];
            const label f = (fa < 0 ? -fa : fa) - 1;
            const bool procOwn = pm.owner[static_cast<std::size_t>(pf)] == pc;
            const bool own = mesh.owner[static_cast<std::size_t>(f)] == c;
            if (own != procOwn) tp = mesh.faceSize(f) - 1 - tp;
            lagrangian::TrackState s;
            s.y.a = co[7 * k];
            s.y.b = co[7 * k + 1];
            s.y.c = co[7 * k + 2];
            s.y.d = co[7 * k + 3];
            s.cell = c;
            s.tetFace = f;
            s.tetPt = tp;
            const Vec3 x = lagrangian::position(view, s);
            coordBody += "(" + num(co[7 * k]) + " " + num(co[7 * k + 1]) + " " + num(co[7 * k + 2]) + " " +
                         num(co[7 * k + 3]) + ") " + std::to_string(c) + " " + std::to_string(f) + " " +
                         std::to_string(tp) + "\n";
            posBody += "(" + num(x.x) + " " + num(x.y) + " " + num(x.z) + ") " + std::to_string(c) + "\n";
        }
        counts[p] = n;
        total += n;
    }
    // (A cloud of no particles is not written by v2412.)
    if (total == 0) io::refuse(tool, "cloud " + cloud + " without particles");
    std::cout << "Reconstructing lagrangian fields for cloud " << cloud << "\n\n";
    fs::create_directories(outDir);
    const std::string cls = "Cloud<passivePositionParticle>";
    io::writeFileContents((outDir / "coordinates").string(),
                          io::fileHeader(cls, loc, "coordinates", opts) + std::to_string(total) + "\n(\n" + coordBody +
                              ")\n" + io::fileFooter(),
                          false);
    io::writeFileContents((outDir / "positions").string(),
                          io::fileHeader(cls, loc, "positions", opts) + std::to_string(total) + "\n(\n" + posBody +
                              ")\n" + io::fileFooter(),
                          false);
    // The compact field fields (collision records) of a type, after its
    // fields (as v2412).
    const auto compactFields = [&](const std::pair<std::string, int>& fc) {
        const std::string c = fc.first + "Field";
        bool any = false;
        for (const auto& [name, cls] : named) {
            if (cls != c) continue;
            if (!gLagrangianFields.empty() &&
                std::find(gLagrangianFields.begin(), gLagrangianFields.end(), name) == gLagrangianFields.end())
                continue;
            if (!any) std::cout << "    Reconstructing lagrangian " << fc.first << "CompactFields\n\n";
            any = true;
            std::cout << "        " << name << "\n";
            std::vector<std::string> items;
            for (std::size_t p = 0; p < procCloudDirs.size(); ++p) {
                const fs::path f = procCloudDirs[p] / name;
                if (!fs::exists(f, ec)) continue;
                if (classOf(f) != c) io::refuse(tool, f.string() + ": cloud field class differs between processors");
                if (!asciiHeader(f)) io::refuse(tool, "binary cloud files (" + f.string() + ")");
                for (const std::string& x : fieldFieldItems(f))
                    items.push_back(rewriteListEntry(x, c == "labelFieldField", opts.precision));
            }
            const std::string body = compactFieldText(items);
            io::writeFileContents((outDir / name).string(),
                                  io::fileHeader(c, loc, name, opts) + body + io::fileFooter(), false);
        }
        if (any) std::cout << "\n";
    };
    for (const auto& fc : fieldClasses) {
        bool any = false;
        for (const auto& [name, c] : named) {
            if (c != fc.first) continue;
            if (!gLagrangianFields.empty() &&
                std::find(gLagrangianFields.begin(), gLagrangianFields.end(), name) == gLagrangianFields.end())
                continue;
            if (!any) std::cout << "    Reconstructing lagrangian " << fc.first << "s\n\n";
            any = true;
            std::cout << "        " << name << "\n";
            std::vector<std::string> items;
            for (std::size_t p = 0; p < procCloudDirs.size(); ++p) {
                const fs::path f = procCloudDirs[p] / name;
                if (!fs::exists(f, ec)) continue;
                if (classOf(f) != c) io::refuse(tool, f.string() + ": cloud field class differs between processors");
                if (!asciiHeader(f)) io::refuse(tool, "binary cloud files (" + f.string() + ")");
                const auto ft = lagrangian::cloudListTokens(f.string());
                if (ft.empty()) throw std::runtime_error(f.string() + ": no list");
                const auto m = static_cast<std::size_t>(std::stoll(ft.at(0)));
                std::vector<double> v = lagrangian::readCloudNumbers(f.string(), m, fc.second);
                for (double& x : v)
                    if (x == 0) x = 0;  // "-0" is read as the label 0
                for (std::size_t k = 0; k < m; ++k) {
                    if (c == "labelField") {
                        items.push_back(std::to_string(static_cast<long long>(v[k])));
                    } else if (fc.second == 1) {
                        items.push_back(num(v[k]));
                    } else {
                        std::string s = "(";
                        for (int j = 0; j < fc.second; ++j)
                            s += (j ? " " : "") + num(v[k * static_cast<std::size_t>(fc.second) + j]);
                        items.push_back(s + ")");
                    }
                }
            }
            io::writeFileContents((outDir / name).string(),
                                  io::fileHeader(c, loc, name, opts) + cloudListText(items) + io::fileFooter(), false);
        }
        if (any) std::cout << "\n";
        compactFields(fc);
    }
    return true;
#endif
}

// v2412 decomposePar's finite-area mesh and fields (faMeshDecomposition,
// faFieldDecomposer), at every decomposed time: an area face goes with the
// processor of its volume face; each processor's area mesh is the
// primitive patch of its faces, its edges the processor's internal edges,
// then each original patch's edges (by the face next to them), then the
// edges shared with each other processor (in the order of the complete
// mesh's internal edges, processors in order of first meeting).
// OpenFOAM 13's Lagrangian clouds (<time>/Lagrangian/<cloud>):
// LagrangianFieldDecomposer / LagrangianFieldReconstructor.

const char* const kLagrangianClasses13[] = {"LagrangianLabelField",      "LagrangianScalarField",
                                            "LagrangianVectorField",     "LagrangianSphericalTensorField",
                                            "LagrangianSymmTensorField", "LagrangianTensorField"};

std::string lagrangianListType13(const std::string& cls) {
    if (cls == "LagrangianLabelField") return "label";
    if (cls == "LagrangianScalarField") return "scalar";
    if (cls == "LagrangianVectorField") return "vector";
    if (cls == "LagrangianSphericalTensorField") return "sphericalTensor";
    if (cls == "LagrangianSymmTensorField") return "symmTensor";
    return "tensor";
}

std::string lagrangianDims13(const io::Dictionary& d) {
    const io::DimensionSet ds = d.get<io::DimensionSet>("dimensions");
    bool zero = true;
    for (double e : ds.exponents) zero = zero && e == 0;
    return zero ? "[]" : ds.toString();
}

// The clouds' fields in the order the (de/re)composer takes them: class by
// class, IOobjectList::lookupClass order.
std::vector<std::pair<std::string, std::string>> lagrangianFields13(const fs::path& dir) {
    std::error_code ec;
    std::map<std::string, std::string> classes;
    const std::vector<std::string> objects = foamHeadedFiles(dir);
    for (const std::string& o : objects)
        if (fs::is_regular_file(dir / o, ec)) classes[o] = fieldClass((dir / o).string());
    std::vector<std::pair<std::string, std::string>> out;
    for (const char* cls : kLagrangianClasses13)
        for (const std::string& n : foamClassFieldOrder(objects, classes, cls)) out.emplace_back(n, cls);
    return out;
}

// One cloud's empty particle-topology files (labelField / barycentricField
// lists).
void writeLagrangianTopology13(const fs::path& dir, const std::string& loc, const std::vector<label>& cell,
                               const std::vector<label>& face, const std::vector<label>& faceTri,
                               const std::vector<std::string>& coordinates, const io::WriteOptions& opts) {
    auto list = [](const std::vector<std::string>& items) {
        bool uniform = items.size() > 1;
        for (const std::string& it : items) uniform = uniform && it == items[0];
        if (uniform) return std::to_string(items.size()) + "{" + items[0] + "}";
        if (items.size() < 11) {
            std::string t = std::to_string(items.size()) + "(";
            for (std::size_t k = 0; k < items.size(); ++k) t += (k ? " " : "") + items[k];
            return t + ")";
        }
        std::string t = "\n" + std::to_string(items.size()) + "\n(";
        for (const std::string& it : items) t += "\n" + it;
        return t + "\n)\n";
    };
    auto labels = [&](const std::string& obj, const std::vector<label>& v) {
        std::vector<std::string> items;
        for (label x : v) items.push_back(std::to_string(x));
        io::writeFileContents((dir / obj).string(),
                              io::fileHeader("labelField", loc, obj, opts) + list(items) + io::fileFooter(), false);
    };
    labels("cell", cell);
    labels("face", face);
    labels("faceTri", faceTri);
    io::writeFileContents(
        (dir / "coordinates").string(),
        io::fileHeader("barycentricField", loc, "coordinates", opts) + list(coordinates) + io::fileFooter(), false);
}

// A Lagrangian field file: the internal list (text as given), the
// boundary field over `patches` (processor patches `type processor;`, the
// others the condition the file gives them) and the sources.
std::string lagrangianFieldText13(const std::string& cls, const std::string& loc, const std::string& obj,
                                  const io::Dictionary& d, const std::string& internal,
                                  const std::vector<io::PatchInfo>& patches, const io::WriteOptions& opts) {
    std::string s = io::fileHeader(cls, loc, obj, opts) + "dimensions      " + lagrangianDims13(d) +
                    ";\n\ninternalField   " + internal + ";\n\nboundaryField\n{\n";
    const io::Dictionary* bf = d.findDict("boundaryField");
    for (const io::PatchInfo& pi : patches) {
        s += "    " + pi.name + "\n    {\n";
        if (pi.type == "processor") {
            s += "        type            processor;\n";
        } else {
            const io::Dictionary* e = bf ? io::findPatchEntry(*bf, pi) : nullptr;
            if (!e) throw std::runtime_error(obj + ": boundaryField: no condition for patch " + pi.name);
            std::string body;
            io::writeDictionary(body, *e, 8, opts);
            s += body;
        }
        s += "    }\n";
    }
    s += "}\n";
    if (const io::Dictionary* src = d.findDict("sources")) {
        // The sources as their models write them: a constant uniformValue
        // as a Function1 dictionary, units as "[ kg / s]".
        io::Dictionary out = *src;
        for (const io::Entry* e : src->entries()) {
            if (!e->isDict() || e->dict().getOrDefault<std::string>("type", "") != "uniformFixedValue") continue;
            const io::Entry* u = e->dict().findEntry("uniformValue", false, false);
            if (!u || !u->isStream()) continue;
            const io::TokenList& ts = u->stream();
            const bool plain = ts.size() == 1 && ts[0].isNumber();
            if (!plain && !(ts.size() == 2 && ts[0].isWord("constant") && ts[1].isNumber())) continue;
            io::Dictionary f;
            f.setText("type", "constant");
            std::string v;
            io::appendScalar(v, ts.back().number(), opts.precision);
            f.setText("value", v);
            io::Dictionary m = e->dict();
            m.set("uniformValue", f);
            out.set(e->keyword(), m);
        }
        std::string body;
        io::writeDictionary(body, out, 4, opts);
        std::string fixed;
        for (std::size_t i = 0; i < body.size(); ++i) {
            if (body[i] != '[') {
                fixed += body[i];
                continue;
            }
            const std::size_t e = body.find(']', i);
            const std::size_t nl = body.find('\n', i);
            if (e == std::string::npos || (nl != std::string::npos && nl < e)) {
                fixed += body[i];
                continue;
            }
            std::string in = body.substr(i + 1, e - i - 1), w;
            fixed += '[';
            for (std::size_t k = 0; k <= in.size(); ++k) {
                const bool sep = k == in.size() || in[k] == ' ' || in[k] == '/' || in[k] == '^' || in[k] == '*';
                if (!sep) {
                    w += in[k];
                    continue;
                }
                if (!w.empty()) fixed += " " + w;
                w.clear();
                if (k < in.size() && in[k] != ' ') fixed += std::string(" ") + in[k];
            }
            fixed += ']';
            i = e;
        }
        // (Function1 writeEntry: the keyword padded, then the dictionary.
        // A distribution sub-dictionary is padded the same way only in the
        // Lagrangian library's own distribution source, which writes itself;
        // the cloud library's (distributionDiameter, ...) are copied as
        // dictionaries, the keyword unpadded.)
        {
            std::string padded, srcType;
            for (std::size_t at = 0; at < fixed.size();) {
                std::size_t nl = fixed.find('\n', at);
                if (nl == std::string::npos) nl = fixed.size();
                std::string line = fixed.substr(at, nl - at);
                const std::size_t k = line.find_first_not_of(' ');
                if (k != std::string::npos && line.compare(k, 5, "type ") == 0) {
                    const std::size_t v = line.find_first_not_of(' ', k + 4);
                    if (v != std::string::npos) srcType = line.substr(v, line.find(';', v) - v);
                }
                if (k != std::string::npos && k > 0) {
                    const std::string key = line.substr(k);
                    if (key == "uniformValue" || (key == "distribution" && srcType == "distribution"))
                        line += std::string(16 - key.size(), ' ');
                }
                padded += line;
                if (nl < fixed.size()) padded += '\n';
                at = nl + 1;
            }
            fixed = padded;
        }
        s += "\nsources\n{\n" + fixed + "}\n";
    }
    return s + io::fileFooter();
}

// The items of an OpenFOAM ascii list as written ("N(a b)", "N{a}", "N\n(\n...\n)"),
// from `pos`: numbers or parenthesised tuples, each as text.
std::vector<std::string> foamListItems13(const std::string& t, std::size_t& pos, const std::string& where) {
    auto ws = [&]() {
        while (pos < t.size() && std::isspace(static_cast<unsigned char>(t[pos]))) ++pos;
    };
    ws();
    std::size_t e = pos;
    while (e < t.size() && std::isdigit(static_cast<unsigned char>(t[e]))) ++e;
    if (e == pos) throw std::runtime_error(where + ": expected a list size");
    const std::size_t n = std::stoul(t.substr(pos, e - pos));
    pos = e;
    ws();
    auto item = [&]() {
        ws();
        std::string v;
        if (pos < t.size() && t[pos] == '(') {
            int depth = 0;
            do {
                if (t[pos] == '(') ++depth;
                if (t[pos] == ')') --depth;
                v += t[pos++];
            } while (pos < t.size() && depth > 0);
        } else {
            while (pos < t.size() && !std::isspace(static_cast<unsigned char>(t[pos])) && t[pos] != ')' &&
                   t[pos] != '}')
                v += t[pos++];
        }
        if (v.empty()) throw std::runtime_error(where + ": bad list item");
        return v;
    };
    std::vector<std::string> out;
    if (pos < t.size() && t[pos] == '{') {
        ++pos;
        const std::string v = item();
        ws();
        if (pos >= t.size() || t[pos] != '}') throw std::runtime_error(where + ": bad uniform list");
        ++pos;
        out.assign(n, v);
        return out;
    }
    if (pos >= t.size() || t[pos] != '(') throw std::runtime_error(where + ": expected '('");
    ++pos;
    for (std::size_t k = 0; k < n; ++k) out.push_back(item());
    ws();
    if (pos >= t.size() || t[pos] != ')') throw std::runtime_error(where + ": list of the wrong size");
    ++pos;
    return out;
}

// The text of an OpenFOAM 13 file after its header banner (from the FoamFile
// dictionary's closing line).
std::size_t foamBodyStart13(const std::string& t) {
    const std::size_t h = t.find("FoamFile");
    const std::size_t c = h == std::string::npos ? std::string::npos : t.find('}', h);
    if (c == std::string::npos) return 0;
    const std::size_t nl = t.find('\n', c);
    const std::size_t sep = t.find("// * * *", c);
    if (sep != std::string::npos) return t.find('\n', sep) + 1;
    return nl == std::string::npos ? t.size() : nl + 1;
}

// reconstructPar of the OpenFOAM 13 Lagrangian clouds at a time: the
// processors' elements one after the other (LagrangianFieldReconstructor).
// Returns false when no processor has a cloud there.
bool reconstructLagrangian13(const std::vector<fs::path>& procTimeDirs, const fs::path& tdir, const std::string& t,
                             const PolyMesh& mesh, const std::vector<const std::vector<label>*>& cellAddr,
                             const std::vector<const std::vector<label>*>& faceAddr,
                             const std::vector<std::string>& patchNames, const std::vector<std::string>& selected,
                             const io::WriteOptions& opts, const char* tool) {
    std::error_code ec;
    std::vector<std::string> clouds;
    std::map<std::string, std::size_t> firstProc;
    for (std::size_t p = 0; p < procTimeDirs.size(); ++p) {
        std::vector<std::string> here;
        for (const auto& ce : fs::directory_iterator(procTimeDirs[p] / "Lagrangian", ec))
            if (ce.is_directory(ec)) here.push_back(ce.path().filename().string());
        std::sort(here.begin(), here.end());
        for (const std::string& c : here)
            if (!firstProc.count(c)) {
                firstProc[c] = p;
                clouds.push_back(c);
            }
    }
    if (clouds.empty()) return false;
    auto readText = [](const fs::path& f) { return io::readFileContents(f.string()); };
    // A value (number or tuple) rewritten at the write precision (OpenFOAM
    // 13 reconstructPar writes at a precision of at least 10).
    auto renumber = [&](const std::string& v) {
        std::string out;
        std::size_t i = 0;
        while (i < v.size()) {
            const char ch = v[i];
            if (ch == '(' || ch == ')' || ch == ' ') {
                out += ch;
                ++i;
                continue;
            }
            std::size_t e = i;
            while (e < v.size() && v[e] != ' ' && v[e] != ')' && v[e] != '(') ++e;
            const std::string tok = v.substr(i, e - i);
            char* end = nullptr;
            const double x = std::strtod(tok.c_str(), &end);
            if (end && *end == '\0' && !tok.empty())
                io::appendScalar(out, x, opts.precision);
            else
                out += tok;
            i = e;
        }
        return out;
    };
    for (const std::string& cloud : clouds) {
        const std::string loc = t + "/Lagrangian/" + cloud;
        const fs::path out = tdir / "Lagrangian" / cloud;
        std::cout << "Reconstructing Lagrangian fields for " << cloud << "\n";
        // Positions.
        std::vector<label> cell, face, faceTri;
        std::vector<std::string> coordinates;
        for (std::size_t p = 0; p < procTimeDirs.size(); ++p) {
            const fs::path d = procTimeDirs[p] / "Lagrangian" / cloud;
            if (!io::fileExists((d / "coordinates").string())) continue;
            auto items = [&](const char* obj) {
                const std::string txt = readText(d / obj);
                std::size_t pos = foamBodyStart13(txt);
                return foamListItems13(txt, pos, (d / obj).string());
            };
            const auto c = items("cell"), f = items("face"), ft = items("faceTri"), x = items("coordinates");
            if (c.size() != x.size() || f.size() != x.size() || ft.size() != x.size())
                throw std::runtime_error((d / "coordinates").string() + ": topology files of different sizes");
            for (std::size_t k = 0; k < x.size(); ++k) {
                const label pc = std::stol(c[k]), pf = std::stol(f[k]);
                if (pc < 0 || static_cast<std::size_t>(pc) >= cellAddr[p]->size() || pf < 0 ||
                    static_cast<std::size_t>(pf) >= faceAddr[p]->size())
                    throw std::runtime_error((d / "cell").string() + ": element out of range");
                const label sf = (*faceAddr[p])[static_cast<std::size_t>(pf)];
                label tri = std::stol(ft[k]);
                const label g = std::abs(sf) - 1;
                if (sf < 0) tri = mesh.faceSize(g) - 1 - tri;
                cell.push_back((*cellAddr[p])[static_cast<std::size_t>(pc)]);
                face.push_back(g);
                faceTri.push_back(tri);
                coordinates.push_back(renumber(x[k]));
            }
        }
        fs::create_directories(out, ec);
        writeLagrangianTopology13(out, loc, cell, face, faceTri, coordinates, opts);
        // Fields, class by class as decomposePar lists them.
        const auto fields = lagrangianFields13(procTimeDirs[firstProc[cloud]] / "Lagrangian" / cloud);
        bool any = false;
        std::string last;
        for (const auto& [name, cls] : fields) {
            if (!selected.empty() && std::find(selected.begin(), selected.end(), name) == selected.end()) continue;
            any = true;
            if (cls != last) std::cout << "\n    Reconstructing " << cls << "s\n\n";
            last = cls;
            std::cout << "        " << name << "\n";
            std::vector<std::string> values;
            std::string dims, rest, firstText;
            std::map<std::string, std::string> patchText;
            bool hasBoundary = false;
            for (std::size_t p = 0; p < procTimeDirs.size(); ++p) {
                const fs::path f = procTimeDirs[p] / "Lagrangian" / cloud / name;
                if (!io::fileExists(f.string()))
                    io::refuse(tool, "Lagrangian field " + name + " missing on processor" + std::to_string(p));
                const std::string txt = readText(f);
                const std::size_t b = foamBodyStart13(txt);
                const std::size_t di = txt.find("dimensions", b), ii = txt.find("internalField", b);
                if (di == std::string::npos || ii == std::string::npos)
                    throw std::runtime_error(f.string() + ": no dimensions or internalField");
                if (p == 0 || dims.empty()) {
                    const std::size_t ds = txt.find_first_not_of(' ', di + 10), de = txt.find(';', di);
                    dims = txt.substr(ds, de - ds);
                }
                std::size_t pos = txt.find_first_not_of(" \t\n", ii + 13);
                // The processor's size: from the topology files' count.
                const std::string ct = readText(procTimeDirs[p] / "Lagrangian" / cloud / "cell");
                std::size_t cp = foamBodyStart13(ct);
                const std::size_t n = foamListItems13(ct, cp, f.string()).size();
                if (txt.compare(pos, 7, "uniform") == 0) {
                    pos += 7;
                    while (std::isspace(static_cast<unsigned char>(txt[pos]))) ++pos;
                    std::size_t e = pos;
                    if (txt[pos] == '(') {
                        e = txt.find(')', pos) + 1;
                    } else {
                        while (e < txt.size() && txt[e] != ';' && !std::isspace(static_cast<unsigned char>(txt[e])))
                            ++e;
                    }
                    values.insert(values.end(), n, txt.substr(pos, e - pos));
                    pos = e;
                } else if (txt.compare(pos, 10, "nonuniform") == 0) {
                    pos = txt.find('>', pos) + 1;
                    const auto v = foamListItems13(txt, pos, f.string());
                    if (v.size() != n) throw std::runtime_error(f.string() + ": field of the wrong size");
                    values.insert(values.end(), v.begin(), v.end());
                } else {
                    throw std::runtime_error(f.string() + ": internalField is neither uniform nor nonuniform");
                }
                const std::size_t semi = txt.find(';', pos);
                std::size_t after = semi + 1;
                const std::size_t bf = txt.find("boundaryField", after);
                if (bf != std::string::npos) {
                    hasBoundary = true;
                    std::size_t q = txt.find('{', bf) + 1;
                    // Patch entries: name { ... }.
                    for (;;) {
                        q = txt.find_first_not_of(" \t\n", q);
                        if (q == std::string::npos || txt[q] == '}') break;
                        std::size_t ne = q;
                        while (ne < txt.size() && !std::isspace(static_cast<unsigned char>(txt[ne])) && txt[ne] != '{')
                            ++ne;
                        const std::string pname = txt.substr(q, ne - q);
                        std::size_t o = txt.find('{', ne), c = o;
                        int depth = 0;
                        for (; c < txt.size(); ++c) {
                            if (txt[c] == '{') ++depth;
                            if (txt[c] == '}' && --depth == 0) break;
                        }
                        if (!patchText.count(pname)) patchText[pname] = txt.substr(o, c + 1 - o);
                        q = c + 1;
                    }
                    after = q + 1;
                }
                if (p == 0) {
                    const std::size_t foot = txt.rfind("// ****");
                    rest = txt.substr(after, (foot == std::string::npos ? txt.size() : foot) - after);
                    rest.erase(rest.find_last_not_of(" \t\n") + 1);
                    if (!rest.empty()) rest += "\n";
                    // (The sources on reconstruction: the types of the
                    // Lagrangian library, which reconstructPar links, are
                    // written by their models, a sub-dictionary after a
                    // padded keyword; the cloud library's (distributionDiameter,
                    // massFlowRate, ...) are copied as dictionaries, the
                    // sub-dictionary's keyword unpadded.)
                    static const std::set<std::string> kLibraryTypes{
                        "distribution", "uniformFixedValue", "internal", "max", "NaN", "noneState", "zero"};
                    std::string unpadded, srcType;
                    for (std::size_t at = 0; at < rest.size();) {
                        std::size_t nl = rest.find('\n', at);
                        if (nl == std::string::npos) nl = rest.size();
                        std::string line = rest.substr(at, nl - at);
                        const std::size_t k = line.find_first_not_of(' ');
                        const std::size_t ke = k == std::string::npos ? k : line.find(' ', k);
                        if (ke != std::string::npos && line.compare(k, ke - k, "type") == 0) {
                            const std::size_t v = line.find_first_not_of(' ', ke);
                            if (v != std::string::npos) srcType = line.substr(v, line.find(';', v) - v);
                        }
                        if (ke != std::string::npos && line.find_first_not_of(' ', ke) == std::string::npos &&
                            !kLibraryTypes.count(srcType))
                            line.erase(ke);
                        unpadded += line;
                        if (nl < rest.size()) unpadded += '\n';
                        at = nl + 1;
                    }
                    rest = unpadded;
                }
            }
            for (std::string& v : values) v = renumber(v);
            bool uniform = !values.empty();
            for (const std::string& v : values) uniform = uniform && v == values[0];
            std::string internal;
            if (uniform) {
                internal = "uniform " + values[0];
            } else {
                internal = "nonuniform List<" + lagrangianListType13(cls) + "> ";
                if (values.size() < 11) {
                    internal += std::to_string(values.size()) + "(";
                    for (std::size_t k = 0; k < values.size(); ++k) internal += (k ? " " : "") + values[k];
                    internal += ")";
                } else {
                    internal += "\n" + std::to_string(values.size()) + "\n(";
                    for (const std::string& v : values) internal += "\n" + v;
                    internal += "\n)\n";
                }
            }
            std::string txt = io::fileHeader(cls, loc, name, opts) + "dimensions      " + dims +
                              ";\n\ninternalField   " + internal + ";";
            if (hasBoundary) {
                txt += "\n\nboundaryField\n{\n";
                for (const std::string& pn : patchNames) {
                    const auto it = patchText.find(pn);
                    txt += "    " + pn + "\n    " +
                           (it != patchText.end() ? it->second
                                                  : std::string("{\n        type            calculated;\n    }")) +
                           "\n";
                }
                txt += "}";
            }
            io::writeFileContents((out / name).string(), txt + rest + io::fileFooter(), false);
        }
        if (!any) std::cout << "\n    (no Lagrangian fields)\n";
        std::cout << "\n";
    }
    return true;
}

// decomposePar of <time>/Lagrangian/<cloud>: each particle goes to the
// processor of its cell, in the file's order; its cell and face become the
// processor's (the first processor face of that face), and its faceTri is
// counted the other way round where the processor sees the face from the
// other side. The fields are split the same way (values as written).
// Without particles (initial fields) every processor gets the fields with
// no elements.
void decomposeLagrangian13(const fs::path& tdir, const std::string& t, const fs::path& root, const PolyMesh& mesh,
                           const std::vector<ProcMesh>& procs, const io::WriteOptions& opts, const char* tool) {
    std::error_code ec;
    const std::size_t np = procs.size();
    for (const auto& ce : fs::directory_iterator(tdir / "Lagrangian", ec)) {
        if (!ce.is_directory(ec)) continue;
        const std::string cloud = ce.path().filename().string();
        const fs::path dir = ce.path();
        for (const char* f : {"coordinates", "cell", "face", "faceTri"})
            if (fs::exists(dir / (std::string(f) + ".gz"), ec))
                io::refuse(tool, "compressed Lagrangian cloud " + cloud + " at time " + t);
        // Per processor: its particles (indices into the file's lists).
        std::vector<std::vector<std::size_t>> picked(np);
        std::vector<std::vector<label>> pCell(np), pFace(np), pTri(np);
        std::vector<std::vector<std::string>> pCoord(np);
        const bool hasParticles = fs::exists(dir / "coordinates", ec);
        if (hasParticles) {
            auto items = [&](const char* obj) {
                if (!fs::exists(dir / obj, ec))
                    io::refuse(tool, "Lagrangian cloud " + cloud + ": " + obj + " missing at time " + t);
                const std::string txt = io::readFileContents((dir / obj).string());
                std::size_t pos = foamBodyStart13(txt);
                return foamListItems13(txt, pos, (dir / obj).string());
            };
            const auto c = items("cell"), f = items("face"), ft = items("faceTri"), x = items("coordinates");
            if (c.size() != x.size() || f.size() != x.size() || ft.size() != x.size())
                throw std::runtime_error((dir / "coordinates").string() + ": topology files of different sizes");
            std::vector<std::pair<int, label>> cellTo(static_cast<std::size_t>(mesh.nCells), {-1, -1});
            for (std::size_t p = 0; p < np; ++p)
                for (std::size_t lc = 0; lc < procs[p].cellAddr.size(); ++lc)
                    cellTo[static_cast<std::size_t>(procs[p].cellAddr[lc])] = {static_cast<int>(p),
                                                                                static_cast<label>(lc)};
            std::vector<std::map<label, label>> firstFace(np);
            for (std::size_t k = 0; k < x.size(); ++k) {
                const label gc = std::stol(c[k]), gf = std::stol(f[k]);
                if (gc < 0 || gc >= mesh.nCells || gf < 0 || static_cast<std::size_t>(gf) >= mesh.owner.size())
                    throw std::runtime_error((dir / "cell").string() + ": element out of range");
                const auto [p, lc] = cellTo[static_cast<std::size_t>(gc)];
                if (p < 0) throw std::runtime_error((dir / "cell").string() + ": cell on no processor");
                const ProcMesh& pm = procs[static_cast<std::size_t>(p)];
                std::map<label, label>& ff = firstFace[static_cast<std::size_t>(p)];
                if (ff.empty())
                    for (std::size_t i = 0; i < pm.faces.size(); ++i)
                        ff.emplace(pm.faces[i].orig, static_cast<label>(i));
                const auto it = ff.find(gf);
                if (it == ff.end())
                    throw std::runtime_error((dir / "face").string() + ": face " + std::to_string(gf) +
                                             " not on processor" + std::to_string(p));
                const label lf = it->second;
                label tri = std::stol(ft[k]);
                const bool own = mesh.owner[static_cast<std::size_t>(gf)] == gc;
                const bool procOwn = pm.mesh.owner[static_cast<std::size_t>(lf)] == lc;
                if (own != procOwn) tri = pm.mesh.faceSize(lf) - 1 - tri;
                picked[static_cast<std::size_t>(p)].push_back(k);
                pCell[static_cast<std::size_t>(p)].push_back(lc);
                pFace[static_cast<std::size_t>(p)].push_back(lf);
                pTri[static_cast<std::size_t>(p)].push_back(tri);
                pCoord[static_cast<std::size_t>(p)].push_back(x[k]);
            }
        }
        const auto fields = lagrangianFields13(dir);
        std::cout << "Decomposing Lagrangian fields for " << cloud << "\n";
        std::string last;
        const std::string loc = t + "/Lagrangian/" + cloud;
        for (const auto& [name, cls] : fields) {
            if (cls != last) std::cout << "\n    Decomposing " << cls << "s\n\n";
            last = cls;
            std::cout << "        " << name << "\n";
            io::ParseOptions po;
            po.keepUnits = true;
            const io::Dictionary d = io::readDictionary((dir / name).string(), po);
            // The field's values as written (one per particle).
            std::vector<std::string> values;
            std::string uniformValue;
            if (hasParticles) {
                const std::string txt = io::readFileContents((dir / name).string());
                const std::size_t ii = txt.find("internalField", foamBodyStart13(txt));
                if (ii == std::string::npos) throw std::runtime_error((dir / name).string() + ": no internalField");
                std::size_t pos = txt.find_first_not_of(" \t\n", ii + 13);
                if (txt.compare(pos, 7, "uniform") == 0) {
                    pos = txt.find_first_not_of(" \t\n", pos + 7);
                    const std::size_t e = txt[pos] == '(' ? txt.find(')', pos) + 1 : txt.find_first_of(" \t\n;", pos);
                    uniformValue = txt.substr(pos, e - pos);
                } else if (txt.compare(pos, 10, "nonuniform") == 0) {
                    pos = txt.find('>', pos) + 1;
                    values = foamListItems13(txt, pos, (dir / name).string());
                } else {
                    throw std::runtime_error((dir / name).string() + ": internalField is neither uniform nor nonuniform");
                }
            }
            for (std::size_t p = 0; p < np; ++p) {
                const fs::path pdir = root / ("processor" + std::to_string(p)) / t / "Lagrangian" / cloud;
                fs::create_directories(pdir, ec);
                std::string internal = "nonuniform List<" + lagrangianListType13(cls) + "> ";
                const std::vector<std::size_t>& ks = picked[p];
                if (!uniformValue.empty() && !ks.empty()) {
                    internal = "uniform " + uniformValue;
                } else if (ks.empty()) {
                    internal += "0()";
                } else {
                    for (std::size_t k : ks)
                        if (k >= values.size()) throw std::runtime_error((dir / name).string() + ": too few values");
                    if (ks.size() < 11) {
                        internal += std::to_string(ks.size()) + "(";
                        for (std::size_t j = 0; j < ks.size(); ++j) internal += (j ? " " : "") + values[ks[j]];
                        internal += ")";
                    } else {
                        internal += "\n" + std::to_string(ks.size()) + "\n(";
                        for (std::size_t k : ks) internal += "\n" + values[k];
                        internal += "\n)\n";
                    }
                }
                io::writeFileContents((pdir / name).string(),
                                      lagrangianFieldText13(cls, loc, name, d, internal, procs[p].extras.patches, opts),
                                      false);
            }
        }
        for (std::size_t p = 0; p < np; ++p) {
            const fs::path pdir = root / ("processor" + std::to_string(p)) / t / "Lagrangian" / cloud;
            fs::create_directories(pdir, ec);
            writeLagrangianTopology13(pdir, loc, pCell[p], pFace[p], pTri[p], pCoord[p], opts);
        }
        std::cout << "\n";
    }
}

// `parallelForm`: makeFaMesh -parallel's processor area meshes (faMesh
// built on each processor, faMeshReconstructor's addressing): patch edges
// in processor edge order, processor patches by neighbour, their edges in
// the lower processor's edge order (patchTuple::sort), faceProcAddressing
// written with the edge addressing (as v2606 writes it). `nbrSorted`:
// redistributePar's form (faMeshDistributor): processor patches by
// neighbour, edges as decomposePar orders them.
void decomposeFaMesh2412(const fs::path& root, const PolyMesh& mesh, const std::vector<ProcMesh>& procs,
                         const std::string& t, bool doFields, const io::WriteOptions& opts, int logPrecision,
                         const std::function<void()>& procTime, const char* tool, bool parallelForm = false,
                         bool nbrSorted = false) {
    const fs::path faDir = root / "constant" / "finite-area" / "faMesh";
    const std::vector<label> faceLabels = fa::readFaceLabels((faDir / "faceLabels").string());
    const std::vector<fa::FaPatch> gPatches = fa::readFaBoundary((faDir / "faBoundary").string());
    const int nProcs = static_cast<int>(procs.size());
    const auto nF = faceLabels.size();
    for (const fa::FaPatch& p : gPatches)
        if (p.type != "patch" && p.type != "empty" && p.type != "symmetry")
            io::refuse(tool, "finite-area patch " + p.name + " of type " + p.type);
    std::vector<std::vector<label>> gFaces;
    gFaces.reserve(nF);
    for (label f : faceLabels) {
        if (f < mesh.nInternalFaces() || f >= mesh.nFaces())
            throw std::runtime_error((faDir / "faceLabels").string() + ": face " + std::to_string(f) +
                                     " is not a boundary face");
        gFaces.emplace_back(mesh.face(f), mesh.face(f) + mesh.faceSize(f));
    }
    const PrimitivePatch gpp(gFaces);
    for (const auto& ef : gpp.edgeFaces)
        if (ef.size() > 2) io::refuse(tool, "finite-area edges shared by more than two faces");
    // The area mesh's edges: internal, then each patch's.
    const label nInt = gpp.nInternalEdges;
    std::vector<label> gEdgePP;
    for (label e = 0; e < nInt; ++e) gEdgePP.push_back(e);
    std::vector<label> gStart;
    for (const fa::FaPatch& p : gPatches) {
        gStart.push_back(static_cast<label>(gEdgePP.size()));
        gEdgePP.insert(gEdgePP.end(), p.edgeLabels.begin(), p.edgeLabels.end());
    }
    if (gEdgePP.size() != gpp.edges.size())
        throw std::runtime_error((faDir / "faBoundary").string() + ": the patches do not hold every boundary edge");
    const auto nE = gEdgePP.size();
    auto key = [](label a, label b) {
        if (a > b) std::swap(a, b);
        return (static_cast<std::uint64_t>(a) << 32) | static_cast<std::uint64_t>(static_cast<std::uint32_t>(b));
    };
    std::unordered_map<std::uint64_t, label> edgeIndex;
    std::vector<label> eOwn(nE), eNbr(nE, -1);
    for (std::size_t ge = 0; ge < nE; ++ge) {
        const auto pe = static_cast<std::size_t>(gEdgePP[ge]);
        const auto& ed = gpp.edges[pe];
        edgeIndex.emplace(
            key(gpp.meshPoints[static_cast<std::size_t>(ed[0])], gpp.meshPoints[static_cast<std::size_t>(ed[1])]),
            static_cast<label>(ge));
        eOwn[ge] = gpp.edgeFaces[pe][0];
        if (gpp.edgeFaces[pe].size() > 1) eNbr[ge] = gpp.edgeFaces[pe][1];
    }
    std::unordered_map<label, label> gLocalPoint;
    for (std::size_t i = 0; i < gpp.meshPoints.size(); ++i) gLocalPoint[gpp.meshPoints[i]] = static_cast<label>(i);

    // faceToProc: the processor holding the volume face.
    std::vector<int> cellProc(static_cast<std::size_t>(mesh.nCells), -1);
    std::vector<label> procFaceOf(static_cast<std::size_t>(mesh.nFaces()), -1);
    for (int p = 0; p < nProcs; ++p) {
        const ProcMesh& pm = procs[static_cast<std::size_t>(p)];
        for (label c : pm.cellAddr) cellProc[static_cast<std::size_t>(c)] = p;
        for (std::size_t i = static_cast<std::size_t>(pm.mesh.nInternalFaces()); i < pm.faces.size(); ++i)
            if (pm.faces[i].orig >= mesh.nInternalFaces())
                procFaceOf[static_cast<std::size_t>(pm.faces[i].orig)] = static_cast<label>(i);
    }
    std::vector<int> faceToProc(nF);
    std::vector<std::vector<label>> procFaceAddr(static_cast<std::size_t>(nProcs));
    for (std::size_t f = 0; f < nF; ++f) {
        faceToProc[f] = cellProc[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(faceLabels[f])])];
        procFaceAddr[static_cast<std::size_t>(faceToProc[f])].push_back(static_cast<label>(f));
    }
    // (Every processor Time made reads the controlDict's switches again.)
    auto procTimes = [&] {
        for (int p = 0; p < nProcs; ++p) procTime();
    };
    std::cout << "\nFinite area mesh decomposition\n\nCalculating distribution of finiteArea faces\n";
    procTimes();
    std::cout << "\nFinished decomposition in 0 s\n\nDistributing faces to processors\n";
    procTimes();

    struct ProcFa {
        std::vector<label> faceLabels, pointAddr, patchEdgeAddr, edgeAddr, boundaryAddr, edgeFace;
        std::unordered_map<label, label> edgeMap;  // complete area-mesh edge -> processor primitive-patch edge
        label nInt = 0, nPoints = 0, nPpEdges = 0;
        std::vector<label> patchStart, patchSize;
        std::vector<int> nbrProcs;
        std::vector<std::vector<label>> nbrEdges;
    };
    std::vector<ProcFa> pf(static_cast<std::size_t>(nProcs));
    for (int p = 0; p < nProcs; ++p) {
        const ProcMesh& pm = procs[static_cast<std::size_t>(p)];
        ProcFa& P = pf[static_cast<std::size_t>(p)];
        std::vector<std::vector<label>> faces;
        for (label f : procFaceAddr[static_cast<std::size_t>(p)]) {
            const label pfc = procFaceOf[static_cast<std::size_t>(faceLabels[static_cast<std::size_t>(f)])];
            P.faceLabels.push_back(pfc);
            faces.emplace_back(pm.mesh.face(pfc), pm.mesh.face(pfc) + pm.mesh.faceSize(pfc));
        }
        const PrimitivePatch ppp(faces);
        P.nInt = ppp.nInternalEdges;
        P.nPoints = static_cast<label>(ppp.meshPoints.size());
        P.nPpEdges = static_cast<label>(ppp.edges.size());
        for (label mp : ppp.meshPoints)
            P.pointAddr.push_back(gLocalPoint.at(pm.pointAddr[static_cast<std::size_t>(mp)]));
        for (std::size_t e = 0; e < ppp.edges.size(); ++e) {
            const auto& ed = ppp.edges[e];
            const label a = pm.pointAddr[static_cast<std::size_t>(ppp.meshPoints[static_cast<std::size_t>(ed[0])])];
            const label b = pm.pointAddr[static_cast<std::size_t>(ppp.meshPoints[static_cast<std::size_t>(ed[1])])];
            const auto it = edgeIndex.find(key(a, b));
            if (it == edgeIndex.end()) throw std::runtime_error("finite-area decomposition: processor edge not found");
            P.patchEdgeAddr.push_back(it->second);
            P.edgeMap[it->second] = static_cast<label>(e);
            P.edgeFace.push_back(ppp.edgeFaces[e][0]);
        }
    }
    std::cout << "\nDistributing edges to processors\n";
    std::vector<std::vector<label>> edgeList(static_cast<std::size_t>(nProcs));
    for (int p = 0; p < nProcs; ++p) {
        const ProcFa& P = pf[static_cast<std::size_t>(p)];
        edgeList[static_cast<std::size_t>(p)].assign(P.patchEdgeAddr.begin(), P.patchEdgeAddr.begin() + P.nInt);
    }
    for (label ge = 0; ge < nInt; ++ge) {
        const int o = faceToProc[static_cast<std::size_t>(eOwn[static_cast<std::size_t>(ge)])];
        const int n = faceToProc[static_cast<std::size_t>(eNbr[static_cast<std::size_t>(ge)])];
        if (o == n) continue;
        const std::array<std::pair<int, int>, 2> sides = {{{o, n}, {n, o}}};
        for (const auto& [a, b] : sides) {
            ProcFa& A = pf[static_cast<std::size_t>(a)];
            auto it = std::find(A.nbrProcs.begin(), A.nbrProcs.end(), b);
            if (it == A.nbrProcs.end()) {
                A.nbrProcs.push_back(b);
                A.nbrEdges.emplace_back();
                it = A.nbrProcs.end() - 1;
            }
            A.nbrEdges[static_cast<std::size_t>(it - A.nbrProcs.begin())].push_back(ge);
        }
    }
    for (std::size_t pi = 0; pi < gPatches.size(); ++pi) {
        for (int p = 0; p < nProcs; ++p) {
            pf[static_cast<std::size_t>(p)].patchStart.push_back(
                static_cast<label>(edgeList[static_cast<std::size_t>(p)].size()));
            pf[static_cast<std::size_t>(p)].patchSize.push_back(0);
        }
        for (label i = 0; i < gPatches[pi].size(); ++i) {
            const label ge = gStart[pi] + i;
            const int p = faceToProc[static_cast<std::size_t>(eOwn[static_cast<std::size_t>(ge)])];
            edgeList[static_cast<std::size_t>(p)].push_back(ge);
            ++pf[static_cast<std::size_t>(p)].patchSize[pi];
        }
    }
    if (parallelForm || nbrSorted) {
        for (int p = 0; p < nProcs; ++p) {
            ProcFa& P = pf[static_cast<std::size_t>(p)];
            auto& el = edgeList[static_cast<std::size_t>(p)];
            const auto byLocal = [&P](label a, label b) { return P.edgeMap.at(a) < P.edgeMap.at(b); };
            for (std::size_t pi = 0; parallelForm && pi < gPatches.size(); ++pi) {
                const auto b = el.begin() + P.patchStart[pi];
                std::sort(b, b + P.patchSize[pi], byLocal);
            }
            std::vector<std::size_t> order(P.nbrProcs.size());
            for (std::size_t k = 0; k < order.size(); ++k) order[k] = k;
            std::sort(order.begin(), order.end(),
                      [&P](std::size_t a, std::size_t b) { return P.nbrProcs[a] < P.nbrProcs[b]; });
            std::vector<int> procsSorted;
            std::vector<std::vector<label>> edgesSorted;
            for (std::size_t k : order) {
                const int q = P.nbrProcs[k];
                std::vector<label> es = P.nbrEdges[k];
                const ProcFa& lo = pf[static_cast<std::size_t>(std::min(p, q))];
                if (parallelForm)
                    std::sort(es.begin(), es.end(),
                              [&lo](label a, label b) { return lo.edgeMap.at(a) < lo.edgeMap.at(b); });
                procsSorted.push_back(q);
                edgesSorted.push_back(std::move(es));
            }
            P.nbrProcs = std::move(procsSorted);
            P.nbrEdges = std::move(edgesSorted);
        }
    }
    for (int p = 0; p < nProcs; ++p) {
        ProcFa& P = pf[static_cast<std::size_t>(p)];
        P.edgeAddr = edgeList[static_cast<std::size_t>(p)];
        for (const auto& es : P.nbrEdges) P.edgeAddr.insert(P.edgeAddr.end(), es.begin(), es.end());
        if (static_cast<label>(P.edgeAddr.size()) != P.nPpEdges)
            throw std::runtime_error("finite-area decomposition: processor " + std::to_string(p) +
                                     " edges do not add up");
        for (std::size_t pi = 0; pi < gPatches.size(); ++pi) P.boundaryAddr.push_back(static_cast<label>(pi));
        for (std::size_t k = 0; k < P.nbrProcs.size(); ++k) P.boundaryAddr.push_back(-1);
    }
    std::cout << "\nCalculating processor boundary addressing\n";
    procTimes();
    std::cout << "\nConstructing processor FA meshes\n";

    // The processor meshes.
    std::vector<std::vector<fa::FaPatch>> procPatches(static_cast<std::size_t>(nProcs));
    std::size_t maxFaces = 0, totFaces = 0, maxEdges = 0, totEdges = 0, maxPatches = 0, totPatches = 0;
    std::ostringstream os;
    os.precision(logPrecision);
    for (int p = 0; p < nProcs; ++p) {
        const ProcMesh& pm = procs[static_cast<std::size_t>(p)];
        ProcFa& P = pf[static_cast<std::size_t>(p)];
        std::vector<fa::FaPatch>& out = procPatches[static_cast<std::size_t>(p)];
        for (std::size_t pi = 0; pi < gPatches.size(); ++pi) {
            fa::FaPatch q;
            q.name = gPatches[pi].name;
            q.type = gPatches[pi].type;
            // (labelList::find in the processor's boundaryProcAddressing.)
            const auto it = std::find(pm.patchAddr.begin(), pm.patchAddr.end(), gPatches[pi].ngbPolyPatchIndex);
            q.ngbPolyPatchIndex = it == pm.patchAddr.end() ? -1 : static_cast<label>(it - pm.patchAddr.begin());
            for (label i = P.patchStart[pi]; i < P.patchStart[pi] + P.patchSize[pi]; ++i)
                q.edgeLabels.push_back(P.edgeMap.at(P.edgeAddr[static_cast<std::size_t>(i)]));
            out.push_back(std::move(q));
        }
        std::size_t nProcEdges = 0, nBoundaryEdges = 0;
        for (std::size_t k = 0; k < P.nbrProcs.size(); ++k) {
            fa::FaPatch q;
            q.name = "procBoundary" + std::to_string(p) + "to" + std::to_string(P.nbrProcs[k]);
            q.type = "processor";
            q.myProcNo = p;
            q.neighbProcNo = P.nbrProcs[k];
            for (label ge : P.nbrEdges[k]) q.edgeLabels.push_back(P.edgeMap.at(ge));
            out.push_back(std::move(q));
        }
        const fs::path pdir = root / ("processor" + std::to_string(p)) / "constant" / "finite-area" / "faMesh";
        const std::string loc = "constant/finite-area/faMesh";
        fa::writeFaMeshFiles(pdir.string(), P.faceLabels, out, loc, true, opts);
        const std::size_t nFaces = procFaceAddr[static_cast<std::size_t>(p)].size();
        procTime();
        std::cout << "\nProcessor " << p << (nFaces ? "\n    " : ": ") << "Number of faces = " << nFaces << "\n";
        if (nFaces) std::cout << "    Number of points = " << P.nPoints << "\n";
        for (const fa::FaPatch& q : out) {
            if (q.processor()) {
                std::cout << "    Number of edges shared with processor " << q.neighbProcNo << " = " << q.size()
                          << "\n";
                nProcEdges += static_cast<std::size_t>(q.size());
            } else {
                nBoundaryEdges += static_cast<std::size_t>(q.size());
            }
        }
        if (nFaces && (nBoundaryEdges || nProcEdges))
            std::cout << "    Number of processor patches = " << P.nbrProcs.size()
                      << "\n    Number of processor edges = " << nProcEdges
                      << "\n    Number of boundary edges = " << nBoundaryEdges << "\n";
        totFaces += nFaces;
        maxFaces = std::max(maxFaces, nFaces);
        totEdges += nProcEdges;
        maxEdges = std::max(maxEdges, nProcEdges);
        totPatches += P.nbrProcs.size();
        maxPatches = std::max(maxPatches, P.nbrProcs.size());
        writeLabelList(pdir / "pointProcAddressing", "labelList", "pointProcAddressing", loc, P.pointAddr, opts);
        // v2606: edges encoded as faces are (+1, negative on the side of
        // the edge's neighbour face).
        std::vector<label> edgeAddr = P.edgeAddr;
        if (io::esiVersion() >= 2606)
            for (label& ge : edgeAddr) {
                const bool nbrSide =
                    ge < nInt && faceToProc[static_cast<std::size_t>(eOwn[static_cast<std::size_t>(ge)])] != p;
                ge = nbrSide ? -(ge + 1) : ge + 1;
            }
        writeLabelList(pdir / "edgeProcAddressing", "labelList", "edgeProcAddressing", loc, edgeAddr, opts);
        writeLabelList(pdir / "faceProcAddressing", "labelList", "faceProcAddressing", loc,
                       parallelForm ? edgeAddr : procFaceAddr[static_cast<std::size_t>(p)], opts);
        writeLabelList(pdir / "boundaryProcAddressing", "labelList", "boundaryProcAddressing", loc, P.boundaryAddr,
                       opts);
    }
    os << "\nNumber of processor edges = " << totEdges / 2 << "\nMax number of faces = " << maxFaces;
    if (maxFaces != totFaces) {
        const double avg = double(totFaces) / nProcs;
        os << " (" << 100.0 * (double(maxFaces) - avg) / avg << "% above average " << avg << ')';
    }
    os << "\nMax number of processor patches = " << maxPatches;
    if (totPatches) {
        const double avg = double(totPatches) / nProcs;
        os << " (" << 100.0 * (double(maxPatches) - avg) / avg << "% above average " << avg << ')';
    }
    os << "\nMax number of edges between processors = " << maxEdges;
    if (totEdges) {
        const double avg = double(totEdges) / nProcs;
        os << " (" << 100.0 * (double(maxEdges) - avg) / avg << "% above average " << avg << ')';
    }
    os << "\n\n";
    std::cout << os.str();

    // Area fields.
    std::vector<std::pair<std::string, std::string>> fields;
    const fs::path fdir = root / t / "finite-area";
    std::error_code ec;
    if (doFields && fs::is_directory(fdir, ec)) {
        std::vector<std::string> names;
        for (const auto& e : fs::directory_iterator(fdir, ec))
            if (e.is_regular_file(ec)) names.push_back(e.path().filename().string());
        std::sort(names.begin(), names.end());
        for (const std::string& n : names) {
            if (n.size() > 3 && n.compare(n.size() - 3, 3, ".gz") == 0)
                io::refuse(tool, (fdir / n).string() + ": compressed finite-area fields");
            const std::string cls = fieldClass((fdir / n).string());
            if (cls.rfind("edge", 0) == 0 && io::fieldComponents(cls))
                io::refuse(tool, (fdir / n).string() + ": finite-area edge fields (" + cls + ")");
            if (cls.rfind("area", 0) == 0 && io::fieldComponents(cls)) fields.emplace_back(n, cls);
        }
    }
    std::cout << "\nFinite area field transfer: " << fields.size() << " fields\n";
    if (fields.empty()) return;
    std::vector<io::PatchInfo> infos;
    std::vector<label> sizes;
    for (const fa::FaPatch& p : gPatches) {
        io::PatchInfo pi;
        pi.name = p.name;
        pi.type = p.type;
        if (p.type != "patch") pi.groups.push_back(p.type);
        infos.push_back(std::move(pi));
        sizes.push_back(p.type == "empty" ? 0 : p.size());
    }
    struct Read {
        io::FieldData f;
        std::vector<double> internal;
        std::vector<std::vector<double>> value, inletValue;
    };
    std::vector<Read> read;
    for (const auto& [name, cls] : fields) {
        const std::string path = (fdir / name).string();
        Read r;
        r.f = io::readField(path, &infos, &sizes, static_cast<long long>(nF));
        const int nc = r.f.nComponents;
        r.internal = r.f.internalValues(nF);
        for (std::size_t q = 0; q < gPatches.size(); ++q) {
            const io::PatchFieldData& pd = r.f.patches[q];
            const std::string& ty = pd.type;
            const std::string where = path + ": patch " + pd.name;
            const auto n = static_cast<std::size_t>(sizes[q]);
            if (pd.dict.found("patchType")) io::refuse(tool, where + ": patchType");
            const bool constraint = gPatches[q].type != "patch";
            if (constraint ? ty != gPatches[q].type
                           : !(ty == "fixedValue" || ty == "calculated" || ty == "zeroGradient" || ty == "slip" ||
                               ty == "inletOutlet" || ty == "clampedPlate"))
                io::refuse(tool, where + ": finite-area patch field type " + ty);
            std::vector<double> v, iv;
            if (ty == "fixedValue" || ty == "calculated" || ty == "inletOutlet") {
                if (!pd.hasValue) io::refuse(tool, where + ": " + ty + " without a value");
                v = r.f.patchValues(q, n);
            }
            if (ty == "inletOutlet") iv = io::readPatchEntry(pd.dict, "inletValue", nc, n);
            if (ty == "clampedPlate") {
                // (its dictionary constructor evaluates: the edge faces' values)
                for (std::size_t i = 0; i < n; ++i) {
                    const label own = eOwn[static_cast<std::size_t>(gStart[q]) + i];
                    for (int k = 0; k < nc; ++k) v.push_back(r.internal[static_cast<std::size_t>(own * nc + k)]);
                }
            }
            r.value.push_back(std::move(v));
            r.inletValue.push_back(std::move(iv));
        }
        read.push_back(std::move(r));
    }
    for (int p = 0; p < nProcs; ++p) {
        std::cout << "    Processor " << p << "\n";
        procTime();
        const ProcFa& P = pf[static_cast<std::size_t>(p)];
        const auto& fAddr = procFaceAddr[static_cast<std::size_t>(p)];
        const auto& patches = procPatches[static_cast<std::size_t>(p)];
        const fs::path out = root / ("processor" + std::to_string(p)) / t / "finite-area";
        fs::create_directories(out, ec);
        for (const Read& r : read) {
            const int nc = r.f.nComponents;
            auto take = [&](const std::vector<double>& from, label i, std::vector<double>& to) {
                for (int k = 0; k < nc; ++k) to.push_back(from[static_cast<std::size_t>(i * nc + k)]);
            };
            io::FieldData o;
            o.name = r.f.name;
            o.className = r.f.className;
            o.nComponents = nc;
            o.dimensions = r.f.dimensions;
            o.internalUniform = false;
            for (label f : fAddr) take(r.internal, f, o.internal);
            const char* lt = nc == 1 ? "scalar" : nc == 3 ? "vector" : nc == 6 ? "symmTensor" : "tensor";
            if (r.f.className.find("SphericalTensor") != std::string::npos) lt = "sphericalTensor";
            for (std::size_t q = 0; q < patches.size(); ++q) {
                const fa::FaPatch& fp = patches[q];
                io::PatchFieldData pd;
                pd.name = fp.name;
                pd.valueUniform = false;
                std::vector<double> v, iv;
                if (q < gPatches.size()) {
                    const io::PatchFieldData& src = r.f.patches[q];
                    pd.type = src.type;
                    pd.dict.setText("type", src.type);
                    for (label i = 0; i < fp.size(); ++i) {
                        const label ge = P.edgeAddr[static_cast<std::size_t>(P.patchStart[q] + i)];
                        const label li = ge - gStart[q];
                        if (!r.value[q].empty()) take(r.value[q], li, v);
                        if (!r.inletValue[q].empty()) take(r.inletValue[q], li, iv);
                    }
                    if (src.type == "inletOutlet") {
                        const std::string phiDefault =
                            io::esiVersion() >= 2606 ? "phis" : "phi";  // (v2606 inletOutletFaPatchField)
                        std::string phi = phiDefault;
                        src.dict.readIfPresent("phi", phi);
                        if (phi != phiDefault) pd.dict.setText("phi", phi);
                        pd.dict.setText("inletValue", dictFieldText(iv, nc, lt, opts));
                    }
                    if (!r.value[q].empty() || src.type == "fixedValue" || src.type == "calculated") {
                        pd.hasValue = true;
                        pd.value = v;
                    }
                } else {
                    // processorFaPatchField: the face across.
                    pd.type = "processor";
                    pd.dict.setText("type", "processor");
                    for (label i = 0; i < fp.size(); ++i) {
                        const label ge =
                            P.patchEdgeAddr[static_cast<std::size_t>(fp.edgeLabels[static_cast<std::size_t>(i)])];
                        const label own = fAddr[static_cast<std::size_t>(
                            P.edgeFace[static_cast<std::size_t>(fp.edgeLabels[static_cast<std::size_t>(i)])])];
                        const label across = eOwn[static_cast<std::size_t>(ge)] == own
                                                 ? eNbr[static_cast<std::size_t>(ge)]
                                                 : eOwn[static_cast<std::size_t>(ge)];
                        take(r.internal, across, v);
                    }
                    pd.hasValue = true;
                    pd.value = v;
                }
                o.patches.push_back(std::move(pd));
            }
            io::writeField((out / r.f.name).string(), o, t + "/finite-area", opts);
        }
    }
}

// v2412 reconstructPar's finite-area fields (faFieldReconstructor), area
// fields named in processor0's <t>/finite-area: the internal values put in
// place by each processor's faceProcAddressing, each original patch's
// values by its edgeProcAddressing (the patch field's type and entries from
// the first processor), empty patches empty. Returns false when there are
// no area fields. Edge fields are refused.
// Set by redistributePar: area faces mapped through the volume mesh when the
// area faceProcAddressing is v2606 makeFaMesh -parallel's edge list.
bool gFaFaceAddrFromVolume = false;

bool reconstructFa2412(const fs::path& root, int nProcs, const std::string& t, const io::WriteOptions& opts,
                       const char* tool) {
    std::error_code ec;
    const fs::path fdir0 = root / "processor0" / t / "finite-area";
    std::vector<std::pair<std::string, std::string>> fields, edgeFields;  // name, class
    if (fs::is_directory(fdir0, ec))
        for (const auto& e : fs::directory_iterator(fdir0, ec)) {
            if (!e.is_regular_file(ec)) continue;
            const std::string n = e.path().filename().string();
            if (n.size() > 3 && n.compare(n.size() - 3, 3, ".gz") == 0)
                io::refuse(tool, e.path().string() + ": compressed finite-area fields");
            const std::string cls = fieldClass(e.path().string());
            if (cls.rfind("edge", 0) == 0 && io::fieldComponents(cls)) {
                // v2606 encodes the edges' direction in edgeProcAddressing:
                // its edge fields are not ported.
                if (io::esiVersion() >= 2606)
                    io::refuse(tool, e.path().string() + ": finite-area edge fields (" + cls + ")");
                edgeFields.emplace_back(n, cls);
            }
            if (cls.rfind("area", 0) == 0 && io::fieldComponents(cls)) fields.emplace_back(n, cls);
        }
    if (fields.empty() && edgeFields.empty()) return false;
    std::cout << "Reconstructing FA fields\n\n";
    const fs::path gDir = root / "constant" / "finite-area" / "faMesh";
    const std::vector<label> gFaceLabels = fa::readFaceLabels((gDir / "faceLabels").string());
    const std::size_t nF = gFaceLabels.size();
    const std::vector<fa::FaPatch> gPatches = fa::readFaBoundary((gDir / "faBoundary").string());
    struct ProcFaR {
        std::vector<fa::FaPatch> patches;
        std::vector<label> faceAddr, edgeAddr, bAddr;
        std::vector<io::PatchInfo> infos;
        std::vector<label> sizes;
        label nInternal = 0;
    };
    std::vector<ProcFaR> P(static_cast<std::size_t>(nProcs));
    label nEdges = 0;
    for (int p = 0; p < nProcs; ++p) {
        ProcFaR& R = P[static_cast<std::size_t>(p)];
        const fs::path d = root / ("processor" + std::to_string(p)) / "constant" / "finite-area" / "faMesh";
        R.patches = fa::readFaBoundary((d / "faBoundary").string());
        R.faceAddr = io::readSetLabels((d / "faceProcAddressing").string());
        R.edgeAddr = io::readSetLabels((d / "edgeProcAddressing").string());
        const std::vector<label> fl = fa::readFaceLabels((d / "faceLabels").string());
        if (R.faceAddr.size() != fl.size()) {
            // v2606's makeFaMesh -parallel writes its edge addressing as
            // faceProcAddressing (OpenFOAM's reconstructPar fails on it).
            if (!gFaFaceAddrFromVolume)
                io::refuse(tool, (d / "faceProcAddressing").string() +
                                     ": not one entry per area face (v2606 makeFaMesh -parallel writes the edge "
                                     "addressing there; OpenFOAM's reconstructPar fails on it too)");
            // The area faces' undecomposed faces through the volume mesh's
            // faceProcAddressing (turning index), then their serial area
            // faces.
            std::unordered_map<label, label> serialFace;
            for (std::size_t i = 0; i < gFaceLabels.size(); ++i) serialFace[gFaceLabels[i]] = static_cast<label>(i);
            const std::vector<label> vfa = io::readSetLabels(
                (root / ("processor" + std::to_string(p)) / "constant/polyMesh/faceProcAddressing").string());
            R.faceAddr.assign(fl.size(), -1);
            for (std::size_t i = 0; i < fl.size(); ++i) {
                const label v = vfa.at(static_cast<std::size_t>(fl[i]));
                const auto it = serialFace.find((v < 0 ? -v : v) - 1);
                if (it == serialFace.end())
                    throw std::runtime_error(d.string() + ": area face " + std::to_string(i) +
                                             " is not on the undecomposed area mesh");
                R.faceAddr[i] = it->second;
            }
        }
        R.bAddr = io::readSetLabels((d / "boundaryProcAddressing").string());
        if (R.bAddr.size() != R.patches.size())
            throw std::runtime_error(d.string() + ": boundaryProcAddressing size differs from faBoundary");
        label nb = 0;
        for (const fa::FaPatch& fp : R.patches) {
            io::PatchInfo pi;
            pi.name = fp.name;
            pi.type = fp.type;
            if (fp.type != "patch") pi.groups.push_back(fp.type);
            R.infos.push_back(std::move(pi));
            R.sizes.push_back(fp.type == "empty" ? 0 : fp.size());
            nb += fp.size();
        }
        R.nInternal = static_cast<label>(R.edgeAddr.size()) - nb;
    }
    // v2606 (faFieldReconstructor): edgeProcAddressing with a turning index
    // (+1, negative across), unless the last processor with a value <= 0
    // has a 0 (2512 and earlier, unencoded).
    if (io::esiVersion() >= 2606) {
        bool encoded = true;
        for (int p = nProcs - 1; p >= 0; --p) {
            const auto& addr = P[static_cast<std::size_t>(p)].edgeAddr;
            const auto it = std::find_if(addr.begin(), addr.end(), [](label v) { return v <= 0; });
            if (it == addr.end()) continue;
            encoded = *it != 0;
            break;
        }
        if (encoded)
            for (ProcFaR& R : P)
                for (label& e : R.edgeAddr) e = (e < 0 ? -e : e) - 1;
    }
    for (const ProcFaR& R : P)
        for (label e : R.edgeAddr) nEdges = std::max(nEdges, e + 1);
    std::vector<label> gStart(gPatches.size(), 0);
    label gb = 0;
    for (const fa::FaPatch& gp : gPatches) gb += gp.size();
    for (std::size_t q = 0; q < gPatches.size(); ++q)
        gStart[q] = q == 0 ? nEdges - gb : gStart[q - 1] + gPatches[q - 1].size();
    for (const fa::FaPatch& gp : gPatches)
        if (gp.type != "patch" && gp.type != "empty" && gp.type != "symmetry")
            io::refuse(tool, "finite-area patch " + gp.name + " of type " + gp.type);
    // Field order: area scalar, vector, sphericalTensor, symmTensor, tensor;
    // names sorted.
    const std::vector<std::string> order = {"areaScalarField", "areaVectorField", "areaSphericalTensorField",
                                            "areaSymmTensorField", "areaTensorField"};
    const fs::path out = root / t / "finite-area";
    fs::create_directories(out, ec);
    for (const std::string& cls : order) {
        std::vector<std::string> names;
        for (const auto& [n, c] : fields)
            if (c == cls) names.push_back(n);
        if (names.empty()) continue;
        std::sort(names.begin(), names.end());
        std::cout << "    Reconstructing " << cls << "s\n\n";
        for (const std::string& name : names) {
            std::cout << "        " << name << "\n";
            io::FieldData o;
            std::vector<double> internal;
            std::vector<std::vector<double>> value(gPatches.size()), inletValue(gPatches.size());
            std::vector<int> firstProc(gPatches.size(), -1);
            std::vector<io::PatchFieldData> first(gPatches.size());
            int nc = 1;
            for (int p = 0; p < nProcs; ++p) {
                const ProcFaR& R = P[static_cast<std::size_t>(p)];
                const std::string path = (root / ("processor" + std::to_string(p)) / t / "finite-area" / name).string();
                io::FieldData f = io::readField(path, &R.infos, &R.sizes, static_cast<long long>(R.faceAddr.size()));
                nc = f.nComponents;
                if (p == 0) {
                    o.name = f.name;
                    o.className = f.className;
                    o.nComponents = nc;
                    o.dimensions = f.dimensions;
                    internal.assign(nF * static_cast<std::size_t>(nc), 0.0);
                    for (std::size_t q = 0; q < gPatches.size(); ++q) {
                        value[q].assign(static_cast<std::size_t>(gPatches[q].size() * nc), 0.0);
                        inletValue[q] = value[q];
                    }
                }
                const std::vector<double> iv = f.internalValues(R.faceAddr.size());
                for (std::size_t i = 0; i < R.faceAddr.size(); ++i)
                    for (int k = 0; k < nc; ++k)
                        internal[static_cast<std::size_t>(R.faceAddr[i] * nc + k)] = iv[i * nc + k];
                label start = R.nInternal;
                for (std::size_t q = 0; q < R.patches.size(); ++q) {
                    const label n = R.patches[q].size();
                    const label gq = R.bAddr[q];
                    const io::PatchFieldData& pd = f.patches[q];
                    const std::string where = path + ": patch " + pd.name;
                    if (gq < 0) {
                        const label firstBoundary = gStart.empty() ? nEdges : gStart[0];
                        for (label i = 0; i < n; ++i)
                            if (R.edgeAddr[static_cast<std::size_t>(start + i)] >= firstBoundary)
                                io::refuse(tool, where + ": a processor edge on an original patch");
                        start += n;
                        continue;
                    }
                    const auto ugq = static_cast<std::size_t>(gq);
                    const std::string& ty = pd.type;
                    if (pd.dict.found("patchType")) io::refuse(tool, where + ": patchType");
                    const bool constraint = gPatches[ugq].type != "patch";
                    if (constraint ? ty != gPatches[ugq].type
                                   : !(ty == "fixedValue" || ty == "calculated" || ty == "zeroGradient" ||
                                       ty == "slip" || ty == "inletOutlet" || ty == "clampedPlate"))
                        io::refuse(tool, where + ": finite-area patch field type " + ty);
                    if (firstProc[ugq] < 0) {
                        firstProc[ugq] = p;
                        first[ugq] = pd;
                    } else if (ty != first[ugq].type) {
                        io::refuse(tool, where + ": patch field type differs between processors");
                    }
                    const bool hasV =
                        ty == "fixedValue" || ty == "calculated" || ty == "inletOutlet" || ty == "clampedPlate";
                    if (hasV && !pd.hasValue) io::refuse(tool, where + ": " + ty + " without a value");
                    const auto un = static_cast<std::size_t>(ty == "empty" ? 0 : n);
                    const std::vector<double> v = hasV ? f.patchValues(q, un) : std::vector<double>();
                    const std::vector<double> inl =
                        ty == "inletOutlet" ? io::readPatchEntry(pd.dict, "inletValue", nc, un) : std::vector<double>();
                    for (std::size_t i = 0; i < un; ++i) {
                        const label li = R.edgeAddr[static_cast<std::size_t>(start) + i] - gStart[ugq];
                        if (li < 0 || li >= gPatches[ugq].size())
                            throw std::runtime_error(where + ": edge outside its original patch");
                        for (int k = 0; k < nc; ++k) {
                            const auto at = static_cast<std::size_t>(li * nc + k);
                            if (!v.empty()) value[ugq][at] = v[i * static_cast<std::size_t>(nc) + k];
                            if (!inl.empty()) inletValue[ugq][at] = inl[i * static_cast<std::size_t>(nc) + k];
                        }
                    }
                    start += n;
                }
            }
            o.internalUniform = false;
            o.internal = internal;
            const char* lt = nc == 1 ? "scalar" : nc == 3 ? "vector" : nc == 6 ? "symmTensor" : "tensor";
            if (o.className.find("SphericalTensor") != std::string::npos) lt = "sphericalTensor";
            for (std::size_t q = 0; q < gPatches.size(); ++q) {
                io::PatchFieldData pd;
                pd.name = gPatches[q].name;
                pd.valueUniform = false;
                if (firstProc[q] < 0) {
                    if (gPatches[q].type != "empty")
                        io::refuse(tool, "finite-area patch " + gPatches[q].name + " on no processor");
                    pd.type = "empty";
                    pd.dict.setText("type", "empty");
                    o.patches.push_back(std::move(pd));
                    continue;
                }
                const io::PatchFieldData& src = first[q];
                pd.type = src.type;
                pd.dict.setText("type", src.type);
                if (src.type == "inletOutlet") {
                    const std::string phiDefault = io::esiVersion() >= 2606 ? "phis" : "phi";
                    std::string phi = phiDefault;
                    src.dict.readIfPresent("phi", phi);
                    if (phi != phiDefault) pd.dict.setText("phi", phi);
                    pd.dict.setText("inletValue", dictFieldText(inletValue[q], nc, lt, opts));
                }
                if (src.type == "fixedValue" || src.type == "calculated" || src.type == "inletOutlet" ||
                    src.type == "clampedPlate") {
                    pd.hasValue = true;
                    pd.value = value[q];
                }
                o.patches.push_back(std::move(pd));
            }
            io::writeField((out / name).string(), o, t + "/finite-area", opts);
        }
        std::cout << "\n";
    }
    // v2412 edge fields (faFieldReconstructor::reconstructField of edge
    // fields), after the area fields in the same class order: each
    // processor's internal edges and processor-patch edges put in place by
    // edgeProcAddressing (no direction flip: v2412's addressing carries
    // none), regular patches' values by their edges, empty patches empty.
    const label nInternalEdges = gStart.empty() ? nEdges : gStart[0];
    for (const std::string& acls : order) {
        const std::string cls = "edge" + acls.substr(4);
        std::vector<std::string> names;
        for (const auto& [n, c] : edgeFields)
            if (c == cls) names.push_back(n);
        if (names.empty()) continue;
        std::sort(names.begin(), names.end());
        std::cout << "    Reconstructing " << cls << "s\n\n";
        for (const std::string& name : names) {
            std::cout << "        " << name << "\n";
            io::FieldData o;
            std::vector<double> internal;
            std::vector<std::vector<double>> value(gPatches.size());
            std::vector<int> firstProc(gPatches.size(), -1);
            std::vector<io::PatchFieldData> first(gPatches.size());
            int nc = 1;
            for (int p = 0; p < nProcs; ++p) {
                const ProcFaR& R = P[static_cast<std::size_t>(p)];
                const std::string path = (root / ("processor" + std::to_string(p)) / t / "finite-area" / name).string();
                io::FieldData f = io::readField(path, &R.infos, &R.sizes, static_cast<long long>(R.nInternal));
                nc = f.nComponents;
                if (p == 0) {
                    o.name = f.name;
                    o.className = f.className;
                    o.nComponents = nc;
                    o.dimensions = f.dimensions;
                    internal.assign(static_cast<std::size_t>(nInternalEdges) * static_cast<std::size_t>(nc), 0.0);
                    for (std::size_t q = 0; q < gPatches.size(); ++q)
                        value[q].assign(static_cast<std::size_t>(gPatches[q].size() * nc), 0.0);
                }
                const auto put = [&](label ge, const double* v, const std::string& where) {
                    if (ge < 0 || ge >= nEdges) throw std::runtime_error(where + ": edge out of range");
                    if (ge < nInternalEdges) {
                        for (int k = 0; k < nc; ++k) internal[static_cast<std::size_t>(ge * nc + k)] = v[k];
                        return;
                    }
                    for (std::size_t q = 0; q < gPatches.size(); ++q) {
                        const label li = ge - gStart[q];
                        if (li < 0 || li >= gPatches[q].size()) continue;
                        if (firstProc[q] < 0)
                            io::refuse(tool, where + ": an edge of patch " + gPatches[q].name +
                                                 " reached only through a processor patch");
                        for (int k = 0; k < nc; ++k) value[q][static_cast<std::size_t>(li * nc + k)] = v[k];
                        return;
                    }
                };
                const std::vector<double> iv = f.internalValues(static_cast<std::size_t>(R.nInternal));
                for (label i = 0; i < R.nInternal; ++i)
                    put(R.edgeAddr[static_cast<std::size_t>(i)], &iv[static_cast<std::size_t>(i * nc)], path);
                // Regular patches first (their field types), then the
                // processor patches' edges.
                for (std::size_t q = 0; q < R.patches.size(); ++q) {
                    const label gq = R.bAddr[q];
                    if (gq < 0) continue;
                    const io::PatchFieldData& pd = f.patches[q];
                    const auto ugq = static_cast<std::size_t>(gq);
                    if (firstProc[ugq] < 0) {
                        firstProc[ugq] = p;
                        first[ugq] = pd;
                    } else if (pd.type != first[ugq].type) {
                        io::refuse(tool, path + ": patch " + pd.name + ": patch field type differs between processors");
                    }
                }
                label start = R.nInternal;
                for (std::size_t q = 0; q < R.patches.size(); ++q) {
                    const label n = R.patches[q].size();
                    const io::PatchFieldData& pd = f.patches[q];
                    const std::string where = path + ": patch " + pd.name;
                    const std::string& ty = pd.type;
                    const label gq = R.bAddr[q];
                    if (gq >= 0 && gPatches[static_cast<std::size_t>(gq)].type == "empty") {
                        start += n;
                        continue;
                    }
                    // A symmetry or wedge patch field (the patch's own
                    // constraint type) is written by its type alone.
                    if ((ty == "symmetry" || ty == "wedge") && gq >= 0 &&
                        gPatches[static_cast<std::size_t>(gq)].type == ty) {
                        start += n;
                        continue;
                    }
                    if (!(ty == "calculated" || ty == "fixedValue" || ty == "processor"))
                        io::refuse(tool, where + ": finite-area edge patch field type " + ty);
                    if (!pd.hasValue) io::refuse(tool, where + ": " + ty + " without a value");
                    const std::vector<double> v = f.patchValues(q, static_cast<std::size_t>(n));
                    for (label i = 0; i < n; ++i)
                        put(R.edgeAddr[static_cast<std::size_t>(start + i)], &v[static_cast<std::size_t>(i * nc)],
                            where);
                    start += n;
                }
            }
            o.internalUniform = false;
            o.internal = internal;
            for (std::size_t q = 0; q < gPatches.size(); ++q) {
                io::PatchFieldData pd;
                pd.name = gPatches[q].name;
                pd.valueUniform = false;
                if (firstProc[q] < 0 || gPatches[q].type == "empty") {
                    if (gPatches[q].type != "empty")
                        io::refuse(tool, "finite-area patch " + gPatches[q].name + " on no processor");
                    pd.type = "empty";
                    pd.dict.setText("type", "empty");
                    o.patches.push_back(std::move(pd));
                    continue;
                }
                pd.type = first[q].type;
                pd.dict.setText("type", pd.type);
                if (pd.type == "symmetry" || pd.type == "wedge") {
                    o.patches.push_back(std::move(pd));
                    continue;
                }
                pd.hasValue = true;
                pd.value = value[q];
                o.patches.push_back(std::move(pd));
            }
            io::writeField((out / name).string(), o, t + "/finite-area", opts);
        }
        std::cout << "\n";
    }
    return true;
}

// OpenFOAM 13 -copyZero: the start time directory, every region's fields
// in it too, copied undecomposed to each existing processor directory.
void copyStartTimeToProcessors(const std::string& caseDir) {
    const io::ControlDict control = io::readControlDict(caseDir);
    const std::string t = io::startTimeDir(caseDir, control).name;
    const fs::path root(caseDir), tdir = root / t;
    std::error_code ec;
    if (!fs::is_directory(tdir, ec)) return;
    for (int p = 0;; ++p) {
        const fs::path proc = root / ("processor" + std::to_string(p));
        if (!fs::is_directory(proc, ec)) break;
        std::cout << "Processor " << p << ": copying \"" << fs::absolute(tdir).lexically_normal().string()
                  << "\"\n to \"" << fs::absolute(proc).lexically_normal().string() << "\"\n";
        fs::remove_all(proc / t, ec);
        copyDir(tdir, proc / t);
    }
}

// OpenFOAM v1912 -allRegions: one pass per region of regionProperties, each
// with its own log.
int allRegions1912(const std::vector<std::string>& argv, const Args& a, bool decompose) {
    const std::vector<std::string> names =
        regionPropertiesNames(a.caseDir, decompose ? "decomposePar" : "reconstructPar");
    for (std::size_t r = 0; r < names.size(); ++r) {
        std::vector<std::string> args;
        for (const std::string& x : argv)
            if (x != "-allRegions") args.push_back(x);
        args.push_back("-vela-region");
        args.push_back(names[r]);
        const int rc = decompose ? runDecomposeParWith(args, nullptr) : runReconstructParWith(args, nullptr);
        if (rc != 0) return rc;
    }
    return 0;
}

int decomposeAllRegions(const std::vector<std::string>& argv, const Args& a) {
    if (!io::foundationDialect() && io::esiVersion() < 2412) {
        if (a.copyZero || a.cellProc) io::refuse("decomposePar", "-allRegions with -copyZero or -cellProc");
        return allRegions1912(argv, a, true);
    }
    if (!io::foundationDialect()) {
        if (a.copyZero || a.cellProc) io::refuse("decomposePar", "-allRegions with -copyZero or -cellProc");
        return decomposeAllRegions2412(argv);
    }
    if (!a.copyZero) return runRegionPasses(argv, a, true);
    // OpenFOAM 13 -allRegions -copyZero: every region's mesh (and with
    // -cellProc its <start time>/<region>/cellProc), then the whole start
    // time directory copied, undecomposed, to every processor.
    std::vector<std::string> args;
    for (const std::string& x : argv) args.push_back(x == "-copyZero" ? "-noFields" : x);
    if (const int rc = runRegionPasses(args, a, true); rc != 0) return rc;
    copyStartTimeToProcessors(a.caseDir);
    std::cout << "\nEnd\n\n";
    return 0;
}

// OpenFOAM v2412 reconstructPar -allRegions: one run over the regions of
// regionProperties; the processor Times once, each region's passes after.
int reconstructAllRegions2412(const std::vector<std::string>& argv) {
    std::string caseDir = ".";
    for (std::size_t i = 0; i + 1 < argv.size(); ++i)
        if (argv[i] == "-case") caseDir = argv[i + 1];
    if (!fs::exists(fs::path(caseDir) / "constant" / "regionProperties"))
        return runDefaultRegion2412(argv, false);
    const std::vector<std::string> names = regionPropertiesNames(caseDir, "reconstructPar");
    std::string header, body;
    for (std::size_t r = 0; r < names.size(); ++r) {
        std::vector<std::string> args;
        for (const std::string& x : argv)
            if (x != "-allRegions") args.push_back(x);
        args.push_back("-vela-region");
        args.push_back(names[r]);
        if (r == 0) args.push_back("-vela-root-uniform");
        std::ostringstream buf;
        std::streambuf* old = std::cout.rdbuf(buf.rdbuf());
        int rc = 0;
        try {
            rc = runReconstructParWith(args, nullptr);
        } catch (...) {
            std::cout.rdbuf(old);
            throw;
        }
        std::cout.rdbuf(old);
        const std::string out = buf.str();
        if (rc != 0) {
            std::cout << header << body << out;
            return rc;
        }
        const std::string head = "\n\nReconstructing fields";
        const std::string tail = "\nEnd\n\n";
        const std::size_t h = out.find(head);
        if (h == std::string::npos || out.size() < tail.size() ||
            out.compare(out.size() - tail.size(), tail.size(), tail) != 0)
            throw std::runtime_error("unexpected reconstructPar log of region " + names[r]);
        if (r == 0) {
            header = out.substr(0, h);
            const std::string using1 = "Using region: " + names[r] + "\n\n";
            const std::size_t u = header.find(using1);
            if (u == std::string::npos) throw std::runtime_error("unexpected reconstructPar log header");
            std::string all = "Using all regions: (";
            for (std::size_t k = 0; k < names.size(); ++k) all += (k ? " " : "") + names[k];
            header.replace(u, using1.size(), all + ")\n");
        }
        body += out.substr(h, out.size() - tail.size() - h);
    }
    std::cout << header << body << "\nEnd\n\n";
    return 0;
}

int reconstructAllRegions(const std::vector<std::string>& argv, const Args& a) {
    if (a.rm || a.noFields) io::refuse("reconstructPar", "-allRegions with -rm or -noFields");
    if (!io::foundationDialect() && io::esiVersion() < 2412) {
        if (a.newTimes) io::refuse("reconstructPar", "-allRegions with -newTimes for OpenFOAM v1912 cases");
        return allRegions1912(argv, a, false);
    }
    if (!io::foundationDialect() && !a.newTimes) return reconstructAllRegions2412(argv);
    if (!a.newTimes) return runRegionPasses(argv, a, false);
    // A time is new when the case had none before the run: OpenFOAM 13
    // reconstructs time by time, all regions at once, and v2412 takes the
    // case's times once, before its region loop, so a time the first
    // region writes is still new for the others.
    std::string list;
    std::error_code ec;
    for (const auto& e : fs::directory_iterator(fs::path(a.caseDir), ec))
        if (e.is_directory(ec)) list += (list.empty() ? "" : ",") + e.path().filename().string();
    std::vector<std::string> args = argv;
    args.push_back("-vela-existing-times");
    args.push_back(list.empty() ? "," : list);
    if (!io::foundationDialect()) return reconstructAllRegions2412(args);
    return runRegionPasses(args, a, false);
}

}  // namespace

// ------------------------------------------------------------- decomposePar

namespace {

// OpenFOAM v2412 `-fileHandler collated`: processors<N>/ holds one
// decomposedBlockData file per object: a binary header (data.format and
// data.class of the processor files), then per processor
// "\n// processor<p>\n<bytes>\n(<block>)\n", where a block is the
// uncollated processor file without banner, separator line and footer,
// the FoamFile header kept on processor 0 only. `collator`: the form of a
// decomposed run's writes (OFstreamCollator): the outer header without
// note and location, data.format and data.class written as dictionary
// entries.
void collateProcessors(const fs::path& root, int nProcs, bool collator = false) {
    const char* tool = "decomposePar";
    std::error_code ec;
    const fs::path out = root / ("processors" + std::to_string(nProcs));
    std::vector<std::string> rels;
    const fs::path p0 = root / "processor0";
    for (auto it = fs::recursive_directory_iterator(p0, ec); it != fs::recursive_directory_iterator(); ++it) {
        if (it->is_symlink(ec)) io::refuse(tool, "-fileHandler collated with linked files");
        if (it->is_regular_file(ec)) rels.push_back(fs::relative(it->path(), p0).generic_string());
    }
    std::sort(rels.begin(), rels.end());
    // Cloud files a processor without particles lacks: v2412 writes that
    // processor's block as the empty list of the file's class.
    auto cloudFile = [](const std::string& rel) { return rel.find("/lagrangian/") != std::string::npos; };
    std::vector<std::vector<std::string>> have(static_cast<std::size_t>(nProcs));
    have[0] = rels;
    for (int p = 1; p < nProcs; ++p) {
        std::vector<std::string>& other = have[static_cast<std::size_t>(p)];
        const fs::path pp = root / ("processor" + std::to_string(p));
        for (auto it = fs::recursive_directory_iterator(pp, ec); it != fs::recursive_directory_iterator(); ++it)
            if (it->is_regular_file(ec)) other.push_back(fs::relative(it->path(), pp).generic_string());
        std::sort(other.begin(), other.end());
    }
    {
        std::set<std::string> all;
        for (const auto& h : have) all.insert(h.begin(), h.end());
        for (const std::string& rel : all)
            for (const auto& h : have)
                if (!std::binary_search(h.begin(), h.end(), rel) && !cloudFile(rel))
                    io::refuse(tool, "-fileHandler collated with files that not every processor has (" + rel + ")");
        rels.assign(all.begin(), all.end());
    }
    // A processor's file, or the empty list in the written form of the
    // first processor that has it.
    auto procText = [&](int p, const std::string& rel) {
        const fs::path f = root / ("processor" + std::to_string(p)) / rel;
        if (fs::exists(f, ec)) {
            std::ifstream in(f, std::ios::binary);
            return std::string((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
        }
        for (int q = 0; q < nProcs; ++q) {
            const fs::path g = root / ("processor" + std::to_string(q)) / rel;
            if (!fs::exists(g, ec)) continue;
            const cloud::ListFile full = cloud::readList(g.string());
            const std::string head = io::readFileContents(g.string()).substr(0, 4096);
            io::WriteOptions o;
            o.binary = std::regex_search(head, std::regex(R"(format\s+binary\s*;)"));
            const fs::path tmp = root / (".velaEmptyList." + std::to_string(p));
            cloud::writeList(tmp.string(), cloud::emptyLike(full), fs::path(rel).parent_path().generic_string(), o);
            std::string t = io::readFileContents(tmp.string());
            fs::remove(tmp, ec);
            // v2412 writes an empty field list as "0()", an empty
            // Cloud<...> positions list as "0\n(\n)\n".
            const std::size_t sep = t.find("// * * *");
            const std::size_t body = sep == std::string::npos ? sep : t.find('\n', sep);
            const bool cloudClass = std::regex_search(head, std::regex(R"(class\s+Cloud<)"));
            if (body != std::string::npos)
                t = t.substr(0, body + 1) + (cloudClass ? "\n0\n(\n)\n" : "\n0()") + io::fileFooter();
            return t;
        }
        return std::string();
    };
    static const std::string footer = io::fileFooter();
    for (const std::string& rel : rels) {
        if (rel.size() > 3 && rel.compare(rel.size() - 3, 3, ".gz") == 0)
            io::refuse(tool, "-fileHandler collated with compressed files");
        {
            // Global objects (uniformDimensioned fields such as hexRef8's
            // level0Edge): one plain file, processor 0's.
            const std::string t0 = procText(0, rel);
            const std::size_t c = t0.find("\n    class ");
            const std::size_t ce = c == std::string::npos ? c : t0.find(';', c);
            // A time's uniform/ files (-copyUniform: the undecomposed
            // case's copies) are written plain as well.
            const std::size_t slash = rel.find('/');
            const bool uniformFile = slash != std::string::npos && rel.compare(slash, 9, "/uniform/") == 0;
            if (uniformFile || (c != std::string::npos && ce != std::string::npos &&
                                t0.substr(c, ce - c).find("uniformDimensioned") != std::string::npos)) {
                io::writeFileContents((out / rel).string(), t0, false);
                continue;
            }
        }
        std::string blocks, header;
        for (int p = 0; p < nProcs; ++p) {
            std::string text = procText(p, rel);
            const std::size_t h = text.find("FoamFile");
            const std::size_t sep = text.find("// * * *");
            const std::size_t body = sep == std::string::npos ? sep : text.find('\n', sep);
            if (h == std::string::npos || body == std::string::npos || text.size() < footer.size() ||
                text.compare(text.size() - footer.size(), footer.size(), footer) != 0)
                io::refuse(tool, "-fileHandler collated: " + rel + " is not a headed OpenFOAM file");
            std::string block = text.substr(body + 1, text.size() - footer.size() - body - 1);
            if (!block.empty() && block[0] == '\n') block.erase(0, 1);
            if (p == 0) {
                header = text.substr(h, sep - h);
                block = header + block;
            }
            blocks +=
                "\n// processor" + std::to_string(p) + "\n" + std::to_string(block.size()) + "\n(" + block + ")\n";
        }
        auto entry = [&](const char* key) {
            const std::string k = std::string("\n    ") + key + " ";
            const std::size_t at = header.find(k);
            if (at == std::string::npos) io::refuse(tool, "-fileHandler collated: " + rel + " has no " + key);
            std::size_t b = at + k.size();
            while (b < header.size() && header[b] == ' ') ++b;
            const std::size_t e = header.find(';', b);
            std::string v = header.substr(b, e - b);
            if (v.size() >= 2 && v.front() == '"') v = v.substr(1, v.size() - 2);
            return v;
        };
        // The processor 0 header, binary, class decomposedBlockData, with
        // data.format and data.class after the object (note, meta kept).
        std::string outer = header;
        auto replaceLine = [&](const char* key, const std::string& value) {
            const std::string k = std::string("\n    ") + key + " ";
            const std::size_t at = outer.find(k);
            const std::size_t e = outer.find('\n', at + 1);
            outer.replace(at + 1, e - at - 1,
                          std::string("    ") + key + std::string(12 - std::strlen(key), ' ') + value + ";");
        };
        const std::string format = entry("format"), cls = entry("class");
        replaceLine("format", "binary");
        replaceLine("class", "decomposedBlockData");
        if (collator)
            for (const char* key : {"note", "location"}) {
                const std::size_t at = outer.find(std::string("\n    ") + key + " ");
                if (at != std::string::npos) outer.erase(at + 1, outer.find('\n', at + 1) - at);
            }
        const std::size_t obj = outer.find("\n    object ");
        outer.insert(outer.find('\n', obj + 1) + 1,
                     collator ? "    data.format     " + format + ";\n    data.class      " + cls + ";\n"
                              : "    data.format " + format + ";\n    data.class  " + cls + ";\n");
        io::WriteOptions bin;
        bin.binary = true;
        const std::string banner = io::fileHeader("decomposedBlockData", "", "x", bin, "");
        std::string text = banner.substr(0, banner.find("FoamFile")) + outer + banner.substr(banner.rfind("// * * *"));
        io::writeFileContents((out / rel).string(), text + blocks, false);
    }
    for (int p = 0; p < nProcs; ++p) fs::remove_all(root / ("processor" + std::to_string(p)), ec);
}

}  // namespace

// (snappyHexMesh -parallel: its processor meshes written v2412-collated.)
void collateProcessors2412(const fs::path& root, int nProcs) { collateProcessors(root, nProcs); }
// (checkMesh -parallel and the other per-processor tools: their files as a
// decomposed run writes them.)
void collateProcessorsParallel(const fs::path& root, int nProcs) { collateProcessors(root, nProcs, true); }

int runDecomposePar(const std::vector<std::string>& argv) {
    // -fileHandler (taken off the arguments by vela's main): collated in a
    // v2412 case is v2412's own form (the uncollated decomposition, then
    // gathered here); other cases and handlers go through io::fileHandler.
    std::vector<std::string> args = argv;
    std::string caseDir = ".";
    for (std::size_t i = 0; i + 1 < argv.size(); ++i)
        if (argv[i] == "-case") caseDir = argv[i + 1];
    io::fileHandler::Settings& fh = io::fileHandler::settings();
    const bool collated2412 =
        fh.kind == io::fileHandler::Kind::collated && !io::foundationDialect() && io::esiVersion() >= 2412;
    if (!collated2412) return runDecomposeParWith(args, nullptr);
    try {
        if (!fh.ioRanks.empty() || !fh.roots.empty())
            io::refuse("decomposePar", "-fileHandler collated with -ioRanks or -roots in a v2412 case");
        for (const std::string& s : args)
            if (s == "-region" || s == "-allRegions" || s == "-dry-run")
                io::refuse("decomposePar", "-fileHandler collated with " + s);
        const fs::path root(caseDir);
        std::error_code ec;
        const bool force = std::find(args.begin(), args.end(), "-force") != args.end();
        std::vector<fs::path> old;
        for (const auto& e : fs::directory_iterator(root, ec)) {
            const std::string n = e.path().filename().string();
            if (n.rfind("processor", 0) != 0) continue;
            if (!force) io::refuse("decomposePar", "-fileHandler collated over existing " + n);
            old.push_back(e.path());
        }
        // -force: every processor directory goes, collated or not.
        if (!old.empty()) std::cout << "Removing " << old.size() << " existing processor directories\n";
        for (const fs::path& d : old) fs::remove_all(d, ec);
        args.erase(std::remove(args.begin(), args.end(), std::string("-force")), args.end());
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela decomposePar):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    // (The decomposition itself is uncollated.)
    fh.kind = io::fileHandler::Kind::uncollated;
    struct Restore {
        io::fileHandler::Settings& f;
        ~Restore() { f.kind = io::fileHandler::Kind::collated; }
    } restore{fh};
    const int rc = runDecomposeParWith(args, nullptr);
    if (rc != 0) return rc;
    try {
        const fs::path root(caseDir);
        std::error_code ec;
        int n = 0;
        while (fs::is_directory(root / ("processor" + std::to_string(n)), ec)) ++n;
        if (n == 0) io::refuse("decomposePar", "-fileHandler collated: no processor directories written");
        collateProcessors(root, n);
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela decomposePar):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

// OpenFOAM v2412 decomposePar -dry-run (domainDecompositionDryRun): the
// cells are split and the split reported (decompositionInformation
// summary); with -cellDist the split is written to cellDist.vtu. Nothing
// else is written.
int decomposeDryRun2412(const Args& a, const io::Dictionary& dict, int nDomains) {
    if (!a.region.empty()) io::refuse("decomposePar", "-dry-run with -region");
    std::cout << "\ndry-run: ignoring -copy*, -fields, -force, time selection\n";
    std::cout << "dry-run: decomposing mesh region0\n\nCreate mesh..." << std::flush;
    io::MeshExtras extras;
    const PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(a.caseDir, a.region), &extras);
    std::cout << "\nCalculating distribution of cells. nCells = " << mesh.nCells << "\n";
    const std::clock_t cpu0 = std::clock();
    const MeshGeometry geo = computeGeometry(mesh);
    std::cout << "Decomposition method " << dict.get<std::string>("method") << " [" << nDomains
              << "] (region region0)\n";
    std::string method;
    const std::vector<label> cellProc = decomposeCells(dict, a.caseDir, mesh, geo, nDomains, method, false, &extras);
    std::cout << "\nFinished decomposition into " << nDomains << " domains in "
              << double(std::clock() - cpu0) / CLOCKS_PER_SEC << " s\n\n";
    if (a.cellDist) {
        fs::path casePath = fs::absolute(a.caseDir).lexically_normal();
        if (casePath.filename().empty()) casePath = casePath.parent_path();
        writeCellDistVtu((fs::path(a.caseDir) / "cellDist.vtu").string(), casePath.filename().string(), mesh, cellProc);
        std::cout << "Wrote decomposition to \"cellDist.vtu\" for visualization.\n\n";
    }
    // decompositionInformation: per processor its cells, and per other
    // processor the cell-cell connections (internal and cyclic, each
    // neighbouring cell once) into it.
    std::vector<std::vector<label>> nbr(static_cast<std::size_t>(mesh.nCells));
    for (label f = 0; f < mesh.nInternalFaces(); ++f) {
        nbr[static_cast<std::size_t>(mesh.owner[f])].push_back(mesh.neighbour[f]);
        nbr[static_cast<std::size_t>(mesh.neighbour[f])].push_back(mesh.owner[f]);
    }
    for (const Patch& pp : mesh.patches) {
        if (pp.type != "cyclic" && pp.type != "cyclicSlip") continue;
        for (const Patch& q : mesh.patches)
            if (q.name == pp.coupling.neighbourPatch && q.size == pp.size)
                for (label i = 0; i < pp.size; ++i)
                    nbr[static_cast<std::size_t>(mesh.owner[pp.start + i])].push_back(mesh.owner[q.start + i]);
    }
    const std::size_t nD = static_cast<std::size_t>(nDomains);
    std::vector<std::vector<label>> distrib(nD, std::vector<label>(nD, 0));
    for (label c = 0; c < mesh.nCells; ++c) {
        std::vector<label>& l = nbr[static_cast<std::size_t>(c)];
        std::sort(l.begin(), l.end());
        l.erase(std::unique(l.begin(), l.end()), l.end());
        const std::size_t p = static_cast<std::size_t>(cellProc[static_cast<std::size_t>(c)]);
        ++distrib[p][p];
        for (label n : l) {
            if (n == c) continue;
            const std::size_t q = static_cast<std::size_t>(cellProc[static_cast<std::size_t>(n)]);
            if (q != p) ++distrib[p][q];
        }
    }
    std::vector<label> cells(nD, 0), neigh(nD, 0), faces(nD, 0);
    for (std::size_t p = 0; p < nD; ++p) {
        cells[p] = distrib[p][p];
        for (std::size_t q = 0; q < nD; ++q)
            if (q != p && distrib[p][q]) {
                ++neigh[p];
                faces[p] += distrib[p][q];
            }
    }
    auto stats = [&](const char* name, std::vector<label> v) {
        std::sort(v.begin(), v.end());
        const label mn = v.front(), mx = v.back(), med = v[nD / 2];
        std::cout << name << " min:" << mn << " max:" << mx << " median:" << med;
        if (med) std::cout << " (" << formatNumber(double(100 * mx) / double(med)) << "%)";
        std::cout << "\n";
    };
    stats("Cells", cells);
    stats("Neigh", neigh);
    stats("Faces", faces);
    std::cout << "\nEnd\n\n";
    return 0;
}

namespace {
ParHooks::MeshesWritten gPlainMeshesWritten;
}

void setPlainDecomposeMeshesWritten(ParHooks::MeshesWritten f) { gPlainMeshesWritten = std::move(f); }

// ESI's fixedFluxPressure mapping constructor (decomposePar maps every
// patch field) evaluates the value from the gradient on the processor mesh:
// patchInternalField() + gradient*(nf & delta()), with the processor mesh's
// geometry (its cell centres sum the faces in its own order).
void evaluateFixedFluxPressure(io::FieldData& f, const std::vector<double>& internal, const PolyMesh& mesh,
                               const std::vector<ProcMesh>& procs, const io::WriteOptions& wo,
                               std::vector<std::unique_ptr<MeshGeometry>>& geometry) {
    if (f.nComponents != 1 || procs.empty()) return;
    for (std::size_t p = 0; p < f.patches.size() && p < mesh.patches.size(); ++p) {
        io::PatchFieldData& pd = f.patches[p];
        const Patch& mp = mesh.patches[p];
        if ((pd.type != "fixedFluxPressure" && pd.type != "fixedFluxExtrapolatedPressure") || mp.size == 0 ||
            !pd.dict.findEntry("gradient", false, false))
            continue;
        const std::vector<double> g = io::readPatchEntry(pd.dict, "gradient", 1, static_cast<std::size_t>(mp.size));
        std::vector<double> v(static_cast<std::size_t>(mp.size));
        geometry.resize(procs.size());
        for (std::size_t q = 0; q < procs.size(); ++q) {
            const ProcMesh& pm = procs[q];
            for (std::size_t pp = 0; pp < pm.patchAddr.size(); ++pp) {
                if (pm.patchAddr[pp] != static_cast<label>(p)) continue;
                if (!geometry[q]) geometry[q] = std::make_unique<MeshGeometry>(computeGeometry(pm.mesh));
                const MeshGeometry& geo = *geometry[q];
                const Patch& qp = pm.mesh.patches[pp];
                for (label k = 0; k < qp.size; ++k) {
                    const label face = qp.start + k;
                    const label i = pm.faces[static_cast<std::size_t>(face)].orig - mp.start;
                    const label own = pm.mesh.owner[static_cast<std::size_t>(face)];
                    const Vec3& sf = geo.faceAreas[static_cast<std::size_t>(face)];
                    const scalar magSf = mag(sf);
                    const Vec3 nf(sf.x / magSf, sf.y / magSf, sf.z / magSf);
                    const Vec3 d = geo.faceCentres[static_cast<std::size_t>(face)] -
                                   geo.cellCentres[static_cast<std::size_t>(own)];
                    // fvPatch::delta() of a non-coupled patch: nf*(nf & (Cf - C)).
                    const scalar dn = nf.x * d.x + nf.y * d.y + nf.z * d.z;
                    const Vec3 delta(nf.x * dn, nf.y * dn, nf.z * dn);
                    v[static_cast<std::size_t>(i)] =
                        internal[static_cast<std::size_t>(pm.cellAddr[static_cast<std::size_t>(own)])] +
                        g[static_cast<std::size_t>(i)] * (nf.x * delta.x + nf.y * delta.y + nf.z * delta.z);
                }
            }
        }
        pd.hasValue = true;
        pd.valueUniform = false;
        pd.value = v;
        setFieldEntry(pd.dict, "value", v, 1, "scalar", wo);
    }
}

// The processor meshes and their addressing as written in processor<p>/
// (decomposePar -fields, makeFaMesh -parallel).
std::vector<ProcMesh> loadProcMeshes(const fs::path& root, const fs::path& rdir, const PolyMesh& mesh, int nProcs,
                                     const char* tool) {
    std::vector<ProcMesh> procs;
    for (int p = 0; p < nProcs; ++p) {
        const std::string d = (root / ("processor" + std::to_string(p)) / "constant" / rdir / "polyMesh").string();
        if (!io::fileExists(d + "/cellProcAddressing"))
            throw std::runtime_error("Processor meshes exist but have no addressing.");
        ProcMesh pm;
        pm.mesh = io::readPolyMesh(d, &pm.extras);
        pm.cellAddr = io::readSetLabels(d + "/cellProcAddressing");
        pm.pointAddr = io::readSetLabels(d + "/pointProcAddressing");
        const std::vector<label> fpa = io::readSetLabels(d + "/faceProcAddressing");
        if (pm.cellAddr.size() != static_cast<std::size_t>(pm.mesh.nCells) || fpa.size() != pm.mesh.owner.size() ||
            pm.pointAddr.size() != pm.mesh.points.size())
            throw std::runtime_error(d + ": addressing sizes differ from the processor mesh");
        for (const label v : fpa) {
            ProcFace f;
            f.flip = v < 0;
            f.orig = (v < 0 ? -v : v) - 1;
            if (f.orig < 0 || f.orig >= static_cast<label>(mesh.owner.size()))
                throw std::runtime_error(d + "/faceProcAddressing: face out of range");
            pm.faces.push_back(f);
        }
        for (std::size_t q = 0; q < pm.mesh.patches.size(); ++q) {
            const Patch& pp = pm.mesh.patches[q];
            label orig = -1, refer = -1;
            if (pp.type == "processor" || pp.type == "processorCyclic") {
                for (label i = pp.start; i < pp.start + pp.size; ++i) {
                    ProcFace& f = pm.faces[static_cast<std::size_t>(i)];
                    if (f.orig >= mesh.nInternalFaces()) {
                        if (pp.type == "processor")
                            throw std::runtime_error(d + ": processor face from a boundary face");
                        f.otherCell = -1;
                    } else {
                        f.otherCell = f.flip ? mesh.owner[f.orig] : mesh.neighbour[f.orig];
                    }
                }
                if (pp.type == "processorCyclic") {
                    const std::string rn = pm.extras.patches[q].dict.get<std::string>("referPatch");
                    for (std::size_t k = 0; k < mesh.patches.size(); ++k)
                        if (mesh.patches[k].name == rn) refer = static_cast<label>(k);
                    if (refer < 0) throw std::runtime_error(d + ": unknown referPatch " + rn);
                    io::refuse(tool, "-fields with processorCyclic patches");
                }
            } else {
                for (std::size_t k = 0; k < mesh.patches.size(); ++k)
                    if (mesh.patches[k].name == pp.name) orig = static_cast<label>(k);
                if (orig < 0) throw std::runtime_error(d + ": patch " + pp.name + " not in the complete mesh");
            }
            pm.patchAddr.push_back(orig);
            pm.referPatch.push_back(refer);
        }
        procs.push_back(std::move(pm));
    }
    return procs;
}

int runDecomposeParWith(const std::vector<std::string>& argv, const ParHooks* hooks) {
    // OpenFOAM 13 non-conformal couples keep their patches as written
    // (no cyclicAMI stand-in), moving or decomposed.
    struct CoupleScope {
        // A time-varying cyclicACMI scale only changes face areas while
        // the solver runs; the decomposition does not depend on it.
        CoupleScope() {
            allowMovingNonConformalStitch(true);
            allowDecomposedNonConformalStitch(true);
            allowAcmiScale(true);
        }
        ~CoupleScope() {
            allowMovingNonConformalStitch(false);
            allowDecomposedNonConformalStitch(false);
            allowAcmiScale(false);
        }
    } coupleScope;
    Args a;
    const char* tool = hooks ? hooks->tool : "decomposePar";
    try {
        if (!parseArgs(argv, a, "decomposePar", true)) return 0;
        if (a.allRegions && !hooks) return decomposeAllRegions(argv, a);
        if (a.fieldsOnly && a.copyZero && !hooks && a.region.empty() && io::foundationDialect()) {
            // OpenFOAM 13 -fields -copyZero: no field is decomposed; the
            // start time is copied to the processors' existing meshes.
            std::error_code ec;
            if (!fs::is_directory(fs::path(a.caseDir) / "processor0", ec))
                throw std::runtime_error("Specified -fields, but the case is not decomposed");
            std::cout << "Create time\n\n";
            copyStartTimeToProcessors(a.caseDir);
            std::cout << "\nEnd\n\n";
            return 0;
        }
        const fs::path root(a.caseDir);
        // A region's files: constant/<region>/polyMesh, <time>/<region>.
        const fs::path rdir = a.region.empty() ? fs::path() : fs::path(a.region);
        const std::string rsuf = a.region.empty() ? std::string() : "/" + a.region;
        const io::ControlDict control = io::readControlDict(a.caseDir);
        // OpenFOAM 13: the user time's unit ([CAD]) for the fields' units entries.
        if (io::foundationDialect()) (void)solvers::foundationUserTimeScale(control);
        // (OpenFOAM v2412: a region's dictionary is system/<region>/decomposeParDict.)
        const std::string dictPath =
            !a.dict.empty() ? a.dict
            : (!a.region.empty() && !io::foundationDialect() && !hooks)  // (v1912 too: IOobject::selectIO)
                ? (root / "system" / rdir / "decomposeParDict").string()
                : (root / "system/decomposeParDict").string();
        io::Dictionary dict = io::readDictionary(dictPath);
        const int nProcs = dict.get<int>("numberOfSubdomains");
        if (nProcs < 1) throw std::runtime_error(dictPath + ": numberOfSubdomains must be at least 1");
        // OpenFOAM v2412 decompositionMethod::optionalRegionDict: a region's
        // entry under `regions` sets the method, its coefficients (looked up
        // there first) and the number of domains the method splits into
        // (1 to numberOfSubdomains; the mesh still gets every processor).
        int methodDomains = nProcs;
        if (!a.region.empty() && !io::foundationDialect() && !hooks && io::esiVersion() >= 2412)
            if (const io::Dictionary* rs = dict.findDict("regions"))
                if (const io::Dictionary* rp = rs->findDict(a.region)) {
                    const io::Dictionary r(*rp);
                    std::string m = dict.getOrDefault<std::string>("method", "");
                    r.readIfPresent("method", m);
                    if (!m.empty()) dict.setText("method", m);
                    const io::Dictionary* c = r.findDict(m + "Coeffs");
                    if (!c) c = r.findDict("coeffs");
                    if (c) dict.set(m + "Coeffs", io::Dictionary(*c));
                    int nr = 0;
                    if (r.readIfPresent("numberOfSubdomains", nr)) {
                        if (nr < 1 || nr > nProcs)
                            io::refuse("decomposePar", "regions/" + a.region + "/numberOfSubdomains outside 1.." +
                                                           std::to_string(nProcs));
                        methodDomains = nr;
                    }
                    if (r.found("constraints") || r.found("preserveFaceZones") || r.found("preservePatches"))
                        io::refuse("decomposePar", "constraints in regions/" + a.region);
                }
        for (const char* k :
             {"constraints", "preservePatches", "preserveFaceZones", "preserveBaffles", "singleProcessorFaceSets"}) {
            if (!dict.found(k)) continue;
            // (v2412: read and applied by decomposeCells.)
            if (!io::foundationDialect() && !hooks && io::esiVersion() >= 2412) continue;
            // OpenFOAM 13 refinementHistory constraints without a refinement
            // history in the mesh constrain nothing.
            if (std::string(k) == "constraints" && io::foundationDialect() && !hooks && dict.findDict(k)) {
                bool none = true;
                for (const io::Entry* e : dict.findDict(k)->entries())
                    none =
                        none && e->isDict() && e->dict().getOrDefault<std::string>("type", "") == "refinementHistory";
                if (none && !io::fileExists(io::polyMeshDir(a.caseDir, a.region) + "/refinementHistory")) continue;
            }
            io::refuse(tool, std::string(k) + " in decomposeParDict");
        }
        std::error_code ec;
        // OpenFOAM 13's decomposePar (log, options, time loop).
        const bool of13 = io::foundationDialect() && !hooks;
        // OpenFOAM v2412's decomposePar (log, options).
        const bool esi24 = !io::foundationDialect() && !hooks && io::esiVersion() >= 2412;
        setWrittenFormMeshName(a.region.empty() ? "region0" : a.region);
        // (v2412 decomposes a pointMesh/boundary's extra point patches and
        // their point field entries; not ported.)
        const fs::path pointBoundaryFile = root / "constant" / rdir / "polyMesh/pointMesh/boundary";
        const bool hasPointBoundary = esi24 && io::fileExists(pointBoundaryFile.string());
        // Coded patch field libraries the case's Time has loaded.
        std::map<int, std::set<std::string>> codedSeen;
        if (of13) {
            if (a.noFields) {
                std::cout << "Skipping decomposing fields\n\n";
                if (a.copyZero || a.fieldsOnly)
                    throw std::runtime_error(
                        "Cannot combine geometry-only decomposition (-noFields) with field "
                        "decomposition (-fields or -copyZero)");
            }
            std::cout << "Create time\n\n";
            of13UserTimeLog(a.caseDir, nProcs);
            int nProcs0 = 0;
            // (-allRegions checks the processor directories once.)
            if (a.regionPass) nProcs0 = -1;
            while (fs::is_directory(root / ("processor" + std::to_string(nProcs0)), ec)) ++nProcs0;
            if (nProcs0 < 0) {
            } else if (a.force) {
                if (a.regionOption) throw std::runtime_error("Cannot force the decomposition of a single region");
                std::cout << "Removing " << nProcs0 << " existing processor directories\n\n";
                for (const auto& e : fs::directory_iterator(root, ec)) {
                    const std::string n = e.path().filename().string();
                    if (n.rfind("processor", 0) == 0 && e.is_directory() && n.size() > 9 &&
                        std::all_of(n.begin() + 9, n.end(), [](char ch) { return ch >= '0' && ch <= '9'; }))
                        fs::remove_all(e.path(), ec);
                }
            } else if (nProcs0 && nProcs0 != nProcs) {
                throw std::runtime_error("Case is already decomposed with " + std::to_string(nProcs0) +
                                         " domains, use the -force option or manually\nremove processor "
                                         "directories before decomposing.");
            } else if (nProcs0 && !a.fieldsOnly && !(a.regionOption && a.region.rfind("meshes/", 0) == 0)) {
                // (-mesh <name> adds that mesh's processor meshes beside the
                // case's: what OpenFOAM 13's engine Allruns do.)
                io::refuse(tool,
                           "decomposing over existing processor directories (OpenFOAM 13 keeps their "
                           "other files)");
            }
            if (a.fieldsOnly) {
                // The region's existing processor count against
                // numberOfSubdomains.
                int n = 0;
                while (fs::is_directory(root / ("processor" + std::to_string(n)) / "constant" / rdir, ec)) ++n;
                if (n != nProcs)
                    throw std::runtime_error("Specified -fields, but the case was decomposed with " +
                                             std::to_string(n) + " domains\ninstead of " + std::to_string(nProcs) +
                                             " domains as specified in decomposeParDict");
            }
            if (!a.region.empty() && a.copyZero) io::refuse(tool, "-copyZero with -region");
            if (fs::is_directory(fs::path(io::polyMeshDir(a.caseDir, a.region)).parent_path() / "lagrangian", ec))
                io::refuse(tool, "lagrangian clouds in an OpenFOAM 13 case are not supported yet");
        } else if (esi24) {
            // OpenFOAM v2412 decomposePar: one pass per region.
            std::cout << "Create time\n\n";
            printOptimisationSwitches(control, tool);
            if (a.dryRun) return decomposeDryRun2412(a, dict, methodDomains);
            if (!a.region.empty()) std::cout << "Using region: " << a.region << "\n\n";
            std::cout << "\n\nDecomposing mesh" << (a.region.empty() ? "" : " " + a.region) << "\n\n";
            // fileHandler().nProcs: the processor<N> directories (with the
            // region's directory for a region).
            int nOld = 0;
            while (fs::is_directory(
                root / ("processor" + std::to_string(nOld)) / (a.region.empty() ? "" : "constant") / rdir, ec))
                ++nOld;
            if (a.fieldsOnly) {
                // decomposePar.C: -fields reuses the decomposition.
                if (nOld != nProcs)
                    throw std::runtime_error("Specified -fields, but the case was decomposed with " +
                                             std::to_string(nOld) + " domains\ninstead of " + std::to_string(nProcs) +
                                             " domains as specified in decomposeParDict");
            } else if (nOld && a.region.empty()) {
                // (A region (-region) decomposes over existing processor
                // directories.)
                if (!a.force)
                    throw std::runtime_error("Case is already decomposed with " + std::to_string(nOld) +
                                             " domains, use the -force option or manually\nremove processor "
                                             "directories before decomposing. e.g.,\n    rm -rf " +
                                             fs::absolute(root).lexically_normal().string() + "/processor*");
                std::cout << "Removing " << nOld << " existing processor directories\n";
                for (const auto& e : fs::directory_iterator(root, ec)) {
                    const std::string n = e.path().filename().string();
                    if (n.rfind("processor", 0) == 0 && e.is_directory() && n.size() > 9 &&
                        std::all_of(n.begin() + 9, n.end(), [](char ch) { return ch >= '0' && ch <= '9'; }))
                        fs::remove_all(e.path(), ec);
                }
            }
        } else if (!a.region.empty()) {
            // OpenFOAM v1912 -region: fileHandler().nProcs(path, regionDir)
            // counts the processor directories holding the region, and a
            // region decomposes beside the others.
            if (fs::is_directory(root / "processor0" / "constant" / rdir, ec) && !a.force)
                throw std::runtime_error("Case is already decomposed with processor directories for region " +
                                         a.region + "; use -force to remove them first");
        } else if (fs::exists(root / "processor0", ec) || io::fileHandler::hasCollated(a.caseDir)) {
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

        // v2412 decomposes hexRef8 refinement data with the mesh (hexRef8Data):
        // cellLevel and pointLevel through the addressing, level0Edge as it is.
        // refinementHistory through refinementHistory::clone.
        std::vector<label> cellLevel, pointLevel;
        bool hasCellLevel = false, hasPointLevel = false, hasLevel0 = false, hasHistory = false;
        RefinementHistory history;
        std::string level0Dims;
        double level0Value = 0;
        // (OpenFOAM 13/14: cellLevel and pointLevel likewise; level0Edge
        // is read but its processor copies are not written.)
        if (esi24 || of13) {
            const fs::path pmd(io::polyMeshDir(a.caseDir, a.region));
            auto present = [&](const char* f) {
                return fs::exists(pmd / f, ec) || fs::exists(pmd / (std::string(f) + ".gz"), ec);
            };
            if ((hasCellLevel = present("cellLevel"))) cellLevel = io::readSetLabels((pmd / "cellLevel").string());
            if ((hasPointLevel = present("pointLevel"))) pointLevel = io::readSetLabels((pmd / "pointLevel").string());
            if ((hasLevel0 = present("level0Edge"))) {
                const io::Dictionary l0 = io::readDictionary((pmd / "level0Edge").string());
                level0Dims = io::renderTokens(l0.lookupStream("dimensions"), io::WriteOptions{});
                level0Value = l0.get<double>("value");
            }
            if ((hasHistory = present("refinementHistory")))
                history = readRefinementHistoryFile((pmd / "refinementHistory").string());
            // (OpenFOAM 14's level0Edge is a localUniformDimensionedScalarField
            // that hexRef8Data maps to each processor; OpenFOAM 13's is not
            // written there.)
            if (of13 && io::foundationVersion() < 14) hasLevel0 = false;
        }
        // OpenFOAM 13 -fields: the existing decomposition is read back
        // (domainDecomposition::readDecompose); nothing is printed or written
        // for the meshes.
        const bool load = (of13 || esi24) && a.fieldsOnly;
        if (load && a.copyZero) io::refuse(tool, "-fields with -copyZero");
        if (!load && !esi24)
            // (OpenFOAM 14 prints one more blank line before the decomposer)
            std::cout << (of13 ? (io::foundationVersion() >= 14 ? "Calculating distribution of cells\n\n\n"
                                                                : "Calculating distribution of cells\n\n")
                               : "Create mesh\n\nCalculating distribution of cells\n");
        if (esi24) std::cout << "Create mesh\n";
        const std::clock_t cpu0 = std::clock();
        io::MeshExtras extras;
        // OpenFOAM 13 non-conformal couples are decomposed as written (their
        // patches and poly faces), not as the solvers' cyclicAMI pairs.
        struct AmiGuard {
            bool old = io::nonConformalAsAMIEnabled();
            ~AmiGuard() { io::setNonConformalAsAMI(old); }
        } amiGuard;
        if (of13) io::setNonConformalAsAMI(false);
        // The mesh at the start time (fvMesh's pointsInstance): points from
        // the latest time up to it with polyMesh/points, faces from constant.
        // (v2412: the cells are split on those points; the processors get
        // the constant points in constant and these at their time.)
        std::string pointsInstance;
        // v2412: a complete mesh at that time (PDRMesh writes its baffled
        // mesh to 0/polyMesh): the processors' meshes go to their time too.
        std::string facesInstance;
        std::vector<Vec3> constantPoints;
        if (!load && !hooks) {
            const StartTime st = startTimeOf(control, a.caseDir);
            double best = -1e300;
            for (const auto& e : fs::directory_iterator(root, ec)) {
                if (!e.is_directory()) continue;
                const std::string n = e.path().filename().string();
                char* end = nullptr;
                const double v = std::strtod(n.c_str(), &end);
                if (n.empty() || *end || v > st.value || v <= best) continue;
                if (!fs::exists(root / n / rdir / "polyMesh" / "points", ec)) continue;
                best = v;
                pointsInstance = n;
            }
            if (!pointsInstance.empty()) {
                if (!esi24)
                    io::refuse(tool, "a mesh with points at time " + pointsInstance +
                                         " (moved points are decomposed only for OpenFOAM v2412 cases)");
                if (fs::exists(root / pointsInstance / rdir / "polyMesh" / "faces", ec)) {
                    facesInstance = pointsInstance;
                    pointsInstance.clear();
                }
            }
        }
        setDecomposeMeshInstance2412(facesInstance.empty() ? std::string("constant") : facesInstance);
        const PolyMesh mesh = [&] {
            PolyMesh m = io::readPolyMesh(facesInstance.empty() ? io::polyMeshDir(a.caseDir, a.region)
                                                                : (root / facesInstance / rdir / "polyMesh").string(),
                                          &extras);
            if (!pointsInstance.empty()) {
                std::vector<Vec3> moved =
                    io::readPoints((root / pointsInstance / rdir / "polyMesh" / "points").string());
                if (moved.size() != m.points.size())
                    throw std::runtime_error(pointsInstance + "/polyMesh/points: wrong number of points");
                constantPoints = std::move(m.points);
                m.points = std::move(moved);
            }
            return m;
        }();
        // v2412 decomposes a pointMesh/boundary's extra (meshPoint) point
        // patches (domainDecomposition::writeDecomposition).
        const std::vector<ExtraPointPatch> extraPointPatches =
            hasPointBoundary ? readExtraPointPatches(pointBoundaryFile, mesh.patches, tool)
                             : std::vector<ExtraPointPatch>{};
        // (DebugSwitches pointBoundaryMesh: v2412 reports each point mesh.)
        bool pointBoundaryDebug2412 = false;
        std::set<int> procPointMeshRead;  // processors whose point mesh was read
        if (const io::Dictionary* ds = control.dict.findDict("DebugSwitches"); esi24 && ds)
            pointBoundaryDebug2412 = ds->found("pointBoundaryMesh") && ds->get<label>("pointBoundaryMesh") != 0;
        if (pointBoundaryDebug2412 && !hasPointBoundary)
            io::refuse(tool, "DebugSwitches pointBoundaryMesh without a pointMesh/boundary file");
        if (esi24) {
            acmiCreationLog2412(mesh);
            if (pointBoundaryDebug2412) {
                std::vector<std::pair<std::string, std::string>> list;
                for (const io::PatchInfo& pi : extras.patches) list.push_back({pi.name, pi.type});
                for (const ExtraPointPatch& x : extraPointPatches) list.push_back({x.name, "meshPoint"});
                printReadPointMesh2412(list);
            }
            if (!load) std::cout << "\nCalculating distribution of cells\n";
        }
        bool nonConformal = false;
        for (const io::PatchInfo& pi : extras.patches)
            if (pi.type.rfind("nonConformal", 0) == 0 || pi.nonConformalAsAMI) {
                if (!of13 || load)
                    io::refuse(tool, std::string(load ? "-fields with " : "") +
                                         "OpenFOAM 13 non-conformal couples (patch " + pi.name + ")");
                nonConformal = true;
            }
        std::vector<std::vector<label>> ncPolyFaces;
        // A mesh never stitched (the engine Allruns' constant/meshes/<n>)
        // has no fvMesh/polyFaces and no faces in its couples: OpenFOAM 13
        // decomposes it so, its processor meshes without polyFaces either.
        bool unstitched = false;
        if (nonConformal) {
            const fs::path pf0 = fs::path(io::polyMeshDir(a.caseDir, a.region)).parent_path() / "fvMesh/polyFaces";
            if (!io::fileExists(pf0.string())) {
                unstitched = true;
                for (std::size_t q = 0; q < mesh.patches.size() && q < extras.patches.size(); ++q)
                    if (extras.patches[q].type.rfind("nonConformal", 0) == 0 && mesh.patches[q].size != 0)
                        unstitched = false;
            }
        }
        if (nonConformal && unstitched) {
            ncPolyFaces.resize(mesh.patches.size());
        } else if (nonConformal) {
            const fs::path pf = fs::path(io::polyMeshDir(a.caseDir, a.region)).parent_path() / "fvMesh/polyFaces";
            // (No file: a mesh as createNonConformalCouples leaves it without
            // fvMesh/polyFaces, its couples not stitched yet; OpenFOAM 13
            // stitches them when the mesh is read.)
            std::map<std::string, std::vector<label>> byName;
            if (io::fileExists(pf.string())) {
                byName = readNonConformalPolyFaces(pf.string());
            } else {
                for (const Patch& p : mesh.patches)
                    if (p.type.rfind("nonConformal", 0) == 0 && p.size != 0)
                        throw std::runtime_error(pf.string() + ": missing (the non-conformal couples' poly faces)");
                const std::vector<std::vector<label>> st = stitchedNonConformalPolyFaces(mesh);
                for (std::size_t q = 0; q < st.size(); ++q)
                    if (!st[q].empty()) byName[mesh.patches[q].name] = st[q];
            }
            ncPolyFaces.resize(mesh.patches.size());
            for (std::size_t q = 0; q < mesh.patches.size(); ++q)
                if (auto it = byName.find(mesh.patches[q].name); it != byName.end()) ncPolyFaces[q] = it->second;
        }
        io::WriteOptions opts = asciiOpts(control);
        // redistributePar raises the precision before writing.
        // OpenFOAM 13 raises the default precision to at least 10 when it
        // writes the processor meshes, before the fields (not with -fields).
        // (OpenFOAM 14: IOstream::highPrecision(), 11.)
        if (of13 && !load && opts.precision > 0)
            opts.precision = std::max(opts.precision, io::foundationVersion() >= 14 ? 11 : 10);
        opts.pointsFullPrecision14 = false;
        // (v2412: IOstream::minPrecision(10) before each processor mesh is
        // written, so its boundary entries too.)
        if (esi24) opts.boundaryPrecision = std::max(opts.precision > 0 ? opts.precision : 6, 10);
        if (hooks && hooks->minPrecision > 0 && opts.precision > 0)
            opts.precision = std::max(opts.precision, hooks->minPrecision);
        std::vector<ProcMesh> procs;
        std::vector<std::unique_ptr<MeshGeometry>> procGeometry;  // fixedFluxPressure values
        bool groupsWarned = false;
        if (load) {
            const fs::path cellProcFile = fs::path(io::polyMeshDir(a.caseDir, a.region)) / "cellProc";
            if ((of13 && !io::fileExists(cellProcFile.string())) ||
                !io::fileExists((root / "processor0/constant" / rdir / "polyMesh/faces").string()))
                io::refuse(tool, "-fields without an existing decomposition (processor meshes)");
            // The processor meshes and their addressing as written (they may
            // have changed since the split, as after a parallel
            // extrudeToRegionMesh).
            procs = loadProcMeshes(root, rdir, mesh, nProcs, tool);
        }
        // OpenFOAM 13 couples between regions (nonConformalMappedWall) are
        // stitched with the neighbour regions' meshes as stored in the case.
        auto isMappedWall = [&extras](std::size_t q) {
            return q < extras.patches.size() && extras.patches[q].type == "nonConformalMappedWall";
        };
        bool mappedWalls = false;
        for (std::size_t q = 0; q < extras.patches.size(); ++q) mappedWalls = mappedWalls || isMappedWall(q);
        if (mappedWalls)
            setNonConformalRegionMeshReader([&a](const std::string& region) {
                return std::make_shared<const PolyMesh>(io::readPolyMesh(io::polyMeshDir(a.caseDir, region)));
            });
        if (!load) {
            const MeshGeometry geo = computeGeometry(mesh);
            std::string method;
            if (hooks) {
                // Methods whose split VelaCFD reproduces exactly.
                const std::string m = dict.get<std::string>(dict.found("decomposer") ? "decomposer" : "method");
                // (v2412 scotch: the exact single-threaded split, which
                // v2412's redistributePar -decompose makes too.)
                const bool exactScotch = !io::foundationDialect() && io::esiVersion() >= 2412 && m == "scotch";
                if (m != "simple" && m != "hierarchical" && m != "manual" && !exactScotch)
                    io::refuse(tool, "method " + m);
            }
            // (v2412: the method line, then its constraints' selection lines.)
            if (esi24)
                std::cout << "Decomposition method " << dict.get<std::string>("method") << " [" << methodDomains
                          << "] (region " << (a.region.empty() ? "region0" : a.region) << ")\n";
            // multiLevel: each level's method is selected (logged) when the
            // decomposer is built.
            std::vector<MultiLevelLevel> levels;
            if (dict.get<std::string>(dict.found("decomposer") ? "decomposer" : "method") == "multiLevel") {
                if (!esi24 && !of13) io::refuse(tool, "method multiLevel in a v1912 case");
                levels = multiLevelLevels(dict);
                if (esi24) {
                    for (const auto& lv : levels)
                        std::cout << "Decomposition method " << lv.method << " [" << lv.nDomains << "]\n";
                    std::cout << "\nDecompose multiLevel [" << methodDomains << "] in " << levels.size()
                              << " levels:\n";
                    for (std::size_t i = 0; i < levels.size(); ++i)
                        std::cout << "    level " << i << " : " << levels[i].method << " [" << levels[i].nDomains
                                  << "]\n";
                }
            }
            const std::vector<label> cellProc =
                decomposeCells(dict, a.caseDir, mesh, geo, methodDomains, method, hooks != nullptr, &extras, a.region);
            if (of13) {
                std::cout << "Selecting decomposer " << method << "\n";
                if (!levels.empty()) {
                    for (const auto& lv : levels)
                        std::cout << (io::foundationVersion() >= 14 ? "    " : "") << "Selecting decomposer " << lv.method
                                  << "\n";  // (OpenFOAM 14 indents the levels)
                    std::cout << "decompositionMethod multiLevel :\n";
                    for (std::size_t i = 0; i < levels.size(); ++i)
                        std::cout << "    level " << i << " decomposing with " << levels[i].method << " into "
                                  << levels[i].nDomains << " subdomains.\n";
                }
                if (const io::Dictionary* cd = dict.findDict("constraints")) {
                    // (refinementHistory constraints only, none read: see above)
                    for (const io::Entry* e : cd->entries()) {
                        (void)e;
                        std::cout << "Selecting decompositionConstraint refinementHistory\n"
                                     "refinementHistory : setting constraints to preserve refinement history\n";
                    }
                    for (const char* stage : {"add", "apply"})
                        for (const io::Entry* e : cd->entries()) {
                            (void)e;
                            std::cout << "refinementHistory " << stage << " : reading refinementHistory from time \""
                                      << (facesInstance.empty() ? std::string("constant") : facesInstance)
                                      << "\"\nrefinementHistory " << stage << " : adding refinementHistory \n";
                        }
                }
            } else if (!esi24) {
                std::cout << "Selecting decompositionMethod " << method << " [" << nProcs << "]\n\n";
            }
            if (method == "scotch" && !(!io::foundationDialect() && io::esiVersion() >= 2412)) {
                std::cout << "Note: approximated [method scotch]: the split is balanced and valid but not the cells "
                             "OpenFOAM's scotch would choose\n\n";
            }
            if (esi24)
                std::cout << "\nFinished decomposition in " << double(std::clock() - cpu0) / CLOCKS_PER_SEC
                          << " s\n\nCalculating original mesh data\n\nDistributing cells to processors\n\n"
                             "Distributing faces to processors\n\nDistributing points to processors\n\n"
                             "Constructing processor meshes\n";
            if (esi24) {
                if (hasCellLevel) std::cout << "Reading hexRef8 data : cellLevel\n";
                if (hasPointLevel) std::cout << "Reading hexRef8 data : pointLevel\n";
                if (hasLevel0) std::cout << "Reading hexRef8 data : level0Edge\n";
                if (hasHistory) std::cout << "Reading hexRef8 data : refinementHistory\n";
            } else if (of13)
                std::cout << "\nFinished decomposition in " << double(std::clock() - cpu0) / CLOCKS_PER_SEC
                          << " s\n\nCalculating original mesh data\n\nDistributing cells to processors\n\n"
                             "Distributing faces to processors\n\nDistributing points to processors\n\n"
                             "Constructing processor meshes\n\n";
            else
                std::cout
                    << "Finished decomposition\n\nDistributing cells to processors\n\nConstructing processor meshes\n";
            // A stale hexRef8 file (fewer entries than the mesh, as
            // mergeMeshes leaves it): v2412 picks the processor entries past
            // its end, whatever memory follows the list. Vela writes no
            // processor copy of it.
            if (esi24) {
                auto stale = [&](bool& has, const std::vector<label>& lv, std::size_t n, const char* name) {
                    if (!has || lv.size() >= n) return;
                    has = false;
                    io::notices().approximated(
                        (root / ("constant" + rsuf) / "polyMesh" / name).string(), name,
                        std::string("fewer entries than the mesh (a stale hexRef8 file): OpenFOAM v2412 decomposes "
                                    "it past its end; Vela writes no processor ") +
                            name);
                };
                stale(hasCellLevel, cellLevel, static_cast<std::size_t>(mesh.nCells), "cellLevel");
                stale(hasPointLevel, pointLevel, mesh.points.size(), "pointLevel");
            }
            // multiDomainDecomposition: each mapped wall's faces go in blocks
            // by the processor of the neighbour region's cell behind them,
            // that region decomposed with the same dictionary.
            std::vector<std::vector<label>> mappedNbrProc(mesh.patches.size());
            if (mappedWalls) {
                std::map<std::string, std::pair<PolyMesh, std::vector<label>>> nbrDecomp;
                for (std::size_t q = 0; q < mesh.patches.size(); ++q) {
                    if (q >= extras.patches.size() || extras.patches[q].type != "nonConformalMappedWall") continue;
                    const io::Dictionary& pd = extras.patches[q].dict;
                    const std::string nr = pd.get<std::string>("neighbourRegion");
                    const std::string np = pd.get<std::string>("neighbourPatch");
                    auto it = nbrDecomp.find(nr);
                    if (it == nbrDecomp.end()) {
                        io::MeshExtras nx;
                        PolyMesh nm = io::readPolyMesh(io::polyMeshDir(a.caseDir, nr), &nx);
                        const MeshGeometry ng = computeGeometry(nm);
                        std::string nmethod;
                        // (The neighbour's split prints nothing of its own here.)
                        std::ostringstream quiet;
                        std::streambuf* old = std::cout.rdbuf(quiet.rdbuf());
                        std::vector<label> ncp;
                        try {
                            ncp =
                                decomposeCells(dict, a.caseDir, nm, ng, methodDomains, nmethod, hooks != nullptr, &nx);
                        } catch (...) {
                            std::cout.rdbuf(old);
                            throw;
                        }
                        std::cout.rdbuf(old);
                        it = nbrDecomp.emplace(nr, std::make_pair(std::move(nm), std::move(ncp))).first;
                    }
                    const PolyMesh& nm = it->second.first;
                    const fs::path npf = fs::path(io::polyMeshDir(a.caseDir, nr)).parent_path() / "fvMesh/polyFaces";
                    if (!io::fileExists(npf.string()))
                        throw std::runtime_error(npf.string() + ": missing (the non-conformal couples' poly faces)");
                    const auto nbyName = readNonConformalPolyFaces(npf.string());
                    const auto nit = nbyName.find(np);
                    if (nit == nbyName.end() || nit->second.size() != ncPolyFaces[q].size())
                        throw std::runtime_error("patch " + mesh.patches[q].name + ": region " + nr + " patch " + np +
                                                 " has other poly faces");
                    for (const label f : nit->second) {
                        if (f < 0 || f >= static_cast<label>(nm.owner.size()))
                            throw std::runtime_error(npf.string() + ": face out of range");
                        mappedNbrProc[q].push_back(it->second.second[static_cast<std::size_t>(nm.owner[f])]);
                    }
                }
            }
            procs = splitMesh(mesh, extras, cellProc, nProcs, nonConformal ? &ncPolyFaces : nullptr,
                              mappedWalls ? &mappedNbrProc : nullptr);
            procGeometry.clear();
            std::string cellDistLog;
            if (a.cellDist) {
                const io::WriteOptions o = asciiOpts(control);
                // (v2412 with no time directories: the controlDict start time.)
                const std::string t = esi24 && io::listTimes(a.caseDir).empty()
                                          ? startTimeOf(control, a.caseDir).name
                                          : io::startTimeDir(a.caseDir, control).name;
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
                    // (v2412's overset patch writes its value: the cells'
                    // values, as evaluated without oversetInterpolation.)
                    if (esi24 && pp.type == "overset") {
                        pd.hasValue = true;
                        pd.valueUniform = false;
                        for (label k = 0; k < pp.size; ++k)
                            pd.value.push_back(static_cast<double>(cellProc[static_cast<std::size_t>(
                                mesh.owner[static_cast<std::size_t>(pp.start + k)])]));
                    }
                    f.patches.push_back(std::move(pd));
                }
                std::error_code e2;
                fs::create_directories(root / t, e2);
                io::writeField((root / t / "cellDist").string(), f, t, o);
                writeLabelList(root / "constant/cellDecomposition", "labelList", "cellDecomposition", "constant",
                               cellProc, o);
                // (v2412 prints its messages after the summary. Writing
                // cellDist evaluates an overset patch, which warns that the
                // mesh's (unread) schemes have no oversetInterpolation.)
                bool overset = false;
                for (const Patch& pp : mesh.patches) overset = overset || pp.type == "overset";
                if (esi24 && overset) {
                    if (!a.region.empty()) io::refuse(tool, "-cellDist on overset regions");
                    cellDistLog =
                        "--> FOAM Warning : \n    From void Foam::oversetFvPatchField<Type>::initEvaluate("
                        "Foam::UPstream::commsTypes) [with Type = double]\n    in file "
                        "oversetPolyPatch/oversetFvPatchField.C at line 618\n    Reading \"system/fvSchemes\"\n"
                        "    Missing required dictionary entry 'oversetInterpolation'. Skipping overset "
                        "interpolation for field cellDist\n";
                }
                if (esi24)
                    cellDistLog += "\nWrote decomposition to \"" + t +
                                   "/cellDist\" (volScalarField) for visualization.\n\nWrote decomposition to "
                                   "\"constant/cellDecomposition\" for use in manual decomposition.\n";
                else
                    std::cout << "\nWrote decomposition as volScalarField to cellDist for visualization.\nWrote "
                                 "decomposition to \""
                              << (root / "constant/cellDecomposition").string()
                              << "\" for use in manual decomposition.\n";
            }

            const std::string meshInst = facesInstance.empty() ? std::string("constant") : facesInstance;
            const std::string loc = meshInst + rsuf + "/polyMesh";
            std::size_t totalProcFaces = 0, maxCells = 0, totalProcPatches = 0, maxProcPatches = 0, maxProcFaces = 0;
            for (int p = 0; p < nProcs; ++p) {
                const ProcMesh& pm = procs[p];
                const fs::path dir = root / ("processor" + std::to_string(p));
                const fs::path pmDir = dir / meshInst / rdir / "polyMesh";
                if (pointsInstance.empty()) {
                    io::writePolyMesh(pm.mesh, pmDir.string(), opts, &pm.extras, loc);
                } else {
                    // The faces instance's points in constant, the moved
                    // points at their time.
                    PolyMesh cm = pm.mesh;
                    for (std::size_t i = 0; i < cm.points.size(); ++i)
                        cm.points[i] = constantPoints[static_cast<std::size_t>(pm.pointAddr[i])];
                    io::writePolyMesh(cm, pmDir.string(), opts, &pm.extras, loc);
                    const fs::path mdir = dir / pointsInstance / rdir / "polyMesh";
                    fs::create_directories(mdir, ec);
                    io::writePoints(pm.mesh.points, mdir.string(), pointsInstance + rsuf + "/polyMesh", opts);
                }
                writeLabelList(pmDir / "cellProcAddressing", "labelList", "cellProcAddressing", loc, pm.cellAddr, opts);
                if (hasCellLevel || hasPointLevel) {
                    auto pick = [&](const std::vector<label>& all, const std::vector<label>& addr, const char* what) {
                        std::vector<label> v;
                        v.reserve(addr.size());
                        for (label i : addr) {
                            if (i < 0 || static_cast<std::size_t>(i) >= all.size())
                                // (OpenFOAM indexes past the end of the list: whatever
                                // memory follows it.)
                                io::refuse(tool, std::string(what) +
                                                     " with fewer entries than the mesh (a stale hexRef8 file)");
                            v.push_back(all[static_cast<std::size_t>(i)]);
                        }
                        return v;
                    };
                    if (hasCellLevel)
                        writeLabelList(pmDir / "cellLevel", "labelList", "cellLevel", loc,
                                       pick(cellLevel, pm.cellAddr, "cellLevel"), opts);
                    if (hasPointLevel)
                        writeLabelList(pmDir / "pointLevel", "labelList", "pointLevel", loc,
                                       pick(pointLevel, pm.pointAddr, "pointLevel"), opts);
                }
                if (hasLevel0) {
                    std::string l0 = io::fileHeader(io::level0EdgeClass(), loc, "level0Edge", opts);
                    l0 += "dimensions      " + level0Dims + ";\nvalue           ";
                    // (OpenFOAM 14: at the case's writePrecision.)
                    io::appendScalar(l0, level0Value,
                                     of13 ? (opts.precision > 0 ? opts.precision : 6) : opts.boundaryPrecision);
                    l0 += ";\n\n";
                    l0 += io::fileFooter();
                    io::writeFileContents((pmDir / "level0Edge").string(), l0, false);
                }
                if (hasHistory) {
                    std::string rh = io::fileHeader("refinementHistory", loc, "refinementHistory", opts);
                    rh += refinementHistoryText(cloneRefinementHistory(history, pm.cellAddr), opts.binary);
                    rh += io::fileFooter();
                    io::writeFileContents((pmDir / "refinementHistory").string(), rh, false);
                }
                writeLabelList(pmDir / "pointProcAddressing", "labelList", "pointProcAddressing", loc, pm.pointAddr,
                               opts);
                std::vector<label> fpa;
                for (const auto& f : pm.faces) fpa.push_back(f.flip ? -(f.orig + 1) : f.orig + 1);
                writeLabelList(pmDir / "faceProcAddressing", "labelList", "faceProcAddressing", loc, fpa, opts);
                if (nonConformal && !unstitched) {
                    // fvMesh/polyFaces of the processor mesh.
                    std::vector<PolyFacesPatch> pf;
                    for (std::size_t q = 0; q < pm.mesh.patches.size(); ++q)
                        pf.push_back({pm.mesh.patches[q].name, pm.extras.patches[q].type, &pm.ncPolyFaces[q],
                                      q < pm.ncProcOffsets.size() ? &pm.ncProcOffsets[q] : nullptr});
                    const fs::path fvDir = dir / "constant" / rdir / "fvMesh";
                    fs::create_directories(fvDir, ec);
                    io::writeFileContents((fvDir / "polyFaces").string(),
                                          polyFacesText(pf, "constant" + rsuf + "/fvMesh", opts), opts.compress);
                }
                // (OpenFOAM 13 writes no boundaryProcAddressing.)
                if (!io::foundationDialect())
                    writeLabelList(pmDir / "boundaryProcAddressing", "labelList", "boundaryProcAddressing", loc,
                                   pm.patchAddr, opts);
                // (Only when the point mesh has meshPoint patches of its own:
                // otherwise a processor's point boundary is its poly
                // boundary's and v2412/v2606 write none.)
                if (hasPointBoundary && !extraPointPatches.empty())
                    writePointBoundary2412(pmDir / "pointMesh", loc + "/pointMesh", pm, extraPointPatches,
                                           std::max(control.writePrecision, 10), opts, tool);
                // v2412 constructs each processor's Time (printing the
                // switches again) before its statistics.
                if (esi24) printOptimisationSwitches(control, tool);
                if (pointBoundaryDebug2412) printProcPointMesh2412(pm, extraPointPatches);
                if (esi24 && pm.mesh.nCells == 0)
                    std::cout << "\nProcessor " << p << ": Number of cells = 0\n";
                else
                    std::cout << (of13 ? "" : "\n") << "Processor " << p << "\n    Number of cells = " << pm.mesh.nCells
                              << "\n";
                if (esi24 && pm.mesh.nCells) std::cout << "    Number of points = " << pm.mesh.nPoints() << "\n";
                std::size_t nProcFaces = 0, nProcPatches = 0;
                for (std::size_t q = 0; q < pm.mesh.patches.size(); ++q) {
                    if (pm.patchAddr[q] >= 0) continue;
                    const Patch& pp = pm.mesh.patches[q];
                    std::cout << "    Number of faces shared with processor "
                              << pm.extras.patches[q].dict.get<std::string>("neighbProcNo") << " = " << pp.size << "\n";
                    nProcFaces += static_cast<std::size_t>(pp.size);
                    ++nProcPatches;
                }
                if (!esi24 || (pm.mesh.nCells && pm.mesh.nBoundaryFaces()))
                    std::cout << "    Number of processor patches = " << nProcPatches
                              << "\n    Number of processor faces = " << nProcFaces
                              << "\n    Number of boundary faces = " << pm.mesh.nBoundaryFaces() - nProcFaces << "\n"
                              << (of13 ? "\n" : "");
                totalProcFaces += nProcFaces;
                totalProcPatches += nProcPatches;
                maxProcPatches = std::max(maxProcPatches, nProcPatches);
                maxProcFaces = std::max(maxProcFaces, nProcFaces);
                maxCells = std::max(maxCells, pm.cellAddr.size());
            }
            if (of13) {
                // domainDecomposition::decompose: maxima against the averages
                // (Info at writePrecision).
                std::ostringstream os;
                os.precision(control.writePrecision);
                const double avgCells = double(mesh.nCells) / nProcs;
                const double avgPatches = totalProcPatches ? double(totalProcPatches) / nProcs : 1.0;
                const double avgFaces = totalProcFaces ? double(totalProcFaces) / nProcs : 1.0;
                os << "Number of processor faces = " << totalProcFaces / 2 << "\nMax number of cells = " << maxCells
                   << " (" << 100.0 * (double(maxCells) - avgCells) / avgCells << "% above average " << avgCells
                   << ")\nMax number of processor patches = " << maxProcPatches << " ("
                   << 100.0 * (double(maxProcPatches) - avgPatches) / avgPatches << "% above average " << avgPatches
                   << ")\nMax number of faces between processors = " << maxProcFaces << " ("
                   << 100.0 * (double(maxProcFaces) - avgFaces) / avgFaces << "% above average " << avgFaces << ")\n";
                std::cout << os.str();
                // (Writing cellProc makes the first patch-group lookup.)
                if (a.cellProc && !groupsWarned) {
                    groupsWarned = true;
                    patchGroupWarnings(extras.patches);
                }
                std::cout << "\n";
                if (a.cellProc) {
                    // writeDecomposition: cellProc as volScalarField::Internal.
                    // (v2412 with no time directories: the controlDict start time.)
                    const std::string t = esi24 && io::listTimes(a.caseDir).empty()
                                              ? startTimeOf(control, a.caseDir).name
                                              : io::startTimeDir(a.caseDir, control).name;
                    io::FieldData f;
                    f.name = "cellProc";
                    f.className = "volScalarField::Internal";
                    f.nComponents = 1;
                    f.internalUniform = false;
                    for (label c : cellProc) f.internal.push_back(static_cast<double>(c));
                    fs::create_directories(root / t / rdir, ec);
                    io::writeField((root / t / rdir / "cellProc").string(), f, t + rsuf, asciiOpts(control));
                    std::cout << "Wrote decomposition as volScalarField::Internal to cellProc for use in "
                                 "postprocessing\n\n";
                }
            } else if (esi24) {
                // domainDecomposition::writeDecomposition: maxima against the
                // averages, only when they differ (Info at writePrecision).
                std::ostringstream os;
                os.precision(control.writePrecision);
                os << "\nNumber of processor faces = " << totalProcFaces / 2 << "\nMax number of cells = " << maxCells;
                if (maxCells != static_cast<std::size_t>(mesh.nCells)) {
                    const double avg = double(mesh.nCells) / nProcs;
                    os << " (" << 100.0 * (double(maxCells) - avg) / avg << "% above average " << avg << ")";
                }
                os << "\nMax number of processor patches = " << maxProcPatches;
                if (totalProcPatches) {
                    const double avg = double(totalProcPatches) / nProcs;
                    os << " (" << 100.0 * (double(maxProcPatches) - avg) / avg << "% above average " << avg << ")";
                }
                os << "\nMax number of faces between processors = " << maxProcFaces;
                if (totalProcFaces) {
                    const double avg = double(totalProcFaces) / nProcs;
                    os << " (" << 100.0 * (double(maxProcFaces) - avg) / avg << "% above average " << avg << ")";
                }
                os << "\n\n" << cellDistLog;
                std::cout << os.str();
            } else {
                std::cout << "\nNumber of processor faces = " << totalProcFaces / 2
                          << "\nMax number of cells = " << maxCells << "\n";
            }
            if (of13) {
                // domainDecomposition::writeProcs: the decomposition as a labelList
                // in the complete mesh's directory.
                writeLabelList(fs::path(io::polyMeshDir(a.caseDir, a.region)) / "cellProc", "labelList", "cellProc",
                               loc, cellProc, opts);
            }
            if (hooks && hooks->meshesWritten) hooks->meshesWritten(mesh, extras, cellProc, procs);
            if (!hooks && gPlainMeshesWritten) gPlainMeshesWritten(mesh, extras, cellProc, procs);

            // Sets.
            const fs::path setsDir = (facesInstance.empty() ? fs::path(io::polyMeshDir(a.caseDir, a.region))
                                                            : root / facesInstance / rdir / "polyMesh") /
                                     "sets";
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
                        const fs::path d = root / ("processor" + std::to_string(p)) /
                                           (facesInstance.empty() ? std::string("constant") : facesInstance) / rdir /
                                           "polyMesh/sets";
                        fs::create_directories(d, ec);
                        if (esi24) {
                            // v2412: the processor set is a HashSet sized for
                            // the set's share, filled in local order, written
                            // in table order and always in ASCII.
                            out = hashSetOrder(out, static_cast<label>(labels.size()) / nProcs);
                            std::string text = io::fileHeader(cls, loc + "/sets", name, opts);
                            writeKeysAscii(text, out);
                            text += io::fileFooter();
                            io::writeFileContents((d / name).string(), text, opts.compress);
                            continue;
                        }
                        if (of13) {
                            // OpenFOAM 13/14 (domainDecomposition::decomposeSet):
                            // a set sized for the set's share, filled in local
                            // order, written as a HashSet (one key and a space
                            // per line) in table order, always in ASCII.
                            std::size_t cap = 0;
                            const label want = static_cast<label>(labels.size()) / nProcs;
                            if (want > 0) {
                                cap = 1;
                                while (cap < static_cast<std::size_t>(want)) cap <<= 1;
                            }
                            std::vector<std::vector<label>> table(cap);
                            std::size_t size = 0;
                            auto rehash = [&](std::size_t nc) {
                                std::vector<std::vector<label>> nt(nc);
                                for (const auto& ch : table)
                                    for (label k : ch) {
                                        auto& b = nt[static_cast<std::size_t>(k) & (nc - 1)];
                                        b.insert(b.begin(), k);
                                    }
                                table.swap(nt);
                                cap = nc;
                            };
                            for (label k : out) {
                                if (cap == 0) rehash(2);
                                auto& b = table[static_cast<std::size_t>(k) & (cap - 1)];
                                b.insert(b.begin(), k);
                                if (static_cast<double>(++size) / static_cast<double>(cap) > 0.8) rehash(2 * cap);
                            }
                            io::WriteOptions so = opts;
                            so.binary = false;
                            std::string text = io::fileHeader(cls, loc + "/sets", name, so);
                            text += "\n" + std::to_string(out.size()) + "\n(\n";
                            for (const auto& ch : table)
                                for (label k : ch) text += std::to_string(k) + " \n";
                            text += ")";
                            text += io::fileFooter();
                            io::writeFileContents((d / name).string(), text, opts.compress);
                            continue;
                        }
                        writeLabelList(d / name, cls.c_str(), name, loc + "/sets", out, opts);
                    }
                }
            }
        }

        // Fields.
        const std::vector<std::string> libNames = controlDictLibNames(root, a.caseDir);
        std::vector<std::string> times = selectTimes(a.caseDir, control, a.latest, a.noZero, a.time);
        // OpenFOAM 13 (timeSelector::selectIfPresent): with no time option,
        // the start time whether or not its directory exists.
        // (v2412 timeSelector::selectIfPresent too.)
        if ((of13 || esi24) && !a.latest && !a.noZero && !a.constant && a.time.empty())
            times = {startTimeOf(control, a.caseDir).name};
        if (!a.noFiniteArea && !hooks &&
            (fs::exists(root / "constant" / rdir / "finite-area" / "faMesh" / "faBoundary", ec) ||
             fs::exists(root / "constant" / rdir / "faMesh" / "faBoundary", ec)) &&
            (!esi24 || !a.region.empty()))
            io::refuse(tool,
                       "a finite-area mesh (decomposed only for OpenFOAM v2412 cases, single region; "
                       "v2412's -no-finite-area skips it)");
        for (const std::string& t : times) {
            std::cout << (of13    ? "Time = " + t + (t == "constant" ? "" : of13TimeUnit(a.caseDir)) + "\n\n"
                          : esi24 ? "Time = " + t + "\n"
                                  : "\nTime = " + t + "\n\n");
            const fs::path tdir = a.region.empty() ? root / t : root / t / rdir;
            // A moving mesh's points at a later selected time: each processor
            // gets its own points there (v2412 decomposePar -time writes
            // processorN/<time>/polyMesh/points from the mesh at that time).
            if (t != "constant" && t != pointsInstance && t != facesInstance &&
                fs::exists(tdir / "polyMesh" / "points", ec) && !fs::exists(tdir / "polyMesh" / "faces", ec)) {
                const std::vector<Vec3> moved = io::readPoints((tdir / "polyMesh" / "points").string());
                if (moved.size() != mesh.points.size())
                    throw std::runtime_error(t + "/polyMesh/points: wrong number of points");
                for (int p = 0; p < nProcs; ++p) {
                    const ProcMesh& pm = procs[p];
                    std::vector<Vec3> pp(pm.pointAddr.size());
                    for (std::size_t i = 0; i < pp.size(); ++i) pp[i] = moved[static_cast<std::size_t>(pm.pointAddr[i])];
                    const fs::path mdir = root / ("processor" + std::to_string(p)) / t / rdir / "polyMesh";
                    fs::create_directories(mdir, ec);
                    io::writePoints(pp, mdir.string(), t + rsuf + "/polyMesh", opts);
                }
            }
            if (fs::is_directory(tdir / "lagrangian", ec)) {
                // Clouds: the directories holding coordinates or positions.
                std::vector<std::string> clouds;
                for (const auto& e : fs::directory_iterator(tdir / "lagrangian", ec))
                    if (e.is_directory() &&
                        (fs::exists(e.path() / "coordinates", ec) || fs::exists(e.path() / "positions", ec)))
                        clouds.push_back(e.path().filename().string());
                // (v2412 takes them in readdir order; v1912 clouds are
                // decomposed after the fields below.)
                if (esi24) {
                    for (const std::string& c : clouds)
                        std::cout << "Identified lagrangian data set: \"" << c << "\"\n";
                    for (const std::string& c : clouds)
                        decomposeCloud2412(tdir / "lagrangian" / c, c, mesh, procs, root,
                                           a.region.empty() ? fs::path(t) : fs::path(t) / rdir, opts, tool);
                }
            }
            setFunction1Time(t == "constant" ? 0.0 : std::stod(t));
            const auto fields = fieldsIn(tdir, true);
            // The fields in the order the decomposer takes them: v1912 as
            // listed; OpenFOAM 13 class by class (fvFieldDecomposer, then
            // pointFieldDecomposer) in IOobjectList::lookupClass order.
            std::vector<std::pair<std::string, std::string>> ordered(fields.begin(), fields.end());
            if (of13) {
                if (a.copyZero) {
                    for (int p = 0; p < nProcs; ++p) {
                        // (The processor's time path is printed without the time.)
                        const fs::path to = fs::absolute(root / ("processor" + std::to_string(p)) / t);
                        std::cout << "Processor " << p << ": copying \""
                                  << fs::absolute(tdir).lexically_normal().string() << "\"\n to \""
                                  << to.lexically_normal().parent_path().string() << "\"\n";
                        copyDir(tdir, to);
                    }
                    std::cout << "\n";
                    continue;
                }
                if (a.noFields) continue;
                if (fs::is_directory(tdir / "lagrangian", ec)) {
                    // (OpenFOAM 13 logs the clouds after the point fields, each
                    // field class's names in hash order: left out here.)
                    std::vector<std::string> clouds;
                    for (const auto& e : fs::directory_iterator(tdir / "lagrangian", ec))
                        if (e.is_directory() && fs::exists(e.path() / "positions", ec))
                            clouds.push_back(e.path().filename().string());
                    std::sort(clouds.begin(), clouds.end());
                    for (const std::string& c : clouds) {
                        std::cout << "Decomposing lagrangian fields for cloud " << c << "\n\n";
                        decomposeCloud2412(tdir / "lagrangian" / c, c, mesh, procs, root,
                                           a.region.empty() ? fs::path(t) : fs::path(t) / rdir, opts, tool, true);
                    }
                }
                // (OpenFOAM 13 clouds are decomposed after the point
                // fields, below.)
                if (io::foundationVersion() >= 14 && fs::is_directory(tdir / "Lagrangian", ec))
                    decomposeLagrangian14(tdir / "Lagrangian", procs, root,
                                          a.region.empty() ? fs::path(t) : fs::path(t) / rdir, opts, tool);
                std::map<std::string, std::string> plain;
                for (const auto& [name, cls] : fields)
                    if (!(name.size() > 5 && name.compare(name.size() - 5, 5, ".orig") == 0)) plain[name] = cls;
                // (OpenFOAM 13 lists a lone <name>.orig as <name>, reads
                // the .orig file and writes the processors' <name>.)
                for (const auto& [name, cls] : fields)
                    if (name.size() > 5 && name.compare(name.size() - 5, 5, ".orig") == 0 &&
                        !plain.count(name.substr(0, name.size() - 5)))
                        plain[name.substr(0, name.size() - 5)] = cls;
                const std::vector<std::string> objects = foamHeadedFiles(tdir);
                // (DimensionedFields too: fieldsIn lists geometric fields only.)
                for (const std::string& o : objects)
                    if (!plain.count(o) && fs::exists(tdir / o, ec)) {
                        const std::string c = fieldClass((tdir / o).string());
                        if (c.size() > 10 && c.compare(c.size() - 10, 10, "::Internal") == 0) plain[o] = c;
                    }
                ordered.clear();
                std::cout << "Decomposing FV fields\n";
                bool anyFv = false;
                for (const char* group :
                     {"volScalarField::Internal", "volVectorField::Internal", "volSphericalTensorField::Internal",
                      "volSymmTensorField::Internal", "volTensorField::Internal", "volScalarField", "volVectorField",
                      "volSphericalTensorField", "volSymmTensorField", "volTensorField", "surfaceScalarField",
                      "surfaceVectorField", "surfaceSphericalTensorField", "surfaceSymmTensorField",
                      "surfaceTensorField"})
                    for (const std::string& n : foamClassFieldOrder(objects, plain, group)) {
                        ordered.emplace_back(n, group);
                        anyFv = true;
                    }
                if (!anyFv) std::cout << "\n    (no FV fields)\n";
            }
            bool pointHeader = false;
            std::string lastClass;
            auto classHeader = [&](const std::string& cls) {
                if (!of13 || cls == lastClass) return;
                if (kindOf(cls) == FieldKind::point && !pointHeader) {
                    std::cout << "\nDecomposing point fields\n";
                    pointHeader = true;
                }
                lastClass = cls;
                std::cout << "\n    Decomposing " << cls << "s\n\n";
            };
            if (of13) {
                const std::vector<std::string> objects = foamHeadedFiles(tdir);
                std::map<std::string, std::string> plain;
                for (const auto& [name, cls] : fields)
                    if (!(name.size() > 5 && name.compare(name.size() - 5, 5, ".orig") == 0)) plain[name] = cls;
                // A lone <name>.orig point field as <name>, as the FV fields
                // (DTCHullMoving's pointDisplacement.orig).
                for (const auto& [name, cls] : fields)
                    if (name.size() > 5 && name.compare(name.size() - 5, 5, ".orig") == 0 &&
                        !plain.count(name.substr(0, name.size() - 5)))
                        plain[name.substr(0, name.size() - 5)] = cls;
                for (const char* group : {"pointScalarField", "pointVectorField", "pointSphericalTensorField",
                                          "pointSymmTensorField", "pointTensorField"})
                    for (const std::string& n : foamClassFieldOrder(objects, plain, group))
                        ordered.emplace_back(n, group);
                // Other classes (uniform values, ...) are not fields here.
                for (const auto& [name, cls] : fields) {
                    const FieldKind k = kindOf(cls);
                    if ((k == FieldKind::vol || k == FieldKind::surface || k == FieldKind::point) &&
                        std::find(ordered.begin(), ordered.end(), std::pair<std::string, std::string>(name, cls)) ==
                            ordered.end() &&
                        !(name.size() > 5 && name.compare(name.size() - 5, 5, ".orig") == 0))
                        io::refuse(tool, (tdir / name).string() + ": class " + cls + " is not decomposed here yet");
                }
            }
            bool lumpedMovement = false;  // (v2412: a point field makes lumpedPointMovement)
            for (const auto& [name, cls] : ordered) {
                classHeader(cls);
                if (of13) std::cout << "        " << name << "\n";
                if (of13 && !groupsWarned) {
                    // The complete mesh's first patch-group lookup, at the
                    // first field read.
                    groupsWarned = true;
                    patchGroupWarnings(extras.patches);
                }
                if (a.cellDist && name == "cellDist") continue;  // written by this run
                // v2412 decomposePar leaves out a cellDist field always.
                if (esi24 && name == "cellDist") continue;
                if (io::foundationDialect() && name.size() > 5 && name.compare(name.size() - 5, 5, ".orig") == 0) {
                    // OpenFOAM 13 lists <name>.orig as <name> and reads the
                    // .orig file only when <name> is missing.
                    // (A lone .orig was listed under its plain name above.)
                    continue;
                }
                const bool internalCls = cls.size() > 10 && cls.compare(cls.size() - 10, 10, "::Internal") == 0;
                const FieldKind kind = internalCls ? FieldKind::vol : kindOf(cls);
                if (hooks && hooks->skipPointFields && kind == FieldKind::point) continue;
                std::string path = (tdir / name).string();
                if (of13 && !fs::exists(path, ec) && fs::exists(path + ".orig", ec)) path += ".orig";
                std::vector<label> sizes;
                for (const auto& patch : mesh.patches) sizes.push_back(patch.size);
                const long long nValues = kind == FieldKind::vol       ? mesh.nCells
                                          : kind == FieldKind::surface ? mesh.nInternalFaces()
                                                                       : mesh.nPoints();
                io::ParseOptions po;
                po.caseDir = a.caseDir;
                io::FieldData f =
                    io::readField(path, &extras.patches, kind == FieldKind::point ? nullptr : &sizes, nValues, po);
                if (path.size() > 5 && path.compare(path.size() - 5, 5, ".orig") == 0)
                    f.name = name;  // (the object read)
                if (esi24 && !hooks) codedPatchLog2412(f, path, -1, codedSeen, root, tool);
                // (OpenFOAM 13/14 flowRateInletVelocity without a value: the
                // constructor evaluates it)
                if (of13 && kind == FieldKind::vol && f.nComponents == 3)
                    evaluateUnsetPatchValues(f, f.internalValues(static_cast<std::size_t>(mesh.nCells)), 3, mesh, opts,
                                             path, tool, "flowRateInletVelocity");
                if (internalCls) {
                    // A DimensionedField: its cells' values per processor.
                    if (kind != FieldKind::vol || !of13) io::refuse(tool, path + ": class " + cls);
                    const auto in = f.internalValues(static_cast<std::size_t>(mesh.nCells));
                    const auto nc = static_cast<std::size_t>(f.nComponents);
                    for (int p = 0; p < nProcs; ++p) {
                        io::FieldData out;
                        out.name = f.name;
                        out.className = f.className;
                        out.nComponents = f.nComponents;
                        out.dimensions = f.dimensions;
                        out.internalUniform = false;
                        for (label c : procs[p].cellAddr)
                            for (std::size_t k = 0; k < nc; ++k)
                                out.internal.push_back(in[static_cast<std::size_t>(c) * nc + k]);
                        const fs::path pdir = root / ("processor" + std::to_string(p)) / t / rdir;
                        fs::create_directories(pdir, ec);
                        io::writeField((pdir / name).string(), out, t + rsuf, opts);
                    }
                    continue;
                }
                if (!(hooks && hooks->field) && kind != FieldKind::surface) {
                    // Types a controlDict library defines are constructed as
                    // themselves (their written form): only point
                    // uniformFixedValue (fvMotionSolvers) is decoded.
                    bool lumpedOwner = false;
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
                        // (genericPointPatchField, v2412: every entry as
                        // primitiveEntry writes it, the value where it stands.)
                        if (!io::foundationDialect() && !hooks && kind == FieldKind::point && how == LibraryPatchType::generic) {
                            io::PatchFieldData& gp = f.patches[q];
                            for (const io::Entry* ce : gp.dict.entries()) {
                                if (ce->isDict() || ce->keyword() == "type") continue;
                                io::Entry* e = gp.dict.findEntry(ce->keyword(), false, false);
                                if (!e || e->stream().empty() || e->stream()[0].isWord("nonuniform")) continue;
                                e->stream() = primitiveEntryText(e->stream(), opts);
                                if (ce->keyword() == "value") gp.valueInPlace = true;
                            }
                        }
                        if (how == LibraryPatchType::library && kind == FieldKind::point &&
                            pt == "sixDoFRigidBodyDisplacement" && !f.patches[q].hasValue)
                            io::refuse(tool, path + ": patch " + f.patches[q].name +
                                                 ": sixDoFRigidBodyDisplacement without a value (its constructor "
                                                 "solves a motion step)");
                        if (how == LibraryPatchType::library && kind == FieldKind::point &&
                            pt == "lumpedPointDisplacement") {
                            // lumpedPointDisplacementPointPatchVectorField::write
                            // (the mapped copy keeps controllers and dataWritten).
                            lumpedPointWrittenForm(f.patches[q], !lumpedOwner, path + ": patch " + f.patches[q].name,
                                                   opts, tool);
                            lumpedOwner = true;
                            lumpedMovement = lumpedMovement || esi24;
                            continue;
                        }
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
                    std::vector<const std::vector<label>*> fvFaces(mesh.patches.size(), nullptr);
                    for (std::size_t q = 0; q < mesh.patches.size(); ++q)
                        if (isMappedWall(q)) fvFaces[q] = &ncPolyFaces[q];
                    rewritePatchesAsRead(f, original, f.nComponents, mesh, opts, path, tool, f.name,
                                         mappedWalls ? &fvFaces : nullptr);
                    decomposeLibraryForms(f, path, mesh, opts, libNames, tool);
                    if (!io::foundationDialect()) {
                        evaluateFixedFluxPressure(f, original, mesh, procs, opts, procGeometry);
                    }
                    // genericPatchField (v1912 and every ESI release) writes its
                    // other entries as primitiveEntry does: every token
                    // separated by a space.
                    if (!io::foundationDialect() && !hooks)
                        for (io::PatchFieldData& pd : f.patches)
                            if (libraryPatchType(cls, pd.type, libNames) == LibraryPatchType::generic)
                                spaceGenericEntries(pd, opts);
                }
                if (hooks && hooks->field) hooks->field(f, kind, path, mesh, extras);
                const int nc = f.nComponents;
                // v2412's extra (meshPoint) point patches: their patch fields
                // as generic ones, entries as primitiveEntry writes them.
                std::vector<io::PatchFieldData> extraFields;
                if (kind == FieldKind::point && !extraPointPatches.empty()) {
                    const io::Dictionary pf = io::readDictionary(path);
                    const io::Dictionary* bf = pf.findDict("boundaryField");
                    for (const ExtraPointPatch& x : extraPointPatches) {
                        const io::Dictionary* pd = bf ? bf->findDict(x.name) : nullptr;
                        if (!pd) io::refuse(tool, path + ": no entry for point patch " + x.name);
                        if (pd->findEntry("value", false, false))
                            io::refuse(tool,
                                       path + ": point patch " + x.name + " (a pointMesh/boundary patch) with a value");
                        io::PatchFieldData xp;
                        xp.name = x.name;
                        xp.dict = *pd;
                        xp.type = xp.dict.getOrDefault<std::string>("type", "");
                        xp.typeInPlace = true;
                        xp.hasValue = false;
                        std::vector<std::string> keys;
                        for (const io::Entry* ce : xp.dict.entries()) keys.push_back(ce->keyword());
                        for (const std::string& k : keys) {
                            io::Entry* e = xp.dict.findEntry(k, false, false);
                            if (!e || e->isDict() || k == "type" || e->stream().empty()) continue;
                            e->stream() = primitiveEntryText(e->stream(), opts);
                        }
                        extraFields.push_back(std::move(xp));
                    }
                }
                const auto internal = f.internalValues(static_cast<std::size_t>(nValues));
                // Full per-face values of the original patches, and their list entries.
                std::vector<std::vector<double>> pv(mesh.patches.size());
                std::vector<std::vector<ListEntry>> le(mesh.patches.size());
                std::vector<std::vector<std::vector<double>>> lv(mesh.patches.size());
                if (kind != FieldKind::point) {
                    for (std::size_t q = 0; q < mesh.patches.size(); ++q) {
                        // (A mapped wall's values are over its finite volume faces.)
                        const auto n =
                            isMappedWall(q) ? ncPolyFaces[q].size() : static_cast<std::size_t>(mesh.patches[q].size);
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
                // Surface values seen from the neighbour side are negated only
                // for oriented fields (OpenFOAM 13: fluxes, m3/s or kg/s;
                // v1912 and v2412: the file's `oriented oriented;`, so a
                // face velocity Uf keeps its sign).
                bool flipFlux = false;
                if (kind == FieldKind::surface) {
                    if (io::foundationDialect()) {
                        const std::array<double, 7> vol{0, 3, -1, 0, 0, 0, 0}, mass{1, 0, -1, 0, 0, 0, 0};
                        flipFlux = nc == 1 && (f.dimensions.exponents == vol || f.dimensions.exponents == mass);
                    } else if (const io::Entry* e = f.extra.findEntry("oriented", false, false);
                               e && e->isStream() && e->stream().size() == 1) {
                        flipFlux = e->stream()[0].isWord("oriented");
                    }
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
                    bool extrasAdded = extraFields.empty();
                    for (std::size_t q = 0; q < pm.mesh.patches.size(); ++q) {
                        const Patch& pp = pm.mesh.patches[q];
                        if (!extrasAdded && pm.patchAddr[q] < 0) {
                            // (the extra point patches come before the processor ones)
                            for (const io::PatchFieldData& x : extraFields) out.patches.push_back(x);
                            extrasAdded = true;
                        }
                        io::PatchFieldData pd;
                        pd.name = pp.name;
                        pd.valueUniform = false;
                        const label orig = pm.patchAddr[q];
                        const bool mappedWall = orig >= 0 && isMappedWall(static_cast<std::size_t>(orig));
                        if (mappedWall && kind == FieldKind::surface)
                            io::refuse(tool, path + ": surface fields on non-conformal mapped walls");
                        // (A non-constraint field type with patchType set to the
                        // non-conformal patch's type, as OpenFOAM 13 writes for
                        // the error patches of a moving wall: mapped as usual.)
                        const auto patchTypeIs = [&](const io::PatchFieldData& x, const std::string& want) {
                            const io::Entry* e = x.dict.findEntry("patchType", false, false);
                            return e && e->isStream() && e->stream().size() == 1 && e->stream()[0].text == want;
                        };
                        if (orig >= 0 && !mappedWall && pm.extras.patches[q].type.rfind("nonConformal", 0) == 0 &&
                            kind != FieldKind::point &&
                            !(kind == FieldKind::vol && f.patches[orig].type != pm.extras.patches[q].type &&
                              patchTypeIs(f.patches[orig], pm.extras.patches[q].type))) {
                            // nonConformalCyclic/Error patch fields write their type only.
                            const std::string& mt = pm.extras.patches[q].type;
                            if (f.patches[orig].type != mt)
                                io::refuse(tool, path + ": patch " + pp.name + " of type " + mt + " with field type " +
                                                     f.patches[orig].type);
                            if (kind == FieldKind::surface)
                                io::refuse(tool, path + ": surface fields on non-conformal couples");
                            pd.type = mt;
                            pd.dict.setText("type", mt);
                        } else if (orig >= 0) {
                            const io::PatchFieldData& src = f.patches[orig];
                            pd.type = src.type;
                            pd.dict = src.dict;
                            pd.typeInPlace = src.typeInPlace;
                            pd.trailing = src.trailing;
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
                                    // ESI maps a value it read (its dictionary constructor
                                    // keeps `value`; the decomposition mapper is direct);
                                    // OpenFOAM 13/14 evaluate again on mapping.
                                    std::vector<double> val;
                                    if (pp.size > 0 && !io::foundationDialect() &&
                                        src.dict.findEntry("value", false, false)) {
                                        auto localPoints = [](const PolyMesh& m, const Patch& pa) {
                                            std::vector<label> lp;
                                            std::map<label, label> seen;
                                            for (label fi = pa.start; fi < pa.start + pa.size; ++fi)
                                                for (label k = 0; k < m.faceSize(fi); ++k) {
                                                    const label pv = m.face(fi)[k];
                                                    if (seen.emplace(pv, static_cast<label>(lp.size())).second)
                                                        lp.push_back(pv);
                                                }
                                            return std::pair{lp, seen};
                                        };
                                        const auto oPts = localPoints(mesh, mesh.patches[orig]);
                                        const std::vector<double> all = io::readPatchEntry(
                                            src.dict, "value", nc, static_cast<label>(oPts.first.size()));
                                        for (label pv : localPoints(pm.mesh, pp).first) {
                                            const auto i = static_cast<std::size_t>(oPts.second.at(pm.pointAddr[pv]));
                                            for (int k = 0; k < nc; ++k)
                                                val.push_back(all[i * static_cast<std::size_t>(nc) + k]);
                                        }
                                    } else if (pp.size > 0) {
                                        val = v;
                                    }
                                    out.setText("value", dictFieldText(val, nc, lt, opts));
                                    if (io::foundationDialect())
                                        writeFunction1Of13(src.dict, "uniformValue", nc, out, opts, tool, where);
                                    else
                                        writeFunction1(src.dict, "uniformValue", nc, out, tool, where, &opts);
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
                                if (mappedWall && kind == FieldKind::vol)
                                    local = pm.ncFaces[q];  // its finite volume faces on this processor
                                else
                                    for (label i = 0; i < pp.size; ++i)
                                        local.push_back(pm.faces[pp.start + i].orig - o0);
                                const label fvSize = static_cast<label>(local.size());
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
                                    setListEntry(pd.dict, le[orig][e].key, v, enc, le[orig][e].type, opts);
                                }
                                if (fvSize == 0) {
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
                                            ((!generic && e->stream().size() >= 2 && e->stream()[0].isWord("uniform")) ||
                                             e->stream()[0].isWord("nonuniform")))
                                            keys.push_back(e->keyword());
                                    for (const std::string& k : keys) {
                                        if (!io::foundationDialect() && !io::esiSince(2006)) {
                                            pd.dict.setText(k, empty);
                                            continue;
                                        }
                                        // OpenFOAM 13 and v2412 keep the list type: the entry's
                                        // own, else the field's (valueFraction: scalar).
                                        std::string lt = k == "valueFraction" ? "scalar"
                                                         : nc == 1            ? "scalar"
                                                         : nc == 3            ? "vector"
                                                         : nc == 6            ? "symmTensor"
                                                                              : "tensor";
                                        for (const auto& en : le[orig])
                                            if (en.key == k) lt = en.type;
                                        // A uniform entry's own type (surfaceNormalFixedValue's
                                        // scalar refValue on a vector field).
                                        if (const io::TokenList& ts = pd.dict.lookupStream(k);
                                            ts.size() >= 2 && ts[0].isWord("uniform")) {
                                            if (ts[1].isNumber() && ts.size() == 2) {
                                                lt = "scalar";
                                            } else if (ts[1].isPunct('(')) {
                                                const std::size_t nn = ts.size() - 3;
                                                if (nn == 3) lt = "vector";
                                                if (nn == 6) lt = "symmTensor";
                                                if (nn == 9) lt = "tensor";
                                            }
                                        }
                                        pd.dict.setText(k, emptyListText(lt.c_str(), opts.binary));
                                    }
                                    // fixedNormalInletOutletVelocity's normalVelocity patch field.
                                    if (const io::Entry* nv = pd.dict.findEntry("normalVelocity", false, false);
                                        pd.type == "fixedNormalInletOutletVelocity" && nv && nv->isDict() &&
                                        nv->dict().findEntry("value", false, false)) {
                                        io::Dictionary nd = nv->dict();
                                        nd.setText("value", io::foundationDialect()
                                                                ? emptyListText("scalar", opts.binary)
                                                                : std::string(empty));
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
                                    if (fvSize > 0)
                                        setFieldEntry(pd.dict, "value", pd.value, nc, lt, opts);
                                    else
                                        pd.dict.setText("value", emptyListText(lt, opts.binary));
                                }
                                if (hooks && hooks->procPatch) hooks->procPatch(pd, src, p, fvSize, opts);
                            }
                        } else if (pp.type == "nonConformalProcessorCyclic") {
                            // processorCyclicFvPatchField: the cells across the
                            // couple's finite volume faces.
                            pd.type = pp.type;
                            pd.dict.setText("type", pp.type);
                            if (kind == FieldKind::surface)
                                io::refuse(tool, path + ": surface fields on non-conformal couples");
                            if (kind == FieldKind::vol) {
                                pd.hasValue = true;
                                for (label c : pm.ncAcross[q])
                                    for (int k = 0; k < nc; ++k) pd.value.push_back(internal[c * nc + k]);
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
                                        // own cell, as v1912 decomposePar writes (OpenFOAM 13: the
                                        // cell across the cyclic).
                                        const label c =
                                            pp.type == "processor" || of13 || (hooks && hooks->procCyclicNeighbour)
                                                ? pf.otherCell
                                                : mesh.owner[pf.orig];
                                        for (int k = 0; k < nc; ++k) pd.value.push_back(internal[c * nc + k]);
                                    } else if (pp.type == "processor") {
                                        const double s = pf.flip && flipFlux ? -1.0 : 1.0;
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
                    if (!extrasAdded)
                        for (const io::PatchFieldData& x : extraFields) out.patches.push_back(x);
                    const fs::path pdir = root / ("processor" + std::to_string(p)) / t / rdir;
                    fs::create_directories(pdir, ec);
                    io::writeField((pdir / name).string(), out, t + rsuf, opts);
                }
            }
            if (of13) {
                if (!pointHeader) std::cout << "\nDecomposing point fields\n\n    (no point fields)\n";
                std::cout << "\n";
                if (!a.noFields && io::foundationVersion() < 14 && fs::is_directory(tdir / "Lagrangian", ec)) {
                    if (!a.region.empty()) io::refuse(tool, "Lagrangian fields of a region");
                    decomposeLagrangian13(tdir, t, root, mesh, procs, opts, tool);
                }
                // (A region's uniform directory: -allRegions distributes it
                // after the regions' fields.)
                if (fs::is_directory(tdir / "uniform", ec) && !a.region.empty() && a.regionOption)
                    io::refuse(tool, "uniform files of a region");
                if (fs::is_directory(tdir / "uniform", ec) && a.region.empty()) {
                    // decomposeUniform: copied with -copyUniform or a
                    // distributed case, else linked ("../../<time>/uniform").
                    std::cout << "Distributing uniform files\n";
                    const bool copy = a.copyUniform || dict.getOrDefault<bool>("distributed", false);
                    for (int p = 0; p < nProcs; ++p) {
                        const fs::path pt = root / ("processor" + std::to_string(p)) / t;
                        fs::create_directories(pt, ec);
                        if (fs::exists(pt / "uniform", ec)) continue;
                        if (copy)
                            copyDir(tdir / "uniform", pt / "uniform");
                        else
                            fs::create_directory_symlink(fs::path("../..") / t / "uniform", pt / "uniform", ec);
                    }
                    std::cout << "\n";
                }
                continue;
            }
            // (The blank line after the fields were read: coded patch
            // fields report while being read.)
            if (esi24) std::cout << "\n";
            if (esi24) {
                // Per processor: the field transfer, then decomposeUniform
                // (copied with -copyUniform or a distributed case, else
                // linked as ../../<time>/uniform).
                const bool hasUniform = fs::is_directory(tdir / "uniform", ec);
                const bool copy = a.copyUniform || dict.getOrDefault<bool>("distributed", false);
                // (-allRegions: the first region's pass also decomposes the
                // time's own uniform directory, after the region's.)
                const bool rootUniform = a.rootUniform && fs::is_directory(root / t / "uniform", ec);
                auto uniformTo = [&](const fs::path& from, const fs::path& rel, const fs::path& pt, int up) {
                    std::cout << "Detected additional non-decomposed files in \""
                              << (fs::absolute(root).lexically_normal() / rel / "uniform").string() << "\"\n";
                    fs::create_directories(pt, ec);
                    if (fs::exists(pt / "uniform", ec)) return;
                    if (copy) {
                        copyDir(from, pt / "uniform");
                    } else {
                        fs::path link;
                        for (int k = 0; k < up; ++k) link /= "..";
                        fs::create_directory_symlink(link / rel / "uniform", pt / "uniform", ec);
                    }
                };
                for (int p = 0; p < nProcs; ++p) {
                    std::cout << "Processor " << p << ": field transfer\n";
                    // (Each processor's Time, made at the first time, reads
                    // the controlDict's switches again.)
                    if (t == times.front()) printOptimisationSwitches(control, tool);
                    if (lumpedMovement) printLumpedPointMovement(root, tool);
                    const fs::path proc = root / ("processor" + std::to_string(p));
                    if (pointBoundaryDebug2412 && !procPointMeshRead.count(p) &&
                        std::any_of(ordered.begin(), ordered.end(),
                                    [&](const auto& o) { return kindOf(o.second) == FieldKind::point; })) {
                        // (the processor point mesh, read for its point fields)
                        procPointMeshRead.insert(p);
                        const ProcMesh& pm = procs[p];
                        std::vector<std::pair<std::string, std::string>> list, tail;
                        for (std::size_t q = 0; q < pm.mesh.patches.size(); ++q)
                            (pm.patchAddr[q] < 0 ? tail : list)
                                .push_back({pm.extras.patches[q].name, pm.extras.patches[q].type});
                        for (const ExtraPointPatch& x : extraPointPatches) list.push_back({x.name, "meshPoint"});
                        list.insert(list.end(), tail.begin(), tail.end());
                        printReadPointMesh2412(list);
                    }
                    if (hasUniform)
                        uniformTo(tdir / "uniform", fs::path(t) / rdir, proc / t / rdir, a.region.empty() ? 2 : 3);
                    if (rootUniform) uniformTo(root / t / "uniform", fs::path(t), proc / t, 2);
                }
                decomposeInternalFields(tdir, mesh, procs, root, a.region.empty() ? fs::path(t) : fs::path(t) / rdir,
                                        t + rsuf, opts);
                // (faMeshDecomposition: the area mesh, when constant/finite-area/faMesh/faBoundary exists.)
                if (!a.noFiniteArea && a.region.empty() &&
                    fs::exists(root / "constant/finite-area/faMesh/faBoundary", ec))
                    decomposeFaMesh2412(
                        root, mesh, procs, t, true, opts, control.writePrecision,
                        [&] { printOptimisationSwitches(control, tool); }, tool);
                continue;
            }
            // DimensionedFields (vol<Type>Field::Internal): the cell values.
            decomposeInternalFields(tdir, mesh, procs, root, fs::path(t), t, opts);
            // Clouds (lagrangianFieldDecomposer): each processor takes the
            // particles of its cells, in the order of its cells and, within
            // a cell, of the cloud; the tet face becomes the processor's
            // face and the tet point is reversed where the face's
            // orientation relative to the cell differs (particle::procTetPt).
            for (const auto& e : fs::directory_iterator(tdir / "lagrangian", ec)) {
                if (!e.is_directory(ec)) continue;
                const std::string cloudName = e.path().filename().string();
                const fs::path cdir = e.path();
                // OpenFOAM 13 writes the coordinates as positions (IOPosition).
                std::string coordName = "coordinates";
                if (!io::fileExists((cdir / "coordinates").string())) {
                    if (!io::fileExists((cdir / "positions").string())) continue;
                    if (cloud::fileClass((cdir / "positions").string()) != "IOPosition")
                        io::refuse(tool, (cdir / "positions").string() + " without coordinates (pre-v1712 clouds)");
                    coordName = "positions";
                }
                std::cout << "Identified lagrangian data set: " << cloudName << "\n";
                const cloud::ListFile coords = cloud::readList((cdir / coordName).string());
                const std::size_t np = coords.size();
                std::vector<std::vector<std::size_t>> inCell(static_cast<std::size_t>(mesh.nCells));
                for (std::size_t k = 0; k < np; ++k) {
                    const long long c = coords.l[3 * k];
                    if (c < 0 || c >= mesh.nCells)
                        throw std::runtime_error((cdir / coordName).string() + ": illegal cell number " +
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
                    // The particles in the order of the processor's cells
                    // (v1912, v2412), or of the cloud (OpenFOAM 13, whose
                    // clouds have barycentric positions).
                    std::vector<std::pair<std::size_t, std::size_t>> taken;  // (particle, processor cell)
                    if (coordName == "positions" || io::foundationDialect() || io::isFoundationCase(root.string())) {
                        std::vector<long long> localCell(static_cast<std::size_t>(mesh.nCells), -1);
                        for (std::size_t pcell = 0; pcell < pm.cellAddr.size(); ++pcell)
                            localCell[static_cast<std::size_t>(pm.cellAddr[pcell])] = static_cast<long long>(pcell);
                        for (std::size_t k = 0; k < np; ++k) {
                            const long long lc = localCell[static_cast<std::size_t>(coords.l[3 * k])];
                            if (lc >= 0) taken.emplace_back(k, static_cast<std::size_t>(lc));
                        }
                    } else {
                        for (std::size_t pcell = 0; pcell < pm.cellAddr.size(); ++pcell)
                            for (std::size_t k : inCell[static_cast<std::size_t>(pm.cellAddr[pcell])])
                                taken.emplace_back(k, pcell);
                    }
                    std::vector<std::size_t> order;
                    cloud::ListFile pc = cloud::emptyLike(coords);
                    {
                        for (const auto& [k, pcell] : taken) {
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
                    cloud::writeList((pdir / coordName).string(), pc, loc, opts);
                    for (const auto& [n, lf] : others) {
                        cloud::ListFile part = cloud::emptyLike(lf);
                        for (std::size_t k : order) cloud::appendElement(part, lf, k);
                        cloud::writeList((pdir / n).string(), part, loc, opts);
                    }
                }
            }
            // v1912 decomposeUniform, per processor after its field transfer:
            // copied with -copyUniform or a distributed case, else linked
            // as ../../<time>/uniform.
            const bool copyU = a.copyUniform || dict.getOrDefault<bool>("distributed", false);
            for (int p = 0; p < nProcs; ++p) {
                std::cout << "Processor " << p << ": field transfer\n";
                if (!fs::is_directory(tdir / "uniform", ec)) continue;
                std::cout << "Detected additional non-decomposed files in \""
                          << (fs::absolute(root).lexically_normal() / t / "uniform").string() << "\"\n";
                const fs::path pt = root / ("processor" + std::to_string(p)) / t;
                fs::create_directories(pt, ec);
                if (fs::exists(pt / "uniform", ec) || fs::is_symlink(pt / "uniform", ec)) continue;
                if (copyU)
                    copyDir(tdir / "uniform", pt / "uniform");
                else
                    fs::create_directory_symlink(fs::path("../..") / t / "uniform", pt / "uniform", ec);
            }
        }
        if (io::fileHandler::settings().kind == io::fileHandler::Kind::collated) {
            // -fileHandler collated: processors<n>/ (one file per object)
            // instead of the processor<N>/ directories.
            auto procDir = [&](int p) { return (root / ("processor" + std::to_string(p))).string(); };
            io::fileHandler::collateSerial(a.caseDir, nProcs, procDir);
            for (int p = 0; p < nProcs; ++p) fs::remove_all(procDir(p), ec);
        }
        std::cout << (of13 ? "End\n\n" : esi24 ? "\nEnd\n\n" : "\nEnd\n");
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela " << tool << "):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

// ------------------------------------------------------------ reconstructPar

// The processor directories uncollated from a processors<N>/ directory
// (removed again when reconstructPar ends, also on a refusal's exit).
std::vector<fs::path>& uncollatedDirs() {
    static std::vector<fs::path> dirs;
    return dirs;
}
void removeUncollated() {
    std::error_code ec;
    for (const fs::path& d : uncollatedDirs()) fs::remove_all(d, ec);
    uncollatedDirs().clear();
}

// The caller keeps the processor directories uncollateProcessors wrote
// (later readers in the same run leave them alone).
void releaseUncollated() { uncollatedDirs().clear(); }

// v2412 reads a collated case's processors<N>/ (decomposedBlockData files:
// one "// processor<p>\n<n>\n(<n bytes>)" block per processor, the
// FoamFile header in processor 0's block only) as if each processor had
// its own directory: written out here as processor<p>/ with processor 0's
// header in front of every other block. Returns the number of processors
// (0 when there is no processors<N>/).
int uncollateProcessors(const fs::path& root, const char* tool) {
    std::error_code ec;
    std::vector<std::pair<int, fs::path>> found;
    for (const auto& e : fs::directory_iterator(root, ec)) {
        const std::string n = e.path().filename().string();
        if (!e.is_directory(ec) || n.rfind("processors", 0) != 0 || n.size() == 10) continue;
        const std::string num = n.substr(10);
        if (num.find_first_not_of("0123456789") != std::string::npos)
            io::refuse(tool, "collated processor directory " + n + " (ranks or ranges)");
        found.emplace_back(std::stoi(num), e.path());
    }
    if (found.empty()) return 0;
    if (found.size() > 1) io::refuse(tool, "more than one processors<N> directory");
    const int nProcs = found[0].first;
    const fs::path src = found[0].second;
    for (int p = 0; p < nProcs; ++p) {
        const fs::path d = root / ("processor" + std::to_string(p));
        uncollatedDirs().push_back(d);
    }
    static bool registered = false;
    if (!registered) {
        std::atexit(removeUncollated);
        registered = true;
    }
    for (auto it = fs::recursive_directory_iterator(src, ec); it != fs::recursive_directory_iterator(); ++it) {
        const fs::path rel = fs::relative(it->path(), src);
        if (it->is_symlink(ec)) io::refuse(tool, it->path().string() + ": a symlink in a collated directory");
        if (it->is_directory(ec)) {
            for (int p = 0; p < nProcs; ++p) fs::create_directories(root / ("processor" + std::to_string(p)) / rel);
            continue;
        }
        const std::string text = io::readFileContents(it->path().string());
        const std::string where = it->path().string();
        if (!std::regex_search(text.substr(0, 4096), std::regex(R"(class\s+decomposedBlockData\s*;)"))) {
            // A plain file is one object every processor reads whole (v2412's
            // collated reader takes a file that is not decomposedBlockData
            // as a global one): uniformDimensioned fields such as hexRef8's
            // level0Edge, a time's uniform/ directory (time, cloud output
            // properties), and a field an Allrun wrote there itself
            // (iglooWithFridges' processors<N>/0).
            for (int p = 0; p < nProcs; ++p)
                io::writeFileContents((root / ("processor" + std::to_string(p)) / rel).string(), text, false);
            continue;
        }
        const std::size_t sep = text.find("// * * * *");
        if (sep == std::string::npos) throw std::runtime_error(where + ": no header separator");
        std::size_t at = text.find('\n', sep);
        std::string header0;
        for (int p = 0; p < nProcs; ++p) {
            // (v2412 "// processor<p>\n<n>"; v1912, and Vela's solvers,
            // "// Processor<p>\n\n<n>".)
            std::string tag = "// processor" + std::to_string(p) + "\n";
            std::size_t k = text.find(tag, at);
            if (k == std::string::npos) {
                tag = "// Processor" + std::to_string(p) + "\n";
                k = text.find(tag, at);
            }
            if (k == std::string::npos)
                throw std::runtime_error(where + ": no block for processor " + std::to_string(p));
            std::size_t q = k + tag.size();
            while (q < text.size() && text[q] == '\n') ++q;
            const std::size_t nl = text.find('\n', q);
            if (nl == std::string::npos) throw std::runtime_error(where + ": truncated block");
            const auto n = static_cast<std::size_t>(std::stoull(text.substr(q, nl - q)));
            q = nl + 1;
            if (q + n + 1 > text.size() || text[q] != '(' || text[q + 1 + n] != ')')
                throw std::runtime_error(where + ": malformed block of processor " + std::to_string(p));
            const std::string block = text.substr(q + 1, n);
            at = q + n + 2;
            std::string out;
            if (p == 0) {
                const std::size_t h = block.find("FoamFile");
                const std::size_t close = h == std::string::npos ? h : block.find("\n}", h);
                if (close == std::string::npos) throw std::runtime_error(where + ": no FoamFile header");
                header0 = block.substr(0, close + 2) + "\n";
                out = block;
            } else {
                out = header0 + block;
            }
            io::writeFileContents((root / ("processor" + std::to_string(p)) / rel).string(), out, false);
        }
    }
    return nProcs;
}

int runReconstructPar(const std::vector<std::string>& argv) { return runReconstructParWith(argv, nullptr); }

int runReconstructParWith(const std::vector<std::string>& argv, const ParHooks* hooks) {
    // OpenFOAM 13 non-conformal couples keep their patches as written
    // (no cyclicAMI stand-in), moving or decomposed.
    struct CoupleScope {
        // A time-varying cyclicACMI scale only changes face areas while
        // the solver runs; the decomposition does not depend on it.
        CoupleScope() {
            allowMovingNonConformalStitch(true);
            allowDecomposedNonConformalStitch(true);
            allowAcmiScale(true);
        }
        ~CoupleScope() {
            allowMovingNonConformalStitch(false);
            allowDecomposedNonConformalStitch(false);
            allowAcmiScale(false);
        }
    } coupleScope;
    Args a;
    const char* tool = hooks ? hooks->tool : "reconstructPar";
    try {
        if (!parseArgs(argv, a, "reconstructPar", false)) return 0;
        if (a.allRegions && !hooks) return reconstructAllRegions(argv, a);
        const fs::path root(a.caseDir);
        const fs::path rdir = a.region.empty() ? fs::path() : fs::path(a.region);
        const std::string rsuf = a.region.empty() ? std::string() : "/" + a.region;
        if (!a.region.empty() && a.rm) io::refuse(tool, "-rm with regions");
        std::error_code ec;
        // Collated processors<n>[_a-b] directories (any -fileHandler, as
        // OpenFOAM reads either): every processor's files staged in a
        // processor directory first.
        struct Stage {
            ~Stage() { io::fileHandler::endStage(); }
        } stage;
        int nProcs = 0;
        struct Uncollated {
            ~Uncollated() { removeUncollated(); }
        } uncollated;
        // (v2412 reads processors<N>/ through its own uncollated copies.)
        // With the collated handler v2412 reads the processors<N> (and
        // processors<N>_<a>-<b>) directories also where processor<p>
        // directories exist: the times of both, a time's files from the
        // collated directory first.
        const bool esiCollatedHandler = !io::foundationDialect() && io::esiVersion() >= 2412 &&
                                        io::fileHandler::settings().kind == io::fileHandler::Kind::collated &&
                                        io::fileHandler::hasCollated(a.caseDir);
        const bool esiUncollate = !io::foundationDialect() && io::esiVersion() >= 2412 && !hooks && !esiCollatedHandler;
        if (!esiUncollate && io::fileHandler::hasCollated(a.caseDir)) {
            nProcs = io::fileHandler::nProcessors(a.caseDir);
            io::fileHandler::beginStage(a.caseDir, nProcs);
        } else {
            while (fs::is_directory(root / ("processor" + std::to_string(nProcs)), ec)) ++nProcs;
            if (nProcs == 0 && esiUncollate) nProcs = uncollateProcessors(root, tool);
        }
        if (nProcs == 0) throw std::runtime_error("No processor* directories found in " + a.caseDir);
        auto procDir = [&](int p) { return fs::path(io::fileHandler::processorDir(a.caseDir, p)); };
        io::MeshExtras extras;
        PolyMesh mesh;
        struct Proc {
            PolyMesh mesh;
            io::MeshExtras extras;
            std::vector<label> cellAddr, pointAddr, faceAddr, patchAddr;
            // nonConformalProcessorCyclic patches: the complete
            // non-conformal cyclic they refer to (else -1).
            std::vector<label> refer;
        };
        // OpenFOAM 13 non-conformal couples are read as written (not as the
        // solvers' cyclicAMI pairs).
        struct AmiGuard {
            bool old = io::nonConformalAsAMIEnabled();
            ~AmiGuard() { io::setNonConformalAsAMI(old); }
        } amiGuard;
        const bool f13 = io::foundationDialect() && !hooks;
        if (f13) io::setNonConformalAsAMI(false);
        bool ncMesh = false;
        std::vector<Proc> procs(static_cast<std::size_t>(nProcs));
        // The meshes' instance: constant, or (OpenFOAM 13) the time whose
        // processor meshes changed topology (a meshToMesh swap).
        std::string meshInst = "constant";
        auto procMeshDir = [&](int p) { return (procDir(p) / meshInst / rdir / "polyMesh").string(); };
        auto completeMeshDir = [&]() {
            return meshInst == "constant" ? io::polyMeshDir(a.caseDir, a.region)
                                          : (root / meshInst / rdir / "polyMesh").string();
        };
        // OpenFOAM 13 rebuilds the complete mesh from the processor meshes
        // when it is missing or the processors have no addressing
        // (domainDecomposition::readReconstruct).
        auto needsRebuild = [&]() {
            return io::foundationDialect() && !hooks &&
                   !(io::fileExists(completeMeshDir() + "/faces") &&
                     io::fileExists(procMeshDir(0) + "/cellProcAddressing"));
        };
        bool rebuild = needsRebuild();
        // The latest instance at or before t of processor0's faces.
        auto procFacesInstance = [&](const std::string& t) {
            const double tv = std::stod(t);
            std::string best = "constant";
            double bv = -1e300;
            for (const auto& ti : io::listTimes(procDir(0).string()))
                if (ti.value <= tv + 1e-12 * std::max(1.0, std::abs(tv)) && ti.value > bv &&
                    io::fileExists((procDir(0) / ti.name / rdir / "polyMesh/faces").string()))
                    best = ti.name, bv = ti.value;
            return best;
        };
        auto readMeshes = [&]() {
            if (rebuild) {
                const io::ControlDict ctl = io::readControlDict(a.caseDir);
                for (int p = 0; p < nProcs; ++p) {
                    const std::string d = procMeshDir(p);
                    for (const io::PatchInfo& pi : io::readBoundary(d))
                        // (OpenFOAM 13 couples: their processor patches go, the
                        // couples' faces are reconstructed from the poly faces.)
                        if (pi.type.rfind("nonConformal", 0) == 0 && !io::foundationDialect())
                            io::refuse(tool,
                                       "reconstructing a mesh with non-conformal couples (patch " + pi.name + ")");
                    if (!a.noSets && fs::is_directory(d + "/sets", ec))
                        io::refuse(tool, "reconstructing a mesh with sets (use -noSets)");
                }
                if (a.cellProc) io::refuse(tool, "-cellProc with a reconstructed mesh");
                std::vector<std::string> dirs;
                for (int p = 0; p < nProcs; ++p) dirs.push_back(procMeshDir(p));
                // OpenFOAM 13 re-reads processor meshes whose patch names and
                // types are unchanged with polyMesh::readUpdate, which leaves
                // its patches without groups (and so the complete mesh's).
                bool readUpdated = true;
                for (int p = 0; p < nProcs && readUpdated; ++p) {
                    const auto& old = procs[static_cast<std::size_t>(p)].extras.patches;
                    const std::vector<io::PatchInfo> now = io::readBoundary(procMeshDir(p));
                    readUpdated = !old.empty() && old.size() == now.size();
                    for (std::size_t k = 0; readUpdated && k < now.size(); ++k)
                        readUpdated = old[k].name == now[k].name && old[k].type == now[k].type;
                }
                std::cout << "Reconstructing meshes\n\n";
                ReconstructedMesh R = reconstructProcessorMeshes13(dirs, std::cout, "    ");
                if (readUpdated)
                    for (io::PatchInfo& pi : R.extras.patches) pi.groupsCleared = true;
                std::cout << "\n";
                // writeComplete + writeCompletePoints: the mesh (a topology
                // change note), the decomposition and the processor addressing.
                io::WriteOptions wo = ctl.writeOptions();
                const std::string loc = meshInst + rsuf + "/polyMesh";
                const std::string meshDir = completeMeshDir();
                fs::create_directories(meshDir, ec);
                R.extras.topoChangeNote = true;
                io::writePolyMesh(R.mesh, meshDir, wo, &R.extras, loc);
                std::vector<label> cellProc(static_cast<std::size_t>(R.mesh.nCells), -1);
                for (int p = 0; p < nProcs; ++p)
                    for (label c : R.cellAddr[static_cast<std::size_t>(p)]) cellProc[static_cast<std::size_t>(c)] = p;
                writeLabelList(fs::path(meshDir) / "cellProc", "labelList", "cellProc", loc, cellProc, wo);
                // hexRef8 data (OpenFOAM's hexRef8Data reconstruction):
                // cellLevel and pointLevel through the addressing, level0Edge
                // as processor 0 has it.
                {
                    const std::string d0 = procMeshDir(0);
                    for (const auto& [name, isCell] : {std::pair<const char*, bool>{"cellLevel", true},
                                                       std::pair<const char*, bool>{"pointLevel", false}}) {
                        if (!io::fileExists(d0 + "/" + name)) continue;
                        std::vector<label> all(static_cast<std::size_t>(isCell ? R.mesh.nCells : R.mesh.nPoints()),
                                               0);
                        for (int p = 0; p < nProcs; ++p) {
                            const std::vector<label> v = io::readSetLabels(procMeshDir(p) + "/" + name);
                            const std::vector<label>& addr =
                                isCell ? R.cellAddr[static_cast<std::size_t>(p)] : R.pointAddr[static_cast<std::size_t>(p)];
                            if (v.size() != addr.size())
                                io::refuse(tool, std::string(name) + " of processor " + std::to_string(p) +
                                                     " not sized to its mesh (a stale hexRef8 file)");
                            for (std::size_t i = 0; i < v.size(); ++i) all[static_cast<std::size_t>(addr[i])] = v[i];
                        }
                        writeLabelList(fs::path(meshDir) / name, "labelList", name, loc, all, wo);
                    }
                    if (io::fileExists(d0 + "/level0Edge")) {
                        const io::Dictionary l0 = io::readDictionary(d0 + "/level0Edge");
                        std::string t = io::fileHeader(io::level0EdgeClass(), loc, "level0Edge", wo);
                        t += "dimensions      " + io::renderTokens(l0.lookupStream("dimensions"), io::WriteOptions{}) +
                             ";\nvalue           ";
                        io::appendScalar(t, l0.get<double>("value"), wo.precision > 0 ? wo.precision : 6);
                        t += ";\n\n";
                        t += io::fileFooter();
                        io::writeFileContents((fs::path(meshDir) / "level0Edge").string(), t, false);
                    }
                    // refinementHistory(io, cellMaps, refs): the processor
                    // histories one after the other (split indices offset
                    // by the entries before), visible cells through the
                    // cell addressing, then compacted as written.
                    if (io::fileExists(d0 + "/refinementHistory")) {
                        RefinementHistory all;
                        all.visible.assign(static_cast<std::size_t>(R.mesh.nCells), -1);
                        for (int p = 0; p < nProcs; ++p) {
                            const std::vector<label>& addr = R.cellAddr[static_cast<std::size_t>(p)];
                            const std::string hp = procMeshDir(p) + "/refinementHistory";
                            if (!io::fileExists(hp))
                                io::refuse(tool, "refinementHistory on processor 0 but not on processor " +
                                                     std::to_string(p));
                            const RefinementHistory h = readRefinementHistoryFile(hp);
                            const label off = static_cast<label>(all.parent.size());
                            for (std::size_t k = 0; k < h.parent.size(); ++k) {
                                all.parent.push_back(h.parent[k] >= 0 ? h.parent[k] + off : h.parent[k]);
                                std::vector<label> add = h.added[k];
                                for (label& x : add)
                                    if (x >= 0) x += off;
                                all.added.push_back(std::move(add));
                            }
                            if (!h.visible.empty() && h.visible.size() != addr.size())
                                io::refuse(tool, "refinementHistory of processor " + std::to_string(p) +
                                                     " not sized to its mesh (a stale hexRef8 file)");
                            for (std::size_t i = 0; i < h.visible.size(); ++i)
                                all.visible[static_cast<std::size_t>(addr[i])] =
                                    h.visible[i] >= 0 ? h.visible[i] + off : h.visible[i];
                        }
                        std::vector<label> identity(all.visible.size());
                        for (std::size_t c = 0; c < identity.size(); ++c) identity[c] = static_cast<label>(c);
                        std::string txt = io::fileHeader("refinementHistory", loc, "refinementHistory", wo);
                        txt += refinementHistoryText(cloneRefinementHistory(all, identity, tool), wo.binary);
                        io::writeFileContents((fs::path(meshDir) / "refinementHistory").string(),
                                              txt + io::fileFooter(), false);
                    }
                }
                for (int p = 0; p < nProcs; ++p) {
                    const std::size_t up = static_cast<std::size_t>(p);
                    const fs::path d = procMeshDir(p);
                    writeLabelList(d / "pointProcAddressing", "labelList", "pointProcAddressing", loc, R.pointAddr[up],
                                   wo);
                    writeLabelList(d / "faceProcAddressing", "labelList", "faceProcAddressing", loc, R.faceAddr[up],
                                   wo);
                    writeLabelList(d / "cellProcAddressing", "labelList", "cellProcAddressing", loc, R.cellAddr[up],
                                   wo);
                }
            }
            extras = io::MeshExtras();
            mesh = io::readPolyMesh(completeMeshDir(), &extras);
            for (const io::PatchInfo& pi : extras.patches)
                if (pi.type.rfind("nonConformal", 0) == 0 || pi.nonConformalAsAMI) {
                    if (!f13) io::refuse(tool, "OpenFOAM 13 non-conformal couples (patch " + pi.name + ")");
                    ncMesh = true;
                }
            for (int p = 0; p < nProcs; ++p) {
                const std::string d = procMeshDir(p);
                procs[p] = Proc();
                procs[p].mesh = io::readPolyMesh(d, &procs[p].extras, false);
                for (const io::PatchInfo& pi : procs[p].extras.patches)
                    if ((pi.type.rfind("nonConformal", 0) == 0 || pi.nonConformalAsAMI) && !ncMesh)
                        io::refuse(tool, "OpenFOAM 13 non-conformal couples (patch " + pi.name + ")");
                for (const io::PatchInfo& pi : procs[p].extras.patches) {
                    label r = -1;
                    if (pi.type == "nonConformalProcessorCyclic") {
                        const std::string rn = pi.dict.get<std::string>("referPatch");
                        for (std::size_t k = 0; k < mesh.patches.size(); ++k)
                            if (mesh.patches[k].name == rn) r = static_cast<label>(k);
                        if (r < 0) throw std::runtime_error(d + ": unknown referPatch " + rn);
                    }
                    procs[p].refer.push_back(r);
                }
                procs[p].cellAddr = io::readSetLabels(d + "/cellProcAddressing");
                procs[p].faceAddr = io::readSetLabels(d + "/faceProcAddressing");
                procs[p].pointAddr = io::readSetLabels(d + "/pointProcAddressing");
                if (fs::exists(d + "/boundaryProcAddressing")) {
                    procs[p].patchAddr = io::readSetLabels(d + "/boundaryProcAddressing");
                } else {
                    // OpenFOAM 13 writes no boundaryProcAddressing: a processor
                    // mesh has the original patches first, in their order.
                    for (std::size_t q = 0; q < procs[p].mesh.patches.size(); ++q) {
                        const std::string& t = procs[p].mesh.patches[q].type;
                        const std::string& pt = procs[p].extras.patches[q].type;
                        procs[p].patchAddr.push_back(t == "processor" || t == "processorCyclic" ||
                                                             pt == "nonConformalProcessorCyclic"
                                                         ? -1
                                                         : static_cast<label>(q));
                    }
                }
            }
        };
        const bool of13 = io::foundationDialect() && !hooks;
        // OpenFOAM v2412's reconstructPar (log, sections, field order).
        const bool esi24r = !io::foundationDialect() && io::esiVersion() >= 2412 && !hooks;
        // Coded patch field libraries each processor's Time has loaded.
        std::map<int, std::set<std::string>> codedSeen;
        // v2412: processor meshes only at a time (decomposePar of a mesh in
        // 0/polyMesh, PDRMesh's baffles): the earliest of them.
        if (esi24r && !io::fileExists(procMeshDir(0) + "/faces") && !io::fileExists(procMeshDir(0) + "/faces.gz")) {
            for (const auto& ti : io::listTimes(procDir(0).string()))
                if (io::fileExists((procDir(0) / ti.name / rdir / "polyMesh/faces").string())) {
                    meshInst = ti.name;
                    break;
                }
        }
        if (!of13) readMeshes();
        if (of13) {
            if (a.noFields) std::cout << "Skipping reconstructing fields\n\n";
            if (a.noLagrangian) std::cout << "Skipping reconstructing lagrangian positions and fields\n\n";
            if (a.noSets) std::cout << "Skipping reconstructing cellSets, faceSets and pointSets\n\n";
            std::cout << "Create time\n\n";
            of13UserTimeLog(a.caseDir, nProcs);
        }
        const io::ControlDict control = io::readControlDict(a.caseDir);
        const std::vector<std::string> libNames = !io::foundationDialect() && !hooks
                                                      ? controlDictLibNames(root, a.caseDir)
                                                      : std::vector<std::string>();
        if (esi24r) {
            // (The case's Time, then one per processor, each reading the
            // controlDict: Time::readDict's reports.)
            std::cout << "Create time\n\n";
            printOptimisationSwitches(control, tool);
            if (a.noLagrangian) std::cout << "Skipping reconstructing lagrangian positions/fields\n\n";
            if (!a.region.empty()) std::cout << "Using region: " << a.region << "\n\n";
            for (int p = 0; p < nProcs; ++p) printOptimisationSwitches(control, tool);
        } else if (!of13) {
            if (a.noLagrangian) std::cout << "Skipping reconstructing lagrangian positions and fields\n\n";
            std::cout << "Reconstructing fields for mesh region0\n";
        }
        // (DebugSwitches pointBoundaryMesh: v2412 reports each point mesh
        // it builds from a pointMesh/boundary file.)
        bool pointBoundaryDebug = false;
        if (const io::Dictionary* ds = control.dict.findDict("DebugSwitches"))
            pointBoundaryDebug = ds->found("pointBoundaryMesh") && ds->get<label>("pointBoundaryMesh") != 0;
        auto printPointBoundary = [&](const fs::path& dir) {
            const fs::path pmb = dir / "constant" / rdir / "polyMesh" / "pointMesh" / "boundary";
            if (!io::fileExists(pmb.string()))
                io::refuse(tool, "DebugSwitches pointBoundaryMesh without a pointMesh/boundary file");
            const std::string head =
                "pointBoundaryMesh::pointBoundaryMesh(const IOobject&, const "
                "pointMesh&, const polyBoundaryMesh&): ";
            std::cout
                << head << "Constructing from boundary file \""
                << (fs::path("constant") / rdir / "polyMesh" / "pointMesh" / "boundary").lexically_normal().string()
                << "\"\n"
                << head << "constructed pointBoundaryMesh:\n";
            std::istringstream bs(io::readFileContents(pmb.string()));
            std::string pn;
            int index = 0;
            for (std::string line; std::getline(bs, line);) {
                if (line.size() > 4 && line.compare(0, 4, "    ") == 0 && line[4] != ' ' &&
                    line.find_first_of(" ;({}", 4) == std::string::npos) {
                    pn = line.substr(4);
                } else if (!pn.empty() && line.rfind("        type ", 0) == 0) {
                    std::string ty = line.substr(13);
                    ty.erase(0, ty.find_first_not_of(' '));
                    if (!ty.empty() && ty.back() == ';') ty.pop_back();
                    std::cout << "    index:" << index++ << " patch:" << pn << " type:" << ty << "\n";
                    pn.clear();
                }
            }
        };
        bool completePointMeshShown = false;
        io::WriteOptions opts = control.writeOptions();
        // OpenFOAM 13 writes the complete mesh (domainDecomposition::
        // writeComplete) at each time before the fields, raising the
        // default precision to at least 10 for everything after.
        if (of13 && opts.precision > 0)
            opts.precision = std::max(opts.precision, io::foundationVersion() >= 14 ? 11 : 10);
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
        if (of13) {
            // timeSelector::select: 0/ is dropped unless -withZero (-noZero
            // wins), after -latestTime and -time picked theirs.
            if (a.latest || !a.time.empty()) {
                std::vector<std::string> keep;
                for (const std::string& t : times)
                    if (std::stod(t) != 0 || (a.withZero && !a.noZero)) keep.push_back(t);
                times = keep;
            }
            if (a.constant) io::refuse(tool, "-constant (OpenFOAM 13 time selection with constant/)");
            // OpenFOAM 13 selects constant/ when no time is selected
            // (timeSelector::select0), so its "No times selected" never
            // fires.
            if (times.empty()) {
                // (OpenFOAM 14: no space before the colon)
                std::cout << (io::foundationVersion() >= 14 ? "--> FOAM Warning: " : "--> FOAM Warning : ")
                          << "\n    From function static Foam::instantList "
                             "Foam::timeSelector::select0(Foam::Time&, const Foam::argList&)\n    in file "
                             "db/Time/timeSelector.C at line 269\n    No time specified or available, "
                             "selecting 'constant'\n";
                times.push_back("constant");
            }
            if (a.newTimes) {
                std::vector<std::string> keep;
                for (const std::string& t : times)
                    if (a.existingTimes ? !a.existingTimes->count(t) : !fs::is_directory(root / t, ec))
                        keep.push_back(t);
                times = keep;
                if (times.empty()) {
                    std::cout << "All times already reconstructed\n\nEnd\n\n";
                    return 0;
                }
            }
            // The processors' mesh at the first time: a later one when their
            // topology changed (meshToMesh swaps write processor meshes).
            if (!times.empty() && times.front() != "constant") meshInst = procFacesInstance(times.front());
            rebuild = needsRebuild();
            // (-cellProc writes the decomposition only with a reconstructed
            // mesh; the complete mesh exists here, so it writes nothing.)
            readMeshes();
        }
        if (esi24r) {
            if (times.empty()) io::refuse(tool, "no times selected (OpenFOAM v2412 warns and stops)");
            std::cout << "\n\nReconstructing fields\nregion=" << (a.region.empty() ? "region0" : a.region) << "\n\n";
            // DebugSwitches pointBoundaryMesh: each processor's point mesh,
            // read from its pointMesh/boundary, is reported as it is built.
            if (pointBoundaryDebug)
                for (int p = 0; p < nProcs; ++p) printPointBoundary(procDir(p));
            if (a.newTimes && a.region.empty() && std::all_of(times.begin(), times.end(), [&](const std::string& t) {
                    return fs::is_directory(root / t, ec);
                })) {
                std::cout << "Skipping region region0 since already have all times\n\n\nEnd\n\n";
                return 0;
            }
        } else if (times.empty()) {
            std::cout << "No times selected\n";
        }
        // (v2412 readUpdate: the points and faces instances of a mesh, from
        // the start time on; 0 unchanged, 1 points moved, 2 topology.)
        using MeshInst = std::pair<std::string, std::string>;
        auto instanceAt = [&](const fs::path& dir, const char* file, double tv) {
            std::string best = "constant";
            double bv = -1e300;
            for (const auto& e : fs::directory_iterator(dir, ec)) {
                if (!e.is_directory(ec)) continue;
                const std::string n = e.path().filename().string();
                char* end = nullptr;
                const double v = std::strtod(n.c_str(), &end);
                if (n.empty() || *end || v > tv + 1e-12 * std::max(1.0, std::abs(tv)) || v <= bv) continue;
                const fs::path f = dir / n / rdir / "polyMesh" / file;
                if (!fs::exists(f, ec) && !fs::exists(f.string() + ".gz", ec)) continue;
                bv = v;
                best = n;
            }
            return best;
        };
        auto readUpdate = [&](const fs::path& dir, MeshInst& cur, double tv) {
            const MeshInst now{instanceAt(dir, "points", tv), instanceAt(dir, "faces", tv)};
            const int st = now.second != cur.second ? 2 : now.first != cur.first ? 1 : 0;
            cur = now;
            return st;
        };
        MeshInst rootInst;
        std::vector<MeshInst> procInst(static_cast<std::size_t>(nProcs));
        if (esi24r) {
            const double t0 = startTimeOf(control, a.caseDir).value;
            rootInst = {instanceAt(root, "points", t0), instanceAt(root, "faces", t0)};
            for (int p = 0; p < nProcs; ++p) {
                const fs::path pd = procDir(p);
                procInst[static_cast<std::size_t>(p)] = {instanceAt(pd, "points", t0), instanceAt(pd, "faces", t0)};
            }
        }
        // v2412 (hexRef8Data): the processors' refinement data at a time
        // (cellLevel, pointLevel, level0Edge, refinementHistory, each read
        // where processor 0 has it), combined through the processor
        // addressing and written with the complete mesh. Read twice (once
        // with the sets, once on its own), as v2412 does.
        auto reconstructHexRef8Data = [&](const std::string& t) {
            const char* names[] = {"cellLevel", "pointLevel", "level0Edge", "refinementHistory"};
            bool has[4] = {false, false, false, false};
            for (int h = 0; h < 4; ++h) {
                int n = 0;
                for (int p = 0; p < nProcs; ++p)
                    n += io::fileExists((procDir(p) / t / rdir / "polyMesh" / names[h]).string()) ? 1 : 0;
                if (n != 0 && n != nProcs)
                    io::refuse(tool, std::string("processor refinement data (") + names[h] + ") at time " + t +
                                         " on some processors only");
                has[h] = n == nProcs;
            }
            if (!has[0] && !has[1] && !has[2] && !has[3]) return;
            for (int pass = 0; pass < (a.noSets ? 1 : 2); ++pass)
                for (int p = 0; p < nProcs; ++p)
                    for (int h = 0; h < 4; ++h)
                        if (has[h]) std::cout << "Reading hexRef8 data : " << names[h] << "\n";
            const fs::path out = root / t / rdir / "polyMesh";
            const std::string loc = (fs::path(t) / rdir / "polyMesh").generic_string();
            fs::create_directories(out, ec);
            auto writeLevels = [&](const char* name, std::size_t n, bool points) {
                std::vector<label> level(n, 0);
                for (int p = 0; p < nProcs; ++p) {
                    const std::size_t up = static_cast<std::size_t>(p);
                    const std::vector<label> lv =
                        io::readSetLabels((procDir(p) / t / rdir / "polyMesh" / name).string());
                    const std::vector<label>& addr = points ? procs[up].pointAddr : procs[up].cellAddr;
                    if (lv.size() != addr.size())
                        throw std::runtime_error("processor" + std::to_string(p) + "/" + t + "/polyMesh/" + name +
                                                 ": wrong size");
                    for (std::size_t i = 0; i < lv.size(); ++i) level[static_cast<std::size_t>(addr[i])] = lv[i];
                }
                std::string txt = io::fileHeader("labelList", loc, name, opts);
                appendFoamLabelList(txt, level, opts.binary);
                io::writeFileContents((out / name).string(), txt + io::fileFooter(), false);
            };
            if (has[0]) writeLevels("cellLevel", static_cast<std::size_t>(mesh.nCells), false);
            if (has[1]) writeLevels("pointLevel", mesh.points.size(), true);
            if (has[2]) {
                const std::string src = io::readFileContents((p0 / t / rdir / "polyMesh/level0Edge").string());
                std::smatch m;
                if (!std::regex_search(src, m, std::regex(R"(\bvalue\s+([^;\s]+)\s*;)")))
                    throw std::runtime_error("processor0/" + t + "/polyMesh/level0Edge: no value");
                std::ostringstream ls;
                ls.precision(opts.precision > 0 ? opts.precision : 6);
                ls << io::fileHeader("uniformDimensionedScalarField", loc, "level0Edge", opts)
                   << "dimensions      [0 1 0 0 0 0 0];\nvalue           " << std::stod(m[1].str()) << ";\n\n"
                   << io::fileFooter();
                io::writeFileContents((out / "level0Edge").string(), ls.str(), false);
            }
            if (has[3]) {
                // refinementHistory(io, cellMaps, refs): the processor
                // histories one after the other, then compacted as written.
                RefinementHistory all;
                all.visible.assign(static_cast<std::size_t>(mesh.nCells), -1);
                for (int p = 0; p < nProcs; ++p) {
                    const std::size_t up = static_cast<std::size_t>(p);
                    const RefinementHistory h =
                        readRefinementHistoryFile((procDir(p) / t / rdir / "polyMesh/refinementHistory").string());
                    const label off = static_cast<label>(all.parent.size());
                    for (std::size_t k = 0; k < h.parent.size(); ++k) {
                        all.parent.push_back(h.parent[k] >= 0 ? h.parent[k] + off : h.parent[k]);
                        std::vector<label> add = h.added[k];
                        for (label& x : add)
                            if (x >= 0) x += off;
                        all.added.push_back(std::move(add));
                    }
                    if (!h.visible.empty() && h.visible.size() != procs[up].cellAddr.size())
                        throw std::runtime_error("processor" + std::to_string(p) + "/" + t +
                                                 "/polyMesh/refinementHistory: wrong number of visible cells");
                    for (std::size_t i = 0; i < h.visible.size(); ++i)
                        all.visible[static_cast<std::size_t>(procs[up].cellAddr[i])] =
                            h.visible[i] >= 0 ? h.visible[i] + off : h.visible[i];
                }
                std::vector<label> identity(all.visible.size());
                for (std::size_t c = 0; c < identity.size(); ++c) identity[c] = static_cast<label>(c);
                io::WriteOptions ho = opts;
                std::string txt = io::fileHeader("refinementHistory", loc, "refinementHistory", ho);
                txt += refinementHistoryText(cloneRefinementHistory(all, identity, tool), opts.binary);
                io::writeFileContents((out / "refinementHistory").string(), txt + io::fileFooter(), false);
            }
        };
        bool groupsWarned = false;
        if (ncMesh) {
            // (The processor meshes' stitchers look the patch groups up as
            // the meshes are read.)
            groupsWarned = true;
            for (const auto& pr : procs) patchGroupWarnings(pr.extras.patches);
        }
        // Non-conformal finite volume faces at a time: per processor patch
        // the complete patch face of each (domainDecomposition::
        // reconstructNonConformal*Addressing), and the complete poly faces.
        std::vector<std::vector<std::vector<label>>> ncAddr;
        std::vector<std::vector<label>> ncComplete;
        auto ncSetUp = [&](const std::string& t) {
            ncAddr.assign(static_cast<std::size_t>(nProcs), {});
            ncComplete.assign(mesh.patches.size(), {});
            std::vector<std::vector<std::vector<label>>> pf(static_cast<std::size_t>(nProcs));
            // A processor's polyFaces of a region at t (or its latest earlier instance).
            auto polyFacesFile = [&](int p, const fs::path& rd) {
                const fs::path pdir = procDir(p);
                fs::path file = pdir / t / rd / "fvMesh/polyFaces";
                if (!io::fileExists(file.string())) {
                    file = pdir / "constant" / rd / "fvMesh/polyFaces";
                    for (const auto& ti : io::listTimes(pdir.string()))
                        if (ti.value < std::stod(t) &&
                            io::fileExists((pdir / ti.name / rd / "fvMesh/polyFaces").string()))
                            file = pdir / ti.name / rd / "fvMesh/polyFaces";
                }
                if (!io::fileExists(file.string())) throw std::runtime_error("missing " + file.string());
                return file;
            };
            std::vector<std::map<std::string, std::vector<label>>> offsets(static_cast<std::size_t>(nProcs));
            for (int p = 0; p < nProcs; ++p) {
                const fs::path file = polyFacesFile(p, rdir);
                offsets[static_cast<std::size_t>(p)] = readMappedProcOffsets(file.string());
                const auto byName = readNonConformalPolyFaces(file.string());
                const Proc& pr = procs[p];
                pf[p].resize(pr.mesh.patches.size());
                ncAddr[p].resize(pr.mesh.patches.size());
                for (std::size_t q = 0; q < pr.mesh.patches.size(); ++q)
                    if (auto it = byName.find(pr.mesh.patches[q].name); it != byName.end()) pf[p][q] = it->second;
            }
            auto complete = [&](int p, label procFace) {
                const label g = procs[p].faceAddr[static_cast<std::size_t>(procFace)];
                return (g < 0 ? -g : g) - 1;
            };
            for (std::size_t c = 0; c < mesh.patches.size(); ++c) {
                const std::string& ct = extras.patches[c].type;
                if (ct == "nonConformalCyclic") {
                    label nbr = -1;
                    const std::string nn = extras.patches[c].dict.get<std::string>("neighbourPatch");
                    for (std::size_t k = 0; k < mesh.patches.size(); ++k)
                        if (mesh.patches[k].name == nn) nbr = static_cast<label>(k);
                    if (nbr < 0) throw std::runtime_error("patch " + mesh.patches[c].name + ": unknown neighbourPatch");
                    if (static_cast<label>(c) > nbr) continue;
                    // Processor pairs and their patches on both sides.
                    std::map<std::pair<int, int>, std::pair<label, label>> pairs;
                    auto patchOf = [&](int p, int other, label cp) -> label {
                        const Proc& pr = procs[p];
                        for (std::size_t q = 0; q < pr.mesh.patches.size(); ++q) {
                            if (p == other && pr.patchAddr[q] == cp && pr.refer[q] < 0) return static_cast<label>(q);
                            if (p != other && pr.refer[q] == cp &&
                                pr.extras.patches[q].dict.get<int>("neighbProcNo") == other)
                                return static_cast<label>(q);
                        }
                        return -1;
                    };
                    for (int a2 = 0; a2 < nProcs; ++a2)
                        for (int b2 = 0; b2 < nProcs; ++b2) {
                            const label qa = patchOf(a2, b2, static_cast<label>(c));
                            if (qa < 0) continue;
                            const label qb = patchOf(b2, a2, nbr);
                            if (qb < 0) throw std::runtime_error("no partner interface for " + mesh.patches[c].name);
                            pairs[{a2, b2}] = {qa, qb};
                        }
                    std::map<std::pair<int, int>, std::size_t> counter;
                    for (const auto& [k, v] : pairs) counter[k] = 0;
                    for (label n = 0;; ++n) {
                        std::pair<label, label> best{std::numeric_limits<label>::max(),
                                                     std::numeric_limits<label>::max()};
                        std::pair<int, int> bestPair{-1, -1};
                        for (const auto& [k, v] : pairs) {
                            const std::size_t i = counter[k];
                            const auto& la = pf[k.first][v.first];
                            const auto& lb = pf[k.second][v.second];
                            if (i >= la.size()) continue;
                            if (i >= lb.size()) throw std::runtime_error("non-conformal faces of different sizes");
                            const std::pair<label, label> fp{complete(k.first, la[i]), complete(k.second, lb[i])};
                            if (fp < best) {
                                best = fp;
                                bestPair = k;
                            }
                        }
                        if (bestPair.first < 0) break;
                        const auto& v = pairs[bestPair];
                        ncAddr[bestPair.first][v.first].push_back(n);
                        ncAddr[bestPair.second][v.second].push_back(n);
                        ncComplete[c].push_back(best.first);
                        ncComplete[nbr].push_back(best.second);
                        ++counter[bestPair];
                    }
                } else if (ct == "nonConformalMappedWall") {
                    // reconstructNonConformalMappedWallAddressing: each
                    // processor's faces in blocks by the neighbour region's
                    // processor; the complete faces in the order of their
                    // (face, neighbour face) pairs, the neighbour's first on the
                    // side that is not the owner.
                    const io::Dictionary& cd = extras.patches[c].dict;
                    const std::string nr = cd.get<std::string>("neighbourRegion");
                    const std::string np = cd.get<std::string>("neighbourPatch");
                    const std::string region = a.region.empty() ? std::string("region0") : a.region;
                    const bool owner = cd.found("owner") ? cd.get<bool>("owner")
                                       : region != nr    ? region < nr
                                                         : mesh.patches[c].name < np;
                    const std::string& name = mesh.patches[c].name;
                    std::vector<std::vector<label>> own(static_cast<std::size_t>(nProcs)),
                        nbr(static_cast<std::size_t>(nProcs)), ownOff(static_cast<std::size_t>(nProcs)),
                        nbrOff(static_cast<std::size_t>(nProcs));
                    std::vector<label> ownQ(static_cast<std::size_t>(nProcs), -1);
                    for (int p = 0; p < nProcs; ++p) {
                        const auto ps = static_cast<std::size_t>(p);
                        const Proc& pr = procs[ps];
                        for (std::size_t q = 0; q < pr.mesh.patches.size(); ++q)
                            if (pr.patchAddr[q] == static_cast<label>(c) && pr.refer[q] < 0)
                                ownQ[ps] = static_cast<label>(q);
                        if (ownQ[ps] < 0)
                            throw std::runtime_error("processor" + std::to_string(p) + ": no patch " + name);
                        for (const label f : pf[ps][static_cast<std::size_t>(ownQ[ps])])
                            own[ps].push_back(complete(p, f));
                        auto it = offsets[ps].find(name);
                        if (it == offsets[ps].end() || static_cast<int>(it->second.size()) != nProcs)
                            throw std::runtime_error("processor" + std::to_string(p) + ": patch " + name +
                                                     ": no procOffsets");
                        ownOff[ps] = it->second;
                        ownOff[ps].push_back(static_cast<label>(own[ps].size()));
                        // The neighbour region on this processor.
                        const fs::path nfile = polyFacesFile(p, fs::path(nr));
                        const auto nOff = readMappedProcOffsets(nfile.string());
                        const auto nFaces = readNonConformalPolyFaces(nfile.string());
                        const auto ni = nOff.find(np);
                        const auto nf = nFaces.find(np);
                        if (ni == nOff.end() || nf == nFaces.end() || static_cast<int>(ni->second.size()) != nProcs)
                            throw std::runtime_error(nfile.string() + ": no poly faces or procOffsets for " + np);
                        // (The neighbour's processor mesh at t: a later instance
                        // when its topology changed.)
                        std::string ninst = "constant";
                        {
                            double bv = -1e300;
                            const double tv = std::stod(t);
                            for (const auto& ti : io::listTimes(procDir(p).string()))
                                if (ti.value <= tv + 1e-12 * std::max(1.0, std::abs(tv)) && ti.value > bv &&
                                    io::fileExists(
                                        (procDir(p) / ti.name / nr / "polyMesh/faceProcAddressing").string()))
                                    ninst = ti.name, bv = ti.value;
                        }
                        const std::vector<label> nfa =
                            io::readSetLabels((procDir(p) / ninst / nr / "polyMesh/faceProcAddressing").string());
                        for (const label f : nf->second) {
                            if (f < 0 || f >= static_cast<label>(nfa.size()))
                                throw std::runtime_error(nfile.string() + ": face out of range");
                            nbr[ps].push_back(std::abs(nfa[static_cast<std::size_t>(f)]) - 1);
                        }
                        nbrOff[ps] = ni->second;
                        nbrOff[ps].push_back(static_cast<label>(nbr[ps].size()));
                    }
                    std::vector<std::vector<std::size_t>> counter(
                        static_cast<std::size_t>(nProcs),
                        std::vector<std::size_t>(static_cast<std::size_t>(nProcs), 0));
                    for (label n = 0;; ++n) {
                        std::pair<label, label> best{std::numeric_limits<label>::max(),
                                                     std::numeric_limits<label>::max()};
                        int bp = -1, bn = -1;
                        for (int p = 0; p < nProcs; ++p)
                            for (int q = 0; q < nProcs; ++q) {
                                const auto ps = static_cast<std::size_t>(p), qs = static_cast<std::size_t>(q);
                                const std::size_t i = counter[ps][qs];
                                if (static_cast<label>(i) >= ownOff[ps][qs + 1] - ownOff[ps][qs]) continue;
                                const std::size_t oi = static_cast<std::size_t>(ownOff[ps][qs]) + i;
                                const std::size_t ni = static_cast<std::size_t>(nbrOff[qs][ps]) + i;
                                if (ni >= nbr[qs].size()) throw std::runtime_error("patch " + name + ": blocks differ");
                                const std::pair<label, label> fp =
                                    owner ? std::pair{own[ps][oi], nbr[qs][ni]} : std::pair{nbr[qs][ni], own[ps][oi]};
                                if (fp < best) best = fp, bp = p, bn = q;
                            }
                        if (bp < 0) break;
                        const auto bps = static_cast<std::size_t>(bp), bns = static_cast<std::size_t>(bn);
                        const std::size_t slot = static_cast<std::size_t>(ownOff[bps][bns]) + counter[bps][bns];
                        auto& addr = ncAddr[bps][static_cast<std::size_t>(ownQ[bps])];
                        if (addr.size() < own[bps].size()) addr.resize(own[bps].size(), -1);
                        addr[slot] = n;
                        ncComplete[c].push_back(own[bps][slot]);
                        ++counter[bps][bns];
                    }
                } else if (ct == "nonConformalError") {
                    std::vector<std::size_t> counter(static_cast<std::size_t>(nProcs), 0);
                    for (label n = 0;; ++n) {
                        label best = std::numeric_limits<label>::max();
                        int bp = -1;
                        for (int p = 0; p < nProcs; ++p) {
                            const auto& l = pf[p][c];
                            if (counter[p] >= l.size()) continue;
                            const label f = complete(p, l[counter[p]]);
                            if (f < best) best = f, bp = p;
                        }
                        if (bp < 0) break;
                        ncAddr[bp][c].push_back(n);
                        ncComplete[c].push_back(best);
                        ++counter[bp];
                    }
                }
            }
        };
        // The whole mesh's tets, for the reconstructed clouds' positions.
        std::unique_ptr<MeshGeometry> trackGeo;
        std::unique_ptr<lagrangian::TrackMesh> track;
        // Processor meshes written to time directories (redistributePar
        // between processor counts): the mesh each processor has at a time
        // (its addressing into the undecomposed mesh).
        std::map<std::string, std::unique_ptr<Proc>> instances;
        bool splitAmiActive = false;  // procs hold this time's split-AMI meshes (below)
        auto procAtTime = [&](int p, const std::string& t) -> const Proc& {
            if (splitAmiActive) return procs[static_cast<std::size_t>(p)];
            const std::string inst = io::meshInstanceDir(procDir(p).string(), "", t);
            if (fs::path(inst).parent_path().filename() == "constant") return procs[static_cast<std::size_t>(p)];
            // (OpenFOAM 13: the meshes read at the latest topology change,
            // which have no boundaryProcAddressing.)
            if (of13 && meshInst != "constant" && fs::path(inst).parent_path().filename() == meshInst)
                return procs[static_cast<std::size_t>(p)];
            auto it = instances.find(inst);
            if (it == instances.end()) {
                auto pr = std::make_unique<Proc>();
                pr->mesh = io::readPolyMesh(inst, &pr->extras, false);
                pr->cellAddr = io::readSetLabels(inst + "/cellProcAddressing");
                pr->faceAddr = io::readSetLabels(inst + "/faceProcAddressing");
                pr->pointAddr = io::readSetLabels(inst + "/pointProcAddressing");
                if (fs::exists(inst + "/boundaryProcAddressing")) {
                    pr->patchAddr = io::readSetLabels(inst + "/boundaryProcAddressing");
                } else {
                    // OpenFOAM 13 writes no boundaryProcAddressing (a mesh it
                    // swapped in with meshToMesh): the original patches come
                    // first, in their order.
                    for (std::size_t q = 0; q < pr->mesh.patches.size(); ++q) {
                        const std::string& t = pr->mesh.patches[q].type;
                        const std::string& pt = pr->extras.patches[q].type;
                        pr->patchAddr.push_back(t == "processor" || t == "processorCyclic" ||
                                                        pt == "nonConformalProcessorCyclic"
                                                    ? -1
                                                    : static_cast<label>(q));
                    }
                }
                it = instances.emplace(inst, std::move(pr)).first;
            }
            return *it->second;
        };
        // v2412 dynamicMotionSolverFvMeshAMI: processor meshes whose cyclicAMI
        // faces were split (createAMIFaces) at a time. The cells and points
        // are the decomposed ones; the split faces are put together as a
        // serial run splits them (the originals, then each original's copies
        // in its order), and this time's fields reconstruct onto that mesh.
        std::unique_ptr<PolyMesh> baseMesh;
        std::vector<PolyMesh> baseProcMeshes;
        std::vector<io::MeshExtras> baseProcExtras;
        std::vector<std::vector<label>> baseFaceAddr;
        auto restoreSplitAmi = [&]() {
            if (!baseMesh) return;
            splitAmiActive = false;
            mesh = std::move(*baseMesh);
            baseMesh.reset();
            for (int p = 0; p < nProcs; ++p) {
                procs[p].mesh = std::move(baseProcMeshes[static_cast<std::size_t>(p)]);
                procs[p].extras = std::move(baseProcExtras[static_cast<std::size_t>(p)]);
                procs[p].faceAddr = std::move(baseFaceAddr[static_cast<std::size_t>(p)]);
            }
        };
        auto splitAmiTime = [&](const std::string& t, const fs::path& tdir) -> bool {
            std::vector<PolyMesh> pm(static_cast<std::size_t>(nProcs));
            std::vector<io::MeshExtras> pe(static_cast<std::size_t>(nProcs));
            {
                struct Toggle {
                    Toggle() { io::setReadSplitAmiFaces(true); }
                    ~Toggle() { io::setReadSplitAmiFaces(false); }
                } toggle;
                for (int p = 0; p < nProcs; ++p) {
                    const std::string d = (procDir(p) / t / rdir / "polyMesh").string();
                    if (!io::fileExists(d + "/faces")) return false;
                    pm[p] = io::readPolyMesh(d, &pe[p], false);
                }
            }
            bool anySplit = false;
            for (int p = 0; p < nProcs; ++p) {
                const PolyMesh& o = procs[p].mesh;
                const PolyMesh& n = pm[p];
                if (n.nCells != o.nCells || n.points.size() != o.points.size() ||
                    n.patches.size() != o.patches.size() || n.nInternalFaces() != o.nInternalFaces())
                    return false;
                for (std::size_t k = 0; k < n.patches.size(); ++k) {
                    const bool split = n.patches[k].coupling.amiSplitRead;
                    anySplit = anySplit || split;
                    if (split ? n.patches[k].size < o.patches[k].size : n.patches[k].size != o.patches[k].size)
                        return false;
                }
            }
            if (!anySplit) return false;
            const label nGlobalPatches = static_cast<label>(mesh.patches.size());
            // Per processor face: the old local face it copies, and for a
            // copy (a split patch's face past the originals) which copy of
            // its original it is (1, 2, ...).
            std::vector<std::vector<label>> oldFace(static_cast<std::size_t>(nProcs));
            std::vector<std::vector<label>> copyNo(static_cast<std::size_t>(nProcs));
            // Per global split patch face: its number of copies.
            std::vector<std::vector<label>> nCopies(static_cast<std::size_t>(nGlobalPatches));
            for (label k = 0; k < nGlobalPatches; ++k)
                nCopies[static_cast<std::size_t>(k)].assign(
                    static_cast<std::size_t>(mesh.patches[static_cast<std::size_t>(k)].size), 0);
            for (int p = 0; p < nProcs; ++p) {
                const PolyMesh& o = procs[p].mesh;
                const PolyMesh& n = pm[p];
                std::vector<label>& of = oldFace[static_cast<std::size_t>(p)];
                std::vector<label>& cn = copyNo[static_cast<std::size_t>(p)];
                of.assign(static_cast<std::size_t>(n.nFaces()), -1);
                cn.assign(static_cast<std::size_t>(n.nFaces()), 0);
                for (label f = 0; f < n.nInternalFaces(); ++f) of[static_cast<std::size_t>(f)] = f;
                for (std::size_t k = 0; k < n.patches.size(); ++k) {
                    const Patch& np = n.patches[k];
                    const Patch& op = o.patches[k];
                    std::map<std::vector<label>, label> byVertices;
                    std::vector<label> seen(static_cast<std::size_t>(op.size), 0);
                    for (label i = 0; i < np.size; ++i) {
                        const label f = np.start + i;
                        if (i < op.size) {
                            of[static_cast<std::size_t>(f)] = op.start + i;
                            if (np.coupling.amiSplitRead) {
                                const label* v = n.face(f);
                                byVertices.emplace(std::vector<label>(v, v + n.faceSize(f)), i);
                            }
                            continue;
                        }
                        const label* v = n.face(f);
                        const auto it = byVertices.find(std::vector<label>(v, v + n.faceSize(f)));
                        if (it == byVertices.end() || n.owner[f] != n.owner[np.start + it->second])
                            throw std::runtime_error("processor" + std::to_string(p) + "/" + t +
                                                     "/polyMesh: split face " + std::to_string(i) + " of " + np.name +
                                                     " copies no original face");
                        of[static_cast<std::size_t>(f)] = op.start + it->second;
                        cn[static_cast<std::size_t>(f)] = ++seen[static_cast<std::size_t>(it->second)];
                        // Its global original (split patches are no processor
                        // patches: their faces are this processor's own).
                        const label pk = procs[p].patchAddr.empty() ? static_cast<label>(k) : procs[p].patchAddr[k];
                        const label gf =
                            std::abs(procs[p].faceAddr[static_cast<std::size_t>(op.start + it->second)]) - 1;
                        const Patch& gp = mesh.patches[static_cast<std::size_t>(pk)];
                        label& c = nCopies[static_cast<std::size_t>(pk)][static_cast<std::size_t>(gf - gp.start)];
                        c = std::max(c, cn[static_cast<std::size_t>(f)]);
                    }
                }
            }
            // The complete mesh: the faces of the undecomposed mesh with each
            // split patch's copies after its originals.
            PolyMesh g;
            g.nCells = mesh.nCells;
            g.points.assign(mesh.points.size(), Vec3{});
            for (int p = 0; p < nProcs; ++p)
                for (std::size_t i = 0; i < pm[p].points.size(); ++i)
                    g.points[static_cast<std::size_t>(procs[p].pointAddr[i])] = pm[p].points[i];
            g.faceOffsets.push_back(0);
            auto addFace = [&](label f) {
                const label* v = mesh.face(f);
                g.faceVertices.insert(g.faceVertices.end(), v, v + mesh.faceSize(f));
                g.faceOffsets.push_back(static_cast<label>(g.faceVertices.size()));
                g.owner.push_back(mesh.owner[f]);
            };
            for (label f = 0; f < mesh.nInternalFaces(); ++f) addFace(f);
            g.neighbour = mesh.neighbour;
            std::vector<label> newIndex(static_cast<std::size_t>(mesh.nFaces()), -1);  // old global -> new
            // Per split patch and original face: the new index of its first copy.
            std::vector<std::vector<label>> firstCopy(static_cast<std::size_t>(nGlobalPatches));
            for (label f = 0; f < mesh.nInternalFaces(); ++f) newIndex[static_cast<std::size_t>(f)] = f;
            label nSrcSplit = -1;
            for (label k = 0; k < nGlobalPatches; ++k) {
                Patch q = mesh.patches[static_cast<std::size_t>(k)];
                const label start = g.nFaces();
                for (label i = 0; i < q.size; ++i) {
                    newIndex[static_cast<std::size_t>(q.start + i)] = g.nFaces();
                    addFace(q.start + i);
                }
                const std::vector<label>& nc = nCopies[static_cast<std::size_t>(k)];
                bool split = false;
                for (int p = 0; p < nProcs && !split; ++p) {
                    for (std::size_t lk = 0; lk < pm[p].patches.size(); ++lk) {
                        const label pk = procs[p].patchAddr.empty() ? static_cast<label>(lk) : procs[p].patchAddr[lk];
                        if (pk == k && pm[p].patches[lk].coupling.amiSplitRead) split = true;
                    }
                }
                std::vector<label>& fc = firstCopy[static_cast<std::size_t>(k)];
                fc.assign(static_cast<std::size_t>(q.size), -1);
                for (label i = 0; i < q.size; ++i) {
                    fc[static_cast<std::size_t>(i)] = g.nFaces();
                    for (label c = 0; c < nc[static_cast<std::size_t>(i)]; ++c) addFace(q.start + i);
                }
                if (split) {
                    // v2412 cyclicAMIPolyPatch::write: the owner side's
                    // original source and target sizes, 0 on the other.
                    const Patch* nb = nullptr;
                    for (const Patch& r : mesh.patches)
                        if (r.name == q.coupling.neighbourPatch) nb = &r;
                    const bool owner = nb && nb > &mesh.patches[static_cast<std::size_t>(k)];
                    q.coupling.amiSplitRead = true;
                    q.coupling.amiSrcSize = owner ? q.size : 0;
                    q.coupling.amiTgtSize = owner && nb ? nb->size : 0;
                    nSrcSplit = std::max(nSrcSplit, k);
                }
                q.start = start;
                q.size = g.nFaces() - start;
                g.patches.push_back(std::move(q));
            }
            (void)nSrcSplit;
            // The processors' new addressing (1-based, negative where the
            // processor sees the face from the neighbour side).
            std::vector<std::vector<label>> faceAddr(static_cast<std::size_t>(nProcs));
            for (int p = 0; p < nProcs; ++p) {
                const PolyMesh& n = pm[p];
                std::vector<label>& fa = faceAddr[static_cast<std::size_t>(p)];
                fa.resize(static_cast<std::size_t>(n.nFaces()));
                for (label f = 0; f < n.nFaces(); ++f) {
                    const label o = oldFace[static_cast<std::size_t>(p)][static_cast<std::size_t>(f)];
                    const label v = procs[p].faceAddr[static_cast<std::size_t>(o)];
                    const label gf = std::abs(v) - 1;
                    const label c = copyNo[static_cast<std::size_t>(p)][static_cast<std::size_t>(f)];
                    label nf = newIndex[static_cast<std::size_t>(gf)];
                    if (c > 0) {
                        label pk = -1;
                        for (label k = 0; k < nGlobalPatches; ++k) {
                            const Patch& gp = mesh.patches[static_cast<std::size_t>(k)];
                            if (gf >= gp.start && gf < gp.start + gp.size) pk = k;
                        }
                        const Patch& gp = mesh.patches[static_cast<std::size_t>(pk)];
                        nf = firstCopy[static_cast<std::size_t>(pk)][static_cast<std::size_t>(gf - gp.start)] + c - 1;
                    }
                    fa[static_cast<std::size_t>(f)] = v < 0 ? -(nf + 1) : nf + 1;
                }
            }
            baseMesh = std::make_unique<PolyMesh>(std::move(mesh));
            baseProcMeshes.resize(static_cast<std::size_t>(nProcs));
            baseProcExtras.resize(static_cast<std::size_t>(nProcs));
            baseFaceAddr.resize(static_cast<std::size_t>(nProcs));
            for (int p = 0; p < nProcs; ++p) {
                baseProcMeshes[static_cast<std::size_t>(p)] = std::move(procs[p].mesh);
                baseProcExtras[static_cast<std::size_t>(p)] = std::move(procs[p].extras);
                baseFaceAddr[static_cast<std::size_t>(p)] = std::move(procs[p].faceAddr);
                procs[p].mesh = std::move(pm[p]);
                procs[p].extras = std::move(pe[p]);
                procs[p].faceAddr = std::move(faceAddr[static_cast<std::size_t>(p)]);
            }
            mesh = std::move(g);
            splitAmiActive = true;
            io::WriteOptions mo = opts;
            fs::create_directories(tdir / "polyMesh", ec);
            io::writePolyMesh(mesh, (tdir / "polyMesh").string(), mo, &extras, t + rsuf + "/polyMesh");
            return true;
        };
        for (const std::string& t : times) {
            restoreSplitAmi();
            if (a.newTimes && (a.existingTimes ? a.existingTimes->count(t) > 0 : fs::is_directory(root / t, ec))) {
                if (esi24r) std::cout << "Skipping time " << t << "\n\n";
                continue;
            }
            std::cout << (of13     ? "Time = " + t + (t == "constant" ? "" : of13TimeUnit(a.caseDir)) + "\n\n"
                          : esi24r ? "Time = " + t + "\n\n"
                                   : "\nTime = " + t + "\n\n");
            const fs::path tdir = a.region.empty() ? root / t : root / t / rdir;
            const fs::path pt = a.region.empty() ? p0 / t : p0 / t / rdir;
            setFunction1Time(t == "constant" ? 0.0 : std::stod(t));
            if (esi24r) {
                // polyMesh::readUpdate of the case's mesh and of the processor
                // meshes (points/faces instance changes); v2412 warns when
                // they differ and the processors' points did not move.
                const double tv = std::stod(t);
                const int meshStat = readUpdate(root, rootInst, tv);
                int procStat = 0;
                for (int p = 0; p < nProcs; ++p)
                    procStat = std::max(procStat, readUpdate(procDir(p), procInst[static_cast<std::size_t>(p)], tv));
                if (procStat != 1 && meshStat != procStat)
                    std::cout << "--> FOAM Warning : \n    From int main(int, char**)\n    in file reconstructPar.C at "
                                 "line 369\n    readUpdate for the reconstructed mesh:"
                              << meshStat << "\nreadUpdate for the processor meshes  :" << procStat
                              << "\nThese should be equal or your addressing might be incorrect. Please check your "
                                 "time directories for any mesh directories.\n";
            }
            // The complete mesh's points at this time when it moved (for the
            // clouds' positions).
            std::vector<Vec3> movedPoints;
            // (v1912: processor meshes with their own faces at this time,
            // e.g. written by redistributePar, are read as they are, as before
            // the moved-points rule; only moved points are reconstructed.)
            if (t != "constant" && (of13 || esi24r || !io::fileExists((pt / "polyMesh/faces").string()))) {
                // A moving mesh: the processors' points at this time
                // (domainDecomposition::reconstructPoints, writeComplete).
                bool moved = true;
                for (int p = 0; p < nProcs && moved; ++p)
                    moved = io::fileExists((procDir(p) / t / rdir / "polyMesh/points").string());
                bool splitAmi = false, topoChanged = false;
                if (io::fileExists((pt / "polyMesh/faces").string())) splitAmi = esi24r && splitAmiTime(t, tdir);
                if (!splitAmi && io::fileExists((pt / "polyMesh/faces").string()) && t != meshInst) {
                    // v2412 after reconstructParMesh (a refining mesh): the
                    // complete mesh and the processor addressing at this time.
                    bool addressed = esi24r && io::fileExists((tdir / "polyMesh/faces").string());
                    for (int p = 0; p < nProcs && addressed; ++p)
                        for (const char* f : {"cellProcAddressing", "faceProcAddressing", "pointProcAddressing",
                                              "boundaryProcAddressing"})
                            addressed = addressed && io::fileExists((procDir(p) / t / rdir / "polyMesh" / f).string());
                    if (addressed) {
                        meshInst = t;
                        readMeshes();
                        topoChanged = true;
                    } else if (!of13) {
                        io::refuse(tool, "processor meshes with a changed topology at time " + t +
                                             (esi24r ? " without the reconstructed mesh and processor addressing "
                                                       "(run reconstructParMesh first)"
                                                     : ""));
                    } else {
                        // domainDecomposition::readUpdateReconstruct: the meshes at
                        // this time, the complete one rebuilt from the processors'.
                        meshInst = t;
                        rebuild = needsRebuild();
                        readMeshes();
                        instances.clear();
                        track.reset();
                        trackGeo.reset();
                    }
                }
                if (moved && !splitAmi && !topoChanged) {
                    std::vector<Vec3> pts(static_cast<std::size_t>(mesh.nPoints()));
                    for (int p = 0; p < nProcs; ++p) {
                        const auto pp = io::readPoints((procDir(p) / t / rdir / "polyMesh/points").string());
                        if (pp.size() != procs[p].pointAddr.size())
                            throw std::runtime_error("processor" + std::to_string(p) + "/" + t +
                                                     "/polyMesh/points: wrong number of points");
                        for (std::size_t i = 0; i < pp.size(); ++i) pts[procs[p].pointAddr[i]] = pp[i];
                    }
                    io::WriteOptions po = opts;
                    // (v2412 writes them at writePrecision, not the 10 digits
                    // of the mesh utilities.)
                    if (esi24r) po.pointsMinPrecision = 0;
                    io::writePoints(pts, (tdir / "polyMesh").string(), t + rsuf + "/polyMesh", po);
                    movedPoints = std::move(pts);
                    // v2412, v1912: moving the complete mesh (fvMesh::movePoints in
                    // readUpdate) creates its meshPhi, written uniform 0 at
                    // this time unless the processors have one (reconstructed
                    // over it).
                    // (v1912 too.)
                    if (!of13 && !io::fileExists((pt / "meshPhi").string()) &&
                        !io::fileExists((pt / "meshPhi.gz").string())) {
                        static const std::set<std::string> constraint = {
                            "cyclic",   "cyclicAMI",     "cyclicACMI", "cyclicSlip", "nonuniformTransformCyclic",
                            "symmetry", "symmetryPlane", "wedge"};
                        std::string body =
                            "dimensions      [0 3 -1 0 0 0 0];\n\ninternalField   uniform 0;\n\n"
                            "boundaryField\n{\n";
                        for (const Patch& pp : mesh.patches) {
                            body += "    " + pp.name + "\n    {\n";
                            if (pp.type == "empty") {
                                body += "        type            empty;\n";
                            } else {
                                const std::string ty = constraint.count(pp.type) ? pp.type : "calculated";
                                body += "        type            " + ty + ";\n        value           uniform 0;\n";
                            }
                            body += "    }\n";
                        }
                        body += "}\n";
                        io::writeFileContents(
                            (tdir / "meshPhi").string(),
                            io::fileHeader("surfaceScalarField", t + rsuf, "meshPhi", opts) + body + io::fileFooter(),
                            false);
                    }
                }
            }
            if (ncMesh) {
                ncSetUp(t);
                if (io::fileExists((pt / "fvMesh/polyFaces").string())) {
                    std::vector<PolyFacesPatch> pfp;
                    for (std::size_t c = 0; c < mesh.patches.size(); ++c)
                        pfp.push_back({mesh.patches[c].name, extras.patches[c].type, &ncComplete[c]});
                    fs::create_directories(tdir / "fvMesh", ec);
                    io::writeFileContents((tdir / "fvMesh/polyFaces").string(),
                                          polyFacesText(pfp, t + rsuf + "/fvMesh", opts), opts.compress);
                }
            }
            // (OpenFOAM 13 makes the time directory with its first field.)
            if (!of13) fs::create_directories(tdir, ec);
            const auto procFields = fieldsIn(pt, true);
            // v1912: as listed; OpenFOAM 13: class by class in
            // IOobjectList::lookupClass order, with section headers.
            std::vector<std::pair<std::string, std::string>> ordered(procFields.begin(), procFields.end());
            bool pointHeader = false;
            std::string lastClass;
            if (of13) {
                // (Lagrangian clouds are reconstructed after the point
                // fields, below.)
                if (!a.noLagrangian && fs::is_directory(pt / "Lagrangian", ec) && !a.region.empty())
                    io::refuse(tool, "Lagrangian fields of a region");
                ordered.clear();
                if (!a.noFields) {
                    const std::vector<std::string> objects = foamHeadedFiles(pt);
                    std::map<std::string, std::string> plain;
                    for (const auto& [name, cls] : procFields)
                        if (!(name.size() > 5 && name.compare(name.size() - 5, 5, ".orig") == 0)) plain[name] = cls;
                    for (const std::string& o : objects)
                        if (!plain.count(o) && fs::exists(pt / o, ec)) {
                            const std::string c = fieldClass((pt / o).string());
                            if (c.size() > 10 && c.compare(c.size() - 10, 10, "::Internal") == 0) plain[o] = c;
                        }
                    auto selected = [&](const std::string& n) {
                        return a.fields.empty() || std::find(a.fields.begin(), a.fields.end(), n) != a.fields.end();
                    };
                    // A reconstructor runs when any selected field is there,
                    // then lists each class that has fields (selected or not).
                    auto add = [&](std::initializer_list<const char*> groups) {
                        std::vector<std::pair<std::string, std::string>> all;
                        bool any = false;
                        for (const char* group : groups)
                            for (const std::string& n : foamClassFieldOrder(objects, plain, group)) {
                                all.emplace_back(n, group);
                                any = any || selected(n);
                            }
                        if (any) ordered.insert(ordered.end(), all.begin(), all.end());
                        return any;
                    };
                    std::cout << "Reconstructing FV fields\n";
                    if (!add({"volScalarField::Internal", "volVectorField::Internal",
                              "volSphericalTensorField::Internal", "volSymmTensorField::Internal",
                              "volTensorField::Internal", "volScalarField", "volVectorField", "volSphericalTensorField",
                              "volSymmTensorField", "volTensorField", "surfaceScalarField", "surfaceVectorField",
                              "surfaceSphericalTensorField", "surfaceSymmTensorField", "surfaceTensorField"}))
                        std::cout << "\n    (no FV fields)\n";
                    add({"pointScalarField", "pointVectorField", "pointSphericalTensorField", "pointSymmTensorField",
                         "pointTensorField"});
                }
            }
            std::size_t esiFv = 0, esiPoint = 0;
            std::vector<std::string> esiClouds;
            if (esi24r) {
                // What v2412 reconstructs that is not done here.
                for (int p = 0; p < nProcs; ++p) {
                    const fs::path pm = procDir(p) / t / rdir / "polyMesh";
                    if (fs::is_directory(pm / "sets", ec)) io::refuse(tool, "processor sets at time " + t);
                    for (const char* h : {"cellLevel", "pointLevel", "level0Edge", "refinementHistory"})
                        if (fs::exists(pm / (std::string(h) + ".gz"), ec))
                            io::refuse(tool,
                                       std::string("compressed processor refinement data (") + h + ") at time " + t);
                    const fs::path lag = procDir(p) / t / rdir / "lagrangian";
                    if (fs::is_directory(lag, ec))
                        for (const auto& e : fs::directory_iterator(lag, ec))
                            if (e.is_directory(ec)) {
                                const std::string cn = e.path().filename().string();
                                if (!a.noLagrangian &&
                                    std::find(esiClouds.begin(), esiClouds.end(), cn) == esiClouds.end())
                                    esiClouds.push_back(cn);
                                if (fs::exists(pm / "points", ec) && movedPoints.empty())
                                    io::refuse(tool, "lagrangian clouds on a moved mesh at time " + t);
                            }
                }
                // v2412 reconstructs the clouds in the order of its
                // HashTable of them (filled from each processor's
                // directory listing), not in directory order.
                {
                    FoamHashOrder order(128);
                    for (const std::string& c : esiClouds) order.insert(c);
                    esiClouds = order.keys();
                }
                if (!rdir.empty() && fs::is_directory(pt / "finite-area", ec))
                    for (const auto& e : fs::directory_iterator(pt / "finite-area", ec))
                        if (e.is_regular_file(ec) && !fieldClass(e.path().string()).empty())
                            io::refuse(tool, "finite-area fields of a region at time " + t);
                // Class by class (Internal, vol, surface; then point), names sorted.
                std::map<std::string, std::string> all(procFields.begin(), procFields.end());
                for (const auto& e : fs::directory_iterator(pt, ec)) {
                    if (!e.is_regular_file(ec)) continue;
                    std::string n = e.path().filename().string();
                    if (n.size() > 3 && n.compare(n.size() - 3, 3, ".gz") == 0) n.resize(n.size() - 3);
                    const std::string c = fieldClass(e.path().string());
                    if (c.size() > 10 && c.compare(c.size() - 10, 10, "::Internal") == 0) all[n] = c;
                }
                static const char* classes[] = {"volScalarField::Internal",
                                                "volVectorField::Internal",
                                                "volSphericalTensorField::Internal",
                                                "volSymmTensorField::Internal",
                                                "volTensorField::Internal",
                                                "volScalarField",
                                                "volVectorField",
                                                "volSphericalTensorField",
                                                "volSymmTensorField",
                                                "volTensorField",
                                                "surfaceScalarField",
                                                "surfaceVectorField",
                                                "surfaceSphericalTensorField",
                                                "surfaceSymmTensorField",
                                                "surfaceTensorField",
                                                "pointScalarField",
                                                "pointVectorField",
                                                "pointSymmTensorField",
                                                "pointSphericalTensorField",
                                                "pointTensorField"};
                ordered.clear();
                for (const char* c : classes)
                    for (const auto& [n, cl] : all)
                        if (cl == c &&
                            (a.fields.empty() || std::find(a.fields.begin(), a.fields.end(), n) != a.fields.end()))
                            ordered.emplace_back(n, cl);
                std::cout << "Reconstructing FV fields\n\n";
            }
            for (const auto& [name, cls] : ordered) {
                if (esi24r) {
                    const bool isPoint = cls.rfind("point", 0) == 0;
                    if (cls != lastClass) {
                        if (!lastClass.empty()) std::cout << "\n";
                        if (isPoint && !pointHeader) {
                            if (esiFv == 0) std::cout << "No FV fields\n\n";
                            std::cout << "Reconstructing point fields\n\n";
                            pointHeader = true;
                            // (The complete mesh's point mesh, built once.)
                            if (pointBoundaryDebug && !completePointMeshShown) {
                                printPointBoundary(root);
                                completePointMeshShown = true;
                            }
                        }
                        lastClass = cls;
                        std::cout << "    Reconstructing " << cls << "s\n\n";
                    }
                    std::cout << "        " << name << "\n";
                    ++(isPoint ? esiPoint : esiFv);
                }
                if (of13 && cls != lastClass) {
                    if (kindOf(cls) == FieldKind::point && !pointHeader) {
                        std::cout << "\nReconstructing point fields\n";
                        pointHeader = true;
                    }
                    lastClass = cls;
                    std::cout << "\n    Reconstructing " << cls << "s\n\n";
                }
                if (!a.fields.empty() && std::find(a.fields.begin(), a.fields.end(), name) == a.fields.end()) continue;
                if (of13) std::cout << "        " << name << "\n";
                if (of13 && !groupsWarned) {
                    // Each processor mesh's first patch-group lookup.
                    groupsWarned = true;
                    for (const auto& pr : procs) patchGroupWarnings(pr.extras.patches);
                }
                if (cls.size() > 10 && cls.compare(cls.size() - 10, 10, "::Internal") == 0) {
                    fs::create_directories(tdir, ec);
                    // A DimensionedField: the processors' cell values.
                    const int nci = io::fieldComponents(cls.substr(0, cls.size() - 10));
                    io::FieldData out;
                    out.internal.assign(static_cast<std::size_t>(mesh.nCells) * nci, 0.0);
                    out.internalUniform = false;
                    for (int p = 0; p < nProcs; ++p) {
                        const std::string path = (procDir(p) / t / rdir / name).string();
                        const io::FieldData f = io::readField(path, nullptr, nullptr, procs[p].mesh.nCells);
                        if (p == 0) {
                            out.name = f.name;
                            out.className = f.className;
                            out.nComponents = f.nComponents;
                            out.dimensions = f.dimensions;
                        }
                        const auto in = f.internalValues(static_cast<std::size_t>(procs[p].mesh.nCells));
                        for (std::size_t i = 0; i < procs[p].cellAddr.size(); ++i)
                            for (int k = 0; k < nci; ++k)
                                out.internal[static_cast<std::size_t>(procs[p].cellAddr[i]) * nci + k] =
                                    in[i * nci + k];
                    }
                    io::writeField((tdir / name).string(), out, t + rsuf, opts);
                    continue;
                }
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
                    // (Non-conformal patches: their finite volume faces.)
                    if (ncMesh)
                        for (std::size_t q = 0; q < sizes.size(); ++q)
                            if (pr.extras.patches[q].type.rfind("nonConformal", 0) == 0)
                                sizes[q] = static_cast<label>(ncAddr[p][q].size());
                    const std::string path = (procDir(p) / t / rdir / name).string();
                    // A processor without cells (redistributed onto more
                    // processors) may have no fields.
                    if (pr.mesh.nCells == 0 && !io::fileExists(path)) continue;
                    if (!io::fileExists(path)) throw std::runtime_error("missing " + path);
                    const long long nv = kind == FieldKind::vol       ? pr.mesh.nCells
                                         : kind == FieldKind::surface ? pr.mesh.nInternalFaces()
                                                                      : pr.mesh.nPoints();
                    const io::FieldData f =
                        io::readField(path, &pr.extras.patches, kind == FieldKind::point ? nullptr : &sizes, nv);
                    if (esi24r) codedPatchLog2412(f, path, p, codedSeen, root, tool);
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
                        if (ncMesh && pr.extras.patches[q].type.rfind("nonConformal", 0) == 0) {
                            // fvFieldReconstructor: the complete patch field cloned
                            // from a processor's, then each processor's values
                            // (nonConformalProcessorCyclic too) mapped in.
                            if (kind == FieldKind::point) continue;
                            const bool through = pr.refer[q] >= 0;
                            const label c = through ? pr.refer[q] : orig;
                            const auto& addr = ncAddr[p][q];
                            auto& dst = pds[c];
                            const std::size_t n = ncComplete[c].size();
                            if (!through && !haveDict[c] && (!addr.empty() || p == nProcs - 1)) {
                                haveDict[c] = true;
                                const bool hadValue = !dst.value.empty();
                                std::vector<double> keep = dst.value;
                                dst.type = src.type;
                                dst.dict = src.dict;
                                // (List entries, as mixed and mapped wall
                                // conditions have: mapped in like the values.)
                                le[c] = listEntries(src.dict, tool);
                                lv[c].clear();
                                for (const auto& e : le[c]) lv[c].push_back(std::vector<double>(n * e.nc, 0.0));
                                dst.hasValue = src.hasValue || hadValue;
                                dst.value = hadValue ? keep : std::vector<double>(dst.hasValue ? n * nc : 0, 0.0);
                            }
                            // (Coupled volume patch fields write no value.)
                            if (through && kind == FieldKind::vol) continue;
                            if (!through && !addr.empty())
                                for (std::size_t e = 0; e < le[c].size(); ++e) {
                                    const int enc = le[c][e].nc;
                                    const std::vector<double> ev =
                                        io::readPatchEntry(src.dict, le[c][e].key, enc, addr.size());
                                    for (std::size_t i = 0; i < addr.size(); ++i)
                                        for (int k = 0; k < enc; ++k)
                                            lv[c][e][static_cast<std::size_t>(addr[i]) * enc + k] = ev[i * enc + k];
                                }
                            if (!src.hasValue || addr.empty()) continue;
                            const auto v = f.patchValues(q, addr.size());
                            if (dst.value.size() < n * nc) dst.value.resize(n * nc, 0.0), dst.hasValue = true;
                            for (std::size_t i = 0; i < addr.size(); ++i)
                                for (int k = 0; k < nc; ++k) dst.value[addr[i] * nc + k] = v[i * nc + k];
                            continue;
                        }
                        if (orig < 0) {
                            // Surface fields: the owner side holds the internal face value.
                            if (kind == FieldKind::surface && pp.type == "processor") {
                                const auto v = f.patchValues(q, static_cast<std::size_t>(pp.size));
                                // OpenFOAM 13 maps both sides, later processors winning, flipping
                                // fluxes (volumetric or mass) seen from the neighbour side.
                                const auto& e = f.dimensions.exponents;
                                const bool flux = nc == 1 && e[2] == -1 && e[3] == 0 && e[4] == 0 && e[5] == 0 &&
                                                  e[6] == 0 && ((e[0] == 0 && e[1] == 3) || (e[0] == 1 && e[1] == 0));
                                for (label i = 0; i < pp.size; ++i) {
                                    const label g = pr.faceAddr[pp.start + i];
                                    if (g > 0)
                                        for (int k = 0; k < nc; ++k) out.internal[(g - 1) * nc + k] = v[i * nc + k];
                                    else if (f13 && g < 0)
                                        for (int k = 0; k < nc; ++k)
                                            out.internal[(-g - 1) * nc + k] = flux ? -v[i * nc + k] : v[i * nc + k];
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
                            // OpenFOAM 13 prghTotalPressure and prghEntrainmentPressure write their rho again
                            // after the value (the file's two entries read as one).
                            if (io::foundationDialect() &&
                                (src.type == "prghTotalPressure" || src.type == "prghEntrainmentPressure") &&
                                src.dict.findEntry("rho", false, false))
                                dst.trailing.set("rho", src.dict.lookupStream("rho"));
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
                    // ConstantField) read on a patch without faces is Zero (v1912
                    // to v2106; read whatever the size from v2112).
                    if ((io::foundationDialect() || hooks || !io::esiSince(2112)) && firstSize[q] == 0 &&
                        pds[q].type == "uniformFixedValue")
                        if (const io::Entry* e = pds[q].dict.findEntry("uniformValue", false, false);
                            e && e->isStream() && !e->stream().empty() && e->stream()[0].isWord("constant")) {
                            io::TokenList z = e->stream();
                            for (io::Token& tk : z)
                                if (tk.isNumber()) tk = io::Token::makeLabel(0);
                            pds[q].dict.set("uniformValue", z);
                        }
                    // (v2412 writes a patch field's list entries with
                    // Field::writeEntry: uniform when every value is the
                    // same, as after the ASCII round trip of a generic one.)
                    for (std::size_t e = 0; e < le[q].size(); ++e)
                        setFieldEntry(pds[q].dict, le[q][e].key, lv[q][e], le[q][e].nc, le[q][e].type, opts, esi24r);
                    // (v2412 genericPatchField: entries as primitiveEntry
                    // writes them; point ones the value too, where it stands.)
                    if (!io::foundationDialect() && !hooks && !pds[q].type.empty() &&
                        libraryPatchType(cls, pds[q].type, libNames) == LibraryPatchType::generic) {
                        if (kind == FieldKind::point) {
                            std::vector<std::string> keys;
                            for (const io::Entry* ce : pds[q].dict.entries()) keys.push_back(ce->keyword());
                            for (const std::string& k : keys) {
                                io::Entry* e = pds[q].dict.findEntry(k, false, false);
                                if (!e || e->isDict() || k == "type" || e->stream().empty() ||
                                    e->stream()[0].isWord("nonuniform"))
                                    continue;
                                e->stream() = primitiveEntryText(e->stream(), opts);
                                if (k == "value") pds[q].valueInPlace = true;
                            }
                        } else {
                            spaceGenericEntries(pds[q], opts);
                        }
                    }
                    if (!io::foundationDialect() && !hooks && io::esiSince(2106))
                        rewriteTableFunction1s2412(pds[q].dict, opts, tool,
                                                   (tdir / name).string() + ": patch " + pds[q].name);
                    if (f13)
                        rewriteTableFunction1s13(pds[q].dict, opts, tool,
                                                 (tdir / name).string() + ": patch " + pds[q].name);
                    // (v2412's coded and expression Function1s keep their
                    // dictionary as read: written as primitive entries.)
                    if (esi24r) {
                        std::vector<std::string> keys;
                        for (const io::Entry* ce : pds[q].dict.entries())
                            if (ce->isDict()) keys.push_back(ce->keyword());
                        for (const std::string& k : keys) {
                            io::Dictionary* sd = pds[q].dict.findDict(k);
                            std::string ty;
                            if (sd && sd->readIfPresent("type", ty) && (ty == "coded" || ty == "expression"))
                                spaceDictEntries(*sd, opts, false);
                        }
                    }
                    // (v2412: the patch field writes as its processor
                    // fields did, the value where they had it; point patch
                    // fields keep the first processor's value entry.)
                    if (kind == FieldKind::point && pds[q].dict.findEntry("value", false, false) &&
                        pds[q].dict.entries().back()->keyword() != "value")
                        pds[q].valueInPlace = true;
                    // (genericFvPatchField::write puts the value last; from
                    // v2012 at least.)
                    if (!io::foundationDialect() && !hooks && io::esiSince(2012) && kind != FieldKind::point && pds[q].hasValue && !pds[q].value.empty() &&
                        pds[q].dict.findEntry("value", false, false) && !pds[q].dict.entries().empty() &&
                        pds[q].dict.entries().back()->keyword() != "value" &&
                        !(!pds[q].type.empty() &&
                          libraryPatchType(cls, pds[q].type, libNames) == LibraryPatchType::generic)) {
                        const std::string vt = cls.find("SphericalTensor") != std::string::npos ? "sphericalTensor"
                                               : nc == 1                                        ? "scalar"
                                               : nc == 3                                        ? "vector"
                                               : nc == 6                                        ? "symmTensor"
                                                                                                : "tensor";
                        pds[q].dict.setText("value", dictFieldText(pds[q].value, nc, vt.c_str(), opts));
                        pds[q].valueInPlace = true;
                    }
                    // (codedFixedValue::write: type, value, name, then the
                    // code entries in codedBase::writeCodeDict's order.)
                    if (esi24r && (pds[q].type == "codedFixedValue" || pds[q].type == "codedMixed")) {
                        if (pds[q].type == "codedMixed")
                            io::refuse(tool, (tdir / name).string() + ": patch " + pds[q].name + ": " + pds[q].type);
                        const io::Dictionary d = pds[q].dict;
                        io::Dictionary rest;
                        const auto copy = [&](const std::string& from, const std::string& to) {
                            const io::Entry* e = d.findEntry(from, false, false);
                            if (!e) return;
                            if (e->isDict())
                                rest.set(to, e->dict());
                            else
                                rest.set(to, e->stream());
                        };
                        copy(d.findEntry("name", false, false) ? "name" : "redirectType", "name");
                        for (const char* k :
                             {"codeContext", "codeInclude", "localCode", "code", "codeOptions", "codeLibs"})
                            copy(k, k);
                        pds[q].dict = io::Dictionary();
                        pds[q].dict.setText("type", pds[q].type);
                        pds[q].valueInPlace = false;
                        pds[q].trailing = rest;
                    }
                    if (pds[q].type.empty()) {
                        pds[q].type = mesh.patches[q].type == "empty" ? "empty" : "calculated";
                        pds[q].dict.setText("type", pds[q].type);
                    }
                    // (OpenFOAM 13 surface fields write a value on patches without faces too.)
                    if (pds[q].type != "empty" && !(f13 && kind == FieldKind::surface))
                        pds[q].hasValue = pds[q].hasValue && !pds[q].value.empty();
                }
                if (f13 && kind == FieldKind::vol && nc == 1) {
                    // OpenFOAM 13's wallCellWallFunctions read with the
                    // processor fields: the value is the cells' values.
                    std::vector<double> cells;
                    for (std::size_t q = 0; q < nPatches; ++q) {
                        const std::string& ty = pds[q].type;
                        if (ty != "epsilonWallFunction" && ty != "epsilonmWallFunction" && ty != "omegaWallFunction")
                            continue;
                        if (cells.empty()) cells = out.internalValues(static_cast<std::size_t>(mesh.nCells));
                        const Patch& mp = mesh.patches[q];
                        pds[q].value.clear();
                        for (label i = 0; i < mp.size; ++i)
                            pds[q].value.push_back(cells[static_cast<std::size_t>(mesh.owner[mp.start + i])]);
                        pds[q].valueUniform = false;
                        pds[q].hasValue = true;
                    }
                }
                out.patches = std::move(pds);
                // v2412 point meshes can hold extra (meshPoint) point patches,
                // listed in polyMesh/pointMesh/boundary after the mesh's own: their
                // patch fields come from the first processor's (as generic ones).
                if (esi24r && kind == FieldKind::point) {
                    const fs::path pmb = fs::path(root) / "constant" / rdir / "polyMesh" / "pointMesh" / "boundary";
                    if (io::fileExists(pmb.string())) {
                        std::set<std::string> own;
                        for (const Patch& mp : mesh.patches) own.insert(mp.name);
                        const io::Dictionary pf = io::readDictionary((procDir(0) / t / rdir / name).string());
                        const io::Dictionary* bf = pf.findDict("boundaryField");
                        std::istringstream bs(io::readFileContents(pmb.string()));
                        for (std::string line; std::getline(bs, line);) {
                            if (line.size() < 5 || line.compare(0, 4, "    ") != 0 || line[4] == ' ') continue;
                            const std::string pn = line.substr(4);
                            if (pn.find_first_of(" ;({}") != std::string::npos || own.count(pn)) continue;
                            const io::Dictionary* pd = bf ? bf->findDict(pn) : nullptr;
                            if (!pd) continue;
                            if (pd->findEntry("value", false, false))
                                io::refuse(tool, (tdir / name).string() + ": point patch " + pn +
                                                     " (a pointMesh/boundary patch) with a value");
                            io::PatchFieldData xp;
                            xp.name = pn;
                            xp.dict = *pd;
                            xp.type = xp.dict.getOrDefault<std::string>("type", "");
                            xp.typeInPlace = true;
                            xp.hasValue = false;
                            std::vector<std::string> keys;
                            for (const io::Entry* ce : xp.dict.entries()) keys.push_back(ce->keyword());
                            for (const std::string& k : keys) {
                                io::Entry* e = xp.dict.findEntry(k, false, false);
                                if (!e || e->isDict() || k == "type" || e->stream().empty()) continue;
                                e->stream() = primitiveEntryText(e->stream(), opts);
                            }
                            out.patches.push_back(std::move(xp));
                        }
                    }
                }
                if (hooks && hooks->field) hooks->field(out, kind, (tdir / name).string(), mesh, extras);
                if (!of13 && !esi24r) std::cout << "    Reconstructing " << cls << " " << name << "\n";
                fs::create_directories(tdir, ec);
                io::writeField((tdir / name).string(), out, t + rsuf, opts);
            }
            // (Also for OpenFOAM 13 cases, whose clouds are in this layout.)
            auto reconstructClouds = [&]() {
                // Clouds (lagrangianReconstructor): the particles of processor
                // 0, 1, ... in turn; cell and tet face mapped to the whole mesh,
                // the tet point reversed where the face's orientation relative
                // to the cell differs (particle::procTetPt); the barycentric
                // coordinates kept. positions is recomputed on the whole mesh.
                // OpenFOAM 13 keeps the barycentric form in positions (no
                // coordinates file) and names the fields by class, in the
                // order of its object table.
                std::set<std::string> clouds;
                for (int p = 0; p < nProcs; ++p)
                    for (const auto& e : fs::directory_iterator(procDir(p) / t / rdir / "lagrangian", ec))
                        if (e.is_directory(ec)) clouds.insert(e.path().filename().string());
                for (const std::string& cloudName : clouds) {
                    // OpenFOAM 13 writes the coordinates as positions
                    // (IOPosition), and no other locations file.
                    auto coordPath = [&](const fs::path& cdir) {
                        const std::string c = (cdir / "coordinates").string(), q = (cdir / "positions").string();
                        if (io::fileExists(c)) return c;
                        if (io::fileExists(q) && cloud::fileClass(q) == "IOPosition") return q;
                        return std::string();
                    };
                    bool any = false, barycentricPositions = false;
                    for (int p = 0; p < nProcs && !any; ++p) {
                        const std::string c = coordPath(procDir(p) / t / rdir / "lagrangian" / cloudName);
                        any = !c.empty();
                        barycentricPositions = any && fs::path(c).filename() == "positions";
                    }
                    if (!any) continue;
                    if (hooks && hooks->skipEmptyClouds) {
                        std::size_t n = 0;
                        for (int p = 0; p < nProcs; ++p) {
                            const std::string cp = (procDir(p) / t / "lagrangian" / cloudName / "coordinates").string();
                            if (io::fileExists(cp)) n += cloud::readList(cp).size();
                        }
                        if (n == 0) continue;
                    }
                    std::cout << "Reconstructing lagrangian fields for cloud " << cloudName << "\n";
                    const std::string loc = t + (a.region.empty() ? "" : "/" + a.region) + "/lagrangian/" + cloudName;
                    const fs::path outDir = tdir / "lagrangian" / cloudName;
                    fs::create_directories(outDir, ec);
                    cloud::ListFile coords;
                    bool haveCoords = false;
                    std::vector<std::string> names;  // other files, in order of first appearance
                    std::map<std::string, cloud::ListFile> joined;
                    for (int p = 0; p < nProcs; ++p) {
                        const fs::path cdir = procDir(p) / t / rdir / "lagrangian" / cloudName;
                        const std::string cpath = coordPath(cdir);
                        if (!cpath.empty()) {
                            cloud::ListFile c = cloud::readList(cpath);
                            if (!haveCoords) {
                                coords = cloud::emptyLike(c);
                                haveCoords = true;
                            }
                            const Proc& pr = procAtTime(p, t);
                            if (hooks && hooks->relocateClouds) {
                                // v2412 parLagrangianDistributor: each
                                // particle's position on the processor mesh,
                                // located again (particle::locate) in the
                                // whole mesh from its cell there.
                                if (!track) {
                                    trackGeo = std::make_unique<MeshGeometry>(computeGeometry(mesh));
                                    track = std::make_unique<lagrangian::TrackMesh>(mesh, *trackGeo);
                                }
                                const MeshGeometry pg = computeGeometry(pr.mesh);
                                const lagrangian::TrackMesh ptrack(pr.mesh, pg);
                                const lagrangian::TrackMeshView pview = ptrack.hostView();
                                const lagrangian::TrackMeshView view = track->hostView();
                                for (std::size_t k = 0; k < c.size(); ++k) {
                                    lagrangian::TrackState st;
                                    st.y = {static_cast<scalar>(c.s[4 * k]), static_cast<scalar>(c.s[4 * k + 1]),
                                            static_cast<scalar>(c.s[4 * k + 2]), static_cast<scalar>(c.s[4 * k + 3])};
                                    st.cell = static_cast<label>(c.l[3 * k]);
                                    st.tetFace = static_cast<label>(c.l[3 * k + 1]);
                                    st.tetPt = static_cast<label>(c.l[3 * k + 2]);
                                    const Vec3 x = lagrangian::position(pview, st);
                                    const lagrangian::TrackState g =
                                        lagrangian::locateFromCellCentre(*track, view, x, pr.cellAddr[st.cell]);
                                    for (int q = 0; q < 4; ++q) coords.s.push_back(g.y[q]);
                                    coords.l.push_back(g.cell);
                                    coords.l.push_back(g.tetFace);
                                    coords.l.push_back(g.tetPt);
                                }
                            } else
                                for (std::size_t k = 0; k < c.size(); ++k) {
                                    const label pc = static_cast<label>(c.l[3 * k]),
                                                pf = static_cast<label>(c.l[3 * k + 1]);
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
                    if (hooks && !hooks->cloudPositionClass.empty()) coords.cls = hooks->cloudPositionClass;
                    if (of13) {
                        coords.object = "positions";
                        cloud::writeList((outDir / "positions").string(), coords, loc, opts);
                        // The fields by class (label, scalar, vector,
                        // sphericalTensor, symmTensor, tensor), each class in
                        // the order of IOobjectList::lookupClass: the cloud's
                        // objects (positions too) on the first processor
                        // that has it, in a 128-bucket table, picked into a
                        // table as large as that list.
                        std::vector<std::string> objects{"positions"};
                        for (int p = 0; p < nProcs; ++p) {
                            const fs::path cdir = procDir(p) / t / rdir / "lagrangian" / cloudName;
                            if (coordPath(cdir).empty()) continue;
                            objects.clear();
                            for (const auto& e : fs::directory_iterator(cdir, ec))
                                if (e.is_regular_file(ec)) objects.push_back(e.path().filename().string());
                            std::sort(objects.begin(), objects.end());
                            break;
                        }
                        utilities::FoamHashOrder all;
                        for (const std::string& o : objects) all.insert(o);
                        // (each Field class followed by its FieldField class:
                        // the collision records, as CompactIOFields)
                        for (const char* cls :
                             {"labelField", "labelFieldField", "scalarField", "scalarFieldField", "vectorField",
                              "vectorFieldField", "sphericalTensorField", "sphericalTensorFieldField",
                              "symmTensorField", "symmTensorFieldField", "tensorField", "tensorFieldField"}) {
                            const bool fieldField = std::string(cls).find("FieldField") != std::string::npos;
                            utilities::FoamHashOrder picked(objects.size());
                            for (const std::string& o : all.keys())
                                if (joined.count(o) && joined[o].cls == cls) picked.insert(o);
                            const std::vector<std::string> ks = picked.keys();
                            if (ks.empty()) continue;
                            const std::string kind = std::string(cls).substr(0, std::string(cls).size() - 5);
                            std::cout << "\n    Reconstructing lagrangian " << kind << "Fields\n\n";
                            for (const std::string& n : ks) {
                                std::cout << "        " << n << "\n";
                                joined[n].uniformForm = !fieldField;
                                cloud::writeList((outDir / n).string(), joined[n], loc, opts);
                            }
                        }
                        std::cout << "\n";
                        continue;
                    }
                    if (barycentricPositions) cloud::writeList((outDir / "positions").string(), coords, loc, opts);
                    if (!barycentricPositions) cloud::writeList((outDir / "coordinates").string(), coords, loc, opts);
                    // positions: the points on the whole mesh, with the cell
                    if (!barycentricPositions) {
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
            };
            if (of13) {
                if (!a.noFields && !pointHeader)
                    std::cout << "\nReconstructing point fields\n\n    (no point fields)\n";
                if (!a.noFields) std::cout << "\n";
                if (!a.noLagrangian && a.region.empty()) {
                    std::vector<fs::path> ptd;
                    std::vector<const std::vector<label>*> ca, fa;
                    for (int p = 0; p < nProcs; ++p) {
                        ptd.push_back(procDir(p) / t);
                        ca.push_back(&procs[p].cellAddr);
                        fa.push_back(&procs[p].faceAddr);
                    }
                    std::vector<std::string> pn;
                    for (const Patch& q : mesh.patches) pn.push_back(q.name);
                    reconstructLagrangian13(ptd, tdir, t, mesh, ca, fa, pn, a.lagrangianFields, opts, tool);
                }
                if (!a.noLagrangian) reconstructClouds();
                // (A region's uniform directory, processor0/<time>/<region>/
                // uniform, is copied into <time>/<region> as the case's is.)
                if (fs::is_directory(pt / "uniform", ec)) {
                    std::cout << "Collecting uniform files\n";
                    // reconstructUniform copies the directory into the time
                    // directory, or as it when there is none yet.
                    const fs::path to = fs::is_directory(tdir, ec) ? tdir / "uniform" : tdir;
                    // (A processor's uniform directory linked to the case's
                    // own is that directory: nothing to copy.)
                    if (!(fs::exists(to, ec) && fs::equivalent(pt / "uniform", to, ec))) copyDir(pt / "uniform", to);
                    std::cout << "\n";
                }
                if (a.rm && t != "constant") {
                    std::cout << "Removing processors time directory\n";
                    for (int p = 0; p < nProcs; ++p) fs::remove_all(procDir(p) / t, ec);
                    std::cout << "\n";
                }
                continue;
            }
            if (!esi24r) {
                // DimensionedFields (vol<Type>Field::Internal): the cell values.
                for (const auto& [name, cls] : internalFieldsIn(p0 / t)) {
                    if (!a.fields.empty() && std::find(a.fields.begin(), a.fields.end(), name) == a.fields.end())
                        continue;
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
                reconstructClouds();
            }
            if (esi24r) {
                if (!lastClass.empty()) std::cout << "\n";
                if (!pointHeader) {
                    if (esiFv == 0) std::cout << "No FV fields\n\n";
                    std::cout << "Reconstructing point fields\n\n";
                }
                if (esiPoint == 0) std::cout << "No point fields\n\n";
                bool cloudDone = false;
                for (const std::string& c : esiClouds) {
                    std::vector<fs::path> dirs;
                    std::vector<const PolyMesh*> pms;
                    std::vector<const std::vector<label>*> ca, fa;
                    for (int p = 0; p < nProcs; ++p) {
                        const std::size_t up = static_cast<std::size_t>(p);
                        dirs.push_back(procDir(p) / t / rdir / "lagrangian" / c);
                        pms.push_back(&procs[up].mesh);
                        ca.push_back(&procs[up].cellAddr);
                        fa.push_back(&procs[up].faceAddr);
                    }
                    // On a moved mesh the positions are those in the moved
                    // complete mesh. (v2412 then also builds the AMIs of the
                    // moved mesh, whose log lines are not written.)
                    std::optional<PolyMesh> moved;
                    if (!movedPoints.empty()) {
                        moved.emplace(mesh);
                        moved->points = movedPoints;
                        for (const Patch& pp : mesh.patches)
                            if (pp.type == "cyclicAMI" || pp.type == "cyclicACMI") {
                                io::notices().approximated(
                                    "constant/polyMesh/boundary", pp.name,
                                    "reconstructPar's AMI log lines for the moved mesh of the cloud reconstruction "
                                    "are not written (the cloud is the same)");
                                break;
                            }
                    }
                    cloudDone |=
                        reconstructCloud2412(c, moved ? *moved : mesh, dirs, pms, ca, fa, tdir / "lagrangian" / c,
                                             (fs::path(t) / rdir / "lagrangian" / c).generic_string(), opts, tool);
                }
                if (!a.noLagrangian && !cloudDone) std::cout << "No lagrangian fields\n\n";
                if (!rdir.empty() || !reconstructFa2412(root, nProcs, t, opts, tool)) std::cout << "No FA fields\n\n";
                reconstructHexRef8Data(t);
                // (The first region of a multi-region case also copies the
                // time's own uniform directory.)
                if ((a.regionOption || a.rootUniform) && fs::is_directory(p0 / t / "uniform", ec))
                    copyDir(p0 / t / "uniform", root / t / "uniform");
            }
            if (fs::is_directory(pt / "uniform", ec)) copyDir(pt / "uniform", tdir / "uniform");
        }
        std::cout << (of13 ? "End\n\n" : esi24r ? "\nEnd\n\n" : "\nEnd\n");
    } catch (const std::exception& e) {
        std::cerr << "--> VelaCFD FATAL ERROR (vela " << tool << "):\n" << e.what() << "\n";
        return dynamic_cast<const io::UnsupportedError*>(&e) ? 2 : 1;
    }
    return 0;
}

// makeFaMesh -parallel (v2412+): faMeshReconstructor's processor area
// meshes and addressing, which are the serial area mesh decomposed as
// decomposePar decomposes it (by the processor meshes' cellProcAddressing),
// and the start time's area fields decomposed with them. The serial area
// mesh is in the case already. Collated cases (processors<N>/) are read
// and written collated.
void redistributeAreaMesh2412(const std::string& caseDir, int nProcs, const std::string& timeName,
                              const io::WriteOptions& opts, int precision, const char* tool) {
    const fs::path root = fs::absolute(caseDir).lexically_normal();
    const PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(root.string()));
    const std::vector<ProcMesh> procs = loadProcMeshes(root, fs::path(), mesh, nProcs, tool);
    std::error_code ec;
    bool fields = false;
    for (const auto& e : fs::directory_iterator(root / timeName / "finite-area", ec)) fields |= e.is_regular_file(ec);
    std::ostringstream quiet;
    std::streambuf* old = std::cout.rdbuf(quiet.rdbuf());
    struct Restore {
        std::streambuf* b;
        ~Restore() { std::cout.rdbuf(b); }
    } restore{old};
    decomposeFaMesh2412(root, mesh, procs, timeName, fields, opts, precision, [] {}, tool, false, true);
}

void setAreaFaceAddressingFromVolume(bool on) { gFaFaceAddrFromVolume = on; }

AreaMeshParallelStats decomposeAreaMeshParallel2412(const std::string& caseDir, const std::string& timeName,
                                                    const io::WriteOptions& opts) {
    const char* tool = "makeFaMesh";
    const fs::path root = fs::absolute(caseDir).lexically_normal();
    std::error_code ec;
    int nProcs = uncollateProcessors(root, tool);
    const bool collated = nProcs > 0;
    if (!collated)
        while (fs::is_directory(root / ("processor" + std::to_string(nProcs)), ec)) ++nProcs;
    if (nProcs == 0) io::refuse(tool, "-parallel without processor directories");
    if (!io::fileExists((root / "processor0/constant/polyMesh/faces").string()))
        io::refuse(tool, "-parallel without processor meshes in constant");
    const PolyMesh mesh = io::readPolyMesh(io::polyMeshDir(root.string()));
    const std::vector<ProcMesh> procs = loadProcMeshes(root, fs::path(), mesh, nProcs, tool);
    AreaMeshParallelStats st;
    // (The area fields, as faFieldDecomposer::fieldsCache reports them:
    // area then edge fields, by type, names sorted.)
    const fs::path fdir = root / timeName / "finite-area";
    static const char* types[] = {"scalar", "vector", "sphericalTensor", "symmTensor", "tensor"};
    std::map<std::string, std::vector<std::string>> byClass;
    for (const auto& e : fs::directory_iterator(fdir, ec)) {
        if (!e.is_regular_file(ec)) continue;
        const std::string head = io::readFileContents(e.path().string()).substr(0, 4096);
        std::smatch m;
        if (std::regex_search(head, m, std::regex(R"(\bclass\s+(\w+)\s*;)")))
            byClass[m[1]].push_back(e.path().filename().string());
    }
    for (const char* kind : {"area", "edge"})
        for (const char* t : types) {
            std::string cls = std::string(kind) + t + "Field";
            cls[std::strlen(kind)] = static_cast<char>(std::toupper(cls[std::strlen(kind)]));
            auto it = byClass.find(cls);
            if (it == byClass.end()) continue;
            std::sort(it->second.begin(), it->second.end());
            st.fields.push_back({t, it->second});
            st.nFields += static_cast<label>(it->second.size());
        }
    {
        // (decomposePar's own report is not makeFaMesh's.)
        std::ostringstream quiet;
        std::streambuf* old = std::cout.rdbuf(quiet.rdbuf());
        struct Restore {
            std::streambuf* b;
            ~Restore() { std::cout.rdbuf(b); }
        } restore{old};
        decomposeFaMesh2412(root, mesh, procs, timeName, st.nFields > 0, opts, 6, [] {}, tool, true);
    }
    // printMeshChecks: sums over the processors' area meshes.
    for (int p = 0; p < nProcs; ++p) {
        const ProcMesh& pm = procs[static_cast<std::size_t>(p)];
        const fs::path d = root / ("processor" + std::to_string(p)) / "constant/finite-area/faMesh";
        const std::vector<label> fl = fa::readFaceLabels((d / "faceLabels").string());
        std::vector<std::vector<label>> faces;
        faces.reserve(fl.size());
        for (label f : fl) faces.emplace_back(pm.mesh.face(f), pm.mesh.face(f) + pm.mesh.faceSize(f));
        const PrimitivePatch pp(faces);
        label procEdges = 0;
        for (const fa::FaPatch& fp : fa::readFaBoundary((d / "faBoundary").string()))
            if (fp.type == "processor") procEdges += static_cast<label>(fp.edgeLabels.size());
        st.nFaces += static_cast<label>(fl.size());
        st.nPoints += static_cast<label>(pp.meshPoints.size());
        st.nEdges += static_cast<label>(pp.edges.size());
        st.nInternalEdges += pp.nInternalEdges;
        st.nProcessorEdges += procEdges;
        st.nBoundaryEdges += static_cast<label>(pp.edges.size()) - pp.nInternalEdges - procEdges;
    }
    if (collated) {
        // Collate the new files only (the rest of processors<N>/ stays as
        // it was): stage them in a scratch root, gather, move in.
        const fs::path stage = root / ".vela-makeFaMesh";
        fs::remove_all(stage, ec);
        for (int p = 0; p < nProcs; ++p) {
            const fs::path pd = root / ("processor" + std::to_string(p));
            for (const fs::path& rel : {fs::path("constant/finite-area"), fs::path(timeName) / "finite-area"}) {
                if (!fs::exists(pd / rel, ec)) continue;
                fs::create_directories((stage / pd.filename() / rel).parent_path());
                fs::rename(pd / rel, stage / pd.filename() / rel);
            }
        }
        collateProcessors2412(stage, nProcs);
        const fs::path from = stage / ("processors" + std::to_string(nProcs));
        const fs::path to = root / ("processors" + std::to_string(nProcs));
        for (auto it = fs::recursive_directory_iterator(from); it != fs::recursive_directory_iterator(); ++it) {
            const fs::path rel = fs::relative(it->path(), from);
            if (it->is_directory()) {
                fs::create_directories(to / rel);
                continue;
            }
            fs::copy_file(it->path(), to / rel, fs::copy_options::overwrite_existing);
        }
        fs::remove_all(stage, ec);
    }
    return st;
}

}  // namespace vela::utilities
