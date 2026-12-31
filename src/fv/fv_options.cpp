// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// fvOptions framework (selection, time limits, the option list) and the
// general sources and constraints: scalar/vectorSemiImplicitSource,
// meanVelocityForce, limitVelocity, velocityDampingConstraint and
// scalar/vectorFixedValueConstraint. The behaviour follows the OpenFOAM v1912
// user documentation and was checked against its solvers (tests/fvOptions).
#include "vela/fv/fv_options.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <limits>
#include <numeric>
#include <ostream>
#include <stdexcept>
#include <type_traits>

#include "../utilities/vol_expr.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/function1.hpp"
#include "vela/fv/mesh_motion.hpp"
#include "vela/fv/overset.hpp"
#include "vela/io/case.hpp"
#include "vela/io/file_handler.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/writer.hpp"
#include "vela/lagrangian/track_mesh.hpp"
#include "vela/mesh/overset.hpp"
#include "vela/io/file_handler.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/utilities/topo_sources.hpp"

namespace fs = std::filesystem;

namespace vela::fv {

std::string OptionsHost::timePath(const std::string& time) const {
    return parallel::active() ? io::fileHandler::processorDir(caseDir, parallel::myRank()) + "/" + time
                              : caseDir + "/" + time;
}

std::string OptionsHost::timeDir(const std::string& time) const {
    return region.empty() ? timePath(time) : timePath(time) + "/" + region;
}

namespace {

std::string fmtNum(const OptionsHost& h, double x) { return h.num ? h.num(x) : std::to_string(x); }

}  // namespace

// ============================================================== helpers

namespace options_detail {

std::string processorCaseDir(const std::string& caseDir) {
    return parallel::active() ? io::fileHandler::processorDir(caseDir, parallel::myRank()) : caseDir;
}

label findCell(const OptionsHost& host, const Vec3& pt) {
    // polyMesh::findCell (CELL_TETS: the octree's findInside), as the
    // particle tracking mesh emulates it: the lowest-numbered cell whose
    // tets hold the point (a point on a face or vertex shared by cells goes
    // to the lowest). The polyMesh's own geometry: the FvMesh numbers the
    // faces of coupled (processor, cyclic) patches differently.
    const PolyMesh& pm = host.polyMesh;
    const MeshGeometry g = computeGeometry(pm);
    const lagrangian::TrackMesh tm(pm, g);
    return tm.findCell(pt, true);
}

namespace {
// Skips "name" and "[dims]" ahead of a dimensioned value.
void skipDimensionedPrefix(io::TokenStream& ts) {
    if (!ts.eof() && ts.peek().isWord()) ts.next();
    if (!ts.eof() && ts.peek().isPunct('[')) io::readDimensions(ts);
}
}  // namespace

Vec3 readDimensionedVector(const io::Dictionary& dict, const std::string& key) {
    io::TokenStream ts(dict.lookupStream(key), dict.path() + "/" + key);
    skipDimensionedPrefix(ts);
    Vec3 v;
    io::readValue(ts, v);
    ts.expectEnd();
    return v;
}

scalar readDimensionedScalar(const io::Dictionary& dict, const std::string& key) {
    io::TokenStream ts(dict.lookupStream(key), dict.path() + "/" + key);
    skipDimensionedPrefix(ts);
    double v = 0;
    io::readValue(ts, v);
    ts.expectEnd();
    return static_cast<scalar>(v);
}

namespace {
Vec3 unit(const Vec3& v, const std::string& what) {
    const scalar m = mag(v);
    if (m < 1e-300) throw std::runtime_error(what + ": zero-length axis");
    return v / m;
}
}  // namespace

void readCoordinateSystem(const io::Dictionary& cs, Vec3& origin, Vec3& e1, Vec3& e2, Vec3& e3) {
    origin = Vec3{};
    cs.readIfPresent("origin", origin);
    std::string csType = "cartesian";
    cs.readIfPresent("type", csType);
    if (csType != "cartesian" && csType != "coordinateSystem")
        io::refuse("coordinateSystem", cs.path() + ": coordinate system type " + csType + " is not supported");
    // The rotation: "rotation" (v1806+), "coordinateRotation" (older) or the
    // axes written directly in the coordinate system dictionary.
    // "rotation <type>;" (a word) keeps the rotation's entries in the
    // coordinate system dictionary itself (OpenFOAM's compact form).
    const io::Dictionary* rd = cs.findDict("rotation");
    if (!rd) rd = cs.findDict("coordinateRotation");
    std::string rType = "axes";
    if (!rd) {
        rd = &cs;
        if (cs.found("rotation"))
            rType = cs.get<std::string>("rotation");
        else if (cs.found("coordinateRotation"))
            rType = cs.get<std::string>("coordinateRotation");
    } else {
        rd->readIfPresent("type", rType);
    }
    if (rType == "axisAngle") {
        // quaternion(axis/|axis|, angle).R(); identity for a zero angle or
        // axis. The local axes are the columns of the rotation.
        const Vec3 axis = rd->get<Vec3>("axis");
        double angle = rd->get<double>("angle");
        if (rd->getOrDefault<bool>("degrees", true)) angle = angle * M_PI / 180.0;  // degToRad
        const double am = std::sqrt(static_cast<double>(dot(axis, axis)));
        if (std::abs(angle) < 1e-300 || am < 1e-15) {
            e1 = {1, 0, 0};
            e2 = {0, 1, 0};
            e3 = {0, 0, 1};
            return;
        }
        const double w = std::cos(0.5 * angle), sh = std::sin(0.5 * angle);
        const double x = sh * (axis.x / am), y = sh * (axis.y / am), z = sh * (axis.z / am);
        const double w2 = w * w, x2 = x * x, y2 = y * y, z2 = z * z;
        const double txy = 2 * x * y, twz = 2 * w * z, txz = 2 * x * z, twy = 2 * w * y, tyz = 2 * y * z,
                     twx = 2 * w * x;
        // Rows (xx xy xz), (yx yy yz), (zx zy zz); e_i is column i.
        const double R[9] = {w2 + x2 - y2 - z2, txy - twz, txz + twy, txy + twz,        w2 - x2 + y2 - z2,
                             tyz - twx,         txz - twy, tyz + twx, w2 - x2 - y2 + z2};
        e1 = Vec3{static_cast<scalar>(R[0]), static_cast<scalar>(R[3]), static_cast<scalar>(R[6])};
        e2 = Vec3{static_cast<scalar>(R[1]), static_cast<scalar>(R[4]), static_cast<scalar>(R[7])};
        e3 = Vec3{static_cast<scalar>(R[2]), static_cast<scalar>(R[5]), static_cast<scalar>(R[8])};
        return;
    }
    if (rType == "none") {  // identity rotation (v1806+)
        e1 = {1, 0, 0};
        e2 = {0, 1, 0};
        e3 = {0, 0, 1};
        return;
    }
    if (rType != "axes" && rType != "axesRotation")
        io::refuse("coordinateSystem",
                   rd->path() + ": rotation type " + rType + " is not supported (axes, axisAngle, none)");
    const bool h1 = rd->found("e1"), h2 = rd->found("e2"), h3 = rd->found("e3");
    if (h1 && h2) {
        e1 = unit(rd->get<Vec3>("e1"), rd->path());
        e3 = unit(cross(e1, rd->get<Vec3>("e2")), rd->path());
        e2 = cross(e3, e1);
    } else if (h2 && h3) {
        e2 = unit(rd->get<Vec3>("e2"), rd->path());
        e1 = unit(cross(e2, rd->get<Vec3>("e3")), rd->path());
        e3 = cross(e1, e2);
    } else if (h3 && h1) {
        e3 = unit(rd->get<Vec3>("e3"), rd->path());
        e2 = unit(cross(e3, rd->get<Vec3>("e1")), rd->path());
        e1 = cross(e2, e3);
    } else if (!h1 && !h2 && !h3 && rd == &cs) {
        e1 = {1, 0, 0};
        e2 = {0, 1, 0};
        e3 = {0, 0, 1};
    } else {
        throw std::runtime_error(rd->path() + ": two of e1, e2, e3 are needed for an axes rotation");
    }
}

}  // namespace options_detail

// ============================================================== selection

struct CellSelection::Geometric {
    struct Step {
        const io::Dictionary* dict = nullptr;
        const io::Dictionary* info = nullptr;  // the source's entries
        std::string action, source;
        std::unique_ptr<SolidBodyMotionFunction> motion;
    };
    const io::Dictionary* selection = nullptr;
    std::vector<Step> steps;
    MeshGeometry geometry;  // the polyMesh's (OpenFOAM's cell centres)
    bool moving = false;
    double time = 0;
};

namespace {
// The moving geometric selections read while one option is built
// (FvOptions::build collects them for the option).
thread_local std::vector<CellSelection*>* movingSelectionsSlot = nullptr;
std::vector<CellSelection*>*& currentMovingSelections() { return movingSelectionsSlot; }
}  // namespace

void CellSelection::read(const io::Dictionary& dict, const OptionsHost& host) {
    mode = dict.get<std::string>("selectionMode");
    const label nc = host.ctx.nCells();
    cells.clear();
    if (mode == "all") {
        host.log << "    - selecting all cells\n";
        cells.resize(nc);
        std::iota(cells.begin(), cells.end(), 0);
    } else if (mode == "cellZone" && !io::foundationDialect() && io::esiVersion() >= 2412 &&
               dict.found("cellZones") && !dict.get<std::vector<std::string>>("cellZones").empty()) {
        // OpenFOAM v2412: a cellZones list wins over cellZone; several zones
        // give the sorted union of their cells, one zone its own order.
        if (const io::Entry* e = dict.findEntry("cellZone")) e->markUsed();
        const auto names = dict.get<std::vector<std::string>>("cellZones");
        std::vector<const io::Zone*> zs;
        for (const std::string& zn : names) {
            if (zn.find_first_of("\"*.()|[]^$") != std::string::npos)
                io::refuse("fvOptions", dict.path() + "/cellZones: zone name pattern " + zn);
            const io::Zone* z = nullptr;
            for (const auto& cz : host.extras.cellZones)
                if (cz.name == zn) z = &cz;
            if (!z) throw std::runtime_error(dict.path() + ": cannot find cellZone " + zn);
            if (std::find(zs.begin(), zs.end(), z) == zs.end()) zs.push_back(z);
        }
        host.log << "    - selecting cells using cellZones (";
        for (std::size_t i = 0; i < names.size(); ++i) host.log << (i ? " " : "") << names[i];
        host.log << ")\n";
        if (zs.size() == 1) {
            cells = zs[0]->labels;
        } else {
            for (const io::Zone* z : zs) cells.insert(cells.end(), z->labels.begin(), z->labels.end());
            std::sort(cells.begin(), cells.end());
            cells.erase(std::unique(cells.begin(), cells.end()), cells.end());
        }
    } else if (mode == "cellZone") {
        const std::string zn = dict.get<std::string>("cellZone");
        host.log << "    - selecting cells using cellZone " << zn << "\n";
        const io::Zone* z = nullptr;
        for (const auto& cz : host.extras.cellZones)
            if (cz.name == zn) z = &cz;
        if (!z) throw std::runtime_error(dict.path() + ": cannot find cellZone " + zn);
        cells = z->labels;
    } else if (mode == "cellSet") {
        const std::string sn = dict.get<std::string>("cellSet");
        host.log << "    - selecting cells using cellSet " << sn << "\n";
        const fs::path p =
            fs::path(io::meshInstanceDir(options_detail::processorCaseDir(host.caseDir), host.region, host.startTime)) /
            "sets" / sn;
        if (!fs::exists(p) && !fs::exists(p.string() + ".gz"))
            throw std::runtime_error(dict.path() + ": cellSet file " + p.string() + " not found");
        cells = io::readSetLabels(p.string());
        std::sort(cells.begin(), cells.end());
    } else if (mode == "points") {
        host.log << "    - selecting cells using points\n";
        const auto pts = dict.get<std::vector<Vec3>>("points");
        std::vector<bool> sel(nc, false);
        for (const Vec3& p : pts) {
            const label c = options_detail::findCell(host, p);
            if (c >= 0) sel[c] = true;
        }
        for (label c = 0; c < nc; ++c)
            if (sel[c]) cells.push_back(c);
    } else if (mode == "geometric") {
        host.log << "    - selecting cells geometrically\n";
        geometric_ = std::make_unique<Geometric>();
        Geometric& g = *geometric_;
        g.selection = &dict.subDict("selection");
        g.geometry = computeGeometry(host.polyMesh);
        for (const io::Entry* e : g.selection->entries()) {
            if (!e->isDict()) continue;
            e->markUsed();
            const io::Dictionary& sd = e->dict();
            Geometric::Step st;
            st.dict = &sd;
            st.action = sd.get<std::string>("action");
            if (st.action == "new") st.action = "use";
            if (st.action != "use" && st.action != "add" && st.action != "subtract" && st.action != "subset" &&
                st.action != "invert" && st.action != "ignore")
                io::refuse("fvOptions", sd.path() + "/action: " + st.action +
                                            " is not supported (use, add, subtract, subset, invert, ignore)");
            if (st.action != "invert" && st.action != "ignore") {
                st.source = sd.get<std::string>("source");
                // OpenFOAM's short source names (box, cylinder, ...).
                if (st.source.size() < 6 || st.source.compare(st.source.size() - 6, 6, "ToCell") != 0)
                    st.source += "ToCell";
                if (utilities::topoSourceKind(st.source) != utilities::SetKind::cell)
                    io::refuse("fvOptions", sd.path() + "/source: " + st.source + " is not a cell source");
                st.info = sd.findDict("sourceInfo") ? &sd.subDict("sourceInfo") : &sd;
                if (st.info->found("solidBodyMotionFunction")) {
                    const std::string fn = st.info->get<std::string>("solidBodyMotionFunction");
                    if (st.source != "boxToCell" && st.source != "rotatedBoxToCell" && st.source != "sphereToCell" &&
                        st.source != "cylinderToCell")
                        io::refuse("fvOptions", sd.path() + ": a moving " + st.source +
                                                    " is not supported (box, rotatedBox, sphere and cylinder "
                                                    "sources can move)");
                    st.motion = SolidBodyMotionFunction::New(fn, *st.info);
                    g.moving = true;
                }
            }
            g.steps.push_back(std::move(st));
        }
        selectGeometric(host);
        g.time = host.time ? host.time() : 0.0;
        if (g.moving && currentMovingSelections()) currentMovingSelections()->push_back(this);
    } else if (mode == "cellType") {
        // The overset stencil may not exist yet: the cells are selected
        // when the option is first used.
        cellType_ = true;
        cellTypeTime_ = std::numeric_limits<double>::quiet_NaN();
        if (currentMovingSelections()) currentMovingSelections()->push_back(this);
    } else {
        io::refuse("fvOptions", dict.path() + ": selectionMode " + mode +
                                    " is not supported (all, cellZone, cellSet, points, geometric, cellType)");
    }
    for (label c : cells)
        if (c < 0 || c >= nc) throw std::runtime_error(dict.path() + ": selected cell index out of range");
    setVolume(host);
    host.log << "    - selected " << cells.size() << " cell(s) with volume " << fmtNum(host, V) << "\n";
}

void CellSelection::setVolume(const OptionsHost& host) {
    const auto& vol = host.ctx.mesh().hostGeometry().cellVolumes;
    double sum = 0;
    for (label c : cells) sum += vol[c];
    V = static_cast<scalar>(sum);
    globalSumInPlace(&V);  // over all processes of a decomposed run
    dev.assign(cells);
}

// OpenFOAM's cellBitSet::select: the steps in order on a cell bit set.
void CellSelection::selectGeometric(const OptionsHost& host) {
    Geometric& g = *geometric_;
    const label nc = host.ctx.nCells();
    std::vector<char> result(static_cast<std::size_t>(nc), 0), sel;
    utilities::TopoContext tc;
    tc.mesh = &host.polyMesh;
    tc.extras = &host.extras;
    tc.geometry = &g.geometry;
    // (decomposed runs: the processor's mesh and fields)
    const std::string pdir = options_detail::processorCaseDir(host.caseDir);
    tc.polyMeshDir = io::meshInstanceDir(pdir, host.region, host.startTime);
    tc.timeDir = host.region.empty() ? pdir + "/" + host.startTime : pdir + "/" + host.startTime + "/" + host.region;
    const double t = host.time ? host.time() : 0.0;
    std::vector<Vec3> moved;
    for (const Geometric::Step& st : g.steps) {
        if (st.action == "ignore") continue;
        if (st.action == "invert") {
            for (char& r : result) r = !r;
            continue;
        }
        tc.cellCentres = nullptr;
        if (st.motion) {
            const RigidTransform tr = st.motion->transformation(t);
            moved.resize(g.geometry.cellCentres.size());
            for (std::size_t c = 0; c < moved.size(); ++c) moved[c] = tr.apply(g.geometry.cellCentres[c]);
            tc.cellCentres = &moved;
        }
        utilities::applyTopoSource(st.source, *st.info, tc, sel);
        if (st.action == "use") {
            result = sel;
        } else if (st.action == "add") {
            for (label c = 0; c < nc; ++c) result[c] = result[c] || sel[c];
        } else if (st.action == "subtract") {
            for (label c = 0; c < nc; ++c) result[c] = result[c] && !sel[c];
        } else {  // subset
            for (label c = 0; c < nc; ++c) result[c] = result[c] && sel[c];
        }
    }
    cells.clear();
    for (label c = 0; c < nc; ++c)
        if (result[c]) cells.push_back(c);
}

// OpenFOAM v2412 cellSetOption smCellType: the overset POROUS cells.
void CellSelection::selectCellType(const OptionsHost& host) {
    if (!host.ctx.overset()) throw std::runtime_error("fvOptions: selectionMode cellType needs an overset mesh");
    const std::vector<label> types = host.ctx.overset()->cellTypes().toHost();
    cells.clear();
    for (label c = 0; c < static_cast<label>(types.size()); ++c)
        if (types[c] == overset::porous) cells.push_back(c);
}

void CellSelection::update(const OptionsHost& host) {
    if (cellType_) {
        // Selected again once per time step (the stencil is recomputed
        // with the mesh update).
        const double t = host.time ? host.time() : 0.0;
        if (t == cellTypeTime_) return;
        cellTypeTime_ = t;
        const scalar V0 = V;
        selectCellType(host);
        setVolume(host);
        if (fmtNum(host, V0) != fmtNum(host, V))
            host.log << "    - selected " << cells.size() << " cell(s) with volume " << fmtNum(host, V) << "\n";
        return;
    }
    if (!geometric_ || !geometric_->moving || !host.time) return;
    const double t = host.time();
    if (t == geometric_->time) return;
    geometric_->time = t;
    const scalar V0 = V;
    selectGeometric(host);
    setVolume(host);
    if (fmtNum(host, V0) != fmtNum(host, V))
        host.log << "    - selected " << cells.size() << " cell(s) with volume " << fmtNum(host, V) << "\n";
}

CellSelection::CellSelection() = default;
CellSelection::~CellSelection() = default;
CellSelection::CellSelection(CellSelection&&) noexcept = default;
CellSelection& CellSelection::operator=(CellSelection&&) noexcept = default;

void CellSelection::readZone(const std::string& zone, const std::string& where, const OptionsHost& host) {
    mode = "cellZone";
    const io::Zone* z = nullptr;
    for (const auto& cz : host.extras.cellZones)
        if (cz.name == zone) z = &cz;
    if (!z) throw std::runtime_error(where + ": cannot find cellZone " + zone);
    cells = z->labels;
    const label nc = host.ctx.nCells();
    for (label c : cells)
        if (c < 0 || c >= nc) throw std::runtime_error(where + ": selected cell index out of range");
    const auto& vol = host.ctx.mesh().hostGeometry().cellVolumes;
    double sum = 0;
    for (label c : cells) sum += vol[c];
    V = static_cast<scalar>(sum);
    globalSumInPlace(&V);  // over all processes of a decomposed run
    dev.assign(cells);
}

// ============================================================== option base

FvOption::FvOption(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
    : name_(std::move(name)), type_(std::move(type)), dict_(&dict), coeffs_(&dict), host_(host) {
    // <type>Coeffs, else the model's own dictionary; OpenFOAM 14
    // (optionalTypeDict) looks for a `<type> { }` sub-dictionary first.
    coeffs_ = &io::modelTypeDict(dict, type_);
    dict.readIfPresent("active", active_);
    // OpenFOAM loads the implementations from `libs`; VelaCFD has its own.
    dict.findEntry("libs");
    if (coeffs_->readIfPresent("timeStart", timeStart_)) duration_ = coeffs_->get<double>("duration");
}

bool FvOption::isActive() const {
    if (!active_) return false;
    if (timeStart_ < 0) return true;
    const double t = host_.time();
    return t >= timeStart_ && t <= timeStart_ + duration_;
}

RadiationOption::RadiationOption(std::string name, std::string type, const io::Dictionary& dict,
                                 const OptionsHost& host)
    : FvOption(std::move(name), std::move(type), dict, host) {
    setFieldNames({"h", "e"});  // thermo.he()
}

void RadiationOption::addSup(fvScalarMatrix& /*eqn*/, label /*fieldi*/) {
    if (!handled)
        io::refuse("fvOptions", name_ + ": the radiation option is supported in reactingFoam and rhoReactingFoam");
}

label FvOption::applyToField(const std::string& field) const {
    for (std::size_t i = 0; i < fieldNames_.size(); ++i)
        if (fieldNames_[i] == field) return static_cast<label>(i);
    if (!host_.solidEnergyName.empty() && field == host_.solidEnergyName)
        for (std::size_t i = 0; i < fieldNames_.size(); ++i)
            if (fieldNames_[i] == "e") return static_cast<label>(i);
    return -1;
}

PhaseLimitStabilization::PhaseLimitStabilization(std::string name, std::string type, const io::Dictionary& dict,
                                                 const OptionsHost& host)
    : FvOption(std::move(name), std::move(type), dict, host),
      field_(coeffs().get<std::string>("field")),
      rate_(coeffs().get<std::string>("rate")),
      residualAlpha_(static_cast<scalar>(coeffs().get<double>("residualAlpha"))) {
    setFieldNames({field_});
}

void FvOption::setFieldNames(std::vector<std::string> names) {
    fieldNames_ = std::move(names);
    applied_.assign(fieldNames_.size(), false);
}

// ============================================================== kernels

namespace {

// RHS += su (explicit, per unit volume) on the selected cells.
template <class T>
void addExplicitKernel(FvMatrix<T>& eqn, const CellSelection& sel, const T su) {
    const FvView v = eqn.context().view();
    const label* cells = sel.dev.data();
    T* src = eqn.source().data();
    parallel_for(
        sel.size(), VELA_LAMBDA(label i) {
            const label c = cells[i];
            src[c] += v.m.V[c] * su;
        });
}

// RHS += su[c] (explicit, per unit volume, one value per cell).
void addExplicitField(FvMatrix<scalar>& eqn, const std::vector<scalar>& su) {
    Array<scalar> d(static_cast<label>(su.size()));
    d.assign(su);
    const FvView v = eqn.context().view();
    const scalar* s = d.data();
    scalar* src = eqn.source().data();
    parallel_for(v.m.nCells, VELA_LAMBDA(label c) { src[c] += v.m.V[c] * s[c]; });
}

// RHS += sp*psi, implicit where sp > 0 (OpenFOAM fvm::SuSp on the
// right-hand side).
template <class T>
// foundation: OpenFOAM 13's - fvm::SuSp(-Sp, psi), implicit for a sink
// (Sp < 0) and explicit for Sp > 0; v1912's fvm::SuSp(Sp, psi) is the reverse.
void addSuSpKernel(FvMatrix<T>& eqn, const CellSelection& sel, const scalar sp, bool foundation = false) {
    const FvView v = eqn.context().view();
    const label* cells = sel.dev.data();
    T* src = eqn.source().data();
    scalar* diag = eqn.ldu().diag().data();
    const T* psi = eqn.psi().internal().data();
    const scalar pos = sp > 0 ? sp : scalar(0), neg = sp < 0 ? sp : scalar(0);
    const scalar spPos = foundation ? neg : pos, spNeg = foundation ? pos : neg;
    parallel_for(
        sel.size(), VELA_LAMBDA(label i) {
            const label c = cells[i];
            diag[c] -= v.m.V[c] * spPos;
            src[c] += (v.m.V[c] * spNeg) * psi[c];
        });
}

template <class T>
void fillMaskKernel(Array<scalar>& mask, Array<T>& value, const CellSelection& sel, const T val) {
    scalar* m = mask.data();
    T* vv = value.data();
    const label* cells = sel.dev.data();
    parallel_for(
        mask.size(), VELA_LAMBDA(label c) {
            m[c] = 0;
            vv[c] = val;
        });
    parallel_for(sel.size(), VELA_LAMBDA(label i) { m[cells[i]] = 1; });
}

// Both return how many values they limited (this processor's).
label limitCellsKernel(Vec3* u, const label* cells, label n, scalar maxSqr) {
    if (n == 0) return 0;
    Array<scalar> flag(n);
    scalar* fl = flag.data();
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const label c = cells[i];
            const scalar m2 = magSqr(u[c]);
            fl[i] = m2 > maxSqr ? scalar(1) : scalar(0);
            if (m2 > maxSqr) u[c] *= std::sqrt(maxSqr / m2);
        });
    const scalar* cf = flag.data();
    return static_cast<label>(parallel_sum<scalar>(n, VELA_LAMBDA(label i) { return cf[i]; }));
}

label limitFacesKernel(Vec3* ub, label b0, label n, scalar maxSqr) {
    if (n == 0) return 0;
    Array<scalar> flag(n);
    scalar* fl = flag.data();
    parallel_for(
        n, VELA_LAMBDA(label k) {
            const scalar m2 = magSqr(ub[b0 + k]);
            fl[k] = m2 > maxSqr ? scalar(1) : scalar(0);
            if (m2 > maxSqr) ub[b0 + k] *= std::sqrt(maxSqr / m2);
        });
    const scalar* cf = flag.data();
    return static_cast<label>(parallel_sum<scalar>(n, VELA_LAMBDA(label i) { return cf[i]; }));
}

label dampKernel(fvVectorMatrix& eqn, const CellSelection& sel, scalar UMax, scalar C) {
    const FvView v = eqn.context().view();
    const label* cells = sel.dev.data();
    scalar* diag = eqn.ldu().diag().data();
    const Vec3* U = eqn.psi().internal().data();
    Array<scalar> flag(sel.size());
    scalar* fl = flag.data();
    parallel_for(
        sel.size(), VELA_LAMBDA(label i) {
            const label c = cells[i];
            const scalar magU = mag(U[c]);
            scalar f = 0;
            if (magU > UMax) {
                const scalar l = ::cbrt(v.m.V[c]);
                diag[c] += C * (l * l) * (magU - UMax);
                f = 1;
            }
            fl[i] = f;
        });
    const scalar* cf = flag.data();
    return static_cast<label>(parallel_sum_global<scalar>(sel.size(), VELA_LAMBDA(label i) { return cf[i]; }));
}

// Volume-weighted sums over the selection of flowDir.U and rAU.
void meanVelocitySums(const FvView v, const CellSelection& sel, const Vec3* U, const scalar* rAU, Vec3 dir,
                      scalar& sumU, scalar& sumR) {
    const label* cells = sel.dev.data();
    sumU = parallel_sum_global<scalar>(
        sel.size(), VELA_LAMBDA(label i) {
            const label c = cells[i];
            return dot(dir, U[c]) * v.m.V[c];
        });
    sumR = parallel_sum_global<scalar>(
        sel.size(), VELA_LAMBDA(label i) {
            const label c = cells[i];
            return rAU[c] * v.m.V[c];
        });
}

// Area-weighted sums over patch faces [start, start + n) of flowDir.U_b.
void patchMeanVelocitySums(const FvView v, label start, label n, const Vec3* Ub, Vec3 dir, scalar& sumU, scalar& sumA) {
    const label b0 = start - v.m.nInternalFaces;
    sumU = parallel_sum_global<scalar>(n, VELA_LAMBDA(label k) { return dot(dir, Ub[b0 + k]) * v.m.magSf[start + k]; });
    sumA = parallel_sum_global<scalar>(n, VELA_LAMBDA(label k) { return v.m.magSf[start + k]; });
}

void meanVelocityCorrectKernel(const CellSelection& sel, Vec3* U, const scalar* rAU, Vec3 dir, scalar dGradP) {
    const label* cells = sel.dev.data();
    parallel_for(
        sel.size(), VELA_LAMBDA(label i) {
            const label c = cells[i];
            U[c] += dir * (rAU[c] * dGradP);
        });
}

void reciprocalKernel(Array<scalar>& a) {
    scalar* p = a.data();
    parallel_for(a.size(), VELA_LAMBDA(label c) { p[c] = scalar(1) / p[c]; });
}

// field[c] = v on the selected cells (the rest keep their value).
template <class T>
void fillSelectedKernel(Array<T>& field, const CellSelection& sel, const T v) {
    const label* cells = sel.dev.data();
    T* f = field.data();
    parallel_for(sel.size(), VELA_LAMBDA(label i) { f[cells[i]] = v; });
}

// ============================================================== options

// scalarSemiImplicitSource / vectorSemiImplicitSource.
template <class T>
class SemiImplicitSource final : public FvOption {
public:
    SemiImplicitSource(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : FvOption(std::move(name), std::move(type), dict, host) {
        sel_.read(coeffs(), host_);
        const io::Dictionary& cd = coeffs();
        const std::string vm = cd.get<std::string>("volumeMode");
        if (vm == "absolute") {
            VDash_ = sel_.V;
        } else if (vm != "specific") {
            throw std::runtime_error(coeffs().path() + "/volumeMode: " + vm + " (absolute or specific)");
        }
        // injectionRateSuSp { field (Su Sp); } (v1912), or OpenFOAM v2412's
        // sources { field (Su Sp); } / sources { field { explicit Su;
        // implicit Sp; } } (constant values).
        const bool v2412 = !cd.findDict("injectionRateSuSp") && cd.findDict("sources");
        // Set by the OpenFOAM Foundation (13) fvModels translation.
        foundation_ = cd.getOrDefault<bool>("foundationSuSp", false);
        const io::Dictionary& inj = coeffs().subDict(v2412 ? "sources" : "injectionRateSuSp");
        std::vector<std::string> names;
        for (const io::Entry* e : inj.entries()) {
            e->markUsed();
            names.push_back(e->keyword());
            if (e->isDict()) {
                if (!v2412) throw std::runtime_error(inj.path() + "/" + e->keyword() + ": (Su Sp) expected");
                const io::Dictionary& fd = e->dict();
                for (const io::Entry* x : fd.entries()) {
                    if (x->keyword() != "explicit" && x->keyword() != "implicit")
                        throw std::runtime_error(fd.path() + "/" + x->keyword() + ": explicit or implicit expected");
                }
                T su{};
                double sp = 0;
                Varying var;
                // A constant, a Function1 of time (v2412 PatchFunction1-style
                // entries), or `type exprField` with an `expression` of the
                // cells (its `variables` and `functions<scalar>`).
                const auto readValue = [&](const char* key, auto& v, bool isExplicit) {
                    const io::Entry* x = fd.findEntry(key);
                    if (!x) return;
                    x->markUsed();
                    using V = std::decay_t<decltype(v)>;
                    if (x->isDict() && x->dict().getOrDefault<std::string>("type", "") == "exprField") {
                        Expr e;
                        e.dict = &x->dict();
                        const io::Entry* xe = x->dict().findEntry("expression");
                        if (!xe) throw std::runtime_error(x->dict().path() + ": no expression");
                        xe->markUsed();
                        const io::TokenList& xt = xe->stream();
                        if (xt.size() != 1 ||
                            !(xt[0].isWord() || xt[0].isString() || xt[0].type == io::Token::Type::Verbatim))
                            throw std::runtime_error(x->dict().path() + "/expression: a string expected");
                        e.text = utilities::expr::expandExpression(xt[0].text, x->dict(), nullptr, 6, "fvOptions");
                        if (x->dict().found("variables"))
                            e.variables = utilities::expr::variableStrings(x->dict(), nullptr, 6, "fvOptions");
                        if (const io::Dictionary* fns = x->dict().findDict("functions<scalar>"))
                            for (const io::Entry* fe : fns->entries()) {
                                fe->markUsed();
                                e.functions.emplace_back(fe->keyword(), Function1<scalar>::New(fe->keyword(), *fns));
                            }
                        if (x->dict().found("functions<vector>"))
                            io::refuse("fvOptions", x->dict().path() + "/functions<vector>");
                        (isExplicit ? var.suExpr : var.spExpr) = std::make_unique<Expr>(std::move(e));
                        return;
                    }
                    const auto isPlain = [&] {
                        if (x->isDict()) return false;
                        io::TokenStream ps(x->stream(), fd.path() + "/" + key);
                        return ps.peek().isNumber() || ps.peek().isPunct('(') || ps.peek().isWord("constant");
                    };
                    if (!isPlain()) {
                        if (!isExplicit)
                            var.spF = Function1<scalar>::New(key, fd);
                        else if constexpr (std::is_same_v<T, SymmTensor>)
                            io::refuse("fvOptions", fd.path() + "/" + key + ": a Function1 of a symmTensor source");
                        else
                            var.suF = Function1<T>::New(key, fd);
                        return;
                    }
                    io::TokenStream vs(x->stream(), fd.path() + "/" + key);
                    if (vs.peek().isWord("constant")) vs.next();
                    if constexpr (std::is_same_v<V, double>)
                        io::readValue(vs, v);
                    else
                        readOne(vs, v);
                    vs.expectEnd();
                };
                readValue("explicit", su, true);
                readValue("implicit", sp, false);
                if constexpr (!std::is_same_v<T, scalar>)
                    if (var.suExpr) io::refuse("fvOptions", fd.path() + "/explicit: exprField of a non-scalar field");
                Su_.push_back(su);
                Sp_.push_back(static_cast<scalar>(sp));
                varying_.push_back(std::move(var));
                continue;
            }
            io::TokenStream ts(e->stream(), inj.path() + "/" + e->keyword());
            ts.expectPunct('(');
            T su{};
            readOne(ts, su);
            double sp = 0;
            io::readValue(ts, sp);
            ts.expectPunct(')');
            ts.expectEnd();
            Su_.push_back(su);
            Sp_.push_back(static_cast<scalar>(sp));
            varying_.emplace_back();
        }
        setFieldNames(std::move(names));
        // OpenFOAM 13 registers the explicit source as <model><field>Su
        // (per unit volume, zero outside the selection) while it assembles
        // it; function objects look it up (moodyChart: gradPUSu).
        if constexpr (std::is_same_v<T, scalar> || std::is_same_v<T, Vec3>) {
            if (const std::string suName = cd.getOrDefault<std::string>("foundationSuName", ""); !suName.empty()) {
                suField_ = std::make_unique<VolField<T>>(host_.ctx, suName, T{}, "calculated");
                host_.ctx.registry().add(*suField_);
            }
        }
    }
    ~SemiImplicitSource() override {
        if (suField_) host_.ctx.registry().remove(suField_->name());
    }

    void apply(FvMatrix<T>& eqn, label fi) {
        const Varying& var = varying_[static_cast<std::size_t>(fi)];
        const double t = host_.time ? host_.time() : 0.0;
        if (var.suExpr) {
            if constexpr (std::is_same_v<T, scalar>) addExplicitField(eqn, evaluate(*var.suExpr, t));
        } else {
            const T su = var.suF ? var.suF->value(t) : Su_[fi];
            // v2412: a Function1 value of magnitude <= ROOTVSMALL adds nothing.
            if (!var.suF || magOf(su) > scalar(1e-150)) addExplicitKernel(eqn, sel_, su / VDash_);
        }
        if (var.spExpr) {
            io::refuse("fvOptions", name_ + ": exprField implicit sources");
        } else {
            const scalar sp = var.spF ? var.spF->value(t) : Sp_[fi];
            if (sp != 0) addSuSpKernel(eqn, sel_, sp / VDash_, foundation_);
        }
        if constexpr (std::is_same_v<T, scalar> || std::is_same_v<T, Vec3>)
            if (suField_) {
                const T su = var.suF ? var.suF->value(t) : Su_[fi];
                fillSelectedKernel(suField_->internal(), sel_, T(su / VDash_));
                // Equation dimensions per volume: momentum (U) is
                // [0 1 -2] incompressible, [1 -2 -2] with a density.
                if (fieldNames()[static_cast<std::size_t>(fi)] == "U")
                    host_.ctx.registry().setModelSource(suField_->name(),
                                                        host_.rho ? std::array<double, 7>{1, -2, -2, 0, 0, 0, 0}
                                                                  : std::array<double, 7>{0, 1, -2, 0, 0, 0, 0});
            }
    }
    void addSup(fvScalarMatrix& eqn, label fi) override {
        if constexpr (std::is_same_v<T, scalar>) apply(eqn, fi);
    }
    void addSup(fvVectorMatrix& eqn, label fi) override {
        if constexpr (std::is_same_v<T, Vec3>) apply(eqn, fi);
    }
    void addSup(FvMatrix<SymmTensor>& eqn, label fi) override {
        if constexpr (std::is_same_v<T, SymmTensor>) apply(eqn, fi);
    }

private:
    static scalar magOf(scalar v) { return std::abs(v); }
    static scalar magOf(const Vec3& v) { return mag(v); }
    static scalar magOf(const SymmTensor& v) {
        return std::sqrt(v.xx * v.xx + 2 * v.xy * v.xy + 2 * v.xz * v.xz + v.yy * v.yy + 2 * v.yz * v.yz + v.zz * v.zz);
    }
    static void readOne(io::TokenStream& ts, SymmTensor& v) { io::readValue(ts, v); }
    static void readOne(io::TokenStream& ts, scalar& v) {
        double d = 0;
        io::readValue(ts, d);
        v = static_cast<scalar>(d);
    }
    static void readOne(io::TokenStream& ts, Vec3& v) { io::readValue(ts, v); }

    struct Expr {
        const io::Dictionary* dict = nullptr;
        std::string text;
        std::vector<std::string> variables;
        std::vector<std::pair<std::string, std::unique_ptr<Function1<scalar>>>> functions;
    };
    struct Varying {
        std::unique_ptr<Function1<T>> suF;
        std::unique_ptr<Function1<scalar>> spF;
        std::unique_ptr<Expr> suExpr, spExpr;
    };
    // The expression on the cells at time t (OpenFOAM's volume expression
    // driver), divided by V' on the selected cells (all cells when the
    // selection is all), zero elsewhere.
    std::vector<scalar> evaluate(const Expr& e, double t) {
        const PolyMesh& pm = host_.polyMesh;
        const MeshGeometry& g = host_.ctx.mesh().hostGeometry();
        std::vector<label> starts;  // FvMesh numbering, as hostGeometry (pm's skip the coupled faces)
        for (const Patch& p : host_.ctx.patches()) starts.push_back(p.start);
        if (faceCentres_.empty())
            for (std::size_t pi = 0; pi < pm.patches.size(); ++pi) {
                const Patch& p = pm.patches[pi];
                std::vector<double> c;
                if (p.type != "empty")
                    for (label i = 0; i < p.size; ++i) {
                        const Vec3& x = g.faceCentres[static_cast<std::size_t>(starts[pi] + i)];
                        c.insert(c.end(), {x.x, x.y, x.z});
                    }
                faceCentres_.push_back(std::move(c));
            }
        utilities::expr::VolContext ec;
        ec.mesh = &pm;
        ec.geom = &g;
        ec.time = t;
        ec.faceCentres = &faceCentres_;
        ec.geomPatchStarts = &starts;
        ec.tool = "fvOptions";
        for (const auto& [n, f] : e.functions) {
            const Function1<scalar>* fp = f.get();
            ec.functions[n] = [fp](double x) { return static_cast<double>(fp->value(x)); };
        }
        utilities::expr::VolDriver driver(ec);
        driver.addVariables(e.variables);
        const utilities::expr::VolValue v = driver.parse(e.text);
        if (v.kind != utilities::expr::Kind::scalar)
            throw std::runtime_error(e.dict->path() + ": the expression is not a scalar field");
        const label nc = host_.ctx.nCells();
        std::vector<scalar> out(static_cast<std::size_t>(nc), scalar(0));
        if (sel_.mode == "all") {
            for (label c = 0; c < nc; ++c) out[c] = static_cast<scalar>(v.cells[c]) / VDash_;
        } else {
            for (label c : sel_.cells) out[c] = static_cast<scalar>(v.cells[c]) / VDash_;
        }
        return out;
    }

    CellSelection sel_;
    scalar VDash_ = 1;
    bool foundation_ = false;
    std::vector<T> Su_;
    std::vector<scalar> Sp_;
    std::vector<Varying> varying_;
    std::vector<std::vector<double>> faceCentres_;
    // OpenFOAM 13's registered <model><field>Su (scalar and vector only).
    std::unique_ptr<VolField<T>> suField_;
};

// scalarFixedValueConstraint / vectorFixedValueConstraint.
template <class T>
class FixedValueConstraint final : public FvOption {
public:
    FixedValueConstraint(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : FvOption(std::move(name), std::move(type), dict, host) {
        sel_.read(coeffs(), host_);
        const io::Dictionary& fv = coeffs().subDict("fieldValues");
        std::vector<std::string> names;
        for (const io::Entry* e : fv.entries()) {
            names.push_back(e->keyword());
            values_.push_back(fv.get<T>(e->keyword()));
        }
        setFieldNames(std::move(names));
        mask_.resize(host.ctx.nCells());
        value_.resize(host.ctx.nCells());
    }

    void apply(FvMatrix<T>& eqn, label fi) {
        fillMaskKernel(mask_, value_, sel_, values_[fi]);
        eqn.setValues(mask_, value_);
    }
    void constrain(fvScalarMatrix& eqn, label fi) override {
        if constexpr (std::is_same_v<T, scalar>) apply(eqn, fi);
    }
    void constrain(fvVectorMatrix& eqn, label fi) override {
        if constexpr (std::is_same_v<T, Vec3>) apply(eqn, fi);
    }
    void constrain(FvMatrix<SymmTensor>& eqn, label fi) override {
        if constexpr (std::is_same_v<T, SymmTensor>) apply(eqn, fi);
    }

private:
    CellSelection sel_;
    std::vector<T> values_;
    Array<scalar> mask_;
    Array<T> value_;
};

class LimitVelocity final : public FvOption {
public:
    LimitVelocity(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : FvOption(std::move(name), std::move(type), dict, host) {
        sel_.read(coeffs(), host_);
        setFieldNames({coeffs().getOrDefault<std::string>("U", "U")});
        max_ = coeffs().get<scalar>("max");
    }
    // OpenFOAM (v1912 and v2412) limits the selected cells, the boundary
    // values of the patches that do not fix U (v1912: selectionMode all
    // only; v2412: every selection), then corrects U's boundary conditions
    // (v1912 always, v2412 when something was limited).
    void correct(volVectorField& U) override {
        const scalar maxSqr = max_ * max_;
        const bool esi2412 = io::v2412Dialect();
        // OpenFOAM 13/14 (limitMag): the boundary values as in v1912, but no
        // boundary update; the processor values are limited like the cells
        // they belong to (all cells), or stay (a cell zone).
        const bool foundation = io::foundationDialect();
        if (foundation && sel_.mode != "all") U.holdProcessorGhostsUntilEvaluated();
        scalar nCells =
            static_cast<scalar>(limitCellsKernel(U.internal().data(), sel_.dev.data(), sel_.size(), maxSqr));
        scalar nFaces = 0, nTotFaces = 0;
        if (esi2412 || sel_.mode == "all") {
            for (label i = 0; i < U.nPatches(); ++i) {
                const PatchField<Vec3>& pf = U.patchField(i);
                if (pf.fixesValue() || pf.isEmpty() || pf.size() == 0) continue;
                nTotFaces += static_cast<scalar>(pf.size());
                nFaces +=
                    static_cast<scalar>(limitFacesKernel(U.boundary().data(), pf.boundaryStart(), pf.size(), maxSqr));
            }
        }
        if (foundation) {
            U.cellsChanged();
            return;
        }
        if (!esi2412) {
            U.correctBoundaryConditions();
            return;
        }
        scalar nTotCells = static_cast<scalar>(sel_.size());
        globalSumInPlace(&nCells);
        globalSumInPlace(&nFaces);
        globalSumInPlace(&nTotFaces);
        globalSumInPlace(&nTotCells);
        const auto percent = [](scalar num, scalar den) {
            return den > 0 ? 1e-2 * std::round(1e4 * double(num) / den) : 0.0;
        };
        host_.log << type_ << ' ' << name_ << " Limited " << static_cast<long long>(nCells) << " ("
                  << fmtNum(host_, percent(nCells, nTotCells)) << "%) of cells";
        if (nTotFaces > 0)
            host_.log << ", " << static_cast<long long>(nFaces) << " (" << fmtNum(host_, percent(nFaces, nTotFaces))
                      << "%) of faces";
        host_.log << ", with max limit " << fmtNum(host_, max_) << "\n";
        if (nCells > 0 || nFaces > 0) U.correctBoundaryConditions();
    }

private:
    CellSelection sel_;
    scalar max_ = 0;
};

class VelocityDampingConstraint final : public FvOption {
public:
    VelocityDampingConstraint(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : FvOption(std::move(name), std::move(type), dict, host) {
        sel_.read(coeffs(), host_);
        std::vector<std::string> names;
        if (!coeffs().readIfPresent("UNames", names)) names = {coeffs().getOrDefault<std::string>("U", "U")};
        setFieldNames(std::move(names));
        UMax_ = coeffs().get<scalar>("UMax");
        coeffs().readIfPresent("C", C_);
    }
    void constrain(fvVectorMatrix& eqn, label) override {
        const label n = dampKernel(eqn, sel_, UMax_, C_);
        if (io::v2412Dialect()) {
            // v2412: the share of the selected cells, rounded to 2 decimals.
            scalar nSel = static_cast<scalar>(sel_.size());
            globalSumInPlace(&nSel);
            const double pct = nSel > 0 ? 1e-2 * std::round(1e4 * double(n) / nSel) : 0.0;
            host_.log << type_ << ' ' << name_ << " damped " << n << " (" << fmtNum(host_, pct)
                      << "%) of cells, with max limit " << fmtNum(host_, UMax_) << "\n";
            return;
        }
        host_.log << type_ << ' ' << name_ << " damped " << n << " ("
                  << fmtNum(host_, 100.0 * double(n) / double(host_.ctx.nCells())) << "%) of cells\n";
    }

private:
    CellSelection sel_;
    scalar UMax_ = 0;
    scalar C_ = 1;
};

class MeanVelocityForce final : public FvOption {
public:
    MeanVelocityForce(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : FvOption(std::move(name), std::move(type), dict, host) {
        sel_.read(coeffs(), host_);
        auto names = coeffs().get<std::vector<std::string>>("fields");
        if (names.size() != 1)
            throw std::runtime_error(coeffs().path() + "/fields: meanVelocityForce applies to one field");
        setFieldNames(std::move(names));
        Ubar_ = coeffs().get<Vec3>("Ubar");
        if (type_ == "patchMeanVelocityForce") {
            // The mean velocity is taken over a patch (area-weighted).
            const std::string pn = coeffs().get<std::string>("patch");
            const auto& ps = host.ctx.patches();
            for (std::size_t i = 0; i < ps.size(); ++i)
                if (ps[i].name == pn) patchi_ = static_cast<label>(i);
            if (patchi_ < 0) throw std::runtime_error(coeffs().path() + "/patch: cannot find patch " + pn);
        }
        coeffs().readIfPresent("relaxation", relaxation_);
        flowDir_ = Ubar_ / mag(Ubar_);
        // OpenFOAM reads <time>/uniform/<name>Properties from the time path,
        // without the region: a region case writes it under <time>/<region>/uniform
        // and so starts a restart from the initial gradient (all releases).
        const fs::path props = fs::path(host.timePath(host.startTime)) / "uniform" / (name_ + "Properties");
        if (fs::exists(props)) {
            io::ParseOptions po;
            po.caseDir = host.caseDir;
            const io::Dictionary d = io::readDictionary(props.string(), po);
            gradP0_ = d.get<scalar>("gradient");
            host.log << "    Initial pressure gradient = " << fmtNum(host, gradP0_) << "\n\n";
        }
        rAU_.resize(host.ctx.nCells());
    }

    void addSup(fvVectorMatrix& eqn, label) override { addExplicitKernel(eqn, sel_, flowDir_ * (gradP0_ + dGradP_)); }
    std::vector<double> carriedState() const override { return {double(gradP0_), double(dGradP_)}; }
    void adoptState(const std::vector<double>& s) override {
        if (s.size() != 2) return;
        gradP0_ = static_cast<scalar>(s[0]);
        dGradP_ = static_cast<scalar>(s[1]);
    }
    void constrain(fvVectorMatrix& eqn, label) override {
        rAU_ = eqn.A();
        reciprocalKernel(rAU_);
        haveRAU_ = true;
        gradP0_ += dGradP_;
        dGradP_ = 0;
    }
    void correct(volVectorField& U) override {
        if (!haveRAU_) return;
        scalar sumU = 0, sumR = 0;
        meanVelocitySums(host_.ctx.view(), sel_, U.internal().data(), rAU_.data(), flowDir_, sumU, sumR);
        scalar magUbarAve = sumU / sel_.V;
        if (patchi_ >= 0) {
            const auto& pt = host_.ctx.patches()[patchi_];
            scalar sumA = 0;
            patchMeanVelocitySums(host_.ctx.view(), pt.start, pt.size, U.boundary().data(), flowDir_, sumU, sumA);
            magUbarAve = sumU / sumA;
        }
        const scalar rAUave = sumR / sel_.V;
        dGradP_ = relaxation_ * (mag(Ubar_) - magUbarAve) / rAUave;
        const bool foundation = io::foundationDialect();
        if (foundation) U.holdProcessorGhostsUntilEvaluated();
        meanVelocityCorrectKernel(sel_, U.internal().data(), rAU_.data(), flowDir_, dGradP_);
        // v1912/v2412 re-evaluate the boundary values; OpenFOAM 13's
        // meanVelocityForce::constrain(U) does not, so every patch keeps the
        // values of the solve (or pressure correction) before it until U is
        // next evaluated: a symmetryPlane's tangential velocity, the outflow
        // values of a pressureInletOutletVelocity patch and the neighbours'
        // cells across a processor patch, all seen by fvc::grad(U) in the
        // turbulence model and by the next momentum assembly.
        if (foundation)
            U.cellsChanged();
        else
            U.correctBoundaryConditions();
        const scalar gradP = gradP0_ + dGradP_;
        host_.log << "Pressure gradient source: uncorrected Ubar = " << fmtNum(host_, magUbarAve)
                  << ", pressure gradient = " << fmtNum(host_, gradP) << "\n";
    }
    void write(const std::string& timeDir) const override {
        const fs::path dir = fs::path(timeDir) / "uniform";
        fs::create_directories(dir);
        io::WriteOptions wo;
        std::string s =
            io::fileHeader("dictionary", fs::path(timeDir).filename().string() + "/uniform", name_ + "Properties", wo);
        s += "gradient        ";
        io::appendScalar(s, gradP0_ + dGradP_, 0);
        s += ";\n\n" + io::fileFooter();
        io::writeFileContents((dir / (name_ + "Properties")).string(), s, false);
    }

private:
    CellSelection sel_;
    Vec3 Ubar_, flowDir_;
    scalar relaxation_ = 1, gradP0_ = 0, dGradP_ = 0;
    label patchi_ = -1;  // patchMeanVelocityForce
    Array<scalar> rAU_;
    bool haveRAU_ = false;
};

}  // namespace

// ============================================================== list

std::vector<std::string> supportedFvOptionTypes() {
    return {"scalarSemiImplicitSource",
            "foundationPhaseChange",
            "foundationPopulationBalanceSource",
            "vectorSemiImplicitSource",
            "scalarFixedValueConstraint",
            "vectorFixedValueConstraint",
            "symmTensorSemiImplicitSource",
            "symmTensorFixedValueConstraint",
            "meanVelocityForce",
            "patchMeanVelocityForce",
            "radiation",
            "topOSource",
            "limitVelocity",
            "scalarPhaseLimitStabilization",
            "vectorPhaseLimitStabilization",
            "symmTensorPhaseLimitStabilization",
            "velocityDampingConstraint",
            "explicitPorositySource",
            "multiphaseMangrovesSource",
            "multiphaseMangrovesTurbulenceModel",
            "actuationDiskSource",
            "radialActuationDiskSource",
            "rotorDisk",
            "buoyancyForce",
            "directionalPressureGradientExplicitSource",
            "acousticDampingSource",
            "tabulatedAccelerationSource",
            "limitTemperature",
            "fixedTemperatureConstraint",
            "buoyancyEnergy",
            "viscousDissipation",
            "scalarCodedSource",
            "vectorCodedSource",
            "jouleHeatingSource",
            "constantHeatTransfer",
            "variableHeatTransfer",
            "tabulatedHeatTransfer",
            "solidificationMeltingSource",
            "VoFSolidificationMeltingSource"};
}

namespace {
thread_local OptionFactory scopedFactory;
}

ScopedOptionFactory::ScopedOptionFactory(OptionFactory f) { scopedFactory = std::move(f); }
ScopedOptionFactory::~ScopedOptionFactory() { scopedFactory = {}; }

FvOptions::FvOptions(const OptionsHost& host) : host_(host) {
    if (!host_.extraOptions) host_.extraOptions = scopedFactory;
    // constant/fvOptions, else system/fvOptions (in a region's directories
    // for multi-region cases; OpenFOAM's log names the file without them).
    std::string file, path;
    for (const char* top : {"constant", "system"}) {
        if (fs::exists(host.dir(top) + "/fvOptions")) {
            file = std::string(top) + "/fvOptions";
            path = host.dir(top) + "/fvOptions";
            break;
        }
    }
    io::ParseOptions po;
    po.caseDir = host.caseDir;
    if (file.empty() && (io::foundationDialect() || io::foundationLegacy())) {
        // OpenFOAM Foundation fvModels/fvConstraints, translated.
        const io::FoundationOptions fo = io::foundationFvOptions(host.caseDir, host.region);
        if (!fo.untranslated.empty())
            io::refuse(
                "fvModels", fo.source + (host.region.empty() ? "" : " of region " + host.region) + " define(s) " + [&] {
                    std::string l;
                    for (const auto& u : fo.untranslated) l += (l.empty() ? "" : ", ") + u;
                    return l;
                }() + ", which VelaCFD cannot translate to fvOptions");
        if (fo.text.empty()) return;
        file = fo.source;
        dict_ = io::parseDictionary(fo.text, fo.source, po);
    } else {
        if (file.empty()) return;
        dict_ = io::readDictionary(path, po);
    }
    const std::string where =
        host.region.empty() ? file : file.substr(0, file.find('/')) + "/" + host.region + "/fvOptions";
    io::notices().watch(dict_, where);
    host_.log << "Creating finite volume options from \"" << file << "\"\n\n";
    // As OpenFOAM's optionList::optionsDict: an "options" sub-dictionary,
    // when present, holds the options (the other entries are only there to
    // be expanded into them).
    const io::Dictionary* od = &dict_;
    if (const io::Entry* oe = dict_.findEntry("options"); oe && oe->isDict()) {
        oe->markUsed();
        od = &oe->dict();
    }
    build(*od, where);
}

FvOptions::FvOptions(const OptionsHost& host, const io::Dictionary& options, const std::string& where) : host_(host) {
    if (!host_.extraOptions) host_.extraOptions = scopedFactory;
    build(options, where);
}

void FvOptions::build(const io::Dictionary& options, const std::string& where) {
    const io::Dictionary* od = &options;
    for (const io::Entry* e : od->entries()) {
        if (!e->isDict()) continue;
        e->markUsed();
        const io::Dictionary& d = e->dict();
        const std::string type = d.get<std::string>("type");
        host_.log << "Selecting finite volume options type " << type << "\n";
        host_.log << "    Source: " << e->keyword() << "\n";
        std::unique_ptr<FvOption> o;
        const std::string& n = e->keyword();
        std::vector<CellSelection*> moving;
        currentMovingSelections() = &moving;
        struct ResetSlot {
            ~ResetSlot() { currentMovingSelections() = nullptr; }
        } resetSlot;
        if (host_.extraOptions) o = host_.extraOptions(n, type, d, host_);
        if (o) {
        } else if (type == "constantHeatTransfer" || type == "variableHeatTransfer" ||
                   type == "tabulatedHeatTransfer") {
            io::refuse("fvOptions", where + ": " + n + ": " + type + " couples the regions of chtMultiRegion cases");
        } else if (type == "jouleHeatingSource") {
            io::refuse("fvOptions", where + ": " + n +
                                        ": jouleHeatingSource is supported in the solid regions of "
                                        "chtMultiRegion cases");
        } else if (type == "scalarSemiImplicitSource") {
            o = std::make_unique<SemiImplicitSource<scalar>>(n, type, d, host_);
        } else if (type == "vectorSemiImplicitSource") {
            o = std::make_unique<SemiImplicitSource<Vec3>>(n, type, d, host_);
        } else if (type == "scalarFixedValueConstraint") {
            o = std::make_unique<FixedValueConstraint<scalar>>(n, type, d, host_);
        } else if (type == "vectorFixedValueConstraint") {
            o = std::make_unique<FixedValueConstraint<Vec3>>(n, type, d, host_);
        } else if (type == "symmTensorSemiImplicitSource") {
            o = std::make_unique<SemiImplicitSource<SymmTensor>>(n, type, d, host_);
        } else if (type == "symmTensorFixedValueConstraint") {
            o = std::make_unique<FixedValueConstraint<SymmTensor>>(n, type, d, host_);
        } else if (type == "scalarPhaseLimitStabilization" || type == "vectorPhaseLimitStabilization" ||
                   type == "symmTensorPhaseLimitStabilization") {
            o = std::make_unique<PhaseLimitStabilization>(n, type, d, host_);
        } else if (type == "limitVelocity") {
            o = std::make_unique<LimitVelocity>(n, type, d, host_);
        } else if (type == "velocityDampingConstraint") {
            o = std::make_unique<VelocityDampingConstraint>(n, type, d, host_);
        } else if (type == "radiation") {
            o = std::make_unique<RadiationOption>(n, type, d, host_);
        } else if (type == "topOSource") {
            o = makeTopOSourceOption(n, type, d, host_);
        } else if (type == "meanVelocityForce" || type == "patchMeanVelocityForce") {
            o = std::make_unique<MeanVelocityForce>(n, type, d, host_);
        } else if (type == "foundationPhaseChange" || type == "foundationPopulationBalanceSource") {
            // OpenFOAM 13 multiphaseEuler phase change models: the Euler
            // solver reads and applies them; the option adds nothing.
            o = std::make_unique<FvOption>(n, type, d, host_);
        } else {
            o = makeEnergyOption(n, type, d, host_);
            if (!o) o = makeSourceOption(n, type, d, host_);
            if (!o) o = makeMassSourceOption(n, type, d, host_);
            if (!o) o = makePropellerDiskOption(n, type, d, host_);
            if (!o) o = makeVolumeBlockageOption(n, type, d, host_);
            if (!o) o = makeOUForceOption(n, type, d, host_);
            if (!o) o = makeWaveDampingOption(n, type, d, host_);
            if (!o) o = makeVoFTurbulenceDampingOption(n, type, d, host_);
            if (!o) o = makeAtmOption(n, type, d, host_);
            if (!o) o = makePatchCellsSourceOption(n, type, d, host_);
            if (!o) o = makeSolidThermalEquilibriumOption(n, type, d, host_);
        }
        if (!o) {
            std::string list;
            for (const auto& t : supportedFvOptionTypes()) list += (list.empty() ? "" : ", ") + t;
            io::refuse("fvOptions", where + ": " + n + " has type " + type +
                                        ", which VelaCFD does not implement (supported: " + list + ")");
        }
        currentMovingSelections() = nullptr;
        const bool movingGeometric =
            std::any_of(moving.begin(), moving.end(), [](const CellSelection* m) { return !m->cellTypeSelection(); });
        if (movingGeometric) {
            static const char* const movable[] = {"scalarSemiImplicitSource",     "vectorSemiImplicitSource",
                                                  "symmTensorSemiImplicitSource", "scalarFixedValueConstraint",
                                                  "vectorFixedValueConstraint",   "symmTensorFixedValueConstraint"};
            bool ok = false;
            for (const char* m : movable) ok = ok || type == m;
            if (!ok)
                io::refuse("fvOptions", where + ": " + n +
                                            ": a moving geometric selection (solidBodyMotionFunction) "
                                            "is supported for semi-implicit sources and fixed-value "
                                            "constraints only");
        }
        if (!moving.empty()) o->movingSelections() = std::move(moving);
        options_.push_back(std::move(o));
    }
    bool accel = false, gravity = false;
    for (const auto& o : options_) {
        accel = accel || o->type() == "tabulatedAccelerationSource";
        gravity = gravity || o->type() == "buoyancyForce";
    }
    if (accel && gravity) {
        io::refuse("fvOptions", where +
                                    ": tabulatedAccelerationSource with buoyancyForce is not supported (OpenFOAM "
                                    "then moves gravity, which needs the buoyant solvers' hRef)");
    }
    host_.log << "\n";
}

FvOptions::~FvOptions() = default;

namespace {
template <class Fn>
void forField(std::vector<std::unique_ptr<FvOption>>& opts, const std::string& field, Fn fn) {
    for (auto& o : opts) {
        // OpenFOAM marks a source applied when its field's equation asks
        // for it, active (e.g. in its time window) or not.
        const label fi = o->applyToField(field);
        if (fi < 0) continue;
        o->updateSelections();
        o->applied()[fi] = true;
        if (!o->isActive()) continue;
        fn(*o, fi);
    }
}
}  // namespace

bool FvOptions::addMassSource(scalar* S) {
    bool any = false;
    for (auto& o : options_) {
        if (!o->isActive()) continue;
        o->updateSelections();
        any = o->addMassSource(S) || any;
    }
    return any;
}
bool FvOptions::hasMassSources() const {
    for (const auto& o : options_)
        if (o->type() == "foundationMassSource" || o->type() == "foundationVolumeSource" ||
            o->type() == "foundationVolumeBlockage" || o->type() == "foundationZeroDimensionalFixedPressure")
            return true;
    return false;
}
bool FvOptions::constrainPressure(fvScalarMatrix& pEqn) {
    bool any = false;
    for (auto& o : options_)
        if (o->isActive()) any = o->constrainPressure(pEqn) || any;
    return any;
}
bool FvOptions::hasPressureConstraints() const {
    for (const auto& o : options_)
        if (o->type() == "foundationZeroDimensionalFixedPressure") return true;
    return false;
}

void FvOptions::addSup(fvVectorMatrix& eqn) {
    forField(options_, eqn.psi().name(), [&](FvOption& o, label fi) {
        if (rho_)
            o.addSup(*rho_, eqn, fi);
        else
            o.addSup(eqn, fi);
    });
}
void FvOptions::addSup(fvScalarMatrix& eqn) {
    forField(options_, eqn.psi().name(), [&](FvOption& o, label fi) {
        if (rho_)
            o.addSup(*rho_, eqn, fi);
        else
            o.addSup(eqn, fi);
    });
}
bool FvOptions::addSupNamed(fvScalarMatrix& eqn, const std::string& field) {
    bool any = false;
    forField(options_, field, [&](FvOption& o, label fi) {
        if (o.type() != "scalarSemiImplicitSource")
            io::refuse("fvOptions", o.name() + ": a " + o.type() + " source of " + field +
                                        " is not supported here (scalarSemiImplicitSource)");
        any = true;
        o.addSup(eqn, fi);
    });
    return any;
}
void FvOptions::addSupKinematic(fvScalarMatrix& eqn) {
    forField(options_, eqn.psi().name(), [&](FvOption& o, label fi) { o.addSup(eqn, fi); });
}
void FvOptions::constrain(fvVectorMatrix& eqn) {
    forField(options_, eqn.psi().name(), [&](FvOption& o, label fi) { o.constrain(eqn, fi); });
}
void FvOptions::constrain(fvScalarMatrix& eqn) {
    forField(options_, eqn.psi().name(), [&](FvOption& o, label fi) { o.constrain(eqn, fi); });
}
void FvOptions::correct(volVectorField& psi) {
    forField(options_, psi.name(), [&](FvOption& o, label) { o.correct(psi); });
}
void FvOptions::correctModels() {
    for (auto& o : options_)
        if (o->isActive()) o->correctModel();
}
void FvOptions::correct(volScalarField& psi) {
    forField(options_, psi.name(), [&](FvOption& o, label) { o.correct(psi); });
}
void FvOptions::constrain(fvScalarMatrix& eqn, const std::string& field) {
    forField(options_, field, [&](FvOption& o, label fi) { o.constrain(eqn, fi); });
}
void FvOptions::correct(volScalarField& psi, const std::string& field) {
    forField(options_, field, [&](FvOption& o, label) { o.correct(psi); });
}
void FvOptions::addSup(FvMatrix<SymmTensor>& eqn) {
    forField(options_, eqn.psi().name(), [&](FvOption& o, label fi) {
        if (rho_)
            o.addSup(*rho_, eqn, fi);
        else
            o.addSup(eqn, fi);
    });
}
void FvOptions::addSupKinematic(FvMatrix<SymmTensor>& eqn) {
    forField(options_, eqn.psi().name(), [&](FvOption& o, label fi) { o.addSup(eqn, fi); });
}
void FvOptions::constrain(FvMatrix<SymmTensor>& eqn) {
    forField(options_, eqn.psi().name(), [&](FvOption& o, label fi) { o.constrain(eqn, fi); });
}
void FvOptions::correct(VolField<SymmTensor>& psi) {
    forField(options_, psi.name(), [&](FvOption& o, label) { o.correct(psi); });
}

void FvOptions::write(const std::string& timeDir) const {
    for (const auto& o : options_) o->write(timeDir);
}

std::vector<io::FieldData> FvOptions::writeData() const {
    std::vector<io::FieldData> out;
    for (const auto& o : options_) {
        for (auto& d : o->writeData()) out.push_back(std::move(d));
    }
    return out;
}

std::vector<const volVectorField*> FvOptions::outputFields() const {
    std::vector<const volVectorField*> out;
    for (const auto& o : options_)
        if (const volVectorField* f = o->outputField()) out.push_back(f);
    return out;
}

void FvOptions::checkApplied() {
    if (checked_) return;
    checked_ = true;
    for (auto& o : options_) {
        for (std::size_t i = 0; i < o->fieldNames().size(); ++i) {
            if (!o->applied()[i])
                host_.log << "--> FOAM Warning : Source " << o->name() << " defined for field " << o->fieldNames()[i]
                          << " but never used\n";
        }
    }
}

}  // namespace vela::fv
