// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// ddt, ddt2, zeroGradient, surfaceInterpolate, flux, continuityError and
// timeInfo, as OpenFOAM v1912 (matched black-box, see
// docs/function-objects.md).

#include <unistd.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <filesystem>
#include <iostream>
#include <limits>
#include <map>
#include <ostream>
#include <regex>
#include <stdexcept>

#include "types.hpp"
#include "vela/io/case.hpp"
#include "vela/core/exec.hpp"
#include "vela/core/platform.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/fv/mrf.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"

namespace vela::functionObjects {

namespace {

io::DimensionSet perTime(const io::DimensionSet& a) {
    io::DimensionSet d = a;
    d.exponents[2] -= 1;
    return d;
}

io::DimensionSet squared(const io::DimensionSet& a) {
    io::DimensionSet d = a;
    for (auto& e : d.exponents) e *= 2;
    return d;
}

// out = (a x - b x0 + c x00) / dt (x00 ignored when c is zero).
template <class T>
void ddtKernel(label n, const T* x, const T* x0, const T* x00, scalar a, scalar b, scalar c, scalar rDt, T* out) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            T v = a * x[i] - b * x0[i];
            if (x00) v = v + c * x00[i];
            out[i] = rDt * v;
        });
}

void magOf(label n, const scalar* x, bool sq, scalar* out) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar v = x[i] < 0 ? -x[i] : x[i];
            out[i] = sq ? v * v : v;
        });
}

void magOf(label n, const Vec3* x, bool sq, scalar* out) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar s = x[i].x * x[i].x + x[i].y * x[i].y + x[i].z * x[i].z;
            out[i] = sq ? s : sqrt(s);
        });
}

template <class T>
void ownerCopy(const FvMeshView m, label nInt, label nb, const T* c, T* b) {
    parallel_for(nb, VELA_LAMBDA(label i) { b[i] = c[m.owner[nInt + i]]; });
}

// Surface vector field data for writing (internal faces of the polyMesh,
// patch values; "calculated" patches).
io::FieldData surfaceVectorData(const fv::surfaceVectorField& f, const io::DimensionSet& dims) {
    fv::surfaceScalarField comp(f.context(), f.name());
    io::FieldData out;
    const auto v = f.toHost();
    const fv::FvContext& ctx = f.context();
    out.name = f.name();
    out.className = "surfaceVectorField";
    out.nComponents = 3;
    out.dimensions = dims;
    out.internalUniform = false;
    const label nPolyInt = ctx.mesh().nPolyInternalFaces();
    for (label i = 0; i < nPolyInt; ++i) {
        const Vec3& x = v[static_cast<std::size_t>(i)];
        out.internal.insert(out.internal.end(), {x.x, x.y, x.z});
    }
    // The patch layout is that of a surface scalar field.
    const io::FieldData layout = solvers::toFieldData(comp, dims);
    const auto& patches = ctx.patches();
    for (std::size_t i = 0; i < patches.size(); ++i) {
        io::PatchFieldData pd = layout.patches[i];
        if (pd.hasValue && patches[i].type != "empty") {  // (an empty patch's value is "0()")
            const label pi = static_cast<label>(i);
            const label s0 = ctx.coupledPatch(pi) ? ctx.mesh().coupledFace(pi, 0) : patches[i].start;
            pd.value.clear();
            for (label k = 0; k < patches[i].size; ++k) {
                const Vec3& x = v[static_cast<std::size_t>(s0 + k)];
                pd.value.insert(pd.value.end(), {x.x, x.y, x.z});
            }
        }
        out.patches.push_back(std::move(pd));
    }
    return out;
}

// A copy of a field's cell and boundary values (old-time levels).
template <class T>
std::unique_ptr<fv::VolField<T>> copyOf(const fv::VolField<T>& x) {
    auto c = std::make_unique<fv::VolField<T>>(x.context(), x.name() + "_0", T{}, "calculated");
    c->internal() = x.internal().clone();
    c->boundary() = x.boundary().clone();
    return c;
}

// Sums of |div phi| V, div phi V and V (continuityError). At namespace
// scope: a CUDA extended lambda cannot return a function-local type.
struct ContinuitySums {
    scalar a = 0, b = 0, v = 0;
    VELA_HD ContinuitySums operator+(const ContinuitySums& o) const { return {a + o.a, b + o.b, v + o.v}; }
};

double cpuSeconds() { return static_cast<double>(std::clock()) / CLOCKS_PER_SEC; }

}  // namespace

// ============================================================== ddt, ddt2

TimeDerivative::TimeDerivative(Host& host, std::string name, const io::Dictionary& dict, bool ddt2)
    : FunctionObject(host, std::move(name), dict), ddt2_(ddt2) {
    std::vector<std::string> fields;
    std::string pattern;
    if (ddt2 && host.schemes().ddt("default").kind == fv::DdtScheme::Kind::steadyState) {
        // OpenFOAM's ddt2 stops reading at a steady default ddt scheme:
        // no fields, nothing computed or written (every version).
        host.log() << io::foamWarningHead() << "ddt2 function object not appropriate for steady-state\n";
        (void)dict.get<std::vector<std::string>>("fields");  // (its warning says why it is unused)
        return;
    }
    if (ddt2) {
        fields = dict.get<std::vector<std::string>>("fields");
        mag_ = dict.getOrDefault<bool>("mag", false);
        pattern = dict.getOrDefault<std::string>("result", mag_ ? "mag(ddt(@@))" : "magSqr(ddt(@@))");
    } else {
        fields = {dict.get<std::string>("field")};
        pattern = dict.getOrDefault<std::string>("result", "ddt(@@)");
    }
    for (const std::string& f : fields) {
        Item it;
        it.field = f;
        it.result = pattern;
        for (std::size_t at; (at = it.result.find("@@")) != std::string::npos;) it.result.replace(at, 2, f);
        items_.push_back(std::move(it));
    }
    const fv::DdtScheme s = host.schemes().ddt("ddt(" + fields.front() + ")");
    if (s.kind == fv::DdtScheme::Kind::CrankNicolson) {
        io::refuse("functionObjects", dict.path() + ": " + type() + " with the CrankNicolson ddt scheme");
    }
    for (Item& it : items_) {
        // A field whose old time the solver keeps: its start value is the
        // first old time. Any other field gets one when first asked for
        // (OpenFOAM's oldTime()), so its first derivative is zero.
        if (!host.keepsOldTime(it.field)) continue;
        if (const fv::volScalarField* x = scalarField(it.field)) {
            it.s0 = copyOf(*x);
        } else if (const fv::volVectorField* v = vectorField(it.field)) {
            it.v0 = copyOf(*v);
        }
    }
}

void TimeDerivative::execute() {
    if (host_.postProcessing()) {
        if (!warned_) {
            io::notices().ignored(dict_, "type", type() + " is not supported with -postProcess (as OpenFOAM)");
            warned_ = true;
        }
        return;
    }
    if (items_.empty()) return;  // (ddt2 in a steady run)
    const fv::FvContext& ctx = host_.context();
    const fv::DdtScheme s = host_.schemes().ddt("ddt(" + items_.front().field + ")");
    for (Item& it : items_) {
        const fv::volScalarField* xs = scalarField(it.field);
        const fv::volVectorField* xv = xs ? nullptr : vectorField(it.field);
        if (!xs && !xv) throw std::runtime_error("function object " + name_ + ": field " + it.field + " not found");
        if (!it.dimsSet) {
            it.dims = perTime(dimensionsOf(it.field));
            it.dimsSet = true;
        }
        // First request of an old time: a copy of the current value.
        if (xs && !it.s0) it.s0 = copyOf(*xs);
        if (xv && !it.v0) it.v0 = copyOf(*xv);
        scalar a = 1, b = 1, c = 0;
        if (s.kind == fv::DdtScheme::Kind::steadyState) {
            a = b = 0;
        } else if (s.kind == fv::DdtScheme::Kind::backward) {
            const scalar dt = static_cast<scalar>(host_.deltaT());
            const bool haveOld0 = xs ? static_cast<bool>(it.s00) : static_cast<bool>(it.v00);
            const scalar dt0 = haveOld0 ? static_cast<scalar>(host_.deltaT0()) : std::numeric_limits<scalar>::max();
            a = 1 + dt / (dt + dt0);
            c = dt * dt / (dt0 * (dt + dt0));
            b = a + c;
            if (!haveOld0) c = 0;
        }
        const scalar rDt = scalar(1) / static_cast<scalar>(host_.deltaT());
        if (xs) {
            if (!it.s) it.s = std::make_unique<fv::volScalarField>(ctx, it.result, scalar(0), "calculated");
            const scalar* x00i = it.s00 ? it.s00->internal().data() : nullptr;
            const scalar* x00b = it.s00 ? it.s00->boundary().data() : nullptr;
            ddtKernel(xs->internal().size(), xs->internal().data(), it.s0->internal().data(), x00i, a, b, c, rDt,
                      it.s->internal().data());
            ddtKernel(xs->boundary().size(), xs->boundary().data(), it.s0->boundary().data(), x00b, a, b, c, rDt,
                      it.s->boundary().data());
        } else {
            if (!it.v) it.v = std::make_unique<fv::volVectorField>(ctx, it.result, Vec3{}, "calculated");
            const Vec3* x00i = it.v00 ? it.v00->internal().data() : nullptr;
            const Vec3* x00b = it.v00 ? it.v00->boundary().data() : nullptr;
            ddtKernel(xv->internal().size(), xv->internal().data(), it.v0->internal().data(), x00i, a, b, c, rDt,
                      it.v->internal().data());
            ddtKernel(xv->boundary().size(), xv->boundary().data(), it.v0->boundary().data(), x00b, a, b, c, rDt,
                      it.v->boundary().data());
        }
        if (ddt2_) {
            if (!it.m) it.m = std::make_unique<fv::volScalarField>(ctx, it.result, scalar(0), "calculated");
            if (it.s) {
                magOf(it.s->internal().size(), it.s->internal().data(), !mag_, it.m->internal().data());
                magOf(it.s->boundary().size(), it.s->boundary().data(), !mag_, it.m->boundary().data());
            } else {
                magOf(it.v->internal().size(), it.v->internal().data(), !mag_, it.m->internal().data());
                magOf(it.v->boundary().size(), it.v->boundary().data(), !mag_, it.m->boundary().data());
            }
            const scalar* mi = it.m->internal().data();
            const double sum =
                parallel::sum(parallel_sum<scalar>(it.m->internal().size(), VELA_LAMBDA(label i) { return mi[i]; }));
            const long long n = parallel::sum(static_cast<long long>(it.m->internal().size()));
            if (log_) {
                host_.log() << "ddt2 " << name_ << " field " << it.result
                            << " average: " << host_.num(n ? sum / static_cast<double>(n) : 0.0) << "\n";
            }
            if (!it.published) publish(*it.m, &(it.mDims = mag_ ? it.dims : squared(it.dims)));
        } else if (!it.published) {
            if (it.s) publish(*it.s, &it.dims);
            if (it.v) publish(*it.v, &it.dims);
        }
        it.published = true;
    }
}

void TimeDerivative::afterStep() {
    if (host_.postProcessing()) return;
    // Old-time levels of the next step.
    for (Item& it : items_) {
        if (const fv::volScalarField* x = scalarField(it.field)) {
            if (!it.s0) continue;  // not asked for yet
            it.s00 = std::move(it.s0);
            it.s0 = copyOf(*x);
        } else if (const fv::volVectorField* v = vectorField(it.field)) {
            if (!it.v0) continue;
            it.v00 = std::move(it.v0);
            it.v0 = copyOf(*v);
        }
    }
}

void TimeDerivative::write() {
    if (host_.postProcessing()) return;
    if (ddt2_ && log_ && !items_.empty()) host_.log() << "ddt2 " << name_ << " write:\n";
    for (Item& it : items_) {
        if (ddt2_) {
            if (!it.m) continue;
            if (log_) host_.log() << "    " << it.result << "\n";
            writeField(solvers::toFieldData(*it.m, it.mDims, "calculated"));
        } else {
            if (log_) host_.log() << "    functionObjects::ddt " << name_ << " writing field: " << it.result << "\n";
            if (it.s) writeField(solvers::toFieldData(*it.s, it.dims, "calculated"));
            if (it.v) writeField(solvers::toFieldData(*it.v, it.dims, "calculated"));
        }
    }
    if (ddt2_ && log_ && !items_.empty()) host_.log() << "\n";
}

// ============================================================== zeroGradient

ZeroGradient::ZeroGradient(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    fields_ = dict.get<std::vector<std::string>>("fields");
    for (const std::string& f : fields_)
        if (f.find_first_of(".*+?|()[]{}^$\\") != std::string::npos) patterns_ = true;
    pattern_ = dict.getOrDefault<std::string>("result", "zeroGradient(@@)");
}

void ZeroGradient::execute() {
    const fv::FvContext& ctx = host_.context();
    const FvMeshView m = ctx.mesh().view();
    const label nInt = ctx.nInternalFaces();
    if (results_.empty()) {
        // With patterns (OpenFOAM wordRes): the registered fields they
        // match, scalars then vectors, each sorted.
        std::vector<std::string> fields = fields_;
        if (patterns_) {
            std::vector<std::string> scalars, vectors;
            selectVolFields(fields_, scalars, vectors, "zeroGradient");
            fields = scalars;
            fields.insert(fields.end(), vectors.begin(), vectors.end());
        }
        for (const std::string& f : fields) {
            Result r;
            r.field = f;
            std::string n = pattern_;
            for (std::size_t at; (at = n.find("@@")) != std::string::npos;) n.replace(at, 2, f);
            if (scalarField(f)) {
                r.s = std::make_unique<fv::volScalarField>(ctx, n, scalar(0), "calculated");
            } else if (vectorField(f)) {
                r.v = std::make_unique<fv::volVectorField>(ctx, n, Vec3{}, "calculated");
            } else {
                throw std::runtime_error("function object " + name_ + ": field " + f + " not found");
            }
            r.dims = dimensionsOf(f);
            if (r.s) publish(*r.s, &r.dims);
            if (r.v) publish(*r.v, &r.dims);
            results_.push_back(std::move(r));
        }
    }
    for (Result& r : results_) {
        if (r.s) {
            const fv::volScalarField& x = *scalarField(r.field);
            r.s->internal() = x.internal().clone();
            ownerCopy(m, nInt, r.s->boundary().size(), r.s->internal().data(), r.s->boundary().data());
        } else {
            const fv::volVectorField& x = *vectorField(r.field);
            r.v->internal() = x.internal().clone();
            ownerCopy(m, nInt, r.v->boundary().size(), r.v->internal().data(), r.v->boundary().data());
        }
    }
}

void ZeroGradient::write() {
    if (results_.empty()) execute();
    if (log_) host_.log() << "zeroGradient " << name_ << " write:\n";
    // v1912 lists the results in reverse order of `fields`.
    for (auto it = results_.rbegin(); it != results_.rend(); ++it) {
        if (log_) host_.log() << "    " << (it->s ? it->s->name() : it->v->name()) << "\n";
        writeField(it->s ? solvers::toFieldData(*it->s, it->dims, "zeroGradient")
                         : solvers::toFieldData(*it->v, it->dims, "zeroGradient"));
    }
    if (log_) host_.log() << "\n";
}

// ============================================================== relativeVelocity

namespace {

// Angular velocity vector from axis and omega [rad/s] | rpm | n [rev/s].
Vec3 specifiedOmega(const io::Dictionary& d) {
    Vec3 axis = d.get<Vec3>("axis");
    const scalar len = mag(axis);
    if (len > 0) axis = axis / len;
    scalar w = 0;
    if (d.readIfPresent("omega", w)) {
    } else if (d.readIfPresent("rpm", w)) {
        w *= 2 * M_PI / 60;
    } else if (d.readIfPresent("n", w)) {
        w *= 2 * M_PI;
    } else {
        w = d.get<scalar>("omega");  // the missing-entry error names omega
    }
    return w * axis;
}

// cellZones().indices(wordRe): the zones whose name is the selector, or
// matches it when it has regular-expression characters.
std::vector<std::size_t> matchingZones(const std::vector<io::Zone>& zones, const std::string& sel) {
    const bool isRe = sel.find_first_of(".*+?|()[]{}^$\\") != std::string::npos;
    std::regex re;
    if (isRe) re = std::regex(sel);
    std::vector<std::size_t> out;
    for (std::size_t i = 0; i < zones.size(); ++i) {
        if (zones[i].name == sel || (isRe && std::regex_match(zones[i].name, re))) out.push_back(i);
    }
    return out;
}

}  // namespace

// v2606: the solidBodyMotionSolver of constant/dynamicMeshDict must move the
// mesh with a rotatingMotion; Omega = omega(t) axis (the axis as written),
// applied to the cells of its cellZones (zoneMotion) or to every cell.
void RelativeVelocity::initSolidBody(const io::Dictionary& dict) {
    solidBody_ = true;
    if (host_.postProcessing()) {
        io::refuse("functionObjects",
                   dict.path() +
                       ": relativeVelocity rotationMode solidBodyRotation in -postProcess mode (OpenFOAM "
                       "calls it fragile there) is not supported");
    }
    if (!host_.regionName().empty()) {
        io::refuse("functionObjects", dict.path() + ": relativeVelocity rotationMode solidBodyRotation of a region");
    }
    namespace fs = std::filesystem;
    const fs::path file = fs::path(host_.caseRef().dir()) / "constant" / "dynamicMeshDict";
    const std::string notFound = dict.path() + ": SolidBodyMotion not found in the database.";
    if (!fs::exists(file)) throw std::runtime_error(notFound);
    io::ParseOptions po;
    po.caseDir = host_.caseRef().dir();
    meshDict_ = std::make_unique<io::Dictionary>(io::readDynamicMeshDict(file.string(), po));
    const io::Dictionary& md = *meshDict_;
    const std::string mesh = md.getOrDefault<std::string>("dynamicFvMesh", "staticFvMesh");
    if (mesh == "staticFvMesh") throw std::runtime_error(notFound);
    if (mesh != "dynamicMotionSolverFvMesh") {
        io::refuse("functionObjects",
                   dict.path() + ": relativeVelocity rotationMode solidBodyRotation with dynamicFvMesh " + mesh);
    }
    std::string solver;
    if (!md.readIfPresent("motionSolver", solver)) md.readIfPresent("solver", solver);
    if (solver != "solidBody") throw std::runtime_error(notFound);
    const io::Dictionary& coeffs = md.isDict("solidBodyCoeffs") ? md.subDict("solidBodyCoeffs") : md;
    const std::string fn = coeffs.get<std::string>("solidBodyMotionFunction");
    if (fn != "rotatingMotion") {
        throw std::runtime_error(dict.path() + ": SolidBodyMotion is " + fn + " but only rotatingMotion is supported.");
    }
    const io::Dictionary& rc = coeffs.isDict("rotatingMotionCoeffs") ? coeffs.subDict("rotatingMotionCoeffs") : coeffs;
    sbOrigin_ = rc.get<Vec3>("origin");
    sbAxis_ = rc.get<Vec3>("axis");
    sbOmega_ = fv::Function1<scalar>::New("omega", rc);
    // zoneMotion: cellSet and/or cellZone ("none" or empty: not given).
    std::string setName, zoneSel;
    const bool hasSet = coeffs.readIfPresent("cellSet", setName) && !setName.empty() && setName != "none";
    const bool hasZone = coeffs.readIfPresent("cellZone", zoneSel) && !zoneSel.empty() && zoneSel != "none";
    const auto& zones = host_.caseRef().meshExtras().cellZones;
    if (hasZone) {
        sbZones_ = matchingZones(zones, zoneSel);
        if (sbZones_.empty()) throw std::runtime_error(coeffs.path() + ": No matching cellZones: " + zoneSel);
    }
    if (hasSet) {
        io::refuse("functionObjects", dict.path() +
                                          ": relativeVelocity rotationMode solidBodyRotation with a cellSet "
                                          "motion selection");
    }
    // No cells selected anywhere: OpenFOAM moves the entire mesh.
    long long nSel = 0;
    for (std::size_t z : sbZones_) nSel += static_cast<long long>(zones[z].labels.size());
    sbAllCells_ = !hasZone || parallel::sum(nSel) == 0;
    if (sbAllCells_) sbZones_.clear();
}

RelativeVelocity::RelativeVelocity(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    const std::string bg = dict.getOrDefault<std::string>("backgroundMode", "zero");
    if (bg == "specified") {
        background_ = Background::specified;
        refVelocity_ = dict.get<Vec3>("refVelocity");
    } else if (bg == "copy") {
        background_ = Background::copy;
    } else if (bg != "zero") {
        // OpenFOAM warns and keeps zero for an unknown name.
        io::notices().ignored(dict, "backgroundMode",
                              "relativeVelocity: unknown backgroundMode " + bg + ", using zero");
    }
    UName_ = dict.getOrDefault<std::string>("U", "U");
    resultName_ = dict.getOrDefault<std::string>("result", "U_relative");
    const std::string mode = dict.get<std::string>("rotationMode");
    if (mode == "MRF") {
        mrf_ = true;
        if (!fv::activeMrfZones())
            throw std::runtime_error(dict.path() + ": rotationMode MRF but the case has no MRF zones");
    } else if (mode == "specified") {
        const io::Dictionary& spec = dict.subDict("specified");
        if (spec.findEntry("origin")) {
            specs_.push_back(
                {spec.get<Vec3>("origin"), specifiedOmega(spec), spec.getOrDefault<std::string>("zone", "")});
        } else {
            for (const io::Entry* e : spec.entries()) {
                if (!e->isDict()) {
                    io::notices().ignored(spec, e->keyword(), "relativeVelocity: not a dictionary");
                    continue;
                }
                const io::Dictionary& c = e->dict();
                specs_.push_back(
                    {c.get<Vec3>("origin"), specifiedOmega(c), c.getOrDefault<std::string>("zone", e->keyword())});
            }
        }
        if (specs_.empty()) throw std::runtime_error(dict.path() + ": no entries in the 'specified' sub-dictionary");
    } else if (mode == "solidBodyRotation") {
        initSolidBody(dict);
    } else {
        throw std::runtime_error(dict.path() + ": rotationMode " + mode + " (specified | MRF | solidBodyRotation)");
    }
    if (log_) {
        host_.log() << "relativeVelocity " << name_ << ":\n    mode:" << mode << "\n    background:"
                    << (background_ == Background::zero   ? "zero"
                        : background_ == Background::copy ? "copy"
                                                          : "specified")
                    << "\n\n";
    }
}

void RelativeVelocity::execute() {
    const fv::FvContext& ctx = host_.context();
    const fv::volVectorField* U = vectorField(UName_);
    if (!U) throw std::runtime_error("function object " + name_ + ": field " + UName_ + " not found");
    if (!result_) {
        result_ = std::make_unique<fv::volVectorField>(ctx, resultName_, Vec3{}, "calculated");
        dims_ = dimensionsOf(UName_);
        publish(*result_, &dims_);
    }
    const std::vector<Vec3> u = U->internal().toHost();
    const std::vector<Vec3> cc = computeGeometry(host_.polyMesh()).cellCentres;
    const std::size_t n = u.size();
    std::vector<Vec3> r(n, background_ == Background::specified ? refVelocity_ : Vec3{});
    if (background_ == Background::copy) r = u;
    auto apply = [&](label c, const Vec3& o, const Vec3& w) { r[c] = u[c] - cross(w, cc[c] - o); };
    if (solidBody_) {
        if (!host_.meshMoving()) {
            io::refuse("functionObjects",
                       "relativeVelocity " + name_ +
                           ": rotationMode solidBodyRotation with a solver that does not move the mesh");
        }
        const Vec3 omega = sbOmega_->value(host_.time()) * sbAxis_;
        if (sbAllCells_) {
            for (std::size_t c = 0; c < n; ++c) apply(static_cast<label>(c), sbOrigin_, omega);
        } else {
            const auto& zones = host_.caseRef().meshExtras().cellZones;
            for (std::size_t z : sbZones_)
                for (label c : zones[z].labels) apply(c, sbOrigin_, omega);
        }
    } else if (mrf_) {
        const auto frames = fv::activeMrfZones()->frames(host_.time());
        for (const auto& f : frames)
            for (label c : f.cells) apply(c, f.origin, f.Omega);
        if (frames.empty()) host_.log() << io::foamWarningHead() << "relativeVelocity " << name_ << ": No MRF zones applied\n";
    } else {
        const auto& zones = host_.caseRef().meshExtras().cellZones;
        for (const Spec& sp : specs_) {
            if (sp.zone.empty()) {
                for (std::size_t c = 0; c < n; ++c) apply(static_cast<label>(c), sp.origin, sp.omega);
                continue;
            }
            // wordRe: a regular expression when it has regex characters.
            const bool isRe = sp.zone.find_first_of(".*+?|()[]{}^$\\") != std::string::npos;
            std::regex re;
            if (isRe) re = std::regex(sp.zone);
            bool any = false;
            for (const io::Zone& z : zones) {
                if (!(z.name == sp.zone || (isRe && std::regex_match(z.name, re)))) continue;
                any = true;
                for (label c : z.labels) apply(c, sp.origin, sp.omega);
            }
            if (!any) host_.log() << io::foamWarningHead() << "relativeVelocity " << name_ << ": No cellZones matches for name: " << sp.zone << "\n";
        }
    }
    result_->setInternal(r);
    const FvMeshView m = ctx.mesh().view();
    ownerCopy(m, ctx.nInternalFaces(), result_->boundary().size(), result_->internal().data(),
              result_->boundary().data());
}

void RelativeVelocity::write() {
    if (!result_) return;
    if (log_) host_.log() << "relativeVelocity " << name_ << " write: " << resultName_ << "\n";
    writeField(solvers::toFieldData(*result_, dims_, "zeroGradient"));
}

// ============================================================== surfaceInterpolate

SurfaceInterpolate::SurfaceInterpolate(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    // fields ((p pf) (U Uf)): source and result names (v1912, v2412). OpenFOAM 13/14's
    // surfaceInterpolate is a field expression: one `field`, result surfaceInterpolate(<field>)
    // unless `result` names it.
    std::vector<std::vector<std::string>> pairs;
    if (dict.found("field")) {
        const auto field = dict.get<std::string>("field");
        pairs.push_back({field, dict.found("result") ? dict.get<std::string>("result")
                                                   : "surfaceInterpolate(" + field + ")"});
    } else {
        pairs = dict.get<std::vector<std::vector<std::string>>>("fields");
    }
    for (const auto& pair : pairs) {
        if (pair.size() != 2) throw std::runtime_error(dict.path() + ": fields entries are (field result) pairs");
        Result r;
        r.field = pair[0];
        r.result = pair[1];
        const std::string scheme = host.schemes().entry("interpolationSchemes", "interpolate(" + r.field + ")");
        if (scheme != "linear") {
            io::refuse("functionObjects",
                       dict.path() + ": interpolation scheme " + scheme + " for " + r.field + " (linear is supported)");
        }
        results_.push_back(std::move(r));
    }
}

void SurfaceInterpolate::execute() {
    for (Result& r : results_) {
        if (const fv::volScalarField* x = scalarField(r.field)) {
            r.s = std::make_unique<fv::surfaceScalarField>(fv::fvc::interpolate(*x));
        } else if (const fv::volVectorField* v = vectorField(r.field)) {
            r.v = std::make_unique<fv::surfaceVectorField>(fv::fvc::interpolate(*v));
        } else {
            continue;  // OpenFOAM interpolates the listed fields that exist, quietly
        }
        r.dims = dimensionsOf(r.field);
    }
    executed_ = true;
}

void SurfaceInterpolate::write() {
    if (!executed_) execute();
    if (log_)
        host_.log() << "    functionObjects::surfaceInterpolate " << name_ << " writing interpolated surface fields:\n";
    for (Result& r : results_) {
        if (!r.s && !r.v) continue;  // not found when executed
        if (log_) host_.log() << "        " << r.result << "\n";
        io::FieldData d = r.s ? solvers::toFieldData(*r.s, r.dims) : surfaceVectorData(*r.v, r.dims);
        d.extra.remove("oriented");  // an interpolated field is not a flux
        d.name = r.result;
        writeField(d);
    }
    if (log_) host_.log() << "\n";
}

// ============================================================== flux

Flux::Flux(Host& host, std::string name, const io::Dictionary& dict) : FunctionObject(host, std::move(name), dict) {
    field_ = dict.get<std::string>("field");
    resultName_ = dict.getOrDefault<std::string>("result", "interpolate(" + field_ + ")");
    const std::string rho = dict.getOrDefault<std::string>("rho", "none");
    if (rho != "none") io::refuse("functionObjects", dict.path() + ": flux with rho " + rho + " (rho none only)");
}

void Flux::execute() {
    const fv::volVectorField* U = vectorField(field_);
    if (!U) throw std::runtime_error("function object " + name_ + ": " + field_ + " is not a vector field");
    flux_ = std::make_unique<fv::surfaceScalarField>(fv::fvc::flux(*U));
    dims_ = dimensionsOf(field_);
    dims_.exponents[1] += 2;
}

void Flux::write() {
    if (!flux_) execute();
    if (log_) host_.log() << "    functionObjects::flux " << name_ << " writing field: " << resultName_ << "\n";
    io::FieldData d = solvers::toFieldData(*flux_, dims_);
    d.name = resultName_;
    writeField(d);
}

// ============================================================== filmFlux

FilmFlux::FilmFlux(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    if (const std::string film = dict.getOrDefault<std::string>("film", "surfaceFilmProperties");
        film != "surfaceFilmProperties")
        io::refuse("functionObjects",
                   dict.path() + ": filmFlux film " + film + " (the surfaceFilmProperties film only)");
    resultName_ = dict.getOrDefault<std::string>("result", name_ + ":filmFlux");
}

void FilmFlux::execute() {
    const fv::FvContext& ctx = host_.context();
    const fv::surfaceScalarField* phi = ctx.registry().surfaceScalar("phi");
    const fv::volScalarField* magSf = host_.findScalarField("magSf");
    if (!phi || !magSf) throw std::runtime_error("function object " + name_ + ": no surface film here");
    const label nInt = ctx.nInternalFaces();
    if (!height_) {
        height_ = std::make_unique<fv::volScalarField>(ctx, "height", scalar(0), "calculated");
        result_ = std::make_unique<fv::surfaceScalarField>(ctx, resultName_, scalar(0));
        const_cast<fv::FieldRegistry&>(ctx.registry()).add(*result_);
    }
    // height = max(ROOTVSMALL, V/magSf), zeroGradient on every patch but
    // the processor ones (constraint patches keep their type), which take
    // the neighbour cells in correctBoundaryConditions.
    {
        const FvMeshView m = ctx.mesh().view();
        const scalar* a = magSf->internal().data();
        scalar* h = height_->internal().data();
        parallel_for(
            ctx.nCells(), VELA_LAMBDA(label c) {
                const scalar x = m.V[c] / a[c];
                h[c] = scalar(1e-150) < x ? x : scalar(1e-150);  // std::max(1e-150, x)
            });
    }
    ownerCopy(ctx.mesh().view(), nInt, height_->boundary().size(), height_->internal().data(),
              height_->boundary().data());
    if (parallel::active()) height_->evaluateCoupled();
    const fv::surfaceScalarField hf = fv::fvc::interpolate(*height_);
    const scalar* p = phi->values().data();
    const scalar* hv = hf.values().data();
    scalar* r = result_->values().data();
    parallel_for(static_cast<label>(result_->values().size()), VELA_LAMBDA(label f) { r[f] = p[f] / hv[f]; });
}

void FilmFlux::write() {
    if (!result_) execute();
    io::DimensionSet dims;
    dims.exponents[0] = 1;
    dims.exponents[2] = -1;
    writeField(solvers::toFieldData(*result_, dims));
}

// ============================================================== continuityError

ContinuityError::ContinuityError(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    const std::string phi = dict.getOrDefault<std::string>("phi", "phi");
    if (phi != host.phi().name()) throw std::runtime_error(dict.path() + ": phi " + phi + " is not the flux here");
    if (host.compressible()) {
        io::refuse("functionObjects", dict.path() + ": continuityError in a compressible solver (mass flux)");
    }
    // v1912 and v2412 carry the cumulative error on from the start time's
    // state dictionary (0 when there is none).
    if (io::foundationDialect()) return;
    const std::string path =
        host.caseRef().dataDir() + "/" + host.startTimeName() + "/uniform/functionObjects/functionObjectProperties";
    if (!std::filesystem::exists(path)) return;
    const io::Dictionary all = io::readDictionary(path);
    if (const io::Dictionary* own = all.findDict(name_); own && own->found("cumulative"))
        cumulative_ = own->get<double>("cumulative");
}

// OpenFOAM computes the errors when the object writes (its execute does
// nothing), so the cumulative error sums the write times only.
void ContinuityError::execute() {}

void ContinuityError::write() {
    // Volume-weighted averages of deltaT div(phi) and its magnitude.
    const auto d = fv::fvc::div(host_.phi());
    const FvMeshView m = host_.context().mesh().view();
    const scalar* di = d.internal().data();
    const ContinuitySums s = parallel_sum<ContinuitySums>(
        m.nCells, VELA_LAMBDA(label i) {
            const scalar x = di[i];
            return ContinuitySums{(x < 0 ? -x : x) * m.V[i], x * m.V[i], m.V[i]};
        });
    scalar buf[3] = {s.a, s.b, s.v};
    parallel::sum(buf, 3);
    const double dt = host_.deltaT();
    local_ = dt * buf[0] / buf[2];
    global_ = dt * buf[1] / buf[2];
    cumulative_ += global_;
    written_ = true;

    DatFile& f = file("continuityError");
    if (!headerWritten_) {
        // Column titles each start with "# ", padded to the column width.
        f.header("Continuity error");
        const auto pad = [&](const std::string& t) {
            std::string r = "# " + t;
            if (r.size() < static_cast<std::size_t>(f.width())) r.resize(static_cast<std::size_t>(f.width()), ' ');
            return r;
        };
        f.os() << pad("Time") << pad("Local") << pad("Global") << pad("Cumulative") << "\n";
        headerWritten_ = true;
    }
    f.time(host_.timeName());
    f.os() << f.fmt(local_) << "\t" << f.fmt(global_) << "\t" << f.fmt(cumulative_);
    f.endRow();
    if (!log_) return;
    host_.log() << "continuityError " << name_ << " write:\n"
                << "    local = " << host_.num(local_) << "\n"
                << "    global = " << host_.num(global_) << "\n"
                << "    cumulative = " << host_.num(cumulative_) << "\n\n";
}

namespace {
std::string continuityNumber(double x) {
    char b[40];
    std::snprintf(b, sizeof b, "%.16g", x);
    return b;
}
std::string continuityKeyword(const std::string& indent, const std::string& k) {
    std::string s = indent + k;
    s.append(k.size() < 16 ? 16 - k.size() : 1, ' ');
    return s;
}
}  // namespace

// The state dictionary's entry (setProperty at each write), v1912/v2412.
std::string ContinuityError::stateEntry() const {
    if (!written_ || io::foundationDialect()) return {};
    return name_ + "\n{\n" + continuityKeyword("    ", "cumulative") + continuityNumber(cumulative_) + ";\n}\n";
}

// v2412's results (setResult at each write).
std::string ContinuityError::resultsEntry() const {
    if (!written_ || !io::v2412Dialect()) return {};
    std::string s = "    " + name_ + "\n    {\n        scalar\n        {\n";
    const std::array<std::pair<const char*, double>, 3> entries{
        {{"local", local_}, {"global", global_}, {"cumulative", cumulative_}}};
    for (const auto& [k, v] : entries) s += continuityKeyword("            ", k) + continuityNumber(v) + ";\n";
    return s + "        }\n    }\n";
}

// ============================================================== timeInfo

TimeInfo::TimeInfo(Host& host, std::string name, const io::Dictionary& dict, bool foundation)
    : FunctionObject(host, std::move(name), dict), foundation_(foundation) {
    cpu0_ = cpuSeconds();
    wall0_ = std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
    perTimeStep_ = dict.getOrDefault<bool>("perTimeStep", false);
}

void TimeInfo::execute() {}

void TimeStep13::write() {
    DatFile& f = file("timeStep");
    if (!headerWritten_) {
        f.header("Time step");
        f.columnsUnpadded({"deltaT"});
        headerWritten_ = true;
    }
    f.time(host_.timeName());
    f << host_.deltaT();
    f.endRow();
}

void TimeInfo::write() {
    if (foundation_) {
        DatFile& f = file("time");
        if (!headerWritten_) {
            f.header("time");
            if (perTimeStep_)
                f.columns({"cpu", "clock", "cpu/step", "clock/step"});
            else
                f.columns({"cpu", "clock"});
            headerWritten_ = true;
        }
        const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
        f.time(host_.timeName());
        // elapsedCpuTime (the process's, formatted) and elapsedClockTime
        // (whole seconds, an integer).
        const double cpu = cpuSeconds(), clock = std::floor(wall - wall0_);
        f << cpu;
        f.os() << '\t' << static_cast<long long>(clock);
        if (perTimeStep_) {
            f << cpu - cpuPrev_;
            f.os() << '\t' << static_cast<long long>(clock - clockPrev_);
            cpuPrev_ = cpu;
            clockPrev_ = clock;
        }
        f.endRow();
        return;
    }
    DatFile& f = file("timeInfo");
    if (!headerWritten_) {
        if (perTimeStep_)
            f.columns({"cpuTime", "clockTime", "cpu/step", "clock/step"});
        else
            f.columns({"cpuTime", "clockTime"});
        headerWritten_ = true;
    }
    const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
    f.time(host_.timeName());
    // OpenFOAM's clockTime counts whole seconds.
    const double cpu = cpuSeconds() - cpu0_, clock = std::floor(wall - wall0_);
    f << cpu << clock;
    if (perTimeStep_) {
        f << cpu - cpuPrev_ << clock - clockPrev_;
        cpuPrev_ = cpu;
        clockPrev_ = clock;
    }
    f.endRow();
}

}  // namespace vela::functionObjects

namespace vela::functionObjects {

// ============================================================== runTimeControl

namespace {

// Whether the start time holds function-object state of `name` (a restart).
bool hasRestartState(const Host& host, const std::string& name) {
    const std::string state =
        host.caseRef().dataDir() + "/" + host.startTimeName() + "/uniform/functionObjects/functionObjectProperties";
    if (!std::filesystem::exists(state)) return false;
    return io::readDictionary(state).isDict(name);
}

}  // namespace

RunTimeControl::RunTimeControl(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    // (v2412's form from v2206: canRestart, conditions reset at a trigger,
    // valueAverageBase averages)
    v2412_ = io::v2412Dialect() || io::esiSince(2206);
    wall0_ = std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
    const io::Dictionary& conds = dict.subDict("conditions");
    int ungrouped = -1;
    for (const auto& key : conds.keys()) {
        const io::Dictionary& c = conds.subDict(key);
        if (!c.getOrDefault<bool>("active", true)) continue;
        Condition k;
        k.name = key;
        k.type = c.get<std::string>("type");
        // Conditions with one groupID must all hold; each group (and each
        // condition without one) stops the run on its own.
        k.group = c.getOrDefault<int>("groupID", ungrouped--);
        if (k.type == "equationInitialResidual") {
            k.fields = c.get<std::vector<std::string>>("fields");
            k.value = c.get<double>("value");
            const std::string mode = c.get<std::string>("mode");
            if (mode != "minimum" && mode != "maximum") {
                throw std::runtime_error(c.path() + ": mode " + mode + " (minimum or maximum)");
            }
            k.maximum = mode == "maximum";
        } else if (k.type == "equationMaxIter") {
            k.fields = c.get<std::vector<std::string>>("fields");
            k.value = c.get<double>("threshold");
        } else if (k.type == "maxDuration") {
            k.value = c.get<double>("duration");
            k.resetOnRestart = c.getOrDefault<bool>("resetOnRestart", false);
        } else if (k.type == "minTimeStep") {
            k.value = c.get<double>("minValue");
        } else if (k.type == "average") {
            k.functionObject = c.get<std::string>("functionObject");
            k.fields = c.get<std::vector<std::string>>("fields");
            k.value = v2412_ ? c.getOrDefault<double>("tolerance", -1) : c.get<double>("tolerance");
            k.window = c.getOrDefault<double>("window", -1);
            k.resetOnRestart = c.getOrDefault<bool>("resetOnRestart", false);
            if (k.window > 0) {
                const std::string w = c.get<std::string>("windowType");
                if (w == "none") {
                    k.windowType = 0;
                } else if (w == "approximate") {
                    k.windowType = 1;
                } else if (w == "exact") {
                    k.windowType = 2;
                } else {
                    throw std::runtime_error(c.path() + "/windowType: " + w + " (none, approximate or exact)");
                }
            }
            if (!v2412_ && !k.resetOnRestart && hasRestartState(host, name_)) {
                io::refuse("functionObjects", c.path() +
                                                  ": runTimeControl average condition continued from the "
                                                  "state of a restart (start without the function object state)");
            }
            k.nIterStartUp = c.getOrDefault<label>("nIterStartUp", 10);
            k.totalTime.assign(k.fields.size(), 0.0);
            k.mean.assign(k.fields.size(), {});
            k.windowTimes.assign(k.fields.size(), {});
            k.windowValues.assign(k.fields.size(), {});
        } else {
            io::refuse("functionObjects", c.path() + ": runTimeControl condition " + k.type +
                                              " (equationInitialResidual, equationMaxIter, maxDuration, "
                                              "minTimeStep and average are supported)");
        }
        conditions_.push_back(std::move(k));
    }
    const std::string action = dict.getOrDefault<std::string>("satisfiedAction", "end");
    if (action == "setTrigger") {
        setTrigger_ = true;
        trigger_ = dict.get<label>("trigger");
    } else if (action != "end") {
        throw std::runtime_error(dict.path() + "/satisfiedAction: " + action + " (end or setTrigger)");
    }
    if (dict.getOrDefault<label>("nWriteStep", 0) > 0)
        io::refuse("functionObjects", dict.path() + "/nWriteStep: runTimeControl write steps before stopping");
    if (v2412_) readRestart2412();
    // maxDuration counts simulated time from the time it was first
    // checked, kept as the condition's startTime in the state and continued
    // by a restart unless resetOnRestart (every OpenFOAM release).
    const std::string state =
        host.caseRef().dataDir() + "/" + host.startTimeName() + "/uniform/functionObjects/functionObjectProperties";
    if (std::filesystem::exists(state)) {
        const io::Dictionary all = io::readDictionary(state);
        if (const io::Dictionary* own = all.findDict(name_)) {
            for (Condition& c : conditions_)
                if (c.type == "maxDuration" && !c.resetOnRestart)
                    if (const io::Dictionary* cd = own->findDict(c.name))
                        if (cd->found("startTime")) c.startTime = c.keptStart = cd->get<double>("startTime");
            // (before v2206: a control that set its trigger stays off)
            if (!v2412_ && own->found("active")) {
                active_ = stateActive_ = own->get<bool>("active");
                stateSet_ = true;
            }
        }
    }
}

// v1912 averageCondition::apply: each field's mean over time (windowType
// none: running mean; approximate: running mean over the window, totalTime
// counted twice per step as v1912 does; exact: v1912's window sum), and
// satisfied when every |mean - value| is within the tolerance after
// nIterStartUp calls.
bool RunTimeControl::applyAverage(Condition& c, std::string& detail) {
    bool satisfied = c.iter > c.nIterStartUp;
    ++c.iter;
    const double dt = host_.deltaT();
    detail += "    average: " + c.name + " averages:\n";
    const auto fo = host_.functionObjectsByName.find(c.functionObject);
    std::size_t unprocessed = 0;
    std::string warn;
    for (std::size_t i = 0; i < c.fields.size(); ++i) {
        c.totalTime[i] += dt;
        const std::vector<double>* found = nullptr;
        if (fo != host_.functionObjectsByName.end()) {
            const auto& res = fo->second->namedResults();
            const auto r = res.find(c.fields[i]);
            if (r != res.end() && (r->second.size() == 1 || r->second.size() == 3)) found = &r->second;
        }
        if (!found) {
            ++unprocessed;
            warn += "        " + c.fields[i] + "\n";
            continue;
        }
        const std::vector<double>& cur = *found;
        std::vector<double>& mean = c.mean[i];
        if (mean.size() != cur.size()) mean.assign(cur.size(), 0.0);
        if (c.windowType == 0 || c.window <= 0) {
            const double Dt = c.totalTime[i];
            const double alpha = (Dt - dt) / Dt, beta = dt / Dt;
            for (std::size_t k = 0; k < cur.size(); ++k) mean[k] = alpha * mean[k] + beta * cur[k];
        } else if (c.windowType == 1) {
            const double Dt = c.totalTime[i];
            double alpha = (Dt - dt) / Dt, beta = dt / Dt;
            if (Dt - dt >= c.window) {
                alpha = (c.window - dt) / c.window;
                beta = dt / c.window;
            } else {
                satisfied = false;
            }
            for (std::size_t k = 0; k < cur.size(); ++k) mean[k] = alpha * mean[k] + beta * cur[k];
            c.totalTime[i] += dt;
        } else {
            std::vector<double>& times = c.windowTimes[i];
            std::vector<std::vector<double>>& values = c.windowValues[i];
            for (double& t : times) t += dt;
            while (!times.empty() && times.front() > c.window) {
                times.erase(times.begin());
                values.erase(values.begin());
            }
            times.push_back(dt);
            values.push_back(cur);
            std::vector<double> m(cur.size(), 0.0), old(cur.size(), 0.0);
            for (std::size_t j = 0; j < times.size(); ++j) {
                for (std::size_t k = 0; k < cur.size(); ++k) {
                    m[k] += times[j] * values[j][k];
                    if (j) m[k] -= times[j] * old[k];
                }
                old = values[j];
            }
            for (double& x : m) x /= times.front();
            mean = m;
        }
        double delta = 0;
        for (std::size_t k = 0; k < cur.size(); ++k) delta += (mean[k] - cur[k]) * (mean[k] - cur[k]);
        delta = std::sqrt(delta);
        std::string mv = host_.num(mean[0]);
        if (mean.size() == 3) mv = "(" + host_.num(mean[0]) + " " + host_.num(mean[1]) + " " + host_.num(mean[2]) + ")";
        detail += "        " + c.fields[i] + "Mean: " + mv + ", delta: " + host_.num(delta) + "\n";
        if (delta > c.value) satisfied = false;
    }
    if (unprocessed) {
        detail += "--> FOAM Warning : From function object: " + c.functionObject + "\nUnprocessed fields:\n" + warn;
        if (unprocessed == c.fields.size()) satisfied = false;
    }
    detail += "\n";
    return satisfied;
}

namespace {

// A number as v2412's text tokens keep it (writePrecision digits).
double rtcAtPrecision(double x, int p) {
    char b[48];
    std::snprintf(b, sizeof b, "%.*g", p, x);
    return std::strtod(b, nullptr);
}
std::string rtcNumber(double x) {
    char b[40];
    std::snprintf(b, sizeof b, "%.16g", x);
    return b;
}
std::string rtcKeyword(const std::string& indent, const std::string& k) {
    std::string s = indent + k;
    s.append(k.size() < 16 ? 16 - k.size() : 1, ' ');
    return s;
}
std::string rtcValue(const std::vector<double>& v) {
    if (v.size() == 1) return rtcNumber(v[0]);
    std::string s = "(";
    for (double x : v) s += " " + rtcNumber(x);
    return s + " )";
}
std::vector<double> rtcNumbers(const io::Dictionary& d, const std::string& key) {
    std::vector<double> out;
    for (const io::Token& t : d.lookupStream(key))
        if (t.isNumber()) out.push_back(t.number());
    return out;
}

}  // namespace

// valueAverageBase::calculate for one condition (v2412): totalTime grows
// by deltaT first; the mean is this object's result <field>Mean (shared by
// its conditions), non-scalar ones read back from text at writePrecision,
// as are non-scalar current values and an exact window's stored entries.
bool RunTimeControl::applyAverage2412(Condition& c, std::string& detail) {
    bool satisfied = c.iter > c.nIterStartUp;
    ++c.iter;
    const double dt = host_.deltaT();
    const int P = std::max(1, host_.caseRef().control().writePrecision);
    detail += "    runTimeControl: " + c.name + " averages:\n";
    const auto fo = host_.functionObjectsByName.find(c.functionObject);
    std::size_t unprocessed = 0;
    std::string warn;
    for (std::size_t i = 0; i < c.fields.size(); ++i) {
        c.totalTime[i] += dt;
        const std::vector<double>* found = nullptr;
        if (fo != host_.functionObjectsByName.end()) {
            const auto& res = fo->second->namedResults();
            const auto r = res.find(c.fields[i]);
            if (r != res.end() && (r->second.size() == 1 || r->second.size() == 3)) found = &r->second;
        }
        if (!found) {
            ++unprocessed;
            warn += "        " + c.fields[i] + "\n";
            continue;
        }
        std::vector<double> cur = *found;
        const bool asText = cur.size() > 1;
        if (asText)
            for (double& x : cur) x = rtcAtPrecision(x, P);
        const std::string meanName = c.fields[i] + "Mean";
        auto mit =
            std::find_if(means2412_.begin(), means2412_.end(), [&](const auto& m) { return m.first == meanName; });
        std::vector<double> mean = mit != means2412_.end() ? mit->second : std::vector<double>{};
        if (mean.size() != cur.size()) mean.assign(cur.size(), 0.0);
        if (asText)
            for (double& x : mean) x = rtcAtPrecision(x, P);
        const double Dt = c.totalTime[i];
        if (c.window <= 0 || c.windowType == 0) {
            const double beta = dt / Dt;
            for (std::size_t k = 0; k < cur.size(); ++k) mean[k] = (1 - beta) * mean[k] + beta * cur[k];
        } else if (c.windowType == 1) {
            double beta = dt / Dt;
            if (Dt - dt >= c.window)
                beta = dt / c.window;
            else
                satisfied = false;
            for (std::size_t k = 0; k < cur.size(); ++k) mean[k] = (1 - beta) * mean[k] + beta * cur[k];
        } else {
            std::vector<double>& times = c.windowTimes[i];
            std::vector<std::vector<double>>& values = c.windowValues[i];
            for (double& t : times) t += dt;
            while (!times.empty() && times.front() > c.window) {
                times.erase(times.begin());
                values.erase(values.begin());
            }
            times.push_back(dt);
            values.push_back(cur);
            std::fill(mean.begin(), mean.end(), 0.0);
            for (std::size_t k = 0; k < cur.size(); ++k) {
                for (std::size_t j = 0; j < times.size(); ++j) {
                    mean[k] += times[j] * values[j][k];
                    if (j) mean[k] -= times[j] * values[j - 1][k];
                }
                mean[k] /= times.front();
            }
            for (double& t : times) t = rtcAtPrecision(t, P);
            for (auto& v : values)
                for (double& x : v) x = rtcAtPrecision(x, P);
        }
        double d2 = 0;
        for (std::size_t k = 0; k < cur.size(); ++k) d2 += (mean[k] - cur[k]) * (mean[k] - cur[k]);
        const double delta = std::sqrt(d2);
        std::string mv = host_.num(mean[0]);
        if (mean.size() == 3) mv = "(" + host_.num(mean[0]) + " " + host_.num(mean[1]) + " " + host_.num(mean[2]) + ")";
        detail += "        " + meanName + ": " + mv + ", delta: " + host_.num(delta) + "\n";
        if (mit != means2412_.end())
            mit->second = mean;
        else
            means2412_.emplace_back(meanName, mean);
        if (c.value > 0 && delta > c.value) satisfied = false;
    }
    if (unprocessed) {
        detail += "--> FOAM Warning : From function object: " + c.functionObject + "\nUnprocessed fields:\n" + warn;
        if (unprocessed == c.fields.size()) satisfied = false;
    }
    detail += "\n";
    return satisfied;
}

// averageCondition::reset (v2412): the fields' state cleared, iter 0; the
// means (results) stay.
void RunTimeControl::resetCondition(Condition& c) const {
    if (c.type == "maxDuration") c.startTime = -1;  // (counts again from its next check)
    if (c.type != "average") return;
    std::fill(c.totalTime.begin(), c.totalTime.end(), 0.0);
    for (auto& t : c.windowTimes) t.clear();
    for (auto& v : c.windowValues) v.clear();
    c.iter = 0;
}

// v2412 restart: active/canRestart, each average condition's fields
// (totalTime, an exact window's entries; cleared with resetOnRestart) and
// iter (read even then), and the means among this object's results.
void RunTimeControl::readRestart2412() {
    const std::string path =
        host_.caseRef().dataDir() + "/" + host_.startTimeName() + "/uniform/functionObjects/functionObjectProperties";
    if (!std::filesystem::exists(path)) return;
    const io::Dictionary all = io::readDictionary(path);
    if (const io::Dictionary* res = all.findDict("cdf7e925f5746741c316f5fbcf39ad0dfca90775"))
        if (const io::Dictionary* own = res->findDict(name_))
            for (const char* t : {"scalar", "vector"})
                if (const io::Dictionary* td = own->findDict(t))
                    for (const std::string& k : td->keys()) means2412_.emplace_back(k, rtcNumbers(*td, k));
    const io::Dictionary* own = all.findDict(name_);
    if (!own) return;
    if (own->found("active")) {
        active_ = stateActive_ = own->get<bool>("active");
        stateSet_ = true;
    }
    if (own->found("canRestart")) canRestart_ = stateCanRestart_ = own->get<bool>("canRestart");
    for (Condition& c : conditions_) {
        if (c.type != "average") continue;
        const io::Dictionary* cd = own->findDict(c.name);
        if (!cd) continue;
        if (cd->found("iter")) c.iter = cd->get<label>("iter");
        if (c.resetOnRestart) continue;
        for (std::size_t i = 0; i < c.fields.size(); ++i) {
            const io::Dictionary* fd = cd->findDict(c.fields[i]);
            if (!fd) continue;
            if (fd->found("totalTime")) c.totalTime[i] = fd->get<double>("totalTime");
            if (c.windowType != 2 || !fd->found("windowTimes")) continue;
            const std::vector<double> t = rtcNumbers(*fd, "windowTimes");
            const std::vector<double> v = rtcNumbers(*fd, "windowValues");
            const std::size_t n = t.empty() ? 0 : static_cast<std::size_t>(t[0]);
            if (n == 0 || t.size() != n + 1 || v.empty() || (v.size() - 1) % n != 0)
                throw std::runtime_error(path + ": " + name_ + "/" + c.name + "/" + c.fields[i] +
                                         ": unreadable window");
            const std::size_t nc = (v.size() - 1) / n;
            for (std::size_t j = 0; j < n; ++j) {
                c.windowTimes[i].push_back(t[1 + j]);
                c.windowValues[i].emplace_back(v.begin() + static_cast<std::ptrdiff_t>(1 + j * nc),
                                               v.begin() + static_cast<std::ptrdiff_t>(1 + (j + 1) * nc));
            }
        }
    }
}

// The v2412 state dictionary entry: a dictionary per condition (the
// average conditions' fields and iter), then active/canRestart once a
// trigger was set.
std::string RunTimeControl::stateEntry() const {
    if (!v2412_) {
        // Before v2412's state form: maxDuration's start, and active once
        // the trigger was set.
        std::string s;
        for (const Condition& c : conditions_)
            if (c.type == "maxDuration" && c.keptStart >= 0)
                s += "    " + c.name + "\n    {\n" + rtcKeyword("        ", "startTime") + rtcNumber(c.keptStart) +
                     ";\n    }\n";
        if (stateSet_) s += rtcKeyword("    ", "active") + (stateActive_ ? "1" : "0") + ";\n";
        return s.empty() ? s : name_ + "\n{\n" + s + "}\n";
    }
    std::string s = name_ + "\n{\n";
    for (const Condition& c : conditions_) {
        s += "    " + c.name + "\n    {\n";
        if (c.type == "maxDuration" && c.keptStart >= 0)
            s += rtcKeyword("        ", "startTime") + rtcNumber(c.keptStart) + ";\n";
        if (c.type == "average") {
            for (std::size_t i = 0; i < c.fields.size(); ++i) {
                s += "        " + c.fields[i] + "\n        {\n";
                if (c.windowType == 2 && !c.windowTimes[i].empty()) {
                    const auto& t = c.windowTimes[i];
                    s += rtcKeyword("            ", "windowTimes") + std::to_string(t.size()) + " (";
                    for (double x : t) s += " " + rtcNumber(x);
                    s += " );\n" + rtcKeyword("            ", "windowValues") + std::to_string(t.size()) + " (";
                    for (const auto& v : c.windowValues[i]) s += " " + rtcValue(v);
                    s += " );\n";
                }
                if (c.iter >= 0) s += rtcKeyword("            ", "totalTime") + rtcNumber(c.totalTime[i]) + ";\n";
                s += "        }\n";
            }
            if (c.iter >= 0) s += rtcKeyword("        ", "iter") + std::to_string(c.iter) + ";\n";
        }
        s += "    }\n";
    }
    if (stateSet_) {
        s += rtcKeyword("    ", "active") + (stateActive_ ? "1" : "0") + ";\n";
        s += rtcKeyword("    ", "canRestart") + (stateCanRestart_ ? "1" : "0") + ";\n";
    }
    return s + "}\n";
}

// v2412 results: the means, by type in the order they appeared.
std::string RunTimeControl::resultsEntry() const {
    if (!v2412_ || means2412_.empty()) return {};
    const int P = std::max(1, host_.caseRef().control().writePrecision);
    std::string sc, ve;
    bool scalarFirst = true, seen = false;
    for (const auto& [k, m] : means2412_) {
        if (!seen) scalarFirst = m.size() == 1;
        seen = true;
        if (m.size() == 1) {
            sc += rtcKeyword("            ", k) + rtcNumber(m[0]) + ";\n";
        } else {
            std::vector<double> r = m;
            for (double& x : r) x = rtcAtPrecision(x, P);
            ve += rtcKeyword("            ", k) + rtcValue(r) + ";\n";
        }
    }
    std::string blocks[2] = {sc.empty() ? "" : "        scalar\n        {\n" + sc + "        }\n",
                             ve.empty() ? "" : "        vector\n        {\n" + ve + "        }\n"};
    return "    " + name_ + "\n    {\n" + (scalarFirst ? blocks[0] + blocks[1] : blocks[1] + blocks[0]) + "    }\n";
}

void RunTimeControl::execute() {
    if (host_.postProcessing()) return;
    // v2412: a control that set its trigger runs again from the next step
    // (canRestart), its conditions reset.
    if (v2412_ && canRestart_) {
        active_ = true;
        canRestart_ = false;
    }
    if (!active_) return;
    std::ostream& log = host_.log();
    const long long index = host_.timeIndex();
    const auto& perf = host_.solverPerformance();
    std::string detail;
    std::map<int, bool> groups;
    std::vector<const Condition*> met;
    for (Condition& c : conditions_) {
        bool ok = false;
        if (c.type == "equationInitialResidual" || c.type == "equationMaxIter") {
            // OpenFOAM v1912 checks residuals from the third time index and
            // iteration counts from the second.
            const bool residual = c.type == "equationInitialResidual";
            if (index >= (residual ? 3 : 2)) {
                ok = true;
                std::string lines;
                for (const std::string& f : c.fields) {
                    const auto it = perf.find(f);
                    if (it == perf.end() || it->second.empty()) {
                        ok = false;
                        continue;
                    }
                    double r = 0;
                    long long n = 0;
                    for (const auto& comp : it->second.front()) {
                        r = std::max(r, static_cast<double>(comp.initialResidual));
                        n = std::max(n, static_cast<long long>(comp.nIterations));
                    }
                    if (residual) {
                        ok = ok && (c.maximum ? r > c.value : r < c.value);
                        lines = "    field: " + f + ", residual: " + host_.num(r) + "\n" + lines;
                    } else {
                        ok = ok && static_cast<double>(n) > c.value;
                        lines = "    field: " + f + ", iterations: " + std::to_string(n) + "\n" + lines;
                    }
                }
                if (ok) {
                    detail += c.type + ": " + c.name + ": satisfied using threshold value: " + host_.num(c.value) +
                              "\n" + lines + "\n";
                }
            }
        } else if (c.type == "maxDuration") {
            // Simulated time since the first check (OpenFOAM's
            // maxDurationCondition), not the clock.
            if (c.startTime < 0) c.startTime = c.keptStart = host_.time();
            const double elapsed = host_.time() - c.startTime;
            ok = elapsed >= c.value;
            detail += "    maxDuration: " + c.name + "\n        Completed " + host_.num(elapsed) + " out of " +
                      host_.num(c.value) + "\n";
        } else if (c.type == "minTimeStep") {
            ok = host_.deltaT() < c.value;
        } else if (c.type == "average") {
            ok = v2412_ ? applyAverage2412(c, detail) : applyAverage(c, detail);
        }
        auto g = groups.find(c.group);
        groups[c.group] = (g == groups.end() ? true : g->second) && ok;
        if (ok) met.push_back(&c);
        // v2412: a satisfied condition outside the groups ends the loop
        // (the later conditions are not applied this step).
        if (v2412_ && ok && c.group < 0) break;
    }
    bool stop = false;
    for (const auto& [g, all] : groups) stop = stop || all;
    if (log_) {
        log << "runTimeControl " << name_ << " output:\n" << detail;
        if (!stop) {
            log << "    Conditions not met\n\n";
        } else {
            for (const Condition* c : met) log << "    " << c->type << ": " << c->name << " condition satisfied\n";
            if (setTrigger_)
                log << "    Setting trigger " << trigger_ << "\n\n";
            else
                log << "    Stopping calculation\n    Writing fields\n\n";
        }
    }
    if (!stop) return;
    if (setTrigger_) {
        // v1912: the trigger index only grows; the control then stops.
        if (trigger_ > host_.triggerIndex) host_.triggerIndex = trigger_;
        active_ = false;
        stateSet_ = true;  // (every version records active false)
        stateActive_ = false;
        if (v2412_) {
            // v2412 records active/canRestart and resets the conditions.
            canRestart_ = true;
            stateSet_ = true;
            stateActive_ = false;
            stateCanRestart_ = true;
            for (Condition& c : conditions_) resetCondition(c);
        }
        return;
    }
    host_.requestStop();
}

}  // namespace vela::functionObjects

namespace vela::functionObjects {

namespace {

constexpr double kGreatExt = 1e300;
constexpr double kSmallV2412 = 1e-15;  // OpenFOAM SMALL (double)

std::string fmtGeneral(double v, int precision) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*g", precision, v);
    return buf;
}

// Values compared with the threshold (host): a scalar field's own (signed)
// values, a vector field's magnitudes, as in OpenFOAM v1912.
bool magnitudes(const fv::volScalarField* s, const fv::volVectorField* v, std::vector<double>& cells,
                std::vector<double>& boundary) {
    cells.clear();
    boundary.clear();
    if (s) {
        for (scalar x : s->internalToHost()) cells.push_back(static_cast<double>(x));
        for (scalar x : s->boundaryToHost()) boundary.push_back(static_cast<double>(x));
        return true;
    }
    if (v) {
        for (const Vec3& x : v->internalToHost()) cells.push_back(static_cast<double>(mag(x)));
        for (const Vec3& x : v->boundaryToHost()) boundary.push_back(static_cast<double>(mag(x)));
        return true;
    }
    return false;
}

}  // namespace

// ============================================================== fieldExtents

FieldExtents::FieldExtents(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    fields_ = dict.get<std::vector<std::string>>("fields");
    for (const std::string& f : fields_) {
        if (f.find_first_of(".*+?|()[]{}^$\\") != std::string::npos)
            io::refuse("functionObjects", dict.path() + ": field pattern " + f + " (list the fields by name)");
    }
    // OpenFOAM v1912 writes the fields in sorted order.
    std::sort(fields_.begin(), fields_.end());
    threshold_ = dict.get<double>("threshold");
    internal_ = dict.getOrDefault<bool>("internalField", true);
    if (dict.findEntry("referencePosition")) ref_ = dict.get<Vec3>("referencePosition");
    const auto& pl = host.context().patches();
    if (dict.findEntry("patches")) {
        patches_ = selectPatches(dict.get<std::vector<std::string>>("patches"));
    } else {
        for (std::size_t i = 0; i < pl.size(); ++i) {
            const std::string& t = pl[i].type;
            if (t != "empty" && t != "processor" && t != "processorCyclic") patches_.push_back(static_cast<label>(i));
        }
    }
    const MeshGeometry geo = computeGeometry(host.polyMesh());
    cellCentres_ = geo.cellCentres;
    faceCentres_ = geo.faceCentres;
}

void FieldExtents::attachMesh() {
    const MeshGeometry geo = computeGeometry(host_.polyMesh());
    cellCentres_ = geo.cellCentres;
    faceCentres_ = geo.faceCentres;
}

void FieldExtents::execute() {}

void FieldExtents::write() {
    const PolyMesh& mesh = host_.polyMesh();
    const auto& pl = host_.context().patches();
    const label nIntFv = host_.context().nInternalFaces();
    DatFile& f = file("fieldExtents");
    if (!headerWritten_) {
        f.header("Field extents");
        f.headerValue("Reference position", f.fmt(ref_));
        f.headerValue("Threshold", f.fmt(threshold_));
        std::vector<std::string> cols;
        for (const std::string& fld : fields_) {
            if (internal_) cols.push_back(fld + "_internal");
            for (label i : patches_) cols.push_back(fld + "_" + pl[static_cast<std::size_t>(i)].name);
        }
        f.columns(cols);
        headerWritten_ = true;
    }
    std::ostream& log = host_.log();
    if (log_) log << "fieldExtents " << name_ << " write:\n";
    // Box of the points whose value (|U| for vectors) reaches the threshold, relative to the
    // reference position; zero when there is none.
    auto box = [&](const std::vector<Vec3>& pts, const std::vector<double>& m, std::size_t off, std::size_t n,
                   const std::vector<std::size_t>* map) {
        constexpr scalar big = std::numeric_limits<scalar>::max();
        scalar lo[3] = {big, big, big}, hi[3] = {-big, -big, -big};
        for (std::size_t k = 0; k < n; ++k) {
            if (m[off + k] < threshold_) continue;
            const Vec3 x = pts[map ? (*map)[k] : off + k] - ref_;
            const scalar c[3] = {x.x, x.y, x.z};
            for (int d = 0; d < 3; ++d) {
                lo[d] = std::min(lo[d], c[d]);
                hi[d] = std::max(hi[d], c[d]);
            }
        }
        for (int d = 0; d < 3; ++d) {
            lo[d] = parallel::min(lo[d]);
            hi[d] = parallel::max(hi[d]);
        }
        if (lo[0] > hi[0]) return std::pair<Vec3, Vec3>{Vec3{}, Vec3{}};
        return std::pair<Vec3, Vec3>{Vec3{lo[0], lo[1], lo[2]}, Vec3{hi[0], hi[1], hi[2]}};
    };
    auto vec = [&](const Vec3& v) { return "(" + host_.num(v.x) + " " + host_.num(v.y) + " " + host_.num(v.z) + ")"; };
    for (const std::string& fld : fields_) {
        std::vector<double> mc, mb;
        if (!magnitudes(scalarField(fld), vectorField(fld), mc, mb)) {
            io::notices().ignored(dict_.sourceName(), "functions/" + name_ + "/fields/" + fld,
                                  "fieldExtents: field " + fld + " not found");
            continue;
        }
        if (log_) log << "field: " << fld << "\n";
        f.time(host_.timeName());
        if (internal_) {
            const auto b = box(cellCentres_, mc, 0, mc.size(), nullptr);
            f.os() << f.fmt(b.first) << " " << f.fmt(b.second);
            if (log_) log << "    internal field: " << vec(b.first) << " " << vec(b.second) << "\n";
        }
        for (label i : patches_) {
            const auto& fp = pl[static_cast<std::size_t>(i)];
            const Patch& pp = mesh.patches[static_cast<std::size_t>(i)];
            std::vector<std::size_t> map(static_cast<std::size_t>(fp.size));
            for (label k = 0; k < fp.size; ++k)
                map[static_cast<std::size_t>(k)] = static_cast<std::size_t>(pp.start + k);
            const auto b = box(faceCentres_, mb, static_cast<std::size_t>(fp.start - nIntFv),
                               static_cast<std::size_t>(fp.size), &map);
            f.os() << f.fmt(b.first) << " " << f.fmt(b.second);
            if (log_) log << "    patch " << fp.name << ": " << vec(b.first) << " " << vec(b.second) << "\n";
        }
        f.endRow();
    }
    if (log_) log << "\n";
}

// ============================================================== histogram

Histogram::Histogram(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    field_ = dict.get<std::string>("field");
    if (io::esiSince(2212)) {
        // Since v2212: histogram models (histogramModel), one histogram.dat table.
        model_ = dict.get<std::string>("model");
        if (model_ == "equalBinWidth") {
            nBins_ = static_cast<int>(dict.get<double>("nBins"));  // read as a scalar, kept as a label
            if (nBins_ < 1) throw std::runtime_error(dict.path() + ": nBins cannot be negative or zero");
            min_ = dict.getOrDefault<double>("min", kGreatExt);
            max_ = dict.getOrDefault<double>("max", -kGreatExt);
        } else if (model_ == "unequalBinWidth") {
            io::TokenStream ts(dict.lookupStream("ranges"), dict.path() + "/ranges");
            ts.expectPunct('(');
            while (!ts.peek().isPunct(')')) {
                double a = 0, b = 0;
                ts.expectPunct('(');
                io::readValue(ts, a);
                io::readValue(ts, b);
                ts.expectPunct(')');
                if (!(a <= b)) throw std::runtime_error(dict.path() + "/ranges: invalid range");
                ranges_.emplace_back(a, b);
            }
            ts.expectPunct(')');
            nBins_ = static_cast<int>(ranges_.size());
            if (nBins_ < 1) throw std::runtime_error(dict.path() + "/ranges: invalid number of histogram bins");
        } else {
            throw std::runtime_error(dict.path() + "/model: unknown histogram model " + model_ +
                                     " (equalBinWidth, unequalBinWidth)");
        }
        volumes_ = computeGeometry(host.polyMesh()).cellVolumes;
        return;
    }
    nBins_ = dict.get<int>("nBins");
    if (nBins_ < 1) throw std::runtime_error(dict.path() + ": nBins must be positive");
    hasMin_ = dict.readIfPresent("min", min_);
    hasMax_ = dict.readIfPresent("max", max_);
    const std::string format = dict.get<std::string>("setFormat");
    if (format != "raw") io::refuse("functionObjects", dict.path() + ": setFormat " + format + " (raw is supported)");
    volumes_ = computeGeometry(host.polyMesh()).cellVolumes;
}

void Histogram::attachMesh() { volumes_ = computeGeometry(host_.polyMesh()).cellVolumes; }

void Histogram::execute() {}

// OpenFOAM v2412's histogram models: bins of cell volume fractions and
// cell counts, a row per bin (time, |bin mid point|, count, fraction) in
// postProcessing/<name>/<start>/histogram.dat, none when no cell is binned.
void Histogram::writeV2412(const std::vector<scalar>& x) {
    const std::size_t n = static_cast<std::size_t>(nBins_);
    std::vector<double> mid(n, 0);
    std::vector<scalar> vol(n, 0), count(n, 0);
    if (model_ == "equalBinWidth") {
        double lo = min_, hi = max_;
        if (hi == -kGreatExt) {
            hi = -kGreatExt;
            for (scalar v : x) hi = std::max(hi, static_cast<double>(v));
            hi = parallel::max(static_cast<scalar>(hi));
            if (lo == kGreatExt) {
                for (scalar v : x) lo = std::min(lo, static_cast<double>(v));
                lo = parallel::min(static_cast<scalar>(lo));
            }
        } else if (lo == kGreatExt) {
            lo = 0;
        }
        if (!(lo <= hi)) throw std::runtime_error("histogram " + name_ + ": invalid histogram range");
        const double delta = (hi - lo) / nBins_;
        double m = lo + 0.5 * delta;
        for (std::size_t b = 0; b < n; ++b, m += delta) mid[b] = std::abs(m);
        for (std::size_t c = 0; c < x.size(); ++c) {
            // Truncated towards zero (values just below min go to bin 0).
            const long long b = static_cast<long long>((static_cast<double>(x[c]) - lo) / delta);
            if (b < 0 || b >= nBins_) continue;
            vol[static_cast<std::size_t>(b)] += volumes_[c];
            count[static_cast<std::size_t>(b)] += 1;
        }
    } else {
        for (std::size_t b = 0; b < n; ++b) mid[b] = std::abs(0.5 * (ranges_[b].first + ranges_[b].second));
        for (std::size_t c = 0; c < x.size(); ++c) {
            const double v = static_cast<double>(x[c]);
            for (std::size_t b = 0; b < n; ++b) {
                if (v >= ranges_[b].first && v < ranges_[b].second) {
                    vol[b] += volumes_[c];
                    count[b] += 1;
                    break;
                }
            }
        }
    }
    if (parallel::nRanks() > 1) {
        parallel::sum(vol.data(), nBins_);
        parallel::sum(count.data(), nBins_);
    }
    if (log_) host_.log() << "histogram " << name_ << " write:\n\n";
    DatFile& f = file("histogram");
    if (!headerWritten_) {
        f.header("Histogram");
        f.columns({"binMidPoints", "dataCounts", "dataValues"});
        headerWritten_ = true;
    }
    if (!parallel::master()) return;
    double total = 0;
    for (scalar v : vol) total += v;
    if (total < kSmallV2412) return;
    // (writeFile's stream: scientific at writePrecision.)
    const std::string t = f.fmt(host_.time());
    for (std::size_t b = 0; b < n; ++b)
        f.os() << t << "\t" << f.fmt(mid[b]) << "\t" << std::llround(static_cast<double>(count[b])) << "\t"
               << f.fmt(vol[b] / total) << "\n";
    f.os() << std::flush;
}

void Histogram::write() {
    const fv::volScalarField* s = scalarField(field_);
    if (!s) throw std::runtime_error("function object " + name_ + ": " + field_ + " is not a scalar field");
    const std::vector<scalar> x = s->internalToHost();
    if (!model_.empty()) {
        writeV2412(x);
        return;
    }
    double lo = min_, hi = max_;
    if (!hasMin_) {
        lo = kGreatExt;
        for (scalar v : x) lo = std::min(lo, static_cast<double>(v));
        lo = parallel::min(static_cast<scalar>(lo));
    }
    if (!hasMax_) {
        hi = -kGreatExt;
        for (scalar v : x) hi = std::max(hi, static_cast<double>(v));
        hi = parallel::max(static_cast<scalar>(hi));
    }
    const double delta = (hi - lo) / nBins_;
    // Bin = (x - min)/delta truncated towards zero (so values just below
    // min fall in the first bin, as in OpenFOAM v1912); other values outside
    // [0, nBins) are left out. Volume fractions of the binned cells.
    std::vector<scalar> vol(static_cast<std::size_t>(nBins_), 0), count(static_cast<std::size_t>(nBins_), 0);
    for (std::size_t c = 0; c < x.size(); ++c) {
        const long long b = static_cast<long long>((static_cast<double>(x[c]) - lo) / delta);
        if (b < 0 || b >= nBins_) continue;
        vol[static_cast<std::size_t>(b)] += volumes_[c];
        count[static_cast<std::size_t>(b)] += 1;
    }
    if (parallel::nRanks() > 1) {
        parallel::sum(vol.data(), nBins_);
        parallel::sum(count.data(), nBins_);
    }
    double total = 0;
    for (scalar v : vol) total += v;
    const int P = host_.caseRef().control().writePrecision;
    if (log_) {
        host_.log() << "histogram " << name_ << " write:\n    Looking up field " << field_
                    << "\n    Writing histogram of " << field_ << "\n\n";
    }
    DatFile f(host_, name_, field_ + "_" + field_, ".xy", host_.timeName());
    if (!parallel::master()) return;
    for (int b = 0; b < nBins_; ++b) {
        const std::size_t k = static_cast<std::size_t>(b);
        f.os() << fmtGeneral(lo + (b + 0.5) * delta, P) << " \t" << fmtGeneral(total > 0 ? vol[k] / total : 0, P)
               << " \t" << fmtGeneral(count[k], P) << "\n";
    }
    f.os() << std::flush;
}

// =============================================== adjustTimeStepToChemistry

AdjustTimeStepToChemistry::AdjustTimeStepToChemistry(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    if (dict.found("phase"))
        io::refuse("functionObjects", dict.path() + "/phase: adjustTimeStepToChemistry of a phase is not supported");
}

// ============================================================== systemCall

SystemCall::SystemCall(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    // Decomposed runs: every processor runs the calls, as OpenFOAM v1912.
    dict.readIfPresent("executeCalls", executeCalls_);
    dict.readIfPresent("writeCalls", writeCalls_);
    dict.readIfPresent("endCalls", endCalls_);
    if (platform::runningAsRoot()) {
        host.log() << io::foamWarningHead() << "\nSystem calls should not be executed by someone with administrator rights "
                      "for security reasons.\n\n\n\n\n";
        executeCalls_.clear();
        writeCalls_.clear();
        endCalls_.clear();
    }
}

void SystemCall::run(const std::vector<std::string>& calls) const {
    for (const std::string& c : calls) {
        std::cout << std::flush;
        host_.log() << std::flush;
        // The exit status is ignored, as in OpenFOAM.
        [[maybe_unused]] const int status = std::system(c.c_str());
    }
}

// ============================================================== stabilityBlendingFactor

StabilityBlendingFactor::StabilityBlendingFactor(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    field_ = dict.get<std::string>("field");
    dict.readIfPresent("tolerance", tolerance_);
    // The face field the localBlended schemes read (`result`, by default
    // stabilityBlendingFactor(<field>)).
    std::string result = "stabilityBlendingFactor(" + field_ + ")";
    dict.readIfPresent("result", result);
    if (tolerance_ < 0 || tolerance_ > 1)
        throw std::runtime_error(dict.path() + ": tolerance must be in the range 0 to 1");
    const bool nonOrtho = dict.get<bool>("switchNonOrtho"), gradCc = dict.get<bool>("switchGradCc"),
               faceWeight = dict.get<bool>("switchFaceWeight"), skewness = dict.get<bool>("switchSkewness");
    residuals_ = dict.get<bool>("switchResiduals");
    if (dict.get<bool>("switchCo")) io::refuse("functionObjects", dict.path() + ": switchCo");
    const auto get = [&](const char* key, double def) {
        double v = def;
        dict.readIfPresent(key, v);
        return v;
    };
    const auto word = [&](const char* key, const char* def) {
        std::string v = def;
        dict.readIfPresent(key, v);
        return v;
    };
    const double maxNonOrtho = get("maxNonOrthogonality", 20), minNonOrtho = get("minNonOrthogonality", 60);
    const double maxGradCc = get("maxGradCc", 3), minGradCc = get("minGradCc", 4);
    const double maxFaceWeight = get("maxFaceWeight", 0.2), minFaceWeight = get("minFaceWeight", 0.3);
    const double maxSkewness = get("maxSkewness", 2), minSkewness = get("minSkewness", 3);
    maxResidual_ = get("maxResidual", 10);
    P_ = get("P", 3);
    I_ = get("I", 0);
    D_ = get("D", 0.25);
    residualName_ = word("residual", "initialResidual:p");
    // Read as v1912 does, used only with switchCo (refused above).
    const double co1 = get("Co1", 1), co2 = get("Co2", 10);
    (void)co1;
    (void)co2;
    writeToFile_ = dict.getOrDefault<bool>("writeToFile", true);
    // v1912 calls the end at which the indicator is 1 "min" (for face
    // weights, the larger value). Criteria in v1912's order.
    if (nonOrtho) {
        if (minNonOrtho <= maxNonOrtho)
            throw std::runtime_error(dict.path() + ": minNonOrthogonality should be larger than maxNonOrthogonality");
        criteria_.push_back({word("nonOrthogonality", "nonOrthoAngle"), maxNonOrtho, minNonOrtho,
                             "    Max non-orthogonality :  ", true});
    }
    if (skewness) {
        if (minSkewness <= maxSkewness)
            throw std::runtime_error(dict.path() + ": minSkewness should be larger than maxSkewness");
        criteria_.push_back({word("skewness", "skewness"), maxSkewness, minSkewness, "    Max skewness :  ", true});
    }
    if (faceWeight) {
        if (minFaceWeight <= maxFaceWeight)
            throw std::runtime_error(dict.path() + ": minFaceWeight should be larger than maxFaceWeight");
        criteria_.push_back(
            {word("faceWeight", "faceWeight"), minFaceWeight, maxFaceWeight, "    Min face weight:  ", false});
    }
    if (gradCc) {
        if (minGradCc <= maxGradCc)
            throw std::runtime_error(dict.path() + ": minGradCc should be larger than maxGradCc");
        criteria_.push_back({"", maxGradCc, minGradCc, "    Max magGradCc :  ", true});
    }
    const auto g = [](double v) { return fmtGeneral(v, 12); };
    std::ostream& log = host.log();
    log << "stabilityBlendingFactor " << name_ << ":\n";
    if (nonOrtho)
        log << "    Including nonOrthogonality between: " << g(minNonOrtho) << " and " << g(maxNonOrtho) << "\n";
    if (gradCc) log << "    Including gradient between: " << g(minGradCc) << " and " << g(maxGradCc) << "\n";
    if (residuals_) log << "    Including residuals\n";
    if (faceWeight)
        log << "    Including faceWeight between: " << g(minFaceWeight) << " and " << g(maxFaceWeight) << "\n";
    if (skewness) log << "    Including skewness between: " << g(minSkewness) << " and " << g(maxSkewness) << "\n";
    // The result face field (zero) is stored before the quality fields are
    // looked up, as in OpenFOAM. Quality fields not loaded (readFields) are
    // read from constant/, as v1912 (checkMesh -writeFields -constant). A
    // missing one drops the function object with a warning, as in OpenFOAM
    // (v1912 and v2412), and the zero result field stays registered: a
    // localBlended scheme then takes its second scheme everywhere.
    const io::Case& cs = host.caseRef();
    fv::FieldRegistry& reg = host.context().registry();
    // `registered` is cleared once the object's own result field takes over.
    auto registered = std::make_shared<bool>(true);
    std::shared_ptr<fv::SurfaceField<scalar>> stored(new fv::SurfaceField<scalar>(host.context(), result, scalar(0)),
                                                     [&reg, registered](fv::SurfaceField<scalar>* f) {
                                                         if (*registered) reg.remove(f->name());
                                                         delete f;
                                                     });
    reg.add(*stored);
    for (const Criterion& c : criteria_) {
        if (c.field.empty() || scalarField(c.field)) continue;
        if (!cs.hasField(c.field, "constant"))
            throw NotUsed("field " + c.field + " not found (in the registry or constant/)", stored);
        io::FieldData data = cs.readField(c.field, "constant");
        data.name = c.field;
        quality_.push_back(std::make_unique<fv::volScalarField>(solvers::makeVolField<scalar>(host.context(), data)));
        reg.add(*quality_.back());
    }
    if (gradCc) {
        // Sum over x, y, z of |grad| of the cell-centre component, with
        // zeroGradient patches (Gauss gradient of the grad(Cc) scheme).
        const PolyMesh& mesh = host.polyMesh();
        const std::vector<Vec3> cc = computeGeometry(mesh).cellCentres;
        magGradCc_.assign(cc.size(), scalar(0));
        for (int d = 0; d < 3; ++d) {
            std::vector<scalar> x(cc.size());
            for (std::size_t c = 0; c < cc.size(); ++c) x[c] = d == 0 ? cc[c].x : d == 1 ? cc[c].y : cc[c].z;
            fv::volScalarField comp(host.context(), "Cc", scalar(0), "zeroGradient");
            comp.setInternal(x);
            comp.correctBoundaryConditions();
            const auto G = fv::fvc::grad(comp, host.schemes().grad("grad(Cc)")).internalToHost();
            for (std::size_t c = 0; c < cc.size(); ++c) {
                const double a = G[c].x, b = G[c].y, e = G[c].z;
                magGradCc_[c] += static_cast<scalar>(std::sqrt(a * a + b * b + e * e));
            }
        }
    }
    const std::size_t n = static_cast<std::size_t>(host.polyMesh().nCells);
    indicator_.assign(n, scalar(0));
    error_.assign(n, 0.0);
    errorIntegral_.assign(n, 0.0);
    reg.remove(stored->name());
    *registered = false;
    result_ = std::make_unique<fv::SurfaceField<scalar>>(host.context(), result, scalar(0));
    reg.add(*result_);
    if (writeToFile_) {
        DatFile& f = file("stabilityBlendingFactor");
        f.header("Stabilization blending factor");
        f.columns({"Scheme1", "Scheme2", "Blended"});
    }
    update(true);
}

StabilityBlendingFactor::~StabilityBlendingFactor() {
    fv::FieldRegistry& reg = host_.context().registry();
    if (result_) reg.remove(result_->name());
    for (const auto& q : quality_) reg.remove(q->name());
}

// v1912 stabilityBlendingFactor::init: the indicator is kept between calls
// and raised to each criterion (max); the residual mode, when its field is
// there, first overwrites it with a PID response to the deviation of
// |residual| from its mean. Then the face field is the linear
// interpolate of the (zeroGradient) indicator.
void StabilityBlendingFactor::update(bool first) {
    std::ostream& log = host_.log();
    const auto g = [](double v) { return fmtGeneral(v, 12); };
    const std::size_t n = indicator_.size();
    if (residuals_ && !first && !host_.context().registry().firstIterationTracked())
        io::refuse("functionObjects", "functions/" + name_ +
                                          ": switchResiduals outside the SIMPLE incompressible solvers (the "
                                          "residual fields of solverInfo writeResidualFields)");
    if (residuals_) {
        const std::vector<scalar>* res = host_.context().registry().residualField(residualName_);
        if (!res) {
            log << io::foamWarningHead() << "\n    Could not find residual field : " << residualName_
                << ". The residual mode won't be \n    considered for the blended field in the stability blending "
                   "factor. \n    Please add the corresponding 'solverInfo' function object with "
                   "'writeResidualFields true'.\n    If the solverInfo function object is already enabled you "
                   "might need to wait \n    for the first iteration.\n\n";
        } else {
            constexpr double vSmall = 1e-300;
            double sum = 0;
            for (scalar v : *res) sum += std::abs(double(v));
            long long cnt = static_cast<long long>(res->size());
            if (parallel::nRanks() > 1) {
                sum = double(parallel::sum(scalar(sum)));
                cnt = parallel::sum(cnt);
            }
            const double meanRes = (cnt > 0 ? sum / double(cnt) : 0.0) + vSmall;
            log << "\n" << name_ << " : \n    Average(mag(residuals)) :  " << g(meanRes) << "\n";
            for (std::size_t i = 0; i < n; ++i) {
                const double oldError = error_[i], oldIntegral = errorIntegral_[i];
                error_[i] = std::abs(meanRes - std::abs(double((*res)[i])));
                errorIntegral_[i] = oldIntegral + 0.5 * (error_[i] + oldError);
                const double factor = P_ * error_[i] + I_ * errorIntegral_[i] + D_ * (error_[i] - oldError);
                indicator_[i] = static_cast<scalar>(
                    std::max(std::min(std::abs(factor - meanRes) / (maxResidual_ * meanRes), 1.0), 0.0));
            }
        }
    }
    const auto extreme = [&](const std::vector<scalar>& x, bool max) {
        double v = max ? -kGreatExt : kGreatExt;
        for (scalar e : x) v = max ? std::max(v, double(e)) : std::min(v, double(e));
        return parallel::nRanks() > 1 ? double(max ? parallel::max(scalar(v)) : parallel::min(scalar(v))) : v;
    };
    for (const Criterion& c : criteria_) {
        const std::vector<scalar> x = c.field.empty() ? magGradCc_ : scalarField(c.field)->internalToHost();
        for (std::size_t i = 0; i < n; ++i) {
            const double v = std::clamp((double(x[i]) - c.lower) / (c.upper - c.lower), 0.0, 1.0);
            indicator_[i] = std::max(indicator_[i], static_cast<scalar>(v));
        }
        if (first) log << c.logText << g(extreme(x, c.logMax)) << "\n";
    }
    if (first) log << "\n";
    long long one = 0, zero = 0, blended = 0;
    for (scalar v : indicator_) {
        if (v > 1 - tolerance_)
            ++one;
        else if (v < tolerance_)
            ++zero;
        else
            ++blended;
    }
    one_ = parallel::sum(one);
    zero_ = parallel::sum(zero);
    blended_ = parallel::sum(blended);
    if (log_) {
        log << "\n"
            << name_ << " execute :\n    scheme 1 cells :  " << one_ << "\n    scheme 2 cells :  " << zero_
            << "\n    blended cells  :  " << blended_ << "\n\n";
    }
    fv::volScalarField ind(host_.context(), "blendedIndicator" + field_, scalar(0), "zeroGradient");
    ind.setInternal(indicator_);
    ind.correctBoundaryConditions();
    fv::SurfaceField<scalar> sf = fv::fvc::interpolate(ind);
    result_->values() = std::move(sf.values());
}

void StabilityBlendingFactor::execute() {
    update(false);
    if (!writeToFile_) return;
    DatFile& f = file("stabilityBlendingFactor");
    f.time(host_.timeName());
    f.word(std::to_string(one_)).word(std::to_string(zero_)).word(std::to_string(blended_));
    f.endRow();
}

std::vector<io::FieldData> StabilityBlendingFactor::writeData() const {
    if (indicator_.empty()) return {};
    fv::volScalarField out(host_.context(), "blendedIndicator" + field_, scalar(0), "zeroGradient");
    out.setInternal(indicator_);
    out.correctBoundaryConditions();
    return {solvers::toFieldData(out, io::DimensionSet{}, "zeroGradient")};
}

// ============================================================== regionSizeDistribution

namespace {

// Decomposed runs: the element-wise sum over the processors (in double
// precision; every processor's vector the same length). Collective.
std::vector<double> sumOverProcessors(const std::vector<double>& v) {
    if (parallel::nRanks() == 1 || v.empty()) return v;
    const std::vector<double> all = parallel::allGathervOf(v);
    std::vector<double> out(v.size(), 0.0);
    for (std::size_t i = 0; i < all.size(); ++i) out[i % v.size()] += all[i];
    return out;
}

}  // namespace

RegionSizeDistribution::RegionSizeDistribution(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    field_ = dict.get<std::string>("field");
    threshold_ = dict.get<double>("threshold");
    maxDiameter_ = dict.get<double>("maxDiameter");
    dict.readIfPresent("minDiameter", minDiameter_);
    nBins_ = dict.get<int>("nBins");
    if (nBins_ < 1) throw std::runtime_error(dict.path() + ": nBins must be positive");
    fields_ = dict.get<std::vector<std::string>>("fields");
    for (const std::string& f : fields_) {
        if (f.find_first_of(".*+?|()[]{}^$\\") != std::string::npos)
            io::refuse("functionObjects", dict.path() + ": field pattern " + f + " (list the fields by name)");
    }
    format_ = dict.get<std::string>("setFormat");
    if (format_ != "raw" && !(format_ == "gnuplot" && (io::v2412Dialect() || io::esiSince(2206)))) {
        io::refuse("functionObjects",
                   dict.path() + ": setFormat " + format_ + " (raw is supported, and gnuplot in OpenFOAM v2206 and later cases)");
    }
    bool iso = false;
    dict.readIfPresent("isoPlanes", iso);
    if (iso) io::refuse("functionObjects", dict.path() + ": isoPlanes");
    const PolyMesh& mesh = host.polyMesh();
    for (const Patch& q : mesh.patches) {
        if (q.type.rfind("cyclic", 0) == 0 || q.type == "processorCyclic")
            io::refuse("functionObjects",
                       dict.path() + ": regionSizeDistribution on a mesh with " + q.type + " patches");
    }
    const auto& pl = host.context().patches();
    for (label id : selectPatches(dict.get<std::vector<std::string>>("patches"))) {
        for (const Patch& q : mesh.patches) {
            if (q.name != pl[static_cast<std::size_t>(id)].name) continue;
            for (label k = 0; k < q.size; ++k) patchCells_.push_back(mesh.owner[static_cast<std::size_t>(q.start + k)]);
        }
    }
    volumes_ = computeGeometry(mesh).cellVolumes;
    if (parallel::nRanks() > 1) procs_ = parallel::processorPatches(mesh, host.caseRef().meshExtras());
}

void RegionSizeDistribution::write() {
    // The field is looked up, else read from the time directory.
    const fv::volScalarField* alphaField = scalarField(field_);
    std::unique_ptr<fv::volScalarField> read;
    const bool lookedUp = alphaField != nullptr;
    if (!alphaField && host_.caseRef().hasField(field_, host_.timeName())) {
        const io::FieldData data = host_.caseRef().readField(field_, host_.timeName());
        if (data.className == "volScalarField") {
            read = std::make_unique<fv::volScalarField>(solvers::makeVolField<scalar>(host_.context(), data));
            alphaField = read.get();
        }
    }
    if (!alphaField) throw std::runtime_error("function object " + name_ + ": " + field_ + " is not a scalar field");
    const std::vector<scalar> alpha = alphaField->internalToHost();
    const PolyMesh& mesh = host_.polyMesh();
    const auto sz = [](label i) { return static_cast<std::size_t>(i); };
    const std::size_t nCells = alpha.size();
    const double thr = threshold_;

    // Regions: a face separates its cells only if one is above the
    // threshold and the other below (a cell at the threshold joins both).
    std::vector<label> start(nCells + 1, 0), adj;
    const label nInt = mesh.nInternalFaces();
    const auto joined = [&](label f) {
        const double a = alpha[sz(mesh.owner[sz(f)])] - thr, b = alpha[sz(mesh.neighbour[sz(f)])] - thr;
        return !((a > 0 && b < 0) || (a < 0 && b > 0));
    };
    for (label f = 0; f < nInt; ++f) {
        if (!joined(f)) continue;
        ++start[sz(mesh.owner[sz(f)]) + 1];
        ++start[sz(mesh.neighbour[sz(f)]) + 1];
    }
    for (std::size_t c = 0; c < nCells; ++c) start[c + 1] += start[c];
    adj.resize(sz(start[nCells]));
    {
        std::vector<label> pos(start.begin(), start.end() - 1);
        for (label f = 0; f < nInt; ++f) {
            if (!joined(f)) continue;
            const label o = mesh.owner[sz(f)], n = mesh.neighbour[sz(f)];
            adj[sz(pos[sz(o)]++)] = n;
            adj[sz(pos[sz(n)]++)] = o;
        }
    }
    std::vector<label> region(nCells, -1), stack;
    label nRegions = 0;
    for (std::size_t c = 0; c < nCells; ++c) {
        if (region[c] >= 0) continue;
        region[c] = nRegions;
        stack.assign(1, static_cast<label>(c));
        while (!stack.empty()) {
            const label x = stack.back();
            stack.pop_back();
            for (label k = start[sz(x)]; k < start[sz(x) + 1]; ++k) {
                const label y = adj[sz(k)];
                if (region[sz(y)] < 0) {
                    region[sz(y)] = nRegions;
                    stack.push_back(y);
                }
            }
        }
        ++nRegions;
    }
    // Decomposed runs: the regions of all processors, joined across the
    // processor faces by the same rule, numbered by their first cell in
    // rank order.
    if (parallel::nRanks() > 1) {
        const std::vector<long long> counts = parallel::allGather(static_cast<long long>(nRegions));
        long long first = 0, total = 0;
        for (std::size_t r = 0; r < counts.size(); ++r) {
            if (static_cast<int>(r) < parallel::myRank()) first += counts[r];
            total += counts[r];
        }
        // Per processor face: which side of the threshold, and the global region.
        std::vector<Vec3> mine;
        for (const parallel::ProcessorPatch& pp : procs_) {
            for (label i = 0; i < pp.size; ++i) {
                const label c = mesh.owner[sz(pp.start + i)];
                const double a = double(alpha[sz(c)]) - thr;
                mine.push_back(Vec3{scalar(a > 0 ? 1 : a < 0 ? -1 : 0), 0, 0});
            }
        }
        std::vector<long long> ids;
        for (const parallel::ProcessorPatch& pp : procs_)
            for (label i = 0; i < pp.size; ++i) ids.push_back(first + region[sz(mesh.owner[sz(pp.start + i)])]);
        const std::vector<Vec3> side = parallel::exchangeFaceVectors(procs_, mine);
        std::vector<label> idLabels(ids.size());
        // Region numbers cross as labels (exact).
        for (std::size_t k = 0; k < ids.size(); ++k) idLabels[k] = static_cast<label>(ids[k]);
        const std::vector<label> otherIds = parallel::exchangeFaceLabels(procs_, idLabels);
        std::vector<long long> pairs;
        for (std::size_t k = 0; k < mine.size(); ++k) {
            const double a = double(mine[k].x), b = double(side[k].x);
            if ((a > 0 && b < 0) || (a < 0 && b > 0)) continue;
            pairs.push_back(ids[k]);
            pairs.push_back(static_cast<long long>(otherIds[k]));
        }
        pairs = parallel::allGathervOf(pairs);
        std::vector<long long> root(static_cast<std::size_t>(total));
        for (long long i = 0; i < total; ++i) root[static_cast<std::size_t>(i)] = i;
        const auto find = [&](long long x) {
            while (root[static_cast<std::size_t>(x)] != x) {
                root[static_cast<std::size_t>(x)] = root[static_cast<std::size_t>(root[static_cast<std::size_t>(x)])];
                x = root[static_cast<std::size_t>(x)];
            }
            return x;
        };
        for (std::size_t k = 0; k + 1 < pairs.size(); k += 2) {
            const long long a = find(pairs[k]), b = find(pairs[k + 1]);
            if (a != b) root[static_cast<std::size_t>(std::max(a, b))] = std::min(a, b);
        }
        std::vector<label> number(static_cast<std::size_t>(total), -1);
        label n = 0;
        for (long long i = 0; i < total; ++i) {
            const long long r = find(i);
            if (number[static_cast<std::size_t>(r)] < 0) number[static_cast<std::size_t>(r)] = n++;
            number[static_cast<std::size_t>(i)] = number[static_cast<std::size_t>(r)];
        }
        for (label& r : region) r = number[static_cast<std::size_t>(first + r)];
        nRegions = n;
    }
    const std::size_t nR = sz(nRegions);
    std::vector<double> meshVol(nR, 0), alphaVol(nR, 0);
    double totalAlpha = 0, totalMesh = 0;
    for (std::size_t c = 0; c < nCells; ++c) {
        const double v = volumes_[c], av = static_cast<double>(alpha[c]) * v;
        meshVol[sz(region[c])] += v;
        alphaVol[sz(region[c])] += av;
        totalAlpha += av;
        totalMesh += v;
    }
    if (parallel::nRanks() > 1) {
        meshVol = sumOverProcessors(meshVol);
        alphaVol = sumOverProcessors(alphaVol);
        const std::vector<double> t = sumOverProcessors(std::vector<double>{totalAlpha, totalMesh});
        totalAlpha = t[0];
        totalMesh = t[1];
    }
    // v1912 takes d^3/6 (no pi) as the largest droplet volume.
    // Up to v2212: d^3/6; from v2306 the sphere's volume, pi d^3/6 (it also
    // decides which regions are background).
    const double d3 = maxDiameter_ * maxDiameter_ * maxDiameter_;
    const double maxDropletVol = io::esiSince(2306) ? 1.0 / 6.0 * 3.14159265358979323846 * d3 : d3 / 6;
    enum Kind : char { droplet, core, background, other };
    std::vector<char> kind(nR, other);
    {
        std::vector<double> touches(nR, 0.0);  // regions of the patch cells, on any processor
        for (label c : patchCells_) touches[sz(region[sz(c)])] = 1;
        touches = sumOverProcessors(touches);
        for (std::size_t r = 0; r < nR; ++r)
            if (touches[r] > 0) kind[r] = core;
    }
    for (std::size_t r = 0; r < nR; ++r) {
        if (kind[r] == core) continue;
        if (meshVol[r] > maxDropletVol)
            kind[r] = background;
        else if (alphaVol[r] > thr * meshVol[r])
            kind[r] = droplet;
    }

    const int P = host_.caseRef().control().writePrecision;
    const auto g = [P](double v) { return fmtGeneral(v, P); };
    std::ostream& log = host_.log();
    double coreVol = 0, backgroundVol = 0;
    if (log_) {
        log << "regionSizeDistribution " << name_ << " write:\n    " << (lookedUp ? "Looking up" : "Reading")
            << " field " << field_ << "\n    Volume of alpha          = " << g(totalAlpha)
            << "\n    Mesh volume              = " << g(totalMesh)
            << "\n    Maximum droplet diameter = " << g(maxDiameter_)
            << "\n    Maximum droplet volume   = " << g(maxDropletVol) << "\n    Determined " << nRegions
            << " disconnected regions\n    Patch connected regions (liquid core):\n\t    Region\tVolume(mesh)\tVolume("
            << field_ << "):\n";
    }
    for (std::size_t r = 0; r < nR; ++r) {
        if (kind[r] != core) continue;
        coreVol += alphaVol[r];
        if (log_) log << "    \t" << r << '\t' << g(meshVol[r]) << '\t' << g(alphaVol[r]) << "\n";
    }
    if (log_) log << "\n    Background regions:\n    \tRegion\tVolume(mesh)\tVolume(" << field_ << "):\n";
    for (std::size_t r = 0; r < nR; ++r) {
        if (kind[r] != background) continue;
        backgroundVol += alphaVol[r];
        if (log_) log << "    \t" << r << '\t' << g(meshVol[r]) << '\t' << g(alphaVol[r]) << "\n";
    }
    if (log_) {
        log << "\n    Volume of liquid-core = " << g(coreVol) << "\n    Volume of background  = " << g(backgroundVol)
            << "\n";
    }

    // alpha_liquidCore and alpha_background: alpha in their regions, zero
    // elsewhere; patch values are alpha's.
    const std::vector<scalar> boundary = alphaField->boundaryToHost();
    const io::DimensionSet dims = dimensionsOf(field_);
    const std::array<std::pair<std::string, char>, 2> outputs{
        {{"_liquidCore", static_cast<char>(core)}, {"_background", static_cast<char>(background)}}};
    for (const auto& [suffix, which] : outputs) {
        std::vector<scalar> y(nCells, scalar(0));
        for (std::size_t c = 0; c < nCells; ++c)
            if (kind[sz(region[c])] == which) y[c] = alpha[c];
        fv::volScalarField out(host_.context(), field_ + suffix, scalar(0), "calculated");
        out.setInternal(y);
        out.boundary().assign(boundary);
        if (log_) {
            log << "    Writing " << (which == core ? "liquid-core" : "background") << " field to " << field_ + suffix
                << "\n";
        }
        writeField(solvers::toFieldData(out, dims, "calculated"));
    }

    std::vector<std::size_t> drops;
    for (std::size_t r = 0; r < nR; ++r)
        if (kind[r] == droplet) drops.push_back(r);
    // With no droplets nothing is written (every version). From v2206 the
    // files take the coordSetWriter layout and the fields go in name order.
    const bool v2412 = io::v2412Dialect() || io::esiSince(2206);
    if (drops.empty()) {
        if (log_) log << "\n";
        return;
    }
    // Bin = (d - minDiameter)/delta truncated towards zero; the bins are
    // written at (i + 1/2) delta, without minDiameter (as v1912 does).
    const double delta = (maxDiameter_ - minDiameter_) / nBins_;
    std::vector<int> bin(drops.size());
    std::vector<double> count(sz(nBins_), 0);
    for (std::size_t i = 0; i < drops.size(); ++i) {
        const double d = std::cbrt(6 * alphaVol[drops[i]] / M_PI);
        const long long b = static_cast<long long>((d - minDiameter_) / delta);
        if (b < 0 || b >= nBins_) {
            throw std::runtime_error("function object " + name_ + ": droplet diameter " + g(d) +
                                     " is outside the bins (OpenFOAM v1912 fails here too)");
        }
        bin[i] = static_cast<int>(b);
        count[sz(b)] += 1;
    }
    std::string caseDir = std::filesystem::absolute(host_.caseRef().dir()).lexically_normal().string();
    while (caseDir.size() > 1 && caseDir.back() == '/') caseDir.pop_back();
    const auto writeDist = [&](const std::string& name, const std::vector<double>& v) {
        if (log_) {
            log << "    Writing distribution of " << name << " to \"" << caseDir << "/postProcessing/" << name_ << "/"
                << host_.timeName() << "/diameter_" << name << ".xy\"\n";
        }
        DatFile f(host_, name_, "diameter_" + name, ".xy", host_.timeName());
        if (!parallel::master()) return;
        for (int b = 0; b < nBins_; ++b) f.os() << g((b + 0.5) * delta) << " \t" << g(v[sz(b)]) << "\n";
        f.os() << std::flush;
    };
    // The coordSetWriter layout (v2206 on): one file per graph, named
    // diameter_<columns>.xy (raw: x and the columns, " \t" between) or
    // .gplt (gnuplot: a plot script with one inline data block per column).
    const auto writeGraph = [&](const std::string& file, const std::vector<std::string>& names,
                                const std::vector<const std::vector<double>*>& cols, bool logIt) {
        const std::string ext = format_ == "gnuplot" ? ".gplt" : ".xy";
        if (log_ && logIt) {
            log << "    Writing distribution of " << names.front().substr(0, names.front().rfind('_')) << " to \""
                << caseDir << "/postProcessing/" << name_ << "/" << host_.timeName() << "/" << file << ext << "\"\n";
        }
        DatFile f(host_, name_, file, ext, host_.timeName());
        if (!parallel::master()) return;
        std::ostream& os = f.os();
        if (format_ == "gnuplot") {
            os << "set term pngcairo\nset output \"" << file << ".png\"\n";
            for (std::size_t k = 0; k < names.size(); ++k)
                os << (k ? ", \\\n" : "plot \\\n") << "  '-' title \"" << names[k] << "\" with lines";
            os << "\n\n";
            for (const std::vector<double>* c : cols) {
                for (int b = 0; b < nBins_; ++b) os << g((b + 0.5) * delta) << " \t" << g((*c)[sz(b)]) << "\n";
                os << "end_data\n\n";
            }
            os << "# end plot\n";
        } else {
            for (int b = 0; b < nBins_; ++b) {
                os << g((b + 0.5) * delta);
                for (const std::vector<double>* c : cols) os << " \t" << g((*c)[sz(b)]);
                os << "\n";
            }
        }
        os << std::flush;
    };
    if (v2412) {
        writeGraph("diameter_count", {"count"}, {&count}, false);
    } else {
        writeDist("count", count);
    }
    if (log_) {
        log << "    Bins:\n    \tBin\tMin diameter\tCount:\n";
        for (int b = 0; b < nBins_; ++b) log << "    \t" << b << '\t' << g(b * delta) << '\t' << count[sz(b)] << "\n";
        log << "\n";
    }
    // Sum, average and standard deviation by bin of one value per droplet.
    const auto stats = [&](const std::string& name, const std::vector<double>& value) {
        std::vector<double> sum(sz(nBins_), 0), avg(sz(nBins_), 0), dev(sz(nBins_), 0);
        for (std::size_t i = 0; i < drops.size(); ++i) sum[sz(bin[i])] += value[i];
        for (int b = 0; b < nBins_; ++b)
            if (count[sz(b)] > 0) avg[sz(b)] = sum[sz(b)] / count[sz(b)];
        for (std::size_t i = 0; i < drops.size(); ++i) dev[sz(bin[i])] += value[i] * value[i];
        for (int b = 0; b < nBins_; ++b)
            if (count[sz(b)] > 0)
                dev[sz(b)] = std::sqrt(std::max(dev[sz(b)] / count[sz(b)] - avg[sz(b)] * avg[sz(b)], 0.0));
        if (v2412) {
            const std::vector<std::string> cols{name + "_sum", name + "_avg", name + "_dev"};
            writeGraph("diameter_" + cols[0] + "_" + cols[1] + "_" + cols[2], cols, {&sum, &avg, &dev}, true);
            return;
        }
        writeDist(name + "_sum", sum);
        writeDist(name + "_avg", avg);
        writeDist(name + "_dev", dev);
    };
    {
        std::vector<double> v(drops.size());
        for (std::size_t i = 0; i < drops.size(); ++i) v[i] = alphaVol[drops[i]];
        stats("volume", v);
    }
    // Field values: alpha-volume weighted averages over each droplet.
    std::vector<long long> slot(nR, -1);
    for (std::size_t i = 0; i < drops.size(); ++i) slot[drops[i]] = static_cast<long long>(i);
    const auto average = [&](const auto& cellValue) {
        std::vector<double> v(drops.size(), 0);
        for (std::size_t c = 0; c < nCells; ++c) {
            const long long i = slot[sz(region[c])];
            if (i >= 0) v[static_cast<std::size_t>(i)] += cellValue(c) * static_cast<double>(alpha[c]) * volumes_[c];
        }
        v = sumOverProcessors(v);
        for (std::size_t i = 0; i < drops.size(); ++i) v[i] /= alphaVol[drops[i]];
        return v;
    };
    // Scalar fields, then vector fields; names that are not fields are
    // skipped, as in v1912. v2412 takes each kind in name order.
    std::vector<std::string> names = fields_;
    if (v2412) std::sort(names.begin(), names.end());
    for (const std::string& name : names) {
        if (const fv::volScalarField* s = scalarField(name)) {
            if (log_) log << "    Scalar field " << name << "\n";
            const std::vector<scalar> x = s->internalToHost();
            stats(name, average([&](std::size_t c) { return static_cast<double>(x[c]); }));
        }
    }
    for (const std::string& name : names) {
        if (scalarField(name)) continue;
        if (const fv::volVectorField* u = vectorField(name)) {
            if (log_) log << "    Vector field " << name << "\n";
            const std::vector<Vec3> x = u->internalToHost();
            stats(name + "x", average([&](std::size_t c) { return static_cast<double>(x[c].x); }));
            stats(name + "y", average([&](std::size_t c) { return static_cast<double>(x[c].y); }));
            stats(name + "z", average([&](std::size_t c) { return static_cast<double>(x[c].z); }));
            stats(name + "mag", average([&](std::size_t c) {
                      const double a = x[c].x, b = x[c].y, d = x[c].z;
                      return std::sqrt(a * a + b * b + d * d);
                  }));
        }
    }
    if (log_) log << "\n";
}

}  // namespace vela::functionObjects

namespace vela::functionObjects {

// ============================================================== fieldValueDelta

FieldValueDelta::FieldValueDelta(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    operation_ = dict.get<std::string>("operation");
    if (operation_ != "add" && operation_ != "subtract" && operation_ != "min" && operation_ != "max" &&
        operation_ != "average") {
        throw std::runtime_error(dict.path() + ": operation " + operation_ + " (add, subtract, min, max or average)");
    }
    for (int r = 0; r < 2; ++r) {
        const std::string key = r == 0 ? "region1" : "region2";
        const io::Dictionary& d = dict.subDict(key);
        const std::string type = d.get<std::string>("type");
        if (type != "surfaceFieldValue" && type != "volFieldValue") {
            throw std::runtime_error(d.path() + ": type " + type + " (surfaceFieldValue or volFieldValue)");
        }
        regions_[r] = create(type, host, name_ + "." + key, d);
        if (!regions_[r]) throw std::runtime_error(d.path() + ": cannot create " + type);
        regions_[r]->setNested();
    }
}

void FieldValueDelta::execute() {
    for (auto& r : regions_) r->execute();
}

void FieldValueDelta::write() {
    for (auto& r : regions_) r->write();
    const auto& a = regions_[0]->results();
    const auto& b = regions_[1]->results();
    DatFile& f = file("fieldValueDelta");
    if (!headerWritten_) {
        f.headerValue("Source1", regions_[0]->name());
        f.headerValue("Source2", regions_[1]->name());
        f.headerValue("Operation", operation_);
        std::vector<std::string> cols;
        for (const auto& [field, v] : a) {
            (void)v;
            cols.push_back(field);
        }
        f.columnsUnpadded(cols);
        headerWritten_ = true;
    }
    if (log_) host_.log() << "fieldValueDelta " << name_ << " write:\n";
    f.time(host_.timeName());
    for (const auto& [field, va] : a) {
        const std::vector<double>* vb = nullptr;
        for (const auto& [fb, v] : b)
            if (fb == field) vb = &v;
        if (!vb || vb->size() != va.size()) {
            throw std::runtime_error("function object " + name_ + ": " + field + " is not a result of both regions");
        }
        std::vector<double> r(va.size());
        for (std::size_t c = 0; c < va.size(); ++c) {
            const double x = va[c], y = (*vb)[c];
            r[c] = operation_ == "add"        ? x + y
                   : operation_ == "subtract" ? x - y
                   : operation_ == "min"      ? std::min(x, y)
                   : operation_ == "max"      ? std::max(x, y)
                                              : 0.5 * (x + y);
        }
        if (r.size() == 1) {
            f << r[0];
        } else {
            f << Vec3(static_cast<scalar>(r[0]), static_cast<scalar>(r[1]), static_cast<scalar>(r[2]));
        }
        if (log_) {
            host_.log() << "    " << operation_ << "(" << field << ") = ";
            if (r.size() == 1) {
                host_.log() << host_.num(r[0]) << "\n";
            } else {
                host_.log() << "(" << host_.num(r[0]) << " " << host_.num(r[1]) << " " << host_.num(r[2]) << ")\n";
            }
        }
    }
    f.endRow();
    if (log_) host_.log() << "\n";
}

// ============================================================== multiFieldValue
MultiFieldValue::MultiFieldValue(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    operation_ = dict.get<std::string>("operation");
    static const char* const ops[] = {"sum", "add", "subtract", "divide", "cmptDivide", "min", "max", "average"};
    if (std::find(std::begin(ops), std::end(ops), operation_) == std::end(ops))
        throw std::runtime_error(dict.path() + ": operation " + operation_ +
                                 " (sum, add, subtract, divide, cmptDivide, min, max or average)");
    const io::Dictionary& fd = dict.subDict("functions");
    for (const io::Entry* e : fd.entries()) {
        if (!e->isDict()) throw std::runtime_error(fd.path() + ": functions must be specified in dictionary format");
        e->markUsed();
        const io::Dictionary& d = e->dict();
        if (const io::Entry* l = d.findEntry("libs")) l->markUsed();
        const std::string type = d.get<std::string>("type");
        // IOobject::scopedName: <name>:<function>.
        auto fo = create(type, host, name_ + ":" + e->keyword(), d);
        if (!fo) throw std::runtime_error(d.path() + ": function object type " + type + " is not supported");
        functions_.push_back(std::move(fo));
        resultFields_.push_back(d.found("resultFields") ? d.get<std::vector<std::string>>("resultFields")
                                                        : std::vector<std::string>{});
        if (log_) {
            host.log() << "multiFieldValue " << name_ << ":\n    " << name_ << ":" << e->keyword();
            if (resultFields_.back().empty()) {
                host.log() << " - using all available entries";
            } else {
                host.log() << " " << resultFields_.back().size() << "(";
                for (std::size_t k = 0; k < resultFields_.back().size(); ++k)
                    host.log() << (k ? " " : "") << resultFields_.back()[k];
                host.log() << ")";
            }
            host.log() << "\n\n";
        }
    }
    if (functions_.empty()) throw std::runtime_error(fd.path() + ": no functions specified");
}

void MultiFieldValue::write() {
    if (log_) host_.log() << "multiFieldValue " << name_ << " write:\n";
    const std::size_t nf = functions_.size();
    // Each function's result entries: the names of its results (as
    // OpenFOAM's stateFunctionObject lists them: grouped by type, scalar
    // results before vector ones in the order first met, each in the order
    // they were set), or resultFields.
    std::vector<std::vector<std::string>> entries(nf);
    std::vector<std::vector<std::vector<double>>> values(nf);
    for (std::size_t fi = 0; fi < nf; ++fi) {
        FunctionObject& f = *functions_[fi];
        f.execute();
        f.write();
        const auto& named = f.namedResults();
        std::vector<std::string> e = resultFields_[fi];
        if (e.empty()) {
            // Names in the order of the function's results (its fields).
            std::vector<std::string> ordered;
            for (const auto& [field, v] : f.results()) {
                (void)v;
                for (const auto& [k, nv] : named) {
                    (void)nv;
                    const std::string tail = field + ")";
                    if (k.size() > tail.size() && k.compare(k.size() - tail.size(), tail.size(), tail) == 0) {
                        const char c = k[k.size() - tail.size() - 1];
                        if ((c == '(' || c == ',') && std::find(ordered.begin(), ordered.end(), k) == ordered.end())
                            ordered.push_back(k);
                    }
                }
            }
            for (const auto& [k, nv] : named) {
                (void)nv;
                if (std::find(ordered.begin(), ordered.end(), k) == ordered.end()) ordered.push_back(k);
            }
            // Grouped by type, in the order the types were first set.
            std::vector<std::size_t> typeOrder;
            for (const std::string& k : ordered) {
                const std::size_t n = named.at(k).size();
                if (std::find(typeOrder.begin(), typeOrder.end(), n) == typeOrder.end()) typeOrder.push_back(n);
            }
            for (std::size_t n : typeOrder)
                for (const std::string& k : ordered)
                    if (named.at(k).size() == n) e.push_back(k);
        }
        for (const std::string& k : e) {
            const auto it = named.find(k);
            if (it == named.end()) {
                std::string avail;
                for (const auto& [kk, vv] : named) {
                    (void)vv;
                    avail += " " + kk;
                }
                throw std::runtime_error("function object " + name_ + ": unable to find result " + k + " of " +
                                         f.name() + " (available:" + avail + ")");
            }
            if (it->second.size() != 1 && it->second.size() != 3)
                throw std::runtime_error("function object " + name_ + ": result " + k + " of " + f.name() +
                                         " is neither a scalar nor a vector (not supported)");
            // OpenFOAM keeps a vector result as a dictionary entry made
            // through text (IOstream precision = writePrecision), so it
            // reads it back rounded to that many significant digits; a
            // scalar result stays exact.
            std::vector<double> v = it->second;
            if (v.size() == 3)
                for (double& x : v) {
                    char b[64];
                    std::snprintf(b, sizeof b, "%.*g", host_.caseRef().control().writePrecision, x);
                    x = std::strtod(b, nullptr);
                }
            values[fi].push_back(std::move(v));
        }
        entries[fi] = std::move(e);
        if (entries[fi].size() != entries[0].size())
            throw std::runtime_error("function object " + name_ + ": inconsistent number of result entries (" +
                                     functions_[0]->name() + ", " + f.name() + ")");
    }
    const std::size_t ne = entries[0].size();
    DatFile& file = this->file("multiFieldValue");
    if (!headerWritten_) {
        for (std::size_t i = 0; i < ne; ++i) {
            file.header("Group" + std::to_string(i));
            for (std::size_t fi = 0; fi < nf; ++fi) file.header("  - " + functions_[fi]->name() + ":" + entries[fi][i]);
        }
        file.headerValue("Operation", operation_);
        std::vector<std::string> cols;
        for (std::size_t i = 0; i < ne; ++i) cols.push_back("Group" + std::to_string(i));
        file.columns(cols);
        headerWritten_ = true;
    }
    file.time(host_.timeName());
    constexpr double kSmall = 1e-15;
    auto stabilise = [](double s) { return s >= 0 ? s + kSmall : s - kSmall; };
    for (std::size_t i = 0; i < ne; ++i) {
        const std::size_t nc = values[0][i].size();
        for (std::size_t fi = 1; fi < nf; ++fi)
            if (values[fi][i].size() != nc)
                throw std::runtime_error("function object " + name_ + ": inconsistent function result types (" +
                                         functions_[0]->name() + ", " + functions_[fi]->name() + ")");
        std::vector<double> r(nc, 0.0);
        const auto magOf = [&](const std::vector<double>& v) {
            double m2 = 0;
            for (double x : v) m2 += x * x;
            return nc == 1 ? std::abs(v[0]) : std::sqrt(m2);
        };
        if (operation_ == "sum" || operation_ == "add" || operation_ == "average") {
            for (std::size_t fi = 0; fi < nf; ++fi)
                for (std::size_t c = 0; c < nc; ++c) r[c] += values[fi][i][c];
            if (operation_ == "average")
                for (double& x : r) x /= double(nf);
        } else if (operation_ == "min" || operation_ == "max") {
            r = values[0][i];
            for (std::size_t fi = 1; fi < nf; ++fi)
                for (std::size_t c = 0; c < nc; ++c)
                    r[c] = operation_ == "min" ? std::min(r[c], values[fi][i][c]) : std::max(r[c], values[fi][i][c]);
        } else {
            r = values[0][i];
            for (std::size_t fi = 1; fi < nf; ++fi) {
                const std::vector<double>& v = values[fi][i];
                if (operation_ == "subtract") {
                    for (std::size_t c = 0; c < nc; ++c) r[c] -= v[c];
                } else if (operation_ == "divide") {
                    const double d = stabilise(magOf(v));
                    for (double& x : r) x /= d;
                } else {  // cmptDivide
                    for (std::size_t c = 0; c < nc; ++c) r[c] /= stabilise(v[c]);
                }
            }
        }
        std::string rn = operation_ + "(";
        for (std::size_t fi = 0; fi < nf; ++fi) rn += (fi ? "," : "") + entries[fi][i];
        rn += ")";
        namedResults_[rn] = r;
        if (nc == 1) {
            file << r[0];
        } else {
            file.word("(" + file.fmt(r[0]) + " " + file.fmt(r[1]) + " " + file.fmt(r[2]) + ")");
        }
        if (log_) {
            host_.log() << "    " << rn << " = ";
            if (nc == 1) {
                host_.log() << host_.num(r[0]) << "\n";
            } else {
                host_.log() << "(" << host_.num(r[0]) << " " << host_.num(r[1]) << " " << host_.num(r[2]) << ")\n";
            }
        }
    }
    if (log_) host_.log() << (ne == 0 ? "    none\n" : "") << "\n";
    file.endRow();
}

// ============================================================== power (OpenFOAM 13)

namespace {

const char* const kPowerFields[12] = {"stressUSf", "divStressU", "divStressDotU", "stressDDotGradU",
                                      "pUSf",      "divPU",      "gradPU",        "pDivU",
                                      "tauUSf",    "divTauU",    "divTauDotU",    "tauDDotGradU"};

// The face parts of OpenFOAM 13's power::execute on every face:
// tauf = -devTau*magSf = interpolate(nuEff)*(nf & interpolate(dev2(T(grad(U))))
// + snGrad(U))*magSf, pIf = interpolate(p)*Sf, stressf = tauf - pIf, and the
// three face powers (& interpolate(U)). Boundary faces take the boundary
// values; empty faces are zero.
void powerFaces(const fv::FvContext& ctx, const fv::volVectorField& U, const fv::volTensorField& gradU,
                const fv::volScalarField& nuEff, const fv::volScalarField& p, const fv::SurfaceField<Vec3>& snU,
                scalar* stressUSf, scalar* pUSf, scalar* tauUSf, Vec3* stressf, Vec3* tauf) {
    const fv::FvView v = ctx.view();
    const label nInt = ctx.nInternalFaces();
    const Vec3 *Ui = U.internal().data(), *Ub = U.boundary().data();
    const Tensor *Gi = gradU.internal().data(), *Gb = gradU.boundary().data();
    const scalar *ni = nuEff.internal().data(), *nb = nuEff.boundary().data();
    const scalar *pi = p.internal().data(), *pb = p.boundary().data();
    const Vec3* sn = snU.values().data();
    auto dev2T = [] VELA_HD(const Tensor& g) {
        Tensor t = transpose(g);
        const scalar d = scalar(2) / scalar(3) * tr(t);
        t.xx -= d;
        t.yy -= d;
        t.zz -= d;
        return t;
    };
    parallel_for(
        ctx.nFaces(), VELA_LAMBDA(label f) {
            if (v.active(f) == 0) {
                stressUSf[f] = pUSf[f] = tauUSf[f] = 0;
                stressf[f] = tauf[f] = Vec3{};
                return;
            }
            Vec3 Uf;
            Tensor D;
            scalar nuf, pf;
            if (f < nInt) {
                const label o = v.m.owner[f], n = v.m.neighbour[f];
                const scalar w = v.m.weights[f], w1 = scalar(1) - w;
                Uf = w * Ui[o] + w1 * Ui[n];
                D = w * dev2T(Gi[o]) + w1 * dev2T(Gi[n]);
                nuf = w * ni[o] + w1 * ni[n];
                pf = w * pi[o] + w1 * pi[n];
            } else {
                const label b = f - nInt;
                Uf = Ub[b];
                D = dev2T(Gb[b]);
                nuf = nb[b];
                pf = pb[b];
            }
            const Vec3 Sf = v.m.Sf[f];
            const scalar magSf = v.m.magSf[f];
            const Vec3 t = (nuf * (dot(Sf / magSf, D) + sn[f])) * magSf;
            const Vec3 pI = pf * Sf;
            const Vec3 st = t - pI;
            stressf[f] = st;
            tauf[f] = t;
            stressUSf[f] = dot(st, Uf);
            pUSf[f] = -dot(pI, Uf);
            tauUSf[f] = dot(t, Uf);
        });
}

// div = surfaceIntegrate(face)/V on the cells, the owner's value on the
// boundary (OpenFOAM's surfaceIntegrateExtrapolate); dotU = div(faceVec)/V & U
// on cells and boundary (the boundary div extrapolated); grad = -(gradp & U).
void powerCells(const fv::FvContext& ctx, const Array<scalar>& sumS, const Array<Vec3>& sumV,
                const fv::volVectorField& U, fv::volScalarField& div, fv::volScalarField& dotU,
                fv::volScalarField& diff) {
    const fv::FvView v = ctx.view();
    const label nInt = ctx.nInternalFaces();
    const scalar* s = sumS.data();
    const Vec3* sv = sumV.data();
    const Vec3 *Ui = U.internal().data(), *Ub = U.boundary().data();
    scalar *di = div.internal().data(), *db = div.boundary().data();
    scalar *ui = dotU.internal().data(), *ub = dotU.boundary().data();
    scalar *xi = diff.internal().data(), *xb = diff.boundary().data();
    parallel_for(
        ctx.nCells(), VELA_LAMBDA(label c) {
            di[c] = s[c] / v.m.V[c];
            ui[c] = dot(sv[c] / v.m.V[c], Ui[c]);
            xi[c] = di[c] - ui[c];
        });
    const label nb = static_cast<label>(div.boundary().size());
    parallel_for(
        nb, VELA_LAMBDA(label b) {
            const label c = v.m.owner[nInt + b];
            db[b] = s[c] / v.m.V[c];
            ub[b] = dot(sv[c] / v.m.V[c], Ub[b]);
            xb[b] = db[b] - ub[b];
        });
}

}  // namespace

Power13::Power13(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    if (host.compressible())
        io::refuse("functionObjects", dict.path() + ": power in a compressible solver (incompressible only)");
    factor_ = dict.getOrDefault<double>("factor", 1e9);
    if (dict.found("objects"))
        io::refuse("functionObjects", dict.path() + ": power objects (all twelve fields are written)");
}

void Power13::execute() {
    const fv::FvContext& ctx = host_.context();
    const fv::volVectorField& U = host_.U();
    const fv::volScalarField& p = host_.p();
    const fv::volScalarField& nuEff = host_.turbulence().nuEff();
    U.updateGhosts();
    p.updateGhosts();
    nuEff.updateGhosts();
    const fv::FvSchemes& sch = host_.schemes();
    const fv::GradScheme gU = sch.grad("grad(" + U.name() + ")");
    fv::volTensorField gradU = fv::fvc::grad(U, gU);
    gradU.updateGhosts();
    const fv::SurfaceField<Vec3> snU = fv::fvc::snGrad(U, sch.snGrad("snGrad(" + U.name() + ")"), gU);
    const fv::volVectorField gradp = fv::fvc::grad(p, sch.grad("grad(" + p.name() + ")"));

    if (vol_.empty()) {
        for (int i = 0; i < 12; ++i) {
            if (i % 4 == 0) {
                surf_.push_back(std::make_unique<fv::surfaceScalarField>(ctx, kPowerFields[i], scalar(0)));
                ctx.registry().add(*surf_.back());
                vol_.push_back(nullptr);
            } else {
                vol_.push_back(std::make_unique<fv::volScalarField>(ctx, kPowerFields[i], scalar(0), "calculated"));
                publish(*vol_.back());
            }
        }
    }
    fv::SurfaceField<Vec3> stressf(ctx, "stressf"), tauf(ctx, "tauf");
    powerFaces(ctx, U, gradU, nuEff, p, snU, surf_[0]->values().data(), surf_[1]->values().data(),
               surf_[2]->values().data(), stressf.values().data(), tauf.values().data());

    // stress and tau: div(xUSf), div(xf) & U and their difference.
    const Array<scalar> sStress = fv::fvc::surfaceIntegrate(*surf_[0]);
    const Array<Vec3> vStress = fv::fvc::surfaceIntegrate(stressf);
    powerCells(ctx, sStress, vStress, U, *vol_[1], *vol_[2], *vol_[3]);
    const Array<scalar> sTau = fv::fvc::surfaceIntegrate(*surf_[2]);
    const Array<Vec3> vTau = fv::fvc::surfaceIntegrate(tauf);
    powerCells(ctx, sTau, vTau, U, *vol_[9], *vol_[10], *vol_[11]);

    // p: div(pUSf), -(grad(p) & U) and their difference.
    {
        const fv::FvView v = ctx.view();
        const label nInt = ctx.nInternalFaces();
        const Array<scalar> sp = fv::fvc::surfaceIntegrate(*surf_[1]);
        const scalar* s = sp.data();
        const Vec3 *gi = gradp.internal().data(), *gb = gradp.boundary().data();
        const Vec3 *Ui = U.internal().data(), *Ub = U.boundary().data();
        scalar *di = vol_[5]->internal().data(), *db = vol_[5]->boundary().data();
        scalar *ui = vol_[6]->internal().data(), *ub = vol_[6]->boundary().data();
        scalar *xi = vol_[7]->internal().data(), *xb = vol_[7]->boundary().data();
        parallel_for(
            ctx.nCells(), VELA_LAMBDA(label c) {
                di[c] = s[c] / v.m.V[c];
                ui[c] = -dot(gi[c], Ui[c]);
                xi[c] = di[c] - ui[c];
            });
        parallel_for(
            static_cast<label>(vol_[5]->boundary().size()), VELA_LAMBDA(label b) {
                const label c = v.m.owner[nInt + b];
                db[b] = s[c] / v.m.V[c];
                ub[b] = -dot(gb[b], Ub[b]);
                xb[b] = db[b] - ub[b];
            });
    }
    for (auto& f : vol_)
        if (f) f->updateGhosts();
}

void Power13::unregister() {
    for (const auto& f : surf_)
        if (f) host_.context().registry().remove(f->name());
}

void Power13::write() {
    if (vol_.empty()) execute();
    if (log_) host_.log() << type() << " " << name_ << " write:\n";
    const io::DimensionSet surfDims{{1, 2, -3}}, volDims{{1, -1, -3}};
    // Kinematic (incompressible): the dimensions divided by density.
    io::DimensionSet sd = surfDims, vd = volDims;
    sd.exponents[0] -= 1;
    sd.exponents[1] += 3;
    vd.exponents[0] -= 1;
    vd.exponents[1] += 3;
    for (int i = 0; i < 12; ++i) {
        if (log_) host_.log() << "    writing object " << kPowerFields[i] << "\n";
        io::FieldData d = i % 4 == 0 ? solvers::toFieldData(*surf_[static_cast<std::size_t>(i / 4)], sd)
                                     : solvers::toFieldData(*vol_[static_cast<std::size_t>(i)], vd,
                                                            i % 4 == 1 ? "extrapolatedCalculated" : "calculated");
        d.name = kPowerFields[i];
        writeField(d);
    }
    if (!file_) {
        file_ = std::make_unique<DatFile>(host_, name_, "power");
        char b[64];
        std::snprintf(b, sizeof b, "%g", 1.0 / factor_);  // Foam::name(scalar): 6 digits
        file_->header(std::string("Domain-integrated power [x ") + b + "]");
        std::vector<std::string> cols;
        for (int i = 0; i < 12; ++i)
            if (i % 4 != 0) cols.push_back(kPowerFields[i]);
        file_->columns(cols);
    }
    if (parallel::master()) file_->time(host_.timeName());
    const label nCells = host_.context().nCells();
    const fv::FvView v = host_.context().view();
    for (int i = 0; i < 12; ++i) {
        if (i % 4 == 0) continue;
        const scalar* x = vol_[static_cast<std::size_t>(i)]->internal().data();
        scalar sum = parallel_sum<scalar>(nCells, VELA_LAMBDA(label c) { return x[c] * v.m.V[c]; });
        parallel::sum(&sum, 1);
        const double integrated = factor_ * sum;
        if (log_) {
            char b[64];
            std::snprintf(b, sizeof b, "%.*g", std::max(1, host_.caseRef().control().writePrecision), integrated);
            host_.log() << "    " << kPowerFields[i] << ": " << b << "\n";
        }
        if (parallel::master()) {
            char b[64];
            std::snprintf(b, sizeof b, "%.*f", file_->precision(), integrated);
            file_->os() << "\t" << b;
        }
    }
    if (log_) host_.log() << "\n";
    if (parallel::master()) file_->endRow();
}

}  // namespace vela::functionObjects
