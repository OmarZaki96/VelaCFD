// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// ddt, ddt2, zeroGradient, surfaceInterpolate, flux, continuityError and
// timeInfo, as OpenFOAM v1912 (matched black-box, see
// docs/function-objects.md).

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <ctime>
#include <limits>
#include <map>
#include <ostream>
#include <stdexcept>

#include "types.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/notices.hpp"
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
        if (pd.hasValue) {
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
    if (ddt2_ && log_) host_.log() << "ddt2 " << name_ << " write:\n";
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
    if (ddt2_ && log_) host_.log() << "\n";
}

// ============================================================== zeroGradient

ZeroGradient::ZeroGradient(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    fields_ = dict.get<std::vector<std::string>>("fields");
    pattern_ = dict.getOrDefault<std::string>("result", "zeroGradient(@@)");
}

void ZeroGradient::execute() {
    const fv::FvContext& ctx = host_.context();
    const FvMeshView m = ctx.mesh().view();
    const label nInt = ctx.nInternalFaces();
    if (results_.empty()) {
        for (const std::string& f : fields_) {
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

// ============================================================== surfaceInterpolate

SurfaceInterpolate::SurfaceInterpolate(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    // fields ((p pf) (U Uf)): source and result names.
    for (const auto& pair : dict.get<std::vector<std::vector<std::string>>>("fields")) {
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
            throw std::runtime_error("function object " + name_ + ": field " + r.field + " not found");
        }
        r.dims = dimensionsOf(r.field);
    }
}

void SurfaceInterpolate::write() {
    if (results_.empty() || (!results_.front().s && !results_.front().v)) execute();
    if (log_)
        host_.log() << "    functionObjects::surfaceInterpolate " << name_ << " writing interpolated surface fields:\n";
    for (Result& r : results_) {
        if (log_) host_.log() << "        " << r.result << "\n";
        io::FieldData d = r.s ? solvers::toFieldData(*r.s, r.dims) : surfaceVectorData(*r.v, r.dims);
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

// ============================================================== continuityError

ContinuityError::ContinuityError(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    const std::string phi = dict.getOrDefault<std::string>("phi", "phi");
    if (phi != host.phi().name()) throw std::runtime_error(dict.path() + ": phi " + phi + " is not the flux here");
    if (host.compressible()) {
        io::refuse("functionObjects", dict.path() + ": continuityError in a compressible solver (mass flux)");
    }
}

void ContinuityError::execute() {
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
}

void ContinuityError::write() {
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

// ============================================================== timeInfo

TimeInfo::TimeInfo(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    cpu0_ = cpuSeconds();
    wall0_ = std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

void TimeInfo::execute() {}

void TimeInfo::write() {
    DatFile& f = file("timeInfo");
    if (!headerWritten_) {
        f.columns({"cpuTime", "clockTime"});
        headerWritten_ = true;
    }
    const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
    f.time(host_.timeName());
    // OpenFOAM's clockTime counts whole seconds.
    f << cpuSeconds() - cpu0_ << std::floor(wall - wall0_);
    f.endRow();
}

}  // namespace vela::functionObjects

namespace vela::functionObjects {

// ============================================================== runTimeControl

RunTimeControl::RunTimeControl(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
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
        } else if (k.type == "minTimeStep") {
            k.value = c.get<double>("minValue");
        } else {
            io::refuse("functionObjects", c.path() + ": runTimeControl condition " + k.type +
                                              " (equationInitialResidual, equationMaxIter, maxDuration and "
                                              "minTimeStep are supported)");
        }
        conditions_.push_back(std::move(k));
    }
}

void RunTimeControl::execute() {
    if (host_.postProcessing()) return;
    std::ostream& log = host_.log();
    const long long index = host_.timeIndex();
    const auto& perf = host_.solverPerformance();
    std::string detail;
    std::map<int, bool> groups;
    std::vector<const Condition*> met;
    for (const Condition& c : conditions_) {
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
            const double wall =
                std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
            const double elapsed = std::floor(wall - wall0_);
            ok = elapsed >= c.value;
            detail += "    maxDuration: " + c.name + "\n        Completed " + host_.num(elapsed) + " out of " +
                      host_.num(c.value) + "\n";
        } else if (c.type == "minTimeStep") {
            ok = host_.deltaT() < c.value;
        }
        auto g = groups.find(c.group);
        groups[c.group] = (g == groups.end() ? true : g->second) && ok;
        if (ok) met.push_back(&c);
    }
    bool stop = false;
    for (const auto& [g, all] : groups) stop = stop || all;
    if (log_) {
        log << "runTimeControl " << name_ << " output:\n" << detail;
        if (!stop) {
            log << "    Conditions not met\n\n";
        } else {
            for (const Condition* c : met) log << "    " << c->type << ": " << c->name << " condition satisfied\n";
            log << "    Stopping calculation\n    Writing fields\n\n";
        }
    }
    if (stop) host_.requestStop();
}

}  // namespace vela::functionObjects

namespace vela::functionObjects {

namespace {

constexpr double kGreatExt = 1e300;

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
    nBins_ = dict.get<int>("nBins");
    if (nBins_ < 1) throw std::runtime_error(dict.path() + ": nBins must be positive");
    hasMin_ = dict.readIfPresent("min", min_);
    hasMax_ = dict.readIfPresent("max", max_);
    const std::string format = dict.get<std::string>("setFormat");
    if (format != "raw") io::refuse("functionObjects", dict.path() + ": setFormat " + format + " (raw is supported)");
    volumes_ = computeGeometry(host.polyMesh()).cellVolumes;
}

void Histogram::execute() {}

void Histogram::write() {
    const fv::volScalarField* s = scalarField(field_);
    if (!s) throw std::runtime_error("function object " + name_ + ": " + field_ + " is not a scalar field");
    const std::vector<scalar> x = s->internalToHost();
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

}  // namespace vela::functionObjects
