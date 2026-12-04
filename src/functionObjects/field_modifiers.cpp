// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// limitFields, reference and momentum, as OpenFOAM v1912 (matched
// black-box, see docs/function-objects.md).

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <ostream>
#include <stdexcept>
#include <system_error>
#include <type_traits>

#include "point_interpolation.hpp"
#include "types.hpp"
#include "vela/core/exec.hpp"
#include "vela/fv/function1.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/io/notices.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/thermo/fluid_thermo.hpp"

namespace vela::functionObjects {

namespace {

void clampScalars(label n, scalar* x, bool lower, scalar lo, bool upper, scalar hi) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            scalar v = x[i];
            if (lower && v < lo) v = lo;
            if (upper && v > hi) v = hi;
            x[i] = v;
        });
}

// Scales each vector so that its magnitude lies in [lo, hi].
void clampMagnitudes(label n, Vec3* x, bool lower, scalar lo, bool upper, scalar hi) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar m = sqrt(x[i].x * x[i].x + x[i].y * x[i].y + x[i].z * x[i].z);
            if (!(m > 0)) return;
            scalar t = m;
            if (lower && t < lo) t = lo;
            if (upper && t > hi) t = hi;
            if (t != m) x[i] = x[i] * (t / m);
        });
}

template <class T>
void affine(label n, const T* x, T ref, scalar scale, T offset, T* out) {
    parallel_for(n, VELA_LAMBDA(label i) { out[i] = scale * (x[i] - ref + offset); });
}

}  // namespace

// ============================================================== limitFields

LimitFields::LimitFields(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    fields_ = dict.get<std::vector<std::string>>("fields");
    const std::string limit = dict.get<std::string>("limit");
    if (limit == "min" || limit == "both") {
        lower_ = true;
        min_ = dict.get<double>("min");
    }
    if (limit == "max" || limit == "both") {
        upper_ = true;
        max_ = dict.get<double>("max");
    }
    if (!lower_ && !upper_) throw std::runtime_error(dict.path() + ": limit " + limit + " (min, max or both)");
    if (log_) {
        host.log() << "limitFields " << name_ << ":\n";
        if (lower_) host.log() << "    Imposing lower limit " << host.num(min_) << "\n";
        if (upper_) host.log() << "    Imposing upper limit " << host.num(max_) << "\n";
        host.log() << "\n";
    }
}

void LimitFields::execute() {
    // Scalars: cells and boundary values are clipped (fixed values too), the
    // boundary conditions are not evaluated. Vectors: the magnitude of the
    // cell values, then the boundary conditions are evaluated (fixed values
    // keep theirs).
    if (log_) host_.log() << "limitFields " << name_ << ":\n";
    for (const std::string& f : fields_) {
        if (const fv::volScalarField* s = scalarField(f)) {
            // The solver's own field: function objects change it in place.
            auto& x = const_cast<fv::volScalarField&>(*s);
            clampScalars(x.internal().size(), x.internal().data(), lower_, static_cast<scalar>(min_), upper_,
                         static_cast<scalar>(max_));
            clampScalars(x.boundary().size(), x.boundary().data(), lower_, static_cast<scalar>(min_), upper_,
                         static_cast<scalar>(max_));
        } else if (const fv::volVectorField* v = vectorField(f)) {
            auto& x = const_cast<fv::volVectorField&>(*v);
            clampMagnitudes(x.internal().size(), x.internal().data(), lower_, static_cast<scalar>(min_), upper_,
                            static_cast<scalar>(max_));
            x.correctBoundaryConditions();
        } else {
            io::notices().ignored(dict_.sourceName(), "functions/" + name_ + "/fields/" + f,
                                  "limitFields: field " + f + " not found");
            continue;
        }
        if (log_) host_.log() << "    Limiting field " << f << "\n";
    }
    if (log_) host_.log() << "\n";
}

void LimitFields::write() {
    // -postProcess writes the limited fields back (a run writes them with
    // the solver's fields).
    if (!host_.postProcessing()) return;
    for (const std::string& f : fields_) {
        if (const fv::volScalarField* s = scalarField(f))
            writeField(solvers::toFieldData(*s, readStartField(f)));
        else if (const fv::volVectorField* v = vectorField(f))
            writeField(solvers::toFieldData(*v, readStartField(f)));
    }
}

// ============================================================== reference

Reference::Reference(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    field_ = dict.get<std::string>("field");
    result_ = dict.getOrDefault<std::string>("result", "reference(" + field_ + ")");
    scale_ = dict.getOrDefault<double>("scale", 1.0);
    if (dict.findEntry("position")) {
        sample_ = true;
        position_ = dict.get<Vec3>("position");
        const std::string scheme = dict.getOrDefault<std::string>("interpolationScheme", "cell");
        if (scheme == "cellPoint") {
            cellPoint_ = std::make_unique<CellPointInterpolation>(host.polyMesh());
        } else if (scheme != "cell") {
            throw std::runtime_error(dict.path() + ": interpolationScheme " + scheme + " (cell or cellPoint)");
        }
        cell_ = findCells(host, {position_})[0];
        if (cellPoint_ && cell_ >= 0) weights_ = cellPoint_->weights(position_, cell_);
    }
    if (dict.findEntry("refValue") && !(sample_ && dict.getOrDefault<std::string>("refValue", "") == "sample")) {
        io::notices().ignored(dict.sourceName(), "functions/" + name_ + "/refValue",
                              "reference: OpenFOAM v1912 subtracts the value sampled at `position`, or zero without "
                              "one, whatever refValue says");
    }
}

template <class T>
T Reference::sampleValue(const fv::VolField<T>& f) const {
    // The value at `position` from the processor holding it.
    T v{};
    if (cellPoint_) {
        const std::vector<T> cells = f.internalToHost();
        const std::vector<T> points = cellPoint_->pointValues(cells, f.boundaryToHost());
        if (cell_ >= 0) v = CellPointInterpolation::interpolate(weights_, cells, points);
    } else if (cell_ >= 0) {
        v = f.internalToHost()[static_cast<std::size_t>(cell_)];
    }
    if (parallel::nRanks() == 1) return v;
    scalar buf[4] = {0, 0, 0, cell_ >= 0 ? scalar(1) : scalar(0)};
    if constexpr (std::is_same_v<T, Vec3>) {
        buf[0] = v.x;
        buf[1] = v.y;
        buf[2] = v.z;
    } else {
        buf[0] = v;
    }
    parallel::sum(buf, 4);
    const scalar n = buf[3] > 0 ? buf[3] : scalar(1);
    if constexpr (std::is_same_v<T, Vec3>) {
        return Vec3{buf[0] / n, buf[1] / n, buf[2] / n};
    } else {
        return buf[0] / n;
    }
}

template <class T>
void Reference::compute(const fv::VolField<T>& f, std::unique_ptr<fv::VolField<T>>& out) {
    if (!out) {
        out = std::make_unique<fv::VolField<T>>(host_.context(), result_, T{}, "calculated");
        dims_ = dimensionsOf(field_);
        publish(*out, &dims_);
    }
    T ref{};
    if (sample_) {
        ref = sampleValue(f);
        if (log_) {
            if constexpr (std::is_same_v<T, Vec3>) {
                host_.log() << "    sampled value: (" << host_.num(ref.x) << " " << host_.num(ref.y) << " "
                            << host_.num(ref.z) << ")\n";
            } else {
                host_.log() << "    sampled value: " << host_.num(ref) << "\n";
            }
        }
    }
    T offset{};
    if (dict_.findEntry("offset")) {
        if constexpr (std::is_same_v<T, Vec3>)
            offset = dict_.get<Vec3>("offset");
        else
            offset = static_cast<scalar>(dict_.get<double>("offset"));
    }
    const scalar s = static_cast<scalar>(scale_);
    affine(f.internal().size(), f.internal().data(), ref, s, offset, out->internal().data());
    affine(f.boundary().size(), f.boundary().data(), ref, s, offset, out->boundary().data());
}

void Reference::execute() {
    if (log_) host_.log() << "reference " << name_ << " output:\n";
    if (const fv::volScalarField* s = scalarField(field_))
        compute(*s, scalarResult_);
    else if (const fv::volVectorField* v = vectorField(field_))
        compute(*v, vectorResult_);
    else
        throw std::runtime_error("function object " + name_ + ": field " + field_ + " not found");
    if (log_) host_.log() << "\n";
}

void Reference::write() {
    if (!scalarResult_ && !vectorResult_) return;
    if (log_) host_.log() << "    functionObjects::reference " << name_ << " writing field: " << result_ << "\n";
    if (scalarResult_) writeField(solvers::toFieldData(*scalarResult_, dims_, "calculated"));
    if (vectorResult_) writeField(solvers::toFieldData(*vectorResult_, dims_, "calculated"));
    if (log_) host_.log() << "\n";
}

// ============================================================== momentum

Momentum::Momentum(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    const std::string regionType = dict.getOrDefault<std::string>("regionType", "all");
    if (regionType != "all") {
        throw std::runtime_error(dict.path() + ": regionType " + regionType + " is not supported (all)");
    }
    if (dict.findEntry("cylindricalCS") || dict.findEntry("origin")) {
        throw std::runtime_error(dict.path() + ": angular momentum (cylindricalCS) is not supported");
    }
    rhoRef_ = dict.getOrDefault<double>("rhoRef", 1.0);
    writeToFile_ = dict.getOrDefault<bool>("writeToFile", true);
    for (const char* k : {"writeMomentum", "writeVelocity", "writePosition"}) {
        // OpenFOAM v1912 announces the fields but never writes them.
        if (dict.getOrDefault<bool>(k, false)) {
            io::notices().ignored(dict.sourceName(), "functions/" + name_ + "/" + k,
                                  "momentum: OpenFOAM v1912 writes no momentum fields");
        }
    }
    volumes_ = computeGeometry(host.polyMesh()).cellVolumes;
    if (log_) host.log() << "momentum " << name_ << ":\nIntegrating for selection: all (region0)\n\n";
}

void Momentum::execute() {
    const std::vector<Vec3> U = host_.U().internalToHost();
    std::vector<scalar> rho;
    if (host_.compressible() && host_.rho()) rho = host_.rho()->internalToHost();
    double sum[4] = {0, 0, 0, 0};
    for (std::size_t c = 0; c < U.size(); ++c) {
        const double r = rho.empty() ? rhoRef_ : static_cast<double>(rho[c]);
        const double v = volumes_[c];
        sum[0] += r * v * U[c].x;
        sum[1] += r * v * U[c].y;
        sum[2] += r * v * U[c].z;
        sum[3] += v;
    }
    if (parallel::nRanks() > 1) {
        scalar s[4] = {static_cast<scalar>(sum[0]), static_cast<scalar>(sum[1]), static_cast<scalar>(sum[2]),
                       static_cast<scalar>(sum[3])};
        parallel::sum(s, 4);
        for (int k = 0; k < 4; ++k) sum[k] = s[k];
    }
    momentum_ = Vec3{static_cast<scalar>(sum[0]), static_cast<scalar>(sum[1]), static_cast<scalar>(sum[2])};
    volume_ = sum[3];
}

void Momentum::write() {
    if (log_) {
        char vol[32];
        std::snprintf(vol, sizeof(vol), "%g", volume_);
        host_.log() << "momentum " << name_ << " write:\n    Sum of Momentum (volume " << vol << ")\n"
                    << "        linear  : (" << host_.num(momentum_.x) << " " << host_.num(momentum_.y) << " "
                    << host_.num(momentum_.z) << ")\n\n";
    }
    if (!writeToFile_) return;
    DatFile& f = file("momentum");
    if (!headerWritten_) {
        f.header("Momentum");
        f.os() << "#\n";
        f.columns({"(momentum_x momentum_y momentum_z)", "volume"});
        headerWritten_ = true;
    }
    f.time(host_.timeName());
    f << momentum_ << volume_;
    f.endRow();
}

}  // namespace vela::functionObjects

namespace vela::functionObjects {

// ============================================================== abort

namespace {

const char* abortText(Host::StopAt a) {
    switch (a) {
        case Host::StopAt::writeNow:
            return "stop and write data";
        case Host::StopAt::noWriteNow:
            return "stop without writing data";
        default:
            return "stop after next data write";
    }
}

}  // namespace

Abort::Abort(Host& host, std::string name, const io::Dictionary& dict) : FunctionObject(host, std::move(name), dict) {
    file_ = dict.getOrDefault<std::string>("file", "$FOAM_CASE/" + name_);
    for (const char* var : {"${FOAM_CASE}", "$FOAM_CASE", "<case>"}) {
        const std::size_t i = file_.find(var);
        if (i != std::string::npos) file_.replace(i, std::strlen(var), host.caseRef().dir());
    }
    file_ = std::filesystem::absolute(file_).lexically_normal().string();
    const std::string action = dict.getOrDefault<std::string>("action", "nextWrite");
    if (action == "writeNow")
        action_ = Host::StopAt::writeNow;
    else if (action == "noWriteNow")
        action_ = Host::StopAt::noWriteNow;
    else if (action == "nextWrite")
        action_ = Host::StopAt::nextWrite;
    else
        throw std::runtime_error(dict.path() + ": action " + action + " (nextWrite, writeNow or noWriteNow)");
    removeFile();  // a stale file from an earlier run does not count
    if (log_) host.log() << "abort activated (" << abortText(action_) << ")\n    File: \"" << file_ << "\"\n";
}

void Abort::removeFile() const {
    if (!parallel::master()) return;
    std::error_code ec;
    std::filesystem::remove(file_, ec);
}

void Abort::execute() {
    if (triggered_) return;
    scalar found = parallel::master() && std::filesystem::exists(file_) ? scalar(1) : scalar(0);
    found = parallel::max(found);
    if (found <= 0) return;
    triggered_ = true;
    host_.requestStop(action_);
    host_.log() << "USER REQUESTED ABORT (timeIndex=" << host_.timeIndex() << "): " << abortText(action_) << "\n";
}

void Abort::end() { removeFile(); }

}  // namespace vela::functionObjects

namespace vela::functionObjects {

// ============================================================== setTimeStep

SetTimeStep::SetTimeStep(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    if (!host.caseRef().control().adjustTimeStep) {
        throw std::runtime_error(dict.path() + ": set adjustTimeStep true to allow time step control (setTimeStep)");
    }
    std::shared_ptr<fv::Function1<scalar>> f = fv::Function1<scalar>::New("deltaT", dict);
    host.setDeltaTFunction([f](double t) { return static_cast<double>(f->value(t)); });
}

}  // namespace vela::functionObjects

namespace vela::functionObjects {

namespace {

void toLocalAxes(label n, const Vec3* x, Vec3 e1, Vec3 e2, Vec3 e3, Vec3* out) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const Vec3 v = x[i];
            out[i] = Vec3{e1.x * v.x + e1.y * v.y + e1.z * v.z, e2.x * v.x + e2.y * v.y + e2.z * v.z,
                          e3.x * v.x + e3.y * v.y + e3.z * v.z};
        });
}

}  // namespace

// ============================================================== fieldCoordinateSystemTransform

FieldCoordinateSystemTransform::FieldCoordinateSystemTransform(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    fields_ = dict.get<std::vector<std::string>>("fields");
    Vec3 origin;
    fv::options_detail::readCoordinateSystem(dict.subDict("coordinateSystem"), origin, e1_, e2_, e3_);
}

void FieldCoordinateSystemTransform::execute() {
    const fv::FvContext& ctx = host_.context();
    if (results_.empty()) {
        for (const std::string& f : fields_) {
            Result r;
            r.field = f;
            const std::string n = f + ":Transformed";
            if (scalarField(f))
                r.s = std::make_unique<fv::volScalarField>(ctx, n, scalar(0), "calculated");
            else if (vectorField(f))
                r.v = std::make_unique<fv::volVectorField>(ctx, n, Vec3{}, "calculated");
            else
                throw std::runtime_error("function object " + name_ + ": field " + f + " not found");
            r.dims = dimensionsOf(f);
            if (r.s) publish(*r.s, &r.dims);
            if (r.v) publish(*r.v, &r.dims);
            results_.push_back(std::move(r));
        }
    }
    for (Result& r : results_) {
        if (r.s) {
            // A scalar is the same in any axes.
            const fv::volScalarField& x = *scalarField(r.field);
            r.s->internal() = x.internal().clone();
            r.s->boundary() = x.boundary().clone();
        } else {
            const fv::volVectorField& x = *vectorField(r.field);
            toLocalAxes(x.internal().size(), x.internal().data(), e1_, e2_, e3_, r.v->internal().data());
            toLocalAxes(x.boundary().size(), x.boundary().data(), e1_, e2_, e3_, r.v->boundary().data());
        }
    }
}

void FieldCoordinateSystemTransform::write() {
    if (results_.empty()) execute();
    for (const Result& r : results_) {
        const std::string n = r.s ? r.s->name() : r.v->name();
        if (log_)
            host_.log() << "    functionObjects::fieldCoordinateSystemTransform " << name_ << " writing field: " << n
                        << "\n";
        writeField(r.s ? solvers::toFieldData(*r.s, r.dims, "calculated")
                       : solvers::toFieldData(*r.v, r.dims, "calculated"));
    }
    if (log_) host_.log() << "\n";
}

// ============================================================== processorField

ProcessorField::ProcessorField(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {}

void ProcessorField::execute() {
    if (field_) return;
    const scalar rank = static_cast<scalar>(parallel::myRank());
    field_ = std::make_unique<fv::volScalarField>(host_.context(), "processorID", rank, "calculated");
    publish(*field_, &dims_);
}

void ProcessorField::write() {
    if (!field_) execute();
    writeField(solvers::toFieldData(*field_, dims_, "calculated"));
}

}  // namespace vela::functionObjects

namespace vela::functionObjects {

// ============================================================== timeActivatedFileUpdate

namespace {

std::string casePath(std::string p, const std::string& caseDir) {
    for (const char* var : {"${FOAM_CASE}", "$FOAM_CASE", "<case>"}) {
        const std::size_t i = p.find(var);
        if (i != std::string::npos) p.replace(i, std::strlen(var), caseDir);
    }
    return std::filesystem::absolute(p).lexically_normal().string();
}

}  // namespace

TimeActivatedFileUpdate::TimeActivatedFileUpdate(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    const std::string dir = host.caseRef().dir();
    target_ = casePath(dict.get<std::string>("fileToUpdate"), dir);
    // timeVsFile ((t0 "file0") (t1 "file1") ...), sorted by time.
    for (const auto& e : dict.get<std::vector<std::vector<std::string>>>("timeVsFile")) {
        if (e.size() != 2) throw std::runtime_error(dict.path() + ": timeVsFile entries are (time file) pairs");
        entries_.push_back({std::stod(e[0]), casePath(e[1], dir)});
    }
    std::stable_sort(entries_.begin(), entries_.end(), [](const Entry& a, const Entry& b) { return a.time < b.time; });
    if (log_) {
        host.log() << "timeActivatedFileUpdate " << name_ << " output:\n    time vs file list:\n";
        for (const Entry& e : entries_) host.log() << "    " << host.num(e.time) << "\t\"" << e.file << "\"\n";
        host.log() << "\n";
    }
    for (const Entry& e : entries_) {
        if (!std::filesystem::exists(e.file))
            throw std::runtime_error(dict.path() + ": timeVsFile file " + e.file + " not found");
    }
    update();
}

void TimeActivatedFileUpdate::update() {
    // The last entry whose time has been reached, copied once.
    const double t = host_.time();
    std::size_t i = next_;
    while (i < entries_.size() && t >= entries_[i].time) ++i;
    if (i == next_) return;
    next_ = i;
    const Entry& e = entries_[i - 1];
    if (log_) {
        host_.log() << "timeActivatedFileUpdate: copying file\n\"" << e.file << "\"\nto:\n\"" << target_ << "\"\n\n";
    }
    if (!parallel::master()) return;
    // Through a temporary file, so that a reader never sees half a file.
    const std::string tmp = target_ + ".tmp";
    std::filesystem::copy_file(e.file, tmp, std::filesystem::copy_options::overwrite_existing);
    std::filesystem::rename(tmp, target_);
}

void TimeActivatedFileUpdate::execute() { update(); }

}  // namespace vela::functionObjects

namespace vela::functionObjects {

// ============================================================== proudmanAcousticPower

namespace {

// P_A = alphaEps rho epsilon Mt^5, Mt = sqrt(2k)/a; L_P = 10 log10(P_A/1e-12).
// rho, the speed of sound and epsilon per element, or (null) constants /
// betaStar k omega.
void proudman(label n, scalar alphaEps, const scalar* rho, scalar rhoInf, bool compressible,
              thermo::ThermoProperties props, const scalar* p, const scalar* T, const scalar* psi, scalar aRef,
              const scalar* k, const scalar* eps, const scalar* omega, scalar* PA, scalar* LP) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar a = compressible ? sqrt(props.gamma(p[i], T[i]) / psi[i]) : aRef;
            const scalar r = rho ? rho[i] : rhoInf;
            const scalar e = eps ? eps[i] : scalar(0.09) * k[i] * omega[i];
            const scalar Mt = sqrt(scalar(2) * k[i]) / a;
            const scalar P = alphaEps * r * e * Mt * Mt * Mt * Mt * Mt;
            PA[i] = P;
            LP[i] = scalar(10) * log10(P / scalar(1e-12));
        });
}

}  // namespace

ProudmanAcousticPower::ProudmanAcousticPower(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    alphaEps_ = dict.getOrDefault<double>("alphaEps", 0.1);
    if (!host.thermo()) {
        rhoInf_ = dict.get<double>("rhoInf");
        aRef_ = dict.get<double>("aRef");
    }
    if (!host.findScalarField("k") || (!host.findScalarField("epsilon") && !host.findScalarField("omega"))) {
        throw std::runtime_error(dict.path() + ": proudmanAcousticPower needs a k-epsilon or k-omega model");
    }
    const fv::FvContext& ctx = host.context();
    PA_ = std::make_unique<fv::volScalarField>(ctx, name_ + ":P_A", scalar(0), "calculated");
    LP_ = std::make_unique<fv::volScalarField>(ctx, name_ + ":L_P", scalar(0), "calculated");
    publish(*PA_, &dimsP_);
    publish(*LP_, &dimsL_);
}

void ProudmanAcousticPower::execute() {
    const thermo::FluidThermo* th = host_.thermo();
    const fv::volScalarField& k = *host_.findScalarField("k");
    const fv::volScalarField* eps = host_.findScalarField("epsilon");
    const fv::volScalarField* omega = eps ? nullptr : host_.findScalarField("omega");
    const fv::volScalarField* rho = th ? host_.rho() : nullptr;
    if (th && !rho) rho = host_.findScalarField("rho");
    const thermo::ThermoProperties props = th ? th->properties() : thermo::ThermoProperties{};
    const auto run = [&](bool boundary) {
        auto d = [&](const fv::volScalarField* f) -> const scalar* {
            return f ? (boundary ? f->boundary().data() : f->internal().data()) : nullptr;
        };
        const label n = boundary ? PA_->boundary().size() : PA_->internal().size();
        proudman(n, static_cast<scalar>(alphaEps_), d(rho), static_cast<scalar>(rhoInf_), th != nullptr, props,
                 th ? d(&th->p()) : nullptr, th ? d(&th->T()) : nullptr, th ? d(&th->psi()) : nullptr,
                 static_cast<scalar>(aRef_), d(&k), d(eps), d(omega),
                 boundary ? PA_->boundary().data() : PA_->internal().data(),
                 boundary ? LP_->boundary().data() : LP_->internal().data());
    };
    run(false);
    run(true);
}

void ProudmanAcousticPower::write() {
    if (log_) host_.log() << "proudmanAcousticPower " << name_ << " write:\n";
    for (const fv::volScalarField* f : {PA_.get(), LP_.get()}) {
        if (log_) host_.log() << "    writing field " << f->name() << "\n";
        writeField(solvers::toFieldData(*f, f == PA_.get() ? dimsP_ : dimsL_, "calculated"));
    }
    if (log_) host_.log() << "\n";
}

}  // namespace vela::functionObjects

namespace vela::functionObjects {

// ============================================================== DESModelRegions

namespace {

// Boundary values of the region field: 0 on walls, 1 elsewhere (what
// OpenFOAM v1912 writes; its LES region of the boundary faces).
void regionBoundary(label nb, const char* wall, scalar* b) {
    parallel_for(nb, VELA_LAMBDA(label i) { b[i] = wall[i] ? scalar(0) : scalar(1); });
}

}  // namespace

DESModelRegions::DESModelRegions(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    result_ = dict.getOrDefault<std::string>("result", name_);
    if (host.compressible()) io::refuse("functionObjects", "DESModelRegions in compressible solvers");
    field_ = std::make_unique<fv::volScalarField>(host.context(), result_, scalar(0), "calculated");
    if (!host.turbulence().lesRegion(field_->internal().data())) {
        throw std::runtime_error(dict.path() + ": DESModelRegions needs a SpalartAllmaras DES model (found " +
                                 host.turbulence().type() + ")");
    }
    // Wall faces (boundary-face flags) for the boundary values.
    const auto& pl = host.context().patches();
    const label nInt = host.context().nInternalFaces();
    std::vector<char> wall(static_cast<std::size_t>(field_->boundary().size()), 0);
    for (label i : wallPatches()) {
        for (label k = 0; k < pl[i].size; ++k) wall[static_cast<std::size_t>(pl[i].start - nInt + k)] = 1;
    }
    wall_.assign(wall);
    volumes_ = computeGeometry(host.polyMesh()).cellVolumes;
    publish(*field_, &dims_);
    if (log_) host.log() << "DESModelRegions " << name_ << ":\n\n";
}

void DESModelRegions::execute() {
    // As OpenFOAM v1912: the LES cells' share of the volume, in per cent.
    host_.turbulence().lesRegion(field_->internal().data());
    regionBoundary(field_->boundary().size(), wall_.data(), field_->boundary().data());
    const std::vector<scalar> r = field_->internalToHost();
    double les = 0, total = 0;
    for (std::size_t c = 0; c < r.size(); ++c) {
        les += static_cast<double>(r[c]) * volumes_[c];
        total += volumes_[c];
    }
    if (parallel::nRanks() > 1) {
        scalar s[2] = {static_cast<scalar>(les), static_cast<scalar>(total)};
        parallel::sum(s, 2);
        les = s[0];
        total = s[1];
    }
    const double lesPct = total > 0 ? 100.0 * les / total : 0.0;
    const double rasPct = 100.0 - lesPct;
    if (log_) {
        host_.log() << "DESModelRegions " << name_ << " execute:\n    LES = " << host_.num(lesPct)
                    << " % (volume)\n    RAS = " << host_.num(rasPct) << " % (volume)\n\n";
    }
    DatFile& f = file("DESModelRegions");
    if (!headerWritten_) {
        f.header("DES model region coverage (% volume)");
        f.columns({"LES", "RAS"});
        headerWritten_ = true;
    }
    // The time as a number, unpadded (v1912).
    f.os() << f.fmt(host_.time());
    f << lesPct << rasPct;
    f.endRow();
}

void DESModelRegions::write() {
    if (log_) host_.log() << "DESModelRegions " << name_ << " output:\n    writing field " << result_ << "\n\n";
    writeField(solvers::toFieldData(*field_, dims_, "calculated"));
}

}  // namespace vela::functionObjects
