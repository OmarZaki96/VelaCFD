// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// limitFields, reference and momentum, as OpenFOAM v1912 (matched
// black-box, see docs/function-objects.md).

#include <typeinfo>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iterator>
#include <limits>
#include <map>
#include <ostream>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <system_error>
#include <type_traits>

#include "../utilities/meshed_surface_io.hpp"
#include "point_interpolation.hpp"
#include "types.hpp"
#include "vela/core/exec.hpp"
#include "vela/fa/kinematic_thin_film.hpp"
#include "vela/fv/function1.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/models/ras.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/thermo/fluid_thermo.hpp"
#include "vela/utilities/shape_mesh.hpp"
#include "vtp_surface.hpp"

namespace vela::functionObjects {

namespace {
// OpenFOAM 13/14 raw setWriter column titles: right-aligned in the column
// width, a name of that width or longer cut to width - 3 characters + "...".
std::string foundationColumnName(const std::string& nm, int width) {
    const std::size_t w = static_cast<std::size_t>(std::max(width, 3));
    if (nm.size() < w) return std::string(w - nm.size(), ' ') + nm;
    return nm.substr(0, w - 3) + "...";
}
}  // namespace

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
            // OpenFOAM's fixedValue holds its value in the patch field
            // itself, so the clipped value stays (every version); VelaCFD's
            // keeps it as refValue, which the next evaluation restored.
            const std::vector<scalar> b = x.boundary().toHost();
            for (label i = 0; i < x.nPatches(); ++i) {
                fv::PatchField<scalar>& pf = x.patchField(i);
                auto* m = dynamic_cast<fv::MixedPatchField<scalar>*>(&pf);
                if (!m || typeid(*m) != typeid(fv::MixedPatchField<scalar>) ||
                    m->kind() != fv::MixedPatchField<scalar>::Kind::fixedValue || pf.size() == 0)
                    continue;
                const auto b0 = static_cast<std::ptrdiff_t>(pf.boundaryStart());
                m->refValue().assign(std::vector<scalar>(b.begin() + b0, b.begin() + b0 + pf.size()));
            }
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
    // -postProcess writes the limited fields back; a run (v1912 and every
    // ESI release) writes them at the function object's own write times
    // too, over the solver's (unlimited) fields of a write time. OpenFOAM
    // 13/14 write them with the solver's fields only.
    if (!host_.postProcessing() && io::foundationDialect()) return;
    for (const std::string& f : fields_) {
        if (const fv::volScalarField* s = scalarField(f))
            writeField(solvers::toFieldData(*s, readStartField(f)));
        else if (const fv::volVectorField* v = vectorField(f))
            writeField(solvers::toFieldData(*v, readStartField(f)));
    }
}

// ============================================================== reference

namespace {
// A scalar or vector entry as its components.
std::vector<double> numbers(const io::Dictionary& dict, const std::string& key) {
    try {
        const Vec3 v = dict.get<Vec3>(key);
        return {v.x, v.y, v.z};
    } catch (const std::exception&) {
        return {dict.get<double>(key)};
    }
}
}  // namespace

Reference::Reference(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    field_ = dict.get<std::string>("field");
    result_ = dict.getOrDefault<std::string>("result", "reference(" + field_ + ")");
    scale_ = dict.getOrDefault<double>("scale", 1.0);
    dict.findEntry("offset");  // read at each execution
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
    if (io::esiSince(2112)) {
        // OpenFOAM v2412 (since v2112): refValue is a Function1 of time (sample,
        // functionObjectValue or a constant), read from this dictionary.
        if (const io::Entry* rv = dict.findEntry("refValue")) {
            rv->markUsed();
            std::string kind;
            if (!rv->isDict()) {
                try {
                    kind = dict.get<std::string>("refValue");
                } catch (const std::exception&) {
                    kind.clear();  // a number or a vector
                }
            }
            if (kind == "sample") {
                if (!sample_) throw std::runtime_error(dict.path() + ": refValue sample needs a position");
                refKind_ = RefKind::Sample;
            } else if (kind == "functionObjectValue") {
                refKind_ = RefKind::FunctionObject;
                refObject_ = dict.get<std::string>("functionObject");
                refResult_ = dict.get<std::string>("functionObjectResult");
                if (dict.findEntry("defaultValue")) {
                    refDefault_ = true;
                    refDefaultValue_ = numbers(dict, "defaultValue");
                }
            } else {
                refKind_ = RefKind::Constant;
                refConstant_ = numbers(dict, "refValue");
            }
        } else {
            throw std::runtime_error(dict.path() + ": refValue: keyword not found (OpenFOAM v2412 needs it)");
        }
        if (log_) host.log() << "reference " << name_ << "\n    field: " << field_ << "\n\n";
    } else if (dict.findEntry("refValue") && !(sample_ && dict.getOrDefault<std::string>("refValue", "") == "sample")) {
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
    if (refKind_ != RefKind::V1912) {
        std::vector<double> v;
        if (refKind_ == RefKind::Sample) {
            const T x = sampleValue(f);
            if constexpr (std::is_same_v<T, Vec3>)
                v = {x.x, x.y, x.z};
            else
                v = {static_cast<double>(x)};
        } else if (refKind_ == RefKind::Constant) {
            v = refConstant_;
        } else {
            const auto it = host_.functionObjectsByName.find(refObject_);
            const std::map<std::string, std::vector<double>>* results =
                it != host_.functionObjectsByName.end() ? &it->second->namedResults() : nullptr;
            const auto r = results ? results->find(refResult_) : decltype(results->end()){};
            if (results && r != results->end())
                v = r->second;
            else if (refDefault_)
                v = refDefaultValue_;
            else
                throw std::runtime_error("function object " + name_ + ": result " + refResult_ +
                                         " not found in function object " + refObject_);
        }
        if constexpr (std::is_same_v<T, Vec3>) {
            if (v.size() != 3) throw std::runtime_error("function object " + name_ + ": refValue is not a vector");
            ref = Vec3(static_cast<scalar>(v[0]), static_cast<scalar>(v[1]), static_cast<scalar>(v[2]));
            if (log_)
                host_.log() << "    Reference value: (" << host_.num(ref.x) << " " << host_.num(ref.y) << " "
                            << host_.num(ref.z) << ")\n";
        } else {
            if (v.size() != 1) throw std::runtime_error("function object " + name_ + ": refValue is not a scalar");
            ref = static_cast<scalar>(v[0]);
            if (log_) host_.log() << "    Reference value: " << host_.num(ref) << "\n";
        }
    } else if (sample_) {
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
    if (log_ && refKind_ == RefKind::V1912) host_.log() << "\n";
}

// =================================================== hydrostaticPressure

HydrostaticPressure::HydrostaticPressure(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    HydrostaticPressureRequest r;
    r.pRgh = dict.getOrDefault<std::string>("p_rgh", r.pRgh);
    const std::string phName = dict.getOrDefault<std::string>("ph_rgh", "ph_rgh");
    r.rho = dict.getOrDefault<std::string>("rho", r.rho);
    r.U = dict.getOrDefault<std::string>("U", r.U);
    r.gh = dict.getOrDefault<std::string>("gh", r.gh);
    r.ghf = dict.getOrDefault<std::string>("ghf", r.ghf);
    r.nCorrectors = dict.getOrDefault<label>("nCorrectors", r.nCorrectors);
    r.log = log_;
    const std::string pRef = dict.getOrDefault<std::string>("pRef", "pRef");
    if (pRef == "pInf") {
        r.pRef = static_cast<scalar>(dict.get<double>("pRefValue"));
    } else if (pRef != "none") {
        // A uniformDimensionedScalarField of the solver: v1912's buoyant
        // solvers register none (OpenFOAM stops with a lookup error).
        throw std::runtime_error(dict.path() + ": pRef " + pRef +
                                 ": the solver has no such field (use pRef none or pInf with pRefValue)");
    }
    // ph_rgh: MUST_READ from the start time, written at write times.
    phData_ = host_.caseRef().readField(phName, host_.timeName());
    ph_ = std::make_unique<fv::volScalarField>(solvers::makeVolField<scalar>(host_.context(), phData_));
    r.phRgh = ph_.get();
    r.phRghData = &phData_;
    if (host_.timeIndex() == 0 || dict.getOrDefault<bool>("reInitialise", false)) {
        const std::string why = host_.hydrostaticPressure(r);
        if (!why.empty()) throw std::runtime_error(dict.path() + ": hydrostaticPressure: " + why);
    }
}

std::vector<io::FieldData> HydrostaticPressure::writeData() const { return {solvers::toFieldData(*ph_, phData_)}; }

// ============================================================== momentum

Momentum::Momentum(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    const std::string regionType = dict.getOrDefault<std::string>("regionType", "all");
    if (regionType != "all") {
        throw std::runtime_error(dict.path() + ": regionType " + regionType + " is not supported (all)");
    }
    rhoRef_ = dict.getOrDefault<double>("rhoRef", 1.0);
    writeToFile_ = dict.getOrDefault<bool>("writeToFile", true);
    cylindrical_ = dict.getOrDefault<bool>("cylindrical", false);
    if (cylindrical_) {
        cs_.read(dict);
    } else {
        // v1912 reads the coordinate system only with cylindrical true
        // (kivaTest sets origin and rotation with cylindrical false).
        const std::function<void(const io::Entry&)> mark = [&](const io::Entry& e) {
            e.markUsed();
            if (e.isDict())
                for (const io::Entry* c : e.dict().entries()) mark(*c);
        };
        for (const char* key : {"origin", "rotation", "coordinateSystem", "e1", "e3", "axis"}) {
            if (const io::Entry* e = dict.findEntry(key)) mark(*e);
        }
    }
    writePosition_ = dict.getOrDefault<bool>("writePosition", false) && cylindrical_;
    // writeMomentum and writeVelocity: OpenFOAM v1912 announces the fields
    // but does not write them (checked against the pipeCyclic tutorial),
    // so neither does VelaCFD. writePosition writes
    // the cylindrical positions (cylindrical true only).
    // v2412 writes the momentum field (U V rho, <name>:momentum or, by
    // default, momentum) and with cylindrical true the angular fields.
    // (Written since v2112: v2006-v2106 announce them as v1912 does.)
    writeMomentum_ = dict.getOrDefault<bool>("writeMomentum", false) && io::esiSince(2112);
    const bool writeVelocity = dict.getOrDefault<bool>("writeVelocity", false);
    // U, p and rho (v1912 and every ESI release): VelaCFD takes the
    // solver's own fields.
    if (!io::foundationDialect()) {
        for (const char* key : {"U", "p", "rho"}) {
            if (dict.getOrDefault<std::string>(key, key) != key)
                io::notices().ignored(dict.sourceName(), "functions/" + name_ + "/" + key,
                                      "momentum uses the solver's own " + std::string(key));
        }
    }
    if (io::esiSince(2112)) {
        // The momentum field's name (scopedName) follows useNamePrefix.
        dict.getOrDefault<bool>("useNamePrefix", false);
        if (cylindrical_ && (writeMomentum_ || writeVelocity))
            io::notices().ignored(dict.sourceName(), "functions/" + name_ + "/writeMomentum",
                                  "momentum: the angularMomentum/angularVelocity fields of v2112 and later are not written");
    }
    const MeshGeometry g = computeGeometry(host.polyMesh());
    volumes_ = g.cellVolumes;
    if (cylindrical_) {
        cellCentres_ = g.cellCentres;
        faceCentres_ = g.faceCentres;
    }
    if (log_) host.log() << "momentum " << name_ << ":\nIntegrating for selection: all (region0)\n\n";
}

void Momentum::execute() {
    // Current geometry: v1912 uses mesh V() and C() of the moving mesh.
    const MeshGeometry& g = host_.context().mesh().hostGeometry();
    volumes_ = g.cellVolumes;
    if (cylindrical_) cellCentres_ = g.cellCentres;
    const std::vector<Vec3> U = host_.U().internalToHost();
    std::vector<scalar> rho;
    if (host_.compressible() && host_.rho()) rho = host_.rho()->internalToHost();
    double sum[7] = {0, 0, 0, 0, 0, 0, 0};
    for (std::size_t c = 0; c < U.size(); ++c) {
        const double r = rho.empty() ? rhoRef_ : static_cast<double>(rho[c]);
        const double v = volumes_[c];
        sum[0] += r * v * U[c].x;
        sum[1] += r * v * U[c].y;
        sum[2] += r * v * U[c].z;
        sum[3] += v;
        if (cylindrical_) {
            // angularVelocity * V * rho (OpenFOAM's order of products)
            const Vec3 w = cs_.toLocal(cellCentres_[c], U[c]);
            sum[4] += (w.x * v) * r;
            sum[5] += (w.y * v) * r;
            sum[6] += (w.z * v) * r;
        }
    }
    if (parallel::nRanks() > 1) {
        scalar s[7];
        for (int k = 0; k < 7; ++k) s[k] = static_cast<scalar>(sum[k]);
        parallel::sum(s, 7);
        for (int k = 0; k < 7; ++k) sum[k] = s[k];
    }
    momentum_ = Vec3{static_cast<scalar>(sum[0]), static_cast<scalar>(sum[1]), static_cast<scalar>(sum[2])};
    namedResults_["momentum_x"] = {sum[0]};
    namedResults_["momentum_y"] = {sum[1]};
    namedResults_["momentum_z"] = {sum[2]};
    namedResults_["momentum_r"] = {sum[4]};
    namedResults_["momentum_rtheta"] = {sum[5]};
    namedResults_["momentum_axis"] = {sum[6]};
    angular_ = Vec3{static_cast<scalar>(sum[4]), static_cast<scalar>(sum[5]), static_cast<scalar>(sum[6])};
    volume_ = sum[3];
    // v1912 logs and appends the row when it executes.
    report();
}

void Momentum::report() {
    if (log_) {
        char vol[32];
        std::snprintf(vol, sizeof(vol), "%g", volume_);
        host_.log() << "momentum " << name_ << " write:\n    Sum of Momentum (volume " << vol << ")\n"
                    << "        linear  : (" << host_.num(momentum_.x) << " " << host_.num(momentum_.y) << " "
                    << host_.num(momentum_.z) << ")\n";
        if (cylindrical_) {
            host_.log() << "        angular : (" << host_.num(angular_.x) << " " << host_.num(angular_.y) << " "
                        << host_.num(angular_.z) << ")\n";
        }
        host_.log() << "\n";
    }
    if (writeToFile_) {
        DatFile& f = file("momentum");
        if (!headerWritten_) {
            if (cylindrical_) {
                f.header("Momentum, Angular Momentum");
                f.headerValue("origin", f.fmt(cs_.origin));
                f.headerValue("axis", f.fmt(cs_.c2));
            } else {
                f.header("Momentum");
            }
            f.os() << "#\n";
            if (cylindrical_) {
                f.columns(
                    {"(momentum_x momentum_y momentum_z)", "(momentum_r momentum_rtheta momentum_axis)", "volume"});
            } else {
                f.columns({"(momentum_x momentum_y momentum_z)", "volume"});
            }
            headerWritten_ = true;
        }
        f.time(host_.timeName());
        f << momentum_;
        if (cylindrical_) f << angular_;
        f << volume_;
        f.endRow();
    }
}

namespace {
scalar cmptOf(const Vec3& v, int k) { return k == 0 ? v.x : k == 1 ? v.y : v.z; }
}  // namespace

std::vector<io::FieldData> Momentum::writeData() const {
    std::vector<io::FieldData> out;
    if (writeMomentum_) {
        // U V rho of the current fields (the solver writes before the
        // objects execute); calculated boundary values stay 0 (OpenFOAM
        // sets the cells only).
        const std::vector<Vec3> U = host_.U().internalToHost();
        std::vector<scalar> rho;
        if (host_.compressible() && host_.rho()) rho = host_.rho()->internalToHost();
        const std::vector<scalar>& V = host_.context().mesh().hostGeometry().cellVolumes;
        io::FieldData fd;
        fd.name = scopedName("momentum");
        fd.className = "volVectorField";
        fd.nComponents = 3;
        fd.dimensions = solvers::dimensions(1, 1, -1);
        fd.internalUniform = false;
        for (std::size_t c = 0; c < U.size(); ++c) {
            const double r = rho.empty() ? rhoRef_ : static_cast<double>(rho[c]);
            const double v = V[c];
            fd.internal.insert(fd.internal.end(), {(U[c].x * v) * r, (U[c].y * v) * r, (U[c].z * v) * r});
        }
        for (const auto& p : host_.polyMesh().patches) {
            io::PatchFieldData pd;
            pd.name = p.name;
            pd.type = fv::isConstraintPatchType(p.type) ? p.type : "calculated";
            pd.hasValue = !(pd.type == "empty" || pd.type == "symmetryPlane" || pd.type == "symmetry" ||
                            pd.type == "wedge" || pd.type == "cyclic");
            pd.valueUniform = true;
            if (pd.hasValue) pd.value = {0, 0, 0};
            fd.patches.push_back(std::move(pd));
        }
        out.push_back(std::move(fd));
    }
    if (!writePosition_) return out;
    // momentum:cyl_r, cyl_theta and cyl_z: the cylindrical positions of the
    // cell centres and boundary faces (calculated, constraint types kept).
    const PolyMesh& pm = host_.polyMesh();
    const char* names[3] = {"cyl_r", "cyl_theta", "cyl_z"};
    const io::DimensionSet dims[3] = {solvers::dimensions(0, 1, 0), solvers::dimensions(0, 0, 0),
                                      solvers::dimensions(0, 1, 0)};
    for (int k = 0; k < 3; ++k) {
        io::FieldData fd;
        fd.name = scopedName(names[k]);
        fd.className = "volScalarField";
        fd.nComponents = 1;
        fd.dimensions = dims[k];
        fd.internalUniform = false;
        for (const Vec3& c : cellCentres_) fd.internal.push_back(static_cast<double>(cmptOf(cs_.localPosition(c), k)));
        for (const auto& p : pm.patches) {
            io::PatchFieldData pd;
            pd.name = p.name;
            pd.type = fv::isConstraintPatchType(p.type) ? p.type : "calculated";
            pd.hasValue = !(pd.type == "empty" || pd.type == "symmetryPlane" || pd.type == "symmetry" ||
                            pd.type == "wedge" || pd.type == "cyclic");
            pd.valueUniform = false;
            if (pd.hasValue) {
                for (label f = 0; f < p.size; ++f)
                    pd.value.push_back(static_cast<double>(cmptOf(cs_.localPosition(faceCentres_[p.start + f]), k)));
            }
            fd.patches.push_back(std::move(pd));
        }
        out.push_back(std::move(fd));
    }
    return out;
}

}  // namespace vela::functionObjects

namespace vela::functionObjects {

// ============================================================== norm

Norm::Norm(Host& host, std::string name, const io::Dictionary& dict) : FunctionObject(host, std::move(name), dict) {
    field_ = dict.get<std::string>("field");
    norm_ = dict.get<std::string>("norm");
    namedResult_ = dict.found("result");
    result_ = dict.getOrDefault<std::string>("result", "norm(" + field_ + ")");
    if (norm_ == "Lp") {
        p_ = dict.get<double>("p");
        if (p_ < 1) throw std::runtime_error(dict.path() + "/p: must be >= 1");
    } else if (norm_ == "composite") {
        divisor_ = fv::Function1<scalar>::New("divisor", dict);
    } else if (norm_ == "divisorField") {
        divisorField_ = dict.get<std::string>("divisorField");
    } else if (norm_ != "L1" && norm_ != "L2" && norm_ != "max") {
        throw std::runtime_error(dict.path() + "/norm: unknown norm " + norm_ +
                                 " (L1, L2, Lp, max, composite, divisorField)");
    }
    if (!namedResult_) result_ = defaultResult(0);
}

// OpenFOAM's norm sets no result name, so the field keeps the name of its
// expression, numbers in the stream's default form; composite's divisor is
// its value when first executed (every release, from v2206).
std::string Norm::defaultResult(double t) const {
    auto g = [](double x) {
        std::ostringstream o;
        o << x;
        return o.str();
    };
    std::string d;
    if (norm_ == "L1") {
        d = "sumMag(" + field_ + ")";
    } else if (norm_ == "L2") {
        d = "mag(" + field_ + ")";
    } else if (norm_ == "Lp") {
        d = "pow(pow(mag(" + field_ + ")," + g(p_) + ")," + g(1.0 / p_) + ")";
    } else if (norm_ == "max") {
        d = "max(mag(" + field_ + "))";
    } else if (norm_ == "composite") {
        d = g(static_cast<double>(divisor_->value(static_cast<scalar>(t))));
    } else {
        d = divisorField_;
    }
    return "(" + field_ + "|stabilise(" + d + ",1e-15))";
}

namespace {

double stabilised(double x) {
    constexpr double small = 1e-15;  // OpenFOAM SMALL
    return x >= 0 ? x + small : x - small;
}

template <class T>
double magOf(const T& v) {
    if constexpr (std::is_same_v<T, scalar>) {
        return std::abs(static_cast<double>(v));
    } else {
        return static_cast<double>(mag(v));
    }
}

}  // namespace

void Norm::execute() {
    const fv::volScalarField* xs = scalarField(field_);
    const fv::volVectorField* xv = xs ? nullptr : vectorField(field_);
    if (!xs && !xv) return;  // OpenFOAM: nothing when the field is missing
    const fv::FvContext& ctx = host_.context();
    if (ctx.mesh().nGhosts() > 0)
        io::refuse("functionObjects", "functions/" + name_ + ": norm on a mesh with coupled patches");
    std::vector<char> active(static_cast<std::size_t>(ctx.mesh().nFaces() - ctx.nInternalFaces()), 1);
    for (const auto& p : ctx.patches())
        if (p.type == "empty")
            for (label i = 0; i < p.size; ++i) active[static_cast<std::size_t>(p.start - ctx.nInternalFaces() + i)] = 0;
    // (OpenFOAM's store takes the expression's name the first time and
    // keeps it: composite's name has the divisor of the first execution.)
    if (!namedResult_ && norm_ == "composite" && !s_ && !v_) result_ = defaultResult(host_.time());
    std::vector<scalar> divC, divB;  // divisorField values
    if (norm_ == "divisorField") {
        const fv::volScalarField* d = scalarField(divisorField_);
        if (!d) throw std::runtime_error("function object " + name_ + ": divisorField " + divisorField_ + " not found");
        divC = d->internalToHost();
        divB = d->boundaryToHost();
    }
    const auto run = [&](auto& out, const auto& x) {
        using T = std::decay_t<decltype(x.internalToHost()[0])>;
        std::vector<T> c = x.internalToHost(), b = x.boundaryToHost();
        double global = 0;  // L1, max, composite
        if (norm_ == "L1") {
            for (const T& v : c) global += magOf(v);
            global = parallel::sum(static_cast<scalar>(global));
        } else if (norm_ == "max") {
            global = -std::numeric_limits<double>::max();
            for (const T& v : c) global = std::max(global, magOf(v));
            for (std::size_t i = 0; i < b.size(); ++i)
                if (active[i]) global = std::max(global, magOf(b[i]));
            global = parallel::max(static_cast<scalar>(global));
        } else if (norm_ == "composite") {
            global = static_cast<double>(divisor_->value(static_cast<scalar>(host_.time())));
        }
        const auto divide = [&](std::vector<T>& vals, const std::vector<scalar>* dv) {
            for (std::size_t i = 0; i < vals.size(); ++i) {
                double d = global;
                if (norm_ == "L2") {
                    d = magOf(vals[i]);
                } else if (norm_ == "Lp") {
                    d = std::pow(std::pow(magOf(vals[i]), p_), 1.0 / p_);
                } else if (norm_ == "divisorField") {
                    d = static_cast<double>((*dv)[i]);
                }
                vals[i] = vals[i] / static_cast<scalar>(stabilised(d));
            }
        };
        divide(c, &divC);
        divide(b, &divB);
        out->setInternal(c);
        out->boundary().assign(b);
    };
    dims_ = io::DimensionSet{};  // the norms keep the field's dimensions
    if (norm_ == "divisorField") {
        const io::DimensionSet a = dimensionsOf(field_), d = dimensionsOf(divisorField_);
        for (std::size_t k = 0; k < 7; ++k) dims_.exponents[k] = a.exponents[k] - d.exponents[k];
    }
    if (xs) {
        if (!s_) s_ = std::make_unique<fv::volScalarField>(ctx, result_, scalar(0), "calculated");
        run(s_, *xs);
        publish(*s_, &dims_);
    } else {
        if (!v_) v_ = std::make_unique<fv::volVectorField>(ctx, result_, Vec3{}, "calculated");
        run(v_, *xv);
        publish(*v_, &dims_);
    }
}

void Norm::write() {
    if (!s_ && !v_) return;
    if (log_) host_.log() << "    functionObjects::norm " << name_ << " writing field: " << result_ << "\n";
    if (s_) writeField(solvers::toFieldData(*s_, dims_, "calculated"));
    if (v_) writeField(solvers::toFieldData(*v_, dims_, "calculated"));
}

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

CheckMesh13::CheckMesh13(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    const std::string stopAt = dict.getOrDefault<std::string>("stopAt", "endTime");
    if (stopAt != "endTime")
        io::refuse("functionObjects", dict.path() + ": checkMesh with stopAt " + stopAt +
                                          " (VelaCFD does not run the mesh checks in a function object)");
    for (const char* k : {"noTopology", "allGeometry", "allTopology", "writeSurfaces", "surfaceFormat", "writeSets",
                          "setFormat", "nonOrthThreshold", "skewThreshold"})
        if (const io::Entry* e = dict.findEntry(k)) e->markUsed();
    io::notices().approximated(dict.sourceName(), "functions/" + name_,
                               "checkMesh function object: the mesh checks are not run (they only write to the log)");
}

StopAtTimeStep13::StopAtTimeStep13(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    // In user units (crank-angle degrees under an engine userTime).
    minDeltaT_ = host.userTimeToTime(dict.get<double>("minDeltaT")) - host.userTimeToTime(0);
    const std::string action = dict.getOrDefault<std::string>("action", "writeNow");
    if (action == "writeNow")
        action_ = Host::StopAt::writeNow;
    else if (action == "noWriteNow")
        action_ = Host::StopAt::noWriteNow;
    else if (action == "nextWrite")
        action_ = Host::StopAt::nextWrite;
    else
        throw std::runtime_error(dict.path() + ": action " + action + " (nextWrite, writeNow or noWriteNow)");
}

void StopAtTimeStep13::execute() {
    if (stopped_ || !(host_.deltaT() < minDeltaT_)) return;
    stopped_ = true;
    host_.requestStop(action_);
    host_.log() << "stopAtTimeStep(timeIndex=" << host_.timeIndex() << "): "
                << (action_ == Host::StopAt::writeNow     ? "stopping now after writing"
                    : action_ == Host::StopAt::noWriteNow ? "stopping now without writing"
                                                          : "stopping after next write")
                << "\n";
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
    if (io::foundationDialect()) {
        // OpenFOAM 13 (setTimeStepFunctionObject): acts only when the
        // solver does not adjust the step; deltaT's arguments and values are
        // in user time (crank-angle degrees under an engine userTime).
        std::shared_ptr<fv::Function1<scalar>> f = fv::Function1<scalar>::New("deltaT", dict);
        if (host.caseRef().control().adjustTimeStep) return;
        const double s = host.caseRef().userTimeScale();
        host.setStepStartDeltaTFunction([f, s](double t) { return static_cast<double>(f->value(t * s)) / s; });
        return;
    }
    if (!host.caseRef().control().adjustTimeStep) {
        throw std::runtime_error(dict.path() + ": set adjustTimeStep true to allow time step control (setTimeStep)");
    }
    std::shared_ptr<fv::Function1<scalar>> f = fv::Function1<scalar>::New("deltaT", dict);
    host.setDeltaTFunction([f](double t) { return static_cast<double>(f->value(t)); });
}

// setTimeStepFaRegionsFunctionObject::regionDeltaT: Co the largest film
// Courant number at the current step; when above 0,
// deltaT * min(min(f, 1 + 0.1 f), 1.2), f = regionFaMaxCo/(Co + SMALL).
SetTimeStepFaRegion::SetTimeStepFaRegion(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    if (!host.caseRef().control().adjustTimeStep)
        throw std::runtime_error(dict.path() +
                                 ": set adjustTimeStep true to allow time step control (setTimeStepFaRegion)");
    const double maxCo = host.caseRef().control().dict.get<double>("regionFaMaxCo");
    host.setDeltaTAdjuster([maxCo](double deltaT) {
        bool adjust = false;
        double co = 0;
        for (const fa::KinematicThinFilm* f : fa::KinematicThinFilm::instances()) {
            const double c = f->courantNumber(deltaT);
            if (co < c) {
                co = c;
                adjust = true;
            }
        }
        if (!adjust) return deltaT;
        const double fact = maxCo / (co + 1e-15);
        return std::min(std::min(fact, 1.0 + 0.1 * fact), 1.2) * deltaT;
    });
}

// ============================================================== fluidMaxDeltaT

FluidMaxDeltaT::FluidMaxDeltaT(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    if (!host.compressible())
        throw std::runtime_error(dict.path() + ": fluidMaxDeltaT needs a fluid solver (fluid, XiFluid, ...)");
    maxCo_ = fv::Function1<scalar>::New("maxCo", dict);
    maxDeltaT_ = fv::Function1<scalar>::New("maxDeltaT", dict);
    scale_ = host.caseRef().userTimeScale();
}

double FluidMaxDeltaT::maxDeltaT(double t, double co, double dt) const {
    double r = static_cast<double>(maxDeltaT_->value(t * scale_)) / scale_;
    if (co > io::openfoamSmall()) r = std::min(r, static_cast<double>(maxCo_->value(t * scale_)) / co * dt);
    return r;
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
    const io::Dictionary& csd = dict.subDict("coordinateSystem");
    if (csd.getOrDefault<std::string>("type", "cartesian") == "cylindrical") {
        // A rotation per cell centre and boundary face centre.
        cylindrical_ = true;
        cs_.read(csd);
    } else {
        Vec3 origin;
        fv::options_detail::readCoordinateSystem(csd, origin, e1_, e2_, e3_);
    }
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
            if (cylindrical_) {
                transformCylindrical(x, *r.v);
                continue;
            }
            toLocalAxes(x.internal().size(), x.internal().data(), e1_, e2_, e3_, r.v->internal().data());
            toLocalAxes(x.boundary().size(), x.boundary().data(), e1_, e2_, e3_, r.v->boundary().data());
        }
    }
}

// invTransform(R, U) with R from the cell centres (internal values) and the
// patch face centres (boundary values), as v1912's vrotTensor.
void FieldCoordinateSystemTransform::transformCylindrical(const fv::volVectorField& x, fv::volVectorField& out) {
    const fv::FvContext& ctx = host_.context();
    if (cellCentres_.empty()) {
        const MeshGeometry g = computeGeometry(host_.polyMesh());
        cellCentres_ = g.cellCentres;
        // Boundary slots in the field's layout, from the polyMesh patches.
        const auto& patches = ctx.patches();
        const auto& polyPatches = host_.polyMesh().patches;
        const label nInt = ctx.nInternalFaces();
        boundaryCentres_.assign(static_cast<std::size_t>(x.boundary().size()), Vec3{});
        for (std::size_t i = 0; i < patches.size() && i < polyPatches.size(); ++i) {
            for (label f = 0; f < patches[i].size && f < polyPatches[i].size; ++f) {
                const label slot = patches[i].start - nInt + f;
                if (slot >= 0 && slot < static_cast<label>(boundaryCentres_.size()))
                    boundaryCentres_[slot] = g.faceCentres[polyPatches[i].start + f];
            }
        }
    }
    std::vector<Vec3> vi = x.internalToHost(), vb = x.boundaryToHost();
    for (std::size_t c = 0; c < vi.size(); ++c) vi[c] = cs_.toLocal(cellCentres_[c], vi[c]);
    for (std::size_t b = 0; b < vb.size(); ++b) vb[b] = cs_.toLocal(boundaryCentres_[b], vb[b]);
    out.setInternal(vi);
    out.boundary().assign(vb);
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
    // <constant> and <system> (OpenFOAM v2412 tutorials use them here).
    for (const char* var : {"<constant>", "<system>"}) {
        const std::size_t i = p.find(var);
        if (i != std::string::npos)
            p.replace(i, std::strlen(var), caseDir + "/" + std::string(var + 1, std::strlen(var) - 2));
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
              const scalar* k, const scalar* eps, const scalar* omega, scalar betaStar, scalar* PA, scalar* LP) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar a = compressible ? sqrt(props.gamma(p[i], T[i]) / psi[i]) : aRef;
            const scalar r = rho ? rho[i] : rhoInf;
            const scalar e = eps ? eps[i] : betaStar * k[i] * omega[i];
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
    PA_ = std::make_unique<fv::volScalarField>(ctx, scopedName("P_A"), scalar(0), "calculated");
    LP_ = std::make_unique<fv::volScalarField>(ctx, scopedName("L_P"), scalar(0), "calculated");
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
    // The model's epsilon().
    const auto* kOmega = dynamic_cast<const models::KOmegaSST*>(&host_.turbulence());
    const scalar betaStar = kOmega ? kOmega->epsilonCoeff() : scalar(0.09);
    const auto run = [&](bool boundary) {
        auto d = [&](const fv::volScalarField* f) -> const scalar* {
            return f ? (boundary ? f->boundary().data() : f->internal().data()) : nullptr;
        };
        const label n = boundary ? PA_->boundary().size() : PA_->internal().size();
        proudman(n, static_cast<scalar>(alphaEps_), d(rho), static_cast<scalar>(rhoInf_), th != nullptr, props,
                 th ? d(&th->p()) : nullptr, th ? d(&th->T()) : nullptr, th ? d(&th->psi()) : nullptr,
                 static_cast<scalar>(aRef_), d(&k), d(eps), d(omega), betaStar,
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
    // The default result name: the object's name in v1912, "regions" in
    // v2412 (scopedName, without the name prefix unless useNamePrefix).
    std::string def = name_;
    if (io::esiSince(2112))  // (scopedName, since v2112)
        def = dict.getOrDefault<bool>("useNamePrefix", false) ? name_ + ":regions" : std::string("regions");
    result_ = dict.getOrDefault<std::string>("result", def);
    if (host.compressible()) io::refuse("functionObjects", "DESModelRegions in compressible solvers");
    field_ = std::make_unique<fv::volScalarField>(host.context(), result_, scalar(0), "calculated");
    // Without a DES model OpenFOAM keeps the field at 0, writes the file
    // header and only logs at each execute.
    noDes_ = !host.turbulence().lesRegion(field_->internal().data());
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
    if (noDes_) writeHeader();
}

void DESModelRegions::writeHeader() {
    DatFile& f = file("DESModelRegions");
    if (headerWritten_) return;
    f.header("DES model region coverage (% volume)");
    f.columns({"LES", "RAS"});
    headerWritten_ = true;
}

void DESModelRegions::execute() {
    if (noDes_) {
        if (log_)
            host_.log() << "DESModelRegions " << name_
                        << " execute:\n    No DES turbulence model found in database\n\n";
        return;
    }
    // As OpenFOAM v1912: the LES cells' share of the volume, in per cent.
    host_.turbulence().lesRegion(field_->internal().data());
    if (!host_.turbulence().lesRegionBoundary(field_->boundary().data()))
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
    writeHeader();
    DatFile& f = file("DESModelRegions");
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

namespace vela::functionObjects {

// ============================================================== fluxSummary

FluxSummary::FluxSummary(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    const std::string mode = dict.get<std::string>("mode");
    scaleFactor_ = dict.getOrDefault<double>("scaleFactor", 1.0);
    const double tolerance = dict.getOrDefault<double>("tolerance", 0.8);
    std::vector<std::pair<std::string, const Vec3*>> zones;
    std::vector<Vec3> dirs;
    if (mode == "faceZone") {
        for (const std::string& z : dict.get<std::vector<std::string>>("faceZones")) zones.push_back({z, nullptr});
    } else if (mode == "faceZoneAndDirection") {
        // ((zone (x y z)) ...)
        io::TokenStream ts(dict.lookupStream("faceZoneAndDirection"), dict.path() + "/faceZoneAndDirection");
        std::vector<std::string> names;
        ts.expectPunct('(');
        while (!ts.peek().isPunct(')')) {
            ts.expectPunct('(');
            std::string z;
            Vec3 d{};
            io::readValue(ts, z);
            io::readValue(ts, d);
            ts.expectPunct(')');
            names.push_back(z);
            dirs.push_back(d);
        }
        ts.expectPunct(')');
        for (std::size_t k = 0; k < names.size(); ++k) zones.push_back({names[k], &dirs[k]});
    } else if (mode == "cellZoneAndDirection") {
        // ((cellZone (x y z)) ...): the faces bounding each cell zone whose
        // unit normal is within `tolerance` of the direction (or of its
        // opposite, flipped), split into connected faceZones
        // <zone>:faceZone<i> (OpenFOAM fluxSummary::initialiseCellZoneAndDirection).
        io::TokenStream ts(dict.lookupStream("cellZoneAndDirection"), dict.path() + "/cellZoneAndDirection");
        ts.expectPunct('(');
        std::vector<std::pair<std::string, Vec3>> cz;
        while (!ts.peek().isPunct(')')) {
            ts.expectPunct('(');
            std::string z;
            Vec3 d{};
            io::readValue(ts, z);
            io::readValue(ts, d);
            ts.expectPunct(')');
            cz.push_back({z, d});
        }
        ts.expectPunct(')');
        if (parallel::nRanks() > 1)
            io::refuse("functionObjects", dict.path() + ": fluxSummary cellZoneAndDirection in decomposed runs");
        const PolyMesh& pm = host.polyMesh();
        for (const Patch& pp : pm.patches)
            if (pp.type.rfind("cyclic", 0) == 0 || pp.type == "processor" || pp.type == "processorCyclic")
                io::refuse("functionObjects", dict.path() + ": fluxSummary cellZoneAndDirection with coupled patches");
        const MeshGeometry pg = computeGeometry(pm);
        for (const auto& [czName, dir] : cz) {
            const Vec3 refDir = dir / (mag(dir) + scalar(1e-150));
            const io::Zone* cell = nullptr;
            for (const auto& z : host.caseRef().meshExtras().cellZones)
                if (z.name == czName) cell = &z;
            if (!cell) throw std::runtime_error(dict.path() + ": unable to find cellZone " + czName);
            std::vector<char> in(static_cast<std::size_t>(pm.nCells), 0);
            for (label c : cell->labels) in[static_cast<std::size_t>(c)] = 1;
            std::vector<label> faces;
            std::vector<bool> flips;
            const auto pick = [&](label f) {
                const Vec3 a = pg.faceAreas[static_cast<std::size_t>(f)];
                const Vec3 n = a / mag(a);
                if (dot(n, refDir) > tolerance) {
                    faces.push_back(f);
                    flips.push_back(false);
                } else if (dot(n, -refDir) > tolerance) {
                    faces.push_back(f);
                    flips.push_back(true);
                }
            };
            for (label f = 0; f < pm.nInternalFaces(); ++f) {
                const bool o = in[static_cast<std::size_t>(pm.owner[static_cast<std::size_t>(f)])] != 0;
                const bool nb = in[static_cast<std::size_t>(pm.neighbour[static_cast<std::size_t>(f)])] != 0;
                if (o != nb) pick(f);
            }
            for (label f = pm.nInternalFaces(); f < pm.nFaces(); ++f)
                if (in[static_cast<std::size_t>(pm.owner[static_cast<std::size_t>(f)])]) pick(f);
            // Connected regions over shared edges, numbered from the first
            // face of each (the edge-face wave seeded at the lowest unvisited
            // face).
            std::vector<label> parent(faces.size());
            for (std::size_t k = 0; k < faces.size(); ++k) parent[k] = static_cast<label>(k);
            const auto root = [&](label k) {
                while (parent[static_cast<std::size_t>(k)] != k)
                    k = parent[static_cast<std::size_t>(k)] =
                        parent[static_cast<std::size_t>(parent[static_cast<std::size_t>(k)])];
                return k;
            };
            std::map<std::pair<label, label>, label> edgeFace;
            for (std::size_t k = 0; k < faces.size(); ++k) {
                const label f = faces[k], b = pm.faceOffsets[static_cast<std::size_t>(f)],
                            e = pm.faceOffsets[static_cast<std::size_t>(f) + 1];
                for (label i = b; i < e; ++i) {
                    const label p0 = pm.faceVertices[static_cast<std::size_t>(i)];
                    const label p1 = pm.faceVertices[static_cast<std::size_t>(i + 1 < e ? i + 1 : b)];
                    const auto key = std::minmax(p0, p1);
                    const auto [it, fresh] =
                        edgeFace.emplace(std::make_pair(key.first, key.second), static_cast<label>(k));
                    if (!fresh) {
                        const label r1 = root(it->second), r2 = root(static_cast<label>(k));
                        if (r1 != r2) parent[static_cast<std::size_t>(std::max(r1, r2))] = std::min(r1, r2);
                    }
                }
            }
            std::map<label, std::size_t> region;  // root -> region index
            std::vector<io::Zone> parts;
            for (std::size_t k = 0; k < faces.size(); ++k) {
                const label r = root(static_cast<label>(k));
                auto it = region.find(r);
                if (it == region.end()) {
                    it = region.emplace(r, parts.size()).first;
                    io::Zone z;
                    z.name = czName + ":faceZone" + std::to_string(parts.size());
                    z.type = "faceZone";
                    parts.push_back(std::move(z));
                }
                parts[it->second].labels.push_back(faces[k]);
                parts[it->second].flipMap.push_back(flips[k]);
            }
            for (io::Zone& z : parts) {
                cellZoneParts_.push_back(std::move(z));
                cellZoneDirs_.push_back(refDir);
            }
        }
    } else if (mode == "functionObjectSurface" || mode == "surface") {
        // Surfaces kept by a surfaces function object (store true): the
        // flux is the sampled phi (a vector field) dotted with the face
        // area vectors, unflipped (OpenFOAM v1912 surface mode). The
        // surfaces are looked up at the first write.
        surfaceMode_ = true;
        surfaceNames_ = dict.get<std::vector<std::string>>("surfaces");
        phiName_ = dict.getOrDefault<std::string>("phi", "phi");
        dict.findEntry("tolerance");
        return;
    } else {
        io::refuse("functionObjects", dict.path() + ": fluxSummary mode " + mode +
                                          " is not supported (faceZone, faceZoneAndDirection, cellZoneAndDirection, "
                                          "functionObjectSurface)");
    }
    const std::string file = dict.sourceName(), scope = "functions/" + name_;
    const MeshGeometry& geo = host.context().mesh().hostGeometry();
    if (log_) {
        host.log() << "fluxSummary " << name_ << " (" << mode << ") with selection:\n    " << zones.size() << "(";
        for (std::size_t k = 0; k < zones.size(); ++k) host.log() << (k ? " " : "") << zones[k].first;
        host.log() << ")\n";
    }
    for (std::size_t k = 0; k < cellZoneParts_.size(); ++k) {
        const ZoneFaces zf = zoneFvFaces(host, cellZoneParts_[k], file, scope, "fluxSummary");
        Zone z;
        z.name = cellZoneParts_[k].name;
        z.faces = zf.faces;
        z.signs = zf.signs;
        z.direction = cellZoneDirs_[k];
        z.hasDirection = true;
        double area = 0;
        for (label f : z.faces) area += static_cast<double>(mag(geo.faceAreas[static_cast<std::size_t>(f)]));
        z.area = parallel::sum(static_cast<scalar>(area));
        zones_.push_back(std::move(z));
    }
    for (const auto& [zn, dir] : zones) {
        const io::Zone* zone = nullptr;
        for (const auto& z : host.caseRef().meshExtras().faceZones)
            if (z.name == zn) zone = &z;
        if (!zone) throw std::runtime_error(dict.path() + ": cannot find faceZone " + zn);
        const ZoneFaces zf = zoneFvFaces(host, *zone, file, scope, "fluxSummary");
        Zone z;
        z.name = zn;
        z.faces = zf.faces;
        z.signs = zf.signs;
        if (dir) {
            // Each face counts along the direction when its unit normal is
            // within `tolerance` (a cosine) of it, against it otherwise.
            const scalar m = mag(*dir);
            if (!(m > 0)) throw std::runtime_error(dict.path() + ": zero direction for faceZone " + zn);
            z.direction = *dir / m;
            z.hasDirection = true;
            for (std::size_t k = 0; k < z.faces.size(); ++k) {
                const Vec3 Sf = geo.faceAreas[static_cast<std::size_t>(z.faces[k])];
                const double c = static_cast<double>(dot(Sf, z.direction)) / static_cast<double>(mag(Sf));
                z.signs[k] = c > tolerance ? 1.0 : -1.0;
            }
        }
        double area = 0;
        for (label f : z.faces) area += static_cast<double>(mag(geo.faceAreas[static_cast<std::size_t>(f)]));
        z.area = parallel::sum(static_cast<scalar>(area));
        zones_.push_back(std::move(z));
    }
}

void FluxSummary::execute() {}

void FluxSummary::writeSurfaces() {
    std::ostream& log = host_.log();
    if (!surfacesReady_) {
        for (const std::string& n : surfaceNames_) {
            const auto it = host_.functionObjectSurfaces.find(n);
            if (it == host_.functionObjectSurfaces.end())
                throw std::runtime_error("function object " + name_ + ": unable to find surface " + n +
                                         " (a surfaces function object before this one with store true keeps it)");
            Zone z;
            z.name = n;
            z.faces = it->second.cells;
            z.Sf = it->second.Sf;
            double area = 0;
            for (const Vec3& a : z.Sf) area += static_cast<double>(mag(a));
            z.area = parallel::sum(static_cast<scalar>(area));
            zones_.push_back(std::move(z));
        }
        surfacesReady_ = true;
        if (log_) {
            log << "fluxSummary " << name_ << " output:\n";
            for (const Zone& z : zones_) log << "    Surface: " << z.name << ", area: " << host_.num(z.area) << "\n";
            log << "\n\n";
        }
    }
    const fv::volVectorField* phi = vectorField(phiName_);
    if (!phi) throw std::runtime_error("function object " + name_ + ": field " + phiName_ + " not found");
    const std::vector<Vec3> cells = phi->internalToHost();
    const char* kind = host_.compressible() ? " mass" : " volumetric";
    if (log_)
        for (std::size_t k = 0; k < zones_.size(); ++k) log << "fluxSummary " << name_ << kind << " write:\n";
    for (Zone& z : zones_) {
        scalar sums[2] = {0, 0};  // positive, negative
        for (std::size_t k = 0; k < z.faces.size(); ++k) {
            const scalar q = dot(cells[static_cast<std::size_t>(z.faces[k])], z.Sf[k]);
            if (q > 0)
                sums[0] += q;
            else
                sums[1] += q;
        }
        if (parallel::nRanks() > 1) parallel::sum(sums, 2);
        const double s = scaleFactor_;
        const double pos = s * sums[0], neg = s * sums[1], net = pos + neg, abs = pos - neg;
        if (log_) {
            log << "    surface " << z.name << ":\n        positive : " << host_.num(pos)
                << "\n        negative : " << host_.num(neg) << "\n        net      : " << host_.num(net)
                << "\n        absolute : " << host_.num(abs) << "\n\n";
        }
        DatFile& f = file(z.name);
        if (!z.headerWritten) {
            f.header("Flux summary");
            f.headerValue("Surface", z.name);
            f.headerValue("Total area", f.fmt(static_cast<double>(z.area)));
            f.headerValue("Scale factor", f.fmt(s));
            f.columnsUnpadded({"positive", "negative", "net", "absolute"});
            z.headerWritten = true;
        }
        f.os() << f.fmt(host_.time());
        f << pos << neg << net << abs;
        f.endRow();
    }
    if (log_) log << "\n";
}

void FluxSummary::write() {
    if (surfaceMode_) {
        writeSurfaces();
        return;
    }
    const std::vector<scalar> phi = host_.phi().values().toHost();
    std::ostream& log = host_.log();
    if (log_) {
        log << "fluxSummary " << name_ << " output:\n";
        for (const Zone& z : zones_) log << "    Zone: " << z.name << ", area: " << host_.num(z.area) << "\n";
        log << "\n\nfluxSummary " << name_ << (host_.compressible() ? " mass" : " volumetric") << " write:\n";
    }
    for (Zone& z : zones_) {
        scalar sums[3] = {0, 0, 0};  // positive, negative, absolute
        for (std::size_t k = 0; k < z.faces.size(); ++k) {
            const double q = z.signs[k] * static_cast<double>(phi[static_cast<std::size_t>(z.faces[k])]);
            if (q > 0)
                sums[0] += static_cast<scalar>(q);
            else
                sums[1] += static_cast<scalar>(q);
            sums[2] += static_cast<scalar>(std::fabs(q));
        }
        if (parallel::nRanks() > 1) parallel::sum(sums, 3);
        const double s = scaleFactor_;
        const double pos = s * sums[0], neg = s * sums[1], net = pos + neg, abs = s * sums[2];
        if (log_) {
            log << "    faceZone " << z.name << ":\n        positive : " << host_.num(pos)
                << "\n        negative : " << host_.num(neg) << "\n        net      : " << host_.num(net)
                << "\n        absolute : " << host_.num(abs) << "\n\n";
        }
        DatFile& f = file(z.name);
        if (!z.headerWritten) {
            f.header("Flux summary");
            f.headerValue("Face zone", z.name);
            f.headerValue("Total area", f.fmt(static_cast<double>(z.area)));
            if (z.hasDirection) f.headerValue("Reference direction", f.fmt(z.direction));
            f.headerValue("Scale factor", f.fmt(s));
            f.columnsUnpadded({"positive", "negative", "net", "absolute"});
            z.headerWritten = true;
        }
        // The time as a number, unpadded (v1912).
        f.os() << f.fmt(host_.time());
        f << pos << neg << net << abs;
        f.endRow();
    }
    if (log_) log << "\n";
}

}  // namespace vela::functionObjects

namespace vela::functionObjects {

// ============================================================== surfaceDistance

namespace {

struct Surface {
    enum class Kind { box, sphere } kind;
    Vec3 a, b;  // box: min, max; sphere: centre, (radius, 0, 0)
};

double surfaceDistance(const Surface& s, const Vec3& p) {
    if (s.kind == Surface::Kind::sphere) {
        const double dx = p.x - s.a.x, dy = p.y - s.a.y, dz = p.z - s.a.z;
        return std::abs(std::sqrt(dx * dx + dy * dy + dz * dz) - s.b.x);
    }
    const double lo[3] = {s.a.x, s.a.y, s.a.z}, hi[3] = {s.b.x, s.b.y, s.b.z}, x[3] = {p.x, p.y, p.z};
    bool inside = true;
    double out = 0, in = std::numeric_limits<double>::max();
    for (int k = 0; k < 3; ++k) {
        const double d = x[k] < lo[k] ? lo[k] - x[k] : (x[k] > hi[k] ? x[k] - hi[k] : 0.0);
        if (d > 0) inside = false;
        out += d * d;
        in = std::min(in, std::min(x[k] - lo[k], hi[k] - x[k]));
    }
    return inside ? in : std::sqrt(out);
}

}  // namespace

SurfaceDistance::SurfaceDistance(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    calculateCells_ = dict.getOrDefault<bool>("calculateCells", true);
    std::vector<Surface> surfaces;
    const io::Dictionary& geometry = dict.subDict("geometry");
    for (const io::Entry* e : geometry.entries()) {
        if (!e->isDict()) continue;
        const io::Dictionary& g = e->dict();
        const std::string type = g.get<std::string>("type");
        if (type == "searchableBox" || type == "box") {
            surfaces.push_back({Surface::Kind::box, g.get<Vec3>("min"), g.get<Vec3>("max")});
        } else if (type == "searchableSphere" || type == "sphere") {
            surfaces.push_back(
                {Surface::Kind::sphere, g.get<Vec3>("centre"), Vec3{g.get<scalar>("radius"), scalar(0), scalar(0)}});
        } else {
            io::refuse("functionObjects", g.path() + ": surfaceDistance geometry type " + type +
                                              " is not supported (searchableBox, searchableSphere)");
        }
    }
    auto nearest = [&](const Vec3& p) {
        double d = std::numeric_limits<double>::max();
        for (const Surface& s : surfaces) d = std::min(d, surfaceDistance(s, p));
        return static_cast<scalar>(surfaces.empty() ? 0.0 : d);
    };
    const MeshGeometry& geo = host.context().mesh().hostGeometry();
    const label nInt = host.context().nInternalFaces();
    // One shared field, as OpenFOAM's registry lookup.
    if (const fv::volScalarField* f = scalarField("surfaceDistance")) {
        field_ = const_cast<fv::volScalarField*>(f);
    } else {
        owned_ = std::make_unique<fv::volScalarField>(host.context(), "surfaceDistance", scalar(0), "calculated");
        field_ = owned_.get();
    }
    dims_ = solvers::dimensions(0, 1, 0);
    if (calculateCells_) {
        cells_.resize(field_->internal().size());
        for (std::size_t c = 0; c < cells_.size(); ++c) cells_[c] = nearest(geo.cellCentres[c]);
    }
    faces_.resize(field_->boundary().size());
    for (std::size_t i = 0; i < faces_.size(); ++i) faces_[i] = nearest(geo.faceCentres[nInt + i]);
    publish(*field_, &dims_);
}

void SurfaceDistance::execute() {
    if (calculateCells_) field_->setInternal(cells_);
    field_->boundary().assign(faces_);
}

void SurfaceDistance::write() {
    if (log_) host_.log() << "    functionObjects::surfaceDistance " << name_ << " writing distance-to-surface field\n";
    writeField(solvers::toFieldData(*field_, dims_, "calculated"));
}

}  // namespace vela::functionObjects

namespace vela::functionObjects {

// ============================================================== blendingFactor

BlendingFactor::BlendingFactor(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    field_ = dict.get<std::string>("field");
    const std::string phi = dict.getOrDefault<std::string>("phi", "phi");
    phiName_ = phi;
    tolerance_ = static_cast<scalar>(dict.getOrDefault<double>("tolerance", 1e-3));
    // v2412 requires 0 < tolerance < 1; v1912 accepts the closed range.
    const bool tolOk = io::esiSince(2006) ? (tolerance_ > 0 && tolerance_ < 1) : (tolerance_ >= 0 && tolerance_ <= 1);  // (since v2006)
    if (!tolOk) throw std::runtime_error(dict.path() + ": tolerance must be in the range 0 to 1");
    const std::string term = "div(" + phi + "," + field_ + ")";
    const io::Dictionary& div = host.schemes().dict().subDict("divSchemes");
    const io::Entry* e = div.findEntry(term);
    if (!e) e = div.findEntry("default");
    if (!e || (e->stream().size() == 1 && e->stream()[0].isWord("none")))
        throw std::runtime_error(div.path() + ": entry '" + term + "' not found (blendingFactor " + name_ + ")");
    for (const io::Token& t : e->stream()) {
        if (!t.isWord()) continue;
        if (t.text == "DEShybrid" && scheme_.empty()) {
            // The DEShybrid factor sigma, reduced to each cell's minimum
            // over its faces (from v2206; v1912 gives 1 - that minimum, as
            // for every blended scheme).
            const fv::DivScheme ds = host.schemes().div(div.findEntry(term) ? term : "default");
            if (ds.interp.kind != fv::Interp::DEShybrid || !ds.interp.des)
                throw std::runtime_error(div.path() + ": could not read the DEShybrid scheme of " + term);
            des_ = ds.interp.des;
            scheme_ = t.text;
            continue;
        }
        if (t.text != "Gauss" && t.text != "bounded" && scheme_.empty()) scheme_ = t.text;
    }
    if (scheme_ == "CoBlended") {
        // OpenFOAM: 1 - the smallest face blending factor of each cell.
        div_ = fv::parseDivScheme(host.schemes().entry("divSchemes", term));
        if (host.context().mesh().nGhosts() > 0)
            io::refuse("functionObjects", dict.path() + ": blendingFactor of CoBlended on a mesh with coupled patches");
    } else if (!des_ && (scheme_.find("lended") != std::string::npos || scheme_ == "DEShybrid")) {
        io::refuse("functionObjects", dict.path() + ": blendingFactor of the blended scheme " + scheme_);
    }
    if (!scalarField(field_) && !vectorField(field_))
        throw std::runtime_error(dict.path() + ": blendingFactor field " + field_ + " not found");
    const std::string result = dict.getOrDefault<std::string>("result", "blendingFactor(" + field_ + ")");
    result_ = std::make_unique<fv::volScalarField>(host.context(), result, scalar(0), "zeroGradient");
    dims_ = solvers::dimensions(0, 0, 0);
    publish(*result_, &dims_);
}

void BlendingFactor::execute() {
    if (des_) {
        const fv::FvContext& ctx = host_.context();
        const fv::SurfaceField<scalar> ff = fv::fvc::desHybridBlendingFactor(ctx, *des_);
        const FvMeshView m = ctx.mesh().view();
        const scalar* fv = ff.values().data();
        scalar* out = result_->internal().data();
        const scalar great = sizeof(scalar) == 4 ? scalar(1e6) : scalar(1e15);
        // v1912 (and ESI before v2206) writes 1 - the minimum for every
        // blended scheme, DEShybrid too. fvc::cellReduce takes the internal
        // faces only before v2412, all faces from v2412.
        const bool oneMinus = !io::esiSince(2206);
        const label nUsed = io::esiSince(2412) ? m.nFaces : ctx.mesh().nPolyInternalFaces();
        parallel_for(
            ctx.nCells(), VELA_LAMBDA(label c) {
                scalar r = great;
                for (label k = m.cellFaceOffsets[c]; k < m.cellFaceOffsets[c + 1]; ++k) {
                    if (m.cellFaces[k] >= nUsed) continue;
                    const scalar x = fv[m.cellFaces[k]];
                    r = x < r ? x : r;
                }
                out[c] = oneMinus ? 1 - r : r;
            });
    } else {
        if (div_.interp.kind != fv::Interp::CoBlended) return;
        const fv::surfaceScalarField* phi =
            phiName_ == host_.phi().name() ? &host_.phi() : host_.findSurfaceField(phiName_);
        if (!phi) throw std::runtime_error("blendingFactor " + name_ + ": flux " + phiName_ + " not found");
        const std::vector<scalar> bf = fv::fvc::coBlendedFactor(*phi, *div_.interp.local).toHost();
        const PolyMesh& mesh = host_.polyMesh();
        const auto sz = [](label i) { return static_cast<std::size_t>(i); };
        std::vector<scalar> lo(sz(mesh.nCells), std::numeric_limits<scalar>::max());
        const auto take = [&](label c, scalar v) { lo[sz(c)] = std::min(lo[sz(c)], v); };
        for (label f = 0; f < mesh.nInternalFaces(); ++f) {
            take(mesh.owner[sz(f)], bf[sz(f)]);
            take(mesh.neighbour[sz(f)], bf[sz(f)]);
        }
        for (const Patch& p : mesh.patches) {
            if (p.type == "empty") continue;  // OpenFOAM's empty patch fields have no faces
            for (label i = 0; i < p.size; ++i) take(mesh.owner[sz(p.start + i)], bf[sz(p.start + i)]);
        }
        for (scalar& v : lo) v = scalar(1) - v;
        result_->setInternal(lo);
    }
    result_->correctBoundaryConditions();
}

void BlendingFactor::write() {
    if (des_) {
        if (log_)
            host_.log() << "    functionObjects::blendingFactor " << name_ << " writing field: " << result_->name()
                        << "\n";
        writeField(solvers::toFieldData(*result_, dims_, "zeroGradient"));
        // Owned cells only (the internal array also holds ghost cells).
        const std::vector<scalar> v = result_->internal().toHost();
        scalar n[3] = {0, 0, 0};
        for (label k = 0; k < host_.context().nCells(); ++k) {
            const scalar x = v[static_cast<std::size_t>(k)];
            if (x < tolerance_)
                n[0] += 1;
            else if (x > 1 - tolerance_)
                n[1] += 1;
            else
                n[2] += 1;
        }
        if (parallel::nRanks() > 1) parallel::sum(n, 3);
        long long c[3];
        for (int i = 0; i < 3; ++i) c[i] = std::llround(static_cast<double>(n[i]));
        if (log_)
            host_.log() << "    scheme 1 cells :  " << c[0] << "\n    scheme 2 cells :  " << c[1]
                        << "\n    blended cells  :  " << c[2] << "\n\n";
        DatFile& f = file("blendingFactor");
        if (!headerWritten_) {
            f.header("Blending factor");
            f.columns({"Scheme1", "Scheme2", "Blended"});
            headerWritten_ = true;
        }
        f.time(host_.timeName());
        f.os() << "\t" << c[0] << "\t" << c[1] << "\t" << c[2];
        f.endRow();
        return;
    }
    const bool blended = div_.interp.kind == fv::Interp::CoBlended;
    if (log_) {
        if (!blended)
            host_.log() << "--> VelaCFD Warning: " << scheme_ << " is not a blended scheme. Not calculating "
                        << result_->name() << "\n";
        host_.log() << "    functionObjects::blendingFactor " << name_ << " writing field: " << result_->name() << "\n";
    }
    writeField(solvers::toFieldData(*result_, dims_, "zeroGradient"));
    scalar counts[3] = {0, 0, 0};
    if (blended) {
        // Owned cells only (the internal array also holds ghost cells).
        const std::vector<scalar> v = result_->internal().toHost();
        for (label c = 0; c < host_.context().nCells(); ++c) {
            const scalar i = v[static_cast<std::size_t>(c)];
            if (i < tolerance_)
                counts[0] += 1;
            else if (i > 1 - tolerance_)
                counts[1] += 1;
            else
                counts[2] += 1;
        }
    } else {
        counts[0] = static_cast<scalar>(host_.context().nCells());
    }
    if (parallel::nRanks() > 1) parallel::sum(counts, 3);
    const long long n1 = std::llround(static_cast<double>(counts[0]));
    const long long n2 = std::llround(static_cast<double>(counts[1]));
    const long long n3 = std::llround(static_cast<double>(counts[2]));
    if (log_) {
        host_.log() << "    scheme 1 cells :  " << n1 << "\n    scheme 2 cells :  " << n2
                    << "\n    blended cells  :  " << n3 << "\n\n";
    }
    DatFile& f = file("blendingFactor");
    if (!headerWritten_) {
        f.header("Blending factor");
        f.columns({"Scheme1", "Scheme2", "Blended"});
        headerWritten_ = true;
    }
    f.time(host_.timeName());
    f.os() << "\t" << n1 << "\t" << n2 << "\t" << n3;
    f.endRow();
}

}  // namespace vela::functionObjects

namespace vela::functionObjects {

// ============================================================== nearWallFields

NearWallFields::NearWallFields(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    // fields ((U UNear) (p pNear))
    io::TokenStream ts(dict.lookupStream("fields"), dict.path() + "/fields");
    ts.expectPunct('(');
    while (!ts.peek().isPunct(')')) {
        Pair p;
        ts.expectPunct('(');
        io::readValue(ts, p.source);
        io::readValue(ts, p.result);
        ts.expectPunct(')');
        pairs_.push_back(std::move(p));
    }
    ts.expectPunct(')');
    patchIds_ = selectPatches(dict.get<std::vector<std::string>>("patches"));
    const double distance = dict.get<double>("distance");

    const PolyMesh& mesh = host.polyMesh();
    cellPoint_ = std::make_unique<CellPointInterpolation>(mesh);
    const MeshGeometry& geo = cellPoint_->geometry();
    const auto& cfo = cellPoint_->cellFaceOffsets();
    const auto& cfs = cellPoint_->cellFaces();
    const label nInt = mesh.nInternalFaces();
    const auto sz = [](label i) { return static_cast<std::size_t>(i); };
    // Tracks from the face centre along the inward normal for `distance`,
    // stopping early at a boundary. In decomposed runs a track that leaves
    // through a processor patch goes on from the same face on the
    // neighbour processor (the patch pair lists its faces in the same
    // order), and the processor where it ends samples it for the processor
    // of the face, as OpenFOAM v1912's decomposed run.
    struct Track {
        double x[3], d[3], left;
        long long origin, index;  // the sampled face's processor and entry
        long long cell, face;     // current cell, or (sent) the face index in the processor patch
        long long proc, from;     // destination and sending processors when sent
    };
    const std::vector<parallel::ProcessorPatch> procs =
        parallel::nRanks() > 1 ? parallel::processorPatches(mesh, host.caseRef().meshExtras())
                               : std::vector<parallel::ProcessorPatch>{};
    std::vector<label> procOfFace(sz(mesh.nFaces()), -1);  // processor patch entry of each face
    for (std::size_t q = 0; q < procs.size(); ++q)
        for (label i = 0; i < procs[q].size; ++i) procOfFace[sz(procs[q].start + i)] = static_cast<label>(q);
    // Advances t; returns true when it ends here, false when it is to be
    // sent on (t.proc, t.face set).
    auto advance = [&](Track& t) {
        Vec3 x{scalar(t.x[0]), scalar(t.x[1]), scalar(t.x[2])};
        const Vec3 d{scalar(t.d[0]), scalar(t.d[1]), scalar(t.d[2])};
        label c = static_cast<label>(t.cell);
        bool ends = true;
        for (int guard = 0; guard < 100000 && t.left > 0; ++guard) {
            double best = std::numeric_limits<double>::max();
            label exit = -1;
            for (label i = cfo[sz(c)]; i < cfo[sz(c) + 1]; ++i) {
                const label f = cfs[sz(i)];
                Vec3 fn = geo.faceAreas[sz(f)];
                if (mesh.owner[sz(f)] != c) fn = -fn;
                const double dn = static_cast<double>(dot(d, fn));
                if (dn <= 0) continue;
                const Vec3 p0 = mesh.points[sz(mesh.face(f)[0])];
                const double tt = static_cast<double>(dot(p0 - x, fn)) / dn;
                if (tt < best) {
                    best = tt;
                    exit = f;
                }
            }
            if (exit < 0 || best >= t.left) {
                x = x + static_cast<scalar>(t.left) * d;
                t.left = 0;
                break;
            }
            x = x + static_cast<scalar>(best) * d;
            t.left -= best;
            if (exit >= nInt) {  // reached the boundary, or a processor patch
                const label q = procOfFace[sz(exit)];
                if (q >= 0) {
                    if (mesh.patches[sz(procs[sz(q)].patchi)].type != "processor") {
                        throw std::runtime_error(dict.path() +
                                                 ": nearWallFields track across the processorCyclic patch " +
                                                 mesh.patches[sz(procs[sz(q)].patchi)].name);
                    }
                    t.proc = procs[sz(q)].neighbProcNo;
                    t.from = parallel::myRank();
                    t.face = exit - procs[sz(q)].start;
                    ends = false;
                }
                break;
            }
            c = mesh.owner[sz(exit)] == c ? mesh.neighbour[sz(exit)] : mesh.owner[sz(exit)];
        }
        t.x[0] = double(x.x), t.x[1] = double(x.y), t.x[2] = double(x.z);
        t.cell = c;
        return ends;
    };
    const auto& pl = host.context().patches();
    const label nIntFv = host.context().nInternalFaces();
    const long long me = parallel::myRank();
    std::vector<Track> active;
    for (label pi : patchIds_) {
        for (label k = 0; k < pl[sz(pi)].size; ++k) {
            const label face = pl[sz(pi)].start + k;
            const label pf = mesh.patches[sz(pi)].start + k;  // the face in PolyMesh numbering
            const Vec3 x = geo.faceCentres[sz(pf)];
            const Vec3 n = geo.faceAreas[sz(pf)];
            const Vec3 d = -n / mag(n);
            Track t{{double(x.x), double(x.y), double(x.z)},
                    {double(d.x), double(d.y), double(d.z)},
                    distance,
                    me,
                    static_cast<long long>(bFaces_.size()),
                    mesh.owner[sz(pf)],
                    -1,
                    -1,
                    -1};
            bFaces_.push_back(face - nIntFv);
            active.push_back(t);
        }
    }
    for (;;) {
        std::vector<Track> sent;
        for (Track& t : active) {
            if (advance(t)) {
                endOrigin_.push_back(t.origin);
                endIndex_.push_back(t.index);
                weights_.push_back(
                    cellPoint_->weights(Vec3{scalar(t.x[0]), scalar(t.x[1]), scalar(t.x[2])}, label(t.cell)));
            } else {
                sent.push_back(t);
            }
        }
        if (parallel::nRanks() == 1 || !parallel::any(!sent.empty())) break;
        const std::vector<Track> all = parallel::allGathervOf(sent);
        active.clear();
        for (Track t : all) {
            if (t.proc != me) continue;
            // The same face on this side: the processor patch towards the sender.
            const auto q = std::find_if(procs.begin(), procs.end(), [&](const parallel::ProcessorPatch& pp) {
                return pp.neighbProcNo == t.from && mesh.patches[sz(pp.patchi)].type == "processor";
            });
            if (q == procs.end()) throw std::runtime_error(dict.path() + ": nearWallFields: no processor patch");
            t.cell = mesh.owner[sz(q->start + static_cast<label>(t.face))];
            active.push_back(t);
        }
    }
    std::vector<char> selected(pl.size(), 0);
    for (label pi : patchIds_) selected[sz(pi)] = 1;
    for (Pair& p : pairs_) {
        p.original = readStartField(p.source);
        for (std::size_t i = 0; i < p.original.patches.size(); ++i) {
            if (!selected[i]) continue;
            io::PatchFieldData& pd = p.original.patches[i];
            pd.type = "calculated";
            pd.dict = io::Dictionary();
        }
        if (scalarField(p.source)) {
            p.s = std::make_unique<fv::volScalarField>(host.context(), p.result, scalar(0), "calculated");
            publish(*p.s, &p.original.dimensions);
        } else if (vectorField(p.source)) {
            p.v = std::make_unique<fv::volVectorField>(host.context(), p.result, Vec3{}, "calculated");
            publish(*p.v, &p.original.dimensions);
        } else {
            throw std::runtime_error(dict.path() + ": nearWallFields field " + p.source + " not found");
        }
    }
    if (log_) {
        host.log() << "nearWallFields " << name_ << ":\n    Sampling "
                   << parallel::sum(static_cast<long long>(bFaces_.size())) << " faces at distance "
                   << host.num(distance) << "\n\n";
    }
}

namespace {

template <class T>
void sampleNearWall(const fv::VolField<T>& src, fv::VolField<T>& out, const CellPointInterpolation& cp,
                    const std::vector<label>& bFaces, const std::vector<long long>& origin,
                    const std::vector<long long>& index, const std::vector<CellPointInterpolation::Weights>& w) {
    const std::vector<T> c = src.internalToHost();
    std::vector<T> b = src.boundaryToHost();
    const std::vector<T> pts = cp.pointValues(c, b);  // collective
    // The samples of the tracks ending here, back to the faces' processors.
    struct Sample {
        long long origin, index;
        T value;
    };
    std::vector<Sample> mine;
    for (std::size_t k = 0; k < w.size(); ++k)
        mine.push_back({origin[k], index[k], CellPointInterpolation::interpolate(w[k], c, pts)});
    const std::vector<Sample> all = parallel::nRanks() > 1 ? parallel::allGathervOf(mine) : mine;
    const long long me = parallel::myRank();
    for (const Sample& x : all)
        if (x.origin == me) b[static_cast<std::size_t>(bFaces[static_cast<std::size_t>(x.index)])] = x.value;
    out.setInternal(c);
    out.boundary().assign(b);
}

}  // namespace

void NearWallFields::execute() {
    for (Pair& p : pairs_) {
        if (p.s) sampleNearWall(*scalarField(p.source), *p.s, *cellPoint_, bFaces_, endOrigin_, endIndex_, weights_);
        if (p.v) sampleNearWall(*vectorField(p.source), *p.v, *cellPoint_, bFaces_, endOrigin_, endIndex_, weights_);
    }
}

void NearWallFields::write() {
    for (const Pair& p : pairs_) {
        if (log_)
            host_.log() << "    functionObjects::nearWallFields " << name_ << " writing field " << p.result << "\n";
        if (p.s) writeField(solvers::toFieldData(*p.s, p.original));
        if (p.v) writeField(solvers::toFieldData(*p.v, p.original));
    }
}

}  // namespace vela::functionObjects

namespace vela::functionObjects {

// ============================================================== streamFunction

StreamFunction::StreamFunction(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    // OpenFOAM's fieldExpression `field` (default phi) is the flux.
    phi_ = dict.getOrDefault<std::string>("field", dict.getOrDefault<std::string>("phi", "phi"));
    result_ = dict.getOrDefault<std::string>("result", "streamFunction");
    if (parallel::nRanks() > 1) {
        io::refuse("functionObjects", dict.path() +
                                          ": streamFunction in parallel runs (OpenFOAM v1912's decomposed result is "
                                          "not a stream function: the processors' values are offset from each other)");
    }
    const PolyMesh& mesh = host.polyMesh();
    bool empty = false;
    for (const Patch& p : mesh.patches) {
        if (p.type == "empty" && p.size > 0 && !empty) {
            Vec3 c, a;
            faceCentreAndArea(mesh, p.start, c, a);
            a = a / mag(a);
            // The positive coordinate axis (OpenFOAM's geometric direction).
            normal_ = Vec3{std::abs(a.x), std::abs(a.y), std::abs(a.z)};
            empty = true;
        }
        if (p.type != "empty" && p.type != "wall" && p.type != "patch" && p.type != "symmetryPlane" &&
            p.type != "symmetry") {
            io::refuse("functionObjects", dict.path() + ": streamFunction with " + p.type + " patches");
        }
    }
    if (!empty)
        io::refuse("functionObjects", dict.path() + ": streamFunction of a 3-D mesh (needs an empty direction)");
    slabDir_ = normal_.x >= normal_.y && normal_.x >= normal_.z ? 0 : normal_.y >= normal_.z ? 1 : 2;
    if (static_cast<double>(slabDir_ == 0 ? normal_.x : slabDir_ == 1 ? normal_.y : normal_.z) < 1 - 1e-6)
        io::refuse("functionObjects", dict.path() +
                                          ": streamFunction with an empty direction that is not a "
                                          "coordinate axis");
}

namespace {
double cmptOfD(const Vec3& v, int d) { return static_cast<double>(d == 0 ? v.x : d == 1 ? v.y : v.z); }
}  // namespace

// OpenFOAM v1912's walk: all points of the first boundary face without
// flux (|phi|^2 < 1e-15, patches in order, empty ones skipped) start at 0;
// then sweeps over the boundary faces and the internal faces give each
// unvisited point of a face with a visited point the value of the face's
// first visited point plus or minus the face flux, by the in-plane direction
// of the edge between them (internal faces: only edges with a y part). A
// sweep that visits nothing starts from another no-flux face. The result is
// divided by the mesh thickness in the empty direction.
void StreamFunction::execute() {
    const PolyMesh& mesh = host_.polyMesh();
    const MeshGeometry& geo = host_.context().mesh().hostGeometry();
    const std::vector<scalar> phiValues = host_.phi().values().toHost();
    const auto sz = [](label i) { return static_cast<std::size_t>(i); };
    const std::size_t nPoints = mesh.points.size();
    std::ostream& log = host_.log();
    // (OpenFOAM 13 misspells it.)
    if (log_)
        log << "    functionObjects::streamFunction " << name_ << " calculating "
            << (io::foundationDialect() ? "steam" : "stream") << "-function\n";
    const label nInt = mesh.nInternalFaces();
    const label nFaces = mesh.nFaces();
    std::vector<label> patchOf(sz(nFaces - nInt), -1);
    for (std::size_t pi = 0; pi < mesh.patches.size(); ++pi) {
        const Patch& p = mesh.patches[pi];
        for (label k = 0; k < p.size; ++k) patchOf[sz(p.start + k - nInt)] = static_cast<label>(pi);
    }
    auto skipped = [&](label pi) {
        const std::string& t = mesh.patches[sz(pi)].type;
        return t == "empty" || t == "symmetryPlane" || t == "symmetry" || t == "wedge";
    };
    double lo = 1e300, hi = -1e300;
    for (const Vec3& x : mesh.points) {
        lo = std::min(lo, cmptOfD(x, slabDir_));
        hi = std::max(hi, cmptOfD(x, slabDir_));
    }
    const double thickness = nPoints ? hi - lo : 0;
    const auto phi = [&](label f) { return static_cast<double>(phiValues[sz(f)]); };
    const auto sign = [](double x) { return x >= 0 ? 1.0 : -1.0; };
    // In-plane unit direction from a to b (zero for edges along the empty
    // direction).
    const auto edgeHat = [&](label a, label b) {
        double e[3];
        for (int d = 0; d < 3; ++d) e[d] = cmptOfD(mesh.points[sz(b)], d) - cmptOfD(mesh.points[sz(a)], d);
        e[slabDir_] = 0;
        const double m = std::sqrt(e[0] * e[0] + e[1] * e[1] + e[2] * e[2]);
        for (double& x : e) x = m < 1e-150 ? 0 : x / m;
        return std::array<double, 3>{e[0], e[1], e[2]};
    };
    const auto unitArea = [&](label f) {
        const Vec3& a = geo.faceAreas[sz(f)];
        const double m = std::sqrt(static_cast<double>(dot(a, a)));
        return std::array<double, 2>{cmptOfD(a, 0) / m, cmptOfD(a, 1) / m};
    };
    constexpr double vSmall = 1e-300;
    psi_.assign(nPoints, 0.0);
    std::vector<char> seen(nPoints, 0);
    long long nVisited = 0, nVisitedOld = 0;
    bool finished = true;
    do {
        bool found = false;
        for (std::size_t pi = 0; pi < mesh.patches.size() && !found; ++pi) {
            const Patch& p = mesh.patches[pi];
            if (p.type == "empty") continue;
            for (label k = 0; k < p.size; ++k) {
                const label f = p.start + k;
                if (phi(f) * phi(f) >= 1e-15) continue;
                const label* fp = mesh.face(f);
                const label n = mesh.faceSize(f);
                found = true;
                for (label i = 0; i < n; ++i) found = found && !seen[sz(fp[i])];
                if (!found) continue;
                if (log_) log << "        Zero face: patch: " << pi << " face: " << k << "\n";
                for (label i = 0; i < n; ++i) {
                    psi_[sz(fp[i])] = 0;
                    seen[sz(fp[i])] = 1;
                    ++nVisited;
                }
                break;
            }
        }
        if (!found) {
            if (log_) log << "        Zero flux boundary face not found. Using cell as a reference.\n";
            std::vector<label> pts;
            for (label f = 0; f < nFaces && mesh.nCells > 0; ++f) {
                if (mesh.owner[sz(f)] != 0 && !(f < nInt && mesh.neighbour[sz(f)] == 0)) continue;
                for (label i = 0; i < mesh.faceSize(f); ++i) pts.push_back(mesh.face(f)[i]);
            }
            std::sort(pts.begin(), pts.end());
            pts.erase(std::unique(pts.begin(), pts.end()), pts.end());
            for (label q : pts)
                if (seen[sz(q)])
                    io::refuse("functionObjects", dict_.path() +
                                                      ": streamFunction finds no initialisation face "
                                                      "or cell (OpenFOAM stops with a fatal error)");
            for (label q : pts) {
                psi_[sz(q)] = 0;
                seen[sz(q)] = 1;
                ++nVisited;
            }
        }
        do {
            finished = true;
            for (label f = nInt; f < nFaces; ++f) {
                const label* fp = mesh.face(f);
                const label n = mesh.faceSize(f);
                label from = -1;
                for (label i = 0; i < n && from < 0; ++i)
                    if (seen[sz(fp[i])]) from = fp[i];
                if (from < 0) {
                    finished = false;
                    continue;
                }
                const label pi = patchOf[sz(f - nInt)];
                if (skipped(pi)) continue;
                const double base = psi_[sz(from)];
                const auto nHat = unitArea(f);
                for (label i = 0; i < n; ++i) {
                    const label q = fp[i];
                    if (seen[sz(q)]) continue;
                    const auto e = edgeHat(from, q);
                    double s = 0;
                    if (e[1] > vSmall) {
                        s = sign(nHat[0]);
                    } else if (e[1] < -vSmall) {
                        s = -sign(nHat[0]);
                    } else if (e[0] > vSmall) {
                        s = sign(nHat[1]);
                    } else if (e[0] < -vSmall) {
                        s = -sign(nHat[1]);
                    } else {
                        continue;
                    }
                    seen[sz(q)] = 1;
                    ++nVisited;
                    psi_[sz(q)] = base + phi(f) * s;
                }
            }
            for (label f = 0; f < nInt; ++f) {
                const label* fp = mesh.face(f);
                const label n = mesh.faceSize(f);
                label from = -1;
                for (label i = 0; i < n && from < 0; ++i)
                    if (seen[sz(fp[i])]) from = fp[i];
                if (from < 0) {
                    finished = false;
                    continue;
                }
                const double base = psi_[sz(from)];
                const auto nHat = unitArea(f);
                for (label i = 0; i < n; ++i) {
                    const label q = fp[i];
                    if (seen[sz(q)]) continue;
                    const auto e = edgeHat(from, q);
                    double s = 0;
                    if (e[1] > vSmall) {
                        s = sign(nHat[0]);
                    } else if (e[1] < -vSmall) {
                        s = -sign(nHat[0]);
                    } else {
                        continue;
                    }
                    seen[sz(q)] = 1;
                    ++nVisited;
                    psi_[sz(q)] = base + phi(f) * s;
                }
            }
            if (nVisited == nVisitedOld) {
                // No newline, as OpenFOAM writes it.
                if (log_)
                    log << "        Exhausted a seed, looking for new seed (this is correct for multiply "
                           "connected domains).";
                break;
            }
            nVisitedOld = nVisited;
        } while (!finished);
    } while (!finished);
    for (double& x : psi_) x /= thickness;
    computed_ = true;
}

void StreamFunction::write() {
    if (!computed_) execute();
    const PolyMesh& mesh = host_.polyMesh();
    io::FieldData out;
    out.name = result_;
    out.className = "pointScalarField";
    out.nComponents = 1;
    out.dimensions = dimensionsOf(phi_);
    out.internalUniform = false;
    out.internal = psi_;
    for (const Patch& p : mesh.patches) {
        io::PatchFieldData pd;
        pd.name = p.name;
        pd.type = p.type == "empty" || p.type == "symmetryPlane" || p.type == "symmetry" ? p.type : "calculated";
        out.patches.push_back(std::move(pd));
    }
    if (log_) host_.log() << "    functionObjects::streamFunction " << name_ << " writing field: " << result_ << "\n";
    writeField(out);
}

}  // namespace vela::functionObjects

namespace vela::functionObjects {

// ============================================================== setFlow

SetFlow::SetFlow(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    const std::string mode = dict.get<std::string>("mode");
    if (mode == "function") {
        mode_ = Mode::function;
    } else if (mode == "rotation") {
        mode_ = Mode::rotation;
    } else if (mode == "vortex2D") {
        mode_ = Mode::vortex2D;
    } else if (mode == "vortex3D") {
        mode_ = Mode::vortex3D;
    } else {
        throw std::runtime_error(dict.path() + ": unknown setFlow mode " + mode +
                                 " (function, rotation, vortex2D or vortex3D)");
    }
    if (host.compressible()) io::refuse("functionObjects", dict.path() + ": setFlow in compressible solvers");
    hasReverse_ = dict.found("reverseTime");
    if (hasReverse_) reverseTime_ = dict.get<double>("reverseTime");
    scale_ = fv::Function1<scalar>::New("scale", dict);
    if (mode_ == Mode::function) {
        velocity_ = fv::Function1<Vec3>::New("velocity", dict);
    } else {
        if (mode_ == Mode::rotation) omega_ = fv::Function1<scalar>::New("omega", dict);
        origin_ = dict.get<Vec3>("origin");
        const Vec3 refDir = dict.get<Vec3>("refDir");
        const Vec3 axis = dict.get<Vec3>("axis");
        // OpenFOAM's normalise(): v/(|v| + VSMALL) rounds like v/|v|.
        const Vec3 r = refDir / mag(refDir);
        const Vec3 a = axis / mag(axis);
        const Vec3 c = cross(r, a);
        R_ = Tensor{r.x, r.y, r.z, a.x, a.y, a.z, c.x, c.y, c.z};
        const auto& pl = host.context().patches();
        const auto& U = host.U();
        for (std::size_t i = 0; i < pl.size(); ++i) {
            const std::string& t = U.patchField(static_cast<label>(i)).type();
            // (processor patches take the neighbour cells' values, and their
            // faces get phi from the raw face centres as other boundary faces)
            if (t != "zeroGradient" && t != "empty" && pl[i].type != "processor")
                io::refuse("functionObjects", dict.path() + ": setFlow mode " + mode + " with a " + t + " U patch (" +
                                                  pl[i].name + "); zeroGradient, empty and processor are implemented");
        }
    }
    if (log_) host.log() << name_ << ":\n    operating mode: " << mode << "\n\n";
}

void SetFlow::executeFunction(double t) {
    const bool reverse = hasReverse_ && t > reverseTime_;
    const scalar sign = reverse ? scalar(-1) : scalar(1);
    const Vec3 v = velocity_->value(t);
    const Vec3 Uc = (sign * scale_->value(t)) * v;
    auto& U = const_cast<fv::volVectorField&>(host_.U());
    U.setInternal(std::vector<Vec3>(static_cast<std::size_t>(U.internal().size()), Uc));
    const auto& pl = host_.context().patches();
    for (std::size_t i = 0; i < pl.size(); ++i) {
        fv::PatchField<Vec3>& pf = U.patchField(static_cast<label>(i));
        if (pf.type() != "fixedValue") continue;
        if (auto* m = dynamic_cast<fv::MixedPatchField<Vec3>*>(&pf))
            m->refValue().assign(std::vector<Vec3>(static_cast<std::size_t>(pl[i].size), sign * v));
    }
    U.correctBoundaryConditions();
    // phi = U.Sf on every face (walls included), 0 on empty patches.
    const MeshGeometry& geo = host_.context().mesh().hostGeometry();
    auto& phi = const_cast<fv::surfaceScalarField&>(host_.phi());
    std::vector<scalar> f = phi.values().toHost();
    for (std::size_t k = 0; k < f.size(); ++k) f[k] = dot(Uc, geo.faceAreas[k]);
    for (const auto& p : pl) {
        if (p.type != "empty") continue;
        for (label k = 0; k < p.size; ++k) f[static_cast<std::size_t>(p.start + k)] = 0;
    }
    phi.values().assign(f);
}

void SetFlow::execute() {
    const double t = host_.time();
    const bool reverse = hasReverse_ && t > reverseTime_;
    if (mode_ == Mode::function) {
        executeFunction(t);
    } else {
        const scalar pi = scalar(3.14159265358979323846);
        const fv::FvContext& ctx = host_.context();
        const MeshGeometry& geo = ctx.mesh().hostGeometry();
        const label nc = ctx.nCells();
        auto& U = const_cast<fv::volVectorField&>(host_.U());
        auto& phi = const_cast<fv::surfaceScalarField&>(host_.phi());
        std::vector<Vec3> Uc(static_cast<std::size_t>(nc));
        for (label c = 0; c < nc; ++c) {
            const Vec3 d = geo.cellCentres[static_cast<std::size_t>(c)] - origin_;
            const scalar x = d.x, y = d.y, z = d.z;
            Vec3 u{};
            if (mode_ == Mode::rotation) {
                const scalar omega = omega_->value(t);
                u = {-omega * z, scalar(0), omega * x};
            } else if (mode_ == Mode::vortex2D) {
                const scalar sx = std::sin(pi * x), sz = std::sin(pi * z);
                u = {-std::sin(2 * pi * z) * (sx * sx), scalar(0), std::sin(2 * pi * x) * (sz * sz)};
            } else {
                const scalar sx = std::sin(pi * x), sy = std::sin(pi * y), sz = std::sin(pi * z);
                u = {2 * (sx * sx) * std::sin(2 * pi * y) * std::sin(2 * pi * z),
                     -std::sin(2 * pi * x) * (sy * sy) * std::sin(2 * pi * z),
                     -std::sin(2 * pi * x) * std::sin(2 * pi * y) * (sz * sz)};
            }
            Uc[static_cast<std::size_t>(c)] = dot(u, R_);
        }
        // The raw patch values set here are re-evaluated by the
        // (zeroGradient) patches, so only the cells matter.
        U.setInternal(Uc);
        U.correctBoundaryConditions();
        if (ctx.nGhosts() > 0) U.updateGhosts();  // (setInternal zeroes them)
        std::vector<scalar> f(static_cast<std::size_t>(ctx.nFaces()), scalar(0));
        // OpenFOAM's internal faces: processor faces are boundary faces there.
        const label nif = host_.polyMesh().nInternalFaces();
        if (mode_ == Mode::rotation) {
            f = fv::fvc::flux(U).values().toHost();
        } else if (mode_ == Mode::vortex2D && io::esiSince(2106)) {
            // v2412: the field at the face centres, relative to origin on
            // the internal faces only (as vortex3D); R is not applied.
            for (std::size_t k = 0; k < f.size(); ++k) {
                const Vec3 cf = geo.faceCentres[k];
                const Vec3 d = static_cast<label>(k) < nif ? cf - origin_ : cf;
                const scalar sx = std::sin(pi * d.x), sz = std::sin(pi * d.z);
                const Vec3 u{-std::sin(2 * pi * d.z) * (sx * sx), scalar(0), std::sin(2 * pi * d.x) * (sz * sz)};
                f[k] = dot(u, geo.faceAreas[k]);
            }
        } else if (mode_ == Mode::vortex2D) {
            // Stream function at the points; R is not applied (as v1912).
            const PolyMesh& pm = host_.polyMesh();
            std::vector<scalar> psi(pm.points.size());
            for (std::size_t p = 0; p < psi.size(); ++p) {
                const scalar sx = std::sin(pi * (pm.points[p].x - origin_.x));
                const scalar sz = std::sin(pi * (pm.points[p].z - origin_.z));
                psi[p] = (scalar(1) / pi) * (sx * sx) * (sz * sz);
            }
            const std::vector<label>& polyFace = ctx.mesh().polyFaces();
            for (std::size_t k = 0; k < f.size(); ++k) {
                const label pf = polyFace[k];
                const label b = pm.faceOffsets[static_cast<std::size_t>(pf)];
                const label n = pm.faceOffsets[static_cast<std::size_t>(pf) + 1] - b;
                scalar s = 0;
                for (label i = 0; i < n; ++i) {
                    const auto p1 = static_cast<std::size_t>(pm.faceVertices[static_cast<std::size_t>(b + i)]);
                    const auto p2 =
                        static_cast<std::size_t>(pm.faceVertices[static_cast<std::size_t>(b + (i + 1) % n)]);
                    s += scalar(0.5) * (psi[p1] + psi[p2]) *
                         ((pm.points[p2].y - origin_.y) - (pm.points[p1].y - origin_.y));
                }
                f[k] = s;
            }
        } else {
            // The field at the face centres, relative to origin on the
            // internal faces only (v1912); R is not applied.
            for (std::size_t k = 0; k < f.size(); ++k) {
                const Vec3 cf = geo.faceCentres[k];
                const Vec3 d = static_cast<label>(k) < nif ? cf - origin_ : cf;
                const scalar sx = std::sin(pi * d.x), sy = std::sin(pi * d.y), sz = std::sin(pi * d.z);
                const Vec3 u{2 * (sx * sx) * std::sin(2 * pi * d.y) * std::sin(2 * pi * d.z),
                             -std::sin(2 * pi * d.x) * (sy * sy) * std::sin(2 * pi * d.z),
                             -std::sin(2 * pi * d.x) * std::sin(2 * pi * d.y) * (sz * sz)};
                f[k] = dot(u, geo.faceAreas[k]);
            }
        }
        for (const auto& p : ctx.patches()) {
            if (p.type != "empty") continue;
            for (label k = 0; k < p.size; ++k) f[static_cast<std::size_t>(p.start + k)] = 0;
        }
        const scalar s = scale_->value(t);
        for (auto& v : Uc) v = (reverse ? -v : v) * s;
        for (auto& v : f) v = (reverse ? -v : v) * s;
        U.setInternal(Uc);
        U.correctBoundaryConditions();
        if (ctx.nGhosts() > 0) U.updateGhosts();
        phi.values().assign(f);
    }
    if (log_) {
        host_.log() << name_ << ":\n    setting U and phi\n";
        if (reverse) host_.log() << "    flow direction: reverse\n";
        host_.log() << "\n";
    }
}

void SetFlow::write() {
    writeField(solvers::toFieldData(host_.U(), readStartField(host_.U().name())));
    writeField(solvers::toFieldData(host_.phi(), dimensionsOf("phi")));
}

}  // namespace vela::functionObjects

namespace vela::functionObjects {

// ------------------------------------------------------------------ binField
namespace {
// OpenFOAM's Info default: 6 significant digits (%g).
std::string g6(double v) {
    char buf[32];
    std::snprintf(buf, sizeof(buf), "%g", v);
    return buf;
}
}  // namespace

BinField::BinField(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    const std::string model = dict.get<std::string>("binModel");
    if (model != "singleDirectionUniformBin")
        throw std::runtime_error("functions/" + name_ + ": binField binModel " + model +
                                 " is not supported yet (supported: singleDirectionUniformBin)");
    if (parallel::nRanks() > 1)
        throw std::runtime_error("functions/" + name_ + ": binField does not run in parallel yet");
    patches_ = selectPatches(dict.get<std::vector<std::string>>("patches"));
    std::sort(patches_.begin(), patches_.end());
    patches_.erase(std::unique(patches_.begin(), patches_.end()), patches_.end());
    fields_ = dict.get<std::vector<std::string>>("fields");
    std::sort(fields_.begin(), fields_.end());
    fields_.erase(std::unique(fields_.begin(), fields_.end()), fields_.end());
    if (dict.found("cellZones")) {
        for (const std::string& zn : dict.get<std::vector<std::string>>("cellZones")) {
            bool found = false;
            for (const io::Zone& z : host_.caseRef().meshExtras().cellZones)
                if (z.name == zn || (isPattern(zn) && std::regex_match(z.name, std::regex(zn)))) {
                    zoneCells_.push_back(z.labels);
                    found = true;
                }
            if (!found)
                io::notices().ignored(dict.sourceName(), "functions/" + name_ + "/cellZones",
                                      "binField: no cellZone " + zn + " (OpenFOAM warns and leaves it out)");
        }
    }
    decompose_ = dict.getOrDefault<bool>("decomposePatchValues", false);
    // CofR / coordinateSystem set the bin model's coordinate system, which
    // singleDirectionUniformBin does not use.
    // v2412 binModel::setCoordinateSystem: a coordinateSystem, else CofR,
    // else a cartesian system from the dictionary itself (origin required).
    if (!dict.found("coordinateSystem") && !dict.found("CofR") && !dict.found("origin"))
        throw std::runtime_error(
            "functions/" + name_ +
            ": binField needs CofR or a coordinateSystem (OpenFOAM v2412: entry 'origin' not found)");
    (void)dict.found("e1");
    (void)dict.found("e3");
    const io::Dictionary& bd = dict.subDict("binData");
    nBin_ = static_cast<int>(bd.get<label>("nBin"));
    if (nBin_ < 1) throw std::runtime_error("functions/" + name_ + "/binData/nBin: must be at least 1");
    if (bd.found("min")) min_ = bd.get<double>("min");
    if (bd.found("max")) max_ = bd.get<double>("max");
    cumulative_ = bd.getOrDefault<bool>("cumulative", false);
    dir_ = bd.get<Vec3>("direction");
    const double m = std::sqrt(dot(dir_, dir_));
    if (m < 1e-15) throw std::runtime_error("functions/" + name_ + "/binData/direction: must not be zero");
    dir_ = dir_ / m;
    if (log_) {
        auto& log = host_.log();
        log << "binField " << name_ << ":\n    Activating a set of single-direction bins\n    Employing " << nBin_
            << " bins\n";
        if (bd.found("min")) log << "    - min        : " << g6(min_) << "\n";
        if (bd.found("max")) log << "    - max        : " << g6(max_) << "\n";
        log << "    - cumulative    : " << (cumulative_ ? 1 : 0)
            << "\n    - decomposePatchValues    : " << (decompose_ ? 1 : 0) << "\n    - direction     : (" << g6(dir_.x)
            << " " << g6(dir_.y) << " " << g6(dir_.z) << ")\n\n";
    }
    initialise();
}

// v2412 singleDirectionUniformBin::initialise: limits not given come from
// the patch face centres and zone cell centres along the direction, the
// upper one raised by 1e-4 of the span.
void BinField::initialise() {
    if (min_ != 1e300 && max_ != 1e300) {
        width_ = (max_ - min_) / nBin_;
    } else {
        const auto& geo = host_.context().mesh().hostGeometry();
        const auto& pl = host_.context().patches();
        double lo = 1e300, hi = -1e300;
        for (label p : patches_)
            for (label k = 0; k < pl[p].size; ++k) {
                const double d = dot(geo.faceCentres[static_cast<std::size_t>(pl[p].start + k)], dir_);
                lo = std::min(lo, d);
                hi = std::max(hi, d);
            }
        for (const auto& cells : zoneCells_)
            for (label c : cells) {
                const double d = dot(geo.cellCentres[static_cast<std::size_t>(c)], dir_);
                lo = std::min(lo, d);
                hi = std::max(hi, d);
            }
        if (lo > hi) throw std::runtime_error("functions/" + name_ + ": binField has no patches/cellZones");
        hi += 1e-4 * (hi - lo);
        if (min_ == 1e300) min_ = lo;
        if (max_ == 1e300) max_ = hi;
        width_ = (max_ - min_) / nBin_;
    }
    if (width_ <= 0)
        throw std::runtime_error("functions/" + name_ + ": binField max bound must be greater than min bound");
}

void BinField::execute() {
    if (log_) host_.log() << "binField " << name_ << ":\n    Calculating bins\n\n";
    const auto& geo = host_.context().mesh().hostGeometry();
    const auto& pl = host_.context().patches();
    const label nInt = host_.context().nInternalFaces();
    auto whichBin = [&](double d) -> int {
        if (!(d >= min_ && d <= max_)) return -1;
        const int b = static_cast<int>(std::floor((d - min_) / width_));
        return std::min(std::max(b, 0), nBin_ - 1);
    };
    for (const std::string& fname : fields_) {
        const fv::volScalarField* sf = scalarField(fname);
        const fv::volVectorField* vf = sf ? nullptr : vectorField(fname);
        if (!sf && !vf) {
            io::notices().ignored(dict_.sourceName(), "functions/" + name_ + "/fields/" + fname,
                                  "binField: field " + fname + " not found (OpenFOAM warns and skips it)");
            continue;
        }
        const int nc = vf ? 3 : 1;
        const int nData = decompose_ ? 3 : 2;
        // data[k][bin][component]
        std::vector<std::vector<std::array<double, 3>>> data(
            static_cast<std::size_t>(nData),
            std::vector<std::array<double, 3>>(static_cast<std::size_t>(nBin_), std::array<double, 3>{0, 0, 0}));
        std::vector<scalar> sIn, sB;
        std::vector<Vec3> vIn, vB;
        if (vf) {
            vIn = vf->internalToHost();
            vB = vf->boundaryToHost();
        } else {
            sIn = sf->internalToHost();
            sB = sf->boundaryToHost();
        }
        auto add = [&](std::array<double, 3>& a, const Vec3& v) {
            a[0] += v.x;
            a[1] += v.y;
            a[2] += v.z;
        };
        for (const auto& cells : zoneCells_)
            for (label c : cells) {
                const auto ci = static_cast<std::size_t>(c);
                const int b = whichBin(dot(geo.cellCentres[ci], dir_));
                if (b < 0) continue;
                auto& a = data[0][static_cast<std::size_t>(b)];
                if (vf)
                    add(a, vIn[ci]);
                else
                    a[0] += sIn[ci];
            }
        for (label p : patches_)
            for (label k = 0; k < pl[p].size; ++k) {
                const auto f = static_cast<std::size_t>(pl[p].start + k);
                const int b = whichBin(dot(geo.faceCentres[f], dir_));
                if (b < 0) continue;
                const auto bf = f - static_cast<std::size_t>(nInt);
                const auto bi = static_cast<std::size_t>(b);
                if (!decompose_) {
                    if (vf)
                        add(data[1][bi], vB[bf]);
                    else
                        data[1][bi][0] += sB[bf];
                } else if (vf) {
                    const Vec3& Sf = geo.faceAreas[f];
                    const Vec3 n = Sf / std::sqrt(dot(Sf, Sf));
                    const Vec3 vn = n * dot(vB[bf], n);
                    add(data[1][bi], vn);
                    add(data[2][bi], vB[bf] - vn);
                }
                // decomposePatchValues on a non-vector field: v2412 adds
                // nothing for the patch faces.
            }
        if (cumulative_)
            for (auto& d : data)
                for (std::size_t b = 1; b < d.size(); ++b)
                    for (int c = 0; c < 3; ++c)
                        d[b][static_cast<std::size_t>(c)] += d[b - 1][static_cast<std::size_t>(c)];
        if (!toFile_) continue;
        DatFile& f = file(fname + "Bin");
        if (!headerWritten_) {
            f.headerValue("bins", std::to_string(nBin_));
            f.headerValue("start", f.fmt(min_));
            f.headerValue("end", f.fmt(max_));
            f.headerValue("delta", f.fmt(width_));
            f.headerValue("direction", f.fmt(dir_));
            const char* axis[3] = {"x co-ords  :", "y co-ords  :", "z co-ords  :"};
            for (int c = 0; c < 3; ++c) {
                std::string h = std::string("# ") + axis[c];
                h.resize(static_cast<std::size_t>(std::max<int>(f.width(), static_cast<int>(h.size()))), ' ');
                f.os() << h;
                for (int b = 0; b < nBin_; ++b) {
                    const Vec3 x = dir_ * (min_ + (b + 1) * width_);
                    f.os() << '\t' << f.fmt(c == 0 ? x.x : c == 1 ? x.y : x.z);
                }
                f.os() << "\n";
            }
            f.os() << "#\n";
            std::string h = "# Time";
            h.resize(static_cast<std::size_t>(std::max<int>(f.width(), 6)), ' ');
            f.os() << h;
            // writeTabbed: a tab, then the name left-justified to the column width.
            auto comps = [&](const std::string& stem) {
                std::string c = nc == 1 ? stem : stem + "_x " + stem + "_y " + stem + "_z";
                if (static_cast<int>(c.size()) < f.width()) c.resize(static_cast<std::size_t>(f.width()), ' ');
                return c;
            };
            for (int b = 0; b < nBin_; ++b) {
                const std::string ib = "_" + std::to_string(b);
                f.os() << '\t' << comps("total" + ib) << '\t' << comps("internal" + ib);
                if (decompose_)
                    f.os() << '\t' << comps("normal" + ib) << '\t' << comps("tangenial" + ib);
                else
                    f.os() << '\t' << comps("patch" + ib);
            }
            f.os() << "\n";
        }
        f.time(host_.timeName());
        for (int b = 0; b < nBin_; ++b) {
            const auto bi = static_cast<std::size_t>(b);
            for (int c = 0; c < nc; ++c) {
                double t = 0;
                for (int k = 0; k < nData; ++k) t += data[static_cast<std::size_t>(k)][bi][static_cast<std::size_t>(c)];
                f.os() << ' ' << f.fmt(t);
            }
            for (int k = 0; k < nData; ++k)
                for (int c = 0; c < nc; ++c)
                    f.os() << ' ' << f.fmt(data[static_cast<std::size_t>(k)][bi][static_cast<std::size_t>(c)]);
        }
        f.endRow();
    }
    headerWritten_ = true;
}

// ============================================================== valueAverage

ValueAverage::ValueAverage(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    source_ = dict.get<std::string>("functionObject");
    fields_ = dict.get<std::vector<std::string>>("fields");
    window_ = dict.getOrDefault<double>("window", -1.0);
    // v2412: a window needs windowType; approximate is v1912's average,
    // none ignores the window, exact averages the values of the last
    // `window` seconds.
    if (io::esiSince(2206) && dict.found("window") && window_ > 0) {  // (valueAverageBase, since v2206)
        const std::string wt = dict.get<std::string>("windowType");
        if (wt == "none")
            window_ = -1;
        else if (wt == "exact")
            exact_ = true;
        else if (wt != "approximate")
            throw std::runtime_error(dict.path() + "/windowType: unknown type " + wt + " (none, approximate, exact)");
    }
    // v1912 restarts every average (its totalTime starts again at deltaT,
    // so the stored mean drops out); v2412 continues the state stored at
    // the start time unless resetOnRestart.
    v2412_ = io::esiSince(2206);  // (valueAverageBase, since v2206)
    const bool reset = dict.getOrDefault<bool>("resetOnRestart", false);
    means_.resize(fields_.size());
    windows_.resize(fields_.size());
    totalTime_.assign(fields_.size(), 0.0);
    if (v2412_ && !reset) readRestart();
}

namespace {

// A value as OpenFOAM's primitiveEntry keeps a non-scalar (or a list): its
// text at the stream precision (writePrecision), read back.
double atPrecision(double v, int precision) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*g", precision, v);
    return std::strtod(buf, nullptr);
}

// The numbers of an entry's tokens, in order.
std::vector<double> entryNumbers(const io::Dictionary& d, const std::string& key) {
    std::vector<double> v;
    for (const io::Token& t : d.lookupStream(key))
        if (t.isNumber()) v.push_back(t.number());
    return v;
}

// "%.16g" (the properties dictionary is written at precision 16).
void append16(std::string& out, double v) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.16g", v);
    out += buf;
}

// A value as a dictionary entry writes it: a number, or "( a b c )".
void appendValue(std::string& out, const std::vector<double>& v) {
    if (v.size() == 1) {
        append16(out, v[0]);
        return;
    }
    out += "(";
    for (double x : v) {
        out += ' ';
        append16(out, x);
    }
    out += " )";
}

// "<indent><key><padding to 16>" as OpenFOAM writes a keyword.
std::string keyword(const std::string& indent, const std::string& key) {
    return indent + key + std::string(key.size() < 16 ? 16 - key.size() : 1, ' ');
}

const char* resultTypeName(std::size_t n) {
    switch (n) {
        case 1:
            return "scalar";
        case 3:
            return "vector";
        case 6:
            return "symmTensor";
        case 9:
            return "tensor";
        default:
            return "sphericalTensor";
    }
}

}  // namespace

void ValueAverage::readRestart() {
    const std::string path =
        host_.caseRef().dataDir() + "/" + host_.startTimeName() + "/uniform/functionObjects/functionObjectProperties";
    if (!std::filesystem::exists(path)) return;
    const io::Dictionary all = io::readDictionary(path);
    const io::Dictionary* own = all.findDict(name_);
    const io::Dictionary* res = all.findDict("cdf7e925f5746741c316f5fbcf39ad0dfca90775");
    res = res ? res->findDict(name_) : nullptr;
    for (std::size_t k = 0; k < fields_.size(); ++k) {
        const io::Dictionary* fd = own ? own->findDict(fields_[k]) : nullptr;
        if (fd && fd->found("totalTime")) totalTime_[k] = fd->get<double>("totalTime");
        if (res)
            for (const char* t : {"scalar", "vector", "symmTensor", "tensor", "sphericalTensor"})
                if (const io::Dictionary* td = res->findDict(t); td && td->found(fields_[k] + "Mean"))
                    means_[k] = entryNumbers(*td, fields_[k] + "Mean");
        if (exact_ && fd && fd->found("windowTimes") && fd->found("windowValues")) {
            const std::vector<double> t = entryNumbers(*fd, "windowTimes");
            const std::vector<double> v = entryNumbers(*fd, "windowValues");
            const std::size_t n = t.empty() ? 0 : static_cast<std::size_t>(t[0]);
            if (n == 0 || t.size() != n + 1 || v.size() < 1 || (v.size() - 1) % n != 0)
                throw std::runtime_error(path + ": " + name_ + "/" + fields_[k] + ": unreadable window");
            const std::size_t nc = (v.size() - 1) / n;
            for (std::size_t i = 0; i < n; ++i)
                windows_[k].emplace_back(
                    t[1 + i], std::vector<double>(v.begin() + static_cast<std::ptrdiff_t>(1 + i * nc),
                                                  v.begin() + static_cast<std::ptrdiff_t>(1 + (i + 1) * nc)));
        }
    }
}

std::string ValueAverage::stateEntry() const {
    if (!v2412_) return {};
    const int P = std::max(1, host_.caseRef().control().writePrecision);
    std::string s = name_ + "\n{\n";
    for (std::size_t k = 0; k < fields_.size(); ++k) {
        s += "    " + fields_[k] + "\n    {\n";
        if (exact_ && !windows_[k].empty()) {
            const auto& w = windows_[k];
            s += keyword("        ", "windowTimes") + std::to_string(w.size()) + " (";
            for (const auto& [age, vals] : w) {
                s += ' ';
                append16(s, atPrecision(age, P));
            }
            s += " );\n" + keyword("        ", "windowValues") + std::to_string(w.size()) + " (";
            for (const auto& [age, vals] : w) {
                std::vector<double> r(vals.size());
                for (std::size_t c = 0; c < vals.size(); ++c) r[c] = atPrecision(vals[c], P);
                s += ' ';
                appendValue(s, r);
            }
            s += " );\n";
        }
        s += keyword("        ", "totalTime");
        append16(s, totalTime_[k]);
        s += ";\n    }\n";
    }
    return s + "}\n";
}

std::string ValueAverage::resultsEntry() const {
    if (!v2412_) return {};
    const int P = std::max(1, host_.caseRef().control().writePrecision);
    // Grouped by type, the types in the order of their first field.
    std::vector<std::string> order;
    std::map<std::string, std::string> byType;
    for (std::size_t k = 0; k < fields_.size(); ++k) {
        if (means_[k].empty()) continue;
        const std::string t = resultTypeName(means_[k].size());
        if (!byType.count(t)) order.push_back(t);
        std::string& e = byType[t];
        e += keyword("            ", fields_[k] + "Mean");
        std::vector<double> m = means_[k];
        if (m.size() > 1)
            for (double& x : m) x = atPrecision(x, P);
        appendValue(e, m);
        e += ";\n";
    }
    if (order.empty()) return {};
    std::string s = "    " + name_ + "\n    {\n";
    for (const std::string& t : order) s += "        " + t + "\n        {\n" + byType[t] + "        }\n";
    return s + "    }\n";
}

void ValueAverage::execute() {
    const double dt = host_.deltaT();
    const int P = std::max(1, host_.caseRef().control().writePrecision);
    for (double& T : totalTime_) T += dt;
    const auto it = host_.functionObjectsByName.find(source_);
    const std::map<std::string, std::vector<double>>* results =
        it != host_.functionObjectsByName.end() ? &it->second->namedResults() : nullptr;
    std::vector<bool> found(fields_.size(), false);
    std::vector<std::vector<double>> current(fields_.size());
    for (std::size_t k = 0; k < fields_.size(); ++k) {
        if (!results) continue;
        const auto r = results->find(fields_[k]);
        if (r == results->end()) continue;
        const double Dt = totalTime_[k];
        const double beta = window_ > 0 && Dt - dt >= window_ ? dt / window_ : dt / Dt;
        std::vector<double>& m = means_[k];
        if (m.size() != r->second.size()) m.assign(r->second.size(), 0.0);
        // Non-scalar results (and means: getResult of the last setResult)
        // pass through text at writePrecision, as OpenFOAM's
        // primitiveEntry keeps them; scalars are kept as numbers.
        const bool asText = m.size() > 1;
        if (asText && !exact_)
            for (double& x : m) x = atPrecision(x, P);
        for (std::size_t c = 0; c < m.size(); ++c) {
            double v = r->second[c];
            if (asText) v = atPrecision(v, P);
            if (!exact_) m[c] = (1 - beta) * m[c] + beta * v;
            current[k].push_back(v);
        }
        if (exact_) {
            // valueAverageBase EXACT: age the stored values, drop those
            // older than the window, add this one, then the time-weighted
            // mean of the piecewise-constant history over the oldest age.
            // v2412 keeps the times and values in its state dictionary as
            // text at writePrecision.
            auto& w = windows_[k];
            for (auto& [age, vals] : w) age += dt;
            while (!w.empty() && w.front().first > window_) w.pop_front();
            w.emplace_back(dt, current[k]);
            std::fill(m.begin(), m.end(), 0.0);
            for (std::size_t c = 0; c < m.size(); ++c) {
                const std::vector<double>* old = nullptr;
                for (const auto& [age, vals] : w) {
                    m[c] += age * vals[c];
                    if (old) m[c] -= age * (*old)[c];
                    old = &vals;
                }
                m[c] /= w.front().first;
            }
            if (v2412_)
                for (auto& [age, vals] : w) {
                    age = atPrecision(age, P);
                    for (double& x : vals) x = atPrecision(x, P);
                }
        }
        found[k] = true;
        namedResults_[fields_[k] + "Mean"] = m;
        found[k] = true;
    }
    std::ostream& log = host_.log();
    if (log_) {
        log << "valueAverage: " << name_ << " averages:\n";
        for (std::size_t k = 0; k < fields_.size(); ++k) {
            if (!found[k]) continue;
            const std::vector<double>& m = means_[k];
            log << "    " << fields_[k] << "Mean: ";
            if (m.size() == 1)
                log << host_.num(m[0]);
            else
                log << "(" << host_.num(m[0]) << " " << host_.num(m[1]) << " " << host_.num(m[2]) << ")";
            if (io::esiSince(2206)) {  // (valueAverageBase, since v2206)
                double d2 = 0;
                for (std::size_t c = 0; c < m.size(); ++c) d2 += (m[c] - current[k][c]) * (m[c] - current[k][c]);
                log << ", delta: " << host_.num(std::sqrt(d2));
            }
            log << "\n";
        }
        bool missing = false;
        for (bool f : found) missing = missing || !f;
        if (missing) {
            log << "--> VelaCFD Warning: from function object " << source_ << ", unprocessed fields:\n";
            for (std::size_t k = 0; k < fields_.size(); ++k)
                if (!found[k]) log << "        " << fields_[k] << "\n";
        }
        log << "\n";
    }
    // (v2412 names the file after its base class.)
    DatFile& f = file(io::esiSince(2206) ? "regionFunctionObject" : "valueAverage");
    if (!headerWritten_) {
        f.header("Value averages");
        f.columns(fields_);
        headerWritten_ = true;
    }
    f.os() << host_.timeName();
    for (std::size_t k = 0; k < fields_.size(); ++k) {
        const std::vector<double>& m = means_[k];
        if (!found[k])
            f.word("n/a");
        else if (m.size() == 3)
            f << Vec3(static_cast<scalar>(m[0]), static_cast<scalar>(m[1]), static_cast<scalar>(m[2]));
        else
            f << m[0];
    }
    f.endRow();
}

}  // namespace vela::functionObjects

namespace vela::functionObjects {

// ============================================================== writeDictionary

WriteDictionary::WriteDictionary(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    const auto names = dict.get<std::vector<std::string>>("dictNames");
    if (log_) {
        host.log() << "writeDictionary " << name_ << ": monitoring dictionaries:\n";
        for (const std::string& n : names) host.log() << "    " << n << "\n";
        host.log() << "\n";
    }
}

}  // namespace vela::functionObjects

namespace vela::functionObjects {

// ============================================================== Curle

Curle::Curle(Host& host, std::string name, const io::Dictionary& dict) : FunctionObject(host, std::move(name), dict) {
    patchIds_ = selectPatches(dict.get<std::vector<std::string>>("patches"));
    if (io::v2412Dialect() || io::esiSince(2006)) {
        // OpenFOAM v2412 Curle::read (the observer form from v2006).
        v2412_ = true;
        std::sort(patchIds_.begin(), patchIds_.end());
        patchIds_.erase(std::unique(patchIds_.begin(), patchIds_.end()), patchIds_.end());
        pName_ = dict.getOrDefault<std::string>("p", "p");
        if (pName_ != "p") io::refuse("functionObjects", dict.path() + ": Curle of a field other than p");
        const std::string input = dict.get<std::string>("input");
        if (input == "point") {
            observers_ = dict.get<std::vector<Vec3>>("observerPositions");
        } else if (input == "surface") {
            const std::string file = dict.get<std::string>("surface");
            const std::filesystem::path path = std::filesystem::path(file).is_absolute()
                                                   ? std::filesystem::path(file)
                                                   : std::filesystem::path(host.caseRef().dir()) / file;
            const std::string ext = utilities::msurf::extOf(file);
            std::ifstream in(path, std::ios::binary);
            if (!in) throw std::runtime_error(dict.path() + ": cannot read surface " + path.string());
            const std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
            utilities::msurf::MeshedSurface ms;
            if (ext == "obj")
                ms = utilities::msurf::readMeshedObj(text, path.string(), "Curle");
            else if (ext == "stl" || ext == "stlb")
                ms = utilities::msurf::readMeshedStl(text, path.string(), "Curle");
            else
                io::refuse("functionObjects", dict.path() + ": Curle surface format ." + ext + " (obj and stl only)");
            for (const auto& q : ms.points)
                surfPoints_.push_back(
                    Vec3{static_cast<scalar>(q[0]), static_cast<scalar>(q[1]), static_cast<scalar>(q[2])});
            for (const auto& f : ms.faces) {
                std::vector<label> lf(f.begin(), f.end());
                observers_.push_back(utilities::faceCentre(lf, surfPoints_));
                surfConn_.insert(surfConn_.end(), lf.begin(), lf.end());
                surfOffsets_.push_back(static_cast<label>(surfConn_.size()));
            }
        } else {
            throw std::runtime_error(dict.path() + ": Curle input " + input + " is not point or surface");
        }
        if (observers_.empty()) io::refuse("functionObjects", dict.path() + ": Curle without observer positions");
        const std::string output = dict.get<std::string>("output");
        if (output == "point") {
            for (std::size_t i = 0; i < observers_.size(); ++i) {
                DatFile& f = file("observer" + std::to_string(i));
                if (!parallel::master()) continue;
                f.headerValue("Observer", std::to_string(i));
                f.headerValue("Position", f.fmt(observers_[i]));
                f.columns({"p(Curle)"});
            }
        } else if (output == "surface") {
            if (input != "surface")
                throw std::runtime_error(dict.path() + ": surface output is only available when input mode is surface");
            surfaceOut_ = true;
            const std::string writer = dict.get<std::string>("surfaceType");
            if (writer != "ensight")
                io::refuse("functionObjects", dict.path() + ": Curle surfaceType " + writer + " (ensight only)");
            if (const io::Dictionary* fo = dict.findDict("formatOptions")) {
                if (const io::Dictionary* eo = fo->findDict("ensight")) {
                    ensightBinary_ = eo->getOrDefault<std::string>("format", "ascii") == "binary";
                    ensightCollate_ = eo->getOrDefault<bool>("collateTimes", true);
                }
                for (const io::Entry* e : fo->entries()) e->markUsed();
            }
            if (!ensightCollate_)
                io::refuse("functionObjects", dict.path() + ": Curle EnSight output with collateTimes false");
        } else {
            throw std::runtime_error(dict.path() + ": Curle output " + output + " is not point or surface");
        }
        c0_ = dict.get<double>("c0");
        if (c0_ < 1e-300) throw std::runtime_error(dict.path() + ": Curle c0 must be positive");
        if (host.schemes().ddt("ddt(p)").kind == fv::DdtScheme::Kind::CrankNicolson)
            io::refuse("functionObjects", dict.path() + ": Curle with the CrankNicolson ddt scheme");
        if (!host.postProcessing() && host.keepsOldTime("p")) {
            pb0_ = pBoundary();
            have0_ = true;
        }
        return;
    }
    c0_ = dict.get<double>("c0");
    result_ = dict.getOrDefault<std::string>("result", "Curle");
    if (host.schemes().ddt("ddt(p)").kind == fv::DdtScheme::Kind::CrankNicolson)
        io::refuse("functionObjects", dict.path() + ": Curle with the CrankNicolson ddt scheme");
    const MeshGeometry& geo = host.context().mesh().hostGeometry();
    const auto& pl = host.context().patches();
    const auto sz = [](label i) { return static_cast<std::size_t>(i); };
    scalar buf[4] = {0, 0, 0, 0};
    for (label pi : patchIds_) {
        for (label f = pl[sz(pi)].start; f < pl[sz(pi)].start + pl[sz(pi)].size; ++f) {
            const scalar a = mag(geo.faceAreas[sz(f)]);
            const Vec3& c = geo.faceCentres[sz(f)];
            buf[0] += a * c.x;
            buf[1] += a * c.y;
            buf[2] += a * c.z;
            buf[3] += a;
        }
    }
    parallel::sum(buf, 4);
    if (buf[3] > 0) x0_ = Vec3{buf[0] / buf[3], buf[1] / buf[3], buf[2] / buf[3]};
    dims_ = dimensionsOf("p");
    field_ = std::make_unique<fv::volScalarField>(host.context(), result_, scalar(0), "calculated");
    // A solver that keeps p's old time: the start value is the first one.
    if (!host.postProcessing() && host.keepsOldTime("p")) {
        F0_ = force();
        have0_ = true;
    }
}

Vec3 Curle::force() const {
    const MeshGeometry& geo = host_.context().mesh().hostGeometry();
    const auto& pl = host_.context().patches();
    const label nInt = host_.context().nInternalFaces();
    const std::vector<scalar> pb = host_.p().boundaryToHost();
    const auto sz = [](label i) { return static_cast<std::size_t>(i); };
    scalar buf[3] = {0, 0, 0};
    for (label pi : patchIds_) {
        for (label f = pl[sz(pi)].start; f < pl[sz(pi)].start + pl[sz(pi)].size; ++f) {
            const Vec3 F = pb[sz(f - nInt)] * geo.faceAreas[sz(f)];
            buf[0] += F.x;
            buf[1] += F.y;
            buf[2] += F.z;
        }
    }
    parallel::sum(buf, 3);
    return Vec3{buf[0], buf[1], buf[2]};
}

void Curle::compute() {
    // As v1912, which registers the field at its first execute: a probes
    // object built before then opens its file at that time.
    if (!published_) {
        publish(*field_, &dims_);
        published_ = true;
    }
    Vec3 dFdt{};
    const fv::DdtScheme s = host_.schemes().ddt("ddt(p)");
    if (!host_.postProcessing() && s.kind != fv::DdtScheme::Kind::steadyState) {
        const Vec3 F = force();
        // First request of p's old times: copies of the current value.
        if (!have0_) {
            F0_ = F;
            have0_ = true;
        }
        if (!have00_) {
            F00_ = F0_;
            have00_ = true;
            copied00_ = true;
        }
        const scalar rDt = scalar(1) / static_cast<scalar>(host_.deltaT());
        // v1912 backward takes deltaT0 = GREAT while the old-old time is a
        // copy of the old time: Euler, which is exactly zero on a copy.
        if (s.kind == fv::DdtScheme::Kind::backward && !copied00_) {
            const scalar dt = static_cast<scalar>(host_.deltaT());
            const scalar dt0 = static_cast<scalar>(host_.deltaT0());
            const scalar a = 1 + dt / (dt + dt0);
            const scalar c = dt * dt / (dt0 * (dt + dt0));
            const scalar b = a + c;
            dFdt = rDt * (a * F - b * F0_ + c * F00_);
        } else {
            dFdt = rDt * (F - F0_);
        }
    }
    const MeshGeometry& geo = host_.context().mesh().hostGeometry();
    const label nInt = host_.context().nInternalFaces();
    const scalar k = static_cast<scalar>(1.0 / (4.0 * M_PI * c0_));
    auto value = [&](const Vec3& x) {
        const Vec3 r = x - x0_;
        const scalar r2 = dot(r, r);
        return r2 > 0 ? k * dot(r, dFdt) / r2 : scalar(0);
    };
    std::vector<scalar> in(field_->internal().size()), bd(field_->boundary().size());
    for (std::size_t c = 0; c < in.size(); ++c) in[c] = value(geo.cellCentres[c]);
    for (std::size_t i = 0; i < bd.size(); ++i) bd[i] = value(geo.faceCentres[static_cast<std::size_t>(nInt) + i]);
    field_->setInternal(in);
    field_->boundary().assign(bd);
}

std::vector<scalar> Curle::pBoundary() const { return host_.p().boundaryToHost(); }

void Curle::execute2412() {
    // fvc::ddt(p) on the patches: p's old times are copies of p when first
    // asked for; backward takes deltaT0 = GREAT at time index 1 only.
    const std::vector<scalar> pb = pBoundary();
    std::vector<scalar> dpdt(pb.size(), scalar(0));
    const fv::DdtScheme s = host_.schemes().ddt("ddt(p)");
    if (!host_.postProcessing() && s.kind != fv::DdtScheme::Kind::steadyState) {
        if (!have0_) {
            pb0_ = pb;
            have0_ = true;
        }
        if (!have00_) {
            pb00_ = pb0_;
            have00_ = true;
        }
        const scalar rDt = scalar(1) / static_cast<scalar>(host_.deltaT());
        if (s.kind == fv::DdtScheme::Kind::backward) {
            const scalar dt = static_cast<scalar>(host_.deltaT());
            const scalar dt0 = host_.timeIndex() < 2 ? scalar(1e15) : static_cast<scalar>(host_.deltaT0());
            const scalar ct = 1 + dt / (dt + dt0);
            const scalar ct00 = dt * dt / (dt0 * (dt + dt0));
            const scalar ct0 = ct + ct00;
            for (std::size_t i = 0; i < pb.size(); ++i)
                dpdt[i] = rDt * ((ct * pb[i] - ct0 * pb0_[i]) + ct00 * pb00_[i]);
        } else {
            for (std::size_t i = 0; i < pb.size(); ++i) dpdt[i] = rDt * (pb[i] - pb0_[i]);
        }
    }
    const MeshGeometry& geo = host_.context().mesh().hostGeometry();
    const auto& pl = host_.context().patches();
    const label nInt = host_.context().nInternalFaces();
    const auto sz = [](label i) { return static_cast<std::size_t>(i); };
    const scalar rootVSmall = sizeof(scalar) == 4 ? scalar(1e-18) : scalar(1e-150);
    std::vector<scalar> pDash(observers_.size(), scalar(0));
    for (label pi : patchIds_) {
        const label start = pl[sz(pi)].start, n = pl[sz(pi)].size;
        for (std::size_t k = 0; k < observers_.size(); ++k) {
            scalar sum = 0;
            for (label f = start; f < start + n; ++f) {
                const Vec3 r = observers_[k] - geo.faceCentres[sz(f)];
                const scalar invMagR = 1 / (std::sqrt(dot(r, r)) + rootVSmall);
                const std::size_t b = sz(f - nInt);
                const Vec3 rn{r.x * invMagR, r.y * invMagR, r.z * invMagR};
                sum += (pb[b] * (invMagR * invMagR) + invMagR / static_cast<scalar>(c0_) * dpdt[b]) *
                       dot(geo.faceAreas[sz(f)], rn);
            }
            pDash[k] += sum;
        }
    }
    const scalar fourPi = static_cast<scalar>(4 * M_PI);
    for (scalar& v : pDash) v /= fourPi;
    if (parallel::nRanks() > 1) parallel::sum(pDash.data(), static_cast<int>(pDash.size()));
    if (!parallel::master()) return;
    if (surfaceOut_) {
        VtpArray a{"p(Curle)", 1, {}};
        for (scalar v : pDash) a.values.push_back(static_cast<double>(v));
        writeEnsightSurfaceSeries(std::filesystem::path(host_.caseRef().dir()) / "postProcessing" / name_, "surface",
                                  host_.timeName(), host_.time(), host_.caseRef().control().writePrecision,
                                  ensightBinary_, ensightCollate_, true, series_, surfPoints_, surfConn_, surfOffsets_,
                                  {a}, true);
        return;
    }
    for (std::size_t i = 0; i < observers_.size(); ++i) {
        DatFile& f = file("observer" + std::to_string(i));
        f.time(host_.timeName());
        f.os() << f.fmt(static_cast<double>(pDash[i])) << std::endl;
    }
}

void Curle::execute() {
    if (v2412_) {
        execute2412();
        return;
    }
    compute();
}

void Curle::write() {
    if (v2412_) return;
    compute();
    if (log_) host_.log() << "    functionObjects::Curle " << name_ << " writing field: " << result_ << "\n";
    writeField(solvers::toFieldData(*field_, dims_, "calculated"));
}

void Curle::afterStep() {
    if (host_.postProcessing() || !have0_) return;
    if (v2412_) {
        pb00_ = pb0_;
        pb0_ = pBoundary();
        return;
    }
    F00_ = F0_;
    F0_ = force();
    copied00_ = false;
}

}  // namespace vela::functionObjects

namespace vela::functionObjects {

// ============================================================== randomise

namespace {

// POSIX drand48's 48-bit linear congruential generator, giving lrand48's
// 31-bit values.
class Rand48 {
public:
    explicit Rand48(std::uint32_t seed) : x_((static_cast<std::uint64_t>(seed) << 16) | 0x330Eu) {}
    std::uint64_t next() {
        x_ = (0x5DEECE66Dull * x_ + 0xBull) & ((1ull << 48) - 1);
        return x_ >> 17;
    }
    // Uniform in [0, 1) with 53 bits from two draws, low part first.
    double sample01() {
        const double lo = static_cast<double>(next());
        const double hi = static_cast<double>(next());
        double u = (lo + hi * 2147483648.0) / 4611686018427387904.0;
        if (u >= 1.0) u = std::nextafter(1.0, 0.0);
        return u;
    }

private:
    std::uint64_t x_;
};

}  // namespace

Randomise::Randomise(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    field_ = dict.get<std::string>("field");
    mag_ = dict.get<double>("magPerturbation");
    result_ = field_ + "Random";  // v1912 ignores `result`
}

void Randomise::execute() {
    Rand48 rng(1234567);
    done_ = false;
    if (const fv::volScalarField* x = scalarField(field_)) {
        std::vector<scalar> c = x->internalToHost();
        for (scalar& v : c) {
            const double d = 2 * rng.sample01() - 1;
            v = static_cast<scalar>(static_cast<double>(v) + mag_ * d / std::abs(d));
        }
        if (!s_) {
            s_ = std::make_unique<fv::volScalarField>(host_.context(), result_, scalar(0), "calculated");
            dims_ = dimensionsOf(field_);
            publish(*s_, &dims_);
        }
        s_->setInternal(c);
        s_->boundary().assign(x->boundaryToHost());
    } else if (const fv::volVectorField* x = vectorField(field_)) {
        std::vector<Vec3> c = x->internalToHost();
        for (Vec3& v : c) {
            double d[3];
            for (double& e : d) e = 2 * rng.sample01() - 1;
            const double m = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
            v.x = static_cast<scalar>(static_cast<double>(v.x) + mag_ * (d[0] / m));
            v.y = static_cast<scalar>(static_cast<double>(v.y) + mag_ * (d[1] / m));
            v.z = static_cast<scalar>(static_cast<double>(v.z) + mag_ * (d[2] / m));
        }
        if (!v_) {
            v_ = std::make_unique<fv::volVectorField>(host_.context(), result_, Vec3{}, "calculated");
            dims_ = dimensionsOf(field_);
            publish(*v_, &dims_);
        }
        v_->setInternal(c);
        v_->boundary().assign(x->boundaryToHost());
    } else {
        host_.log() << io::foamWarningHead() << "    functionObjects::randomise " << name_ << " failed to execute.\n";
        return;
    }
    done_ = true;
}

void Randomise::write() {
    if (!done_) return;
    if (log_) host_.log() << "    functionObjects::randomise " << name_ << " writing field: " << result_ << "\n";
    if (s_) writeField(solvers::toFieldData(*s_, readStartField(field_)));
    if (v_) writeField(solvers::toFieldData(*v_, readStartField(field_)));
}

}  // namespace vela::functionObjects

namespace vela::functionObjects {

// ============================================================== columnAverage

namespace {

// Decomposed runs: the element-wise sum over the processors (in double
// precision, every processor's vector the same length). Collective.
std::vector<double> sumOverProcessors(const std::vector<double>& v) {
    if (parallel::nRanks() == 1) return v;
    const std::vector<double> all = parallel::allGathervOf(v);
    std::vector<double> out(v.size(), 0.0);
    for (std::size_t i = 0; i < all.size(); ++i) out[i % v.size()] += all[i];
    return out;
}

}  // namespace

ColumnAverage::ColumnAverage(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    const std::vector<label> ids = selectPatches(dict.get<std::vector<std::string>>("patches"), io::v2412Dialect());
    const PolyMesh& mesh = host.polyMesh();
    const auto& pl = host.context().patches();
    const auto sz = [](label i) { return static_cast<std::size_t>(i); };
    std::vector<std::vector<label>> cellFaces(sz(mesh.nCells));
    for (label f = 0; f < mesh.nFaces(); ++f) cellFaces[sz(mesh.owner[sz(f)])].push_back(f);
    for (label f = 0; f < mesh.nInternalFaces(); ++f) cellFaces[sz(mesh.neighbour[sz(f)])].push_back(f);
    column_.assign(sz(mesh.nCells), -1);
    const auto shares = [&](label a, label b) {
        for (label i = 0; i < mesh.faceSize(a); ++i)
            for (label j = 0; j < mesh.faceSize(b); ++j)
                if (mesh.face(a)[i] == mesh.face(b)[j]) return true;
        return false;
    };
    const auto notLayered = [&]() {
        io::refuse("functionObjects", dict.path() + ": columnAverage on a mesh that is not layered from the patches");
    };
    // Decomposed runs: the columns are numbered over the processors in rank
    // order, and a column that reaches a processor patch goes on from the
    // same face on the neighbour processor (the patch pair lists its faces
    // in the same order), as OpenFOAM v1912's decomposed run.
    const std::vector<parallel::ProcessorPatch> procs =
        parallel::nRanks() > 1 ? parallel::processorPatches(mesh, host.caseRef().meshExtras())
                               : std::vector<parallel::ProcessorPatch>{};
    std::vector<label> procOfFace(sz(mesh.nFaces()), -1);
    for (std::size_t q = 0; q < procs.size(); ++q)
        for (label i = 0; i < procs[q].size; ++i) procOfFace[sz(procs[q].start + i)] = static_cast<label>(q);
    struct Walk {
        long long column, face, cell;  // column; entry face and its cell here (or, sent, the patch face index)
        long long proc, from;          // destination and sending processors when sent
    };
    std::vector<Walk> active;
    for (label id : ids) {
        const Patch* pp = nullptr;
        for (const Patch& q : mesh.patches)
            if (q.name == pl[sz(id)].name) pp = &q;
        if (!pp) continue;
        for (label i = 0; i < pp->size; ++i)
            active.push_back({0, pp->start + i, mesh.owner[sz(pp->start + i)], -1, -1});
    }
    label nColumns = static_cast<label>(active.size());
    label first = 0;
    if (parallel::nRanks() > 1) {
        const std::vector<long long> n = parallel::allGather(static_cast<long long>(nColumns));
        nColumns = 0;
        for (std::size_t r = 0; r < n.size(); ++r) {
            if (static_cast<int>(r) < parallel::myRank()) first += static_cast<label>(n[r]);
            nColumns += static_cast<label>(n[r]);
        }
    }
    for (std::size_t i = 0; i < active.size(); ++i) active[i].column = first + static_cast<long long>(i);
    // Walks to the face opposite the one entered by until a boundary;
    // returns false when the walk is to be sent on.
    const auto walk = [&](Walk& w) {
        label f = static_cast<label>(w.face), c = static_cast<label>(w.cell);
        for (;;) {
            if (column_[sz(c)] >= 0) notLayered();
            column_[sz(c)] = static_cast<label>(w.column);
            label opp = -1;
            for (label g : cellFaces[sz(c)]) {
                if (g == f || shares(f, g)) continue;
                if (opp >= 0) notLayered();
                opp = g;
            }
            if (opp < 0) notLayered();
            if (opp >= mesh.nInternalFaces()) {
                const label q = procOfFace[sz(opp)];
                if (q < 0) return true;
                if (mesh.patches[sz(procs[sz(q)].patchi)].type != "processor") notLayered();
                w.proc = procs[sz(q)].neighbProcNo;
                w.from = parallel::myRank();
                w.face = opp - procs[sz(q)].start;
                return false;
            }
            c = mesh.owner[sz(opp)] == c ? mesh.neighbour[sz(opp)] : mesh.owner[sz(opp)];
            f = opp;
        }
    };
    for (;;) {
        std::vector<Walk> sent;
        for (Walk& w : active)
            if (!walk(w)) sent.push_back(w);
        if (parallel::nRanks() == 1 || !parallel::any(!sent.empty())) break;
        const std::vector<Walk> all = parallel::allGathervOf(sent);
        active.clear();
        for (Walk w : all) {
            if (w.proc != parallel::myRank()) continue;
            const auto q = std::find_if(procs.begin(), procs.end(), [&](const parallel::ProcessorPatch& pp) {
                return pp.neighbProcNo == w.from && mesh.patches[sz(pp.patchi)].type == "processor";
            });
            if (q == procs.end()) notLayered();
            w.face = q->start + static_cast<label>(w.face);
            w.cell = mesh.owner[sz(static_cast<label>(w.face))];
            active.push_back(w);
        }
    }
    count_.assign(sz(std::max<label>(nColumns, 1)), 0.0);
    for (label& c : column_) {
        if (c < 0) c = 0;
        count_[sz(c)] += 1;
    }
    count_ = sumOverProcessors(count_);
    for (const std::string& f : dict.get<std::vector<std::string>>("fields")) {
        Item it;
        it.field = f;
        it.result = scopedName("columnAverage(" + f + ")");
        items_.push_back(std::move(it));
    }
}

template <class T>
void ColumnAverage::average(const fv::VolField<T>& src, fv::VolField<T>& out, const io::FieldData& original) const {
    const std::vector<T> x = src.internalToHost();
    std::vector<T> b = src.boundaryToHost();
    // (Three sums per column even for a scalar, as before: the extra ones
    // stay zero; a symmTensor's six components.)
    constexpr int nc = FieldTraits<T>::nComponents;
    constexpr std::size_t ns = nc > 3 ? std::size_t(nc) : 3;
    std::vector<double> sum(count_.size() * ns, 0.0);
    for (std::size_t c = 0; c < x.size(); ++c)
        for (int d = 0; d < nc; ++d)
            sum[static_cast<std::size_t>(column_[c]) * ns + static_cast<std::size_t>(d)] +=
                static_cast<double>(FieldTraits<T>::cmpt(x[c], d));
    if (parallel::nRanks() > 1) sum = sumOverProcessors(sum);
    std::vector<T> y(x.size());
    for (std::size_t c = 0; c < x.size(); ++c) {
        const std::size_t k = static_cast<std::size_t>(column_[c]);
        for (int d = 0; d < nc; ++d)
            FieldTraits<T>::setCmpt(y[c], d,
                                    static_cast<scalar>(sum[k * ns + static_cast<std::size_t>(d)] / count_[k]));
    }
    // zeroGradient (and kqRWallFunction) patches follow the new cell values.
    const PolyMesh& mesh = host_.polyMesh();
    const auto& pl = host_.context().patches();
    const label nInt = host_.context().nInternalFaces();
    for (std::size_t i = 0; i < pl.size() && i < original.patches.size(); ++i) {
        const std::string& type = original.patches[i].type;
        if (type != "zeroGradient" && type != "kqRWallFunction") continue;
        for (const Patch& q : mesh.patches) {
            if (q.name != pl[i].name) continue;
            for (label j = 0; j < q.size && j < pl[i].size; ++j)
                b[static_cast<std::size_t>(pl[i].start - nInt + j)] =
                    y[static_cast<std::size_t>(mesh.owner[static_cast<std::size_t>(q.start + j)])];
        }
    }
    out.setInternal(y);
    out.boundary().assign(b);
}

void ColumnAverage::execute() {
    for (Item& it : items_) {
        if (const fv::volScalarField* x = scalarField(it.field)) {
            if (!it.s) {
                it.original = readStartField(it.field);
                it.s = std::make_unique<fv::volScalarField>(host_.context(), it.result, scalar(0), "calculated");
                publish(*it.s, &it.original.dimensions);
            }
            average(*x, *it.s, it.original);
        } else if (const fv::volVectorField* x = vectorField(it.field)) {
            if (!it.v) {
                it.original = readStartField(it.field);
                it.v = std::make_unique<fv::volVectorField>(host_.context(), it.result, Vec3{}, "calculated");
                publish(*it.v, &it.original.dimensions);
            }
            average(*x, *it.v, it.original);
        } else if (const fv::VolField<SymmTensor>* x = host_.context().registry().symmTensorField(it.field)) {
            // (A symmTensor field read from the case: postProcess, readFields.)
            if (!it.t) {
                it.original = readStartField(it.field);
                it.t =
                    std::make_unique<fv::VolField<SymmTensor>>(host_.context(), it.result, SymmTensor{}, "calculated");
            }
            average(*x, *it.t, it.original);
        } else {
            throw std::runtime_error("function object " + name_ + ": field " + it.field + " not found");
        }
    }
}

void ColumnAverage::write() {
    for (const Item& it : items_) {
        if (it.s) writeField(solvers::toFieldData(*it.s, it.original));
        if (it.v) writeField(solvers::toFieldData(*it.v, it.original));
        if (it.t) writeField(solvers::toFieldData(*it.t, it.original));
    }
}

// ============================================================== OpenFOAM 13 layerAverage

LayerAverage13::LayerAverage13(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    const std::vector<label> ids = selectPatches(dict.get<std::vector<std::string>>("patches"));
    if (dict.found("zones") && !dict.get<std::vector<std::string>>("zones").empty())
        io::refuse("functionObjects", dict.path() + ": layerAverage from faceZones (patches only)");
    if (dict.found("weightField") || dict.found("weightFields"))
        io::refuse("functionObjects", dict.path() + ": layerAverage with weight fields");
    symmetric_ = dict.getOrDefault<bool>("symmetric", false);
    axis_ = dict.getOrDefault<std::string>("axis", "default");
    if (axis_ != "x" && axis_ != "y" && axis_ != "z" && axis_ != "distance")
        io::refuse("functionObjects", dict.path() + ": layerAverage axis " + axis_ + " (x, y, z or distance)");
    fields_ = dict.get<std::vector<std::string>>("fields");
    const std::string format = dict.get<std::string>("setFormat");
    if (format != "raw") io::refuse("functionObjects", dict.path() + ": setFormat " + format + " (raw is supported)");

    // The layers: OpenFOAM 13's layerInfo wave, walked from each patch face.
    const PolyMesh& mesh = host.polyMesh();
    const auto& pl = host.context().patches();
    const auto sz = [](label i) { return static_cast<std::size_t>(i); };
    std::vector<std::vector<label>> cellFaces(sz(mesh.nCells));
    for (label f = 0; f < mesh.nFaces(); ++f) cellFaces[sz(mesh.owner[sz(f)])].push_back(f);
    for (label f = 0; f < mesh.nInternalFaces(); ++f) cellFaces[sz(mesh.neighbour[sz(f)])].push_back(f);
    const auto shares = [&](label a, label b) {
        for (label i = 0; i < mesh.faceSize(a); ++i)
            for (label j = 0; j < mesh.faceSize(b); ++j)
                if (mesh.face(a)[i] == mesh.face(b)[j]) return true;
        return false;
    };
    const auto collided = [&]() {
        io::refuse("functionObjects", dict.path() + ": layerAverage layer extrusions collide (OpenFOAM stops too)");
    };
    cellLayer_.assign(sz(mesh.nCells), -1);
    // Decomposed: the walk goes on across processor faces on the
    // neighbouring processor (OpenFOAM's FaceCellWave), exchanged until no
    // processor has a walk left.
    const std::vector<parallel::ProcessorPatch> procs =
        parallel::nRanks() > 1 ? parallel::processorPatches(mesh, host.caseRef().meshExtras())
                               : std::vector<parallel::ProcessorPatch>{};
    label nGhost = 0;
    for (const auto& pp : procs) nGhost = std::max(nGhost, pp.ghostStart + pp.size);
    std::vector<label> toSend(sz(nGhost), -1);
    bool sent = false;
    const auto procSlot = [&](label f) -> label {
        for (const auto& pp : procs)
            if (f >= pp.start && f < pp.start + pp.size) return pp.referPatch >= 0 ? -2 : pp.ghostStart + f - pp.start;
        return -1;
    };
    // From face f into cell c, which is layer `layer`.
    const auto walk = [&](label f, label c, label layer) {
        for (;;) {
            if (cellLayer_[sz(c)] >= 0) collided();
            cellLayer_[sz(c)] = layer;
            nLayers_ = std::max(nLayers_, layer + 1);
            // cell::opposingFaceLabel: the one face of the same size that
            // shares no point (none, or several: the walk stops).
            label opp = -1, n = 0;
            for (label g : cellFaces[sz(c)]) {
                if (g == f || mesh.faceSize(g) != mesh.faceSize(f) || shares(f, g)) continue;
                opp = g;
                ++n;
            }
            if (n != 1) break;
            if (opp >= mesh.nInternalFaces()) {
                if (const label slot = procSlot(opp); slot >= 0) {
                    toSend[sz(slot)] = layer + 1;
                    sent = true;
                    break;
                } else if (slot == -2) {
                    io::refuse("functionObjects", dict.path() + ": layerAverage layers across coupled patches");
                }
                std::string t;
                for (const Patch& q : mesh.patches)
                    if (opp >= q.start && opp < q.start + q.size) t = q.type;
                if (t == "cyclic" || t == "processor" || t == "cyclicAMI")
                    io::refuse("functionObjects", dict.path() + ": layerAverage layers across coupled patches");
                break;
            }
            c = mesh.owner[sz(opp)] == c ? mesh.neighbour[sz(opp)] : mesh.owner[sz(opp)];
            f = opp;
            ++layer;
        }
    };
    for (label id : ids) {
        const Patch* pp = nullptr;
        for (const Patch& q : mesh.patches)
            if (q.name == pl[sz(id)].name) pp = &q;
        if (!pp) continue;
        for (label i = 0; i < pp->size; ++i) walk(pp->start + i, mesh.owner[sz(pp->start + i)], 0);
    }
    while (parallel::nRanks() > 1 && parallel::any(sent)) {
        const std::vector<label> got = parallel::exchangeFaceLabels(procs, toSend);
        std::fill(toSend.begin(), toSend.end(), -1);
        sent = false;
        for (const auto& pp : procs)
            for (label i = 0; i < pp.size; ++i)
                if (const label l = got[sz(pp.ghostStart + i)]; l >= 0)
                    walk(pp.start + i, mesh.owner[sz(pp.start + i)], l);
    }
    if (parallel::nRanks() > 1) nLayers_ = static_cast<label>(parallel::max(static_cast<scalar>(nLayers_)));
    if (nLayers_ == 0) io::refuse("functionObjects", dict.path() + ": layerAverage found no layers");
    const MeshGeometry& g = host.context().mesh().hostGeometry();
    layerVolume_.assign(sz(nLayers_), 0.0);
    std::vector<Vec3> vc(sz(nLayers_), Vec3{});
    for (label c = 0; c < mesh.nCells; ++c) {
        const label l = cellLayer_[sz(c)];
        if (l < 0) continue;
        layerVolume_[sz(l)] += g.cellVolumes[sz(c)];
        vc[sz(l)] = vc[sz(l)] + static_cast<scalar>(g.cellVolumes[sz(c)]) * g.cellCentres[sz(c)];
    }
    if (parallel::nRanks() > 1) {
        std::vector<scalar> buf(sz(4 * nLayers_));
        for (label l = 0; l < nLayers_; ++l) {
            buf[sz(4 * l)] = static_cast<scalar>(layerVolume_[sz(l)]);
            buf[sz(4 * l + 1)] = vc[sz(l)].x;
            buf[sz(4 * l + 2)] = vc[sz(l)].y;
            buf[sz(4 * l + 3)] = vc[sz(l)].z;
        }
        parallel::sum(buf.data(), static_cast<int>(buf.size()));
        for (label l = 0; l < nLayers_; ++l) {
            layerVolume_[sz(l)] = buf[sz(4 * l)];
            vc[sz(l)] = Vec3{buf[sz(4 * l + 1)], buf[sz(4 * l + 2)], buf[sz(4 * l + 3)]};
        }
    }
    layerCentre_.resize(sz(nLayers_));
    for (label l = 0; l < nLayers_; ++l) layerCentre_[sz(l)] = (1.0 / layerVolume_[sz(l)]) * vc[sz(l)];
    if (symmetric_) layerCentre_.resize(sz(nLayers_ / 2));
    if (log_) host.log() << "    Detected " << nLayers_ << " layers\n\n";
}

void LayerAverage13::write() {
    const auto sz = [](label i) { return static_cast<std::size_t>(i); };
    const MeshGeometry& g = host_.context().mesh().hostGeometry();
    const label nc = static_cast<label>(cellLayer_.size());
    const int ax = axis_ == "x" ? 0 : axis_ == "y" ? 1 : axis_ == "z" ? 2 : -1;
    // Columns: name and per-layer values (components in OpenFOAM's order).
    std::vector<std::string> names;
    std::vector<std::vector<double>> cols;
    // sum(V field)/layerVolume of one component of cell values.
    const auto collapse = [&](const std::vector<double>& cell, double coeff) {
        std::vector<double> l(sz(nLayers_), 0.0);
        for (label c = 0; c < nc; ++c)
            if (cellLayer_[sz(c)] >= 0) l[sz(cellLayer_[sz(c)])] += g.cellVolumes[sz(c)] * cell[sz(c)];
        if (parallel::nRanks() > 1) {
            std::vector<scalar> buf(l.begin(), l.end());
            parallel::sum(buf.data(), static_cast<int>(buf.size()));
            l.assign(buf.begin(), buf.end());
        }
        for (label i = 0; i < nLayers_; ++i) l[sz(i)] /= layerVolume_[sz(i)];
        if (symmetric_) {
            for (label i = 0; i < nLayers_ / 2; ++i) l[sz(i)] = (l[sz(i)] + coeff * l[sz(nLayers_ - i - 1)]) / 2;
            l.resize(sz(nLayers_ / 2));
        }
        return l;
    };
    const auto sign = [&](int k) { return ax == k ? -1.0 : 1.0; };
    // A model's derived field it does not register (an algebraic LES
    // model's k) is not in OpenFOAM's registry.
    const auto unregistered = [&](const std::string& f) {
        return host_.findScalarField(f) && !host_.registersScalarField(f) && !host_.functionObjectScalars.count(f) &&
               !host_.context().registry().scalarField(f);
    };
    for (const std::string& f : fields_) {
        if (const fv::volScalarField* s = unregistered(f) ? nullptr : scalarField(f)) {
            const std::vector<scalar> v = s->internal().toHost();
            names.push_back(f);
            cols.push_back(collapse(std::vector<double>(v.begin(), v.end()), 1.0));
        } else if (const fv::volVectorField* vf = vectorField(f)) {
            const std::vector<Vec3> v = vf->internal().toHost();
            const char* cn[] = {"_x", "_y", "_z"};
            for (int k = 0; k < 3; ++k) {
                std::vector<double> x(v.size());
                for (std::size_t c = 0; c < v.size(); ++c) x[c] = k == 0 ? v[c].x : k == 1 ? v[c].y : v[c].z;
                names.push_back(f + cn[k]);
                cols.push_back(collapse(x, sign(k)));
            }
        } else if (const auto it = host_.functionObjectDeviceSymmTensors.find(f);
                   it != host_.functionObjectDeviceSymmTensors.end()) {
            const std::vector<Vec3> d = it->second.diag->internal().toHost();
            const std::vector<Vec3> o = it->second.off->internal().toHost();
            // xx xy xz yy yz zz; the symmetric coefficient is sqr(vector's).
            const char* cn[] = {"_xx", "_xy", "_xz", "_yy", "_yz", "_zz"};
            const int ci[6][2] = {{0, 0}, {0, 1}, {0, 2}, {1, 1}, {1, 2}, {2, 2}};
            for (int k = 0; k < 6; ++k) {
                std::vector<double> x(d.size());
                for (std::size_t c = 0; c < d.size(); ++c) {
                    switch (k) {
                        case 0:
                            x[c] = d[c].x;
                            break;
                        case 1:
                            x[c] = o[c].x;
                            break;
                        case 2:
                            x[c] = o[c].y;
                            break;
                        case 3:
                            x[c] = d[c].y;
                            break;
                        case 4:
                            x[c] = o[c].z;
                            break;
                        default:
                            x[c] = d[c].z;
                            break;
                    }
                }
                names.push_back(f + cn[k]);
                cols.push_back(collapse(x, sign(ci[k][0]) * sign(ci[k][1])));
            }
        } else if (log_) {
            host_.log() << "    functionObjects::layerAverage " << name_ << " cannot find required object " << f
                        << "\n";
        }
    }
    if (!parallel::master()) return;
    const std::size_t n = layerCentre_.size();
    std::vector<double> coord(n);
    for (std::size_t i = 0; i < n; ++i) {
        const Vec3& c = layerCentre_[i];
        if (ax >= 0) {
            coord[i] = ax == 0 ? c.x : ax == 1 ? c.y : c.z;
        } else {
            coord[i] = i == 0 ? 0.0 : coord[i - 1] + mag(c - layerCentre_[i - 1]);
        }
    }
    const std::filesystem::path dir = std::filesystem::path(host_.postProcessingDir()) / name_ / host_.timeName();
    std::error_code ec;
    std::filesystem::create_directories(dir, ec);
    std::ofstream os(dir / "layerAverage.xy");
    // OpenFOAM 13's raw setWriter: columns of width precision + 7.
    const int prec = std::max(1, host_.caseRef().control().writePrecision);
    const int w = prec + 7;
    os << '#' << foundationColumnName(ax >= 0 ? axis_ : std::string("distance"), w - 1);
    for (const auto& nm : names) os << ' ' << foundationColumnName(nm, w);
    os << '\n';
    os << std::setprecision(prec);
    for (std::size_t i = 0; i < n; ++i) {
        os << std::setw(w) << coord[i];
        for (const auto& c : cols) os << ' ' << std::setw(w) << c[i];
        os << '\n';
    }
}

namespace {

// Double-precision point arithmetic for the slab cuts (single-precision
// builds keep the mesh in float).
struct CutVec {
    double x = 0, y = 0, z = 0;
};
inline CutVec cutVec(const Vec3& v) { return {double(v.x), double(v.y), double(v.z)}; }
inline CutVec operator+(const CutVec& a, const CutVec& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline CutVec operator-(const CutVec& a, const CutVec& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline CutVec operator*(double s, const CutVec& a) { return {s * a.x, s * a.y, s * a.z}; }
inline double cutDot(const CutVec& a, const CutVec& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline CutVec cutCross(const CutVec& a, const CutVec& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

}  // namespace

namespace {

// The area vector of the part of face f on one side of the plane x = iso
// (below: x < iso), x the points' distances along the direction: its points
// there and the points where its edges cross the plane, in face order, with
// triangles to the whole face's point average (OpenFOAM 13 cutPoly).
CutVec faceSideArea(const PolyMesh& mesh, label f, const std::vector<double>& pointX, double iso, bool below,
                    std::vector<CutVec>& poly) {
    const auto sz = [](label i) { return static_cast<std::size_t>(i); };
    const label n = mesh.faceSize(f);
    const label* fp = mesh.face(f);
    poly.clear();
    CutVec avg;
    for (label k = 0; k < n; ++k) avg = avg + cutVec(mesh.points[sz(fp[k])]);
    avg = (1.0 / double(n)) * avg;
    for (label k = 0; k < n; ++k) {
        const label a = fp[k], b = fp[(k + 1) % n];
        const double xa = pointX[sz(a)], xb = pointX[sz(b)];
        const bool ina = (xa < iso) == below, inb = (xb < iso) == below;
        const CutVec pa = cutVec(mesh.points[sz(a)]);
        if (ina) poly.push_back(pa);
        if (ina != inb) {
            const double t = (iso - xa) / (xb - xa);
            poly.push_back(pa + t * (cutVec(mesh.points[sz(b)]) - pa));
        }
    }
    CutVec area;
    for (std::size_t k = 0; k < poly.size(); ++k) {
        const CutVec& p0 = poly[k];
        const CutVec& p1 = poly[(k + 1) % poly.size()];
        area = area + 0.5 * cutCross(p1 - p0, avg - p0);
    }
    return area;
}

}  // namespace

CutLayerAverage13::CutLayerAverage13(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    const auto refuse = [&](const std::string& what) {
        io::refuse("functionObjects", dict.path() + ": cutLayerAverage " + what);
    };
    if (dict.found("cellZone")) {
        std::string zone;
        try {
            zone = dict.get<std::string>("cellZone");
        } catch (const std::exception&) {
            refuse("cellZone generators (cellZone all is supported)");
        }
        if (zone != "all") refuse("cellZone " + zone + " (cellZone all is supported)");
    }
    if (dict.found("distance")) refuse("along a distance field (direction is supported)");
    if (!dict.found("direction")) refuse("needs a direction");
    if (dict.getOrDefault<bool>("interpolate", false)) refuse("interpolate yes (the slab averages are supported)");
    const Vec3 d = dict.get<Vec3>("direction");
    const double m = std::sqrt(double(d.x) * d.x + double(d.y) * d.y + double(d.z) * d.z);
    if (!(m > 0)) refuse("direction of zero length");
    direction_ = Vec3{scalar(d.x / m), scalar(d.y / m), scalar(d.z / m)};
    nLayers_ = dict.get<label>("nPoints");
    if (nLayers_ < 1) refuse("nPoints below 1");
    nOptimiseIter_ = dict.getOrDefault<int>("nOptimiseIter", 2);
    fields_ = dict.get<std::vector<std::string>>("fields");
    axis_ = dict.getOrDefault<std::string>("axis", "default");
    if (axis_ != "default" && axis_ != "distance" && axis_ != "x" && axis_ != "y" && axis_ != "z" && axis_ != "xyz")
        refuse("axis " + axis_ + " (default, distance, x, y, z or xyz)");
    const std::string format = dict.get<std::string>("setFormat");
    if (format != "raw") refuse("setFormat " + format + " (raw is supported)");
}

double CutLayerAverage13::cutVolume(label c, double iso, bool below) const {
    const PolyMesh& mesh = host_.polyMesh();
    const auto sz = [](label i) { return static_cast<std::size_t>(i); };
    const std::vector<label>& faces = cellFaces_[sz(c)];
    // Pyramids from the face-centre average, as the cell volume itself.
    CutVec cP;
    for (label f : faces) cP = cP + cutVec(faceCentre_[sz(f)]);
    cP = (1.0 / double(faces.size())) * cP;
    const CutVec dir = cutVec(direction_);
    CutVec sumArea;  // outward area of the face parts on this side
    double vol3 = 0;
    bool cut = false;
    std::vector<CutVec> poly;
    for (label f : faces) {
        const double s = mesh.owner[sz(f)] == c ? 1.0 : -1.0;
        const label n = mesh.faceSize(f);
        const label* fp = mesh.face(f);
        label nIn = 0;
        for (label k = 0; k < n; ++k) nIn += (pointX_[sz(fp[k])] < iso) == below;
        if (nIn == 0) continue;
        Vec3 fc, fa;
        faceCentreAndArea(mesh, f, fc, fa);
        CutVec area;
        if (nIn == n) {
            area = cutVec(fa);
        } else {
            cut = true;
            area = faceSideArea(mesh, f, pointX_, iso, below, poly);
        }
        // Each face part keeps the whole face's centre as its pyramid base.
        vol3 += s * cutDot(area, cutVec(fc) - cP);
        sumArea = sumArea + s * area;
    }
    if (!cut) {
        // Not cut: the whole cell or none of it.
        const label p0 = mesh.face(faces.front())[0];
        return (pointX_[sz(p0)] < iso) == below ? cellVolume_[sz(c)] : 0.0;
    }
    // The cut surface closes the piece: its outward area is minus the sum
    // of the face parts', and it lies in the plane x = iso, so its centre's
    // component along the direction is iso.
    const CutVec capArea = -1.0 * sumArea;
    vol3 += iso * cutDot(capArea, dir) - cutDot(capArea, cP);
    return vol3 / 3;
}

std::vector<CutLayerAverage13::Weight> CutLayerAverage13::layerWeights(const std::vector<double>& plot,
                                                                       bool normalise) const {
    const auto sz = [](label i) { return static_cast<std::size_t>(i); };
    std::vector<Weight> w;
    const label nc = static_cast<label>(cellVolume_.size());
    for (label c = 0; c < nc; ++c) {
        const double lo = cellMinX_[sz(c)], hi = cellMaxX_[sz(c)];
        // The first slab whose upper bound reaches the cell.
        label l = static_cast<label>(std::lower_bound(plot.begin() + 1, plot.end(), lo) - (plot.begin() + 1));
        for (; l < nLayers_ && hi > plot[sz(l)]; ++l) {
            double v = cellVolume_[sz(c)];
            if (lo < plot[sz(l)]) v -= cutVolume(c, plot[sz(l)], true);
            if (hi > plot[sz(l + 1)]) v -= cutVolume(c, plot[sz(l + 1)], false);
            w.push_back({c, l, v});
        }
    }
    if (normalise) {
        std::vector<scalar> sum(sz(nLayers_), 0);
        for (const Weight& x : w) sum[sz(x.layer)] += scalar(x.value);
        parallel::sum(sum.data(), static_cast<int>(nLayers_));
        for (Weight& x : w) x.value /= double(sum[sz(x.layer)]) + std::numeric_limits<double>::min();
    }
    return w;
}

std::vector<double> CutLayerAverage13::apply(const std::vector<double>& cellValues) const {
    std::vector<scalar> l(static_cast<std::size_t>(nLayers_), 0);
    for (const Weight& x : weights_)
        l[static_cast<std::size_t>(x.layer)] += scalar(x.value * cellValues[static_cast<std::size_t>(x.cell)]);
    parallel::sum(l.data(), static_cast<int>(nLayers_));
    return std::vector<double>(l.begin(), l.end());
}

void CutLayerAverage13::calcWeights() {
    const PolyMesh& mesh = host_.polyMesh();
    const auto sz = [](label i) { return static_cast<std::size_t>(i); };
    const CutVec dir = cutVec(direction_);
    pointX_.resize(mesh.points.size());
    for (std::size_t p = 0; p < mesh.points.size(); ++p) pointX_[p] = cutDot(cutVec(mesh.points[p]), dir);
    cellFaces_.assign(sz(mesh.nCells), {});
    for (label f = 0; f < mesh.nFaces(); ++f) cellFaces_[sz(mesh.owner[sz(f)])].push_back(f);
    for (label f = 0; f < mesh.nInternalFaces(); ++f) cellFaces_[sz(mesh.neighbour[sz(f)])].push_back(f);
    const MeshGeometry g = computeGeometry(mesh);
    faceCentre_.resize(sz(mesh.nFaces()));
    for (label f = 0; f < mesh.nFaces(); ++f) {
        Vec3 a;
        faceCentreAndArea(mesh, f, faceCentre_[sz(f)], a);
    }
    cellVolume_.assign(g.cellVolumes.begin(), g.cellVolumes.end());
    cellCentre_ = g.cellCentres;
    cellMinX_.assign(sz(mesh.nCells), std::numeric_limits<double>::max());
    cellMaxX_.assign(sz(mesh.nCells), std::numeric_limits<double>::lowest());
    for (label c = 0; c < mesh.nCells; ++c)
        for (label f : cellFaces_[sz(c)])
            for (label k = 0; k < mesh.faceSize(f); ++k) {
                const double x = pointX_[sz(mesh.face(f)[k])];
                cellMinX_[sz(c)] = std::min(cellMinX_[sz(c)], x);
                cellMaxX_[sz(c)] = std::max(cellMaxX_[sz(c)], x);
            }
    double xMin = std::numeric_limits<double>::max(), xMax = std::numeric_limits<double>::lowest();
    for (double x : pointX_) {
        xMin = std::min(xMin, x);
        xMax = std::max(xMax, x);
    }
    xMin = double(parallel::min(scalar(xMin)));
    xMax = double(parallel::max(scalar(xMax)));
    const label nPlot = nLayers_ + 1;
    std::vector<double> plot(sz(nPlot));
    for (label i = 0; i < nPlot; ++i) plot[sz(i)] = xMin + double(i) / double(nPlot - 1) * (xMax - xMin);
    // Move the slab bounds so that each slab holds about the same count of
    // cells (each cell counted by its volume fraction in the slab).
    for (int it = 0; it < nOptimiseIter_; ++it) {
        const std::vector<Weight> w = layerWeights(plot, false);
        std::vector<scalar> count(sz(nLayers_), 0);
        for (const Weight& x : w) count[sz(x.layer)] += scalar(x.value / cellVolume_[sz(x.cell)]);
        parallel::sum(count.data(), static_cast<int>(nLayers_));
        std::vector<double> cum(sz(nPlot), 0.0);
        for (label i = 0; i < nPlot - 1; ++i) cum[sz(i + 1)] = cum[sz(i)] + double(count[sz(i)]);
        const double delta = cum.back() / double(nPlot - 1);
        const std::vector<double> old = plot;
        std::fill(plot.begin(), plot.end(), -1e300);
        plot.front() = xMin;
        label j = 1;
        for (label i = 0; i < nPlot - 1; ++i) {
            for (; j < nPlot && cum[sz(i + 1)] > double(j) * delta; ++j) {
                const double f = (double(j) * delta - cum[sz(i)]) / (cum[sz(i + 1)] - cum[sz(i)]);
                plot[sz(j)] = (1 - f) * old[sz(i)] + f * old[sz(i + 1)];
            }
        }
        plot.back() = xMax;
    }
    weights_ = layerWeights(plot, true);
    distance_.resize(sz(nLayers_));
    thickness_.resize(sz(nLayers_));
    for (label l = 0; l < nLayers_; ++l) {
        distance_[sz(l)] = (plot[sz(l)] + plot[sz(l + 1)]) / 2;
        thickness_[sz(l)] = plot[sz(l + 1)] - plot[sz(l)];
    }
    position_.assign(sz(nLayers_), Vec3{});
    std::vector<double> comp(cellCentre_.size());
    for (int k = 0; k < 3; ++k) {
        for (std::size_t c = 0; c < comp.size(); ++c)
            comp[c] = k == 0 ? cellCentre_[c].x : k == 1 ? cellCentre_[c].y : cellCentre_[c].z;
        const std::vector<double> l = apply(comp);
        for (label i = 0; i < nLayers_; ++i)
            (k == 0 ? position_[sz(i)].x : k == 1 ? position_[sz(i)].y : position_[sz(i)].z) = scalar(l[sz(i)]);
    }
    calculated_ = true;
}

void CutLayerAverage13::write() {
    if (!calculated_) calcWeights();
    std::vector<std::string> names;
    std::vector<std::vector<double>> cols;
    const auto add = [&](const std::string& name, const std::vector<double>& cell) {
        names.push_back(name);
        cols.push_back(apply(cell));
    };
    for (const std::string& f : fields_) {
        if (const fv::volScalarField* s = scalarField(f)) {
            const std::vector<scalar> v = s->internal().toHost();
            add(f, std::vector<double>(v.begin(), v.end()));
        } else if (const fv::volVectorField* vf = vectorField(f)) {
            const std::vector<Vec3> v = vf->internal().toHost();
            const char* cn[] = {"_x", "_y", "_z"};
            for (int k = 0; k < 3; ++k) {
                std::vector<double> x(v.size());
                for (std::size_t c = 0; c < v.size(); ++c) x[c] = k == 0 ? v[c].x : k == 1 ? v[c].y : v[c].z;
                add(f + cn[k], x);
            }
        } else if (const auto it = host_.functionObjectDeviceSymmTensors.find(f);
                   it != host_.functionObjectDeviceSymmTensors.end()) {
            const std::vector<Vec3> d = it->second.diag->internal().toHost();
            const std::vector<Vec3> o = it->second.off->internal().toHost();
            const char* cn[] = {"_xx", "_xy", "_xz", "_yy", "_yz", "_zz"};
            for (int k = 0; k < 6; ++k) {
                std::vector<double> x(d.size());
                for (std::size_t c = 0; c < d.size(); ++c) {
                    switch (k) {
                        case 0:
                            x[c] = d[c].x;
                            break;
                        case 1:
                            x[c] = o[c].x;
                            break;
                        case 2:
                            x[c] = o[c].y;
                            break;
                        case 3:
                            x[c] = d[c].y;
                            break;
                        case 4:
                            x[c] = o[c].z;
                            break;
                        default:
                            x[c] = d[c].z;
                            break;
                    }
                }
                add(f + cn[k], x);
            }
        } else if (log_) {
            host_.log() << "    functionObjects::cutLayerAverage " << name_ << " cannot find required object " << f
                        << "\n";
        }
    }
    if (!parallel::master() || nLayers_ == 0) return;
    // Columns of OpenFOAM 13's raw graph for each axis.
    std::vector<std::string> head;
    std::vector<const std::vector<double>*> data;
    std::vector<double> px(static_cast<std::size_t>(nLayers_)), py(static_cast<std::size_t>(nLayers_)),
        pz(static_cast<std::size_t>(nLayers_));
    for (label i = 0; i < nLayers_; ++i) {
        px[static_cast<std::size_t>(i)] = position_[static_cast<std::size_t>(i)].x;
        py[static_cast<std::size_t>(i)] = position_[static_cast<std::size_t>(i)].y;
        pz[static_cast<std::size_t>(i)] = position_[static_cast<std::size_t>(i)].z;
    }
    const bool positions = axis_ == "default" || axis_ == "xyz";
    if (axis_ == "default" || axis_ == "distance") {
        head.push_back("distance");
        data.push_back(&distance_);
    }
    if (positions || axis_ == "x") head.push_back("x"), data.push_back(&px);
    if (positions || axis_ == "y") head.push_back("y"), data.push_back(&py);
    if (positions || axis_ == "z") head.push_back("z"), data.push_back(&pz);
    if (axis_ == "default" || axis_ == "distance") {
        head.push_back("thickness");
        data.push_back(&thickness_);
    }
    for (std::size_t i = 0; i < names.size(); ++i) {
        head.push_back(names[i]);
        data.push_back(&cols[i]);
    }
    const std::filesystem::path dir = std::filesystem::path(host_.postProcessingDir()) / name_ / host_.timeName();
    std::error_code ec;
    std::filesystem::create_directories(dir, ec);
    std::ofstream os(dir / "cutLayerAverage.xy");
    const int prec = std::max(1, host_.caseRef().control().writePrecision);
    const int w = prec + 7;
    for (std::size_t k = 0; k < head.size(); ++k) {
        if (k == 0)
            os << '#' << foundationColumnName(head[k], w - 1);
        else
            os << ' ' << foundationColumnName(head[k], w);
    }
    os << '\n' << std::setprecision(prec);
    for (label i = 0; i < nLayers_; ++i) {
        for (std::size_t k = 0; k < data.size(); ++k) {
            if (k) os << ' ';
            os << std::setw(w) << (*data[k])[static_cast<std::size_t>(i)];
        }
        os << '\n';
    }
}

// ---------------------------------------------------- patchCutLayerAverage

namespace {

// OpenFOAM 13's raw graph columns: distance, the positions, thickness, then
// the fields, each of width precision + 7.
void writeLayerGraph(const Host& host, const std::string& name, const std::string& file, const std::string& axis,
                     const std::vector<double>& distance, const std::vector<double>& thickness,
                     const std::vector<Vec3>& position, const std::vector<std::string>& names,
                     const std::vector<std::vector<double>>& cols) {
    const std::size_t n = distance.size();
    std::vector<std::string> head;
    std::vector<const std::vector<double>*> data;
    std::vector<double> px(n), py(n), pz(n);
    for (std::size_t i = 0; i < n; ++i) {
        px[i] = position[i].x;
        py[i] = position[i].y;
        pz[i] = position[i].z;
    }
    const bool positions = axis == "default" || axis == "xyz";
    if (axis == "default" || axis == "distance") head.push_back("distance"), data.push_back(&distance);
    if (positions || axis == "x") head.push_back("x"), data.push_back(&px);
    if (positions || axis == "y") head.push_back("y"), data.push_back(&py);
    if (positions || axis == "z") head.push_back("z"), data.push_back(&pz);
    if (axis == "default" || axis == "distance") head.push_back("thickness"), data.push_back(&thickness);
    for (std::size_t i = 0; i < names.size(); ++i) head.push_back(names[i]), data.push_back(&cols[i]);
    const std::filesystem::path dir = std::filesystem::path(host.postProcessingDir()) / name / host.timeName();
    std::error_code ec;
    std::filesystem::create_directories(dir, ec);
    std::ofstream os(dir / file);
    const int prec = std::max(1, host.caseRef().control().writePrecision);
    const int w = prec + 7;
    for (std::size_t k = 0; k < head.size(); ++k) {
        if (k == 0)
            os << '#' << std::setw(w - 1) << head[k];
        else
            os << ' ' << std::setw(w) << head[k];
    }
    os << '\n' << std::setprecision(prec);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t k = 0; k < data.size(); ++k) {
            if (k) os << ' ';
            os << std::setw(w) << (*data[k])[i];
        }
        os << '\n';
    }
}

}  // namespace

PatchCutLayerAverage13::PatchCutLayerAverage13(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    const auto refuse = [&](const std::string& what) {
        io::refuse("functionObjects", dict.path() + ": patchCutLayerAverage " + what);
    };
    patchName_ = dict.get<std::string>("patch");
    patchi_ = host.context().patchIndex(patchName_);
    if (patchi_ < 0) refuse("patch " + patchName_ + " is not in the mesh");
    if (dict.found("distance")) refuse("along a distance field (direction is supported)");
    if (!dict.found("direction")) refuse("needs a direction");
    if (dict.getOrDefault<bool>("interpolate", false)) refuse("interpolate yes (the slab averages are supported)");
    const Vec3 d = dict.get<Vec3>("direction");
    const double m = std::sqrt(double(d.x) * d.x + double(d.y) * d.y + double(d.z) * d.z);
    if (!(m > 0)) refuse("direction of zero length");
    direction_ = Vec3{scalar(d.x / m), scalar(d.y / m), scalar(d.z / m)};
    nLayers_ = dict.get<label>("nPoints");
    if (nLayers_ < 2) refuse("nPoints below 2");
    nOptimiseIter_ = dict.getOrDefault<int>("nOptimiseIter", 2);
    fields_ = dict.get<std::vector<std::string>>("fields");
    axis_ = dict.getOrDefault<std::string>("axis", "default");
    if (axis_ != "default" && axis_ != "distance" && axis_ != "x" && axis_ != "y" && axis_ != "z" && axis_ != "xyz")
        refuse("axis " + axis_ + " (default, distance, x, y, z or xyz)");
    const std::string format = dict.get<std::string>("setFormat");
    if (format != "raw") refuse("setFormat " + format + " (raw is supported)");
}

std::vector<PatchCutLayerAverage13::Weight> PatchCutLayerAverage13::layerWeights(const std::vector<double>& plot,
                                                                                 bool normalise) const {
    const auto sz = [](label i) { return static_cast<std::size_t>(i); };
    const PolyMesh& mesh = host_.polyMesh();
    const label start = mesh.patches[sz(patchi_)].start;
    std::vector<Weight> w;
    std::vector<CutVec> poly;
    const auto cutPart = [&](label k, double iso, bool below) {
        const CutVec a = faceSideArea(mesh, start + k, pointX_, iso, below, poly);
        return cutDot(a, cutVec(faceNormal_[sz(k)]));
    };
    label l0 = 0;
    for (label k : faceOrder_) {
        const double lo = faceMinX_[sz(k)], hi = faceMaxX_[sz(k)];
        while (lo > plot[sz(l0 + 1)]) ++l0;
        for (label l = l0; hi > plot[sz(l)]; ++l) {
            double v = faceArea_[sz(k)];
            if (lo < plot[sz(l)]) v -= cutPart(k, plot[sz(l)], true);
            if (hi > plot[sz(l + 1)]) v -= cutPart(k, plot[sz(l + 1)], false);
            w.push_back({k, l, v});
        }
    }
    if (normalise) {
        std::vector<scalar> sum(sz(nLayers_), 0);
        for (const Weight& x : w) sum[sz(x.layer)] += scalar(x.value);
        parallel::sum(sum.data(), static_cast<int>(nLayers_));
        for (Weight& x : w) x.value /= double(sum[sz(x.layer)]) + std::numeric_limits<double>::min();
    }
    return w;
}

std::vector<double> PatchCutLayerAverage13::apply(const std::vector<double>& faceValues) const {
    std::vector<scalar> l(static_cast<std::size_t>(nLayers_), 0);
    for (const Weight& x : weights_)
        l[static_cast<std::size_t>(x.layer)] += scalar(x.value * faceValues[static_cast<std::size_t>(x.face)]);
    parallel::sum(l.data(), static_cast<int>(nLayers_));
    return std::vector<double>(l.begin(), l.end());
}

void PatchCutLayerAverage13::calcWeights() {
    const PolyMesh& mesh = host_.polyMesh();
    const auto sz = [](label i) { return static_cast<std::size_t>(i); };
    const CutVec dir = cutVec(direction_);
    const Patch& pp = mesh.patches[sz(patchi_)];
    pointX_.resize(mesh.points.size());
    for (std::size_t p = 0; p < mesh.points.size(); ++p) pointX_[p] = cutDot(cutVec(mesh.points[p]), dir);
    const std::size_t nf = sz(pp.size);
    faceMinX_.assign(nf, std::numeric_limits<double>::max());
    faceMaxX_.assign(nf, std::numeric_limits<double>::lowest());
    faceArea_.resize(nf);
    faceNormal_.resize(nf);
    faceCentre_.resize(nf);
    double xMin = std::numeric_limits<double>::max(), xMax = std::numeric_limits<double>::lowest();
    for (label k = 0; k < pp.size; ++k) {
        const label f = pp.start + k;
        Vec3 fa;
        faceCentreAndArea(mesh, f, faceCentre_[sz(k)], fa);
        const double a = std::sqrt(double(fa.x) * fa.x + double(fa.y) * fa.y + double(fa.z) * fa.z);
        faceArea_[sz(k)] = a;
        faceNormal_[sz(k)] = Vec3{scalar(fa.x / a), scalar(fa.y / a), scalar(fa.z / a)};
        for (label j = 0; j < mesh.faceSize(f); ++j) {
            const double x = pointX_[sz(mesh.face(f)[j])];
            faceMinX_[sz(k)] = std::min(faceMinX_[sz(k)], x);
            faceMaxX_[sz(k)] = std::max(faceMaxX_[sz(k)], x);
        }
        xMin = std::min(xMin, faceMinX_[sz(k)]);
        xMax = std::max(xMax, faceMaxX_[sz(k)]);
    }
    faceOrder_.resize(nf);
    for (std::size_t k = 0; k < nf; ++k) faceOrder_[k] = static_cast<label>(k);
    std::stable_sort(faceOrder_.begin(), faceOrder_.end(),
                     [&](label a, label b) { return faceMinX_[sz(a)] < faceMinX_[sz(b)]; });
    xMin = double(parallel::min(scalar(xMin)));
    xMax = double(parallel::max(scalar(xMax)));
    const label nPlot = nLayers_ + 1;
    std::vector<double> plot(sz(nPlot));
    for (label i = 0; i < nPlot; ++i) plot[sz(i)] = xMin + double(i) / double(nPlot - 1) * (xMax - xMin);
    // Move the slab bounds so that each slab holds about the same count of
    // faces (each counted by its area fraction in the slab).
    for (int it = 0; it < nOptimiseIter_; ++it) {
        const std::vector<Weight> w = layerWeights(plot, false);
        std::vector<scalar> count(sz(nLayers_), 0);
        for (const Weight& x : w) count[sz(x.layer)] += scalar(x.value / faceArea_[sz(x.face)]);
        parallel::sum(count.data(), static_cast<int>(nLayers_));
        std::vector<double> cum(sz(nPlot), 0.0);
        for (label i = 0; i < nPlot - 1; ++i) cum[sz(i + 1)] = cum[sz(i)] + double(count[sz(i)]);
        const double delta = cum.back() / double(nPlot - 1);
        const std::vector<double> old = plot;
        std::fill(plot.begin(), plot.end(), -1e300);
        plot.front() = xMin;
        label j = 1;
        for (label i = 0; i < nPlot - 1; ++i) {
            for (; j < nPlot && cum[sz(i + 1)] > double(j) * delta; ++j) {
                const double f = (double(j) * delta - cum[sz(i)]) / (cum[sz(i + 1)] - cum[sz(i)]);
                plot[sz(j)] = (1 - f) * old[sz(i)] + f * old[sz(i + 1)];
            }
        }
        plot.back() = xMax;
    }
    weights_ = layerWeights(plot, true);
    distance_.resize(sz(nLayers_));
    thickness_.resize(sz(nLayers_));
    for (label l = 0; l < nLayers_; ++l) {
        distance_[sz(l)] = (plot[sz(l)] + plot[sz(l + 1)]) / 2;
        thickness_[sz(l)] = plot[sz(l + 1)] - plot[sz(l)];
    }
    position_.assign(sz(nLayers_), Vec3{});
    std::vector<double> comp(nf);
    for (int k = 0; k < 3; ++k) {
        for (std::size_t c = 0; c < nf; ++c)
            comp[c] = k == 0 ? faceCentre_[c].x : k == 1 ? faceCentre_[c].y : faceCentre_[c].z;
        const std::vector<double> l = apply(comp);
        for (label i = 0; i < nLayers_; ++i)
            (k == 0 ? position_[sz(i)].x : k == 1 ? position_[sz(i)].y : position_[sz(i)].z) = scalar(l[sz(i)]);
    }
    calculated_ = true;
}

void PatchCutLayerAverage13::write() {
    if (!calculated_) calcWeights();
    const fv::FvContext& ctx = host_.context();
    const label b0 = ctx.patches()[static_cast<std::size_t>(patchi_)].start - ctx.nInternalFaces();
    const std::size_t nf = faceArea_.size();
    std::vector<std::string> names;
    std::vector<std::vector<double>> cols;
    for (const std::string& f : fields_) {
        if (const fv::volScalarField* s = scalarField(f)) {
            const std::vector<scalar> v = s->boundaryToHost();
            std::vector<double> x(nf);
            for (std::size_t k = 0; k < nf; ++k) x[k] = v[static_cast<std::size_t>(b0) + k];
            names.push_back(f);
            cols.push_back(apply(x));
        } else if (const fv::volVectorField* vf = vectorField(f)) {
            const std::vector<Vec3> v = vf->boundaryToHost();
            const char* cn[] = {"_x", "_y", "_z"};
            for (int c = 0; c < 3; ++c) {
                std::vector<double> x(nf);
                for (std::size_t k = 0; k < nf; ++k) {
                    const Vec3& u = v[static_cast<std::size_t>(b0) + k];
                    x[k] = c == 0 ? u.x : c == 1 ? u.y : u.z;
                }
                names.push_back(f + cn[c]);
                cols.push_back(apply(x));
            }
        } else if (log_) {
            host_.log() << "    functionObjects::patchCutLayerAverage " << name_ << " cannot find required object " << f
                        << "\n";
        }
    }
    if (!parallel::master() || nLayers_ == 0) return;
    writeLayerGraph(host_, name_, "patchCutLayerAverage.xy", axis_, distance_, thickness_, position_, names, cols);
}

}  // namespace vela::functionObjects
