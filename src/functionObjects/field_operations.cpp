// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Field operations (mag, magSqr, components, add, subtract, grad, div,
// Lambda2, writeCellCentres, writeCellVolumes) and volFieldValue, as
// OpenFOAM v1912 (matched black-box, see docs/function-objects.md).

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <limits>
#include <map>
#include <numeric>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <type_traits>

#include "types.hpp"
#include "vela/core/exec.hpp"
#include "vela/core/foam_eigen.hpp"
#include "vela/functionObjects/local_consistency.hpp"
#include "vela/fv/fvc.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/writer.hpp"
#include "vela/mesh/poly_mesh.hpp"
#include "vela/models/des.hpp"
#include "vela/models/les.hpp"
#include "vela/models/ras.hpp"
#include "vela/parallel/comm.hpp"
#include "vela/solvers/case_fields.hpp"
#include "vela/thermo/fluid_thermo.hpp"

namespace vela::functionObjects {
// OpenFOAM 13/14's protected division of the coefficient of variation: a/b
// unless that overflows, else +-max/10 (the sign of zero counts as +).
inline double foundationProtectedDivide(double a, double b) {
    const double vGreat = std::numeric_limits<double>::max() / 10;
    if (std::abs(a) / vGreat < std::abs(b)) return a / b;
    return (a >= 0 ? 1.0 : -1.0) * (b >= 0 ? 1.0 : -1.0) * vGreat;
}


namespace {

// The field is the host's flux (a standalone postProcess may have none).
bool isFlux(const Host& host, const std::string& name) { return host.hasPhi() && name == host.phi().name(); }

}  // namespace

namespace {

io::DimensionSet times(const io::DimensionSet& a, const io::DimensionSet& b) {
    io::DimensionSet d;
    for (std::size_t i = 0; i < d.exponents.size(); ++i) d.exponents[i] = a.exponents[i] + b.exponents[i];
    return d;
}

io::DimensionSet perLength(const io::DimensionSet& a, double power) {
    io::DimensionSet d = a;
    d.exponents[1] -= power;
    return d;
}

// The middle eigenvalue of a general tensor as OpenFOAM v1912's
// eigenValues(tensor) finds it.
VELA_HD scalar tensorMiddleEigenvalue(const scalar t[3][3]) {
    scalar l[3];
    foamEigen::eigenValues(t, l);
    return l[1];
}

// flowType (|D| - |W|) / (|D| + |W| + SMALL) of D = symm(G), W = skew(G), and the Lamb vector (curl U) ^ U, from G =
// grad U.
void flowType(label n, const Tensor* G, scalar* out) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const Tensor g = G[i];
            const scalar sxy = scalar(0.5) * (g.xy + g.yx), sxz = scalar(0.5) * (g.xz + g.zx),
                         syz = scalar(0.5) * (g.yz + g.zy);
            const scalar wxy = scalar(0.5) * (g.xy - g.yx), wxz = scalar(0.5) * (g.xz - g.zx),
                         wyz = scalar(0.5) * (g.yz - g.zy);
            // OpenFOAM's magSqr(symmTensor) and magSqr(tensor) term order.
            const scalar mD =
                sqrt(g.xx * g.xx + 2 * (sxy * sxy) + 2 * (sxz * sxz) + g.yy * g.yy + 2 * (syz * syz) + g.zz * g.zz);
            const scalar mW = sqrt(wxy * wxy + wxz * wxz + wxy * wxy + wyz * wyz + wxz * wxz + wyz * wyz);
            // SMALL: 1e-15 in double, 1e-6 in single precision.
            const scalar small = sizeof(scalar) == 8 ? scalar(1.0e-15) : scalar(1.0e-6);
            out[i] = (mD - mW) / (mD + mW + small);
        });
}

// OpenFOAM 14's flowType: -(D && D^T)/max(|D|^2, rootVSmall) of D = dev(grad U), from 1 (rotation) to -1 (pure
// shear deformation), and |D|^2 itself (magSqrDevGradU).
void flowType14(label n, const Tensor* G, scalar* out, scalar* magSqrD) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const Tensor g = G[i];
            const scalar t = (g.xx + g.yy + g.zz) * (scalar(1) / scalar(3));
            const scalar xx = g.xx - t, yy = g.yy - t, zz = g.zz - t;
            const scalar dd = xx * xx + g.xy * g.yx + g.xz * g.zx + g.yx * g.xy + yy * yy + g.yz * g.zy + g.zx * g.xz +
                              g.zy * g.yz + zz * zz;
            const scalar m2 = xx * xx + g.xy * g.xy + g.xz * g.xz + g.yx * g.yx + yy * yy + g.yz * g.yz +
                              g.zx * g.zx + g.zy * g.zy + zz * zz;
            const scalar rootVSmall = sizeof(scalar) == 8 ? scalar(1.0e-150) : scalar(3.16227766e-19);
            out[i] = -dd / (m2 > rootVSmall ? m2 : rootVSmall);
            magSqrD[i] = m2;
        });
}

void lambVector(label n, const Tensor* G, const Vec3* U, Vec3* out) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const Tensor g = G[i];
            const Vec3 w(g.yz - g.zy, g.zx - g.xz, g.xy - g.yx);
            out[i] = cross(w, U[i]);
        });
}

void addScalar(label n, const scalar* a, scalar* out) {
    parallel_for(n, VELA_LAMBDA(label i) { out[i] += a[i]; });
}

// out *= a, or out /= a.
void scaleScalar(label n, const scalar* a, bool divide, scalar* out) {
    parallel_for(n, VELA_LAMBDA(label i) { out[i] = divide ? out[i] / a[i] : out[i] * a[i]; });
}

void peclet(label n, const scalar* phi, const scalar* magSf, const scalar* delta, const scalar* nuEff, scalar* Pe) {
    parallel_for(
        n, VELA_LAMBDA(label f) {
            const scalar d = magSf[f] * nuEff[f] * delta[f];
            Pe[f] = d > 0 ? (phi[f] < 0 ? -phi[f] : phi[f]) / d : scalar(0);
        });
}

void machNo(label n, thermo::ThermoProperties props, const Vec3* U, const scalar* p, const scalar* T, const scalar* psi,
            scalar* out) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const scalar c2 = props.gamma(p[i], T[i]) / psi[i];
            out[i] = mag(U[i]) / sqrt(c2);
        });
}

// rho U, rho per element or (null) the constant rr.
void rhoTimesU(label n, const scalar* rho, scalar rr, const Vec3* U, Vec3* out) {
    parallel_for(n, VELA_LAMBDA(label i) { out[i] = (rho ? rho[i] : rr) * U[i]; });
}

// p + 0.5 rho |U|^2 with rho per element; rr (p + 0.5 |U|^2) without.
void totalPressure(label n, const scalar* rho, scalar rr, const scalar* p, const Vec3* U, scalar* out) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            out[i] = rho ? p[i] + scalar(0.5) * rho[i] * magSqr(U[i]) : rr * (p[i] + scalar(0.5) * magSqr(U[i]));
        });
}

// v1912: -(middle eigenvalue) of S&S + W&W; v2412: +(middle eigenvalue)
// of symm(S&S + W&W), with the symmTensor eigenvalue roots.
void lambda2(label n, const Tensor* G, bool v2412, scalar* out) {
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const Tensor g = G[i];
            // S = symm(G), W = skew(G); M = S&S + W&W (symmetric).
            const scalar s[3][3] = {{g.xx, scalar(0.5) * (g.xy + g.yx), scalar(0.5) * (g.xz + g.zx)},
                                    {scalar(0.5) * (g.xy + g.yx), g.yy, scalar(0.5) * (g.yz + g.zy)},
                                    {scalar(0.5) * (g.xz + g.zx), scalar(0.5) * (g.yz + g.zy), g.zz}};
            const scalar w[3][3] = {{0, scalar(0.5) * (g.xy - g.yx), scalar(0.5) * (g.xz - g.zx)},
                                    {scalar(0.5) * (g.yx - g.xy), 0, scalar(0.5) * (g.yz - g.zy)},
                                    {scalar(0.5) * (g.zx - g.xz), scalar(0.5) * (g.zy - g.yz), 0}};
            // (S & S) + (W & W), each product summed over c in order.
            scalar m[3][3];
            for (int a = 0; a < 3; ++a) {
                for (int b = 0; b < 3; ++b) {
                    const scalar ss = s[a][0] * s[0][b] + s[a][1] * s[1][b] + s[a][2] * s[2][b];
                    const scalar ww = w[a][0] * w[0][b] + w[a][1] * w[1][b] + w[a][2] * w[2][b];
                    m[a][b] = ss + ww;
                }
            }
            if (v2412) {
                scalar ms[3][3], l[3];
                for (int a = 0; a < 3; ++a)
                    for (int b = 0; b < 3; ++b) ms[a][b] = scalar(0.5) * (m[a][b] + m[b][a]);
                // (eigenValues(symmTensor): the diagonal below ROOTSMALL 3e-8)
                foamEigen::eigenValuesSymm2412(ms, l);
                out[i] = l[1];
            } else {
                out[i] = -tensorMiddleEigenvalue(m);
            }
        });
}

void magScalar(label n, const scalar* a, bool sq, scalar* o) {
    parallel_for(n, VELA_LAMBDA(label i) { o[i] = sq ? a[i] * a[i] : (a[i] < 0 ? -a[i] : a[i]); });
}

void magVector(label n, const Vec3* a, bool sq, scalar* o) {
    parallel_for(n, VELA_LAMBDA(label i) { o[i] = sq ? magSqr(a[i]) : mag(a[i]); });
}

void component(label n, const Vec3* a, int c, scalar* o) {
    parallel_for(n, VELA_LAMBDA(label i) { o[i] = c == 0 ? a[i].x : (c == 1 ? a[i].y : a[i].z); });
}

void component(label n, const SymmTensor* a, int c, scalar* o) {
    parallel_for(n, VELA_LAMBDA(label i) { o[i] = a[i][c]; });
}

// o = a (first) or o + w a.
template <class T>
void accumulate(label n, const T* a, scalar w, bool first, T* o) {
    parallel_for(n, VELA_LAMBDA(label i) { o[i] = first ? a[i] : o[i] + w * a[i]; });
}

// Boundary values from the owner cells (extrapolatedCalculated).
void ownerValues(const FvMeshView m, label nInt, label nb, const scalar* c, scalar* b) {
    parallel_for(nb, VELA_LAMBDA(label i) { b[i] = c[m.owner[nInt + i]]; });
}
void ownerValues(const FvMeshView m, label nInt, label nb, const Vec3* c, Vec3* b) {
    parallel_for(nb, VELA_LAMBDA(label i) { b[i] = c[m.owner[nInt + i]]; });
}

// fvc::grad of a face field (gaussGrad::gradf): the sum of Sf ssf over
// each cell's faces (outward), divided by the cell volume.
void gradOfFaceField(const FvMeshView m, const scalar* ssf, Vec3* g) {
    parallel_for(
        m.nCells, VELA_LAMBDA(label c) {
            Vec3 sum{0, 0, 0};
            for (label k = m.cellFaceOffsets[c]; k < m.cellFaceOffsets[c + 1]; ++k) {
                const label f = m.cellFaces[k];
                const scalar w = m.owner[f] == c ? ssf[f] : -ssf[f];
                sum = sum + w * m.Sf[f];
            }
            g[c] = sum / m.V[c];
        });
}

// OpenFOAM Foundation's cylindrical function object: R = (r^, (a x r)^, a)
// rows at each point (r the radial part of the direction from the origin),
// o = R.v, or R^T.v back to Cartesian.
VELA_HD inline Vec3 unit(const Vec3& x) {
    const scalar l = mag(x);
    return l > 0 ? x / l : Vec3{0, 0, 0};
}

void cylindricalKernel(label n, const Vec3* pts, const Vec3* v, Vec3 origin, Vec3 axis, bool toCartesian, Vec3* o) {
    const scalar ma = mag(axis);
    const Vec3 a = ma > 0 ? axis / ma : axis;
    parallel_for(
        n, VELA_LAMBDA(label i) {
            const Vec3 dir = unit(pts[i] - origin);
            const Vec3 r = unit(dir - a * dot(dir, a));
            const Vec3 t = unit(cross(a, r));
            const Vec3 x = v[i];
            o[i] = toCartesian ? r * x.x + t * x.y + a * x.z : Vec3{dot(r, x), dot(t, x), dot(a, x)};
        });
}

void centres(const FvMeshView m, label nInt, label nb, Vec3* C, Vec3* Cb, scalar* V) {
    if (C) {
        parallel_for(m.nCells, VELA_LAMBDA(label i) { C[i] = m.C[i]; });
        parallel_for(nb, VELA_LAMBDA(label i) { Cb[i] = m.Cf[nInt + i]; });
    }
    if (V) {
        parallel_for(m.nCells, VELA_LAMBDA(label i) { V[i] = m.V[i]; });
    }
}

// A tensor field for writing (volTensorField, components xx xy xz yx yy yz
// zx zy zz), with the patch types of a new scalar field of the same name.
io::FieldData tensorFieldData(const fv::VolField<Tensor>& f, const io::DimensionSet& dims,
                              const std::string& patchType) {
    const fv::FvContext& ctx = f.context();
    const fv::volScalarField shape(ctx, f.name(), scalar(0), "calculated");
    io::FieldData out = solvers::toFieldData(shape, dims, patchType);
    out.className = "volTensorField";
    out.nComponents = 9;
    out.internal.clear();
    for (const Tensor& t : f.internalToHost()) {
        for (int k = 0; k < 9; ++k) out.internal.push_back(static_cast<double>(t[k]));
    }
    const std::vector<Tensor> b = f.boundaryToHost();
    const auto& patches = ctx.patches();
    for (std::size_t i = 0; i < patches.size(); ++i) {
        io::PatchFieldData& pd = out.patches[i];
        if (!pd.hasValue) continue;
        pd.value.clear();
        for (label k = 0; k < patches[i].size; ++k) {
            const Tensor& t = b[static_cast<std::size_t>(patches[i].start - ctx.nInternalFaces() + k)];
            for (int c = 0; c < 9; ++c) pd.value.push_back(static_cast<double>(t[c]));
        }
    }
    return out;
}

}  // namespace

// ============================================================== field operations

FieldOperation::FieldOperation(Host& host, std::string name, const io::Dictionary& dict, Kind kind)
    : FunctionObject(host, std::move(name), dict), kind_(kind) {
    static const char* names[] = {"mag",
                                  "magSqr",
                                  "components",
                                  "add",
                                  "subtract",
                                  "grad",
                                  "div",
                                  "Lambda2",
                                  "writeCellCentres",
                                  "writeCellVolumes",
                                  "flowType",
                                  "lambVector",
                                  "MachNo",
                                  "derivedFields",
                                  "cylindrical",
                                  "log",
                                  "pow",
                                  "scale"};
    type_ = names[static_cast<int>(kind)];
    // v2412 renamed lambVector LambVector (the type names the result).
    if (kind == Kind::lambVector && dict.getOrDefault<std::string>("type", type_) == "LambVector") type_ = "LambVector";
    switch (kind) {
        case Kind::mag:
        case Kind::magSqr:
        case Kind::components:
        case Kind::grad:
        case Kind::div:
            fields_ = {dict.get<std::string>("field")};
            resultName_ = dict.getOrDefault<std::string>(
                "result", kind == Kind::components ? fields_[0] : type_ + "(" + fields_[0] + ")");
            break;
        case Kind::add:
        case Kind::subtract: {
            fields_ = dict.get<std::vector<std::string>>("fields");
            if (fields_.size() < 2) throw std::runtime_error(dict.path() + ": fields needs at least two fields");
            std::string def = type_ + "(";
            for (std::size_t i = 0; i < fields_.size(); ++i) def += (i ? "," : "") + fields_[i];
            resultName_ = dict.getOrDefault<std::string>("result", def + ")");
            break;
        }
        case Kind::Lambda2:
        case Kind::flowType:
        case Kind::lambVector:
            fields_ = {dict.getOrDefault<std::string>("field", host.U().name())};
            // (OpenFOAM 14's flowType is no field expression: its result is named after the function)
            resultName_ = dict.getOrDefault<std::string>(
                "result", kind == Kind::flowType && io::foundationVersion() >= 14 ? name_ : type_);
            if (fields_[0] != host.U().name()) {
                throw std::runtime_error(dict.path() + ": " + type_ + " of " + fields_[0] +
                                         " (only the velocity here)");
            }
            break;
        case Kind::MachNo:
            fields_ = {dict.getOrDefault<std::string>("U", host.U().name())};
            resultName_ = dict.getOrDefault<std::string>("result", "Ma");
            if (!host.thermo()) {
                io::refuse("functionObjects",
                           dict.path() + ": MachNo needs a compressible solver (thermophysical model)");
            }
            if (fields_[0] != host.U().name()) {
                throw std::runtime_error(dict.path() + ": MachNo of " + fields_[0] + " (only the velocity here)");
            }
            break;
        case Kind::derivedFields:
            rhoRef_ = dict.getOrDefault<double>("rhoRef", 1.0);
            for (const std::string& d : dict.get<std::vector<std::string>>("derived")) {
                if (d == "rhoU" || d == "pTotal") {
                    if (std::find(fields_.begin(), fields_.end(), d) == fields_.end()) fields_.push_back(d);
                } else if (d != "none") {
                    io::notices().ignored(dict.sourceName(), "functions/" + name_ + "/derived/" + d,
                                          "derivedFields: unknown derived field " + d + " (rhoU, pTotal)");
                }
            }
            break;
        case Kind::cellCentres:
        case Kind::cellVolumes:
            break;
        case Kind::scale:
            // OpenFOAM 13/14: the field times a constant `scale`, any dimensions (scalar fields here).
            fields_ = {dict.get<std::string>("field")};
            resultName_ = dict.getOrDefault<std::string>("result", "scale(" + fields_[0] + ")");
            checkDimensions_ = false;
            scale_ = dict.get<double>("scale");
            offset_ = 0.0;
            n_ = 1.0;
            break;
        case Kind::log:
        case Kind::pow:
            fields_ = {dict.get<std::string>("field")};
            resultName_ = dict.getOrDefault<std::string>("result", type_ + "(" + fields_[0] + ")");
            checkDimensions_ = dict.getOrDefault<bool>("checkDimensions", true);
            scale_ = dict.getOrDefault<double>("scale", 1.0);
            offset_ = dict.getOrDefault<double>("offset", 0.0);
            if (kind == Kind::log) {
                // (OpenFOAM: SMALL, and no less than it)
                clip_ = dict.getOrDefault<double>("clip", 1e-15);
                if (clip_ < 1e-15) throw std::runtime_error(dict.path() + ": clip must be at least 1e-15");
            } else {
                n_ = dict.get<double>("n");
            }
            if (!io::foundationDialect() && !dict.found("result")) {
                // ESI's log and pow pass their type as the field name and
                // never set a result name, so the field keeps the name of
                // its expression, numbers in the stream's default form
                // (every release from v2006).
                auto g = [](double x) {
                    std::ostringstream o;
                    o << x;
                    return o.str();
                };
                const std::string body = kind == Kind::log
                                             ? "log(max(" + fields_[0] + "," + g(clip_) + "))"
                                             : "pow(" + fields_[0] + "," + g(n_) + ")";
                resultName_ = "((" + g(scale_) + "*" + body + ")+" + g(offset_) + ")";
            }
            break;
        case Kind::cylindrical:
            fields_ = {dict.get<std::string>("field")};
            origin_ = dict.get<Vec3>("origin");
            axis_ = dict.get<Vec3>("axis");
            toCartesian_ = dict.getOrDefault<bool>("toCartesian", false);
            resultName_ = dict.getOrDefault<std::string>(
                "result", std::string(toCartesian_ ? "cartesian" : "cylindrical") + "(" + fields_[0] + ")");
            break;
    }
    if (kind == Kind::div && !isFlux(host, fields_[0])) {
        // v1912 div: the flux, or a volVectorField with the divSchemes entry
        // div(<field>) (Gauss linear: Sf & the linear face values). The
        // field may come from an earlier function object, so it is looked
        // up when the function object runs.
        const std::string key = "div(" + fields_[0] + ")";
        const fv::DivScheme ds = host.schemes().div(key);
        if (ds.bounded || ds.interp.kind != fv::Interp::linear || ds.interp.skewCorrected) {
            io::refuse("divSchemes", key + " " + host.schemes().entry("divSchemes", key) + " in function object " +
                                         name_ + " (Gauss linear is supported)");
        }
    }
}

void FieldOperation::execute() {
    const fv::FvContext& ctx = host_.context();
    if (!done_) {
        // Make the result fields (sources are looked up now, so fields of
        // function objects before this one exist).
        auto scalarResult = [&](const std::string& n, const io::DimensionSet& d, const std::string& type) {
            Result r;
            r.s = std::make_unique<fv::volScalarField>(ctx, n, scalar(0), "calculated");
            r.dims = d;
            r.patchType = type;
            results_.push_back(std::move(r));
        };
        auto vectorResult = [&](const std::string& n, const io::DimensionSet& d, const std::string& type) {
            Result r;
            r.v = std::make_unique<fv::volVectorField>(ctx, n, Vec3{}, "calculated");
            r.dims = d;
            r.patchType = type;
            results_.push_back(std::move(r));
        };
        switch (kind_) {
            case Kind::log:
            case Kind::pow:
            case Kind::scale: {
                if (!scalarField(fields_[0]))
                    throw std::runtime_error("function object " + name_ + ": scalar field " + fields_[0] +
                                             " not found");
                const io::DimensionSet d = dimensionsOf(fields_[0]);
                io::DimensionSet out = d;
                if (kind_ == Kind::pow)
                    for (double& e : out.exponents) e *= n_;
                // (with dimension checking, log needs a dimensionless field
                // and the offset a dimensionless result)
                if (checkDimensions_ && !(kind_ == Kind::pow ? out : d).dimensionless())
                    throw std::runtime_error("function object " + name_ + ": " + type_ + " of " + fields_[0] + " " +
                                             d.toString() +
                                             ": dimensions are not dimensionless (checkDimensions false allows it)");
                scalarResult(resultName_, out, "calculated");
                break;
            }
            case Kind::mag:
            case Kind::magSqr: {
                if (!scalarField(fields_[0]) && !vectorField(fields_[0]) &&
                    !host_.functionObjectSymmTensors.count(fields_[0])) {
                    throw std::runtime_error("function object " + name_ + ": field " + fields_[0] + " not found");
                }
                const io::DimensionSet d = dimensionsOf(fields_[0]);
                scalarResult(resultName_, kind_ == Kind::mag ? d : times(d, d), "calculated");
                break;
            }
            case Kind::components:
                if (vectorField(fields_[0])) {
                    for (const char* c : {"x", "y", "z"})
                        scalarResult(resultName_ + c, dimensionsOf(fields_[0]), "calculated");
                } else if (ctx.registry().symmTensorField(fields_[0])) {
                    for (const char* c : {"xx", "xy", "xz", "yy", "yz", "zz"})
                        scalarResult(resultName_ + c, dimensionsOf(fields_[0]), "calculated");
                } else {
                    throw std::runtime_error("function object " + name_ + ": " + fields_[0] +
                                             " is not a vector or symmTensor field of this run");
                }
                break;
            case Kind::add:
            case Kind::subtract:
                for (const auto& f : fields_) {
                    if (!scalarField(f) && !vectorField(f)) {
                        throw std::runtime_error("function object " + name_ + ": field " + f + " not found");
                    }
                }
                if (scalarField(fields_[0])) {
                    scalarResult(resultName_, dimensionsOf(fields_[0]), "calculated");
                } else {
                    vectorResult(resultName_, dimensionsOf(fields_[0]), "calculated");
                }
                break;
            case Kind::grad:
                if (scalarField(fields_[0])) {
                    vectorResult(resultName_, perLength(dimensionsOf(fields_[0]), 1), "extrapolatedCalculated");
                } else if (isFlux(host_, fields_[0]) || host_.findSurfaceField(fields_[0])) {
                    // A face field (v2412 grad: fvc::grad of a
                    // surfaceScalarField), such as the flux.
                    vectorResult(resultName_, perLength(dimensionsOf(fields_[0]), 1), "extrapolatedCalculated");
                    gradOfFace_ = true;
                } else if (vectorField(fields_[0])) {
                    Result r;
                    r.t = std::make_unique<fv::VolField<Tensor>>(ctx, resultName_, Tensor{}, "calculated");
                    r.dims = perLength(dimensionsOf(fields_[0]), 1);
                    r.patchType = "extrapolatedCalculated";
                    results_.push_back(std::move(r));
                } else {
                    throw std::runtime_error("function object " + name_ + ": field " + fields_[0] + " not found");
                }
                break;
            case Kind::div:
                // A face flux carries the face area (L^3 per volume); a vol field
                // is divided by a length.
                scalarResult(resultName_,
                             perLength(dimensionsOf(fields_[0]),
                                       fields_[0] == host_.phi().name() || host_.findSurfaceField(fields_[0]) ? 3 : 1),
                             "extrapolatedCalculated");
                break;
            case Kind::Lambda2:
                scalarResult(resultName_, solvers::dimensions(0, 0, -2), "calculated");
                break;
            case Kind::flowType:
                scalarResult(resultName_, solvers::dimensions(0, 0, 0), "calculated");
                if (io::foundationVersion() >= 14)
                    scalarResult("magSqrDevGradU", solvers::dimensions(0, 0, -2), "calculated");
                break;
            case Kind::lambVector:
                vectorResult(resultName_, solvers::dimensions(0, 1, -2), "calculated");
                break;
            case Kind::MachNo:
                scalarResult(resultName_, solvers::dimensions(0, 0, 0), "calculated");
                break;
            case Kind::derivedFields:
                for (const std::string& d : fields_) {
                    if (d == "rhoU") {
                        vectorResult(d, solvers::dimensions(1, -2, -1), "calculated");
                    } else {
                        scalarResult(d, solvers::dimensions(1, -1, -2), "calculated");
                    }
                }
                break;
            case Kind::cellCentres: {
                const io::DimensionSet L = solvers::dimensions(0, 1, 0);
                vectorResult("C", L, "calculated");
                // OpenFOAM 13/14 name the components after the mesh's centres field, Cc.
                const bool f = io::foundationDialect();
                for (const char* c : {"x", "y", "z"}) scalarResult((f ? "Cc" : "C") + std::string(c), L, "calculated");
                break;
            }
            case Kind::cellVolumes:
                scalarResult(io::foundationDialect() ? "Vc" : "V", solvers::dimensions(0, 3, 0), "calculated");
                break;
            case Kind::cylindrical:
                if (!vectorField(fields_[0]) && io::foundationDialect()) {
                    // OpenFOAM 13/14 warn and try again at the next execute
                    // (a fieldAverage mean exists only after its first
                    // average, so cylindrical(UMean) misses it at the start).
                    results_.clear();
                    host_.log() << "--> FOAM Warning :     functionObjects::cylindrical " << name_
                                << " cannot find required object " << fields_[0] << " of type volVectorField\n"
                                << "--> FOAM Warning :     functionObjects::cylindrical " << name_
                                << " failed to execute.\n";
                    return;
                }
                if (!vectorField(fields_[0])) {
                    throw std::runtime_error("function object " + name_ + ": " + fields_[0] +
                                             " is not a vector field of this run");
                }
                vectorResult(resultName_, dimensionsOf(fields_[0]), "calculated");
                break;
        }
        for (const Result& r : results_) {
            if (r.s) publish(*r.s, &r.dims);
            if (r.v) publish(*r.v, &r.dims);
        }
        done_ = true;
    }
    const FvMeshView m = ctx.mesh().view();
    const label nInt = ctx.nInternalFaces();
    switch (kind_) {
        case Kind::log:
        case Kind::pow:
        case Kind::scale: {
            const fv::volScalarField& x = *scalarField(fields_[0]);
            fv::volScalarField& r = *results_[0].s;
            const auto f = [&](scalar v) -> scalar {
                const double y = kind_ == Kind::log     ? std::log(std::max(static_cast<double>(v), clip_))
                                 : kind_ == Kind::scale ? static_cast<double>(v)
                                                        : std::pow(static_cast<double>(v), n_);
                return static_cast<scalar>(scale_ * y + offset_);
            };
            std::vector<scalar> in(x.internal().size()), bd(x.boundary().size());
            const std::vector<scalar> xi = x.internal().toHost(), xb = x.boundary().toHost();
            for (std::size_t i = 0; i < in.size(); ++i) in[i] = f(xi[i]);
            for (std::size_t i = 0; i < bd.size(); ++i) bd[i] = f(xb[i]);
            r.setInternal(in);
            r.boundary().assign(bd);
            break;
        }
        case Kind::mag:
        case Kind::magSqr: {
            const bool sq = kind_ == Kind::magSqr;
            fv::volScalarField& r = *results_[0].s;
            if (const fv::volScalarField* x = scalarField(fields_[0])) {
                magScalar(x->internal().size(), x->internal().data(), sq, r.internal().data());
                magScalar(x->boundary().size(), x->boundary().data(), sq, r.boundary().data());
            } else if (const fv::volVectorField* v = vectorField(fields_[0])) {
                magVector(v->internal().size(), v->internal().data(), sq, r.internal().data());
                magVector(v->boundary().size(), v->boundary().data(), sq, r.boundary().data());
            } else {
                // A symmetric tensor of an earlier function object (R,
                // devReff): OpenFOAM magSqr counts the off-diagonals twice.
                const auto& t = host_.functionObjectSymmTensors.at(fields_[0]);
                auto magSymm = [sq](const std::vector<double>& in) {
                    std::vector<scalar> o(in.size() / 6);
                    for (std::size_t i = 0; i < o.size(); ++i) {
                        const double* c = in.data() + 6 * i;
                        const double m2 = c[0] * c[0] + 2 * c[1] * c[1] + 2 * c[2] * c[2] + c[3] * c[3] +
                                          2 * c[4] * c[4] + c[5] * c[5];
                        o[i] = static_cast<scalar>(sq ? m2 : std::sqrt(m2));
                    }
                    return o;
                };
                r.setInternal(magSymm(*t.internal));
                r.boundary().assign(magSymm(*t.boundary));
            }
            break;
        }
        case Kind::components:
        case Kind::cellCentres: {
            const bool cc = kind_ == Kind::cellCentres;
            if (cc) {
                fv::volVectorField& C = *results_[0].v;
                centres(m, nInt, C.boundary().size(), C.internal().data(), C.boundary().data(), nullptr);
            }
            if (!cc && !vectorField(fields_[0])) {
                const fv::volSymmTensorField& t = *ctx.registry().symmTensorField(fields_[0]);
                for (int c = 0; c < 6; ++c) {
                    fv::volScalarField& r = *results_[static_cast<std::size_t>(c)].s;
                    component(t.internal().size(), t.internal().data(), c, r.internal().data());
                    component(t.boundary().size(), t.boundary().data(), c, r.boundary().data());
                }
                break;
            }
            const fv::volVectorField& v = cc ? *results_[0].v : *vectorField(fields_[0]);
            for (int c = 0; c < 3; ++c) {
                fv::volScalarField& r = *results_[static_cast<std::size_t>(c + (cc ? 1 : 0))].s;
                component(v.internal().size(), v.internal().data(), c, r.internal().data());
                component(v.boundary().size(), v.boundary().data(), c, r.boundary().data());
            }
            break;
        }
        case Kind::add:
        case Kind::subtract: {
            const scalar sign = kind_ == Kind::add ? scalar(1) : scalar(-1);
            for (std::size_t k = 0; k < fields_.size(); ++k) {
                const scalar w = k == 0 ? scalar(1) : sign;
                if (results_[0].s) {
                    const fv::volScalarField* x = scalarField(fields_[k]);
                    if (!x)
                        throw std::runtime_error("function object " + name_ + ": " + fields_[k] +
                                                 " is not a scalar field");
                    fv::volScalarField& r = *results_[0].s;
                    accumulate(x->internal().size(), x->internal().data(), w, k == 0, r.internal().data());
                    accumulate(x->boundary().size(), x->boundary().data(), w, k == 0, r.boundary().data());
                } else {
                    const fv::volVectorField* x = vectorField(fields_[k]);
                    if (!x)
                        throw std::runtime_error("function object " + name_ + ": " + fields_[k] +
                                                 " is not a vector field");
                    fv::volVectorField& r = *results_[0].v;
                    accumulate(x->internal().size(), x->internal().data(), w, k == 0, r.internal().data());
                    accumulate(x->boundary().size(), x->boundary().data(), w, k == 0, r.boundary().data());
                }
            }
            break;
        }
        case Kind::grad: {
            if (gradOfFace_) {
                const fv::surfaceScalarField* sf =
                    isFlux(host_, fields_[0]) ? &host_.phi() : host_.findSurfaceField(fields_[0]);
                if (!sf)
                    throw std::runtime_error("function object " + name_ + ": face field " + fields_[0] + " not found");
                fv::volVectorField& r = *results_[0].v;
                gradOfFaceField(m, sf->values().data(), r.internal().data());
                ownerValues(m, nInt, r.boundary().size(), r.internal().data(), r.boundary().data());
            } else if (results_[0].v) {
                const fv::volScalarField& x = *scalarField(fields_[0]);
                auto G = fv::fvc::grad(x, host_.schemes().grad("grad(" + x.name() + ")"));
                results_[0].v->internal() = G.internal().clone();
                results_[0].v->boundary() = G.boundary().clone();
            } else {
                const fv::volVectorField& x = *vectorField(fields_[0]);
                auto G = fv::fvc::grad(x, host_.schemes().grad("grad(" + x.name() + ")"));
                results_[0].t->internal() = G.internal().clone();
                results_[0].t->boundary() = G.boundary().clone();
            }
            break;
        }
        case Kind::div: {
            const fv::volVectorField* vf = isFlux(host_, fields_[0]) ? nullptr : vectorField(fields_[0]);
            if (!isFlux(host_, fields_[0]) && !vf) {
                throw std::runtime_error("function object " + name_ + ": div of " + fields_[0] + " (the flux " +
                                         (host_.hasPhi() ? host_.phi().name() : std::string("phi")) + " and vector fields only here)");
            }
            const auto d = vf ? fv::fvc::div(fv::fvc::flux(*vf)) : fv::fvc::div(host_.phi());
            fv::volScalarField& r = *results_[0].s;
            r.internal() = d.internal().clone();
            ownerValues(m, nInt, r.boundary().size(), r.internal().data(), r.boundary().data());
            break;
        }
        case Kind::Lambda2: {
            const fv::volVectorField& U = host_.U();
            const auto G = fv::fvc::grad(U, host_.schemes().grad("grad(" + U.name() + ")"));
            // (Lambda2::calc: the sign of the second eigenvalue flipped in v2312)
            const bool v2412 = io::esiSince(2312);
            lambda2(G.internal().size(), G.internal().data(), v2412, results_[0].s->internal().data());
            lambda2(G.boundary().size(), G.boundary().data(), v2412, results_[0].s->boundary().data());
            break;
        }
        case Kind::flowType:
        case Kind::lambVector: {
            const fv::volVectorField& U = host_.U();
            // flowType is fvc::grad(U); LambVector is fvc::curl(U)^U, whose
            // gradient takes the "curl(U)" scheme.
            const auto G = fv::fvc::grad(
                U, host_.schemes().grad((kind_ == Kind::flowType ? "grad(" : "curl(") + U.name() + ")"));
            if (kind_ == Kind::flowType && results_.size() == 2) {
                fv::volScalarField &r = *results_[0].s, &m2 = *results_[1].s;
                flowType14(G.internal().size(), G.internal().data(), r.internal().data(), m2.internal().data());
                flowType14(G.boundary().size(), G.boundary().data(), r.boundary().data(), m2.boundary().data());
            } else if (kind_ == Kind::flowType) {
                flowType(G.internal().size(), G.internal().data(), results_[0].s->internal().data());
                flowType(G.boundary().size(), G.boundary().data(), results_[0].s->boundary().data());
            } else {
                lambVector(G.internal().size(), G.internal().data(), U.internal().data(),
                           results_[0].v->internal().data());
                lambVector(G.boundary().size(), G.boundary().data(), U.boundary().data(),
                           results_[0].v->boundary().data());
            }
            break;
        }
        case Kind::MachNo: {
            const thermo::FluidThermo& th = *host_.thermo();
            const fv::volVectorField& U = host_.U();
            fv::volScalarField& r = *results_[0].s;
            machNo(r.internal().size(), th.properties(), U.internal().data(), th.p().internal().data(),
                   th.T().internal().data(), th.psi().internal().data(), r.internal().data());
            machNo(r.boundary().size(), th.properties(), U.boundary().data(), th.p().boundary().data(),
                   th.T().boundary().data(), th.psi().boundary().data(), r.boundary().data());
            break;
        }
        case Kind::cylindrical: {
            const fv::volVectorField& v = *vectorField(fields_[0]);
            fv::volVectorField& r = *results_[0].v;
            cylindricalKernel(m.nCells, m.C, v.internal().data(), origin_, axis_, toCartesian_, r.internal().data());
            cylindricalKernel(v.boundary().size(), m.Cf + nInt, v.boundary().data(), origin_, axis_, toCartesian_,
                              r.boundary().data());
            break;
        }
        case Kind::cellVolumes:
            centres(m, nInt, 0, nullptr, nullptr, results_[0].s->internal().data());
            break;
        case Kind::derivedFields: {
            // OpenFOAM v1912 derivedFields: the registered field rho where
            // there is one (compressible solvers), else rhoRef.
            const fv::volScalarField* rho = scalarField("rho");
            const fv::volVectorField& U = host_.U();
            const scalar rr = static_cast<scalar>(rhoRef_);
            for (std::size_t i = 0; i < fields_.size(); ++i) {
                Result& r = results_[i];
                if (r.v) {
                    rhoTimesU(U.internal().size(), rho ? rho->internal().data() : nullptr, rr, U.internal().data(),
                              r.v->internal().data());
                    rhoTimesU(U.boundary().size(), rho ? rho->boundary().data() : nullptr, rr, U.boundary().data(),
                              r.v->boundary().data());
                } else {
                    const fv::volScalarField* p = scalarField("p");
                    if (!p) throw std::runtime_error("function object " + name_ + ": no field p");
                    totalPressure(U.internal().size(), rho ? rho->internal().data() : nullptr, rr, p->internal().data(),
                                  U.internal().data(), r.s->internal().data());
                    totalPressure(U.boundary().size(), rho ? rho->boundary().data() : nullptr, rr, p->boundary().data(),
                                  U.boundary().data(), r.s->boundary().data());
                }
            }
            break;
        }
    }
    // Results of field functions (not components, grad, div, cylindrical
    // and the cell centres/volumes, whose patch values are their own).
    switch (kind_) {
        case Kind::mag:
        case Kind::magSqr:
        case Kind::add:
        case Kind::subtract:
        case Kind::Lambda2:
        case Kind::flowType:
        case Kind::lambVector:
        case Kind::MachNo:
        case Kind::log:
        case Kind::pow:
        case Kind::scale:
        case Kind::derivedFields:
            for (Result& r : results_) {
                if (r.s) correctLocalCoupled(*r.s);
                if (r.v) correctLocalCoupled(*r.v);
            }
            break;
        default:
            break;
    }
}

void FieldOperation::write() {
    if (!done_) execute();
    // OpenFOAM v1912's messages: writeObject's for the field expressions.
    const bool legacy = kind_ == Kind::derivedFields;
    if (log_ && legacy) host_.log() << type_ << " " << name_ << " write:\n";
    for (const Result& r : results_) {
        const std::string& n = r.s ? r.s->name() : r.v ? r.v->name() : r.t->name();
        if (log_) {
            std::ostream& log = host_.log();
            if (legacy) {
                log << "    writing field " << n << "\n";
            } else if (kind_ == Kind::cellCentres) {
                if (n == "C") {
                    log << "    Writing cell-centre field C to " << host_.timeName() << "\n";
                } else {
                    log << "    Writing the " << n.substr(n.size() - 1) << " component field of the cell-centres " << n << " to "
                        << host_.timeName() << "\n";
                }
            } else if (kind_ == Kind::cellVolumes) {
                log << "    Writing cell-volumes field " << n << " to " << host_.timeName() << "\n";
            } else {
                log << "    functionObjects::" << type_ << " " << name_ << " writing field: " << n << "\n";
            }
        }
        if (r.t) {
            writeField(tensorFieldData(*r.t, r.dims, r.patchType));
        } else {
            writeField(r.s ? solvers::toFieldData(*r.s, r.dims, r.patchType)
                           : solvers::toFieldData(*r.v, r.dims, r.patchType));
        }
    }
    if (log_ && legacy) host_.log() << "\n";
}

// ============================================================== turbulenceFields

namespace {
// The constant and the filter width of epsilon() = Ce k^1.5/delta in the LES
// models of v2412 and v2606 that have a k field (LESModel::epsilon()).
struct LesEpsilon {
    explicit LesEpsilon(const models::IncompressibleMomentumTransport& m) {
        if (!io::esiSince(2112)) return;  // (LESModel::epsilon and omega, since v2112)
        if (const auto* des = dynamic_cast<const models::KOmegaSSTDES*>(&m))
            Ce = static_cast<double>(des->epsilonCe());
        else if (dynamic_cast<const models::KEqn*>(&m) || dynamic_cast<const models::DynamicKEqn*>(&m))
            Ce = static_cast<double>(static_cast<const models::LESEddyViscosity&>(m).epsilonCe());
        else
            return;
        delta = m.lesDeltaField("delta");
    }
    double Ce = 0;
    const Array<scalar>* delta = nullptr;
};
}  // namespace

TurbulenceFields::TurbulenceFields(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    static const std::map<std::string, std::array<double, 3>> dims = {
        {"k", {0, 2, -2}},   {"epsilon", {0, 2, -3}}, {"omega", {0, 0, -1}}, {"nuTilda", {0, 2, -1}},
        {"nut", {0, 2, -1}}, {"nuEff", {0, 2, -1}},   {"R", {0, 2, -2}},     {"devReff", {0, 2, -2}},
        {"L", {0, 1, 0}},    {"I", {0, 0, 0}}};
    const auto& model = host.turbulence();
    // v2412 Spalart-Allmaras models estimate k, epsilon and omega (Bradshaw);
    // v1912 ones return zero k and epsilon (with a warning) and no omega.
    const bool sa = dynamic_cast<const models::SpalartAllmaras*>(&model) != nullptr;
    const bool saEstimates = io::esiSince(2106) && sa;  // (SpalartAllmaras k/epsilon/omega, since v2106)
    const bool hasK = sa || model.findField("k") != nullptr;
    const bool les = LesEpsilon(model).delta != nullptr;
    const bool hasEps = model.findField("epsilon") != nullptr, hasOmega = model.findField("omega") != nullptr;
    // OpenFOAM reads a single `field` before `fields` (v1912 and v2412).
    const std::vector<std::string> names = dict.found("field")
                                               ? std::vector<std::string>{dict.get<std::string>("field")}
                                               : dict.get<std::vector<std::string>>("fields");
    for (const std::string& f : names) {
        // v2412 adds the DES fields fd and LESRegion.
        if ((f == "fd" || f == "LESRegion") && io::esiSince(2212)) {  // (since v2212)
            const bool sa =
                model.type().rfind("SpalartAllmaras", 0) == 0 && model.type().find("DES") != std::string::npos;
            const bool sst = f == "LESRegion" && (model.type() == "kOmegaSSTDES" || model.type() == "kOmegaSSTDDES");
            if (!sst && (!sa || model.type() == "SpalartAllmarasIDDES"))
                io::refuse("functionObjects", dict.path() + ": turbulenceFields " + f + " of the " + model.type() +
                                                  " model is not implemented (SpalartAllmarasDES and DDES; "
                                                  "LESRegion also kOmegaSSTDES and DDES)");
            Item it;
            it.field = f;
            it.dims.exponents = {0, 0, 0, 0, 0, 0, 0};
            items_.push_back(std::move(it));
            continue;
        }
        const auto d = dims.find(f);
        if (d == dims.end()) throw std::runtime_error(dict.path() + ": turbulenceFields field " + f + " is not known");
        const bool needsK = f != "nut" && f != "nuEff" && f != "devReff";
        if (sa && !saEstimates && (f == "omega" || f == "nuTilda" || f == "L" || f == "I")) {
            io::notices().ignored(dict.sourceName(), "functions/" + name_ + "/fields/" + f,
                                  "turbulenceFields: " + f +
                                      " of a v1912 Spalart-Allmaras model divides by its zero k or epsilon (OpenFOAM "
                                      "v1912 stops with a floating-point exception)");
            continue;
        }
        if ((needsK && !hasK) ||
            ((f == "epsilon" || f == "omega" || f == "nuTilda" || f == "L") && !hasEps && !hasOmega && !sa && !les)) {
            io::notices().ignored(dict.sourceName(), "functions/" + name_ + "/fields/" + f,
                                  "turbulenceFields: " + f + " needs a k-epsilon or k-omega model");
            continue;
        }
        Item it;
        it.field = f;
        it.dims.exponents = {d->second[0], d->second[1], d->second[2], 0, 0, 0, 0};
        // A model without a nut field (laminar): OpenFOAM's zero nut is a
        // calculated field.
        if (f == "nut" && !model.findField("nut")) {
            // calculated
        } else if (sa && f != "nut" && f != "nuTilda") {
            // Calculated fields, as the model's estimates (R takes k's types).
        } else if (f == "k" || f == "nut" || (f == "epsilon" && hasEps) || (f == "omega" && hasOmega)) {
            it.typesOf = f;
        } else if (les && f != "R") {
            // calculated
        } else if (f == "omega" || f == "nuTilda") {
            it.typesOf = hasEps ? "epsilon" : "omega";
        } else if (f == "epsilon") {
            it.typesOf = "omega";
            io::notices().approximated(dict.sourceName(), "functions/" + name_ + "/fields/" + f,
                                       "turbulenceFields: epsilon of a k-omega model keeps omega's boundary types");
        } else if (f == "R") {
            it.typesOf = "k";
        }
        items_.push_back(std::move(it));
    }
}

void TurbulenceFields::execute() {
    const fv::FvContext& ctx = host_.context();
    const auto& model = host_.turbulence();
    constexpr double Cmu = 0.09;
    auto values = [](const fv::volScalarField* f, std::vector<double>& in, std::vector<double>& b) {
        in.clear();
        b.clear();
        if (!f) return;
        for (scalar x : f->internalToHost()) in.push_back(static_cast<double>(x));
        for (scalar x : f->boundaryToHost()) b.push_back(static_cast<double>(x));
    };
    auto div = [](double a, double b) { return b != 0 ? a / b : 0.0; };
    // Sources, internal (0) and boundary (1) values.
    std::vector<double> k[2], eps[2], omega[2], nut[2], nuEff[2];
    values(model.findField("k"), k[0], k[1]);
    values(model.findField("epsilon"), eps[0], eps[1]);
    values(model.findField("omega"), omega[0], omega[1]);
    values(model.findField("nut"), nut[0], nut[1]);
    values(&model.nuEff(), nuEff[0], nuEff[1]);
    if (const LesEpsilon les(model); les.delta) {
        // epsilon() from the filter width, which is SMALL on boundary faces;
        // omega() is the model's own or epsilon()/(betaStar (k + SMALL)).
        constexpr double small = 1e-15;
        const std::vector<scalar> d = les.delta->toHost();
        for (int w = 0; w < 2; ++w) {
            const std::size_t n = k[w].size();
            eps[w].resize(n);
            for (std::size_t i = 0; i < n; ++i)
                eps[w][i] = les.Ce * std::pow(k[w][i], 1.5) / (w == 0 ? static_cast<double>(d[i]) : small);
            if (omega[w].empty())
                for (std::size_t i = 0; i < n; ++i) omega[w].push_back(eps[w][i] / (Cmu * (k[w][i] + small)));
        }
    }
    // Fields a model does not have are zero, as OpenFOAM's (laminar
    // models' nut; the other fields of models without them are refused or
    // ignored above).
    for (int w = 0; w < 2; ++w) {
        const std::size_t n = w == 0 ? static_cast<std::size_t>(ctx.mesh().nCells()) : nuEff[1].size();
        for (std::vector<double>* f : {&k[w], &nut[w]})
            if (f->empty()) f->assign(n, 0.0);
        if (eps[w].empty() && omega[w].empty()) {
            eps[w].assign(n, 0.0);
            omega[w].assign(n, 0.0);
        }
    }
    const auto* sa = dynamic_cast<const models::SpalartAllmaras*>(&model);
    const bool saEstimates = io::esiSince(2106) && sa != nullptr;
    std::vector<Tensor> G[2];
    bool gradDone = false;
    auto gradU = [&]() {
        if (gradDone) return;
        const auto g = fv::fvc::grad(host_.U(), host_.schemes().grad("grad(" + host_.U().name() + ")"));
        G[0] = g.internalToHost();
        G[1] = g.boundaryToHost();
        gradDone = true;
    };
    if (saEstimates) {
        // v2412 SpalartAllmarasBase k(), epsilon(), omega():
        //   k = cbrt(fv1) nuTilda sqrt(2/Cmu) |symm(grad(U))|
        //   epsilon = sqrt(fv1) (sqrt(Cmu) k)^2/(nuTilda + nut + SMALL)
        //   omega = epsilon/(betaStar (k + SMALL)), betaStar = 0.09
        gradU();
        std::vector<double> nuT[2], nuLam[2];
        values(&sa->nuTilda(), nuT[0], nuT[1]);
        values(model.laminarNuSource(), nuLam[0], nuLam[1]);
        const double Cv1 = static_cast<double>(sa->coeffs().Cv1);
        constexpr double small = 1e-15;
        for (int w = 0; w < 2; ++w) {
            const std::size_t n = nuT[w].size();
            k[w].assign(n, 0.0);
            eps[w].assign(n, 0.0);
            omega[w].assign(n, 0.0);
            for (std::size_t i = 0; i < n; ++i) {
                const double nuL = nuLam[w].empty() ? static_cast<double>(model.nu()) : nuLam[w][i];
                const double chi = nuT[w][i] / nuL, chi3 = chi * chi * chi;
                const double fv1 = chi3 / (chi3 + Cv1 * Cv1 * Cv1);
                const Tensor& g = G[w][i];
                const double sxy = 0.5 * (g.xy + g.yx), sxz = 0.5 * (g.xz + g.zx), syz = 0.5 * (g.yz + g.zy);
                const double magS =
                    std::sqrt(static_cast<double>(g.xx) * g.xx + 2 * sxy * sxy + 2 * sxz * sxz +
                              static_cast<double>(g.yy) * g.yy + 2 * syz * syz + static_cast<double>(g.zz) * g.zz);
                k[w][i] = std::cbrt(fv1) * nuT[w][i] * std::sqrt(2.0 / Cmu) * magS;
                const double sk = std::sqrt(Cmu) * k[w][i];
                eps[w][i] = std::sqrt(fv1) * sk * sk / (nuT[w][i] + nut[w][i] + small);
                omega[w][i] = eps[w][i] / (0.09 * (k[w][i] + small));
            }
        }
    }
    if (sa && !saEstimates) {
        // v1912 SpalartAllmaras k() and epsilon(): zero fields.
        for (int w = 0; w < 2; ++w) {
            k[w].assign(nut[w].size(), 0.0);
            eps[w].assign(nut[w].size(), 0.0);
        }
    }
    // The model's epsilon(): betaStar (or Cmu) k omega. v1912 takes omega back
    // from it with 0.09.
    const auto* kOmega = dynamic_cast<const models::KOmegaSST*>(&model);
    const double betaStar = kOmega ? static_cast<double>(kOmega->epsilonCoeff()) : Cmu;
    for (int w = 0; w < 2; ++w) {
        if (eps[w].empty() && !omega[w].empty()) {
            for (std::size_t i = 0; i < omega[w].size(); ++i) eps[w].push_back(betaStar * k[w][i] * omega[w][i]);
            if (betaStar != Cmu && !io::foundationDialect())
                for (std::size_t i = 0; i < omega[w].size(); ++i) omega[w][i] = div(eps[w][i], Cmu * k[w][i]);
        }
        if (omega[w].empty() && !eps[w].empty()) {
            for (std::size_t i = 0; i < eps[w].size(); ++i) omega[w].push_back(div(eps[w][i], Cmu * k[w][i]));
        }
    }
    std::vector<Vec3> U[2];
    bool needU = false, needG = false;
    for (const Item& it : items_) {
        needU = needU || it.field == "I";
        needG = needG || it.field == "R" || it.field == "devReff";
    }
    if (needU) {
        U[0] = host_.U().internalToHost();
        U[1] = host_.U().boundaryToHost();
    }
    if (needG) gradU();
    for (Item& it : items_) {
        const bool tensor = it.field == "R" || it.field == "devReff";
        if (tensor) {
            for (int w = 0; w < 2; ++w) {
                std::vector<double>& out = w == 0 ? it.tensorInternal : it.tensorBoundary;
                out.clear();
                for (std::size_t i = 0; i < G[w].size(); ++i) {
                    const Tensor& g = G[w][i];
                    // dev(twoSymm(G)), symmetric: xx xy xz yy yz zz.
                    const double tr = 2.0 * (g.xx + g.yy + g.zz) / 3.0;
                    const double t[6] = {2.0 * g.xx - tr, g.xy + g.yx, g.xz + g.zx,
                                         2.0 * g.yy - tr, g.yz + g.zy, 2.0 * g.zz - tr};
                    const double nu = it.field == "R" ? nut[w][i] : nuEff[w][i];
                    const double iso = it.field == "R" ? 2.0 / 3.0 * k[w][i] : 0.0;
                    for (int c = 0; c < 6; ++c) out.push_back(((c == 0 || c == 3 || c == 5) ? iso : 0.0) - nu * t[c]);
                }
            }
            // Coupled patches: the field algebra's patch values there are
            // OpenFOAM's evaluated coupled values (the interpolation of the
            // cells on both sides), as for any field after evaluate().
            bool anyCoupled = false;
            for (label pi = 0; pi < static_cast<label>(ctx.patches().size()); ++pi)
                anyCoupled = anyCoupled || ctx.coupledPatch(pi);
            if (anyCoupled) {
                const auto pack = [](const std::vector<double>& v) {
                    std::vector<SymmTensor> t(v.size() / 6);
                    for (std::size_t i = 0; i < t.size(); ++i)
                        t[i] = SymmTensor(static_cast<scalar>(v[6 * i]), static_cast<scalar>(v[6 * i + 1]),
                                          static_cast<scalar>(v[6 * i + 2]), static_cast<scalar>(v[6 * i + 3]),
                                          static_cast<scalar>(v[6 * i + 4]), static_cast<scalar>(v[6 * i + 5]));
                    return t;
                };
                fv::VolField<SymmTensor> tf(ctx, "turbulenceProperties:" + it.field, SymmTensor{}, "calculated");
                tf.setInternal(pack(it.tensorInternal));
                tf.boundary().assign(pack(it.tensorBoundary));
                tf.evaluateCoupled();
                const std::vector<SymmTensor> b = tf.boundary().toHost();
                for (label pi = 0; pi < static_cast<label>(ctx.patches().size()); ++pi) {
                    if (!ctx.coupledPatch(pi)) continue;
                    const auto& p = ctx.patches()[static_cast<std::size_t>(pi)];
                    for (label f = 0; f < p.size; ++f) {
                        const std::size_t i = static_cast<std::size_t>(p.start - ctx.nInternalFaces() + f);
                        const SymmTensor& v = b[i];
                        const double vals[6] = {v.xx, v.xy, v.xz, v.yy, v.yz, v.zz};
                        for (int c = 0; c < 6; ++c) it.tensorBoundary[6 * i + static_cast<std::size_t>(c)] = vals[c];
                    }
                }
            }
            host_.functionObjectSymmTensors["turbulenceProperties:" + it.field] = {&it.tensorInternal,
                                                                                   &it.tensorBoundary};
            host_.functionObjectDimensions["turbulenceProperties:" + it.field] = it.dims;
            continue;
        }
        if (it.field == "fd" || it.field == "LESRegion") {
            // v2412 DESModel fd() / LESRegion(). fd: r is set to 0 on every
            // patch (boundary 1 - tanh(0)). LESRegion = neg(dTilda - y): on
            // the patches the LES delta keeps its initial SMALL, so dTilda
            // is below y except on walls, where y is 0.
            if (!it.s) {
                it.s = std::make_unique<fv::volScalarField>(ctx, "turbulenceProperties:" + it.field, scalar(0),
                                                            "calculated");
                publish(*it.s, &it.dims);
            }
            scalar b = 0;
            if (it.field == "fd") {
                model.desFd(it.s->internal().data(), &b);
                if (!model.desFdBoundary(it.s->boundary().data()))
                    it.s->boundary().assign(std::vector<scalar>(nuEff[1].size(), b));
            } else {
                model.lesRegion(it.s->internal().data());
                if (model.lesRegionBoundary(it.s->boundary().data())) continue;
                std::vector<scalar> bv(nuEff[1].size(), scalar(1));
                for (std::size_t pi = 0; pi < ctx.patches().size(); ++pi) {
                    const auto& p = ctx.patches()[pi];
                    if (!isWallPatchType(p.type)) continue;
                    for (label f = 0; f < p.size; ++f)
                        bv[static_cast<std::size_t>(p.start - ctx.nInternalFaces() + f)] = 0;
                }
                it.s->boundary().assign(bv);
            }
            continue;
        }
        std::vector<double> out[2];
        for (int w = 0; w < 2; ++w) {
            const std::size_t n = w == 0 ? static_cast<std::size_t>(ctx.mesh().nCells()) : nuEff[1].size();
            out[w].resize(n);
            for (std::size_t i = 0; i < n; ++i) {
                double v = 0;
                if (it.field == "k") {
                    v = k[w][i];
                } else if (it.field == "epsilon") {
                    v = eps[w][i];
                } else if (it.field == "omega") {
                    v = omega[w][i];
                } else if (it.field == "nuTilda") {
                    // (the SMALL guards of nuTilda, L and I: since v2112)
                    v = io::esiSince(2112) ? k[w][i] / (omega[w][i] + 1e-15) : div(k[w][i], omega[w][i]);
                } else if (it.field == "nut") {
                    v = nut[w][i];
                } else if (it.field == "nuEff") {
                    v = nuEff[w][i];
                } else if (it.field == "L") {
                    v = io::esiSince(2112) ? std::pow(Cmu, 0.75) * std::pow(k[w][i], 1.5) / (eps[w][i] + 1e-15)
                                           : div(std::pow(Cmu, 0.75) * std::pow(k[w][i], 1.5), eps[w][i]);
                } else if (it.field == "I") {
                    const double up = std::sqrt(2.0 / 3.0 * std::max(k[w][i], 0.0));
                    v = io::esiSince(2112) ? up / std::max(std::max(up, static_cast<double>(mag(U[w][i]))), 1e-15)
                                           : div(up, std::max(static_cast<double>(mag(U[w][i])), up));
                }
                out[w][i] = v;
            }
        }
        if (!it.s) {
            it.s =
                std::make_unique<fv::volScalarField>(ctx, "turbulenceProperties:" + it.field, scalar(0), "calculated");
            publish(*it.s, &it.dims);
        }
        it.s->setInternal(std::vector<scalar>(out[0].begin(), out[0].end()));
        it.s->boundary().assign(std::vector<scalar>(out[1].begin(), out[1].end()));
    }
    done_ = true;
}

void TurbulenceFields::write() {
    if (!done_) execute();
    const fv::FvContext& ctx = host_.context();
    const io::Case& c = host_.caseRef();
    if (log_) host_.log() << "turbulenceFields " << name_ << " write:\n";
    for (const Item& it : items_) {
        const std::string name = "turbulenceProperties:" + it.field;
        const bool typed = !it.typesOf.empty() && c.hasField(it.typesOf, host_.startTimeName());
        io::FieldData fd;
        if (it.s) {
            fd = typed ? solvers::toFieldData(*it.s, readStartField(it.typesOf)) : solvers::toFieldData(*it.s, it.dims);
        } else {
            const fv::volScalarField shape(ctx, name, scalar(0), "calculated");
            fd = typed ? solvers::toFieldData(shape, readStartField(it.typesOf)) : solvers::toFieldData(shape, it.dims);
            fd.className = "volSymmTensorField";
            fd.nComponents = 6;
            fd.internal = it.tensorInternal;
            const auto& patches = ctx.patches();
            for (std::size_t i = 0; i < patches.size(); ++i) {
                io::PatchFieldData& pd = fd.patches[i];
                if (!pd.hasValue) continue;
                const std::size_t first = static_cast<std::size_t>(patches[i].start - ctx.nInternalFaces()) * 6;
                pd.value.assign(it.tensorBoundary.begin() + static_cast<std::ptrdiff_t>(first),
                                it.tensorBoundary.begin() +
                                    static_cast<std::ptrdiff_t>(first + 6 * static_cast<std::size_t>(patches[i].size)));
            }
        }
        fd.name = name;
        fd.dimensions = it.dims;
        if (log_) host_.log() << "    writing field " << name << "\n";
        writeField(fd);
    }
    if (log_) host_.log() << "\n";
}

// ============================================================== PecletNo

PecletNo::PecletNo(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    resultName_ = dict.getOrDefault<std::string>("result", "Pe");
    // (OpenFOAM's fieldExpression `field`, default phi)
    const std::string phi = dict.getOrDefault<std::string>("field", dict.getOrDefault<std::string>("phi", "phi"));
    if (phi != host.phi().name()) throw std::runtime_error(dict.path() + ": phi " + phi + " is not the flux here");
    // rho is read always and used only with a mass flux, as in OpenFOAM.
    const std::string rhoName = dict.getOrDefault<std::string>("rho", "rho");
    if (host.compressible() && rhoName != "rho") {
        throw std::runtime_error(dict.path() + ": rho " + dict.get<std::string>("rho") + " (the density field is rho)");
    }
}

void PecletNo::execute() {
    const fv::FvContext& ctx = host_.context();
    if (!Pe_) Pe_ = std::make_unique<fv::surfaceScalarField>(ctx, resultName_, scalar(0));
    // nuEff = nu + nut from the fields themselves (in -postProcess the
    // model's own nuEff is not refreshed from the stored nut).
    // Compressible solvers (mass flux): nuEff = mu/rho + nut interpolated,
    // times the interpolated rho.
    fv::volScalarField nu(ctx, "nuEff", host_.nu(), "calculated");
    const thermo::FluidThermo* th = host_.thermo();
    const fv::volScalarField* rho = th ? host_.findScalarField("rho") : nullptr;
    if (th) {
        if (!rho) throw std::runtime_error("function object " + name_ + ": no field rho");
        nu.internal() = th->mu().internal().clone();
        nu.boundary() = th->mu().boundary().clone();
        scaleScalar(nu.internal().size(), rho->internal().data(), true, nu.internal().data());
        scaleScalar(nu.boundary().size(), rho->boundary().data(), true, nu.boundary().data());
    }
    if (const fv::volScalarField* nut = host_.findScalarField("nut")) {
        addScalar(nu.internal().size(), nut->internal().data(), nu.internal().data());
        addScalar(nu.boundary().size(), nut->boundary().data(), nu.boundary().data());
    }
    fv::surfaceScalarField nuEff = fv::fvc::interpolate(nu);
    if (rho) {
        const fv::surfaceScalarField rhof = fv::fvc::interpolate(*rho);
        scaleScalar(static_cast<label>(nuEff.values().size()), rhof.values().data(), false, nuEff.values().data());
    }
    const FvMeshView m = ctx.mesh().view();
    peclet(static_cast<label>(Pe_->values().size()), host_.phi().values().data(), m.magSf, m.deltaCoeffs,
           nuEff.values().data(), Pe_->values().data());
}

void PecletNo::write() {
    if (!Pe_) execute();
    if (log_) host_.log() << "    functionObjects::PecletNo " << name_ << " writing field: " << resultName_ << "\n";
    writeField(solvers::toFieldData(*Pe_, solvers::dimensions(0, 0, 0)));
}

// ============================================================== volFieldValue

VolFieldValue::VolFieldValue(Host& host, std::string name, const io::Dictionary& dict)
    : FunctionObject(host, std::move(name), dict) {
    const std::string regionType = dict.getOrDefault<std::string>("regionType", "all");
    // "all <mesh region>" (region0, or the region of a multi-region case).
    const std::string meshRegion = host.regionName().empty() ? "region0" : host.regionName();
    if (!dict.found("regionType") && dict.found("cellZone")) {
        // OpenFOAM 13 fvCellSet: cellZone <name>, "all" for every cell.
        selection_ = dict.get<std::string>("cellZone");
        region_ = selection_ == "all" ? "all " + meshRegion : "cellZone " + selection_;
    } else if (regionType == "all") {
        region_ = "all " + meshRegion;
    } else if (regionType == "cellZone") {
        region_ = "cellZone " + dict.get<std::string>("name");
    } else {
        throw std::runtime_error(dict.path() + ": regionType " + regionType + " is not supported (all, cellZone)");
    }
    setCells();
    fields_ = dict.get<std::vector<std::string>>("fields");
    operation_ = dict.get<std::string>("operation");
    static const char* ops[] = {
        "none", "sum", "sumMag",      "average",         "volAverage",         "volIntegrate",        "min",
        "max",  "CoV", "weightedSum", "weightedAverage", "weightedVolAverage", "weightedVolIntegrate"};
    // OpenFOAM 13/14 also have minMag and maxMag (the extreme magnitude).
    const bool magOp = operation_ == "minMag" || operation_ == "maxMag";
    if (std::find(std::begin(ops), std::end(ops), operation_) == std::end(ops) && !(magOp && io::foundationDialect())) {
        throw std::runtime_error(dict.path() + ": operation " + operation_ + " is not implemented");
    }
    writeLocation_ = io::foundationDialect() && dict.getOrDefault<bool>("writeLocation", false);
    if (operation_.rfind("weighted", 0) == 0) weightField_ = dict.get<std::string>("weightField");
    // OpenFOAM v2412's postOperation (none, mag, sqrt): only the default.
    if (const std::string post = dict.getOrDefault<std::string>("postOperation", "none"); post != "none") {
        throw std::runtime_error(dict.path() + ": postOperation " + post + " is not supported yet (none)");
    }
    // OpenFOAM v1912's initialise() ends its (otherwise empty) report with
    // two newlines.
    // OpenFOAM 13/14 log only when asked (or under postProcess) and report
    // the selection when read.
    if (io::foundationDialect()) log_ = dict.getOrDefault<bool>("log", host.postProcessing());
    if (log_ && !io::foundationDialect()) {
        if (!weightField_.empty()) host.log() << "    weight field = " << weightField_;
        host.log() << "\n\n";
    }
    scaleFactor_ = dict.getOrDefault<double>("scaleFactor", 1.0);
    writeFields_ = dict.getOrDefault<bool>("writeFields", false);
    if (writeFields_ && parallel::nRanks() > 1)
        io::refuse("functionObjects", dict.path() + ": volFieldValue writeFields in a decomposed run");
    const auto V = host.context().mesh().hostGeometry().cellVolumes;
    nCells_ = parallel::sum(static_cast<long long>(cells_.size()));
    double v = 0;
    for (label c : cells_) v += V[static_cast<std::size_t>(c)];
    volume_ = parallel::sum(static_cast<scalar>(v));
    if (io::foundationDialect()) {
        std::ostream& log = host.log();
        log << "volFieldValue " << this->name() << " read:\n";
        log << "    number of cells = " << nCells_ << "\n";
        if (nCells_) log << "    volume = " << host.num(volume_) << "\n";
        log << "    operation = " << operation_ << "\n";
        if (!weightField_.empty()) log << "    weight field = " << weightField_ << "\n";
        if (scaleFactor_ != 1.0) log << "    scale factor = " << host.num(scaleFactor_);
        log << "\n";
    }
}

void VolFieldValue::setCells() {
    if (region_.rfind("all ", 0) == 0) {
        cells_.resize(static_cast<std::size_t>(host_.context().mesh().nCells()));
        std::iota(cells_.begin(), cells_.end(), 0);
        return;
    }
    const std::string zn = region_.substr(region_.find(' ') + 1);
    const io::Zone* zone = nullptr;
    for (const auto& z : host_.caseRef().meshExtras().cellZones)
        if (z.name == zn) zone = &z;
    if (!zone) throw std::runtime_error(dict_.path() + ": cannot find cellZone " + zn);
    cells_ = zone->labels;
}

void VolFieldValue::attachMesh() { setCells(); }

// writeFields: the region's (scaled, weighted) cell values of each field
// as an IOField <field>_<regionType>[-<zone>] in the time directory.
void VolFieldValue::writeRegionFields() const {
    io::WriteOptions opts = host_.caseRef().control().writeOptions();
    const std::string tn = host_.timeName();
    const std::string dir = host_.caseRef().dataDir() + "/" + tn;
    std::filesystem::create_directories(dir);
    const bool all = region_ == "all region0";
    const std::string suffix = all ? "_all" : "_cellZone-" + region_.substr(region_.find(' ') + 1);
    std::vector<double> w;
    if (!weightField_.empty())
        if (const fv::volScalarField* wf = scalarField(weightField_))
            for (scalar x : wf->internalToHost()) w.push_back(static_cast<double>(x));
    for (const auto& f : fields_) {
        std::vector<double> v;
        int nc = 0;
        if (const fv::volScalarField* sf = scalarField(f)) {
            nc = 1;
            const std::vector<scalar> x = sf->internalToHost();
            for (label i : cells_) {
                const double wi = w.empty() ? 1.0 : w[static_cast<std::size_t>(i)];
                v.push_back(scaleFactor_ * (wi * static_cast<double>(x[static_cast<std::size_t>(i)])));
            }
        } else if (const fv::volVectorField* vf = vectorField(f)) {
            nc = 3;
            const std::vector<Vec3> x = vf->internalToHost();
            for (label i : cells_) {
                const double wi = w.empty() ? 1.0 : w[static_cast<std::size_t>(i)];
                const Vec3& a = x[static_cast<std::size_t>(i)];
                v.insert(v.end(), {scaleFactor_ * (wi * a.x), scaleFactor_ * (wi * a.y), scaleFactor_ * (wi * a.z)});
            }
        } else {
            continue;
        }
        std::string out = io::fileHeader(nc == 1 ? "scalarField" : "vectorField", tn, f + suffix, opts);
        out += "\n";
        io::appendScalarList(out, v.data(), v.size() / static_cast<std::size_t>(nc), nc, opts);
        out += io::fileFooter();
        io::writeFileContents(dir + "/" + f + suffix, out, opts.compress);
    }
}

void VolFieldValue::write() {
    if (writeFields_) writeRegionFields();
    // v1912 and OpenFOAM 13 write nothing for operation none; v2006 and
    // later write the header and a row of times without values.
    const bool none = operation_ == "none";
    if (none && !io::esiSince(2006)) return;
    // The Foundation's writeFile makes the file at the first write, in that
    // time's directory; a write that finds none of the fields (say, at the
    // start time, before the solver makes them) writes nothing.
    std::string timeDir;
    if (io::foundationDialect() && !headerWritten_) {
        if (std::none_of(fields_.begin(), fields_.end(),
                         [&](const std::string& f) { return scalarField(f) || vectorField(f); }))
            return;
        timeDir = host_.timeName();
    }
    DatFile& file = this->file("volFieldValue", ".dat", timeDir);
    const auto& V = host_.context().mesh().hostGeometry().cellVolumes;
    std::vector<double> w;
    if (!weightField_.empty()) {
        const fv::volScalarField* wf = scalarField(weightField_);
        if (!wf) throw std::runtime_error("function object " + name_ + ": weightField " + weightField_ + " not found");
        for (scalar x : wf->internalToHost()) w.push_back(static_cast<double>(x));
    }
    struct Out {
        std::string column, field;
        int n;
        double v[3];
        // OpenFOAM 13/14 min/max of a scalar and minMag/maxMag: the cell
        // where the extreme is (the first such cell on its processor).
        bool located = false;
        Vec3 cc{};
        long long cell = -1;
        int proc = -1;
    };
    const bool magOp = operation_ == "minMag" || operation_ == "maxMag";
    const auto& C = host_.context().mesh().hostGeometry().cellCentres;
    std::vector<Out> outs;
    for (const auto& f : fields_) {
        std::vector<double> x;
        int n = 0;
        if (const fv::volScalarField* s = scalarField(f)) {
            n = 1;
            for (scalar a : s->internalToHost()) x.push_back(static_cast<double>(a));
        } else if (const fv::volVectorField* vf = vectorField(f)) {
            n = 3;
            for (const Vec3& a : vf->internalToHost()) x.insert(x.end(), {a.x, a.y, a.z});
        } else {
            io::notices().ignored(dict_.sourceName(), "functions/" + name_ + "/fields/" + f,
                                  "volFieldValue: field " + f + " not found");
            continue;
        }
        Out o{operation_ + "(" + f + ")", f, n, {0, 0, 0}};
        if (none) {
            o.n = 0;
            outs.push_back(o);
            continue;
        }
        if (io::foundationDialect() && (magOp || (n == 1 && (operation_ == "min" || operation_ == "max")))) {
            const bool mn = operation_ == "min" || operation_ == "minMag";
            auto value = [&](label i) {
                const std::size_t k = static_cast<std::size_t>(i) * static_cast<std::size_t>(n);
                if (!magOp) return x[k];
                double m2 = 0;
                for (int c = 0; c < n; ++c)
                    m2 += x[k + static_cast<std::size_t>(c)] * x[k + static_cast<std::size_t>(c)];
                return std::sqrt(m2);
            };
            double r = mn ? 1e300 : -1e300;  // vGreat for an empty zone
            label at = -1;
            for (label i : cells_) {
                const double v = value(i) * scaleFactor_;
                if (at < 0 || (mn ? v < r : v > r)) {
                    r = v;
                    at = i;
                }
            }
            o.n = 1;
            o.located = true;
            const int nProc = parallel::nRanks();
            // The extreme over the processors; a tie keeps the later one.
            std::vector<scalar> all = parallel::allGatherv(std::vector<scalar>{static_cast<scalar>(r)});
            int best = 0;
            for (int q = 1; q < static_cast<int>(all.size()); ++q)
                if (!(mn ? all[static_cast<std::size_t>(best)] < all[static_cast<std::size_t>(q)]
                         : all[static_cast<std::size_t>(best)] > all[static_cast<std::size_t>(q)]))
                    best = q;
            if (all.size() <= 1) best = 0;
            Vec3 cc = at >= 0 ? C[static_cast<std::size_t>(at)] : Vec3{};
            std::vector<scalar> loc =
                parallel::allGatherv(std::vector<scalar>{cc.x, cc.y, cc.z, static_cast<scalar>(at)});
            const std::size_t b = static_cast<std::size_t>(best) * 4;
            o.v[0] = all[static_cast<std::size_t>(best)];
            o.cc = Vec3{loc[b], loc[b + 1], loc[b + 2]};
            o.cell = static_cast<long long>(loc[b + 3]);
            o.proc = nProc > 1 ? best : -1;
            outs.push_back(o);
            continue;
        }
        for (int c = 0; c < n; ++c) {
            auto at = [&](label i) { return x[static_cast<std::size_t>(i) * static_cast<std::size_t>(n) + c]; };
            if (operation_ == "min" || operation_ == "max") {
                const bool mn = operation_ == "min";
                scalar r = mn ? std::numeric_limits<scalar>::max() : -std::numeric_limits<scalar>::max();
                for (label i : cells_) {
                    r = mn ? std::min(r, static_cast<scalar>(at(i))) : std::max(r, static_cast<scalar>(at(i)));
                }
                o.v[c] = mn ? parallel::min(r) : parallel::max(r);
                continue;
            }
            double num = 0, den = 0;
            for (label i : cells_) {
                const double xi = at(i), Vi = V[static_cast<std::size_t>(i)],
                             wi = w.empty() ? 1.0 : w[static_cast<std::size_t>(i)];
                if (operation_ == "sum") {
                    num += xi;
                } else if (operation_ == "sumMag") {
                    num += std::abs(xi);
                } else if (operation_ == "average") {
                    num += xi;
                    den += 1;
                } else if (operation_ == "volAverage" || operation_ == "CoV") {
                    num += Vi * xi;
                    den += Vi;
                } else if (operation_ == "volIntegrate") {
                    num += Vi * xi;
                } else if (operation_ == "weightedSum") {
                    num += wi * xi;
                } else if (operation_ == "weightedAverage") {
                    num += wi * xi;
                    den += wi;
                } else if (operation_ == "weightedVolAverage") {
                    num += wi * Vi * xi;
                    den += wi * Vi;
                } else if (operation_ == "weightedVolIntegrate") {
                    num += wi * Vi * xi;
                }
            }
            num = parallel::sum(static_cast<scalar>(num));
            den = parallel::sum(static_cast<scalar>(den));
            double r = den != 0 ? num / den : num;
            if (operation_ == "CoV") {
                double s2 = 0;
                for (label i : cells_) s2 += V[static_cast<std::size_t>(i)] * (at(i) - r) * (at(i) - r);
                s2 = parallel::sum(static_cast<scalar>(s2));
                r = io::foundationDialect() ? foundationProtectedDivide(std::sqrt(s2 / den), r)
                                            : std::sqrt(s2 / den) / (r + 1e-150);  // OpenFOAM: / (mean + ROOTVSMALL)
            }
            o.v[c] = r * scaleFactor_;
        }
        outs.push_back(o);
    }
    results_.clear();
    for (const auto& o : outs) results_.push_back({o.field, std::vector<double>(o.v, o.v + o.n)});
    for (const auto& o : outs) namedResults_[o.column] = std::vector<double>(o.v, o.v + o.n);
    // As the region of a fieldValueDelta, OpenFOAM v1912 writes no header
    // and right-aligns the time.
    if (!headerWritten_ && nested_) headerWritten_ = true;
    if (!headerWritten_) {
        if (selection_.empty())
            file.headerValue("Region", region_);
        else
            file.headerValue("Selection", selection_);
        file.headerValue("Cells", std::to_string(nCells_));
        file.headerValue("Volume", file.fmt(volume_));
        if (!weightField_.empty()) file.headerValue("Weight field", weightField_);
        std::vector<std::string> cols;
        for (const auto& o : outs) {
            cols.push_back(o.column);
            if (writeLocation_ && o.located) {
                cols.push_back("location");
                cols.push_back("cell");
                if (parallel::nRanks() > 1) cols.push_back("processor");
            }
        }
        file.columnsUnpadded(cols);
        headerWritten_ = true;
    }
    if (log_) host_.log() << "volFieldValue " << name_ << " write:\n";
    if (nested_) {
        const std::string& t = host_.timeName();
        file.os() << std::string(static_cast<std::size_t>(std::max<int>(0, file.width() - static_cast<int>(t.size()))),
                                 ' ')
                  << t;
    } else {
        file.time(host_.timeName());
    }
    for (const auto& o : outs) {
        if (o.n == 0) continue;  // v2412 operation none: the time only
        if (o.n == 1) {
            file << o.v[0];
        } else {
            file << Vec3(static_cast<scalar>(o.v[0]), static_cast<scalar>(o.v[1]), static_cast<scalar>(o.v[2]));
        }
        if (writeLocation_ && o.located) {
            file << o.cc;
            file.os() << "\t" << o.cell;
            if (o.proc >= 0) file.os() << "\t" << o.proc;
        }
        if (log_) {
            // OpenFOAM v1912: "    <operation>(<region name>) of <field> = <value>";
            // OpenFOAM 13/14 add " at location <cc> in cell <celli>" (and
            // " on processor <proci>") where the result has a cell.
            std::ostream& log = host_.log();
            log << "    " << operation_ << "(" << region_.substr(region_.find(' ') + 1) << ") of " << o.field << " = ";
            if (o.n == 1) {
                log << host_.num(o.v[0]);
            } else {
                log << "(" << host_.num(o.v[0]) << " " << host_.num(o.v[1]) << " " << host_.num(o.v[2]) << ")";
            }
            if (o.located && o.cell >= 0) {
                log << " at location (" << host_.num(o.cc.x) << " " << host_.num(o.cc.y) << " " << host_.num(o.cc.z)
                    << ") in cell " << o.cell;
            }
            if (o.located && o.proc >= 0) log << " on processor " << o.proc;
            log << "\n";
        }
    }
    file.endRow();
    if (log_) host_.log() << "\n";
}

// ============================================================== OpenFOAM 13 uniform / tr / multiply

namespace {
// out = sum of the components of the diagonal (cells or boundary faces).
void traceOf(label n, const Vec3* d, scalar* out) {
    parallel_for(n, VELA_LAMBDA(label i) { out[i] = d[i].x + d[i].y + d[i].z; });
}
}  // namespace

FieldExpression13::FieldExpression13(Host& host, std::string name, const io::Dictionary& dict, Kind kind)
    : FunctionObject(host, std::move(name), dict), kind_(kind) {
    switch (kind) {
        case Kind::uniform: {
            const std::string fieldType = dict.get<std::string>("fieldType");
            resultName_ = dict.found("field") ? dict.get<std::string>("field") : dict.get<std::string>("name");
            const io::TokenList& t = dict.lookupStream("dimensions");
            io::TokenStream ts(t, dict.path() + "/dimensions");
            dims_ = io::readDimensions(ts);
            if (fieldType == "volScalarField") {
                sValue_ = dict.get<scalar>("value");
            } else if (fieldType == "volVectorField") {
                vector_ = true;
                vValue_ = dict.get<Vec3>("value");
            } else {
                io::refuse("functionObjects", dict.path() + ": uniform fieldType " + fieldType +
                                                  " (volScalarField and volVectorField are supported)");
            }
            break;
        }
        case Kind::tr:
            fields_ = {dict.get<std::string>("field")};
            resultName_ = dict.getOrDefault<std::string>("result", "tr(" + fields_[0] + ")");
            break;
        case Kind::reconstruct:
            // fvc::reconstruct of a face field: the cell vector from the
            // face fluxes (boundary values: the cell values,
            // extrapolatedCalculated).
            fields_ = {dict.get<std::string>("field")};
            resultName_ = dict.getOrDefault<std::string>("result", "reconstruct(" + fields_[0] + ")");
            break;
        case Kind::multiply: {
            fields_ = dict.get<std::vector<std::string>>("fields");
            if (fields_.size() < 2) throw std::runtime_error(dict.path() + ": multiply needs at least two fields");
            std::string def = "multiply(";
            for (std::size_t i = 0; i < fields_.size(); ++i) def += (i ? "," : "") + fields_[i];
            resultName_ = dict.getOrDefault<std::string>("result", def + ")");
            break;
        }
    }
}

std::string FieldExpression13::type() const {
    return kind_ == Kind::uniform       ? "uniform"
           : kind_ == Kind::tr          ? "tr"
           : kind_ == Kind::reconstruct ? "reconstruct"
                                        : "multiply";
}

namespace {
inline scalar cmpt(const Vec3& v, int c) { return c == 0 ? v.x : c == 1 ? v.y : v.z; }
inline scalar cmpt(const Tensor& t, int c) { return t[c]; }
inline scalar& cmptRef(Vec3& v, int c) { return c == 0 ? v.x : c == 1 ? v.y : v.z; }
inline scalar& cmptRef(Tensor& t, int c) { return t[c]; }
}  // namespace

void FieldExpression13::execute() {
    const fv::FvContext& ctx = host_.context();
    const bool first = first_;
    first_ = false;
    if (first && (kind_ == Kind::tr || kind_ == Kind::multiply)) {
        for (const auto& f : fields_) {
            const bool found = kind_ == Kind::tr ? host_.functionObjectDeviceSymmTensors.count(f) > 0
                                                 : scalarField(f) || vectorField(f);
            if (!found) return;
        }
    }
    switch (kind_) {
        case Kind::uniform:
            if (vector_ && !v_) v_ = std::make_unique<fv::volVectorField>(ctx, resultName_, vValue_, "calculated");
            if (!vector_ && !s_) s_ = std::make_unique<fv::volScalarField>(ctx, resultName_, sValue_, "calculated");
            break;
        case Kind::tr: {
            const auto it = host_.functionObjectDeviceSymmTensors.find(fields_[0]);
            if (it == host_.functionObjectDeviceSymmTensors.end())
                throw std::runtime_error("function object " + name_ + ": " + fields_[0] +
                                         " is not a symmetric-tensor field of this run (fieldAverage prime2Mean)");
            if (!s_) s_ = std::make_unique<fv::volScalarField>(ctx, resultName_, scalar(0), "calculated");
            const fv::volVectorField& d = *it->second.diag;
            traceOf(d.internal().size(), d.internal().data(), s_->internal().data());
            traceOf(d.boundary().size(), d.boundary().data(), s_->boundary().data());
            dims_ = dimensionsOf(fields_[0]);
            break;
        }
        case Kind::reconstruct: {
            const std::string& f = fields_[0];
            const fv::surfaceScalarField* sf = isFlux(host_, f) ? &host_.phi() : host_.findSurfaceField(f);
            if (!sf)
                throw std::runtime_error("function object " + name_ + ": " + f + " is not a face field of this run");
            fv::volVectorField r = fv::fvc::reconstruct(*sf);
            if (!v_) v_ = std::make_unique<fv::volVectorField>(ctx, resultName_, Vec3{}, "calculated");
            v_->internal() = r.internal().clone();
            v_->boundary() = r.boundary().clone();
            dims_ = dimensionsOf(f);
            dims_.exponents[1] -= 2;  // per area
            break;
        }
        case Kind::multiply: {
            // OpenFOAM's multiply (OpenFOAM 13, v2412): the first field times
            // each further one; a scalar times anything, or two vectors
            // (their outer product, a tensor).
            struct Operand {
                int nc = 0;  // 1 scalar, 3 vector, 9 tensor
                std::vector<double> in, bd;
            };
            const auto operand = [&](const std::string& f, Operand& o) {
                const auto take = [&](const auto& field, int nc) {
                    o.nc = nc;
                    const auto copy = [&](const auto& h, std::vector<double>& out) {
                        out.clear();
                        out.reserve(h.size() * static_cast<std::size_t>(nc));
                        for (const auto& x : h) {
                            if constexpr (std::is_same_v<std::decay_t<decltype(x)>, scalar>) {
                                out.push_back(x);
                            } else {
                                for (int c = 0; c < nc; ++c) out.push_back(cmpt(x, c));
                            }
                        }
                    };
                    copy(field.internalToHost(), o.in);
                    copy(field.boundaryToHost(), o.bd);
                };
                if (const fv::volScalarField* x = scalarField(f)) {
                    take(*x, 1);
                } else if (const fv::volVectorField* x = vectorField(f)) {
                    take(*x, 3);
                } else if (const auto it = host_.functionObjectTensors.find(f);
                           it != host_.functionObjectTensors.end()) {
                    take(*it->second, 9);
                } else {
                    return false;
                }
                return true;
            };
            const bool esi = !io::foundationDialect();
            std::ostream& log = host_.log();
            if (esi && log_) log << "multiply " << name_ << " execute:\n";
            Operand r;
            dims_ = io::DimensionSet{};
            for (std::size_t i = 0; i < fields_.size(); ++i) {
                const std::string& f = fields_[i];
                Operand o;
                if (!operand(f, o))
                    throw std::runtime_error("function object " + name_ + ": " + f +
                                             " is not a scalar, vector or tensor field of this run");
                const io::DimensionSet d = dimensionsOf(f);
                for (std::size_t k = 0; k < dims_.exponents.size(); ++k) dims_.exponents[k] += d.exponents[k];
                if (i == 0) {
                    if (esi && log_) log << "    Initialising " << resultName_ << " to " << f << "\n";
                    r = std::move(o);
                    continue;
                }
                if (r.nc != 1 && o.nc != 1 && !(r.nc == 3 && o.nc == 3))
                    io::refuse("functionObjects",
                               "multiply " + name_ + ": " + resultName_ + " * " + f +
                                   " (OpenFOAM: an unsupported operation, the result is left as it is)");
                if (esi && log_) log << "    Performing " << resultName_ << " * " << f << "\n";
                const int nc = r.nc == 1 ? o.nc : o.nc == 1 ? r.nc : 9;
                const auto product = [&](const std::vector<double>& a, const std::vector<double>& b) {
                    const std::size_t n = a.size() / static_cast<std::size_t>(r.nc);
                    std::vector<double> out(n * static_cast<std::size_t>(nc));
                    for (std::size_t q = 0; q < n; ++q) {
                        const double* x = &a[q * static_cast<std::size_t>(r.nc)];
                        const double* y = &b[q * static_cast<std::size_t>(o.nc)];
                        double* z = &out[q * static_cast<std::size_t>(nc)];
                        if (r.nc == 1) {
                            for (int c = 0; c < nc; ++c) z[c] = x[0] * y[c];
                        } else if (o.nc == 1) {
                            for (int c = 0; c < nc; ++c) z[c] = x[c] * y[0];
                        } else {
                            for (int a3 = 0; a3 < 3; ++a3)
                                for (int b3 = 0; b3 < 3; ++b3) z[3 * a3 + b3] = x[a3] * y[b3];
                        }
                    }
                    return out;
                };
                r.in = product(r.in, o.in);
                r.bd = product(r.bd, o.bd);
                r.nc = nc;
            }
            const auto fill = [&](auto& field, int nc) {
                using T = typename decltype(field.internalToHost())::value_type;
                const auto pack = [&](const std::vector<double>& v) {
                    std::vector<T> out(v.size() / static_cast<std::size_t>(nc));
                    for (std::size_t q = 0; q < out.size(); ++q) {
                        if constexpr (std::is_same_v<T, scalar>) {
                            out[q] = static_cast<scalar>(v[q]);
                        } else {
                            for (int c = 0; c < nc; ++c) cmptRef(out[q], c) = static_cast<scalar>(v[q * nc + c]);
                        }
                    }
                    return out;
                };
                field.setInternal(pack(r.in));
                field.boundary().assign(pack(r.bd));
            };
            if (r.nc == 1) {
                if (!s_) s_ = std::make_unique<fv::volScalarField>(ctx, resultName_, scalar(0), "calculated");
                fill(*s_, 1);
            } else if (r.nc == 3) {
                if (!v_) v_ = std::make_unique<fv::volVectorField>(ctx, resultName_, Vec3{}, "calculated");
                fill(*v_, 3);
            } else {
                if (!t_) t_ = std::make_unique<fv::VolField<Tensor>>(ctx, resultName_, Tensor{}, "calculated");
                fill(*t_, 9);
            }
            break;
        }
    }
    if (s_) {
        s_->updateGhosts();
        publish(*s_, &dims_);
    }
    if (v_) {
        v_->updateGhosts();
        publish(*v_, &dims_);
    }
    if (t_) {
        t_->updateGhosts();
        publish(*t_, &dims_);
    }
}

void FieldExpression13::write() {
    if (!s_ && !v_ && !t_ && first_) execute();
    if (!s_ && !v_ && !t_) return;  // an input not there yet (the start time)
    if (log_)
        host_.log() << "    functionObjects::" << type() << " " << name_ << " writing field: " << resultName_ << "\n";
    if (s_) writeField(solvers::toFieldData(*s_, dims_, "calculated"));
    if (v_)
        writeField(
            solvers::toFieldData(*v_, dims_, kind_ == Kind::reconstruct ? "extrapolatedCalculated" : "calculated"));
    if (t_) writeField(tensorFieldData(*t_, dims_, "calculated"));
}

}  // namespace vela::functionObjects
