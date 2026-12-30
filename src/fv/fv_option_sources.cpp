// VelaCFD - GPU-native finite-volume CFD
// SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
//
// Momentum sources of fvOptions: explicitPorositySource (DarcyForchheimer,
// fixedCoeff, powerLaw, solidification), actuationDiskSource and rotorDisk (blade element
// model with lookup/series profiles and fixedTrim). Geometry is prepared on
// the host once; each application is one kernel over the selected cells.
// Written from the OpenFOAM v1912 user documentation and checked against its
// solvers (tests/fvOptions).
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <map>
#include <numeric>
#include <ostream>
#include <sstream>
#include <stdexcept>

#include "vela/core/exec.hpp"
#include "vela/core/fill.hpp"
#include "vela/core/memory.hpp"
#include "vela/core/tensor.hpp"
#include "vela/fv/function1.hpp"
#include "vela/fv/fv_options.hpp"
#include "vela/fv/table_file.hpp"
#include "vela/io/case.hpp"
#include "vela/io/notices.hpp"
#include "vela/io/parser.hpp"
#include "vela/io/values.hpp"
#include "vela/mesh/geometry.hpp"
#include "vela/parallel/comm.hpp"

namespace vela::fv {

namespace fs = std::filesystem;

namespace {

constexpr double kPi = 3.14159265358979323846;
inline double degToRad(double d) { return d * kPi / 180.0; }
inline double radToDeg(double r) { return r * 180.0 / kPi; }

// sum_k d_k e_k e_k^T: a diagonal tensor given in the axes (e1, e2, e3).
Tensor toGlobal(const Vec3& d, const Vec3& e1, const Vec3& e2, const Vec3& e3) {
    return d.x * outer(e1, e1) + d.y * outer(e2, e2) + d.z * outer(e3, e3);
}

// Negative resistance components become -value * (largest component).
Vec3 adjustNegativeResistance(Vec3 r, const std::string& what) {
    const scalar mx = std::max(r.x, std::max(r.y, r.z));
    if (mx < 0) throw std::runtime_error(what + ": cannot have all resistances set to negative");
    for (scalar* c : {&r.x, &r.y, &r.z})
        if (*c < 0) *c *= -mx;
    return r;
}

// ============================================================== porosity

struct PorosityKernelData {
    int model;    // 0 DarcyForchheimer / fixedCoeff (tensor Cd), 1 powerLaw
    Tensor D, F;  // Cd = muD + |U| F
    scalar mu;    // multiplies D
    // Compressible: per-cell dynamic viscosity (replaces mu) and density
    // (multiplies F, and the powerLaw term); null in incompressible runs.
    const scalar* muField = nullptr;
    const scalar* rho = nullptr;
    scalar C0, C1m1b2;  // powerLaw
};

void porosityKernel(fvVectorMatrix& eqn, const CellSelection& sel, const PorosityKernelData k) {
    const FvView v = eqn.context().view();
    const label* cells = sel.dev.data();
    scalar* diag = eqn.ldu().diag().data();
    Vec3* src = eqn.source().data();
    const Vec3* U = eqn.psi().internal().data();
    parallel_for(
        sel.size(), VELA_LAMBDA(label i) {
            const label c = cells[i];
            const Vec3 u = U[c];
            const scalar r = k.rho ? k.rho[c] : scalar(1);
            if (k.model == 1) {
                diag[c] += v.m.V[c] * r * k.C0 * pow(magSqr(u), k.C1m1b2);
                return;
            }
            const scalar mu = k.muField ? k.muField[c] : k.mu;
            const Tensor Cd = mu * k.D + (r * mag(u)) * k.F;
            const scalar iso = tr(Cd);
            diag[c] += v.m.V[c] * iso;
            src[c] -= v.m.V[c] * dot(Cd - iso * Tensor{1, 0, 0, 0, 1, 0, 0, 0, 1}, u);
        });
}

// AU += resistance tensor (OpenFOAM porosityModel apply(AU, ...)).
void porosityTensorKernel(Tensor* AU, const Vec3* U, const CellSelection& sel, const PorosityKernelData k,
                          bool fixedCoeff, scalar rhoRef) {
    const label* cells = sel.dev.data();
    parallel_for(
        sel.size(), VELA_LAMBDA(label i) {
            const label c = cells[i];
            const Vec3 u = U[c];
            const scalar r = k.rho ? k.rho[c] : scalar(1);
            if (k.model == 1) {
                AU[c] = AU[c] + Tensor{1, 0, 0, 0, 1, 0, 0, 0, 1} * (r * k.C0 * pow(magSqr(u), k.C1m1b2));
            } else if (fixedCoeff) {
                AU[c] += rhoRef * (k.D + mag(u) * k.F);
            } else {
                const scalar mu = k.muField ? k.muField[c] : k.mu;
                AU[c] += mu * k.D + (r * mag(u)) * k.F;
            }
        });
}

// AU += the resistance tensor (OpenFOAM porosityModel apply(AU, ...) with
// a kinematic momentum equation: rho = 1, mu = nu). The tensors are
// symmetric: D and F are diagonal in the zone's axes.
void porosityResistanceKernel(SymmTensor* AU, const Vec3* U, const CellSelection& sel, const PorosityKernelData k) {
    const label* cells = sel.dev.data();
    parallel_for(
        sel.size(), VELA_LAMBDA(label i) {
            const label c = cells[i];
            const Vec3 u = U[c];
            if (k.model == 1) {
                const scalar s = k.C0 * pow(magSqr(u), k.C1m1b2);
                AU[c] += SymmTensor{s, 0, 0, s, 0, s};
            } else {
                AU[c] += symm(k.mu * k.D + mag(u) * k.F);
            }
        });
}

// The solidification porosity: an isotropic drag alpha rho D(T) per unit
// volume, D evaluated per selected cell (cd[i], selection order).
// alpha/rho null mean 1. OpenFOAM v1912 porosityModels::solidification.
void solidificationKernel(fvVectorMatrix& eqn, const CellSelection& sel, const scalar* cd, const scalar* alpha,
                          const scalar* rho) {
    const FvView v = eqn.context().view();
    const label* cells = sel.dev.data();
    scalar* diag = eqn.ldu().diag().data();
    parallel_for(
        sel.size(), VELA_LAMBDA(label i) {
            const label c = cells[i];
            const scalar a = alpha ? alpha[c] : scalar(1);
            const scalar r = rho ? rho[c] : scalar(1);
            diag[c] += v.m.V[c] * a * r * cd[i];
        });
}

// AU += s I (no constexpr-if in device lambdas: nvcc refuses captures there).
VELA_HD inline void addIsotropic(Tensor& t, scalar s) { t += Tensor{s, 0, 0, 0, s, 0, 0, 0, s}; }
VELA_HD inline void addIsotropic(SymmTensor& t, scalar s) { t += SymmTensor{s, 0, 0, s, 0, s}; }

template <class AUType>
void solidificationResistanceKernel(AUType* AU, const CellSelection& sel, const scalar* cd, const scalar* alpha,
                                    const scalar* rho) {
    const label* cells = sel.dev.data();
    parallel_for(
        sel.size(), VELA_LAMBDA(label i) {
            const label c = cells[i];
            const scalar a = alpha ? alpha[c] : scalar(1);
            const scalar r = rho ? rho[c] : scalar(1);
            addIsotropic(AU[c], a * r * cd[i]);
        });
}

void gatherKernel(scalar* out, const scalar* f, const CellSelection& sel) {
    const label* cells = sel.dev.data();
    parallel_for(sel.size(), VELA_LAMBDA(label i) { out[i] = f[cells[i]]; });
}

class ExplicitPorositySource final : public FvOption {
public:
    // zone: an entry of constant/porosityProperties (porosity model on the
    // cell zone `cellZone`, rhoPorousSimpleFoam), not an fvOptions source.
    ExplicitPorositySource(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host,
                           bool zone = false)
        : FvOption(std::move(name), std::move(type), dict, host) {
        if (zone) {
            sel_.readZone(coeffs().get<std::string>("cellZone"), coeffs().path(), host_);
        } else {
            sel_.read(coeffs(), host_);
        }
        if (sel_.mode != "cellZone")
            throw std::runtime_error(dict.path() + ": explicitPorositySource needs selectionMode cellZone");
        std::vector<std::string> names{"U"};
        if (!coeffs().readIfPresent("UNames", names)) {
            std::string u;
            if (coeffs().readIfPresent("U", u)) names = {u};
        }
        setFieldNames(std::move(names));

        const std::string model = coeffs().get<std::string>("type");
        const io::Dictionary* mc = coeffs().findDict(model + "Coeffs");
        if (!mc) mc = &coeffs();
        Vec3 origin, e1, e2, e3;
        e1 = {1, 0, 0};
        e2 = {0, 1, 0};
        e3 = {0, 0, 1};
        if (const io::Dictionary* cs = mc->findDict("coordinateSystem")) {
            options_detail::readCoordinateSystem(*cs, origin, e1, e2, e3);
        } else if (const io::Entry* ce = mc->findEntry("coordinateSystem")) {
            // A name: the entry of constant/coordinateSystems.
            const std::string csName = io::toString(ce->stream());
            const fs::path cf = fs::path(host.dir("constant")) / "coordinateSystems";
            if (!fs::exists(cf))
                throw std::runtime_error(mc->path() + "/coordinateSystem " + csName + ": " + cf.string() +
                                         " not found");
            io::ParseOptions po;
            po.caseDir = host.caseDir;
            const io::Dictionary all = io::readDictionary(cf.string(), po);
            const io::Dictionary* cs = all.findDict(csName);
            if (!cs) throw std::runtime_error(cf.string() + ": no coordinate system " + csName);
            options_detail::readCoordinateSystem(*cs, origin, e1, e2, e3);
        }
        k_.mu = host.nu;
        // A generalised-Newtonian fluid has no constant nu (OpenFOAM uses the
        // nu field); compressible runs use the dynamic viscosity field.
        needsNu_ = model == "DarcyForchheimer" && !(host.nu > 0);
        if (model == "DarcyForchheimer") {
            const Vec3 d = adjustNegativeResistance(options_detail::readDimensionedVector(*mc, "d"), mc->path() + "/d");
            const Vec3 f = adjustNegativeResistance(options_detail::readDimensionedVector(*mc, "f"), mc->path() + "/f");
            k_.model = 0;
            k_.D = toGlobal(d, e1, e2, e3);
            k_.F = toGlobal(scalar(0.5) * f, e1, e2, e3);
            for (const char* key : {"rho", "mu", "nu"}) {
                std::string s;
                if (mc->readIfPresent(key, s) && s != (std::string(key) == "mu" ? "thermo:mu" : key))
                    io::refuse("fvOptions", mc->path() + "/" + key + ": only the default field names are supported");
            }
        } else if (model == "fixedCoeff") {
            const Vec3 a =
                adjustNegativeResistance(options_detail::readDimensionedVector(*mc, "alpha"), mc->path() + "/alpha");
            const Vec3 b =
                adjustNegativeResistance(options_detail::readDimensionedVector(*mc, "beta"), mc->path() + "/beta");
            // Incompressible (kinematic) momentum: the reference density is
            // not applied, as OpenFOAM.
            if (mc->found("rhoRef")) {
                rhoRef_ = options_detail::readDimensionedScalar(*mc, "rhoRef");
                fixedCoeffRhoRef_ = true;
            }
            fixedCoeff_ = true;
            k_.model = 0;
            k_.mu = 1;
            k_.D = toGlobal(a, e1, e2, e3);
            k_.F = toGlobal(b, e1, e2, e3);
        } else if (model == "powerLaw") {
            k_.model = 1;
            k_.C0 = options_detail::readDimensionedScalar(*mc, "C0");
            k_.C1m1b2 = (options_detail::readDimensionedScalar(*mc, "C1") - 1) / 2;
        } else if (model == "solidification") {
            // v1912: S = -alpha rho D(T) U (isotropic, no latent heat); rho
            // only when the momentum equation is in force units.
            solid_ = true;
            mc->readIfPresent("T", TName_);
            mc->readIfPresent("alpha", alphaName_);
            mc->readIfPresent("rho", rhoName_);
            D_ = Function1<scalar>::New("D", *mc);
            fillArray(Tsel_, sel_.size(), scalar(0));
            fillArray(Dsel_, sel_.size(), scalar(0));
        } else {
            io::refuse("fvOptions", coeffs().path() + "/type: porosity model " + model +
                                        " is not supported (DarcyForchheimer, fixedCoeff, powerLaw, solidification)");
        }
    }
    void addSup(fvVectorMatrix& eqn, label) override {
        if (solid_) {
            solidificationKernel(eqn, sel_, evaluateD(), alphaField(), nullptr);
            return;
        }
        if (needsNu_) {
            io::refuse("explicitPorositySource",
                       "DarcyForchheimer porosity with a generalised-Newtonian transportModel is not implemented");
        }
        porosityKernel(eqn, sel_, k_);
    }
    void addResistance(const volVectorField& U, Array<SymmTensor>& AU) override {
        if (solid_) {
            solidificationResistanceKernel(AU.data(), sel_, evaluateD(), alphaField(), nullptr);
            return;
        }
        if (needsNu_) {
            io::refuse("porosityProperties",
                       "DarcyForchheimer porosity with a generalised-Newtonian transportModel is not implemented");
        }
        porosityResistanceKernel(AU.data(), U.internal().data(), sel_, k_);
    }
    void addSup(const volScalarField& rho, fvVectorMatrix& eqn, label) override {
        if (solid_) {
            solidificationKernel(eqn, sel_, evaluateD(), alphaField(), solidRho(rho));
            return;
        }
        PorosityKernelData k = k_;
        if (k.model == 0 && !fixedCoeff_) {
            k.muField = host_.mu ? host_.mu->internal().data() : nullptr;
            if (!k.muField) throw std::runtime_error(name_ + ": no dynamic viscosity for the compressible porosity");
            k.rho = rho.internal().data();
        } else if (k.model == 1) {
            k.rho = rho.internal().data();
        } else {
            // fixedCoeff: the constant reference density.
            k.D = rhoRef_ * k.D;
            k.F = rhoRef_ * k.F;
        }
        porosityKernel(eqn, sel_, k);
    }
    bool porosityZoneCells(std::vector<label>& cells) const override {
        cells = sel_.cells;
        return true;
    }
    bool porosityForce(const std::vector<Vec3>& U, const std::vector<scalar>& rho, const std::vector<scalar>& mu,
                       const std::vector<scalar>& V, std::vector<label>& cells,
                       std::vector<Vec3>& force) const override {
        if (solid_) {
            io::refuse("functionObjects", name_ + ": porosity forces of the solidification porosity model");
        }
        if (fixedCoeff_ && !fixedCoeffRhoRef_) {
            // v1912 fixedCoeff::calcForce reads rhoRef from the coefficients.
            throw std::runtime_error(name_ + ": fixedCoeff porosity forces need rhoRef");
        }
        cells = sel_.cells;
        force.assign(cells.size(), Vec3{});
        const Tensor I{1, 0, 0, 0, 1, 0, 0, 0, 1};
        for (std::size_t i = 0; i < cells.size(); ++i) {
            const auto c = static_cast<std::size_t>(cells[i]);
            const Vec3 u = U[c];
            if (k_.model == 1) {  // powerLaw: Udiag U
                force[i] = (V[c] * rho[c] * k_.C0 * std::pow(magSqr(u), k_.C1m1b2)) * u;
                continue;
            }
            // Udiag U - Usource with Udiag = V tr(Cd), Usource = -V (Cd - I tr(Cd)) & U.
            const Tensor Cd = fixedCoeff_ ? rhoRef_ * (k_.D + k_.F * mag(u)) : mu[c] * k_.D + (rho[c] * mag(u)) * k_.F;
            const scalar iso = tr(Cd);
            const Vec3 Usource = -(V[c] * dot(Cd - I * iso, u));
            force[i] = (V[c] * iso) * u - Usource;
        }
        return true;
    }
    void addResistance(const volScalarField& rho, const volVectorField& U, Array<Tensor>& AU) override {
        if (solid_) {
            solidificationResistanceKernel(AU.data(), sel_, evaluateD(), alphaField(), solidRho(rho));
            return;
        }
        PorosityKernelData k = k_;
        if (k.model == 0 && !fixedCoeff_) {
            k.muField = host_.mu ? host_.mu->internal().data() : nullptr;
            if (!k.muField) throw std::runtime_error(name_ + ": no dynamic viscosity for the compressible porosity");
        }
        k.rho = rho.internal().data();
        porosityTensorKernel(AU.data(), U.internal().data(), sel_, k, fixedCoeff_, rhoRef_);
    }

private:
    // D(T) of the selected cells, evaluated on the host (any Function1).
    const scalar* evaluateD() {
        const volScalarField* T = host_.ctx.registry().scalarField(TName_);
        if (!T)
            throw std::runtime_error(name_ + ": solidification porosity: temperature field " + TName_ + " not found");
        if (sel_.size() == 0) return Dsel_.data();
        gatherKernel(Tsel_.data(), T->internal().data(), sel_);
        std::vector<scalar> t = Tsel_.toHost();
        for (scalar& x : t) x = static_cast<scalar>(D_->value(static_cast<double>(x)));
        Dsel_.assign(t);
        return Dsel_.data();
    }
    const scalar* alphaField() const {
        if (alphaName_ == "none") return nullptr;
        const volScalarField* a = host_.ctx.registry().scalarField(alphaName_);
        if (!a)
            throw std::runtime_error(name_ + ": solidification porosity: phase fraction " + alphaName_ + " not found");
        return a->internal().data();
    }
    const scalar* solidRho(const volScalarField& rho) const {
        if (rhoName_ != "rho" && rhoName_ != rho.name())
            io::refuse("fvOptions", name_ + ": solidification porosity rho " + rhoName_ +
                                        ": only the solver's density (rho) is supported");
        return rho.internal().data();
    }

    CellSelection sel_;
    PorosityKernelData k_{};
    bool needsNu_ = false, fixedCoeff_ = false, solid_ = false, fixedCoeffRhoRef_ = false;
    scalar rhoRef_ = 1;
    std::string TName_ = "T", alphaName_ = "none", rhoName_ = "rho";
    std::unique_ptr<Function1<scalar>> D_;
    Array<scalar> Tsel_, Dsel_;
};

// ============================================================== actuation disk

void actuationDiskKernel(fvVectorMatrix& eqn, const CellSelection& sel, Vec3 Edir, scalar T, scalar Vtot, label upCell,
                         const scalar* rho = nullptr, bool cellRho = false) {
    const FvView v = eqn.context().view();
    const label* cells = sel.dev.data();
    Vec3* src = eqn.source().data();
    const Vec3* U = eqn.psi().internal().data();
    parallel_for(
        sel.size(), VELA_LAMBDA(label i) {
            const label c = cells[i];
            // Thrust 2 A (n.U_up)^2 a (1 - a) along the disk normal n,
            // shared among the disk cells by volume.
            const scalar un = dot(Edir, U[upCell]);
            const scalar r = rho ? rho[cellRho ? c : upCell] : scalar(1);
            src[c] -= ((v.m.V[c] / Vtot) * r * T * un * un) * Edir;
        });
}

// v2412 actuationDiskSource: the thrust from the mean velocity Uref (and
// density) of the monitor cells, Cp and Ct Function1s of |Uref|, diskDir a
// Function1 of time; variant Froude (2 rho A (Uref.n)^2 a (1 - a), a = 1 -
// Cp/Ct) or variableScaling (0.5 rho A (Udisk.n)^2 Ct (|Uref|/|Udisk|)^2,
// Udisk the disk cells' volume-weighted mean), shared among the disk cells
// by volume. Writes postProcessing/<name>/<start>/actuationDiskSource.dat
// as v2412.
class ActuationDiskV2412 {
public:
    void read(const io::Dictionary& c, const OptionsHost& host, const CellSelection& sel, const std::string& name) {
        const std::string variant = c.getOrDefault<std::string>("variant", "Froude");
        if (variant != "Froude" && variant != "variableScaling")
            throw std::runtime_error(c.path() + "/variant: unknown force method " + variant +
                                     " (Froude or variableScaling)");
        froude_ = variant == "Froude";
        bool sink = true;
        c.readIfPresent("sink", sink);
        // sink false makes Cp and Ct negative, which v2412 then stops on.
        if (!sink) throw std::runtime_error(c.path() + ": Cp and Ct must be greater than zero (sink false)");
        c.readIfPresent("writeFileStart", writeStart_);
        c.readIfPresent("writeFileEnd", writeEnd_);
        area_ = c.get<scalar>("diskArea");
        if (area_ < 1e-300) throw std::runtime_error(c.path() + "/diskArea: must be at least VSMALL");
        dir_ = Function1<Vec3>::New("diskDir", c);
        Cp_ = Function1<scalar>::New("Cp", c);
        Ct_ = Function1<scalar>::New("Ct", c);
        const std::string monitor = c.getOrDefault<std::string>("monitorMethod", "points");
        if (monitor == "points") {
            std::vector<Vec3> pts;
            if (const io::Dictionary* mc = c.findDict("monitorCoeffs")) {
                if (mc->found("points")) pts = mc->get<std::vector<Vec3>>("points");
            } else {
                pts.push_back(c.get<Vec3>("upstreamPoint"));
            }
            std::vector<label> found;
            for (const Vec3& p : pts) {
                const label ci = options_detail::findCell(host, p);
                if (ci >= 0) found.push_back(ci);
                // (warned when no process holds the point)
                if (!(parallel::active() ? parallel::any(ci >= 0) : ci >= 0)) {
                    host.log << "--> " << name << ": no owner cell found for point (" << p.x << " " << p.y << " " << p.z
                             << ")\n";
                }
            }
            std::sort(found.begin(), found.end());
            found.erase(std::unique(found.begin(), found.end()), found.end());
            monitor_ = found;
        } else if (monitor == "cellSet") {
            monitor_ = sel.cells;
            std::sort(monitor_.begin(), monitor_.end());
        } else {
            throw std::runtime_error(c.path() + "/monitorMethod: unknown type " + monitor + " (points or cellSet)");
        }
        const label nc = host.ctx.nCells();
        V_.resize(static_cast<std::size_t>(nc));
        if (nc)
            mem::copyBackendToHost(V_.data(), host.ctx.mesh().view().V, sizeof(scalar) * static_cast<std::size_t>(nc));
        bool toFile = true;
        c.readIfPresent("writeToFile", toFile);
        if (toFile && parallel::master()) {
            const std::string dir = host.caseDir + "/postProcessing/" + name + "/" + host.startTime;
            std::filesystem::create_directories(dir);
            file_.open(dir + "/actuationDiskSource.dat");
            prec_ = host.writePrecision;
            commented("Actuation disk source");
            file_ << '\n';
            std::vector<std::string> cols{"Time", "Uref", "Cp", "Ct"};
            if (froude_) {
                cols.insert(cols.end(), {"a", "T"});
            } else {
                cols.insert(cols.end(), {"Udisk", "CpStar", "CtStar", "T", "P"});
            }
            cols.push_back("diskDir");
            for (const auto& col : cols) commented(col);
            file_ << std::endl;
        }
    }
    // The force T n of the step from the current velocity (and density);
    // returns T and the unit disk normal.
    std::pair<scalar, Vec3> thrust(const OptionsHost& host, const CellSelection& sel, const std::vector<Vec3>& U,
                                   const std::vector<scalar>* rho, const std::string& name) {
        // (sums over all processes of a decomposed run)
        struct {
            Vec3 U{};
            scalar rho = 0, n = 0;
        } ref;
        for (label c : monitor_) {
            ref.U = ref.U + U[static_cast<std::size_t>(c)];
            ref.rho += rho ? (*rho)[static_cast<std::size_t>(c)] : scalar(1);
        }
        ref.n = static_cast<scalar>(monitor_.size());
        globalSumInPlace(&ref);
        if (ref.n < scalar(0.5))
            throw std::runtime_error(name + ": no cell is available for incoming velocity monitoring");
        const Vec3 Uref = ref.U / ref.n;
        const scalar rhoRef = ref.rho / ref.n;
        const double t = host.time();
        const scalar magUref = mag(Uref);
        const scalar Ct = static_cast<scalar>(Ct_->value(magUref)), Cp = static_cast<scalar>(Cp_->value(magUref));
        if (Cp <= 1e-300 || Ct <= 1e-300) throw std::runtime_error(name + ": Cp and Ct must be greater than zero");
        Vec3 n = dir_->value(t);
        if (mag(n) < scalar(1e-15)) throw std::runtime_error(name + ": actuator disk surface-normal vector is zero");
        n = n / mag(n);
        scalar T = 0;
        std::vector<double> row;
        if (froude_) {
            const scalar a = 1 - Cp / Ct;
            const scalar un = dot(Uref, n);
            T = 2 * rhoRef * area_ * (un * un) * a * (1 - a);
            row = {Cp, Ct, a, T};
        } else {
            struct {
                Vec3 U{};
                scalar V = 0;
            } disk;
            for (label c : sel.cells) {
                const scalar v = V_[static_cast<std::size_t>(c)];
                disk.U = disk.U + U[static_cast<std::size_t>(c)] * v;
                disk.V += v;
            }
            globalSumInPlace(&disk);
            Vec3 Ud = disk.U;
            const scalar Vt = disk.V;
            if (Vt < scalar(1e-15)) throw std::runtime_error(name + ": no cell in the actuator disk");
            Ud = Ud / Vt;
            const scalar magUd = mag(Ud);
            if (magUd < scalar(1e-15))
                throw std::runtime_error(name + ": velocity spatial-averaged on actuator disk is zero");
            const scalar r = magUref / magUd;
            const scalar CtStar = Ct * (r * r), CpStar = Cp * (r * r * r);
            const scalar un = dot(Ud, n);
            T = scalar(0.5) * rhoRef * area_ * (un * un) * CtStar;
            const scalar aun = std::abs(un);
            const scalar P = scalar(0.5) * rhoRef * area_ * (aun * aun * aun) * CpStar;
            vd_ = Ud;
            row = {Cp, Ct, CpStar, CtStar, T, P};
        }
        if (file_.is_open() && t >= writeStart_ && t <= writeEnd_) {
            std::string tn = host.num(t);
            if (static_cast<int>(tn.size()) < prec_ + 8) tn.resize(static_cast<std::size_t>(prec_ + 8), ' ');
            file_ << tn << vec(Uref);
            file_ << '\t' << num(row[0]) << '\t' << num(row[1]);
            if (froude_) {
                file_ << '\t' << num(row[2]) << '\t' << num(row[3]);
            } else {
                file_ << '\t' << vec(vd_);
                for (std::size_t k = 2; k < row.size(); ++k) file_ << '\t' << num(row[k]);
            }
            file_ << '\t' << vec(n) << std::endl;
        }
        return {T, n};
    }

private:
    void commented(const std::string& s) {
        file_ << "# ";
        std::string p = s;
        if (static_cast<int>(p.size()) < prec_ + 6) p.resize(static_cast<std::size_t>(prec_ + 6), ' ');
        file_ << p;
    }
    std::string num(double v) const {
        char b[64];
        std::snprintf(b, sizeof b, "%.*e", prec_, v);
        return b;
    }
    std::string vec(const Vec3& v) const { return "(" + num(v.x) + " " + num(v.y) + " " + num(v.z) + ")"; }

    bool froude_ = true;
    scalar area_ = 0;
    double writeStart_ = 0, writeEnd_ = 1e300;
    std::unique_ptr<Function1<Vec3>> dir_;
    std::unique_ptr<Function1<scalar>> Cp_, Ct_;
    std::vector<label> monitor_;
    std::vector<scalar> V_;
    std::ofstream file_;
    int prec_ = 6;
    Vec3 vd_{};
};

void actuationDiskForceKernel(fvVectorMatrix& eqn, const CellSelection& sel, Vec3 force, scalar Vtot) {
    const FvView v = eqn.context().view();
    const label* cells = sel.dev.data();
    Vec3* src = eqn.source().data();
    parallel_for(
        sel.size(), VELA_LAMBDA(label i) {
            const label c = cells[i];
            src[c] -= (v.m.V[c] / Vtot) * force;
        });
}

class ActuationDiskSource final : public FvOption {
public:
    ActuationDiskSource(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : FvOption(std::move(name), std::move(type), dict, host) {
        sel_.read(coeffs(), host_);
        if (io::v2412Dialect()) {
            // v2412 sets the fields to U whatever `fields` says.
            setFieldNames({"U"});
            v2412_ = std::make_unique<ActuationDiskV2412>();
            v2412_->read(coeffs(), host_, sel_, name_);
            return;
        }
        setFieldNames(coeffs().get<std::vector<std::string>>("fields"));
        const Vec3 dir = coeffs().get<Vec3>("diskDir");
        const scalar Cp = coeffs().get<scalar>("Cp"), Ct = coeffs().get<scalar>("Ct");
        const scalar area = coeffs().get<scalar>("diskArea");
        const Vec3 up = coeffs().get<Vec3>("upstreamPoint");
        if (Cp <= 0 || Ct <= 0) throw std::runtime_error(coeffs().path() + ": Cp and Ct must be greater than zero");
        if (mag(dir) < 1e-300) throw std::runtime_error(coeffs().path() + "/diskDir: must be non-zero");
        if (area <= 0) throw std::runtime_error(coeffs().path() + "/diskArea: must be positive");
        if (parallel::active())
            io::refuse("parallel", name_ + ": actuationDiskSource is not supported in decomposed runs yet");
        upCell_ = options_detail::findCell(host, up);
        if (upCell_ < 0) io::refuse("fvOptions", coeffs().path() + "/upstreamPoint: the point is outside the mesh");
        const Vec3 u = dir / mag(dir);
        E_ = u;
        const scalar a = 1 - Cp / Ct;
        T_ = 2 * area * a * (1 - a);  // times (n.U_up)^2 in the kernel (rho = 1)
        // An OpenFOAM Foundation actuationDisk (translated fvModel): the
        // density of each disk cell instead of the upstream cell's.
        coeffs().readIfPresent("cellDensity", cellRho_);
    }
    void addSup(fvVectorMatrix& eqn, label) override {
        if (v2412_) return addV2412(eqn, nullptr);
        actuationDiskKernel(eqn, sel_, E_, T_, sel_.V, upCell_);
    }
    void addSup(const volScalarField& rho, fvVectorMatrix& eqn, label) override {
        if (v2412_) return addV2412(eqn, &rho);
        // The density of the upstream cell (as OpenFOAM v1912).
        actuationDiskKernel(eqn, sel_, E_, T_, sel_.V, upCell_, rho.internal().data(), cellRho_);
    }

private:
    void addV2412(fvVectorMatrix& eqn, const volScalarField* rho) {
        if (!(sel_.V > scalar(1e-300))) return;
        const std::vector<Vec3> U = eqn.psi().internalToHost();
        std::vector<scalar> r;
        if (rho) r = rho->internalToHost();
        const auto [T, n] = v2412_->thrust(host_, sel_, U, rho ? &r : nullptr, name_);
        actuationDiskForceKernel(eqn, sel_, T * n, sel_.V);
    }
    std::unique_ptr<ActuationDiskV2412> v2412_;
    bool cellRho_ = false;
    CellSelection sel_;
    Vec3 E_;
    scalar T_ = 0;
    label upCell_ = -1;
};

// Radial thrust distribution: cell i of the disk receives the share w[i]
// of the thrust (volume share times the radial polynomial, normalised).
void radialActuationDiskKernel(fvVectorMatrix& eqn, const CellSelection& sel, const Array<scalar>& w, Vec3 Edir,
                               scalar T, label upCell, const scalar* rho = nullptr) {
    const label* cells = sel.dev.data();
    const scalar* wi = w.data();
    Vec3* src = eqn.source().data();
    const Vec3* U = eqn.psi().internal().data();
    parallel_for(
        sel.size(), VELA_LAMBDA(label i) {
            // Unlike actuationDiskSource, the force follows the upstream
            // velocity scaled per component by the disk normal:
            // |U_up| (n_x U_x, n_y U_y, n_z U_z).
            const Vec3 u = U[upCell];
            const Vec3 f{Edir.x * u.x, Edir.y * u.y, Edir.z * u.z};
            const scalar r = rho ? rho[upCell] : scalar(1);
            src[cells[i]] -= (wi[i] * r * T * mag(u)) * f;
        });
}

class RadialActuationDiskSource final : public FvOption {
public:
    RadialActuationDiskSource(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : FvOption(std::move(name), std::move(type), dict, host) {
        const io::Dictionary& cd = coeffs();
        sel_.read(cd, host_);
        setFieldNames(cd.get<std::vector<std::string>>("fields"));
        const Vec3 dir = cd.get<Vec3>("diskDir");
        const scalar Cp = cd.get<scalar>("Cp"), Ct = cd.get<scalar>("Ct");
        const scalar area = cd.get<scalar>("diskArea");
        const Vec3 up = cd.get<Vec3>("upstreamPoint");
        const auto rc = cd.get<std::vector<scalar>>("coeffs");
        if (rc.size() != 3) throw std::runtime_error(cd.path() + "/coeffs: three radial coefficients are needed");
        if (Cp <= 0 || Ct <= 0) throw std::runtime_error(cd.path() + ": Cp and Ct must be greater than zero");
        if (mag(dir) < 1e-300) throw std::runtime_error(cd.path() + "/diskDir: must be non-zero");
        if (area <= 0) throw std::runtime_error(cd.path() + "/diskArea: must be positive");
        if (parallel::active())
            io::refuse("parallel", name_ + ": radialActuationDiskSource is not supported in decomposed runs yet");
        host.log << "    - creating radial actuation disk zone: " << name_ << "\n";
        upCell_ = options_detail::findCell(host, up);
        if (upCell_ < 0) io::refuse("fvOptions", cd.path() + "/upstreamPoint: the point is outside the mesh");
        E_ = dir / mag(dir);
        const scalar a = 1 - Cp / Ct;
        T_ = 2 * area * a * (1 - a);
        // Radius from the mean of the disk cell centres; the polynomial
        // c0 + c1 r^2 + c2 r^4 is normalised by its mean over a disk of the
        // largest radius, c0 + c1 R^2/2 + c2 R^4/3.
        const auto& C = host.ctx.mesh().hostGeometry().cellCentres;
        const auto& V = host.ctx.mesh().hostGeometry().cellVolumes;
        Vec3 centre{0, 0, 0};
        for (label c : sel_.cells) centre = centre + C[c];
        if (sel_.size() > 0) centre = centre / scalar(sel_.size());
        scalar Rmax = 0;
        for (label c : sel_.cells) Rmax = std::max(Rmax, mag(C[c] - centre));
        const scalar R2 = Rmax * Rmax;
        const scalar norm = rc[0] + rc[1] * R2 / 2 + rc[2] * R2 * R2 / 3;
        std::vector<scalar> w(sel_.cells.size());
        for (std::size_t i = 0; i < w.size(); ++i) {
            const label c = sel_.cells[i];
            const scalar r2 = dot(C[c] - centre, C[c] - centre);
            w[i] = (V[c] / sel_.V) * (rc[0] + rc[1] * r2 + rc[2] * r2 * r2) / norm;
        }
        w_.assign(w);
    }
    void addSup(fvVectorMatrix& eqn, label) override { radialActuationDiskKernel(eqn, sel_, w_, E_, T_, upCell_); }
    void addSup(const volScalarField& rho, fvVectorMatrix& eqn, label) override {
        // The density of the upstream cell (as OpenFOAM v1912).
        radialActuationDiskKernel(eqn, sel_, w_, E_, T_, upCell_, rho.internal().data());
    }

private:
    CellSelection sel_;
    Array<scalar> w_;
    Vec3 E_;
    scalar T_ = 0;
    label upCell_ = -1;
};

// ============================================================== buoyancy

void addUniformKernel(fvVectorMatrix& eqn, Vec3 f, const scalar* rho = nullptr) {
    const FvView v = eqn.context().view();
    Vec3* src = eqn.source().data();
    parallel_for(
        eqn.context().nCells(), VELA_LAMBDA(label c) { src[c] += (v.m.V[c] * (rho ? rho[c] : scalar(1))) * f; });
}

// buoyancyForce: the gravity of constant/g as a body force on every cell
// (incompressible form, per unit mass).
class BuoyancyForce final : public FvOption {
public:
    BuoyancyForce(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : FvOption(std::move(name), std::move(type), dict, host) {
        auto names = coeffs().get<std::vector<std::string>>("fields");
        if (names.size() != 1)
            throw std::runtime_error(coeffs().path() + "/fields: buoyancyForce applies to one field");
        setFieldNames(std::move(names));
        const fs::path gp = fs::path(host.caseDir) / "constant" / "g";
        if (!fs::exists(gp)) throw std::runtime_error(name_ + ": buoyancyForce needs constant/g");
        io::ParseOptions po;
        po.caseDir = host.caseDir;
        const io::Dictionary gd = io::readDictionary(gp.string(), po);
        g_ = options_detail::readDimensionedVector(gd, "value");
    }
    void addSup(fvVectorMatrix& eqn, label) override { addUniformKernel(eqn, g_); }
    void addSup(const volScalarField& rho, fvVectorMatrix& eqn, label) override {
        addUniformKernel(eqn, g_, rho.internal().data());
    }

private:
    Vec3 g_{0, 0, 0};
};

// ============================================================== acoustic damping

// RHS -= coef (U - URef): implicit in U, URef explicit.
void dampTowardsKernel(fvVectorMatrix& eqn, const CellSelection& sel, const Array<scalar>& coef, const Vec3* Uref,
                       const scalar* rho = nullptr) {
    const FvView v = eqn.context().view();
    const label* cells = sel.dev.data();
    const scalar* k = coef.data();
    Vec3* src = eqn.source().data();
    scalar* diag = eqn.ldu().diag().data();
    parallel_for(
        sel.size(), VELA_LAMBDA(label i) {
            const label c = cells[i];
            const scalar a = v.m.V[c] * k[i] * (rho ? rho[c] : scalar(1));
            diag[c] += a;
            src[c] += a * Uref[c];
        });
}

// acousticDampingSource: relaxes U towards the field URef (registered by a
// readFields or fieldAverage function object) with the rate w*frequency (w defaults to 20),
// blended in the selected cells from 0 within radius1 of origin to 1 beyond
// radius2 (cosine ramp).
class AcousticDampingSource final : public FvOption {
public:
    AcousticDampingSource(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : FvOption(std::move(name), std::move(type), dict, host) {
        const io::Dictionary& cd = coeffs();
        sel_.read(cd, host_);
        // As OpenFOAM v1912: UNames, else the single field U (default U).
        std::vector<std::string> fields;
        if (!cd.readIfPresent("UNames", fields)) fields = {cd.getOrDefault<std::string>("U", "U")};
        setFieldNames(fields);
        const scalar frequency = options_detail::readDimensionedScalar(cd, "frequency");
        URefName_ = cd.get<std::string>("URef");
        const Vec3 origin = cd.get<Vec3>("origin");
        const scalar r1 = cd.get<scalar>("radius1"), r2 = cd.get<scalar>("radius2");
        const scalar w = cd.getOrDefault<scalar>("w", 20);
        // As OpenFOAM v1912: every cell of the mesh is damped; the blending
        // ramp (0 within radius1 of origin, 1 beyond radius2) applies only to
        // the selected cells, and the others take the full rate.
        const auto& C = host.ctx.mesh().hostGeometry().cellCentres;
        const label nc = host.ctx.nCells();
        std::vector<scalar> k(nc, w * frequency);
        for (label c : sel_.cells) {
            const scalar r = mag(C[c] - origin);
            scalar b = 1;
            if (r < r1) {
                b = 0;
            } else if (r < r2) {
                b = scalar(0.5) * (1 - std::cos(scalar(kPi) * (r - r1) / (r2 - r1)));
            }
            k[c] = w * frequency * b;
        }
        all_.cells.resize(nc);
        std::iota(all_.cells.begin(), all_.cells.end(), 0);
        all_.dev.assign(all_.cells);
        coef_.assign(k);
    }
    void addSup(fvVectorMatrix& eqn, label) override {
        const volVectorField* Uref = host_.ctx.registry().vectorField(URefName_);
        if (!Uref) {
            throw std::runtime_error(name_ + ": acousticDampingSource needs the field " + URefName_ +
                                     " (load it with a readFields function object)");
        }
        dampTowardsKernel(eqn, all_, coef_, Uref->internal().data());
    }
    void addSup(const volScalarField& rho, fvVectorMatrix& eqn, label) override {
        const volVectorField* Uref = host_.ctx.registry().vectorField(URefName_);
        if (!Uref) {
            throw std::runtime_error(name_ + ": acousticDampingSource needs the field " + URefName_ +
                                     " (load it with a readFields function object)");
        }
        dampTowardsKernel(eqn, all_, coef_, Uref->internal().data(), rho.internal().data());
    }

private:
    CellSelection sel_, all_;
    std::string URefName_;
    Array<scalar> coef_;
};

// ============================================================== tabulated acceleration

// tabulatedAccelerationSource: the momentum source of a frame in solid-body
// motion, read from timeDataFileName and interpolated linearly in time
// (spline, see MotionTable::at).
// Solid-body motion of the frame from a table of time against
// (acceleration, angular velocity, angular acceleration).
struct MotionTable {
    std::vector<double> t;
    std::vector<std::array<Vec3, 3>> v;
    // The spline of table_file.hpp; clamped outside the table.
    std::array<Vec3, 3> at(double time) const {
        const std::size_t n = t.size();
        if (n == 1 || time <= t.front()) return v.front();
        if (time >= t.back()) return v.back();
        scalar s = 0;
        const std::size_t i = tableInterval(t, time, s);
        std::array<Vec3, 3> r;
        for (int k = 0; k < 3; ++k) {
            const Vec3 y1 = v[i][k], y2 = v[i + 1][k];
            const Vec3 y0 = i > 0 ? v[i - 1][k] : scalar(2) * y1 - y2;
            const Vec3 y3 = i + 2 < n ? v[i + 2][k] : scalar(2) * y2 - y1;
            r[k] = catmullRom(y0, y1, y2, y3, s);
        }
        return r;
    }
};

// ((t ((ax ay az) (wx wy wz) (dwx dwy dwz))) ...): ten numbers per row,
// optionally after a FoamFile header.
MotionTable readMotionTable(const std::string& path, const std::string& where) {
    const std::vector<double> nums = readTableNumbers(path, where);
    if (nums.empty() || nums.size() % 10 != 0)
        throw std::runtime_error(where + ": " + path + " must hold rows (t ((ax ay az) (wx wy wz) (dwx dwy dwz)))");
    MotionTable m;
    for (std::size_t r = 0; r < nums.size(); r += 10) {
        m.t.push_back(nums[r]);
        std::array<Vec3, 3> row;
        for (int k = 0; k < 3; ++k)
            row[k] = Vec3{static_cast<scalar>(nums[r + 1 + 3 * k]), static_cast<scalar>(nums[r + 2 + 3 * k]),
                          static_cast<scalar>(nums[r + 3 + 3 * k])};
        m.v.push_back(row);
        if (m.t.size() > 1 && m.t.back() <= m.t[m.t.size() - 2])
            throw std::runtime_error(where + ": times in " + path + " must increase");
    }
    return m;
}

// Frame acceleration as a body force: -(a + dW x r + W x (W x r) + 2 W x U)
// with r the cell centre (about the global origin, as OpenFOAM v1912).
void frameAccelerationKernel(fvVectorMatrix& eqn, const CellSelection& sel, Vec3 a, Vec3 W, Vec3 dW,
                             const scalar* rho = nullptr) {
    const FvView v = eqn.context().view();
    const label* cells = sel.dev.data();
    Vec3* src = eqn.source().data();
    const Vec3* U = eqn.psi().internal().data();
    parallel_for(
        sel.size(), VELA_LAMBDA(label i) {
            const label c = cells[i];
            const Vec3 r = v.m.C[c];
            src[c] -= (v.m.V[c] * (rho ? rho[c] : scalar(1))) *
                      (a + cross(dW, r) + cross(W, cross(W, r)) + scalar(2) * cross(W, U[c]));
        });
}

class TabulatedAccelerationSource final : public FvOption {
public:
    TabulatedAccelerationSource(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : FvOption(std::move(name), std::move(type), dict, host) {
        const io::Dictionary& cd = coeffs();
        sel_.read(cd, host_);
        auto names = cd.get<std::vector<std::string>>("fields");
        setFieldNames(std::move(names));
        const std::string file =
            expandCasePath(cd.get<std::string>("timeDataFileName"), fs::absolute(host.caseDir).string());
        table_ = readMotionTable(file, cd.path());
    }
    void addSup(fvVectorMatrix& eqn, label) override {
        const auto m = table_.at(host_.time());
        host_.log << "Time = " << host_.num(host_.time()) << " accelerations: ((" << host_.num(m[0].x) << " "
                  << host_.num(m[0].y) << " " << host_.num(m[0].z) << ") (" << host_.num(m[1].x) << " "
                  << host_.num(m[1].y) << " " << host_.num(m[1].z) << ") (" << host_.num(m[2].x) << " "
                  << host_.num(m[2].y) << " " << host_.num(m[2].z) << "))\n";
        frameAccelerationKernel(eqn, sel_, m[0], m[1], m[2], rho_);
    }
    void addSup(const volScalarField& rho, fvVectorMatrix& eqn, label fieldi) override {
        rho_ = rho.internal().data();
        addSup(eqn, fieldi);
        rho_ = nullptr;
    }

private:
    CellSelection sel_;
    MotionTable table_;
    const scalar* rho_ = nullptr;  // during a density-weighted addSup
};

// ============================================================== rotor disk

// Per selected cell data of the rotor (host-prepared, device-resident).
struct RotorCell {
    label cell;
    scalar area, radius, thetag;
    Vec3 er, et, ez;  // local cylindrical frame (r, psi, z) at the cell
    scalar cb, sb;    // cone rotation cos/sin(beta)
    scalar twist, chord, invDr;
    label p1, p2;  // profiles of the bounding blade sections
};

struct ProfileTable {
    label type;   // 0 lookup, 1 series
    label start;  // offset into the value arrays
    label n;
};

struct RotorKernelData {
    const RotorCell* cells;
    label n;
    const ProfileTable* profiles;
    const scalar* aoa;  // lookup: angles [rad]; series: unused
    const scalar* cd;   // lookup: Cd values; series: Cd coefficients
    const scalar* cl;
    scalar omega, rMax, tipEffect, nBlades;
};

VELA_HD inline void interpolateWeights(scalar x, const scalar* vals, label n, label& i1, label& i2, scalar& w) {
    i2 = 0;
    while (i2 < n && vals[i2] < x) ++i2;
    if (n == 1 || i2 == 0) {
        i1 = i2 = 0;
        w = 0;
    } else if (i2 == n) {
        i1 = i2 = n - 1;
        w = 0;
    } else {
        i1 = i2 - 1;
        w = (x - vals[i1]) / (vals[i2] - vals[i1]);
    }
}

VELA_HD inline void profileCdl(const RotorKernelData& k, label p, scalar alpha, scalar& Cd, scalar& Cl) {
    const ProfileTable t = k.profiles[p];
    if (t.type == 0) {
        label i1, i2;
        scalar w;
        interpolateWeights(alpha, k.aoa + t.start, t.n, i1, i2, w);
        const scalar* d = k.cd + t.start;
        const scalar* l = k.cl + t.start;
        Cd = w * (d[i2] - d[i1]) + d[i1];
        Cl = w * (l[i2] - l[i1]) + l[i1];
    } else {
        Cd = 0;
        Cl = 0;
        for (label i = 0; i < t.n; ++i) {
            Cd += k.cd[t.start + i] * cos(scalar(i) * alpha);
            Cl += k.cl[t.start + i] * sin(scalar(i) * alpha);
        }
    }
}

// Adds the blade forces to the momentum equation and stores per-cell
// diagnostics (angle of attack, drag, lift) for the log.
void rotorKernel(fvVectorMatrix& eqn, const RotorKernelData k, const Vec3* Uin, bool uniformInlet, scalar* aoaOut,
                 scalar* dragOut, scalar* liftOut, Vec3* forceOut, const scalar* rho = nullptr) {
    Vec3* src = eqn.source().data();
    const FvView v = eqn.context().view();
    const scalar pi = scalar(kPi);
    parallel_for(
        k.n, VELA_LAMBDA(label i) {
            const RotorCell rc = k.cells[i];
            aoaOut[i] = 0;
            dragOut[i] = 0;
            liftOut[i] = 0;
            if (!(rc.area > scalar(1e-150))) return;
            const Vec3 U = uniformInlet ? Uin[0] : Uin[rc.cell];
            // Velocity in the cylindrical frame, then in the cone frame.
            const Vec3 ul{dot(U, rc.er), dot(U, rc.et), dot(U, rc.ez)};
            Vec3 uc{rc.cb * ul.x - rc.sb * ul.z, ul.y, rc.sb * ul.x + rc.cb * ul.z};
            uc.x = 0;
            uc.y = rc.radius * k.omega - uc.y;
            scalar alphaGeom = rc.thetag + rc.twist;
            if (k.omega < 0) alphaGeom = pi - alphaGeom;
            scalar alphaEff = alphaGeom - atan2(-uc.z, uc.y);
            if (alphaEff > pi) alphaEff -= 2 * pi;
            if (alphaEff < -pi) alphaEff += 2 * pi;
            scalar Cd1, Cl1, Cd2, Cl2;
            profileCdl(k, rc.p1, alphaEff, Cd1, Cl1);
            profileCdl(k, rc.p2, alphaEff, Cd2, Cl2);
            const scalar Cd = rc.invDr * (Cd2 - Cd1) + Cd1;
            const scalar Cl = rc.invDr * (Cl2 - Cl1) + Cl1;
            const scalar tipFactor = rc.radius / k.rMax - k.tipEffect < 0 ? scalar(1) : scalar(0);
            // Compressible: the dynamic pressure takes the cell density.
            const scalar pDyn = scalar(0.5) * (rho ? rho[rc.cell] : scalar(1)) * magSqr(uc);
            const scalar f = pDyn * rc.chord * k.nBlades * rc.area / rc.radius / (2 * pi);
            const Vec3 lf{0, -f * Cd, tipFactor * f * Cl};
            // Back from the cone frame (inverse rotation) and to global.
            const Vec3 lc{rc.cb * lf.x + rc.sb * lf.z, lf.y, -rc.sb * lf.x + rc.cb * lf.z};
            const Vec3 F = lc.x * rc.er + lc.y * rc.et + lc.z * rc.ez;
            src[rc.cell] -= F;
            forceOut[rc.cell] = F / v.m.V[rc.cell];
            aoaOut[i] = alphaEff;
            dragOut[i] = lf.y;
            liftOut[i] = lf.z;
        });
}

class RotorDisk final : public FvOption {
public:
    RotorDisk(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : FvOption(std::move(name), std::move(type), dict, host),
          force_(host.ctx, name_ + ":rotorForce", Vec3{}, "calculated") {
        if (parallel::active()) io::refuse("parallel", name_ + ": rotorDisk is not supported in decomposed runs yet");
        sel_.read(coeffs(), host_);
        const io::Dictionary& c = coeffs();
        setFieldNames(c.get<std::vector<std::string>>("fields"));
        // rpm (OpenFOAM.com) or omega [rad/s] (OpenFOAM Foundation)
        omega_ = c.found("omega") ? static_cast<scalar>(c.get<double>("omega"))
                                  : static_cast<scalar>(c.get<double>("rpm") * 2 * kPi / 60.0);
        nBlades_ = static_cast<scalar>(c.get<label>("nBlades"));
        const std::string inlet = c.get<std::string>("inletFlowType");
        tipEffect_ = c.get<scalar>("tipEffect");
        // OpenFOAM 14 typeDict: `flap { }` or flapCoeffs.
        const io::Dictionary* flapDict =
            io::foundation14Case() ? &io::modelTypeDict(c, "flap") : &c.subDict("flapCoeffs");
        const io::Dictionary& flap = *flapDict;
        const double beta0 = degToRad(flap.get<double>("beta0"));
        const double beta1c = degToRad(flap.get<double>("beta1c"));
        const double beta2s = degToRad(flap.get<double>("beta2s"));
        rhoRef_ = c.get<scalar>("rhoRef");
        if (const io::Entry* e = c.findEntry("rhoInf")) e->markUsed();

        // Coordinate system (origin, axis, reference direction) and the
        // area of the rotor plane faces in each selected cell.
        const MeshGeometry& g = host.ctx.mesh().hostGeometry();
        const label n = sel_.size();
        Vec3 origin, axis, refDir;
        const std::string gm = c.get<std::string>("geometryMode");
        if (gm == "auto") {
            double sumV = 0;
            Vec3 o{};
            for (label cell : sel_.cells) {
                sumV += g.cellVolumes[cell];
                o += g.cellVolumes[cell] * g.cellCentres[cell];
            }
            origin = o / static_cast<scalar>(sumV);
            Vec3 dx1{};
            scalar magR = -1e300;
            for (label cell : sel_.cells) {
                const Vec3 t = g.cellCentres[cell] - origin;
                if (mag(t) > magR) {
                    dx1 = t;
                    magR = mag(t);
                }
            }
            magR = mag(dx1);
            for (label cell : sel_.cells) {
                const Vec3 dx2 = g.cellCentres[cell] - origin;
                if (mag(dx2) > 0.5 * magR) {
                    axis = cross(dx1, dx2);
                    if (mag(axis) > 1e-15) break;
                }
            }
            axis = axis / mag(axis);
            Vec3 dir = c.get<Vec3>("pointAbove") - origin;
            dir = dir / mag(dir);
            if (dot(dir, axis) < 0) axis = -axis;
            refDir = c.get<Vec3>("refDirection");
            setFaceArea(axis, true);
        } else if (gm == "specified") {
            origin = c.get<Vec3>("origin");
            axis = c.get<Vec3>("axis");
            refDir = c.get<Vec3>("refDirection");
            setFaceArea(axis, false);
        } else {
            throw std::runtime_error(c.path() + "/geometryMode: " + gm + " (auto or specified)");
        }
        const Vec3 e3 = axis / mag(axis);
        Vec3 e1 = refDir - dot(refDir, e3) * e3;
        e1 = e1 / mag(e1);
        const Vec3 e2 = cross(e3, e1);

        // Blade and profiles.
        readProfiles(c.subDict("profiles"));
        std::vector<std::string> secProfile;
        std::vector<scalar> secR, secTwist, secChord;
        {
            const io::Dictionary& blade = c.subDict("blade");
            if (blade.found("file"))
                io::refuse("fvOptions", blade.path() + "/file: blade data from a file is not supported; use data");
            io::TokenStream ts(blade.lookupStream("data"), blade.path() + "/data");
            if (!ts.eof() && ts.peek().isLabel()) ts.next();
            ts.expectPunct('(');
            while (!ts.peek().isPunct(')')) {
                ts.expectPunct('(');
                std::string pn;
                io::readValue(ts, pn);
                std::array<double, 3> v{};
                io::readValue(ts, v);
                ts.expectPunct(')');
                secProfile.push_back(pn);
                secR.push_back(static_cast<scalar>(v[0]));
                secTwist.push_back(static_cast<scalar>(degToRad(v[1])));
                secChord.push_back(static_cast<scalar>(v[2]));
            }
            ts.expectPunct(')');
            ts.expectEnd();
            if (secR.empty()) throw std::runtime_error(blade.path() + ": no blade data");
        }
        std::vector<label> secId(secProfile.size());
        for (std::size_t i = 0; i < secProfile.size(); ++i) {
            auto it = profileIndex_.find(secProfile[i]);
            if (it == profileIndex_.end())
                throw std::runtime_error(c.path() + "/blade: profile " + secProfile[i] + " is not defined in profiles");
            secId[i] = it->second;
        }

        // Trim (blade pitch per cell).
        const std::string trim = c.get<std::string>("trimModel");
        if (trim != "fixedTrim")
            io::refuse("fvOptions", c.path() + "/trimModel: " + trim + " is not supported yet (fixedTrim)");
        const io::Dictionary* tc = &io::modelTypeDict(c, "fixedTrim");
        const double theta0 = degToRad(tc->get<double>("theta0"));
        const double theta1c = degToRad(tc->get<double>("theta1c"));
        const double theta1s = degToRad(tc->get<double>("theta1s"));

        // Per-cell geometry.
        std::vector<RotorCell> rc(n);
        rMax_ = 0;
        for (label i = 0; i < n; ++i) {
            RotorCell& r = rc[i];
            r.cell = sel_.cells[i];
            r.area = area_[i];
            const Vec3 d = g.cellCentres[r.cell] - origin;
            const scalar lx = dot(d, e1), ly = dot(d, e2);
            r.radius = std::sqrt(lx * lx + ly * ly);
            const scalar psi = std::atan2(ly, lx);
            r.ez = e3;
            r.er = r.radius > 0 ? (lx * e1 + ly * e2) / r.radius : e1;
            r.et = cross(e3, r.er);
            const double beta = beta0 - beta1c * std::cos(psi) - beta2s * std::sin(psi);
            r.cb = static_cast<scalar>(std::cos(beta));
            r.sb = static_cast<scalar>(std::sin(beta));
            r.thetag = static_cast<scalar>(theta0 + theta1c * std::cos(psi) + theta1s * std::sin(psi));
            if (r.area > 1e-150) rMax_ = std::max(rMax_, r.radius);
            label i1, i2;
            scalar w;
            interpolateWeights(r.radius, secR.data(), static_cast<label>(secR.size()), i1, i2, w);
            r.twist = w * (secTwist[i2] - secTwist[i1]) + secTwist[i1];
            r.chord = w * (secChord[i2] - secChord[i1]) + secChord[i1];
            r.invDr = w;
            r.p1 = secId[i1];
            r.p2 = secId[i2];
        }
        cells_.assign(rc);
        aoa_.resize(n);
        drag_.resize(n);
        lift_.resize(n);

        if (inlet == "fixed") {
            uniformInlet_ = true;
            UinFixed_.assign(std::vector<Vec3>{c.get<Vec3>("inletVelocity")});
        } else if (inlet == "surfaceNormal") {
            uniformInlet_ = true;
            UinFixed_.assign(std::vector<Vec3>{-c.get<scalar>("inletNormalVelocity") * e3});
        } else if (inlet == "local") {
            if (const io::Entry* e = c.findEntry("inletVelocity")) e->markUsed();
        } else {
            throw std::runtime_error(c.path() + "/inletFlowType: " + inlet + " (fixed, surfaceNormal or local)");
        }

        double totalArea = 0;
        for (scalar a : area_) totalArea += a;
        host.log << "    Rotor gometry:\n"
                 << "    - disk diameter = " << host.num(2 * std::sqrt(totalArea / kPi)) << "\n"
                 << "    - disk area     = " << host.num(totalArea) << "\n"
                 << "    - origin        = (" << host.num(origin.x) << ' ' << host.num(origin.y) << ' '
                 << host.num(origin.z) << ")\n"
                 << "    - r-axis        = (" << host.num(e1.x) << ' ' << host.num(e1.y) << ' ' << host.num(e1.z)
                 << ")\n"
                 << "    - psi-axis      = (" << host.num(e2.x) << ' ' << host.num(e2.y) << ' ' << host.num(e2.z)
                 << ")\n"
                 << "    - z-axis        = (" << host.num(e3.x) << ' ' << host.num(e3.y) << ' ' << host.num(e3.z)
                 << ")\n";
    }
    const volVectorField* outputField() const override { return &force_; }

    void addSup(fvVectorMatrix& eqn, label) override {
        RotorKernelData k{cells_.data(), sel_.size(), profiles_.data(), aoaTab_.data(), cdTab_.data(), clTab_.data(),
                          omega_,        rMax_,       tipEffect_,       nBlades_};
        const Vec3* Uin = uniformInlet_ ? UinFixed_.data() : eqn.psi().internal().data();
        rotorKernel(eqn, k, Uin, uniformInlet_, aoa_.data(), drag_.data(), lift_.data(), force_.internal().data());
        logOutput();
    }
    void addSup(const volScalarField& rho, fvVectorMatrix& eqn, label) override {
        RotorKernelData k{cells_.data(), sel_.size(), profiles_.data(), aoaTab_.data(), cdTab_.data(), clTab_.data(),
                          omega_,        rMax_,       tipEffect_,       nBlades_};
        const Vec3* Uin = uniformInlet_ ? UinFixed_.data() : eqn.psi().internal().data();
        rotorKernel(eqn, k, Uin, uniformInlet_, aoa_.data(), drag_.data(), lift_.data(), force_.internal().data(),
                    rho.internal().data());
        logOutput();
    }

    // Public because nvcc does not allow device lambdas inside private
    // member functions.
    void logOutput() {
        const label n = sel_.size();
        const RotorCell* rc = cells_.data();
        const scalar* a = aoa_.data();
        const scalar* d = drag_.data();
        const scalar* l = lift_.data();
        // Global over the processes of a decomposed run.
        const scalar aMax = parallel_max<scalar>(
            n, VELA_LAMBDA(label i) { return rc[i].area > scalar(1e-150) ? a[i] : scalar(-1e30); }, scalar(-1e30));
        const scalar aMin = -parallel_max<scalar>(
            n, VELA_LAMBDA(label i) { return rc[i].area > scalar(1e-150) ? -a[i] : scalar(-1e30); }, scalar(-1e30));
        const scalar aMaxG = parallel::max(aMax), aMinG = parallel::min(aMin);
        const scalar drag = rhoRef_ * parallel_sum_global<scalar>(n, VELA_LAMBDA(label i) { return d[i]; });
        const scalar lift = rhoRef_ * parallel_sum_global<scalar>(n, VELA_LAMBDA(label i) { return l[i]; });
        host_.log << type_ << " output:\n"
                  << "    min/max(AOA)   = " << host_.num(radToDeg(aMinG)) << ", " << host_.num(radToDeg(aMaxG)) << "\n"
                  << "    Effective drag = " << host_.num(drag) << "\n"
                  << "    Effective lift = " << host_.num(lift) << "\n";
    }

private:
    void readProfiles(const io::Dictionary& pd) {
        std::vector<ProfileTable> tabs;
        std::vector<scalar> aoa, cd, cl;
        for (const io::Entry* e : pd.entries()) {
            if (!e->isDict()) continue;
            e->markUsed();
            const io::Dictionary& p = e->dict();
            const std::string type = p.get<std::string>("type");
            if (p.found("file"))
                io::refuse("fvOptions", p.path() + "/file: profile data from a file is not supported; use data");
            ProfileTable t{};
            t.start = static_cast<label>(cd.size());
            if (type == "lookup") {
                t.type = 0;
                io::TokenStream ts(p.lookupStream("data"), p.path() + "/data");
                if (!ts.eof() && ts.peek().isLabel()) ts.next();
                ts.expectPunct('(');
                while (!ts.peek().isPunct(')')) {
                    std::array<double, 3> v{};
                    io::readValue(ts, v);
                    aoa.push_back(static_cast<scalar>(degToRad(v[0])));
                    cd.push_back(static_cast<scalar>(v[1]));
                    cl.push_back(static_cast<scalar>(v[2]));
                }
                ts.expectPunct(')');
                ts.expectEnd();
            } else if (type == "series") {
                t.type = 1;
                const auto cdc = p.get<std::vector<double>>("CdCoeffs");
                const auto clc = p.get<std::vector<double>>("ClCoeffs");
                if (cdc.size() != clc.size())
                    io::refuse("fvOptions",
                               p.path() + ": CdCoeffs and ClCoeffs of different lengths are not supported");
                for (std::size_t i = 0; i < cdc.size(); ++i) {
                    aoa.push_back(0);
                    cd.push_back(static_cast<scalar>(cdc[i]));
                    cl.push_back(static_cast<scalar>(clc[i]));
                }
            } else {
                throw std::runtime_error(p.path() + "/type: profile type " + type + " (lookup or series)");
            }
            t.n = static_cast<label>(cd.size()) - t.start;
            if (t.n == 0) throw std::runtime_error(p.path() + ": empty profile");
            profileIndex_[e->keyword()] = static_cast<label>(tabs.size());
            tabs.push_back(t);
        }
        profiles_.assign(tabs);
        aoaTab_.assign(aoa);
        cdTab_.assign(cd);
        clTab_.assign(cl);
    }

    // Area of the faces on the boundary of the selection whose normal is
    // within ~37 degrees of the axis, per selected cell; with `correct`,
    // the axis becomes their mean normal.
    void setFaceArea(Vec3& axis, bool correct) {
        const PolyMesh& pm = host_.polyMesh;
        const MeshGeometry& g = host_.ctx.mesh().hostGeometry();
        const scalar tol = 0.8;
        std::vector<label> addr(pm.nCells, -1);
        for (label i = 0; i < sel_.size(); ++i) addr[sel_.cells[i]] = i;
        area_.assign(sel_.size(), 0);
        Vec3 nsum{};
        for (label f = 0; f < pm.nInternalFaces(); ++f) {
            const label o = addr[pm.owner[f]], nb = addr[pm.neighbour[f]];
            const Vec3& Sf = g.faceAreas[f];
            const scalar m = mag(Sf);
            if (o != -1 && nb == -1) {
                if (dot(Sf / m, axis) > tol) {
                    area_[o] += m;
                    nsum += Sf;
                }
            } else if (o == -1 && nb != -1) {
                if (dot(-Sf / m, axis) > tol) {
                    area_[nb] += m;
                    nsum -= Sf;
                }
            }
        }
        for (const Patch& p : pm.patches) {
            if (p.type == "cyclic" || p.type == "cyclicAMI" || p.type == "cyclicACMI" ||
                p.type == "cyclicPeriodicAMI" || p.type == "processor" || p.type == "processorCyclic")
                io::refuse("fvOptions", "rotorDisk: coupled patches next to the rotor are not supported yet");
            for (label j = 0; j < p.size; ++j) {
                const label f = p.start + j;
                const label o = addr[pm.owner[f]];
                const Vec3& Sf = g.faceAreas[f];
                const scalar m = mag(Sf);
                if (o != -1 && dot(Sf / m, axis) > tol) {
                    area_[o] += m;
                    nsum += Sf;
                }
            }
        }
        if (correct) axis = nsum / mag(nsum);
    }

    CellSelection sel_;
    scalar omega_ = 0, nBlades_ = 0, tipEffect_ = 1, rhoRef_ = 1, rMax_ = 0;
    std::vector<scalar> area_;
    std::map<std::string, label> profileIndex_;
    Array<ProfileTable> profiles_;
    Array<scalar> aoaTab_, cdTab_, clTab_;
    Array<RotorCell> cells_;
    Array<scalar> aoa_, drag_, lift_;
    bool uniformInlet_ = false;
    Array<Vec3> UinFixed_;
    volVectorField force_;  // force per unit volume, written as <name>:rotorForce
};

// ============================================================== directional pressure gradient

// Rotation taking unit vector n1 onto n2, with OpenFOAM's operation order
// (transform.H): the mirror tensor for opposite vectors.
Tensor directionRotation(const Vec3& n1, const Vec3& n2) {
    const scalar s = dot(n1, n2);
    const Vec3 n3 = cross(n1, n2);
    const scalar m = magSqr(n3);
    if (m > scalar(1e-15)) {
        const scalar k = 1 - s;
        const auto t = [&](scalar d, scalar a, scalar b, scalar p, scalar q, scalar r, scalar u) {
            return (s * d + (k * (a * b)) / m) + (p * q - r * u);
        };
        return Tensor(t(1, n3.x, n3.x, n2.x, n1.x, n1.x, n2.x), t(0, n3.x, n3.y, n2.x, n1.y, n1.x, n2.y),
                      t(0, n3.x, n3.z, n2.x, n1.z, n1.x, n2.z), t(0, n3.y, n3.x, n2.y, n1.x, n1.y, n2.x),
                      t(1, n3.y, n3.y, n2.y, n1.y, n1.y, n2.y), t(0, n3.y, n3.z, n2.y, n1.z, n1.y, n2.z),
                      t(0, n3.z, n3.x, n2.z, n1.x, n1.z, n2.x), t(0, n3.z, n3.y, n2.z, n1.y, n1.z, n2.y),
                      t(1, n3.z, n3.z, n2.z, n1.z, n1.z, n2.z));
    }
    if (s < 0) {
        return Tensor(1 + 2 * n1.x * n2.x, 2 * n1.x * n2.y, 2 * n1.x * n2.z, 2 * n1.y * n2.x, 1 + 2 * n1.y * n2.y,
                      2 * n1.y * n2.z, 2 * n1.z * n2.x, 2 * n1.z * n2.y, 1 + 2 * n1.z * n2.z);
    }
    return Tensor(1, 0, 0, 0, 1, 0, 0, 0, 1);
}

// directionalPressureGradientExplicitSource: a momentum source on a cell
// zone that turns the flow arriving through a face zone towards flowDir and
// applies a pressure drop (DarcyForchheimer, constant or a table of the
// volumetric flow rate through the face zone). Per cell: the source is
// gradP0 + dGradP + gradPporous; each correct(U) adds
// relaxationFactor*(R.Uf - U)/rAU to dGradP (Uf: area-weighted velocity of
// the cells upstream of the cell's face-zone faces, R rotates Uf onto
// flowDir), each constrain folds dGradP into gradP0 and takes rAU = 1/A.
// Corrections run on the host: the option has one value per zone cell.
class DirectionalPressureGradient final : public FvOption {
public:
    DirectionalPressureGradient(std::string name, std::string type, const io::Dictionary& dict, const OptionsHost& host)
        : FvOption(std::move(name), std::move(type), dict, host) {
        const io::Dictionary& cd = coeffs();
        sel_.read(cd, host_);
        const std::string model = cd.get<std::string>("model");
        if (model == "DarcyForchheimer") {
            model_ = Model::darcy;
        } else if (model == "constant") {
            model_ = Model::constant;
        } else if (model == "volumetricFlowRateTable") {
            model_ = Model::table;
        } else {
            throw std::runtime_error(cd.path() + "/model: unknown model " + model +
                                     " (volumetricFlowRateTable, constant, DarcyForchheimer)");
        }
        flowDir_ = cd.get<Vec3>("flowDir");
        flowDir_ = flowDir_ / mag(flowDir_);
        auto names = cd.get<std::vector<std::string>>("fields");
        if (names.size() != 1) throw std::runtime_error(cd.path() + "/fields: the source applies to one field");
        setFieldNames(std::move(names));
        relax_ = cd.getOrDefault<scalar>("relaxationFactor", scalar(0.3));
        if (model_ == Model::table) {
            readTable(cd);
        } else if (model_ == Model::constant) {
            pressureDrop_ = cd.get<scalar>("pressureDrop");
        } else {
            D_ = cd.get<scalar>("D");
            I_ = cd.get<scalar>("I");
            length_ = cd.get<scalar>("length");
        }
        const label n = sel_.size();
        gradP0_.assign(n, Vec3{});
        dGradP_.assign(n, Vec3{});
        gradPporous_.assign(n, Vec3{});
        // OpenFOAM reads <time>/uniform/<name>Properties from the time path,
        // without the region: a region case writes it under <time>/<region>/uniform
        // and so starts a restart from the initial gradient (all releases).
        const fs::path pf = fs::path(options_detail::processorCaseDir(host.caseDir)) / host.startTime / "uniform" /
                            (name_ + "Properties");
        if (fs::exists(pf)) {
            host.log << "    Reading pressure gradient from file\n";
            io::ParseOptions po;
            po.caseDir = host.caseDir;
            const io::Dictionary d = io::readDictionary(pf.string(), po);
            auto g = d.get<std::vector<Vec3>>("gradient");
            if (static_cast<label>(g.size()) != n)
                throw std::runtime_error(pf.string() + ": gradient has " + std::to_string(g.size()) + " values for " +
                                         std::to_string(n) + " cells");
            gradP0_ = std::move(g);
        }
        setupZone(cd.get<std::string>("faceZone"), cd.path());
        su_.resize(n);
        upload();
    }

    void addSup(fvVectorMatrix& eqn, label) override {
        const FvView v = eqn.context().view();
        const label* cells = sel_.dev.data();
        const Vec3* su = su_.data();
        Vec3* src = eqn.source().data();
        parallel_for(
            sel_.size(), VELA_LAMBDA(label i) {
                const label c = cells[i];
                src[c] += v.m.V[c] * su[i];
            });
    }
    void constrain(fvVectorMatrix& eqn, label) override {
        Array<scalar> A = eqn.A();
        const std::vector<scalar> a = gatherCells(A.data());  // A at the zone cells
        rAU_.resize(sel_.size());
        for (label i = 0; i < sel_.size(); ++i) rAU_[i] = scalar(1) / a[i];
        constrained_ = true;
        for (label i = 0; i < sel_.size(); ++i) {
            gradP0_[i] += dGradP_[i];
            dGradP_[i] = Vec3{};
        }
        upload();
    }
    void correct(volVectorField& U) override {
        // (an empty zone on this processor still takes part in the sums)
        if (!constrained_) throw std::runtime_error(name_ + ": correct before the momentum equation was assembled");
        const label n = sel_.size();
        // The zone cells' values only, gathered on the device.
        const std::vector<Vec3> Uz = gatherCells(U.internal().data());
        std::vector<scalar> magUn(n);
        for (label i = 0; i < n; ++i) magUn[i] = mag(Uz[i]);
        const bool comp = host_.rho != nullptr;
        if (model_ == Model::darcy) {
            if (comp) {
                if (!host_.mu) throw std::runtime_error(name_ + ": no dynamic viscosity");
                const std::vector<scalar> mu = gatherCells(host_.mu->internal().data());
                const std::vector<scalar> rho = gatherCells(host_.rho->internal().data());
                for (label i = 0; i < n; ++i) {
                    const scalar t = D_ * mu[i] + ((I_ * scalar(0.5)) * rho[i]) * magUn[i];
                    gradPporous_[i] = ((-flowDir_) * t) * magUn[i] * length_;
                }
            } else {
                if (!(host_.nu > 0))
                    io::refuse("fvOptions",
                               coeffs().path() + ": DarcyForchheimer needs a constant laminar viscosity (Newtonian)");
                for (label i = 0; i < n; ++i) {
                    const scalar t = D_ * host_.nu + (I_ * scalar(0.5)) * magUn[i];
                    gradPporous_[i] = ((-flowDir_) * t) * magUn[i] * length_;
                }
            }
        } else if (model_ == Model::constant) {
            for (label i = 0; i < n; ++i) gradPporous_[i] = (-flowDir_) * pressureDrop_;
        } else {
            const surfaceScalarField* phi = host_.phi ? host_.phi() : nullptr;
            if (!phi) throw std::runtime_error(name_ + ": the solver provides no flux");
            const std::vector<scalar> ph = gatherList(flowFacesD_, phi->values().data());
            scalar total = 0;
            for (const scalar x : ph) total += x;
            total = parallel::sum(total);
            double rate = std::fabs(total);
            if (comp) {
                const std::vector<scalar> rho = gatherCells(host_.rho->internal().data());
                scalar sRV = 0, sV = 0;
                for (label i = 0; i < n; ++i) {
                    sRV += rho[i] * cellV_[i];
                    sV += cellV_[i];
                }
                sRV = parallel::sum(sRV);
                sV = parallel::sum(sV);
                rate = rate / (sRV / sV);
            }
            const scalar dp = tableValue(rate);
            for (label i = 0; i < n; ++i) gradPporous_[i] = (-flowDir_) * dp;
        }

        // Area-weighted upstream velocity of each zone cell.
        std::vector<Vec3> Uf(n);
        std::vector<scalar> w(n, 0);
        const std::vector<Vec3> Ul = gatherLinks(U);  // each link's upstream velocity
        for (std::size_t k = 0; k < links_.size(); ++k) {
            const Link& lf = links_[k];
            Uf[lf.local] += Ul[k] * lf.magSf;
            w[lf.local] += lf.magSf;
        }
        for (label i = 0; i < n; ++i) {
            Uf[i] /= w[i];
            const Vec3 Un = Uf[i] / (mag(Uf[i]) + scalar(1e-15));
            const Tensor R = directionRotation(Un, flowDir_);
            dGradP_[i] += (relax_ * (dot(R, Uf[i]) - Uz[i])) / rAU_[i];
        }
        upload();
    }
    void write(const std::string& timeDir) const override {
        const fs::path dir = fs::path(timeDir) / "uniform";
        fs::create_directories(dir);
        io::WriteOptions wo;
        std::string s =
            io::fileHeader("dictionary", fs::path(timeDir).filename().string() + "/uniform", name_ + "Properties", wo);
        std::vector<double> g;
        g.reserve(3 * gradP0_.size());
        for (std::size_t i = 0; i < gradP0_.size(); ++i) {
            const Vec3 x = gradP0_[i] + dGradP_[i];
            g.insert(g.end(), {double(x.x), double(x.y), double(x.z)});
        }
        s += "gradient        ";
        io::appendScalarList(s, g.data(), gradP0_.size(), 3, wo);
        while (!s.empty() && s.back() == '\n') s.pop_back();
        s += ";\n\n" + io::fileFooter();
        io::writeFileContents((dir / (name_ + "Properties")).string(), s, false);
    }

private:
    enum class Model { table, constant, darcy };

public:  // (nvcc: extended device lambdas need public member functions)
    // Device gathers: the zone cells' values, values at a list of indices,
    // and each link's upstream velocity (cell or boundary face). Only these
    // compact lists cross to the host each step.
    template <class T>
    std::vector<T> gatherList(const Array<label>& idx, const T* x) const {
        const label n = static_cast<label>(idx.size());
        Array<T> o(n);
        const label* id = idx.data();
        T* op = o.data();
        parallel_for(n, VELA_LAMBDA(label i) { op[i] = x[id[i]]; });
        return o.toHost();
    }
    template <class T>
    std::vector<T> gatherCells(const T* x) const {
        return gatherList(sel_.dev, x);
    }
    std::vector<Vec3> gatherLinks(const volVectorField& U) const {
        const label n = static_cast<label>(links_.size());
        Array<Vec3> o(n);
        const label* up = linkUpD_.data();
        const label* bf = linkBfD_.data();
        const Vec3* Ui = U.internal().data();
        const Vec3* Ub = hasBoundaryLinks_ ? U.boundary().data() : nullptr;
        Vec3* op = o.data();
        parallel_for(n, VELA_LAMBDA(label k) { op[k] = up[k] >= 0 ? Ui[up[k]] : Ub[bf[k]]; });
        return o.toHost();
    }

private:
    Array<label> flowFacesD_, linkUpD_, linkBfD_;
    struct Link {
        label local, upstream, bface;  // upstream cell, or boundary face (upstream -1)
        scalar magSf;
    };

    void setupZone(const std::string& zone, const std::string& where) {
        const auto& zs = host_.extras.faceZones;
        const io::Zone* z = nullptr;
        for (const auto& fz : zs)
            if (fz.name == zone) z = &fz;
        if (!z) {
            std::string list;
            for (const auto& fz : zs) list += (list.empty() ? "" : " ") + fz.name;
            throw std::runtime_error(where + "/faceZone: unknown face zone " + zone + " (face zones: " + list + ")");
        }
        const PolyMesh& pm = host_.polyMesh;
        const MeshGeometry g = computeGeometry(pm);
        const label nPolyInt = pm.nInternalFaces();
        const label nFvInt = host_.ctx.nInternalFaces();
        std::vector<label> local(pm.nCells, -1);
        for (label i = 0; i < sel_.size(); ++i) local[sel_.cells[i]] = i;
        std::vector<char> has(sel_.size(), 0);
        cellV_.resize(sel_.size());
        for (label i = 0; i < sel_.size(); ++i) cellV_[i] = g.cellVolumes[sel_.cells[i]];
        for (std::size_t k = 0; k < z->labels.size(); ++k) {
            const label f = z->labels[k];
            const bool flip = k < z->flipMap.size() && z->flipMap[k];
            if (f < nPolyInt) {
                flowFaces_.push_back(f);
                // OpenFOAM faceZone: unflipped faces have the master
                // (downstream) cell on the neighbour side.
                const label mc = flip ? pm.owner[f] : pm.neighbour[f];
                const label sc = flip ? pm.neighbour[f] : pm.owner[f];
                if (local[mc] < 0)
                    throw std::runtime_error(where + ": cell " + std::to_string(mc) + " (upstream side of face " +
                                             std::to_string(f) + " of face zone " + zone +
                                             ") is not in the selected cells");
                links_.push_back({local[mc], sc, -1, mag(g.faceAreas[f])});
                has[local[mc]] = 1;
                continue;
            }
            const label pi = pm.whichPatch(f);
            const std::string& pt = host_.extras.patches[pi].type;
            if (host_.ctx.coupledPatch(pi) || pt == "processor" || pt == "cyclic" || pt == "cyclicAMI")
                io::refuse("fvOptions", where + "/faceZone: face zone " + zone + " has faces on coupled patch " +
                                            host_.extras.patches[pi].name);
            if (pt == "empty") continue;
            if (!flip)
                io::refuse("fvOptions", where + "/faceZone: face zone " + zone +
                                            " has boundary faces pointing out of the mesh (OpenFOAM reads outside "
                                            "the mesh there)");
            if (local[pm.owner[f]] < 0)
                throw std::runtime_error(where + ": cell " + std::to_string(pm.owner[f]) + " of face zone " + zone +
                                         " is not in the selected cells");
            // Flipped boundary face: the patch value is upstream.
            links_.push_back({local[pm.owner[f]], -1, f - nPolyInt, mag(g.faceAreas[f])});
            has[local[pm.owner[f]]] = 1;
            hasBoundaryLinks_ = true;
            flowFaces_.push_back(f - nPolyInt + nFvInt);
        }
        for (label i = 0; i < sel_.size(); ++i)
            if (!has[i])
                io::refuse("fvOptions", where + ": cell " + std::to_string(sel_.cells[i]) +
                                            " is downstream of no face of face zone " + zone +
                                            " (OpenFOAM's source is not a number there)");
        flowFacesD_.assign(flowFaces_);
        std::vector<label> up(links_.size()), bf(links_.size());
        for (std::size_t k = 0; k < links_.size(); ++k) {
            up[k] = links_[k].upstream;
            bf[k] = links_[k].bface;
        }
        linkUpD_.assign(up);
        linkBfD_.assign(bf);
    }

    void readTable(const io::Dictionary& cd) {
        std::string file = cd.get<std::string>("file");
        for (const char* pre : {"$FOAM_CASE", "<case>"}) {
            if (file.rfind(pre, 0) == 0) file = host_.caseDir + file.substr(std::strlen(pre));
        }
        if (fs::path(file).is_relative()) file = (fs::path(host_.caseDir) / file).string();
        const std::string ob = cd.getOrDefault<std::string>("outOfBounds", "clamp");
        if (ob != "clamp" && ob != "error" && ob != "warn")
            io::refuse("fvOptions", cd.path() + "/outOfBounds: " + ob + " is not supported (clamp, error, warn)");
        bounds_ = ob;
        const std::string text = io::readFileContents(file);
        const io::TokenList toks = io::tokenize(text, file);
        io::TokenStream ts(toks, file);
        if (!ts.eof() && ts.peek().isNumber()) ts.next();  // optional size
        ts.expectPunct('(');
        while (!ts.eof() && !ts.peek().isPunct(')')) {
            double x = 0, y = 0;
            ts.expectPunct('(');
            io::readValue(ts, x);
            io::readValue(ts, y);
            ts.expectPunct(')');
            table_.push_back({x, y});
        }
        ts.expectPunct(')');
        if (table_.empty()) throw std::runtime_error(file + ": empty table");
        tableFile_ = file;
    }
    scalar tableValue(double x) const {
        const auto& t = table_;
        if (x < t.front()[0] || x > t.back()[0]) {
            if (bounds_ == "error")
                throw std::runtime_error(tableFile_ + ": value " + std::to_string(x) + " out of bounds");
            if (bounds_ == "warn") host_.log << "--> FOAM Warning : value " << x << " out of bounds\n";
            return static_cast<scalar>(x < t.front()[0] ? t.front()[1] : t.back()[1]);
        }
        std::size_t i = 0;
        while (i + 1 < t.size() && t[i + 1][0] < x) ++i;
        if (i + 1 >= t.size()) return static_cast<scalar>(t.back()[1]);
        const double f = (x - t[i][0]) / (t[i + 1][0] - t[i][0]);
        return static_cast<scalar>(t[i][1] + f * (t[i + 1][1] - t[i][1]));
    }

    void upload() {
        std::vector<Vec3> h(sel_.size());
        for (label i = 0; i < sel_.size(); ++i) h[i] = gradP0_[i] + dGradP_[i] + gradPporous_[i];
        su_.assign(h);
    }

    CellSelection sel_;
    Model model_ = Model::darcy;
    Vec3 flowDir_;
    scalar relax_ = scalar(0.3), D_ = 0, I_ = 0, length_ = 0, pressureDrop_ = 0;
    std::vector<std::array<double, 2>> table_;
    std::string bounds_ = "clamp", tableFile_;
    std::vector<Vec3> gradP0_, dGradP_, gradPporous_;
    std::vector<scalar> rAU_, cellV_;
    bool constrained_ = false;
    std::vector<Link> links_;
    std::vector<label> flowFaces_;  // FvMesh faces whose flux is summed
    bool hasBoundaryLinks_ = false;
    Array<Vec3> su_;
};

}  // namespace

std::unique_ptr<FvOption> makeSourceOption(const std::string& name, const std::string& type, const io::Dictionary& dict,
                                           const OptionsHost& host) {
    if (type == "explicitPorositySource") return std::make_unique<ExplicitPorositySource>(name, type, dict, host);
    if (type == "actuationDiskSource") return std::make_unique<ActuationDiskSource>(name, type, dict, host);
    if (type == "rotorDisk") return std::make_unique<RotorDisk>(name, type, dict, host);
    if (type == "radialActuationDiskSource") return std::make_unique<RadialActuationDiskSource>(name, type, dict, host);
    if (type == "acousticDampingSource") return std::make_unique<AcousticDampingSource>(name, type, dict, host);
    if (type == "tabulatedAccelerationSource")
        return std::make_unique<TabulatedAccelerationSource>(name, type, dict, host);
    if (type == "buoyancyForce") return std::make_unique<BuoyancyForce>(name, type, dict, host);
    if (auto o = makeMangroveOption(name, type, dict, host)) return o;
    if (type == "directionalPressureGradientExplicitSource")
        return std::make_unique<DirectionalPressureGradient>(name, type, dict, host);
    return makeCodedSourceOption(name, type, dict, host);
}

std::unique_ptr<FvOption> makePorosityZone(const std::string& name, const io::Dictionary& dict,
                                           const OptionsHost& host) {
    return std::make_unique<ExplicitPorositySource>(name, "porosityZone", dict, host, true);
}

}  // namespace vela::fv
